// Energy, densities, response, gradient and density matrices of second order for one converged
// determinant (docs/design/mp2-gradients.md, "Who does what"): the parts of posthf,
// response_gradient and scf_gradient, which do not know each other, with the memory plan of all
// phases. It depends on nothing of the SCF driver, so that it can be called at any geometry. The
// program mahoqc-mp2-gradient calls it.
#pragma once

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/posthf/density_matrices.hpp"
#include "mahoqc/posthf/pair_density.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"
#include "mahoqc/scf_gradient/correlated_gradient.hpp"

#include <array>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace mahoqc::app {

// Borrowed: the owners stay alive, unchanged and in their places during the call.
template <RealScalar R> struct Mp2GradientPoint {
    // Molecule, basis, integrals, result, method, cutoff and group. Its cutoff is not used.
    const scf_gradient::GradientProblem<R>& gradient;
    const scf::ScfOptions<R>& options; // of the SCF, whose method is that of `gradient`
    // The overlap reduction of this point with the cutoff of the SCF. The response and the
    // gradient use this one, and no other is made.
    const scf::Orthogonalization<R>& reduction;
    // The symmetry data of the SCF, both or none.
    const symmetry::Adaptation<R>* adaptation = nullptr;
    const symmetry::SpeciesSet<R>* catalogue = nullptr;
};

template <RealScalar R> struct Mp2GradientOptions {
    Index frozen_core = 0;
    Index memory_mib = 512; // of each phase apart
    R response_threshold = response_gradient::default_response_options<R>().threshold;
    Index response_iterations = response_gradient::default_response_options<R>().max_iterations;
    // 1, or 2 if mp2_order_two follows: its phase is planned with the others, and the run keeps the
    // amplitudes that it needs.
    Index max_order = 1;
};

// Least sufficient bytes of each phase that counts any, in the order of the calculation. The
// response holds the amplitudes alone, less than the phase before.
struct Mp2GradientPlan {
    Index energy = 0, densities = 0, contraction = 0, order_two = 0;
};

template <RealScalar R> struct Mp2GradientRun {
    posthf::Mp2Result<R> energy; // as mp2 returns it; energy.total is E_raw
    R corrected_energy{};        // E_rc, which belongs to the gradient; no other MP2 energy
    posthf::SpinReference<R> reference;
    // With the amplitudes for order two, over the orbitals of `reference`, if max_order is 2.
    // Otherwise they are released after the contraction.
    posthf::Mp2Densities<R> densities;
    response_gradient::RelaxedDensities<R> response;
    // The checks of the matrices of order one, all passed, in their order, and the occupations of
    // the unrelaxed and of the relaxed matrix.
    std::vector<posthf::Mp2DensityCheck<R>> checks;
    std::array<posthf::Mp2Occupations<R>, 2> occupations;
    scf_gradient::CorrelatedGradient<R> gradient;
    Mp2GradientPlan plan;
};

template <RealScalar R>
response_gradient::ResponseOrbitals<R> response_view(const posthf::SpinReference<R>& reference) {
    response_gradient::ResponseOrbitals<R> out;
    out.method = reference.method;
    out.gap = reference.measured.gap;
    out.orbital_gradient = reference.measured.orbital_gradient;
    for (const posthf::SpinOrbitals<R>& s : reference.spins) {
        response_gradient::ResponseSpin<R> v;
        v.coefficients = s.coefficients;
        v.energies = s.energies;
        v.fock = s.fock;
        v.density = s.density;
        v.fock_ao = s.fock_ao;
        v.occupied = s.occupied;
        v.frozen = s.frozen;
        v.active = s.active;
        v.labels = s.labels;
        v.rotation = s.rotation;
        out.spins.push_back(v);
    }
    out.common = {reference.common.coefficients, reference.common.labels, reference.common.closed,
                  reference.common.open, reference.common.virtuals};
    return out;
}

template <RealScalar R>
response_gradient::CorrelationDensities<R> response_view(const posthf::Mp2Densities<R>& densities) {
    response_gradient::CorrelationDensities<R> out;
    out.spin_summed = densities.spin_summed;
    if (densities.theta.size() != densities.correction.size())
        throw Error(ErrorKind::internal_error, "MP2 gradient: densities of other spins");
    for (std::size_t s = 0; s < densities.correction.size(); ++s)
        out.sets.push_back({densities.correction[s], densities.theta[s]});
    return out;
}

template <RealScalar R>
std::vector<posthf::ShellRange> shell_ranges(const basis::BasisSet<R>& basis,
                                             basis::FunctionKind kind) {
    std::vector<posthf::ShellRange> out;
    const Index shells = std::ssize(basis.shells());
    for (Index i = 0; i < shells; ++i) {
        const Index first = basis.first_function(i, kind);
        const Index next =
            i + 1 < shells ? basis.first_function(i + 1, kind) : basis.function_count(kind);
        out.push_back({first, next - first});
    }
    return out;
}

// One reduction of the overlap for the SCF and this point: the same count of eigenvalues, which
// agree up to the rounding of the eigensolver. The numbers of the SCF are finite here; one of the
// reduction that is not finite is refused by the density matrices.
template <RealScalar R>
void require_same_overlap(const scf::ScfResult<R>& result,
                          const scf::Orthogonalization<R>& reduction) {
    const linalg::Vector<R>&s = result.overlap_eigenvalues, &t = reduction.spectrum;
    const Index k = s.size();
    bool same =
        k > 0 && t.size() == k && reduction.retained.columns() == result.coefficients.columns();
    const R limit = R(64) * math::from_integer<R>(k) * scalar_traits<R>::epsilon() *
                    math::max(R(1), same ? s(k - 1) : R(0));
    for (Index i = 0; same && i < k; ++i)
        same = !math::is_finite(t(i)) || math::abs(R(t(i) - s(i))) <= limit;
    if (!same)
        throw Error(ErrorKind::internal_error,
                    "MP2 gradient: another overlap reduction than that of the SCF");
}

// Refuses a limit that is too small for any phase, with the phase that needs most. `whom` follows
// the text for a plan that is not that of the point itself.
inline void require_memory(const Mp2GradientPlan& plan, Index limit, const std::string& whom = "") {
    std::string phase = "energy";
    Index most = plan.energy;
    for (const auto& [name, bytes] :
         {std::pair{"densities", plan.densities}, std::pair{"contraction", plan.contraction},
          std::pair{"order-two", plan.order_two}})
        if (bytes > most) {
            phase = name;
            most = bytes;
        }
    if (limit < most)
        throw Error(ErrorKind::invalid_input,
                    "MP2 " + phase + " phase needs at least " + std::to_string(most) + " bytes" +
                        whom,
                    "mp2.memory_mib");
}

// The contraction of the densities of a run: fills the weights and the stream.
template <RealScalar R>
scf_gradient::CorrelatedGradient<R>
contract_mp2(const Mp2GradientPoint<R>& point, const posthf::SpinReference<R>& reference,
             const posthf::Mp2Densities<R>& densities,
             const response_gradient::RelaxedDensities<R>& response, Index limit) {
    if (response.relaxed_ao.size() != (response.spin_summed ? 1U : 2U))
        throw Error(ErrorKind::internal_error, "MP2 gradient: relaxed densities of other spins");
    scf_gradient::CorrelationWeights<R> weights{response.relaxed_ao.front(),
                                                response.relaxed_ao.back(),
                                                response.energy_weighted_correlation,
                                                std::nullopt,
                                                &point.reduction,
                                                response.response.residual,
                                                nullptr};
    linalg::Matrix<R> half;
    if (response.spin_summed) { // the density of one spin, handed over twice
        half = response.relaxed_ao.front().clone();
        for (Index q = 0; q < half.columns(); ++q)
            for (Index p = 0; p < half.rows(); ++p)
                half(p, q) /= R(2);
        weights.density_alpha = weights.density_beta = half;
    }
    if (response.truncation_correlation)
        weights.truncation = *response.truncation_correlation;

    const std::vector<posthf::ShellRange> shells =
        shell_ranges(point.gradient.basis, point.gradient.kind);
    std::vector<Index> sizes;
    for (const posthf::ShellRange& s : shells)
        sizes.push_back(s.size);
    posthf::PairDensity<R> pairs(reference, densities, shells, limit);
    const scf_gradient::PairStream<R> stream{
        sizes, [&](Index m) { pairs.begin(m); },
        [&](Index n, std::span<R> block) { pairs.fill(n, block); }};
    if (!pairs.empty())
        weights.pairs = &stream;
    return scf_gradient::correlated_gradient<R>(point.gradient, weights);
}

template <RealScalar R> posthf::Mp2CheckEnergies<R> check_energies(const Mp2GradientRun<R>& run) {
    return {run.energy.open_shell ? run.energy.open_shell->singles : R(0),
            run.energy.same_spin + run.energy.opposite_spin, run.energy.total,
            run.response.energy_correction};
}

// E_raw, E_rc and the gradient of E_HF + E(2) together. The gradient is evaluated as written and
// belongs to E_rc (docs/design/mp2-gradients.md, "Energy that belongs to the gradient").
//
// Errors, in this order: two methods for one determinant, a max_order other than 1 and 2; the limit
// in MiB; the reference and its core; a reduction whose eigenvalues are not those of the SCF; the
// plan of all phases, before anything that it counts is reserved; the energy; the densities, then
// the checks of the unrelaxed matrix; the response, then the checks of the relaxed matrix and the
// occupations of both; the contraction; each in its own order. No partial result.
//
// `planned`, if given, gets the run with its reference and its plan alone, after the plan has been
// accepted and before any amplitude: the place for the checks of a path (mp2_path.hpp).
template <RealScalar R>
Mp2GradientRun<R> mp2_gradient_run(
    const Mp2GradientPoint<R>& point, const Mp2GradientOptions<R>& options = {},
    const std::type_identity_t<std::function<void(const Mp2GradientRun<R>&)>>& planned = {}) {
    const scf_gradient::GradientProblem<R>& given = point.gradient;
    if (given.method != point.options.method)
        throw Error(ErrorKind::internal_error, "MP2 gradient: two methods for one determinant");
    if (options.max_order != 1 && options.max_order != 2)
        throw Error(ErrorKind::internal_error, "MP2 gradient: density matrices of another order");
    const Index limit = posthf::memory_limit_bytes(options.memory_mib);
    const posthf::Mp2Reference<R> determinant{given.integrals, given.result, point.options,
                                              point.adaptation, point.catalogue};
    const auto kept = options.max_order == 2 ? posthf::order_two_amplitudes(given.method)
                                             : posthf::KeptAmplitudes::active;
    Mp2GradientRun<R> run;
    run.reference = posthf::make_spin_reference<R>(determinant, options.frozen_core);
    require_same_overlap(given.result, point.reduction);
    run.plan.energy = posthf::plan_mp2_energy<R>(determinant, run.reference);
    run.plan.densities = posthf::plan_mp2_densities<R>(run.reference, kept).peak_bytes;
    run.plan.contraction =
        posthf::plan_pair_density<R>(run.reference, kept, shell_ranges(given.basis, given.kind))
            .peak_bytes;
    if (options.max_order == 2)
        run.plan.order_two = posthf::plan_mp2_order_two<R>(run.reference).peak_bytes;
    require_memory(run.plan, limit);
    if (planned)
        planned(run);

    run.energy = posthf::mp2<R>(determinant, run.reference, options.memory_mib);
    run.densities =
        posthf::mp2_densities<R>(run.reference, given.integrals, {kept, options.memory_mib});
    const posthf::Mp2DensityMatrices<R> matrices(run.reference, given.integrals, point.reduction);
    const auto passed = [&](std::vector<posthf::Mp2DensityCheck<R>> checks) {
        posthf::require_checks<R>(checks);
        run.checks.insert(run.checks.end(), checks.begin(), checks.end());
    };
    passed(matrices.check_one(run.densities, check_energies(run)));
    run.response = response_gradient::relaxed_densities<R>(
        response_view(run.reference), response_view(run.densities), given.integrals,
        point.reduction, point.adaptation,
        {options.response_threshold, options.response_iterations, point.adaptation != nullptr});
    run.corrected_energy = run.energy.total + run.response.energy_correction;
    if (!math::is_finite(run.corrected_energy))
        throw Error(ErrorKind::numerical_failure, "MP2 gradient: nonfinite corrected energy");
    passed(matrices.check_one(run.densities, run.response.relaxed, check_energies(run)));
    for (const auto kind : {posthf::Mp2Matrices::unrelaxed, posthf::Mp2Matrices::relaxed}) {
        const bool relaxed = kind == posthf::Mp2Matrices::relaxed;
        const auto& d = relaxed ? run.response.relaxed : run.densities.correction;
        posthf::Mp2Occupations<R>& found = run.occupations[relaxed ? 1 : 0];
        found = matrices.occupations(d);
        passed(matrices.check_occupations(kind, d, found));
    }
    run.gradient = contract_mp2(point, run.reference, run.densities, run.response, limit);
    if (options.max_order == 1) {
        run.densities.amplitudes.clear();
        run.densities.kept = posthf::KeptAmplitudes::none;
    }
    return run;
}

// The matrices of order two after a run with max_order 2, whose amplitudes it takes: turned in
// place for ROHF and released as soon as the unrelaxed matrix is filled. One packed matrix exists.
// `use` gets the unrelaxed one when its checks have passed, then the same object updated to the
// relaxed one. The limits of `trace` and `energy_one` are those of the records of the run. What is
// read of the run and does not fit together, a run without the amplitudes, thus a second call too,
// a missing record and an empty `use` are an internal_error, after which the run is what it was.
template <RealScalar R>
void mp2_order_two(
    const Mp2GradientPoint<R>& point, Mp2GradientRun<R>& run,
    const std::type_identity_t<std::function<void(posthf::Mp2Matrices, const rdm::DensityMatrix<R>&,
                                                  const posthf::Mp2OrderTwoValues<R>&)>>& use) {
    const posthf::Mp2DensityMatrices<R> matrices(run.reference, point.gradient.integrals,
                                                 point.reduction);
    const auto unrelaxed = matrices.rotate_density(run.densities.correction),
               relaxed = matrices.rotate_density(run.response.relaxed);
    const std::span<const posthf::Mp2DensityCheck<R>> passed(run.checks); // those of order one
    const auto unrelaxed_limits =
                   posthf::limits_of_order_one(passed, posthf::Mp2Matrices::unrelaxed),
               relaxed_limits = posthf::limits_of_order_one(passed, posthf::Mp2Matrices::relaxed);
    if (!use)
        throw Error(ErrorKind::internal_error, "MP2 gradient: no use for the matrices");
    auto density = [&] {
        const auto t = matrices.rotate_amplitudes(run.densities);
        return matrices.density_two(unrelaxed, t);
    }();
    const auto check = [&](posthf::Mp2Matrices kind, const auto& d, const auto& limits) {
        const auto values = matrices.check_two(kind, density, d, limits, check_energies(run));
        posthf::require_checks<R>(values.checks);
        use(kind, density, values);
    };
    check(posthf::Mp2Matrices::unrelaxed, unrelaxed, unrelaxed_limits);
    matrices.relax(density, unrelaxed, relaxed);
    check(posthf::Mp2Matrices::relaxed, relaxed, relaxed_limits);
}

} // namespace mahoqc::app
