// Energy, densities, response and gradient of second order for one converged determinant
// (docs/design/mp2-gradients.md, "Who does what"): the parts of posthf, response_gradient and
// scf_gradient, which do not know each other, with the memory plan of all phases. It depends on
// nothing of the SCF driver, so that it can be called at any geometry. No program calls it yet.
#pragma once

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/posthf/pair_density.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"
#include "mahoqc/scf_gradient/correlated_gradient.hpp"

#include <optional>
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
};

// Least sufficient bytes of each phase that counts any, in the order of the calculation. The
// response holds the amplitudes alone, less than the phase before.
struct Mp2GradientPlan {
    Index energy = 0, densities = 0, contraction = 0;
};

template <RealScalar R> struct Mp2GradientRun {
    posthf::Mp2Result<R> energy; // as mp2 returns it; energy.total is E_raw
    R corrected_energy{};        // E_rc, which belongs to the gradient; no other MP2 energy
    posthf::SpinReference<R> reference;
    posthf::Mp2Densities<R> densities; // without the amplitudes, which are released
    response_gradient::RelaxedDensities<R> response;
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
// reduction that is not finite is refused by the response.
template <RealScalar R>
void require_same_overlap(const scf::ScfResult<R>& result,
                          const scf::Orthogonalization<R>& reduction) {
    const linalg::Vector<R>&s = result.overlap_eigenvalues, &t = reduction.spectrum;
    const Index k = s.size();
    bool same = t.size() == k && reduction.retained.columns() == result.coefficients.columns();
    const R limit =
        R(64) * math::from_integer<R>(k) * scalar_traits<R>::epsilon() * math::max(R(1), s(k - 1));
    for (Index i = 0; same && i < k; ++i)
        same = !math::is_finite(t(i)) || math::abs(R(t(i) - s(i))) <= limit;
    if (!same)
        throw Error(ErrorKind::internal_error,
                    "MP2 gradient: another overlap reduction than that of the SCF");
}

// Refuses a limit that is too small for any phase, with the phase that needs most.
inline void require_memory(const Mp2GradientPlan& plan, Index limit) {
    std::string phase = "energy";
    Index most = plan.energy;
    for (const auto& [name, bytes] :
         {std::pair{"densities", plan.densities}, std::pair{"contraction", plan.contraction}})
        if (bytes > most) {
            phase = name;
            most = bytes;
        }
    if (limit < most)
        throw Error(ErrorKind::invalid_input,
                    "MP2 " + phase + " phase needs at least " + std::to_string(most) + " bytes",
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

// E_raw, E_rc and the gradient of E_HF + E(2) together. The gradient is evaluated as written and
// belongs to E_rc (docs/design/mp2-gradients.md, "Energy that belongs to the gradient").
//
// Errors, in this order: two methods for one determinant; the limit in MiB; the reference and its
// core; a reduction whose eigenvalues are not those of the SCF; the plan of all phases, before
// anything that it counts is reserved; the energy, the densities, the response, the contraction,
// each in its own order. No partial result.
template <RealScalar R>
Mp2GradientRun<R> mp2_gradient_run(const Mp2GradientPoint<R>& point,
                                   const Mp2GradientOptions<R>& options = {}) {
    const scf_gradient::GradientProblem<R>& given = point.gradient;
    if (given.method != point.options.method)
        throw Error(ErrorKind::internal_error, "MP2 gradient: two methods for one determinant");
    const Index limit = posthf::memory_limit_bytes(options.memory_mib);
    const posthf::Mp2Reference<R> determinant{given.integrals, given.result, point.options,
                                              point.adaptation, point.catalogue};
    constexpr auto kept = posthf::KeptAmplitudes::active;
    Mp2GradientRun<R> run;
    run.reference = posthf::make_spin_reference<R>(determinant, options.frozen_core);
    require_same_overlap(given.result, point.reduction);
    run.plan.energy = posthf::plan_mp2_energy<R>(determinant, run.reference);
    run.plan.densities = posthf::plan_mp2_densities<R>(run.reference, kept).peak_bytes;
    run.plan.contraction =
        posthf::plan_pair_density<R>(run.reference, kept, shell_ranges(given.basis, given.kind))
            .peak_bytes;
    require_memory(run.plan, limit);

    run.energy = posthf::mp2<R>(determinant, {options.frozen_core, options.memory_mib});
    run.densities =
        posthf::mp2_densities<R>(run.reference, given.integrals, {kept, options.memory_mib});
    run.response = response_gradient::relaxed_densities<R>(
        response_view(run.reference), response_view(run.densities), given.integrals,
        point.reduction, point.adaptation,
        {options.response_threshold, options.response_iterations, point.adaptation != nullptr});
    run.corrected_energy = run.energy.total + run.response.energy_correction;
    if (!math::is_finite(run.corrected_energy))
        throw Error(ErrorKind::numerical_failure, "MP2 gradient: nonfinite corrected energy");
    run.gradient = contract_mp2(point, run.reference, run.densities, run.response, limit);
    run.densities.amplitudes.clear();
    run.densities.kept = posthf::KeptAmplitudes::none;
    return run;
}

} // namespace mahoqc::app
