// CCSD and CCSD(T) with multipliers, densities, response and gradient for one converged determinant
// (docs/design/cc-gradients.md, "Common run"): the parts of cc, response_gradient and scf_gradient,
// which do not know each other, with the memory plan of all phases. It depends on nothing of the
// SCF driver, so that it can be called at any geometry.
#pragma once

#include "correlated_run.hpp"

#include "mahoqc/cc/ao_backend.hpp"
#include "mahoqc/cc/density_matrices.hpp"
#include "mahoqc/cc/diagnostics.hpp"
#include "mahoqc/cc/forbidden.hpp"
#include "mahoqc/cc/gradient_checks.hpp"
#include "mahoqc/cc/multipliers.hpp"
#include "mahoqc/cc/pair_weights.hpp"
#include "mahoqc/cc/triples_gradient.hpp"

#include <array>
#include <functional>
#include <optional>
#include <type_traits>
#include <utility>

namespace mahoqc::app {

// Used as they are given: a program forms the thresholds in effect, the smaller ones of request and
// default, before it calls the run, and never changes the factor.
template <RealScalar R> struct CcGradientOptions {
    cc::GradientModel model = cc::GradientModel::ccsd;
    cc::Formulation formulation = cc::Formulation::automatic;
    Index frozen_core = 0;
    // Of the amplitudes: residual, energy change, evaluations, DIIS and the limit in bytes for each
    // phase. A caller with a molecule sets cc::default_residual(n).
    cc::SolverOptions<R> amplitudes{};
    // Of the multipliers: residual, hartree, and evaluations. Their DIIS is that of the amplitudes.
    R multiplier_residual = cc::default_residual<R>(0);
    Index multiplier_iterations = cc::MultiplierOptions<R>{}.max_iterations;
    R response_threshold = response_gradient::default_response_options<R>().threshold;
    Index response_iterations = response_gradient::default_response_options<R>().max_iterations;
    R pass_factor = R(cc::pass_limit_factor); // of the limit for the two energies of the triples
    // 1, or 2 if the density matrices of order two follow: their phase is planned with the others,
    // and the run keeps what they need.
    Index max_order = 1;
};

// E(T) and what the two passes measured.
template <RealScalar R> struct CcTriplesRecord {
    R correction{}, connected{}, singles{}, fock{}; // as cc::TriplesDerivative
    R second_energy{};
    std::array<R, 4> energy_limits{};
    std::optional<R> smallest_denominator{};
    Index planned_bytes = 0, peak_bytes = 0;
};

// For the density matrices of order two. The blocks belong to these amplitudes and multipliers.
template <RealScalar R> struct CcOrderTwoData {
    cc::Amplitudes<R> amplitudes, multipliers;
    cc::ConnectedBlocks<R> blocks;
    cc::TriplesWeights<R> weights;                  // full; empty for CCSD
    std::vector<linalg::Matrix<R>> triples_density; // D(T) over all orbitals; zero for CCSD
};

template <RealScalar R> struct CcGradientRun {
    cc::GradientModel model = cc::GradientModel::ccsd;
    cc::GradientReference<R> reference;
    cc::GradientPlan plan{};

    cc::CorrelationEnergy<R> correlation{}; // the parts of the CCSD correlation energy
    R ccsd_total{}, total{};                // E_CCSD; E_raw, the energy of the model
    R corrected_energy{};                   // E_rc, which belongs to the gradient
    std::vector<cc::SolverIteration<R>> amplitude_history;
    std::vector<cc::MultiplierIteration<R>> multiplier_history;
    cc::AmplitudeSummary<R> amplitudes{}, multipliers{}; // norms and the largest elements
    std::optional<R> t1_diagnostic;
    std::optional<cc::ForbiddenAmplitudes<R>> forbidden, forbidden_multipliers; // with symmetry
    std::optional<CcTriplesRecord<R>> triples;                                  // CCSD(T) only
    // Omega formed again: its norm and <lambda, Omega>, the amplitudes' part of E_rc - E_raw.
    // That of the orbitals is response.energy_correction.
    cc::ResidualTerm<R> residual;

    std::vector<linalg::Matrix<R>> correction; // D(0) over all orbitals of reference.full
    response_gradient::RelaxedDensities<R> response;
    // The checks of the matrices of order one, all passed, in their order, and the occupations of
    // the unrelaxed and of the relaxed matrix.
    std::vector<posthf::DensityCheck<R>> checks;
    std::array<posthf::Occupations<R>, 2> occupations;
    scf_gradient::CorrelatedGradient<R> gradient;

    // Only with max_order 2. No other member refers to it.
    std::optional<CcOrderTwoData<R>> order_two;
};

inline constexpr const char* name_of(cc::GradientModel model) {
    return model == cc::GradientModel::ccsd ? "CCSD" : "CCSD(T)";
}

template <RealScalar R>
response_gradient::CorrelationDensities<R>
response_view(const cc::CorrelatedDensities<R>& densities) {
    response_gradient::CorrelationDensities<R> out;
    out.spin_summed = densities.spin_summed;
    for (std::size_t s = 0; s < densities.correction.size(); ++s)
        out.sets.push_back({densities.correction[s], densities.theta[s]});
    return out;
}

namespace detail {
template <RealScalar R> cc::Amplitudes<R> no_amplitudes(bool closed) {
    const cc::OrbitalCounts none{0, 0};
    return closed ? cc::Amplitudes<R>(none) : cc::Amplitudes<R>(none, none);
}

// Steps 4 to 7: the iterations, E(T) and Omega. The multipliers contain the source of the triples
// whenever the space has a triple; nothing behind this function could see that it is missing.
template <RealScalar R> struct CcSolved {
    cc::Amplitudes<R> t, lambda;
    std::optional<cc::TriplesDerivative<R>> triples;
};
template <RealScalar R>
CcSolved<R> solve_cc(const cc::AoBackend<R>& backend, const cc::WorkingGroup<R>& group,
                     scf::Method method, const CcGradientOptions<R>& options,
                     CcGradientRun<R>& run) {
    constexpr Index listed = 5; // amplitudes in a summary
    const cc::ScfReference<R>& reference = run.reference.active;
    const Index limit = options.amplitudes.memory_limit;
    const auto finite = [](const R& x, const char* what) {
        if (!math::is_finite(x))
            throw Error(ErrorKind::numerical_failure,
                        std::string("CC gradient: nonfinite ") + what);
    };
    cc::Solution<R> ccsd = cc::solve<R>(reference.space, backend, options.amplitudes);
    run.correlation = ccsd.energy;
    run.ccsd_total = run.total = ccsd.total_energy;
    run.amplitude_history = std::move(ccsd.history);
    run.forbidden = cc::check_forbidden<R>(ccsd.amplitudes, reference, group);
    run.amplitudes = cc::summarize<R>(ccsd.amplitudes, reference, listed);
    run.t1_diagnostic = cc::t1_diagnostic<R>(ccsd.amplitudes, method);

    CcSolved<R> out{std::move(ccsd.amplitudes), no_amplitudes<R>(reference.space.closed_shell), {}};
    if (run.model == cc::GradientModel::ccsd_t) {
        const auto storage =
            options.max_order == 2 ? cc::WeightStorage::full : cc::WeightStorage::averaged;
        out.triples.emplace(cc::triples_derivative<R>(reference.space, backend, out.t, storage,
                                                      limit, 0, options.pass_factor));
        const cc::TriplesDerivative<R>& x = *out.triples;
        run.triples = {x.correction,
                       x.connected,
                       x.singles,
                       x.fock,
                       x.second_energy,
                       x.energy_limits,
                       x.smallest_denominator,
                       x.planned_bytes,
                       x.peak_bytes};
        run.total += x.correction;
        finite(run.total, "total energy");
    }

    // Without a triple there are no weights and no source, and the equations are those of CCSD.
    const bool with_source = out.triples && out.triples->weights.bytes() > 0;
    if (with_source != (run.plan.triples > 0))
        throw Error(ErrorKind::internal_error,
                    "CC gradient: the source of the triples does not belong to the space");
    const cc::MultiplierOptions<R> wanted{options.multiplier_residual,
                                          options.multiplier_iterations,
                                          options.amplitudes.diis_size, limit};
    cc::Multipliers<R> solved = cc::solve_multipliers<R>(
        reference.space, backend, out.t, with_source ? &out.triples->source : nullptr, wanted,
        out.triples ? out.triples->weights.bytes() : 0);
    if (out.triples)
        out.triples->source = no_amplitudes<R>(reference.space.closed_shell);
    out.lambda = std::move(solved.lambda);
    run.multiplier_history = std::move(solved.history);
    run.forbidden_multipliers = cc::check_forbidden_multipliers<R>(out.lambda, reference, group);
    run.multipliers = cc::summarize<R>(out.lambda, reference, listed);

    run.residual = cc::residual_term<R>(reference.space, backend, out.t, out.lambda);
    if (!run.amplitude_history.empty() && !(run.residual.residual < options.amplitudes.residual))
        throw Error(ErrorKind::internal_error,
                    "CC gradient: the residual of the amplitudes is not that of the iteration");
    return out;
}
} // namespace detail

// What the matrices of a run have to reproduce, without the sizes of the amplitudes.
template <RealScalar R> cc::GradientEnergies<R> check_energies(const CcGradientRun<R>& run) {
    cc::GradientEnergies<R> energies;
    energies.correlation = run.correlation.total();
    if (run.triples)
        energies.correlation += run.triples->correction;
    energies.amplitudes = run.residual.energy;
    energies.orbitals = run.response.energy_correction;
    energies.total = run.total;
    return energies;
}

// E_raw, E_rc and the gradient of CCSD or CCSD(T). The gradient is evaluated as written and belongs
// to E_rc.
//
// Errors, in this order, which decides between two errors of any kind:
//   1. two methods for one determinant; the formulation, the frozen core, a max_order other than
//      1 and 2;
//   2. the reference; a reduction whose eigenvalues are not those of the SCF;
//   3. the denominators, those of the triples only for CCSD(T); the plan of all phases against the
//      limit, before anything that it counts is reserved; then `planned`;
//   4. the iteration of the amplitudes; amplitudes that the group forbids;
//   5. CCSD(T): the triples, with energies of the two passes that disagree;
//   6. the iteration of the multipliers; multipliers that the group forbids;
//   7. Omega formed again;
//   8. densities, then the checks of the unrelaxed matrix;
//   9. the response, then the checks of the relaxed matrix and the occupations of both;
//  10. the contraction.
// No partial result. `planned`, if given, gets the run with its reference and its plan alone: the
// place for the checks of a path.
template <RealScalar R>
CcGradientRun<R> cc_gradient_run(
    const CorrelatedPoint<R>& point, const CcGradientOptions<R>& options,
    const std::type_identity_t<std::function<void(const CcGradientRun<R>&)>>& planned = {}) {
    const scf_gradient::GradientProblem<R>& given = point.gradient;
    if (given.method != point.options.method)
        throw Error(ErrorKind::internal_error, "CC gradient: two methods for one determinant");
    static_cast<void>(cc::resolve(options.formulation, given.method));
    cc::check_frozen_core(options.frozen_core, given.integrals.n_alpha, given.integrals.n_beta);
    if (options.max_order != 1 && options.max_order != 2)
        throw Error(ErrorKind::internal_error, "CC gradient: density matrices of another order");
    const cc::WorkingGroup<R> group{point.adaptation, point.catalogue};
    const Index limit = options.amplitudes.memory_limit;

    CcGradientRun<R> run;
    run.model = options.model;
    run.reference = cc::make_gradient_reference<R>(given.integrals, point.options, given.result,
                                                   options.formulation, options.frozen_core, group);
    require_same_overlap(given.result, point.reduction, "CC");
    const cc::ScfReference<R>& active = run.reference.active;
    const posthf::SpinReference<R>& full = run.reference.full;
    cc::check_gradient_denominators<R>(active.space, options.model);
    run.plan =
        cc::plan_gradient<R>(run.reference, options.model, options.max_order,
                             shell_ranges(given.basis, given.kind), options.amplitudes.diis_size);
    cc::require_memory(run.plan, limit);
    if (planned)
        planned(run);

    const cc::AoBackend<R> backend(active.one_body.view(), given.integrals.eri);
    detail::CcSolved<R> solved = detail::solve_cc<R>(backend, group, given.method, options, run);

    const R t_sizes = cc::sum_of_magnitudes<R>(solved.t),
            lambda_sizes = cc::sum_of_magnitudes<R>(solved.lambda);
    const auto energies = [&]() -> cc::GradientEnergies<R> {
        auto now = check_energies(run);
        now.t_sizes = t_sizes;
        now.lambda_sizes = lambda_sizes;
        return now;
    };

    // The plan has been compared: connected_blocks has no limit of its own.
    cc::ConnectedBlocks<R> blocks = cc::connected_blocks<R>(active.space, solved.t, solved.lambda);
    cc::CorrelatedDensities<R> densities = cc::over_all_orbitals<R>(
        cc::correlated_densities<R>(active.space, backend, solved.t, solved.lambda, blocks,
                                    solved.triples ? &*solved.triples : nullptr, limit, 0),
        full);
    std::optional<cc::TriplesWeights<R>> weights;
    std::vector<linalg::Matrix<R>> triples_density;
    if (solved.triples) {
        weights = std::move(solved.triples->weights);
        if (options.max_order == 2)
            triples_density = cc::over_all_orbitals<R>(solved.triples->density, full);
    }
    solved.triples.reset();

    const cc::CcDensityMatrices<R> matrices(run.reference, given.integrals, point.reduction);
    const auto passed = [&](std::vector<posthf::DensityCheck<R>> checks) {
        posthf::require_checks<R>(checks, "CC");
        run.checks.insert(run.checks.end(), checks.begin(), checks.end());
    };
    using enum posthf::DensityKind;
    passed(matrices.check_one(unrelaxed, densities.correction, densities.theta, energies()));
    run.response = response_gradient::relaxed_densities<R>(
        response_view(full), response_view(densities), given.integrals, point.reduction,
        point.adaptation,
        {options.response_threshold, options.response_iterations, point.adaptation != nullptr,
         true});
    run.corrected_energy = run.total + run.residual.energy + run.response.energy_correction;
    if (!math::is_finite(run.corrected_energy))
        throw Error(ErrorKind::numerical_failure, "CC gradient: nonfinite corrected energy");
    passed(matrices.check_one(relaxed, run.response.relaxed, densities.theta, energies()));
    run.correction = std::move(densities.correction);
    densities.theta.clear();
    for (const auto kind : {unrelaxed, relaxed}) {
        const auto& d = kind == relaxed ? run.response.relaxed : run.correction;
        posthf::Occupations<R>& found = run.occupations[kind == relaxed ? 1 : 0];
        found = matrices.occupations(d);
        passed(matrices.check_occupations(kind, d, found));
    }

    R residuals = run.residual.residual;
    if (!run.multiplier_history.empty())
        residuals += run.multiplier_history.back().residual;
    run.gradient = contract_correlated<R>(
        point, run.response, name_of(options.model), residuals,
        [&](const std::vector<posthf::ShellRange>& shells) -> cc::PairWeights<R> {
            return cc::PairWeights<R>(active.space, solved.t, solved.lambda, blocks,
                                      weights ? &*weights : nullptr, shells, limit);
        });
    if (options.max_order == 2) {
        if (triples_density.empty())
            for (const auto& d : run.correction)
                triples_density.emplace_back(d.rows(), d.columns());
        run.order_two.emplace(CcOrderTwoData<R>{
            std::move(solved.t), std::move(solved.lambda), std::move(blocks),
            weights ? std::move(*weights) : cc::TriplesWeights<R>(), std::move(triples_density)});
    }
    return run;
}

// The matrices of order two after a run with max_order 2, whose member `order_two` it empties as
// soon as the unrelaxed matrix is filled. One packed matrix exists. `use` gets the unrelaxed one
// when its checks have passed, then the same object updated to the relaxed one. The limits of
// `trace` and `energy_one` are those of the records of the run. A run without that member, thus a
// second call too, averaged weights, a missing record, an empty `use` and parts that do not fit
// together are an internal_error, after which the run is what it was.
template <RealScalar R>
void cc_order_two(
    const CorrelatedPoint<R>& point, CcGradientRun<R>& run,
    const std::type_identity_t<std::function<void(posthf::DensityKind, const rdm::DensityMatrix<R>&,
                                                  const posthf::OrderTwoValues<R>&)>>& use) {
    using enum posthf::DensityKind;
    if (!run.order_two || !use)
        throw Error(ErrorKind::internal_error,
                    "CC gradient: no data for the matrices of order two, or no use for them");
    const cc::CcDensityMatrices<R> matrices(run.reference, point.gradient.integrals,
                                            point.reduction);
    const cc::FrameCorrections<R> corrections{
        matrices.rotate_density(run.correction), matrices.rotate_density(run.response.relaxed),
        matrices.rotate_density(run.order_two->triples_density)};
    const std::span<const posthf::DensityCheck<R>> passed(run.checks); // those of order one
    const auto unrelaxed_limits = posthf::limits_of_order_one(passed, unrelaxed),
               relaxed_limits = posthf::limits_of_order_one(passed, relaxed);
    const CcOrderTwoData<R>& data = *run.order_two;
    auto density = matrices.density_two(
        corrections.unrelaxed, data.amplitudes, data.multipliers, data.blocks,
        run.model == cc::GradientModel::ccsd_t ? &data.weights : nullptr, run.plan.order_two);
    run.order_two.reset();
    const auto energies = check_energies(run);
    const auto check = [&](posthf::DensityKind kind, const posthf::CheckLimits<R>& limits) {
        const auto values = matrices.check_two(kind, density, corrections, limits, energies);
        posthf::require_checks<R>(values.checks, "CC");
        use(kind, density, values);
    };
    check(unrelaxed, unrelaxed_limits);
    matrices.relax(density, corrections.unrelaxed, corrections.relaxed);
    check(relaxed, relaxed_limits);
}

} // namespace mahoqc::app
