// The gradient of CCSD or CCSD(T) along a path (correlated_path.hpp; docs/design/cc-gradients.md,
// "Optimization and frequencies (part F)"). Amplitudes start from zero and multipliers from the
// amplitudes at every geometry, so that no point depends on the solution of another one.
#pragma once

#include "cc_gradient.hpp"
#include "correlated_path.hpp"

namespace mahoqc::app {

// This takes the place of the warning of mahoqc-cc-gradient, which speaks of one solution.
inline constexpr std::string_view path_solution_warning =
    "The coupled-cluster solution was reached from zero amplitudes at every evaluation; no check "
    "identifies it among several solutions or shows that all evaluations follow the same one.";

// c_t and c_lambda, 1 per bohr each: the first-order errors of the gradient in the residuals tau_r
// of the amplitudes and tau_lambda of the multipliers, by decision of the owner of 2026-12-30
// (docs/design/cc-gradients.md, "Noise of the gradient").
inline constexpr int amplitude_noise = 1, multiplier_noise = 1;

// eps_g = c_S tau_S + c_R tau_R + c_t tau_r + c_lambda tau_lambda in hartree/bohr. The thresholds
// of `options` are those in effect.
template <RealScalar R>
R cc_gradient_noise(const R& orbital_gradient, const CcGradientOptions<R>& options) {
    return scf_and_response_noise<R>(orbital_gradient, options.response_threshold) +
           R(amplitude_noise) * options.amplitudes.residual +
           R(multiplier_noise) * options.multiplier_residual;
}

// The norms of the amplitudes and of the multipliers, singles and doubles, as cc::summarize.
template <RealScalar R> struct CcNorms {
    std::array<R, 2> amplitudes{}, multipliers{};
};

template <RealScalar R> struct CcPathRow : PathRow<R> {
    R ccsd_total; // hartree; `total` is that of the model
    Index amplitude_iterations;
    R amplitude_residual; // of Omega formed again, hartree
    Index multiplier_iterations;
    std::optional<R> multiplier_residual; // of the last evaluation; none without an excitation
    CcNorms<R> norms;
};

template <RealScalar R> struct CcPathSummary : PathSummary<R> {
    Index amplitude_iterations = 0, multiplier_iterations = 0;
    R amplitude_residual{}, multiplier_residual{};
    CcNorms<R> norm_changes; // largest magnitudes of the changes from evaluation 1

    void add(const CcPathRow<R>& row, const CcPathRow<R>& first) {
        PathSummary<R>::add(row, first);
        amplitude_iterations += row.amplitude_iterations;
        multiplier_iterations += row.multiplier_iterations;
        amplitude_residual = math::max(amplitude_residual, row.amplitude_residual);
        if (row.multiplier_residual)
            multiplier_residual = math::max(multiplier_residual, *row.multiplier_residual);
        for (const auto part : {&CcNorms<R>::amplitudes, &CcNorms<R>::multipliers})
            for (std::size_t k = 0; k < 2; ++k) {
                R& largest = (norm_changes.*part)[k];
                largest = math::max(largest,
                                    R(math::abs(R((row.norms.*part)[k] - (first.norms.*part)[k]))));
            }
    }
};

template <RealScalar R> struct CcPathModel {
    using Options = CcGradientOptions<R>;
    using Run = CcGradientRun<R>;
    using Row = CcPathRow<R>;
    using Summary = CcPathSummary<R>;
    static constexpr std::string_view name = "CC";

    static Index max_order(const Options& options) { return options.max_order; }
    static Run run(const CorrelatedPoint<R>& point, const Options& options,
                   const std::function<void(const Run&)>& planned) {
        return cc_gradient_run<R>(point, options, planned);
    }
    static const posthf::SpinReference<R>& reference(const Run& run) { return run.reference.full; }
    // The plans know no species: that of evaluation 1 is that of all points.
    static void check_later(const CorrelatedPoint<R>&, const Run&, const Options&) {}
    static const R& total(const Run& run) { return run.total; }
    static R energy_correction(const Run& run) {
        return run.residual.energy + run.response.energy_correction;
    }
    // |E_1| + |E_2| + E_nuc, the magnitudes of the parts of the CCSD energy and of the triples, and
    // those of the terms of <lambda, Omega> and of 2 z f.
    static R scale(const scf::ScfResult<R>& scf, const Run& run) {
        R scale = scf_gradient::energy_scale<R>(scf);
        for (const R& part :
             {run.correlation.singles, run.correlation.same_spin, run.correlation.opposite_spin})
            scale += math::abs(part);
        if (run.triples)
            for (const R& part : {run.triples->connected, run.triples->singles, run.triples->fock})
                scale += math::abs(part);
        scale += run.residual.magnitude;
        scale += run.response.correction_magnitude;
        return scale;
    }
    static Row row(PathRow<R> common, const Run& run) {
        const auto& steps = run.multiplier_history;
        return {std::move(common),
                run.ccsd_total,
                std::ssize(run.amplitude_history),
                run.residual.residual,
                std::ssize(steps),
                steps.empty() ? std::nullopt : std::optional<R>(steps.back().residual),
                {{run.amplitudes.singles_norm, run.amplitudes.doubles_norm},
                 {run.multipliers.singles_norm, run.multipliers.doubles_norm}}};
    }
};
template <RealScalar R> using CcPathStore = PathStore<R, CcPathModel<R>>;

template <RealScalar R>
scf_gradient::PathMethod<R> cc_path_method(const CcGradientOptions<R>& options,
                                           std::shared_ptr<CcPathStore<R>> store) {
    return correlated_path_method<R, CcPathModel<R>>(options, std::move(store));
}

} // namespace mahoqc::app
