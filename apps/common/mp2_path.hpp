// The gradient of second order along a path (correlated_path.hpp; docs/design/mp2-gradients.md,
// "Optimization and frequencies (part E)").
#pragma once

#include "correlated_path.hpp"
#include "mp2_gradient.hpp"

namespace mahoqc::app {

// eps_g in hartree/bohr with the thresholds that are applied.
template <RealScalar R> R mp2_gradient_noise(const R& orbital_gradient, const R& response) {
    return scf_and_response_noise<R>(orbital_gradient, response);
}

template <RealScalar R> using Mp2PathRow = PathRow<R>;
template <RealScalar R> using Mp2PathSummary = PathSummary<R>;

// The plan of the same counts without symmetry: that of the energy is another one, those of the
// other phases know no species.
template <RealScalar R>
Mp2GradientPlan plan_without_symmetry(const Mp2GradientPoint<R>& point,
                                      const Mp2GradientRun<R>& run) {
    Mp2GradientPlan plan = run.plan;
    if (point.adaptation == nullptr)
        return plan;
    posthf::SpinReference<R> bare;
    bare.method = run.reference.method;
    bare.spin_summed = run.reference.spin_summed;
    for (const posthf::SpinOrbitals<R>& s : run.reference.spins) {
        posthf::SpinOrbitals<R> out;
        out.coefficients = s.coefficients.clone();
        out.energies = s.energies.clone();
        out.fock = linalg::Matrix<R>(s.fock.rows(), s.fock.columns()); // its shape alone counts
        out.occupied = s.occupied;
        out.frozen = s.frozen;
        out.active = s.active;
        bare.spins.push_back(std::move(out));
    }
    plan.energy = posthf::plan_mp2_energy<R>(
        {point.gradient.integrals, point.gradient.result, point.options, nullptr, nullptr}, bare);
    return plan;
}

template <RealScalar R> struct Mp2PathOptions {
    Mp2GradientOptions<R> run; // of every evaluation; order one
    // Whether later evaluations run without symmetry although the first one may have it, as those
    // of mahoqc-frequencies: the first one refuses a limit that is too small for them.
    bool later_without_symmetry = false;
};

template <RealScalar R> struct Mp2PathModel {
    using Options = Mp2PathOptions<R>;
    using Run = Mp2GradientRun<R>;
    using Row = Mp2PathRow<R>;
    using Summary = Mp2PathSummary<R>;
    static constexpr std::string_view name = "MP2";

    static Index max_order(const Options& options) { return options.run.max_order; }
    static Run run(const CorrelatedPoint<R>& point, const Options& options,
                   const std::function<void(const Run&)>& planned) {
        return mp2_gradient_run<R>(point, options.run, planned);
    }
    static const posthf::SpinReference<R>& reference(const Run& run) { return run.reference; }
    static void check_later(const CorrelatedPoint<R>& point, const Run& planned,
                            const Options& options) {
        if (options.later_without_symmetry)
            require_memory(plan_without_symmetry(point, planned),
                           posthf::memory_limit_bytes(options.run.memory_mib),
                           " for the displaced points, which run without symmetry");
    }
    static const R& total(const Run& run) { return run.energy.total; }
    static const R& energy_correction(const Run& run) { return run.response.energy_correction; }
    // |E_1| + |E_2| + E_nuc + |E_SS| + |E_OS| + |E_S| + sum |2 z g|.
    static R scale(const scf::ScfResult<R>& scf, const Run& run) {
        R scale = scf_gradient::energy_scale<R>(scf);
        scale += math::abs(run.energy.same_spin);
        scale += math::abs(run.energy.opposite_spin);
        if (run.energy.open_shell)
            scale += math::abs(run.energy.open_shell->singles);
        scale += run.response.correction_magnitude;
        return scale;
    }
    static Row row(PathRow<R> common, const Run&) { return common; }
};
template <RealScalar R> using Mp2PathStore = PathStore<R, Mp2PathModel<R>>;

template <RealScalar R>
scf_gradient::PathMethod<R> mp2_path_method(const Mp2PathOptions<R>& options,
                                            std::shared_ptr<Mp2PathStore<R>> store) {
    return correlated_path_method<R, Mp2PathModel<R>>(options, std::move(store));
}

} // namespace mahoqc::app
