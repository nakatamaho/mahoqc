// The gradient of second order as the method of the evaluator of scf_gradient, for every geometry
// of an optimization or of a finite-difference Hessian (docs/design/mp2-gradients.md,
// "Optimization and frequencies (part E)"): one function for the first and for all later
// evaluations, and the store with their diagnostics.
#pragma once

#include "mp2_gradient.hpp"

#include "mahoqc/scf_gradient/optimization_provider.hpp"

#include <map>
#include <memory>

namespace mahoqc::app {

// These take the places of the warnings of the response, which speak of one determinant.
inline constexpr std::string_view path_negative_curvature_warning =
    "Negative curvature was observed in the response equation at one or more evaluations. Inspect "
    "the flags of the final or reference point separately; optimization lists the flags by row and "
    "frequencies counts the observations at displaced points. Stability was not tested.";
inline constexpr std::string_view path_near_singular_warning =
    "The response appears nearly singular at one or more evaluations. Relaxed density matrices and "
    "natural occupations may be nonunique or inaccurate there. A small residual does not establish "
    "the accuracy of the forces.";

// eps_g = c_S tau_S + c_R tau_R in hartree/bohr, c_S = 2 and c_R = 5 per bohr, with the thresholds
// that are applied: the smaller one of the requested one and the default
// (docs/design/mp2-gradients.md, "Scale of the noise").
template <RealScalar R> R mp2_gradient_noise(const R& orbital_gradient, const R& response) {
    const R scf_part = math::min(orbital_gradient, scf::default_options<R>().orbital_gradient);
    const R response_part =
        math::min(response, response_gradient::default_response_options<R>().threshold);
    return R(2) * scf_part + R(scf_gradient::covariance_response) * response_part;
}

// c_t and c_lambda of the same noise with coupled cluster, whose first-order errors in the
// residuals tau_r and tau_lambda of the amplitudes and of the multipliers are added: 1 per bohr
// each, by decision of the owner of 2026-12-30 (docs/design/cc-gradients.md, "Noise of the
// gradient").
inline constexpr int amplitude_noise = 1, multiplier_noise = 1;

// What is kept of every evaluation. Energies and residuals in hartree.
template <RealScalar R> struct Mp2PathRow {
    Index number;
    std::optional<Index> start;
    R scf_total, total, energy_correction; // total is E_raw
    R condition_residual;                  // r_F
    Index response_iterations, residual_checks;
    R response_residual, largest_multiplier;
    bool negative_curvature, near_singular;
    std::array<std::optional<R>, 2> mixing; // alpha, beta; equal for RHF; none without a cut
};

// Over all rows but that of evaluation 1.
template <RealScalar R> struct Mp2PathSummary {
    Index response_iterations = 0, negative_curvature_points = 0, near_singular_points = 0;
    R response_residual{}, largest_multiplier{}, energy_correction{}, condition_residual{};
    std::optional<R> mixing; // over points and spins; none if no spin has a cut
};

// The diagnostics of one run: a row for every success of the function, and the complete run of the
// start of the latest call and of the latest evaluation, the rule of HartreeFockEvaluator. One
// object, shared by the program and every copy of the function.
//
// An error ends the run: nothing is rolled back, and the store is not for another evaluation. If it
// comes after the function, from the evaluator or its caller, the last row belongs to an evaluation
// that has not been completed. References to rows() hold until the next call of the function,
// pointers of run() until a call releases this run.
template <RealScalar R> class Mp2PathStore {
  public:
    // Releases what the evaluation `number` cannot need, before it calculates anything.
    void begin(Index number, std::optional<Index> start) {
        if (number != std::ssize(rows_) + 1 || start.has_value() != (number > 1) ||
            (start && !runs_.contains(*start)))
            throw Error(ErrorKind::internal_error, "MP2 path: evaluation out of order");
        std::erase_if(runs_, [&](const auto& entry) { return entry.first != start; });
    }
    void finish(Mp2PathRow<R> row, Mp2GradientRun<R> run) {
        runs_.emplace(row.number, std::move(run));
        rows_.push_back(std::move(row));
    }

    const std::vector<Mp2PathRow<R>>& rows() const { return rows_; }
    // Null for a run that was released or never made.
    const Mp2GradientRun<R>* run(Index number) const {
        const auto found = runs_.find(number);
        return found == runs_.end() ? nullptr : &found->second;
    }
    Mp2PathSummary<R> later_evaluations() const {
        Mp2PathSummary<R> out;
        for (const Mp2PathRow<R>& row : rows_) {
            if (row.number == 1)
                continue;
            out.response_iterations += row.response_iterations;
            out.negative_curvature_points += row.negative_curvature ? 1 : 0;
            out.near_singular_points += row.near_singular ? 1 : 0;
            out.response_residual = math::max(out.response_residual, row.response_residual);
            out.largest_multiplier = math::max(out.largest_multiplier, row.largest_multiplier);
            out.energy_correction =
                math::max(out.energy_correction, R(math::abs(row.energy_correction)));
            out.condition_residual = math::max(out.condition_residual, row.condition_residual);
            for (const std::optional<R>& mixing : row.mixing)
                if (mixing)
                    out.mixing = out.mixing ? math::max(*out.mixing, *mixing) : *mixing;
        }
        return out;
    }

  private:
    std::vector<Mp2PathRow<R>> rows_;
    std::map<Index, Mp2GradientRun<R>> runs_;
};

// The frozen and active orbitals of each spin, for ROHF semicanonical ones.
template <RealScalar R>
std::vector<scf_gradient::OrbitalSets<R>> orbital_sets(const posthf::SpinReference<R>& reference) {
    const auto chosen = [](const linalg::Matrix<R>& c, const std::vector<Index>& list) {
        linalg::Matrix<R> out(c.rows(), std::ssize(list));
        for (Index j = 0; j < out.columns(); ++j)
            for (Index i = 0; i < out.rows(); ++i)
                out(i, j) = c(i, list[static_cast<std::size_t>(j)]);
        return out;
    };
    std::vector<scf_gradient::OrbitalSets<R>> out;
    for (const posthf::SpinOrbitals<R>& s : reference.spins)
        out.push_back({chosen(s.coefficients, s.frozen), chosen(s.coefficients, s.active)});
    return out;
}

// PTH-EQ-002 for alpha and beta, none for a spin without a cut. `sets`: those of this geometry, one
// entry for RHF, whose number stands for both spins.
template <RealScalar R>
std::array<std::optional<R>, 2>
path_mixing(std::span<const scf_gradient::OrbitalSets<R>> sets, linalg::ConstMatrixView<R> overlap,
            std::span<const std::optional<scf_gradient::OrbitalSets<R>>> carried) {
    if (carried.size() != sets.size())
        throw Error(ErrorKind::internal_error, "MP2 path: carried orbitals of other spins");
    std::array<std::optional<R>, 2> mixing;
    for (std::size_t s = 0; s < sets.size(); ++s) {
        const auto& [frozen, active] = sets[s];
        if (carried[s].has_value() != (frozen.columns() > 0 && active.columns() > 0))
            throw Error(ErrorKind::internal_error, "MP2 path: another cut than at the start");
        if (carried[s])
            mixing[s] = scf_gradient::core_mixing<R>(frozen, active, overlap, *carried[s]);
    }
    if (sets.size() == 1)
        mixing[1] = mixing[0];
    return mixing;
}

// S = |E_1| + |E_2| + E_nuc + |E_SS| + |E_OS| + |E_S| + sum |2 z g|, the magnitudes from which E_rc
// is accumulated. The function below refuses one that is not finite.
template <RealScalar R>
R path_energy_scale(const scf::ScfResult<R>& scf, const Mp2GradientRun<R>& run) {
    R scale = scf_gradient::energy_scale<R>(scf);
    scale += math::abs(run.energy.same_spin);
    scale += math::abs(run.energy.opposite_spin);
    if (run.energy.open_shell)
        scale += math::abs(run.energy.open_shell->singles);
    scale += run.response.correction_magnitude;
    return scale;
}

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

// The function that the evaluator calls, and the program for evaluation 1. Errors: those of
// mp2_gradient_run in their order; between its plan and its first amplitude, at evaluation 1 the
// plan of the later ones, and at a later one an exchange of frozen and active orbitals; at the end
// a scale S that is not finite. A row is stored after all of them.
template <RealScalar R>
scf_gradient::PathMethod<R> mp2_path_method(const Mp2PathOptions<R>& options,
                                            std::shared_ptr<Mp2PathStore<R>> store) {
    if (!store || options.run.max_order != 1)
        throw Error(ErrorKind::internal_error, "MP2 path: no store, or matrices of order two");
    return [options, store](const scf_gradient::MethodPoint<R>& at) {
        if (at.start.has_value() == at.carried.empty())
            throw Error(ErrorKind::internal_error, "MP2 path: a start without its orbitals");
        store->begin(at.number, at.start);
        const Mp2GradientPoint<R> point{at.problem, at.options, at.reduction, at.adaptation,
                                        at.catalogue};
        std::vector<scf_gradient::OrbitalSets<R>> sets;
        std::array<std::optional<R>, 2> mixing;
        Mp2GradientRun<R> run =
            mp2_gradient_run<R>(point, options.run, [&](const Mp2GradientRun<R>& planned) {
                sets = orbital_sets(planned.reference);
                if (at.start) {
                    mixing = path_mixing<R>(sets, at.problem.integrals.overlap, at.carried);
                    scf_gradient::require_no_exchange<R>(mixing);
                } else if (options.later_without_symmetry) {
                    require_memory(plan_without_symmetry(point, planned),
                                   posthf::memory_limit_bytes(options.run.memory_mib),
                                   " for the displaced points, which run without symmetry");
                }
            });
        const scf::ScfResult<R>& scf = at.problem.result;
        const auto& response = run.response.response;
        const R scale = path_energy_scale(scf, run);
        // Energy and gradient have been tested; the magnitudes of the correction have not.
        if (!math::is_finite(scale))
            throw Error(ErrorKind::numerical_failure, "MP2 path: nonfinite scale of the energy");
        scf_gradient::MethodEvaluation<R> out{
            run.corrected_energy,       scale,
            run.gradient.total.clone(), run.gradient.diagnostics.symmetry_defect,
            run.gradient.warnings,      std::move(sets)};
        if (response.negative_curvature)
            out.warnings.emplace_back(path_negative_curvature_warning);
        if (response.near_singular)
            out.warnings.emplace_back(path_near_singular_warning);
        Mp2PathRow<R> row{at.number,
                          at.start,
                          scf.total,
                          run.energy.total,
                          run.response.energy_correction,
                          run.response.measured.coupling,
                          response.iterations,
                          response.residual_checks,
                          response.residual,
                          response.largest_multiplier,
                          response.negative_curvature,
                          response.near_singular,
                          mixing};
        store->finish(std::move(row), std::move(run));
        return out;
    };
}

} // namespace mahoqc::app
