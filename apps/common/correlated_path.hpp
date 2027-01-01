// The gradient of a correlated energy as the method of the evaluator of scf_gradient, for every
// geometry of an optimization or of a finite-difference Hessian: one function for the first and for
// all later evaluations, and the store with their diagnostics (docs/design/mp2-gradients.md,
// "Optimization and frequencies (part E)"; docs/design/cc-gradients.md, "Optimization and
// frequencies (part F)"). Nothing here knows a method; mp2_path.hpp and cc_path.hpp supply one.
#pragma once

#include "correlated_run.hpp"

#include "mahoqc/scf_gradient/optimization_provider.hpp"

#include <array>
#include <map>
#include <memory>
#include <optional>
#include <utility>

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

// c_S tau_S + c_R tau_R in hartree/bohr, c_S = 2 and c_R = 5 per bohr, with the thresholds that are
// applied: the smaller one of the requested one and the default (docs/design/mp2-gradients.md,
// "Scale of the noise").
template <RealScalar R> R scf_and_response_noise(const R& orbital_gradient, const R& response) {
    const R scf_part = math::min(orbital_gradient, scf::default_options<R>().orbital_gradient);
    const R response_part =
        math::min(response, response_gradient::default_response_options<R>().threshold);
    return R(2) * scf_part + R(scf_gradient::covariance_response) * response_part;
}

// What is kept of every evaluation with any method. Energies and residuals in hartree.
template <RealScalar R> struct PathRow {
    Index number;
    std::optional<Index> start;
    R scf_total, total, energy_correction; // total is E_raw; E_rc - E_raw
    R condition_residual;                  // r_F
    Index response_iterations, residual_checks;
    R response_residual, largest_multiplier;
    bool negative_curvature, near_singular;
    std::array<std::optional<R>, 2> mixing; // alpha, beta; equal for RHF; none without a cut
};

// Over all rows but that of evaluation 1, which `add` gets as `first`.
template <RealScalar R> struct PathSummary {
    Index response_iterations = 0, negative_curvature_points = 0, near_singular_points = 0;
    R response_residual{}, largest_multiplier{}, energy_correction{}, condition_residual{};
    std::optional<R> mixing; // over points and spins; none if no spin has a cut

    void add(const PathRow<R>& row, const PathRow<R>& /*first*/) {
        response_iterations += row.response_iterations;
        negative_curvature_points += row.negative_curvature ? 1 : 0;
        near_singular_points += row.near_singular ? 1 : 0;
        response_residual = math::max(response_residual, row.response_residual);
        largest_multiplier = math::max(largest_multiplier, row.largest_multiplier);
        energy_correction = math::max(energy_correction, R(math::abs(row.energy_correction)));
        condition_residual = math::max(condition_residual, row.condition_residual);
        for (const std::optional<R>& x : row.mixing)
            if (x)
                mixing = mixing ? math::max(*mixing, *x) : *x;
    }
};

// The diagnostics of one run: a row for every success of the function, and the complete run of the
// start of the latest call and of the latest evaluation, the rule of HartreeFockEvaluator. One
// object, shared by the program and every copy of the function. For `Model` see
// correlated_path_method.
//
// An error ends the run: nothing is rolled back, and the store is not for another evaluation. If it
// comes after the function, from the evaluator or its caller, the last row belongs to an evaluation
// that has not been completed. References to rows() hold until the next call of the function,
// pointers of run() until a call releases this run.
template <RealScalar R, class Model> class PathStore {
  public:
    using Run = typename Model::Run;
    using Row = typename Model::Row;

    // Releases what the evaluation `number` cannot need, before it calculates anything.
    void begin(Index number, std::optional<Index> start) {
        if (number != std::ssize(rows_) + 1 || start.has_value() != (number > 1) ||
            (start && !runs_.contains(*start)))
            throw Error(ErrorKind::internal_error,
                        std::string(Model::name) + " path: evaluation out of order");
        std::erase_if(runs_, [&](const auto& entry) { return entry.first != start; });
    }
    void finish(Row row, Run run) {
        runs_.emplace(row.number, std::move(run));
        rows_.push_back(std::move(row));
    }

    const std::vector<Row>& rows() const { return rows_; }
    // Null for a run that was released or never made.
    const Run* run(Index number) const {
        const auto found = runs_.find(number);
        return found == runs_.end() ? nullptr : &found->second;
    }
    typename Model::Summary later_evaluations() const {
        typename Model::Summary out;
        for (const Row& row : rows_)
            if (row.number != 1)
                out.add(row, rows_.front());
        return out;
    }

  private:
    std::vector<Row> rows_;
    std::map<Index, Run> runs_;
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
// entry for RHF, whose number stands for both spins. `method` is the name in the texts.
template <RealScalar R>
std::array<std::optional<R>, 2>
path_mixing(std::span<const scf_gradient::OrbitalSets<R>> sets, linalg::ConstMatrixView<R> overlap,
            std::span<const std::optional<scf_gradient::OrbitalSets<R>>> carried,
            std::string_view method) {
    if (carried.size() != sets.size())
        throw Error(ErrorKind::internal_error,
                    std::string(method) + " path: carried orbitals of other spins");
    std::array<std::optional<R>, 2> mixing;
    for (std::size_t s = 0; s < sets.size(); ++s) {
        const auto& [frozen, active] = sets[s];
        if (carried[s].has_value() != (frozen.columns() > 0 && active.columns() > 0))
            throw Error(ErrorKind::internal_error,
                        std::string(method) + " path: another cut than at the start");
        if (carried[s])
            mixing[s] = scf_gradient::core_mixing<R>(frozen, active, overlap, *carried[s]);
    }
    if (sets.size() == 1)
        mixing[1] = mixing[0];
    return mixing;
}

// The function that the evaluator calls, and the program for evaluation 1. `Model` has the types
// Options, Run, Row and Summary, the name of the method for the texts, and
//   max_order(options)            that of the density matrices, which must be one;
//   run(point, options, planned)  the common run of the method for one geometry;
//   reference(run)                its posthf::SpinReference, there when `planned` is called;
//   check_later(point, run, options)
//       refuses at evaluation 1, with the plan alone, what a later one could not do;
//   total(run), energy_correction(run)  E_raw and E_rc - E_raw;
//   scale(scf, run)               S, the magnitudes from which E_rc is accumulated;
//   row(common, run)              the row with what the method adds to it.
// Errors: those of the run in their order; between its plan and its first amplitude those of
// check_later or, at a later evaluation, an exchange of frozen and active orbitals; at the end a
// scale S that is not finite. A row is stored after all of them.
template <RealScalar R, class Model>
scf_gradient::PathMethod<R> correlated_path_method(const typename Model::Options& options,
                                                   std::shared_ptr<PathStore<R, Model>> store) {
    if (!store || Model::max_order(options) != 1)
        throw Error(ErrorKind::internal_error,
                    std::string(Model::name) + " path: no store, or matrices of order two");
    return [options, store](const scf_gradient::MethodPoint<R>& at) {
        if (at.start.has_value() == at.carried.empty())
            throw Error(ErrorKind::internal_error,
                        std::string(Model::name) + " path: a start without its orbitals");
        store->begin(at.number, at.start);
        const CorrelatedPoint<R> point{at.problem, at.options, at.reduction, at.adaptation,
                                       at.catalogue};
        std::vector<scf_gradient::OrbitalSets<R>> sets;
        std::array<std::optional<R>, 2> mixing;
        typename Model::Run run =
            Model::run(point, options, [&](const typename Model::Run& planned) {
                sets = orbital_sets(Model::reference(planned));
                if (at.start) {
                    mixing =
                        path_mixing<R>(sets, at.problem.integrals.overlap, at.carried, Model::name);
                    scf_gradient::require_no_exchange<R>(mixing);
                } else {
                    Model::check_later(point, planned, options);
                }
            });
        const scf::ScfResult<R>& scf = at.problem.result;
        const auto& response = run.response.response;
        const R scale = Model::scale(scf, run);
        // Energy and gradient have been tested; the magnitudes of the correction have not.
        if (!math::is_finite(scale))
            throw Error(ErrorKind::numerical_failure,
                        std::string(Model::name) + " path: nonfinite scale of the energy");
        scf_gradient::MethodEvaluation<R> out{
            run.corrected_energy,       scale,
            run.gradient.total.clone(), run.gradient.diagnostics.symmetry_defect,
            run.gradient.warnings,      std::move(sets)};
        if (response.negative_curvature)
            out.warnings.emplace_back(path_negative_curvature_warning);
        if (response.near_singular)
            out.warnings.emplace_back(path_near_singular_warning);
        auto row =
            Model::row(PathRow<R>{at.number, at.start, scf.total, Model::total(run),
                                  Model::energy_correction(run), run.response.measured.coupling,
                                  response.iterations, response.residual_checks, response.residual,
                                  response.largest_multiplier, response.negative_curvature,
                                  response.near_singular, mixing},
                       run);
        store->finish(std::move(row), std::move(run));
        return out;
    };
}

} // namespace mahoqc::app
