// What mahoqc-optimize and mahoqc-frequencies share for `method.correlation`: the keys, evaluation
// 1 by the function of the path, and the interface through which both programs use a method
// (docs/design/mp2-gradients.md, "Optimization and frequencies (part E)", and
// docs/design/cc-gradients.md, "Optimization and frequencies (part F)"). Included after
// scf_driver.hpp and ../scf_gradient/gradient.hpp. The methods are in mp2_path_program.hpp and
// cc_path_program.hpp, and path_programs.hpp chooses.
#pragma once

// clang-format off: each file uses the ones before it.
#include "gradient_evaluator.hpp"
#include "correlated_path.hpp"

#include "mahoqc/posthf/density_matrices.hpp"

#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace {
#include "reference_checks.hpp"
#include "correlated_report.hpp"
// clang-format on

// What the outputs have of one complete run: the members that mp2 or cc and mp2_gradient or
// cc_gradient of a program for one geometry have, `gradient_terms` the last one of the second.
template <mahoqc::RealScalar R> struct PathPoint {
    R total, corrected;                                          // E_raw, E_rc, hartree
    const mahoqc::scf_gradient::CorrelatedGradient<R>* gradient; // of the store
    JsonValue energy_parts, gradient_record;
};

// A method of correlation with its input and the diagnostics of one run.
template <mahoqc::RealScalar R> class PathProgram {
  public:
    PathProgram() = default;
    PathProgram(const PathProgram&) = delete;
    PathProgram& operator=(const PathProgram&) = delete;
    virtual ~PathProgram() = default;

    // "mp2" or "cc", in the names of the members: mp2, mp2_gradient, mp2_total.
    virtual std::string name() const = 0;
    // eps_g for the thresholds that are known: after `complete` those in effect.
    virtual R noise(const mahoqc::scf::ScfOptions<R>& scf) const = 0;
    // Directly after the first SCF: thresholds whose defaults need the number of retained
    // orbitals, with the echo. Whether there are any.
    virtual bool complete(const io::Input<R>&, Index /*retained*/, io::OutputParts&) {
        return false;
    }
    // The one function of the run.
    virtual grad::PathMethod<R> method() const = 0;
    // Adds the sentences that are the same at every point to the warnings of evaluation 1, where
    // the program for one geometry has them.
    virtual void add_warnings(std::vector<std::string>& warnings,
                              mahoqc::scf::Method method) const = 0;
    // Of a row and of `displacements`.
    virtual JsonValue row(Index number) const = 0;
    virtual JsonValue later_evaluations() const = 0;
    // The point of an evaluation whose complete run is kept, with all its thresholds. `frame` as
    // in DensityParts.
    virtual PathPoint<R> point(Index number, const std::array<Index, 2>& occupied, JsonValue frame,
                               const R& noise, JsonValue& thresholds) const = 0;
};

// The text of `method.correlation`, empty if there is none. It decides which lists of keys a
// document gets and refuses nothing: every document without a known method gets the lists, and with
// them the errors, of a program without one.
inline std::string correlation_of(const JsonValue& method) {
    if (method.kind() != JsonKind::object)
        return "";
    const JsonValue* correlation = method.find("correlation");
    return correlation != nullptr && correlation->kind() == JsonKind::string
               ? read_string(*correlation, "method.correlation")
               : "";
}
enum class PathMethodKind { none, mp2, cc };
inline PathMethodKind path_method_of(const std::string& correlation) {
    return correlation == "mp2"                                ? PathMethodKind::mp2
           : correlation == "ccsd" || correlation == "ccsd(t)" ? PathMethodKind::cc
                                                               : PathMethodKind::none;
}
inline PathMethodKind asked_method(const JsonValue& document) {
    if (document.kind() != JsonKind::object)
        return PathMethodKind::none;
    const JsonValue* method = document.find("method");
    return method == nullptr ? PathMethodKind::none : path_method_of(correlation_of(*method));
}

inline void check_path_method_keys(const JsonValue& method) {
    require_known_keys(method, {"name", "correlation", "max_iterations", "guess"}, "method");
    if (const JsonValue* correlation = method.find("correlation")) {
        const std::string name = read_string(*correlation, "method.correlation");
        if (name != "none" && path_method_of(name) == PathMethodKind::none)
            throw_invalid_input("method.correlation", "Expected none, mp2, ccsd or ccsd(t)");
    }
}

// `density` in mp2_gradient or cc_gradient of a path.
inline void refuse_density(const JsonValue& echo, const std::string& section,
                           const std::string& program) {
    if (echo.find("density"))
        throw_invalid_input(io::member_location(section, "density"),
                            "Density matrices belong to one geometry; " + program + " gives them");
}

// Evaluation 1 by the one function of the path, which goes into `settings` with the noise for all
// later evaluations. An error of this call, and no other one, gets the prefix here.
template <mahoqc::RealScalar R>
grad::FirstEvaluation<R>
first_correlated_evaluation(const ScfContext<R>& context, const PathProgram<R>& path,
                            const std::string& role, grad::EvaluatorSettings<R>& settings) {
    const auto& spatial = context.spatial;
    const auto problem = gradient_problem(context);
    const auto reduction =
        mahoqc::scf::reduce_overlap<R>(context.problem.overlap, context.options.overlap_eigenvalue);
    settings.method = path.method();
    settings.gradient_noise = path.noise(context.options);
    auto point = [&] {
        try {
            return settings.method({1,
                                    std::nullopt,
                                    problem,
                                    context.options,
                                    reduction,
                                    spatial.enabled ? &spatial.adapted : nullptr,
                                    spatial.enabled ? &spatial.catalogue : nullptr,
                                    {}});
        } catch (const Error& error) {
            first_evaluation_error(role, error);
        }
    }();
    path.add_warnings(point.warnings, context.options.method);
    auto first = reference_state(context, point.energy, point.energy_scale,
                                 std::move(point.gradient), point.symmetry_defect, point.warnings);
    first.sets = std::move(point.sets);
    return first;
}

// ---- output ------------------------------------------------------------------------------------

// The energies of the determinant, then E_raw and E_rc.
template <mahoqc::RealScalar R>
JsonValue path_energy_record(const mahoqc::scf::ScfResult<R>& result, const std::string& name,
                             const R& total, const R& corrected) {
    auto energy = energy_record(result);
    energy.add(name + "_total", hartree(total));
    energy.add(name + "_corrected", hartree(corrected));
    return energy;
}

template <mahoqc::RealScalar R> JsonValue mixing_quantity(const std::optional<R>& mixing) {
    return mixing ? io::quantity(*mixing, dimensionless) : JsonValue();
}

// The members of a row that every method has: the energies first, the observations and the mixing
// last. `add_method` adds between them what the method has besides.
template <mahoqc::RealScalar R, class Add>
JsonValue common_row(const app::PathRow<R>& row, const Add& add_method) {
    auto record = JsonValue::object();
    record.add("scf_total", hartree(row.scf_total));
    record.add("total", hartree(row.total));
    record.add("energy_correction", hartree(row.energy_correction));
    add_method(record);
    record.add("response_iterations", JsonValue::integer(row.response_iterations));
    record.add("response_residual", hartree(row.response_residual));
    record.add("negative_curvature_observed", JsonValue::boolean(row.negative_curvature));
    record.add("near_singular_observed", JsonValue::boolean(row.near_singular));
    auto& mixing = record.add("frozen_active_mixing", JsonValue::object());
    for (std::size_t s = 0; s < row.mixing.size(); ++s)
        mixing.add(spin_names[s], mixing_quantity(row.mixing[s]));
    return record;
}

// Those of `displacements`: evaluation 1 is not among them.
template <mahoqc::RealScalar R>
void add_common_summary(JsonValue& record, const app::PathSummary<R>& later) {
    record.add("total_response_iterations", JsonValue::integer(later.response_iterations));
    record.add("max_response_residual", hartree(later.response_residual));
    record.add("max_multiplier", io::quantity(later.largest_multiplier, dimensionless));
    record.add("max_energy_correction", hartree(later.energy_correction));
    record.add("max_condition_residual", hartree(later.condition_residual));
    record.add("max_frozen_active_mixing", mixing_quantity(later.mixing));
    record.add("negative_curvature_points", JsonValue::integer(later.negative_curvature_points));
    record.add("near_singular_points", JsonValue::integer(later.near_singular_points));
}

// The records of the checks of a run with order one.
template <mahoqc::RealScalar R, class Run>
DensityParts path_density(const Run& run, JsonValue frame) {
    DensityParts density;
    density.frame = std::move(frame);
    add_checks<R>(density.checks, density.limits, run.checks);
    return density;
}

template <class Run> const Run& kept_run(const Run* run, std::string_view method) {
    if (run == nullptr)
        throw Error(ErrorKind::internal_error,
                    std::string(method) + " path: the final evaluation was released");
    return *run;
}

} // namespace
