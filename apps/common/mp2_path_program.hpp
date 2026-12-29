// What mahoqc-optimize and mahoqc-frequencies share for `method.correlation`: the keys, evaluation
// 1 by the function of the path, and the records of a complete run and of a row
// (docs/design/mp2-gradients.md, "Optimization and frequencies (part E)"). Included after
// scf_driver.hpp and ../scf_gradient/gradient.hpp.
#pragma once

// clang-format off: each file uses the ones before it.
#include "gradient_evaluator.hpp"
#include "mp2_path.hpp"

namespace {
#include "reference_checks.hpp"
#include "mp2_report.hpp"
#include "mp2_gradient_report.hpp"
// clang-format on

// Whether a document asks for the longer lists of keys. It decides nothing else and refuses
// nothing: every other document gets the lists, and with them the errors, of a program without MP2.
inline bool asks_for_mp2(const JsonValue& document) {
    if (document.kind() != JsonKind::object)
        return false;
    const JsonValue* method = document.find("method");
    if (method == nullptr || method->kind() != JsonKind::object)
        return false;
    const JsonValue* correlation = method->find("correlation");
    return correlation != nullptr && *correlation == JsonValue::string("mp2");
}

inline void check_path_method_keys(const JsonValue& method) {
    require_known_keys(method, {"name", "correlation", "max_iterations", "guess"}, "method");
    if (const JsonValue* correlation = method.find("correlation")) {
        const std::string name = read_string(*correlation, "method.correlation");
        if (name != "none" && name != "mp2")
            throw_invalid_input("method.correlation", "Expected none or mp2");
    }
}

// The sections `mp2` and `mp2_gradient` and the threshold of the response, in the order of
// mahoqc-mp2-gradient; none without MP2.
template <mahoqc::RealScalar R>
std::optional<app::Mp2PathOptions<R>>
read_path_controls(const io::Input<R>& input, io::OutputParts& parts,
                   const mahoqc::system::Molecule<R>& molecule) {
    const JsonValue* correlation = input.method.find("correlation");
    if (correlation == nullptr || *correlation == JsonValue::string("none"))
        return std::nullopt;
    const Mp2Options mp2 = mp2_controls(input, parts, molecule);
    app::Mp2PathOptions<R> options;
    options.run.frozen_core = mp2.frozen_core;
    options.run.memory_mib = mp2.memory_mib;
    mp2_gradient_controls(input, parts, options.run, [](const JsonValue& echo) {
        if (echo.find("density"))
            throw_invalid_input("mp2_gradient.density",
                                "Density matrices belong to one geometry; mahoqc-mp2-gradient "
                                "gives them");
    });
    return options;
}

// eps_g for the thresholds of a run.
template <mahoqc::RealScalar R>
R path_noise(const mahoqc::scf::ScfOptions<R>& scf, const app::Mp2PathOptions<R>& options) {
    return app::mp2_gradient_noise<R>(scf.orbital_gradient, options.run.response_threshold);
}

// Evaluation 1 by the one function of the path, which goes into `settings` with the noise for all
// later evaluations. An error of this call, and no other one, gets the prefix here. The sentences
// that are the same at every point stand in the warnings where mahoqc-mp2-gradient has them.
template <mahoqc::RealScalar R>
grad::FirstEvaluation<R>
first_mp2_evaluation(const ScfContext<R>& context, const app::Mp2PathOptions<R>& options,
                     const std::shared_ptr<app::Mp2PathStore<R>>& store, const std::string& role,
                     grad::EvaluatorSettings<R>& settings) {
    const auto& spatial = context.spatial;
    const auto problem = gradient_problem(context);
    const auto reduction =
        mahoqc::scf::reduce_overlap<R>(context.problem.overlap, context.options.overlap_eigenvalue);
    settings.method = app::mp2_path_method<R>(options, store);
    settings.gradient_noise = path_noise(context.options, options);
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
    const auto method = context.options.method;
    auto& warnings = point.warnings;
    if (method == mahoqc::scf::Method::rohf) {
        warnings.insert(warnings.begin(), rohf_mp2_warnings.begin(), rohf_mp2_warnings.end());
    } else {
        const auto of_gradient = std::ssize(store->run(1)->gradient.warnings);
        warnings.insert(warnings.begin() + of_gradient,
                        stability_warning(method == mahoqc::scf::Method::uhf));
    }
    auto first = reference_state(context, point.energy, point.energy_scale,
                                 std::move(point.gradient), point.symmetry_defect, warnings);
    first.sets = std::move(point.sets);
    return first;
}

// ---- output ------------------------------------------------------------------------------------

// `mp2` and `mp2_gradient` of one complete run, `gradient_terms` its last member, and all
// thresholds of the point. `frame` as in DensityParts.
struct PathRecords {
    JsonValue mp2, mp2_gradient;
};
template <mahoqc::RealScalar R>
PathRecords path_records(const app::Mp2GradientRun<R>& run, const std::array<Index, 2>& occupied,
                         JsonValue frame, const R& noise, JsonValue& thresholds) {
    PathRecords records;
    records.mp2 = mp2_record(run.energy, occupied, thresholds);
    DensityParts density;
    density.frame = std::move(frame);
    add_checks(density.checks, density.limits, run.checks);
    records.mp2_gradient = mp2_gradient_record(run, std::move(density), thresholds);
    records.mp2_gradient.add("gradient_terms", gradient_terms_record(run.gradient));
    thresholds.add("gradient_noise", io::scalar_value(noise));
    return records;
}

// The energies of the determinant, then E_raw and E_rc.
template <mahoqc::RealScalar R>
JsonValue path_energy_record(const mahoqc::scf::ScfResult<R>& result,
                             const app::Mp2GradientRun<R>& run) {
    auto energy = energy_record(result);
    energy.add("mp2_total", hartree(run.energy.total));
    energy.add("mp2_corrected", hartree(run.corrected_energy));
    return energy;
}

template <mahoqc::RealScalar R> JsonValue mixing_quantity(const std::optional<R>& mixing) {
    return mixing ? io::quantity(*mixing, dimensionless) : JsonValue();
}

} // namespace
