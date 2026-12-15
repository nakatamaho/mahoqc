#pragma once
// Included by main.cpp after ../common/scf_driver.hpp and
// ../scf_gradient/gradient.hpp: the extension of the SCF driver that runs the
// geometry optimization of mahoqc-optimize (docs/design/gradients.md,
// "Optimizer (part C)", "The executables" and "Clarified in implementation,
// M5 part C"). The SCF driver converges the first evaluation; this extension
// validates the `optimization` section and the force and displacement
// thresholds before that SCF, computes the first gradient, builds the
// Hartree-Fock provider of scf_gradient and the symmetry constraint, runs
// `optimization`, and writes all results.
#include "mahoqc/core/constants.hpp"
#include "mahoqc/optimization/optimization.hpp"
#include "mahoqc/scf_gradient/optimization_provider.hpp"

#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace {

namespace opt = mahoqc::optimization;

constexpr std::initializer_list<std::string_view> optimize_threshold_names{
    "overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance",
    "max_force", "rms_force", "max_displacement", "rms_displacement"};

// The validated optimization settings and the echo of the `optimization`
// section with its defaults.
template <mahoqc::RealScalar Real> struct OptimizationInput {
    opt::OptimizationSettings<Real> settings;
    JsonValue echo;
    std::array<JsonValue, 4> threshold_echo;
};

// A length quantity {"value": ..., "unit": "bohr" | "angstrom"} in bohr,
// positive and finite.
template <mahoqc::RealScalar Real> Real read_length(const JsonValue& value, const std::string& location) {
    require_known_keys(value, {"value", "unit"}, location);
    const std::string unit = read_string(require_member(value, "unit", location), location + ".unit");
    if (unit != "bohr" && unit != "angstrom") {
        throw_invalid_input(location + ".unit", "Unknown length unit \"" + unit + "\"; the units are angstrom and bohr");
    }
    Real length = io::read_real<Real>(require_member(value, "value", location), location + ".value");
    if (unit == "angstrom") { length = length / mahoqc::constants::UnitConversion<Real>::bohr_to_angstrom(); }
    if (!mahoqc::math::is_finite(length) || !(length > Real(0))) {
        throw_invalid_input(location + ".value", "Expected a positive finite length");
    }
    return length;
}

template <mahoqc::RealScalar Real>
OptimizationInput<Real> read_optimization(const io::Input<Real>& input, const mahoqc::scf::ScfOptions<Real>& options) {
    OptimizationInput<Real> result{opt::default_settings<Real>(), JsonValue::object(), {}};
    auto& s = result.settings;
    JsonValue section = JsonValue::object();
    if (const JsonValue* given = input.echo.find("optimization")) { section = *given; }
    require_known_keys(section,
                       {"max_iterations", "initial_trust_radius", "max_trust_radius", "initial_hessian_scale"},
                       "optimization");
    if (const JsonValue* cap = section.find("max_iterations")) {
        s.max_evaluations = read_integer(*cap, "optimization.max_iterations");
        if (s.max_evaluations < 1) { throw_invalid_input("optimization.max_iterations", "Expected at least 1"); }
        result.echo.add("max_iterations", *cap);
    } else {
        result.echo.add("max_iterations", JsonValue::integer(s.max_evaluations));
    }
    for (const std::string_view key : {"initial_trust_radius", "max_trust_radius"}) {
        Real& target = key == "initial_trust_radius" ? s.initial_trust_radius : s.max_trust_radius;
        if (const JsonValue* given = section.find(key)) {
            target = read_length<Real>(*given, "optimization." + std::string(key));
            result.echo.add(key, *given);
        } else {
            result.echo.add(key, io::quantity(target, "bohr"));
        }
    }
    if (s.initial_trust_radius > s.max_trust_radius) {
        throw_invalid_input("optimization.initial_trust_radius", "The initial trust radius exceeds max_trust_radius");
    }
    if (const JsonValue* given = section.find("initial_hessian_scale")) {
        const std::string location = "optimization.initial_hessian_scale";
        require_known_keys(*given, {"value", "unit"}, location);
        const std::string unit = read_string(require_member(*given, "unit", location), location + ".unit");
        if (unit != "hartree_per_bohr_squared") {
            throw_invalid_input(location + ".unit", "Expected the unit hartree_per_bohr_squared");
        }
        s.initial_hessian_scale = io::read_real<Real>(require_member(*given, "value", location), location + ".value");
        if (!mahoqc::math::is_finite(s.initial_hessian_scale) || !(s.initial_hessian_scale > Real(0))) {
            throw_invalid_input(location + ".value", "Expected a positive finite value");
        }
        result.echo.add("initial_hessian_scale", *given);
    } else {
        result.echo.add("initial_hessian_scale", io::quantity(s.initial_hessian_scale, "hartree_per_bohr_squared"));
    }
    // The force and displacement thresholds. A user force threshold below the
    // orbital-gradient threshold in effect is refused; a default below it is
    // raised to it (clarified in implementation, M5 part C).
    const auto& numerics = input.settings.numerics;
    const std::array<std::string_view, 4> keys{"max_force", "rms_force", "max_displacement", "rms_displacement"};
    const std::array<Real*, 4> targets{&s.max_force, &s.rms_force, &s.max_displacement, &s.rms_displacement};
    for (std::size_t i = 0; i < keys.size(); ++i) {
        const JsonValue* given = numerics.thresholds.find(keys[i]);
        *targets[i] = io::read_threshold(numerics, keys[i], *targets[i]);
        const bool force = i < 2;
        if (force && *targets[i] < options.orbital_gradient) {
            if (given != nullptr) {
                throw_invalid_input(io::member_location("numerics.thresholds", keys[i]),
                                    "The force threshold is below the orbital-gradient threshold " +
                                        mahoqc::format_decimal(options.orbital_gradient));
            }
            *targets[i] = options.orbital_gradient;
        }
        result.threshold_echo[i] = given != nullptr ? *given : io::scalar_value(*targets[i]);
    }
    return result;
}

// The energy object of mahoqc-scf and mahoqc-scf-gradient.
template <mahoqc::RealScalar Real> JsonValue energy_record(const mahoqc::scf::ScfResult<Real>& result) {
    JsonValue energy = JsonValue::object();
    energy.add("total", hartree(result.total));
    energy.add("one_electron", hartree(result.one_electron));
    energy.add("two_electron", hartree(result.two_electron));
    energy.add("nuclear_repulsion", hartree(result.nuclear_repulsion));
    return energy;
}

std::string update_name(opt::HessianUpdate update) {
    switch (update) {
    case opt::HessianUpdate::bfgs: return "bfgs";
    case opt::HessianUpdate::skipped: return "skipped";
    case opt::HessianUpdate::none: break;
    }
    return "none";
}

template <mahoqc::RealScalar Real> JsonValue optional_quantity(const std::optional<Real>& value, std::string_view unit) {
    return value ? io::quantity(*value, unit) : JsonValue();
}

template <mahoqc::RealScalar Real> JsonValue iteration_rows(const std::vector<opt::IterationRow<Real>>& rows) {
    JsonValue list = JsonValue::array();
    for (const auto& row : rows) {
        auto& item = list.append(JsonValue::object());
        item.add("iteration", JsonValue::integer(row.iteration));
        item.add("energy", hartree(row.energy));
        item.add("energy_change", optional_quantity(row.energy_change, "hartree"));
        item.add("max_force", io::quantity(row.measures.max_force, "hartree_per_bohr"));
        item.add("rms_force", io::quantity(row.measures.rms_force, "hartree_per_bohr"));
        item.add("max_displacement", io::quantity(row.measures.max_displacement, "bohr"));
        item.add("rms_displacement", io::quantity(row.measures.rms_displacement, "bohr"));
        item.add("trust_radius", io::quantity(row.trust_radius, "bohr"));
        item.add("ratio", optional_quantity(row.ratio, "dimensionless"));
        item.add("accepted", JsonValue::boolean(row.accepted));
        item.add("hessian_update", JsonValue::string(update_name(row.hessian_update)));
        item.add("scf_iterations", JsonValue::integer(row.inner_iterations));
        item.add("symmetry_defect", optional_quantity(row.symmetry_defect, "hartree_per_bohr"));
        item.add("branch_overlap", optional_quantity(row.branch_overlap, "dimensionless"));
    }
    return list;
}

// Rethrows an error of the first evaluation with its evaluation number and role.
[[noreturn]] void first_evaluation_error(const Error& error) {
    throw Error(error.kind(), std::string("Evaluation 1 (initial point): ") + error.what(), error.location());
}

struct OptimizeExtension {
    static constexpr bool replaces_results = true;
    static constexpr std::initializer_list<std::string_view> threshold_names = optimize_threshold_names;
    static constexpr std::initializer_list<std::string_view> sections = {"optimization"};

    // Validation of the M5 options before the first SCF; the thresholds record
    // and the echo of the thresholds and of the `optimization` section. The
    // validated input is handed to operator() by the SCF driver.
    template <mahoqc::RealScalar Real>
    OptimizationInput<Real> before_scf(const io::Input<Real>& input, const mahoqc::scf::ScfOptions<Real>& options,
                                       io::OutputParts& parts) const {
        const OptimizationInput<Real> read = read_optimization(input, options);
        const auto& s = read.settings;
        parts.thresholds.add("max_force", io::scalar_value(s.max_force));
        parts.thresholds.add("rms_force", io::scalar_value(s.rms_force));
        parts.thresholds.add("max_displacement", io::scalar_value(s.max_displacement));
        parts.thresholds.add("rms_displacement", io::scalar_value(s.rms_displacement));
        auto numerics = member(parts.input, "numerics");
        auto thresholds = member(numerics, "thresholds");
        const std::array<std::string_view, 4> keys{"max_force", "rms_force", "max_displacement", "rms_displacement"};
        for (std::size_t i = 0; i < keys.size(); ++i) { thresholds = with_member(thresholds, keys[i], read.threshold_echo[i]); }
        parts.input = with_member(parts.input, "numerics", with_member(numerics, "thresholds", thresholds));
        parts.input = with_member(parts.input, "optimization", read.echo);
        return read;
    }

    void wrap_scf_error(const Error& error) const { first_evaluation_error(error); }

    template <mahoqc::RealScalar Real>
    std::function<void(JsonValue&)> operator()(const ScfContext<Real>& context,
                                               const OptimizationInput<Real>& read) const {
        namespace grad = mahoqc::scf_gradient;
        const Spatial<Real>& spatial = context.spatial;
        const Spatial<Real>* spatial_record = &context.spatial;
        const bool enabled = spatial.enabled;
        const Index atoms = static_cast<Index>(context.molecule.nuclei().size());

        // The first gradient (evaluation 1), with the covariance check of the
        // working group when symmetry is enabled.
        const grad::GradientProblem<Real> problem{context.molecule, context.basis, context.kind, context.problem,
                                                  context.result, context.options.method,
                                                  context.options.overlap_eigenvalue,
                                                  enabled ? &spatial.working : nullptr, enabled};
        auto first_gradient = std::make_shared<grad::Gradient<Real>>([&] {
            try {
                return grad::hf_gradient(problem);
            } catch (const Error& error) {
                first_evaluation_error(error);
            }
        }());
        const auto counts = context.molecule.electron_counts();
        const bool uhf = context.options.method == mahoqc::scf::Method::uhf;
        const Index k = context.problem.overlap.rows();
        const auto occupied_columns = [&](const mahoqc::linalg::Matrix<Real>& c, Index n) {
            mahoqc::linalg::Matrix<Real> block(c.rows(), n);
            for (Index j = 0; j < n; ++j) {
                for (Index i = 0; i < c.rows(); ++i) { block(i, j) = c(i, j); }
            }
            return block;
        };
        grad::FirstEvaluation<Real> first{context.result.total,
                                          grad::energy_scale(context.result),
                                          first_gradient->total.clone(),
                                          enabled ? first_gradient->diagnostics.symmetry_defect : std::optional<Real>{},
                                          static_cast<Index>(context.result.history.size()),
                                          first_gradient->warnings,
                                          occupied_columns(context.result.coefficients, counts.alpha),
                                          uhf ? std::optional{occupied_columns(context.result.unrestricted->coefficients_beta,
                                                                               counts.beta)}
                                              : std::nullopt,
                                          context.result.labels,
                                          context.result.coefficients.columns(),
                                          k - context.result.coefficients.columns()};

        // The basis at a later geometry: the same input, the basis-set data
        // read once from the data directory.
        struct BasisCache {
            std::optional<mahoqc::basis::BasisSetFile> data;
        };
        auto cache = std::make_shared<BasisCache>();
        const mahoqc::basis::BasisInput basis_input = context.basis_input;
        auto basis_factory = [cache, basis_input](const mahoqc::system::Molecule<Real>& m) -> mahoqc::basis::BasisSet<Real> {
            if (basis_input.name && !cache->data) {
                mahoqc::basis::DataUse scratch;
                const auto directory = mahoqc::basis::find_data_directory(data_location());
                cache->data = mahoqc::basis::read_basis_set(directory, *basis_input.name, scratch);
            }
            return mahoqc::basis::make_basis_set_from_data(m, basis_input, cache->data ? &*cache->data : nullptr);
        };
        mahoqc::scf::ScfOptions<Real> options = context.options;
        options.prepare = nullptr;
        grad::EvaluatorSettings<Real> evaluator_settings{context.molecule, basis_factory, context.kind, options};
        if (enabled) {
            evaluator_settings.working = &spatial.working;
            evaluator_settings.catalogue = &spatial.catalogue;
            evaluator_settings.occupations = spatial.view.fixed;
            evaluator_settings.detected = spatial.projection ? &spatial.parent : nullptr;
            const auto& numerics = context.input.settings.numerics;
            if (numerics.thresholds.find(distance_key) != nullptr) {
                evaluator_settings.detection.distance = io::read_threshold<Real>(numerics, distance_key, Real(0));
            }
        }
        auto evaluator = std::make_shared<grad::HartreeFockEvaluator<Real>>(std::move(evaluator_settings), std::move(first));
        const opt::Provider<Real> provider = grad::make_optimization_provider(evaluator);
        std::optional<opt::SymmetryConstraint<Real>> constraint;
        if (enabled) { constraint = grad::symmetry_constraint(spatial.working, atoms); }
        auto outcome = std::make_shared<opt::OptimizationResult<Real>>(opt::optimize<Real>(provider, read.settings, constraint));

        // The final evaluation: the first one (from the driver) or a record of the evaluator.
        const Index final_number = outcome->final_evaluation_number;
        const grad::EvaluationRecord<Real>* record = evaluator->record(final_number);
        const grad::Gradient<Real>& final_gradient = record ? record->gradient : *first_gradient;
        context.parts.thresholds.add("gradient_symmetry", io::real_value(final_gradient.diagnostics.symmetry_gate));
        context.parts.thresholds.add("energy_resolution", io::real_value(outcome->energy_resolution));

        const mahoqc::scf::ScfResult<Real>* first_result = &context.result;
        const mahoqc::system::Molecule<Real>* first_molecule = &context.molecule;
        const mahoqc::scf::Labels first_labels = context.result.labels;
        io::OutputParts* parts = &context.parts;
        const io::OutputOptions* output = &context.output;
        const JsonValue* basis_json = &context.basis_json;
        const std::string method = context.method;
        return [evaluator, outcome, record, first_gradient, first_result, first_molecule, first_labels, parts, output,
                basis_json, method, spatial_record, enabled, counts, k, atoms](JsonValue& results) -> void {
            const Spatial<Real>& kept = *spatial_record;
            const mahoqc::scf::ScfResult<Real>& final_result = record ? record->result : *first_result;
            const mahoqc::system::Molecule<Real>& final_molecule = record ? record->molecule : *first_molecule;
            const grad::Gradient<Real>& gradient = record ? record->gradient : *first_gradient;
            for (const auto& warning : outcome->warnings) {
                if (std::find(parts->warnings.begin(), parts->warnings.end(), warning) == parts->warnings.end()) {
                    parts->warnings.push_back(warning);
                }
            }
            if (enabled && kept.working.name != "C1" && outcome->search_dimension > 0) {
                parts->warnings.push_back("Symmetric optimization: the result is a stationary point within the "
                                          "symmetric subspace; check its minimum character with frequencies");
            }
            results.add("iterations", iteration_rows(outcome->iterations));
            results.add("final_geometry", geometry_record(final_molecule));
            results.add("final_energy", energy_record(final_result));
            results.add("final_gradient", gradient_quantity(gradient.total));
            JsonValue symmetry = kept.report(first_labels);
            symmetry.add("kept_group", enabled ? JsonValue::string(kept.working.name) : JsonValue());
            symmetry.add("larger_group_detected",
                         record && record->larger_group ? JsonValue::string(*record->larger_group) : JsonValue());
            results.add("symmetry", std::move(symmetry));
            auto& final_scf = results.add("final_scf", JsonValue::object());
            add_scf_results(final_scf, final_result, kept, *parts, *output, *basis_json, counts, k, method, false);
            std::vector<Real> values;
            for (const auto& g : outcome->trajectory) {
                for (Index a = 0; a < g.columns(); ++a) {
                    for (Index d = 0; d < 3; ++d) { values.push_back(g(d, a)); }
                }
            }
            const std::array<Index, 3> shape{3, atoms, static_cast<Index>(outcome->trajectory.size())};
            results.add("trajectory", write_side_car([&]() -> JsonValue {
                return io::side_car_array<Real>({values.data(), values.size()}, shape, "bohr", "trajectory", *output);
            }));
        };
    }
};

} // namespace
