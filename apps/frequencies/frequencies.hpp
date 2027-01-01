#pragma once
#include "../common/path_programs.hpp"
#include "mahoqc/scf_gradient/frequencies_provider.hpp"

namespace {
namespace freq = mahoqc::frequencies;
namespace sys = mahoqc::system;
constexpr std::initializer_list<std::string_view> frequency_threshold_names{
    "overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance",
    "finite_difference_step"};
constexpr std::initializer_list<std::string_view> frequency_mp2_threshold_names{
    "overlap_eigenvalue", "energy_change",          "orbital_gradient",
    "symmetry_distance",  "finite_difference_step", "mp2_response"};
constexpr std::initializer_list<std::string_view> frequency_cc_threshold_names{
    "overlap_eigenvalue", "energy_change",          "orbital_gradient",
    "symmetry_distance",  "finite_difference_step", "cc_residual",
    "cc_energy_change",   "cc_multipliers",         "cc_response"};

std::filesystem::path isotope_directory() {
    if (const char* value = std::getenv("MAHOQC_ISOTOPE_DATA_DIR")) {
        if (std::filesystem::path(value).is_absolute())
            return value;
        throw_invalid_input("frequencies.masses",
                            "MAHOQC_ISOTOPE_DATA_DIR must be an absolute path");
    }
    const auto location = data_location();
    if (!location.executable_path)
        throw Error(ErrorKind::io_failure, "Cannot locate isotope directory", "frequencies.masses");
    const auto relative =
        std::filesystem::path(location.relative_data_path).parent_path().parent_path();
    return std::filesystem::path(*location.executable_path).parent_path() / relative / "isotopes";
}

template <mahoqc::RealScalar R> struct FrequencyInput {
    R step;
    std::vector<sys::AtomicMass<R>> masses;
    std::shared_ptr<PathProgram<R>> path{}; // null without correlation
};

template <mahoqc::RealScalar R>
FrequencyInput<R> read_frequencies(const io::Input<R>& input, io::OutputParts& parts,
                                   const sys::Molecule<R>& molecule) {
    const auto& numerics = input.settings.numerics;
    const R h = io::read_threshold(numerics, "finite_difference_step", freq::default_step<R>());
    if (h < R(16) * mahoqc::math::sqrt(mahoqc::scalar_traits<R>::epsilon()) || h > R(1) / R(10)) {
        throw_invalid_input("numerics.thresholds.finite_difference_step",
                            "Expected a step from 16 sqrt(epsilon) to 0.1 bohr");
    }
    auto echo = member(parts.input, "numerics");
    auto thresholds = member(echo, "thresholds");
    const auto* supplied = numerics.thresholds.find("finite_difference_step");
    thresholds.add("finite_difference_step", supplied ? *supplied : io::scalar_value(h));
    parts.input = with_member(parts.input, "numerics", with_member(echo, "thresholds", thresholds));
    parts.thresholds.add("finite_difference_step", io::scalar_value(h));
    auto section = JsonValue::object();
    if (const JsonValue* given = input.echo.find("frequencies"))
        section = *given;
    require_known_keys(section, {"masses"}, "frequencies");
    if (!section.find("masses"))
        section.add("masses", JsonValue::array());
    const auto& rows = member(section, "masses");
    require_kind(rows, JsonKind::array, "frequencies.masses");
    std::map<Index, R> overrides;
    std::size_t i = 0;
    for (const auto& row : rows.elements()) {
        const std::string path = io::element_location("frequencies.masses", i++);
        require_known_keys(row, {"atom", "mass"}, path);
        const Index index = read_integer(require_member(row, "atom", path), path + ".atom");
        if (index < 0 || index >= std::ssize(molecule.nuclei()) || overrides.contains(index))
            throw_invalid_input(path + ".atom", "Repeated or out-of-range atom index");
        const auto& quantity = require_member(row, "mass", path);
        require_known_keys(quantity, {"value", "unit"}, path + ".mass");
        if (read_string(require_member(quantity, "unit", path + ".mass"), path + ".mass.unit") !=
            "unified_atomic_mass_unit")
            throw_invalid_input(path + ".mass.unit", "Expected unified_atomic_mass_unit");
        const R mass = io::read_real<R>(require_member(quantity, "value", path + ".mass"),
                                        path + ".mass.value");
        if (!(mass > R(0)) ||
            !mahoqc::math::is_finite(R(
                mass * mahoqc::constants::UnitConversion<R>::atomic_mass_unit_to_electron_mass())))
            throw_invalid_input(path + ".mass", "Expected a positive finite mass");
        overrides.emplace(index, mass);
    }
    parts.input = with_member(parts.input, "frequencies", section);
    sys::IsotopeTable<R> table;
    if (overrides.size() != molecule.nuclei().size()) {
        table = sys::read_isotopes<R>(isotope_directory());
        auto& record = parts.data_files.append(JsonValue::object());
        record.add("kind", JsonValue::string("isotope_masses"));
        record.add("name", JsonValue::string("most-abundant-isotopes"));
        record.add("file", JsonValue::string(sys::isotope_file));
        record.add("sha256", JsonValue::string(sys::isotope_digest));
    }
    return {h, freq::resolve_masses(molecule, overrides, table)};
}

template <mahoqc::RealScalar R> JsonValue mass_record(const FrequencyInput<R>& input) {
    auto records = JsonValue::array();
    Index i = 0;
    for (const auto& mass : input.masses) {
        auto& row = records.append(JsonValue::object());
        row.add("atom", JsonValue::integer(i++));
        row.add("mass", io::quantity(mass.electron, "electron_mass"));
        row.add("mass_input", io::quantity(mass.unified, "unified_atomic_mass_unit"));
        row.add("source", JsonValue::string(mass.mass_number ? "table" : "input"));
        row.add("mass_number",
                mass.mass_number ? JsonValue::integer(*mass.mass_number) : JsonValue());
    }
    return records;
}

// `path`: the method of correlation, whose member is the last one of `displacements`; null without.
template <mahoqc::RealScalar R>
void write_spectrum(JsonValue& results, const freq::Hessian<R>& h,
                    const freq::Spectrum<R>& spectrum, const io::OutputOptions& output,
                    const PathProgram<R>* path) {
    constexpr auto curvature = "hartree_per_bohr_squared";
    constexpr auto weighted = "hartree_per_bohr_squared_per_electron_mass";
    const Index n = h.matrix.rows();
    const std::array<Index, 2> shape{n, n};
    results.add("hessian", write_side_car([&]() -> JsonValue {
                    return io::side_car_array<R>({h.matrix.data(), static_cast<std::size_t>(n * n)},
                                                 shape, curvature, "hessian", output);
                }));
    results.add("hessian_asymmetry", io::quantity(h.asymmetry, curvature));
    auto& external = results.add("external_modes", JsonValue::object());
    external.add("count", JsonValue::integer(spectrum.external_count));
    external.add("residual_coupling", io::quantity(spectrum.coupling, weighted));
    external.add("residual_curvature", io::quantity(spectrum.curvature, weighted));
    const std::array<Index, 1> size{spectrum.modes.columns()};
    results.add("harmonic_energies", io::inline_array<R>(spectrum.energies, size, "hartree"));
    results.add("wavenumbers",
                io::inline_array<R>(spectrum.wavenumbers, size, "reciprocal_centimeter"));
    results.add("imaginary_count", JsonValue::integer(spectrum.imaginary_count));
    results.add("normal_modes", matrix_side_car(spectrum.modes, "normal_modes", output));
    auto& displaced = results.add("displacements", JsonValue::object());
    displaced.add("count", JsonValue::integer(2 * n));
    displaced.add("total_scf_iterations", JsonValue::integer(h.total_iterations));
    displaced.add("min_branch_overlap", io::quantity(*h.min_branch_overlap, "dimensionless"));
    displaced.add("max_slope_ratio", io::quantity(h.max_slope_ratio, "dimensionless"));
    displaced.add("max_curvature_ratio", io::quantity(h.max_curvature_ratio, "dimensionless"));
    if (path)
        displaced.add(path->name(), path->later_evaluations());
    results.add("symmetry_defect",
                h.symmetry_defect ? io::quantity(*h.symmetry_defect, curvature) : JsonValue());
}

struct FrequenciesExtension {
    static constexpr bool replaces_results = true;
    static constexpr std::initializer_list<std::string_view> threshold_names =
        frequency_threshold_names;
    static constexpr std::initializer_list<std::string_view> sections = {"frequencies"};
    static constexpr std::initializer_list<std::string_view> mp2_sections = {"mp2", "mp2_gradient",
                                                                             "frequencies"};
    static constexpr std::initializer_list<std::string_view> cc_sections = {"cc", "cc_gradient",
                                                                            "frequencies"};
    static AcceptedKeys accepted_keys(const JsonValue& document) {
        switch (asked_method(document)) {
        case PathMethodKind::mp2:
            return {frequency_mp2_threshold_names, mp2_sections};
        case PathMethodKind::cc:
            return {frequency_cc_threshold_names, cc_sections};
        case PathMethodKind::none:
            break;
        }
        return {threshold_names, sections};
    }
    void check_method_keys(const JsonValue& method) const { check_path_method_keys(method); }
    template <mahoqc::RealScalar R>
    FrequencyInput<R> before_scf(const io::Input<R>& input,
                                 const mahoqc::scf::ScfOptions<R>& options, io::OutputParts& parts,
                                 const sys::Molecule<R>& molecule) const {
        // The reference refuses a limit that is too small for the displaced points.
        auto path = read_path_program(input, parts, molecule, options.method, true);
        auto read = read_frequencies(input, parts, molecule);
        read.path = std::move(path);
        return read;
    }
    void wrap_scf_error(const Error& e) const { first_evaluation_error("reference", e); }
    template <mahoqc::RealScalar R>
    std::function<void(JsonValue&)> operator()(const ScfContext<R>& context,
                                               const FrequencyInput<R>& input) const {
        // Null, or the method of correlation, which keeps the evaluations.
        const std::shared_ptr<PathProgram<R>> path = input.path;
        if (path)
            path->complete(context.input, context.result.coefficients.columns(), context.parts);
        std::shared_ptr<grad::Gradient<R>> gradient; // of Hartree-Fock
        grad::FirstEvaluation<R> first;
        auto settings = gradient_settings(context);
        if (path) {
            first = first_correlated_evaluation(context, *path, "reference", settings);
        } else {
            gradient = reference_gradient(context, "reference");
            first = reference_state(context, *gradient);
        }
        const freq::Provider<R> provider =
            grad::make_frequencies_provider(std::move(settings), std::move(first));
        const auto& spatial = context.spatial;
        freq::SymmetryOperations<R> operations;
        if (spatial.enabled) {
            for (const auto& op :
                 grad::covariance_operations(spatial.working, std::ssize(input.masses)))
                operations.push_back({op.permutation, op.matrix});
        }
        auto h = std::make_shared<freq::Hessian<R>>(
            freq::finite_difference_hessian(provider, input.step, operations));
        std::vector<R> masses;
        std::vector<std::array<R, 3>> positions;
        for (const auto& mass : input.masses)
            masses.push_back(mass.electron);
        for (const auto& atom : context.molecule.nuclei())
            positions.push_back(atom.position);
        auto spectrum = std::make_shared<freq::Spectrum<R>>(
            freq::harmonic_analysis(h->matrix, masses, positions));
        auto& parts = context.parts;
        // Every displacement starts from evaluation 1, so that its record is kept.
        std::optional<PathPoint<R>> point; // with a method
        if (path)
            point = path->point(1, {context.result.n_alpha, context.result.n_beta}, {},
                                provider.gradient_noise, parts.thresholds);
        const auto& diagnostics = point ? point->gradient->diagnostics : gradient->diagnostics;
        if (!point)
            parts.thresholds.add("gradient_symmetry", io::real_value(diagnostics.symmetry_gate));
        parts.thresholds.add("energy_resolution", io::real_value(h->energy_resolution));
        auto& warnings = parts.warnings;
        if (spatial.enabled && spatial.working.name != "C1")
            warnings.push_back(
                "Constrained SCF excludes spatially broken branches; stability was not tested");
        if (!spatial.descent.is_null())
            warnings.push_back("Partial multiplet: symmetry descent to " + spatial.working.name);
        if (context.result.ambiguous_filling)
            warnings.push_back("Alternative whole-copy occupations at an energy tie");
        const auto dropped = diagnostics.dropped_overlap_modes;
        if (dropped)
            warnings.push_back("Dropped " + std::to_string(dropped) + " overlap modes");
        const auto reduction = mahoqc::scf::reduce_overlap<R>(
            context.problem.overlap, context.options.overlap_eigenvalue, 0);
        for (Index j = 0; j < context.problem.overlap.rows(); ++j) {
            if (mahoqc::math::abs(R(reduction.spectrum(j) - context.options.overlap_eigenvalue)) <
                diagnostics.overlap_gap_gate) {
                warnings.push_back("Reference overlap eigenvalue within the cutoff gap gate; the "
                                   "energy may not be differentiable");
                break;
            }
        }
        for (const auto& w : h->warnings)
            if (std::find(warnings.begin(), warnings.end(), w) == warnings.end())
                warnings.push_back(w);
        if (spectrum->imaginary_count)
            warnings.push_back("Imaginary modes: " + std::to_string(spectrum->imaginary_count));
        return [h, spectrum, path, point, &context, &input](JsonValue& results) {
            auto& reference = results.add("reference", JsonValue::object());
            reference.add("geometry", geometry_record(context.molecule));
            reference.add("energy", point ? path_energy_record(context.result, path->name(),
                                                               point->total, point->corrected)
                                          : energy_record(context.result));
            reference.add("gradient", gradient_quantity(h->reference.gradient));
            if (point) {
                reference.add(path->name(), point->energy_parts);
                reference.add(path->name() + "_gradient", point->gradient_record);
            }
            reference.add("symmetry", context.spatial.report(context.result.labels));
            results.add("masses", mass_record(input));
            write_spectrum(results, *h, *spectrum, context.output, path.get());
        };
    }
};
} // namespace
