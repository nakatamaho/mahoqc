// The M3/M4 SCF driver shared by mahoqc-scf and mahoqc-scf-gradient (and the
// later executables built on the SCF), included by scf_driver.hpp inside the
// application namespace of each program.
using mahoqc::Error;
using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::io::JsonKind;
using mahoqc::io::JsonValue;
using mahoqc::io::read_integer;
using mahoqc::io::read_string;
using mahoqc::io::require_kind;
using mahoqc::io::require_known_keys;
using mahoqc::io::require_member;
using mahoqc::io::throw_invalid_input;
namespace io = mahoqc::io;

constexpr std::initializer_list<std::string_view> threshold_names{
    "overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance"};

// The threshold keys and owned optional input sections of a program: those of
// its extension when it declares them (mahoqc-optimize), else the SCF keys
// and no section.
template <class Extension> constexpr std::initializer_list<std::string_view> program_threshold_names() {
    if constexpr (requires { Extension::threshold_names; }) {
        return Extension::threshold_names;
    } else {
        return threshold_names;
    }
}
template <class Extension> constexpr std::initializer_list<std::string_view> program_sections() {
    if constexpr (requires { Extension::sections; }) {
        return Extension::sections;
    } else {
        return {};
    }
}

// The names that a document may use, needed twice: for the settings of the run and for the input.
// A program whose lists depend on the document has `accepted_keys(document)`, which only chooses:
// the value that it looks at is checked later, in its place (mahoqc-optimize and
// mahoqc-frequencies, docs/design/mp2-gradients.md, "Which keys are allowed").
struct AcceptedKeys {
    std::initializer_list<std::string_view> thresholds, sections;
};
template <class Extension> AcceptedKeys accepted_keys(const JsonValue& document) {
    if constexpr (requires { Extension::accepted_keys(document); }) {
        return Extension::accepted_keys(document);
    } else {
        return {program_threshold_names<Extension>(), program_sections<Extension>()};
    }
}

const JsonValue& member(const JsonValue& object, std::string_view key) {
    require_kind(object, JsonKind::object, "method.guess");
    return require_member(object, key, "method.guess");
}

JsonValue with_member(const JsonValue& object, std::string_view key, const JsonValue& value) {
    JsonValue result = JsonValue::object();
    for (const auto& field : object.members()) {
        result.add(field.key, field.key == key ? value : field.value);
    }
    if (object.find(key) == nullptr) { result.add(key, value); }
    return result;
}

std::span<const std::string_view> orbital_names(bool uhf) {
    static constexpr std::array<std::string_view, 1> restricted{"spatial"};
    static constexpr std::array<std::string_view, 2> unrestricted{"alpha", "beta"};
    return uhf ? std::span<const std::string_view>(unrestricted) : restricted;
}

Index occupation(Index column, Index filled, Index closed) {
    if (column < closed) { return 2; }
    return column < filled ? 1 : 0;
}

struct GuessInput {
    std::string selector;
    JsonValue value;
};

GuessInput read_guess(const JsonValue& method) {
    const auto* guess = method.find("guess");
    if (guess == nullptr) { return {}; }
    require_kind(*guess, JsonKind::object, "method.guess");
    const std::string kind = read_string(require_member(*guess, "kind", "method.guess"), "method.guess.kind");
    if (kind == "core") {
        require_known_keys(*guess, {"kind"}, "method.guess");
        return {};
    }
    if (kind != "restart") { throw_invalid_input("method.guess.kind", "Unknown SCF guess kind"); }
    require_known_keys(*guess, {"kind", "file", "record"}, "method.guess");
    if ((guess->find("file") != nullptr) == (guess->find("record") != nullptr)) {
        throw_invalid_input("method.guess", "Specify exactly one restart file or record");
    }
    const std::string selector = guess->find("file") ? "file" : "record";
    return {selector, *guess->find(selector)};
}

// Compare structured metadata independently of order and integer spelling.
bool same_json(const JsonValue& a, const JsonValue& b) {
    if (a.kind() != b.kind()) { return false; }
    if (a.kind() == JsonKind::object) {
        if (a.members().size() != b.members().size()) { return false; }
        for (const auto& field : a.members()) {
            const auto* value = b.find(field.key);
            if (value == nullptr || !same_json(field.value, *value)) { return false; }
        }
        return true;
    }
    if (a.kind() == JsonKind::array) {
        if (a.elements().size() != b.elements().size()) { return false; }
        for (std::size_t i = 0; i < a.elements().size(); ++i) {
            if (!same_json(a.elements()[i], b.elements()[i])) { return false; }
        }
        return true;
    }
    if (a.kind() == JsonKind::number) {
        return read_integer(a, "method.guess") == read_integer(b, "method.guess");
    }
    return a == b;
}

void check_restart(bool good, const std::string& message) {
    if (!good) { throw_invalid_input("method.guess", message); }
}

template <mahoqc::RealScalar Real>
JsonValue atoms_record(const mahoqc::system::Molecule<Real>& molecule) {
    JsonValue result = JsonValue::array();
    for (const auto& nucleus : molecule.nuclei()) {
        auto& atom = result.append(JsonValue::object());
        atom.add("atomic_number", JsonValue::integer(nucleus.atomic_number));
        const std::array<Index, 1> shape{3};
        atom.add("position", io::inline_array<Real>(nucleus.position, shape, "bohr"));
    }
    return result;
}

#include "scf_symmetry.hpp"

// Resolve only source fields needed for a restart. Never follow source input
// references: even the geometry must already be inline.
template <mahoqc::RealScalar Real>
JsonValue source_record(const std::filesystem::path& path, const io::Input<Real>& current,
                        std::filesystem::path& directory, Index& rank) {
    const auto source = io::load_input_document(path.string());
    const auto& doc = source.json;
    const auto& schema = member(doc, "schema");
    const auto& provenance = member(doc, "provenance");
    check_restart(read_string(member(schema, "name"), "schema.name") == "mahoqc-output" &&
                  schema.members().size() == 2 &&
                  read_integer(member(schema, "version"), "schema.version") == io::output_schema_version &&
                  read_string(member(doc, "status"), "status") == "success" &&
                  std::find(restart_programs.begin(), restart_programs.end(),
                            read_string(member(provenance, "program"), "provenance.program")) !=
                      restart_programs.end(),
                  std::string("Restart source is not a successful version-3 ") +
                      std::string(restart_source_description) + " document");
    const auto& input = member(doc, "input");
    check_restart(same_json(member(input, "schema"), member(current.echo, "schema")),
                  "Restart input schema differs");
    const auto& system = member(input, "system");
    const auto& geometry = member(system, "geometry");
    require_kind(geometry, JsonKind::object, "system.geometry");
    check_restart(geometry.find("file") == nullptr, "Restart geometry must be inline");
    JsonValue envelope = JsonValue::object();
    envelope.add("schema", member(current.echo, "schema"));
    envelope.add("system", system);
    auto numerics = JsonValue::object();
    numerics.add("scalar_type", JsonValue::string(current.settings.numerics.scalar_type));
    if (current.settings.numerics.scalar_type == "mpfr") {
        numerics.add("precision_bits", JsonValue::integer(current.settings.numerics.precision_bits));
    }
    envelope.add("numerics", std::move(numerics));
    auto output = JsonValue::object();
    output.add("directory", member(member(input, "output"), "directory"));
    output.add("prefix", JsonValue::string("restart"));
    envelope.add("output", std::move(output));
    const auto parsed = io::read_input<Real>(envelope, source.source);
    directory = parsed.settings.output.directory;
    const auto molecule = mahoqc::system::make_molecule(parsed.system);
    const auto& results = member(doc, "results");
    const auto& basis = member(results, "basis");
    const auto& basis_input = member(input, "basis");
    require_kind(basis_input, JsonKind::object, "input.basis");
    const auto* shells = basis_input.find("shells");
    if (const auto& data = member(basis, "data"); !data.is_null()) {
        const auto& files = member(provenance, "data_files");
        require_kind(files, JsonKind::array, "provenance.data_files");
        bool matched = false;
        for (const auto& file : files.elements()) {
            if (member(file, "kind") == JsonValue::string("basis_set") &&
                member(file, "name") == member(basis, "name") &&
                member(file, "sha256") == member(data, "sha256")) { matched = true; }
        }
        check_restart(matched, "Restart basis digest disagrees with source provenance");
    }
    const auto& orbitals = member(results, "orbitals");
    const auto& method = member(member(input, "method"), "name");
    rank = read_integer(member(member(results, "orthogonalization"), "retained_count"),
                        "results.orthogonalization.retained_count");
    check_restart(rank > 0, "Invalid source retained count");
    auto result = JsonValue::object();
    result.add("method", method);
    result.add("symmetry", source_symmetry(doc));
    result.add("atoms", atoms_record(molecule));
    result.add("n_alpha", JsonValue::integer(molecule.electron_counts().alpha));
    result.add("n_beta", JsonValue::integer(molecule.electron_counts().beta));
    result.add("scalar_type", member(provenance, "scalar_type"));
    result.add("basis", basis);
    result.add("inline_shells", shells ? *shells : JsonValue());
    auto& blocks = result.add("orbitals", JsonValue::object());
    for (const auto name : orbital_names(method == JsonValue::string("uhf"))) {
        const auto& source_block = member(orbitals, name);
        auto& block = blocks.add(name, JsonValue::object());
        block.add("occupations", member(source_block, "occupations"));
        block.add("coefficients", member(source_block, "coefficients"));
    }
    return result;
}

template <mahoqc::RealScalar Real>
bool same_shells(const JsonValue& original, const mahoqc::basis::BasisInput& current) {
    if (current.name) { return original.is_null(); }
    auto basis = JsonValue::object();
    basis.add("shells", original);
    const auto parsed = mahoqc::basis::read_basis_input(basis);
    const auto equal_values = [](const auto& a, const auto& b) {
        if (a.size() != b.size()) { return false; }
        for (std::size_t i = 0; i < a.size(); ++i) {
            if (mahoqc::parse_decimal<Real>(a[i]) != mahoqc::parse_decimal<Real>(b[i])) { return false; }
        }
        return true;
    };
    if (parsed.shells.size() != current.shells.size()) { return false; }
    for (std::size_t i = 0; i < parsed.shells.size(); ++i) {
        const auto& a = parsed.shells[i];
        const auto& b = current.shells[i];
        if (a.atom != b.atom || a.angular_momentum != b.angular_momentum ||
            !equal_values(a.exponents, b.exponents) || !equal_values(a.coefficients, b.coefficients)) {
            return false;
        }
    }
    return true;
}

template <mahoqc::RealScalar Real>
mahoqc::scf::ScfGuess<Real> load_guess(const GuessInput& guess, const io::Input<Real>& input,
                                       const io::InputSource& source,
                                       const mahoqc::system::Molecule<Real>& molecule,
                                       const mahoqc::basis::BasisInput& basis_input,
                                       const JsonValue& basis, Index k, JsonValue& record,
                                       std::array<std::string, 2>& bytes, const std::string& method,
                                       Spatial<Real>& spatial) {
    Index rank = 0;
    auto directory = input.settings.output.directory;
    if (guess.selector == "file") {
        const auto file = read_string(guess.value, "method.guess.file");
        check_restart(!file.empty(), "Restart file name is empty");
        const std::filesystem::path path = source.directory / file;
        // Using '-' as a restart file name must not read standard input.
        record = source_record<Real>(std::filesystem::absolute(path), input, directory, rank);
    } else {
        record = guess.value;
    }
    require_known_keys(record, {"method", "atoms", "n_alpha", "n_beta", "scalar_type", "basis",
                                "inline_shells", "orbitals", "symmetry"}, "method.guess");
    const auto counts = molecule.electron_counts();
    check_restart(member(record, "method") == JsonValue::string(method) &&
                  read_integer(member(record, "n_alpha"), "n_alpha") == counts.alpha &&
                  read_integer(member(record, "n_beta"), "n_beta") == counts.beta &&
                  same_json(member(record, "scalar_type"), io::scalar_type_record<Real>()),
                  "Restart method, spin counts or scalar context do not match");
    check_restart(same_json(member(record, "basis"), basis) &&
                  same_shells<Real>(member(record, "inline_shells"), basis_input),
                  "Restart basis does not match");
    const auto& atoms = member(record, "atoms");
    require_kind(atoms, JsonKind::array, "atoms");
    check_restart(atoms.elements().size() == molecule.nuclei().size(), "Restart atom count differs");
    for (std::size_t i = 0; i < atoms.elements().size(); ++i) {
        const auto& atom = atoms.elements()[i];
        require_known_keys(atom, {"atomic_number", "position"}, "atoms");
        const auto& nucleus = molecule.nuclei()[i];
        check_restart(read_integer(member(atom, "atomic_number"), "atomic_number") ==
                      nucleus.atomic_number, "Restart atom identity differs");
        const auto& position = member(atom, "position");
        require_kind(position, JsonKind::object, "position");
        check_restart(position.find("file") == nullptr, "Restart atom position must be inline");
        const auto xyz = io::read_array<Real>(position, "position", directory, "bohr");
        check_restart(xyz.shape == std::vector<Index>{3} &&
                      std::equal(xyz.values.begin(), xyz.values.end(), nucleus.position.begin()),
                      "Restart atom position differs");
    }
    const auto& orbitals = member(record, "orbitals");
    const bool uhf = method == "uhf";
    const auto names = orbital_names(uhf);
    require_kind(orbitals, JsonKind::object, "orbitals");
    check_restart(orbitals.members().size() == names.size(), "Invalid restart orbital blocks");
    mahoqc::scf::ScfGuess<Real> result;
    for (std::size_t s = 0; s < names.size(); ++s) {
        const auto name = names[s];
        const auto& block = member(orbitals, name);
        require_known_keys(block, {"occupations", "coefficients"}, "orbitals." + std::string(name));
        const auto& occupations = member(block, "occupations");
        require_kind(occupations, JsonKind::array, "occupations");
        if (s == 0 && guess.selector == "record") {
            check_restart(std::cmp_less_equal(occupations.elements().size(), k), "Invalid restart rank");
            rank = static_cast<Index>(occupations.elements().size());
        }
        check_restart(rank > 0 && counts.alpha <= rank && rank <= k &&
                      std::cmp_equal(occupations.elements().size(), rank), "Invalid restart rank");
        const Index count = s == 0 ? counts.alpha : counts.beta;
        const Index closed = uhf ? 0 : counts.beta;
        for (Index i = 0; i < rank; ++i) {
            check_restart(read_integer(occupations.elements()[static_cast<std::size_t>(i)], "occupations") ==
                          occupation(i, count, closed), "Invalid restart occupations");
        }
        const auto& coefficients = member(block, "coefficients");
        require_kind(coefficients, JsonKind::object, "coefficients");
        check_restart(coefficients.find("file") != nullptr, "Restart coefficients must be a side-car");
        const auto& shape = member(coefficients, "shape");
        require_kind(shape, JsonKind::array, "shape");
        check_restart(shape.elements().size() == 2 && read_integer(shape.elements()[0], "shape") == k &&
                      read_integer(shape.elements()[1], "shape") == rank, "Invalid restart coefficient shape");
        const auto array = io::read_array_with_bytes<Real>(coefficients, "coefficients", directory,
                                                           "dimensionless", &bytes[s]);
        mahoqc::linalg::Matrix<Real> occupied(k, count);
        for (Index j = 0; j < count; ++j) {
            for (Index i = 0; i < k; ++i) {
                occupied(i, j) = array.values[static_cast<std::size_t>(i + j * k)];
            }
        }
        if (s == 0) { result.occupied = std::move(occupied); }
        else { result.beta = std::move(occupied); }
    }
    spatial.restart(member(record, "symmetry"), rank, result.labels);
    return result;
}

template <mahoqc::RealScalar Real> JsonValue hartree(const Real& value) {
    return io::quantity(value, "hartree");
}

template <class Write> JsonValue write_side_car(Write write) {
    try {
        return write();
    } catch (const Error& error) {
        if (error.kind() != ErrorKind::io_failure) { throw; }
        throw Error(error.kind(), error.what(), "output.directory");
    }
}

template <mahoqc::RealScalar Real>
JsonValue matrix_side_car(const mahoqc::linalg::Matrix<Real>& matrix, std::string_view name,
                          const io::OutputOptions& output) {
    const std::array<Index, 2> shape{matrix.rows(), matrix.columns()};
    return write_side_car([&]() -> JsonValue {
        return io::side_car_array<Real>({matrix.data(), static_cast<std::size_t>(shape[0] * shape[1])},
                                        shape, "dimensionless", name, output);
    });
}

// What an executable built on the SCF (mahoqc-scf-gradient) sees of a
// converged run: called after the SCF and before any result or side-car is
// written, so that its own failure leaves no partial results; the returned
// function, if any, appends its members after the M3 results.
template <mahoqc::RealScalar Real> struct ScfContext {
    const mahoqc::system::Molecule<Real>& molecule;
    const mahoqc::basis::BasisSet<Real>& basis;
    mahoqc::basis::FunctionKind kind;
    const mahoqc::scf::ScfProblem<Real>& problem;
    const mahoqc::scf::ScfResult<Real>& result;
    const mahoqc::scf::ScfOptions<Real>& options;
    const Spatial<Real>& spatial;
    io::OutputParts& parts;
    const io::OutputOptions& output;
    // Added in M5 part C for mahoqc-optimize: the read input, the parsed basis
    // section, the `basis` result record and the method name.
    const io::Input<Real>& input;
    const mahoqc::basis::BasisInput& basis_input;
    const JsonValue& basis_json;
    const std::string& method;
};

struct NoExtension {
    template <class Context> std::function<void(JsonValue&)> operator()(const Context&) const { return {}; }
};

// The optional hooks of an extension (M5 part C): `before_scf(input, options,
// parts)`, or the same with the molecule, called after the symmetry, basis and
// integral stages and before the SCF, validates and echoes the extension's own
// input and returns it, and the extension is then called as
// `extension(context, validated)`; `check_method_keys(method)` checks the keys
// of `method` in place of the driver, after `method.name`; `wrap_scf_error(error)`
// rethrows a not_converged error of the first SCF with the extension's
// context; `replaces_results` (true) means the extension's finishing function
// writes all results and the M3 members are not written at the top level.
template <class Extension>
concept ReplacesResults = requires { requires Extension::replaces_results; };

// The M3 `results` members of a converged SCF (all of them for mahoqc-scf;
// without `symmetry` for the final SCF of mahoqc-optimize), with their
// side-cars and warnings, in the order of docs/design/scf.md.
template <mahoqc::RealScalar Real>
void add_scf_results(JsonValue& results, const mahoqc::scf::ScfResult<Real>& result, const Spatial<Real>& spatial,
                     io::OutputParts& parts, const io::OutputOptions& output, const JsonValue& basis_json,
                     const mahoqc::system::ElectronCounts& counts, Index k, const std::string& name,
                     bool with_symmetry) {
    const bool uhf = name == "uhf", rohf = name == "rohf";
    const Index rank = result.coefficients.columns();
    if (with_symmetry) { results.add("symmetry", spatial.report(result.labels)); }
    if (spatial.enabled && spatial.working.name != "C1")
        parts.warnings.push_back("Constrained SCF excludes spatially broken branches; stability was not tested");
    if (!spatial.descent.is_null())
        parts.warnings.push_back("Partial multiplet: symmetry descent to " + spatial.working.name);
    if (result.ambiguous_filling)
        parts.warnings.push_back("Alternative whole-copy occupations at an energy tie");
    auto& energy = results.add("energy", JsonValue::object());
    energy.add("total", hartree(result.total));
    energy.add("one_electron", hartree(result.one_electron));
    energy.add("two_electron", hartree(result.two_electron));
    energy.add("nuclear_repulsion", hartree(result.nuclear_repulsion));
    auto& orbitals = results.add("orbitals", JsonValue::object());
    const auto write_orbitals = [&](std::string_view block_name, const auto& energies,
                                    const auto& coefficients, Index count) {
        auto& block = orbitals.add(block_name, JsonValue::object());
        const std::array<Index, 1> spectrum_shape{rank};
        block.add("energies", io::inline_array<Real>({energies.data(), static_cast<std::size_t>(rank)},
                                                    spectrum_shape, "hartree"));
        auto& occupations = block.add("occupations", JsonValue::array());
        for (Index i = 0; i < rank; ++i) {
            occupations.append(JsonValue::integer(occupation(i, count, uhf ? 0 : counts.beta)));
        }
        block.add("labels", spatial.enabled ? label_record(spatial.adapted.blocks,
                  result.labels[block_name == "beta" ? 1 : 0]) : JsonValue());
        block.add("coefficients", matrix_side_car(coefficients, "coefficients_" + std::string(block_name), output));
    };
    write_orbitals(uhf ? "alpha" : "spatial", result.orbital_energies, result.coefficients, counts.alpha);
    if (uhf) {
        write_orbitals("beta", result.unrestricted->orbital_energies_beta,
                       result.unrestricted->coefficients_beta, counts.beta);
    }
    if (rohf) { orbitals.add("orbital_energy_convention", JsonValue::string("roothaan_1960")); }
    auto& densities = results.add("densities", JsonValue::object());
    densities.add("total", matrix_side_car(result.density, "density_total", output));
    if (uhf) {
        densities.add("alpha", matrix_side_car(result.unrestricted->density_alpha, "density_alpha", output));
        densities.add("beta", matrix_side_car(result.unrestricted->density_beta, "density_beta", output));
        results.add("spin_squared", io::quantity(result.unrestricted->spin_squared, "dimensionless"));
    }
    if (rohf) {
        const typename mahoqc::scf::ScfResult<Real>::RestrictedOpen& state = *result.restricted_open;
        densities.add("alpha", matrix_side_car(state.density_alpha, "density_alpha", output));
        densities.add("beta", matrix_side_car(state.density_beta, "density_beta", output));
        results.add("spin_squared", io::quantity(state.spin_squared, "dimensionless"));
    }
    auto& electrons = results.add("electron_counts", JsonValue::object());
    electrons.add("n_alpha", JsonValue::integer(result.n_alpha));
    electrons.add("n_beta", JsonValue::integer(result.n_beta));
    auto& iterations = results.add("iterations", JsonValue::array());
    for (const auto& row : result.history) {
        auto& item = iterations.append(JsonValue::object());
        item.add("iteration", JsonValue::integer(row.iteration));
        item.add("total_energy", hartree(row.total_energy));
        item.add("energy_change", row.energy_change ? hartree(*row.energy_change) : JsonValue());
        item.add("max_residual", hartree(row.max_residual));
        item.add("diis_vectors", JsonValue::integer(row.diis_vectors));
        item.add("diis_evicted", JsonValue::integer(row.diis_evicted));
        item.add("diis_pruned", JsonValue::integer(row.diis_pruned));
    }
    auto& orthogonalization = results.add("orthogonalization", JsonValue::object());
    orthogonalization.add("ao_count", JsonValue::integer(k));
    orthogonalization.add("retained_count", JsonValue::integer(rank));
    orthogonalization.add("dropped_count", JsonValue::integer(k - rank));
    auto& spectrum = orthogonalization.add("overlap_eigenvalues", JsonValue::array());
    for (Index i = 0; i < k; ++i) { spectrum.append(io::scalar_value(result.overlap_eigenvalues(i))); }
    orthogonalization.add("cutoff", io::scalar_value(result.cutoff));
    if (k > rank) { parts.warnings.push_back("Dropped " + std::to_string(k - rank) + " overlap modes"); }
    results.add("basis", basis_json);
}

template <mahoqc::RealScalar Real, class Extension = NoExtension>
JsonValue calculate(const io::InputDocument& document, io::OutputParts& parts,
                    mahoqc::basis::DataUse& use, std::string& detected,
                    const Extension& extension = {}) {
    using mahoqc::basis::FunctionKind;
    parts.provenance = io::provenance_record(program_name, io::scalar_type_record<Real>(), back_end());
    const AcceptedKeys accepted = accepted_keys<Extension>(document.json);
    const auto input = io::read_input<Real>(document.json, document.source, accepted.thresholds, accepted.sections);
    parts.input = input.echo;
    const auto original_molecule = mahoqc::system::make_molecule(input.system);
    detected = "undetermined";
    if (input.method.is_null()) { throw_invalid_input("method", std::string(program_name) + " requires method"); }
    const auto name = read_string(require_member(input.method, "name", "method"), "method.name");
    const bool uhf = name == "uhf", rohf = name == "rohf";
    if (!uhf && !rohf && name != "rhf") { throw_invalid_input("method.name", "Unknown SCF method"); }
    if constexpr (requires { extension.check_method(name); }) { extension.check_method(name); }
    if constexpr (requires { extension.check_method_keys(input.method); }) {
        extension.check_method_keys(input.method);
    } else {
        require_known_keys(input.method, {"name", "max_iterations", "guess"}, "method");
    }
    auto options = mahoqc::scf::default_options<Real>();
    if (uhf) { options.method = mahoqc::scf::Method::uhf; }
    if (rohf) { options.method = mahoqc::scf::Method::rohf; }
    if (const JsonValue* cap = input.method.find("max_iterations")) {
        options.max_iterations = read_integer(*cap, "method.max_iterations");
        if (options.max_iterations < 2) { throw_invalid_input("method.max_iterations", "Expected at least 2"); }
    }
    const auto guess = read_guess(input.method);
    const auto& numerics = input.settings.numerics;
    options.overlap_eigenvalue = io::read_threshold(numerics, "overlap_eigenvalue", options.overlap_eigenvalue);
    options.energy_change = io::read_threshold(numerics, "energy_change", options.energy_change);
    options.orbital_gradient = io::read_threshold(numerics, "orbital_gradient", options.orbital_gradient);
    parts.thresholds = JsonValue::object();
    parts.thresholds.add("overlap_eigenvalue", io::scalar_value(options.overlap_eigenvalue));
    parts.thresholds.add("energy_change", io::scalar_value(options.energy_change));
    parts.thresholds.add("orbital_gradient", io::scalar_value(options.orbital_gradient));
    auto numerics_echo = member(parts.input, "numerics");
    auto thresholds_echo = JsonValue::object();
    for (const auto& threshold : parts.thresholds.members()) {
        const auto* original = numerics.thresholds.find(threshold.key);
        thresholds_echo.add(threshold.key, original ? *original : threshold.value);
    }
    if (const JsonValue* distance = numerics.thresholds.find(distance_key)) thresholds_echo.add(distance_key, *distance);
    parts.input = with_member(parts.input, "numerics", with_member(numerics_echo, "thresholds", thresholds_echo));
    if (!uhf && !rohf && input.system.multiplicity != 1) {
        throw_invalid_input("system.multiplicity", "RHF requires a singlet");
    }
    Spatial<Real> spatial(input, original_molecule, parts, options, detected);
    const auto& molecule = spatial.enabled ? spatial.projection->molecule : original_molecule;
    const auto nuclear = mahoqc::system::nuclear_repulsion_energy(molecule);
    if (input.basis.is_null()) { throw_invalid_input("basis", std::string(program_name) + " requires basis"); }
    auto basis_echo = input.basis;
    if (!basis_echo.find("functions")) { basis_echo.add("functions", JsonValue::string("spherical")); }
    const auto basis_input = mahoqc::basis::read_basis_input(basis_echo);
    if (basis_input.functions == FunctionKind::both) {
        throw_invalid_input("basis.functions", "SCF requires a single function kind");
    }
    parts.input = with_member(parts.input, "basis", basis_echo);
    const auto basis = mahoqc::basis::make_basis_set(molecule, basis_input, data_location(), use);
    const auto basis_json = basis_record(basis_input, basis, basis_input.name ? &use.files.back() : nullptr);
    const auto integrals = mahoqc::integrals::compute_integrals(molecule, basis);
    const auto& set = basis.requested() == FunctionKind::spherical ? integrals.spherical : integrals.cartesian;
    const auto& matrices = set.one_electron;
    const auto counts = molecule.electron_counts();
    const Index k = matrices.overlap.rows();
    const mahoqc::scf::ScfProblem<Real> problem{matrices.overlap, matrices.kinetic_energy,
        matrices.nuclear_attraction, {set.electron_repulsion.data(),
                                     static_cast<std::size_t>(set.electron_repulsion.size())},
        {set.electron_repulsion.dimension(0), set.electron_repulsion.dimension(1),
         set.electron_repulsion.dimension(2), set.electron_repulsion.dimension(3)},
        counts.alpha, counts.beta, nuclear};
    if (spatial.enabled) {
        options.prepare = [&](auto& x) -> const scf::Blocking<Real>& {
            return spatial.prepare(basis, matrices.overlap, x);
        };
    }
    constexpr bool needs_molecule = requires { extension.before_scf(input, options, parts, molecule); };
    constexpr bool validates = needs_molecule || requires { extension.before_scf(input, options, parts); };
    const auto validated = [&] {
        if constexpr (needs_molecule) {
            return extension.before_scf(input, options, parts, molecule);
        } else if constexpr (validates) {
            return extension.before_scf(input, options, parts);
        } else {
            return 0;
        }
    }();
    JsonValue record;
    std::array<std::string, 2> bytes;
    std::function<mahoqc::scf::ScfGuess<Real>()> provider;
    if (!guess.selector.empty()) {
        provider = [&] {
            try {
                return load_guess(guess, input, document.source, original_molecule, basis_input,
                                  basis_json, k, record, bytes, name, spatial);
            } catch (const Error& error) {
                if (error.kind() != ErrorKind::invalid_input && error.kind() != ErrorKind::io_failure) {
                    throw;
                }
                throw Error(error.kind(), error.what(), "method.guess." + guess.selector);
            }
        };
    }
    auto result = [&] {
        try {
            return mahoqc::scf::solve(problem, options, provider);
        } catch (const Error& error) {
            if constexpr (requires { extension.wrap_scf_error(error); }) {
                if (error.kind() == ErrorKind::not_converged) { extension.wrap_scf_error(error); }
            }
            if (error.location() != "method.guess") { throw; }
            throw Error(error.kind(), error.what(), "method.guess." + guess.selector);
        }
    }();
    const auto& output = input.settings.output;
    const ScfContext<Real> context{molecule, basis, basis_input.functions, problem, result, options, spatial, parts,
                                   output, input, basis_input, basis_json, name};
    const std::function<void(JsonValue&)> finish = [&]() -> std::function<void(JsonValue&)> {
        if constexpr (validates) {
            return extension(context, validated);
        } else {
            static_cast<void>(validated);
            return extension(context);
        }
    }();
    auto method_echo = JsonValue::object();
    method_echo.add("name", JsonValue::string(name));
    if (const JsonValue* correlation = input.method.find("correlation")) { method_echo.add("correlation", *correlation); }
    method_echo.add("max_iterations", input.method.find("max_iterations") ?
                   *input.method.find("max_iterations") : JsonValue::integer(options.max_iterations));
    auto& guess_echo = method_echo.add("guess", JsonValue::object());
    guess_echo.add("kind", JsonValue::string(provider ? "restart" : "core"));
    if (provider) {
        const auto& orbitals = member(record, "orbitals");
        auto archived = JsonValue::object();
        const auto names = orbital_names(uhf);
        for (std::size_t s = 0; s < names.size(); ++s) {
            const auto& block = member(orbitals, names[s]);
            const JsonValue copy = write_side_car([&]() -> JsonValue {
                return io::archive_side_car(member(block, "coefficients"), bytes[s],
                                            "guess_coefficients_" + std::string(names[s]), output);
            });
            archived.add(names[s], with_member(block, "coefficients", copy));
        }
        guess_echo.add("record", with_member(record, "orbitals", archived));
    }
    parts.input = with_member(parts.input, "method", method_echo);
    auto results = JsonValue::object();
    if constexpr (ReplacesResults<Extension>) {
        finish(results);
        return results;
    } else {
        add_scf_results(results, result, spatial, parts, output, basis_json, counts, k, name, true);
        if (finish) { finish(results); }
        return results;
    }
}
