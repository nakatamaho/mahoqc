#include "../common/version.hpp"

#include "mahoqc/basis/data_directory.hpp"
#include "mahoqc/core/constants.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/sidecar.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/nddo/calculation.hpp"
#include "mahoqc/nddo/constants.hpp"
#include "mahoqc/system/elements.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {
using namespace mahoqc;
using io::JsonKind;
using io::JsonValue;
using io::read_integer;
using io::read_string;
using io::require_member;
using io::throw_invalid_input;
namespace fs = std::filesystem;

constexpr std::string_view program = "mahoqc-nddo";
constexpr std::initializer_list<std::string_view> thresholds{"energy_change", "orbital_gradient"};
constexpr char data_variable[] = "MAHOQC_NDDO_DATA_DIR";

const JsonValue& field(const JsonValue& value, std::string_view key) {
    io::require_kind(value, JsonKind::object, "method.guess");
    return require_member(value, key, "method.guess");
}

void replace(JsonValue& value, std::string_view key, JsonValue replacement) {
    auto updated = JsonValue::object();
    for (const auto& entry : value.members()) {
        if (entry.key != key) { updated.add(entry.key, entry.value); }
    }
    updated.add(key, std::move(replacement));
    value = std::move(updated);
}

std::optional<std::int64_t> backend_threads() {
    try {
        return linalg::backend_threads();
    } catch (const Error&) { return std::nullopt; }
}

io::LinearAlgebraBackEnd backend() { return {linalg::backend_description(), backend_threads()}; }

void set_threads(Index count) {
    try {
        linalg::set_backend_threads(count);
    } catch (const Error& error) {
        if (error.kind() != ErrorKind::invalid_input &&
            !(error.kind() == ErrorKind::unsupported && backend_threads())) { throw; }
        throw Error(ErrorKind::invalid_input, error.what(), "numerics.threads");
    }
}

basis::DataDirectory data_directory() {
    basis::DataLocation location;
    if (const char* value = std::getenv(data_variable)) {
        if (*value != '/') {
            throw Error(ErrorKind::io_failure, "MAHOQC_NDDO_DATA_DIR must be an absolute path", "method.name");
        }
        location.environment_value = value;
    } else {
        std::error_code error;
        const auto exe = fs::read_symlink("/proc/self/exe", error).string();
        if (error || exe.empty() || exe.front() != '/' || exe.ends_with(" (deleted)")) {
            throw Error(ErrorKind::io_failure, "Cannot locate the executable; set MAHOQC_NDDO_DATA_DIR",
                        "method.name");
        }
        location.executable_path = exe;
        location.relative_data_path = MAHOQC_NDDO_RELATIVE_DATA_PATH;
    }
    return basis::find_data_directory(location);
}

JsonValue visible_path(std::string_view path) {
    return JsonValue::string(io::to_valid_utf8(io::visible_text(path)));
}

nddo::Method method_by_name(std::string_view name) {
    if (name == "mndo") { return nddo::Method::mndo; }
    if (name == "am1") { return nddo::Method::am1; }
    if (name == "pm3") { return nddo::Method::pm3; }
    if (name == "pm6") { throw Error(ErrorKind::unsupported, "PM6 is not available yet", "method.name"); }
    throw_invalid_input("method.name", "Unknown NDDO method");
}

std::string_view reference_id(nddo::Method method) {
    switch (method) {
    case nddo::Method::mndo: return "dewar-thiel-1977a";
    case nddo::Method::am1: return "dewar-1985";
    case nddo::Method::pm3: return "stewart-1989";
    }
    throw Error(ErrorKind::internal_error, "Unknown parameter reference");
}

JsonValue parameter_record(const nddo::ParameterSet& set) {
    const std::string name(nddo::method_name(set.method));
    auto value = JsonValue::object();
    value.add("name", JsonValue::string(name));
    value.add("file", JsonValue::string(name + "/" + name + ".json"));
    value.add("sha256", JsonValue::string(set.sha256));
    value.add("reference", JsonValue::string(reference_id(set.method)));
    return value;
}

template <RealScalar Real>
void check_elements(const io::Geometry<Real>& geometry, const system::Molecule<Real>& molecule,
                    const nddo::ParameterSet& set) {
    for (std::size_t i = 0; i < molecule.nuclei().size(); ++i) {
        const auto z = molecule.nuclei()[i].atomic_number;
        if (set.find(z)) { continue; }
        std::string known;
        for (const auto& element : set.elements) {
            if (!known.empty()) { known += ", "; }
            known += system::element_symbol(element.atomic_number);
        }
        std::string message = "Atom " + std::to_string(i + 1) + " is " +
            std::string(system::element_symbol(z)) + ", which " + std::string(nddo::method_name(set.method)) +
            " does not have; its elements are " + known;
        if (!geometry.file.empty()) {
            const auto& atom = geometry.atoms[i];
            throw Error(ErrorKind::unsupported, io::visible_text(geometry.file) + ", line " +
                        std::to_string(atom.line) + ", column " + std::to_string(atom.element_column) + ": " + message,
                        "system.geometry.file");
        }
        throw Error(ErrorKind::unsupported, message,
                    io::member_location(io::element_location("system.geometry.atoms", i), "element"));
    }
}

std::string failed_start_message(std::string text) {
    // The shared SCF diagnostic already prints the values in the solver's units.
    constexpr std::string_view unit = " hartree";
    constexpr std::string_view method_unit = " MNDO1977 hartree";
    for (auto pos = text.find(unit); pos != std::string::npos; pos = text.find(unit, pos + method_unit.size())) {
        text.replace(pos, unit.size(), method_unit);
    }
    return text;
}

std::string_view orbital_name(bool uhf, std::size_t spin) {
    return !uhf ? "spatial" : spin == 0 ? "alpha" : "beta";
}

JsonValue guess_record(const JsonValue& method) {
    const auto* guess = method.find("guess");
    return guess ? *guess : JsonValue::string("all");
}

nddo::Guess ordinary_guess(const JsonValue& guess) {
    const auto name = read_string(guess, "method.guess");
    if (name == "all") { return nddo::Guess::all; }
    if (name == "core") { return nddo::Guess::core; }
    if (name == "atoms") { return nddo::Guess::atoms; }
    if (name == "shifted") { return nddo::Guess::shifted; }
    if (name == "restart") { throw_invalid_input("method.guess", "Restart requires a file or an archived record"); }
    throw_invalid_input("method.guess", "Unknown NDDO guess");
}

void check_restart(bool condition, const std::string& message) {
    if (!condition) { throw_invalid_input("method.guess", message); }
}

JsonValue element_order(const JsonValue& system) {
    const auto& geometry = field(system, "geometry");
    check_restart(geometry.find("file") == nullptr, "Restart geometry must be inline");
    const auto& atoms = field(geometry, "atoms");
    io::require_kind(atoms, JsonKind::array, "method.guess");
    auto order = JsonValue::array();
    for (const auto& atom : atoms.elements()) {
        order.append(JsonValue::string(read_string(field(atom, "element"), "method.guess")));
    }
    return order;
}

// Extract only restart metadata; in particular do not read the source geometry or follow
// any reference in its echoed input. The positions need not match the new geometry.
JsonValue source_record(const JsonValue& document) {
    const auto& schema = field(document, "schema");
    const auto& provenance = field(document, "provenance");
    check_restart(field(schema, "name") == JsonValue::string(io::output_schema_name) &&
                  schema.members().size() == 2 &&
                  read_integer(field(schema, "version"), "method.guess") == io::output_schema_version &&
                  field(document, "status") == JsonValue::string("success") &&
                  field(provenance, "program") == JsonValue::string(program),
                  "Restart file must be a successful version-3 mahoqc-nddo output");
    const auto& input = field(document, "input");
    const auto& system = field(input, "system");
    const auto& method = field(input, "method");
    const auto& results = field(document, "results");
    const auto& parameters = field(results, "parameter_set");
    check_restart(field(parameters, "name") == field(method, "name"), "Inconsistent restart method");
    const auto& files = field(provenance, "data_files");
    io::require_kind(files, JsonKind::array, "method.guess");
    check_restart(std::any_of(files.elements().begin(), files.elements().end(), [&](const auto& entry) {
        return field(entry, "kind") == JsonValue::string("nddo_parameters") &&
               field(entry, "name") == field(parameters, "name") &&
               field(entry, "sha256") == field(parameters, "sha256");
    }), "Restart parameter SHA-256 or method disagrees with its provenance");
    auto record = JsonValue::object();
    record.add("method", field(method, "name"));
    record.add("sha256", field(parameters, "sha256"));
    record.add("elements", element_order(system));
    record.add("charge", field(system, "charge"));
    record.add("multiplicity", field(system, "multiplicity"));
    record.add("reference", field(method, "reference"));
    auto& orbitals = record.add("orbitals", JsonValue::object());
    const auto& blocks = field(results, "orbitals");
    io::require_kind(blocks, JsonKind::object, "method.guess");
    for (const auto& entry : blocks.members()) {
        auto& block = orbitals.add(entry.key, JsonValue::object());
        block.add("occupations", field(entry.value, "occupations"));
        block.add("coefficients", field(entry.value, "coefficients"));
    }
    return record;
}

struct Restart {
    JsonValue record;
    std::array<std::string, 2> bytes;
};

std::string restart_name(std::string_view name) { return "guess_coefficients_" + std::string(name); }

// Read columns in the same format as mahoqc-scf. The solver checks them in the
// identity metric, using its own restart tolerance; there is no renormalization.
template <RealScalar Real>
std::vector<linalg::Matrix<Real>> read_restart(const JsonValue& guess, const io::Input<Real>& input,
                                               const io::InputSource& source,
                                               const system::Molecule<Real>& molecule,
                                               const nddo::ParameterSet& set, bool uhf, Restart& restart) {
    try {
        io::require_known_keys(guess, {"kind", "file", "record"}, "method.guess");
        check_restart(field(guess, "kind") == JsonValue::string("restart"), "Unknown NDDO guess kind");
        const auto* file = guess.find("file");
        const auto* record = guess.find("record");
        check_restart((file == nullptr) != (record == nullptr), "Specify exactly one restart file or record");
        auto directory = input.settings.output.directory;
        if (file) {
            const std::string name = read_string(*file, "method.guess.file");
            check_restart(!name.empty() && name.find('\0') == std::string::npos, "Invalid restart file name");
            const io::InputDocument doc = io::load_input_document(fs::absolute(source.directory / name).string());
            restart.record = source_record(doc.json);
            const auto& dir = field(field(field(doc.json, "input"), "output"), "directory");
            const auto path = fs::path(read_string(dir, "method.guess"));
            check_restart(!path.empty() && !path.is_absolute() &&
                          path.native().find('\0') == std::string::npos &&
                          std::none_of(path.begin(), path.end(), [](const auto& part) { return part == ".."; }),
                          "Invalid restart side-car directory");
            directory = doc.source.directory / path;
        } else {
            restart.record = *record;
        }
        const auto& meta = restart.record;
        io::require_known_keys(meta, {"method", "sha256", "elements", "charge", "multiplicity", "reference",
                                      "orbitals"}, "method.guess.record");
        check_restart(field(meta, "method") == JsonValue::string(nddo::method_name(set.method)), "Restart method differs");
        check_restart(field(meta, "sha256") == JsonValue::string(set.sha256), "Restart parameter SHA-256 differs");
        check_restart(field(meta, "elements") == element_order(field(input.echo, "system")), "Restart element order differs");
        check_restart(read_integer(field(meta, "charge"), "method.guess") == molecule.charge(), "Restart charge differs");
        check_restart(read_integer(field(meta, "multiplicity"), "method.guess") == molecule.multiplicity(),
                      "Restart multiplicity differs");
        check_restart(field(meta, "reference") == JsonValue::string(uhf ? "uhf" : "rhf"), "Restart reference differs");
        Index k = 0, cores = 0;
        for (const auto& nucleus : molecule.nuclei()) {
            const auto* element = set.find(nucleus.atomic_number);
            // The parameters for all elements were checked before reading the restart.
            if (!element) { throw Error(ErrorKind::internal_error, "Missing element was not rejected"); }
            k += element->p ? 4 : 1;
            cores += element->core_charge;
        }
        const auto counts = system::electron_counts(cores, molecule.charge(), molecule.multiplicity());
        const Index electrons[] = {counts.alpha, counts.beta};
        const auto& orbitals = field(meta, "orbitals");
        io::require_kind(orbitals, JsonKind::object, "method.guess");
        const std::size_t spins = uhf ? 2 : 1;
        check_restart(orbitals.members().size() == spins, "Invalid restart spin blocks");
        std::vector<linalg::Matrix<Real>> columns;
        for (std::size_t spin = 0; spin < spins; ++spin) {
            const auto name = orbital_name(uhf, spin);
            const std::string location = io::member_location("method.guess.record.orbitals", name);
            const auto& block = field(orbitals, name);
            io::require_known_keys(block, {"occupations", "coefficients"}, "method.guess.record.orbitals.<block>");
            const auto& occupations = field(block, "occupations");
            io::require_kind(occupations, JsonKind::array, "method.guess");
            check_restart(electrons[spin] <= k && std::cmp_equal(occupations.elements().size(), k),
                          "Invalid restart occupation count");
            for (Index j = 0; j < k; ++j) {
                const Index expected = j < electrons[spin] ? (uhf ? 1 : 2) : 0;
                check_restart(read_integer(occupations.elements()[static_cast<std::size_t>(j)], "method.guess") == expected,
                              "Invalid restart occupations");
            }
            const auto& descriptor = field(block, "coefficients");
            const auto& shape = field(descriptor, "shape");
            io::require_kind(shape, JsonKind::array, "method.guess");
            check_restart(descriptor.find("file") && shape.elements().size() == 2 &&
                          read_integer(shape.elements()[0], "method.guess") == k &&
                          read_integer(shape.elements()[1], "method.guess") == k,
                          "Invalid restart coefficient side-car shape");
            const auto data = io::read_array_with_bytes<Real>(descriptor, io::member_location(location, "coefficients"),
                                                              directory, "dimensionless", &restart.bytes[spin]);
            auto& occupied = columns.emplace_back(k, electrons[spin]);
            std::copy_n(data.values.begin(), static_cast<std::size_t>(k * electrons[spin]), occupied.data());
        }
        return columns;
    } catch (const Error& error) {
        if ((error.kind() == ErrorKind::invalid_input || error.kind() == ErrorKind::io_failure) &&
            error.location() != "system.charge" && error.location() != "system.multiplicity") {
            throw Error(ErrorKind::invalid_input, error.what(), "method.guess");
        }
        throw;
    } catch (const fs::filesystem_error&) {
        throw_invalid_input("method.guess", "Cannot resolve the restart file path");
    }
}

JsonValue archive_restart(Restart& restart, bool uhf, const io::OutputOptions& output) {
    auto blocks = JsonValue::object();
    for (std::size_t spin = 0; spin < (uhf ? 2U : 1U); ++spin) {
        const auto name = orbital_name(uhf, spin);
        auto block = field(field(restart.record, "orbitals"), name);
        const auto archived = io::archive_side_car(field(block, "coefficients"), restart.bytes[spin],
                                                  restart_name(name), output);
        replace(block, "coefficients", archived);
        blocks.add(name, std::move(block));
    }
    replace(restart.record, "orbitals", std::move(blocks));
    auto guess = JsonValue::object();
    guess.add("kind", JsonValue::string("restart"));
    guess.add("record", std::move(restart.record));
    return guess;
}

#include "report.hpp"

template <RealScalar Real>
JsonValue calculate(const io::InputDocument& doc, io::OutputParts& parts) {
    parts.provenance = io::provenance_record(program, io::scalar_type_record<Real>(), backend());
    const auto input = io::read_input<Real>(doc.json, doc.source, thresholds);
    parts.input = input.echo;
    if (doc.json.find("basis")) { throw_invalid_input("basis", "The NDDO method fixes its basis"); }
    if (const JsonValue* symmetry = doc.json.find("symmetry")) {
        io::require_known_keys(*symmetry, {"enabled"}, "symmetry");
        if (io::read_boolean(require_member(*symmetry, "enabled", "symmetry"), "symmetry.enabled")) {
            throw Error(ErrorKind::unsupported, "Symmetry is off for NDDO", "symmetry.enabled");
        }
    }
    if (input.method.is_null()) { throw_invalid_input("method", "mahoqc-nddo requires method"); }
    io::require_known_keys(input.method, {"name", "reference", "max_iterations", "guess"}, "method");
    const auto name = read_string(require_member(input.method, "name", "method"), "method.name");
    const auto method = method_by_name(name);
    const auto* ref = input.method.find("reference");
    if (!ref && input.system.multiplicity != 1) {
        throw_invalid_input("method.reference", "An explicit reference is required for multiplicity greater than 1");
    }
    const std::string reference = ref ? read_string(*ref, "method.reference") : "rhf";
    if (reference != "rhf" && reference != "uhf") {
        throw_invalid_input("method.reference", "Expected rhf or uhf");
    }
    const bool uhf = reference == "uhf";
    if (!uhf && input.system.multiplicity != 1) { throw_invalid_input("system.multiplicity", "RHF requires a singlet"); }
    auto options = nddo::default_options<Real>(uhf ? nddo::Reference::uhf : nddo::Reference::rhf);
    if (const JsonValue* cap = input.method.find("max_iterations")) {
        options.max_iterations = read_integer(*cap, "method.max_iterations");
        if (options.max_iterations < 2) { throw_invalid_input("method.max_iterations", "Expected at least 2"); }
    }
    auto guess = guess_record(input.method);
    const bool restarting = guess.kind() == JsonKind::object;
    if (!restarting) { options.guess = ordinary_guess(guess); }
    const auto& numerics = input.settings.numerics;
    options.energy_change = io::read_threshold(numerics, "energy_change", options.energy_change);
    options.orbital_gradient = io::read_threshold(numerics, "orbital_gradient", options.orbital_gradient);
    parts.thresholds = JsonValue::object();
    parts.thresholds.add("energy_change", io::scalar_value(options.energy_change));
    parts.thresholds.add("orbital_gradient", io::scalar_value(options.orbital_gradient));
    auto echo_thresholds = JsonValue::object();
    for (const auto& value : parts.thresholds.members()) {
        const auto* supplied = numerics.thresholds.find(value.key);
        echo_thresholds.add(value.key, supplied ? *supplied : value.value);
    }
    JsonValue numerics_echo = *parts.input.find("numerics");
    replace(numerics_echo, "thresholds", std::move(echo_thresholds));
    replace(parts.input, "numerics", std::move(numerics_echo));
    auto symmetry = JsonValue::object();
    symmetry.add("enabled", JsonValue::boolean(false));
    replace(parts.input, "symmetry", std::move(symmetry));

    const auto molecule = system::make_molecule(input.system);
    const auto dir = data_directory();
    parts.run.data_directory = JsonValue::object();
    parts.run.data_directory.add("path", visible_path(dir.path));
    parts.run.data_directory.add("source", JsonValue::string(basis::source_name(dir.source)));
    const auto set = nddo::read_parameter_set(dir.path, method);
    auto parameters = parameter_record(set);
    auto data = JsonValue::object();
    data.add("kind", JsonValue::string("nddo_parameters"));
    for (const auto& item : parameters.members()) { data.add(item.key, item.value); }
    parts.data_files.append(std::move(data));
    parts.provenance.add("method_constants_set", JsonValue::string(nddo::mndo1977.name));
    check_elements(input.system.geometry, molecule, set);

    Restart restart;
    const auto occupied = restarting ? read_restart(guess, input, doc.source, molecule, set, uhf, restart)
                                     : std::vector<linalg::Matrix<Real>>{};
    const auto result = nddo::calculate(molecule, set, options, occupied);
    const auto& output = input.settings.output;
    try {
        io::check_output_directory(output);
        auto method_echo = JsonValue::object();
        method_echo.add("name", JsonValue::string(name));
        method_echo.add("reference", JsonValue::string(reference));
        method_echo.add("max_iterations", JsonValue::integer(options.max_iterations));
        method_echo.add("guess", restarting ? archive_restart(restart, uhf, output) : std::move(guess));
        replace(parts.input, "method", std::move(method_echo));
        parts.warnings = result.warnings;
        for (auto& warning : parts.warnings) {
            if (warning.starts_with("The start \"")) { warning = failed_start_message(std::move(warning)); }
        }
        return report(result, molecule, set, std::move(parameters), output, uhf, options.max_iterations);
    } catch (const Error& error) {
        if (error.kind() != ErrorKind::io_failure) { throw; }
        throw Error(error.kind(), error.what(), "output.directory");
    }
}

JsonValue run(std::string_view argument, io::OutputParts& parts) {
    const auto doc = io::load_input_document(argument);
    const auto settings = io::read_run_settings(doc.json, doc.source, thresholds);
    set_threads(settings.numerics.threads);
    establish_numerical_context(settings.numerics.numerical_context());
    const auto& type = settings.numerics.scalar_type;
    if (type == "binary32") { return calculate<Binary32>(doc, parts); }
    if (type == "binary64") { return calculate<Binary64>(doc, parts); }
#if defined(MAHOQC_ENABLE_BINARY128)
    if (type == "binary128") { return calculate<Binary128>(doc, parts); }
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (type == "mpfr") { return calculate<MultiPrecision>(doc, parts); }
#endif
    throw Error(ErrorKind::internal_error, "No instantiation for the scalar type " + type);
}
} // namespace

int main(int argc, char** argv) {
    if (const std::optional<int> status = mahoqc::app::answer_version(argc, argv, program)) { return *status; }
    const auto start = std::chrono::steady_clock::now();
    mahoqc::io::OutputParts parts;
    parts.run.started = std::chrono::system_clock::now();
    const auto finish = [&] {
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
    };
    JsonValue output;
    int status = 0;
    try {
        parts.provenance = io::provenance_record(program, JsonValue(), backend());
        if (argc != 2) {
            throw Error(ErrorKind::invalid_input, "usage: mahoqc-nddo <input.json>, or mahoqc-nddo - for standard input");
        }
        auto results = run(argv[1], parts);
        finish();
        output = io::success_document(parts, std::move(results));
    } catch (...) {
        finish();
        try {
            auto error = io::error_report(std::current_exception());
            if (error.kind == ErrorKind::not_converged) {
                error.message = failed_start_message(std::move(error.message));
            }
            output = io::error_document(parts, error);
        } catch (const std::exception& error) {
            std::cerr << program << ": cannot write the error document: " << error.what() << '\n';
            return 1;
        }
        status = 1;
    }
    std::cout << io::write_json(output);
    std::cout.flush();
    if (!std::cout) {
        std::cerr << program << ": cannot write the output document\n";
        return 1;
    }
    return status;
}
