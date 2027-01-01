// Reading the input document. See input.hpp and
// docs/design/input-output-schema.md, "Input document".

#include "mahoqc/io/input.hpp"

#include "file_access.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <iterator>
#include <unistd.h>
#include <utility>
#include <vector>

namespace mahoqc::io {

void check_output_directory(const OutputOptions& output) {
    // The trailing dot requires a directory, not just a writable file.
    if (::access((output.directory / ".").c_str(), W_OK | X_OK) != 0) {
        throw Error(ErrorKind::io_failure,
                    "Cannot write to output directory " + output.directory.string(),
                    "output.directory");
    }
}

namespace {

const std::string root;

bool has_nul(std::string_view text) noexcept { return text.find('\0') != std::string_view::npos; }

// A copy of `value`, or the integer `fallback` when `value` is null.
JsonValue echo_integer(const JsonValue* value, std::int64_t fallback) {
    return (value != nullptr) ? *value : JsonValue::integer(fallback);
}

// Checks the schema record, which must be the first member of the document.
JsonValue read_schema(const JsonValue& document) {
    const std::string location = member_location(root, "schema");
    const JsonValue& schema = require_member(document, "schema", root);
    if (document.members().front().key != "schema") {
        throw_invalid_input(location, "The schema record must be the first member of the document");
    }
    require_known_keys(schema, {"name", "version"}, location);
    const std::string name_location = member_location(location, "name");
    const std::string& name = read_string(require_member(schema, "name", location), name_location);
    if (name != input_schema_name) {
        throw_invalid_input(name_location, "The schema name is \"" + visible_text(name) +
                                               "\", not \"" + std::string(input_schema_name) +
                                               "\"");
    }
    const std::string version_location = member_location(location, "version");
    const std::int64_t version =
        read_integer(require_member(schema, "version", location), version_location);
    if (version != input_schema_version) {
        throw_invalid_input(version_location, "Schema version " + std::to_string(version) +
                                                  " is not supported; this program reads version " +
                                                  std::to_string(input_schema_version));
    }
    JsonValue echo = JsonValue::object();
    echo.add("name", JsonValue::string(input_schema_name));
    echo.add("version", JsonValue::integer(input_schema_version));
    return echo;
}

// The name in messages of a method that refuses the complex scalar types by name as
// unsupported (docs/design/ci.md and docs/design/cc.md); empty for other programs, for
// which these names are unknown.
std::string_view real_only_method(std::initializer_list<std::string_view> sections) {
    for (const std::string_view section : sections) {
        if (section == "ci") {
            return "CI";
        }
        if (section == "cc") {
            return "Coupled cluster";
        }
    }
    return {};
}

Numerics read_numerics(const JsonValue& document, JsonValue& echo,
                       std::initializer_list<std::string_view> threshold_names,
                       std::string_view real_only) {
    const std::string location = member_location(root, "numerics");
    const JsonValue& numerics = require_member(document, "numerics", root);
    require_known_keys(numerics, {"scalar_type", "precision_bits", "threads", "thresholds"},
                       location);
    Numerics result;
    echo = JsonValue::object();

    const std::string type_location = member_location(location, "scalar_type");
    // `numerics` and its scalar_type are required (input-output-schema.md,
    // "Numerics").
    result.scalar_type =
        read_string(require_member(numerics, "scalar_type", location), type_location);
    if (!real_only.empty() &&
        (result.scalar_type == "complex" || result.scalar_type == "complex_binary32" ||
         result.scalar_type == "complex_binary64" || result.scalar_type == "complex_binary128" ||
         result.scalar_type == "complex_mpfr" || result.scalar_type == "complex64" ||
         result.scalar_type == "complex128")) {
        throw Error(ErrorKind::unsupported, std::string(real_only) + " requires real orbitals",
                    type_location);
    }
    if (!is_scalar_type_name(result.scalar_type)) {
        throw_invalid_input(type_location,
                            "Unknown scalar type \"" + visible_text(result.scalar_type) +
                                "\"; the scalar types are binary32, binary64, binary128, and mpfr");
    }
    if (!is_scalar_type_enabled(result.scalar_type)) {
        throw Error(ErrorKind::unsupported,
                    "The scalar type " + result.scalar_type + " was not built into this program",
                    type_location);
    }
    echo.add("scalar_type", JsonValue::string(result.scalar_type));

    const std::string precision_location = member_location(location, "precision_bits");
    const JsonValue* precision = numerics.find("precision_bits");
    const bool is_mpfr = result.scalar_type == "mpfr";
    if (precision != nullptr && !is_mpfr) {
        throw_invalid_input(precision_location,
                            "precision_bits is given only for the scalar type mpfr");
    }
    if (is_mpfr) {
        if (precision != nullptr) {
            const std::int64_t bits = read_integer(*precision, precision_location);
            if (bits < minimum_mpfr_precision_bits) {
                throw_invalid_input(precision_location,
                                    "The precision of mpfr must be at least " +
                                        std::to_string(minimum_mpfr_precision_bits) +
                                        " bits, not " + std::to_string(bits));
            }
            if (bits > maximum_input_precision_bits) {
                throw_invalid_input(precision_location,
                                    "The precision of mpfr must be at most " +
                                        std::to_string(maximum_input_precision_bits) +
                                        " bits, not " + std::to_string(bits));
            }
            result.precision_bits = static_cast<long>(bits);
        }
        echo.add("precision_bits", echo_integer(precision, result.precision_bits));
    }

    const std::string threads_location = member_location(location, "threads");
    const JsonValue* threads = numerics.find("threads");
    if (threads != nullptr) {
        result.threads = read_integer(*threads, threads_location);
        if (result.threads < 1) {
            throw_invalid_input(threads_location, "The number of threads must be at least 1");
        }
    }
    echo.add("threads", echo_integer(threads, result.threads));

    if (const JsonValue* thresholds = numerics.find("thresholds"); thresholds != nullptr) {
        require_known_keys(*thresholds, threshold_names, member_location(location, "thresholds"));
        result.thresholds = *thresholds;
    }
    echo.add("thresholds", result.thresholds);
    return result;
}

// Whether the relative path `text` names a directory below the input
// directory: nonempty, not absolute, no NUL, and no ".." component.
bool is_directory_below(std::string_view text) noexcept {
    if (text.empty() || text.front() == '/' || has_nul(text)) {
        return false;
    }
    std::size_t start = 0;
    while (start <= text.size()) {
        std::size_t end = text.find('/', start);
        if (end == std::string_view::npos) {
            end = text.size();
        }
        if (text.substr(start, end - start) == "..") {
            return false;
        }
        start = end + 1;
    }
    return true;
}

OutputOptions read_output(const JsonValue& document, const InputSource& source, JsonValue& echo) {
    const std::string location = member_location(root, "output");
    OutputOptions result;
    const JsonValue* output = document.find("output");
    const JsonValue empty = JsonValue::object();
    if (output == nullptr) {
        output = &empty;
    }
    require_known_keys(*output, {"directory", "prefix", "inline_limit"}, location);

    const JsonValue* directory = output->find("directory");
    if (directory != nullptr) {
        const std::string directory_location = member_location(location, "directory");
        result.directory_text = read_string(*directory, directory_location);
        if (!is_directory_below(result.directory_text)) {
            throw_invalid_input(directory_location,
                                "The output directory \"" + visible_text(result.directory_text) +
                                    "\" must be a nonempty relative path without a \"..\" "
                                    "component");
        }
    }
    result.directory = source.directory / result.directory_text;

    const std::string prefix_location = member_location(location, "prefix");
    const JsonValue* prefix = output->find("prefix");
    if (prefix != nullptr) {
        result.prefix = read_string(*prefix, prefix_location);
        if (!is_plain_file_name(result.prefix)) {
            throw_invalid_input(prefix_location,
                                "The prefix \"" + visible_text(result.prefix) +
                                    "\" is not a plain file name: it must be nonempty, hold only "
                                    "ASCII letters, digits, '_', '-', and '.', and not begin with "
                                    "'.'");
        }
    } else if (!source.file_stem.empty()) {
        // The default prefix, the name of the input file without its
        // extension, must itself be a plain file name.
        if (!is_valid_utf8(source.file_stem) || !is_plain_file_name(source.file_stem)) {
            throw_invalid_input(prefix_location,
                                "The input file name \"" +
                                    to_valid_utf8(visible_text(source.file_stem)) +
                                    "\" does not give a plain file name as the default prefix; "
                                    "set output.prefix");
        }
        result.prefix = source.file_stem;
    }

    const JsonValue* inline_limit = output->find("inline_limit");
    if (inline_limit != nullptr) {
        const std::string limit_location = member_location(location, "inline_limit");
        result.inline_limit = read_integer(*inline_limit, limit_location);
        if (result.inline_limit < 0) {
            throw_invalid_input(limit_location, "The inline limit must not be negative");
        }
    }

    echo = JsonValue::object();
    echo.add("directory", JsonValue::string(result.directory_text));
    if (!result.prefix.empty()) {
        echo.add("prefix", JsonValue::string(result.prefix));
    }
    echo.add("inline_limit", echo_integer(inline_limit, result.inline_limit));
    return result;
}

// The optional top-level sections that one executable may own and accept
// (docs/design/gradients.md, "The executables": `optimization` for
// mahoqc-optimize, `frequencies` for mahoqc-frequencies; docs/design/mp2.md
// for mahoqc-mp2; `mp2` and `mp2_gradient` for mahoqc-mp2-gradient and, with
// `method.correlation`, for mahoqc-optimize and mahoqc-frequencies, mp2-gradients.md;
// `ci` for mahoqc-ci; `cc` for mahoqc-cc; `cc` and `cc_gradient` for mahoqc-cc-gradient and
// for the same two programs, cc-gradients.md; `gausslet` for mahoqc-gausslet-scf;
// `gausslet_mp2` for mahoqc-gausslet-mp2; `gausslet_cc` for mahoqc-gausslet-cc). Every other
// executable refuses them as unknown keys.
constexpr std::array<std::string_view, 10> owned_section_names{
    "optimization", "frequencies", "mp2",          "mp2_gradient", "ci",
    "cc",           "cc_gradient", "gausslet",     "gausslet_mp2", "gausslet_cc"};

void check_document(const JsonValue& document, std::initializer_list<std::string_view> sections) {
    require_kind(document, JsonKind::object, std::string(document_location));
    if (sections.size() == 0) {
        require_known_keys(document, {"schema", "system", "method", "basis", "symmetry", "numerics", "output"},
                           root);
        return;
    }
    std::vector<std::string_view> allowed{"schema", "system", "method", "basis", "symmetry", "numerics", "output"};
    for (const std::string_view section : sections) {
        if (std::find(owned_section_names.begin(), owned_section_names.end(), section) ==
            owned_section_names.end()) {
            throw Error(ErrorKind::internal_error, "io: " + std::string(section) + " is not an optional section");
        }
        allowed.push_back(section);
    }
    require_keys_in(document, allowed, root);
}

detail::GeometryText read_inline_geometry(const JsonValue& geometry, const std::string& location) {
    require_known_keys(geometry, {"unit", "atoms"}, location);
    detail::GeometryText result;
    const JsonValue* unit = geometry.find("unit");
    if (unit != nullptr) {
        const std::string unit_location = member_location(location, "unit");
        const std::string& name = read_string(*unit, unit_location);
        if (name == "angstrom") {
            result.unit = LengthUnit::angstrom;
        } else if (name == "bohr") {
            result.unit = LengthUnit::bohr;
        } else {
            throw_invalid_input(unit_location, "Unknown length unit \"" + visible_text(name) +
                                                   "\"; the units are angstrom and bohr");
        }
    }
    const std::string atoms_location = member_location(location, "atoms");
    const JsonValue& atoms = require_member(geometry, "atoms", location);
    require_kind(atoms, JsonKind::array, atoms_location);
    if (atoms.elements().empty()) {
        throw_invalid_input(atoms_location, "A geometry has at least one atom");
    }
    for (std::size_t index = 0; index < atoms.elements().size(); ++index) {
        const std::string atom_location = element_location(atoms_location, index);
        const JsonValue& atom = atoms.elements()[index];
        require_known_keys(atom, {"element", "position"}, atom_location);
        detail::GeometryText::AtomText atom_text;
        const std::string element_location_text = member_location(atom_location, "element");
        atom_text.element =
            read_string(require_member(atom, "element", atom_location), element_location_text);
        if (!is_element_symbol(atom_text.element)) {
            throw_invalid_input(element_location_text,
                                "\"" + visible_text(atom_text.element) +
                                    "\" is not written as an element symbol");
        }
        const std::string position_location = member_location(atom_location, "position");
        const JsonValue& position = require_member(atom, "position", atom_location);
        require_kind(position, JsonKind::array, position_location);
        if (position.elements().size() != 3) {
            throw_invalid_input(position_location, "A position has three coordinates, not " +
                                                       std::to_string(position.elements().size()));
        }
        for (std::size_t axis = 0; axis < 3; ++axis) {
            atom_text.locations[axis] = element_location(position_location, axis);
            atom_text.coordinates[axis] =
                read_decimal_text(position.elements()[axis], atom_text.locations[axis]);
        }
        result.atoms.push_back(std::move(atom_text));
    }
    return result;
}

detail::GeometryText read_geometry_file(const JsonValue& geometry, const std::string& location,
                                        const InputSource& source) {
    require_known_keys(geometry, {"file"}, location);
    const std::string file_location = member_location(location, "file");
    const std::string& name =
        read_string(require_member(geometry, "file", location), file_location);
    if (name.empty() || has_nul(name)) {
        throw_invalid_input(file_location, "The geometry file must be a nonempty path");
    }
    const std::filesystem::path path = source.directory / name;
    std::string text;
    try {
        text = detail::read_file(path);
    } catch (const Error& error) {
        throw Error(error.kind(), error.what(), file_location);
    }
    XyzFile file;
    try {
        file = parse_xyz(text);
    } catch (const Error& error) {
        throw Error(error.kind(),
                    visible_text(name) + ", " + error.location() + ": " + error.what(),
                    file_location);
    }
    detail::GeometryText result;
    result.unit = LengthUnit::angstrom;
    result.file = name;
    for (std::size_t index = 0; index < file.atoms.size(); ++index) {
        detail::GeometryText::AtomText atom_text;
        atom_text.element = file.atoms[index].element;
        atom_text.coordinates = file.atoms[index].coordinates;
        atom_text.line = file.atoms[index].line;
        atom_text.element_column = file.atoms[index].element_column;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            atom_text.locations[axis] = file_location;
            atom_text.contexts[axis] = visible_text(name) + ", line " +
                                       std::to_string(file.atoms[index].line) + ", column " +
                                       std::to_string(file.atoms[index].columns[axis]) + ": ";
        }
        result.atoms.push_back(std::move(atom_text));
    }
    return result;
}

// A geometry read from a file, as an inline geometry with the decimal text of
// the file.
JsonValue echo_geometry(const detail::GeometryText& geometry) {
    JsonValue echo = JsonValue::object();
    echo.add("unit", JsonValue::string(to_string(geometry.unit)));
    JsonValue& atoms = echo.add("atoms", JsonValue::array());
    for (const detail::GeometryText::AtomText& atom_text : geometry.atoms) {
        JsonValue& atom = atoms.append(JsonValue::object());
        atom.add("element", JsonValue::string(atom_text.element));
        JsonValue& position = atom.add("position", JsonValue::array());
        for (const std::string& coordinate : atom_text.coordinates) {
            position.append(JsonValue::number(coordinate));
        }
    }
    return echo;
}

// The echo of an inline geometry: the unit, with its default filled in, and
// each atom with its element and its position as given, so that a coordinate
// keeps its decimal text and the JSON kind (number or string) it was given in.
JsonValue echo_inline_geometry(LengthUnit unit, const JsonValue& atoms) {
    JsonValue echo = JsonValue::object();
    echo.add("unit", JsonValue::string(to_string(unit)));
    JsonValue& echo_atoms = echo.add("atoms", JsonValue::array());
    for (const JsonValue& atom : atoms.elements()) {
        JsonValue& echo_atom = echo_atoms.append(JsonValue::object());
        echo_atom.add("element", *atom.find("element"));
        echo_atom.add("position", *atom.find("position"));
    }
    return echo;
}

// The document as a whole, the schema record, `numerics`, and `output`; the
// sections `system`, `method`, and `basis` for their presence and kind only.
// No file is read.
RunSettings read_settings(const JsonValue& document, const InputSource& source,
                          JsonValue& schema_echo, JsonValue& numerics_echo,
                          JsonValue& output_echo,
                          std::initializer_list<std::string_view> threshold_names,
                          std::initializer_list<std::string_view> sections) {
    check_document(document, sections);
    RunSettings settings;
    schema_echo = read_schema(document);
    settings.numerics =
        read_numerics(document, numerics_echo, threshold_names, real_only_method(sections));
    settings.output = read_output(document, source, output_echo);
    require_kind(require_member(document, "system", root), JsonKind::object,
                 member_location(root, "system"));
    for (const std::string_view section : {"method", "basis", "symmetry"}) {
        if (const JsonValue* value = document.find(section); value != nullptr) {
            require_kind(*value, JsonKind::object, member_location(root, section));
        }
    }
    for (const std::string_view section : sections) {
        if (const JsonValue* value = document.find(section); value != nullptr) {
            require_kind(*value, JsonKind::object, member_location(root, section));
        }
    }
    return settings;
}

} // namespace

std::string_view to_string(LengthUnit unit) noexcept {
    switch (unit) {
    case LengthUnit::angstrom:
        return "angstrom";
    case LengthUnit::bohr:
        return "bohr";
    }
    return "angstrom";
}

bool is_scalar_type_name(std::string_view name) noexcept {
    return name == "binary32" || name == "binary64" || name == "binary128" || name == "mpfr";
}

bool is_scalar_type_enabled(std::string_view name) noexcept {
    if (name == "binary32" || name == "binary64") {
        return true;
    }
#if defined(MAHOQC_ENABLE_BINARY128)
    if (name == "binary128") {
        return true;
    }
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (name == "mpfr") {
        return true;
    }
#endif
    return false;
}

InputSource input_source_for_file(const std::filesystem::path& path) {
    InputSource source;
    source.directory = path.parent_path();
    if (source.directory.empty()) {
        source.directory = ".";
    }
    source.file_stem = path.stem().string();
    return source;
}

InputSource input_source_for_standard_input() {
    InputSource source;
    source.directory = ".";
    return source;
}

InputDocument load_input_document(std::string_view argument) {
    InputDocument document;
    std::string text;
    if (argument == "-") {
        document.source = input_source_for_standard_input();
        text.assign(std::istreambuf_iterator<char>(std::cin), std::istreambuf_iterator<char>());
        if (std::cin.bad()) {
            throw Error(ErrorKind::io_failure, "Cannot read the input from standard input");
        }
    } else {
        const std::filesystem::path path{std::string(argument)};
        document.source = input_source_for_file(path);
        text = detail::read_file(path);
    }
    document.json = parse_json(text);
    return document;
}

RunSettings read_run_settings(const JsonValue& document, const InputSource& source,
                              std::initializer_list<std::string_view> threshold_names,
                              std::initializer_list<std::string_view> sections) {
    JsonValue schema_echo;
    JsonValue numerics_echo;
    JsonValue output_echo;
    return read_settings(document, source, schema_echo, numerics_echo, output_echo, threshold_names, sections);
}

namespace detail {

InputText read_input_text(const JsonValue& document, const InputSource& source,
                          std::initializer_list<std::string_view> threshold_names,
                          std::initializer_list<std::string_view> sections) {
    InputText result;
    JsonValue schema_echo;
    JsonValue numerics_echo;
    JsonValue output_echo;
    result.settings = read_settings(document, source, schema_echo, numerics_echo, output_echo,
                                    threshold_names, sections);

    // The system. Charge and multiplicity are required integers without
    // defaults, and the multiplicity is at least 1 (input-output-schema.md,
    // "System").
    const std::string system_location = member_location(root, "system");
    const JsonValue& system = require_member(document, "system", root);
    require_known_keys(system, {"geometry", "charge", "multiplicity"}, system_location);
    const std::string geometry_location = member_location(system_location, "geometry");
    const JsonValue& geometry = require_member(system, "geometry", system_location);
    require_kind(geometry, JsonKind::object, geometry_location);
    const bool from_file = geometry.find("file") != nullptr;
    result.geometry = from_file ? read_geometry_file(geometry, geometry_location, source)
                                : read_inline_geometry(geometry, geometry_location);

    const JsonValue& charge = require_member(system, "charge", system_location);
    result.charge = read_integer(charge, member_location(system_location, "charge"));
    const std::string multiplicity_location = member_location(system_location, "multiplicity");
    const JsonValue& multiplicity = require_member(system, "multiplicity", system_location);
    result.multiplicity = read_integer(multiplicity, multiplicity_location);
    if (result.multiplicity < 1) {
        throw_invalid_input(multiplicity_location, "The multiplicity must be at least 1");
    }

    // `method` and `basis` are optional objects, passed on and echoed as given;
    // the module that reads a section checks its keys and fills in its
    // defaults (input-output-schema.md, "Input document").
    if (const JsonValue* method = document.find("method"); method != nullptr) {
        require_kind(*method, JsonKind::object, member_location(root, "method"));
        result.method = *method;
    }
    if (const JsonValue* basis = document.find("basis"); basis != nullptr) {
        require_kind(*basis, JsonKind::object, member_location(root, "basis"));
        result.basis = *basis;
    }

    // The echo, in the order of the schema.
    result.echo = JsonValue::object();
    result.echo.add("schema", std::move(schema_echo));
    JsonValue& system_echo = result.echo.add("system", JsonValue::object());
    system_echo.add("geometry", from_file ? echo_geometry(result.geometry)
                                          : echo_inline_geometry(result.geometry.unit,
                                                                 *geometry.find("atoms")));
    system_echo.add("charge", charge);
    system_echo.add("multiplicity", multiplicity);
    if (!result.method.is_null()) {
        result.echo.add("method", result.method);
    }
    if (!result.basis.is_null()) {
        result.echo.add("basis", result.basis);
    }
    if (const JsonValue* symmetry = document.find("symmetry")) { result.echo.add("symmetry", *symmetry); }
    // An owned optional section as given, after `symmetry`; its executable
    // checks its keys and fills in its defaults.
    for (const std::string_view section : sections) {
        if (const JsonValue* value = document.find(section)) { result.echo.add(section, *value); }
    }
    result.echo.add("numerics", std::move(numerics_echo));
    result.echo.add("output", std::move(output_echo));
    return result;
}

void check_instantiation(const RunSettings& settings, std::string_view scalar_type_name,
                         long precision_bits) {
    if (settings.numerics.scalar_type != scalar_type_name) {
        throw Error(ErrorKind::internal_error,
                    "io: the input requests the scalar type " + settings.numerics.scalar_type +
                        " but is read as " + std::string(scalar_type_name));
    }
    if (scalar_type_name == "mpfr" && precision_bits != settings.numerics.precision_bits) {
        throw Error(ErrorKind::internal_error,
                    "io: the input requests " + std::to_string(settings.numerics.precision_bits) +
                        " bits but the numerical context has " + std::to_string(precision_bits));
    }
}

} // namespace detail

} // namespace mahoqc::io
