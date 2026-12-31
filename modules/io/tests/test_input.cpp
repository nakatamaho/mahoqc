// Tests of reading the input document (input.hpp) for every enabled real type:
// the schema record, the geometry inline and from an XYZ file, `numerics`, and
// `output`, the echo of the input, and the errors of malformed documents with
// their locations. See docs/verification/io.md.

#include "file_access.hpp"
#include "mahoqc/core/constants.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/json.hpp"
#include "test_support.hpp"

#include <fstream>
#include <string>
#include <string_view>

namespace {

using mahoqc::ErrorKind;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::io::InputSource;
using mahoqc::io::JsonValue;
using mahoqc::io::parse_json;

// `text` with every "@TYPE@" replaced by `type`.
std::string with_type(std::string_view text, std::string_view type) {
    std::string result(text);
    const std::string placeholder = "@TYPE@";
    for (std::size_t position = result.find(placeholder); position != std::string::npos;
         position = result.find(placeholder, position)) {
        result.replace(position, placeholder.size(), type);
    }
    return result;
}

// A valid input document with an inline geometry in bohr.
constexpr std::string_view valid_document = R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {
    "geometry": {
      "unit": "bohr",
      "atoms": [
        {"element": "O", "position": [0.0, -0, "0.1173"]},
        {"element": "He", "position": [1E+1, 2.5e-1, -3]}
      ]
    },
    "charge": -1,
    "multiplicity": 2
  },
  "method": {"name": "hf"},
  "numerics": {"scalar_type": "@TYPE@"}
})";

// `text` parsed and checked with the source of a file "case.json" in
// `directory`.
InputSource source_in(const std::filesystem::path& directory) {
    return mahoqc::io::input_source_for_file(directory / "case.json");
}

void write_text(const std::filesystem::path& path, std::string_view text) {
    std::ofstream stream(path, std::ios::binary);
    stream.write(text.data(), static_cast<std::streamsize>(text.size()));
}

template <RealScalar Real> void test_inline_geometry() {
    const std::string_view type = scalar_traits<Real>::name;
    const JsonValue document = parse_json(with_type(valid_document, type));
    const InputSource source = source_in("/data/run");
    const mahoqc::io::Input<Real> input = mahoqc::io::read_input<Real>(document, source);

    // Coordinates in bohr are converted from their text and nothing else.
    const auto& atoms = input.system.geometry.atoms;
    MAHOQC_CHECK(atoms.size() == 2);
    MAHOQC_CHECK(atoms[0].element == "O" && atoms[1].element == "He");
    MAHOQC_CHECK(input.system.geometry.unit == mahoqc::io::LengthUnit::bohr);
    MAHOQC_CHECK(mahoqc::test::same_representation(atoms[0].position[0], Real(0)));
    // "-0" keeps its sign.
    MAHOQC_CHECK(mahoqc::test::same_representation(atoms[0].position[1], Real(-Real(0))));
    MAHOQC_CHECK(mahoqc::test::same_representation(atoms[0].position[2],
                                                   mahoqc::parse_decimal<Real>("0.1173")));
    MAHOQC_CHECK(atoms[1].position[0] == Real(10));
    MAHOQC_CHECK(atoms[1].position[1] == Real(1) / Real(4));
    MAHOQC_CHECK(atoms[1].position[2] == Real(-3));
    MAHOQC_CHECK(input.system.charge == -1 && input.system.multiplicity == 2);
    MAHOQC_CHECK(input.method == parse_json(R"({"name": "hf"})"));
    MAHOQC_CHECK(input.basis.is_null());

    // Defaults.
    MAHOQC_CHECK(input.settings.numerics.scalar_type == type);
    MAHOQC_CHECK(input.settings.numerics.threads == 1);
    MAHOQC_CHECK(input.settings.numerics.precision_bits == 256);
    MAHOQC_CHECK(input.settings.output.directory_text == ".");
    MAHOQC_CHECK(input.settings.output.directory == std::filesystem::path("/data/run/."));
    MAHOQC_CHECK(input.settings.output.prefix == "case");
    MAHOQC_CHECK(input.settings.output.inline_limit == 1024);

    // The echo: defaults filled in, numbers with the text and the JSON kind of
    // the input, sections in the order of the schema.
    const std::string precision =
        (type == "mpfr") ? "\n    \"precision_bits\": 256," : std::string();
    const std::string expected = with_type(R"({
  "schema": {
    "name": "mahoqc-input",
    "version": 2
  },
  "system": {
    "geometry": {
      "unit": "bohr",
      "atoms": [
        {
          "element": "O",
          "position": [
            0.0,
            -0,
            "0.1173"
          ]
        },
        {
          "element": "He",
          "position": [
            1E+1,
            2.5e-1,
            -3
          ]
        }
      ]
    },
    "charge": -1,
    "multiplicity": 2
  },
  "method": {
    "name": "hf"
  },
  "numerics": {
    "scalar_type": "@TYPE@",)" + precision + R"(
    "threads": 1,
    "thresholds": {}
  },
  "output": {
    "directory": ".",
    "prefix": "case",
    "inline_limit": 1024
  }
}
)",
                                           type);
    MAHOQC_CHECK(mahoqc::io::write_json(input.echo) == expected);
    // The echo is itself a valid input document that reads to the same input.
    const mahoqc::io::Input<Real> again = mahoqc::io::read_input<Real>(input.echo, source);
    MAHOQC_CHECK(again.echo == input.echo);
    MAHOQC_CHECK(mahoqc::test::same_representation(again.system.geometry.atoms[0].position[1],
                                                   atoms[0].position[1]));
}

template <RealScalar Real> void test_angstrom() {
    const std::string_view type = scalar_traits<Real>::name;
    // 1.058354421088 angstrom is exactly twice the CODATA 2022 Bohr radius in
    // angstrom, 0.529177210544, so it is 2 bohr. The computed value carries five
    // roundings, each with a relative error of at most epsilon/2: the
    // coordinate, the Bohr radius, and 1e-10 when they are read, the quotient
    // that forms the factor, and the final division. The relative error is
    // therefore below 3 epsilon (a floating-point comparison tolerance).
    const std::string text = with_type(R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {
    "geometry": {"atoms": [{"element": "H", "position": [1.058354421088, "-0.529177210544", 0]}]},
    "charge": 0,
    "multiplicity": 2
  },
  "numerics": {"scalar_type": "@TYPE@"}
})",
                                       type);
    const mahoqc::io::Input<Real> input = mahoqc::io::read_input<Real>(
        parse_json(text), mahoqc::io::input_source_for_standard_input());
    const auto& position = input.system.geometry.atoms[0].position;
    MAHOQC_CHECK(input.system.geometry.unit == mahoqc::io::LengthUnit::angstrom);
    MAHOQC_CHECK(mahoqc::test::agree(position[0], Real(2), 3));
    MAHOQC_CHECK(mahoqc::test::agree(position[1], Real(-1), 3));
    MAHOQC_CHECK(position[2] == Real(0));
    // Standard input: the input directory is the current directory, and there
    // is no default prefix, so the echo has none.
    MAHOQC_CHECK(input.settings.output.prefix.empty());
    MAHOQC_CHECK(input.echo.find("output")->find("prefix") == nullptr);
    MAHOQC_CHECK(input.echo.find("system")->find("geometry")->find("unit")->string_value() ==
                 "angstrom");

    // A coordinate in angstrom that is finite in Real but not in bohr.
    const std::string largest = mahoqc::format_decimal(scalar_traits<Real>::largest());
    const std::string overflowing = with_type(
        R"({"schema": {"name": "mahoqc-input", "version": 2},
            "system": {"geometry": {"atoms": [{"element": "H", "position": [0, 0, ")" +
            largest + R"("]}]}, "charge": 0, "multiplicity": 2},
            "numerics": {"scalar_type": "@TYPE@"}})",
        type);
    MAHOQC_CHECK_THROWS_AT(
        mahoqc::io::read_input<Real>(parse_json(overflowing),
                                     mahoqc::io::input_source_for_standard_input()),
        ErrorKind::invalid_input, "system.geometry.atoms[0].position[2]");
}

template <RealScalar Real> void test_xyz_geometry() {
    const std::string_view type = scalar_traits<Real>::name;
    mahoqc::test::TemporaryDirectory directory;
    std::filesystem::create_directory(directory.path() / "molecules");
    write_text(directory.path() / "molecules" / "water.xyz",
               "3\r\nwater\r\nO 0.0 0.0 +0.1173\r\nH 0.0 0.7572 -0.4692\r\n"
               "H 0.0 -0.7572 -0.4692\r\n\r\n");
    const std::string text = with_type(R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "molecules/water.xyz"}, "charge": 0, "multiplicity": 1},
  "numerics": {"scalar_type": "@TYPE@", "threads": 4, "thresholds": {}},
  "output": {"directory": "results", "prefix": "w", "inline_limit": 0}
})",
                                       type);
    const InputSource source = source_in(directory.path());
    const mahoqc::io::Input<Real> input = mahoqc::io::read_input<Real>(parse_json(text), source);
    const auto& atoms = input.system.geometry.atoms;
    MAHOQC_CHECK(atoms.size() == 3);
    MAHOQC_CHECK(atoms[2].element == "H");
    // XYZ coordinates are in angstrom.
    const Real bohr_to_angstrom = mahoqc::constants::UnitConversion<Real>::bohr_to_angstrom();
    const Real expected = mahoqc::parse_decimal<Real>("0.7572") / bohr_to_angstrom;
    MAHOQC_CHECK(mahoqc::test::same_representation(atoms[1].position[1], expected));
    MAHOQC_CHECK(input.settings.numerics.threads == 4);
    MAHOQC_CHECK(input.settings.output.directory == directory.path() / "results");
    MAHOQC_CHECK(input.settings.output.prefix == "w");
    MAHOQC_CHECK(input.settings.output.inline_limit == 0);

    // The file is echoed as an inline geometry in angstrom with the text of
    // the file; the plus sign, which JSON does not allow, is removed.
    const JsonValue expected_geometry = parse_json(R"({
  "unit": "angstrom",
  "atoms": [
    {"element": "O", "position": [0.0, 0.0, 0.1173]},
    {"element": "H", "position": [0.0, 0.7572, -0.4692]},
    {"element": "H", "position": [0.0, -0.7572, -0.4692]}
  ]
})");
    MAHOQC_CHECK(*input.echo.find("system")->find("geometry") == expected_geometry);
    MAHOQC_CHECK(*input.echo.find("output") ==
                 parse_json(R"({"directory": "results", "prefix": "w", "inline_limit": 0})"));

    // Errors in the file are reported at the file name, with the line and
    // column in the message.
    write_text(directory.path() / "bad.xyz", "1\n\nH 0 0 0x1\n");
    const std::string bad = with_type(R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "bad.xyz"}, "charge": 0, "multiplicity": 2},
  "numerics": {"scalar_type": "@TYPE@"}
})",
                                      type);
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_input<Real>(parse_json(bad), source),
                           ErrorKind::invalid_input, "system.geometry.file");
    try {
        static_cast<void>(mahoqc::io::read_input<Real>(parse_json(bad), source));
    } catch (const mahoqc::Error& error) {
        MAHOQC_CHECK(std::string(error.what()).find("bad.xyz, line 3, column 7") !=
                     std::string::npos);
    }
    // A coordinate outside the range of the type, in a file.
    write_text(directory.path() / "far.xyz", "1\n\nH 0 0 1e400000000\n");
    const std::string far = with_type(R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "far.xyz"}, "charge": 0, "multiplicity": 2},
  "numerics": {"scalar_type": "@TYPE@"}
})",
                                      type);
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_input<Real>(parse_json(far), source),
                           ErrorKind::invalid_input, "system.geometry.file");
    const std::string missing = with_type(R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "missing.xyz"}, "charge": 0, "multiplicity": 2},
  "numerics": {"scalar_type": "@TYPE@"}
})",
                                          type);
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_input<Real>(parse_json(missing), source),
                           ErrorKind::io_failure, "system.geometry.file");
}

// The members that name the source of an atom (docs/design/system.md,
// "Changes to io"): Geometry::file, Atom::line, and Atom::element_column.
template <RealScalar Real> void test_atom_source() {
    const std::string_view type = scalar_traits<Real>::name;
    mahoqc::test::TemporaryDirectory directory;
    std::filesystem::create_directory(directory.path() / "molecules");
    const std::string document_text = R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "@FILE@"}, "charge": 0, "multiplicity": 1},
  "numerics": {"scalar_type": "@TYPE@"}
})";
    const InputSource source = source_in(directory.path());
    const auto read_file_geometry = [&](const std::string& file) -> mahoqc::io::Input<Real> {
        std::string text = with_type(document_text, type);
        text.replace(text.find("@FILE@"), 6, file);
        return mahoqc::io::read_input<Real>(parse_json(text), source);
    };

    // Three atoms with the symbol in column 1, after spaces, and after tabs.
    const std::string atoms_text = "He 0 1 2\n   Li 0 1 2\n\t\tBe 0 1 2\n";
    write_text(directory.path() / "molecules" / "three.xyz", "3\na comment\n" + atoms_text);
    const mahoqc::io::Input<Real> three = read_file_geometry("molecules/three.xyz");
    MAHOQC_CHECK(three.system.geometry.file == "molecules/three.xyz");
    const auto& atoms = three.system.geometry.atoms;
    MAHOQC_CHECK(atoms.size() == 3);
    MAHOQC_CHECK(atoms[0].line == 3 && atoms[1].line == 4 && atoms[2].line == 5);
    // The same columns as from the XYZ reader.
    const mahoqc::io::XyzFile parsed = mahoqc::io::parse_xyz("3\na comment\n" + atoms_text);
    for (std::size_t index = 0; index < 3; ++index) {
        MAHOQC_CHECK(atoms[index].element_column == parsed.atoms[index].element_column);
    }
    MAHOQC_CHECK(atoms[0].element_column == 1 && atoms[1].element_column == 4 &&
                 atoms[2].element_column == 3);

    // The same after a comment line that is empty, and with the file named by
    // a relative path with a "." component, kept exactly as given.
    write_text(directory.path() / "molecules" / "empty-comment.xyz", "3\n\n" + atoms_text);
    const mahoqc::io::Input<Real> empty_comment =
        read_file_geometry("./molecules/empty-comment.xyz");
    MAHOQC_CHECK(empty_comment.system.geometry.file == "./molecules/empty-comment.xyz");
    const auto& same_atoms = empty_comment.system.geometry.atoms;
    MAHOQC_CHECK(same_atoms.size() == 3);
    MAHOQC_CHECK(same_atoms[0].line == 3 && same_atoms[1].line == 4 && same_atoms[2].line == 5);
    MAHOQC_CHECK(same_atoms[0].element_column == 1 && same_atoms[1].element_column == 4 &&
                 same_atoms[2].element_column == 3);

    // An inline geometry: no file, and 0 for every line and column.
    const mahoqc::io::Input<Real> inline_input =
        mahoqc::io::read_input<Real>(parse_json(with_type(valid_document, type)), source);
    MAHOQC_CHECK(inline_input.system.geometry.file.empty());
    for (const mahoqc::io::Atom<Real>& atom : inline_input.system.geometry.atoms) {
        MAHOQC_CHECK(atom.line == 0 && atom.element_column == 0);
    }
}

// Reads `text` at the working precision of Real.
template <RealScalar Real> void read(const std::string& text) {
    static_cast<void>(mahoqc::io::read_input<Real>(parse_json(text),
                                                   mahoqc::io::input_source_for_standard_input()));
}

// The valid document with `from` replaced by `to`; `from` must occur.
std::string edited(std::string_view type, std::string_view from, std::string_view to) {
    std::string text = with_type(valid_document, type);
    const std::size_t position = text.find(from);
    if (position == std::string::npos) {
        throw mahoqc::Error(ErrorKind::internal_error, "test: no \"" + std::string(from) + "\"");
    }
    text.replace(position, from.size(), to);
    return text;
}

template <RealScalar Real> void test_invalid_documents() {
    const std::string_view type = scalar_traits<Real>::name;
    const auto invalid = ErrorKind::invalid_input;
    const std::string first_coordinate = "system.geometry.atoms[0].position[0]";

    // Numbers: malformed text in strings, overflow and underflow of the type,
    // and other JSON kinds.
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "\"1.\",")), invalid, first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "\"NaN\",")), invalid, first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "\"inf\",")), invalid, first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "\" 1\",")), invalid, first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "\"+1\",")), invalid, first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "\"0x1p3\",")), invalid,
                           first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "1e400000000,")), invalid,
                           first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "-1e-400000000,")), invalid,
                           first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "true,")), invalid, first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "null,")), invalid, first_coordinate);
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "[0],")), invalid, first_coordinate);
    if constexpr (scalar_traits<Real>::name == "binary32") {
        // Beyond the largest binary32 value, about 3.4e38.
        MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "0.0,", "1e39,")), invalid,
                               first_coordinate);
    }

    // Shapes.
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "[0.0, -0, \"0.1173\"]", "[0.0, -0]")), invalid,
                           "system.geometry.atoms[0].position");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "[0.0, -0, \"0.1173\"]", "[0, 0, 0, 0]")),
                           invalid, "system.geometry.atoms[0].position");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "[0.0, -0, \"0.1173\"]", "{}")), invalid,
                           "system.geometry.atoms[0].position");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "{\"element\": \"O\", ", "{")), invalid,
                           "system.geometry.atoms[0].element");
    {
        std::string empty = with_type(valid_document, type);
        const std::size_t begin = empty.find("[\n        {");
        const std::size_t end = empty.find("]\n    },");
        empty.replace(begin, end + 1 - begin, "[]");
        MAHOQC_CHECK_THROWS_AT(read<Real>(empty), invalid, "system.geometry.atoms");
    }

    // Units and elements.
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"bohr\"", "\"nm\"")), invalid,
                           "system.geometry.unit");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"bohr\"", "\"Bohr\"")), invalid,
                           "system.geometry.unit");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"bohr\"", "null")), invalid,
                           "system.geometry.unit");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"He\"", "\"HE\"")), invalid,
                           "system.geometry.atoms[1].element");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"He\"", "2")), invalid,
                           "system.geometry.atoms[1].element");

    // Unknown and missing keys.
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"charge\"", "\"charges\"")), invalid,
                           "system.charges");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"method\"", "\"metod\"")), invalid, "metod");
    MAHOQC_CHECK_THROWS_AT(
        read<Real>(edited(type, "\"multiplicity\": 2", "\"multiplicity\": 2, \"spin\": 1")),
        invalid, "system.spin");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"charge\": -1,", "")), invalid,
                           "system.charge");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"position\": [1E+1", "\"pos\": [1E+1")),
                           invalid, "system.geometry.atoms[1].pos");
    MAHOQC_CHECK_THROWS_AT(
        read<Real>(edited(type, "\"unit\": \"bohr\",", "\"unit\": \"bohr\", \"file\": \"x.xyz\",")),
        invalid, "system.geometry.unit");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"scalar_type\"",
                                             "\"thresholds\": {\"energy\": 1}, \"scalar_type\"")),
                           invalid, "numerics.thresholds.energy");
    MAHOQC_CHECK_THROWS_AT(
        read<Real>(edited(
            type, ",\n  \"numerics\": {\"scalar_type\": \"" + std::string(type) + "\"}", "")),
        invalid, "numerics");

    // Integers.
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"charge\": -1", "\"charge\": -1.0")), invalid,
                           "system.charge");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"charge\": -1", "\"charge\": 1e0")), invalid,
                           "system.charge");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"charge\": -1", "\"charge\": \"-1\"")),
                           invalid, "system.charge");
    MAHOQC_CHECK_THROWS_AT(
        read<Real>(edited(type, "\"charge\": -1", "\"charge\": 9223372036854775808")), invalid,
        "system.charge");
    // The smallest signed 64-bit integer is accepted.
    read<Real>(edited(type, "\"charge\": -1", "\"charge\": -9223372036854775808"));
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"multiplicity\": 2", "\"multiplicity\": 0")),
                           invalid, "system.multiplicity");

    // Schema record.
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"mahoqc-input\"", "\"mahoqc-output\"")),
                           invalid, "schema.name");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"version\": 2", "\"version\": 1")), invalid,
                           "schema.version");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"version\": 2", "\"version\": 2.0")), invalid,
                           "schema.version");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"version\": 2", "\"version\": 2, \"x\": 0")),
                           invalid, "schema.x");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"version\": 2}", "\"version\": 2}, \"x\": 0")),
                           invalid, "x");
    {
        // The schema record must come first.
        std::string moved = with_type(valid_document, type);
        const std::string schema = "\n  \"schema\": {\"name\": \"mahoqc-input\", \"version\": 2},";
        moved.erase(moved.find(schema), schema.size());
        moved.replace(moved.rfind('}'), 1,
                      ", \"schema\": {\"name\": \"mahoqc-input\", \"version\": 2}}");
        MAHOQC_CHECK_THROWS_AT(read<Real>(moved), invalid, "schema");
    }
    MAHOQC_CHECK_THROWS_AT(read<Real>("[]"), invalid, "(document)");

    // Numerics.
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"" + std::string(type) + "\"", "\"double\"")),
                           invalid, "numerics.scalar_type");
    MAHOQC_CHECK_THROWS_AT(
        read<Real>(edited(type, "\"scalar_type\"", "\"threads\": 0, \"scalar_type\"")), invalid,
        "numerics.threads");
    if constexpr (scalar_traits<Real>::name == "mpfr") {
        MAHOQC_CHECK_THROWS_AT(
            read<Real>(edited(type, "\"scalar_type\"", "\"precision_bits\": 255, \"scalar_type\"")),
            invalid, "numerics.precision_bits");
        // A valid precision other than that of the process cannot be read in
        // this process: the executable establishes the context first.
        MAHOQC_CHECK_THROWS(
            read<Real>(edited(type, "\"scalar_type\"", "\"precision_bits\": 512, \"scalar_type\"")),
            ErrorKind::internal_error);
        read<Real>(edited(type, "\"scalar_type\"", "\"precision_bits\": 256, \"scalar_type\""));
        // Check the upper bound before narrowing the parsed integer.
        MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"scalar_type\"",
                                                 "\"precision_bits\": 9223372036854775807, "
                                                 "\"scalar_type\"")),
                               invalid, "numerics.precision_bits");
    } else {
        MAHOQC_CHECK_THROWS_AT(
            read<Real>(edited(type, "\"scalar_type\"", "\"precision_bits\": 256, \"scalar_type\"")),
            invalid, "numerics.precision_bits");
    }
    // A document for another type is not read at this type.
    const std::string_view other = (type == "binary32") ? "binary64" : "binary32";
    MAHOQC_CHECK_THROWS(read<Real>(with_type(valid_document, other)), ErrorKind::internal_error);

    // Output options.
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "\"numerics\"",
                                             "\"output\": {\"inline_limit\": -1}, \"numerics\"")),
                           invalid, "output.inline_limit");
    MAHOQC_CHECK_THROWS_AT(
        read<Real>(edited(type, "\"numerics\"", "\"output\": {\"prefix\": \"a/b\"}, \"numerics\"")),
        invalid, "output.prefix");
    MAHOQC_CHECK_THROWS_AT(
        read<Real>(edited(type, "\"numerics\"", "\"output\": {\"prefix\": \"\"}, \"numerics\"")),
        invalid, "output.prefix");
    MAHOQC_CHECK_THROWS_AT(
        read<Real>(edited(type, "\"numerics\"", "\"output\": {\"directory\": 1}, \"numerics\"")),
        invalid, "output.directory");
    MAHOQC_CHECK_THROWS_AT(
        read<Real>(edited(type, "\"numerics\"", "\"output\": {\"format\": \"x\"}, \"numerics\"")),
        invalid, "output.format");
    MAHOQC_CHECK_THROWS_AT(read<Real>(edited(type, "{\"name\": \"hf\"}", "\"hf\"")), invalid,
                           "method");
}

void test_run_settings() {
    const InputSource source = mahoqc::io::input_source_for_standard_input();
    const mahoqc::io::RunSettings settings =
        mahoqc::io::read_run_settings(parse_json(with_type(valid_document, "binary64")), source);
    MAHOQC_CHECK(settings.numerics.scalar_type == "binary64");
    MAHOQC_CHECK(settings.numerics.numerical_context().mpfr_precision_bits == 256);
    MAHOQC_CHECK(settings.output.directory == std::filesystem::path("./."));

    // A type that exists but was not built is unsupported; an unknown name is
    // invalid.
#if !defined(MAHOQC_ENABLE_BINARY128)
    MAHOQC_CHECK_THROWS_AT(
        mahoqc::io::read_run_settings(parse_json(with_type(valid_document, "binary128")), source),
        ErrorKind::unsupported, "numerics.scalar_type");
#endif
#if !defined(MAHOQC_ENABLE_MPFR)
    MAHOQC_CHECK_THROWS_AT(
        mahoqc::io::read_run_settings(parse_json(with_type(valid_document, "mpfr")), source),
        ErrorKind::unsupported, "numerics.scalar_type");
#else
    // Parse only: do not establish a high-precision numerical context.
    const auto precision = [&](std::string_view bits) {
        const auto text = edited("mpfr", "\"scalar_type\"",
                                 "\"precision_bits\": " + std::string(bits) + ", \"scalar_type\"");
        return mahoqc::io::read_run_settings(parse_json(text), source).numerics.precision_bits;
    };
    MAHOQC_CHECK(precision("65536") == 65536);
    MAHOQC_CHECK_THROWS_AT(precision("65537"), ErrorKind::invalid_input, "numerics.precision_bits");
#endif
    MAHOQC_CHECK_THROWS_AT(
        mahoqc::io::read_run_settings(parse_json(with_type(valid_document, "long double")), source),
        ErrorKind::invalid_input, "numerics.scalar_type");
    MAHOQC_CHECK(mahoqc::io::is_scalar_type_name("mpfr"));
    MAHOQC_CHECK(!mahoqc::io::is_scalar_type_name("dd"));

    // The optional M5 sections (docs/design/gradients.md, "The executables"):
    // accepted only by the executable that owns them, as objects, and echoed
    // as given after `symmetry`; otherwise unknown keys.
    std::string with_section = with_type(valid_document, "binary64");
    with_section.replace(with_section.find("\"numerics\""), 10, "\"optimization\": {\"x\": 1}, \"numerics\"");
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_run_settings(parse_json(with_section), source),
                           ErrorKind::invalid_input, "optimization");
    MAHOQC_CHECK(mahoqc::io::read_run_settings(parse_json(with_section), source, {}, {"optimization"})
                     .numerics.scalar_type == "binary64");
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_run_settings(parse_json(with_section), source, {}, {"frequencies"}),
                           ErrorKind::invalid_input, "optimization");
    const auto echoed = mahoqc::io::read_input<mahoqc::Binary64>(parse_json(with_section), source, {}, {"optimization"});
    MAHOQC_CHECK(echoed.echo.find("optimization") != nullptr &&
                 *echoed.echo.find("optimization") == parse_json(R"({"x": 1})"));
    std::string scalar_section = with_type(valid_document, "binary64");
    scalar_section.replace(scalar_section.find("\"numerics\""), 10, "\"optimization\": 1, \"numerics\"");
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_run_settings(parse_json(scalar_section), source, {}, {"optimization"}),
                           ErrorKind::invalid_input, "optimization");
    MAHOQC_CHECK_THROWS(mahoqc::io::read_run_settings(parse_json(with_section), source, {}, {"method"}),
                        ErrorKind::internal_error);

    // `mp2_gradient` (docs/design/mp2-gradients.md) beside `mp2`: an owner of `mp2` alone refuses it.
    std::string with_gradient = with_type(valid_document, "binary64");
    with_gradient.replace(with_gradient.find("\"numerics\""), 10,
                          "\"mp2\": {}, \"mp2_gradient\": {\"x\": 1}, \"numerics\"");
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_run_settings(parse_json(with_gradient), source, {}, {"mp2"}),
                           ErrorKind::invalid_input, "mp2_gradient");
    MAHOQC_CHECK(*mahoqc::io::read_input<mahoqc::Binary64>(parse_json(with_gradient), source, {},
                                                           {"mp2", "mp2_gradient"})
                      .echo.find("mp2_gradient") == parse_json(R"({"x": 1})"));

    // `cc_gradient` (docs/design/cc-gradients.md) beside `cc`, likewise.
    std::string with_cc_gradient = with_type(valid_document, "binary64");
    with_cc_gradient.replace(with_cc_gradient.find("\"numerics\""), 10,
                             "\"cc\": {}, \"cc_gradient\": {\"x\": 1}, \"numerics\"");
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_run_settings(parse_json(with_cc_gradient), source, {}, {"cc"}),
                           ErrorKind::invalid_input, "cc_gradient");
    MAHOQC_CHECK(*mahoqc::io::read_input<mahoqc::Binary64>(parse_json(with_cc_gradient), source, {},
                                                           {"cc", "cc_gradient"})
                      .echo.find("cc_gradient") == parse_json(R"({"x": 1})"));

    // `gausslet` (docs/design/gausslet-executable.md) by the same rule.
    std::string with_gausslet = with_type(valid_document, "binary64");
    with_gausslet.replace(with_gausslet.find("\"numerics\""), 10,
                          "\"gausslet\": {\"x\": 1}, \"numerics\"");
    for (const std::string_view owner : {"cc", "mp2", "optimization"})
        MAHOQC_CHECK_THROWS_AT(
            mahoqc::io::read_run_settings(parse_json(with_gausslet), source, {}, {owner}),
            ErrorKind::invalid_input, "gausslet");
    MAHOQC_CHECK(*mahoqc::io::read_input<mahoqc::Binary64>(parse_json(with_gausslet), source, {},
                                                           {"gausslet"})
                      .echo.find("gausslet") == parse_json(R"({"x": 1})"));

    // `cc` (docs/design/cc.md, "Executable contract") by the same rule. Its owner, as that
    // of `ci`, refuses the complex types by name as unsupported; elsewhere they are unknown.
    std::string with_cc = with_type(valid_document, "binary64");
    with_cc.replace(with_cc.find("\"numerics\""), 10, "\"cc\": {\"x\": 1}, \"numerics\"");
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_run_settings(parse_json(with_cc), source, {}, {"ci"}),
                           ErrorKind::invalid_input, "cc");
    MAHOQC_CHECK(mahoqc::io::read_run_settings(parse_json(with_cc), source, {}, {"cc"})
                     .numerics.scalar_type == "binary64");
    for (const std::string_view type : {"complex", "complex64", "complex128", "complex_binary32",
                                        "complex_binary64", "complex_binary128", "complex_mpfr"}) {
        const auto document = parse_json(with_type(valid_document, type));
        for (const auto& [section, message] :
             {std::pair<std::string_view, std::string_view>{"ci", "CI requires real orbitals"},
              {"cc", "Coupled cluster requires real orbitals"}}) {
            try {
                mahoqc::io::read_run_settings(document, source, {}, {section});
                MAHOQC_CHECK(false);
            } catch (const mahoqc::Error& error) {
                MAHOQC_CHECK(error.kind() == ErrorKind::unsupported &&
                             error.location() == "numerics.scalar_type" && error.what() == message);
            }
        }
        MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_run_settings(document, source, {}, {"mp2"}),
                               ErrorKind::invalid_input, "numerics.scalar_type");
    }
}

// The run settings of the valid binary64 document with `output` set to the
// JSON text `output`, read from a file named `file_name` in /data/run.
mahoqc::io::RunSettings settings_with_output(std::string_view output,
                                             std::string_view file_name = "case.json") {
    std::string text = with_type(valid_document, "binary64");
    text.replace(text.find("\"numerics\""), 10,
                 "\"output\": " + std::string(output) + ", \"numerics\"");
    return mahoqc::io::read_run_settings(
        parse_json(text),
        mahoqc::io::input_source_for_file(std::filesystem::path("/data/run") / file_name));
}

void test_output_options() {
    const auto invalid = ErrorKind::invalid_input;
    // The prefix is a plain file name: nonempty, ASCII letters, digits, '_',
    // '-', and '.', not beginning with '.'.
    MAHOQC_CHECK(settings_with_output(R"({"prefix": "Water-1.run_2"})").output.prefix ==
                 "Water-1.run_2");
    for (const std::string_view prefix :
         {R"("")", R"("a/b")", R"("a\\b")", R"("a b")", R"(".hidden")", R"(".")", R"("..")",
          R"("a\nb")", R"("caf\u00e9")", R"("a:b")", R"("a*")"}) {
        MAHOQC_CHECK_THROWS_AT(settings_with_output("{\"prefix\": " + std::string(prefix) + "}"),
                               invalid, "output.prefix");
    }
    MAHOQC_CHECK(mahoqc::io::is_plain_file_name("a.b-c_D9"));
    MAHOQC_CHECK(!mahoqc::io::is_plain_file_name(std::string_view("a\0b", 3)));

    // The default prefix, taken from the input file name, obeys the same rule;
    // otherwise the error asks for output.prefix.
    MAHOQC_CHECK(settings_with_output("{}", "water.input.json").output.prefix == "water.input");
    for (const std::string_view file_name :
         {std::string_view("\xFF\xFE.json"), std::string_view("my input.json"),
          std::string_view("a\\b.json"), std::string_view(".json.json")}) {
        MAHOQC_CHECK_THROWS_AT(settings_with_output("{}", file_name), invalid, "output.prefix");
        try {
            static_cast<void>(settings_with_output("{}", file_name));
        } catch (const mahoqc::Error& error) {
            const std::string message = error.what();
            MAHOQC_CHECK(message.find("set output.prefix") != std::string::npos);
            MAHOQC_CHECK(mahoqc::io::is_valid_utf8(message));
        }
        // A given prefix replaces the default, so the file name does not
        // matter then.
        MAHOQC_CHECK(settings_with_output(R"({"prefix": "p"})", file_name).output.prefix == "p");
    }

    // The directory is a nonempty relative path without a ".." component,
    // resolved against the input directory and echoed as given.
    MAHOQC_CHECK(settings_with_output(R"({"directory": "results/a.b/..c"})").output.directory ==
                 std::filesystem::path("/data/run/results/a.b/..c"));
    for (const std::string_view directory :
         {R"("")", R"("/etc")", R"("/")", R"("..")", R"("../x")", R"("a/../b")", R"("a/..")",
          R"("../../..")", R"("a\u0000b")"}) {
        MAHOQC_CHECK_THROWS_AT(
            settings_with_output("{\"directory\": " + std::string(directory) + "}"), invalid,
            "output.directory");
    }
}

// The XYZ file is not opened by read_run_settings and is read exactly once by
// read_input, so the geometry of a run comes from one reading of the file.
void test_xyz_read_once() {
    mahoqc::test::TemporaryDirectory directory;
    const JsonValue document = parse_json(R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "g.xyz"}, "charge": 0, "multiplicity": 2},
  "numerics": {"scalar_type": "binary64"}
})");
    const InputSource source = source_in(directory.path());
    // The file does not exist yet: read_run_settings does not look for it.
    const std::size_t before_settings = mahoqc::io::detail::read_file_count();
    const mahoqc::io::RunSettings settings = mahoqc::io::read_run_settings(document, source);
    MAHOQC_CHECK(mahoqc::io::detail::read_file_count() == before_settings);
    MAHOQC_CHECK(settings.numerics.scalar_type == "binary64");

    write_text(directory.path() / "g.xyz", "1\nc\nH 0 0 0\n");
    const std::size_t before_input = mahoqc::io::detail::read_file_count();
    const mahoqc::io::Input<mahoqc::Binary64> input =
        mahoqc::io::read_input<mahoqc::Binary64>(document, source);
    MAHOQC_CHECK(mahoqc::io::detail::read_file_count() == before_input + 1);
    MAHOQC_CHECK(input.system.geometry.atoms.size() == 1);

    // read_run_settings checks only the presence and kind of `system`.
    const JsonValue without_charge = parse_json(R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "missing.xyz"}},
  "numerics": {"scalar_type": "binary64"}
})");
    static_cast<void>(mahoqc::io::read_run_settings(without_charge, source));
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_run_settings(parse_json(R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "numerics": {"scalar_type": "binary64"}
})"),
                                                         source),
                           ErrorKind::invalid_input, "system");
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_run_settings(parse_json(R"({
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": [],
  "numerics": {"scalar_type": "binary64"}
})"),
                                                         source),
                           ErrorKind::invalid_input, "system");
}

void test_load() {
    mahoqc::test::TemporaryDirectory directory;
    const std::filesystem::path path = directory.path() / "water.input.json";
    write_text(path, with_type(valid_document, "binary64"));
    const mahoqc::io::InputDocument document = mahoqc::io::load_input_document(path.string());
    MAHOQC_CHECK(document.source.directory == directory.path());
    MAHOQC_CHECK(document.source.file_stem == "water.input");
    MAHOQC_CHECK(document.json.find("schema") != nullptr);
    MAHOQC_CHECK(mahoqc::io::input_source_for_file("case.json").directory ==
                 std::filesystem::path("."));
    MAHOQC_CHECK_THROWS(mahoqc::io::load_input_document((directory.path() / "none.json").string()),
                        ErrorKind::io_failure);
    MAHOQC_CHECK_THROWS(mahoqc::io::load_input_document(directory.path().string()),
                        ErrorKind::io_failure);
    write_text(directory.path() / "bad.json", "{\"schema\": \xFF}");
    MAHOQC_CHECK_THROWS_AT(
        mahoqc::io::load_input_document((directory.path() / "bad.json").string()),
        ErrorKind::invalid_input, "line 1, column 12");
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_inline_geometry<Real>();
            test_angstrom<Real>();
            test_xyz_geometry<Real>();
            test_atom_source<Real>();
            test_invalid_documents<Real>();
        });
        test_run_settings();
        test_output_options();
        test_xyz_read_once();
        test_load();
    });
}
