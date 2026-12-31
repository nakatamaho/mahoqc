#ifndef MAHOQC_IO_INPUT_HPP
#define MAHOQC_IO_INPUT_HPP

// The input document. See docs/design/input-output-schema.md, "Input
// document", and docs/design/runtime-model.md, "Executables".
//
// An input is read in two steps, because the scalar type is chosen at run time
// from the document itself:
//
//   1. read_run_settings reads the parts that do not depend on the scalar
//      type: the schema record, `numerics`, and `output`. It reads no file.
//      The executable then establishes the numerical context and selects the
//      instantiation.
//   2. read_input<Real> reads the whole document at the working precision,
//      including a referenced XYZ file, which is therefore read exactly once
//      per run, and produces the echo of the input for the output document.

#include "mahoqc/core/constants.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/io/xyz.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::io {

inline constexpr std::string_view input_schema_name = "mahoqc-input";
inline constexpr std::int64_t input_schema_version = 2;

// The default of `output.inline_limit`.
inline constexpr Index default_inline_limit = 1024;

// Where an input document came from. Relative paths in the document are
// relative to `directory`.
struct InputSource {
    // The directory of the input file, or the current directory "." when the
    // input arrives on standard input.
    std::filesystem::path directory;
    // The name of the input file without its extension; empty for standard
    // input.
    std::string file_stem;
};

// An input document as read from its source.
struct InputDocument {
    JsonValue json;
    InputSource source;
};

// Reads the input document named by the command-line argument of an
// executable: a path, or "-" for standard input. Throws an Error of kind
// io_failure when the file cannot be read and the errors of parse_json.
InputDocument load_input_document(std::string_view argument);

// The source of an input document read from a file at `path`.
InputSource input_source_for_file(const std::filesystem::path& path);

// The source of an input document read from standard input.
InputSource input_source_for_standard_input();

// The scalar type names of docs/design/scalar-types.md that MahoQC supports.
bool is_scalar_type_name(std::string_view name) noexcept;

// Whether the scalar type was built into this program.
bool is_scalar_type_enabled(std::string_view name) noexcept;

// Input limit, not a limit of the MPFR library.
inline constexpr long maximum_input_precision_bits = 65536;

struct Numerics {
    std::string scalar_type;
    // The precision of the mpfr type; given only for mpfr. For the other
    // types it is the default, which then has no effect.
    long precision_bits = default_mpfr_precision_bits;
    // The number of threads of the linear-algebra back ends.
    Index threads = 1;

    // Envelope-validated names; values are read at the executable's stage.
    JsonValue thresholds = JsonValue::object();

    // The numerical context the executable establishes before it computes.
    NumericalContext numerical_context() const {
        return NumericalContext{.mpfr_precision_bits = precision_bits};
    }
};

// The `output` section, with its defaults filled in.
struct OutputOptions {
    // The directory as given, or "." for the input directory: a nonempty
    // relative path without a ".." component.
    std::string directory_text = ".";
    // The directory where side-car files are written: `directory_text`
    // resolved against the input directory.
    std::filesystem::path directory;
    // The prefix of side-car file names, a plain file name
    // (is_plain_file_name). Empty when the input arrived on standard input and
    // no prefix was given; writing a side-car file is then an error.
    std::string prefix;
    Index inline_limit = default_inline_limit;
};

// Executables that can return all results inline must still check the
// destination at output time. Throws io_failure at output.directory.
void check_output_directory(const OutputOptions& output);

// The parts of an input document that do not depend on the scalar type.
struct RunSettings {
    Numerics numerics;
    OutputOptions output;
};

// Reads and validates the schema record, `numerics`, and `output`. Of the
// other sections, only the presence of `system` and the kind (object) of
// `system`, `method`, and `basis` are checked; nothing inside them is read, and
// no file is opened. read_input checks them completely.
//
// Throws an Error of kind invalid_input, with the location of the offending
// item, when the document violates the schema, and of kind unsupported when it
// requests a scalar type that was not built. When `output.prefix` is not given
// and the name of the input file without its extension is not a plain file
// name or not valid UTF-8, the error is at "output.prefix" and asks for the
// prefix to be set.
//
// `sections` names the optional top-level sections that the calling
// executable owns and accepts (`optimization`, `frequencies`, `mp2`, `mp2_gradient`, `ci`, `cc`,
// `cc_gradient`, `gausslet`; any other name is internal_error); without them these keys are unknown. An accepted
// section must be an object and is echoed as given after `symmetry`.
RunSettings read_run_settings(const JsonValue& document, const InputSource& source,
                              std::initializer_list<std::string_view> threshold_names = {},
                              std::initializer_list<std::string_view> sections = {});

// Read a threshold in the active context, leaving defaults to the caller.
template <RealScalar Real>
Real read_threshold(const Numerics& numerics, std::string_view name, const Real& fallback) {
    const JsonValue* value = numerics.thresholds.find(name);
    if (value == nullptr) { return fallback; }
    const auto location = member_location("numerics.thresholds", name);
    const Real result = read_real<Real>(*value, location);
    if (!math::is_finite(result) || result <= Real(0)) {
        throw_invalid_input(location, "Threshold must be positive and finite");
    }
    return result;
}

enum class LengthUnit { angstrom, bohr };

std::string_view to_string(LengthUnit unit) noexcept;

template <RealScalar Real> struct Atom {
    // The element symbol as written.
    std::string element;
    // The position in bohr.
    std::array<Real, 3> position;
    // For a geometry read from an XYZ file, the line of the atom in the file
    // and the column of its element symbol, both from 1; 0 for an inline
    // geometry.
    std::size_t line = 0;
    std::size_t element_column = 0;
};

template <RealScalar Real> struct Geometry {
    // The unit the input gave the positions in.
    LengthUnit unit = LengthUnit::angstrom;
    // In the order given.
    std::vector<Atom<Real>> atoms;
    // The `file` member of the geometry exactly as given in the document, or
    // empty for an inline geometry.
    std::string file;
};

template <RealScalar Real> struct SystemInput {
    Geometry<Real> geometry;
    std::int64_t charge = 0;
    std::int64_t multiplicity = 1;
};

template <RealScalar Real> struct Input {
    RunSettings settings;
    SystemInput<Real> system;
    // The `method` and `basis` sections as given, or null. They are read by
    // the modules that define them.
    JsonValue method;
    JsonValue basis;
    // The complete input after defaults are filled in and referenced files
    // are read, for the `input` record of the output document. Numbers keep
    // the decimal text and the unit of the input.
    JsonValue echo;
};

namespace detail {

// A geometry before conversion: the unit and, per atom, the element symbol and
// the decimal text of each coordinate with its location in the input document.
// For a geometry read from an XYZ file, the location is that of the file name,
// and `contexts` names the file, line, and column for the message.
struct GeometryText {
    struct AtomText {
        std::string element;
        std::array<std::string, 3> coordinates;
        std::array<std::string, 3> locations;
        std::array<std::string, 3> contexts;
        // The line and the element column in the XYZ file; 0 for an inline
        // geometry.
        std::size_t line = 0;
        std::size_t element_column = 0;
    };
    LengthUnit unit = LengthUnit::angstrom;
    std::vector<AtomText> atoms;
    // The `file` member as given; empty for an inline geometry.
    std::string file;
};

// The parts of an input document that read_input needs, with everything but
// the conversion of coordinates done.
struct InputText {
    RunSettings settings;
    GeometryText geometry;
    std::int64_t charge = 0;
    std::int64_t multiplicity = 1;
    JsonValue method;
    JsonValue basis;
    JsonValue echo;
};

// Defined in src/input.cpp. Validates the whole document and reads referenced
// files.
InputText read_input_text(const JsonValue& document, const InputSource& source,
                          std::initializer_list<std::string_view> threshold_names,
                          std::initializer_list<std::string_view> sections = {});

// Throws an Error of kind internal_error unless the instantiation and the
// numerical context agree with the settings.
void check_instantiation(const RunSettings& settings, std::string_view scalar_type_name,
                         long precision_bits);

} // namespace detail

// Reads the complete input document at the working precision. Positions are
// converted to bohr when the input is read
// (docs/design/units-and-constants.md, "Input and output"): a coordinate in
// angstrom is converted once from its decimal text and divided by the factor
// bohr_to_angstrom of the CODATA2022 set; a coordinate in bohr is only
// converted from its text.
//
// The scalar type of Real must be the one the document requests, and for mpfr
// the numerical context must have been established with the requested
// precision; otherwise an Error of kind internal_error is thrown. Errors in
// the document are thrown as by read_run_settings; a referenced file that
// cannot be read throws an Error of kind io_failure.
template <RealScalar Real>
Input<Real> read_input(const JsonValue& document, const InputSource& source,
                       std::initializer_list<std::string_view> threshold_names = {},
                       std::initializer_list<std::string_view> sections = {}) {
    detail::InputText text = detail::read_input_text(document, source, threshold_names, sections);
    detail::check_instantiation(text.settings, scalar_traits<Real>::name,
                                scalar_traits<Real>::precision());

    Input<Real> input;
    input.system.geometry.unit = text.geometry.unit;
    input.system.geometry.file = text.geometry.file;
    const bool in_angstrom = text.geometry.unit == LengthUnit::angstrom;
    const Real bohr_to_angstrom = constants::UnitConversion<Real>::bohr_to_angstrom();
    for (const detail::GeometryText::AtomText& atom_text : text.geometry.atoms) {
        Atom<Real> atom;
        atom.element = atom_text.element;
        atom.line = atom_text.line;
        atom.element_column = atom_text.element_column;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const std::string& location = atom_text.locations[axis];
            Real value;
            try {
                value = parse_decimal<Real>(atom_text.coordinates[axis]);
            } catch (const Error& error) {
                throw Error(error.kind(), atom_text.contexts[axis] + error.what(), location);
            }
            if (in_angstrom) {
                const Real converted = value / bohr_to_angstrom;
                // The conversion can leave the range of Real near its ends.
                if (!math::is_finite(converted) || (converted == Real(0) && value != Real(0))) {
                    throw_invalid_input(location, atom_text.contexts[axis] + "The coordinate " +
                                                      atom_text.coordinates[axis] +
                                                      " angstrom is outside the range of " +
                                                      std::string(scalar_traits<Real>::name) +
                                                      " in bohr");
                }
                value = converted;
            }
            atom.position[axis] = value;
        }
        input.system.geometry.atoms.push_back(std::move(atom));
    }
    input.settings = std::move(text.settings);
    input.system.charge = text.charge;
    input.system.multiplicity = text.multiplicity;
    input.method = std::move(text.method);
    input.basis = std::move(text.basis);
    input.echo = std::move(text.echo);
    return input;
}

extern template Input<Binary32> read_input<Binary32>(
    const JsonValue&, const InputSource&, std::initializer_list<std::string_view>,
    std::initializer_list<std::string_view>);
extern template Input<Binary64> read_input<Binary64>(
    const JsonValue&, const InputSource&, std::initializer_list<std::string_view>,
    std::initializer_list<std::string_view>);
#if defined(MAHOQC_ENABLE_BINARY128)
extern template Input<Binary128> read_input<Binary128>(
    const JsonValue&, const InputSource&, std::initializer_list<std::string_view>,
    std::initializer_list<std::string_view>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
extern template Input<MultiPrecision> read_input<MultiPrecision>(
    const JsonValue&, const InputSource&, std::initializer_list<std::string_view>,
    std::initializer_list<std::string_view>);
#endif

} // namespace mahoqc::io

#endif
