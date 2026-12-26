#ifndef MAHOQC_IO_SIDECAR_HPP
#define MAHOQC_IO_SIDECAR_HPP

// Array quantities, inline and in side-car files. See
// docs/design/input-output-schema.md, "Quantities", and
// docs/design/side-car-format.md.
//
// An array is given as its elements in storage order, first index varying
// fastest, and its shape. The writer puts it inline when it has at most
// `inline_limit` elements and in a side-car file otherwise; the reader accepts
// both forms. Which quantities may leave the document at all is decided by the
// module that writes them (side-car-format.md, "Which arrays use a side-car
// file"); a quantity that is always inline is written with inline_array.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/values.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstring>
#include <filesystem>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mahoqc::io {

// A read-only span; the alias lets the explicit instantiations below name a
// scalar type only as a template argument.
template <typename Element> using ConstSpan = std::span<const Element>;

// The elements of an array quantity with its unit and shape.
template <SupportedScalar Scalar> struct ArrayData {
    std::string unit;
    std::vector<Index> shape;
    std::vector<Scalar> values;
};

// Whether elements of the real type are stored in a binary file (binary32,
// binary64, binary128) rather than a text file (mpfr).
template <RealScalar Real> constexpr bool stored_in_binary_file() {
    return scalar_traits<Real>::name != "mpfr";
}

// The size of the IEEE 754 interchange encoding of a binary real type.
template <RealScalar Real> constexpr std::size_t binary_element_size() {
    if constexpr (scalar_traits<Real>::name == "binary32") {
        return 4;
    } else if constexpr (scalar_traits<Real>::name == "binary64") {
        return 8;
    } else {
        static_assert(scalar_traits<Real>::name == "binary128");
        return 16;
    }
}

namespace detail {

// The number of elements of an array of the given shape. Throws an Error of
// kind internal_error when a dimension is negative or the product exceeds the
// range of Index; the shape comes from the calling module.
Index element_count_of_shape(std::span<const Index> shape);

// The shape at `location`: a nonempty array of non-negative integers whose
// product is within the range of Index. Throws an Error of kind invalid_input.
std::vector<Index> read_shape(const JsonValue& value, const std::string& location);

JsonValue shape_value(std::span<const Index> shape);

// Elements are encoded and written in blocks of this many bytes, so that a file is
// never held in memory as a whole.
inline constexpr std::size_t write_block_size = std::size_t{1} << 20;

// The bytes of a buffer for `count` elements of at most `element` bytes each, with
// the terminator of a string.
Index buffer_bytes(Index count, Index element);

// Whether `text` is 64 lower-case hexadecimal digits.
bool is_sha256_hex(std::string_view text) noexcept;

// The path of a new side-car file `<prefix>.<quantity>.<extension>` in the
// output directory. Throws an Error of kind invalid_input at "output.prefix"
// when no prefix is known (input from standard input without
// `output.prefix`), and of kind internal_error when `quantity` does not follow
// the key grammar (is_valid_key) or the prefix is not a plain file name
// (is_plain_file_name); both are fixed by side-car-format.md, "Names and
// location", and read_run_settings has checked a prefix from the input.
std::filesystem::path side_car_path(const OutputOptions& output, std::string_view quantity,
                                    std::string_view extension);

// Writes a file through a temporary name and computes the SHA-256 of its bytes.
//
// A side-car file is written at most once per process run under a given path,
// that is, per quantity name, output directory, and prefix
// (side-car-format.md, "Names and location"): a second file would replace the
// first and make its description wrong. The constructor claims the path for
// the process and throws an Error of kind internal_error, a defect of the
// calling module, when the path was claimed before. A writer destroyed before
// commit() releases its claim, so that a failed write does not count.
class SideCarWriter {
  public:
    explicit SideCarWriter(const std::filesystem::path& path);
    ~SideCarWriter();
    SideCarWriter(SideCarWriter&& other) noexcept;
    SideCarWriter(const SideCarWriter&) = delete;
    SideCarWriter& operator=(const SideCarWriter&) = delete;

    void write(std::string_view bytes);
    // Publish and return SHA-256 in hex. Exclusive creation refuses any
    // existing directory entry with invalid_input at file.
    std::string commit();
    std::string commit_exclusive();
    // The two steps of commit(): close the complete temporary file and return its
    // SHA-256; later give it its final name. Without publish() the file is removed.
    std::string stage();
    void publish();

  private:
    struct State;
    std::unique_ptr<State> state_;
};

// The bytes of the side-car file named by the member `file` of a description at
// `location`, in `directory`. The name must be a plain file name
// (is_plain_file_name). When
// `expected_size` is not negative the size of the file must equal it. The
// SHA-256 of the bytes must equal `expected_sha256`, which the caller has
// checked with is_sha256_hex. All this is checked before
// the bytes are returned. A missing or unreadable file throws an Error of kind
// io_failure; a wrong name, size, or checksum one of kind invalid_input.
std::string read_side_car_file(const std::filesystem::path& directory, const std::string& name,
                               Index expected_size, const std::string& expected_sha256,
                               const std::string& location);

// Appends the little-endian IEEE 754 interchange encoding of `value`.
template <RealScalar Real> void append_binary(std::string& bytes, const Real& value) {
    static_assert(std::endian::native == std::endian::little ||
                      std::endian::native == std::endian::big,
                  "side-car files need a little- or big-endian machine");
    constexpr std::size_t size = binary_element_size<Real>();
    static_assert(sizeof(Real) == size, "the type does not have its interchange size");
    if (!math::is_finite(value)) {
        throw Error(ErrorKind::numerical_failure,
                    "A value that is not finite cannot be written to a side-car file");
    }
    std::array<char, size> encoding{};
    std::memcpy(encoding.data(), &value, size);
    if constexpr (std::endian::native == std::endian::big) {
        std::reverse(encoding.begin(), encoding.end());
    }
    bytes.append(encoding.data(), size);
}

// The value whose little-endian encoding begins at `bytes`. Throws an Error of
// kind invalid_input when it is not finite.
template <RealScalar Real> Real decode_binary(const char* bytes, const std::string& location) {
    constexpr std::size_t size = binary_element_size<Real>();
    std::array<char, size> encoding{};
    std::memcpy(encoding.data(), bytes, size);
    if constexpr (std::endian::native == std::endian::big) {
        std::reverse(encoding.begin(), encoding.end());
    }
    Real value;
    std::memcpy(&value, encoding.data(), size);
    if (!math::is_finite(value)) {
        throw_invalid_input(location, "The side-car file holds a value that is not finite");
    }
    return value;
}

template <SupportedScalar Scalar> void append_element(std::string& bytes, const Scalar& value) {
    using Real = typename scalar_traits<Scalar>::real_type;
    if constexpr (stored_in_binary_file<Real>()) {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            append_binary<Real>(bytes, Real(value.real()));
            append_binary<Real>(bytes, Real(value.imag()));
        } else {
            append_binary<Real>(bytes, value);
        }
    } else {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            bytes += format_decimal(Real(value.real()));
            bytes += ' ';
            bytes += format_decimal(Real(value.imag()));
        } else {
            bytes += format_decimal(value);
        }
        bytes += '\n';
    }
}

// The elements of a side-car file of `count` elements.
template <SupportedScalar Scalar>
std::vector<Scalar> decode_elements(std::string_view bytes, Index count,
                                    const std::string& location) {
    using Real = typename scalar_traits<Scalar>::real_type;
    constexpr bool is_complex = scalar_traits<Scalar>::is_complex;
    std::vector<Scalar> values;
    if constexpr (stored_in_binary_file<Real>()) {
        // read_side_car_file has checked that the size of the file is the
        // element count times the element size.
        values.reserve(static_cast<std::size_t>(count));
        constexpr std::size_t size = binary_element_size<Real>();
        const char* cursor = bytes.data();
        for (Index index = 0; index < count; ++index) {
            if constexpr (is_complex) {
                const Real real_part = decode_binary<Real>(cursor, location);
                const Real imaginary_part = decode_binary<Real>(cursor + size, location);
                values.push_back(Scalar(real_part, imaginary_part));
                cursor += 2 * size;
            } else {
                values.push_back(decode_binary<Real>(cursor, location));
                cursor += size;
            }
        }
    } else {
        // One line per element, each ended by a line feed; a complex element
        // is two numbers separated by one space. The shape of the description
        // is not trusted before the data is read: the number of lines must
        // equal the element count before any storage is reserved.
        const auto lines = static_cast<Index>(std::count(bytes.begin(), bytes.end(), '\n'));
        if (lines != count) {
            throw_invalid_input(location, "The side-car file holds " + std::to_string(lines) +
                                              " lines, but its shape has " + std::to_string(count) +
                                              " elements");
        }
        values.reserve(static_cast<std::size_t>(count));
        std::size_t position = 0;
        for (Index index = 0; index < count; ++index) {
            const std::size_t end = bytes.find('\n', position);
            if (end == std::string_view::npos) {
                throw_invalid_input(location, "The side-car file ends after " +
                                                  std::to_string(index) + " of " +
                                                  std::to_string(count) + " elements");
            }
            const std::string_view line = bytes.substr(position, end - position);
            const std::string element_text = "element " + std::to_string(index) + ": ";
            try {
                if constexpr (is_complex) {
                    const std::size_t space = line.find(' ');
                    if (space == std::string_view::npos) {
                        throw_invalid_input(location, "a complex element is two numbers");
                    }
                    const Real real_part = parse_decimal<Real>(line.substr(0, space));
                    const Real imaginary_part = parse_decimal<Real>(line.substr(space + 1));
                    values.push_back(Scalar(real_part, imaginary_part));
                } else {
                    values.push_back(parse_decimal<Real>(line));
                }
            } catch (const Error& error) {
                throw Error(ErrorKind::invalid_input,
                            "The side-car file is malformed at " + element_text + error.what(),
                            location);
            }
            position = end + 1;
        }
        if (position != bytes.size()) {
            throw_invalid_input(location, "The side-car file holds more than " +
                                              std::to_string(count) + " elements");
        }
    }
    return values;
}

template <SupportedScalar Scalar>
void check_values(std::span<const Scalar> values, std::span<const Index> shape) {
    if (element_count_of_shape(shape) != static_cast<Index>(values.size())) {
        throw Error(ErrorKind::internal_error, "io: an array has " + std::to_string(values.size()) +
                                                   " elements, but its shape has " +
                                                   std::to_string(element_count_of_shape(shape)));
    }
}

// Encodes `values` at the end of `block` and writes every full block.
template <SupportedScalar Scalar>
void write_elements(SideCarWriter& writer, std::string& block, std::span<const Scalar> values) {
    for (const Scalar& value : values) {
        append_element(block, value);
        if (block.size() >= write_block_size) {
            writer.write(block);
            block.clear();
        }
    }
}

// The members of a description before `symmetry`.
template <SupportedScalar Scalar>
JsonValue file_description(std::span<const Index> shape, std::string_view unit,
                           const std::filesystem::path& path) {
    using Real = typename scalar_traits<Scalar>::real_type;
    constexpr bool binary = stored_in_binary_file<Real>();
    JsonValue result = JsonValue::object();
    result.add("unit", JsonValue::string(unit));
    result.add("shape", shape_value(shape));
    result.add("file", JsonValue::string(path.filename().string()));
    result.add("element_type", JsonValue::string(scalar_traits<Real>::name));
    if constexpr (!binary) {
        result.add("precision_bits", JsonValue::integer(scalar_traits<Real>::precision()));
    }
    result.add("complex", JsonValue::boolean(scalar_traits<Scalar>::is_complex));
    if constexpr (binary) {
        result.add("byte_order", JsonValue::string("little"));
    }
    return result;
}

} // namespace detail

// Converters also stream a checksummed file through a temporary name.
using CheckedFileWriter = detail::SideCarWriter;

// An array quantity written inline:
//
//   { "unit": ..., "shape": [...], "values": [...] }
//
// with "complex": true before "values" for complex elements. Each element is
// written in the form of docs/design/scalar-types.md, "Output". Throws an Error
// of kind numerical_failure when an element is not finite and of kind
// internal_error when the number of values does not match the shape.
template <SupportedScalar Scalar>
JsonValue inline_array(std::span<const Scalar> values, std::span<const Index> shape,
                       std::string_view unit) {
    detail::check_values(values, shape);
    JsonValue result = JsonValue::object();
    result.add("unit", JsonValue::string(unit));
    result.add("shape", detail::shape_value(shape));
    if constexpr (scalar_traits<Scalar>::is_complex) {
        result.add("complex", JsonValue::boolean(true));
    }
    JsonValue& elements = result.add("values", JsonValue::array());
    for (const Scalar& value : values) {
        elements.append(scalar_value(value));
    }
    return result;
}

// An array quantity written to the side-car file `<prefix>.<quantity>.bin` or
// `.txt` in the output directory, and its description:
//
//   unit, shape, file, element_type, precision_bits (mpfr only), complex,
//   byte_order (binary files only), symmetry, sha256
//
// in that order. Only the symmetry "none" exists. An existing file of the same
// name from an earlier run is replaced; writing the same path twice in one
// process is an internal_error (detail::SideCarWriter). Throws the errors of
// inline_array, those of detail::side_car_path, and an Error of kind
// io_failure when the file cannot be written; no file is left under the final
// name then. A missing output directory is not created; writing into it fails
// with io_failure (side-car-format.md, "Names and location").
template <SupportedScalar Scalar>
JsonValue side_car_array(std::span<const Scalar> values, std::span<const Index> shape,
                         std::string_view unit, std::string_view quantity,
                         const OutputOptions& output) {
    using Real = typename scalar_traits<Scalar>::real_type;
    constexpr bool binary = stored_in_binary_file<Real>();
    detail::check_values(values, shape);
    const std::filesystem::path path =
        detail::side_car_path(output, quantity, binary ? "bin" : "txt");

    detail::SideCarWriter writer(path);
    std::string block;
    detail::write_elements<Scalar>(writer, block, values);
    writer.write(block);
    const std::string checksum = writer.commit();

    JsonValue result = detail::file_description<Scalar>(shape, unit, path);
    result.add("symmetry", JsonValue::string("none"));
    result.add("sha256", JsonValue::string(checksum));
    return result;
}

// The layout `rdm_spin_blocks` of side-car-format.md.
struct SpinBlockPacking {
    Index order = 0;
    Index orbitals = 0;
};

// A side-car file that is complete, closed and described, but still has its
// temporary name. publish() gives it the final one; without it the file is removed
// and an existing file of the final name stays as it is.
class StagedSideCar {
  public:
    StagedSideCar(detail::SideCarWriter writer, JsonValue description)
        : writer_(std::move(writer)), description_(std::move(description)) {}
    const JsonValue& description() const& noexcept { return description_; }
    void publish() { writer_.publish(); }

  private:
    detail::SideCarWriter writer_;
    JsonValue description_;
};

// The most bytes that stage_side_car holds for an array of `count` elements.
template <SupportedScalar Scalar> Index side_car_buffer_bytes(Index count) {
    using Real = typename scalar_traits<Scalar>::real_type;
    Index element = 0;
    if constexpr (stored_in_binary_file<Real>()) {
        element = static_cast<Index>(binary_element_size<Real>());
    } else {
        // Digits, two signs, the point, the `e`, an exponent of at most 19 digits
        // and the character after the number.
        element =
            static_cast<Index>(mpfr_get_str_ndigits(10, scalar_traits<Real>::precision())) + 24;
    }
    return detail::buffer_bytes(count, scalar_traits<Scalar>::is_complex ? 2 * element : element);
}

// As side_car_array, but stops before the final name. The elements are those of
// `pieces`, one after another. With `packing` the description names the layout
// `rdm_spin_blocks`; that the shape fits it is the responsibility of the caller.
template <SupportedScalar Scalar>
StagedSideCar stage_side_car(std::span<const std::span<const Scalar>> pieces,
                             std::span<const Index> shape, std::string_view unit,
                             std::string_view quantity, const OutputOptions& output,
                             const std::optional<SpinBlockPacking>& packing = {}) {
    using Real = typename scalar_traits<Scalar>::real_type;
    Index count = 0;
    for (const auto& piece : pieces) {
        count += static_cast<Index>(piece.size());
    }
    if (detail::element_count_of_shape(shape) != count) {
        throw Error(ErrorKind::internal_error, "io: a staged array does not fit its shape");
    }
    const std::filesystem::path path =
        detail::side_car_path(output, quantity, stored_in_binary_file<Real>() ? "bin" : "txt");
    detail::SideCarWriter writer(path);
    std::string block;
    block.reserve(static_cast<std::size_t>(side_car_buffer_bytes<Scalar>(count) - 1));
    for (const auto& piece : pieces) {
        detail::write_elements<Scalar>(writer, block, piece);
    }
    writer.write(block);
    const std::string checksum = writer.stage();
    JsonValue description = detail::file_description<Scalar>(shape, unit, path);
    description.add("symmetry", JsonValue::string(packing ? "rdm_spin_blocks" : "none"));
    if (packing) {
        JsonValue& member = description.add("packing", JsonValue::object());
        member.add("order", JsonValue::integer(packing->order));
        member.add("orbitals", JsonValue::integer(packing->orbitals));
    }
    description.add("sha256", JsonValue::string(checksum));
    return StagedSideCar(std::move(writer), std::move(description));
}

// An array quantity inline when it has at most `output.inline_limit` elements,
// and in a side-car file otherwise.
template <SupportedScalar Scalar>
JsonValue array_quantity(std::span<const Scalar> values, std::span<const Index> shape,
                         std::string_view unit, std::string_view quantity,
                         const OutputOptions& output) {
    detail::check_values(values, shape);
    if (static_cast<Index>(values.size()) <= output.inline_limit) {
        return inline_array(values, shape, unit);
    }
    return side_car_array(values, shape, unit, quantity, output);
}

// Archive bytes returned by read_array_with_bytes using the normal side-car
// writer; the descriptor's format fields still describe the unchanged bytes.
inline JsonValue archive_side_car(const JsonValue& descriptor, std::string_view bytes,
                                  std::string_view quantity, const OutputOptions& output) {
    const auto path =
        detail::side_car_path(output, quantity, descriptor.find("byte_order") ? "bin" : "txt");
    detail::SideCarWriter writer(path);
    writer.write(bytes);
    const auto checksum = writer.commit();
    JsonValue result = JsonValue::object();
    for (const auto& member : descriptor.members()) {
        if (member.key == "file") {
            result.add(member.key, JsonValue::string(path.filename().string()));
        } else if (member.key == "sha256") {
            result.add(member.key, JsonValue::string(checksum));
        } else {
            result.add(member.key, member.value);
        }
    }
    return result;
}

// Reads an array quantity at `location` in either form. A side-car file is
// looked up in `directory`, the output directory of the document.
//
// The unit must be `expected_unit`. The element type of a side-car file must be
// that of Scalar, with the precision of the process for mpfr: a file is never
// converted to another type on reading. The size and the SHA-256 of a file are
// checked before its contents are used. Elements are converted once from their
// decimal text, or decoded exactly from their binary encoding.
//
// Throws an Error of kind invalid_input, at the location of the offending item,
// when the description or the file violates the format, and of kind io_failure
// when the file cannot be read.
template <SupportedScalar Scalar>
ArrayData<Scalar> read_array_with_bytes(const JsonValue& description, const std::string& location,
                                        const std::filesystem::path& directory,
                                        std::string_view expected_unit,
                                        std::string* verified_bytes) {
    using Real = typename scalar_traits<Scalar>::real_type;
    constexpr bool is_complex = scalar_traits<Scalar>::is_complex;
    constexpr bool binary = stored_in_binary_file<Real>();
    require_kind(description, JsonKind::object, location);
    const bool in_file = description.find("file") != nullptr;
    if (in_file) {
        require_known_keys(description,
                           {"unit", "shape", "file", "element_type", "precision_bits", "complex",
                            "byte_order", "symmetry", "sha256"},
                           location);
    } else {
        require_known_keys(description, {"unit", "shape", "complex", "values"}, location);
    }

    ArrayData<Scalar> result;
    const std::string unit_location = member_location(location, "unit");
    result.unit = read_string(require_member(description, "unit", location), unit_location);
    if (result.unit != expected_unit) {
        throw_invalid_input(unit_location, "The unit is \"" + result.unit + "\", not \"" +
                                               std::string(expected_unit) + "\"");
    }
    result.shape = detail::read_shape(require_member(description, "shape", location),
                                      member_location(location, "shape"));
    const Index count = detail::element_count_of_shape(result.shape);

    const std::string complex_location = member_location(location, "complex");
    const JsonValue* complex_flag = description.find("complex");
    // A side-car description always states whether its elements are complex;
    // an inline array states it only for complex elements.
    const bool stated_complex =
        (complex_flag != nullptr)
            ? read_boolean(*complex_flag, complex_location)
            : (in_file ? read_boolean(require_member(description, "complex", location),
                                      complex_location)
                       : false);
    if (stated_complex != is_complex) {
        throw_invalid_input(complex_location, stated_complex ? "The array is complex, not real"
                                                             : "The array is real, not complex");
    }

    if (!in_file) {
        const std::string values_location = member_location(location, "values");
        const JsonValue& elements = require_member(description, "values", location);
        require_kind(elements, JsonKind::array, values_location);
        if (static_cast<Index>(elements.elements().size()) != count) {
            throw_invalid_input(values_location,
                                "The array has " + std::to_string(elements.elements().size()) +
                                    " values, but its shape has " + std::to_string(count));
        }
        result.values.reserve(elements.elements().size());
        for (std::size_t index = 0; index < elements.elements().size(); ++index) {
            result.values.push_back(read_scalar<Scalar>(elements.elements()[index],
                                                        element_location(values_location, index)));
        }
        return result;
    }

    const std::string type_location = member_location(location, "element_type");
    const std::string& element_type =
        read_string(require_member(description, "element_type", location), type_location);
    if (element_type != scalar_traits<Real>::name) {
        throw_invalid_input(type_location, "The side-car file holds " + element_type +
                                               " elements; this program reads " +
                                               std::string(scalar_traits<Real>::name));
    }
    const std::string precision_location = member_location(location, "precision_bits");
    const JsonValue* precision = description.find("precision_bits");
    if constexpr (binary) {
        if (precision != nullptr) {
            throw_invalid_input(precision_location,
                                "precision_bits is given only for mpfr elements");
        }
    } else {
        const std::int64_t bits = read_integer(
            require_member(description, "precision_bits", location), precision_location);
        // A file of another precision is not read; a reader never changes
        // precision implicitly (side-car-format.md, "Reading").
        if (bits != scalar_traits<Real>::precision()) {
            throw_invalid_input(precision_location,
                                "The side-car file holds " + std::to_string(bits) +
                                    "-bit elements; the precision of this process is " +
                                    std::to_string(scalar_traits<Real>::precision()) + " bits");
        }
    }
    const std::string order_location = member_location(location, "byte_order");
    const JsonValue* byte_order = description.find("byte_order");
    if constexpr (binary) {
        const std::string& order =
            read_string(require_member(description, "byte_order", location), order_location);
        if (order != "little") {
            throw_invalid_input(order_location,
                                "The byte order is \"" + order + "\", not \"little\"");
        }
    } else {
        if (byte_order != nullptr) {
            throw_invalid_input(order_location, "byte_order is given only for binary files");
        }
    }
    const std::string symmetry_location = member_location(location, "symmetry");
    const std::string& symmetry =
        read_string(require_member(description, "symmetry", location), symmetry_location);
    if (symmetry != "none") {
        throw_invalid_input(symmetry_location, "Unknown symmetry \"" + symmetry +
                                                   "\"; the only symmetry defined is \"none\"");
    }
    const std::string file_location = member_location(location, "file");
    const std::string& name =
        read_string(require_member(description, "file", location), file_location);
    const std::string checksum_location = member_location(location, "sha256");
    const std::string& checksum =
        read_string(require_member(description, "sha256", location), checksum_location);
    if (!detail::is_sha256_hex(checksum)) {
        throw_invalid_input(checksum_location,
                            "The sha256 of a side-car file is 64 lower-case hexadecimal digits");
    }

    Index expected_size = -1;
    if constexpr (binary) {
        // The size of the file is the element count times the element size,
        // doubled for complex elements. read_shape keeps the count within
        // Index; the product is checked here.
        const Index element_size =
            static_cast<Index>(binary_element_size<Real>()) * (is_complex ? 2 : 1);
        if (count > 0 && count > (Index{1} << 62) / element_size) {
            throw_invalid_input(member_location(location, "shape"),
                                "The array is too large for a side-car file");
        }
        expected_size = count * element_size;
    }
    std::string bytes =
        detail::read_side_car_file(directory, name, expected_size, checksum, file_location);
    result.values = detail::decode_elements<Scalar>(bytes, count, file_location);
    if (verified_bytes != nullptr) {
        *verified_bytes = std::move(bytes);
    }
    return result;
}

template <SupportedScalar Scalar>
ArrayData<Scalar> read_array(const JsonValue& description, const std::string& location,
                             const std::filesystem::path& directory,
                             std::string_view expected_unit) {
    return read_array_with_bytes<Scalar>(description, location, directory, expected_unit, nullptr);
}

// Explicit instantiations, in src/sidecar_instances.cpp.
extern template JsonValue inline_array<Binary32>(ConstSpan<Binary32>, ConstSpan<Index>,
                                                 std::string_view);
extern template JsonValue side_car_array<Binary32>(ConstSpan<Binary32>, ConstSpan<Index>,
                                                   std::string_view, std::string_view,
                                                   const OutputOptions&);
extern template JsonValue array_quantity<Binary32>(ConstSpan<Binary32>, ConstSpan<Index>,
                                                   std::string_view, std::string_view,
                                                   const OutputOptions&);
extern template ArrayData<Binary32> read_array<Binary32>(const JsonValue&, const std::string&,
                                                         const std::filesystem::path&,
                                                         std::string_view);
extern template JsonValue inline_array<ComplexBinary32>(ConstSpan<ComplexBinary32>,
                                                        ConstSpan<Index>, std::string_view);
extern template JsonValue side_car_array<ComplexBinary32>(ConstSpan<ComplexBinary32>,
                                                          ConstSpan<Index>, std::string_view,
                                                          std::string_view, const OutputOptions&);
extern template JsonValue array_quantity<ComplexBinary32>(ConstSpan<ComplexBinary32>,
                                                          ConstSpan<Index>, std::string_view,
                                                          std::string_view, const OutputOptions&);
extern template ArrayData<ComplexBinary32> read_array<ComplexBinary32>(const JsonValue&,
                                                                       const std::string&,
                                                                       const std::filesystem::path&,
                                                                       std::string_view);
extern template JsonValue inline_array<Binary64>(ConstSpan<Binary64>, ConstSpan<Index>,
                                                 std::string_view);
extern template JsonValue side_car_array<Binary64>(ConstSpan<Binary64>, ConstSpan<Index>,
                                                   std::string_view, std::string_view,
                                                   const OutputOptions&);
extern template JsonValue array_quantity<Binary64>(ConstSpan<Binary64>, ConstSpan<Index>,
                                                   std::string_view, std::string_view,
                                                   const OutputOptions&);
extern template ArrayData<Binary64> read_array<Binary64>(const JsonValue&, const std::string&,
                                                         const std::filesystem::path&,
                                                         std::string_view);
extern template JsonValue inline_array<ComplexBinary64>(ConstSpan<ComplexBinary64>,
                                                        ConstSpan<Index>, std::string_view);
extern template JsonValue side_car_array<ComplexBinary64>(ConstSpan<ComplexBinary64>,
                                                          ConstSpan<Index>, std::string_view,
                                                          std::string_view, const OutputOptions&);
extern template JsonValue array_quantity<ComplexBinary64>(ConstSpan<ComplexBinary64>,
                                                          ConstSpan<Index>, std::string_view,
                                                          std::string_view, const OutputOptions&);
extern template ArrayData<ComplexBinary64> read_array<ComplexBinary64>(const JsonValue&,
                                                                       const std::string&,
                                                                       const std::filesystem::path&,
                                                                       std::string_view);
#if defined(MAHOQC_ENABLE_BINARY128)
extern template JsonValue inline_array<Binary128>(ConstSpan<Binary128>, ConstSpan<Index>,
                                                  std::string_view);
extern template JsonValue side_car_array<Binary128>(ConstSpan<Binary128>, ConstSpan<Index>,
                                                    std::string_view, std::string_view,
                                                    const OutputOptions&);
extern template JsonValue array_quantity<Binary128>(ConstSpan<Binary128>, ConstSpan<Index>,
                                                    std::string_view, std::string_view,
                                                    const OutputOptions&);
extern template ArrayData<Binary128> read_array<Binary128>(const JsonValue&, const std::string&,
                                                           const std::filesystem::path&,
                                                           std::string_view);
extern template JsonValue inline_array<ComplexBinary128>(ConstSpan<ComplexBinary128>,
                                                         ConstSpan<Index>, std::string_view);
extern template JsonValue side_car_array<ComplexBinary128>(ConstSpan<ComplexBinary128>,
                                                           ConstSpan<Index>, std::string_view,
                                                           std::string_view, const OutputOptions&);
extern template JsonValue array_quantity<ComplexBinary128>(ConstSpan<ComplexBinary128>,
                                                           ConstSpan<Index>, std::string_view,
                                                           std::string_view, const OutputOptions&);
extern template ArrayData<ComplexBinary128>
read_array<ComplexBinary128>(const JsonValue&, const std::string&, const std::filesystem::path&,
                             std::string_view);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
extern template JsonValue inline_array<MultiPrecision>(ConstSpan<MultiPrecision>, ConstSpan<Index>,
                                                       std::string_view);
extern template JsonValue side_car_array<MultiPrecision>(ConstSpan<MultiPrecision>,
                                                         ConstSpan<Index>, std::string_view,
                                                         std::string_view, const OutputOptions&);
extern template JsonValue array_quantity<MultiPrecision>(ConstSpan<MultiPrecision>,
                                                         ConstSpan<Index>, std::string_view,
                                                         std::string_view, const OutputOptions&);
extern template ArrayData<MultiPrecision> read_array<MultiPrecision>(const JsonValue&,
                                                                     const std::string&,
                                                                     const std::filesystem::path&,
                                                                     std::string_view);
extern template JsonValue inline_array<ComplexMultiPrecision>(ConstSpan<ComplexMultiPrecision>,
                                                              ConstSpan<Index>, std::string_view);
extern template JsonValue side_car_array<ComplexMultiPrecision>(ConstSpan<ComplexMultiPrecision>,
                                                                ConstSpan<Index>, std::string_view,
                                                                std::string_view,
                                                                const OutputOptions&);
extern template JsonValue array_quantity<ComplexMultiPrecision>(ConstSpan<ComplexMultiPrecision>,
                                                                ConstSpan<Index>, std::string_view,
                                                                std::string_view,
                                                                const OutputOptions&);
extern template ArrayData<ComplexMultiPrecision>
read_array<ComplexMultiPrecision>(const JsonValue&, const std::string&,
                                  const std::filesystem::path&, std::string_view);
#endif

} // namespace mahoqc::io

#endif
