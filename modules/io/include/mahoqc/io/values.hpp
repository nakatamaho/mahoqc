#ifndef MAHOQC_IO_VALUES_HPP
#define MAHOQC_IO_VALUES_HPP

// Reading typed values from JSON with locations, and writing numbers and
// quantities. See docs/design/input-output-schema.md, "Numbers" and
// "Quantities", and docs/design/scalar-types.md, "Output".
//
// Locations name an item of a document by its path: the keys from the root,
// joined by dots, with array indices in brackets, for example
// "system.geometry.atoms[1].position[2]". This is the form of the example in
// docs/design/input-output-schema.md, "Errors" ("system.charge"). The document
// as a whole has the location "(document)". Keys cannot contain dots or
// brackets (is_valid_key), so a location is unambiguous.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/io/json.hpp"

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <span>
#include <string>
#include <string_view>

namespace mahoqc::io {

// A real or complex scalar type of core.
template <typename Scalar>
concept SupportedScalar = requires {
    { scalar_traits<Scalar>::is_complex } -> std::convertible_to<bool>;
    requires RealScalar<typename scalar_traits<Scalar>::real_type>;
};

// The location of the document as a whole.
inline constexpr std::string_view document_location = "(document)";

// The location of a member and of an element below `parent`. An empty parent
// is the root of the document.
std::string member_location(std::string_view parent, std::string_view key);
std::string element_location(std::string_view parent, std::size_t index);

// `text` for quoting in a message: every control character (U+0000 to U+001F
// and U+007F) is replaced by a visible escape, \t, \n, \r, or
// \xHH (two upper-case hexadecimal digits), so that a carriage return or other invisible byte in
// the input is seen in the message. Other bytes are kept.
std::string visible_text(std::string_view text);

// Whether `name` is a plain file name in the sense of
// docs/design/side-car-format.md, "Names and location": nonempty, only the
// ASCII letters, digits, '_', '-', and '.', and not beginning with '.'. Such a
// name has no directory part, is valid UTF-8, and is portable.
bool is_plain_file_name(std::string_view name) noexcept;

// Throws an Error of kind invalid_input at `location`.
[[noreturn]] void throw_invalid_input(const std::string& location, const std::string& message);

// Throws an Error of kind invalid_input unless `value` has the given kind.
void require_kind(const JsonValue& value, JsonKind kind, const std::string& location);

// Throws an Error of kind invalid_input when `object` has a member whose key is
// not in `allowed`; an unknown key is an error, not a warning.
void require_known_keys(const JsonValue& object, std::initializer_list<std::string_view> allowed,
                        const std::string& location);
// The same with a list built at run time (the envelope keys plus the
// optional sections that an executable owns).
void require_keys_in(const JsonValue& object, std::span<const std::string_view> allowed,
                     const std::string& location);

// The member `key` of `object`, which must exist.
const JsonValue& require_member(const JsonValue& object, std::string_view key,
                                const std::string& location);

// A string.
const std::string& read_string(const JsonValue& value, const std::string& location);

// A boolean.
bool read_boolean(const JsonValue& value, const std::string& location);

// An integer: a JSON number without fraction or exponent, within the range of
// a signed 64-bit integer.
std::int64_t read_integer(const JsonValue& value, const std::string& location);

// The decimal text of a real given as a JSON number, or as a string holding a
// number of the JSON grammar.
const std::string& read_decimal_text(const JsonValue& value, const std::string& location);

// A real, converted once from its decimal text with correct rounding. The
// errors of parse_decimal are reported at `location`.
template <RealScalar Real> Real read_real(const JsonValue& value, const std::string& location) {
    const std::string& text = read_decimal_text(value, location);
    try {
        return parse_decimal<Real>(text);
    } catch (const Error& error) {
        throw Error(error.kind(), error.what(), location);
    }
}

// A real or complex scalar: a complex value is an array of two reals, the
// real part and the imaginary part.
template <SupportedScalar Scalar>
Scalar read_scalar(const JsonValue& value, const std::string& location) {
    using Real = typename scalar_traits<Scalar>::real_type;
    if constexpr (scalar_traits<Scalar>::is_complex) {
        require_kind(value, JsonKind::array, location);
        if (value.elements().size() != 2) {
            throw_invalid_input(location, "A complex number is an array of two reals");
        }
        const Real real_part = read_real<Real>(value.elements()[0], element_location(location, 0));
        const Real imaginary_part =
            read_real<Real>(value.elements()[1], element_location(location, 1));
        return Scalar(real_part, imaginary_part);
    } else {
        return read_real<Real>(value, location);
    }
}

// Whether reals of this type are written as JSON numbers (binary32 and
// binary64) rather than as strings.
template <RealScalar Real> constexpr bool written_as_json_number() {
    return scalar_traits<Real>::name == "binary32" || scalar_traits<Real>::name == "binary64";
}

// A real in the form of docs/design/scalar-types.md, "Output". Throws an Error
// of kind numerical_failure when the value is not finite.
template <RealScalar Real> JsonValue real_value(const Real& value) {
    if constexpr (written_as_json_number<Real>()) {
        return JsonValue::number(format_decimal(value));
    } else {
        return JsonValue::string(format_decimal(value));
    }
}

// A real, or a complex value as an array of its real and imaginary parts.
template <SupportedScalar Scalar> JsonValue scalar_value(const Scalar& value) {
    using Real = typename scalar_traits<Scalar>::real_type;
    if constexpr (scalar_traits<Scalar>::is_complex) {
        JsonValue pair = JsonValue::array();
        pair.append(real_value<Real>(Real(value.real())));
        pair.append(real_value<Real>(Real(value.imag())));
        return pair;
    } else {
        return real_value<Real>(value);
    }
}

// A scalar quantity: { "value": ..., "unit": ... }.
template <SupportedScalar Scalar> JsonValue quantity(const Scalar& value, std::string_view unit) {
    JsonValue result = JsonValue::object();
    result.add("value", scalar_value(value));
    result.add("unit", JsonValue::string(unit));
    return result;
}

} // namespace mahoqc::io

#endif
