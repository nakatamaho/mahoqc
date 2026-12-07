#ifndef MAHOQC_CORE_DECIMAL_HPP
#define MAHOQC_CORE_DECIMAL_HPP

// Conversion between decimal text and the real types.
// See docs/design/scalar-types.md, "Decimal data" and "Output".

#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"

#include <string>
#include <string_view>

namespace mahoqc {

enum class DecimalSyntax {
    // The number grammar of JSON:
    //   -? (0 | [1-9][0-9]*) (. [0-9]+)? ([eE] [+-]? [0-9]+)?
    json,
    // The same, with an optional plus sign in front. Used for XYZ files.
    json_or_leading_plus,
};

// Whether the whole of `text` is a number of the given syntax.
bool is_decimal_number(std::string_view text, DecimalSyntax syntax = DecimalSyntax::json) noexcept;

namespace detail {

// One overload per enabled real type; defined in src/decimal.cpp.
void parse_decimal(std::string_view text, DecimalSyntax syntax, Binary32& result);
void parse_decimal(std::string_view text, DecimalSyntax syntax, Binary64& result);
std::string format_decimal(const Binary32& value);
std::string format_decimal(const Binary64& value);
#if defined(MAHOQC_ENABLE_BINARY128)
void parse_decimal(std::string_view text, DecimalSyntax syntax, Binary128& result);
std::string format_decimal(const Binary128& value);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
void parse_decimal(std::string_view text, DecimalSyntax syntax, MultiPrecision& result);
std::string format_decimal(const MultiPrecision& value);
#endif

} // namespace detail

// The value of the decimal number `text`, rounded to nearest in Real. The text
// denotes an exact rational number and is converted once, without passing
// through another floating-point type.
//
// Throws an Error of kind invalid_input when `text` is not a number of the
// given syntax, when its magnitude exceeds the largest finite value of Real,
// or when it is nonzero and rounds to zero. A subnormal result is returned.
template <RealScalar Real>
Real parse_decimal(std::string_view text, DecimalSyntax syntax = DecimalSyntax::json) {
    Real result;
    detail::parse_decimal(text, syntax, result);
    return result;
}

// The decimal text of `value` in the form MahoQC writes: scientific notation
// that reads back to the same value at the same precision. binary32 and
// binary64 use the fewest digits; binary128 and mpfr use a fixed number.
//
// Throws an Error of kind numerical_failure when `value` is not finite.
template <RealScalar Real> std::string format_decimal(const Real& value) {
    return detail::format_decimal(value);
}

} // namespace mahoqc

#endif
