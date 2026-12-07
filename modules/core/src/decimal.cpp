#include "mahoqc/core/decimal.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"

#include <array>
#include <charconv>
#include <cstddef>
#include <string>
#include <system_error>

#if defined(MAHOQC_ENABLE_BINARY128)
#include <locale.h>
#include <stdlib.h>
#endif

namespace mahoqc {

namespace {

bool is_digit(char character) noexcept { return character >= '0' && character <= '9'; }

// Advances `position` over a run of digits and returns its length.
std::size_t skip_digits(std::string_view text, std::size_t& position) noexcept {
    const std::size_t start = position;
    while (position < text.size() && is_digit(text[position])) {
        ++position;
    }
    return position - start;
}

// The text in the JSON number grammar: validated, and without a leading plus.
struct DecimalText {
    std::string_view number;
    // Whether the integer part or the fraction has a digit other than zero.
    bool is_nonzero = false;
};

DecimalText validate(std::string_view text, DecimalSyntax syntax) {
    if (!is_decimal_number(text, syntax)) {
        throw Error(ErrorKind::invalid_input,
                    "Not a decimal number: \"" + std::string(text) + "\"");
    }
    DecimalText result;
    result.number = (text.front() == '+') ? text.substr(1) : text;
    for (const char character : result.number) {
        if (character == 'e' || character == 'E') {
            break;
        }
        if (character >= '1' && character <= '9') {
            result.is_nonzero = true;
            break;
        }
    }
    return result;
}

// The zero a number with zero digits denotes, with its sign.
template <typename Real> Real signed_zero(const DecimalText& decimal) {
    const Real zero = Real(0);
    return (decimal.number.front() == '-') ? Real(-zero) : zero;
}

[[noreturn]] void throw_out_of_range(std::string_view text, std::string_view type_name) {
    throw Error(ErrorKind::invalid_input, "The number " + std::string(text) +
                                              " is outside the range of " + std::string(type_name));
}

[[noreturn]] void throw_not_finite(std::string_view type_name) {
    throw Error(ErrorKind::numerical_failure,
                "A " + std::string(type_name) + " value that is not finite cannot be written");
}

template <typename Real>
void parse_with_from_chars(std::string_view text, DecimalSyntax syntax, Real& result) {
    const DecimalText decimal = validate(text, syntax);
    if (!decimal.is_nonzero) {
        result = signed_zero<Real>(decimal);
        return;
    }
    Real value{};
    const char* const first = decimal.number.data();
    const char* const last = first + decimal.number.size();
    const std::from_chars_result status =
        std::from_chars(first, last, value, std::chars_format::general);
    if (status.ec == std::errc::result_out_of_range) {
        throw_out_of_range(text, scalar_traits<Real>::name);
    }
    if (status.ec != std::errc{} || status.ptr != last) {
        throw Error(ErrorKind::internal_error,
                    "The validated number " + std::string(text) + " was not converted completely");
    }
    if (!math::is_finite(value) || value == Real(0)) {
        throw_out_of_range(text, scalar_traits<Real>::name);
    }
    result = value;
}

template <typename Real> std::string format_with_to_chars(const Real& value) {
    if (!math::is_finite(value)) {
        throw_not_finite(scalar_traits<Real>::name);
    }
    std::array<char, 64> buffer{};
    const std::to_chars_result status = std::to_chars(buffer.data(), buffer.data() + buffer.size(),
                                                      value, std::chars_format::scientific);
    if (status.ec != std::errc{}) {
        throw Error(ErrorKind::internal_error, "A number could not be formatted");
    }
    return std::string(buffer.data(), status.ptr);
}

} // namespace

bool is_decimal_number(std::string_view text, DecimalSyntax syntax) noexcept {
    std::size_t position = 0;
    if (position < text.size() &&
        (text[position] == '-' ||
         (text[position] == '+' && syntax == DecimalSyntax::json_or_leading_plus))) {
        ++position;
    }
    // Integer part: a single zero, or digits that do not start with zero.
    const std::size_t integer_start = position;
    const std::size_t integer_digits = skip_digits(text, position);
    if (integer_digits == 0 || (integer_digits > 1 && text[integer_start] == '0')) {
        return false;
    }
    if (position < text.size() && text[position] == '.') {
        ++position;
        if (skip_digits(text, position) == 0) {
            return false;
        }
    }
    if (position < text.size() && (text[position] == 'e' || text[position] == 'E')) {
        ++position;
        if (position < text.size() && (text[position] == '+' || text[position] == '-')) {
            ++position;
        }
        if (skip_digits(text, position) == 0) {
            return false;
        }
    }
    return position == text.size();
}

namespace detail {

void parse_decimal(std::string_view text, DecimalSyntax syntax, Binary32& result) {
    parse_with_from_chars(text, syntax, result);
}

void parse_decimal(std::string_view text, DecimalSyntax syntax, Binary64& result) {
    parse_with_from_chars(text, syntax, result);
}

std::string format_decimal(const Binary32& value) { return format_with_to_chars(value); }

std::string format_decimal(const Binary64& value) { return format_with_to_chars(value); }

#if defined(MAHOQC_ENABLE_BINARY128)

namespace {

// The "C" locale, so that the conversions below do not depend on the locale of
// the process. Created once and never freed.
locale_t c_locale() {
    static const locale_t locale = ::newlocale(LC_ALL_MASK, "C", static_cast<locale_t>(nullptr));
    if (locale == static_cast<locale_t>(nullptr)) {
        throw Error(ErrorKind::internal_error, "The C locale could not be created");
    }
    return locale;
}

} // namespace

void parse_decimal(std::string_view text, DecimalSyntax syntax, Binary128& result) {
    const DecimalText decimal = validate(text, syntax);
    if (!decimal.is_nonzero) {
        result = signed_zero<Binary128>(decimal);
        return;
    }
    const std::string terminated(decimal.number);
    char* end = nullptr;
    const Binary128 value = ::strtof128_l(terminated.c_str(), &end, c_locale());
    if (end != terminated.c_str() + terminated.size()) {
        throw Error(ErrorKind::internal_error,
                    "The validated number " + std::string(text) + " was not converted completely");
    }
    if (!math::is_finite(value) || value == Binary128(0)) {
        throw_out_of_range(text, scalar_traits<Binary128>::name);
    }
    result = value;
}

std::string format_decimal(const Binary128& value) {
    if (!math::is_finite(value)) {
        throw_not_finite(scalar_traits<Binary128>::name);
    }
    // 36 significant digits: one before the point and 35 after it.
    std::array<char, 64> buffer{};
    const locale_t previous = ::uselocale(c_locale());
    const int length = ::strfromf128(buffer.data(), buffer.size(), "%.35e", value);
    ::uselocale(previous);
    if (length <= 0 || static_cast<std::size_t>(length) >= buffer.size()) {
        throw Error(ErrorKind::internal_error, "A binary128 number could not be formatted");
    }
    return std::string(buffer.data(), static_cast<std::size_t>(length));
}

#endif

#if defined(MAHOQC_ENABLE_MPFR)

void parse_decimal(std::string_view text, DecimalSyntax syntax, MultiPrecision& result) {
    const DecimalText decimal = validate(text, syntax);
    if (!decimal.is_nonzero) {
        result = signed_zero<MultiPrecision>(decimal);
        return;
    }
    const std::string terminated(decimal.number);
    MultiPrecision value;
    if (value.precision() != process_mpfr_precision_bits()) {
        throw Error(ErrorKind::internal_error,
                    "An mpfr value does not have the precision of the process");
    }
    if (mpfr_set_str(value.get_mpfr_t(), terminated.c_str(), 10, MPFR_RNDN) != 0) {
        throw Error(ErrorKind::internal_error,
                    "The validated number " + std::string(text) + " was not converted completely");
    }
    if (!math::is_finite(value) || mpfr_zero_p(value.get_mpfr_t()) != 0) {
        throw_out_of_range(text, scalar_traits<MultiPrecision>::name);
    }
    result = value;
}

std::string format_decimal(const MultiPrecision& value) {
    if (!math::is_finite(value)) {
        throw_not_finite(scalar_traits<MultiPrecision>::name);
    }
    // The number of digits that reads back to the same value:
    // 1 + ceil(p * log(2) / log(10)).
    const std::size_t digit_count = mpfr_get_str_ndigits(10, value.precision());
    mpfr_exp_t point_position = 0;
    char* const raw =
        mpfr_get_str(nullptr, &point_position, 10, digit_count, value.get_mpfr_t(), MPFR_RNDN);
    if (raw == nullptr) {
        throw Error(ErrorKind::internal_error, "An mpfr number could not be formatted");
    }
    const std::string digits_with_sign(raw);
    mpfr_free_str(raw);

    // mpfr_get_str returns the digits d1 d2 ... with an optional minus sign;
    // the value is 0.d1d2... times 10^point_position.
    const bool negative = digits_with_sign.front() == '-';
    const std::string_view digits = std::string_view(digits_with_sign).substr(negative ? 1 : 0);
    const long long exponent =
        (mpfr_zero_p(value.get_mpfr_t()) != 0) ? 0 : static_cast<long long>(point_position) - 1;
    const unsigned long long exponent_magnitude =
        (exponent < 0) ? (0ULL - static_cast<unsigned long long>(exponent))
                       : static_cast<unsigned long long>(exponent);

    std::string result;
    if (negative) {
        result += '-';
    }
    result += digits.front();
    if (digits.size() > 1) {
        result += '.';
        result += digits.substr(1);
    }
    result += 'e';
    result += (exponent < 0) ? '-' : '+';
    if (exponent_magnitude < 10) {
        result += '0';
    }
    result += std::to_string(exponent_magnitude);
    return result;
}

#endif

} // namespace detail

} // namespace mahoqc
