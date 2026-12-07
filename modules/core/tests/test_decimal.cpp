#include "test_support.hpp"

#include "mahoqc/core/decimal.hpp"

#include <cstddef>
#include <string>
#include <string_view>

namespace {

using mahoqc::DecimalSyntax;
using mahoqc::ErrorKind;
using mahoqc::format_decimal;
using mahoqc::is_decimal_number;
using mahoqc::parse_decimal;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace math = mahoqc::math;

void test_grammar() {
    for (const std::string_view text :
         {"0", "-0", "7", "10", "-12.5", "0.001", "1e5", "1E5", "1e+5", "1e-5", "6.02214076e23",
          "0e0", "-0.0e-0", "123456789012345678901234567890"}) {
        MAHOQC_CHECK(is_decimal_number(text));
    }
    for (const std::string_view text :
         {"",     "-",     "+1",       ".5",  "5.",    "01",  "-01",   "1e",     "1e+",
          "1.e5", "1.5.2", "1e5.0",    " 1",  "1 ",    "1,5", "0x10",  "0x1p-3", "nan",
          "inf",  "-inf",  "Infinity", "1d5", "1_000", "--1", "1e--5", "\t1",    "1\n"}) {
        MAHOQC_CHECK(!is_decimal_number(text));
    }
    MAHOQC_CHECK(is_decimal_number("+1.5", DecimalSyntax::json_or_leading_plus));
    MAHOQC_CHECK(is_decimal_number("-1.5", DecimalSyntax::json_or_leading_plus));
    MAHOQC_CHECK(!is_decimal_number("++1.5", DecimalSyntax::json_or_leading_plus));
    MAHOQC_CHECK(!is_decimal_number("+-1.5", DecimalSyntax::json_or_leading_plus));
    MAHOQC_CHECK(!is_decimal_number("+", DecimalSyntax::json_or_leading_plus));
}

// The number of significant digits in a number in scientific form.
std::size_t significant_digits(std::string_view text) {
    std::size_t count = 0;
    for (const char character : text) {
        if (character == 'e') {
            break;
        }
        if (character >= '0' && character <= '9') {
            ++count;
        }
    }
    return count;
}

template <RealScalar Real> void check_round_trip(const Real& value) {
    const std::string text = format_decimal(value);
    MAHOQC_CHECK(is_decimal_number(text));
    MAHOQC_CHECK(text.find('e') != std::string::npos);
    const Real back = parse_decimal<Real>(text);
    MAHOQC_CHECK(back == value);
    MAHOQC_CHECK(format_decimal(back) == text);
}

template <RealScalar Real> void test_conversion() {
    const long precision = scalar_traits<Real>::precision();
    const Real zero = Real(0);
    const Real one = Real(1);

    // Exactly representable numbers.
    MAHOQC_CHECK(parse_decimal<Real>("0") == zero);
    MAHOQC_CHECK(parse_decimal<Real>("1") == one);
    MAHOQC_CHECK(parse_decimal<Real>("-2.5e3") == Real(-2500));
    MAHOQC_CHECK(parse_decimal<Real>("1E2") == Real(100));
    MAHOQC_CHECK(parse_decimal<Real>("0.5") == one / Real(2));
    MAHOQC_CHECK(parse_decimal<Real>("1250e-3") == Real(5) / Real(4));
    MAHOQC_CHECK(parse_decimal<Real>("+1.5", DecimalSyntax::json_or_leading_plus) ==
                 Real(3) / Real(2));

    // Correct rounding: a decimal fraction and the correctly rounded quotient
    // of its numerator and denominator are the same number.
    MAHOQC_CHECK(parse_decimal<Real>("0.1") == one / Real(10));
    MAHOQC_CHECK(parse_decimal<Real>("0.3") == Real(3) / Real(10));
    MAHOQC_CHECK(parse_decimal<Real>("-1.7") == Real(-17) / Real(10));
    MAHOQC_CHECK(parse_decimal<Real>("1e-3") == one / Real(1000));
    MAHOQC_CHECK(parse_decimal<Real>("12345.678") == Real(12345678) / Real(1000));

    // Syntax errors.
    MAHOQC_CHECK_THROWS(parse_decimal<Real>(""), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_decimal<Real>("+1.5"), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_decimal<Real>("nan"), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_decimal<Real>("0x1p-3"), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_decimal<Real>(" 1.5"), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_decimal<Real>("1.5 "), ErrorKind::invalid_input);

    // Range errors. The exponents exceed the range of every supported type.
    MAHOQC_CHECK_THROWS(parse_decimal<Real>("1e99999999999999999999"), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_decimal<Real>("-1e99999999999999999999"), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_decimal<Real>("1e-99999999999999999999"), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_decimal<Real>("1e2000000000"), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(parse_decimal<Real>("1e-2000000000"), ErrorKind::invalid_input);
    // Zero with any exponent is zero.
    MAHOQC_CHECK(parse_decimal<Real>("0e99999999999999999999") == zero);
    MAHOQC_CHECK(parse_decimal<Real>("0.000e-99999999999999999999") == zero);

    // The sign of zero survives both directions.
    const Real negative_zero = parse_decimal<Real>("-0");
    MAHOQC_CHECK(negative_zero == zero);
    MAHOQC_CHECK(format_decimal(negative_zero).front() == '-');
    MAHOQC_CHECK(format_decimal(zero).front() == '0');
    MAHOQC_CHECK(format_decimal(parse_decimal<Real>("-0.0e5")).front() == '-');

    // Reading back what was written reproduces the value and the text.
    const Real third = one / Real(3);
    const Real epsilon = scalar_traits<Real>::epsilon();
    check_round_trip(zero);
    check_round_trip(negative_zero);
    check_round_trip(one);
    check_round_trip(Real(-one));
    check_round_trip(third);
    check_round_trip(Real(-third));
    check_round_trip(Real(one + epsilon));
    check_round_trip(Real(one - epsilon / Real(2)));
    check_round_trip(epsilon);
    check_round_trip(math::pi<Real>());
    check_round_trip(scalar_traits<Real>::largest());
    check_round_trip(scalar_traits<Real>::smallest_normal());
    check_round_trip(Real(third * scalar_traits<Real>::largest()));
    check_round_trip(Real(Real(3) * scalar_traits<Real>::smallest_normal()));

    // The form: scientific, with an exponent of at least two digits.
    if (precision <= 53) {
        MAHOQC_CHECK(format_decimal(Real(2)) == "2e+00");
        MAHOQC_CHECK(format_decimal(Real(-2500)) == "-2.5e+03");
        MAHOQC_CHECK(format_decimal(Real(one / Real(8))) == "1.25e-01");
        MAHOQC_CHECK(format_decimal(zero) == "0e+00");
        MAHOQC_CHECK(format_decimal(negative_zero) == "-0e+00");
    } else {
        // A fixed number of digits: 36 for binary128, 79 for mpfr at 256 bits.
        const std::size_t expected_digits = (precision == 113) ? 36 : ((precision == 256) ? 79 : 0);
        MAHOQC_CHECK(expected_digits != 0);
        const std::string two = format_decimal(Real(2));
        MAHOQC_CHECK(significant_digits(two) == expected_digits);
        MAHOQC_CHECK(two.substr(0, 4) == "2.00");
        MAHOQC_CHECK(two.substr(two.size() - 4) == "e+00");
        MAHOQC_CHECK(significant_digits(format_decimal(third)) == expected_digits);
        const std::string eighth = format_decimal(Real(one / Real(-8)));
        MAHOQC_CHECK(eighth.substr(0, 7) == "-1.2500");
        MAHOQC_CHECK(eighth.substr(eighth.size() - 4) == "e-01");
        const std::string zero_text = format_decimal(zero);
        MAHOQC_CHECK(significant_digits(zero_text) == expected_digits);
        MAHOQC_CHECK(zero_text.substr(0, 4) == "0.00");
        MAHOQC_CHECK(zero_text.substr(zero_text.size() - 4) == "e+00");
    }

    // A value that is not finite is never written.
    const Real infinite = scalar_traits<Real>::largest() * Real(2);
    MAHOQC_CHECK_THROWS(format_decimal(infinite), ErrorKind::numerical_failure);
    const Real not_a_number = infinite - infinite;
    MAHOQC_CHECK_THROWS(format_decimal(not_a_number), ErrorKind::numerical_failure);

    // Halfway cases of the IEEE formats: 2^p + 1 lies midway between two
    // neighbours and rounds to the even one; any excess rounds up.
    if (precision == 24) {
        MAHOQC_CHECK(parse_decimal<Real>("16777217") == Real(16777216));
        MAHOQC_CHECK(parse_decimal<Real>("16777217.0000000000000000000000000001") ==
                     Real(16777218));
        MAHOQC_CHECK(parse_decimal<Real>("16777219") == Real(16777220));
        MAHOQC_CHECK(parse_decimal<Real>("1e-45") > zero);
        MAHOQC_CHECK(parse_decimal<Real>("1e-45") < scalar_traits<Real>::smallest_normal());
    }
    if (precision == 53) {
        MAHOQC_CHECK(parse_decimal<Real>("9007199254740993") ==
                     math::from_integer<Real>(9007199254740992));
        MAHOQC_CHECK(parse_decimal<Real>("9007199254740993.0000000000000000000000000001") ==
                     math::from_integer<Real>(9007199254740994));
        MAHOQC_CHECK(parse_decimal<Real>("9007199254740995") ==
                     math::from_integer<Real>(9007199254740996));
        MAHOQC_CHECK(parse_decimal<Real>("5e-324") > zero);
        MAHOQC_CHECK(parse_decimal<Real>("5e-324") < scalar_traits<Real>::smallest_normal());
        MAHOQC_CHECK(format_decimal(Real(one / Real(10))) == "1e-01");
        MAHOQC_CHECK(format_decimal(third) == "3.333333333333333e-01");
    }
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::establish_numerical_context();
        test_grammar();
        mahoqc::test::for_each_real_type(
            []<typename Real>(std::type_identity<Real>) { test_conversion<Real>(); });
    });
}
