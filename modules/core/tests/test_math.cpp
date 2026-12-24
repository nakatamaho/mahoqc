#include "test_support.hpp"

#include "mahoqc/core/decimal.hpp"
#include "reference_values.hpp"

#include <array>
#include <cstddef>
#include <string_view>

#include <cstdint>
#include <limits>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::test::agree;
namespace math = mahoqc::math;

// Tolerances in this file are floating-point comparison tolerances. An
// elementary function of the C library is assumed accurate to 2 units in the
// last place; each identity below composes at most four such results, and the
// bound of 16 units covers that with the condition number of the identity.
constexpr int function_units = 16;

template <RealScalar Real> void test_exact_functions() {
    const Real one = Real(1);
    const Real epsilon = scalar_traits<Real>::epsilon();

    MAHOQC_CHECK(math::abs(Real(-3)) == Real(3));
    MAHOQC_CHECK(math::abs(Real(3)) == Real(3));
    MAHOQC_CHECK(math::sqrt(Real(4)) == Real(2));
    MAHOQC_CHECK(math::sqrt(Real(0)) == Real(0));
    const Real five_halves = Real(5) / Real(2);
    MAHOQC_CHECK(math::floor(five_halves) == Real(2));
    MAHOQC_CHECK(math::ceil(five_halves) == Real(3));
    MAHOQC_CHECK(math::floor(Real(-five_halves)) == Real(-3));
    MAHOQC_CHECK(math::ceil(Real(-five_halves)) == Real(-2));
    MAHOQC_CHECK(math::min(Real(2), Real(3)) == Real(2));
    MAHOQC_CHECK(math::max(Real(2), Real(3)) == Real(3));
    MAHOQC_CHECK(math::min(Real(-2), Real(-3)) == Real(-3));
    MAHOQC_CHECK(math::max(Real(-2), Real(-3)) == Real(-2));

    // sqrt is correctly rounded: the square of sqrt(2) is 2 within 2 units.
    const Real root_two = math::sqrt(Real(2));
    MAHOQC_CHECK(agree(Real(root_two * root_two), Real(2), 2));

    // (1 + e)(1 - e) = 1 - e^2 rounds to 1 when it is computed with a separate
    // multiplication, and gives -e^2 exactly when it is fused. This checks that
    // math::fma fuses. That the compiler does not fuse on its own is ensured by
    // the build option, which tools/check-compile-flags.py verifies; this test
    // cannot show it, because the compiler may evaluate it at compile time.
    const Real above = one + epsilon;
    const Real below = one - epsilon;
    const Real product = above * below;
    MAHOQC_CHECK(product == one);
    const Real separate = product - one;
    MAHOQC_CHECK(separate == Real(0));
    const Real minus_one = Real(-1);
    const Real fused = math::fma(above, below, minus_one);
    MAHOQC_CHECK(fused == Real(-(epsilon * epsilon)));

    MAHOQC_CHECK(math::is_finite(one));
    const Real infinite = scalar_traits<Real>::largest() * Real(2);
    MAHOQC_CHECK(!math::is_finite(infinite));
    const Real not_a_number = infinite - infinite;
    MAHOQC_CHECK(!math::is_finite(not_a_number));
}

template <RealScalar Real> void test_elementary_functions() {
    const Real zero = Real(0);
    const Real one = Real(1);
    const Real half = one / Real(2);
    const Real pi = math::pi<Real>();

    MAHOQC_CHECK(math::exp(zero) == one);
    MAHOQC_CHECK(math::log(one) == zero);
    MAHOQC_CHECK(math::sin(zero) == zero);
    MAHOQC_CHECK(math::cos(zero) == one);
    MAHOQC_CHECK(math::erf(zero) == zero);
    MAHOQC_CHECK(math::erfc(zero) == one);

    MAHOQC_CHECK(agree(math::exp(math::log(Real(3))), Real(3), function_units));
    MAHOQC_CHECK(agree(Real(math::exp(one) * math::exp(Real(-one))), one, function_units));
    MAHOQC_CHECK(agree(math::log(Real(math::exp(one) * math::exp(one))), Real(2), function_units));

    const Real sine = math::sin(one);
    const Real cosine = math::cos(one);
    MAHOQC_CHECK(agree(Real(sine * sine + cosine * cosine), one, function_units));
    MAHOQC_CHECK(agree(math::sin(Real(pi / Real(6))), half, function_units));
    MAHOQC_CHECK(agree(math::cos(Real(pi / Real(3))), half, function_units));

    // pi against an independent route: four times the arctangent of 1.
    MAHOQC_CHECK(agree(Real(Real(4) * math::atan2(one, one)), pi, function_units));
    MAHOQC_CHECK(agree(math::atan2(zero, Real(-one)), pi, function_units));
    MAHOQC_CHECK(agree(math::atan2(one, zero), Real(pi / Real(2)), function_units));
    MAHOQC_CHECK(pi > Real(3));
    MAHOQC_CHECK(pi < Real(22) / Real(7));

    MAHOQC_CHECK(agree(Real(math::erf(half) + math::erfc(half)), one, function_units));
    MAHOQC_CHECK(agree(Real(math::erf(Real(-half))), Real(-math::erf(half)), function_units));
    MAHOQC_CHECK(
        agree(Real(math::erfc(Real(-half))), Real(Real(2) - math::erfc(half)), function_units));
    MAHOQC_CHECK(math::erf(Real(2)) > math::erf(one));
    MAHOQC_CHECK(math::erfc(Real(30)) > zero || scalar_traits<Real>::precision() <= 53);
}

// The inverse hyperbolic sine at the ends of the range and at the special values.
template <RealScalar Real> void test_inverse_hyperbolic_sine() {
    const Real zero = Real(0);
    const Real minus_one = Real(-1);
    const Real pi = math::pi<Real>();

    // The angle of (-1, y) is pi for y = +0 and -pi for y = -0.
    const Real positive_zero = math::asinh(zero);
    const Real negative_zero = math::asinh(Real(-zero));
    MAHOQC_CHECK(positive_zero == zero);
    MAHOQC_CHECK(negative_zero == zero);
    MAHOQC_CHECK(agree(math::atan2(positive_zero, minus_one), pi, function_units));
    MAHOQC_CHECK(agree(math::atan2(negative_zero, minus_one), Real(-pi), function_units));

    // asinh(x) = x - x^3/6 + ..., so a tiny x is returned to within the units of
    // the library. The smallest positive number is subnormal in the IEEE types;
    // there one unit is the number itself, and the only candidate is x.
    const Real normal = scalar_traits<Real>::smallest_normal();
    const Real least = math::adjacent(zero, true);
    MAHOQC_CHECK(agree(math::asinh(normal), normal, function_units));
    MAHOQC_CHECK(agree(math::asinh(Real(-normal)), Real(-normal), function_units));
    MAHOQC_CHECK(math::asinh(least) == least);
    MAHOQC_CHECK(math::asinh(Real(-least)) == Real(-least));

    // For the largest number the square overflows; ln x + ln 2 differs from the
    // value by less than x^-2/4.
    const Real largest = scalar_traits<Real>::largest();
    const Real expected = math::log(largest) + math::log(Real(2));
    MAHOQC_CHECK(agree(math::asinh(largest), expected, function_units));
    MAHOQC_CHECK(agree(math::asinh(Real(-largest)), Real(-expected), function_units));

    const Real infinite = largest * Real(2);
    MAHOQC_CHECK(math::asinh(infinite) == infinite);
    MAHOQC_CHECK(math::asinh(Real(-infinite)) == Real(-infinite));
    const Real not_a_number = math::asinh(Real(infinite - infinite));
    MAHOQC_CHECK(not_a_number != not_a_number);
}

// exp(x) - 1 and ln(1 + x) at zero, at the ends of the range and at the special
// values. The values near zero and near -1 are among the references as well.
template <RealScalar Real> void test_shifted_exponential_and_logarithm() {
    const Real zero = Real(0);
    const Real one = Real(1);
    const Real minus_one = Real(-1);
    const Real pi = math::pi<Real>();
    const Real epsilon = scalar_traits<Real>::epsilon();
    const Real normal = scalar_traits<Real>::smallest_normal();
    const Real least = math::adjacent(zero, true);
    const Real largest = scalar_traits<Real>::largest();
    const Real infinite = largest * Real(2);
    const Real not_a_number = infinite - infinite;

    const auto near_zero = [&](auto function) {
        // The angle of (-1, y) is pi for y = +0 and -pi for y = -0.
        const Real positive_zero = function(zero);
        const Real negative_zero = function(Real(-zero));
        MAHOQC_CHECK(positive_zero == zero);
        MAHOQC_CHECK(negative_zero == zero);
        MAHOQC_CHECK(agree(math::atan2(positive_zero, minus_one), pi, function_units));
        MAHOQC_CHECK(agree(math::atan2(negative_zero, minus_one), Real(-pi), function_units));
        // Both functions are x + O(x^2). The smallest positive number is
        // subnormal in the IEEE types; the only candidate there is x itself.
        MAHOQC_CHECK(agree(function(normal), normal, function_units));
        MAHOQC_CHECK(agree(function(Real(-normal)), Real(-normal), function_units));
        MAHOQC_CHECK(function(least) == least);
        MAHOQC_CHECK(function(Real(-least)) == Real(-least));
        // 1 + x rounds this x to epsilon in every type, while the short dyadic
        // references are exact there in the wide types. The result differs from
        // x by x^2/2, less than one unit.
        const Real lossy = epsilon * Real(4) / Real(3);
        MAHOQC_CHECK(agree(function(lossy), lossy, function_units));
        MAHOQC_CHECK(agree(function(Real(-lossy)), Real(-lossy), function_units));
        const Real nan_result = function(not_a_number);
        MAHOQC_CHECK(nan_result != nan_result);
    };
    near_zero([](const Real& x) { return math::expm1(x); });
    near_zero([](const Real& x) { return math::log1p(x); });

    // One below the logarithm of the largest number the exponential is finite
    // and the 1 is far below its roundoff; one above, it overflows.
    const Real top = math::log(largest);
    const Real below = top - one;
    MAHOQC_CHECK(math::is_finite(math::expm1(below)));
    MAHOQC_CHECK(agree(math::expm1(below), math::exp(below), function_units));
    MAHOQC_CHECK(math::expm1(Real(top + one)) == infinite);
    MAHOQC_CHECK(math::expm1(largest) == infinite);
    MAHOQC_CHECK(math::expm1(infinite) == infinite);
    // exp(-2p) is far below half a unit of 1 for the precision p.
    const Real saturated =
        math::expm1(math::from_integer<Real>(-2 * scalar_traits<Real>::precision()));
    MAHOQC_CHECK(agree(saturated, minus_one, function_units));
    MAHOQC_CHECK(saturated >= minus_one);
    MAHOQC_CHECK(math::expm1(Real(-largest)) == minus_one);
    MAHOQC_CHECK(math::expm1(Real(-infinite)) == minus_one);

    // The neighbors of -1 are -1 + epsilon/2 and -1 - epsilon.
    const Real inside = math::adjacent(minus_one, true);
    MAHOQC_CHECK(Real(one + inside) == Real(epsilon / Real(2)));
    MAHOQC_CHECK(agree(math::log1p(inside), math::log(Real(epsilon / Real(2))), function_units));
    MAHOQC_CHECK(math::log1p(minus_one) == Real(-infinite));
    for (const Real& outside :
         {math::adjacent(minus_one, false), Real(-2), Real(-largest), Real(-infinite)}) {
        const Real undefined = math::log1p(outside);
        MAHOQC_CHECK(undefined != undefined);
    }
    // ln(1 + x) - ln x is below 1/x.
    MAHOQC_CHECK(agree(math::log1p(largest), top, function_units));
    MAHOQC_CHECK(math::log1p(infinite) == infinite);
}

template <RealScalar Real> void test_integer_power() {
    const Real one = Real(1);
    const Real third = one / Real(3);

    MAHOQC_CHECK(math::integer_power(third, Index{0}) == one);
    MAHOQC_CHECK(math::integer_power(Real(0), Index{0}) == one);
    MAHOQC_CHECK(math::integer_power(third, Index{1}) == third);
    MAHOQC_CHECK(math::integer_power(Real(2), Index{10}) == Real(1024));
    MAHOQC_CHECK(math::integer_power(Real(-2), Index{3}) == Real(-8));
    MAHOQC_CHECK(math::integer_power(Real(2), Index{-2}) == one / Real(4));

    // The documented sequence of multiplications: for n = 5 = 101 in binary,
    // square, square, multiply.
    const Real square = third * third;
    const Real fourth = square * square;
    const Real fifth = fourth * third;
    MAHOQC_CHECK(math::integer_power(third, Index{5}) == fifth);
    // For n = 6 = 110: square, multiply, square.
    const Real cube = square * third;
    const Real sixth = cube * cube;
    MAHOQC_CHECK(math::integer_power(third, Index{6}) == sixth);
    MAHOQC_CHECK(math::integer_power(third, Index{-5}) == one / fifth);

    // The most negative exponent has no positive counterpart.
    MAHOQC_CHECK(math::integer_power(one, std::numeric_limits<Index>::min()) == one);
    MAHOQC_CHECK(math::integer_power(Real(-1), std::numeric_limits<Index>::max()) == Real(-1));
}

template <RealScalar Real> void test_from_integer() {
    const long precision = scalar_traits<Real>::precision();

    MAHOQC_CHECK(math::from_integer<Real>(0) == Real(0));
    MAHOQC_CHECK(math::from_integer<Real>(-7) == Real(-7));
    MAHOQC_CHECK(math::from_integer<Real>(16777216) == Real(16777216));
    // A power of two has one significant bit and is exact in every type.
    const std::int64_t large_power = std::int64_t{1} << 62;
    MAHOQC_CHECK(math::from_integer<Real>(large_power) == math::integer_power(Real(2), Index{62}));
    MAHOQC_CHECK(math::from_integer<Real>(std::numeric_limits<std::int64_t>::min()) ==
                 Real(-math::integer_power(Real(2), Index{63})));

    if (precision < 63) {
        // 2^p is exact; 2^p + 1 needs p + 1 bits.
        const std::int64_t limit = std::int64_t{1} << precision;
        MAHOQC_CHECK(math::from_integer<Real>(limit) ==
                     math::integer_power(Real(2), Index{precision}));
        MAHOQC_CHECK(math::from_integer<Real>(limit - 1) ==
                     math::integer_power(Real(2), Index{precision}) - Real(1));
        MAHOQC_CHECK_THROWS(math::from_integer<Real>(limit + 1), ErrorKind::numerical_failure);
        MAHOQC_CHECK_THROWS(math::from_integer<Real>(-limit - 1), ErrorKind::numerical_failure);
        MAHOQC_CHECK_THROWS(math::from_integer<Real>(std::numeric_limits<std::int64_t>::max()),
                            ErrorKind::numerical_failure);
    } else {
        const Real largest_integer =
            math::from_integer<Real>(std::numeric_limits<std::int64_t>::max());
        MAHOQC_CHECK(largest_integer == math::integer_power(Real(2), Index{63}) - Real(1));
    }
}

// The elementary functions against reference values that mpmath computed; see
// reference_values.hpp. The reference is parsed with correct rounding, so it
// is the true value to within half a unit.
//
// Floating-point comparison tolerance: 16 units for the functions of the C
// library, as above. The functions of MPFR are correctly rounded, so the mpfr
// type must reproduce the correctly rounded reference exactly.
template <RealScalar Real>
bool matches_reference(bool exact, const Real& value, std::string_view text) {
    const Real expected = mahoqc::parse_decimal<Real>(text);
    return exact ? (value == expected) : agree(value, expected, function_units);
}

template <RealScalar Real> void test_against_reference_values() {
    namespace reference = mahoqc::test::reference;
    const bool exact = scalar_traits<Real>::name == "mpfr";
    const Real one = Real(1);
    for (std::size_t index = 0; index < reference::arguments.size(); ++index) {
        const Real x = Real(reference::arguments[index][0]) / Real(reference::arguments[index][1]);
        // sqrt is correctly rounded for every type.
        MAHOQC_CHECK(math::sqrt(x) == mahoqc::parse_decimal<Real>(reference::sqrt[index]));
        MAHOQC_CHECK(matches_reference(exact, math::exp(x), reference::exp[index]));
        MAHOQC_CHECK(matches_reference(exact, math::log(x), reference::log[index]));
        MAHOQC_CHECK(matches_reference(exact, math::sin(x), reference::sin[index]));
        MAHOQC_CHECK(matches_reference(exact, math::cos(x), reference::cos[index]));
        MAHOQC_CHECK(
            matches_reference(exact, math::atan2(x, one), reference::atan2_with_one[index]));
        MAHOQC_CHECK(matches_reference(exact, math::erf(x), reference::erf[index]));
        MAHOQC_CHECK(matches_reference(exact, math::erfc(x), reference::erfc[index]));
    }
    // The comparison is relative to the value, so a small result must keep all
    // its digits. The function is odd, exactly in every type used here.
    for (std::size_t index = 0; index < reference::asinh_arguments.size(); ++index) {
        const Real scale =
            math::integer_power(Real(2), Index{reference::asinh_arguments[index][1]});
        const Real x = Real(reference::asinh_arguments[index][0]) * scale;
        const Real negative = math::asinh(Real(-x));
        MAHOQC_CHECK(matches_reference(exact, math::asinh(x), reference::asinh[index]));
        MAHOQC_CHECK(matches_reference(exact, Real(-negative), reference::asinh[index]));
    }
    // At a tiny argument the reference is tiny as well and the bound is a
    // multiple of it, so neither a zero nor a lost digit passes.
    const auto exact_argument = [](const std::array<int, 2>& pair) -> Real {
        return Real(pair[0]) * math::integer_power(Real(2), Index{pair[1]});
    };
    for (std::size_t index = 0; index < reference::expm1_arguments.size(); ++index) {
        const Real x = exact_argument(reference::expm1_arguments[index]);
        MAHOQC_CHECK(matches_reference(exact, math::expm1(x), reference::expm1[index]));
    }
    for (std::size_t index = 0; index < reference::log1p_arguments.size(); ++index) {
        const Real x = exact_argument(reference::log1p_arguments[index]);
        MAHOQC_CHECK(matches_reference(exact, math::log1p(x), reference::log1p[index]));
    }
    // pi is rounded to nearest in every type.
    MAHOQC_CHECK(math::pi<Real>() == mahoqc::parse_decimal<Real>(reference::pi));
}

// Conversion from From to To, for every pair of enabled real types.
template <RealScalar From, RealScalar To> void test_conversion_pair() {
    const long from_precision = scalar_traits<From>::precision();
    const long to_precision = scalar_traits<To>::precision();
    const From third = From(1) / From(3);

    MAHOQC_CHECK(math::convert<To>(From(1)) == To(1));
    MAHOQC_CHECK(math::convert<To>(From(-3)) == To(-3));
    MAHOQC_CHECK(math::convert<To>(From(0)) == To(0));

    // An infinity and a NaN are passed on, not reported.
    const From infinite = scalar_traits<From>::largest() * From(2);
    const To converted_infinite = math::convert<To>(infinite);
    MAHOQC_CHECK(!math::is_finite(converted_infinite));
    MAHOQC_CHECK(converted_infinite > To(0));
    const From not_a_number = infinite - infinite;
    const To converted_not_a_number = math::convert<To>(not_a_number);
    MAHOQC_CHECK(converted_not_a_number != converted_not_a_number);

    if (to_precision >= from_precision) {
        // Widening is exact, so converting back returns the value.
        const From values[] = {third, From(-third), scalar_traits<From>::largest(),
                               scalar_traits<From>::smallest_normal(),
                               scalar_traits<From>::epsilon()};
        for (const From& value : values) {
            const To widened = math::convert<To>(value);
            MAHOQC_CHECK(math::is_finite(widened));
            MAHOQC_CHECK(math::convert<From>(widened) == value);
        }
        // The widened third is the third of From, not of To.
        if (to_precision > from_precision) {
            const To wide_third = To(1) / To(3);
            MAHOQC_CHECK(math::convert<To>(third) != wide_third);
        }
    } else {
        // Narrowing rounds to nearest.
        MAHOQC_CHECK(math::convert<To>(third) == To(1) / To(3));
        MAHOQC_CHECK(math::convert<To>(From(-third)) == To(-1) / To(3));
        MAHOQC_CHECK(math::convert<To>(math::pi<From>()) == math::pi<To>());
        // Halfway between 1 and the next number of To: ties go to the even
        // significand, which is 1; anything above the midpoint goes up.
        const From to_epsilon = math::convert<From>(scalar_traits<To>::epsilon());
        const From midpoint = From(1) + to_epsilon / From(2);
        MAHOQC_CHECK(math::convert<To>(midpoint) == To(1));
        const From above_midpoint = midpoint + scalar_traits<From>::epsilon();
        MAHOQC_CHECK(math::convert<To>(above_midpoint) == To(1) + scalar_traits<To>::epsilon());

        // The range of every narrower type is smaller at both ends.
        MAHOQC_CHECK_THROWS(math::convert<To>(scalar_traits<From>::largest()),
                            ErrorKind::numerical_failure);
        MAHOQC_CHECK_THROWS(math::convert<To>(From(-scalar_traits<From>::largest())),
                            ErrorKind::numerical_failure);
        MAHOQC_CHECK(math::convert<To>(scalar_traits<From>::smallest_normal()) == To(0));
        // The largest value of To converts exactly in both directions.
        const From to_largest = math::convert<From>(scalar_traits<To>::largest());
        MAHOQC_CHECK(math::convert<To>(to_largest) == scalar_traits<To>::largest());
        // A subnormal result is returned: half the smallest normal number of To.
        const From half_smallest =
            math::convert<From>(scalar_traits<To>::smallest_normal()) / From(2);
        const To subnormal = math::convert<To>(half_smallest);
        MAHOQC_CHECK(subnormal > To(0));
        MAHOQC_CHECK(subnormal + subnormal == scalar_traits<To>::smallest_normal());
    }
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::establish_numerical_context();
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_exact_functions<Real>();
            test_elementary_functions<Real>();
            test_inverse_hyperbolic_sine<Real>();
            test_shifted_exponential_and_logarithm<Real>();
            test_integer_power<Real>();
            test_from_integer<Real>();
            test_against_reference_values<Real>();
        });
        mahoqc::test::for_each_real_type([]<typename From>(std::type_identity<From>) {
            mahoqc::test::for_each_real_type(
                []<typename To>(std::type_identity<To>) { test_conversion_pair<From, To>(); });
        });
    });
}
