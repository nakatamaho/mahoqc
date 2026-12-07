#include "test_support.hpp"

#include "mahoqc/core/decimal.hpp"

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
    // multiplication, and gives -e^2 exactly when it is fused. This checks
    // both that math::fma fuses and that the compiler does not.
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

// Conversion between real types, and the elementary functions of each type
// against those of the widest enabled type, which is an independent
// implementation.
template <RealScalar Real, RealScalar Wide> void test_against_wider_type() {
    const Real one = Real(1);
    const Real third = one / Real(3);

    // Widening is exact, so narrowing the widened value returns it.
    const Wide widened = math::convert<Wide>(third);
    MAHOQC_CHECK(math::convert<Real>(widened) == third);
    MAHOQC_CHECK(math::convert<Wide>(one) == Wide(1));
    // Narrowing rounds to nearest: one third in Wide becomes one third in Real.
    const Wide wide_third = Wide(1) / Wide(3);
    MAHOQC_CHECK(math::convert<Real>(wide_third) == third);

    if (scalar_traits<Real>::precision() < scalar_traits<Wide>::precision()) {
        const Wide wide_largest = scalar_traits<Wide>::largest();
        MAHOQC_CHECK_THROWS(math::convert<Real>(wide_largest), ErrorKind::numerical_failure);
        MAHOQC_CHECK(math::convert<Real>(math::pi<Wide>()) == math::pi<Real>());
    }

    const Real arguments[] = {third, one, Real(Real(5) / Real(2)), Real(-third),
                              Real(Real(7) / Real(4))};
    for (const Real& x : arguments) {
        const Wide wide_x = math::convert<Wide>(x);
        MAHOQC_CHECK(agree(math::exp(x), math::convert<Real>(math::exp(wide_x)), function_units));
        MAHOQC_CHECK(agree(math::sin(x), math::convert<Real>(math::sin(wide_x)), function_units));
        MAHOQC_CHECK(agree(math::cos(x), math::convert<Real>(math::cos(wide_x)), function_units));
        MAHOQC_CHECK(agree(math::erf(x), math::convert<Real>(math::erf(wide_x)), function_units));
        MAHOQC_CHECK(agree(math::erfc(x), math::convert<Real>(math::erfc(wide_x)), function_units));
        MAHOQC_CHECK(agree(math::atan2(x, one), math::convert<Real>(math::atan2(wide_x, Wide(1))),
                           function_units));
        if (x > Real(0)) {
            MAHOQC_CHECK(
                agree(math::log(x), math::convert<Real>(math::log(wide_x)), function_units));
            MAHOQC_CHECK(math::sqrt(x) == math::convert<Real>(math::sqrt(wide_x)));
        }
    }
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::establish_numerical_context();
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_exact_functions<Real>();
            test_elementary_functions<Real>();
            test_integer_power<Real>();
            test_from_integer<Real>();
#if defined(MAHOQC_ENABLE_MPFR)
            test_against_wider_type<Real, mahoqc::MultiPrecision>();
#elif defined(MAHOQC_ENABLE_BINARY128)
            test_against_wider_type<Real, mahoqc::Binary128>();
#else
            test_against_wider_type<Real, mahoqc::Binary64>();
#endif
        });
    });
}
