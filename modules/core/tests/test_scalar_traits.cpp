#include "test_support.hpp"

#include <type_traits>

namespace {

using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace math = mahoqc::math;

template <RealScalar Real> void test_traits() {
    const long precision = scalar_traits<Real>::precision();
    const Real one = Real(1);
    const Real epsilon = scalar_traits<Real>::epsilon();

    MAHOQC_CHECK(!scalar_traits<Real>::name.empty());
    MAHOQC_CHECK(precision >= 24);

    // Epsilon is 2^(1-p): the distance from 1 to the next larger number.
    MAHOQC_CHECK(epsilon == math::integer_power(Real(2), Index{1} - precision));
    const Real next = one + epsilon;
    MAHOQC_CHECK(next > one);
    // 1 + epsilon/2 is a tie between 1 and 1 + epsilon and rounds to the even
    // significand, which is 1.
    const Real half_step = one + epsilon / Real(2);
    MAHOQC_CHECK(half_step == one);

    const Real largest = scalar_traits<Real>::largest();
    MAHOQC_CHECK(math::is_finite(largest));
    const Real beyond = largest * Real(2);
    MAHOQC_CHECK(!math::is_finite(beyond));
    const Real largest_plus_one = largest + one;
    MAHOQC_CHECK(largest_plus_one == largest);
    // The largest value is (2 - epsilon) times a power of two whose double
    // overflows: its significand has every bit set.
    const Real leading_power = largest / (Real(2) - epsilon);
    MAHOQC_CHECK(leading_power * (Real(2) - epsilon) == largest);
    const Real doubled_power = leading_power * Real(2);
    MAHOQC_CHECK(!math::is_finite(doubled_power));
    MAHOQC_CHECK(math::floor(leading_power) == leading_power);

    const Real smallest = scalar_traits<Real>::smallest_normal();
    MAHOQC_CHECK(smallest > Real(0));
    MAHOQC_CHECK(smallest < epsilon);
    // A normal number keeps full precision: scaling it up and down is exact.
    const Real scaled = smallest * (one + epsilon);
    MAHOQC_CHECK(scaled / smallest == one + epsilon);
    // Half of it is not a normal number: it is subnormal and has lost one bit,
    // or, for a type without subnormal numbers, it is zero. Either way the
    // same scaling is no longer exact.
    const Real below_normal = smallest / Real(2);
    const Real scaled_below = below_normal * (one + epsilon);
    MAHOQC_CHECK(!(scaled_below / below_normal == one + epsilon));
    MAHOQC_CHECK(math::integer_power(Real(2), Index{-3}) > smallest);

    // The complex type shares the properties of its real type.
    using Complex = typename scalar_traits<Real>::complex_type;
    static_assert(scalar_traits<Complex>::is_complex);
    static_assert(!scalar_traits<Real>::is_complex);
    static_assert(std::is_same_v<typename scalar_traits<Complex>::real_type, Real>);
    static_assert(std::is_same_v<typename scalar_traits<Complex>::complex_type, Complex>);
    MAHOQC_CHECK(scalar_traits<Complex>::name == scalar_traits<Real>::name);
    MAHOQC_CHECK(scalar_traits<Complex>::precision() == precision);
    MAHOQC_CHECK(scalar_traits<Complex>::epsilon() == epsilon);
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::establish_numerical_context();
        mahoqc::test::for_each_real_type(
            []<typename Real>(std::type_identity<Real>) { test_traits<Real>(); });
        MAHOQC_CHECK(scalar_traits<mahoqc::Binary32>::name == "binary32");
        MAHOQC_CHECK(scalar_traits<mahoqc::Binary32>::precision() == 24);
        MAHOQC_CHECK(scalar_traits<mahoqc::Binary64>::name == "binary64");
        MAHOQC_CHECK(scalar_traits<mahoqc::Binary64>::precision() == 53);
#if defined(MAHOQC_ENABLE_BINARY128)
        MAHOQC_CHECK(scalar_traits<mahoqc::Binary128>::name == "binary128");
        MAHOQC_CHECK(scalar_traits<mahoqc::Binary128>::precision() == 113);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        MAHOQC_CHECK(scalar_traits<mahoqc::MultiPrecision>::name == "mpfr");
        MAHOQC_CHECK(scalar_traits<mahoqc::MultiPrecision>::precision() ==
                     mahoqc::default_mpfr_precision_bits);
#endif
    });
}
