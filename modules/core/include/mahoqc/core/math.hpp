#ifndef MAHOQC_CORE_MATH_HPP
#define MAHOQC_CORE_MATH_HPP

// Mathematical functions at the working precision.
// See docs/design/scalar-types.md, "Requirements on a real type" and
// "Rules for templated code".
//
// Every function is a template that deduces the real type from its arguments.
// All arguments of a call must therefore have exactly the same real type: an
// integer, a value of another real type, or an expression object of
// gmpfrxx_mkII is rejected at compile time. Write Real(a * b) to pass the
// result of an expression.
//
// The accuracy of each function is stated in detail/real_math.hpp.

#include "mahoqc/core/detail/real_math.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <bit>
#include <concepts>
#include <cstdint>
#include <string>
#include <type_traits>

namespace mahoqc::math {

#define MAHOQC_DETAIL_FORWARD_UNARY(function)                                                      \
    template <detail::RealType Real> Real function(const Real& x) { return detail::function(x); }

// The absolute value.
MAHOQC_DETAIL_FORWARD_UNARY(abs)
// The square root.
MAHOQC_DETAIL_FORWARD_UNARY(sqrt)
// The nearest integers below and above.
MAHOQC_DETAIL_FORWARD_UNARY(floor)
MAHOQC_DETAIL_FORWARD_UNARY(ceil)
// The exponential and the natural logarithm.
MAHOQC_DETAIL_FORWARD_UNARY(exp)
MAHOQC_DETAIL_FORWARD_UNARY(log)
// exp(x) - 1 and, for x >= -1, log(1 + x), accurate also near zero.
MAHOQC_DETAIL_FORWARD_UNARY(expm1)
MAHOQC_DETAIL_FORWARD_UNARY(log1p)
// The inverse hyperbolic sine, odd and defined for every real argument.
MAHOQC_DETAIL_FORWARD_UNARY(asinh)
// Sine and cosine of an angle in radians.
MAHOQC_DETAIL_FORWARD_UNARY(sin)
MAHOQC_DETAIL_FORWARD_UNARY(cos)
// The error function and its complement 1 - erf(x).
MAHOQC_DETAIL_FORWARD_UNARY(erf)
MAHOQC_DETAIL_FORWARD_UNARY(erfc)

#undef MAHOQC_DETAIL_FORWARD_UNARY

// x * y + z with a single rounding. This is the only place a fused
// multiply-add arises; the build disables contraction by the compiler.
template <detail::RealType Real> Real fma(const Real& x, const Real& y, const Real& z) {
    return detail::fma(x, y, z);
}

// The angle of the point (x, y), in [-pi, pi].
template <detail::RealType Real> Real atan2(const Real& y, const Real& x) {
    return detail::atan2(y, x);
}

// One representable step toward positive (upward) or negative infinity.
template <detail::RealType Real> Real adjacent(const Real& x, bool upward) {
    return detail::adjacent(x, upward);
}

// Whether x is neither an infinity nor a NaN.
template <detail::RealType Real> bool is_finite(const Real& x) { return detail::is_finite(x); }

// The smaller and the larger of two values. When the values compare equal, or
// one of them is a NaN, the first argument is returned.
template <detail::RealType Real> Real min(const Real& x, const Real& y) { return (y < x) ? y : x; }

template <detail::RealType Real> Real max(const Real& x, const Real& y) { return (x < y) ? y : x; }

// The constant pi, rounded to nearest at the working precision.
template <detail::RealType Real> Real pi() { return detail::pi(std::type_identity<Real>{}); }

// The integer n as a value of Real. Throws an Error of kind numerical_failure
// when n is not representable exactly.
template <detail::RealType Real> Real from_integer(std::int64_t n) {
    const std::uint64_t magnitude = (n < 0) ? (std::uint64_t{0} - static_cast<std::uint64_t>(n))
                                            : static_cast<std::uint64_t>(n);
    if (magnitude != 0) {
        const long significant_bits =
            static_cast<long>(std::bit_width(magnitude)) - std::countr_zero(magnitude);
        if (significant_bits > scalar_traits<Real>::precision()) {
            throw Error(ErrorKind::numerical_failure, "The integer " + std::to_string(n) +
                                                          " is not representable exactly in " +
                                                          std::string(scalar_traits<Real>::name));
        }
    }
    return static_cast<Real>(n);
}

// x to the power n by left-to-right binary exponentiation, followed by one
// division when n is negative. The sequence of multiplications depends on n
// only, so the rounding is the same function of the arithmetic for every type.
//
// integer_power(x, 0) is 1 for every x, including zero. For negative n the
// positive power is formed first; when it overflows, the result is zero even
// if the true value is representable, and when it underflows to zero, the
// result is an infinity. The exponent must have the type Index.
template <detail::RealType Real> Real integer_power(const Real& x, Index n) {
    const std::uint64_t magnitude = (n < 0) ? (std::uint64_t{0} - static_cast<std::uint64_t>(n))
                                            : static_cast<std::uint64_t>(n);
    Real result = Real(1);
    for (int bit = std::bit_width(magnitude) - 1; bit >= 0; --bit) {
        result = result * result;
        if (((magnitude >> bit) & std::uint64_t{1}) != 0) {
            result = result * x;
        }
    }
    if (n < 0) {
        result = Real(1) / result;
    }
    return result;
}

// An exponent of another integer type would be converted silently, and an
// unsigned one could become negative.
template <detail::RealType Real, typename Exponent>
    requires(!std::same_as<Exponent, Index>)
Real integer_power(const Real& x, Exponent n) = delete;

// The value converted to the real type To, rounded to nearest. This is the
// only way templated code changes the precision of a value.
//
// Rounding to nearest includes the cases at the bottom of the range: a value
// too small for To becomes a subnormal number or zero. An infinity or a NaN is
// passed on unchanged. Throws an Error of kind numerical_failure when a finite
// value exceeds the range of To.
template <detail::RealType To, detail::RealType From> To convert(const From& value) {
    return detail::convert(value, std::type_identity<To>{});
}

} // namespace mahoqc::math

#endif
