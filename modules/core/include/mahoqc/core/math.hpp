#ifndef MAHOQC_CORE_MATH_HPP
#define MAHOQC_CORE_MATH_HPP

// mahoqc-scalar-rules: exempt (this file implements mahoqc::math for each real type)
//
// Mathematical functions at the working precision.
// See docs/design/scalar-types.md, "Requirements on a real type" and
// "Rules for templated code".
//
// Each function is an overload set with one overload per supported real type.
// An argument of any other type, such as an integer, does not select an
// overload silently: the call is ambiguous and does not compile.
//
// Accuracy: for binary32, binary64, and binary128 the elementary functions are
// those of the C library and are not correctly rounded. For mpfr they are
// correctly rounded. abs, sqrt, fma, floor, and ceil are exact or correctly
// rounded for every type.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <string>
#include <type_traits>

#if defined(MAHOQC_ENABLE_BINARY128)
#include <math.h>
#endif

namespace mahoqc::math {

#define MAHOQC_DETAIL_UNARY(function, Type, implementation)                                        \
    inline Type function(const Type& x) { return implementation(x); }
#define MAHOQC_DETAIL_BINARY(function, Type, implementation)                                       \
    inline Type function(const Type& x, const Type& y) { return implementation(x, y); }
#define MAHOQC_DETAIL_TERNARY(function, Type, implementation)                                      \
    inline Type function(const Type& x, const Type& y, const Type& z) {                            \
        return implementation(x, y, z);                                                            \
    }

// abs(x): the absolute value.
// sqrt(x): the square root.
// fma(x, y, z): x * y + z with a single rounding.
// floor(x), ceil(x): the nearest integers below and above.
// exp(x), log(x): the exponential and the natural logarithm.
// sin(x), cos(x): x in radians.
// atan2(y, x): the angle of the point (x, y), in (-pi, pi].
// erf(x), erfc(x): the error function and its complement 1 - erf(x).

MAHOQC_DETAIL_UNARY(abs, Binary32, std::fabs)
MAHOQC_DETAIL_UNARY(sqrt, Binary32, std::sqrt)
MAHOQC_DETAIL_TERNARY(fma, Binary32, std::fma)
MAHOQC_DETAIL_UNARY(floor, Binary32, std::floor)
MAHOQC_DETAIL_UNARY(ceil, Binary32, std::ceil)
MAHOQC_DETAIL_UNARY(exp, Binary32, std::exp)
MAHOQC_DETAIL_UNARY(log, Binary32, std::log)
MAHOQC_DETAIL_UNARY(sin, Binary32, std::sin)
MAHOQC_DETAIL_UNARY(cos, Binary32, std::cos)
MAHOQC_DETAIL_BINARY(atan2, Binary32, std::atan2)
MAHOQC_DETAIL_UNARY(erf, Binary32, std::erf)
MAHOQC_DETAIL_UNARY(erfc, Binary32, std::erfc)
inline bool is_finite(const Binary32& x) { return std::isfinite(x); }

MAHOQC_DETAIL_UNARY(abs, Binary64, std::fabs)
MAHOQC_DETAIL_UNARY(sqrt, Binary64, std::sqrt)
MAHOQC_DETAIL_TERNARY(fma, Binary64, std::fma)
MAHOQC_DETAIL_UNARY(floor, Binary64, std::floor)
MAHOQC_DETAIL_UNARY(ceil, Binary64, std::ceil)
MAHOQC_DETAIL_UNARY(exp, Binary64, std::exp)
MAHOQC_DETAIL_UNARY(log, Binary64, std::log)
MAHOQC_DETAIL_UNARY(sin, Binary64, std::sin)
MAHOQC_DETAIL_UNARY(cos, Binary64, std::cos)
MAHOQC_DETAIL_BINARY(atan2, Binary64, std::atan2)
MAHOQC_DETAIL_UNARY(erf, Binary64, std::erf)
MAHOQC_DETAIL_UNARY(erfc, Binary64, std::erfc)
inline bool is_finite(const Binary64& x) { return std::isfinite(x); }

#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_DETAIL_UNARY(abs, Binary128, ::fabsf128)
MAHOQC_DETAIL_UNARY(sqrt, Binary128, ::sqrtf128)
MAHOQC_DETAIL_TERNARY(fma, Binary128, ::fmaf128)
MAHOQC_DETAIL_UNARY(floor, Binary128, ::floorf128)
MAHOQC_DETAIL_UNARY(ceil, Binary128, ::ceilf128)
MAHOQC_DETAIL_UNARY(exp, Binary128, ::expf128)
MAHOQC_DETAIL_UNARY(log, Binary128, ::logf128)
MAHOQC_DETAIL_UNARY(sin, Binary128, ::sinf128)
MAHOQC_DETAIL_UNARY(cos, Binary128, ::cosf128)
MAHOQC_DETAIL_BINARY(atan2, Binary128, ::atan2f128)
MAHOQC_DETAIL_UNARY(erf, Binary128, ::erff128)
MAHOQC_DETAIL_UNARY(erfc, Binary128, ::erfcf128)
inline bool is_finite(const Binary128& x) { return __builtin_isfinite(x); }
#endif

#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_DETAIL_UNARY(abs, MultiPrecision, mpfrxx::abs)
MAHOQC_DETAIL_UNARY(sqrt, MultiPrecision, mpfrxx::sqrt)
MAHOQC_DETAIL_TERNARY(fma, MultiPrecision, mpfrxx::fma)
MAHOQC_DETAIL_UNARY(floor, MultiPrecision, mpfrxx::floor)
MAHOQC_DETAIL_UNARY(ceil, MultiPrecision, mpfrxx::ceil)
MAHOQC_DETAIL_UNARY(exp, MultiPrecision, mpfrxx::exp)
MAHOQC_DETAIL_UNARY(log, MultiPrecision, mpfrxx::log)
MAHOQC_DETAIL_UNARY(sin, MultiPrecision, mpfrxx::sin)
MAHOQC_DETAIL_UNARY(cos, MultiPrecision, mpfrxx::cos)
MAHOQC_DETAIL_BINARY(atan2, MultiPrecision, mpfrxx::atan2)
MAHOQC_DETAIL_UNARY(erf, MultiPrecision, mpfrxx::erf)
MAHOQC_DETAIL_UNARY(erfc, MultiPrecision, mpfrxx::erfc)
inline bool is_finite(const MultiPrecision& x) { return mpfr_number_p(x.get_mpfr_t()) != 0; }
#endif

#undef MAHOQC_DETAIL_UNARY
#undef MAHOQC_DETAIL_BINARY
#undef MAHOQC_DETAIL_TERNARY

namespace detail {

template <typename Type>
concept RealType = requires { requires !scalar_traits<Type>::is_complex; };

template <typename Type>
concept IeeeReal = std::same_as<Type, Binary32> || std::same_as<Type, Binary64>
#if defined(MAHOQC_ENABLE_BINARY128)
                   || std::same_as<Type, Binary128>
#endif
    ;

} // namespace detail

// The smaller and the larger of two values. When the values compare equal, or
// one of them is a NaN, the first argument is returned.
template <detail::RealType Real> Real min(const Real& x, const Real& y) { return (y < x) ? y : x; }

template <detail::RealType Real> Real max(const Real& x, const Real& y) { return (x < y) ? y : x; }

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
// integer_power(x, 0) is 1 for every x, including zero.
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

// The constant pi, rounded to nearest at the working precision.
template <detail::RealType Real> Real pi() = delete;

template <> inline Binary32 pi<Binary32>() { return std::numbers::pi_v<Binary32>; }

template <> inline Binary64 pi<Binary64>() { return std::numbers::pi_v<Binary64>; }

#if defined(MAHOQC_ENABLE_BINARY128)
template <> Binary128 pi<Binary128>();
#endif

#if defined(MAHOQC_ENABLE_MPFR)
template <> MultiPrecision pi<MultiPrecision>();
#endif

namespace detail {

template <typename To, typename From> [[noreturn]] void throw_conversion_overflow() {
    throw Error(ErrorKind::numerical_failure, "A finite " + std::string(scalar_traits<From>::name) +
                                                  " value exceeds the range of " +
                                                  std::string(scalar_traits<To>::name));
}

template <IeeeReal To, IeeeReal From> To convert(const From& value, std::type_identity<To>) {
    const To result = static_cast<To>(value);
    if (!is_finite(result) && is_finite(value)) {
        throw_conversion_overflow<To, From>();
    }
    return result;
}

#if defined(MAHOQC_ENABLE_MPFR)
inline MultiPrecision convert(const MultiPrecision& value, std::type_identity<MultiPrecision>) {
    return value;
}

// Exact: the precision of the mpfr type is at least 256 bits.
inline MultiPrecision convert(const Binary32& value, std::type_identity<MultiPrecision>) {
    return MultiPrecision(static_cast<Binary64>(value));
}

inline MultiPrecision convert(const Binary64& value, std::type_identity<MultiPrecision>) {
    return MultiPrecision(value);
}

inline Binary32 convert(const MultiPrecision& value, std::type_identity<Binary32>) {
    const Binary32 result = mpfr_get_flt(value.get_mpfr_t(), MPFR_RNDN);
    if (!is_finite(result) && is_finite(value)) {
        throw_conversion_overflow<Binary32, MultiPrecision>();
    }
    return result;
}

inline Binary64 convert(const MultiPrecision& value, std::type_identity<Binary64>) {
    const Binary64 result = mpfr_get_d(value.get_mpfr_t(), MPFR_RNDN);
    if (!is_finite(result) && is_finite(value)) {
        throw_conversion_overflow<Binary64, MultiPrecision>();
    }
    return result;
}

#if defined(MAHOQC_ENABLE_BINARY128)
inline MultiPrecision convert(const Binary128& value, std::type_identity<MultiPrecision>) {
    MultiPrecision result;
    mpfr_set_float128(result.get_mpfr_t(), value, MPFR_RNDN);
    return result;
}

inline Binary128 convert(const MultiPrecision& value, std::type_identity<Binary128>) {
    const Binary128 result = mpfr_get_float128(value.get_mpfr_t(), MPFR_RNDN);
    if (!is_finite(result) && is_finite(value)) {
        throw_conversion_overflow<Binary128, MultiPrecision>();
    }
    return result;
}
#endif
#endif

} // namespace detail

// The value converted to the real type To, rounded to nearest. This is the
// only way templated code changes the precision of a value. Throws an Error of
// kind numerical_failure when a finite value exceeds the range of To.
template <detail::RealType To, detail::RealType From> To convert(const From& value) {
    return detail::convert(value, std::type_identity<To>{});
}

} // namespace mahoqc::math

#endif
