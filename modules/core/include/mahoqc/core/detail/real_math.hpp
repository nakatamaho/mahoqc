#ifndef MAHOQC_CORE_DETAIL_REAL_MATH_HPP
#define MAHOQC_CORE_DETAIL_REAL_MATH_HPP

// The implementation of mahoqc::math for each supported real type. This file
// is exempt from the rules for templated code, because it is where the rules
// are implemented; include "mahoqc/core/math.hpp" instead of this file.
//
// Accuracy: for binary32, binary64, and binary128 the elementary functions are
// those of the C library and are not correctly rounded. For mpfr they are
// correctly rounded. abs, sqrt, fma, floor, and ceil are exact or correctly
// rounded for every type. asinh is defined for every real argument and is odd:
// it keeps the sign of a zero and of an infinity, a NaN gives a NaN, and a
// finite argument, however large or small, gives a finite result with the
// accuracy stated above and no further guarantee. expm1 and log1p have the same
// accuracy, also near zero; they keep the sign of a zero, and a NaN gives a NaN.
// expm1 is -1 at minus infinity and overflows to infinity. log1p is minus
// infinity at -1 and a NaN below -1.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <cmath>
#include <concepts>
#include <numbers>
#include <string>
#include <type_traits>

#if defined(MAHOQC_ENABLE_BINARY128)
#include <math.h>
#endif

namespace mahoqc::math::detail {

template <typename Type>
concept RealType = requires { requires !scalar_traits<Type>::is_complex; };

template <typename Type>
concept IeeeReal = std::same_as<Type, Binary32> || std::same_as<Type, Binary64>
#if defined(MAHOQC_ENABLE_BINARY128)
                   || std::same_as<Type, Binary128>
#endif
    ;

#define MAHOQC_DETAIL_UNARY(function, Type, implementation)                                        \
    inline Type function(const Type& x) { return implementation(x); }
#define MAHOQC_DETAIL_BINARY(function, Type, implementation)                                       \
    inline Type function(const Type& x, const Type& y) { return implementation(x, y); }
#define MAHOQC_DETAIL_TERNARY(function, Type, implementation)                                      \
    inline Type function(const Type& x, const Type& y, const Type& z) {                            \
        return implementation(x, y, z);                                                            \
    }

MAHOQC_DETAIL_UNARY(abs, Binary32, std::fabs)
MAHOQC_DETAIL_UNARY(sqrt, Binary32, std::sqrt)
MAHOQC_DETAIL_TERNARY(fma, Binary32, std::fma)
MAHOQC_DETAIL_UNARY(floor, Binary32, std::floor)
MAHOQC_DETAIL_UNARY(ceil, Binary32, std::ceil)
MAHOQC_DETAIL_UNARY(exp, Binary32, std::exp)
MAHOQC_DETAIL_UNARY(expm1, Binary32, std::expm1)
MAHOQC_DETAIL_UNARY(log, Binary32, std::log)
MAHOQC_DETAIL_UNARY(log1p, Binary32, std::log1p)
MAHOQC_DETAIL_UNARY(asinh, Binary32, std::asinh)
MAHOQC_DETAIL_UNARY(sin, Binary32, std::sin)
MAHOQC_DETAIL_UNARY(cos, Binary32, std::cos)
MAHOQC_DETAIL_BINARY(atan2, Binary32, std::atan2)
MAHOQC_DETAIL_UNARY(erf, Binary32, std::erf)
MAHOQC_DETAIL_UNARY(erfc, Binary32, std::erfc)
inline bool is_finite(const Binary32& x) { return std::isfinite(x); }
inline Binary32 pi(std::type_identity<Binary32>) { return std::numbers::pi_v<Binary32>; }

MAHOQC_DETAIL_UNARY(abs, Binary64, std::fabs)
MAHOQC_DETAIL_UNARY(sqrt, Binary64, std::sqrt)
MAHOQC_DETAIL_TERNARY(fma, Binary64, std::fma)
MAHOQC_DETAIL_UNARY(floor, Binary64, std::floor)
MAHOQC_DETAIL_UNARY(ceil, Binary64, std::ceil)
MAHOQC_DETAIL_UNARY(exp, Binary64, std::exp)
MAHOQC_DETAIL_UNARY(expm1, Binary64, std::expm1)
MAHOQC_DETAIL_UNARY(log, Binary64, std::log)
MAHOQC_DETAIL_UNARY(log1p, Binary64, std::log1p)
MAHOQC_DETAIL_UNARY(asinh, Binary64, std::asinh)
MAHOQC_DETAIL_UNARY(sin, Binary64, std::sin)
MAHOQC_DETAIL_UNARY(cos, Binary64, std::cos)
MAHOQC_DETAIL_BINARY(atan2, Binary64, std::atan2)
MAHOQC_DETAIL_UNARY(erf, Binary64, std::erf)
MAHOQC_DETAIL_UNARY(erfc, Binary64, std::erfc)
inline bool is_finite(const Binary64& x) { return std::isfinite(x); }
inline Binary64 pi(std::type_identity<Binary64>) { return std::numbers::pi_v<Binary64>; }

#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_DETAIL_UNARY(abs, Binary128, ::fabsf128)
MAHOQC_DETAIL_UNARY(sqrt, Binary128, ::sqrtf128)
MAHOQC_DETAIL_TERNARY(fma, Binary128, ::fmaf128)
MAHOQC_DETAIL_UNARY(floor, Binary128, ::floorf128)
MAHOQC_DETAIL_UNARY(ceil, Binary128, ::ceilf128)
MAHOQC_DETAIL_UNARY(exp, Binary128, ::expf128)
MAHOQC_DETAIL_UNARY(expm1, Binary128, ::expm1f128)
MAHOQC_DETAIL_UNARY(log, Binary128, ::logf128)
MAHOQC_DETAIL_UNARY(log1p, Binary128, ::log1pf128)
MAHOQC_DETAIL_UNARY(asinh, Binary128, ::asinhf128)
MAHOQC_DETAIL_UNARY(sin, Binary128, ::sinf128)
MAHOQC_DETAIL_UNARY(cos, Binary128, ::cosf128)
MAHOQC_DETAIL_BINARY(atan2, Binary128, ::atan2f128)
MAHOQC_DETAIL_UNARY(erf, Binary128, ::erff128)
MAHOQC_DETAIL_UNARY(erfc, Binary128, ::erfcf128)
inline bool is_finite(const Binary128& x) { return __builtin_isfinite(x); }
// Defined in src/math.cpp.
Binary128 pi(std::type_identity<Binary128>);
#endif

#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_DETAIL_UNARY(abs, MultiPrecision, mpfrxx::abs)
MAHOQC_DETAIL_UNARY(sqrt, MultiPrecision, mpfrxx::sqrt)
MAHOQC_DETAIL_TERNARY(fma, MultiPrecision, mpfrxx::fma)
MAHOQC_DETAIL_UNARY(floor, MultiPrecision, mpfrxx::floor)
MAHOQC_DETAIL_UNARY(ceil, MultiPrecision, mpfrxx::ceil)
MAHOQC_DETAIL_UNARY(exp, MultiPrecision, mpfrxx::exp)
MAHOQC_DETAIL_UNARY(expm1, MultiPrecision, mpfrxx::expm1)
MAHOQC_DETAIL_UNARY(log, MultiPrecision, mpfrxx::log)
MAHOQC_DETAIL_UNARY(log1p, MultiPrecision, mpfrxx::log1p)
MAHOQC_DETAIL_UNARY(asinh, MultiPrecision, mpfrxx::asinh)
MAHOQC_DETAIL_UNARY(sin, MultiPrecision, mpfrxx::sin)
MAHOQC_DETAIL_UNARY(cos, MultiPrecision, mpfrxx::cos)
MAHOQC_DETAIL_BINARY(atan2, MultiPrecision, mpfrxx::atan2)
MAHOQC_DETAIL_UNARY(erf, MultiPrecision, mpfrxx::erf)
MAHOQC_DETAIL_UNARY(erfc, MultiPrecision, mpfrxx::erfc)
inline bool is_finite(const MultiPrecision& x) { return mpfr_number_p(x.get_mpfr_t()) != 0; }
// Defined in src/math.cpp.
MultiPrecision pi(std::type_identity<MultiPrecision>);
#endif

#undef MAHOQC_DETAIL_UNARY
#undef MAHOQC_DETAIL_BINARY
#undef MAHOQC_DETAIL_TERNARY

// Conversion between real types, rounded to nearest.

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

// Throws unless the calling thread has established the numerical context and
// `value` has the precision of the process.
inline void require_process_precision(const MultiPrecision& value) {
    if (value.precision() != process_mpfr_precision_bits()) {
        throw Error(ErrorKind::internal_error,
                    "An mpfr value of " + std::to_string(value.precision()) +
                        " bits does not have the precision of the process");
    }
}

inline MultiPrecision convert(const MultiPrecision& value, std::type_identity<MultiPrecision>) {
    require_process_precision(value);
    return value;
}

// Exact: the precision of the mpfr type is at least 256 bits.
inline MultiPrecision convert(const Binary64& value, std::type_identity<MultiPrecision>) {
    MultiPrecision result(value);
    require_process_precision(result);
    return result;
}

inline MultiPrecision convert(const Binary32& value, std::type_identity<MultiPrecision>) {
    return convert(static_cast<Binary64>(value), std::type_identity<MultiPrecision>{});
}

inline Binary32 convert(const MultiPrecision& value, std::type_identity<Binary32>) {
    require_process_precision(value);
    const Binary32 result = mpfr_get_flt(value.get_mpfr_t(), MPFR_RNDN);
    if (!is_finite(result) && is_finite(value)) {
        throw_conversion_overflow<Binary32, MultiPrecision>();
    }
    return result;
}

inline Binary64 convert(const MultiPrecision& value, std::type_identity<Binary64>) {
    require_process_precision(value);
    const Binary64 result = mpfr_get_d(value.get_mpfr_t(), MPFR_RNDN);
    if (!is_finite(result) && is_finite(value)) {
        throw_conversion_overflow<Binary64, MultiPrecision>();
    }
    return result;
}

#if defined(MAHOQC_ENABLE_BINARY128)
inline MultiPrecision convert(const Binary128& value, std::type_identity<MultiPrecision>) {
    MultiPrecision result;
    require_process_precision(result);
    mpfr_set_float128(result.get_mpfr_t(), value, MPFR_RNDN);
    return result;
}

inline Binary128 convert(const MultiPrecision& value, std::type_identity<Binary128>) {
    require_process_precision(value);
    const Binary128 result = mpfr_get_float128(value.get_mpfr_t(), MPFR_RNDN);
    if (!is_finite(result) && is_finite(value)) {
        throw_conversion_overflow<Binary128, MultiPrecision>();
    }
    return result;
}
#endif

#endif

template <IeeeReal R> R adjacent(R x, bool upward) {
    const R direction = upward ? R(INFINITY) : -R(INFINITY);
#if defined(MAHOQC_ENABLE_BINARY128)
    if constexpr (std::same_as<R, Binary128>)
        return ::nextafterf128(x, direction);
    else
#endif
        return std::nextafter(x, direction);
}
#if defined(MAHOQC_ENABLE_MPFR)
inline MultiPrecision adjacent(MultiPrecision x, bool upward) {
    if (upward)
        mpfr_nextabove(x.get_mpfr_t());
    else
        mpfr_nextbelow(x.get_mpfr_t());
    return x;
}
#endif

} // namespace mahoqc::math::detail

#endif
