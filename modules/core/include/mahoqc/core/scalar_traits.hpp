#ifndef MAHOQC_CORE_SCALAR_TRAITS_HPP
#define MAHOQC_CORE_SCALAR_TRAITS_HPP

// Properties of the scalar types. See docs/design/scalar-types.md,
// "Requirements on a real type".
//
// Templated code reads the properties of its scalar type here and never from
// std::numeric_limits. Precision and epsilon are functions because the
// precision of the `mpfr` type is fixed at run time.

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"

#include <limits>
#include <string_view>

#if defined(MAHOQC_ENABLE_BINARY128)
#include <math.h>
#endif

namespace mahoqc {

// Defined only for the supported scalar types.
//
//   real_type          the real type underneath the scalar type
//   complex_type       the complex type built on real_type
//   is_complex         whether the scalar type is complex_type
//   name               the name of real_type in input and output
//   precision()        the number of significand bits p of real_type
//   epsilon()          2^(1-p)
//   largest()          the largest finite value of real_type
//   smallest_normal()  the smallest positive normal value of real_type
template <typename Scalar> struct scalar_traits;

template <> struct scalar_traits<Binary32> {
    using real_type = Binary32;
    using complex_type = ComplexBinary32;
    static constexpr bool is_complex = false;
    static constexpr std::string_view name = "binary32";
    static long precision() noexcept { return std::numeric_limits<Binary32>::digits; }
    static Binary32 epsilon() noexcept { return std::numeric_limits<Binary32>::epsilon(); }
    static Binary32 largest() noexcept { return std::numeric_limits<Binary32>::max(); }
    static Binary32 smallest_normal() noexcept { return std::numeric_limits<Binary32>::min(); }
};

template <> struct scalar_traits<Binary64> {
    using real_type = Binary64;
    using complex_type = ComplexBinary64;
    static constexpr bool is_complex = false;
    static constexpr std::string_view name = "binary64";
    static long precision() noexcept { return std::numeric_limits<Binary64>::digits; }
    static Binary64 epsilon() noexcept { return std::numeric_limits<Binary64>::epsilon(); }
    static Binary64 largest() noexcept { return std::numeric_limits<Binary64>::max(); }
    static Binary64 smallest_normal() noexcept { return std::numeric_limits<Binary64>::min(); }
};

#if defined(MAHOQC_ENABLE_BINARY128)
// IEEE 754 binary128: p = 113, largest exponent 16383, smallest normal
// exponent -16382. The values are built with exact scalings.
template <> struct scalar_traits<Binary128> {
    using real_type = Binary128;
    using complex_type = ComplexBinary128;
    static constexpr bool is_complex = false;
    static constexpr std::string_view name = "binary128";
    static long precision() noexcept { return 113; }
    static Binary128 epsilon() noexcept { return ::ldexpf128(Binary128(1), -112); }
    static Binary128 largest() noexcept { return ::ldexpf128(Binary128(2) - epsilon(), 16383); }
    static Binary128 smallest_normal() noexcept { return ::ldexpf128(Binary128(1), -16382); }
};
#endif

#if defined(MAHOQC_ENABLE_MPFR)
// The precision is that of the process; see docs/design/runtime-model.md.
// MPFR has no subnormal numbers, so the smallest normal value is the smallest
// positive value of the exponent range.
template <> struct scalar_traits<MultiPrecision> {
    using real_type = MultiPrecision;
    using complex_type = ComplexMultiPrecision;
    static constexpr bool is_complex = false;
    static constexpr std::string_view name = "mpfr";
    static long precision() { return process_mpfr_precision_bits(); }
    static MultiPrecision epsilon() {
        MultiPrecision result;
        mpfr_set_ui_2exp(result.get_mpfr_t(), 1, static_cast<mpfr_exp_t>(1 - precision()),
                         MPFR_RNDN);
        return result;
    }
    static MultiPrecision largest() {
        MultiPrecision result;
        mpfr_set_inf(result.get_mpfr_t(), 1);
        mpfr_nextbelow(result.get_mpfr_t());
        return result;
    }
    static MultiPrecision smallest_normal() {
        MultiPrecision result;
        mpfr_set_zero(result.get_mpfr_t(), 1);
        mpfr_nextabove(result.get_mpfr_t());
        return result;
    }
};
#endif

namespace detail {

// The traits of the complex type built on Real.
template <typename Real> struct complex_scalar_traits {
    using real_type = Real;
    using complex_type = typename scalar_traits<Real>::complex_type;
    static constexpr bool is_complex = true;
    static constexpr std::string_view name = scalar_traits<Real>::name;
    static long precision() { return scalar_traits<Real>::precision(); }
    static Real epsilon() { return scalar_traits<Real>::epsilon(); }
    static Real largest() { return scalar_traits<Real>::largest(); }
    static Real smallest_normal() { return scalar_traits<Real>::smallest_normal(); }
};

} // namespace detail

template <> struct scalar_traits<ComplexBinary32> : detail::complex_scalar_traits<Binary32> {};
template <> struct scalar_traits<ComplexBinary64> : detail::complex_scalar_traits<Binary64> {};
#if defined(MAHOQC_ENABLE_BINARY128)
template <> struct scalar_traits<ComplexBinary128> : detail::complex_scalar_traits<Binary128> {};
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template <>
struct scalar_traits<ComplexMultiPrecision> : detail::complex_scalar_traits<MultiPrecision> {};
#endif

} // namespace mahoqc

#endif
