#ifndef MAHOQC_CORE_REAL_TYPES_HPP
#define MAHOQC_CORE_REAL_TYPES_HPP

// The supported real types and their complex types.
// See docs/design/scalar-types.md, "Supported real types".
//
// This is the only header that spells the types. Other code uses the aliases
// below, and only at the places where a template is instantiated.

#include <complex>

#if defined(MAHOQC_ENABLE_BINARY128) && !defined(__GNUC__)
#error "The binary128 scalar type requires GCC"
#endif
#if defined(MAHOQC_ENABLE_BINARY128) && defined(__clang__)
#error "The binary128 scalar type requires GCC; Clang is not supported for it"
#endif

#if defined(MAHOQC_ENABLE_MPFR)
#if defined(MAHOQC_ENABLE_BINARY128) && !defined(MPFR_WANT_FLOAT128)
#error "MPFR_WANT_FLOAT128 must be defined by the build before <mpfr.h> is included"
#endif
#include <mpcxx_mkII.h>
#include <mpfrxx_mkII.h>
#if GMPXX_MKII_DEFAULT_CONTEXT_MODE != GMPXX_MKII_DEFAULT_CONTEXT_EXTERNAL_PROVIDER
#error "gmpfrxx_mkII must be used in external-provider mode; see docs/design/scalar-types.md"
#endif
#include <string_view>
// The version is pinned; see docs/design/architecture.md.
static_assert(std::string_view(GMPFRXX_MKII_VERSION) == "1.5.0",
              "MahoQC requires gmpfrxx_mkII 1.5.0, in MahoQC and in MPLAPACK");
#endif

namespace mahoqc {

using Binary32 = float;
using Binary64 = double;
using ComplexBinary32 = std::complex<float>;
using ComplexBinary64 = std::complex<double>;

#if defined(MAHOQC_ENABLE_BINARY128)
using Binary128 = _Float128;
using ComplexBinary128 = std::complex<_Float128>;
#endif

#if defined(MAHOQC_ENABLE_MPFR)
using MultiPrecision = mpfrxx::mpfr_class;
using ComplexMultiPrecision = mpfrxx::mpc_class;
#endif

} // namespace mahoqc

#endif
