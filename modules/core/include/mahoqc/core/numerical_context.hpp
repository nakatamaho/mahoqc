#ifndef MAHOQC_CORE_NUMERICAL_CONTEXT_HPP
#define MAHOQC_CORE_NUMERICAL_CONTEXT_HPP

// The numerical context. See docs/design/runtime-model.md, "Numerical context".

namespace mahoqc {

// The precision of the `mpfr` scalar type when the input does not give one,
// and the smallest precision MahoQC accepts.
inline constexpr long default_mpfr_precision_bits = 256;
inline constexpr long minimum_mpfr_precision_bits = 256;

// The exponent range MahoQC fixes for the `mpfr` scalar type: a nonzero value x
// satisfies 2^(emin-1) <= |x| < 2^emax.
inline constexpr long mpfr_exponent_minimum = -1073741823;
inline constexpr long mpfr_exponent_maximum = 1073741823;

struct NumericalContext {
    long mpfr_precision_bits = default_mpfr_precision_bits;
};

// Establishes the numerical context of the calling thread: rounding to nearest
// for the IEEE types and, when the `mpfr` type is built, its precision,
// rounding to nearest, and the fixed exponent range.
//
// Every thread that computes calls this before it creates a value of a scalar
// type. The first call fixes the precision of the process. A later call, in any
// thread, with a different precision throws an Error of kind internal_error.
// A precision below the minimum or above the limit of the MPFR library throws
// an Error of kind invalid_input.
void establish_numerical_context(const NumericalContext& context = {});

// Whether the calling thread has established the numerical context.
bool numerical_context_established() noexcept;

// The `mpfr` precision of the process. Throws an Error of kind internal_error
// when the calling thread has not established the numerical context.
long process_mpfr_precision_bits();

} // namespace mahoqc

#endif
