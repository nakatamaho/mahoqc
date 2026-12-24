#ifndef MAHOQC_CORE_STORED_BYTES_HPP
#define MAHOQC_CORE_STORED_BYTES_HPP

// The size of a stored number, for memory plans. See docs/design/scalar-types.md,
// "Size of a stored number".

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"

#include <concepts>

namespace mahoqc {

// The bytes of one number in an array: the object and, for the `mpfr` type at the
// precision of the process, the limbs of its significand and one word more, in
// which MPFR keeps their number. The largest precision of MPFR stays within Index.
template <RealScalar Real> Index stored_bytes() {
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Real, MultiPrecision>) {
        const Index limbs = 1 + (scalar_traits<Real>::precision() - 1) / GMP_NUMB_BITS;
        return Index{sizeof(Real)} + (limbs + 1) * Index{sizeof(mp_limb_t)};
    }
#endif
    return sizeof(Real);
}

} // namespace mahoqc

#endif
