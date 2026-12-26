#ifndef MAHOQC_RDM_SRC_SCALAR_OPERATIONS_HPP
#define MAHOQC_RDM_SRC_SCALAR_OPERATIONS_HPP

// Conjugation, parts and magnitude for real and complex scalars.

#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <complex>

namespace mahoqc::rdm::detail {

template <typename Scalar> using RealOf = typename scalar_traits<Scalar>::real_type;

template <typename Scalar> Scalar conjugate(const Scalar& value) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        using std::conj;
        return conj(value);
    } else {
        return value;
    }
}

template <typename Scalar> RealOf<Scalar> real_part(const Scalar& value) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return RealOf<Scalar>(value.real());
    } else {
        return value;
    }
}

template <typename Scalar> RealOf<Scalar> imaginary_part(const Scalar& value) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return RealOf<Scalar>(value.imag());
    } else {
        return RealOf<Scalar>(0);
    }
}

template <typename Scalar> RealOf<Scalar> magnitude(const Scalar& value) {
    using Real = RealOf<Scalar>;
    if constexpr (scalar_traits<Scalar>::is_complex) {
        // Scaled, so that the squares neither overflow nor vanish.
        const Real first = math::abs(real_part(value));
        const Real second = math::abs(imaginary_part(value));
        const Real larger = math::max(first, second);
        if (larger == Real(0) || !math::is_finite(first) || !math::is_finite(second)) {
            return Real(first + second);
        }
        const Real ratio = Real(math::min(first, second) / larger);
        return Real(larger * math::sqrt(Real(Real(1) + ratio * ratio)));
    } else {
        return Real(math::abs(value));
    }
}

} // namespace mahoqc::rdm::detail

#endif
