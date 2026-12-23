#include "mahoqc/rdm/limits.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"

#include <algorithm>
#include <array>
#include <type_traits>

namespace mahoqc::rdm {

namespace {

// docs/verification/rdm.md, "Calibration of orders 1 and 2: results". A size
// sqrt(determinants) * orbitals up to the bound belongs to the regime.
constexpr std::array<Index, 4> regime_bounds{200, 600, 2600, 12000};
constexpr std::size_t unmeasured = regime_bounds.size();

std::size_t regime_of(Index determinants, Index orbitals) {
    Index square = 0;
    if (__builtin_mul_overflow(orbitals, orbitals, &square) ||
        __builtin_mul_overflow(square, determinants, &square)) {
        return unmeasured;
    }
    std::size_t regime = 0;
    while (regime < unmeasured && square > regime_bounds[regime] * regime_bounds[regime]) {
        ++regime;
    }
    return regime;
}

struct Calibration {
    int cap;                      // the largest limit is 2^-cap
    std::size_t binary32_regimes; // the first regimes decisive in binary32
};

constexpr Calibration calibration_of(RoundingCheck check) {
    switch (check) {
    case RoundingCheck::trace:
        return {10, 2};
    case RoundingCheck::contraction:
        return {9, 4};
    case RoundingCheck::spin:
        return {16, 0};
    case RoundingCheck::energy:
        return {20, 0};
    case RoundingCheck::eigenvalue:
        return {15, 3};
    }
    throw Error(ErrorKind::internal_error, "rdm: an unknown rounding check");
}

// The largest measured dimension of a condition block.
constexpr Index largest_dimension = 1152;

} // namespace

template <RealScalar Real>
std::optional<Real> rounding_limit(RoundingCheck check, Index order, Index determinants,
                                   Index orbitals, Electrons electrons, const Real& scale,
                                   Index dimension) {
    // Before any arithmetic: the sum of the populations below fits only because
    // each is at most `orbitals`, which is small in a measured regime.
    if (order < 1 || order > maximum_order || determinants < 1 || orbitals < 0 ||
        electrons.alpha < 0 || electrons.alpha > orbitals || electrons.beta < 0 ||
        electrons.beta > orbitals || dimension < 0 || !math::is_finite(scale) ||
        !(scale >= Real(0))) {
        throw Error(ErrorKind::internal_error, "rdm: invalid arguments for the limit of a check");
    }
    const Calibration calibration = calibration_of(check);
    const std::size_t regime = regime_of(determinants, orbitals);
    const std::size_t measured =
        std::is_same_v<Real, Binary32> ? calibration.binary32_regimes : unmeasured;
    if (order > 2 || regime >= measured ||
        (check == RoundingCheck::eigenvalue && dimension > largest_dimension)) {
        return std::nullopt;
    }
    const Real size =
        math::sqrt(math::from_integer<Real>(determinants)) * math::from_integer<Real>(orbitals);
    const Real count =
        math::from_integer<Real>(std::max<Index>(1, electrons.alpha + electrons.beta));
    Real unit = Real(32) * scalar_traits<Real>::epsilon();
    Real factor(1);
    switch (check) {
    case RoundingCheck::trace:
        unit *= size;
        break;
    case RoundingCheck::contraction:
        unit *= size * count;
        break;
    case RoundingCheck::spin:
        unit *= size * count * count;
        break;
    case RoundingCheck::energy:
        unit *= size;
        factor = scale;
        break;
    case RoundingCheck::eigenvalue:
        unit *= math::from_integer<Real>(dimension) + size;
        factor = math::max(Real(1), scale);
        break;
    }
    const Real cap = Real(1) / math::from_integer<Real>(Index{1} << calibration.cap);
    return Real(math::min(unit, cap) * factor);
}

#define MAHOQC_ROUNDING_LIMIT(R)                                                                   \
    template std::optional<R> rounding_limit<R>(RoundingCheck, Index, Index, Index, Electrons,     \
                                                const R&, Index)
MAHOQC_ROUNDING_LIMIT(std::type_identity_t<Binary32>);
MAHOQC_ROUNDING_LIMIT(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_ROUNDING_LIMIT(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_ROUNDING_LIMIT(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_ROUNDING_LIMIT

} // namespace mahoqc::rdm
