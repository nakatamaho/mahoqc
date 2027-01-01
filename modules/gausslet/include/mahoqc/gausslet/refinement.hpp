#pragma once
#include "mahoqc/gausslet/circuit.hpp"
#include "mahoqc/gausslet/discovery.hpp"

namespace mahoqc::gausslet {
#if defined(MAHOQC_ENABLE_MPFR)
// A caller supplies the independently authenticated v1 box. Tangents are
// indexed by layer, then channel. Radii include midpoint rounding.
template <RealScalar Real> struct Refined {
    Bank<Real> bank;
    std::vector<std::array<Sequence<Real>, 3>> tangents;
    std::vector<Real> singular, residual, residual_radius;
    Real distance, tap_radius, tangent_radius;
};

Refined<MultiPrecision> refine(FilterClass family, const std::vector<MultiPrecision>& center,
                               int exponent, int target_bits, const Trace<MultiPrecision>& trace);
#endif
} // namespace mahoqc::gausslet
