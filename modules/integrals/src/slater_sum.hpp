#ifndef MAHOQC_INTEGRALS_SRC_SLATER_SUM_HPP
#define MAHOQC_INTEGRALS_SRC_SLATER_SUM_HPP

// The steps of slater_overlap.hpp before the result is a number of the scalar
// type, for the tests.

#include "mahoqc/core/scaled.hpp"
#include "mahoqc/integrals/slater_overlap.hpp"

namespace mahoqc::integrals::detail {

using scaled::make_scaled;
using scaled::Scaled;
using scaled::scaled_exponential;
using scaled::to_real;

// The sum STO-EQ-004 without the cutoff for long distances.
template <RealScalar Real> struct SlaterSum {
    Scaled<Real> magnitude;
    bool negative = false;
    Scaled<Real> absolute; // the sum of the absolute values of its terms
};

// The arguments are valid, and |zeta_a - zeta_b| R is at most 2^16.
template <RealScalar Real>
SlaterSum<Real> slater_sum(SlaterKind kind, int n_a, const Real& zeta_a, int n_b,
                           const Real& zeta_b, const Real& distance);

// The bound of the absolute value used for long distances: M <= exp(x) in the
// sum with the positive signs of STO-EQ-107.
template <RealScalar Real>
Scaled<Real> slater_bound(SlaterKind kind, int n_a, const Real& zeta_a, int n_b,
                          const Real& zeta_b, const Real& distance);

} // namespace mahoqc::integrals::detail

#endif
