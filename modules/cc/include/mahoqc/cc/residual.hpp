#ifndef MAHOQC_CC_RESIDUAL_HPP
#define MAHOQC_CC_RESIDUAL_HPP

// The CCSD residual and correlation energy at given amplitudes. See
// docs/design/cc.md, "Residual".

#include "mahoqc/cc/amplitudes.hpp"
#include "mahoqc/cc/contraction.hpp"
#include "mahoqc/cc/reference.hpp"

namespace mahoqc::cc {

// The parts E_S, E_SS and E_OS of CC-EQ-011, in hartree. Away from a solution
// they need not be real for complex orbitals.
template <typename Scalar> struct CorrelationEnergy {
    Scalar singles, same_spin, opposite_spin;

    Scalar total() const { return Scalar(singles + same_spin + opposite_spin); }
};

template <typename Scalar> struct Residual {
    Amplitudes<Scalar> omega;
    CorrelationEnergy<Scalar> energy;
};

// The amplitudes and `space` have the same form, which selects the equations.
//
// Spin blocks: CC-EQ-004 to CC-EQ-006 and CC-EQ-011 to CC-EQ-017, for arbitrary
// amplitudes whose equal-spin doubles are antisymmetric in both pairs of
// indices. The equal-spin blocks of the result are exactly antisymmetric.
//
// Closed shell, real types only: CC-EQ-004 to CC-EQ-006 and CC-EQ-018 to
// CC-EQ-021, for arbitrary amplitudes with t(a, b, i, j) = t(b, a, j, i). The
// result has this symmetry exactly.
//
// The symmetry of the amplitudes is not tested. No state is kept.
//
// Shapes or forms that do not agree, and a closed-shell space whose second element
// is not empty, are an Error of kind internal_error. A number that is not finite, in the amplitudes
// or in any result, is an Error of kind numerical_failure.
//
// Defined for the enabled real types and for std::complex of binary32 and
// binary64.
template <typename Scalar>
Residual<Scalar> residual(const ReferenceSpace<Scalar>& space,
                          const ContractionBackend<Scalar>& backend,
                          const Amplitudes<Scalar>& amplitudes);

} // namespace mahoqc::cc

#endif
