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

// Spin blocks, CC-EQ-004 to CC-EQ-006 and CC-EQ-011 to CC-EQ-017, for arbitrary
// amplitudes whose equal-spin doubles are antisymmetric in both pairs of
// indices; that is not tested. The equal-spin blocks of the result are exactly
// antisymmetric. No state is kept.
//
// Shapes that do not agree, and closed-shell amplitudes, are an Error of kind
// internal_error. A number that is not finite, in the amplitudes or in any
// result, is an Error of kind numerical_failure.
//
// Defined for the enabled real types and for std::complex of binary32 and
// binary64.
template <typename Scalar>
Residual<Scalar> residual(const ReferenceSpace<Scalar>& space,
                          const ContractionBackend<Scalar>& backend,
                          const Amplitudes<Scalar>& amplitudes);

} // namespace mahoqc::cc

#endif
