#ifndef MAHOQC_RDM_LIMITS_HPP
#define MAHOQC_RDM_LIMITS_HPP

// The limits of the rounding checks. See docs/design/rdm.md, "Checks and
// tolerances", and the calibration in docs/verification/rdm.md. What a failed
// or a not decisive check means is the policy of the caller.

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/rdm/packed.hpp"

#include <optional>

namespace mahoqc::rdm {

enum class RoundingCheck {
    trace,       // relative to the exact nonzero trace of a block
    contraction, // absolute defect of RDM-EQ-007
    spin,        // absolute difference of <S^2>
    energy,      // absolute; `scale` is the absolute sum of the energy
    eigenvalue,  // of a condition block: value >= -limit; `scale` is a lower
                 // bound of its spectral norm, `dimension` its dimension
};

// The limit of a check on matrices up to `order` of a normalized state with
// `determinants` coefficients; no value where the check is not decisive. That
// follows from the type and the sizes only, never from a measured defect.
// At orders 3 and 4 only the trace and the contraction to the next lower order
// have a limit. A scale below one counts as one for
// eigenvalues; other checks than energy and eigenvalue do not use it.
//
// Every argument is checked first, also where there is no limit: an order
// outside 1 to 4, fewer than one determinant, a negative number of orbitals or
// dimension, electrons of one spin outside 0 to `orbitals`, and a scale that is
// negative or not finite are an Error of kind internal_error.
template <RealScalar Real>
std::optional<Real> rounding_limit(RoundingCheck check, Index order, Index determinants,
                                   Index orbitals, Electrons electrons, const Real& scale = Real(1),
                                   Index dimension = 0);

} // namespace mahoqc::rdm

#endif
