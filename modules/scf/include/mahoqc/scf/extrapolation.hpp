#ifndef MAHOQC_SCF_EXTRAPOLATION_HPP
#define MAHOQC_SCF_EXTRAPOLATION_HPP

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"

namespace mahoqc::scf {

// The rejections in the order in which they are tested.
enum class ExtrapolationStatus {
    accepted,
    nonpositive_scale, // no positive finite diagonal element, as for zero vectors
    nonfinite,         // an element, before or after the scaling
    eigensolver,       // numerical failure of the eigensolver
    ill_conditioned,   // eigenvalue ratio at or below the conditioning limit
    affine_sum,        // |sum of the coefficients - 1| above the affine limit
    backward_error,    // relative residual above the conditioning limit
};

template <RealScalar R> struct Extrapolation {
    ExtrapolationStatus status;
    linalg::Vector<R> coefficients; // oldest first; empty unless accepted
};

// DII-EQ-002 for a given Gram matrix of one to eight error vectors, of which
// the lower triangle is read. Divides it by its largest diagonal element,
// solves the bordered system in its eigenbasis and tests the solution. The
// caller scales its vectors, supplies the limits and decides what follows a
// rejection. Contract: docs/design/cc.md, "Neutral interfaces".
template <RealScalar R>
Extrapolation<R> extrapolate(linalg::ConstMatrixView<R> gram, const R& conditioning_limit,
                             const R& affine_limit);

} // namespace mahoqc::scf

#endif
