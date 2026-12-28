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

// The largest order that `extrapolate` accepts: 30 for types with more than 53 bits,
// else 8. No other place states it. The DIIS history of the SCF is as long near the
// solution and holds 8 pairs before. Reasons: docs/design/scf.md, "Length of the history".
template <RealScalar R> Index largest_extrapolation() {
    return scalar_traits<R>::precision() > 53 ? 30 : 8;
}

// DII-EQ-002 for a given Gram matrix of one to largest_extrapolation<R>() error
// vectors, of which the lower triangle is read. Divides it by its largest diagonal element,
// solves the bordered system in its eigenbasis and tests the solution. The
// caller scales its vectors, supplies the limits and decides what follows a
// rejection. Contract: docs/design/cc.md, "Neutral interfaces".
template <RealScalar R>
Extrapolation<R> extrapolate(linalg::ConstMatrixView<R> gram, const R& conditioning_limit,
                             const R& affine_limit);

} // namespace mahoqc::scf

#endif
