#ifndef MAHOQC_LINALG_DAVIDSON_HPP
#define MAHOQC_LINALG_DAVIDSON_HPP

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"

#include <functional>

namespace mahoqc::linalg {

// The action writes (A - shift I)x to disjoint storage. The unshifted
// diagonal model and the projector must preserve the target subspace.
// An empty projector denotes the identity. All views are borrowed.
template <RealScalar Real> struct DavidsonOperator {
    std::function<void(ConstVectorView<Real>, VectorView<Real>, const Real&)> apply;
    ConstVectorView<Real> diagonal;
    std::function<void(VectorView<Real>)> project;
};

template <RealScalar Real> struct DavidsonOptions {
    Index roots, dimension, starts, max_iterations; // dimension after projection
    Real shift, residual, energy_change;
};

template <RealScalar Real> struct Eigenpairs {
    Vector<Real> values, residuals;
    Matrix<Real> vectors;
    Index iterations = 0, applications = 0, largest_subspace = 0;
};

// Shared by iterative and direct solves: normalize with the first largest
// component positive; replace an operator image by its residual and return
// the Euclidean norm (x and image must be disjoint).
template <RealScalar Real> void normalize_root(VectorView<Real> x);
template <RealScalar Real>
Real eigen_residual(ConstVectorView<Real> x, const Real& value, VectorView<Real> image);

// Stream at most diagonal.size() candidates, indexed from zero. The caller
// fills each vector before projection. Returns ascending, normalized roots
// with the shift restored and fresh residual norms, or throws (no partial
// result). Like any Ritz search this requires overlap with the wanted space.
template <RealScalar Real>
Eigenpairs<Real> davidson(const DavidsonOperator<Real>& op, const DavidsonOptions<Real>& options,
                          std::function<void(Index, VectorView<Real>)> candidate);

} // namespace mahoqc::linalg
#endif
