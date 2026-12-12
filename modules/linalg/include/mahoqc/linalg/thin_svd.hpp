#pragma once
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/vector.hpp"

namespace mahoqc::linalg {
template <RealScalar Real> struct ThinSvd {
    Matrix<Real> left;
    Vector<Real> values;
    Matrix<Real> right_transpose;
};
// sgesvd/dgesvd/Rgesvd with both jobs S. Leaves the input unchanged.
template <RealScalar Real> ThinSvd<Real> thin_svd(ConstMatrixView<Real> input);
} // namespace mahoqc::linalg
