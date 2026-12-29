#ifndef MAHOQC_SCF_GRADIENT_SRC_MATRICES_HPP
#define MAHOQC_SCF_GRADIENT_SRC_MATRICES_HPP

// Products, symmetric halves and blocks of columns for the sources of this module that carry and
// compare orbitals.

#include "mahoqc/core/index.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"

namespace mahoqc::scf_gradient::detail {
using linalg::ConstMatrixView;
using linalg::Matrix;
using linalg::Transpose;

template <class R> Matrix<R> product(ConstMatrixView<R> a, ConstMatrixView<R> b, Transpose ta = Transpose::none,
                                     Transpose tb = Transpose::none) {
    Matrix<R> result(ta == Transpose::none ? a.rows() : a.columns(), tb == Transpose::none ? b.columns() : b.rows());
    linalg::multiply(ta, tb, R(1), a, b, R(0), result.view());
    return result;
}

template <class R> void symmetrize(Matrix<R>& a) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = j + 1; i < a.rows(); ++i) { a(i, j) = a(j, i) = a(i, j) / R(2) + a(j, i) / R(2); }
    }
}

template <class R> Matrix<R> columns(ConstMatrixView<R> a, Index first, Index count) {
    Matrix<R> result(a.rows(), count);
    for (Index j = 0; j < count; ++j) {
        for (Index i = 0; i < a.rows(); ++i) { result(i, j) = a(i, first + j); }
    }
    return result;
}

} // namespace mahoqc::scf_gradient::detail

#endif
