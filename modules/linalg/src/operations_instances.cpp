// The operations declared in operations.hpp, one non-template function per
// enabled real type, each calling the template in operations_impl.hpp. This
// file names the real types; it also defines symmetric_eigen_workspace.

#include "operations_impl.hpp"

#include "mahoqc/linalg/operations.hpp"

namespace mahoqc::linalg {

void multiply(Transpose transpose_left, Transpose transpose_right, const Binary32& alpha,
              ConstMatrixView<Binary32> left, ConstMatrixView<Binary32> right, const Binary32& beta,
              MatrixView<Binary32> result) {
    detail::multiply_validated(transpose_left, transpose_right, alpha, left, right, beta, result);
}

void multiply(Transpose transpose_left, Transpose transpose_right, const Binary64& alpha,
              ConstMatrixView<Binary64> left, ConstMatrixView<Binary64> right, const Binary64& beta,
              MatrixView<Binary64> result) {
    detail::multiply_validated(transpose_left, transpose_right, alpha, left, right, beta, result);
}

void symmetric_eigen(MatrixView<Binary32> matrix, VectorView<Binary32> eigenvalues) {
    detail::symmetric_eigen_validated(matrix, eigenvalues);
}

void symmetric_eigen(MatrixView<Binary64> matrix, VectorView<Binary64> eigenvalues) {
    detail::symmetric_eigen_validated(matrix, eigenvalues);
}

#if defined(MAHOQC_ENABLE_BINARY128)
void multiply(Transpose transpose_left, Transpose transpose_right, const Binary128& alpha,
              ConstMatrixView<Binary128> left, ConstMatrixView<Binary128> right,
              const Binary128& beta, MatrixView<Binary128> result) {
    detail::multiply_validated(transpose_left, transpose_right, alpha, left, right, beta, result);
}

void symmetric_eigen(MatrixView<Binary128> matrix, VectorView<Binary128> eigenvalues) {
    detail::symmetric_eigen_validated(matrix, eigenvalues);
}
#endif

#if defined(MAHOQC_ENABLE_MPFR)
void multiply(Transpose transpose_left, Transpose transpose_right, const MultiPrecision& alpha,
              ConstMatrixView<MultiPrecision> left, ConstMatrixView<MultiPrecision> right,
              const MultiPrecision& beta, MatrixView<MultiPrecision> result) {
    detail::multiply_validated(transpose_left, transpose_right, alpha, left, right, beta, result);
}

void symmetric_eigen(MatrixView<MultiPrecision> matrix, VectorView<MultiPrecision> eigenvalues) {
    detail::symmetric_eigen_validated(matrix, eigenvalues);
}
#endif

template <RealScalar Real> Index symmetric_eigen_workspace(Index order) {
    if (order < 0) {
        detail::fail("linalg: symmetric_eigen_workspace: the order is negative");
    }
    if (order == 0) {
        return 0;
    }
    // The back end computes its optimum without a check of the range. A matrix
    // view has passed this check; a bare order has not.
    static_cast<void>(detail::checked_product(order, order));
    Vector<Real> unused(1);
    return detail::eigen_workspace_size(order, unused.data(), order, unused.data());
}

template Index symmetric_eigen_workspace<Binary32>(Index);
template Index symmetric_eigen_workspace<Binary64>(Index);
#if defined(MAHOQC_ENABLE_BINARY128)
template Index symmetric_eigen_workspace<Binary128>(Index);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Index symmetric_eigen_workspace<MultiPrecision>(Index);
#endif

} // namespace mahoqc::linalg
