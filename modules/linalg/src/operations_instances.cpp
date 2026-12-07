// The operations declared in operations.hpp, one non-template function per
// enabled real type, each calling the template in operations_impl.hpp. This
// file names the real types and contains no other code.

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

} // namespace mahoqc::linalg
