#ifndef MAHOQC_LINALG_OPERATIONS_HPP
#define MAHOQC_LINALG_OPERATIONS_HPP

// Operations on matrices and vectors. See docs/design/linear-algebra.md,
// "Back ends".
//
// Each operation is declared here once per enabled real type and defined in
// the source files of linalg, so that no header of BLAS, LAPACK, or MPLAPACK is
// included by a MahoQC header. An owning container converts implicitly to the
// view parameters.
//
// Common rules of the operations on views:
//   - Every argument is validated before the back end is called. A violated
//     precondition throws an Error of kind internal_error.
//   - When a dimension is zero, the operation returns without calling the back
//     end.
//   - An output argument must not share memory with another argument. The
//     check compares the memory ranges from the first to the last element of
//     each view, so two views that interleave within one matrix, such as two
//     blocks in different rows of the same columns, are also rejected.
//   - A nonzero status of the back end throws an Error of kind
//     numerical_failure, or internal_error when it reports an invalid argument.
//   - For `mpfr`, debug builds verify that the calling thread has established
//     the numerical context and that every value passed in has the precision of
//     the process. The verification precedes the early return for a zero
//     dimension, so it covers empty arguments as well.

#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/vector.hpp"

namespace mahoqc::linalg {

// Whether an operand of multiply is used as stored or transposed.
enum class Transpose {
    none,
    transpose,
};

// result = alpha * op(left) * op(right) + beta * result, where op(X) is X or
// its transpose as selected by transpose_left and transpose_right.
//
// op(left) is m by k, op(right) is k by n, and result is m by n; other
// dimensions throw an Error of kind internal_error. result is overwritten; it
// must not share memory with left or right. alpha and beta may refer to
// elements of result: their values are copied on entry, before result is
// written. When beta is zero, the elements of result on entry are not read.
// When k is zero, result becomes beta * result, computed without the back end.
//
// Back end: BLAS sgemm and dgemm for binary32 and binary64; MPLAPACK Rgemm for
// binary128 and mpfr.
void multiply(Transpose transpose_left, Transpose transpose_right, const Binary32& alpha,
              ConstMatrixView<Binary32> left, ConstMatrixView<Binary32> right, const Binary32& beta,
              MatrixView<Binary32> result);
void multiply(Transpose transpose_left, Transpose transpose_right, const Binary64& alpha,
              ConstMatrixView<Binary64> left, ConstMatrixView<Binary64> right, const Binary64& beta,
              MatrixView<Binary64> result);
#if defined(MAHOQC_ENABLE_BINARY128)
void multiply(Transpose transpose_left, Transpose transpose_right, const Binary128& alpha,
              ConstMatrixView<Binary128> left, ConstMatrixView<Binary128> right,
              const Binary128& beta, MatrixView<Binary128> result);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
void multiply(Transpose transpose_left, Transpose transpose_right, const MultiPrecision& alpha,
              ConstMatrixView<MultiPrecision> left, ConstMatrixView<MultiPrecision> right,
              const MultiPrecision& beta, MatrixView<MultiPrecision> result);
#endif

// All eigenvalues and eigenvectors of the real symmetric n by n matrix
// `matrix`. Only the lower triangle, diagonal included, is read; the upper
// triangle is not referenced, and symmetry is not checked.
//
// On return, `eigenvalues` holds the eigenvalues in ascending order and column
// j of `matrix` holds an eigenvector of unit length for eigenvalue j. The sign
// of each eigenvector is not specified. Both arguments are overwritten; when an
// error is thrown, their contents are not specified.
//
// `matrix` must be square, and `eigenvalues` must have n elements and
// increment 1; otherwise an Error of kind internal_error is thrown. The two
// arguments must not share memory. The workspace is queried from the back end
// and allocated here. When the back end does not converge, an Error of kind
// numerical_failure is thrown. After a successful back-end call every
// eigenvalue is checked to be finite, and an Error of kind numerical_failure is
// thrown otherwise: a matrix with an infinite element gives NaN eigenvalues
// with a successful status.
//
// Back end: LAPACK ssyev and dsyev for binary32 and binary64; MPLAPACK Rsyev
// for binary128 and mpfr.
void symmetric_eigen(MatrixView<Binary32> matrix, VectorView<Binary32> eigenvalues);
void symmetric_eigen(MatrixView<Binary64> matrix, VectorView<Binary64> eigenvalues);
#if defined(MAHOQC_ENABLE_BINARY128)
void symmetric_eigen(MatrixView<Binary128> matrix, VectorView<Binary128> eigenvalues);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
void symmetric_eigen(MatrixView<MultiPrecision> matrix, VectorView<MultiPrecision> eigenvalues);
#endif

// The number of scalars in the workspace that symmetric_eigen allocates for a
// matrix of this order, for memory plans. The one scalar that receives the
// answer of the workspace query is not counted. Zero for order zero, without a
// back-end call; otherwise the larger of the documented minimum, max(1, 3n - 1),
// and the validated optimum of the back end.
//
// There is no view whose span was checked, so the square of the order is checked
// here before the back end is called. A negative order, a square beyond the range
// of Index and an invalid size from the back end are Errors of kind
// internal_error. Defined for every enabled real type.
template <RealScalar Real> Index symmetric_eigen_workspace(Index order);

} // namespace mahoqc::linalg

#endif
