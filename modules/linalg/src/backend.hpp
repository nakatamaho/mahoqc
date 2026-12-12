#ifndef MAHOQC_LINALG_SRC_BACKEND_HPP
#define MAHOQC_LINALG_SRC_BACKEND_HPP

// The calls into BLAS, LAPACK, and MPLAPACK, one overload per enabled real
// type. This header is private to linalg; it does not include a header of a
// back end. The callers in operations_impl.hpp validate every argument first,
// so the back end never reports an invalid argument through xerbla.
//
// Character arguments are passed as in the reference BLAS and LAPACK
// interfaces: 'N' or 'T' for a transpose option, 'V' or 'N' for jobz, 'U' or
// 'L' for uplo.

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/real_types.hpp"

namespace mahoqc::linalg::backend {

// gemm: result = alpha * op(left) * op(right) + beta * result.
#define MAHOQC_LINALG_DECLARE_GEMM(Real)                                                           \
    void gemm(char transpose_left, char transpose_right, Index rows, Index columns, Index inner,   \
              const Real& alpha, const Real* left, Index left_leading_dimension,                   \
              const Real* right, Index right_leading_dimension, const Real& beta, Real* result,    \
              Index result_leading_dimension);

// syev: eigenvalues and, for jobz 'V', eigenvectors of a symmetric matrix.
// A workspace size of -1 is a workspace query, which stores the optimal size
// in workspace[0]. Returns the status `info`.
#define MAHOQC_LINALG_DECLARE_SYEV(Real)                                                           \
    Index gesvd(Index m, Index n, Real* a, Real* s, Real* u, Real* vt, Index k, Real* work,       \
                Index size);                                                                      \
    Index syev(char jobz, char uplo, Index order, Real* matrix, Index leading_dimension,           \
               Real* eigenvalues, Real* workspace, Index workspace_size);

// The integer value of a workspace size returned by a workspace query. The
// value is finite, non-negative, and at most 2^52; the result is rounded up.
#define MAHOQC_LINALG_DECLARE_TO_INDEX(Real) Index workspace_size_to_index(const Real& value);

MAHOQC_LINALG_DECLARE_GEMM(Binary32)
MAHOQC_LINALG_DECLARE_GEMM(Binary64)
MAHOQC_LINALG_DECLARE_SYEV(Binary32)
MAHOQC_LINALG_DECLARE_SYEV(Binary64)
MAHOQC_LINALG_DECLARE_TO_INDEX(Binary32)
MAHOQC_LINALG_DECLARE_TO_INDEX(Binary64)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_LINALG_DECLARE_GEMM(Binary128)
MAHOQC_LINALG_DECLARE_SYEV(Binary128)
MAHOQC_LINALG_DECLARE_TO_INDEX(Binary128)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_LINALG_DECLARE_GEMM(MultiPrecision)
MAHOQC_LINALG_DECLARE_SYEV(MultiPrecision)
MAHOQC_LINALG_DECLARE_TO_INDEX(MultiPrecision)
#endif

#undef MAHOQC_LINALG_DECLARE_GEMM
#undef MAHOQC_LINALG_DECLARE_SYEV
#undef MAHOQC_LINALG_DECLARE_TO_INDEX

} // namespace mahoqc::linalg::backend

#endif
