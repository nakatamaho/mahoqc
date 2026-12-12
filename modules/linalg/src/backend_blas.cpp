// The binary32 and binary64 back end: BLAS and LAPACK with 64-bit integers
// (ILP64). See docs/design/linear-algebra.md, "Index type" and "Back ends".
//
// The routines are declared here with the Fortran calling convention: every
// argument is passed by address, integers are 64-bit, and each character
// argument is followed, after the last ordinary argument, by its length as a
// hidden argument of type size_t. The build verifies at configure time that the
// library reads 64-bit integers (cmake/check_lapack_ilp64.cpp).

#include "backend.hpp"
#include "workspace_size.hpp"

#include <cstddef>
#include <cstdint>
#include <type_traits>

static_assert(std::is_same_v<mahoqc::Index, std::int64_t>,
              "ILP64 BLAS and LAPACK take 64-bit integers");

extern "C" {

void sgemm_(const char* transa, const char* transb, const std::int64_t* m, const std::int64_t* n,
            const std::int64_t* k, const mahoqc::Binary32* alpha, const mahoqc::Binary32* a,
            const std::int64_t* lda, const mahoqc::Binary32* b, const std::int64_t* ldb,
            const mahoqc::Binary32* beta, mahoqc::Binary32* c, const std::int64_t* ldc,
            std::size_t transa_length, std::size_t transb_length);

void dgemm_(const char* transa, const char* transb, const std::int64_t* m, const std::int64_t* n,
            const std::int64_t* k, const mahoqc::Binary64* alpha, const mahoqc::Binary64* a,
            const std::int64_t* lda, const mahoqc::Binary64* b, const std::int64_t* ldb,
            const mahoqc::Binary64* beta, mahoqc::Binary64* c, const std::int64_t* ldc,
            std::size_t transa_length, std::size_t transb_length);

void ssyev_(const char* jobz, const char* uplo, const std::int64_t* n, mahoqc::Binary32* a,
            const std::int64_t* lda, mahoqc::Binary32* w, mahoqc::Binary32* work,
            const std::int64_t* lwork, std::int64_t* info, std::size_t jobz_length,
            std::size_t uplo_length);

void dsyev_(const char* jobz, const char* uplo, const std::int64_t* n, mahoqc::Binary64* a,
            const std::int64_t* lda, mahoqc::Binary64* w, mahoqc::Binary64* work,
            const std::int64_t* lwork, std::int64_t* info, std::size_t jobz_length,
            std::size_t uplo_length);
}

namespace mahoqc::linalg::backend {

void gemm(char transpose_left, char transpose_right, Index rows, Index columns, Index inner,
          const Binary32& alpha, const Binary32* left, Index left_leading_dimension,
          const Binary32* right, Index right_leading_dimension, const Binary32& beta,
          Binary32* result, Index result_leading_dimension) {
    sgemm_(&transpose_left, &transpose_right, &rows, &columns, &inner, &alpha, left,
           &left_leading_dimension, right, &right_leading_dimension, &beta, result,
           &result_leading_dimension, 1, 1);
}

void gemm(char transpose_left, char transpose_right, Index rows, Index columns, Index inner,
          const Binary64& alpha, const Binary64* left, Index left_leading_dimension,
          const Binary64* right, Index right_leading_dimension, const Binary64& beta,
          Binary64* result, Index result_leading_dimension) {
    dgemm_(&transpose_left, &transpose_right, &rows, &columns, &inner, &alpha, left,
           &left_leading_dimension, right, &right_leading_dimension, &beta, result,
           &result_leading_dimension, 1, 1);
}

Index syev(char jobz, char uplo, Index order, Binary32* matrix, Index leading_dimension,
           Binary32* eigenvalues, Binary32* workspace, Index workspace_size) {
    Index info = 0;
    ssyev_(&jobz, &uplo, &order, matrix, &leading_dimension, eigenvalues, workspace,
           &workspace_size, &info, 1, 1);
    return info;
}

Index syev(char jobz, char uplo, Index order, Binary64* matrix, Index leading_dimension,
           Binary64* eigenvalues, Binary64* workspace, Index workspace_size) {
    Index info = 0;
    dsyev_(&jobz, &uplo, &order, matrix, &leading_dimension, eigenvalues, workspace,
           &workspace_size, &info, 1, 1);
    return info;
}

#define MAHOQC_GESVD(Real, routine) \
    extern "C" void routine(const char*, const char*, const Index*, const Index*, Real*, \
                             const Index*, Real*, Real*, const Index*, Real*, const Index*, \
                             Real*, const Index*, Index*, std::size_t, std::size_t); \
    Index gesvd(Index m, Index n, Real* a, Real* s, Real* u, Real* vt, Index k, Real* work, Index size) { \
        Index info = 0; \
        routine("S", "S", &m, &n, a, &m, s, u, &m, vt, &k, work, &size, &info, 1, 1); \
        return info; \
    }
MAHOQC_GESVD(Binary32, sgesvd_)
MAHOQC_GESVD(Binary64, dgesvd_)
#undef MAHOQC_GESVD

Index workspace_size_to_index(const Binary32& value) { return workspace_size_to_index_ieee(value); }

Index workspace_size_to_index(const Binary64& value) { return workspace_size_to_index_ieee(value); }

} // namespace mahoqc::linalg::backend
