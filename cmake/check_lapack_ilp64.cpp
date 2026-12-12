// Configure-time probe: do the BLAS and LAPACK libraries read and write 64-bit
// integers (ILP64)? See docs/design/linear-algebra.md, "Index type".
//
// An LP64 and an ILP64 library can export the same symbol names, so the width
// is observed instead, separately for each routine linalg calls, because BLAS
// and LAPACK may come from different libraries.
//
// - dgemm and sgemm are called with m = n = k = 1 and every leading dimension
//   equal to 2^32 - 1. An ILP64 library reads a valid leading dimension and
//   computes the product 3 * 3 = 9. An LP64 library reads 32 bits of it, -1
//   on a little-endian and 0 on a big-endian machine, rejects the argument
//   through xerbla, and leaves the result unchanged; a reference xerbla ends
//   the program instead.
// - The syev and gesvd routines are called with their status argument `info` preset to -1,
//   all bits set. An ILP64 library stores 0 in all 64 bits; an LP64 library
//   stores 0 in 32 bits only and leaves the other bits set. Every integer
//   passed in is small and positive, so the call is valid for both.
//
// The program prints "ILP64" on standard output, and nothing else there, only
// when every check passes; the build requires that output as well as exit
// status 0. This file is built by try_run only; it is not part of MahoQC.

#include <cstddef>
#include <cstdint>
#include <cstdio>

extern "C" {
using I = std::int64_t;
void sgesvd_(const char*, const char*, const I*, const I*, float*, const I*, float*, float*,
             const I*, float*, const I*, float*, const I*, I*, std::size_t, std::size_t);
void dgesvd_(const char*, const char*, const I*, const I*, double*, const I*, double*, double*,
             const I*, double*, const I*, double*, const I*, I*, std::size_t, std::size_t);
void dsyev_(const char* jobz, const char* uplo, const std::int64_t* n, double* a,
            const std::int64_t* lda, double* w, double* work, const std::int64_t* lwork,
            std::int64_t* info, std::size_t jobz_length, std::size_t uplo_length);
void ssyev_(const char* jobz, const char* uplo, const std::int64_t* n, float* a,
            const std::int64_t* lda, float* w, float* work, const std::int64_t* lwork,
            std::int64_t* info, std::size_t jobz_length, std::size_t uplo_length);
void dgemm_(const char* transa, const char* transb, const std::int64_t* m, const std::int64_t* n,
            const std::int64_t* k, const double* alpha, const double* a, const std::int64_t* lda,
            const double* b, const std::int64_t* ldb, const double* beta, double* c,
            const std::int64_t* ldc, std::size_t transa_length, std::size_t transb_length);
void sgemm_(const char* transa, const char* transb, const std::int64_t* m, const std::int64_t* n,
            const std::int64_t* k, const float* alpha, const float* a, const std::int64_t* lda,
            const float* b, const std::int64_t* ldb, const float* beta, float* c,
            const std::int64_t* ldc, std::size_t transa_length, std::size_t transb_length);
}

namespace {

// 2^32 - 1: valid for an ILP64 library, invalid when 32 bits of it are read.
constexpr std::int64_t wide_leading_dimension = 0xFFFFFFFF;

bool double_product_is_ilp64() {
    const char transpose = 'N';
    const std::int64_t one = 1;
    const std::int64_t leading_dimension = wide_leading_dimension;
    const double alpha = 1;
    const double beta = 0;
    const double x = 3;
    double y = 0;
    dgemm_(&transpose, &transpose, &one, &one, &one, &alpha, &x, &leading_dimension, &x,
           &leading_dimension, &beta, &y, &leading_dimension, 1, 1);
    return y == 9;
}

bool single_product_is_ilp64() {
    const char transpose = 'N';
    const std::int64_t one = 1;
    const std::int64_t leading_dimension = wide_leading_dimension;
    const float alpha = 1;
    const float beta = 0;
    const float x = 3;
    float y = 0;
    sgemm_(&transpose, &transpose, &one, &one, &one, &alpha, &x, &leading_dimension, &x,
           &leading_dimension, &beta, &y, &leading_dimension, 1, 1);
    return y == 9;
}

} // namespace

int main() {
    if (!double_product_is_ilp64()) {
        std::printf(
            "dgemm rejected a leading dimension of 2^32 - 1: the BLAS is LP64, not ILP64\n");
        return 1;
    }
    if (!single_product_is_ilp64()) {
        std::printf(
            "sgemm rejected a leading dimension of 2^32 - 1: the BLAS is LP64, not ILP64\n");
        return 1;
    }

    const char jobz = 'N';
    const char uplo = 'L';
    const std::int64_t n = 2;
    const std::int64_t lwork = 16;
    // The symmetric matrix [[2, 1], [1, 2]], with eigenvalues 1 and 3.
    double a[4] = {2, 1, 1, 2};
    double w[2] = {0, 0};
    double work[16] = {};
    std::int64_t info = -1;
    dsyev_(&jobz, &uplo, &n, a, &n, w, work, &lwork, &info, 1, 1);
    if (info != 0) {
        std::printf("dsyev stored a 32-bit status: the LAPACK is LP64, not ILP64\n");
        return 1;
    }
    if (w[0] < 0.5 || w[0] > 1.5 || w[1] < 2.5 || w[1] > 3.5) {
        std::printf("dsyev returned wrong eigenvalues\n");
        return 1;
    }

    float single_a[4] = {2, 1, 1, 2};
    float single_w[2] = {0, 0};
    float single_work[16] = {};
    info = -1;
    ssyev_(&jobz, &uplo, &n, single_a, &n, single_w, single_work, &lwork, &info, 1, 1);
    if (info != 0) {
        std::printf("ssyev stored a 32-bit status: the LAPACK is LP64, not ILP64\n");
        return 1;
    }
    if (single_w[0] < 0.5F || single_w[0] > 1.5F || single_w[1] < 2.5F || single_w[1] > 3.5F) {
        std::printf("ssyev returned wrong eigenvalues\n");
        return 1;
    }

    const char thin = 'S';
    const I one = 1;
    double x = 3, u = 0, v = 0;
    float xs = 3, us = 0, vs = 0;
    info = -1;
    dgesvd_(&thin, &thin, &one, &one, &x, &one, w, &u, &one, &v, &one, work, &lwork, &info, 1, 1);
    if (info != 0 || w[0] != 3) return 1;
    info = -1;
    sgesvd_(&thin, &thin, &one, &one, &xs, &one, single_w, &us, &one, &vs, &one, single_work,
            &lwork, &info, 1, 1);
    if (info != 0 || single_w[0] != 3) return 1;
    std::printf("ILP64\n");
    return 0;
}
