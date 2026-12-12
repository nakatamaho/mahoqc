// The binary128 back end: MPLAPACK. See docs/design/linear-algebra.md,
// "Back ends". The MPLAPACK headers are included in this file only.

#include "backend.hpp"
#include "workspace_size.hpp"

#include <mpblas_binary128.h>
#include <mplapack_binary128.h>

#include <type_traits>

static_assert(std::is_same_v<mplapackint, mahoqc::Index>,
              "MPLAPACK must be built with 64-bit integers");
static_assert(std::is_same_v<mplapack_binary128_t, mahoqc::Binary128>,
              "MPLAPACK must use the binary128 type of MahoQC");

namespace mahoqc::linalg::backend {

namespace {

// A character option as the NUL-terminated string MPLAPACK takes.
struct Option {
    explicit Option(char value) noexcept : text{value, '\0'} {}
    const char text[2];
};

} // namespace

// MPLAPACK declares its input arrays without const; it does not write them.
void gemm(char transpose_left, char transpose_right, Index rows, Index columns, Index inner,
          const Binary128& alpha, const Binary128* left, Index left_leading_dimension,
          const Binary128* right, Index right_leading_dimension, const Binary128& beta,
          Binary128* result, Index result_leading_dimension) {
    const Option left_option(transpose_left);
    const Option right_option(transpose_right);
    Rgemm(left_option.text, right_option.text, rows, columns, inner, alpha,
          const_cast<Binary128*>(left), left_leading_dimension, const_cast<Binary128*>(right),
          right_leading_dimension, beta, result, result_leading_dimension);
}

Index syev(char jobz, char uplo, Index order, Binary128* matrix, Index leading_dimension,
           Binary128* eigenvalues, Binary128* workspace, Index workspace_size) {
    const Option jobz_option(jobz);
    const Option uplo_option(uplo);
    mplapackint info = 0;
    Rsyev(jobz_option.text, uplo_option.text, order, matrix, leading_dimension, eigenvalues,
          workspace, workspace_size, info);
    return info;
}

Index gesvd(Index m, Index n, Binary128* a, Binary128* s, Binary128* u, Binary128* vt,
            Index k, Binary128* work, Index size) {
    Index info = 0;
    Rgesvd("S", "S", m, n, a, m, s, u, m, vt, k, work, size, info);
    return info;
}

Index workspace_size_to_index(const Binary128& value) {
    return workspace_size_to_index_ieee(value);
}

} // namespace mahoqc::linalg::backend
