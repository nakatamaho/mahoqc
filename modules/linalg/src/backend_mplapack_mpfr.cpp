// The mpfr back end: MPLAPACK. See docs/design/linear-algebra.md, "Back ends".
// The MPLAPACK headers are included in this file only.
//
// MPLAPACK creates its temporaries with the default precision of the calling
// thread, which the numerical context fixes to the precision of the process.
// In debug builds the callers in operations_impl.hpp verify that every value
// passed in has that precision; see docs/design/runtime-model.md, "Numerical
// context", rule 5.

#include "backend.hpp"

#include "mahoqc/core/error.hpp"

#include <mpblas_mpfr.h>
#include <mplapack_mpfr.h>

#include <type_traits>

static_assert(std::is_same_v<mplapackint, mahoqc::Index>,
              "MPLAPACK must be built with 64-bit integers");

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
          const MultiPrecision& alpha, const MultiPrecision* left, Index left_leading_dimension,
          const MultiPrecision* right, Index right_leading_dimension, const MultiPrecision& beta,
          MultiPrecision* result, Index result_leading_dimension) {
    const Option left_option(transpose_left);
    const Option right_option(transpose_right);
    Rgemm(left_option.text, right_option.text, rows, columns, inner, alpha,
          const_cast<MultiPrecision*>(left), left_leading_dimension,
          const_cast<MultiPrecision*>(right), right_leading_dimension, beta, result,
          result_leading_dimension);
}

Index syev(char jobz, char uplo, Index order, MultiPrecision* matrix, Index leading_dimension,
           MultiPrecision* eigenvalues, MultiPrecision* workspace, Index workspace_size) {
    const Option jobz_option(jobz);
    const Option uplo_option(uplo);
    mplapackint info = 0;
    Rsyev(jobz_option.text, uplo_option.text, order, matrix, leading_dimension, eigenvalues,
          workspace, workspace_size, info);
    return info;
}

Index gesvd(Index m, Index n, MultiPrecision* a, MultiPrecision* s, MultiPrecision* u,
            MultiPrecision* vt, Index k, MultiPrecision* work, Index size) {
    Index info = 0;
    Rgesvd("S", "S", m, n, a, m, s, u, m, vt, k, work, size, info);
    return info;
}

Index workspace_size_to_index(const MultiPrecision& value) {
    // 2^52 is exact at every mpfr precision MahoQC accepts.
    if (mpfr_number_p(value.get_mpfr_t()) == 0 || mpfr_sgn(value.get_mpfr_t()) < 0 ||
        mpfr_cmp_ui_2exp(value.get_mpfr_t(), 1, 52) > 0) {
        throw Error(ErrorKind::internal_error,
                    "linalg: the workspace query returned an invalid size");
    }
    return static_cast<Index>(mpfr_get_si(value.get_mpfr_t(), MPFR_RNDU));
}

} // namespace mahoqc::linalg::backend
