#include "mahoqc/linalg/thin_svd.hpp"
#include "operations_impl.hpp"

namespace mahoqc::linalg {
template <RealScalar Real> ThinSvd<Real> thin_svd(ConstMatrixView<Real> input) {
    if constexpr (detail::checks_precision<Real>)
        detail::require_matrix_precision(input, process_mpfr_precision_bits());
    const Index m = input.rows(), n = input.columns(), k = std::min(m, n);
    ThinSvd<Real> out{Matrix<Real>(m, k), Vector<Real>(k), Matrix<Real>(k, n)};
    if (!k)
        return out;
    const auto check = [](const Real& x) {
        if (!math::is_finite(x))
            throw Error(ErrorKind::numerical_failure, "Nonfinite SVD operand or result");
    };
    Matrix<Real> a(m, n);
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < m; ++i) {
            check(input(i, j));
            a(i, j) = input(i, j);
        }
    const auto run = [&](Real* w, Index size) {
        detail::check_status(backend::gesvd(m, n, a.data(), out.values.data(), out.left.data(),
                                            out.right_transpose.data(), k, w, size),
                             "gesvd");
    };
    const Index minimum = detail::checked_product(5, std::max(m, n));
    Real query(0);
    run(&query, -1);
    Vector<Real> work(std::max(minimum, backend::workspace_size_to_index(query)));
    run(work.data(), work.size());
    for (Index j = 0; j < k; ++j) {
        check(out.values(j));
        if (out.values(j) < 0 || (j && out.values(j) > out.values(j - 1)))
            throw Error(ErrorKind::numerical_failure, "Invalid singular spectrum");
        for (Index i = 0; i < m; ++i)
            check(out.left(i, j));
        for (Index i = 0; i < n; ++i)
            check(out.right_transpose(j, i));
    }
    return out;
}
#define INSTANTIATE(Real) template ThinSvd<Real> thin_svd<Real>(ConstMatrixView<Real>);
INSTANTIATE(std::type_identity_t<Binary32>)
INSTANTIATE(std::type_identity_t<Binary64>)
#ifdef MAHOQC_ENABLE_BINARY128
INSTANTIATE(std::type_identity_t<Binary128>)
#endif
#ifdef MAHOQC_ENABLE_MPFR
INSTANTIATE(std::type_identity_t<MultiPrecision>)
#endif
} // namespace mahoqc::linalg
