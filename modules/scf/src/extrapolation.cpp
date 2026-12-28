#include "mahoqc/scf/extrapolation.hpp"

#include "diis.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <string>
#include <type_traits>
#include <utility>

namespace mahoqc::scf {
using linalg::Matrix;
using linalg::Vector;

namespace detail {

template <class R> bool affine_ok(const Vector<R>& solution, const R& limit) {
    R sum(0);
    for (Index i = 0; i < solution.size() - 1; ++i) {
        sum += solution(i);
    }
    return math::is_finite(sum) && math::abs(R(sum - R(1))) <= limit;
}

template <class R> bool backward_error_ok(const Matrix<R>& a, const Vector<R>& z, const R& limit) {
    R z_norm(0), a_norm(0), residual(0);
    const Index last = z.size() - 1;
    for (Index i = 0; i <= last; ++i) {
        if (!math::is_finite(z(i))) {
            return false;
        }
        z_norm = std::max(z_norm, math::abs(z(i)));
        R sum(0), row_norm(0);
        for (Index j = 0; j <= last; ++j) {
            sum += a(i, j) * z(j);
            row_norm += math::abs(a(i, j));
        }
        const R delta = sum - R(i == last ? 1 : 0);
        if (!math::is_finite(delta) || !math::is_finite(row_norm)) {
            return false;
        }
        residual = std::max(residual, math::abs(delta));
        a_norm = std::max(a_norm, row_norm);
    }
    const R denominator = a_norm * z_norm + R(1);
    return math::is_finite(denominator) && residual / denominator <= limit;
}

} // namespace detail

namespace {
template <class R> bool finite(const Matrix<R>& a) {
    for (Index j = 0; j < a.columns(); ++j)
        for (Index i = 0; i < a.rows(); ++i)
            if (!math::is_finite(a(i, j)))
                return false;
    return true;
}

template <class R> bool positive(const R& x) { return math::is_finite(x) && x > R(0); }
} // namespace

template <RealScalar R>
Extrapolation<R> extrapolate(linalg::ConstMatrixView<R> gram, const R& conditioning_limit,
                             const R& affine_limit) {
    using enum ExtrapolationStatus;
    const Index count = gram.rows();
    const Index most = largest_extrapolation<R>();
    if (count < 1 || count > most || gram.columns() != count)
        throw Error(ErrorKind::internal_error,
                    "Extrapolation needs a square Gram matrix of order one to " +
                        std::to_string(most));
    const auto rejected = [](ExtrapolationStatus status) -> Extrapolation<R> {
        return {status, {}};
    };
    Matrix<R> a(count + 1, count + 1);
    R largest(0);
    for (Index m = 0; m < count; ++m) {
        for (Index n = 0; n <= m; ++n)
            a(m, n) = a(n, m) = gram(m, n);
        largest = std::max(largest, a(m, m));
        a(m, count) = a(count, m) = R(1);
    }
    if (!positive(largest))
        return rejected(nonpositive_scale);
    if (!finite(a))
        return rejected(nonfinite);
    for (Index m = 0; m < count; ++m)
        for (Index n = 0; n < count; ++n)
            a(m, n) /= largest;
    if (!finite(a))
        return rejected(nonfinite);
    Matrix<R> u = a.clone();
    Vector<R> eigenvalues(count + 1);
    try {
        linalg::symmetric_eigen(u.view(), eigenvalues.view());
    } catch (const Error& error) {
        if (error.kind() != ErrorKind::numerical_failure)
            throw;
        return rejected(eigensolver);
    }
    if (!finite(u))
        return rejected(eigensolver);
    R smallest = math::abs(eigenvalues(0));
    largest = smallest;
    for (Index j = 1; j <= count; ++j) {
        const R magnitude = math::abs(eigenvalues(j));
        smallest = std::min(smallest, magnitude);
        largest = std::max(largest, magnitude);
    }
    if (!positive(largest) || smallest / largest <= conditioning_limit)
        return rejected(ill_conditioned);
    Vector<R> z(count + 1);
    for (Index j = 0; j <= count; ++j) {
        const R value = u(count, j) / eigenvalues(j);
        for (Index i = 0; i <= count; ++i)
            z(i) += u(i, j) * value;
    }
    if (!detail::affine_ok(z, affine_limit))
        return rejected(affine_sum);
    if (!detail::backward_error_ok(a, z, conditioning_limit))
        return rejected(backward_error);
    Vector<R> coefficients(count);
    for (Index m = 0; m < count; ++m)
        coefficients(m) = z(m);
    return {accepted, std::move(coefficients)};
}

#define MAHOQC_INSTANTIATE_EXTRAPOLATION(Real)                                                     \
    template Extrapolation<Real> extrapolate<Real>(linalg::ConstMatrixView<Real>, const Real&,     \
                                                   const Real&);                                   \
    template bool detail::affine_ok(const Vector<Real>&, const Real&);                             \
    template bool detail::backward_error_ok(const Matrix<Real>&, const Vector<Real>&, const Real&)
MAHOQC_INSTANTIATE_EXTRAPOLATION(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_EXTRAPOLATION(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_EXTRAPOLATION(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_EXTRAPOLATION(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_EXTRAPOLATION

} // namespace mahoqc::scf
