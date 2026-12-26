#include "mahoqc/linalg/metric.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/linalg/detail/checks.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>

namespace mahoqc::linalg {

namespace {
// Subtracts one from the diagonal of a Gram matrix and takes the Frobenius norm.
template <RealScalar Real> std::optional<Real> unit_defect(Matrix<Real>& gram) {
    Real largest(0), sum(0);
    for (Index j = 0; j < gram.columns(); ++j) {
        gram(j, j) -= Real(1);
        for (Index i = 0; i < gram.rows(); ++i) {
            if (!math::is_finite(gram(i, j))) {
                return std::nullopt;
            }
            largest = math::max(largest, Real(math::abs(gram(i, j))));
        }
    }
    if (largest == Real(0)) {
        return largest;
    }
    for (Index j = 0; j < gram.columns(); ++j) {
        for (Index i = 0; i < gram.rows(); ++i) {
            const Real x = gram(i, j) / largest;
            sum += x * x;
        }
    }
    const Real norm = largest * math::sqrt(sum);
    return math::is_finite(norm) ? std::optional<Real>(norm) : std::nullopt;
}
} // namespace

template <RealScalar Real>
Matrix<Real> multiply_accurate(ConstMatrixView<Real> left, ConstMatrixView<Real> right) {
    const Index m = left.rows(), inner = left.columns(), n = right.columns();
    if (right.rows() != inner) {
        detail::fail("linalg: multiply_accurate: inner dimensions differ");
    }
    Matrix<Real> result(m, n);
    std::vector<Real> low(static_cast<std::size_t>(m));
    for (Index j = 0; j < n; ++j) {
        std::fill(low.begin(), low.end(), Real(0));
        for (Index l = 0; l < inner; ++l) {
            const Real& factor = right(l, j);
            for (Index i = 0; i < m; ++i) {
                // The rounding errors of the product and of the sum. Both are exact if no
                // intermediate result overflows or underflows: the error of a product can
                // underflow although the product is normal (SCF-AS-002). Their sum is rounded.
                Real& sum = result(i, j);
                const Real term = left(i, l) * factor;
                const Real product_error = math::fma(left(i, l), factor, Real(-term));
                const Real next = sum + term;
                const Real added = next - sum;
                const Real kept = next - added;
                const Real sum_error = Real(sum - kept) + Real(term - added);
                low[static_cast<std::size_t>(i)] += product_error + sum_error;
                sum = next;
            }
        }
        for (Index i = 0; i < m; ++i) {
            result(i, j) += low[static_cast<std::size_t>(i)];
        }
    }
    return result;
}

template <RealScalar Real>
std::optional<Real> gram_defect(ConstMatrixView<Real> vectors, ConstMatrixView<Real> image) {
    const Index n = vectors.columns();
    if (image.rows() != vectors.rows() || image.columns() != n) {
        detail::fail("linalg: gram_defect: the shapes differ");
    }
    Matrix<Real> error(n, n);
    multiply(Transpose::transpose, Transpose::none, Real(1), vectors, image, Real(0), error);
    return unit_defect<Real>(error);
}

namespace {
template <RealScalar Real>
MetricFrame<Real> measured(ConstMatrixView<Real> s, Matrix<Real> x, Matrix<Real>& error) {
    Matrix<Real> image = multiply_accurate<Real>(s, x);
    error = Matrix<Real>(x.columns(), x.columns());
    multiply(Transpose::transpose, Transpose::none, Real(1), x, image, Real(0), error);
    const std::optional<Real> defect = unit_defect<Real>(error);
    if (!defect) {
        throw Error(ErrorKind::numerical_failure, "linalg: orthonormalize: nonfinite Gram matrix");
    }
    return {std::move(x), std::move(image), *defect};
}
} // namespace

template <RealScalar Real>
MetricFrame<Real> orthonormalize(ConstMatrixView<Real> metric, Matrix<Real> vectors,
                                 const Real& target) {
    Matrix<Real> error;
    auto best = measured<Real>(metric, std::move(vectors), error);
    for (int step = 0; step < 2 && (step == 0 || best.defect > target); ++step) {
        // The update is formed first and subtracted once (SCF-EQ-106). Halving is exact. The
        // result takes the place of the update, so that no further frame is held.
        Matrix<Real> x(best.vectors.rows(), best.vectors.columns()), next_error;
        multiply(Transpose::none, Transpose::none, Real(1), best.vectors, error, Real(0), x);
        for (Index j = 0; j < x.columns(); ++j) {
            for (Index i = 0; i < x.rows(); ++i) {
                x(i, j) = best.vectors(i, j) - x(i, j) / Real(2);
            }
        }
        auto next = measured<Real>(metric, std::move(x), next_error);
        if (!(next.defect < best.defect)) {
            break;
        }
        best = std::move(next);
        error = std::move(next_error);
    }
    return best;
}

namespace {
// The condition number of the retained eigenvalues, if the spectrum allows any limit.
template <RealScalar Real>
std::optional<Real> condition_number(ConstVectorView<Real> eigenvalues, Index rank) {
    const Index k = eigenvalues.size();
    if (rank < 1 || rank > k) {
        return std::nullopt;
    }
    for (Index i = 0; i < k; ++i) {
        if (!math::is_finite(eigenvalues(i)) || (i > 0 && eigenvalues(i) < eigenvalues(i - 1))) {
            return std::nullopt;
        }
    }
    if (!(eigenvalues(k - rank) > Real(0)) ||
        !(math::from_integer<Real>(k) * scalar_traits<Real>::epsilon() < Real(1))) {
        return std::nullopt;
    }
    return eigenvalues(k - 1) / eigenvalues(k - rank);
}

template <RealScalar Real> std::optional<Real> below_quarter(const Real& limit) {
    return limit < Real(1) / Real(4) ? std::optional<Real>(limit) : std::nullopt;
}
} // namespace

template <RealScalar Real>
std::optional<Real> metric_limit(ConstVectorView<Real> eigenvalues, Index rank) {
    const auto condition = condition_number<Real>(eigenvalues, rank);
    if (!condition) {
        return std::nullopt;
    }
    const Real e = scalar_traits<Real>::epsilon();
    const Real x = math::from_integer<Real>(eigenvalues.size()) * e; // below one
    const Real linear = Real(32) * x / (Real(1) - x);
    return below_quarter<Real>(math::max(linear, Real(Real(8) * e * math::sqrt(*condition))));
}

template <RealScalar Real>
std::optional<Real> invariance_limit(ConstVectorView<Real> eigenvalues, Index rank) {
    const auto condition = condition_number<Real>(eigenvalues, rank);
    if (!condition) {
        return std::nullopt;
    }
    return below_quarter<Real>(scalar_traits<Real>::epsilon() * *condition);
}

#define MAHOQC_INSTANTIATE_METRIC(Real)                                                            \
    template Matrix<Real> multiply_accurate<Real>(ConstMatrixView<Real>, ConstMatrixView<Real>);   \
    template std::optional<Real> gram_defect<Real>(ConstMatrixView<Real>, ConstMatrixView<Real>); \
    template MetricFrame<Real> orthonormalize<Real>(ConstMatrixView<Real>, Matrix<Real>,           \
                                                    const Real&);                                  \
    template std::optional<Real> metric_limit<Real>(ConstVectorView<Real>, Index);                 \
    template std::optional<Real> invariance_limit<Real>(ConstVectorView<Real>, Index);
MAHOQC_INSTANTIATE_METRIC(std::type_identity_t<Binary32>)
MAHOQC_INSTANTIATE_METRIC(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_METRIC(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_METRIC(std::type_identity_t<MultiPrecision>)
#endif
#undef MAHOQC_INSTANTIATE_METRIC

} // namespace mahoqc::linalg
