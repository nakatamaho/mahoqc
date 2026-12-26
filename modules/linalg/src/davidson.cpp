#include "mahoqc/linalg/davidson.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <limits>
#include <type_traits>

namespace mahoqc::linalg {
namespace {

[[noreturn]] void failure(const std::string& reason) {
    throw Error(ErrorKind::numerical_failure, "symmetric eigensolver: " + reason);
}

// Scale before squaring, including for small residuals.
template <RealScalar R> R norm(ConstVectorView<R> x) {
    R scale(0), sum(0);
    for (Index i = 0; i < x.size(); ++i) {
        if (!math::is_finite(x(i)))
            failure("nonfinite vector element");
        scale = math::max(scale, math::abs(x(i)));
    }
    if (scale == 0)
        return scale;
    for (Index i = 0; i < x.size(); ++i) {
        const R t = x(i) / scale;
        sum += t * t;
    }
    const R length = scale * math::sqrt(sum);
    if (!math::is_finite(length))
        failure("norm overflow");
    return length;
}

template <RealScalar R>
void combine(const Matrix<R>& basis, ConstVectorView<R> weights, VectorView<R> out) {
    for (Index i = 0; i < out.size(); ++i) {
        R value(0);
        for (Index j = 0; j < weights.size(); ++j)
            value += basis(i, j) * weights(j);
        out(i) = value;
    }
}

// Project first, then classical Gram-Schmidt twice. Never remove a converged
// direction from this basis: a diagonal inverse can put it back into t.
template <RealScalar R>
bool append(const DavidsonOperator<R>& op, Matrix<R>& basis, Index& m, VectorView<R> x,
            const R& cutoff) {
    const R original = norm<R>(x);
    if (op.project)
        op.project(x);
    const R projected = norm<R>(x);
    if (projected == 0 || projected < cutoff * original)
        return false;
    Vector<R> coefficients(m);
    for (int pass = 0; pass < 2; ++pass) {
        for (Index j = 0; j < m; ++j) {
            R dot(0);
            for (Index i = 0; i < x.size(); ++i)
                dot += basis(i, j) * x(i);
            coefficients(j) = dot;
        }
        for (Index j = 0; j < m; ++j) {
            for (Index i = 0; i < x.size(); ++i)
                x(i) -= basis(i, j) * coefficients(j);
        }
    }
    const R length = norm<R>(x);
    if (length == 0 || length < cutoff * projected)
        return false;
    for (Index i = 0; i < x.size(); ++i)
        basis(i, m) = x(i) / length;
    ++m;
    return true;
}

// DAV-EQ-002. The projector in append acts on the preconditioned vector.
template <RealScalar R>
void correct(ConstVectorView<R> diagonal, const R& shift, const R& theta, const R& cutoff,
             VectorView<R> residual) {
    const R guard = cutoff * math::max(R(1), math::abs(theta));
    for (Index i = 0; i < diagonal.size(); ++i) {
        const R gap = (diagonal(i) - shift) - theta;
        if (!math::is_finite(gap))
            failure("nonfinite preconditioner gap");
        const R magnitude = math::max(guard, math::abs(gap));
        residual(i) = gap < 0 ? R(residual(i) / magnitude) : R(-residual(i) / magnitude);
    }
}
} // namespace

template <RealScalar R> void normalize_root(VectorView<R> x) {
    R length = norm<R>(x);
    if (length == 0)
        failure("zero root");
    Index pivot = 0;
    for (Index i = 1; i < x.size(); ++i) {
        if (math::abs(x(i)) > math::abs(x(pivot)))
            pivot = i;
    }
    if (x(pivot) < 0)
        length = -length;
    for (Index i = 0; i < x.size(); ++i)
        x(i) /= length;
}

template <RealScalar R>
R eigen_residual(ConstVectorView<R> x, const R& value, VectorView<R> image) {
    if (image.size() != x.size())
        throw Error(ErrorKind::internal_error, "wrong eigenvector size");
    for (Index i = 0; i < x.size(); ++i)
        image(i) -= value * x(i);
    return norm<R>(image);
}

template <RealScalar R>
Eigenpairs<R> davidson(const DavidsonOperator<R>& op, const DavidsonOptions<R>& o,
                       std::function<void(Index, VectorView<R>)> candidate) {
    const Index n = op.diagonal.size(), roots = o.roots;
    if (!op.apply || !candidate || roots < 1 || roots > o.starts || o.starts > o.dimension ||
        o.dimension > n || o.max_iterations < 1 || !math::is_finite(o.shift) ||
        !math::is_finite(o.residual) || !math::is_finite(o.energy_change) || o.residual <= 0 ||
        o.energy_change <= 0) {
        throw Error(ErrorKind::internal_error, "invalid Davidson arguments");
    }
    for (Index i = 0; i < n; ++i) {
        if (!math::is_finite(op.diagonal(i)))
            failure("nonfinite diagonal");
    }
    const Index limit = std::numeric_limits<Index>::max();
    if (roots > limit / 8)
        throw Error(ErrorKind::unsupported, "Davidson root count overflow");
    const Index cap = std::min(o.dimension, std::max(Index{24}, 8 * roots));
    if (cap > limit / n)
        throw Error(ErrorKind::unsupported, "Davidson storage overflow");
    if (o.starts > cap)
        throw Error(ErrorKind::internal_error, "too many Davidson starts");
    const R cutoff = math::sqrt(scalar_traits<R>::epsilon());
    Matrix<R> basis(n, cap);
    Vector<R> x(n), image(n), previous(roots);
    Index m = 0;
    for (Index i = 0; i < n && m < o.starts; ++i) {
        candidate(i, x.view());
        append(op, basis, m, x.view(), cutoff);
    }
    candidate = {};
    if (m < roots)
        failure("only " + std::to_string(m) + " independent starts");
    Matrix<R> products(n, cap);
    Index ready = 0, calls = 0, largest = 0;
    const auto apply = [&](ConstVectorView<R> v, VectorView<R> y) {
        if (calls == limit)
            throw Error(ErrorKind::unsupported, "Davidson application count overflow");
        op.apply(v, y, o.shift);
        ++calls;
        for (Index i = 0; i < n; ++i) {
            if (!math::is_finite(y(i)))
                failure("nonfinite operator image");
        }
    };
    for (Index step = 0; step < o.max_iterations; ++step) {
        largest = std::max(largest, m);
        for (; ready < m; ++ready)
            apply(basis.column(ready), products.column(ready));
        // DAV-EQ-001. Freeze the Ritz space while appending this block.
        const Index width = m;
        Matrix<R> z(width, width);
        Vector<R> theta(width);
        multiply(Transpose::transpose, Transpose::none, R(1), basis.block(0, 0, n, width),
                 products.block(0, 0, n, width), R(0), z.view());
        symmetric_eigen(z.view(), theta.view());
        bool stationary = step != 0;
        R worst(0);
        for (Index k = 0; k < roots; ++k) {
            if (math::abs<R>(theta(k) - previous(k)) > o.energy_change)
                stationary = false;
            previous(k) = theta(k);
            combine<R>(basis, z.column(k), x.view());
            combine<R>(products, z.column(k), image.view());
            const R error = eigen_residual<R>(x.view(), theta(k), image.view());
            worst = math::max(worst, error);
            if (error > o.residual && m < cap) {
                correct(op.diagonal, o.shift, theta(k), cutoff, image.view());
                append(op, basis, m, image.view(), cutoff);
            }
        }
        if (worst <= o.residual) {
            if (!stationary)
                continue;
            products = {};
            Eigenpairs<R> result{Vector<R>(roots), Vector<R>(roots), Matrix<R>(n, roots)};
            for (Index k = 0; k < roots; ++k) {
                const auto v = result.vectors.column(k);
                combine<R>(basis, z.column(k), v);
                normalize_root(v);
                apply(v, image.view());
                result.residuals(k) = eigen_residual<R>(v, theta(k), image.view());
                if (result.residuals(k) > o.residual)
                    failure("fresh Davidson residual " + format_decimal(result.residuals(k)));
                result.values(k) = theta(k) + o.shift;
                if (!math::is_finite(result.values(k)))
                    failure("restored energy overflow");
            }
            result.iterations = step + 1;
            result.applications = calls;
            result.largest_subspace = largest;
            return result;
        }
        if (width == cap && cap < o.dimension) {
            // Images are dead; reuse their columns for the thick restart.
            const Index keep = std::min(2 * roots, width);
            m = ready = 0;
            for (Index k = 0; k < keep; ++k) {
                combine<R>(basis, z.column(k), x.view());
                if (!append(op, products, m, x.view(), cutoff))
                    failure("dependent restart vector");
            }
            std::swap(basis, products);
        } else if (m == width) {
            failure("Davidson stagnation at residual " + format_decimal(worst));
        }
    }
    throw Error(ErrorKind::not_converged, "Davidson iteration limit reached");
}

#define MAHOQC_DAVIDSON(R)                                                                         \
    template void normalize_root<R>(VectorView<R>);                                                \
    template R eigen_residual<R>(ConstVectorView<R>, const R&, VectorView<R>);                     \
    template Eigenpairs<R> davidson<R>(const DavidsonOperator<R>&, const DavidsonOptions<R>&,      \
                                       std::function<void(Index, VectorView<R>)>)
MAHOQC_DAVIDSON(std::type_identity_t<Binary32>);
MAHOQC_DAVIDSON(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_DAVIDSON(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_DAVIDSON(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_DAVIDSON
} // namespace mahoqc::linalg
