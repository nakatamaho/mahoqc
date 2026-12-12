#pragma once
#include "mahoqc/symmetry/species.hpp"
#include "math.hpp"

namespace mahoqc::symmetry::detail {
template <RealScalar R> R number(Index n) { return from_integer<R>(n); }
// Dot products used to construct small unit-scale models can be much
// longer than the subsequent products on those models.
template <RealScalar R, class Term> R balanced(Index begin, Index end, const Term& term) {
    if (end - begin == 1)
        return term(begin);
    const Index mid = begin + (end - begin) / 2;
    return balanced<R>(begin, mid, term) + balanced<R>(mid, end, term);
}
template <RealScalar R> Matrix<R> eye(Index n) {
    Matrix<R> a(n, n);
    for (Index i = 0; i < n; ++i)
        a(i, i) = 1;
    return a;
}
template <RealScalar R>
Matrix<R> mm(const Matrix<R>& a, const Matrix<R>& b, bool left = false, bool right = false) {
    using enum linalg::Transpose;
    Matrix<R> c(left ? a.columns() : a.rows(), right ? b.rows() : b.columns());
    linalg::multiply(left ? transpose : none, right ? transpose : none, R(1), a.view(), b.view(),
                     R(0), c.view());
    return c;
}
template <RealScalar R> R frob(const Matrix<R>& a) {
    R s = 0;
    for (Index i = 0; i < a.rows() * a.columns(); ++i)
        s += a.data()[i] * a.data()[i];
    require(math::is_finite(s), "Nonfinite matrix norm");
    return math::sqrt(s);
}
template <RealScalar R>
void accumulate(Matrix<R>& a, const Matrix<R>& b, const std::type_identity_t<R>& factor) {
    require(a.rows() == b.rows() && a.columns() == b.columns(), "Incompatible action dimensions");
    for (Index i = 0; i < a.rows() * a.columns(); ++i)
        a.data()[i] += factor * b.data()[i];
}
template <RealScalar R> Matrix<R> difference(Matrix<R> a, const Matrix<R>& b) {
    accumulate(a, b, R(-1));
    return a;
}
template <RealScalar R> Matrix<R> columns(const Matrix<R>& a, Index start, Index count) {
    Matrix<R> b(a.rows(), count);
    for (Index j = 0; j < count; ++j)
        for (Index i = 0; i < a.rows(); ++i)
            b(i, j) = a(i, start + j);
    return b;
}
template <RealScalar R> R trace(const Matrix<R>& a) {
    R t = 0;
    for (Index j = 0; j < a.columns(); ++j)
        t += a(j, j);
    return t;
}
template <RealScalar R> R skew_norm(const Matrix<R>& a, int sign = -1) {
    auto b = a.clone();
    for (Index j = 0; j < a.columns(); ++j)
        for (Index i = 0; i < a.rows(); ++i)
            b(i, j) += R(sign) * a(j, i);
    return frob(b);
}
template <RealScalar R>
Vector<R> diagonalize(Matrix<R>& a, const R& allowance, bool relative = false) {
    require(a.rows() == a.columns() && a.rows() > 0 && skew_norm(a) <= allowance,
            "Non-symmetric spectral problem");
    Vector<R> values(a.rows());
    auto original = a.clone();
    linalg::symmetric_eigen(a.view(), values.view());
    auto residual = mm(original, a);
    for (Index i = 0; i < a.rows(); ++i)
        for (Index j = 0; j < a.columns(); ++j)
            residual(i, j) -= a(i, j) * values(j);
    R bound = relative ? R(gate<R>(a.rows()) *
                           math::max(math::abs(values(0)), math::abs(values(a.rows() - 1))))
                       : allowance;
    require(frob(residual) <= bound &&
                frob(difference(mm(a, a, true), eye<R>(a.rows()))) <= gate<R>(a.rows()),
            "Symmetric eigenpair defect");
    return values;
}
// Sorted values; reject a chain of small gaps as well as an intermediate gap.
template <RealScalar R, class F>
Indices clusters(Index n, const F& value, const R& allowance, R* minimum = nullptr) {
    Indices starts{0};
    for (Index i = 1; i < n; ++i) {
        R gap = value(i) - value(i - 1);
        if (gap > R(4) * allowance) {
            starts.push_back(i);
            if (minimum && (*minimum == 0 || gap < *minimum))
                *minimum = gap;
        } else
            require(gap >= 0 && value(i) - value(starts.back()) <= R(2) * allowance,
                    "Unresolved spectral or signature gap=" + format_decimal(gap) +
                        " allowance=" + format_decimal(allowance));
    }
    starts.push_back(n);
    return starts;
}
template <RealScalar R> Index integer(const R& value, Index maximum, const R& tolerance) {
    require(tolerance < R(1) / R(2) && math::is_finite(value), "Ambiguous integer recovery");
    for (Index i = 0; i <= maximum; ++i)
        if (math::abs(R(value - number<R>(i))) <= tolerance)
            return i;
    throw Error(ErrorKind::numerical_failure, "No admissible integer for " + format_decimal(value));
}
// Pivoted, twice reorthogonalized coordinate seeds. For complex spaces
// store each vector and its quarter turn consecutively in real doubling.
template <RealScalar R>
Matrix<R> seeds(Matrix<R> p, Index count, const R& tol, bool complex = false) {
    Index rows = p.rows(), n = complex ? rows / 2 : rows, step = complex ? 2 : 1;
    require(count >= 0 && count <= n, "Impossible projected rank");
    Matrix<R> w(rows, count * step);
    for (Index j = 0; j <= w.columns(); j += step) {
        if (j)
            for (int pass = 0; pass < 2; ++pass) {
                Matrix<R> prev = columns(w, j - step, step);
                accumulate(p, mm(prev, mm(prev, p, true)), R(-1));
            }
        Vector<R> norms(p.columns());
        R best = 0;
        for (Index k = 0; k < p.columns(); ++k) {
            R s = balanced<R>(0, rows, [&](Index i) -> R { return p(i, k) * p(i, k); });
            require(math::is_finite(s), "Nonfinite seed");
            norms(k) = math::sqrt(s);
            best = math::max(best, norms(k));
        }
        if (j == w.columns()) {
            require(best <= R(2) * tol, "Excess projected rank");
            break;
        }
        require(best > R(4) * tol, "Insufficient projected rank");
        Index pivot = 0;
        while (best - norms(pivot) > R(2) * tol)
            ++pivot;
        Vector<R> mod(n);
        best = 0;
        for (Index i = 0; i < n; ++i) {
            R x = p(i, pivot), y = complex ? p(i + n, pivot) : R(0);
            mod(i) = math::sqrt(R(x * x + y * y)) / norms(pivot);
            best = math::max(best, mod(i));
        }
        Index first = 0;
        while (best - mod(first) > R(2) * tol)
            ++first;
        R length = mod(first) * norms(pivot);
        require(length > 0, "Unresolved seed phase");
        R c = p(first, pivot) / length, s = complex ? R(p(first + n, pivot) / length) : R(0);
        for (Index i = 0; i < n; ++i) {
            R x = p(i, pivot) / norms(pivot),
              y = complex ? R(p(i + n, pivot) / norms(pivot)) : R(0);
            w(i, j) = x * c + y * s;
            if (complex) {
                w(i + n, j) = y * c - x * s;
                w(i, j + 1) = -w(i + n, j);
                w(i + n, j + 1) = w(i, j);
            }
        }
    }
    return w;
}
} // namespace mahoqc::symmetry::detail
