#pragma once
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/thin_svd.hpp"
#include "mahoqc/symmetry/geometry.hpp"
#include <algorithm>
#include <bit>
#include <map>
#include <numeric>
#include <set>

namespace mahoqc::symmetry::detail {
using linalg::Matrix;
using linalg::Vector;
using math::from_integer;
// Keep dimensions and arithmetic signed. Convert only at STL boundaries.
inline std::size_t slot(Index i) {
    if (i < 0)
        throw Error(ErrorKind::internal_error, "Negative symmetry index");
    return static_cast<std::size_t>(i);
}
inline void require(bool ok, const std::string& reason) {
    if (!ok)
        throw Error(ErrorKind::numerical_failure, reason);
}
inline void compatible(bool ok, const std::string& reason) {
    if (!ok)
        throw Error(ErrorKind::invalid_input, reason, "system.geometry");
}
template <RealScalar Real> Real gate(Index q) {
    const Real x = from_integer<Real>(q) * scalar_traits<Real>::epsilon();
    require(x > 0 && Real(129) * x < 1,
            "Insufficient resolution for " + std::to_string(q) + " terms");
    return Real(32) * x / (Real(1) - x);
}
template <RealScalar Real> Real dot(const Site<Real>& x, const Site<Real>& y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}
template <RealScalar Real> Site<Real> cross(const Site<Real>& x, const Site<Real>& y) {
    return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}
template <RealScalar Real> Site<Real> scale(Site<Real> x, const std::type_identity_t<Real>& s) {
    for (Real& a : x)
        a *= s;
    return x;
}
template <RealScalar Real> Site<Real> add(Site<Real> x, const Site<Real>& y) {
    for (Index i = 0; i < 3; ++i)
        x[slot(i)] += y[slot(i)];
    return x;
}
template <RealScalar Real> Site<Real> sub(Site<Real> x, const Site<Real>& y) {
    for (Index i = 0; i < 3; ++i)
        x[slot(i)] -= y[slot(i)];
    return x;
}
template <RealScalar Real> Real norm(const Site<Real>& x) {
    Real m = 0;
    for (const Real& a : x) {
        require(math::is_finite(a), "Nonfinite site");
        m = math::max(m, math::abs(a));
    }
    if (m == 0)
        return Real(0);
    Site<Real> y = x;
    for (Real& a : y)
        a /= m;
    const Real r = m * math::sqrt(dot(y, y));
    require(math::is_finite(r), "Site norm overflow");
    return r;
}
template <RealScalar Real> Site<Real> unit(const Site<Real>& x) {
    const Real r = norm(x);
    require(r > 0, "Zero axis");
    return scale(x, Real(1) / r);
}
template <RealScalar Real> Frame<Real> identity() {
    Frame<Real> a{};
    for (Index i = 0; i < 3; ++i)
        a[slot(i)][slot(i)] = 1;
    return a;
}
template <RealScalar Real> Site<Real> transform(const Frame<Real>& a, const Site<Real>& x) {
    return add(add(scale(a[0], x[0]), scale(a[1], x[1])), scale(a[2], x[2]));
}
template <RealScalar Real> Frame<Real> product(const Frame<Real>& a, const Frame<Real>& b) {
    return {transform(a, b[0]), transform(a, b[1]), transform(a, b[2])};
}
template <RealScalar Real> Frame<Real> transpose(Frame<Real> a) {
    for (Index i = 0; i < 3; ++i)
        for (Index j = 0; j < i; ++j)
            std::swap(a[slot(i)][slot(j)], a[slot(j)][slot(i)]);
    return a;
}
template <RealScalar Real> Real defect(const Frame<Real>& a, const Frame<Real>& b) {
    Real d = 0;
    for (Index i = 0; i < 3; ++i) {
        const Site<Real> x = sub(a[slot(i)], b[slot(i)]);
        d += dot(x, x);
    }
    return math::sqrt(d);
}
template <RealScalar Real> Site<Real> column(const Matrix<Real>& a, Index i) {
    return {a(0, i), a(1, i), a(2, i)};
}
template <RealScalar Real> Site<Real> off_axis(const Site<Real>& x, const Site<Real>& z) {
    return sub(x, scale(z, dot(z, x)));
}
template <RealScalar Real, class F> Site<Real> sum(Index lo, Index hi, const F& term) {
    if (hi - lo == 1)
        return term(lo);
    const Index mid = lo + (hi - lo) / 2;
    return add(sum<Real>(lo, mid, term), sum<Real>(mid, hi, term));
}
template <RealScalar Real> Site<Real> centroid(const system::Molecule<Real>& mol) {
    const auto& atoms = mol.nuclei();
    const Site<Real>& anchor = atoms.front().position;
    const Index n = std::ssize(atoms);
    return add(anchor,
               scale(sum<Real>(0, n, [&](Index i) { return sub(atoms[slot(i)].position, anchor); }),
                     Real(1) / from_integer<Real>(n)));
}
// The Frobenius residual also bounds its spectral norm. Check both singular frames.
template <RealScalar Real>
linalg::ThinSvd<Real> svd(const Matrix<Real>& a, Real* measured = nullptr) {
    auto d = linalg::thin_svd<Real>(a);
    const Index k = d.values.size();
    const Real limit = gate<Real>(std::max(a.rows(), a.columns()));
    Real residual = 0, left = 0, right = 0;
    for (Index i = 0; i < a.rows(); ++i)
        for (Index j = 0; j < a.columns(); ++j) {
            Real s = a(i, j);
            for (Index h = 0; h < k; ++h)
                s -= d.left(i, h) * d.values(h) * d.right_transpose(h, j);
            residual += s * s;
        }
    for (Index i = 0; i < k; ++i)
        for (Index j = 0; j < k; ++j) {
            Real l = i == j ? -1 : 0, r = l;
            for (Index h = 0; h < a.rows(); ++h)
                l += d.left(h, i) * d.left(h, j);
            for (Index h = 0; h < a.columns(); ++h)
                r += d.right_transpose(i, h) * d.right_transpose(j, h);
            left += l * l;
            right += r * r;
        }
    require(math::sqrt(residual) <= limit * d.values(0) && math::sqrt(left) <= limit &&
                math::sqrt(right) <= limit,
            "SVD residual or orthogonality failure");
    if (measured)
        *measured =
            math::max(math::sqrt(math::max(left, right)),
                      d.values(0) == 0 ? Real(0) : Real(math::sqrt(residual) / d.values(0)));
    return d;
}
inline std::string label(const Indices& map) {
    std::string result = "[";
    for (Index i : map)
        result += " " + std::to_string(i);
    return result + "]";
}
template <RealScalar Real>
Frame<Real> polar(const Matrix<Real>& a, bool full, const std::string& map = {}) {
    const auto d = svd(a);
    const Index k = a.columns();
    if (full)
        require(d.values(k - 1) > Real(4) * gate<Real>(3) * d.values(0),
                "Unresolved shared polar frame: map " + map +
                    " gap=" + format_decimal(d.values(k - 1)) +
                    " gate=" + format_decimal(Real(Real(4) * gate<Real>(3) * d.values(0))));
    Frame<Real> q{};
    for (Index j = 0; j < k; ++j)
        for (Index i = 0; i < k; ++i)
            q[slot(j)] = add(q[slot(j)], scale(column(d.left, i), d.right_transpose(i, j)));
    if (k == 2)
        q[2] = unit(cross(q[0], q[1]));
    return q;
}
inline Indices sequence(Index n) {
    Indices p(slot(n));
    std::iota(p.begin(), p.end(), Index(0));
    return p;
}
inline Indices compose(const Indices& a, Indices b) {
    for (Index& i : b)
        i = a[slot(i)];
    return b;
}
} // namespace mahoqc::symmetry::detail
