#include "slices.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/linalg/operations.hpp"
#include <set>

namespace mahoqc::posthf::detail {
namespace {
using linalg::Matrix;
using enum linalg::Transpose;

template <RealScalar R>
Matrix<R> multiply(const Matrix<R>& a, const Matrix<R>& b, bool left = false, bool right = false) {
    Matrix<R> out(left ? a.columns() : a.rows(), right ? b.rows() : b.columns());
    linalg::multiply(left ? transpose : none, right ? transpose : none, R(1), a, b, R(0), out);
    return out;
}

// The dots that produce coefficients, with the place of a value that is not finite. A product
// lost to underflow counts as zero.
template <RealScalar R>
void accumulate(R& sum, const R& x, const R& y, const char* stage, Index i, Index p, Index u) {
    const R term = x * y;
    sum += term;
    if (!math::is_finite(term) || !math::is_finite(sum))
        throw Error(ErrorKind::numerical_failure,
                    std::string("MP2 ") + stage + " range failure at row " + std::to_string(i) +
                        ", MO column " + std::to_string(p) + ", contracted index " + std::to_string(u));
}

template <RealScalar R> void check(const char* name, const R& squared, const R& gate) {
    const R norm = math::sqrt(squared);
    if (!math::is_finite(norm) || !(norm <= gate))
        throw Error(ErrorKind::numerical_failure, std::string("MP2 ") + name +
                                                      " defect=" + format_decimal(norm) +
                                                      " gate=" + format_decimal(gate));
}

// SYM-EQ-010: the supplied actions are in X, not the adapted frame B.
template <RealScalar R>
void projector(const symmetry::Adaptation<R>& a, const Matrix<R>& y, Columns ids,
               const char* name) {
    if (ids.empty())
        return;
    const Index n = y.rows(), count = std::ssize(ids);
    Matrix<R> selected(n, count);
    Index col = 0;
    for (Index p : ids) {
        for (Index i = 0; i < n; ++i)
            selected(i, col) = y(i, p);
        ++col;
    }
    const auto p = multiply(selected, selected, false, true);
    const R limit = math::max(allowance<R>(product(2, n)), a.invariance) *
                    math::sqrt(math::from_integer<R>(count));
    for (const auto& [action, scale] : a.checks) {
        mapping(scale >= 1 && action.rows() == n && action.columns() == n);
        const auto ap = multiply(action, p), pa = multiply(p, action);
        R squared = 0;
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n; ++i) {
                const R d = ap(i, j) - pa(i, j);
                squared += d * d;
            }
        check<R>(name, squared, limit * math::from_integer<R>(scale));
    }
}

// SYM-EQ-009, including positive modes below the SCF cutoff.
template <RealScalar R>
void reconstruction(linalg::ConstMatrixView<R> s, const Matrix<R>& c, const Matrix<R>& fused,
                    const R& metric) {
    const Index k = c.rows(), n = c.columns();
    Matrix<R> root(k, k), delta(k, n);
    for (Index j = 0; j < k; ++j)
        for (Index i = 0; i < k; ++i)
            root(i, j) = s(i, j);
    linalg::Vector<R> eigen(k);
    linalg::symmetric_eigen(root, eigen);
    for (Index j = 0; j < k; ++j) {
        const R w = math::sqrt(math::max(R(0), eigen(j)));
        for (Index i = 0; i < k; ++i)
            root(i, j) *= w;
    }
    for (Index p = 0; p < n; ++p)
        for (Index i = 0; i < k; ++i)
            delta(i, p) = fused(i, p) - c(i, p);
    const auto residual = multiply(root, delta, true);
    R squared = 0;
    for (Index p = 0; p < n; ++p)
        for (Index i = 0; i < k; ++i)
            squared += residual(i, p) * residual(i, p);
    check<R>("slice reconstruction", squared,
             math::max(allowance<R>(k), metric) * math::sqrt(math::from_integer<R>(n)));
}
} // namespace

template <RealScalar R>
SpinSlices<R> slices(linalg::ConstMatrixView<R> overlap, const Matrix<R>& c, Index occupied,
                     Columns frozen, const symmetry::Adaptation<R>* adapted,
                     std::span<const scf::OrbitalLabel> labels) {
    const Index k = c.rows(), n = c.columns();
    mapping(n > 0 && n <= k && occupied >= 0 && occupied <= n && overlap.rows() == k &&
            overlap.columns() == k);
    const std::set<Index> core(frozen.begin(), frozen.end());
    mapping(core.size() == frozen.size() &&
            (core.empty() || (*core.begin() >= 0 && *core.rbegin() < occupied)));
    SpinSlices<R> out;
    std::vector<Index> all, active, virt;
    auto gather = [&](Index p, std::size_t t) {
        if (p >= occupied) {
            virt.push_back(p);
            out.particles[t].push_back(p);
        } else {
            all.push_back(p);
            if (!core.contains(p)) {
                active.push_back(p);
                out.holes[t].push_back(p);
            }
        }
    };
    if (!adapted) {
        mapping(labels.empty());
        for (Index p = 0; p < n; ++p)
            gather(p, 0);
        out.coefficients = c.clone();
        return out;
    }
    const symmetry::Adaptation<R>& a = *adapted;
    mapping(std::ssize(labels) == n && !a.checks.empty() && a.frame.rows() == k &&
            a.frame.columns() == n && a.retained.rows() == n && a.retained.columns() == n &&
            a.coefficients.rows() == k && a.coefficients.columns() == n);
    for (const R* x : {&a.metric, &a.invariance})
        mapping(math::is_finite(*x) && *x >= 0 && *x < R(1) / R(4));
    Index offset = 0;
    for (const auto& b : a.blocks) {
        mapping(b.offset == offset && b.dimension > 0 && b.copies >= 0 &&
                b.copies <= (n - offset) / b.dimension);
        offset += b.dimension * b.copies;
    }
    mapping(offset == n);
    std::vector<Index> copies(a.blocks.size());
    for (Index p = 0; p < n;) {
        const auto t = labels.data()[p].species;
        mapping(t < a.blocks.size());
        const auto& b = a.blocks[t];
        mapping(copies[t] < b.copies && b.dimension <= n - p);
        for (Index r = 0; r < b.dimension; ++r) {
            const scf::OrbitalLabel& label = labels.data()[p + r];
            mapping(label.species == t && label.copy == copies[t] && label.row == r &&
                    ((p < occupied) == (p + r < occupied)));
            if (core.contains(p) != core.contains(p + r))
                throw Error(ErrorKind::invalid_input, "MP2 cut splits a symmetry copy",
                            "mp2.frozen_core");
            gather(p + r, t);
        }
        ++copies[t];
        p += b.dimension;
    }
    Matrix<R> sc(k, n), y(n, n);
    for (Index p = 0; p < n; ++p) {
        for (Index i = 0; i < k; ++i)
            for (Index u = 0; u < k; ++u)
                accumulate(sc(i, p), overlap(i, u), c(u, p), "SC", i, p, u);
    }
    // The sums above only find values that are not finite. A weak orbital has a small S C that
    // an ordinary product loses (SCF-EQ-104).
    sc = linalg::multiply_accurate<R>(overlap, c);
    for (Index p = 0; p < n; ++p)
        for (Index i = 0; i < n; ++i)
            for (Index u = 0; u < k; ++u)
                accumulate(y(i, p), a.frame(u, i), sc(u, p), "X^T SC", i, p, u);
    projector(a, y, all, "occupied projector");
    projector(a, y, frozen, "frozen projector");
    projector(a, y, active, "active projector");
    projector(a, y, virt, "virtual projector");
    Matrix<R> l(n, n);
    for (Index p = 0; p < n; ++p)
        for (Index i = 0; i < n; ++i)
            for (Index u = 0; u < n; ++u)
                accumulate(l(i, p), a.retained(u, i), y(u, p), "U^T Y", i, p, u);
    R outside = 0;
    for (Index p = 0; p < n; ++p) {
        const auto& b = a.blocks[labels.data()[p].species];
        for (Index u = 0; u < n; ++u)
            if (u < b.offset || u >= b.offset + b.dimension * b.copies)
                outside += l(u, p) * l(u, p);
    }
    check<R>("off-species leakage", outside, allowance<R>(std::max(k, product(2, n))));
    // MP2-EQ-109,110. Gather by original MO ID. All realified rows
    // participate, including the off-row imaginary blocks of SYM-EQ-110.
    out.coefficients = Matrix<R>(k, n);
    for (Index p = 0; p < n; ++p) {
        const auto& b = a.blocks[labels.data()[p].species];
        for (Index u = b.offset; u < b.offset + b.dimension * b.copies; ++u)
            for (Index i = 0; i < k; ++i)
                accumulate(out.coefficients(i, p), a.coefficients(i, u), l(u, p), "fusion", i, p, u);
    }
    reconstruction(overlap, c, out.coefficients, a.metric);
    return out;
}
template <RealScalar R>
using Gather = SpinSlices<R>(linalg::ConstMatrixView<R>, const Matrix<R>&, Index, Columns,
                             const symmetry::Adaptation<R>*, std::span<const scf::OrbitalLabel>);
template Gather<Binary32> slices<Binary32>;
template Gather<Binary64> slices<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template Gather<Binary128> slices<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Gather<MultiPrecision> slices<MultiPrecision>;
#endif
} // namespace mahoqc::posthf::detail
