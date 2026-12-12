#pragma once
#include "group.hpp"

namespace mahoqc::symmetry::detail {
// Direct orientations for SYM-EQ-002. Keep ambiguous assignments until
// the guarded singular lower bound can be compared with the final cost.
template <RealScalar Real> struct AxisFit {
    std::vector<Site<Real>> basis;
    std::vector<Site<Real>> directions;
    Real lower = 0;
    std::string ambiguity;
};

template <RealScalar Real>
AxisFit<Real> extremal(const Matrix<Real>& rows_transposed, bool minimum) {
    const auto d = svd(rows_transposed);
    const Index n = d.values.size();
    const Real allowance = gate<Real>(std::max(Index(3), rows_transposed.columns())) * d.values(0);
    AxisFit<Real> result;
    // For a line, ignoring the discarded half-sums still gives a lower bound.
    for (Index i = minimum ? n - 1 : 1; i < n; ++i) {
        const Real lower = math::max(Real(0), Real(d.values(i) - allowance));
        result.lower += lower * lower;
    }
    const auto index = [&](Index i) -> Index { return minimum ? n - 1 - i : i; };
    result.directions.push_back(column(d.left, index(0)));
    Index count = 1;
    while (count < n) {
        const Real gap = math::abs(Real(d.values(index(count - 1)) - d.values(index(count))));
        const Real width = math::abs(Real(d.values(index(0)) - d.values(index(count))));
        if (gap > Real(4) * allowance)
            break;
        result.directions.push_back(column(d.left, index(count)));
        if (width > Real(2) * allowance) {
            result.ambiguity = "spectral gap=" + format_decimal(gap) +
                               " separation gate=" + format_decimal(Real(4 * allowance)) +
                               " width=" + format_decimal(width) +
                               " cluster gate=" + format_decimal(Real(2 * allowance));
            return result;
        }
        ++count;
    }
    if (count == 1)
        return result;
    // Canonical basis of the extremal space, independent of solver signs.
    for (const auto& lab : identity<Real>()) {
        Site<Real> x{};
        for (Index i = 0; i < count; ++i) {
            const auto v = column(d.left, index(i));
            x = add(x, scale(v, dot(v, lab)));
        }
        for (int pass = 0; pass < 2; ++pass)
            for (const auto& v : result.basis)
                x = off_axis(x, v);
        if (norm(x) > gate<Real>(3))
            result.basis.push_back(unit(x));
        if (std::ssize(result.basis) == count)
            return result;
    }
    result.ambiguity = "axis basis rank=" + std::to_string(result.basis.size()) +
                       " required=" + std::to_string(count) +
                       " gate=" + format_decimal(gate<Real>(3));
    return result;
}

template <RealScalar Real>
AxisFit<Real> line_axes(const std::vector<Site<Real>>& y, const Indices& reversal) {
    const Index n = std::ssize(y);
    Matrix<Real> rows_transposed(3, n);
    for (Index j = 0; j < n; ++j) {
        auto u = y[slot(j)];
        if (!reversal.empty())
            u = scale(sub(u, y[slot(reversal[slot(j)])]), Real(1) / Real(2));
        for (Index i = 0; i < 3; ++i)
            rows_transposed(i, j) = u[slot(i)];
    }
    return extremal(rows_transposed, false);
}

template <RealScalar Real>
AxisFit<Real> involution_axes(const std::vector<Site<Real>>& y, const Indices& p, bool mirror) {
    // Each pair contributes twice the same squared residual. Stack it
    // once with weight sqrt(2), omitting zero blocks at fixed sites.
    Index rows = 0;
    for (Index k = 0; k < std::ssize(y); ++k)
        rows += p[slot(k)] == k ? (mirror ? 1 : 3) : 2;
    Matrix<Real> blocks(3, rows);
    Index row = 0;
    const auto lab = identity<Real>();
    for (Index k = 0; k < std::ssize(y); ++k) {
        const auto& x = y[slot(k)];
        const auto& other = y[slot(p[slot(k)])];
        if (p[slot(k)] < k)
            continue;
        const bool pair = p[slot(k)] != k;
        const Real weight = pair ? Real(1) / math::sqrt(Real(2)) : Real(1) / Real(2);
        Site<Real> s = scale(add(x, other), weight);
        Site<Real> d = scale(sub(x, other), weight);
        if (mirror)
            std::swap(s, d);
        if (pair || !mirror) {
            for (Index i = 0; i < 3; ++i) {
                const auto v = cross(s, lab[slot(i)]);
                for (Index j = 0; j < 3; ++j)
                    blocks(i, row + j) = v[slot(j)];
            }
            row += 3;
        }
        if (pair || mirror) {
            for (Index i = 0; i < 3; ++i)
                blocks(i, row) = d[slot(i)];
            ++row;
        }
    }
    return extremal(blocks, true);
}

// The first two opposite half-differences determine a polar two-frame.
// In rank one the orthogonal completion is free; use a lab projection.
template <RealScalar Real>
Frame<Real> square_frame(const std::vector<Site<Real>>& y, const Indices& cycle, Index i,
                         const Site<Real>& first_radius) {
    Matrix<Real> differences(3, 2);
    for (Index j = 0; j < 2; ++j) {
        const auto v = sub(y[slot(i)], y[slot(cycle[slot(cycle[slot(i)])])]);
        for (Index k = 0; k < 3; ++k)
            differences(k, j) = v[slot(k)] / Real(2);
        i = cycle[slot(i)];
    }
    const auto d = svd(differences);
    const Axes<Real> axes{y};
    const auto u = unit(column(d.left, 0));
    const Site<Real> v =
        d.values(1) <= gate<Real>(3) * d.values(0) ? axes.free_axis(u, true) : column(d.left, 1);
    Frame<Real> lab{};
    for (Index j = 0; j < 2; ++j)
        lab[slot(j)] = add(scale(u, d.right_transpose(0, j)), scale(v, d.right_transpose(1, j)));
    lab[2] = unit(cross(lab[0], lab[1]));
    const auto canonical = axes.frame(identity<Real>()[2], first_radius);
    return product(lab, transpose(canonical));
}
} // namespace mahoqc::symmetry::detail
