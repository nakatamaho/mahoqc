#pragma once
#include "mahoqc/gausslet_product/operators.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <array>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

// Lowest roots of the complete one-body matrix by a small subspace, for the probes of the
// module. No part of the library.

namespace mahoqc::gausslet_product::testing {

template <RealScalar Real> Real dot(const linalg::Vector<Real>& a, const linalg::Vector<Real>& b) {
    Real sum(0);
    for (Index i = 0; i < a.size(); ++i)
        sum += a(i) * b(i);
    return sum;
}

template <RealScalar Real>
void combine(const linalg::Matrix<Real>& vectors, Index size, const linalg::Matrix<Real>& turn,
             linalg::Vector<Real>& result) {
    const Index n = result.size();
    linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(1),
                     vectors.block(0, 0, n, size), turn.block(0, 0, size, 1), Real(0),
                     linalg::MatrixView<Real>(result.data(), n, 1, n));
}

// Orthogonal to the first `size` columns of `basis`, with the norm one.
template <RealScalar Real>
void orthogonalize(const linalg::Matrix<Real>& basis, Index size, linalg::Vector<Real>& x) {
    const Index n = x.size();
    for (int pass = 0; pass < 3; ++pass) {
        if (size > 0) {
            linalg::Matrix<Real> overlap(size, 1);
            const linalg::MatrixView<Real> vector(x.data(), n, 1, n);
            linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1),
                             basis.block(0, 0, n, size), vector, Real(0), overlap.view());
            linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(-1),
                             basis.block(0, 0, n, size), std::as_const(overlap).view(), Real(1),
                             vector);
        }
        const Real norm = math::sqrt(dot(x, x));
        for (Index i = 0; i < n; ++i)
            x(i) /= norm;
    }
}

// Mean of a vector and its mirror image on the given axes, even in every bit.
template <RealScalar Real, RealScalar Work>
void mirror(const ProductPlan<Real, Work>& plan, const std::array<bool, 3>& even,
            linalg::Vector<Real>& x) {
    const Index nx = plan.axes()[0].size(), ny = plan.axes()[1].size();
    for (std::size_t axis = 0; axis < 3; ++axis)
        for (Index i = 0; even[axis] && i < x.size(); ++i) {
            std::array<Index, 3> s{i % nx, i / nx % ny, i / nx / ny};
            s[axis] = plan.axes()[axis].size() - 1 - s[axis];
            const Index j = s[0] + nx * (s[1] + ny * s[2]);
            if (i < j)
                x(i) = x(j) = Real(x(i) + x(j)) / 2;
        }
}

template <RealScalar Real> struct Root {
    linalg::Vector<Real> c, hc;
    Real energy;
    Index steps;
};

// Lowest root of h, preconditioned by GPB-EQ-008. The first `roots` columns of `locked` hold
// lower roots that are kept out, `even` the axes on which the vector is made even.
template <RealScalar Real, RealScalar Work>
Root<Real> lowest(const ProductFactors<Real, Work>& factors, const std::string& start,
                  const Real& tolerance, const linalg::Matrix<Real>& locked, Index roots,
                  const std::array<bool, 3>& even) {
    using Vector = linalg::Vector<Real>;
    const auto& p = factors.plan();
    const Index n = p.sizes().functions, limit = 24;
    const OneBody<Real, Work> h(factors);
    const KineticInverse<Real, Work> inverse(factors);
    Workspace<Real> workspace(p);
    linalg::Matrix<Real> basis(n, limit), image(n, limit);
    Vector r(n), next(n), c(n), hc(n);
    const auto confine = [&](Vector& x) {
        mirror(p, even, x);
        if (roots > 0)
            orthogonalize(locked, roots, x);
    };
    const auto site = [&](Index i) -> std::array<Index, 3> {
        const Index nx = p.axes()[0].size(), ny = p.axes()[1].size();
        return {i % nx, i / nx % ny, i / nx / ny};
    };
    if (start == "sites") { // one function next to each nucleus
        for (const auto& position : p.positions()) {
            std::array<Index, 3> best{0, 0, 0};
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto& x = factors.axis(axis).sites;
                for (std::size_t j = 0; j < x.size(); ++j)
                    if (math::abs(Real(x[j].value - position[axis])) <
                        math::abs(
                            Real(x[static_cast<std::size_t>(best[axis])].value - position[axis])))
                        best[axis] = static_cast<Index>(j);
            }
            r(best[0] + p.axes()[0].size() * (best[1] + p.axes()[1].size() * best[2])) = Real(1);
        }
    } else { // a broad positive function
        for (Index i = 0; i < n; ++i) {
            const auto s = site(i);
            Real value(1), square(1);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto j = static_cast<std::size_t>(s[axis]);
                const Real& x = factors.axis(axis).sites[j].value;
                value *= factors.axis(axis).weights[j];
                square += x * x;
            }
            r(i) = value / square;
        }
    }
    inverse.apply(Real(1), r, next, workspace);
    confine(next);
    Real energy(0), residual(0);
    Index size = 0, steps = 0;
    for (;; ++steps) {
        if (steps == 200)
            throw Error(ErrorKind::not_converged, "Lowest root not converged");
        orthogonalize(basis, size, next);
        for (Index i = 0; i < n; ++i)
            basis(i, size) = next(i);
        h.apply(next, hc, workspace);
        for (Index i = 0; i < n; ++i)
            image(i, size) = hc(i);
        ++size;
        linalg::Matrix<Real> small(size, size);
        Vector values(size);
        linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1),
                         std::as_const(basis).block(0, 0, n, size),
                         std::as_const(image).block(0, 0, n, size), Real(0), small.view());
        linalg::symmetric_eigen(small.view(), values.view());
        energy = values(0);
        combine(basis, size, small, c);
        combine(image, size, small, hc);
        for (Index i = 0; i < n; ++i)
            r(i) = hc(i) - energy * c(i);
        for (Index k = 0; k < roots; ++k) { // what a lower root takes, by its own error
            const linalg::ConstVectorView<Real> x(locked.data() + k * n, n, 1);
            Real part(0);
            for (Index i = 0; i < n; ++i)
                part += x(i) * r(i);
            for (Index i = 0; i < n; ++i)
                r(i) -= part * x(i);
        }
        residual = math::sqrt(dot(r, r));
        if (residual <= tolerance)
            break;
        if (size == limit) {
            for (Index i = 0; i < n; ++i) {
                basis(i, 0) = c(i);
                image(i, 0) = hc(i);
            }
            size = 1;
        }
        inverse.apply(math::max(Real(-energy), Real(Real(1) / 8)), r, next, workspace);
        confine(next);
    }
    const Real norm = math::sqrt(dot(c, c));
    for (Index i = 0; i < n; ++i)
        c(i) /= norm;
    h.apply(c, hc, workspace);
    return {std::move(c), std::move(hc), energy, steps + 1};
}

} // namespace mahoqc::gausslet_product::testing
