#pragma once
#include "mahoqc/gausslet_product/factors.hpp"

#include <array>
#include <cstddef>
#include <vector>

// Complete matrices on request, docs/design/gausslet-product.md, "Dense matrices".

namespace mahoqc::gausslet_product {

// h of GPB-EQ-004 in the order GPB-EQ-001, element by element from the factors of the
// single nuclei. Refused before the allocation if it needs more than `limit` bytes.
template <RealScalar Real, RealScalar Work>
linalg::Matrix<Real> one_body_matrix(const ProductFactors<Real, Work>& factors, Index limit) {
    const auto& plan = factors.plan();
    detail::require(plan.sizes().dense_bytes <= limit, ErrorKind::unsupported,
                    "Dense matrix above the limit of the caller");
    const Index n = plan.sizes().functions, nx = plan.axes()[0].size(), ny = plan.axes()[1].size();
    linalg::Matrix<Real> h(n, n);
    const auto site = [&](Index i) -> std::array<Index, 3> {
        return {i % nx, i / nx % ny, i / nx / ny};
    };
    std::vector<AttractionTerm<Real>> products;
    for (Index q = 0; q < plan.terms(); ++q)
        for (std::size_t a = 0; a < plan.charges().size(); ++a) {
            const Index nucleus = static_cast<Index>(a);
            products.push_back(
                {{factors.gaussian(0, nucleus, q), factors.gaussian(1, nucleus, q),
                  factors.gaussian(2, nucleus, q)},
                 Real(factors.charge(nucleus) * plan.sum().weights[static_cast<std::size_t>(q)])});
        }
    for (Index k = 0; k < n; ++k)
        for (Index i = 0; i <= k; ++i) {
            const auto a = site(i), b = site(k);
            Real value(0);
            for (const AttractionTerm<Real>& p : products) {
                const Real xy = p.weight * p.factors[0](a[0], b[0]) * p.factors[1](a[1], b[1]);
                value -= xy * p.factors[2](a[2], b[2]);
            }
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const std::size_t s = (axis + 1) % 3, t = (axis + 2) % 3;
                if (a[s] == b[s] && a[t] == b[t])
                    value += factors.kinetic(axis)(a[axis], b[axis]);
            }
            detail::require(math::is_finite(value), ErrorKind::numerical_failure,
                            "Element is not finite");
            h(i, k) = value;
            h(k, i) = value;
        }
    return h;
}

} // namespace mahoqc::gausslet_product
