#pragma once
#include "mahoqc/gausslet_mp2/virtual_space.hpp"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

// The Hamiltonian of the active space, GMP-EQ-012, for methods that take one- and two-electron
// integrals over orthonormal functions. Energies in hartree.

namespace mahoqc::gausslet_mp2 {

// Functions: all occupied orbitals, canonical, frozen ones first, then the virtual functions of the
// space by their levels.
template <RealScalar Real> struct ActiveHamiltonian {
    linalg::Matrix<Real> one_body; // x_p . h x_q
    // (pq|rs) for p <= q, r <= s and pq <= rs, pq = q (q + 1) / 2 + p, at rs (rs + 1) / 2 + pq.
    std::vector<Real> two_body;

    Index size() const { return one_body.rows(); }
    // In any order of the indices.
    const Real& operator()(Index p, Index q, Index r, Index s) const {
        const Index left = pair_position(std::min(p, q), std::max(p, q)),
                    right = pair_position(std::min(r, s), std::max(r, s));
        return two_body[static_cast<std::size_t>(
            pair_position(std::min(left, right), std::max(left, right)))];
    }
};

struct ActiveSizes {
    Index orbitals;  // m, not bytes
    Index integrals; // numbers of `two_body`, not bytes
    Index stored;    // bytes of the result
    Index work;      // bytes in use beside it while it is formed
    Index total;
};

namespace detail {
// Potentials that are held at once. The products of all pairs of functions are formed anew for each
// batch, so it is larger than for the virtual functions.
inline constexpr Index pair_batch = 64;
} // namespace detail

// Before any allocation.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
ActiveSizes active_sizes(const gausslet_product::ProductPlan<Real, Work>& plan, Index occupied,
                         Index space) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    detail::require(occupied > 0 && space > 0, ErrorKind::invalid_input, "Empty active space");
    ActiveSizes result{};
    const Index bytes = stored_bytes<Real>(), n = plan.sizes().functions;
    const Index m = result.orbitals = sum(occupied, space);
    const Index pairs = product({m, sum(m, 1)}) / 2;
    result.integrals = product({pairs, sum(pairs, 1)}) / 2;
    result.stored = product({bytes, sum(result.integrals, product({m, m}))});
    // Charges of m pairs, one batch of potentials, three single vectors; and their products.
    const Index batch = std::min(detail::pair_batch, pairs);
    result.work =
        sum(product({bytes, sum(product({n, sum(sum(m, batch), 4)}), product({m, batch}))}),
            product({pairs, 2 * Index(sizeof(Index))}));
    result.total = sum(result.stored, sum(result.work, 1024)); // and what the allocator adds
    return result;
}

// m applications of h and m (m + 1) / 2 of the interaction.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
ActiveHamiltonian<Real> active_hamiltonian(const Reference<Real, Work>& reference,
                                           const VirtualSpace<Real, Work>& space) {
    using linalg::Transpose;
    const auto& factors = reference.factors();
    const Index n = reference.functions(), occupied = reference.occupied();
    detail::require(space.vectors.rows() == n, ErrorKind::invalid_input,
                    "Space of another reference");
    const ActiveSizes sizes = active_sizes(factors.plan(), occupied, space.size());
    const Index m = sizes.orbitals;
    const auto function = [&](Index p) -> linalg::ConstVectorView<Real> {
        return p < occupied ? reference.orbitals().column(p) : space.vectors.column(p - occupied);
    };
    ActiveHamiltonian<Real> result{linalg::Matrix<Real>(m, m), {}};
    result.two_body.assign(static_cast<std::size_t>(sizes.integrals), Real(0));
    Workspace<Real> workspace(factors.plan());
    linalg::Vector<Real> image(n);
    const gausslet_product::OneBody<Real, Work> h(factors);
    for (Index q = 0; q < m; ++q) {
        h.apply(function(q), image, workspace);
        for (Index p = 0; p <= q; ++p)
            result.one_body(p, q) = result.one_body(q, p) =
                gausslet_scf::detail::dot<Real>(function(p), std::as_const(image).view());
    }
    detail::check_finite(result.one_body, "One-electron integral is not finite");

    const gausslet_product::Interaction<Real, Work> interaction(factors);
    std::vector<std::pair<Index, Index>> pairs; // in the order of their positions
    pairs.reserve(static_cast<std::size_t>(pair_position(0, m)));
    for (Index s = 0; s < m; ++s)
        for (Index r = 0; r <= s; ++r)
            pairs.emplace_back(r, s);
    const Index all = gausslet::detail::size(pairs.size());
    linalg::Matrix<Real> potential(n, std::min(detail::pair_batch, all)), charges(n, m),
        values(m, potential.columns());
    for (Index first = 0; first < all; first += detail::pair_batch) {
        const Index columns = std::min(detail::pair_batch, all - first);
        for (Index b = 0; b < columns; ++b) {
            const auto [r, s] = pairs[static_cast<std::size_t>(first + b)];
            gausslet_scf::detail::multiply<Real>(function(r), function(s), image);
            interaction.apply(image, potential.column(b), workspace);
        }
        const Index largest = pairs[static_cast<std::size_t>(first + columns - 1)].second;
        for (Index q = 0; q <= largest; ++q) {
            const auto right = function(q);
            for (Index p = 0; p <= q; ++p) {
                const auto left = function(p);
                for (Index k = 0; k < n; ++k)
                    charges(k, p) = left(k) * right(k);
            }
            linalg::multiply(Transpose::transpose, Transpose::none, Real(1),
                             std::as_const(charges).block(0, 0, n, q + 1),
                             std::as_const(potential).block(0, 0, n, columns), Real(0),
                             values.block(0, 0, q + 1, columns));
            for (Index b = 0; b < columns; ++b)
                for (Index p = 0; p <= q; ++p) {
                    const Index left = pair_position(p, q), pair = first + b;
                    if (left > pair)
                        break;
                    detail::require(math::is_finite(values(p, b)), ErrorKind::numerical_failure,
                                    "Two-electron integral is not finite");
                    result.two_body[static_cast<std::size_t>(pair_position(left, pair))] =
                        values(p, b);
                }
        }
    }
    return result;
}

} // namespace mahoqc::gausslet_mp2
