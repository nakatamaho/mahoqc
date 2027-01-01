#pragma once
#include "mahoqc/gausslet_mp2/virtual_space.hpp"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

// The second-order energy in a space of virtual functions, its natural orbitals and the cuts,
// docs/design/gausslet-mp2.md, "Order of work". Energies in hartree.

namespace mahoqc::gausslet_mp2 {

// e_S and e_T of GMP-EQ-003 for one pair i <= j of canonical orbitals, frozen ones counted, without
// the factors 3 and 2 - delta_ij.
template <RealScalar Real> struct PairEnergy {
    Index i, j;
    Real singlet, triplet;
};

template <RealScalar Real> struct SpaceEnergy {
    // tau^ij in row a, column b, and the pairs, in the order of the integrals of the space.
    std::vector<linalg::Matrix<Real>> amplitudes;
    std::vector<PairEnergy<Real>> pairs;
    Real opposite_spin, same_spin, correlation;
};

template <RealScalar Real> struct NaturalOrbitals {
    linalg::Vector<Real> occupations; // of the virtual functions, descending
    linalg::Matrix<Real> vectors;     // v_p in column p
};

// GMP-EQ-005: E(2)[X] with its amplitudes.
template <RealScalar Real, RealScalar Work>
SpaceEnergy<Real> space_energy(const Reference<Real, Work>& reference,
                               const VirtualSpace<Real, Work>& space) {
    const Index active = reference.active(), frozen = reference.frozen(), m = space.size();
    detail::require(gausslet::detail::size(space.integrals.size()) == pair_position(0, active),
                    ErrorKind::invalid_input, "Space of another reference");
    SpaceEnergy<Real> result{{}, {}, Real(0), Real(0), Real(0)};
    for (Index j = 0; j < active; ++j)
        for (Index i = 0; i <= j; ++i) {
            const auto& g = space.integrals[static_cast<std::size_t>(pair_position(i, j))];
            const Real occupied = reference.levels()(frozen + i) + reference.levels()(frozen + j);
            linalg::Matrix<Real> amplitude(m, m);
            Real singlet(0), triplet(0);
            for (Index b = 0; b < m; ++b)
                for (Index a = 0; a <= b; ++a) {
                    // Negative, because the levels have passed the test of the gap.
                    const Real denominator = occupied - Real(space.levels(a) + space.levels(b));
                    amplitude(a, b) = g(a, b) / denominator;
                    amplitude(b, a) = g(b, a) / denominator;
                    const Real even = (g(a, b) + g(b, a)) / 2, odd = (g(a, b) - g(b, a)) / 2;
                    const Real both(a == b ? 1 : 2); // a, b and b, a
                    singlet += both * even * Real(even / denominator);
                    triplet += both * odd * Real(odd / denominator);
                }
            detail::require(math::is_finite(singlet) && math::is_finite(triplet),
                            ErrorKind::numerical_failure, "Pair energy is not finite");
            const Real orders(i == j ? 1 : 2); // i, j and j, i
            result.opposite_spin += orders * Real(singlet + triplet);
            result.same_spin += orders * Real(2 * triplet);
            result.amplitudes.push_back(std::move(amplitude));
            result.pairs.push_back({frozen + i, frozen + j, singlet, triplet});
        }
    result.correlation = result.opposite_spin + result.same_spin;
    detail::require(math::is_finite(result.correlation), ErrorKind::numerical_failure,
                    "Second-order energy is not finite");
    return result;
}

// Eigenvalues and eigenvectors of the unrelaxed density GMP-EQ-011 of the amplitudes.
template <RealScalar Real> NaturalOrbitals<Real> natural_orbitals(const SpaceEnergy<Real>& energy) {
    using linalg::Transpose;
    detail::require(!energy.amplitudes.empty(), ErrorKind::invalid_input, "No amplitudes");
    const Index m = energy.amplitudes.front().rows();
    linalg::Matrix<Real> density(m, m), tilde(m, m);
    for (std::size_t pair = 0; pair < energy.pairs.size(); ++pair) {
        const linalg::Matrix<Real>& t = energy.amplitudes[pair];
        // Both orders of a pair give the same terms.
        const Real orders(energy.pairs[pair].i == energy.pairs[pair].j ? 1 : 2);
        for (Index b = 0; b < m; ++b)
            for (Index a = 0; a < m; ++a)
                tilde(a, b) = 2 * t(a, b) - t(b, a);
        linalg::multiply(Transpose::none, Transpose::transpose, orders, std::as_const(tilde).view(),
                         t.view(), Real(1), density.view());
        linalg::multiply(Transpose::transpose, Transpose::none, orders, std::as_const(tilde).view(),
                         t.view(), Real(1), density.view());
    }
    detail::symmetrize(density);
    linalg::Vector<Real> ascending(m);
    linalg::symmetric_eigen(density.view(), ascending.view());
    NaturalOrbitals<Real> result{linalg::Vector<Real>(m), linalg::Matrix<Real>(m, m)};
    for (Index p = 0; p < m; ++p) {
        result.occupations(p) = ascending(m - 1 - p);
        for (Index a = 0; a < m; ++a)
            result.vectors(a, p) = density(a, m - 1 - p);
    }
    return result;
}

// How many occupations are not below the smallest one: a count for `natural_space`.
template <RealScalar Real>
Index count_by_occupation(const NaturalOrbitals<Real>& natural, const Real& smallest) {
    detail::require(gausslet_product::detail::positive(smallest), ErrorKind::invalid_input,
                    "Invalid smallest occupation");
    Index count = 0;
    while (count < natural.occupations.size() && natural.occupations(count) >= smallest)
        ++count;
    return count;
}

// The space of the first natural orbitals, at most `count` of them: a set of equal occupations that
// the count divides is dropped as a whole. All, if there are not more. Its energy is formed anew by
// `space_energy`.
template <RealScalar Real, RealScalar Work>
VirtualSpace<Real, Work> natural_space(const Reference<Real, Work>& reference,
                                       const VirtualSpace<Real, Work>& space,
                                       const NaturalOrbitals<Real>& natural, Index count) {
    const auto kind = ErrorKind::invalid_input;
    const auto& n = natural.occupations;
    const Index m = n.size();
    detail::require(count > 0, kind, "No virtual orbital is kept");
    detail::require(m > 0 && natural.vectors.rows() == m && natural.vectors.columns() == m, kind,
                    "Natural orbitals of another space");
    const Real equal = detail::dependence_limit<Real>(m) * n(0);
    Index kept = std::min(count, m);
    while (kept > 0 && kept < m && !(Real(n(kept - 1) - n(kept)) >= equal && equal > 0))
        --kept;
    detail::require(kept > 0, kind, "The first set of equal occupations is larger than the cut");
    return subspace(reference, space, natural.vectors.block(0, 0, m, kept));
}

} // namespace mahoqc::gausslet_mp2
