#ifndef MAHOQC_NDDO_PAIR_INTEGRALS_HPP
#define MAHOQC_NDDO_PAIR_INTEGRALS_HPP

// The repulsion integrals of the point-charge model (docs/formulation/nddo/two-center-integrals.md)
// and those on one atom (NDO-EQ-008), in the hartree and bohr of the method.

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/nddo/derived.hpp"

#include <array>
#include <cstddef>

namespace mahoqc::nddo {

// A product of two functions of one atom has one number: ss, sx, sy, sz, xx, yy, zz, xy, xz, yz.
inline constexpr std::array<std::array<Index, 2>, 10> products{
    {{0, 0}, {0, 1}, {0, 2}, {0, 3}, {1, 1}, {2, 2}, {3, 3}, {1, 2}, {1, 3}, {2, 3}}};
inline constexpr std::array<std::array<Index, 4>, 4> product_index{
    {{0, 1, 2, 3}, {1, 4, 7, 8}, {2, 7, 5, 9}, {3, 8, 9, 6}}};

// Number of functions and of products of an atom.
template <RealScalar Real> Index function_count(const Element<Real>& e) { return e.has_p ? 4 : 1; }
template <RealScalar Real> Index product_count(const Element<Real>& e) { return e.has_p ? 10 : 1; }

// (mu nu|lambda kappa) in the local frame, z from atom A to atom B: NDI-EQ-004 and NDI-EQ-009.
// Rows are the products of A, columns those of B. Integrals that vanish by symmetry are zero.
template <RealScalar Real>
linalg::Matrix<Real> local_pair_integrals(const Element<Real>& a, const Element<Real>& b,
                                          const Real& distance);

// Orthogonal, the third row `direction`, the first made from the axis with the smallest component.
template <RealScalar Real>
std::array<std::array<Real, 3>, 3> local_axes(const std::array<Real, 3>& direction);

// NDI-EQ-010: the same integrals over the functions of the molecular frame. `direction` is the
// unit vector from A to B.
template <RealScalar Real>
linalg::Matrix<Real> pair_integrals(const Element<Real>& a, const Element<Real>& b,
                                    const Real& distance, const std::array<Real, 3>& direction);

// NDO-EQ-008: (mu nu|lambda kappa) on one atom, for products by number.
template <RealScalar Real>
Real one_center_integral(const Element<Real>& e, std::size_t left, std::size_t right);

} // namespace mahoqc::nddo

#endif
