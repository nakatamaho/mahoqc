#ifndef MAHOQC_INTEGRALS_SLATER_OVERLAP_HPP
#define MAHOQC_INTEGRALS_SLATER_OVERLAP_HPP

// Overlap integrals of Slater functions of s and p type on two atoms,
// STO-EQ-003 to STO-EQ-009 of docs/formulation/nddo/slater-overlap.md, with the
// numerical choices of docs/design/nddo.md. See docs/design/integrals.md,
// "Overlap of Slater functions". Instantiated for every enabled real type.

#include "mahoqc/basis/slater.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"

#include <array>

namespace mahoqc::integrals {

// The integrals of the local frame, with z from atom A to atom B on both
// atoms. The first letter belongs to A. yy equals xx; all others vanish.
enum class SlaterKind { ss, sz, zs, zz, xx };

// One integral of the local frame (STO-EQ-004), at the distance R >= 0 in bohr;
// at R = 0 it is the limit STO-EQ-108. The quantum numbers and exponents must
// satisfy basis::check_slater_shell, with n >= 2 for a function z or x.
//
// The result is exactly zero if a bound of its absolute value is below the
// square of the spacing at one.
//
// Errors: those of check_slater_shell; invalid_input for a distance that is
// negative or not finite; numerical_failure if |zeta_a - zeta_b| R exceeds
// 2^16 and the result is not zero by the bound, since the series STO-EQ-007
// is then too long.
template <RealScalar Real>
Real local_slater_overlap(SlaterKind kind, int n_a, const Real& zeta_a, int n_b,
                          const Real& zeta_b, const Real& distance);

// The overlap of two shells in the molecular frame (STO-EQ-009): rows are the
// functions of `a`, centered at `center_a`, columns those of `b`, each in the
// order s or x, y, z; coordinates in bohr. Centers that coincide give the
// limit R = 0. On one atom the functions of an NDDO method are orthonormal by
// definition, and this function is not meant for them.
//
// Errors: as local_slater_overlap; invalid_input for a coordinate that is not
// finite; numerical_failure if the distance leaves the range of the type.
template <RealScalar Real>
linalg::Matrix<Real> slater_overlap(const basis::SlaterShell<Real>& a,
                                    const std::array<Real, 3>& center_a,
                                    const basis::SlaterShell<Real>& b,
                                    const std::array<Real, 3>& center_b);

} // namespace mahoqc::integrals

#endif
