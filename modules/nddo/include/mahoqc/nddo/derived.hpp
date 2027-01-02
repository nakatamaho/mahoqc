#ifndef MAHOQC_NDDO_DERIVED_HPP
#define MAHOQC_NDDO_DERIVED_HPP

// The numbers of one element in the units of the integrals, and what follows from them. Lengths
// are in the bohr and energies in the hartree of the method (PM6-EQ-001), unless stated otherwise.

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/nddo/parameters.hpp"

#include <array>
#include <optional>
#include <vector>

namespace mahoqc::nddo {

// The order of the functions of an atom is s, p_x, p_y, p_z (STO-EQ-002).
template <RealScalar Real> struct Element {
    int atomic_number = 0;
    int core_charge = 0;
    bool has_p = false;
    std::array<int, 2> n{};           // principal quantum numbers of s and p
    std::array<int, 2> electrons{};   // ground configuration s^a p^b
    std::array<Real, 2> zeta{}, u{}, beta{};
    Real g_ss{0}, g_sp{0}, g_pp{0}, g_p2{0}, h_sp{0};
    Real h_pp{0};                     // NDO-EQ-008, with its sign
    Real d1{0}, d2{0};                // NDI-EQ-002, NDI-EQ-003
    std::array<Real, 3> rho{};        // NDI-EQ-005 to NDI-EQ-007, MND-EQ-003
    Real atom_energy{0};              // NDO-EQ-010
    // MND-EQ-001, in angstrom and eV as printed.
    Real alpha{0};
    struct Gaussian {
        Real a, b, c;
    };
    std::vector<Gaussian> gaussians;
    std::optional<Real> atomic_heat;  // kcal/mol
};

template <RealScalar Real>
Element<Real> make_element(const ElementParameters& parameters, bool quadrupole_limit);

// NDI-EQ-002 and NDI-EQ-003.
template <RealScalar Real>
Real dipole_separation(int n_s, const Real& zeta_s, int n_p, const Real& zeta_p);
template <RealScalar Real> Real quadrupole_separation(int n_p, const Real& zeta_p);

// The solutions of NDI-EQ-006 and NDI-EQ-007, or nothing for h <= 0 (NDI-EQ-008). The separation
// must be positive. numerical_failure if the iteration does not end.
template <RealScalar Real>
std::optional<Real> dipole_additive_term(const Real& h_sp, const Real& d1);
template <RealScalar Real>
std::optional<Real> quadrupole_additive_term(const Real& h_pp, const Real& d2);

// NDO-EQ-010 for the configuration s^a p^b in the units of the integrals.
template <RealScalar Real> Real atom_energy(const Element<Real>& element, int a, int b);

} // namespace mahoqc::nddo

#endif
