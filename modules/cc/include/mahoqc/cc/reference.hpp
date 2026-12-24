#ifndef MAHOQC_CC_REFERENCE_HPP
#define MAHOQC_CC_REFERENCE_HPP

// The orbital space of a coupled-cluster calculation, as plain data. See
// docs/design/cc.md, "Reference". Nothing is tested here.

#include "mahoqc/cc/amplitudes.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <array>

namespace mahoqc::cc {

template <typename Scalar> struct SpinSpace {
    using Real = typename scalar_traits<Scalar>::real_type;

    // AO rows, one column per active orbital.
    linalg::Matrix<Scalar> occupied, virtuals;
    // f of CC-EQ-001 and the orbital energies over the active orbitals, the
    // occupied ones first.
    linalg::Matrix<Scalar> fock;
    linalg::Vector<Real> energies;
    // The part of D(nu, mu) of CC-EQ-006 due to the frozen orbitals: the sum of
    // C(nu, k) C*(mu, k).
    linalg::Matrix<Scalar> frozen_density;

    OrbitalCounts counts() const noexcept { return {occupied.columns(), virtuals.columns()}; }
};

template <typename Scalar> struct ReferenceSpace {
    using Real = typename scalar_traits<Scalar>::real_type;

    std::array<SpinSpace<Scalar>, 2> spins; // alpha, beta
    Real reference_energy{};                // CC-EQ-001, nuclear repulsion included
    Real gap_limit{};                       // g; every single denominator is below -g

    SpinSpace<Scalar>& spin(Spin s) noexcept { return spins[s == Spin::alpha ? 0 : 1]; }
    const SpinSpace<Scalar>& spin(Spin s) const noexcept { return spins[s == Spin::alpha ? 0 : 1]; }
};

} // namespace mahoqc::cc

#endif
