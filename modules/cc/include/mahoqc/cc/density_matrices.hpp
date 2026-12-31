#ifndef MAHOQC_CC_DENSITY_MATRICES_HPP
#define MAHOQC_CC_DENSITY_MATRICES_HPP

// The density matrices of orders one and two of CCSD and CCSD(T), defined as derivatives of the
// energy: CCG-EQ-061 to 063 and 070 of docs/formulation/gradients/coupled-cluster-gradients.md.
// Unrelaxed: D(0), at fixed orbitals. Relaxed: with the response of the orbitals. Neither is the
// matrix of a state. See docs/design/cc-gradients.md, "Density matrices of order one" and "Matrix
// of order two". The matrices of order one, the turn to the common orbitals of ROHF, the update
// from the unrelaxed to the relaxed pair and most checks are those of the base class.

#include "mahoqc/cc/densities.hpp"
#include "mahoqc/cc/gradient_reference.hpp"
#include "mahoqc/cc/triples_gradient.hpp"
#include "mahoqc/posthf/density_matrices.hpp"
#include "mahoqc/rdm/density.hpp"

#include <span>
#include <type_traits>

namespace mahoqc::cc {

// What the matrices have to reproduce, hartree.
template <RealScalar Real> struct GradientEnergies {
    Real correlation{};             // E_raw - E_ref
    Real amplitudes{};              // <lambda, Omega>
    Real orbitals{};                // of the response; read for the relaxed matrices
    Real t_sizes{}, lambda_sizes{}; // sum_of_magnitudes of both; read for order one
    Real total{};                   // E_raw; read for order two
};

// The corrections of one run over the orbitals of the output, by rotate_density.
template <RealScalar Real> struct FrameCorrections {
    posthf::FrameDensities<Real> unrelaxed, relaxed; // D(0) and D
    posthf::FrameDensities<Real> triples;            // D(T), the part of the triples in D(0)
};

template <RealScalar Real> class CcDensityMatrices : public posthf::EnergyDensityMatrices<Real> {
    using Base = posthf::EnergyDensityMatrices<Real>;

  public:
    using typename Base::Checks;
    using typename Base::Matrices;

    // Borrows its arguments as the base class does, the active space of the reference included.
    CcDensityMatrices(const GradientReference<Real>& reference,
                      const scf::ScfProblem<Real>& problem,
                      const scf::Orthogonalization<Real>& reduction);

    // The unrelaxed matrix of order two for `d`, D(0) over the orbitals of the output, and the t,
    // lambda and blocks of correlated_densities(). `triples` is null for CCSD; for CCSD(T) the
    // weights of triples_derivative() with WeightStorage::full, also those without a triple.
    //
    // `limit` and `held_bytes` are bytes: what this phase may use, the matrix included, and what
    // other owners hold beside it.
    //
    // Errors: arguments that do not fit together, and averaged weights, which have lost what is
    // needed here, internal_error; a plan above the limit, invalid_input at cc.memory_mib. Numbers
    // that are not finite reach the matrix, and with it a check that fails.
    rdm::DensityMatrix<Real> density_two(const posthf::FrameDensities<Real>& d,
                                         const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
                                         const ConnectedBlocks<Real>& blocks,
                                         const std::type_identity_t<TriplesWeights<Real>>* triples,
                                         Index limit, Index held_bytes = 0) const;

    // The records `trace` and `energy_one` for D(0), or for the relaxed D, both over all orbitals
    // of the reference. `theta` is that of over_all_orbitals(). energy_one is CCG-EQ-062 and holds
    // for any amplitudes and multipliers, so that it tells nothing about either. Matrices of
    // another reference are internal_error; a record that fails is returned like one that passes.
    Checks check_one(posthf::DensityKind kind, Matrices d, Matrices theta,
                     const GradientEnergies<Real>& energies) const;
    // partial_trace of CCG-EQ-070 and energy_two of CCG-EQ-062, whose target is E_raw +
    // <lambda, Omega> or E_rc. `limits` are those of the records of order one of this matrix.
    posthf::OrderTwoValues<Real> check_two(posthf::DensityKind kind,
                                           const rdm::DensityMatrix<Real>& density,
                                           const FrameCorrections<Real>& corrections,
                                           const posthf::CheckLimits<Real>& limits,
                                           const GradientEnergies<Real>& energies) const;

  private:
    const ReferenceSpace<Real>& space_;
};

} // namespace mahoqc::cc

#endif
