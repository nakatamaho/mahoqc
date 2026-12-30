#ifndef MAHOQC_CC_GRADIENT_CHECKS_HPP
#define MAHOQC_CC_GRADIENT_CHECKS_HPP

// What a gradient run tests and sums beside its phases. See docs/design/cc-gradients.md,
// "Common run", "Energies" and "Checks".

#include "mahoqc/cc/densities.hpp"
#include "mahoqc/cc/gradient_plan.hpp"
#include "mahoqc/posthf/density_matrices.hpp"

#include <span>

namespace mahoqc::cc {

// Before the first iteration: every denominator of the singles, the doubles and, for CCSD(T),
// the triples below -g, -2g and -3g, and a finite reference energy, with the errors of
// solve_with_triples(), numerical_failure. No plan is made and no limit compared.
template <RealScalar Real>
void check_gradient_denominators(const ReferenceSpace<Real>& space, GradientModel model);

// Omega formed again from amplitudes.
template <RealScalar Real> struct ResidualTerm {
    Real residual{};  // its norm, CC-EQ-022, hartree
    Real energy{};    // <lambda, Omega> of CCG-EQ-001, a compensated sum, hartree
    Real magnitude{}; // the sum of the magnitudes of its terms, for the scale of an energy
};

// Without an excitation all is zero and residual() is not called. Its plan with one more set of
// amplitudes is the phase "residual-check". Errors: those of residual(); a sum that is not finite,
// numerical_failure.
template <RealScalar Real>
ResidualTerm<Real> residual_term(const ReferenceSpace<Real>& space,
                                 const ContractionBackend<Real>& backend, const Amplitudes<Real>& t,
                                 const Amplitudes<Real>& lambda);

// The sum of |t| over the unique spin-orbital amplitudes, the same number in both forms.
template <RealScalar Real> Real sum_of_magnitudes(const Amplitudes<Real>& t);

// What the matrices of order one have to reproduce, hartree.
template <RealScalar Real> struct GradientEnergies {
    Real correlation{};             // E_raw - E_ref
    Real amplitudes{};              // <lambda, Omega>
    Real orbitals{};                // of the response; read for the relaxed matrix
    Real t_sizes{}, lambda_sizes{}; // sum_of_magnitudes of both
};

// The records `trace` and `energy_one` of the design for D(0), or for the relaxed D, both over
// all orbitals of `reference`. `theta` is that of over_all_orbitals(). energy_one is CCG-EQ-062
// and holds for any amplitudes and multipliers, so that it tells nothing about either. Matrices
// of another reference are internal_error; a record that fails is returned like one that passes.
template <RealScalar Real>
std::vector<posthf::Mp2DensityCheck<Real>> check_order_one(
    const posthf::SpinReference<Real>& reference, const posthf::Mp2DensityMatrices<Real>& matrices,
    posthf::Mp2Matrices kind, std::span<const linalg::Matrix<Real>> density,
    std::span<const linalg::Matrix<Real>> theta, const GradientEnergies<Real>& energies);

} // namespace mahoqc::cc

#endif
