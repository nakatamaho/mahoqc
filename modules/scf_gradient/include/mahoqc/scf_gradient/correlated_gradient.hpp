#ifndef MAHOQC_SCF_GRADIENT_CORRELATED_GRADIENT_HPP
#define MAHOQC_SCF_GRADIENT_CORRELATED_GRADIENT_HPP

// The gradient of Hartree-Fock plus a correlation energy from given weights over the basis
// functions, RSP-EQ-020 to RSP-EQ-026 of docs/formulation/gradients/correlated-gradients.md, by
// the loop of hf_gradient. Contract: docs/design/mp2-gradients.md, "Contraction and gradient". No
// amplitude, response equation or method of correlation is known here.

#include "mahoqc/scf_gradient/scf_gradient.hpp"

#include <functional>
#include <optional>
#include <span>
#include <string_view>

namespace mahoqc::scf_gradient {

// Gamma^ns of RSP-EQ-020 for one pair of shells after the other: for each first shell M in
// ascending order `begin(M)` once, then `fill(N, block)` for N = 0 to M. `block` has the
// functions of M, of N and twice all functions of the shells up to M, first index fastest. The
// weight has the permutation symmetry of the integrals, which is not tested.
template <RealScalar Real> struct PairStream {
    std::span<const Index> sizes; // functions of each shell, those of the basis
    std::function<void(Index)> begin;
    std::function<void(Index, std::span<Real>)> fill;
};

// Borrowed: the owners stay alive and unchanged during the call.
template <RealScalar Real> struct CorrelationWeights {
    // D^alpha and D^beta over the functions, exactly symmetric, as relaxed_densities of
    // response_gradient returns them. RHF hands over half of the sum twice.
    linalg::ConstMatrixView<Real> density_alpha, density_beta;
    linalg::ConstMatrixView<Real>
        energy_weighted; // Omega_c, summed over the spins, exactly symmetric
    // M_c with a row for each function; given if and only if a mode was dropped.
    std::optional<linalg::ConstMatrixView<Real>> truncation;
    // The overlap reduction that the response used, made once for this point with the cutoff of
    // the SCF. No other one is made.
    const scf::Orthogonalization<Real>* reduction = nullptr;
    // s_z, the recomputed residual of the response equation, hartree. Only for the gates of the
    // net torque and, times covariance_response, of the covariance.
    Real response_residual{};
    const PairStream<Real>* pairs = nullptr; // none without any double
    std::string_view method = "MP2";         // the name in the texts of errors
    // The sum of the norms of the residuals of amplitudes and multipliers, hartree. Only for the
    // gate of the net torque.
    Real amplitude_residuals{};
};

// How many times the residual of the response, in hartree/bohr, the gate of the covariance of the
// total contains besides that of rounding. The number is c_R of the noise of the gradient, by
// decision of the owner of 2026-12-29 (docs/design/mp2-gradients.md, "covariance-response"); the
// harness has the same one, COVARIANCE_RESPONSE in tools/mahoqc_regression/mp2_gradient_checks.py.
inline constexpr int covariance_response = 5;

// The gate: that of rounding plus `times` the residual.
template <RealScalar Real>
Real covariance_gate(const Real& rounding, const Real& response_residual,
                     int times = covariance_response);

template <RealScalar Real> struct CorrelatedGradient {
    Gradient<Real> reference; // bit for bit that of hf_gradient
    // The correlation parts of RSP-EQ-026, 3 x N_nuc, direction fastest.
    linalg::Matrix<Real> one_electron, two_electron_separable, two_electron_nonseparable, overlap,
        truncation;
    linalg::Matrix<Real> total;            // the five terms of the reference, then these five
    GradientDiagnostics<Real> diagnostics; // of the total, with the scale of all ten terms
    Real covariance_gate{};                // of the total
    std::vector<std::string> warnings;     // of the total
};

// Errors, in this order:
//   what hf_gradient calls inconsistent; a shell without its nucleus; weights of a wrong shape,
//   D or Omega_c not exactly symmetric, a stream without the shells of the basis, M_c missing or
//   superfluous, no reduction, one of another rank or with eigenvalues that are not in ascending
//   order, a residual of the response, of the amplitudes or of the last SCF iteration that is
//   negative or not finite                                                internal_error
//   an eigenvector or eigenvalue of the reduction or the difference of the outer eigenvalues not
//   finite                                                                numerical_failure
//   the gap between retained and dropped overlap modes                    as hf_gradient
//   the range of a derivative integral                     as hf_gradient, with its location
//   a term, a weight, the total, then a component of its net force or torque not finite
//                                                                         numerical_failure
//   a covariance defect above its gate with enforce_symmetry, that of the
//   reference first                                                       numerical_failure
// The cutoff of `problem` is not used.
template <RealScalar Real>
CorrelatedGradient<Real> correlated_gradient(const GradientProblem<Real>& problem,
                                             const CorrelationWeights<Real>& weights);

} // namespace mahoqc::scf_gradient

#endif
