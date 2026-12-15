#ifndef MAHOQC_SCF_GRADIENT_SCF_GRADIENT_HPP
#define MAHOQC_SCF_GRADIENT_SCF_GRADIENT_HPP

// Analytic Hartree-Fock nuclear gradients (M5 part B) for RHF, UHF and ROHF:
// GRD-EQ-001 to GRD-EQ-007 of docs/formulation/gradients/hartree-fock-gradients.md,
// in the steps of docs/design/gradients.md, "Hartree-Fock gradient (part B)".
// All arithmetic is in Real under the active numerical context. The
// derivative integrals come only from the public interface of `integrals`.

#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/geometry.hpp"
#include "mahoqc/system/molecule.hpp"

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace mahoqc::scf_gradient {

template <RealScalar Real> struct GradientProblem {
    // The molecule at which the determinant was converged (the projected
    // molecule when symmetry is enabled) and its resolved basis.
    const system::Molecule<Real>& molecule;
    const basis::BasisSet<Real>& basis;
    // The one function kind of the SCF: cartesian or spherical.
    basis::FunctionKind kind;
    // The integrals of the SCF (S, T, V and the full repulsion tensor), used to
    // rebuild the physical spin Fock matrices (design step 1) and to recompute
    // the overlap reduction (step 4). Electron counts are not used.
    const scf::ScfProblem<Real>& integrals;
    // The converged determinant of scf::solve for `method`.
    const scf::ScfResult<Real>& result;
    scf::Method method;
    // The overlap cutoff in effect (SCF-EQ-002), the one used by the SCF.
    Real overlap_cutoff;
    // The point group whose covariance (GRD-EQ-007) is checked, or none. With
    // `enforce_symmetry` a defect above the gate is numerical_failure
    // (symmetry enabled); otherwise the defect is only reported.
    const symmetry::PointGroup<Real>* group = nullptr;
    bool enforce_symmetry = false;
};

template <RealScalar Real> struct GradientDiagnostics {
    std::array<Real, 3> net_force{};  // sum_A g_A, hartree per bohr
    std::array<Real, 3> net_torque{}; // sum_A (R_A - o) x g_A about the centroid, hartree
    Real term_scale;                  // largest absolute component of the five terms
    Real symmetry_gate;               // tau_sym of docs/design/gradients.md, "Thresholds"
    std::optional<Real> symmetry_defect;
    // Whether the torque sum rule of GRD-EQ-006 applies (no dropped mode, or
    // solid-harmonic functions).
    bool torque_rule = true;
    Index dropped_overlap_modes = 0;
    // The smallest retained minus the largest dropped overlap eigenvalue, and
    // its gate 64 e max(1, s_max); absent at full rank.
    std::optional<Real> overlap_gap;
    Real overlap_gap_gate;
};

template <RealScalar Real> struct Gradient {
    // 3 x N_nuc matrices, direction fastest (element (iota, A)).
    linalg::Matrix<Real> total, nuclear_repulsion, one_electron, two_electron, overlap, truncation;
    // Omega of GRD-EQ-003, K x K, hartree.
    linalg::Matrix<Real> energy_weighted_density;
    GradientDiagnostics<Real> diagnostics;
    std::vector<std::string> warnings;
};

// The gradient GRD-EQ-005 of the converged determinant.
//
// Errors: an inconsistent problem (shapes, method without its spin
// densities, retained count different from the SCF) is internal_error; a
// retained/dropped overlap gap below its gate, a nonfinite term, and a
// symmetry defect above the gate with enforce_symmetry are numerical_failure
// without a location; range failures of the derivative integrals propagate
// with the location of the integrals module.
template <RealScalar Real> Gradient<Real> hf_gradient(const GradientProblem<Real>& problem);

// The covariance defect max_{g,A} || g_{pi_g(A)} - Q_g g_A ||_inf of a
// 3 x N_nuc gradient over the operations of `group` (GRD-EQ-007); for a
// continuous group over the generators of docs/design/gradients.md,
// "Clarified in implementation, M5 part B".
template <RealScalar Real>
Real symmetry_defect(const linalg::Matrix<Real>& gradient, const symmetry::PointGroup<Real>& group);

// The Cartesian operations of `group` acting on `atoms` nuclei over which the
// defect is taken: all the operations of a finite group, the generators of
// docs/design/gradients.md, "Clarified in implementation, M5 part B", B7, for
// a continuous group (public since M5 part C, for the symmetry constraint).
template <RealScalar Real>
std::vector<symmetry::Operation<Real>> covariance_operations(const symmetry::PointGroup<Real>& group, Index atoms);

// The gate tau_sym = min(256 e max(1, g_scale), tau_F,max / 4) with the
// default tau_F,max = 16 e^(1/2) of the type (docs/design/gradients.md,
// "Thresholds and finite-difference step").
template <RealScalar Real> Real gradient_symmetry_gate(const Real& term_scale);

} // namespace mahoqc::scf_gradient

#endif
