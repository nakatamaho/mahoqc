#ifndef MAHOQC_OPTIMIZATION_OPTIMIZATION_HPP
#define MAHOQC_OPTIMIZATION_OPTIMIZATION_HPP

// Geometry optimization by trust-region BFGS in Cartesian coordinates (M5
// part C): OPT-EQ-001 to OPT-EQ-006 of
// docs/formulation/gradients/geometry-optimization.md, with the parameters
// and rules of docs/design/gradients.md, "Optimizer (part C)", "Provider
// interfaces" and "Symmetry constraint", and their clarifications ("Clarified
// in implementation, M5 part C"). The module is method independent: energies
// and gradients come from a Provider (owner decision D2), and it depends only
// on core, linalg and system. All arithmetic is in Real under the active
// numerical context.

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/system/molecule.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <type_traits>
#include <vector>

namespace mahoqc::optimization {

// The result of one energy-and-gradient evaluation of a provider.
template <RealScalar Real> struct Evaluation {
    Real energy;                    // hartree
    // The energy scale S >= 0 of this evaluation, hartree: the sum of the
    // magnitudes of the components the energy is accumulated from (for HF
    // |E_1| + |E_2| + E_nuc, owner decision 2026-12-14). It sets the energy
    // resolution epsilon_E = c_E e max(1, S); a provider without components
    // supplies |energy|.
    Real energy_scale;
    linalg::Matrix<Real> gradient;  // 3 x N_nuc, hartree per bohr, direction fastest
    // The smallest overlap between the state found and the state carried from
    // `start`, in [0, 1]; absent for the first evaluation or a method without one.
    std::optional<Real> continuity{};
    // The symmetry defect, already checked by the provider; absent without symmetry.
    std::optional<Real> symmetry_defect{};
    Index inner_iterations = 0;     // work count (the SCF iterations for HF)
    std::vector<std::string> warnings{};
};

// The energy-and-gradient provider (docs/design/gradients.md, "Interfaces in
// `optimization` and `frequencies`").
//
// evaluate(geometry, start): energy and gradient at `geometry`, a 3 x N_nuc
// matrix in bohr in the atom order and frame of `molecule`. `start` is the
// number (from 1) of an earlier evaluation from which the provider may carry
// its internal state: the accepted point the step starts from; none for the
// first evaluation. An error thrown by evaluate is an error of the run.
//
// gradient_noise: the scale of the noise of a gradient component (for HF the
// orbital-gradient threshold in effect), the floor of the force thresholds.
//
// molecule: the molecule whose geometry is varied; its positions are the
// starting geometry.
template <RealScalar Real> struct Provider {
    std::function<Evaluation<Real>(const linalg::Matrix<Real>& geometry, std::optional<Index> start)>
        evaluate;
    Real gradient_noise;
    system::Molecule<Real> molecule;
};

// The symmetry constraint (docs/design/gradients.md, "Symmetry constraint"):
// the center o and the orthogonal projector Pi_sym (3 N_nuc x 3 N_nuc, rows
// and columns in the stacked order, direction fastest) onto symmetric
// Cartesian displacements.
template <RealScalar Real> struct SymmetryConstraint {
    std::array<Real, 3> center;
    linalg::Matrix<Real> projector;
};

template <RealScalar Real> struct OptimizationSettings {
    Real max_force, rms_force;               // tau_F, hartree per bohr
    Real max_displacement, rms_displacement; // tau_D, bohr
    Real initial_trust_radius;               // Delta_0, bohr
    Real max_trust_radius;                   // Delta_max, bohr
    Real initial_hessian_scale;              // k_0, hartree per bohr squared
    Index max_evaluations;                   // the evaluation cap
    Real energy_resolution_factor;           // c_E of epsilon_E = c_E e max(1, S)
};

// The defaults of docs/design/gradients.md, "Thresholds and finite-difference
// step" and "Optimizer (part C)": tau_F,max = 16 e^(1/2), tau_F,rms = 8 e^(1/2),
// tau_D,max = 64 e^(1/2), tau_D,rms = 32 e^(1/2), Delta_0 = 3/10, Delta_max = 1,
// k_0 = 1/2, cap 100, c_E = 16.
template <RealScalar Real> OptimizationSettings<Real> default_settings();

// epsilon_E = c_E e max(1, S) for the energy scale S of an evaluation
// (Evaluation::energy_scale; docs/design/gradients.md, C18).
template <RealScalar Real> Real energy_resolution(const Real& factor, const Real& scale);

enum class HessianUpdate { none, bfgs, skipped };

// The four measures of OPT-EQ-006.
template <RealScalar Real> struct Measures {
    Real max_force, rms_force, max_displacement, rms_displacement;
};

template <RealScalar Real>
bool forces_converged(const Measures<Real>& measures, const OptimizationSettings<Real>& settings);
template <RealScalar Real>
bool converged(const Measures<Real>& measures, const OptimizationSettings<Real>& settings);

// One row per evaluated point (docs/design/gradients.md, "Output documents",
// and "Clarified in implementation, M5 part C").
template <RealScalar Real> struct IterationRow {
    Index iteration;                    // the evaluation number, from 1
    Real energy;                        // at the evaluated point
    std::optional<Real> energy_change;  // E(evaluated) - E(current accepted); none first
    Measures<Real> measures;
    Real trust_radius;                  // the radius after the decision of this row
    std::optional<Real> ratio;          // OPT-EQ-004; none first and when unresolved
    bool accepted;
    HessianUpdate hessian_update;
    Index inner_iterations;
    std::optional<Real> symmetry_defect;
    std::optional<Real> branch_overlap; // the provider's continuity
};

template <RealScalar Real> struct OptimizationResult {
    std::vector<IterationRow<Real>> iterations;
    linalg::Matrix<Real> final_geometry;          // 3 x N_nuc, bohr
    Evaluation<Real> final_evaluation;            // at final_geometry
    Index final_evaluation_number = 0;            // its number, from 1
    std::vector<linalg::Matrix<Real>> trajectory; // the accepted geometries in order
    Measures<Real> final_measures;
    Real energy_resolution;                       // epsilon_E of the final evaluation
    Index search_dimension = 0;                   // rank of Pi at the final geometry
    Index external_count = 0;                     // n_ext at the final geometry
    std::vector<std::string> warnings;            // distinct, in order of first appearance
};

// Minimizes the provider's energy from the positions of its molecule by the
// trust-region BFGS of docs/design/gradients.md, "Optimizer (part C)".
//
// Errors: inconsistent settings (a nonpositive or nonfinite value, a force
// threshold below gradient_noise, Delta_0 > Delta_max, a cap below 1) or a
// constraint or gradient of the wrong shape or a negative energy scale is
// internal_error. An error of the
// provider is rethrown with its kind and location and with the message
// prefixed by "Evaluation <k> (<role>): ". A nonfinite energy, energy scale,
// gradient or model quantity, a nonpositive reduced B, a trust-radius collapse and two
// nuclei that coincide after a step are numerical_failure without a
// location. An exhausted cap is not_converged without a location, with the
// last four measures in the message. No partial result is returned with an
// error.
template <RealScalar Real>
OptimizationResult<Real> optimize(const Provider<Real>& provider,
                                  const OptimizationSettings<std::type_identity_t<Real>>& settings,
                                  const std::optional<SymmetryConstraint<std::type_identity_t<Real>>>& constraint);

// The parts of the algorithm, public for the tests.

// An orthonormal basis Z (3 N_nuc x n) of the range of Pi of OPT-EQ-002 at a
// geometry: the eigenvectors of Pi with eigenvalue above 1/2, and the number
// n_ext of orthonormal external vectors of `system`.
template <RealScalar Real> struct SearchSubspace {
    linalg::Matrix<Real> basis;
    Index external_count;
};
template <RealScalar Real>
SearchSubspace<Real> search_subspace(const linalg::Matrix<Real>& geometry,
                                     const std::optional<SymmetryConstraint<std::type_identity_t<Real>>>& constraint);

// The step of OPT-EQ-003 in the subspace spanned by the columns of `basis`
// for the Cartesian matrix B (3 N_nuc x 3 N_nuc) and the gradient g (3 N_nuc
// components; only Z^T g is used), with trust radius `radius`; `predicted` is
// m(p) - m(0), `multiplier` the eta of OPT-EQ-101 and `boundary` whether eta > 0.
template <RealScalar Real> struct Step {
    std::vector<Real> displacement; // Cartesian, 3 N_nuc
    Real predicted;
    Real multiplier;
    bool boundary;
};
template <RealScalar Real>
Step<Real> trust_region_step(const linalg::Matrix<Real>& basis, const linalg::Matrix<Real>& hessian,
                             const std::vector<Real>& gradient, const Real& radius);

// The BFGS update OPT-EQ-005 of the Cartesian B in the subspace of `basis`
// for the Cartesian step s and gradient change y (reduced as Z^T s, Z^T y),
// applied when y^T s > sqrt(e) |y| |s|; B is then replaced by
// Z B_red Z^T + k_0 (I - Z Z^T). Returns bfgs or skipped.
template <RealScalar Real>
HessianUpdate bfgs_update(linalg::Matrix<Real>& hessian, const linalg::Matrix<Real>& basis,
                          const std::vector<Real>& step, const std::vector<Real>& gradient_change,
                          const Real& initial_scale);

// The four measures of OPT-EQ-006 for the projected gradient and the step
// (both Cartesian, 3 N_nuc components; n_c = 3 N_nuc).
template <RealScalar Real>
Measures<Real> measures(const std::vector<Real>& projected_gradient, const std::vector<Real>& step);

} // namespace mahoqc::optimization

#endif
