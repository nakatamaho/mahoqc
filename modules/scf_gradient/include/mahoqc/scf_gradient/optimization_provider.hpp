#ifndef MAHOQC_SCF_GRADIENT_OPTIMIZATION_PROVIDER_HPP
#define MAHOQC_SCF_GRADIENT_OPTIMIZATION_PROVIDER_HPP

// The Hartree-Fock adapter to the provider interface of `optimization` (M5
// part C; docs/design/gradients.md, "Hartree-Fock adapters in
// `scf_gradient`", "Symmetry interaction" and "Clarified in implementation,
// M5 part C"), and the symmetry constraint of a fixed working group
// ("Symmetry constraint"). One evaluator keeps basis, method, thresholds,
// symmetry policy and numerical context fixed, evaluates the SCF energy and
// the analytic gradient at each geometry, and keeps the converged orbitals of
// the latest evaluation and of its start for later `start` arguments. With a
// method (path_method.hpp, M10 part E) energy and gradient are those of its
// function.

#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/optimization/optimization.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/scf_gradient/path_method.hpp"
#include "mahoqc/scf_gradient/scf_gradient.hpp"
#include "mahoqc/symmetry/geometry.hpp"
#include "mahoqc/symmetry/species.hpp"
#include "mahoqc/system/molecule.hpp"

#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace mahoqc::scf_gradient {

template <RealScalar Real> struct EvaluatorSettings {
    // The molecule of the first evaluation (the projected molecule with
    // symmetry enabled); later geometries replace its positions.
    system::Molecule<Real> molecule;
    // The basis of a molecule at a geometry (the same basis input and data).
    std::function<basis::BasisSet<Real>(const system::Molecule<Real>&)> basis;
    basis::FunctionKind kind;
    // Method, thresholds and iteration cap of every SCF; `prepare` is ignored.
    scf::ScfOptions<Real> options;
    // The symmetry policy. With symmetry enabled: the fixed working group of
    // the first evaluation (after any descent), its catalogue, the fixed
    // occupations if requested, and the group detected at the first
    // evaluation with the detection options, for the larger-group warning.
    // Null `working` means symmetry disabled.
    const symmetry::PointGroup<Real>* working = nullptr;
    const symmetry::SpeciesSet<Real>* catalogue = nullptr;
    std::optional<scf::Allocation> occupations{};
    const symmetry::PointGroup<Real>* detected = nullptr;
    symmetry::Options<Real> detection{};
    // The function of a method beyond Hartree-Fock and the scale of the noise
    // of its gradient, hartree per bohr: both or none.
    PathMethod<Real> method{};
    std::optional<Real> gradient_noise{};
};

// The energy scale of an SCF result for the energy resolution of the
// optimizer (docs/design/gradients.md, C18; owner decision 2026-12-14):
// |E_1| + |E_2| + E_nuc, the one- and two-electron energies (totals over the
// spins for UHF and ROHF) and the nuclear repulsion of the result.
template <RealScalar Real> Real energy_scale(const scf::ScfResult<Real>& result);

// The first evaluation, converged by the SCF driver of the executable.
template <RealScalar Real> struct FirstEvaluation {
    Real energy;
    Real energy_scale;                 // energy_scale() of its SCF result
    linalg::Matrix<Real> gradient;     // 3 x N_nuc
    std::optional<Real> symmetry_defect;
    Index scf_iterations;
    std::vector<std::string> warnings; // of the gradient
    // The occupied orbitals (AO coefficients) and their labels: spatial (RHF,
    // ROHF, closed then open) or alpha, and beta for UHF.
    linalg::Matrix<Real> occupied;
    std::optional<linalg::Matrix<Real>> occupied_beta;
    scf::Labels labels;
    Index retained, dropped;
    // With a method: energy, energy_scale, gradient, symmetry_defect and
    // warnings are those of its function at this point, and these its sets.
    std::vector<OrbitalSets<Real>> sets{};
};

// What the evaluator keeps of each later evaluation, for the output.
template <RealScalar Real> struct EvaluationRecord {
    system::Molecule<Real> molecule;
    scf::ScfResult<Real> result;
    std::optional<Gradient<Real>> gradient; // none with a method, which keeps its own
    // The name of a strictly larger group detected at this geometry, if any.
    std::optional<std::string> larger_group;
};

template <RealScalar Real> class HartreeFockEvaluator {
  public:
    HartreeFockEvaluator(EvaluatorSettings<Real> settings, FirstEvaluation<Real> first);

    // The provider call (optimization::Provider::evaluate). The first call
    // returns the first evaluation and must be at its geometry; later calls
    // run the SCF from the occupied orbitals of evaluation `start` carried to
    // the new geometry, and the gradient. With a method both sets of each spin
    // are carried before the SCF and its function is called after it.
    // An error ends the run: it has used up a number and may have come after
    // the function has succeeded, so that neither the evaluator nor what the
    // function keeps may be used for another evaluation.
    optimization::Evaluation<Real> evaluate(const linalg::Matrix<Real>& geometry, std::optional<Index> start);

    // The record of evaluation `number` (from 2); null for the first. Only the
    // records of the latest evaluation and of its start are kept (the only
    // possible final points); null for a released one.
    const EvaluationRecord<Real>* record(Index number) const;

    const EvaluatorSettings<Real>& settings() const noexcept { return settings_; }

  private:
    struct Orbitals {
        linalg::Matrix<Real> occupied;
        std::optional<linalg::Matrix<Real>> beta;
        scf::Labels labels;
        std::vector<OrbitalSets<Real>> sets; // of the method
    };
    EvaluatorSettings<Real> settings_;
    FirstEvaluation<Real> first_;
    Index count_ = 0;
    std::map<Index, Orbitals> orbitals_;
    std::map<Index, EvaluationRecord<Real>> records_;
};

// The provider of `evaluator`: gradient_noise is that of its settings, without
// a method the orbital-gradient threshold of its SCF options; molecule the
// molecule of its first evaluation.
template <RealScalar Real>
optimization::Provider<Real> make_optimization_provider(std::shared_ptr<HartreeFockEvaluator<Real>> evaluator);

// The occupied orbitals carried to a new geometry (docs/design/gradients.md,
// "Later evaluations"): each block projected into the retained span with
// Pi_S = X X^T S and orthonormalized by C (C^T S C)^(-1/2); for ROHF
// (`closed` > 0) the first `closed` columns first, then the rest after their
// span is removed. Fails with numerical_failure when a block loses rank.
template <RealScalar Real>
linalg::Matrix<Real> carry_orbitals(const linalg::Matrix<Real>& occupied, const linalg::Matrix<Real>& overlap,
                                    const linalg::Matrix<Real>& x, Index closed);

// The smallest singular value of A^T S B for two blocks of the same width
// (the branch diagnostic of docs/design/gradients.md); 1 for empty blocks.
template <RealScalar Real>
Real smallest_overlap(const linalg::Matrix<Real>& a, const linalg::Matrix<Real>& overlap, const linalg::Matrix<Real>& b);

// The symmetry constraint of a fixed working group (docs/design/gradients.md,
// "Symmetry constraint"): center o of the group and Pi_sym, the average of
// T_g over a finite group, and for a continuous group the projector onto the
// common fixed space of the generators.
template <RealScalar Real>
optimization::SymmetryConstraint<Real> symmetry_constraint(const symmetry::PointGroup<Real>& group, Index atoms);

} // namespace mahoqc::scf_gradient

#endif
