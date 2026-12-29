#ifndef MAHOQC_SCF_GRADIENT_PATH_METHOD_HPP
#define MAHOQC_SCF_GRADIENT_PATH_METHOD_HPP

// What HartreeFockEvaluator needs of a method that adds a correlation energy at every geometry:
// one function for all evaluations, the frozen and active occupied orbitals that it returns, their
// way to the next geometry and the measure of their exchange, beside that of the whole space. PTH-EQ-001 and PTH-EQ-002 of
// docs/formulation/gradients/correlated-paths.md; contract: docs/design/mp2-gradients.md,
// "Evaluator with a method" and "Three events". No method is known here: only that two sets divide
// the occupied orbitals of a spin.

#include "mahoqc/scf_gradient/scf_gradient.hpp"
#include "mahoqc/symmetry/species.hpp"

#include <array>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace mahoqc::scf_gradient {

// Orbitals of one spin over the functions; for ROHF semicanonical ones. Either may have no column.
template <RealScalar Real> struct OrbitalSets {
    linalg::Matrix<Real> frozen, active;
};

// Borrowed: the owners stay alive, unchanged and in their places until the function returns.
template <RealScalar Real> struct MethodPoint {
    Index number;               // of the evaluation, from 1
    std::optional<Index> start; // the evaluation that it starts from; none for the first one
    // Molecule, basis, integrals, SCF result, cutoff and group of this geometry.
    const GradientProblem<Real>& problem;
    const scf::ScfOptions<Real>& options;          // those of its SCF
    const scf::Orthogonalization<Real>& reduction; // the one overlap reduction of this geometry
    const symmetry::Adaptation<Real>* adaptation;  // those of its SCF, both or none
    const symmetry::SpeciesSet<Real>* catalogue;
    // For each entry of the sets of `start` both sets at this geometry; none for a spin without
    // both kinds of orbitals. Empty for the first evaluation.
    std::span<const std::optional<OrbitalSets<Real>>> carried;
};

template <RealScalar Real> struct MethodEvaluation {
    Real energy;                   // the one that belongs to the gradient
    Real energy_scale;             // the sum of the magnitudes it is accumulated from
    linalg::Matrix<Real> gradient; // of the total, 3 x N_nuc
    std::optional<Real> symmetry_defect;
    std::vector<std::string> warnings;
    // One entry for RHF, alpha and beta otherwise.
    std::vector<OrbitalSets<Real>> sets;
};

// Not called again for a run after an error, of its own or of the evaluator.
template <RealScalar Real>
using PathMethod = std::function<MethodEvaluation<Real>(const MethodPoint<Real>&)>;

// PTH-EQ-001 for each spin: both sets projected into the span of `x` and orthonormalized together,
// by one call of carry_orbitals, whose error for a lost rank it has. None for a spin without both.
template <RealScalar Real>
std::vector<std::optional<OrbitalSets<Real>>> carry_sets(std::span<const OrbitalSets<Real>> sets,
                                                         const linalg::Matrix<Real>& overlap,
                                                         const linalg::Matrix<Real>& x);

// mu of PTH-EQ-002 for one spin with both kinds of orbitals, from the eigenvalues of M^T M as in
// smallest_overlap: near zero it is resolved to about e^(1/2).
template <RealScalar Real>
Real core_mixing(const linalg::Matrix<Real>& frozen, const linalg::Matrix<Real>& active,
                 linalg::ConstMatrixView<Real> overlap, const OrbitalSets<Real>& carried);

// Whether a mixing is an exchange: above 1/sqrt(2). Equality is none.
template <RealScalar Real> bool core_exchanged(const Real& mixing);

// The error of an exchange, numerical_failure without a location, for the first spin above the
// limit, alpha before beta. RHF hands over its one number twice.
template <RealScalar Real>
void require_no_exchange(const std::array<std::optional<Real>, 2>& mixing);

// The continuity that the evaluator returns, with a method and without one: the smallest singular
// value of C_new^T S C_carried over the whole occupied spaces, by smallest_overlap. For UHF the
// smaller one of alpha and `beta`; for ROHF that of all occupied orbitals and of the first `closed`
// ones; for RHF `closed` is not read.
template <RealScalar Real>
Real occupied_continuity(scf::Method method, const linalg::Matrix<Real>& alpha,
                         const std::optional<linalg::Matrix<Real>>& beta,
                         const linalg::Matrix<Real>& overlap,
                         const linalg::Matrix<Real>& carried_alpha,
                         const std::optional<linalg::Matrix<Real>>& carried_beta, Index closed);

} // namespace mahoqc::scf_gradient

#endif
