#ifndef MAHOQC_SCF_SCF_HPP
#define MAHOQC_SCF_SCF_HPP

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <array>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace mahoqc::scf {

// SCF-EQ-002. A standalone reduction needs no occupation capacity.
// `spectrum` holds all overlap eigenvalues in ascending order; `retained`
// and `dropped` hold the matching orthonormal eigenvectors of the retained
// and the dropped index sets (the dropped ones are used by the retained-space
// complement term GRD-EQ-004 of M5; zero columns at full rank).
template <RealScalar R> struct Orthogonalization {
    linalg::Matrix<R> x, retained;
    linalg::Vector<R> spectrum;
    linalg::Matrix<R> dropped{};
};
template <RealScalar R>
Orthogonalization<R> reduce_overlap(linalg::ConstMatrixView<R> overlap, const R& cutoff,
                                    Index occupied = 0,
                                    std::optional<Index> reference_rank = std::nullopt);

enum class Method { rhf, uhf, rohf };

// The two-electron parts F^alpha - h and F^beta - h of the spin Fock matrices.
template <RealScalar Real> struct TwoElectronPart {
    linalg::Matrix<Real> alpha, beta;
};

template <RealScalar Real> struct ScfProblem {
    linalg::ConstMatrixView<Real> overlap, kinetic, attraction;
    // All four ERI extents equal overlap.rows(); first index varies fastest.
    std::span<const Real> eri;
    std::array<Index, 4> eri_shape;
    Index n_alpha, n_beta;
    Real nuclear_repulsion;
    // In place of `eri`, which is then empty with a shape of zeros: gives the two-electron
    // parts for the spin densities P^alpha and P^beta (docs/design/scf.md, "Two-electron
    // function"). Only solve() for RHF and UHF takes it. RHF passes half the density twice
    // and uses the first matrix. The views are valid during the call. Both matrices must be
    // K x K, finite and exactly symmetric, or solve() throws invalid_input; an exception of
    // the function passes through solve() unchanged.
    std::function<TwoElectronPart<Real>(linalg::ConstMatrixView<Real> alpha,
                                        linalg::ConstMatrixView<Real> beta)>
        two_electron{};
};

// SYM-EQ-011/012. Species indices refer to the application's current
// catalogue. The application owns the transforms through solve(), replacing
// them only on descent (including inherited descent in the guess provider).
// Provide a certified decomposition: orthogonal transform in the retained
// frame, complete aligned row blocks and their matching compressed actions.
// Replacements must use the same fixed X and keep the Blocking object alive;
// solve checks isometry but does not reconstruct the group representation.
struct SpeciesBlock {
    Index dimension, copies, offset;
    bool paired;
};
struct OrbitalLabel {
    std::size_t species;
    Index copy, row;
};
using Labels = std::array<std::vector<OrbitalLabel>, 2>;
using Allocation = std::vector<std::array<Index, 2>>;
struct PartialFill {
    Index step;
    std::size_t spin, species;
    Index remaining;
};
template <RealScalar R> struct Blocking {
    const linalg::Matrix<R>* transform = nullptr;
    std::vector<SpeciesBlock> blocks;
    std::vector<std::pair<linalg::ConstMatrixView<R>, Index>> actions;
    std::optional<Allocation> fixed;
    std::function<void(PartialFill)> descend;
    // Adaptation::invariance: forbidden blocks and commutators of projectors with actions take
    // the larger of their own limit and this one. Zero leaves their own limits.
    R invariance{};
};

template <RealScalar Real> struct ScfOptions {
    Method method;
    Real overlap_eigenvalue, energy_change, orbital_gradient;
    Index max_iterations;
    // Called once after rank validation, with the corrected X (SCF-EQ-006). May change X within
    // its span.
    std::function<const Blocking<Real>&(linalg::Matrix<Real>&)> prepare{};
};

template <RealScalar Real> ScfOptions<Real> default_options();

template <RealScalar Real> struct ScfGuess {
    linalg::Matrix<Real> occupied; // Spatial for RHF/ROHF (closed then open), alpha for UHF.
    std::optional<linalg::Matrix<Real>> beta{};
    Labels labels{};
};

template <RealScalar Real> struct Iteration {
    Index iteration;
    Real total_energy;
    std::optional<Real> energy_change;
    Real max_residual;
    Index diis_vectors = 0, diis_evicted = 0, diis_pruned = 0;
};

template <RealScalar Real> struct ScfResult {
    Real total, one_electron, two_electron, nuclear_repulsion;
    linalg::Matrix<Real> coefficients, density;
    linalg::Vector<Real> orbital_energies, overlap_eigenvalues;
    Real cutoff;
    Index n_alpha, n_beta;
    std::vector<Iteration<Real>> history;
    struct Unrestricted {
        linalg::Matrix<Real> density_alpha, density_beta, coefficients_beta;
        linalg::Vector<Real> orbital_energies_beta;
        Real spin_squared;
    };
    // In UHF the primary orbital fields hold alpha; density is always total.
    std::optional<Unrestricted> unrestricted{};
    struct RestrictedOpen {
        linalg::Matrix<Real> density_alpha, density_beta;
        Real spin_squared;
    };
    // Primary orbital energies use the Roothaan (1960) convention in ROHF.
    std::optional<RestrictedOpen> restricted_open{};
    Labels labels{};
    bool ambiguous_filling = false;
};

// linalg::metric_limit for the orbitals of a result, from its own overlap spectrum. Empty, too, if
// the retained eigenvalues are not exactly those that reach the cutoff.
template <RealScalar Real> std::optional<Real> metric_limit(const ScfResult<Real>& result);

// The physical spin Fock matrices F^alpha and F^beta of given spin densities
// (UHF-EQ-001; RHF-EQ-001 for method rhf, where both equal F of the total
// density alpha + beta) and the electronic energy parts of SCF-EQ-001, by the
// same AO contraction that solve() uses. For ROHF they are the two physical
// spin Fock matrices, not the Roothaan operator. Only the one-electron
// matrices and the repulsion integrals of `problem` are used; the electron
// counts are ignored. With `compensated` the AO sums use the compensated
// summation of the symmetry-enabled SCF. Used by the M5 gradient (GRD-EQ-003).
// Reads `eri`; a problem with `two_electron` is refused with invalid_input.
template <RealScalar Real> struct SpinFock {
    linalg::Matrix<Real> alpha, beta;
    Real one_electron, two_electron;
};
template <RealScalar Real>
SpinFock<Real> spin_fock(const ScfProblem<Real>& problem, Method method,
                         linalg::ConstMatrixView<Real> alpha_density,
                         linalg::ConstMatrixView<Real> beta_density, bool compensated);

// The two-electron part alone, G^alpha and G^beta of RSP-EQ-001, for any symmetric matrices in
// the place of the spin densities (RHF: both are that of their sum), by the contraction of
// spin_fock: the same bits as spin_fock for one-electron matrices that are zero. No digits are
// lost for small densities, as they are in h + G - h. Used by the orbital response.
// Only shapes are tested, invalid_input as in spin_fock. The matrices and integrals are the
// caller's: a density that is not finite gives elements that are not finite.
// Reads `eri`; a problem with `two_electron` is refused with invalid_input.
template <RealScalar Real>
TwoElectronPart<Real> two_electron_part(const ScfProblem<Real>& problem, Method method,
                                        linalg::ConstMatrixView<Real> alpha_density,
                                        linalg::ConstMatrixView<Real> beta_density,
                                        bool compensated);

// Whether `labels` are whole copies of the species in `blocks`: the rows of a copy
// are consecutive from zero, no copy crosses one of `boundaries`, which are numbers
// of preceding orbitals, and each copy number of each species occurs exactly once.
// Species may interleave, copy numbers may come in any order, a species may have no
// copy. Without symmetry both are empty. The storage used is of the size of the
// arguments, whatever multiplicities are declared; offsets are not read.
bool whole_copies(std::span<const SpeciesBlock> blocks, std::span<const OrbitalLabel> labels,
                  std::span<const Index> boundaries);

// The final in-class step of solve() for any symmetric operator over n orthonormal
// orbitals, with two classes: the first `occupied` orbitals and the others. Each
// species has one matrix over all its copies in a class, whose rotation is that of
// every row; the two rows of a conjugate pair form one Hermitian problem
// (SYM-EQ-011, SYM-EQ-012, SYM-EQ-110). Within a class the new orbitals are whole
// copies by ascending energy, ties in species order.
//
// `labels` are whole_copies() of `blocks` with the boundary `occupied`; without
// symmetry both are empty and a class is one matrix. Of a block the step uses the
// dimension, the number of copies and `paired`; only the labels say where the
// orbitals of a species are. The labels returned belong to the new orbitals.
// Precondition, not tested: copies are equivalent and their partners oriented alike.
// Whether the result is diagonal is for the caller to test. Errors: arguments that
// do not fit together, internal_error; a failed eigensolution or a number that is
// not finite, numerical_failure. Every message names `stage`.
template <RealScalar Real> struct ClassRotation {
    linalg::Matrix<Real> rotation; // new orbitals = old orbitals * rotation
    linalg::Vector<Real> energies;
    std::vector<OrbitalLabel> labels;
};
template <RealScalar Real>
ClassRotation<Real> canonicalize(std::span<const SpeciesBlock> blocks,
                                 const linalg::Matrix<Real>& op, Index occupied,
                                 std::vector<OrbitalLabel> labels, const std::string& stage);

// A guess provider, if supplied, runs only after successful overlap reduction.
// It can perform deferred restart validation without making the solver depend on I/O.
template <RealScalar Real>
ScfResult<Real> solve(const ScfProblem<Real>& problem, const ScfOptions<Real>& options,
                      const std::function<ScfGuess<Real>()>& guess = {});

template <RealScalar Real>
ScfResult<Real> solve(const ScfProblem<Real>& problem, const ScfOptions<Real>& options,
                      const ScfGuess<Real>& guess) {
    return solve<Real>(problem, options, [&guess] {
        return ScfGuess<Real>{guess.occupied.clone(),
                              guess.beta ? std::optional{guess.beta->clone()} : std::nullopt, guess.labels};
    });
}

} // namespace mahoqc::scf

#endif
