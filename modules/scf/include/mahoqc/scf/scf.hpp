#ifndef MAHOQC_SCF_SCF_HPP
#define MAHOQC_SCF_SCF_HPP

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <array>
#include <functional>
#include <optional>
#include <span>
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

template <RealScalar Real> struct ScfProblem {
    linalg::ConstMatrixView<Real> overlap, kinetic, attraction;
    // All four ERI extents equal overlap.rows(); first index varies fastest.
    std::span<const Real> eri;
    std::array<Index, 4> eri_shape;
    Index n_alpha, n_beta;
    Real nuclear_repulsion;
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
};

template <RealScalar Real> struct ScfOptions {
    Method method;
    Real overlap_eigenvalue, energy_change, orbital_gradient;
    Index max_iterations;
    // Called once after rank validation. May refine X within its span.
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

// The physical spin Fock matrices F^alpha and F^beta of given spin densities
// (UHF-EQ-001; RHF-EQ-001 for method rhf, where both equal F of the total
// density alpha + beta) and the electronic energy parts of SCF-EQ-001, by the
// same AO contraction that solve() uses. For ROHF they are the two physical
// spin Fock matrices, not the Roothaan operator. Only the one-electron
// matrices and the repulsion integrals of `problem` are used; the electron
// counts are ignored. With `compensated` the AO sums use the compensated
// summation of the symmetry-enabled SCF. Used by the M5 gradient (GRD-EQ-003).
template <RealScalar Real> struct SpinFock {
    linalg::Matrix<Real> alpha, beta;
    Real one_electron, two_electron;
};
template <RealScalar Real>
SpinFock<Real> spin_fock(const ScfProblem<Real>& problem, Method method,
                         linalg::ConstMatrixView<Real> alpha_density,
                         linalg::ConstMatrixView<Real> beta_density, bool compensated);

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
