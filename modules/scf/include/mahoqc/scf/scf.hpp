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
template <RealScalar R> struct Orthogonalization {
    linalg::Matrix<R> x, retained;
    linalg::Vector<R> spectrum;
};
template <RealScalar R>
Orthogonalization<R> reduce_overlap(linalg::ConstMatrixView<R> overlap, const R& cutoff,
                                    Index occupied = 0);

enum class Method { rhf, uhf, rohf };

template <RealScalar Real> struct ScfProblem {
    linalg::ConstMatrixView<Real> overlap, kinetic, attraction;
    // All four ERI extents equal overlap.rows(); first index varies fastest.
    std::span<const Real> eri;
    std::array<Index, 4> eri_shape;
    Index n_alpha, n_beta;
    Real nuclear_repulsion;
};

template <RealScalar Real> struct ScfOptions {
    Method method;
    Real overlap_eigenvalue, energy_change, orbital_gradient;
    Index max_iterations;
};

template <RealScalar Real> ScfOptions<Real> default_options();

template <RealScalar Real> struct ScfGuess {
    linalg::Matrix<Real> occupied; // Spatial for RHF/ROHF (closed then open), alpha for UHF.
    std::optional<linalg::Matrix<Real>> beta{};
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
};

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
                              guess.beta ? std::optional{guess.beta->clone()} : std::nullopt};
    });
}

} // namespace mahoqc::scf

#endif
