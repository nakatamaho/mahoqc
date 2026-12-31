#ifndef MAHOQC_CC_TRIPLES_GRADIENT_HPP
#define MAHOQC_CC_TRIPLES_GRADIENT_HPP

// What the correction E(T) of CCSD(T) adds to a derivative: the source of the multiplier
// equations, a one-particle density and weights of ordinary repulsion integrals. See
// docs/formulation/cc/triples-gradient.md and docs/design/cc-gradients.md, "Triples".

#include "mahoqc/cc/contraction.hpp"
#include "mahoqc/cc/reference.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <array>
#include <optional>
#include <span>
#include <vector>

namespace mahoqc::cc {

// `averaged` keeps the parts of G symmetric in b, d and of H symmetric in l, j, which is
// all that a gradient needs. A density matrix of order two needs `full`.
enum class WeightStorage { averaged, full };

// The weights of CCG-EQ-052, or the spin sums of CCG-EQ-056, over the active orbitals, each
// index counted from zero in its space. The spins are those of the first and of the second
// pair of the integral. The closed shell has one set, which every pair of spins names.
//
//   G(b, d, c, i) of (b d|c i): full in this order; averaged as (pair(b, d), c, i)
//   H(l, j, k, a) of (l j|k a): full in this order; averaged as (pair(l, j), k, a)
//   K(j, b, k, c) of (j b|k c): in this order, for the spins (alpha, alpha), (beta, beta) and
//                               (alpha, beta); the element of (beta, alpha) is K(k, c, j, b)
//
// An averaged element is the mean of the two orders and stands for both of them. K, and the
// weights of equal spins under the exchange of the electrons, are symmetric exactly. A
// block without a possible triple is empty.
template <RealScalar Real> class TriplesWeights {
  public:
    TriplesWeights() = default; // without a triple
    // Zeros for every block of a pair of spins that a possible triple contributes to.
    TriplesWeights(WeightStorage storage, bool closed_shell, OrbitalCounts alpha,
                   OrbitalCounts beta);

    WeightStorage storage() const noexcept { return storage_; }
    bool closed_shell() const noexcept { return closed_shell_; }
    OrbitalCounts counts(Spin s) const noexcept { return counts_[s == Spin::alpha ? 0 : 1]; }

    std::span<Real> g(Spin sigma, Spin tau) { return view(g_[at(sigma, tau)]); }
    std::span<const Real> g(Spin sigma, Spin tau) const { return view(g_[at(sigma, tau)]); }
    std::span<Real> h(Spin sigma, Spin tau) { return view(h_[at(sigma, tau)]); }
    std::span<const Real> h(Spin sigma, Spin tau) const { return view(h_[at(sigma, tau)]); }
    // (beta, alpha) is not held: internal_error.
    std::span<Real> k(Spin sigma, Spin tau) { return view(k_[held(sigma, tau)]); }
    std::span<const Real> k(Spin sigma, Spin tau) const { return view(k_[held(sigma, tau)]); }

    // The place of a pair in either order: the lower triangle by columns.
    static Index pair(Index p, Index q, Index n) noexcept {
        const Index row = p < q ? q : p, column = p < q ? p : q;
        return row + column * (2 * n - column - 1) / 2;
    }
    Index bytes() const; // of all elements

  private:
    using Block = linalg::Vector<Real>;
    std::size_t at(Spin sigma, Spin tau) const noexcept {
        return closed_shell_ ? 1
                             : (sigma == Spin::alpha ? 0U : 2U) + (tau == Spin::alpha ? 0U : 1U);
    }
    std::size_t held(Spin sigma, Spin tau) const {
        detail::require(closed_shell_ || sigma == tau || sigma == Spin::alpha,
                        "cc: this block of the triples weights is not held");
        return at(sigma, tau);
    }
    static std::span<Real> view(Block& x) { return {x.data(), static_cast<std::size_t>(x.size())}; }
    static std::span<const Real> view(const Block& x) {
        return {x.data(), static_cast<std::size_t>(x.size())};
    }

    WeightStorage storage_ = WeightStorage::averaged;
    bool closed_shell_ = false;
    std::array<OrbitalCounts, 2> counts_{};
    std::array<Block, 4> g_, h_, k_; // alpha alpha, alpha beta, beta alpha, beta beta
};

template <RealScalar Real> struct TriplesDerivative {
    // E(T) of the pass over the holes, in hartree, which is the one to report, and its parts
    // as in TriplesCorrection.
    Real correction{}, connected{}, singles{}, fock{};
    Real second_energy{}; // E(T) of the pass over the particles, a check
    // Limits of a difference between two orders of summation: for E(T), `connected`,
    // `singles` and `fock`.
    std::array<Real, 4> energy_limits{};
    // As solve_multipliers takes it: CCG-EQ-050, or CCG-EQ-058 for the closed shell. Without
    // a triple it has no element, and there is no source.
    Amplitudes<Real> source;
    // D(T) of CCG-EQ-051 for both spins, or the spin sum of CCG-EQ-056, over the active
    // orbitals, the occupied ones first; exactly symmetric.
    std::vector<linalg::Matrix<Real>> density{};
    TriplesWeights<Real> weights{};
    std::optional<Real> smallest_denominator{}; // least magnitude, hartree; empty without a triple
    Index planned_bytes = 0, peak_bytes = 0;
};

// The factor of the limit below in every program, by decision of the owner of 2026-12-30: the
// largest share of the limit that correct runs needed is then 2.0e-3
// (docs/verification/cc-gradients.md, "Calibration of the checks").
inline constexpr int pass_limit_factor = 1;

// The contributions of the triples for amplitudes that need not solve anything, by one pass
// over triples of holes and one over triples of particles.
//
// `memory_limit` bounds the bytes of this phase, t included, and `held_bytes`, what others
// hold meanwhile. The two energies may differ by `limit_factor` times the scale of
// docs/design/cc-gradients.md; every program gives `pass_limit_factor`.
//
// Errors, in this order: options out of range, shapes that do not fit, internal_error; a
// denominator that is not below -3g, numerical_failure, with the text of
// solve_with_triples(); a plan above the limit, invalid_input at cc.memory_mib; numbers that
// are not finite, and energies of the two passes that disagree, numerical_failure. Without a
// possible triple all numbers are exactly zero, the plan is `held_bytes`, and the backend
// is asked for nothing.
template <RealScalar Real>
TriplesDerivative<Real>
triples_derivative(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                   const Amplitudes<Real>& t, WeightStorage storage, Index memory_limit,
                   Index held_bytes, const Real& limit_factor);

// Theta(T) of CCG-EQ-053 for each set of the space: AO functions by active orbitals, the
// occupied ones first. The weights may be of either storage. Zeros without a triple; empty
// weights for a space that has one are an internal_error, as are those of other orbitals.
template <RealScalar Real>
std::vector<linalg::Matrix<Real>> triples_theta(const ReferenceSpace<Real>& space,
                                                const ContractionBackend<Real>& backend,
                                                const TriplesWeights<Real>& weights);

} // namespace mahoqc::cc

#endif
