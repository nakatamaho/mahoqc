#ifndef MAHOQC_CC_SOLVER_HPP
#define MAHOQC_CC_SOLVER_HPP

// The CCSD iteration. See docs/design/cc.md, "Solver".

#include "mahoqc/cc/residual.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/scf/scf.hpp"

#include <concepts>
#include <optional>
#include <vector>

namespace mahoqc::cc {

// The default threshold of the residual in hartree, max(8 e^(3/4), 32 e n), for n
// retained spatial orbitals, frozen ones included. The first term is that of the SCF,
// the second an empirical allowance for rounding: docs/design/cc.md, "Default of
// cc_residual".
template <RealScalar Real> Real default_residual(Index retained_orbitals) {
    return math::max(scf::default_options<Real>().orbital_gradient,
                     Real(Real(32) * scalar_traits<Real>::epsilon() *
                          math::from_integer<Real>(retained_orbitals)));
}

// The thresholds are in hartree. The solver does not see the frozen orbitals and so
// cannot know n: the initial value of `residual` is the first term alone, and a caller
// with a molecule sets default_residual(n) or a given number.
template <RealScalar Real> struct SolverOptions {
    Real residual = default_residual<Real>(0);
    Real energy_change = scf::default_options<Real>().energy_change;
    // Residual evaluations, at least 2. The scalar type decides, at every precision.
    Index max_iterations = [] {
#if defined(MAHOQC_ENABLE_MPFR)
        if constexpr (std::same_as<Real, MultiPrecision>) {
            return Index{300};
        }
#endif
        return Index{100};
    }();
    Index diis_size = 8;                   // 0 to 8; no extrapolation below 2
    Index memory_limit = Index{512} << 20; // bytes
};

// One residual evaluation.
template <RealScalar Real> struct SolverIteration {
    Index iteration; // from 1
    Real correlation_energy;
    std::optional<Real> energy_change; // signed; empty in the first evaluation
    Real residual;                     // CC-EQ-022
    Index diis_pairs;                  // used for these amplitudes; 0 for a plain step
};

template <RealScalar Real> struct Solution {
    Amplitudes<Real> amplitudes; // those of the last evaluation
    CorrelationEnergy<Real> energy;
    Real total_energy;
    std::vector<SolverIteration<Real>> history; // empty without an excitation
    Index planned_bytes = 0;                    // of CCSD; zero without an excitation
};

// The equations of the form of `space`, from zero amplitudes, which have that form
// in the result too. The backend holds the integrals of the
// orbitals of `space`.
//
// Errors: options out of range, or a closed-shell space whose second element is
// not empty, internal_error; a denominator that is not below
// -g for singles or -2g for doubles, g being space.gap_limit, numerical_failure;
// a plan above the limit, invalid_input, before anything is allocated; no
// convergence, not_converged; numbers that are not finite, numerical_failure.
template <RealScalar Real>
Solution<Real> solve(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                     const SolverOptions<Real>& options = {});

} // namespace mahoqc::cc

#endif
