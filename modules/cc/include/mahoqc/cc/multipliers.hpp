#ifndef MAHOQC_CC_MULTIPLIERS_HPP
#define MAHOQC_CC_MULTIPLIERS_HPP

// The CCSD multipliers lambda. See docs/design/cc-gradients.md, "Multipliers", and for
// all factors docs/formulation/cc/cc-gradient-conventions.md. Real orbitals only.

#include "mahoqc/cc/solver.hpp"

#include <type_traits>
#include <vector>

namespace mahoqc::cc {

template <RealScalar Real> struct MultiplierOptions {
    // Norm of eta in hartree, CCG-EQ-001. As for the amplitudes, a caller with a
    // molecule sets default_residual(n).
    Real residual = default_residual<Real>(0);
    Index max_iterations = SolverOptions<Real>{}.max_iterations; // evaluations, at least 1
    Index diis_size = 8;                                         // 0 to 8
    Index memory_limit = Index{512} << 20;                       // bytes
};

// One evaluation of eta.
template <RealScalar Real> struct MultiplierIteration {
    Index iteration; // from 1
    Real residual;
    Index diis_pairs; // used for these multipliers; 0 for a plain step
};

template <RealScalar Real> struct Multipliers {
    Amplitudes<Real> lambda; // those of the last evaluation, in the form of the space
    std::vector<MultiplierIteration<Real>> history; // empty without an excitation
    Index planned_bytes = 0, peak_bytes = 0;
};

// eta at any amplitudes and multipliers: CCG-EQ-020, 021 and 024, or for the closed
// shell CCG-EQ-030 and 031. `source` is null or is added with factor one; for the closed
// shell it is that of CCG-EQ-058, not the sum over the spins. All arrays have the form
// and shape of the space, and t, lambda and the source the symmetry of amplitudes, which
// is not tested. The result has it exactly.
//
// Errors: shapes or forms that do not fit, internal_error; a number that is not finite,
// numerical_failure.
template <RealScalar Real>
Amplitudes<Real> multiplier_residual(const ReferenceSpace<Real>& space,
                                     const ContractionBackend<Real>& backend,
                                     const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
                                     const std::type_identity_t<Amplitudes<Real>>* source);

// Solves eta = 0 from lambda = t by the steps and the extrapolation of solve(). It stops
// when the norm of eta is below options.residual, in the first evaluation too.
// `held_bytes` is what waits beside this phase; it belongs to the plan.
//
// Errors in this order: options out of range or shapes that do not fit, internal_error;
// a denominator that solve() refuses, numerical_failure; a plan above the limit,
// invalid_input at cc.memory_mib. Then numbers that are not finite, numerical_failure, and
// no convergence, not_converged. Without an excitation the backend is asked for nothing
// and there is no plan.
template <RealScalar Real>
Multipliers<Real>
solve_multipliers(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                  const Amplitudes<Real>& t, const std::type_identity_t<Amplitudes<Real>>* source,
                  const MultiplierOptions<Real>& options, Index held_bytes);

} // namespace mahoqc::cc

#endif
