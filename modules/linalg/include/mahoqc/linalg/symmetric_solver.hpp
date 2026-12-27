#ifndef MAHOQC_LINALG_SYMMETRIC_SOLVER_HPP
#define MAHOQC_LINALG_SYMMETRIC_SOLVER_HPP

// Solution of A z = y for a symmetric A that is given as a product with a vector and may be
// indefinite or singular: minimum residuals with a positive definite preconditioner M, in
// cycles, each of which ends with a residual recomputed from z. See
// docs/formulation/linalg/minimum-residuals.md and docs/design/linear-algebra.md, "Linear
// solver for symmetric systems".

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <functional>

namespace mahoqc::linalg {

// Both functions get views with increment 1 of separate storage and write every element of
// the second one. What they throw passes through solve_symmetric unchanged.
template <RealScalar Real> struct SymmetricSystem {
    using Function = std::function<void(ConstVectorView<Real>, VectorView<Real>)>;
    Function apply;        // A v. The symmetry of A is not tested.
    Function precondition; // M^-1 v, the same M in every call. Empty: M = 1.
};

template <RealScalar Real> struct SymmetricSolverOptions {
    Real threshold = Real(0);  // on the largest element of y - A z; must be set, above zero
    Index max_iterations = 0;  // Lanczos steps over all cycles; must be set, at least one
    Real resolution = Real(0); // of the two observations only
};

enum class SolverOutcome {
    solved,             // recomputed residual at most the threshold; no error of z is stated
    not_converged,      // max_iterations steps
    no_progress,        // a cycle left more than half of the residual
    invalid_arithmetic, // a number that is not finite, M not positive, eigensolver failed
};

template <RealScalar Real> struct SymmetricSolution {
    SolverOutcome outcome = SolverOutcome::invalid_arithmetic;
    // z, the largest elements of y - A z, recomputed in the working type, and of z. Without
    // meaning after invalid_arithmetic.
    Vector<Real> solution;
    Real residual = Real(0), largest_element = Real(0);
    Index iterations = 0;      // products A q_k, that of a step which is left out included
    Index residual_checks = 0; // products A z
    Index cycles = 0;          // cycles begun
    // Observations over all cycles, no decisions: a direction of negative curvature, and an
    // eigenvalue of M^-1 A near zero, were met. A flag that is not set says nothing.
    bool negative_curvature = false, near_singular = false;
};

// Returns for every outcome. Throws an Error of kind internal_error, before any product, if
// `apply` is empty, y has another increment than 1, the threshold is not finite and positive,
// the resolution not finite and nonnegative, or max_iterations below 1; otherwise only
// std::bad_alloc and what the two functions throw.
template <RealScalar Real>
SymmetricSolution<Real> solve_symmetric(const SymmetricSystem<Real>& system,
                                        ConstVectorView<Real> y,
                                        const SymmetricSolverOptions<Real>& options);

} // namespace mahoqc::linalg

#endif
