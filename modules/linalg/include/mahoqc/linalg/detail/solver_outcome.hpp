#ifndef MAHOQC_LINALG_DETAIL_SOLVER_OUTCOME_HPP
#define MAHOQC_LINALG_DETAIL_SOLVER_OUTCOME_HPP

#include "mahoqc/linalg/symmetric_solver.hpp"

#include <optional>

namespace mahoqc::linalg::detail {

// The condition of row 3 of the table below, s > before / 2, for numbers that are not negative and
// a finite s. Half of `before` is not formed: next to zero it can be rounded up to s. 2 s is exact,
// or infinite if it is beyond the range and so larger than every finite `before`.
template <RealScalar Real> bool more_than_half(const Real& s, const Real& before) {
    return Real(Real(2) * s) > before;
}

// The table of outcomes of solve_symmetric in docs/design/linear-algebra.md: the first
// condition that holds decides. Empty: a new cycle.
constexpr std::optional<SolverOutcome> solver_outcome(bool valid, bool small, bool at_limit,
                                                      bool slow) {
    if (!valid) {
        return SolverOutcome::invalid_arithmetic;
    }
    if (small) {
        return SolverOutcome::solved;
    }
    if (at_limit) {
        return SolverOutcome::not_converged;
    }
    if (slow) {
        return SolverOutcome::no_progress;
    }
    return std::nullopt;
}

} // namespace mahoqc::linalg::detail

#endif
