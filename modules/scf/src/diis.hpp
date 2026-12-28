#ifndef MAHOQC_SCF_DIIS_HPP
#define MAHOQC_SCF_DIIS_HPP

#include "mahoqc/scf/scf.hpp"

#include <deque>

namespace mahoqc::scf::detail {

template <class Real> struct Pair { linalg::Matrix<Real> fock, error; };

// The most pairs that the history holds, for the residual of the current determinant and the
// convergence threshold of the run: largest_extrapolation<Real>() if both are below the gate, the
// default threshold of the orbital gradient in binary64; otherwise eight. The gate depends on
// nothing else, so that a residual that rises above it brings the limit back to eight. Reasons:
// docs/design/scf.md, "Length of the history".
template <class Real> Index history_limit(const Real& residual, const Real& threshold);

// Stores `current`, drops the oldest pairs above `most` and extrapolates.
template <class Real>
linalg::Matrix<Real> trial_fock(std::deque<Pair<Real>>& pairs, Pair<Real> current, Index most,
                               const Real& epsilon, const Real& metric_limit, Iteration<Real>& row);

template <class Real> bool affine_ok(const linalg::Vector<Real>& solution, const Real& limit);

template <class Real> bool backward_error_ok(const linalg::Matrix<Real>& bordered,
                                             const linalg::Vector<Real>& solution, const Real& limit);

} // namespace mahoqc::scf::detail

#endif
