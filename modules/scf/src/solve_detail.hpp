#ifndef MAHOQC_SCF_SOLVE_DETAIL_HPP
#define MAHOQC_SCF_SOLVE_DETAIL_HPP

#include "mahoqc/scf/scf.hpp"

namespace mahoqc::scf::detail {

// Internal seam for prescribing trial eigenvectors at an exact tie. The
// callback replaces the trial matrix with eigenvectors in retained coordinates.
template <RealScalar Real>
using TrialEigen = void (*)(linalg::Matrix<Real>& trial, const linalg::Matrix<Real>& orthogonalizer);

template <RealScalar Real>
ScfResult<Real> solve_with_trial_eigen(const ScfProblem<Real>& problem, const ScfOptions<Real>& options,
                                      const std::function<ScfGuess<Real>()>& guess,
                                      TrialEigen<Real> trial_eigen);

} // namespace mahoqc::scf::detail

#endif
