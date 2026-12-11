#ifndef MAHOQC_SCF_DIIS_HPP
#define MAHOQC_SCF_DIIS_HPP

#include "mahoqc/scf/scf.hpp"

#include <deque>

namespace mahoqc::scf::detail {

template <class Real> struct Pair { linalg::Matrix<Real> fock, error; };

template <class Real>
linalg::Matrix<Real> trial_fock(std::deque<Pair<Real>>& pairs, Pair<Real> current,
                               const Real& epsilon, const Real& metric_limit, Iteration<Real>& row);

template <class Real> bool affine_ok(const linalg::Vector<Real>& solution, const Real& limit);

template <class Real> bool backward_error_ok(const linalg::Matrix<Real>& bordered,
                                             const linalg::Vector<Real>& solution, const Real& limit);

} // namespace mahoqc::scf::detail

#endif
