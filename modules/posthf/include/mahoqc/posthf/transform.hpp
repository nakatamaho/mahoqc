#ifndef MAHOQC_POSTHF_PUBLIC_TRANSFORM_HPP
#define MAHOQC_POSTHF_PUBLIC_TRANSFORM_HPP

#include "mahoqc/scf/scf.hpp"

namespace mahoqc::posthf {

template <RealScalar Real> struct ActiveIntegrals {
    // CI-EQ-108: increasing first compound pair, then second (zeros included).
    linalg::Vector<Real> unique;
    Index peak_bytes;
};

// Use the same orthonormal AO-by-active columns on all four slots. The
// allowance includes the result and the live M6 transformation rectangles.
template <RealScalar Real>
ActiveIntegrals<Real> transform_active(const scf::ScfProblem<Real>& problem,
                                       linalg::ConstMatrixView<Real> columns, Index memory_mib);

} // namespace mahoqc::posthf

#endif
