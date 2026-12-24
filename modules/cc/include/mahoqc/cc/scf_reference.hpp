#ifndef MAHOQC_CC_SCF_REFERENCE_HPP
#define MAHOQC_CC_SCF_REFERENCE_HPP

// The orbital space of an RHF or UHF calculation, with the checks 1, 2 and 4 of
// docs/design/cc.md, "Reference". All electrons are correlated.

#include "mahoqc/cc/reference.hpp"
#include "mahoqc/scf/scf.hpp"

#include <array>
#include <optional>

namespace mahoqc::cc {

// Measured values and their limits, in hartree except for the metric. A pair is
// alpha, beta; they are equal for RHF.
template <RealScalar Real> struct ReferenceChecks {
    Real energy_change, energy_change_limit;       // must be below
    Real orbital_gradient, orbital_gradient_limit; // must be below
    std::array<Real, 2> metric;                    // at most
    Real metric_limit;
    std::array<Real, 2> defect;             // of the canonical form; the larger is r
    Real resolution;                        // d; the limit g is that of the space
    std::array<std::optional<Real>, 2> gap; // above g; empty without both classes
    std::array<Real, 2> stationarity;       // at most
    Real stationarity_limit;
};

template <RealScalar Real> struct ScfReference {
    ReferenceSpace<Real> space; // both spins, also for RHF
    linalg::Matrix<Real> one_body;
    ReferenceChecks<Real> checks;
};

// `result` is that of a fresh scf::solve with this problem and these options.
// AoBackend(reference.one_body, problem.eri) is the backend of the same data.
//
// Errors: ROHF, unsupported; data that do not fit together, internal_error; a
// failed check or a number that is not finite, numerical_failure with the check,
// the spin, the value and the limit. Order: energy change, orbital gradient,
// metric, gap, stationarity; within each alpha before beta.
template <RealScalar Real>
ScfReference<Real> make_reference(const scf::ScfProblem<Real>& problem,
                                  const scf::ScfOptions<Real>& options,
                                  const scf::ScfResult<Real>& result);

} // namespace mahoqc::cc

#endif
