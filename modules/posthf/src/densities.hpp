#pragma once
#include "mahoqc/posthf/mp2_densities.hpp"

#include <span>

namespace mahoqc::posthf::detail {
struct SpinCounts {
    Index occupied, active, virtuals;
};

// docs/design/mp2-gradients.md, "Memory plan", densities phase. One element of `spins` for a
// closed shell, two otherwise. `slot` is the size of a number.
Mp2DensityPlan plan_densities(Index functions, std::span<const SpinCounts> spins,
                              KeptAmplitudes amplitudes, Index slot);

// mp2_densities with its limit in bytes.
template <RealScalar R>
Mp2Densities<R> densities(const SpinReference<R>& reference, const scf::ScfProblem<R>& problem,
                          KeptAmplitudes amplitudes, Index limit);
} // namespace mahoqc::posthf::detail
