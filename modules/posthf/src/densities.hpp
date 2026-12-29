#pragma once
#include "mahoqc/core/math.hpp"
#include "mahoqc/posthf/mp2_densities.hpp"
#include "mahoqc/posthf/pair_density.hpp"

#include <span>
#include <vector>

namespace mahoqc::posthf::detail {
struct SpinCounts {
    Index occupied, active, virtuals;
};
// The counts of a reference whose parts fit together; one element for a closed shell.
template <RealScalar R> std::vector<SpinCounts> spin_counts(const SpinReference<R>& reference);

// Whether pairs of the two spins have a double that is not zero by its symmetry.
inline bool have_doubles(std::span<const SpinCounts> spins, std::size_t first, std::size_t second) {
    const SpinCounts &s = spins[first], &t = spins[second];
    const Index least = spins.size() == 2 && first == second ? 2 : 1;
    return s.active >= least && s.virtuals >= least && t.active >= least && t.virtuals >= least;
}

// The middle of two numbers: the same bits in either order, x if both are x, and finite if both
// are, also at the ends of the range.
template <RealScalar R> R middle(const R& x, const R& y) {
    const R sum = x + y;
    return math::is_finite(sum) ? R(sum / R(2)) : R(x / R(2) + y / R(2));
}

// T of the plans: the elements of the doubles that are kept.
Index kept_elements(std::span<const SpinCounts> spins, KeptAmplitudes amplitudes);

// docs/design/mp2-gradients.md, "Memory plan", densities phase. One element of `spins` for a
// closed shell, two otherwise. `slot` is the size of a number.
Mp2DensityPlan plan_densities(Index functions, std::span<const SpinCounts> spins,
                              KeptAmplitudes amplitudes, Index slot);

// The same, contraction phase. The sizes of the shells are positive and add up to an Index.
PairDensityPlan plan_pair_density(std::span<const ShellRange> shells,
                                  std::span<const SpinCounts> spins, KeptAmplitudes amplitudes,
                                  Index slot);

// mp2_densities with its limit in bytes.
template <RealScalar R>
Mp2Densities<R> densities(const SpinReference<R>& reference, const scf::ScfProblem<R>& problem,
                          KeptAmplitudes amplitudes, Index limit);
} // namespace mahoqc::posthf::detail
