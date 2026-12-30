#include "space_probe.hpp"

#include <type_traits>

// The probe of gausslet_mp2 alone, and what only the compiler can test.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet_mp2;

// No view on factors that end with the statement.
template <class Real>
concept Kept = std::is_constructible_v<Reference<Real, Real>, const ProductFactors<Real, Real>&,
                                       linalg::ConstMatrixView<Real>, Index, const Real&> &&
               !std::is_constructible_v<Reference<Real, Real>, ProductFactors<Real, Real>,
                                        linalg::ConstMatrixView<Real>, Index, const Real&>;
static_assert(Kept<Binary64>);
// The same for the step, which is a view on three objects.
template <class Reference, class Space, class Energy>
concept Steps = std::is_constructible_v<Remainder<Binary64, Binary64>, Reference, Space, Energy>;
using R = const Reference<Binary64, Binary64>;
using X = const VirtualSpace<Binary64, Binary64>;
using E = const SpaceEnergy<Binary64>;
static_assert(Steps<R&, X&, E&> && !Steps<R, X&, E&> && !Steps<R&, X, E&> && !Steps<R&, X&, E> &&
              !Steps<R, X, E>);

// Test values of the random signs, docs/design/gausslet-mp2.md#random-signs, from integers of
// Python. The first is also the first number of SplitMix64 for the seed 1234567.
static_assert(gausslet_mp2::detail::chained(0, 1234567) == 6457827717110365317U);
static_assert(gausslet_mp2::detail::chained(gausslet_mp2::detail::chained(0, 1), 0) ==
              6791897765849424158U);
} // namespace

int main(int argc, char** argv) { return testing::run_probe<testing::Probe>(argc, argv); }
