// The size limit of binary32 for the nuclear repulsion energy. See
// size_limit.hpp and docs/design/system.md, "Size limit of binary32".

#include "mahoqc/system/size_limit.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <limits>
#include <string>

namespace mahoqc::system {

namespace {

constexpr long largest_supported_precision = 62;

// m + 6 for n nuclei, m = n (n - 1) / 2. Called only with n <= 2^31 + 1, so
// that the product n (n - 1) is at most 2^62 + 2^31 and exact.
std::int64_t terms_and_roundings(std::int64_t n) { return n * (n - 1) / 2 + 6; }

} // namespace

std::int64_t largest_atom_count_within_bound(long precision, std::int64_t denominator) {
    if (precision < 1 || precision > largest_supported_precision || denominator < 1) {
        throw Error(ErrorKind::internal_error,
                    "system: largest_atom_count_within_bound needs a precision of 1 to " +
                        std::to_string(largest_supported_precision) +
                        " bits and a positive denominator, not " + std::to_string(precision) +
                        " and " + std::to_string(denominator));
    }
    // (D + 1) k <= 2^p holds exactly when k <= floor(2^p / (D + 1)), since k
    // is an integer. D + 1 overflows only for the largest std::int64_t, whose
    // quotient is 0.
    const std::int64_t power = std::int64_t{1} << precision;
    const std::int64_t largest_k = denominator == std::numeric_limits<std::int64_t>::max()
                                       ? 0
                                       : power / (denominator + 1);
    if (largest_k < terms_and_roundings(1)) {
        throw Error(ErrorKind::internal_error,
                    "system: no number of nuclei satisfies the bound for a precision of " +
                        std::to_string(precision) + " bits and a denominator of " +
                        std::to_string(denominator));
    }
    // k grows with n. Bisection on [low, high): low satisfies the condition,
    // high does not. Since D >= 1, largest_k <= 2^61, and n = 2^31 + 2 gives
    // m = (2^31 + 2)(2^31 + 1) / 2 > 2^61, so it fails.
    std::int64_t low = 1;
    std::int64_t high = (std::int64_t{1} << 31) + 2;
    while (high - low > 1) {
        const std::int64_t middle = low + (high - low) / 2;
        if (terms_and_roundings(middle) <= largest_k) {
            low = middle;
        } else {
            high = middle;
        }
    }
    return low;
}

std::int64_t binary32_atom_limit() {
    return largest_atom_count_within_bound(scalar_traits<Binary32>::precision(),
                                           binary32_bound_denominator);
}

} // namespace mahoqc::system
