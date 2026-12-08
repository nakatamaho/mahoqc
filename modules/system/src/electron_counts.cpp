// The electron counts and the admissibility of charge and multiplicity. See
// electron_counts.hpp and docs/design/system.md, "Validation and errors".

#include "mahoqc/system/electron_counts.hpp"

#include "mahoqc/core/error.hpp"

#include <limits>
#include <string>

namespace mahoqc::system {

namespace {

const std::string charge_location = "system.charge";
const std::string multiplicity_location = "system.multiplicity";

} // namespace

ElectronCounts electron_counts(std::int64_t nuclear_charge_sum, std::int64_t charge,
                               std::int64_t multiplicity) {
    if (nuclear_charge_sum < 1 || multiplicity < 1) {
        throw Error(ErrorKind::internal_error,
                    "system: electron_counts needs a positive nuclear charge sum and a "
                    "multiplicity of at least 1, not " +
                        std::to_string(nuclear_charge_sum) + " and " +
                        std::to_string(multiplicity));
    }

    // GEO-EQ-005, N = sum Z_A - Q, formed only when it lies in the range of
    // std::int64_t. With sum >= 1, it can leave the range only above, for a
    // negative charge.
    if (charge < 0 && nuclear_charge_sum > std::numeric_limits<std::int64_t>::max() + charge) {
        throw Error(ErrorKind::invalid_input,
                    "The charge " + std::to_string(charge) +
                        " gives an electron count outside the range of a signed 64-bit integer",
                    charge_location);
    }
    const std::int64_t total = nuclear_charge_sum - charge;

    // GEO-EQ-011: N >= 0, then M - 1 <= N, then the parity of N - (M - 1).
    if (total < 0) {
        throw Error(ErrorKind::invalid_input,
                    "The charge " + std::to_string(charge) +
                        " exceeds the sum of the nuclear charges, " +
                        std::to_string(nuclear_charge_sum) + "; the electron count would be " +
                        std::to_string(total),
                    charge_location);
    }
    // M >= 1, so M - 1 does not overflow.
    const std::int64_t unpaired = multiplicity - 1;
    if (unpaired > total) {
        throw Error(ErrorKind::invalid_input,
                    "Multiplicity " + std::to_string(multiplicity) + " requires at least " +
                        std::to_string(unpaired) + " electrons; the system has " +
                        std::to_string(total),
                    multiplicity_location);
    }
    // 0 <= N - (M - 1) <= N, so the difference does not overflow.
    const std::int64_t paired = total - unpaired;
    if (paired % 2 != 0) {
        throw Error(ErrorKind::invalid_input,
                    "Multiplicity " + std::to_string(multiplicity) + " is not possible with " +
                        std::to_string(total) +
                        " electrons: the electron count and multiplicity - 1 must be both even "
                        "or both odd",
                    multiplicity_location);
    }

    // GEO-EQ-010 and GEO-EQ-009, formed as N_beta = (N - (M - 1)) / 2 and
    // N_alpha = N_beta + (M - 1); no intermediate value exceeds N.
    ElectronCounts counts;
    counts.total = total;
    counts.beta = paired / 2;
    counts.alpha = counts.beta + unpaired;
    return counts;
}

} // namespace mahoqc::system
