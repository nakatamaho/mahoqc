// Tests of the electron counts and the admissibility of charge and
// multiplicity (electron_counts.hpp) against the enumeration oracle of the
// generator, which searches the pairs (N_alpha, N_beta) instead of evaluating
// GEO-EQ-009 and GEO-EQ-010. See docs/verification/system.md, "Electron
// counts".

#include "mahoqc/system/electron_counts.hpp"
#include "reference_values.hpp"
#include "test_support.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>

namespace {

using mahoqc::ErrorKind;
using mahoqc::system::ElectronCounts;
using mahoqc::system::electron_counts;
namespace reference = mahoqc::test::reference;

const std::string charge_location = "system.charge";
const std::string multiplicity_location = "system.multiplicity";

// The messages of docs/design/system.md, "Validation and errors".
std::string negative_count_message(std::int64_t sum, std::int64_t charge, std::int64_t total) {
    return "The charge " + std::to_string(charge) + " exceeds the sum of the nuclear charges, " +
           std::to_string(sum) + "; the electron count would be " + std::to_string(total);
}

std::string too_few_message(std::int64_t multiplicity, std::int64_t total) {
    return "Multiplicity " + std::to_string(multiplicity) + " requires at least " +
           std::to_string(multiplicity - 1) + " electrons; the system has " +
           std::to_string(total);
}

std::string parity_message(std::int64_t multiplicity, std::int64_t total) {
    return "Multiplicity " + std::to_string(multiplicity) + " is not possible with " +
           std::to_string(total) +
           " electrons: the electron count and multiplicity - 1 must be both even or both odd";
}

// Verifies GEO-EQ-005, GEO-EQ-009 to GEO-EQ-011 and the order of the checks,
// exhaustively over 1 <= S <= 40, -5 <= Q <= 45, 1 <= M <= 45.
void test_exhaustive() {
    std::size_t accepted = 0;
    std::size_t rejected = 0;
    for (std::int64_t s = 0; s < reference::count_sums; ++s) {
        for (std::int64_t q = 0; q < reference::count_charges; ++q) {
            const std::string_view row =
                reference::count_oracle[static_cast<std::size_t>(s * reference::count_charges + q)];
            MAHOQC_CHECK(row.size() == static_cast<std::size_t>(reference::count_multiplicities));
            const std::int64_t sum = reference::count_sum_first + s;
            const std::int64_t charge = reference::count_charge_first + q;
            // GEO-EQ-005, the definition of N.
            const std::int64_t total = sum - charge;
            for (std::int64_t k = 0; k < reference::count_multiplicities; ++k) {
                const std::int64_t multiplicity = reference::count_multiplicity_first + k;
                const char code = row[static_cast<std::size_t>(k)];
                if (code == reference::count_reject_charge) {
                    ++rejected;
                    MAHOQC_CHECK_ERROR(electron_counts(sum, charge, multiplicity),
                                       ErrorKind::invalid_input, charge_location,
                                       negative_count_message(sum, charge, total));
                } else if (code == reference::count_reject_too_few) {
                    ++rejected;
                    MAHOQC_CHECK_ERROR(electron_counts(sum, charge, multiplicity),
                                       ErrorKind::invalid_input, multiplicity_location,
                                       too_few_message(multiplicity, total));
                } else if (code == reference::count_reject_parity) {
                    ++rejected;
                    MAHOQC_CHECK_ERROR(electron_counts(sum, charge, multiplicity),
                                       ErrorKind::invalid_input, multiplicity_location,
                                       parity_message(multiplicity, total));
                } else {
                    ++accepted;
                    const std::size_t digit = reference::count_alpha_digits.find(code);
                    MAHOQC_CHECK(digit != std::string_view::npos);
                    const std::int64_t alpha = static_cast<std::int64_t>(digit);
                    const ElectronCounts counts = electron_counts(sum, charge, multiplicity);
                    MAHOQC_CHECK(counts.total == total);
                    MAHOQC_CHECK(counts.alpha == alpha);
                    MAHOQC_CHECK(counts.beta == total - alpha);
                }
            }
        }
    }
    // Both outcomes occur in the grid.
    MAHOQC_CHECK(accepted > 0 && rejected > 0);
}

void test_edge_cases() {
    constexpr std::int64_t largest = std::numeric_limits<std::int64_t>::max();
    constexpr std::int64_t smallest = std::numeric_limits<std::int64_t>::min();

    // N = 0 is admissible with M = 1 only.
    const ElectronCounts bare = electron_counts(1, 1, 1);
    MAHOQC_CHECK(bare.total == 0 && bare.alpha == 0 && bare.beta == 0);
    MAHOQC_CHECK_ERROR(electron_counts(1, 1, 2), ErrorKind::invalid_input, multiplicity_location,
                       too_few_message(2, 0));

    // M - 1 = N: N_beta = 0.
    const ElectronCounts high_spin = electron_counts(8, 0, 9);
    MAHOQC_CHECK(high_spin.total == 8 && high_spin.alpha == 8 && high_spin.beta == 0);

    // The electron count outside the range of std::int64_t.
    MAHOQC_CHECK_ERROR(electron_counts(1, smallest, 1), ErrorKind::invalid_input, charge_location,
                       "The charge " + std::to_string(smallest) +
                           " gives an electron count outside the range of a signed 64-bit "
                           "integer");
    MAHOQC_CHECK_ERROR(electron_counts(2, -largest, 1), ErrorKind::invalid_input, charge_location,
                       "The charge " + std::to_string(-largest) +
                           " gives an electron count outside the range of a signed 64-bit "
                           "integer");
    // One beyond the limit: N = 2^63 exactly, for two splits of the sum.
    MAHOQC_CHECK_ERROR(electron_counts(1, -largest, 1), ErrorKind::invalid_input, charge_location,
                       "The charge " + std::to_string(-largest) +
                           " gives an electron count outside the range of a signed 64-bit "
                           "integer");
    MAHOQC_CHECK_ERROR(electron_counts(2, 1 - largest, 1), ErrorKind::invalid_input,
                       charge_location,
                       "The charge " + std::to_string(1 - largest) +
                           " gives an electron count outside the range of a signed 64-bit "
                           "integer");
    // At the limit: N = 2^63 - 1, odd, so M = 2 is admissible.
    const ElectronCounts largest_count_two = electron_counts(2, 2 - largest, 2);
    MAHOQC_CHECK(largest_count_two.total == largest);
    const ElectronCounts largest_count = electron_counts(1, 1 - largest, 2);
    MAHOQC_CHECK(largest_count.total == largest);
    MAHOQC_CHECK(largest_count.beta == (largest - 1) / 2);
    MAHOQC_CHECK(largest_count.alpha == (largest - 1) / 2 + 1);
    // A large positive charge.
    MAHOQC_CHECK_ERROR(electron_counts(10, largest, 1), ErrorKind::invalid_input, charge_location,
                       negative_count_message(10, largest, 10 - largest));

    // The largest multiplicity is rejected without overflow.
    MAHOQC_CHECK_ERROR(electron_counts(10, 0, largest), ErrorKind::invalid_input,
                       multiplicity_location, too_few_message(largest, 10));
    MAHOQC_CHECK_ERROR(electron_counts(1, 1 - largest, largest), ErrorKind::invalid_input,
                       multiplicity_location, parity_message(largest, largest));

    // Preconditions that io guarantees.
    MAHOQC_CHECK_THROWS(electron_counts(0, 0, 1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(electron_counts(1, 0, 0), ErrorKind::internal_error);
}

} // namespace

int main(int argc, char** argv) {
    return mahoqc::test::run(argc, argv, [] {
        test_exhaustive();
        test_edge_cases();
    });
}
