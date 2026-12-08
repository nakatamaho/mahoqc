#ifndef MAHOQC_SYSTEM_ELECTRON_COUNTS_HPP
#define MAHOQC_SYSTEM_ELECTRON_COUNTS_HPP

// The electron count and the numbers of alpha and beta electrons, GEO-EQ-005,
// GEO-EQ-009, and GEO-EQ-010, and the admissibility of the charge and the
// multiplicity, GEO-EQ-011. See docs/formulation/system/molecular-system.md
// and docs/design/system.md, "Validation and errors".

#include <cstdint>

namespace mahoqc::system {

// GEO-EQ-005, GEO-EQ-009, GEO-EQ-010.
struct ElectronCounts {
    std::int64_t total = 0; // N
    std::int64_t alpha = 0; // N_alpha
    std::int64_t beta = 0;  // N_beta
};

// Validates GEO-EQ-011 and returns the counts. `nuclear_charge_sum` is the sum
// of the atomic numbers. The checks are made in the order of
// docs/design/system.md, "Validation and errors": the electron count within
// the range of std::int64_t, then N >= 0 (both located at "system.charge"),
// then M - 1 <= N, then the parity (both located at "system.multiplicity").
// Each failure throws an Error of kind invalid_input with the message of that
// document. Throws internal_error if nuclear_charge_sum < 1 or
// multiplicity < 1, which io has excluded.
ElectronCounts electron_counts(std::int64_t nuclear_charge_sum, std::int64_t charge,
                               std::int64_t multiplicity);

} // namespace mahoqc::system

#endif
