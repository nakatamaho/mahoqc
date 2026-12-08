#ifndef MAHOQC_SYSTEM_SIZE_LIMIT_HPP
#define MAHOQC_SYSTEM_SIZE_LIMIT_HPP

// The number of nuclei for which binary32 is accepted for the nuclear
// repulsion energy. See docs/design/system.md, "Size limit of binary32".
//
// The limit is derived from the a priori evaluation bound of
// docs/design/system.md, "Precision", gamma_{m+6} = (m + 6) u / (1 - (m + 6) u)
// with m = n (n - 1) / 2 pair terms and u = 2^-p, and from the accuracy
// requirement of the owner's decision of 2026-12-08, gamma_{m+6} <= 1e-4. Only
// binary32 is restricted; binary64 and the wider types are not.

#include <cstdint>

namespace mahoqc::system {

// The accuracy requirement for binary32: gamma_{m+6} <= 1 / binary32_bound_denominator,
// that is, 1e-4 (owner decision of 2026-12-08).
inline constexpr std::int64_t binary32_bound_denominator = 10000;

// The largest number of nuclei n >= 1 for which gamma_{m+6} <= 1 / denominator,
// with m = n (n - 1) / 2 and u = 2^-precision. With k = m + 6 the condition
// k u / (1 - k u) <= 1 / D is equivalent to (D + 1) k <= 2^precision, which is
// evaluated in exact integer arithmetic. Throws an Error of kind
// internal_error unless 1 <= precision <= 62, denominator >= 1, and one
// nucleus (k = 6) satisfies the condition.
std::int64_t largest_atom_count_within_bound(long precision, std::int64_t denominator);

// The largest number of nuclei for which binary32 is accepted:
// largest_atom_count_within_bound with the precision of binary32 and
// binary32_bound_denominator, which is 58.
std::int64_t binary32_atom_limit();

} // namespace mahoqc::system

#endif
