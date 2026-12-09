#ifndef MAHOQC_BASIS_SOLID_HARMONICS_HPP
#define MAHOQC_BASIS_SOLID_HARMONICS_HPP

// The Cartesian-to-real-solid-harmonic matrices U^(l) of GBS-EQ-015, formed
// as described in docs/design/basis.md, "Solid-harmonic transformation": the
// sums of GBS-EQ-009 collected per monomial in exact rational arithmetic, so
// that every entry is q1 sqrt(q2) with reduced fractions q1 and q2 > 0, and
// then evaluated in Real with three roundings and one square root.

#include "mahoqc/basis/components.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace mahoqc::basis {

// One entry of U^(l): q1 = numerator1 / denominator1, the collected
// coefficient of the monomial in the sums of GBS-EQ-009, and
// q2 = numerator2 / denominator2 = (N^S_lm)^2 / C_a^2 (GBS-EQ-010,
// GBS-EQ-006). Both fractions are reduced, with positive denominators. An
// entry with q1 = 0 is exactly zero and has q2 = 0/1.
struct SolidHarmonicEntry {
    std::int64_t numerator1 = 0;
    std::int64_t denominator1 = 1;
    std::int64_t numerator2 = 0;
    std::int64_t denominator2 = 1;
};

// The exact entries of U^(l) for 0 <= l <= max_angular_momentum, column-major:
// entry pos(a) + rows * pos(m), rows = (l + 1)(l + 2)/2, columns = 2l + 1.
// Formed once per process. Throws an Error of kind unsupported for
// l > max_angular_momentum and internal_error for a negative l. Every integer
// operation is checked for overflow, which would be reported as
// internal_error (it cannot occur for l <= 6).
const std::vector<SolidHarmonicEntry>& solid_harmonic_entries(int angular_momentum);

// GBS-EQ-015 for one shell, U[pos(a) + rows * pos(m)], column-major, each
// entry evaluated as
//   (from_integer(n1) / from_integer(d1)) * sqrt(from_integer(n2) / from_integer(d2)),
// and exact zeros as Real(0). Throws as solid_harmonic_entries.
template <RealScalar Real> std::vector<Real> cartesian_to_spherical(int angular_momentum) {
    const std::vector<SolidHarmonicEntry>& entries = solid_harmonic_entries(angular_momentum);
    std::vector<Real> matrix;
    matrix.reserve(entries.size());
    for (const SolidHarmonicEntry& entry : entries) {
        if (entry.numerator1 == 0) {
            matrix.push_back(Real(0));
            continue;
        }
        const Real n1 = math::from_integer<Real>(entry.numerator1);
        const Real d1 = math::from_integer<Real>(entry.denominator1);
        const Real n2 = math::from_integer<Real>(entry.numerator2);
        const Real d2 = math::from_integer<Real>(entry.denominator2);
        const Real q1 = n1 / d1;
        const Real q2 = n2 / d2;
        const Real root = math::sqrt(q2);
        const Real value = q1 * root;
        matrix.push_back(value);
    }
    return matrix;
}

} // namespace mahoqc::basis

#endif
