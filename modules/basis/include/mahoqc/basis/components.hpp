#ifndef MAHOQC_BASIS_COMPONENTS_HPP
#define MAHOQC_BASIS_COMPONENTS_HPP

// The angular components of a shell: the Cartesian power triples and their
// order (GBS-EQ-002, GBS-EQ-003), the solid-harmonic indices and their order
// (GBS-EQ-012), and the integer quantities of the normalization (GBS-EQ-004,
// GBS-EQ-006). See docs/formulation/basis/gaussian-basis.md and
// docs/design/basis.md, "Public interface" and "Limits".
//
// Nothing here depends on the scalar type: every quantity is an integer.

#include "mahoqc/core/index.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace mahoqc::basis {

// The largest angular momentum accepted (docs/design/basis.md, "Limits").
inline constexpr int max_angular_momentum = 6;

// Which functions a calculation uses; `both` requests the two sets.
enum class FunctionKind { cartesian, spherical, both };

// The number of Cartesian components of a shell, (l + 1)(l + 2)/2
// (GBS-EQ-002), and of solid-harmonic components, 2l + 1. Throw an Error of
// kind internal_error for a negative angular momentum.
Index cartesian_count(int angular_momentum);
Index spherical_count(int angular_momentum);

// GBS-EQ-002 and GBS-EQ-003: the power triples (a_x, a_y, a_z) of total degree
// l in MahoQC order, by decreasing a_x and then decreasing a_y; element
// pos(a) holds a. Throws an Error of kind internal_error for a negative
// angular momentum.
std::vector<std::array<int, 3>> cartesian_components(int angular_momentum);

// GBS-EQ-003: pos(a) = (l - a_x)(l - a_x + 1)/2 + a_z, with l the sum of the
// powers. Throws an Error of kind internal_error for a negative power.
Index cartesian_position(const std::array<int, 3>& powers);

// GBS-EQ-012: the solid-harmonic indices m = l, l - 1, ..., -l; element
// pos(m) = l - m holds m. Throws an Error of kind internal_error for a
// negative angular momentum.
std::vector<int> spherical_components(int angular_momentum);

// GBS-EQ-004: (2k - 1)!! for k >= 0, with (-1)!! = 1, in std::int64_t. Throws
// an Error of kind internal_error for k < 0 or when the value does not fit.
std::int64_t odd_double_factorial(int k);

// The reduced fraction n/d of GBS-EQ-006 squared,
// (2l - 1)!! / ((2a_x - 1)!! (2a_y - 1)!! (2a_z - 1)!!), in integers.
struct ComponentNormalizationSquare {
    std::int64_t numerator = 1;
    std::int64_t denominator = 1;
};
ComponentNormalizationSquare component_normalization_square(const std::array<int, 3>& powers);

} // namespace mahoqc::basis

#endif
