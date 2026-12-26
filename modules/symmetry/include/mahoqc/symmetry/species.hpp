#pragma once
#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/symmetry/geometry.hpp"

#include <optional>
#include <variant>

namespace mahoqc::symmetry {
template <RealScalar R> struct Entry {
    R real = 0, imag = 0;
};
template <RealScalar R> struct Member {
    std::string label;
    Index degree = 0;
    std::vector<Entry<R>> characters, matrices; // class order; row, column, operation
};
template <RealScalar R> struct Species {
    std::string label;
    Index dimension;
    std::vector<Member<R>> members;
};
template <RealScalar R> struct SpeciesSet {
    std::string rule;
    std::vector<Species<R>> species;
    R character_defect = 0, product_defect = 0, trace_defect = 0, minimum_gap = 0;
};
// Requires a certified, unmodified point group from part A.
template <RealScalar R> SpeciesSet<R> decompose(const PointGroup<R>& group);
struct FiniteSpecies {
    std::size_t catalogue_index; // Includes zero-copy species; use every member.
};
struct AxialSpecies {
    Index frequency;
    std::optional<int> inversion, mirror; // Mirror only at zero frequency.
};
struct AtomicSpecies {
    Index degree;
    int inversion;
};
struct Block {
    std::string species;
    Index dimension, copies, offset;
    bool paired;
    std::variant<FiniteSpecies, AxialSpecies, AtomicSpecies> descriptor{};
};
template <RealScalar R> struct Adaptation {
    std::vector<Indices> shell_maps;
    std::vector<Block> blocks;
    Indices class_sizes; // Final finite group, in character order.
    linalg::Matrix<R> frame;                  // Working X: coefficients = frame * retained.
    linalg::Matrix<R> retained, coefficients; // columns: species, row, copy (fastest)
    // Compressed operations (continuous: generators or Fourier units) for
    // independent projector checks in the fixed frame, with generator scales.
    std::vector<std::pair<linalg::Matrix<R>, Index>> checks;
    R leakage = 0, metric_defect = 0;
    // linalg::metric_limit for vectors and linalg::invariance_limit for actions and operators
    // in this frame, from the spectrum of the overlap. Tests take the larger of their own limit
    // and these. Zero, the value of hand-made data, leaves their own limits.
    R metric = 0, invariance = 0;
};
// SYM-EQ-006, CI-EQ-113: derivative for a unit axis in input coordinates.
// The caller guarantees that the rotation fixes every shell centre.
template <RealScalar R>
linalg::Matrix<R> rotation_derivative(const basis::BasisSet<R>& basis, const Site<R>& axis);

// Supply decompose(group) unchanged, with the same unmodified certified group.
// X is M3's, orthonormal within linalg::metric_limit, and becomes `frame` unchanged.
template <RealScalar R>
Adaptation<R> adapt(const PointGroup<R>& group, const SpeciesSet<R>& species,
                    const basis::BasisSet<R>& basis, const linalg::Matrix<R>& overlap,
                    const linalg::Matrix<R>& x);
} // namespace mahoqc::symmetry
