#ifndef MAHOQC_RDM_PACKED_HPP
#define MAHOQC_RDM_PACKED_HPP

// Sizes and positions of the packed spin blocks, RDM-EQ-024. See
// docs/design/rdm.md, "Data types and API".
//
// Orbitals are numbered from zero. A spin orbital is one Index in the global
// order of DET-EQ-001: orbital p with alpha spin is p, with beta spin n + p,
// where n is the number of orbitals.
//
// Every size is checked against the range of Index before it is used; a size
// beyond it throws an Error of kind unsupported. A negative count, an order
// outside 1 to 4 or an alpha count outside 0 to the order throws an Error of
// kind internal_error.

#include "mahoqc/core/index.hpp"

#include <cstdint>
#include <span>

namespace mahoqc::rdm {

// The largest order of a density matrix.
inline constexpr Index maximum_order = 4;

// An orbital label. Labels are combined by exclusive or; zero is the totally
// symmetric one.
using LabelCode = std::uint32_t;

enum class Spin { alpha, beta };

// Active electrons of each spin.
struct Electrons {
    Index alpha = 0;
    Index beta = 0;
    friend bool operator==(const Electrons&, const Electrons&) = default;
};

// binomial(n, k), zero for k > n.
Index binomial(Index n, Index k);

// d (d + 1) / 2. The even factor is divided before the product is formed.
Index triangle_length(Index dimension);

// The next two and packed_position are for producers of a density matrix, which
// find the elements of a spin block from the orbitals of each spin.

// pos(t) of an increasing tuple of orbitals; zero for the empty tuple.
Index tuple_position(std::span<const Index> increasing);

// i(A, B) of a canonical tuple.
Index canonical_position(Index orbitals, std::span<const Index> alpha, std::span<const Index> beta);

// T_m: the number of canonical tuples with k_alpha alpha orbitals. It can be
// zero.
Index block_dimension(Index orbitals, Index order, Index k_alpha);

// The number of elements stored before block k_alpha. With
// k_alpha = order + 1 it is the length of the whole matrix.
Index block_offset(Index orbitals, Index order, Index k_alpha);

// The number of stored elements of a density matrix; zero without any tuple.
Index density_length(Index orbitals, Index order);

// l(k_alpha, i, j) for i <= j < T.
Index packed_position(Index orbitals, Index order, Index k_alpha, Index row, Index column);

// The number of elements of a one-particle transition matrix, 2 n^2.
Index transition_length(Index orbitals);

// The number of elements of a spin-summed matrix of order 1 or 2, n^(2k).
Index spin_sum_length(Index orbitals, Index order);

} // namespace mahoqc::rdm

#endif
