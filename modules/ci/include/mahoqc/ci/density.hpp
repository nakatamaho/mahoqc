#ifndef MAHOQC_CI_DENSITY_HPP
#define MAHOQC_CI_DENSITY_HPP

// Reduced density matrices of CI vectors and transition matrices between them,
// RDM-EQ-004, and the memory they need.
// See docs/design/rdm.md, "Construction" and "Memory".

#include "mahoqc/ci/space.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/rdm/density.hpp"
#include "mahoqc/rdm/memory.hpp"

#include <optional>
#include <span>
#include <vector>

namespace mahoqc::ci {

// The most rows of one chunk of annihilation vectors and the most columns of
// one tile of their products. They are constants, so that the rounding does
// not depend on a memory limit. Another value invalidates the calibration of
// the rounding checks.
inline constexpr Index density_chunk_rows = 1024;
inline constexpr Index density_tile_columns = 256;

// The buffers of one spin block of the construction, for the memory plan.
// Blocks are built one after another and share no buffer. Counts are upper
// bounds that use neither labels nor the CI model.
struct DensityStep {
    Index k_alpha = 0;
    // The step also holds four StringSpace objects over the active orbitals:
    // of k_alpha and order - k_alpha electrons, and of `remaining` electrons.
    rdm::Electrons remaining;
    Index chunk = 0;   // scalars of one chunk of X
    Index tile = 0;    // scalars of one product tile
    Index indices = 0; // values of type Index in the maps outside the StringSpace objects
};

// One entry for each spin block that is not zero by RDM-EQ-002, in the order of
// construction. The order may be 1 to 4. A count beyond the range of Index is
// an Error of kind unsupported, an invalid argument one of kind internal_error.
std::vector<DensityStep> density_steps(Index orbitals, rdm::Electrons electrons, Index order);

// The density matrix of order 1 to 4 of the state with these coefficients in
// the order of `space`; they need not be normalized. Elements forbidden by
// spin or label are exact zeros. Another order or a column of another length
// is an Error of kind internal_error.
template <RealScalar Scalar>
rdm::DensityMatrix<Scalar> reduced_density(const CiSpace& space,
                                           linalg::ConstVectorView<Scalar> column, Index order);

// The one-particle transition matrix <Psi| ... |Phi> of the state `bra` of
// `bra_space` and the state `ket` of `ket_space`: row P and column Q of a spin
// block are <a_P Psi | a_Q Phi>, so the elements are conjugate linear in the bra.
// The spaces may differ in label, model, spin and dimension. Their orbitals
// (classes, labels and catalogue) and their electrons of each spin must be
// equal, and the columns must fit; otherwise an Error of kind internal_error.
// The states need not be normalized. Elements forbidden by label are exact zeros.
template <RealScalar Scalar>
rdm::TransitionMatrix<Scalar>
transition_density(const CiSpace& bra_space, linalg::ConstVectorView<Scalar> bra,
                   const CiSpace& ket_space, linalg::ConstVectorView<Scalar> ket);

// The limit of the rounding check of a transition trace: each spin trace of two
// normalized states against its electrons times their overlap, absolute. Its
// scale uses the larger of the two numbers of determinants. No value where the
// check is not decisive (rdm/limits.hpp). Spaces that transition_density refuses
// are refused in the same way.
template <RealScalar Scalar>
std::optional<Scalar> transition_trace_limit(const CiSpace& bra_space, const CiSpace& ket_space);

// The density matrices of one root, in bytes: what its density matrices of the orders
// 1 to `max_order` need at most at one time, together with their spin sums and
// partial traces. The strings, tables and coefficients of the state are not
// part of it. Counts are elements with their type, an MPFR number with its
// significand; objects of fixed size inside the functions are left out.
struct DensityCharge {
    Index matrices = 0;     // of all orders, with labels and position tables
    Index spin_sums = 0;    // of orders 1 and 2, retained
    Index construction = 0; // the largest step: string tables, maps, chunk, tile
    Index derived = 0;      // the largest partial trace with its tuple lists
    // The construction and the partial traces are not live together.
    Index peak = 0;
};

// `labels` is the number of labels of the catalogue. A size beyond the range of
// Index is an Error of kind unsupported, an invalid argument one of kind
// internal_error.
template <RealScalar Scalar>
DensityCharge density_charge(Index orbitals, rdm::Electrons electrons, Index labels,
                             Index max_order);

// The density matrices of the orders 1 to `max_order`, if their charge is at
// most `available` bytes; otherwise an Error of kind invalid_input at
// ci.memory_mib before any of them is allocated. The arguments and every size
// are checked before that comparison. The elements do not depend on `available`.
template <RealScalar Scalar>
std::vector<rdm::DensityMatrix<Scalar>> reduced_densities(const CiSpace& space,
                                                          linalg::ConstVectorView<Scalar> column,
                                                          Index max_order, Index available);

// The state peak of one root with its eigenvalues: the matrices of density_charge,
// the natural orbitals and the largest step of the construction, the partial traces
// or the eigenvalues, which are not live together. The buffers of a file writer
// are not part of it.
struct StateCharge {
    DensityCharge density;
    rdm::EigenvalueCharge eigenvalues;
    Index peak = 0;
};

// `orbitals` has the labels and the catalogue. Errors as for density_charge;
// `three_index` needs `max_order` 2 or more.
template <RealScalar Scalar>
StateCharge state_charge(const ActiveOrbitals& orbitals, rdm::Electrons electrons, Index max_order,
                         bool three_index);

// The pair peak of a transition matrix, in bytes: the two full blocks and the
// largest construction step, which holds a chunk for each state and one tile. The
// strings, tables and coefficients of the two states are not part of it.
struct TransitionCharge {
    Index matrices = 0;
    Index construction = 0;
    Index peak = 0;
};

// Errors as for density_charge.
template <RealScalar Scalar>
TransitionCharge transition_charge(Index orbitals, rdm::Electrons electrons, Index labels);

// The returned columns of one label.
struct LabelColumns {
    Index determinants = 0;
    Index roots = 0;
};

// The bytes of the columns kept for transition matrices: element l is H_l, the
// columns of all labels before l, and the last element, one more than there are
// labels, is that of all labels. The columns are moved, not copied. Errors as for
// density_charge.
template <RealScalar Scalar>
std::vector<Index> retained_columns(std::span<const LabelColumns> labels);

// Refuses a charge above `available` bytes with an Error of kind invalid_input
// at ci.memory_mib; a charge equal to it is accepted. The charge has been
// computed, so its range has been checked before.
void require_density_memory(Index charge, Index available);

} // namespace mahoqc::ci

#endif
