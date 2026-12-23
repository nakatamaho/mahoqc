#ifndef MAHOQC_CI_DENSITY_HPP
#define MAHOQC_CI_DENSITY_HPP

// Reduced density matrices of CI vectors, RDM-EQ-004, and the memory they need.
// See docs/design/rdm.md, "Construction" and "Memory".

#include "mahoqc/ci/space.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/rdm/density.hpp"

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

// The state peak of one root, in bytes: what its density matrices of the orders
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

} // namespace mahoqc::ci

#endif
