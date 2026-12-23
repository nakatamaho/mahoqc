#ifndef MAHOQC_CI_DENSITY_HPP
#define MAHOQC_CI_DENSITY_HPP

// Reduced density matrices of CI vectors, RDM-EQ-004. See docs/design/rdm.md,
// "Construction" and "Memory".

#include "mahoqc/ci/space.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/rdm/density.hpp"

#include <vector>

namespace mahoqc::ci {

// The largest order that reduced_density accepts.
inline constexpr Index maximum_density_order = 2;

// The most rows of one chunk of annihilation vectors and the most columns of
// one tile of their products. They are constants, so that the rounding does
// not depend on a memory limit.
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

// The density matrix of order 1 or 2 of the state with these coefficients in
// the order of `space`; they need not be normalized. Elements forbidden by
// spin or label are exact zeros. Another order or a column of another length
// is an Error of kind internal_error.
template <RealScalar Scalar>
rdm::DensityMatrix<Scalar> reduced_density(const CiSpace& space,
                                           linalg::ConstVectorView<Scalar> column, Index order);

} // namespace mahoqc::ci

#endif
