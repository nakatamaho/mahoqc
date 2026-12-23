#ifndef MAHOQC_RDM_MEMORY_HPP
#define MAHOQC_RDM_MEMORY_HPP

// Sizes of the eigenvalue step for memory plans. See docs/design/rdm.md,
// "Memory".

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/rdm/packed.hpp"

#include <span>

namespace mahoqc::rdm {

// The bytes of one stored scalar. An MPFR number includes the limbs of its
// significand and one word more, in which the library keeps their number.
template <RealScalar Scalar> Index scalar_bytes();

// The bytes of the natural orbitals and of the lowest eigenvalues of the
// condition matrices of one state. The blocks are treated one after another
// and each is released before the next. A workspace inside the LAPACK library
// is not counted.
struct EigenvalueCharge {
    Index natural_orbitals = 0; // the result of natural_orbitals, retained
    Index natural_step = 0;     // largest label block, its eigenvalues and workspace
    // The largest condition block with its row list, or with its eigenvalues,
    // the workspace and, for T2', the copy of its T2 part. Zero at max_order 1.
    Index condition_step = 0;
};

// For orbitals with these labels: 1 - gamma at every `max_order`; P, Q and G from
// 2 on; T1, T2 and T2' with `three_index`, which needs 2. A size beyond the range
// of Index is an Error of kind unsupported, an invalid argument one of kind
// internal_error. No matrix is allocated.
template <RealScalar Scalar>
EigenvalueCharge eigenvalue_charge(std::span<const LabelCode> labels, Index max_order,
                                   bool three_index);

} // namespace mahoqc::rdm

#endif
