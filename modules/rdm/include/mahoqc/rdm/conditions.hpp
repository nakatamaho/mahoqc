#ifndef MAHOQC_RDM_CONDITIONS_HPP
#define MAHOQC_RDM_CONDITIONS_HPP

// The matrices of the necessary N-representability conditions, RDM-EQ-017 to
// RDM-EQ-022, one dense block at a time. See docs/design/rdm.md, "Derived
// quantities". Nothing here decides whether a condition holds.

#include "mahoqc/core/index.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/rdm/density.hpp"
#include "mahoqc/rdm/derived.hpp"
#include "mahoqc/rdm/packed.hpp"

#include <optional>
#include <span>
#include <vector>

namespace mahoqc::rdm {

enum class Condition { p, q, g, t1, t2, t2_prime };

// One diagonal block. Its rows are the row operators that remove the given net
// numbers of electrons (negative for added ones) and have the given label.
struct ConditionBlock {
    Condition condition = Condition::p;
    Index removed_alpha = 0;
    Index removed_beta = 0;
    LabelCode label = 0;
    Index dimension = 0;
    // Only for t2_prime: the number of rows a_S. They come last; the rows
    // before them are the block of t2 with the same numbers and label, so that
    // T2 is the leading part of T2'.
    Index border = 0;
};

// All nonempty blocks over orbitals with these labels, by removed_alpha,
// removed_beta and label.
std::vector<ConditionBlock> condition_blocks(Condition condition,
                                             std::span<const LabelCode> labels);

// The matrix of one block returned by condition_blocks for the labels of
// `two_particle`; both triangles are filled. The rows are ordered by their spin
// orbitals: P < Q for p and q, (P, Q) for g, P < Q < R for t1 and (P, Q, R) with
// Q < R for t2, the first index varying slowest; then S for the border.
// `squared_norm` is <Psi|Psi> and multiplies the constant terms of q and t1.
template <typename Scalar>
linalg::Matrix<Scalar>
condition_matrix(const ConditionBlock& block, const DensityMatrix<Scalar>& one_particle,
                 const DensityMatrix<Scalar>& two_particle, const RealOf<Scalar>& squared_norm);

// The lowest eigenvalue of a Hermitian matrix; no value for an empty matrix.
// The elements of `matrix` are overwritten.
template <typename Scalar>
std::optional<RealOf<Scalar>> lowest_eigenvalue(linalg::MatrixView<Scalar> matrix);

// The lowest eigenvalues of T2 and of T2' from one matrix of `block`, a block of
// t2_prime. T2 is the leading part without the border; it is copied, because the
// eigenvalues of T2' overwrite `matrix`. Without a border the two are one matrix.
template <typename Scalar> struct ThreeIndexEigenvalues {
    std::optional<RealOf<Scalar>> t2; // no value for a block with border rows only
    std::optional<RealOf<Scalar>> t2_prime;
};
template <typename Scalar>
ThreeIndexEigenvalues<Scalar> lowest_t2_eigenvalues(const ConditionBlock& block,
                                                    linalg::MatrixView<Scalar> matrix);

} // namespace mahoqc::rdm

#endif
