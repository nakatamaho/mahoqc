#ifndef MAHOQC_POSTHF_OPEN_SHELL_HPP
#define MAHOQC_POSTHF_OPEN_SHELL_HPP

#include "mahoqc/posthf/reference.hpp"

#include <array>
#include <string>

// The open-shell part of a reference: spin Fock matrices over orbitals, the conditions of
// an ROHF determinant (CC-EQ-026) and the semicanonical orbitals of one spin (CC-EQ-027).
// As in reference.hpp the caller owns every limit, the order of its checks and its
// messages. Contract: docs/design/mp2.md, "Step 1: open-shell reference in posthf".
//
// For a block of f that is `nonfinite_result`, `value` is the norm that is not finite.
namespace mahoqc::posthf {

// C^T F C. Shapes that do not fit together are an Error of kind internal_error.
template <RealScalar R>
linalg::Matrix<R> over_orbitals(linalg::ConstMatrixView<R> fock,
                                linalg::ConstMatrixView<R> coefficients);

// Closed, open and virtual are the classes of the SCF orbitals. Only the elements named
// here are read.
template <RealScalar R> struct OpenShellBlocks {
    // The largest magnitude of a diagonal element, alpha and beta; zero without orbitals.
    std::array<ReferenceDefect<R>, 2> diagonal;
    // Frobenius norms of f_ov of alpha, of f_co of beta and of the sum of both f_cv.
    ReferenceDefect<R> alpha_open_virtual, beta_closed_open, closed_virtual_sum;
};

// CC-EQ-026 from both spin Fock matrices over the SCF orbitals. `inconsistent` in every
// member unless both have one square shape and 0 <= n_beta <= n_alpha <= orbitals.
template <RealScalar R>
OpenShellBlocks<R> open_shell_blocks(linalg::ConstMatrixView<R> fock_alpha,
                                     linalg::ConstMatrixView<R> fock_beta, Index n_alpha,
                                     Index n_beta);

// The semicanonical orbitals of one spin with their measurements. It owns its matrices.
// All retained orbitals are in it, the occupied ones first, numbered from zero.
template <RealScalar R> struct SemicanonicalSpin {
    linalg::Matrix<R> rotation;     // U; coefficients = SCF coefficients * U
    linalg::Matrix<R> coefficients; // over the AO functions
    linalg::Vector<R> energies;
    std::vector<scf::OrbitalLabel> labels; // empty without symmetry
    linalg::Matrix<R> fock;                // over `coefficients`, every block as computed
    Index occupied = 0;
    ReferenceDefect<R> metric; // norm of C^T S C - 1 with the accurate product
    // The larger norm of the occupied and the virtual block of `fock` minus the energies.
    // It has its own status, so that a caller can judge the metric first.
    ReferenceDefect<R> reduction;
    // The scale of the reduction limit: the norm of both blocks of `fock` together. It is a
    // plain number without a status, set only if `reduction` is `measured` or
    // `nonfinite_result`. It can be infinite or NaN although `reduction` is measured, and the
    // reverse. The caller tests it before it forms a limit: math::max(R(1), NaN) is 1.
    R block_norm{};
};

// CC-EQ-027 over the full occupied and the full virtual space, by scf::canonicalize, whose
// contract holds for `blocks`, `labels`, `occupied` and `stage` and whose errors pass
// through. `fock` is over the AO functions, `mo_fock` the same operator over
// `coefficients`. Matrices that do not fit together: both defects are `inconsistent` and
// nothing else is set.
template <RealScalar R>
SemicanonicalSpin<R>
semicanonical_spin(linalg::ConstMatrixView<R> coefficients, linalg::ConstMatrixView<R> fock,
                   const linalg::Matrix<R>& mo_fock, linalg::ConstMatrixView<R> overlap,
                   std::span<const scf::SpeciesBlock> blocks,
                   const std::vector<scf::OrbitalLabel>& labels, Index occupied,
                   const std::string& stage);

// The Frobenius norm of f_ia over all occupied i and all virtual a.
template <RealScalar R>
ReferenceDefect<R> occupied_virtual_norm(linalg::ConstMatrixView<R> mo_fock, Index occupied);

} // namespace mahoqc::posthf

#endif
