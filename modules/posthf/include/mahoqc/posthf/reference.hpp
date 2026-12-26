#ifndef MAHOQC_POSTHF_REFERENCE_HPP
#define MAHOQC_POSTHF_REFERENCE_HPP

#include "mahoqc/scf/scf.hpp"

#include <optional>
#include <span>
#include <vector>

// Measurements of a reference, one spin at a time, as values. The caller owns
// every limit, the order of its checks and its messages. Contract:
// docs/design/cc.md, "Neutral interfaces".
namespace mahoqc::posthf {

// Fields beside the status have a meaning only for `measured`; open_shell.hpp names its
// exceptions.
enum class ReferenceStatus {
    measured,
    inconsistent,     // shapes or counts
    nonfinite_entry,  // an energy or an element of the MO matrix
    nonfinite_result, // a norm or a gap of finite entries
};

template <RealScalar R> struct AchievedConvergence {
    R energy_change, residual; // magnitude of the change; residual as recorded
};

// Last row of the history; empty if that row has no energy change.
template <RealScalar R>
std::optional<AchievedConvergence<R>>
achieved_convergence(std::span<const scf::Iteration<R>> history);

template <RealScalar R> struct ReferenceDefect {
    ReferenceStatus status = ReferenceStatus::measured;
    R value{};
};

// Frobenius norms of C^T S C - 1 and of C^T F C - diag(energies).
template <RealScalar R>
ReferenceDefect<R> metric_defect(linalg::ConstMatrixView<R> coefficients,
                                 linalg::ConstMatrixView<R> overlap);
template <RealScalar R>
ReferenceDefect<R> energy_defect(linalg::ConstMatrixView<R> coefficients,
                                 linalg::ConstMatrixView<R> fock,
                                 linalg::ConstVectorView<R> energies);

template <RealScalar R> struct ReferenceGap {
    ReferenceStatus status = ReferenceStatus::measured;
    std::optional<R> value; // empty if either class is empty
};

// Lowest virtual minus highest occupied energy. The first `occupied` orbitals
// are the occupied ones; the energies need not be sorted within a class.
template <RealScalar R>
ReferenceGap<R> reference_gap(linalg::ConstVectorView<R> energies, Index occupied);

template <RealScalar R> struct CoreSelection {
    ReferenceStatus status = ReferenceStatus::measured;
    std::vector<Index> frozen; // ascending orbital indices
    std::optional<R> gap;      // first active minus last frozen; empty without a cut
    bool splits_copy = false;  // the cut separates the rows of one symmetry copy
};

// The `count` occupied orbitals of lowest energy, the lower index first among
// equal energies. Labels are empty or one per orbital, read only at a cut.
template <RealScalar R>
CoreSelection<R> select_core(linalg::ConstVectorView<R> energies, Index occupied, Index count,
                             std::span<const scf::OrbitalLabel> labels = {});

} // namespace mahoqc::posthf

#endif
