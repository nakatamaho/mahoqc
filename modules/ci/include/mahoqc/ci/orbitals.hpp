#ifndef MAHOQC_CI_ORBITALS_HPP
#define MAHOQC_CI_ORBITALS_HPP

#include "mahoqc/ci/space.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/species.hpp"

namespace mahoqc::ci {

struct OrbitalSelection {
    Model model;
    std::optional<Index> frozen_core{}, active_orbitals{}, active_electrons{};
};

// Borrow the final (post-descent) M4 objects of the same solve.
template <RealScalar R> struct ReferenceSymmetry {
    const symmetry::PointGroup<R>& group;
    const symmetry::Adaptation<R>& adapted;
    const basis::BasisSet<R>& basis;
    const linalg::Matrix<R>& overlap;
};

struct BlockingLabel {
    std::string name;
    LabelCode code;
};

template <typename Scalar> struct OrbitalLevel {
    Index original;           // First input column; width = rotation.rows().
    scf::OrbitalLabel source; // First row in the final M4 adaptation.
    decltype(symmetry::Block::descriptor) descriptor; // Includes axial frequency or atomic degree.
    OrbitalClass occupation;
    typename scalar_traits<Scalar>::real_type energy;
    linalg::Matrix<Scalar> rotation;
    std::vector<LabelCode> labels;
    std::optional<Index> active_column; // First output column, if active.
};

template <RealScalar R> struct RotationGenerator {
    std::size_t axis; // x, y, z = 0, 1, 2 in the continuous frame.
    LabelCode code;
    linalg::Matrix<R> matrix;
};

template <RealScalar R> struct AngularRoute {
    bool atomic{}, inversion{};
    std::array<LabelCode, 3> coordinate_codes{};
    std::vector<RotationGenerator<R>> generators;
    R omega{}, tolerance{}, allowance{}, defect{};
};

template <RealScalar R> struct OrbitalPartition {
    Model model;
    Index active_electrons{}, secondary{};
    R canonical_defect{}, resolution{}, gap{}, metric{};
    symmetry::PointGroup<R> blocking; // With symmetry off only the C1 name is set.
    symmetry::Indices parent_generators;
    std::vector<BlockingLabel> catalogue; // Includes absent species in M4 order.
    std::vector<OrbitalLevel<R>> levels;
    std::vector<Index> inactive_ids;
    linalg::Matrix<R> inactive, active; // AO rows, in part B input order.

    std::optional<AngularRoute<R>> angular; // CI-EQ-008/009, continuous parent only.
    ActiveOrbitals active_orbitals() const;
};

// CI-EQ-001, CI-EQ-004, DET-EQ-005. Caller supplies the unmodified inputs
// and result of one fresh scf::solve; no restart data or guess accepted.
template <RealScalar R>
OrbitalPartition<R>
partition_orbitals(const scf::ScfProblem<R>& problem, const scf::ScfOptions<R>& options,
                   const scf::ScfResult<R>& result, const OrbitalSelection& selection,
                   const ReferenceSymmetry<R>* symmetry = nullptr);

} // namespace mahoqc::ci
#endif
