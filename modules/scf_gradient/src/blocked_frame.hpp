#ifndef MAHOQC_SCF_GRADIENT_BLOCKED_FRAME_HPP
#define MAHOQC_SCF_GRADIENT_BLOCKED_FRAME_HPP

// The handover of an adaptation to the SCF at one geometry. `view` points into `adapted`: the
// object must not move while the SCF uses it.

#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/species.hpp"

namespace mahoqc::scf_gradient::detail {

template <RealScalar Real> struct BlockedFrame {
    symmetry::Adaptation<Real> adapted;
    scf::Blocking<Real> view;

    BlockedFrame() = default;
    BlockedFrame(const BlockedFrame&) = delete;
    BlockedFrame& operator=(const BlockedFrame&) = delete;

    void adapt(const symmetry::PointGroup<Real>& group, const symmetry::SpeciesSet<Real>& catalogue,
               const basis::BasisSet<Real>& basis, const linalg::Matrix<Real>& overlap,
               const linalg::Matrix<Real>& x) {
        adapted = symmetry::adapt(group, catalogue, basis, overlap, x);
        view.transform = &adapted.retained;
        view.invariance = adapted.invariance;
        view.blocks.clear();
        view.actions.clear();
        for (const auto& b : adapted.blocks) { view.blocks.push_back({b.dimension, b.copies, b.offset, b.paired}); }
        for (const auto& [action, scale] : adapted.checks) { view.actions.emplace_back(action.view(), scale); }
    }
};

} // namespace mahoqc::scf_gradient::detail

#endif
