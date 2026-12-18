#ifndef MAHOQC_POSTHF_MP2_HPP
#define MAHOQC_POSTHF_MP2_HPP

#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/species.hpp"

namespace mahoqc::posthf {

// Additional rank-four storage only; both fields are zero for no work.
struct Mp2BatchPlan {
    Index batch_width{};
    Index peak_payload_bytes{};
};

// Borrow one fresh successful solve and its final (post-descent) group.
// The caller keeps these objects and the underlying AO data unchanged.
template <RealScalar R> struct Mp2Reference {
    const scf::ScfProblem<R>& problem;
    const scf::ScfResult<R>& result;
    const scf::ScfOptions<R>& options;
    const symmetry::Adaptation<R>* adapted = nullptr;
    const symmetry::SpeciesSet<R>* catalogue = nullptr;
};

struct Mp2Options {
    Index frozen_core = 0, memory_mib = 512;
};

template <RealScalar R> struct Mp2Selection {
    std::vector<Index> frozen;
    Index active_occupied{}, active_virtual{};
    std::optional<R> gap, freeze_gap;
};

template <RealScalar R> struct Mp2Result {
    R alpha_alpha{}, beta_beta{}, same_spin{}, opposite_spin{}, correlation{}, total{};
    Mp2Selection<R> alpha, beta;
    R canonical_defect{}, energy_change{}, orbital_gradient{}, resolution{}, gap{}, metric{};
    std::optional<R> denominator, frame, leakage, character_factor;
    Mp2BatchPlan plan;
    Index candidates{}, forbidden{}, transformed{};
};

template <RealScalar R>
Mp2Result<R> mp2(const Mp2Reference<R>& reference, const Mp2Options& options = {});

} // namespace mahoqc::posthf

#endif
