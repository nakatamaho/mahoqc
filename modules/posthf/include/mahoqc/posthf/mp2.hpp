#ifndef MAHOQC_POSTHF_MP2_HPP
#define MAHOQC_POSTHF_MP2_HPP

#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/species.hpp"

#include <array>
#include <optional>
#include <vector>

namespace mahoqc::posthf {

// Additional rank-four storage only; both fields are zero for no work.
struct Mp2BatchPlan {
    Index batch_width{};
    Index peak_payload_bytes{};
};

// Borrow one fresh successful RHF, UHF or ROHF solve and its final (post-descent) group.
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

// For ROHF the numbers are those of the semicanonical orbitals of the spin.
template <RealScalar R> struct Mp2Selection {
    std::vector<Index> frozen;
    Index active_occupied{}, active_virtual{};
    std::optional<R> gap, freeze_gap;
};

// The singles and the measured reference of ROHF (MP2-EQ-013, CC-EQ-026, CC-EQ-027). A pair
// is alpha, beta. Hartree, except for the metric defects, which are at most Mp2Result::metric.
template <RealScalar R> struct Mp2OpenShell {
    R singles{};
    std::array<R, 2> spin_singles{};
    std::array<R, 2> metric{}, semicanonical_metric{}; // before and after the step
    std::array<R, 2> stationarity{};                   // f_ov of alpha, f_co of beta
    R stationarity_sum{};                              // of f_cv of both spins
    R stationarity_scale{}, stationarity_limit{};
    std::array<R, 2> reduction{}, reduction_limit{};
    R scale{};                                 // L; d and g are resolution and gap
    std::array<R, 2> fock_coupling{};          // norm of f_ia over all occupied orbitals
    std::array<linalg::Vector<R>, 2> energies; // semicanonical, the occupied ones first
};

// What the checks of a reference measure, and the limits that they applied.
template <RealScalar R> struct Mp2ReferenceValues {
    Mp2Selection<R> alpha, beta;
    R canonical_defect{}, energy_change{}, orbital_gradient{}, resolution{}, gap{}, metric{};
    std::optional<Mp2OpenShell<R>> open_shell; // ROHF only
};

template <RealScalar R> struct Mp2Result : Mp2ReferenceValues<R> {
    // The first four are doubles only; correlation and total contain the singles of ROHF.
    R alpha_alpha{}, beta_beta{}, same_spin{}, opposite_spin{}, correlation{}, total{};
    std::optional<R> denominator, frame, leakage, character_factor;
    Mp2BatchPlan plan;
    Index candidates{}, forbidden{}, transformed{};
};

// Order of the checks and errors: docs/design/mp2.md, "Failure order" and "ROHF branch".
template <RealScalar R>
Mp2Result<R> mp2(const Mp2Reference<R>& reference, const Mp2Options& options = {});

} // namespace mahoqc::posthf

#endif
