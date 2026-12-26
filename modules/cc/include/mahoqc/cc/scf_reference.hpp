#ifndef MAHOQC_CC_SCF_REFERENCE_HPP
#define MAHOQC_CC_SCF_REFERENCE_HPP

// The orbital space of an SCF calculation with the checks of docs/design/cc.md,
// "Reference": for ROHF in semicanonical orbitals (CC-EQ-027), with frozen core.

#include "mahoqc/cc/reference.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/species.hpp"

#include <array>
#include <optional>
#include <vector>

namespace mahoqc::cc {

// The equations to solve, `cc.formulation` of the input.
enum class Formulation { automatic, closed_shell, spin_orbital };

// `automatic` becomes closed_shell for RHF and spin_orbital for UHF and ROHF.
// closed_shell for UHF or ROHF is an Error of kind invalid_input at
// cc.formulation.
Formulation resolve(Formulation requested, scf::Method method);

// `cc.frozen_core` lies between zero and the smaller spin population; otherwise
// invalid_input at cc.frozen_core. No orbitals are needed, so that a program can
// call it before the SCF. make_reference() calls it too.
void check_frozen_core(Index count, Index n_alpha, Index n_beta);

// The final working group of the SCF run, borrowed; both null without symmetry.
template <RealScalar Real> struct WorkingGroup {
    const symmetry::Adaptation<Real>* adapted = nullptr;
    const symmetry::SpeciesSet<Real>* catalogue = nullptr;
};

// Measured values and their limits, in hartree except for the metric. A pair is
// alpha, beta; they are equal for RHF.
template <RealScalar Real> struct ReferenceChecks {
    Real energy_change, energy_change_limit;       // must be below
    Real orbital_gradient, orbital_gradient_limit; // must be below
    std::array<Real, 2> metric;                    // of the SCF orbitals; at most
    Real metric_limit;                             // scf::metric_limit
    // Norms of the blocks that vanish at an SCF solution, in the SCF orbitals; at
    // most the limit. RHF and UHF: f_ia of each spin. ROHF, CC-EQ-026: f_ov of
    // alpha, f_co of beta, and the sum of both f_cv.
    std::array<Real, 2> stationarity;
    std::optional<Real> stationarity_sum;          // ROHF only
    Real stationarity_scale;                       // L_s
    Real stationarity_limit;                       // d_s
    std::array<Real, 2> defect;                    // of the canonical form; the larger is r
    Real scale;                                    // L
    Real resolution;                               // d; the limit g is that of the space
    std::array<std::optional<Real>, 2> gap;        // above g; empty without both classes
    std::array<std::optional<Real>, 2> freeze_gap; // above g; empty without a cut
    // The norm of f_ia over all occupied orbitals; not limited, large for ROHF.
    std::array<Real, 2> fock_coupling;
    // After the semicanonical step; ROHF only. The reduction defect is `defect`.
    struct Semicanonical {
        std::array<Real, 2> metric;          // at most metric_limit
        std::array<Real, 2> reduction_limit; // of `defect`, for each spin
    };
    std::optional<Semicanonical> semicanonical;
};

// All orbitals of one spin, the occupied ones first: those of the SCF, for ROHF the
// semicanonical ones. Their numbers count from zero.
template <RealScalar Real> struct SpinOrbitals {
    linalg::Vector<Real> energies;
    std::vector<scf::OrbitalLabel> labels; // empty without symmetry
    std::vector<Index> frozen, active;     // ascending; `active` in the order of the space
};

template <RealScalar Real> struct ScfReference {
    ReferenceSpace<Real> space; // one set of orbitals if resolved to closed_shell, else both spins
    linalg::Matrix<Real> one_body;
    ReferenceChecks<Real> checks;
    std::array<SpinOrbitals<Real>, 2> orbitals; // of both spins in every formulation
};

// The formulation is resolved first; the space has its form.
//
// `result` is that of a fresh scf::solve with this problem and these options.
// `frozen_core` is the requested number and `group` the final working group of that
// run, after any descent. Both are always stated: zero for all electrons, an empty
// group without symmetry. After convergence and before the triples the same group is
// given to check_forbidden(). That the labels belong to these orbitals is a
// precondition; tested is that they are whole copies of the species of the group
// inside the classes of the SCF, for every method.
//
// AoBackend(reference.one_body, problem.eri) is the backend of the same data. The core
// of `frozen_core` orbitals is chosen for each spin among all its occupied orbitals.
//
// Errors: a wrong frozen_core, or a cut that splits a symmetry copy or whose levels
// are not separated, invalid_input at cc.frozen_core; data that do not fit
// together, internal_error; any other failed check or a number that is not finite,
// numerical_failure with the check, the spin, the value and the limit. Order: range
// of frozen_core, energy change, orbital gradient, metric; for RHF and UHF gap and
// stationarity; for ROHF stationarity, metric and reduction after the step, gap;
// then the cut. Within each alpha before beta, the ROHF condition on both last.
template <RealScalar Real>
ScfReference<Real> make_reference(const scf::ScfProblem<Real>& problem,
                                  const scf::ScfOptions<Real>& options,
                                  const scf::ScfResult<Real>& result, Formulation formulation,
                                  Index frozen_core, const WorkingGroup<Real>& group);

} // namespace mahoqc::cc

#endif
