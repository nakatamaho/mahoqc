#ifndef MAHOQC_RESPONSE_GRADIENT_RESPONSE_GRADIENT_HPP
#define MAHOQC_RESPONSE_GRADIENT_RESPONSE_GRADIENT_HPP

// From the density correction D(0) and the matrix Theta of a correlation method to the relaxed
// density, the energy-weighted density and the matrix of the dropped overlap modes, for RHF, UHF
// and ROHF: RSP-EQ-001 to 011 and 028 to 030 of docs/formulation/gradients/orbital-response.md and
// RSP-EQ-012 to RSP-EQ-019 of rohf-response.md beside it. Contract: docs/design/mp2-gradients.md,
// "Response" and "Response of ROHF". The module knows no correlation method.

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/species.hpp"

#include <array>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::response_gradient {

// ---- borrowed input: the owners stay alive and unchanged during the call -------------------
// Tested: shapes, column lists, labels, zeros, finite numbers, both gaps. Not tested: that the
// matrices belong to one determinant, and the symmetry of S, P, F, f and the integrals; the
// table "What a borrowed view must fulfil" of the design has the whole list.

// The orbitals of one spin, or of both for RHF. All retained orbitals, the occupied ones first,
// frozen ones included; column numbers count from zero in this set. For ROHF the semicanonical
// orbitals of the spin.
template <RealScalar R> struct ResponseSpin {
    linalg::ConstMatrixView<R> coefficients{nullptr, 0, 0, 1}; // over the functions
    linalg::ConstVectorView<R> energies{nullptr, 0, 1};
    // C^T F C, every block as computed: symmetric up to its rounding only, which is not tested.
    // Where one element of a pair is meant, it is the one with the virtual row.
    linalg::ConstMatrixView<R> fock{nullptr, 0, 0, 1};
    // Over the functions, of ONE spin also for RHF: the density that the SCF saved and the
    // physical Fock matrix, with its part outside the retained space.
    linalg::ConstMatrixView<R> density{nullptr, 0, 0, 1}, fock_ao{nullptr, 0, 0, 1};
    Index occupied = 0;
    std::span<const Index> frozen, active;     // of the occupied columns, each ascending
    std::span<const scf::OrbitalLabel> labels; // empty without symmetry
    // ROHF: U with coefficients = common orbitals * U, exact zeros between the occupied and the
    // virtual space; that it is orthogonal and fits is not tested. Empty for RHF and UHF.
    linalg::ConstMatrixView<R> rotation{nullptr, 0, 0, 1};
};

// The common orbitals of ROHF, those of the SCF, in the order of the classes. Empty otherwise.
template <RealScalar R> struct ResponseCommon {
    linalg::ConstMatrixView<R> coefficients{nullptr, 0, 0, 1};
    std::span<const scf::OrbitalLabel> labels;
    Index closed = 0, open = 0, virtuals = 0;
};

template <RealScalar R> struct ResponseOrbitals {
    scf::Method method = scf::Method::rhf;
    std::vector<ResponseSpin<R>> spins; // one set for rhf, alpha and beta otherwise
    ResponseCommon<R> common;
    R gap{};              // gate of the gaps that the reference applied
    R orbital_gradient{}; // tau_S, limit of the orbital gradient that it applied
};

// D(0) over the orbitals, exactly symmetric, and Theta with a row for each function. Summed over
// the spins with one set (RHF), or one set for each spin (UHF, ROHF). The block of D(0) between
// occupied and virtual orbitals is that of the singles, or of a coupled-cluster model. If all of
// it is exactly zero, RHF and UHF take RSP-EQ-003 to RSP-EQ-006, otherwise RSP-EQ-028 to 030.
template <RealScalar R> struct CorrelationSet {
    linalg::ConstMatrixView<R> correction{nullptr, 0, 0, 1}, theta{nullptr, 0, 0, 1};
};
template <RealScalar R> struct CorrelationDensities {
    bool spin_summed = false;
    std::vector<CorrelationSet<R>> sets;
};

template <RealScalar R> struct ResponseOptions {
    // On the largest element of y - A z, hartree. The smaller one of this and the default holds,
    // unless `as_given` is true.
    R threshold;
    Index max_iterations;
    bool compensated; // sums of the Fock builds, as in the SCF of the run: true with symmetry
    // The threshold is used also above the default: for a caller that has formed the one in effect,
    // and for measurements.
    bool as_given = false;
};
// 8 e^(3/4), 200 steps, plain sums. Threshold and limit are owner decisions of 2026-12-27.
template <RealScalar R> ResponseOptions<R> default_response_options();

// ---- result --------------------------------------------------------------------------------

inline constexpr std::string_view negative_curvature_warning =
    "Negative curvature was observed in the response equation: the Hartree-Fock solution appears "
    "not to be a minimum.";
inline constexpr std::string_view near_singular_warning =
    "The response appears nearly singular. Relaxed density matrices and natural occupations may be "
    "nonunique or inaccurate. A small residual does not establish the accuracy of the forces.";

template <RealScalar R> struct ResponseSolution {
    Index iterations = 0, residual_checks = 0; // steps; products for a recomputed residual
    R residual{}, threshold{};                 // s_z, recomputed, and tau_R that was applied
    R largest_multiplier{};                    // max |z|
    R resolution{};                            // tau_S / m_0, of the two observations only
    bool negative_curvature = false, near_singular = false;
};

// Values without a limit of their own.
template <RealScalar R> struct ResponseValues {
    R coupling{};     // r_F, largest |f_ai|; for ROHF largest condition |g_rp|, RSP-EQ-012
    R level_defect{}; // largest element of f - epsilon inside the spaces
    // Largest element of X - X^T over the orbitals, and of its difference from RSP-EQ-111, or
    // RSP-EQ-129 for a D(0) with elements between the spaces. For
    // ROHF of the sum over the spins in the common orbitals, and from RSP-EQ-118.
    R asymmetry{};
    R asymmetry_defect{};
    // ROHF: for each spin the largest antisymmetric element of Theta + 2 f D' inside the occupied
    // and inside the virtual space, frozen-active pairs included.
    std::optional<std::array<R, 2>> spin_asymmetry;
    // Largest elements between inequivalent species over the orbitals; empty without symmetry.
    std::optional<R> species_relaxed, species_energy_weighted;
};

template <RealScalar R> struct RelaxedDensities {
    bool spin_summed = false;                      // the form of the two lists
    std::vector<linalg::Matrix<R>> relaxed;        // D over the orbitals of each set
    std::vector<linalg::Matrix<R>> relaxed_ao;     // C D C^T
    linalg::Matrix<R> energy_weighted;             // Omega, summed over the spins
    linalg::Matrix<R> energy_weighted_correlation; // its correlation part, formed directly
    std::optional<linalg::Matrix<R>> truncation;   // M, only if a mode was dropped
    std::optional<linalg::Matrix<R>> truncation_correlation;
    R energy_correction{}; // E_rc - E_raw, RSP-EQ-011 or RSP-EQ-019
    // The sum of the magnitudes of the products of which it is the sum, for the energy scale of a
    // path. The one number here that is not refused if it is not finite.
    R correction_magnitude{};
    ResponseSolution<R> response;
    ResponseValues<R> measured;
    std::vector<std::string> warnings; // the texts above, each at most once
};

// `problem`: overlap and repulsion integrals of the SCF are used. `reduction`: the overlap
// reduction of this point, `adaptation` its symmetry data or null; made once by the caller.
//
// Errors, in this order, all without a location:
//   shapes that do not fit, a wrong form, finite options or limits
//   out of range                                                      internal_error
//   input that is not finite                                          numerical_failure
//   the gap between retained and dropped overlap modes below its gate  numerical_failure
//   a gap between frozen and active levels not above the gate          internal_error
//   a difference of levels to divide by, or twice that of a frozen
//   and an active one, that leaves the range; for ROHF also an
//   element of the Fock matrices over the common orbitals             numerical_failure
//   a frozen-active multiplier below the smallest positive number, in
//   a type without subnormal numbers (mpfr)                           numerical_failure
//   the solver: too many steps not_converged; otherwise               numerical_failure
//   a result that is not finite                                       numerical_failure
template <RealScalar R>
RelaxedDensities<R>
relaxed_densities(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& densities,
                  const scf::ScfProblem<R>& problem, const scf::Orthogonalization<R>& reduction,
                  const symmetry::Adaptation<R>* adaptation, const ResponseOptions<R>& options);

} // namespace mahoqc::response_gradient

#endif
