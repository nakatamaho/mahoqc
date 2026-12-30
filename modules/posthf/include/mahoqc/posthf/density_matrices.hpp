#ifndef MAHOQC_POSTHF_DENSITY_MATRICES_HPP
#define MAHOQC_POSTHF_DENSITY_MATRICES_HPP

#include "mahoqc/posthf/mp2_densities.hpp"
#include "mahoqc/rdm/density.hpp"

#include <array>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

// The density matrices of orders one and two of the second-order energy, defined as its
// derivatives: MPG-EQ-011 to MPG-EQ-019 of docs/formulation/mp2/mp2-density-matrices.md. They
// are not the matrices of a state. Contract: docs/design/mp2-gradients.md, "Density matrices".
//
// Two frames occur, and the types keep them apart. D(0) and D come from the parts before as
// matrices over the orbitals C^sigma of SpinReference::spins, one for each set, for RHF summed
// over the spins. The matrices of this header refer to the orbitals of the output: the common
// ones of ROHF, C^sigma otherwise.
namespace mahoqc::posthf {

// D over the orbitals of the output, each matrix that of ONE spin: alpha, beta; for RHF one, half
// of the sum over the spins. Exactly symmetric. This type and the next are normally made by the
// `rotate` functions; whoever fills one answers for its orbitals.
template <RealScalar R> struct Mp2FrameDensities {
    std::vector<linalg::Matrix<R>> spins;
};
// The doubles over the orbitals of the output, blocks and extents as in Mp2Densities: for ROHF
// over all occupied orbitals, for RHF and UHF over those that were kept.
template <RealScalar R> struct Mp2FrameAmplitudes {
    KeptAmplitudes kept = KeptAmplitudes::none;
    std::vector<AmplitudeBlock<R>> blocks;
};

// Eigenvalues of gamma in decreasing order, as many as there are retained orbitals, MPG-EQ-019.
// A list is empty if its eigensolver failed; check_occupations then gives a record that fails.
template <RealScalar R> struct Mp2Occupations {
    linalg::Vector<R> spin_summed;
    std::vector<linalg::Vector<R>> spins; // alpha, beta; empty for RHF
};

enum class Mp2Matrices { unrelaxed, relaxed };

// The energies of the run that the matrices have to reproduce, hartree.
template <RealScalar R> struct Mp2CheckEnergies {
    R singles{}, doubles{}; // parts of the second-order energy
    R total{};              // E_raw
    R correction{};         // E_rc - E_raw as the response forms it; read for relaxed matrices
};

// One comparison. A name that does not apply is empty.
template <RealScalar R> struct Mp2DensityCheck {
    std::string_view check;        // species, trace, theta_trace, energy_one, occupations,
                                   // partial_trace, energy_two
    std::string_view matrix;       // unrelaxed, relaxed, theta
    std::string_view spin;         // summed, alpha, beta
    std::string_view removed_spin; // alpha, beta
    std::string_view part;         // within, between; occupied, virtual
    R value{}, limit{};            // `value` is a magnitude
    bool usable = true;            // every operand was finite, and no eigensolver failed

    // The one rule of comparison: all numbers finite, the limit not negative, and the value not
    // greater than the limit.
    bool passed() const;
};
// Throws numerical_failure for the first record that has not passed, with its names, value and
// limit.
template <RealScalar R> void require_checks(std::span<const Mp2DensityCheck<R>> checks);

// The limits of `trace` for one spin and of `energy_one`, which the checks of order two contain.
template <RealScalar R> struct Mp2CheckLimits {
    std::array<R, 2> trace{};
    R energy{};
};

// The same limits from the records of order one of this matrix, so that its traces and Fock sums
// are not formed a second time: `limits` of the class below gives the same bits. Records without
// one of them, or with one twice, are an internal_error.
template <RealScalar R>
Mp2CheckLimits<R> limits_of_order_one(std::span<const Mp2DensityCheck<R>> checks, Mp2Matrices kind);

template <RealScalar R> struct Mp2OrderTwoValues {
    R energy{}, target{}; // MPG-EQ-014, and E_raw or E_rc
    R whole_trace{};      // over all P, R: N (N - 1) + 2 sum of D_aa, MPG-EQ-015
    std::vector<Mp2DensityCheck<R>> checks;
};

// The doubles that a run with matrices of order two keeps: all occupied orbitals for ROHF, whose
// turn to the common orbitals mixes frozen and active ones, the active ones otherwise.
KeptAmplitudes order_two_amplitudes(scf::Method method);

// Bytes of the arrays of rank three and four of the phase "order two", reserved sizes.
struct Mp2OrderTwoPlan {
    Index amplitude_bytes{}; // of plan_mp2_densities with order_two_amplitudes
    Index density_bytes{};   // of the packed matrix
    Index peak_bytes{};      // the least sufficient limit
};
// Sizes that are not representable: unsupported.
template <RealScalar R> Mp2OrderTwoPlan plan_mp2_order_two(const SpinReference<R>& reference);

// Borrows its three arguments, which stay unchanged during its life: the reference with at least
// one orbital, the integrals of its determinant and the overlap reduction with all eigenvalues and
// an orthonormal frame X of the retained space. A list `d` of matrices is D(0) or D as
// Mp2Densities::correction and RelaxedDensities::relaxed hold it. Errors: arguments that do not fit
// together in number, extents or stored values, or have another spin form, internal_error, before
// anything of the caller is taken or changed; an overlap eigenvalue that is not finite,
// numerical_failure.
//
// Not tested, but trusted: that matrices, amplitudes, `sums` and energies belong to one run of this
// reference; that D is symmetric; that X and the spectrum belong to the overlap. A check of a run
// finds what changes its identity by more than the limit. `measured` is not read.
template <RealScalar R> class Mp2DensityMatrices {
  public:
    using Matrices = std::span<const linalg::Matrix<R>>;
    using Checks = std::vector<Mp2DensityCheck<R>>;

    Mp2DensityMatrices(const SpinReference<R>& reference, const scf::ScfProblem<R>& problem,
                       const scf::Orthogonalization<R>& reduction);

    // ---- the matrices ----
    // MPG-EQ-017 for ROHF, (U D) U^T; a copy otherwise. For RHF halved.
    Mp2FrameDensities<R> rotate_density(Matrices d) const;
    // MPG-EQ-017: takes the doubles out of `densities` and turns them in place, the indices i, j,
    // a, b one after the other. For RHF and UHF they are moved only. Refused doubles stay.
    Mp2FrameAmplitudes<R> rotate_amplitudes(Mp2Densities<R>& densities) const;
    // MPG-EQ-011 over the orbitals of the output, order 1.
    rdm::DensityMatrix<R> density_one(Matrices d) const;
    // MPG-EQ-016, order 2. Every block is filled, whatever the number of electrons.
    rdm::DensityMatrix<R> density_two(const Mp2FrameDensities<R>& d,
                                      const Mp2FrameAmplitudes<R>& t) const;
    // MPG-EQ-018 in place: from the matrix made with `from` to that with `to`.
    void relax(rdm::DensityMatrix<R>& density, const Mp2FrameDensities<R>& from,
               const Mp2FrameDensities<R>& to) const;
    // MPG-EQ-019: each spin over its orbitals, the sum over the spins in the frame X.
    Mp2Occupations<R> occupations(Matrices d) const;

    // ---- the checks of a run, in the order of the design; nothing is thrown for a failed one ----
    // D(0) and Theta: species, trace, theta_trace, energy_one.
    Checks check_one(const Mp2Densities<R>& densities, const Mp2CheckEnergies<R>& energies) const;
    // D: trace, energy_one. `densities`, those behind `relaxed`, give the scales.
    Checks check_one(const Mp2Densities<R>& densities, Matrices relaxed,
                     const Mp2CheckEnergies<R>& energies) const;
    Checks check_occupations(Mp2Matrices kind, Matrices d,
                             const Mp2Occupations<R>& occupations) const;
    Mp2CheckLimits<R> limits(const Mp2Densities<R>& densities, Matrices d) const;
    // The parts of check_one that contain no amplitude, for other methods of correlation: the
    // records of `trace`; the sum of D f with the rounding of its own terms and the part of f that
    // is not its levels; and theta_0, the error of an integral over orbitals.
    Checks check_trace(Mp2Matrices kind, Matrices d) const;
    struct FockSum {
        R value{}, limit{};
    };
    FockSum fock_sum(Matrices d) const;
    const R& integral_error() const { return integral_error_; }
    // partial_trace, energy_two. `d` is that of the matrix, over the orbitals of the output.
    // Holds K^3 + K_r K^2 numbers of the plan besides the matrix.
    Mp2OrderTwoValues<R> check_two(Mp2Matrices kind, const rdm::DensityMatrix<R>& density,
                                   const Mp2FrameDensities<R>& d, const Mp2CheckLimits<R>& limits,
                                   const Mp2CheckEnergies<R>& energies) const;

  private:
    struct EnergyTerms;
    void require_matrices(Matrices d) const;
    void require_frame(const Mp2FrameDensities<R>& d) const;
    void require_density(const rdm::DensityMatrix<R>& density) const;
    // Spin form, D(0) and Theta by number and extents.
    void require_densities(const Mp2Densities<R>& densities) const;
    linalg::ConstMatrixView<R> frame(std::size_t spin) const;
    std::size_t set(std::size_t spin) const { return reference_.spin_summed ? 0 : spin; }
    // 64 K e (L / gamma) sum of A_x; zero without a gap.
    R amplitude_scale(const Mp2AmplitudeSums<R>& sums) const;
    // Value and limit of `trace` for one matrix of `d`.
    std::array<R, 2> overlap_trace(std::size_t set, const linalg::Matrix<R>& d) const;
    // Sum of D f, and the limit of energy_one, `scale` being that of the amplitudes.
    std::array<R, 2> fock_sum(const R& scale, Matrices d) const;
    void check_traces(Checks& to, Mp2Matrices kind, Matrices d) const;
    void contract(std::array<EnergyTerms, 3>& to, const rdm::DensityMatrix<R>& density,
                  const std::array<std::size_t, 2>& spins, std::span<const Index> blocks) const;

    const SpinReference<R>& reference_;
    const scf::ScfProblem<R>& problem_;
    const scf::Orthogonalization<R>& reduction_;
    Index functions_ = 0, orbitals_ = 0;
    rdm::Electrons electrons_;
    // Of the budgets in docs/verification/mp2-gradients.md: 64 K e; L / gamma, empty without any
    // gap; M; theta_0; max(64 K, cond_r) e; tau_X, infinite if the spectrum gives none.
    R unit_{}, largest_{}, integral_error_{}, relative_error_{}, metric_{};
    std::optional<R> level_ratio_;
};

} // namespace mahoqc::posthf

#endif
