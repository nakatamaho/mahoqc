#ifndef MAHOQC_POSTHF_MP2_DENSITIES_HPP
#define MAHOQC_POSTHF_MP2_DENSITIES_HPP

#include "mahoqc/posthf/spin_reference.hpp"

#include <array>
#include <optional>
#include <vector>

// The amplitudes of the second-order energy, its unrelaxed density correction D(0)
// (MPG-EQ-002, MPG-EQ-007) and the matrix Theta (MPG-EQ-003, MPG-EQ-008); for RHF their sums
// over the spins (MPG-EQ-009). Contract: docs/design/mp2-gradients.md, "Amplitudes and
// densities".
namespace mahoqc::posthf {

// Whether the doubles are returned, and over which holes: the active ones, or all occupied
// ones with zeros for the frozen.
enum class KeptAmplitudes { none, active, occupied };

struct Mp2DensityOptions {
    KeptAmplitudes amplitudes = KeptAmplitudes::none;
    Index memory_mib = 512; // of the plan below
};

// t_ij^ab, i and a of the first spin, j and b of the second. Particles are numbered from the
// first virtual orbital, holes among the active or among all occupied ones as asked for.
// Every pair is stored; equal spins are antisymmetric in a, b, and up to rounding in i, j. The
// exchange of both pairs, t_ij^ab = t_ji^ba, holds up to rounding too: it grows with the orbital
// coefficients and can be much larger than that of t itself.
template <RealScalar R> struct AmplitudeBlock {
    std::array<Index, 4> extents{}; // of i, a, j, b
    linalg::Vector<R> values;       // i fastest, then a, j, b
    const R& operator()(Index i, Index a, Index j, Index b) const {
        return values(i + extents[0] * (a + extents[1] * (j + extents[2] * b)));
    }
};

// Values without a limit of their own; one that is not finite is refused like an element of a
// matrix. A pair is alpha, beta; with spin_summed the first element is the sum over the spins
// and the second is zero.
template <RealScalar R> struct Mp2DensityValues {
    std::array<R, 2> trace{};                           // of D(0): zero, MPG-EQ-004
    std::array<R, 2> theta_occupied{}, theta_virtual{}; // both sum to 4 E_D over the spins
    R fock_contraction{};                               // sum of D(0) f over both spins: E_S - E_D
    R rotation_defect{};                                // largest element of MPG-EQ-005
    // Largest elements between inequivalent species; empty without symmetry.
    std::optional<R> species_correction, species_theta;
};

// The root of a sum of weighted squares, kept as a scale and a sum of scaled squares: no square
// leaves the range while the root is representable. A number that is not finite makes the root
// not finite.
template <RealScalar R> struct RootOfSquares {
    R scale{}, sum{}; // the root is scale * sqrt(sum)
    void add(const R& weight, const R& x);
    R root() const;
};

// Sums over the doubles and, for ROHF, the singles, each unique amplitude t = x / Delta once: the
// scales of the checks in density_matrices.hpp. Amplitudes that are zero by antisymmetry are left
// out with their Delta. No sum is tested here; the checks refuse one that is not finite.
template <RealScalar R> struct Mp2AmplitudeSums {
    R magnitudes{};                       // of |t|
    R inverses{};                         // of 1 / |Delta|
    RootOfSquares<R> amplitudes, factors; // of t and of 1 / Delta
};

// Matrices for each set of SpinReference::spins, over all its orbitals.
template <RealScalar R> struct Mp2Densities {
    bool spin_summed = false;
    std::vector<linalg::Matrix<R>> correction; // D(0), symmetric
    std::vector<linalg::Matrix<R>> theta;      // rows are AO functions, columns orbitals
    std::vector<linalg::Matrix<R>> singles;    // ROHF: t_i^a, all occupied i, zero if frozen
    KeptAmplitudes kept = KeptAmplitudes::none;
    // The bare t of MPG-EQ-009 with spin_summed; otherwise alpha alpha, beta beta, alpha beta.
    std::vector<AmplitudeBlock<R>> amplitudes;
    Mp2DensityValues<R> measured;
    Mp2AmplitudeSums<R> sums;
};

// Bytes of the arrays of rank three and four, reserved sizes. Zero for no work.
struct Mp2DensityPlan {
    Index amplitude_bytes{}; // of the doubles that are returned
    Index peak_bytes{};      // these included: the least sufficient limit
};
template <RealScalar R>
Mp2DensityPlan plan_mp2_densities(const SpinReference<R>& reference, KeptAmplitudes amplitudes);

// `problem` is that of the reference; only its repulsion integrals are used. The orbitals
// must make f diagonal inside the occupied and inside the virtual space, and every pair of
// both must have a gap. This holds for the result of make_spin_reference and is not tested.
template <RealScalar R>
Mp2Densities<R> mp2_densities(const SpinReference<R>& reference, const scf::ScfProblem<R>& problem,
                              const Mp2DensityOptions& options = {});

} // namespace mahoqc::posthf

#endif
