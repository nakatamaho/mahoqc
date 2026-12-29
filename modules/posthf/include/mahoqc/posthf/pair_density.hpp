#ifndef MAHOQC_POSTHF_PAIR_DENSITY_HPP
#define MAHOQC_POSTHF_PAIR_DENSITY_HPP

#include "mahoqc/posthf/mp2_densities.hpp"

#include <array>
#include <span>
#include <vector>

// The nonseparable two-electron weight of the second-order gradient over the basis functions of
// one pair of shells at a time, from the kept amplitudes: RSP-EQ-022 to RSP-EQ-024. Contract:
// docs/design/mp2-gradients.md, "Schedule" and "Memory of the contraction phase".
namespace mahoqc::posthf {

// The basis functions of a shell. Nothing else of a basis is known here.
struct ShellRange {
    Index first = 0, size = 0;
};

// Bytes of the arrays of rank three and four, reserved sizes.
struct PairDensityPlan {
    Index amplitude_bytes{}; // T of plan_mp2_densities
    Index peak_bytes{};      // these included: the least sufficient limit
    bool empty = true;       // no double is possible, and nothing but T is counted
};
// `shells` follow each other from function zero and cover all functions, here and below.
template <RealScalar R>
PairDensityPlan plan_pair_density(const SpinReference<R>& reference, KeptAmplitudes amplitudes,
                                  std::span<const ShellRange> shells);

// For the shell M that `begin` named, `fill` gives the weight of the pairs (M, N), N <= M, with
// all functions of the shells up to M in the places of the second pair. Any order of the shells
// is allowed. The amplitudes may miss their symmetry under the exchange of both pairs by rounding;
// the weight has it, up to the rounding of its own sums.
// One array over the functions of M is held from `begin` to the next one or to the end of the
// object; the block of `fill` belongs to the caller and is counted in the plan.
template <RealScalar R> class PairDensity {
  public:
    // Borrows both arguments, which stay unchanged during its life. The amplitudes must have been
    // kept. Errors: arguments that do not fit together, internal_error; sizes that are not
    // representable, unsupported; a limit in bytes below the plan, invalid_input at
    // mp2.memory_mib.
    PairDensity(const SpinReference<R>& reference, const Mp2Densities<R>& densities,
                std::span<const ShellRange> shells, Index limit);

    // Without a double nobody should ask for the weight: begin and fill are internal_error.
    bool empty() const { return plan_.empty; }
    const PairDensityPlan& plan() const { return plan_; }
    std::span<const ShellRange> shells() const { return shells_; }

    // The first line of RSP-EQ-024 for all functions of shell m.
    void begin(Index m);
    // Functions of m, of n, then twice all functions of the shells up to m, first index fastest.
    // Exactly symmetric in the last two.
    void fill(Index n, std::span<R> block) const;

  private:
    struct Set { // a spin, or the closed shell
        const SpinOrbitals<R>& orbitals;
        linalg::Matrix<R> holes; // the active ones, over the functions
        Index virtuals;
        linalg::Vector<R> transformed; // B, (j, b, mu, nu); empty for a spin without pairs
        Index pairs() const { return holes.columns() * virtuals; }
        linalg::ConstMatrixView<R> particles() const {
            return orbitals.coefficients.block(0, orbitals.occupied, holes.rows(), virtuals);
        }
    };
    // t_ij^ab of the pair j, b of `second` as a matrix over the pairs i, a of `first`, exactly
    // symmetric under the exchange of the two pairs.
    void slice(std::size_t first, std::size_t second, Index j, Index b,
               linalg::Matrix<R>& to) const;

    const Mp2Densities<R>& densities_;
    std::vector<ShellRange> shells_;
    std::vector<Set> sets_;
    std::array<std::array<bool, 2>, 2> doubles_{}; // whether pairs of the two sets have any
    PairDensityPlan plan_;
    Index shell_ = -1; // of the last begin
};

} // namespace mahoqc::posthf

#endif
