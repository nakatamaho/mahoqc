#ifndef MAHOQC_CC_PAIR_WEIGHTS_HPP
#define MAHOQC_CC_PAIR_WEIGHTS_HPP

// The nonseparable two-electron weight of a coupled-cluster gradient over the basis functions of
// one pair of shells at a time: CCG-EQ-065, or CCG-EQ-066 for the closed shell. See
// docs/design/cc-gradients.md, "Weight over basis functions".

#include "mahoqc/cc/densities.hpp"
#include "mahoqc/cc/triples_gradient.hpp"
#include "mahoqc/posthf/pair_density.hpp"

#include <memory>
#include <span>
#include <type_traits>
#include <vector>

namespace mahoqc::cc {

struct PairWeightsPlan {
    Index peak_bytes = 0; // the least sufficient limit, what other owners hold included
    bool empty = true;    // without an excitation; nothing is counted then
};

// The interface of posthf::PairDensity: for the shell M that `begin` named, `fill` gives the
// weight of the pairs (M, N), N <= M, with all functions of the shells up to M in the places of
// the second pair. Any order of the shells is allowed. The weight has the permutation symmetry of
// the integrals: exactly in the last two functions, otherwise up to the rounding of its sums.
template <RealScalar Real> class PairWeights {
  public:
    // Borrows everything but `shells`, unchanged during its life. t, lambda and the blocks made
    // from both are those of correlated_densities(). `triples` is null for CCSD; for CCSD(T) the
    // weights of triples_derivative() in either storage, also those without a triple.
    // `shells` follow each other from function zero and cover all functions. `limit` and
    // `held_bytes` are bytes, as in correlated_densities().
    //
    // Errors: arguments that do not fit together, internal_error; a plan above the limit,
    // invalid_input at cc.memory_mib. Numbers that are not finite reach the weight.
    PairWeights(const ReferenceSpace<Real>& space, const Amplitudes<Real>& t,
                const Amplitudes<Real>& lambda, const ConnectedBlocks<Real>& blocks,
                const std::type_identity_t<TriplesWeights<Real>>* triples,
                std::span<const posthf::ShellRange> shells, Index limit, Index held_bytes = 0);
    ~PairWeights();
    PairWeights(const PairWeights&) = delete;
    PairWeights& operator=(const PairWeights&) = delete;

    // Without an excitation nobody should ask for the weight: begin and fill are
    // internal_error.
    bool empty() const { return plan_.empty; }
    const PairWeightsPlan& plan() const { return plan_; }
    std::span<const posthf::ShellRange> shells() const { return shells_; }
    Index peak_bytes() const; // of all arrays so far, those of the caller of `fill` included

    // The first pair for all functions of shell m.
    void begin(Index m);
    // Functions of m, of n, then twice all functions of the shells up to m, first index fastest.
    void fill(Index n, std::span<Real> block) const;

  private:
    class Stream;
    std::vector<posthf::ShellRange> shells_;
    PairWeightsPlan plan_;
    Index shell_ = -1;               // of the last begin
    std::unique_ptr<Stream> stream_; // null without an excitation
};

} // namespace mahoqc::cc

#endif
