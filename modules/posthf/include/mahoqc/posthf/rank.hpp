#ifndef MAHOQC_POSTHF_PUBLIC_RANK_HPP
#define MAHOQC_POSTHF_PUBLIC_RANK_HPP

#include "mahoqc/symmetry/species.hpp"

#include <array>
#include <map>

// Rank decision of MP2-EQ-008 with a neutral status. Contract:
// docs/design/cc.md, "Neutral interfaces".
namespace mahoqc::posthf {

using Quartet = std::array<std::size_t, 4>;

enum class RankStatus {
    resolved,
    inconsistent,         // adaptation, catalogue or species index
    unresolved,           // no unique admissible integer, or nonfinite characters
    unresolved_precision, // the group order exhausts the precision
    vacuous_allowance,    // the character allowance is not below 1/4
    product_range,        // integer overflow in a product or in a sum
    sum_range,
};

struct RankDecision {
    RankStatus status = RankStatus::inconsistent;
    Index rank = 0; // meaningful only if resolved
};

// Borrows both arguments. Without symmetry (both null) every rank is one.
template <RealScalar R> class InvariantRanks {
  public:
    InvariantRanks(const symmetry::Adaptation<R>* adapted,
                   const symmetry::SpeciesSet<R>* catalogue);

    // Of the arguments. Any status but `resolved` is also that of every decision.
    RankStatus status() const { return status_; }

    // Indices into the blocks of the adaptation, in any order. Resolved
    // decisions are kept, one for each multiset.
    RankDecision operator()(Quartet species);
    std::size_t size() const { return cache_.size(); }

    // Allowance per unit of dimension for finite characters; zero before use.
    const R& character_factor() const { return radius_; }

  private:
    const symmetry::Adaptation<R>* adapted_;
    const symmetry::SpeciesSet<R>* catalogue_;
    std::map<Quartet, Index> cache_;
    Index order_ = 0;
    R radius_ = 0;
    RankStatus status_ = RankStatus::resolved;
};

} // namespace mahoqc::posthf

#endif
