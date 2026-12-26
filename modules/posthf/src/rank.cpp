#include "rank.hpp"

#include <algorithm>
#include <limits>

namespace mahoqc::posthf {
namespace detail {
namespace {
void consistent(bool valid) { rank_require(valid, RankStatus::inconsistent); }

Index rank_product(Index a, Index b) {
    rank_require(a >= 0 && b >= 0 && (!b || a <= std::numeric_limits<Index>::max() / b),
                 RankStatus::product_range);
    return a * b;
}

Index rank_sum(Index a, Index b) {
    rank_require(a >= 0 && b >= 0 && a <= std::numeric_limits<Index>::max() - b,
                 RankStatus::sum_range);
    return a + b;
}

// MP2-EQ-110,111. No projection of intermediate weights onto AO species.
Index continuous_rank(const std::vector<symmetry::Block>& blocks, Quartet key) {
    const bool atom = std::holds_alternative<symmetry::AtomicSpecies>(blocks.at(key[0]).descriptor);
    std::map<Index, Index> weights{{0, 1}};
    int parity = 1, reflected = 1;
    const auto sign = [](int s) -> bool { return s == 1 || s == -1; };
    Index span = 0;
    for (auto t : key) {
        const auto& block = blocks.at(t);
        Index m = 0;
        if (atom) {
            const auto* a = std::get_if<symmetry::AtomicSpecies>(&block.descriptor);
            consistent(a && a->degree >= 0 &&
                       block.dimension == rank_sum(rank_product(2, a->degree), 1) &&
                       a->inversion == (a->degree % 2 ? -1 : 1));
            m = a->degree;
            parity *= a->inversion;
        } else {
            const auto* a = std::get_if<symmetry::AxialSpecies>(&block.descriptor);
            consistent(a && a->frequency >= 0 && block.dimension == (a->frequency ? 2 : 1) &&
                       a->mirror.has_value() == (a->frequency == 0) &&
                       sign(a->inversion.value_or(1)) && sign(a->mirror.value_or(1)) &&
                       a->inversion.has_value() ==
                           std::get<symmetry::AxialSpecies>(blocks[key[0]].descriptor)
                               .inversion.has_value());
            m = a->frequency;
            parity *= a->inversion.value_or(1);
            reflected *= a->mirror.value_or(0);
        }
        span = rank_sum(span, m); // guards each signed weight sum below
        std::map<Index, Index> next;
        for (auto [w, count] : weights) {
            auto accumulate = [&](Index delta) {
                Index& n = next[w + delta];
                n = rank_sum(n, count);
            };
            accumulate(-m);
            if (atom) {
                for (Index delta = 1 - m; delta <= m; ++delta)
                    accumulate(delta);
            } else if (m) {
                accumulate(m);
            }
        }
        weights = std::move(next);
    }
    if (parity < 0)
        return 0;
    if (atom) {
        rank_check(weights[0] >= weights[1]);
        return weights[0] - weights[1];
    }
    const Index total = weights[0] + reflected;
    rank_check(total >= 0 && total % 2 == 0);
    return total / 2;
}

template <RealScalar R>
Bounds<R> trace(const symmetry::Adaptation<R>& adapted, const symmetry::SpeciesSet<R>& catalogue,
                const R& radius, std::size_t t, std::size_t c) {
    using B = Bounds<R>;
    const auto& block = adapted.blocks.at(t);
    const auto* f = std::get_if<symmetry::FiniteSpecies>(&block.descriptor);
    consistent(f && f->catalogue_index == t && t < catalogue.species.size());
    const auto& species = catalogue.species[f->catalogue_index];
    consistent(block.dimension == species.dimension && block.dimension > 0 &&
               block.dimension <= 5 && species.members.size() == (block.paired ? 2U : 1U));
    const auto part = [&](std::size_t i) -> R {
        const auto& member = species.members[i];
        consistent(member.characters.size() == adapted.class_sizes.size());
        const R& x = member.characters[c].real;
        rank_check(math::is_finite(x));
        return x;
    };
    R lo = part(0), hi = lo;
    if (block.paired) {
        const R other = part(1);
        lo = B::lower(lo + other);
        hi = B::upper(hi + other);
    }
    const R error = B::upper(radius * math::from_integer<R>(block.dimension));
    return {B::lower(lo - error), B::upper(hi + error)};
}

template <RealScalar R>
Index finite_rank(const symmetry::Adaptation<R>& adapted, const symmetry::SpeciesSet<R>& catalogue,
                  const R& radius, Index order, Quartet key) {
    using B = Bounds<R>;
    B sum{0, 0};
    for (std::size_t c = 0; c < adapted.class_sizes.size(); ++c) {
        B term = trace(adapted, catalogue, radius, key[0], c);
        for (std::size_t h = 1; h < 4; ++h)
            term = term.times(trace(adapted, catalogue, radius, key[h], c));
        const R weight = math::from_integer<R>(adapted.class_sizes[c]);
        sum.lo = B::lower(sum.lo + B::lower(term.lo * weight));
        sum.hi = B::upper(sum.hi + B::upper(term.hi * weight));
    }
    Index cap = 1;
    for (auto t : key)
        cap = rank_product(cap, adapted.blocks[t].dimension);
    const R n = math::from_integer<R>(order);
    return B{B::lower(sum.lo / n), B::upper(sum.hi / n)}.recover(cap);
}
} // namespace
} // namespace detail

template <RealScalar R>
InvariantRanks<R>::InvariantRanks(const symmetry::Adaptation<R>* adapted,
                                  const symmetry::SpeciesSet<R>* catalogue)
    : adapted_(adapted), catalogue_(catalogue) {
    try {
        detail::consistent(bool(adapted) == bool(catalogue));
        if (adapted) {
            for (Index size : adapted->class_sizes) {
                detail::consistent(size > 0);
                order_ = detail::rank_sum(order_, size);
            }
            detail::consistent(order_ ? catalogue->species.size() == adapted->blocks.size()
                                      : catalogue->species.empty());
        }
    } catch (const detail::RankStop& stop) {
        status_ = stop.status;
    }
}

template <RealScalar R> RankDecision InvariantRanks<R>::operator()(Quartet key) {
    if (status_ != RankStatus::resolved)
        return {status_, 0};
    if (!adapted_)
        return {RankStatus::resolved, 1};
    try {
        std::sort(key.begin(), key.end());
        detail::consistent(key.back() < adapted_->blocks.size());
        if (auto it = cache_.find(key); it != cache_.end())
            return {RankStatus::resolved, it->second};
        if (order_ && radius_ == 0)
            radius_ = detail::rank_allowance<R>(std::max<Index>(order_, 4), true);
        const Index n = order_ ? detail::finite_rank(*adapted_, *catalogue_, radius_, order_, key)
                               : detail::continuous_rank(adapted_->blocks, key);
        cache_.emplace(key, n);
        return {RankStatus::resolved, n};
    } catch (const detail::RankStop& stop) {
        return {stop.status, 0};
    }
}

template class InvariantRanks<Binary32>;
template class InvariantRanks<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template class InvariantRanks<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template class InvariantRanks<MultiPrecision>;
#endif
} // namespace mahoqc::posthf
