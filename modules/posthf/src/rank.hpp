#pragma once

#include "mahoqc/core/error.hpp"
#include "mahoqc/symmetry/species.hpp"
#include "transform.hpp"
#include <map>

namespace mahoqc::posthf::detail {
using Quartet = std::array<std::size_t, 4>;

inline void mapping(bool valid) {
    if (!valid)
        throw Error(ErrorKind::internal_error, "Inconsistent MP2 symmetry mapping");
}

inline void rank_check(bool valid) {
    if (!valid)
        throw Error(ErrorKind::numerical_failure, "Unresolved MP2 invariant rank");
}

// Only for the finite character sum, MP2-EQ-008. Do not change the rounding mode.
template <RealScalar R> struct Bounds {
    R lo, hi;
    static R step(const R& x, bool up) {
        rank_check(math::is_finite(x));
        R y = math::adjacent(x, up);
        rank_check(math::is_finite(y));
        return y;
    }
    static R lower(const R& x) { return step(x, false); }
    static R upper(const R& x) { return step(x, true); }
    Bounds times(const Bounds& b) const {
        Bounds result{lower(lo * b.lo), upper(lo * b.lo)};
        for (const R& x : {lo, hi})
            for (const R& y : {b.lo, b.hi}) {
                result.lo = math::min(result.lo, lower(x * y));
                result.hi = math::max(result.hi, upper(x * y));
            }
        return result;
    }
    Index recover(Index cap) const {
        rank_check(lo <= hi && upper(hi - lo) < 1);
        // The finite point-group dimensions are at most five. Compare exact
        // integers, avoiding any real-to-integer conversion of a suspect trace.
        Index left = 0, right = cap;
        while (left < right) {
            const Index mid = left + (right - left) / 2;
            if (math::from_integer<R>(mid) < lo)
                left = mid + 1;
            else
                right = mid;
        }
        const R value = math::from_integer<R>(left);
        rank_check(lo <= value && value <= hi);
        return left;
    }
};

// With a nonvacuous allowance q is below 2^(p-1); q, class sizes and
// dimensions are therefore exact in the working type.
template <RealScalar R> R allowance(Index q, bool outward = false) {
    using B = Bounds<R>;
    R x = math::from_integer<R>(q) * scalar_traits<R>::epsilon();
    if (outward)
        x = B::upper(x);
    R denominator = R(1) - x;
    if (outward)
        denominator = B::lower(denominator);
    if (!(denominator > 0))
        throw Error(ErrorKind::numerical_failure, "Unresolved MP2 precision");
    R value = outward ? B::upper(B::upper(R(32) * x) / denominator) : R(32) * x / denominator;
    if (!(value < R(1) / R(4)))
        throw Error(ErrorKind::numerical_failure, "Vacuous MP2 allowance");
    return value;
}

// MP2-EQ-110,111. No projection of intermediate weights onto AO species.
inline Index continuous_rank(const std::vector<symmetry::Block>& blocks, Quartet key) {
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
            mapping(a && a->degree >= 0 && block.dimension == add(product(2, a->degree), 1) &&
                    a->inversion == (a->degree % 2 ? -1 : 1));
            m = a->degree;
            parity *= a->inversion;
        } else {
            const auto* a = std::get_if<symmetry::AxialSpecies>(&block.descriptor);
            mapping(a && a->frequency >= 0 && block.dimension == (a->frequency ? 2 : 1) &&
                    a->mirror.has_value() == (a->frequency == 0) &&
                    sign(a->inversion.value_or(1)) && sign(a->mirror.value_or(1)) &&
                    a->inversion.has_value() ==
                        std::get<symmetry::AxialSpecies>(blocks[key[0]].descriptor)
                            .inversion.has_value());
            m = a->frequency;
            parity *= a->inversion.value_or(1);
            reflected *= a->mirror.value_or(0);
        }
        span = add(span, m); // guards each signed weight sum below
        std::map<Index, Index> next;
        for (auto [w, count] : weights) {
            auto accumulate = [&](Index delta) {
                Index& n = next[w + delta];
                n = add(n, count);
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

template <RealScalar R> class Ranks {
    using B = Bounds<R>;
    const symmetry::Adaptation<R>* adapted_;
    const symmetry::SpeciesSet<R>* catalogue_;
    std::map<Quartet, Index> cache_;
    Index order_ = 0;
    R radius_ = 0;

    B trace(std::size_t t, std::size_t c) const {
        const auto& block = adapted_->blocks.at(t);
        const auto* f = std::get_if<symmetry::FiniteSpecies>(&block.descriptor);
        mapping(f && f->catalogue_index == t && t < catalogue_->species.size());
        const auto& species = catalogue_->species[f->catalogue_index];
        mapping(block.dimension == species.dimension && block.dimension > 0 &&
                block.dimension <= 5 && species.members.size() == (block.paired ? 2U : 1U));
        const auto part = [&](std::size_t i) -> R {
            const auto& member = species.members[i];
            mapping(member.characters.size() == adapted_->class_sizes.size());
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
        const R error = B::upper(radius_ * math::from_integer<R>(block.dimension));
        return {B::lower(lo - error), B::upper(hi + error)};
    }
    Index finite(Quartet key) {
        if (radius_ == 0)
            radius_ = allowance<R>(std::max<Index>(order_, 4), true);
        B sum{0, 0};
        for (std::size_t c = 0; c < adapted_->class_sizes.size(); ++c) {
            B term = trace(key[0], c);
            for (std::size_t h = 1; h < 4; ++h)
                term = term.times(trace(key[h], c));
            const R weight = math::from_integer<R>(adapted_->class_sizes[c]);
            sum.lo = B::lower(sum.lo + B::lower(term.lo * weight));
            sum.hi = B::upper(sum.hi + B::upper(term.hi * weight));
        }
        Index cap = 1;
        for (auto t : key)
            cap = product(cap, adapted_->blocks[t].dimension);
        const R n = math::from_integer<R>(order_);
        return B{B::lower(sum.lo / n), B::upper(sum.hi / n)}.recover(cap);
    }

  public:
    Ranks(const symmetry::Adaptation<R>* adapted, const symmetry::SpeciesSet<R>* catalogue)
        : adapted_(adapted), catalogue_(catalogue) {
        mapping(bool(adapted) == bool(catalogue));
        if (adapted) {
            for (Index size : adapted->class_sizes) {
                mapping(size > 0);
                order_ = add(order_, size);
            }
            mapping(order_ ? catalogue->species.size() == adapted->blocks.size()
                           : catalogue->species.empty());
        }
    }
    std::size_t size() const { return cache_.size(); }
    const R& character_factor() const { return radius_; }
    Index operator()(Quartet key) {
        if (!adapted_)
            return 1;
        std::sort(key.begin(), key.end());
        mapping(key.back() < adapted_->blocks.size());
        if (auto it = cache_.find(key); it != cache_.end())
            return it->second;
        const Index n = order_ ? finite(key) : continuous_rank(adapted_->blocks, key);
        cache_.emplace(key, n);
        return n;
    }
};
} // namespace mahoqc::posthf::detail
