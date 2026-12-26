#pragma once

#include "mahoqc/core/error.hpp"
#include "mahoqc/posthf/rank.hpp"
#include "transform.hpp"

namespace mahoqc::posthf::detail {
using posthf::Quartet;

// Leaves the arithmetic below; InvariantRanks turns it into its status.
struct RankStop : Error {
    explicit RankStop(RankStatus s)
        : Error(ErrorKind::numerical_failure, "Unresolved invariant rank"), status(s) {}
    RankStatus status;
};

inline void rank_require(bool valid, RankStatus status) {
    if (!valid)
        throw RankStop(status);
}

inline void rank_check(bool valid) { rank_require(valid, RankStatus::unresolved); }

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
template <RealScalar R> R rank_allowance(Index q, bool outward) {
    using B = Bounds<R>;
    R x = math::from_integer<R>(q) * scalar_traits<R>::epsilon();
    if (outward)
        x = B::upper(x);
    R denominator = R(1) - x;
    if (outward)
        denominator = B::lower(denominator);
    rank_require(denominator > 0, RankStatus::unresolved_precision);
    R value = outward ? B::upper(B::upper(R(32) * x) / denominator) : R(32) * x / denominator;
    rank_require(value < R(1) / R(4), RankStatus::vacuous_allowance);
    return value;
}

// The MP2 caller: every text of MP2 for a status is here.
inline void mapping(bool valid) {
    if (!valid)
        throw Error(ErrorKind::internal_error, "Inconsistent MP2 symmetry mapping");
}

inline void resolved(RankStatus status) {
    using enum RankStatus;
    switch (status) {
    case RankStatus::resolved:
        return;
    case inconsistent:
        return mapping(false);
    case unresolved:
        throw Error(ErrorKind::numerical_failure, "Unresolved MP2 invariant rank");
    case unresolved_precision:
        throw Error(ErrorKind::numerical_failure, "Unresolved MP2 precision");
    case vacuous_allowance:
        throw Error(ErrorKind::numerical_failure, "Vacuous MP2 allowance");
    case product_range:
        throw Error(ErrorKind::unsupported, "MP2 tensor size out of range");
    case sum_range:
        throw Error(ErrorKind::unsupported, "MP2 payload sum out of range");
    }
}

template <RealScalar R> R allowance(Index q) {
    try {
        return rank_allowance<R>(q, false);
    } catch (const RankStop& stop) {
        resolved(stop.status);
        throw;
    }
}

template <RealScalar R> class Ranks {
    InvariantRanks<R> decide_;

  public:
    Ranks(const symmetry::Adaptation<R>* adapted, const symmetry::SpeciesSet<R>* catalogue)
        : decide_(adapted, catalogue) {
        resolved(decide_.status());
    }
    std::size_t size() const { return decide_.size(); }
    const R& character_factor() const { return decide_.character_factor(); }
    Index operator()(Quartet key) {
        const RankDecision decision = decide_(key);
        resolved(decision.status);
        return decision.rank;
    }
};
} // namespace mahoqc::posthf::detail
