#pragma once
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/gausslet/circuit.hpp"

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

// Coordinate map and kept sites, docs/design/gausslet-integrals.md.

namespace mahoqc::gausslet {

// Type of the evaluation for a stored type: binary64 for binary32, else the
// same type. It is named at every use, so no narrow type enters silently.
template <class Work, class Real>
concept Preparation =
    RealScalar<Work> && RealScalar<Real> &&
    (scalar_traits<Real>::name == "binary32" ? scalar_traits<Work>::name == "binary64"
                                             : std::same_as<Work, Real>);

// The stored parameters of GCM-EQ-001. Lengths in bohr. The strength exists
// exactly when there are centers.
template <RealScalar Real> struct MapSpec {
    std::vector<Real> centers, cores;
    std::optional<Real> strength;
    Real spacing, offset;
};

// The integers next to a computed t with estimate e. For a tie both are the
// nearest integer.
enum class Placement { inside, tie };
template <RealScalar Work> struct Decision {
    Placement placement;
    Index floor, ceiling;
    Work value, estimate;
};

namespace detail {

inline void require(bool good, ErrorKind kind, const char* reason) {
    if (!good)
        throw Error(kind, reason);
}

template <RealScalar Real> Real finite(const Real& x) {
    require(math::is_finite(x), ErrorKind::numerical_failure, "Map evaluation range");
    return x;
}

// Unit roundoff.
template <RealScalar Real> Real unit() { return scalar_traits<Real>::epsilon() / 2; }

// Smallest positive number: twice the largest loss of an underflow.
template <RealScalar Real> Real least() { return math::adjacent(Real(0), true); }

// Factor of the decision estimate, 8N + 10 units of the absolute terms. Integer
// decisions keep it; the design counts what it covers.
template <RealScalar Real> Real operations(Index centers) {
    return math::from_integer<Real>(2 * add(triple(centers), add(centers, 5)));
}

// Twice the assumed error of asinh in units in the last place, GCM-AS-003: 1 in
// binary64, 3 in binary128, 1/2 in mpfr.
template <RealScalar Work> Index inverse_sine_units() {
    static_assert(scalar_traits<Work>::name != "binary32", "Prepared in binary64");
    return scalar_traits<Work>::name == "binary64"    ? 2
           : scalar_traits<Work>::name == "binary128" ? 6
                                                      : 1;
}

// sqrt(1 + y^2) for y >= 0; from 1/epsilon on it is y after rounding.
template <RealScalar Real> Real secant(const Real& y) {
    return y * scalar_traits<Real>::epsilon() > 1 ? y : math::sqrt(Real(1 + y * y));
}

// x - y. Without subnormal numbers it can vanish or grow for distinct x and y;
// such a loss is refused, since a small core size can magnify it.
template <RealScalar Real> Real difference(const Real& x, const Real& y) {
    const Real d = x - y;
    require(math::abs(d) > least<Real>() || (Real(y + d) == x && Real(x - d) == y),
            ErrorKind::numerical_failure, "Map difference underflow");
    return d;
}

// The strength in the type of the evaluation. From the limit on, its
// reciprocal magnifies an underflow to one unit roundoff at most.
template <RealScalar Work, RealScalar Real> Work evaluated_strength(const Real& strength) {
    const Work result = math::convert<Work>(strength);
    require(result >= least<Work>() / scalar_traits<Work>::epsilon(), ErrorKind::numerical_failure,
            "Strength below the evaluation range");
    return result;
}

// A few roundings upward and one step, which also covers an underflow.
template <RealScalar Real> Real enlarged(const Real& x) {
    return finite(math::adjacent(Real(x * Real(1 + 8 * scalar_traits<Real>::epsilon())), true));
}

// An integral value as a site. The smallest Index is not used.
template <RealScalar Real> Index to_site(const Real& x) {
    Real rest = math::abs(x);
    Index bit = Index(1) << 62, result = 0;
    require(rest / 2 < math::from_integer<Real>(bit), ErrorKind::unsupported, "Site range");
    for (; bit > 0; bit /= 2)
        if (const Real part = math::from_integer<Real>(bit); rest >= part) {
            rest -= part;
            result += bit;
        }
    return x < 0 ? -result : result;
}

template <RealScalar Real> void check(const MapSpec<Real>& spec) {
    const auto kind = ErrorKind::invalid_input;
    require(spec.centers.size() == spec.cores.size(), kind, "One core size per center");
    require(spec.strength.has_value() == !spec.centers.empty(), kind,
            "Strength exactly with centers");
    const auto positive = [](const Real& x) { return math::is_finite(x) && x > 0; };
    require(positive(spec.spacing), kind, "Invalid outer spacing");
    require(math::is_finite(spec.offset), kind, "Invalid offset");
    require(!spec.strength || positive(*spec.strength), kind, "Invalid strength");
    for (std::size_t a = 0; a < spec.centers.size(); ++a) {
        require(math::is_finite(spec.centers[a]), kind, "Invalid center");
        require(positive(spec.cores[a]), kind, "Invalid core size");
        for (std::size_t b = 0; b < a; ++b)
            require(spec.centers[a] != spec.centers[b], kind, "Coinciding centers");
    }
}

} // namespace detail

// The decision table of the design. Ambiguous values are not refined.
template <RealScalar Work> Decision<Work> decide(const Work& t, const Work& e) {
    detail::require(math::is_finite(t) && math::is_finite(e) && e >= 0,
                    ErrorKind::numerical_failure, "Nonfinite integer decision");
    const Work below = math::floor(t), above = math::ceil(t);
    const Index low = detail::to_site(below), high = detail::to_site(above);
    const Work down = t - below, up = above - t;
    if (math::min(down, up) > e)
        return {Placement::inside, low, high, t, e};
    if (!(e < Work(1) / 4))
        throw Error(ErrorKind::numerical_failure,
                    "Ambiguous integer decision: t = " + format_decimal(t) +
                        ", e = " + format_decimal(e));
    const Index nearest = down < up ? low : high;
    return {Placement::tie, nearest, nearest, t, e};
}

// GCM-EQ-001. Immutable; every evaluation is in `Work` with the stored numbers.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
class CoordinateMap {
  public:
    // u(x), the evaluation estimate GCM-EQ-109 and the coarser estimate that
    // integer decisions keep. Both are conditional on GCM-AS-003.
    struct Reference {
        Work value, estimate, decision;
    };
    // Density and its first two derivatives in x.
    struct Density {
        Work value, first, second;
    };
    // The position before and after the one rounding to Real, each with its own
    // computed error radius. The radii are estimates, no enclosures. Whoever
    // uses the unrounded position, as for nodes, charges the unrounded radius.
    struct Position {
        Real value, radius;
        Work unrounded, unrounded_radius;
    };

    explicit CoordinateMap(MapSpec<Real> spec) : spec_(std::move(spec)) {
        detail::check(spec_);
        for (std::size_t a = 0; a < spec_.centers.size(); ++a) {
            centers_.push_back(math::convert<Work>(spec_.centers[a]));
            cores_.push_back(math::convert<Work>(spec_.cores[a]));
        }
        strength_ = spec_.strength ? detail::evaluated_strength<Work>(*spec_.strength) : Work(1);
        spacing_ = math::convert<Work>(spec_.spacing);
        offset_ = math::convert<Work>(spec_.offset);
        operations_ = detail::operations<Work>(detail::size(centers_.size()));
    }

    const MapSpec<Real>& spec() const { return spec_; }

    Reference reference(const Work& x) const {
        const Forward f = forward(x, Work(0));
        return {f.value, estimate(f, Work(0)), decision_estimate(f)};
    }

    Density density(const Work& x) const {
        admit(x);
        Work value(0), first(0), second(0);
        for (std::size_t a = 0; a < centers_.size(); ++a) {
            // r = 1/rho and s = (x - X)/rho. An infinite rho is no zero density.
            const Work y = detail::difference(x, centers_[a]) / cores_[a];
            const Work h = detail::secant(math::abs(y));
            const Work r = 1 / detail::finite(Work(cores_[a] * h)), s = y / h;
            value += r;
            first -= s * r * r;
            second += Work(3 * s * s - 1) * r * r * r;
        }
        return {detail::finite(Work(1 / spacing_ + value / strength_)),
                detail::finite(Work(first / strength_)), detail::finite(Work(second / strength_))};
    }

    // Inverse map: Newton steps in a bracket, at least every third a bisection.
    Position position(const Work& target) const {
        detail::require(math::is_finite(target), ErrorKind::invalid_input, "Nonfinite target");
        const Work start = centers_.empty() ? Work(0) : centers_[0];
        const Index limit = 4 * Index(scalar_traits<Work>::precision()) + 64;
        Work low = start, high = start, best = start, width = 1 / density(start).value;
        Forward f = forward(start, target), least = f;
        const bool right = f.value < 0;
        bool open = true; // one end of the bracket is still missing
        for (Index step = 0; least.value != 0; ++step) {
            if (math::abs(least.value) <= 4 * detail::unit<Work>() * least.size ||
                (!open && math::adjacent(low, true) >= high))
                break;
            detail::require(step < limit, ErrorKind::not_converged, "Inverse map not converged");
            Work x;
            if (open) {
                x = right ? Work(high + width) : Work(low - width);
                width *= 2;
            } else {
                x = low + Work(high - low) / 2;
                if (step % 3 != 0) {
                    const Work newton = best - least.value / density(best).value;
                    if (newton > low && newton < high)
                        x = newton;
                }
                if (!(x > low && x < high))
                    x = math::adjacent(low, true);
            }
            f = forward(detail::finite(x), target);
            if (open && right)
                high = x;
            if (open && !right)
                low = x;
            if (f.value < 0)
                low = x;
            else
                high = x;
            open = open && (f.value < 0) == right;
            if (math::abs(f.value) < math::abs(least.value)) {
                best = x;
                least = f;
            }
        }
        // GCM-EQ-102 with estimates of the true residual and of the density.
        const Work rest = math::abs(least.value), residual = rest + estimate(least, rest);
        const Work growth = centers_.empty() ? Work(0) : Work(strength_ * residual);
        detail::require(growth < 1, ErrorKind::numerical_failure, "Position radius unbounded");
        const Work density_low = density(best).value * Work(1 - operations_ * detail::unit<Work>());
        const Work distance = residual / Work(density_low * Work(1 - growth));
        const Real value = math::convert<Real>(best);
        const Work moved = math::abs(Work(best - math::convert<Work>(value)));
        const Work radius = detail::enlarged(Work(distance + moved));
        Real rounded = math::convert<Real>(radius);
        if (math::convert<Work>(rounded) < radius)
            rounded = math::adjacent(rounded, true);
        return {value, rounded, best, detail::enlarged(distance)};
    }

  private:
    // u(x) - target, A(x) as one plus the absolute terms of u(x), and of these
    // the sum over the centers and the linear one.
    struct Forward {
        Work value, size, arcs, outer;
    };

    static void admit(const Work& x) {
        detail::require(math::is_finite(x), ErrorKind::invalid_input, "Nonfinite position");
    }

    Forward forward(const Work& x, const Work& target) const {
        admit(x);
        Work sum(0), size(0);
        for (std::size_t a = 0; a < centers_.size(); ++a) {
            const Work term = math::asinh(Work(detail::difference(x, centers_[a]) / cores_[a]));
            sum += term;
            size += math::abs(term);
        }
        const Work outer = x / spacing_;
        const Work value = Work(outer + sum / strength_) - offset_ - target;
        const Work arcs = size / strength_;
        size = 1 + math::abs(outer) + arcs + math::abs(offset_);
        return {detail::finite(value), detail::finite(size), arcs, math::abs(outer)};
    }

    Work decision_estimate(const Forward& f) const {
        return operations_ * detail::unit<Work>() * f.size;
    }

    // GCM-EQ-109. `rest` is the computed |u(x) - target|, zero without a target.
    // Each term is multiplied by the roundoff first, so that no sum overflows.
    Work estimate(const Forward& f, const Work& rest) const {
        const Index n = detail::size(centers_.size()), sine = detail::inverse_sine_units<Work>();
        const Index limit = 1024;
        if (n > limit || n + 4 + sine > limit)
            return decision_estimate(f);
        const Work unit = detail::unit<Work>();
        const auto units = [&unit](Index count, const Work& x) -> Work {
            return Work(math::from_integer<Work>(count) * unit) * x;
        };
        const Work sum = units(1 + n * (sine + 2), Work(1)) + units(n + 4 + sine, f.arcs) +
                         units(3, f.outer) + unit * math::abs(offset_) + unit * rest;
        return sum * Work(1 + Work(1) / 1024);
    }

    MapSpec<Real> spec_;
    std::vector<Work> centers_, cores_;
    Work strength_, spacing_, offset_, operations_;
};

// GCM-EQ-004: consecutive sites, both ends included, with their decisions.
template <RealScalar Work> struct SiteRange {
    Index first, last;
    Decision<Work> lower, upper;
};

namespace detail {

template <RealScalar Work> SiteRange<Work> range(Decision<Work> lower, Decision<Work> upper) {
    const Index first = lower.ceiling, last = upper.floor;
    require(first <= last, ErrorKind::invalid_input, "No site in the range");
    add(add(last, -first), 1); // countable
    return {first, last, std::move(lower), std::move(upper)};
}

} // namespace detail

// Box of a map with centers. Its ends are themselves rounded.
template <RealScalar Real, RealScalar Work>
SiteRange<Work> sites(const CoordinateMap<Real, Work>& map, const Real& margin) {
    const auto& centers = map.spec().centers;
    detail::require(!centers.empty(), ErrorKind::invalid_input, "A margin needs a center");
    detail::require(math::is_finite(margin) && margin > 0, ErrorKind::invalid_input,
                    "Invalid margin");
    const auto [least, greatest] = std::minmax_element(centers.begin(), centers.end());
    const auto end = [&map](const Work& x) -> Decision<Work> {
        detail::finite(x);
        const auto u = map.reference(x);
        const Work moved = detail::unit<Work>() * map.density(x).value * math::abs(x);
        return decide(u.value, Work(u.decision + moved));
    };
    const Work width = math::convert<Work>(margin);
    return detail::range(end(Work(math::convert<Work>(*least) - width)),
                         end(Work(math::convert<Work>(*greatest) + width)));
}

// Explicit box of a map without centers; the ends are exact.
template <RealScalar Real, RealScalar Work>
SiteRange<Work> sites(const CoordinateMap<Real, Work>& map, const Real& lower, const Real& upper) {
    detail::require(map.spec().centers.empty(), ErrorKind::invalid_input,
                    "An explicit box excludes centers");
    detail::require(math::is_finite(lower) && math::is_finite(upper) && lower <= upper,
                    ErrorKind::invalid_input, "Invalid box");
    const auto end = [&map](const Real& x) -> Decision<Work> {
        const auto u = map.reference(math::convert<Work>(x));
        return decide(u.value, u.decision);
    };
    return detail::range(end(lower), end(upper));
}

template <RealScalar Real, RealScalar Work> struct Alignment {
    MapSpec<Real> map;
    Index second = 0;                       // site of the second of two centers, else zero
    std::optional<Decision<Work>> decision; // of the count n, for two centers
    // Distance of every center but the first from its nearest site, in sites.
    std::vector<Work> distances;
};

// GCM-EQ-003: the first center on site zero and, for exactly two, the second on
// a site by a lower strength. The core sizes stay as given.
template <RealScalar Work, RealScalar Real>
    requires Preparation<Work, Real>
Alignment<Real, Work> align(std::vector<Real> centers, std::vector<Real> cores,
                            const Real& strength, const Real& spacing) {
    detail::require(!centers.empty(), ErrorKind::invalid_input, "Alignment needs a center");
    Alignment<Real, Work> result;
    MapSpec<Real>& map = result.map;
    map = {std::move(centers), std::move(cores), strength, spacing, Real(0)};
    detail::check(map);
    const Work requested = detail::evaluated_strength<Work>(strength);
    const Work first = math::convert<Work>(map.centers[0]);
    const Work step = math::convert<Work>(spacing);
    const auto term = [&](std::size_t a, const Work& distance) -> Work {
        return math::asinh(Work(distance / math::convert<Work>(map.cores[a])));
    };
    if (map.centers.size() == 2) {
        const Work gap = detail::difference(math::convert<Work>(map.centers[1]), first);
        const Work r = math::abs(gap);
        const Work outer = detail::finite(Work(r / step));
        const Work sum = detail::finite(Work(term(0, r) + term(1, r)));
        const Work t = outer + sum / requested;
        const Work e = 26 * detail::unit<Work>() * Work(1 + t);
        const Decision<Work> count = decide(t, e);
        const Work rest = math::from_integer<Work>(count.ceiling) - outer;
        detail::require(rest > 0 && 3 * e / rest <= Work(1) / 1024, ErrorKind::numerical_failure,
                        "Alignment without a reliable denominator");
        const Work lowered = sum / rest;
        detail::require(lowered >= 3 * requested / 4, ErrorKind::numerical_failure,
                        "Alignment lowers the strength below three quarters");
        map.strength = math::convert<Real>(lowered);
        // One rounding of a normal number; a subnormal one can move the site.
        const Work change = math::abs(Work(math::convert<Work>(*map.strength) - lowered));
        detail::require(change <= math::convert<Work>(detail::unit<Real>()) * lowered,
                        ErrorKind::numerical_failure, "Alignment strength lost in the conversion");
        result.second = gap > 0 ? count.ceiling : -count.ceiling;
        result.decision = count;
    }
    const Work stored_strength = detail::evaluated_strength<Work>(*map.strength);
    Work sum(0);
    for (std::size_t a = 1; a < map.centers.size(); ++a)
        sum += term(a, detail::difference(first, math::convert<Work>(map.centers[a])));
    map.offset = math::convert<Real>(detail::finite(Work(first / step + sum / stored_strength)));
    const CoordinateMap<Real, Work> stored(map);
    for (std::size_t a = 1; a < map.centers.size(); ++a) {
        const Work u = stored.reference(math::convert<Work>(map.centers[a])).value;
        result.distances.push_back(math::min(Work(u - math::floor(u)), Work(math::ceil(u) - u)));
    }
    return result;
}

} // namespace mahoqc::gausslet
