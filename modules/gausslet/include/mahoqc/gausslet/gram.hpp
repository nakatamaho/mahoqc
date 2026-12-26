#pragma once
#include "mahoqc/gausslet/circuit.hpp"
#include "mahoqc/gausslet/transfer.hpp"

namespace mahoqc::gausslet {

// Exact ratio of the Gaussian width to the fine spacing (GLT-EQ-001).
struct WidthRatio {
    int numerator = 1, denominator = 1;
};

// Exact enclosures of S_n (GLT-EQ-101) for one width and one destination
// precision, made by a guarded process. Never reused at another precision.
struct FineTable {
    WidthRatio width;
    Index precision = 0;              // destination significand bits
    Index cutoff = 0;                 // first omitted index h
    std::vector<Dyadic> lower, upper; // S_n for 0 <= n < cutoff
    Dyadic omitted;                   // upper bound of S_h
    Dyadic tail;                      // upper bound of all omitted terms, both signs
};

// The table after one rounding, n >= 0. All members enter the row bounds.
template <RealScalar Real> struct FineOverlaps {
    WidthRatio width;
    std::vector<Real> values, radii;
    Real tail = Real(0);
};

// Actual flattened amplitudes of the site at the origin (GLT-EQ-103). The exact
// line is the taps, less at most storage[i] at tap i, less a sequence anywhere
// on the line of one-norm at most `preparation`.
template <RealScalar Real> struct Amplitudes {
    Sequence<Real> taps;
    std::vector<Real> storage; // one per tap, also where a tap became zero
    WidthRatio width;
    int stages = 0;
    Real preparation = Real(0);
};

// Row of the final metric for lags 0, 1, ... The represented function is even,
// so lag -j has the value of lag j. Bounds are outward, rounding included.
template <RealScalar Real> struct GramRow {
    std::vector<Real> values;
    std::vector<Real> radii; // arithmetic and fine overlap rounding per lag
    Real arithmetic;         // sum of all radii, both signs of the lag
    Real omitted;            // fine overlaps beyond the table, over the whole row
    Real transfer;           // whole-row effect of storage and preparation
    Real defect;             // diagnostic only, rounded: sum of |values - identity|
};

namespace detail {

// large - small, for small <= large.
inline Index distance(Index small, Index large) {
    if (small < 0 && large > std::numeric_limits<Index>::max() + small)
        throw Error(ErrorKind::unsupported, "Gausslet index overflow");
    return large - small;
}

inline Index power_of_three(int stages) {
    if (stages < 1)
        throw Error(ErrorKind::invalid_input, "A line needs at least one stage");
    Index stride = 1;
    for (int r = 0; r < stages; ++r)
        stride = triple(stride);
    return stride;
}

inline void check_width(WidthRatio width) {
    if (width.numerator <= 0 || width.denominator <= 0)
        throw Error(ErrorKind::invalid_input, "Nonpositive width ratio");
    if (width.numerator > 1024 || width.denominator > 1024)
        throw Error(ErrorKind::unsupported, "Width ratio terms above 1024");
}

// Whether `count` taps from `first` on are centered at zero.
inline bool centered(Index first, Index count) {
    return first <= 0 && first > -count && count == 1 - 2 * first;
}

// Fixed index order, pairwise reduction.
template <RealScalar Real, class Term> Real pairwise(Index first, Index count, const Term& term) {
    if (count <= 0)
        return Real(0);
    if (count == 1)
        return term(first);
    const Index half = count / 2;
    return pairwise<Real>(first, half, term) + pairwise<Real>(first + half, count - half, term);
}

inline int depth(Index count) {
    int result = 0;
    for (Index n = 1; n < count; n += n)
        ++result;
    return result;
}

// Upper bound of an exact nonnegative number from its rounded evaluation with
// at most k roundings on any path. In units eps = 2^(1-p) the exact number is at
// most (1 + k eps) x; three more units pay for this evaluation. Underflow lost
// inside x must already be part of x.
template <RealScalar Real> Real outward(const Real& x, Index k) {
    const Real eps = scalar_traits<Real>::epsilon();
    const Real relative = math::from_integer<Real>(k + 3) * eps;
    if (!(2 * relative <= 1))
        throw Error(ErrorKind::numerical_failure, "Vacuous rounding count");
    return x + (x * relative + scalar_traits<Real>::smallest_normal());
}

// Rounded value of a fixed tree, the sum of all its absolute computed nodes and
// the radii inherited from its inputs.
template <RealScalar Real> struct Running {
    Real value, nodes, inherited;
};

// Same tree as `pairwise`; count is positive.
template <RealScalar Real, class Leaf>
Running<Real> running(Index first, Index count, const Leaf& leaf) {
    if (count == 1)
        return leaf(first);
    const Index half = count / 2;
    const Running<Real> a = running<Real>(first, half, leaf);
    const Running<Real> b = running<Real>(first + half, count - half, leaf);
    const Real value = a.value + b.value;
    return {value, Real(a.nodes + b.nodes + math::abs(value)), Real(a.inherited + b.inherited)};
}

// Leaf x*y with exact x and a radius of y.
template <RealScalar Real> Running<Real> leaf(const Real& x, const Real& y, const Real& radius) {
    const Real value = x * y;
    return {value, math::abs(value), Real(math::abs(x) * radius)};
}

// A node z costs u/(1-u) |z| and two least normal numbers. The division is one
// more rounding on the path. Eight units per leaf cover both nodes of the
// value tree and the products of the bound.
template <RealScalar Real> Real radius_of(const Running<Real>& sum, Index count) {
    const Real floor = math::from_integer<Real>(8 * count) * scalar_traits<Real>::smallest_normal();
    return outward(Real(sum.inherited + sum.nodes * (scalar_traits<Real>::epsilon() / 2) + floor),
                   2 * depth(count) + 4);
}

// One-norm of everything between the stored and the exact line.
template <RealScalar Real> Real line_error(const Amplitudes<Real>& line, const Real& storage) {
    const Real sum = storage + line.preparation;
    return sum == 0 ? sum : outward(sum, 1);
}

// Checked sum of the storage radii; zero only if every stored tap is exact.
template <RealScalar Real> Real storage_error(const Amplitudes<Real>& line) {
    const Index count = size(line.taps.values.size());
    if (size(line.storage.size()) != count || !(line.preparation >= 0) ||
        !math::is_finite(line.preparation))
        throw Error(ErrorKind::invalid_input, "Invalid amplitude bound");
    for (const Real& x : line.storage)
        if (!(x >= 0) || !math::is_finite(x))
            throw Error(ErrorKind::invalid_input, "Invalid amplitude bound");
    const Real sum = pairwise<Real>(0, count, [&](Index i) -> const Real& {
        return line.storage[static_cast<std::size_t>(i)];
    });
    return sum == 0 ? sum : outward(sum, depth(count));
}

} // namespace detail

// One rounding of every enclosure, GLT-EQ-101. Both endpoints must agree on it.
template <RealScalar Real>
FineOverlaps<Real> receive_fine(const FineTable& table, WidthRatio width) {
    detail::check_width(width);
    const auto refuse = [](bool bad) {
        if (bad)
            throw Error(ErrorKind::invalid_input, "Invalid fine overlap table");
    };
    refuse(table.width.numerator != width.numerator ||
           table.width.denominator != width.denominator ||
           table.precision != Index(scalar_traits<Real>::precision()));
    refuse(table.cutoff < 1 || table.cutoff > 4097 ||
           detail::size(table.lower.size()) != table.cutoff ||
           detail::size(table.upper.size()) != table.cutoff);
    FineOverlaps<Real> fine;
    fine.width = width;
    for (std::size_t n = 0; n < table.lower.size(); ++n) {
        const Dyadic &low = table.lower[n], &high = table.upper[n];
        refuse(low.negative || high.negative || detail::magnitude_less(high, low));
        const Stored<Real> a = store<Real>(low), b = store<Real>(high);
        refuse(!(a.value > 0) || (n == 0 && (a.value != 1 || a.error != 0 || b.error != 0)) ||
               (n > 0 && !(b.value <= fine.values.back())));
        if (a.value != b.value)
            throw Error(ErrorKind::numerical_failure, "Unresolved fine overlap");
        fine.values.push_back(a.value);
        fine.radii.push_back(std::max(a.error, b.error));
    }
    const Real eps = scalar_traits<Real>::epsilon();
    const Stored<Real> first = store<Real>(table.omitted), tail = store<Real>(table.tail);
    refuse(table.omitted.negative || table.tail.negative || !(first.value > 0) ||
           !(first.value + first.error <= eps * eps) || !(tail.value >= 2 * first.value));
    fine.tail = detail::outward(Real(tail.value + tail.error), 1);
    return fine;
}

// Pair overlaps through the shifted fine Gram sequence, never the identity.
// Translate halo and budget are requests; an unmet budget returns no row.
template <RealScalar Real>
GramRow<Real> gram_row(const Amplitudes<Real>& line, const FineOverlaps<Real>& fine,
                       const Real& budget, Index halo = 4096) {
    detail::check_width(line.width);
    const Index stride = detail::power_of_three(line.stages);
    const auto& d = line.taps.values;
    const Index count = detail::size(d.size()), first = line.taps.first;
    if (!detail::centered(first, count) || !(budget > 0) || !math::is_finite(budget))
        throw Error(ErrorKind::invalid_input, "Invalid amplitude range or budget");
    const Index radius = -first;
    if (fine.width.numerator != line.width.numerator ||
        fine.width.denominator != line.width.denominator || fine.values.empty() ||
        fine.values.size() != fine.radii.size() || !(fine.tail > 0) || !math::is_finite(fine.tail))
        throw Error(ErrorKind::invalid_input, "Mismatched fine overlaps");
    detail::check(d, ErrorKind::invalid_input);
    detail::check(fine.values, ErrorKind::invalid_input);
    detail::check(fine.radii, ErrorKind::invalid_input);
    for (const Real& x : fine.radii)
        if (!(x >= 0))
            throw Error(ErrorKind::invalid_input, "Mismatched fine overlaps");
    const Real stored = detail::storage_error(line);
    const auto at = [](const std::vector<Real>& x, Index n) -> const Real& {
        return x[static_cast<std::size_t>(n < 0 ? -n : n)];
    };
    for (Index n = 0; n < radius; ++n)
        if (at(d, n) != at(d, count - 1 - n))
            throw Error(ErrorKind::numerical_failure, "Asymmetric amplitudes");
    const Index reach = detail::size(fine.values.size()) - 1;
    const Index lags = detail::add(2 * radius, reach) / stride;
    if (lags > halo)
        throw Error(ErrorKind::unsupported, "Translate halo limit");

    // First product with S at positions 0 ... radius + reach, even by symmetry.
    const Index positions = radius + reach + 1;
    std::vector<Real> smooth, smooth_radius;
    for (Index n = 0; n < positions; ++n) {
        // Tap index i has site i - radius; |n - site| <= reach.
        const Index low = std::max(Index(0), n - reach + radius);
        const Index terms = std::min(count - 1, n + reach + radius) - low + 1;
        const detail::Running<Real> sum = detail::running<Real>(low, terms, [&](Index i) {
            const Index k = n + radius - i;
            return detail::leaf<Real>(at(d, i), at(fine.values, k), at(fine.radii, k));
        });
        smooth.push_back(sum.value);
        smooth_radius.push_back(detail::radius_of(sum, terms));
    }

    GramRow<Real> row;
    for (Index j = 0; j <= lags; ++j) {
        const Index shift = j * stride;
        // Sites further left are beyond the reach of every translated tap.
        const Index low = std::max(Index(0), shift - reach);
        const detail::Running<Real> sum = detail::running<Real>(low, count - low, [&](Index i) {
            const Index n = i - radius - shift;
            return detail::leaf<Real>(at(d, i), at(smooth, n), at(smooth_radius, n));
        });
        row.values.push_back(sum.value);
        row.radii.push_back(detail::radius_of(sum, count - low));
    }
    const auto twice = [](Index j, const Real& x) -> Real { return j ? Real(2 * x) : x; };
    row.arithmetic = detail::outward(
        detail::pairwise<Real>(0, lags + 1,
                               [&](Index j) -> Real { return twice(j, at(row.radii, j)); }),
        detail::depth(lags + 1));
    row.defect = detail::pairwise<Real>(0, lags + 1, [&](Index j) -> Real {
        return twice(j, math::abs(Real(at(row.values, j) - (j ? 0 : 1))));
    });

    // Shifted lags sample a subset of the positive series S_n (GLT-EQ-101).
    const Real one_norm = detail::outward(
        detail::pairwise<Real>(0, count, [&](Index i) -> Real { return math::abs(at(d, i)); }),
        detail::depth(count));
    // Every product of bounds may underflow by one least normal number.
    const Real least = scalar_traits<Real>::smallest_normal();
    row.omitted = detail::outward(Real(one_norm * one_norm * fine.tail + 4 * least), 3);
    row.transfer = Real(0);
    const Real error = detail::line_error(line, stored);
    if (error > 0) {
        const Real mass = detail::outward(
            Real(detail::pairwise<Real>(0, reach + 1,
                                        [&](Index n) -> Real {
                                            return twice(
                                                n, Real(at(fine.values, n) + at(fine.radii, n)));
                                        }) +
                 fine.tail),
            detail::depth(reach + 1) + 2);
        // For each residue modulo the stride, |v| + B over all sites, both signs.
        std::vector<Real> residue(static_cast<std::size_t>(std::min(stride, 2 * positions)),
                                  Real(0));
        const auto of = [&](Index site) -> Real& {
            return residue[static_cast<std::size_t>((site + positions) % stride)];
        };
        for (Index n = 1 - positions; n < positions; ++n)
            of(n) += at(smooth, n) < 0 ? Real(at(smooth_radius, n) - at(smooth, n))
                                       : Real(at(smooth_radius, n) + at(smooth, n));
        const Real local = detail::pairwise<Real>(0, count, [&](Index i) -> Real {
            return Real(line.storage[static_cast<std::size_t>(i)] * of(i - radius));
        });
        const Index chain = (2 * positions) / stride + 2 + 1 + detail::depth(count) + 1;
        const Real linear =
            detail::outward(Real(local + math::from_integer<Real>(count) * least), chain);
        row.transfer = detail::outward(
            Real(2 * (linear + stored * one_norm * fine.tail) +
                 (2 * line.preparation * one_norm + error * error + 4 * least) * mass + 8 * least),
            6);
    }
    if (!(detail::outward(Real(row.arithmetic + row.omitted + row.transfer), 2) <= budget))
        throw Error(ErrorKind::numerical_failure, "Gram budget");
    return row;
}

// Metric of translates j and l. Beyond the row only the omitted bound remains.
template <RealScalar Real> Stored<Real> overlap(const GramRow<Real>& row, Index j, Index l) {
    const Index lag = j < l ? detail::distance(j, l) : detail::distance(l, j);
    if (lag >= detail::size(row.values.size()))
        return {Real(0), detail::outward(Real(row.omitted + row.transfer), 1)};
    const auto k = static_cast<std::size_t>(lag);
    return {row.values[k], detail::outward(Real(row.radii[k] + row.omitted + row.transfer), 2)};
}

// Join transferred dyadics to one destination sequence. The bound of the exact
// preparation error is a one-norm; every stored rounding keeps its own radius.
template <RealScalar Real>
Amplitudes<Real> receive(Index first, const std::vector<Dyadic>& taps, int stages, WidthRatio width,
                         const Dyadic& preparation) {
    detail::check_width(width);
    detail::power_of_three(stages);
    if (!detail::centered(first, detail::size(taps.size())))
        throw Error(ErrorKind::invalid_input, "Invalid amplitude range");
    Amplitudes<Real> line;
    line.taps.first = first;
    line.width = width;
    line.stages = stages;
    for (const Dyadic& tap : taps) {
        const Stored<Real> x = store<Real>(tap);
        line.taps.values.push_back(x.value);
        line.storage.push_back(x.error);
    }
    const Index count = detail::size(taps.size());
    const auto prepared = store<Real>(preparation);
    if (preparation.negative)
        throw Error(ErrorKind::invalid_input, "Negative preparation bound");
    if (prepared.value > 0 || prepared.error > 0)
        line.preparation = detail::outward(Real(prepared.value + prepared.error), 1);
    const Real error = detail::line_error(line, detail::storage_error(line));
    // The exact line keeps its positive sum within every error made so far.
    const auto tap = [&](Index i) -> const Real& {
        return line.taps.values[static_cast<std::size_t>(i)];
    };
    const Real mass = detail::pairwise<Real>(0, count, tap);
    const Real size =
        detail::pairwise<Real>(0, count, [&](Index i) -> Real { return Real(math::abs(tap(i))); });
    const Real chain =
        math::from_integer<Real>(detail::depth(count) + 1) * scalar_traits<Real>::epsilon();
    if (!(chain * 8 < 1) || !(mass > chain * size + error))
        throw Error(ErrorKind::numerical_failure, "Unresolved amplitude sum");
    return line;
}

} // namespace mahoqc::gausslet
