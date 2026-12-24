#ifndef MAHOQC_GAUSSLET_COULOMB_SUM_HPP
#define MAHOQC_GAUSSLET_COULOMB_SUM_HPP

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/gausslet/map.hpp" // Preparation and the checks only, no map

#include <cstddef>
#include <vector>

// Gaussian sum for 1/r, docs/design/gausslet-integrals.md, "Coulomb sum".

namespace mahoqc::gausslet {

// Lengths in bohr. The tolerance holds for the alias error and for the merged
// term at the distance `range`, each on its own.
template <RealScalar Real> struct SumRequest {
    Real tolerance, range, last_node;
};

// CGS-EQ-001 as stored, exponents increasing; the merged term is the first.
// The ideal sum is the one of exactly this step and these node numbers.
template <RealScalar Real> struct GaussianSum {
    std::vector<Real> exponents, weights;
    Real step;
    Index first, last; // q_- and q_+
    Real node;         // tau_+, the last node
    // The bounds of CGS-EQ-002, `merged` at the distance `range`. Like `node`
    // they are computed and rounded to nearest, so each can lie below the exact
    // one, which follows from step, first and last. The design has the errors.
    Real alias, merged;
    // Estimates relative to 1/r, conditional on the accuracy of the library.
    // `rounding`: the stored terms against the ideal sum, at every distance.
    // `evaluation`: the same and a direct sum in Real; not for integrals.
    Real rounding, evaluation;
};

namespace detail {

inline constexpr Index term_limit = Index(1) << 20;

// Number of terms, the merged one included.
inline Index terms(Index first, Index last) {
    require(first < last, ErrorKind::invalid_input, "Sum without two regular nodes");
    const Index count = add(add(last, -first), 2);
    require(count <= term_limit, ErrorKind::unsupported, "Too many terms of the sum");
    return count;
}

// The last integer for which a condition holds, from a guess that a rounded
// logarithm can have moved by one. The condition holds below that integer.
template <class Condition> Index settle(Index q, const Condition& holds) {
    if (!holds(q))
        --q;
    else if (holds(q + 1))
        ++q;
    require(holds(q) && !holds(q + 1), ErrorKind::numerical_failure,
            "Nodes of the sum do not settle");
    return q;
}

// A positive normal number of both types, rounded once. The smallest one of
// `Work` is refused as well: without gradual underflow (mpfr) a result down to
// half of it is rounded up to it.
template <RealScalar Real, RealScalar Work> Real representable(const Work& x) {
    const auto inside = [](const auto& y, const auto& low, const auto& high) {
        return y > low && y <= high;
    };
    const char* reason = "Sum outside the range of the type";
    require(inside(x, scalar_traits<Work>::smallest_normal(),
                   math::convert<Work>(scalar_traits<Real>::largest())),
            ErrorKind::numerical_failure, reason);
    const Real result = math::convert<Real>(x);
    require(result >= scalar_traits<Real>::smallest_normal(), ErrorKind::numerical_failure, reason);
    return result;
}

// exp(q h). The product is rounded, its error is exact and enters to first
// order; so the error of the result does not grow with |q| h.
template <RealScalar Real> Real power(Index q, const Real& h) {
    const Real k = math::from_integer<Real>(q), x = k * h;
    return math::exp(x) * Real(1 + math::fma(k, h, Real(-x)));
}

} // namespace detail

// Every number is formed in `Work` from the stored step.
template <RealScalar Work, RealScalar Real>
    requires Preparation<Work, Real>
GaussianSum<Real> coulomb_sum(const SumRequest<Real>& request) {
    const auto positive = [](const Real& x) { return math::is_finite(x) && x > 0; };
    const auto kind = ErrorKind::invalid_input;
    detail::require(positive(request.tolerance), kind, "Invalid tolerance of the sum");
    detail::require(positive(request.range), kind, "Invalid range of the sum");
    detail::require(positive(request.last_node), kind, "Invalid last node of the sum");
    detail::require(request.tolerance >= 4 * detail::unit<Real>(), kind,
                    "Tolerance of the sum below the roundoff");
    const Work tolerance = math::convert<Work>(request.tolerance);
    const Work range = math::convert<Work>(request.range);
    const Work least = math::convert<Work>(request.last_node);
    const Work pi = math::pi<Work>(), unit = detail::unit<Work>();
    const Work root = math::sqrt(Work(8)), scale = math::sqrt(pi);

    // The step of CGS-EQ-102, lowered by more than the errors of its evaluation.
    const Work wanted = pi * pi / (2 * math::log1p(Work(root / tolerance)));
    GaussianSum<Real> sum;
    sum.step = detail::representable<Real>(Work(wanted * Work(1 - 64 * unit)));
    if (math::convert<Work>(sum.step) > wanted * Work(1 - 64 * unit))
        sum.step = math::adjacent(sum.step, false);
    const Work h = math::convert<Work>(sum.step);
    const Work ratio = math::exp(h), growth = math::expm1(h);
    const Work alias = root / math::expm1(Work(pi * pi / (2 * h)));
    // The exponents of any sum span more than the square of this.
    detail::representable<Work>(math::exp(Work(2 * h)));

    // Integers from logarithms, decided by the computed nodes and components.
    // The merged bound is share * b^5 with b at the node before q. No factor is
    // large or small unless the result is, and 5h is not magnified.
    const Work share = h / Work(scale * Work(-math::expm1(Work(-5 * h))));
    const auto merged = [&](Index q) -> Work {
        const Work b = range * detail::power(q - 1, h), square = b * b;
        return Work(Work(b * share) * square) * square;
    };
    const Work start = Work(math::log(tolerance) - math::log(share)) / 5 - math::log(range) + h;
    const Work stop = math::log(least);
    sum.first = detail::settle(detail::to_site(Work(math::floor(Work(start / h)))),
                               [&](Index q) { return merged(q) <= tolerance; });
    sum.last = 1 + detail::settle(detail::to_site(Work(math::ceil(Work(stop / h)))) - 1,
                                  [&](Index q) { return detail::power(q, h) < least; });
    const Index count = detail::terms(sum.first, sum.last);

    // CGS-EQ-001. The ratio of the merged exponent has no difference:
    // (e^h - 1) / (e^(3h) - 1) = 1 / (e^(2h) + e^h + 1).
    const Work factor = 2 * h / scale;
    const Work merged_exponent =
        detail::power(2 * sum.first, h) / Work(Work(ratio + 1) * ratio + 1);
    const Work merged_weight = factor * detail::power(sum.first, h) / growth;
    // Both ends before the allocation; the other terms lie between them.
    detail::representable<Real>(merged_exponent);
    detail::representable<Real>(detail::power(2 * sum.last, h));
    sum.exponents.reserve(static_cast<std::size_t>(count));
    sum.weights.reserve(static_cast<std::size_t>(count));
    const auto append = [&sum](const Work& zeta, const Work& omega) {
        sum.exponents.push_back(detail::representable<Real>(zeta));
        sum.weights.push_back(detail::representable<Real>(omega));
    };
    append(merged_exponent, merged_weight);
    for (Index q = sum.first; q <= sum.last; ++q)
        append(detail::power(2 * q, h), Work(factor * detail::power(q, h)));

    sum.node = detail::representable<Real>(detail::power(sum.last, h));
    sum.alias = detail::representable<Real>(alias);
    sum.merged = detail::representable<Real>(merged(sum.first));
    // Operation counts of the design.
    const Work narrow = math::convert<Work>(detail::unit<Real>());
    const Work stored = 44 * unit + 3 * narrow;
    const Work direct = stored + math::from_integer<Work>(count + 9) * narrow;
    sum.rounding = math::convert<Real>(Work(stored * Work(1 + alias)));
    sum.evaluation = math::convert<Real>(Work(direct * Work(1 + alias)));
    return sum;
}

} // namespace mahoqc::gausslet

#endif
