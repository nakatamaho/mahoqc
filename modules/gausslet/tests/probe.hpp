#pragma once
#include "mahoqc/gausslet/mapped.hpp"

#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Input and output of the probes of the mapped basis: a complete line, exact
// dyadics and records.

namespace mahoqc::gausslet::probe {

inline std::string word() {
    std::string text;
    if (!(std::cin >> text))
        throw std::runtime_error("Missing probe input");
    return text;
}

inline Index count() { return std::stol(word()); }

// A number of the input that is used before the library can check it.
inline Index count(Index least, Index most) {
    const Index x = count();
    if (x < least || x > most)
        throw std::runtime_error("Probe number out of range");
    return x;
}

inline int small_count() {
    return static_cast<int>(
        count(std::numeric_limits<int>::min(), std::numeric_limits<int>::max()));
}

inline std::vector<Dyadic> dyadics(Index n) {
    std::vector<Dyadic> result;
    for (; n > 0; --n)
        result.push_back(parse_dyadic(word()));
    return result;
}

template <RealScalar Real> Real number() {
    const std::string text = word();
    const Real infinity = -math::log(Real(0));
    if (text == "inf")
        return infinity;
    if (text == "nan")
        return infinity - infinity;
    const Stored<Real> x = store<Real>(parse_dyadic(text));
    if (x.error != 0)
        throw std::runtime_error("Probe input is not exact");
    return x.value;
}

template <RealScalar Real> std::vector<Real> numbers() {
    std::vector<Real> result(static_cast<std::size_t>(count(0, 1 << 20)));
    for (Real& x : result)
        x = number<Real>();
    return result;
}

inline WidthRatio width() {
    const int numerator = small_count();
    return {numerator, small_count()};
}

// The complete set of the design, "Without MPFR".
template <RealScalar Real> Line<Real> read_line() {
    const Stored<Real> spacing = store<Real>(parse_dyadic(word()));
    const WidthRatio ratio = width();
    const int stages = small_count();
    Domain domain;
    domain.sites = count();
    domain.extent = count();
    Budgets<Real> budgets;
    for (Real* x : {&budgets.point[0], &budgets.point[1], &budgets.point[2], &budgets.area,
                    &budgets.moment, &budgets.metric})
        *x = number<Real>();
    const std::vector<Dyadic> prepared = dyadics(count());
    std::vector<Real> weighted;
    for (const Dyadic& x : prepared) {
        const Stored<Real> y = store<Real>(x);
        weighted.push_back(detail::outward(Real(y.value + y.error), 1));
    }
    FineTable table;
    table.width = width();
    table.precision = count();
    table.cutoff = count();
    table.lower = dyadics(count());
    table.upper = dyadics(count());
    table.omitted = parse_dyadic(word());
    table.tail = parse_dyadic(word());
    // The 1 - 2 first amplitudes must be countable.
    const Index first = count(-(std::numeric_limits<Index>::max() / 2), 0);
    Amplitudes<Real> taps =
        receive<Real>(first, dyadics(1 - 2 * first), stages, ratio, prepared.at(0));
    return assemble(spacing, std::move(taps), std::move(weighted), table, budgets, domain);
}

template <RealScalar Real> void put(const Real& x) { std::cout << ' ' << text(exact_dyadic(x)); }

template <RealScalar Work> void put(const Quadrature<Work>& q) {
    std::cout << ' ' << q.nodes << ' ' << q.halo << ' ' << q.window << ' ' << q.halved;
    for (const Work& x : {q.step, q.largest, q.scale, q.alternation, q.refinement, q.omitted,
                          q.enlargement, q.amplitude, q.position, q.rounding, q.total()})
        put(x);
}

// The map, the sites and the accuracy of a request, all read before any check.
template <RealScalar Real> struct BasisRequest {
    MapSpec<Real> spec{numbers<Real>(), numbers<Real>(), {}, Real(1), Real(0)};
    Index first, last;
    Accuracy accuracy{0};

    BasisRequest() {
        if (const std::vector<Real> strength = numbers<Real>(); !strength.empty())
            spec.strength = strength[0];
        spec.spacing = number<Real>();
        spec.offset = number<Real>();
        first = count();
        last = count();
        accuracy.bits = count();
        accuracy.more_sites = count();
        accuracy.more_nodes = count();
    }
};

} // namespace mahoqc::gausslet::probe
