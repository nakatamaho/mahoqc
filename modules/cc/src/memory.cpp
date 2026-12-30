#include "memory.hpp"

#include <algorithm>
#include <string>

namespace mahoqc::cc::detail {

namespace {

// Pairs contracted together in the ladder, a constant of the design.
constexpr Index ladder_batch = 32;

template <typename... Factors> Index times(Index first, Factors... factors) {
    ((first = product(first, factors)), ...);
    return first;
}
template <typename... Terms> Index plus(Index first, Terms... terms) {
    ((first = sum(first, terms)), ...);
    return first;
}
// x (x - 1) / 2 of a number of objects; one factor is halved first.
Index pairs(Index x) {
    return x < 2 ? 0 : x % 2 == 0 ? times(x / 2, x - 1) : times(x, (x - 1) / 2);
}

Index largest_phase(Index n, Index pairs, Index ring) {
    return std::max(
        {times(2, n, n, n), times(2, std::min(ladder_batch, pairs), n, n), times(3, ring, ring)});
}

} // namespace

Index CcsdPlan::bytes(Index element) const {
    return product(plus(arrays, history, phase), element);
}

CcsdPlan plan_closed_shell(Index n, OrbitalCounts spatial, Index diis_size) {
    const auto [o, v] = spatial;
    const Index x = times(o, v), xx = times(x, x);
    CcsdPlan plan{};
    plan.arrays = plus(times(2, x), times(2, xx), // t and omega
                       times(2, xx),              // (ai|bj), (kc|ld)
                       times(2, xx),              // (kc|bj), (ki|bc)
                       times(2, xx),              // ring intermediates
                       times(o, o, o, v), times(o, o, o, o), times(10, n, n));
    if (diis_size >= 2) {
        plan.history = times(2, diis_size, plus(x, pairs(sum(x, 1))));
    }
    plan.phase = largest_phase(n, pairs(sum(o, 1)), x);
    return plan;
}

CcsdPlan plan_spin_blocks(Index n, OrbitalCounts alpha, OrbitalCounts beta, Index diis_size) {
    const std::array<Index, 2> o{alpha.occupied, beta.occupied}, v{alpha.virtuals, beta.virtuals};
    const std::array<Index, 2> x{times(o[0], v[0]), times(o[1], v[1])};
    const Index singles = sum(x[0], x[1]);
    const Index doubles = plus(times(x[0], x[0]), times(x[1], x[1]), times(x[0], x[1]));
    CcsdPlan plan{};
    plan.arrays = plus(times(2, singles), times(2, doubles), // t and omega
                       times(2, doubles),                    // (ai|bj), (kc|ld)
                       times(singles, singles),              // (kc|bj)
                       times(o[0], o[0], o[1], o[1]), times(20, n, n));
    for (std::size_t s = 0; s < 2; ++s) {
        const Index oo = times(o[s], o[s]);
        // M, N and L; W of equal spins.
        plan.arrays = plus(plan.arrays, times(x[s], x[s]), times(x[s], x[1 - s]),
                           times(oo, v[1 - s], v[1 - s]), times(oo, oo));
        for (std::size_t u = 0; u < 2; ++u) {
            plan.arrays =
                plus(plan.arrays, times(oo, v[u], v[u]), times(oo, x[u])); // (ki|bc), (ki|lc)
        }
    }
    if (diis_size >= 2) {
        const Index packed = plus(singles, times(pairs(o[0]), pairs(v[0])),
                                  times(pairs(o[1]), pairs(v[1])), times(x[0], x[1]));
        plan.history = times(2, diis_size, packed);
    }
    plan.phase = largest_phase(n, std::max({pairs(o[0]), pairs(o[1]), times(o[0], o[1])}),
                               std::max({x[0], x[1], times(o[0], v[1]), times(o[1], v[0])}));
    return plan;
}

Index plan_triples_closed_shell(Index n, OrbitalCounts spatial) {
    const auto [o, v] = spatial;
    if (o < 2 || v < 2) {
        return 0;
    }
    const Index x = times(o, v), xx = times(x, x);
    return plus(x, xx,             // t
                xx,                // (ia|jb)
                times(o, o, o, v), // (ki|lc)
                times(6, v, v, v), // slices, numerators and buffer
                times(2, n, n, n), times(10, n, n));
}

Index plan_triples_spin_blocks(Index n, OrbitalCounts alpha, OrbitalCounts beta) {
    const std::array<Index, 2> o{alpha.occupied, beta.occupied}, v{alpha.virtuals, beta.virtuals};
    Index largest = 0; // slices, numerators and buffer of one block
    for (std::size_t s = 0; s < 2; ++s) {
        const std::size_t u = 1 - s;
        const Index cube = times(v[s], v[s], v[s]), one = times(v[s], v[s], v[u]),
                    two = times(v[s], v[u], v[u]);
        if (o[s] >= 3 && v[s] >= 3) {
            largest = std::max(largest, times(6, cube));
        }
        if (o[s] >= 2 && v[s] >= 2 && o[u] >= 1 && v[u] >= 1) {
            largest = std::max(largest, plus(times(2, cube), times(2, two), times(3, one),
                                             std::max({cube, two, one})));
        }
    }
    if (largest == 0) {
        return 0;
    }
    const std::array<Index, 2> x{times(o[0], v[0]), times(o[1], v[1])};
    const Index doubles = plus(times(x[0], x[0]), times(x[1], x[1]), times(x[0], x[1]));
    Index all = plus(x[0], x[1], doubles, // t
                     doubles,             // (ia|jb)
                     largest, times(2, n, n, n), times(20, n, n));
    for (std::size_t s = 0; s < 2; ++s) {
        all = plus(all, times(o[s], o[s], sum(x[0], x[1]))); // (ki|lc)
    }
    return all;
}

namespace {

// The symbols of the memory plan of the gradient.
struct GradientSymbols {
    Index matrices, amplitudes, integrals, three_holes, four_holes, rings, history;
    Index batch; // pairs in the ladder at once
    Index q;     // the largest product of a number of holes and one of particles
};
GradientSymbols gradient_symbols(const GradientSizes& s, Index diis_size) {
    const auto [oa, va] = s.alpha;
    const auto [ob, vb] = s.beta;
    const Index x = times(oa, va), y = times(ob, vb), nn = times(s.n, s.n);
    GradientSymbols r{};
    if (s.closed_shell) {
        const Index xx = times(x, x);
        r = {nn,
             plus(x, xx),
             xx,
             times(oa, oa, x),
             times(oa, oa, oa, oa),
             times(2, xx),
             plan_closed_shell(s.n, s.alpha, diis_size).history,
             pairs(sum(oa, 1)),
             x};
    } else {
        const Index doubles = plus(times(x, x), times(y, y), times(x, y)), aa = times(oa, oa),
                    bb = times(ob, ob);
        r = {times(2, nn),
             plus(x, y, doubles),
             doubles,
             times(sum(aa, bb), sum(x, y)),
             plus(times(aa, aa), times(bb, bb), times(aa, bb)),
             plus(times(sum(x, y), sum(x, y)), times(aa, vb, vb), times(bb, va, va)),
             plan_spin_blocks(s.n, s.alpha, s.beta, diis_size).history,
             std::max({pairs(oa), pairs(ob), times(oa, ob)}),
             std::max({x, y, times(oa, vb), times(ob, va)})};
    }
    return r;
}
// The largest inner step, `slice` being the array beside a transformation.
Index largest_step(Index n, const GradientSymbols& s, Index slice) {
    return std::max(largest_phase(n, s.batch, s.q), plus(slice, times(2, n, n, n)));
}

} // namespace

Index plan_multipliers(const GradientSizes& sizes, Index diis_size, bool with_source) {
    const GradientSymbols s = gradient_symbols(sizes, diis_size);
    return plus(times(14, s.matrices), times(with_source ? 4 : 3, s.amplitudes), s.history,
                s.integrals, times(2, s.rings), times(2, s.three_holes), times(2, s.four_holes),
                largest_step(sizes.n, s, times(s.q, s.q)));
}

Index plan_densities(const GradientSizes& sizes, bool with_triples) {
    const GradientSymbols s = gradient_symbols(sizes, 0);
    const OrbitalCounts a = sizes.alpha, b = sizes.closed_shell ? sizes.alpha : sizes.beta;
    const Index o = std::max(a.occupied, b.occupied), v = std::max(a.virtuals, b.virtuals);
    // The weights of Theta for one hole have three indices of either class.
    Index slice = std::max({times(s.q, v), times(s.q, o), times(o, o, o)});
    if (with_triples && sizes.closed_shell) {
        slice = std::max(slice, a.occupied > 1 && v > 1 ? times(v, v, v) : 0);
    } else if (with_triples) {
        for (const auto& [c, d] : {std::pair{a, b}, std::pair{b, a}}) {
            if (c.occupied > 2 && c.virtuals > 2) {
                slice = std::max(slice, times(c.virtuals, c.virtuals, c.virtuals));
            }
            if (c.occupied > 1 && c.virtuals > 1 && d.occupied > 0 && d.virtuals > 0) {
                slice = std::max({slice, times(c.virtuals, c.virtuals, c.virtuals),
                                  times(c.virtuals, c.virtuals, d.virtuals),
                                  times(d.virtuals, d.virtuals, c.virtuals)});
            }
        }
    }
    return plus(times(20, s.matrices), times(2, s.amplitudes), s.rings, s.four_holes, s.integrals,
                largest_step(sizes.n, s, slice));
}

Counter::Counter(Index plan, Index limit) : plan_(plan) {
    if (plan > limit) {
        throw Error(ErrorKind::invalid_input,
                    "CCSD needs " + std::to_string(plan) + " bytes and the limit is " +
                        std::to_string(limit),
                    "cc.memory_mib");
    }
}

Counter::Charge::Charge(Counter& counter, Index bytes) : counter_(&counter), bytes_(bytes) {
    require(bytes >= 0 && bytes <= counter.plan_ - counter.live_, "cc: an array beyond the plan");
    counter.live_ += bytes;
    counter.peak_ = std::max(counter.peak_, counter.live_);
}

} // namespace mahoqc::cc::detail
