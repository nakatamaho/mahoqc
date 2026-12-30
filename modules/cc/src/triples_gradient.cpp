#include "triples_gradient.hpp"

#include "triples_holes.hpp"
#include "triples_limit.hpp"
#include "triples_particles.hpp"

#include <type_traits>

namespace mahoqc::cc {

namespace {

template <typename Action>
void each_weight_pair(bool closed, const std::array<OrbitalCounts, 2>& c, Action&& action) {
    using detail::kernel::spins;
    for (const Spin s : spins) {
        for (const Spin u : spins) {
            if ((!closed || (s == Spin::alpha && u == Spin::beta)) &&
                detail::triples_kernel::pair_in_triple(closed, s, u, c)) {
                action(s, u, c[detail::kernel::position(s)], c[detail::kernel::position(u)]);
            }
        }
    }
}

// The pairs of `size` indices, or the unique ones.
Index pairs_of(Index size, WeightStorage storage) {
    return storage == WeightStorage::full ? detail::product(size, size)
                                          : detail::product(size, detail::sum(size, 1)) / 2;
}

} // namespace

template <RealScalar Real>
TriplesWeights<Real>::TriplesWeights(WeightStorage storage, bool closed_shell, OrbitalCounts alpha,
                                     OrbitalCounts beta)
    : storage_(storage), closed_shell_(closed_shell), counts_{alpha, closed_shell ? alpha : beta} {
    using detail::product;
    each_weight_pair(closed_shell, counts_,
                     [&](Spin s, Spin u, OrbitalCounts one, OrbitalCounts two) {
                         const Index x = product(two.occupied, two.virtuals);
                         g_[at(s, u)] = Block(product(pairs_of(one.virtuals, storage), x));
                         h_[at(s, u)] = Block(product(pairs_of(one.occupied, storage), x));
                         if (s == Spin::alpha || u == Spin::beta) {
                             k_[at(s, u)] = Block(product(product(one.occupied, one.virtuals), x));
                         }
                     });
}

template <RealScalar Real> Index TriplesWeights<Real>::bytes() const {
    Index elements = 0;
    for (const auto* blocks : {&g_, &h_, &k_}) {
        for (const Block& b : *blocks) {
            elements += b.size();
        }
    }
    return detail::product(elements, detail::element_bytes<Real>());
}

namespace detail {

namespace {

// G, H and K together.
Index weight_elements(bool closed, const std::array<OrbitalCounts, 2>& c, WeightStorage storage) {
    Index all = 0;
    each_weight_pair(closed, c, [&](Spin s, Spin u, OrbitalCounts one, OrbitalCounts two) {
        const Index x = product(two.occupied, two.virtuals);
        all = sum(
            all, product(sum(pairs_of(one.virtuals, storage), pairs_of(one.occupied, storage)), x));
        if (s == Spin::alpha || u == Spin::beta) {
            all = sum(all, product(product(one.occupied, one.virtuals), x));
        }
    });
    return all;
}
template <RealScalar Real>
Index weight_bytes(bool closed, const std::array<OrbitalCounts, 2>& c, WeightStorage storage) {
    return product(weight_elements(closed, c, storage), element_bytes<Real>());
}

// The plan from the rows of the design.
Index plan_of(Index n, bool closed, const std::array<OrbitalCounts, 2>& c, WeightStorage storage) {
    const auto cube = [](Index a, Index b, Index d) { return product(product(a, b), d); };
    Index packed = 0, slice = 0, holes = 0, particles = 0;
    each_weight_pair(closed, c, [&](Spin, Spin, OrbitalCounts one, OrbitalCounts two) {
        const Index x = product(two.occupied, two.virtuals);
        packed = sum(packed, product(pairs_of(one.virtuals, WeightStorage::averaged), x));
        slice = std::max(slice, cube(one.virtuals, one.virtuals, two.virtuals));
    });
    if (packed == 0) {
        return 0;
    }
    std::array<Index, 2> x{};
    for (std::size_t s = 0; s < 2; ++s) {
        x[s] = product(c[s].occupied, c[s].virtuals);
        holes = std::max(holes, c[s].occupied);
        particles = std::max(particles, c[s].virtuals);
    }
    // One set of singles, doubles and (k i|l c); the arrays of one triple of holes.
    Index singles = x[0], doubles = product(x[0], x[0]), three = 0, numerators = 0;
    if (closed) {
        three = cube(c[0].occupied, c[0].occupied, x[0]);
        numerators = product(6, cube(c[0].virtuals, c[0].virtuals, c[0].virtuals));
    } else {
        singles = sum(x[0], x[1]);
        doubles = sum(doubles, sum(product(x[1], x[1]), product(x[0], x[1])));
        for (std::size_t s = 0; s < 2; ++s) {
            three = sum(three, cube(c[s].occupied, c[s].occupied, singles));
            const Index v = c[s].virtuals, w = c[1 - s].virtuals;
            if (triples_kernel::triple_possible(true, c[s], c[s])) {
                numerators = std::max(numerators, product(6, cube(v, v, v)));
            }
            if (triples_kernel::triple_possible(false, c[s], c[1 - s])) {
                const Index one = cube(v, v, w), two = cube(v, w, w), own = cube(v, v, v);
                numerators =
                    std::max(numerators, sum(sum(product(2, own), product(2, two)),
                                             sum(product(3, one), std::max({own, two, one}))));
            }
        }
    }
    const Index of_particles =
        sum(sum(product(4, cube(holes, holes, holes)), cube(holes, holes, particles)),
            sum(product(holes, particles), product(holes, holes)));
    const Index amplitudes = sum(singles, doubles), nn = product(n, n);
    // Beside the integrals: making the packed ones, or the passes with source and weights.
    const Index making = sum(slice, product(2, product(nn, n)));
    const Index passes = sum(sum(triples_weight_elements(closed, c[0], c[1], storage), amplitudes),
                             std::max(numerators, of_particles));
    return sum(
        sum(sum(product(closed ? 10 : 20, nn), sum(amplitudes, doubles)), sum(three, packed)),
        std::max(making, passes));
}

using namespace triples_kernel;

// What both passes leave; the plan is not zero.
template <RealScalar Real>
void run_passes(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                const Amplitudes<Real>& t, WeightStorage storage, const Real& limit_factor,
                Counter& counter, TriplesDerivative<Real>& r) {
    HoleTriples<Real> kernel(space, backend, t, counter);
    {
        Array<Real> work(counter, kernel.block_workspace());
        kernel.blocks(work.span());
    }
    const PackedParticles<Real> packed(space, backend, counter);
    // The results are charged before they are made, and to the end of the passes.
    const OrbitalCounts alpha = t.counts(Spin::alpha), beta = t.counts(Spin::beta);
    const Counter::Charge source(counter, held_bytes(t)),
        weights(counter, weight_bytes<Real>(space.closed_shell, {alpha, beta}, storage));
    r.source = zero_like(t);
    r.weights = TriplesWeights<Real>(storage, space.closed_shell, alpha, beta);
    EnergyScale<Real> scale(space, t, math::max(packed.largest(), kernel.largest()));
    DensitySum<Real> density(space, counter);
    TriplesEnergy<Real> energy;
    {
        HoleContributions<Real> contributions(space, kernel, t, r.source, r.weights, density,
                                              counter);
        each_block(space, [&](Spin s, Spin u) {
            const Denominators<Real> denominator(space, s, u);
            const bool closed = space.closed_shell, equal = !closed && s == u;
            kernel.block(
                s, u,
                [&](typename HoleTriples<Real>::Slice& slice, Spin pair, Spin of, Index hole) {
                    if (slice.hole != hole) {
                        packed.unpack(pair, of, hole, slice.values.span());
                        slice.hole = hole;
                    }
                },
                [&](const std::array<Index, 3>& holes, const std::array<Index, 3>& particles,
                    Array<Real>& w, Array<Real>& x, Array<Real>& y,
                    const typename HoleTriples<Real>::Slices& slices) {
                    const auto gap = [&](Index a, Index b, Index c) {
                        return denominator(holes, a, b, c);
                    };
                    energy.add(gap, closed, equal, holes, particles[0], particles[2], w, x, y);
                    scale.add(denominator, s, u, holes, particles, w, x, y);
                    contributions.add(gap, s, u, holes, particles, w, x, y, slices);
                });
        });
        contributions.finish();
    }
    r.correction = energy.part(0);
    r.connected = energy.part(1);
    r.singles = energy.part(2);
    r.fock = energy.part(3);
    r.energy_limits = scale.limits(limit_factor, backend.basis_size());
    r.smallest_denominator = scale.smallest();
    r.second_energy = ParticlePass<Real>(space, kernel, packed, t, density, counter).run();
    r.density = density.result();
}

template <RealScalar Real> void check_result(const TriplesDerivative<Real>& r) {
    finite(r.source, "triples source");
    each_weight_block(r.weights, [](std::span<const Real> x) { finite(x, "triples weight"); });
    const Real difference = math::abs(Real(r.second_energy - r.correction));
    finite(difference, "difference of the triples energies");
    // Below the normal numbers an energy has an absolute error, which the limit does not know.
    if (!(difference <= r.energy_limits[0]) &&
        difference >= scalar_traits<Real>::smallest_normal()) {
        throw Error(
            ErrorKind::numerical_failure,
            "CCSD(T) energies of the triples summed over holes and over particles differ by " +
                format_decimal(difference) + " hartree and the limit is " +
                format_decimal(r.energy_limits[0]));
    }
}

template <RealScalar Real> Amplitudes<Real> no_amplitudes(bool closed) {
    return closed ? Amplitudes<Real>(OrbitalCounts{0, 0})
                  : Amplitudes<Real>(OrbitalCounts{0, 0}, OrbitalCounts{0, 0});
}

} // namespace

Index triples_theta_slice(bool closed_shell, OrbitalCounts alpha, OrbitalCounts beta) {
    Index most = 0;
    each_weight_pair(closed_shell, {alpha, closed_shell ? alpha : beta},
                     [&most](Spin, Spin, OrbitalCounts one, OrbitalCounts two) {
                         const Index larger = std::max(one.occupied, one.virtuals);
                         most = std::max(most, product(product(larger, larger), two.virtuals));
                     });
    return most;
}
Index triples_lone_pair(bool closed_shell, OrbitalCounts alpha, OrbitalCounts beta) {
    Index most = 0;
    each_weight_pair(closed_shell, {alpha, closed_shell ? alpha : beta},
                     [&most](Spin, Spin, OrbitalCounts one, OrbitalCounts two) {
                         most =
                             std::max(most, product(pairs_of(one.virtuals, WeightStorage::averaged),
                                                    two.virtuals));
                     });
    return most;
}
Index triples_weight_elements(bool closed_shell, OrbitalCounts alpha, OrbitalCounts beta,
                              WeightStorage storage) {
    Index all = 0;
    each_weight_pair(closed_shell, {alpha, closed_shell ? alpha : beta},
                     [&](Spin, Spin, OrbitalCounts one, OrbitalCounts two) {
                         all = sum(all, product(sum(pairs_of(one.virtuals, storage),
                                                    pairs_of(one.occupied, storage)),
                                                product(two.occupied, two.virtuals)));
                     });
    if (all == 0) {
        return 0;
    }
    const Index x = product(alpha.occupied, alpha.virtuals),
                y = closed_shell ? 0 : product(beta.occupied, beta.virtuals);
    return sum(all, sum(product(x, x), sum(product(y, y), product(x, y))));
}
Index plan_triples_gradient_closed_shell(Index n, OrbitalCounts spatial, WeightStorage storage) {
    return plan_of(n, true, {spatial, spatial}, storage);
}
Index plan_triples_gradient_spin_blocks(Index n, OrbitalCounts alpha, OrbitalCounts beta,
                                        WeightStorage storage) {
    return plan_of(n, false, {alpha, beta}, storage);
}

} // namespace detail

template <RealScalar Real>
TriplesDerivative<Real>
triples_derivative(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                   const Amplitudes<Real>& t, WeightStorage storage, Index memory_limit,
                   Index held_bytes, const Real& limit_factor) {
    using namespace detail;
    require(memory_limit >= 0 && held_bytes >= 0 && math::is_finite(limit_factor) &&
                limit_factor >= Real(0),
            "cc triples: options of the derivative");
    const Index n = backend.basis_size();
    check_space(space, n);
    check_amplitudes(space, t);
    check_triples_denominators(space);
    const OrbitalCounts alpha = space.spin(Spin::alpha).counts(),
                        beta = space.spin(Spin::beta).counts();
    const bool closed = space.closed_shell;
    const Index elements = plan_of(n, closed, {alpha, beta}, storage);
    const Index plan = sum(product(elements, element_bytes<Real>()), held_bytes);
    if (plan > memory_limit) {
        throw Error(ErrorKind::invalid_input,
                    "CC triples phase needs " + std::to_string(plan) + " bytes and the limit is " +
                        std::to_string(memory_limit),
                    "cc.memory_mib");
    }
    finite(t, "amplitude");
    TriplesDerivative<Real> r{.source = no_amplitudes<Real>(closed)};
    r.planned_bytes = plan;
    if (elements == 0) {
        for (std::size_t s = 0; s < (closed ? 1U : 2U); ++s) {
            const auto [o, v] = space.spins[s].counts();
            r.density.emplace_back(o + v, o + v);
        }
        r.peak_bytes = held_bytes;
        return r;
    }
    Counter counter(plan, memory_limit);
    const Counter::Charge others(counter, held_bytes),
        reference(counter, detail::held_bytes(space)), amplitudes(counter, detail::held_bytes(t));
    run_passes(space, backend, t, storage, limit_factor, counter, r);
    r.peak_bytes = counter.peak();
    check_result(r);
    return r;
}

#define MAHOQC_CC_TRIPLES_GRADIENT(Real)                                                           \
    template class TriplesWeights<Real>;                                                           \
    template TriplesDerivative<Real> triples_derivative(                                           \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const Amplitudes<Real>&,     \
        WeightStorage, Index, Index, const Real&);

MAHOQC_CC_TRIPLES_GRADIENT(std::type_identity_t<Binary32>)
MAHOQC_CC_TRIPLES_GRADIENT(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_TRIPLES_GRADIENT(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_TRIPLES_GRADIENT(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
