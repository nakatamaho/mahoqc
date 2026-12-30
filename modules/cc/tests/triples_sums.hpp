#ifndef MAHOQC_CC_TESTS_TRIPLES_SUMS_HPP
#define MAHOQC_CC_TESTS_TRIPLES_SUMS_HPP

// CCG-EQ-043 to CCG-EQ-046 and CCG-EQ-004 over spin orbitals by direct sums. With the
// magnitude of every factor they give the rounding budgets of docs/verification/
// cc-gradients.md; with the results of the library, whose blocks are spread out here, the
// identities CCG-EQ-046 to CCG-EQ-048. The library contains none of these sums.

#include "closed_model.hpp"
#include "solver_model.hpp"

#include "mahoqc/cc/triples_gradient.hpp"

namespace mahoqc::cc::test {

// What the triples give, as the library stores it; the weights are full.
template <RealScalar V> struct TriplesBlocks {
    Amplitudes<V> source;
    std::vector<linalg::Matrix<V>> density, theta;
    TriplesWeights<V> weights;
};

// Arrays over active spin orbitals: holes I, then particles A, of alpha and then beta.
struct SpinList {
    struct Orbital {
        std::size_t spin;
        Index number; // among the active holes or particles of its spin
    };
    std::vector<Orbital> all;
    Index o = 0, v = 0;

    explicit SpinList(const std::array<OrbitalCounts, 2>& c) {
        for (std::size_t s = 0; s < 2; ++s) {
            for (Index i = 0; i < c[s].occupied; ++i, ++o) {
                all.push_back({s, i});
            }
        }
        for (std::size_t s = 0; s < 2; ++s) {
            for (Index a = 0; a < c[s].virtuals; ++a, ++v) {
                all.push_back({s, a});
            }
        }
    }
    const Orbital& hole_at(Index i) const { return all[static_cast<std::size_t>(i)]; }
    const Orbital& particle_at(Index a) const { return all[static_cast<std::size_t>(o + a)]; }
};

template <RealScalar V> class Table {
  public:
    Table() = default;
    explicit Table(std::vector<Index> size) : size_(std::move(size)) {
        Index all = 1;
        for (const Index n : size_) {
            all *= n;
        }
        values_.assign(static_cast<std::size_t>(all), V(0));
    }
    template <typename... Indices> V& operator()(Indices... at) {
        return values_[place({Index(at)...})];
    }
    template <typename... Indices> const V& operator()(Indices... at) const {
        return values_[place({Index(at)...})];
    }

  private:
    std::size_t place(std::initializer_list<Index> at) const {
        Index r = 0;
        std::size_t k = size_.size();
        for (auto i = at.end(); i != at.begin();) {
            r = r * size_[--k] + *--i;
        }
        return static_cast<std::size_t>(r);
    }
    std::vector<Index> size_;
    std::vector<V> values_;
};

// <PQ||RS> over the active spin orbitals of the list; with magnitudes, the sum of those of
// every product of coefficients and integral.
template <RealScalar V> class Integrals {
  public:
    template <RealScalar R>
    Integrals(const SpinList& list, const ReferenceSpace<R>& space, std::span<const R> eri,
              bool magnitudes)
        : list_(list), magnitudes_(magnitudes) {
        const auto taken = [magnitudes](const R& x) -> V {
            const V y = math::convert<V>(x);
            return magnitudes ? V(math::abs(y)) : y;
        };
        const Index n = space.spin(alpha).occupied.rows(), size = std::ssize(list.all);
        linalg::Matrix<V> c(n, size);
        for (Index p = 0; p < size; ++p) {
            const auto [s, number] = list.all[static_cast<std::size_t>(p)];
            const auto& x = space.spin(spin_of(Index(s)));
            for (Index mu = 0; mu < n; ++mu) {
                c(mu, p) = taken(p < list.o ? x.occupied(mu, number) : x.virtuals(mu, number));
            }
        }
        std::vector<V> now;
        for (const R& x : eri) {
            now.push_back(taken(x));
        }
        for (int step = 0; step < 4; ++step) { // the index that is done goes last
            const Index rest = std::ssize(now) / n;
            std::vector<V> next(static_cast<std::size_t>(rest * size), V(0));
            for (Index p = 0; p < size; ++p) {
                for (Index k = 0; k < rest; ++k) {
                    V sum(0);
                    for (Index mu = 0; mu < n; ++mu) {
                        sum += c(mu, p) * now[static_cast<std::size_t>(mu + n * k)];
                    }
                    next[static_cast<std::size_t>(k + rest * p)] = sum;
                }
            }
            if (step == 0) { // (nu la ka p): the free row of Theta is nu
                half_ = next;
            }
            now = std::move(next);
        }
        ordinary_ = std::move(now);
        // (mu p|q r) from (nu la ka p) by two more steps, nu staying first.
        for (int step = 0; step < 2; ++step) {
            const Index rest = std::ssize(half_) / (n * n);
            std::vector<V> next(static_cast<std::size_t>(n * rest * size), V(0));
            for (Index p = 0; p < size; ++p) {
                for (Index k = 0; k < rest; ++k) {
                    for (Index la = 0; la < n; ++la) {
                        for (Index mu = 0; mu < n; ++mu) {
                            next[static_cast<std::size_t>(mu + n * (k + rest * p))] +=
                                c(la, p) * half_[static_cast<std::size_t>(mu + n * (la + n * k))];
                        }
                    }
                }
            }
            half_ = std::move(next);
        }
        n_ = n;
    }
    V operator()(Index p, Index q, Index r, Index s) const {
        const Index m = std::ssize(list_.all);
        const auto value = [&](Index a, Index b, Index c, Index d) -> V {
            return same(a, b) && same(c, d)
                       ? ordinary_[static_cast<std::size_t>(a + m * (b + m * (c + m * d)))]
                       : V(0);
        };
        return joined(value(p, r, q, s), value(p, s, q, r));
    }
    // <mu Q||S T> for mu of the spin of `like`.
    V row(Index mu, Index like, Index q, Index s, Index t) const {
        const Index m = std::ssize(list_.all);
        const auto value = [&](Index b, Index c, Index d) -> V { // (mu b|c d)
            return same(like, b) && same(c, d)
                       ? half_[static_cast<std::size_t>(mu + n_ * (b + m * (c + m * d)))]
                       : V(0);
        };
        return joined(value(s, q, t), value(t, q, s));
    }
    Index functions() const { return n_; }

  private:
    bool same(Index p, Index q) const {
        return list_.all[static_cast<std::size_t>(p)].spin ==
               list_.all[static_cast<std::size_t>(q)].spin;
    }
    V joined(const V& x, const V& y) const { return magnitudes_ ? V(x + y) : V(x - y); }
    const SpinList& list_;
    bool magnitudes_;
    Index n_ = 0;
    std::vector<V> ordinary_, half_;
};

// The contributions of the triples over spin orbitals; Gamma in the blocks of CCG-EQ-045.
template <RealScalar V> struct DenseTriples {
    Table<V> s1, s2;                  // (I, A), (I, J, A, B)
    Table<V> holes, particles, mixed; // D: (I, J), (A, B), (I, A)
    Table<V> abci, ijka, ijab;        // Gamma
    explicit DenseTriples(const SpinList& l)
        : s1({l.o, l.v}), s2({l.o, l.o, l.v, l.v}), holes({l.o, l.o}), particles({l.v, l.v}),
          mixed({l.o, l.v}), abci({l.v, l.v, l.v, l.o}), ijka({l.o, l.o, l.o, l.v}),
          ijab({l.o, l.o, l.v, l.v}) {}
};

// t over spin orbitals, or its magnitudes.
template <RealScalar V> struct DenseAmplitudes {
    Table<V> one, two; // (I, A), (I, J, A, B)
    template <RealScalar R>
    DenseAmplitudes(const SpinList& l, const Amplitudes<R>& t, bool magnitudes)
        : one({l.o, l.v}), two({l.o, l.o, l.v, l.v}) {
        const auto taken = [magnitudes](const R& x) -> V {
            const V y = math::convert<V>(x);
            return magnitudes ? V(math::abs(y)) : y;
        };
        const auto& d = t.doubles(alpha, beta);
        for (Index i = 0; i < l.o; ++i) {
            for (Index a = 0; a < l.v; ++a) {
                const auto [si, ni] = l.hole_at(i);
                const auto [sa, na] = l.particle_at(a);
                if (si == sa) {
                    one(i, a) = taken(t.singles(spin_of(Index(si)))(na, ni));
                }
                for (Index j = 0; j < l.o; ++j) {
                    for (Index b = 0; b < l.v; ++b) {
                        const auto [sj, nj] = l.hole_at(j);
                        const auto [sb, nb] = l.particle_at(b);
                        if (si == sj && sa == si && sb == si) {
                            const Spin s = spin_of(Index(si));
                            two(i, j, a, b) = taken(t.doubles(s, s)(na, nb, ni, nj));
                        } else if (si != sj && sa == si && sb == sj) {
                            two(i, j, a, b) =
                                taken(si == 0 ? d(na, nb, ni, nj) : d(nb, na, nj, ni));
                        } else if (si != sj && sa == sj && sb == si) {
                            two(i, j, a, b) =
                                taken(R(-(si == 0 ? d(nb, na, ni, nj) : d(na, nb, nj, ni))));
                        }
                    }
                }
            }
        }
    }
};

// The sums of the magnitudes. They have no cancellation, so that binary64 gives them for
// every scalar type.
struct Budgets {
    DenseTriples<Real64> parts;
    Real64 connected = 0, singles = 0, fock = 0; // of the terms of the energies
};
template <RealScalar R>
Budgets magnitudes(const SpinList& l, const ReferenceSpace<R>& space, const Amplitudes<R>& t,
                   const Integrals<Real64>& g) {
    const DenseAmplitudes<Real64> x(l, t, true);
    const Index o = l.o, v = l.v;
    Budgets r{DenseTriples<Real64>(l)};
    Table<Real64> f({o, v}), e({o + v});
    for (Index p = 0; p < o + v; ++p) {
        const auto [s, number] = l.all[static_cast<std::size_t>(p)];
        const auto& c = space.spin(spin_of(Index(s)));
        const Index occupied = c.counts().occupied;
        e(p) = math::convert<Real64>(c.energies(p < o ? number : occupied + number));
        for (Index a = 0; p < o && a < v; ++a) {
            const auto [sa, na] = l.particle_at(a);
            if (sa == s) {
                f(p, a) = math::abs(math::convert<Real64>(c.fock(number, occupied + na)));
            }
        }
    }
    // t3 and y for all orders.
    Table<Real64> t3({o, o, o, v, v, v}), q3({o, o, o, v, v, v}), y3({o, o, o, v, v, v});
    constexpr std::array<std::array<std::size_t, 3>, 6> orders{
        {{0, 1, 2}, {1, 0, 2}, {0, 2, 1}, {2, 0, 1}, {1, 2, 0}, {2, 1, 0}}};
    const auto spins_of = [&](const std::array<Index, 3>& p, bool holes) -> std::size_t {
        std::size_t sum = 0;
        for (const Index i : p) {
            sum += holes ? l.hole_at(i).spin : l.particle_at(i).spin;
        }
        return sum;
    };
    for (Index i = 0; i < o; ++i) {
        for (Index j = 0; j < i; ++j) {
            for (Index k = 0; k < j; ++k) {
                for (Index a = 0; a < v; ++a) {
                    for (Index b = 0; b < a; ++b) {
                        for (Index c = 0; c < b; ++c) {
                            const std::array<Index, 3> h{i, j, k}, p{a, b, c};
                            if (spins_of(h, true) != spins_of(p, false)) {
                                continue;
                            }
                            Real64 w = 0, us = 0, uf = 0;
                            for (std::size_t m = 0; m < 3; ++m) {
                                for (std::size_t n = 0; n < 3; ++n) {
                                    const Index hi = h[m], hj = h[(m + 1) % 3], hk = h[(m + 2) % 3];
                                    const Index pa = p[n], pb = p[(n + 1) % 3], pc = p[(n + 2) % 3];
                                    for (Index d = 0; d < v; ++d) {
                                        w += x.two(hj, hk, pa, d) * g(o + pb, o + pc, o + d, hi);
                                    }
                                    for (Index m2 = 0; m2 < o; ++m2) {
                                        w += x.two(hi, m2, pb, pc) * g(m2, o + pa, hj, hk);
                                    }
                                    us += x.one(hi, pa) * g(o + pb, o + pc, hj, hk);
                                    uf += f(hi, pa) * x.two(hj, hk, pb, pc);
                                }
                            }
                            const Real64 d =
                                math::abs(e(i) + e(j) + e(k) - e(o + a) - e(o + b) - e(o + c));
                            r.connected += w * w / d;
                            r.singles += w * us / d;
                            r.fock += w * uf / d;
                            const Real64 both = w + us + uf;
                            for (const auto& m : orders) {
                                for (const auto& n : orders) {
                                    const Index hi = h[m[0]], hj = h[m[1]], hk = h[m[2]];
                                    const Index pa = p[n[0]], pb = p[n[1]], pc = p[n[2]];
                                    t3(hi, hj, hk, pa, pb, pc) = w / d;
                                    q3(hi, hj, hk, pa, pb, pc) = both / d;
                                    y3(hi, hj, hk, pa, pb, pc) = (w + both) / d;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    auto& s = r.parts;
    for (Index i = 0; i < o; ++i) {
        for (Index a = 0; a < v; ++a) {
            for (Index j = 0; j < o; ++j) {
                for (Index k = 0; k < o; ++k) {
                    for (Index b = 0; b < v; ++b) {
                        for (Index c = 0; c < v; ++c) {
                            const Real64 y = y3(i, j, k, a, b, c), now = t3(i, j, k, a, b, c);
                            if (y == 0) {
                                continue;
                            }
                            s.s1(i, a) += now * g(o + b, o + c, j, k) / 4;
                            s.mixed(i, a) += now * x.two(j, k, b, c) / 8;
                            s.s2(i, j, a, b) += f(k, c) * now;
                            s.ijab(i, j, a, b) += x.one(k, c) * now / 2;
                            for (Index d = 0; d < v; ++d) {
                                s.particles(a, d) += (q3(i, j, k, a, b, c) * t3(i, j, k, d, b, c) +
                                                      q3(i, j, k, d, b, c) * now) /
                                                     24;
                                // y(i j k, a b c), the integral <b c||d k>
                                const Real64 one = y * g(o + b, o + c, o + d, k) / 2;
                                s.s2(i, j, a, d) += one;
                                s.s2(i, j, d, a) += one;
                                s.abci(a, b, d, i) += y3(i, j, k, a, b, c) * x.two(j, k, d, c) / 4;
                            }
                            for (Index m = 0; m < o; ++m) {
                                s.holes(i, m) += (q3(i, j, k, a, b, c) * t3(m, j, k, a, b, c) +
                                                  q3(m, j, k, a, b, c) * now) /
                                                 24;
                                // y(i j k, a b c), the integral <m c||j k>
                                const Real64 one = y * g(m, o + c, j, k) / 2;
                                s.s2(i, m, a, b) += one;
                                s.s2(m, i, a, b) += one;
                                s.ijka(i, j, m, a) += y3(i, j, k, a, b, c) * x.two(m, k, b, c) / 4;
                            }
                        }
                    }
                }
            }
        }
    }
    return r;
}

// Theta of CCG-EQ-004 from the three blocks: action(mu, P, Q, S, T, Gamma) for all images.
// `row(mu, P, Q, S, T)` is <mu Q||S T>.
template <RealScalar V, typename Row>
Table<V> theta_of(const SpinList& l, const DenseTriples<V>& x, Index rows, Row&& row) {
    const Index o = l.o, v = l.v;
    Table<V> theta({rows, o + v});
    const auto add = [&](Index p, Index q, Index s, Index t, const V& gamma, bool twice) {
        if (gamma == V(0)) {
            return;
        }
        // The exchange of S and T gives the same product once more.
        for (Index mu = 0; mu < rows; ++mu) {
            const V one = gamma * row(mu, p, q, s, t);
            theta(mu, p) += twice ? V(one + one) : one;
        }
    };
    for (Index a = 0; a < v; ++a) {
        for (Index b = 0; b < v; ++b) {
            for (Index c = 0; c < v; ++c) {
                for (Index i = 0; i < o; ++i) {
                    const V& y = x.abci(a, b, c, i); // (AB|CI), antisymmetric in A, B
                    add(o + a, o + b, o + c, i, y, true);
                    add(o + c, i, o + a, o + b, y, false);
                    add(i, o + c, o + b, o + a, y, false);
                }
            }
        }
    }
    for (Index i = 0; i < o; ++i) {
        for (Index j = 0; j < o; ++j) {
            for (Index a = 0; a < v; ++a) {
                for (Index k = 0; k < o; ++k) {
                    const V& y = x.ijka(i, j, k, a);
                    add(i, j, k, o + a, y, true);
                    add(k, o + a, i, j, y, false);
                    add(o + a, k, j, i, y, false);
                }
                for (Index b = 0; b < v; ++b) {
                    const V& z = x.ijab(i, j, a, b);
                    add(i, j, o + a, o + b, z, false);
                    add(o + a, o + b, i, j, z, false);
                }
            }
        }
    }
    return theta;
}

// Values or magnitudes over spin orbitals as the blocks of the library.
template <RealScalar V>
TriplesBlocks<V> blocks_of(const SpinList& l, const std::array<OrbitalCounts, 2>& c,
                           const DenseTriples<V>& x, const Table<V>& theta, Index n) {
    TriplesBlocks<V> r{Amplitudes<V>(c[0], c[1]),
                       {},
                       {},
                       TriplesWeights<V>(WeightStorage::full, false, c[0], c[1])};
    for (std::size_t s = 0; s < 2; ++s) {
        const Index m = c[s].occupied + c[s].virtuals;
        r.density.emplace_back(m, m);
        r.theta.emplace_back(n, m);
    }
    const auto at = [&](Index p) -> std::pair<std::size_t, Index> {
        const auto [s, number] = l.all[static_cast<std::size_t>(p)];
        return {s, p < l.o ? number : c[s].occupied + number};
    };
    const auto pair_density = [&](Index p, Index q, const V& value) {
        const auto [s, m] = at(p);
        const auto [u, k] = at(q);
        if (s == u) {
            r.density[s](m, k) = r.density[s](k, m) = value;
        }
    };
    for (Index p = 0; p < l.o + l.v; ++p) {
        const auto [s, m] = at(p);
        for (Index mu = 0; mu < n; ++mu) {
            r.theta[s](mu, m) = theta(mu, p);
        }
    }
    const auto set = [](std::span<V> to, Index place, const V& value) {
        if (!to.empty()) {
            to[static_cast<std::size_t>(place)] = value;
        }
    };
    for (Index i = 0; i < l.o; ++i) {
        const auto [si, ni] = l.hole_at(i);
        const Spin s = spin_of(Index(si));
        for (Index j = 0; j < l.o; ++j) {
            pair_density(i, j, x.holes(i, j));
        }
        for (Index a = 0; a < l.v; ++a) {
            const auto [sa, na] = l.particle_at(a);
            pair_density(i, l.o + a, x.mixed(i, a));
            if (sa == si) {
                r.source.singles(s)(na, ni) = x.s1(i, a);
            }
            for (Index b = 0; b < l.v; ++b) {
                if (i == 0) {
                    pair_density(l.o + a, l.o + b, x.particles(a, b));
                }
                const auto [sb, nb] = l.particle_at(b);
                for (Index j = 0; j < l.o; ++j) {
                    const auto [sj, nj] = l.hole_at(j);
                    const Spin u = spin_of(Index(sj));
                    if (sa == si && sb == sj && si <= sj) {
                        r.source.doubles(s, u)(na, nb, ni, nj) = x.s2(i, j, a, b);
                        // K(i, a, j, b)
                        const Index oi = c[si].occupied, x1 = oi * c[si].virtuals;
                        set(r.weights.k(s, u), ni + oi * na + x1 * (nj + c[sj].occupied * nb),
                            x.ijab(i, j, a, b));
                    }
                    // H(l, j, k, a) = 2 Gamma(j k, l a) as (j, i, a) with l below.
                    for (Index m = 0; m < l.o; ++m) {
                        const auto [sm, nm] = l.hole_at(m);
                        if (sm == sj && sa == si && b == 0) {
                            const Index n1 = c[sj].occupied;
                            set(r.weights.h(u, s), nm + n1 * (nj + n1 * (ni + c[si].occupied * na)),
                                V(2) * x.ijka(j, i, m, a));
                        }
                    }
                }
                // G(b, d, a, i) = 2 Gamma(b a, d i)
                for (Index d = 0; d < l.v; ++d) {
                    const auto [sd, nd] = l.particle_at(d);
                    if (sd == sb && sa == si) {
                        const Index v1 = c[sb].virtuals;
                        set(r.weights.g(spin_of(Index(sb)), s),
                            nb + v1 * (nd + v1 * (na + c[sa].virtuals * ni)),
                            V(2) * x.abci(b, a, d, i));
                    }
                }
            }
        }
    }
    return r;
}

// The magnitudes of one space in spin blocks, as the library stores its results.
template <RealScalar R> struct Magnitudes {
    SpinList list;
    Integrals<Real64> integrals;
    Budgets sums;
    TriplesBlocks<Real64> blocks;
    Magnitudes(const ReferenceSpace<R>& space, std::span<const R> eri, const Amplitudes<R>& t)
        : list({t.counts(alpha), t.counts(beta)}), integrals(list, space, eri, true),
          sums(magnitudes(list, space, t, integrals)),
          blocks(blocks_of(list, {t.counts(alpha), t.counts(beta)}, sums.parts,
                           theta_of(list, sums.parts, integrals.functions(),
                                    [this](Index mu, Index p, Index q, Index s, Index u) {
                                        return integrals.row(mu, p, q, s, u);
                                    }),
                           integrals.functions())) {}
    Magnitudes(const Magnitudes&) = delete;
    Magnitudes& operator=(const Magnitudes&) = delete;
};

// The blocks of the library, full weights included, over spin orbitals.
template <RealScalar R> DenseTriples<R> dense_of(const SpinList& l, const TriplesDerivative<R>& x) {
    DenseTriples<R> r(l);
    const DenseAmplitudes<R> source(l, x.source, false);
    r.s1 = source.one;
    r.s2 = source.two;
    std::array<OrbitalCounts, 2> c{x.weights.counts(alpha), x.weights.counts(beta)};
    const auto get = [](std::span<const R> from, Index place) -> R {
        return from.empty() ? R(0) : from[static_cast<std::size_t>(place)];
    };
    const R half = R(1) / R(2);
    // G(b, d, c, i) and so on, zero unless the spins of both pairs agree.
    using Orbital = SpinList::Orbital;
    const auto g = [&](const Orbital& b, const Orbital& d, const Orbital& e,
                       const Orbital& i) -> R {
        const Index v = c[b.spin].virtuals;
        return b.spin != d.spin || e.spin != i.spin
                   ? R(0)
                   : get(x.weights.g(spin_of(Index(b.spin)), spin_of(Index(e.spin))),
                         b.number +
                             v * (d.number + v * (e.number + c[e.spin].virtuals * i.number)));
    };
    const auto h = [&](const Orbital& m, const Orbital& j, const Orbital& k,
                       const Orbital& a) -> R {
        const Index o = c[m.spin].occupied;
        return m.spin != j.spin || k.spin != a.spin
                   ? R(0)
                   : get(x.weights.h(spin_of(Index(m.spin)), spin_of(Index(k.spin))),
                         m.number +
                             o * (j.number + o * (k.number + c[k.spin].occupied * a.number)));
    };
    const auto k = [&](const Orbital& j, const Orbital& b, const Orbital& m,
                       const Orbital& e) -> R {
        if (j.spin != b.spin || m.spin != e.spin) {
            return R(0);
        }
        const bool turned = j.spin > m.spin;
        const Orbital &j1 = turned ? m : j, &b1 = turned ? e : b, &m1 = turned ? j : m,
                      &e1 = turned ? b : e;
        const Index o = c[j1.spin].occupied, n = o * c[j1.spin].virtuals;
        return get(x.weights.k(spin_of(Index(j1.spin)), spin_of(Index(m1.spin))),
                   j1.number + o * b1.number + n * (m1.number + c[m1.spin].occupied * e1.number));
    };
    const auto density = [&](Index p, Index q) -> R {
        const auto [s, m] = l.all[static_cast<std::size_t>(p)];
        const auto [u, n] = l.all[static_cast<std::size_t>(q)];
        const Index o = c[s].occupied;
        return s == u ? x.density[s](p < l.o ? m : o + m, q < l.o ? n : o + n) : R(0);
    };
    for (Index i = 0; i < l.o; ++i) {
        const Orbital& oi = l.hole_at(i);
        for (Index j = 0; j < l.o; ++j) {
            const Orbital& oj = l.hole_at(j);
            r.holes(i, j) = density(i, j);
            for (Index a = 0; a < l.v; ++a) {
                const Orbital& pa = l.particle_at(a);
                for (Index m = 0; m < l.o; ++m) {
                    const Orbital& om = l.hole_at(m);
                    r.ijka(i, j, m, a) =
                        half * (oi.spin == om.spin ? h(om, oi, oj, pa) : R(-h(om, oj, oi, pa)));
                }
                for (Index b = 0; b < l.v; ++b) {
                    const Orbital& pb = l.particle_at(b);
                    r.ijab(i, j, a, b) =
                        oi.spin == pa.spin ? k(oi, pa, oj, pb) : R(-k(oi, pb, oj, pa));
                }
            }
        }
        for (Index a = 0; a < l.v; ++a) {
            const Orbital& pa = l.particle_at(a);
            r.mixed(i, a) = density(i, l.o + a);
            for (Index b = 0; b < l.v; ++b) {
                const Orbital& pb = l.particle_at(b);
                r.particles(a, b) = density(l.o + a, l.o + b);
                for (Index d = 0; d < l.v; ++d) {
                    const Orbital& pd = l.particle_at(d);
                    r.abci(a, b, d, i) =
                        half * (pa.spin == pd.spin ? g(pa, pd, pb, oi) : R(-g(pb, pd, pa, oi)));
                }
            }
        }
    }
    return r;
}

// The sums over the spins that the closed shell stores, CCG-EQ-057 and CCG-EQ-058.
template <RealScalar V> TriplesBlocks<V> spin_sum(const TriplesBlocks<V>& x) {
    const OrbitalCounts c = x.source.counts(alpha);
    TriplesBlocks<V> r{reduced(x.source), {}, {}, {}};
    const auto twice = [](const linalg::Matrix<V>& m) {
        linalg::Matrix<V> y = m.clone();
        for (Index k = 0; k < y.rows() * y.columns(); ++k) {
            y.data()[k] *= V(2);
        }
        return y;
    };
    r.density.push_back(twice(x.density[0]));
    r.theta.push_back(twice(x.theta[0]));
    r.weights = TriplesWeights<V>(WeightStorage::full, true, c, c);
    const auto add = [](std::span<V> to, std::span<const V> one, std::span<const V> two) {
        for (std::size_t k = 0; k < to.size(); ++k) {
            to[k] = V(2) * V((one.empty() ? V(0) : one[k]) + two[k]);
        }
    };
    add(r.weights.g(alpha, beta), x.weights.g(alpha, alpha), x.weights.g(alpha, beta));
    add(r.weights.h(alpha, beta), x.weights.h(alpha, alpha), x.weights.h(alpha, beta));
    add(r.weights.k(alpha, beta), x.weights.k(alpha, alpha), x.weights.k(alpha, beta));
    return r;
}

// The means that averaged storage holds.
template <RealScalar V> TriplesWeights<V> averaged(const TriplesWeights<V>& x) {
    TriplesWeights<V> r(WeightStorage::averaged, x.closed_shell(), x.counts(alpha), x.counts(beta));
    const auto fill = [](std::span<V> to, std::span<const V> from, Index n) -> void {
        const Index unique = n * (n + 1) / 2;
        for (Index layer = 0; unique > 0 && layer < std::ssize(to) / unique; ++layer) {
            const auto at = [&](Index p, Index q) -> V {
                return from[static_cast<std::size_t>(p + n * (q + n * layer))];
            };
            for (Index q = 0; q < n; ++q) {
                for (Index p = q; p < n; ++p) {
                    to[static_cast<std::size_t>(TriplesWeights<V>::pair(p, q, n) +
                                                unique * layer)] = V(at(p, q) + at(q, p)) / V(2);
                }
            }
        }
    };
    for (const Spin s : {alpha, beta}) {
        for (const Spin u : {alpha, beta}) {
            fill(r.g(s, u), x.g(s, u), x.counts(s).virtuals);
            fill(r.h(s, u), x.h(s, u), x.counts(s).occupied);
            if (s == u || s == alpha) {
                std::ranges::copy(x.k(s, u), r.k(s, u).begin());
            }
        }
    }
    return r;
}

// action(what, x, y, budget) for every element that the library stores.
template <RealScalar R, typename Action>
void each_element(const Amplitudes<R>& source, const std::vector<linalg::Matrix<R>>& density,
                  const std::vector<linalg::Matrix<R>>& theta, const TriplesWeights<R>& weights,
                  const TriplesBlocks<R>& wanted, const TriplesBlocks<Real64>& budget,
                  Action&& action) {
    const auto spans = [&](const std::string& what, const auto& x, const auto& y, const auto& z) {
        check(x.size() == y.size() && x.size() == z.size(), what + ": size");
        for (std::size_t k = 0; k < x.size(); ++k) {
            action(what, x[k], y[k], z[k]);
        }
    };
    const auto of_matrix =
        [](const auto& m) -> std::span<const std::remove_cvref_t<decltype(*m.data())>> {
        return {m.data(), static_cast<std::size_t>(m.rows() * m.columns())};
    };
    const auto of_tensor =
        [](const auto& m) -> std::span<const std::remove_cvref_t<decltype(*m.data())>> {
        return {m.data(), static_cast<std::size_t>(m.size())};
    };
    const bool closed = source.closed_shell();
    check(density.size() == wanted.density.size() && theta.size() == wanted.theta.size(),
          "number of sets");
    for (std::size_t s = 0; s < density.size(); ++s) {
        const Spin spin = spin_of(Index(s));
        spans("source, singles", of_matrix(source.singles(spin)),
              of_matrix(wanted.source.singles(spin)), of_matrix(budget.source.singles(spin)));
        spans("density", of_matrix(density[s]), of_matrix(wanted.density[s]),
              of_matrix(budget.density[s]));
        spans("Theta", of_matrix(theta[s]), of_matrix(wanted.theta[s]), of_matrix(budget.theta[s]));
    }
    for (const Spin s : {alpha, beta}) {
        for (const Spin u : {alpha, beta}) {
            if (closed && !(s == alpha && u == beta)) {
                continue;
            }
            spans("G", weights.g(s, u), wanted.weights.g(s, u), budget.weights.g(s, u));
            spans("H", weights.h(s, u), wanted.weights.h(s, u), budget.weights.h(s, u));
            if (s == u || s == alpha) {
                spans("K", weights.k(s, u), wanted.weights.k(s, u), budget.weights.k(s, u));
                spans("source, doubles", of_tensor(source.doubles(s, u)),
                      of_tensor(wanted.source.doubles(s, u)),
                      of_tensor(budget.source.doubles(s, u)));
            }
        }
    }
}

} // namespace mahoqc::cc::test

#endif
