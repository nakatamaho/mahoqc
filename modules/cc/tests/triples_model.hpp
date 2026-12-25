#ifndef MAHOQC_CC_TESTS_TRIPLES_MODEL_HPP
#define MAHOQC_CC_TESTS_TRIPLES_MODEL_HPP

// What the tests of the triples share: the numerators as tables, the energy made
// from them by plain sums, and the equations CC-EQ-030.

#include "../src/triples.hpp"
#include "closed_model.hpp"
#include "solver_model.hpp"

namespace mahoqc::cc::test {

using cc::detail::TripleNumerators, cc::detail::TriplesParts;

// A triple: the spins of i, j, k, then i, j, k, a, b, c counted from zero among the
// active holes and the particles of their spin.
using Triple = std::array<Index, 9>;

template <typename Scalar> struct Numerator {
    Scalar connected{}, singles{}, fock{};
    Scalar all() const { return Scalar(connected + singles) + fock; }
};
// In spin blocks the unique triples; in the closed shell all orders of the pairs of
// a hole and its particle, with spins zero.
template <typename Scalar> using Numerators = std::map<Triple, Numerator<Scalar>>;

template <typename Scalar> struct Evaluated {
    TriplesParts<Scalar> energy;
    Numerators<Scalar> all;
    Index hole_triples = 0;
};

// With `exact` data no sum rounds, and equal elements are equal.
template <typename Scalar>
Evaluated<Scalar> evaluated(const ReferenceSpace<Scalar>& space,
                            const ContractionBackend<Scalar>& backend, const Amplitudes<Scalar>& t,
                            bool exact = true) {
    Evaluated<Scalar> r;
    const auto observe = [&](const TripleNumerators<Scalar>& x) -> void {
        ++r.hole_triples;
        const Index s = x.repeated == beta, u = x.last == beta;
        const auto [n0, n1, n2] = x.particles;
        const bool equal_spins = !space.closed_shell && s == u;
        const auto at = [&](Index a, Index b, Index c) -> Numerator<Scalar> {
            const auto e = static_cast<std::size_t>(a + n0 * (b + n1 * c));
            return {x.connected[e], x.singles_part[e], x.fock_part[e]};
        };
        for (Index c = 0; c < n2; ++c) {
            for (Index b = 0; b < n1; ++b) {
                for (Index a = 0; a < n0; ++a) {
                    const Numerator<Scalar> now = at(a, b, c);
                    if (space.closed_shell) {
                        const std::array<std::array<Index, 2>, 3> pairs{
                            {{x.holes[0], a}, {x.holes[1], b}, {x.holes[2], c}}};
                        for (const auto& [p, q, k] : {std::array<std::size_t, 3>{0, 1, 2},
                                                      {1, 2, 0},
                                                      {2, 0, 1},
                                                      {1, 0, 2},
                                                      {0, 2, 1},
                                                      {2, 1, 0}}) {
                            const Triple key{0,           0,           0,
                                             pairs[p][0], pairs[q][0], pairs[k][0],
                                             pairs[p][1], pairs[q][1], pairs[k][1]};
                            const auto [old, made] = r.all.emplace(key, now);
                            check(made || !exact ||
                                      (old->second.connected == now.connected &&
                                       old->second.singles == now.singles &&
                                       old->second.fock == now.fock),
                                  "numerators: a pair of equal holes is not symmetric");
                        }
                        continue;
                    }
                    // Antisymmetry of the elements that are not kept.
                    const auto opposite = [&](const Numerator<Scalar>& y) -> bool {
                        const Scalar zero(0);
                        return now.connected + y.connected == zero &&
                               now.singles + y.singles == zero && now.fock + y.fock == zero;
                    };
                    check(!exact ||
                              (opposite(at(b, a, c)) && (!equal_spins || opposite(at(a, c, b)))),
                          "numerators: not antisymmetric");
                    if (a < b && (!equal_spins || b < c)) {
                        const Triple key{s, s, u, x.holes[0], x.holes[1], x.holes[2], a, b, c};
                        check(r.all.emplace(key, now).second, "numerators: a triple twice");
                    }
                }
            }
        }
    };
    r.energy = cc::detail::evaluate_triples<Scalar>(space, backend, t,
                                                    std::numeric_limits<Index>::max(), observe);
    return r;
}

// The numerators of CC-EQ-028 by direct sums over spin orbitals.
template <typename Scalar> Numerators<Scalar> definition_of(const Problem<Scalar>& p) {
    Amplitudes<Scalar> doubles(p.t.counts(alpha), p.t.counts(beta));
    for (const auto& [s, u] :
         {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
        const auto& d = p.t.doubles(s, u);
        std::copy_n(d.data(), d.size(), doubles.doubles(s, u).data());
    }
    const SpinOrbitals<Scalar> plain(p.orbitals, p.h, p.w, doubles, false),
        singles = p.definition();
    Numerators<Scalar> all;
    for (std::size_t s = 0; s < 2; ++s) {
        for (const std::size_t u : {s, 1 - s}) {
            const auto [o, v] = p.t.counts(spin_of(Index(s)));
            const auto [last, w] = p.t.counts(spin_of(Index(u)));
            const auto hole_at = [&](std::size_t x, Index i) -> Index {
                return plain.place(x, true, p.orbitals.frozen[x] + i);
            };
            const auto particle_at = [&](std::size_t x, Index a) -> Index {
                return plain.place(x, false, p.orbitals.occupied[x] + a);
            };
            for (Index i = 0; i < o; ++i) {
                for (Index j = i + 1; j < o; ++j) {
                    for (Index k = s == u ? j + 1 : 0; k < last; ++k) {
                        for (Index a = 0; a < v; ++a) {
                            for (Index b = a + 1; b < v; ++b) {
                                for (Index c = s == u ? b + 1 : 0; c < w; ++c) {
                                    const auto x = plain.numerator(
                                        singles, {hole_at(s, i), hole_at(s, j), hole_at(u, k)},
                                        {particle_at(s, a), particle_at(s, b), particle_at(u, c)});
                                    all[{Index(s), Index(s), Index(u), i, j, k, a, b, c}] = {
                                        x.connected, x.singles, x.fock};
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    return all;
}

template <typename Scalar>
void identical(const Numerators<Scalar>& a, const Numerators<Scalar>& b, const std::string& what) {
    check(a.size() == b.size(), what + ": " + std::to_string(a.size()) + " triples instead of " +
                                    std::to_string(b.size()));
    for (const auto& [key, x] : a) {
        const auto y = b.find(key);
        check(y != b.end(), what + ": another triple");
        std::string at = ", triple";
        for (const Index k : key) {
            at += ' ' + std::to_string(k);
        }
        check(x.connected == y->second.connected, what + ": W" + at);
        check(x.singles == y->second.singles, what + ": t1 V" + at);
        check(x.fock == y->second.fock, what + ": f T2" + at);
    }
}

// E(T), its three parts and the sum of the sizes of the terms.
template <RealScalar R> struct Energy {
    R total{}, connected{}, singles{}, fock{}, size{};
};
template <typename Scalar>
typename scalar_traits<Scalar>::real_type real_product(const Scalar& x,
                                                       const Scalar& y) { // Re x* y
    if constexpr (scalar_traits<Scalar>::is_complex) {
        using R = typename scalar_traits<Scalar>::real_type;
        return R(x.real() * y.real() + x.imag() * y.imag());
    } else {
        return Scalar(x * y);
    }
}
template <typename Scalar>
typename scalar_traits<Scalar>::real_type size_in(const Scalar& x) { // |re| + |im|
    using R = typename scalar_traits<Scalar>::real_type;
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return R(math::abs(x.real()) + math::abs(x.imag()));
    } else {
        return R(math::abs(x));
    }
}
template <typename Scalar>
typename scalar_traits<Scalar>::real_type denominator_of(const ReferenceSpace<Scalar>& space,
                                                         const Triple& key) {
    using R = typename scalar_traits<Scalar>::real_type;
    R d(0);
    for (std::size_t p = 0; p < 3; ++p) {
        const auto& c = space.spin(spin_of(key[p]));
        d += c.energies(key[3 + p]) - c.energies(c.counts().occupied + key[6 + p]);
    }
    return d;
}
// CC-EQ-029 over the unique triples of spin blocks, by plain sums.
template <typename Scalar>
Energy<typename scalar_traits<Scalar>::real_type> energy_of(const Numerators<Scalar>& all,
                                                            const ReferenceSpace<Scalar>& space) {
    using R = typename scalar_traits<Scalar>::real_type;
    Energy<R> e;
    for (const auto& [key, x] : all) {
        const R d = denominator_of(space, key);
        e.connected += real_product(x.connected, x.connected) / d;
        e.singles += real_product(x.connected, x.singles) / d;
        e.fock += real_product(x.connected, x.fock) / d;
        e.size += size_in(x.connected) *
                  R(size_in(x.connected) + size_in(x.singles) + size_in(x.fock)) / R(math::abs(d));
    }
    e.total = e.connected + e.singles + e.fock;
    return e;
}

// CC-EQ-030: the triples from their linear equations with the whole occupied and
// virtual blocks of f, for the numerators given; then CC-EQ-029 with them. Gaussian
// elimination over the unique triples.
template <typename Scalar>
Energy<typename scalar_traits<Scalar>::real_type>
reference_energy_of(const Numerators<Scalar>& all, const ReferenceSpace<Scalar>& space) {
    using R = typename scalar_traits<Scalar>::real_type;
    std::vector<Triple> keys;
    std::map<Triple, Index> places;
    for (const auto& [key, x] : all) {
        places[key] = std::ssize(keys);
        keys.push_back(key);
    }
    const Index n = std::ssize(keys);
    linalg::Matrix<Scalar> m(n, n + 1);
    for (Index row = 0; row < n; ++row) {
        const Triple& key = keys[static_cast<std::size_t>(row)];
        m(row, n) = all.at(key).connected;
        const auto add = [&](Triple other, const Scalar& factor) {
            // Into the order of the unique triples, with the sign.
            Scalar x = factor;
            for (const std::size_t from : {std::size_t{3}, std::size_t{6}}) {
                for (const std::size_t p : {0U, 1U, 0U}) {
                    if (other[p] == other[p + 1]) {
                        if (other[from + p] == other[from + p + 1]) {
                            return;
                        }
                        if (other[from + p] > other[from + p + 1]) {
                            std::swap(other[from + p], other[from + p + 1]);
                            x = -x;
                        }
                    }
                }
            }
            m(row, places.at(other)) += x;
        };
        for (std::size_t p = 0; p < 3; ++p) {
            const auto& c = space.spin(spin_of(key[p]));
            const auto [o, v] = c.counts();
            for (Index l = 0; l < o; ++l) {
                Triple other = key;
                other[3 + p] = l;
                add(other, c.fock(l, key[3 + p]));
            }
            for (Index d = 0; d < v; ++d) {
                Triple other = key;
                other[6 + p] = d;
                add(other, -c.fock(o + key[6 + p], o + d));
            }
        }
    }
    for (Index k = 0; k < n; ++k) {
        Index pivot = k;
        for (Index i = k + 1; i < n; ++i) {
            pivot = size_in(m(i, k)) > size_in(m(pivot, k)) ? i : pivot;
        }
        check(size_in(m(pivot, k)) > R(0), "CC-EQ-030: singular");
        for (Index j = k; j <= n; ++j) {
            std::swap(m(k, j), m(pivot, j));
        }
        for (Index i = 0; i < n; ++i) {
            if (i != k && m(i, k) != Scalar(0)) {
                const Scalar f = m(i, k) / m(k, k);
                for (Index j = k; j <= n; ++j) {
                    m(i, j) -= f * m(k, j);
                }
            }
        }
    }
    Energy<R> e;
    for (Index k = 0; k < n; ++k) {
        const Scalar t = m(k, n) / m(k, k);
        const Numerator<Scalar>& x = all.at(keys[static_cast<std::size_t>(k)]);
        e.connected += real_product(x.connected, t);
        e.singles += real_product(x.singles, t);
        e.fock += real_product(x.fock, t);
        e.size += size_in(x.all()) * size_in(t);
    }
    e.total = e.connected + e.singles + e.fock;
    return e;
}

// The largest difference of the total and the three parts, in units of e size.
template <typename Scalar, RealScalar R>
R deviation(const TriplesParts<Scalar>& a, const Energy<R>& b) {
    R most(0);
    for (const auto& [x, y] : {std::pair{a.correction, b.total},
                               {a.connected, b.connected},
                               {a.singles, b.singles},
                               {a.fock, b.fock}}) {
        most = math::max(most, R(math::abs(R(x - y))));
    }
    return b.size == R(0) ? most : R(most / R(scalar_traits<R>::epsilon() * b.size));
}

} // namespace mahoqc::cc::test

#endif
