#ifndef MAHOQC_CC_TESTS_TRIPLES_GRADIENT_FIXTURE_HPP
#define MAHOQC_CC_TESTS_TRIPLES_GRADIENT_FIXTURE_HPP

// The records of tests/data/cc-gradient-fixture.txt that concern the triples. The format is
// described in tools/reference/cc-gradient-oracle.py.

#include "triples_sums.hpp"

namespace mahoqc::cc::test {

struct GradientCase {
    std::string name, method;
    Index functions = 0;
    std::array<Case::Space, 2> spaces;
    // The words before the number, as `t2 alpha beta 1 1 4 4`, and its decimal digits.
    std::map<std::string, std::string> records;

    std::array<OrbitalCounts, 2> active() const { return {spaces[0].active(), spaces[1].active()}; }
    // Zero without a record.
    template <RealScalar R> R get(const std::string& key) const {
        const auto found = records.find(key);
        return found == records.end() ? R(0) : parse_decimal<R>(found->second, DecimalSyntax::json);
    }
};

inline std::vector<GradientCase> read_gradient_fixture(const std::string& path) {
    std::ifstream file(path);
    check(file.good(), "fixture: cannot read " + path);
    std::vector<GradientCase> cases;
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        std::istringstream words(line);
        std::string kind;
        words >> kind;
        if (kind == "case") {
            cases.emplace_back();
            words >> cases.back().name >> cases.back().method;
            continue;
        }
        check(!cases.empty(), "fixture: a record outside a case");
        GradientCase& c = cases.back();
        if (kind == "functions") {
            words >> c.functions;
        } else if (kind == "space") {
            std::string spin;
            words >> spin;
            auto& s = c.spaces[spin == "beta" ? 1 : 0];
            words >> s.n >> s.occupied >> s.frozen;
        } else if (kind != "seed" && kind != "note" && kind != "end") {
            const std::size_t last = line.rfind(' ');
            check(last != std::string::npos &&
                      c.records.emplace(line.substr(0, last), line.substr(last + 1)).second,
                  "fixture: record " + line.substr(0, 40));
        }
    }
    return cases;
}

inline std::string key_of(std::string words, std::initializer_list<Index> numbers) {
    for (const Index k : numbers) {
        words += ' ' + std::to_string(k);
    }
    return words;
}
inline std::string name_of(std::size_t s) { return s == 0 ? "alpha" : "beta"; }

// The input of a case and what it says of the triples, in spin blocks; an rhf case has the
// spin beta of alpha.
template <RealScalar R> struct GradientInput {
    linalg::Matrix<R> h;
    std::vector<R> eri;
    ReferenceSpace<R> space;
    Amplitudes<R> t;
    TriplesBlocks<R> wanted;
    R energy;

    explicit GradientInput(const GradientCase& c)
        : h(c.functions, c.functions), t(c.active()[0], c.active()[1]),
          wanted{Amplitudes<R>(c.active()[0], c.active()[1]), {}, {}, {}},
          energy(c.get<R>("energy triples")) {
        const Index n = c.functions;
        eri.resize(static_cast<std::size_t>(n * n * n * n));
        const auto each_pair = [n](auto&& action) {
            for (Index p = 0; p < n; ++p) {
                for (Index q = 0; q <= p; ++q) {
                    action(p, q);
                }
            }
        };
        each_pair([&](Index p, Index q) {
            h(p, q) = h(q, p) = c.get<R>(key_of("h", {p, q}));
            each_pair([&](Index r, Index s) {
                const bool first = p > r || (p == r && q >= s);
                const R x =
                    c.get<R>(first ? key_of("eri", {p, q, r, s}) : key_of("eri", {r, s, p, q}));
                for (const auto& [a, b] : {std::pair{p, q}, std::pair{q, p}}) {
                    for (const auto& [d, e] : {std::pair{r, s}, std::pair{s, r}}) {
                        eri[static_cast<std::size_t>(a + n * (b + n * (d + n * e)))] = x;
                    }
                }
            });
        });
        const bool closed = c.method == "rhf";
        space.reference_energy = c.get<R>("reference");
        for (std::size_t s = 0; s < 2; ++s) {
            const std::string spin = closed ? "alpha" : name_of(s);
            const auto& of = c.spaces[s];
            auto& x = space.spins[s];
            const auto columns = [&](Index from, Index to) {
                linalg::Matrix<R> m(n, to - from);
                for (Index p = from; p < to; ++p) {
                    for (Index mu = 0; mu < n; ++mu) {
                        m(mu, p - from) = c.get<R>(key_of("orbital " + spin, {mu, p}));
                    }
                }
                return m;
            };
            x.occupied = columns(of.frozen, of.occupied);
            x.virtuals = columns(of.occupied, of.n);
            x.frozen_density = linalg::Matrix<R>(n, n);
            add_density(columns(0, of.frozen), x.frozen_density);
            const Index active = of.n - of.frozen;
            x.fock = linalg::Matrix<R>(active, active);
            x.energies = linalg::Vector<R>(active);
            for (Index p = 0; p < active; ++p) {
                for (Index q = 0; q <= p; ++q) {
                    x.fock(p, q) = x.fock(q, p) =
                        c.get<R>(key_of("fock " + spin, {of.frozen + q, of.frozen + p}));
                }
                x.energies(p) = x.fock(p, p);
            }
        }
        amplitudes(c, closed);
        records(c, closed);
    }

  private:
    // The key of a pair of equal or of unlike spins, alpha first.
    static std::string pair_name(std::size_t s, std::size_t u, bool closed) {
        return s == u ? (closed ? "alpha alpha" : name_of(s) + ' ' + name_of(s)) : "alpha beta";
    }
    void amplitudes(const GradientCase& c, bool closed) {
        for (std::size_t s = 0; s < 2; ++s) {
            const Spin spin = spin_of(Index(s));
            const auto& of = c.spaces[s];
            const auto [o, v] = of.active();
            for (Index i = 0; i < o; ++i) {
                for (Index a = 0; a < v; ++a) {
                    t.singles(spin)(a, i) = c.get<R>(key_of("t1 " + (closed ? "alpha" : name_of(s)),
                                                            {of.frozen + i, of.occupied + a}));
                }
            }
            for (std::size_t u = s; u < 2; ++u) {
                const auto& last = c.spaces[u];
                const auto [p, w] = last.active();
                auto& d = t.doubles(spin, spin_of(Index(u)));
                for (Index j = 0; j < p; ++j) {
                    for (Index i = 0; i < (s == u ? j : o); ++i) {
                        for (Index b = 0; b < w; ++b) {
                            for (Index a = 0; a < (s == u ? b : v); ++a) {
                                const R x = c.get<R>(key_of("t2 " + pair_name(s, u, closed),
                                                            {of.frozen + i, last.frozen + j,
                                                             of.occupied + a, last.occupied + b}));
                                d(a, b, i, j) = x;
                                if (s == u) {
                                    d(b, a, j, i) = x;
                                    d(b, a, i, j) = d(a, b, j, i) = R(-x);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    // The connected element Gamma(P Q, R S) of the triples for orbitals of the list.
    static R gamma(const GradientCase& c, bool closed, const SpinList& l, Index p, Index q, Index r,
                   Index s) {
        const auto orbital = [&](Index k) -> std::pair<std::size_t, Index> {
            const auto [spin, number] = l.all[static_cast<std::size_t>(k)];
            const auto& of = c.spaces[spin];
            return {spin, (k < l.o ? of.frozen : of.occupied) + number};
        };
        auto [sp, np] = orbital(p);
        auto [sq, nq] = orbital(q);
        auto [sr, nr] = orbital(r);
        auto [ss, ns] = orbital(s);
        if (sp + sq != sr + ss) {
            return R(0);
        }
        bool minus = false;
        const auto order = [&minus](std::size_t& s1, Index& n1, std::size_t& s2, Index& n2) {
            if (s1 > s2 || (s1 == s2 && n1 > n2)) {
                std::swap(s1, s2);
                std::swap(n1, n2);
                minus = !minus;
            }
        };
        order(sp, np, sq, nq);
        order(sr, nr, ss, ns);
        if (sp == sq && (np == nq || nr == ns)) {
            return R(0);
        }
        if (std::pair{np, nq} > std::pair{nr, ns}) {
            std::swap(np, nr);
            std::swap(nq, ns);
        }
        const R x =
            c.get<R>(key_of("connected triples " + pair_name(sp, sq, closed), {np, nq, nr, ns}));
        return minus ? R(-x) : x;
    }
    void records(const GradientCase& c, bool closed) {
        const auto counts = c.active();
        const SpinList l(counts);
        DenseTriples<R> x(l);
        Table<R> theta({c.functions, l.o + l.v});
        const auto place = [&](Index k) -> std::pair<std::size_t, Index> {
            const auto [spin, number] = l.all[static_cast<std::size_t>(k)];
            const auto& of = c.spaces[spin];
            return {spin, (k < l.o ? of.frozen : of.occupied) + number};
        };
        const auto density = [&](Index p, Index q) -> R {
            const auto [s, m] = place(p);
            const auto [u, n] = place(q);
            return s != u ? R(0)
                          : c.get<R>(key_of("correction triples " + (closed ? "alpha" : name_of(s)),
                                            {std::min(m, n), std::max(m, n)}));
        };
        for (Index p = 0; p < l.o + l.v; ++p) {
            const auto [s, m] = place(p);
            for (Index mu = 0; mu < c.functions; ++mu) {
                theta(mu, p) =
                    c.get<R>(key_of("theta triples " + (closed ? "alpha" : name_of(s)), {mu, m}));
            }
        }
        for (Index i = 0; i < l.o; ++i) {
            const auto [si, ni] = place(i);
            for (Index j = 0; j < l.o; ++j) {
                const auto [sj, nj] = place(j);
                x.holes(i, j) = density(i, j);
                for (Index a = 0; a < l.v; ++a) {
                    const auto [sa, na] = place(l.o + a);
                    for (Index k = 0; k < l.o; ++k) {
                        x.ijka(i, j, k, a) = gamma(c, closed, l, i, j, k, l.o + a);
                    }
                    for (Index b = 0; b < l.v; ++b) {
                        const auto [sb, nb] = place(l.o + b);
                        x.ijab(i, j, a, b) = gamma(c, closed, l, i, j, l.o + a, l.o + b);
                        if (si != sa || sj != sb || si > sj) {
                            continue;
                        }
                        const bool turn = si == sj && ni > nj, swap = si == sj && na > nb;
                        const R y = c.get<R>(key_of(
                            "source2 " + pair_name(si, sj, closed),
                            {turn ? nj : ni, turn ? ni : nj, swap ? nb : na, swap ? na : nb}));
                        x.s2(i, j, a, b) = turn != swap ? R(-y) : y;
                    }
                }
            }
            for (Index a = 0; a < l.v; ++a) {
                const auto [sa, na] = place(l.o + a);
                x.mixed(i, a) = density(i, l.o + a);
                if (si == sa) {
                    x.s1(i, a) =
                        c.get<R>(key_of("source1 " + (closed ? "alpha" : name_of(si)), {ni, na}));
                }
                for (Index b = 0; b < l.v; ++b) {
                    x.particles(a, b) = density(l.o + a, l.o + b);
                    for (Index d = 0; d < l.v; ++d) {
                        x.abci(a, b, d, i) = gamma(c, closed, l, l.o + a, l.o + b, l.o + d, i);
                    }
                }
            }
        }
        wanted = blocks_of(l, counts, x, theta, c.functions);
    }
};

} // namespace mahoqc::cc::test

#endif
