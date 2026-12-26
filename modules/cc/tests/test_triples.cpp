// The numerators and the energy of the triples in both forms against the exact
// fixture, the definition over spin orbitals and each other; additivity; the
// equations CC-EQ-030; the range of the sum; refusals; the public call. See
// docs/verification/cc.md, "Part E".
#include "triples_model.hpp"

#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using cc::detail::check_triples, cc::detail::evaluate_triples, cc::detail::Ranges,
    cc::detail::RangeSum, cc::detail::triples;

// At most three active holes per spin there, for the time of the tests.
template <RealScalar R> bool software_arithmetic() { return scalar_traits<R>::precision() > 53; }

template <RealScalar R> std::string text(const R& x) {
    return format_decimal(math::convert<Real64>(x));
}
template <typename Scalar> constexpr const char* kind() {
    return scalar_traits<Scalar>::is_complex ? "complex" : "real";
}

// The largest deviations that were seen, in units of epsilon times the sum of the
// sizes of the terms, against one limit per comparison. The limit counts roundings:
// a numerator has at most 2 (o + v) + 5 terms here, each with a few operations, and
// enters twice; the reference solution adds its elimination.
struct Seen {
    std::string what;
    Real64 limit, most = 0;
    template <RealScalar R> void operator()(const R& x, const std::string& at) {
        const Real64 y = math::convert<Real64>(x);
        most = std::max(most, y);
        check(y <= limit, what + ", " + at + ": off by " + text(x) + " units");
    }
    ~Seen() { std::cout << what << ": at most " << most << " of " << limit << " units\n"; }
};

// Levels with negative denominators in place of those of integers, so that the
// numerators, which contain no energies, can be seen for any data. No two are equal.
template <typename Scalar> void set_levels(ReferenceSpace<Scalar>& space) {
    using R = typename scalar_traits<Scalar>::real_type;
    for (std::size_t s = 0; s < (space.closed_shell ? 1U : 2U); ++s) {
        auto& c = space.spins[s];
        const Index o = c.counts().occupied;
        for (Index p = 0; p < c.energies.size(); ++p) {
            const R step = R(math::from_integer<R>(p) / R(8)), shift = R(R(int(s)) / R(16));
            c.energies(p) = p < o ? R(R(step - R(4)) + shift) : R(R(step + R(1)) - shift);
        }
    }
}
template <typename Scalar> bool diagonal(const ReferenceSpace<Scalar>& space) {
    for (const auto& c : space.spins) {
        const auto [o, v] = c.counts();
        for (Index p = 0; p < o + v; ++p) {
            for (Index q = 0; q < o + v; ++q) {
                if (p != q && (p < o) == (q < o) && c.fock(p, q) != Scalar(0)) {
                    return false;
                }
            }
        }
    }
    return true;
}
template <typename Scalar> bool negative_denominators(const ReferenceSpace<Scalar>& space) {
    for (const auto& c : space.spins) {
        const auto [o, v] = c.counts();
        for (Index i = 0; i < o; ++i) {
            for (Index a = 0; a < v; ++a) {
                if (!(c.energies(i) < c.energies(o + a))) {
                    return false;
                }
            }
        }
    }
    return true;
}

// The records of a case as numerators of the active orbitals.
template <typename Scalar>
void against_records(const Case& c, const Numerators<Scalar>& all, const std::string& what) {
    std::size_t nonzero_w = 0, nonzero_u = 0;
    for (const auto& [key, x] : all) {
        std::vector<Index> record(key.begin(), key.begin() + 3);
        for (std::size_t p = 3; p < 9; ++p) {
            const Case::Space& space = c.spaces[static_cast<std::size_t>(key[(p - 3) % 3])];
            record.push_back(key[p] + (p < 6 ? space.frozen : space.occupied));
        }
        const auto look = [&](const Case::Elements& from, const Scalar& y, std::size_t& count) {
            const auto found = from.find(record);
            const Scalar wanted = found == from.end() ? Scalar(0) : to<Scalar>(found->second);
            check(y == wanted, what + ": numerator");
            count += found != from.end();
        };
        look(c.w, x.connected, nonzero_w);
        look(c.u, Scalar(x.singles + x.fock), nonzero_u);
    }
    check(nonzero_w == c.w.size() && nonzero_u == c.u.size(), what + ": records without a triple");
}

template <typename Scalar> void fixture(const std::vector<Case>& cases) {
    using R = typename scalar_traits<Scalar>::real_type;
    Seen reference{std::string("fixture, CC-EQ-030, ") + kind<Scalar>(), 64},
        sum{std::string("fixture, energy, ") + kind<Scalar>(), 16};
    int with_triples = 0, solved = 0, energies = 0;
    for (const Case& c : cases) {
        if (c.complex != scalar_traits<Scalar>::is_complex) {
            continue;
        }
        const auto p = problem_of<Scalar>(c);
        const DenseBackend<Scalar> dense(p.h.view(), p.w);
        auto space = p.space(dense);
        const bool judged = diagonal(space) && negative_denominators(space);
        if (!negative_denominators(space)) {
            set_levels(space);
        }
        const auto r = evaluated(space, dense, p.t);
        against_records(c, r.all, c.name);
        const auto slices = dense.requests().hole_slice;
        check((slices > 0) == !r.all.empty(), c.name + ": slices");
        if constexpr (!scalar_traits<Scalar>::is_complex) {
            const AoBackend<Scalar> ao(p.h.view(), p.eri());
            identical(evaluated(space, ao, p.t).all, r.all, c.name + " (AO backend)");
        }
        if (r.all.empty()) {
            check(r.energy.correction == R(0) && r.energy.peak_bytes == 0, c.name + ": zero");
            for (const auto& [what, words] : c.triples) {
                check(number(words[0]) == 0, c.name + ": record of zero");
            }
            continue;
        }
        ++with_triples;
        sum(deviation(r.energy, energy_of(r.all, space)), c.name);
        // The records are made with all of f, whatever its form.
        const auto wanted = [&](const char* what) {
            return parse_decimal<R>(c.triples.at(what)[0], DecimalSyntax::json);
        };
        const auto solution = reference_energy_of(r.all, space);
        const TriplesParts<Scalar> records{wanted("total"), wanted("doubles"), wanted("singles"),
                                           wanted("fock"), 0};
        reference(deviation(records, solution), c.name);
        ++solved;
        if (judged) {
            sum(deviation(records, energy_of(r.all, space)), c.name + " (record)");
            ++energies;
        }
    }
    std::cout << "fixture, " << kind<Scalar>() << ": " << with_triples << " cases with triples, "
              << solved << " by CC-EQ-030, " << energies << " with diagonal f\n";
    check(with_triples > 0, "fixture: no triples");
}

template <typename Scalar>
void against_definition(std::array<OrbitalCounts, 2> active, std::array<Index, 2> frozen,
                        std::uint32_t seed) {
    const Index n = std::max(frozen[0] + active[0].occupied + active[0].virtuals,
                             frozen[1] + active[1].occupied + active[1].virtuals);
    const auto p = integer_problem<Scalar>(n, active, frozen, seed);
    const DenseBackend<Scalar> dense(p.h.view(), p.w);
    auto space = p.space(dense);
    set_levels(space);
    const std::string what =
        std::string("definition, ") + kind<Scalar>() + ", seed " + std::to_string(seed);
    const auto r = evaluated(space, dense, p.t);
    const auto wanted = definition_of(p);
    identical(r.all, wanted, what);
    // The data exercise each part in each block that is there.
    std::map<std::array<Index, 3>, Numerator<Real64>> sizes;
    for (const auto& [key, x] : wanted) {
        auto& s = sizes[{key[0], key[1], key[2]}];
        s.connected += math::convert<Real64>(size_in(x.connected));
        s.singles += math::convert<Real64>(size_in(x.singles));
        s.fock += math::convert<Real64>(size_in(x.fock));
    }
    for (const auto& [block, s] : sizes) {
        check(s.connected > 0 && s.singles > 0 && s.fock > 0, what + ": nothing is tested");
    }
    if constexpr (!scalar_traits<Scalar>::is_complex) {
        const AoBackend<Scalar> ao(p.h.view(), p.eri());
        identical(evaluated(space, ao, p.t).all, wanted, what + " (AO backend)");
    }
}

template <typename Scalar> void definitions() {
    against_definition<Scalar>({{{3, 3}, {2, 4}}}, {0, 0}, 3);
    against_definition<Scalar>({{{2, 3}, {3, 2}}}, {1, 0}, 4);
    against_definition<Scalar>({{{1, 4}, {3, 3}}}, {0, 1}, 5);
    against_definition<Scalar>({{{4, 3}, {1, 1}}}, {0, 1}, 6);
    against_definition<Scalar>({{{3, 4}, {0, 5}}}, {0, 1}, 7);
}

// Closed shell against the spin blocks of the same data: the mixed numerator is
// w(abc) - w(bac), that of equal spins the antisymmetrized w.
template <RealScalar R> void forms(Seen& limit, const Problem<R>& p, const std::string& what) {
    const DenseBackend<R> dense(p.h.view(), p.w);
    const AoBackend<R> ao(p.h.view(), p.eri());
    auto blocks = p.space(dense);
    if (!negative_denominators(blocks)) {
        set_levels(blocks);
        // Equal levels of both spins.
        for (Index q = 0; q < blocks.spins[1].energies.size(); ++q) {
            blocks.spins[1].energies(q) = blocks.spins[0].energies(q);
        }
    }
    const auto closed = reduced(blocks);
    const auto t = reduced(p.t);
    const auto a = evaluated(closed, dense, t);
    const Index closed_slices = dense.requests().hole_slice;
    const auto b = evaluated(blocks, dense, p.t);
    const auto [o, v] = t.counts(alpha);
    check(a.hole_triples == o * (o + 1) * (o + 2) / 6 - o, what + ": hole triples");
    // A slice that is still there is not made again, so N_s of the design is a bound.
    const Index slices = (o - 1) + o * (o - 1) / 2 + (o + 1) * o * (o - 1) / 6;
    check(closed_slices > 0 && closed_slices <= slices, what + ": slices");
    for (const auto& [key, x] : b.all) {
        const auto [s0, s1, s2, i, j, k, e, f, g] = key;
        Numerator<R> sum;
        const auto add = [&](Index c0, Index c1, Index c2, int sign) {
            const auto& y = a.all.at({0, 0, 0, i, j, k, c0, c1, c2});
            sum.connected += R(sign) * y.connected;
            sum.singles += R(sign) * y.singles;
            sum.fock += R(sign) * y.fock;
        };
        add(e, f, g, 1);
        add(f, e, g, -1);
        if (s0 == s2) {
            add(f, g, e, 1);
            add(g, e, f, 1);
            add(e, g, f, -1);
            add(g, f, e, -1);
        }
        check(sum.connected == x.connected && sum.singles == x.singles && sum.fock == x.fock,
              what + ": numerators of the forms");
    }
    const auto wanted = energy_of(b.all, blocks);
    limit(deviation(b.energy, wanted), what + ", spin blocks");
    limit(deviation(a.energy, wanted), what + ", closed shell");
    const auto from_ao = evaluated(closed, ao, t);
    identical(from_ao.all, a.all, what + " (AO backend)");
    check(from_ao.energy.correction == a.energy.correction, what + ": energy of the AO backend");
    // The terms with two equal holes are a visible part.
    if (o == 2) {
        check(a.hole_triples == 2, what + ": only i = j > k and i > j = k");
    }
    check(wanted.connected != R(0) && wanted.singles != R(0) && wanted.fock != R(0),
          what + ": nothing is tested");
}
template <RealScalar R> void closed_shell(const std::vector<Case>& cases) {
    Seen limit{"closed shell and spin blocks", 16};
    int compared = 0;
    for (const Case& c : cases) {
        if (c.name.starts_with("closed-shell-")) {
            forms(limit, spatial_problem<R>(c), c.name);
            ++compared;
        }
    }
    check(compared == 4, "closed shell: cases of the fixture");
    forms(limit, closed_problem<R>(5, {2, 3}, 0, 31), "o 2");
    forms(limit, closed_problem<R>(6, {3, 3}, 0, 32), "o 3");
    if (software_arithmetic<R>()) {
        forms(limit, closed_problem<R>(6, {3, 2}, 1, 33), "o 3, core");
    } else {
        forms(limit, closed_problem<R>(7, {4, 2}, 1, 33), "o 4, core");
    }
}
// Two holes: i = j > k and i > j = k, with W, t1 V and f T2.
template <RealScalar R> void closed_shell_of_two_holes() {
    Seen limit{"closed shell and spin blocks", 16};
    forms(limit, closed_problem<R>(4, {2, 2}, 0, 31), "o 2, v 2");
    forms(limit, closed_problem<R>(5, {2, 3}, 0, 31), "o 2, v 3");
}

// Two systems without interaction: every orbital belongs to one of them.
template <RealScalar R> void additivity() {
    Seen limit{"additivity", 16};
    const bool small = software_arithmetic<R>();
    const auto a = small ? integer_problem<R>(4, {{{2, 2}, {1, 2}}}, {0, 0}, 41)
                         : integer_problem<R>(6, {{{3, 3}, {2, 3}}}, {0, 0}, 41);
    const auto b = small ? integer_problem<R>(4, {{{1, 2}, {2, 2}}}, {0, 0}, 42)
                         : integer_problem<R>(5, {{{2, 3}, {3, 2}}}, {0, 0}, 42);
    const Index na = a.h.rows(), n = na + b.h.rows();
    Problem<R> both{linalg::Matrix<R>(n, n),
                    linalg::Tensor4<R>(n, n, n, n),
                    {},
                    Amplitudes<R>(OrbitalCounts{}, OrbitalCounts{}),
                    R(0)};
    const auto place = [&](const Problem<R>& p, Index shift) {
        const Index m = p.h.rows();
        for (Index i = 0; i < m; ++i) {
            for (Index j = 0; j < m; ++j) {
                both.h(shift + i, shift + j) = p.h(i, j);
                for (Index k = 0; k < m; ++k) {
                    for (Index l = 0; l < m; ++l) {
                        both.w(shift + i, shift + j, shift + k, shift + l) = p.w(i, j, k, l);
                    }
                }
            }
        }
    };
    place(a, 0);
    place(b, na);
    std::array<OrbitalCounts, 2> counts;
    const std::array<const Problem<R>*, 2> parts{&a, &b};
    for (std::size_t s = 0; s < 2; ++s) {
        const Spin spin = spin_of(Index(s));
        const auto x = a.t.counts(spin), y = b.t.counts(spin);
        counts[s] = {x.occupied + y.occupied, x.virtuals + y.virtuals};
        both.orbitals.occupied[s] = counts[s].occupied;
        both.orbitals.c[s] = linalg::Matrix<R>(n, counts[s].occupied + counts[s].virtuals);
        Index to = 0;
        for (const bool occupied : {true, false}) {
            for (std::size_t q = 0; q < 2; ++q) {
                const auto& c = parts[q]->orbitals.c[s];
                const Index o = parts[q]->orbitals.occupied[s];
                for (Index p = occupied ? 0 : o; p < (occupied ? o : c.columns()); ++p, ++to) {
                    for (Index mu = 0; mu < c.rows(); ++mu) {
                        both.orbitals.c[s](mu + (q == 0 ? 0 : na), to) = c(mu, p);
                    }
                }
            }
        }
    }
    both.t = Amplitudes<R>(counts[0], counts[1]);
    for (std::size_t q = 0; q < 2; ++q) {
        const auto& t = parts[q]->t;
        const auto hole_of = [&](Spin s) { return q == 0 ? 0 : a.t.counts(s).occupied; };
        const auto particle_of = [&](Spin s) { return q == 0 ? 0 : a.t.counts(s).virtuals; };
        for (const Spin s : {alpha, beta}) {
            const auto& one = t.singles(s);
            for (Index i = 0; i < one.columns(); ++i) {
                for (Index p = 0; p < one.rows(); ++p) {
                    both.t.singles(s)(particle_of(s) + p, hole_of(s) + i) = one(p, i);
                }
            }
        }
        for (const auto& [s, u] :
             {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
            const auto& d = t.doubles(s, u);
            for (Index j = 0; j < d.dimension(3); ++j) {
                for (Index i = 0; i < d.dimension(2); ++i) {
                    for (Index f = 0; f < d.dimension(1); ++f) {
                        for (Index e = 0; e < d.dimension(0); ++e) {
                            both.t.doubles(s, u)(particle_of(s) + e, particle_of(u) + f,
                                                 hole_of(s) + i, hole_of(u) + j) = d(e, f, i, j);
                        }
                    }
                }
            }
        }
    }
    Energy<R> sum;
    const DenseBackend<R> dense(both.h.view(), both.w);
    auto space = both.space(dense);
    set_levels(space);
    for (std::size_t q = 0; q < 2; ++q) {
        const Problem<R>& p = *parts[q];
        const DenseBackend<R> backend(p.h.view(), p.w);
        auto alone = p.space(backend);
        for (std::size_t s = 0; s < 2; ++s) { // the levels of the whole
            const auto x = a.t.counts(spin_of(Index(s)));
            const auto [o, v] = alone.spins[s].counts();
            for (Index i = 0; i < o; ++i) {
                alone.spins[s].energies(i) = space.spins[s].energies(i + (q == 0 ? 0 : x.occupied));
            }
            for (Index e = 0; e < v; ++e) {
                alone.spins[s].energies(o + e) =
                    space.spins[s].energies(counts[s].occupied + e + (q == 0 ? 0 : x.virtuals));
            }
        }
        const auto r = evaluated(alone, backend, p.t);
        const auto e = energy_of(r.all, alone);
        sum.total += r.energy.correction;
        sum.connected += r.energy.connected;
        sum.singles += r.energy.singles;
        sum.fock += r.energy.fock;
        sum.size += e.size;
        check(e.total != R(0), "additivity: a system without triples");
    }
    limit(deviation(evaluate_triples<R>(space, dense, both.t, 1LL << 40, {}), sum), "two systems");
}

// CC-EQ-030 after rotations inside the active spaces: the reference solution does not
// change, and the diagonal denominators agree with it if the levels are degenerate.
template <RealScalar R> void rotations() {
    Seen limit{"rotations", 16};
    const auto run = [&](bool degenerate) {
        auto p = integer_problem<R>(5, {{{3, 2}, {2, 3}}}, {0, 0}, 51);
        const auto space_of = [&](const Problem<R>& q, const DenseBackend<R>& backend,
                                  bool turned) {
            auto space = q.space(backend);
            set_levels(space);
            for (std::size_t s = 0; s < 2; ++s) {
                auto& c = space.spins[s];
                const auto [o, v] = c.counts();
                const Index first = s == 0 ? 0 : o; // two alpha holes, two beta particles
                if (degenerate) {
                    c.energies(first + 1) = c.energies(first);
                }
                // The blocks of f with these levels; the occupied-virtual one is of the data.
                for (Index i = 0; i < o + v; ++i) {
                    for (Index j = 0; j < o + v; ++j) {
                        if ((i < o) == (j < o)) {
                            c.fock(i, j) = i == j ? c.energies(i) : R(0);
                        }
                    }
                }
                if (turned) {
                    const R x = c.energies(first), y = c.energies(first + 1), k(3), l(4);
                    c.fock(first, first) = R(R(k * k) * x + R(l * l) * y) / R(25);
                    c.fock(first + 1, first + 1) = R(R(l * l) * x + R(k * k) * y) / R(25);
                    c.fock(first, first + 1) = c.fock(first + 1, first) =
                        R(R(k * l) * R(y - x)) / R(25);
                    c.energies(first) = c.fock(first, first);
                    c.energies(first + 1) = c.fock(first + 1, first + 1);
                }
            }
            return space;
        };
        const DenseBackend<R> dense(p.h.view(), p.w);
        const auto space = space_of(p, dense, false);
        const auto plain = evaluated(space, dense, p.t);
        const auto wanted = energy_of(plain.all, space);
        limit(deviation(plain.energy, wanted), "diagonal");
        limit(deviation(plain.energy, reference_energy_of(plain.all, space)), "CC-EQ-030");
        // (x, y) becomes (3 x + 4 y, 3 y - 4 x) / 5 in orbitals and amplitudes.
        const auto turn = [](R& x, R& y) {
            const R a = x, b = y;
            x = R(R(3) * a + R(4) * b) / R(5);
            y = R(R(3) * b - R(4) * a) / R(5);
        };
        for (std::size_t s = 0; s < 2; ++s) {
            const Index first = s == 0 ? 0 : p.orbitals.occupied[1];
            auto& c = p.orbitals.c[s];
            for (Index mu = 0; mu < c.rows(); ++mu) {
                turn(c(mu, first), c(mu, first + 1));
            }
        }
        auto& t = p.t;
        for (Index a = 0; a < 2; ++a) {
            turn(t.singles(alpha)(a, 0), t.singles(alpha)(a, 1));
        }
        for (Index i = 0; i < 2; ++i) {
            turn(t.singles(beta)(0, i), t.singles(beta)(1, i));
        }
        auto &aa = t.doubles(alpha, alpha), &bb = t.doubles(beta, beta),
             &ab = t.doubles(alpha, beta);
        for (Index a = 0; a < 2; ++a) {
            for (Index b = 0; b < 2; ++b) {
                for (Index j = 0; j < 3; ++j) {
                    turn(aa(a, b, 0, j), aa(a, b, 1, j));
                }
                for (Index i = 0; i < 3; ++i) {
                    turn(aa(a, b, i, 0), aa(a, b, i, 1));
                }
            }
        }
        for (Index i = 0; i < 2; ++i) {
            for (Index j = 0; j < 2; ++j) {
                for (Index b = 0; b < 3; ++b) {
                    turn(bb(0, b, i, j), bb(1, b, i, j));
                }
                for (Index a = 0; a < 3; ++a) {
                    turn(bb(a, 0, i, j), bb(a, 1, i, j));
                }
            }
        }
        for (Index a = 0; a < 2; ++a) {
            for (Index j = 0; j < 2; ++j) {
                for (Index b = 0; b < 3; ++b) {
                    turn(ab(a, b, 0, j), ab(a, b, 1, j));
                }
                for (Index i = 0; i < 3; ++i) {
                    turn(ab(a, 0, i, j), ab(a, 1, i, j));
                }
            }
        }
        const DenseBackend<R> again(p.h.view(), p.w);
        auto turned = space_of(p, again, true);
        const auto r = evaluated(turned, again, t, false);
        limit(deviation(
                  TriplesParts<R>{wanted.total, wanted.connected, wanted.singles, wanted.fock, 0},
                  reference_energy_of(r.all, turned)),
              "CC-EQ-030, turned");
        const R off = deviation(r.energy, wanted);
        std::cout << "diagonal denominators after a rotation of "
                  << (degenerate ? "equal" : "different") << " levels: off by " << text(off)
                  << " units\n";
        if (degenerate) {
            limit(off, "equal levels");
        } else {
            check(R(off * scalar_traits<R>::epsilon()) > R(1) / R(100000),
                  "rotation of different levels: no difference");
        }
    };
    run(true);
    run(false);
}

template <RealScalar R> void ranges() {
    const R largest = scalar_traits<R>::largest(), smallest = scalar_traits<R>::smallest_normal();
    const Ranges<R> all;
    const auto sum = [&](const std::vector<std::array<R, 3>>& terms) {
        RangeSum<R> s(all);
        for (const auto& [x, y, d] : terms) {
            s.add(x, y, d);
        }
        return s.value();
    };
    const R one(1), eps = scalar_traits<R>::epsilon();
    check(sum({}) == R(0) && sum({{R(0), largest, one}, {largest, R(0), one}}) == R(0),
          "range: zero");
    check(sum({{R(6), R(7), R(-2)}, {R(1), R(1), R(4)}}) == R(-83) / R(4), "range: ordinary terms");
    check(sum({{largest, smallest, one}}) == R(largest * smallest), "range: one product");
    check(sum({{largest, largest, largest}}) == largest, "range: large factors");
    // Products below the range over a denominator as small.
    check(near(sum({{smallest, smallest, smallest}}), smallest, R(R(4) * eps * smallest)) &&
              sum({{smallest, smallest, smallest}}) != R(0),
          "range: small factors");
    // Large terms that cancel leave a small one, whatever the order.
    const R big = R(largest / R(4));
    check(sum({{big, big, one}, {R(3), R(5), one}, {big, -big, one}}) == R(0) ||
              sum({{big, big, one}, {R(3), R(5), one}, {big, -big, one}}) == R(15),
          "range: cancellation");
    check(sum({{big, big, one}, {big, -big, one}, {R(3), R(5), one}}) == R(15),
          "range: afterwards");
    check(sum({{smallest, smallest, one}, {smallest, -smallest, one}, {R(3), R(5), one}}) ==
                  R(15) &&
              sum({{smallest, smallest, one}, {R(3), R(5), one}}) == R(15),
          "range: small terms first");
    // Maxima of the factors at different terms: each factor over its maximum would
    // lose the third term, which is all there is.
    check(sum({{big, R(0), one}, {R(0), big, one}, {smallest, one, one}}) == smallest,
          "range: disjoint maxima");
    check(!math::is_finite(sum({{largest, largest, one}})), "range: beyond the type");
    // What was rounded away stays small beside large terms that cancel.
    const R rest = sum({{one, one, one}, {eps, one, R(2)}, {big, big, one}, {big, -big, one}});
    check(math::abs(rest) <= R(2), "range: remainder at another exponent");
    // Four terms of half a unit after one: each alone is rounded away.
    const std::array<R, 3> half{eps, one, R(2)};
    check(sum({{one, one, one}, half, half, half, half}) == R(R(1) + R(2) * eps),
          "range: compensation");
}

// The same for the sums over the triples of particles of one triple of holes, and
// over the triples of holes: one pair of holes and one of particles of alpha with three
// particles, or three holes, of beta. All denominators are -4.
template <RealScalar R> void compensation(bool over_holes) {
    const Index o = over_holes ? 3 : 1, v = over_holes ? 1 : 3, n = 4 + o + v;
    Problem<R> p{linalg::Matrix<R>(n, n),
                 linalg::Tensor4<R>(n, n, n, n),
                 {},
                 Amplitudes<R>({2, 2}, {o, v}),
                 R(0)};
    p.orbitals.occupied = {2, o};
    p.orbitals.frozen = {0, 0};
    for (std::size_t s = 0; s < 2; ++s) {
        const Index m = s == 0 ? 4 : o + v;
        p.orbitals.c[s] = linalg::Matrix<R>(n, m);
        for (Index q = 0; q < m; ++q) {
            p.orbitals.c[s](q + 4 * static_cast<Index>(s), q) = R(1);
        }
    }
    p.t.pair(alpha, alpha, 0, 1)(0, 1) = p.t.pair(alpha, alpha, 1, 0)(1, 0) = R(1);
    p.t.pair(alpha, alpha, 0, 1)(1, 0) = p.t.pair(alpha, alpha, 1, 0)(0, 1) = R(-1);
    // W (W + f T2) is 1 for the first and half a unit for the others.
    const int digits = static_cast<int>(scalar_traits<R>::precision());
    const R small = power_of_two<R>(-(digits + 1) / 2), all = power_of_two<R>(-(digits / 2));
    const DenseBackend<R> dense(p.h.view(), p.w);
    auto space = p.space(dense);
    for (std::size_t s = 0; s < 2; ++s) {
        auto& c = space.spins[s];
        for (Index q = 0; q < c.energies.size(); ++q) {
            const R level = s == 0 ? R(R(1) / R(2)) : R(1);
            c.energies(q) = q < c.counts().occupied ? R(-level) : level;
        }
    }
    for (Index e = 0; e < 3; ++e) {
        const Index k = over_holes ? e : 0, c = over_holes ? 0 : e, x = 4 + o + c, y = 4 + k;
        p.w(2, 2, x, y) = p.w(2, 2, y, x) = p.w(x, y, 2, 2) = p.w(y, x, 2, 2) =
            e == 0 ? R(1) : small;
        space.spins[1].fock(o + c, k) = e == 0 ? R(0) : R(all - small);
    }
    const auto r = evaluate_triples<R>(space, dense, p.t, 1LL << 40, {});
    const R wanted = R(R(1) + scalar_traits<R>::epsilon()) / R(-4);
    check(r.correction == wanted, std::string("compensation over ") +
                                      (over_holes ? "holes: 1 + " : "particles: 1 + ") +
                                      text(R(R(r.correction * R(-4)) - R(1))));
}

// The whole energy with numerators whose products are below the range.
template <RealScalar R> void small_numerators() {
    const auto p = integer_problem<R>(6, {{{3, 3}, {2, 2}}}, {0, 0}, 61);
    const auto scaled = [&](int k) {
        Problem<R> q = integer_problem<R>(6, {{{3, 3}, {2, 2}}}, {0, 0}, 61);
        const R x = power_of_two<R>(k);
        for (const Spin s : {alpha, beta}) {
            auto& t = q.t.singles(s);
            for (Index e = 0; e < t.rows() * t.columns(); ++e) {
                t.data()[e] *= x;
            }
        }
        for (const auto& [s, u] :
             {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
            auto& d = q.t.doubles(s, u);
            for (Index e = 0; e < d.size(); ++e) {
                d.data()[e] *= x;
            }
        }
        return q;
    };
    const DenseBackend<R> dense(p.h.view(), p.w);
    auto space = p.space(dense);
    set_levels(space);
    const auto wanted = evaluate_triples<R>(space, dense, p.t, 1LL << 40, {});
    // W W is 2^(2 k), below the smallest number; divided by a gap of 2^-g it is not.
    const int k = scalar_traits<R>::precision() == 24 ? -70 : -540, g = -k;
    for (auto& c : space.spins) {
        for (Index p0 = 0; p0 < c.energies.size(); ++p0) {
            c.energies(p0) *= power_of_two<R>(-g);
        }
    }
    const auto r = evaluate_triples<R>(space, dense, scaled(k).t, 1LL << 40, {});
    const R back = power_of_two<R>(-k);
    check(R(r.correction * back) == wanted.correction &&
              R(r.connected * back) == wanted.connected && R(r.singles * back) == wanted.singles &&
              R(r.fock * back) == wanted.fock && wanted.correction != R(0),
          "small numerators: " + text(R(r.correction * back)) + " instead of " +
              text(wanted.correction));
}

// W and W + U with their largest elements at different places: the two holes and the
// two particles of spin alpha and the hole of beta make one triple with each of three
// particles of beta. Only the middle one counts, and it is 2^-40 of both maxima 2^40
// each: relative to them it is below the smallest number of binary32, the sum is not.
template <RealScalar R> void disjoint_maxima() {
    const int k = scalar_traits<R>::precision() == 24 ? 40 : 300;
    const Index n = 8; // the orbitals of alpha, then those of beta
    Problem<R> p{linalg::Matrix<R>(n, n),
                 linalg::Tensor4<R>(n, n, n, n),
                 {},
                 Amplitudes<R>({2, 2}, {1, 3}),
                 R(0)};
    p.orbitals.occupied = {2, 1};
    p.orbitals.frozen = {0, 0};
    for (std::size_t s = 0; s < 2; ++s) {
        p.orbitals.c[s] = linalg::Matrix<R>(n, 4);
        for (Index q = 0; q < 4; ++q) {
            p.orbitals.c[s](q + 4 * static_cast<Index>(s), q) = R(1);
        }
    }
    p.t.pair(alpha, alpha, 0, 1)(0, 1) = p.t.pair(alpha, alpha, 1, 0)(1, 0) = R(1);
    p.t.pair(alpha, alpha, 0, 1)(1, 0) = p.t.pair(alpha, alpha, 1, 0)(0, 1) = R(-1);
    // W is (a a|c k) and f T2 is f_ck.
    const std::array<R, 3> w{power_of_two<R>(k), power_of_two<R>(-k), R(0)},
        f{R(-power_of_two<R>(k)), power_of_two<R>(-k), power_of_two<R>(k)};
    for (Index c = 0; c < 3; ++c) {
        const Index x = 5 + c;
        p.w(2, 2, x, 4) = p.w(2, 2, 4, x) = p.w(x, 4, 2, 2) = p.w(4, x, 2, 2) =
            w[static_cast<std::size_t>(c)];
    }
    const DenseBackend<R> dense(p.h.view(), p.w);
    auto space = p.space(dense);
    set_levels(space);
    for (Index c = 0; c < 3; ++c) {
        space.spins[1].fock(1 + c, 0) = f[static_cast<std::size_t>(c)];
        space.spins[1].energies(1 + c) = R(1);
    }
    const auto& a = space.spins[0].energies;
    const R d = a(0) + a(1) + space.spins[1].energies(0) - a(2) - a(3) - R(1);
    std::vector<R> all;
    const auto r = evaluate_triples<R>(space, dense, p.t, 1LL << 40, [&](const auto& x) {
        all.assign(x.connected.begin(), x.connected.end());
    });
    // The particles 1 and 2 of alpha, in this order: element 2 of every four.
    check(all.size() == 12 && all[2] == w[0] && all[6] == w[1] && all[10] == w[2],
          "disjoint maxima: numerators");
    const R wanted = R(R(2) * power_of_two<R>(-2 * k)) / d;
    check(r.correction == wanted && wanted != R(0),
          "disjoint maxima: " + text(r.correction) + " instead of " + text(wanted));
}

template <RealScalar R> SolverOptions<R> thresholds() {
    SolverOptions<R> o{};
    o.residual = o.energy_change =
        R(power_of_two<R>(scalar_traits<R>::precision() == 24 ? -14 : -30));
    o.max_iterations = 60;
    return o;
}
template <RealScalar R> Solution<R> copy_of(const Solution<R>& s) {
    Solution<R> r{Amplitudes<R>(s.amplitudes.counts(alpha), s.amplitudes.counts(beta)), s.energy,
                  s.total_energy, s.history};
    for (const Spin x : {alpha, beta}) {
        r.amplitudes.singles(x) = s.amplitudes.singles(x).clone();
    }
    for (const auto& [x, y] :
         {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
        const auto& d = s.amplitudes.doubles(x, y);
        std::copy_n(d.data(), d.size(), r.amplitudes.doubles(x, y).data());
    }
    return r;
}

// The reference that a model stands for, without symmetry.
template <RealScalar R> ScfReference<R> around(ReferenceSpace<R>&& space) {
    ScfReference<R> r{};
    r.space = std::move(space);
    return r;
}

// The public call against its steps, whose results for the same Chain are given.
template <RealScalar R>
void driver(const Solution<R>& s, const TriplesCorrection<R>& e, const SolverOptions<R>& options) {
    Chain<R> c(6, 3, 2, false);
    auto reference = around(std::move(c.space));
    const auto x = solve_with_triples<R>(reference, {}, c.backend, options);
    check(largest_difference(x.ccsd.amplitudes, s.amplitudes) == R(0) &&
              x.ccsd.energy.singles == s.energy.singles &&
              x.ccsd.energy.same_spin == s.energy.same_spin &&
              x.ccsd.energy.opposite_spin == s.energy.opposite_spin &&
              x.ccsd.total_energy == s.total_energy && x.ccsd.history.size() == s.history.size(),
          "driver: CCSD");
    for (std::size_t m = 0; m < s.history.size(); ++m) {
        const auto &a = x.ccsd.history[m], &b = s.history[m];
        check(a.iteration == b.iteration && a.correlation_energy == b.correlation_energy &&
                  a.energy_change == b.energy_change && a.residual == b.residual &&
                  a.diis_pairs == b.diis_pairs,
              "driver: history");
    }
    check(x.triples.correction == e.correction && x.triples.connected == e.connected &&
              x.triples.singles == e.singles && x.triples.fock == e.fock &&
              x.triples.total_energy == e.total_energy &&
              x.triples.planned_bytes == e.planned_bytes && x.triples.peak_bytes == e.peak_bytes,
          "driver: triples");
    const Index bytes = cc::detail::element_bytes<R>();
    check(x.memory.ccsd_bytes ==
                  cc::detail::plan_spin_blocks(6, {3, 3}, {2, 4}, options.diis_size).bytes(bytes) &&
              x.memory.triples_bytes ==
                  bytes * cc::detail::plan_triples_spin_blocks(6, {3, 3}, {2, 4}),
          "driver: memory");
    check(!x.forbidden, "driver: no group");

    // The other sign of one particle: C, f and nothing else. The energies and the levels
    // are the same, but the old amplitudes belong to other orbitals. The public call takes
    // none; its step cannot see it.
    auto& turned = reference.space.spins[0];
    const Index o = turned.counts().occupied;
    for (Index mu = 0; mu < 6; ++mu) {
        turned.virtuals(mu, 0) = -turned.virtuals(mu, 0);
    }
    for (Index p = 0; p < 6; ++p) {
        if (p != o) {
            turned.fock(p, o) = -turned.fock(p, o);
            turned.fock(o, p) = -turned.fock(o, p);
        }
    }
    Seen limit{"phase of an orbital", 16};
    const auto y = solve_with_triples<R>(reference, {}, c.backend, options);
    const auto size = energy_of(evaluated(reference.space, c.backend, y.ccsd.amplitudes, false).all,
                                reference.space)
                          .size;
    limit(deviation(TriplesParts<R>{y.triples.correction, y.triples.connected, y.triples.singles,
                                    y.triples.fock, 0},
                    Energy<R>{e.correction, e.connected, e.singles, e.fock, size}),
          "solved again");
    const auto stale = triples(reference.space, c.backend, s, options);
    std::cout << "phase of an orbital: " << text(e.correction) << ", solved again "
              << text(y.triples.correction) << ", old amplitudes " << text(stale.correction)
              << '\n';
    check(R(math::abs(R(stale.correction - e.correction))) > R(R(math::abs(e.correction)) / R(2)),
          "phase of an orbital: the old amplitudes make no difference");
}

// Two electrons per spin and 22 particles without a history: the triples need more than
// CCSD, whose plan is the limit. Nothing is asked of the backend, in either form.
void driver_limit() {
    using R = Real64;
    Chain<R> c(24, 2, 2, false);
    const DenseBackend<R> dense(c.h.view(), c.w);
    SolverOptions<R> options{};
    options.diis_size = 0;
    const Index bytes = cc::detail::element_bytes<R>();
    const OrbitalCounts two{2, 22};
    for (const bool closed : {true, false}) {
        const Index ccsd = (closed ? cc::detail::plan_closed_shell(24, two, 0)
                                   : cc::detail::plan_spin_blocks(24, two, two, 0))
                               .bytes(bytes),
                    all = bytes * (closed ? cc::detail::plan_triples_closed_shell(24, two)
                                          : cc::detail::plan_triples_spin_blocks(24, two, two));
        check(ccsd < all, "driver, limit: the triples need more");
        options.memory_limit = ccsd;
        const auto reference = around(closed ? reduced(c.space) : std::move(c.space));
        try {
            solve_with_triples<R>(reference, {}, dense, options);
            check(false, "driver, limit: not refused");
        } catch (const Error& e) {
            check(e.kind() == ErrorKind::invalid_input && e.location() == "cc.memory_mib" &&
                      std::string_view(e.what()).find("the triples need " + std::to_string(all)) !=
                          std::string_view::npos,
                  std::string("driver, limit: ") + e.what());
        }
        const auto& q = dense.requests();
        check(q.fock == 0 && q.block == 0 && q.pair_ladder == 0 && q.pairs == 0 &&
                  q.hole_slice == 0,
              "driver, limit: refused after a request");
    }
}

// The steps on a converged model, and everything they refuse, in order.
template <RealScalar R> void contract() {
    Chain<R> c(6, 3, 2, false);
    auto options = thresholds<R>();
    const auto need = check_triples(c.space, c.backend, options);
    const auto s = solve(c.space, c.backend, options);
    const auto r = triples(c.space, c.backend, s, options);
    const auto parts =
        evaluate_triples<R>(c.space, c.backend, s.amplitudes, need.triples_bytes, {});
    check(r.correction == parts.correction && r.connected == parts.connected &&
              r.singles == parts.singles && r.fock == parts.fock && r.correction != R(0) &&
              r.fock != R(0) && r.singles != R(0),
          "contract: parts");
    check(r.total_energy == R(s.total_energy + r.correction), "contract: total energy");
    check(r.planned_bytes == need.triples_bytes && r.peak_bytes > 0 &&
              r.peak_bytes <= r.planned_bytes,
          "contract: bytes");
    driver(s, r, options);
    const Index most = std::max(need.ccsd_bytes, need.triples_bytes);
    options.memory_limit = most;
    check(triples(c.space, c.backend, s, options).correction == r.correction, "limit: a number");
    options.memory_limit = most - 1;
    const std::string numbers = "CCSD needs " + std::to_string(need.ccsd_bytes) +
                                " bytes, the triples need " + std::to_string(need.triples_bytes);
    fails([&] { check_triples(c.space, c.backend, options); }, ErrorKind::invalid_input, numbers);
    fails([&] { triples(c.space, c.backend, s, options); }, ErrorKind::invalid_input, numbers);
    // A denominator, which is named, before the memory.
    auto other = Chain<R>(6, 3, 2, false);
    other.space.gap_limit = R(1);
    auto& e = other.space.spins[0].energies;
    e(2) = R(0);
    e(3) = R(3) / R(2);
    fails([&] { check_triples(other.space, other.backend, options); }, ErrorKind::numerical_failure,
          "denominator");
    // Not converged before the denominator and the memory, with what the last row holds.
    const auto unconverged = [&](const Solution<R>& given, const std::string& last) {
        try {
            triples(c.space, c.backend, given, options);
        } catch (const Error& x) {
            check(x.kind() == ErrorKind::not_converged &&
                      x.what() == "CCSD(T) needs converged CCSD amplitudes; those given do not "
                                  "meet the thresholds" +
                                      last,
                  std::string("not converged: ") + x.what());
            return;
        }
        check(false, "not converged: accepted");
    };
    const std::string at_threshold = "residual " + format_decimal(options.residual) + " hartree";
    auto bad = copy_of(s);
    bad.history.back().residual = options.residual;
    unconverged(bad, ": energy change " + format_decimal(*s.history.back().energy_change) +
                         " hartree, " + at_threshold);
    bad.history.back().energy_change.reset();
    unconverged(bad, ": " + at_threshold);
    bad = copy_of(s);
    bad.history.back().energy_change = R(-options.energy_change);
    unconverged(bad, ": energy change " + format_decimal(R(-options.energy_change)) +
                         " hartree, residual " + format_decimal(s.history.back().residual) +
                         " hartree");
    bad.history.back().energy_change.reset();
    unconverged(bad, ": residual " + format_decimal(s.history.back().residual) + " hartree");
    bad.history.clear();
    unconverged(bad, "");
    options.memory_limit = most;
    // Another reference, another energy.
    bad = copy_of(s);
    bad.total_energy += R(1);
    fails([&] { triples(c.space, c.backend, bad, options); }, ErrorKind::internal_error,
          "another reference");
    bad = copy_of(s);
    bad.energy.singles += R(1);
    fails([&] { triples(c.space, c.backend, bad, options); }, ErrorKind::internal_error,
          "last evaluation");
    // Both faults at once: what identifies the solution comes first.
    bad.history.back().residual = options.residual;
    fails([&] { triples(c.space, c.backend, bad, options); }, ErrorKind::internal_error,
          "last evaluation");
    bad = copy_of(s);
    bad.total_energy += R(1);
    bad.history.back().residual = options.residual;
    fails([&] { triples(c.space, c.backend, bad, options); }, ErrorKind::internal_error,
          "another reference");
    // Shapes before convergence.
    bad = copy_of(s);
    bad.history.clear();
    const Chain<R> larger(7, 3, 2, false);
    fails([&] { triples(larger.space, larger.backend, bad, options); }, ErrorKind::internal_error,
          "shape of the singles");
    // Numbers that are not finite, in the amplitudes, in the integrals and in f.
    const R infinity = math::adjacent(scalar_traits<R>::largest(), true);
    bad = copy_of(s);
    bad.amplitudes.doubles(alpha, beta).data()[3] = infinity;
    fails([&] { triples(c.space, c.backend, bad, options); }, ErrorKind::numerical_failure,
          "nonfinite amplitude");
    Chain<R> broken(6, 3, 2, false);
    broken.w(0, 3, 1, 4) = infinity;
    fails([&] { triples(broken.space, broken.backend, s, options); }, ErrorKind::numerical_failure,
          "nonfinite integral block");
    // (b d|c k), which is in the slices only: the dense backend adds nothing else to it.
    Chain<R> slice(6, 3, 2, false);
    slice.w(3, 4, 5, 0) = infinity;
    const DenseBackend<R> dense(slice.h.view(), slice.w);
    fails([&] { triples(slice.space, dense, s, options); }, ErrorKind::numerical_failure,
          "nonfinite integral slice");
    Chain<R> field(6, 3, 2, false);
    field.space.spins[0].fock(3, 0) = infinity;
    fails([&] { triples(field.space, field.backend, s, options); }, ErrorKind::numerical_failure,
          "nonfinite triples numerator");
    // The limit before the amplitudes, also without check_triples.
    fails([&] { evaluate_triples<R>(c.space, c.backend, bad.amplitudes, 0, {}); },
          ErrorKind::invalid_input, "bytes");
    fails([&] { evaluate_triples<R>(c.space, c.backend, bad.amplitudes, need.triples_bytes, {}); },
          ErrorKind::numerical_failure, "nonfinite amplitude");
}

// Every triple with this hole is at the limit; equality is refused. The message names
// spins, holes and particles from one; the first block of the loop is reported.
void denominator_of_a_triple() {
    using R = Real64;
    const Chain<R> c(6, 3, 2, false);
    Chain<R> other(6, 3, 2, false);
    auto& space = other.space;
    for (auto& s : space.spins) {
        const auto [o, v] = s.counts();
        for (Index p = 0; p < o + v; ++p) {
            s.energies(p) = p < o ? R(-1) : R(1);
        }
    }
    space.gap_limit = R(2);
    const Amplitudes<R> t({3, 3}, {2, 4});
    fails([&] { evaluate_triples<R>(space, c.backend, t, 0, {}); }, ErrorKind::numerical_failure,
          "CCSD triples denominator of the active holes 1 alpha 2 alpha 3 alpha and particles 1 "
          "alpha 2 alpha 3 alpha: -6e+00 must be below -6e+00");
    space.spins[0].energies(0) = R(-3) / R(2);
    fails([&] { evaluate_triples<R>(space, c.backend, t, 0, {}); }, ErrorKind::numerical_failure,
          "holes 2 alpha 3 alpha 1 beta and particles 1 alpha 2 alpha 1 beta");
    space.gap_limit = R(3) / R(2);
    fails([&] { evaluate_triples<R>(space, c.backend, t, 0, {}); }, ErrorKind::invalid_input,
          "bytes");
}

// Levels at the end of the range. Three times the highest particle is no triple of equal
// spins, so that its denominator, which is not finite, refuses nothing; one of a real
// triple does, while those of all doubles are finite.
void denominator_beyond_the_range() {
    using R = Real64;
    Chain<R> c(6, 3, 0, false);
    const R unit = scalar_traits<R>::largest() / R(128);
    auto& e = c.space.spins[0].energies;
    for (Index p = 0; p < 6; ++p) {
        e(p) = p < 3 ? R(-unit) : p < 5 ? unit : R(R(64) * unit);
    }
    const SolverOptions<R> options{};
    check(!math::is_finite(R(R(3) * e(5))) &&
              check_triples(c.space, c.backend, options).triples_bytes > 0,
          "levels at the end of the range");
    e(4) = R(R(61) * unit);
    fails([&] { check_triples(c.space, c.backend, options); }, ErrorKind::numerical_failure,
          "CCSD triples denominator of the active holes 1 alpha 2 alpha 3 alpha and particles 1 "
          "alpha 2 alpha 3 alpha: nonfinite must be below");
    // In the closed shell three times one particle is a term of the sum.
    const Chain<R> both(6, 3, 3, false);
    auto closed = reduced(both.space);
    auto& level = closed.spins[0].energies;
    for (Index p = 0; p < 6; ++p) {
        level(p) = p < 3 ? R(-unit) : p < 5 ? unit : R(R(41) * unit);
    }
    check(check_triples(closed, both.backend, options).triples_bytes > 0,
          "closed shell, levels at the end of the range");
    level(5) = R(R(50) * unit);
    fails([&] { check_triples(closed, both.backend, options); }, ErrorKind::numerical_failure,
          "CCSD triples denominator of the active holes 2 1 1 and particles 3 3 3: nonfinite");
}

// Without a triple nothing is asked of the backend, whatever the limit.
template <RealScalar R> void without_triples() {
    for (const auto& [a, b] :
         std::vector<std::pair<OrbitalCounts, OrbitalCounts>>{{{1, 3}, {1, 3}},
                                                              {{2, 2}, {0, 4}},
                                                              {{4, 1}, {4, 1}},
                                                              {{2, 1}, {1, 2}},
                                                              {{3, 2}, {0, 5}},
                                                              {{2, 3}, {5, 0}},
                                                              {{0, 4}, {0, 4}},
                                                              {{4, 0}, {4, 0}}}) {
        const Index n = 5;
        const auto p = integer_problem<R>(n, {a, b}, {0, 0}, 71);
        const DenseBackend<R> dense(p.h.view(), p.w);
        auto space = p.space(dense);
        set_levels(space);
        const auto r = evaluated(space, dense, p.t);
        check(r.all.empty() && r.hole_triples == 0 && dense.requests().hole_slice == 0 &&
                  dense.requests().block == 0,
              "no triple: requests");
        evaluate_triples<R>(space, dense, p.t, 0, {}); // the plan is zero
        check(r.energy.correction == R(0) && r.energy.connected == R(0) &&
                  r.energy.singles == R(0) && r.energy.fock == R(0) && r.energy.peak_bytes == 0,
              "no triple: energy");
    }
    const auto p = closed_problem<R>(4, {1, 3}, 0, 72);
    const DenseBackend<R> dense(p.h.view(), p.w);
    auto blocks = p.space(dense);
    const auto closed = reduced(blocks);
    auto space = reduced(blocks);
    set_levels(space);
    check(evaluated(space, dense, reduced(p.t)).all.empty(), "no triple: closed shell");
}

template <RealScalar R> void one_type(const std::vector<Case>& cases) {
    fixture<R>(cases);
    closed_shell<R>(cases);
    additivity<R>();
    rotations<R>();
    contract<R>();
    ranges<R>();
    compensation<R>(false);
    compensation<R>(true);
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(argc == 3, "usage: test_cc_triples FIXTURE types|mpfr");
        const auto cases = read_fixture(argv[1]);
        if (argv[2] == std::string("types")) {
            using R32 = std::type_identity_t<Binary32>;
            fixture<R32>(cases);
            fixture<ComplexBinary32>(cases);
            fixture<ComplexBinary64>(cases);
            closed_shell<R32>(cases);
            additivity<R32>();
            ranges<R32>();
            compensation<R32>(false);
            compensation<R32>(true);
            small_numerators<R32>();
            disjoint_maxima<R32>();
            contract<R32>();
            one_type<Real64>(cases);
            definitions<Real64>();
            definitions<ComplexBinary64>();
            small_numerators<Real64>();
            disjoint_maxima<Real64>();
            denominator_of_a_triple();
            denominator_beyond_the_range();
            driver_limit();
            without_triples<Real64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            one_type<std::type_identity_t<Binary128>>(cases);
#endif
        } else {
#if defined(MAHOQC_ENABLE_MPFR)
            using M = std::type_identity_t<MultiPrecision>;
            fixture<M>(cases);
            closed_shell_of_two_holes<M>();
            contract<M>();
            ranges<M>();
            compensation<M>(false);
            compensation<M>(true);
            rotations<M>();
#endif
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
