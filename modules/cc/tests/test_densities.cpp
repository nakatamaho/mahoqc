// The unrelaxed density correction, Theta and the connected blocks of CCSD:
// docs/verification/cc-gradients.md, "Part B". Against the exact fixture at the multipliers
// of CCSD and of CCSD(T), without the triples; the closed shell against the spin blocks; the
// numbering of the whole reference; refusals.
#include "../src/connected.hpp"
#include "multiplier_definition.hpp"
#include "multiplier_fixture.hpp"
#include "solver_model.hpp"

#include "mahoqc/cc/densities.hpp"

#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using linalg::Matrix;
using linalg::Tensor4;

constexpr Index no_limit = Index{1} << 40;

template <RealScalar R> R unit(Index functions) {
    return R(64) * math::from_integer<R>(functions) * scalar_traits<R>::epsilon();
}
template <RealScalar R> std::string shown(const R& x) {
    std::ostringstream out;
    out.precision(2);
    out << math::convert<Real64>(x);
    return out.str();
}

// The largest share of its limit that a difference needs.
template <RealScalar R> struct Shares {
    R factor;
    R most = R(0);
    Index weak = 0, all = 0; // elements that are not zero, and those of them whose limit is
                             // above a tenth of the element: there the wider types are evidence
    void compare(const R& x, const R& wanted, Real64 magnitude, const std::string& what) {
        const R off = math::abs(R(x - wanted)), limit = factor * math::convert<R>(magnitude);
        check(off <= limit, what + ": " + shown(x) + " instead of " + shown(wanted) + ", off by " +
                                shown(off) + ", limit " + shown(limit));
        if (wanted != R(0)) {
            ++all;
            weak += limit > math::abs(wanted) / R(10);
        }
        if (limit > R(0)) {
            most = math::max(most, R(off / limit));
        }
    }
};

template <RealScalar R> R value(const GradientCase::Elements& all, const std::vector<Index>& key) {
    const auto found = all.find(key);
    return found == all.end() ? R(0) : parse_decimal<R>(found->second);
}

// The whole reference with the numbering of the fixture.
template <RealScalar R> posthf::SpinReference<R> whole(const Problem<R>& p, bool summed) {
    posthf::SpinReference<R> r;
    r.spin_summed = summed;
    for (std::size_t s = 0; s < (summed ? 1U : 2U); ++s) {
        posthf::SpinOrbitals<R> spin;
        spin.coefficients = p.orbitals.c[s].clone();
        spin.occupied = p.orbitals.occupied[s];
        for (Index i = 0; i < spin.occupied; ++i) {
            (i < p.orbitals.frozen[s] ? spin.frozen : spin.active).push_back(i);
        }
        r.spins.push_back(std::move(spin));
    }
    return r;
}

// D(0) and Theta over all orbitals against the records; with `summed` twice those of alpha.
template <RealScalar R>
void against_fixture(const CorrelatedDensities<R>& d, const GradientCase& c, bool triples,
                     const SpinOrbitalMultipliers& scale, Shares<R>& shares,
                     const std::string& what) {
    const std::string model = triples ? "ccsd(t) " : "ccsd ";
    const R spins(d.spin_summed ? 2 : 1);
    check(d.spin_summed == (d.correction.size() == 1), what + ": sets");
    for (std::size_t s = 0; s < d.correction.size(); ++s) {
        const std::string spin = name_of(c.closed_shell ? 0 : s);
        const auto wanted = [&](const std::string& kind, const std::vector<Index>& key) -> R {
            const R all = value<R>(c.elements(kind + ' ' + model + spin), key);
            return triples ? R(all - value<R>(c.elements(kind + " triples " + spin), key)) : all;
        };
        const auto &m = d.correction[s], &theta = d.theta[s];
        const Index n = c.spaces[s].n;
        check(m.rows() == n && theta.rows() == c.functions && theta.columns() == n,
              what + ": shape");
        for (Index p = 0; p < n; ++p) {
            const Index at = scale.place(s, p);
            for (Index q = 0; q < n; ++q) {
                check(m(p, q) == m(q, p), what + ": symmetry");
                shares.compare(
                    m(p, q), spins * wanted("correction", {std::min(p, q), std::max(p, q)}),
                    math::convert<Real64>(spins) * scale.correction(at, scale.place(s, q)),
                    what + ": D");
            }
            for (Index mu = 0; mu < c.functions; ++mu) {
                shares.compare(theta(mu, p), spins * wanted("theta", {mu, p}),
                               math::convert<Real64>(spins) * scale.theta(mu, at),
                               what + ": Theta");
            }
        }
    }
}

// c(p, q, r, s) of CCG-EQ-017 over the active orbitals of the spins s and u, from the held
// blocks and the amplitudes. For the closed shell the block of unlike spins.
template <RealScalar R>
Tensor4<R> coefficients(const Amplitudes<R>& t, const Amplitudes<R>& l, const ConnectedBlocks<R>& b,
                        std::size_t s, std::size_t u) {
    const Spin x = spin_of(Index(s)), y = spin_of(Index(u));
    const bool closed = b.closed_shell, turned = s == 1 && u == 0;
    const auto [o1, v1] = t.counts(x);
    const auto [o2, v2] = t.counts(y);
    const auto doubles = [&](const Amplitudes<R>& z, Index a, Index c, Index i, Index j) {
        return turned ? z.doubles(y, x)(c, a, j, i) : z.doubles(x, y)(a, c, i, j);
    };
    const auto of_pairs = [&](const std::array<Tensor4<R>, 3>& z, Index k, Index i, Index h,
                              Index j) {
        return turned ? z[2](h, j, k, i) : z[s == u ? s : 2](k, i, h, j);
    };
    const auto ring = [&](std::size_t a, std::size_t c, Index k, Index e, Index f, Index j) {
        return closed ? b.ring[0][0](k, e, f, j) : b.ring[a][c](k, e, f, j);
    };
    // c(kbjc) with k, j of the spin a.
    const auto crossed = [&](std::size_t a, Index k, Index f, Index j, Index e) -> R {
        return closed   ? R(-b.exchange[0](k, e, f, j))
               : s == u ? R(-b.ring[s][s](k, e, f, j))
                        : R(-b.exchange[a](k, j, f, e));
    };
    const R weight = s == u ? R(1) / R(2) : R(1);
    Tensor4<R> c(o1 + v1, o2 + v2, o1 + v1, o2 + v2);
    for (Index k = 0; k < o1; ++k) {
        for (Index h = 0; h < o2; ++h) {
            for (Index i = 0; i < o1; ++i) {
                for (Index j = 0; j < o2; ++j) {
                    c(k, h, i, j) = of_pairs(b.holes, k, i, h, j);
                }
            }
            for (Index e = 0; e < v1; ++e) {
                for (Index f = 0; f < v2; ++f) {
                    c(o1 + e, o2 + f, k, h) = doubles(l, e, f, k, h);
                    c(k, h, o1 + e, o2 + f) = of_pairs(b.pairs, k, e, h, f);
                    for (Index i = 0; i < o1; ++i) {
                        c(k, h, i, o2 + f) -= l.singles(x)(e, i) * doubles(t, e, f, k, h);
                    }
                    for (Index j = 0; j < o2; ++j) {
                        c(k, h, o1 + e, j) -= l.singles(y)(f, j) * doubles(t, e, f, k, h);
                    }
                    for (Index a = 0; a < v1; ++a) { // c(akcd), k being h here
                        c(o1 + a, h, o1 + e, o2 + f) += l.singles(x)(a, k) * doubles(t, e, f, k, h);
                    }
                    for (Index a = 0; a < v2; ++a) {
                        c(k, o2 + a, o1 + e, o2 + f) += l.singles(y)(a, h) * doubles(t, e, f, k, h);
                    }
                    for (Index a = 0; a < v1; ++a) {
                        for (Index d = 0; d < v2; ++d) {
                            c(o1 + a, o2 + d, o1 + e, o2 + f) +=
                                weight * doubles(l, a, d, k, h) * doubles(t, e, f, k, h);
                        }
                    }
                }
            }
        }
    }
    for (Index k = 0; k < o1; ++k) {
        for (Index f = 0; f < v2; ++f) {
            for (Index j = 0; j < o2; ++j) {
                for (Index e = 0; e < v1; ++e) {
                    c(k, o2 + f, o1 + e, j) = ring(s, u, k, e, f, j);
                }
            }
            for (Index j = 0; j < o1; ++j) {
                for (Index e = 0; e < v2; ++e) {
                    c(k, o2 + f, j, o2 + e) = crossed(s, k, f, j, e);
                }
            }
        }
    }
    for (Index k = 0; k < o2; ++k) { // the same with the electrons exchanged
        for (Index f = 0; f < v1; ++f) {
            for (Index j = 0; j < o1; ++j) {
                for (Index e = 0; e < v2; ++e) {
                    c(o1 + f, k, j, o2 + e) = ring(u, s, k, e, f, j);
                }
            }
            for (Index j = 0; j < o2; ++j) {
                for (Index e = 0; e < v1; ++e) {
                    c(o1 + f, k, o1 + e, j) = crossed(u, k, f, j, e);
                }
            }
        }
    }
    return c;
}

// One index after the other: the sum over p' of M(p, p') z(p', q, r, s), M first and third for
// the first electron.
template <RealScalar R>
Tensor4<R> transformed(const Tensor4<R>& z, const std::array<const Matrix<R>*, 4>& by) {
    Tensor4<R> now = copy(z);
    for (const Matrix<R>* const m : by) {
        Tensor4<R> next(now.dimension(1), now.dimension(2), now.dimension(3), now.dimension(0));
        const Index rest = now.size() / m->rows();
        for (Index p = 0; p < m->rows(); ++p) {
            for (Index q = 0; q < m->rows(); ++q) {
                for (Index i = 0; (*m)(p, q) != R(0) && i < rest; ++i) {
                    next.data()[i + rest * p] += (*m)(p, q) * now.data()[q + m->rows() * i];
                }
            }
        }
        now = std::move(next);
    }
    return now;
}

// The matrices of CCG-EQ-012 over the active orbitals of one spin.
template <RealScalar R> struct OrderOne {
    Matrix<R> x, y, single, dressed;
    OrderOne(const Matrix<R>& t1, linalg::ConstMatrixView<R> d)
        : x(d.rows(), d.rows()), y(d.rows(), d.rows()), single(d.rows(), d.rows()),
          dressed(d.rows(), d.rows()) {
        const Index m = d.rows(), o = t1.columns();
        for (Index p = 0; p < m; ++p) {
            x(p, p) = y(p, p) = R(1);
        }
        for (Index i = 0; i < o; ++i) {
            for (Index a = 0; a < t1.rows(); ++a) {
                x(i, o + a) = -t1(a, i);
                y(o + a, i) = single(i, o + a) = t1(a, i);
            }
        }
        for (Index i = 0; i < m * m * m * m; ++i) {
            const Index p = i % m, q = i / m % m, a = i / (m * m) % m, b = i / (m * m * m);
            dressed(p, q) += x(p, a) * d(a, b) * y(q, b);
        }
    }
};

// CCG-EQ-026 and 013 from the held blocks against the records `connected ccsd`.
template <RealScalar R>
void blocks_of_gamma(const GradientCase& c, const Amplitudes<R>& t, const Amplitudes<R>& l,
                     const ConnectedBlocks<R>& b, const SpinOrbitalMultipliers& scale,
                     Shares<R>& shares, const std::string& what) {
    cc::detail::Counter counter(no_limit, no_limit);
    const auto d = cc::detail::dressed_density(t, l, counter);
    std::vector<OrderOne<R>> one;
    for (std::size_t s = 0; s < d.size(); ++s) {
        const auto [o, v] = t.counts(spin_of(Index(s)));
        one.emplace_back(t.singles(spin_of(Index(s))),
                         linalg::ConstMatrixView<R>(d[s].data(), o + v, o + v, o + v));
    }
    for (const auto& [s, u] : {std::array<std::size_t, 2>{0, 0}, {1, 1}, {0, 1}}) {
        if (c.closed_shell && s == 1) {
            continue;
        }
        auto z = b.closed_shell ? coefficients(t, l, b, 0, 1) : coefficients(t, l, b, s, u);
        const Index m1 = z.dimension(0), m2 = z.dimension(1);
        if (b.closed_shell && s == u) { // c(pqrs) - c(pqsr)
            const auto mixed = copy(z);
            for (Index i = 0; i < z.size(); ++i) {
                z.data()[i] -= mixed(i % m1, i / m1 % m1, i / (m1 * m1 * m1), i / (m1 * m1) % m1);
            }
        }
        const auto &first = one[b.closed_shell ? 0 : s], &second = one[b.closed_shell ? 0 : u];
        const auto bar = transformed<R>(z, {&first.x, &second.x, &first.y, &second.y});
        const auto product = [](const OrderOne<R>& e, const OrderOne<R>& f, Index p, Index r,
                                Index q, Index h) -> R {
            return e.single(p, r) * f.single(q, h) + e.dressed(p, r) * f.single(q, h) +
                   e.single(p, r) * f.dressed(q, h);
        };
        const auto all = [&](Index p, Index q, Index r, Index h) -> R {
            R x = bar(p, q, r, h) + product(first, second, p, r, q, h);
            if (s == u) {
                x -= product(first, second, p, h, q, r);
            }
            return x;
        };
        const std::string key_of = "connected ccsd " + name_of(s) + ' ' + name_of(u);
        const auto& wanted = c.elements(key_of);
        const Index f1 = c.spaces[s].frozen, f2 = c.spaces[u].frozen;
        std::size_t seen = 0;
        for (Index i = 0; i < m1 * m2 * m1 * m2; ++i) {
            const Index p = i % m1, q = i / m1 % m2, r = i / (m1 * m2) % m1, h = i / (m1 * m2 * m1);
            if (std::pair(p, q) > std::pair(r, h) || (s == u && (p >= q || r >= h))) {
                continue;
            }
            const std::vector<Index> key{p + f1, q + f2, r + f1, h + f2};
            seen += wanted.contains(key);
            shares.compare(R((all(p, q, r, h) + all(r, h, p, q)) / R(2)), value<R>(wanted, key),
                           scale.connected(scale.place(s, key[0]), scale.place(u, key[1]),
                                           scale.place(s, key[2]), scale.place(u, key[3])),
                           what + ": connected part");
        }
        check(seen == wanted.size(), what + ": records of the connected part");
    }
}

template <RealScalar R> void fixture(const std::vector<GradientCase>& cases) {
    for (const GradientCase& c : cases) {
        const auto p = problem_of<R>(c);
        const AoBackend<R> backend(p.h.view(), p.eri());
        const auto space = p.space(backend);
        for (const bool triples : {false, true}) {
            const std::string model = triples ? "ccsd(t)" : "ccsd", what = c.name + ' ' + model;
            const std::string one = "lambda1 " + model, two = "lambda2 " + model;
            const auto lambda = amplitudes_of<R>(c, one, two);
            const SpinOrbitalMultipliers scale(p, lambda, true);
            Shares<R> shares{unit<R>(c.functions)}, gamma{shares.factor};
            const auto run = [&](const ReferenceSpace<R>& over, const Amplitudes<R>& t,
                                 const Amplitudes<R>& l, const std::string& form) {
                const auto blocks = connected_blocks(over, t, l);
                if (!triples) {
                    blocks_of_gamma(c, t, l, blocks, scale, gamma, what + form);
                }
                const auto d =
                    correlated_densities(over, backend, t, l, blocks, nullptr, no_limit, 0);
                against_fixture(over_all_orbitals(d, whole(p, over.closed_shell)), c, triples,
                                scale, shares, what + form);
                return over_all_orbitals(d, whole(p, c.closed_shell));
            };
            const auto both = run(space, p.t, lambda, "");
            if (c.closed_shell) {
                against_fixture(both, c, triples, scale, shares, what + ", sum over the spins");
                run(reduced(space), reduced(p.t), reduced(lambda), ", closed shell");
            }
            std::cout << scalar_traits<R>::name << ' ' << what << ": " << shown(shares.most)
                      << " of the limit; connected part " << shown(gamma.most)
                      << "; weak limits: " << shares.weak << " of " << shares.all << " and "
                      << gamma.weak << " of " << gamma.all << '\n';
        }
    }
}

// Four holes and five particles, arbitrary amplitudes; exchange of the electrons in the
// blocks; the definition over spin orbitals for D(0).
void larger_model() {
    using R = Real64;
    auto p = closed_problem<R>(9, {4, 5}, 0, 71);
    for (Index k = 0; k < p.w.size(); ++k) {
        p.w.data()[k] /= R(3);
    }
    const AoBackend<R> backend(p.h.view(), p.eri());
    const auto space = p.space(backend);
    const auto l = random_closed<R>({4, 5}, 72);
    const auto t = reduced(p.t), both = expanded(l);
    const auto closed_space = reduced(space);
    const auto one = connected_blocks(closed_space, t, l), two = connected_blocks(space, p.t, both);
    const auto a = correlated_densities(closed_space, backend, t, l, one, nullptr, no_limit, 0);
    const auto b = correlated_densities(space, backend, p.t, both, two, nullptr, no_limit, 0);
    const SpinOrbitalMultipliers scale(p, both, true), definition(p, both, false);
    Shares<R> shares{R(2 * unit<R>(9))}, direct{unit<R>(9)};
    for (Index q = 0; q < 9; ++q) {
        const Index at = scale.place(0, q);
        for (Index r = 0; r < 9; ++r) {
            shares.compare(a.correction[0](r, q), b.correction[0](r, q) + b.correction[1](r, q),
                           2 * scale.correction(scale.place(0, r), at), "larger model: D");
            direct.compare(b.correction[1](r, q),
                           definition.correction(scale.place(1, r), scale.place(1, q)),
                           scale.correction(scale.place(1, r), scale.place(1, q)),
                           "larger model: definition of D");
            shares.compare(a.theta[0](r, q), b.theta[0](r, q) + b.theta[1](r, q),
                           2 * scale.theta(r, at), "larger model: Theta");
            direct.compare(b.theta[0](r, q), definition.theta(r, at), scale.theta(r, at),
                           "larger model: definition of Theta");
        }
    }
    const auto symmetric = [](const Tensor4<R>& x) {
        const Index n = x.dimension(0) * x.dimension(1);
        for (Index i = 0; i < n * n; ++i) {
            check(x.data()[i] == x.data()[i / n + n * (i % n)], "exchange of the electrons");
        }
    };
    for (const Tensor4<R>* x : {&one.holes[2], &one.pairs[2], &two.holes[0], &two.holes[1],
                                &two.pairs[0], &two.pairs[1]}) {
        check(x->size() > 0, "larger model: blocks");
        symmetric(*x);
    }
    check(one.bytes() == 8 * (3 * 400 + 256) &&
              two.bytes() == 8 * (4 * 400 + 2 * 16 * 25 + 3 * 256 + 3 * 400),
          "bytes of the blocks");
    std::cout << "4 holes, 5 particles: both forms " << shown(shares.most)
              << " of the limit, definition " << shown(direct.most) << '\n';
}

void requests_and_refusals() {
    using R = Real64;
    const auto p = closed_problem<R>(5, {2, 3}, 0, 81);
    const DenseBackend<R> dense(p.h.view(), p.w);
    const auto blocks = p.space(dense);
    const auto closed = reduced(blocks);
    const auto t = reduced(p.t);
    const auto one = connected_blocks(closed, t, t), two = connected_blocks(blocks, p.t, p.t);
    const auto form = [&](const auto& space, const auto& at, const auto& held,
                          Index limit = no_limit, Index waiting = 0) {
        return correlated_densities(space, dense, at, at, held, nullptr, limit, waiting);
    };
    auto before = dense.requests();
    form(closed, t, one);
    auto now = dense.requests();
    check(now.free_row - before.free_row == 20 && now.two_electron - before.two_electron == 2 &&
              now.pair_ladder - before.pair_ladder == 4 && now.fock == before.fock &&
              now.block == before.block,
          "requests: closed shell");
    before = now;
    form(blocks, p.t, two);
    now = dense.requests();
    check(now.free_row - before.free_row == 80 && now.two_electron - before.two_electron == 2 &&
              now.pair_ladder - before.pair_ladder == 8,
          "requests: spin blocks");

    refuses([&] { form(closed, t, two); }, "are mixed");
    refuses([&] { form(blocks, t, two); }, "are mixed");
    refuses([&] { connected_blocks(blocks, p.t, t); }, "are mixed");
    const auto smaller = closed_problem<R>(5, {2, 2}, 0, 81);
    const auto other = connected_blocks(smaller.space(dense), smaller.t, smaller.t);
    refuses([&] { form(blocks, p.t, other); }, "shape of the connected blocks");
    const auto* const triples = reinterpret_cast<const TriplesDerivative<R>*>(&other);
    refuses([&] { correlated_densities(blocks, dense, p.t, p.t, two, triples, no_limit, 0); },
            "triples are not there");
    auto broken = connected_blocks(blocks, p.t, p.t);
    broken.holes[0].data()[0] = math::adjacent(scalar_traits<R>::largest(), true);
    fails([&] { form(blocks, p.t, broken); }, ErrorKind::numerical_failure,
          "nonfinite connected block");

    const auto d = form(blocks, p.t, two);
    refuses([&] { over_all_orbitals(d, whole(smaller, false)); }, "of another reference");
    refuses([&] { over_all_orbitals(form(closed, t, one), whole(p, false)); },
            "of another reference");

    // Empty blocks where there are excitations, of one spin alone too, do not pass for zeros.
    ConnectedBlocks<R> empty;
    refuses([&] { form(blocks, p.t, empty); }, "shape of the connected blocks");
    refuses([&] { form(closed, t, empty); }, "are mixed");
    empty.closed_shell = true;
    refuses([&] { form(closed, t, empty); }, "shape of the connected blocks");
    empty.closed_shell = false;
    for (const auto& [a, b] : {std::pair{OrbitalCounts{4, 0}, OrbitalCounts{1, 3}},
                               std::pair{OrbitalCounts{1, 3}, OrbitalCounts{0, 4}}}) {
        const auto q = integer_problem<R>(4, {a, b}, {0, 0}, 91);
        const DenseBackend<R> one_spin(q.h.view(), q.w);
        const auto space = q.space(one_spin);
        refuses(
            [&] { correlated_densities(space, one_spin, q.t, q.t, empty, nullptr, no_limit, 0); },
            "shape of the connected blocks");
    }

    // Without an excitation: no block, zeros, whatever the limit, and no request.
    for (const auto& [a, b] : {std::pair{OrbitalCounts{0, 4}, OrbitalCounts{4, 0}},
                               std::pair{OrbitalCounts{4, 0}, OrbitalCounts{4, 0}}}) {
        const auto q = integer_problem<R>(4, {a, b}, {0, 0}, 91);
        const DenseBackend<R> none(q.h.view(), q.w);
        const auto space = q.space(none);
        const auto start = none.requests().fock;
        const auto nothing = connected_blocks(space, q.t, q.t);
        check(nothing.bytes() == 0 && !nothing.closed_shell, "no excitation: blocks");
        const auto zero = correlated_densities(space, none, q.t, q.t, nothing, nullptr, 0, 0);
        const auto shaped = cc::detail::zero_blocks(q.t, true);
        refuses([&] { correlated_densities(space, none, q.t, q.t, shaped, nullptr, 0, 0); },
                "without an excitation");
        for (std::size_t s = 0; s < 2; ++s) {
            for (Index k = 0; k < 16; ++k) {
                check(zero.correction[s].data()[k] == 0 && zero.theta[s].data()[k] == 0,
                      "no excitation");
            }
        }
        check(none.requests().fock == start && none.requests().free_row == 0 &&
                  none.requests().two_electron == 0,
              "no excitation: requests");
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(argc == 3, "usage: test_cc_densities FIXTURE binary32|binary64|binary128|mpfr");
        const auto cases = read_gradient_fixture(argv[1]);
        const std::string_view type = argv[2];
        if (type == "binary32") {
            fixture<std::type_identity_t<Binary32>>(cases);
        } else if (type == "binary64") {
            fixture<Real64>(cases);
            larger_model();
            requests_and_refusals();
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (type == "binary128") {
            fixture<std::type_identity_t<Binary128>>(cases);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (type == "mpfr") {
            fixture<std::type_identity_t<MultiPrecision>>(cases);
#endif
        } else {
            check(false, "unknown type");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
