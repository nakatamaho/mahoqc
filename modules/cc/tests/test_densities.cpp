// The unrelaxed density correction and Theta of CCSD and CCSD(T), and the connected blocks of
// CCSD: docs/verification/cc-gradients.md, "Part B" and "Parts B and C together". Against the
// exact fixture at its amplitudes and multipliers, for CCSD(T) without and with the triples;
// the whole chain from the energies on; the closed shell against the spin blocks; the
// numbering of the whole reference; refusals.
#include "../src/connected.hpp"
#include "multiplier_definition.hpp"
#include "multiplier_fixture.hpp"
#include "solver_model.hpp"
#include "triples_sums.hpp"

#include "mahoqc/cc/densities.hpp"
#include "mahoqc/cc/multipliers.hpp"
#include "mahoqc/cc/triples_gradient.hpp"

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

// The magnitudes of D(0) and Theta of one spin over all its orbitals, with those of the
// triples or without.
struct Scale {
    const SpinOrbitalMultipliers& ccsd;
    const TriplesBlocks<Real64>* triples;
    std::array<Index, 2> frozen;

    Real64 correction(std::size_t s, Index p, Index q) const {
        const Index core = frozen[s];
        return ccsd.correction(ccsd.place(s, p), ccsd.place(s, q)) +
               (triples != nullptr && p >= core && q >= core
                    ? triples->density[s](p - core, q - core)
                    : 0);
    }
    Real64 theta(std::size_t s, Index mu, Index p) const {
        const Index core = frozen[s];
        return ccsd.theta(mu, ccsd.place(s, p)) +
               (triples != nullptr && p >= core ? triples->theta[s](mu, p - core) : 0);
    }
};

// Which part of the records a result is.
enum class Part { ccsd, without_triples, all };

// D(0) and Theta over all orbitals against the records; with `summed` twice those of alpha.
template <RealScalar R, typename Sizes>
void against_fixture(const CorrelatedDensities<R>& d, const GradientCase& c, Part part,
                     const Sizes& scale, Shares<R>& shares, const std::string& what) {
    const std::string model = part == Part::ccsd ? "ccsd " : "ccsd(t) ";
    const R spins(d.spin_summed ? 2 : 1);
    check(d.spin_summed == (d.correction.size() == 1), what + ": sets");
    for (std::size_t s = 0; s < d.correction.size(); ++s) {
        const std::string spin = name_of(c.closed_shell ? 0 : s);
        const auto wanted = [&](const std::string& kind, const std::vector<Index>& key) -> R {
            const R all = value<R>(c.elements(kind + ' ' + model + spin), key);
            return part == Part::without_triples
                       ? R(all - value<R>(c.elements(kind + " triples " + spin), key))
                       : all;
        };
        const auto &m = d.correction[s], &theta = d.theta[s];
        const Index n = c.spaces[s].n;
        check(m.rows() == n && theta.rows() == c.functions && theta.columns() == n,
              what + ": shape");
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q < n; ++q) {
                check(m(p, q) == m(q, p), what + ": symmetry");
                shares.compare(
                    m(p, q), spins * wanted("correction", {std::min(p, q), std::max(p, q)}),
                    math::convert<Real64>(spins) * scale.correction(s, p, q), what + ": D");
            }
            for (Index mu = 0; mu < c.functions; ++mu) {
                shares.compare(theta(mu, p), spins * wanted("theta", {mu, p}),
                               math::convert<Real64>(spins) * scale.theta(s, mu, p),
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

constexpr Index factor = 64; // of the limit of the two passes, as in every program

// Averaged and full weights: the same D(0), and the same Theta within the budget.
template <RealScalar R>
void same_storage(const std::array<CorrelatedDensities<R>, 2>& d, const Scale& scale,
                  Shares<R>& shares, const std::string& what) {
    const auto &a = d[0], &b = d[1];
    for (std::size_t s = 0; s < a.theta.size(); ++s) {
        check(equal<R>(a.correction[s].view(), b.correction[s].view()), what + ": storage, D");
        for (Index p = 0; p < a.theta[s].columns(); ++p) {
            for (Index mu = 0; mu < a.theta[s].rows(); ++mu) {
                shares.compare(a.theta[s](mu, p), b.theta[s](mu, p),
                               (a.spin_summed ? 2 : 1) * scale.theta(s, mu, p),
                               what + ": Theta of both storages");
            }
        }
    }
}

template <RealScalar R> void fixture(const std::vector<GradientCase>& cases) {
    for (const GradientCase& c : cases) {
        const auto p = problem_of<R>(c);
        const AoBackend<R> backend(p.h.view(), p.eri());
        const auto space = p.space(backend);
        const Magnitudes<R> of_triples(space, p.eri(), p.t);
        for (const bool triples : {false, true}) {
            const std::string model = triples ? "ccsd(t)" : "ccsd", what = c.name + ' ' + model;
            const std::string one = "lambda1 " + model, two = "lambda2 " + model;
            const auto lambda = amplitudes_of<R>(c, one, two);
            const SpinOrbitalMultipliers scale(p, lambda, true);
            const Scale ccsd{scale, nullptr, p.orbitals.frozen},
                whole_model{scale, &of_triples.blocks, p.orbitals.frozen};
            Shares<R> shares{unit<R>(c.functions)}, gamma{shares.factor}, all{shares.factor},
                storages{shares.factor};
            const auto run = [&](const ReferenceSpace<R>& over, const Amplitudes<R>& t,
                                 const Amplitudes<R>& l, const std::string& form) {
                const auto orbitals = whole(p, over.closed_shell), sum = whole(p, c.closed_shell);
                const auto blocks = connected_blocks(over, t, l);
                if (!triples) {
                    blocks_of_gamma(c, t, l, blocks, scale, gamma, what + form);
                }
                const Part part = triples ? Part::without_triples : Part::ccsd;
                const auto d =
                    correlated_densities(over, backend, t, l, blocks, nullptr, no_limit, 0);
                against_fixture(over_all_orbitals(d, orbitals), c, part, ccsd, shares, what + form);
                against_fixture(over_all_orbitals(d, sum), c, part, ccsd, shares,
                                what + form + ", summed");
                if (!triples) {
                    return;
                }
                std::array<CorrelatedDensities<R>, 2> both;
                for (const auto storage : {WeightStorage::averaged, WeightStorage::full}) {
                    const auto x = triples_derivative<R>(over, backend, t, storage, no_limit, 0,
                                                         math::from_integer<R>(factor));
                    auto e = correlated_densities(over, backend, t, l, blocks, &x, no_limit, 0);
                    auto& to = both[storage == WeightStorage::full];
                    to = over_all_orbitals(e, orbitals);
                    against_fixture(to, c, Part::all, whole_model, all, what + form + ", all");
                    against_fixture(over_all_orbitals(e, sum), c, Part::all, whole_model, all,
                                    what + form + ", all, summed");
                }
                same_storage(both, whole_model, storages, what + form);
            };
            run(space, p.t, lambda, "");
            if (c.closed_shell) {
                run(reduced(space), reduced(p.t), reduced(lambda), ", closed shell");
            }
            std::cout << scalar_traits<R>::name << ' ' << what << ": " << shown(shares.most)
                      << " of the limit; connected part " << shown(gamma.most)
                      << "; weak limits: " << shares.weak << " of " << shares.all << " and "
                      << gamma.weak << " of " << gamma.all << '\n';
            if (triples) {
                std::cout << scalar_traits<R>::name << ' ' << what
                          << " with the triples: " << shown(all.most)
                          << " of the limit; both storages " << shown(storages.most)
                          << "; weak limits: " << all.weak << " of " << all.all << '\n';
            }
        }
    }
}

// The steps of the common run, docs/design/cc-gradients.md, for CCSD(T) or CCSD. Without a
// triple there is no source.
template <RealScalar R> struct Run {
    Amplitudes<R> t, lambda;
    R correction{};
    bool source = false;
    CorrelatedDensities<R> densities;
};
template <RealScalar R>
Run<R> steps(const ReferenceSpace<R>& space, const ContractionBackend<R>& backend, bool triples) {
    auto t = solve(space, backend).amplitudes;
    std::optional<TriplesDerivative<R>> x;
    if (triples) {
        x = triples_derivative<R>(space, backend, t, WeightStorage::averaged, no_limit, 0,
                                  math::from_integer<R>(factor));
    }
    const bool source = x && x->smallest_denominator.has_value();
    auto lambda = solve_multipliers(space, backend, t, source ? &x->source : nullptr,
                                    MultiplierOptions<R>{}, 0)
                      .lambda;
    if (x) { // released, as in the common run
        x->source = space.closed_shell ? Amplitudes<R>(OrbitalCounts{0, 0})
                                       : Amplitudes<R>(OrbitalCounts{0, 0}, OrbitalCounts{0, 0});
    }
    const auto blocks = connected_blocks(space, t, lambda);
    CorrelatedDensities<R> d =
        correlated_densities(space, backend, t, lambda, blocks, x ? &*x : nullptr, no_limit, 0);
    const R energy = x ? x->correction : R(0);
    return {std::move(t), std::move(lambda), energy, source, std::move(d)};
}

// |x| + more for every element.
template <RealScalar R> Amplitudes<R> enlarged(const Amplitudes<R>& x, const R& more) {
    auto r = cc::detail::zero_like(x);
    const auto fill = [&more](const R* from, Index size, R* to) {
        for (Index k = 0; k < size; ++k) {
            to[k] = R(math::abs(from[k])) + more;
        }
    };
    for (const Spin s : {alpha, beta}) {
        const auto& m = x.singles(s);
        fill(m.data(), m.rows() * m.columns(), r.singles(s).data());
    }
    for (const auto& [s, u] : cc::detail::kernel::held_pairs) {
        fill(x.doubles(s, u).data(), x.doubles(s, u).size(), r.doubles(s, u).data());
    }
    return r;
}

// The limit of a density whose t and lambda are each off by at most `more`: the magnitudes are
// polynomials without a negative coefficient, so that their growth bounds the change; to it
// the rounding budget is added.
struct Moved {
    Scale at, moved;
    Real64 unit;
    Real64 limit(Real64 here, Real64 there) const { return (there - here) + unit * there; }
    Real64 correction(std::size_t s, Index p, Index q) const {
        return limit(at.correction(s, p, q), moved.correction(s, p, q));
    }
    Real64 theta(std::size_t s, Index mu, Index p) const {
        return limit(at.theta(s, mu, p), moved.theta(s, mu, p));
    }
};

// The largest difference, whatever the form of each.
template <RealScalar R> R apart(const Amplitudes<R>& x, const Amplitudes<R>& y) {
    if (x.closed_shell()) {
        return apart(expanded(x), y);
    }
    return y.closed_shell() ? largest_difference(x, expanded(y)) : largest_difference(x, y);
}

// From the energies to the densities of CCSD(T) in both forms, against the fixture. The limit
// of t and lambda is that of the plan for a solved lambda, with the thresholds of both.
void chain(const std::vector<GradientCase>& cases) {
    using R = Real64;
    for (const GradientCase& c : cases) {
        const auto p = problem_of<R>(c);
        const AoBackend<R> backend(p.h.view(), p.eri());
        const auto space = p.space(backend);
        const auto lambda = amplitudes_of<R>(c, "lambda1 ccsd(t)", "lambda2 ccsd(t)");
        const auto source = amplitudes_of<R>(c, "source1", "source2");
        const SpinOrbitalMultipliers scale(p, lambda, true);
        R gap = scalar_traits<R>::largest(), largest = scale.largest_eta();
        cc::detail::SpinBlocks<R>(space).for_each_denominator(
            [&](const cc::detail::Position&, const R& d) { gap = std::min(gap, -d); });
        compare(source, source, [&](const char*, const R& x, const R&) {
            largest = std::max(largest, math::abs(x));
        });
        const R thresholds = SolverOptions<R>{}.residual + MultiplierOptions<R>{}.residual;
        const R off = 100 * (thresholds + unit<R>(c.functions) * largest) / gap;

        auto q = problem_of<R>(c);
        q.t = enlarged(p.t, off);
        const SpinOrbitalMultipliers further(q, enlarged(lambda, off), true);
        const Magnitudes<R> triples(space, p.eri(), p.t), more(space, p.eri(), q.t);
        const Moved limits{{scale, &triples.blocks, p.orbitals.frozen},
                           {further, &more.blocks, p.orbitals.frozen},
                           unit<R>(c.functions)};
        const auto energy = [](const Budgets& b) -> R { return b.connected + b.singles + b.fock; };
        const R energy_limit = limits.limit(energy(triples.sums), energy(more.sums));
        const R record = value<R>(c.elements("energy triples"), {});

        // The part of the triples has to be far above the limits, or nothing is shown of it.
        R visible = 0;
        for (std::size_t s = 0; s < 2; ++s) {
            const std::string of = "theta triples " + name_of(c.closed_shell ? 0 : s);
            for (const auto& [k, x] : c.elements(of)) {
                visible =
                    std::max(visible, math::abs(parse_decimal<R>(x)) / limits.theta(s, k[0], k[1]));
            }
        }
        check(visible > 100, c.name + ": chain, limits too wide, " + shown(visible));
        for (const bool closed : {false, true}) {
            if (closed && !c.closed_shell) {
                continue;
            }
            const std::string what = c.name + (closed ? ", closed shell" : "") + ", chain";
            const auto r = steps(closed ? reduced(space) : p.space(backend), backend, true);
            const R of_t = apart(r.t, p.t), of_lambda = apart(r.lambda, lambda);
            check(r.source && of_t <= off && of_lambda <= off,
                  what + ": amplitudes off by " + shown(of_t) + " and " + shown(of_lambda));
            check(math::abs(r.correction - record) <= energy_limit, what + ": E(T)");
            Shares<R> shares{1};
            against_fixture(over_all_orbitals(r.densities, whole(p, closed)), c, Part::all, limits,
                            shares, what);
            std::cout << what << ": t and lambda off by " << shown(of_t) << " and "
                      << shown(of_lambda) << ", limit " << shown(off) << "; E(T) "
                      << shown(math::abs(r.correction - record) / energy_limit) << ", densities "
                      << shown(shares.most) << " of the limit; Theta of the triples up to "
                      << shown(visible) << " limits\n";
        }
    }
    // Two electrons: no triple, no source, and every number that of CCSD.
    const Chain<R> two(5, 1, 1, true);
    const auto same = [&](const ReferenceSpace<R>& space) {
        const auto a = steps(space, two.backend, true), b = steps(space, two.backend, false);
        check(!a.source && a.correction == 0 && apart(a.lambda, b.lambda) == 0,
              "chain without a triple");
        for (std::size_t s = 0; s < a.densities.theta.size(); ++s) {
            check(equal<R>(a.densities.correction[s].view(), b.densities.correction[s].view()) &&
                      equal<R>(a.densities.theta[s].view(), b.densities.theta[s].view()),
                  "chain without a triple: densities");
        }
    };
    same(two.space);
    same(reduced(two.space));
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
    auto space = p.space(backend);
    for (auto& c : space.spins) { // levels for the triples; the integers give none
        for (Index q = 0; q < c.energies.size(); ++q) {
            c.energies(q) = R(q < 4 ? q - 5 : q - 2);
        }
    }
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
    // The same with the triples.
    const Magnitudes<R> of_triples(space, p.eri(), p.t);
    const Scale all{scale, &of_triples.blocks, {0, 0}};
    Shares<R> with{shares.factor};
    const auto of_closed = triples_derivative<R>(closed_space, backend, t, WeightStorage::averaged,
                                                 no_limit, 0, factor),
               of_blocks = triples_derivative<R>(space, backend, p.t, WeightStorage::averaged,
                                                 no_limit, 0, factor);
    const auto e = correlated_densities(closed_space, backend, t, l, one, &of_closed, no_limit, 0),
               f = correlated_densities(space, backend, p.t, both, two, &of_blocks, no_limit, 0);
    for (Index q = 0; q < 9; ++q) {
        for (Index r = 0; r < 9; ++r) {
            with.compare(e.correction[0](r, q), f.correction[0](r, q) + f.correction[1](r, q),
                         2 * all.correction(0, r, q), "larger model, triples: D");
            with.compare(e.theta[0](r, q), f.theta[0](r, q) + f.theta[1](r, q),
                         2 * all.theta(0, r, q), "larger model, triples: Theta");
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
              << " of the limit, definition " << shown(direct.most) << "; with the triples "
              << shown(with.most) << '\n';
}

// What correlated_densities() accepts from the triples. The numbers themselves do not matter.
void contributions() {
    using R = Real64;
    const auto p = integer_problem<R>(6, {{{3, 3}, {2, 3}}}, {0, 0}, 85);
    const DenseBackend<R> backend(p.h.view(), p.w);
    auto space = p.space(backend);
    const auto levels = [](ReferenceSpace<R>& of) {
        for (auto& c : of.spins) {
            for (Index q = 0; q < c.energies.size(); ++q) {
                c.energies(q) = R(q < c.counts().occupied ? -1 : 1);
            }
        }
    };
    levels(space);
    const auto derivative = [&backend](const ReferenceSpace<R>& of, const Amplitudes<R>& t) {
        return triples_derivative<R>(of, backend, t, WeightStorage::averaged, no_limit, 0, factor);
    };
    const auto form = [&backend](const ReferenceSpace<R>& of, const Amplitudes<R>& t,
                                 const TriplesDerivative<R>* x) {
        return correlated_densities(of, backend, t, t, connected_blocks(of, t, t), x, no_limit, 0);
    };
    const auto good = derivative(space, p.t);
    const auto before = backend.requests();
    form(space, p.t, &good);
    const auto now = backend.requests();
    // Eight for each of the four ordered pairs of spins.
    check(now.free_row - before.free_row == 80 + 32 && now.hole_slice == before.hole_slice,
          "triples: requests");

    const auto broken = [&](const std::string& text, auto&& change,
                            ErrorKind kind = ErrorKind::internal_error) {
        auto x = derivative(space, p.t);
        change(x);
        fails([&] { form(space, p.t, &x); }, kind, text);
    };
    const R infinity = math::adjacent(scalar_traits<R>::largest(), true);
    const OrbitalCounts a{3, 3}, b{2, 3};
    using Weights = TriplesWeights<R>;
    constexpr auto averaged = WeightStorage::averaged;
    broken("no weights for a space with triples", [](auto& x) { x.weights = Weights(); });
    broken("other orbitals", [&](auto& x) { x.weights = Weights(averaged, false, b, a); });
    broken("are mixed", [&](auto& x) { x.weights = Weights(averaged, true, a, a); });
    broken("number of the triples densities", [](auto& x) { x.density.clear(); });
    broken("shape of the triples density", [](auto& x) { x.density[1] = Matrix<R>(); });
    broken("symmetry of the triples density", [](auto& x) { x.density[0](0, 1) += 1; });
    broken("symmetry of the triples weights", [](auto& x) { x.weights.k(beta, beta)[1] += 1; });
    broken("belongs to other amplitudes", [&](auto& x) { x.source = Amplitudes<R>(a, a); });
    broken("belongs to other amplitudes", [&](auto& x) { x.source = Amplitudes<R>(a); });
    broken(
        "nonfinite triples density", [&](auto& x) { x.density[1](0, 0) = infinity; },
        ErrorKind::numerical_failure);
    broken(
        "nonfinite triples weight", [&](auto& x) { x.weights.g(alpha, beta)[0] = infinity; },
        ErrorKind::numerical_failure);

    // Spaces with excitations and no triple, and with neither: what the triples hand over is
    // accepted and changes nothing; anything else is refused.
    for (const auto& [o, v] : {std::pair{Index{1}, Index{3}}, std::pair{Index{4}, Index{0}}}) {
        const auto q = closed_problem<R>(6, {o, v}, 0, 86);
        auto open = q.space(backend);
        levels(open);
        const auto closed = reduced(open);
        const auto t = reduced(q.t);
        const auto test = [&](const ReferenceSpace<R>& of, const Amplitudes<R>& at) {
            const auto nothing = derivative(of, at);
            const auto x = form(of, at, &nothing), y = form(of, at, nullptr);
            for (std::size_t s = 0; s < x.theta.size(); ++s) {
                check(equal<R>(x.correction[s].view(), y.correction[s].view()) &&
                          equal<R>(x.theta[s].view(), y.theta[s].view()),
                      "no triple: another number");
            }
            const auto wrong = [&](const std::string& text, auto&& change) {
                auto z = derivative(of, at);
                change(z);
                refuses([&] { form(of, at, &z); }, text);
            };
            wrong("density without a triple", [](auto& z) { z.density[0](0, 0) = 1; });
            wrong("shape of the triples density", [](auto& z) { z.density[0] = Matrix<R>(); });
            wrong("number of the triples densities", [](auto& z) { z.density.clear(); });
            wrong(of.closed_shell ? "are mixed" : "other orbitals",
                  [&](auto& z) { z.weights = Weights(averaged, false, a, b); });
            wrong("belongs to other amplitudes", [&](auto& z) {
                z.source = of.closed_shell ? Amplitudes<R>(a) : Amplitudes<R>(a, b);
            });
        };
        test(open, q.t);
        test(closed, t);
    }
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
            chain(cases);
            larger_model();
            requests_and_refusals();
            contributions();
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
