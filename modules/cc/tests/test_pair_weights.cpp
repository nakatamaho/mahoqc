// The nonseparable weight over basis functions, CCG-EQ-065 and 066, every block of the stream
// against a dense sum with bare coefficients: docs/verification/cc-gradients.md, "Part D". The part
// of CCSD of that sum comes from amplitudes and multipliers over spin orbitals, by
// multiplier_definition.hpp; that of the triples from their weights, which the tests of part C
// compare with the fixture. Then what the stream refuses.
#include "closed_model.hpp"
#include "molecule.hpp"
#include "multiplier_definition.hpp"

#include "mahoqc/cc/gradient_plan.hpp"
#include "mahoqc/cc/multipliers.hpp"
#include "mahoqc/cc/pair_weights.hpp"

#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;

constexpr Index no_limit = Index{1} << 40;
std::size_t at(Index i) { return static_cast<std::size_t>(i); }

// Four hydrogen atoms without symmetry, and water with a d shell.
Recipe hydrogens(bool singlet) {
    Recipe r = recipe("h4");
    r.n_alpha = singlet ? 2 : 3;
    r.n_beta = singlet ? 2 : 1;
    r.method = singlet ? scf::Method::rhf : scf::Method::uhf;
    return r;
}
Recipe water() {
    return {"water with a d shell",
            {{"O", {"0.02", "0.04", "0"}},
             {"H", {"1.80", "0.06", "0.19"}},
             {"H", {"-0.47", "1.70", "0.10"}}},
            {{0, 0, "40"},
             {0, 0, "6"},
             {0, 0, "0.8"},
             {0, 1, "1.1"},
             {0, 2, "0.9"},
             {1, 0, "0.5"},
             {2, 0, "0.5"}},
            0,
            5,
            5,
            scf::Method::rhf,
            1};
}

// The type of the dense sum: guard digits for binary32.
template <RealScalar R> using Wide = std::conditional_t<std::same_as<R, Binary32>, Binary64, R>;

template <RealScalar V, RealScalar R> V widened(const R& x) {
    if constexpr (std::same_as<R, V>) {
        return x;
    } else {
        return math::convert<V>(x);
    }
}

// The weight by definition, or with the magnitude of every factor. For the weights of the triples
// the latter contains the turn between bare and dressed coefficients at every place.
template <RealScalar V> class DenseWeight {
  public:
    template <RealScalar R>
    DenseWeight(const Problem<R>& p, const Amplitudes<R>& lambda, const TriplesWeights<R>* triples,
                bool magnitudes)
        : n_(p.h.rows()), magnitudes_(magnitudes) {
        const DenseMultipliers<V> ccsd(p, lambda, magnitudes);
        const Index m = ccsd.size();
        std::vector<V> x(at(m * m * m * m)); // (p, r, q, s) of (p r|q s)
        const auto place = [m](Index a, Index b, Index c, Index d) -> std::size_t {
            return at(a + m * (b + m * (c + m * d)));
        };
        const auto spin = [&](Index a) { return ccsd.orbital(a).spin; };
        for (Index i = 0; i < m * m * m * m; ++i) {
            const Index a = i % m, b = i / m % m, c = i / (m * m) % m, d = i / (m * m * m);
            if (spin(a) == spin(b) && spin(c) == spin(d)) {
                x[at(i)] = ccsd.connected(a, c, b, d) / V(2);
            }
        }
        std::vector<V> coefficients(at(n_ * m));
        for (Index q = 0; q < m; ++q) {
            const auto [s, number] = ccsd.orbital(q);
            for (Index mu = 0; mu < n_; ++mu) {
                coefficients[at(mu + n_ * q)] = taken(p.orbitals.c[s](mu, number));
            }
        }
        weight_ = over_functions(std::move(x), coefficients, m);
        if (triples != nullptr && triples->bytes() > 0) {
            std::vector<V> y(at(m * m * m * m));
            add_weights(p, *triples, ccsd, y, place);
            if (magnitudes) {
                std::vector<V> turned = coefficients;
                for (Index q = 0; q < m; ++q) {
                    for (Index r = 0; r < m; ++r) {
                        const bool hole = q < ccsd.occupied();
                        if (spin(q) != spin(r) || hole == (r < ccsd.occupied())) {
                            continue;
                        }
                        const V t = single(p, ccsd, hole ? q : r, hole ? r : q);
                        for (Index mu = 0; mu < n_; ++mu) {
                            turned[at(mu + n_ * q)] += t * coefficients[at(mu + n_ * r)];
                        }
                    }
                }
                coefficients = std::move(turned);
            }
            const auto z = over_functions(std::move(y), coefficients, m);
            for (std::size_t i = 0; i < z.size(); ++i) {
                weight_[i] += z[i];
            }
        }
    }
    // The mean over the eight permutations.
    V operator()(Index mu, Index nu, Index la, Index ka) const {
        V sum(0);
        for (const auto& [a, b] : {std::pair{mu, nu}, std::pair{nu, mu}}) {
            for (const auto& [c, d] : {std::pair{la, ka}, std::pair{ka, la}}) {
                sum += element(a, b, c, d) + element(c, d, a, b);
            }
        }
        return sum / V(8);
    }

  private:
    template <RealScalar R> V taken(const R& x) const {
        const V y = widened<V>(x);
        return magnitudes_ ? V(math::abs(y)) : y;
    }
    const V& element(Index a, Index b, Index c, Index d) const {
        return weight_[at(a + n_ * (b + n_ * (c + n_ * d)))];
    }
    template <RealScalar R>
    V single(const Problem<R>& p, const DenseMultipliers<V>& ccsd, Index i, Index a) const {
        const auto [s, hole] = ccsd.orbital(i);
        const Index frozen = p.orbitals.frozen[s];
        return hole < frozen ? V(0)
                             : taken(p.t.singles(spin_of(Index(s)))(
                                   ccsd.orbital(a).number - p.orbitals.occupied[s], hole - frozen));
    }
    // The weights of CCG-EQ-052 at the place of their integral. Those of the closed shell are sums
    // over the spins and stand at alpha beta.
    template <RealScalar R, typename Place>
    void add_weights(const Problem<R>& p, const TriplesWeights<R>& w,
                     const DenseMultipliers<V>& ccsd, std::vector<V>& to,
                     const Place& place) const {
        const bool full = w.storage() == WeightStorage::full;
        for (std::size_t s = 0; s < 2; ++s) {
            for (std::size_t u = 0; u < 2; ++u) {
                if (w.closed_shell() && !(s == 0 && u == 1)) {
                    continue;
                }
                const Spin one = spin_of(Index(s)), two = spin_of(Index(u));
                const auto [o1, v1] = w.counts(one);
                const auto [o2, v2] = w.counts(two);
                const auto hole = [&](std::size_t z, Index i) -> Index {
                    return ccsd.place(z, p.orbitals.frozen[z] + i);
                };
                const auto part = [&](std::size_t z, Index a) -> Index {
                    return ccsd.place(z, p.orbitals.occupied[z] + a);
                };
                const auto get = [&](std::span<const R> x, Index i, Index j, Index size,
                                     Index rest) -> V {
                    const Index at_pair = full ? i + size * j : TriplesWeights<R>::pair(i, j, size),
                                layer = full ? size * size : size * (size + 1) / 2;
                    return x.empty() ? V(0) : taken(x[at(at_pair + layer * rest)]);
                };
                for (Index i = 0; i < o2; ++i) {
                    for (Index c = 0; c < v2; ++c) {
                        for (Index b = 0; b < v1; ++b) {
                            for (Index d = 0; d < v1; ++d) {
                                to[place(part(s, b), part(s, d), part(u, c), hole(u, i))] +=
                                    get(w.g(one, two), b, d, v1, c + v2 * i);
                            }
                        }
                        for (Index l = 0; l < o1; ++l) {
                            for (Index j = 0; j < o1; ++j) {
                                to[place(hole(s, l), hole(s, j), hole(u, i), part(u, c))] +=
                                    get(w.h(one, two), l, j, o1, i + o2 * c);
                            }
                            for (Index b = 0; b < v1 && !(s == 1 && u == 0); ++b) {
                                const auto k = w.k(one, two);
                                const V x = k.empty()
                                                ? V(0)
                                                : taken(k[at(l + o1 * (b + v1 * (i + o2 * c)))]);
                                // alpha beta stands for beta alpha, whose mean is the same
                                to[place(hole(s, l), part(s, b), hole(u, i), part(u, c))] +=
                                    s != u && !w.closed_shell() ? V(V(2) * x) : x;
                            }
                        }
                    }
                }
            }
        }
    }
    // Each place in turn, the new index last.
    std::vector<V> over_functions(std::vector<V> now, const std::vector<V>& c, Index m) const {
        for (int k = 0; k < 4; ++k) {
            const Index rest = std::ssize(now) / m;
            std::vector<V> next(at(rest * n_));
            for (Index mu = 0; mu < n_; ++mu) {
                for (Index i = 0; i < rest; ++i) {
                    V sum(0);
                    for (Index q = 0; q < m; ++q) {
                        const V& x = now[at(q + m * i)];
                        if (x != V(0)) {
                            sum += c[at(mu + n_ * q)] * x;
                        }
                    }
                    next[at(i + rest * mu)] = sum;
                }
            }
            now = std::move(next);
        }
        return now;
    }

    Index n_;
    bool magnitudes_;
    std::vector<V> weight_; // (mu, nu, la, ka)
};

template <RealScalar R> std::vector<posthf::ShellRange> shells_of(const Molecular<R>& m) {
    std::vector<posthf::ShellRange> out;
    const auto kind = basis::FunctionKind::spherical;
    for (Index i = 0; i < std::ssize(m.set.shells()); ++i) {
        out.push_back(
            {m.set.first_function(i, kind), 2 * m.set.shells()[at(i)].angular_momentum + Index{1}});
    }
    return out;
}

// The amplitudes, multipliers and triples of a molecule in the form of its space. The weight is
// defined for any of them, so that the wide types need not converge to their last digits.
template <RealScalar R> struct Solved {
    const ReferenceSpace<R>& space;
    Amplitudes<R> t, lambda;
    std::optional<TriplesDerivative<R>> triples;
    ConnectedBlocks<R> blocks;

    Solved(const Molecular<R>& m, GradientModel model, WeightStorage storage)
        : space(m.space()), t(solve<R>(space, m.backend, loose(SolverOptions<R>{})).amplitudes),
          lambda(t.counts(alpha)) {
        if (model == GradientModel::ccsd_t) {
            triples.emplace(triples_derivative<R>(space, m.backend, t, storage, no_limit, 0,
                                                  R(pass_limit_factor)));
        }
        lambda = std::move(solve_multipliers<R>(space, m.backend, t,
                                                triples ? &triples->source : nullptr,
                                                loose(MultiplierOptions<R>{}), 0)
                               .lambda);
        blocks = connected_blocks<R>(space, t, lambda);
    }
    const TriplesWeights<R>* weights() const { return triples ? &triples->weights : nullptr; }

  private:
    template <typename Options> static Options loose(Options o) {
        o.residual = math::max(o.residual, power_of_two<R>(-36));
        if constexpr (requires { o.energy_change; }) {
            o.energy_change = math::max(o.energy_change, power_of_two<R>(-36));
        }
        return o;
    }
};

template <RealScalar R> Real64 largest(std::span<const R> x) {
    Real64 most = 0;
    for (const R& value : x) {
        most = std::max(most, math::convert<Real64>(R(math::abs(value))));
    }
    return most;
}
// The singles, and the weights of every pair of spins, are not zero.
template <RealScalar R> void not_trivial(const Solved<R>& x, const std::string& what) {
    for (const Spin s : {alpha, beta}) {
        const auto& t = x.t.singles(s);
        check(largest<R>({t.data(), at(t.rows() * t.columns())}) > power_of_two<Real64>(-13),
              what + ": no singles, the case shows nothing");
    }
    if (x.weights() == nullptr) {
        return;
    }
    Real64 g = 0, h = 0, k = 0;
    for (const Spin s : {alpha, beta}) {
        for (const Spin u : {alpha, beta}) {
            g = std::max(g, largest<R>(x.weights()->g(s, u)));
            h = std::max(h, largest<R>(x.weights()->h(s, u)));
            if (s == u || s == alpha) {
                k = std::max(k, largest<R>(x.weights()->k(s, u)));
            }
        }
    }
    const Real64 least = power_of_two<Real64>(-20);
    check(g > least && h > least && k > least, what + ": no weights of the triples");
}

template <RealScalar R>
void against_definition(const Molecular<R>& m, GradientModel model, WeightStorage storage,
                        const std::string& what) {
    using V = Wide<R>;
    const Solved<R> x(m, model, storage);
    not_trivial(x, what);
    const Index n = m.data.one_electron.overlap.rows();
    const auto shells = shells_of(m);
    // All orbitals of the determinant in the order of the space.
    Problem<R> p{linalg::Matrix<R>(n, n),
                 linalg::Tensor4<R>(n, n, n, n),
                 {},
                 x.t.closed_shell() ? expanded(x.t)
                                    : Amplitudes<R>(x.t.counts(alpha), x.t.counts(beta)),
                 R(0)};
    const auto lambda = [&]() -> Amplitudes<R> {
        if (x.t.closed_shell()) {
            return expanded(x.lambda);
        }
        const auto copied = [](const Amplitudes<R>& from) {
            Amplitudes<R> to(from.counts(alpha), from.counts(beta));
            for (const Spin s : {alpha, beta}) {
                to.singles(s) = from.singles(s).clone();
                for (const Spin u : {s, beta}) {
                    to.doubles(s, u) = copy(from.doubles(s, u));
                }
            }
            return to;
        };
        p.t = copied(x.t);
        return copied(x.lambda);
    }();
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& c = x.space.spin(spin_of(Index(s)));
        // Frozen orbitals have no element of the weight.
        const auto [o, v] = c.counts();
        linalg::Matrix<R> all(n, o + v);
        for (Index q = 0; q < o + v; ++q) {
            for (Index mu = 0; mu < n; ++mu) {
                all(mu, q) = q < o ? c.occupied(mu, q) : c.virtuals(mu, q - o);
            }
        }
        p.orbitals.c[s] = std::move(all);
        p.orbitals.occupied[s] = o;
        p.orbitals.frozen[s] = 0;
    }
    const DenseWeight<V> wanted(p, lambda, x.weights(), false);
    const DenseWeight<Real64> sizes(p, lambda, x.weights(), true);
    PairWeights<R> pairs(x.space, x.t, x.lambda, x.blocks, x.weights(), shells, no_limit);
    check(!pairs.empty(), what + ": an empty stream");
    const Real64 unit =
        64 * static_cast<Binary64>(n) * math::convert<Real64>(scalar_traits<R>::epsilon());
    Real64 share = 0, most = 0;
    Index weak = 0, all = 0;
    for (Index i = std::ssize(shells) - 1; i >= 0; --i) { // any order of the shells
        pairs.begin(i);
        const Index upto = shells[at(i)].first + shells[at(i)].size;
        for (Index j = 0; j <= i; ++j) {
            const auto [second, width] = shells[at(j)];
            std::vector<R> block(at(shells[at(i)].size * width * upto * upto));
            pairs.fill(j, block);
            const Index inner = shells[at(i)].size * width;
            std::size_t next = 0;
            for (Index ka = 0; ka < upto; ++ka) {
                for (Index la = 0; la < upto; ++la) {
                    for (Index pair = 0; pair < inner; ++pair) { // exact in the last pair alone
                        check(block[at(pair + inner * (la + upto * ka))] ==
                                  block[at(pair + inner * (ka + upto * la))],
                              what + ": the last two functions exchanged");
                    }
                    for (Index nu = 0; nu < width; ++nu) {
                        for (Index mu = shells[at(i)].first; mu < upto; ++mu, ++next) {
                            const V value = wanted(mu, second + nu, la, ka);
                            const Real64 off = math::convert<Real64>(
                                             V(math::abs(V(widened<V>(block[next]) - value)))),
                                         size = math::convert<Real64>(V(math::abs(value))),
                                         limit = unit * sizes(mu, second + nu, la, ka);
                            check(off <= limit, what + ": a weight is off by " +
                                                    std::to_string(off) + ", limit " +
                                                    std::to_string(limit));
                            most = std::max(most, size);
                            share = limit > 0 ? std::max(share, off / limit) : share;
                            ++all;
                            weak += limit > size / 10;
                        }
                    }
                }
            }
        }
    }
    std::cout << what << ", " << scalar_traits<R>::name << ": largest share of the budget " << share
              << ", largest weight " << most << ", " << weak << " of " << all
              << " with a budget above a tenth, " << pairs.peak_bytes() << " of "
              << pairs.plan().peak_bytes << " bytes\n";
}

// `only`: closed, blocks or triplet; empty: all of them.
template <RealScalar R> void hydrogen_cases(std::string_view only = "") {
    using enum GradientModel;
    for (const std::string_view part : {"closed", "blocks", "triplet"}) {
        if (!only.empty() && only != part) {
            continue;
        }
        const Recipe r = hydrogens(part != "triplet");
        const Molecular<R> m(
            r, Setup{r.method, 0, false,
                     part == "closed" ? Formulation::closed_shell : Formulation::spin_orbital});
        const std::string what = part == "closed"   ? "singlet, closed shell, "
                                 : part == "blocks" ? "singlet, "
                                                    : "triplet, ";
        against_definition<R>(m, ccsd, WeightStorage::averaged, what + "CCSD");
        against_definition<R>(m, ccsd_t, WeightStorage::averaged, what + "CCSD(T)");
        if (only.empty()) { // in the binary types
            against_definition<R>(m, ccsd_t, WeightStorage::full, what + "CCSD(T), full weights");
        }
    }
}

void refusals() {
    using R = Real64;
    const Recipe r = hydrogens(true);
    const Molecular<R> m(r, Setup{r.method, 0, false, Formulation::closed_shell});
    const Solved<R> x(m, GradientModel::ccsd_t, WeightStorage::averaged);
    const auto shells = shells_of(m);
    const auto make = [&](std::span<const posthf::ShellRange> s, const ConnectedBlocks<R>& blocks,
                          const TriplesWeights<R>* w, Index limit) {
        return
            [&, s, w, limit] { PairWeights<R>(x.space, x.t, x.lambda, blocks, w, s, limit, 100); };
    };
    using enum ErrorKind;
    auto gap = shells;
    gap.pop_back();
    fails(make(gap, x.blocks, nullptr, no_limit), internal_error, "shells of another basis");
    fails(make(shells, ConnectedBlocks<R>{}, nullptr, no_limit), internal_error, "blocks");
    const TriplesWeights<R> none, other(WeightStorage::averaged, false, {2, 4}, {2, 4});
    fails(make(shells, x.blocks, &none, no_limit), internal_error, "no weights");
    fails(make(shells, x.blocks, &other, no_limit), internal_error, "closed shell");
    PairWeights<R> pairs(x.space, x.t, x.lambda, x.blocks, x.weights(), shells, no_limit, 100);
    const Index least = pairs.plan().peak_bytes;
    fails(make(shells, x.blocks, x.weights(), least - 1), invalid_input,
          "CC contraction phase needs " + std::to_string(least) + " bytes");
    PairWeights<R> tight(x.space, x.t, x.lambda, x.blocks, x.weights(), shells, least, 100);
    std::vector<R> block(1), same(1);
    fails([&] { pairs.fill(0, block); }, internal_error, "pair");
    fails([&] { pairs.begin(std::ssize(shells)); }, internal_error, "shell");
    pairs.begin(0);
    tight.begin(0);
    pairs.fill(0, block);
    tight.fill(0, same);
    check(block == same, "a weight depends on the limit");
    fails([&] { pairs.fill(1, block); }, internal_error, "pair");
    block.emplace_back();
    fails([&] { pairs.fill(0, block); }, internal_error, "block");
}
} // namespace

// Usage: test_cc_pair_weights binary32|binary64|binary128 | mpfr closed|blocks|triplet
int main(int argc, char** argv) {
    try {
        check(argc == 2 || argc == 3, "usage: test_cc_pair_weights TYPE [PART]");
        const std::string_view type = argv[1];
        establish_numerical_context({.mpfr_precision_bits = 256});
        if (type == "binary32") {
            hydrogen_cases<Binary32>();
        } else if (type == "binary64") {
            hydrogen_cases<Binary64>();
            const Recipe r = water();
            const Molecular<Real64> m(r, Setup{r.method, 1, false, Formulation::closed_shell});
            against_definition<Real64>(m, GradientModel::ccsd, WeightStorage::averaged,
                                       "water, CCSD");
            against_definition<Real64>(m, GradientModel::ccsd_t, WeightStorage::averaged,
                                       "water, CCSD(T)");
            refusals();
        }
#if defined(MAHOQC_ENABLE_BINARY128)
        else if (type == "binary128") {
            hydrogen_cases<Binary128>();
        }
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        else if (type == "mpfr") {
            check(argc == 3, "mpfr runs in parts");
            hydrogen_cases<MultiPrecision>(argv[2]);
        }
#endif
        else {
            check(false, "no such type");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
