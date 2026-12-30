// The contributions of the triples to derivatives against the exact fixture, element by
// element; identities; closed shell against spin blocks; both passes; refusals; the plan. See
// docs/verification/cc-gradients.md, "Part C".
#include "../src/triples_gradient.hpp"
#include "triples_gradient_fixture.hpp"
#include "triples_limit.hpp"

#include <cstdlib>
#include <iostream>
#include <new>

namespace {
// The bytes asked for by operator new and not yet returned, and their maximum. One thread.
std::size_t requested = 0, most_requested = 0;
constexpr std::size_t header = alignof(std::max_align_t);
void give(void* p) noexcept {
    if (p != nullptr) {
        void* const base = static_cast<unsigned char*>(p) - header;
        requested -= *static_cast<const std::size_t*>(base);
        std::free(base);
    }
}
} // namespace

void* operator new(std::size_t size) {
    void* const base = std::malloc(size + header);
    if (base == nullptr) {
        throw std::bad_alloc();
    }
    ::new (base) std::size_t(size);
    requested += size;
    most_requested = std::max(most_requested, requested);
    return static_cast<unsigned char*>(base) + header;
}
void operator delete(void* p) noexcept { give(p); }
void operator delete(void* p, std::size_t) noexcept { give(p); }

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using cc::detail::evaluate_triples, cc::detail::element_bytes, cc::detail::triples_plan,
    cc::detail::plan_triples_gradient_closed_shell, cc::detail::plan_triples_gradient_spin_blocks;

constexpr Index any = std::numeric_limits<Index>::max();
constexpr int budget_factor = 64; // of every rounding budget
// Of the limit of the two passes, that of every program.
template <RealScalar R> R factor() { return R(pass_limit_factor); }

// The largest share of a limit that was seen for each kind of number.
class Shares {
  public:
    explicit Shares(std::string title) : title_(std::move(title)) {}
    void see(const std::string& what, const Real64& share, bool weak = false) {
        auto& s = all_[what];
        s.most = std::max(s.most, share);
        ++s.numbers;
        s.weak += weak;
    }
    ~Shares() {
        std::cout << title_ << ", largest share of the limit:";
        for (const auto& [what, s] : all_) {
            std::cout << ' ' << what << ' ' << s.most << " (" << s.numbers << " numbers";
            if (s.weak > 0) {
                std::cout << ", weak for " << s.weak;
            }
            std::cout << ");";
        }
        std::cout << '\n';
    }
    Shares(const Shares&) = delete;
    Shares& operator=(const Shares&) = delete;

  private:
    struct Seen {
        Real64 most = 0;
        Index numbers = 0, weak = 0;
    };
    std::string title_;
    std::map<std::string, Seen> all_;
};

template <RealScalar R> std::string shown(const R& x) {
    return math::is_finite(x) ? format_decimal(x) : "nonfinite";
}

// |x - y| <= 64 n e times the magnitudes.
template <RealScalar R> struct Compare {
    Shares& shares;
    std::string where;
    Index n;
    void operator()(const std::string& what, const R& x, const R& y, const Real64& size) const {
        const R limit = R(R(R(budget_factor) * math::from_integer<R>(n)) *
                          R(scalar_traits<R>::epsilon() * math::convert<R>(size)));
        const R off = math::abs(R(x - y));
        check(off <= limit, where + ": " + what + " is " + shown(x) + " instead of " + shown(y) +
                                ", limit " + shown(limit));
        if (limit > R(0)) {
            shares.see(what, math::convert<Real64>(R(off / limit)),
                       y != R(0) && R(R(10) * limit) > R(math::abs(y)));
        }
    }
};

template <RealScalar R>
void within(Shares& shares, const std::string& what, const R& x, const R& y, const R& limit) {
    const R off = math::abs(R(x - y));
    check(off <= limit,
          what + ": " + shown(x) + " and " + shown(y) + " differ by more than " + shown(limit));
    if (limit > R(0)) {
        shares.see(what.substr(what.rfind(':') + 1), math::convert<Real64>(R(off / limit)));
    }
}

// Pass 1 against M9, the sum and its parts, and pass 2 against pass 1.
template <RealScalar R>
void energies(Shares& shares, const std::string& name, const ReferenceSpace<R>& space,
              const ContractionBackend<R>& backend, const Amplitudes<R>& t,
              const TriplesDerivative<R>& r) {
    const auto m9 = evaluate_triples<R>(space, backend, t, any, {});
    within(shares, name + ":E(T)", r.correction, m9.correction, r.energy_limits[0]);
    within(shares, name + ":connected", r.connected, m9.connected, r.energy_limits[1]);
    within(shares, name + ":singles", r.singles, m9.singles, r.energy_limits[2]);
    within(shares, name + ":fock", r.fock, m9.fock, r.energy_limits[3]);
    within(shares, name + ":pass 2", r.second_energy, r.correction, r.energy_limits[0]);
}

template <RealScalar R> linalg::Matrix<R> transposed(const linalg::Matrix<R>& m) {
    linalg::Matrix<R> r(m.columns(), m.rows());
    for (Index j = 0; j < m.columns(); ++j) {
        for (Index i = 0; i < m.rows(); ++i) {
            r(j, i) = m(i, j);
        }
    }
    return r;
}

// The symmetries of the source, and of K for equal spins, that hold exactly.
template <RealScalar R>
void exact_symmetries(const std::string& name, const TriplesDerivative<R>& r) {
    const bool closed = r.source.closed_shell();
    for (const auto& [s, u] : cc::detail::kernel::held_pairs) {
        if (closed ? s == u : s != u) {
            continue;
        }
        const auto [o, v] = r.source.counts(s);
        const auto& d = r.source.doubles(s, u);
        const auto k = r.weights.k(s, u);
        each_double({o, v}, [&, o = o, v = v](Index a, Index b, Index i, Index j) {
            check(d(a, b, i, j) == d(b, a, j, i) && (closed || d(a, b, i, j) == R(-d(b, a, i, j))),
                  name + ": symmetry of the source");
            const Index p = i + o * a, q = j + o * b, x = o * v;
            check(k.empty() || k[static_cast<std::size_t>(p + x * q)] ==
                                   k[static_cast<std::size_t>(q + x * p)],
                  name + ": symmetry of K");
        });
    }
}

// Everything of one form with full and with averaged weights.
template <RealScalar R>
void compare_all(Shares& shares, Shares& passes, const std::string& name,
                 const ReferenceSpace<R>& space, const ContractionBackend<R>& backend,
                 const Amplitudes<R>& t, const TriplesBlocks<R>& wanted,
                 const TriplesBlocks<Real64>& budget) {
    const Index n = backend.basis_size();
    const auto full =
        triples_derivative<R>(space, backend, t, WeightStorage::full, any, 0, factor<R>());
    const auto half =
        triples_derivative<R>(space, backend, t, WeightStorage::averaged, any, 0, factor<R>());
    each_element(full.source, full.density, triples_theta(space, backend, full.weights),
                 full.weights, wanted, budget, Compare<R>{shares, name, n});
    TriplesBlocks<R> mean{cc::detail::zero_like(wanted.source), {}, {}, averaged(wanted.weights)};
    TriplesBlocks<Real64> mean_budget{
        cc::detail::zero_like(budget.source), {}, {}, averaged(budget.weights)};
    const auto copies = [](const auto& from, auto& to) {
        for (const Spin s : {alpha, beta}) {
            to.source.singles(s) = from.source.singles(s).clone();
        }
        for (const auto& [s, u] : cc::detail::kernel::held_pairs) {
            if (!from.source.closed_shell() || s != u) {
                const auto& d = from.source.doubles(s, u);
                std::copy_n(d.data(), d.size(), to.source.doubles(s, u).data());
            }
        }
        for (std::size_t s = 0; s < from.density.size(); ++s) {
            to.density.push_back(from.density[s].clone());
            to.theta.push_back(from.theta[s].clone());
        }
    };
    copies(wanted, mean);
    copies(budget, mean_budget);
    each_element(half.source, half.density, triples_theta(space, backend, half.weights),
                 half.weights, mean, mean_budget, Compare<R>{shares, name + ", averaged", n});
    check(full.correction == half.correction && full.second_energy == half.second_energy,
          name + ": the storage changes an energy");
    check(full.peak_bytes <= full.planned_bytes && half.peak_bytes <= half.planned_bytes &&
              half.planned_bytes <= full.planned_bytes,
          name + ": bytes");
    check(full.smallest_denominator.has_value() && *full.smallest_denominator > R(0),
          name + ": smallest denominator");
    // Symmetries that hold exactly.
    for (const auto& d : full.density) {
        const auto turned = transposed(d);
        check(equal<R>(d.view(), turned.view()), name + ": symmetry of the density");
    }
    exact_symmetries(name, full);
    energies(passes, name, space, backend, t, full);
}

// CCG-EQ-058 from the records of the spin sum.
template <RealScalar R> Amplitudes<R> closed_source(const GradientCase& c) {
    Amplitudes<R> s(c.active()[0]);
    const auto& of = c.spaces[0];
    const auto [o, v] = of.active();
    const Index core = of.frozen, first = of.occupied;
    for (Index i = 0; i < o; ++i) {
        for (Index a = 0; a < v; ++a) {
            s.singles(alpha)(a, i) =
                c.get<R>(key_of("closed-source1", {core + i, first + a})) / R(2);
        }
    }
    each_double(of.active(), [&](Index a, Index b, Index i, Index j) -> void {
        const auto bar = [&](Index e, Index f) -> R {
            return c.get<R>(key_of("closed-source2", {core + i, core + j, first + e, first + f}));
        };
        const R one = bar(a, b);
        s.doubles(alpha, beta)(a, b, i, j) = R(R(one + one) + bar(b, a)) / R(3);
    });
    return s;
}

// Remembers whether anything was asked for a spin.
template <RealScalar R> class Watching final : public Forwarding<R> {
  public:
    using Forwarding<R>::Forwarding;
    using View = typename Forwarding<R>::View;
    using Shapes = typename Forwarding<R>::Shapes;
    mutable bool beta_seen = false;
    mutable Index requests = 0;

  private:
    void see(Spin s, Spin u) const {
        beta_seen = beta_seen || s == beta || u == beta;
        ++requests;
    }
    void form_block(Spin s, Spin u, const std::array<Coefficient<R>, 4>& k, std::span<R> result,
                    std::span<R> work) const override {
        see(s, u);
        Forwarding<R>::form_block(s, u, k, result, work);
    }
    void form_slice(Spin s, Spin u, View b, View d, View c, View k, std::span<R> result,
                    std::span<R> work) const override {
        see(s, u);
        Forwarding<R>::form_slice(s, u, b, d, c, k, result, work);
    }
    void add_free_row(const FreeRowRequest<R>& request, linalg::MatrixView<R> result,
                      std::span<R> work) const override {
        see(request.sigma, request.tau);
        Forwarding<R>::add_free_row(request, result, work);
    }
};

template <RealScalar R> void fixture(const std::vector<GradientCase>& cases) {
    Shares shares("fixture"), passes("energies of the fixture");
    int open = 0, closed = 0;
    for (const GradientCase& c : cases) {
        const GradientInput<R> in(c);
        const AoBackend<R> ao(in.h.view(), in.eri);
        const Watching<R> backend(ao);
        const Magnitudes<R> budget(in.space, in.eri, in.t);
        compare_all(shares, passes, c.name, in.space, backend, in.t, in.wanted, budget.blocks);
        ++open;
        const auto r = triples_derivative<R>(in.space, backend, in.t, WeightStorage::averaged, any,
                                             0, factor<R>());
        within(passes, c.name + ":record", r.correction, in.energy, r.energy_limits[0]);
        if (c.name == "uhf-no-beta") {
            check(!backend.beta_seen && backend.requests > 0, c.name + ": a request with beta");
            check(r.weights.g(alpha, beta).empty() && r.weights.g(beta, alpha).empty() &&
                      r.weights.g(beta, beta).empty() && r.weights.k(alpha, beta).empty() &&
                      !r.weights.g(alpha, alpha).empty(),
                  c.name + ": blocks of beta");
            check(r.correction != R(0) && r.connected != R(0), c.name + ": zero");
        }
        if (c.method == "rhf") {
            auto wanted = spin_sum(in.wanted);
            wanted.source = closed_source<R>(c);
            const auto one = reduced(in.space);
            const auto t = reduced(in.t);
            compare_all(shares, passes, c.name + ", closed shell", one, ao, t, wanted,
                        spin_sum(budget.blocks));
            const auto e =
                triples_derivative<R>(one, ao, t, WeightStorage::averaged, any, 0, factor<R>());
            within(passes, c.name + ", closed shell:record", e.correction, in.energy,
                   e.energy_limits[0]);
            ++closed;
        }
    }
    check(open == 4 && closed == 1, "fixture: number of cases");
}

// Random data of ordinary size: integers divided by numbers that are no powers of two,
// semicanonical levels, and f_ia that is not zero.
template <RealScalar R> struct TriplesModel {
    Problem<R> p;
    AoBackend<R> backend;
    ReferenceSpace<R> space;

    TriplesModel(Index n, std::array<OrbitalCounts, 2> active, std::array<Index, 2> frozen,
                 std::uint32_t seed)
        : TriplesModel(integer_problem<R>(n, active, frozen, seed)) {}
    explicit TriplesModel(Problem<R>&& data)
        : p(scaled(std::move(data))), backend(p.h.view(), p.eri()), space(p.space(backend)) {
        for (std::size_t s = 0; s < 2; ++s) {
            auto& c = space.spins[s];
            const auto [o, v] = c.counts();
            for (Index q = 0; q < o + v; ++q) {
                const R step = R(math::from_integer<R>(q * q + q) / R(7));
                c.energies(q) = q < o ? R(step - R(o + 4)) : R(step + R(1));
                if (s == 1 && p.orbitals.occupied[0] != p.orbitals.occupied[1]) {
                    c.energies(q) += R(1) / R(9);
                }
                for (Index r = 0; r < o + v; ++r) {
                    c.fock(r, q) = (r < o) == (q < o) ? (r == q ? c.energies(q) : R(0))
                                                      : R(c.fock(r, q) / R(11));
                }
            }
        }
    }
    TriplesModel(const TriplesModel&) = delete;
    TriplesModel& operator=(const TriplesModel&) = delete;

  private:
    static Problem<R> scaled(Problem<R>&& p) {
        for (Index k = 0; k < p.w.size(); ++k) {
            p.w.data()[k] /= R(29);
        }
        for (const Spin s : {alpha, beta}) {
            auto& t = p.t.singles(s);
            for (Index k = 0; k < t.rows() * t.columns(); ++k) {
                t.data()[k] /= R(13);
            }
        }
        for (const auto& [s, u] : cc::detail::kernel::held_pairs) {
            auto& t = p.t.doubles(s, u);
            for (Index k = 0; k < t.size(); ++k) {
                t.data()[k] /= R(17);
            }
        }
        return std::move(p);
    }
};

// CCG-EQ-046 and CCG-EQ-047 for amplitudes that solve nothing.
template <RealScalar R> void identities(const TriplesModel<R>& m) {
    Shares shares("identities"), passes("energies of the model");
    const auto& t = m.p.t;
    const auto r =
        triples_derivative<R>(m.space, m.backend, t, WeightStorage::full, any, 0, factor<R>());
    energies(passes, "model", m.space, m.backend, t, r);
    exact_symmetries("model", r);
    const auto theta = triples_theta(m.space, m.backend, r.weights);
    const Magnitudes<R> b(m.space, m.p.eri(), t);
    const SpinList& l = b.list;
    const auto x = dense_of(l, r);
    const auto& y = b.sums.parts;
    const DenseAmplitudes<R> amplitudes(l, t, false);
    const DenseAmplitudes<Real64> sizes(l, t, true);
    const Compare<R> compare{shares, "identities", m.backend.basis_size()};
    const Index o = l.o, all = l.o + l.v;
    const auto size = [](const R& z) { return math::abs(math::convert<Real64>(z)); };

    // Over all active spin orbitals: f, D and Theta with an orbital as its row.
    Table<R> f({all, all}), d({all, all}), w({all, all});
    Table<Real64> fs({all, all}), ds({all, all}), ws({all, all});
    const auto place = [&](Index p) -> std::pair<std::size_t, Index> {
        const auto [s, number] = l.all[static_cast<std::size_t>(p)];
        return {s, p < o ? number : m.space.spins[s].counts().occupied + number};
    };
    for (Index p = 0; p < all; ++p) {
        const auto [s, i] = place(p);
        const auto& c = m.space.spins[s];
        for (Index q = 0; q < all; ++q) {
            const auto [u, j] = place(q);
            if (s != u) {
                continue;
            }
            f(p, q) = c.fock(i, j);
            d(p, q) = r.density[s](i, j);
            ds(p, q) = b.blocks.density[s](i, j);
            fs(p, q) = size(f(p, q));
            for (Index mu = 0; mu < c.occupied.rows(); ++mu) {
                const Index first = c.counts().occupied;
                const R one = i < first ? c.occupied(mu, i) : c.virtuals(mu, i - first);
                w(p, q) += one * theta[s](mu, j);
                ws(p, q) += size(one) * b.blocks.theta[s](mu, j);
            }
        }
    }
    const R two(2);
    std::array<R, 2> trace{};
    std::array<Real64, 2> trace_size{};
    R one(0), field(0), diagonal(0), whole(0), doubles(0);
    Real64 one_size = 0, field_size = 0, diagonal_size = 0, whole_size = 0, doubles_size = 0;
    for (Index p = 0; p < all; ++p) {
        const std::size_t s = place(p).first;
        trace[s] += d(p, p);
        trace_size[s] += ds(p, p);
        diagonal += d(p, p) * f(p, p);
        diagonal_size += ds(p, p) * fs(p, p);
        whole += w(p, p) / R(4);
        whole_size += ws(p, p) / 4;
    }
    for (Index i = 0; i < o; ++i) {
        for (Index a = 0; a < l.v; ++a) {
            one += x.s1(i, a) * amplitudes.one(i, a);
            one_size += y.s1(i, a) * sizes.one(i, a);
            field += two * d(i, o + a) * f(i, o + a);
            field_size += 2 * ds(i, o + a) * fs(i, o + a);
            for (Index j = 0; j < o; ++j) {
                for (Index e = 0; e < l.v; ++e) {
                    doubles += x.s2(i, j, a, e) * amplitudes.two(i, j, a, e) / R(4);
                    doubles_size += y.s2(i, j, a, e) * sizes.two(i, j, a, e) / 4;
                }
            }
        }
    }
    const auto& e = b.sums;
    compare("trace alpha", trace[0], R(0), trace_size[0]);
    compare("trace beta", trace[1], R(0), trace_size[1]);
    compare("s1 t1", one, r.singles, one_size + e.singles);
    compare("D f", diagonal, R(-r.correction), diagonal_size + e.connected + e.singles + e.fock);
    compare("D_ia f_ia", field, r.fock, field_size + e.fock);
    compare("s2 t2", doubles, R(two * r.connected + r.singles + two * r.fock),
            doubles_size + 2 * e.connected + e.singles + 2 * e.fock);
    compare("Gamma V", whole, R(two * R(r.connected + r.singles) + r.fock),
            whole_size + 2 * e.connected + 2 * e.singles + e.fock);
    check(r.singles != R(0) && r.fock != R(0) && r.connected != R(0), "identities: nothing there");

    // CCG-EQ-048, for two holes or two particles.
    const auto sources = [&](const auto& s, const auto& a, Index p, Index q) {
        std::remove_cvref_t<decltype(s.s1(0, 0))> sum(0);
        const bool holes = p < o;
        if (holes) {
            for (Index c = 0; c < l.v; ++c) {
                sum += a.one(p, c) * s.s1(q, c);
                for (Index j = 0; j < o; ++j) {
                    for (Index g = 0; g < l.v; ++g) {
                        sum += a.two(p, j, c, g) * s.s2(q, j, c, g) / 2;
                    }
                }
            }
        } else {
            for (Index i = 0; i < o; ++i) {
                sum += a.one(i, p - o) * s.s1(i, q - o);
                for (Index j = 0; j < o; ++j) {
                    for (Index g = 0; g < l.v; ++g) {
                        sum += a.two(i, j, p - o, g) * s.s2(i, j, q - o, g) / 2;
                    }
                }
            }
        }
        return sum;
    };
    R largest(0);
    for (Index p = 0; p < all; ++p) {
        for (Index q = 0; q < p; ++q) {
            if ((p < o) != (q < o) || place(p).first != place(q).first) {
                continue;
            }
            R sum = w(p, q) - w(q, p);
            Real64 limit = ws(p, q) + ws(q, p);
            for (Index k = 0; k < all; ++k) {
                sum += two * R(f(p, k) * d(k, q) - d(p, k) * f(k, q));
                limit += 2 * (fs(p, k) * ds(k, q) + ds(p, k) * fs(k, q));
            }
            largest = math::max(largest, R(math::abs(R(two * d(p, q) * R(f(p, p) - f(q, q))))));
            sum += sources(x, amplitudes, p, q) - sources(x, amplitudes, q, p);
            limit += sources(y, sizes, p, q) + sources(y, sizes, q, p);
            compare("rotation", sum, R(0), limit);
        }
    }
    check(largest > R(1) / R(100000), "identities: the off-diagonal density is not tested");
}

// The closed shell against the spin blocks of the same data.
template <RealScalar R> void forms(const TriplesModel<R>& m) {
    Shares shares("closed shell and spin blocks"), passes("their energies");
    const auto closed = reduced(m.space);
    const auto t = reduced(m.p.t);
    const auto a =
        triples_derivative<R>(closed, m.backend, t, WeightStorage::full, any, 0, factor<R>());
    const auto b =
        triples_derivative<R>(m.space, m.backend, m.p.t, WeightStorage::full, any, 0, factor<R>());
    energies(passes, "closed shell", closed, m.backend, t, a);
    energies(passes, "spin blocks", m.space, m.backend, m.p.t, b);
    within(passes, "forms", a.correction, b.correction, R(a.energy_limits[0] + b.energy_limits[0]));
    TriplesBlocks<R> both{
        cc::detail::zero_like(b.source), {}, triples_theta(m.space, m.backend, b.weights), {}};
    for (const auto& d : b.density) {
        both.density.push_back(d.clone());
    }
    for (const Spin s : {alpha, beta}) {
        both.source.singles(s) = b.source.singles(s).clone();
    }
    const auto& d = b.source.doubles(alpha, beta);
    std::copy_n(d.data(), d.size(), both.source.doubles(alpha, beta).data());
    both.weights = TriplesWeights<R>(WeightStorage::full, false, t.counts(alpha), t.counts(alpha));
    for (const Spin s : {alpha, beta}) {
        for (const Spin u : {alpha, beta}) {
            std::ranges::copy(b.weights.g(s, u), both.weights.g(s, u).begin());
            std::ranges::copy(b.weights.h(s, u), both.weights.h(s, u).begin());
            if (s == u || s == alpha) {
                std::ranges::copy(b.weights.k(s, u), both.weights.k(s, u).begin());
            }
        }
    }
    const Magnitudes<R> budget(m.space, m.p.eri(), m.p.t);
    auto size = spin_sum(budget.blocks);
    // The sum of both budgets.
    const auto twice = [](auto&& all) {
        for (auto& x : all) {
            x *= 2;
        }
    };
    const auto matrix = [](auto& x) -> std::span<Real64> {
        return std::span(x.data(), static_cast<std::size_t>(x.rows() * x.columns()));
    };
    twice(matrix(size.source.singles(alpha)));
    auto& sd = size.source.doubles(alpha, beta);
    twice(std::span(sd.data(), static_cast<std::size_t>(sd.size())));
    twice(matrix(size.density[0]));
    twice(matrix(size.theta[0]));
    twice(size.weights.g(alpha, beta));
    twice(size.weights.h(alpha, beta));
    twice(size.weights.k(alpha, beta));
    each_element(a.source, a.density, triples_theta(closed, m.backend, a.weights), a.weights,
                 spin_sum(both), size, Compare<R>{shares, "forms", m.backend.basis_size()});
}

// One triple with U = -2 W up to rounding, so that y vanishes and the energy does not; the
// Hamiltonian times 2^k, for which W W leaves the range of the type and the energy does not.
template <RealScalar R> void cancellation() {
    const int digits = static_cast<int>(scalar_traits<R>::precision());
    const int far = digits == 24 ? 80 : digits == 53 ? 540 : digits == 113 ? 8300 : 0;
    for (const int k : far == 0 ? std::vector{0} : std::vector{0, far, -far}) {
        auto p = integer_problem<R>(6, {{{3, 3}, {0, 1}}}, {0, 0}, 81);
        for (Index e = 0; e < p.w.size(); ++e) {
            p.w.data()[e] /= R(7);
        }
        for (Index e = 0; e < p.t.doubles(alpha, alpha).size(); ++e) {
            p.t.doubles(alpha, alpha).data()[e] /= R(13);
        }
        for (Index e = 0; e < 9; ++e) {
            p.t.singles(alpha).data()[e] = R(0);
        }
        TriplesModel<R> m(std::move(p));
        auto& c = m.space.spins[0];
        const auto first = evaluate_triples<R>(m.space, m.backend, m.p.t, any, {});
        check(first.fock != R(0) && first.connected != R(0), "cancellation: data");
        const R scale = R(R(-2) * first.connected) / first.fock;
        for (Index a = 0; a < 3; ++a) {
            for (Index i = 0; i < 3; ++i) {
                c.fock(3 + a, i) *= scale;
                c.fock(i, 3 + a) = c.fock(3 + a, i);
            }
        }
        const R unit = power_of_two<R>(k);
        auto eri = copy(m.p.w);
        for (Index e = 0; e < eri.size(); ++e) {
            eri.data()[e] *= unit;
        }
        for (auto& s : m.space.spins) {
            for (Index e = 0; e < s.energies.size(); ++e) {
                s.energies(e) *= unit;
            }
            for (Index e = 0; e < s.fock.rows() * s.fock.columns(); ++e) {
                s.fock.data()[e] *= unit;
            }
        }
        const AoBackend<R> backend(m.p.h.view(),
                                   {eri.data(), static_cast<std::size_t>(eri.size())});
        const auto r = triples_derivative<R>(m.space, backend, m.p.t, WeightStorage::averaged, any,
                                             0, factor<R>());
        const R limit = r.energy_limits[0];
        check(r.correction != R(0) && limit > R(0) && math::is_finite(limit) &&
                  R(R(math::abs(R(r.fock + R(2) * r.connected)))) <= limit,
              "cancellation: " + shown(r.correction) + ", limit " + shown(limit));
        const R square = R(r.connected * r.smallest_denominator.value()); // W W, but for the sign
        check(k == 0 || !math::is_finite(square) || square == R(0),
              "cancellation: the range is not left");
        std::cout << "cancellation, 2^" << k << ": E(T) " << shown(r.correction) << ", passes "
                  << shown(R(math::abs(R(r.second_energy - r.correction)))) << " of "
                  << shown(limit) << '\n';
    }
}

// Two active electrons: exact zeros and nothing asked of the backend, whatever the limit.
template <RealScalar R> void without_triples() {
    const auto zero = [](const TriplesDerivative<R>& r, const std::string& what) {
        bool all = r.correction == R(0) && r.connected == R(0) && r.singles == R(0) &&
                   r.fock == R(0) && r.second_energy == R(0) && r.weights.bytes() == 0 &&
                   r.source.doubles(alpha, beta).size() == 0 && !r.smallest_denominator &&
                   r.planned_bytes == 0 && r.peak_bytes == 0;
        for (const R& x : r.energy_limits) {
            all = all && x == R(0);
        }
        for (const auto& d : r.density) {
            for (Index e = 0; e < d.rows() * d.columns(); ++e) {
                all = all && d.data()[e] == R(0);
            }
        }
        check(all, what);
    };
    const TriplesModel<R> m(closed_problem<R>(5, {1, 4}, 0, 91));
    const DenseBackend<R> dense(m.p.h.view(), m.p.w);
    const auto closed = reduced(m.space);
    const auto a =
        triples_derivative<R>(m.space, dense, m.p.t, WeightStorage::averaged, 0, 0, factor<R>());
    const auto b = triples_derivative<R>(closed, dense, reduced(m.p.t), WeightStorage::full, 0, 0,
                                         factor<R>());
    zero(a, "no triple, spin blocks");
    zero(b, "no triple, closed shell");
    check(a.density.size() == 2 && a.density[1].rows() == 5 && b.density.size() == 1,
          "no triple: density");
    for (const auto& theta :
         {triples_theta(m.space, dense, a.weights), triples_theta(closed, dense, b.weights)}) {
        for (const auto& x : theta) {
            check(x.rows() == 5 && x.columns() == 5 && x(0, 0) == R(0) && x(4, 4) == R(0),
                  "no triple: Theta");
        }
    }
    const auto& q = dense.requests();
    check(q.block == 0 && q.hole_slice == 0 && q.fock == 0 && q.pair_ladder == 0 && q.free_row == 0,
          "no triple: a request");
}

// Equal numbers everywhere but in the bytes.
template <RealScalar R>
bool same_numbers(const TriplesDerivative<R>& a, const TriplesDerivative<R>& b) {
    bool same = a.correction == b.correction && a.connected == b.connected &&
                a.singles == b.singles && a.fock == b.fock && a.second_energy == b.second_energy &&
                a.energy_limits == b.energy_limits &&
                a.smallest_denominator == b.smallest_denominator;
    compare(a.source, b.source,
            [&](const char*, const R& x, const R& y) { same = same && x == y; });
    for (std::size_t s = 0; s < a.density.size(); ++s) {
        same = same && equal<R>(a.density[s].view(), b.density[s].view());
    }
    for (const Spin s : {alpha, beta}) {
        for (const Spin u : {alpha, beta}) {
            same =
                same && std::ranges::equal(a.weights.g(s, u), b.weights.g(s, u)) &&
                std::ranges::equal(a.weights.h(s, u), b.weights.h(s, u)) &&
                ((s != u && s == beta) || std::ranges::equal(a.weights.k(s, u), b.weights.k(s, u)));
        }
    }
    return same;
}

// What is refused, in its order, and the limit of the memory.
template <RealScalar R> void contract() {
    TriplesModel<R> m(7, {{{3, 3}, {2, 4}}}, {1, 0}, 95);
    const auto& t = m.p.t;
    const auto run = [&](Index limit, Index held, const R& share) {
        return triples_derivative<R>(m.space, m.backend, t, WeightStorage::averaged, limit, held,
                                     share);
    };
    const auto r = run(any, 0, factor<R>());
    const Index plan = r.planned_bytes;
    check(plan == element_bytes<R>() *
                      plan_triples_gradient_spin_blocks(7, {3, 3}, {2, 4}, WeightStorage::averaged),
          "contract: plan");
    check(same_numbers(r, run(plan, 0, factor<R>())), "contract: the limit changes a number");
    const TriplesDerivative<R> beside = run(plan + 1000, 1000, factor<R>());
    check(same_numbers(r, beside) && beside.planned_bytes == plan + 1000 &&
              beside.peak_bytes == r.peak_bytes + 1000,
          "contract: held bytes");
    const std::string text = "CC triples phase needs " + std::to_string(plan) +
                             " bytes and the limit is " + std::to_string(plan - 1);
    try {
        run(plan - 1, 0, factor<R>());
        check(false, "contract: not refused");
    } catch (const Error& e) {
        check(e.kind() == ErrorKind::invalid_input && e.location() == "cc.memory_mib" &&
                  e.what() == text,
              std::string("contract: ") + e.what());
    }
    fails([&] { run(any, -1, factor<R>()); }, ErrorKind::internal_error, "options");
    fails([&] { run(-1, 0, factor<R>()); }, ErrorKind::internal_error, "options");
    fails([&] { run(any, 0, R(-1)); }, ErrorKind::internal_error, "options");
    if (r.second_energy != r.correction) {
        fails([&] { run(any, 0, R(0)); }, ErrorKind::numerical_failure, "over particles differ by");
    } else {
        std::cout << "contract: both passes give the same number\n";
    }
    const TriplesModel<R> other(7, {{{3, 3}, {3, 3}}}, {1, 0}, 95);
    fails(
        [&] {
            triples_derivative<R>(m.space, m.backend, other.p.t, WeightStorage::averaged, 0, 0,
                                  factor<R>());
        },
        ErrorKind::internal_error, "shape of the singles");
    fails([&] { triples_theta(other.space, other.backend, r.weights); }, ErrorKind::internal_error,
          "other orbitals");
    // Weights without a block for a space with triples, and the reverse.
    fails([&] { triples_theta(m.space, m.backend, TriplesWeights<R>()); },
          ErrorKind::internal_error, "no weights");
    const TriplesModel<R> bare(closed_problem<R>(7, {1, 6}, 0, 96));
    fails([&] { triples_theta(bare.space, bare.backend, r.weights); }, ErrorKind::internal_error,
          "other orbitals");
    // A denominator at the gate has the text of M9, and comes before the memory.
    auto& e = m.space.spins[0].energies;
    for (auto& c : m.space.spins) {
        for (Index p = 0; p < c.energies.size(); ++p) {
            c.energies(p) = p < c.counts().occupied ? R(-1) : R(1);
        }
    }
    m.space.gap_limit = R(2);
    std::string m9;
    try {
        evaluate_triples<R>(m.space, m.backend, t, 0, {});
    } catch (const Error& x) {
        m9 = x.what();
    }
    check(!m9.empty(), "contract: gate of M9");
    fails([&] { run(0, 0, factor<R>()); }, ErrorKind::numerical_failure, m9);
    // Numbers that are not finite.
    m.space.gap_limit = R(0);
    e(0) = R(-2);
    const R infinity = math::adjacent(scalar_traits<R>::largest(), true);
    auto& broken = m.p.t.doubles(alpha, beta).data()[1];
    broken = infinity;
    fails([&] { run(any, 0, factor<R>()); }, ErrorKind::numerical_failure, "nonfinite amplitude");
    broken = R(0);
    m.p.w(3, 4, 5, 6) = infinity;
    fails([&] { run(any, 0, factor<R>()); }, ErrorKind::numerical_failure, "nonfinite");
}

// The bytes and the MiB of docs/design/cc-gradients.md, "Memory plan".
void plans() {
    const auto blocks = [](Index n, Index a, Index b, WeightStorage storage) -> Index {
        return 8 * plan_triples_gradient_spin_blocks(n, {a, n - a}, {b, n - b}, storage);
    };
    for (const auto& [n, a, b, bytes] :
         {std::array<Index, 4>{60, 9, 7, 82357024}, {24, 5, 4, 3061880}, {24, 2, 0, 0}}) {
        const Index found = blocks(n, a, b, WeightStorage::full);
        check(found == bytes && blocks(n, b, a, WeightStorage::full) == bytes,
              "plan " + std::to_string(n) + ": " + std::to_string(found));
    }
    struct Row {
        Index n, o, closed, open; // hundredths of a MiB
    };
    for (const Row& r : {Row{24, 5, 94, 255}, {60, 8, 2106, 6125}, {100, 10, 11617, 34941}}) {
        const auto rounded = [](Index bytes) -> Index {
            const Index mib = Index{1} << 20;
            return (bytes * 100 + mib / 2) / mib;
        };
        const Index closed =
            8 * plan_triples_gradient_closed_shell(r.n, {r.o, r.n - r.o}, WeightStorage::averaged);
        check(rounded(closed) == r.closed &&
                  rounded(blocks(r.n, r.o, r.o, WeightStorage::averaged)) == r.open,
              "plan in MiB, " + std::to_string(r.n) + ": " + std::to_string(rounded(closed)));
    }
}

// Theta within the row "densities" of the plan where it is the slice o_s^2 v_u of H that is
// largest: many holes, few particles.
void theta_memory() {
    using R = Real64;
    const Index n = 16;
    const OrbitalCounts a{15, 1}, b{11, 5};
    const TriplesModel<R> m(n, {{a, b}}, {0, 0}, 105);
    const TriplesWeights<R> weights(WeightStorage::full, false, a, b); // zeros
    const Index slice = cc::detail::triples_theta_slice(false, a, b), cube = 2 * n * n * n;
    check(slice == 15 * 15 * 5 && cc::detail::triples_theta_slice(true, {3, 5}, {}) == 125 &&
              cc::detail::triples_theta_slice(true, {1, 5}, {}) == 0,
          "Theta: slice");
    const Index held = weights.bytes(), plan = held + (cube + slice) * element_bytes<R>();
    cc::detail::Counter counter(plan, plan); // beyond it is an error
    const cc::detail::Counter::Charge charge(counter, held);
    const auto theta = cc::detail::triples_theta(m.space, m.backend, weights, counter);
    check(theta.size() == 2 && theta[0](0, 0) == 0, "Theta: zero weights");
    const Index used = (counter.peak() - held) / element_bytes<R>();
    const Index q = a.occupied * b.virtuals; // the largest product of holes and particles
    check(used > cube + q * b.virtuals, "Theta: the slice of the holes is not needed");
    std::cout << "Theta: " << used << " of " << cube + slice << " elements\n";
}

// What the phase asks operator new for, against its counter and its plan. The matrices of
// the result, at most 2 n^2 for each spin, are in the row "matrices" but not charged.
void memory(const TriplesModel<Real64>& m, bool closed, WeightStorage storage) {
    using R = Real64;
    const auto levels = closed ? reduced(m.space) : ReferenceSpace<R>{};
    const auto& used = closed ? levels : m.space;
    const Amplitudes<R> small = closed ? reduced(m.p.t) : Amplitudes<R>({0, 0}, {0, 0});
    const auto& t = closed ? small : m.p.t;
    const Index held = cc::detail::held_bytes(used) + cc::detail::held_bytes(t);
    const std::size_t before = requested;
    most_requested = requested;
    const auto r = triples_derivative<R>(used, m.backend, t, storage, any, 0, factor<R>());
    const Index asked = static_cast<Index>(most_requested - before);
    const Index n = m.backend.basis_size(), matrices = (closed ? 1 : 2) * 2 * n * n * 8;
    const Index messages = 4096; // function objects and names
    check(r.peak_bytes <= r.planned_bytes && asked + held >= r.peak_bytes &&
              asked + held <= r.peak_bytes + matrices + messages,
          "memory: asked for " + std::to_string(asked + held) + ", counted " +
              std::to_string(r.peak_bytes) + ", planned " + std::to_string(r.planned_bytes));
    std::cout << "memory: counted " << r.peak_bytes << " of " << r.planned_bytes << " bytes\n";
}

template <RealScalar R>
void one_type(const std::vector<GradientCase>& cases, const std::string& part = "") {
    const auto wanted = [&part](const char* name) { return part.empty() || part == name; };
    if (wanted("fixture")) {
        fixture<R>(cases);
    }
    if (wanted("models")) {
        cancellation<R>();
        without_triples<R>();
        contract<R>();
    }
    if (wanted("limits")) {
        limits<R>();
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string type = argc < 3 ? "" : argv[2], part = argc < 4 ? "" : argv[3];
        check(argc == 3 || (argc == 4 && type == "mpfr" &&
                            (part == "fixture" || part == "models" || part == "limits")),
              "usage: test_cc_triples_gradient FIXTURE binary32|binary64|binary128|model|"
              "mpfr [fixture|models|limits]");
        if (type == "model") {
            using R = Real64;
            plans();
            theta_memory();
            const TriplesModel<R> open(9, {{{4, 4}, {3, 5}}}, {1, 0}, 101),
                both(closed_problem<R>(10, {4, 5}, 1, 102)),
                particles(closed_problem<R>(12, {3, 9}, 0, 103)),
                holes(12, {{{9, 3}, {8, 4}}}, {0, 0}, 104);
            identities(open);
            forms(both);
            for (const auto storage : {WeightStorage::averaged, WeightStorage::full}) {
                memory(open, false, storage);
                memory(holes, false, storage);
                memory(both, true, storage);
                memory(particles, true, storage);
            }
            return 0;
        }
        const auto cases = read_gradient_fixture(argv[1]);
        if (type == "binary32") {
            one_type<std::type_identity_t<Binary32>>(cases);
            long_sum();
        } else if (type == "binary64") {
            one_type<Real64>(cases);
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (type == "binary128") {
            one_type<std::type_identity_t<Binary128>>(cases);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (type == "mpfr") {
            one_type<std::type_identity_t<MultiPrecision>>(cases, part);
#endif
        } else {
            check(false, "unknown type " + type);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
