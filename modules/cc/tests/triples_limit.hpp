#ifndef MAHOQC_CC_TESTS_TRIPLES_LIMIT_HPP
#define MAHOQC_CC_TESTS_TRIPLES_LIMIT_HPP

// The limits of the energies of triples_derivative() against the formula of
// docs/design/cc-gradients.md, "Pass 2", summed term by term with an exponent beside each
// number, for data whose scales are changed one without the other. The numerators are those of
// evaluate_triples() at ordinary scales; they are homogeneous in every scale.

#include "../src/triples_limit.hpp"
#include "closed_model.hpp"
#include "solver_model.hpp"

#include <map>
#include <optional>
#include <random>
#include <string_view>

namespace mahoqc::cc::test {

// m 2^e. It shares nothing with the arithmetic of the library.
class Far {
  public:
    Far(Real64 m = 0, long e = 0) : m_(m), e_(m == 0 ? 0 : e) {
        check(math::is_finite(m), "a number of the test is not finite");
        for (; math::abs(m_) >= 1; ++e_) {
            m_ /= 2;
        }
        for (; m_ != 0 && 2 * math::abs(m_) < 1; --e_) {
            m_ *= 2;
        }
    }
    friend Far operator*(const Far& x, const Far& y) { return {x.m_ * y.m_, x.e_ + y.e_}; }
    friend Far operator/(const Far& x, const Far& y) { return {x.m_ / y.m_, x.e_ - y.e_}; }
    friend Far operator+(const Far& x, const Far& y) {
        if (x.m_ == 0 || y.m_ == 0) {
            return x.m_ == 0 ? y : x;
        }
        const long top = std::max(x.e_, y.e_);
        const auto part = [top](const Far& z) -> Real64 {
            return top - z.e_ > 200 ? 0 : z.m_ * power_of_two<Real64>(static_cast<int>(z.e_ - top));
        };
        return {part(x) + part(y), top};
    }
    friend bool operator<(const Far& x, const Far& y) {
        return x.m_ == 0 || y.m_ == 0 ? x.m_ < y.m_ : x.e_ < y.e_ || (x.e_ == y.e_ && x.m_ < y.m_);
    }
    bool zero() const { return m_ == 0; }
    Far size() const { return {math::abs(m_), e_}; }
    Real64 ratio(const Far& x) const {
        return m_ / x.m_ * power_of_two<Real64>(static_cast<int>(e_ - x.e_));
    }
    long exponent() const { return e_; } // the number is below 2^e
  private:
    Real64 m_ = 0;
    long e_ = 0;
};

// |x|, in steps of 2^32 because the exponent may be beyond that of binary64.
template <RealScalar R> Far far(R x) {
    const R step = power_of_two<R>(32);
    long e = 0;
    for (x = math::abs(x); x > step; e += 32) {
        x /= step;
    }
    for (; x != R(0) && x < R(1); e -= 32) {
        x *= step;
    }
    return {math::convert<Real64>(x), e};
}

// Powers of two for the integrals, levels, singles, doubles and mixed Fock block; for one
// integral that only the singles multiply; levels that are far from zero but not from
// another; singles that are zero.
struct Scales {
    int integrals = 0, levels = 0, singles = 0, doubles = 0, fock = 0;
    std::optional<int> extra{};
    bool close = false, no_singles = false;
};

template <RealScalar R> class LimitModel {
  public:
    // Unit orbitals, so that the integrals over orbitals are the elements of the tensor.
    LimitModel(bool closed, Index n, std::array<OrbitalCounts, 2> active, std::uint32_t seed)
        : closed_(closed), n_(n), ao_(n, seed),
          t_(closed ? reduced(expanded(random_closed<R>(active[0], seed + 1)))
                    : random_amplitudes<R>(active[0], active[1], seed + 1)) {
        space_.closed_shell = closed;
        for (std::size_t s = 0; s < sets(); ++s) {
            const auto [o, v] = active[s];
            auto& c = space_.spins[s];
            c.occupied = linalg::Matrix<R>(n, o);
            c.virtuals = linalg::Matrix<R>(n, v);
            c.frozen_density = linalg::Matrix<R>(n, n);
            c.fock = linalg::Matrix<R>(n, n);
            c.energies = linalg::Vector<R>(n);
            for (Index p = 0; p < n; ++p) {
                (p < o ? c.occupied(p, p) : c.virtuals(p, p - o)) = R(1);
                c.fock(p, p) = c.energies(p) = level(s, p, false);
                for (Index q = o; p < o && q < n; ++q) {
                    c.fock(p, q) = c.fock(q, p) = R(math::from_integer<R>(p - 2 * q + 5) / R(11));
                }
            }
        }
        evaluated(space_, ao_.w, t_, [this](const auto& one) {
            Numerators r{one.repeated, one.last, one.holes, one.particles, {}};
            for (const auto& part : {one.connected, one.singles_part, one.fock_part}) {
                r.parts.emplace_back();
                for (const R& x : part) {
                    r.parts.back().push_back(math::convert<Real64>(x));
                }
            }
            numerators_.push_back(std::move(r));
        });
    }

    TriplesDerivative<R> run(const Scales& by) const {
        auto w = copy(ao_.w);
        scale(std::span(w.data(), static_cast<std::size_t>(w.size())), by.integrals);
        if (by.extra) {
            const Index a = n_ - 1;
            w(0, a, 0, a) = w(a, 0, 0, a) = w(0, a, a, 0) = w(a, 0, a, 0) =
                power_of_two<R>(*by.extra);
        }
        auto space = clone(space_);
        for (std::size_t s = 0; s < sets(); ++s) {
            auto& c = space.spins[s];
            scale(elements(c.fock), by.fock);
            for (Index p = 0; p < n_; ++p) {
                c.fock(p, p) = c.energies(p) = level(s, p, by.close) * power_of_two<R>(by.levels);
            }
        }
        auto t = closed_ ? Amplitudes<R>(t_.counts(alpha))
                         : Amplitudes<R>(t_.counts(alpha), t_.counts(beta));
        for (std::size_t s = 0; s < sets(); ++s) {
            t.singles(spin_of(Index(s))) = t_.singles(spin_of(Index(s))).clone();
            auto x = elements(t.singles(spin_of(Index(s))));
            scale(x, by.singles);
            if (by.no_singles) {
                std::ranges::fill(x, R(0));
            }
        }
        each_doubles([&](Spin s, Spin u) {
            const auto& from = t_.doubles(s, u);
            auto& to = t.doubles(s, u);
            std::copy_n(from.data(), from.size(), to.data());
            scale(std::span(to.data(), static_cast<std::size_t>(to.size())), by.doubles);
        });
        const linalg::Matrix<R> h(n_, n_);
        const AoBackend<R> backend(h.view(), {w.data(), static_cast<std::size_t>(w.size())});
        return triples_derivative<R>(space, backend, t, WeightStorage::averaged,
                                     std::numeric_limits<Index>::max(), 0, R(pass_limit_factor));
    }

    // The four limits by the formula of the design.
    std::array<Far, 4> expected(const Scales& by) const {
        const Far m(1, by.integrals), g(1, by.levels), one(by.no_singles ? 0 : 1, by.singles),
            two(1, by.doubles), f(1, by.fock);
        const auto [integral, singles, doubles, field, rows] = maxima();
        const Far extra = by.extra ? Far(1, *by.extra) : Far(0);
        const Far most = std::max(Far(integral) * m, extra);
        const Far a_w = Far(closed_ ? 6 : 18) * most * Far(rows) * two,
                  a_s = Far(closed_ ? 3 : 18) * most * Far(singles) * one,
                  a_f = Far(closed_ ? 3 : 9) * Far(field) * f * Far(doubles) * two;
        const std::array<Far, 4> a{a_w + a_s + a_f, a_w, a_s, a_f};
        const Far rho(closed_ ? 12 : 1);
        std::array<Far, 4> sums;
        for (const Numerators& x : numerators_) {
            const auto [i, j, k] = x.holes;
            const Index nv = x.particles[0], last = x.particles[2];
            const bool equal = !closed_ && x.repeated == x.last;
            const Far weight(closed_ && i != j && j != k && i != k ? 2 : 1);
            for (Index e = 0; e < nv * nv * last; ++e) {
                const std::array<Index, 3> p{e % nv, e / nv % nv, e / nv / nv};
                if (!closed_ && (p[0] >= p[1] || (equal && p[1] >= p[2]))) {
                    continue;
                }
                Real64 gap = 0, levels = 0;
                for (std::size_t q = 0; q < 3; ++q) {
                    const std::size_t s = closed_ || (q < 2 ? x.repeated : x.last) == alpha ? 0 : 1;
                    const Index o = space_.spins[s].counts().occupied;
                    const Real64 low = math::convert<Real64>(level(s, x.holes[q], by.close)),
                                 high = math::convert<Real64>(level(s, o + p[q], by.close));
                    gap += high - low;
                    levels += math::abs(high) + math::abs(low);
                }
                const auto at = [&](std::size_t part, Index b0, Index b1, Index b2) -> Real64 {
                    return x.parts[part][static_cast<std::size_t>(b0 + nv * (b1 + nv * b2))];
                };
                const auto [b0, b1, b2] = p;
                const Real64 w = at(0, b0, b1, b2);
                const Real64 spread =
                    closed_
                        ? 4 * math::abs(w) + math::abs(at(0, b1, b2, b0)) +
                              math::abs(at(0, b2, b0, b1)) + 2 * math::abs(at(0, b2, b1, b0)) +
                              2 * math::abs(at(0, b0, b2, b1)) + 2 * math::abs(at(0, b1, b0, b2))
                        : math::abs(w);
                const Far left = Far(spread) * m * two, own = Far(w) * m * two,
                          us = Far(at(1, b0, b1, b2)) * m * one,
                          uf = Far(at(2, b0, b1, b2)) * f * two;
                const std::array<Far, 4> right{own + us + uf, own, us, uf};
                for (std::size_t q = 0; q < 4; ++q) {
                    const Far size = right[q].size();
                    sums[q] = sums[q] + weight / (Far(gap) * g) *
                                            (a[q] * left + rho * a_w * size +
                                             Far(1 + levels / gap) * left * size);
                }
            }
        }
        for (Far& x : sums) {
            x = x * Far(pass_limit_factor * Real64(n_)) * far(scalar_traits<R>::epsilon());
        }
        return sums;
    }

  private:
    struct Numerators {
        Spin repeated, last;
        std::array<Index, 3> holes, particles;
        std::vector<std::vector<Real64>> parts; // W, U of the singles, U of f
    };
    std::size_t sets() const { return closed_ ? 1 : 2; }
    R level(std::size_t s, Index p, bool close) const {
        const Index o = t_.counts(spin_of(Index(s))).occupied;
        const R x = R(math::from_integer<R>(p < o ? p - o - 2 : p - o + 1 + Index(s)) / R(7));
        return close ? R(R(1000) + x) : x;
    }
    static std::span<R> elements(linalg::Matrix<R>& m) {
        return {m.data(), static_cast<std::size_t>(m.rows() * m.columns())};
    }
    static void scale(std::span<R> all, int k) {
        const R unit = power_of_two<R>(k);
        for (R& x : all) {
            x *= unit;
        }
    }
    static ReferenceSpace<R> clone(const ReferenceSpace<R>& x) {
        ReferenceSpace<R> r;
        r.closed_shell = x.closed_shell;
        for (std::size_t s = 0; s < (x.closed_shell ? 1U : 2U); ++s) {
            const auto& from = x.spins[s];
            r.spins[s] = {from.occupied.clone(), from.virtuals.clone(), from.fock.clone(),
                          linalg::Vector<R>(from.energies.size()), from.frozen_density.clone()};
        }
        return r;
    }
    template <typename Action> void each_doubles(Action&& action) const {
        for (const auto& [s, u] : cc::detail::kernel::held_pairs) {
            if (!closed_ || s != u) {
                action(s, u);
            }
        }
    }
    void evaluated(const ReferenceSpace<R>& space, const linalg::Tensor4<R>& w,
                   const Amplitudes<R>& t, const cc::detail::TriplesObserver<R>& see) const {
        const AoBackend<R> backend(ao_.h.view(), {w.data(), static_cast<std::size_t>(w.size())});
        cc::detail::evaluate_triples<R>(space, backend, t, std::numeric_limits<Index>::max(), see);
    }
    // At ordinary scales: integral, singles, doubles, mixed Fock block, sum of both row sums.
    std::array<Real64, 5> maxima() const {
        const auto size = [](const R& x) { return math::abs(math::convert<Real64>(x)); };
        std::array<Real64, 5> r{};
        for (const Spin s : {alpha, beta}) {
            const auto [os, vs] = t_.counts(s);
            for (Index i = 0; i < os; ++i) {
                for (Index a = 0; a < vs; ++a) {
                    r[1] = std::max(r[1], size(t_.singles(s)(a, i)));
                    r[3] = std::max(r[3], size(space_.spin(s).fock(os + a, i)));
                }
            }
            for (const Spin u : {alpha, beta}) {
                const Index ou = t_.counts(u).occupied;
                for (Index e = 0; e < n_ * n_ * n_ * n_; ++e) {
                    const Index p = e % n_, q = e / n_ % n_, x = e / n_ / n_ % n_,
                                y = e / n_ / n_ / n_;
                    if (x < ou && y >= ou) { // (ov|ov), (oo|ov), (vv|ov)
                        r[0] = std::max(r[0], size(ao_.w(p, q, x, y)));
                    }
                }
            }
        }
        // The largest sum over each index of the doubles: over a, b, i, j.
        std::array<Real64, 4> most{};
        each_doubles([&](Spin s, Spin u) {
            const auto& d = t_.doubles(s, u);
            std::array<std::map<std::array<Index, 4>, Real64>, 4> sums;
            cc::detail::kernel::for_each(
                {d.dimension(0), d.dimension(1), d.dimension(2), d.dimension(3)},
                [&](Index a, Index b, Index i, Index j) {
                    const Real64 x = size(d(a, b, i, j));
                    r[2] = std::max(r[2], x);
                    for (std::size_t over = 0; over < 4; ++over) {
                        std::array<Index, 4> rest{a, b, i, j};
                        rest[over] = 0;
                        most[over] = std::max(most[over], sums[over][rest] += x);
                    }
                });
        });
        r[4] = std::max(most[0], most[1]) + std::max(most[2], most[3]);
        return r;
    }

    bool closed_;
    Index n_;
    Model<R> ao_;
    Amplitudes<R> t_;
    ReferenceSpace<R> space_;
    std::vector<Numerators> numerators_;
};

template <RealScalar R> void limits() {
    const long digits = scalar_traits<R>::precision();
    // Exponents of the largest and of the smallest normal number; MPFR has a wider range.
    const bool bounded = digits <= 113;
    const long top = digits == 24 ? 128 : digits == 113 ? 16384 : 1024, bottom = 3 - top;
    const int far_up = static_cast<int>(top) - 11, draws = 60;
    const Real64 allowed = power_of_two<Real64>(digits > 46 ? -36 : 10 - static_cast<int>(digits));
    Real64 worst = 0;
    int compared = 0, small = 0, beyond = 0, otherwise = 0;
    const auto one = [&](const LimitModel<R>& model, const Scales& by, const std::string& name) {
        const auto wanted = model.expected(by);
        const bool finite = !bounded || std::ranges::all_of(wanted, [top](const Far& x) {
            return x.exponent() <= top;
        });
        TriplesDerivative<R> r{.source = Amplitudes<R>(OrbitalCounts{0, 0})};
        try {
            r = model.run(by);
        } catch (const Error& e) {
            const std::string_view what = e.what();
            const bool of_limit =
                what.find("limit") != what.npos || what.find("scale of") != what.npos;
            check(e.kind() == ErrorKind::numerical_failure && !(finite && of_limit),
                  name + ": " + e.what());
            ++(finite ? otherwise : beyond);
            return false;
        }
        check(finite, name + ": a limit beyond the range was accepted");
        for (std::size_t k = 0; k < 4; ++k) {
            if (wanted[k].zero()) {
                check(r.energy_limits[k] == R(0), name + ": a limit is not zero");
                continue;
            }
            if (wanted[k].exponent() <= bottom) {
                ++small;
                continue;
            }
            const Real64 off = math::abs(far(r.energy_limits[k]).ratio(wanted[k]) - 1);
            worst = std::max(worst, off);
            check(off <= allowed,
                  name + ": limit " + std::to_string(k) + " off by " + std::to_string(off));
            ++compared;
        }
        return true;
    };
    const LimitModel<R> closed(true, 6, {{{3, 3}, {3, 3}}}, 211),
        open(false, 6, {{{3, 3}, {2, 4}}}, 212);
    std::mt19937 engine(213);
    for (const LimitModel<R>* model : {&closed, &open}) {
        const std::string form = model == &closed ? "closed shell" : "spin blocks";
        check(one(*model, {}, form + ", ordinary") &&
                  one(*model, {.close = true}, form + ", close levels"),
              form + ": refused");
        // Above the range: bounds of the numerators and sums of levels; the same levels alone;
        // a small ratio beside a large bound; the bound of one numerator by an integral that is
        // in none; the scale itself, but not its product with n and e.
        const int quarter = static_cast<int>(top) / 4,
                  scale =
                      static_cast<int>((model->expected({})[0] / (Far(pass_limit_factor * 6) *
                                                                  far(scalar_traits<R>::epsilon())))
                                           .exponent());
        for (const Scales& by :
             {Scales{.integrals = far_up, .levels = far_up, .singles = -20, .doubles = -9},
              Scales{.levels = far_up, .close = true},
              Scales{.integrals = -far_up / 6,
                     .levels = far_up - 40,
                     .singles = -far_up / 2,
                     .fock = far_up - 40},
              Scales{.levels = 20,
                     .doubles = -3,
                     .extra = static_cast<int>(top) - 2,
                     .no_singles = true},
              Scales{.integrals = quarter,
                     .levels = scale - 2,
                     .singles = quarter,
                     .doubles = quarter,
                     .fock = quarter}}) {
            check(one(*model, by, form + ", chosen"), form + ": a chosen case was refused");
        }
        if (bounded) {
            fails(
                [&] {
                    model->run({.integrals = static_cast<int>(top) * 2 / 5,
                                .extra = static_cast<int>(top) - 4,
                                .no_singles = true});
                },
                ErrorKind::numerical_failure, "limit of the triples energies");
        }
        const auto draw = [&]() -> int {
            return static_cast<int>(engine() % static_cast<std::uint32_t>(2 * far_up + 1)) - far_up;
        };
        const auto within = [far_up](int k) -> bool { return -far_up < k && k < far_up; };
        for (int k = 0; k < draws;) {
            const Scales by{.integrals = draw(),
                            .levels = draw(),
                            .singles = draw(),
                            .doubles = draw(),
                            .fock = draw(),
                            .close = k % 2 == 1};
            // No numerator leaves the range.
            if (within(by.integrals + by.doubles) && within(by.integrals + by.singles) &&
                within(by.fock + by.doubles)) {
                one(*model, by, form + ", draw " + std::to_string(k));
                ++k;
            }
        }
    }
    std::cout << "limits: " << compared << " compared, largest difference " << worst << " of "
              << allowed << "; " << small << " below the normal numbers; refused: " << beyond
              << " runs for a limit beyond the range, " << otherwise << " for other numbers\n";
    check(compared >= 100 && (beyond > 0 || !bounded), "limits: too few");
}

// 2^25 equal terms in binary32, where a plain sum of them stops growing at 2^24.
inline void long_sum() {
    using R = std::type_identity_t<Binary32>;
    const cc::detail::triples_kernel::ScaledMath<R> arithmetic;
    cc::detail::triples_kernel::ScaledSum<R> sum(arithmetic);
    const R third = R(1) / R(3);
    const auto term = arithmetic.of(third);
    for (int k = 0; k < 1 << 25; ++k) {
        sum.add(term);
    }
    const Real64 off =
        math::abs(Real64(arithmetic.value(sum.total())) / Real64(third) / (1 << 25) - 1);
    check(off <= 32 * Real64(scalar_traits<R>::epsilon()),
          "long sum: off by " + std::to_string(off));
    std::cout << "long sum: relative error " << off << '\n';
}

} // namespace mahoqc::cc::test

#endif
