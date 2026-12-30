#ifndef MAHOQC_CC_TESTS_MULTIPLIER_DEFINITION_HPP
#define MAHOQC_CC_TESTS_MULTIPLIER_DEFINITION_HPP

// The multiplier equations and densities over a single list of spin orbitals, by dense
// loops: CCG-EQ-004 and CCG-EQ-007 to 013. No spin block and no form of the library is used.
// With `magnitudes` every number is replaced by its size and every sign by plus, which
// gives the scale of the rounding budget of docs/verification/cc-gradients.md, "Limits".

#include "problem.hpp"

namespace mahoqc::cc::test {

template <RealScalar Value> class DenseMultipliers {
  public:
    using R = Value;
    using Square = std::vector<R>;

    template <RealScalar Real>
    DenseMultipliers(const Problem<Real>& p, const Amplitudes<Real>& lambda, bool magnitudes)
        : magnitudes_(magnitudes), k_(p.h.rows()), frozen_(p.orbitals.frozen) {
        for (const bool occupied : {true, false}) {
            for (std::size_t s = 0; s < 2; ++s) {
                const Index o = p.orbitals.occupied[s], all = p.orbitals.c[s].columns();
                for (Index q = occupied ? 0 : o; q < (occupied ? o : all); ++q) {
                    list_.push_back({s, q});
                }
            }
        }
        o_ = p.orbitals.occupied[0] + p.orbitals.occupied[1];
        n_ = std::ssize(list_);
        integrals(p);
        t1_ = singles(p, p.t);
        l1_ = singles(p, lambda);
        t2_ = doubles(p, p.t);
        l2_ = doubles(p, lambda);
        dress();
        coefficients();
        densities();
    }

    struct Orbital {
        std::size_t spin;
        Index number;
    };
    Index occupied() const { return o_; }
    Index size() const { return n_; }
    const Orbital& orbital(Index p) const { return list_[at(p)]; }
    Index place(std::size_t spin, Index number) const {
        for (Index p = 0; p < n_; ++p) {
            if (orbital(p).spin == spin && orbital(p).number == number) {
                return p;
            }
        }
        throw std::runtime_error("no such orbital");
    }

    // CCG-EQ-009, with a the number of the orbital.
    R eta(Index i, Index a) const {
        R r = ft(i, a);
        for (Index p = 0; p < n_; ++p) {
            r += ft(p, a) * d(p, i);
            minus(r, ft(i, p) * d(a, p));
            for (Index q = 0; q < n_; ++q) {
                r += d(p, q) * g(gt_, p, i, q, a);
                for (Index s = 0; s < n_; ++s) {
                    r += half() * g(gt_, p, q, a, s) * g(c_, p, q, i, s);
                    minus(r, half() * g(gt_, i, p, q, s) * g(c_, a, p, q, s));
                }
            }
        }
        return r;
    }
    // CCG-EQ-010.
    R eta(Index i, Index j, Index a, Index b) const {
        R r = g(g_, i, j, a, b);
        for (const auto& [x, y, sx] : {std::tuple{i, j, false}, std::tuple{j, i, true}}) {
            for (const auto& [e, f, se] : {std::tuple{a, b, false}, std::tuple{b, a, true}}) {
                R both = l1(x, e) * ft(y, f);
                for (Index k = 0; k < o_; ++k) {
                    for (Index c = o_; c < n_; ++c) {
                        both += l2(x, k, e, c) * g(wr_, y, c, f, k);
                    }
                }
                add(r, both, sx != se);
            }
        }
        for (Index c = o_; c < n_; ++c) {
            add(r, l1(i, c) * g(gt_, c, j, a, b), false);
            add(r, l1(j, c) * g(gt_, c, i, a, b), true);
            add(r, l2(i, j, a, c) * m(fi_, c, b), false);
            add(r, l2(i, j, b, c) * m(fi_, c, a), true);
            add(r, d(a, c) * g(g_, i, j, c, b), true);
            add(r, d(b, c) * g(g_, i, j, c, a), false);
            for (Index e = o_; e < n_; ++e) {
                r += half() * l2(i, j, c, e) * g(gt_, c, e, a, b);
            }
        }
        for (Index k = 0; k < o_; ++k) {
            add(r, l1(k, a) * g(gt_, i, j, k, b), true);
            add(r, l1(k, b) * g(gt_, i, j, k, a), false);
            add(r, l2(i, k, a, b) * m(fi_, j, k), true);
            add(r, l2(j, k, a, b) * m(fi_, i, k), false);
            add(r, d(k, i) * g(g_, k, j, a, b), false);
            add(r, d(k, j) * g(g_, k, i, a, b), true);
            for (Index l = 0; l < o_; ++l) {
                r += half() * l2(k, l, a, b) * g(wo_, i, j, k, l);
                r += half() * g(c_, k, l, i, j) * g(g_, k, l, a, b);
            }
        }
        return r;
    }
    R correction(Index p, Index q) const { return m(d0_, p, q); } // CCG-EQ-013
    R connected(Index p, Index q, Index r, Index s) const { return g(gamma_, p, q, r, s); }
    R theta(Index mu, Index p) const { return theta_[at(mu + k_ * p)]; } // CCG-EQ-004
    R coefficient(Index p, Index q, Index r, Index s) const { return g(c_, p, q, r, s); }

    // The largest eta of active orbitals.
    R largest_eta() const {
        R most(0);
        const auto active = [this](Index i) {
            return orbital(i).number >= frozen_[orbital(i).spin];
        };
        for (Index i = 0; i < o_; ++i) {
            for (Index a = o_; active(i) && a < n_; ++a) {
                most = std::max(most, R(math::abs(eta(i, a))));
                for (Index j = 0; j < i; ++j) {
                    if (!active(j)) {
                        continue;
                    }
                    for (Index b = o_; b < a; ++b) {
                        most = std::max(most, R(math::abs(eta(i, j, a, b))));
                    }
                }
            }
        }
        return most;
    }

  private:
    static std::size_t at(Index p) { return static_cast<std::size_t>(p); }
    static R half() { return R(1) / R(2); }
    void minus(R& x, const R& y) const { x += magnitudes_ ? y : R(-y); }
    void add(R& x, const R& y, bool negative) const { x += negative && !magnitudes_ ? R(-y) : y; }
    template <typename Real> R taken(const Real& x) const {
        const R y = math::convert<R>(x);
        return magnitudes_ ? R(math::abs(y)) : y;
    }
    R m(const Square& x, Index p, Index q) const { return x[at(p + n_ * q)]; }
    R& m(Square& x, Index p, Index q) const { return x[at(p + n_ * q)]; }
    R g(const Square& x, Index p, Index q, Index r, Index s) const {
        return x[at(p + n_ * (q + n_ * (r + n_ * s)))];
    }
    R& g(Square& x, Index p, Index q, Index r, Index s) const {
        return x[at(p + n_ * (q + n_ * (r + n_ * s)))];
    }
    Square square() const { return Square(at(n_ * n_)); }
    Square quartic() const { return Square(at(n_ * n_ * n_ * n_)); }
    R t1(Index i, Index a) const { return m(t1_, i, a); }
    R l1(Index i, Index a) const { return m(l1_, i, a); }
    R t2(Index i, Index j, Index a, Index b) const { return g(t2_, i, j, a, b); }
    R l2(Index i, Index j, Index a, Index b) const { return g(l2_, i, j, a, b); }
    R ft(Index p, Index q) const { return m(ft_, p, q); }
    R d(Index p, Index q) const { return m(d_, p, q); }

    template <RealScalar Real> void integrals(const Problem<Real>& p) {
        co_ = Square(at(k_ * n_));
        for (Index q = 0; q < n_; ++q) {
            for (Index mu = 0; mu < k_; ++mu) {
                co_[at(mu + k_ * q)] = taken(p.orbitals.c[orbital(q).spin](mu, orbital(q).number));
            }
        }
        h_ = square();
        for (Index q = 0; q < n_; ++q) {
            for (Index r = 0; r < n_; ++r) {
                for (Index i = 0; orbital(q).spin == orbital(r).spin && i < k_ * k_; ++i) {
                    m(h_, q, r) += co_[at(i % k_ + k_ * q)] * taken(p.h(i % k_, i / k_)) *
                                   co_[at(i / k_ + k_ * r)];
                }
            }
        }
        // (mu r|q s): the last index first, each time to the end.
        Square now(at(k_ * k_ * k_ * k_));
        for (Index i = 0; i < p.w.size(); ++i) {
            now[at(i)] = taken(p.w.data()[i]);
        }
        const auto turn = [&](Index rows) { // (rows, k) to (n, rows)
            Square next(at(rows * n_));
            for (Index q = 0; q < n_; ++q) {
                for (Index nu = 0; nu < k_; ++nu) {
                    for (Index i = 0; i < rows; ++i) {
                        next[at(q + n_ * i)] += now[at(i + rows * nu)] * co_[at(nu + k_ * q)];
                    }
                }
            }
            now = std::move(next);
        };
        const Index k = k_, n = n_;
        turn(k * k * k); // s mu nu la
        turn(n * k * k); // q s mu nu
        turn(n * n * k); // r q s mu
        half_ = Square(at(k * n * n * n));
        const auto direct = [&](Index mu, std::size_t s, Index q, Index r, Index t) -> R {
            return s == orbital(r).spin && orbital(q).spin == orbital(t).spin
                       ? now[at(r + n * (q + n * (t + n * mu)))]
                       : R(0);
        };
        for (std::size_t s = 0; s < 2; ++s) {
            spin_half_[s] = half_;
            for (Index i = 0; i < std::ssize(half_); ++i) {
                const Index mu = i % k, q = i / k % n, r = i / (k * n) % n, t = i / (k * n * n);
                R x = direct(mu, s, q, r, t);
                minus(x, direct(mu, s, q, t, r));
                spin_half_[s][at(i)] = x;
            }
        }
        g_ = quartic();
        for (Index q = 0; q < n * n * n; ++q) {
            for (Index o = 0; o < n; ++o) {
                R sum(0);
                for (Index mu = 0; mu < k; ++mu) {
                    sum += co_[at(mu + k * o)] * spin_half_[orbital(o).spin][at(mu + k * q)];
                }
                g_[at(o + n * q)] = sum;
            }
        }
    }

    template <RealScalar Real>
    Square singles(const Problem<Real>& p, const Amplitudes<Real>& t) const {
        Square x = square();
        for (Index i = 0; i < o_; ++i) {
            for (Index a = o_; a < n_; ++a) {
                const auto [s, hole] = orbital(i);
                const auto [u, part] = orbital(a);
                if (s == u && hole >= p.orbitals.frozen[s]) {
                    m(x, i, a) = taken(t.singles(spin_of(Index(s)))(part - p.orbitals.occupied[s],
                                                                    hole - p.orbitals.frozen[s]));
                }
            }
        }
        return x;
    }
    template <RealScalar Real>
    Square doubles(const Problem<Real>& p, const Amplitudes<Real>& t) const {
        Square x = quartic();
        const auto hole = [&](Index i) -> Index {
            return orbital(i).number - p.orbitals.frozen[orbital(i).spin];
        };
        const auto part = [&](Index a) -> Index {
            return orbital(a).number - p.orbitals.occupied[orbital(a).spin];
        };
        for (Index i = 0; i < o_; ++i) {
            for (Index j = 0; j < o_; ++j) {
                const std::size_t s = orbital(i).spin, u = orbital(j).spin;
                if (hole(i) < 0 || hole(j) < 0 || s > u) {
                    continue;
                }
                for (Index a = o_; a < n_; ++a) {
                    for (Index b = o_; b < n_; ++b) {
                        if (orbital(a).spin != s || orbital(b).spin != u) {
                            continue;
                        }
                        const R y = taken(t.doubles(spin_of(Index(s)), spin_of(Index(u)))(
                            part(a), part(b), hole(i), hole(j)));
                        const R negative = magnitudes_ ? y : R(-y);
                        g(x, i, j, a, b) = y;
                        if (s != u) {
                            g(x, j, i, b, a) = y;
                            g(x, i, j, b, a) = g(x, j, i, a, b) = negative;
                        }
                    }
                }
            }
        }
        return x;
    }

    // op(first index of every place) for the transformation of CCG-EQ-012 and CC-EQ-004:
    // result(p) is the sum of x(p') M(p', p) or of x(p') M(p, p').
    Square transformed(const Square& x, const std::array<const Square*, 4>& by,
                       bool columns) const {
        Square now = x;
        for (const Square* const mat : by) {
            Square next = quartic();
            const Index rest = n_ * n_ * n_;
            for (Index p = 0; p < n_; ++p) {
                for (Index q = 0; q < n_; ++q) {
                    const R f = columns ? m(*mat, q, p) : m(*mat, p, q);
                    for (Index i = 0; f != R(0) && i < rest; ++i) {
                        next[at(i + rest * p)] += f * now[at(q + n_ * i)];
                    }
                }
            }
            now = std::move(next);
        }
        return now;
    }

    void dress() {
        x_ = square();
        y_ = square();
        for (Index p = 0; p < n_; ++p) {
            m(x_, p, p) = m(y_, p, p) = R(1);
        }
        for (Index i = 0; i < o_; ++i) {
            for (Index a = o_; a < n_; ++a) {
                m(x_, i, a) = magnitudes_ ? t1(i, a) : R(-t1(i, a));
                m(y_, a, i) = t1(i, a);
            }
        }
        gt_ = transformed(g_, {&x_, &x_, &y_, &y_}, true);
        ft_ = square();
        for (Index p = 0; p < n_; ++p) {
            for (Index q = 0; q < n_; ++q) {
                for (Index i = 0; i < n_ * n_; ++i) {
                    m(ft_, p, q) += m(x_, i % n_, p) * h_[at(i)] * m(y_, i / n_, q);
                }
                for (Index k = 0; k < o_; ++k) {
                    m(ft_, p, q) += g(gt_, p, k, q, k);
                }
            }
        }
        // CC-EQ-010 and CCG-EQ-011.
        fi_ = ft_;
        for (Index p = 0; p < n_; ++p) {
            for (Index q = 0; q < n_; ++q) {
                for (Index l = 0; l < o_; ++l) {
                    for (Index e = o_; e < n_; ++e) {
                        if (p >= o_ && q >= o_) {
                            for (Index k = 0; k < o_; ++k) {
                                minus(m(fi_, p, q), half() * g(g_, k, l, q, e) * t2(k, l, p, e));
                            }
                        } else if (p < o_ && q < o_) {
                            for (Index c = o_; c < n_; ++c) {
                                m(fi_, p, q) += half() * g(g_, p, l, c, e) * t2(q, l, c, e);
                            }
                        }
                    }
                }
            }
        }
        wo_ = quartic();
        wr_ = quartic();
        for (Index i = 0; i < o_; ++i) {
            for (Index j = 0; j < o_; ++j) {
                for (Index k = 0; k < o_; ++k) {
                    for (Index l = 0; l < o_; ++l) {
                        R sum = g(gt_, i, j, k, l);
                        for (Index c = o_; c < n_; ++c) {
                            for (Index e = o_; e < n_; ++e) {
                                sum += half() * g(g_, i, j, c, e) * t2(k, l, c, e);
                            }
                        }
                        g(wo_, i, j, k, l) = sum;
                    }
                }
                for (Index c = o_; c < n_; ++c) {
                    for (Index b = o_; b < n_; ++b) { // J C B K, k being j here
                        R sum = g(gt_, i, c, b, j);
                        for (Index l = 0; l < o_; ++l) {
                            for (Index e = o_; e < n_; ++e) {
                                sum += g(g_, i, l, b, e) * t2(j, l, c, e);
                            }
                        }
                        g(wr_, i, c, b, j) = sum;
                    }
                }
            }
        }
    }

    // All orders of the two pairs.
    void place_all(Index p, Index q, Index r, Index s, const R& x) {
        const R y = magnitudes_ ? x : R(-x);
        g(c_, p, q, r, s) = g(c_, q, p, s, r) = x;
        g(c_, q, p, r, s) = g(c_, p, q, s, r) = y;
    }

    // CCG-EQ-007 and 008.
    void coefficients() {
        const Index o = o_, n = n_;
        d_ = square();
        c_ = quartic();
        for (Index i = 0; i < o; ++i) {
            for (Index a = o; a < n; ++a) {
                m(d_, a, i) = l1(i, a);
                for (Index k = 0; k < o; ++k) {
                    for (Index c = o; c < n; ++c) {
                        m(d_, k, c) += l1(i, a) * t2(i, k, a, c);
                    }
                }
                for (Index j = 0; j < o; ++j) {
                    for (Index b = o; b < n; ++b) {
                        for (Index c = o; c < n; ++c) {
                            m(d_, b, c) += half() * l2(i, j, b, a) * t2(i, j, c, a);
                        }
                        for (Index k = 0; k < o; ++k) {
                            minus(m(d_, k, j), half() * l2(j, i, a, b) * t2(k, i, a, b));
                        }
                        place_all(a, b, i, j, l2(i, j, a, b));
                    }
                }
            }
        }
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q < n; ++q) {
                for (Index r = 0; r < n; ++r) {
                    for (Index s = 0; s < n; ++s) {
                        const int kind = (p >= o) * 8 + (q >= o) * 4 + (r >= o) * 2 + (s >= o);
                        R x(0);
                        if (kind == 15 || kind == 0) {
                            for (Index i = 0; i < n * n; ++i) {
                                const Index u = i % n, v = i / n;
                                if (kind == 15 && u < o && v < o) {
                                    x += half() * l2(u, v, p, q) * t2(u, v, r, s);
                                } else if (kind == 0 && u >= o && v >= o) {
                                    x += half() * l2(r, s, u, v) * t2(p, q, u, v);
                                }
                            }
                            g(c_, p, q, r, s) = x;
                        } else if (kind == 6) { // K B C J
                            for (Index i = 0; i < o; ++i) {
                                for (Index a = o; a < n; ++a) {
                                    x += l2(i, s, a, q) * t2(i, p, a, r);
                                }
                            }
                            place_all(p, q, r, s, x);
                        } else if (kind == 11) { // A K C D
                            for (Index i = 0; i < o; ++i) {
                                x += l1(i, p) * t2(i, q, r, s);
                            }
                            place_all(p, q, r, s, x);
                        } else if (kind == 1) { // K L I C
                            for (Index a = o; a < n; ++a) {
                                minus(x, l1(r, a) * t2(p, q, a, s));
                            }
                            place_all(p, q, r, s, x);
                        }
                    }
                }
            }
        }
        for (Index k = 0; k < o; ++k) {
            for (Index l = 0; l < o; ++l) {
                for (Index c = o; c < n; ++c) {
                    for (Index e = o; e < n; ++e) {
                        g(c_, k, l, c, e) = pairs(k, l, c, e);
                    }
                }
            }
        }
    }
    // The last of CCG-EQ-008.
    R pairs(Index k, Index l, Index c, Index e) const {
        R x = t2(k, l, c, e);
        for (Index j = 0; j < o_; ++j) {
            x += d(k, j) * t2(j, l, c, e);
            minus(x, d(l, j) * t2(j, k, c, e));
            for (Index i = 0; i < o_; ++i) {
                x += half() * g(c_, k, l, i, j) * t2(i, j, c, e);
            }
            for (Index b = o_; b < n_; ++b) {
                x += g(c_, k, b, c, j) * t2(j, l, b, e);
                minus(x, g(c_, l, b, c, j) * t2(j, k, b, e));
            }
        }
        for (Index b = o_; b < n_; ++b) {
            minus(x, d(b, c) * t2(k, l, b, e));
            x += d(b, e) * t2(k, l, b, c);
        }
        return x;
    }

    // CCG-EQ-012, 013 and 004.
    void densities() {
        const Index n = n_;
        Square bar = square();
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q < n; ++q) {
                for (Index i = 0; i < n * n; ++i) {
                    m(bar, p, q) += m(x_, p, i % n) * d_[at(i)] * m(y_, q, i / n);
                }
            }
        }
        d0_ = square();
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q < n; ++q) {
                m(d0_, p, q) = half() * (m(bar, p, q) + m(bar, q, p) + t1(p, q) + t1(q, p));
            }
        }
        Square all = transformed(c_, {&x_, &x_, &y_, &y_}, false);
        const auto wedge = [&](Index p, Index q, Index r, Index s) {
            R x = t1(p, r) * t1(q, s) + m(bar, p, r) * t1(q, s) + t1(p, r) * m(bar, q, s);
            minus(x, t1(p, s) * t1(q, r) + m(bar, p, s) * t1(q, r) + t1(p, s) * m(bar, q, r));
            return x;
        };
        gamma_ = quartic();
        for (Index i = 0; i < n * n * n * n; ++i) {
            const Index p = i % n, q = i / n % n, r = i / (n * n) % n, s = i / (n * n * n);
            all[at(i)] += wedge(p, q, r, s);
        }
        for (Index i = 0; i < n * n * n * n; ++i) {
            const Index p = i % n, q = i / n % n, r = i / (n * n) % n, s = i / (n * n * n);
            gamma_[at(i)] = half() * (all[at(i)] + g(all, r, s, p, q));
        }
        theta_ = Square(at(k_ * n));
        for (Index p = 0; p < n; ++p) {
            const Square& integral = spin_half_[orbital(p).spin];
            for (Index i = 0; i < n * n * n; ++i) {
                const R x = gamma_[at(p + n * i)];
                for (Index mu = 0; x != R(0) && mu < k_; ++mu) {
                    theta_[at(mu + k_ * p)] += integral[at(mu + k_ * i)] * x;
                }
            }
        }
    }

    bool magnitudes_;
    Index k_, o_ = 0, n_ = 0;
    std::array<Index, 2> frozen_;
    std::vector<Orbital> list_;
    Square co_, h_, half_, g_, gt_, ft_, fi_, wo_, wr_, x_, y_;
    std::array<Square, 2> spin_half_; // <mu Q||ST> for a function mu of this spin
    Square t1_, l1_, t2_, l2_, d_, c_, d0_, gamma_, theta_;
};

// The magnitudes do not cancel, so that this type is enough for all.
using SpinOrbitalMultipliers = DenseMultipliers<Real64>;

} // namespace mahoqc::cc::test

#endif
