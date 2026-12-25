#ifndef MAHOQC_CC_TESTS_SPIN_ORBITAL_HPP
#define MAHOQC_CC_TESTS_SPIN_ORBITAL_HPP

// CC-EQ-004, 005 and 007 to 010 over a single list of spin orbitals, by direct
// sums: the definition for tests of docs/design/cc.md, "Formulations". The same
// sums with absolute values, plus signs and no factor below one bound every
// partial sum of the spin blocks.

#include "fixture.hpp"

#include <algorithm>

namespace mahoqc::cc::test {

template <typename Scalar> class SpinOrbitals {
  public:
    // The orbitals of a spin are the columns of c, `occupied` of them first; t
    // is over these occupied orbitals (frozen ones have zero amplitudes and are
    // not in t).
    struct Input {
        std::array<linalg::Matrix<Scalar>, 2> c;
        std::array<Index, 2> occupied, frozen;
    };

    SpinOrbitals(const Input& in, const linalg::Matrix<Scalar>& h, const linalg::Tensor4<Scalar>& w,
                 const Amplitudes<Scalar>& t, bool bound)
        : bound_(bound) {
        // Occupied alpha, occupied beta, virtual alpha, virtual beta.
        for (const bool occupied : {true, false}) {
            for (std::size_t s = 0; s < 2; ++s) {
                const Index o = in.occupied[s], all = in.c[s].columns();
                for (Index p = occupied ? 0 : o; p < (occupied ? o : all); ++p) {
                    list_.push_back({s, p});
                }
            }
        }
        o_ = in.occupied[0] + in.occupied[1];
        n_ = std::ssize(list_);
        const Index v = n_ - o_;
        t1_ = linalg::Matrix<Scalar>(v, o_);
        t2_ = linalg::Tensor4<Scalar>(v, v, o_, o_);
        for (Index i = 0; i < o_; ++i) {
            for (Index a = 0; a < v; ++a) {
                const auto [si, hole_i] = list_[at(i)];
                const auto [sa, part_a] = list_[at(o_ + a)];
                const Index hi = hole_i - in.frozen[si], pa = part_a - in.occupied[sa];
                if (hi < 0) {
                    continue;
                }
                if (si == sa) {
                    t1_(a, i) = taken(t.singles(spin_of(Index(si)))(pa, hi));
                }
                for (Index j = 0; j < o_; ++j) {
                    for (Index b = 0; b < v; ++b) {
                        const auto [sj, hole_j] = list_[at(j)];
                        const auto [sb, part_b] = list_[at(o_ + b)];
                        const Index hj = hole_j - in.frozen[sj], pb = part_b - in.occupied[sb];
                        if (hj < 0 || si + sj != sa + sb) {
                            continue;
                        }
                        t2_(a, b, i, j) = taken(element(t, si, sj, sa, pa, pb, hi, hj));
                    }
                }
            }
        }
        dress(in, h, w);
        intermediates();
    }

    Index size() const { return n_; }
    // CC-EQ-028 for the undressed integrals, which are those of an object without
    // singles; t_I^A comes from `singles`. Orbitals are numbers of the list, frozen
    // ones included, whose doubles are zero.
    struct Numerator {
        Scalar connected{}, singles{}, fock{};
    };
    Numerator numerator(const SpinOrbitals& singles, const std::array<Index, 3>& holes,
                        const std::array<Index, 3>& particles) const {
        Numerator r;
        for (std::size_t p = 0; p < 3; ++p) {
            for (std::size_t q = 0; q < 3; ++q) {
                std::array<Index, 3> h = holes, e = particles; // exchanges of the first with p, q
                std::swap(h[0], h[p]);
                std::swap(e[0], e[q]);
                const auto [i, j, k] = h;
                const auto [a, b, c] = e;
                const Scalar sign((p == 0) == (q == 0) ? 1 : -1);
                for (Index d = 0; d < n_ - o_; ++d) {
                    r.connected += sign * t2_(a, d, j, k) * g_(o_ + b, o_ + c, o_ + d, i);
                }
                for (Index l = 0; l < o_; ++l) {
                    r.connected -= sign * t2_(b, c, i, l) * g_(l, o_ + a, j, k);
                }
                r.singles += sign * singles.t1_(a, i) * g_(o_ + b, o_ + c, j, k);
                r.fock += sign * f_(o_ + a, i) * t2_(b, c, j, k);
            }
        }
        return r;
    }
    // The place of an orbital of a spin in the list, holes and particles from zero.
    Index place(std::size_t spin, bool occupied, Index number) const {
        for (Index p = 0; p < n_; ++p) {
            if (list_[at(p)].spin == spin && list_[at(p)].number == number) {
                return occupied ? p : p - o_;
            }
        }
        check(false, "no such orbital");
        return 0;
    }
    Scalar energy() const { // CC-EQ-007 without the nuclear repulsion
        const Scalar half = fraction(2), quarter = fraction(4);
        Scalar one(0), two(0), pairs(0);
        for (Index i = 0; i < o_; ++i) {
            one += h_(i, i);
            for (Index j = 0; j < o_; ++j) {
                two += g_(i, j, i, j);
                for (Index a = 0; a < n_ - o_; ++a) {
                    for (Index b = 0; b < n_ - o_; ++b) {
                        pairs += g_(i, j, o_ + a, o_ + b) * t2_(a, b, i, j);
                    }
                }
            }
        }
        return Scalar(one + half * two + quarter * pairs);
    }

    // CC-EQ-008.
    Scalar singles(Index i, Index a) const {
        const Scalar half = fraction(2);
        Scalar r = f_(o_ + a, i);
        for (Index k = 0; k < o_; ++k) {
            for (Index c = 0; c < n_ - o_; ++c) {
                r += f_(k, o_ + c) * t2_(a, c, i, k);
                for (Index d = 0; d < n_ - o_; ++d) {
                    r += half * g_(o_ + a, k, o_ + c, o_ + d) * t2_(c, d, i, k);
                }
                for (Index l = 0; l < o_; ++l) {
                    r = minus(r, half * g_(k, l, i, o_ + c) * t2_(a, c, k, l));
                }
            }
        }
        return r;
    }

    // CC-EQ-009.
    Scalar doubles(Index i, Index j, Index a, Index b) const {
        const Scalar half = fraction(2);
        Scalar r = g_(o_ + a, o_ + b, i, j);
        for (Index c = 0; c < n_ - o_; ++c) {
            r += fv_(b, c) * t2_(a, c, i, j);
            r = minus(r, fv_(a, c) * t2_(b, c, i, j));
            for (Index d = 0; d < n_ - o_; ++d) {
                r += half * g_(o_ + a, o_ + b, o_ + c, o_ + d) * t2_(c, d, i, j);
            }
        }
        for (Index k = 0; k < o_; ++k) {
            r = minus(r, fo_(k, j) * t2_(a, b, i, k));
            r += fo_(k, i) * t2_(a, b, j, k);
            for (Index l = 0; l < o_; ++l) {
                r += half * wo_(k, l, i, j) * t2_(a, b, k, l);
            }
            for (Index c = 0; c < n_ - o_; ++c) {
                r += wr_(k, b, c, j) * t2_(a, c, i, k);
                r = minus(r, wr_(k, a, c, j) * t2_(b, c, i, k));
                r = minus(r, wr_(k, b, c, i) * t2_(a, c, j, k));
                r += wr_(k, a, c, i) * t2_(b, c, j, k);
            }
        }
        return r;
    }

    // The residual in spin blocks.
    void fill(Amplitudes<Scalar>& omega, const std::array<Index, 2>& occupied,
              const std::array<Index, 2>& frozen) const {
        for (Index i = 0; i < o_; ++i) {
            for (Index a = 0; a < n_ - o_; ++a) {
                const auto [si, hole_i] = list_[at(i)];
                const auto [sa, part_a] = list_[at(o_ + a)];
                const Index hi = hole_i - frozen[si], pa = part_a - occupied[sa];
                if (hi < 0 || si != sa) {
                    continue;
                }
                omega.singles(spin_of(Index(si)))(pa, hi) = singles(i, a);
                for (Index j = 0; j < o_; ++j) {
                    for (Index b = 0; b < n_ - o_; ++b) {
                        const auto [sj, hole_j] = list_[at(j)];
                        const auto [sb, part_b] = list_[at(o_ + b)];
                        const Index hj = hole_j - frozen[sj], pb = part_b - occupied[sb];
                        if (hj < 0 || sj != sb || si > sj) {
                            continue;
                        }
                        omega.doubles(spin_of(Index(si)), spin_of(Index(sj)))(pa, pb, hi, hj) =
                            doubles(i, j, a, b);
                    }
                }
            }
        }
    }

    // The largest element of the integrals and intermediates.
    Scalar largest() const {
        Scalar x(1);
        for (const auto* m : {&h_, &f_, &fv_, &fo_}) {
            for (Index k = 0; k < m->rows() * m->columns(); ++k) {
                x = std::max(x, m->data()[k]);
            }
        }
        for (const auto* m : {&g_, &wo_, &wr_}) {
            for (Index k = 0; k < m->size(); ++k) {
                x = std::max(x, m->data()[k]);
            }
        }
        return x;
    }

  private:
    struct Orbital {
        std::size_t spin;
        Index number;
    };
    static std::size_t at(Index p) { return static_cast<std::size_t>(p); }

    Scalar taken(const Scalar& x) const {
        if constexpr (!scalar_traits<Scalar>::is_complex) {
            if (bound_) {
                return math::abs(x);
            }
        }
        return x;
    }
    Scalar minus(const Scalar& x, const Scalar& y) const {
        return bound_ ? Scalar(x + y) : Scalar(x - y);
    }
    Scalar fraction(short divisor) const {
        return bound_ ? Scalar(1) : Scalar(1) / Scalar(divisor);
    }

    // CC-EQ-012: t of the holes i, j and particles a, b with their spins.
    static Scalar element(const Amplitudes<Scalar>& t, std::size_t si, std::size_t sj,
                          std::size_t sa, Index a, Index b, Index i, Index j) {
        if (si == sj) {
            return t.doubles(spin_of(Index(si)), spin_of(Index(sj)))(a, b, i, j);
        }
        const auto& mixed = t.doubles(alpha, beta);
        if (si == 0) {
            return sa == 0 ? mixed(a, b, i, j) : Scalar(-mixed(b, a, i, j));
        }
        return sa == 1 ? mixed(b, a, j, i) : Scalar(-mixed(a, b, j, i));
    }

    void dress(const Input& in, const linalg::Matrix<Scalar>& h, const linalg::Tensor4<Scalar>& w) {
        const Index n = h.rows(), v = n_ - o_;
        linalg::Matrix<Scalar> x(n, n_), y(n, n_);
        const auto orbital = [&](Index p, Index mu) {
            const auto [s, number] = list_[at(p)];
            return taken(in.c[s](mu, number));
        };
        for (Index mu = 0; mu < n; ++mu) {
            for (Index p = 0; p < n_; ++p) {
                x(mu, p) = y(mu, p) = orbital(p, mu);
            }
            for (Index i = 0; i < o_; ++i) {
                for (Index a = 0; a < v; ++a) {
                    if (list_[at(i)].spin == list_[at(o_ + a)].spin) {
                        x(mu, o_ + a) =
                            minus(x(mu, o_ + a), conjugate<Scalar>(t1_(a, i)) * orbital(i, mu));
                        y(mu, i) += t1_(a, i) * orbital(o_ + a, mu);
                    }
                }
            }
        }
        const auto spin = [&](Index p) { return list_[at(p)].spin; };
        h_ = linalg::Matrix<Scalar>(n_, n_);
        for (Index p = 0; p < n_; ++p) {
            for (Index q = 0; q < n_; ++q) {
                for (Index mu = 0; spin(p) == spin(q) && mu < n; ++mu) {
                    for (Index nu = 0; nu < n; ++nu) {
                        h_(p, q) += conjugate<Scalar>(x(mu, p)) * taken(h(mu, nu)) * y(nu, q);
                    }
                }
            }
        }
        // (p r|q s) by four one-index steps; the index that is done goes last.
        std::vector<Scalar> now(static_cast<std::size_t>(w.size()));
        for (Index k = 0; k < w.size(); ++k) {
            now[at(k)] = taken(w.data()[k]);
        }
        for (const bool creation : {true, false, true, false}) {
            const Index rest = std::ssize(now) / n;
            std::vector<Scalar> next(at(rest * n_), Scalar(0));
            const auto& m = creation ? x : y;
            for (Index p = 0; p < n_; ++p) {
                for (Index k = 0; k < rest; ++k) {
                    Scalar sum(0);
                    for (Index mu = 0; mu < n; ++mu) {
                        const Scalar c = creation ? conjugate<Scalar>(m(mu, p)) : m(mu, p);
                        sum += c * now[at(mu + n * k)];
                    }
                    next[at(k + rest * p)] = sum;
                }
            }
            now = std::move(next);
        }
        g_ = linalg::Tensor4<Scalar>(n_, n_, n_, n_);
        const auto integral = [&](Index p, Index r, Index q, Index s) -> Scalar {
            return spin(p) == spin(r) && spin(q) == spin(s)
                       ? now[at(p + n_ * (r + n_ * (q + n_ * s)))]
                       : Scalar(0);
        };
        for (Index p = 0; p < n_; ++p) {
            for (Index q = 0; q < n_; ++q) {
                for (Index r = 0; r < n_; ++r) {
                    for (Index s = 0; s < n_; ++s) {
                        g_(p, q, r, s) = minus(integral(p, r, q, s), integral(p, s, q, r));
                    }
                }
            }
        }
        f_ = h_.clone();
        for (Index p = 0; p < n_; ++p) {
            for (Index q = 0; q < n_; ++q) {
                for (Index k = 0; k < o_; ++k) {
                    f_(p, q) += g_(p, k, q, k);
                }
            }
        }
    }

    // CC-EQ-010.
    void intermediates() {
        const Index v = n_ - o_;
        const Scalar half = fraction(2);
        fv_ = linalg::Matrix<Scalar>(v, v);
        fo_ = linalg::Matrix<Scalar>(o_, o_);
        wo_ = linalg::Tensor4<Scalar>(o_, o_, o_, o_);
        wr_ = linalg::Tensor4<Scalar>(o_, v, v, o_);
        for (Index b = 0; b < v; ++b) {
            for (Index c = 0; c < v; ++c) {
                fv_(b, c) = f_(o_ + b, o_ + c);
                for (Index k = 0; k < o_; ++k) {
                    for (Index l = 0; l < o_; ++l) {
                        for (Index d = 0; d < v; ++d) {
                            fv_(b, c) =
                                minus(fv_(b, c), half * g_(k, l, o_ + c, o_ + d) * t2_(b, d, k, l));
                        }
                    }
                }
            }
        }
        for (Index k = 0; k < o_; ++k) {
            for (Index j = 0; j < o_; ++j) {
                fo_(k, j) = f_(k, j);
                for (Index l = 0; l < o_; ++l) {
                    for (Index c = 0; c < v; ++c) {
                        for (Index d = 0; d < v; ++d) {
                            fo_(k, j) += half * g_(k, l, o_ + c, o_ + d) * t2_(c, d, j, l);
                        }
                    }
                }
                for (Index p = 0; p < o_; ++p) { // <k p||i j>, i as l below
                    for (Index i = 0; i < o_; ++i) {
                        Scalar sum = g_(k, p, i, j);
                        for (Index c = 0; c < v; ++c) {
                            for (Index d = 0; d < v; ++d) {
                                sum += half * g_(k, p, o_ + c, o_ + d) * t2_(c, d, i, j);
                            }
                        }
                        wo_(k, p, i, j) = sum;
                    }
                }
                for (Index b = 0; b < v; ++b) {
                    for (Index c = 0; c < v; ++c) {
                        Scalar sum = g_(k, o_ + b, o_ + c, j);
                        for (Index l = 0; l < o_; ++l) {
                            for (Index d = 0; d < v; ++d) {
                                sum = minus(sum, half * g_(k, l, o_ + c, o_ + d) * t2_(d, b, j, l));
                            }
                        }
                        wr_(k, b, c, j) = sum;
                    }
                }
            }
        }
    }

    bool bound_;
    std::vector<Orbital> list_;
    Index o_ = 0, n_ = 0;
    linalg::Matrix<Scalar> t1_, h_, f_, fv_, fo_;
    linalg::Tensor4<Scalar> t2_, g_, wo_, wr_;
};

} // namespace mahoqc::cc::test

#endif
