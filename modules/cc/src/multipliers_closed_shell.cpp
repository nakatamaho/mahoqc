// The multiplier equations of the closed shell, CCG-EQ-027 to 031.
#include "multipliers.hpp"

#include <algorithm>
#include <type_traits>

namespace mahoqc::cc::detail {
namespace {

using namespace kernel;

// The holes i >= j, j fastest.
std::array<Index, 2> triangular_holes(Index pair) {
    Index i = 0;
    for (; pair > i; ++i) {
        pair -= i + 1;
    }
    return {i, pair};
}

template <RealScalar Real> class ClosedShellMultipliers final : public MultiplierEquations<Real> {
  public:
    using View = ConstMatrixView<Real>;

    ClosedShellMultipliers(const ReferenceSpace<Real>& space,
                           const ContractionBackend<Real>& backend, const Amplitudes<Real>& t,
                           Counter& counter)
        : t_(t), counter_(counter), o_(t.counts(Spin::alpha).occupied),
          v_(t.counts(Spin::alpha).virtuals), m_(sum(o_, v_)), x_(product(o_, v_)),
          xx_(product(x_, x_)), n_(backend.basis_size()), dressing_(space, backend, t, counter),
          ovov_(counter, xx_), ooov_(counter, product(product(o_, o_), x_)),
          w_(counter, product(product(o_, o_), product(o_, o_))),
          q_ladder_(counter, product(product(o_, o_), x_)), ring_(counter, xx_),
          crossed_(counter, xx_) {
        f_.emplace_back(counter, product(m_, m_));
        dressing_.fock(f_);
        const Column xo = dressing_.x_occupied(a), yo = dressing_.y_occupied(a),
                     xv = dressing_.x_virtual(a), yv = dressing_.y_virtual(a);
        dressing_.block(a, b, {xo, yv, xo, yv}, ovov_);
        dressing_.block(a, b, {xo, yo, xo, yv}, ooov_);
        dressing_.block(a, b, {xo, yo, xo, yo}, w_);
        dressing_.block(a, b, {xo, yo, xv, yo}, q_ladder_);
        dressing_.block(a, b, {xo, yv, xv, yo}, ring_);
        dressing_.block(a, b, {xo, yo, xv, yv}, crossed_);
        ladder_of_amplitudes();
        complete_fock();
        complete_rings();
        blocks_ = zero_blocks(t, false);
        blocks_charge_ = Counter::Charge(counter, blocks_.bytes());
    }

  private:
    using Column = Coefficient<Real>;
    static constexpr Spin a = Spin::alpha, b = Spin::beta;

    Array<Real> buffer() const { return {counter_, xx_}; }
    MatrixView<Real> f() { return matrix(f_[0].data(), m_, m_); }
    MatrixView<Real> f_oo() { return f().block(0, 0, o_, o_); }
    MatrixView<Real> f_vv() { return f().block(o_, o_, v_, v_); }
    MatrixView<Real> f_ov() { return f().block(0, o_, o_, v_); }
    // (kc|ld), undressed, and (ki|lc), dressed.
    Four<const Real> ovov() const { return {ovov_.data(), o_, v_, o_, v_}; }
    Four<const Real> ooov() const { return {ooov_.data(), o_, o_, o_, v_}; }
    static Four<const Real> doubles(const Amplitudes<Real>& x) { return doubles_of(x, a, b); }
    // x(b, a, i, j).
    static Four<const Real> exchanged(const Amplitudes<Real>& x) {
        return doubles(x).order(1, 0, 2, 3);
    }
    using Order = std::array<std::size_t, 4>;
    // 2 x - x' with its indices in the given order.
    static View twice_minus(const Amplitudes<Real>& x, const Order& k, std::size_t split,
                            Array<Real>& to) {
        return combined(doubles(x).order(k[0], k[1], k[2], k[3]),
                        exchanged(x).order(k[0], k[1], k[2], k[3]), split, to);
    }

    // action(i, j, projection) for the pairs i >= j of the ladder with `of`.
    template <typename Action>
    void ladder(const Amplitudes<Real>& of, const Column& right,
                const ProjectionColumns<Real>& left, Action&& action) const {
        if (x_ == 0) {
            return;
        }
        const LadderRequest<Real> request{a,
                                          b,
                                          product(o_, o_ + 1) / 2,
                                          [&](Index pair) {
                                              const auto [i, j] = triangular_holes(pair);
                                              return of.pair(a, b, i, j);
                                          },
                                          right,
                                          right,
                                          left,
                                          left};
        dressing_.ladder(request, [&](const PairProjection<Real>& p) {
            const auto [i, j] = triangular_holes(p.pair);
            action(i, j, p);
        });
    }

    // CC-EQ-035: the bracket of CCG-EQ-030 as W(i, k, j, l), and Q_kl(i, b) beside (ik|bl).
    void ladder_of_amplitudes() {
        const Four<Real> w(w_.data(), o_, o_, o_, o_), q(q_ladder_.data(), o_, o_, v_, o_);
        ladder(t_, dressing_.y_virtual(a), {dressing_.x_occupied(a), dressing_.x_virtual(a)},
               [&](Index k, Index l, const PairProjection<Real>& p) {
                   for (Index j = 0; j < o_; ++j) {
                       for (Index i = 0; i < o_; ++i) {
                           w(i, k, j, l) += p.hole_hole(i, j);
                           if (k != l) {
                               w(i, l, j, k) += p.hole_hole(j, i);
                           }
                       }
                   }
                   for (Index c = 0; c < v_; ++c) {
                       for (Index i = 0; i < o_; ++i) {
                           q(i, k, c, l) += p.hole_particle(i, c);
                           if (k != l) {
                               q(i, l, c, k) += p.particle_hole(c, i);
                           }
                       }
                   }
               });
        finite(std::as_const(w_).span(), "occupied intermediate");
        finite(std::as_const(q_ladder_).span(), "occupied intermediate");
    }

    // The first line of CC-EQ-021.
    void complete_fock() {
        Array<Real> first = buffer(), second = buffer();
        add_product<Real>(Form::plain, Form::transposed, Real(-1),
                          twice_minus(t_, {0, 2, 3, 1}, 1, first),
                          gather(ovov().order(1, 0, 2, 3), 1, second), f_vv());
        add_product<Real>(Form::plain, Form::transposed, Real(1), gather(ovov(), 1, first),
                          twice_minus(t_, {2, 0, 3, 1}, 1, second), f_oo());
        finite(std::as_const(f_[0]).span(), "Fock intermediate");
    }

    // CCG-EQ-029: N as (j, b, c, k) and L as (j, k, c, b).
    void complete_rings() {
        Array<Real> first = buffer(), second = buffer(), third = buffer();
        const MatrixView<Real> n = matrix(ring_.data(), x_, x_);
        add_product<Real>(Form::plain, Form::plain, Real(1), gather(ovov(), 2, first),
                          twice_minus(t_, {3, 1, 0, 2}, 2, second), n);
        const View exchange = gather(ovov().order(0, 3, 2, 1), 2, first); // (jd|lb)
        add_product<Real>(Form::plain, Form::plain, Real(-1), exchange,
                          gather(doubles(t_).order(3, 1, 0, 2), 2, second), n);
        add_product<Real>(Form::plain, Form::plain, Real(1), exchange,
                          gather(doubles(t_).order(3, 0, 1, 2), 2, second),
                          matrix(third.data(), x_, x_));
        const Four<const Real> product(third.data(), o_, v_, v_, o_);
        const Four<Real> l(crossed_.data(), o_, o_, v_, v_);
        for_each(l.size, [&](Index j, Index k, Index c, Index e) {
            l(j, k, c, e) = product(j, e, c, k) - l(j, k, c, e);
        });
        finite(std::as_const(ring_).span(), "ring intermediate");
        finite(std::as_const(crossed_).span(), "ring intermediate");
    }

    void add_to(const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) override {
        const auto density = dressed_density(t_, lambda, counter_);
        const View d = matrix(density[0].data(), m_, m_);
        contract(t_, lambda, blocks_, counter_);
        singles_with_density(d, lambda, eta);
        ladder_of_multipliers(lambda, eta);
        fock_and_holes(lambda, eta);
        products(d, lambda, eta);
        singles_with_holes(lambda, eta);
        three_virtuals(eta);
        symmetrize(eta);
    }

    // Only the doubles i >= j are made, see symmetrize().
    template <typename Action> void each_unique(Amplitudes<Real>& eta, Action&& action) const {
        const Four<Real> r = view_of(eta.doubles(a, b));
        for (Index j = 0; j < o_; ++j) {
            for (Index i = j; i < o_; ++i) {
                for (Index d = 0; d < v_; ++d) {
                    for (Index c = 0; c < v_; ++c) {
                        action(r(c, d, i, j), c, d, i, j);
                    }
                }
            }
        }
    }

    // The terms of CCG-EQ-031 with one Fock matrix.
    void singles_with_density(const View& d, const Amplitudes<Real>& lambda,
                              Amplitudes<Real>& eta) {
        std::vector<Array<Real>> phi;
        phi.emplace_back(counter_, product(n_, n_));
        dressing_.two_electron({dressing_.x(a)}, {d}, {dressing_.y(a)}, phi);
        const MatrixView<Real> r = eta.singles(a);
        {
            Array<Real> half(counter_, product(n_, v_));
            const MatrixView<Real> h = matrix(half.data(), n_, v_);
            add_product<Real>(Form::plain, Form::plain, Real(1),
                              matrix(std::as_const(phi[0]).data(), n_, n_),
                              dressing_.y_virtual(a).matrix, h);
            add_product<Real>(Form::transposed, Form::plain, Real(1), h,
                              dressing_.x_occupied(a).matrix, r);
        }
        for (Index i = 0; i < o_; ++i) {
            for (Index c = 0; c < v_; ++c) {
                r(c, i) += f_ov()(i, c);
            }
        }
        const View l1 = lambda.singles(a);
        add_product<Real>(Form::transposed, Form::plain, Real(1), f_vv(), l1, r);
        add_product<Real>(Form::plain, Form::transposed, Real(-1), l1, f_oo(), r);
        add_product<Real>(Form::transposed, Form::plain, Real(1), f_ov(), d.block(0, 0, o_, o_), r);
        add_product<Real>(Form::plain, Form::transposed, Real(-1), d.block(o_, o_, v_, v_), f_ov(),
                          r);
    }

    // CCG-EQ-022; the pair (j, i) is Q_ij(q, p).
    void ladder_of_multipliers(const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) const {
        const MatrixView<Real> r = eta.singles(a);
        ladder(lambda, dressing_.x_virtual(a), {dressing_.y_occupied(a), dressing_.y_virtual(a)},
               [&](Index i, Index j, const PairProjection<Real>& p) {
                   const MatrixView<Real> to = eta.pair(a, b, i, j);
                   for (Index d = 0; d < v_; ++d) {
                       for (Index c = 0; c < v_; ++c) {
                           to(c, d) += p.particle_particle(c, d);
                       }
                   }
                   for (Index c = 0; c < v_; ++c) {
                       r(c, i) += Real(2) * p.particle_hole(c, j) - p.hole_particle(j, c);
                       if (i != j) {
                           r(c, j) += Real(2) * p.hole_particle(i, c) - p.particle_hole(c, i);
                       }
                   }
               });
    }

    // The integrals, the terms with F for (ab, ij) and (ba, ji) together, and those with W
    // and c(klij).
    void fock_and_holes(const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) {
        const Index vv = v_ * v_;
        if (x_ == 0) {
            return;
        }
        const Four<const Real> g = ovov(), l2 = doubles(lambda);
        each_unique(eta,
                    [&](Real& to, Index c, Index d, Index i, Index j) { to += g(i, c, j, d); });
        const Real plus(1), minus(-1);
        Array<Real> first = buffer();
        gather(g.order(1, 3, 0, 2), 3, first); // (ka|lb) as (a, b, k, l)
        const Four<const Real> w(w_.data(), o_, o_, o_, o_),
            c = view_of(std::as_const(blocks_.holes[2]));
        const Four<Real> r = view_of(eta.doubles(a, b));
        for (Index j = 0; j < o_; ++j) {
            for (Index i = j; i < o_; ++i) {
                const View pair = lambda.pair(a, b, i, j);
                const MatrixView<Real> to = eta.pair(a, b, i, j);
                add_product<Real>(Form::plain, Form::plain, plus, pair, f_vv(), to);
                add_product<Real>(Form::transposed, Form::plain, plus, f_vv(), pair, to);
            }
            // One second hole at a time: ab by the holes i >= j or by k.
            const Index rest = o_ - j;
            const MatrixView<Real> to = matrix(&r(0, 0, j, j), vv, rest);
            add_product<Real>(Form::plain, Form::transposed, minus, matrix(&l2(0, 0, 0, j), vv, o_),
                              f_oo().block(j, 0, rest, o_), to);
            for (Index l = 0; l < o_; ++l) {
                const View multipliers = matrix(&l2(0, 0, j, l), vv, rest);
                for (Index i = 0; i < rest; ++i) {
                    for (Index k = 0; k < vv; ++k) {
                        to(k, i) -= multipliers(k, i) * f_oo()(j, l);
                    }
                }
                // W(i, k, j, l) and c(k, i, l, j) for all k.
                add_product<Real>(Form::plain, Form::transposed, plus,
                                  matrix(&l2(0, 0, 0, l), vv, o_),
                                  View(&w(j, 0, j, l), rest, o_, o_), to);
                add_product<Real>(Form::plain, Form::plain, plus,
                                  matrix(std::as_const(first).data() + vv * o_ * l, vv, o_),
                                  matrix(&c(0, j, l, j), o_, rest), to);
            }
        }
    }

    // One array G(i, a, j, b) holds the other terms of Upsilon but the last with L.
    void products(const View& d, const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) {
        if (x_ == 0) {
            return;
        }
        Array<Real> sum = buffer();
        const MatrixView<Real> all = matrix(sum.data(), x_, x_);
        const View l1 = lambda.singles(a);
        {
            Array<Real> hole_column(counter_, product(n_, o_)); // CCG-EQ-025
            const MatrixView<Real> column = matrix(hole_column.data(), n_, o_);
            add_product<Real>(Form::plain, Form::plain, Real(1), dressing_.x_virtual(a).matrix, l1,
                              column);
            dressing_.block(a, b,
                            {Coefficient<Real>{column, hole}, dressing_.y_virtual(a),
                             dressing_.x_occupied(a), dressing_.y_virtual(a)},
                            sum);
        }
        Array<Real> first = buffer(), second = buffer();
        const View integrals = matrix(ovov_.data(), x_, x_);
        for (Index at = 0; at < x_; ++at) {
            const Index j = at % o_, e = at / o_;
            const MatrixView<Real> to = matrix(&all(0, at), o_, v_);
            const View from = matrix(&integrals(0, at), o_, v_);
            for (Index c = 0; c < v_; ++c) {
                for (Index i = 0; i < o_; ++i) {
                    to(i, c) += l1(c, i) * f_ov()(j, e);
                }
            }
            add_product<Real>(Form::plain, Form::transposed, Real(-1),
                              matrix(ooov().data + o_ * o_ * at, o_, o_), l1, to);
            add_product<Real>(Form::transposed, Form::plain, Real(1), d.block(0, 0, o_, o_), from,
                              to);
            add_product<Real>(Form::plain, Form::transposed, Real(-1), from,
                              d.block(o_, o_, v_, v_), to);
        }
        // Over (c, k).
        add_product<Real>(Form::plain, Form::transposed, Real(1),
                          twice_minus(lambda, {2, 0, 1, 3}, 2, first),
                          matrix(std::as_const(ring_).data(), x_, x_), all);
        const Four<const Real> l(crossed_.data(), o_, o_, v_, v_);
        const View turned = gather(l.order(0, 3, 2, 1), 2, second); // (j, b) by (c, k)
        add_product<Real>(Form::plain, Form::transposed, Real(1),
                          gather(doubles(lambda).order(2, 0, 1, 3), 2, first), turned, all);
        const Four<const Real> g(sum.data(), o_, v_, o_, v_);
        each_unique(eta, [&](Real& to, Index c, Index e, Index i, Index j) {
            to += g(i, c, j, e) + g(j, e, i, c);
        });
        // lambda(cb, ik) L(jk, ca) as (i, b) by (j, a).
        std::ranges::fill(sum.span(), Real(0));
        add_product<Real>(Form::plain, Form::transposed, Real(1),
                          gather(doubles(lambda).order(2, 1, 0, 3), 2, first), turned, all);
        each_unique(eta, [&](Real& to, Index c, Index e, Index i, Index j) {
            to += g(i, e, j, c) + g(j, c, i, e);
        });
    }

    // The terms of CCG-EQ-031 with c(klij), with (ik|bl) and Q, and with T and V over two
    // holes and a particle.
    void singles_with_holes(const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) const {
        const MatrixView<Real> r = eta.singles(a);
        if (r.extent() == 0) {
            return;
        }
        const Four<const Real> c = view_of(blocks_.holes[2]), g = ooov();
        for (Index e = 0; e < v_; ++e) {
            for_each(c.size, [&](Index k, Index i, Index l, Index j) {
                r(e, i) += (Real(2) * c(k, i, l, j) - c(k, j, l, i)) * g(l, j, k, e);
            });
        }
        Array<Real> first = buffer();
        const Index inner = o_ * x_;
        add_product<Real>(Form::plain, Form::transposed, Real(-1),
                          twice_minus(lambda, {0, 2, 1, 3}, 1, first),
                          matrix(q_ladder_.data(), o_, inner), r);
        // T(kc, aj) as (a; j, k, c), and V(kc, aj) as (k, j; a; c).
        const Four<const Real> t = view_of(blocks_.ring[0][0]), s = view_of(blocks_.exchange[0]);
        fill(first, t.order(2, 3, 0, 1), s.order(2, 3, 0, 1));
        add_product<Real>(Form::plain, Form::transposed, Real(-1),
                          matrix(std::as_const(first).data(), v_, inner),
                          matrix(ooov_.data(), o_, inner), r);
        fill(first, s.order(0, 3, 2, 1), t.order(0, 3, 2, 1));
        for (Index e = 0; e < v_; ++e) {
            const Index oo = o_ * o_;
            add_product<Real>(Form::transposed, Form::plain, Real(1),
                              matrix(std::as_const(first).data() + oo * v_ * e, oo, v_),
                              matrix(ooov_.data() + oo * o_ * e, oo, o_), r);
        }
    }
    // 2 x + y in the order of the views: T from R and S, V from S and R.
    static void fill(Array<Real>& to, const Four<const Real>& x, const Four<const Real>& y) {
        Real* next = to.data();
        for_each(x.size, [&](Index i, Index j, Index k, Index l) {
            *next++ = Real(2) * x(i, j, k, l) + y(i, j, k, l);
        });
    }

    // CCG-EQ-034, the hole i of the weight outside.
    void three_virtuals(Amplitudes<Real>& eta) const {
        Array<Real> rows(counter_, product(n_, o_));
        const MatrixView<Real> all = matrix(rows.data(), n_, o_);
        const Four<const Real> r = view_of(blocks_.ring[0][0]), s = view_of(blocks_.exchange[0]);
        const Column xo = dressing_.x_occupied(a), xv = dressing_.x_virtual(a),
                     yv = dressing_.y_virtual(a);
        dressing_.add_free_row(
            {a, b, {o_, hole}, xv, xo, yv, 0, {}}, Real(1),
            [&](Index i, Real* to) { // (b, k, c)
                for_each({v_, o_, v_, 1}, [&](Index e, Index k, Index c, Index) {
                    *to++ = Real(2) * r(k, c, e, i) + s(k, c, e, i);
                });
            },
            all);
        dressing_.add_free_row(
            {a, b, {o_, hole}, xo, xv, yv, 0, {}}, Real(-1),
            [&](Index i, Real* to) { // (k, b, c)
                for_each({o_, v_, v_, 1}, [&](Index k, Index e, Index c, Index) {
                    *to++ = Real(2) * s(k, c, e, i) + r(k, c, e, i);
                });
            },
            all);
        add_product<Real>(Form::transposed, Form::plain, Real(1), yv.matrix, all, eta.singles(a));
    }

    // The elements (a, i) >= (b, j) are copied to their exchange (b, j), (a, i).
    void symmetrize(Amplitudes<Real>& eta) const {
        const Four<Real> r = view_of(eta.doubles(a, b));
        for (Index j = 0; j < o_; ++j) {
            for (Index i = j; i < o_; ++i) {
                for (Index e = 0; e < v_; ++e) {
                    for (Index c = i == j ? e + 1 : 0; c < v_; ++c) {
                        r(e, c, j, i) = r(c, e, i, j);
                    }
                }
            }
        }
    }

    const Amplitudes<Real>& t_;
    Counter& counter_;
    Index o_, v_, m_, x_, xx_, n_;
    Dressing<Real> dressing_;
    // The dressed Fock matrix, later with the amplitude parts in its diagonal blocks.
    std::vector<Array<Real>> f_;
    Array<Real> ovov_, ooov_, w_;
    Array<Real> q_ladder_; // (ik|bl) with the ladder, as (i, k, b, l)
    Array<Real> ring_, crossed_;
    ConnectedBlocks<Real> blocks_;
    Counter::Charge blocks_charge_;
};

} // namespace

template <RealScalar Real>
std::unique_ptr<MultiplierEquations<Real>>
closed_shell_multipliers(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                         const Amplitudes<Real>& t, Counter& counter) {
    return std::make_unique<ClosedShellMultipliers<Real>>(space, backend, t, counter);
}

#define MAHOQC_CC_MULTIPLIERS(Real)                                                                \
    template std::unique_ptr<MultiplierEquations<Real>> closed_shell_multipliers(                  \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const Amplitudes<Real>&,     \
        Counter&);

MAHOQC_CC_MULTIPLIERS(std::type_identity_t<Binary32>)
MAHOQC_CC_MULTIPLIERS(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_MULTIPLIERS(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_MULTIPLIERS(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc::detail
