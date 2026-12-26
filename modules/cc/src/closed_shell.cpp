// The closed-shell residual, CC-EQ-018 to CC-EQ-021, for real orbitals.
#include "evaluate.hpp"
#include "kernel.hpp"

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

template <RealScalar Real> class ClosedShellEvaluation {
  public:
    using View = ConstMatrixView<Real>;

    ClosedShellEvaluation(const ReferenceSpace<Real>& space,
                          const ContractionBackend<Real>& backend, const Amplitudes<Real>& t,
                          Amplitudes<Real>& omega, Counter& counter)
        : space_(space.spin(Spin::alpha)), backend_(backend), counter_(counter), t_(t),
          omega_(omega), o_(space_.counts().occupied), v_(space_.counts().virtuals), m_(o_ + v_),
          n_(backend.basis_size()), ov_(product(o_, v_)), x_(counter, product(n_, m_)),
          y_(counter, product(n_, m_)), f_(counter, product(m_, m_)),
          ovov_(counter, product(ov_, ov_)), vovo_(counter, product(ov_, ov_)),
          ovvo_(counter, product(ov_, ov_)), oovv_(counter, product(ov_, ov_)),
          ooov_(counter, product(product(o_, o_), ov_)),
          oooo_(counter, product(product(o_, o_), product(o_, o_))), c_(counter, product(ov_, ov_)),
          d_(counter, product(ov_, ov_)) {}

    CorrelationEnergy<Real> run() {
        dress();
        dressed_fock();
        blocks();
        initialize();
        ladder();
        finite(std::as_const(oooo_).span(), "occupied intermediate");
        {
            Array<Real> first(counter_, product(ov_, ov_)), second(counter_, product(ov_, ov_));
            complete_fock(first, second);
            complete_ring(first, second);
            fock_and_holes();
            ring(first, second);
        }
        singles();
        symmetrize();
        finite(omega_, "residual");
        return energy();
    }

  private:
    // Occupied columns first. X is C over occupied and Y is C over virtual columns.
    Coefficient<Real> occupied(const Array<Real>& all) const {
        return {matrix(all.data(), n_, m_).block(0, 0, n_, o_), hole};
    }
    Coefficient<Real> virtuals(const Array<Real>& all) const {
        return {matrix(all.data(), n_, m_).block(0, o_, n_, v_), particle};
    }

    // The dressed Fock matrix over the active orbitals, later with the amplitude
    // parts of CC-EQ-021 in its two diagonal blocks.
    MatrixView<Real> f() { return matrix(f_.data(), m_, m_); }
    MatrixView<Real> f_oo() { return f().block(0, 0, o_, o_); }
    MatrixView<Real> f_vv() { return f().block(o_, o_, v_, v_); }

    // t(a, b, i, j), and t(b, a, i, j) at the same indices.
    Four<const Real> t() const {
        return {t_.doubles(Spin::alpha, Spin::beta).data(), v_, v_, o_, o_};
    }
    Four<const Real> exchanged_t() const { return t().order(1, 0, 2, 3); }
    Four<Real> omega() { return {omega_.doubles(Spin::alpha, Spin::beta).data(), v_, v_, o_, o_}; }
    // (kc|ld), undressed.
    Four<const Real> ovov() const { return {ovov_.data(), o_, v_, o_, v_}; }

    // 2 direct - exchanged, elements in the order of both views, as the matrix of
    // the first `split` indices and the others.
    View combined(const Four<const Real>& direct, const Four<const Real>& exchanged,
                  std::size_t split, Array<Real>& to) const {
        const View all = gather(direct, split, to);
        Real* next = to.data();
        for_each(direct.size, [&](Index i, Index j, Index k, Index l) {
            *next = Real(2) * *next - exchanged(i, j, k, l);
            ++next;
        });
        return all;
    }
    // u of CC-EQ-018 with its indices in the given order.
    View u(std::array<std::size_t, 4> k, std::size_t split, Array<Real>& to) const {
        return combined(t().order(k[0], k[1], k[2], k[3]),
                        exchanged_t().order(k[0], k[1], k[2], k[3]), split, to);
    }

    // CC-EQ-004.
    void dress() {
        const View t1 = t_.singles(Spin::alpha);
        const MatrixView<Real> x = matrix(x_.data(), n_, m_), y = matrix(y_.data(), n_, m_);
        for (Index i = 0; i < o_; ++i) {
            for (Index mu = 0; mu < n_; ++mu) {
                x(mu, i) = y(mu, i) = space_.occupied(mu, i);
            }
        }
        for (Index a = 0; a < v_; ++a) {
            for (Index mu = 0; mu < n_; ++mu) {
                x(mu, o_ + a) = y(mu, o_ + a) = space_.virtuals(mu, a);
            }
            for (Index i = 0; i < o_; ++i) {
                for (Index mu = 0; mu < n_; ++mu) {
                    x(mu, o_ + a) -= space_.occupied(mu, i) * t1(a, i);
                    y(mu, i) += space_.virtuals(mu, a) * t1(a, i);
                }
            }
        }
    }

    // CC-EQ-006 with one density for both spins: F of the closed shell is f of
    // either spin. The second result of the backend is then the half transform.
    void dressed_fock() {
        const Index size = product(n_, n_);
        Array<Real> ao(counter_, size), other(counter_, size);
        {
            Array<Real> density(counter_, size), work(counter_, backend_.fock_workspace());
            const MatrixView<Real> d = matrix(density.data(), n_, n_);
            for (Index mu = 0; mu < n_; ++mu) {
                for (Index nu = 0; nu < n_; ++nu) {
                    d(nu, mu) = space_.frozen_density(nu, mu);
                }
            }
            add_product<Real>(Form::plain, Form::adjoint, Real(1), occupied(y_).matrix,
                              space_.occupied.view(), d);
            backend_.fock(d, d, matrix(ao.data(), n_, n_), matrix(other.data(), n_, n_),
                          work.span());
        }
        std::ranges::fill(other.span(), Real(0));
        const MatrixView<Real> half = matrix(other.data(), n_, m_);
        add_product<Real>(Form::plain, Form::plain, Real(1), matrix(ao.data(), n_, n_),
                          matrix(y_.data(), n_, m_), half);
        add_product<Real>(Form::adjoint, Form::plain, Real(1), matrix(x_.data(), n_, m_), half,
                          f());
        finite(std::as_const(f_).span(), "dressed Fock matrix");
    }

    void block(const std::array<Coefficient<Real>, 4>& k, Array<Real>& result) {
        typename ContractionBackend<Real>::Shapes shapes;
        for (std::size_t i = 0; i < k.size(); ++i) {
            shapes[i] = {k[i].matrix.columns(), k[i].tag};
        }
        Array<Real> work(counter_, backend_.block_workspace(shapes));
        backend_.block(Spin::alpha, Spin::beta, k[0], k[1], k[2], k[3], result.span(), work.span());
        finite(std::as_const(result).span(), "integral block");
    }
    void blocks() {
        const Coefficient<Real> xo = occupied(x_), yo = occupied(y_), xv = virtuals(x_),
                                yv = virtuals(y_);
        block({xo, yv, xo, yv}, ovov_);
        block({xv, yo, xv, yo}, vovo_);
        block({xo, yv, xv, yo}, ovvo_);
        block({xo, yo, xv, yv}, oovv_);
        block({xo, yo, xo, yv}, ooov_);
        block({xo, yo, xo, yo}, oooo_);
    }

    // The destinations of the ladder: the first terms of CC-EQ-019 and CC-EQ-020;
    // the integrals of W are in place. Here and below only the doubles i >= j are
    // made, see symmetrize().
    void initialize() {
        const MatrixView<Real> r1 = omega_.singles(Spin::alpha);
        for (Index i = 0; i < o_; ++i) {
            for (Index a = 0; a < v_; ++a) {
                r1(a, i) = f()(o_ + a, i);
            }
        }
        const Four<const Real> g(vovo_.data(), v_, o_, v_, o_);
        each_unique([&](Real& x, Index a, Index b, Index i, Index j) { x = g(a, i, b, j); });
    }
    template <typename Action> void each_unique(Action&& action) {
        const Four<Real> r = omega();
        for (Index j = 0; j < o_; ++j) {
            for (Index i = j; i < o_; ++i) {
                for (Index b = 0; b < v_; ++b) {
                    for (Index a = 0; a < v_; ++a) {
                        action(r(a, b, i, j), a, b, i, j);
                    }
                }
            }
        }
    }

    // CC-EQ-035 for the pairs i >= j; the pair (j, i) is Q_ij(q, p). The singles
    // are those of CC-EQ-123, W(k, i, l, j) is completed for i >= j.
    void ladder() {
        const Index pairs = product(o_, o_ + 1) / 2;
        if (pairs == 0 || v_ == 0) {
            return;
        }
        const LadderRequest<Real> request{Spin::alpha,
                                          Spin::beta,
                                          pairs,
                                          [&](Index pair) {
                                              const auto [i, j] = triangular_holes(pair);
                                              return t_.pair(Spin::alpha, Spin::beta, i, j);
                                          },
                                          virtuals(y_),
                                          virtuals(y_),
                                          {occupied(x_), virtuals(x_)},
                                          {occupied(x_), virtuals(x_)}};
        const Four<Real> w(oooo_.data(), o_, o_, o_, o_);
        const MatrixView<Real> r1 = omega_.singles(Spin::alpha);
        Array<Real> work(counter_, backend_.pair_ladder_workspace(request.shape()));
        backend_.pair_ladder(
            request,
            [&](const PairProjection<Real>& q) {
                const auto [i, j] = triangular_holes(q.pair);
                const MatrixView<Real> doubles = omega_.pair(Spin::alpha, Spin::beta, i, j);
                for (Index b = 0; b < v_; ++b) {
                    for (Index a = 0; a < v_; ++a) {
                        doubles(a, b) += q.particle_particle(a, b);
                    }
                }
                for (Index l = 0; l < o_; ++l) {
                    for (Index k = 0; k < o_; ++k) {
                        w(k, i, l, j) += q.hole_hole(k, l);
                    }
                }
                for (Index a = 0; a < v_; ++a) {
                    r1(a, i) += Real(2) * q.particle_hole(a, j) - q.hole_particle(j, a);
                    if (i != j) {
                        r1(a, j) += Real(2) * q.hole_particle(i, a) - q.particle_hole(a, i);
                    }
                }
            },
            work.span());
    }

    // The first line of CC-EQ-021.
    void complete_fock(Array<Real>& first, Array<Real>& second) {
        // Over b by (k, l, d) and c by (k, l, d).
        add_product<Real>(Form::plain, Form::transposed, Real(-1), u({0, 2, 3, 1}, 1, first),
                          gather(ovov().order(1, 0, 2, 3), 1, second), f_vv());
        // Over k by (c, l, d) and j by (c, l, d).
        add_product<Real>(Form::plain, Form::transposed, Real(1), gather(ovov(), 1, first),
                          u({2, 0, 3, 1}, 1, second), f_oo());
        finite(std::as_const(f_).span(), "Fock intermediate");
    }

    // The second line of CC-EQ-021; both are held as (k, c, a, i).
    void complete_ring(Array<Real>& first, Array<Real>& second) {
        const Real half = Real(1) / Real(2);
        const Four<Real> c(c_.data(), o_, v_, v_, o_), d(d_.data(), o_, v_, v_, o_);
        const Four<const Real> direct(ovvo_.data(), o_, v_, v_, o_),
            crossed(oovv_.data(), o_, o_, v_, v_);
        for_each(c.size, [&](Index k, Index e, Index a, Index i) {
            c(k, e, a, i) = crossed(k, i, a, e);
            d(k, e, a, i) = Real(2) * direct(k, e, a, i) - crossed(k, i, a, e);
        });
        // (kd|lc), over (k, c) by (l, d); t(ad, li) over (l, d) by (a, i).
        const Four<const Real> exchanged = ovov().order(0, 3, 2, 1);
        add_product<Real>(Form::plain, Form::plain, Real(-half), gather(exchanged, 2, first),
                          gather(t().order(2, 1, 0, 3), 2, second), matrix(c_.data(), ov_, ov_));
        // L(ld, kc) and u(ad, il), likewise.
        add_product<Real>(Form::plain, Form::plain, half, combined(ovov(), exchanged, 2, first),
                          u({3, 1, 0, 2}, 2, second), matrix(d_.data(), ov_, ov_));
        finite(std::as_const(c_).span(), "ring intermediate");
        finite(std::as_const(d_).span(), "ring intermediate");
    }

    // The terms of Lambda with F, for (ab, ij) and (ba, ji) together, and those
    // with W.
    void fock_and_holes() {
        const Index vv = v_ * v_;
        if (o_ * v_ == 0) {
            return;
        }
        const Real plus(1), minus(-1);
        const Four<const Real> t2 = t();
        const Four<Real> r = omega(), w(oooo_.data(), o_, o_, o_, o_);
        for (Index j = 0; j < o_; ++j) {
            for (Index i = j; i < o_; ++i) {
                const View pair = t_.pair(Spin::alpha, Spin::beta, i, j);
                const MatrixView<Real> to = omega_.pair(Spin::alpha, Spin::beta, i, j);
                add_product<Real>(Form::plain, Form::transposed, plus, pair, f_vv(), to);
                add_product<Real>(Form::plain, Form::plain, plus, f_vv(), pair, to);
            }
            // One second hole at a time: ab by i or k.
            const Index rest = o_ - j;
            const MatrixView<Real> to = matrix(&r(0, 0, j, j), vv, rest);
            add_product<Real>(Form::plain, Form::plain, minus, matrix(&t2(0, 0, 0, j), vv, o_),
                              f_oo().block(0, j, o_, rest), to);
            for (Index l = 0; l < o_; ++l) {
                add_product<Real>(Form::plain, Form::plain, Real(-f_oo()(l, j)),
                                  matrix(&t2(0, 0, j, l), vv * rest, Index{1}),
                                  matrix(&plus, Index{1}, Index{1}),
                                  matrix(to.data(), vv * rest, Index{1}));
                add_product<Real>(Form::plain, Form::plain, plus, matrix(&t2(0, 0, 0, l), vv, o_),
                                  matrix<const Real>(&w(0, j, l, j), o_, rest), to);
            }
        }
    }

    // The last three sums of Lambda, for (ab, ij) and (ba, ji) together. The
    // products are matrices of (b, j) and (a, i).
    void ring(Array<Real>& first, Array<Real>& result) {
        const Real half = Real(1) / Real(2);
        const Four<const Real> g(result.data(), v_, o_, v_, o_);
        const auto multiply = [&](const View& left, const Array<Real>& right) {
            std::ranges::fill(result.span(), Real(0));
            add_product<Real>(Form::plain, Form::plain, Real(1), left,
                              matrix(right.data(), ov_, ov_), matrix(result.data(), ov_, ov_));
        };
        multiply(gather(t().order(0, 3, 2, 1), 2, first), c_);
        each_unique([&](Real& x, Index a, Index b, Index i, Index j) {
            x -= half * (g(b, j, a, i) + g(a, i, b, j));
            x -= g(b, i, a, j) + g(a, j, b, i);
        });
        multiply(u({0, 2, 3, 1}, 2, first), d_);
        each_unique([&](Real& x, Index a, Index b, Index i, Index j) {
            x += half * (g(b, j, a, i) + g(a, i, b, j));
        });
    }

    // The two remaining sums of CC-EQ-019. u is read from t in place: for fixed
    // l and c, t(ac, kl) and t(ca, kl) = t(ac, lk) are matrices of a and k.
    void singles() {
        const MatrixView<Real> r = omega_.singles(Spin::alpha), coupling = f().block(0, o_, o_, v_);
        const Four<const Real> t2 = t(), g(ooov_.data(), o_, o_, o_, v_);
        if (r.extent() == 0) {
            return;
        }
        for_each(t2.size, [&](Index a, Index c, Index i, Index k) {
            r(a, i) += (Real(2) * t2(a, c, i, k) - t2(c, a, i, k)) * coupling(k, c);
        });
        for (Index c = 0; c < v_; ++c) {
            for (Index l = 0; l < o_; ++l) {
                const View integrals = matrix(&g(0, 0, l, c), o_, o_);
                add_product<Real>(Form::plain, Form::plain, Real(-2),
                                  View(&t2(0, c, 0, l), v_, o_, t2.stride[2]), integrals, r);
                add_product<Real>(Form::plain, Form::plain, Real(1),
                                  View(&t2(0, c, l, 0), v_, o_, t2.stride[3]), integrals, r);
            }
        }
    }

    // The elements (a, i) >= (b, j) are copied to their exchange (b, j), (a, i).
    void symmetrize() {
        const Four<Real> r = omega();
        for (Index j = 0; j < o_; ++j) {
            for (Index i = j; i < o_; ++i) {
                for (Index b = 0; b < v_; ++b) {
                    for (Index a = i == j ? b + 1 : 0; a < v_; ++a) {
                        r(b, a, j, i) = r(a, b, i, j);
                    }
                }
            }
        }
    }

    // CC-EQ-018 from undressed quantities, in the parts of CC-EQ-011.
    CorrelationEnergy<Real> energy() const {
        CompensatedSum<Real> one, same, opposite;
        const auto& t1 = t_.singles(Spin::alpha);
        for (Index i = 0; i < o_; ++i) {
            for (Index a = 0; a < v_; ++a) {
                one.add(space_.fock(i, o_ + a) * t1(a, i));
            }
        }
        const Four<const Real> g = ovov(), t2 = t();
        for_each(t2.size, [&](Index a, Index b, Index i, Index j) {
            const Real tau = t2(a, b, i, j) + t1(a, i) * t1(b, j);
            const Real exchanged = t2(b, a, i, j) + t1(b, i) * t1(a, j);
            opposite.add(g(i, a, j, b) * tau);
            same.add(g(i, a, j, b) * (tau - exchanged));
        });
        const CorrelationEnergy<Real> parts{Real(Real(2) * one.value()), same.value(),
                                            opposite.value()};
        for (const Real& part : {parts.singles, parts.same_spin, parts.opposite_spin}) {
            finite(part, "correlation energy");
        }
        finite(parts.total(), "correlation energy");
        return parts;
    }

    const SpinSpace<Real>& space_;
    const ContractionBackend<Real>& backend_;
    Counter& counter_;
    const Amplitudes<Real>& t_;
    Amplitudes<Real>& omega_;
    Index o_, v_, m_, n_, ov_;
    Array<Real> x_, y_, f_;
    // (kc|ld), (ai|bj), (kc|bj), (ki|bc), (ki|lc) and (ki|lj), later W.
    Array<Real> ovov_, vovo_, ovvo_, oovv_, ooov_, oooo_;
    Array<Real> c_, d_;
};

} // namespace

template <RealScalar Real>
CorrelationEnergy<Real>
evaluate_closed_shell(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                      const Amplitudes<Real>& t, Amplitudes<Real>& omega, Counter& counter) {
    return ClosedShellEvaluation<Real>(space, backend, t, omega, counter).run();
}

#define MAHOQC_CC_CLOSED_SHELL(Real)                                                               \
    template CorrelationEnergy<Real> evaluate_closed_shell(                                        \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const Amplitudes<Real>&,     \
        Amplitudes<Real>&, Counter&);

MAHOQC_CC_CLOSED_SHELL(std::type_identity_t<Binary32>)
MAHOQC_CC_CLOSED_SHELL(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_CLOSED_SHELL(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_CLOSED_SHELL(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc::detail
