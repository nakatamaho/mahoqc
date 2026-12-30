// The multiplier equations in spin blocks, CCG-EQ-019 to 025.
#include "multipliers.hpp"

#include <algorithm>
#include <type_traits>

namespace mahoqc::cc::detail {
namespace {

using namespace kernel;

template <RealScalar Real> class SpinBlockMultipliers final : public MultiplierEquations<Real> {
  public:
    using View = ConstMatrixView<Real>;
    using Blocks = std::array<Array<Real>, 3>; // as held_pairs
    // Both spins of the first and of the second electron.
    using AllBlocks = std::array<std::array<Array<Real>, 2>, 2>;

    SpinBlockMultipliers(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                         const Amplitudes<Real>& t, Counter& counter)
        : t_(t), counter_(counter), q_(ring_dimension(t)), dressing_(space, backend, t, counter),
          f_(squares()), ovov_(per_pair([this](Spin s, Spin u) { return product(x(s), x(u)); })),
          w_(per_pair([this](Spin s, Spin u) { return product(oo(s), oo(u)); })),
          ooov_(per_spins([this](Spin s, Spin u) { return product(oo(s), x(u)); })),
          q_ladder_(per_spins([this](Spin s, Spin u) { return product(oo(s), x(u)); })),
          ring_(per_spins([this](Spin s, Spin u) { return product(x(s), x(u)); })),
          crossed_{crossed(Spin::alpha), crossed(Spin::beta)} {
        dressing_.fock(f_);
        integrals();
        antisymmetric_holes();
        ladder_of_amplitudes();
        complete_fock();
        for (const Spin s : spins) {
            complete_rings(s);
        }
        blocks_ = zero_blocks(t, false);
        blocks_charge_ = Counter::Charge(counter, blocks_.bytes());
    }

  private:
    Index o(Spin s) const { return t_.counts(s).occupied; }
    Index v(Spin s) const { return t_.counts(s).virtuals; }
    Index x(Spin s) const { return product(o(s), v(s)); }
    Index oo(Spin s) const { return product(o(s), o(s)); }
    Array<Real> buffer() const { return {counter_, product(q_, q_)}; }
    std::vector<Array<Real>> squares() const {
        std::vector<Array<Real>> all;
        for (const Spin s : spins) {
            all.emplace_back(counter_, product(sum(o(s), v(s)), sum(o(s), v(s))));
        }
        return all;
    }
    template <typename Size> Blocks per_pair(Size size) const {
        using enum Spin;
        return {Array<Real>(counter_, size(alpha, alpha)), Array<Real>(counter_, size(beta, beta)),
                Array<Real>(counter_, size(alpha, beta))};
    }
    template <typename Size> AllBlocks per_spins(Size size) const {
        using enum Spin;
        return {
            {{Array<Real>(counter_, size(alpha, alpha)), Array<Real>(counter_, size(alpha, beta))},
             {Array<Real>(counter_, size(beta, alpha)), Array<Real>(counter_, size(beta, beta))}}};
    }
    Array<Real> crossed(Spin s) const {
        const Index vz = v(other(s));
        return {counter_, product(oo(s), product(vz, vz))};
    }

    MatrixView<Real> f(Spin s) { return matrix(f_[position(s)].data(), o(s) + v(s), o(s) + v(s)); }
    MatrixView<Real> f_oo(Spin s) { return f(s).block(0, 0, o(s), o(s)); }
    MatrixView<Real> f_vv(Spin s) { return f(s).block(o(s), o(s), v(s), v(s)); }
    MatrixView<Real> f_ov(Spin s) { return f(s).block(0, o(s), o(s), v(s)); }

    Four<const Real> t(Spin s, Spin u) const { return doubles_of(t_, s, u); }
    // (kc|ld), undressed.
    Four<const Real> ovov(Spin s, Spin u) const {
        if (s == Spin::beta && u == Spin::alpha) {
            return ovov(u, s).order(2, 3, 0, 1);
        }
        return {ovov_[held(s, u)].data(), o(s), v(s), o(u), v(u)};
    }
    // (ki|lc), dressed.
    Four<const Real> ooov(Spin s, Spin u) const {
        return {ooov_[position(s)][position(u)].data(), o(s), o(s), o(u), v(u)};
    }
    // (kc|ld) - (kd|lc) as the matrix of (k, c) and (l, d).
    View antisymmetric(Spin s, Array<Real>& to) const {
        const Four<const Real> g = ovov(s, s);
        gather(g, 2, to);
        Real* next = to.data();
        for_each(g.size, [&](Index k, Index c, Index l, Index d) { *next++ -= g(k, d, l, c); });
        return matrix<const Real>(to.data(), x(s), x(s));
    }

    void integrals() {
        const auto& d = dressing_;
        for (const auto& [s, u] : held_pairs) {
            d.block(s, u, {d.x_occupied(s), d.y_virtual(s), d.x_occupied(u), d.y_virtual(u)},
                    ovov_[held(s, u)]);
            d.block(s, u, {d.x_occupied(s), d.y_occupied(s), d.x_occupied(u), d.y_occupied(u)},
                    w_[held(s, u)]);
        }
        for (const Spin s : spins) {
            for (const Spin u : spins) {
                const std::size_t i = position(s), j = position(u);
                d.block(s, u, {d.x_occupied(s), d.y_occupied(s), d.x_occupied(u), d.y_virtual(u)},
                        ooov_[i][j]);
                d.block(s, u, {d.x_occupied(s), d.y_occupied(s), d.x_virtual(u), d.y_occupied(u)},
                        q_ladder_[i][j]);
                d.block(s, u, {d.x_occupied(s), d.y_virtual(s), d.x_virtual(u), d.y_occupied(u)},
                        ring_[i][j]);
            }
            d.block(
                s, other(s),
                {d.x_occupied(s), d.y_occupied(s), d.x_virtual(other(s)), d.y_virtual(other(s))},
                crossed_[position(s)]);
        }
    }

    // W(k, i, l, j) of CC-EQ-014, the exchange of equal spins first.
    Four<Real> w(Spin s, Spin u) { return {w_[held(s, u)].data(), o(s), o(s), o(u), o(u)}; }
    void antisymmetric_holes() {
        for (const Spin s : spins) {
            const Four<Real> to = w(s, s);
            for (Index j = 0; j < o(s); ++j) {
                for (Index i = 0; i <= j; ++i) {
                    for (Index l = 0; l < o(s); ++l) {
                        for (Index k = 0; k < o(s); ++k) {
                            const Real difference = to(k, i, l, j) - to(k, j, l, i);
                            to(k, i, l, j) = difference;
                            to(k, j, l, i) = -difference;
                        }
                    }
                }
            }
        }
    }

    // The pairs of a ladder: i < j of equal spins, all of unlike ones.
    Index pairs(Spin s, Spin u) const {
        return s != u ? o(s) * o(u) : o(s) < 2 ? 0 : o(s) * (o(s) - 1) / 2;
    }
    std::array<Index, 2> holes_of(Spin s, Spin u, Index pair) const {
        if (s != u) {
            return {pair % o(s), pair / o(s)};
        }
        Index j = 1;
        for (; pair >= j; ++j) {
            pair -= j;
        }
        return {pair, j};
    }
    // action(i, j, projection) for the ladder with the amplitudes `of`.
    template <typename Action>
    void ladder(const Amplitudes<Real>& of, Spin s, Spin u, const Coefficient<Real>& right_1,
                const Coefficient<Real>& right_2, const ProjectionColumns<Real>& left_1,
                const ProjectionColumns<Real>& left_2, Action&& action) const {
        if (pairs(s, u) == 0 || of.doubles(s, u).size() == 0) {
            return;
        }
        const LadderRequest<Real> request{s,
                                          u,
                                          pairs(s, u),
                                          [&](Index pair) {
                                              const auto [i, j] = holes_of(s, u, pair);
                                              return of.pair(s, u, i, j);
                                          },
                                          right_1,
                                          right_2,
                                          left_1,
                                          left_2};
        dressing_.ladder(request, [&](const PairProjection<Real>& p) {
            const auto [i, j] = holes_of(s, u, p.pair);
            action(i, j, p);
        });
    }

    // CC-EQ-035: the amplitudes in W, and Q_kl(i, b) with its weight beside (ik|bl).
    void ladder_of_amplitudes() {
        const auto& d = dressing_;
        const Real half = Real(1) / Real(2);
        const auto to = [this](Spin s, Spin u) -> Four<Real> {
            return {q_ladder_[position(s)][position(u)].data(), o(s), o(s), v(u), o(u)};
        };
        for (const auto& pair : held_pairs) {
            const Spin s = pair.first, u = pair.second;
            const Four<Real> holes = w(s, u), first = to(s, u), second = to(u, s);
            ladder(t_, s, u, d.y_virtual(s), d.y_virtual(u), {d.x_occupied(s), d.x_virtual(s)},
                   {d.x_occupied(u), d.x_virtual(u)},
                   [&](Index k, Index l, const PairProjection<Real>& p) {
                       for (Index j = 0; j < o(u); ++j) {
                           for (Index i = 0; i < o(s); ++i) {
                               holes(i, k, j, l) += p.hole_hole(i, j);
                               if (s == u) {
                                   holes(i, l, j, k) -= p.hole_hole(i, j);
                               }
                           }
                       }
                       for (Index b = 0; b < v(u); ++b) {
                           for (Index i = 0; i < o(s); ++i) {
                               const Real& q = p.hole_particle(i, b);
                               first(i, k, b, l) += s == u ? Real(half * q) : q;
                               if (s == u) { // Q_lk = -Q_kl
                                   first(i, l, b, k) -= half * q;
                               }
                           }
                       }
                       if (s != u) {
                           for (Index i = 0; i < o(u); ++i) {
                               for (Index b = 0; b < v(s); ++b) {
                                   second(i, l, b, k) += p.particle_hole(b, i);
                               }
                           }
                       }
                   });
        }
        for (const auto& pair : held_pairs) {
            finite(std::as_const(w_[held(pair.first, pair.second)]).span(),
                   "occupied intermediate");
        }
    }

    // CC-EQ-013.
    void complete_fock() {
        Array<Real> first = buffer(), second = buffer();
        for (const Spin s : spins) {
            for (const Spin u : spins) {
                add_product<Real>(Form::plain, Form::transposed, Real(-1),
                                  gather(t(s, u).order(0, 2, 3, 1), 1, first),
                                  gather(ovov(s, u).order(1, 0, 2, 3), 1, second), f_vv(s));
                add_product<Real>(Form::plain, Form::transposed, Real(1),
                                  gather(ovov(s, u), 1, first),
                                  gather(t(s, u).order(2, 0, 3, 1), 1, second), f_oo(s));
            }
            finite(std::as_const(f_[position(s)]).span(), "Fock intermediate");
        }
    }

    // CCG-EQ-019. ring_[s][s] is M and ring_[s][z] is N, as (j, b, c, k) with j, b of spin
    // s; crossed_[s] is L, as (i, k, c, b) with i, k of spin s.
    void complete_rings(Spin s) {
        const Spin z = other(s);
        const std::size_t i = position(s), j = position(z);
        {
            Array<Real> exchange(counter_, product(oo(s), product(v(s), v(s))));
            const auto& d = dressing_;
            d.block(s, s, {d.x_occupied(s), d.y_occupied(s), d.x_virtual(s), d.y_virtual(s)},
                    exchange);
            const Four<const Real> from(exchange.data(), o(s), o(s), v(s), v(s));
            const Four<Real> to(ring_[i][i].data(), o(s), v(s), v(s), o(s));
            for_each(to.size, [&](Index h, Index b, Index c, Index k) {
                to(h, b, c, k) -= from(h, k, c, b);
            });
        }
        Array<Real> first = buffer(), second = buffer(), third = buffer();
        const View like = antisymmetric(s, first);
        for (const Spin u : spins) {
            // Over (l, d) of spin s, and below of the other one, by (c, k) of spin u.
            add_product<Real>(Form::plain, Form::plain, Real(1), like,
                              gather(t(u, s).order(3, 1, 0, 2), 2, second),
                              matrix(ring_[i][position(u)].data(), x(s), x(u)));
        }
        const View unlike = gather(ovov(s, z), 2, first);
        for (const Spin u : spins) {
            add_product<Real>(Form::plain, Form::plain, Real(1), unlike,
                              gather(t(u, z).order(3, 1, 0, 2), 2, second),
                              matrix(ring_[i][position(u)].data(), x(s), x(u)));
        }
        // (id|lb) over (i, b) by (l, d), and t(dc, kl) over (l, d) by (c, k).
        const Index rows = o(s) * v(z);
        add_product<Real>(
            Form::plain, Form::plain, Real(1), gather(ovov(s, z).order(0, 3, 2, 1), 2, first),
            gather(t(s, z).order(3, 0, 1, 2), 2, second), matrix(third.data(), rows, rows));
        const Four<const Real> product(third.data(), o(s), v(z), v(z), o(s));
        const Four<Real> l(crossed_[i].data(), o(s), o(s), v(z), v(z));
        for_each(l.size, [&](Index h, Index k, Index c, Index b) {
            l(h, k, c, b) = product(h, b, c, k) - l(h, k, c, b);
        });
        for (const auto* all : {&ring_[i][i], &ring_[i][j], &crossed_[i]}) {
            finite(all->span(), "ring intermediate");
        }
    }

    void add_to(const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) override {
        const auto d = dressed_density(t_, lambda, counter_);
        contract(t_, lambda, blocks_, counter_);
        singles_with_density(d, lambda, eta);
        for (const auto& [s, u] : held_pairs) {
            ladder_of_multipliers(s, u, lambda, eta);
        }
        for (const auto& [s, u] : held_pairs) {
            initial(s, u, eta);
            fock_and_holes(s, u, lambda, eta);
            products(s, u, d, lambda, eta);
            if (s != u) {
                products(u, s, d, lambda, eta);
                crossed_ring(s, u, lambda, eta);
                crossed_ring(u, s, lambda, eta);
            }
        }
        for (const Spin s : spins) {
            singles_with_holes(s, lambda, eta);
            singles_with_rings(s, eta);
            three_virtuals(s, eta);
            antisymmetrize(s, eta);
        }
    }

    static Four<Real> doubles(Amplitudes<Real>& eta, Spin s, Spin u) {
        const bool turned = s == Spin::beta && u == Spin::alpha;
        const Four<Real> stored = view_of(turned ? eta.doubles(u, s) : eta.doubles(s, u));
        return turned ? stored.order(1, 0, 3, 2) : stored;
    }

    // CCG-EQ-023 and the terms of CCG-EQ-024 with one Fock matrix.
    void singles_with_density(const std::vector<Array<Real>>& d, const Amplitudes<Real>& lambda,
                              Amplitudes<Real>& eta) {
        std::vector<View> left, middle, right;
        std::vector<Array<Real>> phi;
        for (const Spin s : spins) {
            const Index m = o(s) + v(s);
            left.push_back(dressing_.x(s));
            middle.push_back(matrix(d[position(s)].data(), m, m));
            right.push_back(dressing_.y(s));
            phi.emplace_back(counter_, product(dressing_.basis_size(), dressing_.basis_size()));
        }
        dressing_.two_electron(left, middle, right, phi);
        for (const Spin s : spins) {
            const Index n = dressing_.basis_size();
            const MatrixView<Real> r = eta.singles(s);
            {
                Array<Real> half(counter_, product(n, v(s)));
                const MatrixView<Real> h = matrix(half.data(), n, v(s));
                add_product<Real>(Form::plain, Form::plain, Real(1),
                                  matrix(std::as_const(phi[position(s)]).data(), n, n),
                                  dressing_.y_virtual(s).matrix, h);
                add_product<Real>(Form::transposed, Form::plain, Real(1), h,
                                  dressing_.x_occupied(s).matrix, r);
            }
            for (Index i = 0; i < o(s); ++i) {
                for (Index a = 0; a < v(s); ++a) {
                    r(a, i) += f_ov(s)(i, a);
                }
            }
            const View one = middle[position(s)], l1 = lambda.singles(s);
            add_product<Real>(Form::transposed, Form::plain, Real(1), f_vv(s), l1, r);
            add_product<Real>(Form::plain, Form::transposed, Real(-1), l1, f_oo(s), r);
            add_product<Real>(Form::transposed, Form::plain, Real(1), f_ov(s),
                              one.block(0, 0, o(s), o(s)), r);
            add_product<Real>(Form::plain, Form::transposed, Real(-1),
                              one.block(o(s), o(s), v(s), v(s)), f_ov(s), r);
        }
    }

    // CCG-EQ-022. For equal spins the pair (j, i) is minus the pair (i, j).
    void ladder_of_multipliers(Spin s, Spin u, const Amplitudes<Real>& lambda,
                               Amplitudes<Real>& eta) const {
        const auto& d = dressing_;
        ladder(lambda, s, u, d.x_virtual(s), d.x_virtual(u), {d.y_occupied(s), d.y_virtual(s)},
               {d.y_occupied(u), d.y_virtual(u)},
               [&](Index i, Index j, const PairProjection<Real>& p) {
                   const MatrixView<Real> to = eta.pair(s, u, i, j);
                   for (Index b = 0; b < v(u); ++b) {
                       for (Index a = 0; a < v(s); ++a) {
                           to(a, b) += p.particle_particle(a, b);
                       }
                   }
                   for (Index a = 0; a < v(s); ++a) {
                       eta.singles(s)(a, i) += p.particle_hole(a, j);
                       if (s == u) {
                           eta.singles(s)(a, j) -= p.particle_hole(a, i);
                       }
                   }
                   for (Index b = 0; s != u && b < v(u); ++b) {
                       eta.singles(u)(b, j) += p.hole_particle(i, b);
                   }
               });
    }

    void initial(Spin s, Spin u, Amplitudes<Real>& eta) const {
        const Four<Real> r = doubles(eta, s, u);
        const Four<const Real> g = ovov(s, u);
        for_each(r.size, [&](Index a, Index b, Index i, Index j) {
            r(a, b, i, j) += s == u ? Real(g(i, a, j, b) - g(i, b, j, a)) : g(i, a, j, b);
        });
    }

    // The terms with the intermediates of CC-EQ-013 and with W and c(klij). For equal spins
    // the antisymmetry of lambda turns P(ab) and P(ij) into the two terms of unlike spins.
    void fock_and_holes(Spin s, Spin u, const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) {
        const Index virtuals = v(s) * v(u);
        const Real plus(1), minus(-1), weight = s == u ? Real(plus / Real(2)) : plus;
        const auto& l2 = lambda.doubles(s, u);
        auto& r = eta.doubles(s, u);
        if (l2.size() == 0) {
            return;
        }
        // One hole of the second electron at a time: a matrix of ab and i or k.
        const auto slab =
            [&](auto* data,
                Index j) -> linalg::BasicMatrixView<std::remove_pointer_t<decltype(data)>> {
            return matrix(data + virtuals * o(s) * j, virtuals, o(s));
        };
        for (Index j = 0; j < o(u); ++j) {
            for (Index i = 0; i < o(s); ++i) {
                const View pair = lambda.pair(s, u, i, j);
                const MatrixView<Real> to = eta.pair(s, u, i, j);
                add_product<Real>(Form::plain, Form::plain, plus, pair, f_vv(u), to);
                add_product<Real>(Form::transposed, Form::plain, plus, f_vv(s), pair, to);
            }
            const MatrixView<Real> to = slab(r.data(), j);
            add_product<Real>(Form::plain, Form::transposed, minus, slab(l2.data(), j), f_oo(s),
                              to);
            const Four<Real> hole = w(s, u);
            for (Index l = 0; l < o(u); ++l) {
                add_product<Real>(Form::plain, Form::transposed, weight, slab(l2.data(), l),
                                  matrix<const Real>(&hole(0, 0, j, l), o(s), o(s)), to);
            }
        }
        add_product<Real>(Form::plain, Form::transposed, minus,
                          matrix(l2.data(), virtuals * o(s), o(u)), f_oo(u),
                          matrix(r.data(), virtuals * o(s), o(u)));
        // (ka|lb) as (a, b, k, l).
        Array<Real> first = buffer();
        gather(ovov(s, u).order(1, 3, 0, 2), 3, first);
        const auto& c = blocks_.holes[held(s, u)];
        for (Index j = 0; j < o(u); ++j) {
            for (Index l = 0; l < o(u); ++l) {
                add_product<Real>(Form::plain, Form::plain, plus,
                                  slab(std::as_const(first).data(), l),
                                  matrix(&c(0, 0, l, j), o(s), o(s)), slab(r.data(), j));
            }
        }
    }

    // One array G(i, a, j, b) with i, a of spin s holds everything of CCG-EQ-020 that has
    // P(ij) P(ab), and of CCG-EQ-021 one of two exchanged terms.
    void products(Spin s, Spin u, const std::vector<Array<Real>>& density,
                  const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) {
        if (x(s) == 0 || x(u) == 0) {
            return;
        }
        const Index rows = x(s), columns = x(u), n = dressing_.basis_size();
        Array<Real> sum(counter_, product(rows, columns));
        const MatrixView<Real> all = matrix(sum.data(), rows, columns);
        const View l1 = lambda.singles(s);
        {
            // CCG-EQ-025: a block with a hole column, not an integral with three virtuals.
            Array<Real> hole_column(counter_, product(n, o(s)));
            const MatrixView<Real> column = matrix(hole_column.data(), n, o(s));
            const auto& d = dressing_;
            add_product<Real>(Form::plain, Form::plain, Real(1), d.x_virtual(s).matrix, l1, column);
            d.block(
                s, u,
                {Coefficient<Real>{column, hole}, d.y_virtual(s), d.x_occupied(u), d.y_virtual(u)},
                sum);
        }
        const Index m = o(s) + v(s);
        const View d = matrix(density[position(s)].data(), m, m);
        const Four<const Real> g = ooov(s, u);
        Array<Real> gathered = buffer();
        const View integrals = gather(ovov(s, u), 2, gathered); // (k a|j b)
        for (Index b = 0; b < v(u); ++b) {
            for (Index j = 0; j < o(u); ++j) {
                const Index at = j + o(u) * b;
                const MatrixView<Real> to = matrix(&all(0, at), o(s), v(s));
                const View from = matrix(&integrals(0, at), o(s), v(s));
                for (Index a = 0; a < v(s); ++a) {
                    for (Index i = 0; i < o(s); ++i) {
                        to(i, a) += l1(a, i) * f_ov(u)(j, b);
                    }
                }
                add_product<Real>(Form::plain, Form::transposed, Real(-1),
                                  matrix(&g(0, 0, j, b), o(s), o(s)), l1, to);
                add_product<Real>(Form::transposed, Form::plain, Real(1), d.block(0, 0, o(s), o(s)),
                                  from, to);
                add_product<Real>(Form::plain, Form::transposed, Real(-1), from,
                                  d.block(o(s), o(s), v(s), v(s)), to);
            }
        }
        for (const Spin z : spins) { // over (c, k) of spin z
            add_product<Real>(
                Form::plain, Form::transposed, Real(1),
                gather(doubles_of(lambda, s, z).order(2, 0, 1, 3), 2, gathered),
                matrix(std::as_const(ring_[position(u)][position(z)]).data(), columns, x(z)), all);
        }
        const Four<const Real> from(sum.data(), o(s), v(s), o(u), v(u));
        const Four<Real> r = doubles(eta, s, u);
        for_each(r.size, [&](Index a, Index b, Index i, Index j) {
            r(a, b, i, j) += from(i, a, j, b);
            if (s == u) {
                r(a, b, i, j) -= from(i, b, j, a);
                r(a, b, i, j) -= from(j, a, i, b);
                r(a, b, i, j) += from(j, b, i, a);
            }
        });
    }

    // lambda(ac, kj) L(ik, cb) of CCG-EQ-021, with i, a of spin s.
    void crossed_ring(Spin s, Spin u, const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) const {
        Array<Real> first = buffer(), second = buffer(), result = buffer();
        const Index rows = v(s) * o(u), columns = o(s) * v(u);
        const Four<const Real> l(crossed_[position(s)].data(), o(s), o(s), v(u), v(u));
        add_product<Real>(Form::plain, Form::transposed, Real(1),
                          gather(doubles_of(lambda, s, u).order(0, 3, 2, 1), 2, first),
                          gather(l.order(0, 3, 1, 2), 2, second),
                          matrix(result.data(), rows, columns));
        const Four<const Real> from(result.data(), v(s), o(u), o(s), v(u));
        const Four<Real> r = doubles(eta, s, u);
        for_each(r.size,
                 [&](Index a, Index b, Index i, Index j) { r(a, b, i, j) += from(a, j, i, b); });
    }

    // The terms of CCG-EQ-024 with c(klij) and with (ik|bl) and Q.
    void singles_with_holes(Spin s, const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) const {
        const MatrixView<Real> r = eta.singles(s);
        Array<Real> first = buffer();
        for (const Spin u : spins) {
            const auto& stored = blocks_.holes[held(s, u)];
            const Four<const Real> c = s == Spin::beta && u == Spin::alpha
                                           ? view_of(stored).order(2, 3, 0, 1)
                                           : view_of(stored);
            const Four<const Real> g = ooov(u, s); // (lj|ka)
            for (Index a = 0; a < v(s); ++a) {
                for_each(c.size, [&](Index k, Index i, Index l, Index j) {
                    r(a, i) += c(k, i, l, j) * g(l, j, k, a);
                });
            }
            // Over (k, b, l).
            const Index inner = o(s) * v(u) * o(u);
            if (r.extent() > 0 && inner > 0) {
                add_product<Real>(Form::plain, Form::transposed, Real(-1),
                                  gather(doubles_of(lambda, s, u).order(0, 2, 1, 3), 1, first),
                                  matrix(q_ladder_[position(s)][position(u)].data(), o(s), inner),
                                  r);
            }
        }
    }

    // The last line of CCG-EQ-024.
    void singles_with_rings(Spin s, Amplitudes<Real>& eta) const {
        const MatrixView<Real> r = eta.singles(s);
        if (r.extent() == 0) {
            return;
        }
        Array<Real> first = buffer();
        for (const Spin u : spins) {
            // Over (j, k, c).
            const Index inner = o(s) * x(u);
            if (inner > 0) {
                add_product<Real>(Form::plain, Form::transposed, Real(-1),
                                  gather(ring(u, s).order(2, 3, 0, 1), 1, first),
                                  matrix(ooov_[position(s)][position(u)].data(), o(s), inner), r);
            }
        }
        const Spin z = other(s);
        const Four<const Real> e = view_of(blocks_.exchange[position(z)]); // k, j, a, c
        gather(ring(s, s).order(0, 3, 2, 1), 2, first);                    // k, j, a, c
        for (Index c = 0; c < v(s); ++c) {
            const Index like = oo(s), unlike = oo(z);
            add_product<Real>(Form::transposed, Form::plain, Real(1),
                              matrix(std::as_const(first).data() + like * v(s) * c, like, v(s)),
                              matrix(ooov(s, s).data + like * o(s) * c, like, o(s)), r);
            if (unlike > 0) {
                add_product<Real>(Form::transposed, Form::plain, Real(1),
                                  matrix(e.data + unlike * v(s) * c, unlike, v(s)),
                                  matrix(ooov(z, s).data + unlike * o(s) * c, unlike, o(s)), r);
            }
        }
    }
    Four<const Real> ring(Spin s, Spin u) const {
        return view_of(blocks_.ring[position(s)][position(u)]);
    }

    // CCG-EQ-034: the terms with (ba|kc) and (ka|bc), the hole i of the weight outside.
    void three_virtuals(Spin s, Amplitudes<Real>& eta) const {
        const auto& d = dressing_;
        const Index n = d.basis_size();
        Array<Real> rows(counter_, product(n, o(s)));
        const MatrixView<Real> all = matrix(rows.data(), n, o(s));
        const auto add = [&](Spin u, const Coefficient<Real>& nu, const Coefficient<Real>& lambda,
                             const Coefficient<Real>& kappa, const Real& sign, auto&& weight) {
            const std::array<Index, 3> size{nu.matrix.columns(), lambda.matrix.columns(),
                                            kappa.matrix.columns()};
            d.add_free_row(
                {s, u, {o(s), hole}, nu, lambda, kappa, 0, {}}, sign,
                [&](Index i, Real* to) {
                    for (Index c = 0; c < size[2]; ++c) {
                        for (Index r = 0; r < size[1]; ++r) {
                            for (Index q = 0; q < size[0]; ++q) {
                                *to++ = weight(i, q, r, c);
                            }
                        }
                    }
                },
                all);
        };
        for (const Spin u : spins) {
            const Four<const Real> direct = ring(u, s);
            add(u, d.x_virtual(s), d.x_occupied(u), d.y_virtual(u), Real(1),
                [&](Index i, Index b, Index k, Index c) { return direct(k, c, b, i); });
            const Four<const Real> crossed =
                u == s ? ring(s, s).order(0, 3, 2, 1) : view_of(blocks_.exchange[position(s)]);
            add(u, d.x_occupied(s), d.x_virtual(u), d.y_virtual(u), Real(-1),
                [&](Index i, Index k, Index b, Index c) { return crossed(k, i, b, c); });
        }
        add_product<Real>(Form::transposed, Form::plain, Real(1), d.y_virtual(s).matrix, all,
                          eta.singles(s));
    }

    // The unique elements a < b, i < j of an equal-spin block are copied to the others; the
    // diagonal is zero.
    void antisymmetrize(Spin s, Amplitudes<Real>& eta) const {
        const Four<Real> r = doubles(eta, s, s);
        for (Index j = 0; j < o(s); ++j) {
            for (Index i = 0; i <= j; ++i) {
                for (Index b = 0; b < v(s); ++b) {
                    for (Index a = 0; a <= b; ++a) {
                        const Real unique = i < j && a < b ? r(a, b, i, j) : Real(0);
                        r(a, b, i, j) = r(b, a, j, i) = unique;
                        r(b, a, i, j) = r(a, b, j, i) = -unique;
                    }
                }
            }
        }
    }

    const Amplitudes<Real>& t_;
    Counter& counter_;
    Index q_;
    Dressing<Real> dressing_;
    // The dressed Fock matrix, later with the amplitude parts in its diagonal blocks.
    std::vector<Array<Real>> f_;
    Blocks ovov_, w_;
    AllBlocks ooov_;
    AllBlocks q_ladder_; // (ik|bl) with the ladder, as (i, k, b, l)
    AllBlocks ring_;
    std::array<Array<Real>, 2> crossed_;
    ConnectedBlocks<Real> blocks_;
    Counter::Charge blocks_charge_;
};

} // namespace

template <RealScalar Real>
std::unique_ptr<MultiplierEquations<Real>>
spin_block_multipliers(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                       const Amplitudes<Real>& t, Counter& counter) {
    return std::make_unique<SpinBlockMultipliers<Real>>(space, backend, t, counter);
}

#define MAHOQC_CC_MULTIPLIERS(Real)                                                                \
    template std::unique_ptr<MultiplierEquations<Real>> spin_block_multipliers(                    \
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
