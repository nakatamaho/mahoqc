#ifndef MAHOQC_CC_SRC_TRIPLES_HOLES_HPP
#define MAHOQC_CC_SRC_TRIPLES_HOLES_HPP

// Pass 1 of triples_derivative(): what one triple of holes adds, over all particles. Private
// to cc. See docs/design/cc-gradients.md, "Triples", for the counting.
//
// In spin blocks the arrays of a triple i < j of spin s and k of spin u are T = t3, Q = q
// and Y = y with the particles (a, b, c), antisymmetric in a, b. The other blocks follow by
// CCG-EQ-049. The source of equal spins is collected in A with s(ij) = A(ij) - A(ji).

#include "triples_gradient.hpp"

namespace mahoqc::cc::detail::triples_kernel {

template <RealScalar Real> class HoleContributions {
  public:
    using View = ConstMatrixView<Real>;
    using Out = MatrixView<Real>;
    using Slices = typename HoleTriples<Real>::Slices;
    using Holes = std::array<Index, 3>;

    HoleContributions(const ReferenceSpace<Real>& space, const HoleTriples<Real>& kernel,
                      const Amplitudes<Real>& t, Amplitudes<Real>& source,
                      TriplesWeights<Real>& weights, DensitySum<Real>& density, Counter& counter)
        : space_(space), kernel_(kernel), t_(t), source_(source), weights_(weights),
          density_(density), square_(counter, size()), other_(counter, size()) {}

    // The arrays hold W or w and the two parts of U or z; they are overwritten.
    template <typename Denominator>
    void add(const Denominator& denominator, Spin s, Spin u, const Holes& holes,
             const std::array<Index, 3>& particles, Array<Real>& w, Array<Real>& x, Array<Real>& y,
             const Slices& slices) {
        divide(denominator, particles, distinct(space_.closed_shell, s == u), w, x, y);
        if (space_.closed_shell) {
            closed(holes, w, x, y, slices);
        } else if (s == u) {
            equal(s, holes, w, x, slices);
        } else {
            mixed(s, holes, w, x, y, slices);
        }
    }

    // The source from its sums, with its symmetry exactly.
    void finish() {
        if (space_.closed_shell) {
            finish_closed();
            return;
        }
        for (const Spin s : spins) {
            const auto [o, v] = source_.counts(s);
            for (Index j = 0; j < o; ++j) {
                for (Index i = 0; i <= j; ++i) {
                    const Out ij = source_.pair(s, s, i, j), ji = source_.pair(s, s, j, i);
                    for (Index b = 0; b < v; ++b) {
                        for (Index a = 0; a <= b; ++a) {
                            const Real one = i == j || a == b ? Real(0) : Real(ij(a, b) - ji(a, b));
                            ij(a, b) = ji(b, a) = one;
                            ij(b, a) = ji(a, b) = Real(-one);
                        }
                    }
                }
            }
        }
    }

  private:
    // The six orders and their signs.
    struct Order {
        std::size_t p, q, r;
        int sign;
    };
    static constexpr std::array<Order, 6> orders{
        {{0, 1, 2, 1}, {0, 2, 1, -1}, {1, 0, 2, -1}, {1, 2, 0, 1}, {2, 0, 1, 1}, {2, 1, 0, -1}}};
    static constexpr Form same = Form::plain, turned = Form::transposed;

    Index o(Spin s) const { return t_.counts(s).occupied; }
    Index v(Spin s) const { return t_.counts(s).virtuals; }
    // Two particles, or a particle and a hole.
    Index size() const {
        const Index most = std::max(v(Spin::alpha), v(Spin::beta));
        return product(most, std::max({most, o(Spin::alpha), o(Spin::beta)}));
    }
    static Real half() { return Real(1) / Real(2); }

    // A zero matrix in the first scratch array, and any one in the second.
    Out cleared(Index rows, Index columns) {
        std::fill_n(square_.data(), rows * columns, Real(0));
        return matrix(square_.data(), rows, columns);
    }
    Out second(Index rows, Index columns) { return matrix(other_.data(), rows, columns); }

    // The doubles of a particle and a hole of spin s, then of the other spin.
    template <typename Element, typename Tensor> static Four<Element> seen(Tensor& d, bool first) {
        const Four<Element> stored(d.data(), d.dimension(0), d.dimension(1), d.dimension(2),
                                   d.dimension(3));
        return first ? stored : stored.order(1, 0, 3, 2);
    }

    // The place of G(., ., c, i) and of H(., ., k, a).
    Real* g_layer(Spin s, Spin u, Index c, Index i) {
        const Index n = v(s), m = v(u);
        return weights_.g(s, u).data() + (full() ? n * n : n * (n + 1) / 2) * (c + m * i);
    }
    Real* h_layer(Spin s, Spin u, Index k, Index a) {
        const Index n = o(s), m = o(u);
        return weights_.h(s, u).data() + (full() ? n * n : n * (n + 1) / 2) * (k + m * a);
    }
    bool full() const { return weights_.storage() == WeightStorage::full; }
    // G(b, d, c, i) += factor m(b, d).
    void add_g(Spin s, Spin u, Index c, Index i, const Real& factor, const View& m) {
        Real* next = g_layer(s, u, c, i);
        const Index n = v(s);
        if (full()) {
            for (Index d = 0; d < n; ++d) {
                for (Index b = 0; b < n; ++b) {
                    *next++ += factor * m(b, d);
                }
            }
            return;
        }
        const Real one = factor * half();
        for (Index d = 0; d < n; ++d) {
            *next++ += factor * m(d, d);
            for (Index b = d + 1; b < n; ++b) {
                *next++ += one * Real(m(b, d) + m(d, b));
            }
        }
    }
    // H(l, j, k, a) += factor m(a, l) for all l and a.
    void add_h(Spin s, Spin u, Index j, Index k, const Real& factor, const View& m) {
        const Index n = o(s);
        const Real one = factor * half();
        for (Index a = 0; a < m.rows(); ++a) {
            Real* const to = h_layer(s, u, k, a);
            for (Index l = 0; l < n; ++l) {
                if (full()) {
                    to[l + n * j] += factor * m(a, l);
                } else {
                    to[TriplesWeights<Real>::pair(l, j, n)] += (l == j ? factor : one) * m(a, l);
                }
            }
        }
    }
    // K(j, b, k, c) += factor m(b, c), and the exchanged element if asked for.
    void add_k(Spin s, Spin u, Index j, Index k, const Real& factor, const View& m,
               bool exchanged) {
        const bool stored = space_.closed_shell || s == u || s == Spin::alpha;
        const Spin x = stored ? s : u, y = stored ? u : s;
        const Four<Real> to(weights_.k(x, y).data(), o(x), v(x), o(y), v(y));
        for (Index c = 0; c < m.columns(); ++c) {
            for (Index b = 0; b < m.rows(); ++b) {
                const Real one = factor * m(b, c);
                (stored ? to(j, b, k, c) : to(k, c, j, b)) += one;
                if (exchanged) {
                    to(k, c, j, b) += one;
                }
            }
        }
    }

    // m(b, c) = g(j, b, k, c) as one column.
    template <typename Element> View column(Index rows, Index columns, Element&& element) {
        Real* next = other_.data();
        for (Index c = 0; c < columns; ++c) {
            for (Index b = 0; b < rows; ++b) {
                *next++ = element(b, c);
            }
        }
        return matrix<const Real>(other_.data(), rows * columns, 1);
    }

    // ---- closed shell: CCG-EQ-055 and CCG-EQ-056 ------------------------------------------
    void closed(const Holes& h, Array<Real>& w, Array<Real>& x, Array<Real>& y,
                const Slices& slices) {
        const Index n = v(Spin::alpha);
        // Each ordered triple once: six orders, those of two equal holes twice.
        const Real weight = h[0] == h[1] || h[1] == h[2] ? half() : Real(1);
        permute(w, n, y);
        const Out m = cleared(n, n);
        for (std::size_t p = 0; p < 3; ++p) {
            add_contracted<Real>(weight, x.data(), y.data(), {n, n, n}, p, m);
        }
        density_.add_symmetric(Spin::alpha, false, Real(1), m);
        for (Index e = 0; e < x.size(); ++e) {
            x.data()[e] += w.data()[e];
        }
        permute(x, n, w); // w is r[y] now, y is r[t3], x is free
        for (const auto& [p, q, r, sign] : orders) {
            const Holes holes{h[p], h[q], h[r]};
            reorder(w, n, {p, q, r}, weight, x);
            closed_with_y(holes, x, *slices.own[r]);
            reorder(y, n, {p, q, r}, weight, x);
            closed_with_t(holes, x);
        }
    }
    // to(a, b, c) = factor from(...) with a, b, c at the places p, q, r.
    static void reorder(const Array<Real>& from, Index n, const std::array<std::size_t, 3>& places,
                        const Real& factor, Array<Real>& to) {
        const std::array<Index, 3> stride{1, n, n * n};
        const Index one = stride[places[0]], two = stride[places[1]], three = stride[places[2]];
        Real* next = to.data();
        for (Index c = 0; c < n; ++c) {
            for (Index b = 0; b < n; ++b) {
                const Real* const x = from.data() + two * b + three * c;
                for (Index a = 0; a < n; ++a) {
                    *next++ = factor * x[one * a];
                }
            }
        }
    }
    // x is r[y] for the holes i, j, k.
    void closed_with_y(const Holes& holes, const Array<Real>& x,
                       const typename HoleTriples<Real>::Slice& slice) {
        constexpr Spin s = Spin::alpha, u = Spin::beta;
        const auto [i, j, k] = holes;
        const Index n = v(s), nn = n * n, occ = o(s);
        const Real two(2);
        const Four<const Real> g = kernel_.ooov(s, u);
        add_product<Real>(same, turned, two, matrix(x.data(), n, nn),
                          matrix(slice.values.data(), n, nn), source_.pair(s, u, i, j));
        Real* const first = &source_.doubles(s, u)(0, 0, i, 0);
        add_product<Real>(same, turned, Real(-two), matrix(x.data(), nn, n),
                          View(&g(0, j, k, 0), occ, n, occ * occ * occ),
                          Out(first, nn, occ, nn * occ));
        for (Index c = 0; c < n; ++c) {
            const Out m = cleared(n, n);
            add_product<Real>(turned, same, two, matrix(x.data() + nn * c, n, n),
                              t_.pair(s, u, i, j), m);
            add_g(s, u, c, k, Real(1), m);
        }
        const Out m = cleared(n, occ);
        add_product<Real>(turned, same, Real(-two), matrix(x.data(), nn, n),
                          View(&t_.doubles(s, u)(0, 0, i, 0), nn, occ, nn * occ), m);
        add_h(s, u, j, k, Real(1), m);
    }
    // x is r[t3] for the holes i, j, k.
    void closed_with_t(const Holes& holes, const Array<Real>& x) {
        constexpr Spin s = Spin::alpha, u = Spin::beta;
        const auto [i, j, k] = holes;
        const Index n = v(s), nn = n * n, occ = o(s);
        const View by_first = matrix(x.data(), n, nn), by_last = matrix(x.data(), nn, n);
        // The sum over c of f(k, c), into the matrix (a, b).
        const Out m = cleared(n, n);
        add_product<Real>(same, same, Real(1), by_last,
                          matrix(&space_.spin(s).fock(occ, k), n, Index{1}),
                          matrix(m.data(), nn, Index{1}));
        const Out to = source_.pair(s, u, i, j);
        for (Index b = 0; b < n; ++b) {
            for (Index a = 0; a < n; ++a) {
                to(a, b) += m(a, b);
            }
        }
        const Four<const Real> g = kernel_.ovov(s, u);
        const View integrals =
            column(n, n, [&, j = j, k = k](Index b, Index c) { return g(j, b, k, c); });
        add_product<Real>(same, same, Real(1), by_first, integrals,
                          source_.singles(s).block(0, i, n, 1));
        const Out line = cleared(n, 1);
        add_product<Real>(same, same, half(), by_first,
                          matrix(t_.pair(s, u, j, k).data(), nn, Index{1}), line);
        add_density(s, i, line);
        const Out sums = cleared(n, n);
        add_product<Real>(turned, same, Real(1), by_first, t_.singles(s).block(0, i, n, 1),
                          matrix(sums.data(), nn, Index{1}));
        add_k(s, u, j, k, Real(1), sums, false);
    }
    void add_density(Spin s, Index i, const View& line) {
        for (Index a = 0; a < line.rows(); ++a) {
            density_.add_mixed(s, a, i, line(a, 0));
        }
    }
    // The means of the two orders, CCG-EQ-058, and K with both orders equal.
    void finish_closed() {
        constexpr Spin s = Spin::alpha, u = Spin::beta;
        const Index n = v(s), occ = o(s), x = n * occ;
        auto& singles = source_.singles(s);
        for (Index e = 0; e < x; ++e) {
            singles.data()[e] *= half();
        }
        auto& d = source_.doubles(s, u);
        const auto place = [&](Index p, Index q) -> Real& { return d(p % n, q % n, p / n, q / n); };
        for (Index q = 0; q < x; ++q) {
            for (Index p = 0; p < q; ++p) {
                place(p, q) = place(q, p) = half() * Real(place(p, q) + place(q, p));
            }
        }
        const Real third = Real(1) / Real(3);
        for (Index j = 0; j < occ; ++j) {
            for (Index i = 0; i < occ; ++i) {
                const Out ij = source_.pair(s, u, i, j);
                for (Index b = 0; b < n; ++b) {
                    for (Index a = 0; a <= b; ++a) {
                        const Real one = ij(a, b), two = ij(b, a);
                        ij(a, b) = third * Real(Real(one + one) + two);
                        ij(b, a) = third * Real(Real(two + two) + one);
                    }
                }
            }
        }
        const auto k = weights_.k(s, u);
        for (Index q = 0; q < x; ++q) {
            for (Index p = 0; p < q; ++p) {
                Real &one = k[static_cast<std::size_t>(p + x * q)],
                     &two = k[static_cast<std::size_t>(q + x * p)];
                one = two = half() * Real(one + two);
            }
        }
    }

    // ---- spin blocks: CCG-EQ-050 to CCG-EQ-052 --------------------------------------------
    // A(ij) += factor (m - m^T).
    void add_antisymmetric(Spin s, Index i, Index j, const Real& factor, const View& m) {
        const Out to = source_.pair(s, s, i, j);
        for (Index b = 0; b < m.columns(); ++b) {
            for (Index a = 0; a < m.rows(); ++a) {
                to(a, b) += factor * Real(m(a, b) - m(b, a));
            }
        }
    }
    // The columns A(., ., i, j) for all j.
    Out columns(Spin s, Index i) {
        const Index nn = v(s) * v(s), occ = o(s);
        return {&source_.doubles(s, s)(0, 0, i, 0), nn, occ, std::max(Index{1}, nn * occ)};
    }

    // Three equal spins; w is T, x is Q.
    void equal(Spin s, const Holes& h, Array<Real>& w, Array<Real>& x, const Slices& slices) {
        const Index n = v(s), nn = n * n, occ = o(s);
        const Real quarter = Real(1) / Real(4);
        const Out d = cleared(n, n);
        add_contracted<Real>(quarter, x.data(), w.data(), {n, n, n}, 0, d);
        density_.add_symmetric(s, false, Real(1), d);
        for (Index e = 0; e < x.size(); ++e) {
            x.data()[e] += w.data()[e];
        }
        const View t_first = matrix(std::as_const(w).data(), n, nn),
                   t_last = matrix(std::as_const(w).data(), nn, n),
                   y_first = matrix(std::as_const(x).data(), n, nn),
                   y_last = matrix(std::as_const(x).data(), nn, n);
        const Four<const Real> g = kernel_.ooov(s, s), gv = kernel_.ovov(s, s);
        const auto& f = space_.spin(s).fock;
        for (const auto& [p, q, r, sign] : orders) {
            const Index i = h[p], j = h[q], k = h[r];
            const Real plus = one_with<Real>(sign);
            // - y(i j k, a b c) (l j|k c) for all l.
            add_product<Real>(same, turned, Real(-plus), y_last,
                              View(&g(0, j, k, 0), occ, n, occ * occ * occ), columns(s, i));
            const Out m = cleared(n, occ);
            add_product<Real>(turned, same, Real(-plus * half()), y_last,
                              kernel_.over_holes(s, s, j), m);
            add_h(s, s, i, k, Real(1), m);
            if (q > r) {
                continue;
            }
            // Both orders of j and k give the same.
            const View integrals =
                column(n, n, [&, j, k](Index b, Index c) { return gv(j, b, k, c); });
            add_product<Real>(same, same, plus, t_first, integrals,
                              source_.singles(s).block(0, i, n, 1));
            const Out line = cleared(n, 1);
            add_product<Real>(same, same, Real(plus * quarter), t_first,
                              matrix(t_.pair(s, s, j, k).data(), nn, Index{1}), line);
            add_density(s, i, line);
            const Out sums = cleared(n, n);
            add_product<Real>(turned, same, plus, t_first, t_.singles(s).block(0, i, n, 1),
                              matrix(sums.data(), nn, Index{1}));
            add_k(s, s, j, k, half(), sums, true);
        }
        for (std::size_t r = 0; r < 3; ++r) {
            const Index i = h[r == 0 ? 1 : 0], j = h[r == 2 ? 1 : 2], k = h[r];
            const Real plus = one_with<Real>(r == 1 ? -1 : 1);
            const Out m = cleared(n, n);
            add_product<Real>(same, turned, plus, y_first,
                              matrix(slices.own[r]->values.data(), n, nn), m);
            add_antisymmetric(s, i, j, Real(1), m);
            add_product<Real>(same, same, plus, t_last, matrix(&f(occ, k), n, Index{1}),
                              matrix(source_.pair(s, s, i, j).data(), nn, Index{1}));
            for (Index c = 0; c < n; ++c) {
                const Out one = cleared(n, n);
                add_product<Real>(same, turned, plus,
                                  matrix(std::as_const(x).data() + nn * c, n, n),
                                  t_.pair(s, s, i, j), one);
                add_g(s, s, c, k, Real(1), one);
            }
        }
    }

    // Two holes of spin s and k of the other spin; w is T, x is Q, y is free.
    void mixed(Spin s, const Holes& h, Array<Real>& w, Array<Real>& x, Array<Real>& y,
               const Slices& slices) {
        const Spin u = other(s);
        const Index n = v(s), m = v(u);
        const Out own = cleared(n, n);
        add_contracted<Real>(half(), x.data(), w.data(), {n, n, m}, 0, own);
        density_.add_symmetric(s, false, Real(1), own);
        const Out last = cleared(m, m);
        add_contracted<Real>(Real(half() * half()), x.data(), w.data(), {n, n, m}, 2, last);
        density_.add_symmetric(u, false, Real(1), last);
        for (Index e = 0; e < x.size(); ++e) {
            x.data()[e] += w.data()[e];
        }
        mixed_unique(s, h, w, x, *slices.own[2]);
        const Real* turned_y = x.data(); // Y(a; the other two in the order of the doubles)
        if (s == Spin::beta) {
            const Four<const Real> from(x.data(), n, n, m, 1);
            for_each({n, m, n, 1}, [&](Index a, Index c, Index b, Index) {
                y.data()[a + n * (c + m * b)] = from(a, b, c, 0);
            });
            turned_y = y.data();
        }
        for (std::size_t p = 0; p < 2; ++p) {
            mixed_ordered(s, {h[p], h[1 - p], h[2]}, Real(p == 0 ? 1 : -1), w, x, turned_y,
                          *slices.own[1 - p], *slices.cross[1 - p]);
        }
    }

    // What both orders of i and j give alike.
    void mixed_unique(Spin s, const Holes& h, const Array<Real>& w, const Array<Real>& x,
                      const typename HoleTriples<Real>::Slice& slice) {
        const Spin u = other(s);
        const auto [i, j, k] = h;
        const Index n = v(s), m = v(u), nn = n * n, last = o(u);
        const Real one(1), quarter = Real(1) / Real(4);
        const View t_last = matrix(w.data(), nn, m);
        const Four<const Real> g = kernel_.ovov(s, s);
        // Equal spins, the third one of the other.
        const Out sums = cleared(n, n);
        add_product<Real>(same, turned, one, matrix(x.data(), n, n * m),
                          matrix(slice.values.data(), n, n * m), sums);
        add_antisymmetric(s, i, j, one, sums);
        add_product<Real>(same, same, one, t_last,
                          matrix(&space_.spin(u).fock(last, k), m, Index{1}),
                          matrix(source_.pair(s, s, i, j).data(), nn, Index{1}));
        // The singles and the density of the other spin.
        const View integrals =
            column(n, n, [&, i = i, j = j](Index a, Index b) { return g(i, a, j, b); });
        add_product<Real>(turned, same, one, t_last, integrals,
                          source_.singles(u).block(0, k, m, 1));
        const Out line = cleared(m, 1);
        add_product<Real>(turned, same, quarter, t_last,
                          matrix(t_.pair(s, s, i, j).data(), nn, Index{1}), line);
        add_density(u, k, line);
        const Out product = cleared(n, n);
        add_product<Real>(same, same, one, t_last, t_.singles(u).block(0, k, m, 1),
                          matrix(product.data(), nn, Index{1}));
        add_k(s, s, i, j, half(), product, true);
        for (Index c = 0; c < m; ++c) {
            const Out part = cleared(n, n);
            add_product<Real>(same, turned, one, matrix(x.data() + nn * c, n, n),
                              t_.pair(s, s, i, j), part);
            add_g(s, u, c, k, one, part);
        }
    }

    // The order i, j of the first two holes, with its sign. `same_slice` and `cross_slice` are
    // (b d|c j) with b, d of spin s and of the other spin, c of spin s; z is Y(a; b, c) with
    // b, c in the order of the doubles of unlike spins.
    void mixed_ordered(Spin s, const Holes& h, const Real& plus, const Array<Real>& w,
                       const Array<Real>& x, const Real* z,
                       const typename HoleTriples<Real>::Slice& same_slice,
                       const typename HoleTriples<Real>::Slice& cross_slice) {
        const Spin u = other(s);
        const bool first = s == Spin::alpha;
        const auto [i, j, k] = h;
        const Index n = v(s), m = v(u), nn = n * n, occ = o(s), last = o(u);
        const Real minus = -plus;
        const Four<const Real> su = kernel_.ooov(s, u), us = kernel_.ooov(u, s),
                               ss = kernel_.ooov(s, s), gv = kernel_.ovov(s, u);
        const Four<const Real> t = seen<const Real>(t_.doubles(Spin::alpha, Spin::beta), first);
        const Four<Real> to = seen<Real>(source_.doubles(Spin::alpha, Spin::beta), first);
        const View t_first = matrix(w.data(), n, n * m);
        const View mixed_pair = first ? t_.pair(s, u, i, k) : t_.pair(u, s, k, i);

        // Equal spins: - y(i j k, a b c) (l j|k c) for all l.
        add_product<Real>(same, turned, minus, matrix(x.data(), nn, m),
                          View(&su(0, j, k, 0), occ, m, occ * occ * last), columns(s, i));
        // Unlike spins, the third one of spin s: the two terms with three particles.
        const Out sums = cleared(n, m);
        for (Index d = 0; d < n; ++d) {
            add_product<Real>(same, turned, plus, View(x.data() + n * d, n, m, nn),
                              matrix(cross_slice.values.data() + m * m * d, m, m), sums);
        }
        add_product<Real>(same, same, plus, matrix(same_slice.values.data(), n, nn),
                          matrix(x.data(), nn, m), sums);
        for (Index b = 0; b < m; ++b) {
            for (Index a = 0; a < n; ++a) {
                to(a, b, i, k) += sums(a, b);
            }
        }
        // Those with three holes, and the Fock matrix with T.
        const View by_other(&us(0, k, j, 0), last, n, last * last * occ),
            by_same(&ss(0, i, j, 0), occ, n, occ * occ * occ);
        for (Index b = 0; b < m; ++b) {
            const View layer = matrix(x.data() + nn * b, n, n);
            const Out other_holes = cleared(n, last);
            add_product<Real>(same, turned, minus, layer, by_other, other_holes);
            for (Index l = 0; l < last; ++l) {
                for (Index a = 0; a < n; ++a) {
                    to(a, b, i, l) += other_holes(a, l);
                }
            }
            const Out own_holes = cleared(n, occ);
            add_product<Real>(same, turned, minus, layer, by_same, own_holes);
            for (Index l = 0; l < occ; ++l) {
                for (Index a = 0; a < n; ++a) {
                    to(a, b, l, k) += own_holes(a, l);
                }
            }
            const Out field = cleared(n, 1);
            add_product<Real>(same, same, plus, matrix(w.data() + nn * b, n, n),
                              matrix(&space_.spin(s).fock(occ, j), n, Index{1}), field);
            for (Index a = 0; a < n; ++a) {
                to(a, b, i, k) += field(a, 0);
            }
        }
        // The singles, the density and K of spin s.
        const View integrals =
            column(n, m, [&, j = j, k = k](Index b, Index c) { return gv(j, b, k, c); });
        add_product<Real>(same, same, plus, t_first, integrals,
                          source_.singles(s).block(0, i, n, 1));
        const View doubles =
            column(n, m, [&, j = j, k = k](Index b, Index c) { return t(b, c, j, k); });
        const Out line = cleared(n, 1);
        add_product<Real>(same, same, Real(plus * half()), t_first, doubles, line);
        add_density(s, i, line);
        const Out product = cleared(n, m);
        add_product<Real>(turned, same, plus, t_first, t_.singles(s).block(0, i, n, 1),
                          matrix(product.data(), n * m, Index{1}));
        add_k(s, u, j, k, half(), product, false);

        // G of the pairs (s, s) and (u, s) for the hole j.
        for (Index c = 0; c < n; ++c) {
            const View layer(x.data() + n * c, n, m, nn); // Y(b, c, d)
            const Out own = cleared(n, n);
            add_product<Real>(same, first ? turned : same, plus, layer, mixed_pair, own);
            add_g(s, s, c, j, Real(1), own);
            const Out unlike = cleared(m, m);
            add_product<Real>(turned, first ? same : turned, plus, layer, mixed_pair, unlike);
            add_g(u, s, c, j, Real(1), unlike);
        }
        // H of the pairs (s, u), (s, s) and (u, s).
        const Out to_u = cleared(m, occ);
        add_product<Real>(turned, same, Real(minus * half()), matrix(x.data(), nn, m),
                          kernel_.over_holes(s, s, j), to_u);
        add_h(s, u, i, k, Real(1), to_u);
        const View y_first = matrix(z, n, n * m);
        const Out to_s = cleared(n, occ);
        add_product<Real>(same, same, plus, y_first, kernel_.over_holes(s, u, k), to_s);
        add_h(s, s, i, j, Real(1), to_s);
        const Out from_u = cleared(n, last);
        add_product<Real>(same, same, plus, y_first, kernel_.over_holes(u, s, i), from_u);
        add_h(u, s, k, j, Real(1), from_u);
    }

    const ReferenceSpace<Real>& space_;
    const HoleTriples<Real>& kernel_;
    const Amplitudes<Real>& t_;
    Amplitudes<Real>& source_;
    TriplesWeights<Real>& weights_;
    DensitySum<Real>& density_;
    Array<Real> square_, other_;
};

} // namespace mahoqc::cc::detail::triples_kernel

#endif
