#ifndef MAHOQC_CC_SRC_TRIPLES_PARTICLES_HPP
#define MAHOQC_CC_SRC_TRIPLES_PARTICLES_HPP

// Pass 2 of triples_derivative(): the numerators of one triple of particles for all holes and
// the density of the holes. Private to cc. See docs/design/cc-gradients.md, "Triples".
//
// The arrays have the holes (i, j, k) as indices, first fastest. The traversal of pass 1
// serves with the roles exchanged: a >= b >= c for the closed shell, a < b < c for equal
// spins, a < b with every c of the other spin.

#include "triples_gradient.hpp"

namespace mahoqc::cc::detail::triples_kernel {

template <RealScalar Real> class ParticlePass {
  public:
    using View = ConstMatrixView<Real>;
    using Particles = std::array<Index, 3>;

    ParticlePass(const ReferenceSpace<Real>& space, const HoleTriples<Real>& kernel,
                 const PackedParticles<Real>& packed, const Amplitudes<Real>& t,
                 DensitySum<Real>& density, Counter& counter)
        : space_(space), kernel_(kernel), packed_(packed), t_(t), density_(density),
          w_(counter, cube()), x_(counter, cube()), y_(counter, cube()), buffer_(counter, cube()),
          reordered_(counter, product(product(holes(), holes()), particles())),
          row_(counter, product(particles(), holes())),
          square_(counter, product(holes(), holes())) {}

    // E(T) in this order of summation.
    Real run() {
        each_block(space_, [this](Spin s, Spin u) { block(s, u); });
        return energy_.part(0);
    }

  private:
    static constexpr Form same = Form::plain, turned = Form::transposed;
    // CC-EQ-028: one particle, or hole, and the two others in their order.
    struct Choice {
        std::size_t one, two, three;
        int sign;
    };
    static constexpr std::array<Choice, 3> choices{{{0, 1, 2, 1}, {1, 0, 2, -1}, {2, 0, 1, 1}}};

    Index o(Spin s) const { return t_.counts(s).occupied; }
    Index v(Spin s) const { return t_.counts(s).virtuals; }
    Index holes() const { return std::max(o(Spin::alpha), o(Spin::beta)); }
    Index particles() const { return std::max(v(Spin::alpha), v(Spin::beta)); }
    Index cube() const { return product(product(holes(), holes()), holes()); }

    void block(Spin s, Spin u) {
        const bool is_closed = space_.closed_shell, equal_spins = !is_closed && s == u;
        const Denominators<Real> gaps(space_, s, u);
        const Index n = o(s), m = o(u);
        const Index size = n * n * m;
        each_hole_triple(is_closed, equal_spins, v(s), v(u), [&](Index a, Index b, Index c) {
            const Particles p{a, b, c};
            for (Array<Real>* to : {&w_, &x_, &y_}) {
                std::fill_n(to->data(), size, Real(0));
            }
            if (is_closed) {
                closed_connected(p);
                closed_disconnected(p);
            } else if (equal_spins) {
                equal_connected(s, p);
                equal_disconnected(s, p);
            } else {
                mixed_connected(s, p);
                mixed_disconnected(s, p);
            }
            for (const Array<Real>* from : {&w_, &x_, &y_}) {
                finite(from->span().first(static_cast<std::size_t>(size)), "triples numerator");
            }
            const auto denominator = [&](Index i, Index j, Index k) -> Real {
                return gaps({i, j, k}, a, b, c);
            };
            energy_.add(denominator, is_closed, equal_spins, p, n, m, w_, x_, y_);
            divide(denominator, {n, n, m}, distinct(is_closed, equal_spins), w_, x_, y_);
            add_density(s, u, p);
        });
    }

    // The block of the holes in CCG-EQ-051 or CCG-EQ-056; w is t3, x is q.
    void add_density(Spin s, Spin u, const Particles& p) {
        const Index n = o(s), m = o(u);
        const std::array<Index, 3> size{n, n, m};
        const Real minus(-1), two(2);
        if (space_.closed_shell) {
            permute(w_, n, y_);
            // Each ordered triple once: six orders, those of two equal particles twice.
            const Real weight = p[0] == p[1] || p[1] == p[2] ? Real(minus / two) : minus;
            const auto sum = cleared(n, n);
            for (std::size_t mode = 0; mode < 3; ++mode) {
                add_contracted<Real>(weight, x_.data(), y_.data(), size, mode, sum);
            }
            density_.add_symmetric(s, true, Real(1), sum);
            return;
        }
        const auto own = cleared(n, n);
        add_contracted<Real>(Real(minus / (s == u ? Real(4) : two)), x_.data(), w_.data(), size, 0,
                             own);
        density_.add_symmetric(s, true, Real(1), own);
        if (s != u) {
            const auto last = cleared(m, m);
            add_contracted<Real>(Real(minus / Real(4)), x_.data(), w_.data(), size, 2, last);
            density_.add_symmetric(u, true, Real(1), last);
        }
    }
    MatrixView<Real> cleared(Index rows, Index columns) {
        std::fill_n(square_.data(), rows * columns, Real(0));
        return matrix(square_.data(), rows, columns);
    }

    // ---- factors --------------------------------------------------------------------------
    // to(d, k) += factor (b d|c k).
    void add_row(Spin s, Spin u, Index b, Index c, const Real& factor) {
        const Index n = v(s);
        const Real* const first = packed_.row(s, u, c);
        for (Index k = 0; k < o(u); ++k) {
            const Real* const from = first + packed_.stride(s, u) * k;
            Real* const to = row_.data() + n * k;
            for (Index d = 0; d < n; ++d) {
                to[d] += factor * from[TriplesWeights<Real>::pair(b, d, n)];
            }
        }
    }
    View row(Spin s, Index columns) const { return matrix(row_.data(), v(s), columns); }
    void clear_row(Spin s, Index columns) { std::fill_n(row_.data(), v(s) * columns, Real(0)); }

    // t(a, b, i, l) as the matrix (i, l) for the stored doubles of one pair of spins.
    View pairs_of_holes(Spin s, Spin u, Index a, Index b) {
        const auto& d = t_.doubles(s, u);
        Real* next = square_.data();
        for (Index l = 0; l < o(u); ++l) {
            for (Index i = 0; i < o(s); ++i) {
                *next++ = d(a, b, i, l);
            }
        }
        return matrix<const Real>(square_.data(), o(s), o(u));
    }
    // The same for i of spin s and l of spin u, whichever is alpha.
    View unlike_holes(Spin s, Index a, Index b) {
        const Spin u = other(s);
        const auto& d = t_.doubles(Spin::alpha, Spin::beta);
        Real* next = square_.data();
        for (Index l = 0; l < o(u); ++l) {
            for (Index i = 0; i < o(s); ++i) {
                *next++ = s == Spin::alpha ? d(a, b, i, l) : d(b, a, l, i);
            }
        }
        return matrix<const Real>(square_.data(), o(s), o(u));
    }
    // t(d, a, i, j) with d as the row and (i, j) as the column, in place.
    View first_running(Spin s, Spin u, Index a) const {
        const auto& d = t_.doubles(s, u);
        const Index n = d.dimension(0), m = d.dimension(1);
        return {d.data() + n * a, n, d.dimension(2) * d.dimension(3), std::max(Index{1}, n * m)};
    }
    // The doubles of unlike spins with the particle a of spin `fixed` and d of the other one:
    // (d; hole of alpha, hole of beta).
    View other_running(Spin fixed, Index a) {
        if (fixed == Spin::beta) {
            return first_running(Spin::alpha, Spin::beta, a);
        }
        const auto& d = t_.doubles(Spin::alpha, Spin::beta);
        const Index n = d.dimension(0), m = d.dimension(1), all = d.dimension(2) * d.dimension(3);
        Real* next = reordered_.data();
        for (Index ij = 0; ij < all; ++ij) {
            const Real* const from = d.data() + a + n * m * ij;
            for (Index b = 0; b < m; ++b) {
                *next++ = from[n * b];
            }
        }
        return matrix<const Real>(reordered_.data(), m, all);
    }
    MatrixView<Real> buffer(Index rows, Index columns) {
        std::fill_n(buffer_.data(), rows * columns, Real(0));
        return matrix(buffer_.data(), rows, columns);
    }
    // w(i, j, k) += term(i, j, k).
    template <typename Term> void add_to_w(Index n, Index m, Term&& term) {
        Real* next = w_.data();
        for (Index k = 0; k < m; ++k) {
            for (Index j = 0; j < n; ++j) {
                for (Index i = 0; i < n; ++i) {
                    *next++ += term(i, j, k);
                }
            }
        }
    }

    // ---- CC-EQ-033 ------------------------------------------------------------------------
    void closed_connected(const Particles& e) {
        constexpr std::array<std::array<std::size_t, 3>, 6> orders{
            {{0, 1, 2}, {1, 0, 2}, {0, 2, 1}, {2, 0, 1}, {1, 2, 0}, {2, 1, 0}}};
        constexpr Spin s = Spin::alpha, u = Spin::beta;
        const Index n = o(s), nn = n * n;
        const std::array<Index, 3> stride{1, n, nn};
        const Four<const Real> g = kernel_.ooov(s, u);
        for (const auto& [p, q, r] : orders) {
            const Index a = e[p], b = e[q], c = e[r];
            // buffer(j, i, k), the sum over d of t(d, a, j, i) (b d|c k).
            clear_row(s, n);
            add_row(s, u, b, c, Real(1));
            add_product<Real>(turned, same, Real(1), first_running(s, u, a), row(s, n),
                              buffer(nn, n));
            add_scattered(n, stride[q], stride[p], stride[r]);
            // buffer(i, j, k), minus the sum over l of t(a, b, i, l) (l j|k c).
            add_product<Real>(same, same, Real(-1), pairs_of_holes(s, u, a, b),
                              matrix(&g(0, 0, 0, c), n, nn), buffer(n, nn));
            add_scattered(n, stride[p], stride[q], stride[r]);
        }
    }
    // w += buffer, whose indices have these strides in w.
    void add_scattered(Index n, Index first, Index second, Index third) {
        const Real* next = buffer_.data();
        for (Index k = 0; k < n; ++k) {
            for (Index j = 0; j < n; ++j) {
                Real* const to = w_.data() + second * j + third * k;
                for (Index i = 0; i < n; ++i) {
                    to[first * i] += *next++;
                }
            }
        }
    }
    void closed_disconnected(const Particles& e) {
        constexpr Spin s = Spin::alpha, u = Spin::beta;
        const auto [a, b, c] = e;
        const Index n = o(s);
        const auto& t1 = t_.singles(s);
        const auto& t2 = t_.doubles(s, u);
        const auto& f = space_.spin(s).fock;
        const Four<const Real> g = kernel_.ovov(s, u);
        Index next = 0;
        for (Index k = 0; k < n; ++k) {
            for (Index j = 0; j < n; ++j) {
                for (Index i = 0; i < n; ++i, ++next) {
                    x_.data()[next] = t1(a, i) * g(j, b, k, c) + t1(b, j) * g(i, a, k, c) +
                                      t1(c, k) * g(i, a, j, b);
                    y_.data()[next] = f(n + a, i) * t2(b, c, j, k) + f(n + b, j) * t2(a, c, i, k) +
                                      f(n + c, k) * t2(a, b, i, j);
                }
            }
        }
    }

    // ---- CC-EQ-028, three equal spins -----------------------------------------------------
    void equal_connected(Spin s, const Particles& e) {
        const Index n = o(s), nn = n * n;
        const Four<const Real> g = kernel_.ooov(s, s);
        const Four<const Real> z(buffer_.data(), n, n, n, 1);
        // buffer(j, k, i), the sum over d of t(a, d, j, k) [(b d|c i) - (c d|b i)].
        const auto particles_part = buffer(nn, n);
        for (const auto& [p, q, r, sign] : choices) {
            clear_row(s, n);
            add_row(s, s, e[q], e[r], Real(1));
            add_row(s, s, e[r], e[q], Real(-1));
            add_product<Real>(turned, same, one_with<Real>(-sign), first_running(s, s, e[p]),
                              row(s, n), particles_part);
        }
        add_to_w(n, n, [&z](Index i, Index j, Index k) -> Real {
            return Real(Real(z(j, k, i, 0) - z(i, k, j, 0)) - z(j, i, k, 0));
        });
        // buffer(i, j, k), minus the sum over l of t(b, c, i, l) (l j|k a).
        const auto holes_part = buffer(n, nn);
        for (const auto& [p, q, r, sign] : choices) {
            add_product<Real>(same, same, one_with<Real>(-sign), pairs_of_holes(s, s, e[q], e[r]),
                              matrix(&g(0, 0, 0, e[p]), n, nn), holes_part);
        }
        add_to_w(n, n, [&z](Index i, Index j, Index k) -> Real {
            const Real one = z(i, j, k, 0) - z(i, k, j, 0), two = z(j, i, k, 0) - z(j, k, i, 0),
                       three = z(k, j, i, 0) - z(k, i, j, 0);
            return Real(Real(one - two) - three);
        });
    }
    void equal_disconnected(Spin s, const Particles& e) {
        const Index n = o(s);
        const auto& t1 = t_.singles(s);
        const auto& t2 = t_.doubles(s, s);
        const auto& f = space_.spin(s).fock;
        const Four<const Real> g = kernel_.ovov(s, s);
        for (const auto& [x, y, z, particle_sign] : choices) {
            const Index a = e[x], b = e[y], c = e[z];
            for (const auto& [p, q, r, hole_sign] : choices) {
                const Real factor = one_with<Real>(particle_sign * hole_sign);
                std::array<Index, 3> h{};
                Index next = 0;
                for (h[2] = 0; h[2] < n; ++h[2]) {
                    for (h[1] = 0; h[1] < n; ++h[1]) {
                        for (h[0] = 0; h[0] < n; ++h[0], ++next) {
                            const Index i = h[p], j = h[q], k = h[r];
                            x_.data()[next] +=
                                factor * t1(a, i) * Real(g(j, b, k, c) - g(k, b, j, c));
                            y_.data()[next] += factor * f(n + a, i) * t2(b, c, j, k);
                        }
                    }
                }
            }
        }
    }

    // ---- CC-EQ-031 ------------------------------------------------------------------------
    void mixed_connected(Spin s, const Particles& e) {
        const Spin u = other(s);
        const bool first = s == Spin::alpha;
        const auto [a, b, c] = e;
        const Index n = o(s), m = o(u), nn = n * n;
        const Real one(1), minus(-1);
        const Four<const Real> su = kernel_.ooov(s, u), us = kernel_.ooov(u, s),
                               ss = kernel_.ooov(s, s);
        const MatrixView<Real> w = matrix(w_.data(), nn, m);
        // t(a, d, i, j) (b d|c k) is minus t(d, a, i, j) (b d|c k).
        for (const bool exchanged : {false, true}) {
            clear_row(s, m);
            add_row(s, u, exchanged ? a : b, c, one);
            add_product<Real>(turned, same, exchanged ? one : minus,
                              first_running(s, s, exchanged ? b : a), row(s, m), w);
        }
        // buffer(hole of alpha, hole of beta, j) with a double of unlike spins.
        const auto unlike = buffer(product(n, m), n);
        clear_row(s, n);
        add_row(s, s, a, b, one);
        add_row(s, s, b, a, minus);
        add_product<Real>(turned, same, one, other_running(u, c), row(s, n), unlike);
        for (const bool exchanged : {false, true}) {
            clear_row(u, n);
            add_row(u, s, c, exchanged ? a : b, one);
            add_product<Real>(turned, same, exchanged ? minus : one,
                              other_running(s, exchanged ? b : a), row(u, n), unlike);
        }
        const Four<const Real> stored(buffer_.data(), first ? n : m, first ? m : n, n, 1);
        const Four<const Real> z = first ? stored : stored.order(1, 0, 2, 3); // z(i, k, j)
        add_to_w(n, m, [&z](Index i, Index j, Index k) -> Real {
            return Real(z(i, k, j, 0) - z(j, k, i, 0));
        });

        // buffer(i, j, k), minus t(a, b, i, l) (l j|k c).
        add_product<Real>(same, same, minus, pairs_of_holes(s, s, a, b),
                          matrix(&su(0, 0, 0, c), n, n * m), buffer(n, n * m));
        const Four<const Real> own(buffer_.data(), n, n, m, 1);
        add_to_w(n, m, [&own](Index i, Index j, Index k) -> Real {
            return Real(own(i, j, k, 0) - own(j, i, k, 0));
        });
        // buffer(i, k, j), minus t(a, c, i, l) (l k|j b) with l of the other spin.
        const MatrixView<Real> across = buffer(n, m * n);
        for (const bool exchanged : {false, true}) {
            add_product<Real>(same, same, exchanged ? one : minus,
                              unlike_holes(s, exchanged ? b : a, c),
                              matrix(&us(0, 0, 0, exchanged ? a : b), m, m * n), across);
        }
        const Four<const Real> q(buffer_.data(), n, m, n, 1);
        add_to_w(n, m, [&q](Index i, Index j, Index k) -> Real {
            return Real(q(i, k, j, 0) - q(j, k, i, 0));
        });
        // buffer(k, i, j), minus t(a, c, l, k) (l i|j b).
        const auto last = buffer(m, nn);
        for (const bool exchanged : {false, true}) {
            add_product<Real>(turned, same, exchanged ? one : minus,
                              unlike_holes(s, exchanged ? b : a, c),
                              matrix(&ss(0, 0, 0, exchanged ? a : b), n, nn), last);
        }
        const Four<const Real> r(buffer_.data(), m, n, n, 1);
        add_to_w(n, m, [&r](Index i, Index j, Index k) -> Real {
            return Real(r(k, i, j, 0) - r(k, j, i, 0));
        });
    }
    void mixed_disconnected(Spin s, const Particles& e) {
        const Spin u = other(s);
        const auto [a, b, c] = e;
        const Index n = o(s), m = o(u);
        const auto &t1 = t_.singles(s), &t1_other = t_.singles(u);
        const auto &f = space_.spin(s).fock, &f_other = space_.spin(u).fock;
        const auto& equal_doubles = t_.doubles(s, s);
        const auto& d = t_.doubles(Spin::alpha, Spin::beta);
        const Four<const Real> g = kernel_.ovov(s, u), gs = kernel_.ovov(s, s);
        const auto t2 = [&d, first = s == Spin::alpha](Index p, Index r, Index i,
                                                       Index k) -> const Real& {
            return first ? d(p, r, i, k) : d(r, p, k, i);
        };
        Index next = 0;
        for (Index k = 0; k < m; ++k) {
            for (Index j = 0; j < n; ++j) {
                for (Index i = 0; i < n; ++i, ++next) {
                    x_.data()[next] = t1(a, i) * g(j, b, k, c) - t1(b, i) * g(j, a, k, c) -
                                      t1(a, j) * g(i, b, k, c) + t1(b, j) * g(i, a, k, c) +
                                      t1_other(c, k) * Real(gs(i, a, j, b) - gs(j, a, i, b));
                    y_.data()[next] = f(n + a, i) * t2(b, c, j, k) - f(n + b, i) * t2(a, c, j, k) -
                                      f(n + a, j) * t2(b, c, i, k) + f(n + b, j) * t2(a, c, i, k) +
                                      f_other(m + c, k) * equal_doubles(a, b, i, j);
                }
            }
        }
    }

    const ReferenceSpace<Real>& space_;
    const HoleTriples<Real>& kernel_;
    const PackedParticles<Real>& packed_;
    const Amplitudes<Real>& t_;
    DensitySum<Real>& density_;
    Array<Real> w_, x_, y_, buffer_, reordered_, row_, square_;
    TriplesEnergy<Real> energy_;
};

} // namespace mahoqc::cc::detail::triples_kernel

#endif
