// The coefficients of the dressed operator: CCG-EQ-015 to 018 and CCG-EQ-027, 028.
#include "connected.hpp"

#include <algorithm>
#include <type_traits>

namespace mahoqc::cc {
namespace detail {
namespace {

using namespace kernel;

template <RealScalar Real> Real pair_weight(Spin s, Spin u) {
    return s == u ? Real(Real(1) / Real(2)) : Real(1);
}
// The matrix of the first two indices for one value of the last one.
template <typename Element, typename Tensor>
linalg::BasicMatrixView<Element> slab(Tensor& x, Index last) {
    const Index rows = x.dimension(0) * x.dimension(1), columns = x.dimension(2);
    return matrix<Element>(x.size() == 0 ? x.data() : x.data() + rows * columns * last, rows,
                           columns);
}
template <typename Scalar> void clear(linalg::Tensor4<Scalar>& x) {
    std::fill_n(x.data(), x.size(), Scalar(0));
}

// x(p, r, q, s) and x(q, s, p, r) get the middle of both.
template <RealScalar Real> void exchange_electrons(linalg::Tensor4<Real>& x) {
    const Index pairs = x.dimension(0) * x.dimension(1);
    const MatrixView<Real> m = matrix(x.data(), pairs, pairs);
    for (Index q = 0; q < pairs; ++q) {
        for (Index p = 0; p < q; ++p) {
            m(p, q) = m(q, p) = Real(m(p, q) / Real(2) + m(q, p) / Real(2));
        }
    }
}

// c(k, i, l, j) = w sum over a, b of t(ab, kl) lambda(ab, ij).
template <RealScalar Real>
void holes(const linalg::Tensor4<Real>& t, const linalg::Tensor4<Real>& lambda, const Real& weight,
           linalg::Tensor4<Real>& c) {
    clear(c);
    if (t.size() == 0) {
        return;
    }
    for (Index j = 0; j < c.dimension(3); ++j) {
        for (Index l = 0; l < c.dimension(2); ++l) {
            add_product<Real>(Form::transposed, Form::plain, weight, slab<const Real>(t, l),
                              slab<const Real>(lambda, j),
                              matrix(&c(0, 0, l, j), c.dimension(0), c.dimension(1)));
        }
    }
}

// CCG-EQ-016.
template <RealScalar Real>
void rings(const Amplitudes<Real>& t, const Amplitudes<Real>& lambda, ConnectedBlocks<Real>& to,
           Array<Real>& first, Array<Real>& second, Array<Real>& third) {
    const auto x = [&](Spin s) -> Index { return t.counts(s).occupied * t.counts(s).virtuals; };
    for (const Spin s : spins) {
        for (const Spin u : spins) {
            auto& r = to.ring[position(s)][position(u)];
            clear(r);
            for (const Spin z : spins) {
                // Over i, a of spin z.
                add_product<Real>(Form::plain, Form::plain, Real(1),
                                  gather(doubles_of(t, z, s).order(3, 1, 2, 0), 2, first),
                                  gather(doubles_of(lambda, z, u).order(2, 0, 1, 3), 2, second),
                                  matrix(r.data(), x(s), x(u)));
            }
        }
        // Over a of spin s and i of the other spin, (k, c) by (j, b).
        const Spin z = other(s);
        const auto [o, vs] = t.counts(s);
        const Index v = t.counts(z).virtuals;
        std::fill_n(third.data(), o * v * o * v, Real(0));
        add_product<Real>(Form::plain, Form::plain, Real(1),
                          gather(doubles_of(t, s, z).order(2, 1, 3, 0), 2, first),
                          gather(doubles_of(lambda, s, z).order(3, 0, 2, 1), 2, second),
                          matrix(third.data(), o * v, o * v));
        const Four<const Real> from(third.data(), o, v, o, v);
        auto& e = to.exchange[position(s)];
        for_each(from.size,
                 [&](Index k, Index c, Index j, Index b) { e(k, j, b, c) = from(k, c, j, b); });
    }
}

// The first two of CCG-EQ-028.
template <RealScalar Real>
void closed_rings(const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
                  ConnectedBlocks<Real>& to, Array<Real>& first, Array<Real>& second) {
    const Real half = Real(1) / Real(2);
    const auto [o, v] = t.counts(Spin::alpha);
    const Index x = o * v;
    const auto a = doubles_of(t, Spin::alpha, Spin::beta);
    const auto l = doubles_of(lambda, Spin::alpha, Spin::beta);
    auto &s = to.exchange[0], &r = to.ring[0][0];
    clear(s);
    add_product<Real>(Form::plain, Form::plain, Real(1), gather(a.order(3, 0, 2, 1), 2, first),
                      gather(l.order(2, 1, 0, 3), 2, second), matrix(s.data(), x, x));
    for (Index k = 0; k < r.size(); ++k) {
        r.data()[k] = -half * s.data()[k];
    }
    add_product<Real>(Form::plain, Form::plain, half,
                      combined(a.order(3, 1, 2, 0), a.order(3, 0, 2, 1), 2, first),
                      combined(l.order(2, 0, 1, 3), l.order(2, 1, 0, 3), 2, second),
                      matrix(r.data(), x, x));
}

// The terms of c(klcd) without a ring, as (c, d, k, l) in `sum`.
template <RealScalar Real>
void pairs_without_rings(const linalg::Tensor4<Real>& t, const linalg::Tensor4<Real>& c,
                         const Real& weight, ConstMatrixView<Real> d1, ConstMatrixView<Real> d2,
                         Array<Real>& sum) {
    const Index v1 = t.dimension(0), v2 = t.dimension(1), o1 = t.dimension(2), o2 = t.dimension(3),
                vv = v1 * v2;
    std::copy_n(t.data(), t.size(), sum.data());
    const auto d_oo = [](const ConstMatrixView<Real>& d, Index o) { return d.block(0, 0, o, o); };
    const auto d_vv = [](const ConstMatrixView<Real>& d, Index o, Index v) {
        return d.block(o, o, v, v);
    };
    for (Index l = 0; l < o2; ++l) {
        const MatrixView<Real> to = matrix(sum.data() + vv * o1 * l, vv, o1);
        add_product<Real>(Form::plain, Form::transposed, Real(1), slab<const Real>(t, l),
                          d_oo(d1, o1), to);
        for (Index j = 0; j < o2; ++j) {
            add_product<Real>(Form::plain, Form::transposed, weight, slab<const Real>(t, j),
                              matrix(&c(0, 0, l, j), o1, o1), to);
        }
        for (Index k = 0; k < o1; ++k) {
            const ConstMatrixView<Real> pair = matrix(&t(0, 0, k, l), v1, v2);
            const MatrixView<Real> cd = matrix(sum.data() + vv * (k + o1 * l), v1, v2);
            add_product<Real>(Form::transposed, Form::plain, Real(-1), d_vv(d1, o1, v1), pair, cd);
            add_product<Real>(Form::plain, Form::plain, Real(-1), pair, d_vv(d2, o2, v2), cd);
        }
    }
    add_product<Real>(Form::plain, Form::transposed, Real(1), matrix(t.data(), vv * o1, o2),
                      d_oo(d2, o2), matrix(sum.data(), vv * o1, o2));
}

// Of CCG-EQ-018 for the spins s, u.
template <RealScalar Real>
void pairs(const Amplitudes<Real>& t, const std::vector<Array<Real>>& d, Spin s, Spin u,
           ConnectedBlocks<Real>& blocks, std::array<Array<Real>, 3>& buffer) {
    auto& to = blocks.pairs[held(s, u)];
    const auto [o1, v1] = t.counts(s);
    const auto [o2, v2] = t.counts(u);
    if (to.size() == 0) {
        return;
    }
    const auto square = [&](Spin z) {
        const Index m = t.counts(z).occupied + t.counts(z).virtuals;
        return matrix(d[position(z)].data(), m, m);
    };
    auto& [first, second, third] = buffer;
    pairs_without_rings<Real>(t.doubles(s, u), blocks.holes[held(s, u)], pair_weight<Real>(s, u),
                              square(s), square(u), first);
    const Four<const Real> sum(first.data(), v1, v2, o1, o2);
    for_each(view_of(to).size,
             [&](Index k, Index c, Index l, Index e) { to(k, c, l, e) = sum(c, e, k, l); });

    std::ranges::fill(third.span(), Real(0));
    for (const Spin z : spins) { // over b, j of spin z
        add_product<Real>(Form::plain, Form::plain, Real(1),
                          matrix(std::as_const(blocks.ring[position(s)][position(z)]).data(),
                                 o1 * v1, t.counts(z).occupied * t.counts(z).virtuals),
                          gather(doubles_of(t, z, u).order(0, 2, 3, 1), 2, first),
                          matrix(third.data(), o1 * v1, o2 * v2));
    }
    const Four<const Real> ring(third.data(), o1, v1, o2, v2);
    for_each(view_of(to).size, [&](Index k, Index c, Index l, Index e) {
        to(k, c, l, e) += ring(k, c, l, e);
        if (s == u) {
            to(k, c, l, e) -= ring(l, c, k, e);
        }
    });
    if (s == u) {
        exchange_electrons(to);
        return;
    }
    // Over j of spin u and b of spin s, (k, d) by (l, c).
    std::fill_n(third.data(), o1 * v2 * o2 * v1, Real(0));
    add_product<Real>(
        Form::plain, Form::transposed, Real(1),
        gather(doubles_of(t, s, u).order(2, 1, 3, 0), 2, first),
        gather(view_of(std::as_const(blocks.exchange[position(u)])).order(0, 3, 1, 2), 2, second),
        matrix(third.data(), o1 * v2, o2 * v1));
    const Four<const Real> cross(third.data(), o1, v2, o2, v1);
    for_each(view_of(to).size,
             [&](Index k, Index c, Index l, Index e) { to(k, c, l, e) += cross(k, e, l, c); });
}

// The last of CCG-EQ-028.
template <RealScalar Real>
void closed_pairs(const Amplitudes<Real>& t, const std::vector<Array<Real>>& d,
                  ConnectedBlocks<Real>& blocks, std::array<Array<Real>, 3>& buffer) {
    auto& to = blocks.pairs[2];
    const auto [o, v] = t.counts(Spin::alpha);
    const Index x = o * v;
    if (x == 0) {
        return;
    }
    const auto a = doubles_of(t, Spin::alpha, Spin::beta);
    const ConstMatrixView<Real> one = matrix(d[0].data(), o + v, o + v);
    const auto ring = matrix(std::as_const(blocks.ring[0][0]).data(), x, x),
               exchange = matrix(std::as_const(blocks.exchange[0]).data(), x, x);
    auto& [first, second, third] = buffer;
    pairs_without_rings<Real>(t.doubles(Spin::alpha, Spin::beta), blocks.holes[2], Real(1), one,
                              one, first);
    const Four<const Real> sum(first.data(), v, v, o, o);
    for_each(view_of(to).size,
             [&](Index k, Index c, Index l, Index e) { to(k, c, l, e) = sum(c, e, k, l); });
    const auto direct = a.order(0, 2, 3, 1), crossed = a.order(1, 2, 3, 0); // b, j by l, d
    const MatrixView<Real> result = matrix(to.data(), x, x);
    add_product<Real>(Form::plain, Form::plain, Real(1), ring, combined(direct, crossed, 2, second),
                      result);
    add_product<Real>(Form::plain, Form::plain, Real(1), exchange, gather(direct, 2, second),
                      result);
    // S(lc, bj) t(bd, kj) as (l, c, k, d).
    std::ranges::fill(third.span(), Real(0));
    add_product<Real>(Form::plain, Form::plain, Real(1), exchange,
                      gather(a.order(0, 3, 2, 1), 2, second), matrix(third.data(), x, x));
    const Four<const Real> cross(third.data(), o, v, o, v);
    for_each(view_of(to).size,
             [&](Index k, Index c, Index l, Index e) { to(k, c, l, e) += cross(l, c, k, e); });
    exchange_electrons(to);
}

} // namespace

template <RealScalar Real>
std::vector<Array<Real>> dressed_density(const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
                                         Counter& counter) {
    const bool closed = t.closed_shell();
    std::vector<Array<Real>> all;
    const Index q = ring_dimension(t);
    Array<Real> first(counter, product(q, q)), second(counter, product(q, q));
    for (std::size_t s = 0; s < (closed ? 1U : 2U); ++s) {
        const auto [o, v] = t.counts(spins[s]);
        const Index m = sum(o, v);
        all.emplace_back(counter, product(m, m));
        const MatrixView<Real> d = matrix(all.back().data(), m, m);
        const auto& l1 = lambda.singles(spins[s]);
        for (Index i = 0; i < o; ++i) {
            for (Index a = 0; a < v; ++a) {
                d(o + a, i) = l1(a, i);
            }
        }
        for (const Spin u : spins) {
            if (closed && u == spins[s]) {
                continue; // u is the other spin, with 2 t - t' and 2 lambda - lambda'
            }
            const auto a = doubles_of(t, spins[s], u), l = doubles_of(lambda, spins[s], u);
            const Real weight = closed ? Real(1) : pair_weight<Real>(spins[s], u);
            const auto& singles = lambda.singles(u);
            for_each(a.size, [&](Index c, Index e, Index k, Index i) {
                d(k, o + c) +=
                    singles(e, i) *
                    (closed ? Real(Real(2) * a(c, e, k, i) - a(e, c, k, i)) : a(c, e, k, i));
            });
            const auto multipliers = [&](std::size_t i, std::size_t j, std::size_t k) {
                const auto direct = l.order(i, j, k, 3);
                return closed ? combined(direct, l.order(1, 0, 2, 3).order(i, j, k, 3), 1, first)
                              : gather(direct, 1, first);
            };
            // Over a, i, j, and over a, b, i.
            add_product<Real>(Form::plain, Form::transposed, weight, multipliers(0, 1, 2),
                              gather(a, 1, second), d.block(o, o, v, v));
            const auto amplitudes = gather(a.order(2, 0, 1, 3), 1, second);
            add_product<Real>(Form::plain, Form::transposed, Real(-weight), amplitudes,
                              multipliers(2, 0, 1), d.block(0, 0, o, o));
        }
        finite(std::as_const(all.back()).span(), "multiplier density");
    }
    return all;
}

template <RealScalar Real>
ConnectedBlocks<Real> zero_blocks(const Amplitudes<Real>& t, bool with_pairs) {
    using Tensor = linalg::Tensor4<Real>;
    ConnectedBlocks<Real> r;
    r.closed_shell = t.closed_shell();
    for (const Spin s : spins) {
        const auto [o, v] = t.counts(s);
        if (!r.closed_shell) {
            const Index other_v = t.counts(other(s)).virtuals;
            r.exchange[position(s)] = Tensor(o, o, other_v, other_v);
        } else if (s == Spin::alpha) {
            r.exchange[0] = Tensor(o, v, v, o);
        }
        for (const Spin u : spins) {
            if (!r.closed_shell || (s == u && s == Spin::alpha)) {
                r.ring[position(s)][position(u)] =
                    Tensor(o, v, t.counts(u).virtuals, t.counts(u).occupied);
            }
        }
    }
    for (const auto& [s, u] : held_pairs) {
        if (r.closed_shell && s == u) {
            continue;
        }
        const auto [os, vs] = t.counts(s);
        const auto [ou, vu] = t.counts(u);
        r.holes[held(s, u)] = Tensor(os, os, ou, ou);
        if (with_pairs) {
            r.pairs[held(s, u)] = Tensor(os, vs, ou, vu);
        }
    }
    return r;
}

template <RealScalar Real>
void check_blocks(const ConnectedBlocks<Real>& blocks, const Amplitudes<Real>& t) {
    const auto wanted = [&](const linalg::Tensor4<Real>& x, std::array<Index, 4> size) {
        for (Index k = 0; k < 4; ++k) {
            require(x.dimension(k) == size[static_cast<std::size_t>(k)],
                    "cc densities: shape of the connected blocks");
        }
    };
    const bool closed = t.closed_shell();
    require(blocks.closed_shell == closed, "cc densities: closed shell and spin blocks are mixed");
    if (!has_excitation(t)) {
        require(blocks.bytes() == 0, "cc densities: connected blocks without an excitation");
        return;
    }
    for (const Spin s : spins) {
        const auto [o, v] = t.counts(s);
        const Index vz = t.counts(other(s)).virtuals;
        const bool one = closed && s == Spin::alpha;
        wanted(blocks.exchange[position(s)], one      ? std::array{o, v, v, o}
                                             : closed ? std::array<Index, 4>{}
                                                      : std::array{o, o, vz, vz});
        for (const Spin u : spins) {
            wanted(blocks.ring[position(s)][position(u)],
                   closed && !(one && u == s)
                       ? std::array<Index, 4>{}
                       : std::array{o, v, t.counts(u).virtuals, t.counts(u).occupied});
        }
    }
    for (const auto& [s, u] : held_pairs) {
        const auto [os, vs] = t.counts(s);
        const auto [ou, vu] = t.counts(u);
        const bool absent = closed && s == u;
        wanted(blocks.holes[held(s, u)],
               absent ? std::array<Index, 4>{} : std::array{os, os, ou, ou});
        wanted(blocks.pairs[held(s, u)],
               absent ? std::array<Index, 4>{} : std::array{os, vs, ou, vu});
    }
}

template <RealScalar Real>
void contract(const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
              ConnectedBlocks<Real>& blocks, Counter& counter) {
    const Index qq = product(ring_dimension(t), ring_dimension(t));
    {
        Array<Real> first(counter, qq), second(counter, qq);
        if (t.closed_shell()) {
            closed_rings(t, lambda, blocks, first, second);
        } else {
            Array<Real> third(counter, qq);
            rings(t, lambda, blocks, first, second, third);
        }
    }
    for (const auto& [s, u] : held_pairs) {
        if (t.closed_shell() && s == u) {
            continue;
        }
        auto& c = blocks.holes[held(s, u)];
        holes(t.doubles(s, u), lambda.doubles(s, u), pair_weight<Real>(s, u), c);
        if (s == u || t.closed_shell()) {
            exchange_electrons(c);
        }
    }
    finite(blocks, "contraction of multipliers");
}

template <RealScalar Real>
void complete_pairs(const Amplitudes<Real>& t, const std::vector<Array<Real>>& d,
                    ConnectedBlocks<Real>& blocks, Counter& counter) {
    const Index qq = product(ring_dimension(t), ring_dimension(t));
    std::array<Array<Real>, 3> buffer{Array<Real>(counter, qq), Array<Real>(counter, qq),
                                      Array<Real>(counter, qq)};
    if (t.closed_shell()) {
        closed_pairs(t, d, blocks, buffer);
    } else {
        for (const auto& [s, u] : held_pairs) {
            pairs(t, d, s, u, blocks, buffer);
        }
    }
    finite(blocks, "contraction of multipliers");
}

} // namespace detail

template <RealScalar Real> Index ConnectedBlocks<Real>::bytes() const {
    Index elements = 0;
    detail::each_block(*this, [&](const Tensor& x) { elements = detail::sum(elements, x.size()); });
    return detail::product(elements, detail::element_bytes<Real>());
}

template <RealScalar Real>
ConnectedBlocks<Real> connected_blocks(const ReferenceSpace<Real>& space, const Amplitudes<Real>& t,
                                       const Amplitudes<Real>& lambda) {
    const Index n = space.spin(Spin::alpha).occupied.rows();
    detail::validate(space, n, t);
    detail::validate(space, n, lambda);
    detail::kernel::finite(t, "amplitude");
    detail::kernel::finite(lambda, "multiplier");
    if (!detail::has_excitation(t)) {
        ConnectedBlocks<Real> none;
        none.closed_shell = t.closed_shell();
        return none;
    }
    auto blocks = detail::zero_blocks(t, true);
    // The arrays are those of the step "rings" in the plan of the densities.
    const Index x = t.counts(Spin::alpha).occupied + t.counts(Spin::alpha).virtuals,
                y = t.counts(Spin::beta).occupied + t.counts(Spin::beta).virtuals,
                q = detail::ring_dimension(t);
    const Index plan =
        detail::product(detail::sum(detail::product(3, detail::product(q, q)),
                                    detail::sum(detail::product(x, x), detail::product(y, y))),
                        detail::element_bytes<Real>());
    detail::Counter counter(plan, plan);
    const auto d = detail::dressed_density(t, lambda, counter);
    detail::contract(t, lambda, blocks, counter);
    detail::complete_pairs(t, d, blocks, counter);
    return blocks;
}

#define MAHOQC_CC_CONNECTED(Real)                                                                  \
    template struct ConnectedBlocks<Real>;                                                         \
    template ConnectedBlocks<Real> connected_blocks(                                               \
        const ReferenceSpace<Real>&, const Amplitudes<Real>&, const Amplitudes<Real>&);            \
    template std::vector<detail::Array<Real>> detail::dressed_density(                             \
        const Amplitudes<Real>&, const Amplitudes<Real>&, Counter&);                               \
    template void detail::check_blocks(const ConnectedBlocks<Real>&, const Amplitudes<Real>&);     \
    template ConnectedBlocks<Real> detail::zero_blocks(const Amplitudes<Real>&, bool);             \
    template void detail::contract(const Amplitudes<Real>&, const Amplitudes<Real>&,               \
                                   ConnectedBlocks<Real>&, Counter&);                              \
    template void detail::complete_pairs(const Amplitudes<Real>&,                                  \
                                         const std::vector<detail::Array<Real>>&,                  \
                                         ConnectedBlocks<Real>&, Counter&);

MAHOQC_CC_CONNECTED(std::type_identity_t<Binary32>)
MAHOQC_CC_CONNECTED(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_CONNECTED(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_CONNECTED(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
