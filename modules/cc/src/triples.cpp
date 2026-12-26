#include "triples.hpp"

#include "evaluate.hpp"
#include "solver.hpp"

#include <optional>
#include <type_traits>

namespace mahoqc::cc {
namespace detail {
namespace {

using namespace kernel;

constexpr bool triple_possible(bool equal, OrbitalCounts s, OrbitalCounts u) {
    return equal ? s.occupied >= 3 && s.virtuals >= 3
                 : s.occupied >= 2 && s.virtuals >= 2 && u.occupied >= 1 && u.virtuals >= 1;
}

template <typename Scalar> void check_space(const ReferenceSpace<Scalar>& space, Index n) {
    check_one_set(space);
    for (const Spin s : spins) {
        const SpinSpace<Scalar>& c = space.spin(s);
        const Index active = sum(c.occupied.columns(), c.virtuals.columns());
        require(active <= n && c.occupied.rows() == n && c.virtuals.rows() == n &&
                    c.frozen_density.rows() == n && c.frozen_density.columns() == n &&
                    c.fock.rows() == active && c.fock.columns() == active &&
                    c.energies.size() == active,
                "cc triples: shape of the reference");
    }
}

template <typename Scalar>
void check_amplitudes(const ReferenceSpace<Scalar>& space, const Amplitudes<Scalar>& t) {
    require(t.closed_shell() == space.closed_shell,
            "cc triples: closed shell and spin blocks are mixed");
    for (const Spin s : spins) {
        const auto [o, v] = space.spin(s).counts();
        const OrbitalCounts given = t.counts(s);
        require(given.occupied == o && given.virtuals == v && t.singles(s).rows() == v &&
                    t.singles(s).columns() == o,
                "cc triples: shape of the singles");
    }
    for (const auto& [s, u] : held_pairs) {
        if (t.closed_shell() && s == u) {
            continue;
        }
        const auto [os, vs] = space.spin(s).counts();
        const auto [ou, vu] = space.spin(u).counts();
        const auto& d = t.doubles(s, u);
        require(d.dimension(0) == vs && d.dimension(1) == vu && d.dimension(2) == os &&
                    d.dimension(3) == ou,
                "cc triples: shape of the doubles");
    }
}

// action(spin of the first two, spin of the third) for the blocks that have a triple,
// in the order of the sums.
template <typename Scalar, typename Action>
void each_block(const ReferenceSpace<Scalar>& space, Action&& action) {
    if (space.closed_shell) {
        const OrbitalCounts c = space.spin(Spin::alpha).counts();
        if (triple_possible(false, c, c)) {
            action(Spin::alpha, Spin::beta);
        }
        return;
    }
    for (const Spin s : spins) {
        for (const Spin u : {s, other(s)}) {
            if (triple_possible(s == u, space.spin(s).counts(), space.spin(u).counts())) {
                action(s, u);
            }
        }
    }
}

// action(i, j, k) in the order of docs/design/cc.md, "Triples".
template <typename Action>
void each_hole_triple(bool closed, bool equal, Index o, Index last, Action&& action) {
    if (closed) {
        for (Index i = 1; i < o; ++i) {
            for (Index j = 0; j <= i; ++j) {
                for (Index k = 0; k <= j; ++k) {
                    if (k < i) {
                        action(i, j, k);
                    }
                }
            }
        }
        return;
    }
    for (Index i = 0; i < o; ++i) {
        for (Index j = i + 1; j < o; ++j) {
            for (Index k = equal ? j + 1 : 0; k < last; ++k) {
                action(i, j, k);
            }
        }
    }
}

// action(a, b, c), the first fastest, for the particles that the energy sums with such
// holes. In spin blocks each triple is taken once, as those of the holes are: 36 of equal
// and 4 of mixed spins are the same, which cancels the weights of CC-EQ-032.
template <typename Action>
void each_particle_triple(bool closed, bool equal, Index v, Index last, Action&& action) {
    for (Index c = 0; c < last; ++c) {
        const Index ends = equal ? c : v;
        for (Index b = 0; b < ends; ++b) {
            for (Index a = 0; a < (closed ? v : b); ++a) {
                action(a, b, c);
            }
        }
    }
}

template <RealScalar Real> std::string shown(const Real& x) {
    return math::is_finite(x) ? format_decimal(x) : "nonfinite";
}

// The occupied minus the virtual energies.
template <typename Scalar> class Denominators {
  public:
    using Real = typename scalar_traits<Scalar>::real_type;
    Denominators(const ReferenceSpace<Scalar>& space, Spin s, Spin u)
        : first_(&space.spin(s)), last_(&space.spin(u)) {}
    // The negative sum of the three gaps.
    Real operator()(const std::array<Index, 3>& h, Index a, Index b, Index c) const {
        return -Real(Real(gap(*first_, h[0], a) + gap(*first_, h[1], b)) + gap(*last_, h[2], c));
    }

  private:
    static Real gap(const SpinSpace<Scalar>& c, Index i, Index a) {
        return Real(c.energies(c.counts().occupied + a) - c.energies(i));
    }
    const SpinSpace<Scalar>*first_, *last_;
};

// Every triple that the energy sums, with nonzero numerator or not.
template <typename Scalar> void check_triples_denominators(const ReferenceSpace<Scalar>& space) {
    using Real = typename scalar_traits<Scalar>::real_type;
    finite(space.gap_limit, "gap limit");
    if (space.gap_limit < Real(0)) {
        throw Error(ErrorKind::numerical_failure,
                    "CCSD gap limit " + format_decimal(space.gap_limit) + " is negative");
    }
    each_block(space, [&](Spin s, Spin u) -> void {
        const Real limit = Real(Real(-3) * space.gap_limit);
        finite(limit, "limit of the triples denominators");
        const Denominators<Scalar> denominator(space, s, u);
        const OrbitalCounts one = space.spin(s).counts(), two = space.spin(u).counts();
        const bool closed = space.closed_shell, equal = !closed && s == u;
        each_hole_triple(
            closed, equal, one.occupied, two.occupied, [&](Index i, Index j, Index k) -> void {
                const auto test = [&](Index a, Index b, Index c) -> void {
                    const Real x = denominator({i, j, k}, a, b, c);
                    if (x < limit && math::is_finite(x)) {
                        return;
                    }
                    const auto orbital = [&](Index p, Spin of) -> std::string {
                        return ' ' + std::to_string(p + 1) +
                               (closed              ? ""
                                : of == Spin::alpha ? " alpha"
                                                    : " beta");
                    };
                    throw Error(ErrorKind::numerical_failure,
                                "CCSD triples denominator of the active holes" + orbital(i, s) +
                                    orbital(j, s) + orbital(k, u) + " and particles" +
                                    orbital(a, s) + orbital(b, s) + orbital(c, u) + ": " +
                                    shown(x) + " must be below " + format_decimal(limit));
                };
                each_particle_triple(closed, equal, one.virtuals, two.virtuals, test);
            });
    });
}

template <typename Scalar> class Triples {
  public:
    using Real = typename scalar_traits<Scalar>::real_type;
    using View = ConstMatrixView<Scalar>;

    Triples(const ReferenceSpace<Scalar>& space, const ContractionBackend<Scalar>& backend,
            const Amplitudes<Scalar>& t, const TriplesObserver<Scalar>& observer, Counter& counter)
        : space_(space), backend_(backend), t_(t), observer_(observer), counter_(counter),
          closed_(space.closed_shell), work_(counter, workspace()) {}

    TriplesParts<Scalar> run() {
        blocks();
        each_block(space_, [this](Spin s, Spin u) { block(s, u); });
        TriplesParts<Scalar> r;
        r.correction = total_[0].value;
        r.connected = total_[1].value;
        r.singles = total_[2].value;
        r.fock = total_[3].value;
        return r;
    }

  private:
    using Shapes = typename ContractionBackend<Scalar>::Shapes;
    // A slice (b d|c h) of one hole h, with the hole that it holds.
    struct Slice {
        Array<Scalar> values;
        Index hole = -1;
    };

    Index o(Spin s) const { return space_.spin(s).counts().occupied; }
    Index v(Spin s) const { return space_.spin(s).counts().virtuals; }
    Coefficient<Scalar> occupied(Spin s) const { return {space_.spin(s).occupied.view(), hole}; }
    Coefficient<Scalar> virtuals(Spin s) const {
        return {space_.spin(s).virtuals.view(), particle};
    }

    // One spin stands for both in the closed shell.
    template <typename Action> void each_ovov(Action&& action) const {
        for (const auto& [s, u] : held_pairs) {
            if (!closed_ || s != u) {
                action(s, u);
            }
        }
    }
    template <typename Action> void each_ooov(Action&& action) const {
        for (const Spin s : spins) {
            for (const Spin u : spins) {
                if (!closed_ || (s == Spin::alpha && u == Spin::beta)) {
                    action(s, u);
                }
            }
        }
    }
    Shapes ovov_shape(Spin s, Spin u) const {
        return {{{o(s), hole}, {v(s), particle}, {o(u), hole}, {v(u), particle}}};
    }
    Shapes ooov_shape(Spin s, Spin u) const {
        return {{{o(s), hole}, {o(s), hole}, {o(u), hole}, {v(u), particle}}};
    }
    // One workspace for all transformations.
    Index workspace() const {
        Index size = 0;
        each_ovov([&](Spin s, Spin u) {
            size = std::max(size, backend_.block_workspace(ovov_shape(s, u)));
        });
        each_ooov([&](Spin s, Spin u) {
            size = std::max(size, backend_.block_workspace(ooov_shape(s, u)));
        });
        each_block(space_, [&](Spin s, Spin u) {
            size = std::max({size, backend_.hole_slice_workspace(v(s), v(s), v(s)),
                             backend_.hole_slice_workspace(v(u), v(u), v(s)),
                             backend_.hole_slice_workspace(v(s), v(s), v(u))});
        });
        return size;
    }

    static std::size_t at(Spin s, Spin u) { return 2 * position(s) + position(u); }
    std::array<Index, 4> sizes(const Shapes& k) const {
        return {k[0].columns, k[1].columns, k[2].columns, k[3].columns};
    }
    void blocks() {
        const auto make = [&](std::optional<Array<Scalar>>& to, const Shapes& shape, Spin s, Spin u,
                              const Coefficient<Scalar>& second) {
            const auto n = sizes(shape);
            to.emplace(counter_, product(product(n[0], n[1]), product(n[2], n[3])));
            backend_.block(s, u, occupied(s), second, occupied(u), virtuals(u), to->span(),
                           work_.span());
            finite(std::as_const(*to).span(), "integral block");
        };
        each_ovov(
            [&](Spin s, Spin u) { make(ovov_[at(s, u)], ovov_shape(s, u), s, u, virtuals(s)); });
        each_ooov(
            [&](Spin s, Spin u) { make(ooov_[at(s, u)], ooov_shape(s, u), s, u, occupied(s)); });
    }
    // (ia|jb) and (ki|lc), undressed.
    Four<const Scalar> ovov(Spin s, Spin u) const {
        if (s == Spin::beta && u == Spin::alpha) {
            return ovov(u, s).order(2, 3, 0, 1);
        }
        const auto n = sizes(ovov_shape(s, u));
        return {ovov_[at(s, u)]->data(), n[0], n[1], n[2], n[3]};
    }
    Four<const Scalar> ooov(Spin s, Spin u) const {
        const auto n = sizes(ooov_shape(s, u));
        return {ooov_[at(s, u)]->data(), n[0], n[1], n[2], n[3]};
    }

    // The doubles of one pair as the matrix of its particles, in the stored order.
    View pair(Spin s, Spin u, Index i, Index j) const { return t_.pair(s, u, i, j); }
    // The stored doubles with a running hole l of one spin and a fixed one of the
    // other: a column for each l. Unlike spins, or equal ones with the running first.
    View over_holes(Spin running, Spin fixed, Index hole) const {
        const bool second = running == Spin::beta && fixed == Spin::alpha;
        const auto& d = second ? t_.doubles(fixed, running) : t_.doubles(running, fixed);
        const Index vv = d.dimension(0) * d.dimension(1), first = d.dimension(2);
        const Index step = second ? vv * first : vv, start = second ? vv * hole : vv * first * hole;
        return {d.data() + start, vv, second ? d.dimension(3) : first, std::max(Index{1}, step)};
    }

    void load(Slice& slice, Spin pair, Spin of, Index hole) {
        if (slice.hole == hole) {
            return;
        }
        backend_.hole_slice(pair, of, virtuals(pair), virtuals(pair), virtuals(of), occupied(of),
                            hole, slice.values.span(), work_.span());
        finite(std::as_const(slice.values).span(), "integral slice");
        slice.hole = hole;
    }
    // The elements b, d of a slice for one c.
    static View layer(const Slice& slice, Index rows, Index c) {
        return matrix(slice.values.data() + rows * rows * c, rows, rows);
    }

    // All triples of holes of one block.
    void block(Spin s, Spin u) {
        const bool equal = !closed_ && s == u, mixed = !closed_ && s != u;
        const Index vs = v(s), vu = v(u);
        const Index cube = product(product(vs, vs), vs), one = product(product(vs, vs), vu),
                    two = product(product(vs, vu), vu);
        Slice first{Array<Scalar>(counter_, cube)}, second{Array<Scalar>(counter_, cube)},
            third{Array<Scalar>(counter_, one)};
        // (c d|b i) and (c d|b j).
        Slice cross_first{Array<Scalar>(counter_, mixed ? two : 0)},
            cross_second{Array<Scalar>(counter_, mixed ? two : 0)};
        Array<Scalar> w(counter_, one), x(counter_, one), y(counter_, one);
        Array<Scalar> line(counter_, product(std::max(o(s), o(u)), std::max(vs, vu)));
        const Denominators<Scalar> denominator(space_, s, u);

        each_hole_triple(closed_, equal, o(s), o(u), [&](Index i, Index j, Index k) {
            load(first, s, s, i);
            Slice* middle = &first; // equal holes of the closed shell share a slice
            if (j != i) {
                load(second, s, s, j);
                middle = &second;
            }
            Slice* inner = middle;
            if (!closed_ || k != j) {
                load(third, s, u, k);
                inner = &third;
            }
            if (mixed) {
                load(cross_first, u, s, i);
                load(cross_second, u, s, j);
            }
            std::ranges::fill(w.span(), Scalar(0));
            const std::array<Index, 3> holes{i, j, k};
            if (closed_) {
                closed_connected(holes, {&first, middle, inner}, w, y);
                closed_disconnected(holes, x, y);
            } else if (equal) {
                equal_connected(s, holes, {&first, &second, &third}, w, y, line);
                equal_disconnected(s, holes, x, y);
            } else {
                mixed_connected(s, holes, {&first, &second}, {&cross_first, &cross_second}, third,
                                w, y, line);
                mixed_disconnected(s, holes, x, y);
            }
            finite(std::as_const(w).span(), "triples numerator");
            finite(std::as_const(x).span(), "triples numerator");
            finite(std::as_const(y).span(), "triples numerator");
            if (observer_) {
                observer_({s,
                           u,
                           holes,
                           {vs, vs, vu},
                           std::as_const(w).span(),
                           std::as_const(x).span(),
                           std::as_const(y).span()});
            }
            add_energy(denominator, holes, equal, vs, vu, w, x, y);
        });
    }

    // CC-EQ-033: each of the six orders p, q, r of the pairs of a hole and its
    // particle. In the buffer the particle of q is the first, that of p the second.
    void closed_connected(const std::array<Index, 3>& holes, const std::array<Slice*, 3>& slices,
                          Array<Scalar>& w, Array<Scalar>& buffer) const {
        constexpr std::array<std::array<std::size_t, 3>, 6> orders{
            {{0, 1, 2}, {1, 0, 2}, {0, 2, 1}, {2, 0, 1}, {1, 2, 0}, {2, 1, 0}}};
        const Index n = v(Spin::alpha), occ = o(Spin::alpha), nn = n * n;
        const std::array<Index, 3> stride{1, n, nn};
        const Four<const Scalar> g = ooov(Spin::alpha, Spin::beta);
        for (const auto& [p, q, r] : orders) {
            std::ranges::fill(buffer.span(), Scalar(0));
            const View doubles = pair(Spin::alpha, Spin::beta, holes[p], holes[q]);
            for (Index c = 0; c < n; ++c) {
                add_product<Scalar>(Form::plain, Form::transposed, Scalar(1),
                                    layer(*slices[r], n, c), doubles,
                                    matrix(buffer.data() + nn * c, n, n));
            }
            // t(a, b, i, l) is t(b, a, l, i); (c k|l j) is (l j|k c).
            const View line(&g(0, holes[q], holes[r], 0), occ, n, occ * occ * occ);
            const View running(&t_.doubles(Spin::alpha, Spin::beta)(0, 0, 0, holes[p]), nn, occ,
                               nn);
            add_product<Scalar>(Form::plain, Form::plain, Scalar(-1), running, line,
                                matrix(buffer.data(), nn, n));
            const Scalar* next = buffer.data();
            for (Index c = 0; c < n; ++c) {
                for (Index a = 0; a < n; ++a) {
                    Scalar* const to = w.data() + stride[p] * a + stride[r] * c;
                    for (Index b = 0; b < n; ++b) {
                        to[stride[q] * b] += *next++;
                    }
                }
            }
        }
    }
    void closed_disconnected(const std::array<Index, 3>& h, Array<Scalar>& singles,
                             Array<Scalar>& fock) const {
        const auto [i, j, k] = h;
        const Index n = v(Spin::alpha), occ = o(Spin::alpha);
        const auto& t1 = t_.singles(Spin::alpha);
        const auto& f = space_.spin(Spin::alpha).fock;
        const Four<const Scalar> g = ovov(Spin::alpha, Spin::beta);
        const View ij = pair(Spin::alpha, Spin::beta, i, j),
                   ik = pair(Spin::alpha, Spin::beta, i, k),
                   jk = pair(Spin::alpha, Spin::beta, j, k);
        Index next = 0;
        for (Index c = 0; c < n; ++c) {
            for (Index b = 0; b < n; ++b) {
                for (Index a = 0; a < n; ++a, ++next) {
                    singles.data()[next] = t1(a, i) * g(j, b, k, c) + t1(b, j) * g(i, a, k, c) +
                                           t1(c, k) * g(i, a, j, b);
                    fock.data()[next] = f(occ + a, i) * jk(b, c) + f(occ + b, j) * ik(a, c) +
                                        f(occ + c, k) * ij(a, b);
                }
            }
        }
    }

    // CC-EQ-028 for three equal spins: the term of the hole p, the two others in
    // their order, which has the sign of p.
    static constexpr std::array<std::array<std::size_t, 3>, 3> choices{
        {{0, 1, 2}, {1, 0, 2}, {2, 0, 1}}};
    static Scalar sign(std::size_t p) { return Scalar(p == 1 ? -1 : 1); }

    void equal_connected(Spin s, const std::array<Index, 3>& holes,
                         const std::array<Slice*, 3>& slices, Array<Scalar>& w,
                         Array<Scalar>& buffer, Array<Scalar>& line) const {
        const Index n = v(s), occ = o(s), nn = n * n;
        const Four<const Scalar> g = ooov(s, s);
        const Four<const Scalar> x(buffer.data(), n, n, n, 1);
        // w += the terms of a triple of particles, for all of them.
        const auto add = [&](auto&& term) {
            Scalar* next = w.data();
            for (Index c = 0; c < n; ++c) {
                for (Index b = 0; b < n; ++b) {
                    for (Index a = 0; a < n; ++a) {
                        *next++ += term(a, b, c);
                    }
                }
            }
        };
        for (const auto& [p, q, r] : choices) {
            // x(b, a, c), the sum over d of (b d|c p) t(a, d, q, r).
            std::ranges::fill(buffer.span(), Scalar(0));
            const View doubles = pair(s, s, holes[q], holes[r]);
            for (Index c = 0; c < n; ++c) {
                add_product<Scalar>(Form::plain, Form::transposed, sign(p), layer(*slices[p], n, c),
                                    doubles, matrix(buffer.data() + nn * c, n, n));
            }
            add([&x](Index a, Index b, Index c) -> Scalar {
                return Scalar(x(b, a, c, 0) - x(c, a, b, 0)) -
                       Scalar(x(a, b, c, 0) - x(c, b, a, 0)) -
                       Scalar(x(b, c, a, 0) - x(a, c, b, 0));
            });
            // x(b, c, a), minus the sum over l of t(b, c, p, l) <l a||q r>.
            for (Index a = 0; a < n; ++a) {
                for (Index l = 0; l < occ; ++l) {
                    line.data()[l + occ * a] = conjugate<Scalar>(g(holes[q], l, holes[r], a) -
                                                                 g(holes[r], l, holes[q], a));
                }
            }
            std::ranges::fill(buffer.span(), Scalar(0));
            add_product<Scalar>(Form::plain, Form::plain, sign(p), over_holes(s, s, holes[p]),
                                matrix<const Scalar>(line.data(), occ, n),
                                matrix(buffer.data(), nn, n));
            add([&x](Index a, Index b, Index c) -> Scalar {
                return x(b, c, a, 0) - x(a, c, b, 0) - x(b, a, c, 0);
            });
        }
    }
    void equal_disconnected(Spin s, const std::array<Index, 3>& holes, Array<Scalar>& singles,
                            Array<Scalar>& fock) const {
        const Index n = v(s), occ = o(s);
        const auto& t1 = t_.singles(s);
        const auto& f = space_.spin(s).fock;
        const Four<const Scalar> g = ovov(s, s);
        std::ranges::fill(singles.span(), Scalar(0));
        std::ranges::fill(fock.span(), Scalar(0));
        for (const auto& [p, q, r] : choices) {
            const Index i = holes[p], j = holes[q], k = holes[r];
            const View jk = pair(s, s, j, k);
            for (const auto& [x, y, z] : choices) {
                const Scalar factor = sign(p) * sign(x);
                std::array<Index, 3> e{};
                Index next = 0;
                for (e[2] = 0; e[2] < n; ++e[2]) {
                    for (e[1] = 0; e[1] < n; ++e[1]) {
                        for (e[0] = 0; e[0] < n; ++e[0], ++next) {
                            const Index a = e[x], b = e[y], c = e[z];
                            singles.data()[next] +=
                                factor * t1(a, i) *
                                conjugate<Scalar>(g(j, b, k, c) - g(k, b, j, c));
                            fock.data()[next] += factor * f(occ + a, i) * jk(b, c);
                        }
                    }
                }
            }
        }
    }

    // CC-EQ-031. The buffer holds first the sums with an alpha-beta amplitude, as
    // x(particle of alpha, particle of beta, b), where one of the two particles is a.
    void mixed_connected(Spin s, const std::array<Index, 3>& holes,
                         const std::array<Slice*, 2>& same, const std::array<Slice*, 2>& cross,
                         const Slice& third, Array<Scalar>& w, Array<Scalar>& buffer,
                         Array<Scalar>& line) const {
        const Spin u = other(s);
        const bool first = s == Spin::alpha;
        const Index n = v(s), m = v(u), occ = o(s), last = o(u), k = holes[2];
        const Index va = v(Spin::alpha), vb = v(Spin::beta);
        const MatrixView<Scalar> sums = matrix(buffer.data(), va * vb, n);
        std::ranges::fill(buffer.span(), Scalar(0));
        for (std::size_t p = 0; p < 2; ++p) {
            const Index i = holes[p], j = holes[1 - p];
            const Scalar plus(p == 0 ? 1 : -1), minus(p == 0 ? -1 : 1);
            const View doubles = first ? pair(s, u, i, k) : pair(u, s, k, i);
            // (a d|b j) of equal and (c d|b j) of unlike spins.
            const Slice &from_same = *same[1 - p], &from_cross = *cross[1 - p];
            for (Index b = 0; b < n; ++b) {
                const MatrixView<Scalar> to = matrix(buffer.data() + va * vb * b, va, vb);
                const View a_d = layer(from_same, n, b), c_d = layer(from_cross, m, b);
                add_product<Scalar>(Form::plain, Form::plain, plus, first ? a_d : c_d, doubles, to);
                add_product<Scalar>(Form::plain, Form::transposed, plus, doubles, first ? c_d : a_d,
                                    to);
            }
            // (b j|l k) with l of the other spin.
            const Four<const Scalar> g = ooov(u, s);
            for (Index b = 0; b < n; ++b) {
                for (Index l = 0; l < last; ++l) {
                    line.data()[l + last * b] = conjugate<Scalar>(g(k, l, j, b));
                }
            }
            add_product<Scalar>(Form::plain, Form::plain, minus, over_holes(u, s, i),
                                matrix<const Scalar>(line.data(), last, n), sums);
            // (l j|c k), into w itself: minus t(a, b, i, l) is t(a, b, l, i).
            const Four<const Scalar> q = ooov(s, u);
            for (Index c = 0; c < m; ++c) {
                for (Index l = 0; l < occ; ++l) {
                    line.data()[l + occ * c] = conjugate<Scalar>(q(j, l, k, c));
                }
            }
            add_product<Scalar>(Form::plain, Form::plain, plus, over_holes(s, s, i),
                                matrix<const Scalar>(line.data(), occ, m),
                                matrix(w.data(), n * n, m));
        }
        // (l i|b j) - (l j|b i).
        const Four<const Scalar> g = ooov(s, s);
        for (Index b = 0; b < n; ++b) {
            for (Index l = 0; l < occ; ++l) {
                line.data()[l + occ * b] =
                    conjugate<Scalar>(g(holes[0], l, holes[1], b) - g(holes[1], l, holes[0], b));
            }
        }
        add_product<Scalar>(Form::plain, Form::plain, Scalar(-1), over_holes(s, u, k),
                            matrix<const Scalar>(line.data(), occ, n), sums);
        const Four<const Scalar> stored(buffer.data(), va, vb, n, 1);
        const Four<const Scalar> x = first ? stored : stored.order(1, 0, 2, 3); // x(a, c, b)
        add_antisymmetric(w, n, m, [&x](Index a, Index b, Index c) { return x(a, c, b, 0); });

        // y(b, a, c), the sum over d of (b d|c k) t(a, d, i, j).
        std::ranges::fill(buffer.span(), Scalar(0));
        const View doubles = pair(s, s, holes[0], holes[1]);
        for (Index c = 0; c < m; ++c) {
            add_product<Scalar>(Form::plain, Form::transposed, Scalar(1), layer(third, n, c),
                                doubles, matrix(buffer.data() + n * n * c, n, n));
        }
        const Four<const Scalar> y(buffer.data(), n, n, m, 1);
        add_antisymmetric(w, n, m, [&y](Index a, Index b, Index c) { return y(b, a, c, 0); });
    }
    // w(a, b, c) += term(a, b, c) - term(b, a, c).
    template <typename Term>
    static void add_antisymmetric(Array<Scalar>& w, Index n, Index m, Term&& term) {
        Scalar* next = w.data();
        for (Index c = 0; c < m; ++c) {
            for (Index b = 0; b < n; ++b) {
                for (Index a = 0; a < n; ++a) {
                    *next++ += term(a, b, c) - term(b, a, c);
                }
            }
        }
    }
    void mixed_disconnected(Spin s, const std::array<Index, 3>& holes, Array<Scalar>& singles,
                            Array<Scalar>& fock) const {
        const Spin u = other(s);
        const auto [i, j, k] = holes;
        const Index n = v(s), m = v(u), occ = o(s), last = o(u);
        const auto &t1 = t_.singles(s), &t1_other = t_.singles(u);
        const auto &f = space_.spin(s).fock, &f_other = space_.spin(u).fock;
        const Four<const Scalar> g = ovov(s, u), gs = ovov(s, s);
        const View ij = pair(s, s, i, j);
        // t(a, c, h, k) with a of spin s.
        const bool first = s == Spin::alpha;
        const View ik = first ? pair(s, u, i, k) : pair(u, s, k, i),
                   jk = first ? pair(s, u, j, k) : pair(u, s, k, j);
        const auto mixed = [first](const View& x, Index a, Index c) -> const Scalar& {
            return first ? x(a, c) : x(c, a);
        };
        const auto h = [&g, third = holes[2]](Index hole, Index b, Index c) {
            return conjugate<Scalar>(g(hole, b, third, c));
        };
        Index next = 0;
        for (Index c = 0; c < m; ++c) {
            for (Index b = 0; b < n; ++b) {
                for (Index a = 0; a < n; ++a, ++next) {
                    singles.data()[next] =
                        t1(a, i) * h(j, b, c) - t1(b, i) * h(j, a, c) - t1(a, j) * h(i, b, c) +
                        t1(b, j) * h(i, a, c) +
                        t1_other(c, k) * conjugate<Scalar>(gs(i, a, j, b) - gs(j, a, i, b));
                    fock.data()[next] =
                        f(occ + a, i) * mixed(jk, b, c) - f(occ + b, i) * mixed(jk, a, c) -
                        f(occ + a, j) * mixed(ik, b, c) + f(occ + b, j) * mixed(ik, a, c) +
                        f_other(last + c, k) * ij(a, b);
                }
            }
        }
    }

    // CC-EQ-032 and CC-EQ-034.
    void add_energy(const Denominators<Scalar>& denominator, const std::array<Index, 3>& holes,
                    bool equal, Index n, Index m, const Array<Scalar>& w, const Array<Scalar>& x,
                    const Array<Scalar>& y) {
        std::array<RangeSum<Real>, 4> sums{RangeSum<Real>(ranges_), RangeSum<Real>(ranges_),
                                           RangeSum<Real>(ranges_), RangeSum<Real>(ranges_)};
        each_particle_triple(closed_, equal, n, m, [&](Index a, Index b, Index c) -> void {
            const Index e = a + n * (b + n * c);
            const Real d = denominator(holes, a, b, c);
            const Scalar& own = w.data()[e];
            const Scalar left = closed_ ? combined(w, n, a, b, c) : own;
            const Scalar& t1 = x.data()[e];
            const Scalar& f = y.data()[e];
            const Scalar all = own + t1 + f;
            finite(left, "triples numerator");
            finite(all, "triples numerator");
            add(sums[0], left, all, d);
            add(sums[1], left, own, d);
            add(sums[2], left, t1, d);
            add(sums[3], left, f, d);
        });
        const bool twice = closed_ && holes[0] != holes[1] && holes[1] != holes[2];
        for (std::size_t part = 0; part < sums.size(); ++part) {
            const Real one = sums[part].value();
            const Real weighted = twice ? Real(Real(2) * one) : one; // g / 3 of CC-EQ-034
            finite(weighted, "triples energy");
            total_[part].add(weighted);
            finite(total_[part].value, "triples energy");
        }
    }
    // r of CC-EQ-034.
    static Scalar combined(const Array<Scalar>& all, Index n, Index a, Index b, Index c) {
        const Scalar* const w = all.data();
        const auto at = [n](Index p, Index q, Index r) -> Index { return p + n * (q + n * r); };
        const Scalar cyclic = w[at(b, c, a)] + w[at(c, a, b)];
        const Scalar odd = Scalar(w[at(c, b, a)] + w[at(a, c, b)]) + w[at(b, a, c)];
        return Scalar(Scalar(4) * w[at(a, b, c)] + cyclic) - Scalar(2) * odd;
    }
    // The real part of x* y / d.
    static void add(RangeSum<Real>& sum, const Scalar& x, const Scalar& y, const Real& d) {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            sum.add(x.real(), y.real(), d);
            sum.add(x.imag(), y.imag(), d);
        } else {
            sum.add(x, y, d);
        }
    }

    const ReferenceSpace<Scalar>& space_;
    const ContractionBackend<Scalar>& backend_;
    const Amplitudes<Scalar>& t_;
    const TriplesObserver<Scalar>& observer_;
    Counter& counter_;
    bool closed_;
    Array<Scalar> work_;
    std::array<std::optional<Array<Scalar>>, 4> ovov_, ooov_;
    Ranges<Real> ranges_;
    std::array<CompensatedReal<Real>, 4> total_; // of all, W, t1 V and f T2
};

} // namespace

template <typename Scalar> Index triples_plan(const ReferenceSpace<Scalar>& space, Index n) {
    const OrbitalCounts alpha = space.spin(Spin::alpha).counts(),
                        beta = space.spin(Spin::beta).counts();
    const Index elements = space.closed_shell ? plan_triples_closed_shell(n, alpha)
                                              : plan_triples_spin_blocks(n, alpha, beta);
    return product(elements, element_bytes<Scalar>());
}

template <typename Scalar>
TriplesParts<Scalar> evaluate_triples(const ReferenceSpace<Scalar>& space,
                                      const ContractionBackend<Scalar>& backend,
                                      const Amplitudes<Scalar>& t, Index memory_limit,
                                      const TriplesObserver<Scalar>& observer) {
    const Index n = backend.basis_size();
    check_space(space, n);
    check_amplitudes(space, t);
    check_triples_denominators(space);
    const Index plan = triples_plan(space, n);
    Counter counter(plan, memory_limit);
    finite(t, "amplitude");
    if (plan == 0) {
        return {};
    }
    const Counter::Charge reference(counter, held_bytes(space)), held(counter, held_bytes(t));
    TriplesParts<Scalar> r = Triples<Scalar>(space, backend, t, observer, counter).run();
    r.peak_bytes = counter.peak();
    return r;
}

namespace {

template <RealScalar Real> bool has_excitation(const ReferenceSpace<Real>& space) {
    return std::ranges::any_of(spins, [&](Spin s) {
        const auto [o, v] = space.spin(s).counts();
        return o > 0 && v > 0;
    });
}

template <RealScalar Real>
MemoryNeed check_run(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                     const SolverOptions<Real>& options) {
    const Index n = backend.basis_size();
    if (space.closed_shell) {
        check_denominators(ClosedShell<Real>(space), space.gap_limit);
    } else {
        check_denominators(SpinBlocks<Real>(space), space.gap_limit);
    }
    check_triples_denominators(space);
    finite(space.reference_energy, "reference energy");
    MemoryNeed need{0, triples_plan(space, n)};
    if (has_excitation(space)) {
        const OrbitalCounts alpha = space.spin(Spin::alpha).counts(),
                            beta = space.spin(Spin::beta).counts();
        need.ccsd_bytes = (space.closed_shell ? plan_closed_shell(n, alpha, options.diis_size)
                                              : plan_spin_blocks(n, alpha, beta, options.diis_size))
                              .bytes(element_bytes<Real>());
    }
    if (std::max(need.ccsd_bytes, need.triples_bytes) > options.memory_limit) {
        throw Error(ErrorKind::invalid_input,
                    "CCSD needs " + std::to_string(need.ccsd_bytes) + " bytes, the triples need " +
                        std::to_string(need.triples_bytes) + " and the limit is " +
                        std::to_string(options.memory_limit),
                    "cc.memory_mib");
    }
    return need;
}

} // namespace

template <RealScalar Real>
MemoryNeed check_triples(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                         const SolverOptions<Real>& options) {
    check_options(options);
    check_space(space, backend.basis_size());
    return check_run(space, backend, options);
}

template <RealScalar Real>
TriplesCorrection<Real>
triples(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
        const Solution<Real>& solution, const SolverOptions<Real>& options) {
    check_options(options);
    check_space(space, backend.basis_size());
    check_amplitudes(space, solution.amplitudes);
    // What identifies the solution comes before its quality.
    const auto& rows = solution.history;
    const bool excitation = has_excitation(space);
    require(rows.empty() || excitation, "cc triples: iterations without an excitation");
    require(rows.empty() || solution.energy.total() == rows.back().correlation_energy,
            "cc triples: the energy is not that of the last evaluation");
    require(solution.total_energy == Real(space.reference_energy + solution.energy.total()),
            "cc triples: the solution belongs to another reference");
    // A solution made by other means has no rows, and is not known to converge.
    if (excitation &&
        (rows.empty() || !rows.back().energy_change || !(rows.back().residual < options.residual) ||
         !(math::abs(*rows.back().energy_change) < options.energy_change))) {
        std::string last;
        if (!rows.empty()) {
            const auto& change = rows.back().energy_change;
            last = ": " +
                   (change ? "energy change " + shown(*change) + " hartree, " : std::string()) +
                   "residual " + shown(rows.back().residual) + " hartree";
        }
        throw Error(ErrorKind::not_converged,
                    "CCSD(T) needs converged CCSD amplitudes; those given do not meet the "
                    "thresholds" +
                        last);
    }
    const MemoryNeed need = check_run(space, backend, options);
    const auto parts =
        evaluate_triples<Real>(space, backend, solution.amplitudes, options.memory_limit, {});
    const Real total = solution.total_energy + parts.correction;
    finite(total, "total energy");
    return {parts.correction,   parts.connected, parts.singles, parts.fock, total,
            need.triples_bytes, parts.peak_bytes};
}

} // namespace detail

template <RealScalar Real>
CorrectedSolution<Real>
solve_with_triples(const ScfReference<Real>& reference, const WorkingGroup<Real>& group,
                   const ContractionBackend<Real>& backend, const SolverOptions<Real>& options) {
    const MemoryNeed need = detail::check_triples(reference.space, backend, options);
    Solution<Real> ccsd = solve(reference.space, backend, options);
    auto forbidden = check_forbidden(ccsd.amplitudes, reference, group);
    TriplesCorrection<Real> correction = detail::triples(reference.space, backend, ccsd, options);
    return {std::move(ccsd), std::move(forbidden), std::move(correction), need};
}

#define MAHOQC_CC_TRIPLES_OF(Scalar)                                                               \
    template detail::TriplesParts<Scalar> detail::evaluate_triples(                                \
        const ReferenceSpace<Scalar>&, const ContractionBackend<Scalar>&,                          \
        const Amplitudes<Scalar>&, Index, const TriplesObserver<Scalar>&);                         \
    template Index detail::triples_plan(const ReferenceSpace<Scalar>&, Index);
#define MAHOQC_CC_TRIPLES(Real)                                                                    \
    MAHOQC_CC_TRIPLES_OF(Real)                                                                     \
    template MemoryNeed detail::check_triples(                                                     \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const SolverOptions<Real>&); \
    template TriplesCorrection<Real> detail::triples(                                              \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const Solution<Real>&,       \
        const SolverOptions<Real>&);                                                               \
    template CorrectedSolution<Real> solve_with_triples(                                           \
        const ScfReference<Real>&, const WorkingGroup<Real>&, const ContractionBackend<Real>&,     \
        const SolverOptions<Real>&);

MAHOQC_CC_TRIPLES(std::type_identity_t<Binary32>)
MAHOQC_CC_TRIPLES(std::type_identity_t<Binary64>)
MAHOQC_CC_TRIPLES_OF(std::type_identity_t<ComplexBinary32>)
MAHOQC_CC_TRIPLES_OF(std::type_identity_t<ComplexBinary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_TRIPLES(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_TRIPLES(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
