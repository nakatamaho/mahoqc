// The AO backend against the direct sums of dense_backend.hpp, the rules of the
// interface, and the amplitudes (docs/design/cc.md, "Contraction interface",
// "AO backend"). All data are small integers, so every comparison is exact.
#include "model.hpp"

#include "mahoqc/cc/ao_backend.hpp"
#include "mahoqc/scf/scf.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <type_traits>
#include <utility>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using linalg::Matrix;

constexpr std::array<std::array<Spin, 2>, 4> spin_orders{
    {{alpha, alpha}, {alpha, beta}, {beta, alpha}, {beta, beta}}};
std::size_t at(Spin spin) { return spin == alpha ? 0 : 1; }

template <RealScalar R> struct System {
    Model<R> model;
    AoBackend<R> ao;
    DenseBackend<R> dense;
    std::array<Orbitals<R>, 2> orbitals;

    System(Index n, OrbitalCounts a, OrbitalCounts b)
        : model(n, 11), ao(model.h.view(), model.eri()), dense(model.h.view(), model.w),
          orbitals{Orbitals<R>(n, a, 12), Orbitals<R>(n, b, 13)} {}
    System(const System&) = delete;
};

template <RealScalar R> std::vector<Matrix<R>> amplitudes(Index pairs, Index c, Index d) {
    Integers<R> draw(14);
    std::vector<Matrix<R>> t;
    for (Index i = 0; i < pairs; ++i) {
        t.push_back(draw.matrix(c, d, 2));
    }
    return t;
}

// The tensor has the symmetry of the contract and no other.
template <RealScalar R> void symmetry() {
    const Model<R> m(4, 11);
    bool other = false;
    for (Index a = 0; a < 4; ++a) {
        for (Index b = 0; b < 4; ++b) {
            for (Index c = 0; c < 4; ++c) {
                for (Index d = 0; d < 4; ++d) {
                    const R& x = m.w(a, b, c, d);
                    check(x == m.w(b, a, c, d) && x == m.w(c, d, a, b), "model: symmetry");
                    other = other || x != m.w(a, c, b, d);
                }
            }
        }
    }
    check(other, "model: accidental symmetry");
}

template <RealScalar R> void fock(const System<R>& s) {
    const auto& [a, b] = s.orbitals;
    const Matrix<R> da = a.density(), db = b.density();
    const auto f = fock_of<R>(s.ao, da, db), g = fock_of<R>(s.dense, da, db);
    check(equal<R>(f[0].view(), g[0].view()) && equal<R>(f[1].view(), g[1].view()),
          "fock: direct sums, nonsymmetric densities");

    // h as a part of a larger matrix, whose other elements must not be read.
    const Index n = s.model.n;
    Matrix<R> larger(n + 3, n + 1);
    for (Index j = 0; j < larger.columns(); ++j) {
        for (Index i = 0; i < larger.rows(); ++i) {
            const bool inside = i >= 2 && i < n + 2 && j < n;
            larger(i, j) = inside ? s.model.h(i - 2, j) : R(1000);
        }
    }
    const linalg::ConstMatrixView<R> part = std::as_const(larger).view().block(2, 0, n, n);
    check(part.leading_dimension() > n, "fock: h with a gap between its columns");
    const auto padded = fock_of<R>(AoBackend<R>(part, s.model.eri()), da, db);
    check(equal<R>(padded[0].view(), f[0].view()) && equal<R>(padded[1].view(), f[1].view()),
          "fock: h with a gap between its columns");

    // For symmetric densities it is the Fock matrix of the SCF.
    const Matrix<R> sa = a.hermitian_density(), sb = b.hermitian_density();
    const Matrix<R> zero(n, n);
    const scf::ScfProblem<R> problem{
        zero.view(), s.model.h.view(), zero.view(), s.model.eri(), {n, n, n, n}, 0, 0, R(0)};
    const auto expected = scf::spin_fock<R>(problem, scf::Method::uhf, sa.view(), sb.view(), false);
    const auto symmetric = fock_of<R>(s.ao, sa, sb);
    check(equal<R>(symmetric[0].view(), expected.alpha.view()) &&
              equal<R>(symmetric[1].view(), expected.beta.view()),
          "fock: symmetric densities against spin_fock");
}

// Every pattern of tags: hole columns from the occupied, particle columns from
// the virtual orbitals, dressed and not.
template <RealScalar R> void blocks(const System<R>& s) {
    for (const auto& [sigma, tau] : spin_orders) {
        for (unsigned pattern = 0; pattern < 16; ++pattern) {
            for (const bool dressed : {false, true}) {
                const auto pick = [&](std::size_t slot) -> Coefficient<R> {
                    const Orbitals<R>& c = s.orbitals[at(slot < 2 ? sigma : tau)];
                    const bool creation = slot % 2 == 0;
                    if ((pattern >> slot & 1U) != 0) {
                        return tagged(dressed && creation ? c.x_virtual : c.virtuals, particle);
                    }
                    return tagged(dressed && !creation ? c.y_occupied : c.occupied, hole);
                };
                const std::array<Coefficient<R>, 4> k{pick(0), pick(1), pick(2), pick(3)};
                const auto particles = std::popcount(pattern);
                if (particles > 2) {
                    refuses([&] { block_of<R>(s.ao, sigma, tau, k); }, "more than two particle");
                } else {
                    check(block_of<R>(s.ao, sigma, tau, k) == block_of<R>(s.dense, sigma, tau, k),
                          "block: direct sums");
                }
            }
        }
    }
}

template <RealScalar R> void ladder(const System<R>& s, std::initializer_list<Index> pairs) {
    for (const auto& [sigma, tau] : spin_orders) {
        const Orbitals<R>&first = s.orbitals[at(sigma)], &second = s.orbitals[at(tau)];
        for (const Index count : pairs) {
            const auto t =
                amplitudes<R>(count, first.virtuals.columns(), second.virtuals.columns());
            const auto request = ladder_request<R>(sigma, tau, first, second, t);
            const auto q = ladder_of<R>(s.ao, request), expected = ladder_of<R>(s.dense, request);
            for (std::size_t i = 0; i < q.size(); ++i) {
                check(equal<R>(q[i], expected[i]), "pair_ladder: direct sums, all projections");
            }
        }
    }
}

template <RealScalar R> void slices(const System<R>& s) {
    for (const auto& [sigma, tau] : spin_orders) {
        const Orbitals<R>&first = s.orbitals[at(sigma)], &second = s.orbitals[at(tau)];
        for (Index k = 0; k < second.occupied.columns(); ++k) {
            // Undressed with one object for B and D, then X, C, X and Y.
            check(slice_of<R>(s.ao, sigma, tau, first.virtuals, first.virtuals, second.virtuals,
                              second.occupied,
                              k) == slice_of<R>(s.dense, sigma, tau, first.virtuals, first.virtuals,
                                                second.virtuals, second.occupied, k),
                  "hole_slice: direct sums");
            check(slice_of<R>(s.ao, sigma, tau, first.x_virtual, first.virtuals, second.x_virtual,
                              second.y_occupied, k) ==
                      slice_of<R>(s.dense, sigma, tau, first.x_virtual, first.virtuals,
                                  second.x_virtual, second.y_occupied, k),
                  "hole_slice: direct sums, dressed");
        }
    }
}

// Pairs that are not sent (docs/design/cc.md, "Triangular pairs").
template <RealScalar R> void triangular(const System<R>& s) {
    const Orbitals<R>& c = s.orbitals[0];
    const Index o = c.occupied.columns(), v = c.virtuals.columns();
    check(o >= 2 && v >= 2, "triangular: size of the system");
    Integers<R> draw(15);

    // Closed shell, i >= j sent.
    Amplitudes<R> closed(OrbitalCounts{o, v});
    // Equal spins, i < j sent.
    Amplitudes<R> spins({o, v}, {0, 0});
    for (Index i = 0; i < o; ++i) {
        for (Index j = 0; j <= i; ++j) {
            for (Index a = 0; a < v; ++a) {
                for (Index b = 0; b < v; ++b) {
                    if (i > j || a >= b) {
                        const R x = draw(2);
                        closed.pair(alpha, beta, i, j)(a, b) = x;
                        closed.pair(alpha, beta, j, i)(b, a) = x;
                    }
                }
            }
        }
    }
    for (Index i = 0; i < o; ++i) {
        for (Index j = 0; j < o; ++j) {
            for (Index a = 0; a < v; ++a) {
                for (Index b = 0; b < v; ++b) {
                    spins.pair(alpha, alpha, i, j)(a, b) =
                        closed.pair(alpha, beta, i, j)(a, b) - closed.pair(alpha, beta, i, j)(b, a);
                }
            }
        }
    }
    const auto run = [&](const auto& backend, const Amplitudes<R>& t, Spin tau, auto&& sent) {
        std::vector<std::array<Index, 2>> pairs;
        for (Index i = 0; i < o; ++i) {
            for (Index j = 0; j < o; ++j) {
                if (sent(i, j)) {
                    pairs.push_back({i, j});
                }
            }
        }
        auto request = ladder_request<R>(alpha, tau, c, c, {});
        request.pairs = std::ssize(pairs);
        request.amplitudes = [&t, &pairs, tau](Index p) {
            const auto [i, j] = pairs[static_cast<std::size_t>(p)];
            return t.pair(alpha, tau, i, j);
        };
        return std::pair{pairs, ladder_of<R>(backend, request)};
    };
    const auto every = [](Index, Index) { return true; };
    const auto all_closed = run(s.dense, closed, beta, every).second;
    const auto all_spins = run(s.dense, spins, alpha, every).second;
    const auto transposed = [](const Matrix<R>& m, const R& sign, const Matrix<R>& expected) {
        check(m.rows() == expected.columns() && m.columns() == expected.rows(),
              "transposed: shape");
        for (Index i = 0; i < m.rows(); ++i) {
            for (Index j = 0; j < m.columns(); ++j) {
                if (!(sign * m(i, j) == expected(j, i))) {
                    return false;
                }
            }
        }
        return true;
    };
    const auto index = [o](Index i, Index j) -> std::size_t {
        return static_cast<std::size_t>(i * o + j);
    };

    // CC-EQ-123: the singles from both mixed projections of the sent pairs.
    Matrix<R> singles(v, o);
    const auto lower = run(s.ao, closed, beta, [](Index i, Index j) { return i >= j; });
    for (std::size_t p = 0; p < lower.first.size(); ++p) {
        const auto [i, j] = lower.first[p];
        const auto& [ab, ak, kb, kl] = lower.second[p];
        check(equal<R>(lower.second[p], all_closed[index(i, j)]), "triangular: sent pair");
        const auto& image = all_closed[index(j, i)];
        check(transposed(ab, R(1), image[0]) && transposed(ak, R(1), image[2]) &&
                  transposed(kb, R(1), image[1]) && transposed(kl, R(1), image[3]),
              "triangular: closed shell, exchanged pair");
        for (Index a = 0; a < v; ++a) {
            singles(a, i) += R(2) * ak(a, j) - kb(j, a);
            if (i != j) {
                singles(a, j) += R(2) * kb(i, a) - ak(a, i);
            }
        }
    }
    // The same from slices: (a c|d k) with u = 2 t(cd) - t(dc).
    Matrix<R> direct(v, o);
    for (Index k = 0; k < o; ++k) {
        const auto slice =
            slice_of<R>(s.ao, alpha, beta, c.x_virtual, c.virtuals, c.virtuals, c.occupied, k);
        for (Index i = 0; i < o; ++i) {
            const auto t = closed.pair(alpha, beta, i, k);
            for (Index a = 0; a < v; ++a) {
                for (Index e = 0; e < v; ++e) {
                    for (Index d = 0; d < v; ++d) {
                        direct(a, i) += slice[static_cast<std::size_t>(a + v * (e + v * d))] *
                                        (R(2) * t(e, d) - t(d, e));
                    }
                }
            }
        }
    }
    check(equal<R>(singles.view(), direct.view()), "triangular: singles of the closed shell");

    const auto upper = run(s.ao, spins, alpha, [](Index i, Index j) { return i < j; });
    for (std::size_t p = 0; p < upper.first.size(); ++p) {
        const auto [i, j] = upper.first[p];
        const auto& q = upper.second[p];
        const auto& image = all_spins[index(j, i)];
        check(equal<R>(q, all_spins[index(i, j)]), "triangular: sent pair of equal spins");
        check(transposed(q[0], R(1), image[0]) && transposed(q[1], R(1), image[2]) &&
                  transposed(q[2], R(1), image[1]) && transposed(q[3], R(1), image[3]),
              "triangular: equal spins, exchanged pair");
        check(transposed(q[0], R(-1), q[0]) && transposed(q[3], R(-1), q[3]) &&
                  transposed(q[1], R(-1), q[2]),
              "triangular: antisymmetry of equal spins");
    }
}

template <typename Scalar> void refusals(const ContractionBackend<Scalar>& backend) {
    constexpr Index largest = std::numeric_limits<Index>::max(), huge = Index{1} << 32;
    const Index n = backend.basis_size();
    const Matrix<Scalar> c(n, 2), other(n + 1, 2), square(n, n);
    const auto h = tagged(c, hole), p = tagged(c, particle);
    const auto bad_h = tagged(other, hole), bad_p = tagged(other, particle);
    std::vector<Scalar> result(16), longer(17), work(4096);
    const std::span<Scalar> r(result), w(work);

    Matrix<Scalar> fa(n, n), fb(n, n), wide(n, n + 1);
    refuses([&] { backend.fock(c.view(), square.view(), fa.view(), fb.view(), w); },
            "fock: matrix");
    refuses([&] { backend.fock(square.view(), other.view(), fa.view(), fb.view(), w); },
            "fock: matrix");
    refuses([&] { backend.fock(square.view(), square.view(), wide.view(), fb.view(), w); },
            "fock: matrix");
    refuses([&] { backend.fock(square.view(), square.view(), fa.view(), wide.view(), w); },
            "fock: matrix");

    const auto block = [&](const auto& k1, const auto& k2, const auto& k3, const auto& k4,
                           std::span<Scalar> out) {
        return [&backend, &k1, &k2, &k3, &k4, out, w] {
            backend.block(alpha, beta, k1, k2, k3, k4, out, w);
        };
    };
    refuses(block(bad_h, h, h, h, r), "another AO basis");
    refuses(block(h, bad_h, h, h, r), "another AO basis");
    refuses(block(h, h, bad_h, h, r), "another AO basis");
    refuses(block(h, h, h, bad_h, r), "another AO basis");
    refuses(block(h, h, h, h, r.first(15)), "size of the result");
    refuses(block(h, h, h, h, longer), "size of the result");
    refuses(
        [&] {
            backend.block_workspace({{{1, particle}, {1, particle}, {1, particle}, {1, hole}}});
        },
        "more than two particle");
    refuses([&] { backend.block_workspace({{{huge, hole}, {huge, hole}, {1, hole}, {1, hole}}}); },
            "exceeds Index");
    refuses([&] { backend.block_workspace({{{-1, hole}, {1, hole}, {1, hole}, {1, hole}}}); },
            "negative");

    const auto slice = [&](const auto& b, const auto& d, const auto& e, const auto& k, Index column,
                           std::span<Scalar> out) {
        return [&backend, &b, &d, &e, &k, column, out, w] {
            backend.hole_slice(alpha, beta, b, d, e, k, column, out, w);
        };
    };
    const auto eight = r.first(8);
    refuses(slice(h, p, p, h, 0, eight), "three particle tags");
    refuses(slice(p, h, p, h, 0, eight), "three particle tags");
    refuses(slice(p, p, h, h, 0, eight), "three particle tags");
    refuses(slice(p, p, p, p, 0, eight), "a hole tag");
    refuses(slice(p, p, p, h, -1, eight), "out of range");
    refuses(slice(p, p, p, h, 2, eight), "out of range");
    refuses(slice(bad_p, p, p, h, 0, eight), "another AO basis");
    refuses(slice(p, p, p, bad_h, 0, eight), "another AO basis");
    refuses(slice(p, p, p, h, 0, r), "size of the result");
    refuses([&] { backend.hole_slice_workspace(huge, huge, 1); }, "exceeds Index");

    const Matrix<Scalar> t(2, 2), wrong(2, 1);
    const LadderRequest<Scalar> good{alpha, beta, 1,      [&t](Index) { return t.view(); },
                                     p,     p,    {h, p}, {h, p}};
    const auto ladder = [&](auto&& change) {
        return [&backend, &good, w, change] {
            LadderRequest<Scalar> request = good;
            change(request);
            backend.pair_ladder(request, [](const PairProjection<Scalar>&) {}, w);
        };
    };
    ladder([](auto&) {})();
    refuses(ladder([&](auto& q) { q.right_1 = h; }), "a particle tag");
    refuses(ladder([&](auto& q) { q.right_2 = h; }), "a particle tag");
    refuses(ladder([&](auto& q) { q.left_1.particles = h; }), "a particle tag");
    refuses(ladder([&](auto& q) { q.left_2.particles = h; }), "a particle tag");
    refuses(ladder([&](auto& q) { q.left_1.holes = p; }), "a hole tag");
    refuses(ladder([&](auto& q) { q.left_2.holes = p; }), "a hole tag");
    refuses(ladder([&](auto& q) { q.right_2 = bad_p; }), "another AO basis");
    refuses(ladder([&](auto& q) { q.left_1.holes = bad_h; }), "another AO basis");
    refuses(ladder([&](auto& q) { q.pairs = -1; }), "negative");
    refuses(ladder([&](auto& q) { q.amplitudes = nullptr; }), "function is missing");
    refuses(ladder([&](auto& q) { q.amplitudes = [&wrong](Index) { return wrong.view(); }; }),
            "shape of the amplitudes");
    refuses([&] { backend.pair_ladder_workspace({1, 1, 1, largest, 1, 1, 1}); }, "exceeds Index");
    refuses([&] { backend.pair_ladder_workspace({1, 1, 1, huge, 0, huge, 0}); }, "exceeds Index");
}

// One element less than stated.
template <RealScalar R> void short_workspace(const System<R>& s) {
    const Orbitals<R>& c = s.orbitals[0];
    const Index o = c.occupied.columns(), v = c.virtuals.columns(), n = s.model.n;
    const auto less = [](Index elements) -> std::vector<R> {
        return std::vector<R>(static_cast<std::size_t>(elements - 1));
    };
    const auto h = tagged(c.occupied, hole), p = tagged(c.virtuals, particle);
    Matrix<R> fa(n, n), fb(n, n);
    const Matrix<R> d(n, n);
    auto w = less(s.ao.fock_workspace());
    refuses([&] { s.ao.fock(d.view(), d.view(), fa.view(), fb.view(), w); }, "workspace");
    std::vector<R> block(static_cast<std::size_t>(o * o * o * o));
    w = less(s.ao.block_workspace({{{o, hole}, {o, hole}, {o, hole}, {o, hole}}}));
    refuses([&] { s.ao.block(alpha, alpha, h, h, h, h, block, w); }, "workspace");
    std::vector<R> slice(static_cast<std::size_t>(v * v * v));
    w = less(s.ao.hole_slice_workspace(v, v, v));
    refuses([&] { s.ao.hole_slice(alpha, alpha, p, p, p, h, 0, slice, w); }, "workspace");
    const auto t = amplitudes<R>(1, v, v);
    const auto request = ladder_request<R>(alpha, alpha, c, c, t);
    w = less(s.ao.pair_ladder_workspace(request.shape()));
    refuses([&] { s.ao.pair_ladder(request, [](const PairProjection<R>&) {}, w); }, "workspace");
}

template <RealScalar R> void constructor() {
    const Matrix<R> h(2, 2), wide(2, 3), none(0, 0);
    const std::vector<R> eri(16);
    const std::span<const R> all(eri);
    refuses([&] { AoBackend<R>(h.view(), all.first(15)); }, "do not match");
    refuses([&] { AoBackend<R>(wide.view(), all); }, "not square");
    refuses([&] { AoBackend<R>(none.view(), all.first(0)); }, "needs an AO basis");
}

template <typename Scalar> void amplitude_blocks() {
    static_assert(!std::is_copy_constructible_v<Amplitudes<Scalar>>);
    Amplitudes<Scalar> t({2, 3}, {1, 4});
    check(!t.closed_shell() && t.counts(alpha).occupied == 2 && t.counts(beta).virtuals == 4,
          "amplitudes: counts");
    check(t.singles(alpha).rows() == 3 && t.singles(alpha).columns() == 2 &&
              t.singles(beta).rows() == 4 && t.singles(beta).columns() == 1,
          "amplitudes: singles (a, i)");
    const auto& ab = t.doubles(alpha, beta);
    check(ab.dimension(0) == 3 && ab.dimension(1) == 4 && ab.dimension(2) == 2 &&
              ab.dimension(3) == 1 && t.doubles(alpha, alpha).size() == 36 &&
              t.doubles(beta, beta).size() == 16,
          "amplitudes: doubles (a, b, i, j)");
    t.doubles(alpha, alpha)(2, 1, 1, 0) = Scalar(5);
    check(std::as_const(t).pair(alpha, alpha, 1, 0)(2, 1) == Scalar(5) &&
              t.pair(alpha, alpha, 0, 1)(2, 1) == Scalar(0),
          "amplitudes: pair (i, j)");
    refuses([&] { t.doubles(beta, alpha); }, "not held");
    refuses([&] { t.pair(alpha, beta, 2, 0); }, "out of range");
    refuses([&] { t.pair(alpha, beta, 0, 1); }, "out of range");
    refuses([&] { t.pair(alpha, beta, -1, 0); }, "out of range");

    Amplitudes<Scalar> empty({2, 0}, {0, 3});
    const auto pair = empty.pair(alpha, alpha, 1, 1);
    check(pair.rows() == 0 && pair.columns() == 0 && empty.doubles(alpha, beta).size() == 0,
          "amplitudes: empty classes");
    const Amplitudes<Scalar> wide({0, Index{1} << 62}, {0, 3});
    check(wide.singles(alpha).columns() == 0 && wide.doubles(alpha, beta).size() == 0,
          "amplitudes: an empty class with any other size");
    refuses([] { Amplitudes<Scalar>({1, 1}, {Index{1} << 32, 1}); }, "exceeds Index");
    // The alpha block has 2^62 elements, a valid Index that no vector holds. The
    // sizes of both spins are tested before that block is asked for.
    refuses([] { Amplitudes<Scalar>({Index{1} << 31, 1}, {Index{1} << 32, 1}); }, "exceeds Index");
    refuses([] { Amplitudes<Scalar>({1, -1}, {1, 1}); }, "negative");
}

template <RealScalar R> void closed_shell_amplitudes() {
    Amplitudes<R> t(OrbitalCounts{2, 3});
    check(t.closed_shell() && t.doubles(alpha, beta).size() == 36, "closed shell: doubles");
    check(&t.singles(alpha) == &t.singles(beta) && t.counts(beta).virtuals == 3,
          "closed shell: one set of singles");
    refuses([&] { t.doubles(alpha, alpha); }, "not held");
    refuses([&] { t.doubles(beta, beta); }, "not held");
    refuses([&] { t.doubles(beta, alpha); }, "not held");
}

template <RealScalar R> void run() {
    symmetry<R>();
    constructor<R>();
    amplitude_blocks<R>();
    closed_shell_amplitudes<R>();
    {
        // Different numbers of both classes; the ladder beyond two batches.
        const System<R> s(4, {2, 2}, {1, 3});
        fock<R>(s);
        blocks<R>(s);
        slices<R>(s);
        ladder<R>(s, {0, 2});
        triangular<R>(s);
        short_workspace<R>(s);
        refusals<R>(s.ao);
        refusals<R>(s.dense);
    }
    {
        // One and three batches of at most 32 pairs, small so that the direct sums stay cheap.
        const System<R> s(3, {1, 2}, {2, 1});
        ladder<R>(s, {32, 65});
    }
    // Empty classes: a spin without electrons, a spin without virtual orbitals.
    for (const auto& [a, b] : {std::pair{OrbitalCounts{2, 1}, OrbitalCounts{0, 3}},
                               std::pair{OrbitalCounts{3, 0}, OrbitalCounts{1, 2}}}) {
        const System<R> s(3, a, b);
        fock<R>(s);
        blocks<R>(s);
        slices<R>(s);
        ladder<R>(s, {2});
    }
}
} // namespace

static_assert(!std::is_constructible_v<Amplitudes<ComplexBinary64>, OrbitalCounts>,
              "the closed-shell form is real only");

int main(int argc, char**) {
    try {
        establish_numerical_context({.mpfr_precision_bits = argc > 1 ? 512 : 256});
        if (argc == 1) {
            run<Binary32>();
            run<Binary64>();
            amplitude_blocks<ComplexBinary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>();
#endif
        }
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
