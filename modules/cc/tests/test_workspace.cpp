// The AO backend stays within the workspace that it states: guard elements
// behind it are unchanged, and nothing is allocated during a call. This program
// replaces operator new. The stated numbers are compared with the memory table
// of docs/design/cc.md.
#include "model.hpp"

#include "mahoqc/cc/ao_backend.hpp"

#include <algorithm>
#include <cstdlib>
#include <new>

namespace {
std::size_t allocations = 0;
void* take(std::size_t size) {
    ++allocations;
    if (void* const p = std::malloc(size > 0 ? size : 1)) {
        return p;
    }
    throw std::bad_alloc();
}
} // namespace

void* operator new(std::size_t size) { return take(size); }
void* operator new[](std::size_t size) { return take(size); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using linalg::Matrix;

// Calls `action` with the stated elements in front of guards. It returns the
// number of the last element that was written, plus one.
template <RealScalar R, typename Action>
Index guarded(Index stated, Action&& action, const std::string& what) {
    constexpr Index guards = 64;
    const R mark(-12345);
    std::vector<R> memory(static_cast<std::size_t>(stated + guards), mark);
    const std::span<R> work = std::span<R>(memory).first(static_cast<std::size_t>(stated));
    const std::size_t before = allocations;
    action(work);
    const std::size_t after = allocations; // before the message allocates
    check(after == before, what + ": an allocation during the call");
    const auto marked = [&mark](const R& x) { return x == mark; };
    check(std::all_of(memory.end() - guards, memory.end(), marked), what + ": guards");
    Index used = stated;
    while (used > 0 && marked(memory[static_cast<std::size_t>(used - 1)])) {
        --used;
    }
    return used;
}

// (p q|r s) summed directly over the AO functions, p fastest. The dense backend
// is not used in this program: with both backends in one program GCC 15 reports
// an access outside the array bounds that does not exist.
template <RealScalar R>
std::vector<R> direct(const Model<R>& m, const Matrix<R>& k1, const Matrix<R>& k2,
                      const Matrix<R>& k3, const Matrix<R>& k4) {
    const Index n = m.n;
    std::vector<R> out;
    for (Index s = 0; s < k4.columns(); ++s) {
        for (Index r = 0; r < k3.columns(); ++r) {
            for (Index q = 0; q < k2.columns(); ++q) {
                for (Index p = 0; p < k1.columns(); ++p) {
                    R sum(0);
                    for (Index i = 0; i < n * n * n * n; ++i) {
                        const Index mu = i % n, nu = i / n % n, la = i / (n * n) % n;
                        const Index ka = i / (n * n * n);
                        sum += k1(mu, p) * k2(nu, q) * k3(la, r) * k4(ka, s) * m.w(mu, nu, la, ka);
                    }
                    out.push_back(sum);
                }
            }
        }
    }
    return out;
}

// More columns than AO functions, which the memory table does not cover but the
// workspace functions do. Each size is written out for n = 2. The first buffer
// of a transformation is the larger of n^3 and x y n, the second the larger of
// n^2 min(x, y) and x y times the columns of the partner.
template <RealScalar R> void many_columns() {
    const Index n = 2;
    const Model<R> m(n, 34);
    const AoBackend<R> ao(m.h.view(), m.eri());
    Integers<R> draw(35);
    struct Shape {
        Index x, y, partner, first, second;
    };
    for (const auto& [x, y, partner, first, second] :
         {Shape{4, 3, 5, 4 * 3 * 2, 4 * 3 * 5}, Shape{1, 1, 1, 2 * 2 * 2, 2 * 2 * 1}}) {
        const Matrix<R> one = draw.matrix(n, 1, 1), other = draw.matrix(n, partner, 1);
        const Matrix<R> left = draw.matrix(n, x, 1), right = draw.matrix(n, y, 1);
        const std::array<Coefficient<R>, 4> k{tagged(one, hole), tagged(other, particle),
                                              tagged(left, particle), tagged(right, hole)};
        const Index block =
            ao.block_workspace({{{1, hole}, {partner, particle}, {x, particle}, {y, hole}}});
        check(block == first + second, "block, many columns: stated workspace");
        std::vector<R> result(static_cast<std::size_t>(x * y * partner));
        guarded<R>(
            block,
            [&](std::span<R> w) { ao.block(alpha, beta, k[0], k[1], k[2], k[3], result, w); },
            "block, many columns");
        check(result == direct<R>(m, one, other, left, right), "block, many columns: direct sums");

        const Index slice = ao.hole_slice_workspace(x, y, partner);
        check(slice == first + second, "hole_slice, many columns: stated workspace");
        guarded<R>(
            slice,
            [&](std::span<R> w) {
                ao.hole_slice(alpha, beta, tagged(left, particle), tagged(right, particle),
                              tagged(other, particle), tagged(one, hole), 0, result, w);
            },
            "hole_slice, many columns");
        check(result == direct<R>(m, left, right, other, one),
              "hole_slice, many columns: direct sums");
    }

    // One pair: A is the larger of n^2 and 5 projected columns by n, B the larger
    // of n^2 and n by 7 columns of R2, and the projection is 5 by 2.
    const Matrix<R> r1 = draw.matrix(n, 2, 1), r2 = draw.matrix(n, 7, 1);
    const Matrix<R> h1 = draw.matrix(n, 1, 1), p1 = draw.matrix(n, 4, 1);
    const Matrix<R> t = draw.matrix(2, 7, 1);
    const LadderRequest<R> request{alpha,
                                   beta,
                                   1,
                                   [&t](Index) { return t.view(); },
                                   tagged(r1, particle),
                                   tagged(r2, particle),
                                   {tagged(h1, hole), tagged(p1, particle)},
                                   {tagged(h1, hole), tagged(h1, particle)}};
    const Index ladder = ao.pair_ladder_workspace(request.shape());
    check(ladder == 5 * 2 + 2 * 7 + 5 * 2, "pair_ladder, many columns: stated workspace");
    std::vector<R> seen(4), expected(4, R(0));
    const std::vector<R> bare = direct<R>(m, p1, r1, h1, r2); // (a c|q d)
    for (Index i = 0; i < std::ssize(bare); ++i) {
        expected[static_cast<std::size_t>(i % 4)] +=
            bare[static_cast<std::size_t>(i)] * t(i / 4 % 2, i / 8);
    }
    const std::function<void(const PairProjection<R>&)> consumer =
        [&seen](const PairProjection<R>& q) {
            for (Index a = 0; a < 4; ++a) {
                seen[static_cast<std::size_t>(a)] = q.particle_particle(a, 0);
            }
        };
    guarded<R>(
        ladder, [&](std::span<R> w) { ao.pair_ladder(request, consumer, w); },
        "pair_ladder, many columns");
    check(seen == expected, "pair_ladder, many columns: direct sums");
}

template <RealScalar R> void run() {
    many_columns<R>();
    const Index n = 6;
    const Model<R> m(n, 31);
    const AoBackend<R> ao(m.h.view(), m.eri());
    for (const OrbitalCounts counts :
         {OrbitalCounts{2, 4}, OrbitalCounts{5, 1}, OrbitalCounts{6, 6}}) {
        const auto [o, v] = counts;
        const Orbitals<R> c(n, counts, 32);
        const Matrix<R> d = c.density();
        Matrix<R> fa(n, n), fb(n, n);

        const Index fock = ao.fock_workspace();
        check(fock == n * n, "fock: stated workspace");
        check(guarded<R>(
                  fock,
                  [&](std::span<R> w) { ao.fock(d.view(), d.view(), fa.view(), fb.view(), w); },
                  "fock") == fock,
              "fock: workspace not used up");

        check(guarded<R>(
                  fock,
                  [&](std::span<R> w) {
                      ao.two_electron(d.view(), d.view(), fa.view(), fb.view(), w);
                  },
                  "two_electron") == fock,
              "two_electron: workspace not used up");

        const auto h = tagged(c.occupied, hole), p = tagged(c.x_virtual, particle);
        for (const std::size_t outer : {0, 1, 2, 3}) {
            // The three others are particles, the largest case; the sizes by hand.
            const auto pick = [&](std::size_t slot) { return slot == outer ? h : p; };
            const std::vector<R> weight(static_cast<std::size_t>(v * v * v), R(1));
            const FreeRowRequest<R> request{alpha,
                                            beta,
                                            {outer == 0 ? o : v, outer == 0 ? hole : particle},
                                            pick(1),
                                            pick(2),
                                            pick(3),
                                            outer,
                                            [&weight](Index) { return std::span<const R>(weight); },
                                            true};
            Matrix<R> result(n, request.free.columns);
            const Index stated = ao.free_row_workspace(request.shape());
            check(stated == std::max(n * n * n, n * v * v) + n * n * v,
                  "free_row: stated workspace");
            check(guarded<R>(
                      stated, [&](std::span<R> w) { ao.free_row(request, result.view(), w); },
                      "free_row") == stated,
                  "free_row: workspace not used up");
        }
        for (const auto& k :
             {std::array{h, h, h, h}, std::array{h, p, h, p}, std::array{p, p, h, h},
              std::array{h, h, p, p}, std::array{h, h, h, p}}) {
            Index size = 1;
            std::array<ColumnShape, 4> shapes;
            for (std::size_t i = 0; i < 4; ++i) {
                shapes[i] = {k[i].matrix.columns(), k[i].tag};
                size *= shapes[i].columns;
            }
            std::vector<R> result(static_cast<std::size_t>(size));
            const Index stated = ao.block_workspace(shapes);
            check(stated <= 2 * n * n * n, "block: 2 n^3");
            guarded<R>(
                stated,
                [&](std::span<R> w) { ao.block(alpha, beta, k[0], k[1], k[2], k[3], result, w); },
                "block");
        }

        std::vector<R> slice(static_cast<std::size_t>(v * v * v));
        const Index stated = ao.hole_slice_workspace(v, v, v);
        check(stated <= 2 * n * n * n, "hole_slice: 2 n^3");
        guarded<R>(
            stated,
            [&](std::span<R> w) { ao.hole_slice(alpha, beta, p, p, p, h, o - 1, slice, w); },
            "hole_slice");

        for (const Index pairs : {1, 3, 32, 40}) {
            const Matrix<R> t = Integers<R>(33).matrix(v, v, 2);
            const std::vector<Matrix<R>> none;
            auto request = ladder_request<R>(alpha, beta, c, c, none);
            request.pairs = pairs;
            request.amplitudes = [&t](Index) { return t.view(); };
            Index seen = 0;
            const std::function<void(const PairProjection<R>&)> consumer =
                [&seen](const PairProjection<R>&) { ++seen; };
            const Index ladder = ao.pair_ladder_workspace(request.shape());
            // A and B, and the projection of one pair.
            check(ladder == 2 * std::min(pairs, Index{32}) * n * n + (o + v) * (o + v) ||
                      (pairs == 1 && o + v > n),
                  "pair_ladder: stated workspace");
            check(guarded<R>(
                      ladder, [&](std::span<R> w) { ao.pair_ladder(request, consumer, w); },
                      "pair_ladder") == ladder,
                  "pair_ladder: workspace not used up");
            check(seen == pairs, "pair_ladder: number of pairs");
        }
    }
}
} // namespace

int main() {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        run<Binary32>();
        run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
