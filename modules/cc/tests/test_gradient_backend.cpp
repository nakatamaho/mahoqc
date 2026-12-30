// The operations that the multipliers and densities add to the contraction interface:
// two_electron (CCG-EQ-035) and free_row (CCG-EQ-033), and the ladder with exchanged
// coefficients (CCG-EQ-022) and with a free AO row. See docs/design/cc-gradients.md,
// "Backend operations". All data are small integers, every partial sum is below 2^24,
// so that every comparison is exact in every type.
#include "model.hpp"

#include "mahoqc/cc/ao_backend.hpp"

#include <bit>
#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using linalg::Matrix;

constexpr std::array<std::array<Spin, 2>, 4> spin_orders{
    {{alpha, alpha}, {alpha, beta}, {beta, alpha}, {beta, beta}}};
std::size_t at(Spin spin) { return spin == alpha ? 0 : 1; }

template <typename Scalar> struct Data {
    Model<Scalar> model;
    std::array<Orbitals<Scalar>, 2> orbitals;
    Data(Index n, OrbitalCounts a, OrbitalCounts b)
        : model(n, 41), orbitals{Orbitals<Scalar>(n, a, 42), Orbitals<Scalar>(n, b, 43)} {}
};

// CCG-EQ-035 as it is written, B being given with its indices exchanged.
template <typename Scalar>
void two_electron(const Data<Scalar>& d, const ContractionBackend<Scalar>& backend) {
    const Index n = d.model.n;
    Integers<Scalar> draw(44);
    const std::array<Matrix<Scalar>, 2> b{draw.matrix(n, n, 3), draw.matrix(n, n, 3)};
    const auto phi = two_electron_of<Scalar>(backend, b[0], b[1]);
    const auto fock = fock_of<Scalar>(backend, b[0], b[1]);
    for (std::size_t s = 0; s < 2; ++s) {
        for (Index mu = 0; mu < n; ++mu) {
            for (Index nu = 0; nu < n; ++nu) {
                Scalar sum(0);
                for (Index la = 0; la < n; ++la) {
                    for (Index ka = 0; ka < n; ++ka) {
                        sum += d.model.w(mu, nu, la, ka) * (b[0](ka, la) + b[1](ka, la)) -
                               d.model.w(mu, ka, la, nu) * b[s](ka, la);
                    }
                }
                check(phi[s](mu, nu) == sum, "two_electron: direct sums");
                check(fock[s](mu, nu) == sum + d.model.h(mu, nu), "two_electron: fock without h");
            }
        }
    }
}

// The sums over the AO functions of (mu nu|lambda kappa) with the coefficients of q, r
// and s, for all values of the indices, and then with the weights.
template <typename Scalar>
Matrix<Scalar> direct(const Model<Scalar>& m, const FreeRowRequest<Scalar>& request,
                      const linalg::Tensor4<Scalar>& w) {
    const Index n = m.n;
    Matrix<Scalar> result(n, request.free.columns);
    for (Index q = 0; q < w.dimension(1); ++q) {
        for (Index r = 0; r < w.dimension(2); ++r) {
            for (Index s = 0; s < w.dimension(3); ++s) {
                for (Index mu = 0; mu < n; ++mu) {
                    Scalar integral(0);
                    for (Index i = 0; i < n * n * n; ++i) {
                        const Index nu = i % n, la = i / n % n, ka = i / (n * n);
                        integral += m.w(mu, nu, la, ka) * request.nu.matrix(nu, q) *
                                    conjugate<Scalar>(request.lambda.matrix(la, r)) *
                                    request.kappa.matrix(ka, s);
                    }
                    for (Index p = 0; p < w.dimension(0); ++p) {
                        result(mu, p) += integral * w(p, q, r, s);
                    }
                }
            }
        }
    }
    return result;
}

// A request for the weight w; its slices are gathered into one buffer.
template <typename Scalar> struct Request {
    FreeRowRequest<Scalar> request;
    linalg::Tensor4<Scalar> w;
    std::vector<Scalar> buffer;
    Index calls = 0;

    Request(Spin sigma, Spin tau, ColumnShape free, const std::array<Coefficient<Scalar>, 3>& c,
            std::size_t outer, bool three)
        : request{sigma, tau, free, c[0], c[1], c[2], outer, {}, three} {
        const auto shape = request.shape();
        const auto size = [&](std::size_t slot) { return shape.columns[slot].columns; };
        w = linalg::Tensor4<Scalar>(size(0), size(1), size(2), size(3));
        Integers<Scalar> draw(45);
        for (Index k = 0; k < w.size(); ++k) {
            w.data()[k] = draw(2);
        }
        request.weight = [this, outer](Index value) -> std::span<const Scalar> {
            check(value == calls++, "free_row: the outer values in ascending order, each once");
            buffer.clear();
            std::array<Index, 4> i{};
            for (i[3] = 0; i[3] < w.dimension(3); ++i[3]) {
                for (i[2] = 0; i[2] < w.dimension(2); ++i[2]) {
                    for (i[1] = 0; i[1] < w.dimension(1); ++i[1]) {
                        for (i[0] = 0; i[0] < w.dimension(0); ++i[0]) {
                            if (i[outer] == value) {
                                buffer.push_back(w(i[0], i[1], i[2], i[3]));
                            }
                        }
                    }
                }
            }
            return buffer;
        };
    }
    Request(const Request&) = delete;
};

// Every pattern of tags and every outer hole; the coefficients are dressed, X where the
// place belongs to a creation index and Y otherwise.
template <typename Scalar>
void free_rows(const Data<Scalar>& d, const ContractionBackend<Scalar>& backend) {
    for (const auto& [sigma, tau] : spin_orders) {
        for (unsigned pattern = 0; pattern < 15; ++pattern) {
            const bool three = std::popcount(pattern) == 3;
            const auto pick = [&](std::size_t slot) -> Coefficient<Scalar> {
                const Orbitals<Scalar>& c = d.orbitals[at(slot < 2 ? sigma : tau)];
                if ((pattern >> slot & 1U) != 0) {
                    return tagged(slot == 2 ? c.x_virtual : c.virtuals, particle);
                }
                return tagged(slot == 2 ? c.occupied : c.y_occupied, hole);
            };
            const auto free = pick(0);
            for (std::size_t outer = 0; outer < 4; ++outer) {
                Request<Scalar> q(sigma, tau, {free.matrix.columns(), free.tag},
                                  {pick(1), pick(2), pick(3)}, outer, three);
                if ((pattern >> outer & 1U) != 0) {
                    refuses([&] { free_row_of<Scalar>(backend, q.request); }, "needs a hole tag");
                    continue;
                }
                const auto m = free_row_of<Scalar>(backend, q.request);
                check(q.calls == (q.w.size() == 0 ? 0 : q.w.dimension(static_cast<Index>(outer))),
                      "free_row: number of slices");
                const auto expected = direct<Scalar>(d.model, q.request, q.w);
                check(equal<Scalar>(m.view(), expected.view()), "free_row: direct sums");
                if (three) {
                    q.request.three_particles = false;
                    refuses([&] { free_row_of<Scalar>(backend, q.request); }, "more particle tags");
                    continue;
                }
                // It is the transpose of block: both sides of <K1, M> = <block, w>.
                const auto block =
                    block_of<Scalar>(backend, sigma, tau, {free, pick(1), pick(2), pick(3)});
                Scalar left(0), right(0);
                for (Index p = 0; p < m.columns(); ++p) {
                    for (Index mu = 0; mu < m.rows(); ++mu) {
                        left += conjugate<Scalar>(free.matrix(mu, p)) * m(mu, p);
                    }
                }
                for (Index k = 0; k < q.w.size(); ++k) {
                    right += block[static_cast<std::size_t>(k)] * q.w.data()[k];
                }
                check(left == right, "free_row: transpose of block");
            }
        }
    }
}

// (c p|d q) with the multipliers, CCG-EQ-022: X over particles on the right, Y over holes
// and C over particles on the left. And a free AO row p = mu, from the unit matrix.
template <RealScalar R> void ladders(const Data<R>& d, const ContractionBackend<R>& backend) {
    const Index n = d.model.n;
    Matrix<R> unit(n, n);
    for (Index mu = 0; mu < n; ++mu) {
        unit(mu, mu) = R(1);
    }
    const Matrix<R> none(n, 0);
    for (const auto& [sigma, tau] : spin_orders) {
        const Orbitals<R>&x = d.orbitals[at(sigma)], &y = d.orbitals[at(tau)];
        Integers<R> draw(46);
        std::vector<Matrix<R>> weights;
        for (int pair = 0; pair < 3; ++pair) {
            weights.push_back(draw.matrix(x.virtuals.columns(), y.virtuals.columns(), 2));
        }
        const auto expect = [&](const LadderRequest<R>& request, bool turned) {
            const auto q = ladder_of<R>(backend, request);
            for (std::size_t part = 0; part < 4; ++part) {
                const auto& l1 = part < 2 ? request.left_1.particles : request.left_1.holes;
                const auto& l2 = part % 2 == 0 ? request.left_2.particles : request.left_2.holes;
                const auto &r1 = request.right_1.matrix, &r2 = request.right_2.matrix;
                for (Index i = 0; i < l1.matrix.columns() * l2.matrix.columns(); ++i) {
                    const Index p = i % l1.matrix.columns(), k = i / l1.matrix.columns();
                    std::array<R, 3> sum{R(0), R(0), R(0)};
                    for (Index a = 0; a < n * n * n * n; ++a) {
                        const Index mu = a % n, nu = a / n % n, la = a / (n * n) % n,
                                    ka = a / (n * n * n);
                        const R outside = turned ? l1.matrix(nu, p) * l2.matrix(ka, k)
                                                 : l1.matrix(mu, p) * l2.matrix(la, k);
                        if (outside == R(0)) {
                            continue;
                        }
                        const R all = d.model.w(mu, nu, la, ka) * outside;
                        for (Index c = 0; c < r1.columns(); ++c) {
                            for (Index e = 0; e < r2.columns(); ++e) {
                                const R inside =
                                    turned ? r1(mu, c) * r2(la, e) : r1(nu, c) * r2(ka, e);
                                for (std::size_t pair = 0; pair < 3; ++pair) {
                                    sum[pair] += all * inside * weights[pair](c, e);
                                }
                            }
                        }
                    }
                    for (std::size_t pair = 0; pair < 3; ++pair) {
                        check(q[pair][part](p, k) == sum[pair], "ladder: direct sums");
                    }
                }
            }
        };
        LadderRequest<R> request = ladder_request<R>(sigma, tau, x, y, weights);
        request.right_1 = tagged(x.x_virtual, particle);
        request.right_2 = tagged(y.x_virtual, particle);
        request.left_1 = {tagged(x.y_occupied, hole), tagged(x.virtuals, particle)};
        request.left_2 = {tagged(y.y_occupied, hole), tagged(y.virtuals, particle)};
        expect(request, true);
        request.left_1 = {tagged(none, hole), tagged(unit, particle)};
        expect(request, true);
        request = ladder_request<R>(sigma, tau, x, y, weights);
        request.left_1 = {tagged(none, hole), tagged(unit, particle)};
        expect(request, false);
    }
}

template <typename Scalar> void refusals(const ContractionBackend<Scalar>& backend) {
    const Index n = backend.basis_size();
    const Matrix<Scalar> c(n, 2), other(n + 1, 2), square(n, n);
    const auto h = tagged(c, hole), bad = tagged(other, hole);
    std::vector<Scalar> weight(8), work(4096);
    const std::span<Scalar> w(work);
    Matrix<Scalar> a(n, n), b(n, n), wide(n, n + 1), result(n, 2);
    refuses([&] { backend.two_electron(c.view(), square.view(), a.view(), b.view(), w); },
            "two_electron: matrix");
    refuses([&] { backend.two_electron(square.view(), square.view(), a.view(), wide.view(), w); },
            "two_electron: matrix");

    const FreeRowRequest<Scalar> good{
        alpha, beta, {2, hole}, h,
        h,     h,    3,         [&weight](Index) { return std::span<const Scalar>(weight); }};
    const auto row = [&](auto&& change, linalg::MatrixView<Scalar> to) {
        return [&backend, &good, w, change, to] {
            FreeRowRequest<Scalar> request = good;
            change(request);
            backend.free_row(request, to, w);
        };
    };
    const auto to = result.view();
    row([](auto&) {}, to)();
    refuses(row([&](auto& q) { q.nu = bad; }, to), "another AO basis");
    refuses(row([&](auto& q) { q.lambda = bad; }, to), "another AO basis");
    refuses(row([&](auto& q) { q.kappa = bad; }, to), "another AO basis");
    refuses(row([&](auto& q) { q.outer = 4; }, to), "out of range");
    refuses(row([&](auto& q) { q.free.columns = 3; }, to), "shape of the result");
    refuses(row([&](auto& q) { q.free.columns = -1; }, to), "negative");
    refuses(row([](auto&) {}, a.view()), "shape of the result");
    refuses(row([&](auto& q) { q.weight = nullptr; }, to), "function is missing");
    weight.pop_back();
    refuses(row([](auto&) {}, to), "size of the weight");
    const auto all = [](Index columns, IndexClass tag) { return ColumnShape{columns, tag}; };
    const Index huge = Index{1} << 32;
    refuses(
        [&] {
            backend.free_row_workspace(
                {{all(huge, hole), all(huge, hole), all(1, hole), all(1, hole)}, 2});
        },
        "exceeds Index");
    refuses(
        [&] {
            backend.free_row_workspace(
                {{all(1, particle), all(1, particle), all(1, particle), all(1, particle)},
                 0,
                 true});
        },
        "needs a hole tag");
}

// One element less than stated, for each way of the AO backend.
template <RealScalar R> void short_workspace(const Data<R>& d, const ContractionBackend<R>& ao) {
    const auto h = tagged(d.orbitals[0].occupied, hole);
    const Index o = h.matrix.columns();
    for (const std::size_t outer : {0, 1, 2, 3}) {
        const Request<R> q(alpha, alpha, {o, hole}, {h, h, h}, outer, false);
        std::vector<R> work(static_cast<std::size_t>(ao.free_row_workspace(q.request.shape()) - 1));
        Matrix<R> to(d.model.n, o);
        refuses([&] { ao.free_row(q.request, to.view(), work); }, "workspace");
    }
    std::vector<R> work(static_cast<std::size_t>(ao.fock_workspace() - 1));
    const Matrix<R> b(d.model.n, d.model.n);
    Matrix<R> x(d.model.n, d.model.n), y(d.model.n, d.model.n);
    refuses([&] { ao.two_electron(b.view(), b.view(), x.view(), y.view(), work); }, "workspace");
}

template <RealScalar R> void real() {
    // Unequal numbers of everything, and spins without holes or without particles.
    for (const auto& [a, b] : {std::pair{OrbitalCounts{2, 2}, OrbitalCounts{1, 3}},
                               std::pair{OrbitalCounts{2, 1}, OrbitalCounts{0, 3}},
                               std::pair{OrbitalCounts{3, 0}, OrbitalCounts{1, 2}}}) {
        const Data<R> d(a.occupied + a.virtuals, a, b);
        const AoBackend<R> ao(d.model.h.view(), d.model.eri());
        const DenseBackend<R> dense(d.model.h.view(), d.model.w);
        for (const ContractionBackend<R>* backend :
             {static_cast<const ContractionBackend<R>*>(&ao),
              static_cast<const ContractionBackend<R>*>(&dense)}) {
            two_electron<R>(d, *backend);
            free_rows<R>(d, *backend);
            ladders<R>(d, *backend);
            refusals<R>(*backend);
        }
        short_workspace<R>(d, ao);
        check(dense.requests().two_electron == 1 && dense.requests().free_row > 0,
              "dense backend: requests");
    }
}
template <typename Scalar> void complex() {
    const Data<Scalar> d(3, {2, 1}, {1, 2});
    const DenseBackend<Scalar> dense(d.model.h.view(), d.model.w);
    two_electron<Scalar>(d, dense);
    free_rows<Scalar>(d, dense);
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string_view type = argc == 2 ? argv[1] : "";
        if (type == "binary32") {
            real<Binary32>();
            complex<ComplexBinary32>();
        } else if (type == "binary64") {
            real<Binary64>();
            complex<ComplexBinary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (type == "binary128") {
            real<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (type == "mpfr") {
            real<MultiPrecision>();
#endif
        } else {
            check(false, "usage: test_cc_gradient_backend binary32|binary64|binary128|mpfr");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
