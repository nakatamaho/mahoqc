#ifndef MAHOQC_CC_TESTS_MODEL_HPP
#define MAHOQC_CC_TESTS_MODEL_HPP

// Models with small integer data, for which every sum of the tests is exact in
// every scalar type. The largest partial sum is stated in docs/verification/cc.md.

#include "dense_backend.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/scalar.hpp"

#include <cstdint>
#include <functional>
#include <iostream>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::cc::test {

using enum IndexClass;
using enum Spin;

inline void check(bool ok, const std::string& what) {
    if (!ok) {
        throw std::runtime_error(what);
    }
}

// The interface violations are errors of kind internal_error, with the message
// given in part, so that the intended rule is the one that refuses.
inline void refuses(const std::function<void()>& action, std::string_view message) {
    try {
        action();
    } catch (const Error& error) {
        check(error.kind() == ErrorKind::internal_error &&
                  std::string_view(error.what()).find(message) != std::string_view::npos,
              std::string("refused for another reason: ") + error.what());
        return;
    }
    throw std::runtime_error("not refused: " + std::string(message));
}

template <typename Scalar> class Integers {
  public:
    explicit Integers(std::uint32_t seed) : engine_(seed) {}
    // An integer from -bound to bound, or a complex number with two such parts.
    // The raw output of the engine is used, since it is the same everywhere.
    Scalar operator()(std::uint32_t bound) {
        const int re = draw(bound);
        if constexpr (scalar_traits<Scalar>::is_complex) {
            using Real = typename scalar_traits<Scalar>::real_type;
            return Scalar(Real(re), Real(draw(bound)));
        } else {
            return Scalar(re);
        }
    }
    linalg::Matrix<Scalar> matrix(Index rows, Index columns, std::uint32_t bound) {
        linalg::Matrix<Scalar> m(rows, columns);
        for (Index j = 0; j < columns; ++j) {
            for (Index i = 0; i < rows; ++i) {
                m(i, j) = (*this)(bound);
            }
        }
        return m;
    }

  private:
    int draw(std::uint32_t bound) {
        return static_cast<int>(engine_() % (2 * bound + 1)) - static_cast<int>(bound);
    }
    std::mt19937 engine_;
};

// h Hermitian and (mu nu|lambda kappa) with exactly the symmetries of the
// contract: exchange of the electrons and Hermiticity, and for real numbers the
// exchange within one electron.
template <typename Scalar> struct Model {
    static constexpr bool complex = scalar_traits<Scalar>::is_complex;
    Index n;
    linalg::Matrix<Scalar> h;
    linalg::Tensor4<Scalar> w;

    Model(Index size, std::uint32_t seed) : n(size), h(size, size), w(size, size, size, size) {
        Integers<Scalar> draw(seed);
        for (Index a = 0; a < n; ++a) {
            for (Index b = 0; b <= a; ++b) {
                const Scalar x = draw(3);
                h(a, b) = a == b ? Scalar(x + conjugate<Scalar>(x)) : x;
                h(b, a) = conjugate<Scalar>(h(a, b));
                for (Index c = 0; c < n; ++c) {
                    for (Index d = 0; d < n; ++d) {
                        fill(a, b, c, d, draw);
                    }
                }
            }
        }
    }
    std::span<const Scalar> eri() const { return {w.data(), static_cast<std::size_t>(w.size())}; }

  private:
    // Averages would not be integers: the sum over the images of the group.
    void fill(Index a, Index b, Index c, Index d, Integers<Scalar>& draw) {
        const Scalar x = draw(1);
        add(a, b, c, d, x);
        add(c, d, a, b, x);
        add(b, a, d, c, conjugate<Scalar>(x));
        add(d, c, b, a, conjugate<Scalar>(x));
        if constexpr (!complex) {
            add(b, a, c, d, x);
            add(c, d, b, a, x);
            add(a, b, d, c, x);
            add(d, c, a, b, x);
        }
    }
    void add(Index a, Index b, Index c, Index d, const Scalar& x) { w(a, b, c, d) += x; }
};

// Orbitals of one spin and their dressed forms by CC-EQ-004: X for creation and
// Y for annihilation indices.
template <typename Scalar> struct Orbitals {
    linalg::Matrix<Scalar> occupied, virtuals, x_virtual, y_occupied;

    Orbitals(Index n, OrbitalCounts counts, std::uint32_t seed) {
        const auto [o, v] = counts;
        Integers<Scalar> draw(seed);
        occupied = draw.matrix(n, o, 1);
        virtuals = draw.matrix(n, v, 1);
        const linalg::Matrix<Scalar> t = draw.matrix(v, o, 1);
        x_virtual = virtuals.clone();
        y_occupied = occupied.clone();
        for (Index mu = 0; mu < n; ++mu) {
            for (Index i = 0; i < o; ++i) {
                for (Index a = 0; a < v; ++a) {
                    x_virtual(mu, a) -= occupied(mu, i) * conjugate<Scalar>(t(a, i));
                    y_occupied(mu, i) += virtuals(mu, a) * t(a, i);
                }
            }
        }
    }

    // The density of CC-EQ-006, which is not Hermitian.
    linalg::Matrix<Scalar> density() const { return density(y_occupied); }
    linalg::Matrix<Scalar> hermitian_density() const { return density(occupied); }

  private:
    linalg::Matrix<Scalar> density(const linalg::Matrix<Scalar>& right) const {
        const Index n = occupied.rows();
        linalg::Matrix<Scalar> d(n, n);
        for (Index nu = 0; nu < n; ++nu) {
            for (Index mu = 0; mu < n; ++mu) {
                for (Index k = 0; k < occupied.columns(); ++k) {
                    d(nu, mu) += right(nu, k) * conjugate<Scalar>(occupied(mu, k));
                }
            }
        }
        return d;
    }
};

template <typename Scalar>
Coefficient<Scalar> tagged(const linalg::Matrix<Scalar>& m, IndexClass tag) {
    return {m.view(), tag};
}

template <typename Scalar>
bool equal(linalg::ConstMatrixView<Scalar> a, linalg::ConstMatrixView<Scalar> b) {
    if (a.rows() != b.rows() || a.columns() != b.columns()) {
        return false;
    }
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) {
            if (!(a(i, j) == b(i, j))) {
                return false;
            }
        }
    }
    return true;
}

template <typename Scalar> linalg::Matrix<Scalar> copy(linalg::ConstMatrixView<Scalar> a) {
    linalg::Matrix<Scalar> m(a.rows(), a.columns());
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) {
            m(i, j) = a(i, j);
        }
    }
    return m;
}

// Memory that the callee has to overwrite before it reads it.
template <typename Scalar> std::vector<Scalar> unset(Index size) {
    using Real = typename scalar_traits<Scalar>::real_type;
    const Real infinity = math::adjacent(scalar_traits<Real>::largest(), true);
    const Real nan = infinity - infinity;
    return std::vector<Scalar>(static_cast<std::size_t>(size), Scalar(nan));
}

// Passes every request on. A test derives from it and replaces what it watches.
template <typename Scalar> class Forwarding : public ContractionBackend<Scalar> {
  public:
    using View = linalg::ConstMatrixView<Scalar>;
    using Shapes = typename ContractionBackend<Scalar>::Shapes;
    explicit Forwarding(const ContractionBackend<Scalar>& inner)
        : ContractionBackend<Scalar>(inner.basis_size()), inner_(inner) {}

  protected:
    Index fock_elements() const override { return inner_.fock_workspace(); }
    void form_fock(View a, View b, linalg::MatrixView<Scalar> fa, linalg::MatrixView<Scalar> fb,
                   std::span<Scalar> work) const override {
        inner_.fock(a, b, fa, fb, work);
    }
    void form_two_electron(View a, View b, linalg::MatrixView<Scalar> pa,
                           linalg::MatrixView<Scalar> pb, std::span<Scalar> work) const override {
        inner_.two_electron(a, b, pa, pb, work);
    }
    Index free_row_elements(const FreeRowShape& s) const override {
        return inner_.free_row_workspace(s);
    }
    void add_free_row(const FreeRowRequest<Scalar>& request, linalg::MatrixView<Scalar> result,
                      std::span<Scalar> work) const override {
        inner_.free_row(request, result, work);
    }
    Index block_elements(const Shapes& k) const override { return inner_.block_workspace(k); }
    void form_block(Spin s, Spin u, const std::array<Coefficient<Scalar>, 4>& k,
                    std::span<Scalar> result, std::span<Scalar> work) const override {
        inner_.block(s, u, k[0], k[1], k[2], k[3], result, work);
    }
    Index ladder_elements(const LadderShape& s) const override {
        return inner_.pair_ladder_workspace(s);
    }
    void stream_ladder(const LadderRequest<Scalar>& request,
                       const std::function<void(const PairProjection<Scalar>&)>& consumer,
                       std::span<Scalar> work) const override {
        inner_.pair_ladder(request, consumer, work);
    }
    Index slice_elements(Index b, Index d, Index c) const override {
        return inner_.hole_slice_workspace(b, d, c);
    }
    void form_slice(Spin s, Spin u, View b, View d, View c, View k, std::span<Scalar> result,
                    std::span<Scalar> work) const override {
        inner_.hole_slice(s, u, {b, particle}, {d, particle}, {c, particle}, {k, hole}, 0, result,
                          work);
    }

    const ContractionBackend<Scalar>& inner_;
};

// The operations with results and exactly the stated workspace supplied.
template <typename Scalar>
std::array<linalg::Matrix<Scalar>, 2> fock_of(const ContractionBackend<Scalar>& backend,
                                              const linalg::Matrix<Scalar>& alpha,
                                              const linalg::Matrix<Scalar>& beta) {
    const Index n = backend.basis_size();
    std::array<linalg::Matrix<Scalar>, 2> f{linalg::Matrix<Scalar>(n, n),
                                            linalg::Matrix<Scalar>(n, n)};
    auto work = unset<Scalar>(backend.fock_workspace());
    f[0](0, 0) = f[1](n - 1, 0) = Scalar(77);
    backend.fock(alpha.view(), beta.view(), f[0].view(), f[1].view(), work);
    return f;
}

template <typename Scalar>
std::array<linalg::Matrix<Scalar>, 2> two_electron_of(const ContractionBackend<Scalar>& backend,
                                                      const linalg::Matrix<Scalar>& alpha,
                                                      const linalg::Matrix<Scalar>& beta) {
    const Index n = backend.basis_size();
    std::array<linalg::Matrix<Scalar>, 2> f{linalg::Matrix<Scalar>(n, n),
                                            linalg::Matrix<Scalar>(n, n)};
    auto work = unset<Scalar>(backend.fock_workspace());
    f[0](0, 0) = f[1](n - 1, 0) = Scalar(77);
    backend.two_electron(alpha.view(), beta.view(), f[0].view(), f[1].view(), work);
    return f;
}

template <typename Scalar>
linalg::Matrix<Scalar> free_row_of(const ContractionBackend<Scalar>& backend,
                                   const FreeRowRequest<Scalar>& request) {
    linalg::Matrix<Scalar> result(backend.basis_size(), request.free.columns);
    for (Index k = 0; k < result.rows() * result.columns(); ++k) {
        result.data()[k] = Scalar(77);
    }
    auto work = unset<Scalar>(backend.free_row_workspace(request.shape()));
    backend.free_row(request, result.view(), work);
    return result;
}

template <typename Scalar>
std::vector<Scalar> block_of(const ContractionBackend<Scalar>& backend, Spin sigma, Spin tau,
                             const std::array<Coefficient<Scalar>, 4>& k) {
    std::array<ColumnShape, 4> shapes;
    Index size = 1;
    for (std::size_t i = 0; i < k.size(); ++i) {
        shapes[i] = {k[i].matrix.columns(), k[i].tag};
        size *= shapes[i].columns;
    }
    auto result = unset<Scalar>(size);
    auto work = unset<Scalar>(backend.block_workspace(shapes));
    backend.block(sigma, tau, k[0], k[1], k[2], k[3], result, work);
    return result;
}

template <typename Scalar>
std::vector<Scalar> slice_of(const ContractionBackend<Scalar>& backend, Spin sigma, Spin tau,
                             const linalg::Matrix<Scalar>& b, const linalg::Matrix<Scalar>& d,
                             const linalg::Matrix<Scalar>& c, const linalg::Matrix<Scalar>& holes,
                             Index k) {
    std::vector<Scalar> result = unset<Scalar>(b.columns() * d.columns() * c.columns());
    auto work = unset<Scalar>(backend.hole_slice_workspace(b.columns(), d.columns(), c.columns()));
    backend.hole_slice(sigma, tau, tagged(b, particle), tagged(d, particle), tagged(c, particle),
                       tagged(holes, hole), k, result, work);
    return result;
}

// The four projections of a pair: ab, ak, kb, kl.
template <typename Scalar> using Projections = std::array<linalg::Matrix<Scalar>, 4>;

template <typename Scalar>
LadderRequest<Scalar> ladder_request(Spin sigma, Spin tau, const Orbitals<Scalar>& first,
                                     const Orbitals<Scalar>& second,
                                     const std::vector<linalg::Matrix<Scalar>>& t) {
    return {sigma,
            tau,
            std::ssize(t),
            [&t](Index pair) { return t[static_cast<std::size_t>(pair)].view(); },
            tagged(first.virtuals, particle),
            tagged(second.virtuals, particle),
            {tagged(first.occupied, hole), tagged(first.x_virtual, particle)},
            {tagged(second.occupied, hole), tagged(second.x_virtual, particle)}};
}

// Copies of what the consumer sees; pairs in order, one buffer for all.
template <typename Scalar>
std::vector<Projections<Scalar>> ladder_of(const ContractionBackend<Scalar>& backend,
                                           const LadderRequest<Scalar>& request) {
    std::vector<Projections<Scalar>> all;
    auto work = unset<Scalar>(backend.pair_ladder_workspace(request.shape()));
    const Scalar* buffer = nullptr;
    backend.pair_ladder(
        request,
        [&](const PairProjection<Scalar>& q) {
            check(q.pair == std::ssize(all), "ladder: pairs in ascending order, each once");
            const Scalar* const first = q.hole_hole.data();
            check(all.empty() || first == buffer, "ladder: one projection buffer");
            buffer = first;
            all.push_back({copy<Scalar>(q.particle_particle), copy<Scalar>(q.particle_hole),
                           copy<Scalar>(q.hole_particle), copy<Scalar>(q.hole_hole)});
        },
        work);
    check(std::ssize(all) == request.pairs, "ladder: number of pairs");
    return all;
}

template <typename Scalar> bool equal(const Projections<Scalar>& a, const Projections<Scalar>& b) {
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (!equal<Scalar>(a[i].view(), b[i].view())) {
            return false;
        }
    }
    return true;
}

} // namespace mahoqc::cc::test

#endif
