#ifndef MAHOQC_CC_TESTS_DENSE_BACKEND_HPP
#define MAHOQC_CC_TESTS_DENSE_BACKEND_HPP

// The second implementation of the contraction interface: direct sums over a
// small dense tensor, real or std::complex, with every conjugation written out.
// It counts the requests. It shares no code with the AO backend and assumes no
// symmetry of the tensor.

#include "mahoqc/cc/contraction.hpp"

#include <complex>

namespace mahoqc::cc::test {

template <typename Scalar> Scalar conjugate(const Scalar& x) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return std::conj(x);
    } else {
        return x;
    }
}

template <typename Scalar> class DenseBackend final : public ContractionBackend<Scalar> {
  public:
    using View = linalg::ConstMatrixView<Scalar>;
    using Shapes = typename ContractionBackend<Scalar>::Shapes;

    // Requests with something to compute; the interface answers the others.
    struct Requests {
        Index fock = 0, block = 0, pair_ladder = 0, pairs = 0, hole_slice = 0;
        Index two_electron = 0, free_row = 0;
    };

    // `w` holds (mu nu|lambda kappa). Both are referred to, not copied.
    DenseBackend(View h, const linalg::Tensor4<Scalar>& w)
        : ContractionBackend<Scalar>(h.rows()), h_(h), w_(w) {}

    const Requests& requests() const { return requests_; }

  private:
    Index fock_elements() const override { return 0; }
    void form_fock(View da, View db, linalg::MatrixView<Scalar> fa, linalg::MatrixView<Scalar> fb,
                   std::span<Scalar>) const override {
        ++requests_.fock;
        mean_field(true, da, db, fa, fb);
    }
    void form_two_electron(View ba, View bb, linalg::MatrixView<Scalar> pa,
                           linalg::MatrixView<Scalar> pb, std::span<Scalar>) const override {
        ++requests_.two_electron;
        mean_field(false, ba, bb, pa, pb);
    }
    void mean_field(bool one_body, View da, View db, linalg::MatrixView<Scalar> fa,
                    linalg::MatrixView<Scalar> fb) const {
        const Index n = this->basis_size();
        for (Index mu = 0; mu < n; ++mu) {
            for (Index nu = 0; nu < n; ++nu) {
                Scalar a = one_body ? h_(mu, nu) : Scalar(0), b = a;
                for (Index la = 0; la < n; ++la) {
                    for (Index ka = 0; ka < n; ++ka) {
                        const Scalar total = da(ka, la) + db(ka, la);
                        const Scalar coulomb = w_(mu, nu, la, ka) * total;
                        a += coulomb - w_(mu, ka, la, nu) * da(ka, la);
                        b += coulomb - w_(mu, ka, la, nu) * db(ka, la);
                    }
                }
                fa(mu, nu) = a;
                fb(mu, nu) = b;
            }
        }
    }

    // CCG-EQ-033, one weight after the other.
    Index free_row_elements(const FreeRowShape&) const override { return 0; }
    void add_free_row(const FreeRowRequest<Scalar>& request, linalg::MatrixView<Scalar> result,
                      std::span<Scalar>) const override {
        ++requests_.free_row;
        const FreeRowShape shape = request.shape();
        std::array<Index, 4> size;
        for (std::size_t slot = 0; slot < 4; ++slot) {
            size[slot] = shape.columns[slot].columns;
        }
        const Index n = this->basis_size();
        std::array<Index, 4> at{};
        for (Index value = 0; value < size[shape.outer]; ++value) {
            at[shape.outer] = value;
            const auto w = this->weight_of(request, value);
            std::array<Index, 4> inner = size;
            inner[shape.outer] = 1;
            for (std::size_t k = 0; k < w.size(); ++k) {
                if (w[k] == Scalar(0)) {
                    continue;
                }
                Index rest = static_cast<Index>(k);
                for (std::size_t slot = 0; slot < 4; ++slot) {
                    if (slot != shape.outer) {
                        at[slot] = rest % inner[slot];
                        rest /= inner[slot];
                    }
                }
                for (Index nu = 0; nu < n; ++nu) {
                    const Scalar one = request.nu.matrix(nu, at[1]) * w[k];
                    for (Index la = 0; one != Scalar(0) && la < n; ++la) {
                        const Scalar two =
                            conjugate<Scalar>(request.lambda.matrix(la, at[2])) * one;
                        for (Index ka = 0; two != Scalar(0) && ka < n; ++ka) {
                            const Scalar all = request.kappa.matrix(ka, at[3]) * two;
                            for (Index mu = 0; mu < n; ++mu) {
                                result(mu, at[0]) += w_(mu, nu, la, ka) * all;
                            }
                        }
                    }
                }
            }
        }
    }

    // One element, a sum over all four AO indices.
    Scalar element(View k1, Index p, View k2, Index q, View k3, Index r, View k4, Index s) const {
        const Index n = this->basis_size();
        Scalar total(0);
        for (Index mu = 0; mu < n; ++mu) {
            for (Index nu = 0; nu < n; ++nu) {
                const Scalar first = conjugate<Scalar>(k1(mu, p)) * k2(nu, q);
                if (first == Scalar(0)) { // most products with unit vectors
                    continue;
                }
                for (Index la = 0; la < n; ++la) {
                    for (Index ka = 0; ka < n; ++ka) {
                        const Scalar second = conjugate<Scalar>(k3(la, r)) * k4(ka, s);
                        if (second == Scalar(0)) {
                            continue;
                        }
                        const Scalar both = first * second;
                        total += both * w_(mu, nu, la, ka);
                    }
                }
            }
        }
        return total;
    }

    Index block_elements(const Shapes&) const override { return 0; }
    void form_block(Spin, Spin, const std::array<Coefficient<Scalar>, 4>& k,
                    std::span<Scalar> result, std::span<Scalar>) const override {
        ++requests_.block;
        std::size_t at = 0;
        for (Index s = 0; s < k[3].matrix.columns(); ++s) {
            for (Index r = 0; r < k[2].matrix.columns(); ++r) {
                for (Index q = 0; q < k[1].matrix.columns(); ++q) {
                    for (Index p = 0; p < k[0].matrix.columns(); ++p) {
                        result[at++] =
                            element(k[0].matrix, p, k[1].matrix, q, k[2].matrix, r, k[3].matrix, s);
                    }
                }
            }
        }
    }

    // One projection buffer.
    Index ladder_elements(const LadderShape& s) const override {
        return detail::product(detail::sum(s.holes_1, s.particles_1),
                               detail::sum(s.holes_2, s.particles_2));
    }
    void stream_ladder(const LadderRequest<Scalar>& request,
                       const std::function<void(const PairProjection<Scalar>&)>& consumer,
                       std::span<Scalar> work) const override {
        ++requests_.pair_ladder;
        const LadderShape s = request.shape();
        const Index rows = s.holes_1 + s.particles_1, columns = s.holes_2 + s.particles_2;
        const linalg::MatrixView<Scalar> q(work.data(), rows, columns, rows > 0 ? rows : 1);
        const View seen = q;
        for (Index pair = 0; pair < request.pairs; ++pair) {
            ++requests_.pairs;
            const View t = this->amplitudes_of(request, pair);
            for (Index c = 0; c < columns; ++c) {
                for (Index r = 0; r < rows; ++r) {
                    q(r, c) = projected(request, t, r, c);
                }
            }
            consumer({pair, seen.block(s.holes_1, s.holes_2, s.particles_1, s.particles_2),
                      seen.block(s.holes_1, 0, s.particles_1, s.holes_2),
                      seen.block(0, s.holes_2, s.holes_1, s.particles_2),
                      seen.block(0, 0, s.holes_1, s.holes_2)});
        }
    }
    // Sum over c and d of (p c|q d) T(c, d); the particles follow the holes.
    Scalar projected(const LadderRequest<Scalar>& request, View t, Index p, Index q) const {
        const Index o1 = request.left_1.holes.matrix.columns();
        const Index o2 = request.left_2.holes.matrix.columns();
        const View l1 = p < o1 ? request.left_1.holes.matrix : request.left_1.particles.matrix;
        const View l2 = q < o2 ? request.left_2.holes.matrix : request.left_2.particles.matrix;
        Scalar total(0);
        for (Index c = 0; c < t.rows(); ++c) {
            for (Index d = 0; d < t.columns(); ++d) {
                const Scalar integral = element(l1, p < o1 ? p : p - o1, request.right_1.matrix, c,
                                                l2, q < o2 ? q : q - o2, request.right_2.matrix, d);
                total += integral * t(c, d);
            }
        }
        return total;
    }

    Index slice_elements(Index, Index, Index) const override { return 0; }
    void form_slice(Spin, Spin, View b, View d, View c, View hole, std::span<Scalar> result,
                    std::span<Scalar>) const override {
        ++requests_.hole_slice;
        std::size_t at = 0;
        for (Index r = 0; r < c.columns(); ++r) {
            for (Index q = 0; q < d.columns(); ++q) {
                for (Index p = 0; p < b.columns(); ++p) {
                    result[at++] = element(b, p, d, q, c, r, hole, 0);
                }
            }
        }
    }

    View h_;
    const linalg::Tensor4<Scalar>& w_;
    mutable Requests requests_;
};

} // namespace mahoqc::cc::test

#endif
