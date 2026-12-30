#include "mahoqc/cc/ao_backend.hpp"

#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <utility>

namespace mahoqc::cc {

namespace {

using linalg::ConstMatrixView;
using linalg::MatrixView;
using linalg::multiply;
using enum linalg::Transpose;

// A contiguous matrix.
template <typename Element>
linalg::BasicMatrixView<Element> matrix(Element* data, Index rows, Index columns) {
    return {data, rows, columns, std::max(Index{1}, rows)};
}

// The two buffers of transform_hole, for free indices with x <= y columns.
struct HoleBuffers {
    Index first, second;
};
HoleBuffers hole_buffers(Index n, Index x, Index y, Index partner) {
    if (x > y) {
        std::swap(x, y);
    }
    const Index xy = detail::product(x, y), nn = detail::product(n, n);
    return {std::max(detail::product(nn, n), detail::product(xy, n)),
            std::max(detail::product(nn, x), detail::product(xy, partner))};
}
Index hole_elements(Index n, Index x, Index y, Index partner) {
    const HoleBuffers b = hole_buffers(n, x, y, partner);
    return detail::sum(b.first, b.second);
}

// The hole index of a block that is transformed one column at a time: the one
// with the fewest columns, the first of equals. The interface guarantees two.
std::size_t outer_slot(const std::array<ColumnShape, 4>& k) {
    std::size_t best = k.size();
    for (std::size_t slot = 0; slot < k.size(); ++slot) {
        if (k[slot].tag == IndexClass::hole &&
            (best == k.size() || k[slot].columns < k[best].columns)) {
            best = slot;
        }
    }
    return best;
}

// For an outer slot: the other index of its electron and the two indices of the
// other electron.
struct Slots {
    std::size_t partner, x, y;
};
Slots around(std::size_t outer) { return {outer ^ 1U, outer < 2 ? 2U : 0U, outer < 2 ? 3U : 1U}; }

} // namespace

template <RealScalar Real>
AoBackend<Real>::AoBackend(View one_body, std::span<const Real> eri)
    : ContractionBackend<Real>(one_body.rows()), h_(one_body), eri_(eri) {
    const Index n = one_body.rows();
    detail::require(one_body.columns() == n, "cc: the one-body matrix is not square");
    const Index pairs = detail::product(n, n);
    detail::require(std::ssize(eri) == detail::product(pairs, pairs),
                    "cc: the AO integrals do not match the one-body matrix");
}

template <RealScalar Real> Index AoBackend<Real>::fock_elements() const {
    return this->basis_size() * this->basis_size();
}

template <RealScalar Real>
void AoBackend<Real>::form_fock(View density_alpha, View density_beta, MatrixView<Real> fock_alpha,
                                MatrixView<Real> fock_beta, std::span<Real> work) const {
    mean_field(true, density_alpha, density_beta, fock_alpha, fock_beta, work);
}
template <RealScalar Real>
void AoBackend<Real>::form_two_electron(View b_alpha, View b_beta, MatrixView<Real> phi_alpha,
                                        MatrixView<Real> phi_beta, std::span<Real> work) const {
    mean_field(false, b_alpha, b_beta, phi_alpha, phi_beta, work);
}

// CC-EQ-006 and CCG-EQ-035, one column nu at a time from the part of the tensor with last index
// nu. Read as (lambda kappa|mu nu) it gives the Coulomb sum, read as
// (mu kappa|lambda nu) the exchange sum; both sums run over contiguous vectors.
template <RealScalar Real>
void AoBackend<Real>::mean_field(bool one_body, View density_alpha, View density_beta,
                                 MatrixView<Real> fock_alpha, MatrixView<Real> fock_beta,
                                 std::span<Real> work) const {
    const Index n = this->basis_size(), nn = n * n;
    const Real one(1), minus(-1);
    const MatrixView<Real> d = matrix(work.data(), n, n);
    const ConstMatrixView<Real> vector = matrix<const Real>(work.data(), nn, 1);

    for (Index kappa = 0; kappa < n; ++kappa) {
        for (Index lambda = 0; lambda < n; ++lambda) {
            d(lambda, kappa) = density_alpha(kappa, lambda) + density_beta(kappa, lambda);
        }
    }
    for (Index nu = 0; nu < n; ++nu) {
        for (Index mu = 0; mu < n; ++mu) {
            fock_alpha(mu, nu) = one_body ? h_(mu, nu) : Real(0);
        }
        multiply(transpose, none, one, matrix(eri_.data() + n * nn * nu, nn, n), vector, one,
                 fock_alpha.block(0, nu, n, 1));
        for (Index mu = 0; mu < n; ++mu) {
            fock_beta(mu, nu) = fock_alpha(mu, nu);
        }
    }
    for (const auto& [density, fock] :
         {std::pair{density_alpha, fock_alpha}, std::pair{density_beta, fock_beta}}) {
        for (Index lambda = 0; lambda < n; ++lambda) {
            for (Index kappa = 0; kappa < n; ++kappa) {
                d(kappa, lambda) = density(kappa, lambda);
            }
        }
        for (Index nu = 0; nu < n; ++nu) {
            multiply(none, none, minus, matrix(eri_.data() + n * nn * nu, n, nn), vector, one,
                     fock.block(0, nu, n, 1));
        }
    }
}

// The sum over the AO functions of x, y, partner and the one hole column, with
// (x y|partner hole). By the symmetry of real integrals this serves a hole in
// any of the four slots.
template <RealScalar Real>
void AoBackend<Real>::transform_hole(View hole, Axis x, Axis y, Axis partner, Real* result,
                                     std::span<Real> work) const {
    if (x.matrix.columns() > y.matrix.columns()) {
        std::swap(x, y);
    }
    const Index n = this->basis_size(), nn = n * n;
    const Index nx = x.matrix.columns(), ny = y.matrix.columns(), np = partner.matrix.columns();
    const Real zero(0), one(1);
    Real* const first = work.data();
    Real* const second = first + hole_buffers(n, nx, ny, np).first;

    multiply(none, none, one, matrix(eri_.data(), nn * n, n), hole, zero, matrix(first, nn * n, 1));
    multiply(transpose, none, one, x.matrix, matrix<const Real>(first, n, nn), zero,
             matrix(second, nx, nn));
    for (Index ao = 0; ao < n; ++ao) {
        multiply(none, none, one, matrix<const Real>(second + nx * n * ao, nx, n), y.matrix, zero,
                 matrix(first + nx * ny * ao, nx, ny));
    }
    multiply(none, none, one, matrix<const Real>(first, nx * ny, n), partner.matrix, zero,
             matrix(second, nx * ny, np));

    const Real* value = second;
    for (Index c = 0; c < np; ++c) {
        for (Index b = 0; b < ny; ++b) {
            for (Index a = 0; a < nx; ++a) {
                result[a * x.stride + b * y.stride + c * partner.stride] = *value++;
            }
        }
    }
}

template <RealScalar Real> Index AoBackend<Real>::block_elements(const Shapes& k) const {
    const Slots s = around(outer_slot(k));
    return hole_elements(this->basis_size(), k[s.x].columns, k[s.y].columns, k[s.partner].columns);
}

template <RealScalar Real>
void AoBackend<Real>::form_block(Spin, Spin, const std::array<Coefficient<Real>, 4>& k,
                                 std::span<Real> result, std::span<Real> work) const {
    Shapes shapes;
    std::array<Index, 4> stride;
    Index step = 1;
    for (std::size_t slot = 0; slot < k.size(); ++slot) {
        shapes[slot] = {k[slot].matrix.columns(), k[slot].tag};
        stride[slot] = step;
        step *= shapes[slot].columns;
    }
    const std::size_t outer = outer_slot(shapes);
    const Slots s = around(outer);
    for (Index column = 0; column < shapes[outer].columns; ++column) {
        transform_hole(k[outer].matrix.block(0, column, this->basis_size(), 1),
                       {k[s.x].matrix, stride[s.x]}, {k[s.y].matrix, stride[s.y]},
                       {k[s.partner].matrix, stride[s.partner]},
                       result.data() + column * stride[outer], work);
    }
}

namespace {

// The buffers of a free row. With a free index p that is not the outer one, the
// first holds the weights with one place over basis functions, later the integrals
// contracted with the outer hole, n^3; the second holds the weights with two such
// places. With p outside, the places q, r and s follow each other, and the first
// buffer has the weights over basis functions alone in the end.
struct FreeRowBuffers {
    Index first, second;
};
struct FreeRowPlaces {
    std::size_t x, y; // of the inner indices beside p, in the order of the weight
};
FreeRowPlaces free_row_places(std::size_t outer) {
    return {outer == 1 ? 2U : 1U, outer == 3 ? 2U : 3U};
}
FreeRowBuffers free_row_buffers(Index n, const FreeRowShape& s) {
    const Index nn = detail::product(n, n);
    const bool rows = s.outer == 0;
    const std::size_t last = rows ? 3 : free_row_places(s.outer).y;
    const Index a = s.columns[rows ? 2 : 0].columns, b = s.columns[last].columns;
    return {std::max(detail::product(nn, n), detail::product(detail::product(a, n), b)),
            detail::product(nn, rows ? b : a)};
}

} // namespace

template <RealScalar Real>
Index AoBackend<Real>::free_row_elements(const FreeRowShape& shape) const {
    const FreeRowBuffers b = free_row_buffers(this->basis_size(), shape);
    return detail::sum(b.first, b.second);
}

template <RealScalar Real>
void AoBackend<Real>::add_free_row(const FreeRowRequest<Real>& request, MatrixView<Real> result,
                                   std::span<Real> work) const {
    if (request.outer == 0) {
        free_row_of_columns(request, result, work);
    } else {
        free_row_of_rows(request, result, work);
    }
}

// CCG-EQ-033, one column p of the result at a time: the weights over three basis
// functions by the tensor.
template <RealScalar Real>
void AoBackend<Real>::free_row_of_columns(const FreeRowRequest<Real>& request,
                                          MatrixView<Real> result, std::span<Real> work) const {
    const Index n = this->basis_size(), nn = n * n;
    const Index nq = request.nu.matrix.columns(), nr = request.lambda.matrix.columns(),
                ns = request.kappa.matrix.columns();
    const Real zero(0), one(1);
    Real* const first = work.data();
    Real* const second = first + free_row_buffers(n, request.shape()).first;
    for (Index p = 0; p < request.free.columns; ++p) {
        const auto w = this->weight_of(request, p);
        multiply(none, none, one, request.nu.matrix, matrix(w.data(), nq, nr * ns), zero,
                 matrix(first, n, nr * ns));
        for (Index s = 0; s < ns; ++s) {
            multiply(none, transpose, one, matrix<const Real>(first + n * nr * s, n, nr),
                     request.lambda.matrix, zero, matrix(second + nn * s, n, n));
        }
        multiply(none, transpose, one, matrix<const Real>(second, nn, ns), request.kappa.matrix,
                 zero, matrix(first, nn, n));
        multiply(none, none, one, matrix(eri_.data(), n, nn * n),
                 matrix<const Real>(first, nn * n, 1), zero, result.block(0, p, n, 1));
    }
}

// CCG-EQ-033, one hole h among q, r, s at a time. The product of the tensor with its
// column contracts the last index; by the symmetry of real integrals this is any of the
// three: (mu nu|kappa h) serves r, (mu nu|lambda h) serves s and (lambda kappa|mu h) q.
template <RealScalar Real>
void AoBackend<Real>::free_row_of_rows(const FreeRowRequest<Real>& request, MatrixView<Real> result,
                                       std::span<Real> work) const {
    const Index n = this->basis_size(), nn = n * n, np = request.free.columns;
    const auto at = [&](std::size_t slot) -> View {
        return (slot == 1 ? request.nu : slot == 2 ? request.lambda : request.kappa).matrix;
    };
    const FreeRowPlaces place = free_row_places(request.outer);
    const View x = at(place.x), y = at(place.y), holes = at(request.outer);
    const Real zero(0), one(1);
    Real* const first = work.data();
    Real* const second = first + free_row_buffers(n, request.shape()).first;
    for (Index h = 0; h < holes.columns(); ++h) {
        const auto w = this->weight_of(request, h);
        for (Index k = 0; k < y.columns(); ++k) {
            multiply(none, transpose, one, matrix(w.data() + np * x.columns() * k, np, x.columns()),
                     x, zero, matrix(first + np * n * k, np, n));
        }
        multiply(none, transpose, one, matrix<const Real>(first, np * n, y.columns()), y, zero,
                 matrix(second, np * n, n));
        multiply(none, none, one, matrix(eri_.data(), nn * n, n), holes.block(0, h, n, 1), zero,
                 matrix(first, nn * n, 1));
        const bool turned = request.outer == 1;
        multiply(turned ? transpose : none, transpose, one,
                 turned ? matrix<const Real>(first, nn, n) : matrix<const Real>(first, n, nn),
                 matrix<const Real>(second, np, nn), one, result);
    }
}

template <RealScalar Real> Index AoBackend<Real>::slice_elements(Index b, Index d, Index c) const {
    return hole_elements(this->basis_size(), b, d, c);
}

template <RealScalar Real>
void AoBackend<Real>::form_slice(Spin, Spin, View b, View d, View c, View hole,
                                 std::span<Real> result, std::span<Real> work) const {
    transform_hole(hole, {b, 1}, {d, b.columns()}, {c, b.columns() * d.columns()}, result.data(),
                   work);
}

namespace {

// The arrays A and B of a batch and the projection of one pair. While the A are
// formed, B holds a factor of n by columns of R2; while the pairs are
// projected, A holds one of projected columns by n. For columns of at most n
// both fit into one pair.
struct LadderBuffers {
    Index a, b, projection;
};
LadderBuffers ladder_buffers(Index n, Index batch, const LadderShape& s) {
    const Index rows = detail::sum(s.holes_1, s.particles_1);
    const Index columns = detail::sum(s.holes_2, s.particles_2);
    const Index pairs = detail::product(std::min(s.pairs, batch), detail::product(n, n));
    return {std::max(pairs, detail::product(rows, n)),
            std::max(pairs, detail::product(n, s.right_2)), detail::product(rows, columns)};
}

} // namespace

template <RealScalar Real> Index AoBackend<Real>::ladder_elements(const LadderShape& s) const {
    const LadderBuffers b = ladder_buffers(this->basis_size(), ladder_batch, s);
    return detail::sum(detail::sum(b.a, b.b), b.projection);
}

// CC-EQ-035. A(nu, pair, kappa) and B(mu, pair, lambda) are stored with the pair
// in the middle, so that for each lambda and kappa one product of the
// contiguous matrix (mu nu|lambda kappa) serves the whole batch.
template <RealScalar Real>
void AoBackend<Real>::stream_ladder(
    const LadderRequest<Real>& request,
    const std::function<void(const PairProjection<Real>&)>& consumer, std::span<Real> work) const {
    const Index n = this->basis_size(), nn = n * n;
    const LadderShape s = request.shape();
    const LadderBuffers sizes = ladder_buffers(n, ladder_batch, s);
    Real* const a = work.data();
    Real* const b = a + sizes.a;
    Real* const projection = b + sizes.b;
    const Index rows = s.holes_1 + s.particles_1, columns = s.holes_2 + s.particles_2;
    const Real zero(0), one(1);

    for (Index start = 0; start < s.pairs; start += std::min(ladder_batch, s.pairs - start)) {
        const Index width = std::min(ladder_batch, s.pairs - start), slab = n * width;
        const MatrixView<Real> factor = matrix(b, n, s.right_2);
        for (Index pair = 0; pair < width; ++pair) {
            multiply(none, none, one, request.right_1.matrix,
                     this->amplitudes_of(request, start + pair), zero, factor);
            multiply(none, transpose, one, factor, request.right_2.matrix, zero,
                     MatrixView<Real>(a + n * pair, n, n, slab));
        }
        for (Index lambda = 0; lambda < n; ++lambda) {
            for (Index kappa = 0; kappa < n; ++kappa) {
                multiply(none, none, one, matrix(eri_.data() + nn * (lambda + n * kappa), n, n),
                         matrix<const Real>(a + slab * kappa, n, width), kappa == 0 ? zero : one,
                         matrix(b + slab * lambda, n, width));
            }
        }
        const MatrixView<Real> half = matrix(a, rows, n);
        const MatrixView<Real> q = matrix(projection, rows, columns);
        const ConstMatrixView<Real> seen = q;
        for (Index pair = 0; pair < width; ++pair) {
            const ConstMatrixView<Real> contracted(b + n * pair, n, n, slab);
            multiply(transpose, none, one, request.left_1.holes.matrix, contracted, zero,
                     half.block(0, 0, s.holes_1, n));
            multiply(transpose, none, one, request.left_1.particles.matrix, contracted, zero,
                     half.block(s.holes_1, 0, s.particles_1, n));
            multiply(none, none, one, half, request.left_2.holes.matrix, zero,
                     q.block(0, 0, rows, s.holes_2));
            multiply(none, none, one, half, request.left_2.particles.matrix, zero,
                     q.block(0, s.holes_2, rows, s.particles_2));
            consumer({start + pair, seen.block(s.holes_1, s.holes_2, s.particles_1, s.particles_2),
                      seen.block(s.holes_1, 0, s.particles_1, s.holes_2),
                      seen.block(0, s.holes_2, s.holes_1, s.particles_2),
                      seen.block(0, 0, s.holes_1, s.holes_2)});
        }
    }
}

template class AoBackend<Binary32>;
template class AoBackend<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template class AoBackend<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template class AoBackend<MultiPrecision>;
#endif

} // namespace mahoqc::cc
