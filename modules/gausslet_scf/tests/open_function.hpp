#pragma once
#include "complete.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

// Complete integrals with one open function, GRH-EQ-109, with the rules and arrays of
// complete.hpp. Test code, no part of the library.

namespace mahoqc::gausslet_scf::testing {

namespace complete = gausslet_product::complete;
using complete::place;

// potential += weight (P^x x P^y x P^z) D for one term of the sum, at the same places as D. For an
// even density the factors of x and y are folded, and the potential is even as well.
template <RealScalar Real>
void add_potential(const complete::PairDensity<Real>& d, const linalg::Matrix<Real>& px,
                   const linalg::Matrix<Real>& py, const linalg::Matrix<Real>& pz,
                   const Real& weight, complete::PairDensity<Real>& potential) {
    using linalg::Transpose;
    using In = linalg::ConstMatrixView<Real>;
    using Out = linalg::MatrixView<Real>;
    complete::require(px.rows() == d.x && py.rows() == d.y && pz.rows() == d.z &&
                          potential.x == d.x && potential.y == d.y && potential.z == d.z,
                      ErrorKind::internal_error, "Factors do not belong to the density");
    const Index slice = d.x * d.y, block = complete::block_slices(d.z);
    const complete::Bands along_x(px), along_y(py);
    linalg::Matrix<Real> u(slice, block), v(slice, block);
    for (Index begin = 0; begin < d.z; begin += block) {
        const Index size = std::min(block, d.z - begin);
        // Slices of the density that the cutoffs of P^z leave.
        Index first = begin, last = begin + size;
        for (Index k = begin; k < begin + size; ++k)
            for (Index i = 0; i < d.z; ++i)
                if (pz(i, k) != 0) {
                    first = std::min(first, i);
                    last = std::max(last, i + 1);
                }
        linalg::multiply(Transpose::none, Transpose::none, Real(1),
                         In(&d.values[place(slice * first)], slice, last - first, slice),
                         pz.block(first, begin, last - first, size), Real(0),
                         u.block(0, 0, slice, size));
        for (const auto& [rows, columns] : along_x.groups)
            linalg::multiply(
                Transpose::none, Transpose::none, Real(1),
                px.block(rows.first, columns.first, rows.last - rows.first,
                         columns.last - columns.first),
                In(u.data() + columns.first, columns.last - columns.first, d.y * size, d.x),
                Real(0), Out(v.data() + rows.first, rows.last - rows.first, d.y * size, d.x));
        for (Index k = 0; k < size; ++k)
            for (const auto& [rows, columns] : along_y.groups)
                linalg::multiply(
                    Transpose::none, Transpose::transpose, weight,
                    In(&v(d.x * columns.first, k), d.x, columns.last - columns.first, d.x),
                    py.block(rows.first, columns.first, rows.last - rows.first,
                             columns.last - columns.first),
                    Real(1),
                    Out(&potential.values[place(d.x * rows.first + slice * (begin + k))], d.x,
                        rows.last - rows.first, d.x));
    }
}

// The sum over m' of F_m' exp(-|m - m'|^2/(4 rho^2)) Phi_(m + m') at every m. If the arrays are
// even, only m_x >= 0 and m_y >= 0 are formed. `pairs` counts the pairs (m, m') that were added.
template <RealScalar Real> struct OpenSum {
    Index x, y, z;
    std::vector<Real> values;
    Index pairs = 0;
};

template <RealScalar Real>
OpenSum<Real> open_sum(const complete::Orbital<Real>& f, const std::vector<Real>& falls,
                       const complete::PairDensity<Real>& potential) {
    const bool even = potential.even;
    const Index square = gausslet::detail::size(falls.size()) - 1;
    const Index px = f.x, py = even ? 2 * f.y - 1 : f.y, pz = f.z;
    const Index skip_x = even ? px / 2 : 0, skip_y = even ? py / 2 : 0;
    OpenSum<Real> result{px - skip_x, py - skip_y, pz, {}, 0};
    result.values.assign(place(result.x * result.y * result.z), Real(0));
    std::array<std::vector<Real>, 2> rows; // of the potential, by the parity of the place
    rows[0].resize(place(px));
    rows[1].resize(place(px));
    for (Index c = 0; c < 2 * pz - 1; ++c)
        for (Index b = 0; b < 2 * py - 1; ++b) {
            const Index ky = even ? complete::magnitude(b - (py - 1)) : b;
            const Real* stored = &potential.values[place(potential.x * (ky + potential.y * c))];
            for (Index a = 0; a < 2 * px - 1; ++a)
                rows[place(a % 2)][place(a / 2)] =
                    stored[even ? complete::magnitude(a - (px - 1)) : a];
            // m + m' = c and m' - m = d on z, in the same way on y.
            Index dz = c % 2;
            while ((dz - 2) * (dz - 2) <= square)
                dz -= 2;
            for (; dz * dz <= square; dz += 2) {
                const Index mz = (c - dz) / 2, nz = (c + dz) / 2, left = square - dz * dz;
                if (mz < 0 || nz < 0 || mz >= pz || nz >= pz)
                    continue;
                Index dy = b % 2;
                while ((dy - 2) * (dy - 2) <= left)
                    dy -= 2;
                for (; dy * dy <= left; dy += 2) {
                    const Index my = (b - dy) / 2, ny = (b + dy) / 2;
                    if (my < skip_y || ny < 0 || my >= py || ny >= py)
                        continue;
                    const Real* source = f.row(even ? complete::magnitude(ny - skip_y) : ny, nz);
                    Real* target = &result.values[place(result.x * (my - skip_y + result.y * mz))];
                    Index most = 0;
                    while ((most + 1) * (most + 1) <= left - dy * dy)
                        ++most;
                    for (Index dx = -most; dx <= most; ++dx) {
                        // m + m' = 2 (m + e) + s with d = 2 e + s.
                        const Index s = complete::magnitude(dx) % 2, e = (dx - s) / 2;
                        const Index low = std::max(skip_x, -dx), high = std::min(px, px - dx);
                        if (low >= high)
                            continue;
                        const Index length = high - low;
                        complete::require(low + dx >= 0 && high + dx <= px && low + e >= 0 &&
                                              high + e <= px,
                                          ErrorKind::internal_error, "Products outside their rows");
                        const Real fall = falls[place(dx * dx + dy * dy + dz * dz)];
                        Real* out = target + (low - skip_x);
                        const Real *p = source + (low + dx), *q = rows[place(s)].data() + (low + e);
                        for (Index k = 0; k < length; ++k)
                            out[k] += fall * Real(p[k] * q[k]);
                        result.pairs += length;
                    }
                }
            }
        }
    return result;
}

// What a rule has done, from its nodes and not from the request. `distances`: how many inner nodes
// a sharp Gaussian has, by an exponent for which it is sharp at every outer node. `sharp_nodes`: at
// how many outer nodes the Gaussian of a term is sharp.
template <RealScalar Real, RealScalar Wide>
Index distances(const complete::EqualSteps<Real, Wide>& rule) {
    Real large(1);
    for (int i = 0; i < 100; ++i)
        large *= 4;
    const Index nodes = gausslet::detail::size(rule.nodes().u.size());
    return gausslet::detail::size(rule.inner_nodes(large, nodes).size());
}
template <RealScalar Real, RealScalar Wide>
Index sharp_nodes(const complete::EqualSteps<Real, Wide>& rule, const Real& exponent, Index inner) {
    return inner == 0 ? 0 : gausslet::detail::size(rule.inner_nodes(exponent, inner).size());
}

// The amplitudes of the functions of one axis. If `half`, those of m and -m are joined, for a sum
// over m >= 0 with a factor that is even.
template <RealScalar Real, RealScalar Wide>
linalg::Matrix<Real> open_side(const linalg::Matrix<Wide>& amplitudes, bool half) {
    const Index count = amplitudes.rows(), skip = half ? count / 2 : 0;
    linalg::Matrix<Real> result(count - skip, amplitudes.columns());
    for (Index j = 0; j < result.columns(); ++j)
        for (Index i = 0; i < result.rows(); ++i) {
            Wide value = amplitudes(skip + i, j);
            if (half && i > 0)
                value += amplitudes(skip - i, j);
            result(i, j) = math::convert<Real>(value);
        }
    return result;
}

// The sum over m of A_mi with the numbers of `open_sum`: one number for each function.
template <RealScalar Real>
std::vector<Real> at_functions(const std::array<linalg::Matrix<Real>, 3>& sides,
                               const OpenSum<Real>& g) {
    using linalg::Transpose;
    using In = linalg::ConstMatrixView<Real>;
    using Out = linalg::MatrixView<Real>;
    const auto& [a, b, d] = sides;
    const Index nx = a.columns(), ny = b.columns(), nz = d.columns();
    std::vector<Real> first(place(nx * g.y * g.z)), second(place(nx * ny * g.z)),
        result(place(nx * ny * nz));
    linalg::multiply(Transpose::transpose, Transpose::none, Real(1), a.view(),
                     In(g.values.data(), g.x, g.y * g.z, g.x), Real(0),
                     Out(first.data(), nx, g.y * g.z, nx));
    for (Index k = 0; k < g.z; ++k)
        linalg::multiply(Transpose::none, Transpose::none, Real(1),
                         In(&first[place(nx * g.y * k)], nx, g.y, nx), b.view(), Real(0),
                         Out(&second[place(nx * ny * k)], nx, ny, nx));
    linalg::multiply(Transpose::none, Transpose::none, Real(1),
                     In(second.data(), nx * ny, g.z, nx * ny), d.view(), Real(0),
                     Out(result.data(), nx * ny, nz, nx * ny));
    return result;
}

// Integral of a density times a potential that is given at the places of the products.
template <RealScalar Wide, RealScalar Real>
Wide density_times(const complete::PairDensity<Real>& d,
                   const complete::PairDensity<Real>& potential) {
    Wide sum(0);
    for (Index k = 0; k < d.z; ++k)
        for (Index j = 0; j < d.y; ++j) {
            Wide row(0);
            for (Index i = 0; i < d.x; ++i) {
                const std::size_t at = place(i + d.x * (j + d.y * k));
                row += math::from_integer<Wide>(d.copies(i, j)) *
                       math::convert<Wide>(d.values[at]) *
                       math::convert<Wide>(potential.values[at]);
            }
            sum += row;
        }
    return sum;
}

} // namespace mahoqc::gausslet_scf::testing
