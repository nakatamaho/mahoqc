#include "mahoqc/nddo/pair_integrals.hpp"

#include "instantiate.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <vector>

namespace mahoqc::nddo {

namespace {

using linalg::Matrix;

template <RealScalar Real> struct Charge {
    Real q;
    std::array<Real, 3> at;
    std::size_t order; // of the multipole, which selects the additive term
};

// NDI-EQ-001.
template <RealScalar Real>
std::vector<Charge<Real>> charges(const Element<Real>& e, std::size_t product) {
    const Real zero(0), one(1), half = one / Real(2), quarter = one / Real(4);
    const std::array<Real, 3> origin{zero, zero, zero};
    std::vector<Charge<Real>> result;
    const auto first = static_cast<std::size_t>(products[product][0]);
    const auto second = static_cast<std::size_t>(products[product][1]);
    if (second == 0) { return {{one, origin, 0}}; }
    if (first == 0) {
        for (const int sign : {1, -1}) {
            Charge<Real> charge{Real(half * Real(sign)), origin, 1};
            charge.at[second - 1] = Real(sign) * e.d1;
            result.push_back(charge);
        }
    } else if (first == second) {
        result.push_back({one, origin, 0});
        result.push_back({Real(-half), origin, 2});
        for (const int sign : {1, -1}) {
            Charge<Real> charge{quarter, origin, 2};
            charge.at[second - 1] = Real(2 * sign) * e.d2;
            result.push_back(charge);
        }
    } else {
        for (const int sign : {1, -1}) {
            for (const int other : {1, -1}) {
                Charge<Real> charge{Real(quarter * Real(sign * other)), origin, 2};
                charge.at[first - 1] = Real(sign) * e.d2;
                charge.at[second - 1] = Real(other) * e.d2;
                result.push_back(charge);
            }
        }
    }
    return result;
}

// Reflections x -> -x and y -> -y keep an integral that is not zero.
bool vanishes(std::size_t left, std::size_t right) {
    for (const Index axis : {1, 2}) {
        int count = 0;
        for (const std::size_t product : {left, right}) {
            for (const Index function : products[product]) { count += function == axis ? 1 : 0; }
        }
        if (count % 2 != 0) { return true; }
    }
    return false;
}

constexpr std::size_t xx = 4, yy = 5, xy = 7;

// The products of the molecular frame (columns) in those of the local frame (rows).
template <RealScalar Real>
Matrix<Real> product_rotation(const std::array<std::array<Real, 3>, 3>& axes, Index count) {
    Matrix<Real> w(count, count);
    w(0, 0) = Real(1);
    if (count == 1) { return w; }
    // T of NDI-EQ-010.
    const auto t = [&axes](Index local, Index molecular) -> Real {
        if (local == 0 || molecular == 0) { return Real(local == molecular ? 1 : 0); }
        return axes[static_cast<std::size_t>(local - 1)][static_cast<std::size_t>(molecular - 1)];
    };
    for (Index j = 1; j < count; ++j) {
        const auto [m, n] = products[static_cast<std::size_t>(j)];
        for (Index i = 1; i < count; ++i) {
            const auto [a, b] = products[static_cast<std::size_t>(i)];
            w(i, j) = t(a, m) * t(b, n);
            if (a != b) { w(i, j) += t(b, m) * t(a, n); }
        }
    }
    return w;
}

} // namespace

template <RealScalar Real>
Matrix<Real> local_pair_integrals(const Element<Real>& a, const Element<Real>& b,
                                  const Real& distance) {
    const Index rows = product_count(a), columns = product_count(b);
    std::vector<std::vector<Charge<Real>>> left, right;
    for (Index i = 0; i < rows; ++i) { left.push_back(charges(a, static_cast<std::size_t>(i))); }
    for (Index j = 0; j < columns; ++j) { right.push_back(charges(b, static_cast<std::size_t>(j))); }
    Matrix<Real> result(rows, columns);
    for (Index j = 0; j < columns; ++j) {
        for (Index i = 0; i < rows; ++i) {
            const auto p = static_cast<std::size_t>(i), q = static_cast<std::size_t>(j);
            if (vanishes(p, q) || (p == xy && q == xy)) { continue; }
            Real sum(0);
            for (const Charge<Real>& x : left[p]) {
                for (const Charge<Real>& y : right[q]) {
                    const Real dx = y.at[0] - x.at[0], dy = y.at[1] - x.at[1];
                    const Real dz = distance + y.at[2] - x.at[2];
                    const Real rho = a.rho[x.order] + b.rho[y.order];
                    const Real square = dx * dx + dy * dy + dz * dz + rho * rho;
                    sum += x.q * y.q / math::sqrt(square); // NDI-EQ-004
                }
            }
            result(i, j) = sum;
        }
    }
    if (a.has_p && b.has_p) { // NDI-EQ-009
        result(Index{xy}, Index{xy}) =
            (result(Index{xx}, Index{xx}) - result(Index{xx}, Index{yy})) / Real(2);
    }
    return result;
}

template <RealScalar Real>
std::array<std::array<Real, 3>, 3> local_axes(const std::array<Real, 3>& e) {
    std::size_t smallest = 0;
    for (std::size_t i = 1; i < 3; ++i) {
        if (math::abs(e[i]) < math::abs(e[smallest])) { smallest = i; }
    }
    std::array<Real, 3> x{Real(0), Real(0), Real(0)};
    Real norm(0);
    for (std::size_t i = 0; i < 3; ++i) {
        x[i] = Real(i == smallest ? 1 : 0) - e[smallest] * e[i];
        norm += x[i] * x[i];
    }
    norm = math::sqrt(norm);
    for (Real& component : x) { component /= norm; }
    const std::array<Real, 3> y{Real(e[1] * x[2] - e[2] * x[1]), Real(e[2] * x[0] - e[0] * x[2]),
                                Real(e[0] * x[1] - e[1] * x[0])};
    return {x, y, e};
}

template <RealScalar Real>
Matrix<Real> pair_integrals(const Element<Real>& a, const Element<Real>& b, const Real& distance,
                            const std::array<Real, 3>& direction) {
    Matrix<Real> local = local_pair_integrals(a, b, distance);
    if (!a.has_p && !b.has_p) { return local; }
    const std::array<std::array<Real, 3>, 3> axes = local_axes(direction);
    const Matrix<Real> left = product_rotation(axes, local.rows());
    const Matrix<Real> right = product_rotation(axes, local.columns());
    Matrix<Real> half(local.rows(), local.columns()), result(local.rows(), local.columns());
    const Real one(1), zero(0);
    linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, one, local, right, zero,
                     half.view());
    linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, one, left, half, zero,
                     result.view());
    return result;
}

template <RealScalar Real>
Real one_center_integral(const Element<Real>& e, std::size_t left, std::size_t right) {
    const auto [a, b] = products[left];
    const auto [c, d] = products[right];
    if (b == 0 && d == 0) { return e.g_ss; }
    if (a == b && c == d) {
        if (b == 0 || d == 0) { return e.g_sp; }
        return b == d ? e.g_pp : e.g_p2;
    }
    if (left != right) { return Real(0); }
    return a == 0 ? e.h_sp : e.h_pp;
}

#define MAHOQC_INSTANTIATE(Real)                                                                  \
    template Matrix<Real> local_pair_integrals<Real>(const Element<Real>&, const Element<Real>&,  \
                                                     const Real&);                                \
    template std::array<std::array<Real, 3>, 3> local_axes<Real>(const std::array<Real, 3>&);     \
    template Matrix<Real> pair_integrals<Real>(const Element<Real>&, const Element<Real>&,        \
                                               const Real&, const std::array<Real, 3>&);          \
    template Real one_center_integral<Real>(const Element<Real>&, std::size_t, std::size_t);
MAHOQC_NDDO_FOR_EACH_TYPE(MAHOQC_INSTANTIATE)
#undef MAHOQC_INSTANTIATE

} // namespace mahoqc::nddo
