#pragma once
#include "mahoqc/basis/solid_harmonics.hpp"
#include "mahoqc/linalg/qr.hpp"
#include "spaces.hpp"

namespace mahoqc::symmetry::detail {
using basis::BasisSet;
using basis::FunctionKind;
template <RealScalar R> Indices match(const BasisSet<R>& b, const Indices& permutation) {
    const auto& shells = b.shells();
    Indices map;
    std::set<Index> used;
    for (const auto& source : shells) {
        const auto before = map.size();
        require(source.atom_index >= 0 && source.atom_index < std::ssize(permutation),
                "Missing site in shell permutation");
        Index target = permutation[slot(source.atom_index)];
        for (Index i = 0; i < std::ssize(shells); ++i) {
            const auto& s = shells[slot(i)];
            if (s.atom_index == target && s.angular_momentum == source.angular_momentum &&
                s.exponents == source.exponents && s.coefficients == source.coefficients &&
                used.insert(i).second) {
                map.push_back(i);
                break;
            }
        }
        if (map.size() == before)
            throw Error(ErrorKind::invalid_input,
                        "Inequivalent shells on atoms " + std::to_string(source.atom_index) +
                            " and " + std::to_string(target),
                        "basis");
    }
    return map;
}
template <RealScalar R> Matrix<R> solve(const Matrix<R>& a, const Matrix<R>& b) {
    R tol = gate<R>(a.rows());
    Matrix<R> x = linalg::qr_solve(a, b, R(R(4) * tol * frob(a)));
    require(frob(difference(mm(a, x), b)) <= tol * (frob(a) * frob(x) + frob(b)),
            "Harmonic QR residual");
    return x;
}
template <RealScalar R> Matrix<R> harmonic(int l) {
    Matrix<R> u(basis::cartesian_count(l), basis::spherical_count(l));
    auto v = basis::cartesian_to_spherical<R>(l);
    std::copy(v.begin(), v.end(), u.data());
    return u;
}
template <RealScalar R> Matrix<R> restrict_shell(const Matrix<R>& t, int l, FunctionKind kind) {
    if (kind == FunctionKind::cartesian)
        return t.clone();
    auto u = harmonic<R>(l);
    return solve(u, mm(t, u));
}
// SYM-EQ-006,106. Multiply by one pulled-back coordinate at a time.
// For a generator differentiate one factor at identity instead.
template <RealScalar R>
Matrix<R> shell_action(const Frame<R>& q, int l, FunctionKind kind, bool generator = false) {
    auto powers = basis::cartesian_components(l);
    Index n = std::ssize(powers);
    Matrix<R> t(n, n);
    for (Index j = 0; j < n; ++j) {
        const auto& a = powers[slot(j)];
        R factor = basis::component_normalization<R>(a);
        if (generator) {
            for (std::size_t u = 0; u < 3; ++u)
                if (a[u])
                    for (std::size_t v = 0; v < 3; ++v) {
                        auto b = a;
                        --b[u];
                        ++b[v];
                        t(basis::cartesian_position(b), j) += factor * R(a[u]) * q[u][v];
                    }
        } else {
            std::vector<R> poly{factor};
            int degree = 0;
            for (std::size_t u = 0; u < 3; ++u)
                for (int k = 0; k < a[u]; ++k) {
                    std::vector<R> next(slot(basis::cartesian_count(degree + 1)), R(0));
                    for (auto b : basis::cartesian_components(degree)) {
                        R value = poly[slot(basis::cartesian_position(b))];
                        for (std::size_t v = 0; v < 3; ++v) {
                            ++b[v];
                            next[slot(basis::cartesian_position(b))] += q[u][v] * value;
                            --b[v];
                        }
                    }
                    poly = std::move(next);
                    ++degree;
                }
            for (Index i = 0; i < n; ++i)
                t(i, j) = poly[slot(i)];
        }
        for (Index i = 0; i < n; ++i)
            t(i, j) /= basis::component_normalization<R>(powers[slot(i)]);
    }
    return restrict_shell(t, l, kind);
}
template <RealScalar R>
Matrix<R> action(const BasisSet<R>& b, const Frame<R>& q, const Indices& map,
                 bool generator = false) {
    auto kind = b.requested();
    Index n = b.function_count(kind);
    Matrix<R> a(n, n);
    std::map<int, Matrix<R>> cache;
    for (Index j = 0; j < std::ssize(map); ++j) {
        int l = b.shells()[slot(j)].angular_momentum;
        if (!cache.contains(l))
            cache.emplace(l, shell_action(q, l, kind, generator));
        const auto& t = cache.at(l);
        Index row = b.first_function(map[slot(j)], kind), col = b.first_function(j, kind);
        for (Index x = 0; x < t.rows(); ++x)
            for (Index y = 0; y < t.columns(); ++y)
                a(row + x, col + y) = t(x, y);
    }
    return a;
}
// Multiply normalized M2 harmonics by the required radial powers. A
// common scalar per radial copy is immaterial, but never rescale rows.
template <RealScalar R> Matrix<R> radial(int l, int degree) {
    auto u = harmonic<R>(degree);
    for (int h = degree; h < l; h += 2) {
        Matrix<R> v(basis::cartesian_count(h + 2), u.columns());
        for (auto a : basis::cartesian_components(h))
            for (std::size_t axis = 0; axis < 3; ++axis) {
                auto b = a;
                b[axis] += 2;
                R scale =
                    basis::component_normalization<R>(a) / basis::component_normalization<R>(b);
                for (Index j = 0; j < u.columns(); ++j)
                    v(basis::cartesian_position(b), j) +=
                        scale * u(basis::cartesian_position(a), j);
            }
        u = std::move(v);
    }
    return u;
}
// SYM-EQ-008,108. One polynomial change of coordinates for all radial
// copies of a shell degree. Its dual and QR guard are local to this block.
template <RealScalar R> struct AxialBlock {
    Matrix<R> polys, dual;
    int degree, lowest;
    AxialBlock(const Frame<R>& axes, int l, FunctionKind kind)
        : polys(shell_action(axes, l, kind)), degree(l),
          lowest(kind == FunctionKind::cartesian ? l % 2 : l) {
        if (kind == FunctionKind::cartesian) {
            Matrix<R> basis_change(polys.rows(), polys.columns());
            Index col = 0;
            for (int h = l; h >= 0; h -= 2) {
                auto u = radial<R>(l, h);
                for (Index j = 0; j < u.columns(); ++j, ++col)
                    for (Index i = 0; i < u.rows(); ++i)
                        basis_change(i, col) = u(i, j);
            }
            polys = mm(polys, basis_change);
        }
        dual = solve(polys, eye<R>(polys.rows()));
    }
    void add_unit(Matrix<R>& unit, Index start, int m, int row) const {
        Index j = 0;
        for (int h = degree; h >= std::max(lowest, m); h -= 2) {
            Index source = j + h - m, target = source + 2 * m * row;
            for (Index v = 0; v < polys.rows(); ++v)
                for (Index u = 0; u < polys.rows(); ++u)
                    unit(start + u, start + v) += polys(u, target) * dual(source, v);
            j += 2 * h + 1;
        }
    }
};
} // namespace mahoqc::symmetry::detail
