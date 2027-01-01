#pragma once
#include "mahoqc/gausslet_scf/determinant.hpp"

#include <algorithm>
#include <utility>
#include <vector>

// Second derivatives of the closed-shell energy, for the probe. No part of the library.

namespace mahoqc::gausslet_scf::testing {

// x less its part in the space of the orthonormal columns of c.
template <RealScalar Real>
void remove_part(linalg::ConstMatrixView<Real> c, linalg::MatrixView<Real> x) {
    using linalg::Transpose;
    linalg::Matrix<Real> overlap(c.columns(), x.columns());
    linalg::multiply(Transpose::transpose, Transpose::none, Real(1), c, x, Real(0), overlap.view());
    linalg::multiply(Transpose::none, Transpose::none, Real(-1), c, std::as_const(overlap).view(),
                     Real(1), x);
}

// Spectral norm of the difference of the projectors on two spaces of the same dimension. It is
// that of (1 - P) c' for the projector P on the first.
template <RealScalar Real>
Real distance(linalg::ConstMatrixView<Real> c, const linalg::Matrix<Real>& other) {
    linalg::Matrix<Real> rest = other.clone();
    remove_part<Real>(c, rest.view());
    const Index n = rest.columns();
    linalg::Matrix<Real> square(n, n);
    linalg::Vector<Real> values(n);
    linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1),
                     std::as_const(rest).view(), std::as_const(rest).view(), Real(0),
                     square.view());
    linalg::symmetric_eigen(square.view(), values.view());
    return math::sqrt(math::max(values(n - 1), Real(0)));
}

// GRH-EQ-103 for orthonormal orbitals. One action has as many applications of h as there are
// orbitals, and n^2 + 1 of the interaction.
template <RealScalar Real, RealScalar Work> class SecondDerivative {
    using Matrix = linalg::Matrix<Real>;
    using Vector = linalg::Vector<Real>;
    using View = linalg::ConstMatrixView<Real>;

  public:
    SecondDerivative(const ProductFactors<Real, Work>& factors, View orbitals)
        : h_(factors), v_(factors), workspace_(factors.plan()), c_(orbitals),
          epsilon_(closed_shell_fock(factors, orbitals).epsilon), density_(c_.rows()) {
        for (Index a = 0; a < c_.columns(); ++a)
            for (Index b = 0; b <= a; ++b) {
                Vector charges(c_.rows()), &image = pairs_.emplace_back(c_.rows());
                gausslet_scf::detail::multiply<Real>(c_.column(a), c_.column(b), charges);
                v_.apply(charges, image, workspace_);
                for (Index i = 0; a == b && i < c_.rows(); ++i)
                    density_(i) += 2 * image(i);
            }
    }

    const Matrix& epsilon() const { return epsilon_; }

    void apply(View d, linalg::MatrixView<Real> out) {
        const Index n = c_.rows(), occupied = c_.columns();
        Vector charges(n), image(n);
        for (Index a = 0; a < occupied; ++a) {
            h_.apply(d.column(a), out.column(a), workspace_);
            for (Index i = 0; i < n; ++i)
                out(i, a) += density_(i) * d(i, a);
            for (Index b = 0; b < occupied; ++b) {
                const Vector& potential = pair(a, b);
                for (Index i = 0; i < n; ++i)
                    out(i, a) -= d(i, b) * Real(epsilon_(b, a) + potential(i));
            }
            for (Index i = 0; i < n; ++i)
                charges(i) += c_(i, a) * d(i, a);
        }
        v_.apply(charges, image, workspace_);
        for (Index a = 0; a < occupied; ++a)
            for (Index i = 0; i < n; ++i)
                out(i, a) += 4 * Real(c_(i, a) * image(i));
        // V (c_a o d_b) is in the exchange of d_b, and in the last term for a.
        for (Index a = 0; a < occupied; ++a)
            for (Index b = 0; b < occupied; ++b) {
                gausslet_scf::detail::multiply<Real>(c_.column(a), d.column(b), charges);
                v_.apply(charges, image, workspace_);
                for (Index i = 0; i < n; ++i) {
                    out(i, b) -= c_(i, a) * image(i);
                    out(i, a) -= c_(i, b) * image(i);
                }
            }
        remove_part<Real>(c_, out);
    }

  private:
    const Vector& pair(Index a, Index b) const {
        const Index most = std::max(a, b), least = std::min(a, b);
        return pairs_[static_cast<std::size_t>(most * (most + 1) / 2 + least)];
    }

    gausslet_product::OneBody<Real, Work> h_;
    gausslet_product::Interaction<Real, Work> v_;
    Workspace<Real> workspace_;
    View c_;
    Matrix epsilon_;
    Vector density_; // potential of all electrons
    std::vector<Vector> pairs_;
};

template <RealScalar Real> struct Curvature {
    Real value, residual;
    Index steps;
    linalg::Matrix<Real> vector; // normalized, orthogonal to the orbitals
};

// The lowest eigenvalue from one start, approached from above in a growing space.
template <RealScalar Real, RealScalar Work>
Curvature<Real> lowest_curvature(const ProductFactors<Real, Work>& factors,
                                 linalg::ConstMatrixView<Real> orbitals, linalg::Matrix<Real> next,
                                 Index limit, const Real& tolerance) {
    using linalg::Transpose;
    using View = linalg::ConstMatrixView<Real>;
    const Index n = orbitals.rows(), occupied = orbitals.columns(), size = n * occupied;
    SecondDerivative<Real, Work> second(factors, orbitals);
    const gausslet_product::KineticInverse<Real, Work> inverse(factors);
    Workspace<Real> workspace(factors.plan());
    linalg::Matrix<Real> basis(size, limit), images(size, limit);
    const auto shaped = [&](linalg::Matrix<Real>& x, Index k) -> linalg::MatrixView<Real> {
        return linalg::MatrixView<Real>(x.data() + k * size, n, occupied, n);
    };
    Curvature<Real> result{Real(0), Real(0), 0, linalg::Matrix<Real>(n, occupied)};
    for (Index m = 0; m < limit;) {
        const linalg::MatrixView<Real> x = shaped(basis, m);
        for (Index a = 0; a < occupied; ++a)
            for (Index i = 0; i < n; ++i)
                x(i, a) = next(i, a);
        for (int pass = 0; pass < 3; ++pass) {
            remove_part<Real>(orbitals, x);
            const linalg::MatrixView<Real> column = basis.block(0, m, size, 1);
            if (m > 0)
                remove_part<Real>(std::as_const(basis).block(0, 0, size, m), column);
            const Real norm = gausslet_scf::detail::norm<Real>(column);
            for (Index i = 0; i < size; ++i)
                column(i, 0) /= norm;
        }
        second.apply(x, shaped(images, m));
        ++m;
        linalg::Matrix<Real> small(m, m), r(n, occupied);
        linalg::Vector<Real> values(m);
        linalg::multiply(Transpose::transpose, Transpose::none, Real(1),
                         std::as_const(basis).block(0, 0, size, m),
                         std::as_const(images).block(0, 0, size, m), Real(0), small.view());
        linalg::symmetric_eigen(small.view(), values.view());
        const auto combine = [&](const linalg::Matrix<Real>& all, linalg::Matrix<Real>& y) {
            linalg::multiply(Transpose::none, Transpose::none, Real(1), all.block(0, 0, size, m),
                             std::as_const(small).block(0, 0, m, 1), Real(0),
                             linalg::MatrixView<Real>(y.data(), size, 1, size));
        };
        combine(basis, result.vector);
        combine(images, r);
        for (Index a = 0; a < occupied; ++a)
            for (Index i = 0; i < n; ++i)
                r(i, a) -= values(0) * result.vector(i, a);
        result.value = values(0);
        result.residual = gausslet_scf::detail::norm<Real>(r);
        result.steps = m;
        if (result.residual <= tolerance)
            break;
        for (Index a = 0; a < occupied; ++a)
            inverse.apply(math::max(Real(-second.epsilon()(a, a)), Real(Real(1) / 8)),
                          View(r).column(a), next.column(a), workspace);
    }
    return result;
}

} // namespace mahoqc::gausslet_scf::testing
