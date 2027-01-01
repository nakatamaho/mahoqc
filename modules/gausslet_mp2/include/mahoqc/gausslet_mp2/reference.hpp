#pragma once
#include "mahoqc/gausslet_scf/errors.hpp"

#include <utility>

// The closed-shell determinant on which the second-order energy rests, docs/design/gausslet-mp2.md.
// Energies in hartree.

namespace mahoqc::gausslet_mp2 {

using gausslet::Preparation;
using gausslet_product::ProductFactors;
using gausslet_product::Workspace;

namespace detail {

using gausslet_product::detail::require;

// 2^10 eps, eps the unit roundoff: the limit of G3 for orthonormality,
// docs/design/gausslet-rhf.md#orthonormality.
template <RealScalar Real, RealScalar Work> Work orthonormality_limit() {
    return math::convert<Work>(Real(512 * scalar_traits<Real>::epsilon()));
}

template <RealScalar Real>
linalg::Matrix<Real> product(linalg::ConstMatrixView<Real> x, linalg::ConstMatrixView<Real> u) {
    linalg::Matrix<Real> result(x.rows(), u.columns());
    linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(1), x, u, Real(0),
                     result.view());
    return result;
}

// x^T y.
template <RealScalar Real>
linalg::Matrix<Real> overlap(linalg::ConstMatrixView<Real> x, linalg::ConstMatrixView<Real> y) {
    linalg::Matrix<Real> result(x.columns(), y.columns());
    linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1), x, y, Real(0),
                     result.view());
    return result;
}

// The symmetric part of a square matrix in its place.
template <RealScalar Real> void symmetrize(linalg::Matrix<Real>& x) {
    for (Index b = 0; b < x.columns(); ++b)
        for (Index a = 0; a < b; ++a) {
            const Real mean = x(a, b) / 2 + x(b, a) / 2;
            x(a, b) = x(b, a) = mean;
        }
}

} // namespace detail

// Canonical occupied orbitals: the given ones, rotated so that the symmetric part of c_a . F c_b is
// diagonal, with ascending levels; and the potential V n of all electrons. A view on the factors,
// which must live longer; all else it owns. The lowest `frozen` orbitals have no excitations, but
// stay in every projector and in F.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
class Reference {
  public:
    // The orbitals are refused if they are not orthonormal, or if the norm of their residual,
    // GRH-EQ-005, is above the limit. n (n + 1) / 2 + 1 applications of the interaction and n of h
    // for n orbitals.
    Reference(const ProductFactors<Real, Work>& factors, linalg::ConstMatrixView<Real> orbitals,
              Index frozen, const Real& residual_limit)
        : factors_(&factors), frozen_(frozen) {
        rotation_ = fock_matrix(orbitals, residual_limit);
        levels_ = linalg::Vector<Real>(orbitals.columns());
        linalg::symmetric_eigen(rotation_.view(), levels_.view());
        finish(orbitals);
    }
    // The same with the rotation of an earlier run, so that arrays of that run still belong to
    // the orbitals: another diagonalization could change a sign or turn degenerate orbitals. It is
    // refused if it is not orthogonal, or if the matrix is not diagonal in it with ascending
    // levels, to a quarter of the gap that `check_gaps` allows for these levels.
    Reference(const ProductFactors<Real, Work>& factors, linalg::ConstMatrixView<Real> orbitals,
              Index frozen, const Real& residual_limit, linalg::ConstMatrixView<Real> rotation)
        : factors_(&factors), frozen_(frozen) {
        using detail::require;
        const Index n = orbitals.columns();
        require(rotation.rows() == n && rotation.columns() == n, ErrorKind::invalid_input,
                "Rotation of other occupied orbitals");
        const linalg::Matrix<Real> given = fock_matrix(orbitals, residual_limit);
        const auto kind = ErrorKind::numerical_failure;
        require(gausslet_scf::orthonormality_defect<Work>(rotation) <=
                    detail::orthonormality_limit<Real, Work>(),
                kind, "Rotation of the occupied orbitals is not orthogonal");
        rotation_ = linalg::Matrix<Real>(n, n);
        for (Index b = 0; b < n; ++b)
            for (Index a = 0; a < n; ++a)
                rotation_(a, b) = rotation(a, b);
        const linalg::Matrix<Real> image = detail::product<Real>(given.view(), rotation);
        const linalg::Matrix<Real> f = detail::overlap<Real>(rotation, image.view());
        levels_ = linalg::Vector<Real>(n);
        Real scale(1);
        for (Index a = 0; a < n; ++a) {
            levels_(a) = f(a, a);
            scale = math::max(scale, math::abs(levels_(a)));
        }
        const Real limit =
            math::max(Real(2 * math::sqrt(scalar_traits<Real>::epsilon()) * scale), residual_);
        for (Index b = 0; b < n; ++b)
            for (Index a = 0; a < b; ++a) {
                require(math::abs(f(a, b)) <= limit && math::abs(f(b, a)) <= limit, kind,
                        "Fock matrix of the occupied orbitals is not diagonal in the given "
                        "rotation");
                require(Real(levels_(a) - levels_(b)) <= limit, kind,
                        "Given occupied orbitals are not in the order of their levels");
            }
        finish(orbitals);
    }
    Reference(const ProductFactors<Real, Work>&&, linalg::ConstMatrixView<Real>, Index,
              const Real&) = delete;
    Reference(const ProductFactors<Real, Work>&&, linalg::ConstMatrixView<Real>, Index, const Real&,
              linalg::ConstMatrixView<Real>) = delete;

    const ProductFactors<Real, Work>& factors() const { return *factors_; }
    Index functions() const { return orbitals_.rows(); }
    Index occupied() const { return orbitals_.columns(); }
    Index frozen() const { return frozen_; }
    Index active() const { return occupied() - frozen_; }
    const linalg::Matrix<Real>& orbitals() const& { return orbitals_; }
    void orbitals() const&& = delete;
    const linalg::Vector<Real>& levels() const& { return levels_; }
    void levels() const&& = delete;
    // orbitals = given orbitals times rotation.
    const linalg::Matrix<Real>& rotation() const& { return rotation_; }
    void rotation() const&& = delete;
    const linalg::Vector<Real>& potential() const& { return potential_; }
    void potential() const&& = delete;
    const Real& residual() const { return residual_; }

  private:
    // The symmetric part of c_a . F c_b, with the tests of the orbitals.
    linalg::Matrix<Real> fock_matrix(linalg::ConstMatrixView<Real> orbitals,
                                     const Real& residual_limit) {
        using detail::require;
        const auto kind = ErrorKind::invalid_input;
        require(factors_->has_interaction(), kind, "Factors have no interaction");
        require(frozen_ >= 0, kind, "Negative number of frozen orbitals");
        require(orbitals.columns() == 0 || frozen_ < orbitals.columns(), kind,
                "All occupied orbitals are frozen");
        require(gausslet_product::detail::positive(residual_limit), kind,
                "Invalid limit of the residual");
        check(orbitals);
        linalg::Matrix<Real> result;
        {
            const gausslet_scf::ClosedShellFock<Real> fock =
                gausslet_scf::closed_shell_fock(*factors_, orbitals);
            residual_ = gausslet_scf::occupied_residual<Real>(orbitals, fock).norm;
            require(residual_ <= residual_limit, ErrorKind::numerical_failure,
                    "Residual of the occupied orbitals above the limit");
            result = fock.epsilon.clone();
        }
        detail::symmetrize(result);
        return result;
    }
    // The rotated orbitals and their potential.
    void finish(linalg::ConstMatrixView<Real> orbitals) {
        orbitals_ = detail::product<Real>(orbitals, std::as_const(rotation_).view());
        check(std::as_const(orbitals_).view());

        const Index n = orbitals.rows();
        linalg::Vector<Real> density(n);
        for (Index a = 0; a < orbitals.columns(); ++a)
            for (Index i = 0; i < n; ++i)
                density(i) += 2 * orbitals_(i, a) * orbitals_(i, a);
        potential_ = linalg::Vector<Real>(n);
        Workspace<Real> workspace(factors_->plan());
        gausslet_product::Interaction<Real, Work>(*factors_).apply(density, potential_, workspace);
    }
    static void check(linalg::ConstMatrixView<Real> orbitals) {
        detail::require(gausslet_scf::orthonormality_defect<Work>(orbitals) <=
                            detail::orthonormality_limit<Real, Work>(),
                        ErrorKind::numerical_failure, "Occupied orbitals are not orthonormal");
    }

    const ProductFactors<Real, Work>* factors_;
    Index frozen_;
    Real residual_{0};
    linalg::Matrix<Real> orbitals_, rotation_;
    linalg::Vector<Real> levels_, potential_;
};

} // namespace mahoqc::gausslet_mp2
