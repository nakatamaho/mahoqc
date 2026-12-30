#pragma once
#include "mahoqc/gausslet_cc/whole_residual.hpp"

#include <utility>
#include <vector>

// The energy of the singles outside of the active space, GCL-EQ-007, by conjugate gradients,
// docs/design/gausslet-cc.md#singles. Energies in hartree.

namespace mahoqc::gausslet_cc {

inline constexpr Index most_singles_iterations = 500;

// Of one occupied orbital. Norms are relative to that of the right-hand side in the empty space.
template <RealScalar Real> struct SinglesSolution {
    Index iterations;
    Real residual, residual_limit; // formed anew from the solution
    Real
        first_order; // |d . r| and |d| times the rounding of an action, for the error of the energy
};

template <RealScalar Real> struct SinglesEnergy {
    Real energy;
    // E + 2 sum rho_i . d_i = -2 sum (d_i . r_i + r_i . [Pi (F - e_i) Pi]^-1 r_i) for the solutions
    // d_i with the residuals r_i. The magnitudes of both terms, the second one with the lowest
    // active level, and the roundings of an action, of the projection and of the product. An
    // estimate and no bound: a level of the whole space can lie below the lowest active one.
    Real error;
    std::vector<SinglesSolution<Real>> orbitals;
};

namespace detail {

template <RealScalar Real, RealScalar Work> class SinglesSolver {
    using Matrix = linalg::Matrix<Real>;
    using Vector = linalg::Vector<Real>;

  public:
    explicit SinglesSolver(const Reference<Real, Work>& reference)
        : reference_(&reference), fock_(reference), inverse_(reference.factors()),
          workspace_(reference.factors().plan()) {
        // The rounding of phi, which every action has.
        const auto& c = reference.orbitals();
        Vector density(c.rows());
        for (Index a = 0; a < c.columns(); ++a)
            for (Index k = 0; k < c.rows(); ++k)
                density(k) += 2 * c(k, a) * c(k, a);
        field_ = gausslet_product::interaction_rounding(reference.factors(),
                                                        std::as_const(density).view(), workspace_);
    }

    // d with Pi (F - e_i) Pi d = r for a projected r of the norm one.
    SinglesSolution<Real> solve(const Matrix& right, const Real& level, Index most, Matrix& d) {
        const Index n = right.rows();
        const Real goal = math::sqrt(scalar_traits<Real>::epsilon());
        const auto kind = ErrorKind::numerical_failure;
        Matrix r = right.clone(), p(n, 1), w(n, 1), image(n, 1);
        d = Matrix(n, 1);
        Real before(0);
        for (Index iteration = 1;; ++iteration) {
            require(iteration <= most, kind, "Singles outside do not converge");
            // (T + s_0)^-1 with the s_0 of the doubles.
            inverse_.apply(Real(1) / 2, std::as_const(r).column(0), w.column(0), workspace_);
            gausslet_mp2::detail::project(*reference_, w);
            const Real now = product(r, w);
            require(gausslet_product::detail::positive(now), kind,
                    "Preconditioner of the singles outside is not positive");
            const Real turn = iteration == 1 ? Real(0) : Real(now / before);
            for (Index k = 0; k < n; ++k)
                p(k, 0) = w(k, 0) + turn * p(k, 0);
            act(p, level, image);
            const Real curvature = product(p, image);
            require(math::is_finite(curvature), kind, "Singles outside are not finite");
            require(curvature > 0, kind,
                    "Energy of the singles outside has no minimum: an empty level is below an "
                    "occupied one");
            const Real length = now / curvature;
            for (Index k = 0; k < n; ++k) {
                d(k, 0) += length * p(k, 0);
                r(k, 0) -= length * image(k, 0);
            }
            before = now;
            const Real left = gausslet_scf::detail::norm<Real>(std::as_const(r).view());
            require(math::is_finite(left), kind, "Singles outside are not finite");
            if (left > goal)
                continue;
            return verified(right, level, iteration, d);
        }
    }

    // The residual formed anew from the solution. A larger one than the iteration left is refused.
    SinglesSolution<Real> verified(const Matrix& right, const Real& level, Index iterations,
                                   const Matrix& d) {
        const Index n = right.rows();
        Matrix r(n, 1);
        act(d, level, r);
        for (Index k = 0; k < n; ++k)
            r(k, 0) = right(k, 0) - r(k, 0);
        const Real action = rounding(d, level);
        const SinglesSolution<Real> result{
            iterations, gausslet_scf::detail::norm<Real>(std::as_const(r).view()),
            Real(2 * math::sqrt(scalar_traits<Real>::epsilon()) + action),
            Real(math::abs(product(d, r)) +
                 gausslet_scf::detail::norm<Real>(std::as_const(d).view()) * action)};
        require(result.residual <= result.residual_limit, ErrorKind::numerical_failure,
                "Residual of the singles outside is not that of the iteration");
        return result;
    }

    static Real product(const Matrix& x, const Matrix& y) {
        return gausslet_scf::detail::dot<Real>(x.column(0), y.column(0));
    }

  private:
    // out = Pi (F - level) x.
    void act(const Matrix& x, const Real& level, Matrix& out) {
        fock_.apply(x.column(0), out.column(0), workspace_);
        for (Index k = 0; k < x.rows(); ++k)
            out(k, 0) -= level * x(k, 0);
        gausslet_mp2::detail::project(*reference_, out);
    }

    // Norm of the rounding of one such action by the bounds of G2, without that of the projection,
    // which is far smaller.
    Real rounding(const Matrix& x, const Real& level) {
        const auto& factors = reference_->factors();
        const auto& c = reference_->orbitals();
        const Index n = x.rows();
        linalg::Matrix<Work> sum(n, 1);
        const Work unit = math::from_integer<Work>(2 * c.columns() + 8) *
                          math::convert<Work>(Real(scalar_traits<Real>::epsilon() / 2));
        const auto size = [](const Real& v) -> Work { return math::convert<Work>(math::abs(v)); };
        {
            const linalg::Vector<Work> one =
                gausslet_product::one_body_rounding(factors, x.column(0), workspace_);
            for (Index k = 0; k < n; ++k)
                sum(k, 0) = one(k) + field_(k) * size(x(k, 0)) +
                            unit * Work(size(Real(reference_->potential()(k) * x(k, 0))) +
                                        size(Real(level * x(k, 0))));
        }
        Vector charges(n);
        for (Index a = 0; a < c.columns(); ++a) {
            gausslet_scf::detail::multiply<Real>(c.column(a), x.column(0), charges);
            const linalg::Vector<Work> one = gausslet_product::interaction_rounding(
                factors, std::as_const(charges).view(), workspace_);
            for (Index k = 0; k < n; ++k)
                sum(k, 0) += one(k) * size(c(k, a));
        }
        return math::convert<Real>(
            Work(2 * gausslet_scf::detail::norm<Work>(std::as_const(sum).view())));
    }

    const Reference<Real, Work>* reference_;
    FockAction<Real, Work> fock_;
    gausslet_product::KineticInverse<Real, Work> inverse_;
    gausslet_product::Workspace<Real> workspace_;
    linalg::Vector<Work> field_;
};

} // namespace detail

// -2 sum_i rho_i . [Pi (F - e_i) Pi]^-1 rho_i for the columns of `right`, one for each occupied
// orbital; their parts in the occupied space are removed. What the removal leaves of a column in
// the occupied space is rounding: it gives no energy and counts as a residual that is left.
// `lowest` is the lowest active level, for the estimate of the error. A failure gives no energy:
// numerical_failure.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
SinglesEnergy<Real> singles_outside(const Reference<Real, Work>& reference,
                                    linalg::ConstMatrixView<Real> right, const Real& lowest,
                                    Index iterations = most_singles_iterations) {
    using Matrix = linalg::Matrix<Real>;
    const Index n = reference.functions(), occupied = reference.occupied();
    detail::require(reference.frozen() == 0 && right.rows() == n && right.columns() == occupied &&
                        iterations > 0 && iterations <= most_singles_iterations,
                    ErrorKind::invalid_input,
                    "Residual of the singles of another reference, or number of iterations");
    detail::require(math::is_finite(lowest) && lowest > reference.levels()(occupied - 1),
                    ErrorKind::invalid_input,
                    "Lowest active level is not finite and above the occupied ones");
    detail::SinglesSolver<Real, Work> solver(reference);
    SinglesEnergy<Real> result{Real(0), Real(0), {}};
    Real unsolved(0); // the part of the error that another iteration would lower
    // Rounding of a projection, from sums of n terms.
    const Real unit = math::convert<Real>(math::from_integer<Work>((n + 8) * occupied)) *
                      Real(scalar_traits<Real>::epsilon() / 2);
    for (Index i = 0; i < occupied; ++i) {
        Matrix rho(n, 1), d;
        for (Index k = 0; k < n; ++k)
            rho(k, 0) = right(k, i);
        const Real given = gausslet_scf::detail::norm<Real>(std::as_const(rho).view());
        // Twice: the first one leaves its rounding, relative to `given`, in the occupied space.
        gausslet_mp2::detail::project(reference, rho);
        gausslet_mp2::detail::project(reference, rho);
        const Real norm = gausslet_scf::detail::norm<Real>(std::as_const(rho).view());
        detail::require(math::is_finite(given) && math::is_finite(norm),
                        ErrorKind::numerical_failure, "Residual of the singles is not finite");
        const Real& level = reference.levels()(i);
        if (norm <= unit * given) {
            const Real whole(norm > 0 ? 1 : 0);
            result.orbitals.push_back({0, whole, whole, Real(0)});
            unsolved += 2 * norm * Real(norm / Real(lowest - level));
            continue;
        }
        for (Index k = 0; k < n; ++k)
            rho(k, 0) /= norm;
        result.orbitals.push_back(solver.solve(rho, level, iterations, d));
        const Real left = norm * result.orbitals.back().residual;
        result.energy -= 2 * norm * Real(norm * solver.product(rho, d));
        unsolved += 2 * left * Real(left / Real(lowest - level));
        // To first order rho stands on both sides of the inverse.
        const Real rounded = unit * Real(2 * given + norm);
        result.error += 2 * norm * Real(norm * result.orbitals.back().first_order);
        result.error +=
            2 * norm * Real(rounded * gausslet_scf::detail::norm<Real>(std::as_const(d).view()));
    }
    detail::require(math::is_finite(result.energy), ErrorKind::numerical_failure,
                    "Energy of the singles outside is not finite");
    result.error += unsolved;
    // The rounding depends on the type alone and is only stated, as for the other energies.
    detail::require(1000000 * unsolved <= 1 && math::is_finite(result.error),
                    ErrorKind::numerical_failure, "Energy of the singles outside is not accurate");
    return result;
}

} // namespace mahoqc::gausslet_cc
