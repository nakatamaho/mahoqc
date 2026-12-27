#include "mahoqc/linalg/symmetric_solver.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/linalg/detail/checks.hpp"
#include "mahoqc/linalg/detail/solver_outcome.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <cstddef>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>

namespace mahoqc::linalg {
namespace {

template <typename... Reals> bool all_finite(const Reals&... values) {
    return (math::is_finite(values) && ...);
}

// max |v|. Empty if an element is not finite: a maximum alone can hide a NaN.
template <RealScalar Real> std::optional<Real> largest_magnitude(ConstVectorView<Real> v) {
    Real largest(0);
    for (Index i = 0; i < v.size(); ++i) {
        if (!math::is_finite(v(i))) {
            return std::nullopt;
        }
        largest = math::max(largest, Real(math::abs(v(i))));
    }
    return largest;
}

template <RealScalar Real> Real dot(const Vector<Real>& u, const Vector<Real>& v) {
    Real sum(0);
    for (Index i = 0; i < u.size(); ++i) {
        sum += u(i) * v(i);
    }
    return sum;
}

// An empty std::optional stands for invalid arithmetic everywhere here.
template <RealScalar Real> class Solver {
  public:
    Solver(const SymmetricSystem<Real>& system, ConstVectorView<Real> y,
           const SymmetricSolverOptions<Real>& options)
        : system_(system), y_(y), options_(options), n_(y.size()), r_(n_), image_(n_), p_(n_),
          p_old_(n_), p_next_(n_), q_(n_), q_next_(n_), d_(n_), d_old_(n_) {
        result_.solution = Vector<Real>(n_);
    }

    SymmetricSolution<Real> run() {
        std::optional<Real> s = largest_magnitude(y_), before; // no `before`: infinite
        for (Index i = 0; i < n_; ++i) {
            r_(i) = y_(i);
        }
        while (true) {
            if (s) {
                result_.residual = *s;
            }
            const std::optional<SolverOutcome> outcome =
                detail::solver_outcome(s.has_value(), s && *s <= options_.threshold, at_limit(),
                                       s && before && detail::more_than_half<Real>(*s, *before));
            if (outcome) {
                result_.outcome = *outcome;
                return std::move(result_);
            }
            before = s;
            s = cycle();
        }
    }

  private:
    bool at_limit() const { return result_.iterations == options_.max_iterations; }

    // For v != 0: p = v / beta, q = M^-1 p and beta = (v^T M^-1 v)^(1/2), without a square of
    // v itself. For v = 0 the result is zero, p and q stay, and M^-1 is not applied.
    std::optional<Real> normalize(const Vector<Real>& v, Vector<Real>& p, Vector<Real>& q) {
        const std::optional<Real> largest = largest_magnitude<Real>(v);
        if (!largest || *largest == Real(0)) {
            return largest;
        }
        for (Index i = 0; i < n_; ++i) {
            p(i) = v(i) / *largest;
        }
        if (system_.precondition) {
            system_.precondition(p, q);
        } else {
            for (Index i = 0; i < n_; ++i) {
                q(i) = p(i);
            }
        }
        if (!largest_magnitude<Real>(q)) {
            return std::nullopt;
        }
        const Real square = dot(p, q);
        if (!math::is_finite(square) || square <= Real(0)) {
            return std::nullopt;
        }
        const Real root = math::sqrt(square);
        const Real beta = *largest * root;
        for (Index i = 0; i < n_; ++i) {
            p(i) /= root;
            q(i) /= root;
        }
        if (!math::is_finite(beta) || !largest_magnitude<Real>(q)) {
            return std::nullopt;
        }
        return beta;
    }

    // One cycle from z with r = y - A z. Returns the recomputed residual.
    std::optional<Real> cycle() {
        ++result_.cycles;
        return steps() && observe() ? recompute() : std::nullopt;
    }

    // Implements MNR-EQ-001 to MNR-EQ-004.
    bool steps() {
        alphas_.clear();
        betas_.clear();
        const std::optional<Real> first = normalize(r_, p_, q_);
        if (!first || *first == Real(0)) {
            return false; // zero: r != 0, but its norm is below the range
        }
        for (Index i = 0; i < n_; ++i) {
            p_old_(i) = d_(i) = d_old_(i) = Real(0);
        }
        Real phi = *first, beta(0), scale(0), c(-1), s(0), c_old(0), s_old(0);
        for (Index k = 1;; ++k) {
            ++result_.iterations;
            system_.apply(q_, image_);
            const Real alpha = dot(q_, image_);
            if (!largest_magnitude<Real>(image_) || !math::is_finite(alpha)) {
                return false;
            }
            for (Index i = 0; i < n_; ++i) {
                image_(i) = image_(i) - alpha * p_(i) - beta * p_old_(i);
            }
            const std::optional<Real> next = normalize(image_, p_next_, q_next_);
            if (!next) {
                return false;
            }
            alphas_.push_back(alpha);
            betas_.push_back(*next);
            // The numerical zero. beta_1 has the units of y and is not in it.
            scale = math::max(scale, math::max(Real(math::abs(alpha)), *next));
            const Real cut = policy(k) * scale;
            const Real epsilon = s_old * beta;
            const Real delta = s * alpha - c * c_old * beta;
            const Real bar = -(c * alpha) - s * c_old * beta;
            if (!all_finite(cut, epsilon, delta, bar)) {
                return false;
            }
            const bool closed = *next <= cut;
            const Real size = math::abs(bar);
            if (closed && size <= cut) {
                return true; // the step is left out
            }
            c_old = c;
            s_old = s;
            Real gamma = size;
            if (closed) {
                c = bar < Real(0) ? Real(-1) : Real(1);
                s = Real(0);
            } else {
                const Real larger = math::max(size, *next);
                const Real x = bar / larger, y = *next / larger;
                gamma = larger * math::sqrt(Real(x * x + y * y));
                c = bar / gamma;
                s = *next / gamma;
            }
            const Real weight = phi * c;
            phi *= s;
            if (!all_finite(gamma, c, s, phi)) {
                return false;
            }
            const Real square = s * s, back = phi * c;
            for (Index i = 0; i < n_; ++i) {
                d_old_(i) = (q_(i) - delta * d_(i) - epsilon * d_old_(i)) / gamma;
                result_.solution(i) += weight * d_old_(i);
                // In a closed space p_next is not used.
                r_(i) = closed ? Real(0) : Real(square * r_(i) - back * p_next_(i));
            }
            std::swap(d_, d_old_);
            const std::optional<Real> estimate = largest_magnitude<Real>(r_);
            if (!estimate || !largest_magnitude<Real>(d_) ||
                !largest_magnitude<Real>(result_.solution)) {
                return false;
            }
            if (closed || *estimate <= options_.threshold || at_limit()) {
                return true;
            }
            // p_old <- p <- p_next, whose storage is free.
            std::swap(p_old_, p_);
            std::swap(p_, p_next_);
            std::swap(q_, q_next_);
            beta = *next;
        }
    }

    // The two observations at the end of a cycle, from the Ritz values (MNR-EQ-005).
    bool observe() {
        const Index k = static_cast<Index>(alphas_.size());
        Matrix<Real> t(k, k);
        Vector<Real> theta(k);
        for (Index i = 0; i < k; ++i) {
            t(i, i) = alphas_[static_cast<std::size_t>(i)];
            if (i + 1 < k) {
                t(i + 1, i) = betas_[static_cast<std::size_t>(i)];
            }
        }
        try {
            symmetric_eigen(t, theta);
        } catch (const Error& error) {
            if (error.kind() != ErrorKind::numerical_failure) {
                throw;
            }
            return false;
        }
        const std::optional<Real> largest = largest_magnitude<Real>(theta);
        if (!largest) {
            return false;
        }
        const Real gate = math::max(Real(policy(k) * *largest), options_.resolution);
        if (!math::is_finite(gate)) {
            return false;
        }
        for (Index j = 0; j < k; ++j) {
            const Real component = math::abs(t(k - 1, j));
            const Real bound = betas_.back() * component;
            if (!all_finite(component, bound)) {
                return false;
            }
            result_.negative_curvature |= theta(j) < Real(-gate);
            result_.near_singular |= math::abs(theta(j)) <= gate && bound <= gate;
        }
        return true;
    }

    // r = y - A z and its largest element, with one product.
    std::optional<Real> recompute() {
        ++result_.residual_checks;
        system_.apply(result_.solution, image_);
        for (Index i = 0; i < n_; ++i) {
            r_(i) = y_(i) - image_(i);
        }
        result_.largest_element = largest_magnitude<Real>(result_.solution).value();
        return largest_magnitude<Real>(r_);
    }

    // 64 e k, the relative size of a numerical zero after k steps.
    static Real policy(Index k) {
        return Real(64) * scalar_traits<Real>::epsilon() * math::from_integer<Real>(k);
    }

    const SymmetricSystem<Real>& system_;
    ConstVectorView<Real> y_;
    const SymmetricSolverOptions<Real>& options_;
    Index n_;
    SymmetricSolution<Real> result_;
    Vector<Real> r_, image_, p_, p_old_, p_next_, q_, q_next_, d_, d_old_;
    std::vector<Real> alphas_, betas_; // alpha_1, ..., alpha_k and beta_2, ..., beta_{k+1}
};

} // namespace

template <RealScalar Real>
SymmetricSolution<Real> solve_symmetric(const SymmetricSystem<Real>& system,
                                        ConstVectorView<Real> y,
                                        const SymmetricSolverOptions<Real>& options) {
    if (!system.apply) {
        detail::fail("linalg: solve_symmetric: no product is given");
    }
    if (y.increment() != 1) {
        detail::fail("linalg: solve_symmetric: the right-hand side must have increment 1");
    }
    if (!math::is_finite(options.threshold) || options.threshold <= Real(0)) {
        detail::fail("linalg: solve_symmetric: the threshold must be finite and positive");
    }
    if (!math::is_finite(options.resolution) || options.resolution < Real(0)) {
        detail::fail("linalg: solve_symmetric: the resolution must be finite and not negative");
    }
    if (options.max_iterations < 1) {
        detail::fail("linalg: solve_symmetric: max_iterations must be at least 1");
    }
    return Solver<Real>(system, y, options).run();
}

#define MAHOQC_INSTANTIATE_SYMMETRIC_SOLVER(Real)                                                  \
    template SymmetricSolution<Real> solve_symmetric<Real>(                                        \
        const SymmetricSystem<Real>&, ConstVectorView<Real>, const SymmetricSolverOptions<Real>&);
MAHOQC_INSTANTIATE_SYMMETRIC_SOLVER(std::type_identity_t<Binary32>)
MAHOQC_INSTANTIATE_SYMMETRIC_SOLVER(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_SYMMETRIC_SOLVER(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_SYMMETRIC_SOLVER(std::type_identity_t<MultiPrecision>)
#endif
#undef MAHOQC_INSTANTIATE_SYMMETRIC_SOLVER

} // namespace mahoqc::linalg
