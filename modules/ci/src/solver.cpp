#include "mahoqc/ci/solver.hpp"

#include "angular.hpp"
#include "cluster.hpp"
#include "dispatch.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "shifted.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <type_traits>

namespace mahoqc::ci {
namespace {
using namespace linalg;

template <RealScalar R> std::vector<Index> ranked(const Vector<R>& values) {
    std::vector<Index> order(static_cast<std::size_t>(values.size()));
    std::iota(order.begin(), order.end(), Index{0});
    std::sort(order.begin(), order.end(), [&](Index i, Index j) {
        return values(i) == values(j) ? i < j : values(i) < values(j);
    });
    return order;
}

template <RealScalar R> Index spin_of(const CiSpace& space, const R& s, const R& tolerance) {
    const Index ms = space.twice_projection();
    for (Index t = ms < 0 ? -ms : ms; t <= space.max_open_shells(); t += 2) {
        if (accepts_spin(s, t, tolerance))
            return t;
    }
    throw Error(ErrorKind::numerical_failure, "ci: unresolved spin squared " + format_decimal(s));
}

// The scale is that of the operator itself: restore the diagonal shift.
template <RealScalar R> void check_symmetric(const Matrix<R>& h, const R& shift) {
    R scale(1), defect(0);
    for (Index j = 0; j < h.columns(); ++j) {
        scale = math::max(scale, math::abs<R>(h(j, j) + shift));
        for (Index i = j + 1; i < h.rows(); ++i) {
            scale = math::max(scale, math::abs(h(i, j)));
            scale = math::max(scale, math::abs(h(j, i)));
            defect = math::max(defect, math::abs<R>(h(i, j) - h(j, i)));
        }
    }
    const R q = math::from_integer<R>(h.rows()) * scalar_traits<R>::epsilon();
    if (q >= 1 || 32 * q / (1 - q) >= R(1) / 4 || defect / scale > 32 * q / (1 - q))
        throw Error(ErrorKind::numerical_failure, "ci: dense symmetry defect " +
                                                      format_decimal(defect) + " at dimension " +
                                                      std::to_string(h.rows()));
}

template <RealScalar R, typename Apply>
void restrict_operator(ConstMatrixView<R> x, MatrixView<R> projected, Apply apply) {
    Vector<R> image(x.rows());
    for (Index j = 0; j < x.columns(); ++j) {
        apply(x.column(j), image.view());
        for (Index k = j; k < x.columns(); ++k) {
            R dot(0);
            for (Index i = 0; i < x.rows(); ++i)
                dot += x(i, k) * image(i);
            projected(k, j) = dot;
        }
    }
}

// Stable insertion in energy order, in place.
template <RealScalar R>
void order_roots(VectorView<R> energies, VectorView<R> residuals, MatrixView<R> x) {
    for (Index i = 1; i < energies.size(); ++i) {
        for (Index j = i; j > 0 && energies(j) < energies(j - 1); --j) {
            std::swap(energies(j), energies(j - 1));
            std::swap(residuals(j), residuals(j - 1));
            for (Index p = 0; p < x.rows(); ++p)
                std::swap(x(p, j), x(p, j - 1));
        }
    }
}

// Lowest spin-averaged diagonal element, the shift of both solvers.
template <RealScalar R>
R lowest_diagonal(const CiSpace& space, const Replacements& tables,
                  const ActiveHamiltonian<R>& ham) {
    const auto diagonal = spin_averaged_diagonal(space, tables, ham);
    return *std::min_element(diagonal.data(), diagonal.data() + diagonal.size());
}

// Work on H - shift throughout; restore the shift only in scales and results.
template <RealScalar R>
Eigenpairs<R> dense(const CiSpace& space, const Replacements& tables,
                    const ActiveHamiltonian<R>& ham, Index roots, Index states, const R& tolerance,
                    R& shift, R& cluster, BlockCoverage<R>& coverage) {
    const Index n = space.dimension();
    if (n > std::numeric_limits<Index>::max() / n)
        throw Error(ErrorKind::unsupported, "ci: dense size overflow");
    shift = lowest_diagonal(space, tables, ham);
    Index calls = 0;
    const auto apply = [&](ConstVectorView<R> x, VectorView<R> y) {
        detail::apply_shifted<R>(space, tables, ham, x, y, shift);
        ++calls;
    };
    Matrix<R> vectors(n, n);
    Vector<R> energies(n), work(n);
    for (Index j = 0; j < n; ++j) {
        work(j) = 1;
        apply(work.view(), vectors.column(j));
        work(j) = 0;
    }
    check_symmetric(vectors, shift);
    symmetric_eigen(vectors.view(), energies.view());
    R scale(1), worst(0);
    for (Index j = 0; j < n; ++j) {
        scale = math::max(scale, math::abs<R>(energies(j) + shift));
        apply(vectors.column(j), work.view());
        worst = math::max(worst, eigen_residual<R>(vectors.column(j), energies(j), work.view()));
    }
    cluster = detail::cluster_width(scale, worst);
    detail::resolve_clusters<R>(
        vectors.view(), energies.view(), cluster,
        [&](ConstMatrixView<R> x, MatrixView<R> reduced) {
            restrict_operator<R>(x, reduced, [&](ConstVectorView<R> v, VectorView<R> y) {
                apply_spin_squared<R>(space, tables, v, y);
            });
        },
        [&](const R& s) { return spin_of(space, s, tolerance); },
        [&](ConstMatrixView<R> x, MatrixView<R> reduced) {
            restrict_operator<R>(x, reduced, apply);
        });

    Eigenpairs<R> result{Vector<R>(roots), Vector<R>(roots), Matrix<R>(n, roots)};
    Index found = 0;
    for (Index j : ranked(energies)) {
        const auto v = vectors.column(j);
        normalize_root(v);
        const R s = spin_expectation<R>(space, tables, v);
        if (spin_of(space, s, tolerance) != space.twice_spin())
            continue;
        if (found < roots) {
            // DAV-EQ-001 for one vector: the Rayleigh quotient minimizes the
            // residual of v and does not carry the eigensolver's value error.
            apply(v, work.view());
            R value(0);
            for (Index i = 0; i < n; ++i) {
                result.vectors(i, found) = v(i);
                value += v(i) * work(i);
            }
            result.values(found) = value;
            result.residuals(found) = eigen_residual<R>(v, value, work.view());
        } else if (found == roots) {
            coverage.bound = energies(j) + shift;
        }
        ++found;
    }
    if (found != states)
        throw Error(ErrorKind::numerical_failure, "ci: resolved spin count " +
                                                      std::to_string(found) + " differs from " +
                                                      std::to_string(states));
    // The quotients may exchange roots that agree to roundoff.
    order_roots<R>(result.values.view(), result.residuals.view(), result.vectors.view());
    for (Index k = 0; k < roots; ++k)
        result.values(k) += shift;
    result.applications = calls;
    return result;
}

template <RealScalar R>
Eigenpairs<R> iterative(const CiSpace& space, const Replacements& tables,
                        const ActiveHamiltonian<R>& ham, const SolverOptions<R>& o, Index states,
                        R& shift) {
    const auto diagonal = spin_averaged_diagonal(space, tables, ham);
    auto order = ranked(diagonal);
    shift = diagonal(order.front());
    const DavidsonOperator<R> op{
        [&](ConstVectorView<R> x, VectorView<R> y, const R& offset) {
            detail::apply_shifted<R>(space, tables, ham, x, y, offset);
        },
        diagonal.view(),
        [&](VectorView<R> v) { project_spin<R>(space, tables, space.twice_spin(), v); }};
    if (o.roots > std::numeric_limits<Index>::max() / 8)
        throw Error(ErrorKind::unsupported, "ci: subspace size overflow");
    const Index starts = std::min(states, std::max(2 * o.roots, o.roots + 4));
    return davidson<R>(
        op, {o.roots, states, starts, o.max_iterations, shift, o.residual, o.energy_change},
        [indices = std::move(order)](Index j, VectorView<R> x) {
            for (Index i = 0; i < x.size(); ++i)
                x(i) = 0;
            x(indices[static_cast<std::size_t>(j)]) = 1;
        });
}

// CI-EQ-013. Only complete observed clusters are rotated. As in both
// solvers, retain shifted values until after the fresh residual.
template <RealScalar R>
std::vector<AngularLabel<R>> resolve_angular(const CiSpace& space, const Replacements& tables,
                                            const ActiveHamiltonian<R>& ham, const AngularRoute<R>& route,
                                            Index states, Eigenpairs<R>& pairs, const R& shift,
                                            const R& width, const R& limit) {
    const detail::Images<R> images(space, tables, route);
    std::vector<AngularLabel<R>> labels;
    const Index roots = pairs.values.size();
    const auto apply = [&](ConstVectorView<R> x, VectorView<R> y) {
        detail::apply_shifted<R>(space, tables, ham, x, y, shift);
        ++pairs.applications;
    };
    for (Index first = 0; first < roots;) {
        Index end = first + 1;
        while (end < roots && pairs.values(end) - pairs.values(end - 1) <= width)
            ++end;
        const Index size = end - first;
        const bool cut = size > 1 && end == roots && roots < states;
        if (size > 1 && !cut) {
            const auto x = pairs.vectors.block(0, first, space.dimension(), size);
            VectorView<R> energies(pairs.values.data() + first, size, 1);
            detail::resolve_clusters<R>(
                x, energies, width,
                [&](ConstMatrixView<R> v, MatrixView<R> z) { images.gram(v, z); },
                [&](const R& value) { return detail::nearest(value, route.atomic); },
                [&](ConstMatrixView<R> v, MatrixView<R> h) { restrict_operator<R>(v, h, apply); });
            Vector<R> work(space.dimension());
            order_roots<R>(energies, VectorView<R>(pairs.residuals.data() + first, size, 1), x);
            for (Index j = 0; j < size; ++j) {
                normalize_root(x.column(j));
                apply(x.column(j), work.view());
                const R r = eigen_residual<R>(x.column(j), energies(j), work.view());
                pairs.residuals(first + j) = r;
                energies(j) += shift;
                if (!(r <= limit) || !math::is_finite(energies(j)))
                    throw Error(ErrorKind::numerical_failure, "ci: angular residual=" +
                                format_decimal(r) + " limit=" + format_decimal(limit));
            }
        }
        for (Index i = first; i < end; ++i)
            labels.push_back(images.label(pairs.vectors.column(i), cut));
        first = end;
    }
    return labels;
}
} // namespace

template <RealScalar Scalar>
BlockResult<Scalar> solve_block(const CiSpace& space, const Replacements& tables,
                                const ActiveHamiltonian<Scalar>& ham,
                                const SolverOptions<typename scalar_traits<Scalar>::real_type>& o,
                                const AngularRoute<Scalar>* route) {
    using R = typename scalar_traits<Scalar>::real_type;
    const Index states = count_states(space, space.twice_spin()).spin_states;
    if (o.roots < 1 || o.roots > states)
        throw Error(ErrorKind::invalid_input, "ci: invalid spin root count", "ci.roots");
    if (o.max_iterations < 1)
        throw Error(ErrorKind::invalid_input, "ci: invalid iteration limit", "ci.max_iterations");
    const auto check = [](const R& value, const char* path) {
        if (!math::is_finite(value) || value < scalar_traits<R>::epsilon())
            throw Error(ErrorKind::invalid_input, "ci: invalid or unresolved threshold", path);
    };
    check(o.residual, "numerics.thresholds.ci_residual");
    check(o.energy_change, "numerics.thresholds.ci_energy_change");
    const Solver kind = detail::select_solver<R>(o.solver, space.dimension());
    const R tolerance = 8 * math::sqrt(scalar_traits<R>::epsilon());
    R shift(0), cluster(0);
    BlockCoverage<R> coverage{o.roots == states};
    auto pairs = kind == Solver::dense
                     ? dense(space, tables, ham, o.roots, states, tolerance, shift, cluster, coverage)
                     : iterative(space, tables, ham, o, states, shift);
    R scale(1), worst(0);
    for (Index k = 0; k < o.roots; ++k) {
        scale = math::max(scale, math::abs(pairs.values(k)));
        worst = math::max(worst, pairs.residuals(k));
    }
    if (kind == Solver::dense && worst > o.residual)
        throw Error(ErrorKind::numerical_failure, "ci: dense residual " + format_decimal(worst) +
                                                      " exceeds limit " +
                                                      format_decimal(o.residual));
    if (kind == Solver::davidson) {
        cluster = detail::cluster_width(scale, worst);
        if (!coverage.exhausted)
            coverage.bound = pairs.values(o.roots - 1); // Shift already restored.
    }
    std::vector<AngularLabel<R>> angular;
    if (route)
        angular = resolve_angular(space, tables, ham, *route, states, pairs, shift, cluster, o.residual);
    Vector<R> spins(o.roots);
    for (Index k = 0; k < o.roots; ++k) {
        spins(k) = spin_expectation<Scalar>(space, tables, pairs.vectors.column(k));
        if (!accepts_spin(spins(k), space.twice_spin(), tolerance))
            throw Error(ErrorKind::numerical_failure,
                        "ci: final spin squared " + format_decimal(spins(k)));
    }
    return {kind, std::move(pairs), std::move(spins), shift, tolerance, cluster,
            std::move(angular), std::move(coverage)};
}

#define MAHOQC_SOLVE_BLOCK(R)                                                                      \
    template BlockResult<R> solve_block<R>(const CiSpace&, const Replacements&,                    \
                                           const ActiveHamiltonian<R>&, const SolverOptions<R>&, \
                                           const AngularRoute<R>*)
MAHOQC_SOLVE_BLOCK(std::type_identity_t<Binary32>);
MAHOQC_SOLVE_BLOCK(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_SOLVE_BLOCK(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_SOLVE_BLOCK(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_SOLVE_BLOCK
} // namespace mahoqc::ci
