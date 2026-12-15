// Trust-region BFGS geometry optimization, docs/design/gradients.md,
// "Optimizer (part C)" and "Clarified in implementation, M5 part C";
// OPT-EQ-001 to OPT-EQ-006 of docs/formulation/gradients/geometry-optimization.md.
#include "mahoqc/optimization/optimization.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/system/rigid_motion.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>
#include <utility>

namespace mahoqc::optimization {
namespace {
using linalg::Matrix;

[[noreturn]] void inconsistent(const std::string& message) {
    throw Error(ErrorKind::internal_error, "optimization: " + message);
}

[[noreturn]] void numerical(const std::string& message) { throw Error(ErrorKind::numerical_failure, message); }

// e^(n/d), evaluated as the M3 thresholds (docs/design/scf.md, "Thresholds").
template <class R> R epsilon_power(int numerator, int denominator) {
    const R epsilon = scalar_traits<R>::epsilon();
    return math::exp(R((R(numerator) / R(denominator)) * math::log(epsilon)));
}

template <class R> R dot(const std::vector<R>& u, const std::vector<R>& v) {
    R sum(0);
    for (std::size_t i = 0; i < u.size(); ++i) { sum += u[i] * v[i]; }
    return sum;
}

template <class R> R norm(const std::vector<R>& u) { return math::sqrt(dot(u, u)); }

template <class R> bool finite(const std::vector<R>& u) {
    return std::all_of(u.begin(), u.end(), [](const R& x) { return math::is_finite(x); });
}

template <class R> bool finite(const Matrix<R>& a) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) {
            if (!math::is_finite(a(i, j))) { return false; }
        }
    }
    return true;
}

// Triangle averaging.
template <class R> void symmetrize(Matrix<R>& a) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = j + 1; i < a.rows(); ++i) { a(i, j) = a(j, i) = a(i, j) / R(2) + a(j, i) / R(2); }
    }
}

// The stacked vector of a 3 x N matrix (direction fastest) and back.
template <class R> std::vector<R> stacked(const Matrix<R>& m) {
    std::vector<R> v(static_cast<std::size_t>(3 * m.columns()));
    for (Index a = 0; a < m.columns(); ++a) {
        for (Index d = 0; d < 3; ++d) { v[static_cast<std::size_t>(3 * a + d)] = m(d, a); }
    }
    return v;
}

template <class R> Matrix<R> unstacked(const std::vector<R>& v) {
    const Index n = static_cast<Index>(v.size()) / 3;
    Matrix<R> m(3, n);
    for (Index a = 0; a < n; ++a) {
        for (Index d = 0; d < 3; ++d) { m(d, a) = v[static_cast<std::size_t>(3 * a + d)]; }
    }
    return m;
}

// Z^T v and Z u.
template <class R> std::vector<R> reduce(const Matrix<R>& z, const std::vector<R>& v) {
    std::vector<R> result(static_cast<std::size_t>(z.columns()), R(0));
    for (Index j = 0; j < z.columns(); ++j) {
        R sum(0);
        for (Index i = 0; i < z.rows(); ++i) { sum += z(i, j) * v[static_cast<std::size_t>(i)]; }
        result[static_cast<std::size_t>(j)] = sum;
    }
    return result;
}

template <class R> std::vector<R> expand(const Matrix<R>& z, const std::vector<R>& u) {
    std::vector<R> result(static_cast<std::size_t>(z.rows()), R(0));
    for (Index i = 0; i < z.rows(); ++i) {
        R sum(0);
        for (Index j = 0; j < z.columns(); ++j) { sum += z(i, j) * u[static_cast<std::size_t>(j)]; }
        result[static_cast<std::size_t>(i)] = sum;
    }
    return result;
}

// Pi v = Z (Z^T v).
template <class R> std::vector<R> project(const Matrix<R>& z, const std::vector<R>& v) {
    return expand(z, reduce(z, v));
}

// Z^T B Z, symmetrized.
template <class R> Matrix<R> reduced_matrix(const Matrix<R>& z, const Matrix<R>& b) {
    const Index n = z.rows(), m = z.columns();
    Matrix<R> bz(n, m), result(m, m);
    for (Index j = 0; j < m; ++j) {
        for (Index i = 0; i < n; ++i) {
            R sum(0);
            for (Index k = 0; k < n; ++k) { sum += b(i, k) * z(k, j); }
            bz(i, j) = sum;
        }
    }
    for (Index j = 0; j < m; ++j) {
        for (Index i = 0; i < m; ++i) {
            R sum(0);
            for (Index k = 0; k < n; ++k) { sum += z(k, i) * bz(k, j); }
            result(i, j) = sum;
        }
    }
    symmetrize(result);
    return result;
}

template <class R> std::string decimal(const R& x) { return format_decimal(x); }

template <class R> void check_settings(const OptimizationSettings<R>& s, const R& noise) {
    for (const R& value : {s.max_force, s.rms_force, s.max_displacement, s.rms_displacement, s.initial_trust_radius,
                           s.max_trust_radius, s.initial_hessian_scale, s.energy_resolution_factor}) {
        if (!math::is_finite(value) || !(value > R(0))) { inconsistent("settings must be positive and finite"); }
    }
    if (s.initial_trust_radius > s.max_trust_radius) { inconsistent("initial trust radius above the maximum"); }
    if (s.max_evaluations < 1) { inconsistent("the evaluation cap must be at least 1"); }
    if (!math::is_finite(noise) || noise < R(0)) { inconsistent("invalid gradient noise"); }
    if (s.max_force < noise || s.rms_force < noise) { inconsistent("a force threshold is below the gradient noise"); }
}

template <class R> struct Point {
    Matrix<R> geometry;
    Evaluation<R> evaluation;
    Index number;
    std::vector<R> gradient; // stacked raw gradient
};

} // namespace

template <RealScalar Real> OptimizationSettings<Real> default_settings() {
    const Real root = epsilon_power<Real>(1, 2);
    return {Real(16) * root, Real(8) * root, Real(64) * root, Real(32) * root, Real(3) / Real(10), Real(1),
            Real(1) / Real(2), 100, Real(16)};
}

// C18 (owner decision 2026-12-14): the scale S is the provider's sum of the
// component magnitudes, not |E|.
template <RealScalar Real> Real energy_resolution(const Real& factor, const Real& scale) {
    return factor * scalar_traits<Real>::epsilon() * math::max(Real(1), scale);
}

template <RealScalar Real>
bool forces_converged(const Measures<Real>& m, const OptimizationSettings<Real>& s) {
    return m.max_force <= s.max_force && m.rms_force <= s.rms_force;
}

template <RealScalar Real> bool converged(const Measures<Real>& m, const OptimizationSettings<Real>& s) {
    return forces_converged(m, s) && m.max_displacement <= s.max_displacement &&
           m.rms_displacement <= s.rms_displacement;
}

template <RealScalar Real>
Measures<Real> measures(const std::vector<Real>& g, const std::vector<Real>& p) {
    if (g.size() != p.size() || g.empty()) { inconsistent("measure vectors of different sizes"); }
    const Real count = math::from_integer<Real>(static_cast<std::int64_t>(g.size()));
    Real gmax(0), pmax(0), gsum(0), psum(0);
    for (std::size_t k = 0; k < g.size(); ++k) {
        gmax = math::max(gmax, Real(math::abs(g[k])));
        pmax = math::max(pmax, Real(math::abs(p[k])));
        gsum += g[k] * g[k];
        psum += p[k] * p[k];
    }
    return {gmax, math::sqrt(Real(gsum / count)), pmax, math::sqrt(Real(psum / count))};
}

// OPT-EQ-001 and OPT-EQ-002: Pi = Pi_sym - Q (Q^T Pi_sym) with Q the
// orthonormal external vectors of `system` (unit weights, centroid), then its
// eigenvectors with eigenvalue above 1/2.
template <RealScalar Real>
SearchSubspace<Real> search_subspace(const Matrix<Real>& geometry,
                                     const std::optional<SymmetryConstraint<std::type_identity_t<Real>>>& constraint) {
    if (geometry.rows() != 3 || geometry.columns() < 1) { inconsistent("geometry must be 3 x N"); }
    const Index atoms = geometry.columns(), n = 3 * atoms;
    std::vector<std::array<Real, 3>> positions(static_cast<std::size_t>(atoms));
    std::array<Real, 3> centroid{Real(0), Real(0), Real(0)};
    for (Index a = 0; a < atoms; ++a) {
        for (Index d = 0; d < 3; ++d) {
            positions[static_cast<std::size_t>(a)][static_cast<std::size_t>(d)] = geometry(d, a);
            centroid[static_cast<std::size_t>(d)] += geometry(d, a);
        }
    }
    const Real count = math::from_integer<Real>(atoms);
    for (Real& x : centroid) { x /= count; }
    const auto external =
        system::orthonormal_rigid_motion_basis(positions, std::vector<Real>(positions.size(), Real(1)), centroid);
    Matrix<Real> pi(n, n);
    if (constraint) {
        if (constraint->projector.rows() != n || constraint->projector.columns() != n) {
            inconsistent("symmetry projector of the wrong shape");
        }
        for (Index j = 0; j < n; ++j) {
            for (Index i = 0; i < n; ++i) { pi(i, j) = constraint->projector(i, j); }
        }
    } else {
        for (Index i = 0; i < n; ++i) { pi(i, i) = Real(1); }
    }
    for (const auto& q : external.vectors) {
        std::vector<Real> qv(static_cast<std::size_t>(n));
        for (Index a = 0; a < atoms; ++a) {
            for (Index d = 0; d < 3; ++d) {
                qv[static_cast<std::size_t>(3 * a + d)] =
                    q[static_cast<std::size_t>(a)][static_cast<std::size_t>(d)];
            }
        }
        std::vector<Real> w(static_cast<std::size_t>(n), Real(0));
        for (Index j = 0; j < n; ++j) {
            Real sum(0);
            for (Index i = 0; i < n; ++i) { sum += qv[static_cast<std::size_t>(i)] * pi(i, j); }
            w[static_cast<std::size_t>(j)] = sum;
        }
        for (Index j = 0; j < n; ++j) {
            for (Index i = 0; i < n; ++i) {
                pi(i, j) -= qv[static_cast<std::size_t>(i)] * w[static_cast<std::size_t>(j)];
            }
        }
    }
    symmetrize(pi);
    if (!finite(pi)) { numerical("Nonfinite search-subspace projector"); }
    linalg::Vector<Real> values(n);
    linalg::symmetric_eigen(pi.view(), values.view());
    std::vector<Index> kept;
    for (Index j = 0; j < n; ++j) {
        if (values(j) > Real(1) / Real(2)) { kept.push_back(j); }
    }
    SearchSubspace<Real> result{Matrix<Real>(n, static_cast<Index>(kept.size())),
                                static_cast<Index>(external.count)};
    for (std::size_t c = 0; c < kept.size(); ++c) {
        for (Index i = 0; i < n; ++i) { result.basis(i, static_cast<Index>(c)) = pi(i, kept[c]); }
    }
    return result;
}

// OPT-EQ-003 by OPT-EQ-101 and OPT-EQ-102: the Newton step if it fits,
// otherwise bisection on [0, |g|/Delta] until the bracket is below 8 e times
// its upper end or 200 halvings, taking the step of the upper end.
template <RealScalar Real>
Step<Real> trust_region_step(const Matrix<Real>& z, const Matrix<Real>& b, const std::vector<Real>& g,
                             const Real& radius) {
    const Index n = z.rows(), m = z.columns();
    if (b.rows() != n || b.columns() != n || std::ssize(g) != n) { inconsistent("step operands of the wrong shape"); }
    if (m == 0) { return {std::vector<Real>(static_cast<std::size_t>(n), Real(0)), Real(0), Real(0), false}; }
    Matrix<Real> v = reduced_matrix(z, b);
    if (!finite(v)) { numerical("Nonfinite Hessian approximation"); }
    linalg::Vector<Real> curvature(m);
    linalg::symmetric_eigen(v.view(), curvature.view());
    for (Index k = 0; k < m; ++k) {
        if (!(curvature(k) > Real(0))) {
            numerical("Nonpositive reduced Hessian approximation (eigenvalue " + decimal(curvature(k)) + ")");
        }
    }
    const std::vector<Real> reduced = reduce(z, g);
    std::vector<Real> c(static_cast<std::size_t>(m), Real(0));
    for (Index k = 0; k < m; ++k) {
        Real sum(0);
        for (Index i = 0; i < m; ++i) { sum += v(i, k) * reduced[static_cast<std::size_t>(i)]; }
        c[static_cast<std::size_t>(k)] = sum;
    }
    const auto components = [&](const Real& eta) -> std::vector<Real> {
        std::vector<Real> p(static_cast<std::size_t>(m));
        for (Index k = 0; k < m; ++k) {
            p[static_cast<std::size_t>(k)] = -(c[static_cast<std::size_t>(k)] / (curvature(k) + eta));
        }
        return p;
    };
    Real eta(0);
    std::vector<Real> p = components(eta);
    bool boundary = false;
    if (!(norm(p) <= radius)) {
        boundary = true;
        const Real e = scalar_traits<Real>::epsilon();
        Real low(0), high = norm(reduced) / radius;
        for (int halving = 0; halving < 200 && !(high - low < Real(8) * e * high); ++halving) {
            const Real middle = (low + high) / Real(2);
            if (norm(components(middle)) > radius) {
                low = middle;
            } else {
                high = middle;
            }
        }
        eta = high;
        p = components(eta);
    }
    Real predicted(0);
    for (Index k = 0; k < m; ++k) {
        const Real& pk = p[static_cast<std::size_t>(k)];
        predicted += c[static_cast<std::size_t>(k)] * pk + curvature(k) * pk * pk / Real(2);
    }
    std::vector<Real> pr(static_cast<std::size_t>(m), Real(0));
    for (Index i = 0; i < m; ++i) {
        Real sum(0);
        for (Index k = 0; k < m; ++k) { sum += v(i, k) * p[static_cast<std::size_t>(k)]; }
        pr[static_cast<std::size_t>(i)] = sum;
    }
    Step<Real> step{expand(z, pr), predicted, eta, boundary};
    if (!finite(step.displacement) || !math::is_finite(step.predicted)) { numerical("Nonfinite trust-region step"); }
    return step;
}

// OPT-EQ-005 in the reduced coordinates of `z`.
template <RealScalar Real>
HessianUpdate bfgs_update(Matrix<Real>& b, const Matrix<Real>& z, const std::vector<Real>& step,
                          const std::vector<Real>& change, const Real& scale) {
    const Index n = z.rows(), m = z.columns();
    if (b.rows() != n || b.columns() != n || std::ssize(step) != n || std::ssize(change) != n) {
        inconsistent("update operands of the wrong shape");
    }
    const std::vector<Real> s = reduce(z, step), y = reduce(z, change);
    const Real ys = dot(y, s);
    const Real margin = math::sqrt(scalar_traits<Real>::epsilon()) * norm(y) * norm(s);
    if (m == 0 || !(ys > margin)) { return HessianUpdate::skipped; }
    Matrix<Real> br = reduced_matrix(z, b);
    std::vector<Real> bs(static_cast<std::size_t>(m), Real(0));
    for (Index i = 0; i < m; ++i) {
        Real sum(0);
        for (Index k = 0; k < m; ++k) { sum += br(i, k) * s[static_cast<std::size_t>(k)]; }
        bs[static_cast<std::size_t>(i)] = sum;
    }
    const Real sbs = dot(s, bs);
    if (!(sbs > Real(0))) { numerical("Nonpositive curvature of the Hessian approximation along the step"); }
    for (Index j = 0; j < m; ++j) {
        for (Index i = 0; i < m; ++i) {
            const std::size_t ii = static_cast<std::size_t>(i), jj = static_cast<std::size_t>(j);
            br(i, j) = br(i, j) - bs[ii] * bs[jj] / sbs + y[ii] * y[jj] / ys;
        }
    }
    symmetrize(br);
    // B = Z B_red Z^T + k_0 (I - Z Z^T).
    Matrix<Real> zb(n, m);
    for (Index j = 0; j < m; ++j) {
        for (Index i = 0; i < n; ++i) {
            Real sum(0);
            for (Index k = 0; k < m; ++k) { sum += z(i, k) * br(k, j); }
            zb(i, j) = sum;
        }
    }
    for (Index j = 0; j < n; ++j) {
        for (Index i = 0; i < n; ++i) {
            Real full(0), outer(0);
            for (Index k = 0; k < m; ++k) {
                full += zb(i, k) * z(j, k);
                outer += z(i, k) * z(j, k);
            }
            b(i, j) = full + scale * (Real(i == j ? 1 : 0) - outer);
        }
    }
    symmetrize(b);
    if (!finite(b)) { numerical("Nonfinite Hessian approximation"); }
    return HessianUpdate::bfgs;
}

template <RealScalar Real>
OptimizationResult<Real> optimize(const Provider<Real>& provider,
                                  const OptimizationSettings<std::type_identity_t<Real>>& settings,
                                  const std::optional<SymmetryConstraint<std::type_identity_t<Real>>>& constraint) {
    check_settings(settings, provider.gradient_noise);
    if (!provider.evaluate) { inconsistent("provider without evaluate"); }
    const auto& nuclei = provider.molecule.nuclei();
    const Index atoms = static_cast<Index>(nuclei.size()), n = 3 * atoms;
    if (constraint && (constraint->projector.rows() != n || constraint->projector.columns() != n)) {
        inconsistent("symmetry projector of the wrong shape");
    }
    Index evaluations = 0;
    std::vector<std::string> warnings;
    const auto collect = [&](const Evaluation<Real>& evaluation, Index number) {
        std::vector<std::string> texts = evaluation.warnings;
        if (evaluation.continuity && !(*evaluation.continuity >= Real(1) / math::sqrt(Real(2)))) {
            texts.push_back("Branch overlap " + decimal(*evaluation.continuity) + " below 1/sqrt(2) at evaluation " +
                            std::to_string(number) + ": the electronic state may have changed branch");
        }
        for (const auto& text : texts) {
            if (std::find(warnings.begin(), warnings.end(), text) == warnings.end()) { warnings.push_back(text); }
        }
    };
    const auto evaluate = [&](const Matrix<Real>& geometry, std::optional<Index> start,
                              const std::string& role) -> Point<Real> {
        const Index number = ++evaluations;
        Evaluation<Real> evaluation = [&]() -> Evaluation<Real> {
            try {
                return provider.evaluate(geometry, start);
            } catch (const Error& error) {
                throw Error(error.kind(), "Evaluation " + std::to_string(number) + " (" + role + "): " + error.what(),
                            error.location());
            }
        }();
        if (evaluation.gradient.rows() != 3 || evaluation.gradient.columns() != atoms) {
            inconsistent("provider gradient of the wrong shape");
        }
        if (!math::is_finite(evaluation.energy) || !math::is_finite(evaluation.energy_scale) ||
            !finite(evaluation.gradient)) {
            numerical("Nonfinite energy or gradient at evaluation " + std::to_string(number));
        }
        if (evaluation.energy_scale < Real(0)) { inconsistent("negative provider energy scale"); }
        collect(evaluation, number);
        std::vector<Real> g = stacked(evaluation.gradient);
        return {geometry.clone(), std::move(evaluation), number, std::move(g)};
    };

    Matrix<Real> start_geometry(3, atoms);
    for (Index a = 0; a < atoms; ++a) {
        for (Index d = 0; d < 3; ++d) {
            start_geometry(d, a) = nuclei[static_cast<std::size_t>(a)].position[static_cast<std::size_t>(d)];
        }
    }
    Point<Real> current = evaluate(start_geometry, std::nullopt, "initial point");
    Matrix<Real> b(n, n);
    for (Index i = 0; i < n; ++i) { b(i, i) = settings.initial_hessian_scale; }
    Real radius = settings.initial_trust_radius;
    SearchSubspace<Real> subspace = search_subspace(current.geometry, constraint);
    std::vector<Real> projected = project(subspace.basis, current.gradient);
    Step<Real> step = trust_region_step(subspace.basis, b, projected, radius);
    Measures<Real> measured = measures(projected, step.displacement);

    OptimizationResult<Real> result{{}, Matrix<Real>(), Evaluation<Real>{}, 0, {}, measured, Real(0), 0, 0, {}};
    result.iterations.push_back({current.number, current.evaluation.energy, std::nullopt, measured, radius,
                                 std::nullopt, true, HessianUpdate::none, current.evaluation.inner_iterations,
                                 current.evaluation.symmetry_defect, current.evaluation.continuity});
    result.trajectory.push_back(current.geometry.clone());
    const auto finish = [&]() -> OptimizationResult<Real> {
        result.final_geometry = current.geometry.clone();
        result.final_evaluation = std::move(current.evaluation);
        result.final_evaluation_number = current.number;
        result.final_measures = measured;
        result.energy_resolution =
            energy_resolution(settings.energy_resolution_factor, result.final_evaluation.energy_scale);
        result.search_dimension = subspace.basis.columns();
        result.external_count = subspace.external_count;
        result.warnings = warnings;
        return std::move(result);
    };
    // An empty search space (a single nucleus): converged at the first evaluation.
    if (subspace.basis.columns() == 0 || converged(measured, settings)) { return finish(); }

    const Real quarter = Real(1) / Real(4), three_quarters = Real(3) / Real(4), boundary = Real(9) / Real(10);
    while (true) {
        if (evaluations >= settings.max_evaluations) {
            throw Error(ErrorKind::not_converged,
                        "Geometry optimization did not converge in " + std::to_string(evaluations) +
                            (evaluations == 1 ? " evaluation" : " evaluations") + ": max_force=" + decimal(measured.max_force) +
                            " rms_force=" + decimal(measured.rms_force) + " max_displacement=" +
                            decimal(measured.max_displacement) + " rms_displacement=" +
                            decimal(measured.rms_displacement));
        }
        // The trial geometry, re-projected at fixed action with symmetry
        // (SYM-EQ-002 in stacked form: r <- o + Pi_sym (r - o)).
        std::vector<Real> r = stacked(current.geometry);
        for (Index i = 0; i < n; ++i) { r[static_cast<std::size_t>(i)] += step.displacement[static_cast<std::size_t>(i)]; }
        if (constraint) {
            std::vector<Real> relative(r.size());
            for (Index i = 0; i < n; ++i) {
                relative[static_cast<std::size_t>(i)] = r[static_cast<std::size_t>(i)] - constraint->center[static_cast<std::size_t>(i % 3)];
            }
            for (Index i = 0; i < n; ++i) {
                Real sum(0);
                for (Index j = 0; j < n; ++j) { sum += constraint->projector(i, j) * relative[static_cast<std::size_t>(j)]; }
                r[static_cast<std::size_t>(i)] = constraint->center[static_cast<std::size_t>(i % 3)] + sum;
            }
        }
        if (!finite(r)) { numerical("Nonfinite trial geometry after evaluation " + std::to_string(evaluations)); }
        for (Index a = 0; a < atoms; ++a) {
            for (Index c = 0; c < a; ++c) {
                const std::size_t i = static_cast<std::size_t>(3 * a), j = static_cast<std::size_t>(3 * c);
                if (r[i] == r[j] && r[i + 1] == r[j + 1] && r[i + 2] == r[j + 2]) {
                    numerical("Nuclei " + std::to_string(c) + " and " + std::to_string(a) +
                              " coincide after the step from evaluation " + std::to_string(current.number));
                }
            }
        }
        Point<Real> trial = evaluate(unstacked(r), current.number,
                                     "trial point from evaluation " + std::to_string(current.number));
        const Real energy_change = trial.evaluation.energy - current.evaluation.energy;
        const std::vector<Real> trial_projected = project(subspace.basis, trial.gradient);
        const Real length = norm(step.displacement);
        // The resolution of the point the step starts from (C18).
        const Real resolution = energy_resolution(settings.energy_resolution_factor, current.evaluation.energy_scale);
        std::optional<Real> ratio;
        bool accepted = false;
        if (!(math::abs(step.predicted) > resolution)) {
            // Energy unresolved: the gradient decides.
            accepted = dot(trial_projected, step.displacement) <= Real(0) || norm(trial_projected) <= norm(projected);
            if (!accepted) { radius = length * quarter; }
        } else {
            const Real rho = energy_change / step.predicted;
            if (!math::is_finite(rho)) { numerical("Nonfinite trust-region ratio at evaluation " + std::to_string(trial.number)); }
            ratio = rho;
            if (!(rho > Real(0))) {
                radius = length * quarter;
            } else if (rho < quarter) {
                accepted = true;
                radius = length * quarter;
            } else if (rho > three_quarters && length >= boundary * radius) {
                accepted = true;
                radius = math::min(Real(Real(2) * radius), settings.max_trust_radius);
            } else {
                accepted = true;
            }
        }
        // The update after every evaluated trial point, in the reduced
        // coordinates of the point the step started from.
        std::vector<Real> s = stacked(trial.geometry), y = trial.gradient;
        const std::vector<Real> r0 = stacked(current.geometry);
        for (std::size_t i = 0; i < s.size(); ++i) {
            s[i] -= r0[i];
            y[i] -= current.gradient[i];
        }
        const HessianUpdate update = bfgs_update(b, subspace.basis, s, y, settings.initial_hessian_scale);
        const Measures<Real> rejected_measures = measures(trial_projected, step.displacement);
        IterationRow<Real> row{trial.number, trial.evaluation.energy, energy_change, rejected_measures, radius,
                               ratio, accepted, update, trial.evaluation.inner_iterations,
                               trial.evaluation.symmetry_defect, trial.evaluation.continuity};
        if (accepted) {
            current = std::move(trial);
            subspace = search_subspace(current.geometry, constraint);
            projected = project(subspace.basis, current.gradient);
            result.trajectory.push_back(current.geometry.clone());
        }
        step = trust_region_step(subspace.basis, b, projected, radius);
        if (accepted) {
            measured = measures(projected, step.displacement);
            row.measures = measured;
        } else {
            // The next predicted step from the unchanged point, for the
            // measures and the message of the cap.
            measured = measures(projected, step.displacement);
        }
        result.iterations.push_back(row);
        if (accepted && (subspace.basis.columns() == 0 || converged(measured, settings))) { return finish(); }
        if (radius < settings.max_displacement / Real(16) && !forces_converged(measured, settings)) {
            numerical("Trust radius collapsed to " + decimal(radius) + " bohr at evaluation " +
                      std::to_string(row.iteration) + " while the force tests fail: the energy and the gradient are "
                      "inconsistent at resolvable step lengths");
        }
    }
}

#define MAHOQC_INSTANTIATE_OPTIMIZATION(Real)                                                                         \
    template OptimizationSettings<Real> default_settings<Real>();                                                     \
    template Real energy_resolution<Real>(const Real&, const Real&);                                                  \
    template bool forces_converged<Real>(const Measures<Real>&, const OptimizationSettings<Real>&);                  \
    template bool converged<Real>(const Measures<Real>&, const OptimizationSettings<Real>&);                         \
    template Measures<Real> measures<Real>(const std::vector<Real>&, const std::vector<Real>&);                      \
    template SearchSubspace<Real> search_subspace<Real>(const Matrix<Real>&,                                          \
                                                        const std::optional<SymmetryConstraint<Real>>&);              \
    template Step<Real> trust_region_step<Real>(const Matrix<Real>&, const Matrix<Real>&, const std::vector<Real>&,  \
                                                const Real&);                                                         \
    template HessianUpdate bfgs_update<Real>(Matrix<Real>&, const Matrix<Real>&, const std::vector<Real>&,           \
                                             const std::vector<Real>&, const Real&);                                 \
    template OptimizationResult<Real> optimize<Real>(const Provider<Real>&, const OptimizationSettings<Real>&,       \
                                                     const std::optional<SymmetryConstraint<Real>>&)
MAHOQC_INSTANTIATE_OPTIMIZATION(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_OPTIMIZATION(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_OPTIMIZATION(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_OPTIMIZATION(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_OPTIMIZATION

} // namespace mahoqc::optimization
