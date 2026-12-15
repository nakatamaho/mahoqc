// Typed tests of the trust-region BFGS optimizer with synthetic providers
// (docs/verification/gradients.md, oracles C, "Implementation correctness"
// and the implementation record of part C), for every enabled scalar type.
// No SCF is involved: the providers evaluate closed-form energies of the
// internuclear distances, which are invariant under rigid motions.
//
//   - step: the Newton step inside the ball, the boundary step with
//     (B + eta I) p = -g and |p| = Delta (OPT-EQ-101), the predicted change
//     OPT-EQ-103, a nonpositive reduced B refused;
//   - update: the secant property B+ s = y (OPT-EQ-104), symmetry and the
//     embedding k_0 (I - Z Z^T), the skip below the margin sqrt(e) |y||s|;
//   - a harmonic diatomic from 4 bohr: rows, radii 3/10, 3/5, 1, 1, ratios
//     and update decisions derived by hand, minimum at R_0;
//   - a stiff diatomic whose first step overshoots: rejected (rho <= 0),
//     radius |p|/4, then converged;
//   - a Morse diatomic started beyond the inflection point: the first update
//     is skipped (negative curvature along the step);
//   - a triatomic with distance springs of curvature 10^2, 1 and 10^-3: the
//     known minimum within the bound of the force thresholds; the soft-mode
//     bond-length error and evaluation count are printed per type;
//   - a Rosenbrock-like valley in two distances of a triatomic;
//   - rigid-motion invariance: the same run from a rotated and translated
//     start gives the same internal geometry and energies, and the centroid
//     does not move;
//   - the symmetry constraint: every accepted geometry and step symmetric;
//   - the unresolved-energy rule: with the energy resolution above the
//     predicted changes and noisy energies, a step is accepted only if
//     g_new . p <= 0 or |g_new| <= |g|, never on the energy; the two cases
//     in which only one of the conditions holds are both accepted with the
//     radius unchanged, and the rule uses the projected trial gradient;
//   - the convergence test: forces passing with a predicted step above the
//     displacement thresholds continues; a start at the exact minimum stops
//     at row 1 without a step;
//   - radius-table rows by hand: rho <= 0 after a Newton step (|p|/4),
//     0 < rho < 1/4 (accepted, |p|/4), rho > 3/4 inside 9/10 Delta
//     (unchanged); the boundary step exactly inside the ball; the update
//     skipped for 0 < y^T s below the margin;
//   - the energy resolution follows the provider's energy scale S of the
//     starting point of each step (C18), the reported one S of the final
//     evaluation; S below 1 gives c_E e; a negative or nonfinite S is refused;
//   - a single nucleus: converged at iteration 1;
//   - errors: cap exhausted (not_converged, the four measures in the
//     message), provider error prefixed with the evaluation and role,
//     nonfinite energy, trust-radius collapse, coincident nuclei after the
//     re-projection, inconsistent settings.
//
// Tolerances: rounding checks use small multiples of e times the scale of
// the compared quantity; distances at convergence use the bound
// |r - d| <= c tau_F / k implied by the force thresholds (c = 12, the
// stacked-gradient norm bounded by sqrt(n_c) times the RMS threshold, with a
// margin of 4 for the Wilson matrix of the triangle).

#include "mahoqc/optimization/optimization.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/linalg/backend_control.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
using namespace mahoqc;
using linalg::Matrix;
namespace opt = mahoqc::optimization;

int failures = 0;
std::string type_name;

void check(bool condition, const std::string& message) {
    if (!condition) {
        ++failures;
        std::cerr << "FAILED [" << type_name << "]: " << message << '\n';
    }
}

template <class Call> std::string error_of(Call call, ErrorKind kind, const std::string& what) {
    try {
        call();
    } catch (const Error& error) {
        check(error.kind() == kind, what + ": wrong error kind: " + error.what());
        return error.what();
    }
    check(false, what + ": no error");
    return {};
}

template <class R> R decimal(std::string_view text) { return parse_decimal<R>(std::string(text)); }

template <class R> system::Molecule<R> molecule(const std::vector<std::array<R, 3>>& positions) {
    io::SystemInput<R> input;
    input.geometry.unit = io::LengthUnit::bohr;
    for (const auto& p : positions) {
        io::Atom<R> atom;
        atom.element = "He";
        atom.position = p;
        input.geometry.atoms.push_back(atom);
    }
    input.charge = 0;
    input.multiplicity = 1;
    return system::make_molecule(input);
}

// A pair potential f(r) with derivative f'(r).
template <class R> struct PairTerm {
    Index a, b;
    std::function<std::pair<R, R>(const R&)> f;
};

template <class R> R distance(const Matrix<R>& g, Index a, Index b) {
    R s(0);
    for (Index d = 0; d < 3; ++d) {
        const R x = g(d, a) - g(d, b);
        s += x * x;
    }
    return math::sqrt(s);
}

template <class R> std::pair<R, Matrix<R>> pair_energy(const Matrix<R>& g, const std::vector<PairTerm<R>>& terms) {
    R energy(0);
    Matrix<R> gradient(3, g.columns());
    for (const auto& t : terms) {
        const R r = distance(g, t.a, t.b);
        const auto [value, slope] = t.f(r);
        energy += value;
        for (Index d = 0; d < 3; ++d) {
            const R component = slope * (g(d, t.a) - g(d, t.b)) / r;
            gradient(d, t.a) += component;
            gradient(d, t.b) -= component;
        }
    }
    return {energy, std::move(gradient)};
}

template <class R> std::function<std::pair<R, R>(const R&)> harmonic(R k, R r0) {
    return [k, r0](const R& r) -> std::pair<R, R> {
        const R x = r - r0;
        return {k * x * x / R(2), k * x};
    };
}

template <class R> std::function<std::pair<R, R>(const R&)> morse(R depth, R a, R r0) {
    return [depth, a, r0](const R& r) -> std::pair<R, R> {
        const R x = math::exp(R(-(a * (r - r0))));
        const R u = R(1) - x;
        return {depth * u * u, R(2) * depth * u * a * x};
    };
}

// The log of a run: the geometries and start arguments seen by the provider.
template <class R> struct Log {
    std::vector<std::optional<Index>> starts;
    Index calls = 0;
};

// A provider of a pair energy; `energy_shift(number, true energy)` modifies
// the reported energy (noise), `failure` makes evaluation `failure` throw.
// The energy scale S is the magnitude of the reported energy.
template <class R>
opt::Provider<R> pair_provider(const system::Molecule<R>& m, std::vector<PairTerm<std::type_identity_t<R>>> terms,
                               std::shared_ptr<Log<std::type_identity_t<R>>> log = nullptr,
                               std::function<std::type_identity_t<R>(Index, const std::type_identity_t<R>&)> energy_shift = {}) {
    if (!log) { log = std::make_shared<Log<R>>(); }
    auto evaluate = [terms, log, energy_shift](const Matrix<R>& g, std::optional<Index> start) -> opt::Evaluation<R> {
        const Index number = ++log->calls;
        log->starts.push_back(start);
        auto [energy, gradient] = pair_energy(g, terms);
        opt::Evaluation<R> evaluation;
        evaluation.energy = energy_shift ? energy_shift(number, energy) : energy;
        evaluation.energy_scale = R(math::abs(evaluation.energy));
        evaluation.gradient = std::move(gradient);
        evaluation.inner_iterations = 1;
        if (start) { evaluation.continuity = R(1); }
        return evaluation;
    };
    return opt::Provider<R>{evaluate, R(0), m};
}

template <class R> std::vector<std::array<R, 3>> diatomic(const R& length) {
    return {{R(0), R(0), R(-(length / R(2)))}, {R(0), R(0), R(length / R(2))}};
}

template <class R> R tau(const R& threshold, const R& k) { return R(12) * threshold / k; }

// The resolution of a boundary step: the bisection stops at a bracket of 8 e
// times its upper end or after 200 halvings (mpfr at 256 bits), so |p| / Delta
// is one to within 64 max(e, 2^-196).
template <class R> R bisection_resolution() {
    return R(64) * math::max(scalar_traits<R>::epsilon(), math::integer_power(R(2), Index{-196}));
}

// --- The parts. --------------------------------------------------------------

template <class R> Matrix<R> identity(Index n) {
    Matrix<R> m(n, n);
    for (Index i = 0; i < n; ++i) { m(i, i) = R(1); }
    return m;
}

template <class R> void test_step_and_update() {
    const R e = scalar_traits<R>::epsilon();
    const Matrix<R> z = identity<R>(3);
    Matrix<R> b(3, 3);
    b(0, 0) = R(1);
    b(1, 1) = R(2);
    b(2, 2) = R(4);
    // Newton step inside the ball: p = -B^{-1} g exactly.
    {
        const std::vector<R> g{R(1), R(2), R(4)};
        const auto step = opt::trust_region_step<R>(z, b, g, R(10));
        check(!step.boundary && step.multiplier == R(0), "Newton step expected");
        for (std::size_t k = 0; k < 3; ++k) { check(math::abs(R(step.displacement[k] + R(1))) <= R(4) * e, "Newton p = -1"); }
        // OPT-EQ-103 with eta = 0: m(p) - m(0) = -p^T B p / 2 = -7/2.
        check(math::abs(R(step.predicted + R(7) / R(2))) <= R(16) * e, "predicted change -7/2");
    }
    // Boundary step: B = I, g = (2, 0, 0), Delta = 1 gives eta = 1, p = (-1, 0, 0),
    // predicted -2 + 1/2 (hand derivation of OPT-EQ-101 and OPT-EQ-103).
    {
        const Matrix<R> unit = identity<R>(3);
        const std::vector<R> g{R(2), R(0), R(0)};
        const auto step = opt::trust_region_step<R>(z, unit, g, R(1));
        check(step.boundary, "boundary step expected");
        check(math::abs(R(step.multiplier - R(1))) <= R(64) * e, "eta = 1");
        check(math::abs(R(step.displacement[0] + R(1))) <= R(64) * e, "p_x = -1");
        check(math::abs(R(step.predicted + R(3) / R(2))) <= R(64) * e, "predicted -3/2");
        // A general boundary step: (B + eta I) p = -g and |p| = Delta.
        const std::vector<R> h{R(3), R(-1), R(2)};
        const opt::Step<R> general = opt::trust_region_step<R>(z, b, h, R(1) / R(2));
        R length(0);
        for (const R& x : general.displacement) { length += x * x; }
        check(math::abs(R(math::sqrt(length) - R(1) / R(2))) <= bisection_resolution<R>(), "|p| = Delta");
        // The step of the upper bracket end lies inside the ball: |p| <= Delta
        // without tolerance (B diagonal and Z = I, so the step components
        // are the reduced components without a rounding rotation).
        check(math::sqrt(length) <= R(1) / R(2), "boundary step inside the ball (exact)");
        check(math::abs(step.displacement[0]) <= R(1), "boundary step inside the ball, B = I (exact)");
        for (Index k = 0; k < 3; ++k) {
            const R residual = (b(k, k) + general.multiplier) * general.displacement[static_cast<std::size_t>(k)] +
                               h[static_cast<std::size_t>(k)];
            check(math::abs(residual) <= R(256) * e, "(B + eta I) p = -g");
        }
    }
    // A nonpositive reduced B is refused.
    {
        Matrix<R> bad = identity<R>(3);
        bad(1, 1) = R(-1);
        const std::vector<R> g{R(1), R(1), R(1)};
        error_of([&] { opt::trust_region_step<R>(z, bad, g, R(1)); }, ErrorKind::numerical_failure, "nonpositive B");
    }
    // The update in a two-dimensional subspace of R^3: secant property in the
    // subspace, symmetry, and k_0 on the complement.
    {
        Matrix<R> sub(3, 2);
        sub(0, 0) = R(1);
        sub(1, 1) = R(1);
        Matrix<R> h = identity<R>(3);
        const std::vector<R> s{R(1), R(1) / R(2), R(7)}, y{R(3), R(1), R(5)};
        check(opt::bfgs_update<R>(h, sub, s, y, R(1) / R(2)) == opt::HessianUpdate::bfgs, "update applied");
        // In the subspace: B+ s_red = y_red.
        check(math::abs(R(h(0, 0) * s[0] + h(0, 1) * s[1] - y[0])) <= R(64) * e, "secant x");
        check(math::abs(R(h(1, 0) * s[0] + h(1, 1) * s[1] - y[1])) <= R(64) * e, "secant y");
        check(h(0, 1) == h(1, 0) && h(2, 0) == R(0) && h(2, 1) == R(0), "symmetric, no coupling to the complement");
        check(h(2, 2) == R(1) / R(2), "complement k_0");
        // Negative curvature along the step: skipped, B unchanged.
        Matrix<R> before = identity<R>(3);
        const std::vector<R> back{R(-3), R(-1), R(0)};
        check(opt::bfgs_update<R>(before, sub, s, back, R(1) / R(2)) == opt::HessianUpdate::skipped, "update skipped");
        check(before(0, 0) == R(1) && before(2, 2) == R(1), "B unchanged on skip");
        // Positive but below the margin: y^T s = e < sqrt(e) |y| |s|, skipped.
        const std::vector<R> along{R(1), R(0), R(0)}, across{e, R(1), R(0)};
        check(opt::bfgs_update<R>(before, sub, along, across, R(1) / R(2)) == opt::HessianUpdate::skipped,
              "update skipped below the margin sqrt(e) |y| |s|");
    }
    // The measures of OPT-EQ-006.
    {
        const std::vector<R> g{R(3), R(-4), R(0)}, p{R(0), R(1), R(-2)};
        const auto m = opt::measures(g, p);
        check(m.max_force == R(4) && m.max_displacement == R(2), "max measures");
        check(math::abs(R(m.rms_force * m.rms_force - R(25) / R(3))) <= R(16) * e, "rms force");
        check(math::abs(R(m.rms_displacement * m.rms_displacement - R(5) / R(3))) <= R(16) * e, "rms displacement");
    }
}

// The harmonic diatomic of the hand derivation: E = (R - 3/2)^2 / 2 from
// R = 4. Along the stretch coordinate t (R changes by sqrt(2) t) the
// curvature is 2 and B_0 = 1/2. Step 1 is on the boundary (t = -3/10), the
// model is exact after the first update, so rho > 3/4 on the boundary twice
// (radius 3/5, then min(6/5, 1) = 1), then the Newton step (|p| < 9/10)
// reaches R_0 with radius 1 unchanged.
template <class R> void test_harmonic_diatomic() {
    const R r0 = R(3) / R(2);
    auto log = std::make_shared<Log<R>>();
    const opt::Provider<R> provider = pair_provider(molecule(diatomic(R(4))), {{0, 1, harmonic<R>(R(1), r0)}}, log);
    const auto settings = opt::default_settings<R>();
    const auto result = opt::optimize<R>(provider, settings, std::nullopt);
    check(result.iterations.size() == 4, "four evaluations, found " + std::to_string(result.iterations.size()));
    const std::vector<R> radii{R(3) / R(10), R(3) / R(5), R(1), R(1)};
    for (std::size_t i = 0; i < result.iterations.size() && i < radii.size(); ++i) {
        const auto& row = result.iterations[i];
        check(row.iteration == static_cast<Index>(i + 1), "row numbers");
        check(row.accepted, "every step accepted");
        check(row.trust_radius == radii[i], "radius sequence at row " + std::to_string(i + 1));
        check(row.hessian_update == (i == 0 ? opt::HessianUpdate::none : opt::HessianUpdate::bfgs), "update decisions");
        check(i == 0 ? !row.ratio && !row.energy_change && !row.branch_overlap : row.ratio && row.branch_overlap, "ratio presence");
        if (i > 0 && row.ratio) { check(*row.ratio > R(3) / R(4) && *row.ratio < R(5) / R(4), "ratio near one"); }
    }
    // The first ratio by hand: g_t = sqrt(2) * 5/2, t = -3/10, Delta m = g_t t + t^2/4,
    // Delta E from E(4) and E(4 - 3 sqrt(2)/10).
    {
        const R root2 = math::sqrt(R(2));
        const R gt = root2 * R(5) / R(2), t = R(-3) / R(10);
        const R predicted = gt * t + t * t / R(4);
        const R moved = R(4) + root2 * t - r0;
        const R actual = moved * moved / R(2) - R(25) / R(8);
        const R expected = actual / predicted;
        check(math::abs(R(*result.iterations[1].ratio - expected)) <=
                  R(4096) * scalar_traits<R>::epsilon() + R(64) * bisection_resolution<R>(),
              "first ratio by hand");
    }
    check(math::abs(R(distance(result.final_geometry, 0, 1) - r0)) <= tau<R>(settings.max_force, R(1)), "R_0 reached");
    check(result.final_evaluation_number == 4 && result.trajectory.size() == 4, "trajectory of accepted points");
    check(result.search_dimension == 1 && result.external_count == 5, "linear: one search direction, five external");
    check(log->starts.size() == 4 && !log->starts[0] && *log->starts[1] == 1 && *log->starts[3] == 3,
          "start argument names the accepted point");
    check(opt::converged(result.final_measures, settings), "final measures converged");
}

template <class R> void test_rejection_and_skip() {
    const auto settings = opt::default_settings<R>();
    // Stiff: curvature 2 k = 200 along t; the first boundary step t = -3/10
    // overshoots R_0 by 0.32 from 0.1 above: rho < 0, rejected, radius 3/40.
    {
        const R r0 = R(3) / R(2);
        const opt::Provider<R> provider =
            pair_provider(molecule(diatomic(R(r0 + R(1) / R(10)))), {{0, 1, harmonic<R>(R(100), r0)}});
        const auto result = opt::optimize<R>(provider, settings, std::nullopt);
        const auto& row = result.iterations.at(1);
        check(!row.accepted && row.ratio && *row.ratio <= R(0), "stiff step rejected");
        check(math::abs(R(row.trust_radius - R(3) / R(40))) <= bisection_resolution<R>(), "radius |p|/4");
        check(row.hessian_update == opt::HessianUpdate::bfgs, "update on a rejected point");
        check(math::abs(R(distance(result.final_geometry, 0, 1) - r0)) <= tau<R>(settings.max_force, R(100)), "stiff minimum");
    }
    // Morse beyond the inflection point (R_0 + ln 2 = 2.19): moving inward
    // raises the gradient, y^T s < 0, the first update is skipped; the
    // energy decreases, so the step is accepted.
    {
        const R r0 = R(3) / R(2);
        const opt::Provider<R> provider = pair_provider(molecule(diatomic(R(4))), {{0, 1, morse<R>(R(1), R(1), r0)}});
        const auto result = opt::optimize<R>(provider, settings, std::nullopt);
        const auto& row = result.iterations.at(1);
        check(row.accepted && row.hessian_update == opt::HessianUpdate::skipped, "skipped update beyond inflection");
        check(math::abs(R(distance(result.final_geometry, 0, 1) - r0)) <= tau<R>(settings.max_force, R(2)), "Morse minimum");
    }
}

// The triangle with sides 2, 5/2, 3 bohr (atoms 0-1, 1-2, 0-2).
template <class R> std::vector<std::array<R, 3>> triangle_start() {
    return {{R(0), R(0), R(0)}, {R(2), R(1) / R(4), R(0)}, {R(1) / R(2), R(5) / R(2), R(1) / R(8)}};
}

template <class R> void test_soft_and_stiff() {
    const auto settings = opt::default_settings<R>();
    const std::array<R, 3> k{R(100), R(1), R(1) / R(1000)};
    const std::array<R, 3> d{R(2), R(5) / R(2), R(3)};
    const std::vector<PairTerm<R>> terms{{0, 1, harmonic<R>(k[0], d[0])}, {1, 2, harmonic<R>(k[1], d[1])},
                                         {0, 2, harmonic<R>(k[2], d[2])}};
    const auto result = opt::optimize<R>(pair_provider(molecule(triangle_start<R>()), terms), settings, std::nullopt);
    const std::array<std::pair<Index, Index>, 3> pairs{{{0, 1}, {1, 2}, {0, 2}}};
    for (std::size_t i = 0; i < 3; ++i) {
        const R error = math::abs(R(distance(result.final_geometry, pairs[i].first, pairs[i].second) - d[i]));
        check(error <= tau<R>(settings.max_force, k[i]), "spring " + std::to_string(i) + " within the force bound");
        if (i == 2) {
            std::cout << type_name << " soft-mode distance error " << format_decimal(error) << " bohr after "
                      << result.iterations.size() << " evaluations\n";
        }
    }
    check(result.search_dimension == 3 && result.external_count == 6, "nonlinear: three search directions");
}

// A concave pair term E = -(R - 2)^2 / 2
// from R = 17/8: dE/dR = -1/8, g_t = -sqrt(2)/8 along the stretch t, and the
// Newton step sqrt(2)/4 exceeds Delta_0, so step 1 is the boundary step
// t = 3/10 with the predicted change g_t t + t^2/4 (about -0.0305). The
// energy of evaluation 2 is set to E_1 plus a tenth of that change: rho is
// about 1/10, accepted, radius |p|/4 = 3/40. The gradient grows along the
// step (negative curvature), so the update is skipped. With user thresholds
// 1 (forces) and 1/10 (displacements) row 1 fails on the displacement
// (3/10 / sqrt(2) = 0.21) and row 2 converges (3/40 / sqrt(2) = 0.053).
template <class R> void test_convergence_after_skip() {
    auto settings = opt::default_settings<R>();
    settings.max_force = settings.rms_force = R(1);
    settings.max_displacement = settings.rms_displacement = R(1) / R(10);
    const R t = R(3) / R(10), gt = R(-(math::sqrt(R(2)) / R(8)));
    const R predicted = gt * t + t * t / R(4);
    const R first = R(-1) / R(128);
    const opt::Provider<R> provider =
        pair_provider(molecule(diatomic<R>(R(17) / R(8))), {{0, 1, harmonic<R>(R(-1), R(2))}}, nullptr,
                      [first, predicted](Index number, const R& energy) -> R {
                          return number == 2 ? R(first + predicted / R(10)) : energy;
                      });
    const auto result = opt::optimize<R>(provider, settings, std::nullopt);
    check(result.iterations.size() == 2, "skipped update: two evaluations, found " +
                                             std::to_string(result.iterations.size()));
    const auto& row = result.iterations.at(1);
    check(row.accepted && row.hessian_update == opt::HessianUpdate::skipped && row.ratio &&
              *row.ratio > R(0) && *row.ratio < R(1) / R(4),
          "skipped update: accepted with 0 < rho < 1/4, update skipped");
}

// A Rosenbrock-like valley in u = r_01 - 1, v = r_12 - 1 (minimum at
// r_01 = r_12 = 2), E = (1 - u)^2 + 10 (v - u^2)^2, plus a spring on r_02.
template <class R> void test_rosenbrock() {
    auto settings = opt::default_settings<R>();
    settings.max_evaluations = 200;
    struct Valley {
        std::pair<R, Matrix<R>> operator()(const Matrix<R>& g) const {
            const R u = distance(g, 0, 1) - R(1), v = distance(g, 1, 2) - R(1);
            const R w = v - u * u;
            const R energy = (R(1) - u) * (R(1) - u) + R(10) * w * w;
            const R du = R(-2) * (R(1) - u) - R(40) * w * u, dv = R(20) * w;
            auto spring = pair_energy(g, std::vector<PairTerm<R>>{{0, 2, harmonic<R>(R(1), R(3))}});
            Matrix<R> gradient = std::move(spring.second);
            const std::array<std::pair<Index, Index>, 2> pairs{{{0, 1}, {1, 2}}};
            const std::array<R, 2> slopes{du, dv};
            for (std::size_t i = 0; i < 2; ++i) {
                const auto [a, b] = pairs[i];
                const R r = distance(g, a, b);
                for (Index c = 0; c < 3; ++c) {
                    const R component = slopes[i] * (g(c, a) - g(c, b)) / r;
                    gradient(c, a) += component;
                    gradient(c, b) -= component;
                }
            }
            return {R(energy + spring.first), std::move(gradient)};
        }
    };
    auto evaluate = [](const Matrix<R>& g, std::optional<Index>) -> opt::Evaluation<R> {
        auto [energy, gradient] = Valley{}(g);
        opt::Evaluation<R> evaluation;
        evaluation.energy = energy;
        evaluation.energy_scale = R(math::abs(evaluation.energy));
        evaluation.gradient = std::move(gradient);
        return evaluation;
    };
    const std::vector<std::array<R, 3>> start{{R(0), R(0), R(0)}, {R(3) / R(2), R(0), R(0)}, {R(1), R(2), R(0)}};
    const auto result = opt::optimize<R>(opt::Provider<R>{evaluate, R(0), molecule(start)}, settings, std::nullopt);
    // Near the minimum the Hessian in (u, v) has a smallest eigenvalue of
    // about 0.4; allow the force bound with that curvature.
    check(math::abs(R(distance(result.final_geometry, 0, 1) - R(2))) <= tau<R>(settings.max_force, R(1) / R(4)),
          "valley minimum u");
    check(math::abs(R(distance(result.final_geometry, 1, 2) - R(2))) <= tau<R>(settings.max_force, R(1) / R(4)),
          "valley minimum v");
    std::cout << type_name << " Rosenbrock-like valley: " << result.iterations.size() << " evaluations\n";
}

template <class R> void test_invariance() {
    const auto settings = opt::default_settings<R>();
    const std::vector<PairTerm<R>> terms{{0, 1, harmonic<R>(R(1), R(2))}, {1, 2, morse<R>(R(1), R(1), R(5) / R(2))},
                                         {0, 2, harmonic<R>(R(1) / R(2), R(3))}};
    const auto start = triangle_start<R>();
    // A rational rotation (Pythagorean 3-4-5 about z then 5-12-13 about x) and a translation.
    std::vector<std::array<R, 3>> moved;
    for (const auto& p : start) {
        const R x = (R(3) * p[0] - R(4) * p[1]) / R(5), y = (R(4) * p[0] + R(3) * p[1]) / R(5);
        const R y2 = (R(5) * y - R(12) * p[2]) / R(13), z2 = (R(12) * y + R(5) * p[2]) / R(13);
        moved.push_back({R(x + R(7)), R(y2 - R(3)), R(z2 + R(1) / R(2))});
    }
    const auto a = opt::optimize<R>(pair_provider(molecule(start), terms), settings, std::nullopt);
    const auto b = opt::optimize<R>(pair_provider(molecule(moved), terms), settings, std::nullopt);
    const R e = scalar_traits<R>::epsilon();
    check(a.iterations.size() == b.iterations.size(), "same number of evaluations");
    for (std::size_t i = 0; i < a.iterations.size() && i < b.iterations.size(); ++i) {
        check(math::abs(R(a.iterations[i].energy - b.iterations[i].energy)) <=
                  R(4096) * e * math::max(R(1), R(math::abs(a.iterations[i].energy))),
              "same energies along the path");
    }
    const std::array<std::pair<Index, Index>, 3> pairs{{{0, 1}, {1, 2}, {0, 2}}};
    for (const auto& [i, j] : pairs) {
        check(math::abs(R(distance(a.final_geometry, i, j) - distance(b.final_geometry, i, j))) <=
                  R(2) * tau<R>(settings.max_force, R(1) / R(2)),
              "same final internal geometry");
    }
    // The centroid does not move (steps orthogonal to the translations).
    for (Index d = 0; d < 3; ++d) {
        R c0(0), c1(0);
        for (Index atom = 0; atom < 3; ++atom) {
            c0 += a.trajectory.front()(d, atom);
            c1 += a.final_geometry(d, atom);
        }
        check(math::abs(R(c0 - c1)) <= R(1024) * e * R(8), "centroid fixed");
    }
}

// C2v-like constraint: atom 0 on the y axis, atoms 1 and 2 mirror images
// under x -> -x. Pi_sym is the average of the identity and the mirror.
template <class R> opt::SymmetryConstraint<R> mirror_constraint() {
    Matrix<R> p(9, 9);
    const R half = R(1) / R(2);
    // Atom 0 maps to itself with x -> -x.
    p(1, 1) = R(1);
    p(2, 2) = R(1);
    // Atoms 1 and 2 swap with x -> -x: (v1x - v2x)/2, (v1y + v2y)/2, (v1z + v2z)/2.
    for (Index d = 0; d < 3; ++d) {
        const R sign = d == 0 ? R(-1) : R(1);
        p(3 + d, 3 + d) = half;
        p(6 + d, 6 + d) = half;
        p(3 + d, 6 + d) = R(sign * half);
        p(6 + d, 3 + d) = R(sign * half);
    }
    return {{R(0), R(0), R(0)}, std::move(p)};
}

template <class R> void test_symmetry_constraint() {
    const auto settings = opt::default_settings<R>();
    const std::vector<PairTerm<R>> terms{{0, 1, harmonic<R>(R(1), R(2))}, {0, 2, harmonic<R>(R(1), R(2))},
                                         {1, 2, harmonic<R>(R(1) / R(4), R(3))}};
    const std::vector<std::array<R, 3>> start{{R(0), R(1), R(0)}, {R(-1), R(0), R(0)}, {R(1), R(0), R(0)}};
    const std::optional<opt::SymmetryConstraint<R>> constraint = mirror_constraint<R>();
    const auto result = opt::optimize<R>(pair_provider(molecule(start), terms), settings, constraint);
    const R e = scalar_traits<R>::epsilon();
    for (const auto& g : result.trajectory) {
        check(g(0, 0) == R(0) || math::abs(g(0, 0)) <= R(64) * e, "atom 0 on the mirror");
        check(math::abs(R(g(0, 1) + g(0, 2))) <= R(64) * e && math::abs(R(g(1, 1) - g(1, 2))) <= R(64) * e,
              "atoms 1 and 2 mirror images");
    }
    check(math::abs(R(distance(result.final_geometry, 1, 2) - R(3))) <= tau<R>(settings.max_force, R(1) / R(4)), "symmetric minimum");
    check(result.search_dimension == 2, "two symmetric internal coordinates");
}

// The unresolved-energy rule (design table, first row): with epsilon_E far
// above every predicted change, energies carrying +1/100 of noise at every
// trial point never decide acceptance; a stiff overshoot (gradient grows and
// points along the step) is rejected, a step with g_new . p <= 0 accepted.
template <class R> void test_unresolved_rule() {
    auto settings = opt::default_settings<R>();
    // epsilon_E = 1000 max(1, S) with S = |E| (pair_provider), far above every predicted change.
    settings.energy_resolution_factor = R(1000) / scalar_traits<R>::epsilon();
    const R r0 = R(3) / R(2);
    // The reported energy rises by 1/10 per evaluation, more than any true decrease.
    const auto noise = [](Index number, const R& energy) -> R {
        return R(energy + math::from_integer<R>(number) / R(10));
    };
    // Soft harmonic: steps do not overshoot; every step raises the reported
    // energy by the noise but has g_new . p <= 0, and is accepted.
    {
        const opt::Provider<R> provider = pair_provider(molecule(diatomic(R(2))), {{0, 1, harmonic<R>(R(1) / R(4), r0)}}, nullptr, noise);
        const auto result = opt::optimize<R>(provider, settings, std::nullopt);
        for (std::size_t i = 1; i < result.iterations.size(); ++i) {
            const auto& row = result.iterations[i];
            check(!row.ratio, "ratio null when unresolved");
            check(row.accepted, "accepted on the gradient although the energy rose");
            check(row.energy_change && *row.energy_change > R(0), "energy rose by the noise");
        }
        check(math::abs(R(distance(result.final_geometry, 0, 1) - r0)) <= tau<R>(settings.max_force, R(1) / R(2)), "noisy minimum");
    }
    // Stiff: the first step overshoots, the projected gradient grows and has a
    // positive component along the step: rejected, radius |p|/4, radius
    // otherwise unchanged on acceptance.
    {
        const opt::Provider<R> provider =
            pair_provider(molecule(diatomic(R(r0 + R(1) / R(10)))), {{0, 1, harmonic<R>(R(100), r0)}}, nullptr, noise);
        const auto result = opt::optimize<R>(provider, settings, std::nullopt);
        const auto& row = result.iterations.at(1);
        check(!row.accepted && !row.ratio, "uphill gradient step rejected in the noise band");
        check(math::abs(R(row.trust_radius - R(3) / R(40))) <= bisection_resolution<R>(), "radius |p|/4 in the noise band");
        for (std::size_t i = 2; i < result.iterations.size(); ++i) {
            const auto& next = result.iterations[i];
            if (next.accepted) {
                check(next.trust_radius == result.iterations[i - 1].trust_radius, "radius unchanged on acceptance");
            }
        }
    }
}

// The two cases of the unresolved-energy rule in which its two conditions
// differ (owner rule: accept if g_new . p <= 0 OR |g_new| <= |g|). The
// energy is unresolved at every step (epsilon_E far above every predicted
// change) and the reported energy rises with every evaluation.
//   A: harmonic of curvature k = 3/8 from R = 7/4 (R_0 = 3/2). With B_0 = 1/2
//      along t (R changes by sqrt(2) t, curvature 2k = 3/4 along t) the
//      Newton step changes R by -4 f' = -3/2 (R - R_0) = -3/8 (|t| = 0.27 <
//      3/10): it overshoots to R - R_0 = -1/8, the gradient halves and turns
//      along the step (g_new . p > 0, |g_new| = |g|/2): accepted, radius 3/10
//      unchanged.
//   A': A with a constant translational gradient (1, 0, 0) on both nuclei; it
//      is orthogonal to the search space, so the projected rule decides as
//      in A (the unprojected norm would exceed |g|).
//   B: Morse (D = 1, a = 1, R_0 = 3/2) from R = 4, beyond the inflection
//      point: the first step is on the boundary (|t| = 3/10), moves inward,
//      and the gradient grows while still pointing along -p (g_new . p < 0,
//      |g_new| > |g|): accepted, radius 3/10 unchanged.
template <class R> void test_unresolved_band_cases() {
    auto settings = opt::default_settings<R>();
    settings.energy_resolution_factor = R(1000) / scalar_traits<R>::epsilon();
    const R r0 = R(3) / R(2);
    const auto noise = [](Index number, const R& energy) -> R {
        return R(energy + math::from_integer<R>(number) / R(10));
    };
    const auto first_row = [&](const opt::OptimizationResult<R>& result, const std::string& name) {
        const auto& row = result.iterations.at(1);
        check(!row.ratio && row.energy_change && *row.energy_change > R(0), name + ": unresolved, energy rose");
        check(row.accepted, name + ": accepted");
        check(row.trust_radius == R(3) / R(10), name + ": radius unchanged on acceptance");
    };
    // A case whose run fails (e.g. a collapse after wrong rejections) is a
    // failed check of that case, not an abort of the test.
    const auto run_case = [&](const opt::Provider<R>& provider, const std::string& name,
                              const std::function<void(const opt::OptimizationResult<R>&)>& more) {
        try {
            const auto result = opt::optimize<R>(provider, settings, std::nullopt);
            first_row(result, name);
            if (more) { more(result); }
        } catch (const Error& error) {
            check(false, name + ": the run failed: " + error.what());
        }
    };
    {
        const opt::Provider<R> provider =
            pair_provider(molecule(diatomic<R>(R(7) / R(4))), {{0, 1, harmonic<R>(R(3) / R(8), r0)}}, nullptr, noise);
        run_case(provider, "overshoot to a smaller gradient", [&](const opt::OptimizationResult<R>& result) {
            // The accepted point: R_0 - 1/8 (Newton step exact up to rounding).
            check(math::abs(R(distance(result.trajectory.at(1), 0, 1) - R(r0 - R(1) / R(8)))) <=
                      R(64) * scalar_traits<R>::epsilon(),
                  "overshoot lands at R_0 - 1/8");
        });
    }
    {
        const opt::Provider<R> base =
            pair_provider(molecule(diatomic<R>(R(7) / R(4))), {{0, 1, harmonic<R>(R(3) / R(8), r0)}}, nullptr, noise);
        auto evaluate = [inner = base.evaluate](const Matrix<R>& g, std::optional<Index> start) -> opt::Evaluation<R> {
            opt::Evaluation<R> evaluation = inner(g, start);
            evaluation.gradient(0, 0) += R(1);
            evaluation.gradient(0, 1) += R(1);
            return evaluation;
        };
        run_case(opt::Provider<R>{evaluate, R(0), base.molecule}, "overshoot with a translational gradient", {});
    }
    {
        const opt::Provider<R> provider =
            pair_provider(molecule(diatomic<R>(R(4))), {{0, 1, morse<R>(R(1), R(1), r0)}}, nullptr, noise);
        run_case(provider, "downhill to a larger gradient", [&](const opt::OptimizationResult<R>& result) {
            // The premise of the case: the gradient norm grew.
            check(result.iterations.at(1).measures.max_force > result.iterations.at(0).measures.max_force,
                  "downhill to a larger gradient: the gradient grew");
        });
    }
}

// The convergence test of OPT-EQ-006 (both halves) and its application at
// row 1 (design C3).
//   a: harmonic k = 1/8 (R_0 = 3/2) from R_0 + 4 tau_F, so |f'| = tau_F / 2:
//      the force tests pass at row 1, while the predicted Newton step
//      (Delta R = -4 f', max displacement 2 |f'| = tau_F) fails a user
//      displacement threshold of tau_F / 2: the run continues and its final
//      measures pass all four tests.
//   b: the start is the minimum, R = R_0 = 3/2 dyadic, so the gradient is
//      exactly zero: one evaluation, converged at row 1, no step taken.
template <class R> void test_convergence_tests() {
    const R r0 = R(3) / R(2);
    {
        auto settings = opt::default_settings<R>();
        settings.max_displacement = settings.max_force / R(2);
        settings.rms_displacement = settings.max_force / R(2);
        auto log = std::make_shared<Log<R>>();
        const opt::Provider<R> provider = pair_provider(
            molecule(diatomic<R>(R(r0 + R(4) * settings.max_force))), {{0, 1, harmonic<R>(R(1) / R(8), r0)}}, log);
        const auto result = opt::optimize<R>(provider, settings, std::nullopt);
        const auto& first = result.iterations.front().measures;
        check(opt::forces_converged(first, settings) && !opt::converged(first, settings),
              "row 1: forces pass, displacement fails");
        check(result.iterations.size() > 1 && log->calls > 1, "the run continues past row 1");
        const auto& m = result.final_measures;
        check(m.max_force <= settings.max_force && m.rms_force <= settings.rms_force &&
                  m.max_displacement <= settings.max_displacement && m.rms_displacement <= settings.rms_displacement,
              "all four final measures pass");
    }
    {
        const auto settings = opt::default_settings<R>();
        auto log = std::make_shared<Log<R>>();
        const opt::Provider<R> provider = pair_provider(molecule(diatomic<R>(r0)), {{0, 1, harmonic<R>(R(1), r0)}}, log);
        const auto result = opt::optimize<R>(provider, settings, std::nullopt);
        check(result.iterations.size() == 1 && log->calls == 1 && result.final_evaluation_number == 1,
              "start at the minimum: one evaluation");
        check(result.trajectory.size() == 1 && result.final_measures.max_force == R(0) &&
                  result.final_measures.max_displacement == R(0),
              "start at the minimum: no step");
        check(result.search_dimension == 1, "start at the minimum: converged by the test, not an empty space");
    }
}

// Rows of the radius table derived by hand (design, "Optimizer (part C)").
// Harmonic k = 1/8, R_0 = 3/2, from R = 7/4: f' = 1/32, g_t = sqrt(2)/32,
// B_0 = 1/2, the Newton step t = -sqrt(2)/16 (|p| = 0.088 < 9/10 Delta_0 =
// 0.27) moves R by -1/8; predicted change g_t t + t^2/4 = -1/512; true
// energies E(7/4) = 1/256, E(13/8) = 1/1024.
//   true energies: rho = (-3/1024)/(-1/512) = 3/2 > 3/4 inside the ball:
//     accepted, radius 3/10 unchanged;
//   E_2 raised by 1: rho <= 0, rejected, radius |p|/4 = sqrt(2)/64;
//   E_2 = E_1 - 1/5120: rho = 1/10, accepted, radius |p|/4 = sqrt(2)/64.
template <class R> void test_radius_table() {
    const auto settings = opt::default_settings<R>();
    const R e = scalar_traits<R>::epsilon(), r0 = R(3) / R(2);
    const R shrunk = math::sqrt(R(2)) / R(64);
    const auto run_with = [&](std::function<R(Index, const R&)> shift) -> opt::OptimizationResult<R> {
        return opt::optimize<R>(pair_provider(molecule(diatomic<R>(R(7) / R(4))), {{0, 1, harmonic<R>(R(1) / R(8), r0)}},
                                              nullptr, std::move(shift)),
                                settings, std::nullopt);
    };
    {
        const opt::OptimizationResult<R> result = run_with({});
        const auto& row = result.iterations.at(1);
        check(row.accepted && row.ratio && math::abs(R(*row.ratio - R(3) / R(2))) <= R(256) * e,
              "rho = 3/2 inside the ball");
        check(row.trust_radius == R(3) / R(10), "rho > 3/4 with |p| < 9/10 Delta: radius unchanged");
    }
    {
        const opt::OptimizationResult<R> result =
            run_with([](Index number, const R& energy) -> R { return number == 2 ? R(energy + R(1)) : energy; });
        const auto& row = result.iterations.at(1);
        check(!row.accepted && row.ratio && *row.ratio <= R(0), "Newton step rejected with rho <= 0");
        check(math::abs(R(row.trust_radius - shrunk)) <= R(64) * e, "rho <= 0: radius |p|/4 of the Newton step");
    }
    {
        const opt::OptimizationResult<R> result =
            run_with([](Index number, const R& energy) -> R { return number == 2 ? R(R(1) / R(256) - R(1) / R(5120)) : energy; });
        const auto& row = result.iterations.at(1);
        check(row.accepted && row.ratio && math::abs(R(*row.ratio - R(1) / R(10))) <= R(256) * e,
              "accepted with rho = 1/10");
        check(math::abs(R(row.trust_radius - shrunk)) <= R(64) * e, "0 < rho < 1/4: radius |p|/4");
    }
}

// The energy resolution follows the provider's energy scale S (C18, owner
// decision 2026-12-14): epsilon_E = c_E e max(1, S) with S of the point the
// step starts from, and the reported resolution with S of the final
// evaluation. Harmonic k = 1/8, R_0 = 3/2, from R = 7/4 as in
// test_radius_table: the predicted change of the first step is -1/512.
//   S = |E| (about 1/256): epsilon_E = c_E e, resolved, rho = 3/2;
//   S = 1/(8 e) at evaluation 1: epsilon_E = c_E/8 = 2 > 1/512, unresolved (no
//     ratio), accepted by the gradient rule (g_new . p < 0);
//   S = 1/(8 e) at evaluation 2 only (the trial point): resolved, since the
//     scale of the starting point decides;
//   Both accept evaluation 2 at R = 13/8. With updated stretch curvature
//   1/4 the predicted change to the minimum is -1/1024. Evaluation 3
//   is unresolved only if evaluation 2 supplied the large scale.
//   S = 4 at every evaluation: the reported resolution is exactly 64 e;
//   S = 1/4: max(1, S) = 1, the reported resolution is c_E e;
//   a negative S is internal_error, a nonfinite S numerical_failure.
template <class R> void test_energy_scale() {
    const auto settings = opt::default_settings<R>();
    const R e = scalar_traits<R>::epsilon(), r0 = R(3) / R(2);
    const opt::Provider<R> base = pair_provider(molecule(diatomic<R>(R(7) / R(4))), {{0, 1, harmonic<R>(R(1) / R(8), r0)}});
    const auto with_scale = [&](std::function<std::optional<R>(Index)> scale) -> opt::Provider<R> {
        auto count = std::make_shared<Index>(0);
        auto evaluate = [inner = base.evaluate, scale, count](const Matrix<R>& g, std::optional<Index> start) -> opt::Evaluation<R> {
            opt::Evaluation<R> evaluation = inner(g, start);
            if (const std::optional<R> s = scale(++*count)) { evaluation.energy_scale = *s; }
            return evaluation;
        };
        return opt::Provider<R>{evaluate, R(0), base.molecule};
    };
    const R large = R(1) / (R(8) * e);
    {
        const opt::OptimizationResult<R> result = opt::optimize<R>(with_scale([](Index) -> std::optional<R> { return std::optional<R>{}; }), settings, std::nullopt);
        const auto& row = result.iterations.at(1);
        check(row.ratio && math::abs(R(*row.ratio - R(3) / R(2))) <= R(256) * e, "scale |E|: resolved, rho = 3/2");
    }
    {
        const opt::OptimizationResult<R> result = opt::optimize<R>(
            with_scale([large](Index n) -> std::optional<R> { return n == 1 ? std::optional<R>{large} : std::optional<R>{}; }), settings,
            std::nullopt);
        const auto& row = result.iterations.at(1);
        check(!row.ratio && row.accepted && row.energy_change && *row.energy_change < R(0),
              "large scale at the starting point: unresolved, accepted on the gradient");
        check(result.iterations.size() >= 3 && result.iterations.at(2).ratio.has_value(),
              "scale drops after evaluation 1: next trial resolved");
    }
    {
        const opt::OptimizationResult<R> result = opt::optimize<R>(
            with_scale([large](Index n) -> std::optional<R> { return n == 2 ? std::optional<R>{large} : std::optional<R>{}; }), settings,
            std::nullopt);
        const auto& row = result.iterations.at(1);
        check(row.ratio && row.accepted, "large scale at the trial point only: resolved and accepted");
        check(result.iterations.size() >= 3 && !result.iterations.at(2).ratio,
              "scale rises at evaluation 2: next trial unresolved");
    }
    {
        const opt::OptimizationResult<R> result = opt::optimize<R>(with_scale([](Index) -> std::optional<R> { return std::optional<R>{R(4)}; }), settings, std::nullopt);
        check(result.energy_resolution == R(64) * e, "reported resolution c_E e S with S = 4");
        check(result.iterations.at(1).ratio.has_value(), "S = 4: resolved");
    }
    {
        const opt::OptimizationResult<R> result =
            opt::optimize<R>(with_scale([](Index) -> std::optional<R> { return std::optional<R>{R(1) / R(4)}; }), settings, std::nullopt);
        check(result.energy_resolution == R(16) * e, "reported resolution c_E e for S below 1");
    }
    const opt::Provider<R> negative = with_scale([](Index) -> std::optional<R> { return std::optional<R>{R(-1)}; });
    error_of([&] { opt::optimize<R>(negative, settings, std::nullopt); }, ErrorKind::internal_error, "negative energy scale");
    const opt::Provider<R> nonfinite = with_scale([](Index n) -> std::optional<R> {
        return n == 2 ? std::optional<R>{R(R(1) / R(0))} : std::optional<R>{};
    });
    error_of([&] { opt::optimize<R>(nonfinite, settings, std::nullopt); }, ErrorKind::numerical_failure,
             "nonfinite energy scale");
}

template <class R> void test_single_atom_and_errors() {
    const auto settings = opt::default_settings<R>();
    // A single nucleus: one evaluation, converged at iteration 1.
    {
        auto evaluate = [](const Matrix<R>&, std::optional<Index>) -> opt::Evaluation<R> {
            opt::Evaluation<R> evaluation;
            evaluation.energy = R(-1);
            evaluation.energy_scale = R(math::abs(evaluation.energy));
            evaluation.gradient = Matrix<R>(3, 1);
            return evaluation;
        };
        const auto result = opt::optimize<R>(
            opt::Provider<R>{evaluate, R(0), molecule(std::vector<std::array<R, 3>>{{R(0), R(1), R(2)}})}, settings,
            std::nullopt);
        check(result.iterations.size() == 1 && result.final_evaluation_number == 1, "single atom: one evaluation");
        check(result.search_dimension == 0 && result.external_count == 3, "single atom: empty search space");
        check(result.final_measures.max_force == R(0) && result.final_measures.max_displacement == R(0), "zero measures");
    }
    // The branch diagnostic: a continuity below 1/sqrt(2) is a warning, not an
    // error; the provider's warnings are forwarded once each.
    {
        auto evaluate = [](const Matrix<R>& g, std::optional<Index> start) -> opt::Evaluation<R> {
            auto [energy, gradient] = pair_energy(g, std::vector<PairTerm<R>>{{0, 1, harmonic<R>(R(1), R(2))}});
            opt::Evaluation<R> evaluation;
            evaluation.energy = energy;
            evaluation.energy_scale = R(math::abs(evaluation.energy));
            evaluation.gradient = std::move(gradient);
            if (start) { evaluation.continuity = R(1) / R(2); }
            evaluation.warnings = {"provider warning"};
            return evaluation;
        };
        const auto result = opt::optimize<R>(opt::Provider<R>{evaluate, R(0), molecule(diatomic(R(3)))}, settings,
                                             std::nullopt);
        check(std::count(result.warnings.begin(), result.warnings.end(), std::string("provider warning")) == 1,
              "provider warning forwarded once");
        check(std::any_of(result.warnings.begin(), result.warnings.end(),
                          [](const std::string& w) { return w.rfind("Branch overlap", 0) == 0; }),
              "branch warning");
        check(result.iterations.at(1).branch_overlap && *result.iterations.at(1).branch_overlap == R(1) / R(2),
              "branch overlap reported");
    }
    // Cap exhausted: not_converged with the four measures.
    {
        auto capped = settings;
        capped.max_evaluations = 2;
        const opt::Provider<R> provider = pair_provider(molecule(diatomic(R(4))), {{0, 1, harmonic<R>(R(1), R(3) / R(2))}});
        const std::string message =
            error_of([&] { opt::optimize<R>(provider, capped, std::nullopt); }, ErrorKind::not_converged, "cap");
        check(message.find("did not converge in 2 evaluations") != std::string::npos &&
                  message.find("max_force=") != std::string::npos && message.find("rms_displacement=") != std::string::npos,
              "cap message: " + message);
        capped.max_evaluations = 1;
        const std::string single =
            error_of([&] { opt::optimize<R>(provider, capped, std::nullopt); }, ErrorKind::not_converged, "cap 1");
        check(single.find("did not converge in 1 evaluation: ") != std::string::npos, "cap message (singular): " + single);
    }
    // A provider error carries the evaluation number and role.
    {
        auto evaluate = [](const Matrix<R>& g, std::optional<Index> start) -> opt::Evaluation<R> {
            if (start) { throw Error(ErrorKind::not_converged, "SCF failed"); }
            auto [energy, gradient] = pair_energy(g, std::vector<PairTerm<R>>{{0, 1, harmonic<R>(R(1), R(1))}});
            opt::Evaluation<R> evaluation;
            evaluation.energy = energy;
            evaluation.energy_scale = R(math::abs(evaluation.energy));
            evaluation.gradient = std::move(gradient);
            return evaluation;
        };
        const std::string message = error_of(
            [&] { opt::optimize<R>(opt::Provider<R>{evaluate, R(0), molecule(diatomic(R(3)))}, settings, std::nullopt); },
            ErrorKind::not_converged, "provider error");
        check(message == "Evaluation 2 (trial point from evaluation 1): SCF failed", "provider message: " + message);
    }
    // Nonfinite energy.
    {
        const opt::Provider<R> provider = pair_provider(molecule(diatomic(R(3))), {{0, 1, harmonic<R>(R(1), R(1))}}, nullptr,
                                            [](Index number, const R& energy) -> R {
                                                return number == 2 ? R(R(1) / R(0)) : energy;
                                            });
        error_of([&] { opt::optimize<R>(provider, settings, std::nullopt); }, ErrorKind::numerical_failure, "nonfinite energy");
    }
    // Trust-radius collapse: the reported energy rises where the gradient
    // says it falls, every resolved step is rejected.
    {
        const opt::Provider<R> provider = pair_provider(molecule(diatomic(R(3))), {{0, 1, harmonic<R>(R(1), R(1))}}, nullptr,
                                            [](Index, const R& energy) -> R { return R(-energy); });
        const std::string message = error_of([&] { opt::optimize<R>(provider, settings, std::nullopt); },
                                             ErrorKind::numerical_failure, "collapse");
        check(message.find("Trust radius collapsed") != std::string::npos, "collapse message: " + message);
    }
    // Two nuclei coincide after the re-projection: a constraint whose
    // projector keeps only the displacements of atom 2 maps atoms 0 and 1 to
    // its center.
    {
        Matrix<R> keep(9, 9);
        for (Index i = 6; i < 9; ++i) { keep(i, i) = R(1); }
        const std::optional<opt::SymmetryConstraint<R>> constraint = opt::SymmetryConstraint<R>{{R(0), R(0), R(0)}, std::move(keep)};
        const opt::Provider<R> provider = pair_provider(molecule(triangle_start<R>()),
                                            {{0, 2, harmonic<R>(R(1), R(1))}, {1, 2, harmonic<R>(R(1), R(1))}});
        const std::string message = error_of([&] { opt::optimize<R>(provider, settings, constraint); },
                                             ErrorKind::numerical_failure, "coincident nuclei");
        check(message.find("coincide") != std::string::npos, "coincidence message: " + message);
    }
    // Inconsistent settings.
    {
        const opt::Provider<R> provider = pair_provider(molecule(diatomic(R(3))), {{0, 1, harmonic<R>(R(1), R(1))}});
        auto bad = settings;
        bad.initial_trust_radius = R(2);
        error_of([&] { opt::optimize<R>(provider, bad, std::nullopt); }, ErrorKind::internal_error, "Delta_0 > Delta_max");
        auto noisy = provider;
        noisy.gradient_noise = R(1);
        error_of([&] { opt::optimize<R>(noisy, settings, std::nullopt); }, ErrorKind::internal_error, "force below noise");
    }
}

template <class R> void run(std::string_view name) {
    type_name = std::string(name);
    test_step_and_update<R>();
    test_harmonic_diatomic<R>();
    test_rejection_and_skip<R>();
    test_soft_and_stiff<R>();
    test_convergence_after_skip<R>();
    test_rosenbrock<R>();
    test_invariance<R>();
    test_symmetry_constraint<R>();
    test_unresolved_rule<R>();
    test_unresolved_band_cases<R>();
    test_convergence_tests<R>();
    test_radius_table<R>();
    test_energy_scale<R>();
    test_single_atom_and_errors<R>();
}

} // namespace

int main() {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        linalg::set_backend_threads(1);
        run<Binary32>("binary32");
        run<Binary64>("binary64");
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>("binary128");
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>("mpfr");
#endif
    } catch (const std::exception& error) {
        std::cerr << "Unexpected exception: " << error.what() << '\n';
        return 1;
    }
    if (failures != 0) {
        std::cerr << failures << " checks failed\n";
        return 1;
    }
    std::cout << "all checks passed\n";
    return 0;
}
