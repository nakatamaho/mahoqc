// M7 part C. Independent spectra from ci-oracle.py; analytic controls for
// Davidson, cluster resolution and spin selection. See docs/verification/ci.md.
#include "cluster.hpp"
#include "dispatch.hpp"
#include "mahoqc/ci/solver.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "shifted.hpp"

#include <algorithm>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::ci;
using namespace mahoqc::linalg;

void require(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

template <typename Action> void refuses(ErrorKind kind, Action action, const char* message) {
    try {
        action();
    } catch (const Error& e) {
        if (e.kind() != kind || std::string(e.what()).find(message) == std::string::npos)
            throw;
        return;
    }
    throw std::runtime_error(std::string("expected solver refusal: ") + message);
}

template <RealScalar R> void unit(Index j, VectorView<R> x) {
    for (Index i = 0; i < x.size(); ++i)
        x(i) = i == j ? 1 : 0;
}

template <RealScalar R> void generic() {
    const SolverOptions<R> defaults;
    const R e = scalar_traits<R>::epsilon();
    Vector<R> x(3), y(3), diagonal(3);
    x(0) = 1;
    y(0) = 7;
    y(1) = 3;
    y(2) = 4;
    require(eigen_residual<R>(x.view(), R(7), y.view()) == 5, "Euclidean residual");
    // u=(3,4,0)/5 is already exact; v=(-4,3,0)/5 couples to w=(0,0,1).
    // A diagonal model with gaps of opposite sign reinserts u in the
    // correction. Check its sign before projection and its removal after CGS.
    const R a = R(3) / 5, b = R(4) / 5;
    diagonal(0) = -1;
    diagonal(1) = 3;
    diagonal(2) = 1;
    Index calls = 0, projections = 0;
    const DavidsonOperator<R> op{[&](ConstVectorView<R> v, VectorView<R> out, const R& shift) {
                                     ++calls;
                                     if (calls == 3)
                                         require(math::abs<R>(a * v(0) + b * v(1)) < 32 * e,
                                                 "converged direction retained");
                                     const R u = a * v(0) + b * v(1), t = -b * v(0) + a * v(1);
                                     out(0) = -3 * a * u - b * v(2) - shift * v(0);
                                     out(1) = -3 * b * u + a * v(2) - shift * v(1);
                                     out(2) = t + (1 - shift) * v(2);
                                 },
                                 diagonal.view(),
                                 [&](VectorView<R> v) {
                                     ++projections;
                                     if (projections == 3)
                                         require(v(0) < 0 && v(1) < 0, "preconditioner sign");
                                 }};
    DavidsonOptions<R> options{2, 3, 2, 100, R(-1), defaults.residual, defaults.energy_change};
    const auto start = [&](Index j, VectorView<R> v) {
        unit<R>(2, v);
        if (!j) {
            v(0) = a;
            v(1) = b;
            v(2) = 0;
        }
    };
    const auto result = davidson<R>(op, options, start);
    // 64 roundoffs cover the two small solves and the linear combinations.
    require(math::abs<R>(result.values(0) + 3) < 64 * e &&
                math::abs<R>(result.values(1) - (1 - math::sqrt(R(5))) / 2) < 64 * e,
            "two-root spectrum");
    require(result.applications == calls && calls == 5 && projections == 3 &&
                result.iterations == 3,
            "Davidson confirmation and fresh images");
    // A zero model gap at shifted theta=2 must use the positive guard,
    // even though the physical Ritz value is negative.
    Vector<R> equal(2);
    equal(0) = equal(1) = -6;
    Index visits = 0;
    const DavidsonOperator<R> guarded{[](ConstVectorView<R> v, VectorView<R> out, const R& shift) {
                                          out(0) = (-6 - shift) * v(0) + v(1);
                                          out(1) = (-6 - shift) * v(1) + v(0);
                                      },
                                      equal.view(),
                                      [&](VectorView<R> t) {
                                          if (++visits == 2)
                                              require(t(1) == R(-1) / (2 * math::sqrt(e)),
                                                      "shifted guard");
                                      }};
    const Eigenpairs<R> pair = davidson<R>(
        guarded, {1, 2, 1, 100, R(-8), defaults.residual, defaults.energy_change}, unit<R>);
    require(visits == 2 && math::abs<R>(pair.values(0) + 7) < 32 * e, "guarded solve");
    // DAV-EQ-002: a negative gap of half the shifted guard reverses the
    // sign, not the magnitude. The Ritz value moves from 2 to 1 at step two.
    equal(1) = -6 - math::sqrt(e);
    auto small_gap = guarded;
    small_gap.project = [&](VectorView<R> t) {
        if (++visits == 2)
            require(t(1) == R(1) / (2 * math::sqrt(e)), "negative sub-guard gap");
    };
    visits = 0;
    options = {1, 2, 1, 2, R(-8), defaults.residual, R(2)};
    const auto moved = davidson<R>(small_gap, options, unit<R>);
    require(visits == 2 && moved.iterations == 2, "accepted nonzero Ritz change");
    options.energy_change = R(1) / 2;
    visits = 0;
    refuses(
        ErrorKind::not_converged, [&] { davidson<R>(small_gap, options, unit<R>); },
        "iteration limit");
    // For a diagonal matrix and the exact diagonal, t=-x, leaving nothing.
    Vector<R> d(2);
    d(0) = 1;
    d(1) = 3;
    const DavidsonOperator<R> stuck{[&](ConstVectorView<R> v, VectorView<R> out, const R& offset) {
                                        for (Index i = 0; i < 2; ++i)
                                            out(i) = (d(i) - offset) * v(i);
                                    },
                                    d.view(),
                                    {}};
    options = {1, 2, 1, 5, R(0), defaults.residual, defaults.energy_change};
    refuses(
        ErrorKind::numerical_failure,
        [&] { davidson<R>(stuck, options, [](Index, VectorView<R> v) { v(0) = v(1) = 1; }); },
        "stagnation");
    // Fault injection, not a physical operator: the cached first unit
    // vector is exact, but its fresh image has a unit transverse error.
    auto fault = stuck;
    calls = 0;
    fault.apply = [&](ConstVectorView<R> v, VectorView<R> out, const R& shift) {
        stuck.apply(v, out, shift);
        if (++calls == 2) {
            require(v(0) == 1 && v(1) == 0, "fresh unit root");
            out(1) = 1;
        }
    };
    refuses(
        ErrorKind::numerical_failure, [&] { davidson<R>(fault, options, unit<R>); },
        "fresh Davidson residual");
    options.max_iterations = 1;
    refuses(
        ErrorKind::not_converged, [&] { davidson<R>(stuck, options, unit<R>); }, "iteration limit");
}

// The transverse component clears the relative sqrt(e) cutoff, but
// normalizing after one pass amplifies cancellation along (1,1,0).
template <RealScalar R> void near_dependent() {
    const SolverOptions<R> defaults;
    const R e = scalar_traits<R>::epsilon();
    Vector<R> d(3);
    Index calls = 0;
    const DavidsonOperator<R> zero{[&](ConstVectorView<R> x, VectorView<R> y, const R&) {
                                       // Two products and a sum, allowing for normalization as
                                       // well.
                                       if (++calls == 2)
                                           require(math::abs<R>(x(0) + x(1)) <= 8 * e,
                                                   "two-pass orthogonality");
                                       for (Index i = 0; i < 3; ++i)
                                           y(i) = 0;
                                   },
                                   d.view(),
                                   {}};
    davidson<R>(zero, {2, 3, 2, 2, R(0), defaults.residual, defaults.energy_change},
                [&](Index j, VectorView<R> x) {
                    require(j < 2, "near-dependent start discarded");
                    x(0) = x(1) = 1;
                    x(2) = j ? R(4 * math::sqrt(e)) : R(0);
                });
}

// The path Laplacian has the constant ground state. Starting at the end,
// one application extends the support by at most one site, forcing restart.
template <RealScalar R> void restart() {
    constexpr Index n = 26;
    const SolverOptions<R> defaults;
    Vector<R> diagonal(n);
    Index projected = 0, applied = 0;
    const DavidsonOperator<R> path{[&](ConstVectorView<R> x, VectorView<R> y, const R& shift) {
                                       // Project both retained Ritz vectors before rebuilding
                                       // either image at the first restart (width 24).
                                       ++applied;
                                       if (applied == 25 || applied == 26)
                                           require(projected == 26, "first thick restart width");
                                       for (Index i = 0; i < n; ++i) {
                                           y(i) = -shift * x(i);
                                           if (i)
                                               y(i) += x(i) - x(i - 1);
                                           if (i + 1 < n)
                                               y(i) += x(i) - x(i + 1);
                                       }
                                   },
                                   diagonal.view(), [&](VectorView<R>) { ++projected; }};
    // This intentionally unpreconditioned stress case needs more restarts
    // at higher precision. Keep both production convergence thresholds.
    const Index cap = 100 + 4 * scalar_traits<R>::precision();
    const auto result =
        davidson<R>(path, {1, n, 1, cap, R(0), defaults.residual, defaults.energy_change}, unit<R>);
    require(applied > 26 && result.largest_subspace == 24 && result.iterations > 24 &&
                projected == result.applications - 1,
            "projected restart");
    require(math::abs(result.values(0)) <= defaults.residual, "path ground state");
    std::cout << " restart iterations=" << result.iterations;
}

// CI-EQ-006 on a complete invariant cluster in many bases. The three
// coordinate eigenvectors have spins 0,1,0; use a truly mixed basis even
// when the diagonalizer would return the coordinate axes unchanged.
template <RealScalar R> void clusters() {
    constexpr Index n = 12;
    const R e = scalar_traits<R>::epsilon(), center(-76);
    const R width = ci::detail::cluster_width(R(76), R(0));
    const R gap = scalar_traits<R>::precision() == 53 ? parse_decimal<R>("1e-6") : R(width / 8);
    require(width == 8 * math::sqrt(e) * 76 && ci::detail::cluster_width(R(1), width) == 4 * width,
            "cluster tolerance");
    std::minstd_rand rng(7201);
    R worst(0), diagonal_error(0);
    for (int trial = 0; trial < 48; ++trial) {
        Vector<R> energies(n);
        Matrix<R> vectors(n, n);
        for (Index i = 0; i < n; ++i) {
            vectors(i, i) = 1;
            energies(i) = i < 3 ? R(center + math::from_integer<R>(i - 1) * gap)
                                : R(center + math::from_integer<R>(i));
        }
        const auto exact = energies.clone();
        for (Index i = 0; i < 3; ++i) {
            const Index j = (i + 1) % 3;
            const R angle = math::from_integer<R>(rng() % 1024) / 128;
            const R c = math::cos(angle), s = math::sin(angle);
            for (Index row = 0; row < 3; ++row) {
                const R first = vectors(row, i), second = vectors(row, j);
                vectors(row, i) = c * first + s * second;
                vectors(row, j) = c * second - s * first;
            }
        }
        Index resolved = 0;
        ci::detail::resolve_clusters<R>(
            vectors.view(), energies.view(), width,
            [&](ConstMatrixView<R> y, MatrixView<R> z) {
                require(y.columns() == 3, "cluster membership");
                ++resolved;
                for (Index i = 0; i < 3; ++i)
                    for (Index j = 0; j < 3; ++j)
                        z(i, j) = 2 * y(1, i) * y(1, j);
            },
            [](const R& s) -> Index { return s < 1 ? 0 : 2; },
            [&](ConstMatrixView<R> x, MatrixView<R> h) {
                for (Index i = 0; i < x.columns(); ++i)
                    for (Index j = 0; j < x.columns(); ++j)
                        for (Index k = 0; k < n; ++k)
                            h(i, j) += x(k, i) * exact(k) * x(k, j);
                if (x.columns() == 2)
                    diagonal_error = math::max(
                        diagonal_error, math::abs<R>(math::min(h(0, 0), h(1, 1)) - exact(0)));
            });
        require(resolved == 1, "missing joint resolution");
        for (Index i = 0; i < n; ++i) {
            const Index j = i == 1 ? 2 : (i == 2 ? 1 : i);
            worst = math::max(worst, math::abs<R>(energies(i) - exact(j)));
            require(math::abs<R>(2 * vectors(1, i) * vectors(1, i) - (j == 1 ? 2 : 0)) <
                        8 * math::sqrt(e),
                    "cluster spin");
        }
    }
    // Three plane rotations and two eigensolves of order at most three:
    // allow 64 roundoffs at the spectral scale, much less than the gap.
    require(worst < 64 * 76 * e && diagonal_error > gap / 2,
            "grouped versus diagonal-only energies");
    std::cout << " cluster=" << format_decimal(worst)
              << " diagonal-only=" << format_decimal(diagonal_error);
}

template <RealScalar R> void selection() {
    const Index limit = std::is_same_v<R, Binary32> || std::is_same_v<R, Binary64> ? 1024 : 256;
    require(ci::detail::select_solver<R>(Solver::automatic, limit) == Solver::dense &&
                ci::detail::select_solver<R>(Solver::automatic, limit + 1) == Solver::davidson,
            "automatic solver boundary");
    // Two electrons in two orbitals: an exact singlet/triplet degeneracy.
    const ActiveOrbitals orbitals{{OrbitalClass::active, OrbitalClass::active}, {0, 0}, {0}};
    const StringSpace strings(orbitals, 1);
    Vector<R> unique(6);
    DenseTwoElectron<R> source(2, unique.view());
    ActiveHamiltonian<R> ham{R(-76), Matrix<R>(2, 2), source};
    ham.one_body(1, 1) = 1;
    for (Index spin : {0, 2}) {
        const CiSpace space(strings, strings, Model::fci, spin, 0);
        const ReplacementTable table(strings, space.alpha_groups());
        SolverOptions<R> options;
        options.roots = spin ? 1 : 3;
        for (Solver solver : {Solver::automatic, Solver::davidson}) {
            options.solver = solver;
            const auto r = solve_block(space, {table, table}, ham, options);
            require(r.spin_tolerance == 8 * math::sqrt(scalar_traits<R>::epsilon()),
                    "spin tolerance");
            require(r.solver == (solver == Solver::automatic ? Solver::dense : solver),
                    "automatic dense");
            if (solver == Solver::davidson)
                require(r.shift == -76 && r.roots.largest_subspace == options.roots,
                        "ranked projected starts");
            for (Index i = 0; i < options.roots; ++i) {
                const R exact = math::from_integer<R>(spin ? -75 : i - 76);
                require(math::abs<R>(r.roots.values(i) - exact) <
                            32 * 76 * scalar_traits<R>::epsilon(),
                        "ordered degenerate roots");
            }
        }
        ++options.roots;
        refuses(
            ErrorKind::invalid_input, [&] { solve_block(space, {table, table}, ham, options); },
            "root count");
    }
    const CiSpace space(strings, strings, Model::fci, 0, 0);
    const ReplacementTable table(strings, space.alpha_groups());
    ham.one_body(0, 1) = 1;
    refuses(
        ErrorKind::numerical_failure, [&] { solve_block(space, {table, table}, ham); },
        "symmetry defect");
}

// One electron on an open chain with unit hopping and a common diagonal:
// E_k = core - 2 cos(k pi / (n + 1)). The offset is four residual limits per
// roundoff, so the same matrix without a shift cannot meet the limit.
template <RealScalar R> void common_offset() {
    constexpr Index n = 12;
    ActiveOrbitals orbitals;
    orbitals.classes.assign(n, OrbitalClass::active);
    orbitals.labels.assign(n, 0);
    orbitals.label_order = {0};
    const StringSpace a(orbitals, 1), b(orbitals, 0);
    const CiSpace space(a, b, Model::fci, 1, 0);
    const ReplacementTable ta(a, space.alpha_groups()), tb(b, space.beta_groups());
    Vector<R> unique(n * (n + 1) / 2 * (n * (n + 1) / 2 + 1) / 2);
    DenseTwoElectron<R> source(n, unique.view());
    SolverOptions<R> options{Solver::dense, n};
    const R e = scalar_traits<R>::epsilon(), core = -4 * options.residual / e;
    ActiveHamiltonian<R> ham{core, Matrix<R>(n, n), source};
    Matrix<R> plain(n, n);
    for (Index i = 0; i < n; ++i) {
        plain(i, i) = core;
        if (i)
            ham.one_body(i, i - 1) = ham.one_body(i - 1, i) = plain(i, i - 1) = plain(i - 1, i) = 1;
    }
    // Negative control: diagonalize and check with the offset in place.
    const auto matrix = plain.clone();
    Vector<R> values(n), image(n);
    symmetric_eigen(plain.view(), values.view());
    R control(0), worst(0);
    for (Index k = 0; k < n; ++k) {
        for (Index i = 0; i < n; ++i) {
            image(i) = 0;
            for (Index j = 0; j < n; ++j)
                image(i) += matrix(i, j) * plain(j, k);
        }
        control = math::max(control, eigen_residual<R>(plain.column(k), values(k), image.view()));
    }
    require(control > options.residual, "unshifted offset control");
    const auto r = solve_block(space, {ta, tb}, ham, options);
    require(r.shift == core, "dense shift");
    for (Index k = 0; k < n; ++k) {
        const R angle = math::from_integer<R>(k + 1) * math::pi<R>() / (n + 1);
        // One rounding each for the restored value and for the reference.
        require(math::abs<R>(r.roots.values(k) - (core - 2 * math::cos(angle))) <= -2 * e * core,
                "chain energies");
        worst = math::max(worst, r.roots.residuals(k));
        if (k)
            require(r.roots.values(k) >= r.roots.values(k - 1), "ordered chain energies");
    }
    // The margin required of the dense path on every BLAS kernel.
    require(2 * worst <= options.residual, "dense offset residual");
    options.roots = 1;
    const auto one = solve_block(space, {ta, tb}, ham, options);
    require(one.coverage.bound &&
                math::abs<R>(*one.coverage.bound - r.roots.values(1)) <= -2 * e * core,
            "restored omitted bound");
    // Scales are those of the unshifted operator.
    require(r.cluster_tolerance > -8 * math::sqrt(e) * core, "unshifted cluster scale");
    const R allowed = -32 * n * e * core;
    options.residual = -core;
    ham.one_body(1, 0) = 1 + allowed / 2;
    solve_block(space, {ta, tb}, ham, options);
    ham.one_body(1, 0) = 1 + 2 * allowed;
    refuses(
        ErrorKind::numerical_failure, [&] { solve_block(space, {ta, tb}, ham, options); },
        "symmetry defect");
    // Close the chain without an offset: E_k = -2 cos(2 k pi / n) in pairs.
    // The shift is zero, so each value is the bare Rayleigh quotient.
    ham.core_energy = 0;
    ham.one_body(1, 0) = ham.one_body(0, n - 1) = ham.one_body(n - 1, 0) = 1;
    const SolverOptions<R> all{Solver::dense, n};
    const auto ring = solve_block(space, {ta, tb}, ham, all);
    for (Index k = 0; k < n; ++k) {
        const R value = ring.roots.values(k);
        const R angle = math::from_integer<R>((k + 1) / 2) * 2 * math::pi<R>() / n;
        require(math::abs<R>(value + 2 * math::cos(angle)) <= 32 * n * e, "ring energies");
        if (k)
            require(value >= ring.roots.values(k - 1), "ordered ring energies");
        ci::detail::apply_shifted<R>(space, {ta, tb}, ham, ring.roots.vectors.column(k),
                                     image.view(), R(0));
        R quotient(0);
        for (Index i = 0; i < n; ++i)
            quotient += ring.roots.vectors(i, k) * image(i);
        require(ring.shift == 0 && value == quotient, "Rayleigh quotient");
        require(eigen_residual<R>(ring.roots.vectors.column(k), value, image.view()) ==
                    ring.roots.residuals(k),
                "ring residual order");
    }
    std::cout << " offset=" << format_decimal(worst) << "/" << format_decimal(control);
}

// One electron, ordered diagonal, tridiagonal hopping. Compare the CI
// adapter to the same unshifted problem through the generic interface.
template <RealScalar R> void shift_check() {
    constexpr Index n = 8;
    ActiveOrbitals orbitals;
    orbitals.classes.assign(n, OrbitalClass::active);
    orbitals.labels.assign(n, 0);
    orbitals.label_order = {0};
    const StringSpace a(orbitals, 1), b(orbitals, 0);
    const CiSpace space(a, b, Model::fci, 1, 0);
    const ReplacementTable ta(a, space.alpha_groups()), tb(b, space.beta_groups());
    const Replacements tables{ta, tb};
    Vector<R> unique(666); // 36 unordered orbital pairs
    DenseTwoElectron<R> source(n, unique.view());
    ActiveHamiltonian<R> ham{R(0), Matrix<R>(n, n), source};
    // A diagonal spectrum in [0,1] has zero residual and width 8 sqrt(e).
    // Count assembly, spectrum checks, clustered members and one final root.
    for (Index i = 2; i < n; ++i)
        ham.one_body(i, i) = math::from_integer<R>(i) / 8;
    const R e = scalar_traits<R>::epsilon(), width = 8 * math::sqrt(e);
    for (bool inside : {true, false}) {
        ham.one_body(1, 1) = inside ? R(width / 2) : R(2 * width);
        const auto r = solve_block(space, tables, ham);
        require(r.cluster_tolerance == width &&
                    r.roots.applications == 2 * n + (inside ? 2 : 0) + 1,
                "dense cluster boundary applications");
    }
    ham.core_energy = -76;
    for (Index i = 0; i < n; ++i) {
        ham.one_body(i, i) = math::from_integer<R>(i) / 2;
        if (i)
            ham.one_body(i, i - 1) = ham.one_body(i - 1, i) = R(1) / 8;
    }
    const SolverOptions<R> o{Solver::davidson, 1};
    const auto shifted = solve_block(space, tables, ham, o);
    const auto d = diagonal(space, tables, ham);
    const DavidsonOperator<R> op{[&](ConstVectorView<R> x, VectorView<R> y, const R& offset) {
                                     require(offset == 0, "unshifted control");
                                     apply_hamiltonian<R>(space, tables, ham, x, y);
                                 },
                                 d.view(),
                                 {}};
    const auto plain = davidson<R>(op, {1, n, 5, 100, R(0), o.residual, o.energy_change}, unit<R>);
    const R difference = math::abs<R>(plain.values(0) - shifted.roots.values(0));
    require(shifted.shift == -76 && difference <= 32 * 80 * scalar_traits<R>::epsilon(),
            "shifted energy");
    std::cout << " shifted=" << format_decimal(shifted.roots.residuals(0))
              << " plain=" << format_decimal(plain.residuals(0))
              << " difference=" << format_decimal(difference);
    if constexpr (std::is_same_v<R, Binary32> || std::is_same_v<R, Binary64>) {
        for (Solver mode : {Solver::automatic, Solver::dense}) {
            const auto gate = [&](SolverOptions<R> request) {
                auto control = request;
                control.residual = 1;
                const auto result = solve_block(space, tables, ham, control);
                const R norm = result.roots.residuals(0);
                require(result.solver == Solver::dense && norm > 2 * request.residual,
                        "dense over-limit control");
                const std::string diagnostic = "dense residual " + format_decimal(norm) +
                                               " exceeds limit " + format_decimal(request.residual);
                refuses(
                    ErrorKind::numerical_failure, [&] { solve_block(space, tables, ham, request); },
                    diagnostic.c_str());
                control.residual = norm;
                require(solve_block(space, tables, ham, control).roots.residuals(0) == norm,
                        "dense equality control");
                std::cout << " dense-norm=" << format_decimal(norm);
            };
            SolverOptions<R> request{mode, 1};
            require(solve_block(space, tables, ham, request).roots.residuals(0) <= request.residual,
                    "dense default at -76");
            request.residual = e / 2;
            refuses(
                ErrorKind::invalid_input, [&] { solve_block(space, tables, ham, request); },
                "threshold");
            // The shift removes a constant, not a wide spectrum. Scale the
            // couplings: roundoff then exceeds the default limit in binary32.
            const auto narrow = ham.one_body.clone();
            for (Index i = 0; i < n; ++i)
                for (Index j = 0; j < n; ++j)
                    ham.one_body(i, j) *= 262144;
            request.residual = e;
            gate(request);
            if constexpr (std::is_same_v<R, Binary32>)
                gate({mode, 1});
            ham.one_body = narrow.clone();
        }
    }
    // Four tied low coordinates plus the lower index of the last tie.
    // Only this fifth guess couples to the first site. A reversed tie
    // break therefore forces an expansion instead of just confirmation.
    ham.one_body = Matrix<R>(n, n);
    for (Index i = 0; i < n; ++i)
        ham.one_body(i, i) = i < 4 ? 1 : 0;
    ham.one_body(0, 7) = ham.one_body(7, 0) = 1;
    const auto tied = solve_block(space, tables, ham, o);
    require(tied.roots.largest_subspace == 5 && tied.roots.iterations == 2 &&
                math::abs<R>(tied.roots.values(0) + 76 - (1 - math::sqrt(R(5))) / 2) <
                    32 * 80 * scalar_traits<R>::epsilon(),
            "ranked start tie and width");
    auto invalid = o;
    invalid.energy_change = scalar_traits<R>::epsilon() / 2;
    refuses(
        ErrorKind::invalid_input, [&] { solve_block(space, tables, ham, invalid); }, "threshold");
}

// Recompute the norm with the unshifted operator, not the subspace images.
template <RealScalar R>
void check_vector(const CiSpace& space, const Replacements& tables, const ActiveHamiltonian<R>& ham,
                  const Eigenpairs<R>& pairs, Index k, const R& roundoff) {
    const auto v = pairs.vectors.column(k);
    Index pivot = 0;
    Vector<R> y(space.dimension());
    apply_hamiltonian<R>(space, tables, ham, v, y.view());
    const R e = scalar_traits<R>::epsilon();
    R sum(0);
    for (Index i = 0; i < v.size(); ++i) {
        const R delta = y(i) - pairs.values(k) * v(i);
        sum += delta * delta;
        if (math::abs(v(i)) > math::abs(v(pivot)))
            pivot = i;
    }
    // SPN-EQ-106: identical string spaces at zero projection, but the
    // exchanged CISD rectangle need not have the same offset or stride.
    if (!space.twice_projection() &&
        (space.model() == Model::fci || space.model() == Model::cisd)) {
        for (const auto& block : space.blocks()) {
            const auto partner = space.block_of(block.beta_group, block.alpha_group);
            require(partner.has_value(), "missing flip partner");
            const Block& other = space.blocks().at(static_cast<std::size_t>(*partner));
            require(other.rows == block.columns && other.columns == block.rows, "flip dimensions");
            for (Index j = 0; j < block.columns; ++j)
                for (Index i = 0; i < block.rows; ++i) {
                    const R value = v(block.offset + i + j * block.rows);
                    const R flip = v(other.offset + j + i * other.rows);
                    require(math::abs<R>(value - (space.twice_spin() ? R(-flip) : flip)) <
                                8 * math::sqrt(e),
                            "zero-projection flip");
                }
        }
    }
    require(v(pivot) > 0, "root sign");
    require(math::abs<R>(math::sqrt(sum) - pairs.residuals(k)) <= 32 * roundoff, "fresh residual");
    for (Index j = 0; j <= k; ++j) {
        R dot(0);
        for (Index i = 0; i < v.size(); ++i)
            dot += v(i) * pairs.vectors(i, j);
        // Four times the maximum dot length for construction and checking.
        require(math::abs<R>(dot - (j == k ? 1 : 0)) <= 64 * e, "orthonormal roots");
    }
}

template <RealScalar R> void oracle(const std::string& data) {
    std::istringstream input(data);
    const auto read = [&]() -> R {
        std::string text;
        input >> text;
        return parse_decimal<R>(text);
    };
    const R core = read(), e = scalar_traits<R>::epsilon();
    Matrix<R> h(4, 4);
    for (Index i = 0; i < 4; ++i)
        for (Index j = 0; j < 4; ++j)
            h(i, j) = read();
    Vector<R> unique(55);
    for (Index i = 0; i < 55; ++i)
        unique(i) = read();
    DenseTwoElectron<R> source(4, unique.view());
    const ActiveHamiltonian<R> ham{core, std::move(h), source};
    R dense_error(0), iterative_error(0), residual(0), spin_error(0);
    Index iterations = 0;
    for (bool singles : {false, true})
        for (Index spin : {0, 2}) {
            const R scale = read();
            const Index count = singles ? 3 : (spin ? 6 : 10);
            Vector<R> expected(count);
            for (Index i = 0; i < count; ++i)
                expected(i) = read();
            for (Model model : {Model::fci, Model::casci, Model::cisd, Model::cis}) {
                if ((model == Model::cis) != singles)
                    continue;
                ActiveOrbitals orbitals{{}, {0, 0, 0, 0}, {0}};
                orbitals.classes.assign(4, OrbitalClass::active);
                if (singles || model == Model::cisd) {
                    orbitals.classes.assign(4, OrbitalClass::virtual_orbital);
                    orbitals.classes[0] = OrbitalClass::closed;
                }
                for (Index ms : {0, -2, 2}) {
                    if (ms && (!spin || model != Model::fci))
                        continue;
                    const StringSpace a(orbitals, 1 + ms / 2), b(orbitals, 1 - ms / 2);
                    const CiSpace space(a, b, model, spin, 0);
                    const ReplacementTable ta(a, space.alpha_groups()), tb(b, space.beta_groups());
                    const Replacements tables{ta, tb};
                    const auto diagonal = spin_averaged_diagonal(space, tables, ham);
                    const R minimum =
                        *std::min_element(diagonal.data(), diagonal.data() + diagonal.size());
                    Vector<R> dense_values(count);
                    Vector<R> full(2);
                    R single(0);
                    for (Solver solver : {Solver::dense, Solver::davidson})
                        for (Index roots : {count, Index{1}, Index{2}}) {
                            if (roots < count &&
                                (model != Model::fci || solver == Solver::dense || ms))
                                continue;
                            SolverOptions<R> options{solver, roots};
                            const auto r = solve_block(space, tables, ham, options);
                            require(r.roots.values.size() == roots && r.shift == minimum,
                                    "shift and count");
                            iterations = std::max(iterations, r.roots.iterations);
                            for (Index k = 0; k < roots; ++k) {
                                const R error = math::abs<R>(r.roots.values(k) - expected(k));
                                const R gap = k + 1 < count ? R(expected(k + 1) - expected(k))
                                                            : R(expected(k) - expected(k - 1));
                                const R roundoff =
                                    e *
                                    (solver == Solver::dense ? R(scale + math::abs(core)) : scale);
                                const R bound = solver == Solver::dense
                                                    ? R(0)
                                                    : R(options.residual * options.residual / gap);
                                R& spread = solver == Solver::dense ? dense_error : iterative_error;
                                spread = math::max<R>(spread, error / roundoff);
                                // c=32: twice the largest block order, versus <2
                                // in the two-type pilot (docs/verification/ci.md).
                                const R allowance = bound + 32 * roundoff;
                                require(error <= allowance, "bracket energy");
                                const R value = r.roots.values(k);
                                if (solver == Solver::dense) {
                                    dense_values(k) = value;
                                } else {
                                    require(math::abs<R>(value - dense_values(k)) <= allowance,
                                            "dense versus Davidson energy");
                                    if (roots == count) {
                                        if (k < 2)
                                            full(k) = value;
                                    } else {
                                        require(math::abs<R>(value - full(k)) <= allowance,
                                                "partial versus full Davidson energy");
                                        if (roots == 1)
                                            single = value;
                                        else if (k == 0)
                                            require(math::abs<R>(value - single) <= allowance,
                                                    "single versus two-root Davidson energy");
                                    }
                                }
                                check_vector(space, tables, ham, r.roots, k, roundoff);
                                residual = math::max(residual, r.roots.residuals(k));
                                require(r.roots.residuals(k) <= options.residual,
                                        "residual threshold");
                                spin_error = math::max(
                                    spin_error, math::abs<R>(r.spin_squared(k) - (spin ? 2 : 0)));
                                require(accepts_spin(r.spin_squared(k), spin, r.spin_tolerance),
                                        "spin acceptance");
                            }
                        }
                }
            }
        }
    require((input >> std::ws).eof(), "extra solver data");
    std::cout << " dense=" << format_decimal(dense_error)
              << " iterative=" << format_decimal(iterative_error)
              << " residual=" << format_decimal(residual) << " spin=" << format_decimal(spin_error)
              << " iterations=" << iterations;
}

template <RealScalar R> void run(const std::string& data) {
    const SolverOptions<R> o;
    std::cout << scalar_traits<R>::name << " thresholds=" << format_decimal(o.residual) << ","
              << format_decimal(o.energy_change) << ","
              << format_decimal<R>(8 * math::sqrt(scalar_traits<R>::epsilon()));
    if (data.empty()) {
        generic<R>();
        near_dependent<R>();
        clusters<R>();
        selection<R>();
        shift_check<R>();
        common_offset<R>();
        restart<R>();
    } else
        oracle<R>(data);
    std::cout << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context();
        std::ostringstream input;
        if (argc == 2 && std::string(argv[1]) == "--oracle") {
            input << std::cin.rdbuf();
            require(!input.str().empty(), "missing oracle input");
        } else
            require(argc == 1, "usage: test_ci_solver [--oracle]");
        run<Binary32>(input.str());
        run<Binary64>(input.str());
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>(input.str());
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>(input.str());
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
