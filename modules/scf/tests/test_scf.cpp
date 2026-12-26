#include "diis.hpp"
#include "solve_detail.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <array>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::scf;
using linalg::Matrix;
using linalg::Vector;
namespace diis_detail = mahoqc::scf::detail;

void check(bool condition, const char* message) {
    if (!condition) { throw std::runtime_error(message); }
}

template <class Call> void rejects(Call call, ErrorKind kind, std::string_view location) {
    try {
        call();
    } catch (const Error& error) {
        check(error.kind() == kind && error.location() == location, error.what());
        return;
    }
    throw std::runtime_error("Expected an SCF error");
}

template <class Real> void close(const Real& value, const std::type_identity_t<Real>& expected,
                               const std::type_identity_t<Real>& limit) {
    check(math::abs(Real(value - expected)) <= limit, "Typed comparison failed");
}

template <class Real> struct TwoAo {
    Matrix<Real> s{2, 2}, t{2, 2}, v{2, 2};
    std::array<Real, 16> eri{};

    TwoAo() {
        s(0, 0) = s(1, 1) = Real(1);
        t(0, 0) = Real(-2);
        t(1, 1) = Real(3);
    }

    ScfProblem<Real> problem(Index occupied = 1) const {
        return {s, t, v, eri, {2, 2, 2, 2}, occupied, occupied, Real(1)};
    }
};

template <class Real> void orthogonalization_and_energy() {
    const Real e = scalar_traits<Real>::epsilon();
    // The examples have at most two AO terms per dot product and small,
    // bounded operands. Allow rounding from successive contractions and solves.
    const Real limit = Real(64) * e;
    TwoAo<Real> data;
    auto options = default_options<Real>();
    check(options.max_iterations == 200, "Default iteration cap must be scalar-independent");
    // Independent determinant expectation: one pair in AO 0, (00|00)=2.
    data.eri[0] = Real(2);
    data.eri[3] = data.eri[12] = Real(1);
    for (const auto i : {5, 6, 9, 10}) { data.eri[static_cast<std::size_t>(i)] = Real(1) / Real(4); }
    auto result = solve(data.problem(), options);
    close(result.total, Real(-1), limit);
    close(result.one_electron, Real(-4), limit);
    close(result.two_electron, Real(2), limit);
    close(result.orbital_energies(0), Real(0), limit);
    close(result.orbital_energies(1), Real(19) / Real(4), limit);
    close(result.density(0, 0), Real(2), limit);
    close(result.density(1, 1), Real(0), limit);
    check(result.history.size() == 2 && !result.history.front().energy_change &&
          result.history.front().diis_vectors == 1 && result.history.back().diis_vectors == 0,
          "Unexpected stationary history");

    // Rectangular projected stationarity with nonzero dropped-space coupling.
    // The retained AO is row 1; its core Rayleigh quotient remains 3.
    data.eri.fill(Real(0));
    data.t(0, 1) = data.t(1, 0) = Real(1);
    options.overlap_eigenvalue = Real(1) / Real(2);
    for (const int neighbor : {-1, 0, 1}) {
        data.s(0, 0) = options.overlap_eigenvalue + Real(neighbor) * e / Real(neighbor < 0 ? 4 : 2);
        const auto boundary = solve(data.problem(), options);
        check(boundary.coefficients.columns() == (neighbor < 0 ? 1 : 2), "Cutoff boundary");
        if (neighbor < 0) {
            close(boundary.total, Real(7), limit);
            close(boundary.history.back().max_residual, Real(0), limit);
            close(boundary.density(1, 1), Real(2), limit);
        }
    }
    data.s(0, 0) = -e;
    check(solve(data.problem(), options).coefficients.columns() == 1, "Roundoff-negative mode");
    rejects([&] { solve(data.problem(2), options); }, ErrorKind::invalid_input, "basis");
    data.s(0, 0) = -Real(128) * e;
    rejects([&] { solve(data.problem(), options); }, ErrorKind::numerical_failure, "");
    data.s(0, 0) = Real(1) / Real(4);
    using GuessFunction = std::function<ScfGuess<Real>()>;
    const GuessFunction outside = [] {
        Matrix<Real> c(2, 1);
        c(0, 0) = Real(2); // Unit S-norm, but entirely in the discarded span.
        return ScfGuess<Real>{std::move(c)};
    };
    const GuessFunction bad_metric = [] {
        Matrix<Real> c(2, 1);
        c(1, 0) = Real(2);
        return ScfGuess<Real>{std::move(c)};
    };
    rejects([&] { solve(data.problem(), options, outside); }, ErrorKind::invalid_input, "method.guess");
    rejects([&] { solve(data.problem(), options, bad_metric); }, ErrorKind::invalid_input, "method.guess");

    // Rotating the fully occupied span cannot change E or the density.
    data.s(0, 0) = Real(1);
    const auto full = solve(data.problem(2), options);
    const GuessFunction rotated = [] {
        Matrix<Real> c(2, 2);
        c(0, 0) = c(1, 1) = Real(3) / Real(5);
        c(0, 1) = Real(4) / Real(5);
        c(1, 0) = -c(0, 1);
        return ScfGuess<Real>{std::move(c)};
    };
    const auto rotated_run = solve(data.problem(2), options, rotated);
    close(rotated_run.history.front().total_energy, full.total, limit);
    for (Index j = 0; j < 2; ++j) {
        for (Index i = 0; i < 2; ++i) { close(rotated_run.density(i, j), full.density(i, j), limit); }
    }
    auto invalid = data.problem();
    invalid.n_beta = 0;
    rejects([&] { solve(invalid, options); }, ErrorKind::invalid_input, "");
    invalid = data.problem();
    invalid.eri_shape = {2, 2, 1, 4};
    rejects([&] { solve(invalid, options); }, ErrorKind::invalid_input, "");
}

template <class Real> void final_class_diagonalization() {
    Matrix<Real> s(4, 4), h(4, 4), v(4, 4);
    const std::array diagonal{-4, -3, 1, 2};
    for (Index i = 0; i < 4; ++i) {
        s(i, i) = Real(1);
        h(i, i) = Real(diagonal[static_cast<std::size_t>(i)]);
    }
    std::array<Real, 256> eri{};
    const auto set_eri = [&](int i, int j, int k, int l, int value) {
        for (const auto a : {i + 4*j, j + 4*i}) {
            for (const auto b : {k + 4*l, l + 4*k}) {
                eri[static_cast<std::size_t>(a + 16*b)] = Real(value);
                eri[static_cast<std::size_t>(b + 16*a)] = Real(value);
            }
        }
    };
    set_eri(0, 0, 0, 0, 9);
    set_eri(1, 1, 1, 1, 10);
    set_eri(2, 3, 2, 2, 1);
    set_eri(0, 1, 2, 2, 1);
    set_eri(0, 2, 3, 3, 1);
    auto options = default_options<Real>();
    options.max_iterations = 2;
    options.energy_change = Real(2);
    options.orbital_gradient = Real(5);
    const auto result = solve(ScfProblem<Real>{s, h, v, eri, {4, 4, 4, 4}, 2, 2, Real(0)}, options);
    // Core occupies AOs 0 and 1. Their on-site terms make the first physical
    // Fock diagonal (5,7,1,2), so the plain step occupies AOs 2 and 3.
    // With that fixed density, RHF-EQ-001 gives F23=2-1 (direct minus
    // exchange) and F01=F02=2 (direct only); the diagonal is again h's.
    // Thus the trial frame has nonzero off-diagonals in *both* classes,
    // and a global diagonalization would mix the accepted subspaces.
    const std::array<std::array<int, 4>, 4> physical{{
        {-4, 2, 2, 0}, {2, -3, 0, 0}, {2, 0, 1, 1}, {0, 0, 1, 2}}};
    // Four-dimensional orthonormal model with entries at most seven;
    // allow 128 spacings for the solves and short projections.
    const Real limit = Real(128) * scalar_traits<Real>::epsilon();
    check(result.history.size() == 2, "Expected acceptance after the first plain step");
    const auto& c = result.coefficients;
    for (Index i = 0; i < 4; ++i) {
        for (Index j = 0; j < 4; ++j) {
            Real spin_density(0), metric(0), rotated_fock(0);
            for (Index k = 0; k < 4; ++k) {
                metric += c(k, i) * c(k, j);
                if (k < 2) { spin_density += Real(2) * c(i, k) * c(j, k); }
                for (Index l = 0; l < 4; ++l) {
                    rotated_fock += c(k, i) * Real(physical[static_cast<std::size_t>(k)]
                                                          [static_cast<std::size_t>(l)]) * c(l, j);
                }
            }
            const Real expected_density(i == j && i >= 2 ? 2 : 0);
            close(result.density(i, j), expected_density, limit);
            close(spin_density, expected_density, limit);
            close(metric, Real(i == j ? 1 : 0), limit);
            if (i / 2 == j / 2) {
                check(math::abs(Real(rotated_fock - (i == j ? result.orbital_energies(i) : Real(0))))
                          <= limit, "Final occupation-class block must diagonalize the physical Fock");
            }
        }
    }
    check(result.orbital_energies(0) < result.orbital_energies(1) &&
          result.orbital_energies(2) < result.orbital_energies(3), "Sort within each occupation class");
}

template <class Real> diis_detail::Pair<Real> pair(Real fock, Real error, Index axis = 1) {
    Matrix<Real> f(5, 5), d(5, 5);
    f(0, 0) = fock;
    d(axis % 5, axis / 5) = error;
    d(axis / 5, axis % 5) = -error;
    return {std::move(f), std::move(d)};
}

template <class Real> void diis() {
    const Real e = scalar_traits<Real>::epsilon();
    const Real limit = Real(8) * math::sqrt(e);
    std::deque<diis_detail::Pair<Real>> history;
    Iteration<Real> row{};
    const auto trial = [&](Real f, Real error, Index axis = 1) {
        row = {};
        return diis_detail::trial_fock(history, pair(f, error, axis), e, limit, row)(0, 0);
    };
    close(trial(Real(1), Real(1)), Real(1), e);
    check(row.diis_vectors == 1 && row.diis_pruned == 0, "First DIIS step");
    close(trial(Real(2), Real(1)), Real(2), e);
    check(row.diis_pruned == 1 && row.diis_vectors == 1, "Exact duplicate");
    close(trial(Real(3), Real(Real(1) + e)), Real(3), e);
    check(row.diis_pruned == 1, "Near duplicate");
    for (const auto& scale : {Real(1), Real(Real(1) / Real(1024)), Real(1024)}) {
        history.clear();
        trial(Real(2), scale);
        // The unique affine cancellation of [scale,-3*scale] has c=(3/4,1/4).
        close(trial(Real(10), Real(-Real(3) * scale)), Real(4), Real(256) * e);
        check(row.diis_vectors == 2, "Singular Gram must not force rejection");
    }
    history.clear();
    trial(Real(1), Real(0));
    close(trial(Real(8), Real(0)), Real(8), e);
    check(row.diis_pruned == 1, "Zero-error fallback");
    history.clear();
    for (Index axis : {1, 2, 3, 4, 7, 8, 9, 13}) { trial(Real(axis), Real(1), axis); }
    check(row.diis_vectors == 8, "DIIS cap not reached");
    trial(Real(14), Real(1), 14);
    check(row.diis_vectors == 8 && row.diis_evicted == 1 && row.diis_pruned == 0 &&
          history.front().fock(0, 0) == Real(2), "DIIS did not evict oldest");
    trial(Real(15), Real(1), 14);
    check(row.diis_vectors == 1 && row.diis_evicted == 1 && row.diis_pruned == 7 &&
          history.front().fock(0, 0) == Real(15), "DIIS did not retain newest after retries");

    // At a moderate near-cancellation the signed coefficients are large and
    // identifiable. The same coefficients would overflow in a scaled Fock.
    history.clear();
    const Real separation = Real(1) / Real(8);
    trial(Real(1), Real(1));
    close(trial(Real(0), Real(Real(1) + separation)), Real(9), Real(8192) * e);
    history.clear();
    const Real huge = scalar_traits<Real>::largest() / Real(2);
    trial(huge, Real(1));
    close(trial(Real(0), Real(Real(1) + separation)), Real(0), e);
    check(row.diis_vectors == 1 && row.diis_pruned == 1, "Nonfinite trial must fall back");

    Vector<Real> z(3);
    Matrix<Real> a(3, 3);
    a(0, 0) = a(1, 1) = Real(1);
    a(0, 2) = a(2, 0) = a(1, 2) = a(2, 1) = Real(1);
    z(0) = Real(1);
    check(diis_detail::affine_ok(z, limit) && !diis_detail::backward_error_ok<Real>(a, z, Real(64) * e),
          "Affine sum is insufficient for the bordered solve");
    z(0) = z(1) = Real(3) / Real(4);
    z(2) = -z(0);
    check(!diis_detail::affine_ok(z, limit), "Incorrect affine sum accepted");
    z(0) = z(1) = Real(1) / Real(2);
    z(2) = -z(0);
    check(diis_detail::affine_ok(z, limit) && diis_detail::backward_error_ok<Real>(a, z, Real(64) * e),
          "Exact bordered solution rejected");
}

template <class Real> void cutoff_model() {
    const Real e = scalar_traits<Real>::epsilon();
    const Real small = Real(128) * e;
    TwoAo<Real> data;
    data.s(0, 1) = data.s(1, 0) = Real(1) - small;
    data.t(0, 0) = data.t(1, 1) = Real(0);
    data.t(0, 1) = data.t(1, 0) = Real(1);
    auto options = default_options<Real>();
    auto problem = data.problem();
    problem.nuclear_repulsion = Real(0);
    // In the even/odd frame the exact S spectrum is 2-small, small. The
    // odd determinant has orbital energy -1/small and P_00=1/small.
    // These two expectations are exactly representable powers of two.
    try {
        const auto result = solve(problem, options);
        check(result.coefficients.columns() == 2, "Near-cutoff mode should be retained");
        const Real fock_error = result.orbital_energies(0) * small + Real(1);
        const Real density_error = result.density(0, 0) * small - Real(1);
        const Real c0 = result.coefficients(0, 0), c1 = result.coefficients(1, 0);
        const Real even = c0 + c1, odd = c0 - c1;
        const Real defect = ((Real(2) - small) * even * even + small * odd * odd) / Real(2) - Real(1);
        // For a two-by-two projection allow a handful of roundoff terms
        // amplified by the inverse small eigenvalue, not a metric tolerance.
        const Real projection_budget = Real(8) * e / small;
        close(fock_error, Real(0), projection_budget);
        close(density_error, Real(0), projection_budget);
        std::cout << scalar_traits<Real>::name << '-' << scalar_traits<Real>::precision()
                  << " cutoff: Fock " << format_decimal(fock_error) << ", density "
                  << format_decimal(density_error) << ", occupied metric "
                  << format_decimal(defect) << '\n';
    } catch (const Error& error) {
        check(error.kind() == ErrorKind::numerical_failure &&
              std::string_view(error.what()).find("metric loss") != std::string_view::npos,
              error.what());
        std::cout << scalar_traits<Real>::name << '-' << scalar_traits<Real>::precision()
                  << " cutoff: metric guard refusal\n";
    }
    options.overlap_eigenvalue = Real(2) * small;
    const auto reduced = solve(problem, options);
    check(reduced.coefficients.columns() == 1, "Raised cutoff must drop the odd mode");
    const Real expected = Real(2) / (Real(2) - small);
    close(reduced.total, expected, Real(64) * e);
    std::cout << scalar_traits<Real>::name << '-' << scalar_traits<Real>::precision()
              << " cutoff: reduced-space error " << format_decimal(Real(reduced.total - expected))
              << ", dropping energy difference " << format_decimal(Real(expected + Real(2) / small)) << '\n';
}

template <class Real> void unrestricted() {
    const Real limit = Real(64) * scalar_traits<Real>::epsilon(); // Two-AO solve and contractions.
    auto options = default_options<Real>();
    TwoAo<Real> data;
    data.t(0, 0) = data.t(1, 1) = Real(0);
    data.t(0, 1) = data.t(1, 0) = -Real(1) / Real(5);
    data.eri[0] = data.eri[15] = Real(2);
    auto problem = data.problem();
    problem.nuclear_repulsion = Real(0);
    const auto paired = solve(problem, options);
    options.method = Method::uhf;
    const auto symmetric = solve(problem, options);
    const typename ScfResult<Real>::Unrestricted& spin = *symmetric.unrestricted;
    // The even determinant has hopping -2/5 and on-site repulsion 1.
    close(symmetric.total, Real(3) / Real(5), limit);
    close(symmetric.total, paired.total, limit);
    close(symmetric.one_electron, paired.one_electron, limit);
    close(symmetric.two_electron, paired.two_electron, limit);
    close(spin.spin_squared, Real(0), limit);
    for (Index j = 0; j < 2; ++j) {
        for (Index i = 0; i < 2; ++i) {
            close(spin.density_alpha(i, j), Real(paired.density(i, j) / Real(2)), limit);
            close(spin.density_beta(i, j), spin.density_alpha(i, j), limit);
        }
    }
    check(symmetric.history.size() == 2, "Symmetric core path must remain stationary");
    for (const auto& row : symmetric.history) { close(row.max_residual, Real(0), limit); }
    ScfGuess<Real> localized{Matrix<Real>(2, 1), Matrix<Real>(2, 1)};
    localized.occupied(0, 0) = Real(1);
    (*localized.beta)(1, 0) = Real(1);
    auto loose = options;
    loose.energy_change = loose.orbital_gradient = Real(10);
    const auto trial = solve(problem, loose, localized);
    // Separating the electrons onto different sites gives zero direct
    // expectation of both hopping and repulsion, below the core branch.
    close(trial.history.front().total_energy, Real(0), limit);
    check(trial.history.front().total_energy < symmetric.total, "Unrestricted trial must be lower");
    (*localized.beta)(1, 0) = Real(2);
    rejects([&] { solve(problem, options, localized); }, ErrorKind::invalid_input, "method.guess");
    data.s(1, 1) = Real(1) / Real(4);
    auto reduced = options;
    reduced.overlap_eigenvalue = Real(1) / Real(2);
    (*localized.beta)(1, 0) = Real(2); // Metric norm one, but wholly discarded.
    try {
        solve(problem, reduced, localized);
        throw std::runtime_error("Expected beta retained-span rejection");
    } catch (const Error& error) {
        check(error.kind() == ErrorKind::invalid_input && error.location() == "method.guess" &&
              std::string_view(error.what()).find("outside the retained span") != std::string_view::npos,
              error.what());
    }
    data.s(1, 1) = Real(1);
    problem.n_beta = 0;
    check(solve(problem, options).unrestricted->spin_squared == Real(3) / Real(4),
          "One-electron spin must be exact");
    problem.n_alpha = 3;
    rejects([&] { solve(problem, options); }, ErrorKind::invalid_input, "basis");
    problem.n_alpha = -1;
    rejects([&] { solve(problem, options); }, ErrorKind::invalid_input, "");

    const auto joint_fit = [&](const Real& alpha_old, const Real& beta_old, const Real& alpha_new,
                               const Real& beta_new, const Real& old_weight) {
        std::deque<diis_detail::Pair<Real>> pairs;
        const Real e = scalar_traits<Real>::epsilon();
        for (const int index : {0, 1}) {
            Matrix<Real> f(2, 4), error(2, 4);
            const Real alpha(index == 0 ? alpha_old : alpha_new);
            const Real beta(index == 0 ? beta_old : beta_new);
            f(0, 0) = Real(index == 0 ? 4 : 0);
            f(1, 3) = Real(index == 0 ? 0 : 8);
            error(0, 1) = alpha;
            error(1, 0) = -alpha;
            error(0, 3) = beta;
            error(1, 2) = -beta;
            Iteration<Real> row{Index(index + 1), Real(0), std::nullopt, Real(0)};
            const Matrix<Real> mixed = diis_detail::trial_fock<Real>(pairs, {std::move(f), std::move(error)},
                                                      e, Real(8) * math::sqrt(e), row);
            if (index == 1) {
                check(row.diis_vectors == 2 && row.diis_pruned == 0, "Combined spin DIIS history lost");
                close(mixed(0, 0), Real(Real(4) * old_weight), limit);
                close(mixed(1, 3), Real(Real(8) * (Real(1) - old_weight)), limit);
            }
        }
    };
    // DII-EQ-001: summing the spin errors of either pair would give zero.
    joint_fit(Real(1), Real(-1), Real(-3), Real(3), Real(3) / Real(4));
    // For old weight w the joint squared error, in units of ||A||_F^2,
    // is (2-w)^2 + (3w)^2. The minimum is w=1/5, not 2 (alpha only)
    // or 0 (beta only). The Fock markers test the shared fit in both blocks.
    joint_fit(Real(1), Real(3), Real(2), Real(0), Real(1) / Real(5));
}

template <class Real> void restricted_open() {
    const Real limit = Real(64) * scalar_traits<Real>::epsilon(); // Three-AO products and eigensolves.
    auto options = default_options<Real>();
    TwoAo<Real> paired_data;
    const auto paired = solve(paired_data.problem(), options);
    options.method = Method::rohf;
    const auto closed = solve(paired_data.problem(), options);
    close(closed.total, paired.total, limit);
    close(closed.one_electron, paired.one_electron, limit);
    close(closed.two_electron, paired.two_electron, limit);
    check(closed.restricted_open->spin_squared == Real(0), "Closed ROHF spin must be zero");
    for (Index j = 0; j < 2; ++j) {
        close(closed.orbital_energies(j), paired.orbital_energies(j), limit);
        for (Index i = 0; i < 2; ++i) {
            close(closed.density(i, j), paired.density(i, j), limit);
            close(closed.restricted_open->density_alpha(i, j), Real(paired.density(i, j) / Real(2)), limit);
            close(closed.restricted_open->density_beta(i, j), Real(paired.density(i, j) / Real(2)), limit);
        }
    }

    // ROH-EQ-002 cross-class degeneracy: F_R at the diagonal core filling
    // is diag(0,0,3). Its first two eigenvectors need not be unique.
    Matrix<Real> s(3, 3), h(3, 3), v(3, 3);
    s(0, 0) = s(1, 1) = s(2, 2) = Real(1);
    h(0, 0) = Real(-2);
    h(1, 1) = Real(-1);
    h(2, 2) = Real(3);
    std::array<Real, 81> eri{};
    ScfProblem<Real> problem{s, h, v, eri, {3, 3, 3, 3}, 2, 1, Real(0)};
    // Separated levels and no ERIs: the lowest one-body energy for each spin
    // is a sharp lower bound on both variational spaces.
    const auto separated = solve(problem, options);
    auto unrestricted_options = options;
    unrestricted_options.method = Method::uhf;
    close(separated.total, Real(-5), limit);
    close(separated.total, solve(problem, unrestricted_options).total, limit);
    close(separated.restricted_open->density_beta(0, 0), Real(1), limit);
    close(separated.restricted_open->density_alpha(1, 1), Real(1), limit);
    check(separated.restricted_open->spin_squared == Real(3) / Real(4), "ROHF spin must be exact");

    eri[0] = eri[40] = Real(2);
    ScfGuess<Real> basis{Matrix<Real>(3, 2)};
    basis.occupied(0, 0) = basis.occupied(1, 1) = Real(1);
    auto loose = options;
    loose.energy_change = loose.orbital_gradient = Real(10);
    const auto aligned = mahoqc::scf::detail::solve_with_trial_eigen<Real>(
        problem, loose, [&] { return ScfGuess<Real>{basis.occupied.clone()}; },
        [](Matrix<Real>& trial, const Matrix<Real>& x) {
            // For S = I, X^T maps the ordered AO axes into retained coordinates.
            // Select the aligned eigenbasis rather than relying on the backend's tie-break.
            for (Index j = 0; j < 3; ++j) {
                for (Index i = 0; i < 3; ++i) { trial(i, j) = x(j, i); }
            }
        });
    close(aligned.history.front().total_energy, Real(-3), limit);
    close(aligned.history.front().max_residual, Real(0), limit);
    check(aligned.restricted_open.has_value(), "Missing aligned ROHF spin densities");
    for (Index j = 0; j < 3; ++j) {
        close(aligned.orbital_energies(j), Real(j == 2 ? 3 : 0), limit);
        for (Index i = 0; i < 3; ++i) {
            close(aligned.restricted_open->density_alpha(i, j), Real(i == j && j < 2 ? 1 : 0), limit);
            close(aligned.restricted_open->density_beta(i, j), Real(i == j && j == 0 ? 1 : 0), limit);
        }
    }
    const auto beta_before = basis.occupied.clone();
    const Real w = Real(1) / math::sqrt(Real(2));
    basis.occupied(0, 0) = basis.occupied(1, 0) = basis.occupied(1, 1) = w;
    basis.occupied(0, 1) = -w;
    // In both bases alpha fills sites 0 and 1: one-electron alpha -3,
    // no same-spin interaction, and a direct contribution of 2 regardless
    // of the beta vector. The beta one-body expectation changes on rotation.
    const auto expectation = [&](const Matrix<Real>& c) -> Real {
        close(Real(c(0, 0)*c(0, 0) + c(1, 0)*c(1, 0)), Real(1), limit);
        return Real(-3) + (h(0, 0)*c(0, 0)*c(0, 0) + h(1, 1)*c(1, 0)*c(1, 0)) + Real(2);
    };
    close(expectation(beta_before), Real(-3), limit);
    close(expectation(basis.occupied), -Real(5) / Real(2), limit);
    for (Index i = 0; i < 2; ++i) {
        close(Real(basis.occupied(i, 0)*basis.occupied(i, 0)), Real(1) / Real(2), limit);
    }
    const auto from_rotated = solve(problem, loose, basis);
    close(from_rotated.history.front().total_energy, expectation(basis.occupied), limit);
    // The rotated filling is an eigenbasis of the OLD F_R, not a fixed point.
    close(from_rotated.history.front().max_residual, Real(1) / Real(2), limit);
    basis.occupied(0, 1) = w;
    rejects([&] { solve(problem, options, basis); }, ErrorKind::invalid_input, "method.guess");

    s(2, 2) = Real(1) / Real(4);
    basis.occupied(0, 0) = Real(1);
    basis.occupied(1, 0) = basis.occupied(0, 1) = basis.occupied(1, 1) = Real(0);
    basis.occupied(2, 1) = Real(2); // Norm one but outside the retained span.
    options.overlap_eigenvalue = Real(1) / Real(2);
    rejects([&] { solve(problem, options, basis); }, ErrorKind::invalid_input, "method.guess");
}

// Exact, unit-metric examples. Form the adapted axes in X rather than
// assuming a particular eigenframe for the degenerate identity overlap.
template <class R> void symmetry_models() {
    // A scalar commutator vanishes even if a faulty provider loses the
    // normalization required by SCF-EQ-003. Reject before forming P.
    {
        Matrix<R> unit(1, 1), core(1, 1), zero(1, 1), transform(1, 1);
        unit(0, 0) = transform(0, 0) = R(1);
        core(0, 0) = R(-1);
        std::array<R, 1> none{};
        ScfProblem<R> scalar{unit, core, zero, none, {1, 1, 1, 1}, 1, 1, R(0)};
        Blocking<R> view;
        view.transform = &transform;
        view.blocks = {{1, 1, 0, false}};
        view.actions.emplace_back(unit.view(), 1);
        auto opts = default_options<R>();
        opts.prepare = [&](const Matrix<R>&) -> const Blocking<R>& { return view; };
        const auto result = solve(scalar, opts);
        check(result.total == R(-2) && result.density(0, 0) == R(2), "Normalized scalar block");
        for (int scale : {0, 2}) {
            transform(0, 0) = R(scale);
            rejects([&] { solve(scalar, opts); }, ErrorKind::invalid_input, "");
        }
    }
    Matrix<R> s(3, 3), h(3, 3), v(3, 3), axes(3, 3);
    for (Index i = 0; i < 3; ++i) s(i, i) = R(1);
    std::array<R, 81> eri{};
    ScfProblem<R> p{s, h, v, eri, {3, 3, 3, 3}, 3, 2, R(0)};
    auto options = default_options<R>();
    options.method = Method::rohf;
    Blocking<R> blocks;
    blocks.blocks = {{1, 1, 0, false}, {2, 1, 1, false}};
    blocks.transform = &axes;
    options.prepare = [&](const Matrix<R>& x) -> const Blocking<R>& {
        for (Index i = 0; i < 3; ++i)
            for (Index j = 0; j < 3; ++j) axes(i, j) = x(j, i);
        return blocks;
    };
    // A greedy closed scalar would strand one beta electron. Only the
    // plane can be closed, with the scalar open, at a zero operator.
    auto joint = solve(p, options);
    check(joint.labels[0][0].species == 1 && joint.labels[0][2].species == 0 &&
          !joint.ambiguous_filling, "Joint ROHF boundary");
    options.method = Method::rhf;
    p.n_alpha = p.n_beta = 1;
    h(0, 0) = scalar_traits<R>::epsilon();
    // Separated even at tiny scale: the plane is strictly below the scalar.
    bool descended = false;
    blocks.descend = [&](PartialFill f) {
        descended = true;
        check(!f.step && f.species == 1 && f.remaining == 1, "Core descent");
        blocks.blocks = {{1, 1, 0, false}, {1, 2, 1, false}};
    };
    check(solve(p, options).ambiguous_filling && descended, "Tied subgroup alternatives");
    // The first physical Fock raises the occupied scalar above the plane.
    // The determinant oscillates: keep M3's cap and diagnose the outgoing step.
    h(0, 0) = R(-1);
    eri[0] = R(3);
    blocks.blocks[1] = {2, 1, 1, false};
    options.max_iterations = 2;
    descended = false;
    blocks.descend = [&](PartialFill f) {
        descended = true;
        check(f.step == 1 && f.species == 1 && f.remaining == 1, "Trial descent");
        blocks.blocks[1] = {1, 2, 1, false};
    };
    rejects([&] { solve(p, options); }, ErrorKind::not_converged, "");
    check(descended, "Missing trial descent");
    blocks.blocks[1] = {2, 1, 1, false};
    blocks.descend = [&](PartialFill) {
        blocks.blocks[1] = {1, 2, 1, false};
        axes(0, 0) = R(2);
    };
    rejects([&] { solve(p, options); }, ErrorKind::invalid_input, "");
    blocks.blocks[1] = {2, 1, 1, false};
    h(1, 1) = R(1);
    rejects([&] { solve(p, options); }, ErrorKind::numerical_failure, "");

    // SYM-EQ-110: the skew block alone gives eigenvalues -1,+1,
    // each twice. Dropping it gives zero instead of -4 hartree.
    Matrix<R> id(4, 4), a(4, 4), zero(4, 4), frame(4, 4);
    for (Index i = 0; i < 4; ++i) id(i, i) = R(1);
    a(0, 3) = a(3, 0) = R(-1);
    a(1, 2) = a(2, 1) = R(1);
    std::array<R, 256> none{};
    ScfProblem<R> q{id, a, zero, none, {4, 4, 4, 4}, 2, 2, R(0)};
    blocks.transform = &frame;
    blocks.blocks = {{2, 2, 0, true}};
    options.prepare = [&](const Matrix<R>& x) -> const Blocking<R>& {
        for (Index i = 0; i < 4; ++i)
            for (Index j = 0; j < 4; ++j) frame(i, j) = x(j, i);
        return blocks;
    };
    const auto paired = solve(q, options);
    // Two four-term dot products, eigensolve and lift at unit scale.
    close(paired.total, R(-4), R(256) * scalar_traits<R>::epsilon());
    check(paired.labels[0][1].row == 1 && paired.labels[0][2].copy == 1, "Paired rows");
}

// M5 part B additions: the public spin-Fock builder reproduces the SCF
// energy parts of the returned densities (same contraction, SCF-EQ-001), and
// the dropped overlap eigenvectors of reduce_overlap are orthonormal and
// orthogonal to the retained ones (SCF-EQ-002).
template <class Real> void spin_fock_and_dropped() {
    const Real limit = Real(64) * scalar_traits<Real>::epsilon(); // Two-AO contractions.
    TwoAo<Real> data;
    data.t(0, 1) = data.t(1, 0) = -Real(1) / Real(5);
    data.eri[0] = data.eri[15] = Real(2);
    data.eri[3] = data.eri[12] = Real(1) / Real(2);
    auto options = default_options<Real>();
    const auto problem = data.problem();
    const auto paired = solve(problem, options);
    Matrix<Real> half(2, 2);
    for (Index j = 0; j < 2; ++j)
        for (Index i = 0; i < 2; ++i) half(i, j) = paired.density(i, j) / Real(2);
    for (const bool compensated : {false, true}) {
        const auto fock = spin_fock<Real>(problem, Method::rhf, half.view(), half.view(), compensated);
        close(fock.one_electron, paired.one_electron, limit);
        close(fock.two_electron, paired.two_electron, limit);
        for (Index j = 0; j < 2; ++j)
            for (Index i = 0; i < 2; ++i) check(fock.alpha(i, j) == fock.beta(i, j), "RHF spin Focks agree");
    }
    options.method = Method::uhf;
    const auto open = solve(problem, options);
    const typename ScfResult<Real>::Unrestricted& spin = *open.unrestricted;
    const auto fock = spin_fock<Real>(problem, Method::uhf, spin.density_alpha.view(), spin.density_beta.view(), false);
    close(fock.one_electron, open.one_electron, limit);
    close(fock.two_electron, open.two_electron, limit);
    Matrix<Real> wrong(3, 3);
    rejects([&] { (void)spin_fock<Real>(problem, Method::uhf, wrong.view(), wrong.view(), false); },
            ErrorKind::invalid_input, "");
    // Overlap eigenvalues 1/2 and 3/2; the cutoff 1 drops the first.
    Matrix<Real> s(2, 2);
    s(0, 0) = s(1, 1) = Real(1);
    s(0, 1) = s(1, 0) = Real(1) / Real(2);
    // Rank one cannot fit two occupied orbitals. This is bad initial input,
    // but loss from a displaced client's reference rank two is numerical.
    rejects([&] { reduce_overlap<Real>(s.view(), Real(1), 2); }, ErrorKind::invalid_input, "basis");
    rejects([&] { reduce_overlap<Real>(s.view(), Real(1), 2, 2); }, ErrorKind::numerical_failure, "");
    rejects([&] { reduce_overlap<Real>(s.view(), Real(0), 2, 2); }, ErrorKind::invalid_input, "basis");
    const auto reduced = reduce_overlap<Real>(s.view(), Real(1));
    check(reduced.retained.columns() == 1 && reduced.dropped.columns() == 1, "One dropped mode");
    const Real cross = reduced.dropped(0, 0) * reduced.retained(0, 0) + reduced.dropped(1, 0) * reduced.retained(1, 0);
    const Real norm = reduced.dropped(0, 0) * reduced.dropped(0, 0) + reduced.dropped(1, 0) * reduced.dropped(1, 0);
    close(cross, Real(0), limit);
    close(norm, Real(1), limit);
    check(reduce_overlap<Real>(s.view(), Real(1) / Real(4)).dropped.columns() == 0, "No dropped mode at full rank");
}

// The in-class step for a given operator (used by the semicanonical orbitals of
// M9): f' = U^T f U is diagonal inside both classes, its diagonal is the energies,
// and nothing is mixed between the classes or between species.
template <class Real> void class_rotation() {
    using Labels = std::vector<OrbitalLabel>;
    const Real limit = Real(256) * scalar_traits<Real>::epsilon(); // n = 7, |f| near 10
    const auto rotated = [](const Matrix<Real>& f, const Matrix<Real>& u) {
        const Index n = f.rows();
        Matrix<Real> right(n, n), out(n, n);
        using enum linalg::Transpose;
        linalg::multiply(none, none, Real(1), f, u, Real(0), right);
        linalg::multiply(transpose, none, Real(1), u, right, Real(0), out);
        return out;
    };
    const auto diagonal = [&](const Matrix<Real>& f, const ClassRotation<Real>& c, Index occupied) {
        const auto g = rotated(f, c.rotation);
        for (Index q = 0; q < f.rows(); ++q) {
            for (Index p = 0; p < f.rows(); ++p) {
                if ((p < occupied) == (q < occupied)) {
                    close(g(p, q), p == q ? c.energies(p) : Real(0), limit);
                } else {
                    check(c.rotation(p, q) == Real(0), "classes are mixed");
                }
            }
        }
    };
    // Without labels: two classes, ascending energies in each.
    {
        Matrix<Real> f(5, 5);
        for (Index p = 0; p < 5; ++p) {
            for (Index q = 0; q < 5; ++q) {
                f(p, q) = Real(1) / Real(static_cast<int>(p + q + 1));
            }
            f(p, p) += Real(static_cast<int>((p * 3) % 5));
        }
        const auto c = canonicalize<Real>({}, f, 2, {}, "step");
        diagonal(f, c, 2);
        check(c.labels.empty() && c.energies(0) < c.energies(1) && c.energies(2) < c.energies(3) &&
                  c.energies(3) < c.energies(4),
              "class rotation: order");
    }
    // Species 0 of dimension one and species 1 of dimension two, two coupled copies
    // of the second in the occupied class: one rotation for both rows.
    {
        const std::vector<SpeciesBlock> blocks{{1, 2, 0, false}, {2, 2, 2, false}};
        const Labels labels{{1, 0, 0}, {1, 0, 1}, {0, 0, 0}, {1, 1, 0}, {1, 1, 1}, {0, 1, 0}};
        Matrix<Real> f(6, 6);
        for (Index p = 0; p < 6; ++p) {
            f(p, p) =
                Real(static_cast<int>(std::array{3, 3, 2, 1, 1, 9}[static_cast<std::size_t>(p)]));
        }
        f(0, 3) = f(3, 0) = f(1, 4) = f(4, 1) = Real(2);
        const auto c = canonicalize<Real>(blocks, f, 5, labels, "step");
        diagonal(f, c, 5);
        // Eigenvalues 2 -+ sqrt(5) around the level 2 of species 0.
        const std::array<std::size_t, 6> species{1, 1, 0, 1, 1, 0};
        for (std::size_t j = 0; j < 6; ++j) {
            check(c.labels[j].species == species[j], "class rotation: labels");
        }
        close(c.energies(0), Real(2) - math::sqrt(Real(5)), limit);
        check(c.energies(0) == c.energies(1) && c.rotation(0, 0) == c.rotation(1, 1) &&
                  c.rotation(3, 0) == c.rotation(4, 1) && c.rotation(0, 1) == Real(0) &&
                  c.rotation(3, 0) != Real(0) && c.labels[1].row == 1 &&
                  c.labels[3].copy != c.labels[0].copy,
              "class rotation: partners");
        rejects([&] { canonicalize<Real>(blocks, f, 4, labels, "step"); },
                ErrorKind::internal_error, "");
        rejects([&] { canonicalize<Real>({}, f, 5, labels, "step"); }, ErrorKind::internal_error,
                "");
        auto wrong = labels;
        wrong[1].copy = 1;
        rejects([&] { canonicalize<Real>(blocks, f, 5, wrong, "step"); }, ErrorKind::internal_error,
                "");
        wrong = labels;
        wrong[5].species = 2;
        rejects([&] { canonicalize<Real>(blocks, f, 5, wrong, "step"); }, ErrorKind::internal_error,
                "");
        // Each fault alone; consecutive rows of one species are not enough.
        const auto bad = [&](const std::vector<SpeciesBlock>& b, const Labels& l) {
            rejects([&] { canonicalize<Real>(b, f, 5, l, "step"); }, ErrorKind::internal_error, "");
        };
        const auto with = [&](std::size_t first, std::size_t last, Index copy) {
            auto l = labels;
            for (std::size_t j = first; j <= last; ++j) { l[j].copy = copy; }
            return l;
        };
        bad(blocks, with(3, 4, 0)); // both rows: the second copy is the first again
        bad(blocks, with(5, 5, 0)); // the same across the classes
        bad(blocks, with(3, 4, -1));
        bad(blocks, with(3, 4, 2));
        wrong = labels;
        std::swap(wrong[0], wrong[1]);
        bad(blocks, wrong);
        wrong = labels;
        wrong[1].row = 0;
        bad(blocks, wrong);
        // Declared multiplicities and dimensions that are not those of the labels.
        const Index huge = std::numeric_limits<Index>::max();
        for (const Index copies : {Index(-1), Index(1), Index(3), huge}) {
            bad({{1, 2, 0, false}, {2, copies, 2, false}}, labels);
        }
        bad({{1, 2, 0, false}, {2, 2, 2, false}, {1, 1, 6, false}}, labels);
        for (const Index dimension : {Index(0), Index(1), Index(3), huge}) {
            bad({{1, 2, 0, false}, {dimension, 2, 2, false}}, labels);
        }
        bad({{1, 2, 0, true}, {2, 2, 2, false}}, labels);
        // Allowed: a species without a copy, copy numbers in any order.
        auto permuted = labels;
        for (const std::size_t j : {0U, 1U, 3U, 4U}) { permuted[j].copy = 1 - labels[j].copy; }
        std::swap(permuted[2].copy, permuted[5].copy);
        const auto same = canonicalize<Real>(
            std::vector<SpeciesBlock>{{1, 2, 0, false}, {2, 2, 2, false}, {3, 0, 6, false}}, f, 5,
            permuted, "step");
        diagonal(f, same, 5);
        close(same.energies(0), c.energies(0), limit);
        // Every failure names the stage, also where shared routines do not know it.
        f(0, 0) = f(1, 1) = Real(Real(0) / Real(0));
        try {
            canonicalize<Real>(blocks, f, 5, labels, "alpha step");
            check(false, "class rotation: nonfinite operator accepted");
        } catch (const Error& error) {
            check(error.kind() == ErrorKind::numerical_failure &&
                      std::string_view(error.what()) ==
                          "SCF alpha step: nonfinite symmetry operator",
                  error.what());
        }
    }
    // SYM-EQ-110: a conjugate pair whose coupling is skew only.
    {
        const std::vector<SpeciesBlock> blocks{{2, 2, 0, true}};
        const Labels labels{{0, 0, 0}, {0, 0, 1}, {0, 1, 0}, {0, 1, 1}};
        Matrix<Real> f(4, 4);
        f(0, 3) = f(3, 0) = Real(-1);
        f(1, 2) = f(2, 1) = Real(1);
        const auto c = canonicalize<Real>(blocks, f, 4, labels, "step");
        diagonal(f, c, 4);
        close(c.energies(0), Real(-1), limit);
        close(c.energies(3), Real(1), limit);
    }
    check(canonicalize<Real>({}, Matrix<Real>(0, 0), 0, {}, "step").energies.size() == 0,
          "class rotation: nothing");
}

template <class Real> void run() {
    class_rotation<Real>();
    symmetry_models<Real>();
    orthogonalization_and_energy<Real>();
    final_class_diagonalization<Real>();
    diis<Real>();
    cutoff_model<Real>();
    unrestricted<Real>();
    restricted_open<Real>();
    spin_fock_and_dropped<Real>();
}
} // namespace

int main(int argc, char** argv) {
    try {
        const bool extended = argc == 2 && std::string_view(argv[1]) == "512";
        establish_numerical_context({.mpfr_precision_bits = extended ? 512 : 256});
        linalg::set_backend_threads(1);
        if (!extended) {
            run<Binary32>();
            run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>();
#endif
        }
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
