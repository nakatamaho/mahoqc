#include "corrected_frame.hpp"
#include "diis.hpp"
#include "solve_detail.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/scf/extrapolation.hpp"

#include "../../linalg/tests/weak_orbital.hpp"

#include <array>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
using namespace mahoqc;
using namespace mahoqc::scf;
using linalg::Matrix;
using linalg::Vector;
namespace diis_detail = mahoqc::scf::detail;

void check(bool condition, const std::string& message) {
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
    Matrix<Real> f(9, 9), d(9, 9);
    f(0, 0) = fock;
    d(axis % 9, axis / 9) = error;
    d(axis / 9, axis % 9) = -error;
    return {std::move(f), std::move(d)};
}

template <class Real> void diis() {
    const Real e = scalar_traits<Real>::epsilon();
    const Real limit = Real(8) * math::sqrt(e);
    std::deque<diis_detail::Pair<Real>> history;
    Iteration<Real> row{};
    // The limit of the history is written here for each type.
    const Index most = scalar_traits<Real>::precision() > 53 ? 30 : 8;
    const auto trial = [&](Real f, Real error, Index axis = 1, Index longest = 30) {
        row = {};
        return diis_detail::trial_fock(history, pair(f, error, axis), std::min(longest, most), e, limit, row)(0, 0);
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
    // Orthogonal errors of equal length.
    std::vector<Index> axes;
    for (Index column = 0; column < 9; ++column) {
        for (Index line = column + 1; line < 9; ++line) { axes.push_back(9 * column + line); }
    }
    const auto axis = [&](Index i) { return axes.at(static_cast<std::size_t>(i)); };
    for (Index i = 0; i < most; ++i) {
        trial(Real(i + 1), Real(1), axis(i));
        check(row.diis_vectors == i + 1 && row.diis_evicted == 0 && row.diis_pruned == 0, "DIIS cap reached early");
    }
    trial(Real(most + 1), Real(1), axis(most));
    check(row.diis_vectors == most && row.diis_evicted == 1 && row.diis_pruned == 0 &&
          history.front().fock(0, 0) == Real(2), "DIIS did not evict oldest");
    trial(Real(most + 2), Real(1), axis(most));
    check(row.diis_vectors == 1 && row.diis_evicted == 1 && row.diis_pruned == most - 1 &&
          history.front().fock(0, 0) == Real(most + 2), "DIIS did not retain newest after retries");
    // A lower limit after a long history: the oldest leave until it holds.
    history.clear();
    for (Index i = 0; i < most; ++i) { trial(Real(i + 1), Real(1), axis(i)); }
    trial(Real(most + 1), Real(1), axis(most), 8);
    check(row.diis_vectors == 8 && row.diis_evicted == most - 7 && row.diis_pruned == 0 &&
          history.front().fock(0, 0) == Real(most - 6), "DIIS did not return to eight pairs");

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

// Eight pairs unless the residual and the threshold of the run are both below 2^-36 hartree, the
// default threshold of the orbital gradient in binary64, which its rounding moves by a few spacings.
template <class Real> void history_limit() {
    const Index most = scalar_traits<Real>::precision() > 53 ? 30 : 8;
    const Real gate = Real(1) / Real(68719476736), above = gate * (Real(1) + Real(1) / Real(1048576)),
               below = gate * (Real(1) - Real(1) / Real(1048576));
    const auto at = [](const Real& residual, const Real& threshold) {
        return diis_detail::history_limit<Real>(residual, threshold);
    };
    check(at(below, below) == most && at(Real(0), Real(gate / Real(1024))) == most, "Limit below the gate");
    check(at(above, below) == 8 && at(Real(1), below) == 8, "Limit above the gate");
    check(at(below, above) == 8 && at(Real(0), Real(1)) == 8, "Limit with a loose threshold");
    // At the gate itself, as the program has it, neither is below it.
    const Real own = math::convert<Real>(default_options<Binary64>().orbital_gradient);
    check(at(own, below) == 8 && at(below, own) == 8 && at(below, below) == most, "Limit at the gate");
}

// The limit in a whole run whose residual rises above the gate again. No interaction, five filled
// levels at -1 and seven empty ones at 1 hartree: a rotation by t between them has the residual 4t.
// In place of the trial orbitals the run gets prescribed ones: 12 different rotations by 2^-40, one by
// 2^-20, five more small ones, and the solution.
template <class Real> struct Prescribed {
    static constexpr Index size = 12, filled = 5, rise = 13, last = 19;
    static inline Index step = 0;
    static void orbitals(Matrix<Real>& trial, const Matrix<Real>& x) {
        ++step; // of the evaluation that these orbitals belong to; the first one has the core guess
        Matrix<Real> c(size, size);
        for (Index i = 0; i < size; ++i) { c(i, i) = Real(1); }
        if (step < last) {
            const Index i = step % filled, a = filled + step % (size - filled);
            const Real sine = math::integer_power(Real(2), Index(step == rise ? -20 : -40));
            c(i, i) = c(a, a) = math::sqrt(Real(Real(1) - sine * sine));
            c(a, i) = sine;
            c(i, a) = -sine;
        }
        linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1), x.view(), c.view(),
                         Real(0), trial.view());
    }
};

template <class Real> void limit_in_a_run() {
    using Run = Prescribed<Real>;
    const Index k = Run::size;
    Matrix<Real> s(k, k), h(k, k), none(k, k);
    for (Index i = 0; i < k; ++i) {
        s(i, i) = Real(1);
        h(i, i) = Real(i < Run::filled ? -1 : 1);
    }
    const std::vector<Real> eri(static_cast<std::size_t>(k * k * k * k), Real(0));
    const ScfProblem<Real> problem{s, h, none, eri, {k, k, k, k}, Run::filled, Run::filled, Real(0)};
    auto options = default_options<Real>();
    options.energy_change = options.orbital_gradient = math::integer_power(Real(2), Index(-60));
    Run::step = 1;
    const auto result = mahoqc::scf::detail::solve_with_trial_eigen<Real>(problem, options, nullptr, Run::orbitals);
    check(std::ssize(result.history) == Run::last, "The prescribed run has another length");
    const Index most = scalar_traits<Real>::precision() > 53 ? 30 : 8;
    Index held = 0;
    for (const auto& row : result.history) {
        if (row.iteration == Run::last) { break; }
        const bool below = row.iteration != Run::rise;
        check(row.max_residual > Real(0) || row.iteration == 1, "The prescribed run has no residual");
        check((row.max_residual < Real(1) / Real(68719476736)) == below, "The prescribed residual");
        const Index evicted = std::max(Index(0), held + 1 - (below ? most : 8));
        check(row.diis_evicted == evicted && row.diis_vectors + row.diis_pruned == held + 1 - evicted,
              "Limit of the history in a run");
        check(most == 8 || below || evicted == 5, "The residual rose with too few pairs");
        held = row.diis_vectors;
    }
    check(most == 8 || held > 8, "The history did not grow again below the gate");
}

// The errors are divided by their common largest element once for each error. The trial is, bit for
// bit, that of a division in every product of two elements, written out here.
template <class Real> void common_scale() {
    const Real e = scalar_traits<Real>::epsilon(), limit = Real(8) * math::sqrt(e);
    const Index rank = 3, columns = 6, count = scalar_traits<Real>::precision() > 53 ? 30 : 8;
    std::deque<diis_detail::Pair<Real>> pairs;
    std::vector<Matrix<Real>> fock, error;
    Matrix<Real> last;
    for (Index m = 0; m < count; ++m) {
        Matrix<Real> f(rank, columns), d(rank, columns);
        for (Index j = 0; j < columns; ++j) {
            for (Index i = 0; i < rank; ++i) {
                // Quotients by odd numbers, so that neither they nor their quotients are exact.
                d(i, j) = Real((7 * i + 5 * j + 3 * m + i * j * m) % 23 - 11) / Real(2 * m + 3 * i + 7);
            }
            for (Index i = j % rank; i < rank; ++i) {
                f(i, j) = Real((5 * i + 3 * j + 11 * m) % 19 - 9) / Real(m + 3);
                f(j % rank, j - j % rank + i) = f(i, j);
            }
        }
        fock.push_back(f.clone());
        error.push_back(d.clone());
        Iteration<Real> row{};
        last = diis_detail::trial_fock<Real>(pairs, {std::move(f), std::move(d)}, count, e, limit, row);
        check(row.diis_pruned == 0 || m >= columns * rank, "The test of the common scale lost a pair");
    }
    const Index first = count - std::ssize(pairs), kept = std::ssize(pairs);
    check(kept >= 8, "The test of the common scale has too few pairs");
    const auto at = [first](const std::vector<Matrix<Real>>& all, Index m) -> const Matrix<Real>& {
        return all.at(static_cast<std::size_t>(first + m));
    };
    Real scale(0);
    for (Index m = 0; m < kept; ++m) {
        for (Index j = 0; j < columns; ++j) {
            for (Index i = 0; i < rank; ++i) { scale = std::max(scale, math::abs(at(error, m)(i, j))); }
        }
    }
    Matrix<Real> gram(kept, kept), wanted(rank, columns);
    for (Index m = 0; m < kept; ++m) {
        for (Index n = 0; n <= m; ++n) {
            Real sum(0);
            for (Index j = 0; j < columns; ++j) {
                for (Index i = 0; i < rank; ++i) {
                    sum += (at(error, m)(i, j) / scale) * (at(error, n)(i, j) / scale);
                }
            }
            gram(m, n) = gram(n, m) = sum;
        }
    }
    const Extrapolation<Real> solved = extrapolate<Real>(gram, Real(64) * e, limit);
    check(solved.status == ExtrapolationStatus::accepted, "The test of the common scale has no solution");
    for (Index m = 0; m < kept; ++m) {
        for (Index j = 0; j < columns; ++j) {
            for (Index i = 0; i < rank; ++i) { wanted(i, j) += solved.coefficients(m) * at(fock, m)(i, j); }
        }
    }
    for (Index j = 0; j < columns; ++j) {
        for (Index i = 0; i < rank; ++i) { check(last(i, j) == wanted(i, j), "Common scale changes bits"); }
    }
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
            const Matrix<Real> mixed = diis_detail::trial_fock<Real>(pairs, {std::move(f), std::move(error)}, 8,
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

// M10 part B: the two-electron part alone. Integers small enough for exact sums in every type
// give RSP-EQ-001 and h + G = F without an error; a factor of a power of two passes through; the
// choice of the sums is that of the caller.
template <class Real> void two_electron_alone() {
    constexpr Index k = 3;
    Matrix<Real> s(k, k), t(k, k), v(k, k), none(k, k);
    std::array<Real, 81> eri{};
    std::array<Matrix<Real>, 2> d{Matrix<Real>(k, k), Matrix<Real>(k, k)}; // no densities: any sign
    const auto at = [](Index i, Index j, Index l, Index m) -> std::size_t {
        return static_cast<std::size_t>(i + k * (j + k * (l + k * m)));
    };
    const auto pair = [](Index i, Index j) -> Index { return i > j ? i * (i + 1) / 2 + j : j * (j + 1) / 2 + i; };
    for (Index j = 0; j < k; ++j)
        for (Index i = 0; i < k; ++i) {
            s(i, j) = Real(i == j ? 1 : 0);
            t(i, j) = Real(static_cast<int>(3 + 2 * pair(i, j)));
            v(i, j) = -Real(static_cast<int>(7 * pair(i, j)));
            d[0](i, j) = Real(static_cast<int>(pair(i, j) % 4) - 2);
            d[1](i, j) = Real(3 - static_cast<int>(pair(i, j) * pair(i, j) % 7));
            for (Index m = 0; m < k; ++m)
                for (Index l = 0; l < k; ++l) {
                    const Index x = pair(i, j), y = pair(l, m);
                    eri[at(i, j, l, m)] = Real(static_cast<int>((x * y + 5 * (x + y)) % 11));
                }
        }
    const ScfProblem<Real> problem{s, t, v, eri, {k, k, k, k}, 1, 1, Real(0)},
        two_only{s, none, none, eri, {k, k, k, k}, 1, 1, Real(0)};
    for (const Method method : {Method::rhf, Method::uhf, Method::rohf})
        for (const bool compensated : {false, true}) {
            const auto g = two_electron_part<Real>(problem, method, d[0], d[1], compensated);
            const auto f = spin_fock<Real>(problem, method, d[0], d[1], compensated);
            const auto same = spin_fock<Real>(two_only, method, d[0], d[1], compensated);
            std::array<Matrix<Real>, 2> small{Matrix<Real>(k, k), Matrix<Real>(k, k)};
            const Real tiny = scalar_traits<Real>::epsilon() * scalar_traits<Real>::epsilon();
            for (std::size_t spin = 0; spin < 2; ++spin)
                for (Index j = 0; j < k; ++j)
                    for (Index i = 0; i < k; ++i) small[spin](i, j) = d[spin](i, j) * tiny;
            const auto scaled = two_electron_part<Real>(problem, method, small[0], small[1], compensated);
            for (std::size_t spin = 0; spin < 2; ++spin) {
                const auto& found = spin ? g.beta : g.alpha;
                const auto& fock = spin ? f.beta : f.alpha;
                for (Index j = 0; j < k; ++j)
                    for (Index i = 0; i < k; ++i) {
                        Real twice(0); // 2 G, so that the half of the closed shell is exact
                        for (Index m = 0; m < k; ++m)
                            for (Index l = 0; l < k; ++l) {
                                const Real sum = d[0](l, m) + d[1](l, m);
                                twice += Real(2) * eri[at(i, j, l, m)] * sum;
                                twice -= eri[at(i, l, j, m)] *
                                         (method == Method::rhf ? sum : Real(Real(2) * d[spin](l, m)));
                            }
                        check(Real(2) * found(i, j) == twice, "Two-electron part: definition");
                        check(fock(i, j) == t(i, j) + v(i, j) + found(i, j), "Two-electron part: F - h");
                        check((spin ? same.beta : same.alpha)(i, j) == found(i, j),
                              "Two-electron part: other bits than the Fock build");
                        check((spin ? scaled.beta : scaled.alpha)(i, j) == found(i, j) * tiny,
                              "Two-electron part: a small density");
                    }
            }
        }
    // 1 + e/4 + e/4 - 1: the plain sum loses both small terms.
    TwoAo<Real> data;
    data.eri[0] = data.eri[3] = data.eri[12] = Real(1);
    data.eri[1] = data.eri[2] = data.eri[4] = data.eri[8] = scalar_traits<Real>::epsilon() / Real(4);
    Matrix<Real> zero(2, 2), density(2, 2);
    density(0, 0) = density(0, 1) = density(1, 0) = Real(1);
    density(1, 1) = -Real(1);
    for (const bool compensated : {false, true})
        check(two_electron_part<Real>(data.problem(), Method::uhf, zero, density, compensated).alpha(0, 0) ==
                  (compensated ? Real(scalar_traits<Real>::epsilon() / Real(2)) : Real(0)),
              "Two-electron part: choice of the sums");
    // What is not finite is returned, not refused; shapes are refused as in spin_fock.
    density(1, 1) = scalar_traits<Real>::largest() * Real(2);
    for (const Method method : {Method::rhf, Method::uhf}) {
        const auto g = two_electron_part<Real>(data.problem(), method, zero, density, true);
        check(!math::is_finite(g.alpha(0, 0)) && !math::is_finite(g.beta(1, 0)), "Two-electron part: range");
    }
    const auto refused = [&](const ScfProblem<Real>& p, const Matrix<Real>& a, const Matrix<Real>& b) {
        rejects([&] { (void)two_electron_part<Real>(p, Method::uhf, a, b, false); }, ErrorKind::invalid_input, "");
    };
    refused(data.problem(), density, d[0]);
    refused(data.problem(), d[0], density);
    auto wrong = data.problem();
    wrong.eri_shape[3] = 1;
    refused(wrong, zero, density);
    wrong = data.problem();
    wrong.eri = wrong.eri.first(15);
    refused(wrong, zero, density);
    const Matrix<Real> empty;
    wrong = data.problem();
    wrong.overlap = empty;
    refused(wrong, empty, empty);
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

template <class Real> std::string name_of() {
    return std::string(scalar_traits<Real>::name) + '-' + std::to_string(scalar_traits<Real>::precision());
}

// SCF-EQ-006 and the metric limit. Eight Gaussian functions in a line overlap by
// exp(-(i - j)^2 / 8), condition number 7.5e4. How much the eigensolver loses is up to it, so
// that the test compares with the correction applied to its vectors, not with their defect.
template <class Real> void corrected_vectors() {
    const Index k = 8;
    Matrix<Real> s(k, k), kinetic(k, k), none(k, k);
    for (Index j = 0; j < k; ++j) {
        kinetic(j, j) = Real(static_cast<int>(j)) / Real(8);
        for (Index i = 0; i < k; ++i) {
            const Real d = Real(static_cast<int>(i - j));
            s(i, j) = math::exp(Real(-d * d / Real(8)));
        }
    }
    const auto defect = [&](const Matrix<Real>& c) -> Real {
        const auto image = linalg::multiply_accurate<Real>(s, c);
        return linalg::gram_defect<Real>(c, image).value();
    };
    const auto options = default_options<Real>();
    const auto reduced = reduce_overlap<Real>(s.view(), options.overlap_eigenvalue);
    const auto limit = linalg::metric_limit<Real>(reduced.spectrum, k);
    check(reduced.x.columns() == k && limit.has_value(), "All modes are retained");
    // Spectrum, retained and dropped vectors are those of the eigensolver, untouched.
    auto vectors = s.clone();
    Vector<Real> values(k);
    linalg::symmetric_eigen(vectors.view(), values.view());
    const Orthogonalization<Real> cut = reduce_overlap<Real>(s.view(), Real((values(1) + values(2)) / Real(2)));
    check(cut.retained.columns() == k - 2 && cut.dropped.columns() == 2, "Two dropped modes");
    for (Index j = 0; j < k; ++j) {
        check(reduced.spectrum(j) == values(j) && cut.spectrum(j) == values(j), "Spectrum");
        for (Index i = 0; i < k; ++i) {
            check(reduced.retained(i, j) == vectors(i, j) &&
                      (j < 2 ? cut.dropped(i, j) : cut.retained(i, j - 2)) == vectors(i, j),
                  "Eigenvectors");
        }
    }
    auto plain = reduced.retained.clone();
    for (Index j = 0; j < k; ++j) {
        const Real root = math::sqrt(reduced.spectrum(j));
        for (Index i = 0; i < k; ++i) { plain(i, j) /= root; }
    }
    const Real before = defect(plain), after = defect(reduced.x);
    const linalg::MetricFrame<Real> frame =
        linalg::orthonormalize<Real>(s, std::move(plain), Real(*limit / Real(2)));
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) {
            check(frame.vectors(i, j) == reduced.x(i, j), "The vectors are not the corrected ones");
        }
    }
    check(after <= *limit && after <= before, "Corrected vectors");
    const std::vector<Real> eri(static_cast<std::size_t>(k * k * k * k));
    const ScfProblem<Real> problem{s, kinetic, none, eri, {k, k, k, k}, 2, 2, Real(0)};
    auto result = solve(problem, options);
    const Real final_defect = defect(result.coefficients);
    std::cout << name_of<Real>() << " metric over limit: plain " << format_decimal(Real(before / *limit))
              << ", corrected " << format_decimal(Real(after / *limit)) << ", orbitals "
              << format_decimal(Real(final_defect / *limit)) << '\n';
    check(final_defect <= *limit, "Final orbitals");

    // The limit of a result: its retained eigenvalues are those that reach its cutoff.
    check(metric_limit<Real>(result) == limit, "Limit of a result");
    const Real cutoff = result.cutoff;
    result.cutoff = (result.overlap_eigenvalues(0) + result.overlap_eigenvalues(1)) / Real(2);
    check(!metric_limit<Real>(result), "A retained eigenvalue below the cutoff");
    result.cutoff = cutoff;
    Matrix<Real> fewer(k, k - 1);
    result.coefficients = std::move(fewer);
    check(!metric_limit<Real>(result), "A dropped eigenvalue above the cutoff");
    result.cutoff = (result.overlap_eigenvalues(0) + result.overlap_eigenvalues(1)) / Real(2);
    check(metric_limit<Real>(result).has_value(), "One dropped mode in the limit");
    result.overlap_eigenvalues(0) = -scalar_traits<Real>::largest() * Real(2);
    check(!metric_limit<Real>(result), "An eigenvalue that is not finite");
}

template <class F> void numerical_loss(F&& function, std::string_view text) {
    try {
        function();
    } catch (const Error& error) {
        check(error.kind() == ErrorKind::numerical_failure &&
                  std::string_view(error.what()).find(text) != std::string_view::npos,
              error.what());
        return;
    }
    check(false, "Missing refusal: " + std::string(text));
}

// The correction stage of reduce_overlap with frames that no eigensolver is known to return.
// For S = 1 and x = 1 + 3 e^(1/2) the first step leaves a defect of 27 e, between half the limit
// and the limit 32 e / (1 - e): only a second step meets the target. Two steps cannot repair
// x = 3/2; they leave a defect of 0.43, and the stage refuses.
template <class Real> void correction_stage() {
    const Real e = scalar_traits<Real>::epsilon();
    Vector<Real> spectrum(1);
    spectrum(0) = Real(1);
    const Real limit = linalg::metric_limit<Real>(spectrum, 1).value();
    Matrix<Real> one(1, 1), x(1, 1);
    one(0, 0) = Real(1);
    x(0, 0) = Real(1) + Real(3) * math::sqrt(e);
    const auto first = linalg::orthonormalize<Real>(one, x.clone(), limit);
    check(first.defect > limit / Real(2) && first.defect <= limit, "The first step leaves enough: the test is empty");
    const Matrix<Real> corrected = diis_detail::corrected_frame<Real>(one, std::move(x), limit);
    const auto image = linalg::multiply_accurate<Real>(one, corrected);
    check(linalg::gram_defect<Real>(corrected, image).value() <= limit / Real(2), "Second step of the correction");
    Matrix<Real> far(1, 1);
    far(0, 0) = Real(3) / Real(2);
    numerical_loss([&] { (void)diis_detail::corrected_frame<Real>(one, std::move(far), limit); },
                   "metric loss after the correction");
}

// A closed-shell problem without interaction whose frame X is replaced by a given one.
template <class Real> struct Framed {
    Matrix<Real> s, h, none, x, transform;
    std::vector<Matrix<Real>> actions;
    std::vector<Real> eri;
    ScfOptions<Real> options = default_options<Real>();
    Blocking<Real> view;

    Framed(Index k, Index n, std::vector<SpeciesBlock> blocks)
        : s(k, k), h(k, k), none(k, k), x(k, n), transform(n, n),
          eri(static_cast<std::size_t>(k * k * k * k)) {
        for (Index i = 0; i < n; ++i) { transform(i, i) = Real(1); }
        actions.push_back(transform.clone());
        view.blocks = std::move(blocks);
        view.transform = &transform;
    }
    ScfResult<Real> run(const std::function<ScfGuess<Real>()>& guess = nullptr) {
        const Index k = s.rows();
        view.actions.clear();
        for (const auto& action : actions) { view.actions.emplace_back(action.view(), 1); }
        options.prepare = [this](Matrix<Real>& frame) -> const Blocking<Real>& {
            check(frame.rows() == x.rows() && frame.columns() == x.columns(), "Rank of the frame");
            frame = x.clone();
            return view;
        };
        return solve<Real>({s, h, none, eri, {k, k, k, k}, 1, 1, Real(0)}, options, guess);
    }
};

// The final test of the orbitals with symmetry: the weak orbital with the swap of the two
// functions. X is the fixture, and the blocks have one copy each, so that the orbitals are X.
template <class Real> void final_metric() {
    const mahoqc::test::WeakOrbital<Real> weak;
    Framed<Real> model(2, 2, {{1, 1, 0, false}, {1, 1, 1, false}});
    model.s = weak.overlap.clone();
    for (Index i = 0; i < 4; ++i) { model.h.data()[i] = Real(-1); } // acts on the even function only
    model.actions[0](0, 0) = Real(-1);
    model.view.invariance = linalg::invariance_limit<Real>(weak.spectrum, 2).value();
    model.x = weak.vectors.clone();
    const auto result = model.run();
    const Real limit = metric_limit<Real>(result).value();
    // Ascending energies: the even function first.
    for (Index i = 0; i < 2; ++i) {
        check(math::abs(result.coefficients(i, 1)) == weak.vectors(0, 0), "The orbitals are the frame");
    }
    check(mahoqc::test::written_defect<Real>(weak.overlap, result.coefficients, 1) >
              Real(Real(5) / Real(2) * limit),
          "The written product shows no loss: the test is empty");
    // X longer by a factor 1 + t has the defect 2 t (1 + t / 2) sqrt(2). The defect is 7/8 and 9/8
    // of the limit, far above the rounding of 0.19 of it at most.
    for (const int eighths : {7, 9}) {
        const Real t = Real(eighths) / Real(16) * limit / math::sqrt(Real(2));
        for (Index i = 0; i < 4; ++i) { model.x.data()[i] = weak.vectors.data()[i] * (Real(1) + t); }
        if (eighths == 7) {
            (void)model.run();
        } else {
            numerical_loss([&] { (void)model.run(); }, "lifted orbital metric loss");
        }
    }
    // The limit of the metric itself reaches 1/4: S = diag(1, 512 e^2) is exact in every solver.
    const Real e = scalar_traits<Real>::epsilon();
    Matrix<Real> steep(2, 2);
    steep(0, 0) = Real(1);
    steep(1, 1) = Real(512) * e * e;
    numerical_loss([&] { (void)reduce_overlap<Real>(steep.view(), Real(e * e)); },
                   "too ill-conditioned for a metric test");
    steep(1, 1) = Real(2048) * e * e;
    check(reduce_overlap<Real>(steep.view(), Real(e * e)).x.columns() == 2, "Metric limit below 1/4");
}

// The invariance limit against the gates a_n and a_2n, with the spectra of docs/verification/scf.md.
// All matrices are diagonal in X except for one planted element of `spacings` e.
template <class Real> void invariance_limits() {
    const Real e = scalar_traits<Real>::epsilon();
    // Accepted, or refused with a text.
    const auto expect = [](auto&& model, bool accepted, std::string_view text) {
        if (accepted) {
            (void)model.run();
        } else {
            numerical_loss([&] { (void)model.run(); }, text);
        }
    };
    // K = 4, n = 3, condition 7/4 over 1/64 or 1/32, one mode dropped. The operator is
    // [-1, y, 0; y, 1, 0; 0, 0, 0] in X, y between two species.
    const auto forbidden = [&](int weak, bool handed_over, int spacings, bool accepted) {
        Framed<Real> model(4, 3, {{1, 1, 0, false}, {1, 1, 1, false}, {1, 1, 2, false}});
        Vector<Real> spectrum(4);
        spectrum(0) = Real(1) / Real(1073741824);
        spectrum(1) = Real(1) / Real(weak);
        spectrum(2) = Real(1);
        spectrum(3) = Real(7) / Real(4);
        for (Index i = 0; i < 4; ++i) { model.s(i, i) = spectrum(i); }
        model.options.overlap_eigenvalue = Real(1) / Real(1024);
        for (Index i = 0; i < 3; ++i) { model.x(i + 1, i) = Real(1) / math::sqrt(spectrum(i + 1)); }
        const Real length = model.x(1, 0);
        model.h(1, 1) = -spectrum(1);
        model.h(2, 2) = Real(1);
        model.h(1, 2) = model.h(2, 1) = Real(spacings) * e / length;
        if (handed_over) { model.view.invariance = linalg::invariance_limit<Real>(spectrum, 3).value(); }
        expect(model, accepted, "forbidden symmetry blocks");
    };
    forbidden(64, true, 104, true); // e condition = 112 e
    forbidden(64, true, 120, false);
    forbidden(32, true, 80, true); // 56 e, below a_3 = 96 e
    forbidden(32, true, 104, false);
    forbidden(64, false, 80, true); // a_3 alone
    forbidden(64, false, 104, false);
    // K = 8, n = 3, condition 208. An action with the element y between the occupied orbital and
    // another: the commutator with the projector is y.
    const auto commutator = [&](bool handed_over, int spacings, bool accepted) {
        Framed<Real> model(8, 3, {{1, 1, 0, false}, {1, 1, 1, false}, {1, 1, 2, false}});
        Vector<Real> spectrum(8);
        for (Index i = 0; i < 5; ++i) { spectrum(i) = Real(1) / Real(1073741824); }
        spectrum(5) = Real(1) / Real(128);
        spectrum(6) = Real(1);
        spectrum(7) = Real(13) / Real(8);
        for (Index i = 0; i < 8; ++i) { model.s(i, i) = spectrum(i); }
        model.options.overlap_eigenvalue = Real(1) / Real(1024);
        for (Index i = 0; i < 3; ++i) { model.x(i + 5, i) = Real(1) / math::sqrt(spectrum(i + 5)); }
        model.h(5, 5) = -spectrum(5);
        model.h(6, 6) = Real(1);
        model.actions[0](1, 1) = Real(-1);
        model.actions[0](1, 0) = Real(spacings) * e;
        if (handed_over) { model.view.invariance = linalg::invariance_limit<Real>(spectrum, 3).value(); }
        expect(model, accepted, "occupied spin projector violates symmetry");
    };
    commutator(true, 200, true);
    commutator(true, 232, false);
    commutator(false, 180, true); // a_6 = 192 e
    commutator(false, 200, false);
    // A limit that is none is refused.
    Framed<Real> model(2, 2, {{1, 1, 0, false}, {1, 1, 1, false}});
    model.s = model.transform.clone();
    model.x = model.transform.clone();
    model.h(0, 0) = Real(-1);
    const Real infinite = scalar_traits<Real>::largest() * Real(2);
    for (const Real& bad : {Real(-e), Real(Real(1) / Real(4)), infinite, Real(infinite - infinite)}) {
        model.view.invariance = bad;
        rejects([&] { (void)model.run(); }, ErrorKind::invalid_input, "");
    }
    for (const Real& good : {Real(0), Real(Real(1) / Real(8))}) {
        model.view.invariance = good;
        (void)model.run();
    }
    // The retained transform keeps its gate a_2 = 64 e: its metric is one.
    model.transform(0, 0) = Real(1) + Real(28) * e;
    (void)model.run();
    model.transform(0, 0) = Real(1) + Real(40) * e;
    rejects([&] { (void)model.run(); }, ErrorKind::invalid_input, "");
}

// Starting orbitals. That a copy lies in its species keeps the gate a_2n, whatever the
// invariance limit; the coordinates of weak orbitals need the accurate S C.
template <class Real> void restart_species() {
    const Real e = scalar_traits<Real>::epsilon();
    const std::array<OrbitalLabel, 1> first{{{0, 0, 0}}};
    const auto start = [&](Matrix<Real> c) {
        ScfGuess<Real> guess{std::move(c)};
        guess.labels[0].assign(first.begin(), first.end());
        return guess;
    };
    {
        // The only action is the identity, so that no commutator sees the fault of 96 or 512 e.
        // a_4 = 128 e.
        Framed<Real> model(2, 2, {{1, 1, 0, false}, {1, 1, 1, false}});
        model.s = model.transform.clone();
        model.x = model.transform.clone();
        model.h(0, 0) = Real(-1);
        model.view.invariance = Real(1024) * e;
        const auto run = [&](int spacings) {
            (void)model.run([&] {
                Matrix<Real> c(2, 1);
                c(0, 0) = Real(1);
                c(1, 0) = Real(spacings) * e;
                return start(std::move(c));
            });
        };
        run(96);
        rejects([&] { run(512); }, ErrorKind::invalid_input, "method.guess");
        // The commutator of the same start with an action takes the wider limit: 512 e again,
        // planted in the action.
        model.actions[0](1, 1) = Real(-1);
        model.actions[0](1, 0) = Real(512) * e;
        run(0);
        model.actions[0](1, 0) = Real(2048) * e;
        rejects([&] { run(0); }, ErrorKind::invalid_input, "method.guess");
    }
    // Two weak pairs with the overlap of the fixture. The start is (20 p + 21 q) / 29 of their odd
    // vectors p and q, the other species holds (-21 p + 20 q) / 29. The coordinate of the start
    // there is zero to rounding; the gate a_8 is 256 e. With S C as a written loop it is 3914,
    // 9786, 5871, 5871 and 9786 e in binary32, binary64, binary128, MPFR(256) and MPFR(512).
    const mahoqc::test::WeakOrbital<Real> weak;
    const Real cosine = Real(20) / Real(29), sine = Real(21) / Real(29);
    {
        Framed<Real> model(4, 4, {{1, 1, 0, false}, {1, 3, 1, false}});
        const Real a = weak.vectors(0, 0), b = weak.vectors(0, 1);
        for (Index i = 0; i < 4; ++i) {
            const Index pair = i / 2;
            const Real sign(i % 2 == 0 ? 1 : -1);
            model.s(i, i) = Real(1);
            model.s(i, pair * 2 + 1 - i % 2) = weak.overlap(0, 1);
            model.x(i, 0) = sign * (a * (pair == 0 ? cosine : sine));
            model.x(i, 1) = sign * (a * (pair == 0 ? Real(-sine) : cosine));
            model.x(i, 2 + pair) = b;
        }
        for (Index i = 0; i < 4; ++i) {
            for (Index j = 0; j < 4; ++j) {
                model.h(i, j) = -(weak.d * model.x(i, 0)) * (weak.d * model.x(j, 0)); // -S x x^T S
            }
        }
        for (Index i = 1; i < 4; ++i) { model.actions[0](i, i) = Real(-1); }
        model.view.invariance = linalg::invariance_limit<Real>(weak.spectrum, 2).value();
        Matrix<Real> c(4, 1), transposed_x(4, 4);
        for (Index i = 0; i < 4; ++i) {
            c(i, 0) = model.x(i, 0);
            for (Index j = 0; j < 4; ++j) { transposed_x(j, i) = model.x(i, j); }
        }
        (void)model.run([&] { return start(c.clone()); });
        const auto image = mahoqc::test::written_product<Real>(model.s, c);
        const auto plain = mahoqc::test::written_product<Real>(transposed_x, image);
        check(math::abs(plain(1, 0)) > Real(Real(3000) * e),
              "The written product shows no loss: the test is empty");
    }
}

// ScfProblem::two_electron against the array with the same integrals, and its contract
// (docs/design/scf.md, "Two-electron function").
template <class Real> void two_electron_function() {
    const Real e = scalar_traits<Real>::epsilon();
    const Index k = 5;
    const auto at = [](Index i, Index j, Index l, Index m) -> std::size_t {
        return static_cast<std::size_t>(i + k * (j + k * (l + k * m)));
    };
    // (ij|lm) = sum_q b_q(i,j) b_q(l,m) is a positive form; the overlap is not the unit matrix.
    Matrix<Real> s(k, k), t(k, k), v(k, k);
    std::array<Matrix<Real>, 3> b{Matrix<Real>(k, k), Matrix<Real>(k, k), Matrix<Real>(k, k)};
    for (Index j = 0; j < k; ++j)
        for (Index i = 0; i < k; ++i) {
            const int distance = static_cast<int>(i > j ? i - j : j - i), sum = static_cast<int>(i + j);
            s(i, j) = i == j ? Real(1) : Real(Real(1) / Real(7 * distance + 1));
            t(i, j) = Real(1) / Real(3 * distance + 2);
            v(i, j) = (i == j ? Real(sum - 9) : Real(0)) - Real(1) / Real(distance + 3);
            b[0](i, j) = Real(1) / Real(5 * distance + 1);
            b[1](i, j) = Real(sum % 3 - 1) / Real(6);
            b[2](i, j) = Real((sum * sum) % 5 - 2) / Real(11);
        }
    std::vector<Real> eri(static_cast<std::size_t>(k * k * k * k), Real(0));
    for (Index m = 0; m < k; ++m)
        for (Index l = 0; l < k; ++l)
            for (Index j = 0; j < k; ++j)
                for (Index i = 0; i < k; ++i)
                    for (const auto& q : b)
                        eri[at(i, j, l, m)] += Real(q(i < j ? i : j, i < j ? j : i) * q(l < m ? l : m, l < m ? m : l));
    for (Index m = 0; m < k; ++m) // the sums of products are equal under the exchange of pairs already
        for (Index l = 0; l < k; ++l) check(eri[at(0, 1, l, m)] == eri[at(l, m, 1, 0)], "Model integrals");
    using View = linalg::ConstMatrixView<Real>;
    struct Seen {
        int calls = 0;
        bool same = true, beta_zero = true, sized = true;
    } seen;
    const auto contract = [&](View alpha, View beta) {
        ++seen.calls;
        seen.sized = seen.sized && alpha.rows() == k && alpha.columns() == k && beta.rows() == k &&
                     beta.columns() == k;
        TwoElectronPart<Real> g{Matrix<Real>(k, k), Matrix<Real>(k, k)};
        for (Index j = 0; j < k; ++j)
            for (Index i = j; i < k; ++i) {
                Real direct(0), exchange_a(0), exchange_b(0);
                for (Index m = 0; m < k; ++m)
                    for (Index l = 0; l < k; ++l) {
                        direct += Real(alpha(l, m) + beta(l, m)) * eri[at(i, j, l, m)];
                        exchange_a += alpha(l, m) * eri[at(i, l, j, m)];
                        exchange_b += beta(l, m) * eri[at(i, l, j, m)];
                    }
                g.alpha(i, j) = g.alpha(j, i) = direct - exchange_a;
                g.beta(i, j) = g.beta(j, i) = direct - exchange_b;
                seen.same = seen.same && alpha(i, j) == beta(i, j);
                seen.beta_zero = seen.beta_zero && beta(i, j) == Real(0);
            }
        return g;
    };
    auto options = default_options<Real>();
    const Real repulsion = Real(17) / Real(3);
    // The same steps with other sums. Energies are near 30 hartree and are sums of 50 products.
    const Real limit = Real(1024) * e;
    const auto compare = [&](Method method, Index n_alpha, Index n_beta) {
        options.method = method;
        const ScfProblem<Real> array{s, t, v, eri, {k, k, k, k}, n_alpha, n_beta, repulsion};
        ScfProblem<Real> given{s, t, v, {}, {}, n_alpha, n_beta, repulsion, contract};
        seen = {};
        const auto old = solve(array, options), now = solve(given, options);
        check(old.history.size() > 4, "The model converges too fast to be a test");
        check(seen.calls == static_cast<int>(now.history.size()) && seen.sized, "One call for each step");
        check(seen.same == (method == Method::rhf), "RHF passes half the density twice");
        check(seen.beta_zero == (n_beta == 0), "A zero matrix without beta electrons");
        // The first determinant is the same for both; no convergence enters.
        close(now.history.front().total_energy, old.history.front().total_energy, limit);
        close(now.history.front().max_residual, old.history.front().max_residual, limit);
        // At convergence the error of the density is of the size of the threshold.
        const Real loose = limit + Real(16) * options.orbital_gradient;
        close(now.total, old.total, limit);
        close(now.one_electron, old.one_electron, loose);
        close(now.two_electron, old.two_electron, loose);
        close(Real(now.one_electron + now.two_electron + repulsion), now.total, limit);
        check(now.nuclear_repulsion == repulsion && now.unrestricted.has_value() == (method == Method::uhf),
              "Members of the result");
        const auto matrices = [&](const Matrix<Real>& x, const Matrix<Real>& y) {
            for (Index j = 0; j < k; ++j)
                for (Index i = 0; i < k; ++i) close(x(i, j), y(i, j), loose);
        };
        matrices(now.density, old.density);
        for (Index i = 0; i < k; ++i) close(now.orbital_energies(i), old.orbital_energies(i), loose);
        if (method == Method::uhf) {
            matrices(now.unrestricted->density_alpha, old.unrestricted->density_alpha);
            matrices(now.unrestricted->density_beta, old.unrestricted->density_beta);
            for (Index i = 0; i < k; ++i)
                close(now.unrestricted->orbital_energies_beta(i), old.unrestricted->orbital_energies_beta(i), loose);
            close(now.unrestricted->spin_squared, old.unrestricted->spin_squared, loose);
        }
    };
    compare(Method::rhf, 2, 2);
    compare(Method::uhf, 3, 1);
    compare(Method::uhf, 2, 0);

    // -L + 1 + L with L = 8 / e: a plain sum loses the one.
    TwoAo<Real> data;
    data.t(0, 0) = -Real(4) / e;
    data.eri[0] = Real(1);
    options.method = Method::rhf;
    auto plain = data.problem();
    plain.nuclear_repulsion = Real(8) / e;
    ScfProblem<Real> exact = plain;
    exact.eri = {};
    exact.eri_shape = {};
    exact.two_electron = [&](View alpha, View beta) {
        return two_electron_part<Real>(data.problem(), Method::rhf, alpha, beta, false);
    };
    check(solve(plain, options).total == Real(0), "The plain sum loses nothing: the test is empty");
    check(solve(exact, options).total == Real(1), "The energy of the function path is not compensated");

    // Refusals. Each has one fault.
    const ScfProblem<Real> good{s, t, v, {}, {}, 2, 2, repulsion, contract};
    const auto refused = [&](const ScfProblem<Real>& p) {
        rejects([&] { (void)solve(p, options); }, ErrorKind::invalid_input, "");
    };
    (void)solve(good, options);
    auto bad = good;
    bad.eri = eri;
    bad.eri_shape = {k, k, k, k};
    refused(bad);
    bad = good;
    bad.eri = eri;
    refused(bad);
    bad = good;
    bad.eri_shape = {k, k, k, k};
    refused(bad);
    bad = good;
    bad.two_electron = nullptr; // neither
    refused(bad);
    bad = good;
    bad.n_beta = 1; // the other checks stay
    refused(bad);
    const Matrix<Real> narrow(k, k - 1);
    bad = good;
    bad.kinetic = narrow;
    refused(bad);
    options.method = Method::rohf;
    refused(good);
    const Matrix<Real> zero(k, k);
    for (const Method method : {Method::rhf, Method::uhf}) {
        options.method = method;
        rejects([&] { (void)spin_fock<Real>(good, method, zero, zero, false); }, ErrorKind::invalid_input, "");
        rejects([&] { (void)two_electron_part<Real>(good, method, zero, zero, false); },
                ErrorKind::invalid_input, "");
        // A fault in either matrix, in the first call and in a later one.
        const Real infinite = scalar_traits<Real>::largest() * Real(2);
        const std::array<std::function<void(Matrix<Real>&)>, 6> faults{
            [&](Matrix<Real>& g) { g = Matrix<Real>(k, k - 1); },
            [&](Matrix<Real>& g) { g = Matrix<Real>(k + 1, k); },
            [&](Matrix<Real>& g) { g = Matrix<Real>(); },
            [&](Matrix<Real>& g) { g(1, 3) = g(1, 3) * (Real(1) + Real(4) * e); },
            [&](Matrix<Real>& g) { g(4, 2) = g(2, 4) = infinite; },
            [&](Matrix<Real>& g) { g(2, 2) = infinite - infinite; }};
        for (const auto& fault : faults)
            for (const bool beta : {false, true})
                for (const int call : {1, 3}) {
                    int calls = 0;
                    bad = good;
                    bad.two_electron = [&](View x, View y) {
                        auto g = contract(x, y);
                        if (++calls == call) { fault(beta ? g.beta : g.alpha); }
                        return g;
                    };
                    refused(bad);
                    check(calls == call, "The fault was not refused at once");
                }
        // An error of the function itself is passed on as it is.
        for (const ErrorKind kind : {ErrorKind::internal_error, ErrorKind::numerical_failure}) {
            int calls = 0;
            bad = good;
            bad.two_electron = [&](View x, View y) {
                if (++calls == 2) { throw Error(kind, "of the caller", "there"); }
                return contract(x, y);
            };
            try {
                (void)solve(bad, options);
                check(false, "An error of the function was lost");
            } catch (const Error& error) {
                check(error.kind() == kind && error.location() == "there" &&
                          std::string_view(error.what()) == "of the caller", "An error of the function was changed");
            }
        }
    }
    // Only a run with valid matrices ends without convergence.
    options.max_iterations = 2;
    rejects([&] { (void)solve(good, options); }, ErrorKind::not_converged, "");
}

template <class Real> void run() {
    corrected_vectors<Real>();
    correction_stage<Real>();
    final_metric<Real>();
    invariance_limits<Real>();
    restart_species<Real>();
    class_rotation<Real>();
    symmetry_models<Real>();
    orthogonalization_and_energy<Real>();
    final_class_diagonalization<Real>();
    diis<Real>();
    history_limit<Real>();
    limit_in_a_run<Real>();
    common_scale<Real>();
    cutoff_model<Real>();
    unrestricted<Real>();
    restricted_open<Real>();
    spin_fock_and_dropped<Real>();
    two_electron_alone<Real>();
    two_electron_function<Real>();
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
