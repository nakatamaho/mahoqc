// Tests of linalg/symmetric_solver.hpp: MNR-EQ-001 to MNR-EQ-005 and the cut, the table of
// outcomes and the observations of docs/design/linear-algebra.md, "Linear solver for symmetric
// systems". The plan is in docs/verification/mp2-gradients.md, "Tests of the solver".
//
// The steps are compared with exact ones (tools/reference/symmetric-solver-test-values.py),
// whose file is the argument. Everything else is worked out by hand: a tridiagonal matrix with
// y = e_1 and M = 1 has itself as Lanczos matrix, so that alpha, beta and the rotations can be
// chosen, and a product with a planted error sets a recomputed residual.
#include "test_support.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/linalg/detail/solver_outcome.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/symmetric_solver.hpp"

#include <algorithm>
#include <fstream>
#include <functional>
#include <initializer_list>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::linalg::ConstVectorView;
using mahoqc::linalg::Matrix;
using mahoqc::linalg::SolverOutcome;
using mahoqc::linalg::SymmetricSolution;
using mahoqc::linalg::Vector;
using mahoqc::linalg::VectorView;
namespace linalg = mahoqc::linalg;
namespace math = mahoqc::math;

template <RealScalar Real> Real epsilon() { return scalar_traits<Real>::epsilon(); }

template <RealScalar Real> Vector<Real> vector(std::initializer_list<Real> values) {
    Vector<Real> result(static_cast<Index>(values.size()));
    Index i = 0;
    for (const Real& x : values) {
        result(i++) = x;
    }
    return result;
}

template <RealScalar Real> Matrix<Real> diagonal(std::initializer_list<Real> values) {
    Matrix<Real> result(static_cast<Index>(values.size()), static_cast<Index>(values.size()));
    Index i = 0;
    for (const Real& x : values) {
        result(i, i) = x;
        ++i;
    }
    return result;
}

// Symmetric tridiagonal: `on` the diagonal and `beside` it.
template <RealScalar Real>
Matrix<Real> tridiagonal(std::initializer_list<Real> on, std::initializer_list<Real> beside) {
    Matrix<Real> result = diagonal<Real>(on);
    Index i = 0;
    for (const Real& x : beside) {
        result(i, i + 1) = result(i + 1, i) = x;
        ++i;
    }
    return result;
}

template <RealScalar Real> Real largest(const Vector<Real>& v) {
    Real value(0);
    for (Index i = 0; i < v.size(); ++i) {
        value = math::max(value, Real(math::abs(v(i))));
    }
    return value;
}

// a is symmetric.
template <RealScalar Real>
void product(const Matrix<Real>& a, ConstVectorView<Real> v, VectorView<Real> image) {
    // By pointers, as the index checks of every element cost most of the time with sanitizers.
    const Index n = a.rows();
    for (Index i = 0; i < n; ++i) {
        const Real* column = a.data() + i * a.leading_dimension(); // also row i
        Real sum(0);
        for (Index j = 0; j < n; ++j) {
            sum += column[j] * v.data()[j];
        }
        image(i) = sum;
    }
}

// max |y - A z| in the working type, as the solver forms it.
template <RealScalar Real>
Real residual(const Matrix<Real>& a, const Vector<Real>& z, const Vector<Real>& y) {
    Vector<Real> image(y.size());
    product<Real>(a, z, image);
    for (Index i = 0; i < y.size(); ++i) {
        image(i) = y(i) - image(i);
    }
    return largest(image);
}

template <RealScalar Real> Real largest_row_sum(const Matrix<Real>& a) {
    Real value(0);
    for (Index i = 0; i < a.rows(); ++i) {
        Real sum(0);
        for (Index j = 0; j < a.columns(); ++j) {
            sum += math::abs(a(i, j));
        }
        value = math::max(value, sum);
    }
    return value;
}

template <RealScalar Real> using Options = linalg::SymmetricSolverOptions<Real>;

template <RealScalar Real>
Options<Real> options(const Real& threshold, Index steps, const Real& resolution = Real(0)) {
    Options<Real> result;
    result.threshold = threshold;
    result.max_iterations = steps;
    result.resolution = resolution;
    return result;
}

// A system with a record of its products. `faults` change the image of the product of this
// number, counted from one, Lanczos steps and residual checks together; `inner_faults` that of
// an application of M^-1.
template <RealScalar Real> struct Bench {
    using Fault = std::function<void(VectorView<Real>)>;
    Matrix<Real> a;
    std::optional<Matrix<Real>> inverse;
    std::map<Index, Fault> faults, inner_faults;
    std::vector<Vector<Real>> arguments; // of the products
    Index applications = 0;              // of M^-1

    // An element of the argument of a product, counted from one. Without this product a check
    // fails, and the NaN that is returned equals nothing.
    Real argument(Index call, Index element) const {
        const bool made = call >= 1 && call <= static_cast<Index>(arguments.size());
        MAHOQC_CHECK(made);
        const Real inf = math::adjacent(scalar_traits<Real>::largest(), true);
        return made ? arguments[static_cast<std::size_t>(call - 1)](element) : Real(inf - inf);
    }

    SymmetricSolution<Real> solve(const Vector<Real>& y, const Options<Real>& o) {
        arguments.clear();
        applications = 0;
        linalg::SymmetricSystem<Real> system;
        system.apply = [this, &o](ConstVectorView<Real> v, VectorView<Real> image) {
            // At least one step and one residual check for each cycle; more is a run without end.
            if (static_cast<Index>(arguments.size()) >= 2 * o.max_iterations) {
                throw std::runtime_error("more products than the limit of steps allows");
            }
            Vector<Real> copy(v.size());
            for (Index i = 0; i < v.size(); ++i) {
                copy(i) = v(i);
            }
            arguments.push_back(std::move(copy));
            product<Real>(a, v, image);
            const auto fault = faults.find(static_cast<Index>(arguments.size()));
            if (fault != faults.end()) {
                fault->second(image);
            }
        };
        if (inverse || !inner_faults.empty()) {
            system.precondition = [this](ConstVectorView<Real> v, VectorView<Real> image) {
                ++applications;
                for (Index i = 0; i < v.size(); ++i) {
                    image(i) = v(i);
                }
                if (inverse) {
                    product<Real>(*inverse, v, image);
                }
                const auto fault = inner_faults.find(applications);
                if (fault != inner_faults.end()) {
                    fault->second(image);
                }
            };
        }
        SymmetricSolution<Real> result = linalg::solve_symmetric<Real>(system, y, o);
        MAHOQC_CHECK(result.iterations + result.residual_checks ==
                     static_cast<Index>(arguments.size()));
        MAHOQC_CHECK(result.iterations <= o.max_iterations && result.solution.size() == y.size());
        if (result.outcome != SolverOutcome::invalid_arithmetic) {
            MAHOQC_CHECK(result.cycles == result.residual_checks);
            MAHOQC_CHECK(result.largest_element == largest(result.solution));
            MAHOQC_CHECK((result.outcome == SolverOutcome::solved) ==
                         (result.residual <= o.threshold));
            if (faults.empty()) {
                MAHOQC_CHECK(result.residual == residual(a, result.solution, y));
            }
        }
        return result;
    }
};

template <RealScalar Real> Bench<Real> bench(Matrix<Real> a) {
    Bench<Real> result;
    result.a = std::move(a);
    return result;
}

template <RealScalar Real> bool same(const Vector<Real>& u, const Vector<Real>& v) {
    bool equal = u.size() == v.size();
    for (Index i = 0; equal && i < u.size(); ++i) {
        equal = u(i) == v(i);
    }
    return equal;
}

template <RealScalar Real> Real infinite() {
    return math::adjacent(scalar_traits<Real>::largest(), true);
}

// ---- Steps ------------------------------------------------------------------------------

template <RealScalar Real> struct Case {
    std::string name, kind;
    Index steps = 0;
    Real condition; // of A times that of M
    Bench<Real> bench;
    Vector<Real> y;
    std::vector<Vector<Real>> z;
};

template <RealScalar Real> std::vector<Case<Real>> read_cases(const std::string& path) {
    std::ifstream file(path);
    if (!file) {
        throw std::runtime_error("cannot read " + path);
    }
    std::vector<Case<Real>> cases;
    std::string line;
    Index n = 0;
    while (std::getline(file, line)) {
        std::istringstream words(line);
        std::string word;
        words >> word;
        const auto number = [&]() -> Real {
            if (!(words >> word)) {
                throw std::runtime_error("a short line in " + path);
            }
            return mahoqc::parse_decimal<Real>(word);
        };
        const auto numbers = [&] {
            Vector<Real> v(n);
            for (Index i = 0; i < n; ++i) {
                v(i) = number();
            }
            return v;
        };
        const auto triangle = [&] {
            Matrix<Real> m(n, n);
            for (Index i = 0; i < n; ++i) {
                for (Index j = 0; j <= i; ++j) {
                    m(i, j) = m(j, i) = number();
                }
            }
            return m;
        };
        if (word == "system") {
            Case<Real> c;
            words >> c.name >> n >> c.kind >> c.steps;
            c.condition = number();
            c.condition *= number();
            cases.push_back(std::move(c));
        } else if (word == "a") {
            cases.back().bench.a = triangle();
        } else if (word == "m") {
            cases.back().bench.inverse = triangle();
        } else if (word == "y") {
            cases.back().y = numbers();
        } else if (word == "z") {
            Index k = 0;
            words >> k;
            cases.back().z.push_back(numbers());
            if (k != static_cast<Index>(cases.back().z.size())) {
                throw std::runtime_error("steps out of order in " + path);
            }
        } else if (word != "#") {
            throw std::runtime_error("unknown word in " + path + ": " + word);
        }
    }
    if (cases.empty()) {
        throw std::runtime_error("no system in " + path);
    }
    return cases;
}

// 64 n k e cond(A) cond(M) max |z_k|, or with the largest element of the solution if z_k = 0.
template <RealScalar Real> Real step_budget(const Case<Real>& c, Index k) {
    const Vector<Real>& z = c.z[static_cast<std::size_t>(k - 1)];
    const Real size = largest(z) == Real(0) ? largest(c.z.back()) : largest(z);
    return Real(64) * math::from_integer<Real>(c.y.size() * k) * epsilon<Real>() * c.condition *
           size;
}

// The residual that a correct solution can be asked for: the rounding of the product A z.
template <RealScalar Real> Real reachable(const Case<Real>& c, const Real& size) {
    return Real(64) * math::from_integer<Real>(c.y.size()) * epsilon<Real>() *
           (largest_row_sum(c.bench.a) * size + largest(c.y));
}

// The error of a solution whose recomputed residual is at most this threshold, by
// max |dz| <= |r|_2 / lambda_min with |r|_2 <= n max |r|, lambda_min = lambda_max / cond(A) and
// lambda_max >= max |a_ij|; the factor 2 is for the rounding of the residual.
template <RealScalar Real> Real solution_bound(const Case<Real>& c, const Real& threshold) {
    Real element(0);
    for (Index j = 0; j < c.y.size(); ++j) {
        for (Index i = 0; i < c.y.size(); ++i) {
            element = math::max(element, Real(math::abs(c.bench.a(i, j))));
        }
    }
    return Real(2) * math::from_integer<Real>(c.y.size()) * threshold * c.condition / element;
}

// The steps that are held to the budget: all, except the steps 17 to 24 of two named systems in the
// types that miss it there. The Lanczos vectors lose their orthogonality, as those of every
// recursion of three terms: docs/verification/linalg.md, "Budget of the late steps". The miss is
// printed. The owner accepted this exception on 2026-12-27. A new system has none.
template <RealScalar Real> Index steps_with_budget(const Case<Real>& c) {
    const bool named = c.name == "positive-24-weighted" || c.name == "indefinite-24-weighted";
    return named && !std::is_same_v<Real, mahoqc::Binary32> ? Index(16) : c.steps;
}

// The control for the late steps, under the same budget: systems with the Lanczos vectors
// q_k = d_k e_k, d_k a power of two. They are exact in every type, so that no orthogonality is lost
// and only the rotations and the updates round. In the first system each update of the steps 17 to
// 24 is larger than the budget, also in binary32, so that a missing one is found.
template <RealScalar Real> void test_exact_vectors(Case<Real>& c, bool weighted) {
    const Index n = c.y.size();
    MAHOQC_CHECK(n == 24 && c.steps == n && c.bench.inverse.has_value() == weighted);
    const SymmetricSolution<Real> found =
        c.bench.solve(c.y, options<Real>(scalar_traits<Real>::smallest_normal(), n));
    MAHOQC_CHECK(found.iterations == n && found.cycles == 1);
    for (Index k = 1; k <= n; ++k) {
        const Real size = weighted ? math::sqrt((*c.bench.inverse)(k - 1, k - 1)) : Real(1);
        for (Index i = 0; i < n; ++i) {
            MAHOQC_CHECK(c.bench.argument(k, i) == (i == k - 1 ? size : Real(0)));
        }
        if (k > 16 && !weighted) {
            Real update(0);
            for (Index i = 0; i < n; ++i) {
                const Real change = c.z[static_cast<std::size_t>(k - 1)](i) -
                                    c.z[static_cast<std::size_t>(k - 2)](i);
                update = math::max(update, Real(math::abs(change)));
            }
            MAHOQC_CHECK(update > step_budget(c, k));
        }
    }
}

// Every step against the least-squares solution, for regular systems. The last vector of a run
// that may make k steps is z_k, as the threshold is not reached before.
template <RealScalar Real> void test_steps(std::vector<Case<Real>>& cases) {
    Real worst(0), late(0);
    std::string where;
    Index regular = 0, singular = 0, unsolvable = 0, zero = 0, controls = 0, open = 0;
    for (Case<Real>& c : cases) {
        if (c.kind != "regular") {
            continue;
        }
        ++regular;
        MAHOQC_CHECK(c.steps == static_cast<Index>(c.z.size()) && c.steps > 0);
        open += steps_with_budget(c) < c.steps ? 1 : 0;
        if (c.name == "exact-vectors-24" || c.name == "exact-vectors-24-weighted") {
            ++controls;
            test_exact_vectors(c, c.name == "exact-vectors-24-weighted");
        }
        for (Index k = 1; k <= c.steps; ++k) {
            const SymmetricSolution<Real> found =
                c.bench.solve(c.y, options<Real>(scalar_traits<Real>::smallest_normal(), k));
            const Vector<Real>& z = c.z[static_cast<std::size_t>(k - 1)];
            zero += largest(z) == Real(0) ? 1 : 0;
            MAHOQC_CHECK(found.iterations == k && found.cycles == 1);
            MAHOQC_CHECK(found.outcome == SolverOutcome::not_converged ||
                         (found.outcome == SolverOutcome::solved && k == c.steps));
            const Real budget = step_budget(c, k);
            for (Index i = 0; i < c.y.size(); ++i) {
                const Real share = math::abs(Real(found.solution(i) - z(i))) / budget;
                if (k > steps_with_budget(c)) {
                    late = math::max(late, share);
                    continue;
                }
                MAHOQC_CHECK(share <= Real(1));
                if (share > worst) {
                    worst = share;
                    where = c.name + ", step " + std::to_string(k);
                }
            }
        }
    }
    MAHOQC_CHECK(zero > 0); // a step that is exactly zero is among them
    MAHOQC_CHECK(controls == 2 && open == (std::is_same_v<Real, mahoqc::Binary32> ? 0 : 2));
    std::cerr << "steps, " << mahoqc::test::state().type_name << ": largest share "
              << mahoqc::format_decimal(worst) << " in " << where;
    if (open > 0) {
        std::cerr << "; without a check, late steps of two systems "
                  << mahoqc::format_decimal(late);
    }
    std::cerr << "\n";

    // To the end, regular and singular. The loss of orthogonality can cost further steps.
    for (Case<Real>& c : cases) {
        singular += c.kind == "singular" ? 1 : 0;
        if (c.kind == "unsolvable") {
            ++unsolvable;
            // The last step is left out: the end is a least-squares solution, no progress.
            const SymmetricSolution<Real> found =
                c.bench.solve(c.y, options<Real>(Real(8) * epsilon<Real>(), 50));
            MAHOQC_CHECK(found.outcome == SolverOutcome::no_progress);
            MAHOQC_CHECK(found.cycles == 1 && found.iterations == c.steps + 1);
            // A M^-1 r = 0.
            Vector<Real> r(c.y.size()), inner(c.y.size()), image(c.y.size());
            product<Real>(c.bench.a, found.solution, r);
            for (Index i = 0; i < r.size(); ++i) {
                r(i) = c.y(i) - r(i);
            }
            product<Real>(*c.bench.inverse, r, inner);
            product<Real>(c.bench.a, inner, image);
            MAHOQC_CHECK(largest(image) <= Real(Real(1024) * epsilon<Real>()));
            continue;
        }
        const Vector<Real>& y = c.y;
        // The size of the solution: exact, or that of a first run.
        const Real size =
            c.kind == "regular"
                ? largest(c.z.back())
                : c.bench.solve(y, options<Real>(scalar_traits<Real>::smallest_normal(), c.steps))
                      .largest_element;
        const Real threshold = reachable(c, size);
        const SymmetricSolution<Real> found = c.bench.solve(y, options<Real>(threshold, 200));
        MAHOQC_CHECK(found.outcome == SolverOutcome::solved && found.cycles == 1);
        MAHOQC_CHECK(found.iterations <= 2 * c.steps && found.residual <= threshold);
        for (Index i = 0; c.kind == "regular" && i < y.size(); ++i) {
            MAHOQC_CHECK(math::abs(Real(found.solution(i) - c.z.back()(i))) <=
                         solution_bound(c, threshold));
        }
        MAHOQC_CHECK(found.near_singular == false); // the null space is not visited
    }
    MAHOQC_CHECK(regular > 0 && singular > 0 && unsolvable > 0);
}

// ---- Outcomes ---------------------------------------------------------------------------

void test_outcome_table() {
    struct Row {
        bool small, at_limit, slow;
        std::optional<SolverOutcome> expected;
    };
    const Row rows[] = {
        {true, true, true, SolverOutcome::solved},
        {true, true, false, SolverOutcome::solved},
        {true, false, true, SolverOutcome::solved},
        {true, false, false, SolverOutcome::solved},
        {false, true, true, SolverOutcome::not_converged},
        {false, true, false, SolverOutcome::not_converged},
        {false, false, true, SolverOutcome::no_progress},
        {false, false, false, std::nullopt},
    };
    for (const Row& row : rows) {
        const auto outcome = [&](bool valid) {
            return linalg::detail::solver_outcome(valid, row.small, row.at_limit, row.slow);
        };
        MAHOQC_CHECK(outcome(true) == row.expected);
        MAHOQC_CHECK(outcome(false) == SolverOutcome::invalid_arithmetic);
    }
}

// Row 3 without a rounded half, at both ends of the range and next to one half.
template <RealScalar Real> void test_more_than_half() {
    const Real zero(0), one(1), half = one / Real(2), least = math::adjacent(zero, true);
    const Real big = scalar_traits<Real>::largest(), middle = big / Real(2);
    const Real four = Real(4) * least, next = math::adjacent(one, true);
    // Rounded to two times the smallest number, except with MPFR, which has numbers between the
    // two.
    const Real between = Real(Real(7) / Real(4)) * least;
    struct Row {
        Real s, before;
        bool expected;
    };
    const Row rows[] = {
        {four, Real(Real(7) * least), true},
        {Real(Real(3) * least), Real(Real(7) * least), false},
        {four, Real(Real(8) * least), false},
        {math::adjacent(four, true), Real(Real(8) * least), true},
        {Real(Real(2) * least), Real(Real(3) * least), true},
        {least, between, between < Real(Real(2) * least)},
        {half, one, false},
        {math::adjacent(half, true), one, true},
        {math::adjacent(half, true), next, false}, // exactly one half
        {math::adjacent(math::adjacent(half, true), true), next, true},
        {middle, big, false},
        {math::adjacent(middle, true), big, true},
        {big, big, true},
        {big, least, true},
        {least, big, false},
        // Not met in a run: row 1 decides for s = 0 and ends before a residual zero is kept.
        {zero, zero, false},
        {least, zero, true},
        {big, infinite<Real>(), false},
    };
    for (const Row& row : rows) {
        MAHOQC_CHECK(linalg::detail::more_than_half<Real>(row.s, row.before) == row.expected);
    }
    // 11 z = 7 t with the smallest number t: z = t, and 4 t are left, more than half. Half of 7 t
    // would be rounded to 4 t, except with MPFR.
    Bench<Real> b = bench<Real>(diagonal<Real>({Real(11)}));
    const SymmetricSolution<Real> more =
        b.solve(vector<Real>({Real(Real(7) * least)}), options<Real>(least, 2));
    MAHOQC_CHECK(more.outcome == SolverOutcome::no_progress && more.cycles == 1);
    MAHOQC_CHECK(more.iterations == 1 && more.residual == four && more.solution(0) == least);
    // 11 z = 8 t: 3 t are left, less than half, and the second cycle changes nothing.
    const SymmetricSolution<Real> less =
        b.solve(vector<Real>({Real(Real(8) * least)}), options<Real>(least, 5));
    MAHOQC_CHECK(less.outcome == SolverOutcome::no_progress && less.cycles == 2);
    MAHOQC_CHECK(less.iterations == 2 && less.residual == Real(Real(3) * least));
}

// The same combinations as runs. For n = 1, A = 1, y = 1 one step closes the space with z = 1
// exactly, and the second product, for the residual, returns 1 - s with a chosen s.
template <RealScalar Real> void test_outcomes_in_runs() {
    const Real one(1), half = one / Real(2), above = half + epsilon<Real>();
    const auto run = [&](const Real& s, const Real& threshold,
                         Index steps) -> SymmetricSolution<Real> {
        Bench<Real> b = bench<Real>(diagonal<Real>({one}));
        b.faults[2] = [&](VectorView<Real> image) { image(0) = one - s; };
        return b.solve(vector<Real>({one}), options<Real>(threshold, steps));
    };
    const Real tenth = one / Real(10), quarter = one / Real(4), most = Real(3) / Real(4);
    const auto ends = [](const SymmetricSolution<Real>& r, SolverOutcome outcome) {
        return r.outcome == outcome && r.cycles == 1 && r.iterations == 1 &&
               r.residual_checks == 1 && r.solution(0) == Real(1);
    };
    // Small residual at the limit and before it, with and without progress.
    for (const Index steps : {Index(1), Index(5)}) {
        MAHOQC_CHECK(ends(run(most, most, steps), SolverOutcome::solved)); // equality
        MAHOQC_CHECK(ends(run(quarter, half, steps), SolverOutcome::solved));
    }
    // At the limit, closed space: progress or not is of no influence.
    MAHOQC_CHECK(ends(run(most, tenth, 1), SolverOutcome::not_converged));
    MAHOQC_CHECK(ends(run(quarter, tenth, 1), SolverOutcome::not_converged));
    // Just above the threshold is above it, just above one half is no progress.
    MAHOQC_CHECK(ends(run(most, math::adjacent(most, false), 5), SolverOutcome::no_progress));
    MAHOQC_CHECK(ends(run(above, tenth, 5), SolverOutcome::no_progress));
    // Equality goes on. The second cycle starts from z = 1 with r = 1/2 without a product, adds
    // 1/2, and the honest residual -1/2 is no progress.
    const SymmetricSolution<Real> equal = run(half, tenth, 5);
    MAHOQC_CHECK(equal.outcome == SolverOutcome::no_progress && equal.cycles == 2);
    MAHOQC_CHECK(equal.iterations == 2 && equal.solution(0) == Real(Real(3) / Real(2)));
    // The comparison is with the cycle before, not with the start.
    const SymmetricSolution<Real> later = run(quarter, one / Real(16), 5);
    MAHOQC_CHECK(later.outcome == SolverOutcome::no_progress && later.cycles == 2);
    MAHOQC_CHECK(later.residual == quarter);
    // The number of steps is that over all cycles.
    const SymmetricSolution<Real> limit = run(half, tenth, 2);
    MAHOQC_CHECK(limit.outcome == SolverOutcome::not_converged && limit.cycles == 2);
    // An infinite residual, at the limit and before it, with two thresholds. It is neither small
    // nor progress; row 0 in front of all eight combinations is in test_outcome_table.
    for (const Index steps : {Index(1), Index(5)}) {
        for (const Real& threshold : {tenth, Real(2)}) {
            Bench<Real> b = bench<Real>(diagonal<Real>({one}));
            b.faults[2] = [](VectorView<Real> image) { image(0) = infinite<Real>(); };
            const SymmetricSolution<Real> r =
                b.solve(vector<Real>({Real(4)}), options<Real>(threshold, steps));
            MAHOQC_CHECK(r.outcome == SolverOutcome::invalid_arithmetic);
            MAHOQC_CHECK(r.iterations == 1 && r.residual_checks == 1 && r.cycles == 1);
        }
    }
}

template <RealScalar Real> void test_restart() {
    const Real one(1), tiny = Real(64) * epsilon<Real>();
    // A wrong first product, 2 for 1, closes the space with the estimate zero at z = 1/2. The
    // recomputed residual 1/2 does not accept it, and the second cycle solves the system.
    Bench<Real> b = bench<Real>(diagonal<Real>({one, Real(3)}));
    b.faults[1] = [](VectorView<Real> image) { image(0) = Real(2); };
    const SymmetricSolution<Real> r =
        b.solve(vector<Real>({one, Real(0)}), options<Real>(tiny, 10));
    MAHOQC_CHECK(r.outcome == SolverOutcome::solved && r.solution(0) == one && r.cycles == 2);
    MAHOQC_CHECK(r.iterations == 2 && r.residual_checks == 2 && r.residual == Real(0));

    // An estimate that meets the threshold ends the cycle before the space is closed and is
    // no acceptance: the same fault in a space of dimension two.
    Bench<Real> open = bench<Real>(diagonal<Real>({one, Real(2)}));
    const Vector<Real> y = vector<Real>({one, one});
    const SymmetricSolution<Real> one_step = open.solve(y, options<Real>(tiny, 1));
    MAHOQC_CHECK(one_step.residual > Real(one / Real(4)));
    // alpha = 3/2, beta = 1/2: z_1 = (3/5, 3/5) and the estimate r_1 = (2/5, -1/5), below 5/8.
    const SymmetricSolution<Real> loose = open.solve(y, options<Real>(Real(5) / Real(8), 10));
    MAHOQC_CHECK(loose.outcome == SolverOutcome::solved && loose.iterations == 1);
    open.faults[2] = [](VectorView<Real> image) { image(0) = image(1) = Real(0); };
    const SymmetricSolution<Real> refused = open.solve(y, options<Real>(Real(5) / Real(8), 10));
    MAHOQC_CHECK(refused.outcome == SolverOutcome::no_progress && refused.iterations == 1);

    // After a wrong step in the middle the later cycles find the solution. The step number,
    // the rotations and the cut start again.
    Bench<Real> four =
        bench<Real>(tridiagonal<Real>({Real(4), Real(3), Real(5), Real(-2)}, {one, one, one}));
    const Vector<Real> z = vector<Real>({one, Real(-2), Real(3), Real(1)});
    Vector<Real> side(4);
    product<Real>(four.a, z, side);
    four.faults[2] = [](VectorView<Real> image) { image(1) += Real(1) / Real(1024); };
    const Real threshold = Real(1024) * epsilon<Real>();
    const SymmetricSolution<Real> mended = four.solve(side, options<Real>(threshold, 500));
    MAHOQC_CHECK(mended.outcome == SolverOutcome::solved && mended.cycles > 1);
    for (Index i = 0; i < 4; ++i) {
        MAHOQC_CHECK(math::abs(Real(mended.solution(i) - z(i))) <= threshold);
    }
}

// ---- Ends -------------------------------------------------------------------------------

template <RealScalar Real> void test_ends() {
    const Real one(1), tiny = Real(64) * epsilon<Real>();
    // No unknowns and y = 0: solved without a product.
    for (const Index n : {Index(0), Index(3)}) {
        Bench<Real> b = bench<Real>(Matrix<Real>(n, n));
        const SymmetricSolution<Real> r = b.solve(Vector<Real>(n), options<Real>(tiny, 1));
        MAHOQC_CHECK(r.outcome == SolverOutcome::solved && b.arguments.empty() && r.cycles == 0);
        MAHOQC_CHECK(r.residual == Real(0) && r.largest_element == Real(0));
        MAHOQC_CHECK(!r.negative_curvature && !r.near_singular);
    }
    // A residual that meets the threshold at the start, equality included.
    Bench<Real> start = bench<Real>(diagonal<Real>({one}));
    MAHOQC_CHECK(start.solve(vector<Real>({Real(-3)}), options<Real>(Real(3), 1)).iterations == 0);
    // n = 1 with both signs, and the one application of M^-1.
    for (const int a : {4, -4}) {
        Bench<Real> b = bench<Real>(diagonal<Real>({Real(a)}));
        b.inverse = diagonal<Real>({one / Real(4)});
        const SymmetricSolution<Real> r = b.solve(vector<Real>({Real(-2)}), options<Real>(tiny, 1));
        MAHOQC_CHECK(r.outcome == SolverOutcome::solved &&
                     r.solution(0) == Real(Real(-2) / Real(a)));
        MAHOQC_CHECK(r.negative_curvature == (a < 0) && !r.near_singular && b.applications == 1);
    }
    // A = 0: the only step is counted and left out. The product tells it from an ordinary one.
    Bench<Real> nothing = bench<Real>(Matrix<Real>(2, 2));
    const SymmetricSolution<Real> zero =
        nothing.solve(vector<Real>({one, Real(2)}), options<Real>(tiny, 10));
    MAHOQC_CHECK(zero.outcome == SolverOutcome::no_progress && zero.iterations == 1);
    MAHOQC_CHECK(zero.residual_checks == 1 && zero.largest_element == Real(0));
    MAHOQC_CHECK(zero.residual == Real(2) && zero.near_singular && !zero.negative_curvature);
    MAHOQC_CHECK(nothing.solve(vector<Real>({one, Real(2)}), options<Real>(tiny, 1)).outcome ==
                 SolverOutcome::not_converged);
    // diag(1, 0) z = (1, 1): the second step is left out, (1, 1) stays from the first.
    Bench<Real> half = bench<Real>(diagonal<Real>({one, Real(0)}));
    const SymmetricSolution<Real> left =
        half.solve(vector<Real>({one, one}), options<Real>(tiny, 10));
    MAHOQC_CHECK(left.outcome == SolverOutcome::no_progress && left.iterations == 2);
    MAHOQC_CHECK(left.near_singular && math::abs(Real(left.largest_element - one)) <= tiny);
}

// The estimated residual vector ends a cycle, at the threshold and not above it.
template <RealScalar Real> void test_estimate() {
    const Real one(1), zero(0);
    // alpha_1 = 3, beta_2 = 4: gamma_1 = 5, s = 4/5, and the estimate is s^2, -s c.
    const Real s = Real(4) / Real(5), estimate = s * s;
    const auto ends = [&](const Real& threshold) -> bool {
        Bench<Real> b = bench<Real>(tridiagonal<Real>({Real(3), one}, {Real(4)}));
        static_cast<void>(b.solve(vector<Real>({one, zero}), options<Real>(threshold, 2)));
        return b.argument(2, 1) == zero; // the residual check, no second step
    };
    MAHOQC_CHECK(ends(estimate) && !ends(math::adjacent(estimate, false)));
    // diag(1, 1, 3) with y = (1, 1, 1): r_1 = (6, 6, -4) / 11, of which each sign counts.
    for (const auto& [numerator, steps] : {std::pair{7, 1}, std::pair{5, 2}}) {
        Bench<Real> b = bench<Real>(diagonal<Real>({one, one, Real(3)}));
        const SymmetricSolution<Real> found =
            b.solve(vector<Real>({one, one, one}), options<Real>(Real(numerator) / Real(11), 10));
        MAHOQC_CHECK(found.outcome == SolverOutcome::solved && found.iterations == steps);
    }
}

// What a cycle starts again: the step number of the cut and the matrix T_k.
template <RealScalar Real> void test_new_cycle() {
    const Real one(1), zero(0), half = one / Real(2), e = epsilon<Real>();
    // The first cycle closes with one step in the third direction; the planted residual then is
    // (1/2, 0, 0). beta_2 = 100 e is above the cut 64 e of step 1, though it is the second step.
    Bench<Real> b = bench<Real>(tridiagonal<Real>({one, one, one}, {Real(Real(100) * e), zero}));
    b.faults[2] = [&](VectorView<Real> image) { image(0) = -half; };
    static_cast<void>(b.solve(vector<Real>({zero, zero, one}),
                              options<Real>(scalar_traits<Real>::smallest_normal(), 3)));
    MAHOQC_CHECK(b.argument(3, 0) == one && b.argument(4, 1) != zero);
    // alpha_1 = 4, beta_2 = 3 ends at the estimate (0.36, -0.48); then one step with alpha_1 = 1.
    // The two together would give [4, 3; 3, 1] with a negative eigenvalue, A has none.
    b = bench<Real>(tridiagonal<Real>({Real(4), Real(4), one}, {Real(3), zero}));
    b.faults[2] = [&](VectorView<Real> image) {
        image(0) = one;
        image(1) = zero;
        image(2) = half;
    };
    const SymmetricSolution<Real> r =
        b.solve(vector<Real>({one, zero, zero}), options<Real>(Real(Real(49) / Real(100)), 10));
    MAHOQC_CHECK(r.cycles == 2 && r.iterations == 2 && !r.negative_curvature);
}

// The numerical zero, 64 e k times the largest number of T_k, on both sides. y = e_1 and a
// tridiagonal A: the second product after a closed space is the residual check with the
// argument z, otherwise a step with q_{k+1} = e_{k+1}.
template <RealScalar Real> void test_cut() {
    const Real e = epsilon<Real>(), one(1), smallest = scalar_traits<Real>::smallest_normal();
    const auto closed = [&](Matrix<Real> a, Index k) -> bool {
        Bench<Real> b = bench<Real>(std::move(a));
        Vector<Real> y(b.a.rows());
        y(0) = one;
        static_cast<void>(b.solve(y, options<Real>(smallest, k + 1)));
        return b.argument(k + 1, k) == Real(0); // no component of e_{k+1} in z
    };
    MAHOQC_CHECK(closed(tridiagonal<Real>({one, one}, {Real(Real(64) * e)}), 1));
    MAHOQC_CHECK(!closed(tridiagonal<Real>({one, one}, {Real(Real(65) * e)}), 1));
    // k = 2, the largest number is alpha_1, alpha_2 or beta_2: cut 64 * 2 * 4 e.
    const Real four(4), under = Real(511) * e, over = Real(513) * e;
    for (const Real& beside : {under, over}) {
        const bool expected = beside == under;
        MAHOQC_CHECK(closed(tridiagonal<Real>({four, one, one}, {one, beside}), 2) == expected);
        MAHOQC_CHECK(closed(tridiagonal<Real>({one, Real(-4), one}, {one, beside}), 2) == expected);
        MAHOQC_CHECK(closed(tridiagonal<Real>({one, one, one}, {four, beside}), 2) == expected);
    }
    // The second test, for bar = -x / sqrt(2) against 128 e: T_2 = [1, 1; 1, 1 + x].
    for (const int x : {176, 186}) {
        Bench<Real> b = bench<Real>(tridiagonal<Real>({one, Real(one + Real(x) * e)}, {one}));
        const SymmetricSolution<Real> r =
            b.solve(vector<Real>({one, Real(0)}), options<Real>(smallest, 2));
        MAHOQC_CHECK(r.iterations == 2 && r.cycles == 1);
        // Left out: z_1 = 1/2. Made: about 1 / x.
        MAHOQC_CHECK(x == 176 ? r.largest_element < one
                              : r.largest_element > Real(one / (Real(256) * e)));
    }
}

// ---- Range ------------------------------------------------------------------------------

template <RealScalar Real> const char* exponent() {
    if constexpr (std::is_same_v<Real, mahoqc::Binary32>) {
        return "30";
    } else if constexpr (std::is_same_v<Real, mahoqc::Binary64>) {
        return "200";
    } else if (scalar_traits<Real>::precision() == 113) {
        return "4000";
    } else {
        return "100000";
    }
}

template <RealScalar Real> void scale(Matrix<Real>& a, const Real& factor) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) {
            a(i, j) *= factor;
        }
    }
}

// Scaled systems have the scaled solution in as many steps, up to rounding.
template <RealScalar Real> void test_scaling(const std::vector<Case<Real>>& cases) {
    const Real one(1), up = mahoqc::parse_decimal<Real>(std::string("1e") + exponent<Real>());
    const Real down = mahoqc::parse_decimal<Real>(std::string("1e-") + exponent<Real>());
    struct Factors {
        Real a, inverse, y, z;
    };
    const Factors factors[] = {{one, one, up, up},   {one, one, down, down}, {up, one, one, down},
                               {down, one, one, up}, {up, one, up, one},     {down, one, down, one},
                               {one, up, one, one},  {one, down, one, one},  {one, up, down, down},
                               {one, down, up, up}};
    Index count = 0;
    for (const Case<Real>& c : cases) {
        if (c.name != "indefinite-10" && c.name != "indefinite-M-not-diagonal") {
            continue;
        }
        ++count;
        const Index n = c.y.size();
        const Real threshold = reachable(c, largest(c.z.back()));
        const auto run = [&](const Factors& f) -> SymmetricSolution<Real> {
            Bench<Real> b = bench<Real>(c.bench.a.clone());
            scale(b.a, f.a);
            b.inverse = c.bench.inverse ? c.bench.inverse->clone() : [&] {
                Matrix<Real> unit(n, n);
                for (Index i = 0; i < n; ++i) {
                    unit(i, i) = one;
                }
                return unit;
            }();
            scale(*b.inverse, f.inverse);
            Vector<Real> y(n);
            for (Index i = 0; i < n; ++i) {
                y(i) = c.y(i) * f.y;
            }
            return b.solve(y, options<Real>(Real(threshold * f.y), 100));
        };
        const Index steps = run({one, one, one, one}).iterations;
        for (const Factors& f : factors) {
            const SymmetricSolution<Real> found = run(f);
            MAHOQC_CHECK(found.outcome == SolverOutcome::solved && found.cycles == 1);
            MAHOQC_CHECK(found.iterations <= steps + 2 && found.iterations >= steps - 2);
            MAHOQC_CHECK(found.negative_curvature && !found.near_singular);
            for (Index i = 0; i < n; ++i) {
                const Real error = found.solution(i) / f.z - c.z.back()(i);
                MAHOQC_CHECK(math::abs(error) <= solution_bound(c, threshold));
            }
        }
    }
    MAHOQC_CHECK(count == 2);
}

template <RealScalar Real> void test_invalid_numbers() {
    const Real one(1), tiny = Real(64) * epsilon<Real>(), inf = infinite<Real>();
    const Vector<Real> y = vector<Real>({one, one, one});
    const auto system = [&]() -> Bench<Real> {
        return bench<Real>(diagonal<Real>({one, Real(-1), Real(2)}));
    };
    for (const Real& bad : {inf, Real(-inf), Real(inf - inf)}) {
        for (Index place = 0; place < 3; ++place) {
            const auto fault = [&](VectorView<Real> image) { image(place) = bad; };
            // In y: no product.
            Vector<Real> side = y.clone();
            side(place) = bad;
            auto b = system();
            const SymmetricSolution<Real> r = b.solve(side, options<Real>(tiny, 3));
            MAHOQC_CHECK(r.outcome == SolverOutcome::invalid_arithmetic && r.cycles == 0);
            MAHOQC_CHECK(b.arguments.empty());
            // In product 1 to 3 of the steps and product 4 of the residual, also at the limit.
            for (Index call = 1; call <= 4; ++call) {
                for (const Index steps : {std::min(call, Index(3)), Index(20)}) {
                    auto p = system();
                    p.faults[call] = fault;
                    const SymmetricSolution<Real> found = p.solve(y, options<Real>(tiny, steps));
                    MAHOQC_CHECK(found.outcome == SolverOutcome::invalid_arithmetic);
                    MAHOQC_CHECK(found.iterations == std::min(call, Index(3)));
                    MAHOQC_CHECK(found.residual_checks == (call == 4 ? 1 : 0));
                }
            }
            // The residual after one step at the limit.
            auto early = system();
            early.faults[2] = fault;
            const SymmetricSolution<Real> limited = early.solve(y, options<Real>(tiny, 1));
            MAHOQC_CHECK(limited.outcome == SolverOutcome::invalid_arithmetic);
            // In M^-1 for the first residual and for the remainders of steps 1 and 2.
            for (Index call = 1; call <= 3; ++call) {
                for (const Index steps : {std::max(call - 1, Index(1)), Index(20)}) {
                    auto m = system();
                    m.inner_faults[call] = fault;
                    const SymmetricSolution<Real> found = m.solve(y, options<Real>(tiny, steps));
                    MAHOQC_CHECK(found.outcome == SolverOutcome::invalid_arithmetic);
                    MAHOQC_CHECK(found.iterations == call - 1 && found.residual_checks == 0);
                }
            }
        }
    }
}

template <RealScalar Real> void test_overflow() {
    const Real one(1), zero(0), big = scalar_traits<Real>::largest();
    const Real seven = big * (Real(7) / Real(10)), nine = big * (Real(9) / Real(10));
    const Vector<Real> y = vector<Real>({one, zero});
    const auto run = [&](Matrix<Real> a, Index steps = 10) -> SymmetricSolution<Real> {
        Bench<Real> b = bench<Real>(std::move(a));
        return b.solve(y, options<Real>(Real(one / Real(8)), steps));
    };
    // gamma_1 = sqrt(2) 0.9 of the largest number.
    const SymmetricSolution<Real> gamma = run(tridiagonal<Real>({nine, nine}, {nine}));
    MAHOQC_CHECK(gamma.outcome == SolverOutcome::invalid_arithmetic && gamma.iterations == 1);
    // delta_2 = (0.9 + 0.7) / sqrt(2); gamma_1 is 0.99.
    const SymmetricSolution<Real> delta = run(tridiagonal<Real>({seven, nine}, {seven}));
    MAHOQC_CHECK(delta.outcome == SolverOutcome::invalid_arithmetic && delta.iterations == 2);
    MAHOQC_CHECK(delta.residual_checks == 0);
    // Rotations within the range, but the Ritz value 1.4 is not: the failure of the eigensolver
    // is an outcome, before the limit and at it. No product for the residual follows. After one
    // step the Ritz value is alpha_1 itself, whose finiteness has been tested.
    for (const Index steps : {Index(10), Index(2)}) {
        const SymmetricSolution<Real> ritz = run(tridiagonal<Real>({seven, seven}, {seven}), steps);
        MAHOQC_CHECK(ritz.outcome == SolverOutcome::invalid_arithmetic && ritz.iterations == 2);
        MAHOQC_CHECK(ritz.residual_checks == 0);
    }
    // A solution beyond the range.
    Bench<Real> b = bench<Real>(diagonal<Real>({Real(one / Real(8))}));
    const SymmetricSolution<Real> z = b.solve(vector<Real>({nine}), options<Real>(one, 10));
    MAHOQC_CHECK(z.outcome == SolverOutcome::invalid_arithmetic && z.residual_checks == 0);
    // beta_1 = 2 * 0.9, and an element of q_1 = M^-1 p_1: no product.
    b = bench<Real>(diagonal<Real>({one}));
    b.inverse = diagonal<Real>({Real(4)});
    const SymmetricSolution<Real> beta = b.solve(vector<Real>({nine}), options<Real>(one, 10));
    MAHOQC_CHECK(beta.outcome == SolverOutcome::invalid_arithmetic && beta.iterations == 0);
    b = bench<Real>(diagonal<Real>({one, one}));
    b.inner_faults[1] = [&](VectorView<Real> image) {
        image(0) = one / Real(1024);
        image(1) = nine;
    };
    const SymmetricSolution<Real> q = b.solve(y, options<Real>(Real(one / Real(8)), 10));
    MAHOQC_CHECK(q.outcome == SolverOutcome::invalid_arithmetic && q.iterations == 0);
}

template <RealScalar Real> void test_preconditioner_not_positive() {
    const Real one(1), zero(0), tiny = Real(64) * epsilon<Real>();
    const auto run = [&](const Vector<Real>& y, const Real& weight) -> SymmetricSolution<Real> {
        Bench<Real> b = bench<Real>(tridiagonal<Real>({one, Real(3)}, {one}));
        b.inverse = diagonal<Real>({one, weight});
        return b.solve(y, options<Real>(tiny, 10));
    };
    // At the first residual, negative and zero.
    for (const Vector<Real>& y : {vector<Real>({zero, one}), vector<Real>({one, one})}) {
        const SymmetricSolution<Real> r = run(y, Real(-1));
        MAHOQC_CHECK(r.outcome == SolverOutcome::invalid_arithmetic && r.iterations == 0);
        MAHOQC_CHECK(r.cycles == 1 && r.residual_checks == 0);
    }
    // At the first remainder.
    for (const Real& weight : {Real(-1), zero}) {
        const SymmetricSolution<Real> r = run(vector<Real>({one, zero}), weight);
        MAHOQC_CHECK(r.outcome == SolverOutcome::invalid_arithmetic && r.iterations == 1);
    }
    // A vector that does not show it.
    Bench<Real> apart = bench<Real>(diagonal<Real>({Real(2), one}));
    apart.inverse = diagonal<Real>({one, Real(-1)});
    MAHOQC_CHECK(apart.solve(vector<Real>({one, zero}), options<Real>(tiny, 10)).outcome ==
                 SolverOutcome::solved);
    // beta_1 below the range for r != 0.
    const Real least = math::adjacent(zero, true);
    Bench<Real> b = bench<Real>(diagonal<Real>({one}));
    b.inverse = diagonal<Real>({one / Real(1024)});
    const SymmetricSolution<Real> r =
        b.solve(vector<Real>({Real(Real(2) * least)}), options<Real>(least, 10));
    MAHOQC_CHECK(r.outcome == SolverOutcome::invalid_arithmetic && r.iterations == 0);
}

// ---- Contract ---------------------------------------------------------------------------

template <RealScalar Real> void test_contract() {
    const Real one(1), inf = infinite<Real>(), nan = inf - inf;
    Index products = 0;
    linalg::SymmetricSystem<Real> system;
    system.apply = [&](ConstVectorView<Real> v, VectorView<Real> image) {
        ++products;
        image(0) = v(0);
    };
    const Vector<Real> y = vector<Real>({one}), none;
    const auto refused = [&](const Options<Real>& o) {
        MAHOQC_CHECK_THROWS(linalg::solve_symmetric<Real>(system, y, o), ErrorKind::internal_error);
        MAHOQC_CHECK_THROWS(linalg::solve_symmetric<Real>(system, none, o),
                            ErrorKind::internal_error);
    };
    for (const Real& bad : {Real(0), Real(-1), inf, Real(-inf), nan}) {
        refused(options<Real>(bad, 5));
        if (bad != Real(0)) {
            refused(options<Real>(one, 5, bad));
        }
    }
    refused(options<Real>(one, 0));
    refused(options<Real>(one, -1));
    refused(Options<Real>{});
    // Each of the two settings without a default is missing alone.
    Options<Real> unset;
    unset.max_iterations = 5;
    refused(unset);
    unset = Options<Real>{};
    unset.threshold = one / Real(8);
    refused(unset);
    const Options<Real> good = options<Real>(Real(one / Real(8)), 5);
    const Matrix<Real> wide(2, 2);
    const ConstVectorView<Real> row(wide.data(), 1, 2);
    MAHOQC_CHECK_THROWS(linalg::solve_symmetric<Real>(system, row, good),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(linalg::solve_symmetric<Real>({}, y, good), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(linalg::solve_symmetric<Real>({}, none, good), ErrorKind::internal_error);
    MAHOQC_CHECK(products == 0);
    // The resolution has a default.
    unset.max_iterations = 5;
    MAHOQC_CHECK(unset.resolution == Real(0));
    MAHOQC_CHECK(linalg::solve_symmetric<Real>(system, y, unset).outcome == SolverOutcome::solved);
    MAHOQC_CHECK(linalg::solve_symmetric<Real>(system, y, good).outcome == SolverOutcome::solved);

    // What the functions throw passes through, an Error of the caught kind included.
    struct Stop {};
    const auto passes = [&](const linalg::SymmetricSystem<Real>& s) {
        bool stopped = false;
        try {
            static_cast<void>(linalg::solve_symmetric<Real>(s, y, good));
        } catch (const Stop&) {
            stopped = true;
        }
        return stopped;
    };
    linalg::SymmetricSystem<Real> broken = system;
    broken.precondition = [](ConstVectorView<Real>, VectorView<Real>) { throw Stop{}; };
    MAHOQC_CHECK(passes(broken));
    broken = system;
    for (const Index call : {Index(1), Index(2)}) { // a step and a residual check
        products = 0;
        broken.apply = [&](ConstVectorView<Real> v, VectorView<Real> image) {
            system.apply(v, image);
            if (products == call) {
                throw Stop{};
            }
        };
        MAHOQC_CHECK(passes(broken));
    }
    broken.apply = [](ConstVectorView<Real>, VectorView<Real>) {
        throw mahoqc::Error(ErrorKind::numerical_failure, "of the caller");
    };
    MAHOQC_CHECK_THROWS(linalg::solve_symmetric<Real>(broken, y, good),
                        ErrorKind::numerical_failure);
}

// ---- Observations -----------------------------------------------------------------------

template <RealScalar Real> void test_observations() {
    const Real one(1), zero(0), e = epsilon<Real>(), tiny = Real(64) * e;
    const Real resolution = mahoqc::parse_decimal<Real>("5e-4");
    struct Flags {
        bool negative, near;
    };
    const auto observed = [](const SymmetricSolution<Real>& r, Flags f) {
        return r.negative_curvature == f.negative && r.near_singular == f.near;
    };
    const auto run = [](Matrix<Real> a, const Vector<Real>& y,
                        const Options<Real>& o) -> SymmetricSolution<Real> {
        Bench<Real> b = bench<Real>(std::move(a));
        return b.solve(y, o);
    };
    const Vector<Real> both = vector<Real>({one, one}), first = vector<Real>({one, zero});

    // Negative curvature that is visited and that is not. The first Ritz value, zero for a
    // regular matrix, sets no flag, since beta_2 = 1.
    const auto saddle = [&](const Vector<Real>& y, Index steps) -> SymmetricSolution<Real> {
        return run(diagonal<Real>({one, Real(-1)}), y, options<Real>(tiny, steps, resolution));
    };
    MAHOQC_CHECK(observed(saddle(both, 10), {true, false}));
    MAHOQC_CHECK(observed(saddle(first, 10), {false, false}));
    MAHOQC_CHECK(observed(saddle(both, 1), {false, false}));

    // An eigenvalue far below the resolution.
    for (const Real& h : {Real(resolution / Real(1024)), Real(-resolution / Real(1024))}) {
        const auto seen = [&](const Vector<Real>& y) -> SymmetricSolution<Real> {
            return run(diagonal<Real>({one, h}), y,
                       options<Real>(Real(one / Real(16)), 10, resolution));
        };
        MAHOQC_CHECK(observed(seen(both), {false, true}));
        MAHOQC_CHECK(observed(seen(first), {false, false}));
    }

    // The example of the design with both signs: solved with the residual zero in one step.
    const Real small = mahoqc::parse_decimal<Real>("1e-5");
    for (const Real& h : {small, Real(-small)}) {
        const SymmetricSolution<Real> r = run(diagonal<Real>({one, h}), vector<Real>({zero, one}),
                                              options<Real>(tiny, 10, resolution));
        MAHOQC_CHECK(r.outcome == SolverOutcome::solved && r.iterations == 1 && r.cycles == 1);
        MAHOQC_CHECK(math::abs(Real(r.solution(1) * h - one)) <= Real(Real(2) * e));
        MAHOQC_CHECK(observed(r, {false, true}));
        if constexpr (std::is_same_v<Real, mahoqc::Binary32>) {
            MAHOQC_CHECK(r.residual == zero);
        }
    }

    // Two steps with a Ritz value zero and beta_3 = 1/2: beta_3 |u_2| = h / 2 decides.
    const auto three = [&](int inverse) -> SymmetricSolution<Real> {
        const Real h = one / Real(inverse);
        return run(tridiagonal<Real>({Real(h * h), one, one}, {h, Real(one / Real(2))}),
                   vector<Real>({one, zero, zero}), options<Real>(tiny, 2, resolution));
    };
    MAHOQC_CHECK(observed(three(2048), {false, true}));
    MAHOQC_CHECK(observed(three(8), {false, false}));

    // The gate on both sides: the resolution 1/64, and 64 k e times the largest Ritz value.
    // The eigenvalue -h is that of diag(1, -h) after two steps.
    const auto edge = [&](const Real& h, const Real& r) -> SymmetricSolution<Real> {
        return run(diagonal<Real>({one, Real(-h)}), both,
                   options<Real>(Real(one / Real(16)), 2, r));
    };
    const Real gate = one / Real(64);
    MAHOQC_CHECK(observed(edge(Real(gate * (one - one / Real(256))), gate), {false, true}));
    MAHOQC_CHECK(observed(edge(Real(gate * (one + one / Real(256))), gate), {true, false}));
    MAHOQC_CHECK(observed(edge(Real(Real(112) * e), zero), {false, true}));
    MAHOQC_CHECK(observed(edge(Real(Real(144) * e), zero), {true, false}));
    MAHOQC_CHECK(observed(edge(Real(Real(144) * e), Real(Real(100) * e)), {true, false})); // no sum

    // T_3 with ones on and b, c beside the diagonal: 1 and 1 -+ sqrt(b^2 + c^2).
    const auto chain = [&](int b, int c) -> SymmetricSolution<Real> {
        return run(tridiagonal<Real>({one, one, one}, {Real(b) / Real(4), Real(c) / Real(4)}),
                   vector<Real>({one, zero, zero}), options<Real>(tiny, 3, resolution));
    };
    MAHOQC_CHECK(observed(chain(1, 3), {false, false}) && observed(chain(3, 1), {false, false}));
    MAHOQC_CHECK(observed(chain(3, 3), {true, false}));

    // Flags stay over a new cycle: a planted residual (1/4, 0) after the first cycle, so that
    // the second one meets the direction (1, 0) only.
    for (const bool negative : {true, false}) {
        const Real h = negative ? Real(-1) : Real(resolution / Real(1024));
        Bench<Real> b = bench<Real>(diagonal<Real>({one, h}));
        b.faults[3] = [&](VectorView<Real> image) {
            image(0) = Real(3) / Real(4);
            image(1) = one;
        };
        const SymmetricSolution<Real> r = b.solve(both, options<Real>(tiny, 10, resolution));
        MAHOQC_CHECK(r.cycles == 2 && r.iterations == 3);
        MAHOQC_CHECK(observed(r, {negative, !negative}));
        // And a flag of the second cycle counts: nothing is seen in the first one.
        Bench<Real> later = bench<Real>(diagonal<Real>({one, h}));
        later.faults[2] = [&](VectorView<Real> image) {
            image(0) = one;
            image(1) = -one / Real(4);
        };
        const SymmetricSolution<Real> s = later.solve(first, options<Real>(tiny, 10, resolution));
        MAHOQC_CHECK(s.cycles >= 2 && observed(s, {negative, !negative}));
    }
}

// The resolution changes the flags and nothing else.
template <RealScalar Real> void test_resolution_alone(std::vector<Case<Real>>& cases) {
    for (Case<Real>& c : cases) {
        if (c.y.size() > 10) {
            continue;
        }
        const Real threshold = Real(Real(1) / Real(1000));
        const SymmetricSolution<Real> a = c.bench.solve(c.y, options<Real>(threshold, 30));
        const SymmetricSolution<Real> b =
            c.bench.solve(c.y, options<Real>(threshold, 30, Real(1000)));
        MAHOQC_CHECK(a.outcome == b.outcome && a.iterations == b.iterations);
        MAHOQC_CHECK(a.cycles == b.cycles && a.residual == b.residual);
        MAHOQC_CHECK(same(a.solution, b.solution) && !b.negative_curvature);
    }
}

template <RealScalar Real> void test_all(const std::string& path) {
    auto cases = read_cases<Real>(path);
    test_steps<Real>(cases);
    test_more_than_half<Real>();
    test_outcomes_in_runs<Real>();
    test_restart<Real>();
    test_ends<Real>();
    test_estimate<Real>();
    test_new_cycle<Real>();
    test_cut<Real>();
    test_scaling<Real>(cases);
    test_invalid_numbers<Real>();
    test_overflow<Real>();
    test_preconditioner_not_positive<Real>();
    test_contract<Real>();
    test_observations<Real>();
    test_resolution_alone<Real>(cases);
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: linalg_test_symmetric_solver symmetric-solver.txt\n";
        return 2;
    }
    return mahoqc::test::run([&] {
        test_outcome_table();
        mahoqc::test::for_each_real_type(
            [&]<typename Real>(std::type_identity<Real>) { test_all<Real>(argv[1]); });
    });
}
