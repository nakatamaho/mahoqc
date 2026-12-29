#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_PATH_EVALUATOR_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_PATH_EVALUATOR_HPP

// The source of the evaluator of scf_gradient with a log of its calls beside that of the common
// function (mp2_path_faults.hpp), the guess and the orbitals of every SCF, and an SCF that fails if
// a test plants it. The source is compiled here once more with other names for the functions it
// calls; the test links this copy in place of the one of the library.
#include "mp2_path_faults.hpp"

#include "blocked_frame.hpp"
#include "matrices.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <type_traits>

namespace mahoqc::app::test {
template <RealScalar R>
std::vector<scf_gradient::OrbitalSets<R>>
copied(const std::vector<scf_gradient::OrbitalSets<R>>& x) {
    std::vector<scf_gradient::OrbitalSets<R>> out;
    for (const auto& [frozen, active] : x)
        out.push_back({frozen.clone(), active.clone()});
    return out;
}
// The occupied orbitals of one evaluation and those that its SCF started from.
template <RealScalar R> struct Solved {
    linalg::Matrix<R> overlap; // empty for evaluation 1
    std::optional<scf::ScfGuess<R>> guess;
    linalg::Matrix<R> occupied;
    std::optional<linalg::Matrix<R>> beta;
    scf::Labels labels;
    Index iterations = 0;
};
// One call of the function of the path.
template <RealScalar R> struct Call {
    Index number;
    std::optional<Index> start;
    std::vector<std::optional<scf_gradient::OrbitalSets<R>>> carried;
    std::vector<scf_gradient::OrbitalSets<R>> sets; // returned; empty after an error
};
template <RealScalar R> struct Log {
    Index number = 0; // of the evaluation at work
    std::vector<Call<R>> calls;
    std::map<Index, Solved<R>> solved;
};
// That of the run whose evaluator works.
template <RealScalar R> std::shared_ptr<Log<R>>& current_log() {
    static std::shared_ptr<Log<R>> log;
    return log;
}
template <RealScalar R> linalg::Matrix<R> first_columns(const linalg::Matrix<R>& c, Index n) {
    linalg::Matrix<R> out(c.rows(), n);
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < c.rows(); ++i)
            out(i, j) = c(i, j);
    return out;
}
} // namespace mahoqc::app::test

namespace mahoqc::scf {
template <RealScalar R>
ScfResult<R> planted_solve(const ScfProblem<R>& problem, const ScfOptions<R>& options,
                           const ScfGuess<R>& guess) {
    using namespace app::test;
    plants.call("scf");
    Solved<R> log{linalg::Matrix<R>(problem.overlap.rows(), problem.overlap.columns()),
                  ScfGuess<R>{guess.occupied.clone(),
                              guess.beta ? std::optional{guess.beta->clone()} : std::nullopt,
                              guess.labels},
                  {},
                  {},
                  {},
                  0};
    for (Index j = 0; j < log.overlap.columns(); ++j)
        for (Index i = 0; i < log.overlap.rows(); ++i)
            log.overlap(i, j) = problem.overlap(i, j);
    ScfOptions<R> given = options;
    if (plants.has("scf"))
        given.max_iterations = 2;
    ScfResult<R> result = solve<R>(problem, given, guess);
    log.occupied = first_columns(result.coefficients, problem.n_alpha);
    if (result.unrestricted)
        log.beta = first_columns(result.unrestricted->coefficients_beta, problem.n_beta);
    log.labels = result.labels;
    log.iterations = std::ssize(result.history);
    if (const auto& run = current_log<R>())
        run->solved.insert_or_assign(run->number, std::move(log));
    return result;
}
} // namespace mahoqc::scf

namespace mahoqc::scf_gradient {
template <RealScalar R>
std::vector<std::optional<OrbitalSets<R>>> planted_carry_sets(std::span<const OrbitalSets<R>> sets,
                                                              const linalg::Matrix<R>& overlap,
                                                              const linalg::Matrix<R>& x) {
    app::test::plants.call("carry sets");
    return carry_sets<R>(sets, overlap, x);
}
template <RealScalar R>
R planted_occupied_continuity(scf::Method method, const linalg::Matrix<R>& alpha,
                              const std::optional<linalg::Matrix<R>>& beta,
                              const linalg::Matrix<R>& overlap,
                              const linalg::Matrix<R>& carried_alpha,
                              const std::optional<linalg::Matrix<R>>& carried_beta, Index closed) {
    app::test::plants.call("continuity");
    return occupied_continuity<R>(method, alpha, beta, overlap, carried_alpha, carried_beta,
                                  closed);
}
template <RealScalar R>
R planted_smallest_overlap(const linalg::Matrix<R>& a, const linalg::Matrix<R>& overlap,
                           const linalg::Matrix<R>& b) {
    app::test::plants.call("overlap outside the continuity");
    return smallest_overlap<R>(a, overlap, b);
}
} // namespace mahoqc::scf_gradient

#define solve planted_solve
#define carry_sets planted_carry_sets
#define occupied_continuity planted_occupied_continuity
#define smallest_overlap planted_smallest_overlap
#include "../../../modules/scf_gradient/src/optimization_provider.cpp"
#undef solve
#undef carry_sets
#undef occupied_continuity
#undef smallest_overlap

#endif
