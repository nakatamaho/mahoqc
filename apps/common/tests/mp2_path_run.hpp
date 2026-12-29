#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_PATH_RUN_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_PATH_RUN_HPP

// What the parts of test_mp2_path.cpp share: the molecules, a run with its logs, and what the test
// calculates for itself for every later evaluation.
#include "mp2_path_evaluator.hpp"

#include "density_budget.hpp"
#include "equation.hpp"
#include "mp2_gradient_points.hpp"
#include "rohf_comparison.hpp"

#include "mahoqc/scf_gradient/frequencies_provider.hpp"

#include <iostream>
#include <limits>

namespace mahoqc::app::test {
using posthf::test::same_matrix;
using scf_gradient::FirstEvaluation;
using scf_gradient::MethodEvaluation;
using scf_gradient::MethodPoint;
using scf_gradient::OrbitalSets;
using enum ErrorKind;
using enum scf::Method;

// ---- molecules --------------------------------------------------------------------------------

inline Recipe lithium_hydride() {
    const std::vector<std::string> e{"Li", "H"};
    return {"LiH",
            e,
            {{"0", "0.125", "0"}, {"0.25", "0", "3"}},
            {{0, 0, {"4.5"}, {"1"}},
             {0, 0, {"0.6"}, {"1"}},
             {0, 1, {"0.3"}, {"1"}},
             {1, 0, {"0.45"}, {"1"}}}};
}
// With one core orbital a cut in alpha alone: two electrons and one.
inline Recipe lithium_hydride_cation(scf::Method method) {
    Recipe r = lithium_hydride();
    r.name = "LiH+";
    r.method = method;
    r.charge = r.open = 1;
    return r;
}
// Two electrons without a cut, for tests of which the molecule is no part.
inline Recipe hydrogen_pair() {
    return {"H2",
            {"H", "H"},
            {{"0", "0.125", "0"}, {"0.25", "0", "1.5"}},
            {{0, 0, {"1.1"}, {"1"}},
             {0, 0, {"0.25"}, {"1"}},
             {1, 0, {"1.1"}, {"1"}},
             {1, 0, {"0.25"}, {"1"}}}};
}
// Two helium atoms with a proton between them, one core orbital: the frozen one is that of the atom
// that is nearer to the proton.
inline Recipe proton_between(const std::string& z) {
    return {"He2H+",
            {"He", "H", "He"},
            {{"0", "0", "-4"}, {"0", "0", z}, {"0", "0", "4"}},
            {{0, 0, {"1.5"}, {"1"}},
             {0, 0, {"0.4"}, {"1"}},
             {1, 0, {"0.3"}, {"1"}},
             {2, 0, {"1.5"}, {"1"}},
             {2, 0, {"0.4"}, {"1"}}},
            rhf,
            1};
}
inline Recipe helium_pair(const std::string& distance) {
    return {"He2",
            {"He", "He"},
            {{"0", "0", "0"}, {"0", "0", distance}},
            {{0, 0, {"1.5"}, {"1"}},
             {0, 0, {"0.4"}, {"1"}},
             {1, 0, {"1.5"}, {"1"}},
             {1, 0, {"0.4"}, {"1"}}}};
}

// Every nucleus moved by up to 1/32 bohr, another way for each `turn`.
template <RealScalar R> Matrix<R> moved(const Matrix<R>& from, int turn) {
    Matrix<R> out = from.clone();
    for (Index a = 0; a < out.columns(); ++a)
        for (Index d = 0; d < 3; ++d)
            out(d, a) += R(((a + 1) * (d + 2) * (turn + 1)) % 5 - 2) / R(64);
    return out;
}
template <RealScalar R> Matrix<R> geometry_of(const system::Molecule<R>& m) {
    Matrix<R> out(3, std::ssize(m.nuclei()));
    for (Index a = 0; a < out.columns(); ++a)
        for (Index d = 0; d < 3; ++d)
            out(d, a) =
                m.nuclei()[static_cast<std::size_t>(a)].position[static_cast<std::size_t>(d)];
    return out;
}
template <RealScalar R> Positions<R> positions_of(const Matrix<R>& geometry) {
    Positions<R> out;
    for (Index a = 0; a < geometry.columns(); ++a)
        out.push_back({geometry(0, a), geometry(1, a), geometry(2, a)});
    return out;
}

// ---- the measures once more ---------------------------------------------------------------------

// Orbitals of a start at another geometry: projected into the span of x, then orthonormalized
// together, by the formula of PTH-EQ-001 and naive sums; and 64 K e cond(Y^T S Y) cond_r, the
// budget of the squares ("Budgets of part E").
template <RealScalar R> struct OwnCarried {
    Matrix<R> orbitals;
    R budget{};

    OwnCarried(const Matrix<R>& y, const Matrix<R>& s, const scf::Orthogonalization<R>& reduction) {
        using posthf::test::product;
        using posthf::test::transposed;
        const Index k = s.rows(), n = y.columns(), kept = reduction.x.columns();
        const Matrix<R> p = product(reduction.x, product(transposed(reduction.x), product(s, y)));
        Matrix<R> gram = product(transposed(p), product(s, p));
        linalg::Vector<R> values(n);
        linalg::symmetric_eigen(gram.view(), values.view()); // now its eigenvectors
        Matrix<R> root(n, n);
        for (Index a = 0; a < n; ++a)
            for (Index i = 0; i < n; ++i)
                for (Index j = 0; j < n; ++j)
                    root(i, j) += gram(i, a) * gram(j, a) / math::sqrt(values(a));
        orbitals = product(p, root);
        budget = R(64) * math::from_integer<R>(k) * scalar_traits<R>::epsilon() *
                 (values(n - 1) / values(0)) *
                 (reduction.spectrum(k - 1) / reduction.spectrum(k - kept));
    }
};
// The smallest and the largest eigenvalue of M M^T, M = A^T S B.
template <RealScalar R>
std::array<R, 2> squared_overlaps(const Matrix<R>& a, const Matrix<R>& s, const Matrix<R>& b) {
    using posthf::test::product;
    using posthf::test::transposed;
    const Matrix<R> m = product(transposed(a), product(s, b));
    Matrix<R> square = product(m, transposed(m));
    linalg::Vector<R> values(square.rows());
    linalg::symmetric_eigen(square.view(), values.view());
    return {values(0), values(values.size() - 1)};
}
template <RealScalar R> struct Squared {
    R value, budget;
};
// mu^2 of one spin, none without a cut.
template <RealScalar R>
std::optional<Squared<R>> own_mixing(const OrbitalSets<R>& start, const OrbitalSets<R>& now,
                                     const Matrix<R>& s,
                                     const scf::Orthogonalization<R>& reduction) {
    const Index k = s.rows(), f = start.frozen.columns(), a = start.active.columns();
    if (f == 0 || a == 0)
        return std::nullopt;
    Matrix<R> both(k, f + a), frozen(k, f), active(k, a);
    for (Index m = 0; m < k; ++m)
        for (Index j = 0; j < f + a; ++j)
            both(m, j) = j < f ? start.frozen(m, j) : start.active(m, j - f);
    const OwnCarried<R> carried(both, s, reduction);
    for (Index m = 0; m < k; ++m)
        for (Index j = 0; j < f + a; ++j)
            (j < f ? frozen(m, j) : active(m, j - f)) = carried.orbitals(m, j);
    return Squared<R>{math::max(squared_overlaps(now.frozen, s, active)[1],
                                squared_overlaps(now.active, s, frozen)[1]),
                      carried.budget};
}
// c^2 of each space whose smallest number the evaluator returns: alpha; beta for UHF, the closed
// orbitals for ROHF. It depends on the spaces alone and not on the order of the carried blocks.
template <RealScalar R>
std::vector<Squared<R>> own_continuity(scf::Method method, const Solved<R>& start,
                                       const Solved<R>& now, Index closed,
                                       const scf::Orthogonalization<R>& reduction) {
    std::vector<Squared<R>> out;
    const auto space = [&](const Matrix<R>& from, const Matrix<R>& to) {
        if (from.columns() == 0)
            return;
        const OwnCarried<R> carried(from, now.overlap, reduction);
        out.push_back({squared_overlaps(to, now.overlap, carried.orbitals)[0], carried.budget});
    };
    space(start.occupied, now.occupied);
    if (method == uhf)
        space(*start.beta, *now.beta);
    if (method == rohf)
        space(first_columns(start.occupied, closed), first_columns(now.occupied, closed));
    return out;
}
// The largest shares of the budgets over all runs.
template <RealScalar R> posthf::test::Shares<R>& shares() {
    static posthf::test::Shares<R> of_type;
    return of_type;
}

// ---- a run ------------------------------------------------------------------------------------

template <RealScalar R> bool same_sets(const OrbitalSets<R>& a, const OrbitalSets<R>& b) {
    return same_matrix(a.frozen, b.frozen) && same_matrix(a.active, b.active);
}
template <RealScalar R>
bool same_evaluation(const optimization::Evaluation<R>& a, const optimization::Evaluation<R>& b) {
    return a.energy == b.energy && a.energy_scale == b.energy_scale &&
           same_matrix(a.gradient, b.gradient) && a.continuity == b.continuity &&
           a.symmetry_defect == b.symmetry_defect && a.inner_iterations == b.inner_iterations &&
           a.warnings == b.warnings;
}
// Two complete runs of the common function with order one.
template <RealScalar R> bool same_run(const Mp2GradientRun<R>& a, const Mp2GradientRun<R>& b) {
    const auto &x = a.response, &y = b.response;
    const auto equal = [](const auto& p, const auto& q) {
        return std::ranges::equal(p, q, same_matrix<R>);
    };
    return a.corrected_energy == b.corrected_energy && a.energy.total == b.energy.total &&
           same_matrix(a.gradient.total, b.gradient.total) && equal(x.relaxed, y.relaxed) &&
           same_matrix(x.energy_weighted, y.energy_weighted) &&
           x.energy_correction == y.energy_correction &&
           x.correction_magnitude == y.correction_magnitude &&
           x.response.iterations == y.response.iterations &&
           x.response.residual == y.response.residual &&
           x.response.threshold == y.response.threshold &&
           x.response.negative_curvature == y.response.negative_curvature &&
           x.response.near_singular == y.response.near_singular &&
           a.gradient.warnings == b.gradient.warnings;
}

// What the drivers put before an error of evaluation 2.
inline const std::string trial_prefix = "Evaluation 2 (trial point from evaluation 1): ",
                         displaced_prefix = "Evaluation 2 (coordinate 0 +h): ";

inline std::string method_name(scf::Method m) {
    return m == rhf ? "RHF" : m == uhf ? "UHF" : "ROHF";
}

// What a program does for a run, without its input: evaluation 1 by the function itself, then the
// evaluator with a copy of it. Every call of the function and every SCF is logged.
template <RealScalar R> struct Run {
    using Change = std::function<void(FirstEvaluation<R>&, const Point<R>&)>;
    using Spoil = std::function<void(Index, MethodEvaluation<R>&)>;
    using Evaluator = scf_gradient::HartreeFockEvaluator<R>;

    Recipe recipe;
    Point<R> first;
    Mp2PathOptions<R> options;
    std::shared_ptr<Mp2PathStore<R>> store = std::make_shared<Mp2PathStore<R>>();
    std::shared_ptr<Log<R>> log = std::make_shared<Log<R>>();
    // What a test does to a result of the function before the evaluator gets it.
    std::shared_ptr<Spoil> spoil = std::make_shared<Spoil>();
    std::shared_ptr<Evaluator> evaluator;
    optimization::Evaluation<R> first_evaluation; // as the evaluator returned it
    // The largest mu^2 and its budget by the calculation of the test, over the later evaluations.
    std::optional<Squared<R>> largest_mixing;

    // `change`: what a test does to the first evaluation before it is handed over.
    Run(const Recipe& r, Index core, bool symmetric = false, const Change& change = {})
        : Run(r, positions<R>(r), core, symmetric, change) {}
    Run(const Recipe& r, const Positions<R>& where, Index core, bool symmetric = false,
        const Change& change = {})
        : recipe(r), first(r, where, symmetric) {
        name_molecule();
        options.run = with<R>(core);
        FirstEvaluation<R> state = evaluate_first();
        if (change)
            change(state, first);
        const FirstEvaluation<R> kept{state.energy,
                                      state.energy_scale,
                                      state.gradient.clone(),
                                      state.symmetry_defect,
                                      state.scf_iterations,
                                      state.warnings,
                                      {},
                                      {},
                                      {},
                                      0,
                                      0};
        evaluator = hand_over(settings(), std::move(state));
        first_evaluation = evaluator->evaluate(geometry_of(first.molecule), std::nullopt);
        const auto& x = first_evaluation;
        check(x.energy == kept.energy && x.energy_scale == kept.energy_scale &&
                  same_matrix(x.gradient, kept.gradient) && !x.continuity &&
                  x.symmetry_defect == kept.symmetry_defect &&
                  x.inner_iterations == std::ssize(first.result.history) &&
                  x.warnings == kept.warnings,
              name() + ": evaluation 1 is not what was handed over");
    }

    std::string name() const {
        return std::string(scalar_traits<R>::name) + " " + recipe.name + " " +
               method_name(recipe.method) + ", core " + std::to_string(options.run.frozen_core);
    }
    void name_molecule() const {
        quotients.molecule = std::string(scalar_traits<R>::name) + " " + recipe.name + " " +
                             method_name(recipe.method) +
                             (first.group ? ", " + first.group->name : std::string());
    }
    // An evaluator with this first evaluation; what it is given is logged for the later checks.
    std::shared_ptr<Evaluator> hand_over(scf_gradient::EvaluatorSettings<R> given,
                                         FirstEvaluation<R> state) {
        note_first(state);
        return std::make_shared<Evaluator>(std::move(given), std::move(state));
    }
    void note_first(const FirstEvaluation<R>& state) {
        log->calls.at(0).sets = copied(state.sets);
        log->solved.insert_or_assign(1, Solved<R>{{},
                                                  std::nullopt,
                                                  state.occupied.clone(),
                                                  state.occupied_beta
                                                      ? std::optional{state.occupied_beta->clone()}
                                                      : std::nullopt,
                                                  state.labels,
                                                  state.scf_iterations});
    }

    scf_gradient::PathMethod<R> method() const {
        return [inner = mp2_path_method<R>(options, store), log = log,
                spoil = spoil](const MethodPoint<R>& at) -> MethodEvaluation<R> {
            log->number = plants.evaluation = at.number;
            Call<R> call{at.number, at.start, {}, {}};
            for (const auto& sets : at.carried)
                call.carried.push_back(
                    sets ? std::optional{OrbitalSets<R>{sets->frozen.clone(), sets->active.clone()}}
                         : std::nullopt);
            log->calls.push_back(std::move(call));
            MethodEvaluation<R> out = inner(at);
            log->calls.back().sets = copied(out.sets);
            if (*spoil)
                (*spoil)(at.number, out);
            return out;
        };
    }
    FirstEvaluation<R> evaluate_first() const {
        const MethodEvaluation<R> x = method()({1,
                                                std::nullopt,
                                                first.gradient,
                                                first.options,
                                                first.reduction,
                                                first.adaptation(),
                                                first.catalogue ? &*first.catalogue : nullptr,
                                                {}});
        const auto& result = first.result;
        const Index kept = result.coefficients.columns();
        return {x.energy,
                x.energy_scale,
                x.gradient.clone(),
                x.symmetry_defect,
                std::ssize(result.history),
                x.warnings,
                first_columns(result.coefficients, first.problem.n_alpha),
                result.unrestricted
                    ? std::optional{first_columns(result.unrestricted->coefficients_beta,
                                                  first.problem.n_beta)}
                    : std::nullopt,
                result.labels,
                kept,
                first.problem.overlap.rows() - kept,
                copied(x.sets)};
    }
    scf_gradient::EvaluatorSettings<R> settings() const {
        scf_gradient::EvaluatorSettings<R> out{
            first.molecule,
            // The first thing that a later evaluation calls.
            [r = recipe, log = log](const system::Molecule<R>& m) {
                current_log<R>() = log;
                plants.evaluation = ++log->number;
                return Point<R>::basis_of(m, r);
            },
            recipe.kind, first.options};
        out.options.prepare = nullptr;
        if (first.group) {
            out.working = &*first.group;
            out.catalogue = &*first.catalogue;
        }
        out.method = method();
        out.gradient_noise =
            mp2_gradient_noise<R>(first.options.orbital_gradient, options.run.response_threshold);
        return out;
    }
    // Evaluation 1 once more for a driver of its own, with an empty store and log.
    FirstEvaluation<R> again() {
        store = std::make_shared<Mp2PathStore<R>>();
        log = std::make_shared<Log<R>>();
        largest_mixing.reset();
        plants.calls.clear();
        return evaluate_first();
    }
    // Providers of the two drivers for such an evaluation.
    optimization::Provider<R> optimizer(FirstEvaluation<R> state) {
        evaluator = hand_over(settings(), std::move(state));
        return scf_gradient::make_optimization_provider<R>(evaluator);
    }
    frequencies::Provider<R> hessian(FirstEvaluation<R> state) {
        note_first(state);
        return scf_gradient::make_frequencies_provider<R>(settings(), std::move(state));
    }
    Matrix<R> geometry(int turn) const { return moved(geometry_of(first.molecule), turn); }

    // A later evaluation by hand, with all checks.
    optimization::Evaluation<R> evaluate(const Matrix<R>& geometry, Index start) {
        const std::size_t from = plants.calls.size();
        const Index number = log->number + 1;
        auto out = evaluator->evaluate(geometry, start);
        check_order(number, from);
        check_later(number, start, out.continuity, out.inner_iterations);
        return out;
    }
    // Calls in the order of the design, "Order at a later point", each once.
    void check_order(Index number, std::size_t from) const {
        std::vector<std::string> found, wanted;
        if (number > 1)
            wanted = {"carry sets", "scf"};
        wanted.emplace_back("reference");
        if (number > 1) {
            for (const auto& [frozen, active] : log->calls.at(at(number)).sets)
                if (frozen.columns() > 0 && active.columns() > 0)
                    wanted.emplace_back("mixing");
            wanted.emplace_back("exchange");
        }
        for (const char* step : {"energy", "densities", "response", "contraction"})
            wanted.emplace_back(step);
        if (number > 1)
            wanted.emplace_back("continuity");
        std::string text;
        for (std::size_t i = from; i < plants.calls.size(); ++i)
            if (plants.calls[i].first == number) {
                found.push_back(plants.calls[i].second);
                text += " " + found.back() + ";";
            }
        check(found == wanted,
              name() + ": order of evaluation " + std::to_string(number) + ":" + text);
    }
    // What a later evaluation must have made from the numbers of its start: guess, carried sets,
    // mixing and continuity. The last two by the sums above.
    void check_later(Index number, Index start, const std::optional<R>& continuity,
                     Index iterations) {
        const std::string what = name() + ", evaluation " + std::to_string(number);
        const Call<R>&call = log->calls.at(at(number)), &from = log->calls.at(at(start));
        const Solved<R>&now = log->solved.at(number), &old = log->solved.at(start);
        const Mp2PathRow<R>& row = store->rows().at(at(number));
        check(call.number == number && call.start == start && row.number == number &&
                  row.start == start && iterations == now.iterations,
              what + ": number, start or steps of the SCF");
        const auto reduction =
            scf::reduce_overlap<R>(now.overlap, first.options.overlap_eigenvalue);
        const Index closed = first.problem.n_beta;
        const auto carry = [&](const Matrix<R>& c, Index block) {
            return scf_gradient::carry_orbitals<R>(c, now.overlap, reduction.x, block);
        };
        check(same_matrix(now.guess->occupied,
                          carry(old.occupied, recipe.method == rohf ? closed : Index{0})) &&
                  now.guess->beta.has_value() == old.beta.has_value() &&
                  (!old.beta || same_matrix(*now.guess->beta, carry(*old.beta, Index{0}))),
              what + ": the guess is not made from the orbitals of the start");
        for (std::size_t s = 0; s < 2; ++s)
            check(std::ranges::equal(now.guess->labels[s],
                                     std::span(old.labels[s]).first(now.guess->labels[s].size()),
                                     [](const auto& a, const auto& b) {
                                         return a.species == b.species && a.copy == b.copy &&
                                                a.row == b.row;
                                     }),
                  what + ": the labels of the guess");
        const auto carried = scf_gradient::carry_sets<R>(std::span<const OrbitalSets<R>>(from.sets),
                                                         now.overlap, reduction.x);
        check(carried.size() == call.carried.size(), what + ": sets of other spins");
        for (std::size_t s = 0; s < carried.size(); ++s)
            check(carried[s].has_value() == call.carried[s].has_value() &&
                      (!carried[s] || same_sets(*carried[s], *call.carried[s])),
                  what + ": the sets are not those of the start");

        for (std::size_t s = 0; s < 2; ++s) {
            const std::size_t entry = from.sets.size() == 1 ? 0 : s;
            const auto own = own_mixing(from.sets[entry], call.sets[entry], now.overlap, reduction);
            check(own.has_value() == row.mixing[s].has_value(), what + ": a mixing without a cut");
            if (!own)
                continue;
            shares<R>().at_most("mixing", R(*row.mixing[s] * *row.mixing[s] - own->value),
                                own->budget, what);
            if (!largest_mixing || own->value > largest_mixing->value)
                largest_mixing = Squared<R>{own->value, own->budget};
        }
        const Squared<R> least = own_continuity_of(number, start);
        check(continuity.has_value(), what + ": no continuity");
        shares<R>().at_most("continuity", R(*continuity * *continuity - least.value), least.budget,
                            what);
    }
    // c^2 of a later evaluation, the smaller one of its spaces, with the larger budget.
    Squared<R> own_continuity_of(Index number, Index start) const {
        const Solved<R>& now = log->solved.at(number);
        const auto spaces =
            own_continuity(recipe.method, log->solved.at(start), now, first.problem.n_beta,
                           scf::reduce_overlap<R>(now.overlap, first.options.overlap_eigenvalue));
        Squared<R> least = spaces.front();
        for (const Squared<R>& x : spaces) {
            least.value = math::min(least.value, x.value);
            least.budget = math::max(least.budget, x.budget);
        }
        return least;
    }
    // The largest mixing of the summary against that of the calculation above.
    void check_largest_mixing() const {
        const auto found = store->later_evaluations().mixing;
        check(found.has_value() == largest_mixing.has_value(), name() + ": largest mixing");
        if (found)
            shares<R>().at_most("largest mixing", R(*found * *found - largest_mixing->value),
                                largest_mixing->budget, name());
    }

  private:
    static std::size_t at(Index number) { return static_cast<std::size_t>(number - 1); }
};

template <class F> std::string message(F&& f, ErrorKind kind, std::string_view location) {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location() == location,
              std::string("another kind or location: ") + e.what() + " at '" + e.location() + "'");
        return e.what();
    }
    check(false, "not refused");
    return "";
}
inline void contains(const std::string& text, const std::string& part) {
    check(text.find(part) != std::string::npos, "wanted: " + part + "; found: " + text);
}
inline std::size_t count(const std::string& text, const std::string& part) {
    std::size_t n = 0;
    for (std::size_t at = text.find(part); at != std::string::npos; at = text.find(part, at + 1))
        ++n;
    return n;
}

} // namespace mahoqc::app::test

#endif
