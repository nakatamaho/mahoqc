#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_PATH_RECORDS_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_PATH_RECORDS_HPP

// Starts after a refused trial, the store with its rows and maxima, observations and the noise.
#include "mp2_path_run.hpp"

namespace mahoqc::app::test {

// The texts of the design, written here once more ("Output with "mp2"").
inline const std::string
    negative_text =
        "Negative curvature was observed in the response equation at one or more evaluations. "
        "Inspect the flags of the final or reference point separately; optimization lists the "
        "flags by row and frequencies counts the observations at displaced points. Stability was "
        "not tested.",
    singular_text =
        "The response appears nearly singular at one or more evaluations. Relaxed density matrices "
        "and natural occupations may be nonunique or inaccurate there. A small residual does not "
        "establish the accuracy of the forces.";

template <RealScalar R> void refused_by_hand(const Recipe& recipe, Index core) {
    const std::string what = std::string(scalar_traits<R>::name) + " " + recipe.name + " " +
                             method_name(recipe.method) + ", refused trial";
    plants = {};
    Run<R> path(recipe, core), other(recipe, core);
    const auto far = [&](const Matrix<R>& from) { // a trial that a driver would refuse
        Matrix<R> out = from.clone();
        out(2, out.columns() - 1) += R(3) / R(8);
        return out;
    };
    const Matrix<R> next = path.geometry(1), last = path.geometry(3);
    (void)path.evaluate(far(next), 1);
    check(path.store->run(1) != nullptr && path.store->run(2) != nullptr &&
              same_run(*path.store->run(1), *other.store->run(1)) &&
              !same_run(*path.store->run(1), *path.store->run(2)),
          what + ": the record of the accepted point after the refusal");
    const auto got = path.evaluate(next, 1);
    const auto wanted = other.evaluate(next, 1);
    check(same_evaluation(got, wanted), what + ": the next start is not the accepted point");
    // Guess and sets directly: both kinds of columns that the SCF and the function got.
    const Solved<R>&solved = path.log->solved.at(3), &alone_solved = other.log->solved.at(2);
    check(same_matrix(solved.guess->occupied, alone_solved.guess->occupied) &&
              solved.guess->beta.has_value() == alone_solved.guess->beta.has_value() &&
              (!solved.guess->beta || same_matrix(*solved.guess->beta, *alone_solved.guess->beta)),
          what + ": the guess is not that of the accepted point");
    const Call<R>&call = path.log->calls.at(2), &reference = other.log->calls.at(1);
    check(call.start == Index{1} && path.store->rows()[2].start == Index{1} &&
              path.store->rows()[2].mixing == other.store->rows()[1].mixing,
          what + ": start or mixing of the next evaluation");
    for (std::size_t s = 0; s < call.carried.size(); ++s)
        check(call.carried[s].has_value() == reference.carried[s].has_value() &&
                  (!call.carried[s] || same_sets(*call.carried[s], *reference.carried[s])),
              what + ": the sets are not those of the accepted point");
    check(path.store->run(2) == nullptr && path.evaluator->record(2) == nullptr &&
              path.store->run(1) != nullptr && path.store->run(3) != nullptr,
          what + ": what is kept after the refusal");
    // The same from evaluation 3, whose number is not that of the call before.
    (void)path.evaluate(far(last), 3);
    check(same_run(*path.store->run(3), *other.store->run(2)),
          what + ": the record of a later accepted point after the refusal");
    const auto later = path.evaluate(last, 3), alone = other.evaluate(last, 2);
    check(same_evaluation(later, alone), what + ": the start after another refusal");
    // An evaluation that was released is no start.
    contains(message([&] { (void)path.evaluator->evaluate(last, 4); }, internal_error, ""),
             "unknown start");
    check(path.store->rows().size() == 5, what + ": rows");
}

// Numbers, not matrices, grow with the evaluations.
template <RealScalar R> void kept_records() {
    plants = {};
    Run<R> path(lithium_hydride(), 1);
    const auto alive = [&] {
        Index runs = 0, records = 0;
        for (Index n = 1; n <= std::ssize(path.store->rows()); ++n) {
            runs += path.store->run(n) != nullptr ? 1 : 0;
            records += path.evaluator->record(n) != nullptr ? 1 : 0;
        }
        return std::pair{runs, records};
    };
    (void)path.evaluate(path.geometry(1), 1);
    check(alive() == std::pair<Index, Index>{2, 1}, "the records after two evaluations");
    for (Index n = 3; n <= 10; ++n) {
        (void)path.evaluate(path.geometry(static_cast<int>(n % 4)), n - 1);
        check(alive() == std::pair<Index, Index>{2, 2} && path.store->run(n) != nullptr &&
                  path.store->run(n - 1) != nullptr &&
                  path.store->run(n)->densities.amplitudes.empty(),
              "the records after evaluation " + std::to_string(n));
    }
    check(path.store->rows().size() == 10 && path.log->calls.size() == 10,
          "a row for each evaluation");
    // The maxima leave out evaluation 1.
    const auto later = path.store->later_evaluations();
    Index iterations = 0;
    R residual(0), multiplier(0), correction(0), condition(0);
    for (const Mp2PathRow<R>& row : path.store->rows())
        if (row.start) {
            iterations += row.response_iterations;
            residual = std::max(residual, row.response_residual);
            multiplier = std::max(multiplier, row.largest_multiplier);
            correction = std::max(correction, R(math::abs(row.energy_correction)));
            condition = std::max(condition, row.condition_residual);
        }
    check(later.response_iterations == iterations && later.response_residual == residual &&
              later.largest_multiplier == multiplier && later.energy_correction == correction &&
              later.condition_residual == condition,
          "the maxima over the later evaluations");
    path.check_largest_mixing();
    // Orbitals and sets of the evaluator are one entry for each evaluation: those that were
    // released are no start any more. Each attempt uses up a number, so that this comes last.
    for (Index n = 1; n <= 8; ++n)
        contains(message([&] { (void)path.evaluator->evaluate(path.geometry(1), n); },
                         internal_error, ""),
                 "unknown start");
}

// The summary on numbers of its own, so that evaluation 1 would be seen in every member.
template <RealScalar R> void summary() {
    using Pair = std::array<std::optional<R>, 2>;
    const auto filled = [](std::initializer_list<Pair> mixings) {
        auto store = std::make_unique<Mp2PathStore<R>>();
        Index number = 0;
        for (const Pair& mixing : mixings) {
            ++number;
            const int size = number == 1 ? 100 : number == 3 ? 20 : 12 - static_cast<int>(number);
            const bool flags = number != 3;
            store->begin(number, number == 1 ? std::nullopt : std::optional<Index>{1});
            store->finish({number, std::nullopt, R(1), R(1), R(-size), R(size + 1), Index{size + 2},
                           Index{1}, R(size + 3), R(size + 4), flags, !flags, mixing},
                          {});
        }
        return store;
    };
    const std::optional<R> none;
    const R quarter = R(1) / R(4), eighth = R(1) / R(8);
    const Pair nine{R(9), R(9)};
    const auto alone = filled({nine})->later_evaluations();
    check(alone.response_iterations == 0 && !alone.mixing, "a summary of evaluation 1 alone");
    const auto store = filled({nine, {none, none}, {none, quarter}, {none, eighth}});
    // Sizes 100, 10, 20, 8.
    const Mp2PathSummary<R> x = store->later_evaluations();
    check(x.response_iterations == 12 + 22 + 10 && x.energy_correction == R(20) &&
              x.condition_residual == R(21) && x.response_residual == R(23) &&
              x.largest_multiplier == R(24) && x.negative_curvature_points == 2 &&
              x.near_singular_points == 1,
          "the summary of the later evaluations");
    // The largest mixing over points and spins: a cut in one spin alone, both, in either order; a
    // zero is a mixing, and no cut is none.
    const auto largest = [&](std::initializer_list<Pair> later) {
        return filled(later)->later_evaluations().mixing;
    };
    check(x.mixing == quarter && !largest({nine, {none, none}, {none, none}}) &&
              largest({nine, {none, none}, {eighth, none}, {quarter, none}}) == quarter &&
              largest({nine, {quarter, none}, {eighth, none}}) == quarter &&
              largest({nine, {quarter, eighth}, {eighth, R(0)}}) == quarter &&
              largest({nine, {R(0), eighth}, {eighth, quarter}}) == quarter &&
              largest({nine, {none, R(0)}}) == R(0) && largest({nine, {R(0), none}}) == R(0) &&
              largest({nine, {R(0), R(0)}, {none, none}}) == R(0),
          "the largest mixing over points and spins");
    contains(message([&] { store->begin(4, 1); }, internal_error, ""), "out of order");
    contains(message([&] { store->begin(5, 2); }, internal_error, ""), "out of order");
    contains(message([&] { store->begin(5, std::nullopt); }, internal_error, ""), "out of order");
}

template <RealScalar R> void observations() {
    const Recipe recipe = helium_pair("3");
    const std::string negative = negative_text, singular = singular_text;
    // A run of four evaluations with the third one refused.
    const auto run = [&](const std::map<Index, std::string>& at) {
        plants = {};
        plants.at = {{1, ""}, {2, ""}, {3, ""}, {4, ""}};
        for (const auto& [number, what] : at)
            plants.at[number] = what;
        auto path = std::make_unique<Run<R>>(recipe, 1);
        // Of all four evaluations, as the evaluator returned them.
        std::vector<std::vector<std::string>> texts{path->first_evaluation.warnings};
        for (const auto& [number, start] : {std::pair<Index, Index>{2, 1}, {3, 2}, {4, 2}})
            texts.push_back(
                path->evaluate(path->geometry(static_cast<int>(number)), start).warnings);
        for (std::size_t i = 0; i < 4; ++i) {
            const Mp2PathRow<R>& row = path->store->rows()[i];
            const auto found = at.find(row.number);
            const std::string wanted = found == at.end() ? "" : found->second;
            const bool n = wanted.find("negative") != std::string::npos,
                       s = wanted.find("singular") != std::string::npos;
            check(row.negative_curvature == n && row.near_singular == s,
                  "the flags of evaluation " + std::to_string(row.number));
            std::vector<std::string> expected;
            if (wanted.find("warned") != std::string::npos)
                expected.emplace_back("a warning of the total");
            if (n)
                expected.push_back(negative);
            if (s)
                expected.push_back(singular);
            check(texts[i] == expected, "the warnings of evaluation " + std::to_string(row.number));
        }
        return path;
    };
    const auto counts = [](const Run<R>& path) {
        const auto x = path.store->later_evaluations();
        return std::pair{x.negative_curvature_points, x.near_singular_points};
    };
    using Counts = std::pair<Index, Index>;
    check(counts(*run({})) == Counts{0, 0}, "observations: none");
    const auto first = run({{1, "negative"}}); // the reference alone
    check(counts(*first) == Counts{0, 0}, "observations: the first point alone");
    check(counts(*run({{1, "warned negative singular"}})) == Counts{0, 0},
          "observations: everything at the first point");
    check(counts(*run({{3, "singular"}})) == Counts{0, 1}, "observations: a refused trial alone");
    const auto refused = run({{3, "negative singular"}});
    check(counts(*refused) == Counts{1, 1} &&
              !refused->store->run(4)->response.response.negative_curvature &&
              refused->store->run(3) == nullptr,
          "observations: the final point has its own flags");
    check(
        counts(*run({{2, "negative"}, {3, "negative warned"}, {4, "warned negative singular"}})) ==
            Counts{3, 1},
        "observations: both kinds");
}

template <RealScalar R> void noise() {
    const R scf_default = scf::default_options<R>().orbital_gradient,
            response_default = response_gradient::default_response_options<R>().threshold;
    check(mp2_gradient_noise<R>(scf_default, response_default) ==
                  R(2) * scf_default + R(5) * response_default &&
              mp2_gradient_noise<R>(R(100) * scf_default, R(100) * response_default) ==
                  R(2) * scf_default + R(5) * response_default &&
              mp2_gradient_noise<R>(R(scf_default / R(4)), R(response_default / R(8))) ==
                  R(2) * (scf_default / R(4)) + R(5) * (response_default / R(8)),
          "the scale of the noise");
    plants = {};
    const Run<R> run(lithium_hydride(), 1);
    const R wanted = *run.evaluator->settings().gradient_noise;
    check(scf_gradient::make_optimization_provider<R>(run.evaluator).gradient_noise == wanted &&
              wanted > R(6) * scf_default,
          "the noise of the provider of the optimizer");
    Run<R> other(lithium_hydride(), 1);
    auto state = other.again();
    check(other.hessian(std::move(state)).gradient_noise == wanted,
          "the noise of the provider of the Hessian");
    // Without a method the threshold of the SCF.
    auto plain = other.settings();
    plain.method = nullptr;
    plain.gradient_noise.reset();
    plain.options.orbital_gradient = scf_default / R(2);
    state = other.again();
    state.sets.clear();
    check(scf_gradient::make_optimization_provider<R>(
              std::make_shared<scf_gradient::HartreeFockEvaluator<R>>(plain, std::move(state)))
                  .gradient_noise == scf_default / R(2),
          "the noise without a method");
}

// Without a method the evaluator calls the SCF and its own gradient, and nothing for a method.
template <RealScalar R> void without_method() {
    plants = {};
    Run<R> run(lithium_hydride(), 1);
    auto settings = run.settings();
    settings.method = nullptr;
    settings.gradient_noise.reset();
    auto state = run.again();
    state.sets.clear();
    const auto evaluator = run.hand_over(std::move(settings), std::move(state));
    (void)evaluator->evaluate(geometry_of(run.first.molecule), std::nullopt);
    plants.calls.clear();
    const auto got = evaluator->evaluate(run.geometry(1), 1);
    const auto* record = evaluator->record(2);
    check(plants.calls == std::vector<std::pair<Index, std::string>>{{2, "scf"}, {2, "continuity"}},
          "without a method: other calls");
    check(record && record->gradient && got.energy == record->result.total &&
              same_matrix(got.gradient, record->gradient->total),
          "without a method: energy or gradient");
}

} // namespace mahoqc::app::test

#endif
