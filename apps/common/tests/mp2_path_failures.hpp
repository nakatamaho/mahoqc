#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_PATH_FAILURES_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_PATH_FAILURES_HPP

// Failures of a later evaluation by planted faults, and what evaluator and function refuse.
#include "mp2_path_exchange.hpp"
#include "mp2_path_run.hpp"

namespace mahoqc::app::test {

// A fault of evaluation 2 and what must be reported; `last`: the last call that is made.
struct Failure {
    const char* fault;
    ErrorKind kind;
    std::string_view location;
    std::string wanted;
    const char* last;
};
inline const std::vector<Failure>& failure_list() {
    static const std::vector<Failure> list{
        {"scf", not_converged, "", "SCF", "scf"},
        {"reference", numerical_failure, "", "achieved orbital gradient", "reference"},
        {"memory", invalid_input, "mp2.memory_mib", "phase needs at least", "reference"},
        {"energy", numerical_failure, "", "MP2", "energy"},
        {"densities", numerical_failure, "", "MP2 densities: nonfinite", "densities"},
        {"check", numerical_failure, "", "MP2 density check", "densities"},
        {"response", not_converged, "", "did not converge", "response"},
        {"contraction", numerical_failure, "", "is not finite", "contraction"},
        {"scale", numerical_failure, "", "MP2 path: nonfinite scale of the energy", "contraction"},
        // Two faults: the earlier step is reported.
        {"scf reference", not_converged, "", "SCF", "scf"},
        {"reference memory", numerical_failure, "", "achieved orbital gradient", "reference"},
        {"densities response", numerical_failure, "", "MP2 densities: nonfinite", "densities"}};
    return list;
}
template <RealScalar R> void check_last_call(const Run<R>& run, const Failure& f) {
    check(!plants.calls.empty() &&
              plants.calls.back() == std::pair<Index, std::string>{2, f.last} &&
              run.store->rows().size() == 1,
          std::string(f.fault) + ": the step of the failure, or a row of a failed evaluation");
}
// The start sets of both kinds with one common orbital: they lose a rank together.
template <RealScalar R> void lose_rank(FirstEvaluation<R>& state, const Point<R>&) {
    set_column(state.sets[0].active, 0, state.sets[0].frozen, 0);
}
inline const std::string lost_rank = "The carried occupied orbitals lose rank";

template <RealScalar R> void failures() {
    const Recipe recipe = lithium_hydride();
    for (const Failure& f : failure_list()) {
        plants = {};
        plants.at[2] = f.fault;
        Run<R> path(recipe, 1);
        const std::string found = message(
            [&] { (void)path.evaluator->evaluate(path.geometry(2), 1); }, f.kind, f.location);
        contains(found, f.wanted);
        check(count(found, "Evaluation ") == 0, std::string(f.fault) + ": a prefix");
        check_last_call(path, f);
    }
}
// The order at the places where two faults meet: carried sets, SCF, exchange; and evaluation 1.
template <RealScalar R> void failures_in_order() {
    const Recipe recipe = lithium_hydride();
    // Both sets together lose a rank: before the SCF, which would fail as well.
    {
        plants = {};
        plants.at[2] = "scf";
        Run<R> path(recipe, 1, false, lose_rank<R>);
        contains(message([&] { (void)path.evaluator->evaluate(path.geometry(2), 1); },
                         numerical_failure, ""),
                 lost_rank);
        check(plants.called(2, "carry sets") && !plants.called(2, "scf"),
              "an SCF before the sets are carried");
    }
    // The scale of evaluation 1.
    plants = {};
    plants.at[1] = "scale";
    contains(message([&] { Run<R> path(recipe, 1); }, numerical_failure, ""),
             "MP2 path: nonfinite scale of the energy");

    // The exchange between the plan and the amplitudes.
    const auto with_exchange = [&](const char* fault, ErrorKind kind, std::string_view location) {
        plants = {};
        plants.at[2] = fault;
        Run<R> path(recipe, 1, false, [](FirstEvaluation<R>& state, const Point<R>&) {
            swap_columns(state.sets[0].frozen, 0, state.sets[0].active, 0);
        });
        return message([&] { (void)path.evaluator->evaluate(path.geometry(1), 1); }, kind,
                       location);
    };
    contains(with_exchange("reference", numerical_failure, ""), "achieved orbital gradient");
    contains(with_exchange("memory", invalid_input, "mp2.memory_mib"), "phase needs at least");
    (void)exchange_text<R>(with_exchange("energy", numerical_failure, ""), "alpha");
}
// Before the function is called, at its core, and what the evaluator is given.
template <RealScalar R> void failures_outside() {
    const Recipe recipe = lithium_hydride();
    // A core that cannot be separated at a later geometry: the levels of two helium atoms far
    // apart.
    plants = {};
    Run<R> pair(helium_pair("3"), 1);
    const Recipe apart = helium_pair("40");
    const std::string found = message(
        [&] {
            (void)pair.evaluator->evaluate(
                geometry_of(Point<R>::molecule_of(apart, positions<R>(apart))), 1);
        },
        invalid_input, "mp2.frozen_core");
    contains(found, "frozen boundary 1 gap=");
    check(!plants.called(2, "energy"), "an amplitude after a refused core");

    // The retained rank, before SCF and function: H4 with one more mode at a longer distance.
    plants = {};
    Run<R> chain(hydrogens(rohf), 1);
    Matrix<R> longer = geometry_of(chain.first.molecule);
    for (Index a = 0; a < 4; ++a)
        longer(2, a) *= R(3);
    contains(message([&] { (void)chain.evaluator->evaluate(longer, 1); }, numerical_failure, ""),
             "retained overlap rank changed");
    check(chain.log->calls.size() == 1, "the function is called after a change of the rank");

    // The parts of the settings that belong together.
    plants = {};
    const Run<R> good(recipe, 1);
    const auto build = [&](const auto& change) {
        return [&, change] {
            auto settings = good.settings();
            auto state = Run<R>(recipe, 1).again();
            change(settings, state);
            (void)scf_gradient::HartreeFockEvaluator<R>(std::move(settings), std::move(state));
        };
    };
    build([](auto&, auto&) {})();
    for (const auto& change : std::initializer_list<
             std::function<void(scf_gradient::EvaluatorSettings<R>&, FirstEvaluation<R>&)>>{
             [](auto& s, auto&) { s.method = nullptr; },
             [](auto& s, auto&) { s.gradient_noise.reset(); },
             [](auto&, auto& f) { f.sets.clear(); },
             [](auto& s, auto&) {
                 s.method = nullptr;
                 s.gradient_noise.reset();
             }})
        contains(message(build(change), internal_error, ""), "come together");
    contains(message(build([](auto&, auto& f) { f.sets.push_back({}); }), internal_error, ""),
             "do not divide");
    contains(message(build([](auto&, auto& f) {
                         std::swap(f.sets[0].frozen, f.sets[0].active);
                         f.sets[0].active = Matrix<R>();
                     }),
                     internal_error, ""),
             "do not divide");
    // Sets of a later evaluation that do not divide the occupied orbitals.
    for (const std::function<void(MethodEvaluation<R>&)>& change :
         std::initializer_list<std::function<void(MethodEvaluation<R>&)>>{
             [](auto& x) { x.sets.clear(); }, [](auto& x) { x.sets.push_back({}); },
             [](auto& x) { x.sets[0].active = Matrix<R>(); },
             [](auto& x) { x.sets[0].frozen = Matrix<R>(1, 1); }}) {
        plants = {};
        Run<R> path(hydrogen_pair(), 0);
        *path.spoil = [&](Index number, MethodEvaluation<R>& x) {
            if (number == 2)
                change(x);
        };
        contains(message([&] { (void)path.evaluator->evaluate(path.geometry(1), 1); },
                         internal_error, ""),
                 "do not divide");
        check(!plants.called(2, "continuity"), "the overlap after sets that do not fit");
    }
    // What the function is given: a start with its orbitals, for the same spins and the same cut.
    const Point<R>& p = good.first;
    const auto given = [&](std::optional<Index> start,
                           const std::vector<std::optional<OrbitalSets<R>>>& carried) {
        return [&, start, carried = std::span<const std::optional<OrbitalSets<R>>>(carried)] {
            (void)good.method()(
                {2, start, p.gradient, p.options, p.reduction, nullptr, nullptr, carried});
        };
    };
    std::vector<std::optional<OrbitalSets<R>>> none, wrong(1), spins(2);
    contains(message(given(1, none), internal_error, ""), "a start without its orbitals");
    contains(message(given(1, wrong), internal_error, ""), "another cut");
    contains(message(given(1, spins), internal_error, ""), "other spins");
    auto order_two = good.options;
    order_two.run.max_order = 2;
    contains(message([&] { (void)mp2_path_method<R>(order_two, good.store); }, internal_error, ""),
             "MP2 path");
    contains(message([&] { (void)mp2_path_method<R>(good.options, nullptr); }, internal_error, ""),
             "MP2 path");
}

// The same faults through both drivers: kind and location stay, and the text gets one prefix.
template <RealScalar R> void failures_in_drivers(bool of_optimizer) {
    plants = {};
    Run<R> run(lithium_hydride(), 1);
    const auto fails = [&](const std::string& fault, bool rank, ErrorKind kind,
                           std::string_view location, const std::string& wanted) {
        plants = {};
        plants.at[2] = fault;
        auto state = run.again();
        if (rank)
            lose_rank(state, run.first);
        const std::string found =
            of_optimizer ? message(
                               [&, provider = run.optimizer(std::move(state))] {
                                   (void)optimization::optimize<R>(
                                       provider, optimization::default_settings<R>(), std::nullopt);
                               },
                               kind, location)
                         : message(
                               [&, provider = run.hessian(std::move(state))] {
                                   (void)frequencies::finite_difference_hessian<R>(
                                       provider, frequencies::default_step<R>());
                               },
                               kind, location);
        contains(found, wanted);
        check(found.starts_with(of_optimizer ? trial_prefix : displaced_prefix) &&
                  count(found, "Evaluation ") == 1,
              fault + ": the prefix: " + found);
    };
    for (const Failure& f : failure_list()) {
        fails(f.fault, false, f.kind, f.location, f.wanted);
        check_last_call(run, f);
    }
    fails("scf", true, numerical_failure, "", lost_rank);
}

} // namespace mahoqc::app::test

#endif
