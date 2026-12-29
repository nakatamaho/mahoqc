#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_PATH_EXCHANGE_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_PATH_EXCHANGE_HPP

// Exchange of frozen and active orbitals: by hand, through both drivers, and in a molecule.
#include "mp2_path_run.hpp"

namespace mahoqc::app::test {

template <RealScalar R> void swap_columns(Matrix<R>& a, Index i, Matrix<R>& b, Index j) {
    for (Index m = 0; m < a.rows(); ++m)
        std::swap(a(m, i), b(m, j));
}
template <RealScalar R> void set_column(Matrix<R>& a, Index i, const Matrix<R>& from, Index j) {
    for (Index m = 0; m < a.rows(); ++m)
        a(m, i) = from(m, j);
}

// The value in the message of an exchange, and the spin that it names.
template <RealScalar R> R exchange_text(const std::string& found, const std::string& spin) {
    const std::string before =
        "Frozen and active orbitals of spin " + spin + " were exchanged (overlap ";
    contains(found, before);
    contains(found, " above 1/sqrt(2))");
    const std::size_t from = found.find(before) + before.size();
    const R value = parse_decimal<R>(found.substr(from, found.find(' ', from) - from));
    check(value > R(1) / math::sqrt(R(2)) && value < R(11) / R(10), "the overlap of an exchange");
    return value;
}

// Three parts, for the time with sanitizers: turns inside the sets and a loss to the virtual space;
// exchanges; exchanges that one block alone sees.
enum class Part { turned, swapped, sides };
template <RealScalar R> void exchange(const Recipe& recipe, Index core, Part part) {
    const std::string what = std::string(scalar_traits<R>::name) + " " + recipe.name + " " +
                             method_name(recipe.method) + ", core " + std::to_string(core);
    using Sets = std::vector<OrbitalSets<R>>;
    const auto ran =
        [&](const std::function<void(Sets&, FirstEvaluation<R>&, const Point<R>&)>& change) {
            plants = {};
            auto run = std::make_unique<Run<R>>(recipe, core, false,
                                                [&](FirstEvaluation<R>& state, const Point<R>& p) {
                                                    change(state.sets, state, p);
                                                });
            return run;
        };
    const Matrix<R> geometry =
        moved(geometry_of(Point<R>::molecule_of(recipe, positions<R>(recipe))), 2);
    const bool closed = recipe.method == rhf;
    R least(1); // of the values that are refused
    // Through the evaluator, before any amplitude.
    const auto refused = [&](const auto& change, const std::string& spin) {
        const auto run = ran(change);
        const R value = exchange_text<R>(
            message([&] { (void)run->evaluator->evaluate(geometry, 1); }, numerical_failure, ""),
            spin);
        least = math::min(least, value);
        check(plants.called(2, "reference") && !plants.called(2, "energy") &&
                  !plants.called(2, "densities") && run->store->rows().size() == 1,
              what + ": an amplitude before the exchange is reported");
        check(plants.called(2, "scf") && !plants.called(2, "continuity"),
              what + ": the overlap of the whole space before the exchange is reported");
    };
    // An orbital that is not occupied in the spin.
    const auto empty_orbital = [](const Point<R>& p, std::size_t s) {
        const Matrix<R>& c = s == 1 && p.result.unrestricted
                                 ? p.result.unrestricted->coefficients_beta
                                 : p.result.coefficients;
        const Index n = s == 0 ? p.problem.n_alpha : p.problem.n_beta;
        Matrix<R> out(c.rows(), 1);
        set_column(out, 0, c, c.columns() > n + 1 ? n + 1 : n);
        return out;
    };
    if (part == Part::sides) {
        for (std::size_t s = 0; s < (closed ? 1U : 2U); ++s) {
            const std::string spin = s == 0 ? "alpha" : "beta";
            refused( // the old active set holds the new frozen orbital, the old frozen one nothing
                [&](Sets& sets, auto&, const Point<R>& p) {
                    set_column(sets[s].active, 0, sets[s].frozen, 0);
                    set_column(sets[s].frozen, 0, empty_orbital(p, s), 0);
                },
                spin);
            refused( // the other way round
                [&](Sets& sets, auto&, const Point<R>& p) {
                    set_column(sets[s].frozen, 0, sets[s].active, 0);
                    set_column(sets[s].active, 0, empty_orbital(p, s), 0);
                },
                spin);
        }
        std::cout << what << ": one block alone, smallest overlap refused " << text(least) << '\n';
        return;
    }
    if (part == Part::swapped) {
        const auto exchanged = [](OrbitalSets<R>& sets) {
            swap_columns(sets.frozen, 0, sets.active, sets.active.columns() - 1);
        };
        refused([&](Sets& sets, auto&, auto&) { exchanged(sets[0]); }, "alpha");
        if (!closed) {
            refused([&](Sets& sets, auto&, auto&) { exchanged(sets[1]); }, "beta");
            refused(
                [&](Sets& sets, auto&, auto&) {
                    exchanged(sets[0]);
                    exchanged(sets[1]);
                },
                "alpha");
        }
        std::cout << what << ": smallest overlap refused " << text(least) << '\n';
        return;
    }

    const auto plain = ran([](Sets&, auto&, auto&) {});
    const auto unchanged = plain->evaluate(geometry, 1);
    const R off = math::sqrt(
        R(R(64) * math::from_integer<R>(geometry.columns() * 8) * scalar_traits<R>::epsilon()));

    // Turned among themselves: nothing changes but rounding of the mixing.
    const std::unique_ptr<Run<R>> turned = ran([](Sets& sets, auto&, auto&) {
        const R c = R(3) / R(5), s = R(4) / R(5);
        for (auto& [frozen, active] : sets)
            for (Matrix<R>* m : {&frozen, &active})
                for (Index j = 0; j + 1 < m->columns(); ++j)
                    for (Index i = 0; i < m->rows(); ++i) {
                        const R a = (*m)(i, j), b = (*m)(i, j + 1);
                        (*m)(i, j) = c * b + s * a;
                        (*m)(i, j + 1) = c * a - s * b;
                    }
    });
    check(same_evaluation(turned->evaluate(geometry, 1), unchanged),
          what + ": turns inside the sets change the evaluation");
    for (std::size_t s = 0; s < 2; ++s) {
        const auto &a = plain->store->rows()[1].mixing[s], &b = turned->store->rows()[1].mixing[s];
        check(a.has_value() && b.has_value() && math::abs(R(*a - *b)) <= off,
              what + ": turns inside the sets change the mixing");
    }

    // The whole space loses its highest orbital to an empty one: no exchange, and the overlap of
    // the whole space is small. The SCF starts from it as well.
    const auto lost = [&](FirstEvaluation<R>& state, Sets& sets, const Point<R>& p) {
        const Matrix<R> other = empty_orbital(p, 0);
        const Index n = state.occupied.columns();
        // The active orbitals of alpha are its last columns for these molecules without symmetry.
        set_column(sets[0].active, sets[0].active.columns() - 1, other, 0);
        set_column(state.occupied, n - 1, other, 0);
    };
    std::string loss;
    if (closed) {
        const auto run = ran([&](Sets& sets, auto& state, const auto& p) { lost(state, sets, p); });
        const auto found = run->evaluate(geometry, 1);
        check(*found.continuity < R(1) / R(2) && *run->store->rows()[1].mixing[0] < R(1) / R(2),
              what + ": a loss to the virtual space, continuity " + text(*found.continuity) +
                  ", mixing " + text(*run->store->rows()[1].mixing[0]));
        check(math::abs(R(found.energy - unchanged.energy)) <=
                  R(16) * plain->first.options.energy_change,
              what + ": the SCF of the lost orbital ends in another state");
        loss = ", continuity of a loss " + text(*found.continuity) + " with mixing " +
               text(*run->store->rows()[1].mixing[0]);
        // Both together: the exchange is reported.
        refused(
            [&](Sets& sets, auto& state, const auto& p) {
                lost(state, sets, p);
                swap_columns(sets[0].frozen, 0, sets[0].active, 0);
            },
            "alpha");
    }
    std::cout << what << ": mixing of the step " << text(*plain->store->rows()[1].mixing[0]) << loss
              << '\n';
}

// Through the optimizer and the Hessian: warnings, errors and their prefix, once.
template <RealScalar R> void exchange_in_drivers() {
    const Recipe recipe = lithium_hydride();
    const auto change = [](bool swapped, bool lost) {
        return [=](FirstEvaluation<R>& state, const Point<R>& p) {
            if (swapped)
                swap_columns(state.sets[0].frozen, 0, state.sets[0].active, 0);
            if (lost)
                set_column(state.occupied, 1, p.result.coefficients, 3);
        };
    };
    for (const bool lost : {false, true}) {
        // Evaluators that have not seen their first point: the driver asks for it.
        plants = {};
        Run<R> run(recipe, 1);
        auto state = run.again();
        change(true, lost)(state, run.first);
        const auto optimizer = run.optimizer(std::move(state));
        const std::string found = message(
            [&] {
                (void)optimization::optimize<R>(optimizer, optimization::default_settings<R>(),
                                                std::nullopt);
            },
            numerical_failure, "");
        (void)exchange_text<R>(found, "alpha");
        check(found.starts_with(trial_prefix) && count(found, "Evaluation ") == 1,
              "the prefix of the optimizer: " + found);

        state = run.again();
        change(true, lost)(state, run.first);
        const auto hessian = run.hessian(std::move(state));
        const std::string other = message(
            [&] {
                (void)frequencies::finite_difference_hessian<R>(hessian,
                                                                frequencies::default_step<R>());
            },
            numerical_failure, "");
        (void)exchange_text<R>(other, "alpha");
        check(other.starts_with(displaced_prefix) && count(other, "Evaluation ") == 1,
              "the prefix of the Hessian: " + other);
    }
    // The loss alone: a warning of the optimizer, an error of the Hessian.
    plants = {};
    Run<R> run(recipe, 1);
    auto state = run.again();
    change(false, true)(state, run.first);
    const auto outcome = optimization::optimize<R>(
        run.optimizer(std::move(state)), optimization::default_settings<R>(), std::nullopt);
    check(std::ranges::any_of(outcome.warnings,
                              [](const std::string& w) {
                                  return w.find("below 1/sqrt(2) at evaluation 2") !=
                                         std::string::npos;
                              }),
          "the warning on the branch");
    state = run.again();
    change(false, true)(state, run.first);
    const auto hessian = run.hessian(std::move(state));
    contains(message(
                 [&] {
                     (void)frequencies::finite_difference_hessian<R>(
                         hessian, frequencies::default_step<R>());
                 },
                 numerical_failure, ""),
             "branch overlap");
}

// The two occupied orbitals change places: a proton moves from one helium atom to another. The
// levels come near and do not cross; the gap on the way is printed.
template <RealScalar R> void proton() {
    plants = {};
    Run<R> path(proton_between("-0.5"), 1);
    const auto at = [&](const char* z) {
        return geometry_of(
            Point<R>::molecule_of(proton_between(z), positions<R>(proton_between(z))));
    };
    const auto near = path.evaluate(at("-0.4"), 1);
    const R small = *path.store->rows()[1].mixing[0];
    check(small < R(1) / R(4), "He2H+: a step on one side, mixing " + text(small));
    const std::string found =
        message([&] { (void)path.evaluator->evaluate(at("0.4"), 2); }, numerical_failure, "");
    (void)exchange_text<R>(found, "alpha");
    // The whole space stays: without the cut the step is an ordinary one.
    Run<R> whole(proton_between("-0.4"), 0);
    const auto across = whole.evaluate(at("0.4"), 1);
    check(*across.continuity > R(9) / R(10), "He2H+: the whole space changed as well");
    const auto gap = [](const char* z) -> R {
        const auto r = proton_between(z);
        const Point<R> p(r, positions<R>(r));
        return p.result.orbital_energies(1) - p.result.orbital_energies(0);
    };
    const R middle = gap("0"), side = gap("0.4");
    check(middle > R(0) && middle < side / R(4), "He2H+: the levels in the middle");
    std::cout << scalar_traits<R>::name << " He2H+: gap of the occupied levels " << text(side)
              << " at 0.4 bohr and " << text(middle) << " in the middle\n";
    std::cout << scalar_traits<R>::name << " He2H+: mixing " << text(small) << " on one side, then "
              << found << "; continuity " << text(*across.continuity) << ", energy on one side "
              << text(near.energy) << '\n';
}

} // namespace mahoqc::app::test

#endif
