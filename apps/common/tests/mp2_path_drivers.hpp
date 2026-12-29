#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_PATH_DRIVERS_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_PATH_DRIVERS_HPP

// Whole runs of the optimizer and of the finite-difference Hessian, symmetry, and the memory of
// displaced points.
#include "mp2_path_points.hpp"
#include "mp2_path_records.hpp"
#include "mp2_path_run.hpp"

namespace mahoqc::app::test {

// An optimization whose first step is much too long: refused trials, and the record of the final
// evaluation at the end. Returns the number of the first refused trial and that of the final one.
template <RealScalar R> std::pair<Index, Index> optimization_with_refusal(Run<R>& run) {
    const std::string what = run.name() + ", optimization";
    auto state = run.again();
    auto settings = optimization::default_settings<R>();
    const R noise = *run.settings().gradient_noise;
    settings.max_force = math::max(settings.max_force, noise);
    settings.rms_force = math::max(settings.rms_force, noise);
    settings.initial_hessian_scale = R(1) / R(32);
    settings.initial_trust_radius = settings.max_trust_radius = R(2);
    const auto outcome =
        optimization::optimize<R>(run.optimizer(std::move(state)), settings, std::nullopt);
    const auto& rows = run.store->rows();
    check(rows.size() == outcome.iterations.size() && run.log->calls.size() == rows.size(),
          what + ": one call and one row for each evaluation, the first one included");
    Index accepted = 0, refused = 0, first_refused = 0;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& row = outcome.iterations[i];
        check(row.iteration == rows[i].number &&
                  row.energy == R(rows[i].total + rows[i].energy_correction) &&
                  rows[i].start == (i == 0 ? std::nullopt : std::optional{accepted}),
              what + ": energy or start of evaluation " + std::to_string(i + 1));
        run.check_order(row.iteration, 0);
        // The guess, the sets and the measures of every step from the accepted point.
        if (i > 0)
            run.check_later(row.iteration, accepted, row.branch_overlap, row.inner_iterations);
        if (row.accepted)
            accepted = row.iteration;
        else if (++refused == 1)
            first_refused = row.iteration;
    }
    run.check_largest_mixing();
    check(refused > 0, what + ": no trial was refused");
    const Mp2GradientRun<R>* last = run.store->run(outcome.final_evaluation_number);
    check(accepted == outcome.final_evaluation_number && last != nullptr &&
              last->corrected_energy == outcome.final_evaluation.energy &&
              same_matrix(last->gradient.total, outcome.final_evaluation.gradient),
          what + ": the record of the final evaluation");
    // Threshold, numbers and flags of the response: those of the numbered evaluation.
    const auto& response = last->response.response;
    const Mp2PathRow<R>& row = rows.at(static_cast<std::size_t>(accepted - 1));
    check(response.threshold ==
                  math::min(run.options.run.response_threshold,
                            response_gradient::default_response_options<R>().threshold) &&
              response.residual == row.response_residual &&
              response.iterations == row.response_iterations &&
              response.negative_curvature == row.negative_curvature &&
              response.near_singular == row.near_singular,
          what + ": the response of the final evaluation");
    for (const auto& [flag, text] : {std::pair{&Mp2PathRow<R>::negative_curvature, &negative_text},
                                     {&Mp2PathRow<R>::near_singular, &singular_text}})
        check(std::ranges::count(outcome.warnings, *text) ==
                  (std::ranges::any_of(rows, flag) ? 1 : 0),
              what + ": the warning on observations");
    std::cout << what << ": " << rows.size() << " evaluations, " << refused
              << " refused, largest component " << text(outcome.final_measures.max_force)
              << ", largest mixing "
              << (run.store->later_evaluations().mixing
                      ? text(*run.store->later_evaluations().mixing)
                      : std::string("none"))
              << '\n';
    return {first_refused, accepted};
}
template <RealScalar R> void optimization_with_refusal(const Recipe& recipe, Index core) {
    plants = {};
    Run<R> run(recipe, core);
    (void)optimization_with_refusal(run);
}

// Observations planted at one evaluation of a driver: the final point alone or a refused trial
// alone; of a Hessian the reference alone, a displaced point alone.
template <RealScalar R> void observed_optimizer(bool at_the_end) {
    plants = {};
    Run<R> run(hydrogen_pair(), 0);
    const auto [refused, last] = optimization_with_refusal(run);
    const Index number = at_the_end ? last : refused;
    plants = {};
    plants.at[number] = "negative";
    check(optimization_with_refusal(run) == std::pair{refused, last},
          "an observation changes the optimization");
    for (const auto& row : run.store->rows())
        check(row.negative_curvature == (row.number == number) && !row.near_singular,
              "the flags of the rows of an optimization");
}
template <RealScalar R> void observed_hessian() {
    plants = {};
    Run<R> run(hydrogen_pair(), 0);
    for (const Index number : {Index{1}, Index{5}}) {
        plants = {};
        plants.at[number] = "negative singular";
        const auto provider = run.hessian(run.again());
        const auto h =
            frequencies::finite_difference_hessian<R>(provider, frequencies::default_step<R>());
        const auto later = run.store->later_evaluations();
        const auto& reference = run.store->run(1)->response.response;
        const bool displaced = number > 1;
        check(std::ranges::count(h.warnings, negative_text) == 1 &&
                  std::ranges::count(h.warnings, singular_text) == 1 &&
                  later.negative_curvature_points == (displaced ? 1 : 0) &&
                  later.near_singular_points == (displaced ? 1 : 0) &&
                  reference.negative_curvature != displaced && reference.near_singular != displaced,
              "observations of a Hessian at evaluation " + std::to_string(number));
    }
}

// Symmetry in every evaluation, as in an optimization, against runs without it.
template <RealScalar R> void symmetry_on(const Recipe& recipe) {
    const std::string what = std::string(scalar_traits<R>::name) + " " + recipe.name + " " +
                             method_name(recipe.method) + " with symmetry";
    plants = {};
    Run<R> path(recipe, 1, true);
    Matrix<R> geometry = geometry_of(path.first.molecule); // a symmetric stretch
    const optimization::SymmetryConstraint<R> constraint =
        scf_gradient::symmetry_constraint<R>(*path.first.group, geometry.columns());
    const Index n = 3 * geometry.columns();
    for (Index i = 0; i < n; ++i) {
        R sum(0);
        for (Index j = 0; j < n; ++j)
            sum += constraint.projector(i, j) * R(j % 4 - 1) / R(32);
        geometry(i % 3, i / 3) += sum;
    }
    path.check_order(1, 0);
    compare_run<R>(view(path.first), path, 1, path.first_evaluation, what + ", evaluation 1");
    check(path.first_evaluation.symmetry_defect.has_value(), what + ": no defect at evaluation 1");
    const auto got = path.evaluate(geometry, 1);
    check(std::ssize(path.log->solved.at(2).guess->labels[0]) == path.first.problem.n_alpha,
          what + ": the guess has no labels");
    const Mp2GradientRun<R>& run = *path.store->run(2);
    check(got.symmetry_defect.has_value() &&
              got.symmetry_defect == run.gradient.diagnostics.symmetry_defect &&
              !run.reference.spins[0].labels.empty() &&
              run.response.measured.species_relaxed.has_value() && *got.continuity > R(9) / R(10),
          what + ": the adaptation of the geometry is not handed over");
    const Point<R> plain(recipe, positions_of(geometry));
    const auto own = mp2_gradient_run<R>(view(plain), path.options.run);
    check(math::abs(R(got.energy - own.corrected_energy)) <= R(16) * plain.options.energy_change,
          what + ": a run without it, apart by " + text(R(got.energy - own.corrected_energy)));
    std::cout << what << ": defect over its gate "
              << text(R(*got.symmetry_defect / run.gradient.covariance_gate)) << ", mixing "
              << text(*path.store->rows()[1].mixing[0]) << '\n';
}

// The reference of a Hessian refuses a limit that is too small for the displaced points.
// The own plan or that of the other phases can need more: for open shells it is the densities, and
// the plan of the energy without symmetry is compared all the same.
template <RealScalar R> void displaced_memory(const Recipe& recipe) {
    plants = {};
    quotients.molecule = std::string(scalar_traits<R>::name) + " " + recipe.name + " " +
                         method_name(recipe.method) + ", with and without symmetry";
    const Point<R> p(recipe, positions<R>(recipe), true);
    const auto options = with<R>(1);
    const auto run = mp2_gradient_run<R>(view(p), options);
    const Mp2GradientPlan bare = plan_without_symmetry<R>(view(p), run);
    // The same determinant without its labels, and a calculation without symmetry.
    const Point<R> plain(recipe, positions<R>(recipe));
    const Mp2GradientPlan wanted = mp2_gradient_run<R>(view(plain), options).plan;
    check(bare.energy == wanted.energy && bare.densities == wanted.densities &&
              bare.contraction == wanted.contraction && bare.order_two == 0 &&
              bare.densities == run.plan.densities && bare.energy > run.plan.energy,
          "the plan of the displaced points");
    const Mp2GradientPlan same =
        plan_without_symmetry<R>(view(plain), mp2_gradient_run<R>(view(plain), options));
    check(same.energy == wanted.energy, "the plan of a reference without symmetry");
    const Index own = std::max({run.plan.energy, run.plan.densities, run.plan.contraction}),
                most = std::max({bare.energy, bare.densities, bare.contraction});
    std::cout << scalar_traits<R>::name << " " << recipe.name << " " << method_name(recipe.method)
              << ": energy phase " << run.plan.energy << " bytes with and " << bare.energy
              << " without symmetry, others " << run.plan.densities << ", " << run.plan.contraction
              << '\n';
    const auto evaluate = [&](Index bytes, bool later) {
        plants = {};
        plants.limit_bytes = bytes;
        plants.evaluation = 1;
        Mp2PathOptions<R> x{options, later};
        (void)mp2_path_method<R>(x, std::make_shared<Mp2PathStore<R>>())({1,
                                                                          std::nullopt,
                                                                          p.gradient,
                                                                          p.options,
                                                                          p.reduction,
                                                                          p.adaptation(),
                                                                          &*p.catalogue,
                                                                          {}});
    };
    evaluate(most, true);
    check(plants.called(1, "contraction"), "the limit of the displaced points is enough");
    const std::string least = " phase needs at least ",
                      whom = " bytes for the displaced points, which run without symmetry";
    if (most > own) {
        const std::string found =
            message([&] { evaluate(most - 1, true); }, invalid_input, "mp2.memory_mib");
        contains(found, "MP2 energy" + least + std::to_string(most) + whom);
        check(!plants.called(1, "energy"), "an amplitude before the plan of the displaced points");
        evaluate(most - 1, false); // an optimization keeps the symmetry
    }
    const std::string found =
        message([&] { evaluate(own - 1, true); }, invalid_input, "mp2.memory_mib");
    contains(found, least + std::to_string(own) + " bytes");
    check(found.find("displaced") == std::string::npos, "the own plan comes first");
    check((most > own) == (recipe.method == rhf),
          "the phase that needs most with and without symmetry");
}

// Small Hessians with their gates, one start for all points.
template <RealScalar R> void hessian(const Recipe& recipe, Index core, bool symmetric = false) {
    const std::string what = std::string(scalar_traits<R>::name) + " " + recipe.name + " " +
                             method_name(recipe.method) +
                             (symmetric ? ", symmetric reference" : "") + ", Hessian";
    plants = {};
    Run<R> run(recipe, core, symmetric);
    auto state = run.again();
    const auto h = frequencies::finite_difference_hessian<R>(run.hessian(std::move(state)),
                                                             frequencies::default_step<R>());
    const Index points = 6 * std::ssize(run.first.molecule.nuclei());
    check(std::ssize(run.store->rows()) == points + 1 && std::ssize(run.log->calls) == points + 1,
          what + ": one call for each evaluation");
    Index scf_steps = 0;
    R least(1); // of the returned numbers; the driver keeps the smallest
    for (const auto& row : run.store->rows()) {
        check(row.start == (row.number == 1 ? std::nullopt : std::optional<Index>{1}),
              what + ": another start than the reference");
        run.check_order(row.number, 0);
        scf_steps += row.number > 1 ? run.log->solved.at(row.number).iterations : 0;
        if (row.number > 1)
            least = math::min(least, run.own_continuity_of(row.number, 1).value);
    }
    check(h.total_iterations == scf_steps, what + ": the steps of the SCF");
    shares<R>().at_most("continuity", R(*h.min_branch_overlap * *h.min_branch_overlap - least),
                        run.own_continuity_of(2, 1).budget, what);
    check(run.store->run(1) != nullptr && run.store->run(2) == nullptr &&
              run.store->run(points + 1) != nullptr &&
              h.reference.energy == run.store->run(1)->corrected_energy,
          what + ": the record of the reference");
    std::cout << what << ": largest ratios " << text(h.max_slope_ratio) << " and "
              << text(h.max_curvature_ratio) << ", largest mixing "
              << text(run.store->later_evaluations().mixing.value_or(R(0))) << '\n';
    // Only the reference has the symmetry.
    check(run.store->run(1)->reference.spins[0].labels.empty() != symmetric &&
              run.store->run(points + 1)->reference.spins[0].labels.empty(),
          what + ": the symmetry of the points");
    // A reference without the correlation part.
    state = run.again();
    state.energy = run.first.result.total;
    state.gradient = scf_gradient::hf_gradient<R>(run.first.gradient).total.clone();
    const auto provider = run.hessian(std::move(state));
    contains(message(
                 [&] {
                     (void)frequencies::finite_difference_hessian<R>(
                         provider, frequencies::default_step<R>());
                 },
                 numerical_failure, ""),
             "failed consistency check");
}

} // namespace mahoqc::app::test

#endif
