#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_PATH_POINTS_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_PATH_POINTS_HPP

// Both kinds of evaluations against the common function, and the numbers of small steps.
#include "mp2_path_run.hpp"

namespace mahoqc::app::test {

// The sum of |2 z f| of RHF and UHF from the returned matrices, that of |2 z g| of ROHF from the
// solution and the conditions of a second calculation.
template <RealScalar R>
void magnitude_of_terms(const Mp2GradientRun<R>& run, const scf::ScfProblem<R>& problem,
                        const Mp2GradientOptions<R>& options, const std::string& what) {
    R sum(0), size(0);
    Index terms = 0;
    const auto add = [&](const R& term) {
        sum += term;
        size += math::abs(term);
        ++terms;
    };
    if (run.reference.method == rohf) {
        if (!run.reference.spins[0].labels.empty())
            return; // the second calculation knows no symmetry
        const auto orbitals = response_view(run.reference);
        const auto densities = response_view(run.densities);
        const response_gradient::test::CommonRun<R> parts(
            orbitals, densities, problem, run.response.truncation.has_value(),
            {options.response_threshold, options.response_iterations, false}, run.response, what);
        for (Index x = 0; x < parts.z().size(); ++x)
            add(R(2) * parts.z()(x) * parts.equation.common()->conditions()(x));
    } else {
        for (std::size_t s = 0; s < run.reference.spins.size(); ++s) {
            const auto& spin = run.reference.spins[s];
            for (Index i = 0; i < spin.occupied; ++i)
                for (Index a = spin.occupied; a < spin.energies.size(); ++a)
                    add(R(2) * run.response.relaxed[s](a, i) * spin.fock(a, i));
        }
    }
    const R limit = R(4) * math::from_integer<R>(terms + 1) * scalar_traits<R>::epsilon() * size;
    check(math::abs(R(run.response.correction_magnitude - size)) <= limit &&
              math::abs(R(run.response.energy_correction - sum)) <= limit &&
              // Singles alone can be so small in binary32 that the solution is exactly zero.
              (size > R(0) ? run.energy.correlation != R(0)
                           : run.energy.correlation == R(0) || run.reference.method == rohf),
          what + ": the sum of the magnitudes of the terms " +
              text(run.response.correction_magnitude) + ", wanted " + text(size) + ", correction " +
              text(run.response.energy_correction) + ", wanted " + text(sum) + ", correlation " +
              text(run.energy.correlation));
}

// One evaluation against mp2_gradient_run with the SCF that the evaluator found, bit for bit, and
// against its formula for S.
template <RealScalar R>
void compare_run(const Mp2GradientPoint<R>& point, const Run<R>& path, Index number,
                 const optimization::Evaluation<R>& got, const std::string& what) {
    const auto run = mp2_gradient_run<R>(point, path.options.run);
    const Mp2PathRow<R>& row = path.store->rows().at(static_cast<std::size_t>(number - 1));
    std::vector<std::string> texts = run.gradient.warnings; // OH has a null vector
    if (run.response.response.negative_curvature)
        texts.emplace_back(path_negative_curvature_warning);
    if (run.response.response.near_singular)
        texts.emplace_back(path_near_singular_warning);
    check(got.energy == run.corrected_energy && same_matrix(got.gradient, run.gradient.total) &&
              got.symmetry_defect == run.gradient.diagnostics.symmetry_defect &&
              got.warnings == texts,
          what + ": energy, gradient or warnings are not those of the common function");
    const auto& r = run.response.response;
    check(
        row.number == number && row.scf_total == point.gradient.result.total &&
            row.total == run.energy.total &&
            row.energy_correction == run.response.energy_correction &&
            row.condition_residual == run.response.measured.coupling &&
            row.response_iterations == r.iterations && row.residual_checks == r.residual_checks &&
            row.response_residual == r.residual && row.largest_multiplier == r.largest_multiplier &&
            row.negative_curvature == r.negative_curvature && row.near_singular == r.near_singular,
        what + ": the row of the diagnostics");
    // S by its formula; the addends in another order.
    const auto& scf = point.gradient.result;
    const R scale = run.response.correction_magnitude +
                    (run.energy.open_shell ? R(math::abs(run.energy.open_shell->singles)) : R(0)) +
                    math::abs(run.energy.opposite_spin) + math::abs(run.energy.same_spin) +
                    scf.nuclear_repulsion + math::abs(scf.two_electron) +
                    math::abs(scf.one_electron);
    check(math::abs(R(got.energy_scale - scale)) <= R(8) * scalar_traits<R>::epsilon() * scale &&
              got.energy_scale >= math::abs(got.energy),
          what + ": the energy scale");
    magnitude_of_terms<R>(run, point.gradient.integrals, path.options.run, what);
}

template <RealScalar R> void points(const Recipe& recipe, Index core) {
    const std::string what = std::string(scalar_traits<R>::name) + " " + recipe.name + " " +
                             method_name(recipe.method) + ", core " + std::to_string(core);
    plants = {};
    Run<R> path(recipe, core);
    path.check_order(1, 0);
    const std::vector<Call<R>>& calls = path.log->calls;
    check(calls.size() == 1 && !calls[0].start && calls[0].carried.empty(), what + ": first call");
    compare_run<R>(view(path.first), path, 1, path.first_evaluation, what + ", evaluation 1");

    const Matrix<R> geometry = path.geometry(1);
    const auto second = path.evaluate(geometry, 1);
    const auto* record = path.evaluator->record(2);
    check(calls.size() == 2 && calls[1].number == 2 && calls[1].start == Index{1} &&
              path.store->rows().size() == 2 && record != nullptr && !record->gradient,
          what + ": one call for each evaluation");
    const Point<R> fresh(recipe, positions_of(geometry));
    const scf_gradient::GradientProblem<R> problem{fresh.molecule,
                                                   fresh.set,
                                                   recipe.kind,
                                                   fresh.problem,
                                                   record->result,
                                                   recipe.method,
                                                   fresh.options.overlap_eigenvalue,
                                                   nullptr,
                                                   false};
    compare_run<R>({problem, fresh.options, fresh.reduction, nullptr, nullptr}, path, 2, second,
                   what + ", evaluation 2");
    // A calculation of its own at this geometry, from the default start.
    const auto own = mp2_gradient_run<R>(view(fresh), path.options.run);
    const R noise =
        mp2_gradient_noise<R>(fresh.options.orbital_gradient, path.options.run.response_threshold);
    R apart(0);
    for (Index a = 0; a < geometry.columns(); ++a)
        for (Index d = 0; d < 3; ++d)
            apart =
                math::max(apart, R(math::abs(R(second.gradient(d, a) - own.gradient.total(d, a)))));
    check(math::abs(R(second.energy - own.corrected_energy)) <=
                  R(16) * fresh.options.energy_change &&
              apart <= R(4) * noise,
          what + ": a calculation of its own, apart by " +
              text(R(second.energy - own.corrected_energy)) + " and " + text(apart));

    // The sets: semicanonical orbitals of the run, both kinds, and the mixing of a small step.
    const auto& reference = path.store->run(2)->reference;
    check(calls[1].sets.size() == reference.spins.size() &&
              calls[1].carried.size() == reference.spins.size(),
          what + ": sets of each spin");
    std::string mixings;
    for (std::size_t s = 0; s < reference.spins.size(); ++s) {
        const auto& spin = reference.spins[s];
        check(same_matrix(calls[1].sets[s].frozen, chosen(spin.coefficients, spin.frozen)) &&
                  same_matrix(calls[1].sets[s].active, chosen(spin.coefficients, spin.active)),
              what + ": the orbitals of the sets");
        const auto& mixing = path.store->rows()[1].mixing[s];
        const bool cut = core > 0 && core < spin.occupied;
        check(calls[1].carried[s].has_value() == cut && mixing.has_value() == cut &&
                  !path.store->rows()[0].mixing[s],
              what + ": a mixing without a cut, or none with one");
        check(!mixing || *mixing < R(1) / R(4), what + ": the mixing of a small step");
        mixings += " " + (mixing ? text(*mixing) : std::string("none"));
    }
    if (recipe.method == rhf)
        check(path.store->rows()[1].mixing[0] == path.store->rows()[1].mixing[1],
              what + ": both spins of a closed shell");
    std::cout << what << ": E_rc " << text(second.energy) << ", apart by "
              << text(R(apart / (R(4) * noise))) << " and "
              << text(R(math::abs(R(second.energy - own.corrected_energy)) /
                        (R(16) * fresh.options.energy_change)))
              << " of the limits, continuity " << text(*second.continuity) << ", mixing" << mixings
              << '\n';
}

// The evaluator returns the smaller number of two spaces: starts that are turned so that each of
// both limits it. UHF: an occupied orbital of alpha or of beta towards an empty one. ROHF: an open
// orbital towards an empty one, which the closed ones do not see, and a closed orbital towards an
// open one, which all occupied ones together do not see.
template <RealScalar R> void limiting_space(const Recipe& recipe) {
    const bool open = recipe.method == rohf;
    std::string text_of;
    for (const bool second : {false, true}) {
        plants = {};
        Run<R> path(recipe, 1, false, [&](FirstEvaluation<R>& state, const Point<R>& p) {
            const Index alpha = p.problem.n_alpha, beta = p.problem.n_beta;
            Matrix<R>& c = second && !open ? *state.occupied_beta : state.occupied;
            const Matrix<R>& all =
                second && !open ? p.result.unrestricted->coefficients_beta : p.result.coefficients;
            const R cosine = R(12) / R(13), sine = R(5) / R(13);
            const Index i = second && open ? beta - 1 : c.columns() - 1, j = second ? beta : alpha;
            for (Index m = 0; m < c.rows(); ++m) {
                const R x = all(m, i), y = all(m, j);
                c(m, i) = cosine * x + sine * y;
                if (second && open)
                    c(m, j) = cosine * y - sine * x;
            }
        });
        const std::string what = path.name() + (second ? ", second" : ", first") + " space";
        const auto got = path.evaluate(path.geometry(1), 1); // compares the returned number
        const Solved<R>&now = path.log->solved.at(2), &old = path.log->solved.at(1);
        const auto spaces = own_continuity(
            recipe.method, old, now, path.first.problem.n_beta,
            scf::reduce_overlap<R>(now.overlap, path.first.options.overlap_eigenvalue));
        const std::size_t limits = second ? 1 : 0;
        check(spaces.size() == 2 && spaces[limits].value < spaces[1 - limits].value - R(1) / R(16),
              what + ": the other space limits, " + text(spaces[0].value) + " and " +
                  text(spaces[1].value));
        text_of += " " + text(*got.continuity);
    }
    std::cout << scalar_traits<R>::name << " " << recipe.name << " " << method_name(recipe.method)
              << ": continuity limited by the first and by the second space" << text_of << '\n';
}

} // namespace mahoqc::app::test

#endif
