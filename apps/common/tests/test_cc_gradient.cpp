// The gradient of CCSD and CCSD(T) for a converged determinant (common/cc_gradient.hpp), the parts
// of docs/verification/cc-gradients.md, "Part D", that run every time:
//   h4         four hydrogens against differences of energies, one component, binary128
//   dropped    the same with a dropped overlap mode, CCSD
//   references one closed shell as RHF in both forms, as UHF and as ROHF, binary128
//   corrected  the orders of the errors of E_raw and E_rc in displaced amplitudes, binary128
//   returned   the corrected energy of the run at residuals above the rounding, 256 bits
//   cases      binary64: both forms, symmetry, the reference of the run, the source in the
//              multipliers, the memory, the threshold of the response, the order of the errors,
//              spaces without an excitation or a triple, the checks
#include "cc_gradient_points.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>
#include <memory>

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::app::test;
using enum ErrorKind;
using enum scf::Method;
using cc::GradientModel;
using enum cc::GradientModel;
using cc::Spin;

template <class F>
void reject(F&& f, std::string_view text_, ErrorKind kind, std::string_view location = "") {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location() == location &&
                  std::string_view(e.what()).find(text_) != std::string_view::npos,
              "wanted: " + std::string(text_) + "; found: " + e.what());
        return;
    }
    check(false, "not refused: " + std::string(text_));
}

template <RealScalar R> R apart(const Matrix<R>& a, const Matrix<R>& b) {
    check(a.rows() == b.rows() && a.columns() == b.columns(), "matrices of different shapes");
    R most(0);
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < a.rows(); ++p)
            most = math::max(most, R(math::abs(R(a(p, q) - b(p, q)))));
    return most;
}

// ---- one closed shell in four calculations --------------------------------------------------

template <RealScalar R> void references(const std::string& data) {
    const Recipe closed = planned_molecule("h4", rhf, data);
    Recipe split = closed, open = closed;
    split.method = uhf;
    open.method = rohf;
    const Point<R> a(closed, positions<R>(closed), false, true),
        b(split, positions<R>(split), false, true), c(open, positions<R>(open), false, true);
    for (const GradientModel model : both_models) {
        auto options = tight_options(a, model, 0);
        const auto wanted = cc_gradient_run<R>(point_of(a), options);
        options.formulation = cc::Formulation::spin_orbital;
        const auto blocks = cc_gradient_run<R>(point_of(a), options),
                   unrestricted = cc_gradient_run<R>(point_of(b), tight_options(b, model, 0)),
                   common = cc_gradient_run<R>(point_of(c), tight_options(c, model, 0));
        check(wanted.reference.active.space.closed_shell &&
                  !blocks.reference.active.space.closed_shell && blocks.response.spin_summed &&
                  !unrestricted.response.spin_summed && common.reference.full.spins.size() == 2,
              "the forms of the four calculations");
        for (const auto& [name, run] :
             {std::pair{"spin blocks", &blocks}, std::pair{"UHF", &unrestricted},
              std::pair{"ROHF", &common}}) {
            const R gradient = apart(run->gradient.total, wanted.gradient.total),
                    energy = math::abs(R(run->corrected_energy - wanted.corrected_energy));
            std::cout << name_of(model) << ", " << name << " against RHF: gradient "
                      << text(gradient) << ", E_rc " << text(energy) << std::endl;
            check(gradient <= floor_of_differences<R>() && energy <= floor_of_differences<R>(),
                  std::string(name) + ": another gradient than that of RHF");
        }
        check(largest(wanted.gradient.total) > R(1) / R(1000), "a gradient that shows nothing");
    }
}

// ---- the corrected energy -------------------------------------------------------------------

// t + kappa d for a fixed array d with the symmetry of amplitudes and without a pattern.
template <RealScalar R>
cc::Amplitudes<R> displaced(const cc::Amplitudes<R>& t, const R& kappa, int seed) {
    const bool closed = t.closed_shell();
    const auto a = t.counts(Spin::alpha), b = t.counts(Spin::beta);
    cc::Amplitudes<R> out = closed ? cc::Amplitudes<R>(a) : cc::Amplitudes<R>(a, b);
    const auto draw = [&](Index i, Index j) -> R {
        return R(static_cast<int>((seed * i * i + 5 * j * j + 3 * i * j + 7 * i + j) % 13) - 6) /
               R(16);
    };
    for (const Spin s : {Spin::alpha, Spin::beta}) {
        if (closed && s == Spin::beta)
            continue;
        const auto& from = t.singles(s);
        for (Index i = 0; i < from.columns(); ++i)
            for (Index p = 0; p < from.rows(); ++p)
                out.singles(s)(p, i) = from(p, i) + kappa * draw(p + 1, i + 2);
    }
    for (const auto& [s, u] :
         {std::pair{Spin::alpha, Spin::alpha}, std::pair{Spin::beta, Spin::beta},
          std::pair{Spin::alpha, Spin::beta}}) {
        if (closed && s == u)
            continue;
        const auto& from = t.doubles(s, u);
        auto& to = out.doubles(s, u);
        for (Index j = 0; j < from.dimension(3); ++j)
            for (Index i = 0; i < from.dimension(2); ++i)
                for (Index q = 0; q < from.dimension(1); ++q)
                    for (Index p = 0; p < from.dimension(0); ++p) {
                        const Index x = p + 11 * i, y = q + 11 * j;
                        R d = draw(x, y);
                        if (closed)
                            d += draw(y, x);
                        if (s == u) // both antisymmetries, exactly
                            d = draw(x, y) + draw(y, x) - draw(q + 11 * i, p + 11 * j) -
                                draw(p + 11 * j, q + 11 * i);
                        to(p, q, i, j) = from(p, q, i, j) + kappa * d;
                    }
    }
    return out;
}

template <RealScalar R> void corrected(const std::string& data) {
    for (const scf::Method method : {rhf, uhf, rohf}) {
        const Recipe r = planned_molecule(method == rhf ? "h4" : "h4-triplet", method, data);
        const Point<R> p(r, positions<R>(r), false, true);
        for (const GradientModel model : both_models) {
            auto options = tight_options(p, model, 0);
            options.max_order = 2; // the run keeps t and lambda
            const auto run = cc_gradient_run<R>(point_of(p), options);
            const auto& space = run.reference.active.space;
            const cc::AoBackend<R> backend(run.reference.active.one_body.view(), p.problem.eri);
            const auto& kept = run.order_two.value();
            // E_raw and E_rc of displaced amplitudes and multipliers.
            const auto energies = [&](const R& kappa) -> std::array<R, 2> {
                const auto t = displaced(kept.amplitudes, kappa, 2),
                           lambda = displaced(kept.multipliers, kappa, 3);
                R raw = cc::residual<R>(space, backend, t).energy.total();
                if (model == ccsd_t)
                    raw += cc::triples_derivative<R>(space, backend, t, cc::WeightStorage::averaged,
                                                     Index{1} << 40, 0, R(cc::pass_limit_factor))
                               .correction;
                return {raw, R(raw + cc::residual_term<R>(space, backend, t, lambda).energy)};
            };
            const auto exact = energies(R(0));
            std::array<std::array<R, 2>, 2> error;
            for (std::size_t k = 0; k < 2; ++k) {
                const std::array<R, 2> x =
                    energies(math::integer_power(R(2), Index(k == 0 ? -10 : -20)));
                for (std::size_t e = 0; e < 2; ++e)
                    error[k][e] = math::abs(R(x[e] - exact[e]));
            }
            const R raw = error[0][0] / error[1][0], rc = error[0][1] / error[1][1];
            std::cout << (method == rhf   ? "RHF, "
                          : method == uhf ? "UHF, "
                                          : "ROHF, ")
                      << name_of(model) << ": errors of E_raw " << text(error[0][0]) << ' '
                      << text(error[1][0]) << ", of E_rc " << text(error[0][1]) << ' '
                      << text(error[1][1]) << ", ratios " << text(raw) << ' ' << text(rc)
                      << std::endl;
            const auto within = [](const R& ratio, Index power) -> bool {
                const R wanted = math::integer_power(R(2), power);
                return math::abs(R(ratio - wanted)) <= wanted / R(10);
            };
            check(within(raw, 10), "E_raw has no error of first order in the amplitudes");
            check(within(rc, 20), "E_rc has no error of second order in the amplitudes");
        }
    }
}

// The corrected energy that a run returns, with residuals of the amplitudes and of the orbitals far
// above the rounding and far apart: it must lack both errors of first order, against an energy
// without multipliers or response. This sees both terms and their signs. The default threshold of
// the SCF is the loosest one that a reference accepts; with 256 bits it is far enough above the
// rounding.
template <RealScalar R> void returned(scf::Method method) {
    Recipe r = planned_molecule(method == rhf ? "h4" : "h4-triplet", method, "");
    r.basis.clear(); // five functions without contractions, for the time
    for (const Index atom : {0, 1, 2, 3}) {
        r.shells.push_back({atom, 0, {"0.4"}, {"1"}});
        if (atom == 0)
            r.shells.push_back({atom, 0, {"1.3"}, {"1"}});
    }
    const Point<R> loose(r, positions<R>(r));
    Point<R> tight(r, positions<R>(r), false, true);
    auto options = tight_options(tight, ccsd_t, 0);
    // Tighter still: the iteration of `loose` can end below the usual tight thresholds.
    tight.options.orbital_gradient = tight.options.energy_change =
        math::integer_power(R(2), Index(-232));
    tight.result = Point<R>::solved(tight.problem, tight.options, tight.exchange);
    const R exact = cc_energies(tight, options).total[1];
    options.amplitudes.residual = options.multiplier_residual = parse_decimal<R>("1e-40");
    options.amplitudes.energy_change = R(1);
    const auto run = cc_gradient_run<R>(point_of(loose), options);
    const R one = math::abs(run.residual.energy), two = math::abs(run.response.energy_correction),
            raw = math::abs(R(run.total - exact)), rc = math::abs(R(run.corrected_energy - exact));
    std::cout << r.name << ": terms " << text(run.residual.energy) << ' '
              << text(run.response.energy_correction) << ", error of E_raw " << text(raw)
              << ", of E_rc " << text(rc) << std::endl;
    check(math::min(one, two) > parse_decimal<R>("1e-69") && raw > one / R(2),
          r.name + ": no error to correct");
    check(rc <= math::min(one, two) / R(10), r.name + ": the corrected energy of the run");
}

// ---- cases in binary64 ----------------------------------------------------------------------

using R = std::type_identity_t<Binary64>;
using Options = CcGradientOptions<R>;

// Both forms with the default thresholds: two runs, each with an error of a few thresholds.
void forms(CheckShares<R>& shares) {
    const Recipe r = water();
    const Point<R> p(r);
    for (const Index core : {0, 1})
        for (const GradientModel model : both_models) {
            auto o = default_options(p, model, core);
            const auto a = cc_gradient_run<R>(point_of(p), o);
            o.formulation = cc::Formulation::spin_orbital;
            const auto b = cc_gradient_run<R>(point_of(p), o);
            shares.add(a);
            shares.add(b);
            const R sum = p.options.orbital_gradient + o.response_threshold +
                          o.amplitudes.residual + o.multiplier_residual,
                    off = apart(a.gradient.total, b.gradient.total);
            std::cout << "water, core " << core << ", " << name_of(model)
                      << ", closed shell against spin blocks: " << text(off) << " of "
                      << text(R(R(10) * sum)) << '\n';
            check(off <= R(10) * sum, "the forms of a closed shell");
            check(a.gradient.warnings.empty() && b.gradient.warnings.empty(), "a warning");
        }
}

// The reference of the run against make_reference and the reference of the second-order energy.
void full_reference() {
    for (const auto& [recipe, core] :
         {std::pair{water(), 1}, std::pair{amidogen(uhf), 1}, std::pair{amidogen(rohf), 1}}) {
        const Point<R> p(recipe);
        const auto found = cc::make_gradient_reference<R>(p.problem, p.options, p.result,
                                                          cc::Formulation::automatic, core, {});
        const auto active = cc::make_reference<R>(p.problem, p.options, p.result,
                                                  cc::Formulation::automatic, core, {});
        const auto wanted = posthf::make_spin_reference<R>(
            {p.problem, p.result, p.options, nullptr, nullptr}, core);
        const std::string what = recipe.name + ", reference";
        const auto same = [&](const Matrix<R>& a, const Matrix<R>& b) {
            check(a.rows() == b.rows() && a.columns() == b.columns() && apart(a, b) == R(0),
                  what + ": another matrix");
        };
        const auto equal = [&](const linalg::Vector<R>& a, const linalg::Vector<R>& b) {
            check(a.size() == b.size(), what + ": energies");
            for (Index i = 0; i < a.size(); ++i)
                check(a(i) == b(i), what + ": energies");
        };
        for (std::size_t s = 0; s < 2; ++s) {
            const auto &x = found.active.space.spins[s], &y = active.space.spins[s];
            same(x.occupied, y.occupied);
            same(x.virtuals, y.virtuals);
            same(x.fock, y.fock);
            same(x.frozen_density, y.frozen_density);
            equal(x.energies, y.energies);
        }
        same(found.active.one_body, active.one_body);
        const auto& full = found.full;
        check(full.method == wanted.method && full.spin_summed == wanted.spin_summed &&
                  full.spins.size() == wanted.spins.size() &&
                  full.common.closed == wanted.common.closed &&
                  full.common.open == wanted.common.open &&
                  full.common.virtuals == wanted.common.virtuals &&
                  full.measured.orbital_gradient == wanted.measured.orbital_gradient &&
                  full.measured.gap == active.space.gap_limit && full.measured.metric == R(0),
              what + ": form");
        same(full.common.coefficients, wanted.common.coefficients);
        for (std::size_t s = 0; s < full.spins.size(); ++s) {
            const auto &x = full.spins[s], &y = wanted.spins[s];
            same(x.rotation, y.rotation);
            same(x.coefficients, y.coefficients);
            same(x.fock, y.fock);
            same(x.density, y.density);
            same(x.fock_ao, y.fock_ao);
            equal(x.energies, y.energies);
            check(x.occupied == y.occupied && x.frozen == y.frozen && x.active == y.active &&
                      x.labels.size() == y.labels.size(),
                  what + ": lists");
        }
    }
}

// The multipliers of the run solve the equations with the source of the triples and no others:
// correlated_densities could not see that it is missing. Order one and two give one gradient.
void source(CheckShares<R>& shares) {
    for (const Recipe& recipe : {water(), amidogen(uhf), amidogen(rohf)}) {
        const Point<R> p(recipe);
        auto o = default_options(p, ccsd_t, 1);
        const auto one = cc_gradient_run<R>(point_of(p), o);
        o.max_order = 2;
        const auto run = cc_gradient_run<R>(point_of(p), o);
        shares.add(run);
        check(!one.order_two && run.order_two &&
                  run.order_two->weights.storage() == cc::WeightStorage::full,
              recipe.name + ": what a run keeps");
        const R off = apart(one.gradient.total, run.gradient.total);
        check(off <= R(1) / R(1000000000000), recipe.name + ": averaged and full weights");
        const auto& space = run.reference.active.space;
        const cc::AoBackend<R> backend(run.reference.active.one_body.view(), p.problem.eri);
        const CcOrderTwoData<R>& kept = *run.order_two;
        const auto triples =
            cc::triples_derivative<R>(space, backend, kept.amplitudes, cc::WeightStorage::averaged,
                                      Index{1} << 40, 0, R(cc::pass_limit_factor));
        const auto residual = [&](const cc::Amplitudes<R>* given) -> R {
            const auto eta = cc::multiplier_residual<R>(space, backend, kept.amplitudes,
                                                        kept.multipliers, given);
            return cc::summarize<R>(eta, run.reference.active, 0).doubles_norm;
        };
        const R with = residual(&triples.source), without = residual(nullptr);
        std::cout << recipe.name << ": doubles of eta with the source " << text(with)
                  << ", without it " << text(without) << '\n';
        check(with < o.multiplier_residual && without > R(1000) * o.multiplier_residual,
              recipe.name + ": the multipliers without the source of the triples");
        // The records of the run, and one with a part of Theta left out.
        std::size_t traces = 0, energies = 0;
        for (const auto& c : run.checks) {
            traces += c.check == "trace";
            energies += c.check == "energy_one";
        }
        check(energies == 2 && traces == 2 * run.reference.full.spins.size() &&
                  run.checks.front().matrix == "unrelaxed" &&
                  run.checks.back().check == "occupations",
              recipe.name + ": the checks of a run");
        const auto d = cc::over_all_orbitals<R>(
            cc::correlated_densities<R>(space, backend, kept.amplitudes, kept.multipliers,
                                        kept.blocks, nullptr, Index{1} << 40, 0),
            run.reference.full);
        const cc::CcDensityMatrices<R> matrices(run.reference, p.problem, p.reduction);
        const std::vector<posthf::DensityCheck<R>> records =
            matrices.check_one(posthf::DensityKind::unrelaxed, d.correction, d.theta,
                               {run.total - p.result.total, run.residual.energy, R(0),
                                cc::sum_of_magnitudes<R>(kept.amplitudes),
                                cc::sum_of_magnitudes<R>(kept.multipliers), R(0)});
        check(!records.back().passed() && records.back().check == "energy_one",
              recipe.name + ": energy_one without the triples in the densities");
    }
}

// With the point group: compensated sums, forbidden amplitudes and multipliers, covariance.
void symmetric(CheckShares<R>& shares) {
    for (const scf::Method method : {rhf, rohf}) {
        const Recipe r = symmetric_recipe(method);
        const Point<R> on(r, positions<R>(r), true);
        Positions<R> projected;
        for (const auto& nucleus : on.molecule.nuclei())
            projected.push_back(nucleus.position);
        const Point<R> off(r, projected);
        const auto o = default_options(on, ccsd_t, 1);
        const auto a = cc_gradient_run<R>(point_of(on), o),
                   b = cc_gradient_run<R>(point_of(off), o);
        shares.add(a);
        const R sum = on.options.orbital_gradient + o.response_threshold + o.amplitudes.residual +
                      o.multiplier_residual;
        check(a.forbidden && a.forbidden_multipliers && !b.forbidden && !b.forbidden_multipliers &&
                  a.gradient.diagnostics.symmetry_defect && a.response.measured.species_relaxed,
              r.name + ": what symmetry adds");
        const R distance = apart(a.gradient.total, b.gradient.total);
        std::cout << r.name << " with symmetry: gradients apart by " << text(distance)
                  << ", forbidden multipliers " << text(a.forbidden_multipliers->singles) << ' '
                  << text(a.forbidden_multipliers->doubles) << '\n';
        check(distance <= R(10) * sum, r.name + ": symmetry changes the gradient");
    }
}

// The limit accepts or refuses at the largest phase, before anything is calculated, and changes no
// number.
void memory() {
    const Recipe r = amidogen(uhf);
    const Point<R> p(r);
    for (const GradientModel model : both_models)
        for (const Index diis : {4, 8}) {
            auto o = default_options(p, model, 0);
            o.amplitudes.diis_size = diis;
            std::optional<cc::GradientPlan> plan;
            const auto wanted =
                cc_gradient_run<R>(point_of(p), o, [&](const CcGradientRun<R>& run) {
                    check(run.amplitude_history.empty() && run.gradient.total.columns() == 0,
                          "the plan comes after a calculation");
                    plan = run.plan;
                });
            const auto [name, bytes] = plan.value().largest();
            std::cout << name_of(model) << ", history of " << diis << ": " << name << " needs "
                      << bytes << " bytes\n";
            o.amplitudes.memory_limit = bytes;
            check(apart(cc_gradient_run<R>(point_of(p), o).gradient.total, wanted.gradient.total) ==
                      R(0),
                  "the gradient depends on the limit");
            o.amplitudes.memory_limit = bytes - 1;
            bool planned = false;
            reject(
                [&] {
                    (void)cc_gradient_run<R>(point_of(p), o,
                                             [&](const CcGradientRun<R>&) { planned = true; });
                },
                "CC " + std::string(name) + " phase needs " + std::to_string(bytes) +
                    " bytes and the limit is " + std::to_string(bytes - 1),
                invalid_input, "cc.memory_mib");
            check(!planned, "the plan is refused too late");
        }
}

// The threshold of the response is used as it is given, looser or tighter than the default.
void response_threshold() {
    const Point<R> p(water());
    auto o = default_options(p, ccsd_t, 1);
    const R standard = o.response_threshold;
    for (const R& wanted : {R(1) / R(10000), R(standard / R(4))}) {
        o.response_threshold = wanted;
        o.response_iterations = 200;
        const auto x = cc_gradient_run<R>(point_of(p), o).response.response;
        check(x.threshold == wanted && x.residual <= wanted, "another threshold of the response");
        if (wanted < standard)
            continue;
        check(x.residual > standard, "the looser threshold shows nothing");
        // With as many steps the default is not reached.
        o.response_iterations = x.iterations;
        (void)cc_gradient_run<R>(point_of(p), o);
        o.response_threshold = standard;
        reject([&] { (void)cc_gradient_run<R>(point_of(p), o); }, "Orbital response",
               not_converged);
    }
}

// The order of the steps decides between two errors.
void errors() {
    // Energies of the two passes that differ in the last digit. Both sums are compensated, so that
    // some molecules give one number.
    std::unique_ptr<Point<R>> found;
    Index core = 0;
    for (const auto& [recipe, frozen] :
         {std::pair{amidogen(uhf), 0}, std::pair{amidogen(uhf), 1}, std::pair{amidogen(rohf), 1},
          std::pair{hydroxyl(uhf), 0}, std::pair{hydroxyl(rohf), 0}}) {
        core = frozen;
        found = std::make_unique<Point<R>>(recipe);
        const CcGradientRun<R> good =
            cc_gradient_run<R>(point_of(*found), default_options(*found, ccsd_t, core));
        if (good.triples->second_energy != good.triples->correction)
            break;
        found.reset();
    }
    check(found != nullptr, "the two energies of the triples are equal: no case");
    const Point<R>& p = *found;
    const auto run = [&](const Options& o) {
        return [&p, o] { (void)cc_gradient_run<R>(point_of(p), o); };
    };
    // A limit of zero for the passes, and multipliers that would not converge: the passes end the
    // run, no multiplier is calculated.
    auto o = default_options(p, ccsd_t, core);
    o.multiplier_iterations = 1;
    reject(run(o), "CC multipliers did not converge after 1 evaluations", not_converged);
    o.pass_factor = R(0);
    reject(run(o), "summed over holes and over particles", numerical_failure);
    // Everything wrong at once: each error is repaired and the next one appears.
    o.amplitudes.max_iterations = 2;
    o.response_iterations = 1;
    auto all = o;
    all.formulation = cc::Formulation::closed_shell;
    all.frozen_core = 5;
    all.amplitudes.memory_limit = 1;
    auto broken = scf::reduce_overlap<R>(p.problem.overlap, p.options.overlap_eigenvalue);
    broken.spectrum(0) += R(1);
    const CorrelatedPoint<R> other{p.gradient, p.options, broken};
    const auto elsewhere = [&] { (void)cc_gradient_run<R>(other, all); };
    reject(elsewhere, "closed-shell", invalid_input, "cc.formulation");
    all.formulation = cc::Formulation::automatic;
    reject(elsewhere, "frozen core of 5", invalid_input, "cc.frozen_core");
    all.frozen_core = core;
    reject(elsewhere, "CC gradient: another overlap", internal_error);
    reject(run(all), "phase needs", invalid_input, "cc.memory_mib");
    all.amplitudes.memory_limit = o.amplitudes.memory_limit;
    reject(run(all), "CCSD did not converge after 2 evaluations", not_converged);
    all.amplitudes.max_iterations = 100;
    reject(run(all), "summed over holes and over particles", numerical_failure);
    all.pass_factor = Options{}.pass_factor;
    reject(run(all), "CC multipliers did not converge", not_converged);
    all.multiplier_iterations = 100;
    reject(run(all), "Orbital response", not_converged);
    all.response_iterations = 200;
    run(all)();
    all.max_order = 3;
    reject(run(all), "another order", internal_error);
}

// Two hydrogens with one orbital each have no triple, He in one orbital no excitation; H4+ with
// ROHF and one pair frozen has singles alone.
void small_spaces(CheckShares<R>& shares) {
    for (const cc::Formulation form :
         {cc::Formulation::closed_shell, cc::Formulation::spin_orbital}) {
        Recipe two;
        two.name = "H2";
        two.elements = {"H", "H"};
        two.positions = {{"0", "0.125", "0"}, {"0.25", "0", "1.375"}};
        two.shells = {{0, 0, {"0.9"}, {"1"}}, {0, 0, {"0.2"}, {"1"}}, {1, 0, {"0.4"}, {"1"}}};
        const Point<R> p(two);
        auto o = default_options(p, ccsd, 0);
        o.formulation = form;
        const auto a = cc_gradient_run<R>(point_of(p), o);
        o.model = ccsd_t;
        const auto b = cc_gradient_run<R>(point_of(p), o);
        check(b.triples && b.triples->correction == R(0) && !b.triples->smallest_denominator &&
                  b.plan.triples == 0 && a.total == b.total &&
                  a.corrected_energy == b.corrected_energy &&
                  apart(a.gradient.total, b.gradient.total) == R(0) &&
                  largest(a.gradient.total) > R(1) / R(1000),
              "two electrons: CCSD(T) is not CCSD");
        shares.add(a);

        Recipe one;
        one.name = "He2";
        one.elements = {"He", "He"};
        one.positions = {{"0", "0", "0"}, {"0.5", "0.25", "2.5"}};
        one.shells = {{0, 0, {"0.9"}, {"1"}}, {1, 0, {"1.1"}, {"1"}}};
        const Point<R> full(one);
        for (const GradientModel model : both_models) {
            auto q = default_options(full, model, 0);
            q.formulation = form;
            q.amplitudes.memory_limit = 0; // nothing is needed
            const auto x = cc_gradient_run<R>(point_of(full), q);
            const auto hf = scf_gradient::hf_gradient<R>(full.gradient);
            check(x.amplitude_history.empty() && x.multiplier_history.empty() &&
                      x.residual.residual == R(0) && x.residual.energy == R(0) &&
                      x.total == full.result.total && x.corrected_energy == x.total &&
                      x.plan.largest().bytes == 0 && apart(x.gradient.total, hf.total) == R(0),
                  "no excitation: not the gradient of Hartree-Fock");
        }
    }
    Recipe cation = hydrogens(rohf); // a dropped mode as well
    const Point<R> p(cation);
    const auto x = cc_gradient_run<R>(point_of(p), default_options(p, ccsd_t, 1));
    check(x.correlation.same_spin == R(0) && x.correlation.opposite_spin == R(0) &&
              x.correlation.singles != R(0) && x.triples->correction == R(0) &&
              x.gradient.truncation.columns() == 4 && largest(x.gradient.truncation) > R(0),
          "one active electron with a dropped mode");
    shares.add(x);
}
} // namespace

// Usage: test_cc_gradient DATA_DIRECTORY MODE
// with MODE h4:rhf|h4:uhf|h4:rohf|dropped|references|corrected|returned:METHOD|cases
int main(int argc, char** argv) {
    try {
        check(argc == 3, "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string data = argv[1], mode = argv[2];
        if (mode == "cases") {
            CheckShares<R> shares;
            forms(shares);
            full_reference();
            source(shares);
            symmetric(shares);
            memory();
            response_threshold();
            errors();
            small_spaces(shares);
            shares.print();
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        if (mode.starts_with("returned:")) {
            returned<std::type_identity_t<MultiPrecision>>(mode.ends_with(":rhf")   ? rhf
                                                           : mode.ends_with(":uhf") ? uhf
                                                                                    : rohf);
            return 0;
        }
#endif
#if defined(MAHOQC_ENABLE_BINARY128)
        using W = std::type_identity_t<Binary128>;
        if (mode == "references") {
            references<W>(data);
            return 0;
        }
        if (mode == "corrected") {
            corrected<W>(data);
            return 0;
        }
        if (mode == "dropped") {
            CcCenter<W> center(hydrogens(rhf), 0, {ccsd});
            center.shares.print();
            center.difference(0, 2);
            return 0;
        }
        const scf::Method method = mode == "h4:rhf"    ? rhf
                                   : mode == "h4:uhf"  ? uhf
                                   : mode == "h4:rohf" ? rohf
                                                       : throw std::runtime_error("no such mode");
        const Recipe r = planned_molecule(method == rhf ? "h4" : "h4-triplet", method, data);
        CcCenter<W> center(r, 0, {both_models.begin(), both_models.end()});
        center.shares.print();
        center.difference(0, 0);
#else
        check(false, "no such mode without binary128");
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
