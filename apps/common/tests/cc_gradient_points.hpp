#ifndef MAHOQC_APPS_COMMON_TESTS_CC_GRADIENT_POINTS_HPP
#define MAHOQC_APPS_COMMON_TESTS_CC_GRADIENT_POINTS_HPP

// Gradients of CCSD and CCSD(T) at one point against differences of the energies of displaced
// points (docs/verification/cc-gradients.md, "Part D"), for the tests with binary128 and 512 bits.
// The energies are those of mahoqc-cc: a determinant of its own at every point, cc::make_reference
// and cc::solve_with_triples, without a multiplier, density, response or derivative integral.

#include "../cc_gradient.hpp"

#include "mp2_gradient_points.hpp"

#include "mahoqc/cc/triples.hpp"

namespace mahoqc::app::test {

template <RealScalar R> CorrelatedPoint<R> point_of(const Point<R>& p) {
    return {p.gradient, p.options, p.reduction, p.adaptation(),
            p.catalogue ? &*p.catalogue : nullptr};
}
// The defaults of a program.
template <RealScalar R>
CcGradientOptions<R> default_options(const Point<R>& p, cc::GradientModel model, Index core) {
    CcGradientOptions<R> o;
    o.model = model;
    o.frozen_core = core;
    o.amplitudes.residual = o.multiplier_residual =
        cc::default_residual<R>(p.reduction.retained.columns());
    return o;
}
// Those of the plan: energy e^(9/10), every residual e^(4/5), which are those of a tight Point.
template <RealScalar R>
CcGradientOptions<R> tight_options(const Point<R>& p, cc::GradientModel model, Index core) {
    CcGradientOptions<R> o = default_options(p, model, core);
    o.amplitudes.energy_change = p.options.energy_change;
    o.amplitudes.residual = o.multiplier_residual = o.response_threshold =
        p.options.orbital_gradient;
    // NH2 with ROHF needs more than the 300 evaluations of the default for this energy change.
    o.amplitudes.max_iterations = o.multiplier_iterations = 1000;
    return o;
}

// Water, NH2 and the four hydrogens of the plan, converted from its angstrom.
inline Recipe planned_molecule(const std::string& name, scf::Method method,
                               const std::string& data) {
    Recipe r;
    r.name = name;
    r.method = method;
    r.data = data;
    if (name == "water") {
        r.elements = {"O", "H", "H"};
        r.positions = {{"0.0188972612", "0.0377945225", "0"},
                       {"1.7952398184", "0.0566917837", "0.1889726125"},
                       {"-0.4724315311", "1.7007535121", "0.0944863062"}};
        r.basis = "sto-3g";
    } else if (name == "nh2") {
        r.elements = {"N", "H", "H"};
        r.positions = {{"0.0188972612", "0.0566917837", "0"},
                       {"1.5495754222", "0", "1.1905274585"},
                       {"-1.4550891160", "0.0944863062", "1.1527329360"}};
        r.basis = "sto-3g";
        r.open = 1;
    } else {
        check(name == "h4" || name == "h4-triplet", "no molecule " + name);
        r.elements = {"H", "H", "H", "H"};
        r.positions = {{"0", "0", "0"},
                       {"1.7952398184", "0.0944863062", "0.1889726125"},
                       {"0.5669178374", "1.9842124308", "-0.2834589187"},
                       {"2.2676713495", "1.8897261246", "1.1338356747"}};
        r.basis = "6-31g";
        r.open = name == "h4" ? 0 : 2;
    }
    return r;
}

// Both models at one point, E_raw in hartree.
template <RealScalar R> struct CcEnergies {
    cc::GradientReference<R> reference;
    std::array<R, 2> total;            // CCSD, CCSD(T)
    R triples, scf_residual, residual; // E(T); the residuals that were reached
};
template <RealScalar R>
CcEnergies<R> cc_energies(const scf::ScfProblem<R>& problem, const scf::ScfOptions<R>& scf_options,
                          const scf::ScfResult<R>& result, const CcGradientOptions<R>& options) {
    const cc::WorkingGroup<R> none;
    CcEnergies<R> x{cc::make_gradient_reference<R>(problem, scf_options, result,
                                                   options.formulation, options.frozen_core, none),
                    {},
                    {},
                    result.history.back().max_residual,
                    {}};
    const auto reference = cc::make_reference<R>(problem, scf_options, result, options.formulation,
                                                 options.frozen_core, none);
    const cc::AoBackend<R> backend(reference.one_body.view(), problem.eri);
    const auto all = cc::solve_with_triples<R>(reference, none, backend, options.amplitudes);
    x.total = {all.ccsd.total_energy, all.triples.total_energy};
    x.triples = all.triples.correction;
    x.residual = all.ccsd.history.empty() ? R(0) : all.ccsd.history.back().residual;
    return x;
}

template <RealScalar R>
CcEnergies<R> cc_energies(const Point<R>& p, const CcGradientOptions<R>& options) {
    return cc_energies<R>(p.problem, p.options, p.result, options);
}

// An estimate of the first-order error of E_raw at a point with these residuals, with the
// multipliers of the center `run`: ||lambda|| ||Omega|| and 2 ||z|| ||f_ai|| by the inequality of
// Schwarz. The norm of the commutator of the SCF, n times its largest element at most, stands for
// that of f_ai or, for ROHF, of its condition: no turn of the orbitals changes a norm. The blocks z
// of both spins count a rotation that ROHF shares twice.
template <RealScalar R> R first_order_error(const CcGradientRun<R>& run, const CcEnergies<R>& x) {
    const auto square = [](const R& y) -> R { return y * y; };
    R z(0);
    for (std::size_t set = 0; set < run.correction.size(); ++set) {
        const Index o = run.reference.full.spins[set].occupied;
        for (Index i = 0; i < o; ++i)
            for (Index a = o; a < run.correction[set].rows(); ++a)
                z += square(R(run.response.relaxed[set](a, i) - run.correction[set](a, i)));
    }
    const R size = math::from_integer<R>(run.reference.full.spins.front().coefficients.columns());
    return x.residual * math::sqrt(R(square(run.multipliers.singles_norm) +
                                     square(run.multipliers.doubles_norm))) +
           R(2) * math::sqrt(z) * size * x.scf_residual;
}

// The largest shares of the limits of the checks over the runs of a test, for the calibration.
template <RealScalar R> struct CheckShares {
    R energy{}, trace{};
    void add(const CcGradientRun<R>& run) {
        for (const auto& c : run.checks) {
            const R share = c.limit > R(0) ? R(c.value / c.limit) : R(0);
            if (c.check == "energy_one")
                energy = math::max(energy, share);
            if (c.check == "trace")
                trace = math::max(trace, share);
        }
    }
    void print() const {
        std::cout << scalar_traits<R>::name << ": largest share of energy_one " << text(energy)
                  << ", of trace " << text(trace) << std::endl;
    }
};

inline constexpr std::array<cc::GradientModel, 2> both_models{cc::GradientModel::ccsd,
                                                              cc::GradientModel::ccsd_t};

// A point with the gradients of the models that are asked for.
template <RealScalar R> struct CcCenter {
    Recipe recipe;
    Positions<R> where;
    Point<R> point;
    Index core;
    std::vector<cc::GradientModel> models;
    std::vector<CcGradientRun<R>> runs;
    CheckShares<R> shares;

    CcCenter(const Recipe& r, Index frozen, std::vector<cc::GradientModel> wanted)
        : recipe(r), where(positions<R>(r)), point(r, where, false, true), core(frozen),
          models(std::move(wanted)) {
        const Index lost = recipe.cutoff.empty() ? 0 : 1;
        check(point.reduction.dropped.columns() == lost, recipe.name + ": the dropped modes");
        std::cout << what() << ": SCF steps " << point.result.history.size() << ", E_SCF "
                  << text(point.result.total) << ", odd orbitals " << check_state(recipe, point)
                  << std::endl;
        const auto energies = cc_energies(point, tight_options(point, models.front(), core));
        for (const cc::GradientModel model : models) {
            runs.push_back(cc_gradient_run<R>(point_of(point), tight_options(point, model, core)));
            const auto& run = runs.back();
            shares.add(run);
            // The energy of the triples agrees with that of the program within the limit of the
            // two passes, everything else bit for bit.
            check(run.ccsd_total == energies.total[0], what() + ": another energy of CCSD");
            if (run.triples)
                check(math::abs(R(run.triples->correction - energies.triples)) <=
                          run.triples->energy_limits[0],
                      what() + ": another energy of the triples");
            std::cout << what() << ", " << name_of(model) << ": E_raw " << format_decimal(run.total)
                      << ", evaluations " << run.amplitude_history.size() << " and "
                      << run.multiplier_history.size() << ", residuals "
                      << text(run.residual.residual) << ' ' << last_residual(run) << ' '
                      << text(run.response.response.residual) << ", E_rc - E_raw "
                      << text(R(run.corrected_energy - run.total)) << ", net force "
                      << text(largest_of(run.gradient.diagnostics.net_force)) << " and torque "
                      << text(largest_of(run.gradient.diagnostics.net_torque)) << std::endl;
            check(run.gradient.warnings.empty() || lost == 1, what() + ": a warning");
            check(largest_of(run.gradient.diagnostics.net_force) <= floor_of_differences<R>(),
                  what() + ": a net force");
        }
    }
    CcCenter(const CcCenter&) = delete;
    CcCenter& operator=(const CcCenter&) = delete;

    std::string what() const { return recipe.name + ", core " + std::to_string(core); }
    static std::string last_residual(const CcGradientRun<R>& run) {
        return run.multiplier_history.empty() ? "none"
                                              : text(run.multiplier_history.back().residual);
    }
    static R largest_of(const std::array<R, 3>& v) {
        return math::max(R(math::abs(v[0])), math::max(R(math::abs(v[1])), R(math::abs(v[2]))));
    }

    // One component of every model against fourth-order differences of E_raw, one displaced run for
    // both models.
    void difference(std::size_t atom, std::size_t direction) {
        std::vector<Readings<R>> energy(models.size());
        std::vector<R> noise(models.size(), R(0));
        const Index k = point.problem.overlap.rows();
        for (const int step : steps) {
            auto moved = where;
            moved.at(atom).at(direction) += R(step) * half_step<R>();
            const Point<R> p(recipe, moved, false, true);
            check(p.reduction.dropped.columns() == point.reduction.dropped.columns(),
                  what() + ": another retained space");
            const std::string state = check_state(recipe, p);
            const auto x = cc_energies(p, tight_options(p, models.front(), core));
            const R apart = spaces_apart<R>(runs.front().reference.full, x.reference.full,
                                            point.data.one_electron.overlap, what());
            std::cout << "  " << atom << ' ' << direction << " at " << step << " h/2: odd orbitals "
                      << state << ", sine^2 of the occupied spaces " << text(apart)
                      << ", residuals " << text(x.scf_residual) << ' ' << text(x.residual)
                      << "\n    E_CCSD " << format_decimal(x.total[0]) << " E_CCSD(T) "
                      << format_decimal(x.total[1]) << std::endl;
            for (std::size_t m = 0; m < models.size(); ++m) {
                energy[m](step) = x.total[models[m] == cc::GradientModel::ccsd ? 0 : 1];
                noise[m] =
                    math::max(noise[m], R(first_order_error(runs[m], x) +
                                          R(64) * math::from_integer<R>(k) *
                                              scalar_traits<R>::epsilon() * math::abs(x.total[0])));
            }
        }
        const Index d = static_cast<Index>(direction), a = static_cast<Index>(atom);
        for (std::size_t m = 0; m < models.size(); ++m) {
            const auto& g = runs[m].gradient;
            const std::string name = what() + ", " + name_of(models[m]);
            const R floor = R(3) / R(2) * noise[m] / half_step<R>();
            std::cout << name << ", nucleus " << atom << " direction " << direction << ": "
                      << text(g.total(d, a)) << " hartree/bohr, correlation part "
                      << text(R(g.total(d, a) - g.reference.total(d, a))) << ", noise "
                      << text(floor) << '\n';
            check(floor < floor_of_differences<R>(), name + ": no result, too much noise");
            if (models[m] == cc::GradientModel::ccsd_t) { // before the comparison
                const R share = g.total(d, a) - runs.front().gradient.total(d, a);
                std::cout << "  E(T) " << text(runs[m].triples->correction)
                          << " hartree, its part of the component " << text(share) << '\n';
                check(models.front() == cc::GradientModel::ccsd &&
                          math::abs(share) > R(1000) * energy[m].limit(),
                      name + ": the triples are not seen in this component");
            }
            against(energy[m], g.total(d, a), "E_raw", name);
            if (point.reduction.dropped.columns() > 0) {
                const R without =
                    math::abs(R(g.total(d, a) - g.truncation(d, a) - energy[m].slope(1))) /
                    energy[m].limit();
                std::cout << "  without the correlation part of the dropped modes " << text(without)
                          << " limits\n";
                check(without > R(1000), name + ": the dropped modes are not needed");
            }
        }
    }
};

} // namespace mahoqc::app::test

#endif
