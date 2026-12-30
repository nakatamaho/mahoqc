// The relaxed density matrices against derivatives of the energy with respect to a one- and to a
// two-electron operator, MPG-EQ-013, with 512 bits: the decisive test of both matrices through the
// production code. Cases, limits and controls: docs/verification/mp2-gradients.md, "Two-electron
// operator". What real integrals do not see, MPG-EQ-111, is left to the fixture of posthf.
#include "density_operators.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::app::test;

template <RealScalar R> void derivative(const Recipe& recipe, Index core, bool two_electron) {
    const Point<R> p(recipe, positions<R>(recipe), false, true);
    auto options = with<R>(core);
    options.response_threshold = p.options.orbital_gradient;
    const std::string what = recipe.name +
                             (recipe.method == scf::Method::rhf   ? " RHF"
                              : recipe.method == scf::Method::uhf ? " UHF"
                                                                  : " ROHF") +
                             ", core " + std::to_string(core) +
                             (two_electron ? ", two-electron operator" : ", one-electron operator");
    check(p.reduction.dropped.columns() == (recipe.cutoff.empty() ? 0 : 1),
          what + ": the dropped modes");
    std::cout << what << ": odd orbitals " << check_state(recipe, p) << std::endl;

    // Both matrices of one solution without the operator.
    auto center = energies_of<R>(p.problem, p.result, p.options, p.reduction, options,
                                 posthf::order_two_amplitudes(recipe.method));
    check_thresholds(p, center);
    const posthf::Mp2DensityMatrices<R> matrices(center.reference, p.problem, p.reduction);
    std::array<R, 2> target; // unrelaxed, relaxed
    if (two_electron) {
        const auto from = matrices.rotate_density(center.densities.correction),
                   to = matrices.rotate_density(center.response.relaxed);
        auto density = matrices.density_two(from, matrices.rotate_amplitudes(center.densities));
        target[0] = contracted(center.reference, density);
        matrices.relax(density, from, to);
        target[1] = contracted(center.reference, density);
    } else {
        target[0] = contracted(center.reference, matrices.density_one(center.densities.correction));
        target[1] = contracted(center.reference, matrices.density_one(center.response.relaxed));
    }

    Readings<R> energy;
    Noise<R> noise;
    noise.add(center);
    for (const int step : steps) {
        const Changed<R> x(p, two_electron, R(R(step) * half_step<R>()));
        const auto run = energies_of<R>(x.problem, x.result, p.options, p.reduction, options);
        check_thresholds<R>(p.options, x.result, run);
        // The overlap is that of the center, and with it the retained space.
        check(x.result.coefficients.columns() == p.result.coefficients.columns(),
              what + ": another retained space");
        const R apart =
            spaces_apart<R>(center.reference, run.reference, p.data.one_electron.overlap, what);
        noise.add(run);
        noise.sine = math::max(noise.sine, apart);
        energy(step) = run.energy.total;
        std::cout << "  at " << step << " eta/2: SCF steps " << x.result.history.size()
                  << ", retained " << x.result.coefficients.columns() << ", frozen "
                  << run.reference.spins.front().frozen.size() << ", r_F "
                  << text(run.response.measured.coupling) << " s_z "
                  << text(run.response.response.residual) << ", sine^2 of the occupied spaces "
                  << text(apart) << "\n    E_raw " << format_decimal(run.energy.total) << std::endl;
    }
    noise.check_below_floor(p.problem.overlap.rows(), what);
    std::cout << what << ": derivative " << text(target[1]) << " hartree, noise "
              << text(noise.from_residual()) << " and "
              << text(noise.from_rounding(p.problem.overlap.rows())) << '\n';
    against(energy, target[1], "E_raw", what);
    const R miss = math::abs(R(target[0] - energy.slope(1))) / energy.limit();
    std::cout << "  the unrelaxed matrix is off by " << text(R(target[0] - energy.slope(1))) << ", "
              << text(miss) << " limits\n";
    check(miss > R(1000), what + ": the unrelaxed matrix is not told apart");
}
} // namespace

// Usage: test_mp2_density_operators one|two water|nh2-uhf|nh2-rohf|h4-uhf|h4-rohf
int main(int argc, char** argv) {
    try {
        check(argc == 3, "wrong arguments");
        const std::string_view kind = argv[1], name = argv[2];
        check(kind == "one" || kind == "two", "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = 512});
        using R = std::type_identity_t<MultiPrecision>;
        using enum scf::Method;
        const auto run = [&](Recipe recipe, Index core) {
            if (recipe.elements.size() == 3 && recipe.open == 1) {
                recipe.odd = {1, 0}; // 2B1; the default start of UHF ends in 2A1
                recipe.exchange = recipe.method == uhf;
            }
            derivative<R>(recipe, core, kind == "two");
        };
        if (name == "water")
            run(water(), 1);
        else if (name == "nh2-uhf")
            run(amidogen(uhf), 1);
        else if (name == "nh2-rohf")
            run(amidogen(rohf), 1);
        else if (name == "h4-uhf")
            run(hydrogens(uhf), 0);
        else if (name == "h4-rohf") // singles alone
            run(hydrogens(rohf), 1);
        else
            check(false, "wrong arguments");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
