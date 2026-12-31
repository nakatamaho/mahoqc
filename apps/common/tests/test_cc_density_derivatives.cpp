// The relaxed density matrices of CCSD and CCSD(T) against derivatives of the energy with respect
// to a one- and to a two-electron operator, CCG-EQ-063, four hydrogens in binary128, orbitals and
// amplitudes solved again at every point: docs/verification/cc-gradients.md, "Part E". What real
// integrals do not see is left to the fixture of cc. The matrices are those of cc_order_two(),
// whose contract is tested here too, in binary64: `contract`.
#include "cc_gradient_points.hpp"
#include "density_operators.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::app::test;
using enum scf::Method;
using posthf::DensityKind;

// Sums over the operators for the unrelaxed and the relaxed matrix, order one and two.
template <RealScalar R> using Targets = std::array<std::array<R, 2>, 2>;

template <RealScalar R>
Targets<R> targets(const Point<R>& p, CcGradientRun<R>& run, const std::string& what) {
    const cc::CcDensityMatrices<R> matrices(run.reference, p.problem, p.reduction);
    const auto& full = run.reference.full;
    Targets<R> out{{{contracted(full, matrices.density_one(run.correction)),
                     contracted(full, matrices.density_one(run.response.relaxed))},
                    {}}};
    cc_order_two<R>(point_of(p), run,
                    [&](DensityKind kind, const rdm::DensityMatrix<R>& density,
                        const posthf::OrderTwoValues<R>& values) {
                        const bool relaxed = kind == DensityKind::relaxed;
                        out[1][relaxed ? 1 : 0] = contracted(full, density);
                        check(values.target == (relaxed ? run.corrected_energy
                                                        : R(run.total + run.residual.energy)),
                              what + ": another target of energy_two");
                        std::cout << what << (relaxed ? ", relaxed" : ", unrelaxed")
                                  << ": energy off by " << text(R(values.energy - values.target))
                                  << '\n';
                    });
    return out;
}

// The operators are those of the header divided by this number: with their own size the truncation
// of the formula, 1e-15 with the step of binary128, is above the resolution that a comparison
// needs.
constexpr int operator_divisor = 8;

template <RealScalar R> void derivatives(const std::string& data, scf::Method method) {
    const std::string reference = method == rhf ? "RHF, " : method == uhf ? "UHF, " : "ROHF, ";
    const Recipe recipe = planned_molecule(method == rhf ? "h4" : "h4-triplet", method, data);
    const Point<R> p(recipe, positions<R>(recipe), false, true);
    std::vector<CcGradientRun<R>> runs;
    std::vector<Targets<R>> wanted;
    for (const cc::GradientModel model : both_models) {
        auto options = tight_options(p, model, 0);
        options.max_order = 2;
        runs.push_back(cc_gradient_run<R>(point_of(p), options));
        wanted.push_back(targets<R>(p, runs.back(), reference + name_of(model)));
    }
    for (const bool two_electron : {false, true}) {
        std::array<Readings<R>, 2> energy;
        std::array<R, 2> noise{};
        for (const int step : steps) {
            const Changed<R> x(p, two_electron, R(R(step) * half_step<R>() / R(operator_divisor)));
            const auto found = cc_energies<R>(x.problem, p.options, x.result,
                                              tight_options(p, both_models.front(), 0));
            const R apart = spaces_apart<R>(runs.front().reference.full, found.reference.full,
                                            p.data.one_electron.overlap, recipe.name);
            std::cout << "  at " << step << " eta/2: sine^2 of the occupied spaces " << text(apart)
                      << ", residuals " << text(found.scf_residual) << ' ' << text(found.residual)
                      << std::endl;
            for (std::size_t m = 0; m < 2; ++m) {
                energy[m](step) = found.total[m];
                noise[m] = math::max(
                    noise[m], R(first_order_error(runs[m], found) +
                                R(64) * math::from_integer<R>(p.problem.overlap.rows()) *
                                    scalar_traits<R>::epsilon() * math::abs(found.total[m])));
            }
        }
        for (std::size_t m = 0; m < 2; ++m) {
            const std::string what = reference + name_of(both_models[m]) +
                                     (two_electron ? ", two-electron" : ", one-electron") +
                                     " operator";
            const auto& [fixed, following] = wanted[m][two_electron ? 1 : 0];
            const R unrelaxed = fixed / R(operator_divisor),
                    relaxed = following / R(operator_divisor);
            const R floor = R(3) / R(2) * noise[m] / half_step<R>();
            std::cout << what << ": " << text(relaxed) << " hartree, noise " << text(floor) << '\n';
            check(floor < floor_of_differences<R>(), what + ": no result, too much noise");
            against(energy[m], relaxed, "E_raw", what);
            const R miss = math::abs(R(unrelaxed - energy[m].slope(1))) / energy[m].limit();
            std::cout << "  the unrelaxed matrix is off by " << text(miss) << " limits\n";
            check(miss > R(1000), what + ": the unrelaxed matrix is not told apart");
        }
        // The part of the triples, before anything is concluded about them.
        const R share = (wanted[1][two_electron ? 1 : 0][1] - wanted[0][two_electron ? 1 : 0][1]) /
                        R(operator_divisor);
        std::cout << "  part of the triples " << text(share) << '\n';
        check(math::abs(share) > R(1000) * energy[1].limit(),
              recipe.name + ": the triples are not seen");
    }
}

// ---- what cc_order_two() takes and refuses, binary64 ----------------------------------------

void contract() {
    using R = std::type_identity_t<Binary64>;
    const auto refused = [](auto&& f, std::string_view words) {
        try {
            f();
        } catch (const Error& e) {
            check(e.kind() == ErrorKind::internal_error &&
                      std::string_view(e.what()).find(words) != std::string_view::npos,
                  "wanted: " + std::string(words) + "; found: " + e.what());
            return;
        }
        check(false, "not refused: " + std::string(words));
    };
    std::map<std::string, R, std::less<>> shares;
    const auto see = [&](const std::vector<posthf::DensityCheck<R>>& checks) {
        for (const auto& c : checks) {
            R& most = shares[std::string(c.check)];
            most = math::max(most, c.limit > R(0) ? R(c.value / c.limit) : R(0));
        }
    };
    Recipe helium; // no excitation, and with CCSD(T) no triple
    helium.name = "He2";
    helium.elements = {"He", "He"};
    helium.positions = {{"0", "0", "0"}, {"0.5", "0.25", "2.5"}};
    helium.shells = {{0, 0, {"0.9"}, {"1"}}, {1, 0, {"1.1"}, {"1"}}};
    for (const auto& [recipe, core] :
         {std::pair{water(), 1}, std::pair{amidogen(uhf), 0}, std::pair{amidogen(rohf), 1},
          std::pair{hydrogens(rohf), 1}, std::pair{helium, 0}}) {
        const Point<R> p(recipe);
        for (const cc::GradientModel model : both_models) {
            auto o = default_options(p, model, core);
            auto one = cc_gradient_run<R>(point_of(p), o);
            Index used = 0;
            const auto count = [&](DensityKind, const rdm::DensityMatrix<R>& density,
                                   const posthf::OrderTwoValues<R>& values) {
                ++used;
                see(values.checks);
                check(density.order() == 2 && values.checks.back().check == "energy_two" &&
                          values.checks.size() == (recipe.method == rhf ? 3U : 5U),
                      recipe.name + ": records of order two");
            };
            refused([&] { cc_order_two<R>(point_of(p), one, count); }, "no data");
            o.max_order = 2;
            auto run = cc_gradient_run<R>(point_of(p), o);
            see(run.checks);
            refused([&] { cc_order_two<R>(point_of(p), run, {}); }, "no use");
            // Averaged weights reach no matrix, and the run stays what it was.
            if (run.order_two->weights.bytes() > 0) {
                const auto& space = run.reference.active.space;
                cc::TriplesWeights<R> averaged(
                    cc::WeightStorage::averaged, space.closed_shell, space.spins[0].counts(),
                    space.closed_shell ? space.spins[0].counts() : space.spins[1].counts());
                std::swap(run.order_two->weights, averaged);
                refused([&] { cc_order_two<R>(point_of(p), run, count); }, "averaged weights");
                check(used == 0 && run.order_two.has_value(), recipe.name + ": a changed run");
                std::swap(run.order_two->weights, averaged);
            }
            auto lost = std::move(run.checks);
            run.checks.clear();
            refused([&] { cc_order_two<R>(point_of(p), run, count); }, "Inconsistent");
            run.checks = std::move(lost);
            cc_order_two<R>(point_of(p), run, count);
            check(used == 2 && !run.order_two, recipe.name + ": both matrices, once");
            refused([&] { cc_order_two<R>(point_of(p), run, count); }, "no data");
        }
    }
    std::cout << "binary64, shares of the limits:";
    for (const auto& [name, most] : shares)
        std::cout << ' ' << name << ' ' << text(most);
    std::cout << '\n';
}
} // namespace

// Usage: test_cc_density_derivatives DATA_DIRECTORY rhf|uhf|rohf|contract
int main(int argc, char** argv) {
    try {
        check(argc == 3, "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string mode = argv[2];
        if (mode == "contract") {
            contract();
            return 0;
        }
#if defined(MAHOQC_ENABLE_BINARY128)
        derivatives<std::type_identity_t<Binary128>>(
            argv[1], mode == "rhf"    ? rhf
                     : mode == "uhf"  ? uhf
                     : mode == "rohf" ? rohf
                                      : throw std::runtime_error("no such mode"));
#else
        check(false, "no such mode without binary128");
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
