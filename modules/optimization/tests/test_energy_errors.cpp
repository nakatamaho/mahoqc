// The ratio of the optimizer with errors of the energies, and the steps that no energy decides:
// PTH-EQ-006, "Tests of the gates and the optimizer" of docs/verification/mp2-gradients.md. Two
// atoms on the z axis, moved along (-1, 1)/sqrt(2) on a quadratic surface whose curvature is that
// of the first model, so that the predicted change of the first step is exact. binary64.
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/optimization/optimization.hpp"

#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace {
using namespace mahoqc;
using R = std::type_identity_t<Binary64>;

void check(bool condition, const std::string& what) {
    if (!condition)
        throw std::runtime_error(what);
}

constexpr R curvature = R(1) / R(2); // the initial Hessian scale
const R e = scalar_traits<R>::epsilon();
const R resolution = 16 * e; // eps_E for S = 1
const R noise =
    16 * math::sqrt(e) * math::sqrt(math::sqrt(e)); // eps_g with both factors 1 per bohr

struct Case {
    R distance;                     // of the start from the minimum, which is the first step
    R start_error, trial_error;     // of the energies of evaluations 1 and 2; later ones are exact
    std::optional<R> trial_slope{}; // that evaluation 2 reports in place of that of the surface
};

optimization::OptimizationResult<R> run(const Case& c) {
    io::SystemInput<R> input;
    input.geometry.unit = io::LengthUnit::bohr;
    const R half = c.distance / math::sqrt(R(2)); // of each atom
    for (const R& z : {R(-2 - half), half}) {
        io::Atom<R> atom;
        atom.element = "He";
        atom.position = {0, 0, z};
        input.geometry.atoms.push_back(atom);
    }
    input.charge = 0;
    input.multiplicity = 1;
    Index calls = 0;
    const auto evaluate = [&](const linalg::Matrix<R>& x,
                              std::optional<Index>) -> optimization::Evaluation<R> {
        const Index number = ++calls;
        const R s = ((x(2, 1) - x(2, 0)) - 2) / math::sqrt(R(2));
        optimization::Evaluation<R> out;
        out.energy = curvature * s * s / 2 + (number == 1   ? c.start_error
                                              : number == 2 ? c.trial_error
                                                            : R(0));
        out.energy_scale = 1;
        const R slope = number == 2 && c.trial_slope ? *c.trial_slope : curvature * s;
        out.gradient = linalg::Matrix<R>(3, 2);
        out.gradient(2, 0) = -slope / math::sqrt(R(2));
        out.gradient(2, 1) = slope / math::sqrt(R(2));
        return out;
    };
    auto settings = optimization::default_settings<R>();
    settings.max_force = settings.rms_force = noise;
    // Not above four times the step, or a refusal ends the run with a collapsed radius.
    settings.max_displacement = settings.rms_displacement = c.distance;
    check(settings.initial_hessian_scale == curvature && settings.max_evaluations == 100 &&
              settings.initial_trust_radius > c.distance,
          "the settings of the case");
    auto result = optimization::optimize<R>({evaluate, noise, system::make_molecule(input)},
                                            settings, std::nullopt);
    // The force tests fail at the start, so that the step is taken.
    const auto& first = result.iterations.at(0).measures;
    check(first.max_force > settings.max_force && first.rms_force > settings.rms_force &&
              math::abs(first.max_displacement / half - 1) < R(1) / R(1 << 20),
          "the first step");
    return result;
}

void ratio(const R& error, const R& wanted, bool accepted) {
    const R predicted = -R(3) * resolution / R(2),
            distance = math::sqrt(-2 * predicted / curvature);
    const optimization::OptimizationResult<R> result = run({distance, -error, error});
    const auto& row = result.iterations.at(1);
    const std::string what = "error " + format_decimal(error);
    check(row.ratio.has_value() && math::abs(*row.ratio - wanted) <= R(1) / 4096,
          what + ": ratio " + (row.ratio ? format_decimal(*row.ratio) : "none"));
    // PTH-EQ-006 with the exact ratio 1.
    check(math::abs(*row.ratio - 1) <= 2 * math::abs(error / predicted) + R(1) / 4096,
          what + ": beyond the bound");
    check(row.accepted == accepted, what + ": accepted");
    const R radius = accepted ? R(3) / R(10) : distance / 4;
    check(math::abs(row.trust_radius / radius - 1) <= R(1) / 4096, what + ": radius");
}

// No ratio is formed, and the energies, with the large error of a raw one or without, do not
// matter.
void unresolved(const R& slope, bool accepted, const std::string& what) {
    const R distance = math::sqrt(resolution / curvature); // predicted: half of the resolution
    const R start = curvature * distance;
    for (const R& error : {R(0), R(1000 * resolution), R(-1000 * resolution)}) {
        const optimization::OptimizationResult<R> result =
            run({distance, -error, error, slope * start});
        const auto& row = result.iterations.at(1);
        check(!row.ratio && row.accepted == accepted, what);
        const R radius = accepted ? R(3) / R(10) : distance / 4;
        check(math::abs(row.trust_radius / radius - 1) <= R(1) / 4096, what + ": radius");
    }
}
} // namespace

int main() {
    try {
        establish_numerical_context({});
        linalg::set_backend_threads(1);
        ratio(resolution, R(-1) / 3, false);
        ratio(resolution / 8, R(5) / 6, true);
        ratio(0, 1, true);
        // The step goes down along the unit vector: a positive slope at the trial has no positive
        // component along it.
        unresolved(R(3) / R(2), true, "longer, but no component along the step");
        unresolved(R(-1) / R(2), true, "along the step, but not longer");
        unresolved(R(-3) / R(2), false, "longer and along the step");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
