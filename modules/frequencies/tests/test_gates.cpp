// Both branch gates of a finite-difference Hessian with the errors that they are to cover, the
// "Tests of the gates" of docs/verification/mp2-gradients.md: PTH-EQ-004 and PTH-EQ-005 on a
// polynomial of degree four in the distance of two atoms, with errors of energies and gradients of
// chosen signs. The source of the module is compiled here with an observer of both ratios, which
// sees them before a refusal; the arithmetic is that of the library.
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar.hpp"

#include <vector>

namespace {
template <class R> struct Ratios {
    mahoqc::Index coordinate;
    R slope, curvature;
};
template <class R> std::vector<Ratios<R>>& observed() {
    static std::vector<Ratios<R>> list;
    return list;
}
} // namespace

#define MAHOQC_OBSERVE_PAIR(k, slope, curvature) observed<R>().push_back({k, slope, curvature})
#include "../src/frequencies.cpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/linalg/backend_control.hpp"

#include <array>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace mahoqc;

void check(bool condition, const std::string& what) {
    if (!condition)
        throw std::runtime_error(what);
}

// The coordinate under test is z of an atom, normally of the second one, which stands at zero: a
// step away from it is exact. It is the last coordinate, and its evaluations are the last two.
constexpr Index atoms = 2, second_z = 5, evaluations = 13;

template <class R> struct Case {
    std::string name;
    std::array<R, 3> energy_error, gradient_error; // at r0+h, r0, r0-h, the gradient's along z
    R third{0}, fourth{0};                         // derivatives of the exact energy
    R energy_scale{1};
    R noise; // of the provider
    // What is expected: no refusal, or that of the gate that is named.
    std::string refused{};
    Index coordinate = second_z;
};

template <class R> system::Molecule<R> pair() {
    io::SystemInput<R> input;
    input.geometry.unit = io::LengthUnit::bohr;
    for (const R& z : {R(-2), R(0)}) {
        io::Atom<R> atom;
        atom.element = "He";
        atom.position = {R(0), R(0), z};
        input.geometry.atoms.push_back(atom);
    }
    input.charge = 0;
    input.multiplicity = 1;
    return system::make_molecule(input);
}

template <class R> std::string text(const R& x) { return format_decimal(x); }

// Runs one case and compares both ratios of the coordinate with those of the exact numbers.
template <class R> void run(const Case<R>& c, const R& h) {
    const std::string what = std::string(scalar_traits<R>::name) + ", " + c.name;
    const R slope(R(1) / R(64)), second(R(1) / R(2));
    Index calls = 0;
    const auto evaluate = [&](const linalg::Matrix<R>& x,
                              std::optional<Index>) -> frequencies::Evaluation<R> {
        const Index number = ++calls;
        const R q = x(2, 1) - x(2, 0) - R(2);
        R energy = q * (slope + q * (second / R(2) + q * (c.third / R(6) + q * c.fourth / R(24))));
        R along = slope + q * (second + q * (c.third / R(2) + q * c.fourth / R(6)));
        linalg::Matrix<R> gradient(3, atoms);
        gradient(2, 0) = -along;
        gradient(2, 1) = along;
        // The reference is a point of every coordinate; the other two belong to this one alone.
        const Index up = 2 * c.coordinate + 2;
        if (number == 1 || number == up || number == up + 1) {
            const std::size_t at = number == 1 ? 1 : number == up ? 0 : 2;
            energy += c.energy_error[at];
            gradient.data()[c.coordinate] += c.gradient_error[at];
        }
        return {energy, c.energy_scale, std::move(gradient)};
    };
    const R e = scalar_traits<R>::epsilon();
    const R resolution = R(16) * e * std::max(R(1), c.energy_scale);
    const auto& [a1, a0, a2] = c.energy_error;
    const auto& [b1, b0, b2] = c.gradient_error;
    const R h2 = h * h;
    const R bend = math::abs(R(h2 * c.third + b1 - R(2) * b0 + b2));
    const R wanted_slope = math::abs(R(h2 * h * c.third / R(3) + a1 - a2 - R(2) * h * b0)) /
                           (h * bend / R(2) + R(4) * resolution + R(4) * h * c.noise);
    const R wanted_curvature =
        math::abs(R(a1 + a2 - R(2) * a0 - h2 * h2 * c.fourth / R(12) - h * (b1 - b2) / R(2))) /
        (R(16) * resolution + R(4) * h * c.noise + h2 * h2);

    observed<R>().clear();
    const frequencies::Provider<R> provider{evaluate, c.noise, pair<R>()};
    std::string message;
    std::optional<frequencies::Hessian<R>> hessian;
    try {
        hessian = frequencies::finite_difference_hessian(provider, h);
    } catch (const Error& error) {
        check(error.kind() == ErrorKind::numerical_failure && error.location().empty(),
              what + ": another error: " + error.what());
        message = error.what();
    }
    const auto& seen = observed<R>();
    const std::size_t place = static_cast<std::size_t>(c.coordinate);
    check(seen.size() > place && seen[place].coordinate == c.coordinate &&
              calls == (c.refused.empty() ? evaluations : 2 * c.coordinate + 3),
          what + ": the coordinate under test was not compared, or another one was refused");
    const R width = R(1) / R(4096);
    const auto& found = seen[place];
    check(math::abs(R(found.slope - wanted_slope)) <= width &&
              math::abs(R(found.curvature - wanted_curvature)) <= width,
          what + ": ratios " + text(found.slope) + " and " + text(found.curvature) + ", wanted " +
              text(wanted_slope) + " and " + text(wanted_curvature));
    std::cout << what << ": " << text(found.slope) << ", " << text(found.curvature) << '\n';
    if (c.refused.empty()) {
        check(hessian.has_value(), what + ": " + message);
        R largest_slope(0), largest_curvature(0);
        for (const auto& ratio : seen) {
            largest_slope = std::max(largest_slope, ratio.slope);
            largest_curvature = std::max(largest_curvature, ratio.curvature);
        }
        check(hessian->max_slope_ratio == largest_slope &&
                  hessian->max_curvature_ratio == largest_curvature,
              what + ": the largest ratios over the coordinates");
        check(math::abs(R(hessian->energy_resolution - resolution)) <= R(4) * e * resolution,
              what + ": the energy resolution");
        return;
    }
    const R& ratio = c.refused == "slope" ? found.slope : found.curvature;
    check(message == "Coordinate " + std::to_string(c.coordinate) +
                         " (+h, -h): failed consistency check: " + c.refused + " (ratio " +
                         text(ratio) + ")",
          what + ": " + (message.empty() ? "not refused" : message));
}

template <class R> void run_all() {
    const R e = scalar_traits<R>::epsilon(), h = frequencies::default_step<R>();
    const R quarter = math::exp(R(math::log(e) / R(4))); // e^(1/4)
    const R scf = R(8) * quarter * quarter * quarter;    // tau_S; tau_R is the same
    const R resolution = R(16) * e, noise = R(2) * scf;  // eps_E for S = 1, eps_g
    const R below = R(1) - R(1) / R(1024), above = R(1) + R(1) / R(64);
    const R a = R(2) * below * resolution, b = R(2) * below * noise, zero(0);

    for (const R& s : {R(1), R(-1)}) {
        const std::string signs = s > zero ? "" : ", all signs changed";
        // Both errors at their limits, with the worst signs, use up the whole gate.
        run<R>({"slope" + signs,
                {s * a, zero, -s * a},
                {-s * b, -s * b, -s * b},
                zero,
                zero,
                R(1),
                noise},
               h);
        const R more = R(2) * above * resolution;
        run<R>({"slope, a larger error of the energy" + signs,
                {s * more, zero, -s * more},
                {-s * b, -s * b, -s * b},
                zero,
                zero,
                R(1),
                noise,
                "slope"},
               h);
        // Four times the error of each point and once that of the gradients: less than the gate.
        run<R>({"curvature" + signs,
                {s * a, -s * a, s * a},
                {-s * b, zero, s * b},
                zero,
                zero,
                R(1),
                noise},
               h);
    }
    // The third derivative widens the gate of the slope by half of h^3 E''' and uses a third.
    const R third = R(4) * h, cube = h * h * h * third;
    const R slope_gate = cube / R(2) + R(4) * resolution + R(4) * h * noise;
    run<R>({"slope with a third derivative, below",
            {below * slope_gate - cube / R(3), zero, zero},
            {zero, zero, zero},
            third,
            zero,
            R(1),
            noise},
           h);
    run<R>({"slope with a third derivative, above",
            {above * slope_gate - cube / R(3), zero, zero},
            {zero, zero, zero},
            third,
            zero,
            R(1),
            noise,
            "slope"},
           h);
    // The gate of the curvature; the slope sees nothing.
    const R quartic = h * h * h * h;
    const R curvature_gate = R(16) * resolution + R(4) * h * noise + quartic;
    for (const R& fourth : {zero, R(-12)}) { // the largest one that the gate is made for
        const std::string with = fourth == zero ? "" : ", with a fourth derivative";
        const R rest = -quartic * fourth / R(12);
        for (const bool passes : {true, false}) {
            const R x = ((passes ? below : above) * curvature_gate - rest) / R(4);
            run<R>({std::string("curvature gate, ") + (passes ? "below" : "above") + with,
                    {x, -x, x},
                    {zero, zero, zero},
                    zero,
                    fourth,
                    R(1),
                    noise,
                    passes ? "" : "curvature"},
                   h);
        }
    }
    if constexpr (!std::is_same_v<R, Binary64>) {
        return;
    } else {
        // Sizes of a molecule: an error of first order in the residual of the SCF and one of
        // second.
        const R first = scf / R(10), second = R(2) * scf * scf, scale(169);
        run<R>(
            {"raw energy", {first, zero, -first}, {-b, -b, -b}, zero, zero, scale, noise, "slope"},
            h);
        run<R>(
            {"corrected energy", {second, zero, -second}, {-b, -b, -b}, zero, zero, scale, noise},
            h);
        // The noise of the SCF alone in the provider: seen only with errors of the energies too.
        run<R>(
            {"noise of the SCF alone", {a, zero, -a}, {-b, -b, -b}, zero, zero, R(1), scf, "slope"},
            h);
        // The first atom: the largest ratios are not those of the last coordinate.
        run<R>({"slope of the first atom",
                {a, zero, -a},
                {-b, -b, -b},
                zero,
                zero,
                R(1),
                noise,
                "",
                2},
               h);
        run<R>({"noise of the SCF alone, exact energies",
                {zero, zero, zero},
                {-b, -b, -b},
                zero,
                zero,
                R(1),
                scf},
               h);
    }
}
} // namespace

int main() {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        linalg::set_backend_threads(1);
        run_all<Binary32>();
        run_all<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        run_all<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run_all<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
