// Tests of the nuclear repulsion gradient (GRD-EQ-001, M5 part A;
// system::nuclear_repulsion_gradient) for every enabled real type, as planned
// in docs/verification/gradients.md, "Implementation correctness":
//
//   - values against the numerical derivative of the nuclear repulsion
//     energy computed with mpmath at 2000 bits by
//     tools/reference/nuclear-gradient-test-values.py (a route that does not
//     evaluate GRD-EQ-001), for a diatomic, a symmetric triatomic, a linear
//     triatomic, a five-atom molecule without symmetry, and one atom;
//   - an exactly representable case (two protons 2 bohr apart: components
//     +-1/4 exactly in every type), the exact mirror symmetry of the water-like
//     molecule (x components exactly zero, y components of the two hydrogen
//     atoms exactly opposite), and the zero gradient of one atom;
//   - the translational sum rule sum_A g_A = 0 (GRD-EQ-006 for the nuclear
//     term) within the sum of the tolerances of the components;
//   - the errors: the binary32 size limit and the squared-distance checks are
//     those of nuclear_repulsion_energy (same kind, location, message); a
//     component that leaves the range is invalid_input at "system.geometry".
//
// Tolerance (floating-point). With exact dyadic positions, each term
// f (R_A - R_B) of the evaluation (docs/design/gradients.md, "Nuclear
// repulsion gradient") carries at most 13 roundings relative to its value
// (the difference 1, the squared distance 5, the square root 1 more after
// halving, the quotients Z Z / R and / s, and the final product), and the
// recursive summation of n - 1 terms at most n - 1 more relative to the sum of
// their magnitudes S, so that |g^ - g| <= (n + 12) eps_p S to first order; the
// test allows (n + 14) eps_p S + 2 eps_p |g|, the last term for the rounding of
// the reference to Real, and the 2 extra units for the terms of higher order.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/system/molecule.hpp"
#include "mahoqc/system/size_limit.hpp"
#include "nuclear_gradient_values.hpp"
#include "test_support.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace {

using mahoqc::Error;
using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace math = mahoqc::math;
namespace system = mahoqc::system;
namespace reference = mahoqc::test::reference;

template <RealScalar Real>
system::Molecule<Real>
molecule_of(const std::vector<std::pair<std::string, std::array<std::string, 3>>>& atoms) {
    mahoqc::io::SystemInput<Real> input;
    input.geometry.unit = mahoqc::io::LengthUnit::bohr;
    std::int64_t electrons = 0;
    for (const auto& [element, position] : atoms) {
        mahoqc::io::Atom<Real> atom;
        atom.element = element;
        for (std::size_t k = 0; k < 3; ++k) {
            atom.position[k] = mahoqc::parse_decimal<Real>(position[k]);
        }
        input.geometry.atoms.push_back(atom);
        electrons += *system::atomic_number(element);
    }
    input.charge = 0;
    input.multiplicity = electrons % 2 == 0 ? 1 : 2;
    return system::make_molecule(input);
}

template <RealScalar Real> Real unit_roundoff() {
    return math::integer_power(Real(2), -Index{scalar_traits<Real>::precision()});
}

template <RealScalar Real> void test_references(std::type_identity<Real>) {
    const Real eps = unit_roundoff<Real>();
    Real largest_ratio = Real(0); // |g^ - g| / (eps_p S)
    for (const reference::GradientMolecule& entry : reference::gradient_molecules) {
        std::vector<std::pair<std::string, std::array<std::string, 3>>> atoms;
        for (std::size_t a = 0; a < entry.atom_count; ++a) {
            const reference::GradientAtom& atom = entry.atoms[a];
            atoms.push_back({std::string(atom.element),
                             {std::string(atom.position[0]), std::string(atom.position[1]),
                              std::string(atom.position[2])}});
        }
        const system::Molecule<Real> molecule = molecule_of<Real>(atoms);
        const std::vector<std::array<Real, 3>> gradient = system::nuclear_repulsion_gradient(molecule);
        MAHOQC_CHECK(gradient.size() == entry.atom_count);
        const Real n = math::from_integer<Real>(static_cast<std::int64_t>(entry.atom_count));
        const Real units = n + Real(14);
        const Real factor = units * eps;
        std::array<Real, 3> net{Real(0), Real(0), Real(0)};
        std::array<Real, 3> net_allowed{Real(0), Real(0), Real(0)};
        for (std::size_t a = 0; a < entry.atom_count; ++a) {
            for (std::size_t k = 0; k < 3; ++k) {
                const Real expected = mahoqc::parse_decimal<Real>(std::string(entry.atoms[a].gradient[k]));
                const Real scale = mahoqc::parse_decimal<Real>(std::string(entry.atoms[a].scale[k]));
                const Real main = factor * scale;
                const Real two_eps = Real(2) * eps;
                const Real rounding = two_eps * math::abs(expected);
                const Real allowed = main + rounding;
                const Real difference = gradient[a][k] - expected;
                const Real error = math::abs(difference);
                const bool ok = error <= allowed;
                MAHOQC_CHECK(ok);
                if (!ok) {
                    std::cerr << "    " << entry.name << " atom " << a << " component " << k
                              << ": " << mahoqc::format_decimal(gradient[a][k]) << " expected "
                              << mahoqc::format_decimal(expected) << "\n";
                }
                if (scale > Real(0)) {
                    const Real unit_scale = eps * scale;
                    const Real ratio = error / unit_scale;
                    largest_ratio = math::max(largest_ratio, ratio);
                }
                net[k] = net[k] + gradient[a][k];
                net_allowed[k] = net_allowed[k] + allowed;
            }
        }
        // GRD-EQ-006 for the nuclear term: the exact components sum to zero;
        // the computed sum adds the rounding of n - 1 additions.
        for (std::size_t k = 0; k < 3; ++k) {
            Real magnitudes = Real(0);
            for (std::size_t a = 0; a < entry.atom_count; ++a) {
                magnitudes = magnitudes + math::abs(gradient[a][k]);
            }
            const Real summation = n * eps;
            const Real summation_error = summation * magnitudes;
            const Real allowed = net_allowed[k] + summation_error;
            MAHOQC_CHECK(math::abs(net[k]) <= allowed);
        }
    }
    std::cerr << "nuclear gradient [" << scalar_traits<Real>::name
              << "]: max |err|/(eps_p S) = " << mahoqc::format_decimal(largest_ratio) << "\n";
}

template <RealScalar Real> void test_exact_cases(std::type_identity<Real>) {
    // Two protons 2 bohr apart: d = -2, s = 4, R = 2, Z Z / R = 1/2, f = 1/8,
    // all exact, so g = (0, 0, 1/4) and (0, 0, -1/4) exactly.
    {
        const system::Molecule<Real> molecule =
            molecule_of<Real>({{"H", {"0", "0", "0"}}, {"H", {"0", "0", "2"}}});
        const std::vector<std::array<Real, 3>> g = system::nuclear_repulsion_gradient(molecule);
        const Real quarter = Real(1) / Real(4);
        MAHOQC_CHECK(g[0][0] == Real(0) && g[0][1] == Real(0) && g[0][2] == quarter);
        MAHOQC_CHECK(g[1][0] == Real(0) && g[1][1] == Real(0) && g[1][2] == -quarter);
    }
    // The water-like molecule in the plane x = 0, symmetric under y -> -y:
    // every x component is an exact zero (each term is f * 0), and the y
    // components of the two hydrogen atoms are exactly opposite (their terms
    // are formed in the same order from exactly negated differences).
    {
        const system::Molecule<Real> molecule = molecule_of<Real>(
            {{"O", {"0", "0", "0.25"}}, {"H", {"0", "1.4375", "-0.875"}}, {"H", {"0", "-1.4375", "-0.875"}}});
        const std::vector<std::array<Real, 3>> g = system::nuclear_repulsion_gradient(molecule);
        for (std::size_t a = 0; a < 3; ++a) {
            MAHOQC_CHECK(g[a][0] == Real(0));
        }
        MAHOQC_CHECK(g[1][1] == -g[2][1]);
        MAHOQC_CHECK(g[1][2] == g[2][2]);
        MAHOQC_CHECK(g[0][1] == Real(0));
    }
    // One atom: no terms.
    {
        const system::Molecule<Real> molecule = molecule_of<Real>({{"Ne", {"0.5", "-0.25", "0.125"}}});
        const std::vector<std::array<Real, 3>> g = system::nuclear_repulsion_gradient(molecule);
        MAHOQC_CHECK(g.size() == 1);
        MAHOQC_CHECK(g[0][0] == Real(0) && g[0][1] == Real(0) && g[0][2] == Real(0));
    }
}

// The error of `call`, as "<kind> at <location>: <message>".
template <typename Call> std::string error_text(Call&& call) {
    try {
        static_cast<void>(call());
    } catch (const Error& error) {
        return std::string(mahoqc::to_string(error.kind())) + " at " + error.location() + ": " +
               error.what();
    }
    return "(no error)";
}

template <RealScalar Real> void test_errors(std::type_identity<Real>) {
    // A squared distance below the range: the error of the energy.
    if constexpr (scalar_traits<Real>::name == "binary32" || scalar_traits<Real>::name == "binary64") {
        const std::string tiny = scalar_traits<Real>::name == "binary32" ? "1e-20" : "1e-160";
        const system::Molecule<Real> molecule =
            molecule_of<Real>({{"He", {"0", "0", "0"}}, {"He", {"0", "0", tiny}}});
        const std::string energy_error =
            error_text([&]() { return system::nuclear_repulsion_energy(molecule); });
        const std::string gradient_error =
            error_text([&]() { return system::nuclear_repulsion_gradient(molecule); });
        MAHOQC_CHECK(energy_error.rfind("invalid_input at system.geometry.atoms[1]: ", 0) == 0);
        MAHOQC_CHECK(gradient_error == energy_error);
    }
    // binary32: nuclei 1e-13 bohr apart. The energy, 4e13 hartree, is in
    // range; the components 4 / (1e-13)^2 = 4e26 are in range, but the factor
    // Z Z / R / s = 4e39 is not, so the gradient is refused. binary64 computes
    // both.
    {
        const system::Molecule<Real> molecule =
            molecule_of<Real>({{"He", {"0", "0", "0"}}, {"He", {"0", "0", "1e-13"}}});
        const std::string gradient_error =
            error_text([&]() { return system::nuclear_repulsion_gradient(molecule); });
        if constexpr (scalar_traits<Real>::name == "binary32") {
            MAHOQC_CHECK(error_text([&]() { return system::nuclear_repulsion_energy(molecule); }) ==
                         "(no error)");
            MAHOQC_CHECK(gradient_error ==
                         "invalid_input at system.geometry: The nuclear repulsion gradient exceeds "
                         "the range of binary32");
        } else {
            MAHOQC_CHECK(gradient_error == "(no error)");
        }
    }
    // The binary32 size limit: the error of the energy.
    {
        std::vector<std::pair<std::string, std::array<std::string, 3>>> atoms;
        const std::int64_t count = system::binary32_atom_limit() + 1;
        for (std::int64_t k = 0; k < count; ++k) {
            atoms.push_back({"H", {std::to_string(2 * (k % 8)), std::to_string(2 * ((k / 8) % 8)),
                                   std::to_string(2 * (k / 64))}});
        }
        const system::Molecule<Real> molecule = molecule_of<Real>(atoms);
        const std::string energy_error =
            error_text([&]() { return system::nuclear_repulsion_energy(molecule); });
        const std::string gradient_error =
            error_text([&]() { return system::nuclear_repulsion_gradient(molecule); });
        MAHOQC_CHECK(gradient_error == energy_error);
        if constexpr (scalar_traits<Real>::name == "binary32") {
            MAHOQC_CHECK(gradient_error.rfind("invalid_input at system.geometry: The geometry has ", 0) == 0);
        } else {
            MAHOQC_CHECK(gradient_error == "(no error)");
        }
    }
}

} // namespace

int main(int argc, char** argv) {
    return mahoqc::test::run(argc, argv, [] {
        mahoqc::test::for_each_real_type([](auto type) { test_references(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_exact_cases(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_errors(type); });
    });
}
