#ifndef MAHOQC_NDDO_TESTS_SUPPORT_HPP
#define MAHOQC_NDDO_TESTS_SUPPORT_HPP

// Checks with the limits of docs/verification/nddo.md, "Limits", and molecules for the tests.

#include "mahoqc/core/constants.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/nddo/calculation.hpp"
#include "mahoqc/nddo/constants.hpp"
#include "mahoqc/nddo/pair_integrals.hpp"

#include <array>
#include <iostream>
#include <map>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace mahoqc::test {

inline int& failures() {
    static int count = 0;
    return count;
}

inline void check(bool passed, const std::string& what) {
    if (!passed) {
        ++failures();
        std::cerr << "FAILED: " << what << "\n";
    }
}

// The largest ratio of a difference to its limit, printed for each kind of comparison, so that the
// distance of a test from its limits is seen.
inline std::map<std::string, Binary64>& ratios() {
    static std::map<std::string, Binary64> instance;
    return instance;
}

template <RealScalar Real>
void near(const Real& value, const Real& expected, const Real& limit, const std::string& kind,
          const std::string& what) {
    const Real difference = math::abs(Real(value - expected));
    if (!(difference <= limit)) {
        check(false, kind + ", " + what + ": " + format_decimal(value) + ", expected " +
                         format_decimal(expected) + ", limit " + format_decimal(limit));
        return;
    }
    const std::string key = kind + " [" + std::string(scalar_traits<Real>::name) + "]";
    ratios()[key] = math::max(ratios()[key], math::convert<Binary64>(Real(difference / limit)));
}

// The call must throw an Error of this kind at this location.
template <typename Call>
void refused(ErrorKind kind, const std::string& location, const std::string& what, Call call) {
    try {
        call();
    } catch (const Error& error) {
        check(error.kind() == kind && error.location() == location,
              what + ": " + std::string(to_string(error.kind())) + " at \"" + error.location() +
                  "\": " + error.what());
        return;
    }
    check(false, what + " is not refused");
}

template <RealScalar Real> Real epsilon() { return scalar_traits<Real>::epsilon(); }
template <RealScalar Real> Real number(std::string_view text) { return parse_decimal<Real>(text); }

template <RealScalar Real> Real method_bohr() { return number<Real>(nddo::mndo1977.bohr_in_angstrom); }
template <RealScalar Real> Real method_hartree() {
    return number<Real>(nddo::mndo1977.hartree_in_electronvolt);
}

// A molecule from symbols and positions in angstrom.
template <RealScalar Real> struct Geometry {
    std::vector<std::string> symbols;
    std::vector<std::array<Real, 3>> positions;
};

template <RealScalar Real>
system::Molecule<Real> molecule(const Geometry<Real>& geometry, int charge = 0, int multiplicity = 1) {
    io::SystemInput<Real> input;
    input.charge = charge;
    input.multiplicity = multiplicity;
    const Real angstrom = constants::UnitConversion<Real>::bohr_to_angstrom();
    for (std::size_t i = 0; i < geometry.symbols.size(); ++i) {
        io::Atom<Real> atom;
        atom.element = geometry.symbols[i];
        for (std::size_t k = 0; k < 3; ++k) { atom.position[k] = geometry.positions[i][k] / angstrom; }
        input.geometry.atoms.push_back(atom);
    }
    return system::make_molecule(input);
}

// The limit of a total energy at a fixed density, in the hartree of the method.
template <RealScalar Real> Real energy_limit(const nddo::Hamiltonian<Real>& hamiltonian) {
    Real atoms(0);
    for (std::size_t a = 0; a < hamiltonian.sites().size(); ++a) {
        atoms += math::abs(hamiltonian.element(a).atom_energy);
    }
    const Real functions = math::from_integer<Real>(hamiltonian.functions());
    return functions * Real(100) * epsilon<Real>() * math::max(Real(1), atoms);
}

// Calls test(std::type_identity<Real>{}) for every enabled real type.
template <typename Test> void for_each_real_type(Test test) {
    test(std::type_identity<Binary32>{});
    test(std::type_identity<Binary64>{});
#if defined(MAHOQC_ENABLE_BINARY128)
    test(std::type_identity<Binary128>{});
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    test(std::type_identity<MultiPrecision>{});
#endif
}

inline int finish() {
    for (const auto& [kind, ratio] : ratios()) {
        std::cout << kind << ": largest difference " << ratio << " of the limit\n";
    }
    std::cout << failures() << " failures\n";
    return failures() == 0 ? 0 : 1;
}

} // namespace mahoqc::test

#endif
