#ifndef MAHOQC_CORE_CONSTANTS_HPP
#define MAHOQC_CORE_CONSTANTS_HPP

// Physical constants and unit conversion factors.
// See docs/design/units-and-constants.md.
//
// This header is the single definition site of the CODATA2022 constants set.
// Each value is the published decimal number, stored as text and converted to
// the working real type with correct rounding. Conversion factors are computed
// from these values by the expressions of the design document and are never
// stored.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"

#include <string_view>

namespace mahoqc::constants {

// A named, immutable set of physical constants, in SI units.
struct ConstantsSet {
    std::string_view name;
    std::string_view speed_of_light;                  // m s^-1, exact
    std::string_view planck_constant;                 // J Hz^-1, exact
    std::string_view elementary_charge;               // C, exact
    std::string_view boltzmann_constant;              // J K^-1, exact
    std::string_view avogadro_constant;               // mol^-1, exact
    std::string_view bohr_radius;                     // m
    std::string_view hartree_energy;                  // J
    std::string_view electron_mass_in_u;              // u
    std::string_view inverse_fine_structure_constant; // 1
};

// The CODATA 2022 recommended values; bibliography entry codata-2022.
inline constexpr ConstantsSet codata2022{
    .name = "CODATA2022",
    .speed_of_light = "299792458",
    .planck_constant = "6.62607015e-34",
    .elementary_charge = "1.602176634e-19",
    .boltzmann_constant = "1.380649e-23",
    .avogadro_constant = "6.02214076e23",
    .bohr_radius = "5.29177210544e-11",
    .hartree_energy = "4.3597447222060e-18",
    .electron_mass_in_u = "5.485799090441e-4",
    .inverse_fine_structure_constant = "137.035999177",
};

// Exact unit definitions. The thermochemical calorie is from the bibliography
// entry nist-sp811-2008.
inline constexpr std::string_view angstrom_in_metre = "1e-10";
inline constexpr std::string_view thermochemical_calorie_in_joule = "4.184";

// Test data: values tabulated in the bibliography entry codata-2022, which the
// computed factors must reproduce within the published uncertainty. They are
// not used in any computation.
namespace tabulated_codata2022 {
inline constexpr std::string_view hartree_in_electron_volt = "27.211386245981";
inline constexpr std::string_view hartree_in_electron_volt_uncertainty = "0.000000000030";
inline constexpr std::string_view hartree_in_kelvin = "3.1577502480398e5";
inline constexpr std::string_view hartree_in_kelvin_uncertainty = "0.0000000000034e5";
} // namespace tabulated_codata2022

// Conversion factors out of Hartree atomic units, at the working precision of
// Real. To convert a value in atomic units, multiply by the factor; to convert
// into atomic units, divide by it.
template <RealScalar Real> struct UnitConversion {
    static Real bohr_to_angstrom(const ConstantsSet& set = codata2022);
    static Real hartree_to_electron_volt(const ConstantsSet& set = codata2022);
    static Real hartree_to_kilojoule_per_mole(const ConstantsSet& set = codata2022);
    static Real hartree_to_kilocalorie_per_mole(const ConstantsSet& set = codata2022);
    static Real hartree_to_reciprocal_centimetre(const ConstantsSet& set = codata2022);
    static Real hartree_to_kelvin(const ConstantsSet& set = codata2022);
    static Real atomic_mass_unit_to_electron_mass(const ConstantsSet& set = codata2022);
    static Real speed_of_light_in_atomic_units(const ConstantsSet& set = codata2022);
};

template <RealScalar Real> Real UnitConversion<Real>::bohr_to_angstrom(const ConstantsSet& set) {
    const Real bohr_radius = parse_decimal<Real>(set.bohr_radius);
    const Real angstrom = parse_decimal<Real>(angstrom_in_metre);
    return bohr_radius / angstrom;
}

template <RealScalar Real>
Real UnitConversion<Real>::hartree_to_electron_volt(const ConstantsSet& set) {
    const Real hartree_energy = parse_decimal<Real>(set.hartree_energy);
    const Real elementary_charge = parse_decimal<Real>(set.elementary_charge);
    return hartree_energy / elementary_charge;
}

template <RealScalar Real>
Real UnitConversion<Real>::hartree_to_kilojoule_per_mole(const ConstantsSet& set) {
    const Real hartree_energy = parse_decimal<Real>(set.hartree_energy);
    const Real avogadro_constant = parse_decimal<Real>(set.avogadro_constant);
    return hartree_energy * avogadro_constant / Real(1000);
}

template <RealScalar Real>
Real UnitConversion<Real>::hartree_to_kilocalorie_per_mole(const ConstantsSet& set) {
    const Real hartree_energy = parse_decimal<Real>(set.hartree_energy);
    const Real avogadro_constant = parse_decimal<Real>(set.avogadro_constant);
    const Real calorie = parse_decimal<Real>(thermochemical_calorie_in_joule);
    return hartree_energy * avogadro_constant / (Real(1000) * calorie);
}

template <RealScalar Real>
Real UnitConversion<Real>::hartree_to_reciprocal_centimetre(const ConstantsSet& set) {
    const Real hartree_energy = parse_decimal<Real>(set.hartree_energy);
    const Real planck_constant = parse_decimal<Real>(set.planck_constant);
    const Real speed_of_light = parse_decimal<Real>(set.speed_of_light);
    return hartree_energy / (planck_constant * speed_of_light * Real(100));
}

template <RealScalar Real> Real UnitConversion<Real>::hartree_to_kelvin(const ConstantsSet& set) {
    const Real hartree_energy = parse_decimal<Real>(set.hartree_energy);
    const Real boltzmann_constant = parse_decimal<Real>(set.boltzmann_constant);
    return hartree_energy / boltzmann_constant;
}

template <RealScalar Real>
Real UnitConversion<Real>::atomic_mass_unit_to_electron_mass(const ConstantsSet& set) {
    const Real electron_mass_in_u = parse_decimal<Real>(set.electron_mass_in_u);
    return Real(1) / electron_mass_in_u;
}

template <RealScalar Real>
Real UnitConversion<Real>::speed_of_light_in_atomic_units(const ConstantsSet& set) {
    return parse_decimal<Real>(set.inverse_fine_structure_constant);
}

extern template struct UnitConversion<Binary32>;
extern template struct UnitConversion<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
extern template struct UnitConversion<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
extern template struct UnitConversion<MultiPrecision>;
#endif

} // namespace mahoqc::constants

#endif
