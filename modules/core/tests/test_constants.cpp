#include "test_support.hpp"

#include "mahoqc/core/constants.hpp"
#include "mahoqc/core/decimal.hpp"
#include "reference_values.hpp"

#include <string_view>

namespace {

using mahoqc::parse_decimal;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace constants = mahoqc::constants;
namespace math = mahoqc::math;

// Whether `value` is the conversion factor whose exact value has the decimal
// expansion `exact_digits`, which reference_values.hpp gives to 100 digits from
// exact rational arithmetic.
//
// Floating-point comparison tolerance: the reference is parsed with correct
// rounding, half a unit in the last place. A computed factor carries at most
// three decimal conversions and three operations, each within half a unit, so
// the two differ by less than 4 epsilon relative. The tolerance does not
// depend on the type, so a factor computed at lower precision fails for the
// wider types.
template <RealScalar Real> bool is_factor(const Real& value, std::string_view exact_digits) {
    const Real reference = parse_decimal<Real>(exact_digits);
    return mahoqc::test::agree(value, reference, 4);
}

// Whether the reference value itself begins with the digits that the table of
// derived conversion factors in docs/design/units-and-constants.md prints.
template <RealScalar Real>
bool table_agrees(std::string_view exact_digits, std::string_view table_digits) {
    const Real exact = parse_decimal<Real>(exact_digits);
    const Real table = parse_decimal<Real>(table_digits);
    // The table gives 14 significant digits.
    return math::abs(Real(exact - table)) <= parse_decimal<Real>("1e-13") * math::abs(table);
}

template <RealScalar Real> void test_conversion_factors() {
    using Conversion = constants::UnitConversion<Real>;
    namespace reference = mahoqc::test::reference;

    MAHOQC_CHECK(is_factor(Conversion::bohr_to_angstrom(), reference::bohr_to_angstrom));
    MAHOQC_CHECK(
        is_factor(Conversion::hartree_to_electron_volt(), reference::hartree_to_electron_volt));
    MAHOQC_CHECK(is_factor(Conversion::hartree_to_kilojoule_per_mole(),
                           reference::hartree_to_kilojoule_per_mole));
    MAHOQC_CHECK(is_factor(Conversion::hartree_to_kilocalorie_per_mole(),
                           reference::hartree_to_kilocalorie_per_mole));
    MAHOQC_CHECK(is_factor(Conversion::hartree_to_reciprocal_centimetre(),
                           reference::hartree_to_reciprocal_centimetre));
    MAHOQC_CHECK(is_factor(Conversion::hartree_to_kelvin(), reference::hartree_to_kelvin));
    MAHOQC_CHECK(is_factor(Conversion::atomic_mass_unit_to_electron_mass(),
                           reference::atomic_mass_unit_to_electron_mass));
    MAHOQC_CHECK(Conversion::speed_of_light_in_atomic_units() ==
                 parse_decimal<Real>("137.035999177"));

    // The factors that the reference tabulates agree with the tabulated values
    // within the published standard uncertainty, plus the rounding of Real.
    const Real rounding = Real(8) * scalar_traits<Real>::epsilon();
    {
        const Real tabulated =
            parse_decimal<Real>(constants::tabulated_codata2022::hartree_in_electron_volt);
        const Real uncertainty = parse_decimal<Real>(
            constants::tabulated_codata2022::hartree_in_electron_volt_uncertainty);
        const Real difference = math::abs(Real(Conversion::hartree_to_electron_volt() - tabulated));
        MAHOQC_CHECK(difference <= uncertainty + rounding * tabulated);
    }
    {
        const Real tabulated =
            parse_decimal<Real>(constants::tabulated_codata2022::hartree_in_kelvin);
        const Real uncertainty =
            parse_decimal<Real>(constants::tabulated_codata2022::hartree_in_kelvin_uncertainty);
        const Real difference = math::abs(Real(Conversion::hartree_to_kelvin() - tabulated));
        MAHOQC_CHECK(difference <= uncertainty + rounding * tabulated);
    }

    // Consistency of the factors with each other.
    const Real kilojoule = Conversion::hartree_to_kilojoule_per_mole();
    const Real kilocalorie = Conversion::hartree_to_kilocalorie_per_mole();
    const Real calorie = parse_decimal<Real>(constants::thermochemical_calorie_in_joule);
    MAHOQC_CHECK(mahoqc::test::agree(Real(kilojoule / kilocalorie), calorie, 8));

    // An explicitly named set gives the same result as the default.
    MAHOQC_CHECK(Conversion::bohr_to_angstrom(constants::codata2022) ==
                 Conversion::bohr_to_angstrom());
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::establish_numerical_context();
        MAHOQC_CHECK(constants::codata2022.name == "CODATA2022");
        namespace reference = mahoqc::test::reference;
        MAHOQC_CHECK(table_agrees<mahoqc::Binary64>(reference::bohr_to_angstrom, "0.529177210544"));
        MAHOQC_CHECK(
            table_agrees<mahoqc::Binary64>(reference::hartree_to_electron_volt, "27.211386245981"));
        MAHOQC_CHECK(table_agrees<mahoqc::Binary64>(reference::hartree_to_kilojoule_per_mole,
                                                    "2625.4996394792"));
        MAHOQC_CHECK(table_agrees<mahoqc::Binary64>(reference::hartree_to_kilocalorie_per_mole,
                                                    "627.50947406290"));
        MAHOQC_CHECK(table_agrees<mahoqc::Binary64>(reference::hartree_to_reciprocal_centimetre,
                                                    "219474.63136314"));
        MAHOQC_CHECK(
            table_agrees<mahoqc::Binary64>(reference::hartree_to_kelvin, "315775.02480399"));
        MAHOQC_CHECK(table_agrees<mahoqc::Binary64>(reference::atomic_mass_unit_to_electron_mass,
                                                    "1822.8884862781"));
        mahoqc::test::for_each_real_type(
            []<typename Real>(std::type_identity<Real>) { test_conversion_factors<Real>(); });
    });
}
