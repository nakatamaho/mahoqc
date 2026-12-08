// Tests of the molecule (molecule.hpp) for every enabled real type: the
// nuclear repulsion energy against exact rational values and high-precision
// references from the generator, its invariants, the summation order, the
// validation errors with their kinds, locations, and messages, and the order of
// the checks. See docs/verification/system.md, "Nuclear repulsion energy" and
// "Tolerances".
//
// The program takes "--mpfr-precision <bits>"; CTest runs it at 256, 512, and
// 1024 bits (case 3 of the plan).

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/system/molecule.hpp"
#include "reference_values.hpp"
#include "test_support.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using mahoqc::ErrorKind;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::io::InputSource;
namespace math = mahoqc::math;
namespace reference = mahoqc::test::reference;

struct AtomText {
    std::string element;
    std::array<std::string, 3> position;
};

// The `numerics` section for Real at the precision of the process.
template <RealScalar Real> std::string numerics() {
    std::string text = R"("numerics": {"scalar_type": ")" + std::string(scalar_traits<Real>::name) +
                       "\"";
    if constexpr (scalar_traits<Real>::name == "mpfr") {
        text += ", \"precision_bits\": " + std::to_string(scalar_traits<Real>::precision());
    }
    return text + "}";
}

template <RealScalar Real>
std::string inline_document(std::string_view unit, const std::vector<AtomText>& atoms,
                            std::string_view charge, std::string_view multiplicity) {
    std::string text = R"({"schema": {"name": "mahoqc-input", "version": 1}, "system": {)"
                       R"("geometry": {"unit": ")" +
                       std::string(unit) + R"(", "atoms": [)";
    for (std::size_t index = 0; index < atoms.size(); ++index) {
        text += (index == 0 ? "" : ", ");
        text += R"({"element": ")" + atoms[index].element + R"(", "position": [)" +
                atoms[index].position[0] + ", " + atoms[index].position[1] + ", " +
                atoms[index].position[2] + "]}";
    }
    text += R"(]}, "charge": )" + std::string(charge) + R"(, "multiplicity": )" +
            std::string(multiplicity) + "}, " + numerics<Real>() + "}";
    return text;
}

template <RealScalar Real>
std::string file_document(std::string_view file, std::string_view charge,
                          std::string_view multiplicity) {
    return R"({"schema": {"name": "mahoqc-input", "version": 1}, "system": {)"
           R"("geometry": {"file": ")" +
           std::string(file) + R"("}, "charge": )" + std::string(charge) +
           R"(, "multiplicity": )" + std::string(multiplicity) + "}, " + numerics<Real>() + "}";
}

template <RealScalar Real>
mahoqc::io::SystemInput<Real> read_system(const std::string& document, const InputSource& source) {
    return mahoqc::io::read_input<Real>(mahoqc::io::parse_json(document), source).system;
}

const InputSource standard_input = mahoqc::io::input_source_for_standard_input();

template <RealScalar Real>
mahoqc::system::Molecule<Real> read_molecule(const std::string& document,
                                             const InputSource& source = standard_input) {
    return mahoqc::system::make_molecule(read_system<Real>(document, source));
}

template <RealScalar Real>
Real energy_of(const std::string& document, const InputSource& source = standard_input) {
    return mahoqc::system::nuclear_repulsion_energy(read_molecule<Real>(document, source));
}

void write_text(const std::filesystem::path& path, std::string_view text) {
    std::ofstream stream(path, std::ios::binary);
    stream.write(text.data(), static_cast<std::streamsize>(text.size()));
}

std::vector<AtomText> atoms_of(const reference::Geometry& geometry) {
    std::vector<AtomText> atoms;
    for (const reference::Atom& atom : geometry.atoms) {
        atoms.push_back(AtomText{std::string(atom.element),
                                 {std::string(atom.position[0]), std::string(atom.position[1]),
                                  std::string(atom.position[2])}});
    }
    return atoms;
}

// The multiplicity that makes a neutral molecule admissible: 1 for an even
// and 2 for an odd sum of the atomic numbers.
std::string neutral_multiplicity(const std::vector<AtomText>& atoms) {
    std::int64_t sum = 0;
    for (const AtomText& atom : atoms) {
        sum += *mahoqc::system::atomic_number(atom.element);
    }
    return (sum % 2 == 0) ? "1" : "2";
}

std::int64_t pair_count(std::size_t atoms) {
    const std::int64_t n = static_cast<std::int64_t>(atoms);
    return n * (n - 1) / 2;
}

template <RealScalar Real> constexpr bool is_type(std::string_view name) {
    return scalar_traits<Real>::name == name;
}

// Whether the reader of Real accepts every coordinate of the geometry, as the
// generator found; always for mpfr, whose exponent range covers every case.
template <RealScalar Real> bool applicable(const reference::Geometry& geometry) {
    if constexpr (is_type<Real>("binary32")) {
        return geometry.applicable[0];
    } else if constexpr (is_type<Real>("binary64")) {
        return geometry.applicable[1];
    } else if constexpr (is_type<Real>("binary128")) {
        return geometry.applicable[2];
    } else {
        return true;
    }
}

// Whether the generator found a component square below the smallest normal
// number of Real in the stored positions; mpfr has no subnormal numbers.
template <RealScalar Real> bool subnormal_component(const reference::Geometry& geometry) {
    if constexpr (is_type<Real>("binary32")) {
        return geometry.subnormal[0];
    } else if constexpr (is_type<Real>("binary64")) {
        return geometry.subnormal[1];
    } else if constexpr (is_type<Real>("binary128")) {
        return geometry.subnormal[2];
    } else {
        return false;
    }
}

// --- Tolerances (docs/verification/system.md, "Tolerances"), all of kind
// floating_point.
//
// The plan's evaluation bound is gamma_k = k u / (1 - k u) with k = m + 6, or
// m + 9 with a subnormal component square; with the input bound e_in, the
// computed energy x satisfies |x - E| <= c_k |E|, c_k = (1 + gamma_k)(1 + e_in) - 1
// (c_k = gamma_k when the reference is exact). The comparisons below differ
// from that statement in two ways, and `comparison_margin` adds two units to k
// to cover both:
//
//   - They are made against r, the reference rounded to Real, |r - E| <= u |E|.
//     Then |x - r| <= (c_k + u) / (1 - u) |r|, and since
//     c_{k+2} - c_k >= gamma_{k+2} - gamma_k >= 2u, the bound c_{k+2} |r|
//     exceeds it by at least u (1 - (c_k + u) / (1 - u)) |r|.
//   - The tolerance and the comparison are evaluated in Real. The tolerance is
//     formed as e_ev + e_in + e_ev e_in from nonnegative operands, so each of
//     its roundings, and those of the product with |r| and of the difference
//     x - r, is relative. On any term at most twelve act: two in gamma_k; six
//     in e_in (two in kappa = gamma_3, the parsed factor, kappa times the
//     factor, 1 - epsilon, the quotient); two in the combination; two in the
//     comparison. They lower the computed bound by at most about
//     12 u c_{k+2} |r|.
//
// within() checks that every tolerance is at most 1/16; then c_k <= 1/16 and
// 12 u c_{k+2} <= (3/4) u, below the excess u (1 - (c_k + u) / (1 - u)) > (9/10) u
// of the first point, so no correct result fails.

constexpr std::int64_t comparison_margin = 2;

template <RealScalar Real> Real unit_roundoff() {
    return scalar_traits<Real>::epsilon() / Real(2);
}

template <RealScalar Real> Real gamma(std::int64_t k) {
    const Real ku = math::from_integer<Real>(k) * unit_roundoff<Real>();
    MAHOQC_CHECK(ku < Real(1));
    return ku / (Real(1) - ku);
}

template <RealScalar Real> Real evaluation_tolerance(std::int64_t pairs, bool subnormal) {
    return gamma<Real>(pairs + (subnormal ? 9 : 6) + comparison_margin);
}

// e_in = epsilon / (1 - epsilon), epsilon = kappa * factor, kappa = u for bohr
// and gamma_3 for angstrom. The plan requires epsilon < 1.
template <RealScalar Real> Real input_tolerance(const Real& factor, bool angstrom) {
    const Real kappa = angstrom ? gamma<Real>(3) : unit_roundoff<Real>();
    const Real epsilon = kappa * factor;
    MAHOQC_CHECK(epsilon < Real(1));
    return epsilon / (Real(1) - epsilon);
}

// (1 + e_ev)(1 + e_in) - 1, formed as e_ev + e_in + e_ev e_in so that every
// rounding is relative.
template <RealScalar Real> Real combined_tolerance(const Real& evaluation, const Real& input) {
    const Real sum = evaluation + input;
    const Real product = evaluation * input;
    return sum + product;
}

// |value - expected| <= tolerance |expected|, for a tolerance of at most 1/16
// (the condition of the argument above).
template <RealScalar Real>
bool within(const Real& value, const Real& expected, const Real& tolerance) {
    MAHOQC_CHECK(Real(16) * tolerance <= Real(1));
    const Real difference = math::abs(Real(value - expected));
    const Real bound = tolerance * math::abs(expected);
    return difference <= bound;
}

// The association s = (d_x d_x + d_y d_y) + d_z d_z of docs/design/system.md,
// "Evaluation", step 2. With d = (d_x, 1, 1) and N = d_x^2 an exact multiple
// of 4 in [2^p, 2^(p+1)), the spacing of Real at N is 2: N + 1 is a tie that
// rounds to the even neighbour N, so the specified association gives
// (N + 1) + 1 -> N, while d_x d_x + (1 + 1) gives N + 2 exactly. d_x = 2^(p/2)
// for even p and 3 * 2^((p-3)/2) for odd p (N = 9 * 2^(p-3)).
template <RealScalar Real> void test_squared_distance_association() {
    const int precision = static_cast<int>(scalar_traits<Real>::precision());
    const bool even = precision % 2 == 0;
    Real dx = even ? Real(1) : Real(3);
    const int doublings = even ? precision / 2 : (precision - 3) / 2;
    for (int step = 0; step < doublings; ++step) {
        dx = Real(2) * dx;
    }
    const Real n = dx * dx; // exact: at most four significant bits
    const std::array<Real, 3> origin{Real(0), Real(0), Real(0)};
    const std::array<Real, 3> point{dx, Real(1), Real(1)};
    MAHOQC_CHECK(mahoqc::system::detail::squared_distance(point, origin) == n);
    MAHOQC_CHECK(mahoqc::system::detail::squared_distance(origin, point) == n);
    // The other association differs, so the test discriminates.
    const Real two = Real(1) + Real(1);
    const Real other = n + two;
    MAHOQC_CHECK(other != n);
    MAHOQC_CHECK(other - n == Real(2));
}

// --- Cases 1, 2, 3, and 5 of the plan.

template <RealScalar Real> void test_reference_geometries() {
    for (const reference::Geometry& geometry : reference::geometries) {
        if (!applicable<Real>(geometry)) {
            continue;
        }
        const std::vector<AtomText> atoms = atoms_of(geometry);
        const std::string document =
            inline_document<Real>(geometry.unit, atoms, "0", neutral_multiplicity(atoms));
        const Real energy = energy_of<Real>(document);
        const Real expected = mahoqc::parse_decimal<Real>(geometry.energy);
        const std::int64_t pairs = pair_count(atoms.size());
        bool passed = false;
        if (atoms.size() == 1) {
            // An empty sum: positive zero.
            passed = mahoqc::test::same_representation(energy, Real(0));
        } else if (geometry.exact && atoms.size() == 2) {
            // One correctly rounded division of exact operands.
            passed = mahoqc::test::same_representation(energy, expected);
        } else if (geometry.exact) {
            // Exact inputs and distances; only the divisions and the
            // additions round.
            passed = within(energy, expected, evaluation_tolerance<Real>(pairs, false));
        } else {
            const Real evaluation =
                evaluation_tolerance<Real>(pairs, subnormal_component<Real>(geometry));
            const Real input = input_tolerance<Real>(
                mahoqc::parse_decimal<Real>(geometry.input_factor), geometry.unit == "angstrom");
            passed = within(energy, expected, combined_tolerance(evaluation, input));
        }
        MAHOQC_CHECK(passed);
        if (!passed) {
            std::cerr << "    geometry " << geometry.name << ": " << mahoqc::format_decimal(energy)
                      << " against " << geometry.energy.substr(0, 40) << "\n";
        }
        // Case 5: the recursive sum in the specified order, emulated by the
        // generator in binary32 from exact rationals.
        if (is_type<Real>("binary32") && !geometry.binary32_sum.empty()) {
            const Real emulated = mahoqc::parse_decimal<Real>(geometry.binary32_sum);
            MAHOQC_CHECK(mahoqc::test::same_representation(energy, emulated));
        }
    }
}

// The single atom is written 0e+00 in the forms of scalar-types.md that give
// the fewest digits.
template <RealScalar Real> void test_single_atom_output() {
    const Real energy = energy_of<Real>(
        inline_document<Real>("bohr", {{"Og", {"1", "2", "3"}}}, "0", "1"));
    MAHOQC_CHECK(mahoqc::test::same_representation(energy, Real(0)));
    if constexpr (is_type<Real>("binary32") || is_type<Real>("binary64")) {
        MAHOQC_CHECK(mahoqc::format_decimal(energy) == "0e+00");
    }
}

// --- Case 4 of the plan: invariants.

template <RealScalar Real>
mahoqc::system::Molecule<Real> transformed(mahoqc::io::SystemInput<Real> input, bool negate,
                                           bool double_coordinates) {
    for (mahoqc::io::Atom<Real>& atom : input.geometry.atoms) {
        for (Real& coordinate : atom.position) {
            if (negate) {
                coordinate = -coordinate;
            }
            if (double_coordinates) {
                coordinate = Real(2) * coordinate;
            }
        }
    }
    return mahoqc::system::make_molecule(input);
}

template <RealScalar Real> void test_invariants() {
    for (const reference::Geometry& geometry : reference::geometries) {
        if (!applicable<Real>(geometry) || geometry.atoms.size() < 2) {
            continue;
        }
        const std::vector<AtomText> atoms = atoms_of(geometry);
        const std::string multiplicity = neutral_multiplicity(atoms);
        const mahoqc::io::SystemInput<Real> input =
            read_system<Real>(inline_document<Real>(geometry.unit, atoms, "0", multiplicity),
                              standard_input);
        const Real energy =
            mahoqc::system::nuclear_repulsion_energy(mahoqc::system::make_molecule(input));

        // Reflection x -> -x of every coordinate: bitwise identical.
        const Real reflected = mahoqc::system::nuclear_repulsion_energy(
            transformed(input, /*negate=*/true, /*double_coordinates=*/false));
        MAHOQC_CHECK(mahoqc::test::same_representation(reflected, energy));

        // Scaling by 2: bitwise half, away from underflow, so not for a
        // geometry with a subnormal component square.
        if (!subnormal_component<Real>(geometry)) {
            const Real scaled = mahoqc::system::nuclear_repulsion_energy(
                transformed(input, /*negate=*/false, /*double_coordinates=*/true));
            const Real half = energy / Real(2);
            MAHOQC_CHECK(mahoqc::test::same_representation(scaled, half));
        }

        // Translation by an integer vector of a geometry with integer
        // coordinates: bitwise identical, because the differences are exact.
        if (geometry.exact) {
            const std::array<std::int64_t, 3> shift{7, -3, 11};
            std::vector<AtomText> moved = atoms;
            for (AtomText& atom : moved) {
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    atom.position[axis] =
                        std::to_string(std::stoll(atom.position[axis]) + shift[axis]);
                }
            }
            const Real translated =
                energy_of<Real>(inline_document<Real>(geometry.unit, moved, "0", multiplicity));
            MAHOQC_CHECK(mahoqc::test::same_representation(translated, energy));
        }

        // Permutation of the atoms (reversed) and of the axes (x, y, z) to
        // (y, z, x): both results are within the evaluation bound of the
        // exact energy of the same stored positions, so they agree within
        // (1 + gamma_k)^2 - 1 <= gamma_2k.
        std::vector<AtomText> permuted;
        for (std::size_t index = atoms.size(); index-- > 0;) {
            const AtomText& atom = atoms[index];
            permuted.push_back(AtomText{atom.element,
                                        {atom.position[1], atom.position[2], atom.position[0]}});
        }
        const Real permuted_energy =
            energy_of<Real>(inline_document<Real>(geometry.unit, permuted, "0", multiplicity));
        const std::int64_t k = pair_count(atoms.size()) +
                               (subnormal_component<Real>(geometry) ? 9 : 6) + comparison_margin;
        MAHOQC_CHECK(within(permuted_energy, energy, gamma<Real>(2 * k)));
    }
}

// --- The molecule itself.

template <RealScalar Real> void test_molecule_contents() {
    mahoqc::test::TemporaryDirectory directory;
    write_text(directory.path() / "water.xyz", "3\n\nO 0 0 0.1173\n  H 0 0.7572 -0.4692\n"
                                               "H 0 -0.7572 -0.4692\n");
    const InputSource source = mahoqc::io::input_source_for_file(directory.path() / "case.json");
    const std::string document = file_document<Real>("water.xyz", "-1", "2");
    const mahoqc::io::SystemInput<Real> input = read_system<Real>(document, source);
    const mahoqc::system::Molecule<Real> molecule = mahoqc::system::make_molecule(input);
    MAHOQC_CHECK(molecule.geometry_file() == "water.xyz");
    MAHOQC_CHECK(molecule.charge() == -1 && molecule.multiplicity() == 2);
    MAHOQC_CHECK(molecule.electron_counts().total == 11);
    MAHOQC_CHECK(molecule.electron_counts().alpha == 6 && molecule.electron_counts().beta == 5);
    const auto& nuclei = molecule.nuclei();
    MAHOQC_CHECK(nuclei.size() == 3);
    MAHOQC_CHECK(nuclei[0].atomic_number == 8 && nuclei[1].atomic_number == 1 &&
                 nuclei[2].atomic_number == 1);
    MAHOQC_CHECK(nuclei[0].line == 3 && nuclei[1].line == 4 && nuclei[2].line == 5);
    for (std::size_t index = 0; index < 3; ++index) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            MAHOQC_CHECK(mahoqc::test::same_representation(nuclei[index].position[axis],
                                                           input.geometry.atoms[index].position[axis]));
        }
    }
    MAHOQC_CHECK(mahoqc::system::element_symbol(nuclei[0].atomic_number) == "O");

    // An inline geometry: no file and line 0.
    const mahoqc::system::Molecule<Real> triangle = read_molecule<Real>(inline_document<Real>(
        "bohr", {{"H", {"0", "0", "0"}}, {"H", {"3", "0", "0"}}, {"H", {"0", "4", "0"}}}, "0",
        "2"));
    MAHOQC_CHECK(triangle.geometry_file().empty());
    MAHOQC_CHECK(triangle.nuclei()[2].line == 0);
    // GEO-EQ-002 for exact operands: the distances 3, 4, 5.
    const auto& vertices = triangle.nuclei();
    MAHOQC_CHECK(mahoqc::system::internuclear_distance(vertices[0], vertices[1]) == Real(3));
    MAHOQC_CHECK(mahoqc::system::internuclear_distance(vertices[0], vertices[2]) == Real(4));
    MAHOQC_CHECK(mahoqc::system::internuclear_distance(vertices[1], vertices[2]) == Real(5));
    MAHOQC_CHECK(mahoqc::system::internuclear_distance(vertices[2], vertices[1]) == Real(5));
}

// --- Case 6 of the plan: errors.

// Distances per type: `too_small` apart, the square of the distance is below
// the smallest normal number but every coordinate is representable;
// `too_large` apart, the square is not finite.
template <RealScalar Real> std::string too_small() {
    if constexpr (is_type<Real>("binary32")) {
        return "1e-30";
    } else if constexpr (is_type<Real>("binary64")) {
        return "1e-160";
    } else if constexpr (is_type<Real>("binary128")) {
        return "1e-2470";
    } else {
        return "1e-200000000";
    }
}

template <RealScalar Real> std::string too_large() {
    if constexpr (is_type<Real>("binary32")) {
        return "1e20";
    } else if constexpr (is_type<Real>("binary64")) {
        return "1e160";
    } else if constexpr (is_type<Real>("binary128")) {
        return "1e2500";
    } else {
        return "1e200000000";
    }
}

template <RealScalar Real> void test_errors() {
    const std::string type(scalar_traits<Real>::name);
    const std::string element_reason =
        " is not an element symbol; the elements with atomic numbers 1 to 118 are accepted";
    const std::vector<AtomText> h2{{"H", {"0", "0", "0"}}, {"H", {"0", "0", "1.4"}}};

    // Unknown element symbols, inline.
    MAHOQC_CHECK_ERROR(read_molecule<Real>(inline_document<Real>(
                           "bohr", {{"H", {"0", "0", "0"}}, {"Xx", {"0", "0", "1"}}}, "0", "1")),
                       ErrorKind::invalid_input, "system.geometry.atoms[1].element",
                       "\"Xx\"" + element_reason);
    MAHOQC_CHECK_ERROR(
        read_molecule<Real>(inline_document<Real>("bohr", {{"D", {"0", "0", "0"}}}, "0", "2")),
        ErrorKind::invalid_input, "system.geometry.atoms[0].element", "\"D\"" + element_reason);

    // Charge and multiplicity.
    MAHOQC_CHECK_ERROR(read_molecule<Real>(inline_document<Real>("bohr", h2,
                                                                 "-9223372036854775808", "1")),
                       ErrorKind::invalid_input, "system.charge",
                       "The charge -9223372036854775808 gives an electron count outside the range "
                       "of a signed 64-bit integer");
    MAHOQC_CHECK_ERROR(read_molecule<Real>(inline_document<Real>("bohr", h2, "3", "2")),
                       ErrorKind::invalid_input, "system.charge",
                       "The charge 3 exceeds the sum of the nuclear charges, 2; the electron count "
                       "would be -1");
    MAHOQC_CHECK_ERROR(read_molecule<Real>(inline_document<Real>("bohr", h2, "0", "5")),
                       ErrorKind::invalid_input, "system.multiplicity",
                       "Multiplicity 5 requires at least 4 electrons; the system has 2");
    MAHOQC_CHECK_ERROR(read_molecule<Real>(inline_document<Real>("bohr", h2, "0", "2")),
                       ErrorKind::invalid_input, "system.multiplicity",
                       "Multiplicity 2 is not possible with 2 electrons: the electron count and "
                       "multiplicity - 1 must be both even or both odd");

    // Coincident nuclei, inline, in pair order: (0, 3) is found before
    // (1, 2), and -0 equals +0.
    const std::vector<AtomText> coincident{{"H", {"0", "0", "0"}},
                                           {"He", {"1", "0", "0"}},
                                           {"He", {"1", "0", "0"}},
                                           {"H", {"0", "0", "-0"}}};
    MAHOQC_CHECK_ERROR(
        read_molecule<Real>(inline_document<Real>("bohr", coincident, "0", "1")),
        ErrorKind::invalid_input, "system.geometry.atoms[3]",
        "atoms[3] is at the same position as atoms[0] in " + type + "; two nuclei cannot coincide");

    // Two coordinates that coincide in binary32 only.
    const std::vector<AtomText> close{{"H", {"0", "0", "1"}}, {"H", {"0", "0", "1.00000001"}}};
    const std::string close_document = inline_document<Real>("bohr", close, "0", "1");
    if constexpr (is_type<Real>("binary32")) {
        MAHOQC_CHECK_ERROR(read_molecule<Real>(close_document), ErrorKind::invalid_input,
                           "system.geometry.atoms[1]",
                           "atoms[1] is at the same position as atoms[0] in binary32; two nuclei "
                           "cannot coincide");
    } else {
        MAHOQC_CHECK(energy_of<Real>(close_document) > Real(0));
    }

    // The range of the squared distance, inline.
    const std::string small_reason = " is too small to be computed in " + type +
                                     ": its square is below the smallest normal number";
    const std::string large_reason =
        " is too large to be computed in " + type + ": its square is not finite";
    MAHOQC_CHECK_ERROR(
        energy_of<Real>(inline_document<Real>(
            "bohr",
            {{"H", {"5", "0", "0"}}, {"H", {"0", "0", "0"}}, {"H", {"0", "0", too_small<Real>()}}},
            "1", "1")),
        ErrorKind::invalid_input, "system.geometry.atoms[2]",
        "The distance between atoms[1] and atoms[2]" + small_reason);
    MAHOQC_CHECK_ERROR(
        energy_of<Real>(inline_document<Real>(
            "bohr", {{"H", {"0", "0", "0"}}, {"H", {"0", "0", too_small<Real>()}}}, "0", "1")),
        ErrorKind::invalid_input, "system.geometry.atoms[1]",
        "The distance between atoms[0] and atoms[1]" + small_reason);
    MAHOQC_CHECK_ERROR(
        energy_of<Real>(inline_document<Real>(
            "bohr", {{"H", {"0", "0", "0"}}, {"H", {too_large<Real>(), "0", "0"}}}, "0", "1")),
        ErrorKind::invalid_input, "system.geometry.atoms[1]",
        "The distance between atoms[0] and atoms[1]" + large_reason);
    // The distances of binary32 are computed in the wider types.
    if constexpr (!is_type<Real>("binary32")) {
        MAHOQC_CHECK(energy_of<Real>(inline_document<Real>(
                         "bohr", {{"H", {"0", "0", "0"}}, {"H", {"0", "0", "1e-30"}}}, "0", "1")) >
                     Real(0));
        MAHOQC_CHECK(energy_of<Real>(inline_document<Real>(
                         "bohr", {{"H", {"0", "0", "0"}}, {"H", {"1e20", "0", "0"}}}, "0", "1")) >
                     Real(0));
    }

    // The same errors for a geometry in an XYZ file: located at the file,
    // with the file, the lines, and for an element the column.
    mahoqc::test::TemporaryDirectory directory;
    std::filesystem::create_directory(directory.path() / "molecules");
    const InputSource source = mahoqc::io::input_source_for_file(directory.path() / "case.json");
    const auto file_molecule = [&](const std::string& name, const std::string& text,
                                   std::string_view charge, std::string_view multiplicity)
        -> mahoqc::system::Molecule<Real> {
        write_text(directory.path() / "molecules" / name, text);
        return read_molecule<Real>(file_document<Real>("molecules/" + name, charge, multiplicity),
                                   source);
    };
    const auto file_energy = [&](const std::string& name, const std::string& text) -> Real {
        return mahoqc::system::nuclear_repulsion_energy(file_molecule(name, text, "0", "1"));
    };
    MAHOQC_CHECK_ERROR(file_molecule("element.xyz", "2\n\nH 0 0 0\n  Xx 0 0 1\n", "0", "1"),
                       ErrorKind::invalid_input, "system.geometry.file",
                       "molecules/element.xyz, line 4, column 3: \"Xx\"" + element_reason);
    MAHOQC_CHECK_ERROR(file_molecule("charge.xyz", "2\n\nH 0 0 0\nH 0 0 1\n", "3", "1"),
                       ErrorKind::invalid_input, "system.charge",
                       "The charge 3 exceeds the sum of the nuclear charges, 2; the electron count "
                       "would be -1");
    MAHOQC_CHECK_ERROR(
        file_molecule("coincident.xyz", "4\n\nH 0 0 0\nHe 1 0 0\nHe 1 0 0\nH 0 0 -0\n", "0", "1"),
        ErrorKind::invalid_input, "system.geometry.file",
        "molecules/coincident.xyz, lines 6 and 3: the atoms are at the same position in " + type +
            "; two nuclei cannot coincide");
    MAHOQC_CHECK_ERROR(file_energy("small.xyz", "3\nc\nHe 5 0 0\nH 0 0 0\nH 0 0 " +
                                                    too_small<Real>() + "\n"),
                       ErrorKind::invalid_input, "system.geometry.file",
                       "molecules/small.xyz, lines 4 and 5: the distance between the atoms" +
                           small_reason);
    MAHOQC_CHECK_ERROR(
        file_energy("large.xyz", "2\n\nH 0 0 0\nH " + too_large<Real>() + " 0 0\n"),
        ErrorKind::invalid_input, "system.geometry.file",
        "molecules/large.xyz, lines 3 and 4: the distance between the atoms" + large_reason);
    if constexpr (!is_type<Real>("binary32")) {
        MAHOQC_CHECK(file_energy("small-binary32.xyz", "2\n\nH 0 0 0\nH 0 0 1e-30\n") > Real(0));
        MAHOQC_CHECK(file_energy("large-binary32.xyz", "2\n\nH 0 0 0\nH 1e20 0 0\n") > Real(0));
    }

    // The running sum and the term, through the test seams of molecule.hpp:
    // no geometry of practical size reaches either check.
    const Real largest = scalar_traits<Real>::largest();
    MAHOQC_CHECK_ERROR(mahoqc::system::detail::add_term(largest, largest),
                       ErrorKind::invalid_input, "system.geometry",
                       "The nuclear repulsion energy exceeds the range of " + type);
    MAHOQC_CHECK(mahoqc::system::detail::add_term(Real(1), Real(2)) == Real(3));
    MAHOQC_CHECK_ERROR(mahoqc::system::detail::pair_term<Real>(1, Real(0)),
                       ErrorKind::internal_error, "",
                       "A term of the nuclear repulsion energy is not finite although its "
                       "distance is in range");
    MAHOQC_CHECK(mahoqc::system::detail::pair_term<Real>(13924, Real(4)) == Real(3481));
}

// --- The size limit of binary32 (docs/design/system.md, "Size limit of
// binary32"; docs/verification/system.md, "Size limit of binary32").

// A chain of `count` hydrogen atoms at x = 0, 1, ..., count - 1 bohr.
std::vector<AtomText> hydrogen_chain(std::int64_t count) {
    std::vector<AtomText> atoms;
    for (std::int64_t index = 0; index < count; ++index) {
        atoms.push_back(AtomText{"H", {std::to_string(index), "0", "0"}});
    }
    return atoms;
}

std::string hydrogen_chain_xyz(std::int64_t count) {
    std::string text = std::to_string(count) + "\nhydrogen chain\n";
    for (std::int64_t index = 0; index < count; ++index) {
        text += "H " + std::to_string(index) + " 0 0\n";
    }
    return text;
}

template <RealScalar Real> void test_size_limit() {
    namespace system = mahoqc::system;
    // The limit of the code against the generator, which finds it by
    // bisection on the definition of gamma_{m+6} in exact rational
    // arithmetic, not from the integer inequality of the code.
    for (const reference::SizeLimit& entry : reference::size_limits) {
        MAHOQC_CHECK(system::largest_atom_count_within_bound(
                         entry.precision, system::binary32_bound_denominator) == entry.atoms);
    }
    const reference::SizeLimit& binary32_entry = reference::size_limits[0];
    MAHOQC_CHECK(binary32_entry.precision == scalar_traits<mahoqc::Binary32>::precision());
    MAHOQC_CHECK(system::binary32_atom_limit() == binary32_entry.atoms);
    MAHOQC_CHECK_THROWS(system::largest_atom_count_within_bound(0, 1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(system::largest_atom_count_within_bound(63, 1), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(system::largest_atom_count_within_bound(24, 0), ErrorKind::internal_error);
    // 2^10 / 10001 < 6: not even one nucleus satisfies the bound.
    MAHOQC_CHECK_THROWS(system::largest_atom_count_within_bound(10, 10000),
                        ErrorKind::internal_error);

    // At the limit every type is accepted; one more atom is rejected in
    // binary32 only.
    const std::int64_t limit = binary32_entry.atoms;
    const std::string at_limit = inline_document<Real>(
        "bohr", hydrogen_chain(limit), "0", limit % 2 == 0 ? "1" : "2");
    const std::string above_limit = inline_document<Real>(
        "bohr", hydrogen_chain(limit + 1), "0", (limit + 1) % 2 == 0 ? "1" : "2");
    MAHOQC_CHECK(energy_of<Real>(at_limit) > Real(0));

    mahoqc::test::TemporaryDirectory directory;
    write_text(directory.path() / "at-limit.xyz", hydrogen_chain_xyz(limit));
    write_text(directory.path() / "above-limit.xyz", hydrogen_chain_xyz(limit + 1));
    const InputSource source = mahoqc::io::input_source_for_file(directory.path() / "case.json");
    const std::string at_limit_file =
        file_document<Real>("at-limit.xyz", "0", limit % 2 == 0 ? "1" : "2");
    const std::string above_limit_file =
        file_document<Real>("above-limit.xyz", "0", (limit + 1) % 2 == 0 ? "1" : "2");
    MAHOQC_CHECK(energy_of<Real>(at_limit_file, source) > Real(0));

    if constexpr (is_type<Real>("binary32")) {
        const std::string message =
            "The geometry has 59 atoms; binary32 accepts at most 58, the largest number of "
            "atoms for which the a priori error bound of the nuclear repulsion energy is at "
            "most 1/10000; use binary64 or a wider type";
        MAHOQC_CHECK_ERROR(energy_of<Real>(above_limit), ErrorKind::invalid_input,
                           "system.geometry", message);
        // An XYZ geometry is located at the geometry as well: no single line
        // is responsible.
        MAHOQC_CHECK_ERROR(energy_of<Real>(above_limit_file, source), ErrorKind::invalid_input,
                           "system.geometry", message);
        // The limit is checked before the pairs: a squared distance below the
        // smallest normal number in the last pair is not reached.
        std::vector<AtomText> close_pair = hydrogen_chain(limit);
        close_pair.push_back(AtomText{"H", {"0", "1e-30", "0"}});
        MAHOQC_CHECK_ERROR(energy_of<Real>(inline_document<Real>("bohr", close_pair, "0",
                                                                 (limit + 1) % 2 == 0 ? "1" : "2")),
                           ErrorKind::invalid_input, "system.geometry", message);
        // The molecule itself is admissible; only the energy is refused. The
        // sum without the limit, which the adequacy test uses, still
        // evaluates it.
        const system::Molecule<Real> molecule = read_molecule<Real>(above_limit);
        MAHOQC_CHECK(system::detail::nuclear_repulsion_sum(molecule) > Real(0));
    } else {
        MAHOQC_CHECK(energy_of<Real>(above_limit) > Real(0));
        MAHOQC_CHECK(energy_of<Real>(above_limit_file, source) > Real(0));
    }
}

// The order of the checks (docs/design/system.md, "Validation and errors").
template <RealScalar Real> void test_order_of_checks() {
    // An unknown element is reported before an inadmissible charge.
    MAHOQC_CHECK_THROWS_AT(
        read_molecule<Real>(inline_document<Real>(
            "bohr", {{"H", {"0", "0", "0"}}, {"Xx", {"0", "0", "1"}}}, "5", "1")),
        ErrorKind::invalid_input, "system.geometry.atoms[1].element");
    // An inadmissible charge is reported before coincident nuclei.
    MAHOQC_CHECK_THROWS_AT(read_molecule<Real>(inline_document<Real>(
                               "bohr", {{"H", {"0", "0", "0"}}, {"H", {"0", "0", "0"}}}, "5", "1")),
                           ErrorKind::invalid_input, "system.charge");
    // An inadmissible multiplicity is reported before coincident nuclei.
    MAHOQC_CHECK_THROWS_AT(read_molecule<Real>(inline_document<Real>(
                               "bohr", {{"H", {"0", "0", "0"}}, {"H", {"0", "0", "0"}}}, "0", "2")),
                           ErrorKind::invalid_input, "system.multiplicity");
    // The first unknown element in input order is reported.
    MAHOQC_CHECK_THROWS_AT(
        read_molecule<Real>(inline_document<Real>(
            "bohr", {{"H", {"0", "0", "0"}}, {"Xx", {"0", "0", "1"}}, {"Yy", {"0", "0", "2"}}},
            "0", "1")),
        ErrorKind::invalid_input, "system.geometry.atoms[1].element");
}

} // namespace

int main(int argc, char** argv) {
    return mahoqc::test::run(argc, argv, [] {
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_reference_geometries<Real>();
            test_squared_distance_association<Real>();
            test_single_atom_output<Real>();
            test_invariants<Real>();
            test_molecule_contents<Real>();
            test_errors<Real>();
            test_order_of_checks<Real>();
            test_size_limit<Real>();
        });
    });
}
