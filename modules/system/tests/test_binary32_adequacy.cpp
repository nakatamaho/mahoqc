// The binary32 adequacy check of docs/verification/system.md, "Binary32
// adequacy": constructed molecules of 2 to 1000 atoms (chains of hydrogen and
// cubic lattices of carbon, at the origin and far from it), computed in
// binary32 and binary64 and compared with
//
//   - the references of the generator (mpmath, from the decimal input and from
//     the positions as binary32 stores them), which share no code with
//     MahoQC; and
//   - the widest enabled type ("wide": mpfr at 256 bits when it is enabled,
//     else binary128, else binary64), evaluated from the decimal input and
//     from the positions as each narrower type stores them, which separates
//     the error from rounding the input from the error of the evaluation.
//
// Every error is checked against the bounds of docs/design/system.md,
// "Precision"; a violation is a defect. The observed errors are printed, in
// hartree and relative, for the record of the verification document. The
// geometries of the nuclear repulsion tests that binary32 can represent are
// reported as well.
//
// binary32 is accepted for the nuclear repulsion energy up to
// binary32_atom_limit() atoms, 58 (docs/design/system.md, "Size limit of
// binary32"). For a larger molecule the test checks that
// nuclear_repulsion_energy rejects it, and measures binary32 with
// detail::nuclear_repulsion_sum, the same sum without the limit, so that the
// errors that motivated the limit stay on record.
//
// The default run (CTest system-binary32_adequacy) takes the molecules of the
// series of at most default_series_atom_limit atoms, 2 to 125 (owner decision
// of 2026-12-09 on the test run time, docs/verification/README.md, "Test run
// time"); with "--full-series" as the first argument it takes the whole
// series, the molecules of 1000 atoms included, as the long check
// system-binary32_adequacy-full-series (CTest label long) does. Each molecule
// of 1000 atoms costs about 25 s in mpfr in a Debug build with sanitizers.
//
// With "--large" as the first argument, the program runs instead the large
// molecules of large_series_values.hpp (about 3000 to 10000 atoms), beyond the
// a priori bound of binary32 (docs/verification/system.md, "Beyond the a priori
// bound"). That run takes minutes in a Release build with mpfr and is not
// registered with CTest; its output is recorded in the verification document.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/system/molecule.hpp"
#include "large_series_values.hpp"
#include "reference_values.hpp"
#include "test_support.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

namespace {

using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace math = mahoqc::math;
namespace reference = mahoqc::test::reference;

struct AtomText {
    std::string element;
    std::array<std::string, 3> position;
};

struct GeometryText {
    std::string name;
    std::string unit;
    std::vector<AtomText> atoms;
};

template <RealScalar Real> std::string numerics() {
    std::string text = R"("numerics": {"scalar_type": ")" + std::string(scalar_traits<Real>::name) +
                       "\"";
    if constexpr (scalar_traits<Real>::name == "mpfr") {
        text += ", \"precision_bits\": " + std::to_string(scalar_traits<Real>::precision());
    }
    return text + "}";
}

// The multiplicity that makes the neutral molecule admissible.
std::string neutral_multiplicity(const std::vector<AtomText>& atoms) {
    std::int64_t sum = 0;
    for (const AtomText& atom : atoms) {
        sum += *mahoqc::system::atomic_number(atom.element);
    }
    return (sum % 2 == 0) ? "1" : "2";
}

template <RealScalar Real> std::string inline_document(const GeometryText& geometry) {
    std::string text = R"({"schema": {"name": "mahoqc-input", "version": 1}, "system": {)"
                       R"("geometry": {"unit": ")" +
                       geometry.unit + R"(", "atoms": [)";
    for (std::size_t index = 0; index < geometry.atoms.size(); ++index) {
        const AtomText& atom = geometry.atoms[index];
        text += (index == 0 ? "" : ", ");
        text += R"({"element": ")" + atom.element + R"(", "position": [)" + atom.position[0] +
                ", " + atom.position[1] + ", " + atom.position[2] + "]}";
    }
    text += R"(]}, "charge": 0, "multiplicity": )" + neutral_multiplicity(geometry.atoms) + "}, " +
            numerics<Real>() + "}";
    return text;
}

template <RealScalar Real> mahoqc::io::SystemInput<Real> read_system(const GeometryText& geometry) {
    return mahoqc::io::read_input<Real>(mahoqc::io::parse_json(inline_document<Real>(geometry)),
                                        mahoqc::io::input_source_for_standard_input())
        .system;
}

// The atoms of a molecule of the series, in the order the generator states.
GeometryText series_geometry(const reference::SeriesMolecule& molecule) {
    const auto coordinate = [&](std::int64_t index) -> std::string {
        return std::to_string(molecule.offset + index * molecule.spacing) + "e-" +
               std::to_string(molecule.scale);
    };
    GeometryText geometry{std::string(molecule.name), std::string(molecule.unit), {}};
    const std::string element(molecule.element);
    if (!molecule.lattice) {
        for (std::int64_t i = 0; i < molecule.edge; ++i) {
            geometry.atoms.push_back({element, {coordinate(i), coordinate(0), coordinate(0)}});
        }
    } else {
        for (std::int64_t i = 0; i < molecule.edge; ++i) {
            for (std::int64_t j = 0; j < molecule.edge; ++j) {
                for (std::int64_t k = 0; k < molecule.edge; ++k) {
                    geometry.atoms.push_back(
                        {element, {coordinate(i), coordinate(j), coordinate(k)}});
                }
            }
        }
    }
    return geometry;
}

GeometryText reference_geometry(const reference::Geometry& entry) {
    GeometryText geometry{std::string(entry.name), std::string(entry.unit), {}};
    for (const reference::Atom& atom : entry.atoms) {
        geometry.atoms.push_back({std::string(atom.element),
                                  {std::string(atom.position[0]), std::string(atom.position[1]),
                                   std::string(atom.position[2])}});
    }
    return geometry;
}

// --- Bounds, evaluated in the wide type. The comparisons are made against a
// reference rounded to the wide type, and the bounds are themselves evaluated
// in it; two extra units in k cover both, as in test_molecule.cpp.

constexpr std::int64_t comparison_margin = 2;

// The unit roundoff 2^-p of Real, in Wide (exact: a power of two).
template <RealScalar Real, RealScalar Wide> Wide unit_roundoff() {
    return math::convert<Wide>(scalar_traits<Real>::epsilon()) / Wide(2);
}

// Whether k u < 1, so that gamma_k exists.
template <RealScalar Wide> bool from_integer_k_fits(std::int64_t k, const Wide& u) {
    return math::from_integer<Wide>(k) * u < Wide(1);
}

// gamma_k = k u / (1 - k u) for the unit roundoff u.
template <RealScalar Wide> Wide gamma(std::int64_t k, const Wide& u) {
    const Wide ku = math::from_integer<Wide>(k) * u;
    MAHOQC_CHECK(ku < Wide(1));
    return ku / (Wide(1) - ku);
}

// The evaluation bound of docs/design/system.md, "Precision", for m pairs,
// gamma_{m+6}, without the comparison margin.
template <RealScalar Real, RealScalar Wide> Wide design_evaluation_bound(std::int64_t pairs) {
    return gamma<Wide>(pairs + 6, unit_roundoff<Real, Wide>());
}

// The evaluation bound the checks use, gamma_{m+8}: the design bound with the
// comparison margin.
template <RealScalar Real, RealScalar Wide> Wide evaluation_bound(std::int64_t pairs) {
    return gamma<Wide>(pairs + 6 + comparison_margin, unit_roundoff<Real, Wide>());
}

// The input bound e_in = epsilon / (1 - epsilon), epsilon = kappa * factor.
template <RealScalar Real, RealScalar Wide>
Wide input_bound(std::string_view factor_text, bool angstrom) {
    const Wide u = unit_roundoff<Real, Wide>();
    const Wide kappa = angstrom ? gamma<Wide>(3, u) : u;
    const Wide epsilon = kappa * mahoqc::parse_decimal<Wide>(factor_text);
    MAHOQC_CHECK(epsilon < Wide(1));
    return epsilon / (Wide(1) - epsilon);
}

// (1 + e_ev)(1 + e_in) - 1, formed as e_ev + e_in + e_ev e_in so that every
// rounding is relative (see test_molecule.cpp).
template <RealScalar Wide> Wide combined(const Wide& evaluation, const Wide& input) {
    const Wide sum = evaluation + input;
    const Wide product = evaluation * input;
    return sum + product;
}

template <RealScalar Wide> Wide relative_error(const Wide& value, const Wide& expected) {
    return math::abs(Wide(value - expected)) / math::abs(expected);
}

std::int64_t pair_count(std::size_t atoms) {
    const std::int64_t n = static_cast<std::int64_t>(atoms);
    return n * (n - 1) / 2;
}

// A value of the wide type printed with the digits of binary64, enough for a
// record of errors.
template <RealScalar Wide> std::string short_text(const Wide& value) {
    if constexpr (scalar_traits<Wide>::name == "binary64") {
        return mahoqc::format_decimal(value);
    } else {
        return mahoqc::format_decimal(math::convert<mahoqc::Binary64>(value));
    }
}

// --- Evaluation.

// Whether binary32 rejects the geometry for its size (docs/design/system.md,
// "Size limit of binary32").
template <RealScalar Real> bool beyond_binary32_limit(const GeometryText& geometry) {
    return scalar_traits<Real>::name == "binary32" &&
           static_cast<std::int64_t>(geometry.atoms.size()) > mahoqc::system::binary32_atom_limit();
}

// E_nuc in Real from the decimal input, converted to Wide (exactly). Beyond
// the size limit of binary32, nuclear_repulsion_energy must reject the
// molecule with invalid_input at "system.geometry"; the energy is then
// measured with detail::nuclear_repulsion_sum, which mahoqc-system never
// calls.
template <RealScalar Real, RealScalar Wide> Wide energy_from_input(const GeometryText& geometry) {
    const mahoqc::system::Molecule<Real> molecule =
        mahoqc::system::make_molecule(read_system<Real>(geometry));
    if (beyond_binary32_limit<Real>(geometry)) {
        MAHOQC_CHECK_THROWS_AT(mahoqc::system::nuclear_repulsion_energy(molecule),
                               mahoqc::ErrorKind::invalid_input, "system.geometry");
        return math::convert<Wide>(mahoqc::system::detail::nuclear_repulsion_sum(molecule));
    }
    const Real energy = mahoqc::system::nuclear_repulsion_energy(molecule);
    return math::convert<Wide>(energy);
}

// E_nuc in Wide from the positions as Real stores them; the conversion to the
// wider type is exact.
template <RealScalar Real, RealScalar Wide> Wide energy_from_stored(const GeometryText& geometry) {
    const mahoqc::io::SystemInput<Real> narrow = read_system<Real>(geometry);
    mahoqc::io::SystemInput<Wide> wide = read_system<Wide>(geometry);
    for (std::size_t index = 0; index < wide.geometry.atoms.size(); ++index) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            wide.geometry.atoms[index].position[axis] =
                math::convert<Wide>(narrow.geometry.atoms[index].position[axis]);
        }
    }
    return mahoqc::system::nuclear_repulsion_energy(mahoqc::system::make_molecule(wide));
}

template <RealScalar Wide> struct Largest {
    Wide relative = Wide(0);
    Wide absolute = Wide(0);
    std::string relative_at;
    std::string absolute_at;

    void update(const Wide& rel, const Wide& abs, const std::string& name) {
        if (relative < rel) {
            relative = rel;
            relative_at = name;
        }
        if (absolute < abs) {
            absolute = abs;
            absolute_at = name;
        }
    }
};

// The errors of Real for one molecule, against the wide type, separated into
// input and evaluation; checked against the bounds and printed. Only for a
// type narrower than the wide type. `computed` is energy_from_input<Real,
// Wide>(geometry), evaluated by the caller.
template <RealScalar Real, RealScalar Wide>
void separate(const GeometryText& geometry, std::string_view factor_text, const Wide& wide_input,
              const Wide& computed, Largest<Wide>& largest) {
    if (scalar_traits<Real>::precision() >= scalar_traits<Wide>::precision()) {
        return;
    }
    const std::int64_t pairs = pair_count(geometry.atoms.size());
    const bool angstrom = geometry.unit == "angstrom";
    const Wide wide_stored = energy_from_stored<Real, Wide>(geometry);
    const Wide total = relative_error(computed, wide_input);
    const Wide input = relative_error(wide_stored, wide_input);
    const Wide evaluation = relative_error(computed, wide_stored);
    const Wide absolute = math::abs(Wide(computed - wide_input));
    // The wide evaluations carry their own error, at most gamma_{m+6} of the
    // wide type each, far below the bounds of the narrower type; it is added
    // to the bounds of the separated parts.
    const Wide wide_slack = Wide(2) * evaluation_bound<Wide, Wide>(pairs);
    const Wide evaluation_limit = evaluation_bound<Real, Wide>(pairs) + wide_slack;
    const Wide input_limit = input_bound<Real, Wide>(factor_text, angstrom) + wide_slack;
    const Wide total_limit =
        combined(evaluation_bound<Real, Wide>(pairs), input_bound<Real, Wide>(factor_text, angstrom)) +
        wide_slack;
    MAHOQC_CHECK(evaluation <= evaluation_limit);
    MAHOQC_CHECK(input <= input_limit);
    MAHOQC_CHECK(total <= total_limit);
    largest.update(total, absolute, geometry.name);
    std::cout << "  " << scalar_traits<Real>::name
              << (beyond_binary32_limit<Real>(geometry)
                      ? " (rejected by nuclear_repulsion_energy; measured without the limit)"
                      : "")
              << ": relative " << short_text(total)
              << " (input " << short_text(input) << ", evaluation " << short_text(evaluation)
              << "), absolute " << short_text(absolute)
              << " hartree; bounds: evaluation (design, k = m + 6) "
              << short_text(design_evaluation_bound<Real, Wide>(pairs))
              << ", evaluation (test, k = m + 8) "
              << short_text(evaluation_bound<Real, Wide>(pairs)) << ", input "
              << short_text(input_bound<Real, Wide>(factor_text, angstrom)) << "\n";
}

// The largest molecule of the series in the default run; the larger ones (1000
// atoms) run with --full-series.
constexpr std::int64_t default_series_atom_limit = 125;

std::int64_t series_atom_count(const reference::SeriesMolecule& molecule) {
    return molecule.lattice ? molecule.edge * molecule.edge * molecule.edge : molecule.edge;
}

template <RealScalar Wide> void test_series(bool full_series) {
    std::cout << "Binary32 adequacy series; wide type " << scalar_traits<Wide>::name << " ("
              << scalar_traits<Wide>::precision() << " bits); "
              << (full_series ? "the whole series"
                              : "molecules of at most " +
                                    std::to_string(default_series_atom_limit) +
                                    " atoms (the whole series with --full-series)")
              << "\n";
    Largest<Wide> largest_binary32;
    Largest<Wide> largest_binary64;
    std::int64_t molecules = 0;
    for (const reference::SeriesMolecule& molecule : reference::series) {
        if (!full_series && series_atom_count(molecule) > default_series_atom_limit) {
            std::cout << molecule.name << ": " << series_atom_count(molecule)
                      << " atoms, skipped (--full-series)\n";
            continue;
        }
        ++molecules;
        const GeometryText geometry = series_geometry(molecule);
        const std::int64_t pairs = pair_count(geometry.atoms.size());
        const bool angstrom = geometry.unit == "angstrom";
        const Wide expected = mahoqc::parse_decimal<Wide>(molecule.energy);
        const Wide expected_binary32_positions =
            mahoqc::parse_decimal<Wide>(molecule.energy_binary32_positions);
        std::cout << molecule.name << ": " << geometry.atoms.size() << " atoms, " << pairs
                  << " pairs, E_nuc = " << short_text(expected) << " hartree\n";

        // Against the generator, which shares no code with MahoQC.
        const Wide binary32_evaluation = evaluation_bound<mahoqc::Binary32, Wide>(pairs);
        const Wide binary32_input =
            input_bound<mahoqc::Binary32, Wide>(molecule.input_factor, angstrom);
        const Wide binary64_evaluation = evaluation_bound<mahoqc::Binary64, Wide>(pairs);
        const Wide binary64_input =
            input_bound<mahoqc::Binary64, Wide>(molecule.input_factor, angstrom);
        const Wide wide_evaluation = evaluation_bound<Wide, Wide>(pairs);
        const Wide wide_input_bound = input_bound<Wide, Wide>(molecule.input_factor, angstrom);

        // The size limit: binary32 is accepted exactly when its design bound
        // gamma_{m+6} is at most 1e-4.
        const Wide requirement =
            Wide(1) / math::from_integer<Wide>(mahoqc::system::binary32_bound_denominator);
        MAHOQC_CHECK((design_evaluation_bound<mahoqc::Binary32, Wide>(pairs) <= requirement) ==
                     !beyond_binary32_limit<mahoqc::Binary32>(geometry));

        const Wide binary32 = energy_from_input<mahoqc::Binary32, Wide>(geometry);
        MAHOQC_CHECK(relative_error(binary32, expected_binary32_positions) <= binary32_evaluation);
        MAHOQC_CHECK(relative_error(binary32, expected) <=
                     combined(binary32_evaluation, binary32_input));
        const Wide binary64 = energy_from_input<mahoqc::Binary64, Wide>(geometry);
        MAHOQC_CHECK(relative_error(binary64, expected) <=
                     combined(binary64_evaluation, binary64_input));

        // The wide type from the decimal input, against the generator.
        const Wide wide_input = energy_from_input<Wide, Wide>(geometry);
        MAHOQC_CHECK(relative_error(wide_input, expected) <=
                     combined(wide_evaluation, wide_input_bound));

        separate<mahoqc::Binary32, Wide>(geometry, molecule.input_factor, wide_input, binary32,
                                         largest_binary32);
        separate<mahoqc::Binary64, Wide>(geometry, molecule.input_factor, wide_input, binary64,
                                         largest_binary64);
    }
    std::cout << molecules << " molecules of the series\n";
    std::cout << "Largest binary32 errors over the series against " << scalar_traits<Wide>::name
              << ": relative " << short_text(largest_binary32.relative) << " ("
              << largest_binary32.relative_at << "), absolute "
              << short_text(largest_binary32.absolute) << " hartree ("
              << largest_binary32.absolute_at << ")\n";
    if (scalar_traits<mahoqc::Binary64>::precision() < scalar_traits<Wide>::precision()) {
        std::cout << "Largest binary64 errors over the series against "
                  << scalar_traits<Wide>::name << ": relative "
                  << short_text(largest_binary64.relative) << " ("
                  << largest_binary64.relative_at << "), absolute "
                  << short_text(largest_binary64.absolute) << " hartree ("
                  << largest_binary64.absolute_at << ")\n";
    }
}

// The geometries of the nuclear repulsion tests that binary32 can represent,
// reported against the wide type in the same way.
template <RealScalar Wide> void test_reference_geometries() {
    std::cout << "Geometries of the nuclear repulsion tests\n";
    Largest<Wide> largest_binary32;
    for (const reference::Geometry& entry : reference::geometries) {
        if (!entry.applicable[0] || entry.atoms.size() < 2 || entry.subnormal[0]) {
            continue;
        }
        const GeometryText geometry = reference_geometry(entry);
        const std::string factor = entry.exact ? "0" : std::string(entry.input_factor);
        const Wide wide_input = energy_from_input<Wide, Wide>(geometry);
        std::cout << entry.name << ": " << geometry.atoms.size() << " atoms, E_nuc = "
                  << short_text(wide_input) << " hartree\n";
        const Wide binary32 = energy_from_input<mahoqc::Binary32, Wide>(geometry);
        separate<mahoqc::Binary32, Wide>(geometry, factor, wide_input, binary32, largest_binary32);
    }
    std::cout << "Largest binary32 errors over these geometries against "
              << scalar_traits<Wide>::name << ": relative "
              << short_text(largest_binary32.relative) << " (" << largest_binary32.relative_at
              << "), absolute " << short_text(largest_binary32.absolute) << " hartree ("
              << largest_binary32.absolute_at << ")\n";
}


// --- Beyond the a priori bound (--large).
//
// For these molecules (m + 6) u >= 1 in binary32 for all but the smallest, so
// the bound of docs/design/system.md, "Precision", states nothing; the errors
// are reported, and checked against the bound only where it applies. The
// references are those of large_series_values.hpp: energy from the decimal
// input (mpmath), and energy_binary32_positions from the stored positions,
// evaluated in binary64 with a relative error below 5e-16, which is added to
// the bounds of the separated parts. The wide type is evaluated from the
// decimal input only: one evaluation of 5e7 pairs in mpfr takes about a minute.
template <RealScalar Wide> void test_large_series() {
    std::cout << "Binary32 adequacy beyond the a priori bound; wide type "
              << scalar_traits<Wide>::name << " (" << scalar_traits<Wide>::precision()
              << " bits)\n";
    const Wide stored_reference_error = mahoqc::parse_decimal<Wide>("5e-16");
    const Wide u32 = unit_roundoff<mahoqc::Binary32, Wide>();
    for (const reference::SeriesMolecule& molecule : reference::large_series) {
        const GeometryText geometry = series_geometry(molecule);
        const std::int64_t pairs = pair_count(geometry.atoms.size());
        const bool angstrom = geometry.unit == "angstrom";
        const Wide expected = mahoqc::parse_decimal<Wide>(molecule.energy);
        const Wide stored = mahoqc::parse_decimal<Wide>(molecule.energy_binary32_positions);
        const Wide design_ku = math::from_integer<Wide>(pairs + 6) * u32;
        std::cout << molecule.name << ": " << geometry.atoms.size() << " atoms, " << pairs
                  << " pairs, (m + 6) u = " << short_text(design_ku)
                  << " in binary32, E_nuc = " << short_text(expected) << " hartree\n";

        // The wide type and binary64 against the generator, within their
        // bounds.
        const Wide wide = energy_from_input<Wide, Wide>(geometry);
        MAHOQC_CHECK(relative_error(wide, expected) <=
                     combined(evaluation_bound<Wide, Wide>(pairs),
                              input_bound<Wide, Wide>(molecule.input_factor, angstrom)));
        const Wide binary64 = energy_from_input<mahoqc::Binary64, Wide>(geometry);
        const Wide binary64_error = relative_error(binary64, wide);
        MAHOQC_CHECK(relative_error(binary64, expected) <=
                     combined(evaluation_bound<mahoqc::Binary64, Wide>(pairs),
                              input_bound<mahoqc::Binary64, Wide>(molecule.input_factor,
                                                                  angstrom)));

        // binary32 against the wide type, separated with the stored-position
        // reference of the generator.
        const Wide binary32 = energy_from_input<mahoqc::Binary32, Wide>(geometry);
        const Wide total = relative_error(binary32, wide);
        const Wide input = relative_error(stored, expected);
        const Wide evaluation = relative_error(binary32, stored);
        const Wide absolute = math::abs(Wide(binary32 - wide));
        const Wide binary32_input_bound =
            input_bound<mahoqc::Binary32, Wide>(molecule.input_factor, angstrom);
        MAHOQC_CHECK(input <= binary32_input_bound + stored_reference_error);
        if (from_integer_k_fits(pairs + 6 + comparison_margin, u32)) {
            const Wide evaluation_limit =
                evaluation_bound<mahoqc::Binary32, Wide>(pairs) + stored_reference_error;
            MAHOQC_CHECK(evaluation <= evaluation_limit);
        }
        std::cout << "  binary32 (rejected by nuclear_repulsion_energy; measured without the "
                     "limit): "
                  << short_text(binary32) << " hartree; relative "
                  << short_text(total) << " (input " << short_text(input) << ", evaluation "
                  << short_text(evaluation) << "), absolute " << short_text(absolute)
                  << " hartree; ";
        if (design_ku < Wide(1)) {
            std::cout << "design bound gamma_{m+6} "
                      << short_text(design_evaluation_bound<mahoqc::Binary32, Wide>(pairs));
        } else {
            std::cout << "design bound not applicable";
        }
        std::cout << "\n  binary64: relative " << short_text(binary64_error) << ", absolute "
                  << short_text(math::abs(Wide(binary64 - wide))) << " hartree\n";
        std::cout << "  " << scalar_traits<Wide>::name << " against the generator: relative "
                  << short_text(relative_error(wide, expected)) << "\n";
    }
}

template <RealScalar Wide> void run_all(bool full_series) {
    mahoqc::test::state().type_name = std::string(scalar_traits<Wide>::name);
    test_series<Wide>(full_series);
    test_reference_geometries<Wide>();
}

template <RealScalar Wide> void run_large() {
    mahoqc::test::state().type_name = std::string(scalar_traits<Wide>::name);
    test_large_series<Wide>();
}

template <RealScalar Wide> void run_selected(bool large, bool full_series) {
    if (large) {
        run_large<Wide>();
    } else {
        run_all<Wide>(full_series);
    }
}

} // namespace

int main(int argc, char** argv) {
    // "--large" selects the large molecules and "--full-series" the whole
    // series; the remaining arguments are those of mahoqc::test::run.
    std::vector<char*> arguments(argv, argv + argc);
    const bool large = argc >= 2 && std::string_view(argv[1]) == "--large";
    const bool full_series = argc >= 2 && std::string_view(argv[1]) == "--full-series";
    if (large || full_series) {
        arguments.erase(arguments.begin() + 1);
    }
    return mahoqc::test::run(static_cast<int>(arguments.size()), arguments.data(),
                             [large, full_series] {
#if defined(MAHOQC_ENABLE_MPFR)
        run_selected<mahoqc::MultiPrecision>(large, full_series);
#elif defined(MAHOQC_ENABLE_BINARY128)
        run_selected<mahoqc::Binary128>(large, full_series);
#else
        run_selected<mahoqc::Binary64>(large, full_series);
#endif
    });
}
