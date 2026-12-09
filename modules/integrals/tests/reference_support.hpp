#ifndef MAHOQC_INTEGRALS_TESTS_REFERENCE_SUPPORT_HPP
#define MAHOQC_INTEGRALS_TESTS_REFERENCE_SUPPORT_HPP

// Reading the reference data of tools/reference/integrals-test-values.py, the
// tolerance of docs/verification/integrals.md, "Tolerances", the molecules of
// the test cases, and the measurement of the errors per scalar type
// ("Precision per scalar type").
//
// Tolerance (floating-point plus algorithmic), from the bound of
// docs/design/integrals.md, "Range of the scalar type", with the data of the
// bound evaluator tools/reference/integral_bounds.py for each value: the
// absolute companion c and the coefficients r (roundings), i (inputs), and b
// (Boys values),
//
//     b_1 = (2 r + i + b c_F) eps_p,   tolerance = b_1 c / (1 - b_1)
//           + 11 t_min N_comb Gamma + 2 eps_p |I|,
//
// where c_F is the relative error of the Boys values of the type in units of
// eps_p (docs/design/integrals.md, "Boys function", table:
// (3 k_e + 75) + 2 eps_E/eps_p with the largest k_e for top orders up to 24),
// the factor 1/(1 - b_1) covers the terms of higher order of the first-order
// bound, and 2 eps_p |I| the rounding of the reference to the type and of the
// difference.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/integrals/boys.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/system/molecule.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::test {

// The words of the non-comment lines of a data file.
inline std::vector<std::vector<std::string>> read_data_lines(const std::string& path) {
    std::ifstream stream(path);
    if (!stream) {
        throw std::runtime_error("cannot open " + path);
    }
    std::vector<std::vector<std::string>> lines;
    std::string line;
    while (std::getline(stream, line)) {
        if (line.empty() || line.front() == '#') {
            continue;
        }
        std::istringstream fields(line);
        std::vector<std::string> words;
        for (std::string word; fields >> word;) {
            words.push_back(word);
        }
        lines.push_back(std::move(words));
    }
    return lines;
}

// The hostile-environment runs compare a subset of the references: every
// n-th group (pair, quartet, or block line) of each table, set by the
// argument "--every <n>" (default 1, all groups). They test the independence
// of the numerical context from the environment, not the accuracy, which the
// plain runs test on all references.
inline std::int64_t& group_stride() {
    static std::int64_t stride = 1;
    return stride;
}

// Removes "--every <n>" from the arguments (argv[0] is kept), sets
// group_stride(), and returns the remaining arguments.
inline std::vector<char*> take_group_stride(int argc, char** argv) {
    std::vector<char*> rest;
    for (int k = 0; k < argc; ++k) {
        if (k > 0 && std::string_view(argv[k]) == "--every" && k + 1 < argc) {
            const long long value = std::stoll(argv[k + 1]);
            if (value < 1) {
                throw std::runtime_error("--every needs a positive integer");
            }
            group_stride() = static_cast<std::int64_t>(value);
            ++k;
            continue;
        }
        rest.push_back(argv[k]);
    }
    return rest;
}

inline std::int64_t to_integer(const std::string& text) {
    std::size_t used = 0;
    const long long value = std::stoll(text, &used);
    if (used != text.size()) {
        throw std::runtime_error("not an integer: " + text);
    }
    return static_cast<std::int64_t>(value);
}

// A decimal value in Real; a value that rounds to zero in Real is returned
// as zero (the absolute term of the tolerance, at least t_min, covers it).
template <RealScalar Real> Real reference_value(const std::string& text) {
    try {
        return parse_decimal<Real>(text);
    } catch (const Error&) {
        // The only error for a well-formed number of a generated file is a
        // magnitude outside the range of Real; the generator writes no value
        // above it, so the value is below it.
        return Real(0);
    }
}

// The powers "a_x,a_y,a_z".
inline std::array<int, 3> read_powers(const std::string& text) {
    std::array<int, 3> powers{};
    std::istringstream stream(text);
    std::string part;
    for (std::size_t k = 0; k < 3; ++k) {
        if (!std::getline(stream, part, ',')) {
            throw std::runtime_error("not a power triple: " + text);
        }
        powers[k] = static_cast<int>(to_integer(part));
    }
    return powers;
}

// The constant c_F of the Boys values in units of eps_p.
template <RealScalar Real> std::int64_t boys_units() {
    const std::string_view name = scalar_traits<Real>::name;
    if (name == "binary32") {
        return 3 * 73 + 75 + 2 * 4;
    }
    if (name == "binary64") {
        return 3 * 93 + 75 + 2 * 4;
    }
    if (name == "binary128") {
        return 3 * 142 + 75 + 2 * 4;
    }
    return 3 * 321 + 75 + 2 * 1;
}

// The index of the type in the outcome field of the data: binary32,
// binary64, binary128, mpfr.
template <RealScalar Real> std::size_t outcome_index() {
    const std::string_view name = scalar_traits<Real>::name;
    if (name == "binary32") {
        return 0;
    }
    if (name == "binary64") {
        return 1;
    }
    if (name == "binary128") {
        return 2;
    }
    return 3;
}

// Whether `quantity` (a name of docs/design/integrals.md, "Validation and
// errors") is listed for the type of position `index` in a quantity field of
// the generator: entries per type separated by '/', each '-', '*' (any), or
// names joined by '+' with spaces written as '_'.
inline bool quantity_listed(const std::string& field, std::size_t index, const std::string& quantity) {
    std::vector<std::string> entries;
    std::istringstream stream(field);
    for (std::string entry; std::getline(stream, entry, '/');) {
        entries.push_back(entry);
    }
    if (index >= entries.size()) {
        return false;
    }
    const std::string& entry = entries[index];
    if (entry == "*") {
        return true;
    }
    std::istringstream names(entry);
    for (std::string name; std::getline(names, name, '+');) {
        std::replace(name.begin(), name.end(), '_', ' ');
        if (name == quantity) {
            return true;
        }
    }
    return false;
}

// The table of the data used by the type, or empty when there is none (mpfr
// at a precision other than 256 bits).
template <RealScalar Real> std::string reference_table() {
    if (scalar_traits<Real>::name != "mpfr") {
        return "ieee";
    }
    return scalar_traits<Real>::precision() == 256 ? "mpfr" : "";
}

// The tolerance data of one value.
template <RealScalar Real> struct Bound {
    Real companion;
    Real rounding;
    Real input;
    Real boys;
};

template <RealScalar Real> Bound<Real> read_bound(const std::vector<std::string>& words, std::size_t first) {
    return Bound<Real>{reference_value<Real>(words[first]), reference_value<Real>(words[first + 1]),
                       reference_value<Real>(words[first + 2]),
                       reference_value<Real>(words[first + 3])};
}

template <RealScalar Real> Real unit_roundoff() {
    return math::integer_power(Real(2), -Index{scalar_traits<Real>::precision()});
}

// The tolerance of the header of this file.
template <RealScalar Real>
Real tolerance(const Bound<Real>& bound, const Real& reference, std::int64_t combinations,
               const Real& gamma) {
    const Real eps = unit_roundoff<Real>();
    const Real two_r = Real(2) * bound.rounding;
    const Real boys = bound.boys * math::from_integer<Real>(boys_units<Real>());
    const Real units_sum = two_r + bound.input;
    const Real units = units_sum + boys;
    const Real first_order = units * eps;
    const Real one = Real(1);
    const Real higher = one - first_order;
    const Real relative = first_order * bound.companion;
    const Real main = relative / higher;
    const Real t_min = integrals::range_thresholds<Real>().minimum_magnitude;
    const Real eleven = Real(11);
    const Real count = math::from_integer<Real>(combinations);
    const Real absolute_count = eleven * t_min;
    const Real absolute_comb = absolute_count * count;
    const Real absolute = absolute_comb * gamma;
    const Real magnitude = math::abs(reference);
    const Real two_eps = Real(2) * eps;
    const Real rounding = two_eps * magnitude;
    const Real sum = main + absolute;
    return sum + rounding;
}

// The measured errors of one type (docs/verification/integrals.md, "Precision
// per scalar type"): the largest |I^ - I| / Ibar (also in units of eps_p),
// the largest ratio of the error to the tolerance, the largest relative
// error over elements with |I| >= 1e-3 Ibar, and the distribution of
// Ibar / |I| by decades.
template <RealScalar Real> struct ErrorStatistics {
    std::string label;
    std::int64_t count = 0;
    Real largest_companion_error = Real(0); // |I^ - I| / Ibar
    Real largest_tolerance_ratio = Real(0); // |I^ - I| / tolerance
    Real largest_relative_error = Real(0);  // |I^ - I| / |I| for |I| >= 1e-3 Ibar
    Real largest_rounding_units = Real(0);  // largest r
    std::map<int, std::int64_t> ratio_decades; // floor(log10(Ibar/|I|)) -> count; 99 for I = 0

    void add(const Real& computed, const Real& reference, const Bound<Real>& bound,
             const Real& allowed) {
        ++count;
        const Real difference = computed - reference;
        const Real error = math::abs(difference);
        if (bound.companion > Real(0)) {
            const Real relative = error / bound.companion;
            largest_companion_error = math::max(largest_companion_error, relative);
        }
        if (allowed > Real(0)) {
            const Real ratio = error / allowed;
            largest_tolerance_ratio = math::max(largest_tolerance_ratio, ratio);
        }
        largest_rounding_units = math::max(largest_rounding_units, bound.rounding);
        const Real magnitude = math::abs(reference);
        const Real thousand = Real(1000);
        const Real scaled = magnitude * thousand;
        if (magnitude > Real(0) && scaled >= bound.companion) {
            const Real relative = error / magnitude;
            largest_relative_error = math::max(largest_relative_error, relative);
        }
        int decade = 99;
        if (magnitude > Real(0) && bound.companion > Real(0)) {
            const Real ratio = bound.companion / magnitude;
            decade = 0;
            Real limit = Real(10);
            while (ratio >= limit && decade < 98) {
                ++decade;
                limit = limit * Real(10);
            }
        }
        ++ratio_decades[decade];
    }

    void print(std::ostream& stream) const {
        const Real eps = unit_roundoff<Real>();
        const Real units = largest_companion_error / eps;
        stream << "errors [" << scalar_traits<Real>::name << "] " << label << ": " << count
               << " values; max |err|/Ibar = " << format_decimal(largest_companion_error) << " ("
               << format_decimal(units) << " eps_p); max |err|/tolerance = "
               << format_decimal(largest_tolerance_ratio)
               << "; max |err|/|I| (|I| >= 1e-3 Ibar) = " << format_decimal(largest_relative_error)
               << "; max r = " << format_decimal(largest_rounding_units) << "; Ibar/|I| decades:";
        for (const auto& [decade, number] : ratio_decades) {
            stream << " " << (decade == 99 ? std::string("zero") : std::to_string(decade)) << ":"
                   << number;
        }
        stream << "\n";
    }
};

// An element symbol for the atomic numbers of the test cases.
inline std::string element_symbol(std::int64_t z) {
    static const std::array<std::string_view, 11> symbols{"",  "H", "He", "Li", "Be", "B",
                                                          "C", "N", "O",  "F",  "Ne"};
    if (z < 1 || z >= static_cast<std::int64_t>(symbols.size())) {
        throw std::runtime_error("no element symbol for Z = " + std::to_string(z));
    }
    return std::string(symbols[static_cast<std::size_t>(z)]);
}

// A molecule of the given nuclei (atomic number, position as decimal text in
// bohr), with charge 0 and the lowest multiplicity of its electron count.
template <RealScalar Real>
system::Molecule<Real>
make_test_molecule(const std::vector<std::pair<std::int64_t, std::array<std::string, 3>>>& nuclei) {
    io::SystemInput<Real> input;
    input.geometry.unit = io::LengthUnit::bohr;
    std::int64_t electrons = 0;
    for (const auto& [z, position] : nuclei) {
        io::Atom<Real> atom;
        atom.element = element_symbol(z);
        for (std::size_t d = 0; d < 3; ++d) {
            atom.position[d] = parse_decimal<Real>(position[d]);
        }
        input.geometry.atoms.push_back(atom);
        electrons += z;
    }
    input.charge = 0;
    input.multiplicity = (electrons % 2 == 0) ? 1 : 2;
    return system::make_molecule(input);
}

// The centers and nuclei sets of a data file.
struct Geometry {
    std::map<std::string, std::array<std::string, 3>> centers;
    std::map<std::string, std::vector<std::pair<std::int64_t, std::string>>> nuclei;

    void read(const std::vector<std::vector<std::string>>& lines) {
        for (const std::vector<std::string>& words : lines) {
            if (words[0] == "center") {
                centers[words[1]] = {words[2], words[3], words[4]};
            } else if (words[0] == "nuclei") {
                const std::int64_t count = to_integer(words[2]);
                std::vector<std::pair<std::int64_t, std::string>> set;
                for (std::int64_t k = 0; k < count; ++k) {
                    const std::size_t at = 3 + 2 * static_cast<std::size_t>(k);
                    set.emplace_back(to_integer(words[at]), words[at + 1]);
                }
                nuclei[words[1]] = set;
            }
        }
    }

    std::vector<std::pair<std::int64_t, std::array<std::string, 3>>>
    nuclei_with_positions(const std::string& name) const {
        std::vector<std::pair<std::int64_t, std::array<std::string, 3>>> out;
        for (const auto& [z, center] : nuclei.at(name)) {
            out.emplace_back(z, centers.at(center));
        }
        return out;
    }
};

} // namespace mahoqc::test

#endif
