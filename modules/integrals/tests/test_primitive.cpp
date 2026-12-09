// Tests of the primitive integrals (primitive_overlap, primitive_kinetic,
// primitive_nuclear_attraction, primitive_repulsion) for every enabled real
// type, as planned in docs/verification/integrals.md, "Primitive integrals"
// and "Range checks":
//
//   - overlap, kinetic energy, and nuclear attraction for every pair
//     l_a, l_b <= 6 at three geometries (one center; two centers 1.45 bohr
//     apart along a general direction; two centers 6.03 bohr apart) and two
//     exponent pairs (0.296875 and 1.703125; 50 and 0.050048828125), with
//     three nuclei: all component pairs of the small shell pairs and three
//     sampled ones of the others;
//   - repulsion for every canonical quartet with l_a + l_b + l_c + l_d <= 8 at
//     a four-center geometry (all components of the small quartets, six
//     sampled of the others); for l = 4, 5, 6 the quartets (l 0|l 0) and
//     (l l|l l) on one, two, and four centers (eight sampled components);
//     and (l 0|l 0) with exponents 10^4 and 0.05 in the four orders in bra
//     and ket, on two and four centers (four sampled components);
//   - a nucleus at the product center and at a Gaussian center; the exact
//     cancellation E~^{11}_0 = 0; the range cases of the plan that have
//     values in some types.
//
// The references are oracle-3 values of tools/reference/integrals-test-values.py
// (cross-checked there against oracles 1 and 2), read from the data file named
// by the first argument. Each value carries the expected outcome of the range
// checks for each type (A accepted, R refused, E either) from the generator's
// evaluation of the rule of docs/design/integrals.md, "Range of the scalar
// type": an accepted value must agree within the tolerance of
// reference_support.hpp; a refused one must raise numerical_failure with the
// message of a primitive integral, naming one of the quantities the generator
// lists for the value; for E either is accepted, and returned values must
// agree. The numbers of values expected A, R, and E per type are in the data
// (lines "outcomes") and must equal those read. The errors per type are
// printed ("Precision per scalar type"). With "--every <n>" (the
// hostile-environment run) only every n-th group of each table is compared,
// and the numbers of outcomes are not compared.

#include "mahoqc/basis/components.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "reference_support.hpp"
#include "test_support.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <optional>
#include <string>
#include <type_traits>
#include <vector>

namespace {

using mahoqc::Error;
using mahoqc::ErrorKind;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace integrals = mahoqc::integrals;
namespace test = mahoqc::test;

std::string data_path;

// A shell of primitives of the data file: angular momentum, exponent, center.
struct ShellSpec {
    int angular_momentum = 0;
    std::string exponent;
    std::string center;
};

template <RealScalar Real>
integrals::Primitive<Real> primitive(const test::Geometry& geometry, const ShellSpec& shell,
                                     const std::array<int, 3>& powers) {
    integrals::Primitive<Real> g;
    g.powers = powers;
    g.exponent = mahoqc::parse_decimal<Real>(shell.exponent);
    const std::array<std::string, 3>& position = geometry.centers.at(shell.center);
    for (std::size_t d = 0; d < 3; ++d) {
        g.center[d] = mahoqc::parse_decimal<Real>(position[d]);
    }
    return g;
}

// The shells of a pair or quartet line from word `first` on.
std::vector<ShellSpec> read_shells(const std::vector<std::string>& words, std::size_t first,
                                   std::size_t count) {
    std::vector<ShellSpec> shells;
    for (std::size_t k = 0; k < count; ++k) {
        const std::size_t at = first + 3 * k;
        shells.push_back(ShellSpec{static_cast<int>(test::to_integer(words[at])), words[at + 1],
                                   words[at + 2]});
    }
    return shells;
}

struct Counts {
    std::int64_t accepted = 0;
    std::int64_t refused = 0;
    std::int64_t either_accepted = 0;
    std::int64_t either_refused = 0;
};

template <RealScalar Real> void test_references(std::type_identity<Real>) {
    const std::string table = test::reference_table<Real>();
    if (table.empty()) {
        std::cerr << "[" << scalar_traits<Real>::name
                  << "] no references at this mpfr precision; skipped\n";
        return;
    }
    const std::vector<std::vector<std::string>> lines = test::read_data_lines(data_path);
    test::Geometry geometry;
    geometry.read(lines);
    std::map<std::string, mahoqc::system::Molecule<Real>> molecules;
    std::map<std::string, test::ErrorStatistics<Real>> statistics;
    Counts counts;
    std::array<std::int64_t, 3> outcome_counts{}; // A, R, E of the values read
    std::array<std::int64_t, 3> expected_counts{-1, -1, -1};
    const std::size_t outcome_index = test::outcome_index<Real>();
    const std::string refusal_prefix =
        "The primitive integral leaves the range of " + std::string(scalar_traits<Real>::name) + " at ";
    const std::string refusal_suffix = "; use a wider type";
    const Real gamma = Real(1);

    // The current pair or quartet line, its shells and their components, and
    // the number of value lines read and expected after it.
    bool active = false;
    std::vector<ShellSpec> shells;
    std::vector<std::vector<std::array<int, 3>>> components;
    std::string nuclei_set;
    std::int64_t read = 0;
    std::int64_t expected_count = 0;
    std::int64_t group_size = 0;
    std::int64_t groups = 0;
    std::int64_t table_groups = 0;
    auto finish_group = [&] {
        if (active) {
            MAHOQC_CHECK(read == expected_count);
            ++groups;
        }
    };
    for (const std::vector<std::string>& words : lines) {
        if (words[0] == "outcomes") {
            if (words[1] == table && words[2] == scalar_traits<Real>::name) {
                for (std::size_t k = 0; k < 3; ++k) {
                    expected_counts[k] = test::to_integer(words[3 + k]);
                }
            }
            continue;
        }
        if (words[0] == "pair" || words[0] == "quartet") {
            finish_group();
            active = words[1] == table;
            const bool pair = words[0] == "pair";
            shells = read_shells(words, 2, pair ? 2 : 4);
            components.clear();
            std::int64_t combinations = 1;
            for (const ShellSpec& shell : shells) {
                components.push_back(mahoqc::basis::cartesian_components(shell.angular_momentum));
                combinations *= static_cast<std::int64_t>(components.back().size());
            }
            nuclei_set = pair ? words[8] : std::string();
            group_size = test::to_integer(words[pair ? 9 : 14]);
            MAHOQC_CHECK(group_size >= 1 && group_size <= combinations);
            expected_count = pair ? 3 * group_size : group_size;
            read = 0;
            // The hostile-environment run uses every n-th group of each table.
            if (active) {
                active = (table_groups++ % test::group_stride()) == 0;
            }
            continue;
        }
        const bool one_electron = words[0] == "S" || words[0] == "T" || words[0] == "V";
        if ((!one_electron && words[0] != "g") || !active) {
            continue;
        }
        std::string kind;
        std::size_t value_at = 0;
        std::optional<Real> computed;
        std::string refusal;
        try {
            if (one_electron) {
                // Kind outermost, each value with the positions of its
                // components (the order of the generator).
                const std::int64_t kind_index = read / group_size;
                const std::size_t p = static_cast<std::size_t>(test::to_integer(words[1]));
                const std::size_t q = static_cast<std::size_t>(test::to_integer(words[2]));
                static const std::array<std::string, 3> letters{"S", "T", "V"};
                static const std::array<std::string, 3> names{"overlap", "kinetic", "nuclear"};
                MAHOQC_CHECK(kind_index < 3 && words[0] == letters[static_cast<std::size_t>(kind_index)]);
                kind = names[static_cast<std::size_t>(std::min<std::int64_t>(kind_index, 2))];
                const integrals::Primitive<Real> a = primitive<Real>(geometry, shells[0], components[0].at(p));
                const integrals::Primitive<Real> b = primitive<Real>(geometry, shells[1], components[1].at(q));
                ++read;
                value_at = 3;
                if (kind == "overlap") {
                    computed = integrals::primitive_overlap(a, b);
                } else if (kind == "kinetic") {
                    computed = integrals::primitive_kinetic(a, b);
                } else {
                    if (molecules.find(nuclei_set) == molecules.end()) {
                        molecules.emplace(nuclei_set, test::make_test_molecule<Real>(
                                                          geometry.nuclei_with_positions(nuclei_set)));
                    }
                    computed = integrals::primitive_nuclear_attraction(a, b, molecules.at(nuclei_set));
                }
            } else {
                kind = "repulsion";
                std::array<integrals::Primitive<Real>, 4> g;
                for (std::size_t k = 0; k < 4; ++k) {
                    const std::size_t position = static_cast<std::size_t>(test::to_integer(words[1 + k]));
                    g[k] = primitive<Real>(geometry, shells[k], components[k].at(position));
                }
                ++read;
                value_at = 5;
                computed = integrals::primitive_repulsion(g[0], g[1], g[2], g[3]);
            }
        } catch (const Error& error) {
            if (error.kind() != ErrorKind::numerical_failure) {
                throw;
            }
            refusal = error.what();
        }
        const char expected = words[value_at + 5][outcome_index];
        ++outcome_counts[expected == 'A' ? 0 : (expected == 'R' ? 1 : 2)];
        if (!computed.has_value()) {
            // Refused: expected R or E, with the message of a primitive
            // integral naming one of the quantities listed for the value.
            const bool allowed = expected == 'R' || expected == 'E';
            MAHOQC_CHECK(allowed);
            const bool form = refusal.rfind(refusal_prefix, 0) == 0 &&
                              refusal.size() > refusal_prefix.size() + refusal_suffix.size() &&
                              refusal.compare(refusal.size() - refusal_suffix.size(),
                                              refusal_suffix.size(), refusal_suffix) == 0;
            MAHOQC_CHECK(form);
            if (form && allowed) {
                const std::string quantity = refusal.substr(
                    refusal_prefix.size(),
                    refusal.size() - refusal_prefix.size() - refusal_suffix.size());
                const bool listed = words.size() > value_at + 6 &&
                                    test::quantity_listed(words[value_at + 6], outcome_index, quantity);
                MAHOQC_CHECK(listed);
                if (!listed) {
                    std::cerr << "    refused at " << quantity << ", not a listed quantity; line:";
                    for (const std::string& word : words) {
                        std::cerr << " " << word;
                    }
                    std::cerr << "\n";
                }
            }
            if (!allowed) {
                std::cerr << "    unexpected refusal: " << refusal << "\n    line:";
                for (const std::string& word : words) {
                    std::cerr << " " << word;
                }
                std::cerr << "\n";
            }
            ++(expected == 'R' ? counts.refused : counts.either_refused);
            continue;
        }
        MAHOQC_CHECK(expected != 'R');
        if (expected == 'R') {
            std::cerr << "    expected a refusal:";
            for (const std::string& word : words) {
                std::cerr << " " << word;
            }
            std::cerr << "\n";
        }
        ++(expected == 'E' ? counts.either_accepted : counts.accepted);
        const Real reference = test::reference_value<Real>(words[value_at]);
        const test::Bound<Real> bound = test::read_bound<Real>(words, value_at + 1);
        const Real allowed = test::tolerance(bound, reference, 1, gamma);
        const Real difference = *computed - reference;
        const Real error = mahoqc::math::abs(difference);
        const bool within = error <= allowed;
        MAHOQC_CHECK(within);
        if (!within) {
            std::cerr << "    " << kind << ": computed " << mahoqc::format_decimal(*computed)
                      << ", reference " << words[value_at] << ", tolerance "
                      << mahoqc::format_decimal(allowed) << "\n    line:";
            for (const std::string& word : words) {
                std::cerr << " " << word;
            }
            std::cerr << "\n";
        }
        test::ErrorStatistics<Real>& entry = statistics[kind];
        entry.label = "primitive " + kind;
        entry.add(*computed, reference, bound, allowed);
    }
    finish_group();
    std::cerr << "[" << scalar_traits<Real>::name << "] " << groups << " pair and quartet groups\n";
    MAHOQC_CHECK(groups > 0);
    for (const auto& [kind, entry] : statistics) {
        entry.print(std::cerr);
    }
    std::cerr << "outcomes [" << scalar_traits<Real>::name << "]: " << counts.accepted
              << " accepted, " << counts.refused << " refused as expected, "
              << counts.either_accepted << " accepted and " << counts.either_refused
              << " refused where either is allowed\n";
    MAHOQC_CHECK(counts.accepted > 0);
    // The numbers of outcomes of the data (all groups read only).
    if (test::group_stride() == 1) {
        std::cerr << "expected outcomes [" << scalar_traits<Real>::name << "]: " << outcome_counts[0]
                  << " A, " << outcome_counts[1] << " R, " << outcome_counts[2] << " E\n";
        MAHOQC_CHECK(outcome_counts == expected_counts);
        MAHOQC_CHECK(counts.refused == outcome_counts[1]);
        MAHOQC_CHECK(counts.accepted == outcome_counts[0]);
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0]
                  << " <integrals-primitive-references.txt> [--every <n>] [--mpfr-precision <bits>]\n";
        return 2;
    }
    data_path = argv[1];
    std::vector<char*> arguments = mahoqc::test::take_group_stride(argc - 1, argv + 1);
    return mahoqc::test::run(static_cast<int>(arguments.size()), arguments.data(),
                             [] { mahoqc::test::for_each_real_type([](auto type) { test_references(type); }); });
}
