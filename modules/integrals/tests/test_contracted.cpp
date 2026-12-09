// Tests of the contracted and solid-harmonic integrals for every enabled real
// type, as planned in docs/verification/integrals.md, "Contracted and
// solid-harmonic integrals":
//
//   - the one-electron blocks (overlap, kinetic energy, nuclear attraction) of
//     shells with three primitives and coefficients of both signs, for every
//     pair l_a, l_b <= 6, Cartesian and solid-harmonic;
//   - the repulsion blocks of a contracted quartet with three primitives per
//     shell, and of quartets up to l = 6 with two primitives per shell,
//     Cartesian and solid-harmonic;
//   (each block is computed whole; the data file holds all its elements or a
//   sample of them, and every element it holds is compared);
//   - the blocks of the whole bases of test_invariants.cpp;
//   - the self-overlap of contracted functions (GBS-EQ-018; docs/verification/
//     basis.md, "Normalization", second item): for the overlap block of a
//     shell with itself, l = 0, ..., 6 with three primitives and the shells
//     of the whole bases, every Cartesian diagonal element is 1 and the
//     solid-harmonic elements are those of the identity (all diagonal
//     elements and the sampled others), within the tolerance of each
//     element;
//   - translation and rotation (docs/verification/integrals.md,
//     "Invariants"): blocks on centers translated by (0.5, -0.25, 1) and on
//     centers rotated by 90 degrees about the z axis, (x, y, z) -> (-y, x, z),
//     with their own references, are compared with the blocks on the
//     original centers: equal for the translation, and for the rotation
//     I(mu, nu) = s_mu s_nu I'(pi mu, pi nu) for the Cartesian functions,
//     where pi maps the powers (a_x, a_y, a_z) to (a_y, a_x, a_z) and
//     s = (-1)^(a_y) (for the repulsion, four such factors), within the sum
//     of the two tolerances.
//
// The shells are built by basis::detail::make_basis_set from inline shells,
// so that the normalization of the basis module is used; the blocks are
// computed by integrals::detail::one_electron_block and repulsion_block and
// transformed by spherical_block, the functions compute_integrals uses. The
// references are contractions and transformations of oracle-3 primitive
// integrals formed by tools/reference/integrals-test-values.py with the
// normalization and the matrices U^(l) of tools/reference/basis-test-values.py,
// read from the data file named by the first argument. Each block carries the
// expected outcome of the range checks per type, and the quantities a refusal
// may name; the numbers of blocks expected A, R, and E per type are in the
// data (lines "outcomes") and must equal those read. The tolerance is that of
// reference_support.hpp with N_comb and Gamma of the block.

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/basis/basis_set.hpp"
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
#include <span>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace {

using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace basis = mahoqc::basis;
namespace integrals = mahoqc::integrals;
namespace test = mahoqc::test;

std::string data_path;

struct ShellText {
    int angular_momentum = 0;
    std::string center;
    std::vector<std::string> exponents;
    std::vector<std::string> coefficients;
};

// The shells of a block as basis::Shell, in the order of `ids`, on a molecule
// whose atoms are the nuclei `nuclei` (atomic number, center); every shell
// center must be one of them. The basis is built from the distinct shells in
// nondecreasing order of their atoms, as inline shells must be listed.
template <RealScalar Real>
std::vector<basis::Shell<Real>>
make_shells(const std::map<std::string, ShellText>& shell_texts, const std::vector<std::string>& ids,
            const std::vector<std::pair<std::int64_t, std::string>>& nuclei,
            const mahoqc::system::Molecule<Real>& molecule) {
    std::vector<std::pair<std::int64_t, std::string>> distinct; // (atom, id)
    for (const std::string& id : ids) {
        const ShellText& text = shell_texts.at(id);
        std::int64_t atom = -1;
        for (std::size_t k = 0; k < nuclei.size(); ++k) {
            if (nuclei[k].second == text.center) {
                atom = static_cast<std::int64_t>(k);
            }
        }
        if (atom < 0) {
            throw std::runtime_error("shell center " + text.center + " is not a nucleus");
        }
        if (std::find(distinct.begin(), distinct.end(), std::make_pair(atom, id)) == distinct.end()) {
            distinct.emplace_back(atom, id);
        }
    }
    std::stable_sort(distinct.begin(), distinct.end(),
                     [](const auto& left, const auto& right) { return left.first < right.first; });
    basis::BasisInput input;
    input.functions = basis::FunctionKind::both;
    for (std::size_t k = 0; k < distinct.size(); ++k) {
        const ShellText& text = shell_texts.at(distinct[k].second);
        basis::ShellInput shell;
        shell.atom = distinct[k].first;
        shell.angular_momentum = text.angular_momentum;
        shell.exponents = text.exponents;
        shell.coefficients = text.coefficients;
        shell.location = "basis.shells[" + std::to_string(k) + "]";
        input.shells.push_back(shell);
    }
    const basis::BasisSet<Real> set = basis::detail::make_basis_set(molecule, input, {});
    std::vector<basis::Shell<Real>> out;
    for (const std::string& id : ids) {
        for (std::size_t k = 0; k < distinct.size(); ++k) {
            if (distinct[k].second == id) {
                out.push_back(set.shells()[k]);
            }
        }
    }
    return out;
}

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
    std::map<std::string, ShellText> shell_texts;
    for (const std::vector<std::string>& words : lines) {
        if (words[0] != "shell") {
            continue;
        }
        ShellText text;
        text.angular_momentum = static_cast<int>(test::to_integer(words[2]));
        text.center = words[3];
        const std::int64_t count = test::to_integer(words[4]);
        for (std::int64_t g = 0; g < count; ++g) {
            text.exponents.push_back(words[5 + 2 * static_cast<std::size_t>(g)]);
            text.coefficients.push_back(words[6 + 2 * static_cast<std::size_t>(g)]);
        }
        shell_texts[words[1]] = text;
    }

    std::map<std::string, test::ErrorStatistics<Real>> statistics;
    const std::size_t outcome_index = test::outcome_index<Real>();
    std::int64_t blocks = 0;
    std::int64_t table_blocks = 0;
    std::int64_t refused = 0;
    std::array<std::int64_t, 3> outcome_counts{}; // A, R, E of the blocks read
    std::array<std::int64_t, 3> expected_counts{-1, -1, -1};
    // The current block: its computed values by (kind, functions), or none
    // when it was refused or belongs to another table.
    bool active = false;
    bool block_refused = false;
    std::int64_t combinations = 1;
    Real gamma_cartesian = Real(1);
    Real gamma_spherical = Real(1);
    std::map<std::string, std::vector<Real>> values;
    std::map<std::string, std::vector<int>> momenta;
    // The Cartesian elements of the blocks on A, B, C, D and on their
    // translated (t) and rotated (r) copies: block key without the suffix ->
    // variant -> element key -> (computed, tolerance).
    std::map<std::string, std::map<char, std::map<std::string, std::pair<Real, Real>>>> variants;
    std::string variant_key;
    char variant = ' ';
    // Whether the current block is the one-electron block of a shell with
    // itself, and the number of self-overlap elements compared.
    bool self_block = false;
    std::int64_t self_overlap_elements = 0;

    for (const std::vector<std::string>& words : lines) {
        if (words[0] == "outcomes") {
            if (words[1] == table && words[2] == scalar_traits<Real>::name) {
                for (std::size_t k = 0; k < 3; ++k) {
                    expected_counts[k] = test::to_integer(words[3 + k]);
                }
            }
            continue;
        }
        if (words[0] == "block") {
            active = words[1] == table;
            // The hostile-environment run uses every n-th block of the table.
            if (active) {
                active = (table_blocks++ % test::group_stride()) == 0;
            }
            if (!active) {
                continue;
            }
            ++blocks;
            values.clear();
            const bool one = words[2] == "one";
            const std::vector<std::string> ids(words.begin() + 3, words.begin() + (one ? 5 : 7));
            self_block = one && ids[0] == ids[1];
            const std::size_t after = one ? 6 : 7;
            const char expected = words[after][outcome_index];
            ++outcome_counts[expected == 'A' ? 0 : (expected == 'R' ? 1 : 2)];
            combinations = test::to_integer(words[after + 1]);
            gamma_cartesian = test::reference_value<Real>(words[after + 2]);
            gamma_spherical = test::reference_value<Real>(words[after + 3]);
            std::vector<std::pair<std::int64_t, std::string>> nuclei;
            if (one) {
                nuclei = geometry.nuclei.at(words[5]);
            } else {
                // One hydrogen nucleus at each distinct center of the shells.
                for (const std::string& id : ids) {
                    const std::string& center = shell_texts.at(id).center;
                    bool known = false;
                    for (const auto& nucleus : nuclei) {
                        known = known || nucleus.second == center;
                    }
                    if (!known) {
                        nuclei.emplace_back(1, center);
                    }
                }
            }
            std::vector<std::pair<std::int64_t, std::array<std::string, 3>>> positions;
            for (const auto& [z, center] : nuclei) {
                positions.emplace_back(z, geometry.centers.at(center));
            }
            const mahoqc::system::Molecule<Real> molecule = test::make_test_molecule<Real>(positions);
            const std::vector<basis::Shell<Real>> shells =
                make_shells<Real>(shell_texts, ids, nuclei, molecule);
            std::vector<int> ls;
            for (const basis::Shell<Real>& shell : shells) {
                ls.push_back(shell.angular_momentum);
            }
            block_refused = false;
            try {
                if (one) {
                    const integrals::detail::OneElectronBlock<Real> block =
                        integrals::detail::one_electron_block(shells[0], shells[1], molecule);
                    values["overlap cartesian"] = block.overlap;
                    values["kinetic cartesian"] = block.kinetic_energy;
                    values["nuclear cartesian"] = block.nuclear_attraction;
                    for (const std::string kind : {"overlap", "kinetic", "nuclear"}) {
                        values[kind + " spherical"] = integrals::detail::spherical_block<Real>(
                            values[kind + " cartesian"], std::span<const int>(ls));
                    }
                } else {
                    values["repulsion cartesian"] =
                        integrals::detail::repulsion_block(shells[0], shells[1], shells[2], shells[3]);
                    values["repulsion spherical"] = integrals::detail::spherical_block<Real>(
                        values["repulsion cartesian"], std::span<const int>(ls));
                }
            } catch (const integrals::detail::RangeFailure& failure) {
                block_refused = true;
                ++refused;
                const bool allowed = expected == 'R' || expected == 'E';
                MAHOQC_CHECK(allowed);
                const bool listed =
                    words.size() > after + 4 &&
                    test::quantity_listed(words[after + 4], outcome_index,
                                          std::string(integrals::to_string(failure.quantity)));
                MAHOQC_CHECK(listed);
                if (!allowed || !listed) {
                    std::cerr << "    unexpected refusal at " << integrals::to_string(failure.quantity)
                              << " of block";
                    for (const std::string& word : words) {
                        std::cerr << " " << word;
                    }
                    std::cerr << "\n";
                }
            }
            if (!block_refused) {
                MAHOQC_CHECK(expected != 'R');
            }
            momenta["shape"] = ls;
            variant = ' ';
            variant_key = words[2];
            for (const std::string& id : ids) {
                const std::string& center = shell_texts.at(id).center;
                const bool copy = center.size() == 2 && (center[1] == 't' || center[1] == 'r') &&
                                  std::string("ABCD").find(center[0]) != std::string::npos;
                if (copy) {
                    variant = center[1];
                }
                // The shell id <l>-<center>-<number of primitives> with the
                // suffix of the copy removed from the center, so that blocks
                // of shells with different numbers of primitives have
                // different keys.
                const std::string primitives = id.substr(id.rfind('-') + 1);
                variant_key += " " + std::to_string(shell_texts.at(id).angular_momentum) + "-" +
                               (copy ? center.substr(0, 1) : center) + "-" + primitives;
            }
            continue;
        }
        if (words[0] != "element" || !active || block_refused) {
            continue;
        }
        const std::string key = words[1] + " " + words[2];
        const bool four = words[1] == "repulsion";
        const std::vector<int>& ls = momenta["shape"];
        const bool spherical = words[2] == "spherical";
        std::array<Index, 4> index{};
        const std::size_t indices = four ? 4 : 2;
        for (std::size_t k = 0; k < indices; ++k) {
            index[k] = test::to_integer(words[3 + k]);
        }
        Index offset = 0;
        Index stride = 1;
        for (std::size_t k = 0; k < indices; ++k) {
            const int l = ls[k];
            const Index extent = spherical ? 2 * l + 1 : (l + 1) * (l + 2) / 2;
            offset += index[k] * stride;
            stride *= extent;
        }
        const std::size_t value_at = 3 + indices;
        const Real& computed = values.at(key)[static_cast<std::size_t>(offset)];
        const Real reference = test::reference_value<Real>(words[value_at]);
        const test::Bound<Real> bound = test::read_bound<Real>(words, value_at + 1);
        const Real allowed =
            test::tolerance(bound, reference, combinations, spherical ? gamma_spherical : gamma_cartesian);
        const Real difference = computed - reference;
        const Real error = mahoqc::math::abs(difference);
        const bool within = error <= allowed;
        MAHOQC_CHECK(within);
        if (!within) {
            std::cerr << "    computed " << mahoqc::format_decimal(computed) << ", tolerance "
                      << mahoqc::format_decimal(allowed) << ", element:";
            for (const std::string& word : words) {
                std::cerr << " " << word;
            }
            std::cerr << "\n";
        }
        test::ErrorStatistics<Real>& entry = statistics[key];
        entry.label = "contracted " + key;
        entry.add(computed, reference, bound, allowed);
        // Self-overlap: 1 on the diagonal of both kinds, 0 off the diagonal of
        // the solid-harmonic block (GBS-EQ-018, GBS-EQ-017).
        if (self_block && words[1] == "overlap" && (spherical || index[0] == index[1])) {
            const Real exact = index[0] == index[1] ? Real(1) : Real(0);
            const Real deviation = mahoqc::math::abs(Real(computed - exact));
            const bool unit = deviation <= allowed;
            MAHOQC_CHECK(unit);
            if (!unit) {
                std::cerr << "    self-overlap " << mahoqc::format_decimal(computed)
                          << ", tolerance " << mahoqc::format_decimal(allowed) << ", element:";
                for (const std::string& word : words) {
                    std::cerr << " " << word;
                }
                std::cerr << "\n";
            }
            ++self_overlap_elements;
        }
        if (!spherical) {
            std::string element_key = words[1];
            for (std::size_t k = 0; k < indices; ++k) {
                element_key += " " + words[3 + k];
            }
            variants[variant_key][variant][element_key] = {computed, allowed};
        }
    }

    // Translation and rotation.
    std::int64_t compared = 0;
    for (const auto& [block_key, copies] : variants) {
        const auto original = copies.find(' ');
        if (original == copies.end()) {
            continue;
        }
        // The angular momenta of the block from its key "<kind> l-C l-C ...".
        std::vector<int> ls;
        {
            std::istringstream fields(block_key);
            std::string word;
            fields >> word;
            while (fields >> word) {
                ls.push_back(std::stoi(word.substr(0, word.find('-'))));
            }
        }
        for (const auto& [copy, elements] : copies) {
            if (copy == ' ') {
                continue;
            }
            for (const auto& [element_key, entry] : original->second) {
                std::istringstream fields(element_key);
                std::string kind;
                fields >> kind;
                std::string mapped = kind;
                bool negative = false;
                for (const int l : ls) {
                    Index position = 0;
                    fields >> position;
                    if (copy == 'r') {
                        const std::array<int, 3> powers =
                            basis::cartesian_components(l)[static_cast<std::size_t>(position)];
                        negative = negative != (powers[1] % 2 == 1);
                        position = basis::cartesian_position({powers[1], powers[0], powers[2]});
                    }
                    mapped += " " + std::to_string(position);
                }
                const auto found = elements.find(mapped);
                MAHOQC_CHECK(found != elements.end());
                if (found == elements.end()) {
                    continue;
                }
                const Real image = negative ? Real(-found->second.first) : found->second.first;
                const Real difference = entry.first - image;
                const Real error = mahoqc::math::abs(difference);
                const Real allowed = entry.second + found->second.second;
                const bool within = error <= allowed;
                MAHOQC_CHECK(within);
                if (!within) {
                    std::cerr << "    " << (copy == 't' ? "translation" : "rotation") << " of "
                              << block_key << ", " << element_key << ": "
                              << mahoqc::format_decimal(entry.first) << " and "
                              << mahoqc::format_decimal(image) << "\n";
                }
                ++compared;
            }
        }
    }
    std::cerr << "translated and rotated elements compared [" << scalar_traits<Real>::name
              << "]: " << compared << "\n";
    std::cerr << "self-overlap elements compared with 1 or 0 [" << scalar_traits<Real>::name
              << "]: " << self_overlap_elements << "\n";
    if (test::group_stride() == 1) {
        MAHOQC_CHECK(self_overlap_elements > 0);
        if (table == "ieee") {
            MAHOQC_CHECK(compared > 0);
        }
    }
    for (const auto& [key, entry] : statistics) {
        entry.print(std::cerr);
    }
    std::cerr << "blocks [" << scalar_traits<Real>::name << "]: " << blocks << ", refused "
              << refused << "; expected outcomes " << outcome_counts[0] << " A, "
              << outcome_counts[1] << " R, " << outcome_counts[2] << " E\n";
    MAHOQC_CHECK(blocks > 0);
    if (test::group_stride() == 1) {
        MAHOQC_CHECK(outcome_counts == expected_counts);
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0]
                  << " <integrals-contracted-references.txt> [--every <n>] [--mpfr-precision <bits>]\n";
        return 2;
    }
    data_path = argv[1];
    std::vector<char*> arguments = mahoqc::test::take_group_stride(argc - 1, argv + 1);
    return mahoqc::test::run(static_cast<int>(arguments.size()), arguments.data(),
                             [] { mahoqc::test::for_each_real_type([](auto type) { test_references(type); }); });
}
