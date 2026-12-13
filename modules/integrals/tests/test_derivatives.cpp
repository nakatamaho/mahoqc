// Tests of the derivative kernels of M5 part A for every enabled real type
// (docs/verification/gradients.md, "A. Derivative integrals",
// "Implementation correctness", "Precision per type"):
//
//   - references: every element of the data file of
//     tools/reference/derivative-integrals-test-values.py (fourth-order
//     central differences of independent oracle-3 integrals, which do not use
//     raising or lowering) is compared with one_electron_derivative_block,
//     attraction_center_derivative_block and repulsion_derivative_block, in
//     Cartesian and solid-harmonic functions (DRV-EQ-003, DRV-EQ-005,
//     DRV-EQ-006, DRV-EQ-007): s, p, d, f and one g shell, contracted and
//     single primitives, coincident centers, an operator center on each
//     Gaussian center and on the product center, tight and diffuse exponents;
//   - translational sum rules (DRV-EQ-008) for every element of those blocks:
//     the sum over the center slots of S, T and of the repulsion, and the
//     sum over the slots of the basis-function part of the attraction plus
//     the operator-center terms of all nuclei, each zero within the sum of
//     the tolerances of its terms plus the rounding of the sum;
//   - the canonical-quartet weighting against the full loop: for a basis of
//     an s and a p shell on one nucleus and an s shell on another, and weights
//     over function indices with the eight-fold symmetry of ERI-EQ-005, the
//     contraction over every ordered shell quartet equals the contraction over
//     the canonical shell quartets, whole blocks, weighted by their
//     shell-level multiplicity, and both equal the contraction of the
//     references;
//   - kernel-only sum rules (DRV-EQ-008) over every element of every
//     evaluated block, sampled or not, with a tolerance on the scale
//     n_terms eps_p Ibar (Ibar: the largest companion of the block's bound
//     data), independent of the reference values;
//   - shapes, determinism (bitwise equal repeated evaluations), the error
//     paths (function kind, shell and nucleus indices), and the M2 range
//     checks with L + 1: binary32 shell pairs whose M2 integrals are in
//     range and whose derivatives are refused, once at a needed Hermite
//     coefficient below the range and once at a formed, unneeded one.
//
// Tolerance (floating-point plus algorithmic): that of reference_support.hpp,
// from the bound evaluator tools/reference/integral_bounds.py applied to the
// evaluation order of the kernels, with N_comb and Gamma of the block, plus
// twice the estimate of the error of the finite-difference oracle written with
// each value. The sum-rule tolerance is the sum of the tolerances of the terms
// (each term is within its tolerance of its exact value, and the exact terms
// sum to zero) plus 2 n eps_p times the sum of the magnitudes of the n
// computed terms (the recursive summation in Real). The canonical-quartet
// tolerances are the analogous sums with |weight| times the tolerances.
//
// Each block carries the expected outcome of the range checks per type (A or
// E, never R): a kernel call may be refused only where the outcome is E, and
// then with one of the listed quantities.

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/basis/components.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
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
#include <utility>
#include <vector>

namespace {

using mahoqc::Error;
using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace basis = mahoqc::basis;
namespace integrals = mahoqc::integrals;
namespace math = mahoqc::math;
namespace test = mahoqc::test;

std::string data_path;

struct ShellText {
    int angular_momentum = 0;
    std::string center;
    std::vector<std::string> exponents;
    std::vector<std::string> coefficients;
};

// A molecule of the nuclei set and a basis holding the shells `ids` (each
// distinct id once, in nondecreasing order of their atoms, as inline shells
// must be listed); `indices` receives the shell index of each id.
template <RealScalar Real> struct BlockBasis {
    mahoqc::system::Molecule<Real> molecule;
    basis::BasisSet<Real> set;
    std::vector<Index> indices;
};

template <RealScalar Real>
BlockBasis<Real> make_block_basis(const std::map<std::string, ShellText>& shell_texts,
                                  const std::vector<std::string>& ids,
                                  const std::vector<std::pair<std::int64_t, std::string>>& nuclei,
                                  const test::Geometry& geometry) {
    std::vector<std::pair<std::int64_t, std::array<std::string, 3>>> positions;
    for (const auto& [z, center] : nuclei) {
        positions.emplace_back(z, geometry.centers.at(center));
    }
    mahoqc::system::Molecule<Real> molecule = test::make_test_molecule<Real>(positions);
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
    basis::BasisSet<Real> set = basis::detail::make_basis_set(molecule, input, {});
    std::vector<Index> indices;
    for (const std::string& id : ids) {
        for (std::size_t k = 0; k < distinct.size(); ++k) {
            if (distinct[k].second == id) {
                indices.push_back(static_cast<Index>(k));
            }
        }
    }
    return BlockBasis<Real>{std::move(molecule), std::move(set), std::move(indices)};
}

// The quantity named by a numerical_failure of a block ("... at <quantity>;
// use a wider type").
std::string refused_quantity(const std::string& message) {
    const std::size_t at = message.rfind(" at ");
    const std::size_t end = message.rfind(';');
    if (at == std::string::npos || end == std::string::npos || end < at) {
        return message;
    }
    return message.substr(at + 4, end - at - 4);
}

std::size_t extent(int l, const std::string& functions) {
    return functions == "cartesian" ? static_cast<std::size_t>(basis::cartesian_count(l))
                                    : static_cast<std::size_t>(basis::spherical_count(l));
}

// A sum and its tolerance, built term by term.
template <RealScalar Real> struct ToleratedSum {
    Real sum = Real(0);
    Real tolerance = Real(0);
    Real magnitudes = Real(0);
    std::int64_t terms = 0;

    void add(const Real& value, const Real& allowed) {
        sum = sum + value;
        tolerance = tolerance + allowed;
        magnitudes = magnitudes + math::abs(value);
        ++terms;
    }
    Real allowed() const {
        const Real eps = test::unit_roundoff<Real>();
        const Real count = math::from_integer<Real>(2 * terms);
        const Real rounding = count * eps;
        const Real summation = rounding * magnitudes;
        return tolerance + summation;
    }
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

    const std::size_t outcome_index = test::outcome_index<Real>();
    std::map<std::string, test::ErrorStatistics<Real>> statistics;
    std::int64_t blocks = 0;
    std::int64_t table_blocks = 0;
    std::int64_t refused = 0;
    std::int64_t compared = 0;
    // Sum rules: key "<kind group> <functions> <element> <dir>" -> sum.
    std::map<std::string, ToleratedSum<Real>> sum_rules;
    std::int64_t sum_rule_count = 0;
    Real largest_sum_rule_ratio = Real(0); // |sum| / (eps_p sum |terms|)

    // The whole basis of the canonical-quartet test.
    std::string basis_name;
    std::vector<std::string> basis_ids;
    std::string basis_nuclei;
    // Reference, computed value, and tolerance of every element, slot and
    // direction of the ordered quartets of the whole basis (Cartesian, at the
    // kernel offset element + B (direction + 3 slot)): quartet key -> entry.
    struct QuartetEntry {
        std::array<Index, 4> shells{};
        std::array<std::size_t, 4> extents{};
        std::vector<Real> reference;
        std::vector<Real> computed;
        std::vector<Real> tolerance;
        std::vector<bool> seen;
    };
    std::map<std::array<Index, 4>, QuartetEntry> whole;

    // The current block.
    bool active = false;
    bool one = false;
    bool in_basis = false;
    std::int64_t combinations = 1;
    Real gamma_cartesian = Real(1);
    Real gamma_spherical = Real(1);
    std::vector<int> ls;
    std::array<Index, 4> block_shells{};
    // Computed values: "<kind> <functions>" -> block (empty when refused).
    std::map<std::string, std::vector<Real>> values;
    std::map<std::string, bool> refused_kernel;
    std::string block_text;
    std::size_t block_nuclei = 0;
    // Largest absolute companion (bound data of the file) of the lines of the
    // block per sum-rule group "<S|T|V|G> <functions>" (W lines count for V).
    std::map<std::string, Real> block_companion;

    // Kernel-only sum rules (DRV-EQ-008) over every element of every
    // evaluated block, sampled or not: per group, element and direction, the
    // recursive sum over the slots (and, for V, the operator terms of every
    // nucleus in nucleus order) must satisfy
    //     |sum| <= c_kernel_sum_rule * n_terms * eps_p * Ibar,
    // Ibar the largest companion of the block's lines of that group. The
    // tolerance uses neither the reference values nor their tolerances, so
    // the check can fail independently of the element comparisons.
    // c_kernel_sum_rule is chosen from the measured ratios with margin
    // (docs/verification/gradients.md, part A implementation record).
    const Real c_kernel_sum_rule = Real(16);
    std::map<std::string, Real> kernel_rule_ratio;
    std::map<std::string, std::int64_t> kernel_rule_count;
    std::int64_t kernel_rule_skipped = 0;
    auto flush_kernel_sum_rules = [&]() {
        if (!active) {
            return;
        }
        const Real eps = test::unit_roundoff<Real>();
        for (const std::string functions : {"cartesian", "spherical"}) {
            std::size_t size = 1;
            for (const int l : ls) {
                size *= extent(l, functions);
            }
            const std::vector<std::string> kinds =
                one ? std::vector<std::string>{"S", "T", "V"} : std::vector<std::string>{"G"};
            for (const std::string& kind : kinds) {
                const std::string group = kind + " " + functions;
                // The kernels whose values enter the rule.
                std::vector<std::string> keys{group};
                if (kind == "V") {
                    for (std::size_t c = 0; c < block_nuclei; ++c) {
                        keys.push_back("W" + std::to_string(c) + " " + functions);
                    }
                }
                const std::string kernel_key = kind == "G" ? group : "V " + functions;
                bool available = block_companion.count(group) != 0;
                for (const std::string& key : keys) {
                    const std::string lookup = key == group ? kernel_key : key;
                    available = available && refused_kernel.count(lookup) != 0 &&
                                !refused_kernel.at(lookup);
                }
                if (!available) {
                    ++kernel_rule_skipped;
                    continue;
                }
                const Real ibar = block_companion.at(group);
                const std::size_t slots = one ? 2 : 4;
                const std::size_t terms = kind == "V" ? slots + block_nuclei : slots;
                const Real n_terms = math::from_integer<Real>(static_cast<std::int64_t>(terms));
                const Real scale_terms = n_terms * eps;
                const Real scale = scale_terms * ibar;
                const Real allowed = c_kernel_sum_rule * scale;
                const std::vector<Real>& slotted = values.at(group);
                for (std::size_t element = 0; element < size; ++element) {
                    for (std::size_t direction = 0; direction < 3; ++direction) {
                        Real sum = Real(0);
                        for (std::size_t slot = 0; slot < slots; ++slot) {
                            sum = sum + slotted[element + size * (direction + 3 * slot)];
                        }
                        if (kind == "V") {
                            for (std::size_t c = 0; c < block_nuclei; ++c) {
                                const std::vector<Real>& center =
                                    values.at("W" + std::to_string(c) + " " + functions);
                                sum = sum + center[element + size * direction];
                            }
                        }
                        const Real magnitude = math::abs(sum);
                        const bool ok = magnitude <= allowed;
                        MAHOQC_CHECK(ok);
                        if (!ok) {
                            std::cerr << "    kernel sum rule " << group << " element " << element
                                      << " direction " << direction << " of " << block_text
                                      << ": " << mahoqc::format_decimal(sum) << " allowed "
                                      << mahoqc::format_decimal(allowed) << "\n";
                        }
                        if (scale > Real(0)) {
                            const Real ratio = magnitude / scale;
                            auto [position, inserted] = kernel_rule_ratio.emplace(kind, ratio);
                            if (!inserted) {
                                position->second = math::max(position->second, ratio);
                            }
                        }
                        ++kernel_rule_count[kind];
                    }
                }
            }
        }
    };

    auto flush_sum_rules = [&]() {
        for (const auto& [key, rule] : sum_rules) {
            const Real allowed = rule.allowed();
            const bool ok = math::abs(rule.sum) <= allowed;
            MAHOQC_CHECK(ok);
            if (!ok) {
                std::cerr << "    sum rule " << key << " of " << block_text << ": "
                          << mahoqc::format_decimal(rule.sum) << " allowed "
                          << mahoqc::format_decimal(allowed) << "\n";
            }
            if (rule.magnitudes > Real(0)) {
                const Real eps = test::unit_roundoff<Real>();
                const Real scale = eps * rule.magnitudes;
                const Real ratio = math::abs(rule.sum) / scale;
                largest_sum_rule_ratio = math::max(largest_sum_rule_ratio, ratio);
            }
            ++sum_rule_count;
        }
        sum_rules.clear();
    };

    for (const std::vector<std::string>& words : lines) {
        if (words[0] == "basisset") {
            basis_name = words[1];
            basis_nuclei = words[2];
            const std::int64_t count = test::to_integer(words[3]);
            basis_ids.assign(words.begin() + 4, words.begin() + 4 + count);
            continue;
        }
        if (words[0] == "block") {
            flush_sum_rules();
            flush_kernel_sum_rules();
            active = words[1] == table;
            if (active) {
                active = (table_blocks++ % test::group_stride()) == 0;
            }
            if (!active) {
                continue;
            }
            ++blocks;
            values.clear();
            refused_kernel.clear();
            block_companion.clear();
            block_text.clear();
            for (const std::string& word : words) {
                block_text += word + " ";
            }
            one = words[2] == "one";
            const std::vector<std::string> ids(words.begin() + 3, words.begin() + (one ? 5 : 7));
            const std::string& nuclei_name = words[one ? 5 : 7];
            const std::size_t after = one ? 6 : 8;
            combinations = test::to_integer(words[after]);
            gamma_cartesian = test::reference_value<Real>(words[after + 1]);
            gamma_spherical = test::reference_value<Real>(words[after + 2]);
            const std::string outcome = words[after + 3];
            const std::string quantities = words.size() > after + 4 ? words[after + 4] : "";
            const char expected = outcome[outcome_index];
            MAHOQC_CHECK(expected == 'A' || expected == 'E');

            // A block of the whole basis is evaluated in the basis of all its
            // shells, so that the shell indices are those of the basis.
            in_basis = !one && !basis_ids.empty() && nuclei_name == basis_nuclei &&
                       std::all_of(ids.begin(), ids.end(), [&](const std::string& id) {
                           return std::find(basis_ids.begin(), basis_ids.end(), id) !=
                                  basis_ids.end();
                       }) &&
                       words[1] == "ieee";
            std::vector<std::string> basis_shell_ids = ids;
            if (in_basis) {
                basis_shell_ids = basis_ids;
            }
            const BlockBasis<Real> built = make_block_basis<Real>(
                shell_texts, basis_shell_ids, geometry.nuclei.at(nuclei_name), geometry);
            block_nuclei = built.molecule.nuclei().size();
            ls.clear();
            for (std::size_t k = 0; k < ids.size(); ++k) {
                const std::size_t position = static_cast<std::size_t>(
                    std::find(basis_shell_ids.begin(), basis_shell_ids.end(), ids[k]) -
                    basis_shell_ids.begin());
                block_shells[k] = built.indices[position];
                ls.push_back(shell_texts.at(ids[k]).angular_momentum);
            }

            auto run = [&](const std::string& key, auto&& compute) {
                try {
                    values[key] = compute();
                    refused_kernel[key] = false;
                } catch (const Error& error) {
                    refused_kernel[key] = true;
                    ++refused;
                    const bool allowed = error.kind() == ErrorKind::numerical_failure &&
                                         expected == 'E' &&
                                         test::quantity_listed(quantities, outcome_index,
                                                               refused_quantity(error.what()));
                    MAHOQC_CHECK(allowed);
                    if (!allowed) {
                        std::cerr << "    unexpected error " << error.what() << " in "
                                  << block_text << "\n";
                    }
                }
            };
            for (const std::string functions : {"cartesian", "spherical"}) {
                const basis::FunctionKind kind = functions == std::string("cartesian")
                                                     ? basis::FunctionKind::cartesian
                                                     : basis::FunctionKind::spherical;
                if (one) {
                    std::vector<Real> overlap;
                    std::vector<Real> kinetic;
                    run("V " + std::string(functions), [&]() {
                        integrals::OneElectronDerivativeBlock<Real> block =
                            integrals::one_electron_derivative_block(
                                built.molecule, built.set, block_shells[0], block_shells[1], kind);
                        overlap = std::move(block.overlap);
                        kinetic = std::move(block.kinetic_energy);
                        return std::move(block.nuclear_attraction);
                    });
                    if (!refused_kernel["V " + std::string(functions)]) {
                        values["S " + std::string(functions)] = std::move(overlap);
                        values["T " + std::string(functions)] = std::move(kinetic);
                    }
                    for (std::size_t c = 0; c < built.molecule.nuclei().size(); ++c) {
                        run("W" + std::to_string(c) + " " + functions, [&]() {
                            return integrals::attraction_center_derivative_block(
                                built.molecule, built.set, block_shells[0], block_shells[1],
                                static_cast<Index>(c), kind);
                        });
                    }
                } else {
                    run("G " + std::string(functions), [&]() {
                        return integrals::repulsion_derivative_block(
                            built.set, block_shells[0], block_shells[1], block_shells[2],
                            block_shells[3], kind);
                    });
                }
            }
            continue;
        }
        if (!active || words[0] != "d") {
            continue;
        }
        // d <kind> <functions> <slot> <dir> <indices...> <value> <estimate> <c> <r> <i> <b>
        const std::string& kind = words[1];
        const std::string& functions = words[2];
        const std::size_t slot = static_cast<std::size_t>(test::to_integer(words[3]));
        const std::size_t direction = static_cast<std::size_t>(test::to_integer(words[4]));
        const std::size_t index_count = one ? 2 : 4;
        std::array<std::size_t, 4> e{};
        std::array<std::size_t, 4> n{};
        std::size_t element = 0;
        std::size_t stride = 1;
        std::size_t size = 1;
        for (std::size_t k = 0; k < index_count; ++k) {
            e[k] = static_cast<std::size_t>(test::to_integer(words[5 + k]));
            n[k] = extent(ls[k], functions);
            element += e[k] * stride;
            stride *= n[k];
            size *= n[k];
        }
        const std::size_t first = 5 + index_count;
        const Real reference = test::reference_value<Real>(words[first]);
        const Real estimate = test::reference_value<Real>(words[first + 1]);
        const test::Bound<Real> bound = test::read_bound<Real>(words, first + 2);
        const Real gamma = functions == "cartesian" ? gamma_cartesian : gamma_spherical;
        const Real base = test::tolerance(bound, reference, combinations, gamma);
        const Real two_estimates = Real(2) * estimate;
        const Real allowed = base + two_estimates;

        const std::string key = kind == "W" ? "W" + std::to_string(slot) + " " + functions
                                            : kind + " " + functions;
        {
            const std::string group = (kind == "W" ? std::string("V") : kind) + " " + functions;
            auto [position, inserted] = block_companion.emplace(group, bound.companion);
            if (!inserted) {
                position->second = math::max(position->second, bound.companion);
            }
        }
        if (refused_kernel.count(key) == 0 || refused_kernel.at(key)) {
            continue;
        }
        const std::vector<Real>& block = values.at(key);
        const std::size_t offset =
            kind == "W" ? element + size * direction : element + size * (direction + 3 * slot);
        MAHOQC_CHECK(offset < block.size());
        if (offset >= block.size()) {
            continue;
        }
        const Real& computed = block[offset];
        const Real difference = computed - reference;
        const Real error = math::abs(difference);
        const bool ok = error <= allowed;
        MAHOQC_CHECK(ok);
        if (!ok) {
            std::cerr << "    " << block_text << "| d " << kind << " " << functions << " " << slot
                      << " " << direction << " element " << element << ": computed "
                      << mahoqc::format_decimal(computed) << " reference "
                      << mahoqc::format_decimal(reference) << " allowed "
                      << mahoqc::format_decimal(allowed) << "\n";
        }
        ++compared;
        const std::string group = (one ? "one-electron " : "repulsion ") + functions;
        statistics[group].label = group;
        statistics[group].add(computed, reference, bound, allowed);

        // Sum rules (DRV-EQ-008): S, T, G over their slots; V over its slots
        // together with the operator terms W of every nucleus.
        const std::string rule_kind = (kind == "W") ? "V" : kind;
        sum_rules[rule_kind + " " + functions + " " + std::to_string(element) + " " +
                  std::to_string(direction)]
            .add(computed, allowed);

        // The whole basis: keep reference, computed value, and tolerance.
        if (in_basis && functions == "cartesian") {
            QuartetEntry& entry = whole[block_shells];
            if (entry.seen.empty()) {
                entry.shells = block_shells;
                for (std::size_t k = 0; k < 4; ++k) {
                    entry.extents[k] = n[k];
                }
                entry.reference.assign(12 * size, Real(0));
                entry.computed.assign(12 * size, Real(0));
                entry.tolerance.assign(12 * size, Real(0));
                entry.seen.assign(12 * size, false);
            }
            entry.reference[offset] = reference;
            entry.computed[offset] = computed;
            entry.tolerance[offset] = allowed;
            entry.seen[offset] = true;
        }
    }
    flush_sum_rules();
    flush_kernel_sum_rules();

    MAHOQC_CHECK(blocks > 0);
    MAHOQC_CHECK(compared > 0);
    std::cerr << "references [" << scalar_traits<Real>::name << "] table " << table << ": "
              << blocks << " blocks, " << compared << " values, " << refused
              << " kernel calls refused (outcome E), " << sum_rule_count
              << " sum rules; max |sum|/(eps_p sum|terms|) = "
              << mahoqc::format_decimal(largest_sum_rule_ratio) << "\n";
    for (const auto& [group, stats] : statistics) {
        stats.print(std::cerr);
    }
    std::cerr << "kernel sum rules [" << scalar_traits<Real>::name << "] (all elements, c = "
              << mahoqc::format_decimal(c_kernel_sum_rule) << "):";
    for (const auto& [kind, count] : kernel_rule_count) {
        std::cerr << " " << kind << " " << count << " max |sum|/(n_terms eps_p Ibar) = "
                  << (kernel_rule_ratio.count(kind) != 0
                          ? mahoqc::format_decimal(kernel_rule_ratio.at(kind))
                          : std::string("0"))
                  << ";";
    }
    std::cerr << " " << kernel_rule_skipped << " groups skipped (no bound data of that function kind in the file, or a kernel refused)\n";
    MAHOQC_CHECK(!kernel_rule_count.empty());

    // Canonical-quartet weighting against the full loop (docs/design/
    // gradients.md, "Permutational symmetry"). Only in the full runs.
    if (whole.empty() || test::group_stride() != 1) {
        return;
    }
    const BlockBasis<Real> built =
        make_block_basis<Real>(shell_texts, basis_ids, geometry.nuclei.at(basis_nuclei), geometry);
    const Index shell_count = static_cast<Index>(basis_ids.size());
    MAHOQC_CHECK(static_cast<Index>(whole.size()) ==
                 shell_count * shell_count * shell_count * shell_count);
    // First Cartesian function index of each shell of the basis.
    std::vector<Index> first_function(static_cast<std::size_t>(shell_count) + 1, 0);
    for (Index k = 0; k < shell_count; ++k) {
        const int l = built.set.shells()[static_cast<std::size_t>(k)].angular_momentum;
        first_function[static_cast<std::size_t>(k) + 1] =
            first_function[static_cast<std::size_t>(k)] + basis::cartesian_count(l);
    }
    // Weights Gamma_{mu nu lambda kappa} = P_{mu nu} P_{lambda kappa}
    // - (P_{mu lambda} P_{nu kappa} + P_{mu kappa} P_{nu lambda}) / 4 over
    // function indices, with a symmetric dyadic P, which have the symmetry of
    // ERI-EQ-005.
    auto density = [](Index a, Index b) -> Real {
        const Real numerator = math::from_integer<Real>(3 + a + b + (a == b ? 4 : 0));
        return numerator / Real(8);
    };
    auto weight = [&](const std::array<Index, 4>& q) -> Real {
        const Real coulomb = density(q[0], q[1]) * density(q[2], q[3]);
        const Real exchange_1 = density(q[0], q[2]) * density(q[1], q[3]);
        const Real exchange_2 = density(q[0], q[3]) * density(q[1], q[2]);
        const Real exchange_sum = exchange_1 + exchange_2;
        const Real exchange = exchange_sum / Real(4);
        return coulomb - exchange;
    };
    const std::size_t atoms = built.molecule.nuclei().size();
    // g[atom][direction] for the full loop, the canonical loop, and the
    // references (full loop over the reference values).
    std::vector<std::array<ToleratedSum<Real>, 3>> full(atoms);
    std::vector<std::array<ToleratedSum<Real>, 3>> canonical(atoms);
    std::vector<std::array<ToleratedSum<Real>, 3>> referenced(atoms);
    bool complete = true;
    for (const auto& [shells, entry] : whole) {
        // Canonical shell quartets and their shell-level multiplicity: the
        // number of distinct ordered shell quartets in the orbit under
        // ERI-EQ-005. Each block enters whole, with every element order.
        const bool canonical_quartet =
            shells[0] >= shells[1] && shells[2] >= shells[3] &&
            (shells[0] * (shells[0] + 1) / 2 + shells[1] >= shells[2] * (shells[2] + 1) / 2 + shells[3]);
        const std::int64_t multiplicity = (shells[0] != shells[1] ? 2 : 1) *
                                          (shells[2] != shells[3] ? 2 : 1) *
                                          ((shells[0] != shells[2] || shells[1] != shells[3]) ? 2 : 1);
        const Real factor = math::from_integer<Real>(multiplicity);
        const std::array<std::size_t, 4>& ext = entry.extents;
        const std::size_t size = ext[0] * ext[1] * ext[2] * ext[3];
        for (std::size_t element = 0; element < size; ++element) {
            std::array<Index, 4> functions{};
            std::size_t rest = element;
            for (std::size_t k = 0; k < 4; ++k) {
                functions[k] = first_function[static_cast<std::size_t>(shells[k])] +
                               static_cast<Index>(rest % ext[k]);
                rest /= ext[k];
            }
            const Real w = weight(functions);
            const Real magnitude = math::abs(w);
            for (std::size_t slot = 0; slot < 4; ++slot) {
                const std::size_t atom = static_cast<std::size_t>(
                    built.set.shells()[static_cast<std::size_t>(shells[slot])].atom_index);
                for (std::size_t direction = 0; direction < 3; ++direction) {
                    const std::size_t position = element + size * (direction + 3 * slot);
                    complete = complete && entry.seen[position];
                    const Real full_term = w * entry.computed[position];
                    const Real full_allowed = magnitude * entry.tolerance[position];
                    full[atom][direction].add(full_term, full_allowed);
                    const Real reference_term = w * entry.reference[position];
                    const Real reference_allowed = Real(0);
                    referenced[atom][direction].add(reference_term, reference_allowed);
                    if (canonical_quartet) {
                        const Real weighted = factor * w;
                        const Real canonical_term = weighted * entry.computed[position];
                        const Real weighted_magnitude = math::abs(weighted);
                        const Real canonical_allowed =
                            weighted_magnitude * entry.tolerance[position];
                        canonical[atom][direction].add(canonical_term, canonical_allowed);
                    }
                }
            }
        }
    }
    MAHOQC_CHECK(complete);
    for (std::size_t atom = 0; atom < atoms; ++atom) {
        for (std::size_t direction = 0; direction < 3; ++direction) {
            const ToleratedSum<Real>& f = full[atom][direction];
            const ToleratedSum<Real>& c = canonical[atom][direction];
            const ToleratedSum<Real>& r = referenced[atom][direction];
            const Real full_minus_reference = f.sum - r.sum;
            const Real canonical_minus_reference = c.sum - r.sum;
            const Real full_minus_canonical = f.sum - c.sum;
            const Real full_allowed = f.allowed() + r.allowed();
            const Real canonical_allowed = c.allowed() + r.allowed();
            const Real both_allowed = f.allowed() + c.allowed();
            const bool ok_full = math::abs(full_minus_reference) <= full_allowed;
            const bool ok_canonical = math::abs(canonical_minus_reference) <= canonical_allowed;
            const bool ok_both = math::abs(full_minus_canonical) <= both_allowed;
            MAHOQC_CHECK(ok_full);
            MAHOQC_CHECK(ok_canonical);
            MAHOQC_CHECK(ok_both);
            if (!ok_full || !ok_canonical || !ok_both) {
                std::cerr << "    canonical test atom " << atom << " direction " << direction
                          << ": full " << mahoqc::format_decimal(f.sum) << " canonical "
                          << mahoqc::format_decimal(c.sum) << " reference "
                          << mahoqc::format_decimal(r.sum) << "\n";
            }
        }
    }
    std::cerr << "canonical-quartet weighting [" << scalar_traits<Real>::name << "]: "
              << whole.size() << " ordered quartets of basis " << basis_name << " compared\n";
}

// Block sizes, the error paths, and determinism, on a small basis with an s,
// a p and a d shell on two nuclei. (The layout, center slot slowest, then
// direction, then the M2 order, is tested by the references, which address
// every value by slot, direction and element.)
template <RealScalar Real> void test_shapes_and_errors(std::type_identity<Real>) {
    const mahoqc::system::Molecule<Real> molecule =
        test::make_test_molecule<Real>({{8, {"0", "0", "0.25"}}, {1, {"0", "1.4375", "-0.875"}}});
    basis::BasisInput input;
    input.functions = basis::FunctionKind::both;
    const std::array<std::pair<std::int64_t, int>, 3> layout{{{0, 2}, {0, 1}, {1, 0}}};
    for (std::size_t k = 0; k < layout.size(); ++k) {
        basis::ShellInput shell;
        shell.atom = layout[k].first;
        shell.angular_momentum = layout[k].second;
        shell.exponents = {"1.375", "0.34375"};
        shell.coefficients = {"0.5625", "0.4375"};
        shell.location = "basis.shells[" + std::to_string(k) + "]";
        input.shells.push_back(shell);
    }
    const basis::BasisSet<Real> set = basis::detail::make_basis_set(molecule, input, {});
    using basis::FunctionKind;
    for (const FunctionKind kind : {FunctionKind::cartesian, FunctionKind::spherical}) {
        auto count = [kind](int l) -> std::size_t {
            return static_cast<std::size_t>(kind == FunctionKind::cartesian
                                                ? basis::cartesian_count(l)
                                                : basis::spherical_count(l));
        };
        const integrals::OneElectronDerivativeBlock<Real> one =
            integrals::one_electron_derivative_block(molecule, set, 0, 1, kind);
        const std::size_t pair = count(2) * count(1);
        MAHOQC_CHECK(one.overlap.size() == 6 * pair);
        MAHOQC_CHECK(one.kinetic_energy.size() == 6 * pair);
        MAHOQC_CHECK(one.nuclear_attraction.size() == 6 * pair);
        const std::vector<Real> center =
            integrals::attraction_center_derivative_block(molecule, set, 2, 0, 1, kind);
        MAHOQC_CHECK(center.size() == 3 * count(0) * count(2));
        const std::vector<Real> repulsion =
            integrals::repulsion_derivative_block(set, 0, 2, 1, 1, kind);
        MAHOQC_CHECK(repulsion.size() == 12 * count(2) * count(0) * count(1) * count(1));

        // Determinism: a repeated evaluation is bitwise equal.
        const integrals::OneElectronDerivativeBlock<Real> again =
            integrals::one_electron_derivative_block(molecule, set, 0, 1, kind);
        const std::vector<Real> repulsion_again =
            integrals::repulsion_derivative_block(set, 0, 2, 1, 1, kind);
        bool same = true;
        for (std::size_t k = 0; k < one.overlap.size(); ++k) {
            same = same && test::same_representation(one.overlap[k], again.overlap[k]) &&
                   test::same_representation(one.kinetic_energy[k], again.kinetic_energy[k]) &&
                   test::same_representation(one.nuclear_attraction[k],
                                             again.nuclear_attraction[k]);
        }
        for (std::size_t k = 0; k < repulsion.size(); ++k) {
            same = same && test::same_representation(repulsion[k], repulsion_again[k]);
        }
        MAHOQC_CHECK(same);

    }
    // Error paths.
    MAHOQC_CHECK_THROWS(integrals::one_electron_derivative_block(molecule, set, 0, 1,
                                                                 FunctionKind::both),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(integrals::one_electron_derivative_block(molecule, set, 0, 3,
                                                                 FunctionKind::cartesian),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(integrals::attraction_center_derivative_block(molecule, set, 0, 1, 2,
                                                                      FunctionKind::cartesian),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(integrals::attraction_center_derivative_block(molecule, set, 0, 1, -1,
                                                                      FunctionKind::spherical),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(integrals::repulsion_derivative_block(set, 0, 1, 2, -1,
                                                              FunctionKind::cartesian),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(integrals::repulsion_derivative_block(set, 0, 1, 2, 0, FunctionKind::both),
                        ErrorKind::internal_error);
}

// The M2 range checks with L + 1 (docs/design/gradients.md, "Range" and the
// part A clarification "Range with L+1"): one shell with l = 6 and one
// primitive of exponent xi on a hydrogen atom, the pair of the shell with
// itself. zeta = 2 xi and X_Pa = 0, so E~^{ij}_{i+j} = (2 zeta)^-(i+j). The
// M2 one-electron block forms the coefficients up to i + j = 6 + 8 = 14; the
// derivative block needs at most i + j = 15 (powers (7, 8) and (6, 9)) and
// forms and checks the rectangular table (7, 9), i + j = 16. Smallest normal
// binary32 number: 1.2e-38.
//   - xi = 100 (400^-14 = 3.7e-37, 400^-15 = 9.3e-40): the M2 block is in
//     range, a needed derivative coefficient is not;
//   - xi = 60 (240^-14 = 4.8e-34, 240^-15 = 2.0e-36, 240^-16 = 8.3e-39): every
//     needed coefficient is in range, but the formed, unneeded coefficient of
//     index 16 is not, so the block is refused (the safe direction recorded in
//     the clarification).
// In binary32 the M2 integrals are therefore computed and both derivative
// blocks are refused at "Hermite coefficient", with the message of an M2
// block; the wider types compute everything.
template <RealScalar Real>
void test_range_case(const std::string& exponent) {
    const mahoqc::system::Molecule<Real> molecule =
        test::make_test_molecule<Real>({{1, {"0", "0", "0"}}});
    basis::BasisInput input;
    input.functions = basis::FunctionKind::cartesian;
    basis::ShellInput shell;
    shell.atom = 0;
    shell.angular_momentum = 6;
    shell.exponents = {exponent};
    shell.coefficients = {"1"};
    shell.location = "basis.shells[0]";
    input.shells.push_back(shell);
    const basis::BasisSet<Real> set = basis::detail::make_basis_set(molecule, input, {});
    // The M2 one-electron block (the repulsion of this shell, L = 24, leaves
    // the range of binary32 by itself and is not used here).
    const integrals::detail::OneElectronBlock<Real> m2 =
        integrals::detail::one_electron_block(set.shells()[0], set.shells()[0], molecule);
    MAHOQC_CHECK(m2.kinetic_energy.size() == 28 * 28);
    if constexpr (scalar_traits<Real>::name == "binary32") {
        MAHOQC_CHECK_ERROR(integrals::one_electron_derivative_block(molecule, set, 0, 0,
                                                                    basis::FunctionKind::cartesian),
                           ErrorKind::numerical_failure, "basis.shells[0]",
                           "The integrals of shells 0, 0 leave the range of binary32 at Hermite "
                           "coefficient; use a wider type");
    } else {
        const integrals::OneElectronDerivativeBlock<Real> block =
            integrals::one_electron_derivative_block(molecule, set, 0, 0,
                                                     basis::FunctionKind::cartesian);
        bool finite = true;
        for (const Real& value : block.kinetic_energy) {
            finite = finite && math::is_finite(value);
        }
        MAHOQC_CHECK(finite);
    }
}

template <RealScalar Real> void test_range(std::type_identity<Real>) {
    test_range_case<Real>("100");
    test_range_case<Real>("60");
}

} // namespace

int main(int argc, char** argv) {
    std::vector<char*> rest = test::take_group_stride(argc, argv);
    if (rest.size() < 2) {
        std::cerr << "usage: " << argv[0] << " <data file> [--every <n>] [--mpfr-precision <bits>]\n";
        return 2;
    }
    data_path = rest[1];
    rest.erase(rest.begin() + 1);
    return test::run(static_cast<int>(rest.size()), rest.data(), [] {
        test::for_each_real_type([](auto type) { test_references(type); });
        test::for_each_real_type([](auto type) { test_shapes_and_errors(type); });
        test::for_each_real_type([](auto type) { test_range(type); });
    });
}
