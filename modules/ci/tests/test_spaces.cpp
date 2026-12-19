// Typed checks of M7 part A: strings, ranks, groups, blocks, replacement
// signs, the spin operator and the spin projector (docs/verification/ci.md,
// "Implementation acceptance"). With --dump the program writes the spaces of
// tests/cases.hpp as JSON for the independent verifier
// tools/reference/ci-oracle.py, which checks them without production code.

#include "cases.hpp"
#include "spin_stages.hpp"

#include "mahoqc/ci/spin.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using namespace mahoqc;
using namespace mahoqc::ci;
using mahoqc::ci::testing::Case;

void require(bool ok, const std::string& message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

std::size_t to_size(Index value) { return static_cast<std::size_t>(value); }

Index magnitude(Index value) { return value < 0 ? -value : value; }

template <typename Action> void refuses(ErrorKind kind, const std::string& location, Action action) {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == kind, "wrong error kind: " + std::string(error.what()));
        require(error.location() == location, "wrong error location: " + error.location());
        return;
    }
    throw std::runtime_error("missing refusal at " + location);
}

// The strings and tables of one case, owned together.
struct Built {
    StringSpace alpha;
    StringSpace beta;
    CiSpace space;
    ReplacementTable alpha_table;
    ReplacementTable beta_table;

    explicit Built(const Case& c)
        : alpha(c.orbitals, c.alpha_electrons), beta(c.orbitals, c.beta_electrons),
          space(alpha, beta, c.model, c.twice_spin, c.target), alpha_table(alpha, space.alpha_groups()),
          beta_table(beta, space.beta_groups()) {}

    Replacements replacements() const { return {alpha_table, beta_table}; }
};

// The spins present in a space, as 2S'.
std::vector<Index> spins_present(const CiSpace& space) {
    std::vector<Index> spins;
    for (Index t = magnitude(space.twice_projection()); t <= space.max_open_shells(); t += 2) {
        spins.push_back(t);
    }
    return spins;
}

// --- Independent signs on full determinants (DET-EQ-101) ----------------

// Applies creation (true) and annihilation (false) operators right to left to
// a determinant given as a bit pattern of spin orbitals, alpha before beta.
// Returns 0 when the result vanishes.
int apply_operators(std::uint64_t& bits, const std::vector<std::pair<bool, Index>>& operators) {
    int sign = 1;
    for (auto it = operators.rbegin(); it != operators.rend(); ++it) {
        const std::uint64_t bit = std::uint64_t{1} << it->second;
        if (((bits & bit) != 0) == it->first) {
            return 0;
        }
        if (__builtin_popcountll(bits & (bit - 1)) % 2 != 0) {
            sign = -sign;
        }
        bits ^= bit;
    }
    return sign;
}

std::uint64_t pattern(std::span<const Index> occupied, Index shift) {
    std::uint64_t bits = 0;
    for (const Index orbital : occupied) {
        bits |= std::uint64_t{1} << (orbital + shift);
    }
    return bits;
}

// Checks the strings, ranks and groups of a string space.
void check_strings(const StringSpace& strings) {
    const Index total = strings.size();
    require(total == binomial(strings.orbital_count(), strings.electrons()), "string count");
    std::vector<char> seen(to_size(total), 0);
    Index expected_first = 0;
    for (std::size_t g = 0; g < strings.groups().size(); ++g) {
        const StringGroup& group = strings.groups()[g];
        require(group.first == expected_first && group.size > 0, "group layout");
        expected_first += group.size;
        if (g > 0) {
            const StringGroup& previous = strings.groups()[g - 1];
            require(previous.key < group.key ||
                        (previous.key == group.key &&
                         strings.label_position(previous.label) < strings.label_position(group.label)),
                    "group order");
        }
        for (Index s = group.first; s < group.first + group.size; ++s) {
            const auto occupied = strings.occupied(s);
            require(strings.key_of(occupied) == group.key && strings.label_of(occupied) == group.label,
                    "group key or label");
            require(colexicographic_rank(occupied) == strings.rank(s), "rank");
            require(s == group.first || strings.rank(s - 1) < strings.rank(s), "rank order in a group");
            require(strings.rank(s) >= 0 && strings.rank(s) < total, "rank range");
            seen[to_size(strings.rank(s))] = 1;
            require(strings.find(occupied) == s && strings.group_of(s) == static_cast<Index>(g), "find");
        }
    }
    require(expected_first == total && std::all_of(seen.begin(), seen.end(), [](char x) { return x != 0; }),
            "ranks are not a permutation");
}

// Checks every replacement of a table against operator products on full
// determinants; `other` is the occupation of the other spin.
void check_table(const ReplacementTable& table, bool beta, std::span<const Index> other) {
    const StringSpace& strings = table.strings();
    const Index n = strings.orbital_count();
    const Index shift = beta ? n : 0;
    const Index other_shift = beta ? 0 : n;
    for (std::size_t g = 0; g < strings.groups().size(); ++g) {
        if (!table.covers_group(static_cast<Index>(g))) {
            continue;
        }
        const StringGroup& group = strings.groups()[g];
        for (Index s = group.first; s < group.first + group.size; ++s) {
            const auto occupied = strings.occupied(s);
            const std::uint64_t base = pattern(occupied, shift) | pattern(other, other_shift);
            const Index e = strings.electrons();
            require(static_cast<Index>(table.singles(s).size()) == e * (n - e), "single count");
            for (const SingleReplacement& entry : table.singles(s)) {
                std::uint64_t bits = base;
                const int sign = apply_operators(bits, {{true, entry.created + shift}, {false, entry.annihilated + shift}});
                const Index target = strings.groups()[to_size(entry.target_group)].first + entry.target_index;
                require(sign != 0 && sign == entry.sign, "single replacement sign");
                require(bits == (pattern(strings.occupied(target), shift) | pattern(other, other_shift)),
                        "single replacement target");
            }
            require(static_cast<Index>(table.pairs(s).size()) == binomial(e, 2) * binomial(n - e + 2, 2), "pair count");
            for (const PairReplacement& entry : table.pairs(s)) {
                std::uint64_t bits = base;
                const int sign = apply_operators(bits, {{true, entry.created_first + shift},
                                                        {true, entry.created_second + shift},
                                                        {false, entry.annihilated_second + shift},
                                                        {false, entry.annihilated_first + shift}});
                const Index target = strings.groups()[to_size(entry.target_group)].first + entry.target_index;
                require(sign != 0 && sign == entry.sign, "pair replacement sign");
                require(bits == (pattern(strings.occupied(target), shift) | pattern(other, other_shift)),
                        "pair replacement target");
            }
        }
    }
}

// --- Typed checks of the spin operator and projector --------------------

template <RealScalar Real> Real from(Index n) { return math::from_integer<Real>(n); }

template <RealScalar Real> linalg::Matrix<Real> spin_matrix(const Built& built) {
    const Index n = built.space.dimension();
    linalg::Matrix<Real> matrix(n, n);
    linalg::Vector<Real> unit(n);
    for (Index j = 0; j < n; ++j) {
        unit(j) = from<Real>(1);
        apply_spin_squared<Real>(built.space, built.replacements(), unit.view(), matrix.view().column(j));
        unit(j) = from<Real>(0);
    }
    return matrix;
}

template <RealScalar Real> void check_spin(const Case& c, const Built& built) {
    const CiSpace& space = built.space;
    const Index n = space.dimension();
    const Real e = scalar_traits<Real>::epsilon();
    const auto spins = spins_present(space);
    const linalg::Matrix<Real> s2 = spin_matrix<Real>(built);
    // The matrix elements are quarter integers: exact symmetry and exact
    // agreement of 4 S^2 with integers.
    Real norm = from<Real>(0);
    Index widest = 0;
    for (Index i = 0; i < n; ++i) {
        Real row = from<Real>(0);
        Index nonzero = 0;
        for (Index j = 0; j < n; ++j) {
            require(s2(i, j) == s2(j, i), c.name + ": S^2 is not exactly symmetric");
            const Real four = from<Real>(4) * s2(i, j);
            require(four == math::floor(four), c.name + ": 4 S^2 element is not an integer");
            row += math::abs(s2(i, j));
            nonzero += (s2(i, j) != from<Real>(0)) ? 1 : 0;
        }
        norm = math::max(norm, row);
        widest = std::max(widest, nonzero);
    }
    // Eigenvalue multiplicities against SPN-EQ-002. A backward-stable
    // symmetric eigensolver errs by a modest multiple of e ||S^2||; adjacent
    // values t(t+2)/4 differ by at least 2, so 16 n e ||S^2||_inf << 1 assigns
    // each eigenvalue to one spin.
    Index assigned = 0;
    if (n > 0) {
        linalg::Matrix<Real> work = s2.clone();
        linalg::Vector<Real> values(n);
        linalg::symmetric_eigen(work.view(), values.view());
        const Real tolerance = from<Real>(16 * n) * e * math::max(norm, from<Real>(1));
        require(tolerance < from<Real>(1) / from<Real>(4), c.name + ": eigenvalue tolerance too wide");
        for (const Index t : spins) {
            const Real value = from<Real>(t * (t + 2)) / from<Real>(4);
            Index found = 0;
            for (Index k = 0; k < n; ++k) {
                found += (math::abs<Real>(values(k) - value) <= tolerance) ? 1 : 0;
            }
            require(found == count_states(space, t).spin_states, c.name + ": S^2 multiplicity differs from SPN-EQ-002");
            assigned += found;
        }
    }
    require(assigned == n, c.name + ": eigenvalues outside the spins present");
    Index total_states = 0;
    for (const Index t : spins) {
        // Each spin-S' state has one component in the space at this M_S.
        total_states += count_states(space, t).spin_states;
    }
    require(total_states == n, c.name + ": spin counts do not add up to the dimension");

    // The projector of every spin present.
    for (const Index t : spins) {
        const Index rank = count_states(space, t).spin_states;
        linalg::Matrix<Real> projector(n, n);
        for (Index j = 0; j < n; ++j) {
            projector(j, j) = from<Real>(1);
            project_spin<Real>(space, built.replacements(), t, projector.view().column(j));
        }
        // Forward-error bound of the staged product (SPN-EQ-105): a stage
        // with factor (S^2 - v)/d multiplies the propagated error by at most
        // g = (||S^2||_inf + v)/|d| and adds the rounding of a sum of `widest`
        // terms, at most (widest + 2) e g times the current magnitude; with
        // K stages the error of a column of a unit vector is below
        // K (widest + 2) e prod g. The factor 8 covers the products formed in
        // the checks below.
        Real growth = from<Real>(1);
        Index stages = 0;
        const Real target = from<Real>(t * (t + 2)) / from<Real>(4);
        for (const Index other : spins) {
            if (other == t) {
                continue;
            }
            const Real value = from<Real>(other * (other + 2)) / from<Real>(4);
            growth *= (norm + value) / math::abs<Real>(target - value);
            ++stages;
        }
        const Real tolerance = from<Real>(8 * std::max(stages, Index{1}) * (widest + 2)) * e * growth;
        Real trace = from<Real>(0);
        for (Index i = 0; i < n; ++i) {
            trace += projector(i, i);
            for (Index j = 0; j < n; ++j) {
                require(math::abs<Real>(projector(i, j) - projector(j, i)) <= from<Real>(2) * tolerance,
                        c.name + ": projector not symmetric");
                Real square = from<Real>(0);
                Real image = from<Real>(0);
                for (Index k = 0; k < n; ++k) {
                    square += projector(i, k) * projector(k, j);
                    image += s2(i, k) * projector(k, j);
                }
                require(math::abs<Real>(square - projector(i, j)) <= from<Real>(2 * n + 2) * tolerance,
                        c.name + ": projector not idempotent");
                require(math::abs<Real>(image - target * projector(i, j)) <= (norm + target) * tolerance,
                        c.name + ": projector range is not of spin S");
            }
        }
        require(math::abs<Real>(trace - from<Real>(rank)) <= from<Real>(n + 1) * tolerance,
                c.name + ": projector trace differs from SPN-EQ-002");

        // A contaminated vector is purified: project a vector with every
        // component nonzero, normalize, and check SPN-EQ-004.
        if (rank > 0) {
            linalg::Vector<Real> x(n);
            for (Index i = 0; i < n; ++i) {
                x(i) = from<Real>(1 + (7 * i) % 5) / from<Real>(3);
            }
            project_spin<Real>(space, built.replacements(), t, x.view());
            Real length = from<Real>(0);
            for (Index i = 0; i < n; ++i) {
                length += x(i) * x(i);
            }
            if (length > from<Real>(1) / from<Real>(16)) {
                length = math::sqrt(length);
                for (Index i = 0; i < n; ++i) {
                    x(i) /= length;
                }
                const Real s = spin_expectation<Real>(space, built.replacements(), x.view());
                const Real allowance = from<Real>(4 * (n + 1)) * tolerance * (norm + target);
                require(accepts_spin(s, t, allowance), c.name + ": projected vector has the wrong spin");
                require(math::abs<Real>(assigned_spin(s) - from<Real>(t) / from<Real>(2)) <= allowance,
                        c.name + ": assigned spin");
                if (t + 2 <= space.max_open_shells()) {
                    require(!accepts_spin(s, t + 2, allowance), c.name + ": spin acceptance not selective");
                }
            }
        }
    }
}

// --- Space content checks --------------------------------------------------

// CI-EQ-110: the ROHF sector L = 1 at M_S = S_ref has
// nC k + k nV + 2 nC nV + nC nV k + nC nV k (k - 1) determinants (symmetry off).
void check_rohf_sector_counts() {
    using enum OrbitalClass;
    for (Index closed_count = 0; closed_count <= 3; ++closed_count) {
        for (Index open_count = 0; open_count <= 3; ++open_count) {
            for (Index virtual_count = 0; virtual_count <= 3; ++virtual_count) {
                std::vector<OrbitalClass> classes(to_size(closed_count), closed);
                classes.insert(classes.end(), to_size(open_count), open);
                classes.insert(classes.end(), to_size(virtual_count), virtual_orbital);
                const ActiveOrbitals orbitals{classes, std::vector<LabelCode>(classes.size(), 0), {0}};
                const StringSpace alpha(orbitals, closed_count + open_count);
                const StringSpace beta(orbitals, closed_count);
                const CiSpace cis(alpha, beta, Model::cis, open_count, 0);
                const Index c = closed_count;
                const Index k = open_count;
                const Index v = virtual_count;
                const Index expected = c * k + k * v + 2 * c * v + c * v * k + c * v * k * (k - 1);
                require(cis.dimension() == expected,
                        "CI-EQ-110 count for (" + std::to_string(c) + "," + std::to_string(k) + "," +
                            std::to_string(v) + ")");
                if (k == 0) {
                    // RHF: CIS is the rank-one space and CISD the rank-two space.
                    const CiSpace cisd(alpha, beta, Model::cisd, 0, 0);
                    const Index doubles = c * v * c * v + 2 * binomial(c, 2) * binomial(v, 2);
                    require(cisd.dimension() == 1 + 2 * c * v + doubles, "RHF CISD dimension");
                    require(count_states(cis, 0).spin_states == c * v, "RHF CIS singlet count");
                    const CiSpace triplet(alpha, beta, Model::cis, 2, 0);
                    require(count_states(triplet, 2).spin_states == c * v, "RHF CIS triplet count");
                    require(triplet.dimension() == expected + 1, "RHF CIS L <= 1 for S != 0");
                }
            }
        }
    }
}

// The factor order of SPN-EQ-105, written out by hand for (2|M_S|, largest
// number of open shells, 2S): upper factors in decreasing 2S' from the largest
// open-shell count, then lower factors in increasing 2S' from 2|M_S|.
void check_projector_stages() {
    struct Expected {
        Index lowest;
        Index highest;
        Index twice_spin;
        std::vector<Index> stages;
    };
    const std::vector<Expected> expected{
        {0, 4, 0, {4, 2}},       // M_S = S, S at the minimum, even electrons
        {1, 5, 1, {5, 3}},       // M_S = S, S at the minimum, odd electrons
        {2, 6, 2, {6, 4}},       // M_S = S > 0
        {0, 6, 2, {6, 4, 0}},    // M_S < S, even
        {1, 5, 3, {5, 1}},       // M_S < S, odd
        {1, 7, 3, {7, 5, 1}},    // M_S < S, two upper factors
        {0, 8, 4, {8, 6, 0, 2}}, // two factors on each side
        {0, 4, 4, {0, 2}},       // S at the maximum, even
        {1, 5, 5, {1, 3}},       // S at the maximum, odd
        {2, 2, 2, {}},           // a single spin
        {0, 2, 4, {0, 2}},       // 2S above the largest open-shell count, even
        {1, 1, 3, {1}},          // 2S above the largest open-shell count, odd
    };
    for (const Expected& e : expected) {
        require(ci::detail::projector_stages(e.lowest, e.highest, e.twice_spin) == e.stages,
                "SPN-EQ-105 stage order for (" + std::to_string(e.lowest) + "," + std::to_string(e.highest) + "," +
                    std::to_string(e.twice_spin) + ")");
    }
}

// S^2 maps the sector L = 0 of rohf2-cis-singlet (block `block`, four
// determinants) into itself (SPN-EQ-102). On it, 4 S^2 is an integer matrix,
// exact in binary64; (S^2)^2 = 2 S^2 shows the eigenvalues are 0 and 2, and
// trace S^2 / 2 counts the triplet components.
template <RealScalar Real> void check_sector_spin(const Built& built, const Block& block) {
    const CiSpace& space = built.space;
    const Index n = space.dimension();
    linalg::Matrix<Real> s2(4, 4);
    linalg::Vector<Real> unit(n);
    linalg::Vector<Real> image(n);
    for (Index j = 0; j < 4; ++j) {
        unit(block.offset + j) = from<Real>(1);
        apply_spin_squared<Real>(space, built.replacements(), unit.view(), image.view());
        unit(block.offset + j) = from<Real>(0);
        for (Index i = 0; i < n; ++i) {
            const bool inside = i >= block.offset && i < block.offset + 4;
            require(inside || image(i) == from<Real>(0), "rohf2-cis-singlet: S^2 leaves the L = 0 sector");
            if (inside) {
                s2(i - block.offset, j) = image(i);
            }
        }
    }
    Real trace = from<Real>(0);
    for (Index i = 0; i < 4; ++i) {
        trace += s2(i, i);
        for (Index j = 0; j < 4; ++j) {
            Real square = from<Real>(0);
            for (Index k = 0; k < 4; ++k) {
                square += s2(i, k) * s2(k, j);
            }
            require(square == from<Real>(2) * s2(i, j),
                    "rohf2-cis-singlet: S^2 on L = 0 has eigenvalues other than 0 and 2");
        }
    }
    require(trace == from<Real>(2), "rohf2-cis-singlet: L = 0 holds one triplet component and three singlets");
}

// CI-EQ-004 level sets, and the sector L = 0 of a two-open-shell ROHF
// reference at 2M_S = 0 (CI-EQ-109): four determinants, three singlets and one
// triplet component.
void check_cis_rule() {
    using V = std::vector<Index>;
    // ROHF with 2S_ref = 2: S below, at and above S_ref.
    require(admitted_levels(Model::cis, 0, 2) == V{0, 1}, "CIS levels for S < S_ref");
    require(admitted_levels(Model::cis, 2, 2) == V{1}, "CIS levels for S = S_ref");
    require(admitted_levels(Model::cis, 4, 2) == V{0, 1}, "CIS levels for S > S_ref");
    require(admitted_levels(Model::cisd, 0, 2) == V{0, 1, 2}, "CISD levels for S < S_ref");
    require(admitted_levels(Model::cisd, 2, 2) == V{0, 1, 2}, "CISD levels for S = S_ref");
    require(admitted_levels(Model::cisd, 4, 2) == V{0, 1, 2}, "CISD levels for S > S_ref");
    // RHF (2S_ref = 0).
    require(admitted_levels(Model::cis, 0, 0) == V{1}, "RHF CIS singlet levels");
    require(admitted_levels(Model::cis, 2, 0) == V{0, 1}, "RHF CIS triplet levels");
    require(admitted_levels(Model::cisd, 0, 0) == V{0, 1, 2}, "RHF CISD singlet levels");
    require(admitted_levels(Model::cisd, 2, 0) == V{0, 1, 2}, "RHF CISD triplet levels");

    const auto cases = testing::cases();
    const auto found = std::find_if(cases.begin(), cases.end(), [](const Case& c) { return c.name == "rohf2-cis-singlet"; });
    require(found != cases.end(), "case rohf2-cis-singlet");
    const Built built(*found);
    const CiSpace& space = built.space;
    require(space.reference_twice_spin() == 2 && space.levels() == V{0, 1}, "rohf2-cis-singlet levels");
    // The L = 0 block: no closed hole and no virtual electron in either string.
    std::optional<Index> sector;
    for (std::size_t b = 0; b < space.blocks().size(); ++b) {
        const Block& block = space.blocks()[b];
        const StringGroup& a = built.alpha.groups()[to_size(block.alpha_group)];
        const StringGroup& e = built.beta.groups()[to_size(block.beta_group)];
        if (a.key.closed_holes + e.key.closed_holes == 0 && a.key.virtual_electrons + e.key.virtual_electrons == 0) {
            require(!sector, "rohf2-cis-singlet: more than one L = 0 block");
            sector = static_cast<Index>(b);
        }
    }
    require(sector.has_value(), "rohf2-cis-singlet: no L = 0 block");
    const Block& block = space.blocks()[to_size(*sector)];
    require(block.rows == 2 && block.columns == 2, "rohf2-cis-singlet: the L = 0 sector has four determinants");
    // Closed orbital 0 doubly occupied; the open orbitals 1 and 2 hold one
    // electron of each spin: {1}{1}, {2}{2} (doubly occupied in turn) and
    // {1}{2}, {2}{1} (the two open-shell determinants).
    const std::vector<V> strings{{0, 1}, {0, 2}};
    for (Index r = 0; r < 2; ++r) {
        const std::span<const Index> a =
            built.alpha.occupied(built.alpha.groups()[to_size(block.alpha_group)].first + r);
        const std::span<const Index> e = built.beta.occupied(built.beta.groups()[to_size(block.beta_group)].first + r);
        require(V(a.begin(), a.end()) == strings[to_size(r)] && V(e.begin(), e.end()) == strings[to_size(r)],
                "rohf2-cis-singlet: L = 0 strings");
    }
    check_sector_spin<Binary64>(built, block);
    // The same sector as a two-orbital space with one electron of each spin:
    // count_states gives d_0 = 3 and d_1 = 1 (CI-EQ-109 with k = 2).
    const ActiveOrbitals open_pair{{OrbitalClass::active, OrbitalClass::active}, {0, 0}, {0}};
    const StringSpace one(open_pair, 1);
    const CiSpace pair(one, one, Model::fci, 0, 0);
    require(pair.dimension() == 4 && count_states(pair, 0).spin_states == 3 && count_states(pair, 2).spin_states == 1,
            "CI-EQ-109: k = 2 at M_S = 0 gives three singlets and one triplet component");
}

void check_refusals() {
    const ActiveOrbitals active{std::vector<OrbitalClass>(4, OrbitalClass::active), {0, 0, 0, 0}, {0}};
    const StringSpace two(active, 2);
    const StringSpace one(active, 1);
    // |M_S| > S and S - M_S not integral.
    refuses(ErrorKind::invalid_input, "ci.twice_ms", [&] { CiSpace(two, two, Model::fci, 1, 0); });
    refuses(ErrorKind::invalid_input, "ci.twice_ms", [&] { CiSpace(two, one, Model::fci, 2, 0); });
    refuses(ErrorKind::invalid_input, "ci.twice_ms", [&] { CiSpace(one, two, Model::fci, 0, 0); });
    // A truncated model needs classes.
    refuses(ErrorKind::internal_error, "", [&] { CiSpace(two, two, Model::cisd, 0, 0); });
    // Strings beyond the 64-bit index range are unsupported.
    const ActiveOrbitals wide{std::vector<OrbitalClass>(80, OrbitalClass::active), std::vector<LabelCode>(80, 0), {0}};
    refuses(ErrorKind::unsupported, "", [] { static_cast<void>(binomial(80, 40)); });
    refuses(ErrorKind::unsupported, "", [&] { StringSpace(wide, 40); });
    require(binomial(66, 33) == 7219428434016265740, "largest binomial of this kind in range");
    refuses(ErrorKind::unsupported, "", [] { static_cast<void>(binomial(68, 34)); });
    // Malformed orbital data.
    refuses(ErrorKind::internal_error, "", [] {
        StringSpace(ActiveOrbitals{{OrbitalClass::active}, {0}, {0, 1, 2}}, 1);
    });
    refuses(ErrorKind::internal_error, "", [] {
        StringSpace(ActiveOrbitals{{OrbitalClass::active, OrbitalClass::closed}, {0, 0}, {0}}, 1);
    });
    // A projector request with an impossible spin.
    const CiSpace space(two, two, Model::fci, 0, 0);
    const ReplacementTable table(two, space.alpha_groups());
    linalg::Vector<Binary64> vector(space.dimension());
    refuses(ErrorKind::invalid_input, "ci.twice_ms",
            [&] { project_spin<Binary64>(space, {table, table}, 1, vector.view()); });
}

template <RealScalar Real> void run_typed() {
    for (const Case& c : testing::cases()) {
        const Built built(c);
        check_spin<Real>(c, built);
    }
    // An unnormalized expectation is refused only through assigned_spin.
    bool refused = false;
    try {
        static_cast<void>(assigned_spin<Real>(-from<Real>(1)));
    } catch (const Error& error) {
        refused = error.kind() == ErrorKind::numerical_failure;
    }
    require(refused, "assigned_spin of a negative expectation");
    std::cout << scalar_traits<Real>::name << ": spin checks passed\n";
}

void run_integer() {
    for (const Case& c : testing::cases()) {
        const Built built(c);
        check_strings(built.alpha);
        check_strings(built.beta);
        const std::span<const Index> beta_other = built.alpha.occupied(built.alpha.size() - 1);
        const std::span<const Index> alpha_other = built.beta.occupied(built.beta.size() - 1);
        check_table(built.alpha_table, false, alpha_other);
        check_table(built.beta_table, true, beta_other);
        // Block layout.
        Index offset = 0;
        for (std::size_t b = 0; b < built.space.blocks().size(); ++b) {
            const Block& block = built.space.blocks()[b];
            require(block.offset == offset, c.name + ": block offset");
            require((built.alpha.groups()[to_size(block.alpha_group)].label ^
                     built.beta.groups()[to_size(block.beta_group)].label) == c.target,
                    c.name + ": block label");
            require(built.space.block_of(block.alpha_group, block.beta_group) == static_cast<Index>(b),
                    c.name + ": block lookup");
            if (b > 0) {
                const Block& previous = built.space.blocks()[b - 1];
                require(previous.alpha_group < block.alpha_group ||
                            (previous.alpha_group == block.alpha_group && previous.beta_group < block.beta_group),
                        c.name + ": block order");
            }
            offset += block.rows * block.columns;
        }
        require(offset == built.space.dimension(), c.name + ": dimension");
    }
    check_rohf_sector_counts();
    check_projector_stages();
    check_cis_rule();
    check_refusals();
    std::cout << "integer checks passed\n";
}

// --- Dump for the independent verifier --------------------------------------

std::string model_name(Model model) {
    switch (model) {
    case Model::cis:
        return "cis";
    case Model::cisd:
        return "cisd";
    case Model::casci:
        return "casci";
    case Model::fci:
        return "fci";
    }
    return "";
}

std::string class_name(OrbitalClass orbital_class) {
    switch (orbital_class) {
    case OrbitalClass::active:
        return "active";
    case OrbitalClass::closed:
        return "closed";
    case OrbitalClass::open:
        return "open";
    case OrbitalClass::virtual_orbital:
        return "virtual";
    }
    return "";
}

template <typename T> std::string list(const std::vector<T>& values) {
    std::string text = "[";
    for (std::size_t i = 0; i < values.size(); ++i) {
        text += (i ? "," : "") + std::to_string(values[i]);
    }
    return text + "]";
}

std::string list(std::span<const Index> values) { return list(std::vector<Index>(values.begin(), values.end())); }

std::string strings_json(const StringSpace& strings, const ReplacementTable& table) {
    std::string text = "{\"electrons\":" + std::to_string(strings.electrons()) + ",\"groups\":[";
    for (std::size_t g = 0; g < strings.groups().size(); ++g) {
        const StringGroup& group = strings.groups()[g];
        text += std::string(g ? "," : "") + "{\"closed_holes\":" + std::to_string(group.key.closed_holes) +
                ",\"virtual_electrons\":" + std::to_string(group.key.virtual_electrons) +
                ",\"label\":" + std::to_string(group.label) + ",\"strings\":[";
        for (Index s = group.first; s < group.first + group.size; ++s) {
            text += std::string(s > group.first ? "," : "") + "{\"occupied\":" + list(strings.occupied(s)) +
                    ",\"rank\":" + std::to_string(strings.rank(s));
            if (table.covers_group(static_cast<Index>(g))) {
                text += ",\"singles\":[";
                bool first = true;
                for (const SingleReplacement& entry : table.singles(s)) {
                    text += std::string(first ? "" : ",") +
                            list(std::vector<Index>{entry.target_group, entry.target_index, entry.created,
                                                    entry.annihilated, entry.sign});
                    first = false;
                }
                text += "],\"pairs\":[";
                first = true;
                for (const PairReplacement& entry : table.pairs(s)) {
                    text += std::string(first ? "" : ",") +
                            list(std::vector<Index>{entry.target_group, entry.target_index, entry.created_first,
                                                    entry.created_second, entry.annihilated_first,
                                                    entry.annihilated_second, entry.sign});
                    first = false;
                }
                text += "]";
            }
            text += "}";
        }
        text += "]}";
    }
    return text + "]}";
}

void dump() {
    std::cout << "{\"cases\":[";
    bool first_case = true;
    for (const Case& c : testing::cases()) {
        const Built built(c);
        const CiSpace& space = built.space;
        const Index n = space.dimension();
        std::string text = std::string(first_case ? "" : ",") + "{\"name\":\"" + c.name + "\",\"model\":\"" +
                           model_name(c.model) + "\",\"twice_spin\":" + std::to_string(c.twice_spin) +
                           ",\"target\":" + std::to_string(c.target) + ",\"classes\":[";
        for (std::size_t p = 0; p < c.orbitals.classes.size(); ++p) {
            text += std::string(p ? "," : "") + "\"" + class_name(c.orbitals.classes[p]) + "\"";
        }
        text += "],\"labels\":" + list(c.orbitals.labels) + ",\"label_order\":" + list(c.orbitals.label_order) +
                ",\"levels\":" + list(space.levels()) + ",\"alpha\":" + strings_json(built.alpha, built.alpha_table) +
                ",\"beta\":" + strings_json(built.beta, built.beta_table) + ",\"blocks\":[";
        for (std::size_t b = 0; b < space.blocks().size(); ++b) {
            const Block& block = space.blocks()[b];
            text += std::string(b ? "," : "") +
                    list(std::vector<Index>{block.alpha_group, block.beta_group, block.offset, block.rows,
                                            block.columns});
        }
        text += "],\"counts\":{";
        bool first_count = true;
        for (const Index t : spins_present(space)) {
            const SpaceCounts counts = count_states(space, t);
            text += std::string(first_count ? "" : ",") + "\"" + std::to_string(t) + "\":" +
                    list(std::vector<Index>{counts.determinants, counts.configurations, counts.spin_states});
            first_count = false;
        }
        // 4 S^2 is an integer matrix, exact in binary64.
        const linalg::Matrix<Binary64> s2 = spin_matrix<Binary64>(built);
        text += "},\"spin_squared_times_four\":[";
        for (Index i = 0; i < n; ++i) {
            std::vector<Index> row;
            for (Index j = 0; j < n; ++j) {
                row.push_back(static_cast<Index>(4 * s2(i, j)));
            }
            text += std::string(i ? "," : "") + list(row);
        }
        text += "],\"projectors\":{";
        bool first_projector = true;
        for (const Index t : spins_present(space)) {
            text += std::string(first_projector ? "" : ",") + "\"" + std::to_string(t) + "\":[";
            first_projector = false;
            linalg::Vector<Binary64> column(n);
            for (Index j = 0; j < n; ++j) {
                for (Index i = 0; i < n; ++i) {
                    column(i) = (i == j) ? 1 : 0;
                }
                project_spin<Binary64>(space, built.replacements(), t, column.view());
                text += std::string(j ? "," : "") + "[";
                for (Index i = 0; i < n; ++i) {
                    char buffer[40];
                    std::snprintf(buffer, sizeof buffer, "%.17g", column(i));
                    text += std::string(i ? "," : "") + buffer;
                }
                text += "]";
            }
            text += "]";
        }
        text += "}}";
        std::cout << text;
        first_case = false;
    }
    std::cout << "]}\n";
}

} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context();
        if (argc == 2 && std::string_view(argv[1]) == "--dump") {
            dump();
            return 0;
        }
        // Without arguments: the integer checks and the hardware types; with
        // `mpfr`: only the MPFR typed pass, registered as its own test.
        if (argc == 2 && std::string_view(argv[1]) == "mpfr") {
#if defined(MAHOQC_ENABLE_MPFR)
            run_typed<MultiPrecision>();
            return 0;
#else
            std::cerr << "test_ci_spaces: MPFR is not enabled in this build\n";
            return 1;
#endif
        }
        require(argc == 1, "usage: test_ci_spaces [--dump | mpfr]");
        run_integer();
        run_typed<Binary32>();
        run_typed<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        run_typed<Binary128>();
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
