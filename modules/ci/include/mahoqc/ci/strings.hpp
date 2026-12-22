#ifndef MAHOQC_CI_STRINGS_HPP
#define MAHOQC_CI_STRINGS_HPP

// Spin strings of the active orbitals, their groups and ranks, and the string
// replacement tables. See docs/design/ci.md, "Data types and API", and
// DET-EQ-001, DET-EQ-002 and DET-EQ-105 of docs/formulation/ci/ci.md and
// docs/derivations/ci/ci.md.

#include "mahoqc/core/index.hpp"

#include <compare>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace mahoqc::ci {

// Class of an active orbital in the reference determinant (CI-EQ-004). CASCI
// and full CI use `active` for every orbital; CIS and CISD use the other three.
enum class OrbitalClass : unsigned char { active, closed, open, virtual_orbital };

// The exclusive-or code b(Gamma) of an Abelian label (docs/design/ci.md,
// "Labels"): the code of a product of labels is the exclusive or of the codes.
using LabelCode = std::uint32_t;

// The part of the orbital partition that the strings need, in active order:
// the class and the label code of every active orbital, and the codes of all
// labels of the blocking group in catalogue order (a permutation of
// 0, ..., 2^g - 1). With symmetry disabled, every code is 0 and the catalogue
// is {0}.
struct ActiveOrbitals {
    std::vector<OrbitalClass> classes;
    std::vector<LabelCode> labels;
    std::vector<LabelCode> label_order;

    friend bool operator==(const ActiveOrbitals&, const ActiveOrbitals&) = default;
};

// The class key of a string: its closed-class holes and virtual-class
// electrons for truncated models, and (0, 0) otherwise. Keys are ordered
// lexicographically.
struct ClassKey {
    Index closed_holes = 0;
    Index virtual_electrons = 0;

    friend std::strong_ordering operator<=>(const ClassKey&, const ClassKey&) = default;
};

// The strings of one class key and label: global string indices
// first, ..., first + size - 1, in increasing rank.
struct StringGroup {
    ClassKey key;
    LabelCode label = 0;
    Index first = 0;
    Index size = 0;
};

// The binomial coefficient C(n, k), zero for k < 0 or k > n. An Error of kind
// unsupported when the value is not representable in Index.
Index binomial(Index n, Index k);

// The colexicographic rank sum_j C(p_j - 1, j) of the occupied orbitals
// p_1 < p_2 < ... (one-based in the formula; `occupied` holds the zero-based
// orbital numbers p_j - 1 in increasing order). An Error of kind unsupported
// when a term or the sum is not representable.
Index colexicographic_rank(std::span<const Index> occupied);

// Every string of `electrons` electrons in the active orbitals, grouped by
// class key and label. Groups are ordered by class key, then by the catalogue
// position of the label; inside a group strings are ordered by rank.
class StringSpace {
  public:
    StringSpace(const ActiveOrbitals& orbitals, Index electrons);

    const ActiveOrbitals& orbitals() const noexcept { return orbitals_; }
    Index orbital_count() const noexcept { return static_cast<Index>(orbitals_.classes.size()); }
    Index electrons() const noexcept { return electrons_; }
    // Whether the classes are closed, open and virtual (CIS and CISD).
    bool truncated() const noexcept { return truncated_; }
    // The number of strings, C(orbital_count, electrons).
    Index size() const noexcept { return static_cast<Index>(ranks_.size()); }
    const std::vector<StringGroup>& groups() const noexcept { return groups_; }

    // The zero-based occupied orbitals of a string, in increasing order.
    std::span<const Index> occupied(Index string) const;
    Index rank(Index string) const;
    Index group_of(Index string) const;
    // The catalogue position of a label code.
    Index label_position(LabelCode label) const;

    ClassKey key_of(std::span<const Index> occupied) const;
    LabelCode label_of(std::span<const Index> occupied) const;
    std::optional<Index> find_group(const ClassKey& key, LabelCode label) const;
    // The global index of the string with these zero-based occupied orbitals
    // in increasing order, found by binary search of its rank in its group.
    std::optional<Index> find(std::span<const Index> occupied) const;

  private:
    ActiveOrbitals orbitals_;
    Index electrons_ = 0;
    bool truncated_ = false;
    std::vector<Index> positions_;
    std::vector<Index> occupied_;
    std::vector<Index> ranks_;
    std::vector<Index> string_groups_;
    std::vector<StringGroup> groups_;
};

// E_pq |source> = sign |target> for p = created not in the source string and
// q = annihilated in it, p != q (DET-EQ-002). The target is given by its group
// and its index inside the group.
struct SingleReplacement {
    Index target_group = 0;
    Index target_index = 0;
    Index created = 0;
    Index annihilated = 0;
    int sign = 1;
};

// a+_p a+_r a_s a_q |source> = sign |target> with p < r created and q < s
// annihilated, the operator of the last line of DET-EQ-105. It includes the
// cases where {p, r} and {q, s} share orbitals.
struct PairReplacement {
    Index target_group = 0;
    Index target_index = 0;
    Index created_first = 0;
    Index created_second = 0;
    Index annihilated_first = 0;
    Index annihilated_second = 0;
    int sign = 1;
};

// The single and same-spin pair replacements of every string of the given
// groups. Entries of a string are in a fixed order: singles by annihilated,
// then created orbital; pairs by the annihilated pair, then the created pair,
// each pair in lexicographic order. The string space must outlive the table.
struct ReplacementCounts {
    Index singles, pairs;
};
ReplacementCounts replacement_counts(const StringSpace& strings, Index covered_strings);

class ReplacementTable {
  public:
    ReplacementTable(const StringSpace& strings, std::span<const Index> groups);

    const StringSpace& strings() const noexcept { return *strings_; }
    bool covers_group(Index group) const;
    std::span<const SingleReplacement> singles(Index string) const;
    std::span<const PairReplacement> pairs(Index string) const;

  private:
    const StringSpace* strings_;
    std::vector<char> covered_;
    std::vector<Index> single_offsets_;
    std::vector<Index> pair_offsets_;
    std::vector<SingleReplacement> singles_;
    std::vector<PairReplacement> pairs_;
};

} // namespace mahoqc::ci

#endif
