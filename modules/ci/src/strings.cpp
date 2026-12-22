#include "mahoqc/ci/strings.hpp"

#include "mahoqc/core/error.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <string>

namespace mahoqc::ci {

namespace {

[[noreturn]] void internal(const std::string& message) {
    throw Error(ErrorKind::internal_error, "ci: " + message);
}

[[noreturn]] void unrepresentable(const std::string& what) {
    throw Error(ErrorKind::unsupported, "ci: " + what + " is not representable as a 64-bit index");
}

Index checked_add(Index x, Index y, const char* what) {
    Index sum = 0;
    if (__builtin_add_overflow(x, y, &sum)) {
        unrepresentable(what);
    }
    return sum;
}

Index checked_multiply(Index x, Index y, const char* what) {
    Index product = 0;
    if (__builtin_mul_overflow(x, y, &product)) {
        unrepresentable(what);
    }
    return product;
}

std::size_t to_size(Index value) { return static_cast<std::size_t>(value); }

void validate(const ActiveOrbitals& orbitals, Index electrons) {
    const auto count = orbitals.classes.size();
    if (orbitals.labels.size() != count) {
        internal("one label code is needed per active orbital");
    }
    const auto labels = orbitals.label_order.size();
    if (labels == 0 || (labels & (labels - 1)) != 0 || labels > (std::size_t{1} << 30)) {
        internal("the label catalogue must hold a power of two of codes");
    }
    std::vector<char> seen(labels, 0);
    for (const LabelCode code : orbitals.label_order) {
        if (code >= labels || seen[code] != 0) {
            internal("the label catalogue must be a permutation of the codes");
        }
        seen[code] = 1;
    }
    for (const LabelCode code : orbitals.labels) {
        if (code >= labels) {
            internal("an orbital label code is outside the catalogue");
        }
    }
    const auto active = std::count(orbitals.classes.begin(), orbitals.classes.end(), OrbitalClass::active);
    if (active != 0 && to_size(active) != count) {
        internal("either every orbital or none has the class active");
    }
    if (electrons < 0 || electrons > static_cast<Index>(count)) {
        internal("the electron count of a string is outside 0..orbitals");
    }
}

} // namespace

Index binomial(Index n, Index k) {
    if (n < 0) {
        internal("binomial coefficient of a negative count");
    }
    if (k < 0 || k > n) {
        return 0;
    }
    k = std::min(k, n - k);
    Index value = 1;
    // value = C(n - k + i, i) after step i; the division is exact.
    for (Index i = 1; i <= k; ++i) {
        Index factor = n - k + i;
        Index divisor = i;
        const Index common = std::gcd(value, divisor);
        value /= common;
        divisor /= common;
        factor /= divisor;
        value = checked_multiply(value, factor, "a binomial coefficient");
    }
    return value;
}

Index colexicographic_rank(std::span<const Index> occupied) {
    Index rank = 0;
    for (std::size_t j = 0; j < occupied.size(); ++j) {
        // Term C(p_j - 1, j) with one-based p_j = occupied[j - 1] + 1 and j one-based.
        rank = checked_add(rank, binomial(occupied[j], static_cast<Index>(j) + 1), "a string rank");
    }
    return rank;
}

StringSpace::StringSpace(const ActiveOrbitals& orbitals, Index electrons)
    : orbitals_(orbitals), electrons_(electrons) {
    validate(orbitals_, electrons_);
    truncated_ = !orbitals_.classes.empty() && orbitals_.classes.front() != OrbitalClass::active;
    positions_.assign(orbitals_.label_order.size(), 0);
    for (std::size_t position = 0; position < orbitals_.label_order.size(); ++position) {
        positions_[orbitals_.label_order[position]] = static_cast<Index>(position);
    }
    const Index orbital_total = orbital_count();
    const Index total = binomial(orbital_total, electrons_);
    static_cast<void>(checked_multiply(total, std::max(electrons_, Index{1}), "the string storage"));

    // Enumerate in colexicographic order, then sort stably by class key and
    // label position, which keeps the rank order inside each group.
    std::vector<Index> enumerated(to_size(total * electrons_));
    std::vector<Index> combination(to_size(electrons_));
    std::iota(combination.begin(), combination.end(), Index{0});
    std::vector<ClassKey> keys(to_size(total));
    std::vector<Index> label_positions(to_size(total));
    for (Index string = 0; string < total; ++string) {
        std::copy(combination.begin(), combination.end(), enumerated.begin() + string * electrons_);
        if (colexicographic_rank(combination) != string) {
            internal("colexicographic enumeration and rank disagree");
        }
        keys[to_size(string)] = key_of(combination);
        label_positions[to_size(string)] = positions_[label_of(combination)];
        // Colexicographic successor: raise the lowest element that can move up
        // by one and reset the elements below it.
        for (Index j = 0; j < electrons_; ++j) {
            const Index limit = (j + 1 < electrons_) ? combination[to_size(j + 1)] : orbital_total;
            if (combination[to_size(j)] + 1 < limit) {
                ++combination[to_size(j)];
                for (Index i = 0; i < j; ++i) {
                    combination[to_size(i)] = i;
                }
                break;
            }
        }
    }
    std::vector<Index> order(to_size(total));
    std::iota(order.begin(), order.end(), Index{0});
    std::stable_sort(order.begin(), order.end(), [&](Index x, Index y) {
        const auto ux = to_size(x);
        const auto uy = to_size(y);
        if (keys[ux] != keys[uy]) {
            return keys[ux] < keys[uy];
        }
        return label_positions[ux] < label_positions[uy];
    });
    occupied_.resize(enumerated.size());
    ranks_.resize(to_size(total));
    string_groups_.resize(to_size(total));
    for (Index string = 0; string < total; ++string) {
        const Index source = order[to_size(string)];
        std::copy_n(enumerated.begin() + source * electrons_, electrons_, occupied_.begin() + string * electrons_);
        ranks_[to_size(string)] = source;
        const ClassKey& key = keys[to_size(source)];
        const LabelCode label = orbitals_.label_order[to_size(label_positions[to_size(source)])];
        if (groups_.empty() || groups_.back().key != key || groups_.back().label != label) {
            groups_.push_back(StringGroup{key, label, string, 0});
        }
        ++groups_.back().size;
        string_groups_[to_size(string)] = static_cast<Index>(groups_.size()) - 1;
    }
}

std::span<const Index> StringSpace::occupied(Index string) const {
    if (string < 0 || string >= size()) {
        internal("string index out of range");
    }
    return std::span<const Index>(occupied_).subspan(to_size(string * electrons_), to_size(electrons_));
}

Index StringSpace::rank(Index string) const {
    if (string < 0 || string >= size()) {
        internal("string index out of range");
    }
    return ranks_[to_size(string)];
}

Index StringSpace::group_of(Index string) const {
    if (string < 0 || string >= size()) {
        internal("string index out of range");
    }
    return string_groups_[to_size(string)];
}

Index StringSpace::label_position(LabelCode label) const {
    if (label >= positions_.size()) {
        internal("label code outside the catalogue");
    }
    return positions_[label];
}

ClassKey StringSpace::key_of(std::span<const Index> occupied) const {
    if (!truncated_) {
        return {};
    }
    Index closed = 0;
    Index closed_occupied = 0;
    Index virtual_occupied = 0;
    for (const OrbitalClass orbital_class : orbitals_.classes) {
        closed += (orbital_class == OrbitalClass::closed) ? 1 : 0;
    }
    for (const Index orbital : occupied) {
        const OrbitalClass orbital_class = orbitals_.classes[to_size(orbital)];
        closed_occupied += (orbital_class == OrbitalClass::closed) ? 1 : 0;
        virtual_occupied += (orbital_class == OrbitalClass::virtual_orbital) ? 1 : 0;
    }
    return {closed - closed_occupied, virtual_occupied};
}

LabelCode StringSpace::label_of(std::span<const Index> occupied) const {
    LabelCode label = 0;
    for (const Index orbital : occupied) {
        label ^= orbitals_.labels[to_size(orbital)];
    }
    return label;
}

std::optional<Index> StringSpace::find_group(const ClassKey& key, LabelCode label) const {
    const Index position = label_position(label);
    const auto found = std::lower_bound(groups_.begin(), groups_.end(), std::pair{key, position},
                                        [&](const StringGroup& group, const std::pair<ClassKey, Index>& wanted) {
                                            if (group.key != wanted.first) {
                                                return group.key < wanted.first;
                                            }
                                            return positions_[group.label] < wanted.second;
                                        });
    if (found == groups_.end() || found->key != key || found->label != label) {
        return std::nullopt;
    }
    return static_cast<Index>(found - groups_.begin());
}

std::optional<Index> StringSpace::find(std::span<const Index> occupied) const {
    if (static_cast<Index>(occupied.size()) != electrons_) {
        internal("a string to find has the wrong electron count");
    }
    for (std::size_t j = 0; j < occupied.size(); ++j) {
        if (occupied[j] < 0 || occupied[j] >= orbital_count() || (j > 0 && occupied[j] <= occupied[j - 1])) {
            internal("a string to find is not an increasing list of active orbitals");
        }
    }
    const auto group = find_group(key_of(occupied), label_of(occupied));
    if (!group) {
        return std::nullopt;
    }
    const StringGroup& found = groups_[to_size(*group)];
    const Index wanted = colexicographic_rank(occupied);
    const std::vector<Index>::const_iterator first = ranks_.begin() + found.first;
    const std::vector<Index>::const_iterator last = first + found.size;
    const auto position = std::lower_bound(first, last, wanted);
    if (position == last || *position != wanted) {
        return std::nullopt;
    }
    return static_cast<Index>(position - ranks_.begin());
}

ReplacementCounts replacement_counts(const StringSpace& strings, Index covered_strings) {
    // DET-EQ-002 excludes diagonal singles. DET-EQ-105 pair creation
    // can reuse either or both of the slots freed by annihilation.
    const Index e = strings.electrons(), v = strings.orbital_count() - e;
    const auto product = [](Index a, Index b) { return checked_multiply(a, b, "the replacement count"); };
    return {product(product(covered_strings, e), v),
            product(product(covered_strings, binomial(e, 2)), binomial(v + 2, 2))};
}

ReplacementTable::ReplacementTable(const StringSpace& strings, std::span<const Index> groups)
    : strings_(&strings), covered_(strings.groups().size(), 0) {
    for (const Index group : groups) {
        if (group < 0 || group >= static_cast<Index>(covered_.size())) {
            internal("replacement table for a group that does not exist");
        }
        covered_[to_size(group)] = 1;
    }
    const Index total = strings.size();
    const Index orbitals = strings.orbital_count();
    const Index electrons = strings.electrons();
    Index covered = 0;
    for (std::size_t i = 0; i < covered_.size(); ++i) {
        if (covered_[i]) covered += strings.groups()[i].size;
    }
    const auto counts = replacement_counts(strings, covered);
    singles_.reserve(to_size(counts.singles));
    pairs_.reserve(to_size(counts.pairs));
    single_offsets_.assign(to_size(total) + 1, 0);
    pair_offsets_.assign(to_size(total) + 1, 0);
    std::vector<char> occupation(to_size(orbitals), 0);
    std::vector<Index> target(to_size(electrons));
    // Builds the target list (source minus removed plus added) in increasing order.
    const auto locate = [&](std::span<const Index> source, std::span<const Index> removed,
                            std::span<const Index> added) -> std::pair<Index, Index> {
        target.clear();
        for (const Index orbital : source) {
            if (std::find(removed.begin(), removed.end(), orbital) == removed.end()) {
                target.push_back(orbital);
            }
        }
        target.insert(target.end(), added.begin(), added.end());
        std::sort(target.begin(), target.end());
        const auto found = strings.find(target);
        if (!found) {
            internal("a replaced string is missing from the string space");
        }
        const Index group = strings.group_of(*found);
        return std::pair{group, *found - strings.groups()[to_size(group)].first};
    };
    // Number of occupied orbitals below `orbital` in the working occupation.
    const auto below = [&](Index orbital) {
        Index count = 0;
        for (Index p = 0; p < orbital; ++p) {
            count += occupation[to_size(p)];
        }
        return count;
    };
    for (Index string = 0; string < total; ++string) {
        single_offsets_[to_size(string)] = static_cast<Index>(singles_.size());
        pair_offsets_[to_size(string)] = static_cast<Index>(pairs_.size());
        if (covered_[to_size(strings.group_of(string))] == 0) {
            continue;
        }
        const auto source = strings.occupied(string);
        std::fill(occupation.begin(), occupation.end(), 0);
        for (const Index orbital : source) {
            occupation[to_size(orbital)] = 1;
        }
        // DET-EQ-002: the phase counts the occupied orbitals strictly between
        // p and q.
        for (const Index annihilated : source) {
            for (Index created = 0; created < orbitals; ++created) {
                if (occupation[to_size(created)] != 0) {
                    continue;
                }
                const Index low = std::min(created, annihilated);
                const Index high = std::max(created, annihilated);
                Index between = 0;
                for (Index p = low + 1; p < high; ++p) {
                    between += occupation[to_size(p)];
                }
                const Index removed[] = {annihilated};
                const Index added[] = {created};
                const auto [group, index] = locate(source, removed, added);
                singles_.push_back({group, index, created, annihilated, (between % 2 == 0) ? 1 : -1});
            }
        }
        // The last line of DET-EQ-105: a+_p a+_r a_s a_q applied right to
        // left, each operator with the phase of DET-EQ-101 inside the string.
        for (std::size_t first = 0; first < source.size(); ++first) {
            for (std::size_t second = first + 1; second < source.size(); ++second) {
                const Index q = source[first];
                const Index s = source[second];
                for (Index p = 0; p < orbitals; ++p) {
                    for (Index r = p + 1; r < orbitals; ++r) {
                        const bool p_free = occupation[to_size(p)] == 0 || p == q || p == s;
                        const bool r_free = occupation[to_size(r)] == 0 || r == q || r == s;
                        if (!p_free || !r_free) {
                            continue;
                        }
                        Index phase = below(q);
                        occupation[to_size(q)] = 0;
                        phase += below(s);
                        occupation[to_size(s)] = 0;
                        phase += below(r);
                        occupation[to_size(r)] = 1;
                        phase += below(p);
                        occupation[to_size(p)] = 1;
                        // Restore the source occupation.
                        occupation[to_size(p)] = 0;
                        occupation[to_size(r)] = 0;
                        occupation[to_size(q)] = 1;
                        occupation[to_size(s)] = 1;
                        const Index removed[] = {q, s};
                        const Index added[] = {p, r};
                        const auto [group, index] = locate(source, removed, added);
                        pairs_.push_back({group, index, p, r, q, s, (phase % 2 == 0) ? 1 : -1});
                    }
                }
            }
        }
    }
    if (singles_.size() != to_size(counts.singles) || pairs_.size() != to_size(counts.pairs)) {
        internal("replacement storage count disagrees with enumeration");
    }
    single_offsets_[to_size(total)] = static_cast<Index>(singles_.size());
    pair_offsets_[to_size(total)] = static_cast<Index>(pairs_.size());
}

bool ReplacementTable::covers_group(Index group) const {
    if (group < 0 || group >= static_cast<Index>(covered_.size())) {
        internal("group index out of range");
    }
    return covered_[to_size(group)] != 0;
}

std::span<const SingleReplacement> ReplacementTable::singles(Index string) const {
    if (!covers_group(strings_->group_of(string))) {
        internal("the replacement table does not cover this string");
    }
    const std::size_t first = to_size(single_offsets_[to_size(string)]);
    const std::size_t last = to_size(single_offsets_[to_size(string) + 1]);
    return std::span<const SingleReplacement>(singles_).subspan(first, last - first);
}

std::span<const PairReplacement> ReplacementTable::pairs(Index string) const {
    if (!covers_group(strings_->group_of(string))) {
        internal("the replacement table does not cover this string");
    }
    const std::size_t first = to_size(pair_offsets_[to_size(string)]);
    const std::size_t last = to_size(pair_offsets_[to_size(string) + 1]);
    return std::span<const PairReplacement>(pairs_).subspan(first, last - first);
}

} // namespace mahoqc::ci
