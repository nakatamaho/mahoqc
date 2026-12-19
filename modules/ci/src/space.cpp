#include "mahoqc/ci/space.hpp"

#include "mahoqc/core/error.hpp"

#include <algorithm>
#include <string>

namespace mahoqc::ci {

namespace {

[[noreturn]] void internal(const std::string& message) {
    throw Error(ErrorKind::internal_error, "ci: " + message);
}

Index checked_add(Index x, Index y, const char* what) {
    Index sum = 0;
    if (__builtin_add_overflow(x, y, &sum)) {
        throw Error(ErrorKind::unsupported, std::string("ci: ") + what + " is not representable as a 64-bit index");
    }
    return sum;
}

Index checked_multiply(Index x, Index y, const char* what) {
    Index product = 0;
    if (__builtin_mul_overflow(x, y, &product)) {
        throw Error(ErrorKind::unsupported, std::string("ci: ") + what + " is not representable as a 64-bit index");
    }
    return product;
}

std::size_t to_size(Index value) { return static_cast<std::size_t>(value); }

Index magnitude(Index value) { return value < 0 ? -value : value; }

// Visits every determinant of the space with its alpha and beta occupied lists.
template <typename Visitor> void for_each_determinant(const CiSpace& space, Visitor visit) {
    for (const Block& block : space.blocks()) {
        const StringGroup& alpha = space.alpha().groups()[to_size(block.alpha_group)];
        const StringGroup& beta = space.beta().groups()[to_size(block.beta_group)];
        for (Index column = 0; column < block.columns; ++column) {
            const std::span<const Index> beta_occupied = space.beta().occupied(beta.first + column);
            for (Index row = 0; row < block.rows; ++row) {
                visit(space.alpha().occupied(alpha.first + row), beta_occupied);
            }
        }
    }
}

// The singly occupied orbitals (in increasing order) and the number of them
// that hold an alpha electron.
void open_shells(std::span<const Index> alpha, std::span<const Index> beta, std::vector<Index>& open,
                 std::vector<char>& is_alpha) {
    open.clear();
    is_alpha.clear();
    std::size_t a = 0;
    std::size_t b = 0;
    while (a < alpha.size() || b < beta.size()) {
        if (b == beta.size() || (a < alpha.size() && alpha[a] < beta[b])) {
            open.push_back(alpha[a++]);
            is_alpha.push_back(1);
        } else if (a == alpha.size() || beta[b] < alpha[a]) {
            open.push_back(beta[b++]);
            is_alpha.push_back(0);
        } else {
            ++a;
            ++b;
        }
    }
}

} // namespace

std::vector<Index> admitted_levels(Model model, Index twice_spin, Index reference_twice_spin) {
    switch (model) {
    case Model::cis:
        // CI-EQ-004: the reference multiplet is the only spin-S_ref state of
        // the sector L = 0 (CI-EQ-109), so it is excluded only for S = S_ref.
        if (twice_spin == reference_twice_spin) {
            return {1};
        }
        return {0, 1};
    case Model::cisd:
        return {0, 1, 2};
    case Model::casci:
    case Model::fci:
        return {};
    }
    internal("unknown model");
}

CiSpace::CiSpace(const StringSpace& alpha, const StringSpace& beta, Model model, Index twice_spin, LabelCode target)
    : alpha_(&alpha), beta_(&beta), model_(model), twice_spin_(twice_spin), target_(target) {
    if (alpha.orbitals() != beta.orbitals()) {
        internal("the alpha and beta strings must use the same active orbitals");
    }
    const bool truncated = model == Model::cis || model == Model::cisd;
    if (truncated != alpha.truncated() && alpha.orbital_count() > 0) {
        internal("CIS and CISD need closed, open and virtual classes; CASCI and full CI the class active");
    }
    if (target >= alpha.orbitals().label_order.size()) {
        internal("target label code outside the catalogue");
    }
    // CI-EQ-001: |M_S| <= S and S - M_S integral.
    const Index projection = twice_projection();
    if (twice_spin < magnitude(projection) || (twice_spin - projection) % 2 != 0) {
        throw Error(ErrorKind::invalid_input,
                    "ci: the spin projection 2M_S = " + std::to_string(projection) +
                        " is not allowed for the total spin 2S = " + std::to_string(twice_spin),
                    "ci.twice_ms");
    }
    if (truncated) {
        Index closed = 0;
        Index open = 0;
        for (const OrbitalClass orbital_class : alpha.orbitals().classes) {
            closed += (orbital_class == OrbitalClass::closed) ? 1 : 0;
            open += (orbital_class == OrbitalClass::open) ? 1 : 0;
        }
        if (alpha.electrons() + beta.electrons() != 2 * closed + open) {
            internal("the electron count differs from that of the reference determinant");
        }
        reference_twice_spin_ = open;
    }
    levels_ = admitted_levels(model, twice_spin, reference_twice_spin_);

    const auto& alpha_groups = alpha.groups();
    const auto& beta_groups = beta.groups();
    block_lookup_.assign(to_size(checked_multiply(static_cast<Index>(alpha_groups.size()),
                                                  static_cast<Index>(beta_groups.size()), "the block table")),
                         -1);
    for (std::size_t a = 0; a < alpha_groups.size(); ++a) {
        for (std::size_t b = 0; b < beta_groups.size(); ++b) {
            if ((alpha_groups[a].label ^ beta_groups[b].label) != target) {
                continue;
            }
            if (truncated) {
                // CI-EQ-103: L = max(h_c, n_v) from the sums of the string keys.
                const Index holes = alpha_groups[a].key.closed_holes + beta_groups[b].key.closed_holes;
                const Index electrons = alpha_groups[a].key.virtual_electrons + beta_groups[b].key.virtual_electrons;
                const Index level = std::max(holes, electrons);
                if (std::find(levels_.begin(), levels_.end(), level) == levels_.end()) {
                    continue;
                }
            }
            const Index size = checked_multiply(alpha_groups[a].size, beta_groups[b].size, "a block dimension");
            block_lookup_[a * beta_groups.size() + b] = static_cast<Index>(blocks_.size());
            blocks_.push_back({static_cast<Index>(a), static_cast<Index>(b), dimension_, alpha_groups[a].size,
                               beta_groups[b].size});
            dimension_ = checked_add(dimension_, size, "the determinant count");
        }
    }
    std::vector<Index> open;
    std::vector<char> is_alpha;
    for_each_determinant(*this, [&](std::span<const Index> alpha_occupied, std::span<const Index> beta_occupied) {
        open_shells(alpha_occupied, beta_occupied, open, is_alpha);
        max_open_shells_ = std::max(max_open_shells_, static_cast<Index>(open.size()));
    });
}

std::optional<Index> CiSpace::block_of(Index alpha_group, Index beta_group) const {
    const auto alpha_count = static_cast<Index>(alpha_->groups().size());
    const auto beta_count = static_cast<Index>(beta_->groups().size());
    if (alpha_group < 0 || alpha_group >= alpha_count || beta_group < 0 || beta_group >= beta_count) {
        internal("group index out of range");
    }
    const Index block = block_lookup_[to_size(alpha_group * beta_count + beta_group)];
    if (block < 0) {
        return std::nullopt;
    }
    return block;
}

std::vector<Index> CiSpace::alpha_groups() const {
    std::vector<Index> groups;
    for (const Block& block : blocks_) {
        groups.push_back(block.alpha_group);
    }
    std::sort(groups.begin(), groups.end());
    groups.erase(std::unique(groups.begin(), groups.end()), groups.end());
    return groups;
}

std::vector<Index> CiSpace::beta_groups() const {
    std::vector<Index> groups;
    for (const Block& block : blocks_) {
        groups.push_back(block.beta_group);
    }
    std::sort(groups.begin(), groups.end());
    groups.erase(std::unique(groups.begin(), groups.end()), groups.end());
    return groups;
}

Index multiplet_count(Index open_shells, Index twice_spin) {
    // SPN-EQ-103: f(k, S) = C(k, k/2 - S) - C(k, k/2 - S - 1).
    const Index twice_lower = open_shells - twice_spin;
    if (open_shells < 0 || twice_spin < 0 || twice_lower < 0 || twice_lower % 2 != 0) {
        return 0;
    }
    const Index lower = twice_lower / 2;
    return binomial(open_shells, lower) - binomial(open_shells, lower - 1);
}

SpaceCounts count_states(const CiSpace& space, Index twice_spin) {
    // SPN-EQ-002, summed over the configurations of the space. A configuration
    // is counted once, at its determinant whose alpha open-shell electrons
    // occupy the lowest singly occupied orbitals; that determinant lies in the
    // space because every space is spin complete.
    SpaceCounts counts;
    counts.determinants = space.dimension();
    const Index projection = space.twice_projection();
    const bool allowed = twice_spin >= magnitude(projection) && (twice_spin - projection) % 2 == 0;
    std::vector<Index> open;
    std::vector<char> is_alpha;
    for_each_determinant(space, [&](std::span<const Index> alpha, std::span<const Index> beta) {
        open_shells(alpha, beta, open, is_alpha);
        const auto alpha_open = std::count(is_alpha.begin(), is_alpha.end(), char{1});
        if (!std::all_of(is_alpha.begin(), is_alpha.begin() + alpha_open, [](char x) { return x != 0; })) {
            return;
        }
        ++counts.configurations;
        if (allowed) {
            counts.spin_states =
                checked_add(counts.spin_states, multiplet_count(static_cast<Index>(open.size()), twice_spin),
                            "a spin-state count");
        }
    });
    return counts;
}

} // namespace mahoqc::ci
