#ifndef MAHOQC_CI_SPACE_HPP
#define MAHOQC_CI_SPACE_HPP

// The determinant space of one model, spin and label: its admitted blocks and
// the coefficient layout. See docs/design/ci.md, "Data types and API", and
// CI-EQ-004, DET-EQ-005 and SPN-EQ-002 of docs/formulation/ci/ci.md.

#include "mahoqc/ci/strings.hpp"

#include <optional>
#include <vector>

namespace mahoqc::ci {

enum class Model { cis, cisd, casci, fci };

// The excitation levels L admitted by CI-EQ-004 for a truncated model, in
// increasing order: {1} for CIS with 2S equal to the reference value 2S_ref,
// {0, 1} for CIS otherwise, {0, 1, 2} for CISD. Empty for CASCI and full CI,
// which admit every pair of strings.
std::vector<Index> admitted_levels(Model model, Index twice_spin, Index reference_twice_spin);

// A dense column-major array of coefficients with the strings of the alpha
// group as rows and those of the beta group as columns, starting at `offset`
// in the coefficient vector.
struct Block {
    Index alpha_group = 0;
    Index beta_group = 0;
    Index offset = 0;
    Index rows = 0;
    Index columns = 0;
};

// The admitted blocks of one label (DET-EQ-005) for a model of CI-EQ-004 and a
// requested total spin 2S. Blocks are ordered by alpha group, then beta group,
// which fixes the coefficient order of every vector. The projection is
// 2M_S = N_alpha - N_beta of the two string spaces, which must share their
// orbitals and outlive the space.
class CiSpace {
  public:
    CiSpace(const StringSpace& alpha, const StringSpace& beta, Model model, Index twice_spin, LabelCode target);

    const StringSpace& alpha() const noexcept { return *alpha_; }
    const StringSpace& beta() const noexcept { return *beta_; }
    Model model() const noexcept { return model_; }
    Index twice_spin() const noexcept { return twice_spin_; }
    Index twice_projection() const noexcept { return alpha_->electrons() - beta_->electrons(); }
    LabelCode target() const noexcept { return target_; }
    // 2S_ref: the number of open orbitals for CIS and CISD, zero otherwise.
    Index reference_twice_spin() const noexcept { return reference_twice_spin_; }
    const std::vector<Index>& levels() const noexcept { return levels_; }

    const std::vector<Block>& blocks() const noexcept { return blocks_; }
    Index dimension() const noexcept { return dimension_; }
    std::optional<Index> block_of(Index alpha_group, Index beta_group) const;
    // The groups of each spin that occur in a block, in increasing order.
    std::vector<Index> alpha_groups() const;
    std::vector<Index> beta_groups() const;
    // The largest number of singly occupied orbitals of a determinant, which
    // fixes the spins present (SPN-EQ-003).
    Index max_open_shells() const noexcept { return max_open_shells_; }

  private:
    const StringSpace* alpha_;
    const StringSpace* beta_;
    Model model_;
    Index twice_spin_;
    LabelCode target_;
    Index reference_twice_spin_ = 0;
    std::vector<Index> levels_;
    std::vector<Block> blocks_;
    std::vector<Index> block_lookup_;
    Index dimension_ = 0;
    Index max_open_shells_ = 0;
};

// The counts of a space for a total spin 2S: determinants, configurations
// (spatial occupation lists) and the number d_S of spin-S states of
// SPN-EQ-002. d_S is zero when |M_S| > S or S - M_S is not an integer.
struct SpaceCounts {
    Index determinants = 0;
    Index configurations = 0;
    Index spin_states = 0;
};

SpaceCounts count_states(const CiSpace& space, Index twice_spin);

// f(k, S) of SPN-EQ-103: the number of spin-S multiplets of k singly occupied
// orbitals; zero when k/2 - S is not a nonnegative integer.
Index multiplet_count(Index open_shells, Index twice_spin);

} // namespace mahoqc::ci

#endif
