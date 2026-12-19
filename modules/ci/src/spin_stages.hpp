#ifndef MAHOQC_CI_SRC_SPIN_STAGES_HPP
#define MAHOQC_CI_SRC_SPIN_STAGES_HPP

// Private to the ci module and its tests: the order of the factors of the
// spin projector (SPN-EQ-003, SPN-EQ-105 of docs/formulation/ci/ci.md and
// docs/derivations/ci/ci.md).

#include "mahoqc/core/index.hpp"

#include <vector>

namespace mahoqc::ci::detail {

// The values 2S' of the factors (S^2 - S'(S' + 1)) / (S(S + 1) - S'(S' + 1))
// that project_spin applies, in order: first S' > S in decreasing S', from the
// largest number of open shells down, then S' < S in increasing S', from
// |M_S| up. `lowest` is 2|M_S|, `highest` the largest number of open shells
// of the space and `twice_spin` is 2S >= 2|M_S| of the same parity. When 2S
// exceeds `highest` the second part runs up to 2S and includes spins outside
// the space; the projector is then zero.
inline std::vector<Index> projector_stages(Index lowest, Index highest, Index twice_spin) {
    std::vector<Index> stages;
    for (Index other = highest; other > twice_spin; other -= 2) {
        stages.push_back(other);
    }
    for (Index other = lowest; other < twice_spin; other += 2) {
        stages.push_back(other);
    }
    return stages;
}

} // namespace mahoqc::ci::detail

#endif
