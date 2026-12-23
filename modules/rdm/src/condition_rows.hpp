#ifndef MAHOQC_RDM_SRC_CONDITION_ROWS_HPP
#define MAHOQC_RDM_SRC_CONDITION_ROWS_HPP

#include "mahoqc/rdm/conditions.hpp"

#include <array>
#include <vector>

namespace mahoqc::rdm::detail {

// The spin orbitals of a row operator; unused places are zero.
using ConditionRow = std::array<Index, 3>;

// The rows of one block in the order of the matrix.
std::vector<ConditionRow> condition_rows(const ConditionBlock& block,
                                         std::span<const LabelCode> labels);

} // namespace mahoqc::rdm::detail

#endif
