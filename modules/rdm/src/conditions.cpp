#include "condition_rows.hpp"
#include "sizes.hpp"

#include <compare>
#include <map>

namespace mahoqc::rdm {

namespace {

// Net removed electrons per spin and the label of a row operator.
struct RowClass {
    Index alpha = 0;
    Index beta = 0;
    LabelCode label = 0;
    friend std::strong_ordering operator<=>(const RowClass&, const RowClass&) = default;
};

class RowClassifier {
  public:
    explicit RowClassifier(std::span<const LabelCode> labels)
        : labels_(labels), orbitals_(static_cast<Index>(labels.size())) {}

    // Adds an annihilated (count 1) or created (count -1) spin orbital.
    void add(RowClass& row, Index spin_orbital, Index count) const {
        const bool alpha = spin_orbital < orbitals_;
        (alpha ? row.alpha : row.beta) += count;
        row.label ^=
            labels_[static_cast<std::size_t>(alpha ? spin_orbital : spin_orbital - orbitals_)];
    }

  private:
    std::span<const LabelCode> labels_;
    Index orbitals_;
};

// Calls visit(row, class, is_border) for every row operator of a condition:
//   p  a_Q a_P           q  a_P^+ a_Q^+       (P < Q)
//   g  a_P^+ a_Q         t1 a_R a_Q a_P       (P < Q < R)
//   t2 a_P^+ a_R a_Q (Q < R), and for t2_prime then a_S.
template <typename Visitor>
void for_each_row(Condition condition, std::span<const LabelCode> labels, Visitor visit) {
    const RowClassifier classifier(labels);
    const Index count = detail::product(2, static_cast<Index>(labels.size()));
    const bool pair = condition == Condition::p || condition == Condition::q;
    if (pair || condition == Condition::g) {
        const Index first_count = condition == Condition::p ? 1 : -1;
        const Index second_count = condition == Condition::q ? -1 : 1;
        for (Index p = 0; p < count; ++p) {
            for (Index q = pair ? p + 1 : 0; q < count; ++q) {
                RowClass row;
                classifier.add(row, p, first_count);
                classifier.add(row, q, second_count);
                visit(detail::ConditionRow{p, q, 0}, row, false);
            }
        }
        return;
    }
    const bool t1 = condition == Condition::t1;
    for (Index p = 0; p < count; ++p) {
        for (Index q = t1 ? p + 1 : 0; q < count; ++q) {
            for (Index r = q + 1; r < count; ++r) {
                RowClass row;
                classifier.add(row, p, t1 ? 1 : -1);
                classifier.add(row, q, 1);
                classifier.add(row, r, 1);
                visit(detail::ConditionRow{p, q, r}, row, false);
            }
        }
    }
    if (condition == Condition::t2_prime) {
        for (Index s = 0; s < count; ++s) {
            RowClass row;
            classifier.add(row, s, 1);
            visit(detail::ConditionRow{s, 0, 0}, row, true);
        }
    }
}

} // namespace

std::vector<ConditionBlock> condition_blocks(Condition condition,
                                             std::span<const LabelCode> labels) {
    std::map<RowClass, ConditionBlock> blocks;
    for_each_row(condition, labels,
                 [&](const detail::ConditionRow&, const RowClass& row, bool border) {
                     ConditionBlock& block = blocks[row];
                     // No density matrix bounds these counts.
                     block.dimension = detail::sum(block.dimension, 1);
                     block.border = detail::sum(block.border, border ? 1 : 0);
                 });
    std::vector<ConditionBlock> result;
    for (auto& [row, block] : blocks) {
        block.condition = condition;
        block.removed_alpha = row.alpha;
        block.removed_beta = row.beta;
        block.label = row.label;
        result.push_back(block);
    }
    return result;
}

std::vector<detail::ConditionRow> detail::condition_rows(const ConditionBlock& block,
                                                         std::span<const LabelCode> labels) {
    const RowClass wanted{block.removed_alpha, block.removed_beta, block.label};
    std::vector<ConditionRow> rows;
    Index border_rows = 0;
    for_each_row(block.condition, labels,
                 [&](const ConditionRow& row, const RowClass& row_class, bool border) {
                     if (row_class == wanted) {
                         rows.push_back(row);
                         border_rows = sum(border_rows, border ? 1 : 0);
                     }
                 });
    require(static_cast<Index>(rows.size()) == block.dimension && border_rows == block.border,
            "a condition block does not belong to these orbital labels");
    return rows;
}

} // namespace mahoqc::rdm
