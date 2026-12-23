#include "mahoqc/rdm/memory.hpp"

#include "condition_rows.hpp"
#include "sizes.hpp"

#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/rdm/derived.hpp"

#include <algorithm>
#include <map>
#include <type_traits>
#include <utility>

namespace mahoqc::rdm {

namespace {

using detail::product;
using detail::sum;

// The number of tuples of each label.
using Counts = std::map<LabelCode, Index>;

// The pairs of a member of each set.
Counts operator*(const Counts& first, const Counts& second) {
    Counts result;
    for (const auto& [a, count_a] : first) {
        for (const auto& [b, count_b] : second) {
            Index& entry = result[a ^ b];
            entry = sum(entry, product(count_a, count_b));
        }
    }
    return result;
}

Counts operator+(Counts first, const Counts& second) {
    for (const auto& [label, count] : second) {
        first[label] = sum(first[label], count);
    }
    return first;
}

} // namespace

std::vector<ConditionBlock> detail::counted_condition_blocks(Condition condition,
                                                             std::span<const LabelCode> labels) {
    // Increasing tuples of one, two and three orbitals of one spin.
    Counts one, two, three;
    for (const LabelCode label : labels) {
        for (auto [longer, shorter] : {std::pair{&three, &two}, std::pair{&two, &one}}) {
            for (const auto& [rest, count] : *shorter) {
                Index& entry = (*longer)[rest ^ label];
                entry = sum(entry, count);
            }
        }
        ++one[label];
    }
    struct Net {
        Index alpha, beta;
        Counts rows;
        bool border = false;
    };
    std::vector<Net> nets;
    // Both spins the same way: (a, b) and (b, a).
    const auto both = [&](Index alpha, Index beta, const Counts& rows, bool border = false) {
        nets.push_back({alpha, beta, rows, border});
        nets.push_back({beta, alpha, rows, border});
    };
    switch (condition) {
    case Condition::p:
    case Condition::q: {
        const Index sign = condition == Condition::p ? 1 : -1;
        both(2 * sign, 0, two);
        nets.push_back({sign, sign, one * one});
        break;
    }
    case Condition::g:
        both(1, -1, one * one);
        nets.push_back({0, 0, one * one + one * one});
        break;
    case Condition::t1:
        both(3, 0, three);
        both(2, 1, two * one);
        break;
    case Condition::t2:
    case Condition::t2_prime:
        // a_P^+ with a pair of the other spin, or with one that contains its spin.
        both(-1, 2, one * two);
        both(1, 0, one * two + one * (one * one), condition == Condition::t2_prime);
        break;
    }
    std::ranges::sort(nets, {}, [](const Net& net) { return std::pair{net.alpha, net.beta}; });
    std::vector<ConditionBlock> blocks;
    for (const Net& net : nets) {
        const Counts rows = net.border ? net.rows + one : net.rows;
        for (const auto& [label, count] : rows) {
            Index border = 0;
            if (const auto found = one.find(label); net.border && found != one.end()) {
                border = found->second;
            }
            blocks.push_back({condition, net.alpha, net.beta, label, count, border});
        }
    }
    return blocks;
}

template <RealScalar Scalar> Index scalar_bytes() {
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::is_same_v<Scalar, MultiPrecision>) {
        const Index limbs = 1 + (scalar_traits<Scalar>::precision() - 1) / GMP_NUMB_BITS;
        return sum(sizeof(Scalar), product(limbs + 1, sizeof(mp_limb_t)));
    }
#endif
    return sizeof(Scalar);
}

template <RealScalar Scalar>
EigenvalueCharge eigenvalue_charge(std::span<const LabelCode> labels, Index max_order,
                                   bool three_index) {
    detail::require(max_order >= 1 && max_order <= maximum_order,
                    "the highest order of a density matrix is outside [1, 4]");
    detail::require(!three_index || max_order >= 2, "T1, T2 and T2' need the order 2");
    const Index scalar = scalar_bytes<Scalar>();
    const auto square = [&](Index d) { return product(product(d, d), scalar); };
    // Eigenvalues, the query and the workspace of symmetric_eigen. The query refuses
    // an order whose square is beyond Index as an internal error, so the bytes of
    // the matrix are always computed first, in a statement of their own.
    const auto solver = [&](Index d) {
        return product(sum(sum(d, 1), linalg::symmetric_eigen_workspace<Scalar>(d)), scalar);
    };
    EigenvalueCharge charge;
    std::map<LabelCode, Index> counts;
    for (const LabelCode label : labels) {
        ++counts[label];
    }
    // The labels in two lists of codes, and a list of entries that grows.
    const Index lists = product(std::ssize(labels), sizeof(LabelCode));
    charge.natural_orbitals =
        product(std::ssize(counts), 3 * Index{sizeof(NaturalOrbitals<Scalar>)});
    for (const auto& [label, m] : counts) {
        const Index matrix = square(m);
        // The orbital numbers grow element by element, too.
        charge.natural_orbitals =
            sum(charge.natural_orbitals,
                sum(product(m, 3 * sizeof(Index)), sum(matrix, product(m, scalar))));
        charge.natural_step = std::max(charge.natural_step, sum(lists, sum(matrix, solver(m))));
    }
    if (max_order == 1) {
        return charge;
    }
    const auto add = [&](Condition condition) {
        const auto blocks = detail::counted_condition_blocks(condition, labels);
        // The list of the blocks and its ordered map, with four words in each node.
        const Index list =
            product(std::ssize(blocks), Index{4 * sizeof(ConditionBlock) + 7 * sizeof(Index)});
        for (const ConditionBlock& block : blocks) {
            const Index d = block.dimension, inner = d - block.border;
            const Index matrix = square(d);
            // The row list grows; it is released before the eigenvalues.
            const Index rows = product(d, 3 * sizeof(detail::ConditionRow));
            Index step = std::max(rows, solver(d));
            if (block.border > 0) {
                const Index copy = square(inner);
                step = std::max(step, sum(copy, solver(inner)));
            }
            charge.condition_step = std::max(charge.condition_step, sum(list, sum(matrix, step)));
        }
    };
    for (const Condition condition : {Condition::p, Condition::q, Condition::g}) {
        add(condition);
    }
    if (three_index) {
        add(Condition::t1);
        add(Condition::t2_prime); // It contains T2.
    }
    return charge;
}

#define MAHOQC_RDM_MEMORY(R)                                                                       \
    template Index scalar_bytes<R>();                                                              \
    template EigenvalueCharge eigenvalue_charge<R>(std::span<const LabelCode>, Index, bool)
MAHOQC_RDM_MEMORY(std::type_identity_t<Binary32>);
MAHOQC_RDM_MEMORY(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_RDM_MEMORY(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_RDM_MEMORY(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_RDM_MEMORY

} // namespace mahoqc::rdm
