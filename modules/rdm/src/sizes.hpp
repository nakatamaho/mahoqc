#ifndef MAHOQC_RDM_SRC_SIZES_HPP
#define MAHOQC_RDM_SRC_SIZES_HPP

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/rdm/packed.hpp"

#include <array>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace mahoqc::rdm::detail {

inline void require(bool condition, const char* message) {
    if (!condition) {
        throw Error(ErrorKind::internal_error, std::string("rdm: ") + message);
    }
}

inline void require_order(Index order) {
    require(order >= 1 && order <= maximum_order, "the order is outside [1, 4]");
}

inline void require_electrons(Index orbitals, Electrons electrons) {
    require(orbitals >= 0, "the number of orbitals is negative");
    require(electrons.alpha >= 0 && electrons.alpha <= orbitals && electrons.beta >= 0 &&
                electrons.beta <= orbitals,
            "an electron count is outside [0, orbitals]");
}

[[noreturn]] inline void size_overflow() {
    throw Error(ErrorKind::unsupported,
                "rdm: a size of a density matrix exceeds the range of Index");
}

// Checked product and sum of non-negative values.
inline Index product(Index first, Index second) {
    if (first != 0 && second > std::numeric_limits<Index>::max() / first) {
        size_overflow();
    }
    return first * second;
}

inline Index sum(Index first, Index second) {
    if (second > std::numeric_limits<Index>::max() - first) {
        size_overflow();
    }
    return first + second;
}

using Tuple = std::array<Index, static_cast<std::size_t>(maximum_order)>;

// All increasing tuples of `size` orbitals in the order of tuple_position,
// built from that order's definition: the largest member is compared first.
inline std::vector<Tuple> increasing_tuples(Index orbitals, Index size) {
    std::vector<Tuple> tuples;
    if (size == 0) {
        tuples.push_back(Tuple{});
        return tuples;
    }
    tuples.reserve(static_cast<std::size_t>(binomial(orbitals, size)));
    for (Index largest = size - 1; largest < orbitals; ++largest) {
        for (Tuple tuple : increasing_tuples(largest, size - 1)) {
            tuple[static_cast<std::size_t>(size - 1)] = largest;
            tuples.push_back(tuple);
        }
    }
    return tuples;
}

} // namespace mahoqc::rdm::detail

#endif
