#include "mahoqc/rdm/packed.hpp"

#include "sizes.hpp"

#include <algorithm>
#include <numeric>
#include <string>

namespace mahoqc::rdm {

Index binomial(Index n, Index k) {
    detail::require(n >= 0 && k >= 0, "a binomial coefficient has a negative argument");
    if (k > n) {
        return 0;
    }
    const Index factors = std::min(k, n - k);
    Index value = 1;
    for (Index i = 1; i <= factors; ++i) {
        // value * (n - factors + i) / i is an integer. Dividing first keeps
        // every intermediate value at most the result.
        const Index common = std::gcd(value, i);
        value = detail::product(value / common, (n - factors + i) / (i / common));
    }
    return value;
}

Index triangle_length(Index dimension) {
    detail::require(dimension >= 0, "a triangle has a negative dimension");
    const Index next = detail::sum(dimension, 1);
    return dimension % 2 == 0 ? detail::product(dimension / 2, next)
                              : detail::product(dimension, next / 2);
}

Index tuple_position(std::span<const Index> increasing) {
    Index position = 0;
    Index previous = -1;
    Index place = 0;
    for (const Index orbital : increasing) {
        detail::require(orbital > previous, "the orbitals of a canonical tuple do not increase");
        previous = orbital;
        position = detail::sum(position, binomial(orbital, ++place));
    }
    return position;
}

Index canonical_position(Index orbitals, std::span<const Index> alpha,
                         std::span<const Index> beta) {
    detail::require((alpha.empty() || alpha.back() < orbitals) &&
                        (beta.empty() || beta.back() < orbitals),
                    "an orbital of a canonical tuple is out of range");
    const Index alpha_tuples = binomial(orbitals, static_cast<Index>(alpha.size()));
    return detail::sum(tuple_position(alpha), detail::product(alpha_tuples, tuple_position(beta)));
}

Index block_dimension(Index orbitals, Index order, Index k_alpha) {
    detail::require_order(order);
    detail::require(k_alpha >= 0 && k_alpha <= order, "k_alpha is outside [0, order]");
    return detail::product(binomial(orbitals, k_alpha), binomial(orbitals, order - k_alpha));
}

Index block_offset(Index orbitals, Index order, Index k_alpha) {
    detail::require_order(order);
    detail::require(orbitals >= 0, "the number of orbitals is negative");
    detail::require(k_alpha >= 0 && k_alpha <= order + 1, "k_alpha is outside [0, order + 1]");
    Index offset = 0;
    for (Index m = 0; m < k_alpha; ++m) {
        offset = detail::sum(offset, triangle_length(block_dimension(orbitals, order, m)));
    }
    return offset;
}

Index density_length(Index orbitals, Index order) {
    detail::require_order(order); // before order + 1 is formed
    return block_offset(orbitals, order, order + 1);
}

Index packed_position(Index orbitals, Index order, Index k_alpha, Index row, Index column) {
    detail::require(row >= 0 && row <= column && column < block_dimension(orbitals, order, k_alpha),
                    "a packed row or column is outside the upper triangle");
    return detail::sum(block_offset(orbitals, order, k_alpha),
                       detail::sum(row, triangle_length(column)));
}

Index transition_length(Index orbitals) {
    detail::require(orbitals >= 0, "the number of orbitals is negative");
    return detail::product(2, detail::product(orbitals, orbitals));
}

Index spin_sum_length(Index orbitals, Index order) {
    detail::require(orbitals >= 0, "the number of orbitals is negative");
    detail::require(order == 1 || order == 2, "a spin-summed matrix has order 1 or 2");
    const Index square = detail::product(orbitals, orbitals);
    return order == 1 ? square : detail::product(square, square);
}

} // namespace mahoqc::rdm
