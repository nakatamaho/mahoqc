// The parts of the integrals that do not depend on the scalar type: the names
// of the checked quantities, the error messages of docs/design/integrals.md,
// "Validation and errors", and the canonical shell quartets and the positions
// they fill ("Shell blocks and symmetry").

#include "mahoqc/integrals/integrals.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/integrals/range.hpp"
#include "mcmurchie_davidson.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::integrals {

std::string_view to_string(RangeQuantity quantity) noexcept {
    switch (quantity) {
    case RangeQuantity::pair_quantity:
        return "pair quantity";
    case RangeQuantity::boys_argument:
        return "Boys argument";
    case RangeQuantity::boys_function:
        return "Boys function";
    case RangeQuantity::power_of_two_varpi:
        return "power of 2 varpi";
    case RangeQuantity::hermite_coefficient:
        return "Hermite coefficient";
    case RangeQuantity::hermite_coulomb_integral:
        return "Hermite Coulomb integral";
    case RangeQuantity::primitive_integral:
        return "primitive integral";
    case RangeQuantity::prefactor_cofactor:
        return "prefactor cofactor";
    case RangeQuantity::contracted_integral:
        return "contracted integral";
    }
    return "unknown quantity";
}

namespace detail {

void throw_range_failure(RangeQuantity quantity) { throw RangeFailure{quantity}; }

void throw_defect(const std::string& detail) {
    throw Error(ErrorKind::internal_error, "integrals: " + detail);
}

std::string block_failure_message(std::span<const Index> shells, std::string_view type,
                                  RangeQuantity quantity) {
    std::string message = "The integrals of shells ";
    for (std::size_t k = 0; k < shells.size(); ++k) {
        if (k > 0) {
            message += ", ";
        }
        message += std::to_string(shells[k]);
    }
    message += " leave the range of " + std::string(type) + " at " +
               std::string(to_string(quantity)) + "; use a wider type";
    return message;
}

std::string primitive_failure_message(std::string_view type, RangeQuantity quantity) {
    return "The primitive integral leaves the range of " + std::string(type) + " at " +
           std::string(to_string(quantity)) + "; use a wider type";
}

void throw_primitive_failure(std::string_view type, RangeQuantity quantity) {
    throw Error(ErrorKind::numerical_failure, primitive_failure_message(type, quantity));
}

void throw_block_failure(std::span<const Index> shells, const std::string& location,
                         std::string_view type, RangeQuantity quantity) {
    throw Error(ErrorKind::numerical_failure, block_failure_message(shells, type, quantity),
                location);
}

void throw_too_many_functions(Index function_count) {
    throw Error(ErrorKind::invalid_input,
                "The basis has " + std::to_string(function_count) +
                    " functions; the repulsion tensor has more elements than can be indexed",
                "basis");
}

void throw_unwritten_element(Index offset) {
    throw Error(ErrorKind::internal_error,
                "Repulsion tensor element " + std::to_string(offset) + " was not written");
}

Index checked_fourth_power(Index function_count) {
    Index product = 1;
    for (int k = 0; k < 4; ++k) {
        if (function_count != 0 && product > std::numeric_limits<Index>::max() / function_count) {
            throw_too_many_functions(function_count);
        }
        product *= function_count;
    }
    return product;
}

std::vector<std::array<Index, 4>> canonical_quartets(Index shell_count) {
    std::vector<std::array<Index, 2>> pairs;
    for (Index i = 0; i < shell_count; ++i) {
        for (Index j = 0; j <= i; ++j) {
            pairs.push_back({i, j}); // pair index i(i+1)/2 + j
        }
    }
    std::vector<std::array<Index, 4>> quartets;
    for (std::size_t ij = 0; ij < pairs.size(); ++ij) {
        for (std::size_t kl = 0; kl <= ij; ++kl) {
            quartets.push_back({pairs[ij][0], pairs[ij][1], pairs[kl][0], pairs[kl][1]});
        }
    }
    return quartets;
}

void for_each_quartet_position(Index function_count, const QuartetShape& shape,
                               const std::function<void(Index, Index)>& write) {
    const Index k = function_count;
    const std::array<Index, 4>& n = shape.count;
    const bool same_bra = shape.shell[0] == shape.shell[1];
    const bool same_ket = shape.shell[2] == shape.shell[3];
    const bool same_pairs = shape.shell[0] == shape.shell[2] && shape.shell[1] == shape.shell[3];
    auto offset = [k](Index a, Index b, Index c, Index d) -> Index {
        return a + k * (b + k * (c + k * d));
    };
    for (Index s = 0; s < n[3]; ++s) {
        for (Index r = 0; r < n[2]; ++r) {
            for (Index q = 0; q < n[1]; ++q) {
                for (Index p = 0; p < n[0]; ++p) {
                    if (same_bra && p < q) {
                        continue;
                    }
                    if (same_ket && r < s) {
                        continue;
                    }
                    if (same_pairs && (p < r || (p == r && q < s))) {
                        continue;
                    }
                    const Index element = p + n[0] * (q + n[1] * (r + n[2] * s));
                    const Index mu = shape.first[0] + p;
                    const Index nu = shape.first[1] + q;
                    const Index lambda = shape.first[2] + r;
                    const Index kappa = shape.first[3] + s;
                    // The eight permutations of ERI-EQ-005.
                    write(offset(mu, nu, lambda, kappa), element);
                    write(offset(nu, mu, lambda, kappa), element);
                    write(offset(mu, nu, kappa, lambda), element);
                    write(offset(nu, mu, kappa, lambda), element);
                    write(offset(lambda, kappa, mu, nu), element);
                    write(offset(kappa, lambda, mu, nu), element);
                    write(offset(lambda, kappa, nu, mu), element);
                    write(offset(kappa, lambda, nu, mu), element);
                }
            }
        }
    }
}

} // namespace detail

} // namespace mahoqc::integrals
