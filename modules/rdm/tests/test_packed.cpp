// The index map of RDM-EQ-024, as functions and as the container uses it, and the
// size functions. The expected order comes from sorting all tuples, not from
// binomial coefficients.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/rdm/density.hpp"
#include "mahoqc/rdm/derived.hpp"
#include "mahoqc/rdm/packed.hpp"

#include <algorithm>
#include <iostream>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace mahoqc;
using namespace mahoqc::rdm;

using Orbitals = std::vector<Index>;

void require(bool ok, const std::string& message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <typename Action> void refuses(ErrorKind kind, const std::string& message, Action action) {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == kind, "wrong error kind: " + message);
        return;
    }
    throw std::runtime_error("missing refusal: " + message);
}

// Every subset of the given size, sorted by its largest member, then the next.
std::vector<Orbitals> sorted_tuples(Index orbitals, Index size) {
    std::vector<Orbitals> tuples;
    for (Index pattern = 0; pattern < (Index{1} << orbitals); ++pattern) {
        Orbitals tuple;
        for (Index p = 0; p < orbitals; ++p) {
            if (((pattern >> p) & 1) != 0) {
                tuple.push_back(p);
            }
        }
        if (static_cast<Index>(tuple.size()) == size) {
            tuples.push_back(tuple);
        }
    }
    std::sort(tuples.begin(), tuples.end(), [](const Orbitals& a, const Orbitals& b) {
        return std::lexicographical_compare(a.rbegin(), a.rend(), b.rbegin(), b.rend());
    });
    return tuples;
}

// Verifies RDM-EQ-024: the addresses of all elements are 0, 1, 2, ... in the
// order block, column, row.
void index_map() {
    for (Index orbitals = 0; orbitals <= 5; ++orbitals) {
        for (Index order = 1; order <= maximum_order; ++order) {
            Index next = 0;
            for (Index k_alpha = 0; k_alpha <= order; ++k_alpha) {
                require(block_offset(orbitals, order, k_alpha) == next, "block offset");
                Index position = 0;
                for (const Orbitals& beta : sorted_tuples(orbitals, order - k_alpha)) {
                    for (const Orbitals& alpha : sorted_tuples(orbitals, k_alpha)) {
                        require(canonical_position(orbitals, alpha, beta) == position,
                                "canonical position");
                        ++position;
                    }
                }
                require(block_dimension(orbitals, order, k_alpha) == position, "block dimension");
                for (Index column = 0; column < position; ++column) {
                    for (Index row = 0; row <= column; ++row) {
                        require(packed_position(orbitals, order, k_alpha, row, column) == next,
                                "packed position");
                        ++next;
                    }
                }
            }
            require(density_length(orbitals, order) == next, "density length");
        }
    }
    // The first block is the one without alpha indices; no tuple, no element.
    require(block_dimension(3, 2, 0) == 3 && block_dimension(3, 2, 1) == 9, "block order");
    require(density_length(1, 3) == 0 && density_length(0, 1) == 0, "length without a tuple");
    require(density_length(1, 2) == 1, "the only pair of one orbital");
}

// Verifies RDM-EQ-024 for DensityMatrix::element, which has its own tables: every
// element holds its address plus one, and every pair of canonical tuples has to
// find it.
template <typename Real> void container_positions() {
    struct Tuple {
        Orbitals alpha;
        Orbitals beta;
        Orbitals spin_orbitals;
    };
    for (Index orbitals = 0; orbitals <= 5; ++orbitals) {
        for (Index order = 1; order <= maximum_order; ++order) {
            DensityMatrix<Real> density(order, orbitals, Electrons{orbitals, orbitals});
            const linalg::VectorView<Real> values = density.values();
            for (Index address = 0; address < values.size(); ++address) {
                values(address) = math::from_integer<Real>(address + 1);
            }
            std::vector<std::vector<Tuple>> blocks;
            Index next = 0;
            for (Index k_alpha = 0; k_alpha <= order; ++k_alpha) {
                std::vector<Tuple> tuples;
                for (const Orbitals& beta : sorted_tuples(orbitals, order - k_alpha)) {
                    for (const Orbitals& alpha : sorted_tuples(orbitals, k_alpha)) {
                        Orbitals joined = alpha;
                        for (const Index orbital : beta) {
                            joined.push_back(orbitals + orbital);
                        }
                        tuples.push_back(Tuple{alpha, beta, joined});
                    }
                }
                for (const Tuple& column : tuples) {
                    for (const Tuple& row : tuples) {
                        const Index address = next;
                        require(density.element(row.spin_orbitals, column.spin_orbitals) ==
                                        math::from_integer<Real>(address + 1) &&
                                    density.element(column.spin_orbitals, row.spin_orbitals) ==
                                        math::from_integer<Real>(address + 1),
                                "element at an enumerated address");
                        require(packed_position(orbitals, order, k_alpha,
                                                canonical_position(orbitals, row.alpha, row.beta),
                                                canonical_position(orbitals, column.alpha,
                                                                   column.beta)) == address,
                                "checked position at an enumerated address");
                        ++next;
                        if (&row == &column) {
                            break; // the diagonal ends a column of the triangle
                        }
                    }
                }
                blocks.push_back(tuples);
            }
            require(values.size() == next, "length of the container");
            for (std::size_t first = 0; first < blocks.size(); ++first) {
                for (std::size_t second = 0; second < blocks.size(); ++second) {
                    for (const Tuple& row : blocks[first]) {
                        for (const Tuple& column : blocks[second]) {
                            require(first == second ||
                                        density.element(row.spin_orbitals, column.spin_orbitals) ==
                                            Real(0),
                                    "element between spin blocks");
                        }
                    }
                }
            }
        }
    }
}

// The values of RDM-EQ-006 for electron counts at the edge of Index.
void exact_traces() {
    const Index largest = std::numeric_limits<Index>::max();
    require(exact_block_trace(Electrons{3, 2}, 3, 2) == 6, "a small exact trace");
    require(exact_block_trace(Electrons{largest, 0}, 3, 2) == 0 &&
                exact_block_trace(Electrons{0, largest}, 3, 1) == 0,
            "exact trace of an exhausted spin");
    refuses(ErrorKind::internal_error, "a negative count beside an exhausted spin",
            [] { static_cast<void>(exact_block_trace(Electrons{0, -1}, 1, 1)); });
    refuses(ErrorKind::internal_error, "a negative count of the exhausted spin",
            [] { static_cast<void>(exact_block_trace(Electrons{-1, 0}, 1, 1)); });
    refuses(ErrorKind::unsupported, "a nonzero trace out of range",
            [=] { static_cast<void>(exact_block_trace(Electrons{largest, 1}, 3, 2)); });
}

void sizes() {
    require(binomial(66, 33) == 7219428434016265740, "a binomial near the range of Index");
    refuses(ErrorKind::unsupported, "binomial", [] { static_cast<void>(binomial(70, 35)); });
    const Index edge = Index{1} << 32;
    require(triangle_length(edge - 1) == (edge - 1) * (edge / 2), "the largest triangle");
    refuses(ErrorKind::unsupported, "triangle", [=] { static_cast<void>(triangle_length(edge)); });
    refuses(ErrorKind::unsupported, "triangle of the largest Index",
            [] { static_cast<void>(triangle_length(std::numeric_limits<Index>::max())); });
    refuses(ErrorKind::unsupported, "density length",
            [] { static_cast<void>(density_length(1000, 4)); });
    refuses(ErrorKind::unsupported, "spin sum",
            [] { static_cast<void>(spin_sum_length(100000, 2)); });
    refuses(ErrorKind::unsupported, "transition",
            [=] { static_cast<void>(transition_length(edge)); });
    require(transition_length(3) == 18 && spin_sum_length(3, 1) == 9 && spin_sum_length(3, 2) == 81,
            "small sizes");
    refuses(ErrorKind::internal_error, "order 5", [] { static_cast<void>(density_length(3, 5)); });
    refuses(ErrorKind::internal_error, "order 0", [] { static_cast<void>(density_length(3, 0)); });
    refuses(ErrorKind::internal_error, "negative orbitals",
            [] { static_cast<void>(density_length(-1, 1)); });
    refuses(ErrorKind::internal_error, "the largest order",
            [] { static_cast<void>(density_length(1, std::numeric_limits<Index>::max())); });
    refuses(ErrorKind::internal_error, "negative orbitals before the first block",
            [] { static_cast<void>(block_offset(-1, 1, 0)); });
    refuses(ErrorKind::internal_error, "k_alpha",
            [] { static_cast<void>(block_dimension(3, 2, 3)); });
    refuses(ErrorKind::internal_error, "row above column",
            [] { static_cast<void>(packed_position(3, 1, 0, 2, 1)); });
    refuses(ErrorKind::internal_error, "an unordered tuple",
            [] { static_cast<void>(tuple_position(std::vector<Index>{1, 1})); });
}

} // namespace

int main() {
    try {
        index_map();
        container_positions<Binary64>();
        exact_traces();
        sizes();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
