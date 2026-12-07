#ifndef MAHOQC_LINALG_DETAIL_CHECKS_HPP
#define MAHOQC_LINALG_DETAIL_CHECKS_HPP

// Precondition checks shared by the containers, the views, and the operations
// of linalg. Every violated precondition throws an Error of kind
// internal_error; see docs/design/runtime-model.md, "Errors".

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"

#include <concepts>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <vector>

// Element indices are checked in debug builds (NDEBUG not defined) and in
// sanitizer builds (MAHOQC_SANITIZERS defined by CMake when
// MAHOQC_ENABLE_SANITIZERS is ON), and unchecked otherwise. See
// docs/design/linear-algebra.md, "Access".
#if !defined(NDEBUG) || defined(MAHOQC_SANITIZERS)
#define MAHOQC_LINALG_CHECK_INDICES 1
#else
#define MAHOQC_LINALG_CHECK_INDICES 0
#endif

namespace mahoqc::linalg::detail {

[[noreturn]] inline void fail(const std::string& message) {
    throw Error(ErrorKind::internal_error, message);
}

// Throws unless `value` is not negative.
inline void require_non_negative(Index value, const char* name) {
    if (value < 0) {
        fail(std::string("linalg: ") + name + " is negative: " + std::to_string(value));
    }
}

// The product of two non-negative values, checked for overflow.
inline Index checked_product(Index first, Index second) {
    if (first != 0 && second > std::numeric_limits<Index>::max() / first) {
        fail("linalg: the product " + std::to_string(first) + " * " + std::to_string(second) +
             " exceeds the range of Index");
    }
    return first * second;
}

// The sum of two non-negative values, checked for overflow.
inline Index checked_sum(Index first, Index second) {
    if (second > std::numeric_limits<Index>::max() - first) {
        fail("linalg: the sum " + std::to_string(first) + " + " + std::to_string(second) +
             " exceeds the range of Index");
    }
    return first + second;
}

// Checks an element index when MAHOQC_LINALG_CHECK_INDICES is 1; does nothing
// otherwise.
inline void check_element_index([[maybe_unused]] Index index, [[maybe_unused]] Index extent) {
#if MAHOQC_LINALG_CHECK_INDICES
    if (index < 0 || index >= extent) {
        fail("linalg: index " + std::to_string(index) + " is outside [0, " +
             std::to_string(extent) + ")");
    }
#endif
}

// Throws an Error of kind invalid_input when `count` elements of type Element
// exceed the largest number a std::vector can hold. `count` is not negative.
// The request cannot be served whatever memory is available; a request below
// this limit that cannot be allocated throws std::bad_alloc, which is not
// translated. See docs/design/runtime-model.md, "Errors".
template <typename Element> void require_storable(Index count) {
    const std::vector<Element> empty;
    if (static_cast<std::uint64_t>(count) > static_cast<std::uint64_t>(empty.max_size())) {
        throw Error(ErrorKind::invalid_input,
                    "linalg: " + std::to_string(count) +
                        " elements exceed the largest array this build can hold, " +
                        std::to_string(empty.max_size()));
    }
}

// Throws unless [first, first + count) lies within [0, extent). Used for blocks,
// rows, and columns; checked in every build.
inline void require_range(Index first, Index count, Index extent, const char* name) {
    require_non_negative(first, name);
    require_non_negative(count, name);
    if (count > extent || first > extent - count) {
        fail(std::string("linalg: ") + name + " [" + std::to_string(first) + ", " +
             std::to_string(first) + " + " + std::to_string(count) + ") is outside [0, " +
             std::to_string(extent) + ")");
    }
}

// The zero of a scalar type, used to fill owning containers. For `mpfr` it
// verifies that the calling thread has established the numerical context and
// that a new value has the precision of the process; see
// docs/design/runtime-model.md, "Numerical context".
template <typename Scalar> Scalar zero_element() {
    Scalar zero = Scalar(0);
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Scalar, MultiPrecision>) {
        const long process_precision = process_mpfr_precision_bits();
        if (zero.precision() != process_precision) {
            fail("linalg: a new mpfr value has " + std::to_string(zero.precision()) +
                 " bits instead of the precision of the process, " +
                 std::to_string(process_precision) + " bits");
        }
    }
#endif
    return zero;
}

// Whether the memory ranges [first, first + first_extent) and
// [second, second + second_extent) share an element. An empty range overlaps
// nothing. The comparison is a total order on pointers.
template <typename Element>
bool ranges_overlap(const Element* first, Index first_extent, const Element* second,
                    Index second_extent) {
    if (first_extent == 0 || second_extent == 0) {
        return false;
    }
    const std::less<const Element*> before;
    const Element* first_end = first + first_extent;
    const Element* second_end = second + second_extent;
    return before(first, second_end) && before(second, first_end);
}

} // namespace mahoqc::linalg::detail

#endif
