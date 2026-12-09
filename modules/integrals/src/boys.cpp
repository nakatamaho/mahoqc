// The parts of the Boys function that do not depend on the scalar type. See
// boys.hpp and docs/design/integrals.md, "Boys function".

#include "mahoqc/integrals/boys.hpp"

#include "mahoqc/core/error.hpp"

#include <cstdint>
#include <string>

namespace mahoqc::integrals {

std::int64_t boys_asymptotic_minimum_argument(long precision) {
    if (precision < 1) {
        throw Error(ErrorKind::internal_error,
                    "Boys function: precision " + std::to_string(precision) + " is not positive");
    }
    // An upper bound of ((p + 3) ln 2 + 2 - ln(pi)/2)/2, because ln 2 < 0.6932
    // and 2 - ln(pi)/2 < 1.43; the ceiling of a quotient of positive integers.
    const std::int64_t numerator = (static_cast<std::int64_t>(precision) + 3) * 6932 + 14300;
    const std::int64_t denominator = 20000;
    return (numerator + denominator - 1) / denominator;
}

namespace detail {

void throw_boys_defect(const std::string& detail) {
    throw Error(ErrorKind::internal_error, "Boys function: " + detail);
}

} // namespace detail

} // namespace mahoqc::integrals
