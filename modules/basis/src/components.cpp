// The angular components and the integer quantities of the normalization.
// See components.hpp.

#include "mahoqc/basis/components.hpp"

#include "mahoqc/core/error.hpp"

#include <limits>
#include <numeric>
#include <string>

namespace mahoqc::basis {

namespace {

void require_nonnegative(int angular_momentum, const char* function) {
    if (angular_momentum < 0) {
        throw Error(ErrorKind::internal_error, std::string("basis::") + function +
                                                   ": negative angular momentum " +
                                                   std::to_string(angular_momentum));
    }
}

} // namespace

Index cartesian_count(int angular_momentum) {
    require_nonnegative(angular_momentum, "cartesian_count");
    const Index l = angular_momentum;
    return (l + 1) * (l + 2) / 2;
}

Index spherical_count(int angular_momentum) {
    require_nonnegative(angular_momentum, "spherical_count");
    const Index l = angular_momentum;
    return 2 * l + 1;
}

std::vector<std::array<int, 3>> cartesian_components(int angular_momentum) {
    require_nonnegative(angular_momentum, "cartesian_components");
    std::vector<std::array<int, 3>> components;
    components.reserve(static_cast<std::size_t>(cartesian_count(angular_momentum)));
    // Decreasing a_x, then decreasing a_y (owner decision 2); a_z follows.
    for (int ax = angular_momentum; ax >= 0; --ax) {
        for (int ay = angular_momentum - ax; ay >= 0; --ay) {
            components.push_back({ax, ay, angular_momentum - ax - ay});
        }
    }
    return components;
}

Index cartesian_position(const std::array<int, 3>& powers) {
    if (powers[0] < 0 || powers[1] < 0 || powers[2] < 0) {
        throw Error(ErrorKind::internal_error, "basis::cartesian_position: negative power");
    }
    const Index l = Index{powers[0]} + powers[1] + powers[2];
    const Index rest = l - powers[0];
    return rest * (rest + 1) / 2 + powers[2];
}

std::vector<int> spherical_components(int angular_momentum) {
    require_nonnegative(angular_momentum, "spherical_components");
    std::vector<int> components;
    components.reserve(static_cast<std::size_t>(spherical_count(angular_momentum)));
    for (int m = angular_momentum; m >= -angular_momentum; --m) {
        components.push_back(m);
    }
    return components;
}

std::int64_t odd_double_factorial(int k) {
    if (k < 0) {
        throw Error(ErrorKind::internal_error,
                    "basis::odd_double_factorial: negative argument " + std::to_string(k));
    }
    std::int64_t result = 1;
    for (std::int64_t i = 1; i <= k; ++i) {
        if (__builtin_mul_overflow(result, 2 * i - 1, &result)) {
            throw Error(ErrorKind::internal_error,
                        "basis::odd_double_factorial: (2k - 1)!! exceeds the range of a signed "
                        "64-bit integer for k = " +
                            std::to_string(k));
        }
    }
    return result;
}

ComponentNormalizationSquare component_normalization_square(const std::array<int, 3>& powers) {
    if (powers[0] < 0 || powers[1] < 0 || powers[2] < 0) {
        throw Error(ErrorKind::internal_error,
                    "basis::component_normalization_square: negative power");
    }
    const int l = powers[0] + powers[1] + powers[2];
    std::int64_t numerator = odd_double_factorial(l);
    std::int64_t denominator = 1;
    for (const int power : powers) {
        if (__builtin_mul_overflow(denominator, odd_double_factorial(power), &denominator)) {
            throw Error(ErrorKind::internal_error,
                        "basis::component_normalization_square: overflow");
        }
    }
    const std::int64_t divisor = std::gcd(numerator, denominator);
    numerator /= divisor;
    denominator /= divisor;
    return ComponentNormalizationSquare{numerator, denominator};
}

} // namespace mahoqc::basis
