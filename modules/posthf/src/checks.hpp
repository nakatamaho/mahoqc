#pragma once
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/scalar.hpp"

#include <array>
#include <string>

namespace mahoqc::posthf::detail {
inline constexpr std::array<const char*, 2> spin_names{"alpha", "beta"};

[[noreturn]] inline void failure(const std::string& message) {
    throw Error(ErrorKind::numerical_failure, "MP2 " + message);
}

template <RealScalar R> void finite(const R& x, const char* what) {
    if (!math::is_finite(x))
        failure(std::string("nonfinite ") + what);
}
} // namespace mahoqc::posthf::detail
