#pragma once
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"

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

template <RealScalar R> bool all_finite(linalg::ConstMatrixView<R> m) {
    for (Index q = 0; q < m.columns(); ++q)
        for (Index p = 0; p < m.rows(); ++p)
            if (!math::is_finite(m(p, q)))
                return false;
    return true;
}

// The larger magnitude; a value that is not finite stays.
template <RealScalar R> void raise(R& largest, const R& x) {
    if (math::is_finite(largest) && !(math::abs(x) <= largest))
        largest = math::abs(x);
}
} // namespace mahoqc::posthf::detail
