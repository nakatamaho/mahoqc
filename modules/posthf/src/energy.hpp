#pragma once
#include "mahoqc/core/decimal.hpp"
#include "stream.hpp"

namespace mahoqc::posthf::detail {
struct Audit {
    std::function<void(Task, Index, Index, Index, Index)> summed;
    std::function<void(Task, Index, Index)> edge;
};

template <RealScalar R>
Mp2Result<R> evaluate(const Mp2Reference<R>& ref, Index frozen, Payload& payload,
                      const Audit* audit = nullptr);

// MP2-EQ-002,004,005. Test the signed denominator even for a vanishing coupling.
template <RealScalar R>
R contribution(const R& first, const R& second, const R& gate, const R& direct, const R* exchange,
               Task task, Index i, Index a, Index j, Index b) {
    const R delta = -(first + second);
    auto fail = [&](const std::string& reason) {
        throw Error(ErrorKind::numerical_failure, "MP2 " + reason +
                                                      (task == Task::aa   ? " AA"
                                                       : task == Task::bb ? " BB"
                                                                          : " AB") +
                                                      " (i,a,j,b)=" + std::to_string(i) + "," +
                                                      std::to_string(a) + "," + std::to_string(j) +
                                                      "," + std::to_string(b));
    };
    if (!math::is_finite(delta))
        fail("nonfinite denominator");
    if (!(delta < -gate))
        fail("denominator=" + format_decimal(delta) + " must be below -" + format_decimal(gate));
    const R x = exchange ? R(direct - *exchange) : direct;
    const R square = x * x;
    if (!math::is_finite(square) || (square == 0 && x != 0))
        fail("square range failure");
    const R term = square / delta;
    if (!math::is_finite(term) || (term == 0 && square != 0))
        fail("quotient range failure");
    return term;
}

// MP2-EQ-013, one pair; `difference` is virtual minus occupied. No product is refused for
// being lost: f_ia holds rounding errors and SCF residuals of any size.
template <RealScalar R>
R single_contribution(const R& difference, const R& gate, const R& f, const char* spin, Index i,
                      Index a) {
    const R delta = -difference;
    const auto fail = [&](const std::string& reason) {
        throw Error(ErrorKind::numerical_failure, "MP2 singles: " + reason + ", " + spin +
                                                      " (i,a)=" + std::to_string(i) + "," +
                                                      std::to_string(a));
    };
    if (!math::is_finite(delta))
        fail("nonfinite denominator");
    if (!(delta < -gate))
        fail("denominator=" + format_decimal(delta) + " must be below -" + format_decimal(gate));
    const R term = f * (f / delta);
    if (!math::is_finite(term))
        fail("nonfinite term");
    return term;
}
} // namespace mahoqc::posthf::detail
