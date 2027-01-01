#pragma once
#include "mahoqc/gausslet/circuit.hpp"

namespace mahoqc::gausslet {
// Unscaled TWV-EQ-003, also for tangents and uncentered Fourier derivatives.
template <RealScalar Real>
Real moment_sum(const Sequence<Real>& column, Index degree, bool alternating, bool edge) {
    if (degree < 0)
        throw Error(ErrorKind::invalid_input, "Negative filter order");
    const Real center = Real(edge ? 3 : 0) / 2;
    Real value(0);
    for (std::size_t i = 0; i < column.values.size(); ++i) {
        const Index j = detail::add(column.first, detail::size(i));
        const Real t = math::from_integer<Real>(j) - center;
        const Real term = column.values[i] * math::integer_power(t, degree);
        value += alternating && j % 2 ? Real(-term) : term;
    }
    return value;
}
} // namespace mahoqc::gausslet
