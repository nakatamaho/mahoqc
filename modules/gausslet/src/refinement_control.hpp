#pragma once
#include "mahoqc/gausslet/circuit.hpp"

namespace mahoqc::gausslet::detail {
// Separate the bounded iteration policy from the interval system so that
// boundary cases need neither a different root nor an artificial start.
template <RealScalar Real, class Direction, class Inside, class Distance>
std::vector<Real> descend(std::vector<Real> x, const Real& goal, Direction direction, Inside inside,
                          Distance distance) {
    Real bound = distance(x);
    for (int update = 0; bound > goal; ++update) {
        if (update >= 32)
            throw Error(ErrorKind::not_converged, "Refinement update cap");
        const auto step = direction(x);
        bool accepted = false;
        Real scale(1);
        for (int k = 0; k <= 16; ++k, scale /= 2) {
            auto y = x;
            for (std::size_t j = 0; j < x.size(); ++j)
                y[j] += scale * step[j];
            if (!inside(y))
                continue;
            const Real next = distance(y);
            if (next < bound) {
                x = std::move(y);
                bound = next;
                accepted = true;
                break;
            }
        }
        if (!accepted)
            throw Error(ErrorKind::not_converged, "Refinement stagnation");
    }
    return x;
}
} // namespace mahoqc::gausslet::detail
