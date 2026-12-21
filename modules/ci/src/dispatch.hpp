#ifndef MAHOQC_CI_DISPATCH_HPP
#define MAHOQC_CI_DISPATCH_HPP

#include "mahoqc/ci/solver.hpp"

namespace mahoqc::ci::detail {

template <RealScalar R> Solver select_solver(Solver requested, Index dimension) {
    if (requested != Solver::automatic)
        return requested;
    const Index limit = scalar_traits<R>::precision() <= 53 ? 1024 : 256;
    return dimension <= limit ? Solver::dense : Solver::davidson;
}

} // namespace mahoqc::ci::detail
#endif
