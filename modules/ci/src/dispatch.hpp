#ifndef MAHOQC_CI_DISPATCH_HPP
#define MAHOQC_CI_DISPATCH_HPP

#include "mahoqc/ci/solver.hpp"

namespace mahoqc::ci::detail {

template <RealScalar R> Solver select_solver(Solver requested, Index dimension) {
    return selected_solver<R>(requested, dimension);
}

} // namespace mahoqc::ci::detail
#endif
