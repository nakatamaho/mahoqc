#ifndef MAHOQC_CC_EVALUATE_HPP
#define MAHOQC_CC_EVALUATE_HPP

// The residual with the counter of its caller. Private to cc and its tests.

#include "memory.hpp"

#include "mahoqc/cc/residual.hpp"

namespace mahoqc::cc::detail {

// What the caller of evaluate holds: the reference and one set of amplitudes.
template <typename Scalar> Index held_bytes(const ReferenceSpace<Scalar>& space);
template <typename Scalar> Index held_bytes(const Amplitudes<Scalar>& amplitudes);

// residual() into `omega`, which is overwritten and has the shape of `t`. The
// caller has charged `space`, `t` and `omega`; every other array is charged here
// and released before the return.
template <typename Scalar>
CorrelationEnergy<Scalar>
evaluate(const ReferenceSpace<Scalar>& space, const ContractionBackend<Scalar>& backend,
         const Amplitudes<Scalar>& t, Amplitudes<Scalar>& omega, Counter& counter);

} // namespace mahoqc::cc::detail

#endif
