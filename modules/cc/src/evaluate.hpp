#ifndef MAHOQC_CC_EVALUATE_HPP
#define MAHOQC_CC_EVALUATE_HPP

// The residual with the counter of its caller. Private to cc and its tests.

#include "memory.hpp"

#include "mahoqc/cc/residual.hpp"
#include "mahoqc/core/scalar.hpp"

namespace mahoqc::cc::detail {

// What the caller of evaluate holds: the reference and one set of amplitudes.
template <typename Scalar> Index held_bytes(const ReferenceSpace<Scalar>& space);
template <typename Scalar> Index held_bytes(const Amplitudes<Scalar>& amplitudes);

// The form and the shapes of `space` over n AO functions and of `amplitudes` fit;
// otherwise internal_error.
template <typename Scalar>
void validate(const ReferenceSpace<Scalar>& space, Index n, const Amplitudes<Scalar>& amplitudes);

// A closed-shell space has one set of orbitals. A second one would be charged but
// not used, since both spins name the first.
template <typename Scalar> void check_one_set(const ReferenceSpace<Scalar>& space) {
    const auto empty = [](const linalg::Matrix<Scalar>& m) {
        return m.rows() == 0 || m.columns() == 0;
    };
    const SpinSpace<Scalar>& second = space.spins[1];
    require(!space.closed_shell ||
                (empty(second.occupied) && empty(second.virtuals) && empty(second.fock) &&
                 empty(second.frozen_density) && second.energies.size() == 0),
            "cc reference: a closed shell with a second set of orbitals");
}

// Zeros in the form and the shape of `t`.
template <typename Scalar> Amplitudes<Scalar> zero_like(const Amplitudes<Scalar>& t) {
    if constexpr (RealScalar<Scalar>) {
        if (t.closed_shell()) {
            return Amplitudes<Scalar>(t.counts(Spin::alpha));
        }
    }
    return {t.counts(Spin::alpha), t.counts(Spin::beta)};
}

// residual() into `omega`, which is overwritten and has the shape of `t`. The
// caller has charged `space`, `t` and `omega`; every other array is charged here
// and released before the return.
template <typename Scalar>
CorrelationEnergy<Scalar>
evaluate(const ReferenceSpace<Scalar>& space, const ContractionBackend<Scalar>& backend,
         const Amplitudes<Scalar>& t, Amplitudes<Scalar>& omega, Counter& counter);

// The closed-shell part of evaluate, which has tested the arguments.
template <RealScalar Real>
CorrelationEnergy<Real>
evaluate_closed_shell(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                      const Amplitudes<Real>& t, Amplitudes<Real>& omega, Counter& counter);

} // namespace mahoqc::cc::detail

#endif
