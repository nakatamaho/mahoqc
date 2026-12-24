#include "solver.hpp"

#include "evaluate.hpp"

#include <type_traits>

namespace mahoqc::cc {

template <RealScalar Real>
Solution<Real> detail::solve(const ReferenceSpace<Real>& space,
                             const ContractionBackend<Real>& backend,
                             const SolverOptions<Real>& options, Trace<Real>& trace) {
    trace = {}; // of this run only, also if it is refused
    check_options(options);
    const OrbitalCounts alpha = space.spin(Spin::alpha).counts(),
                        beta = space.spin(Spin::beta).counts();
    const SpinBlocks<Real> form(space);
    check_denominators(form, space.gap_limit);
    finite(space.reference_energy, "reference energy");
    if (form.size() == 0) {
        const Real zero(0);
        return {Amplitudes<Real>(alpha, beta), {zero, zero, zero}, space.reference_energy, {}};
    }
    trace.planned_bytes = plan_spin_blocks(backend.basis_size(), alpha, beta, options.diis_size)
                              .bytes(element_bytes<Real>());
    Counter counter(trace.planned_bytes, options.memory_limit);
    struct Peak { // also after a failure
        const Counter& counter;
        Index& bytes;
        ~Peak() { bytes = counter.peak(); }
    } const peak{counter, trace.peak_bytes};
    const Counter::Charge reference(counter, held_bytes(space));
    Amplitudes<Real> t(alpha, beta);
    const Counter::Charge held(counter, held_bytes(t));
    Amplitudes<Real> omega(alpha, beta);
    const Counter::Charge made(counter, held_bytes(omega));
    const auto evaluated = [&](const Amplitudes<Real>& at, Amplitudes<Real>& result) {
        return evaluate(space, backend, at, result, counter);
    };
    const auto energy = iterate(form, evaluated, options, t, omega, counter, trace.history);
    const Real total = space.reference_energy + energy.total();
    finite(total, "total energy");
    return {std::move(t), energy, total, trace.history};
}

template <RealScalar Real>
Solution<Real> solve(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                     const SolverOptions<Real>& options) {
    detail::Trace<Real> trace;
    return detail::solve(space, backend, options, trace);
}

#define MAHOQC_CC_SOLVER(Real)                                                                     \
    template Solution<Real> solve(const ReferenceSpace<Real>&, const ContractionBackend<Real>&,    \
                                  const SolverOptions<Real>&);                                     \
    template Solution<Real> detail::solve(const ReferenceSpace<Real>&,                             \
                                          const ContractionBackend<Real>&,                         \
                                          const SolverOptions<Real>&, detail::Trace<Real>&);

MAHOQC_CC_SOLVER(std::type_identity_t<Binary32>)
MAHOQC_CC_SOLVER(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_SOLVER(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_SOLVER(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
