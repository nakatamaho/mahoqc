#include "solver.hpp"

#include "evaluate.hpp"

#include <type_traits>

namespace mahoqc::cc {

namespace detail {
namespace {

// The run for one form: its plan, and its amplitudes, all zero.
template <RealScalar Real, typename Form, typename Plan, typename Make>
Solution<Real> run(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                   const SolverOptions<Real>& options, Trace<Real>& trace, const Form& form,
                   Plan&& plan, Make&& make) {
    check_denominators(form, space.gap_limit);
    finite(space.reference_energy, "reference energy");
    if (form.size() == 0) {
        const Real zero(0);
        return {make(), {zero, zero, zero}, space.reference_energy, {}};
    }
    trace.planned_bytes = plan().bytes(element_bytes<Real>());
    Counter counter(trace.planned_bytes, options.memory_limit);
    struct Peak { // also after a failure
        const Counter& counter;
        Index& bytes;
        ~Peak() { bytes = counter.peak(); }
    } const peak{counter, trace.peak_bytes};
    const Counter::Charge reference(counter, held_bytes(space));
    Amplitudes<Real> t = make();
    const Counter::Charge held(counter, held_bytes(t));
    Amplitudes<Real> omega = make();
    const Counter::Charge made(counter, held_bytes(omega));
    const auto evaluated = [&](const Amplitudes<Real>& at, Amplitudes<Real>& result) {
        return evaluate(space, backend, at, result, counter);
    };
    const auto energy = iterate(form, evaluated, options, t, omega, counter, trace.history);
    const Real total = space.reference_energy + energy.total();
    finite(total, "total energy");
    return {std::move(t), energy, total, trace.history, trace.planned_bytes};
}

} // namespace

template <RealScalar Real>
Solution<Real> solve(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                     const SolverOptions<Real>& options, Trace<Real>& trace) {
    trace = {}; // of this run only, also if it is refused
    check_options(options);
    check_one_set(space);
    const Index n = backend.basis_size(), pairs = options.diis_size;
    const OrbitalCounts alpha = space.spin(Spin::alpha).counts(),
                        beta = space.spin(Spin::beta).counts();
    if (space.closed_shell) {
        return run(
            space, backend, options, trace, ClosedShell<Real>(space),
            [&] { return plan_closed_shell(n, alpha, pairs); },
            [&] { return Amplitudes<Real>(alpha); });
    }
    return run(
        space, backend, options, trace, SpinBlocks<Real>(space),
        [&] { return plan_spin_blocks(n, alpha, beta, pairs); },
        [&] { return Amplitudes<Real>(alpha, beta); });
}

} // namespace detail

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
