#include "multipliers.hpp"

#include "solver.hpp"

#include <algorithm>
#include <type_traits>

namespace mahoqc::cc {
namespace detail {
namespace {

template <RealScalar Real>
std::unique_ptr<MultiplierEquations<Real>> equations(const ReferenceSpace<Real>& space,
                                                     const ContractionBackend<Real>& backend,
                                                     const Amplitudes<Real>& t, Counter& counter) {
    return space.closed_shell ? closed_shell_multipliers(space, backend, t, counter)
                              : spin_block_multipliers(space, backend, t, counter);
}

template <RealScalar Real>
Index planned_bytes(const ReferenceSpace<Real>& space, Index n, Index diis_size, bool with_source) {
    return product(plan_multipliers({n, space.spin(Spin::alpha).counts(),
                                     space.spin(Spin::beta).counts(), space.closed_shell},
                                    diis_size, with_source),
                   element_bytes<Real>());
}

template <RealScalar Real>
void check_arguments(const ReferenceSpace<Real>& space, Index n, const Amplitudes<Real>& t,
                     const Amplitudes<Real>* source) {
    validate(space, n, t);
    if (source != nullptr) {
        validate(space, n, *source);
    }
}
template <RealScalar Real>
void check_finite(const Amplitudes<Real>& t, const Amplitudes<Real>* source) {
    kernel::finite(t, "amplitude");
    if (source != nullptr) {
        kernel::finite(*source, "source of the multipliers");
    }
}

template <RealScalar Real> void check_multiplier_options(const MultiplierOptions<Real>& o) {
    require(math::is_finite(o.residual) && o.residual > Real(0),
            "cc multipliers: the threshold is not positive");
    require(o.max_iterations >= 1, "cc multipliers: at least one evaluation is needed");
    require(o.diis_size >= 0 && o.diis_size <= 8, "cc multipliers: diis_size is not in 0 to 8");
    require(o.memory_limit >= 0, "cc multipliers: the memory limit is negative");
}

// From lambda, which the caller sets to t, to the multipliers whose residual has been
// measured. The caller has charged lambda and eta.
template <RealScalar Real, typename Form>
void iterate_multipliers(const Form& form, MultiplierEquations<Real>& equations,
                         const Amplitudes<Real>* source, const MultiplierOptions<Real>& o,
                         Amplitudes<Real>& lambda, Amplitudes<Real>& eta, Counter& counter,
                         std::vector<MultiplierIteration<Real>>& rows) {
    std::optional<History<Real, Form>> history;
    if (o.diis_size >= 2) {
        history.emplace(form, o.diis_size, counter);
    }
    Index pairs = 0;
    for (Index m = 1;; ++m) {
        equations.evaluate(lambda, source, eta);
        const Real residual =
            norm<Real>(form, [&](const Position& p) -> const Real& { return element(eta, p); });
        rows.push_back({m, residual, pairs});
        if (residual < o.residual) {
            return;
        }
        if (m == o.max_iterations) {
            throw Error(ErrorKind::not_converged,
                        "CC multipliers did not converge after " + std::to_string(m) +
                            " evaluations: residual " + format_decimal(residual) + " hartree");
        }
        // CC-EQ-023 in the storage of eta.
        form.for_each_denominator([&](const Position& p, const Real& denominator) {
            Real& x = element(eta, p);
            x = Real(x / denominator);
            finite(x, "step");
            finite(Real(element(lambda, p) + x), "corrected multiplier");
        });
        if (history) {
            history->add(lambda, eta);
            pairs = history->next(lambda);
        } else {
            form.for_each([&](const Position& p) { element(lambda, p) += element(eta, p); });
            form.complete(lambda);
        }
    }
}

template <RealScalar Real> void copy_to(const Amplitudes<Real>& from, Amplitudes<Real>& to) {
    for (const Spin s : kernel::spins) {
        const auto& x = from.singles(s);
        std::copy_n(x.data(), x.rows() * x.columns(), to.singles(s).data());
    }
    for (const auto& [s, u] : kernel::held_pairs) {
        if (!from.closed_shell() || s != u) {
            const auto& x = from.doubles(s, u);
            std::copy_n(x.data(), x.size(), to.doubles(s, u).data());
        }
    }
}

template <RealScalar Real, typename Form>
Multipliers<Real> run(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                      const Amplitudes<Real>& t, const Amplitudes<Real>* source,
                      const MultiplierOptions<Real>& options, Index held, const Form& form,
                      std::vector<MultiplierIteration<Real>>& rows) {
    check_denominators(form, space.gap_limit);
    if (form.size() == 0) {
        return {zero_like(t), {}};
    }
    const Index plan =
        sum(planned_bytes(space, backend.basis_size(), options.diis_size, source != nullptr), held);
    Counter counter(plan, options.memory_limit);
    check_finite(t, source);
    const Counter::Charge waiting(counter, held), reference(counter, held_bytes(space)),
        given(counter, product(source != nullptr ? 2 : 1, held_bytes(t))),
        made(counter, product(2, held_bytes(t)));
    Multipliers<Real> result{zero_like(t), {}, plan};
    Amplitudes<Real> eta = zero_like(t);
    copy_to(t, result.lambda);
    const auto fixed = equations(space, backend, t, counter);
    iterate_multipliers(form, *fixed, source, options, result.lambda, eta, counter, rows);
    result.history = rows;
    result.peak_bytes = counter.peak();
    return result;
}

} // namespace

template <RealScalar Real>
Multipliers<Real>
solve_multipliers(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                  const Amplitudes<Real>& t, const std::type_identity_t<Amplitudes<Real>>* source,
                  const MultiplierOptions<Real>& options, Index held_bytes,
                  std::vector<MultiplierIteration<Real>>& rows) {
    rows.clear(); // of this run only, also if it is refused
    check_multiplier_options(options);
    check_arguments(space, backend.basis_size(), t, source);
    if (space.closed_shell) {
        return run(space, backend, t, source, options, held_bytes, ClosedShell<Real>(space), rows);
    }
    return run(space, backend, t, source, options, held_bytes, SpinBlocks<Real>(space), rows);
}

} // namespace detail

template <RealScalar Real>
Amplitudes<Real> multiplier_residual(const ReferenceSpace<Real>& space,
                                     const ContractionBackend<Real>& backend,
                                     const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
                                     const std::type_identity_t<Amplitudes<Real>>* source) {
    const Index n = backend.basis_size();
    detail::check_arguments(space, n, t, source);
    detail::validate(space, n, lambda);
    detail::check_finite(t, source);
    detail::kernel::finite(lambda, "multiplier");
    const Index plan = detail::planned_bytes(space, n, 0, source != nullptr);
    detail::Counter counter(plan, plan);
    const detail::Counter::Charge reference(counter, detail::held_bytes(space)),
        given(counter, detail::product(source != nullptr ? 4 : 3, detail::held_bytes(t)));
    Amplitudes<Real> eta = detail::zero_like(t);
    detail::equations(space, backend, t, counter)->evaluate(lambda, source, eta);
    return eta;
}

template <RealScalar Real>
Multipliers<Real>
solve_multipliers(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                  const Amplitudes<Real>& t, const std::type_identity_t<Amplitudes<Real>>* source,
                  const MultiplierOptions<Real>& options, Index held_bytes) {
    std::vector<MultiplierIteration<Real>> rows;
    return detail::solve_multipliers(space, backend, t, source, options, held_bytes, rows);
}

#define MAHOQC_CC_MULTIPLIERS(Real)                                                                \
    template Amplitudes<Real> multiplier_residual(                                                 \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const Amplitudes<Real>&,     \
        const Amplitudes<Real>&, const Amplitudes<Real>*);                                         \
    template Multipliers<Real> solve_multipliers(                                                  \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const Amplitudes<Real>&,     \
        const Amplitudes<Real>*, const MultiplierOptions<Real>&, Index);                           \
    template Multipliers<Real> detail::solve_multipliers(                                          \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const Amplitudes<Real>&,     \
        const Amplitudes<Real>*, const MultiplierOptions<Real>&, Index,                            \
        std::vector<MultiplierIteration<Real>>&);

MAHOQC_CC_MULTIPLIERS(std::type_identity_t<Binary32>)
MAHOQC_CC_MULTIPLIERS(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_MULTIPLIERS(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_MULTIPLIERS(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
