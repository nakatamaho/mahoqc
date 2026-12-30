#include "triples.hpp"

#include "evaluate.hpp"
#include "solver.hpp"
#include "triples_kernel.hpp"

#include <type_traits>

namespace mahoqc::cc {
namespace detail {
namespace {

using namespace triples_kernel;

template <typename Scalar> class Triples {
  public:
    using Kernel = HoleTriples<Scalar>;

    Triples(const ReferenceSpace<Scalar>& space, const ContractionBackend<Scalar>& backend,
            const Amplitudes<Scalar>& t, const TriplesObserver<Scalar>& observer, Counter& counter)
        : space_(space), observer_(observer), kernel_(space, backend, t, counter),
          work_(counter, kernel_.workspace()) {}

    TriplesParts<Scalar> run() {
        kernel_.blocks(work_.span());
        each_block(space_, [this](Spin s, Spin u) { block(s, u); });
        TriplesParts<Scalar> r;
        r.correction = energy_.part(0);
        r.connected = energy_.part(1);
        r.singles = energy_.part(2);
        r.fock = energy_.part(3);
        return r;
    }

  private:
    void block(Spin s, Spin u) {
        const bool closed = space_.closed_shell, equal = !closed && s == u;
        const Denominators<Scalar> denominator(space_, s, u);
        kernel_.block(
            s, u,
            [this](typename Kernel::Slice& slice, Spin pair, Spin of, Index hole) {
                kernel_.load(slice, pair, of, hole, work_.span());
            },
            [&](const std::array<Index, 3>& holes, const std::array<Index, 3>& particles,
                const Array<Scalar>& w, const Array<Scalar>& x, const Array<Scalar>& y,
                const typename Kernel::Slices&) {
                if (observer_) {
                    observer_({s, u, holes, particles, w.span(), x.span(), y.span()});
                }
                energy_.add([&](Index a, Index b, Index c) { return denominator(holes, a, b, c); },
                            closed, equal, holes, particles[0], particles[2], w, x, y);
            });
    }

    const ReferenceSpace<Scalar>& space_;
    const TriplesObserver<Scalar>& observer_;
    Kernel kernel_;
    Array<Scalar> work_;
    TriplesEnergy<Scalar> energy_;
};

} // namespace

template <typename Scalar> Index triples_plan(const ReferenceSpace<Scalar>& space, Index n) {
    const OrbitalCounts alpha = space.spin(Spin::alpha).counts(),
                        beta = space.spin(Spin::beta).counts();
    const Index elements = space.closed_shell ? plan_triples_closed_shell(n, alpha)
                                              : plan_triples_spin_blocks(n, alpha, beta);
    return product(elements, element_bytes<Scalar>());
}

template <typename Scalar>
TriplesParts<Scalar> evaluate_triples(const ReferenceSpace<Scalar>& space,
                                      const ContractionBackend<Scalar>& backend,
                                      const Amplitudes<Scalar>& t, Index memory_limit,
                                      const TriplesObserver<Scalar>& observer) {
    const Index n = backend.basis_size();
    check_space(space, n);
    check_amplitudes(space, t);
    check_triples_denominators(space);
    const Index plan = triples_plan(space, n);
    Counter counter(plan, memory_limit);
    finite(t, "amplitude");
    if (plan == 0) {
        return {};
    }
    const Counter::Charge reference(counter, held_bytes(space)), held(counter, held_bytes(t));
    TriplesParts<Scalar> r = Triples<Scalar>(space, backend, t, observer, counter).run();
    r.peak_bytes = counter.peak();
    return r;
}

namespace {

template <RealScalar Real> bool has_excitation(const ReferenceSpace<Real>& space) {
    return std::ranges::any_of(spins, [&](Spin s) {
        const auto [o, v] = space.spin(s).counts();
        return o > 0 && v > 0;
    });
}

template <RealScalar Real>
MemoryNeed check_run(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                     const SolverOptions<Real>& options) {
    const Index n = backend.basis_size();
    if (space.closed_shell) {
        check_denominators(ClosedShell<Real>(space), space.gap_limit);
    } else {
        check_denominators(SpinBlocks<Real>(space), space.gap_limit);
    }
    check_triples_denominators(space);
    finite(space.reference_energy, "reference energy");
    MemoryNeed need{0, triples_plan(space, n)};
    if (has_excitation(space)) {
        const OrbitalCounts alpha = space.spin(Spin::alpha).counts(),
                            beta = space.spin(Spin::beta).counts();
        need.ccsd_bytes = (space.closed_shell ? plan_closed_shell(n, alpha, options.diis_size)
                                              : plan_spin_blocks(n, alpha, beta, options.diis_size))
                              .bytes(element_bytes<Real>());
    }
    if (std::max(need.ccsd_bytes, need.triples_bytes) > options.memory_limit) {
        throw Error(ErrorKind::invalid_input,
                    "CCSD needs " + std::to_string(need.ccsd_bytes) + " bytes, the triples need " +
                        std::to_string(need.triples_bytes) + " and the limit is " +
                        std::to_string(options.memory_limit),
                    "cc.memory_mib");
    }
    return need;
}

} // namespace

template <RealScalar Real>
MemoryNeed check_triples(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                         const SolverOptions<Real>& options) {
    check_options(options);
    check_space(space, backend.basis_size());
    return check_run(space, backend, options);
}

template <RealScalar Real>
TriplesCorrection<Real>
triples(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
        const Solution<Real>& solution, const SolverOptions<Real>& options) {
    check_options(options);
    check_space(space, backend.basis_size());
    check_amplitudes(space, solution.amplitudes);
    // What identifies the solution comes before its quality.
    const auto& rows = solution.history;
    const bool excitation = has_excitation(space);
    require(rows.empty() || excitation, "cc triples: iterations without an excitation");
    require(rows.empty() || solution.energy.total() == rows.back().correlation_energy,
            "cc triples: the energy is not that of the last evaluation");
    require(solution.total_energy == Real(space.reference_energy + solution.energy.total()),
            "cc triples: the solution belongs to another reference");
    // A solution made by other means has no rows, and is not known to converge.
    if (excitation &&
        (rows.empty() || !rows.back().energy_change || !(rows.back().residual < options.residual) ||
         !(math::abs(*rows.back().energy_change) < options.energy_change))) {
        std::string last;
        if (!rows.empty()) {
            const auto& change = rows.back().energy_change;
            last = ": " +
                   (change ? "energy change " + shown(*change) + " hartree, " : std::string()) +
                   "residual " + shown(rows.back().residual) + " hartree";
        }
        throw Error(ErrorKind::not_converged,
                    "CCSD(T) needs converged CCSD amplitudes; those given do not meet the "
                    "thresholds" +
                        last);
    }
    const MemoryNeed need = check_run(space, backend, options);
    const auto parts =
        evaluate_triples<Real>(space, backend, solution.amplitudes, options.memory_limit, {});
    const Real total = solution.total_energy + parts.correction;
    finite(total, "total energy");
    return {parts.correction,   parts.connected, parts.singles, parts.fock, total,
            need.triples_bytes, parts.peak_bytes};
}

} // namespace detail

template <RealScalar Real>
CorrectedSolution<Real>
solve_with_triples(const ScfReference<Real>& reference, const WorkingGroup<Real>& group,
                   const ContractionBackend<Real>& backend, const SolverOptions<Real>& options) {
    const MemoryNeed need = detail::check_triples(reference.space, backend, options);
    Solution<Real> ccsd = solve(reference.space, backend, options);
    auto forbidden = check_forbidden(ccsd.amplitudes, reference, group);
    TriplesCorrection<Real> correction = detail::triples(reference.space, backend, ccsd, options);
    return {std::move(ccsd), std::move(forbidden), std::move(correction), need};
}

#define MAHOQC_CC_TRIPLES_OF(Scalar)                                                               \
    template detail::TriplesParts<Scalar> detail::evaluate_triples(                                \
        const ReferenceSpace<Scalar>&, const ContractionBackend<Scalar>&,                          \
        const Amplitudes<Scalar>&, Index, const TriplesObserver<Scalar>&);                         \
    template Index detail::triples_plan(const ReferenceSpace<Scalar>&, Index);
#define MAHOQC_CC_TRIPLES(Real)                                                                    \
    MAHOQC_CC_TRIPLES_OF(Real)                                                                     \
    template MemoryNeed detail::check_triples(                                                     \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const SolverOptions<Real>&); \
    template TriplesCorrection<Real> detail::triples(                                              \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const Solution<Real>&,       \
        const SolverOptions<Real>&);                                                               \
    template CorrectedSolution<Real> solve_with_triples(                                           \
        const ScfReference<Real>&, const WorkingGroup<Real>&, const ContractionBackend<Real>&,     \
        const SolverOptions<Real>&);

MAHOQC_CC_TRIPLES(std::type_identity_t<Binary32>)
MAHOQC_CC_TRIPLES(std::type_identity_t<Binary64>)
MAHOQC_CC_TRIPLES_OF(std::type_identity_t<ComplexBinary32>)
MAHOQC_CC_TRIPLES_OF(std::type_identity_t<ComplexBinary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_TRIPLES(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_TRIPLES(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
