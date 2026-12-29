#include "energy.hpp"
#include "checks.hpp"
#include "densities.hpp"
#include "mahoqc/posthf/spin_reference.hpp"

namespace mahoqc::posthf {
namespace detail {
namespace {
template <RealScalar R> struct Sum {
    R value{}, correction{};
    void add(const R& term) {
        const R y = term - correction, next = value + y;
        correction = (next - value) - y;
        value = next;
    }
    void push(const R& term) {
        add(term);
        finite(value, "energy sum");
        finite(correction, "energy compensation");
    }
};

// MP2-EQ-013 for one spin: every active pair, whatever its species and rows are.
template <RealScalar R> R singles(const SpinOrbitals<R>& spin, const R& gate, const char* name) {
    Sum<R> sum;
    for (Index i = 0; i < spin.occupied; ++i) {
        if (std::ranges::binary_search(spin.frozen, i))
            continue;
        for (Index a = spin.occupied; a < spin.energies.size(); ++a) {
            sum.add(single_contribution<R>(spin.energies(a) - spin.energies(i), gate,
                                           spin.fock(i, a), name, i, a));
            if (!math::is_finite(sum.value) || !math::is_finite(sum.correction))
                failure(std::string("singles: nonfinite sum, ") + name +
                        " (i,a)=" + std::to_string(i) + "," + std::to_string(a));
        }
    }
    return sum.value;
}

template <RealScalar R>
SpinSlices<R> gather(const Mp2Reference<R>& ref, const SpinReference<R>& spins, std::size_t spin) {
    const SpinOrbitals<R>& set = spins.spins[spin];
    try {
        return slices<R>(ref.problem.overlap, set.coefficients, set.occupied, set.frozen,
                         ref.adapted, set.labels);
    } catch (const Error& err) {
        throw Error(err.kind(), std::string(spin ? "beta: " : "alpha: ") + err.what(),
                    err.location());
    }
}

// The vectors of ROHF can only be moved or cloned. The bindings name every member, so that a new
// one is not forgotten here.
template <RealScalar R> Mp2ReferenceValues<R> copy(const Mp2ReferenceValues<R>& from) {
    const auto& [alpha, beta, defect, energy_change, orbital_gradient, resolution, gap, metric,
                 open_shell] = from;
    Mp2ReferenceValues<R> out{alpha,      beta, defect, energy_change, orbital_gradient,
                              resolution, gap,  metric, std::nullopt};
    if (open_shell) {
        const auto& [singles, spin_singles, scf_metric, semicanonical_metric, stationarity, sum,
                     stationarity_scale, limit, reduction, reduction_limit, scale, coupling,
                     energies] = *open_shell;
        out.open_shell = Mp2OpenShell<R>{singles,
                                         spin_singles,
                                         scf_metric,
                                         semicanonical_metric,
                                         stationarity,
                                         sum,
                                         stationarity_scale,
                                         limit,
                                         reduction,
                                         reduction_limit,
                                         scale,
                                         coupling,
                                         {energies[0].clone(), energies[1].clone()}};
    }
    return out;
}

// Whether the parts of `spins` fit together and belong to `ref`; nothing is read before.
template <RealScalar R>
void require_reference(const Mp2Reference<R>& ref, const SpinReference<R>& spins) {
    const std::vector<SpinCounts> count = spin_counts(spins);
    mapping(spins.method == ref.options.method && count.front().occupied == ref.problem.n_alpha &&
            count.back().occupied == ref.problem.n_beta);
}

// The energy of a reference that has been checked; `measured` is that of `spins`.
template <RealScalar R>
Mp2Result<R> energy(const Mp2Reference<R>& ref, const SpinReference<R>& spins,
                    Mp2ReferenceValues<R> measured, Payload& payload, const Audit* audit) {
    const auto& [p, s, o, adapted, catalogue] = ref;
    Mp2Result<R> out;
    static_cast<Mp2ReferenceValues<R>&>(out) = std::move(measured);
    const bool two = !spins.spin_summed;
    const auto &ea = spins.spins.front().energies, &eb = spins.spins.back().energies;
    if (adapted) {
        out.frame = allowance<R>(std::max(p.overlap.rows(), product(2, ea.size())));
        // The caller hands over the adaptation of this same overlap, whose metric limit is that
        // of out.metric; zero, for hand-made adaptations, leaves the arithmetic limit.
        out.leakage = math::max(allowance<R>(p.overlap.rows()), adapted->metric) *
                      math::sqrt(math::from_integer<R>(ea.size()));
    }
    auto alpha = gather(ref, spins, 0);
    SpinSlices<R> beta;
    if (two)
        beta = gather(ref, spins, 1);
    Ranks<R> ranks(adapted, catalogue);
    // Keep each first-hole reduction independent of the chosen streaming width.
    std::array<std::vector<Sum<R>>, 3> sums;
    for (auto& task : sums)
        task.resize(static_cast<std::size_t>(ea.size()));
    StreamVisitor<R> visit;
    if (audit && audit->edge)
        visit.edge = [&](Task task, const PairBlock<R>& edge) {
            audit->edge(task, edge.depth, edge.size);
        };
    visit.leaves = [&](const Leaves<R>& leaves) {
        const Task task = leaves.task;
        const auto& first = task == Task::bb ? eb : ea;
        const auto& second = task == Task::aa ? ea : eb;
        leaves.tuples([&](Index i, Index a, Index j, Index b, const R& direct, const R* exchange) {
            if (!out.denominator) {
                out.denominator = R(2) * out.gap;
                finite(*out.denominator, "denominator gate");
            }
            const R term = contribution<R>(first(a) - first(i), second(b) - second(j),
                                           *out.denominator, direct, exchange, task, i, a, j, b);
            sums[static_cast<std::size_t>(task)][static_cast<std::size_t>(i)].push(term);
            if (audit && audit->summed)
                audit->summed(task, i, a, j, b);
        });
    };
    const auto blocks = stream<R>(p.eri, alpha, two ? &beta : nullptr, ranks, payload, visit);
    out.plan = blocks.plan;
    out.candidates = blocks.candidates;
    out.forbidden = blocks.forbidden;
    out.transformed = blocks.transformed;
    if (ranks.character_factor() != 0)
        out.character_factor = ranks.character_factor();
    auto merge = [&](Task task, const Groups& groups) {
        Sum<R> result;
        for (const auto& group : groups)
            for (Index i : group.second)
                result.push(
                    sums[static_cast<std::size_t>(task)][static_cast<std::size_t>(i)].value);
        return result.value;
    };
    // MP2-EQ-006,007. Reuse exactly one RHF same-spin reduction.
    out.alpha_alpha = merge(Task::aa, alpha.holes);
    out.beta_beta = two ? merge(Task::bb, beta.holes) : out.alpha_alpha;
    out.opposite_spin = merge(Task::ab, alpha.holes);
    out.same_spin = out.alpha_alpha + out.beta_beta;
    out.correlation = out.same_spin + out.opposite_spin;
    if (out.open_shell) { // MP2-EQ-013,014
        Mp2OpenShell<R>& rohf = out.open_shell.value();
        for (std::size_t spin = 0; spin < 2; ++spin) {
            rohf.spin_singles[spin] = singles(spins.spins[spin], out.gap, spin_names[spin]);
            // The norm of f_ia can overflow although every element is finite.
            const std::string block =
                std::string(spin_names[spin]) + " occupied-virtual Fock block";
            finite(rohf.fock_coupling[spin], block.c_str());
        }
        rohf.singles = rohf.spin_singles[0] + rohf.spin_singles[1];
        finite(rohf.singles, "singles");
        out.correlation = out.correlation + rohf.singles;
    }
    out.total = s.total + out.correlation;
    finite(out.same_spin, "same spin");
    finite(out.correlation, "correlation");
    finite(out.total, "total");
    return out;
}
} // namespace

template <RealScalar R>
Mp2Result<R> evaluate(const Mp2Reference<R>& ref, Index frozen, Payload& payload,
                      const Audit* audit) {
    SpinReference<R> spins = make_spin_reference(ref, frozen);
    Mp2ReferenceValues<R> measured = std::move(spins.measured);
    return energy(ref, spins, std::move(measured), payload, audit);
}
} // namespace detail

template <RealScalar R> Mp2Result<R> mp2(const Mp2Reference<R>& ref, const Mp2Options& options) {
    detail::Payload payload{detail::memory_bytes(options.memory_mib)};
    return detail::evaluate(ref, options.frozen_core, payload);
}

template <RealScalar R>
Mp2Result<R> mp2(const Mp2Reference<R>& ref, const SpinReference<R>& spins, Index memory_mib) {
    detail::Payload payload{detail::memory_bytes(memory_mib)};
    detail::require_reference(ref, spins);
    return detail::energy(ref, spins, detail::copy(spins.measured), payload, nullptr);
}

template <RealScalar R>
Index plan_mp2_energy(const Mp2Reference<R>& ref, const SpinReference<R>& spins) {
    detail::require_reference(ref, spins);
    const bool two = !spins.spin_summed;
    const auto alpha = detail::gather(ref, spins, 0);
    detail::SpinSlices<R> beta;
    if (two)
        beta = detail::gather(ref, spins, 1);
    detail::Ranks<R> ranks(ref.adapted, ref.catalogue);
    return detail::least_bytes(alpha, two ? &beta : nullptr, ranks);
}

Index memory_limit_bytes(Index memory_mib) { return detail::memory_bytes(memory_mib); }

template <RealScalar R> using Minimum = Index(const Mp2Reference<R>&, const SpinReference<R>&);
template Minimum<Binary32> plan_mp2_energy<Binary32>;
template Minimum<Binary64> plan_mp2_energy<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template Minimum<Binary128> plan_mp2_energy<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Minimum<MultiPrecision> plan_mp2_energy<MultiPrecision>;
#endif
template <RealScalar R> using Energy = Mp2Result<R>(const Mp2Reference<R>&, const Mp2Options&);
template <RealScalar R>
using GivenEnergy = Mp2Result<R>(const Mp2Reference<R>&, const SpinReference<R>&, Index);
template Energy<Binary32> mp2<Binary32>;
template GivenEnergy<Binary32> mp2<Binary32>;
template Energy<Binary64> mp2<Binary64>;
template GivenEnergy<Binary64> mp2<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template Energy<Binary128> mp2<Binary128>;
template GivenEnergy<Binary128> mp2<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Energy<MultiPrecision> mp2<MultiPrecision>;
template GivenEnergy<MultiPrecision> mp2<MultiPrecision>;
#endif
} // namespace mahoqc::posthf
