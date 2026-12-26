#include "energy.hpp"
#include "mahoqc/posthf/open_shell.hpp"

namespace mahoqc::posthf {
namespace detail {
namespace {
using linalg::Matrix;
using linalg::Vector;

[[noreturn]] void failure(const std::string& message) {
    throw Error(ErrorKind::numerical_failure, "MP2 " + message);
}

template <RealScalar R> void finite(const R& x, const char* what) {
    if (!math::is_finite(x))
        failure(std::string("nonfinite ") + what);
}

// The MP2 texts for a status of a reference measurement.
void measured(ReferenceStatus status, const char* entry, const char* result) {
    mapping(status != ReferenceStatus::inconsistent);
    if (status != ReferenceStatus::measured)
        failure(std::string("nonfinite ") +
                (status == ReferenceStatus::nonfinite_entry ? entry : result));
}

template <RealScalar R> void validate(const Mp2Reference<R>& ref, Mp2Result<R>& out) {
    const auto& [p, s, o, adapted, catalogue] = ref;
    const Index k = p.overlap.rows(), n = s.coefficients.columns();
    const bool uhf = o.method == scf::Method::uhf, rohf = o.method == scf::Method::rohf;
    mapping(k >= n && n > 0 && rohf == bool(s.restricted_open) && uhf == bool(s.unrestricted) &&
            (uhf || p.n_alpha == p.n_beta || (rohf && p.n_alpha > p.n_beta)) &&
            s.n_alpha == p.n_alpha && s.n_beta == p.n_beta && std::min(p.n_alpha, p.n_beta) >= 0 &&
            std::max(p.n_alpha, p.n_beta) <= n && bool(o.prepare) == bool(adapted) &&
            bool(adapted) == bool(catalogue) && (uhf || s.labels[1].empty()) &&
            s.overlap_eigenvalues.size() == k && s.history.size() >= 2 &&
            std::ssize(s.history) <= o.max_iterations);
    const Index pairs = product(k, k);
    mapping(p.eri_shape == std::array<Index, 4>{k, k, k, k} &&
            std::ssize(p.eri) == product(pairs, pairs));
    for (const R& x : p.eri)
        finite(x, "AO repulsion");
    auto matrix = [&](linalg::ConstMatrixView<R> m, Index cols, const char* name) {
        mapping(m.rows() == k && m.columns() == cols);
        for (Index j = 0; j < cols; ++j)
            for (Index i = 0; i < k; ++i)
                finite(m(i, j), name);
    };
    matrix(p.overlap, k, "overlap");
    matrix(p.kinetic, k, "kinetic");
    matrix(p.attraction, k, "attraction");
    matrix(s.coefficients, n, "alpha coefficients");
    matrix(s.density, k, "density");
    if (uhf) {
        const auto& u = s.unrestricted.value();
        matrix(u.density_alpha, k, "alpha density");
        matrix(u.density_beta, k, "beta density");
        matrix(u.coefficients_beta, n, "beta coefficients");
        finite(u.spin_squared, "spin diagnostic");
    }
    if (rohf) {
        const auto& open = s.restricted_open.value();
        matrix(open.density_alpha, k, "alpha density");
        matrix(open.density_beta, k, "beta density");
        finite(open.spin_squared, "spin diagnostic");
    }
    for (Index i = 0; i < k; ++i)
        finite(s.overlap_eigenvalues(i), "overlap eigenvalue");
    for (const R& x :
         {s.total, s.one_electron, s.two_electron, s.nuclear_repulsion, p.nuclear_repulsion,
          s.cutoff, o.overlap_eigenvalue, o.energy_change, o.orbital_gradient})
        finite(x, "reference scalar");
    mapping(s.cutoff == o.overlap_eigenvalue && s.nuclear_repulsion == p.nuclear_repulsion &&
            o.energy_change > 0 && o.orbital_gradient > 0);
    Index step = 0;
    for (const auto& row : s.history) {
        ++step;
        finite(row.total_energy, "history energy");
        finite(row.max_residual, "history residual");
        mapping(row.iteration == step && bool(row.energy_change) == (step > 1) &&
                row.max_residual >= 0);
        if (row.energy_change)
            finite(*row.energy_change, "history change");
    }
    const auto& last = s.history.back();
    mapping(last.total_energy == s.total);
    const auto defaults = scf::default_options<R>();
    out.energy_change = std::min(o.energy_change, defaults.energy_change);
    out.orbital_gradient = std::min(o.orbital_gradient, defaults.orbital_gradient);
    auto achieved = [](const char* name, const R& value, const R& gate) {
        if (!(value < gate))
            failure(std::string("achieved ") + name + "=" + format_decimal(value) +
                    " must be below " + format_decimal(gate));
    };
    const auto reached = achieved_convergence<R>(s.history);
    mapping(reached.has_value());
    achieved("energy change", reached->energy_change, out.energy_change);
    achieved("orbital gradient", reached->residual, out.orbital_gradient);
}

template <RealScalar R> void metric_gate(const scf::ScfResult<R>& s, Mp2Result<R>& out) {
    const auto limit = scf::metric_limit<R>(s);
    if (!limit)
        failure("reference: the overlap spectrum gives no metric limit in this scalar type");
    out.metric = *limit;
}

template <RealScalar R> R defect(const ReferenceDefect<R>& found) {
    measured(found.status, "MO defect", "defect norm");
    return found.value;
}

template <RealScalar R>
R metric(const Matrix<R>& c, linalg::ConstMatrixView<R> overlap, const R& gate, const char* name) {
    const R value = defect(metric_defect<R>(c, overlap));
    if (value > gate)
        failure(std::string(name) + " metric=" + format_decimal(value) +
                " gate=" + format_decimal(gate));
    return value;
}

// d and g from L and r.
template <RealScalar R> void gap_gate(Mp2Result<R>& out, const R& scale) {
    out.resolution = R(8) * math::sqrt(scalar_traits<R>::epsilon()) * scale;
    out.gap = math::max<R>(out.resolution, R(4) * out.canonical_defect);
    finite(out.gap, "gap gate");
}

template <RealScalar R> void gates(const Mp2Reference<R>& ref, Mp2Result<R>& out) {
    const auto& p = ref.problem;
    const auto& s = ref.result;
    const auto& u = s.unrestricted;
    const Index k = p.overlap.rows(), n = s.coefficients.columns();
    Matrix<R> half;
    if (!u) {
        half = s.density.clone();
        for (Index j = 0; j < k; ++j)
            for (Index i = 0; i < k; ++i) {
                half(i, j) /= R(2);
                if (half(i, j) == 0 && s.density(i, j) != 0)
                    failure("RHF density range loss");
            }
    }
    const auto f = scf::spin_fock<R>(p, ref.options.method, u ? u->density_alpha : half,
                                     u ? u->density_beta : half, ref.adapted != nullptr);
    metric_gate(s, out);
    R scale = 1;
    auto spin = [&](const Matrix<R>& c, const Matrix<R>& physical, const Vector<R>& e,
                    const char* name) {
        mapping(e.size() == n);
        for (Index i = 0; i < n; ++i) {
            finite(e(i), "orbital energy");
            scale = math::max(scale, math::abs(e(i)));
        }
        metric<R>(c, p.overlap, out.metric, name);
        out.canonical_defect =
            math::max(out.canonical_defect, defect(energy_defect<R>(c, physical, e)));
    };
    spin(s.coefficients, f.alpha, s.orbital_energies, "alpha");
    if (u)
        spin(u->coefficients_beta, f.beta, u->orbital_energies_beta, "beta");
    gap_gate(out, scale);
}

constexpr std::array<const char*, 2> spin_names{"alpha", "beta"};

// An element of f that is not finite, whatever block it is in: the text of cc.
template <RealScalar R> void finite_elements(const ReferenceDefect<R>& block) {
    mapping(block.status != ReferenceStatus::inconsistent);
    if (block.status == ReferenceStatus::nonfinite_entry)
        failure("nonfinite Fock matrix");
}

// A measured norm of the ROHF reference and its inclusive limit. A norm can overflow
// although every element is finite, so it is tested here and not where it was measured.
template <RealScalar R>
R at_most(const ReferenceDefect<R>& found, const R& limit, const std::string& what) {
    mapping(found.status != ReferenceStatus::inconsistent);
    if (found.status != ReferenceStatus::measured)
        failure("nonfinite " + what);
    if (!math::is_finite(limit))
        failure("nonfinite limit of the " + what);
    if (!(found.value <= limit))
        failure(what + "=" + format_decimal(found.value) + " must be at most " +
                format_decimal(limit));
    return found.value;
}

// The reference of ROHF: CC-EQ-026 in the SCF orbitals, then the semicanonical orbitals
// CC-EQ-027 of both spins with their checks, d and g. The order is that of
// docs/design/mp2.md, "Step 2: energy", 2 to 5 without the gaps.
template <RealScalar R>
std::array<SemicanonicalSpin<R>, 2> semicanonical(const Mp2Reference<R>& ref, Mp2Result<R>& out) {
    const auto& p = ref.problem;
    const auto& s = ref.result;
    const auto& density = s.restricted_open.value();
    const std::array<Index, 2> occupied{p.n_alpha, p.n_beta};
    mapping(s.orbital_energies.size() == s.coefficients.columns());
    Mp2OpenShell<R>& open = out.open_shell.emplace();
    metric_gate(s, out);
    open.metric.fill(metric<R>(s.coefficients, p.overlap, out.metric, "alpha")); // of both spins

    const auto physical = scf::spin_fock<R>(p, ref.options.method, density.density_alpha,
                                            density.density_beta, ref.adapted != nullptr);
    const std::array<const Matrix<R>*, 2> fock{&physical.alpha, &physical.beta};
    std::array<Matrix<R>, 2> f;
    for (std::size_t spin = 0; spin < 2; ++spin)
        f[spin] = over_orbitals<R>(*fock[spin], s.coefficients);
    const auto blocks = open_shell_blocks<R>(f[0], f[1], p.n_alpha, p.n_beta);
    open.stationarity_scale = 1;
    for (std::size_t spin = 0; spin < 2; ++spin) {
        mapping(blocks.diagonal[spin].status != ReferenceStatus::inconsistent);
        if (blocks.diagonal[spin].status != ReferenceStatus::measured)
            failure(std::string("nonfinite ") + spin_names[spin] + " Fock matrix");
        open.stationarity_scale = math::max(open.stationarity_scale, blocks.diagonal[spin].value);
    }
    open.stationarity_limit =
        R(8) * math::sqrt(scalar_traits<R>::epsilon()) * open.stationarity_scale;
    // As in cc, the elements of all blocks come before the first norm is compared.
    for (const auto* block :
         {&blocks.alpha_open_virtual, &blocks.beta_closed_open, &blocks.closed_virtual_sum})
        finite_elements(*block);
    open.stationarity = {
        at_most(blocks.alpha_open_virtual, open.stationarity_limit,
                "alpha open-virtual Fock block"),
        at_most(blocks.beta_closed_open, open.stationarity_limit, "beta closed-open Fock block")};
    open.stationarity_sum = at_most(blocks.closed_virtual_sum, open.stationarity_limit,
                                    "sum of the alpha and beta closed-virtual Fock blocks");

    std::vector<scf::SpeciesBlock> species;
    if (ref.adapted)
        for (const auto& b : ref.adapted->blocks)
            species.push_back({b.dimension, b.copies, b.offset, b.paired});
    std::array<SemicanonicalSpin<R>, 2> steps;
    open.scale = open.stationarity_scale;
    for (std::size_t spin = 0; spin < 2; ++spin) {
        const std::string name = std::string(spin_names[spin]) + " semicanonical ";
        steps[spin] = semicanonical_spin<R>(s.coefficients, *fock[spin], f[spin], p.overlap,
                                            species, s.labels[0], occupied[spin], name + "step");
        const SemicanonicalSpin<R>& step = steps[spin];
        open.semicanonical_metric[spin] = at_most(step.metric, out.metric, name + "metric defect");
        // The scale itself is tested: the limit of a NaN would be that of 1.
        const R relative = allowance<R>(p.overlap.rows());
        open.reduction_limit[spin] = math::is_finite(step.block_norm)
                                         ? R(relative * math::max(R(1), step.block_norm))
                                         : step.block_norm;
        open.reduction[spin] =
            at_most(step.reduction, open.reduction_limit[spin], name + "reduction defect");
        for (Index i = 0; i < step.energies.size(); ++i)
            open.scale = math::max(open.scale, math::abs(step.energies(i)));
        open.energies[spin] = step.energies.clone();
    }
    out.canonical_defect = math::max(open.reduction[0], open.reduction[1]);
    gap_gate(out, open.scale);
    return steps;
}

template <RealScalar R>
void boundary(Mp2Selection<R>& sel, const Vector<R>& e, Index occ, const R& gate,
              const char* name) {
    sel.active_virtual = e.size() - occ;
    const auto found = reference_gap<R>(e, occ);
    measured(found.status, "orbital energy", "reference gap");
    sel.gap = found.value;
    if (sel.gap && *sel.gap <= gate)
        failure(std::string(name) + " reference gap=" + format_decimal(*sel.gap) + " must exceed " +
                format_decimal(gate));
}

template <RealScalar R>
void freeze(Mp2Selection<R>& sel, const Vector<R>& e, Index occ, Index count, const R& gate,
            const char* name, const std::vector<scf::OrbitalLabel>& labels) {
    sel.active_occupied = occ - count;
    auto core = select_core<R>(e, occ, count, labels);
    measured(core.status, "orbital energy", "freeze gap");
    if (core.gap) {
        const std::string where = std::string(name) + " frozen boundary " + std::to_string(count);
        if (core.splits_copy)
            throw Error(ErrorKind::invalid_input, where + " splits a symmetry copy",
                        "mp2.frozen_core");
        if (*core.gap <= gate)
            throw Error(ErrorKind::invalid_input,
                        where + " gap=" + format_decimal(*core.gap) + " must exceed " +
                            format_decimal(gate),
                        "mp2.frozen_core");
    }
    sel.freeze_gap = core.gap;
    sel.frozen = std::move(core.frozen);
}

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
template <RealScalar R>
R singles(const SemicanonicalSpin<R>& spin, const std::vector<Index>& frozen, const R& gate,
          const char* name) {
    Sum<R> sum;
    for (Index i = 0; i < spin.occupied; ++i) {
        if (std::ranges::binary_search(frozen, i))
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
} // namespace

template <RealScalar R>
Mp2Result<R> evaluate(const Mp2Reference<R>& ref, Index frozen, Payload& payload,
                      const Audit* audit) {
    const auto& [p, s, o, adapted, catalogue] = ref;
    if (frozen < 0 || frozen > std::min(p.n_alpha, p.n_beta))
        throw Error(ErrorKind::invalid_input, "MP2 frozen count outside spin populations",
                    "mp2.frozen_core");
    Mp2Result<R> out;
    validate(ref, out);
    const auto& u = s.unrestricted;
    const bool open = o.method == scf::Method::rohf;
    std::array<SemicanonicalSpin<R>, 2> steps; // ROHF only
    if (open)
        steps = semicanonical(ref, out);
    else
        gates(ref, out);
    // Two sets of orbitals except for RHF.
    const bool two = u || open;
    const auto& ca = open ? steps[0].coefficients : s.coefficients;
    const auto& cb = open ? steps[1].coefficients : u ? u->coefficients_beta : ca;
    const auto& ea = open ? steps[0].energies : s.orbital_energies;
    const auto& eb = open ? steps[1].energies : u ? u->orbital_energies_beta : ea;
    const auto& la = open ? steps[0].labels : s.labels[0];
    const auto& lb = open ? steps[1].labels : s.labels[1];
    boundary(out.alpha, ea, p.n_alpha, out.gap, "alpha");
    boundary(out.beta, eb, p.n_beta, out.gap, "beta");
    // f_ia of a spin comes before its core, as in cc; the norm waits for the singles.
    std::array<ReferenceDefect<R>, 2> coupling;
    const auto couple = [&](std::size_t spin) {
        if (open) {
            coupling[spin] = occupied_virtual_norm<R>(steps[spin].fock, steps[spin].occupied);
            finite_elements(coupling[spin]);
        }
    };
    couple(0);
    freeze(out.alpha, ea, p.n_alpha, frozen, out.gap, "alpha", la);
    couple(1);
    if (two)
        freeze(out.beta, eb, p.n_beta, frozen, out.gap, "beta", lb);
    else
        out.beta = out.alpha;
    if (adapted) {
        out.frame = allowance<R>(std::max(p.overlap.rows(), product(2, ea.size())));
        // The caller hands over the adaptation of this same overlap, whose metric limit is that
        // of out.metric; zero, for hand-made adaptations, leaves the arithmetic limit.
        out.leakage = math::max(allowance<R>(p.overlap.rows()), adapted->metric) *
                      math::sqrt(math::from_integer<R>(ea.size()));
    }
    auto gather = [&](const Matrix<R>& c, Index occ, const Mp2Selection<R>& sel, std::size_t spin) {
        try {
            return slices<R>(p.overlap, c, occ, sel.frozen, adapted, spin ? lb : la);
        } catch (const Error& err) {
            throw Error(err.kind(), std::string(spin ? "beta: " : "alpha: ") + err.what(),
                        err.location());
        }
    };
    auto alpha = gather(ca, p.n_alpha, out.alpha, 0);
    SpinSlices<R> beta;
    if (two)
        beta = gather(cb, p.n_beta, out.beta, 1);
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
    if (open) { // MP2-EQ-013,014
        Mp2OpenShell<R>& rohf = out.open_shell.value();
        const std::array<const Mp2Selection<R>*, 2> selected{&out.alpha, &out.beta};
        for (std::size_t spin = 0; spin < 2; ++spin) {
            rohf.spin_singles[spin] =
                singles(steps[spin], selected[spin]->frozen, out.gap, spin_names[spin]);
            const std::string block =
                std::string(spin_names[spin]) + " occupied-virtual Fock block";
            measured(coupling[spin].status, block.c_str(), block.c_str());
            rohf.fock_coupling[spin] = coupling[spin].value;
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
} // namespace detail

template <RealScalar R> Mp2Result<R> mp2(const Mp2Reference<R>& ref, const Mp2Options& options) {
    detail::Payload payload{detail::memory_bytes(options.memory_mib)};
    return detail::evaluate(ref, options.frozen_core, payload);
}

template <RealScalar R> using Energy = Mp2Result<R>(const Mp2Reference<R>&, const Mp2Options&);
template Energy<Binary32> mp2<Binary32>;
template Energy<Binary64> mp2<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template Energy<Binary128> mp2<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Energy<MultiPrecision> mp2<MultiPrecision>;
#endif
} // namespace mahoqc::posthf
