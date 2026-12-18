#include "energy.hpp"
#include "mahoqc/linalg/operations.hpp"
#include <numeric>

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

template <RealScalar R> void validate(const Mp2Reference<R>& ref, Mp2Result<R>& out) {
    const auto& [p, s, o, adapted, catalogue] = ref;
    if (o.method != scf::Method::rhf && o.method != scf::Method::uhf)
        throw Error(ErrorKind::unsupported, "MP2 requires RHF or UHF", "method.name");
    const Index k = p.overlap.rows(), n = s.coefficients.columns();
    const bool uhf = o.method == scf::Method::uhf;
    mapping(k >= n && n > 0 && !s.restricted_open && uhf == bool(s.unrestricted) &&
            (uhf || p.n_alpha == p.n_beta) && s.n_alpha == p.n_alpha && s.n_beta == p.n_beta &&
            std::min(p.n_alpha, p.n_beta) >= 0 && std::max(p.n_alpha, p.n_beta) <= n &&
            bool(o.prepare) == bool(adapted) && bool(adapted) == bool(catalogue) &&
            (uhf || s.labels[1].empty()) && s.overlap_eigenvalues.size() == k &&
            s.history.size() >= 2 && std::ssize(s.history) <= o.max_iterations);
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
    achieved("energy change", math::abs(*last.energy_change), out.energy_change);
    achieved("orbital gradient", last.max_residual, out.orbital_gradient);
}

// Frobenius defect in the retained MO frame. Scale before squaring so that
// neither tiny diagnostics nor a large (finite) entry lose their range.
template <RealScalar R>
R defect(const Matrix<R>& c, linalg::ConstMatrixView<R> op, const Vector<R>* energies = nullptr) {
    using enum linalg::Transpose;
    const Index n = c.columns();
    Matrix<R> temp(c.rows(), n), mo(n, n);
    linalg::multiply(none, none, R(1), op, c, R(0), temp);
    linalg::multiply(transpose, none, R(1), c, temp, R(0), mo);
    R scale = 0;
    for (Index j = 0; j < n; ++j) {
        mo(j, j) -= energies ? (*energies)(j) : R(1);
        for (Index i = 0; i < n; ++i) {
            finite(mo(i, j), "MO defect");
            scale = math::max(scale, math::abs(mo(i, j)));
        }
    }
    if (scale == 0)
        return R(0);
    R sum = 0;
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < n; ++i) {
            const R x = mo(i, j) / scale;
            sum += x * x;
        }
    const R norm = scale * math::sqrt(sum);
    finite(norm, "defect norm");
    return norm;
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
    out.metric = allowance<R>(k);
    R scale = 1;
    auto spin = [&](const Matrix<R>& c, const Matrix<R>& physical, const Vector<R>& e,
                    const char* name) {
        mapping(e.size() == n);
        for (Index i = 0; i < n; ++i) {
            finite(e(i), "orbital energy");
            scale = math::max(scale, math::abs(e(i)));
        }
        const R metric = defect<R>(c, p.overlap);
        if (metric > out.metric)
            failure(std::string(name) + " metric=" + format_decimal(metric) +
                    " gate=" + format_decimal(out.metric));
        out.canonical_defect = math::max(out.canonical_defect, defect<R>(c, physical, &e));
    };
    spin(s.coefficients, f.alpha, s.orbital_energies, "alpha");
    if (u)
        spin(u->coefficients_beta, f.beta, u->orbital_energies_beta, "beta");
    out.resolution = R(8) * math::sqrt(scalar_traits<R>::epsilon()) * scale;
    out.gap = math::max<R>(out.resolution, R(4) * out.canonical_defect);
    finite(out.gap, "gap gate");
}

template <RealScalar R>
void boundary(Mp2Selection<R>& sel, const Vector<R>& e, Index occ, const R& gate,
              const char* name) {
    sel.active_virtual = e.size() - occ;
    if (!occ || !sel.active_virtual)
        return;
    R high = e(0), low = e(occ);
    for (Index i = 1; i < occ; ++i)
        high = std::max(high, e(i));
    for (Index a = occ + 1; a < e.size(); ++a)
        low = std::min(low, e(a));
    sel.gap = low - high;
    finite(*sel.gap, "reference gap");
    if (*sel.gap <= gate)
        failure(std::string(name) + " reference gap=" + format_decimal(*sel.gap) + " must exceed " +
                format_decimal(gate));
}

template <RealScalar R>
void freeze(Mp2Selection<R>& sel, const Vector<R>& e, Index occ, Index count, const R& gate,
            const char* name, const std::vector<scf::OrbitalLabel>& labels) {
    sel.active_occupied = occ - count;
    if (!count)
        return;
    auto& ids = sel.frozen;
    ids.resize(static_cast<std::size_t>(occ));
    std::iota(ids.begin(), ids.end(), Index(0));
    std::stable_sort(ids.begin(), ids.end(), [&](Index l, Index r) { return e(l) < e(r); });
    const auto cut = static_cast<std::size_t>(count);
    if (count < occ) {
        sel.freeze_gap = e(ids[cut]) - e(ids[cut - 1]);
        finite(*sel.freeze_gap, "freeze gap");
        const std::string where = std::string(name) + " frozen boundary " + std::to_string(count);
        if (!labels.empty()) {
            mapping(std::ssize(labels) == e.size());
            std::vector<bool> frozen(ids.size());
            for (std::size_t i = 0; i < cut; ++i)
                frozen[static_cast<std::size_t>(ids[i])] = true;
            for (std::size_t i = 1; i < ids.size(); ++i)
                if (labels[i].row && frozen[i] != frozen[i - 1])
                    throw Error(ErrorKind::invalid_input, where + " splits a symmetry copy",
                                "mp2.frozen_core");
        }
        if (*sel.freeze_gap <= gate)
            throw Error(ErrorKind::invalid_input,
                        where + " gap=" + format_decimal(*sel.freeze_gap) + " must exceed " +
                            format_decimal(gate),
                        "mp2.frozen_core");
    }
    ids.resize(cut);
    std::sort(ids.begin(), ids.end());
}

template <RealScalar R> struct Sum {
    R value{}, correction{};
    void push(const R& term) {
        const R y = term - correction, next = value + y;
        correction = (next - value) - y;
        finite(next, "energy sum");
        finite(correction, "energy compensation");
        value = next;
    }
};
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
    gates(ref, out);
    const auto& u = s.unrestricted;
    const auto& ea = s.orbital_energies;
    const auto& eb = u ? u->orbital_energies_beta : ea;
    boundary(out.alpha, ea, p.n_alpha, out.gap, "alpha");
    boundary(out.beta, eb, p.n_beta, out.gap, "beta");
    freeze(out.alpha, ea, p.n_alpha, frozen, out.gap, "alpha", s.labels[0]);
    if (u)
        freeze(out.beta, eb, p.n_beta, frozen, out.gap, "beta", s.labels[1]);
    else
        out.beta = out.alpha;
    if (adapted) {
        out.frame = allowance<R>(std::max(p.overlap.rows(), product(2, ea.size())));
        out.leakage = out.metric * math::sqrt(math::from_integer<R>(ea.size()));
    }
    auto gather = [&](const Matrix<R>& c, Index occ, const Mp2Selection<R>& sel, std::size_t spin) {
        try {
            return slices<R>(p.overlap, c, occ, sel.frozen, adapted, s.labels[spin]);
        } catch (const Error& err) {
            throw Error(err.kind(), std::string(spin ? "beta: " : "alpha: ") + err.what(),
                        err.location());
        }
    };
    auto alpha = gather(s.coefficients, p.n_alpha, out.alpha, 0);
    SpinSlices<R> beta;
    if (u)
        beta = gather(u->coefficients_beta, p.n_beta, out.beta, 1);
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
    const auto blocks = stream<R>(p.eri, alpha, u ? &beta : nullptr, ranks, payload, visit);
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
    out.beta_beta = u ? merge(Task::bb, beta.holes) : out.alpha_alpha;
    out.opposite_spin = merge(Task::ab, alpha.holes);
    out.same_spin = out.alpha_alpha + out.beta_beta;
    out.correlation = out.same_spin + out.opposite_spin;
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
