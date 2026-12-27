#include "mahoqc/posthf/spin_reference.hpp"
#include "checks.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/posthf/open_shell.hpp"
#include "rank.hpp"

// The checks of the energy on its reference, for the energy and the densities alike. Order,
// limits and texts: docs/design/mp2.md, "Reference checks" and "Step 2: energy".
namespace mahoqc::posthf {
namespace {
using namespace detail;
using linalg::Matrix;
using linalg::Vector;

// The MP2 texts for a status of a reference measurement.
void measured(ReferenceStatus status, const char* entry, const char* result) {
    mapping(status != ReferenceStatus::inconsistent);
    if (status != ReferenceStatus::measured)
        failure(std::string("nonfinite ") +
                (status == ReferenceStatus::nonfinite_entry ? entry : result));
}

template <RealScalar R> void validate(const Mp2Reference<R>& ref, Mp2ReferenceValues<R>& out) {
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

template <RealScalar R> void metric_gate(const scf::ScfResult<R>& s, Mp2ReferenceValues<R>& out) {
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
template <RealScalar R> void gap_gate(Mp2ReferenceValues<R>& out, const R& scale) {
    out.resolution = R(8) * math::sqrt(scalar_traits<R>::epsilon()) * scale;
    out.gap = math::max<R>(out.resolution, R(4) * out.canonical_defect);
    finite(out.gap, "gap gate");
}

// RHF and UHF: the checks of M6, and the orbitals of the SCF as they are.
template <RealScalar R>
std::vector<SpinOrbitals<R>> canonical(const Mp2Reference<R>& ref, Mp2ReferenceValues<R>& out) {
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
    auto f = scf::spin_fock<R>(p, ref.options.method, u ? u->density_alpha : half,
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
    std::vector<SpinOrbitals<R>> sets;
    const auto keep = [&](const Matrix<R>& c, const Vector<R>& e, std::size_t labels,
                          Matrix<R> density, Matrix<R> physical, Index occupied) {
        SpinOrbitals<R> set;
        set.coefficients = c.clone();
        set.energies = e.clone();
        set.labels = s.labels[labels];
        set.fock = over_orbitals<R>(physical, c);
        set.density = std::move(density);
        set.fock_ao = std::move(physical);
        set.occupied = occupied;
        sets.push_back(std::move(set));
    };
    keep(s.coefficients, s.orbital_energies, 0, u ? u->density_alpha.clone() : std::move(half),
         std::move(f.alpha), p.n_alpha);
    if (u)
        keep(u->coefficients_beta, u->orbital_energies_beta, 1, u->density_beta.clone(),
             std::move(f.beta), p.n_beta);
    return sets;
}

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
std::vector<SpinOrbitals<R>> semicanonical(const Mp2Reference<R>& ref, Mp2ReferenceValues<R>& out) {
    const auto& p = ref.problem;
    const auto& s = ref.result;
    const auto& density = s.restricted_open.value();
    const std::array<Index, 2> occupied{p.n_alpha, p.n_beta};
    mapping(s.orbital_energies.size() == s.coefficients.columns());
    Mp2OpenShell<R>& open = out.open_shell.emplace();
    metric_gate(s, out);
    open.metric.fill(metric<R>(s.coefficients, p.overlap, out.metric, "alpha")); // of both spins

    auto physical = scf::spin_fock<R>(p, ref.options.method, density.density_alpha,
                                      density.density_beta, ref.adapted != nullptr);
    const std::array<Matrix<R>*, 2> fock{&physical.alpha, &physical.beta};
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
    std::vector<SpinOrbitals<R>> sets;
    open.scale = open.stationarity_scale;
    for (std::size_t spin = 0; spin < 2; ++spin) {
        const std::string name = std::string(spin_names[spin]) + " semicanonical ";
        SemicanonicalSpin<R> step =
            semicanonical_spin<R>(s.coefficients, *fock[spin], f[spin], p.overlap, species,
                                  s.labels[0], occupied[spin], name + "step");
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
        SpinOrbitals<R> set;
        set.rotation = std::move(step.rotation);
        set.coefficients = std::move(step.coefficients);
        set.energies = std::move(step.energies);
        set.labels = std::move(step.labels);
        set.fock = std::move(step.fock);
        set.density = (spin == 0 ? density.density_alpha : density.density_beta).clone();
        set.fock_ao = std::move(*fock[spin]);
        set.occupied = occupied[spin];
        sets.push_back(std::move(set));
    }
    out.canonical_defect = math::max(open.reduction[0], open.reduction[1]);
    gap_gate(out, open.scale);
    return sets;
}

template <RealScalar R>
void boundary(Mp2Selection<R>& sel, const SpinOrbitals<R>& set, const R& gate, const char* name) {
    const Vector<R>& e = set.energies;
    const Index occ = set.occupied;
    sel.active_virtual = e.size() - occ;
    const auto found = reference_gap<R>(e, occ);
    measured(found.status, "orbital energy", "reference gap");
    sel.gap = found.value;
    if (sel.gap && *sel.gap <= gate)
        failure(std::string(name) + " reference gap=" + format_decimal(*sel.gap) + " must exceed " +
                format_decimal(gate));
}

template <RealScalar R>
void freeze(Mp2Selection<R>& sel, SpinOrbitals<R>& set, Index count, const R& gate,
            const char* name) {
    sel.active_occupied = set.occupied - count;
    auto core = select_core<R>(set.energies, set.occupied, count, set.labels);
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
    set.frozen = sel.frozen;
    for (Index i = 0; i < set.occupied; ++i)
        if (!std::ranges::binary_search(set.frozen, i))
            set.active.push_back(i);
}

} // namespace

template <RealScalar R>
SpinReference<R> make_spin_reference(const Mp2Reference<R>& ref, Index frozen) {
    const auto& p = ref.problem;
    const auto& s = ref.result;
    if (frozen < 0 || frozen > std::min(p.n_alpha, p.n_beta))
        throw Error(ErrorKind::invalid_input, "MP2 frozen count outside spin populations",
                    "mp2.frozen_core");
    SpinReference<R> out;
    Mp2ReferenceValues<R>& values = out.measured;
    validate(ref, values);
    const bool open = ref.options.method == scf::Method::rohf;
    out.method = ref.options.method;
    out.spin_summed = out.method == scf::Method::rhf;
    out.spins = open ? semicanonical(ref, values) : canonical(ref, values);
    if (open)
        out.common = {s.coefficients.clone(), s.labels[0], p.n_beta, p.n_alpha - p.n_beta,
                      s.coefficients.columns() - p.n_alpha};
    const std::array<Mp2Selection<R>*, 2> selected{&values.alpha, &values.beta};
    boundary(values.alpha, out.spins.front(), values.gap, "alpha");
    boundary(values.beta, out.spins.back(), values.gap, "beta");
    for (std::size_t spin = 0; spin < out.spins.size(); ++spin) {
        // f_ia of a spin comes before its core, as in cc; its norm waits for the singles.
        if (open) {
            const auto coupling =
                occupied_virtual_norm<R>(out.spins[spin].fock, out.spins[spin].occupied);
            finite_elements(coupling);
            values.open_shell->fock_coupling[spin] = coupling.value;
        }
        freeze(*selected[spin], out.spins[spin], frozen, values.gap, spin_names[spin]);
    }
    if (out.spin_summed)
        values.beta = values.alpha;
    return out;
}

template <RealScalar R> using Builder = SpinReference<R>(const Mp2Reference<R>&, Index);
template Builder<Binary32> make_spin_reference<Binary32>;
template Builder<Binary64> make_spin_reference<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template Builder<Binary128> make_spin_reference<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Builder<MultiPrecision> make_spin_reference<MultiPrecision>;
#endif
} // namespace mahoqc::posthf
