#include "mahoqc/cc/scf_reference.hpp"
#include "mahoqc/cc/gradient_reference.hpp"

#include "mahoqc/cc/contraction.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/posthf/open_shell.hpp"
#include "mahoqc/posthf/reference.hpp"

#include <algorithm>
#include <iterator>
#include <string>
#include <type_traits>

namespace mahoqc::cc {
namespace {

using linalg::ConstMatrixView, linalg::Matrix, linalg::Vector;
using posthf::ReferenceDefect, posthf::ReferenceStatus;

constexpr std::array<const char*, 2> spin_names{"alpha ", "beta "};

[[noreturn]] void failure(const std::string& message) {
    throw Error(ErrorKind::numerical_failure, "CCSD reference: " + message);
}
void fits(bool ok) { detail::require(ok, "cc reference: inconsistent SCF data"); }

template <RealScalar Real> void finite(const Real& x, const std::string& what) {
    if (!math::is_finite(x)) {
        failure("nonfinite " + what);
    }
}
void measured(ReferenceStatus status, const std::string& what) {
    fits(status != ReferenceStatus::inconsistent);
    if (status != ReferenceStatus::measured) {
        failure("nonfinite " + what);
    }
}
// The norm of a block of f. One that is not finite although the elements are is left to
// the comparison with its limit.
template <RealScalar Real> Real block_norm(const ReferenceDefect<Real>& block) {
    if (block.status != ReferenceStatus::nonfinite_result) {
        measured(block.status, "Fock matrix");
    }
    return block.value;
}
template <RealScalar Real>
void demand(bool ok, const std::string& what, const Real& value, const char* relation,
            const Real& limit) {
    finite(value, what);
    finite(limit, "limit of the " + what);
    if (!ok) {
        failure(what + ' ' + format_decimal(value) + " must be " + relation + ' ' +
                format_decimal(limit));
    }
}

template <RealScalar Real>
std::vector<scf::SpeciesBlock> species_blocks(const symmetry::Adaptation<Real>* adapted) {
    std::vector<scf::SpeciesBlock> blocks;
    if (adapted) {
        for (const auto& b : adapted->blocks) {
            blocks.push_back({b.dimension, b.copies, b.offset, b.paired});
        }
    }
    return blocks;
}

template <RealScalar Real>
void check_shapes(const scf::ScfProblem<Real>& p, const scf::ScfOptions<Real>& o,
                  const scf::ScfResult<Real>& r, const WorkingGroup<Real>& group) {
    const Index k = p.overlap.rows(), n = r.coefficients.columns();
    const bool uhf = o.method == scf::Method::uhf, rohf = o.method == scf::Method::rohf;
    const auto square = [k](const auto& m) { return m.rows() == k && m.columns() == k; };
    const auto orbitals = [&](const Matrix<Real>& c, const Vector<Real>& e) {
        return c.rows() == k && c.columns() == n && e.size() == n;
    };
    const Index pairs = detail::product(k, k);
    fits(k > 0 && n > 0 && n <= k && square(p.overlap) && square(p.kinetic) &&
         square(p.attraction) && r.overlap_eigenvalues.size() == k &&
         p.eri_shape == std::array<Index, 4>{k, k, k, k} &&
         std::ssize(p.eri) == detail::product(pairs, pairs));
    fits(p.n_alpha == r.n_alpha && p.n_beta == r.n_beta && std::min(p.n_alpha, p.n_beta) >= 0 &&
         std::max(p.n_alpha, p.n_beta) <= n &&
         (uhf || p.n_alpha == p.n_beta || (rohf && p.n_alpha > p.n_beta)));
    fits(r.restricted_open.has_value() == rohf && r.unrestricted.has_value() == uhf &&
         square(r.density) && orbitals(r.coefficients, r.orbital_energies));
    if (uhf) {
        const auto& u = r.unrestricted.value();
        fits(square(u.density_alpha) && square(u.density_beta) &&
             orbitals(u.coefficients_beta, u.orbital_energies_beta));
    }
    if (rohf) {
        fits(square(r.restricted_open->density_alpha) && square(r.restricted_open->density_beta));
    }
    fits(bool(group.adapted) == bool(group.catalogue));
    const auto blocks = species_blocks(group.adapted);
    for (std::size_t s = 0; s < 2; ++s) {
        const bool labelled = group.adapted && (s == 0 || uhf);
        fits(std::ssize(r.labels[s]) == (labelled ? n : 0));
        // Closed, open and virtual for ROHF, where the classes are mixed later.
        const std::array<Index, 2> boundaries{uhf && s == 1 ? p.n_beta : p.n_alpha,
                                              rohf ? p.n_beta : 0};
        fits(!labelled || scf::whole_copies(blocks, r.labels[s], boundaries));
    }
    // Numbers of the SCF that are not finite are no mismatch.
    for (const Real* x :
         {&p.nuclear_repulsion, &r.nuclear_repulsion, &o.overlap_eigenvalue, &r.cutoff, &r.total}) {
        finite(*x, "SCF constant or energy");
    }
    fits(r.cutoff == o.overlap_eigenvalue && r.nuclear_repulsion == p.nuclear_repulsion);
    fits(r.history.size() >= 2 && std::ssize(r.history) <= o.max_iterations);
    Index number = 0;
    for (const auto& row : r.history) {
        fits(row.iteration == ++number && row.energy_change.has_value() == (number > 1));
        finite(row.total_energy, "SCF history");
        finite(row.max_residual, "SCF history");
        if (row.energy_change) {
            finite(*row.energy_change, "SCF history");
        }
        fits(row.max_residual >= Real(0));
    }
    fits(r.history.back().total_energy == r.total);
}

// The Fock matrices of spin densities that are finite. SCF accepted the integrals,
// so that a refusal of them means that they are not those of the result.
template <RealScalar Real>
scf::SpinFock<Real> fock_of(const scf::ScfProblem<Real>& p, const scf::ScfOptions<Real>& o,
                            const std::array<const Matrix<Real>*, 2>& density) {
    for (std::size_t s = 0; s < 2; ++s) {
        for (Index j = 0; j < density[s]->columns(); ++j) {
            for (Index i = 0; i < density[s]->rows(); ++i) {
                finite((*density[s])(i, j), std::string(spin_names[s]) + "density");
            }
        }
    }
    try {
        return scf::spin_fock<Real>(p, o.method, *density[0], *density[1], bool(o.prepare));
    } catch (const Error& error) {
        fits(error.kind() != ErrorKind::invalid_input);
        throw;
    }
}

template <RealScalar Real> Real metric_allowance(const scf::ScfResult<Real>& r) {
    const auto limit = scf::metric_limit<Real>(r);
    if (!limit) {
        failure("the overlap spectrum gives no metric limit in this scalar type");
    }
    return *limit;
}

// 32 K e / (1 - K e), the allowance of M4 for K functions. metric_allowance has shown
// that it is below 1/4. The reduction of f is measured over orthonormal orbitals, where
// the condition number of the overlap has no place.
template <RealScalar Real> Real reduction_allowance(Index k) {
    const Real x = math::from_integer<Real>(k) * scalar_traits<Real>::epsilon();
    return Real(32) * x / (Real(1) - x);
}

// The orbitals of one spin that the space is made from, f over them and, for ROHF, their
// rotation from the common ones.
template <RealScalar Real> struct Final {
    Matrix<Real> c, f;
    Index occupied;
    Matrix<Real> rotation{};
};

// The active part of the reference and what it was made from. The second element of `spins`
// is empty for RHF.
template <RealScalar Real> struct Built {
    ScfReference<Real> active;
    std::array<Final<Real>, 2> spins;
    scf::SpinFock<Real> physical; // over the basis functions
    Matrix<Real> half;            // of the density, RHF only
};

template <RealScalar Real> Real largest_diagonal(const Matrix<Real>& f, std::size_t s, Real scale) {
    for (Index q = 0; q < f.columns(); ++q) {
        finite(f(q, q), std::string(spin_names[s]) + "Fock matrix");
        scale = math::max(scale, Real(math::abs(f(q, q))));
    }
    return scale;
}
template <RealScalar Real> Real largest_energy(const Vector<Real>& e, std::size_t s, Real scale) {
    for (Index q = 0; q < e.size(); ++q) {
        finite(e(q), std::string(spin_names[s]) + "orbital energy");
        scale = math::max(scale, Real(math::abs(e(q))));
    }
    return scale;
}

// d, g and the gaps of both spins, from the defects and L.
template <RealScalar Real>
Real check_gaps(ReferenceChecks<Real>& checks, const std::array<const Vector<Real>*, 2>& energies,
                const std::array<Index, 2>& occupied) {
    checks.resolution = Real(Real(8) * math::sqrt(scalar_traits<Real>::epsilon())) * checks.scale;
    const Real gap_limit =
        math::max(checks.resolution, Real(Real(4) * math::max(checks.defect[0], checks.defect[1])));
    finite(gap_limit, "limit of the gaps"); // also if no gap is compared
    for (std::size_t s = 0; s < 2; ++s) {
        const std::string name = std::string(spin_names[s]) + "gap";
        const posthf::ReferenceGap<Real> gap =
            posthf::reference_gap<Real>(*energies[s], occupied[s]);
        measured(gap.status, name);
        checks.gap[s] = gap.value;
        if (gap.value) {
            demand(*gap.value > gap_limit, name, *gap.value, "above", gap_limit);
        }
    }
    return gap_limit;
}

template <RealScalar Real>
void demand_stationary(ReferenceChecks<Real>& checks, const std::array<const char*, 2>& blocks) {
    checks.stationarity_limit =
        Real(Real(8) * math::sqrt(scalar_traits<Real>::epsilon())) * checks.stationarity_scale;
    const auto one = [&](const std::string& name, const Real& value) {
        demand(value <= checks.stationarity_limit, name, value, "at most",
               checks.stationarity_limit);
    };
    for (std::size_t s = 0; s < 2; ++s) {
        one(std::string(spin_names[s]) + blocks[s], checks.stationarity[s]);
    }
    if (checks.stationarity_sum) {
        one("sum of the alpha and beta closed-virtual Fock blocks", *checks.stationarity_sum);
    }
}

// CC-EQ-027 for one spin with the tests that follow it. f is that of the SCF orbitals and
// is replaced.
template <RealScalar Real>
void semicanonical_step(std::size_t s, const Matrix<Real>& scf_orbitals, const Matrix<Real>& fock,
                        ConstMatrixView<Real> overlap, const std::vector<scf::OrbitalLabel>& labels,
                        const symmetry::Adaptation<Real>* adapted, Final<Real>& spin,
                        SpinOrbitals<Real>& orbitals, ReferenceChecks<Real>& checks) {
    const std::string name = spin_names[s];
    posthf::SemicanonicalSpin<Real> step = posthf::semicanonical_spin<Real>(
        scf_orbitals, fock, spin.f, overlap, species_blocks(adapted), labels, spin.occupied,
        name + "semicanonical step");

    typename ReferenceChecks<Real>::Semicanonical& after = checks.semicanonical.value();
    const std::string of_metric = name + "metric defect after the semicanonical step";
    measured(step.metric.status, of_metric);
    after.metric[s] = step.metric.value;
    demand(after.metric[s] <= checks.metric_limit, of_metric, after.metric[s], "at most",
           checks.metric_limit);
    checks.defect[s] = block_norm(step.reduction);
    // The scale itself is tested: the limit of a NaN would be that of 1.
    after.reduction_limit[s] = math::is_finite(step.block_norm)
                                   ? Real(reduction_allowance<Real>(scf_orbitals.rows()) *
                                          math::max(Real(1), step.block_norm))
                                   : step.block_norm;
    demand(checks.defect[s] <= after.reduction_limit[s], name + "semicanonical reduction defect",
           checks.defect[s], "at most", after.reduction_limit[s]);
    spin.c = std::move(step.coefficients);
    spin.f = std::move(step.fock);
    spin.rotation = std::move(step.rotation);
    orbitals.energies = std::move(step.energies);
    orbitals.labels = std::move(step.labels);
}

// Step 5 for one spin.
template <RealScalar Real>
void freeze(std::size_t s, Index occupied, Index count, const Real& gap_limit,
            SpinOrbitals<Real>& orbitals, ReferenceChecks<Real>& checks) {
    auto core = posthf::select_core<Real>(orbitals.energies, occupied, count, orbitals.labels);
    const std::string name = std::string(spin_names[s]) + "frozen core of " + std::to_string(count);
    measured(core.status, name);
    if (core.splits_copy) {
        throw Error(ErrorKind::invalid_input, "CCSD reference: " + name + " splits a symmetry copy",
                    "cc.frozen_core");
    }
    if (core.gap && !(*core.gap > gap_limit)) {
        throw Error(ErrorKind::invalid_input,
                    "CCSD reference: " + name + ": gap " + format_decimal(*core.gap) +
                        " must be above " + format_decimal(gap_limit),
                    "cc.frozen_core");
    }
    checks.freeze_gap[s] = core.gap;
    orbitals.frozen = std::move(core.frozen);
    for (Index p = 0; p < orbitals.energies.size(); ++p) {
        if (!std::ranges::binary_search(orbitals.frozen, p)) {
            orbitals.active.push_back(p);
        }
    }
}

template <RealScalar Real>
SpinSpace<Real> active_space(const Final<Real>& spin, const SpinOrbitals<Real>& orbitals) {
    const auto& [c, f, occupied, rotation] = spin;
    const Index k = c.rows(), m = std::ssize(orbitals.active);
    const Index o = occupied - std::ssize(orbitals.frozen);
    const auto number = [&](Index p) { return orbitals.active[static_cast<std::size_t>(p)]; };
    SpinSpace<Real> out;
    out.occupied = Matrix<Real>(k, o);
    out.virtuals = Matrix<Real>(k, m - o);
    out.fock = Matrix<Real>(m, m);
    out.energies = Vector<Real>(m);
    for (Index q = 0; q < m; ++q) {
        out.energies(q) = orbitals.energies(number(q));
        for (Index p = 0; p < m; ++p) {
            out.fock(p, q) = f(number(p), number(q));
        }
        for (Index mu = 0; mu < k; ++mu) {
            (q < o ? out.occupied(mu, q) : out.virtuals(mu, q - o)) = c(mu, number(q));
        }
    }
    out.frozen_density = Matrix<Real>(k, k); // CC-EQ-006
    for (const Index i : orbitals.frozen) {
        for (Index mu = 0; mu < k; ++mu) {
            for (Index nu = 0; nu < k; ++nu) {
                out.frozen_density(nu, mu) += c(nu, i) * c(mu, i);
            }
        }
    }
    return out;
}

template <RealScalar Real>
Built<Real> build(const scf::ScfProblem<Real>& p, const scf::ScfOptions<Real>& o,
                  const scf::ScfResult<Real>& r, Formulation formulation, Index frozen_core,
                  const WorkingGroup<Real>& group) {
    const bool closed = resolve(formulation, o.method) == Formulation::closed_shell;
    check_shapes(p, o, r, group);
    check_frozen_core(frozen_core, p.n_alpha, p.n_beta);
    const Index k = p.overlap.rows();
    Built<Real> built;
    ScfReference<Real>& out = built.active;
    ReferenceChecks<Real>& checks = out.checks;

    const auto reached = posthf::achieved_convergence<Real>(r.history);
    fits(reached.has_value());
    const auto defaults = scf::default_options<Real>();
    checks.energy_change = reached->energy_change;
    checks.energy_change_limit = math::min(o.energy_change, defaults.energy_change);
    demand(checks.energy_change < checks.energy_change_limit, "SCF energy change",
           checks.energy_change, "below", checks.energy_change_limit);
    checks.orbital_gradient = reached->residual;
    checks.orbital_gradient_limit = math::min(o.orbital_gradient, defaults.orbital_gradient);
    demand(checks.orbital_gradient < checks.orbital_gradient_limit, "SCF orbital gradient",
           checks.orbital_gradient, "below", checks.orbital_gradient_limit);

    const auto& u = r.unrestricted;
    const auto& open = r.restricted_open;
    const std::array<const Matrix<Real>*, 2> scf_orbitals{&r.coefficients, u ? &u->coefficients_beta
                                                                             : &r.coefficients};
    const std::array<Index, 2> occupied{p.n_alpha, p.n_beta};
    checks.metric_limit = metric_allowance<Real>(r);
    for (std::size_t s = 0; s < 2; ++s) {
        const std::string name = std::string(spin_names[s]) + "metric defect";
        const posthf::ReferenceDefect<Real> metric =
            posthf::metric_defect<Real>(*scf_orbitals[s], p.overlap);
        measured(metric.status, name);
        checks.metric[s] = metric.value;
        demand(metric.value <= checks.metric_limit, name, metric.value, "at most",
               checks.metric_limit);
    }

    // The spin densities; half of the total density for RHF.
    Matrix<Real>& half = built.half;
    if (!u && !open) {
        half = r.density.clone();
        for (Index j = 0; j < k; ++j) {
            for (Index i = 0; i < k; ++i) {
                half(i, j) /= Real(2);
            }
        }
    }
    built.physical = fock_of<Real>(p, o,
                                   {u ? &u->density_alpha : (open ? &open->density_alpha : &half),
                                    u ? &u->density_beta : (open ? &open->density_beta : &half)});
    const std::array<const Matrix<Real>*, 2> fock{&built.physical.alpha, &built.physical.beta};
    // The orbitals of beta are those of alpha for RHF, and are not made twice.
    const std::size_t sets = u || open ? 2 : 1;
    std::array<Final<Real>, 2>& spins = built.spins;
    const auto pointers = [&]() -> std::array<const Vector<Real>*, 2> {
        return {&out.orbitals[0].energies, &out.orbitals[1].energies};
    };
    const auto coupling = [&](std::size_t s) -> Real {
        return block_norm(posthf::occupied_virtual_norm<Real>(spins[s].f, spins[s].occupied));
    };
    if (open) {
        checks.stationarity_scale = Real(1);
        for (std::size_t s = 0; s < 2; ++s) {
            spins[s].f = posthf::over_orbitals<Real>(*fock[s], r.coefficients);
            spins[s].occupied = occupied[s];
        }
        const auto blocks = posthf::open_shell_blocks<Real>(spins[0].f, spins[1].f, p.n_alpha,
                                                            p.n_beta); // CC-EQ-026
        for (std::size_t s = 0; s < 2; ++s) {
            measured(blocks.diagonal[s].status, std::string(spin_names[s]) + "Fock matrix");
            checks.stationarity_scale =
                math::max(checks.stationarity_scale, blocks.diagonal[s].value);
        }
        checks.stationarity = {block_norm(blocks.alpha_open_virtual),
                               block_norm(blocks.beta_closed_open)};
        checks.stationarity_sum = block_norm(blocks.closed_virtual_sum);
        demand_stationary(checks, {"open-virtual Fock block", "closed-open Fock block"});
        checks.semicanonical.emplace();
        checks.scale = checks.stationarity_scale;
        for (std::size_t s = 0; s < 2; ++s) {
            semicanonical_step<Real>(s, r.coefficients, *fock[s], p.overlap, r.labels[0],
                                     group.adapted, spins[s], out.orbitals[s], checks);
            checks.scale = largest_energy(out.orbitals[s].energies, s, checks.scale);
        }
        out.space.gap_limit = check_gaps<Real>(checks, pointers(), occupied);
    } else {
        checks.scale = Real(1);
        for (std::size_t s = 0; s < 2; ++s) {
            const std::size_t source = s < sets ? s : 0;
            out.orbitals[s].energies =
                (source == 1 ? u->orbital_energies_beta : r.orbital_energies).clone();
            out.orbitals[s].labels = r.labels[source];
            checks.scale = largest_energy(out.orbitals[s].energies, s, checks.scale);
            const posthf::ReferenceDefect<Real> defect =
                posthf::energy_defect<Real>(*scf_orbitals[s], *fock[s], out.orbitals[s].energies);
            measured(defect.status, std::string(spin_names[s]) + "Fock matrix");
            checks.defect[s] = defect.value;
        }
        out.space.gap_limit = check_gaps<Real>(checks, pointers(), occupied);
        checks.stationarity_scale = checks.scale;
        for (std::size_t s = 0; s < sets; ++s) {
            spins[s] = {scf_orbitals[s]->clone(),
                        posthf::over_orbitals<Real>(*fock[s], *scf_orbitals[s]),
                        occupied[s],
                        {}};
            checks.stationarity_scale = largest_diagonal(spins[s].f, s, checks.stationarity_scale);
            checks.stationarity[s] = coupling(s);
        }
        if (sets == 1) {
            checks.stationarity[1] = checks.stationarity[0];
        }
        demand_stationary(checks, {"occupied-virtual Fock block", "occupied-virtual Fock block"});
    }
    for (std::size_t s = 0; s < 2; ++s) {
        checks.fock_coupling[s] = s < sets ? coupling(s) : checks.fock_coupling[0];
        freeze<Real>(s, occupied[s], frozen_core, out.space.gap_limit, out.orbitals[s], checks);
    }
    out.space.closed_shell = closed;
    for (std::size_t s = 0; s < (closed ? 1u : 2u); ++s) {
        out.space.spins[s] = active_space(spins[s < sets ? s : 0], out.orbitals[s]);
    }

    out.space.reference_energy = r.total;
    out.one_body = Matrix<Real>(k, k);
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) {
            out.one_body(i, j) = p.kinetic(i, j) + p.attraction(i, j);
            finite(out.one_body(i, j), "one-electron integral");
        }
    }
    return built;
}

} // namespace

Formulation resolve(Formulation requested, scf::Method method) {
    using enum Formulation;
    const bool restricted = method == scf::Method::rhf;
    if (requested == closed_shell && !restricted) {
        throw Error(ErrorKind::invalid_input, "closed-shell CCSD needs an RHF reference",
                    "cc.formulation");
    }
    return requested == automatic ? (restricted ? closed_shell : spin_orbital) : requested;
}

void check_frozen_core(Index count, Index n_alpha, Index n_beta) {
    const Index most = std::min(n_alpha, n_beta);
    if (count < 0 || count > most) {
        throw Error(ErrorKind::invalid_input,
                    "frozen core of " + std::to_string(count) + " orbitals is not in 0 to " +
                        std::to_string(most),
                    "cc.frozen_core");
    }
}

template <RealScalar Real>
ScfReference<Real> make_reference(const scf::ScfProblem<Real>& p, const scf::ScfOptions<Real>& o,
                                  const scf::ScfResult<Real>& r, Formulation formulation,
                                  Index frozen_core, const WorkingGroup<Real>& group) {
    return std::move(build<Real>(p, o, r, formulation, frozen_core, group).active);
}

template <RealScalar Real>
GradientReference<Real>
make_gradient_reference(const scf::ScfProblem<Real>& p, const scf::ScfOptions<Real>& o,
                        const scf::ScfResult<Real>& r, Formulation formulation, Index frozen_core,
                        const WorkingGroup<Real>& group) {
    Built<Real> all = build<Real>(p, o, r, formulation, frozen_core, group);
    GradientReference<Real> out{std::move(all.active), {}};
    posthf::SpinReference<Real>& full = out.full;
    full.method = o.method;
    full.spin_summed = o.method == scf::Method::rhf;
    if (r.restricted_open) {
        full.common = {r.coefficients.clone(), r.labels[0], p.n_beta, p.n_alpha - p.n_beta,
                       r.coefficients.columns() - p.n_alpha};
    }
    const auto density = [&](std::size_t s) -> Matrix<Real> {
        if (full.spin_summed) {
            return std::move(all.half);
        }
        const auto& u = r.unrestricted;
        const auto& open = r.restricted_open;
        return (s == 0 ? (u ? u->density_alpha : open->density_alpha)
                       : (u ? u->density_beta : open->density_beta))
            .clone();
    };
    const std::array<Matrix<Real>*, 2> fock{&all.physical.alpha, &all.physical.beta};
    for (std::size_t s = 0; s < (full.spin_summed ? 1U : 2U); ++s) {
        Final<Real>& from = all.spins[s];
        const SpinOrbitals<Real>& orbitals = out.active.orbitals[s];
        posthf::SpinOrbitals<Real> spin;
        spin.rotation = std::move(from.rotation);
        spin.coefficients = std::move(from.c);
        spin.energies = orbitals.energies.clone();
        spin.labels = orbitals.labels;
        spin.fock = std::move(from.f);
        spin.density = density(s);
        spin.fock_ao = std::move(*fock[s]);
        spin.occupied = from.occupied;
        spin.frozen = orbitals.frozen;
        std::ranges::copy_if(orbitals.active, std::back_inserter(spin.active),
                             [&](Index i) { return i < from.occupied; });
        full.spins.push_back(std::move(spin));
    }
    full.measured.gap = out.active.space.gap_limit;
    full.measured.orbital_gradient = out.active.checks.orbital_gradient_limit;
    return out;
}

#define MAHOQC_CC_REFERENCE(Real)                                                                  \
    template ScfReference<Real> make_reference(                                                    \
        const scf::ScfProblem<Real>&, const scf::ScfOptions<Real>&, const scf::ScfResult<Real>&,   \
        Formulation, Index, const WorkingGroup<Real>&);                                            \
    template GradientReference<Real> make_gradient_reference(                                      \
        const scf::ScfProblem<Real>&, const scf::ScfOptions<Real>&, const scf::ScfResult<Real>&,   \
        Formulation, Index, const WorkingGroup<Real>&);

MAHOQC_CC_REFERENCE(std::type_identity_t<Binary32>)
MAHOQC_CC_REFERENCE(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_REFERENCE(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_REFERENCE(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
