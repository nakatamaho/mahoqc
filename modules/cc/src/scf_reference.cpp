#include "mahoqc/cc/scf_reference.hpp"

#include "mahoqc/cc/contraction.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/posthf/reference.hpp"

#include <algorithm>
#include <string>
#include <type_traits>

namespace mahoqc::cc {
namespace {

using linalg::Matrix, linalg::Vector;
using posthf::ReferenceStatus;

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

// The orbitals of one spin as the SCF gives them; the occupied ones are first.
template <RealScalar Real> struct Orbitals {
    const Matrix<Real>& c;
    const Vector<Real>& energies;
    const Matrix<Real>& fock; // over AO functions
    Index occupied;
};

template <RealScalar Real>
void check_shapes(const scf::ScfProblem<Real>& p, const scf::ScfOptions<Real>& o,
                  const scf::ScfResult<Real>& r) {
    const Index k = p.overlap.rows(), n = r.coefficients.columns();
    const bool uhf = o.method == scf::Method::uhf;
    const auto square = [k](const auto& m) { return m.rows() == k && m.columns() == k; };
    const auto orbitals = [&](const Matrix<Real>& c, const Vector<Real>& e) {
        return c.rows() == k && c.columns() == n && e.size() == n;
    };
    const Index pairs = detail::product(k, k);
    fits(k > 0 && n > 0 && n <= k && square(p.overlap) && square(p.kinetic) &&
         square(p.attraction) && p.eri_shape == std::array<Index, 4>{k, k, k, k} &&
         std::ssize(p.eri) == detail::product(pairs, pairs));
    fits(p.n_alpha == r.n_alpha && p.n_beta == r.n_beta && std::min(p.n_alpha, p.n_beta) >= 0 &&
         std::max(p.n_alpha, p.n_beta) <= n && (uhf || p.n_alpha == p.n_beta));
    fits(!r.restricted_open && r.unrestricted.has_value() == uhf && square(r.density) &&
         orbitals(r.coefficients, r.orbital_energies));
    if (uhf) {
        const auto& u = r.unrestricted.value();
        fits(square(u.density_alpha) && square(u.density_beta) &&
             orbitals(u.coefficients_beta, u.orbital_energies_beta));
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

// 32 K e / (1 - K e), the allowance of M4 for K functions.
template <RealScalar Real> Real metric_allowance(Index k) {
    const Real x = math::from_integer<Real>(k) * scalar_traits<Real>::epsilon();
    const Real value = Real(32) * x / (Real(1) - x);
    if (!(x < Real(1)) || !(value < Real(1) / Real(4))) {
        failure("too many functions for the metric check in this scalar type");
    }
    return value;
}

template <RealScalar Real> Matrix<Real> columns(const Matrix<Real>& c, Index from, Index to) {
    Matrix<Real> m(c.rows(), to - from);
    for (Index p = from; p < to; ++p) {
        for (Index mu = 0; mu < c.rows(); ++mu) {
            m(mu, p - from) = c(mu, p);
        }
    }
    return m;
}

// The Frobenius norm of f_ia without loss of range.
template <RealScalar Real> Real coupling(const Matrix<Real>& f, Index occupied) {
    Real largest(0), sum(0);
    const auto each = [&](auto&& action) {
        for (Index a = occupied; a < f.columns(); ++a) {
            for (Index i = 0; i < occupied; ++i) {
                action(f(i, a));
            }
        }
    };
    each([&](const Real& x) { largest = math::max(largest, Real(math::abs(x))); });
    if (largest == Real(0)) {
        return largest;
    }
    each([&](const Real& x) {
        const Real y = x / largest;
        sum += y * y;
    });
    return Real(largest * math::sqrt(sum));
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

template <RealScalar Real>
ScfReference<Real> make_reference(const scf::ScfProblem<Real>& p, const scf::ScfOptions<Real>& o,
                                  const scf::ScfResult<Real>& r, Formulation formulation) {
    const bool closed = resolve(formulation, o.method) == Formulation::closed_shell;
    if (o.method != scf::Method::rhf && o.method != scf::Method::uhf) {
        throw Error(ErrorKind::unsupported, "CCSD needs an RHF or UHF reference");
    }
    check_shapes(p, o, r);
    const Index k = p.overlap.rows(), n = r.coefficients.columns();
    const Real e = scalar_traits<Real>::epsilon(), rough = Real(8) * math::sqrt(e);
    ScfReference<Real> out;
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
    checks.metric_limit = metric_allowance<Real>(k);
    for (std::size_t s = 0; s < 2; ++s) {
        const std::string name = std::string(spin_names[s]) + "metric defect";
        const auto metric = posthf::metric_defect<Real>(
            s == 1 && u ? u->coefficients_beta : r.coefficients, p.overlap);
        measured(metric.status, name);
        checks.metric[s] = metric.value;
        demand(metric.value <= checks.metric_limit, name, metric.value, "at most",
               checks.metric_limit);
    }

    // The spin densities; half of the total density for RHF.
    Matrix<Real> half;
    if (!u) {
        half = r.density.clone();
        for (Index j = 0; j < k; ++j) {
            for (Index i = 0; i < k; ++i) {
                half(i, j) /= Real(2);
            }
        }
    }
    const auto fock =
        fock_of<Real>(p, o, {u ? &u->density_alpha : &half, u ? &u->density_beta : &half});
    const std::array<Orbitals<Real>, 2> spins{
        Orbitals<Real>{r.coefficients, r.orbital_energies, fock.alpha, p.n_alpha},
        Orbitals<Real>{u ? u->coefficients_beta : r.coefficients,
                       u ? u->orbital_energies_beta : r.orbital_energies, fock.beta, p.n_beta}};

    Real scale(1);
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& [c, energies, f, occupied] = spins[s];
        for (Index q = 0; q < n; ++q) {
            finite(energies(q), std::string(spin_names[s]) + "orbital energy");
            scale = math::max(scale, Real(math::abs(energies(q))));
        }
        const auto defect = posthf::energy_defect<Real>(c, f, energies);
        measured(defect.status, std::string(spin_names[s]) + "Fock matrix");
        checks.defect[s] = defect.value;
    }
    checks.resolution = rough * scale;
    const Real gap_limit =
        math::max(checks.resolution, Real(Real(4) * math::max(checks.defect[0], checks.defect[1])));
    finite(gap_limit, "limit of the gaps"); // also if no gap is compared
    for (std::size_t s = 0; s < 2; ++s) {
        const std::string name = std::string(spin_names[s]) + "gap";
        const auto gap = posthf::reference_gap<Real>(spins[s].energies, spins[s].occupied);
        measured(gap.status, name);
        checks.gap[s] = gap.value;
        if (gap.value) {
            demand(*gap.value > gap_limit, name, *gap.value, "above", gap_limit);
        }
    }

    using enum linalg::Transpose;
    out.space.closed_shell = closed;
    for (std::size_t s = 0; s < (closed ? 1u : 2u); ++s) {
        const auto& [c, energies, f, occupied] = spins[s];
        SpinSpace<Real>& spin = out.space.spins[s];
        spin.occupied = columns(c, 0, occupied);
        spin.virtuals = columns(c, occupied, n);
        spin.energies = energies.clone();
        spin.frozen_density = Matrix<Real>(k, k);
        Matrix<Real> right(k, n);
        spin.fock = Matrix<Real>(n, n);
        linalg::multiply(none, none, Real(1), f, c, Real(0), right);
        linalg::multiply(transpose, none, Real(1), c, right, Real(0), spin.fock);
        for (Index q = 0; q < n; ++q) {
            finite(spin.fock(q, q), std::string(spin_names[s]) + "Fock matrix");
            scale = math::max(scale, Real(math::abs(spin.fock(q, q))));
        }
        checks.stationarity[s] = coupling(spin.fock, occupied);
    }
    if (closed) {
        checks.stationarity[1] = checks.stationarity[0];
    }
    checks.stationarity_limit = rough * scale;
    for (std::size_t s = 0; s < 2; ++s) {
        demand(checks.stationarity[s] <= checks.stationarity_limit,
               std::string(spin_names[s]) + "occupied-virtual Fock block", checks.stationarity[s],
               "at most", checks.stationarity_limit);
    }

    out.space.reference_energy = r.total;
    out.space.gap_limit = gap_limit;
    out.one_body = Matrix<Real>(k, k);
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) {
            out.one_body(i, j) = p.kinetic(i, j) + p.attraction(i, j);
            finite(out.one_body(i, j), "one-electron integral");
        }
    }
    return out;
}

#define MAHOQC_CC_REFERENCE(Real)                                                                  \
    template ScfReference<Real> make_reference(const scf::ScfProblem<Real>&,                       \
                                               const scf::ScfOptions<Real>&,                       \
                                               const scf::ScfResult<Real>&, Formulation);

MAHOQC_CC_REFERENCE(std::type_identity_t<Binary32>)
MAHOQC_CC_REFERENCE(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_REFERENCE(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_REFERENCE(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
