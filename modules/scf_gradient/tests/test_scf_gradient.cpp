// Typed tests of the Hartree-Fock gradient (M5 part B), docs/verification/gradients.md,
// "B. Gradients" and "Implementation correctness", for every enabled scalar type:
//   - each component of RHF, UHF and ROHF gradients against fourth-order
//     central differences of the in-process SCF energies (the oracle of the
//     plan that does not share the gradient formula; GRD-EQ-005);
//   - the energy-weighted density against the canonical MO form
//     2 sum_i eps_i c_i c_i^T (RHF) and against the symmetrized MO form of
//     GRD-EQ-106 (UHF, ROHF), bounded by GRD-EQ-107 at convergence;
//   - independence of Omega from a rotation within the occupied class;
//   - the translational sum rule of every term and the rotational sum rule of
//     the total (GRD-EQ-006), translation invariance, RHF = UHF for a closed
//     shell, the zero gradient of a single atom, the complement term zero at
//     full rank;
//   - the covariance defect (GRD-EQ-007) of finite and continuous groups and
//     the symmetry gate;
//   - the error paths: retained/dropped gap below its gate, symmetry defect
//     above the gate, inconsistent problems.
// The bases are constructed for these tests (inline shells, no library data).
#include "mahoqc/scf_gradient/scf_gradient.hpp"

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
using namespace mahoqc;
using linalg::Matrix;
namespace grad = mahoqc::scf_gradient;

int failures = 0;

void check(bool condition, const std::string& message) {
    if (!condition) {
        ++failures;
        std::cerr << "FAILED: " << message << '\n';
    }
}

template <class Call> void rejects(Call call, ErrorKind kind, const std::string& what) {
    try {
        call();
    } catch (const Error& error) {
        check(error.kind() == kind, what + ": wrong error kind: " + error.what());
        return;
    }
    check(false, what + ": no error");
}

template <class R> R power_of_epsilon(int numerator, int denominator) {
    const R e = scalar_traits<R>::epsilon();
    return math::exp(R((R(numerator) / R(denominator)) * math::log(e)));
}

struct ShellText {
    std::int64_t atom, l;
    std::vector<std::string> exponents, coefficients;
};

// Constructed shells: on a heavy atom an s shell of two primitives, a diffuse
// s shell and a p shell; on hydrogen an s shell of two primitives.
std::vector<ShellText> shells_for(const std::vector<std::string>& elements) {
    std::vector<ShellText> result;
    for (std::size_t a = 0; a < elements.size(); ++a) {
        const auto atom = static_cast<std::int64_t>(a);
        if (elements[a] == "H") {
            result.push_back({atom, 0, {"1.2", "0.25"}, {"0.5", "0.6"}});
        } else {
            result.push_back({atom, 0, {"6.0", "1.2"}, {"0.4", "0.7"}});
            result.push_back({atom, 0, {"0.35"}, {"1"}});
            result.push_back({atom, 1, {"1.1"}, {"1"}});
        }
    }
    return result;
}

template <class R> struct System {
    system::Molecule<R> molecule;
    basis::BasisSet<R> basis;
    integrals::IntegralResult<R> integrals;
    scf::ScfOptions<R> options;
    std::optional<scf::ScfProblem<R>> problem_{};
    std::optional<scf::ScfResult<R>> result_{};
    const scf::ScfProblem<R>& problem() const { return *problem_; }
    const scf::ScfResult<R>& result() const { return *result_; }
};

template <class R>
system::Molecule<R> make_molecule(const std::vector<std::string>& elements,
                                  const std::vector<std::array<R, 3>>& positions, std::int64_t multiplicity,
                                  std::int64_t charge = 0) {
    io::SystemInput<R> input;
    input.geometry.unit = io::LengthUnit::bohr;
    for (std::size_t a = 0; a < elements.size(); ++a) {
        io::Atom<R> atom;
        atom.element = elements[a];
        atom.position = positions[a];
        input.geometry.atoms.push_back(atom);
    }
    input.multiplicity = multiplicity;
    input.charge = charge;
    return system::make_molecule(input);
}

template <class R>
std::unique_ptr<System<R>> build(const std::vector<std::string>& elements, const std::vector<std::array<R, 3>>& positions,
                                 std::int64_t multiplicity, scf::Method method,
                                 const std::vector<ShellText>& shells, const scf::ScfOptions<R>& options,
                                 std::int64_t charge = 0) {
    auto molecule = make_molecule<R>(elements, positions, multiplicity, charge);
    basis::BasisInput input;
    input.functions = basis::FunctionKind::spherical;
    for (std::size_t s = 0; s < shells.size(); ++s) {
        basis::ShellInput shell;
        shell.atom = shells[s].atom;
        shell.angular_momentum = shells[s].l;
        shell.exponents = shells[s].exponents;
        shell.coefficients = shells[s].coefficients;
        shell.location = "basis.shells[" + std::to_string(s) + "]";
        input.shells.push_back(shell);
    }
    auto set = basis::detail::make_basis_set(molecule, input, {});
    auto computed = integrals::compute_integrals(molecule, set);
    auto* system = new System<R>{std::move(molecule), std::move(set), std::move(computed), options};
    std::unique_ptr<System<R>> owner(system);
    const auto& one = owner->integrals.spherical.one_electron;
    const auto& eri = owner->integrals.spherical.electron_repulsion;
    const auto counts = owner->molecule.electron_counts();
    owner->problem_ = scf::ScfProblem<R>{one.overlap, one.kinetic_energy, one.nuclear_attraction,
        {eri.data(), static_cast<std::size_t>(eri.size())},
        {eri.dimension(0), eri.dimension(1), eri.dimension(2), eri.dimension(3)}, counts.alpha, counts.beta,
        system::nuclear_repulsion_energy(owner->molecule)};
    owner->options.method = method;
    owner->result_ = scf::solve(owner->problem(), owner->options);
    return owner;
}

template <class R> grad::Gradient<R> gradient_of(const System<R>& s, const symmetry::PointGroup<R>* group = nullptr,
                                                 bool enforce = false) {
    const grad::GradientProblem<R> problem{s.molecule, s.basis, basis::FunctionKind::spherical, s.problem(),
                                           s.result(), s.options.method, s.options.overlap_eigenvalue,
                                           group, enforce};
    return grad::hf_gradient(problem);
}

template <class R> R max_abs(const Matrix<R>& a) {
    R m(0);
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) { m = std::max(m, R(math::abs(a(i, j)))); }
    }
    return m;
}

template <class R> std::string text(const R& x) { return format_decimal(x); }

// Water-like and OH-like geometries without symmetry (bohr, dyadic).
template <class R> std::vector<std::array<R, 3>> water_positions() {
    return {{R(1) / R(16), R(-1) / R(32), R(1) / R(8)},
            {R(1) / R(4), R(23) / R(16), R(-7) / R(8)},
            {R(-1) / R(8), R(-11) / R(8), R(-15) / R(16)}};
}
template <class R> std::vector<std::array<R, 3>> oh_positions() {
    return {{R(0), R(1) / R(8), R(0)}, {R(5) / R(16), R(0), R(15) / R(8)}};
}

// GRD-EQ-005 against energy differences. The fourth-order difference with
// step h and h/2; the tolerance is the difference of the two (truncation
// estimate), plus the energy noise 3 * delta_E / h with delta_E = 16 e max(1,|E|)
// (this test's own bound on the rounding noise of one energy, part of its
// finite-difference tolerance; |E| at the reference point), plus 64 times
// the orbital-gradient threshold (the gradient error is first order in the
// SCF residual, accuracy note of the derivation).
template <class R>
void finite_differences(const std::string& name, const std::vector<std::string>& elements, std::int64_t multiplicity,
                        scf::Method method, const std::vector<std::array<R, 3>>& positions,
                        const std::vector<ShellText>& shells, const scf::ScfOptions<R>& options,
                        std::int64_t charge = 0) {
    const auto reference = build<R>(elements, positions, multiplicity, method, shells, options, charge);
    const grad::Gradient<R> g = gradient_of(*reference);
    const R e = scalar_traits<R>::epsilon();
    const R h = R(2) * power_of_epsilon<R>(1, 5);
    const R energy_noise = R(16) * e * std::max(R(1), R(math::abs(reference->result().total)));
    R worst(0);
    const auto energy = [&](std::size_t atom, std::size_t d, const R& step) -> R {
        auto moved = positions;
        moved[atom][d] += step;
        return build<R>(elements, moved, multiplicity, method, shells, options, charge)->result().total;
    };
    // mpfr checks one direction per atom, that of the largest analytic
    // component (so that a collinear model is checked along its axis), to
    // bound the run time; the IEEE types check every component.
    const bool subset = scalar_traits<R>::name == "mpfr";
    for (std::size_t atom = 0; atom < positions.size(); ++atom) {
        std::size_t largest = 0;
        for (std::size_t d = 1; d < 3; ++d) {
            if (math::abs(g.total(static_cast<Index>(d), static_cast<Index>(atom))) >
                math::abs(g.total(static_cast<Index>(largest), static_cast<Index>(atom)))) {
                largest = d;
            }
        }
        for (std::size_t d = 0; d < 3; ++d) {
            if (subset && d != largest) continue;
            const R half = h / R(2);
            const R m2 = energy(atom, d, R(-2) * h), m1 = energy(atom, d, -h), p1 = energy(atom, d, h),
                    p2 = energy(atom, d, R(2) * h), mh = energy(atom, d, -half), ph = energy(atom, d, half);
            const R full = (R(8) * (p1 - m1) - (p2 - m2)) / (R(12) * h);
            const R halved = (R(8) * (ph - mh) - (p1 - m1)) / (R(12) * half);
            const R tolerance = math::abs(R(full - halved)) + R(6) * energy_noise / h +
                                R(64) * options.orbital_gradient;
            const R error = math::abs(R(g.total(static_cast<Index>(d), static_cast<Index>(atom)) - halved));
            worst = std::max(worst, R(error / tolerance));
            check(error <= tolerance, name + " component " + std::to_string(d) + " of atom " +
                                          std::to_string(atom) + ": analytic " +
                                          text(g.total(static_cast<Index>(d), static_cast<Index>(atom))) +
                                          " difference " + text(halved) + " tolerance " + text(tolerance));
        }
    }
    std::cerr << "  " << name << " [" << scalar_traits<R>::name << "]: largest error/tolerance " << text(worst)
              << '\n';
}

// GRD-EQ-006 for each term (translational) and the total (rotational). The
// sums are rounding errors of the contractions; 256 e g_scale is the design
// gate. The torque of the evaluated formula also carries the first-order
// residual term; 64 tau_orb bounds it for these small systems.
template <class R> void sum_rules(const std::string& name, const System<R>& s, const grad::Gradient<R>& g) {
    const R e = scalar_traits<R>::epsilon();
    const R scale = g.diagnostics.term_scale;
    const R limit = R(256) * e * std::max(R(1), scale);
    for (const auto* term : {&g.nuclear_repulsion, &g.one_electron, &g.two_electron, &g.overlap, &g.truncation}) {
        for (Index d = 0; d < 3; ++d) {
            R sum(0);
            for (Index a = 0; a < term->columns(); ++a) { sum += (*term)(d, a); }
            check(math::abs(sum) <= limit, name + ": term sum rule " + text(sum));
        }
    }
    for (Index d = 0; d < 3; ++d) {
        check(math::abs(g.diagnostics.net_force[static_cast<std::size_t>(d)]) <= limit, name + ": net force");
        check(math::abs(g.diagnostics.net_torque[static_cast<std::size_t>(d)]) <=
                  limit * R(4) + R(64) * s.options.orbital_gradient,
              name + ": net torque " + text(g.diagnostics.net_torque[static_cast<std::size_t>(d)]));
    }
    // GRD-EQ-005: the total is the sum of the terms in the fixed order.
    for (Index a = 0; a < g.total.columns(); ++a) {
        for (Index d = 0; d < 3; ++d) {
            const R sum = g.nuclear_repulsion(d, a) + g.one_electron(d, a) + g.two_electron(d, a) +
                          g.overlap(d, a) + g.truncation(d, a);
            check(sum == g.total(d, a), name + ": total is not the sum of the terms");
            check(g.truncation(d, a) == R(0), name + ": complement term at full rank");
        }
    }
    check(g.diagnostics.dropped_overlap_modes == 0 && !g.diagnostics.overlap_gap, name + ": full rank");
}

// Omega against the canonical MO form, RHF: Omega = 2 sum_i eps_i c_i c_i^T
// at canonical orbitals; and UHF/ROHF: the symmetrized form of GRD-EQ-106,
// whose difference from Omega is a sum of interclass Fock entries
// (GRD-EQ-107) that vanish at stationarity. Bound: the interclass entries are
// at most twice the orbital-gradient threshold in the orthonormal frame, each
// entering with |c_p| |c_q|, plus rounding of the products.
template <class R> void omega_forms(const std::string& name, const System<R>& s, const grad::Gradient<R>& g) {
    const Index k = s.problem().overlap.rows();
    const auto& r = s.result();
    const R e = scalar_traits<R>::epsilon();
    Matrix<R> alpha(k, k), beta(k, k);
    if (s.options.method == scf::Method::rhf) {
        for (Index j = 0; j < k; ++j)
            for (Index i = 0; i < k; ++i) alpha(i, j) = beta(i, j) = r.density(i, j) / R(2);
    } else if (s.options.method == scf::Method::uhf) {
        alpha = r.unrestricted->density_alpha.clone();
        beta = r.unrestricted->density_beta.clone();
    } else {
        alpha = r.restricted_open->density_alpha.clone();
        beta = r.restricted_open->density_beta.clone();
    }
    const auto fock = scf::spin_fock<R>(s.problem(), s.options.method, alpha.view(), beta.view(), true);
    Matrix<R> hat(k, k);
    R column_sum(0), fock_scale(0);
    const std::array<const Matrix<R>*, 2> focks{&fock.alpha, &fock.beta};
    for (std::size_t sigma = 0; sigma < 2; ++sigma) {
        const bool uhf = s.options.method == scf::Method::uhf;
        const Matrix<R>& c = (uhf && sigma == 1) ? r.unrestricted->coefficients_beta : r.coefficients;
        const Index occupied = sigma == 0 ? r.n_alpha : r.n_beta;
        const Index n = c.columns();
        Matrix<R> fc(k, n), mo(n, n);
        linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, R(1), focks[sigma]->view(), c.view(),
                         R(0), fc.view());
        linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, R(1), c.view(), fc.view(), R(0),
                         mo.view());
        for (Index q = 0; q < n; ++q) {
            for (Index p = 0; p < n; ++p) {
                const R np(p < occupied ? 1 : 0), nq(q < occupied ? 1 : 0);
                const R weight = (np + nq) / R(2);
                if (weight == R(0)) continue;
                for (Index nu = 0; nu < k; ++nu)
                    for (Index mu = 0; mu < k; ++mu) hat(mu, nu) += weight * mo(p, q) * c(mu, p) * c(nu, q);
                fock_scale = std::max(fock_scale, R(math::abs(mo(p, q))));
            }
        }
        for (Index mu = 0; mu < k; ++mu) {
            R sum(0);
            for (Index p = 0; p < n; ++p) sum += math::abs(c(mu, p));
            column_sum = std::max(column_sum, sum);
        }
    }
    const R limit = R(2) * s.options.orbital_gradient * column_sum * column_sum +
                    R(64) * e * R(static_cast<int>(k)) * fock_scale * column_sum * column_sum;
    R worst(0);
    for (Index j = 0; j < k; ++j)
        for (Index i = 0; i < k; ++i) worst = std::max(worst, R(math::abs(R(hat(i, j) - g.energy_weighted_density(i, j)))));
    check(worst <= limit, name + ": Omega differs from the MO form by " + text(worst) + " > " + text(limit));
    for (Index j = 0; j < k; ++j)
        for (Index i = 0; i < k; ++i)
            check(g.energy_weighted_density(i, j) == g.energy_weighted_density(j, i), name + ": Omega symmetric");
}

template <class R> scf::ScfResult<R> copy_result(const scf::ScfResult<R>& r) {
    scf::ScfResult<R> c{r.total, r.one_electron, r.two_electron, r.nuclear_repulsion, r.coefficients.clone(),
                        r.density.clone(), {}, {}, r.cutoff, r.n_alpha, r.n_beta, r.history};
    c.orbital_energies = linalg::Vector<R>(r.orbital_energies.size());
    for (Index i = 0; i < r.orbital_energies.size(); ++i) c.orbital_energies(i) = r.orbital_energies(i);
    c.overlap_eigenvalues = linalg::Vector<R>(r.overlap_eigenvalues.size());
    for (Index i = 0; i < r.overlap_eigenvalues.size(); ++i) c.overlap_eigenvalues(i) = r.overlap_eigenvalues(i);
    return c;
}

// Omega and the gradient do not depend on a rotation within the occupied
// class: the density is rebuilt from rotated occupied orbitals.
template <class R> void in_class_rotation(System<R>& s, const grad::Gradient<R>& g) {
    const Index k = s.problem().overlap.rows();
    auto rotated = copy_result(s.result());
    auto& c = rotated.coefficients;
    const R cs = R(3) / R(5), sn = R(4) / R(5);
    for (Index mu = 0; mu < k; ++mu) {
        const R a = c(mu, 0), b = c(mu, 1);
        c(mu, 0) = cs * a + sn * b;
        c(mu, 1) = -sn * a + cs * b;
    }
    auto& p = rotated.density;
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) {
            R sum(0);
            for (Index o = 0; o < s.result().n_alpha; ++o) sum += c(i, o) * c(j, o);
            p(i, j) = R(2) * sum;
        }
    }
    for (Index j = 0; j < k; ++j)
        for (Index i = j + 1; i < k; ++i) p(i, j) = p(j, i) = p(i, j) / R(2) + p(j, i) / R(2);
    const grad::GradientProblem<R> problem{s.molecule, s.basis, basis::FunctionKind::spherical, s.problem(), rotated,
                                           s.options.method, s.options.overlap_eigenvalue};
    const auto turned = grad::hf_gradient(problem);
    const R e = scalar_traits<R>::epsilon();
    const R limit = R(256) * e * std::max(R(1), max_abs(g.energy_weighted_density));
    R worst(0);
    for (Index j = 0; j < k; ++j)
        for (Index i = 0; i < k; ++i)
            worst = std::max(worst, R(math::abs(R(turned.energy_weighted_density(i, j) - g.energy_weighted_density(i, j)))));
    check(worst <= limit, "Omega after an occupied rotation differs by " + text(worst));
    const R gradient_limit = R(256) * e * std::max(R(1), g.diagnostics.term_scale);
    R gradient_worst(0);
    for (Index a = 0; a < g.total.columns(); ++a)
        for (Index d = 0; d < 3; ++d)
            gradient_worst = std::max(gradient_worst, R(math::abs(R(turned.total(d, a) - g.total(d, a)))));
    check(gradient_worst <= gradient_limit, "Gradient after an occupied rotation differs by " + text(gradient_worst));
}

template <class R> R largest_difference(const Matrix<R>& a, const Matrix<R>& b) {
    R worst(0);
    for (Index j = 0; j < a.columns(); ++j)
        for (Index i = 0; i < a.rows(); ++i) worst = std::max(worst, R(math::abs(R(a(i, j) - b(i, j)))));
    return worst;
}

template <class R> void molecules() {
    const auto options = scf::default_options<R>();
    const std::vector<std::string> water{"O", "H", "H"}, oh{"O", "H"};
    auto rhf = build<R>(water, water_positions<R>(), 1, scf::Method::rhf, shells_for(water), options);
    const grad::Gradient<R> g = gradient_of(*rhf);
    sum_rules("RHF water", *rhf, g);
    omega_forms("RHF water", *rhf, g);
    in_class_rotation(*rhf, g);
    check(g.warnings.empty(), "RHF water: unexpected warning");

    // RHF = UHF for the closed-shell determinant on the same branch: the
    // difference is first order in the two SCF residuals.
    auto uhf = build<R>(water, water_positions<R>(), 1, scf::Method::uhf, shells_for(water), options);
    const grad::Gradient<R> gu = gradient_of(*uhf);
    check(largest_difference(g.total, gu.total) <= R(128) * options.orbital_gradient,
          "RHF and UHF gradients of the closed shell differ by " + text(largest_difference(g.total, gu.total)));
    omega_forms("UHF water", *uhf, gu);

    // Translation invariance: a common shift of all nuclei by a dyadic vector.
    auto shifted_positions = water_positions<R>();
    for (auto& p : shifted_positions) {
        p[0] += R(3) / R(4);
        p[1] -= R(5) / R(8);
        p[2] += R(1) / R(2);
    }
    auto shifted = build<R>(water, shifted_positions, 1, scf::Method::rhf, shells_for(water), options);
    const grad::Gradient<R> gs = gradient_of(*shifted);
    check(largest_difference(g.total, gs.total) <= R(128) * options.orbital_gradient,
          "Translated gradient differs by " + text(largest_difference(g.total, gs.total)));

    for (const auto method : {scf::Method::uhf, scf::Method::rohf}) {
        const std::string name = method == scf::Method::uhf ? "UHF OH" : "ROHF OH";
        auto open = build<R>(oh, oh_positions<R>(), 2, method, shells_for(oh), options);
        const grad::Gradient<R> go = gradient_of(*open);
        sum_rules(name, *open, go);
        omega_forms(name, *open, go);
    }

    // A single atom: every component is a rounding-level sum (GRD-EQ-006).
    const std::vector<std::string> li{"Li"};
    std::unique_ptr<System<R>> atom = build<R>(li, {{R(1) / R(2), R(-1) / R(4), R(1) / R(8)}}, 2, scf::Method::uhf, shells_for(li),
                         options);
    const grad::Gradient<R> ga = gradient_of(*atom);
    const R e = scalar_traits<R>::epsilon();
    check(max_abs(ga.total) <= R(256) * e * std::max(R(1), ga.diagnostics.term_scale),
          "Single atom gradient " + text(max_abs(ga.total)));
}

// Every component of the three methods against energy differences; binary32
// is compared with the binary64 gradient instead (its energy noise divided
// by any useful step exceeds its gradient error).
template <class R> void differences() {
    const std::vector<std::string> water{"O", "H", "H"}, oh{"O", "H"};
    const auto options = scf::default_options<R>();
    finite_differences<R>("RHF water", water, 1, scf::Method::rhf, water_positions<R>(), shells_for(water), options);
    finite_differences<R>("UHF OH", oh, 2, scf::Method::uhf, oh_positions<R>(), shells_for(oh), options);
    finite_differences<R>("ROHF OH", oh, 2, scf::Method::rohf, oh_positions<R>(), shells_for(oh), options);
}

// One case in the narrow type R against the wide type W, within the tolerance
// of the executable tests: 4 tau_orb + 64 e max(1, g_scale) of R (first order
// in the residual plus rounding; implementation record of part B).
template <class R, class W>
void narrow_case(const std::string& name, const std::vector<std::string>& elements,
                 const std::vector<std::array<R, 3>>& narrow_positions,
                 const std::vector<std::array<W, 3>>& wide_positions, std::int64_t multiplicity, scf::Method method,
                 const std::vector<ShellText>& shells, bool truncated, std::int64_t charge) {
    auto narrow_options = scf::default_options<R>();
    auto wide_options = scf::default_options<W>();
    if (truncated) { // the cutoff 1/400 of the truncated h4 model
        narrow_options.overlap_eigenvalue = R(1) / R(400);
        wide_options.overlap_eigenvalue = W(1) / W(400);
    }
    const auto narrow = build<R>(elements, narrow_positions, multiplicity, method, shells, narrow_options, charge);
    const auto wide = build<W>(elements, wide_positions, multiplicity, method, shells, wide_options, charge);
    const grad::Gradient<R> gn = gradient_of(*narrow);
    const grad::Gradient<W> gw = gradient_of(*wide);
    check(gn.diagnostics.dropped_overlap_modes == gw.diagnostics.dropped_overlap_modes,
          name + ": narrow and wide dropped counts differ");
    const R e = scalar_traits<R>::epsilon();
    const R limit = R(4) * narrow_options.orbital_gradient + R(64) * e * std::max(R(1), gn.diagnostics.term_scale);
    R worst(0);
    for (Index a = 0; a < gn.total.columns(); ++a)
        for (Index d = 0; d < 3; ++d)
            worst = std::max(worst, R(math::abs(R(gn.total(d, a) - R(gw.total(d, a))))));
    check(worst <= limit, name + ": narrow gradient differs from the wide one by " + text(worst));
    std::cerr << "  " << scalar_traits<R>::name << " - " << scalar_traits<W>::name << " " << name << ": "
              << text(worst) << " (limit " << text(limit) << ")\n";
}

template <class T> std::vector<std::array<T, 3>> h4_positions() {
    return {{T(0), T(0), T(0)}, {T(0), T(0), T(3) / T(2)}, {T(0), T(0), T(21) / T(8)}, {T(0), T(0), T(9) / T(2)}};
}

// binary32 against binary64 (its energy noise divided by any useful step
// exceeds its gradient error, so it has no difference test of its own).
template <class R, class W> void narrow_against_wide() {
    const std::vector<std::string> water{"O", "H", "H"}, oh{"O", "H"}, h4{"H", "H", "H", "H"};
    std::vector<ShellText> diffuse;
    for (std::int64_t a = 0; a < 4; ++a) diffuse.push_back({a, 0, {"0.05"}, {"1"}});
    narrow_case<R, W>("RHF water", water, water_positions<R>(), water_positions<W>(), 1, scf::Method::rhf,
                      shells_for(water), false, 0);
    narrow_case<R, W>("UHF OH", oh, oh_positions<R>(), oh_positions<W>(), 2, scf::Method::uhf, shells_for(oh), false, 0);
    narrow_case<R, W>("ROHF OH", oh, oh_positions<R>(), oh_positions<W>(), 2, scf::Method::rohf, shells_for(oh), false,
                      0);
    narrow_case<R, W>("RHF truncated h4", h4, h4_positions<R>(), h4_positions<W>(), 1, scf::Method::rhf, diffuse,
                      true, 0);
    narrow_case<R, W>("UHF truncated h4+", h4, h4_positions<R>(), h4_positions<W>(), 2, scf::Method::uhf, diffuse,
                      true, 1);
    narrow_case<R, W>("ROHF truncated h4+", h4, h4_positions<R>(), h4_positions<W>(), 2, scf::Method::rohf, diffuse,
                      true, 1);
}

template <class R> symmetry::Operation<R> mirror_z(Index atoms) {
    symmetry::Operation<R> op;
    for (std::size_t c = 0; c < 3; ++c)
        for (std::size_t r = 0; r < 3; ++r) op.matrix[c][r] = R(c == r ? (c == 2 ? -1 : 1) : 0);
    for (Index a = 0; a < atoms; ++a) op.permutation.push_back(a);
    return op;
}

// GRD-EQ-007 defect on synthetic gradients, and the gate.
template <class R> void defects() {
    Matrix<R> g(3, 2);
    g(0, 0) = R(1) / R(4);
    g(2, 0) = R(1) / R(8);
    g(0, 1) = R(-1) / R(4);
    g(2, 1) = R(-1) / R(8);
    symmetry::PointGroup<R> finite;
    finite.name = "Cs";
    finite.operations.push_back(mirror_z<R>(2));
    check(grad::symmetry_defect(g, finite) == R(1) / R(4), "mirror defect 2 |g_z|");
    g(2, 0) = g(2, 1) = R(0);
    check(grad::symmetry_defect(g, finite) == R(0), "in-plane gradient has no mirror defect");
    // An axial group along z with reversal (D-infinity-h): an antisymmetric
    // axial gradient is covariant; a transverse component is not.
    symmetry::PointGroup<R> axial;
    axial.name = "Dinfh";
    axial.continuous = true;
    axial.rank = 1;
    for (std::size_t c = 0; c < 3; ++c)
        for (std::size_t r = 0; r < 3; ++r) axial.axes[c][r] = R(c == r ? 1 : 0);
    axial.reversal = {1, 0};
    Matrix<R> h(3, 2);
    h(2, 0) = R(1) / R(2);
    h(2, 1) = R(-1) / R(2);
    check(grad::symmetry_defect(h, axial) == R(0), "axial covariant gradient");
    h(0, 1) = R(1) / R(16);
    check(grad::symmetry_defect(h, axial) > R(0), "axial transverse component detected");
    h(0, 1) = R(0);
    h(2, 1) = R(1) / R(2);
    check(grad::symmetry_defect(h, axial) == R(1), "axial reversal detected (inversion maps g to -g)");
    // The orthogonal group of an atom: only the zero gradient is covariant.
    symmetry::PointGroup<R> atom;
    atom.name = "O(3)";
    atom.continuous = true;
    atom.rank = 0;
    atom.axes = axial.axes;
    Matrix<R> z(3, 1);
    check(grad::symmetry_defect(z, atom) == R(0), "atom zero gradient");
    z(1, 0) = R(1) / R(32);
    check(grad::symmetry_defect(z, atom) > R(0), "atom nonzero gradient detected");
    // Gate: min(256 e max(1, g), 4 e^(1/2)).
    const R e = scalar_traits<R>::epsilon();
    check(grad::gradient_symmetry_gate<R>(R(1) / R(2)) == std::min(R(R(256) * e), R(R(16) * power_of_epsilon<R>(1, 2) / R(4))),
          "symmetry gate at a small scale");
    check(grad::gradient_symmetry_gate<R>(R(8)) == std::min(R(R(2048) * e), R(R(16) * power_of_epsilon<R>(1, 2) / R(4))),
          "symmetry gate at a large scale");
}

template <class R> void errors() {
    const auto options = scf::default_options<R>();
    const std::vector<std::string> water{"O", "H", "H"};
    auto rhf = build<R>(water, water_positions<R>(), 1, scf::Method::rhf, shells_for(water), options);
    // A group that is not a symmetry of the molecule, enforced: failure.
    symmetry::PointGroup<R> wrong;
    wrong.name = "Cs";
    wrong.operations.push_back(mirror_z<R>(3));
    rejects([&] { (void)gradient_of(*rhf, &wrong, true); }, ErrorKind::numerical_failure, "symmetry defect gate");
    const grad::Gradient<R> reported = gradient_of(*rhf, &wrong, false);
    check(reported.diagnostics.symmetry_defect && *reported.diagnostics.symmetry_defect > R(0),
          "symmetry defect reported without enforcement");
    // Inconsistent problems.
    const grad::GradientProblem<R> wrong_method{rhf->molecule, rhf->basis, basis::FunctionKind::spherical,
                                                rhf->problem(), rhf->result(), scf::Method::uhf,
                                                options.overlap_eigenvalue};
    rejects([&] { (void)grad::hf_gradient(wrong_method); }, ErrorKind::internal_error, "UHF on an RHF result");
    const grad::GradientProblem<R> wrong_kind{rhf->molecule, rhf->basis, basis::FunctionKind::both, rhf->problem(),
                                              rhf->result(), scf::Method::rhf, options.overlap_eigenvalue};
    rejects([&] { (void)grad::hf_gradient(wrong_kind); }, ErrorKind::internal_error, "function kind both");
    const grad::GradientProblem<R> wrong_cutoff{rhf->molecule, rhf->basis, basis::FunctionKind::spherical,
                                                rhf->problem(), rhf->result(), scf::Method::rhf, R(1) / R(2)};
    rejects([&] { (void)grad::hf_gradient(wrong_cutoff); }, ErrorKind::internal_error, "retained count differs");
}

// The complement term (GRD-EQ-004) with a dropped mode and the gap gate.
// Two identical H2 units far apart, one s function each: the overlap
// eigenvalues come in pairs split by the small inter-unit overlap. With the
// cutoff at the upper member of the lower pair, the gap is that splitting,
// below 64 e max(1, s_max): numerical_failure. With the cutoff between the
// pairs (one pair dropped), the gap is resolved and the term is computed.
template <class R> void gap_gate() {
    const std::vector<std::string> h4{"H", "H", "H", "H"};
    std::vector<ShellText> shells;
    for (std::int64_t a = 0; a < 4; ++a) shells.push_back({a, 0, {"0.5"}, {"1"}});
    // Lower pair splitting 2 c exp(-D^2/4), c = (1 - exp(-1/16)) / 2: D is
    // chosen so that exp(-D^2/4) = 200 e, a splitting near 24 e, well inside
    // (0, 64 e s_max) and above the rounding of the 4 x 4 eigensolve.
    const R e = scalar_traits<R>::epsilon();
    const R separation = math::sqrt(R(R(-4) * math::log(R(R(200) * e))));
    const std::vector<std::array<R, 3>> positions{{R(0), R(0), R(0)}, {R(0), R(0), R(1) / R(2)},
                                                  {separation, R(0), R(0)}, {separation, R(0), R(1) / R(2)}};
    auto options = scf::default_options<R>();
    const auto full = build<R>(h4, positions, 1, scf::Method::rhf, shells, options);
    const auto reduction = scf::reduce_overlap<R>(full->problem().overlap, options.overlap_eigenvalue);
    // At full rank the complement term vanishes and the gradient is computed.
    check(gradient_of(*full).diagnostics.dropped_overlap_modes == 0, "gap model at full rank");
    const R gate = R(64) * e * std::max(R(1), reduction.spectrum(3));
    const R splitting = reduction.spectrum(1) - reduction.spectrum(0);
    check(splitting > R(0) && splitting < gate, "gap model: lower pair splitting " + text(splitting) +
                                                     " must lie in (0, " + text(gate) + ")");
    options.overlap_eigenvalue = reduction.spectrum(1);
    auto split = build<R>(h4, positions, 1, scf::Method::rhf, shells, options);
    rejects([&] { (void)gradient_of(*split); }, ErrorKind::numerical_failure, "retained/dropped gap gate");
    // With the cutoff between the pairs, the lower pair is dropped, the gap is
    // resolved and the complement term is computed.
    options.overlap_eigenvalue = (reduction.spectrum(1) + reduction.spectrum(2)) / R(2);
    auto truncated = build<R>(h4, positions, 1, scf::Method::rhf, shells, options);
    const grad::Gradient<R> g = gradient_of(*truncated);
    check(g.diagnostics.dropped_overlap_modes == 2 && g.diagnostics.overlap_gap &&
              *g.diagnostics.overlap_gap >= g.diagnostics.overlap_gap_gate,
          "gap model with a resolved gap");
    check(max_abs(g.truncation) > R(0), "gap model: nonzero complement term");
}

// GRD-EQ-004 against energy differences of a truncated determinant: the
// h4-diffuse model of the verification plan (spacings 1.5, 1.125 and 1.875
// bohr, one s function of exponent 0.05 each, cutoff 1/400 between the
// overlap eigenvalues 2.6e-4 and 2.4e-2, one mode dropped). The complement
// term is of order 1e-3 hartree/bohr, so agreement needs it. The closed-shell
// neutral (RHF) and the doublet cation (UHF and ROHF, whose spin sum
// F^alpha P^alpha + F^beta P^beta has unequal spin parts) are checked.
template <class R> void truncated_model() {
    const std::vector<std::string> h4{"H", "H", "H", "H"};
    std::vector<ShellText> shells;
    for (std::int64_t a = 0; a < 4; ++a) shells.push_back({a, 0, {"0.05"}, {"1"}});
    const auto positions = h4_positions<R>();
    auto options = scf::default_options<R>();
    options.overlap_eigenvalue = R(1) / R(400);
    struct Variant {
        std::string name;
        scf::Method method;
        std::int64_t charge, multiplicity;
    };
    for (const Variant& v : {Variant{"RHF truncated h4", scf::Method::rhf, 0, 1},
                             Variant{"UHF truncated h4+", scf::Method::uhf, 1, 2},
                             Variant{"ROHF truncated h4+", scf::Method::rohf, 1, 2}}) {
        auto method_options = options;
        method_options.method = v.method;
        const auto model = build<R>(h4, positions, v.multiplicity, v.method, shells, method_options, v.charge);
        const grad::Gradient<R> g = gradient_of(*model);
        check(g.diagnostics.dropped_overlap_modes == 1, v.name + ": one dropped mode");
        check(max_abs(g.truncation) > R(1) / R(1000), v.name + ": complement term of order 1e-3");
        check(!g.warnings.empty() && g.warnings.back().find("GRD-EQ-004") != std::string::npos,
              v.name + ": complement warning");
        finite_differences<R>(v.name, h4, v.multiplicity, v.method, positions, shells, method_options, v.charge);
    }
}

template <class R> void run(bool full) {
    std::cerr << "scf_gradient typed tests [" << scalar_traits<R>::name << "]\n";
    defects<R>();
    molecules<R>();
    errors<R>();
    gap_gate<R>();
    if (full) {
        differences<R>();
        truncated_model<R>();
    }
}

} // namespace

// Arguments: "ieee" (binary32, binary64, binary128), "256" or "512" (mpfr at
// that precision).
int main(int argc, char** argv) {
    try {
        const std::string_view mode = argc == 2 ? std::string_view(argv[1]) : std::string_view("ieee");
        establish_numerical_context({.mpfr_precision_bits = mode == "512" ? 512 : 256});
        linalg::set_backend_threads(1);
        if (mode == "ieee") {
            run<Binary32>(false);
            narrow_against_wide<Binary32, Binary64>();
            run<Binary64>(true);
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>(true);
#endif
        } else {
#if defined(MAHOQC_ENABLE_MPFR)
            run<MultiPrecision>(true);
#else
            std::cerr << "mpfr is not enabled\n";
            return 1;
#endif
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    if (failures != 0) {
        std::cerr << failures << " checks failed\n";
        return 1;
    }
    return 0;
}
