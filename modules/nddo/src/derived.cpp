#include "mahoqc/nddo/derived.hpp"

#include "instantiate.hpp"
#include "mahoqc/basis/slater.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/nddo/constants.hpp"

#include <algorithm>
#include <cstdint>
#include <string>

namespace mahoqc::nddo {

namespace {

template <RealScalar Real> struct Trial {
    Real h;     // the integral for this additive term
    Real slope; // d ln h / d ln rho, between -5 and -1
};

// NDI-EQ-006 in the form without subtraction. The slope is that of its factors.
template <RealScalar Real> Trial<Real> dipole_condition(const Real& rho, const Real& d) {
    const Real s1 = math::sqrt(Real(rho * rho + d * d));
    const Real h = d * d / (Real(4) * rho * s1 * (rho + s1));
    const Real t = rho / s1;
    return {h, Real(-(Real(1) + t * t + t))};
}

// NDI-EQ-007, likewise.
template <RealScalar Real> Trial<Real> quadrupole_condition(const Real& rho, const Real& d) {
    const Real d_squared = d * d;
    const Real s1 = math::sqrt(Real(rho * rho + d_squared));
    const Real s2 = math::sqrt(Real(rho * rho + Real(2) * d_squared));
    const Real sum = rho + s1 + s2;
    const Real h = d_squared / (rho * s1) * (d_squared / (s2 * (rho + s1))) *
                   (sum / (Real(4) * (s1 + s2) * (rho + s2)));
    const Real t1 = rho / s1, t2 = rho / s2;
    const Real growth = rho * (Real(1) + t1 + t2) / sum;
    return {h, Real(growth - Real(1) - t1 * t1 - t2 * t2 - t1 - t2 - t1 * t2)};
}

// The root of condition(rho) = h in (0, upper]: Newton steps in the logarithms, in which the
// condition is nearly straight, kept in a bracket.
template <RealScalar Real, typename Condition>
Real solve_condition(const Real& h, const Real& d, const Real& upper_bound, Condition condition) {
    const Real epsilon = scalar_traits<Real>::epsilon();
    Real low = Real(0);
    Real high = upper_bound + upper_bound / Real(1024); // room for the rounding of the bound
    Real rho = upper_bound;
    const long steps = 4 * scalar_traits<Real>::precision() + 100;
    for (long step = 0; step < steps; ++step) {
        const Trial<Real> trial = condition(rho, d);
        if (trial.h == h) { return rho; }
        (trial.h > h ? low : high) = rho;
        const Real excess = math::log(Real(trial.h / h));
        Real next = rho * math::exp(Real(-(excess / trial.slope)));
        if (!(next > low && next < high)) { next = low + (high - low) / Real(2); }
        const Real change = math::abs(Real(next - rho));
        rho = next;
        if (change <= Real(2) * epsilon * rho || high - low <= Real(2) * epsilon * rho) {
            return rho;
        }
    }
    throw Error(ErrorKind::numerical_failure, "An additive term of the point-charge model was not found");
}

template <RealScalar Real> Real root(const Real& x, int degree) {
    return math::exp(Real(math::log(x) / Real(degree)));
}

} // namespace

template <RealScalar Real>
Real dipole_separation(int n_s, const Real& zeta_s, int n_p, const Real& zeta_p) {
    // NDI-EQ-002 with the powers of the exponents joined: 2 zeta / (zeta_s + zeta_p) is near one.
    const Real sum = zeta_s + zeta_p;
    const Real x_s = Real(2) * zeta_s / sum, x_p = Real(2) * zeta_p / sum;
    std::int64_t factorial = 1; // at most 13!
    for (int k = 2; k <= n_s + n_p + 1; ++k) { factorial *= k; }
    const Real norm_s = math::from_integer<Real>(basis::slater_factorial(n_s));
    const Real norm_p = math::from_integer<Real>(basis::slater_factorial(n_p));
    const Real powers = math::integer_power(x_s, Index{n_s}) * math::integer_power(x_p, Index{n_p});
    const Real roots = math::sqrt(Real(x_s * x_p / Real(3)));
    const Real moment = math::from_integer<Real>(factorial) / (math::sqrt(norm_s) * math::sqrt(norm_p));
    return powers * roots * moment / sum;
}

template <RealScalar Real> Real quadrupole_separation(int n_p, const Real& zeta_p) {
    const int product = (2 * n_p + 1) * (2 * n_p + 2); // NDI-EQ-003
    return math::sqrt(Real(Real(product) / Real(20))) / zeta_p;
}

template <RealScalar Real>
std::optional<Real> dipole_additive_term(const Real& h_sp, const Real& d1) {
    if (!(h_sp > Real(0))) { return std::nullopt; } // NDI-EQ-008
    const Real bound = root(Real(d1 * d1 / h_sp), 3) / Real(2);
    return solve_condition(h_sp, d1, bound, dipole_condition<Real>);
}

template <RealScalar Real>
std::optional<Real> quadrupole_additive_term(const Real& h_pp, const Real& d2) {
    if (!(h_pp > Real(0))) { return std::nullopt; } // NDI-EQ-008
    const Real d_squared = d2 * d2;
    const Real bound = root(Real(Real(3) * d_squared * d_squared / h_pp), 5) / Real(2);
    return solve_condition(h_pp, d2, bound, quadrupole_condition<Real>);
}

template <RealScalar Real> Real atom_energy(const Element<Real>& e, int a, int b) {
    const int b_alpha = std::min(b, 3), b_beta = b - b_alpha;
    const int parallel = b_alpha * std::min(a, 1) + b_beta * std::max(a - 1, 0); // t
    Real energy = Real(a) * e.u[0] + Real(a * (a - 1) / 2) * e.g_ss;
    if (b > 0) {
        energy += Real(b) * e.u[1] + Real(a * b) * e.g_sp - Real(parallel) * e.h_sp;
        energy += Real(b_beta) * e.g_pp + Real(b * (b - 1) / 2 - b_beta) * e.g_p2;
        energy -= Real((b_alpha * (b_alpha - 1) + b_beta * (b_beta - 1)) / 2) * e.h_pp;
    }
    return energy;
}

template <RealScalar Real>
Element<Real> make_element(const ElementParameters& p, bool quadrupole_limit) {
    const Real hartree = parse_decimal<Real>(mndo1977.hartree_in_electronvolt);
    const auto energy = [&hartree](const std::string& text) -> Real {
        return parse_decimal<Real>(text) / hartree;
    };
    Element<Real> e;
    e.atomic_number = p.atomic_number;
    e.core_charge = p.core_charge;
    e.has_p = p.p.has_value();
    e.n[0] = p.principal_quantum_number;
    e.electrons[0] = p.electrons;
    e.zeta[0] = parse_decimal<Real>(p.zeta);
    e.u[0] = energy(p.u);
    e.beta[0] = energy(p.beta);
    e.g_ss = energy(p.g_ss);
    e.rho[0] = Real(1) / (Real(2) * e.g_ss); // NDI-EQ-005
    if (e.has_p) {
        const ShellP& shell = *p.p;
        e.n[1] = shell.principal_quantum_number;
        e.electrons[1] = shell.electrons;
        e.zeta[1] = parse_decimal<Real>(shell.zeta);
        e.u[1] = energy(shell.u);
        e.beta[1] = energy(shell.beta);
        e.g_sp = energy(shell.g_sp);
        e.g_pp = energy(shell.g_pp);
        e.g_p2 = energy(shell.g_p2);
        e.h_sp = energy(shell.h_sp);
        e.h_pp = (e.g_pp - e.g_p2) / Real(2);
        e.d1 = dipole_separation(e.n[0], e.zeta[0], e.n[1], e.zeta[1]);
        e.d2 = quadrupole_separation(e.n[1], e.zeta[1]);
        // MND-EQ-003: in this condition only.
        const Real h_pp = quadrupole_limit
                              ? math::max(e.h_pp, energy(std::string(smallest_h_pp_in_electronvolt)))
                              : e.h_pp;
        const std::optional<Real> rho1 = dipole_additive_term(e.h_sp, e.d1);
        const std::optional<Real> rho2 = quadrupole_additive_term(h_pp, e.d2);
        if (!rho1 || !rho2) {
            throw Error(ErrorKind::unsupported,
                        "The point-charge model has no additive term for the element with atomic number " +
                            std::to_string(p.atomic_number),
                        "method.name");
        }
        e.rho[1] = *rho1;
        e.rho[2] = *rho2;
    }
    e.atom_energy = atom_energy(e, e.electrons[0], e.electrons[1]);
    e.alpha = parse_decimal<Real>(p.alpha);
    for (const GaussianTerm& term : p.gaussians) {
        e.gaussians.push_back({parse_decimal<Real>(term.a), parse_decimal<Real>(term.b),
                               parse_decimal<Real>(term.c)});
    }
    if (p.atomic_heat) { e.atomic_heat = parse_decimal<Real>(*p.atomic_heat); }
    return e;
}

#define MAHOQC_INSTANTIATE(Real)                                                                  \
    template Element<Real> make_element<Real>(const ElementParameters&, bool);                    \
    template Real dipole_separation<Real>(int, const Real&, int, const Real&);                    \
    template Real quadrupole_separation<Real>(int, const Real&);                                  \
    template std::optional<Real> dipole_additive_term<Real>(const Real&, const Real&);            \
    template std::optional<Real> quadrupole_additive_term<Real>(const Real&, const Real&);        \
    template Real atom_energy<Real>(const Element<Real>&, int, int);
MAHOQC_NDDO_FOR_EACH_TYPE(MAHOQC_INSTANTIATE)
#undef MAHOQC_INSTANTIATE

} // namespace mahoqc::nddo
