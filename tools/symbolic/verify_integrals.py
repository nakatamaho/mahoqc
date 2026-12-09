#!/usr/bin/env python3
"""Symbolic, exact, and numerical verification of the derivations of the
overlap, kinetic-energy, nuclear-attraction, and electron-repulsion integrals.

Derivations: docs/derivations/integrals/one-electron-integrals.md and
docs/derivations/integrals/electron-repulsion.md. Normative results:
docs/formulation/integrals/molecular-integrals.md. Plan:
docs/verification/integrals.md, "Mathematical correctness" and "Invariants"
(the analytic special cases).

The symbolic checks use exact arithmetic (SymPy symbols and rationals); each
identity is checked by simplifying the difference of its two sides to exactly
zero. The checks marked numerical use mpmath quadrature at the stated number
of digits; they are numerical checks, not proofs, and are reported as such.

Assumptions, as in the derivations: INT-AS-001 (positive exponents, real
Gaussian functions) and INT-AS-002 (the operators -1/2 nabla^2 and 1/r);
varpi, zeta, eta, q, xi positive; coordinates real; powers and Hermite indices
nonnegative integers. In SymPy the exponents, q, and s are positive symbols
and coordinates real symbols, or positive and arbitrary rationals where a
check uses numbers. The Boys function F_n is kept as an undefined function
whose derivative obeys BOY-EQ-003, dF_n(w)/dw = -F_{n+1}(w), where it stays
symbolic; F_0(0) = 1 (BOY-EQ-002) and the erf form of F_0 (BOY-EQ-016) are
used where stated.

OVL-TR-001  From HER-EQ-003, HER-EQ-009 to OVL-EQ-101 (= OVL-EQ-002) and
            OVL-EQ-003. Exact SymPy integration of the product of two
            one-dimensional primitives, powers a_x, b_x <= 6, rational
            exponents and centers, against E^{a_x b_x}_0 sqrt(pi/zeta) with E
            from the recurrences HER-EQ-004 to HER-EQ-006; OVL-EQ-003 as the
            product of three such factors for two three-dimensional pairs.
KIN-TR-001  From KIN-EQ-101, OVL-EQ-002 to KIN-EQ-002, KIN-EQ-102
            (= KIN-EQ-003). KIN-EQ-101 by exact SymPy differentiation with
            symbolic exponent and center for b_x <= 6; KIN-EQ-002 against exact
            integration of the second derivative for a_x, b_x <= 6 with rational
            inputs; KIN-EQ-103 (symmetry) exactly on the same cases;
            KIN-EQ-003 for two three-dimensional pairs.
HER-TR-004  From HER-EQ-151 to HER-EQ-152. HER-EQ-151 by exact integration;
            the substitution s^2 = q^2/(varpi + q^2) as an exact identity of
            the integrands (with the measure); the result against mpmath
            quadrature of the left-hand side in spherical coordinates about
            R_C (the angular part in closed form, the radial part by
            quadrature), 50 digits (numerical).
HER-TR-005  From HER-EQ-010, BOY-EQ-003 to HER-EQ-153, HER-EQ-154. For
            t + u + v <= 12: the values of the recurrences HER-EQ-011 to
            HER-EQ-013 applied in three orders (x first, y first, z first)
            equal the SymPy derivatives of (-2 varpi)^n F_n(varpi |X|^2) with
            F_n an undefined function obeying BOY-EQ-003; HER-EQ-153 for
            n <= 12.
NAI-TR-001  From HER-EQ-152, HER-EQ-154, HER-EQ-008 to NAI-EQ-101,
            NAI-EQ-102 (= NAI-EQ-002). NAI-EQ-101 as the derivative of
            HER-EQ-152 with respect to P (the chain rule for X = P - R_C)
            against (2 pi/zeta) R^(0)_{tuv} from the recurrences, for
            t + u + v <= 4, exactly; NAI-EQ-102 for a p_z-s pair on an axis
            through the nucleus against mpmath quadrature of the defining
            integral in spherical coordinates about the nucleus, 30 digits
            (numerical). The independent route of HER-EQ-151 with Gaussian
            moments is the oracle of docs/verification/integrals.md.
ERI-TR-001  From HER-EQ-151 to ERI-EQ-101, ERI-EQ-102, ERI-EQ-103. The two
            simplifications of ERI-EQ-102 and the substitution
            s^2 = q^2/(vartheta + q^2) as exact identities with positive
            symbols; ERI-EQ-103 with F_0 in the erf form of BOY-EQ-016 equals
            pi^3 (zeta eta)^(-3/2) erf(sqrt(vartheta) R)/R exactly, and with
            F_0 by its definition BOY-EQ-001 it equals Boys (1950), Eq. (26),
            without the exponential prefactor, with Boys's F of his Eq. (16),
            exactly; ERI-EQ-103
            against mpmath quadrature of the q integral of ERI-EQ-101 (with the
            inner integrals of the derivation), 50 digits (numerical).
ERI-TR-003  From GPT-EQ-102, HER-EQ-151 to ERI-EQ-107: exact SymPy
            integration in one dimension, cubed. (ERI-EQ-108 and ERI-TR-002 are
            verified numerically by the oracles and the invariants tests of
            docs/verification/integrals.md.)
Analytic special cases (docs/verification/integrals.md, "Invariants"): for a
            normalized s primitive of exponent xi on a nucleus of charge Z,
            S = 1, T = 3 xi/2, V = -2 Z sqrt(2 xi/pi), and
            (ss|ss) = 2 sqrt(xi/pi), from OVL-EQ-003, KIN-EQ-003, NAI-EQ-002
            with F_0(0) = 1, and ERI-EQ-004, with the normalization GBS-EQ-005,
            exactly with symbolic xi and Z.

Usage: python3 tools/symbolic/verify_integrals.py

Exit status 0 when every check holds, 1 when one fails, and 77 when SymPy or
mpmath is not installed (registered with CTest as SKIP_RETURN_CODE).
"""

from __future__ import annotations

import functools
import sys
import time

try:
    import mpmath
    import sympy
except ImportError:
    print("SymPy or mpmath is not installed; the verification of the integrals is skipped")
    sys.exit(77)

FAILURES: list[str] = []
CHECKS = 0

#: The largest power per direction of OVL-TR-001 and KIN-TR-001, and the
#: largest total Hermite index of HER-TR-005 (from the verification records of
#: the derivations).
MAX_POWER = 6
MAX_HERMITE = 12

X = sympy.symbols("x", real=True)
Q = sympy.symbols("q", positive=True)
S = sympy.symbols("s", positive=True)
R = sympy.symbols("r", positive=True)
SIGMA = sympy.symbols("sigma", positive=True)
VARPI, ZETA, ETA, XI = sympy.symbols("varpi zeta eta xi", positive=True)
CX, CY, CZ = sympy.symbols("X Y Z", real=True)


def check(name: str, condition: bool) -> None:
    global CHECKS
    CHECKS += 1
    if not condition:
        FAILURES.append(name)
        print(f"FAILED: {name}")


def exact_zero(expression) -> bool:
    """Whether an exact expression (no floating-point number) simplifies to 0."""
    expression = sympy.sympify(expression)
    if expression.has(sympy.Float):
        return False
    if sympy.expand(expression) == 0:
        return True
    return sympy.simplify(expression) == 0


class BoysF(sympy.Function):
    """F_n(w) as an undefined function with dF_n/dw = -F_{n+1} (BOY-EQ-003)."""

    nargs = 2

    def fdiff(self, argindex=2):
        if argindex != 2:
            raise sympy.ArgumentIndexError(self, argindex)
        n, w = self.args
        return -BoysF(n + 1, w)


# ---------------------------------------------------------------------------
# One-dimensional pair quantities and expansion coefficients (HER-EQ-004 to
# HER-EQ-006), exact.


def pair_coefficients(a: int, b: int, xa, ra, xb, rb):
    """E^{a b}_t (t -> value) of one direction with the prefactor Xi^x
    (HER-EQ-004 to HER-EQ-006), and zeta."""
    zeta = xa + xb
    p = (xa * ra + xb * rb) / zeta
    x_pa, x_pb = p - ra, p - rb
    xi = sympy.exp(-xa * xb / zeta * (ra - rb) ** 2)
    inv = 1 / (2 * zeta)

    def raise_power(e, shift):
        top = max(e) + 1
        return {t: inv * e.get(t - 1, 0) + shift * e.get(t, 0) + (t + 1) * e.get(t + 1, 0)
                for t in range(top + 1)}

    e = {0: xi}
    for _ in range(a):
        e = raise_power(e, x_pa)
    for _ in range(b):
        e = raise_power(e, x_pb)
    return e, zeta


def overlap_1d(a: int, b: int, xa, ra, xb, rb):
    """s^x of OVL-EQ-002."""
    e, zeta = pair_coefficients(a, b, xa, ra, xb, rb)
    return e[0] * sympy.sqrt(sympy.pi / zeta)


def kinetic_1d(a: int, b: int, xa, ra, xb, rb):
    """d^x of KIN-EQ-002."""
    value = -2 * xb * (2 * b + 1) * overlap_1d(a, b, xa, ra, xb, rb) + 4 * xb**2 * overlap_1d(a, b + 2, xa, ra, xb, rb)
    if b >= 2:
        value += b * (b - 1) * overlap_1d(a, b - 2, xa, ra, xb, rb)
    return value


def gaussian_1d(power: int, exponent, center):
    return (X - center) ** power * sympy.exp(-exponent * (X - center) ** 2)


ALPHA = sympy.symbols("alpha", positive=True)
BETA = sympy.symbols("beta", real=True)
#: The moments M_k = integral of x^k exp(-alpha x^2 + beta x) over the real
#: line, from the moment generating function sqrt(pi/alpha) exp(beta^2/(4
#: alpha)) by differentiation with respect to beta (under the integral sign).
#: The generating function itself is checked by sympy.integrate in
#: verify_moments().
MOMENTS: list = []


def moment(k: int):
    while len(MOMENTS) <= k:
        if not MOMENTS:
            MOMENTS.append(sympy.sqrt(sympy.pi / ALPHA) * sympy.exp(BETA**2 / (4 * ALPHA)))
        else:
            MOMENTS.append(sympy.diff(MOMENTS[-1], BETA))
    return MOMENTS[k]


def integrate_line(polynomial, exponents_centers):
    """The exact integral over the real line of polynomial(x) times the
    product of exp(-xi (x - R)^2) over (xi, R) in exponents_centers: the
    exponent is -alpha x^2 + beta x + gamma, and the polynomial is integrated
    monomial by monomial with the moments M_k."""
    alpha = sum(e for e, _ in exponents_centers)
    beta = sum(2 * e * c for e, c in exponents_centers)
    gamma = -sum(e * c * c for e, c in exponents_centers)
    poly = sympy.Poly(sympy.expand(polynomial), X)
    total = 0
    for (k,), coefficient in poly.terms():
        total += coefficient * moment(k).subs({ALPHA: alpha, BETA: beta})
    return sympy.exp(gamma) * total


def verify_moments() -> None:
    direct = sympy.integrate(sympy.exp(-ALPHA * X**2 + BETA * X), (X, -sympy.oo, sympy.oo), conds="none")
    check("moment generating function", exact_zero(sympy.simplify(direct - moment(0))))
    # The moments of the centered Gaussian (beta = 0), directly.
    for k in range(7):
        direct = sympy.integrate(X**k * sympy.exp(-ALPHA * X**2), (X, -sympy.oo, sympy.oo))
        check(f"moment M_{k} at beta = 0", exact_zero(direct - moment(k).subs(BETA, 0)))


PAIRS_1D = [
    (sympy.Rational(3, 4), sympy.Rational(1, 3), sympy.Rational(5, 2), sympy.Rational(-1, 2)),
]
PAIRS_3D = [
    ((1, 2, 0), sympy.Rational(1, 2), (sympy.Rational(1, 3), 0, sympy.Rational(-1, 4)),
     (0, 1, 3), sympy.Rational(3, 2), (0, sympy.Rational(1, 2), sympy.Rational(1, 5))),
    ((2, 0, 1), sympy.Rational(5, 4), (0, 0, 0), (1, 1, 1), sympy.Rational(2, 3), (sympy.Rational(-1, 2), 1, 0)),
]


# ---------------------------------------------------------------------------
# OVL-TR-001


def verify_ovl_tr001() -> None:
    for xa, ra, xb, rb in PAIRS_1D:
        for a in range(MAX_POWER + 1):
            for b in range(MAX_POWER + 1):
                direct = integrate_line((X - ra) ** a * (X - rb) ** b, [(xa, ra), (xb, rb)])
                check(f"OVL-TR-001 OVL-EQ-101, a_x = {a}, b_x = {b}",
                      exact_zero(direct - overlap_1d(a, b, xa, ra, xb, rb)))
    for pa, xa, ra, pb, xb, rb in PAIRS_3D:
        formula = 1
        direct = 1
        for d in range(3):
            formula *= overlap_1d(pa[d], pb[d], xa, ra[d], xb, rb[d])
            direct *= integrate_line((X - ra[d]) ** pa[d] * (X - rb[d]) ** pb[d], [(xa, ra[d]), (xb, rb[d])])
        check(f"OVL-TR-001 OVL-EQ-003, {pa} {pb}", exact_zero(direct - formula))


# ---------------------------------------------------------------------------
# KIN-TR-001


def verify_kin_tr001() -> None:
    xb, rb = sympy.symbols("xi_b R_b", positive=True)
    xbr = X - rb
    for b in range(MAX_POWER + 1):
        second = sympy.diff(gaussian_1d(b, xb, rb), X, 2)
        bracket = (b * (b - 1) * xbr ** (b - 2) if b >= 2 else 0) - 2 * xb * (2 * b + 1) * xbr**b \
            + 4 * xb**2 * xbr ** (b + 2)
        check(f"KIN-TR-001 KIN-EQ-101, b_x = {b}",
              exact_zero((second - bracket * sympy.exp(-xb * xbr**2)) / sympy.exp(-xb * xbr**2)))
    @functools.lru_cache(maxsize=None)
    def second_derivative_factor(power, exponent, center):
        """The polynomial factor of the second derivative of
        (x - R)^power exp(-xi (x - R)^2), by SymPy differentiation."""
        g = gaussian_1d(power, exponent, center)
        factor = sympy.expand(sympy.diff(g, X, 2) * sympy.exp(exponent * (X - center) ** 2))
        if factor.has(sympy.exp):
            factor = sympy.expand(sympy.simplify(factor))
        return factor

    for xa, ra, xbv, rbv in PAIRS_1D:
        both = [(xa, ra), (xbv, rbv)]
        for a in range(MAX_POWER + 1):
            for b in range(MAX_POWER + 1):
                direct = integrate_line((X - ra) ** a * second_derivative_factor(b, xbv, rbv), both)
                swapped = integrate_line((X - rbv) ** b * second_derivative_factor(a, xa, ra), both)
                check(f"KIN-TR-001 KIN-EQ-002, a_x = {a}, b_x = {b}",
                      exact_zero(direct - kinetic_1d(a, b, xa, ra, xbv, rbv)))
                check(f"KIN-TR-001 KIN-EQ-103, a_x = {a}, b_x = {b}", exact_zero(direct - swapped))
    for pa, xa, ra, pb, xbv, rbv in PAIRS_3D:
        s = [overlap_1d(pa[d], pb[d], xa, ra[d], xbv, rbv[d]) for d in range(3)]
        dd = [kinetic_1d(pa[d], pb[d], xa, ra[d], xbv, rbv[d]) for d in range(3)]
        formula = -sympy.Rational(1, 2) * (dd[0] * s[1] * s[2] + s[0] * dd[1] * s[2] + s[0] * s[1] * dd[2])
        # -1/2 of the integral of G_a times the Laplacian of G_b (KIN-EQ-102),
        # each term a product of one-dimensional integrals.
        terms = 0
        for k in range(3):
            product = 1
            for d in range(3):
                both = [(xa, ra[d]), (xbv, rbv[d])]
                inner = second_derivative_factor(pb[d], xbv, rbv[d]) if d == k else (X - rbv[d]) ** pb[d]
                product *= integrate_line((X - ra[d]) ** pa[d] * inner, both)
            terms += product
        check(f"KIN-TR-001 KIN-EQ-003, {pa} {pb}", exact_zero(-terms / 2 - formula))


# ---------------------------------------------------------------------------
# HER-TR-004


def boys0(w: mpmath.mpf) -> mpmath.mpf:
    """F_0 by BOY-EQ-016 (mpmath.erf), 1 at w = 0."""
    if w == 0:
        return mpmath.mpf(1)
    return mpmath.sqrt(mpmath.pi / w) / 2 * mpmath.erf(mpmath.sqrt(w))


def verify_her_tr004() -> None:
    # HER-EQ-151.
    transform = sympy.integrate(sympy.exp(-Q**2 * R**2), (Q, 0, sympy.oo))
    check("HER-TR-004 HER-EQ-151", exact_zero(2 / sympy.sqrt(sympy.pi) * transform - 1 / R))
    # The substitution s^2 = q^2/(varpi + q^2), written with the positive
    # parameter sigma = q/sqrt(varpi): q = sqrt(varpi) sigma and
    # s = sigma/sqrt(1 + sigma^2), so 0 < s < 1. The integrands with their
    # measures agree as functions of sigma.
    dist2 = sympy.symbols("D", positive=True)  # |X|^2
    q_of = sympy.sqrt(VARPI) * SIGMA
    s_of = SIGMA / sympy.sqrt(1 + SIGMA**2)
    integrand_q = (sympy.pi / (VARPI + Q**2)) ** sympy.Rational(3, 2) * \
        sympy.exp(-VARPI * Q**2 * dist2 / (VARPI + Q**2))
    integrand_s = sympy.pi ** sympy.Rational(3, 2) / VARPI * sympy.exp(-VARPI * dist2 * S**2)
    lhs = integrand_q.subs(Q, q_of) * sympy.diff(q_of, SIGMA)
    rhs = integrand_s.subs(S, s_of) * sympy.diff(s_of, SIGMA)
    check("HER-TR-004 substitution (integrand and measure)", exact_zero(sympy.simplify(lhs / rhs) - 1))
    check("HER-TR-004 varpi + q^2 = varpi/(1 - s^2)",
          exact_zero(sympy.simplify(VARPI + q_of**2 - VARPI / (1 - s_of**2))))
    # Numerical: the left-hand side of HER-EQ-152 in spherical coordinates
    # about R_C (radius rho, polar cosine mu; the azimuth gives 2 pi), with P
    # at distance d on the axis, 50 digits.
    with mpmath.workdps(50):
        for varpi_text, d_text in (("0.75", "1.25"), ("3", "0.5"), ("0.2", "0")):
            varpi, d = mpmath.mpf(varpi_text), mpmath.mpf(d_text)

            # The integral over the polar cosine is elementary:
            # int_{-1}^{1} exp(2 varpi rho d mu) d mu = sinh(2 varpi rho d)/(varpi rho d)
            # (2 for d = 0); the radial integral is by quadrature.
            def integrand(rho, varpi=varpi, d=d):
                if d == 0 or rho == 0:
                    angular = mpmath.mpf(2)
                else:
                    angular = mpmath.sinh(2 * varpi * rho * d) / (varpi * rho * d)
                return 2 * mpmath.pi * rho * mpmath.exp(-varpi * (rho * rho + d * d)) * angular

            points = [0, d, d + 4 / mpmath.sqrt(varpi), mpmath.inf] if d > 0 else [0, 1, mpmath.inf]
            value = mpmath.quad(integrand, points)
            reference = 2 * mpmath.pi / varpi * boys0(varpi * d * d)
            check(f"HER-TR-004 HER-EQ-152 (numerical, 50 digits) varpi = {varpi_text}, |X| = {d_text}",
                  abs(value - reference) <= mpmath.mpf(10) ** -45 * abs(reference))


# ---------------------------------------------------------------------------
# HER-TR-005


def recurrence_table(order_first: int, total: int):
    """R^(n)_{tuv} for t + u + v <= total by HER-EQ-011 to HER-EQ-013, with
    R^(n)_000 = (-2 varpi)^n F_n(varpi |X|^2) (HER-EQ-010) as SymPy
    expressions; the direction reduced first is order_first (0: x, as the
    design; 1: y; 2: z), then the others in cyclic order."""
    w = VARPI * (CX**2 + CY**2 + CZ**2)
    coords = (CX, CY, CZ)
    memo = {}

    def value(n, idx):
        key = (n, idx)
        if key in memo:
            return memo[key]
        if idx == (0, 0, 0):
            out = (-2 * VARPI) ** n * BoysF(n, w)
        else:
            for k in range(3):
                d = (order_first + k) % 3
                if idx[d] > 0:
                    break
            lower = list(idx)
            lower[d] -= 1
            kk = lower[d]
            out = coords[d] * value(n + 1, tuple(lower))
            if kk > 0:
                lowest = list(lower)
                lowest[d] -= 1
                out += kk * value(n + 1, tuple(lowest))
            out = sympy.expand(out)
        memo[key] = out
        return out

    return value


def verify_her_tr005() -> None:
    w = VARPI * (CX**2 + CY**2 + CZ**2)
    coords = (CX, CY, CZ)
    # HER-EQ-153 with the undefined function: SymPy's chain rule and the
    # derivative BOY-EQ-003.
    for n in range(MAX_HERMITE + 1):
        r_n = (-2 * VARPI) ** n * BoysF(n, w)
        r_next = (-2 * VARPI) ** (n + 1) * BoysF(n + 1, w)
        for coord in coords:
            check(f"HER-TR-005 HER-EQ-153, n = {n}, {coord}", exact_zero(sympy.diff(r_n, coord) - coord * r_next))
    # HER-EQ-154 for t + u + v <= MAX_HERMITE. Expressions in X, Y, Z, varpi,
    # and F_k(varpi |X|^2) are held in a polynomial form, a dictionary
    # k -> polynomial in X, Y, Z, varpi (the coefficient of F_k).
    # Differentiation with respect to a coordinate is d/dX of each
    # coefficient plus, by the chain rule and BOY-EQ-003, the coefficient
    # times (-2 varpi X) moved from F_k to F_{k+1}; this rule is checked
    # against SymPy's differentiation of the undefined function for
    # t + u + v <= 4.
    gens = (CX, CY, CZ, VARPI)
    coordinate_polys = [sympy.Poly(c, *gens) for c in coords]
    chain = [sympy.Poly(-2 * VARPI * c, *gens) for c in coords]

    def add_to(out, k, poly):
        out[k] = out[k] + poly if k in out else poly

    def derive(form, d: int):
        out = {}
        for k, c in form.items():
            part = c.diff(coords[d])
            if not part.is_zero:
                add_to(out, k, part)
            add_to(out, k + 1, c * chain[d])
        return {k: c for k, c in out.items() if not c.is_zero}

    def same_form(a, b) -> bool:
        keys = set(a) | set(b)
        zero = sympy.Poly(0, *gens)
        return all(a.get(k, zero) == b.get(k, zero) for k in keys)

    def to_form(expression):
        """A SymPy expression with BoysF(k, varpi |X|^2) as a form."""
        w_expanded = sympy.expand(w)
        f = sympy.symbols(f"f_0:{MAX_HERMITE + 2}")

        def replacement(e):
            if sympy.expand(e.args[1]) != w_expanded:
                raise ValueError(f"unexpected argument of F: {e.args[1]}")
            return f[int(e.args[0])]

        poly = sympy.Poly(expression.replace(lambda e: isinstance(e, BoysF), replacement), *gens, *f)
        out = {}
        for monomial, coefficient in poly.terms():
            k = [i for i, e in enumerate(monomial[4:]) if e]
            if len(k) != 1 or monomial[4 + k[0]] != 1:
                raise ValueError("not linear in the F_k")
            add_to(out, k[0], sympy.Poly(coefficient * sympy.prod(
                g**e for g, e in zip(gens, monomial[:4])), *gens))
        return {k: c for k, c in out.items() if not c.is_zero}

    derivative = {(0, 0, 0): {0: sympy.Poly(1, *gens)}}
    symbolic = {(0, 0, 0): BoysF(0, w)}
    for total in range(1, MAX_HERMITE + 1):
        for t in range(total, -1, -1):
            for u in range(total - t, -1, -1):
                v = total - t - u
                if t > 0:
                    base, d = (t - 1, u, v), 0
                elif u > 0:
                    base, d = (t, u - 1, v), 1
                else:
                    base, d = (t, u, v - 1), 2
                derivative[(t, u, v)] = derive(derivative[base], d)
                if total <= 4:
                    symbolic[(t, u, v)] = sympy.expand(sympy.diff(symbolic[base], coords[d]))
                    check(f"HER-TR-005 differentiation rule, (t, u, v) = {(t, u, v)}",
                          same_form(to_form(symbolic[(t, u, v)]), derivative[(t, u, v)]))

    # The recurrences in the three orders, in the polynomial form, with
    # R^(n)_000 = (-2 varpi)^n F_n; for t + u + v <= 4 also as SymPy
    # expressions with the undefined function (the same values).
    def poly_table(order_first: int):
        memo = {}

        def value(n, idx):
            key = (n, idx)
            if key not in memo:
                if idx == (0, 0, 0):
                    memo[key] = {n: sympy.Poly((-2 * VARPI) ** n, *gens)}
                else:
                    for k in range(3):
                        d = (order_first + k) % 3
                        if idx[d] > 0:
                            break
                    lower = list(idx)
                    lower[d] -= 1
                    out = {k: c * coordinate_polys[d] for k, c in value(n + 1, tuple(lower)).items()}
                    if lower[d] > 0:
                        lowest = list(lower)
                        lowest[d] -= 1
                        for k, c in value(n + 1, tuple(lowest)).items():
                            add_to(out, k, c * lower[d])
                    memo[key] = {k: c for k, c in out.items() if not c.is_zero}
            return memo[key]

        return value

    tables = [poly_table(k) for k in range(3)]
    symbolic_tables = [recurrence_table(k, 4) for k in range(3)]
    for idx, d in derivative.items():
        same = all(same_form(table(0, idx), d) for table in tables)
        if sum(idx) <= 4:
            same = same and all(same_form(to_form(table(0, idx)), d) for table in symbolic_tables)
        check(f"HER-TR-005 HER-EQ-154, (t, u, v) = {idx}", same)


# ---------------------------------------------------------------------------
# NAI-TR-001


def verify_nai_tr001() -> None:
    px, py, pz, rx, ry, rz = sympy.symbols("P_x P_y P_z C_x C_y C_z", real=True)
    w_p = ZETA * ((px - rx) ** 2 + (py - ry) ** 2 + (pz - rz) ** 2)
    potential = 2 * sympy.pi / ZETA * BoysF(0, w_p)  # HER-EQ-152
    table = recurrence_table(0, 4)
    subs = {CX: px - rx, CY: py - ry, CZ: pz - rz, VARPI: ZETA}
    # The derivatives with respect to P, formed incrementally (P_x first).
    derivatives = {(0, 0, 0): potential}
    for total in range(5):
        for t in range(total, -1, -1):
            for u in range(total - t, -1, -1):
                v = total - t - u
                if total:
                    if t > 0:
                        base, coord = (t - 1, u, v), px
                    elif u > 0:
                        base, coord = (t, u - 1, v), py
                    else:
                        base, coord = (t, u, v - 1), pz
                    derivatives[(t, u, v)] = sympy.expand(sympy.diff(derivatives[base], coord))
                lhs = derivatives[(t, u, v)]
                rhs = 2 * sympy.pi / ZETA * table(0, (t, u, v)).subs(subs, simultaneous=True)
                check(f"NAI-TR-001 NAI-EQ-101, (t, u, v) = {(t, u, v)}", sympy.expand(lhs - rhs) == 0)
    # Numerical: [p_z | -Z/r_C | s] for centers on the z axis through the
    # nucleus C at the origin, by NAI-EQ-102 (E from the recurrences, R from
    # the derivative of F_0) against quadrature in spherical coordinates about
    # C, 30 digits.
    with mpmath.workdps(30):
        xa, za, xb, zb, charge = mpmath.mpf("0.75"), mpmath.mpf("0.5"), mpmath.mpf("1.25"), mpmath.mpf("-0.375"), 3
        zeta = xa + xb
        p = (xa * za + xb * zb) / zeta
        x_pa = p - za
        xi = mpmath.exp(-xa * xb / zeta * (za - zb) ** 2)
        e0, e1 = xi * x_pa, xi / (2 * zeta)  # E^{10}_0, E^{10}_1 in z
        wv = zeta * p * p

        def boys(n, w):
            if w == 0:
                return mpmath.mpf(1) / (2 * n + 1)
            a = n + mpmath.mpf(1) / 2
            return mpmath.gammainc(a, 0, w) / (2 * w**a)

        r000 = boys(0, wv)
        r001 = p * (-2 * zeta) * boys(1, wv)  # HER-EQ-013 with HER-EQ-010
        formula = -charge * 2 * mpmath.pi / zeta * (e0 * r000 + e1 * r001)

        # The integrand in spherical coordinates about C (radius rho, polar
        # cosine mu, the azimuth giving 2 pi) is
        # 2 pi rho (rho mu - z_a) exp(-xi_a |r - A|^2 - xi_b |r - B|^2); its
        # integral over mu is elementary, with c = 2 rho (xi_a z_a + xi_b z_b):
        # int exp(c mu) = 2 sinh(c)/c and int mu exp(c mu) = 2 cosh(c)/c -
        # 2 sinh(c)/c^2 over [-1, 1]; the radial integral is by quadrature.
        def integrand(rho):
            c = 2 * rho * (xa * za + xb * zb)
            radial = mpmath.exp(-(xa + xb) * rho * rho - xa * za * za - xb * zb * zb)
            if c == 0:
                zeroth, first = mpmath.mpf(2), mpmath.mpf(0)
            else:
                zeroth = 2 * mpmath.sinh(c) / c
                first = 2 * mpmath.cosh(c) / c - 2 * mpmath.sinh(c) / (c * c)
            return 2 * mpmath.pi * rho * radial * (rho * first - za * zeroth)

        value = -charge * mpmath.quad(integrand, [0, abs(zb), abs(za), 2, mpmath.inf])
        check("NAI-TR-001 NAI-EQ-102 (numerical, 30 digits) [p_z|V|s]",
              abs(value - formula) <= mpmath.mpf(10) ** -25 * abs(formula))


# ---------------------------------------------------------------------------
# ERI-TR-001


def verify_eri_tr001() -> None:
    theta = ZETA * ETA / (ZETA + ETA)  # ERI-EQ-003
    e_q = ZETA * Q**2 / (ZETA + Q**2)
    check("ERI-TR-001 (zeta + q^2)(eta + E_q) = (zeta + eta)(vartheta + q^2)",
          exact_zero(sympy.together((ZETA + Q**2) * (ETA + e_q) - (ZETA + ETA) * (theta + Q**2))))
    check("ERI-TR-001 eta E_q (zeta + q^2) = zeta eta q^2",
          exact_zero(sympy.together(ETA * e_q * (ZETA + Q**2) - ZETA * ETA * Q**2)))
    dist2 = sympy.symbols("D", positive=True)  # |X|^2
    left = (sympy.pi / (ZETA + Q**2)) ** sympy.Rational(3, 2) * (sympy.pi / (ETA + e_q)) ** sympy.Rational(3, 2) * \
        sympy.exp(-ETA * e_q / (ETA + e_q) * dist2)
    right = sympy.pi**3 / ((ZETA + ETA) ** sympy.Rational(3, 2) * (theta + Q**2) ** sympy.Rational(3, 2)) * \
        sympy.exp(-theta * Q**2 / (theta + Q**2) * dist2)
    check("ERI-TR-001 ERI-EQ-102", exact_zero(sympy.simplify(left / right) - 1))
    # The substitution s^2 = q^2/(vartheta + q^2), with q = sqrt(vartheta)
    # sigma and s = sigma/sqrt(1 + sigma^2) as in HER-TR-004.
    th = sympy.symbols("vartheta", positive=True)
    q_of = sympy.sqrt(th) * SIGMA
    s_of = SIGMA / sympy.sqrt(1 + SIGMA**2)
    integrand_q = sympy.pi**3 / ((ZETA + ETA) ** sympy.Rational(3, 2) * (th + Q**2) ** sympy.Rational(3, 2)) * \
        sympy.exp(-th * Q**2 / (th + Q**2) * dist2)
    integrand_s = sympy.pi**3 / (ZETA + ETA) ** sympy.Rational(3, 2) / th * sympy.exp(-th * dist2 * S**2)
    lhs = integrand_q.subs(Q, q_of) * sympy.diff(q_of, SIGMA)
    rhs = integrand_s.subs(S, s_of) * sympy.diff(s_of, SIGMA)
    check("ERI-TR-001 substitution (integrand and measure)", exact_zero(sympy.simplify(lhs / rhs) - 1))
    check("ERI-TR-001 (zeta + eta)^(3/2) vartheta = zeta eta sqrt(zeta + eta)",
          exact_zero((ZETA + ETA) ** sympy.Rational(3, 2) * theta - ZETA * ETA * sympy.sqrt(ZETA + ETA)))
    # ERI-EQ-103 with F_0 in the erf form (BOY-EQ-016).
    dist = sympy.symbols("R_PQ", positive=True)
    w = theta * dist**2
    f0 = sympy.sqrt(sympy.pi / w) / 2 * sympy.erf(sympy.sqrt(w))
    eri = 2 * sympy.pi ** sympy.Rational(5, 2) / (ZETA * ETA * sympy.sqrt(ZETA + ETA)) * f0
    closed = sympy.pi**3 / (ZETA * ETA) ** sympy.Rational(3, 2) * sympy.erf(sympy.sqrt(theta) * dist) / dist
    check("ERI-TR-001 ERI-EQ-103 (erf form)", exact_zero(sympy.simplify(eri / closed) - 1))
    # ERI-EQ-103 against Boys (1950), Eq. (26), without its exponential
    # prefactor: 2 pi^(5/2)/(zeta eta sqrt(zeta + eta)) F(z) with
    # z = |PQ|^2 zeta eta/(zeta + eta) and Boys's F(z) = z^(-1/2) times the
    # integral of exp(-u^2) over [0, sqrt(z)] (his Eq. (16)); F_0 by its
    # definition BOY-EQ-001, both integrated by SymPy.
    u = sympy.symbols("u", positive=True)
    z = ZETA * ETA / (ZETA + ETA) * dist**2
    boys_f = sympy.integrate(sympy.exp(-u**2), (u, 0, sympy.sqrt(z))) / sympy.sqrt(z)
    boys_26 = 2 * sympy.pi ** sympy.Rational(5, 2) / (ZETA * ETA * sympy.sqrt(ZETA + ETA)) * boys_f
    f0_definition = sympy.integrate(sympy.exp(-theta * dist**2 * S**2), (S, 0, 1))
    eri_definition = 2 * sympy.pi ** sympy.Rational(5, 2) / (ZETA * ETA * sympy.sqrt(ZETA + ETA)) * f0_definition
    check("ERI-TR-001 ERI-EQ-103 = Boys (1950), Eq. (26)", exact_zero(sympy.simplify(eri_definition / boys_26) - 1))
    # Numerical: the q integral of ERI-EQ-101, with the inner integrals of the
    # derivation, against ERI-EQ-103, 50 digits.
    with mpmath.workdps(50):
        for z_text, e_text, d_text in (("0.5", "2", "1.5"), ("3", "0.25", "0.75")):
            z, e, d = mpmath.mpf(z_text), mpmath.mpf(e_text), mpmath.mpf(d_text)

            def integrand(q, z=z, e=e, d=d):
                eq = z * q * q / (z + q * q)
                return 2 / mpmath.sqrt(mpmath.pi) * (mpmath.pi / (z + q * q)) ** 1.5 * \
                    (mpmath.pi / (e + eq)) ** 1.5 * mpmath.exp(-e * eq / (e + eq) * d * d)

            value = mpmath.quad(integrand, [0, 1, mpmath.inf])
            th = z * e / (z + e)
            reference = 2 * mpmath.pi**2.5 / (z * e * mpmath.sqrt(z + e)) * boys0(th * d * d)
            check(f"ERI-TR-001 ERI-EQ-103 (numerical, 50 digits) zeta = {z_text}, eta = {e_text}",
                  abs(value - reference) <= mpmath.mpf(10) ** -45 * abs(reference))


# ---------------------------------------------------------------------------
# ERI-TR-003


def verify_eri_tr003() -> None:
    x1, x2, u = sympy.symbols("x_1 x_2 u", real=True)
    integral = sympy.integrate(sympy.exp(-2 * Q**2 * (x1 - u) ** 2) * sympy.exp(-2 * Q**2 * (x2 - u) ** 2),
                               (u, -sympy.oo, sympy.oo))
    one_dimensional = sympy.sqrt(4 * Q**2 / sympy.pi) * integral
    check("ERI-TR-003 ERI-EQ-107 (one dimension)",
          exact_zero(sympy.simplify(one_dimensional / sympy.exp(-Q**2 * (x1 - x2) ** 2)) - 1))
    check("ERI-TR-003 ERI-EQ-107 (three dimensions, the cube)",
          exact_zero(sympy.simplify((4 * Q**2 / sympy.pi) ** sympy.Rational(3, 2) * integral**3
                                    / sympy.exp(-3 * Q**2 * (x1 - x2) ** 2)) - 1))


# ---------------------------------------------------------------------------
# Analytic special cases


def verify_special_cases() -> None:
    z_c = sympy.symbols("Z", positive=True)
    norm = (2 * XI / sympy.pi) ** sympy.Rational(3, 4)  # GBS-EQ-005 for l = 0
    zero = sympy.Integer(0)
    s = [overlap_1d(0, 0, XI, zero, XI, zero) for _ in range(3)]
    d = [kinetic_1d(0, 0, XI, zero, XI, zero) for _ in range(3)]
    overlap = norm**2 * s[0] * s[1] * s[2]  # OVL-EQ-003
    kinetic = norm**2 * -sympy.Rational(1, 2) * (d[0] * s[1] * s[2] + s[0] * d[1] * s[2] + s[0] * s[1] * d[2])
    zeta = 2 * XI
    nuclear = norm**2 * -z_c * 2 * sympy.pi / zeta * 1  # NAI-EQ-002, E = 1, F_0(0) = 1
    repulsion = norm**4 * 2 * sympy.pi ** sympy.Rational(5, 2) / (zeta * zeta * sympy.sqrt(2 * zeta)) * 1
    check("special case S = 1", exact_zero(sympy.simplify(overlap) - 1))
    check("special case T = 3 xi/2", exact_zero(sympy.simplify(kinetic - 3 * XI / 2)))
    check("special case V = -2 Z sqrt(2 xi/pi)", exact_zero(sympy.simplify(nuclear + 2 * z_c * sympy.sqrt(2 * XI / sympy.pi))))
    check("special case (ss|ss) = 2 sqrt(xi/pi)", exact_zero(sympy.simplify(repulsion - 2 * sympy.sqrt(XI / sympy.pi))))


def main() -> int:
    for name, verify in [
        ("moments", verify_moments),
        ("OVL-TR-001", verify_ovl_tr001),
        ("KIN-TR-001", verify_kin_tr001),
        ("HER-TR-004", verify_her_tr004),
        ("HER-TR-005", verify_her_tr005),
        ("NAI-TR-001", verify_nai_tr001),
        ("ERI-TR-001", verify_eri_tr001),
        ("ERI-TR-003", verify_eri_tr003),
        ("special cases", verify_special_cases),
    ]:
        before = CHECKS
        start = time.time()
        verify()
        print(f"{name}: {CHECKS - before} checks ({time.time() - start:.1f} s)")
    if FAILURES:
        print(f"{len(FAILURES)} of {CHECKS} checks failed")
        return 1
    print(f"All {CHECKS} checks passed (the checks marked numerical are not proofs)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
