#!/usr/bin/env python3
"""Symbolic and exact verification of the Gaussian product rule and the
Hermite expansion.

Derivation: docs/derivations/integrals/hermite-gaussians.md. Normative results:
GPT-EQ-001 to HER-EQ-009 of docs/formulation/integrals/molecular-integrals.md.
Plan: docs/verification/integrals.md, "Mathematical correctness".

Every check uses exact arithmetic (SymPy symbols and rationals); no
floating-point number enters them, and each identity is checked by
simplifying the difference of its two sides to exactly zero.

Assumptions, as in the derivation: the exponents xi_a, xi_b, and varpi are
positive (INT-AS-001; zeta = xi_a + xi_b > 0); coordinates are real; t,
a_x, b_x are nonnegative integers. In SymPy the exponents are positive
symbols and the coordinates real symbols, or positive and arbitrary
rationals where a check uses numbers.

GPT-TR-001  From GPT-EQ-101 to GPT-EQ-102 (= GPT-EQ-004, GPT-EQ-005) and
            GPT-EQ-103, using GPT-EQ-001 to GPT-EQ-003. GPT-EQ-101 as a
            polynomial identity in x with symbolic positive exponents and real
            centers, with its three steps (the coefficients of x^2 and x, and
            the identity of the constant terms); GPT-EQ-102 as the identity of
            the exponents, summed over three directions; GPT-EQ-103 exactly.
HER-TR-001  From HER-EQ-101, HER-EQ-102 to HER-EQ-104, HER-EQ-105, using
            HER-EQ-103. For t <= 12, Lambda_t = (d/dP_x)^t exp(-varpi x_P^2)
            by SymPy differentiation: HER-EQ-102 (both derivatives),
            HER-EQ-104 as an identity of functions, and HER-EQ-105 (the
            polynomial factor has degree t and leading coefficient
            (2 varpi)^t). HER-EQ-103 for t <= 12 with f an undefined function
            of x and P_x.
HER-TR-002  From GPT-EQ-101, HER-EQ-104, HER-EQ-105 to HER-EQ-109
            (= HER-EQ-005), HER-EQ-006, HER-EQ-004, HER-EQ-007, using
            HER-EQ-106 to HER-EQ-108, HER-EQ-110. For a_x, b_x <= 8 and two
            sets of rational exponents and centers: the sum of HER-EQ-003
            with coefficients from the recurrences (first HER-EQ-005 up to
            a_x, then HER-EQ-006 up to b_x, from E^{00}_0 = Xi^x of HER-EQ-004)
            minus the product Omega of HER-EQ-106 is identically zero, after
            division by exp(-zeta x_P^2) (both sides are linear and
            homogeneous in Xi^x: Xi^x = 1 in rational arithmetic, and a
            symbol for a_x, b_x <= 2); the coefficients from the other order of
            the recurrences (HER-EQ-006 first) are the same (HER-EQ-110);
            HER-EQ-007, and E^{a_x b_x}_{a_x + b_x} = Xi^x (2 zeta)^-(a_x + b_x)
            (derivation, "Properties used in verification").
HER-TR-003  From HER-EQ-001 to HER-EQ-111 (= HER-EQ-009): exact SymPy
            integration of Lambda_t over the real line for t <= 12.

Usage: python3 tools/symbolic/verify_hermite.py

Exit status 0 when every check holds, 1 when one fails, and 77 when SymPy is
not installed (registered with CTest as SKIP_RETURN_CODE).
"""

from __future__ import annotations

import sys
import time

try:
    import sympy
except ImportError:
    print("SymPy is not installed; the verification of the Hermite expansion is skipped")
    sys.exit(77)

FAILURES: list[str] = []
CHECKS = 0

#: The largest Hermite order of HER-TR-001 and HER-TR-003, and the largest
#: power of HER-TR-002 (from the verification records of the derivation).
MAX_ORDER = 12
MAX_POWER = 8

X = sympy.symbols("x", real=True)
XP = sympy.symbols("x_P", real=True)  # x - P_x
P = sympy.symbols("P_x", real=True)
VARPI = sympy.symbols("varpi", positive=True)
XI_A, XI_B = sympy.symbols("xi_a xi_b", positive=True)
XI = sympy.symbols("Xi", positive=True)  # Xi^x_ab, a common factor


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


# ---------------------------------------------------------------------------
# GPT-TR-001


def verify_gpt_tr001() -> None:
    ra, rb = sympy.symbols("R_a R_b", real=True)
    zeta = XI_A + XI_B  # GPT-EQ-001
    p = (XI_A * ra + XI_B * rb) / zeta  # GPT-EQ-002
    reduced = XI_A * XI_B / zeta  # GPT-EQ-003
    lhs = XI_A * (X - ra) ** 2 + XI_B * (X - rb) ** 2
    rhs = zeta * (X - p) ** 2 + reduced * (ra - rb) ** 2
    # GPT-EQ-101 as a polynomial identity in x: the coefficients of every
    # power of x agree.
    difference = sympy.Poly(sympy.together(lhs - rhs) * zeta, X)
    check("GPT-TR-001 GPT-EQ-101 (polynomial in x)", all(exact_zero(c) for c in difference.all_coeffs()))
    lhs_poly = sympy.Poly(lhs, X)
    check("GPT-TR-001 GPT-EQ-101 coefficient of x^2", exact_zero(lhs_poly.coeff_monomial(X**2) - zeta))
    check("GPT-TR-001 GPT-EQ-101 coefficient of x",
          exact_zero(lhs_poly.coeff_monomial(X) + 2 * (XI_A * ra + XI_B * rb))
          and exact_zero(-2 * (XI_A * ra + XI_B * rb) + 2 * zeta * p))
    check("GPT-TR-001 GPT-EQ-101 constant terms",
          exact_zero(zeta * (XI_A * ra**2 + XI_B * rb**2) - (XI_A * ra + XI_B * rb) ** 2
                     - XI_A * XI_B * (ra - rb) ** 2))
    # GPT-EQ-102: the exponents of both sides, summed over three directions.
    r = sympy.symbols("x y z", real=True)
    a = sympy.symbols("A_x A_y A_z", real=True)
    b = sympy.symbols("B_x B_y B_z", real=True)
    pc = [(XI_A * a[d] + XI_B * b[d]) / zeta for d in range(3)]
    left = -XI_A * sum((r[d] - a[d]) ** 2 for d in range(3)) - XI_B * sum((r[d] - b[d]) ** 2 for d in range(3))
    right = -reduced * sum((a[d] - b[d]) ** 2 for d in range(3)) - zeta * sum((r[d] - pc[d]) ** 2 for d in range(3))
    check("GPT-TR-001 GPT-EQ-102 (exponents)", exact_zero(sympy.together(left - right)))
    # GPT-EQ-103.
    x_ab = ra - rb
    check("GPT-TR-001 GPT-EQ-103 X_Pa", exact_zero(sympy.together((p - ra) + XI_B / zeta * x_ab)))
    check("GPT-TR-001 GPT-EQ-103 X_Pb", exact_zero(sympy.together((p - rb) - XI_A / zeta * x_ab)))


# ---------------------------------------------------------------------------
# HER-TR-001


def hermite_gaussians(order: int):
    """Lambda_t(x; varpi, P_x), t = 0..order, by differentiation of
    HER-EQ-101 with respect to P_x (HER-EQ-001)."""
    out = [sympy.exp(-VARPI * (X - P) ** 2)]
    for _ in range(order):
        out.append(sympy.diff(out[-1], P))
    return out


def polynomial_factor(lam) -> sympy.Poly:
    """The polynomial factor of a Hermite Gaussian as a polynomial in x_P."""
    factor = sympy.expand(lam * sympy.exp(VARPI * (X - P) ** 2))
    if factor.has(sympy.exp):
        factor = sympy.simplify(factor)
    return sympy.Poly(sympy.expand(factor.subs(X, XP + P)), XP)


def verify_her_tr001() -> None:
    lam = hermite_gaussians(MAX_ORDER + 1)
    base = sympy.exp(-VARPI * (X - P) ** 2)
    for t in range(MAX_ORDER + 1):
        # HER-EQ-102.
        check(f"HER-TR-001 HER-EQ-102 d/dP_x, t = {t}", exact_zero((sympy.diff(lam[t], P) - lam[t + 1]) / base))
        check(f"HER-TR-001 HER-EQ-102 d/dx, t = {t}", exact_zero((sympy.diff(lam[t], X) + lam[t + 1]) / base))
        # HER-EQ-104.
        lower = lam[t - 1] if t >= 1 else 0
        check(f"HER-TR-001 HER-EQ-104, t = {t}",
              exact_zero((lam[t + 1] - 2 * VARPI * ((X - P) * lam[t] - t * lower)) / base))
        # HER-EQ-105.
        poly = polynomial_factor(lam[t])
        check(f"HER-TR-001 HER-EQ-105, t = {t}",
              poly.degree() == t and exact_zero(poly.LC() - (2 * VARPI) ** t))
    # HER-EQ-103 with f an undefined function of x and P_x.
    f = sympy.Function("f")(X, P)
    for t in range(1, MAX_ORDER + 1):
        lhs = sympy.diff((X - P) * f, P, t)
        rhs = (X - P) * sympy.diff(f, P, t) - t * sympy.diff(f, P, t - 1)
        check(f"HER-TR-001 HER-EQ-103, t = {t}", exact_zero(lhs - rhs))


# ---------------------------------------------------------------------------
# HER-TR-002


def expansion_coefficients(a: int, b: int, inv_two_zeta, x_pa, x_pb, a_first: bool, start):
    """E^{a b}_t for t = 0..a + b (zero outside, HER-EQ-007), from E^{00}_0 =
    start (HER-EQ-004) by HER-EQ-005 and HER-EQ-006, raising a first or b
    first. Coefficients are kept as dictionaries t -> value; an absent t is
    zero."""
    def raise_power(e, shift):
        out = {}
        top = max(e) + 1 if e else 0
        for t in range(top + 1):
            out[t] = inv_two_zeta * e.get(t - 1, 0) + shift * e.get(t, 0) + (t + 1) * e.get(t + 1, 0)
        return out

    e = {0: start}
    steps = [x_pa] * a + [x_pb] * b if a_first else [x_pb] * b + [x_pa] * a
    for shift in steps:
        e = raise_power(e, shift)
    return e


def verify_her_tr002() -> None:
    # Two sets of rational inputs: (xi_a, xi_b, R_a, R_b).
    cases = [
        (sympy.Rational(3, 4), sympy.Rational(5, 3), sympy.Rational(1, 3), sympy.Rational(-2, 5)),
        (sympy.Rational(7, 2), sympy.Rational(1, 9), sympy.Rational(-5, 4), sympy.Rational(3, 7)),
    ]
    # The polynomial factors of Lambda_t in x_P, by differentiation of
    # HER-EQ-101 (HER-EQ-001), not by HER-EQ-104.
    polys = [polynomial_factor(l).as_expr() for l in hermite_gaussians(2 * MAX_POWER)]
    for xa, xb, ra, rb in cases:
        z = xa + xb
        p = (xa * ra + xb * rb) / z
        x_pa, x_pb = p - ra, p - rb
        inv = 1 / (2 * z)
        lam = [sympy.Poly(q.subs(VARPI, z), XP, domain="QQ") for q in polys]
        # Both sides of HER-EQ-003 are linear and homogeneous in Xi^x
        # (HER-EQ-004 starts the recurrences from it, and Omega carries it as
        # a factor), so the identity is checked with Xi^x = 1 in rational
        # arithmetic, and once with Xi^x a symbol for a_x, b_x <= 2.
        for a in range(MAX_POWER + 1):
            for b in range(MAX_POWER + 1):
                e = expansion_coefficients(a, b, inv, x_pa, x_pb, True, sympy.Integer(1))
                other = expansion_coefficients(a, b, inv, x_pa, x_pb, False, sympy.Integer(1))
                total = sympy.Poly(0, XP, domain="QQ")
                for t in range(a + b + 1):
                    total += lam[t] * e.get(t, 0)
                omega = sympy.Poly((XP + x_pa) ** a * (XP + x_pb) ** b, XP, domain="QQ")  # HER-EQ-106
                name = f"(xi_a, xi_b) = ({xa}, {xb}), a_x = {a}, b_x = {b}"
                check(f"HER-TR-002 HER-EQ-003 with HER-EQ-005/006, {name}", total == omega)
                check(f"HER-TR-002 HER-EQ-110 (order of the recurrences), {name}",
                      all(e.get(t, 0) == other.get(t, 0) for t in range(a + b + 2)))
                check(f"HER-TR-002 HER-EQ-007, {name}",
                      all(e.get(t, 0) == 0 for t in range(a + b + 1, a + b + 3)))
                check(f"HER-TR-002 top coefficient, {name}", e.get(a + b, 0) == inv ** (a + b))
                if a <= 2 and b <= 2:
                    es = expansion_coefficients(a, b, inv, x_pa, x_pb, True, XI)
                    total_s = sum(es.get(t, 0) * lam[t].as_expr() for t in range(a + b + 1))
                    check(f"HER-TR-002 HER-EQ-003 with a symbolic Xi^x, {name}",
                          sympy.expand(total_s - XI * omega.as_expr()) == 0)
                if a == 0 and b == 0:
                    check(f"HER-TR-002 HER-EQ-004, {name}", e == {0: 1})


# ---------------------------------------------------------------------------
# HER-TR-003


def verify_her_tr003() -> None:
    lam = hermite_gaussians(MAX_ORDER)
    for t in range(MAX_ORDER + 1):
        # Integrate in u = x - P_x (a translation of the real line).
        integrand = sympy.expand(lam[t].subs(X, XP + P))
        integral = sympy.integrate(integrand, (XP, -sympy.oo, sympy.oo))
        expected = sympy.sqrt(sympy.pi / VARPI) if t == 0 else 0
        check(f"HER-TR-003 HER-EQ-111, t = {t}", exact_zero(integral - expected))


def main() -> int:
    for name, verify in [
        ("GPT-TR-001", verify_gpt_tr001),
        ("HER-TR-001", verify_her_tr001),
        ("HER-TR-002", verify_her_tr002),
        ("HER-TR-003", verify_her_tr003),
    ]:
        before = CHECKS
        start = time.time()
        verify()
        print(f"{name}: {CHECKS - before} checks ({time.time() - start:.1f} s)")
    if FAILURES:
        print(f"{len(FAILURES)} of {CHECKS} checks failed")
        return 1
    print(f"All {CHECKS} checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
