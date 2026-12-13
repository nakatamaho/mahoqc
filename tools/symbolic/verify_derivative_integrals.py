#!/usr/bin/env python3
"""Symbolic and exact verification of the nuclear derivatives of the integrals.

Derivation: docs/derivations/gradients/derivative-integrals.md. Normative
results: DRV-EQ-001 to DRV-EQ-008 of
docs/formulation/gradients/derivative-integrals.md. Plan:
docs/verification/gradients.md, "Mathematical correctness".

Every check uses exact arithmetic (SymPy symbols and rationals); no
floating-point number enters them, and each identity is checked by
simplifying the difference of its two sides to exactly zero.

Assumptions, as in the derivation (DRV-AS-001, DRV-AS-002 and the
"Symbolic verification" section there): the exponents xi_a, xi_b and varpi
are positive; the centers, the electron coordinate x and the integration
variable s are real; the powers a_x, b_x, t, u, v are nonnegative integers.
In SymPy the exponents are positive symbols and the coordinates real symbols.

DRV-TR-001  From GBS-EQ-001 to DRV-EQ-101 and DRV-EQ-102 (= DRV-EQ-001 per
            direction). For 0 <= a_x <= 4: the derivative of
            G^x_a = (x - R)^a exp(-xi (x - R)^2) with respect to R equals
            2 xi G^x_{a+1} - a G^x_{a-1} (the last term absent for a = 0), and
            equals minus the derivative with respect to x.
DRV-TR-002  From HER-EQ-154 and the integral form of the Boys function
            (BOY-EQ-001) to DRV-EQ-105 and DRV-EQ-106. With
            R^(0)_000(X) = F_0(varpi |X|^2) = int_0^1 exp(-varpi s^2 |X|^2) ds and
            R^(0)_tuv = d^t/dX d^u/dY d^v/dZ R^(0)_000 (HER-EQ-154), X = P - R_C:
            for t + u + v <= 3 and each direction, the integrand of
            d/dR_{C,iota} R^(0)_tuv plus the integrand of R^(0)_{(tuv)+1_iota}
            is exactly zero (differentiation under the integral sign over the
            bounded interval [0, 1] with a smooth integrand); then
            d/dR_{C,iota} of -Z (2 pi/zeta) sum E_tuv R_tuv equals
            Z (2 pi/zeta) sum E_tuv R_{(tuv)+1_iota} for symbolic E_tuv,
            t + u + v <= 2 (the sign of DRV-EQ-106).
DRV-TR-003  DRV-EQ-107 and DRV-EQ-108 for one-dimensional overlap and
            kinetic factors with symbolic centers and exponents. For
            a, b <= 3, the integrands f = G^x_a G^x_b and f = G^x_a (G^x_b)''
            satisfy (d/dR_a + d/dR_b) f = -df/dx exactly, and f vanishes at
            x -> +-oo, so the sum of the two center derivatives of the
            integral is zero (DRV-EQ-107). For a = b = 0, by exact
            integration: s_10 = X_Pa s_00, s_01 = X_Pb s_00, d s_00/dR_a =
            2 xi_a s_10 (DRV-EQ-101 integrated), and
            2 xi_a s_10 + 2 xi_b s_01 = 0 (DRV-EQ-108).

Usage: python3 tools/symbolic/verify_derivative_integrals.py

Exit status 0 when every check holds, 1 when one fails, and 77 when SymPy is
not installed (registered with CTest as SKIP_RETURN_CODE).
"""

from __future__ import annotations

import sys
import time

try:
    import sympy
except ImportError:
    print("SymPy is not installed; the verification of the derivative integrals is skipped")
    sys.exit(77)

FAILURES: list[str] = []
CHECKS = 0

#: The largest power of DRV-TR-001 and DRV-TR-003, and the largest Hermite
#: order of DRV-TR-002 (from the plan in the derivation).
MAX_POWER = 4
MAX_FACTOR_POWER = 3
MAX_HERMITE = 3

X = sympy.Symbol("x", real=True)
S = sympy.Symbol("s", real=True)
XI_A, XI_B, VARPI, ZETA = sympy.symbols("xi_a xi_b varpi zeta", positive=True)
RA, RB = sympy.symbols("R_a R_b", real=True)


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


def factor_x(power: int, exponent, center):
    """The one-dimensional factor G^x of GBS-EQ-001."""
    return (X - center) ** power * sympy.exp(-exponent * (X - center) ** 2)


# ---------------------------------------------------------------------------
# DRV-TR-001


def verify_tr001() -> None:
    for a in range(MAX_POWER + 1):
        g = factor_x(a, XI_A, RA)
        derivative = sympy.diff(g, RA)
        expected = 2 * XI_A * factor_x(a + 1, XI_A, RA)
        if a > 0:
            expected -= a * factor_x(a - 1, XI_A, RA)
        check(f"DRV-TR-001 DRV-EQ-101 a_x = {a}", exact_zero(derivative - expected))
        check(f"DRV-TR-001 DRV-EQ-102 a_x = {a}", exact_zero(derivative + sympy.diff(g, X)))


# ---------------------------------------------------------------------------
# DRV-TR-002


def verify_tr002() -> None:
    p = sympy.symbols("P_x P_y P_z", real=True)
    c = sympy.symbols("C_x C_y C_z", real=True)
    displacement = [p[k] - c[k] for k in range(3)]
    integrand = sympy.exp(-VARPI * S ** 2 * sum(d ** 2 for d in displacement))

    cache = {}

    def hermite(t, u, v):
        """The integrand of R^(0)_tuv: derivatives with respect to the
        components of X = P - R_C, taken as derivatives with respect to P."""
        key = (t, u, v)
        if key not in cache:
            cache[key] = sympy.diff(integrand, p[0], t, p[1], u, p[2], v) if (t, u, v) != (0, 0, 0) \
                else integrand
        return cache[key]

    for total in range(MAX_HERMITE + 1):
        for t in range(total, -1, -1):
            for u in range(total - t, -1, -1):
                v = total - t - u
                for direction in range(3):
                    raised = [t, u, v]
                    raised[direction] += 1
                    lhs = sympy.diff(hermite(t, u, v), c[direction])
                    rhs = -hermite(*raised)
                    ratio = sympy.simplify((lhs - rhs) / integrand)
                    check(f"DRV-TR-002 DRV-EQ-105 ({t}{u}{v}) direction {direction}",
                          exact_zero(ratio))

    # DRV-EQ-106: the operator-center derivative of the attraction term with
    # symbolic coefficients E_tuv (t + u + v <= 2), each direction.
    charge = sympy.Symbol("Z", positive=True)
    indices = [(t, u, s - t - u) for s in range(3) for t in range(s, -1, -1) for u in range(s - t, -1, -1)]
    coefficients = {i: sympy.Symbol(f"E_{i[0]}{i[1]}{i[2]}", real=True) for i in indices}
    attraction = -charge * 2 * sympy.pi / ZETA * sum(coefficients[i] * hermite(*i) for i in indices)
    for direction in range(3):
        derivative = sympy.diff(attraction, c[direction])
        expected = charge * 2 * sympy.pi / ZETA * sum(
            coefficients[i] * hermite(*[i[k] + (1 if k == direction else 0) for k in range(3)])
            for i in indices)
        check(f"DRV-TR-002 DRV-EQ-106 direction {direction}",
              exact_zero(sympy.simplify((derivative - expected) / integrand)))


# ---------------------------------------------------------------------------
# DRV-TR-003


def verify_tr003() -> None:
    for a in range(MAX_FACTOR_POWER + 1):
        for b in range(MAX_FACTOR_POWER + 1):
            ga = factor_x(a, XI_A, RA)
            gb = factor_x(b, XI_B, RB)
            for name, f in (("overlap", ga * gb), ("kinetic", ga * sympy.diff(gb, X, 2))):
                total = sympy.diff(f, RA) + sympy.diff(f, RB) + sympy.diff(f, X)
                check(f"DRV-TR-003 DRV-EQ-107 {name} a = {a}, b = {b}", exact_zero(total))
                # f -> 0 at x -> +-oo (polynomial times a Gaussian with
                # positive exponents), so the integral of df/dx vanishes.
                check(f"DRV-TR-003 decay {name} a = {a}, b = {b}",
                      sympy.limit(f, X, sympy.oo) == 0 and sympy.limit(f, X, -sympy.oo) == 0)

    # a = b = 0 by exact integration (DRV-EQ-108).
    zeta = XI_A + XI_B
    centre = (XI_A * RA + XI_B * RB) / zeta
    x_pa = centre - RA
    x_pb = centre - RB

    def integral(power_a, power_b):
        f = sympy.expand((X - RA) ** power_a * (X - RB) ** power_b)
        # The Gaussian product rule: exp(-xi_a (x-R_a)^2 - xi_b (x-R_b)^2) =
        # exp(-xi_ab (R_a-R_b)^2) exp(-zeta (x-P)^2), integrated exactly after
        # the substitution x = y + P.
        y = sympy.Symbol("y", real=True)
        poly = sympy.Poly(sympy.expand(f.subs(X, y + centre)), y)
        total = sympy.Integer(0)
        for (k,), coefficient in poly.terms():
            total += coefficient * sympy.integrate(y ** k * sympy.exp(-zeta * y ** 2), (y, -sympy.oo, sympy.oo))
        return sympy.exp(-XI_A * XI_B / zeta * (RA - RB) ** 2) * total

    s00 = integral(0, 0)
    s10 = integral(1, 0)
    s01 = integral(0, 1)
    check("DRV-TR-003 s_10 = X_Pa s_00", exact_zero(sympy.simplify(s10 - x_pa * s00)))
    check("DRV-TR-003 s_01 = X_Pb s_00", exact_zero(sympy.simplify(s01 - x_pb * s00)))
    check("DRV-TR-003 d s_00 / dR_a = 2 xi_a s_10", exact_zero(sympy.simplify(sympy.diff(s00, RA) - 2 * XI_A * s10)))
    check("DRV-TR-003 DRV-EQ-108", exact_zero(sympy.simplify(2 * XI_A * s10 + 2 * XI_B * s01)))
    # The direct form of the integrand-level identity for the Gaussian
    # product itself: (d/dR_a + d/dR_b) of the closed form vanishes.
    check("DRV-TR-003 DRV-EQ-107 (closed form, a = b = 0)",
          exact_zero(sympy.simplify(sympy.diff(s00, RA) + sympy.diff(s00, RB))))


def main() -> int:
    started = time.time()
    verify_tr001()
    verify_tr002()
    verify_tr003()
    elapsed = time.time() - started
    if FAILURES:
        print(f"{len(FAILURES)} of {CHECKS} checks failed ({elapsed:.1f} s)")
        return 1
    print(f"All {CHECKS} checks passed ({elapsed:.1f} s): DRV-TR-001 to DRV-TR-003")
    return 0


if __name__ == "__main__":
    sys.exit(main())
