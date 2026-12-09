#!/usr/bin/env python3
"""Symbolic, exact, and numerical verification of the Boys function derivation.

Derivation: docs/derivations/integrals/boys-function.md. Normative results:
docs/formulation/integrals/boys-function.md. Plan:
docs/verification/integrals.md, "Mathematical correctness".

The symbolic checks use exact arithmetic (SymPy symbols and rationals, Python
integers); no floating-point number enters them. The inequalities BOY-EQ-007,
BOY-EQ-012, BOY-EQ-013, BOY-EQ-014, BOY-EQ-015, and BOY-EQ-017 are checked
numerically with mpmath at 110 digits on a grid; these are numerical checks,
not proofs, and are reported as such.

Assumptions, as in the derivation: n >= 0 an integer; w >= 0 real, and w > 0
where w divides; J >= n for BOY-EQ-012; w >= 2n + 1 for BOY-EQ-014; w >= 1 for
BOY-EQ-017. In SymPy, w is a positive symbol, s a positive symbol (the
integration variable on (0, 1]), and n a nonnegative integer symbol where it
stays symbolic.

BOY-TR-001  From BOY-EQ-001 to BOY-EQ-101 (= BOY-EQ-004), BOY-EQ-002,
            BOY-EQ-003, BOY-EQ-015. For every n <= 30: the integration by
            parts of BOY-EQ-101 at the level of the integrand, that is
            d/ds [s^(2n+1) exp(-w s^2)/(2n + 1)] = s^(2n) exp(-w s^2)
            - (2w/(2n + 1)) s^(2n+2) exp(-w s^2), exactly, with the boundary
            values exp(-w)/(2n + 1) at s = 1 and 0 at s = 0; the derivative of
            the integrand with respect to w, which gives BOY-EQ-003 by
            differentiation under the integral sign; and BOY-EQ-002 by exact
            integration of s^(2n). For n <= 2 also the exact SymPy integrals
            satisfy BOY-EQ-004 and BOY-EQ-003 (SymPy's integration, by its
            Meijer G-function method, which is much faster here than its
            default method and gives the same closed forms; the
            integrand-level check covers every n <= 30).
            BOY-EQ-015 numerically on the grid.
BOY-TR-002  From BOY-EQ-101 and BOY-EQ-015 to BOY-EQ-005, BOY-EQ-006,
            BOY-EQ-007, using BOY-EQ-102 to BOY-EQ-104. BOY-EQ-102 as an exact
            identity for J <= 10 with symbolic n and w and F_m kept as an
            undefined function, BOY-EQ-101 applied as a rewrite rule;
            BOY-EQ-104 exactly from BOY-EQ-006 for k <= 50 (symbolic n, w); BOY-EQ-005 against mpmath.quad
            of BOY-EQ-001 (numerical); BOY-EQ-007 and BOY-EQ-103 numerically.
BOY-TR-003  From BOY-EQ-001 to BOY-EQ-105 (= BOY-EQ-008), BOY-EQ-107
            (= BOY-EQ-009), BOY-EQ-011 to BOY-EQ-013, using BOY-EQ-106 and
            BOY-EQ-108 to BOY-EQ-111. BOY-EQ-105 exactly (the substitution
            q = w s^2 applied to the integrand and the measure); BOY-EQ-106
            and BOY-EQ-107 exactly for n <= 30; BOY-EQ-108 with symbolic c and
            w and U_c kept as a function defined by its derivative
            dU_c/dw = -w^(c-1) exp(-w) and U_c -> 0 as w -> infinity (the
            difference of the two sides has zero derivative and limit zero);
            BOY-EQ-109 for J <= 10 by repeated application of BOY-EQ-108;
            BOY-EQ-111 exactly; BOY-EQ-110 to BOY-EQ-013 numerically on a grid
            of n <= 24, w in (0, 400], j < 60, with a margin of 1e-90 relative
            to the leading term.
BOY-TR-004  From BOY-EQ-106, BOY-EQ-107, BOY-EQ-013 to BOY-EQ-112
            (= BOY-EQ-014) and BOY-EQ-114 (= BOY-EQ-017), using BOY-EQ-108 and
            BOY-EQ-113. BOY-EQ-113 exactly in integers for j <= 2000, as
            (j!)^2 e_up^(2j-2) <= j^(2j+1) with the rational e_up =
            2.71828183 > e; BOY-EQ-014 and BOY-EQ-017 numerically on a grid.
BOY-TR-005  From BOY-EQ-001 to BOY-EQ-115 (= BOY-EQ-016): exact SymPy
            integration of exp(-w s^2) over [0, 1].

Usage: python3 tools/symbolic/verify_boys.py

Exit status 0 when every check holds, 1 when one fails, and 77 when SymPy or
mpmath is not installed (registered with CTest as SKIP_RETURN_CODE).
"""

from __future__ import annotations

import functools
import sys
import time
from fractions import Fraction

try:
    import mpmath
    import sympy
except ImportError:
    print("SymPy or mpmath is not installed; the verification of the Boys function is skipped")
    sys.exit(77)

FAILURES: list[str] = []
CHECKS = 0
MAX_ORDER = 30

S = sympy.symbols("s", positive=True)
W = sympy.symbols("w", positive=True)
Q = sympy.symbols("q", positive=True)
C = sympy.symbols("c", real=True)
N = sympy.symbols("n", integer=True, nonnegative=True)

mpmath.mp.dps = 110
MARGIN = mpmath.mpf("1e-90")


def check(name: str, condition: bool) -> None:
    global CHECKS
    CHECKS += 1
    if not condition:
        FAILURES.append(name)
        print(f"FAILED: {name}")


def exact_zero(expression: sympy.Expr) -> bool:
    """Whether an exact expression (no floating-point number) simplifies to 0."""
    expression = sympy.sympify(expression)
    if expression.has(sympy.Float):
        return False
    return sympy.simplify(expression) == 0


def rational_zero(expression: sympy.Expr) -> bool:
    """Whether an exact expression that is rational in its symbols and
    functions (no floating-point number) is 0: the numerator of its form over
    a common denominator expands to 0. Decisive for such expressions, and
    much faster than simplify."""
    expression = sympy.sympify(expression)
    if expression.has(sympy.Float):
        return False
    numerator, _ = sympy.fraction(sympy.together(expression))
    return sympy.expand(numerator) == 0


def odd_double_factorial(k: int) -> int:
    result = 1
    for i in range(1, k + 1):
        result *= 2 * i - 1
    return result


# ---------------------------------------------------------------------------
# Numerical references (mpmath, 110 digits).


def boys_gammainc(n: int, w: mpmath.mpf) -> mpmath.mpf:
    """BOY-EQ-008 by mpmath.gammainc. The checks ask for the same (n, w) many
    times; each value is computed once per working precision."""
    return _boys_gammainc(n, w, mpmath.mp.prec)


@functools.lru_cache(maxsize=None)
def _boys_gammainc(n: int, w: mpmath.mpf, precision: int) -> mpmath.mpf:
    with mpmath.workprec(precision):
        a = n + mpmath.mpf(1) / 2
        return mpmath.gammainc(a, 0, w) / (2 * w**a)


def boys_quad(n: int, w: mpmath.mpf) -> mpmath.mpf:
    """BOY-EQ-001 by mpmath.quad."""
    return mpmath.quad(lambda s: s ** (2 * n) * mpmath.exp(-w * s * s), [0, 1])


def leading_term(n: int, w: mpmath.mpf) -> mpmath.mpf:
    """L_n of BOY-EQ-009."""
    value = mpmath.sqrt(mpmath.pi / w) / 2
    for i in range(1, n + 1):
        value *= mpmath.mpf(2 * i - 1) / (2 * w)
    return value


GRID = [mpmath.mpf(text) for text in ("0.0625", "0.25", "0.5", "1", "2", "3", "5", "8", "13", "20", "30", "50", "80", "120", "200", "300", "400")]


# ---------------------------------------------------------------------------
# BOY-TR-001


def verify_tr001() -> None:
    for n in range(MAX_ORDER + 1):
        integrand = S ** (2 * n) * sympy.exp(-W * S**2)
        boundary = S ** (2 * n + 1) * sympy.exp(-W * S**2) / (2 * n + 1)
        by_parts = integrand - 2 * W / (2 * n + 1) * S ** (2 * n + 2) * sympy.exp(-W * S**2)
        check(f"BOY-TR-001 BOY-EQ-101 integrand n = {n}", exact_zero(sympy.diff(boundary, S) - by_parts))
        check(
            f"BOY-TR-001 BOY-EQ-101 boundary n = {n}",
            exact_zero(boundary.subs(S, 1) - sympy.exp(-W) / (2 * n + 1)) and boundary.subs(S, 0) == 0,
        )
        check(
            f"BOY-TR-001 BOY-EQ-003 integrand n = {n}",
            exact_zero(sympy.diff(integrand, W) + S ** (2 * n + 2) * sympy.exp(-W * S**2)),
        )
        check(
            f"BOY-TR-001 BOY-EQ-002 n = {n}",
            sympy.integrate(S ** (2 * n), (S, 0, 1)) == sympy.Rational(1, 2 * n + 1),
        )
    # The Meijer G-function method of SymPy gives the same closed forms as its
    # default (heuristic Risch) integration in a fraction of the time; the
    # results must contain no unevaluated integral.
    integrals = [sympy.integrate(S ** (2 * n) * sympy.exp(-W * S**2), (S, 0, 1), meijerg=True) for n in range(4)]
    for n in range(4):
        check(f"BOY-TR-001 exact SymPy integral n = {n}", not integrals[n].has(sympy.Integral))
    for n in range(3):
        check(
            f"BOY-TR-001 BOY-EQ-004 by integration n = {n}",
            exact_zero(integrals[n] - (2 * W * integrals[n + 1] + sympy.exp(-W)) / (2 * n + 1)),
        )
        check(f"BOY-TR-001 BOY-EQ-003 by integration n = {n}", exact_zero(sympy.diff(integrals[n], W) + integrals[n + 1]))
    # BOY-EQ-015, numerically. The text of w for the check names is formed
    # once per argument.
    for w in GRID:
        w_text = str(w)
        for n in range(MAX_ORDER + 1):
            value = boys_gammainc(n, w)
            check(
                f"BOY-TR-001 BOY-EQ-015 (numerical) n = {n}, w = {w_text}",
                mpmath.exp(-w) / (2 * n + 1) * (1 - MARGIN) <= value <= (1 + MARGIN) / (2 * n + 1)
                and value <= leading_term(n, w) * (1 + MARGIN),
            )


# ---------------------------------------------------------------------------
# BOY-TR-002

F = sympy.Function("F")


def verify_tr002() -> None:
    # BOY-EQ-102: apply BOY-EQ-101 to F(n + J) as a rewrite rule.
    expression = F(N)
    for j in range(1, 11):
        expression = expression.subs(F(N + j - 1), (sympy.exp(-W) + 2 * W * F(N + j)) / (2 * N + 2 * j - 1))
        terms = sympy.Integer(0)
        for k in range(j):
            product = sympy.Integer(1)
            for i in range(k + 1):
                product *= 2 * N + 2 * i + 1
            terms += (2 * W) ** k / product
        remainder = sympy.Integer(1)
        for i in range(j):
            remainder *= 2 * N + 2 * i + 1
        expected = sympy.exp(-W) * terms + (2 * W) ** j / remainder * F(N + j)
        check(f"BOY-TR-002 BOY-EQ-102 J = {j}", rational_zero(expression - expected))
    # BOY-EQ-104 from BOY-EQ-006, for k = 0, ..., 50 with symbolic n and w.
    def term(index: int) -> sympy.Expr:
        product = sympy.Integer(1)
        for factor in range(index + 1):
            product *= 2 * N + 2 * factor + 1
        return (2 * W) ** index / product

    for k in range(51):
        check(f"BOY-TR-002 BOY-EQ-104 k = {k}", rational_zero(term(k + 1) / term(k) - 2 * W / (2 * N + 2 * k + 3)))
    # BOY-EQ-005 against quadrature, BOY-EQ-103 and BOY-EQ-007 (numerical).
    for w in GRID:
        # exp(-w), exp(w), and the text of w, formed once per argument.
        w_text = str(w)
        exp_minus_w = mpmath.exp(-w)
        exp_w = mpmath.exp(w)
        for n in (0, 1, 5, 12, 24, 30):
            reference = boys_quad(n, w)
            f = mpmath.mpf(1) / (2 * n + 1)
            partial = f
            kk = 0
            while kk < 5000:
                kk += 1
                f = f * 2 * w / (2 * n + 2 * kk + 1)
                partial += f
                if 4 * w <= 2 * n + 2 * kk + 3 and f < mpmath.mpf(10) ** (-105) * partial:
                    break
            series = exp_minus_w * partial
            check(f"BOY-TR-002 BOY-EQ-005 (numerical) n = {n}, w = {w_text}", abs(series / reference - 1) < mpmath.mpf("1e-95"))
            # BOY-EQ-103 for J = 1..40 and BOY-EQ-007 where it applies.
            for j in range(1, 41):
                coefficient = (2 * w) ** j
                f_j = (2 * w) ** j
                for index in range(j):
                    coefficient /= 2 * n + 2 * index + 1
                for index in range(j + 1):
                    f_j /= 2 * n + 2 * index + 1
                middle = coefficient * boys_gammainc(n + j, w)
                check(
                    f"BOY-TR-002 BOY-EQ-103 (numerical) n = {n}, w = {w_text}, J = {j}",
                    exp_minus_w * f_j * (1 - MARGIN) <= middle <= f_j * (1 + MARGIN),
                )
                if 4 * w <= 2 * n + 2 * j + 3:
                    # The tail after f_j: F_n exp(w) minus the partial sum up to j.
                    partial_j = mpmath.mpf(0)
                    g = mpmath.mpf(1) / (2 * n + 1)
                    for index in range(j + 1):
                        if index > 0:
                            g = g * 2 * w / (2 * n + 2 * index + 1)
                        partial_j += g
                    tail = reference * exp_w - partial_j
                    check(f"BOY-TR-002 BOY-EQ-007 (numerical) n = {n}, w = {w_text}, k = {j}", tail <= f_j * (1 + MARGIN) + MARGIN * partial_j)


# ---------------------------------------------------------------------------
# BOY-TR-003


class UpperIntegral(sympy.Function):
    """U_c(w) = integral of exp(-q) q^(c-1) over [w, infinity), defined by its
    derivative with respect to w and its limit zero."""

    nargs = 2

    def fdiff(self, argindex=2):
        c, w = self.args
        if argindex == 2:
            return -(w ** (c - 1)) * sympy.exp(-w)
        raise sympy.ArgumentIndexError(self, argindex)


def verify_tr003() -> None:
    # BOY-EQ-105: the substitution q = w s^2, s = sqrt(q/w), ds = dq/(2 sqrt(w q)).
    n = sympy.symbols("n", positive=True)
    s_of_q = sympy.sqrt(Q / W)
    transformed = (s_of_q ** (2 * n) * sympy.exp(-W * s_of_q**2) * sympy.diff(s_of_q, Q))
    expected = sympy.exp(-Q) * Q ** (n - sympy.Rational(1, 2)) / (2 * W ** (n + sympy.Rational(1, 2)))
    check("BOY-TR-003 BOY-EQ-105", exact_zero(sympy.powsimp(sympy.expand_power_base(transformed / expected, force=True), force=True) - 1))
    # BOY-EQ-106 and BOY-EQ-107 for n <= 30.
    for order in range(MAX_ORDER + 1):
        complete = sympy.integrate(sympy.exp(-Q) * Q ** (order - sympy.Rational(1, 2)), (Q, 0, sympy.oo))
        closed = sympy.Rational(odd_double_factorial(order), 2**order) * sympy.sqrt(sympy.pi)
        check(f"BOY-TR-003 BOY-EQ-106 n = {order}", exact_zero(complete - closed))
        leading = closed / (2 * W ** (order + sympy.Rational(1, 2)))
        product = sympy.sqrt(sympy.pi / W) / 2
        for index in range(1, order + 1):
            product *= sympy.Rational(2 * index - 1, 1) / (2 * W)
        check(f"BOY-TR-003 BOY-EQ-107 n = {order}", exact_zero(leading - product))
    # BOY-EQ-108 with U_c kept as a function.
    difference = UpperIntegral(C, W) - (W ** (C - 1) * sympy.exp(-W) + (C - 1) * UpperIntegral(C - 1, W))
    check("BOY-TR-003 BOY-EQ-108 derivative", exact_zero(sympy.diff(difference, W)))
    check("BOY-TR-003 BOY-EQ-108 limit", sympy.limit(W ** (C - 1) * sympy.exp(-W), W, sympy.oo) == 0)
    # BOY-EQ-109: J applications of BOY-EQ-108 starting from c = a.
    a = sympy.symbols("a", real=True)
    expression = UpperIntegral(a, W)
    for j in range(1, 11):
        expression = expression.subs(
            UpperIntegral(a - j + 1, W),
            W ** (a - j) * sympy.exp(-W) + (a - j) * UpperIntegral(a - j, W),
        )
        expected = sympy.Integer(0)
        for k in range(j):
            coefficient = sympy.Integer(1)
            for index in range(1, k + 1):
                coefficient *= a - index
            expected += sympy.exp(-W) * coefficient * W ** (a - 1 - k)
        final = sympy.Integer(1)
        for index in range(1, j + 1):
            final *= a - index
        expected += final * UpperIntegral(a - j, W)
        check(f"BOY-TR-003 BOY-EQ-109 J = {j}", exact_zero(sympy.expand(expression - expected)))
    # BOY-EQ-111: |c_{n,n+j}| for n <= 24, j < 60, exactly in rationals at w = 1
    # (the dependence on w is the power (2w)^(n+j) on both sides).
    for order in range(25):
        for j in range(60):
            coefficient = Fraction(1)
            for index in range(1, order + j + 1):
                coefficient *= Fraction(2 * order + 1 - 2 * index, 2)
            expected_value = Fraction(odd_double_factorial(order), 2**order) * Fraction(odd_double_factorial(j), 2**j)
            check(f"BOY-TR-003 BOY-EQ-111 n = {order}, j = {j}", abs(coefficient) == expected_value)
    # BOY-EQ-110 to BOY-EQ-013, numerically.
    for w in GRID:
        # exp(-w), sqrt(pi w), and the text of w, formed once per argument.
        w_text = str(w)
        exp_minus_w = mpmath.exp(-w)
        root_pi_w = mpmath.sqrt(mpmath.pi * w)
        for order in range(25):
            value = boys_gammainc(order, w)
            leading = leading_term(order, w)
            coefficient = mpmath.mpf(1)
            partial = mpmath.mpf(0)
            for k in range(order + 60):
                if k > 0:
                    coefficient *= mpmath.mpf(2 * order + 1 - 2 * k) / (2 * w)
                if k >= order:
                    j = k - order
                    remainder = leading - exp_minus_w / (2 * w) * partial - value  # rho_{n,J}, J = k
                    bound = exp_minus_w / (2 * w) * abs(coefficient)
                    r = mpmath.mpf(odd_double_factorial(j)) / (2 * w) ** j * exp_minus_w / root_pi_w
                    check(
                        f"BOY-TR-003 BOY-EQ-012 (numerical) n = {order}, w = {w_text}, J = {k}",
                        abs(remainder) <= bound + MARGIN * leading,
                    )
                    check(
                        f"BOY-TR-003 BOY-EQ-013 (numerical) n = {order}, w = {w_text}, j = {j}",
                        abs(remainder) / leading <= r + MARGIN,
                    )
                partial += coefficient


# ---------------------------------------------------------------------------
# BOY-TR-004


def verify_tr004() -> None:
    # BOY-EQ-113 in integers: j! <= e j^(j+1/2) exp(-j), i.e.
    # j! e^(j-1) <= j^(j+1/2); with e < e_up = 271828183/10^8, it suffices that
    # (j!)^2 e_up^(2j-2) <= j^(2j+1).
    # The powers e_up^(2j-2) and (j!)^2 are built up from j - 1 to j, the same
    # integers as computed afresh for each j.
    e_up_numerator, e_up_denominator = 271828183, 10**8
    factorial_squared = 1
    numerator_power = 1  # e_up_numerator^(2j-2)
    denominator_power = 1  # e_up_denominator^(2j-2)
    for j in range(1, 2001):
        factorial_squared *= j * j
        if j > 1:
            numerator_power *= e_up_numerator**2
            denominator_power *= e_up_denominator**2
        left = factorial_squared * numerator_power
        right = j ** (2 * j + 1) * denominator_power
        check(f"BOY-TR-004 BOY-EQ-113 j = {j}", left <= right)
    check("BOY-TR-004 e < e_up", mpmath.e < mpmath.mpf(e_up_numerator) / e_up_denominator)
    # BOY-EQ-014 and BOY-EQ-017, numerically.
    for order in range(31):
        for w in [mpmath.mpf(2 * order + 1) * factor for factor in (1, mpmath.mpf("1.5"), 2, 5, 20)]:
            check(
                f"BOY-TR-004 BOY-EQ-014 (numerical) n = {order}, w = {w}",
                boys_gammainc(order, w) >= leading_term(order, w) / 2,
            )
    for w in [mpmath.mpf(1) + mpmath.mpf(k) / 4 for k in range(0, 1600)]:
        j = int(mpmath.floor(w))
        r = mpmath.mpf(odd_double_factorial(j)) / (2 * w) ** j * mpmath.exp(-w) / mpmath.sqrt(mpmath.pi * w)
        check(f"BOY-TR-004 BOY-EQ-017 (numerical) w = {w}", r <= mpmath.e**2 / mpmath.sqrt(mpmath.pi) * mpmath.exp(-2 * w))


# ---------------------------------------------------------------------------
# BOY-TR-005


def verify_tr005() -> None:
    integral = sympy.integrate(sympy.exp(-W * S**2), (S, 0, 1))
    closed = sympy.sqrt(sympy.pi / W) / 2 * sympy.erf(sympy.sqrt(W))
    check("BOY-TR-005 BOY-EQ-115", exact_zero(integral - closed))


TRANSFORMATIONS = [
    ("BOY-TR-001", verify_tr001),
    ("BOY-TR-002", verify_tr002),
    ("BOY-TR-003", verify_tr003),
    ("BOY-TR-004", verify_tr004),
    ("BOY-TR-005", verify_tr005),
]

# The transformations are independent and run in this many worker processes;
# CTest reserves as many processors for the test (PROCESSORS in
# CMakeLists.txt).
WORKERS = 3


def run_transformation(index: int) -> tuple[int, list[str], float]:
    """Runs one transformation; returns its number of checks, its failures,
    and its run time."""
    before = CHECKS
    failures_before = len(FAILURES)
    started = time.monotonic()
    TRANSFORMATIONS[index][1]()
    sys.stdout.flush()
    return CHECKS - before, FAILURES[failures_before:], time.monotonic() - started


def main() -> int:
    indices = list(range(len(TRANSFORMATIONS)))
    # Forked workers inherit the loaded modules; each returns its counts. The
    # longest transformation (BOY-TR-002) is started first. Without fork, the
    # transformations run here, one after the other.
    import multiprocessing
    if "fork" in multiprocessing.get_all_start_methods():
        order = [1, 3, 0, 2, 4]
        with multiprocessing.get_context("fork").Pool(WORKERS) as pool:
            results = dict(zip(order, pool.map(run_transformation, order, chunksize=1)))
    else:
        results = {index: run_transformation(index) for index in indices}
    checks = 0
    failures: list[str] = []
    for index in indices:
        count, transformation_failures, seconds = results[index]
        checks += count
        failures += transformation_failures
        print(f"{TRANSFORMATIONS[index][0]}: {count} checks ({seconds:.1f} s)")
    if failures:
        print(f"{len(failures)} of {checks} checks failed")
        return 1
    print(f"All {checks} checks passed (the checks marked numerical are not proofs)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
