#!/usr/bin/env python3
"""Symbolic and exact verification of the derivation of the Gaussian basis.

Derivation: docs/derivations/basis/gaussian-basis-functions.md. Normative
results: docs/formulation/basis/gaussian-basis.md. Plan:
docs/verification/basis.md, "Mathematical correctness".

Every check uses exact arithmetic (SymPy symbols, rationals, and square roots
of rationals); no floating-point number is used.

Assumptions, stated as in the derivation: exponents are positive symbols or
positive rationals (GBS-AS-002); powers a_x, a_y, a_z are nonnegative
integers; 0 <= l <= 6 (the verified range, docs/design/basis.md, "Limits");
coefficients are rationals of both signs (GBS-AS-001, GBS-AS-003).

GBS-TR-001  From GBS-EQ-101 to GBS-EQ-104 and GBS-EQ-105 (= GBS-EQ-005,
            GBS-EQ-006), using GBS-EQ-102 and GBS-EQ-103. GBS-EQ-101 is checked
            by SymPy integration for k <= 2l with a positive symbol p; then,
            for every power triple with l <= 6 and a positive symbol xi, the
            integral of G_a^2 over R^3, by SymPy integration of each
            Cartesian factor, equals GBS-EQ-103, and N_l(xi)^2 C_a^2 times it
            simplifies to 1.
GBS-TR-002  From GBS-EQ-102, GBS-EQ-104, GBS-EQ-105 to GBS-EQ-107, using
            GBS-EQ-106. For three primitives with rational exponents and
            coefficients of both signs and l = 0, ..., 6, the norm of the
            contracted function of every component a, from the exact
            one-dimensional integrals (SymPy integration with a positive
            symbol, then the rational exponents substituted), equals the
            double sum of GBS-EQ-107, independently of the component.
GBS-TR-003  From GBS-EQ-108 to GBS-EQ-111 to GBS-EQ-114 (= GBS-EQ-009 with
            GBS-EQ-010), using GBS-EQ-112 and GBS-EQ-113. The complex solid
            harmonics of GBS-EQ-108 are entered as the source writes them,
            with the complex unit and the factor sqrt(2l + 1)/sqrt(4 pi) of
            GBS-EQ-110; the real and imaginary parts scaled by GBS-EQ-111
            minus GBS-EQ-114 are the zero polynomial, for every l <= 6 and
            -l <= m <= l.
GBS-TR-004  From GBS-EQ-101 and GBS-EQ-115 to GBS-EQ-117, using GBS-EQ-116.
            Every S_lm is harmonic (its Laplacian is the zero polynomial), and
            the integrals of S_lm S_lm' exp(-r^2) over R^3 equal delta_mm'
            times that of x^(2l) exp(-r^2), exactly, for l <= 6. The
            monomial integrals are products of GBS-EQ-101 at p = 1, which
            GBS-TR-001 checked against SymPy integration. This checks
            GBS-EQ-115 without spherical harmonics.
GBS-TR-005  From GBS-EQ-008, GBS-EQ-011, GBS-EQ-013 to GBS-EQ-118 and
            GBS-EQ-119 (= GBS-EQ-014 to GBS-EQ-017). For a one-primitive shell
            of each l <= 6, U^T S_cart U equals the identity matrix exactly,
            with U of GBS-EQ-015 from the monomial coefficients of GBS-EQ-009
            and C_a, and S_cart the exact overlap block of the normalized
            Cartesian functions of the shell (GBS-EQ-008 with GBS-EQ-102).

Options: --print-solid-harmonics prints S_lm for l <= 4, for the comparison
with Table 6.3 of Helgaker, Jorgensen, and Olsen (2000) recorded in
docs/verification/basis.md, "Source fidelity" (made by a reviewer on
2026-12-09; the table is not copied into any file).

Usage: python3 tools/symbolic/verify_gaussian_basis.py [--print-solid-harmonics]

Exit status 0 when every check holds, 1 when one fails, and 77 when SymPy is
not installed (registered with CTest as SKIP_RETURN_CODE).
"""

from __future__ import annotations

import sys
from math import comb, factorial

try:
    import sympy
except ImportError:
    print("SymPy is not installed; the symbolic verification of the basis is skipped")
    sys.exit(77)

FAILURES: list[str] = []
CHECKS = 0
MAX_L = 6

X, Y, Z = sympy.symbols("x y z", real=True)
U_VARIABLE = sympy.symbols("u", real=True)
XI = sympy.symbols("xi", positive=True)
P = sympy.symbols("p", positive=True)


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


def odd_double_factorial(k: int) -> int:
    """(2k - 1)!! of GBS-EQ-004."""
    result = 1
    for i in range(1, k + 1):
        result *= 2 * i - 1
    return result


def triples(l: int) -> list[tuple[int, int, int]]:
    return [(ax, ay, l - ax - ay) for ax in range(l, -1, -1) for ay in range(l - ax, -1, -1)]


def primitive_normalization(l: int, xi: sympy.Expr) -> sympy.Expr:
    """N_l(xi) of GBS-EQ-005."""
    return (2 * xi / sympy.pi) ** sympy.Rational(3, 4) * (4 * xi) ** sympy.Rational(l, 2) / sympy.sqrt(
        odd_double_factorial(l)
    )


def component_normalization(a: tuple[int, int, int]) -> sympy.Expr:
    """C_a of GBS-EQ-006."""
    return sympy.sqrt(
        sympy.Rational(
            odd_double_factorial(sum(a)),
            odd_double_factorial(a[0]) * odd_double_factorial(a[1]) * odd_double_factorial(a[2]),
        )
    )


def moment(k: int, p: sympy.Expr) -> sympy.Expr:
    """GBS-EQ-101: the integral of u^k exp(-p u^2) over the real line."""
    if k % 2 == 1:
        return sympy.Integer(0)
    return sympy.Rational(odd_double_factorial(k // 2), 1) / (2 * p) ** (k // 2) * sympy.sqrt(sympy.pi / p)


# ---------------------------------------------------------------------------
# GBS-TR-001


def verify_tr001() -> None:
    integrals: dict[int, sympy.Expr] = {}
    for k in range(0, 4 * MAX_L + 1):
        integral = sympy.integrate(U_VARIABLE**k * sympy.exp(-P * U_VARIABLE**2), (U_VARIABLE, -sympy.oo, sympy.oo))
        integrals[k] = integral
        check(f"GBS-TR-001 GBS-EQ-101 k = {k}", exact_zero(integral - moment(k, P)))
    for l in range(MAX_L + 1):
        for a in triples(l):
            squared_norm = sympy.Integer(1)
            for power in a:
                squared_norm *= integrals[2 * power].subs(P, 2 * XI)
            expected = (sympy.pi / (2 * XI)) ** sympy.Rational(3, 2) * sympy.Rational(
                odd_double_factorial(a[0]) * odd_double_factorial(a[1]) * odd_double_factorial(a[2]), 1
            ) / (4 * XI) ** l
            check(f"GBS-TR-001 GBS-EQ-103 a = {a}", exact_zero(squared_norm - expected))
            unit = primitive_normalization(l, XI) ** 2 * component_normalization(a) ** 2 * squared_norm
            check(f"GBS-TR-001 GBS-EQ-005, GBS-EQ-006 a = {a}", exact_zero(unit - 1))


# ---------------------------------------------------------------------------
# GBS-TR-002

CONTRACTION_EXPONENTS = [sympy.Rational(27, 8), sympy.Rational(5, 8), sympy.Rational(3, 16)]
CONTRACTION_COEFFICIENTS = [sympy.Rational(-3, 10), sympy.Rational(7, 12), sympy.Rational(9, 20)]


def verify_tr002() -> None:
    # One-dimensional overlap integrals of u^a exp(-s u^2) by SymPy integration
    # with a positive symbol s, then s = xi_g + xi_g'.
    one_dimensional = {
        a: sympy.integrate(U_VARIABLE ** (2 * a) * sympy.exp(-P * U_VARIABLE**2), (U_VARIABLE, -sympy.oo, sympy.oo))
        for a in range(MAX_L + 1)
    }
    for l in range(MAX_L + 1):
        exponent = sympy.Rational(2 * l + 3, 2)
        double_sum = sympy.Integer(0)
        for g, xg in enumerate(CONTRACTION_EXPONENTS):
            for h, xh in enumerate(CONTRACTION_EXPONENTS):
                rho = 2 * sympy.sqrt(xg * xh) / (xg + xh)
                double_sum += CONTRACTION_COEFFICIENTS[g] * CONTRACTION_COEFFICIENTS[h] * rho**exponent
        for a in triples(l):
            norm = sympy.Integer(0)
            for g, xg in enumerate(CONTRACTION_EXPONENTS):
                for h, xh in enumerate(CONTRACTION_EXPONENTS):
                    overlap = sympy.Integer(1)
                    for power in a:
                        overlap *= one_dimensional[power].subs(P, xg + xh)
                    norm += (
                        CONTRACTION_COEFFICIENTS[g]
                        * CONTRACTION_COEFFICIENTS[h]
                        * primitive_normalization(l, xg)
                        * primitive_normalization(l, xh)
                        * overlap
                    )
            norm *= component_normalization(a) ** 2
            difference = sympy.radsimp(sympy.expand(norm - double_sum))
            check(f"GBS-TR-002 GBS-EQ-107 l = {l}, a = {a}", exact_zero(difference))


# ---------------------------------------------------------------------------
# GBS-TR-003


def real_solid_harmonic(l: int, m: int) -> sympy.Expr:
    """S_lm of GBS-EQ-114 (= GBS-EQ-009) with N^S_lm of GBS-EQ-010."""
    am = abs(m)
    normalization = sympy.sqrt(sympy.Rational(2 * factorial(l + am) * factorial(l - am), 2 if m == 0 else 1)) / (
        2**am * factorial(l)
    )
    ks = range(0, am + 1, 2) if m >= 0 else range(1, am + 1, 2)
    total = sympy.Integer(0)
    for t in range((l - am) // 2 + 1):
        for u in range(t + 1):
            for k in ks:
                total += (
                    sympy.Rational(-1, 4) ** t
                    * comb(l, t)
                    * comb(l - t, am + t)
                    * comb(t, u)
                    * comb(am, k)
                    * (-1) ** (k // 2)
                    * X ** (2 * t - 2 * u + am - k)
                    * Y ** (2 * u + k)
                    * Z ** (l - 2 * t - am)
                )
    return sympy.expand(normalization * total)


def complex_solid_harmonic(l: int, m: int) -> sympy.Expr:
    """Y_lm of GBS-EQ-108 with GBS-EQ-109 and GBS-EQ-110, as the source writes it."""
    am = abs(m)
    sign = 1 if m >= 0 else -1
    normalization = (
        sympy.Integer((-1) ** ((m + am) // 2))
        / (2**am * factorial(l))
        * sympy.sqrt(sympy.Rational(2 * l + 1, 1) / (4 * sympy.pi) * factorial(l + am) * factorial(l - am))
    )
    total = sympy.Integer(0)
    for t in range((l - am) // 2 + 1):
        coefficient = sympy.Rational(-1, 4) ** t * comb(l - t, am + t) * comb(l, t)
        total += coefficient * (X**2 + Y**2) ** t * Z ** (l - 2 * t - am)
    return normalization * (X + sign * sympy.I * Y) ** am * total


def verify_tr003() -> None:
    for l in range(MAX_L + 1):
        zero = sympy.expand(sympy.sqrt(4 * sympy.pi / (2 * l + 1)) * complex_solid_harmonic(l, 0))
        check(f"GBS-TR-003 l = {l}, m = 0", exact_zero(zero - real_solid_harmonic(l, 0)))
        for m in range(1, l + 1):
            y = sympy.expand(complex_solid_harmonic(l, m))
            scale = (-1) ** m * sympy.sqrt(8 * sympy.pi / (2 * l + 1))
            real_part = sympy.expand(scale * sympy.re(y))
            imaginary_part = sympy.expand(scale * sympy.im(y))
            check(f"GBS-TR-003 l = {l}, m = {m}", exact_zero(real_part - real_solid_harmonic(l, m)))
            check(f"GBS-TR-003 l = {l}, m = {-m}", exact_zero(imaginary_part - real_solid_harmonic(l, -m)))


# ---------------------------------------------------------------------------
# GBS-TR-004


def gaussian_integral(polynomial: sympy.Expr) -> sympy.Expr:
    """The integral of polynomial * exp(-r^2) over R^3, from GBS-EQ-101 at p = 1."""
    total = sympy.Integer(0)
    for (i, j, k), coefficient in sympy.Poly(polynomial, X, Y, Z).terms():
        total += coefficient * moment(i, sympy.Integer(1)) * moment(j, sympy.Integer(1)) * moment(k, sympy.Integer(1))
    return sympy.simplify(total)


def verify_tr004() -> None:
    for l in range(MAX_L + 1):
        harmonics = {m: real_solid_harmonic(l, m) for m in range(-l, l + 1)}
        reference = gaussian_integral(X ** (2 * l))
        for m, s in harmonics.items():
            laplacian = sympy.expand(sympy.diff(s, X, 2) + sympy.diff(s, Y, 2) + sympy.diff(s, Z, 2))
            check(f"GBS-TR-004 harmonic l = {l}, m = {m}", exact_zero(laplacian))
        for m in range(-l, l + 1):
            for n in range(m, l + 1):
                integral = gaussian_integral(sympy.expand(harmonics[m] * harmonics[n]))
                expected = reference if m == n else sympy.Integer(0)
                check(f"GBS-TR-004 l = {l}, m = {m}, m' = {n}", exact_zero(integral - expected))


# ---------------------------------------------------------------------------
# GBS-TR-005


def verify_tr005() -> None:
    for l in range(MAX_L + 1):
        rows = triples(l)
        columns = list(range(l, -l - 1, -1))
        transformation = sympy.zeros(len(rows), len(columns))
        for column, m in enumerate(columns):
            polynomial = sympy.Poly(real_solid_harmonic(l, m), X, Y, Z)
            for row, a in enumerate(rows):
                coefficient = polynomial.coeff_monomial(X ** a[0] * Y ** a[1] * Z ** a[2])
                transformation[row, column] = coefficient / component_normalization(a)  # GBS-EQ-015
        # The overlap of the normalized Cartesian functions of one primitive
        # shell: C_a C_b N_l^2 times the product of GBS-EQ-102 factors, which
        # is C_a C_b prod (a_i + b_i - 1)!! / (2l - 1)!! when every a_i + b_i
        # is even, and 0 otherwise.
        overlap = sympy.zeros(len(rows), len(rows))
        for i, a in enumerate(rows):
            for j, b in enumerate(rows):
                sums = [a[k] + b[k] for k in range(3)]
                if any(value % 2 for value in sums):
                    continue
                ratio = sympy.Rational(
                    odd_double_factorial(sums[0] // 2) * odd_double_factorial(sums[1] // 2) * odd_double_factorial(sums[2] // 2),
                    odd_double_factorial(l),
                )
                overlap[i, j] = component_normalization(a) * component_normalization(b) * ratio
        product = (transformation.T * overlap * transformation).applyfunc(sympy.radsimp)
        difference = product - sympy.eye(len(columns))
        check(f"GBS-TR-005 l = {l}", all(exact_zero(entry) for entry in difference))


def print_solid_harmonics() -> None:
    for l in range(5):
        for m in range(l, -l - 1, -1):
            print(f"S({l},{m:+d}) = {sympy.factor(real_solid_harmonic(l, m))}")


def main() -> int:
    if sys.argv[1:] == ["--print-solid-harmonics"]:
        print_solid_harmonics()
        return 0
    if sys.argv[1:]:
        print("usage: verify_gaussian_basis.py [--print-solid-harmonics]", file=sys.stderr)
        return 2
    for name, verify in [
        ("GBS-TR-001", verify_tr001),
        ("GBS-TR-002", verify_tr002),
        ("GBS-TR-003", verify_tr003),
        ("GBS-TR-004", verify_tr004),
        ("GBS-TR-005", verify_tr005),
    ]:
        before = CHECKS
        verify()
        print(f"{name}: {CHECKS - before} checks")
    if FAILURES:
        print(f"{len(FAILURES)} of {CHECKS} checks failed")
        return 1
    print(f"All {CHECKS} checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
