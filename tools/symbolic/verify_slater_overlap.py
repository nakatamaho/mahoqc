#!/usr/bin/env python3
"""Verification of docs/derivations/nddo/slater-overlap.md, STO-TR-001 to STO-TR-007.

Exact rational and polynomial arithmetic: nothing is rounded, every difference must vanish. Kinds of evidence:

  proof    an identity in symbols, for every value of them (for the quantum numbers named).
  finite   exact, for the quantum numbers, exponents and orders of the series that are run.
  control  a comparison that must NOT hold.

Assumptions: STO-AS-001 (real functions, n >= 1 for s, n >= 2 for p in the overlap formulas, positive exponents, R > 0).
The quantum numbers 1 to 6 are those of the valence shells of PM6.

Transformations (source -> target):
STO-TR-001  STO-EQ-001 -> STO-EQ-101, 110: normalization, and the prefactor in p and q alone.
STO-TR-002  STO-EQ-102 -> STO-EQ-103, 104: elliptic coordinates, distances, volume element, angular factors.
STO-TR-003  STO-EQ-105 -> STO-EQ-005: integrands as polynomials in u, s, t.
STO-TR-004  STO-EQ-106 -> STO-EQ-006, 007: integrals over u and over eta, as power series in q.
STO-TR-005  STO-EQ-107 -> STO-EQ-008: majorants of the signed factors.
STO-TR-006  STO-EQ-004 -> STO-EQ-108: limit of coinciding centers, an independent one-center integral.
STO-TR-007  STO-EQ-004 -> STO-EQ-109: closed forms for equal exponents.

Usage: verify_slater_overlap.py
Exit status: 0 if every check holds, 1 otherwise, 77 without SymPy.
"""

import itertools
import sys
from fractions import Fraction as F
from math import comb, factorial

try:
    import sympy as sp
except ImportError:
    print("SKIP: SymPy is not available")
    sys.exit(77)

FAILURES = []
SHELLS = range(1, 7)
KINDS = ("ss", "sz", "zs", "zz", "xx")


def check(name, ok, kind):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


def allowed(kind, na, nb):
    return (kind in ("ss", "sz") or na >= 2) and (kind in ("ss", "zs") or nb >= 2)


# ---- polynomials in (u, s, t) as dictionaries ------------------------------------------------
def product(*factors):
    result = {(0, 0, 0): F(1)}
    for factor in factors:
        new = {}
        for a, x in result.items():
            for b, y in factor.items():
                key = tuple(i + j for i, j in zip(a, b))
                new[key] = new.get(key, 0) + x * y
        result = new
    return result


RA = {(1, 0, 0): F(1), (0, 1, 0): F(1)}
RB = {(1, 0, 0): F(1), (0, 0, 1): F(1)}
ZA = {(0, 1, 0): F(1), (1, 1, 0): F(1, 2), (1, 0, 1): F(-1, 2)}
ZB = {(0, 0, 1): F(-1), (1, 1, 0): F(1, 2), (1, 0, 1): F(-1, 2)}
XX = {(2, 1, 1): F(1), (1, 1, 1): F(2)}


def weights(kind, na, nb):
    """STO-EQ-005: the rational part of the prefactor and the polynomial."""
    if kind == "ss":
        return F(1, 2), product(*[RA] * na, *[RB] * nb)
    if kind == "sz":
        return F(1, 2), product(*[RA] * na, *[RB] * (nb - 1), ZB)
    if kind == "zs":
        return F(1, 2), product(*[RA] * (na - 1), *[RB] * nb, ZA)
    if kind == "zz":
        return F(3, 2), product(*[RA] * (na - 1), *[RB] * (nb - 1), ZA, ZB)
    return F(3, 4), product(*[RA] * (na - 1), *[RB] * (nb - 1), XX)


# ---- STO-TR-001 to 003 -----------------------------------------------------------------------
r, z, c, x, e, u, s, t, R = sp.symbols("r zeta c xi eta u s t R", positive=True)
for n in SHELLS:
    integral = sp.integrate(r**(2 * n) * sp.exp(-2 * z * r), (r, 0, sp.oo))
    check(f"normalization, n={n}", sp.simplify(integral * (2 * z)**(2 * n + 1) / sp.factorial(2 * n) - 1) == 0, "proof")

# STO-EQ-110, squared: both sides are positive
pp, qq = sp.symbols("p q", positive=True)
ok = True
for na, nb in itertools.product(SHELLS, repeat=2):
    norms = [(2 * zeta)**(2 * n + 1) / sp.factorial(2 * n) for zeta, n in (((pp + qq) / R, na), ((pp - qq) / R, nb))]
    target = (pp + qq)**(2 * na + 1) * (pp - qq)**(2 * nb + 1) / (sp.factorial(2 * na) * sp.factorial(2 * nb))
    ok &= sp.simplify(norms[0] * norms[1] * (R / 2)**(2 * (na + nb + 1)) / target - 1) == 0
check("prefactor in p and q", ok, "proof")
check("no power of u above n_a + n_b", all(max(k for k, _, _ in weights(kind, na, nb)[1]) <= na + nb for kind in KINDS
                                            for na, nb in itertools.product(SHELLS, repeat=2) if allowed(kind, na, nb)), "proof")

axis = R * (1 + x * e) / 2
radius2 = R**2 * (x**2 - 1) * (1 - e**2) / 4
ra, rb = R * (x + e) / 2, R * (x - e) / 2
check("distances to both centers", sp.expand(radius2 + axis**2 - ra**2) == 0 and
      sp.expand(radius2 + (axis - R)**2 - rb**2) == 0, "proof")
# rho drho dz = (1/2) d(rho^2) dz
jacobian = sp.Matrix([[sp.diff(radius2, x), sp.diff(radius2, e)], [sp.diff(axis, x), sp.diff(axis, e)]]).det() / 2
check("volume element", sp.expand(jacobian - (R / 2)**3 * (x**2 - e**2)) == 0, "proof")

inside = {x: 1 + u, e: s - 1}
half = R / 2
measure = (R / 2)**3 * (x**2 - e**2)
source = {"ss": sp.Integer(1), "sz": (axis - R) / rb, "zs": axis / ra, "zz": axis * (axis - R) / (ra * rb),
          "xx": radius2 / (ra * rb)}
for kind in KINDS:
    ok = True
    for na, nb in itertools.product(SHELLS, repeat=2):
        if not allowed(kind, na, nb) or na + nb > 8:
            continue
        # angular integral: 2 pi / (4 pi) without, pi / (4 pi) with cos^2 of the azimuth, times 3 for two p functions;
        # one factor sqrt(3) for a single p function is kept apart
        angular = {"ss": sp.Rational(1, 2), "sz": sp.Rational(1, 2), "zs": sp.Rational(1, 2), "zz": sp.Rational(3, 2),
                   "xx": sp.Rational(3, 4)}[kind]
        direct = sp.cancel(angular * ra**(na - 1) * rb**(nb - 1) * source[kind] * measure / half**(na + nb + 1))
        factor, polynomial = weights(kind, na, nb)
        target = sum(sp.Rational(v.numerator, v.denominator) * u**k * s**i * t**j for (k, i, j), v in polynomial.items())
        ok &= sp.expand((direct.subs(inside) - factor * target).subs(t, 2 - s)) == 0
    check(f"integrand {kind} in u, s, t, n_a + n_b <= 8", ok, "proof")


# ---- STO-TR-004 ------------------------------------------------------------------------------
def moment(i, j, m):
    """Integral of (1+eta)^i (1-eta)^j eta^m over [-1, 1]."""
    total = F(0)
    for a in range(i + 1):
        for b in range(j + 1):
            k = a + b + m
            if k % 2 == 0:
                total += comb(i, a) * comb(j, b) * (-1)**b * F(2, k + 1)
    return total


def b_series(i, j, order):
    """Coefficients of q^m of the integral STO-EQ-106."""
    return [(-1)**m * moment(i, j, m) / factorial(m) for m in range(order + 1)]


def kummer(i, j, sign, order):
    """Coefficients of q^m of STO-EQ-006 in the form for q >= 0 (sign = 1) or q <= 0 (sign = -1)."""
    a, b = (j if sign > 0 else i) + 1, i + j + 2
    series, term = [], F(2**(i + j + 1) * factorial(i) * factorial(j), factorial(i + j + 1))
    for m in range(order + 1):
        series.append(term * (2 * sign)**m)
        term *= F(a + m, (b + m) * (m + 1))
    decay = [F((-sign)**m, factorial(m)) for m in range(order + 1)]
    return [sum(series[k] * decay[m - k] for k in range(m + 1)) for m in range(order + 1)]


check("integral over u, powers 0 to 14",
      all(sp.simplify(sp.integrate(u**k * sp.exp(-z * u), (u, 0, sp.oo)) - sp.factorial(k) / z**(k + 1)) == 0
          for k in range(15)), "proof")
ok = all(b_series(i, j, 20) == kummer(i, j, sign, 20) for i in range(14) for j in range(14) for sign in (1, -1))
check("integral over eta: both forms, 21 coefficients in q, i, j <= 13", ok, "finite")
check("control: the forms with i and j exchanged", b_series(3, 1, 6) != kummer(1, 3, 1, 6), "control")

# ---- STO-TR-005 ------------------------------------------------------------------------------
for name, signed, positive in (("z_a", ZA, RA), ("z_b", ZB, RB)):
    majorant = sum(sp.Rational(abs(v)) * u**k * s**i * t**j for (k, i, j), v in signed.items())
    bound = sum(sp.Rational(v) * u**k * s**i * t**j for (k, i, j), v in positive.items())
    check(f"majorant of {name} is the distance", sp.expand((majorant - bound).subs(t, 2 - s)) == 0, "proof")


# ---- STO-TR-006: power series in R, exact ------------------------------------------------------
def limit_series(kind, na, nb, za, zb):
    """Coefficients of R^m, m <= 0, of the overlap without the normalization constants."""
    factor, polynomial = weights(kind, na, nb)
    p, q = (za + zb) / 2, (za - zb) / 2
    top = na + nb + 1
    result = {}
    for (k, i, j), w in polynomial.items():
        lead = top - (k + 1)                     # power of R in (R/2)^top / p^(k+1)
        need = -lead
        if need < 0:
            continue
        # exp(-pR) B_ij(qR) up to R^need
        b = [v * q**m for m, v in enumerate(b_series(i, j, need))]
        d = [(-p)**m / F(factorial(m)) for m in range(need + 1)]
        for m in range(need + 1):
            value = sum(b[a] * d[m - a] for a in range(m + 1))
            result[lead + m] = result.get(lead + m, 0) + factor * w * factorial(k) / p**(k + 1) / F(2)**top * value
    return result


ok = vanish = True
for kind in KINDS:
    for na, nb in itertools.product((1, 2, 3, 4, 6), repeat=2):
        if not allowed(kind, na, nb):
            continue
        for za, zb in ((F(5, 4), F(2)), (F(6), F(11, 10)), (F(1), F(1))):
            series = limit_series(kind, na, nb, za, zb)
            vanish &= all(v == 0 for m, v in series.items() if m < 0)
            expected = F(factorial(na + nb)) / (za + zb)**(na + nb + 1) if kind in ("ss", "zz", "xx") else F(0)
            ok &= series.get(0, F(0)) == expected
check("no negative power of R for coinciding centers", vanish, "finite")
check("one-center integral for coinciding centers, all five kinds", ok, "finite")

# ---- STO-TR-007 ------------------------------------------------------------------------------
p = sp.Symbol("p", positive=True)


def equal_exponents(kind, n):
    factor, polynomial = weights(kind, n, n)
    total = 0
    for (k, i, j), w in polynomial.items():
        m = moment(i, j, 0)
        total += sp.Rational((factor * w * factorial(k) * m).numerator, (factor * w * factorial(k) * m).denominator) / p**(k + 1)
    # normalization (2 zeta)^(2n+1)/(2n)!, zeta = p/R, times (R/2)^(2n+1)
    return sp.expand(total * p**(2 * n + 1) / sp.factorial(2 * n))


closed = {("ss", 1): 1 + p + p**2 / 3,
          ("ss", 2): 1 + p + sp.Rational(4, 9) * p**2 + p**3 / 9 + p**4 / 45,
          ("zz", 2): 1 + p + p**2 / 5 - sp.Rational(2, 15) * p**3 - p**4 / 15,
          ("xx", 2): 1 + p + sp.Rational(2, 5) * p**2 + p**3 / 15}
for (kind, n), value in closed.items():
    check(f"closed form {kind}, n={n}", sp.expand(equal_exponents(kind, n) - value) == 0, "proof")

print(f"{len(FAILURES)} failures")
sys.exit(1 if FAILURES else 0)
