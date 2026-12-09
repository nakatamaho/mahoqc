"""Oracle 1: exact integrals for low angular momentum (SymPy).

Overlap and kinetic energy of two primitives of GBS-EQ-001 are integrated
exactly from their defining integrals, OVL-EQ-003 and KIN-EQ-003
(docs/formulation/integrals/molecular-integrals.md), for rational exponents
and centers:

- the integrand factors into one-dimensional integrals, one per Cartesian
  direction (the primitives are products of directional factors);
- for the kinetic energy, the second derivative of the directional factor of
  the second function is formed by SymPy differentiation (not by KIN-EQ-002);
- each one-dimensional integrand is a polynomial in x times exp(Q(x)) with a
  quadratic Q, collected by SymPy; Q is completed to a square and the
  polynomial re-expanded about its center; the Gaussian moments
  int y^k exp(-p y^2) dy are obtained once per k by sympy.integrate with a
  positive symbol p.

No Hermite expansion, no recurrence of the formulation, and no Gaussian
product formula of the formulation is used. Results are exact SymPy
expressions; overlap_cofactor and kinetic_cofactor return the rational
factor c with value = c (pi/zeta)^(3/2) exp(-xi_ab |R_a - R_b|^2), where the
exponential and power factor are checked to cancel exactly.

For s functions, the nuclear attraction and the repulsion are given by the
closed forms of S. F. Boys, Proc. R. Soc. Lond. A 200, 542 (1950),
Eqs. (17) and (26) (equation numbers of the paper), with Boys' F of his
Eq. (16), which is F_0 of BOY-EQ-001, written through erf (BOY-EQ-016).
"""

from __future__ import annotations

import functools
from fractions import Fraction
from typing import Sequence, Tuple

import mpmath
import sympy as sp

from .common import Primitive, Number, Vector, to_fraction

_X = sp.Symbol("x", real=True)
_Y = sp.Symbol("y", real=True)
_P = sp.Symbol("p", positive=True)


def _rat(v: Number) -> sp.Rational:
    f = to_fraction(v)
    return sp.Rational(f.numerator, f.denominator)


@functools.lru_cache(maxsize=None)
def _moment(k: int) -> sp.Expr:
    """int_{-inf}^{inf} y^k exp(-p y^2) dy by sympy.integrate, p > 0 symbolic."""
    return sp.integrate(_Y ** k * sp.exp(-_P * _Y ** 2), (_Y, -sp.oo, sp.oo))


def _integrate_poly_gauss(poly: sp.Expr, quad: sp.Expr) -> sp.Expr:
    """Exact int poly(x) exp(quad(x)) dx for a polynomial ``poly`` and a quadratic
    ``quad`` with negative leading coefficient; both with rational coefficients."""
    q = sp.Poly(sp.expand(quad), _X)
    if q.degree() != 2:
        raise ValueError("exponent must be quadratic in x")
    c2, c1, c0 = (q.coeff_monomial(_X ** 2), q.coeff_monomial(_X), q.coeff_monomial(1))
    p = -c2
    if not p > 0:
        raise ValueError("exponent is not a decaying Gaussian")
    # quad = -p (x - x0)^2 + const
    x0 = c1 / (2 * p)
    const = c0 + c1 ** 2 / (4 * p)
    shifted = sp.Poly(sp.expand(poly.subs(_X, _Y + x0)), _Y)
    total = sp.Integer(0)
    for (k,), coeff in shifted.terms():
        total += coeff * _moment(k).subs(_P, p)
    return sp.exp(const) * total


@functools.lru_cache(maxsize=None)
def _one_dim(a: int, b: int, xa: sp.Rational, ra: sp.Rational, xb: sp.Rational,
             rb: sp.Rational, second_derivative: bool) -> sp.Expr:
    """int (x-ra)^a e^{-xa (x-ra)^2} g_b(x) dx, with g_b the factor of the
    second function or, if ``second_derivative``, its second derivative."""
    fb = (_X - rb) ** b * sp.exp(-xb * (_X - rb) ** 2)
    if second_derivative:
        fb = sp.diff(fb, _X, 2)
    # Collect fb = poly_b(x) exp(-xb (x - rb)^2).
    poly_b = sp.expand(sp.powsimp(sp.expand(fb * sp.exp(xb * (_X - rb) ** 2))))
    if poly_b.has(sp.exp):
        raise ArithmeticError("failed to separate polynomial and Gaussian factor")
    poly = sp.expand((_X - ra) ** a * poly_b)
    quad = -xa * (_X - ra) ** 2 - xb * (_X - rb) ** 2
    return _integrate_poly_gauss(poly, quad)


def _args(ga: Primitive, gb: Primitive, i: int):
    return (_rat(ga.exponent), _rat(ga.center[i]), _rat(gb.exponent), _rat(gb.center[i]))


def overlap(ga: Primitive, gb: Primitive) -> sp.Expr:
    """Exact [a|b] of OVL-EQ-003 (defining integral) as a SymPy expression."""
    out = sp.Integer(1)
    for i in range(3):
        out *= _one_dim(ga.powers[i], gb.powers[i], *_args(ga, gb, i), False)
    return out


def kinetic(ga: Primitive, gb: Primitive) -> sp.Expr:
    """Exact [a|T|b] of KIN-EQ-003 (defining integral) as a SymPy expression."""
    s = [_one_dim(ga.powers[i], gb.powers[i], *_args(ga, gb, i), False) for i in range(3)]
    d = [_one_dim(ga.powers[i], gb.powers[i], *_args(ga, gb, i), True) for i in range(3)]
    return -sp.Rational(1, 2) * (d[0] * s[1] * s[2] + s[0] * d[1] * s[2] + s[0] * s[1] * d[2])


def _base(ga: Primitive, gb: Primitive) -> sp.Expr:
    xa, xb = _rat(ga.exponent), _rat(gb.exponent)
    zeta = xa + xb
    r2 = sum((_rat(ga.center[i]) - _rat(gb.center[i])) ** 2 for i in range(3))
    return (sp.pi / zeta) ** sp.Rational(3, 2) * sp.exp(-xa * xb / zeta * r2)


def _cofactor(expr: sp.Expr, ga: Primitive, gb: Primitive) -> Fraction:
    ratio = sp.simplify(sp.powsimp(expr / _base(ga, gb), force=True))
    if not ratio.is_Rational:
        raise ArithmeticError(f"exact integral is not rational times the base: {ratio}")
    return Fraction(int(ratio.p), int(ratio.q))


def overlap_cofactor(ga: Primitive, gb: Primitive) -> Fraction:
    """c with [a|b] = c (pi/zeta)^(3/2) exp(-xi_ab |R_a - R_b|^2), exactly."""
    return _cofactor(overlap(ga, gb), ga, gb)


def kinetic_cofactor(ga: Primitive, gb: Primitive) -> Fraction:
    """c with [a|T|b] = c (pi/zeta)^(3/2) exp(-xi_ab |R_a - R_b|^2), exactly."""
    return _cofactor(kinetic(ga, gb), ga, gb)


def _boys_F(z: sp.Expr) -> sp.Expr:
    """Boys (1950), Eq. (16): F(z) = z^(-1/2) int_0^sqrt(z) e^(-u^2) du (= F_0)."""
    if z == 0:
        return sp.Integer(1)
    return sp.sqrt(sp.pi) / (2 * sp.sqrt(z)) * sp.erf(sp.sqrt(z))


def _dist2(r1: Sequence[sp.Expr], r2: Sequence[sp.Expr]) -> sp.Expr:
    return sum((r1[i] - r2[i]) ** 2 for i in range(3))


def _s_only(*gs: Primitive) -> None:
    for g in gs:
        if any(g.powers):
            raise ValueError("the closed forms of Boys (1950) are for s functions only")


def nuclear_attraction_s(ga: Primitive, gb: Primitive,
                         nuclei: Sequence[Tuple[Number, Vector]]) -> sp.Expr:
    """[s|V|s] of NAI-EQ-002 by Boys (1950), Eq. (17): exact SymPy expression.

    Boys' Eq. (17) is the attraction integral without the factor -Z_C, which
    is applied here as in NAI-EQ-002.
    """
    _s_only(ga, gb)
    a, b = _rat(ga.exponent), _rat(gb.exponent)
    ra = [_rat(c) for c in ga.center]
    rb = [_rat(c) for c in gb.center]
    p = [(a * ra[i] + b * rb[i]) / (a + b) for i in range(3)]  # Boys Eq. (14)
    total = sp.Integer(0)
    for z, rc in nuclei:
        rcr = [_rat(c) for c in rc]
        val = 2 * sp.pi / (a + b) * sp.exp(-_dist2(ra, rb) * a * b / (a + b)) \
            * _boys_F(_dist2(rcr, p) * (a + b))
        total -= _rat(z) * val
    return total


def electron_repulsion_s(ga: Primitive, gb: Primitive, gc: Primitive, gd: Primitive) -> sp.Expr:
    """[ss|ss] of ERI-EQ-004 by Boys (1950), Eq. (26): exact SymPy expression."""
    _s_only(ga, gb, gc, gd)
    a, b, c, d = (_rat(g.exponent) for g in (ga, gb, gc, gd))
    ra, rb, rc, rd = ([_rat(v) for v in g.center] for g in (ga, gb, gc, gd))
    p = [(a * ra[i] + b * rb[i]) / (a + b) for i in range(3)]  # Boys Eq. (25)
    q = [(c * rc[i] + d * rd[i]) / (c + d) for i in range(3)]
    return 2 * sp.pi ** sp.Rational(5, 2) / ((a + b) * (c + d) * sp.sqrt(a + b + c + d)) \
        * sp.exp(-_dist2(ra, rb) * a * b / (a + b) - _dist2(rc, rd) * c * d / (c + d)) \
        * _boys_F(_dist2(p, q) * (a + b) * (c + d) / (a + b + c + d))


def evaluate(expr: sp.Expr, dps: int):
    """Numerical value of an exact expression as mpf at ``dps`` digits."""
    with mpmath.workdps(dps):
        return mpmath.mpf(sp.N(expr, dps + 10))
