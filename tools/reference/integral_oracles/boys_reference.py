"""Boys-function values for oracle 3, independent of any MahoQC algorithm.

F_n(w) is defined by BOY-EQ-001 (docs/formulation/integrals/boys-function.md).
Each value is computed twice, at the requested precision plus guard digits:

1. by mpmath.gammainc through BOY-EQ-008 (lower incomplete gamma integral),
   with F_n(0) = 1/(2n + 1) of BOY-EQ-002 at w = 0; and
2. by mpmath.quad of the defining integral BOY-EQ-001 over s in [0, 1];

and for n = 0 a third time,

3. by mpmath.erf through BOY-EQ-016.

All routes must agree to the requested precision plus half the guard
digits, otherwise BoysMismatch is raised; the gammainc value is returned.
No route is the downward recursion, the series, or the asymptotic
expansion that MahoQC implements. The guard must be at least
MIN_GUARD_DIGITS = 10 (common).
"""

from __future__ import annotations

import functools

import mpmath

from .common import DEFAULT_GUARD_DIGITS, check_guard


class BoysMismatch(ArithmeticError):
    """The gammainc, quadrature (and, for n = 0, erf) values of F_n(w) disagree."""


def boys_gammainc(n: int, w):
    """F_n(w) by BOY-EQ-008 (w > 0) and BOY-EQ-002 (w = 0), current precision."""
    if w == 0:
        return mpmath.mpf(1) / (2 * n + 1)
    a = mpmath.mpf(2 * n + 1) / 2
    return mpmath.gammainc(a, 0, w) / (2 * w ** a)


def _quad_points(n: int, w):
    """Break points in [0, 1] around the peak of s^(2n) exp(-w s^2)."""
    pts = {mpmath.mpf(0), mpmath.mpf(1)}
    if w > 1:
        width = 1 / mpmath.sqrt(w)
        peak = mpmath.sqrt(mpmath.mpf(n) / w) if n > 0 else mpmath.mpf(0)
        for k in (-8, -4, -2, -1, 0, 1, 2, 4, 8, 16, 32):
            s = peak + k * width
            if 0 < s < 1:
                pts.add(s)
    return sorted(pts)


def boys_quad(n: int, w):
    """F_n(w) by mpmath.quad of BOY-EQ-001, current precision.

    For w > 1 the integration variable is scaled, s = y / sqrt(w), so that
    F_n(w) = w^-(n + 1/2) int_0^sqrt(w) y^(2n) exp(-y^2) dy; this keeps the
    peak of the integrand at a fixed width for mpmath.quad.
    """
    two_n = 2 * n
    pts = _quad_points(n, w)
    if w <= 1:
        return mpmath.quad(lambda s: s ** two_n * mpmath.exp(-w * s * s), pts)
    sw = mpmath.sqrt(w)
    val = mpmath.quad(lambda y: y ** two_n * mpmath.exp(-y * y), [p * sw for p in pts])
    return val / sw ** (two_n + 1)


def boys_erf(w):
    """F_0(w) by BOY-EQ-016 (w > 0), current precision."""
    if w == 0:
        return mpmath.mpf(1)
    r = mpmath.sqrt(w)
    return mpmath.sqrt(mpmath.pi) / (2 * r) * mpmath.erf(r)


@functools.lru_cache(maxsize=200000)
def _boys_cached(n: int, w_key, prec: int, dps: int):
    with mpmath.workprec(prec):
        w = mpmath.mpf(w_key)
        g = boys_gammainc(n, w)
        tol = mpmath.mpf(10) ** (-dps) * abs(g)
        others = [("quad", boys_quad(n, w))]
        if n == 0:
            others.append(("erf", boys_erf(w)))
        for name, q in others:
            if abs(g - q) > tol:
                raise BoysMismatch(
                    f"F_{n}({mpmath.nstr(w, 20)}): gammainc {mpmath.nstr(g, dps)} "
                    f"and {name} {mpmath.nstr(q, dps)} disagree at {dps} digits")
        return g


def boys(n: int, w, dps: int, guard: int = DEFAULT_GUARD_DIGITS):
    """F_n(w) checked to ``dps`` digits; computed with ``guard`` extra digits.

    ``w`` is an mpf (or anything mpmath accepts); the returned mpf carries
    the precision of the computation (dps + guard digits).
    """
    if n < 0 or w < 0:
        raise ValueError("Boys function needs n >= 0 and w >= 0")
    check_guard(guard)
    with mpmath.workdps(dps + guard):
        prec = mpmath.mp.prec
        w_key = mpmath.mpf(w)
        return _boys_cached(n, w_key, prec, dps + guard // 2)


def boys_list(nmax: int, w, dps: int, guard: int = DEFAULT_GUARD_DIGITS):
    """[F_0(w), ..., F_nmax(w)], each checked as in ``boys``."""
    check_guard(guard)
    return [boys(n, w, dps, guard) for n in range(nmax + 1)]
