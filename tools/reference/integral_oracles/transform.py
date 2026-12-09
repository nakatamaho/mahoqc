"""Oracle 2: Gaussian-transform quadrature (mpmath).

Nuclear-attraction (NAI-EQ-002) and electron-repulsion (ERI-EQ-004)
integrals over primitives of GBS-EQ-001 are computed from the Gaussian
transform of the inverse distance, HER-EQ-151 of
docs/derivations/integrals/one-electron-integrals.md:

    1/r = (2/sqrt(pi)) int_0^inf exp(-q^2 r^2) dq.

For fixed q the spatial integral factors over the Cartesian directions into
one-dimensional (nuclear attraction) or two-dimensional (repulsion) integrals
of polynomials times exponentials of quadratic forms. These are evaluated
in closed form: completing the square in each integration variable, shifting
the polynomial to the center, and using the Gaussian moments
int u^(2k) exp(-W u^2) du = (2k-1)!!/(2W)^k sqrt(pi/W). That is exact
arithmetic on mpf values (only rounding). The remaining integral over
q in [0, inf) is computed by mpmath.quad.

No Hermite Gaussian, no recurrence, and no Boys function is used. The
completed-square constant of several Gaussians in one variable,
sum_k w_k (x - c_k)^2 = W (x - g)^2 + sum_{j<k} w_j w_k (c_j - c_k)^2 / W,
is elementary algebra.

Work is done at dps + guard digits (guard at least MIN_GUARD_DIGITS = 10
of common). Each value comes with an absolute
companion: the same transform integral with every shift replaced by its
absolute value and u^k by |u|^k, evaluated at 20 digits. It bounds the
integral of |integrand| from above and is the scale of rounding errors (an
integral that vanishes by symmetry has rounding noise only). The quadrature
error estimate of mpmath.quad must be below 10^-(dps + 5) times the larger
of |value| and the companion, otherwise QuadratureError is raised.
"""

from __future__ import annotations

from typing import List, Sequence, Tuple

import mpmath

from .common import (DEFAULT_GUARD_DIGITS, Number, Primitive, Vector, check_dps,
                     check_exponent, check_guard, normalization_product, to_mpf)


class QuadratureError(ArithmeticError):
    """mpmath.quad did not reach the requested accuracy."""


def _binomials(n: int) -> List[int]:
    row = [1]
    for k in range(n):
        row.append(row[-1] * (n - k) // (k + 1))
    return row


def _moments(kmax: int, w, absolute: bool = False) -> list:
    """M_k = int u^k exp(-w u^2) du for k = 0..kmax (zero for odd k), or, if
    ``absolute``, int |u|^k exp(-w u^2) du = Gamma((k+1)/2) / w^((k+1)/2)."""
    if absolute:
        return [mpmath.gamma(mpmath.mpf(k + 1) / 2) / w ** (mpmath.mpf(k + 1) / 2)
                for k in range(kmax + 1)]
    out = [mpmath.mpf(0)] * (kmax + 1)
    m = mpmath.sqrt(mpmath.pi / w)
    for k in range(0, kmax + 1, 2):
        out[k] = m
        m = m * (k + 1) / (2 * w)
    return out


def _poly_mul(p: list, q: list) -> list:
    out = [mpmath.mpf(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def _linear_power(c0, c1, n: int) -> list:
    """Coefficients in t of (c0 + c1 t)^n."""
    binom = _binomials(n)
    p0 = [mpmath.mpf(1)]
    for _ in range(n):
        p0.append(p0[-1] * c0)
    out = []
    c1k = mpmath.mpf(1)
    for k in range(n + 1):
        out.append(binom[k] * p0[n - k] * c1k)
        c1k *= c1
    return out


def _gauss_poly_moment(poly: list, w, absolute: bool = False) -> object:
    """int sum_k poly[k] t^k exp(-w t^2) dt (with |t|^k if ``absolute``)."""
    mom = _moments(len(poly) - 1, w, absolute)
    step = 1 if absolute else 2
    return mpmath.fsum(poly[k] * mom[k] for k in range(0, len(poly), step))


def _three_center_1d(a, ra, xa, b, rb, xb, rc, q2, absolute=False):
    """int (x-ra)^a (x-rb)^b exp(-xa(x-ra)^2 - xb(x-rb)^2 - q2(x-rc)^2) dx.

    With ``absolute``, the absolute companion: every shift is replaced by its
    absolute value and u^k by |u|^k, which bounds the integral of the absolute
    value of the integrand from above.
    """
    w = xa + xb + q2
    g = (xa * ra + xb * rb + q2 * rc) / w
    const = (xa * xb * (ra - rb) ** 2 + xa * q2 * (ra - rc) ** 2 + xb * q2 * (rb - rc) ** 2) / w
    sa, sb = g - ra, g - rb
    if absolute:
        sa, sb = abs(sa), abs(sb)
    poly = _poly_mul(_linear_power(sa, 1, a), _linear_power(sb, 1, b))
    return mpmath.exp(-const) * _gauss_poly_moment(poly, w, absolute)


def _potential_integrand(ga_p, ra, xa, gb_p, rb, xb, rc, absolute=False):
    def f(q):
        q2 = q * q
        v = mpmath.mpf(1)
        for i in range(3):
            v *= _three_center_1d(ga_p[i], ra[i], xa, gb_p[i], rb[i], xb, rc[i], q2, absolute)
        return v
    return f


def _repulsion_1d(a, ra, xa, b, rb, xb, c, rc, xc, d, rd, xd, q2, absolute=False):
    """int int (x1-ra)^a (x1-rb)^b (x2-rc)^c (x2-rd)^d
       exp(-xa(x1-ra)^2 - xb(x1-rb)^2 - q2(x1-x2)^2 - xc(x2-rc)^2 - xd(x2-rd)^2)
       dx1 dx2 (or its absolute companion, as in _three_center_1d)."""
    # Integration over x1 for fixed x2. The x1 exponent has the three terms
    # xa (x1-ra)^2, xb (x1-rb)^2, q2 (x1-x2)^2; completing the square:
    w1 = xa + xb + q2
    # center g(x2) = (xa ra + xb rb + q2 x2)/w1 = g0 + g1 x2,
    g0 = (xa * ra + xb * rb) / w1
    g1 = q2 / w1
    # remaining exponent in x2: [xa xb (ra-rb)^2 + xa q2 (ra-x2)^2 + xb q2 (rb-x2)^2]/w1.
    # x2 exponent in total: xc (x2-rc)^2 + xd (x2-rd)^2 + (xa q2/w1)(x2-ra)^2
    #                      + (xb q2/w1)(x2-rb)^2 + xa xb (ra-rb)^2/w1.
    wa, wb = xa * q2 / w1, xb * q2 / w1
    w2 = xc + xd + wa + wb
    h = (xc * rc + xd * rd + wa * ra + wb * rb) / w2
    centers = ((xc, rc), (xd, rd), (wa, ra), (wb, rb))
    const = xa * xb * (ra - rb) ** 2 / w1
    for j in range(4):
        for k in range(j + 1, 4):
            const += centers[j][0] * centers[k][0] * (centers[j][1] - centers[k][1]) ** 2 / w2
    # With x2 = h + t: x1 - ra = u + (g(x2) - ra), g(x2) - ra = (g0 + g1 h - ra) + g1 t.
    sa0, sb0 = g0 + g1 * h - ra, g0 + g1 * h - rb
    sc0, sd0 = h - rc, h - rd
    if absolute:
        sa0, sb0, sc0, sd0 = abs(sa0), abs(sb0), abs(sc0), abs(sd0)
    mom1 = _moments(a + b, w1, absolute)
    pa = [_linear_power(sa0, g1, a - j) for j in range(a + 1)]
    pb = [_linear_power(sb0, g1, b - k) for k in range(b + 1)]
    ba, bb = _binomials(a), _binomials(b)
    inner = [mpmath.mpf(0)] * (a + b + 1)
    for j in range(a + 1):
        for k in range(b + 1):
            if (j + k) % 2 and not absolute:
                continue
            coeff = ba[j] * bb[k] * mom1[j + k]
            prod = _poly_mul(pa[j], pb[k])
            for n, v in enumerate(prod):
                inner[n] += coeff * v
    outer = _poly_mul(_poly_mul(inner, _linear_power(sc0, 1, c)), _linear_power(sd0, 1, d))
    return mpmath.exp(-const) * _gauss_poly_moment(outer, w2, absolute)


def _repulsion_integrand(gs, absolute=False):
    (pa, ra, xa), (pb, rb, xb), (pc, rc, xc), (pd, rd, xd) = gs

    def f(q):
        q2 = q * q
        v = mpmath.mpf(1)
        for i in range(3):
            v *= _repulsion_1d(pa[i], ra[i], xa, pb[i], rb[i], xb,
                               pc[i], rc[i], xc, pd[i], rd[i], xd, q2, absolute)
        return v
    return f


#: Break points of the q integral are kept only within this factor of the
#: first scale, sqrt(varpi); a nucleus that coincides with P up to rounding
#: would otherwise put a break point near 10^(dps).
_SCALE_RANGE = 10 ** 4


def _quad_q(f, scales, maxdegree=10):
    """(2/sqrt(pi)) int_0^inf f(q) dq with break points at the given scales.

    The scales are the values of q at which the character of the integrand
    changes: sqrt of each exponent and of the pair exponents (q^2 comparable
    to them) and 1/|X| (the exponential factor of the transform).
    """
    ref = scales[0]
    pts = sorted({mpmath.mpf(0)} | {s for s in scales
                                    if ref / _SCALE_RANGE <= s <= ref * _SCALE_RANGE})
    pts.append(mpmath.inf)
    value, err = mpmath.quad(f, pts, error=True, maxdegree=maxdegree)
    factor = 2 / mpmath.sqrt(mpmath.pi)
    return factor * value, factor * err


#: Decimal digits of the absolute companion, which is only a magnitude scale.
_COMPANION_DPS = 20


def _with_companion(make, scales, dps, what):
    """Value and absolute companion of a transform integral.

    ``make(absolute)`` returns the q integrand. The companion is computed
    first, and the integrand is divided by it, because the convergence test
    of mpmath.quad is absolute: an integral of 10^-40 would otherwise be
    resolved to only about dps - 40 digits. The value is accepted only if the
    quadrature error estimate is at most 10^-(dps + 5) times the larger of
    |value| and the companion.
    """
    with mpmath.workdps(_COMPANION_DPS):
        # Normalized by a sample of its own (positive) integrand, for the same
        # reason as the value.
        g = make(True)
        q0 = +scales[0]
        norm = g(q0) * q0
        if not norm > 0:
            raise QuadratureError(f"{what}: absolute companion integrand is not positive")
        companion, _ = _quad_q(lambda q: g(q) / norm, [+s for s in scales], maxdegree=6)
        companion *= norm
    if not companion > 0:
        raise QuadratureError(f"{what}: absolute companion is not positive")
    f = make(False)
    inv = 1 / companion
    v, e = _quad_q(lambda q: f(q) * inv, scales)
    v *= companion
    e *= companion
    if e > mpmath.mpf(10) ** (-(dps + 5)) * max(abs(v), companion):
        raise QuadratureError(
            f"{what}: quadrature error estimate {mpmath.nstr(e, 5)} exceeds the "
            f"requested accuracy for value {mpmath.nstr(v, 10)} "
            f"(absolute companion {mpmath.nstr(companion, 5)})")
    return v, companion


def _prep(g: Primitive):
    xe = to_mpf(g.exponent)
    check_exponent(xe)
    return tuple(g.powers), tuple(map(to_mpf, g.center)), xe


def _potential(ga: Primitive, gb: Primitive, rc: Vector, dps: int):
    pa, ra, xa = _prep(ga)
    pb, rb, xb = _prep(gb)
    rcm = tuple(map(to_mpf, rc))
    zeta = xa + xb
    p = [(xa * ra[i] + xb * rb[i]) / zeta for i in range(3)]
    dist = mpmath.sqrt(sum((p[i] - rcm[i]) ** 2 for i in range(3)))
    scales = [mpmath.sqrt(zeta), mpmath.sqrt(xa), mpmath.sqrt(xb)]
    if dist > 0:
        scales.append(1 / dist)
    return _with_companion(lambda ab: _potential_integrand(pa, ra, xa, pb, rb, xb, rcm, ab),
                           scales, dps, "nuclear attraction")


def nuclear_attraction_with_scale(ga: Primitive, gb: Primitive,
                                  nuclei: Sequence[Tuple[Number, Vector]], dps: int = 50, *,
                                  normalized: bool = False, guard: int = DEFAULT_GUARD_DIGITS):
    """([a|V|b], companion): the value of NAI-EQ-002 by Gaussian-transform
    quadrature, and an upper bound (about 20 digits) of
    sum_C |Z_C| int |G_a G_b| / |r - R_C| dr, the scale of its rounding error."""
    check_dps(dps)
    check_guard(guard)
    with mpmath.workdps(dps + guard):
        v = mpmath.mpf(0)
        scale = mpmath.mpf(0)
        for z, rc in nuclei:
            zm = to_mpf(z)
            pv, pc = _potential(ga, gb, rc, dps)
            v -= zm * pv
            scale += abs(zm) * pc
        if normalized:
            f = normalization_product((ga, gb))
            v *= f
            scale *= f
    with mpmath.workdps(dps):
        return +v, +scale


def nuclear_attraction(ga: Primitive, gb: Primitive, nuclei: Sequence[Tuple[Number, Vector]],
                       dps: int = 50, *, normalized: bool = False,
                       guard: int = DEFAULT_GUARD_DIGITS):
    """[a|V|b] of NAI-EQ-002 by Gaussian-transform quadrature."""
    return nuclear_attraction_with_scale(ga, gb, nuclei, dps, normalized=normalized,
                                         guard=guard)[0]


def electron_repulsion_with_scale(ga: Primitive, gb: Primitive, gc: Primitive, gd: Primitive,
                                  dps: int = 50, *, normalized: bool = False,
                                  guard: int = DEFAULT_GUARD_DIGITS):
    """([ab|cd], companion): the value of ERI-EQ-004 by Gaussian-transform
    quadrature, and an upper bound (about 20 digits) of the integral of the
    absolute value of the integrand."""
    check_dps(dps)
    check_guard(guard)
    with mpmath.workdps(dps + guard):
        gs = [_prep(g) for g in (ga, gb, gc, gd)]
        zeta = gs[0][2] + gs[1][2]
        eta = gs[2][2] + gs[3][2]
        p = [(gs[0][2] * gs[0][1][i] + gs[1][2] * gs[1][1][i]) / zeta for i in range(3)]
        q = [(gs[2][2] * gs[2][1][i] + gs[3][2] * gs[3][1][i]) / eta for i in range(3)]
        dist = mpmath.sqrt(sum((p[i] - q[i]) ** 2 for i in range(3)))
        scales = [mpmath.sqrt(zeta * eta / (zeta + eta)), mpmath.sqrt(zeta), mpmath.sqrt(eta)]
        scales += [mpmath.sqrt(g[2]) for g in gs]
        if dist > 0:
            scales.append(1 / dist)
        v, scale = _with_companion(lambda ab: _repulsion_integrand(gs, ab), scales, dps,
                                   "electron repulsion")
        if normalized:
            f = normalization_product((ga, gb, gc, gd))
            v *= f
            scale *= f
    with mpmath.workdps(dps):
        return +v, +scale


def electron_repulsion(ga: Primitive, gb: Primitive, gc: Primitive, gd: Primitive,
                       dps: int = 50, *, normalized: bool = False,
                       guard: int = DEFAULT_GUARD_DIGITS):
    """[ab|cd] of ERI-EQ-004 by Gaussian-transform quadrature."""
    return electron_repulsion_with_scale(ga, gb, gc, gd, dps, normalized=normalized,
                                         guard=guard)[0]
