"""Oracle 3: Obara-Saika recurrences with the Head-Gordon-Pople horizontal step.

Primitive Cartesian integrals of docs/formulation/integrals/molecular-integrals.md
(OVL-EQ-003, KIN-EQ-003, NAI-EQ-002, ERI-EQ-004 define the integrals; their
McMurchie-Davidson right-hand sides are NOT used here) over the primitives
G_a of GBS-EQ-001, evaluated by recurrences of

  [OS]  S. Obara and A. Saika, J. Chem. Phys. 84, 3963 (1986);
  [HGP] M. Head-Gordon and J. A. Pople, J. Chem. Phys. 89, 5777 (1988).

Equation numbers below are those of the papers, not MahoQC IDs. Symbols
of the papers are mapped to MahoQC notation (docs/formulation/notation.md):
OS zeta_a, zeta_b -> xi_a, xi_b; OS zeta -> zeta; OS xi -> xi_ab;
OS eta -> eta; OS rho -> vartheta; OS N_i(a) -> a_i; OS (0_A||0_B) -> the
s-type overlap. The OS functions phi(r; zeta, n, R) of OS Eq. (1) are the
unnormalized G_a of GBS-EQ-001.

Recurrences used:

- Overlap: OS Eq. (A2) raises the power of the first function; base OS
  Eq. (22). The second function is built with the one-electron analogue of
  HGP Eq. (17), from (x_i - B_i) = (x_i - A_i) + (A_i - B_i):
  (a||b+1_i) = (a+1_i||b) + (A_i - B_i)(a||b). It holds for any
  multiplicative operator; HGP state only the two-electron form.
- Kinetic energy: OS Eq. (A12) raises the first function, with base OS
  Eq. (A13). The horizontal step does not hold for -nabla^2/2 (the operator
  acts on the second factor), so the second function is raised by OS
  Eq. (A12) with the roles of the two functions exchanged, which follows
  from the symmetry KIN-EQ-103 and relabelling (A <-> B, xi_a <-> xi_b).
- Nuclear attraction: OS Eq. (A19) for the auxiliary integrals of order m
  with the second function an s function; base OS Eqs. (A20)-(A21); then
  the one-electron analogue of HGP Eq. (17) (as for the overlap) for the
  second function. The sign and the charges of NAI-EQ-002 are applied at
  the end.
- Electron repulsion: OS Eq. (39) (= HGP Eq. (6)) raises the first function
  of the bra with the second functions of bra and ket s functions; the same
  recurrence for the ket (electron labels exchanged, ERI-EQ-106, as used in
  OS Table I) raises the first function of the ket; base OS Eqs. (44)-(47)
  (= HGP Eqs. (12)-(15)); then HGP Eq. (17) at m = 0 (the primitive
  horizontal step; HGP Eq. (18) is its contracted form) moves angular
  momentum from position 1 to 2 of the bra; the same step from position 3
  to 4 of the ket is described in the text of HGP, without an equation
  number.

Boys values come from boys_reference (mpmath gammainc, quad, and erf for
n = 0), not from any MahoQC algorithm.

Precision and self-verification
-------------------------------

Numerical functions work at dps + guard decimal digits (guard defaults to
DEFAULT_GUARD_DIGITS = 50 of this module, and must be at least
MIN_GUARD_DIGITS = 10) and return mpf values rounded to dps digits.

With ``verify=True`` (the default of every public numerical function) each
value is evaluated twice, at dps + guard and at dps + guard + dps digits.
The two values x and y must agree to dps digits, |x - y| <= 10^-dps |y|;
the value y is then returned, rounded to dps digits. A value that fails
this test is accepted only if it is zero at precision dps: both values are
at most 10^-dps C and |x - y| <= 10^-dps C, where C is the Cauchy-Schwarz
bound of the value, an upper bound of its magnitude that follows from the
positive semidefiniteness of each operator for real functions:

  |[a|b]|   <= ([a|a] [b|b])^(1/2),
  |[a|T|b]| <= ([a|T|a] [b|T|b])^(1/2),
  |[a|V|b]| <= sum_C |Z_C| ([a|1/r_C|a] [b|1/r_C|b])^(1/2),
  |[ab|cd]| <= ([ab|ab] [cd|cd])^(1/2),

with the diagonal integrals evaluated by this oracle at dps + guard + dps
digits (only their magnitude matters). A value that vanishes by symmetry
but is not computed as an exact zero (for example when rounding of the
pair center leaves a tiny nonzero shift) is thus accepted with absolute
accuracy 10^-dps C. Otherwise PrecisionLossError is raised. Pass a dict as
``info`` to learn which values were accepted as zero-level (key
"zero_level") and their bounds (key "bound").

The double evaluation is sound because the cancellation in the recurrences
is a property of the input (exponents, centers, angular momentum), not of
the working precision: with a loss of L digits the first value is correct
to about dps + guard - L digits and the second to dps + guard + dps - L, so
their difference measures the error of the first; the test fails when L
exceeds guard (up to the rounding of the last digit).

Validated region of DEFAULT_GUARD_DIGITS (measured loss L against a
reference evaluated with 120 more digits, worst of sampled components,
l <= 6 per function, centers along a general direction):

- overlap, kinetic, nuclear attraction: exponent ratio up to 10^10
  (0.01 and 10^8), center distance up to 20 bohr: L <= 41;
- repulsion: exponent ratio up to 2 x 10^5 (0.05 and 10^4), distance up to
  20 bohr: L <= 45 (diffuse function first in each pair; tight first, or
  tight and diffuse pairs, L <= 9); ratio 10^8 (0.01 and 10^6) at 6 to 20
  bohr: L = 52 to 66, outside the region (verification raises; use a
  larger guard);
- exponents within a factor of 6, distance up to 20 bohr: L <= 9.

Outside this region the verification decides; a raised PrecisionLossError
is cured by a larger ``guard``.

The *_rational functions return exact rational cofactors
(fractions.Fraction) for rational input; they need no verification.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Iterable, Sequence, Tuple

import mpmath

from .boys_reference import boys_list
from .common import MIN_GUARD_DIGITS  # noqa: F401 - re-exported, see the module documentation
from .common import (Number, Primitive, Shell, Vector, check_dps, check_exponent, check_guard,
                     normalization_product, to_fraction, to_mpf)

#: Guard digits of oracle 3. The horizontal step across distant centers and
#: the vertical step with widely different exponents lose digits; see the
#: validated region in the module documentation (loss up to about 45 digits
#: for l = 6 quartets with exponents 10^4 and 0.05, centers 20 bohr apart).
DEFAULT_GUARD_DIGITS = 50


class PrecisionLossError(ArithmeticError):
    """The evaluations at guard and guard + dps digits disagree at dps digits."""


_UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def _sub(a, i, k=1):
    return tuple(a[j] - k if j == i else a[j] for j in range(3))


def _add(a, i, k=1):
    return tuple(a[j] + k if j == i else a[j] for j in range(3))


def _first_nonzero(a):
    """Direction used to lower a power: the first with a nonzero power."""
    for i in range(3):
        if a[i] > 0:
            return i
    return -1


class _PairData:
    """Pair quantities GPT-EQ-001 to GPT-EQ-003 in a given arithmetic."""

    def __init__(self, xa, ra, xb, rb):
        self.xa, self.xb = xa, xb
        self.ra, self.rb = ra, rb
        self.zeta = xa + xb
        self.xab = xa * xb / self.zeta
        self.p = tuple((xa * ra[i] + xb * rb[i]) / self.zeta for i in range(3))
        self.pa = tuple(self.p[i] - ra[i] for i in range(3))
        self.pb = tuple(self.p[i] - rb[i] for i in range(3))
        self.ab = tuple(ra[i] - rb[i] for i in range(3))
        self.rab2 = sum(d * d for d in self.ab)
        self.inv2z = 1 / (2 * self.zeta)


class _OneElectron:
    """Overlap and kinetic-energy recurrences over one pair.

    ``s00`` and ``t00`` are the s-type overlap and kinetic integrals in the
    chosen arithmetic: the true values (mpf), or 1 and the ratio of OS
    Eq. (A13) to OS Eq. (22) for the exact rational cofactors.
    """

    def __init__(self, pair: _PairData, s00, t00):
        self.q = pair
        self.s_memo = {((0, 0, 0), (0, 0, 0)): s00}
        self.t_memo = {((0, 0, 0), (0, 0, 0)): t00}

    def overlap(self, a, b):
        key = (a, b)
        v = self.s_memo.get(key)
        if v is not None:
            return v
        q = self.q
        i = _first_nonzero(b)
        if i >= 0:
            # One-electron analogue of HGP Eq. (17).
            v = self.overlap(_add(a, i), _sub(b, i)) + q.ab[i] * self.overlap(a, _sub(b, i))
        else:
            i = _first_nonzero(a)
            a1 = _sub(a, i)
            # OS Eq. (A2) with b = 0.
            v = q.pa[i] * self.overlap(a1, b)
            if a1[i] > 0:
                v += a1[i] * q.inv2z * self.overlap(_sub(a1, i), b)
        self.s_memo[key] = v
        return v

    def kinetic(self, a, b):
        key = (a, b)
        v = self.t_memo.get(key)
        if v is not None:
            return v
        q = self.q
        i = _first_nonzero(a)
        if i >= 0:
            # OS Eq. (A12): raise the first function from a - 1_i to a.
            a1 = _sub(a, i)
            v = q.pa[i] * self.kinetic(a1, b)
            if a1[i] > 0:
                v += a1[i] * q.inv2z * self.kinetic(_sub(a1, i), b)
            if b[i] > 0:
                v += b[i] * q.inv2z * self.kinetic(a1, _sub(b, i))
            w = self.overlap(a, b)
            if a1[i] > 0:
                w -= a1[i] / (2 * q.xa) * self.overlap(_sub(a1, i), b)
            v += 2 * q.xab * w
        else:
            # OS Eq. (A12) with the two functions exchanged (KIN-EQ-103).
            i = _first_nonzero(b)
            b1 = _sub(b, i)
            v = q.pb[i] * self.kinetic(a, b1)
            if b1[i] > 0:
                v += b1[i] * q.inv2z * self.kinetic(a, _sub(b1, i))
            # a = 0 here, so the term with a_i vanishes.
            w = self.overlap(a, b)
            if b1[i] > 0:
                w -= b1[i] / (2 * q.xb) * self.overlap(a, _sub(b1, i))
            v += 2 * q.xab * w
        self.t_memo[key] = v
        return v


def _check_prims(prims: Iterable[Primitive]) -> None:
    for g in prims:
        if not isinstance(g, Primitive):
            raise TypeError("arguments must be Primitive objects")
        check_exponent(to_fraction(g.exponent) if not isinstance(g.exponent, mpmath.mpf)
                       else g.exponent)


# ---------------------------------------------------------------------------
# Exact rational cofactors (overlap and kinetic energy)
# ---------------------------------------------------------------------------

def _rational_pair(ga: Primitive, gb: Primitive) -> _PairData:
    return _PairData(to_fraction(ga.exponent), tuple(map(to_fraction, ga.center)),
                     to_fraction(gb.exponent), tuple(map(to_fraction, gb.center)))


def _rational_one_electron(ga: Primitive, gb: Primitive) -> _OneElectron:
    _check_prims((ga, gb))
    q = _rational_pair(ga, gb)
    # OS Eq. (A13) divided by OS Eq. (22).
    t00 = q.xab * (3 - 2 * q.xab * q.rab2)
    return _OneElectron(q, Fraction(1), t00)


def overlap_rational(ga: Primitive, gb: Primitive) -> Tuple[Fraction, Fraction, Fraction]:
    """Exact [a|b] for rational input, as (c, zeta, xi_ab |R_a - R_b|^2).

    [a|b] = c (pi/zeta)^(3/2) exp(-xi_ab |R_a - R_b|^2), with c rational.
    """
    oe = _rational_one_electron(ga, gb)
    return oe.overlap(tuple(ga.powers), tuple(gb.powers)), oe.q.zeta, oe.q.xab * oe.q.rab2


def kinetic_rational(ga: Primitive, gb: Primitive) -> Tuple[Fraction, Fraction, Fraction]:
    """Exact [a|T|b] for rational input, as (c, zeta, xi_ab |R_a - R_b|^2).

    [a|T|b] = c (pi/zeta)^(3/2) exp(-xi_ab |R_a - R_b|^2), with c rational.
    """
    oe = _rational_one_electron(ga, gb)
    return oe.kinetic(tuple(ga.powers), tuple(gb.powers)), oe.q.zeta, oe.q.xab * oe.q.rab2


# ---------------------------------------------------------------------------
# Numerical evaluation (mpmath)
# ---------------------------------------------------------------------------

def _s00(q: _PairData):
    """OS Eq. (22)."""
    return (mpmath.pi / q.zeta) ** mpmath.mpf(1.5) * mpmath.exp(-q.xab * q.rab2)


class OneElectronPair:
    """Overlap, kinetic, and nuclear-attraction integrals over a pair of shells
    (or primitives sharing exponents and centers), with shared memo tables.

    Values are computed at the precision current when the object is used;
    use the module-level functions for automatic precision handling and
    verification.
    """

    def __init__(self, xa, ra, xb, rb):
        self.q = _PairData(xa, ra, xb, rb)
        s00 = _s00(self.q)
        t00 = self.q.xab * (3 - 2 * self.q.xab * self.q.rab2) * s00  # OS Eq. (A13)
        self.oe = _OneElectron(self.q, s00, t00)
        self._nai = {}

    def overlap(self, a, b):
        return self.oe.overlap(tuple(a), tuple(b))

    def kinetic(self, a, b):
        return self.oe.kinetic(tuple(a), tuple(b))

    def potential(self, a, b, rc, lmax, dps, guard):
        """int G_a G_b / |r - R_C| dr (without -Z_C), for l_a + l_b <= lmax."""
        if sum(a) + sum(b) > lmax:
            raise ValueError("l_a + l_b exceeds lmax")
        key = (tuple(rc), lmax, dps, guard)
        tab = self._nai.get(key)
        if tab is None:
            tab = _PotentialTable(self.q, self.oe.s_memo[((0, 0, 0), (0, 0, 0))],
                                  key[0], lmax, dps, guard)
            self._nai[key] = tab
        return tab.value(tuple(a), tuple(b))


class _PotentialTable:
    def __init__(self, q: _PairData, s00, rc, lmax, dps, guard):
        self.q = q
        self.pc = tuple(q.p[i] - rc[i] for i in range(3))
        u = q.zeta * sum(d * d for d in self.pc)  # OS Eq. (A21)
        fm = boys_list(lmax, u, dps, guard)
        pref = 2 * mpmath.sqrt(q.zeta / mpmath.pi) * s00  # OS Eq. (A20)
        self.aux = {((0, 0, 0), m): pref * fm[m] for m in range(lmax + 1)}
        self.hrr = {}

    def vertical(self, a, m):
        """(a|A(0)|0)^(m) by OS Eq. (A19) with b = 0."""
        key = (a, m)
        v = self.aux.get(key)
        if v is not None:
            return v
        q = self.q
        i = _first_nonzero(a)
        if i < 0:
            raise ValueError(f"Boys order {m} exceeds the prepared maximum")
        a1 = _sub(a, i)
        v = q.pa[i] * self.vertical(a1, m) - self.pc[i] * self.vertical(a1, m + 1)
        if a1[i] > 0:
            a2 = _sub(a1, i)
            v += a1[i] * q.inv2z * (self.vertical(a2, m) - self.vertical(a2, m + 1))
        self.aux[key] = v
        return v

    def value(self, a, b):
        key = (a, b)
        v = self.hrr.get(key)
        if v is not None:
            return v
        i = _first_nonzero(b)
        if i >= 0:
            # One-electron analogue of HGP Eq. (17).
            v = self.value(_add(a, i), _sub(b, i)) + self.q.ab[i] * self.value(a, _sub(b, i))
        else:
            v = self.vertical(a, 0)
        self.hrr[key] = v
        return v


class RepulsionQuartet:
    """Electron-repulsion integrals [ab|cd] over four shells (one primitive
    each), with memo tables shared by all components of the quartet."""

    def __init__(self, xa, ra, xb, rb, xc, rc, xd, rd, lmax, dps, guard):
        self.lmax = lmax
        self.bra = _PairData(xa, ra, xb, rb)
        self.ket = _PairData(xc, rc, xd, rd)
        p, k = self.bra, self.ket
        self.zpe = p.zeta + k.zeta
        rho = p.zeta * k.zeta / self.zpe  # OS rho = MahoQC vartheta
        self.w = tuple((p.zeta * p.p[i] + k.zeta * k.p[i]) / self.zpe for i in range(3))
        self.wp = tuple(self.w[i] - p.p[i] for i in range(3))
        self.wq = tuple(self.w[i] - k.p[i] for i in range(3))
        self.qc = tuple(k.p[i] - k.ra[i] for i in range(3))
        self.cd = tuple(k.ra[i] - k.rb[i] for i in range(3))
        self.inv2e = 1 / (2 * k.zeta)
        self.inv2ze = 1 / (2 * self.zpe)
        self.rho_z = rho / p.zeta
        self.rho_e = rho / k.zeta
        t = rho * sum((p.p[i] - k.p[i]) ** 2 for i in range(3))  # OS Eq. (46)
        fm = boys_list(lmax, t, dps, guard)

        def kfac(pair):  # OS Eq. (47)
            return mpmath.sqrt(2) * mpmath.pi ** mpmath.mpf(1.25) / pair.zeta \
                * mpmath.exp(-pair.xab * pair.rab2)

        pref = kfac(p) * kfac(k) / mpmath.sqrt(self.zpe)  # OS Eq. (44)
        z = (0, 0, 0)
        self.vrr = {(z, z, m): pref * fm[m] for m in range(lmax + 1)}
        self.ket_hrr = {}
        self.bra_hrr = {}

    def vertical(self, e, f, m):
        """[e0|f0]^(m) by OS Eq. (39) for the bra and for the ket."""
        key = (e, f, m)
        v = self.vrr.get(key)
        if v is not None:
            return v
        i = _first_nonzero(f)
        if i >= 0:
            # OS Eq. (39) with electrons exchanged: raise the ket function.
            f1 = _sub(f, i)
            v = self.qc[i] * self.vertical(e, f1, m) + self.wq[i] * self.vertical(e, f1, m + 1)
            if f1[i] > 0:
                f2 = _sub(f1, i)
                v += f1[i] * self.inv2e * (self.vertical(e, f2, m)
                                           - self.rho_e * self.vertical(e, f2, m + 1))
            if e[i] > 0:
                v += e[i] * self.inv2ze * self.vertical(_sub(e, i), f1, m + 1)
        else:
            # OS Eq. (39): raise the bra function (ket is an s pair here).
            i = _first_nonzero(e)
            if i < 0:
                raise ValueError(f"Boys order {m} exceeds the prepared maximum")
            e1 = _sub(e, i)
            v = self.bra.pa[i] * self.vertical(e1, f, m) + self.wp[i] * self.vertical(e1, f, m + 1)
            if e1[i] > 0:
                e2 = _sub(e1, i)
                v += e1[i] * self.bra.inv2z * (self.vertical(e2, f, m)
                                               - self.rho_z * self.vertical(e2, f, m + 1))
        self.vrr[key] = v
        return v

    def _ket(self, e, c, d):
        """[e0|cd] by the horizontal step from position 3 to 4 (HGP, text
        after Eq. (17); Eq. (17) at m = 0 with the electrons exchanged)."""
        key = (e, c, d)
        v = self.ket_hrr.get(key)
        if v is not None:
            return v
        i = _first_nonzero(d)
        if i >= 0:
            v = self._ket(e, _add(c, i), _sub(d, i)) + self.cd[i] * self._ket(e, c, _sub(d, i))
        else:
            v = self.vertical(e, c, 0)
        self.ket_hrr[key] = v
        return v

    def value(self, a, b, c, d):
        """[ab|cd] by HGP Eq. (17) at m = 0 in the bra (position 1 to 2)."""
        a, b, c, d = tuple(a), tuple(b), tuple(c), tuple(d)
        if sum(a) + sum(b) + sum(c) + sum(d) > self.lmax:
            raise ValueError("l_a + l_b + l_c + l_d exceeds lmax")
        key = (a, b, c, d)
        v = self.bra_hrr.get(key)
        if v is not None:
            return v
        i = _first_nonzero(b)
        if i >= 0:
            v = self.value(_add(a, i), _sub(b, i), c, d) \
                + self.bra.ab[i] * self.value(a, _sub(b, i), c, d)
        else:
            v = self._ket(a, c, d)
        self.bra_hrr[key] = v
        return v


# ---------------------------------------------------------------------------
# Verification by double evaluation
# ---------------------------------------------------------------------------

def _checked(compute, bound, dps: int, guard: int, verify: bool, what: str, info):
    """Evaluate ``compute(dps, guard)`` -> {key: mpf} and verify it.

    ``compute`` and ``bound`` work at dps + guard digits (they set workdps
    themselves) and return unrounded values; ``bound`` returns the
    Cauchy-Schwarz bound of each value (module documentation). Returns
    {key: value rounded to dps digits}.
    """
    check_dps(dps)
    check_guard(guard)
    if info is not None:
        info["zero_level"] = []
        info["bound"] = {}
    x = compute(dps, guard)
    if not verify:
        with mpmath.workdps(dps):
            return {k: +v for k, v in x.items()}
    y = compute(dps, guard + dps)
    bounds = None
    bad = []
    with mpmath.workdps(dps + guard + dps):
        tol = mpmath.mpf(10) ** (-dps)
        for key, yv in y.items():
            diff = abs(x[key] - yv)
            if diff <= tol * abs(yv):
                continue
            if bounds is None:
                # Only needed when a value fails the relative test.
                bounds = bound(dps, guard + dps)
            c = bounds[key]
            if max(abs(x[key]), abs(yv)) <= tol * c and diff <= tol * c:
                if info is not None:
                    info["zero_level"].append(key)
                    info["bound"][key] = +c
                continue
            bad.append((key, x[key], yv))
    if bad:
        key, xv, yv = bad[0]
        with mpmath.workdps(dps + guard + dps):
            rel = abs(xv - yv) / abs(yv) if yv != 0 else mpmath.inf
        raise PrecisionLossError(
            f"oracle 3, {what}: {len(bad)} value(s) differ between guard {guard} and "
            f"guard {guard + dps} by more than 10^-{dps} (first {key}: relative "
            f"{mpmath.nstr(rel, 3)}); the input lies outside the validated region, "
            f"use a larger guard")
    with mpmath.workdps(dps):
        return {k: +v for k, v in y.items()}


# ---------------------------------------------------------------------------
# Public functions
# ---------------------------------------------------------------------------

def _nuclei_mpf(nuclei):
    out = []
    for z, r in nuclei:
        out.append((to_mpf(z), tuple(map(to_mpf, r))))
    return out


def _pair_of(ga, gb):
    """OneElectronPair of two primitives or shells (exponent and center)."""
    return OneElectronPair(to_mpf(ga.exponent), tuple(map(to_mpf, ga.center)),
                           to_mpf(gb.exponent), tuple(map(to_mpf, gb.center)))


def _norm_factor(prims, normalized):
    return normalization_product(prims) if normalized else 1


def _nai_terms(pair, a, b, nuc, lmax, dps, guard):
    """[Z_C int G_a G_b / |r - R_C| dr for each nucleus C]."""
    return [z * pair.potential(a, b, rc, lmax, dps, guard) for z, rc in nuc]


class _DiagonalTable:
    """Diagonal one-electron integrals [a|O|a] of the components of one shell
    (or primitive), for the Cauchy-Schwarz bounds."""

    def __init__(self, g, nuc, dps, guard):
        self.pair = _pair_of(g, g)
        self.nuc, self.dps, self.guard = nuc, dps, guard
        self.lmax = 2 * g.l

    def overlap(self, a):
        return self.pair.overlap(a, a)

    def kinetic(self, a):
        return self.pair.kinetic(a, a)

    def potential(self, a):
        return [self.pair.potential(a, a, rc, self.lmax, self.dps, self.guard)
                for _, rc in self.nuc]


def _one_electron_bound(kind, da, db, a, b, nuc):
    """Cauchy-Schwarz bound of [a|O|b]: sqrt([a|O|a][b|O|b]) for the overlap
    and kinetic energy, sum_C |Z_C| sqrt(...) for the nuclear attraction."""
    if kind == "overlap":
        return mpmath.sqrt(abs(da.overlap(a) * db.overlap(b)))
    if kind == "kinetic":
        return mpmath.sqrt(abs(da.kinetic(a) * db.kinetic(b)))
    va, vb = da.potential(a), db.potential(b)
    return sum((abs(z) * mpmath.sqrt(abs(va[n] * vb[n])) for n, (z, _) in enumerate(nuc)),
               mpmath.mpf(0))


def _one_electron(kind, ga, gb, nuclei, dps, normalized, guard, verify, info, what):
    _check_prims((ga, gb))
    lmax = ga.l + gb.l
    a, b = tuple(ga.powers), tuple(gb.powers)

    def compute(d, g):
        with mpmath.workdps(d + g):
            pair = _pair_of(ga, gb)
            if kind == "overlap":
                v = pair.overlap(a, b)
            elif kind == "kinetic":
                v = pair.kinetic(a, b)
            else:
                v = -sum(_nai_terms(pair, a, b, _nuclei_mpf(nuclei), lmax, d, g), mpmath.mpf(0))
            return {(): v * _norm_factor((ga, gb), normalized)}

    def bound(d, g):
        with mpmath.workdps(d + g):
            nuc = _nuclei_mpf(nuclei)
            da, db = _DiagonalTable(ga, nuc, d, g), _DiagonalTable(gb, nuc, d, g)
            return {(): _one_electron_bound(kind, da, db, a, b, nuc)
                    * _norm_factor((ga, gb), normalized)}

    return _checked(compute, bound, dps, guard, verify, what, info)[()]


def overlap(ga: Primitive, gb: Primitive, dps: int = 50, *, normalized: bool = False,
            guard: int = DEFAULT_GUARD_DIGITS, verify: bool = True, info=None):
    """[a|b] of OVL-EQ-003 (unnormalized G), or of normalized primitives."""
    return _one_electron("overlap", ga, gb, (), dps, normalized, guard, verify, info,
                         "overlap")


def kinetic(ga: Primitive, gb: Primitive, dps: int = 50, *, normalized: bool = False,
            guard: int = DEFAULT_GUARD_DIGITS, verify: bool = True, info=None):
    """[a|T|b] of KIN-EQ-003 (unnormalized G), or of normalized primitives."""
    return _one_electron("kinetic", ga, gb, (), dps, normalized, guard, verify, info,
                         "kinetic energy")


def nuclear_attraction(ga: Primitive, gb: Primitive, nuclei: Sequence[Tuple[Number, Vector]],
                       dps: int = 50, *, normalized: bool = False,
                       guard: int = DEFAULT_GUARD_DIGITS, verify: bool = True, info=None):
    """[a|V|b] of NAI-EQ-002: -sum_C Z_C int G_a G_b / |r - R_C| dr.

    ``nuclei`` is a sequence of (Z_C, R_C).
    """
    return _one_electron("nuclear_attraction", ga, gb, nuclei, dps, normalized, guard,
                         verify, info, "nuclear attraction")


def _quartet_args(gs):
    out = []
    for g in gs:
        out.append(to_mpf(g.exponent))
        out.append(tuple(map(to_mpf, g.center)))
    return out


def _repulsion(shells, comps, positions, dps, normalized, guard, verify, info, what):
    """[ab|cd] for the given component positions of four shells."""
    lmax = sum(s.l for s in shells)

    def compute(d, g):
        out = {}
        with mpmath.workdps(d + g):
            quartet = RepulsionQuartet(*_quartet_args(shells), lmax, d, g)
            for pos in positions:
                gs = [comps[n][pos[n]] for n in range(4)]
                out[pos] = quartet.value(*(gg.powers for gg in gs)) * _norm_factor(gs, normalized)
        return out

    def bound(d, g):
        # Cauchy-Schwarz: |[ab|cd]| <= sqrt([ab|ab] [cd|cd]).
        out = {}
        with mpmath.workdps(d + g):
            sa, sb, sc, sd = shells
            bra = RepulsionQuartet(*_quartet_args((sa, sb, sa, sb)), 2 * (sa.l + sb.l), d, g)
            ket = RepulsionQuartet(*_quartet_args((sc, sd, sc, sd)), 2 * (sc.l + sd.l), d, g)
            for pos in positions:
                gs = [comps[n][pos[n]] for n in range(4)]
                pa, pb, pc, pd = (gg.powers for gg in gs)
                out[pos] = mpmath.sqrt(abs(bra.value(pa, pb, pa, pb) * ket.value(pc, pd, pc, pd))) \
                    * _norm_factor(gs, normalized)
        return out

    return _checked(compute, bound, dps, guard, verify, what, info)


def electron_repulsion(ga: Primitive, gb: Primitive, gc: Primitive, gd: Primitive,
                       dps: int = 50, *, normalized: bool = False,
                       guard: int = DEFAULT_GUARD_DIGITS, verify: bool = True, info=None):
    """[ab|cd] of ERI-EQ-004 (chemists' order, G_a G_b of electron 1)."""
    gs = (ga, gb, gc, gd)
    _check_prims(gs)
    vals = _repulsion(gs, [[g] for g in gs], [(0, 0, 0, 0)], dps, normalized, guard,
                      verify, info, "electron repulsion")
    if info is not None:
        # Keys of a single value are (), as for the one-electron functions.
        info["zero_level"] = [() for _ in info["zero_level"]]
        info["bound"] = {(): v for v in info["bound"].values()}
    return vals[(0, 0, 0, 0)]


def one_electron_blocks(sa: Shell, sb: Shell, nuclei=(), dps: int = 50, *,
                        normalized: bool = False, guard: int = DEFAULT_GUARD_DIGITS,
                        verify: bool = True, info=None):
    """Overlap, kinetic and (if nuclei are given) nuclear-attraction blocks.

    Returns a dict with keys 'overlap', 'kinetic', 'nuclear_attraction'
    (the last only if ``nuclei`` is not empty); each block is a list of
    rows, row i_a = pos(a) and column i_b = pos(b) of GBS-EQ-003. Keys in
    ``info`` are (block name, i_a, i_b).
    """
    pa_list, pb_list = sa.primitives(), sb.primitives()
    _check_prims(pa_list[:1] + pb_list[:1])
    lmax = sa.l + sb.l
    names = ["overlap", "kinetic"] + (["nuclear_attraction"] if len(nuclei) else [])

    def compute(d, g):
        out = {}
        with mpmath.workdps(d + g):
            pair = _pair_of(sa, sb)
            nuc = _nuclei_mpf(nuclei)
            for i, ga in enumerate(pa_list):
                for j, gb in enumerate(pb_list):
                    a, b = ga.powers, gb.powers
                    f = _norm_factor((ga, gb), normalized)
                    out[("overlap", i, j)] = pair.overlap(a, b) * f
                    out[("kinetic", i, j)] = pair.kinetic(a, b) * f
                    if nuc:
                        out[("nuclear_attraction", i, j)] = -f * sum(
                            _nai_terms(pair, a, b, nuc, lmax, d, g), mpmath.mpf(0))
        return out

    def bound(d, g):
        out = {}
        with mpmath.workdps(d + g):
            nuc = _nuclei_mpf(nuclei)
            da, db = _DiagonalTable(sa, nuc, d, g), _DiagonalTable(sb, nuc, d, g)
            for i, ga in enumerate(pa_list):
                for j, gb in enumerate(pb_list):
                    f = _norm_factor((ga, gb), normalized)
                    for name in names:
                        out[(name, i, j)] = f * _one_electron_bound(
                            name, da, db, ga.powers, gb.powers, nuc)
        return out

    vals = _checked(compute, bound, dps, guard, verify, "one-electron blocks", info)
    return {name: [[vals[(name, i, j)] for j in range(len(pb_list))]
                   for i in range(len(pa_list))] for name in names}


def repulsion_components(sa: Shell, sb: Shell, sc: Shell, sd: Shell,
                         components=None, dps: int = 50, *, normalized: bool = False,
                         guard: int = DEFAULT_GUARD_DIGITS, verify: bool = True, info=None):
    """[ab|cd] for components of a shell quartet.

    ``components`` is an iterable of (pos_a, pos_b, pos_c, pos_d) positions of
    GBS-EQ-003; None means all, in row-major order (d fastest). Returns a
    dict mapping each position quadruple to its mpf value. Keys in ``info``
    are position quadruples.
    """
    shells = (sa, sb, sc, sd)
    comps = [s.primitives() for s in shells]
    _check_prims([c[0] for c in comps])
    if components is None:
        components = [(i, j, k, m) for i in range(len(comps[0])) for j in range(len(comps[1]))
                      for k in range(len(comps[2])) for m in range(len(comps[3]))]
    positions = [tuple(pos) for pos in components]
    return _repulsion(shells, comps, positions, dps, normalized, guard, verify, info,
                      "repulsion components")
