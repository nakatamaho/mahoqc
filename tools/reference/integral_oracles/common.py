"""Shared definitions of the integral oracles.

Cartesian components and their order follow GBS-EQ-002 and GBS-EQ-003 of
docs/formulation/basis/gaussian-basis.md; the normalization factors follow
GBS-EQ-004 to GBS-EQ-006 of the same document. Nothing here evaluates an
integral.

Input numbers (exponents, coordinates, charges) may be given as int,
fractions.Fraction, decimal str, float, or mpmath.mpf. The conversion rules
are:

- int, Fraction: exact; to mpf they are converted at the working precision.
- str: parsed as an exact decimal rational for the exact oracles, and by
  mpmath at the working precision for the numerical ones.
- float: its exact binary value.
- mpf: used as given (exact oracles convert its exact binary value).
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence, Tuple, Union

import mpmath

Number = Union[int, Fraction, str, float, "mpmath.mpf"]
Powers = Tuple[int, int, int]
Vector = Tuple[Number, Number, Number]

#: Default number of guard decimal digits added internally by the numerical
#: oracles above the requested precision ``dps``. Results are rounded to
#: ``dps`` digits before they are returned.
DEFAULT_GUARD_DIGITS = 30

#: Smallest number of guard digits accepted by the public entry points. The
#: Boys references require agreement to dps + guard // 2 digits of values
#: computed at dps + guard digits; with fewer guard digits that test would
#: fail from rounding in the last digits alone.
MIN_GUARD_DIGITS = 10


@dataclass(frozen=True)
class Primitive:
    """A primitive Cartesian Gaussian G_a(r; xi, R) of GBS-EQ-001.

    ``powers`` is the triple (a_x, a_y, a_z) of nonnegative integers,
    ``exponent`` the positive exponent xi (bohr^-2), ``center`` the
    center R (bohr).
    """

    powers: Powers
    exponent: Number
    center: Vector

    def __post_init__(self) -> None:
        if len(self.powers) != 3 or any(int(p) != p or p < 0 for p in self.powers):
            raise ValueError(f"invalid power triple {self.powers!r}")
        if len(self.center) != 3:
            raise ValueError(f"invalid center {self.center!r}")

    @property
    def l(self) -> int:  # noqa: E743 - the formulation's symbol
        return sum(self.powers)


@dataclass(frozen=True)
class Shell:
    """A primitive shell: angular momentum ``l``, one exponent, one center.

    Its components are ``cartesian_components(l)`` in the order of
    GBS-EQ-003. No contraction coefficient is involved.
    """

    l: int  # noqa: E741 - the formulation's symbol
    exponent: Number
    center: Vector

    def primitive(self, powers: Powers) -> Primitive:
        if sum(powers) != self.l:
            raise ValueError(f"powers {powers!r} do not belong to l = {self.l}")
        return Primitive(tuple(powers), self.exponent, self.center)

    def primitives(self):
        return [self.primitive(a) for a in cartesian_components(self.l)]


def cartesian_components(l: int) -> list:
    """Power triples of A_l (GBS-EQ-002) in the order of GBS-EQ-003.

    Decreasing a_x, then decreasing a_y; for l = 2: xx, xy, xz, yy, yz, zz.
    """
    if l < 0:
        raise ValueError("l must be nonnegative")
    return [(ax, ay, l - ax - ay)
            for ax in range(l, -1, -1)
            for ay in range(l - ax, -1, -1)]


def component_position(powers: Powers) -> int:
    """pos(a) of GBS-EQ-003, counted from 0."""
    ax, _, az = powers
    l = sum(powers)
    return (l - ax) * (l - ax + 1) // 2 + az


def odd_double_factorial(k: int) -> int:
    """(2k - 1)!! of GBS-EQ-004 for k >= 0 (k = 0 gives (-1)!! = 1)."""
    out = 1
    for i in range(1, k + 1):
        out *= 2 * i - 1
    return out


def to_fraction(x: Number) -> Fraction:
    """Exact rational value of an input number."""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, (int, str, float)):
        return Fraction(x)
    if isinstance(x, mpmath.mpf):
        man, exp = mpmath.mpf(x).man_exp
        return Fraction(int(man)) * (Fraction(2) ** int(exp))
    raise TypeError(f"unsupported number type {type(x).__name__}")


def to_mpf(x: Number):
    """Value of an input number as mpf at the current mpmath precision."""
    if isinstance(x, Fraction):
        return mpmath.mpf(x.numerator) / x.denominator
    if isinstance(x, (int, str, float)):
        return mpmath.mpf(x)
    if isinstance(x, mpmath.mpf):
        return +x
    raise TypeError(f"unsupported number type {type(x).__name__}")


def primitive_normalization(powers: Powers, exponent: Number):
    """N_l(xi) C_a of GBS-EQ-005 and GBS-EQ-006, as mpf at current precision.

    This is the factor that turns G_a into a primitive of unit norm:
    (2 xi/pi)^(3/4) (4 xi)^(l/2) / sqrt((2a_x-1)!! (2a_y-1)!! (2a_z-1)!!).
    """
    xi = to_mpf(exponent)
    l = sum(powers)
    df = 1
    for p in powers:
        df *= odd_double_factorial(p)
    return (2 * xi / mpmath.pi) ** mpmath.mpf(0.75) * (4 * xi) ** (mpmath.mpf(l) / 2) \
        / mpmath.sqrt(df)


def normalization_product(prims: Sequence[Primitive]):
    out = mpmath.mpf(1)
    for g in prims:
        out *= primitive_normalization(g.powers, g.exponent)
    return out


def check_dps(dps: int) -> None:
    if not isinstance(dps, int) or dps < 15:
        raise ValueError("dps must be an integer of at least 15")


def check_guard(guard: int) -> None:
    if not isinstance(guard, int) or guard < MIN_GUARD_DIGITS:
        raise ValueError(f"guard must be an integer of at least {MIN_GUARD_DIGITS}")


def check_exponent(x) -> None:
    if x <= 0:
        raise ValueError("every exponent must be positive (GBS-AS-002)")
