#!/usr/bin/env python3
"""Reference values for the tests of the Boys function.

The values are written to modules/integrals/tests/data/boys-references.txt,
whose format is described below and in the header of the file. They follow docs/verification/integrals.md, "Boys function references":

  - Each value F_n(w) of BOY-EQ-001 is computed by two independent routes,
    mpmath.quad of BOY-EQ-001 and mpmath.gammainc through BOY-EQ-008, and for
    n = 0 also by mpmath.erf through BOY-EQ-016; the routes must agree to the
    stated agreement before a value is written, or the generator stops.
    quad integrates s^(2n) exp(-w s^2) over [0, 1] for w <= 1, and, for
    w > 1, t^(2n) exp(-t^2) over [0, sqrt(w)] after the substitution
    t = sqrt(w) s, with breakpoints around the maximum at t = sqrt(n) and the
    range cut at sqrt(n) + 60, beyond which the integrand is below
    exp(-3600) of its maximum. gammainc uses the lower incomplete integral
    for w <= 1000 and the complete integral minus the upper incomplete
    integral above. At w = 0 the value is 1/(2n + 1) exactly (BOY-EQ-002).
  - The grid. Two grids are written: the full grid of the plan (--full) and,
    by default, the representative grid of the data file of the test (owner
    decision of 2026-12-09 on the test run time, docs/verification/README.md,
    "Test run time"). The full grid: orders 0 <= n <= 30 at every point;
    w = 0; w on a logarithmic grid from 1e-30 to 1e6 with 40 points per
    decade, extended to the largest finite binary32 value for binary32; the
    integers and half-integers up to 400; per type, the switching points max(2 nmax + 1, w_p) of
    docs/design/integrals.md, "Boys function", with their neighbours one unit
    in the last place away in the type; per IEEE type and top order, the
    largest argument w* of the type with F_nmax(w*) >= t_min, with its
    neighbours; and, per IEEE type, 16 arguments at which exp(-w) is a
    subnormal number, not zero: w = lower + (upper - lower)(i + 1/2)/16,
    i = 0, ..., 15, rounded to a multiple of 1/64, with lower = -emin ln 2
    and upper = (p - emin) ln 2 (about (87.3, 104.0), (708.4, 745.1), and
    (11355.1, 11433.5) for binary32, binary64, and binary128). Grid points of the logarithmic grid are 10^(k/40) rounded to
    24 significant bits, so that every supported type stores them exactly
    and the reference is the value at the stored argument; they are written
    as (m, e) with w = m 2^e. Per-type points are written as their exact
    decimal text.
  - The representative grid is a subset of the full grid, so that each of its
    points has the line of the full grid. It keeps every per-type point
    above (the switching points with their neighbours, the largest argument
    in range per top order with its neighbours, the subnormal exponentials),
    w = 0, and the largest finite binary32 value, and thins the regular part:
    the logarithmic grid to 2 points per decade below 1e-3, where the series
    stops after a few terms, and 10 per decade from 1e-3 to 1e6 (from 1e6 to
    the largest binary32 value, 4 per decade); the half-integers up to 64,
    which contain every switching point 2 nmax + 1 <= 61 and w_p of the IEEE
    types, and above 64 every tenth integer up to 400. For mpfr it keeps the
    switching point 91 with its neighbours, of the logarithmic grid 1 point
    per 3 decades below 1e-3 and 1 per decade from 1e-3 to 1e6, every 40th
    integer up to 400, every 8th integer from 40 to 120, and the integers and
    half-integers from 88 to 94 around the switching point.
    The term counts are those of the points written.
  - The IEEE table (binary32, binary64, binary128) has 36 significant digits,
    computed with gammainc at 100 digits and quad at 50 digits, which must
    agree to 1e-42 relative. The mpfr tables, for mpfr at 256 bits, use a
    coarser grid (4 points per decade from 1e-30 to 1e6, every eighth
    integer up to 400, the integers and half-integers from 40 to 120, which
    cover the arguments below and above the switching point 91 of p = 256,
    where the series takes the most terms, and that switching point with its
    neighbours), 100 significant digits, gammainc at 160 digits and quad
    at 115 digits, agreement 1e-104. The grid is coarser because each mpfr
    value costs several times an IEEE value. A value below 1e-5000 is
    written as "0" (below the range minimum of every IEEE type).
  - Checks made by the generator, which stops on a failure: the properties
    F_(n+1)(w) <= F_n(w), F_n decreasing in w on the grid, and the bounds of
    BOY-EQ-015, on the reference values; and the loop bound and truncation of
    the asymptotic branch (docs/design/integrals.md, "Proof of the loop
    bound"): the branch is emulated at p bits (mpmath, correctly rounded
    operations, unbounded exponent), its index j is at most floor(w), and the
    true r_j(w) of BOY-EQ-013 at that j is at most
    2^-(p+2) (1 + (2j + 8) 2^-p). The largest J = nmax + j for nmax <= 24 is
    printed with the design's figures for comparison.
  - Term counts: the series branch is emulated at p bits in the same way,
    and for each type and top order 0 <= nmax <= 30 the largest k_e of the
    series and the largest J of the asymptotic branch over the points of the
    type are written; the test requires every call to stay within them.

The data file is line-oriented text. Lines starting with "#" are comments.

    point <table> <mantissa> <exponent> <F_0> ... <F_30>
        A reference point w = mantissa 2^exponent (mantissa a decimal integer,
        odd, or 0 for w = 0; exact in every type that uses the table) with
        F_0(w), ..., F_30(w) as decimal text. Tables: "shared" (binary32,
        binary64, binary128), "binary32-extension", "binary32", "binary64",
        "binary128", "mpfr-grid" and "mpfr" (mpfr at 256 bits). Within a
        table the points are in increasing order of w.
    terms <type> <nmax> <largest k_e> <largest J>
        The largest term counts of the emulated algorithm over the points of
        <type> (binary32, binary64, binary128, mpfr-256) for top order nmax;
        0 when no point of the type takes that branch.

No value is taken from another program. Requires mpmath; without it the
program exits with status 77 (the CTest skip status). The computation runs on
all processors. To regenerate the data file of the test (the representative
grid, about 7 minutes on six processors shared with other jobs):

    python3 tools/reference/boys-test-values.py --data > modules/integrals/tests/data/boys-references.txt

The full grid (about 30 to 45 minutes) is written by

    python3 tools/reference/boys-test-values.py --data --full [--output FILE]

which the long check integrals-boys-full-grid (CTest label long) runs before
the test of the Boys function on the file it writes.
"""

from __future__ import annotations

import math
import multiprocessing
import os
import sys
from fractions import Fraction

# A stale --output file from an earlier run must not be read by a test after
# this run is skipped or fails: remove it before anything else.
if "--output" in sys.argv[1:-1]:
    _stale = sys.argv[sys.argv.index("--output") + 1]
    if os.path.exists(_stale):
        os.remove(_stale)

try:
    import mpmath
except ImportError:
    print("boys-test-values.py: mpmath is required; skipped", file=sys.stderr)
    sys.exit(77)

MAX_ORDER = 30

# (name, p, emin of normal numbers, emax) of the IEEE types.
IEEE = {"binary32": (24, -126, 127), "binary64": (53, -1022, 1023), "binary128": (113, -16382, 16383)}
MPFR_BITS = 256

IEEE_DIGITS = 36
IEEE_GAMMAINC_DPS = 100
IEEE_QUAD_DPS = 50
IEEE_AGREEMENT = mpmath.mpf("1e-42")
MPFR_DIGITS = 100
MPFR_GAMMAINC_DPS = 160
MPFR_QUAD_DPS = 115
MPFR_AGREEMENT = mpmath.mpf("1e-104")
# Values below these are written as "0": far below the range minimum t_min of
# every type that uses the table (2^-126, 2^-1022, 2^-16382), and below every
# subnormal number of the type.
BELOW_EVERY_RANGE = "1e-5000"
BELOW_TYPE_RANGE = {"binary32": "1e-46", "binary64": "1e-325", "binary128": "1e-5000"}


# ---------------------------------------------------------------------------
# Thresholds of the design, docs/design/integrals.md, "Boys function".


def asymptotic_minimum_argument(p: int) -> int:
    """w_p = ceil(((p + 3) * 6932 + 14300) / 20000)."""
    return -(-((p + 3) * 6932 + 14300) // 20000)


def range_minimum(name: str) -> Fraction:
    """t_min: the smallest normal number of an IEEE type."""
    return Fraction(2) ** IEEE[name][1]


# ---------------------------------------------------------------------------
# Binary numbers.


def round_to_bits(value: Fraction, bits: int) -> Fraction:
    """value > 0 rounded to nearest, ties to even, with `bits` significant bits."""
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    while Fraction(2) ** exponent > value:
        exponent -= 1
    while Fraction(2) ** (exponent + 1) <= value:
        exponent += 1
    scale = Fraction(2) ** (exponent - bits + 1)
    scaled = value / scale
    floor = scaled.numerator // scaled.denominator
    remainder = scaled - floor
    if remainder > Fraction(1, 2) or (remainder == Fraction(1, 2) and floor % 2 == 1):
        floor += 1
    return floor * scale


def mantissa_exponent(value: Fraction) -> tuple[int, int]:
    """(m, e) with value = m 2^e and m odd (or value 0)."""
    if value == 0:
        return 0, 0
    numerator, denominator = value.numerator, value.denominator
    exponent = 0
    while denominator % 2 == 0:
        denominator //= 2
        exponent -= 1
    if denominator != 1:
        raise ValueError("not dyadic")
    while numerator % 2 == 0:
        numerator //= 2
        exponent += 1
    return numerator, exponent


def next_up(value: Fraction, bits: int) -> Fraction:
    """The next larger number with `bits` significant bits (normal range)."""
    exponent = 0
    while Fraction(2) ** (exponent + 1) <= value:
        exponent += 1
    while Fraction(2) ** exponent > value:
        exponent -= 1
    return value + Fraction(2) ** (exponent - bits + 1)


def next_down(value: Fraction, bits: int) -> Fraction:
    """The next smaller number with `bits` significant bits (normal range)."""
    exponent = 0
    while Fraction(2) ** (exponent + 1) <= value:
        exponent += 1
    while Fraction(2) ** exponent > value:
        exponent -= 1
    if value == Fraction(2) ** exponent:
        return value - Fraction(2) ** (exponent - bits)
    return value - Fraction(2) ** (exponent - bits + 1)


def exact_decimal(value: Fraction) -> str:
    """The exact decimal text of a dyadic rational."""
    if value.denominator == 1:
        return str(value.numerator)
    k = 0
    denominator = value.denominator
    while denominator > 1:
        denominator //= 2
        k += 1
    digits = str(value.numerator * 5**k)
    if len(digits) <= k:
        digits = "0" * (k - len(digits) + 1) + digits
    text = digits[:-k] + "." + digits[-k:]
    return text.rstrip("0").rstrip(".") if "." in text else text


def largest_binary32() -> Fraction:
    return (2 - Fraction(2) ** -23) * Fraction(2) ** 127


# ---------------------------------------------------------------------------
# The reference routes.


def boys_quad(n: int, w: mpmath.mpf) -> mpmath.mpf:
    """BOY-EQ-001 by mpmath.quad (see the module docstring)."""
    if w == 0:
        return mpmath.mpf(1) / (2 * n + 1)
    if w <= 1:
        return mpmath.quad(lambda s: s ** (2 * n) * mpmath.exp(-w * s * s), [0, 1])
    root = mpmath.sqrt(w)
    centre = mpmath.sqrt(n)
    points = [mpmath.mpf(0)]
    points += [x for x in (centre - 6, centre - 3, centre, centre + 3, centre + 6, centre + 12, centre + 25) if 0 < x < root]
    points.append(min(root, centre + 60))
    integral = mpmath.quad(lambda t: t ** (2 * n) * mpmath.exp(-t * t), points)
    return integral / root ** (2 * n + 1)


def boys_gammainc(n: int, w: mpmath.mpf) -> mpmath.mpf:
    """BOY-EQ-008 by mpmath.gammainc."""
    if w == 0:
        return mpmath.mpf(1) / (2 * n + 1)
    a = n + mpmath.mpf(1) / 2
    if w <= 1000:
        integral = mpmath.gammainc(a, 0, w)
    else:
        integral = mpmath.gamma(a) - mpmath.gammainc(a, w, mpmath.inf)
    return integral / (2 * w**a)


def boys_erf(w: mpmath.mpf) -> mpmath.mpf:
    """BOY-EQ-016 by mpmath.erf, n = 0."""
    if w == 0:
        return mpmath.mpf(1)
    return mpmath.sqrt(mpmath.pi / w) / 2 * mpmath.erf(mpmath.sqrt(w))


def reference_row(task: tuple[str, str, int, int, str, str]) -> tuple[str, list[str]]:
    """F_0(w), ..., F_30(w) as text, checked by the agreement of the routes.
    A value below `floor` is written as "0"."""
    key, w_text, digits, gammainc_dps, quad_dps_agreement, floor_text = task
    quad_dps, agreement_text = quad_dps_agreement.split(":")
    agreement = mpmath.mpf(agreement_text)
    fraction = Fraction(w_text)
    with mpmath.workdps(int(quad_dps)):
        w = mpmath.mpf(fraction.numerator) / mpmath.mpf(fraction.denominator)
        quad_values = [boys_quad(n, w) for n in range(MAX_ORDER + 1)]
    with mpmath.workdps(gammainc_dps):
        w = mpmath.mpf(fraction.numerator) / mpmath.mpf(fraction.denominator)
        values = [boys_gammainc(n, w) for n in range(MAX_ORDER + 1)]
        erf_value = boys_erf(w)
        texts = []
        for n, value in enumerate(values):
            if abs(quad_values[n] / value - 1) > agreement:
                raise SystemExit(f"quad and gammainc disagree at n = {n}, w = {w_text}")
            if n == 0 and abs(erf_value / value - 1) > agreement:
                raise SystemExit(f"erf and gammainc disagree at w = {w_text}")
            if value < mpmath.mpf(floor_text):
                texts.append("0")
            else:
                texts.append(mpmath.nstr(value, digits, min_fixed=1, max_fixed=0, strip_zeros=False))
    return key, texts


# ---------------------------------------------------------------------------
# The grids.


def logarithmic_grid(points_per_decade: int, low: int, high: int) -> list[Fraction]:
    """10^(k/points_per_decade) for low <= k/ppd <= high, rounded to 24 bits."""
    grid = []
    with mpmath.workdps(60):
        for k in range(low * points_per_decade, high * points_per_decade + 1):
            value = mpmath.mpf(10) ** (mpmath.mpf(k) / points_per_decade)
            fraction = Fraction(mpmath.nstr(value, 50, min_fixed=-mpmath.inf, max_fixed=mpmath.inf))
            grid.append(round_to_bits(fraction, 24))
    return grid


def logarithmic_subgrid(points_per_decade: int, low: int, high: int, step: int) -> list[Fraction]:
    """Every step-th point of logarithmic_grid(points_per_decade, low, high),
    counted from k = 0 (w = 1): the same numbers, so that the representative
    grid is a subset of the full grid."""
    grid = logarithmic_grid(points_per_decade, low, high)
    first = low * points_per_decade
    return [w for index, w in enumerate(grid) if (first + index) % step == 0]


def shared_grid(full: bool) -> list[Fraction]:
    if full:
        grid = [Fraction(0)] + logarithmic_grid(40, -30, 6)
        grid += [Fraction(k, 2) for k in range(1, 801)]
    else:
        grid = [Fraction(0)]
        grid += [w for w in logarithmic_subgrid(40, -30, -3, 20) if w < Fraction(1, 1000)]
        grid += logarithmic_subgrid(40, -3, 6, 4)
        grid += [Fraction(k, 2) for k in range(1, 129)]
        grid += [Fraction(k) for k in range(70, 401, 10)]
    return sorted(set(grid))


def binary32_extension(full: bool) -> list[Fraction]:
    grid = logarithmic_grid(40, 6, 39) if full else logarithmic_subgrid(40, 6, 39, 10)
    grid = [w for w in grid if w > 10**6 and w <= largest_binary32()]
    grid.append(largest_binary32())
    return sorted(set(grid))


def mpfr_grid(full: bool) -> list[Fraction]:
    if full:
        grid = [Fraction(0)] + logarithmic_grid(4, -30, 6)
        grid += [Fraction(k) for k in range(8, 401, 8)]
        grid += [Fraction(k, 2) for k in range(80, 241)]
    else:
        grid = [Fraction(0)]
        grid += [w for w in logarithmic_subgrid(4, -30, -3, 12) if w < Fraction(1, 1000)]
        grid += logarithmic_subgrid(4, -3, 6, 4)
        grid += [Fraction(k) for k in range(40, 401, 40)]
        grid += [Fraction(k) for k in range(40, 121, 8)]
        grid += [Fraction(k, 2) for k in range(176, 189)]
    return sorted(set(grid))


def subnormal_exponential_points(name: str) -> list[Fraction]:
    """16 arguments of the IEEE type with exp(-w) subnormal and not zero."""
    bits, emin, _ = IEEE[name]
    with mpmath.workdps(40):
        lower = -emin * mpmath.log(2)
        upper = (bits - emin) * mpmath.log(2)
        points = []
        for i in range(16):
            value = lower + (upper - lower) * (2 * i + 1) / 32
            points.append(Fraction(int(mpmath.nint(value * 64)), 64))
    for w in points:
        if not (Fraction(mpmath.nstr(lower, 35)) < w < Fraction(mpmath.nstr(upper, 35))):
            raise SystemExit(f"subnormal-exponential point {float(w)} outside its window")
    return points


def switching_points(bits: int, wp: int) -> list[Fraction]:
    """max(2 nmax + 1, w_p) for nmax <= 30 and their neighbours."""
    centres = sorted({max(2 * n + 1, wp) for n in range(MAX_ORDER + 1)})
    points = []
    for centre in centres:
        value = Fraction(centre)
        points += [next_down(value, bits), value, next_up(value, bits)]
    return points


def largest_argument_in_range(n: int, name: str) -> Fraction | None:
    """The largest w of the IEEE type with F_n(w) >= t_min, or None when
    F_n stays above t_min for every finite w of the type."""
    bits, _, emax = IEEE[name]
    t_min = range_minimum(name)
    largest = (2 - Fraction(2) ** (1 - bits)) * Fraction(2) ** emax
    with mpmath.workdps(60):
        t = mpmath.mpf(t_min.numerator) / t_min.denominator

        def value(w: Fraction) -> mpmath.mpf:
            return boys_gammainc(n, mpmath.mpf(w.numerator) / w.denominator)

        if value(largest) >= t:
            return None
        # Bisection in log w, then the binary neighbours.
        low, high = mpmath.mpf(1), mpmath.log(mpmath.mpf(largest.numerator) / largest.denominator)
        for _ in range(200):
            middle = (low + high) / 2
            if boys_gammainc(n, mpmath.exp(middle)) >= t:
                low = middle
            else:
                high = middle
        candidate = round_to_bits(Fraction(mpmath.nstr(mpmath.exp(low), 55, min_fixed=-mpmath.inf, max_fixed=mpmath.inf)), bits)
        while value(candidate) < t:
            candidate = next_down(candidate, bits)
        while value(next_up(candidate, bits)) >= t:
            candidate = next_up(candidate, bits)
    return candidate


def range_points(name: str) -> list[Fraction]:
    bits = IEEE[name][0]
    points = []
    for n in range(MAX_ORDER + 1):
        limit = largest_argument_in_range(n, name)
        if limit is not None:
            points += [next_down(limit, bits), limit, next_up(limit, bits)]
    return points


# ---------------------------------------------------------------------------
# Checks on the references and of the asymptotic branch.


def check_properties(grid: list[Fraction], rows: dict[str, list[str]], keys: list[str]) -> None:
    """F_(n+1) <= F_n, F_n decreasing in w, and BOY-EQ-015, on the references."""
    previous = None
    with mpmath.workdps(60):
        for w, key in zip(grid, keys):
            values = [mpmath.mpf(text) for text in rows[key]]
            wm = mpmath.mpf(w.numerator) / w.denominator
            for n in range(MAX_ORDER + 1):
                if values[n] == 0:
                    continue
                if n < MAX_ORDER and values[n + 1] > values[n]:
                    raise SystemExit(f"F_(n+1) > F_n at n = {n}, w = {float(w)}")
                upper = mpmath.mpf(1) / (2 * n + 1)
                lower = mpmath.exp(-wm) / (2 * n + 1)
                if not (lower * (1 - mpmath.mpf("1e-30")) <= values[n] <= upper * (1 + mpmath.mpf("1e-30"))):
                    raise SystemExit(f"BOY-EQ-015 fails at n = {n}, w = {float(w)}")
                if wm > 0:
                    leading = mpmath.sqrt(mpmath.pi / wm) / 2
                    for i in range(1, n + 1):
                        leading *= mpmath.mpf(2 * i - 1) / (2 * wm)
                    if values[n] > leading * (1 + mpmath.mpf("1e-30")):
                        raise SystemExit(f"F_n > L_n at n = {n}, w = {float(w)}")
                if previous is not None and previous[n] != 0 and values[n] > previous[n] * (1 + mpmath.mpf("1e-30")):
                    raise SystemExit(f"F_n increases in w at n = {n}, w = {float(w)}")
            previous = values


def emulated_asymptotic_index(n: int, w: Fraction, p: int) -> int | None:
    """The index j of the asymptotic branch at p bits, or None for the series."""
    wp = asymptotic_minimum_argument(p)
    if w < max(2 * n + 1, wp):
        return None
    with mpmath.workprec(p):
        wm = mpmath.mpf(w.numerator) / w.denominator
        two_w = 2 * wm
        target = mpmath.mpf(2) ** (-(p + 2))
        remainder = mpmath.exp(-wm) / (mpmath.sqrt(mpmath.pi) * mpmath.sqrt(wm))
        j = 0
        while remainder > target:
            j += 1
            if j > wm:
                raise SystemExit(f"emulated loop passes floor(w) at n = {n}, w = {float(w)}, p = {p}")
            remainder = remainder * (mpmath.mpf(2 * j - 1) / two_w)
    return j


def emulated_series_last_term(n: int, w: Fraction, p: int) -> int:
    """k_e of the series branch at p bits: the operations of
    docs/design/integrals.md, "Boys function", each rounded to nearest. No
    intermediate of the series is subnormal on the grid (w < 92 there)."""
    tolerance = mpmath.mpf(2) ** (-(p + 1))
    with mpmath.workprec(p):
        wm = mpmath.mpf(w.numerator) / w.denominator
        two_w = 2 * wm
        four_w = 4 * wm
        term = mpmath.mpf(1) / (2 * n + 1)
        total = term
        k = 0
        while True:
            k += 1
            product = term * two_w
            term = product / (2 * n + 2 * k + 1)
            total = total + term
            limit = tolerance * total
            if four_w <= 2 * n + 2 * k + 3 and term <= limit:
                return k


def check_asymptotic(points: list[Fraction], p: int, label: str) -> list[tuple[int, int]]:
    """Loop bound and truncation (see the module docstring); prints max J.
    Returns, for each top order, the largest k_e and the largest J."""
    largest_terms = 0
    largest_index = 0
    counts = [(0, 0) for _ in range(MAX_ORDER + 1)]
    for w in points:
        for n in range(MAX_ORDER + 1):
            j = emulated_asymptotic_index(n, w, p)
            if j is None:
                k_e = emulated_series_last_term(n, w, p)
                counts[n] = (max(counts[n][0], k_e), counts[n][1])
                continue
            counts[n] = (counts[n][0], max(counts[n][1], n + j))
            if j > math.floor(w):
                raise SystemExit(f"j > floor(w) at n = {n}, w = {float(w)}, {label}")
            with mpmath.workdps(80):
                wm = mpmath.mpf(w.numerator) / w.denominator
                double_factorial = mpmath.mpf(1)
                for i in range(1, j + 1):
                    double_factorial *= 2 * i - 1
                r = double_factorial / (2 * wm) ** j * mpmath.exp(-wm) / mpmath.sqrt(mpmath.pi * wm)
                bound = mpmath.mpf(2) ** (-(p + 2)) * (1 + (2 * j + 8) * mpmath.mpf(2) ** (-p))
                if r > bound:
                    raise SystemExit(f"r_j(w) above its bound at n = {n}, w = {float(w)}, {label}")
            if n <= 24:
                largest_terms = max(largest_terms, n + j)
                largest_index = max(largest_index, j)
    largest_series = max(k_e for k_e, _ in counts[:25])
    print(f"{label}: for nmax <= 24 on the grid, largest k_e {largest_series}, largest J {largest_terms} (largest j {largest_index})", file=sys.stderr)
    return counts


# ---------------------------------------------------------------------------
# Output.


def compute(tasks: list[tuple[str, str, int, int, str]]) -> dict[str, list[str]]:
    with multiprocessing.Pool() as pool:
        return dict(pool.map(reference_row, tasks, chunksize=4))


def ieee_task(key: str, w: Fraction, floor: str = BELOW_EVERY_RANGE) -> tuple[str, str, int, int, str, str]:
    return (key, str(w), IEEE_DIGITS, IEEE_GAMMAINC_DPS, f"{IEEE_QUAD_DPS}:{IEEE_AGREEMENT}", floor)


def mpfr_task(key: str, w: Fraction) -> tuple[str, str, int, int, str, str]:
    return (key, str(w), MPFR_DIGITS, MPFR_GAMMAINC_DPS, f"{MPFR_QUAD_DPS}:{MPFR_AGREEMENT}", BELOW_EVERY_RANGE)


TERM_TYPES = {"binary32": "binary32", "binary64": "binary64", "binary128": "binary128", "mpfr": "mpfr-256"}


def data(full: bool) -> str:
    shared = shared_grid(full)
    extension = binary32_extension(full)
    mpfr = mpfr_grid(full)
    special: dict[str, list[Fraction]] = {}
    for name, (bits, _, _) in IEEE.items():
        points = switching_points(bits, asymptotic_minimum_argument(bits)) + range_points(name)
        points += subnormal_exponential_points(name)
        special[name] = sorted(set(points))
    special["mpfr"] = sorted(set(switching_points(MPFR_BITS, asymptotic_minimum_argument(MPFR_BITS))))

    # (table name, grid, key prefix, task maker)
    tables: list[tuple[str, list[Fraction], str]] = [
        ("shared", shared, "s"),
        ("binary32-extension", extension, "x"),
        ("binary32", special["binary32"], "binary32-"),
        ("binary64", special["binary64"], "binary64-"),
        ("binary128", special["binary128"], "binary128-"),
        ("mpfr-grid", mpfr, "m"),
        ("mpfr", special["mpfr"], "mpfr-"),
    ]
    tasks = []
    for table, grid, prefix in tables:
        for i, w in enumerate(grid):
            key = f"{prefix}{i}"
            if table.startswith("mpfr"):
                tasks.append(mpfr_task(key, w))
            elif table == "shared":
                tasks.append(ieee_task(key, w))
            elif table == "binary32-extension":
                tasks.append(ieee_task(key, w, BELOW_TYPE_RANGE["binary32"]))
            else:
                tasks.append(ieee_task(key, w, BELOW_TYPE_RANGE[table]))
    rows = compute(tasks)

    for table, grid, prefix in tables:
        check_properties(grid, rows, [f"{prefix}{i}" for i in range(len(grid))])
    counts: dict[str, list[tuple[int, int]]] = {}
    for name, (bits, _, _) in IEEE.items():
        points = shared + special[name] + (extension if name == "binary32" else [])
        counts[name] = check_asymptotic(sorted(set(points)), bits, name)
    counts["mpfr"] = check_asymptotic(sorted(set(mpfr + special["mpfr"])), MPFR_BITS, "mpfr-256")

    out: list[str] = []
    command = "--data --full" if full else "--data"
    grid_text = (
        "the full grid of the plan"
        if full
        else "the representative grid, a subset of the full grid (--data --full)"
    )
    out.append(
        f"""# Generated by tools/reference/boys-test-values.py {command}; do not edit.
#
# Grid: {grid_text}; see the generator.
#
# References of the Boys function F_0(w), ..., F_{MAX_ORDER}(w) (BOY-EQ-001) for the
# test modules/integrals/tests/test_boys.cpp, from mpmath.quad of BOY-EQ-001
# and mpmath.gammainc through BOY-EQ-008 (and mpmath.erf through BOY-EQ-016
# for n = 0), which agree before a value is written; see the generator and
# docs/verification/integrals.md, "Implementation record".
#
# point <table> <mantissa> <exponent> <F_0> ... <F_{MAX_ORDER}>
#   w = mantissa 2^exponent, exact in every type that uses the table. The
#   tables shared (binary32, binary64, binary128), binary32-extension,
#   binary32, binary64, and binary128 have {IEEE_DIGITS} significant digits; mpfr-grid
#   and mpfr (mpfr at 256 bits) have {MPFR_DIGITS}. Within a table, w increases.
#   "0" marks a value below the range of the types that use the table:
#   below 1e-5000 in shared, mpfr-grid, mpfr, and binary128, below 1e-46 in
#   binary32-extension and binary32, below 1e-325 in binary64.
# terms <type> <nmax> <largest k_e> <largest J>
#   The largest term counts of the algorithm, emulated at p bits, over the
#   points of the type, for top order nmax; 0 when no point takes the branch.
"""
    )
    for table, grid, prefix in tables:
        for i, w in enumerate(grid):
            m, e = mantissa_exponent(w)
            out.append(f"point {table} {m} {e} " + " ".join(rows[f"{prefix}{i}"]) + "\n")
    for name, label in TERM_TYPES.items():
        for n, (k_e, terms) in enumerate(counts[name]):
            out.append(f"terms {label} {n} {k_e} {terms}\n")
    return "".join(out)


def main() -> None:
    arguments = sys.argv[1:]
    usage = "usage: boys-test-values.py --data [--full] [--output FILE]"
    if not arguments or arguments[0] != "--data":
        print(usage, file=sys.stderr)
        sys.exit(2)
    arguments = arguments[1:]
    full = False
    output = None
    while arguments:
        if arguments[0] == "--full":
            full = True
            arguments = arguments[1:]
        elif arguments[0] == "--output" and len(arguments) >= 2:
            output = arguments[1]
            arguments = arguments[2:]
        else:
            print(usage, file=sys.stderr)
            sys.exit(2)
    text = data(full)
    if output is None:
        sys.stdout.write(text)
    else:
        with open(output, "w", encoding="ascii") as stream:
            stream.write(text)


if __name__ == "__main__":
    main()
