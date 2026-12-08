#!/usr/bin/env python3
"""Reference values for the tests of the system module.

The values are written to modules/system/tests/reference_values.hpp. They come
from routes that are independent of the code under test, as planned in
docs/verification/system.md, "Implementation correctness":

  - element symbols: read from the table of GEO-DEF-001 in
    docs/formulation/system/molecular-system.md itself, so that a change of the
    code or of the formulation fails the tests;
  - electron counts: the enumeration oracle of GEO-TR-004, which searches
    N_alpha = 0, ..., N with N_beta = N - N_alpha for a pair whose difference
    is M - 1, instead of evaluating GEO-EQ-009 and GEO-EQ-010;
  - nuclear repulsion energies of geometries whose distances are integers:
    exact rational arithmetic (fractions.Fraction) on GEO-EQ-004;
  - nuclear repulsion energies of other geometries: GEO-EQ-004 evaluated with
    mpmath at 2000 bits from the decimal input, angstrom converted with the
    exact decimal bohr_radius / 1e-10 = 0.529177210544 of
    docs/design/units-and-constants.md ("Adjusted constants");
  - the summation-order test: binary32 rounding (round to nearest, ties to
    even, IEEE 754 binary32 with subnormal numbers) of each division and each
    addition, emulated from exact rationals, in the pair order of
    docs/design/system.md ("Evaluation") and in reverse order;
  - the binary32 adequacy series: GEO-EQ-004 with mpmath at 400 bits, from the
    decimal input and from the positions as binary32 stores them (decimal
    rounded once to binary32; for angstrom, that value divided by the rounded
    factor and the quotient rounded, as docs/design/system.md, "Precision",
    describes);
  - the size limit of binary32 (docs/design/system.md, "Size limit of
    binary32"): the largest number of nuclei n for which the a priori bound
    gamma_{m+6} = (m + 6) u / (1 - (m + 6) u), m = n (n - 1) / 2, u = 2^-p, is
    at most 1e-4, found by bisection on n with gamma evaluated from its
    definition in exact rational arithmetic, not from the integer inequality
    the code uses; for p = 24 (binary32) and, for the record, p = 53.

Every reference energy is written with 400 significant digits, enough for the
tests of mpfr at 1024 bits (about 309 digits). The mpmath evaluation uses
2000 bits rather than the 1000 bits of the plan, because 1000 bits do not
resolve the unit roundoff of mpfr at 1024 bits; the series uses 400 bits and
is compared with mpfr at 256 bits only.

No value is taken from another program. Requires mpmath. To regenerate the
header of the tests:

    python3 tools/reference/system-test-values.py --header > modules/system/tests/reference_values.hpp

The large molecules of the binary32 adequacy series, beyond the a priori bound
of binary32, are written to a separate header used only by
system_test_binary32_adequacy --large (see "The large molecules" below). They
need numpy as well:

    python3 tools/reference/system-test-values.py --large-header > modules/system/tests/large_series_values.hpp
"""

from __future__ import annotations

import re
import sys
from fractions import Fraction
from pathlib import Path

import mpmath

REPOSITORY = Path(__file__).resolve().parents[2]
FORMULATION = REPOSITORY / "docs" / "formulation" / "system" / "molecular-system.md"

ENERGY_DIGITS = 400
REFERENCE_BITS = 2000
SERIES_BITS = 400
SERIES_DIGITS = 100

# bohr_radius / 1e-10, exact, from docs/design/units-and-constants.md.
BOHR_TO_ANGSTROM = Fraction("5.29177210544e-11") / Fraction("1e-10")

# IEEE 754 binary formats: name -> (precision p, emin).
IEEE = {"binary32": (24, -126), "binary64": (53, -1022), "binary128": (113, -16382)}
IEEE_EMAX = {"binary32": 127, "binary64": 1023, "binary128": 16383}

# ---------------------------------------------------------------------------
# Exact binary rounding.


def floor_log2(value: Fraction) -> int:
    """The integer e with 2^e <= value < 2^(e + 1), for value > 0."""
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    while Fraction(2) ** exponent > value:
        exponent -= 1
    while Fraction(2) ** (exponent + 1) <= value:
        exponent += 1
    return exponent


def round_binary(value: Fraction, precision: int, emin: int | None) -> Fraction:
    """The nearest number with `precision` significant bits, ties to even.

    With `emin`, numbers below 2^emin have the fixed quantum
    2^(emin - precision + 1): the subnormal numbers of an IEEE format. The
    result is not checked against the largest finite number.
    """
    if value == 0:
        return Fraction(0)
    sign = -1 if value < 0 else 1
    magnitude = abs(value)
    exponent = floor_log2(magnitude)
    if emin is not None and exponent < emin:
        exponent = emin
    quantum = Fraction(2) ** (exponent - precision + 1)
    scaled = magnitude / quantum
    integer = scaled.numerator // scaled.denominator
    remainder = scaled - integer
    if remainder > Fraction(1, 2) or (remainder == Fraction(1, 2) and integer % 2 == 1):
        integer += 1
    return sign * integer * quantum


def round_ieee(value: Fraction, name: str) -> Fraction:
    precision, emin = IEEE[name]
    result = round_binary(value, precision, emin)
    largest = (2 - Fraction(2) ** (1 - precision)) * Fraction(2) ** IEEE_EMAX[name]
    if abs(result) > largest:
        raise OverflowError(f"{value} exceeds the range of {name}")
    return result


def stored_coordinate(text: str, unit: str, name: str) -> Fraction | None:
    """The coordinate in bohr as an IEEE format stores it, or None when the
    reader rejects it (a nonzero value that rounds to zero or a value beyond
    the range)."""
    exact = Fraction(text)
    try:
        value = round_ieee(exact, name)
        if value == 0 and exact != 0:
            return None
        if unit == "angstrom":
            factor = round_ieee(BOHR_TO_ANGSTROM, name)
            value = round_ieee(value / factor, name)
            if value == 0 and exact != 0:
                return None
    except OverflowError:
        return None
    return value


# ---------------------------------------------------------------------------
# Decimal text.


def decimal_digits(value: Fraction, digits: int) -> str:
    """`value` rounded to `digits` significant digits, ties away from zero, in
    the form d.ddd...e<exponent>; "0" for zero."""
    if value == 0:
        return "0"
    sign = "-" if value < 0 else ""
    magnitude = abs(value)
    exponent = 0
    while magnitude >= 10:
        magnitude /= 10
        exponent += 1
    while magnitude < 1:
        magnitude *= 10
        exponent -= 1
    scaled = magnitude * 10 ** (digits - 1)
    integer = scaled.numerator // scaled.denominator
    if scaled - integer >= Fraction(1, 2):
        integer += 1
    text = str(integer)
    if len(text) > digits:
        text = text[:digits]
        exponent += 1
    return f"{sign}{text[0]}.{text[1:]}e{exponent}"


def decimal_upward(value: Fraction, digits: int) -> str:
    """A decimal with `digits` significant digits that is at least `value`,
    for value > 0."""
    magnitude = value
    exponent = 0
    while magnitude >= 10:
        magnitude /= 10
        exponent += 1
    while magnitude < 1:
        magnitude *= 10
        exponent -= 1
    scaled = magnitude * 10 ** (digits - 1)
    integer = -((-scaled.numerator) // scaled.denominator)
    text = str(integer)
    if len(text) > digits:
        text = text[:digits]
        exponent += 1
    return f"{text[0]}.{text[1:]}e{exponent}"


def exact_decimal(value: Fraction) -> str:
    """The exact decimal text of a dyadic rational."""
    if value == 0:
        return "0"
    sign = "-" if value < 0 else ""
    magnitude = abs(value)
    denominator = magnitude.denominator
    shift = denominator.bit_length() - 1
    assert denominator == 1 << shift, "not a dyadic rational"
    digits = magnitude.numerator * 5**shift
    text = str(digits)
    if shift == 0:
        return sign + text
    text = text.rjust(shift + 1, "0")
    return f"{sign}{text[:-shift]}.{text[-shift:]}"


def mpf_decimal(value: mpmath.mpf, digits: int) -> str:
    return mpmath.nstr(value, digits, strip_zeros=False, min_fixed=1, max_fixed=0)


# ---------------------------------------------------------------------------
# Element symbols.


def element_symbols() -> list[str]:
    """The 118 symbols of the table of GEO-DEF-001, in order."""
    text = FORMULATION.read_text(encoding="utf-8")
    symbols: list[str] = []
    expected_first = 1
    for line in text.splitlines():
        match = re.match(r"^\| (\d+)–(\d+) \| (.*) \|$", line)
        if match is None:
            continue
        first, last = int(match.group(1)), int(match.group(2))
        row = re.findall(r"`([^`]*)`", match.group(3))
        if first != expected_first or len(row) != last - first + 1:
            raise SystemExit(f"Unexpected row of the element table: {line}")
        symbols.extend(row)
        expected_first = last + 1
    if len(symbols) != 118 or len(set(symbols)) != 118:
        raise SystemExit("The element table of GEO-DEF-001 does not hold 118 distinct symbols")
    return symbols


def rejected_symbols(symbols: list[str]) -> list[str]:
    fixed = ["D", "T", "X", "Xx", "Uue", "h", "HE", "he", ""]
    two_letter = [
        upper + lower
        for upper in "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
        for lower in "abcdefghijklmnopqrstuvwxyz"
        if upper + lower not in symbols
    ]
    rejected = fixed + two_letter
    assert not set(rejected) & set(symbols)
    return rejected


# ---------------------------------------------------------------------------
# Electron counts: the enumeration oracle of GEO-TR-004.

COUNT_SUMS = range(1, 41)
COUNT_CHARGES = range(-5, 46)
COUNT_MULTIPLICITIES = range(1, 46)
ALPHA_DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
# Rejection codes, in the order of the checks of docs/design/system.md.
REJECT_CHARGE = "-"  # N < 0
REJECT_TOO_FEW = ">"  # M - 1 > N
REJECT_PARITY = "%"  # parity


def count_code(nuclear_charge_sum: int, charge: int, multiplicity: int) -> str:
    total = nuclear_charge_sum - charge
    if total < 0:
        return REJECT_CHARGE
    solutions = [
        alpha
        for alpha in range(0, total + 1)
        if (alpha + (total - alpha) == total) and (alpha - (total - alpha) == multiplicity - 1)
    ]
    if len(solutions) > 1:
        raise SystemExit("more than one solution")
    if solutions:
        return ALPHA_DIGITS[solutions[0]]
    # Not admissible; the reported reason follows the order of the checks.
    if multiplicity - 1 > total:
        return REJECT_TOO_FEW
    return REJECT_PARITY


# ---------------------------------------------------------------------------
# Geometries for the nuclear repulsion energy.


class Geometry:
    def __init__(self, name: str, unit: str, atoms: list[tuple[str, tuple[str, str, str]]]):
        self.name = name
        self.unit = unit
        self.atoms = atoms

    def exact_positions(self) -> list[tuple[Fraction, Fraction, Fraction]]:
        factor = BOHR_TO_ANGSTROM if self.unit == "angstrom" else Fraction(1)
        return [tuple(Fraction(c) / factor for c in position) for _, position in self.atoms]

    def charges(self, symbols: list[str]) -> list[int]:
        return [symbols.index(element) + 1 for element, _ in self.atoms]


def integer_distance(a, b) -> int | None:
    square = sum((x - y) ** 2 for x, y in zip(a, b))
    if square.denominator != 1:
        return None
    root = int(mpmath.sqrt(square.numerator))
    for candidate in (root - 1, root, root + 1):
        if candidate >= 0 and candidate * candidate == square:
            return candidate
    return None


def exact_energy(geometry: Geometry, symbols: list[str]) -> Fraction | None:
    """GEO-EQ-004 exactly, when every distance is an integer."""
    positions = geometry.exact_positions()
    charges = geometry.charges(symbols)
    energy = Fraction(0)
    for a in range(len(positions)):
        for b in range(a + 1, len(positions)):
            distance = integer_distance(positions[a], positions[b])
            if distance is None:
                return None
            energy += Fraction(charges[a] * charges[b], distance)
    return energy


def reference_energy(geometry: Geometry, symbols: list[str], bits: int) -> mpmath.mpf:
    """GEO-EQ-004 with mpmath from the decimal input."""
    mpmath.mp.prec = bits
    factor = mpmath.mpf(BOHR_TO_ANGSTROM.numerator) / BOHR_TO_ANGSTROM.denominator
    positions = []
    for _, position in geometry.atoms:
        coordinates = [mpmath.mpf(c) for c in position]
        if geometry.unit == "angstrom":
            coordinates = [c / factor for c in coordinates]
        positions.append(coordinates)
    charges = geometry.charges(symbols)
    energy = mpmath.mpf(0)
    for a in range(len(positions)):
        for b in range(a + 1, len(positions)):
            distance = mpmath.sqrt(sum((x - y) ** 2 for x, y in zip(positions[a], positions[b])))
            energy += charges[a] * charges[b] / distance
    return energy


def input_factor(geometry: Geometry) -> Fraction:
    """max over A < B of (|R_A| + |R_B|) / R_AB, as an upper bound."""
    mpmath.mp.prec = 200
    positions = [[mpmath.mpf(c.numerator) / c.denominator for c in p] for p in geometry.exact_positions()]
    norms = [mpmath.sqrt(sum(c * c for c in p)) for p in positions]
    largest = mpmath.mpf(0)
    for a in range(len(positions)):
        for b in range(a + 1, len(positions)):
            distance = mpmath.sqrt(sum((x - y) ** 2 for x, y in zip(positions[a], positions[b])))
            largest = max(largest, (norms[a] + norms[b]) / distance)
    # Rounded upward with a relative margin far above the 200-bit evaluation.
    bound = Fraction(mpmath.nstr(largest, 40)) * (1 + Fraction(1, 10**12))
    return bound


def applicable(geometry: Geometry, name: str) -> bool:
    return all(
        stored_coordinate(c, geometry.unit, name) is not None for _, p in geometry.atoms for c in p
    )


def subnormal_component(geometry: Geometry, name: str) -> bool:
    """Whether some nonzero component square d_k^2 of the stored positions
    lies below the smallest normal number of the format."""
    precision, emin = IEEE[name]
    if not applicable(geometry, name):
        return False
    stored = [[stored_coordinate(c, geometry.unit, name) for c in p] for _, p in geometry.atoms]
    smallest_normal = Fraction(2) ** emin
    for a in range(len(stored)):
        for b in range(a + 1, len(stored)):
            for k in range(3):
                difference = round_ieee(stored[a][k] - stored[b][k], name)
                square = difference * difference
                if square != 0 and square < smallest_normal:
                    return True
    return False


def binary32_recursive_sums(geometry: Geometry, symbols: list[str]) -> tuple[Fraction, Fraction]:
    """The binary32 recursive sums of the correctly rounded terms in the
    specified pair order and in reverse order, for a geometry whose
    coordinates, differences, squares, sums of squares, and distances are
    integers of magnitude at most 2^24 in bohr."""
    if geometry.unit != "bohr":
        raise SystemExit(f"{geometry.name}: the summation-order test needs bohr")
    positions = geometry.exact_positions()
    limit = 2**24
    for position in positions:
        for c in position:
            if c.denominator != 1 or abs(c) > limit:
                raise SystemExit(f"{geometry.name}: coordinate {c} is not an exact integer")
    charges = geometry.charges(symbols)
    terms = []
    for a in range(len(positions)):
        for b in range(a + 1, len(positions)):
            differences = [x - y for x, y in zip(positions[a], positions[b])]
            squares = [d * d for d in differences]
            partial = squares[0] + squares[1]
            total = partial + squares[2]
            for value in differences + squares + [partial, total]:
                if abs(value) > limit:
                    raise SystemExit(f"{geometry.name}: {value} is not exact in binary32")
            distance = integer_distance(positions[a], positions[b])
            if distance is None or distance > limit:
                raise SystemExit(f"{geometry.name}: a distance is not an integer")
            terms.append(round_ieee(Fraction(charges[a] * charges[b], distance), "binary32"))

    def recursive(sequence: list[Fraction]) -> Fraction:
        accumulator = Fraction(0)
        for term in sequence:
            accumulator = round_ieee(accumulator + term, "binary32")
        return accumulator

    return recursive(terms), recursive(list(reversed(terms)))


def integer_atoms(elements: list[str], positions: list[tuple[int, int, int]]):
    return [(e, tuple(str(c) for c in p)) for e, p in zip(elements, positions)]


def geometries() -> list[tuple[Geometry, bool]]:
    """(geometry, summation-order test) pairs."""
    triangle = [(0, 0, 0), (3, 0, 0), (0, 4, 0)]
    tetrahedron = [(0, 0, 0), (0, 0, 6), (0, 8, 0), (6, 2, 3)]
    result = [
        # Rational geometries: integer coordinates and distances in bohr.
        (Geometry("single-atom", "bohr", integer_atoms(["He"], [(1, -2, 3)])), False),
        (Geometry("h2-distance-3", "bohr", integer_atoms(["H", "H"], [(0, 0, 0), (0, 0, 3)])), False),
        (Geometry("og2-distance-7", "bohr", integer_atoms(["Og", "Og"], [(0, 0, 0), (0, 7, 0)])), False),
        (Geometry("u-f-distance-5", "bohr", integer_atoms(["U", "F"], [(0, 0, 0), (3, 4, 0)])), False),
        (Geometry("triangle-h", "bohr", integer_atoms(["H", "H", "H"], triangle)), False),
        (Geometry("triangle-og-u-c", "bohr", integer_atoms(["Og", "U", "C"], triangle)), False),
        (Geometry("tetrahedron-h", "bohr", integer_atoms(["H"] * 4, tetrahedron)), False),
        (Geometry("tetrahedron-og-fe-h-ts", "bohr", integer_atoms(["Og", "Fe", "H", "Ts"], tetrahedron)), False),
        # Summation order: terms that differ by many orders of magnitude.
        (
            Geometry(
                "line-og-og-h",
                "bohr",
                integer_atoms(["Og", "Og"] + ["H"] * 10, [(0, 0, 0), (1, 0, 0)] + [(4000 + i, 0, 0) for i in range(10)]),
            ),
            True,
        ),
        (
            Geometry(
                "tetrahedron-x3-h-og-og-h",
                "bohr",
                integer_atoms(["H", "Og", "Og", "H"], [(3 * x, 3 * y, 3 * z) for x, y, z in tetrahedron]),
            ),
            True,
        ),
        # High-precision references from decimal input.
        (
            Geometry("h2-bohr-1.4", "bohr", [("H", ("0", "0", "0")), ("H", ("0", "0", "1.4"))]),
            False,
        ),
        (
            Geometry(
                "water-angstrom",
                "angstrom",
                [
                    ("O", ("0.0", "0.0", "0.1173")),
                    ("H", ("0.0", "0.7572", "-0.4692")),
                    ("H", ("0.0", "-0.7572", "-0.4692")),
                ],
            ),
            False,
        ),
        (
            Geometry(
                "water-angstrom-far",
                "angstrom",
                [
                    ("O", ("1000.0", "-1000.0", "1000.1173")),
                    ("H", ("1000.0", "-999.2428", "999.5308")),
                    ("H", ("1000.0", "-1000.7572", "999.5308")),
                ],
            ),
            False,
        ),
        (
            Geometry(
                "uf6-angstrom",
                "angstrom",
                [
                    ("U", ("0", "0", "0")),
                    ("F", ("1.996", "0", "0")),
                    ("F", ("-1.996", "0", "0")),
                    ("F", ("0", "1.996", "0")),
                    ("F", ("0", "-1.996", "0")),
                    ("F", ("0", "0", "1.996")),
                    ("F", ("0", "0", "-1.996")),
                ],
            ),
            False,
        ),
        (
            Geometry(
                "irregular-bohr",
                "bohr",
                [
                    ("Og", ("0.1", "-0.2", "0.3")),
                    ("Pb", ("2.71828", "1.41421", "-3.14159")),
                    ("C", ("-1.5e0", "4.25", "0.0001")),
                    ("H", ("7.3", "-6.1", "5.9e-1")),
                    ("Lv", ("-3.3333", "-2.2222", "1.1111")),
                ],
            ),
            False,
        ),
        # A component square below the smallest normal number of binary32.
        (
            Geometry("subnormal-binary32", "bohr", [("H", ("0", "0", "0")), ("H", ("1e-20", "1.2e-19", "0"))]),
            False,
        ),
        # A component square below the smallest normal number of binary64; the
        # coordinates round to zero in binary32, so it is not run there.
        (
            Geometry("subnormal-binary64", "bohr", [("H", ("0", "0", "0")), ("H", ("1e-160", "2e-154", "0"))]),
            False,
        ),
        # A component square below the smallest normal number of binary128
        # (d_x^2 = 1e-4940), while the squared distance is above it; the
        # coordinates round to zero in binary32 and binary64.
        (
            Geometry("subnormal-binary128", "bohr", [("H", ("0", "0", "0")), ("H", ("1e-2470", "2e-2466", "0"))]),
            False,
        ),
    ]
    return result


# ---------------------------------------------------------------------------
# The binary32 adequacy series (docs/verification/system.md, "Binary32
# adequacy"). A molecule is a chain along x or a cubic lattice; coordinate
# values are (offset + i * spacing) * 10^-scale, written as the text
# "<offset + i * spacing>e-<scale>" so that the test builds the same text.


class Series:
    def __init__(self, name, element, unit, shape, edge, spacing, offset, scale):
        self.name = name
        self.element = element
        self.unit = unit
        self.shape = shape  # "chain" or "lattice"
        self.edge = edge  # atoms of a chain, atoms per edge of a lattice
        self.spacing = spacing
        self.offset = offset
        self.scale = scale

    def text(self, index: int) -> str:
        return f"{self.offset + index * self.spacing}e-{self.scale}"

    def geometry(self) -> Geometry:
        atoms = []
        if self.shape == "chain":
            for i in range(self.edge):
                atoms.append((self.element, (self.text(i), self.text(0), self.text(0))))
        else:
            for i in range(self.edge):
                for j in range(self.edge):
                    for k in range(self.edge):
                        atoms.append((self.element, (self.text(i), self.text(j), self.text(k))))
        return Geometry(self.name, self.unit, atoms)


def series() -> list[Series]:
    result = []
    for count in (2, 10, 58, 59, 100, 1000):
        result.append(Series(f"h-chain-{count}", "H", "bohr", "chain", count, 14, 0, 1))
        result.append(Series(f"h-chain-{count}-far", "H", "bohr", "chain", count, 14, 1000, 1))
    for edge in (2, 5, 10):
        result.append(Series(f"c-lattice-{edge ** 3}", "C", "bohr", "lattice", edge, 29, 0, 1))
        result.append(Series(f"c-lattice-{edge ** 3}-far", "C", "bohr", "lattice", edge, 29, 1000, 1))
    result.append(Series("c-lattice-125-angstrom-far", "C", "angstrom", "lattice", 5, 154, 5000, 2))
    return result


# The accuracy requirement of binary32 (owner decision of 2026-12-08).
SIZE_LIMIT_BOUND = Fraction(1, 10 ** 4)
SIZE_LIMIT_PRECISIONS = (24, 53)


def bound_gamma(atoms: int, precision: int) -> Fraction | None:
    """gamma_{m+6} for `atoms` nuclei in exact arithmetic, or None when (m + 6) u >= 1."""
    ku = Fraction(atoms * (atoms - 1) // 2 + 6, 2 ** precision)
    if ku >= 1:
        return None
    return ku / (1 - ku)


def within_size_bound(atoms: int, precision: int) -> bool:
    value = bound_gamma(atoms, precision)
    return value is not None and value <= SIZE_LIMIT_BOUND


def size_limit(precision: int) -> int:
    """The largest n >= 1 with gamma_{m+6} <= 1e-4, by bisection; gamma grows with n."""
    low, high = 1, 2
    if not within_size_bound(low, precision):
        raise SystemExit(f"no number of nuclei satisfies the bound at {precision} bits")
    while within_size_bound(high, precision):
        low, high = high, 2 * high
    while high - low > 1:
        middle = (low + high) // 2
        if within_size_bound(middle, precision):
            low = middle
        else:
            high = middle
    return low


def series_energies(geometry: Geometry, symbols: list[str]) -> tuple[mpmath.mpf, mpmath.mpf]:
    """GEO-EQ-004 at SERIES_BITS from the decimal input and from the positions
    as binary32 stores them."""
    mpmath.mp.prec = SERIES_BITS
    charges = geometry.charges(symbols)

    def evaluate(positions) -> mpmath.mpf:
        energy = mpmath.mpf(0)
        n = len(positions)
        for a in range(n):
            xa, ya, za = positions[a]
            for b in range(a + 1, n):
                xb, yb, zb = positions[b]
                energy += charges[a] * charges[b] / mpmath.sqrt((xa - xb) ** 2 + (ya - yb) ** 2 + (za - zb) ** 2)
        return energy

    def to_mpf(value: Fraction) -> mpmath.mpf:
        return mpmath.mpf(value.numerator) / value.denominator

    exact = [tuple(to_mpf(c) for c in p) for p in geometry.exact_positions()]
    stored = [
        tuple(to_mpf(stored_coordinate(c, geometry.unit, "binary32")) for c in p) for _, p in geometry.atoms
    ]
    return evaluate(exact), evaluate(stored)


# ---------------------------------------------------------------------------
# The large molecules of the binary32 adequacy series (docs/verification/
# system.md, "Binary32 adequacy", "Beyond the a priori bound"). Their energies
# are not evaluated pair by pair in mpmath, which would take hours:
#
#   - from the decimal input, every difference of positions is an exact
#     multiple of the spacing h, so GEO-EQ-004 is a sum over the distinct
#     integer offsets (a, b, c) between two atoms, each weighted by the number
#     of pairs with that offset; it is evaluated with mpmath at SERIES_BITS.
#     The route groups pairs by offset, unlike the production code, and is
#     checked against the pairwise mpmath evaluation of series_energies for the
#     smaller molecules of the series;
#   - from the positions as binary32 stores them, the terms are evaluated pair
#     by pair in binary64 with numpy and added with math.fsum (correctly
#     rounded). Each difference of stored positions is exact in binary64
#     (checked); the three squares, two additions, the square root, and the
#     division round at most six times, which changes a term by at most about
#     3.5 units of binary64 relative, and fsum adds half a unit. Every term is
#     positive, so the sum has a relative error below 4 * 2^-53 < 5e-16, far
#     below the binary32 errors it separates. This is a bounded binary64
#     reference, not an arbitrary-precision one.


def large_series() -> list[Series]:
    return [
        Series("h-chain-3000", "H", "bohr", "chain", 3000, 14, 0, 1),
        Series("h-chain-10000", "H", "bohr", "chain", 10000, 14, 0, 1),
        Series("c-lattice-2744", "C", "bohr", "lattice", 14, 29, 0, 1),
        Series("c-lattice-5832", "C", "bohr", "lattice", 18, 29, 0, 1),
        Series("c-lattice-10648", "C", "bohr", "lattice", 22, 29, 0, 1),
    ]


def series_spacing(molecule: Series) -> Fraction:
    """The spacing h in bohr, exact."""
    h = Fraction(molecule.spacing) / Fraction(10) ** molecule.scale
    if molecule.unit == "angstrom":
        h /= BOHR_TO_ANGSTROM
    return h


def grouped_energy(molecule: Series, symbols: list[str]) -> mpmath.mpf:
    """GEO-EQ-004 from the decimal input, grouped by integer offset."""
    mpmath.mp.prec = SERIES_BITS
    charge = symbols.index(molecule.element) + 1
    n = molecule.edge
    h = series_spacing(molecule)
    weights: dict[int, int] = {}  # squared offset -> number of unordered pairs
    if molecule.shape == "chain":
        for a in range(1, n):
            weights[a * a] = weights.get(a * a, 0) + (n - a)
    else:
        # Ordered pairs with offset (a, b, c), a, b, c in -(n-1)..n-1, number
        # (n - |a|)(n - |b|)(n - |c|); the offsets of one sign pattern are
        # folded with the factor 2 for a nonzero component, and the sum over
        # ordered pairs is halved at the end.
        def weight(a: int) -> int:
            return (n - a) * (1 if a == 0 else 2)

        ordered: dict[int, int] = {}
        for a in range(n):
            for b in range(n):
                for c in range(n):
                    if a == b == c == 0:
                        continue
                    q = a * a + b * b + c * c
                    ordered[q] = ordered.get(q, 0) + weight(a) * weight(b) * weight(c)
        for q, count in ordered.items():
            assert count % 2 == 0
            weights[q] = count // 2
    total = mpmath.mpf(0)
    for q in sorted(weights):
        total += weights[q] / mpmath.sqrt(q)
    hm = mpmath.mpf(h.numerator) / h.denominator
    return charge * charge * total / hm


def large_stored_energy(molecule: Series, symbols: list[str]) -> Fraction:
    """GEO-EQ-004 from the positions as binary32 stores them, in binary64
    with numpy, added with math.fsum."""
    import itertools
    import math

    import numpy

    charge = symbols.index(molecule.element) + 1
    n = molecule.edge
    values = [stored_coordinate(molecule.text(i), molecule.unit, "binary32") for i in range(n)]
    # Every stored value is a multiple of 2^(e_min - 23), e_min the exponent
    # of the smallest nonzero magnitude, and below 2^(e_max + 1); a difference
    # is then a multiple of that quantum below 2^(e_max + 2), exact in binary64
    # when e_max + 2 - (e_min - 23) <= 53.
    nonzero = [abs(v) for v in values if v != 0]
    e_min = min(floor_log2(v) for v in nonzero)
    e_max = max(floor_log2(v) for v in nonzero)
    if e_max + 2 - (e_min - 23) > 53:
        raise SystemExit(f"{molecule.name}: differences of stored positions are not exact in binary64")
    floats = [float(v) for v in values]
    assert all(Fraction(f) == v for f, v in zip(floats, values))
    if molecule.shape == "chain":
        xs = numpy.array(floats)
        ys = numpy.full(n, floats[0])
        zs = numpy.full(n, floats[0])
    else:
        grid = numpy.array(floats)
        xs = numpy.repeat(grid, n * n)
        ys = numpy.tile(numpy.repeat(grid, n), n)
        zs = numpy.tile(grid, n * n)
    numerator = float(charge * charge)

    def rows():
        for a in range(len(xs) - 1):
            dx = xs[a + 1 :] - xs[a]
            dy = ys[a + 1 :] - ys[a]
            dz = zs[a + 1 :] - zs[a]
            squares = dx * dx + dy * dy + dz * dz
            yield (numerator / numpy.sqrt(squares)).tolist()

    return Fraction(math.fsum(itertools.chain.from_iterable(rows())))


def large_input_factor(molecule: Series) -> Fraction:
    """An upper bound of max over A < B of (|R_A| + |R_B|) / R_AB: twice the
    largest norm over the smallest distance h."""
    mpmath.mp.prec = 200
    h = series_spacing(molecule)
    largest = 0
    for i in (0, molecule.edge - 1):
        coordinate = Fraction(molecule.text(i)) / (BOHR_TO_ANGSTROM if molecule.unit == "angstrom" else 1)
        largest = max(largest, abs(coordinate))
    if molecule.shape == "chain":
        norm = mpmath.mpf(largest.numerator) / largest.denominator
    else:
        norm = mpmath.sqrt(3) * largest.numerator / largest.denominator
    bound = 2 * norm / (mpmath.mpf(h.numerator) / h.denominator)
    return Fraction(mpmath.nstr(bound, 40)) * (1 + Fraction(1, 10**12))


def check_grouped_route(symbols: list[str]) -> None:
    """The grouped route agrees with the pairwise mpmath evaluation."""
    for molecule in series():
        if molecule.offset != 0 or molecule.unit != "bohr" or molecule.edge > 100:
            continue
        pairwise, _ = series_energies(molecule.geometry(), symbols)
        grouped = grouped_energy(molecule, symbols)
        mpmath.mp.prec = SERIES_BITS
        if abs(grouped - pairwise) > abs(pairwise) * mpmath.mpf(2) ** (20 - SERIES_BITS):
            raise SystemExit(f"{molecule.name}: grouped and pairwise energies disagree")
        print(f"grouped route checked on {molecule.name}", file=sys.stderr)


# ---------------------------------------------------------------------------
# Output.


def cpp_string(text: str) -> str:
    assert '"' not in text and "\\" not in text
    return f'"{text}"'


def cpp_bool(value: bool) -> str:
    return "true" if value else "false"


def cpp_identifier(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "_", name)


def check_rounding_agrees(exact: Fraction, text: str, name: str) -> None:
    """The 400-digit decimal rounds to the same value as the exact energy at
    every precision the tests use."""
    approximate = Fraction(text)
    for precision, emin in [IEEE["binary32"], IEEE["binary64"], IEEE["binary128"], (256, None), (512, None), (1024, None)]:
        if round_binary(exact, precision, emin) != round_binary(approximate, precision, emin):
            raise SystemExit(f"{name}: the decimal reference does not round like the exact value")


def header() -> str:
    symbols = element_symbols()
    lines: list[str] = []
    out = lines.append
    out("#ifndef MAHOQC_SYSTEM_TESTS_REFERENCE_VALUES_HPP")
    out("#define MAHOQC_SYSTEM_TESTS_REFERENCE_VALUES_HPP")
    out("")
    out("// Generated by tools/reference/system-test-values.py --header; do not edit.")
    out("//")
    out("// Reference values from routes independent of the code under test: the element")
    out("// table read from docs/formulation/system/molecular-system.md, the enumeration")
    out("// oracle of GEO-TR-004 for the electron counts, exact rational arithmetic and")
    out("// mpmath for the nuclear repulsion energies, and emulated binary32 rounding for")
    out("// the summation-order test. See the generator for each route.")
    out("")
    out("#include <array>")
    out("#include <cstdint>")
    out("#include <span>")
    out("#include <string_view>")
    out("")
    out("namespace mahoqc::test::reference {")
    out("")
    out("// GEO-DEF-001, read from the formulation; symbol k has atomic number k + 1.")
    out(f"inline constexpr std::array<std::string_view, {len(symbols)}> element_symbols{{")
    for start in range(0, len(symbols), 10):
        out("    " + " ".join(f"{cpp_string(s)}," for s in symbols[start : start + 10]))
    out("};")
    out("")
    rejected = rejected_symbols(symbols)
    out("// Strings that are not element symbols: fixed cases and every upper-case")
    out("// letter followed by a lower-case letter that is not in the table.")
    out(f"inline constexpr std::array<std::string_view, {len(rejected)}> rejected_symbols{{")
    for start in range(0, len(rejected), 12):
        out("    " + " ".join(f"{cpp_string(s)}," for s in rejected[start : start + 12]))
    out("};")
    out("")

    out("// The enumeration oracle of the electron counts. For nuclear charge sum S,")
    out("// charge Q, and multiplicity M, character M - count_multiplicity_first of")
    out("// count_oracle[(S - count_sum_first) * count_charges + (Q - count_charge_first)]")
    out("// is the digit of N_alpha in count_alpha_digits when the pair is admissible,")
    out("// with N_beta = N - N_alpha; otherwise it is the rejection reported first in")
    out("// the order of docs/design/system.md: count_reject_charge (N < 0),")
    out("// count_reject_too_few (M - 1 > N), or count_reject_parity.")
    out(f"inline constexpr std::int64_t count_sum_first = {COUNT_SUMS.start};")
    out(f"inline constexpr std::int64_t count_sums = {len(COUNT_SUMS)};")
    out(f"inline constexpr std::int64_t count_charge_first = {COUNT_CHARGES.start};")
    out(f"inline constexpr std::int64_t count_charges = {len(COUNT_CHARGES)};")
    out(f"inline constexpr std::int64_t count_multiplicity_first = {COUNT_MULTIPLICITIES.start};")
    out(f"inline constexpr std::int64_t count_multiplicities = {len(COUNT_MULTIPLICITIES)};")
    out(f"inline constexpr std::string_view count_alpha_digits = {cpp_string(ALPHA_DIGITS)};")
    out(f"inline constexpr char count_reject_charge = '{REJECT_CHARGE}';")
    out(f"inline constexpr char count_reject_too_few = '{REJECT_TOO_FEW}';")
    out(f"inline constexpr char count_reject_parity = '{REJECT_PARITY}';")
    out(f"inline constexpr std::array<std::string_view, {len(COUNT_SUMS) * len(COUNT_CHARGES)}> count_oracle{{")
    for total in COUNT_SUMS:
        for charge in COUNT_CHARGES:
            row = "".join(count_code(total, charge, m) for m in COUNT_MULTIPLICITIES)
            out(f"    {cpp_string(row)},")
    out("};")
    out("")

    out("struct Atom {")
    out("    std::string_view element;")
    out("    std::array<std::string_view, 3> position;")
    out("};")
    out("")
    out("// A geometry of the nuclear repulsion tests.")
    out("//")
    out("//   energy            GEO-EQ-004 with 400 significant digits: exact when")
    out("//                     `exact`, otherwise from mpmath at 2000 bits")
    out("//   exact             every coordinate and distance is an integer in bohr")
    out("//   input_factor      max over A < B of (|R_A| + |R_B|) / R_AB, rounded")
    out("//                     upward; the input bound of docs/verification/system.md")
    out("//   applicable        per binary32, binary64, binary128: whether the reader")
    out("//                     accepts every coordinate (always for mpfr)")
    out("//   subnormal         per binary32, binary64, binary128: whether a component")
    out("//                     square of the stored positions lies below the smallest")
    out("//                     normal number")
    out("//   binary32_sum      for the summation-order test, the exact decimal of the")
    out("//                     emulated binary32 recursive sum in the specified order;")
    out("//                     empty otherwise")
    out("struct Geometry {")
    out("    std::string_view name;")
    out("    std::string_view unit;")
    out("    std::span<const Atom> atoms;")
    out("    std::string_view energy;")
    out("    bool exact;")
    out("    std::string_view input_factor;")
    out("    std::array<bool, 3> applicable;")
    out("    std::array<bool, 3> subnormal;")
    out("    std::string_view binary32_sum;")
    out("};")
    out("")
    entries = []
    for geometry, summation in geometries():
        identifier = cpp_identifier(geometry.name) + "_atoms"
        out(f"inline constexpr std::array<Atom, {len(geometry.atoms)}> {identifier}{{{{")
        for element, position in geometry.atoms:
            out(f"    {{{cpp_string(element)}, {{{', '.join(cpp_string(c) for c in position)}}}}},")
        out("}};")
        exact = exact_energy(geometry, symbols)
        if exact is not None:
            energy_text = decimal_digits(exact, ENERGY_DIGITS)
            check_rounding_agrees(exact, energy_text, geometry.name)
            factor_text = "0"
        else:
            energy = reference_energy(geometry, symbols, REFERENCE_BITS)
            energy_text = mpf_decimal(energy, ENERGY_DIGITS)
            factor_text = decimal_upward(input_factor(geometry), 6)
        binary32_sum = ""
        if summation:
            forward, backward = binary32_recursive_sums(geometry, symbols)
            if forward == backward:
                raise SystemExit(f"{geometry.name}: both orders round alike in binary32")
            binary32_sum = exact_decimal(forward)
        formats = ("binary32", "binary64", "binary128")
        flags = [subnormal_component(geometry, name) for name in formats]
        accepted = [applicable(geometry, name) for name in formats]
        entries.append(
            f"    Geometry{{{cpp_string(geometry.name)}, {cpp_string(geometry.unit)}, {identifier},\n"
            f"             {cpp_string(energy_text)},\n"
            f"             {cpp_bool(exact is not None)}, {cpp_string(factor_text)}, "
            f"{{{', '.join(cpp_bool(a) for a in accepted)}}}, "
            f"{{{', '.join(cpp_bool(f) for f in flags)}}}, {cpp_string(binary32_sum)}}},"
        )
    out("")
    out(f"inline constexpr std::array<Geometry, {len(entries)}> geometries{{")
    lines.extend(entries)
    out("};")
    out("")

    out("// The binary32 adequacy series. Atom i of a chain is at (c(i), c(0), c(0));")
    out("// atom (i, j, k) of a lattice, in the order i, then j, then k, is at")
    out("// (c(i), c(j), c(k)), where c(i) is the decimal text")
    out('// "<offset + i * spacing>e-<scale>". energy is GEO-EQ-004 from the decimal')
    out("// input and energy_binary32_positions from the positions as binary32 stores")
    out("// them, both from mpmath at 400 bits with 100 significant digits.")
    out("struct SeriesMolecule {")
    out("    std::string_view name;")
    out("    std::string_view element;")
    out("    std::string_view unit;")
    out("    bool lattice;")
    out("    std::int64_t edge;")
    out("    std::int64_t spacing;")
    out("    std::int64_t offset;")
    out("    std::int64_t scale;")
    out("    std::string_view energy;")
    out("    std::string_view energy_binary32_positions;")
    out("    std::string_view input_factor;")
    out("};")
    out("")
    series_entries = []
    for molecule in series():
        geometry = molecule.geometry()
        from_input, from_stored = series_energies(geometry, symbols)
        factor = input_factor(geometry)
        series_entries.append(
            f"    SeriesMolecule{{{cpp_string(molecule.name)}, {cpp_string(molecule.element)}, "
            f"{cpp_string(molecule.unit)}, {cpp_bool(molecule.shape == 'lattice')}, {molecule.edge}, "
            f"{molecule.spacing}, {molecule.offset}, {molecule.scale},\n"
            f"                   {cpp_string(mpf_decimal(from_input, SERIES_DIGITS))},\n"
            f"                   {cpp_string(mpf_decimal(from_stored, SERIES_DIGITS))},\n"
            f"                   {cpp_string(decimal_upward(factor, 6))}}},"
        )
        print(f"series {molecule.name} done", file=sys.stderr)
    out(f"inline constexpr std::array<SeriesMolecule, {len(series_entries)}> series{{")
    lines.extend(series_entries)
    out("};")
    out("")
    out("// The size limit of docs/design/system.md, \"Size limit of binary32\": the")
    out("// largest number of nuclei for which gamma_{m+6} <= 1e-4 at the given")
    out("// precision, from exact rational arithmetic on the definition of gamma.")
    out("struct SizeLimit {")
    out("    long precision;")
    out("    std::int64_t atoms;")
    out("};")
    out("")
    limits = [f"    SizeLimit{{{precision}, {size_limit(precision)}}}," for precision in SIZE_LIMIT_PRECISIONS]
    out(f"inline constexpr std::array<SizeLimit, {len(limits)}> size_limits{{")
    lines.extend(limits)
    out("};")
    out("")
    out("} // namespace mahoqc::test::reference")
    out("")
    out("#endif")
    return "\n".join(lines) + "\n"


def large_header() -> str:
    symbols = element_symbols()
    check_grouped_route(symbols)
    lines: list[str] = []
    out = lines.append
    out("#ifndef MAHOQC_SYSTEM_TESTS_LARGE_SERIES_VALUES_HPP")
    out("#define MAHOQC_SYSTEM_TESTS_LARGE_SERIES_VALUES_HPP")
    out("")
    out("// Generated by tools/reference/system-test-values.py --large-header; do not edit.")
    out("//")
    out("// The large molecules of the binary32 adequacy series, beyond the a priori")
    out("// bound of binary32, for system_test_binary32_adequacy --large. Same layout as")
    out("// the series of reference_values.hpp, but energy is GEO-EQ-004 from the")
    out("// decimal input grouped by integer offset (mpmath at 400 bits), and")
    out("// energy_binary32_positions is from the positions as binary32 stores them,")
    out("// evaluated in binary64 and added with math.fsum, relative error below")
    out("// 5e-16; input_factor is an upper bound, twice the largest norm over the")
    out("// spacing. See the generator for each route.")
    out("")
    out('#include "reference_values.hpp"')
    out("")
    out("#include <array>")
    out("")
    out("namespace mahoqc::test::reference {")
    out("")
    entries = []
    for molecule in large_series():
        from_input = grouped_energy(molecule, symbols)
        from_stored = large_stored_energy(molecule, symbols)
        factor = large_input_factor(molecule)
        entries.append(
            f"    SeriesMolecule{{{cpp_string(molecule.name)}, {cpp_string(molecule.element)}, "
            f"{cpp_string(molecule.unit)}, {cpp_bool(molecule.shape == 'lattice')}, {molecule.edge}, "
            f"{molecule.spacing}, {molecule.offset}, {molecule.scale},\n"
            f"                   {cpp_string(mpf_decimal(from_input, SERIES_DIGITS))},\n"
            f"                   {cpp_string(decimal_digits(from_stored, 20))},\n"
            f"                   {cpp_string(decimal_upward(factor, 6))}}},"
        )
        print(f"large series {molecule.name} done", file=sys.stderr)
    out(f"inline constexpr std::array<SeriesMolecule, {len(entries)}> large_series{{")
    lines.extend(entries)
    out("};")
    out("")
    out("} // namespace mahoqc::test::reference")
    out("")
    out("#endif")
    return "\n".join(lines) + "\n"


def main() -> None:
    if sys.argv[1:] == ["--header"]:
        sys.stdout.write(header())
    elif sys.argv[1:] == ["--large-header"]:
        sys.stdout.write(large_header())
    else:
        print(__doc__)
        raise SystemExit(2)


if __name__ == "__main__":
    main()
