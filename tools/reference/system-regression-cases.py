#!/usr/bin/env python3
"""The inputs and comparison specifications of the M1 regression cases.

Writes, for every case of docs/verification/system.md ("Regression cases"),
regressions/M000001/<case>/input.json and comparison.json. With --check, the
files are compared with what would be written and nothing is written; the exit
status is 1 when a file differs or is missing.

The tolerance of results.nuclear_repulsion_energy is the relative bound of
docs/verification/system.md, "Tolerances", for the geometry of the case, which
is in angstrom:

  e_ev = k u / (1 - k u),  k = m + 6,  m = n (n - 1) / 2,  u = 2^-p;
  e_in = eps / (1 - eps),  eps = gamma_3 max_{A<B} (|R_A| + |R_B|) / R_AB,
         gamma_3 = 3 u / (1 - 3 u);
  tolerance = e_ev + e_in + e_ev e_in = (1 + e_ev)(1 + e_in) - 1.

k = m + 9 is not needed: no geometry of the cases has a nonzero component
square below the smallest normal number of any type (checked below). Every
quantity is an exact rational (fractions.Fraction); a norm is replaced by an
upper bound and a distance by a lower bound, both from integer square roots,
so the tolerance written, rounded up to two significant digits, is an upper
bound of the formula. The electron counts are integer results, compared
exactly (docs/design/regression-harness.md, "Integer results").

Standard library only.
"""

from __future__ import annotations

import argparse
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "tools"))

from mahoqc_regression.jsontext import JsonNumber, dump_bytes  # noqa: E402

MILESTONE = ROOT / "regressions" / "M000001"
MOLECULES = ROOT / "regressions" / "molecules"

# (case, molecule, charge, multiplicity), as in docs/verification/system.md.
CASES = [
    ("system-h-doublet", "h", 0, 2),
    ("system-h-cation", "h", 1, 1),
    ("system-h2-singlet", "h2", 0, 1),
    ("system-h2-cation", "h2", 1, 2),
    ("system-water-singlet", "water", 0, 1),
    ("system-water-anion", "water", -1, 2),
    ("system-o2-triplet", "o2", 0, 3),
    ("system-benzene-singlet", "benzene", 0, 1),
    ("system-uf6-singlet", "uf6", 0, 1),
    ("system-og-singlet", "og", 0, 1),
]

# Scalar type tag: (precision p, smallest positive normal number).
TYPES = {
    "binary64": (53, Fraction(1, 2 ** 1022)),
    "binary32": (24, Fraction(1, 2 ** 126)),
    "binary128": (113, Fraction(1, 2 ** 16382)),
    # MPFR's exponent range is far wider than binary128's; the binary128 limit
    # is a stricter check.
    "mpfr-256": (256, Fraction(1, 2 ** 16382)),
}

COUNTS = ("electron_count", "alpha_electron_count", "beta_electron_count")

# Decimal digits of the square-root bounds.
ROOT_DIGITS = 40


def read_xyz(path: Path) -> list[tuple[Fraction, Fraction, Fraction]]:
    lines = path.read_text().splitlines()
    count = int(lines[0])
    positions = []
    for line in lines[2:2 + count]:
        fields = line.split()
        positions.append(tuple(Fraction(field) for field in fields[1:4]))
    return positions


def sqrt_bounds(value: Fraction) -> tuple[Fraction, Fraction]:
    """A lower and an upper bound of sqrt(value), from integer square roots."""
    scale = 10 ** ROOT_DIGITS
    scaled = value.numerator * scale * scale
    root = math.isqrt(scaled // value.denominator)
    lower = Fraction(root, scale)
    upper = Fraction(root + 1, scale)
    # scaled // denominator <= value * scale^2 < (scaled // denominator) + 1.
    assert lower * lower <= value <= upper * upper
    return lower, upper


def tolerance(positions: list[tuple[Fraction, Fraction, Fraction]], precision: int, normal: Fraction) -> Fraction:
    n = len(positions)
    u = Fraction(1, 2 ** precision)
    k = n * (n - 1) // 2 + 6
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(3):
                square = (positions[a][c] - positions[b][c]) ** 2
                if square != 0 and square < normal:
                    raise SystemExit("a component square is below the smallest normal number; k = m + 9 applies")
    e_ev = k * u / (1 - k * u)
    gamma3 = 3 * u / (1 - 3 * u)
    ratio = Fraction(0)
    for a in range(n):
        for b in range(a + 1, n):
            norm_a = sqrt_bounds(sum(x * x for x in positions[a]))[1]
            norm_b = sqrt_bounds(sum(x * x for x in positions[b]))[1]
            distance = sqrt_bounds(sum((x - y) ** 2 for x, y in zip(positions[a], positions[b])))[0]
            ratio = max(ratio, (norm_a + norm_b) / distance)
    epsilon = gamma3 * ratio
    if epsilon >= 1:
        raise SystemExit("eps >= 1: the input bounds nothing")
    e_in = epsilon / (1 - epsilon)
    return e_ev + e_in + e_ev * e_in


def round_up(value: Fraction, digits: int = 2) -> str:
    """value rounded up to `digits` significant digits, as decimal text."""
    exponent = math.floor(math.log10(value.numerator) - math.log10(value.denominator))
    # Correct a misestimate of the decimal exponent.
    while Fraction(10) ** exponent > value:
        exponent -= 1
    while Fraction(10) ** (exponent + 1) <= value:
        exponent += 1
    unit = Fraction(10) ** (exponent - digits + 1)
    mantissa = math.ceil(value / unit)
    if mantissa == 10 ** digits:
        mantissa //= 10
        exponent += 1
    text = str(mantissa)
    rounded = Fraction(mantissa) * Fraction(10) ** (exponent - digits + 1)
    assert rounded >= value
    return f"{text[0]}.{text[1:]}e{exponent}" if len(text) > 1 else f"{text}e{exponent}"


def documents(case: str, molecule: str, charge: int, multiplicity: int) -> tuple[dict, dict]:
    input_document = {
        "schema": {"name": "mahoqc-input", "version": JsonNumber("1")},
        "system": {
            "geometry": {"file": f"../../molecules/{molecule}.xyz"},
            "charge": JsonNumber(str(charge)),
            "multiplicity": JsonNumber(str(multiplicity)),
        },
        "numerics": {"scalar_type": "binary64"},
    }
    positions = read_xyz(MOLECULES / f"{molecule}.xyz")
    relative = {tag: round_up(tolerance(positions, *TYPES[tag])) for tag in TYPES}
    quantities = [{
        "path": "results.nuclear_repulsion_energy",
        "tolerance": {"kind": "floating_point", "unit": "hartree", "relative": relative},
        "justification": "The relative bound (1 + e_ev)(1 + e_in) - 1 of docs/verification/system.md, "
                         "Tolerances, for this geometry in angstrom and each scalar type, rounded up to two "
                         "digits; computed by tools/reference/system-regression-cases.py",
    }]
    for count in COUNTS:
        quantities.append({
            "path": f"results.{count}",
            "integer": {tag: "exact" for tag in TYPES},
            "justification": "An electron count is an integer and must not change "
                             "(docs/design/regression-harness.md, Integer results)",
        })
    comparison = {
        "schema": {"name": "mahoqc-comparison", "version": JsonNumber("1")},
        "program": "mahoqc-system",
        "speed": "fast",
        "quantities": quantities,
    }
    return input_document, comparison


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="compare the files instead of writing them")
    options = parser.parse_args()
    differences = 0
    for case, molecule, charge, multiplicity in CASES:
        directory = MILESTONE / case
        input_document, comparison = documents(case, molecule, charge, multiplicity)
        for name, document in (("input.json", input_document), ("comparison.json", comparison)):
            path = directory / name
            data = dump_bytes(document)
            if options.check:
                if not path.is_file() or path.read_bytes() != data:
                    print(f"differs: {path.relative_to(ROOT)}")
                    differences += 1
            else:
                directory.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)
    return 1 if differences else 0


if __name__ == "__main__":
    sys.exit(main())
