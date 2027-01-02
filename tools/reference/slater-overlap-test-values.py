#!/usr/bin/env python3
"""Reference values for the tests of Slater functions and their overlap integrals.

The values are written to modules/integrals/tests/data/slater-overlap-references.txt. They follow
docs/verification/nddo.md, "Oracles for the code".

  - Each integral is the volume integral of the product of two normalized functions of STO-EQ-001 and
    STO-EQ-002 in spherical coordinates about atom A, whose z axis points to atom B. The angle phi is
    integrated by hand (2 pi, or pi for two p_x functions). Over the other two variables a product rule of
    Gauss and Legendre on panels is used. In place of the polar angle the distance r_b to B is the inner variable,
    d(cos theta) = -r_b dr_b / (r R), since the integrand has a square root in the angle near B and none in r_b.
    The cosines are those of the triangle A, B, point. No elliptic coordinate, no finite sum of the formulation and
    no series appears.
  - The rule is applied with two numbers of nodes on shorter and longer panels; the results must agree to 1e-88,
    relative to the integral of the absolute value, or the program stops.
  - A second check is the expansion in powers of xi and eta from STO-EQ-104, with exact coefficients and the
    elementary integrals over both variables, in 400 digits, so that its cancellation does no harm. It must agree
    with the quadrature to the same limit. It is no source of a value.
  - Three cases are also integrated over the angle itself, by mpmath.quad, to 1e-15.
  - A larger grid, grid(): 85 further pairs, exponents from 0.125 to 64 and distances from 0.05 to 60 bohr. Here
    the value written is that of the expansion, with 400 and with 500 digits, which must agree to 1e-88; the
    quadrature checks each to 1e-25 with fewer nodes and digits. So both oracles are compared on 156 pairs.

The data file is line-oriented text. Lines starting with "#" are comments.

    pair <n_a> <zeta_a> <n_b> <zeta_b> <R> <ss> <sz> <zs> <zz> <xx>
        The five integrals of the local frame with 90 significant digits; "-" where a p function would have n = 1.
        Exponents in bohr^-1 and distances in bohr are exact decimals. Except for the exponent 0.1 and the
        distance 0.05 every one of them is exact in binary32.
    function <n> <l> <zeta> <x> <y> <z> <value> ...
        The 2l + 1 values of STO-EQ-001 at a point.

No value is taken from another program. Requires mpmath; without it the program exits with status 77. It runs on
eight processes, or the number given by --jobs, and takes about 40 minutes:

    python3 tools/reference/slater-overlap-test-values.py > modules/integrals/tests/data/slater-overlap-references.txt
"""

from __future__ import annotations

import multiprocessing
import sys
from fractions import Fraction
from functools import lru_cache

try:
    import mpmath
    from mpmath import mp, mpf
except ImportError:
    print("SKIP: mpmath is not available", file=sys.stderr)
    sys.exit(77)

DIGITS = 125
AGREEMENT = "1e-88"
KINDS = ("ss", "sz", "zs", "zz", "xx")


def cases() -> list[tuple[int, str, int, str, str]]:
    """(n_a, zeta_a, n_b, zeta_b, R)."""
    result = []
    exponents = ("0.75", "1.375", "2.125", "3.5", "0.9375", "5.25", "1.6875")
    distances = ("0.5", "1.25", "2.0625", "3.5", "5.75", "9.5", "14", "20")
    for a in range(1, 7):  # every pair of quantum numbers
        for b in range(1, 7):
            result.append((a, exponents[(2 * a + b) % 7], b, exponents[(a + 3 * b) % 7],
                           distances[(3 * a + 5 * b) % 8]))
    result += [
        # equal exponents
        (1, "1.25", 1, "1.25", "1.5"), (2, "1.625", 2, "1.625", "2.5"), (3, "2", 3, "2", "4"),
        (6, "1.5", 6, "1.5", "6"), (6, "2.5", 5, "2.5", "0.5"), (2, "0.5", 2, "0.5", "60"),
        # nearly equal: 1.25 + 2^-20, 1.5 - 2^-16 and 2 + 2^-10
        (1, "1.25", 1, "1.25000095367431640625", "1.5"), (2, "1.25000095367431640625", 2, "1.25", "3"),
        (6, "1.5", 6, "1.4999847412109375", "6"), (3, "2.0009765625", 4, "2", "8"),
        # very different, both ways
        (2, "8", 2, "0.5", "2"), (2, "0.5", 2, "8", "2"), (6, "12", 6, "0.75", "7"), (1, "15", 6, "0.625", "10"),
        (3, "0.375", 2, "10", "30"), (5, "0.5", 1, "24", "20"), (2, "64", 2, "1", "5"), (4, "1", 4, "256", "3"),
        # short and long distances
        (2, "1.625", 2, "2.25", "0.5"), (6, "1", 6, "1.25", "0.5"), (2, "0.25", 2, "0.5", "60"),
        (6, "0.5", 6, "0.75", "60"), (4, "0.75", 3, "0.5", "40"), (2, "0.0625", 3, "0.125", "60"),
        # the sign of zz changes near here
        (2, "1", 2, "1", "3.125"), (3, "1.5", 2, "1.25", "3"),
        # factors that leave the range of binary32: p = 110 and q = 0; p = 63 and |q| = 57
        (6, "2", 6, "2", "55"), (1, "2", 1, "0.1", "60"), (2, "0.1", 2, "2", "60"),
        # beyond the cutoff of binary32 and binary64, for the sum and the bound
        (1, "3", 1, "3", "40"), (2, "2.5", 3, "3", "60"),
        # very short
        (1, "1.25", 1, "1.25", "0.05"), (2, "1.625", 2, "2.25", "0.05"), (6, "1", 6, "1.25", "0.05"),
        (3, "0.5", 5, "8", "0.05"),
    ]
    return result


def grid() -> list[tuple[int, str, int, str, str]]:
    """85 pairs by a fixed sequence of numbers, each chosen from a list."""
    exponents = ("0.125", "0.3125", "0.5", "0.875", "1.0625", "1.5", "1.5625", "2", "2.4375", "3.75", "5.5", "8.25", "13", "24", "64")
    distances = ("0.05", "0.125", "0.375", "0.75", "1.5", "2", "2.75", "3.625", "5", "7.5", "11", "16", "24", "37.5", "60")
    state = 20270102

    def draw(count: int) -> int:
        nonlocal state
        state = (1103515245 * state + 12345) % 2 ** 31
        return (state >> 8) % count

    result = []
    while len(result) < 85:
        case = (1 + draw(6), exponents[draw(15)], 1 + draw(6), exponents[draw(15)], distances[draw(15)])
        zeta_a, zeta_b, distance = float(case[1]), float(case[3]), float(case[4])
        # far beyond every cutoff nothing is learned, and long series take the time of the C++ test
        if case not in result and min(zeta_a, zeta_b) * distance < 100 and abs(zeta_a - zeta_b) * distance < 400:
            result.append(case)
    return result


@lru_cache(maxsize=None)
def nodes(count: int):
    """Nodes and weights of Gauss and Legendre on [-1, 1]."""
    points = []
    for index in range(count):
        x = mpmath.cos(mpmath.pi * (index + mpf(3) / 4) / (count + mpf(1) / 2))
        for _ in range(20):
            previous, value = mpf(1), x
            for k in range(2, count + 1):
                previous, value = value, ((2 * k - 1) * x * value - (k - 1) * previous) / k
            slope = count * (x * value - previous) / (x * x - 1)
            step = value / slope
            x -= step
            if abs(step) < mpf(10) ** (-DIGITS + 5):
                break
        points.append((x, 2 / ((1 - x * x) * slope * slope)))
    return points


def panels(low, high, width, count):
    """The points and weights of the composite rule."""
    if high <= low:
        return
    number = int(mpmath.ceil((high - low) / width))
    half = (high - low) / (2 * number)
    for panel in range(number):
        center = low + (2 * panel + 1) * half
        for x, weight in nodes(count):
            yield center + half * x, half * weight


def normalization(n, zeta):
    return (2 * zeta) ** n * mpmath.sqrt(2 * zeta) / mpmath.sqrt(mpmath.factorial(2 * n))


def quadrature(n_a, zeta_a, n_b, zeta_b, distance, count, scale, reach=320):
    """The five integrals and the integrals of their absolute values, without the part below exp(-reach)."""
    total = zeta_a + zeta_b
    sums = [mpf(0)] * 5
    sizes = [mpf(0)] * 5
    # exp(-320) is 1e-139; the polynomials add at most some 1e30.
    outer = list(panels(mpf(0), distance, scale / total, count))
    outer += list(panels(distance, distance + reach / total, scale / total, count))
    square = distance * distance
    for r, weight in outer:
        low, high = abs(distance - r), distance + r
        high = min(high, low + reach / zeta_b)
        inner = [mpf(0)] * 5
        inner_sizes = [mpf(0)] * 5
        for r_b, weight_b in panels(low, high, scale / zeta_b, count):
            z = (r * r + square - r_b * r_b) / (2 * distance)
            cosine_a = z / r
            cosine_b = (z - distance) / r_b
            across = (r * r - z * z) / (r * r_b)
            value = weight_b * r_b ** n_b * mpmath.exp(-zeta_b * r_b)
            for kind, angular in enumerate((mpf(1), cosine_b, cosine_a, cosine_a * cosine_b, across)):
                inner[kind] += value * angular
                inner_sizes[kind] += value * abs(angular)
        value = weight * r ** n_a * mpmath.exp(-zeta_a * r) / distance
        for kind in range(5):
            sums[kind] += value * inner[kind]
            sizes[kind] += value * inner_sizes[kind]
    root = mpmath.sqrt(3)
    norm = normalization(n_a, zeta_a) * normalization(n_b, zeta_b)
    factors = [mpf(1) / 2, root / 2, root / 2, mpf(3) / 2, mpf(3) / 4]
    return ([norm * f * s for f, s in zip(factors, sums)], [norm * f * s for f, s in zip(factors, sizes)])


def expansion(kind, n_a, zeta_a, n_b, zeta_b, distance, digits=400):
    """STO-EQ-104 by powers of xi and eta."""
    with mp.workdps(digits):
        p = distance * (zeta_a + zeta_b) / 2
        q = distance * (zeta_a - zeta_b) / 2

        def times(a, b):
            result = {}
            for (i, j), x in a.items():
                for (k, m), y in b.items():
                    result[i + k, j + m] = result.get((i + k, j + m), 0) + x * y
            return result

        plus, minus = {(1, 0): 1, (0, 1): 1}, {(1, 0): 1, (0, 1): -1}
        on_a, on_b = {(0, 0): 1, (1, 1): 1}, {(1, 1): 1, (0, 0): -1}
        polynomial, left, right, factor = {
            "ss": ({(0, 0): 1}, n_a, n_b, mpf(1) / 2),
            "sz": (on_b, n_a, n_b - 1, mpmath.sqrt(3) / 2),
            "zs": (on_a, n_a - 1, n_b, mpmath.sqrt(3) / 2),
            "zz": (times(on_a, on_b), n_a - 1, n_b - 1, mpf(3) / 2),
            "xx": (times({(2, 0): 1, (0, 0): -1}, {(0, 0): 1, (0, 2): -1}), n_a - 1, n_b - 1, mpf(3) / 4),
        }[kind]
        for _ in range(left):
            polynomial = times(polynomial, plus)
        for _ in range(right):
            polynomial = times(polynomial, minus)
        degree = max(max(key) for key in polynomial)
        # Both lists by parts, from the lowest power.
        over_xi = [mpmath.exp(-p) / p]
        for m in range(1, degree + 1):
            over_xi.append((mpmath.exp(-p) + m * over_xi[-1]) / p)
        if q == 0:
            over_eta = [mpf(1 + (-1) ** m) / (m + 1) for m in range(degree + 1)]
        else:
            over_eta = [(mpmath.exp(q) - mpmath.exp(-q)) / q]
            for m in range(1, degree + 1):
                over_eta.append(((-1) ** m * mpmath.exp(q) - mpmath.exp(-q) + m * over_eta[-1]) / q)
        value = sum(c * over_xi[i] * over_eta[j] for (i, j), c in polynomial.items())
        return (factor * value * normalization(n_a, zeta_a) * normalization(n_b, zeta_b) *
                (distance / 2) ** (n_a + n_b + 1))


def number(text: str):
    value = Fraction(text)
    return mpf(value.numerator) / value.denominator


def run(case) -> str:
    mp.dps = DIGITS
    n_a, text_a, n_b, text_b, text_r = case
    with mp.workdps(400):
        zeta_a, zeta_b, distance = number(text_a), number(text_b), number(text_r)
    values, sizes = quadrature(n_a, zeta_a, n_b, zeta_b, distance, 90, mpf(24))
    again, _ = quadrature(n_a, zeta_a, n_b, zeta_b, distance, 78, mpf(15))
    fields = []
    for kind, value, size, other in zip(KINDS, values, sizes, again):
        if (kind in ("zs", "zz", "xx") and n_a < 2) or (kind in ("sz", "zz", "xx") and n_b < 2):
            fields.append("-")
            continue
        for name, second in (("quadrature", other),
                             ("expansion", expansion(kind, n_a, zeta_a, n_b, zeta_b, distance))):
            if not abs(second - value) <= mpf(AGREEMENT) * size:
                raise SystemExit(f"{case} {kind}: {name} differs by {mpmath.nstr((second - value) / size, 3)}")
        fields.append(mpmath.nstr(value, 90, min_fixed=0, max_fixed=0))
    return f"pair {n_a} {text_a} {n_b} {text_b} {text_r} {' '.join(fields)}"


def run_grid(case) -> str:
    n_a, text_a, n_b, text_b, text_r = case
    with mp.workdps(500):
        zeta_a, zeta_b, distance = number(text_a), number(text_b), number(text_r)
    mp.dps = 45
    values, sizes = quadrature(n_a, zeta_a, n_b, zeta_b, distance, 34, mpf(12), 120)
    mp.dps = DIGITS
    fields = []
    for kind, value, size in zip(KINDS, values, sizes):
        if (kind in ("zs", "zz", "xx") and n_a < 2) or (kind in ("sz", "zz", "xx") and n_b < 2):
            fields.append("-")
            continue
        first, second = (expansion(kind, n_a, zeta_a, n_b, zeta_b, distance, digits) for digits in (400, 500))
        for name, other, limit in (("quadrature", value, "1e-25"), ("longer expansion", second, AGREEMENT)):
            if not abs(other - first) <= mpf(limit) * size:
                raise SystemExit(f"{case} {kind}: {name} differs by {mpmath.nstr((other - first) / size, 3)}")
        fields.append(mpmath.nstr(first, 90, min_fixed=0, max_fixed=0))
    return f"pair {n_a} {text_a} {n_b} {text_b} {text_r} {' '.join(fields)}"


def plain_angle() -> None:
    """ss and zz over r and the cosine itself, with mpmath.quad."""
    mp.dps = 30
    for n_a, text_a, n_b, text_b, text_r in ((1, "1.25", 1, "1.25", "1.5"), (2, "1.625", 2, "2.25", "0.5"),
                                             (3, "1.5", 2, "1.25", "3")):
        zeta_a, zeta_b, distance = mpf(text_a), mpf(text_b), mpf(text_r)

        def integrand(r, c, p_functions):
            r_b = mpmath.sqrt(r * r + distance * distance - 2 * r * distance * c)
            if r_b == 0:
                return mpf(0)
            angular = mpf(3) / 2 * c * (r * c - distance) / r_b if p_functions else mpf(1) / 2
            return r ** (n_a + 1) * r_b ** (n_b - 1) * mpmath.exp(-zeta_a * r - zeta_b * r_b) * angular

        norm = normalization(n_a, zeta_a) * normalization(n_b, zeta_b)
        for index, p_functions in ((0, False), (3, True)):
            if p_functions and min(n_a, n_b) < 2:
                continue
            value = norm * mpmath.quad(lambda r, c, f=p_functions: integrand(r, c, f),
                                       [0, distance, 2 * distance + 2, 12, 45], [-1, 0, 1])
            reference = quadrature(n_a, zeta_a, n_b, zeta_b, distance, 30, mpf(8))[0][index]
            if abs(value - reference) > mpf("1e-15"):
                raise SystemExit(f"plain angle: {mpmath.nstr(value - reference, 3)}")


def functions() -> list[str]:
    mp.dps = DIGITS
    lines = []
    for n, l, zeta, point in ((1, 0, "1.25", ("0", "0", "0")), (1, 0, "1.25", ("0.5", "-0.25", "1")),
                              (2, 1, "1.625", ("0.5", "-0.25", "1")), (3, 0, "2", ("-1.5", "2", "0.75")),
                              (6, 1, "3.5", ("2", "0.125", "-3")), (6, 0, "0.5", ("8", "-9", "12")),
                              (4, 1, "1", ("0", "0", "0"))):
        x = [number(t) for t in point]
        r = mpmath.sqrt(sum(c * c for c in x))
        radial = normalization(n, number(zeta)) * r ** (n - 1) * mpmath.exp(-number(zeta) * r)
        harmonics = [mpf(1)] if l == 0 else [mpmath.sqrt(3) * (c / r if r else mpf(0)) for c in x]
        values = [radial * h / mpmath.sqrt(4 * mpmath.pi) for h in harmonics]
        lines.append(f"function {n} {l} {zeta} {' '.join(point)} " +
                     " ".join(mpmath.nstr(v, 90, min_fixed=0, max_fixed=0) for v in values))
    return lines


def main(arguments: list[str]) -> int:
    jobs = int(arguments[arguments.index("--jobs") + 1]) if "--jobs" in arguments else 8
    plain_angle()
    print("# Generated by tools/reference/slater-overlap-test-values.py; do not edit.")
    print("# pair n_a zeta_a n_b zeta_b R ss sz zs zz xx; function n l zeta x y z values")
    with multiprocessing.Pool(jobs) as pool:
        for line in pool.imap(run, cases(), chunksize=1):
            print(line, flush=True)
        for line in pool.imap(run_grid, grid(), chunksize=1):
            print(line, flush=True)
    print("\n".join(functions()))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
