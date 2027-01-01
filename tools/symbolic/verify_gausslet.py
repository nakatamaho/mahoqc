#!/usr/bin/env python3
"""G0 A: TWV-EQ-101 -> TWV-EQ-001, TWV-EQ-002 and TWV-EQ-103.

See docs/derivations/gausslet/gausslet.md. Real rotations, integer lattice,
finite depths, left-positive difference. Exact polynomial checks through
N=2; bounded numerical comparisons are not symbolic proofs. Only the latter
consume test-program output. No angle solutions are required.
"""

import argparse
from fractions import Fraction as F
from itertools import product
from math import isqrt
import subprocess


def check(condition, *context):
    if not condition:
        raise AssertionError(context)


class Radical:
    """a + b sqrt(2); whole rows share a positive integer denominator."""

    __slots__ = ('a', 'b')

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    def __add__(self, other):
        return Radical(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        return Radical(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        if isinstance(other, int):
            return Radical(self.a * other, self.b * other)
        return Radical(self.a * other.a + 2 * self.b * other.b,
                       self.a * other.b + self.b * other.a)

    def __eq__(self, other):
        return self.a == other.a and self.b == other.b


ROOT = Radical(0, 1)
ZERO = Radical(0)
# Residues of the three input columns in scaling, sum, difference order.
RESIDUES = (0, 2, 1)


def ring(rotations, dense):
    """Pull output functionals back through the circuit, last layer first.

    Each rotation is (cos numerator, sin numerator, denominator). For a
    numerical slice, three rows determine the rest by cell translation.
    """
    length = 12 * len(rotations) + 3
    rows = []
    for site in range(length if dense else 3):
        row = [ZERO] * length
        row[site] = Radical(1)
        scale = 1
        for layer in reversed(range(len(rotations))):
            c, s, d = rotations[layer]
            for j in range(0, length, 3):
                left, center, right = row[j - 1:j + 2] if j else (row[-1], row[0], row[1])
                even, odd = left + right, left - right
                rotated = even * c - ROOT * center * s
                row[j - 1] = rotated + odd * d
                row[j] = ROOT * even * s + center * (2 * c)
                row[j + 1] = rotated - odd * d
            scale *= 2 * d
            if layer:
                row[1::3], row[2::3] = row[2::3], row[1::3]
        for j in range(0, length, 3):
            left, right = row[j + 1:j + 3]
            row[j] = row[j] * 2
            row[j + 1] = ROOT * (left - right)
            row[j + 2] = ROOT * (left + right)
        rows.append(row)
    return rows, scale * 2


def gram(rows, scale):
    for i, left in enumerate(rows):
        for j, right in enumerate(rows):
            dot = sum((a * b for a, b in zip(left, right)), ZERO)
            check(dot == Radical(scale**2 if i == j else 0), 'exact ring product', i, j)


def circle(v):
    return 1 - v*v, 2*v, 1 + v*v


def exact():
    # Clearing (1+v_k^2)^2 per variable leaves degree <= 4 in each
    # variable, even for a Gram product. Five distinct samples in EACH
    # variable prove the identities; the missing circle point follows by
    # continuity. Do not specialize to identical rotations.
    for depth in (1, 2):
        for rotations in product(map(circle, (-2, -1, 0, 1, 3)), repeat=depth):
            rows, scale = ring(rotations, True)
            gram(rows, scale)
            gram(list(zip(*rows)), scale)
            half = len(rows) // 2
            sites = range(-half, half + 1)
            for h, residue in enumerate(RESIDUES):
                for n in sites:
                    tap = rows[n][residue]
                    reflected = (3 if h else 0) - n
                    check(tap == rows[reflected % len(rows)][residue] * (-1 if h == 2 else 1),
                          'exact parity', h, n)
                    if not 2 - 3*depth <= n <= 3*depth + (1 if h else -2):
                        check(tap == ZERO, 'exact support', h, n)
            if depth == 1:
                c, s, d = rotations[0]
                check(rows[0][0] * d == Radical(c * scale), 'center sign')
                check(rows[-1][0] * (2*d) == ROOT * (s * scale), 'outer sign')
                check(rows[1][1] * (4*d) == ROOT * ((d+c) * scale), 'edge phase')
                continue
            # TWV-EQ-103: retain the start-cell mass term before imposing DC=0.
            (a, b, d), (c, s, e) = rotations
            mass = sum((rows[n][2] for n in sites), ZERO)
            alt = sum((rows[n][0] * (-1 if n % 2 else 1) for n in sites), ZERO)
            twice = sum((rows[n][1] * (2*n - 3) for n in sites), ZERO)
            check(mass * (d*e) == (ROOT * (a*c-b*s) - Radical(a*s+b*c)) * scale,
                  'constant detail')
            check(alt * (d*e) == (Radical(a*c+b*s) - ROOT * (a*s-b*c)) * scale,
                  'alternating scaling')
            check((twice + mass * 3) * e == (ROOT * (3*c-e) - Radical(3*s)) * (2*scale),
                  'linear detail on zero-mass branch')
    print('Exact two-sided ring, parity, support and depth-two identities passed')


def series(x, sine, unit):
    """Integer fixed-point Taylor sum, with absolute error in last places."""
    check(abs(x) <= 2, 'Taylor domain')
    # Round each exact term down separately. After degree two the absolute
    # terms decrease. The first omitted term then bounds the entire tail.
    a, b = x.numerator, x.denominator
    num, den, degree = (a, b, 1) if sine else (1, 1, 0)
    total = count = 0
    while degree <= 2 or abs(num) * unit >= den:
        total += (num * unit) // den
        count += 1
        num *= -a*a
        den *= b*b*(degree+1)*(degree+2)
        degree += 2
    return total, count + 1


def half_pi(unit):
    # Machin's identity, alternating arctangent series. Bound rounding and tail.
    total = error = 0
    for factor, base in ((8, 5), (-2, 239)):
        power, odd = base, 1
        while power * odd <= unit:
            total += factor * (unit // (power * odd))
            error += abs(factor)
            power *= base**2
            odd += 2
            factor = -factor
        error += abs(factor)
    return F(total, unit), F(error, unit)


def reference(depth, mode, bits):
    unit = 1 << bits
    root = isqrt(2 * unit**2)
    angles, rotations = [], []
    error = F(0)
    for k in range(1, depth + 1):
        if mode == 'right':
            angles.append(half_pi(unit))
            rotations.append((0, 1, 1))
        else:
            x = F(0) if mode == 'zero' else F((-1)**k * k, 7)
            angles.append((x, F(0)))
            c, dc = series(x, False, unit)
            s, ds = series(x, True, unit)
            rotations.append((c, s, unit))
            # Operator norm defect <= |dc|+|ds| in the even plane.
            delta = F(dc + ds, unit)
            error += delta * (1 + error)
    rows, scale = ring(rotations, False)
    length = len(rows[0])
    columns = []
    radius = error
    for h, residue in enumerate(RESIDUES):
        result = {}
        for n in range(-length//2 + 1, length//2 + 1):
            cell, site = divmod(n, 3)
            tap = rows[site][(residue - 3*cell) % length]
            if not 2 - 3*depth <= n <= 3*depth + (1 if h else -2):
                check(tap == ZERO, 'ring outside envelope', h, n)
            else:
                result[n] = F(tap.a * unit + tap.b * root, scale * unit)
                radius = max(radius, error + F(abs(tap.b), scale * unit))
        columns.append(result)
    return angles, columns, radius


def dyadic(token):
    digits, exponent = token.split('p')
    return int(digits, 2) * F(2)**int(exponent)


def compare(p, depth, mode, data, columns, bits, maxima):
    u = F(1, 2**p)
    unit = 1 << bits
    angles, expected, radius = reference(depth, mode, bits)
    check(radius < 64*u, 'reference budget', bits)

    def record(label, error, where, uncertainty=0):
        check(error <= 128*u + uncertainty, label, p, depth, mode, where, float(error/u), 'u')
        if error/u > maxima.get(label, (-1,))[0]:
            maxima[label] = error/u, (depth, mode, where)

    check(len(data) == 1 + 3*depth, 'angle count')
    record('sqrt', abs(data[0] - F(isqrt(2*unit**2), unit)) + F(1, unit), 2)
    for k, (target, uncertainty) in enumerate(angles):
        angle, cosine, sine = data[3*k+1:3*k+4]
        record('angle', abs(angle - target) + uncertainty, k)
        for name, value in (('sin', sine), ('cos', cosine)):
            center, bound = series(angle, name == 'sin', unit)
            record(name, abs(value - F(center, unit)) + F(bound, unit), k)
    for h, column in enumerate(columns):
        check(column.keys() == expected[h].keys(), 'translated support endpoints', h)
        for n, tap in column.items():
            record('ordered signed impulse', abs(tap - expected[h][n]), (h, n), radius)
            partner = column[(3 if h else 0) - n]
            record('reflection', abs(tap - (-partner if h == 2 else partner)), (h, n))
        for g, other in enumerate(columns):
            # Inclusive first disjoint shifts on both sides, including asymmetric pairs.
            first = (min(column) - max(other) - 1) // 3
            last = (max(column) - min(other)) // 3 + 1
            for j in range(first, last + 1):
                dot = sum(tap * other.get(n - 3*j, 0) for n, tap in column.items())
                record('stride', abs(dot - int(h == g and j == 0)), (h, g, j))
    record('reference radius', radius, bits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('program')
    parser.add_argument('--precisions', type=int, nargs='+', required=True)
    parser.add_argument('--long', action='store_true')
    args = parser.parse_args()
    exact()
    command = [args.program, '--long' if args.long else '--dump']
    raw = subprocess.check_output(command, text=True)
    check(raw == subprocess.check_output(command, text=True), 'fresh-process reproducibility')
    lines = iter(raw.splitlines())
    results, cases = {}, set()
    for line in lines:
        precision, count, mode, *values = line.split()
        p, depth = int(precision), int(count)
        key = (p, depth, mode)
        check(key not in cases, 'duplicate probe case', key)
        cases.add(key)
        columns = []
        for _ in RESIDUES:
            origin, *taps = next(lines).split()
            columns.append(dict(enumerate(map(dyadic, taps), int(origin))))
        start = max(512, 2*p + 64)
        for bits in (start, 2*start):
            compare(p, depth, mode, list(map(dyadic, values)), columns, bits, results.setdefault(p, {}))
    check({24, 53} <= set(args.precisions), 'missing native types in configuration')
    depths = (1, 2, 4, 10) if args.long else (2,)
    modes = ('zero', 'right', 'general') if args.long else ('general',)
    expected = set(product(args.precisions, depths, modes))
    check(cases == expected, 'rotation grid mismatch', 'missing', expected - cases,
          'unexpected', cases - expected)
    for p, maxima in results.items():
        for name, (error, where) in maxima.items():
            print(f'p={p} {name}: {float(error):.8g} u at {where}')


if __name__ == '__main__':
    main()
