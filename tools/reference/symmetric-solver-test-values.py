#!/usr/bin/env python3
"""Exact steps of the linear solver for symmetric systems, milestone M10, part B.

docs/verification/mp2-gradients.md, "Tests of the solver". For A z = y and the preconditioner
M, step k is the vector z_k of the span of (M^-1 A)^j M^-1 y, j < k, for which
(y - A z)^T M^-1 (y - A z) is smallest. It is found here in fractions from this definition:
the images of the vectors are made orthogonal to all earlier ones. Neither the recursion of
three terms nor a rotation of the program is used.

Systems: those of tools/symbolic/verify_minimum_residuals.py, which this program imports;
larger ones with a chosen spectrum, A = Q diag Q^T with Q a product of reflections whose
elements are multiples of 1/2; and two whose Lanczos vectors are known (chains()). Their
elements are exact in every scalar type. A start z_0 that is not zero is replaced by the
right-hand side y - A z_0 and the steps z_k - z_0. The steps are
compared with the normal equations of the imported program, the first four for the systems with
a chosen spectrum and all steps for the others.

Usage:
  symmetric-solver-test-values.py > modules/linalg/tests/data/symmetric-solver.txt   regenerate
  symmetric-solver-test-values.py --check FILE   compare with FILE; exit status 1 if it differs
Standard library only.

Fixture format: words separated by white space, `#` starts a comment line.
  system NAME ORDER KIND STEPS CONDITION_A CONDITION_M
      KIND is regular, singular (and solvable) or unsolvable. STEPS is the number of steps to
      the end of the space, that of a step which is left out not included. The condition numbers
      are those of the 2-norm with 12 digits; that of a matrix that is not regular is 0.
  a X ...    the lower triangle of A, row by row
  m X ...    that of M^-1; the line is absent for M = 1
  y X ...
  z K X ...  step K, for a regular system only
Numbers are decimal: exact if that takes at most 80 significant digits, otherwise rounded to
nearest with 80 or 81, before zeros at the end are left out.
"""

import argparse
import math
import random
import sys
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "symbolic"))
sys.dont_write_bytecode = True
import verify_minimum_residuals as model  # noqa: E402

DIGITS = 80


def decimal(x):
    """A fraction rounded to nearest; exact if it has at most DIGITS significant digits.

    The difference of the lengths is the number of digits in front of the point or one more, so
    that DIGITS or DIGITS + 1 digits are kept."""
    if not x:
        return "0"
    sign, x, shift = "-" if x < 0 else "", abs(x), 0
    size = len(str(x.numerator)) - len(str(x.denominator))
    shift = DIGITS - size
    digits = str(round(x * F(10) ** shift))
    kept = digits.rstrip("0")
    shift -= len(digits) - len(kept)
    if 0 <= -shift < 6:
        return sign + kept + "0" * -shift
    if 0 < shift < len(kept):
        return f"{sign}{kept[:-shift]}.{kept[-shift:]}"
    if 0 < shift < len(kept) + 6:
        return f"{sign}0.{kept.rjust(shift, '0')}"
    return f"{sign}{kept}e{-shift}"


def product(m, v):
    return [sum((p * q for p, q in zip(row, v) if p and q), F(0)) for row in m]


def inner(u, v):
    return sum((p * q for p, q in zip(u, v)), F(0))


def steps(a, inverse, y):
    """All z_k until the images span no more, and the last residual."""
    z, r, vector = [F(0)] * len(y), list(y), product(inverse, y)
    done, out = [], []
    while any(r):
        image = product(a, vector)
        for old, old_image, old_dual, size in done:
            c = inner(image, old_dual) / size
            vector = [p - c * q for p, q in zip(vector, old)]
            image = [p - c * q for p, q in zip(image, old_image)]
        if not any(image):
            break
        dual = product(inverse, image)
        size = inner(image, dual)
        done.append((vector, image, dual, size))
        c = inner(r, dual) / size
        z = [p + c * q for p, q in zip(z, vector)]
        r = [p - c * q for p, q in zip(r, image)]
        out.append(z)
        vector = dual  # M^-1 A times the last direction extends the space by one
    return out, r


def eigenvalues(m):
    """Of a small symmetric matrix, in floating point: rotations until nothing is left."""
    a, n = [[float(x) for x in row] for row in m], len(m)
    for _ in range(60):
        for i in range(n):
            for j in range(i):
                if a[i][j]:
                    t = (a[i][i] - a[j][j]) / (2 * a[i][j])
                    t = math.copysign(1, t) / (abs(t) + math.sqrt(t * t + 1))
                    c = 1 / math.sqrt(t * t + 1)
                    s = t * c
                    for k in range(n):
                        a[k][i], a[k][j] = c * a[k][i] + s * a[k][j], c * a[k][j] - s * a[k][i]
                    for k in range(n):
                        a[i][k], a[j][k] = c * a[i][k] + s * a[j][k], c * a[j][k] - s * a[i][k]
    return [a[i][i] for i in range(n)]


def condition(values):
    sizes = [abs(x) for x in values]
    return float(max(sizes) / min(sizes))


def turned(values, layers):
    """Q diag(values) Q^T. A layer is a list of (four indices, signs): 1 - v v^T / 2."""
    n = len(values)
    a = [[F(values[i]) if i == j else F(0) for j in range(n)] for i in range(n)]
    for layer in layers:
        for _ in range(2):  # from the left; transposed; from the left again
            for places, signs in layer:
                for j in range(n):
                    c = sum(s * a[i][j] for i, s in zip(places, signs)) / 2
                    for i, s in zip(places, signs):
                        a[i][j] -= s * c
            a = model.transposed(a)
    return a


def layers(rng, n, count=3):
    out = []
    for _ in range(count):
        order = list(range(n))
        rng.shuffle(order)
        out.append([(order[i:i + 4], [rng.choice((-1, 1)) for _ in range(4)]) for i in range(0, n - 3, 4)])
    return out


def chosen():
    """(name, A, M^-1 or None, y, spectra of A and M^-1)"""
    rng = random.Random(20261227)

    def make(name, values, weights=None, together=False):
        n = len(values)
        q = layers(rng, n)
        a = turned(values, q)
        inverse = None
        if weights:
            inverse = turned(weights, q if together else layers(rng, n))
        y = [F(rng.randint(-4, 4)) for _ in range(n)]
        if 0 in values:
            y = product(a, y)
        return name, a, inverse, y, values, weights

    yield make("positive-10", list(range(1, 11)))
    yield make("indefinite-10", [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5])
    yield make("indefinite-20", [2 * i + 1 for i in range(-10, 10)])
    halves = [F(1, 2), F(1), F(2)]
    yield make("positive-24-weighted", list(range(1, 25)), [halves[i % 3] for i in range(24)])
    yield make("indefinite-24-weighted", [i - 12 if i < 12 else i - 11 for i in range(24)],
               [halves[i % 3] for i in range(24)])
    yield make("positive-60", [1 + i % 12 for i in range(60)])
    # M^-1 A has the eigenvalues of A times those of M^-1: -8, -4, -2, -1, 1, 2, 4, 8.
    yield make("indefinite-60-weighted", [(-1) ** i * 2 ** (i // 2 % 3) for i in range(60)],
               [halves[i // 6 % 3] for i in range(60)], together=True)
    yield make("singular-30", [i % 10 - 4 for i in range(30)])
    yield make("singular-60-weighted", [i % 6 - 2 for i in range(60)],
               [halves[i % 3] for i in range(60)], together=True)


def chains():
    """(name, A, M^-1 or None, y, eigenvalues of M): systems with known Lanczos vectors.

    T has a_k = 1/8, -1/8, 1/8, ... on and 1 beside its diagonal, D is diagonal with powers of
    two, A = D^-1 T D^-1, M^-1 = D^2 and y = D^-1 e_1. With q_k = d_k e_k and p_k = e_k / d_k:
    M^-1 p_k = q_k, q_j^T p_k = 1 for j = k and otherwise 0, and A q_k = p_{k-1} + a_k p_k + p_{k+1}.
    These are therefore the Lanczos vectors, alpha_k = a_k and every beta_k = 1. A program finds
    them without rounding, as only one element of a remainder is not zero.
    For D = 1: T = S + P with S the diagonal and P the ones beside it; S P + P S = 0, because P
    joins neighbours only, whose a_k have opposite signs. So T^2 = 1/64 + P^2, and the squares of
    the eigenvalues are 1/64 + 4 cos^2(j pi / 25)."""
    n, a = 24, F(1, 8)
    t = [[(-1) ** i * a if i == j else F(int(abs(i - j) == 1)) for j in range(n)] for i in range(n)]
    squares = [a ** 2 + 4 * math.cos(math.pi * j / (n + 1)) ** 2 for j in range(1, n // 2 + 1)]
    if not math.isclose(condition(eigenvalues(t)) ** 2, max(squares) / min(squares), rel_tol=1e-12):
        raise SystemExit("exact-vectors-24: the eigenvalues are not those of the derivation")
    for name, d in (("exact-vectors-24", [F(1)] * n),
                    ("exact-vectors-24-weighted", [(F(1, 2), F(1), F(2))[i % 3] for i in range(n)])):
        scaled = [[t[i][j] / d[i] / d[j] for j in range(n)] for i in range(n)]
        inverse = [[d[i] ** 2 if i == j else F(0) for j in range(n)] for i in range(n)]
        p = [[1 / d[k] if i == k else F(0) for i in range(n)] for k in range(n)]
        for k in range(n):
            q = product(inverse, p[k])
            wanted = [(p[k - 1][i] if k else 0) + t[k][k] * p[k][i] + (p[k + 1][i] if k + 1 < n else 0)
                      for i in range(n)]
            if product(scaled, q) != wanted or [inner(q, x) for x in p] != model.unit(n)[k]:
                raise SystemExit(f"{name}: a Lanczos vector is not that of the derivation")
        trivial = d == [F(1)] * n
        yield name, scaled, None if trivial else inverse, p[0], [1 / x ** 2 for x in d]


def lines():
    yield "# Exact steps of minimum residuals, written by tools/reference/symmetric-solver-test-values.py."
    yield "# The format is described there. Do not edit."
    triangle = lambda m: " ".join(decimal(x) for i, row in enumerate(m) for x in row[:i + 1])
    systems = []
    for name, a, m, y, start, solvable in model.systems():
        inverse = None if m == model.unit(len(y)) else model.inverted(m)
        shifted = [p - q for p, q in zip(y, product(a, start))]
        name = name.replace(",", "").replace(" = ", "-").replace(" ", "-")
        systems.append((name, a, inverse, shifted, None, eigenvalues(m), solvable))
    for name, a, inverse, y, values, weights in chosen():
        systems.append((name, a, inverse, y, values, weights or [1], True))
    for name, a, inverse, y, weights in chains():
        systems.append((name, a, inverse, y, None, weights, True))
    for name, a, inverse, y, values, weights, solvable in systems:
        n = len(y)
        full = inverse or model.unit(n)
        found, left = steps(a, full, y)
        for k in range(1, len(found) + 1 if values is None else 5):
            if model.least_squares(a, full, y, [F(0)] * n, k)[0] != found[k - 1]:
                raise SystemExit(f"{name}: step {k} is not that of the normal equations")
        if any(left) == solvable:
            raise SystemExit(f"{name}: solvable or not is wrong")
        try:
            model.solve(a, y)
            regular = values is None or 0 not in values
        except (ArithmeticError, StopIteration):
            regular = False
        kind = "regular" if regular else "singular" if solvable else "unsolvable"
        size = condition(values or eigenvalues(a)) if regular else 0.0
        yield f"system {name} {n} {kind} {len(found)} {size:.12g} {condition(weights):.12g}"
        yield f"a {triangle(a)}"
        if inverse:
            yield f"m {triangle(inverse)}"
        yield "y " + " ".join(map(decimal, y))
        if regular:
            for k, z in enumerate(found, 1):
                yield f"z {k} " + " ".join(map(decimal, z))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", metavar="FILE", type=Path)
    options = parser.parse_args()
    text = "\n".join(lines()) + "\n"
    if options.check is None:
        sys.stdout.write(text)
    elif options.check.read_text(encoding="utf-8") != text:
        print(f"{options.check} differs from the values of this program", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
