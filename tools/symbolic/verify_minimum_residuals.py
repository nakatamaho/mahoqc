#!/usr/bin/env python3
"""Verification of docs/derivations/linalg/minimum-residuals.md, MNR-TR-001 to MNR-TR-006.

Exact arithmetic, no rounding. For rational A, M and y every number of the recursion is
a rational times ONE square root of a rational: the roots come from the norms beta and
gamma only, and in every sum all terms have the same root. The class Root keeps such
numbers and refuses a sum of different roots. Kinds of evidence:

  finite   exact, for the systems run only. Not a proof for every size; the
           derivation is the general argument.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

The reference is the least-squares problem itself: a basis of the Krylov space without
any recursion, and its normal equations solved by elimination.

Transformations (source -> target; assumptions MNR-AS-001, MNR-AS-002):
MNR-TR-001  MNR-EQ-101, 102 -> MNR-EQ-001: Lanczos vectors with a preconditioner and no root of M;
            the recorded coefficients with their signs.
MNR-TR-002  MNR-EQ-103, 104 -> MNR-EQ-002, 003: every approximation and its norm are those of
            the least-squares problem.
MNR-TR-003  MNR-EQ-105 -> MNR-EQ-004: residual vector without a product; its orthogonality, which
            holds with M^-1 between the vectors.
MNR-TR-004  end of the Krylov space: solved, or not solvable with the last step left out.
MNR-TR-005  MNR-EQ-106: solution of least M-norm for a singular matrix.
MNR-TR-006  MNR-EQ-107 -> MNR-EQ-005: signs of the Ritz values, an eigenvalue near the first one.

Not here, because it is a matter of rounding: cutoffs, gates, scaled norms, the control
table. They are tested with the program (docs/verification/mp2-gradients.md).

Usage: verify_minimum_residuals.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import sys
from fractions import Fraction as F
from math import isqrt

from verify_rohf_mp2 import solve, times, transposed, unit

FAILURES = []


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


def rational_root(x):
    """The root of a rational if it is rational."""
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    return F(a, b) if F(a * a, b * b) == x else None


class Root:
    """factor * sqrt(square), square > 0"""

    def __init__(self, factor, square=F(1)):
        self.factor, self.square = F(factor), F(square)

    def __mul__(self, o):
        o = o if isinstance(o, Root) else Root(o)
        return Root(self.factor * o.factor, self.square * o.square)

    def __truediv__(self, o):
        return Root(self.factor / (o.factor * o.square), self.square * o.square)

    def __add__(self, o):
        if not o.factor:
            return self
        if not self.factor:
            return o
        ratio = rational_root(o.square / self.square)
        if ratio is None:
            raise ArithmeticError("a sum of two different roots")
        return Root(self.factor + o.factor * ratio, self.square)

    def __neg__(self):
        return Root(-self.factor, self.square)

    def __sub__(self, o):
        return self + -o

    def squared(self):
        return self.factor ** 2 * self.square

    def rational(self):
        if not self.factor:
            return F(0)
        root = rational_root(self.square)
        if root is None:
            raise ArithmeticError("not rational")
        return self.factor * root


ZERO, ONE = Root(0), Root(1)


def dot(u, v):
    total = ZERO
    for a, b in zip(u, v):
        total = total + a * b
    return total


def apply(a, v):
    return [dot([Root(y) for y in row], v) for row in a]


def plus(*terms):
    out = [ZERO] * len(terms[0][1])
    for c, v in terms:
        out = [a + c * b for a, b in zip(out, v)]
    return out


def root_of(x):
    """The square root of a rational >= 0"""
    return Root(1, x) if x else ZERO


def minimum_residuals(a, inverse, y, start, wrong=None):
    """MNR-EQ-001 to MNR-EQ-004 until the Krylov space is complete. Returns the steps and T."""
    z = [Root(v) for v in start]
    r = [Root(v - w) for v, w in zip(y, (sum((p * q for p, q in zip(row, start)), F(0)) for row in a))]
    q = apply(inverse, r)
    beta1 = root_of(dot(q, r).rational())
    p, q = [v / beta1 for v in r], [v / beta1 for v in q]
    zero = [ZERO] * len(y)
    p_old, d, d_old, phi = zero, zero, zero, beta1
    c, s, c_old, s_old, beta = -ONE, ZERO, ZERO, ZERO, ZERO
    if wrong == "first rotation":
        c = ONE
    steps, alphas, betas, ps, qs = [], [], [], [p], [q]
    while True:
        if len(alphas) == len(y):
            raise ArithmeticError("the Krylov space does not end")
        image = apply(a, q)
        alpha = dot(q, image)
        rest = plus((ONE, image), (-alpha, p), (-beta, p_old))
        inside = apply(inverse, rest)
        following = root_of(dot(inside, rest).rational())
        alphas.append(alpha.rational())
        betas.append(following)
        # MNR-EQ-002
        epsilon = ZERO if wrong == "epsilon" else s_old * beta
        delta = s * alpha - c * c_old * beta
        bar = -(c * alpha) - s * c_old * beta
        closed = not following.factor
        if closed and not bar.factor:
            steps.append(None)
            return steps, alphas, betas, ps, qs, z
        gamma = root_of(bar.squared() + following.squared())
        c_old, s_old, c, s = c, s, bar / gamma, following / gamma
        # MNR-EQ-003
        d, d_old = [(u - delta * v - epsilon * w) / gamma for u, v, w in zip(q, d, d_old)], d
        z = plus((ONE, z), (phi * c, d))
        phi = phi * s
        if closed:
            steps.append((z, phi, zero))
            return steps, alphas, betas, ps, qs, z
        p_old, p, q, beta = p, [v / following for v in rest], [v / following for v in inside], following
        ps.append(p)
        qs.append(q)
        # MNR-EQ-004
        r = plus((s * s, r), (-(phi * c), p))
        steps.append((z, phi, r))


def krylov(a, inverse, y, start, count):
    """The first vectors of the space, without a recursion of three terms."""
    r = [v - sum((p * q for p, q in zip(row, start)), F(0)) for v, row in zip(y, a)]
    move = lambda m, v: [sum((p * q for p, q in zip(row, v)), F(0)) for row in m]
    out = [move(inverse, r)]
    while len(out) < count:
        out.append(move(inverse, move(a, out[-1])))
    return r, out


def least_squares(a, inverse, y, start, count):
    """The minimum of (y - A z)^T M^-1 (y - A z) over start + the first `count` vectors, with its residual."""
    r, basis = krylov(a, inverse, y, start, count)
    images = times(basis, a)  # A is symmetric
    metric = times(times(images, inverse), transposed(images))
    side = [row[0] for row in times(times(images, inverse), [[v] for v in r])]
    x = solve(metric, side)
    z = [v + sum((c * b[i] for c, b in zip(x, basis)), F(0)) for i, v in enumerate(start)]
    left = [v - sum((p * q for p, q in zip(row, z)), F(0)) for v, row in zip(y, a)]
    norm = sum((u * w[0] for u, w in zip(left, times(inverse, [[v] for v in left]))), F(0))
    return z, left, norm


def negatives(a):
    """Number of negative eigenvalues of a regular symmetric rational matrix whose leading minors are not zero."""
    rows, count = [list(row) for row in a], 0
    for k in range(len(rows)):
        pivot = rows[k][k]
        if not pivot:
            raise ArithmeticError("a leading minor is zero")
        count += pivot < 0
        for i in range(k + 1, len(rows)):
            factor = rows[i][k] / pivot
            rows[i] = [u - factor * v for u, v in zip(rows[i], rows[k])]
    return count


def positive(a):
    """Whether a symmetric rational matrix is positive definite: all pivots positive."""
    try:
        return negatives(a) == 0
    except ArithmeticError:
        return False


def matrix(rows):
    return [[F(v) for v in row] for row in rows]


def inverted(m):
    return transposed([solve(m, [F(i == j) for i in range(len(m))]) for j in range(len(m))])


def systems():
    """(name, A, M, y, start, solvable)"""
    general = matrix([[4, 1, 0, 1], [1, 3, 1, 0], [0, 1, 5, 1], [1, 0, 1, 2]])
    mixed = matrix([[2, 1, 0, 1], [1, -3, 1, 0], [0, 1, 1, 2], [1, 0, 2, -1]])
    dense = matrix([[2, 1, 0, 0], [1, 3, 0, 1], [0, 0, 1, 0], [0, 1, 0, 2]])
    y, zero = [F(1), F(-2), F(1, 3), F(2)], [F(0)] * 4
    yield "positive definite, M = 1", general, unit(4), y, zero, True
    yield "positive definite, M not diagonal", general, dense, y, zero, True
    yield "indefinite, M not diagonal", mixed, dense, y, zero, True
    yield "indefinite, start not zero", mixed, dense, y, [F(1), F(1, 2), F(-1), F(3)], True
    swap = matrix([[0, 1, 0], [1, 0, 2], [0, 2, 0]])
    yield "singular on the way, zero diagonal", matrix([[0, 1], [1, 0]]), unit(2), [F(1), F(0)], [F(0)] * 2, True
    yield "singular, solvable, zero diagonal", swap, unit(3), [F(1), F(3), F(2)], [F(0)] * 3, True
    # A = B diag(0, 2, -1) B^T has the null vector (1, 1, -1).
    singular = matrix([[2, -1, 1], [-1, 0, -1], [1, -1, 0]])
    weights = matrix([[1, 0, 0], [0, 5, 0], [0, 0, 2]])
    image = [sum((p * q for p, q in zip(row, (F(1), F(-2), F(3)))), F(0)) for row in singular]
    yield "singular, solvable, M = 1", singular, unit(3), image, [F(0)] * 3, True
    yield "singular, solvable, M not 1", singular, weights, image, [F(0)] * 3, True
    yield "singular, not solvable", singular, weights, [F(1), F(2), F(0)], [F(0)] * 3, False


def main():
    found = {}
    for name, a, m, y, start, solvable in systems():
        inverse, n = inverted(m), len(y)
        steps, alphas, betas, ps, qs, last = minimum_residuals(a, inverse, y, start)
        size = len(steps)
        check(f"TR-001 {name}: q_i^T p_j = delta_ij and q = M^-1 p",
              all(dot(q, p).rational() == (i == j) for i, q in enumerate(qs) for j, p in enumerate(ps))
              and all([v.rational() for v in plus((ONE, apply(inverse, p)), (-ONE, q))] == [0] * n for p, q in zip(ps, qs)))
        check(f"TR-001 {name}: a symmetric tridiagonal matrix of order {size}",
              all(not (dot(qs[i], apply(a, qs[j])) - (Root(alphas[i]) if i == j else betas[min(i, j)] if abs(i - j) == 1 else ZERO)).factor
                  for i in range(size) for j in range(size)))
        check(f"TR-001 {name}: no beta and no norm of a residual is negative",
              all(b.factor >= 0 for b in betas) and all(step[1].factor >= 0 for step in steps if step))
        ok = right = True
        previous = None
        for k, step in enumerate(steps, 1):
            if step is None:
                continue
            z, phi, r = step
            best, left, norm = least_squares(a, inverse, y, start, k)
            ok = ok and [v.rational() for v in z] == best and phi.squared() == norm and (previous is None or norm <= previous)
            right = right and [v.rational() for v in r] == left
            previous = norm
        check(f"TR-002 {name}: every step is the least-squares solution, the norm its minimum", ok)
        check(f"TR-003 {name}: residual vector without a product", right)
        images = [apply(a, q) for q in qs]
        overlaps = lambda move: [dot(images[j], move(step[2])).factor for k, step in enumerate(steps) if step for j in range(k + 1)]
        check(f"TR-003 {name}: (A q_j)^T M^-1 r_k = 0 for j <= k", not any(overlaps(lambda r: apply(inverse, r))))
        if m != unit(n) and any(step and any(v.factor for v in step[2]) for step in steps):
            check(f"TR-003 {name}: the same without M^-1", any(overlaps(lambda r: r)), "control")
        if sum(step is not None for step in steps) > 2:  # epsilon enters the third step
            values = lambda run: [[(v.squared(), v.factor > 0) for v in step[0]] for step in run if step]
            for fault in ("epsilon", "first rotation"):
                check(f"TR-002 {name}: the steps with a wrong {fault}",
                      values(steps) != values(minimum_residuals(a, inverse, y, start, fault)[0]), "control")
        z = [v.rational() for v in last]
        residual = [v - sum((p * q for p, q in zip(row, z)), F(0)) for v, row in zip(y, a)]
        if solvable:
            check(f"TR-004 {name}: the last step solves the system", steps[-1] is not None and not any(residual))
        else:
            gradient = [row[0] for row in times(times(a, inverse), [[v] for v in residual])]
            check(f"TR-004 {name}: the last step is left out and a least-squares solution stands",
                  steps[-1] is None and any(residual) and not any(gradient))
        found[name] = z, m
        if solvable and name.startswith(("positive", "indefinite")):
            count, minors = negatives(a), [F(1), alphas[0]]
            for k in range(1, size):
                minors.append(alphas[k] * minors[-1] - betas[k - 1].squared() * minors[-2])
            changes = lambda k: sum(u * v < 0 for u, v in zip(minors[:k + 1], minors[1:k + 1]))
            check(f"TR-006 {name}: as many negative Ritz values as negative eigenvalues at the end, never more before",
                  changes(size) == count and all(changes(k) <= count for k in range(1, size + 1)))
        # (B - alpha_1)^2 - beta_2^2, in congruent form, is not positive definite: an eigenvalue within beta_2 of alpha_1.
        shifted = [[u - alphas[0] * v for u, v in zip(*rows)] for rows in zip(a, m)]
        far = lambda scale: positive([[u - scale * betas[0].squared() * v for u, v in zip(*rows)]
                                      for rows in zip(times(times(shifted, inverse), shifted), m)])
        check(f"TR-006 {name}: an eigenvalue within beta_2 of the first Ritz value", not far(F(1)))
        if name == "positive definite, M = 1":
            check(f"TR-006 {name}: an eigenvalue within a tenth of that distance", far(F(1, 100)), "control")
    null = [F(1), F(1), F(-1)]
    one, two = found["singular, solvable, M = 1"], found["singular, solvable, M not 1"]
    weighted = lambda z, m: sum((u * v[0] for u, v in zip(null, times(m, [[w] for w in z]))), F(0))
    check("TR-005 singular, solvable: the null vector is orthogonal to M z", weighted(*one) == weighted(*two) == 0)
    check("TR-005 singular, solvable: one solution for two preconditioners", one[0] != two[0], "control")
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
