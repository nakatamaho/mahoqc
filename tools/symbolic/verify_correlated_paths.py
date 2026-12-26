#!/usr/bin/env python3
"""Verification of docs/derivations/gradients/correlated-paths.md, PTH-TR-001 to PTH-TR-005.

Fractions of integers throughout: nothing is rounded and every difference must
vanish. Kinds of evidence:

  finite   exact, for the cases run only. Not a proof for every size; the
           derivation is the general argument.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

Models. Occupied orbitals of an old and a new geometry as columns over functions with an overlap matrix S, split into a frozen
and an active set. The carried orbitals before orthonormalization are Y = Q G with known orthonormal Q and known symmetric
positive G, so that the symmetric orthonormalization is known without a square root. Sizes up to three frozen, three active
and two virtual orbitals. Energies along one coordinate are polynomials with rational coefficients; errors of energies and
gradients are put in with every combination of signs.

Singular values are not computed: statements on them are signs of exact characteristic polynomials.

Transformations (source -> target; assumptions PTH-AS-001 for the sets, PTH-AS-002 for the errors):
PTH-TR-001  PTH-EQ-101 -> PTH-EQ-001: orthonormalization of both sets together follows a turn inside each set.
PTH-TR-002  PTH-EQ-102 -> PTH-EQ-002, 003: the mixing; what it sees and what it does not.
PTH-TR-003  PTH-EQ-103 -> PTH-EQ-004: residuals of the two branch gates on a smooth curve with errors.
PTH-TR-004  PTH-EQ-104 -> PTH-EQ-005: errors that the gates cover; one bound cannot be raised with the other at its limit; both gates
            on either side of equality.
PTH-TR-005  PTH-EQ-105 -> PTH-EQ-006: ratio of the optimizer.

Usage: verify_correlated_paths.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F

from verify_mp2_density_matrices import characteristic, positive_roots
from verify_orbital_response import columns, combine
from verify_rohf_mp2 import orthogonal, solve, times, transposed, unit, zeros

FAILURES = []


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


# ---- matrices ------------------------------------------------------------------------------
def inverse(a):
    return transposed([solve(a, [F(p == q) for p in range(len(a))]) for q in range(len(a))])


def blocks(*parts):
    n = sum(map(len, parts))
    out, at = zeros(n, n), 0
    for p in parts:
        for i, row in enumerate(p):
            out[at + i][at:at + len(p)] = row
        at += len(p)
    return out


def cross(a, s, b):
    """A^T S B"""
    return times(transposed(a), times(s, b))


def largest_at_most(m, square):
    """The largest singular value of m has a square of at most `square`"""
    return positive_roots(times(transposed(m), m), square) == 0


def smallest_at_least(m, square):
    """Every singular value of a square m has a square of at least `square`"""
    a = times(transposed(m), m)
    return positive_roots(combine((-1, a)), -square) == 0


def positive_definite(a):
    return positive_roots(a) == len(a)


# ---- models ---------------------------------------------------------------------------------------
class Sets:
    """Metric S = R^T R over `size` functions and orthonormal columns: the first `frozen` + `active` are the carried orbitals"""

    def __init__(self, seed, frozen, active, virtual):
        numbers = random.Random(seed)
        self.numbers, self.f, self.a, self.n = numbers, frozen, active, frozen + active
        size = self.n + virtual
        self.size = size
        r = [[F(p == q) + (F(numbers.randint(-2, 2), 5) if q > p else 0) for q in range(size)] for p in range(size)]
        self.s = times(transposed(r), r)
        self.frame = times(inverse(r), orthogonal(size, numbers))
        self.old = columns(self.frame, range(self.n))

    def split(self, c):
        return columns(c, range(self.f)), columns(c, range(self.f, self.n))

    def turned(self, rotation):
        """The first n columns of the frame turned by an orthogonal matrix"""
        return columns(times(self.frame, rotation), range(self.n))


def plane(size, p, q, cosine, sine):
    out = unit(size)
    out[p][p] = out[q][q] = cosine
    out[q][p], out[p][q] = sine, -sine
    return out


def mixing(q, new):
    """Both cross blocks of PTH-EQ-002"""
    (f0, a0), (f1, a1) = q.split(q.old), q.split(new)
    return cross(f1, q.s, a0), cross(a1, q.s, f0)


def mixing_square_at_most(q, new, square):
    return all(largest_at_most(m, square) for m in mixing(q, new))


def mixing_ceiling(q, new):
    """mu^2 from above on a grid"""
    return min(y for y in GRID if mixing_square_at_most(q, new, y))


def mixing_square_above(q, new, square):
    return not mixing_square_at_most(q, new, square)


HALF = F(1, 2)
GRID = [F(k, 40) for k in range(41)]


def spectrum(m):
    """Characteristic polynomial of M^T M: the squares of all singular values, without computing them"""
    return characteristic(times(transposed(m), m))


# ---- transformations -----------------------------------------------------------------------------------
def tr_001():
    for seed, frozen, active, virtual in ((1, 1, 2, 2), (2, 2, 2, 1), (3, 3, 3, 2)):
        q = Sets(seed, frozen, active, virtual)
        numbers, n = q.numbers, q.n
        g = [[F(3) if i == j else F(0) for j in range(n)] for i in range(n)]
        for i, j in itertools.combinations(range(n), 2):
            g[i][j] = g[j][i] = F(numbers.choice((-2, -1, 1, 2)), 4)
        y = times(q.old, g)  # carried orbitals before orthonormalization
        name = f"{frozen} frozen, {active} active, {virtual} virtual"
        check(f"TR-001 {name}: the known root is the symmetric positive one", positive_definite(g) and times(g, g) == cross(y, q.s, y))
        turn = blocks(orthogonal(frozen, numbers), orthogonal(active, numbers))
        moved, root = times(y, turn), times(transposed(turn), times(g, turn))
        check(f"TR-001 {name}: the root of the turned metric is the turned root",
              positive_definite(root) and root == transposed(root) and times(root, root) == cross(moved, q.s, moved))
        check(f"TR-001 {name}: the carried sets turn inside themselves", times(moved, inverse(root)) == times(q.old, turn))
        f, a = q.split(q.old)
        check(f"TR-001 {name}: they are orthonormal and orthogonal to each other",
              cross(f, q.s, f) == unit(frozen) and cross(a, q.s, a) == unit(active) and not any(map(any, cross(f, q.s, a))))
        yf, ya = q.split(y)
        check(f"TR-001 {name}: so they are if each set is orthonormalized for itself", any(map(any, cross(yf, q.s, ya))), "control")


def tr_002():
    q = Sets(11, 1, 1, 1)
    c, s = F(3, 5), F(4, 5)
    cases = {  # (rotation, square of the overlap of the whole spaces, square of the mixing)
        "the same sets": (unit(3), F(1), F(0)),
        "frozen and active exchanged": (plane(3, 0, 1, F(0), F(1)), F(1), F(1)),
        "active orbital turned to the virtual one": (plane(3, 1, 2, c, s), c * c, F(0)),
        "frozen orbital turned to the virtual one": (plane(3, 0, 2, c, s), c * c, F(0)),
        "frozen and active turned into each other": (plane(3, 0, 1, c, s), F(1), s * s),
        "active orbital lost": (plane(3, 1, 2, F(0), F(1)), F(0), F(0)),
        "old active orbital frozen, a virtual one active": ([[F(0), F(0), F(1)], [F(1), F(0), F(0)], [F(0), F(1), F(0)]], F(0), F(1)),
        "old frozen orbital active, a virtual one frozen": ([[F(0), F(1), F(0)], [F(0), F(0), F(1)], [F(1), F(0), F(0)]], F(0), F(1)),
    }
    small = F(1, 10 ** 9)
    for name, (rotation, overlap, mixed) in cases.items():
        new = q.turned(rotation)
        whole = cross(new, q.s, q.old)
        check(f"TR-002 {name}: squared overlap of the whole spaces {overlap}, squared mixing {mixed}",
              smallest_at_least(whole, overlap) and not smallest_at_least(whole, overlap + small)
              and mixing_square_at_most(q, new, mixed) and (mixed == 0 or mixing_square_above(q, new, mixed - small))
              and (mixed not in GRID or mixing_ceiling(q, new) == mixed)
              and all(spectrum(m) == [1, -m[0][0] ** 2] for m in mixing(q, new)))
    new = q.turned(cases["active orbital turned to the virtual one"][0])
    f1, a1 = q.split(new)
    f0, a0 = q.split(q.old)
    check("TR-002 active orbital turned to the virtual one: the overlap of each set with itself sees an exchange",
          not smallest_at_least(cross(a1, q.s, a0), HALF) and mixing_square_at_most(q, new, HALF), "control")
    for name, seen in (("old active orbital frozen, a virtual one active", 0), ("old frozen orbital active, a virtual one frozen", 1)):
        parts = mixing(q, q.turned(cases[name][0]))
        check(f"TR-002 {name}: both cross blocks have the same norm",
              largest_at_most(parts[1 - seen], F(0)) and not largest_at_most(parts[seen], HALF), "control")
    step = plane(3, 0, 1, F(4, 5), F(3, 5))
    twice = q.turned(times(step, step))
    check("TR-002 two steps below the limit add up to an exchange above it",
          mixing_square_at_most(q, q.turned(step), HALF) and mixing_square_above(q, twice, HALF) and F(24, 25) ** 2 > HALF)

    for seed, frozen, active, virtual in ((21, 1, 2, 2), (22, 2, 2, 1), (23, 2, 3, 2), (24, 3, 2, 2)):
        q = Sets(seed, frozen, active, virtual)
        name = f"{frozen} frozen, {active} active, {virtual} virtual, random"
        numbers = q.numbers
        inside = blocks(orthogonal(q.n, numbers), unit(virtual))  # the whole occupied space is kept
        new = q.turned(inside)
        f1, a1 = q.split(new)
        f0, a0 = q.split(q.old)
        same, mixed = cross(f1, q.s, f0), cross(f1, q.s, a0)
        check(f"TR-002 {name}, same occupied space: PTH-EQ-003 with equality",
              combine((1, times(same, transposed(same))), (1, times(mixed, transposed(mixed)))) == unit(frozen))
        lost = cross(a1, q.s, f0)
        nonzero = lambda m: [y for y in spectrum(m) if y]  # without the zeros that a block with more columns has
        check(f"TR-002 {name}, same occupied space: rows and columns of the overlap, both cross blocks have the same singular values",
              combine((1, times(transposed(same), same)), (1, times(transposed(lost), lost))) == unit(frozen)
              and nonzero(mixed) == nonzero(lost) and any(map(any, mixed)))
        turn = blocks(orthogonal(frozen, numbers), orthogonal(active, numbers))
        again = [times(new, turn), times(q.old, blocks(orthogonal(frozen, numbers), orthogonal(active, numbers)))]
        square = lambda m: times(transposed(m), m)
        g1, b1 = q.split(again[0])
        g0, b0 = q.split(again[1])
        check(f"TR-002 {name}: turns inside the sets change no singular value",
              all(spectrum(cross(x, q.s, y)) == spectrum(cross(u, q.s, v)) and cross(x, q.s, y) != cross(u, q.s, v)
                  for (x, y), (u, v) in (((f1, a0), (g1, b0)), ((a1, f0), (b1, g0)))))
        mild = unit(q.size)  # turns of moderate size between all three groups, so that the bound says something
        for p, m, (c, s) in ((0, frozen, (F(12, 13), F(5, 13))), (frozen, q.n, (F(24, 25), F(7, 25))), (0, q.n, (F(40, 41), F(9, 41)))):
            mild = times(mild, plane(q.size, p, m, c, s))
        new = q.turned(times(blocks(orthogonal(frozen, numbers), orthogonal(active, numbers), unit(virtual)), mild))
        f1, a1 = q.split(new)
        whole, into, kept = cross(new, q.s, q.old), cross(a1, q.s, f0), cross(f1, q.s, f0)
        check(f"TR-002 {name}, another occupied space: overlaps of a frozen vector with both new sets",
              combine((1, square(kept)), (1, square(into))) == square(cross(new, q.s, f0)))
        # bracket c^2 from below and mu^2 from above on a grid; the inequality must hold with them
        low = max(y for y in GRID if smallest_at_least(whole, y))
        high = mixing_ceiling(q, new)
        check(f"TR-002 {name}, another occupied space: inequality PTH-EQ-003, right side positive and not one", 0 < low - high < 1 and smallest_at_least(kept, low - high)
              and high == max(min(y for y in GRID if largest_at_most(m, y)) for m in mixing(q, new)))


def curve(numbers, degree):
    return [F(numbers.randint(-9, 9), 4) for _ in range(degree + 1)]


def value(c, x):
    return sum((y * x ** m for m, y in enumerate(c)), F(0))


def slope(c, x):
    return sum((m * y * x ** (m - 1) for m, y in enumerate(c) if m), F(0))


def gates(c, h, a=(0, 0, 0), b=(0, 0, 0)):
    """The two residuals and t of docs/design/gradients.md for energies and gradients with errors; order: minus, center, plus"""
    e = [value(c, x) + y for x, y in zip((-h, F(0), h), a)]
    g = [slope(c, x) + y for x, y in zip((-h, F(0), h), b)]
    return (e[2] - e[0] - 2 * h * g[1], e[2] + e[0] - 2 * e[1] - h * (g[2] - g[0]) / 2, abs(g[2] - 2 * g[1] + g[0]))


def signs(size):
    return itertools.product((-size, size), repeat=3)


def tr_003():
    numbers, h, ea, eb = random.Random(31), F(1, 8), F(1, 100), F(1, 30)
    for degree in (2, 3, 4):
        c = curve(numbers, degree)
        third, fourth = (6 * c[3] if degree > 2 else F(0)), (24 * c[4] if degree > 3 else F(0))
        exact = gates(c, h)
        check(f"TR-003 degree {degree}, no errors: slope, curvature and t",
              exact == (h ** 3 * third / 3, -h ** 4 * fourth / 12, h * h * abs(third)))
        moved = [gates(c, h, a, b) for a in signs(ea) for b in signs(eb)]
        check(f"TR-003 degree {degree}: largest change by errors of the energies and gradients",
              max(abs(m[0] - exact[0]) for m in moved) == 2 * ea + 2 * h * eb
              and max(abs(m[1] - exact[1]) for m in moved) == 4 * ea + h * eb)
        check(f"TR-003 degree {degree}: the slope residual less half of h t",
              max(abs(m[0]) - h * m[2] / 2 for m in moved) <= 2 * ea + 2 * h * eb)
        if degree > 2:
            check(f"TR-003 degree {degree}: it is that of the exact curve", any(m[2] != exact[2] for m in moved), "control")


def passed(c, h, resolution, noise, a, b):
    """The slope and the curvature gate of M5 for one set of errors, equality included"""
    first, second, t = gates(c, h, a, b)
    return (abs(first) <= h * t / 2 + 4 * resolution + 4 * h * noise,
            abs(second) <= 16 * resolution + 4 * h * noise + h ** 4)  # K4 / 4 = 1


def covered(c, h, resolution, noise, ea, eb):
    """Whether both gates pass for every combination of signs"""
    found = [passed(c, h, resolution, noise, a, b) for a in signs(ea) for b in signs(eb)]
    return tuple(map(all, zip(*found)))


def tr_004():
    numbers = random.Random(41)
    for trial in range(6):
        h, resolution, noise = F(1, numbers.choice((8, 16, 64))), F(1, numbers.randint(500, 900)), F(1, numbers.randint(50, 90))
        c = curve(numbers, 4)
        c[4] = F(numbers.randint(-3, 3), 24)  # a fourth derivative of at most 3, inside the M5 allowance
        check(f"TR-004 curve {trial}: errors of twice the resolution and twice the gradient noise pass both gates",
              covered(c, h, resolution, noise, 2 * resolution, 2 * noise) == (True, True))
        line = c[:3]
        more = F(1001, 1000)
        flat = lambda ea, eb: covered(line, h, resolution, noise, ea, eb)[0]
        # With b_minus = b_plus = b_0 t vanishes on a parabola: the slope limit is reached
        check(f"TR-004 curve {trial}: on a parabola a larger error of the energies passes the slope gate",
              flat(2 * resolution, 2 * noise) and not flat(2 * more * resolution, 2 * noise), "control")
        check(f"TR-004 curve {trial}: on a parabola a larger error of the gradients passes it",
              not flat(2 * resolution, 2 * more * noise), "control")
    # The gates themselves, on both sides of equality. The numbers on the right are those of docs/design/gradients.md, written again
    h, resolution, noise, more = F(1, 8), F(1, 700), F(1, 60), F(1, 10 ** 12)
    cubic, quartic = [F(0), F(1), F(2), F(5)], [F(0), F(1), F(2), F(0), F(-1, 3)]
    third, fourth = 30, -8
    for sign in (1, -1):
        bend = [y * sign ** m for m, y in enumerate(cubic)]
        edge = h ** 3 * third / 2 + 4 * resolution + 4 * h * noise - h ** 3 * third / 3
        at = lambda x: passed(bend, h, resolution, noise, (F(0), F(0), sign * x), (0, 0, 0))
        check(f"TR-004 slope gate with a third derivative, sign {sign}: equality passes, more does not, the curvature gate passes",
              at(edge) == (True, True) and at(edge + more) == (False, True))
        rest = h ** 3 * third / 6 + 4 * resolution + 4 * h * noise  # the same with gradient errors, t unchanged
        b = [sign * y for y in (F(-1, 100), F(-1, 100), F(-1, 100))]
        at = lambda x: passed(bend, h, resolution, noise, (F(0), F(0), sign * x), b)
        check(f"TR-004 slope gate with equal errors of the three gradients, sign {sign}: likewise",
              at(rest - h / 50) == (True, True) and at(rest - h / 50 + more) == (False, True))
    edge = (16 * resolution + 4 * h * noise + h ** 4 - h ** 4 * -fourth / 12) / 4
    at = lambda x: passed(quartic, h, resolution, noise, (x, -x, x), (0, 0, 0))
    check("TR-004 curvature gate alone, slope residual zero: equality passes, more does not", at(edge) == (True, True) and at(edge + more) == (True, False)
          and passed([-y for y in quartic], h, resolution, noise, (-edge - more, edge + more, -edge - more), (0, 0, 0)) == (True, False))
    b = (F(1, 30), F(0), F(-1, 30))
    at = lambda x: passed(quartic, h, resolution, noise, (x, -x, x), b)
    check("TR-004 curvature gate with opposite errors of the outer gradients: likewise",
          at(edge - h / 120) == (True, True) and at(edge - h / 120 + more) == (True, False))
    # Numbers of the design: binary64, water, S = 169 hartree
    e, scale = F(1, 2 ** 52), 169
    resolution, threshold = 16 * e * scale, 8 * F(1, 2 ** 39)
    check("TR-004 binary64, S = 169: raw energies with an error of a tenth of the SCF threshold stay below twice the resolution less a rounding share",
          threshold / 10 > 2 * resolution - resolution / 4, "control")
    check("TR-004 the same: corrected energies with twice the squared threshold do", 2 * threshold ** 2 < resolution / 10 ** 6)


def tr_005():
    change, model, ea = F(-3, 1000), F(-1, 250), F(1, 4000)
    ratio = lambda step, predicted, a, b: (step + a - b) / predicted  # a: error at the trial point, b: at the start
    ratios = [ratio(change, model, a, b) for a in (-ea, ea) for b in (-ea, ea)]
    check("TR-005 PTH-EQ-105 for each pair of errors, with its sign",
          all(ratio(change, model, a, b) - change / model == (a - b) / model for a in (-ea, 0, ea, ea / 3) for b in (-ea, 0, ea))
          and ratio(change, model, ea, F(0)) < change / model < ratio(change, model, F(0), ea))
    unit_step = F(-3, 2)
    check("TR-005 step of 1.5 resolutions, exact ratio one: errors of a resolution and of an eighth, computed ratios -1/3 and 5/6",
          (ratio(unit_step, unit_step, F(1), F(-1)), ratio(unit_step, unit_step, F(1, 8), F(-1, 8))) == (F(-1, 3), F(5, 6)))
    check("TR-005 largest change of the ratio by errors of both energies", max(abs(r - change / model) for r in ratios) == 2 * ea / abs(model))
    small = F(-1, 1000)
    check("TR-005 a step that lowers the energy is refused only if the errors reach half of the change",
          all(ratio(small, model, a, b) > 0 for a in (-ea, ea) for b in (-ea, ea)) and 2 * ea < abs(small)
          and any(ratio(small, model, a, b) <= 0 for a in (-2 * ea, 2 * ea) for b in (-2 * ea, 2 * ea)))


def main():
    tr_001()
    tr_002()
    tr_003()
    tr_004()
    tr_005()
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
