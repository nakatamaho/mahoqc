#!/usr/bin/env python3
"""Verification of docs/derivations/scf/hartree-fock.md, SCF-TR-007 to SCF-TR-010, and of
docs/derivations/integrals/electron-repulsion.md, ERI-TR-004 and ERI-TR-005.

Fractions of integers throughout. Rounding is imitated exactly: a number with p
bits is a fraction, and the rounded operation returns the nearest such fraction,
ties to even. Kinds of evidence:

  exhaustive  exact, for every case of the finite set named.
  finite      exact, for the models run only. Not a proof for every size; the
              derivation is the general argument.
  control     a comparison that must NOT hold. It shows that the check next to
              it can fail.

Transformations (source -> target; real functions; SCF-AS-001, SCF-AS-002 for the sums):
SCF-TR-007  ERI-EQ-005 -> SCF-EQ-114: images of a quartet of shells and their number, by applying
            the eight permutations, equal shells included.
SCF-TR-008  SCF-EQ-001 -> SCF-EQ-114 to 116 -> SCF-EQ-007 to 009, ROH-EQ-003: both matrices from
            unique quartets, for RHF, UHF and ROHF densities.
SCF-TR-009  SCF-EQ-010 -> SCF-EQ-117, 118: pairs of a sum and its errors, in any tree of additions.
SCF-TR-010  SCF-EQ-118 -> SCF-EQ-011, 012, 119: bound of the ordered sums and of the difference from
            plain sums; the order in which groups are finished has no influence.
ERI-TR-004  ERI-EQ-109 -> ERI-EQ-007: one test of two smallest magnitudes in place of a test of each product.
ERI-TR-005  ERI-EQ-110: terms that are exactly zero can be left out of a sum from +0 whose other terms
            are admissible; counterexample for a type without gradual underflow.

Usage: verify_direct_fock.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F

FAILURES = []


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


# ---- quartets -------------------------------------------------------------------------------
PERMUTATIONS = [  # of the places 0, 1 | 2, 3
    (0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 0, 1), (2, 3, 1, 0), (3, 2, 1, 0)]


def canonical(n):
    return [(a, b, c, d) for a in range(n) for b in range(a + 1) for c in range(n) for d in range(c + 1)
            if a * (a + 1) // 2 + b >= c * (c + 1) // 2 + d]


def weight(q):
    """m of RSP-EQ-025"""
    a, b, c, d = q
    return 2**((a != b) + (c != d) + ((a, b) != (c, d)))


def images():
    n = 5
    unique, good = canonical(n), True
    seen = {}
    for q in unique:
        orbit = {tuple(q[i] for i in p) for p in PERMUTATIONS}
        good &= len(orbit) == weight(q)
        for x in orbit:
            seen[x] = seen.get(x, 0) + 1
    check("number of distinct images of every canonical quartet of five shells", good, "exhaustive")
    check("every ordered quartet is the image of exactly one canonical quartet",
          len(seen) == n**4 and set(seen.values()) == {1}, "exhaustive")
    good = all(sum(tuple(q[i] for i in p) == x for p in PERMUTATIONS) * weight(q) == 8
               for q in unique for x in {tuple(q[i] for i in p) for p in PERMUTATIONS})
    check("SCF-EQ-114: each image is met 8/m times by the eight permutations", good, "exhaustive")
    kinds = {(a == b, c == d, (a, b) == (c, d)) for a, b, c, d in unique}
    check("all six kinds of coinciding shells occur", len(kinds) == 6, "exhaustive")


# ---- matrices -------------------------------------------------------------------------------
def symmetric(n, numbers, size=6):
    out = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            out[i][j] = out[j][i] = F(numbers.randint(-size, size), numbers.randint(1, 4))
    return out


def combined(a, b, factor):
    return [[x + factor * y for x, y in zip(u, v)] for u, v in zip(a, b)]


def trace(a, b):
    return sum(x * b[j][i] for i, row in enumerate(a) for j, x in enumerate(row))


class Basis:
    """Shells of several sizes and raw blocks of integrals in which elements that are equal by
    symmetry differ, as they do after rounding. The tensor takes one representative of each, by
    the rule of the design of the integrals."""

    def __init__(self, sizes, seed):
        numbers = random.Random(seed)
        self.sizes, self.n = sizes, sum(sizes)
        self.first = [sum(sizes[:i]) for i in range(len(sizes))]
        self.blocks, self.tensor, self.raw = {}, {}, {}
        for q in canonical(len(sizes)):
            a, b, c, d = q
            raw = {x: F(numbers.randint(-9, 9), numbers.randint(1, 5))
                   for x in itertools.product(*(range(sizes[s]) for s in q))}
            block = {}
            for x in raw:
                i, j, k, m = x
                if a == b and i < j:
                    i, j = j, i
                if c == d and k < m:
                    k, m = m, k
                if (a, b) == (c, d) and (i, j) < (k, m):
                    i, j, k, m = k, m, i, j
                block[x] = raw[i, j, k, m]
            self.raw[q], self.blocks[q] = raw, block
            for x, v in block.items():
                place = [self.first[s] + i for s, i in zip(q, x)]
                for p in PERMUTATIONS:
                    self.tensor[tuple(place[i] for i in p)] = v

    def full(self, p, absolute=False):
        """SCF-EQ-001 over all quadruples of functions."""
        n = self.n
        j, k = ([[F(0)] * n for _ in range(n)] for _ in range(2))
        for (a, b, c, d), v in self.tensor.items():
            v = abs(v) if absolute else v
            x, y = p[c][d], p[b][d]
            j[a][b] += v * (abs(x) if absolute else x)
            k[a][c] += v * (abs(y) if absolute else y)
        return j, k

    def updates(self, q, p, blocks=None, m=None):
        """The two additions of SCF-EQ-007 and the four of SCF-EQ-008 for one quartet:
        (matrix, row, column, value) with every product single."""
        m, (a, b, c, d) = weight(q) if m is None else m, (self.first[s] for s in q)
        for (i, j, k, x), v in (blocks or self.blocks)[q].items():
            r, s, t, u = a + i, b + j, c + k, d + x
            yield 0, r, s, F(m, 4) * v * p[t][u]
            yield 0, t, u, F(m, 4) * v * p[r][s]
            yield 1, r, t, F(m, 8) * v * p[s][u]
            yield 1, s, t, F(m, 8) * v * p[r][u]
            yield 1, r, u, F(m, 8) * v * p[s][t]
            yield 1, s, u, F(m, 8) * v * p[r][t]

    def unique(self, p, blocks=None, m=None):
        n = self.n
        bar = [[[F(0)] * n for _ in range(n)] for _ in range(2)]
        for q in self.blocks:
            for which, r, s, v in self.updates(q, p, blocks, m):
                bar[which][r][s] += v
        return [[[x[i][j] + x[j][i] for j in range(n)] for i in range(n)] for x in bar]  # SCF-EQ-009


def both_matrices():
    for sizes in ((1, 1, 1, 1), (2, 1, 3), (3,), (1, 2, 1, 2)):
        basis, numbers = Basis(sizes, 17 + len(sizes)), random.Random(sum(sizes))
        p = symmetric(basis.n, numbers)
        check(f"SCF-EQ-007 to 009 equal SCF-EQ-001, shells of {sizes} functions", basis.unique(p) == list(basis.full(p)))
    basis = Basis((2, 1, 3), 20)
    p = symmetric(basis.n, random.Random(6))
    reference = list(basis.full(p))
    check("factor of eight images for every quartet", basis.unique(p, m=8) != reference, "control")
    check("blocks without one representative of equal elements", basis.unique(p, blocks=basis.raw) != reference, "control")
    # Each kind of coinciding shells alone.
    good, n = True, 4
    for q in canonical(n):
        basis = Basis((1,) * n, 31)
        orbit = {tuple(q[i] for i in x) for x in PERMUTATIONS}
        basis.tensor = {k: v * (k in orbit) for k, v in basis.tensor.items()}
        basis.blocks = {k: {x: v * (k == q) for x, v in b.items()} for k, b in basis.blocks.items()}
        p = symmetric(n, random.Random(2))
        good &= basis.unique(p) == list(basis.full(p))
    check("the same for each canonical quartet of four shells alone", good)

    basis, numbers = Basis((2, 1, 2), 5), random.Random(8)
    n = basis.n
    columns = [[F(numbers.randint(-3, 3)) for _ in range(n)] for _ in range(3)]
    outer = [[[x * y for y in c] for x in c] for c in columns]
    beta, opened = combined(outer[0], outer[1], 1), outer[2]
    alpha = combined(beta, opened, 1)
    total = combined(alpha, beta, 1)
    j, k = basis.unique(total)
    ka, kb, ko = (basis.unique(x)[1] for x in (alpha, beta, opened))
    check("ROH-EQ-003: exchange matrix of alpha from those of beta and of the open shell", ka == combined(kb, ko, 1))
    check("RHF and UHF agree for equal spins", combined(j, k, F(-1, 2)) == combined(j, basis.unique(
        [[x / 2 for x in row] for row in total])[1], -1))
    exact = basis.full(total)[0], basis.full(alpha)[1], basis.full(beta)[1]
    check("two-electron energy UHF-EQ-003 from the unique quartets",
          trace(total, j) - trace(alpha, ka) - trace(beta, kb)
          == trace(total, exact[0]) - trace(alpha, exact[1]) - trace(beta, exact[2]))


# ---- rounding -------------------------------------------------------------------------------
def exponent(x):
    """e with 2^e <= |x| < 2^(e+1)"""
    e = abs(x.numerator).bit_length() - x.denominator.bit_length()
    return e if F(2)**e <= abs(x) else e - 1


def rounded(x, p, lowest=None):
    """Nearest number with p bits, ties to even. lowest: exponent of the smallest normal number, with
    gradual underflow below it."""
    if not x:
        return F(0)
    e = exponent(x)
    if lowest is not None:
        e = max(e, lowest)
    unit = F(2)**(e - p + 1)
    return round(x / unit) * unit  # Fraction rounds to the nearest integer, ties to even


def join(one, two, p):
    """SCF-EQ-010: sum of two pairs of a sum and its errors."""
    (s, c), (t, d) = one, two
    new = rounded(s + t, p)
    error = s + t - new
    if rounded(error, p) != error:
        raise AssertionError("the error of an addition is not a number of the type")
    return new, rounded(rounded(c + error, p) + d, p)


def growth(n, p):
    return (1 + F(1, 2**p))**n - 1


def spread(numbers, p, count):
    """Numbers of the type over several orders of magnitude, with cancellation."""
    out = []
    for _ in range(count):
        x = rounded(F(numbers.randint(-2**p, 2**p), 2**numbers.randint(0, 2 * p)), p)
        out += [x, rounded(-x * F(numbers.randint(90, 110), 100), p)]
    numbers.shuffle(out)
    return out


def trees():
    numbers, good, tight = random.Random(77), True, F(0)
    for p in (4, 8, 11):
        for _ in range(40):
            leaves = [(x, (x, F(0)), 0) for x in spread(numbers, p, 12)]
            terms, errors = [x for x, _, _ in leaves], []
            # A random tree: value kept beside the sum of the exact errors and the longest path.
            nodes = [(pair, depth) for _, pair, depth in leaves]
            while len(nodes) > 1:
                a, b = (nodes.pop(numbers.randrange(len(nodes))) for _ in range(2))
                errors.append(a[0][0] + b[0][0] - rounded(a[0][0] + b[0][0], p))
                nodes.append((join(a[0], b[0], p), max(a[1], b[1]) + 1))
            (s, c), n = nodes[0]
            z = sum(map(abs, terms))
            good &= sum(terms) == s + sum(errors)
            good &= sum(map(abs, errors)) <= growth(n, p) * z
            good &= abs(c - sum(errors)) <= growth(2 * n, p) * sum(map(abs, errors))
            if z:
                tight = max(tight, sum(map(abs, errors)) / (growth(n, p) * z))
    check("SCF-EQ-117, 118: 120 random trees of additions with 4, 8 and 11 bits", good)
    check("the bound of the errors is not empty: a ratio above 1/20 occurs", tight > F(1, 20))


def ordered():
    sizes, groups = (2, 1, 3), 7
    for p in (8, 11, 24):
        unit, numbers = F(1, 2**p), random.Random(p)
        basis = Basis(sizes, 50 + p)
        for table in (basis.blocks, basis.raw):
            for block in table.values():
                for x in block:
                    block[x] = rounded(block[x], p)
        basis.tensor = {}
        for q, block in basis.blocks.items():
            for x, v in block.items():
                place = [basis.first[s] + i for s, i in zip(q, x)]
                for w in PERMUTATIONS:
                    basis.tensor[tuple(place[i] for i in w)] = v
        density = [[rounded(x, p) for x in row] for row in symmetric(basis.n, numbers)]
        quartets = list(basis.blocks)
        cuts = [len(quartets) * i // groups for i in range(groups + 1)]

        def group(number):
            pairs, steps = {}, {}
            for q in quartets[cuts[number]:cuts[number + 1]]:
                for which, r, s, v in basis.updates(q, density):
                    key = which, r, s
                    pairs[key] = join(pairs.get(key, (F(0), F(0))), (rounded(v, p), F(0)), p)
                    steps[key] = steps.get(key, 0) + 1
            return pairs, steps

        def run(order):
            """Groups finished in any order and added in the order of their numbers."""
            done = {}
            for number in order:
                done[number] = group(number)
            total, longest = {}, 0
            for number in range(groups):
                for key, pair in done[number][0].items():
                    total[key] = join(total.get(key, (F(0), F(0))), pair, p)
                longest = max(longest, *done[number][1].values())
            bar = {key: rounded(s + c, p) for key, (s, c) in total.items()}
            n = basis.n
            return [[[rounded(bar.get((w, i, j), F(0)) + bar.get((w, j, i), F(0)), p) for j in range(n)]
                     for i in range(n)] for w in (0, 1)], longest
        matrices, longest = run(range(groups))
        order = list(range(groups))
        numbers.shuffle(order)
        check(f"{p} bits: the same numbers for another order of finishing", run(order)[0] == matrices)
        exact, size = basis.full(density), basis.full(density, absolute=True)
        n, r = longest + groups, 1
        factor = (1 + unit)**(r + 2) * (1 + growth(n, p) * growth(2 * n, p)) - 1
        pairs = [(abs(matrices[w][i][j] - exact[w][i][j]), size[w][i][j])
                 for w in (0, 1) for i in range(basis.n) for j in range(basis.n)]
        check(f"{p} bits: SCF-EQ-011, bound of the ordered sums", all(d <= factor * z for d, z in pairs))

        def plain(which, i, j):
            s = F(0)
            for k, x in itertools.product(range(basis.n), repeat=2):
                v = basis.tensor[(i, j, k, x) if which == 0 else (i, k, j, x)]
                s = rounded(s + rounded(density[k][x] * v, p), p)
            return s
        stored = [[[plain(w, i, j) for j in range(basis.n)] for i in range(basis.n)] for w in (0, 1)]
        more = growth(basis.n**2, p)
        check(f"{p} bits: SCF-EQ-012, difference from the plain sums of the stored tensor", all(
            abs(matrices[w][i][j] - stored[w][i][j]) <= (factor + more) * size[w][i][j]
            for w in (0, 1) for i in range(basis.n) for j in range(basis.n)))
        if p == 8:
            check("8 bits: both ways differ", matrices != stored, "control")
            check("8 bits: the difference exceeds one rounding of the result somewhere", any(
                abs(matrices[w][i][j] - stored[w][i][j]) > unit * abs(exact[w][i][j])
                for w in (0, 1) for i in range(basis.n) for j in range(basis.n)), "control")


# ---- range test -----------------------------------------------------------------------------
# A small format with p bits and the smallest normal number 2^lowest. Without gradual underflow (as MPFR)
# a magnitude below 2^lowest becomes zero up to the midpoint, which belongs to zero, and 2^lowest above it.
def positive_numbers(p, lowest, highest, gradual):
    out = [F(k) * F(2)**(lowest - p + 1) for k in range(1, 2**(p - 1))] if gradual else []
    return out + [F(k) * F(2)**(e - p + 1) for e in range(lowest, highest + 1) for k in range(2**(p - 1), 2**p)]


def stored(x, p, lowest, gradual):
    """x rounded to the format."""
    if gradual:
        return rounded(x, p, lowest)
    tiny = F(2)**lowest
    if abs(x) >= tiny:
        return rounded(x, p)
    return F(0) if 2 * abs(x) <= tiny else tiny if x > 0 else -tiny


def admissible_size(p, lowest, gradual):
    """t_min of the design for the two kinds of types."""
    return F(2)**lowest * (1 if gradual else 2**p)


def range_test():
    p, lowest = 4, -6
    for gradual in (True, False):
        name = f"{'with' if gradual else 'without'} gradual underflow"
        values, tmin = positive_numbers(p, lowest, 1, gradual), admissible_size(p, lowest, gradual)
        n = len(values)
        table = [[stored(a * b, p, lowest, gradual) for b in values] for a in values]
        check(f"{n} positive numbers of 4 bits {name}: products keep the order", all(
            row[i] <= row[i + 1] for row in table for i in range(n - 1)), "exhaustive")
        # Smallest product of all factors not below (a, b), from the corner of the largest factors.
        least = [row[:] for row in table]
        for i in reversed(range(n)):
            for k in reversed(range(n)):
                least[i][k] = min([table[i][k]] + [least[x][y] for x, y in ((i + 1, k), (i, k + 1)) if x < n and y < n])
        check(f"ERI-EQ-007 {name}: a passed test admits every product of larger magnitudes", least == table
              and any(v >= tmin for v in least[0] + least[-1]) and any(v < tmin for v in least[0]), "exhaustive")
        check(f"recurrences {name}: min(1, smallest coordinate) covers coordinates and integer factors", all(
            stored(min(F(1), x) * y, p, lowest, gradual) <= stored(f * y, p, lowest, gradual)
            for x in values for y in values for f in [x] + [F(k) for k in range(1, 2**p)]), "exhaustive")

        # The decision of a whole sum: accumulated with rounding, and terms looked at only if it is small.
        numbers, count = random.Random(4), {"passed": 0, "fallback accepts": 0, "fallback refuses": 0}
        good = True
        for _ in range(4000):
            a, b = ([numbers.choice((0, 1, -1)) * numbers.choice(values[-numbers.randint(20, n):]) for _ in range(4)]
                    for _ in range(2))
            terms = [(x, y, stored(x * y, p, lowest, gradual)) for x, y in zip(a, b)]
            s = F(0)
            for _, _, t in terms:
                s = stored(s + t, p, lowest, gradual)
            accepted = abs(s) >= len(terms) * tmin or all(not x or not y or abs(t) >= tmin for x, y, t in terms)
            smallest = [min((abs(x) for x in t if x), default=None) for t in (a, b)]
            if None in smallest or stored(smallest[0] * smallest[1], p, lowest, gradual) >= tmin:
                good &= accepted
                count["passed"] += 1
            else:  # the evaluation with single tests decides
                count["fallback accepts" if accepted else "fallback refuses"] += 1
        check(f"ERI-EQ-007 {name}: 4000 rounded sums, a passed test never admits what the rule refuses",
              good and count["passed"] > 100 and count["fallback refuses"] > 0)
        check(f"{name}: the test also fails without need, so that the single tests must decide then",
              count["fallback accepts"] > 0, "control")


def zero_terms():
    """Signed zeros: a zero is the text "+0" or "-0". x + (-x) = +0, (+0) + (-0) = +0, (-0) + (-0) = -0, and a sum
    that is not zero but is rounded to zero keeps its sign."""
    p, lowest = 3, -6

    def add(a, b, gradual):
        x, y = (F(0) if isinstance(v, str) else v for v in (a, b))
        if x + y:
            r = stored(x + y, p, lowest, gradual)
            return r if r else "+0" if x + y > 0 else "-0"
        return "-0" if a == b == "-0" else "+0"

    def sums(values, gradual):
        """Every value that a sum can take that starts from +0."""
        reached, frontier = {"+0"}, {"+0"}
        while frontier:
            frontier = {add(s, t, gradual) for s in frontier for t in values if s != "-0"} - reached
            reached |= frontier
        return reached
    for gradual in (True, False):
        name = f"{'with' if gradual else 'without'} gradual underflow"
        positive = [v for v in positive_numbers(p, lowest, 0, gradual) if v >= admissible_size(p, lowest, gradual)]
        reached = sums([-v for v in positive] + ["-0", "+0"] + positive, gradual)
        check(f"ERI-EQ-110 {name}: a sum of zeros and admissible terms from +0 never becomes -0",
              "-0" not in reached and len(reached) > 20, "exhaustive")
        check(f"ERI-EQ-110 {name}: a term that is a zero of either sign changes nothing",
              all(add(s, z, gradual) == s for s in reached for z in ("+0", "-0")), "exhaustive")
    everything = positive_numbers(p, lowest, 0, True)
    check("with gradual underflow every term is allowed",
          "-0" not in sums([-v for v in everything] + everything, True), "exhaustive")
    x = F(2)**lowest
    check("without it, x and then -5x/4 with the smallest x give -0, which a later +0 changes",
          add(add("+0", x, False), -F(5, 4) * x, False) == "-0" and add("-0", "+0", False) == "+0", "control")


def main():
    images()
    both_matrices()
    trees()
    ordered()
    range_test()
    zero_terms()
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    print("All checks of SCF-TR-007 to SCF-TR-010, ERI-TR-004 and ERI-TR-005 hold")
    return 0


if __name__ == "__main__":
    sys.exit(main())
