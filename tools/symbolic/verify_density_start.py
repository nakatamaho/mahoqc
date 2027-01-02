#!/usr/bin/env python3
"""Verification of docs/derivations/scf/atomic-densities.md, ATD-TR-009 to ATD-TR-011.

Fractions of integers throughout: nothing is rounded and every difference must
vanish. Kinds of evidence:

  finite   exact, for the models run only. Not a proof for every size; the
           derivation is the general argument.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

Transformations (source -> target; assumptions ATD-AS-001 to ATD-AS-003, real functions):
ATD-TR-009  RHF-EQ-001, UHF-EQ-003 -> ATD-EQ-119, 120 -> ATD-EQ-011: energy of the first determinant
            from the start density, with the term of the open shell. The identity holds for all
            symmetric matrices; nested and not nested spin densities are run.
ATD-TR-010  ATD-EQ-121, 122 -> ATD-EQ-008, 012: the start density of a symmetric molecule is
            invariant for solid harmonics and for Cartesian functions, and so is its Fock matrix.
ATD-TR-011  ATD-EQ-009 -> ATD-EQ-010: number of electrons.

Usage: verify_density_start.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F

from verify_averaged_atom import combined, harmonic, mean, product, times, trace, transposed, turned

FAILURES = []


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


def symmetric(n, numbers, size=5):
    a = [[F(numbers.randint(-size, size), numbers.randint(1, 3)) for _ in range(n)] for _ in range(n)]
    return combined(a, transposed(a), 1)


def repulsion(n, numbers):
    """Random numbers with the eight permutations of ERI-EQ-005."""
    out = {}
    for i, j, x, y in itertools.product(range(n), repeat=4):
        if i >= j and x >= y and (i, j) >= (x, y):
            v = F(numbers.randint(-9, 9), numbers.randint(1, 4))
            for a, b in ((i, j), (j, i)):
                for c, d in ((x, y), (y, x)):
                    out[a, b, c, d] = out[c, d, a, b] = v
    return out


def maps(g, p):
    """J[p], K[p] of SCF-EQ-001."""
    n = len(p)
    j, k = ([[F(0)] * n for _ in range(n)] for _ in range(2))
    for (a, b, c, d), v in g.items():
        j[a][b] += v * p[c][d]
        k[a][c] += v * p[b][d]
    return j, k


def paired(g, p):
    j, k = maps(g, p)
    return combined(j, k, F(-1, 2))


# ---- ATD-TR-009 -----------------------------------------------------------------------------
def first_energy():
    for seed, kind in enumerate(("nested", "general", "nested", "equal")):
        numbers, n = random.Random(40 + seed), 4
        h, g, p0 = symmetric(n, numbers), repulsion(n, numbers), symmetric(n, numbers)
        if kind == "general":
            pa, pb = symmetric(n, numbers), symmetric(n, numbers)
        else:
            columns = [[F(numbers.randint(-3, 3)) for _ in range(n)] for _ in range(3)]
            outer = [[[x * y for y in c] for x in c] for c in columns]
            pb = combined(outer[0], outer[1], 1)
            pa = pb if kind == "equal" else combined(pb, outer[2], 1)
        d1, m = combined(pa, pb, 1), combined(pa, pb, -1)
        j = maps(g, d1)[0]
        # UHF-EQ-003
        energy = trace(d1, h) + trace(d1, j) / 2 - sum(trace(p, maps(g, p)[1]) for p in (pa, pb)) / 2
        start = trace(p0, h) + trace(p0, paired(g, p0)) / 2
        f0, delta = combined(h, paired(g, p0), 1), combined(d1, p0, -1)
        closed = start + trace(delta, f0) + trace(delta, paired(g, delta)) / 2
        term = trace(m, maps(g, m)[1]) / 4
        check(f"ATD-EQ-011, {kind} spin densities", energy == closed - term)
        if kind != "equal":
            check(f"{kind} spin densities without the term of the open shell", energy != closed, "control")
        else:
            check("equal spin densities need no such term", term == 0)
    g = {(0, 0, 0, 0): F(1)}
    one = [[F(1)]]
    check("one electron in one function: the term is a quarter of its repulsion with itself",
          trace(one, paired(g, one)) / 2 == F(1, 4) == trace(one, maps(g, one)[1]) / 4)


# ---- ATD-TR-010 and 011 ---------------------------------------------------------------------
def action(shells, where, q, kind):
    """T_g of SYM-EQ-006 in functions that are not normalized: rational harmonics or monomials.
    shells: (nucleus, l, number of the radial function); where: image of each nucleus."""
    labels, inverse_q = [], q  # q is its own inverse
    for s in shells:
        labels += [(*s, c) for c in components(s[1], kind)]
    place = {x: i for i, x in enumerate(labels)}
    t = [[F(0)] * len(labels) for _ in labels]
    for (nucleus, l, number, c), column in place.items():
        if kind == "harmonic":
            image = turned(harmonic(l, c)[0], inverse_q)
            parts = {m: harmonic(l, m)[1] * mean(times(harmonic(l, m)[0], image)) for m in components(l, kind)}
        else:
            image = turned({c: F(1)}, inverse_q)
            parts = {m: image.get(m, F(0)) for m in components(l, kind)}
        for m, v in parts.items():
            t[place[where[nucleus], l, number, m]][column] = v
    return labels, t


def components(l, kind):
    if kind == "harmonic":
        return list(range(l, -l - 1, -1))
    return [(x, y, l - x - y) for x in range(l, -1, -1) for y in range(l - x, -1, -1)]


def start_density(labels, rho, kind):
    """ATD-EQ-009 with the blocks of ATD-EQ-003 or ATD-EQ-008. rho: for each nucleus and l."""
    def angular(l, a, b):
        if kind == "harmonic":
            return harmonic(l, a)[1] * (a == b)
        return sum(w * s.get(a, 0) * s.get(b, 0) for s, w in (harmonic(l, m) for m in range(-l, l + 1)))
    return [[rho[x[0]][x[1]][x[2]][y[2]] * angular(x[1], x[3], y[3]) if x[:2] == y[:2] else F(0)
             for y in labels] for x in labels]


def transformed(g, t):
    """(ij|xy) with every index carried by t, one index at a time."""
    n = len(t)
    for position in range(4):
        out = {}
        for key, v in g.items():
            for i in range(n):
                factor = t[key[position]][i]
                if factor:
                    new = key[:position] + (i,) + key[position + 1:]
                    out[new] = out.get(new, 0) + v * factor
        g = {k: v for k, v in out.items() if v}
    return g


def symmetry():
    # A mirror plane with the normal (1, 2, 2)/3. Nuclei 0 and 1 are exchanged, nucleus 2 stays.
    normal = (F(1, 3), F(2, 3), F(2, 3))
    q = [[F(i == j) - 2 * normal[i] * normal[j] for j in range(3)] for i in range(3)]
    where = {0: 1, 1: 0, 2: 2}
    light, heavy = {0: [[F(3, 5)]]}, {0: [[F(2), F(1, 3)], [F(1, 3), F(1)]], 1: [[F(4, 3)]], 2: [[F(1, 5)]]}
    rho = {0: light, 1: light, 2: heavy}
    shells = [(a, l, i) for a in range(3) for l in rho[a] for i in range(len(rho[a][l]))]
    for kind in ("harmonic", "monomial"):
        labels, t = action(shells, where, q, kind)
        p0 = start_density(labels, rho, kind)
        check(f"{kind} functions with an occupied d shell: the start density is invariant",
              product(product(t, p0), transposed(t)) == p0)
        check(f"{kind} functions: the action is an involution",
              product(t, t) == [[F(i == j) for j in range(len(t))] for i in range(len(t))])
        other = start_density(labels, {**rho, 1: {0: [[F(1, 2)]]}}, kind)
        check(f"{kind} functions: different densities on equivalent nuclei", product(product(t, other), transposed(t))
              != other, "control")
    d = [i for i, x in enumerate(labels) if x[1] == 2]
    # The normalized functions xy, xz, yz have the squared factor 3 of GBS-EQ-006.
    one = [[F(i == j and i in d) * (1 if 2 in labels[i][3] else 3) for j in range(len(labels))]
           for i in range(len(labels))]
    check("Cartesian d functions: equal occupation of the six normalized functions is not invariant",
          product(product(t, one), transposed(t)) != one, "control")

    shells = [s for s in shells if s[1] < 2]
    labels, t = action(shells, where, q, "harmonic")
    numbers = random.Random(3)
    h, g = symmetric(len(labels), numbers), repulsion(len(labels), numbers)
    h = combined(h, product(product(transposed(t), h), t), 1)  # means over the group
    image = transformed(g, t)
    g = {k: g.get(k, 0) + image.get(k, 0) for k in set(g) | set(image)}
    p0 = start_density(labels, rho, "harmonic")
    f0 = combined(h, paired(g, p0), 1)
    check("ATD-EQ-012: the Fock matrix of the start density is invariant",
          product(product(transposed(t), f0), t) == f0)


def electrons():
    numbers = random.Random(9)
    sizes, n = (2, 3, 1), 6
    s, p0, total = symmetric(n, numbers), [[F(0)] * n for _ in range(n)], F(0)
    first = 0
    for size in sizes:
        block = symmetric(size, numbers)
        for i, j in itertools.product(range(size), repeat=2):
            p0[first + i][first + j] = block[i][j]
            total += block[i][j] * s[first + j][first + i]
        first += size
    check("ATD-EQ-010: only the overlap inside the atoms counts", trace(p0, s) == total)
    overlap = F(1, 3)
    metric, one = [[F(1), overlap], [overlap, F(1)]], [[F(2), F(0)], [F(0), F(2)]]
    squared = product(product(one, metric), one)
    check("two overlapping closed shells: twice the density is not reproduced",
          squared != [[2 * x for x in row] for row in one], "control")
    # Eigenvalues n (1 +- s) of the density in an orthonormal basis: trace and determinant of P S.
    ps = product(one, metric)
    check("their occupations are 2(1+s) and 2(1-s)", ps[0][0] + ps[1][1] == 2 * (1 + overlap) + 2 * (1 - overlap)
          and ps[0][0] * ps[1][1] - ps[0][1] * ps[1][0] == 4 * (1 + overlap) * (1 - overlap))


def main():
    first_energy()
    symmetry()
    electrons()
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    print("All checks of ATD-TR-009 to ATD-TR-011 hold")
    return 0


if __name__ == "__main__":
    sys.exit(main())
