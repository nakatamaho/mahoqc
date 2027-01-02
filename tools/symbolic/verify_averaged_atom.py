#!/usr/bin/env python3
"""Verification of docs/derivations/scf/atomic-densities.md, ATD-TR-001 to ATD-TR-008.

Fractions of integers throughout: nothing is rounded and every difference must
vanish. Kinds of evidence:

  identity exact, for every function or number named, as polynomials or for all
           integers of a range.
  finite   exact, for the models run only. Not a proof for every size; the
           derivation is the general argument.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

The angular parts are integrals of polynomials over the unit sphere, made from
the monomials of GBS-EQ-009. The radial parts of the atom are free numbers with
the permutations of radial integrals, so that nothing rests on the closed forms,
which are checked apart.

Transformations (source -> target; assumptions ATD-AS-001 to ATD-AS-003, real functions):
ATD-TR-001  GBS-EQ-005, 009, 011 -> ATD-EQ-101, 102: radial function, harmonics, normalization.
ATD-TR-002  ATD-EQ-103, 104 -> ATD-EQ-003: density and density matrix do not change in a rotation.
ATD-TR-003  SCF-EQ-001, RHF-EQ-001 -> ATD-EQ-004 to 006, 105, 106: blocks of the Fock matrix, energy,
            Fock matrix as the derivative at fractional occupations, rotation of two radial functions.
ATD-TR-004  ATD-EQ-107, 108 -> ATD-EQ-109, 110: Coulomb and exchange in radial form.
ATD-TR-005  ATD-EQ-112: squares of the 3j symbols against integrals of Legendre polynomials.
ATD-TR-006  ATD-EQ-111 -> ATD-EQ-113 to 115: radial integrals in closed form.
ATD-TR-007  ATD-EQ-116 to 118: average of a configuration and terms of p^n by enumeration of determinants;
            operator of the open shell from the derivative of the energy.
ATD-TR-008  ATD-EQ-001, 002: filling rule and placed electrons for Z = 1 to 118.

Usage: verify_averaged_atom.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F
from math import comb, factorial

FAILURES = []


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


# ---- polynomials in x, y, z: {(i, j, k): coefficient} ---------------------------------------
def times(a, b):
    out = {}
    for s, u in a.items():
        for t, v in b.items():
            key = (s[0] + t[0], s[1] + t[1], s[2] + t[2])
            out[key] = out.get(key, 0) + u * v
    return {k: v for k, v in out.items() if v}


def plus(a, b, factor=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + factor * v
    return {k: v for k, v in out.items() if v}


def power(a, n):
    out = {(0, 0, 0): F(1)}
    for _ in range(n):
        out = times(out, a)
    return out


def odd(n):
    """(2n - 1)!!"""
    value = 1
    for i in range(1, n + 1):
        value *= 2 * i - 1
    return value


def mean(a):
    """Average over the unit sphere."""
    total = F(0)
    for (i, j, k), v in a.items():
        if not (i % 2 or j % 2 or k % 2):
            i, j, k = i // 2, j // 2, k // 2
            total += F(v) * odd(i) * odd(j) * odd(k) / odd(i + j + k + 1)
    return total


def value(a, r):
    return sum(v * r[0]**i * r[1]**j * r[2]**k for (i, j, k), v in a.items())


R2 = {(2, 0, 0): F(1), (0, 2, 0): F(1), (0, 0, 2): F(1)}


def harmonic(l, m):
    """S_lm / N^S_lm of GBS-EQ-009, rational, and (2l+1) (N^S_lm)^2 with N^S of GBS-EQ-010."""
    a, out = abs(m), {}
    for t in range((l - a) // 2 + 1):
        for u in range(t + 1):
            for k in range(0 if m >= 0 else 1, a + 1, 2):
                c = F(-1, 4)**t * comb(l, t) * comb(l - t, a + t) * comb(t, u) * comb(a, k) * (-1)**(k // 2)
                key = (2 * t - 2 * u + a - k, 2 * u + k, l - 2 * t - a)
                out[key] = out.get(key, 0) + c
    norm = F(2 * factorial(l + a) * factorial(l - a), (2 if m == 0 else 1) * (2**a * factorial(l))**2)
    return {k: v for k, v in out.items() if v}, (2 * l + 1) * norm


def legendre(l):
    """Coefficients of P_l, lowest power first."""
    a, b = [F(1)], [F(0), F(1)]
    if l == 0:
        return a
    for n in range(1, l):
        c = [F(0)] + [F(2 * n + 1, n + 1) * x for x in b]
        for i, x in enumerate(a):
            c[i] -= F(n, n + 1) * x
        a, b = b, c
    return b


def three_j(l, k, m):
    """Square of the 3j symbol with zero projections, ATD-EQ-112."""
    s = l + k + m
    if s % 2 or k < abs(l - m) or k > l + m:
        return F(0)
    f, g = factorial, s // 2
    return F(f(s - 2 * l) * f(s - 2 * k) * f(s - 2 * m), f(s + 1)) * F(f(g), f(g - l) * f(g - k) * f(g - m))**2


# ---- matrices -------------------------------------------------------------------------------
def product(a, b):
    return [[sum(x * y for x, y in zip(row, column)) for column in zip(*b)] for row in a]


def transposed(a):
    return [list(row) for row in zip(*a)]


def inverse(a):
    n = len(a)
    m = [list(row) + [F(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        p = next(r for r in range(i, n) if m[r][i])
        m[i], m[p] = m[p], m[i]
        m[i] = [x / m[i][i] for x in m[i]]
        for r in range(n):
            if r != i and m[r][i]:
                m[r] = [x - m[r][i] * y for x, y in zip(m[r], m[i])]
    return [row[n:] for row in m]


def trace(a, b):
    return sum(x * y for p, q in zip(a, transposed(b)) for x, y in zip(p, q))


# ---- ATD-TR-001 and 002 ---------------------------------------------------------------------
def functions():
    for l in range(7):
        parts = [harmonic(l, m) for m in range(-l, l + 1)]
        check(f"l = {l}: the functions of ATD-EQ-101 are orthonormal on the sphere", all(
            mean(times(a, b)) * w == (i == j)
            for i, (a, w) in enumerate(parts) for j, (b, _) in enumerate(parts)), "identity")
        total = {}
        for a, w in parts:
            total = plus(total, times(a, a), w)
        check(f"l = {l}: ATD-EQ-103, sum of the squares is (2l+1) r^(2l)",
              total == {k: (2 * l + 1) * v for k, v in power(R2, l).items()}, "identity")
        # Squares of both sides of ATD-EQ-102 over the common factor pi^(-1/2) 2^(3/2) xi^(l+3/2):
        # N_l(xi)^2 4 pi/(2l+1) from GBS-EQ-005, and 2 (2 xi)^(l+3/2)/Gamma(l+3/2).
        ours = F(2 * 2**l * 2**(l + 1), odd(l + 1))
        check(f"l = {l}: ATD-EQ-102, normalization of the radial function",
              F(4**l * 4, odd(l) * (2 * l + 1)) == ours, "identity")


def rotation(numbers):
    """A rational rotation from a quaternion, times the inversion in half of the cases."""
    a, b, c, d = [F(numbers.randint(-3, 3)) for _ in range(3)] + [F(numbers.randint(1, 3))]
    n, sign = a * a + b * b + c * c + d * d, numbers.choice((1, -1))
    q = [[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
         [2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)],
         [2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d]]
    return [[sign * x / n for x in row] for row in q]


def turned(a, q):
    """a(Q^T r)"""
    linear = [{tuple(int(i == k) for i in range(3)): q[k][j] for k in range(3) if q[k][j]} for j in range(3)]
    out = {}
    for exponents, v in a.items():
        term = {(0, 0, 0): F(v)}
        for j, n in enumerate(exponents):
            term = times(term, power(linear[j], n))
        out = plus(out, term)
    return out


def invariance(numbers):
    for l in range(4):
        parts = [harmonic(l, m) for m in range(-l, l + 1)]
        good = True
        for _ in range(2):
            q = rotation(numbers)
            d = [[w * mean(times(b, turned(a, q))) for a, _ in parts] for b, w in parts]
            # In functions that are not normalized the matrix 1 of the components is diag(w).
            scaled = [[x * w for x, (_, w) in zip(row, parts)] for row in d]
            good &= product(scaled, transposed(d)) == [[w * (i == j) for j in range(len(parts))]
                                                       for i, (_, w) in enumerate(parts)]
        check(f"l = {l}: ATD-EQ-104, equal occupation of all components does not change", good)
    parts = [harmonic(1, m) for m in (-1, 0, 1)]
    q = [[F(3, 5), F(-4, 5), F(0)], [F(4, 5), F(3, 5), F(0)], [F(0), F(0), F(1)]]
    d = [[w * mean(times(b, turned(a, q))) for a, _ in parts] for b, w in parts]
    one = [[F(0)] * 3 for _ in range(3)]
    one[2][2] = F(1)
    check("one occupied component changes", product(product(d, one), transposed(d)) != one, "control")
    point, other = [F(1, 2), F(-2, 3), F(3, 4)], [F(2), F(1, 3), F(-1, 5)]
    dot = sum(x * y for x, y in zip(point, other))
    squares = sum(x * x for x in point) * sum(x * x for x in other)
    check("addition theorem used for ATD-EQ-107, l up to 6, at one pair of points", all(
        sum(w * value(a, point) * value(a, other) for a, w in (harmonic(l, m) for m in range(-l, l + 1)))
        == (2 * l + 1) * sum(c * dot**i * squares**((l - i) // 2) for i, c in enumerate(legendre(l)) if c)
        for l in range(7)))


# ---- the atom: ATD-TR-003 and 004 -----------------------------------------------------------
SHELLS = (0, 0, 1, 1, 2)  # angular momenta of the radial functions


class Atom:
    """Shells s, s, p, p, d with free radial numbers. The functions are u_a/r times the rational
    harmonic; their overlap is S^l / w_m, so that no square root occurs."""

    def __init__(self, seed):
        self.numbers = numbers = random.Random(seed)
        self.parts = {l: [harmonic(l, m) for m in range(l, -l - 1, -1)] for l in set(SHELLS)}
        self.index = [(a, l, m) for a, l in enumerate(SHELLS) for m in range(2 * l + 1)]
        self.size = len(self.index)
        self.w = [self.parts[l][m][1] for _, l, m in self.index]
        self.kept, self.angular = {}, {}
        self.c, self.s, self.h = {}, {}, {}
        for l in sorted(set(SHELLS)):
            n = SHELLS.count(l)
            while True:
                c = [[F(numbers.randint(-3, 3)) for _ in range(n)] for _ in range(n)]
                if n == 1 and c[0][0] or n == 2 and c[0][0] * c[1][1] != c[0][1] * c[1][0]:
                    break
            inv = inverse(c)
            self.c[l], self.s[l] = c, product(transposed(inv), inv)  # c^T S c = 1
            h = [[F(numbers.randint(-5, 5)) for _ in range(n)] for _ in range(n)]
            self.h[l] = [[h[i][j] + h[j][i] for j in range(n)] for i in range(n)]

    def radial(self, k, a, c, b, d):
        """R^k(ac; bd): a free number for each class under the permutations."""
        key = (k, tuple(sorted((tuple(sorted((a, c))), tuple(sorted((b, d)))))))
        if key not in self.kept:
            self.kept[key] = F(self.numbers.randint(1, 60), self.numbers.randint(1, 7))
        return self.kept[key]

    def coupling(self, k, one, two):
        """<S_one S_q(k)> for all q, with the rational harmonics."""
        key = (k, one, two)
        if key not in self.angular:
            pair = times(self.parts[one[0]][one[1]][0], self.parts[two[0]][two[1]][0])
            self.angular[key] = [mean(times(pair, harmonic(k, q)[0])) for q in range(-k, k + 1)]
        return self.angular[key]

    def repulsion(self, i, j, x, y):
        """(ij|xy): P_k of the angle between the electrons by the addition theorem."""
        (a, l1, m1), (b, l2, m2), (c, l3, m3), (d, l4, m4) = (self.index[n] for n in (i, j, x, y))
        total = F(0)
        for k in range(max(abs(l1 - l2), abs(l3 - l4)), min(l1 + l2, l3 + l4) + 1):
            one, two = self.coupling(k, (l1, m1), (l2, m2)), self.coupling(k, (l3, m3), (l4, m4))
            angle = sum(harmonic(k, q)[1] * u * v for q, u, v in zip(range(-k, k + 1), one, two) if u and v)
            if angle:
                total += angle / (2 * k + 1) * self.radial(k, a, b, c, d)
        return total

    def tensor(self):
        n, self.full = self.size, {}
        for i, j, x, y in itertools.product(range(n), repeat=4):
            if i >= j and x >= y and (i, j) >= (x, y):
                v = self.repulsion(i, j, x, y)
                if v:
                    for a, b in ((i, j), (j, i)):
                        for c, d in ((x, y), (y, x)):
                            self.full[a, b, c, d] = self.full[c, d, a, b] = v

    def two_electron(self, p):
        """G = J - K/2 by SCF-EQ-001, in the functions that are not normalized."""
        n = self.size
        j, k = ([[F(0)] * n for _ in range(n)] for _ in range(2))
        for (a, b, c, d), v in self.full.items():
            j[a][b] += v * p[c][d]
            k[a][c] += v * p[b][d]
        return [[x - y / 2 for x, y in zip(u, v)] for u, v in zip(j, k)]

    def expand(self, radial, density=True):
        """The matrix with the blocks radial^l times 1: density (w_m) or operator (1/w_m)."""
        first = {l: SHELLS.index(l) for l in set(SHELLS)}
        return [[self.entry(radial, i, j, first, density) for j in range(self.size)] for i in range(self.size)]

    def entry(self, radial, i, j, first, density):
        (a, l1, m1), (b, l2, m2) = self.index[i], self.index[j]
        if (l1, m1) != (l2, m2):
            return F(0)
        return radial[l1][a - first[l1]][b - first[l2]] * (self.w[i] if density else 1 / self.w[i])

    def blocks(self, matrix):
        """ATD-EQ-004: means of the diagonal blocks, and whether nothing else is there."""
        first = {l: SHELLS.index(l) for l in set(SHELLS)}
        out = {}
        for l in set(SHELLS):
            n = SHELLS.count(l)
            out[l] = [[F(0)] * n for _ in range(n)]
        for i, (a, l, m) in enumerate(self.index):
            for j, (b, l2, m2) in enumerate(self.index):
                if (l, m) == (l2, m2):
                    out[l][a - first[l]][b - first[l]] += self.w[i] * matrix[i][j] / (2 * l + 1)
        return out, self.expand(out, density=False) == matrix

    def density(self, n, divide=True):
        """rho^l of ATD-EQ-003."""
        return {l: [[sum(n[l][i] * self.c[l][a][i] * self.c[l][b][i] for i in range(len(n[l])))
                     / (2 * l + 1 if divide else 1) for b in range(SHELLS.count(l))]
                    for a in range(SHELLS.count(l))] for l in n}

    def radial_matrices(self, rho):
        """J^l, K^l of ATD-EQ-109, 110."""
        where = {l: [a for a, x in enumerate(SHELLS) if x == l] for l in set(SHELLS)}
        j, k = {}, {}
        for l, mine in where.items():
            j[l] = [[sum((2 * m + 1) * rho[m][x][y] * self.radial(0, a, b, c, d) for m, others in where.items()
                         for x, c in enumerate(others) for y, d in enumerate(others)) for b in mine] for a in mine]
            k[l] = [[sum((2 * m + 1) * rho[m][x][y] * three_j(l, q, m) * self.radial(q, a, c, b, d)
                         for m, others in where.items() for x, c in enumerate(others) for y, d in enumerate(others)
                         for q in range(abs(l - m), l + m + 1, 2)) for b in mine] for a in mine]
        return j, k


def combined(a, b, factor):
    return [[x + factor * y for x, y in zip(u, v)] for u, v in zip(a, b)]


def atom():
    model = Atom(23)
    model.tensor()
    n = {0: [F(2), F(5, 4)], 1: [F(6), F(1)], 2: [F(3)]}
    rho = model.density(n)
    p, h = model.expand(rho), model.expand(model.h, density=False)
    metric = model.expand(model.s, density=False)
    check("trace of the density with the overlap is the number of electrons",
          trace(p, metric) == sum(map(sum, n.values())))
    g = model.two_electron(p)
    fock = combined(h, g, 1)
    blocks, clean = model.blocks(fock)
    check("ATD-EQ-004: the Fock matrix has equal blocks for all components and nothing else", clean)
    lopsided = [[x * (model.index[i][2] == 0) for x in row] for i, row in enumerate(p)]
    lopsided = [[lopsided[i][j] * (model.index[j][2] == 0) for j in range(model.size)] for i in range(model.size)]
    check("a density with one occupied component gives another form",
          not model.blocks(model.two_electron(lopsided))[1], "control")

    j, k = model.radial_matrices(rho)
    check("ATD-EQ-109, 110: Coulomb and exchange in radial form equal the full sums", all(
        blocks[l] == combined(combined(model.h[l], j[l], 1), k[l], F(-1, 2)) for l in blocks))
    wrong = model.density(n, divide=False)
    check("occupation not divided by 2l+1", trace(model.expand(wrong), metric) != sum(map(sum, n.values())), "control")

    def energy(x):
        return trace(x, h) + trace(x, model.two_electron(x)) / 2
    radial = sum((2 * l + 1) * trace(rho[l], combined(combined(model.h[l], j[l], F(1, 2)), k[l], F(-1, 4)))
                 for l in rho)
    check("ATD-EQ-006: energy in radial form", energy(p) == radial)

    numbers = random.Random(5)
    change = [[F(numbers.randint(-4, 4)) for _ in range(model.size)] for _ in range(model.size)]
    change = combined(change, transposed(change), 1)
    check("ATD-EQ-105: the Fock matrix is the derivative of the energy at fractional occupations",
          (energy(combined(p, change, 1)) - energy(combined(p, change, -1))) / 2 == trace(fock, change))

    good = True
    for l, (i, x) in itertools.product((0, 1), ((0, 1), (1, 0))):
        ci, cj = ([row[q] for row in model.c[l]] for q in (i, x))
        cross = [[a * d + b * c for c, d in zip(ci, cj)] for a, b in zip(ci, cj)]
        step = {m: [[F(0)] * SHELLS.count(m) for _ in range(SHELLS.count(m))] for m in rho}
        step[l] = [[(n[l][i] - n[l][x]) * v / (2 * l + 1) for v in row] for row in cross]
        slope = sum(a * b * v for a, row in zip(ci, blocks[l]) for b, v in zip(cj, row))
        good &= trace(fock, model.expand(step)) == 2 * (n[l][i] - n[l][x]) * slope
    check("ATD-EQ-106: derivative for the rotation of two radial functions, sign included", good)
    average_operator(model)


def average_operator(model):
    """ATD-EQ-117: a closed and an open p shell, 6 and 2 electrons, mean energy plus a multiple of F^2."""
    count, multiple, closed, opened = 2, F(-3, 25), F(6), F(2)
    factor = F(6 * (count - 1), 5 * count)
    h, where = model.expand(model.h, density=False), [a for a, l in enumerate(SHELLS) if l == 1]

    def parts(ci, co):
        rho = {0: [[F(0)] * 2 for _ in range(2)], 2: [[F(0)]]}
        whole = {**rho, 1: [[(closed * ci[a] * ci[b] + opened * co[a] * co[b]) / 3 for b in range(2)] for a in range(2)]}
        alone = {**rho, 1: [[opened * co[a] * co[b] / 3 for b in range(2)] for a in range(2)]}
        return model.expand(whole), model.expand(alone)

    def potential(co):
        return [[sum(model.radial(2, a, b, c, d) * co[x] * co[y] for x, c in enumerate(where)
                     for y, d in enumerate(where)) for b in where] for a in where]

    def energy(ci, co):
        p, po = parts(ci, co)
        f2 = sum(u * v * x for u, row in zip(co, potential(co)) for v, x in zip(co, row))
        return trace(p, h) + trace(p, model.two_electron(p)) / 2 \
            + (factor - 1) * trace(po, model.two_electron(po)) / 2 + multiple * f2
    ci, co = ([row[q] for row in model.c[1]] for q in (0, 1))

    def moved(t):
        return energy([x + t * y for x, y in zip(ci, co)], [y - t * x for x, y in zip(ci, co)])
    # The energy is a polynomial of degree four in t, so this difference is its derivative at zero.
    slope = (8 * (moved(1) - moved(-1)) - (moved(2) - moved(-2))) / 12
    p, po = parts(ci, co)
    f = model.blocks(combined(h, model.two_electron(p), 1))[0][1]
    fo = combined(f, model.blocks(model.two_electron(po))[0][1], factor - 1)
    fo = combined(fo, potential(co), 2 * multiple / count)
    difference = combined([[closed * x for x in row] for row in f], fo, -opened)
    expected = 2 * sum(a * b * x for a, row in zip(ci, difference) for b, x in zip(co, row))
    check("ATD-EQ-117: coupling of a closed and an open shell of the same l", slope == expected)
    plain = 2 * (closed - opened) * sum(a * b * x for a, row in zip(ci, f) for b, x in zip(co, row))
    check("one Fock matrix for both shells is not enough for the mean energy", slope != plain, "control")


# ---- ATD-TR-005 and 006 ---------------------------------------------------------------------
def legendre_integral(l, k, m):
    a, b, c = legendre(l), legendre(k), legendre(m)
    return sum(x * y * z / (i + j + n + 1) for i, x in enumerate(a) if x for j, y in enumerate(b) if y
               for n, z in enumerate(c) if z and (i + j + n) % 2 == 0)


def three_j_squares():
    cases = [(l, k, m) for l in range(7) for m in range(7) for k in range(13)]
    check("ATD-EQ-112 against half the integral of three Legendre polynomials, l, l' up to 6, k up to 12",
          all(three_j(*c) == legendre_integral(*c) for c in cases), "identity")
    check("sum rule of ATD-EQ-112 over l, weight 2l+1, is one", all(
        sum((2 * l + 1) * three_j(l, k, m) for l in range(k + m + 1)) == 1 for k in range(7) for m in range(7)),
          "identity")


def radial_integrals():
    zeta = F(7, 3)
    good = True
    for top in range(13):
        # inner(r) exp(-zeta r^2) is the integral of x^(2 top + 1) exp(-zeta x^2) from r to infinity.
        inner = {2 * j: F(factorial(top), 2 * factorial(j)) / zeta**(top - j + 1) for j in range(top + 1)}
        derivative = {}
        for e, v in inner.items():
            if e:
                derivative[e - 1] = derivative.get(e - 1, 0) + e * v
            derivative[e + 1] = derivative.get(e + 1, 0) - 2 * zeta * v
        good &= {e: v for e, v in derivative.items() if v} == {2 * top + 1: F(-1)}
    check("ATD-EQ-114: the inner integral, by its derivative, powers up to 25", good, "identity")

    def half(n):
        """Gamma(n + 1/2) / sqrt(pi)"""
        return F(odd(n), 2**n)
    good = True
    for la, lc, lb, ld in itertools.product(range(5), repeat=4):
        s, t = la + lc + 2, lb + ld + 2
        for k in range(max(abs(la - lc), abs(lb - ld)), min(la + lc, lb + ld) + 1, 2):
            if (la + lc + k) % 2 or (lb + ld + k) % 2:
                continue
            n, nn, x, y = (s - k - 2) // 2, (t + k) // 2, F(3, 2), F(5, 4)
            closed = F(1, 4) * sum(F(factorial(n), factorial(j)) * half(nn + j)
                                   / (x**(n - j + 1) * (x + y)**(nn + j)) for j in range(n + 1))
            # r2^t r2^k times the inner integral; over the real half line, without (pi/(x+y))^(1/2).
            powers = {t + k + 2 * j: F(factorial(n), 2 * factorial(j)) / x**(n - j + 1) for j in range(n + 1)}
            direct = sum(v * half(e // 2) / (2 * (x + y)**(e // 2)) for e, v in powers.items())
            good &= closed == direct and n >= 0 and s - k - 2 == 2 * n and t + k == 2 * nn
    check("ATD-EQ-114: the outer integral, angular momenta up to 4", good, "identity")

    good = True
    for l in range(7):
        a, b = F(5, 2), F(4, 7)
        p = a + b

        def moment(e):
            """Integral of r^e exp(-p r^2) for even e, over that of r^(2l+2)."""
            return half(e // 2) / p**(e // 2) / (half(l + 1) / p**(l + 1))
        # u = r^(l+1) exp(-a r^2): half of the integral of u_a' u_b' + l(l+1) u_a u_b / r^2.
        kinetic = ((l + 1)**2 + l * (l + 1)) * moment(2 * l) - 2 * (l + 1) * p * moment(2 * l + 2) \
            + 4 * a * b * moment(2 * l + 4)
        good &= kinetic / 2 == (2 * l + 3) * a * b / p
    check("ATD-EQ-113: kinetic energy over the overlap, l up to 6", good, "identity")


# ---- ATD-TR-007 -----------------------------------------------------------------------------
def configurations():
    """Mean energy of all determinants of an open shell l^n beside a closed s shell."""
    model = Atom(7)
    for l in (1, 2):
        shell = SHELLS.index(l)
        places = [i for i, (a, _, _) in enumerate(model.index) if a == shell]
        orbitals = [0] + places  # a closed s function first

        def pair(i, j):
            """(ii|jj) and (ij|ij) for normalized functions."""
            w = model.w[i] * model.w[j]
            return w * model.repulsion(i, i, j, j), w * model.repulsion(i, j, i, j)
        table = {(i, j): pair(i, j) for i in orbitals for j in orbitals}

        def bond(one, two):
            if one == two:
                return F(0)
            direct, exchange = table[one[0], two[0]]
            return direct - (exchange if one[1] == two[1] else 0)
        states, good, seen = [(i, spin) for i in places for spin in (0, 1)], True, False
        for n in range(1, len(states) + 1):
            total = F(0)
            for chosen in itertools.combinations(states, n):
                electrons = ((0, 0), (0, 1)) + chosen
                total += sum(bond(a, b) for a, b in itertools.combinations(electrons, 2))
            total /= comb(len(states), n)
            # The fractional functional and its part with the open shell alone.
            occupation = {0: F(2), **{i: F(n, 2 * l + 1) for i in places}}

            def functional(chosen):
                return sum(occupation[i] * occupation[j] * (table[i, j][0] - table[i, j][1] / 2)
                           for i in chosen for j in chosen) / 2
            factor = F(len(states) * (n - 1), (len(states) - 1) * n)
            good &= total == functional(orbitals) + (factor - 1) * functional(places)
            seen |= total != functional(orbitals)
        check(f"ATD-EQ-116: mean energy of all determinants of l^n, l = {l}, every n", good)
        check(f"l = {l}: the fractional functional alone is another number", seen, "control")
        if l == 1:
            f2 = model.radial(2, shell, shell, shell, shell)
            # Determinants with the largest spin projection span the lowest term.
            for n, doubly, singly, expected in ((2, 0, 2, F(-3, 25)), (3, 0, 3, F(-9, 25)), (4, 1, 2, F(-3, 25))):
                values = set()
                for closed in itertools.combinations(places, doubly):
                    rest = [i for i in places if i not in closed]
                    for alone in itertools.combinations(rest, singly):
                        chosen = [(i, s) for i in closed for s in (0, 1)] + [(i, 0) for i in alone]
                        values.add(sum(bond(a, b) for a, b in itertools.combinations(chosen, 2)))
                everything = list(itertools.combinations(states, n))
                average = sum(bond(a, b) for c in everything for a, b in itertools.combinations(c, 2)) / len(everything)
                check(f"ATD-EQ-118: lowest term of p^{n} is {expected} F^2 from the mean",
                      values == {average + expected * f2})


# ---- ATD-TR-008 -----------------------------------------------------------------------------
def filling():
    def rule(z):
        """ATD-EQ-001 as written, with the electrons that stand before a subshell."""
        shells = [(n, l) for n in range(1, 9) for l in range(n)]
        before = {s: sum(2 * (2 * t[1] + 1) for t in shells if (sum(t), t[0]) < (sum(s), s[0])) for s in shells}
        out = {}
        for s in shells:
            placed = min(2 * (2 * s[1] + 1), max(0, z - before[s]))
            out[s[1]] = out.get(s[1], 0) + placed
        return {l: v for l, v in out.items() if v}

    def sequential(z):
        """One electron after the other into the first subshell with room."""
        order, out = sorted((n + l, n, l) for n in range(1, 9) for l in range(n)), {}
        full = {}
        for _ in range(z):
            s = next(s for s in order if full.get(s, 0) < 2 * (2 * s[2] + 1))
            full[s] = full.get(s, 0) + 1
            out[s[2]] = out.get(s[2], 0) + 1
        return out
    check("ATD-EQ-001 places Z electrons, as one after the other does, Z = 1 to 118", all(
        rule(z) == sequential(z) and sum(rule(z).values()) == z for z in range(1, 119)), "identity")
    check("closed shells at 2, 10, 18, 36, 54", [rule(z) for z in (2, 10, 18, 36, 54)] == [
        {0: 2}, {0: 4, 1: 6}, {0: 6, 1: 12}, {0: 8, 1: 18, 2: 10}, {0: 10, 1: 24, 2: 20}], "identity")
    good = True
    for z in range(1, 119):
        for l, wanted in rule(z).items():
            size = 2 * (2 * l + 1)
            for k in range(7):
                placed = min(wanted, size * k)
                n = [min(size, max(0, placed - size * (i - 1))) for i in range(1, k + 1)]
                good &= sum(n) == placed and all(0 <= x <= size for x in n) and n == sorted(n, reverse=True)
                good &= sum(0 < x < size for x in n) <= 1
    check("ATD-EQ-002: occupations add up to the placed electrons, at most one is partial", good, "identity")


def main():
    functions()
    invariance(random.Random(11))
    atom()
    three_j_squares()
    radial_integrals()
    configurations()
    filling()
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    print("All checks of ATD-TR-001 to ATD-TR-008 hold")
    return 0


if __name__ == "__main__":
    sys.exit(main())
