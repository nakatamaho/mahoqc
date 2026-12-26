#!/usr/bin/env python3
"""Verification of docs/derivations/gradients/orbital-response.md, RSP-TR-001 to RSP-TR-008.

Fractions of integers throughout: nothing is rounded and every difference must
vanish. Kinds of evidence:

  finite   exact, for the models run only. Not a proof for every size; the
           derivation is the general argument.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

Models. S, h and the repulsion integrals over nonorthogonal functions are linear in one
parameter x, which stands for a nuclear coordinate; the parts linear in x are random. At
x = 0 the determinant is stationary for RHF or UHF, its canonical orbitals and the
eigenvectors of S are rational, and one or two eigenvectors of S may be dropped.

The reference does not contain a multiplier. The orbitals are expanded to first order in x:
their change follows from linear equations that state that the occupied-virtual and the
frozen-active block of the Fock matrix stay zero (one response calculation for each
coordinate, the way the multipliers avoid). The energies are then differentiated with
these orbitals and with the first-order change of the amplitudes, MP2-EQ-010. That the
orbitals stay in the space of the retained eigenvectors is checked from S C = C B alone,
since the formula and the reference both use the derivative of the eigenvectors.

Transformations (source -> target; assumptions RSP-AS-001 to RSP-AS-004, real orbitals):
RSP-TR-001  RSP-EQ-101, 102 -> RSP-EQ-002: derivative of the Lagrangian without the term of
            orthonormality along one random change of all coefficients, at arbitrary
            multipliers and for orbitals that are not stationary.
RSP-TR-002  RSP-EQ-104, 105 -> RSP-EQ-003, 004: the generalized matrix is symmetric.
RSP-TR-003  RSP-EQ-103 -> RSP-EQ-005: response matrix as the derivative of the Fock matrix; its
            product with a vector by one Fock build.
RSP-TR-004  RSP-EQ-106, 107 -> RSP-EQ-007, 008, 009: derivative of the energy for RHF, UHF, a frozen
            core and dropped overlap modes; one-electron operator alone. Controls: one
            changed factor or sign at a time.
RSP-TR-005  RSP-EQ-108 -> RSP-EQ-006, 010: closed shell against spin blocks, also at a residual.
RSP-TR-006  RSP-EQ-109 -> RSP-EQ-011: corrected energy, first order in a change of the orbitals;
            RHF also with equal turns of both spins and the closed-shell sum.
RSP-TR-007  RSP-EQ-007: Hartree-Fock limit at a residual. Control: the other convention.
            Antisymmetric part of the generalized matrix at a residual, for any multipliers.
RSP-TR-008  RSP-EQ-110: a singular response matrix, a determinant with an axial symmetry,
            operators with and without a projection on the null vector.

Usage: verify_orbital_response.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F

from verify_mp2_densities import four_index, slope, spin_blocks, spin_doubles, unrestricted
from verify_rohf_mp2 import (ALPHA, BETA, Model, closed_shell, congruent, lowest, orthogonal, random_repulsion, solve,
                             times, transposed, unit, zeros)

FAILURES = []
SPINS = (ALPHA, BETA)


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


# ---- small matrix algebra ----------------------------------------------------------------
def combine(*terms):
    """Sum of factor * matrix."""
    rows, columns = len(terms[0][1]), len(terms[0][1][0])
    return [[sum((c * a[i][j] for c, a in terms), F(0)) for j in range(columns)] for i in range(rows)]


def outer(c, d, e=None):
    """C D E^T, with E = C if it is not given."""
    return times(c, times(d, transposed(c if e is None else e)))


def trace(a, b):
    """Sum of a_mn b_mn"""
    return sum((x * y for p, q in zip(a, b) for x, y in zip(p, q)), F(0))


def symmetric(numbers, n, scale):
    a = zeros(n, n)
    for i, j in itertools.combinations_with_replacement(range(n), 2):
        a[i][j] = a[j][i] = F(numbers.randint(-3, 3), scale)
    return a


def columns(c, which):
    return [[row[p] for p in which] for row in c]


# ---- models over nonorthogonal functions ---------------------------------------------------
class Point:
    """Integrals at x = 0 and their derivatives, canonical orbitals c with AO rows, occupations n,
    levels e, frozen orbitals, the eigenvectors u and eigenvalues s of S, `kept` of them. `equal`: all
    retained eigenvalues are equal; those of dropped modes always are."""

    def __init__(self, inner, frozen, seed, dropped=0, only=("s", "h", "g"), equal=False):
        numbers = random.Random(seed)
        k, self.size = inner.k, inner.k + dropped
        size, self.n, self.e, self.frozen, self.k, self.kept = self.size, inner.n, inner.levels, frozen, k, k
        self.u = orthogonal(size, numbers)
        roots = [F(3, 4)] * k if equal else [F(1), F(3, 4), F(5, 4), F(4, 5), F(3, 2), F(2, 3)][:k]
        self.s = [r * r for r in roots] + [F(1, 50)] * dropped
        self.s0 = outer(self.u, [[self.s[i] if i == j else F(0) for j in range(size)] for i in range(size)])
        # Basis = (retained frame turned by a rational rotation | dropped eigenvectors) and its inverse.
        turn = orthogonal(k, numbers)
        frame = times(columns(self.u, range(k)), [[y / roots[i] for y in row] for i, row in enumerate(turn)])
        inverse = times(transposed(turn), [[y * roots[i] for y in row]
                                           for i, row in enumerate(transposed(columns(self.u, range(k))))])
        inverse += transposed(columns(self.u, range(k, size)))
        big_h, big_g = symmetric(numbers, size, 4), random_repulsion(size, numbers)
        for p, q in itertools.product(range(k), repeat=2):
            big_h[p][q] = inner.h[p][q]
        big_g.update(inner.g)
        self.h0, self.g0 = congruent(inverse, big_h), four_index(big_g, size, (inverse,) * 4)
        self.c = [times(frame, inner.frame[s]) for s in SPINS]
        zero = zeros(size, size)
        self.s1 = symmetric(numbers, size, 5) if "s" in only else zero
        self.h1 = symmetric(numbers, size, 3) if "h" in only else zero
        self.g1 = random_repulsion(size, numbers) if "g" in only else dict.fromkeys(self.g0, F(0))
        self.known = {}

    def once(self, name, function):
        """The value of a function that depends on this point only, kept."""
        if name not in self.known:
            self.known[name] = function()
        return self.known[name]

    def still(self):
        """The same determinant with integrals that do not change."""
        out = Point.__new__(Point)
        out.__dict__.update(self.__dict__)
        out.s1 = out.h1 = zeros(self.size, self.size)
        out.g1, out.known = dict.fromkeys(self.g0, F(0)), {}
        return out

    def active(self, s):
        return [i for i in range(self.n[s]) if i not in self.frozen[s]]

    def rotations(self, s):
        """Pairs (upper, lower): virtual-occupied, all occupied orbitals."""
        return [(a, i) for a in range(self.n[s], self.k) for i in range(self.n[s])]

    def cuts(self, s):
        return [(m, i) for m in self.frozen[s] for i in self.active(s)]


def coulomb(g, p):
    n = range(len(p))
    return [[sum((g[m, v, a, b] * p[a][b] for a in n for b in n if p[a][b]), F(0)) for v in n] for m in n]


def exchange(g, p):
    n = range(len(p))
    return [[sum((g[m, a, v, b] * p[a][b] for a in n for b in n if p[a][b]), F(0)) for v in n] for m in n]


def two_electron(g, p):
    """J[P^a + P^b] - K[P^s] for both spins."""
    j = coulomb(g, combine((1, p[0]), (1, p[1])))
    return [combine((1, j), (-1, exchange(g, q))) for q in p]


def determinant(c, n):
    return [outer(columns(c[s], range(n[s])), unit(n[s])) if n[s] else zeros(len(c[s]), len(c[s])) for s in SPINS]


def hartree_fock(h, g, p):
    fock = [combine((1, h), (1, w)) for w in two_electron(g, p)]
    return fock, F(1, 2) * sum((trace(p[s], combine((1, h), (1, fock[s]))) for s in SPINS), F(0))


# ---- reference: everything expanded to first order -------------------------------------------
class FirstOrder:
    """Orbitals c + x dc with C^T S C = 1 through first order. `moves`: antisymmetric rotations of each spin."""

    def __init__(self, point, moves):
        x, self.point = point, point
        self.dc = []
        for s in SPINS:
            c, half = x.c[s], congruent(x.c[s], x.s1)
            dc = times(c, combine((F(-1, 2), half), (1, moves[s])))
            # GRD-EQ-108: a retained eigenvector takes up a part of each dropped one.
            for d in range(x.kept, x.size):
                gone = columns(x.u, [d])
                for j in range(x.kept):
                    kept = columns(x.u, [j])
                    slope_ = times(transposed(gone), times(x.s1, kept))[0][0] / (x.s[j] - x.s[d])
                    dc = combine((1, dc), (slope_, times(gone, times(transposed(kept), c))))
            self.dc.append(dc)
        occupied = [columns(x.c[s], range(x.n[s])) for s in SPINS]
        change = [columns(self.dc[s], range(x.n[s])) for s in SPINS]
        self.p = determinant(x.c, x.n)
        self.dp = []
        for s in SPINS:
            half = times(change[s], transposed(occupied[s])) if x.n[s] else zeros(x.size, x.size)
            self.dp.append(combine((1, half), (1, transposed(half))))
        self.f = x.once("fock", lambda: hartree_fock(x.h0, x.g0, self.p)[0])
        first, second = x.once("fock of g1", lambda: two_electron(x.g1, self.p)), two_electron(x.g0, self.dp)
        self.df = [combine((1, x.h1), (1, first[s]), (1, second[s])) for s in SPINS]

    def leaves(self):
        """Largest element of U_d^T (S' C + S C' - C' B), B = (C^T C)^-1 C^T S C: the part in the dropped modes of the
        derivative of S C = C B, which says that the columns span an invariant space of S. No eigenvalue is used."""
        x, worst = self.point, F(0)
        gone = transposed(columns(x.u, range(x.kept, x.size)))
        for s in SPINS:
            c, dc = x.c[s], self.dc[s]
            metric, action = times(transposed(c), c), congruent(c, x.s0)
            b = transposed([solve(metric, column) for column in transposed(action)])
            defect = times(gone, combine((1, times(x.s1, c)), (1, times(x.s0, dc)), (-1, times(dc, b))))
            worst = max([worst] + [abs(y) for row in defect for y in row])
        return worst

    def mo_change(self, s):
        """Change of C^T F C"""
        c, half = self.point.c[s], times(transposed(self.dc[s]), times(self.f[s], self.point.c[s]))
        return combine((1, half), (1, transposed(half)), (1, congruent(c, self.df[s])))

    def reference_slope(self):
        x = self.point
        return F(1, 2) * sum((trace(self.dp[s], combine((1, x.h0), (1, self.f[s])))
                              + trace(self.p[s], combine((1, x.h1), (1, self.df[s]))) for s in SPINS), F(0))

    def correlation_slope(self):
        """Derivative of MP2-EQ-011 with that of the amplitudes from MP2-EQ-010, spatial spin blocks."""
        x, total = self.point, F(0)
        hol, vir, t = spin_doubles(x.g0, x.size, x.c, x.n, x.e, x.frozen)
        df = [self.mo_change(s) for s in SPINS]
        for s, u, weight in ((0, 0, F(1, 4)), (1, 1, F(1, 4)), (0, 1, F(1))):
            if not t[s, u]:
                continue
            which = (hol[s], vir[s], hol[u], vir[u])
            c, dc = ([columns(m[w], part) for w, part in zip((s, s, u, u), which)] for m in (x.c, self.dc))
            v = four_index(x.g0, x.size, c)
            dv = four_index(x.g1, x.size, c)
            for place in range(4):
                one = four_index(x.g0, x.size, c[:place] + [dc[place]] + c[place + 1:])
                dv = {key: y + one[key] for key, y in dv.items()}
            at = [{p: q for q, p in enumerate(part)} for part in which]

            def anti(w, i, j, a, b):  # for equal spins the two pairs of index lists are the same
                i, a, j, b = at[0][i], at[1][a], at[2][j], at[3][b]
                return w[i, a, j, b] - (w[i, b, j, a] if s == u else 0)

            y = t[s, u]
            for (i, j, a, b), value in y.items():
                move = (sum((df[s][i][l] * y[l, j, a, b] for l in hol[s]), F(0)) + sum((df[u][j][l] * y[i, l, a, b] for l in hol[u]), F(0))
                        - sum((df[s][a][q] * y[i, j, q, b] for q in vir[s]), F(0)) - sum((df[u][b][q] * y[i, j, a, q] for q in vir[u]), F(0)))
                dt = (anti(dv, i, j, a, b) - move) / (x.e[s][i] + x.e[u][j] - x.e[s][a] - x.e[u][b])
                total += weight * (dt * anti(v, i, j, a, b) + value * anti(dv, i, j, a, b))
        return total


def follow(x, numbers, fixed=None):
    """The first-order family along which the determinant stays stationary (unless its occupied-virtual rotations
    are `fixed`) and the frozen orbitals stay uncoupled. Rotations inside the spaces are arbitrary."""
    base = [zeros(x.k, x.k) for _ in SPINS]

    def put(moves, s, r, p, y):
        moves[s][r][p] += y
        moves[s][p][r] -= y

    for s in SPINS:
        for space in (x.active(s), range(x.n[s], x.k), x.frozen[s]):
            for p, q in itertools.combinations(space, 2):
                put(base, s, p, q, F(numbers.randint(-2, 2), 3))
        for (a, i), y in (fixed or [{}, {}])[s].items():
            put(base, s, a, i, y)
    unknown = [(s, r, p) for s in SPINS for r, p in (x.cuts(s) if fixed else x.rotations(s) + x.cuts(s))]

    def defects(moves):
        change = [FirstOrder(x, moves).mo_change(s) for s in SPINS] if unknown else []
        return [change[s][r][p] for s, r, p in unknown]

    start, rows = defects(base), []
    for s, r, p in unknown:
        trial = [[list(row) for row in m] for m in base]
        put(trial, s, r, p, F(1))
        rows.append([a - b for a, b in zip(defects(trial), start)])
    for (s, r, p), y in zip(unknown, solve(transposed(rows), [-y for y in start]) if unknown else []):
        put(base, s, r, p, y)
    return FirstOrder(x, base)


# ---- the equations of docs/formulation/gradients/orbital-response.md ---------------------------
class Response:
    """Spin blocks. `change` replaces a factor by another one, for the controls."""

    def __init__(self, x, change=None, extra=None):
        w = lambda name: (change or {}).get(name, F(1))
        self.x, k = x, x.k
        self.unrelaxed, theta, self.t = x.once("densities", lambda: spin_blocks(x.g0, x.size, x.c, x.n, x.e, x.frozen))
        self.theta = theta
        self.d = d = [[list(row) for row in m] for m in self.unrelaxed]
        self.p = determinant(x.c, x.n)
        self.fock = x.once("fock", lambda: hartree_fock(x.h0, x.g0, self.p)[0])
        th = [times(transposed(x.c[s]), theta[s]) for s in SPINS]
        for s in SPINS:  # RSP-EQ-003
            for m, i in x.cuts(s):
                d[s][m][i] = d[s][i][m] = w("cut") * th[s][m][i] / (2 * (x.e[s][i] - x.e[s][m]))
        g = self.fock_like(d)
        self.pairs = [(s, a, i) for s in SPINS for a, i in x.rotations(s)]
        self.y = [F(1, 2) * (w("y_ia") * th[s][i][a] - w("y_ai") * th[s][a][i]) - w("y_G") * g[s][a][i] for s, a, i in self.pairs]
        self.matrix = x.once("matrix", self.elements)
        self.z = solve(self.matrix, self.y) if extra is None else extra(self)
        for (s, a, i), z in zip(self.pairs, self.z):
            d[s][a][i] = d[s][i][a] = w("z") * z
        self.finish(w)

    def fock_like(self, d):
        """RSP-EQ-001, orbital elements"""
        x = self.x
        w = two_electron(x.g0, [outer(x.c[s], d[s]) for s in SPINS])
        return [congruent(x.c[s], w[s]) for s in SPINS]

    def elements(self):
        """RSP-EQ-005 by elements"""
        x = self.x
        v = {(s, u): four_index(x.g0, x.size, (x.c[s], x.c[s], x.c[u], x.c[u])) for s in SPINS for u in SPINS}
        return [[2 * v[s, u][a, i, b, j] - ((v[s, s][a, b, i, j] + v[s, s][a, j, i, b]) if s == u else 0)
                 + (x.e[s][a] - x.e[s][i] if (s, a, i) == (u, b, j) else 0) for u, b, j in self.pairs] for s, a, i in self.pairs]

    def product(self, z):
        """RSP-EQ-005 by one Fock build"""
        x, d = self.x, [zeros(self.x.k, self.x.k) for _ in SPINS]
        for (s, a, i), y in zip(self.pairs, z):
            d[s][a][i] = d[s][i][a] = y
        g = self.fock_like(d)
        return [(x.e[s][a] - x.e[s][i]) * y + g[s][a][i] for (s, a, i), y in zip(self.pairs, z)]

    def finish(self, w):
        x = self.x
        occupied = [[[F(p == q and p < x.n[s]) for q in range(x.k)] for p in range(x.k)] for s in SPINS]
        self.d_ao = [outer(x.c[s], self.d[s]) for s in SPINS]
        g = two_electron(x.g0, self.d_ao)
        self.omega, self.big, self.asymmetry, self.whole = zeros(x.size, x.size), zeros(x.size, x.size), F(0), zeros(x.size, x.size)
        self.generalized = []
        for s in SPINS:
            c = x.c[s]
            correlated = combine((w("theta"), self.theta[s]), (2 * w("fD"), times(self.fock[s], times(c, self.d[s]))),
                                 (2 * w("Gn"), times(g[s], times(c, occupied[s]))))
            full = combine((1, correlated), (2, times(self.fock[s], times(c, occupied[s]))))
            half = times(transposed(c), correlated)
            self.omega = combine((1, self.omega), (1, times(self.p[s], times(self.fock[s], self.p[s]))),
                                 (F(1, 4), outer(c, combine((1, half), (1, transposed(half))))))
            generalized = times(transposed(c), full)
            self.generalized.append(generalized)
            self.whole = combine((1, self.whole), (F(1, 4), outer(c, combine((1, generalized), (1, transposed(generalized))))))
            self.asymmetry = max([self.asymmetry] + [abs(generalized[p][q] - generalized[q][p]) for p in range(x.k) for q in range(x.k)])
            self.big = combine((1, self.big), (1, times(full, transposed(c))))

    def slope(self, change=None):
        """RSP-EQ-009, contracted with the derivative integrals"""
        w, x = lambda name: (change or {}).get(name, F(1)), self.x
        p, d = combine((1, self.p[0]), (1, self.p[1])), combine((1, self.d_ao[0]), (1, self.d_ao[1]))
        first = x.once("fock of g1", lambda: two_electron(x.g1, self.p))
        value = trace(combine((1, p), (1, d)), x.h1) - w("omega") * trace(self.omega, x.s1)
        value += sum((F(1, 2) * trace(self.p[s], first[s]) + w("separable") * trace(self.d_ao[s], first[s]) for s in SPINS), F(0))
        for (s, u), y in self.t.items():
            if s <= u:
                v = x.once(("g1", s, u), lambda: four_index(x.g1, x.size, (x.c[s], x.c[s], x.c[u], x.c[u])))
                weight = w("same") if s == u else 2 * w("opposite")
                value += weight * sum((y_ * v[i, a, j, b] for (i, j, a, b), y_ in y.items()), F(0))
        return value + w("dropped") * self.complement()

    def complement(self):
        """RSP-EQ-008"""
        x, total = self.x, F(0)
        for d in range(x.kept, x.size):
            for j in range(x.kept):
                gone, kept = columns(x.u, [d]), columns(x.u, [j])
                element = lambda a: times(transposed(gone), times(a, kept))[0][0]
                total += element(x.s1) * element(self.big) / (x.s[j] - x.s[d])
        return total


def closed_form(x):
    """RSP-EQ-006 and RSP-EQ-010 with one set of orbitals: D, Omega, the generalized matrix times C^T, z."""
    c, n, e, k, core = x.c[0], x.n[0], x.e[0], x.k, x.frozen[0]
    hol, vir = x.active(0), range(n, k)
    v = four_index(x.g0, x.size, (c, c, c, c))
    t = {(i, j, a, b): v[i, a, j, b] / (e[i] + e[j] - e[a] - e[b]) for i in hol for j in hol for a in vir for b in vir}
    tt = {(i, j, a, b): 2 * y - t[i, j, b, a] for (i, j, a, b), y in t.items()}
    d, theta, ao = zeros(k, k), zeros(x.size, k), four_index(x.g0, x.size, (None, c, c, c))
    for (i, j, a, b), y in tt.items():  # MPG-EQ-009
        for l in hol:
            d[i][l] -= 2 * y * t[l, j, a, b]
        for q in vir:
            d[a][q] += 2 * y * t[i, j, q, b]
        for m in range(x.size):
            theta[m][i] += 4 * y * ao[m, a, j, b]
            theta[m][a] += 4 * y * ao[m, i, j, b]
    th = times(transposed(c), theta)
    p_half = determinant(x.c, x.n)[0]
    build = lambda q: combine((1, coulomb(x.g0, q)), (F(-1, 2), exchange(x.g0, q)))
    fock = combine((1, x.h0), (1, build(combine((2, p_half)))))
    for m in core:
        for i in hol:
            d[m][i] = d[i][m] = th[m][i] / (2 * (e[i] - e[m]))
    g = congruent(c, build(outer(c, d)))
    pairs = [(a, i) for a in vir for i in range(n)]
    matrix = [[4 * v[a, i, b, j] - v[a, b, i, j] - v[a, j, i, b] + (e[a] - e[i] if (a, i) == (b, j) else 0) for b, j in pairs]
              for a, i in pairs]
    y = [F(1, 2) * (th[i][a] - th[a][i]) - 2 * g[a][i] for a, i in pairs]
    z = solve(matrix, y)
    for (a, i), value in zip(pairs, z):
        d[a][i] = d[i][a] = value
    occupied = [[F(2 * (p == q and p < n)) for q in range(k)] for p in range(k)]
    correlated = combine((1, theta), (2, times(fock, times(c, d))), (2, times(build(outer(c, d)), times(c, occupied))))
    half = times(transposed(c), correlated)
    omega = combine((2, times(p_half, times(fock, p_half))), (F(1, 4), outer(c, combine((1, half), (1, transposed(half))))))
    big = times(combine((1, correlated), (2, times(fock, times(c, occupied)))), transposed(c))
    return d, omega, big, z


# ---- cases ---------------------------------------------------------------------------------------
def cases():
    shell = closed_shell(2, 2, 21, F(0))
    yield "RHF (2,2) in 4", Point(shell, lowest(0), 1)
    yield "RHF (2,2) in 4, one frozen, one mode dropped", Point(shell, lowest(1), 2, dropped=1)
    yield "RHF (2,2) in 4, two modes dropped, equal eigenvalues", Point(shell, lowest(0), 17, dropped=2, equal=True)
    yield "UHF (3,2) in 5", Point(unrestricted(51), lowest(0), 3)
    yield "UHF (3,2) in 5, one frozen", Point(unrestricted(51), lowest(1), 4)
    yield "UHF (3,2) in 5, unequal cores", Point(unrestricted(52), ((0,), ()), 5)
    yield "UHF (2,1) in 4, one frozen, one mode dropped", Point(unrestricted(55, (2, 1, 4)), ((0,), ()), 6, dropped=1)
    yield "UHF (2,0) in 4, no beta electron", Point(unrestricted(59, (2, 0, 4)), lowest(0), 7)
    yield "UHF (2,1) in 4, beta all frozen", Point(unrestricted(57, (2, 1, 4)), ((), (0,)), 8)


# ---- transformations -------------------------------------------------------------------------------
def tr_001(numbers):
    """L as a function of all coefficients, multipliers chosen at random, no stationarity."""
    for name, x in (("closed shell with a residual", Point(closed_shell(2, 2, 21, F(1, 16)), lowest(1), 9)),
                    ("UHF (2,1) in 4", Point(unrestricted(55, (2, 1, 4)), lowest(0), 10))):
        d, theta, t = spin_blocks(x.g0, x.size, x.c, x.n, x.e, x.frozen)
        for s in SPINS:
            for r, p in x.rotations(s) + x.cuts(s):
                d[s][r][p] = d[s][p][r] = F(numbers.randint(-3, 3), 4)
        u = [[[F(numbers.randint(-2, 2), 3) for _ in range(x.k)] for _ in range(x.size)] for _ in SPINS]

        def value(eta):
            c = [combine((1, x.c[s]), (eta, u[s])) for s in SPINS]
            fock, energy = hartree_fock(x.h0, x.g0, determinant(c, x.n))
            for s, w, weight in ((0, 0, 1), (1, 1, 1), (0, 1, 2)):
                v = four_index(x.g0, x.size, (c[s], c[s], c[w], c[w]))
                energy += weight * sum((y * v[i, a, j, b] for (i, j, a, b), y in t[s, w].items()), F(0))
            return energy + sum((trace(d[s], congruent(c[s], fock[s])) for s in SPINS), F(0))

        fock, _ = hartree_fock(x.h0, x.g0, determinant(x.c, x.n))
        g, total, short = two_electron(x.g0, [outer(x.c[s], d[s]) for s in SPINS]), F(0), F(0)
        for s in SPINS:
            occupied = [[F(p == q and p < x.n[s]) for q in range(x.k)] for p in range(x.k)]
            total += trace(u[s], combine((1, theta[s]), (2, times(fock[s], times(x.c[s], combine((1, occupied), (1, d[s]))))),
                                         (2, times(g[s], times(x.c[s], occupied)))))
            short += trace(u[s], combine((2, times(g[s], times(x.c[s], occupied)))))
        reference = slope(value)
        check(f"TR-001 {name}: RSP-EQ-002 along a change of all coefficients", total == reference)
        check(f"TR-001 {name}: RSP-EQ-002 without the response of the Fock matrix", total - short != reference, "control")


def tr_002(name, x, r, numbers):
    check(f"TR-002 {name}: the generalized matrix of each spin is symmetric", r.asymmetry == 0)
    # The table of blocks under RSP-EQ-007, correlation part at a stationary determinant.
    g, total = r.fock_like(r.d), zeros(x.size, x.size)
    for s in SPINS:
        e, d, th, block = x.e[s], r.d[s], times(transposed(x.c[s]), r.theta[s]), zeros(x.k, x.k)
        for p, q in itertools.product(range(x.k), repeat=2):
            i, a = min(p, q), max(p, q)
            if a < x.n[s]:
                block[p][q] = g[s][p][q]
                if p in x.active(s) and q in x.active(s):
                    block[p][q] += F(1, 2) * th[p][q] + e[p] * d[p][q]
                elif p in x.active(s) or q in x.active(s):
                    block[p][q] += e[p if p in x.active(s) else q] * d[p][q]
            elif i >= x.n[s]:
                block[p][q] = F(1, 2) * th[p][q] + e[p] * d[p][q]
            else:
                block[p][q] = F(1, 2) * th[i][a] + e[i] * d[i][a]
        total = combine((1, total), (1, outer(x.c[s], block)), (1, times(r.p[s], times(r.fock[s], r.p[s]))))
    check(f"TR-002 {name}: energy-weighted density by blocks", total == r.omega)
    wrong = Response(x, extra=lambda _: [y + F(numbers.randint(1, 3), 9) for y in r.z])
    check(f"TR-002 {name}: it is symmetric for other multipliers", wrong.asymmetry != 0, "control")


def tr_003(name, x, r, numbers):
    trial = [F(numbers.randint(-3, 3), 2) for _ in r.pairs]
    dense = [sum((a * y for a, y in zip(row, trial)), F(0)) for row in r.matrix]
    check(f"TR-003 {name}: product with the response matrix by one Fock build", dense == r.product(trial))
    check(f"TR-003 {name}: the matrix is symmetric", r.matrix == transposed(r.matrix))
    still = x.still()
    moves = [zeros(x.k, x.k) for _ in SPINS]
    for (s, a, i), y in zip(r.pairs, trial):
        moves[s][a][i], moves[s][i][a] = y, -y
    change = [FirstOrder(still, moves).mo_change(s) for s in SPINS]
    check(f"TR-003 {name}: it is the derivative of the occupied-virtual Fock matrix along a rotation",
          dense == [change[s][a][i] for s, a, i in r.pairs])


FACTORS = ("theta", "fD", "Gn", "z", "cut", "y_ia", "y_ai", "y_G")


def tr_004(name, x, r, numbers):
    family = follow(x, numbers)
    settled = all(family.mo_change(s)[p][q] == 0 for s in SPINS for p, q in x.rotations(s) + x.cuts(s))
    reference = family.reference_slope() + family.correlation_slope()
    check(f"TR-004 {name}: the reference family stays stationary to first order", settled)
    if x.kept < x.size:
        check(f"TR-004 {name}: the family stays in the retained space, from S C = C B", family.leaves() == 0)
        fixed = FirstOrder(x, [zeros(x.k, x.k) for _ in SPINS])
        fixed.dc = [times(x.c[s], combine((F(-1, 2), congruent(x.c[s], x.s1)))) for s in SPINS]
        check(f"TR-004 {name}: orbitals without a part in the dropped modes stay there", fixed.leaves() != 0, "control")
    check(f"TR-004 {name}: derivative of the total energy", r.slope() == reference)
    seen = []
    for key in FACTORS:
        for factor in (F(0), F(2), F(-1)):
            if Response(x, {key: factor}).slope() == reference:
                seen.append(f"{key} times {factor}")
    seen += [f"{key} times {factor}" for key in ("omega", "separable", "same", "opposite", "dropped") for factor in (F(0), F(2), F(-1))
             if r.slope({key: factor}) == reference]
    absent = expected_blind(x, r)
    seen = [y for y in seen if y.split(" times ")[0] not in absent]
    note = f"; {', '.join(sorted(absent))} without effect here" if absent else ""
    check(f"TR-004 {name}: derivative with one changed factor or sign{note}{': ' + str(seen) if seen else ''}", not seen, "control")
    return reference


def expected_blind(x, r):
    """Factors of terms that are absent in a case."""
    out = set()
    if not any(x.cuts(s) for s in SPINS):
        out.add("cut")
    if x.kept == x.size:
        out.add("dropped")
    if not any(r.t[0, 0].values()) and not any(r.t[1, 1].values()):
        out.add("same")
    if not any(r.t[0, 1].values()):
        out.add("opposite")
    return out


def tr_004_operator(numbers):
    for count in (0, 1):
        x = Point(unrestricted(51), lowest(count), 11, only=("h",))
        r, family = Response(x), follow(x, numbers)
        reference = family.reference_slope() + family.correlation_slope()
        relaxed = trace(combine((1, r.p[0]), (1, r.p[1]), (1, r.d_ao[0]), (1, r.d_ao[1])), x.h1)
        frozen_orbitals = trace(combine((1, r.p[0]), (1, r.p[1]), *((1, outer(x.c[s], r.unrelaxed[s])) for s in SPINS)), x.h1)
        name = f"UHF (3,2) in 5, {count} frozen, one-electron operator alone"
        check(f"TR-004 {name}: the relaxed density gives the derivative", relaxed == reference)
        check(f"TR-004 {name}: the unrelaxed density gives it", frozen_orbitals != reference, "control")


def tr_005(name, x, exact):
    r = Response(x)
    d, omega, big, z = closed_form(x)
    n = len(z)
    same = d == combine((1, r.d[0]), (1, r.d[1])) and omega == r.omega and big == r.big
    check(f"TR-005 {name}: closed-shell D, energy-weighted density and generalized matrix equal the sums over spin blocks", same)
    check(f"TR-005 {name}: unknowns are twice those of one spin", z == [2 * y for y in r.z[:n]] == [2 * y for y in r.z[n:]])
    if not exact:
        check(f"TR-005 {name}: the generalized matrix is symmetric at this residual", r.asymmetry != 0, "control")


def tr_006(name, x, r, numbers):
    """Orbitals turned by theta kappa, integrals fixed. The two spins turn independently, also for RHF, and the
    orbitals inside each space turn at random: the energies do not depend on it, so that no canonical orbitals are
    formed."""
    still = x.still()
    kappa = [{pair: F(numbers.randint(-3, 3), 2) for pair in x.rotations(s)} for s in SPINS]
    family = follow(still, numbers, kappa)
    change = [family.mo_change(s) for s in SPINS]
    raw = family.reference_slope() + family.correlation_slope()
    correction = 2 * sum((y * change[s][a][i] for (s, a, i), y in zip(r.pairs, r.z)), F(0))
    check(f"TR-006 {name}: energy of the determinant has no first-order change", family.reference_slope() == 0)
    check(f"TR-006 {name}: corrected energy RSP-EQ-011 has none either", raw + correction == 0)
    check(f"TR-006 {name}: the MP2 energy has none", raw != 0, "control")
    other = 2 * sum(((y + F(1, 8)) * change[s][a][i] for (s, a, i), y in zip(r.pairs, r.z)), F(0))
    check(f"TR-006 {name}: a multiplier with an error leaves the first order zero", raw + other != 0, "control")


def tr_006_closed(name, x, numbers):
    """RHF: one turn for both spins, correction with the multipliers of RSP-EQ-006 summed over the spins."""
    turn = {pair: F(numbers.randint(-3, 3), 2) for pair in x.rotations(0)}
    family = follow(x.still(), numbers, [turn, turn])
    change = family.mo_change(ALPHA)
    raw, z = family.reference_slope() + family.correlation_slope(), closed_form(x)[3]
    part = sum((y * change[a][i] for (a, i), y in zip(x.rotations(0), z)), F(0))
    check(f"TR-006 {name}: closed-shell form of the correction for one turn of both spins", raw + 2 * part == 0)
    check(f"TR-006 {name}: half of it", raw + part != 0, "control")


def tr_007():
    x = Point(closed_shell(2, 2, 21, F(1, 16)), lowest(2), 12)
    r = Response(x)
    p = r.p
    m5 = combine(*((1, times(p[s], times(r.fock[s], p[s]))) for s in SPINS))
    fock_slope = trace(combine((1, p[0]), (1, p[1])), x.h1) - trace(m5, x.s1)
    fock_slope += F(1, 2) * sum((trace(p[s], w) for s, w in zip(SPINS, two_electron(x.g1, p))), F(0))
    name = "TR-007 all occupied orbitals frozen, at a residual"
    check(f"{name}: densities vanish and the gradient is that of GRD-EQ-005",
          not any(map(any, r.d[0] + r.d[1])) and r.omega == m5 and r.slope() == fock_slope)
    check(f"{name}: symmetrizing the whole generalized matrix gives the same energy-weighted density", r.whole != m5, "control")
    y = Point(closed_shell(2, 2, 21, F(0)), lowest(1), 13)
    q = Response(y)
    check("TR-007 stationary determinant: both conventions agree", q.whole == q.omega)
    for label, frozen, seed in (("all active", lowest(0), 18), ("one frozen", lowest(1), 19)):
        antisymmetric_part(label, Point(closed_shell(2, 2, 21, F(1, 16)), frozen, seed))


def antisymmetric_part(label, x):
    """X - X^T = 2 [f - e, n + D] and in the virtual-occupied block -2 (y - A z), at a residual and for any z."""
    r = Response(x, extra=lambda q: [y + F(1 + m % 3, 9) for m, y in enumerate(solve(q.matrix, q.y))])
    left = {pair: y - w for pair, y, w in zip(r.pairs, r.y, r.product(r.z))}
    ok, inside = any(left.values()), F(0)
    for s in SPINS:
        n, k, f = x.n[s], x.k, congruent(x.c[s], r.fock[s])
        rest = [[f[p][q] - (x.e[s][p] if p == q else 0) for q in range(k)] for p in range(k)]
        density = [[F(p == q and p < n) + r.d[s][p][q] for q in range(k)] for p in range(k)]
        expected = combine((2, times(rest, density)), (-2, times(density, rest)))
        for a, i in x.rotations(s):
            expected[a][i] -= 2 * left[s, a, i]
            expected[i][a] += 2 * left[s, a, i]
        found = combine((1, r.generalized[s]), (-1, transposed(r.generalized[s])))
        ok = ok and found == expected
        inside = max([inside] + [abs(found[p][q]) for p in range(k) for q in range(k) if (p < n) == (q < n)])
    check(f"TR-007 {label}, at a residual: antisymmetric part of the generalized matrix", ok)
    check(f"TR-007 {label}, at a residual: it is zero inside the occupied and the virtual space", inside != 0, "control")


def axial(seed, coupled=False):
    """Orbitals sigma (closed), x (alpha only), y and sigma' (empty) with h and integrals that are invariant under every
    rotation about the axis and under its mirrors, at x = 0 and in their derivatives. x and y are equivalent.
    `coupled`, for verify_rohf_response.py: sigma and sigma' are coupled with opposite signs for the two spins, stationary
    for ROHF and not for UHF."""
    numbers = random.Random(seed)
    sigma, pi, value = (0, 3), (1, 2), lambda: F(numbers.randint(1, 6), 8)

    def tensors():
        h, g = zeros(4, 4), dict.fromkeys(itertools.product(range(4), repeat=4), F(0))

        def put(p, q, r, t, y):
            for a, b, c, d in ((p, q, r, t), (r, t, p, q)):
                for key in ((a, b, c, d), (b, a, c, d), (a, b, d, c), (b, a, d, c)):
                    g[key] = y

        pairs = list(itertools.combinations_with_replacement(sigma, 2))
        for one, two in itertools.combinations_with_replacement(pairs, 2):
            put(*one, *two, value())
        for p, q in pairs:
            # The exchange (sigma pi|pi sigma') is left out for UHF: it alone couples sigma and sigma' in one spin only.
            y, w = value(), value() / 4 if p == q or coupled else F(0)
            for m in pi:
                put(p, q, m, m, y)
                put(p, m, q, m, w)
        y, w = value() + F(1, 2), value() / 4
        put(1, 1, 2, 2, y)
        put(1, 2, 1, 2, w)
        for m in pi:
            put(m, m, m, m, y + 2 * w)
        h[0][0], h[3][3], h[1][1] = value(), value(), value()
        h[2][2] = h[1][1]
        return h, g

    (_, g0), (h1, g1) = tensors(), tensors()
    x = Point.__new__(Point)
    x.k = x.size = x.kept = 4
    x.n, x.frozen, x.c, x.u, x.s, x.known = (2, 1), lowest(0), [unit(4), unit(4)], unit(4), [F(1)] * 4, {}
    x.g0, x.g1, x.h1, x.s1 = g0, g1, h1, zeros(4, 4)
    field = two_electron(g0, determinant(x.c, x.n))
    # h: alpha levels -9, -2 and 6; the empty y follows from the equivalence with x.
    x.h0 = zeros(4, 4)
    for q, level in ((0, F(-9)), (1, F(-2)), (3, F(6))):
        x.h0[q][q] = level - field[ALPHA][q][q]
    x.h0[2][2], x.h0[0][3] = x.h0[1][1], -(field[ALPHA][0][3] + field[BETA][0][3]) / 2
    x.h0[3][0] = x.h0[0][3]
    fock = [combine((1, x.h0), (1, w)) for w in field]
    x.e = [[f[q][q] for q in range(4)] for f in fock]
    canonical = all(f[p][q] == 0 for f in fock for p, q in itertools.permutations(range(4), 2))
    return x, canonical and all(min(x.e[s][x.n[s]:]) > max(x.e[s][:x.n[s]]) for s in SPINS)


def tr_008():
    x, fine = axial(61)
    name = "TR-008 axial determinant"
    check(f"{name}: canonical orbitals, open gaps", fine)
    turn = [[F(1), F(0), F(0), F(0)], [F(0), F(3, 5), F(-4, 5), F(0)], [F(0), F(4, 5), F(3, 5), F(0)], [F(0), F(0), F(0), F(1)]]
    check(f"{name}: h and the integrals and their derivatives are invariant under a rotation about the axis",
          all(congruent(turn, h) == h for h in (x.h0, x.h1)) and all(four_index(g, 4, (turn,) * 4) == g for g in (x.g0, x.g1)))
    probe = Response(x, extra=lambda q: [F(0)] * len(q.pairs))
    place = probe.pairs.index((ALPHA, 2, 1))
    null = [F(q == place) for q in range(len(probe.pairs))]
    check(f"{name}: turning the singly occupied orbital about the axis is a null vector of the response matrix",
          not any(probe.product(null)))
    check(f"{name}: the right-hand side has no component on it", probe.y[place] == 0 and any(probe.y))
    rest = [q for q in range(len(null)) if q != place]
    base = [F(0)] * len(null)
    for q, y in zip(rest, solve([[probe.matrix[p][q] for q in rest] for p in rest], [probe.y[q] for q in rest])):
        base[q] = y
    found = [Response(x, extra=lambda _, m=m: [y + m * l for y, l in zip(base, null)]) for m in (F(0), F(3, 2))]
    check(f"{name}: two solutions, both with a symmetric generalized matrix", all(r.asymmetry == 0 for r in found))
    check(f"{name}: one derivative along a path that keeps the axis", found[0].slope() == found[1].slope())
    check(f"{name}: one relaxed density", found[0].d_ao != found[1].d_ao, "control")
    # Operators that break the axis. What counts is the projection of the derivative g_x of f_AI on the null vector.
    for label, places, projection in (("diagonal", ((1, 1),), F(0)), ("off-diagonal", ((1, 2), (2, 1)), F(1))):
        y = x.still()
        y.h1 = zeros(4, 4)
        for p, q in places:
            y.h1[p][q] = F(1)
        check(f"{name}, {label} operator: it breaks the axis", congruent(turn, y.h1) != y.h1)
        change = [FirstOrder(y, [zeros(4, 4)] * 2).mo_change(s) for s in SPINS]
        check(f"{name}, {label} operator: projection of g_x on the null vector", change[ALPHA][2][1] == projection)
        values = [Response(y, extra=lambda _, m=m: [z + m * l for z, l in zip(base, null)]).slope() for m in (F(0), F(3, 2))]
        check(f"{name}, {label} operator: the multiplier contraction changes by twice the projection",
              values[1] - values[0] == 2 * F(3, 2) * projection)
        if not projection:
            check(f"{name}, {label} operator: the same orbitals stay stationary, one derivative",
                  not any(change[s][a][i] for s, a, i in probe.pairs) and values[0] == values[1])
        else:
            check(f"{name}, {label} operator: one value for all solutions", values[0] != values[1], "control")


def main():
    numbers = random.Random(17)
    tr_001(numbers)
    for name, x in cases():
        r = Response(x)
        check(f"{name}: doubles and multipliers are present", any(any(t.values()) for t in r.t.values()) and any(r.z))
        tr_002(name, x, r, numbers)
        tr_003(name, x, r, numbers)
        tr_004(name, x, r, numbers)
        tr_006(name, x, r, numbers)
        if name.startswith("RHF"):
            tr_006_closed(name, x, numbers)
    tr_004_operator(numbers)
    for name, x, exact in (("stationary", Point(closed_shell(2, 2, 21, F(0)), lowest(0), 14), True),
                           ("stationary, one frozen, one mode dropped", Point(closed_shell(2, 2, 21, F(0)), lowest(1), 15, dropped=1), True),
                           ("with a residual, one frozen", Point(closed_shell(2, 2, 21, F(1, 16)), lowest(1), 16), False)):
        tr_005(name, x, exact)
    tr_007()
    tr_008()
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
