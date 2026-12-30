#!/usr/bin/env python3
"""Coupled cluster with gausslets on small sets: the dense program (G6, part A).

Formulation: docs/formulation/gausslet/gausslet-cc.md. Plan and limits:
docs/verification/gausslet-cc.md. Arithmetic with 64 bits more than the scalar type on the arrays that
production has read, by the classes of the programs of G5, and no symbolic proof. Standard library only.
Orbitals of production are taken as exact numbers; the tests of G5 judge them.

              here                                          production
CCSD          spin orbitals, CC-EQ-008 to CC-EQ-011, plain   closed shell, CC-EQ-018 to CC-EQ-021,
              iteration                                     by `cc`
triples       spin orbitals, CC-EQ-028 and CC-EQ-029         CC-EQ-033 and CC-EQ-034, by `cc`
residual      CC-EQ-019 to CC-EQ-021 for any functions of    ladder on the sites and vectors zeta,
outside       the empty space, amplitudes zero outside of    GCL-EQ-002 to GCL-EQ-005
              the active one; four-index integrals
singles       elimination in the whole empty space           conjugate gradients
step          matrices of the program of G5 for the step     images of vectors

  energy NAME    CCSD, amplitudes and triples; the second way by cc::make_reference; integrals; for the
                 larger sets single elements of the residual outside
  residual NAME  the whole residual for the solution; traces, ratio, singles, energy; random vectors
  amplitudes NAME  the whole residual and the singles for amplitudes of no solution, and for none
  special        refusals, failures, planned memory; whole empty space, exact second-order energy
  scatter        the ratio with different seeds against its printed deviation
  far            two far atoms against one, exact traces
  he             He at the strength 0.5 against CCSD of the whole basis
"""
import argparse
import copy
import itertools
import json
import math
import sys
import tempfile
import time
from decimal import Decimal, getcontext
from operator import mul
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'tools/symbolic'))
import mp2_gausslet as g5  # noqa: E402
import mp2_gausslet_step as steps  # noqa: E402
from mp2_gausslet import ONE, ZERO, check, dot, dyadic, normalized, size, times, turned  # noqa: E402

HALF = ONE/2
# CCSD of the whole basis; E_act, E2 in the active space, f and the energy without noise: `test_he`.
WHOLE_HE = (-41.877229, -41.636733, -36.710862, 0.555019, -41.883381)


def plus(a, b, factor=ONE):
    return [x+factor*y for x, y in zip(a, b)]


# CCSD in spin orbitals ------------------------------------------------------------------------------

class SpinOrbitals:
    """The active problem: h and (pq|rs) over m functions, the first n occupied. A spin orbital is a pair
    (function, spin)."""

    def __init__(self, h, g, n):
        self.h, self.g, self.n, self.m = h, g, n, len(h)
        self.o = [(p, s) for p in range(n) for s in (0, 1)]
        self.v = [(p, s) for p in range(n, self.m) for s in (0, 1)]
        self.f = self.fock(h, g)
        self.levels = [self.f[p, 0][p, 0] for p in range(self.m)]

    @staticmethod
    def bracket(g, p, q, r, s):
        """<PQ||RS>."""
        value = g[p[0]][r[0]][q[0]][s[0]] if p[1] == r[1] and q[1] == s[1] else ZERO
        return value-(g[p[0]][s[0]][q[0]][r[0]] if p[1] == s[1] and q[1] == r[1] else ZERO)

    def fock(self, h, g):
        every = self.o+self.v
        return {p: {q: (h[p[0]][q[0]] if p[1] == q[1] else ZERO)
                    + sum(self.bracket(g, p, k, q, k) for k in self.o) for q in every} for p in every}

    def dressed(self, single):
        """CC-EQ-004 and CC-EQ-005: h and (pq|rs) with t_i^a in single[i][a]."""
        m, n = self.m, self.n
        left = [[ONE*(p == q) for q in range(m)] for p in range(m)]
        right = [r[:] for r in left]
        for i in range(n):
            for a in range(n, m):
                left[a][i] = -single[i][a-n]
                right[i][a] = single[i][a-n]
        h = times(times(left, self.h), turned(right))
        # Two indices at a time: (pq| as a matrix for each r, s, and |rs) for each p, q.
        half = [[None]*m for _ in range(m)]
        for r, s in itertools.product(range(m), repeat=2):
            half[r][s] = times(times(left, [[self.g[p][q][r][s] for q in range(m)] for p in range(m)]),
                               turned(right))
        g = [[None]*m for _ in range(m)]
        for p, q in itertools.product(range(m), repeat=2):
            g[p][q] = times(times(left, [[half[r][s][p][q] for s in range(m)] for r in range(m)]),
                            turned(right))
        return h, g

    def solve(self, small):
        """t_i^a, and t_ij^ab for electrons of opposite spin, with a residual below `small`."""
        o, v, n = self.o, self.v, self.n
        e = self.levels
        single = [[ZERO]*(self.m-n) for _ in range(n)]
        double = {}
        holes, particles = list(itertools.combinations(o, 2)), list(itertools.combinations(v, 2))
        for iteration in range(400):
            h, g = self.dressed(single)
            f = self.fock(h, g)
            one, two = self.residual(f, g, double, holes, particles)
            largest = max([abs(x) for x in one.values()]+[abs(x) for x in two.values()])
            for (i, a), x in one.items():
                if i[1] == a[1] == 0:
                    single[i[0]][a[0]-n] += x/(e[i[0]]-e[a[0]])
            for (i, j, a, b), x in two.items():
                x = double.get((i, j, a, b), ZERO)+x/(e[i[0]]+e[j[0]]-e[a[0]]-e[b[0]])
                for k, y in (((i, j, a, b), x), ((j, i, b, a), x), ((j, i, a, b), -x), ((i, j, b, a), -x)):
                    double[k] = y
            if largest < small:
                break
        else:
            check(False, 'CCSD does not converge')
        self.single, self.double, self.iterations = single, double, iteration
        pairs = {(i, j): [[double[(i, 0), (j, 1), (a, 0), (b, 1)] for b in range(n, self.m)]
                          for a in range(n, self.m)] for i in range(n) for j in range(n)}
        return single, pairs

    def residual(self, f, g, t, holes, particles):
        """CC-EQ-008 to CC-EQ-010 with dressed f and g. Spin is conserved by every number that is not
        zero."""
        o, v, bare = self.o, self.v, self.g
        w = self.bracket

        def same(*pairs):
            return sum(p[1] for p in pairs[0]) == sum(p[1] for p in pairs[1])
        lowered = {(k, l, c, d): w(bare, k, l, c, d) for k, l in itertools.product(o, repeat=2)
                   for c, d in itertools.product(v, repeat=2) if k != l and c != d and same((k, l), (c, d))}
        near = {}
        for (k, l, c, d), x in lowered.items():
            near.setdefault((k, c), []).append((l, d, x))
        get = t.get
        if not t:
            t = {(i, j, a, b): ZERO for i, j in itertools.permutations(o, 2)
                 for a, b in itertools.permutations(v, 2) if same((i, j), (a, b))}
            get = t.get
        fbc = {(b, c): f[b][c]-HALF*sum(x*get((k, l, b, d), ZERO) for k in o for l, d, x in
                                        near.get((k, c), ())) for b in v for c in v if b[1] == c[1]}
        fkj = {(k, j): f[k][j]+HALF*sum(x*get((j, l, c, d), ZERO) for c in v for l, d, x in
                                        near.get((k, c), ())) for k in o for j in o if k[1] == j[1]}
        ring = {(k, b, c, j): w(g, k, b, c, j)-HALF*sum(x*get((j, l, d, b), ZERO)
                                                       for l, d, x in near.get((k, c), ()))
                for k in o for b in v for c in v for j in o if same((k, b), (c, j))}
        one = {}
        for i in o:
            for a in v:
                if i[1] or a[1]:
                    continue
                x = f[a][i]+sum(f[k][c]*get((i, k, a, c), ZERO) for k in o for c in v)
                x += HALF*sum(w(g, a, k, c, d)*y for k in o for c in v for d in v
                              for y in [get((i, k, c, d), ZERO)] if y)
                x -= HALF*sum(w(g, k, l, i, c)*y for k in o for l in o for c in v
                              for y in [get((k, l, a, c), ZERO)] if y)
                one[i, a] = x
        two = {}
        for i, j in holes:
            inner = {(k, l): w(g, k, l, i, j)+sum(lowered.get((k, l, c, d), ZERO)*get((i, j, c, d), ZERO)
                                                 for c, d in particles) for k, l in holes}
            for a, b in particles:
                if not same((i, j), (a, b)):
                    continue
                x = w(g, a, b, i, j)
                x += sum(w(g, a, b, c, d)*y for c, d in particles for y in [get((i, j, c, d), ZERO)] if y)
                x += sum(y*get((k, l, a, b), ZERO) for (k, l), y in inner.items())
                for c in v:
                    x += fbc.get((b, c), ZERO)*get((i, j, a, c), ZERO)
                    x -= fbc.get((a, c), ZERO)*get((i, j, b, c), ZERO)
                for k in o:
                    x -= fkj.get((k, j), ZERO)*get((i, k, a, b), ZERO)
                    x += fkj.get((k, i), ZERO)*get((j, k, a, b), ZERO)
                for sign, p, q, r, s in ((1, i, j, a, b), (-1, j, i, a, b), (-1, i, j, b, a), (1, j, i, b, a)):
                    x += sign*sum(ring.get((k, s, c, q), ZERO)*get((p, k, r, c), ZERO) for k in o for c in v)
                two[i, j, a, b] = x
        return one, two

    def energy(self):
        """CC-EQ-011: E_S, E_SS, E_OS, of the present amplitudes."""
        n, r = self.n, range(self.m-self.n)
        t, g = self.single, self.g
        singles = 2*sum(self.f[i, 0][a+n, 0]*t[i][a] for i in range(n) for a in r)
        opposite = same = ZERO
        for i, j, a, b in itertools.product(range(n), range(n), r, r):
            w = g[i][n+a][j][n+b]
            opposite += w*(self.double[(i, 0), (j, 1), (n+a, 0), (n+b, 1)]+t[i][a]*t[j][b])
            same += w*(self.double.get(((i, 0), (j, 0), (n+a, 0), (n+b, 0)), ZERO)+t[i][a]*t[j][b]
                       - t[i][b]*t[j][a])
        return singles, same, opposite

    def triples(self):
        """CC-EQ-028 and CC-EQ-029, over ordered triples."""
        o, v, t, w, g = self.o, self.v, self.double, self.bracket, self.g
        e, n = self.levels, self.n
        single = {((i, s), (a+n, s)): x for i, r in enumerate(self.single) for a, x in enumerate(r)
                  for s in (0, 1)}
        total = ZERO

        def signed(x, y, z):
            return (1, x, y, z), (-1, y, x, z), (-1, z, y, x)
        for ijk in itertools.combinations(o, 3):
            for abc in itertools.combinations(v, 3):
                if sum(p[1] for p in ijk) != sum(p[1] for p in abc):
                    continue
                connected = other = ZERO
                for s, i, j, k in signed(*ijk):
                    for r, a, b, c in signed(*abc):
                        connected += s*r*(sum(t.get((j, k, a, d), ZERO)*w(g, b, c, d, i) for d in v)
                                          - sum(t.get((i, l, b, c), ZERO)*w(g, l, a, j, k) for l in o))
                        other += s*r*(single.get((i, a), ZERO)*w(g, b, c, j, k)
                                      + self.f[a][i]*t.get((j, k, b, c), ZERO))
                total += (connected+other)*connected/(sum(e[p[0]] for p in ijk)-sum(e[p[0]] for p in abc))
        return total


# The residual for any functions of the empty space --------------------------------------------------

class Outside:
    """CC-EQ-019 to CC-EQ-021 with amplitudes that are zero outside of X."""

    def __init__(self, space, single, double):
        self.space, self.reference = space, space.reference
        self.basis = b = self.reference.basis
        self.c, self.x, self.t1, self.t2 = self.reference.c, space.vectors, single, double
        self.n, self.m = len(self.c), len(self.x)
        n, m = range(self.n), range(self.m)
        self.y = []
        for i in n:
            y = self.c[i]
            for a in m:
                y = plus(y, self.x[a], single[i][a])
            self.y.append(y)
        product = self.product
        self.ky = [[b.potential(product(self.c[k], self.y[i])) for i in n] for k in n]
        self.kx = [[b.potential(product(self.c[k], self.x[c])) for c in m] for k in n]
        self.field = [2*sum(v) for v in zip(*(self.ky[k][k] for k in n))]
        self.fy = [self.fock(self.y[i], [self.ky[k][i] for k in n]) for i in n]
        self.fx = [self.fock(self.x[c], [self.kx[k][c] for k in n]) for c in m]
        self.u = {(i, j): [[2*double[i, j][a][c]-double[i, j][c][a] for c in m] for a in m]
                  for i in n for j in n}
        self.bare = {(k, l): [[dot(product(self.c[k], self.x[c]), self.kx[l][d]) for d in m] for c in m]
                     for k in n for l in n}

    @staticmethod
    def product(a, b):
        return list(map(mul, a, b))

    def fock(self, v, potentials):
        """F~ v before the dressing of the creation index."""
        result = [h+f*w for h, f, w in zip(self.basis.h(v), self.field, v)]
        for y, p in zip(self.y, potentials):
            result = [r-s*q for r, s, q in zip(result, y, p)]
        return result

    def residual(self, tests):
        """Omega_i^a and Omega_ij^ab for a, b in the given functions of the empty space."""
        n, m, count = range(self.n), range(self.m), range(len(tests))
        product, c, x, y = self.product, self.c, self.x, self.y
        inside = [[dot(f, v) for v in x] for f in tests]  # of a test function in the active ones
        single = [[dot(inside[a], self.t1[k]) for a in count] for k in n]
        bras = []
        for a in count:
            f = tests[a]
            for k in n:
                f = plus(f, c[k], -single[k][a])
            bras.append(f)
        ti = {k: times(inside, t) for k, t in self.t2.items()}  # first index free
        ui = {k: times(inside, u) for k, u in self.u.items()}
        both = {k: times(t, turned(inside)) for k, t in ti.items()}
        ay = [[product(a, y[i]) for i in n] for a in bras]
        ax = [[product(a, x[k]) for k in m] for a in bras]
        g = self.bare
        ki = [[product(c[k], y[i]) for i in n] for k in n]
        fkc = [[dot(c[k], self.fx[d]) for d in m] for k in n]
        fkj = [[dot(c[k], self.fy[j])+sum(steps.product_trace(self.u[j, l], g[k, l]) for l in n)
                for j in n] for k in n]
        # Integrals with one test function; F_bc, C and D of CC-EQ-021.
        kiac = {(k, i): [[dot(ax[a][d], self.ky[k][i]) for d in m] for a in count] for k in n for i in n}
        aikc = {(i, k): [[dot(ay[a][i], self.kx[k][d]) for d in m] for a in count] for k in n for i in n}
        fbc = [[dot(bras[b], self.fx[d])-sum(dot(ui[k, l][b], g[k, l][d]) for k in n for l in n)
                for d in m] for b in count]
        ring, mixed = {}, {}
        for k in n:
            for i in n:
                ring[k, i] = kiac[k, i]
                mixed[i, k] = steps.plus((2*ONE, aikc[i, k]), (-ONE, kiac[k, i]))
                for l in n:
                    ring[k, i] = steps.plus((ONE, ring[k, i]), (-HALF, times(ti[l, i], g[k, l])))
                    # 2 (ld|kc) - (lc|kd), rows d
                    pair = steps.plus((2*ONE, g[l, k]), (-ONE, turned(g[l, k])))
                    mixed[i, k] = steps.plus((ONE, mixed[i, k]), (HALF, times(ui[i, l], pair)))

        def part(i, j):
            """Lambda_ij^ab."""
            r = times(ti[i, j], turned(fbc))
            for k in n:
                r = steps.plus((ONE, r), (-fkj[k][j], both[i, k]),
                               (-HALF, times(ring[k, i], turned(ti[k, j]))),
                               (-ONE, times(ring[k, j], turned(ti[k, i]))),
                               (HALF, times(mixed[i, k], turned(ui[j, k]))))
            return r
        # The ladder with its source.
        potential = self.basis.potential
        byj = [[potential(product(b, y[j])) for j in n] for b in bras]
        bxd = [[potential(product(b, v)) for v in x] for b in bras]
        ladder = [[[[dot(ax[a][k], bxd[b][d]) for d in m] for k in m] for b in count] for a in count]
        two = {}
        for i in n:
            for j in n:
                lam, back = part(i, j), part(j, i)
                r = [[dot(ay[a][i], byj[b][j])+steps.product_trace(ladder[a][b], self.t2[i, j])
                      + lam[a][b]+back[b][a] for b in count] for a in count]
                for k in n:
                    for l in n:
                        w = dot(ki[k][i], self.ky[l][j])+steps.product_trace(g[k, l], self.t2[i, j])
                        r = steps.plus((ONE, r), (w, both[k, l]))
                two[i, j] = r
        one = []
        for i in n:
            row = []
            for a in count:
                r = dot(bras[a], self.fy[i])
                for k in n:
                    r += dot(ui[i, k][a], fkc[k])
                    r += sum(self.u[i, k][p][d]*dot(ax[a][p], self.kx[k][d]) for p in m for d in m)
                    r -= sum(dot(ki[k][i], self.kx[l][d])*ui[k, l][a][d] for l in n for d in m)
                row.append(r)
            one.append(row)
        return one, two


# Production -----------------------------------------------------------------------------------------

# Functions without any symmetry for the sets with few sites: exp(-a |r - R|^2) for a and R.
CROOKED = [('0.9', ('0.3', '-0.2', '0.4')), ('2.2', ('-0.6', '0.5', '0.2')), ('0.4', ('0.2', '0.9', '-0.7')),
           ('1.3', ('0.7', '0.3', '1.1'))]


class Solution:
    """What production says about CCSD in the active space."""

    def __init__(self, answer, solved=True):
        if solved:
            (self.singles, self.same, self.opposite, self.total, self.diagnostic, self.triples,
             self.left, self.threshold) = answer.numbers(8)
            self.iterations, self.with_triples = answer.count(), answer.count()
        m, n = answer.count(), answer.count()
        self.single = answer.vectors(n)

        def matrices():
            result = {}
            for j in range(n):
                for i in range(n):
                    result[i, j] = turned(answer.vectors(m))
            return result
        self.double, self.inside = matrices(), matrices()
        answer.end()


class Case:
    """A set with its space, all numbers those of production."""

    def __init__(self, args, name, directory, cut=None, functions=None):
        self.path, self.basis, self.reference, self.probe = steps.begin(args, name, directory)
        self.start(functions if functions is not None else g5.SETS[name][3], cut)

    def start(self, shells, cut):
        basis, probe = self.basis, self.probe
        limit = dyadic(basis.exact(max(basis.residual_limit, 100*basis.count*basis.eps)))
        answer, n = probe.good(f'reference 0 {limit}'), len(basis.orbitals)
        answer.numbers(1+n), answer.vectors(n)
        r = self.reference
        r.c, r.signs, r.between = answer.vectors(n), [1]*n, {}
        self.images = [r.fock(c)[0] for c in r.c]
        r.levels = [dot(c, f) for c, f in zip(r.c, self.images)]
        if shells == 'crooked':
            probe.good('functions 1 0 0 1 '+dyadic(basis.exact('1.7')))
            columns = [self.crooked(*f) for f in CROOKED[:3 if n == 1 else 4]]
            probe.good(f'columns {len(columns)} '+' '.join(dyadic(v) for c in columns for v in c))
        elif shells == 'units':
            probe.good('units')
        else:
            probe.good(f'functions {g5.shells_text(shells, basis)}')
        answer = probe.good('space 1')
        answer.count(), answer.count()
        self.found = g5.Found(answer)
        if cut:
            self.take(cut)
        self.space = self.exact_space()

    def take(self, cut):
        answer = self.probe.good(f'cut 1 count {cut}')
        answer.numbers(answer.count())
        self.found = g5.Found(answer)
        self.space = self.exact_space()

    def crooked(self, exponent, place):
        """Rounded to the type."""
        basis, (nx, ny, _) = self.basis, self.basis.shape
        a, place = Decimal(exponent), [Decimal(v) for v in place]
        values = []
        for i, w in enumerate(basis.weight):
            r = [basis.sites[0][i % nx], basis.sites[1][i//nx % ny], basis.sites[2][i//nx//ny]]
            values.append(w*(-a*sum((u-v)**2 for u, v in zip(r, place))).exp())
        return [basis.exact(v) for v in normalized(values)]

    def exact_space(self):
        """The class of G5 without its own diagonalization: X, levels and integrals for the vectors of
        production."""
        r, x = self.reference, self.found.vectors
        space = g5.Space.__new__(g5.Space)
        space.reference, space.least, space.vectors, space.m = r, ONE, x, len(x)
        images, potentials = zip(*[r.fock(v) for v in x])
        space.levels = [dot(a, f) for a, f in zip(x, images)]
        n = range(len(r.c))
        space.g = {(i, j): [[dot(list(map(mul, a, r.c[i])), p[j]) for p in potentials] for a in x]
                   for i in n for j in n if i <= j}
        return space

    def orbitals(self):
        """The active problem in four-index integrals."""
        functions, b = self.reference.c+self.space.vectors, self.basis
        m = range(len(functions))
        images = [b.h(f) for f in functions]
        h = [[dot(functions[p], v) for v in images] for p in m]
        pairs = [(p, q) for q in m for p in range(q+1)]
        products = {k: list(map(mul, functions[k[0]], functions[k[1]])) for k in pairs}
        g = [[[[None for _ in m] for _ in m] for _ in m] for _ in m]
        for at, (r, s) in enumerate(pairs):
            potential = b.potential(products[r, s])
            for p, q in pairs[:at+1]:
                x = dot(products[p, q], potential)
                for (a, c), (d, e) in (((p, q), (r, s)), ((r, s), (p, q))):
                    g[a][c][d][e] = g[c][a][d][e] = g[a][c][e][d] = g[c][a][e][d] = x
        return SpinOrbitals(h, g, len(self.reference.c))

    def solve(self, triples):
        return Solution(self.probe.good(f'cc-solve {int(triples)}'))

    def share(self):
        return 4*(self.basis.count+4*(self.space.m+len(self.reference.c)))*self.basis.eps


def compare_solution(shares, case, found):
    """CCSD(T) of production with that in spin orbitals. An amplitude is wrong by the residual that the
    solver leaves over its denominator, twice for the coupling, and by the rounding of the integrals."""
    own = case.orbitals()
    n, m, basis = own.n, range(own.m-own.n), case.basis
    single, double = own.solve(basis.eps/2**10)
    parts = own.energy()
    gap = own.levels[n]-own.levels[n-1]
    largest = max(abs(x) for x in own.levels)
    source = size([[own.g[i][a+n][j][b+n] for i in range(n) for j in range(n) for a in m for b in m]])
    rounding = 4*case.share()*max(ONE, largest)
    amplitude = 2*(found.left+rounding)/gap
    check(found.left < found.threshold, 'residual above the threshold')
    triples = own.triples() if found.with_triples else ZERO
    for i in range(n):
        for a in m:
            shares.within('t1', found.single[i][a], single[i][a], amplitude)
        for j in range(n):
            for a in m:
                for b in m:
                    shares.within('t2', found.double[i, j][a][b], double[i, j][a][b], amplitude)
    limit = 8*(source*amplitude+rounding*size([[x for t in double.values() for r in t for x in r]]))
    for name, x, y in zip(('E_S', 'E_SS', 'E_OS'), (found.singles, found.same, found.opposite), parts):
        shares.within(name, x, y, limit)
    shares.within('E_act', found.total, sum(parts), 2*limit)
    diagnostic = (sum(x*x for r in single for x in r)/(2*n)).sqrt()
    shares.within('T1', found.diagnostic, diagnostic, 4*amplitude)
    if n == 1:
        check(found.triples == 0 == triples, 'triples of two electrons')
    else:  # quadratic in amplitudes times integrals, over the denominator
        shares.within('E_T', found.triples, triples, 64*limit*source/gap)
    compare_own_amplitudes(shares, case, found, own)
    return own, sum(parts), triples


def compare_own_amplitudes(shares, case, found, own):
    """The energies again from the amplitudes of production, so that only sums are rounded. The limits
    above contain the error of the amplitudes, which in binary32 is larger than the small parts."""
    n, m, share = own.n, range(own.m-own.n), case.share()
    own.single = found.single
    own.double = {}
    for i, j in itertools.product(range(n), repeat=2):
        for a, b in itertools.product(m, repeat=2):
            x, y = found.double[i, j][a][b], found.double[i, j][b][a]
            for s in (0, 1):
                own.double[(i, s), (j, 1-s), (a+n, s), (b+n, 1-s)] = x
                own.double[(i, s), (j, 1-s), (a+n, 1-s), (b+n, s)] = -y
                own.double[(i, s), (j, s), (a+n, s), (b+n, s)] = x-y
    singles, same, opposite = own.energy()
    # Absolute terms; those of f_ia, which is zero but for rounding, by the largest level.
    level = max(abs(x) for x in own.levels)
    most = sum(abs(own.g[i][a+n][j][b+n])*(abs(found.double[i, j][a][b])
                                           + abs(found.single[i][a]*found.single[j][b]))
               for i in range(n) for j in range(n) for a in m for b in m)
    limit = share*(2*most+4*level*size(found.single))
    for name, x, y in (('singles', found.singles, singles), ('same', found.same, same),
                       ('opposite', found.opposite, opposite)):
        shares.within(f'{name} of own amplitudes', x, y, limit)
    shares.within('sum of the parts', found.total, found.singles+found.same+found.opposite,
                  4*case.basis.eps*(abs(found.same)+abs(found.opposite)+abs(found.singles)))
    if n > 1 and found.with_triples:
        value = own.triples()
        check(value < 0, 'triples')
        shares.within('E_T of own amplitudes', found.triples, value, 64*share*abs(value))


def compare_second_way(shares, case, found):
    """`scf` solves the determinant again and can relax: the limit of G5 for posthf::mp2."""
    answer, basis = case.probe.good('cc-second-way'), case.basis
    same, opposite, total, triples = answer.numbers(4)
    answer.end()
    m = len(case.reference.c)+case.space.m
    curvature = case.space.lowest_curvature()
    check(curvature > 0, 'the determinant is no minimum in the space')
    left = case.reference.residual+m*(2*basis.eps)**Decimal('0.75')+2*found.threshold
    limit = 8*abs(found.total)*(left/curvature+case.share())
    for a, b in ((same, found.same), (opposite, found.opposite), (total, found.total),
                 (triples, found.triples)):
        shares.within('second way', a, b, limit)


def rough_product(a, b):
    """a V b for float vectors as a matrix: a_r b_s."""
    return [[u*v for v in b] for u in a]


def coupled_step(step, outside, case):
    """The residual of CCSD as matrices on the sites, with R, D and A D as the class of G5 has them, and
    the sums of its absolute terms."""
    basis, space, reference = case.basis, case.space, case.reference
    # An orthonormal set of the whole empty space that begins with the active functions.
    every = []
    for f in space.vectors+[[ONE*(i == k) for i in range(basis.n)] for k in range(basis.n)]:
        before = reference.c+every
        for q in before+before:
            f = plus(f, q, -dot(q, f))
        if dot(f, f) > Decimal('1e-6'):
            every.append(normalized(f))
    check(len(every) == basis.n-len(reference.c), 'functions of the whole empty space')
    one, two = outside.residual(every)
    m, n = space.m, len(reference.c)
    inner = max(abs(two[k][a][b]) for k in two for a in range(m) for b in range(m))
    result = copy.copy(step)
    result.first, result.absolute, full = {}, {}, {}
    columns = turned(every)
    for k, r in two.items():
        r = [[ZERO if a < m and b < m else v for b, v in enumerate(row)] for a, row in enumerate(r)]
        full[k] = times(times(columns, r), every)
    for i, j in step.pairs:
        result.first[i, j] = result.with_step(full[i, j], i, j)
    singles = [[dot(r[m:], c[m:]) for c in columns] for r in one]
    # Absolute terms, in floating point.
    positive = steps.rough(steps.magnitudes(basis.dense[1]))
    x, y, c = (steps.rough(steps.magnitudes(v)) for v in (space.vectors, outside.y, reference.c))
    t = {k: steps.rough(steps.magnitudes(v)) for k, v in outside.t2.items()}
    u = {k: steps.rough(steps.magnitudes(v)) for k, v in outside.u.items()}
    field = steps.rough(step.fock_terms)

    def potential(a, b):
        charges = list(map(mul, a, b))
        return [dot(r, charges) for r in positive]
    ky = [[potential(c[k], y[i]) for i in range(n)] for k in range(n)]
    kx = [[potential(c[k], v) for v in x] for k in range(n)]
    fx = [[dot(r, v) for r in field] for v in x]
    sites, xt = range(basis.n), turned(x)
    left = [[(r == s)+sum(y[k][r]*c[k][s] for k in range(n)) for s in sites] for r in sites]
    zeta = {}
    for i, j in itertools.product(range(n), repeat=2):
        z = times(t[j, i], fx)
        for k in range(n):
            for factor, first, second in ((0.5, t[k, j], ky[k][i]), (1, t[k, i], ky[k][j]),
                                          (0.5, u[j, k], ky[k][i])):
                part = times(first, x)
                z = [[v+factor*p*q for v, p, q in zip(r, w, second)] for r, w in zip(z, part)]
            part = times(u[j, k], kx[k])
            z = [[v+p*q for v, p, q in zip(r, w, y[i])] for r, w in zip(z, part)]
        zeta[i, j] = turned(times(z, turned(left)))  # sites in rows
    for i, j in step.pairs:
        pair = steps.plus((1, times(times(xt, t[i, j]), x)), (1, rough_product(y[i], y[j])))
        source = [[p*v for p, v in zip(r, w)] for r, w in zip(pair, positive)]
        terms = times(times(left, source), turned(left))
        terms = steps.plus((1, terms), (1, times(zeta[i, j], x)), (1, turned(times(zeta[j, i], x))))
        # What P K P takes away.
        p = times(xt, x)
        result.absolute[i, j] = steps.plus((1, terms), (1, times(times(p, terms), p)))
    # The same for the singles, their norm.
    scale = 0
    for i in range(n):
        v = [dot(r, y[i]) for r in field]
        for k in range(n):
            part = times(u[i, k], kx[k])
            v = [a+sum(p[s]*q[s] for p, q in zip(x, part)) for s, a in enumerate(v)]
        scale = max(scale, size([v]))
    return result, singles, Decimal(4*scale)*step.share, inner, full


def exact_traces(answer, pairs):
    x = steps.Sample(answer, pairs)
    answer.end()
    return x


def solve_dense(step, right, level):
    """Pi (F - level) Pi d = right for a projected right-hand side, by elimination."""
    c, f, n = step.c, step.fock, len(right)
    m = step.projected([[v-(level if i == k else ZERO) for k, v in enumerate(r)] for i, r in enumerate(f)])
    m = [[v+sum(o[i]*o[k] for o in c) for k, v in enumerate(r)]+[right[i]] for i, r in enumerate(m)]
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(m[k][i]))
        m[i], m[p] = m[p], m[i]
        for k in range(i+1, n):
            q = m[k][i]/m[i][i]
            if q:
                m[k] = m[k][:i+1]+[a-q*b for a, b in zip(m[k][i+1:], m[i][i+1:])]
    d = [ZERO]*n
    for i in reversed(range(n)):
        d[i] = (m[i][n]-sum(m[i][k]*d[k] for k in range(i+1, n)))/m[i][i]
    return d


class Singles:
    def __init__(self, answer, n):
        self.energy, self.error = answer.numbers(2)
        self.orbitals = [(answer.count(), *answer.numbers(2)) for _ in range(n)]


def compare_singles(shares, case, step, rho, limit, answer):
    """The residual, element by element, and its energy against the direct inverse."""
    n = len(rho)
    found = Singles(answer, n)
    right = answer.vectors(n)
    for a, b in zip(right, rho):
        for x, y in zip(a, b):
            shares.within('rho', x, y, limit)
    answer.end()
    energy = own = ZERO
    # The solver by itself: the same elimination with the right-hand sides of production. The energy
    # is wrong by 2 d . r, r the residual that is left.
    given = left = ZERO
    for i, r in enumerate(right):
        d = solve_dense(step, r, step.levels[i])
        given -= 2*dot(r, d)
        left += 2*size([d])*size([r])*found.orbitals[i][1]
    check(left < abs(given)/8, 'the residual of the singles hides their energy')
    shares.within('E of own right-hand sides', found.energy, given, 4*left)
    for i, r in enumerate(rho):
        d = solve_dense(step, r, step.levels[i])
        energy -= 2*dot(r, d)
        own += 4*size([d])*limit*Decimal(len(r)).sqrt()
        iterations, left, most = found.orbitals[i]
        check(0 < iterations < 500 and left <= most, 'iterations of the singles')
    # Of second order in the residual that is left; the lowest level of the whole space is below that
    # of the active one, for which the factor stands.
    shares.within('E singles', found.energy, energy, own+10*found.error)
    return found, energy


# Tests ----------------------------------------------------------------------------------------------

def test_energy(args, name, directory):
    shares = g5.Shares()
    case = Case(args, name, directory, None if name == 'S8n' else g5.SETS[name][4][0],
                'crooked' if name == 'S8n' else None)
    probe, basis, n = case.probe, case.basis, len(case.reference.c)
    found = case.solve(True)
    _, energy, triples = compare_solution(shares, case, found)
    if name != 'S8n' or args.bits != 24:  # its residual is too large there, as in G5
        compare_second_way(shares, case, found)
    # The arrays of this space and of others.
    probe.good('cc-check right')
    for how in ('sign', 'order', 'last', 'first'):
        probe.refused(f'cc-check {how}', 'numerical_failure', 'do not belong to the active orbitals')
    # The space again from its vectors.
    answer = probe.good('cc-space')
    shares.within('gap', answer.number(), case.found.gap, case.found.gap/1000)
    limit = case.share()*max(map(abs, case.space.levels+case.reference.levels))*16
    for a, b in zip(answer.numbers(case.space.m), case.space.levels):
        shares.within('levels again', a, b, limit)
    for x, y in zip(answer.vectors(case.space.m), case.found.images):
        for a, b in zip(x, y):
            shares.within('F x again', a, b, limit)
    for k in sorted(case.found.g, key=lambda k: (k[1], k[0])):
        for x, y in zip(turned(answer.vectors(case.space.m)), case.found.g[k]):
            for a, b in zip(x, y):
                shares.within('integrals again', a, b, limit)
    answer.end()
    # The order of the levels matters, but for degenerate ones.
    m, levels, gap = case.space.m, case.space.levels, case.found.gap
    probe.refused(f'cc-change swap 0 {m-1}', 'numerical_failure', 'not in the order of their levels')
    equal = [k for k in range(m-1) if levels[k+1]-levels[k] < gap/8]
    if equal:
        probe.good(f'cc-change swap {equal[0]} {equal[0]+1}')
    check(equal or name != 'S3', 'no degenerate levels')
    if name != 'S8n':
        elements(shares, case, found)
    probe.close()
    print(f'{name}: {case.space.m} active orbitals, {n} occupied, {found.iterations} iterations; E_act '
          f'{float(1000*energy):.6f}, (T) {float(1000*triples):.6f} mEh, T1 {float(found.diagnostic):.4f}')
    shares.show(name)


def elements(shares, case, found):
    """Elements f . Q^ij z and f . rho_i of the residual outside for a random vector z and two sites f,
    for sets without dense operators. No f has a part in the active space, where only the check of
    production looks; so nothing is taken away from Omega here."""
    basis, n, probe = case.basis, len(case.reference.c), case.probe
    probe.good('cc-mode 1')
    answer = probe.good('images 0p0 1 3 0')
    check(answer.count() == n*n, 'ordered pairs')
    z, images = answer.vectors(1)[0], answer.vectors(n*n)
    middle = max(range(basis.n), key=lambda k: abs(case.reference.c[0][k]))
    tests = []
    for site in (middle, middle+1):
        f = [ONE*(k == site) for k in range(basis.n)]
        for c in (case.reference.c+case.space.vectors)*2:
            f = plus(f, c, -dot(c, f))
        check(size([f]) > Decimal('0.1'), 'a test function in the active space')
        tests.append(f)
    outside = Outside(case.space, found.single, found.double)
    one, two = outside.residual([*tests, z])
    steepest = max(size([x]) for x in case.found.images)
    limit = size([z])*4*case.share()*(1+steepest)
    for i, j in two:
        for a, f in enumerate(tests):
            shares.within('elements outside', dot(f, images[i+n*j]), two[i, j][a][2], limit)
    answer = probe.good('cc-singles 500 0')
    Singles(answer, n)
    for i, rho in enumerate(answer.vectors(n)):
        for a, f in enumerate(tests):
            shares.within('singles outside', dot(f, rho), one[i][a], 4*case.share()*(1+steepest))
    print('elements', [f'{float(two[k][0][2]):.3e}' for k in two], [f'{float(r[0]):.3e}' for r in one])


def arbitrary(case):
    """Amplitudes of no solution, in the type of production."""
    n, m = len(case.reference.c), case.space.m
    number = iter(range(1, 10**6))

    def value():
        k = next(number)
        return case.basis.exact(Decimal((k*7919+k*k*31) % 1009-504)/4096)
    single = [[value() for _ in range(m)] for _ in range(n)]
    double = {}
    for j in range(n):
        for i in range(j+1):
            t = [[value() for _ in range(m)] for _ in range(m)]
            if i == j:
                t = [[t[min(a, b)][max(a, b)] for b in range(m)] for a in range(m)]
            double[i, j], double[j, i] = t, turned(t)
    return single, double


def give(case, single, double):
    n, m = len(single), case.space.m
    words = [x for r in single for x in r]
    words += [double[i, j][a][b] for j in range(n) for i in range(j+1) for b in range(m) for a in range(m)]
    return Solution(case.probe.good('cc-amplitudes '+' '.join(map(dyadic, words))), solved=False)


def compare_matrix(shares, case, coupled, full, label):
    """Every element of Q^ij, those of the ordered pairs by transposition; no part inside of X."""
    n, sites = len(case.reference.c), range(case.basis.n)
    answer = case.probe.good('cc-matrix')
    x = case.space.vectors
    for j in range(n):
        for i in range(n):
            found = turned(answer.vectors(case.basis.n))
            most = coupled.absolute[min(i, j), max(i, j)]
            most = turned(most) if i > j else most
            for r in sites:
                for s in sites:
                    shares.within(f'Q {label}', found[r][s], full[i, j][r][s],
                                  2*step_share(coupled)*Decimal(most[r][s]))
            inside = times(times(x, found), turned(x))
            shares.within(f'Q inside {label}', size(inside), ZERO,
                          2*step_share(coupled)*Decimal(size(most)))
    answer.end()


def step_share(step):
    return Decimal(step.share)


def test_residual(args, name, directory):
    shares = g5.Shares()
    case = Case(args, name, directory, functions='crooked')
    probe, basis, n = case.probe, case.basis, len(case.reference.c)
    found = case.solve(False)
    energy = compare_solution(shares, case, found)[1]
    space, reference = case.space, case.reference
    step = steps.Step(space, 0)
    pairs = len(step.pairs)
    outside = Outside(space, found.single, found.double)
    coupled, rho, limit, inner, full = coupled_step(step, outside, case)
    # The denominators are above one here or the residual is multiplied by them in the solver only.
    shares.within('residual inside', inner, ZERO, found.left+100*step_share(step))
    # Nothing that is tested may be zero.
    coupling = max(size([plus(f, x, -e)]) for x, f, e in zip(space.vectors, case.found.images, space.levels))
    least = min([size(m) for m in full.values()]+[size([r]) for r in rho]+[coupling])
    check(least > Decimal('1e-5') and space.m > 1, f'a tested quantity is zero: {float(least)}')
    compare_matrix(shares, case, coupled, full, 'converged')
    answer = probe.good('cc-inside')
    value, most = answer.numbers(2)
    check(value <= most, 'inside')
    shares.worst['inside'] = float(value/most)
    answer = probe.good('cc-singles 500 0')
    single, singles = compare_singles(shares, case, step, rho, limit, answer)

    # Exact traces of both residuals, each pair and spin.
    exact, sums = coupled.traces(coupled.first)
    second, below = step.traces(step.first)
    traces = []
    for mode, expected, total, label in ((1, exact, sums, 'coupled'), (0, second, below, 'second order')):
        probe.good(f'cc-mode {mode}')
        sample = exact_traces(probe.good('exact 0p0'), pairs)
        steps.compare_traces(shares, sample, expected, total, label)
        traces.append(sample.b**2/sample.a)
    f = (sums[0]**2/sums[2])/(below[0]**2/below[2])
    share = sum(total[k+1]/abs(total[k]) for total in (sums, below) for k in (0, 2))
    shares.within('f', traces[0]/traces[1], f, 4*f*share)
    # The energy with this ratio and the exact second-order energy of the whole space.
    values = space.energy(0)[0]
    weight = {k: 1 if k[0] == k[1] else 2 for k in values}
    in_space = sum(weight[k]*(v[0]+3*v[1]) for k, v in values.items())
    whole = sum(weight[k]*(v[0]+3*v[1]) for k, v in g5.whole_energy(reference, 0)[0].items())
    result = energy+f*(whole-in_space)+singles
    print(f'{name}: E_act {float(1000*energy):.6f}, E2 {float(1000*whole):.6f}, in the space '
          f'{float(1000*in_space):.6f}, f {float(f):.6f}, singles outside {float(1000*singles):.6f}, E_cc '
          f'{float(1000*result):.6f} mEh; iterations {[k[0] for k in single.orbitals]}')
    random_path(shares, case, found, step, coupled, whole, in_space, singles)
    probe.close()
    shares.show(name)


def test_amplitudes(args, name, directory):
    """Any amplitudes, and none."""
    shares = g5.Shares()
    case = Case(args, name, directory, functions='crooked')
    probe, basis, space, reference = case.probe, case.basis, case.space, case.reference
    case.solve(False)
    step = steps.Step(space, 0)
    for label in ('arbitrary', 'zero'):
        single, double = arbitrary(case)
        if label == 'zero':
            single = [[ZERO]*space.m for _ in single]
            double = {k: [[ZERO]*space.m for _ in t] for k, t in double.items()}
        give(case, single, double)
        changed, rho, limit, _, full = coupled_step(step, Outside(space, single, double), case)
        compare_matrix(shares, case, changed, full, label)
        compare_singles(shares, case, step, rho, limit, probe.good('cc-singles 500 0'))
        if label == 'arbitrary':
            continue
        # Pi G Pi - P G P by itself.
        p = times(turned(space.vectors), space.vectors)
        for i, j in step.pairs:
            source = [[reference.c[i][a]*basis.dense[1][a][b]*reference.c[j][b] for b in range(basis.n)]
                      for a in range(basis.n)]
            source = steps.plus((ONE, step.projected(source)), (-ONE, times(times(p, source), p)))
            check(size(steps.plus((ONE, source), (-ONE, full[i, j]))) < size(source)*1024*basis.eps,
                  'the residual without amplitudes')
    probe.close()
    shares.show(name)


def random_path(shares, case, found, step, coupled, whole, in_space, singles):
    """The energy from random vectors: each sample against the dense matrices, the same bits for a vector
    alone, and what is made of them."""
    probe, basis, pairs = case.probe, case.basis, len(step.pairs)
    seed, count, sigma = 7, 8, case.basis.exact('0.001')
    given = basis.exact(whole)
    answer = probe.good(f'cc-energy 1 {dyadic(given)} {dyadic(sigma)} {seed} {count}')
    check([answer.count(), answer.count()] == [0, 1], 'kind of the energy')
    active, remainder, doubles, outer, total, deviation, left = answer.numbers(7)
    Singles(answer, len(case.reference.c))
    theta, second, f, scatter, lowering, below, inside, most = answer.numbers(8)
    lists = []
    for _ in range(2):
        lists.append([(steps.Sample(answer, pairs), steps.Sample(answer, pairs))
                      for _ in range(answer.count())])
    answer.end()
    check([len(v) for v in lists] == [8, count] and inside <= most, 'samples')
    eps = 256*basis.eps
    for k, value in enumerate((theta, second)):
        shares.within('theta', value, sum(s[k].b for s in lists[0])/sum(s[k].a for s in lists[0]), eps*value)
    q = [[2*t*s[k].b-t**2*s[k].a for s in lists[1]] for k, t in enumerate((theta, second))]
    means = [sum(v)/count for v in q]
    shares.within('means', lowering, means[0], eps*max(map(abs, q[0])))
    shares.within('means', below, means[1], eps*max(map(abs, q[1])))
    ratio = means[0]/means[1]
    shares.within('ratio', f, ratio, eps*ratio)
    exact = (sum((a-ratio*b)**2 for a, b in zip(*q))/(count*(count-1))).sqrt()/means[1]
    shares.within('sigma_f', scatter, exact, eps)
    rounding = case.share()*64
    shares.within('remainder', remainder, whole-in_space, rounding)
    shares.within('outside', doubles, ratio*(whole-in_space), rounding)
    shares.within('E_cc', total, found.total+ratio*(whole-in_space)+singles, 4*rounding+case.basis.eps**HALF
                  * abs(singles))
    shares.within('sigma_cc', deviation, ((exact*(whole-in_space))**2+(ratio*sigma)**2).sqrt(), rounding)
    # From the numbers of the answer alone, so with the rounding of a few operations.
    few = 8*basis.eps
    check(active == found.total and outer != 0, 'parts')
    shares.within('f times remainder', doubles, f*remainder, few*abs(doubles))
    shares.within('parts', total, active+doubles+outer, few*abs(total))
    parts = [scatter*remainder, f*sigma]
    shares.within('sigma_cc of its parts', deviation, size([parts]), few*deviation)
    shares.within('left', left, Decimal('0.06')*abs(doubles+outer), few*left)
    for kind, samples in ((3, lists[0]), (4, lists[1])):
        for k, sample in enumerate(samples):
            for mode, own, matrices in ((1, coupled, coupled.first), (0, step, step.first)):
                probe.good(f'cc-mode {mode}')
                alone = steps.compare_vector(shares, probe, own, matrices, ZERO, (seed, kind, k))
                check(alone.words == sample[1-mode].words, 'bits depend on the other vectors')


def coupled_answer(answer, n, pairs):
    """Kind, whether the remainder is resolved, and the seven energies."""
    kind = answer.count(), answer.count()
    values = answer.numbers(7)
    if kind[0] == 0:
        Singles(answer, n)
        ratio = answer.numbers(8)
        [steps.Sample(answer, pairs) for _ in range(2) for _ in range(2*answer.count())]
        values += ratio
    answer.end()
    return kind, values


def whole_space(case, shares, n):
    """The first space whole: its second-order energy is exact. All of it active: nothing is outside."""
    probe = case.probe
    probe.good('units')
    answer = probe.good('space 0')
    answer.count(), answer.count()
    found = g5.Found(answer)
    probe.refused('cc-inside', 'invalid_input', 'Amplitudes of another space')
    check(len(found.levels) == n-1, 'whole space')
    everything = Solution(probe.good('cc-solve 0'))
    kind, values = coupled_answer(probe.good(f'cc-energy 1 {dyadic(found.total)} 0p0 1 16'), 1, 1)
    check(kind[0] == 1 and values == [everything.total, 0, 0, 0, everything.total, 0, 0],
          'energy of the whole space')
    answer = probe.good('cc-matrix')
    largest = max(abs(v) for r in answer.vectors(n) for v in r)
    shares.within('no residual', largest, ZERO, 1000*case.share())
    case.take(20)
    solution = case.solve(False)
    kind, values = coupled_answer(probe.good(f'cc-energy 1 {dyadic(found.total)} 0p0 1 64'), 1, 1)
    check(kind == (0, 1), 'kind')
    exact = everything.total
    print(f'S3w: CCSD of all functions {float(1000*exact):.4f}, of 20 {float(1000*solution.total):.4f}, with '
          f'the part outside {float(1000*values[4]):.4f} +- {float(1000*values[5]):.4f}, estimate of what is '
          f'left {float(1000*values[6]):.4f} mEh, f {float(values[9]):.4f}')
    check(abs(values[4]-exact) < abs(solution.total-exact)/5, 'the part outside does not help')


def test_special(args, directory):
    invalid, numerical = 'invalid_input', 'numerical_failure'
    shares = g5.Shares()
    case = Case(args, 'S3w', directory, functions='crooked')
    probe, basis, reference, n = case.probe, case.basis, case.reference, case.basis.n
    case.solve(False)

    # Singles outside: no right-hand side, too few iterations, a part in the occupied space.
    def column(v):
        return ' '.join(map(dyadic, v))
    answer = probe.good(f'cc-singles 500 1 {column([ZERO]*n)}')
    check((answer.number(), answer.number(), answer.count()) == (0, 0, 0), 'energy without a residual')
    answer = probe.good('cc-singles 500 0')
    first = Singles(answer, 1)
    rho = answer.vectors(1)[0]
    probe.refused('cc-singles 1 0', numerical, 'do not converge')
    for most in (0, 501):
        probe.refused(f'cc-singles {most} 0', invalid, 'number of iterations')
    probe.refused('cc-infinite', invalid, 'not finite')
    probe.refused('cc-inconsistent', numerical, 'not that of the iteration')
    # A column in the occupied space: only rounding is left, and no energy.
    answer = Singles(probe.good(f'cc-singles 500 1 {column(reference.c[0])}'), 1)
    check(answer.energy == 0 == answer.orbitals[0][0] and answer.error < (n*basis.eps)**2, 'occupied column')
    for factor in (0, 1, 100/size([rho])):
        scale = size([rho])*factor
        mixed = [basis.exact(a+scale*c) for a, c in zip(rho, reference.c[0])]
        found = Singles(probe.good(f'cc-singles 500 1 {column(mixed)}'), 1)
        # The part outside of the occupied space has the rounding of the whole column.
        lost = 1+scale/size([rho])
        shares.within('occupied part', found.energy, first.energy,
                      abs(first.energy)*64*basis.count*basis.eps*lost+10*(first.error+found.error))

    # Arrays of other shapes.
    for how in ('columns 0', 'columns 1', 'short', 'tensor'):
        probe.refused(f'cc-wrong {how}', invalid, 'ntegrals')
    probe.refused('cc-wrong huge', 'invalid_input', 'ntegrals')
    more = 40
    text = probe.good(f'cc-wrong larger {more}').text.split()
    check(text[1:3] == ['error', invalid] and int(text[-1]) < more**4, f'larger integrals: {text}')

    # CCSD that does not converge or does not fit into the memory, a wrong inner part.
    probe.refused(f'cc-limits 2 {2**30}', 'not_converged', '')
    probe.refused('cc-limits 100 0', invalid, 'limit of the memory')
    probe.refused(f'cc-limits 100 1000', invalid, 'bytes')
    probe.good('cc-inside')
    probe.good('cc-spoil')
    probe.refused('cc-inside', numerical, 'part in the active space')

    # A space with another sign than that of the solution, and other occupied orbitals.
    case.solve(False)
    whole = dyadic(basis.exact('-0.0428'))
    probe.good('cc-change sign 0 0')
    probe.refused(f'cc-energy 1 {whole} 0p0 1 16', numerical, 'part in the active space')
    probe.good('cc-change sign 0 0')
    probe.good(f'cc-energy 1 {whole} 0p0 1 64')
    mixed = normalized(plus(reference.c[0], case.space.vectors[0], ONE/2**(args.bits//2-2)))
    probe.good(f'orbitals 1 {column(map(basis.exact, mixed))}')
    probe.good('reference 0 1p0')
    for command in ('cc-solve 0', 'cc-energy 0 1 0', 'cc-change sign 0 0'):
        probe.refused(command, numerical, 'not orthonormal')
    probe.good(f'orbitals 1 {column(map(basis.exact, reference.c[0]))}')
    probe.good('reference 0 1p0')

    # Without a second-order energy or without vectors, and wrong numbers of them.
    active = case.solve(False).total
    for command in ('0 1 16', f'1 {whole} 0p0 1 0'):
        kind, values = coupled_answer(probe.good(f'cc-energy {command}'), 1, 1)
        check(kind[0] == 2 and values == [active, 0, 0, 0, active, 0, 0], 'energy of the active space alone')
    probe.refused(f'cc-energy 1 {whole} 0p0 1 1', invalid, 'Fewer than two')
    probe.refused(f'cc-energy 1 {whole} 0p0 1 {2**24+1}', invalid, 'More than 2^24')
    probe.refused(f'cc-energy 1 {whole} {dyadic(-1)} 1 2', invalid, 'Invalid second-order energy')
    kind, values = coupled_answer(probe.good('cc-energy 1 0p0 0p0 1 64'), 1, 1)
    check(kind == (0, 0) and values[1] > 0, 'a remainder of the wrong sign')
    lost = [probe.ask(f'cc-energy 1 {whole} 0p0 {seed} 2').text for seed in range(1, 40)]
    lost = [t for t in lost if t.startswith('error')]
    check(0 < len(lost) < 39 and all('lost in its scatter' in t for t in lost), 'scatter of two vectors')

    # Bytes in use.
    for vectors in (16, 200):
        answer = probe.good(f'cc-memory {vectors}')
        peak, planned, outside, total = (answer.count() for _ in range(4))
        print(f'{vectors} vectors: CCSD {peak} of {planned} bytes, outside {outside} of {total}')
        check(peak <= planned and outside <= total, 'more bytes in use than planned')

    if args.bits < 113:
        whole_space(case, shares, n)

    # An occupied orbital above empty levels that the space does not contain.
    x = basis.functions([(0, 1, ['1.5']), (0, 0, ['1'])])
    probe.good('orbitals 1 '+column(map(basis.exact, x[0])))
    probe.good(f'reference 0 {dyadic(2**20)}')
    probe.good('functions 1 0 0 1 1p10')
    probe.good('space 0')
    probe.refused(f'cc-singles 500 1 {column(map(basis.exact, x[-1]))}', numerical, 'has no minimum')
    # A frozen core.
    probe.close()
    _, basis, reference, probe = steps.begin(args, 'S8n', directory)
    steps.refer(probe, basis, reference, 1)
    probe.good(f'functions {g5.shells_text(g5.SETS["S8n"][3], basis)}')
    probe.good('space 0')
    probe.refused('cc-solve 0', invalid, 'frozen core')
    probe.close()
    shares.show('special')


def test_scatter(args, directory):
    """256 results have a relative uncertainty of 4.4 % in their scatter, so 20 % are 4.5 of them."""
    case = Case(args, 'S8n', directory, functions='crooked')
    probe, pairs, vectors, results = case.probe, 3, 16, 256
    case.solve(False)
    lowered = []
    for mode in (1, 0):
        probe.good(f'cc-mode {mode}')
        x = exact_traces(probe.good('exact 0p0'), pairs)
        lowered.append(x.b**2/x.a)
    exact = float(lowered[0]/lowered[1])
    # The leading bias (f Var q' - Cov) / (n <q'>^2), from many vectors.
    answer = probe.good('cc-energy 1 0p0 0p0 999 2000')
    answer.count(), answer.count(), answer.numbers(7), Singles(answer, 2)
    theta = answer.numbers(8)[:2]
    lists = [[[steps.Sample(answer, pairs), steps.Sample(answer, pairs)] for _ in range(answer.count())]
             for _ in range(2)]
    q = [[float(2*t*s[k].b-t**2*s[k].a) for s in lists[1]] for k, t in enumerate(theta)]
    mean = [sum(v)/len(v) for v in q]
    var = sum((b-mean[1])**2 for b in q[1])/len(q[1])
    cov = sum((a-mean[0])*(b-mean[1]) for a, b in zip(*q))/len(q[0])
    bias = (exact*var-cov)/(vectors*mean[1]**2)
    values = [float(v) for v in probe.good(f'cc-scatter {vectors} {results}').numbers(2*results)]
    probe.close()
    ratios, printed = values[::2], values[1::2]
    middle = sum(ratios)/results
    scatter = math.sqrt(sum((v-middle)**2 for v in ratios)/(results-1))
    deviation = math.sqrt(sum(v*v for v in printed)/results)
    print(f'f {exact:.5f} from exact traces, mean {middle:.5f}, leading bias {bias:.5f}; deviation of one '
          f'result {scatter:.5f}, printed {deviation:.5f}')
    check(abs(middle-exact) <= 4*scatter/math.sqrt(results)+abs(bias), 'the mean is off')
    check(abs(deviation/scatter-1) <= 0.2, 'the deviation is wrong')


def test_far(args, directory):
    """Two He atoms 100 bohr apart against one alone in the same basis, as in the program of G5. Exact
    traces, so f times the second-order lowering is that of the residual of CCSD itself."""
    g5.SETS['far'] = ([('He', 0), ('He', 100)], [(0, 2), (1, 2), (0, 1), (1, 1)],
                      {'core_factor': 3, 'spacing': 50, 'box': {'margin': 2},
                       'coulomb_sum': {'tolerance': '1e-3', 'range': 200, 'last_node': 200}}, None, None)
    path = g5.export(args, 'far', directory)
    basis, probe, results = g5.Basis(path), g5.Probe(args.probe, args.bits), []
    for command, atoms in (('read', (0, 1)), ('alone', (0,))):
        probe.good(f'{command} {path}')
        probe.good('reference 0 1p-10')
        shells = [(a, l, x) for a in atoms for l, x in ((0, ['0.4', '1.5']), (1, ['0.8']))]
        probe.good(f'functions {g5.shells_text(shells, basis)}')
        probe.good('space 0')
        found = Solution(probe.good('cc-solve 1'))
        probe.good('cc-mode 1')
        x = exact_traces(probe.good('exact 0p0'), len(atoms)*(len(atoms)+1)//2)
        singles = Singles(probe.good('cc-singles 500 0'), len(atoms)).energy
        parts = [found.total, x.b, x.a, singles]
        results.append([*parts, found.total-x.b**2/x.a+singles])
        print(f'{len(atoms)} atoms:', [float(1000*v) for v in results[-1]], 'mEh, (T)', float(found.triples))
    probe.close()
    energy = results[1][-1]
    differences = [float((a-2*b)/(2*(b if k in (1, 2) else energy))) for k, (a, b) in enumerate(zip(*results))]
    print('relative differences from twice one atom', differences)
    check(max(map(abs, differences)) < steps.FAR, 'two far atoms are not twice one')


def test_he(args, directory):
    """Check 1 of the plan for He at the strength 0.5, 6859 functions, with the settings of its long runs.

    The recorded values, in mEh, are from private scripts with all orbitals of the basis in the blocks of
    GMP-EQ-107, NumPy, 2026-12-30: CCSD of the whole basis, last change of the energy below 1e-6 mEh; and
    the method with exact traces in the active space of the program. Part C makes them programs of the
    repository."""
    start = time.monotonic()
    path = g5.run(args.program, {
        'schema': {'name': 'mahoqc-input', 'version': 2}, 'system': g5.HE, 'method': {'name': 'rhf'},
        'numerics': {'scalar_type': 'binary64', 'thresholds': {'gausslet_residual': 1e-7}},
        'gausslet': {'line': 'w652-1', 'strength': 0.5, 'core_factor': 1, 'spacing': 10,
                     'box': {'margin': 10}, 'on_sites': 'both', 'integral_bits': 40,
                     'coulomb_sum': {'tolerance': 1e-10, 'range': 75, 'last_node': 40000},
                     'start': [{'atom': 0, 'exponent': 2}, {'atom': 0, 'exponent': 1}]}},
        Path(directory)/'he.json')
    probe = g5.Probe(args.probe, 53)
    probe.good(f'read {path}')
    probe.good(f'reference 0 {dyadic(Decimal(2e-7))}')
    text = []
    for l in range(6):
        xs = [float(f'{0.15*(1+l/2)*2.6**k:.5g}') for k in range(max(3, 6-l//2))]
        text.append(f'0 {l} {len(xs)} '+' '.join(dyadic(Decimal(x)) for x in xs))
    probe.good(f'functions {len(text)} '+' '.join(text))
    probe.good('space 0')
    probe.good('cut 0 count 160')
    answer = probe.good('step 1 128 8')
    answer.numbers(2)
    one = answer.number()
    answer.numbers(3+2)
    [steps.Sample(answer, 1) for _ in range(answer.count())]
    answer.count()
    sigma = steps.Mean(answer, 1).deviation
    steps.Mean(answer, 1)
    left = answer.number()
    answer = probe.good('cut 0 count 100')
    answer.numbers(answer.count())
    space = g5.Found(answer)
    middle = time.monotonic()
    solution = Solution(probe.good('cc-solve 0'))
    after = time.monotonic()
    kind, values = coupled_answer(probe.good(f'cc-energy 1 {dyadic(one)} {dyadic(sigma)} 1 16'), 1, 1)
    end = time.monotonic()
    probe.close()
    check(kind == (0, 1), 'kind of the energy')
    active, _, doubles, singles, total, deviation, rest = (1000*float(v) for v in values[:7])
    f, second, magnitude = float(values[9]), 1000*float(space.total), 1000*float(left)
    whole, exact_active, exact_space, exact_f, exact = WHOLE_HE
    print(f'{len(space.levels)} active orbitals: E2 {second:.6f}, E_act {active:.6f}, f {f:.5f} +- '
          f'{float(values[10]):.5f}, outside {doubles:.6f}, singles {singles:.6f}, E_cc {total:.6f} +- '
          f'{deviation:.6f}, left {rest:.6f} mEh; {solution.iterations} iterations. {middle-start:.0f} s '
          f'before, {after-middle:.0f} s CCSD, {end-after:.0f} s outside')
    added = exact-exact_active
    print(f'check 1a: without noise {exact:.6f} less the whole basis {whole:.6f}: {exact-whole:.6f} of '
          f'{0.06*abs(added):.6f} allowed; f {exact_f:.6f}')
    print(f'check 1b: E_cc less the value without noise {total-exact:.6f} = '
          f'{(total-exact)/deviation:.2f} standard deviations')
    check(abs(active-exact_active) < 0.001 and abs(second-exact_space) < 0.001, 'another active space')
    check(abs(exact-whole) <= 0.06*abs(added), 'check 1a')
    check(abs(total-exact) <= 4*deviation+f*magnitude, 'check 1b')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('test', choices=['energy', 'residual', 'amplitudes', 'special', 'scatter', 'far', 'he'])
    parser.add_argument('name', nargs='?', help='a set')
    parser.add_argument('--bits', type=int, default=53, choices=g5.TYPES)
    parser.add_argument('--program', required=True, help='mahoqc-gausslet-scf')
    parser.add_argument('--probe', required=True, help='test_gausslet_cc')
    args = parser.parse_args()
    dyadic.bits = args.bits
    getcontext().prec = math.ceil((args.bits+64)*math.log10(2))+4
    getcontext().Emin, getcontext().Emax = -999999999, 999999999
    with tempfile.TemporaryDirectory() as directory:
        if args.name:
            {'energy': test_energy, 'residual': test_residual,
             'amplitudes': test_amplitudes}[args.test](args, args.name, directory)
        else:
            {'special': test_special, 'scatter': test_scatter, 'far': test_far,
             'he': test_he}[args.test](args, directory)


if __name__ == '__main__':
    main()
