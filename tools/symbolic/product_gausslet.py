#!/usr/bin/env python3
"""Independent verification of the product basis and its one-body operator (G2, part A).

Equations: GPB-EQ-001 to GPB-EQ-005 and GPB-EQ-008 of the formulation; GPB-EQ-101 to
GPB-EQ-105, GPB-EQ-111, GPB-EQ-112 and GPB-EQ-114 of docs/derivations/gausslet/product-basis.md;
CGS-EQ-101 for 1/r. Criteria: docs/verification/gausslet-product.md. This is high-precision
numerics, not symbolic proof.

The probe prints numbers of production only. This program owns all expected values:

elements    one-dimensional integrals by Gauss-Legendre panels in x, with the amplitudes, the
            map and the density of the checker of G1, multiplied by an own index loop;
1/r         the same panels for the nodes of Gauss-Legendre panels in ln(tau);
actions     the stored factors, multiplied element by element in higher precision;
plans       centers, sites, groups and sizes from the request alone;
energies    quotients of the printed vectors in integer arithmetic, against -Z^2/2 and
            tools/symbolic/solve_two_centers.py.

Common inputs are the amplitudes of the line, the definition of the map and the request.
Assumptions: charges, core sizes, strength, spacing and exponents positive, all real.
"""
import argparse
import itertools
import math
import multiprocessing
import random
import subprocess
from fractions import Fraction
from pathlib import Path

from mpmath import mp, mpf
from mpmath.libmp import mpf_exp, to_fixed

import integrate_gausslet as one
import solve_two_centers
from integrate_gausslet import check, decode, encode, rounded, within

SEED = 20261226
AXES = 'xyz'
GOAL = {24: 12, 53: 40, 113: 80, 256: 80}
FULL_SUM = ('1e-10', '75', '4e4')  # of the plan, 95 terms
FEW_TERMS = ('0.5', '12', '1000')  # six exponents, no approximation of 1/r
WORKERS = 3  # one for each axis; CTest reserves as many processors
CEILING = 1e-6  # hartree, field `attraction` of the pilot systems


# One axis by panels in x -----------------------------------------------------

class Panels:
    """Integrals of one mapped basis with two Gauss-Legendre rules on every panel.

    Panels of half a site, divided at the centers. The value is that of the finer rule; its
    uncertainty is four times the difference of the two, and the functions beyond the panels.
    """

    def __init__(self, words, p, mapping, first, last):
        wide = p > 53
        self.map, self.first, self.last, self.n = mapping, first, last, last-first+1
        self.orders = (22, 26) if wide else (11, 14)
        self.k = 72 if wide else 34  # steps of the central differences
        self.bits = 260 if wide else 130
        self.reach = 210 if wide else 72  # bits of the Gaussian that is kept
        self.g = one.Function(words, self.bits)
        cells = self.g.cells
        goal, tail = 2.**-(126 if wide else 60), 0.
        for k in reversed(range(len(cells))):
            tail += 4*(cells[k]+max(cells)*cells[k])
            if tail > goal:
                break
            self.halo, self.tail = k, mpf(tail)
        self.breaks = sorted(
            {mapping.locate(mpf(k)/2) for k in range(2*(first-self.halo), 2*(last+self.halo)+1)} |
            set(mapping.centers))
        self.steep = []
        self.smooth = [self.points(self.breaks, order, self.steep) for order in self.orders]

    def pairs(self, f, factor):
        """Weighted products of all pairs, column by column."""
        bits, products = self.bits, []
        factor = to_fixed(factor._mpf_, bits)
        for j in range(self.n):
            right = f[j]*factor >> bits
            products += [f[i]*right >> bits for i in range(j+1)]
        return products

    def points(self, breaks, order, steep=None):
        """Positions with their products; the sums of the kinetic energy go to `steep`."""
        result, sums = [], [0]*(self.n*(self.n+1)//2)
        for a, b in zip(breaks, breaks[1:]):
            for t, w in one.legendre(order):
                x, weight = (a+b)/2+(b-a)/2*t, (b-a)/2*w
                h = self.map.step(x, self.k)
                far = 1 if steep is None else 2
                u = {m: self.map.u(x+m*h) for m in range(-far, far+1)}
                density = (u[1]-u[-1])/(2*h)
                f = self.g.values(u[0], self.first, self.last)
                result.append((x, self.pairs(f, weight*density)))
                if steep is not None:
                    # chi'(x) by differences of sqrt(du/dx) G(u).
                    left, right = (int(mp.ldexp(mp.sqrt((u[m+1]-u[m-1])/(2*h))/(2*h), self.bits))
                                   for m in (-1, 1))
                    c, d = (self.g.values(u[m], self.first, self.last) for m in (-1, 1))
                    slopes = [(q*right-r*left) >> self.bits for q, r in zip(d, c)]
                    sums = [v+y for v, y in zip(sums, self.pairs(slopes, weight/2))]
        if steep is not None:
            steep.append([mpf((v, -self.bits)) for v in sums])
        return result

    @staticmethod
    def spread(found):
        return 4*max(abs(a-b) for a, b in zip(*found))

    def kinetic(self):
        largest = max(self.map.density(self.map.locate(j), self.k)
                      for j in range(self.first, self.last+1))
        return self.steep[1], self.spread(self.steep)+self.tail*largest**2

    def total(self, points, exponent, center):
        bits, sums = self.bits, [0]*(self.n*(self.n+1)//2)
        limit = bits*math.log(2)
        for x, products in points:
            y = exponent*(x-center)**2
            if y > limit:
                continue
            fall = to_fixed(mpf_exp((-y)._mpf_, bits+20), bits)
            for k, w in enumerate(products):
                sums[k] += w*fall
        return [mpf((v, -2*bits)) for v in sums]

    def gaussian(self, exponent, center, both=True):
        """Upper triangle of I and its uncertainty, or only the values by the finer rule."""
        width = 1/mp.sqrt(exponent)
        sets, tail = self.smooth, self.tail
        if float(width)*self.map.rough(center) < 0.6:  # own panels around the center
            reach = width*mp.sqrt(self.reach*mp.ln2)
            low, high = max(self.breaks[0], center-reach), min(self.breaks[-1], center+reach)
            if low >= high:
                return [mpf(0)]*(self.n*(self.n+1)//2), tail
            if self.breaks[0] < center-reach and center+reach < self.breaks[-1]:
                tail = mpf(2)**-self.reach  # of the Gaussian, times a norm of one
            steps = int(reach/width)+1
            inner = {center+k*width for k in range(-steps, steps+1)} | set(self.breaks)
            breaks = sorted({low, high} | {b for b in inner if low < b < high})
            sets = [self.points(breaks, order) for order in self.orders[0 if both else 1:]]
        elif not both:
            sets = sets[1:]
        found = [self.total(points, exponent, center) for points in sets]
        if not both:
            return found[0], None
        return found[1], self.spread(found)+tail


def side(job):
    """Integrals of one axis, in a process of its own."""
    mp.prec, words, p, mapping, first, last, places, exponents, both = job
    panels = Panels(words, p, mapping, first, last)
    return panels.kinetic(), {x: [panels.gaussian(z, x, both) for z in exponents] for x in places}


# The probe -------------------------------------------------------------------

class Tokens:
    def __init__(self, words):
        self.words = iter(words)

    def int(self):
        return int(next(self.words))

    def number(self):
        return decode(next(self.words))

    def ints(self):
        return [self.int() for _ in range(self.int())]

    def numbers(self, count=None):
        return [self.number() for _ in range(self.int() if count is None else count)]

    def record(self):
        return one.record([next(self.words) for _ in range(4+len(one.RECORD))])

    def end(self):
        check(next(self.words, None) is None, 'output of the probe')


class Axis:
    def __init__(self, t):
        self.centers, self.cores = t.numbers(), t.numbers()
        self.strength, self.spacing, self.offset = t.number(), t.number(), t.number()
        self.first, self.last = t.int(), t.int()
        self.center, self.distances = t.ints(), t.numbers()
        self.projections, self.projection = t.numbers(), t.ints()
        self.n = self.last-self.first+1

    def key(self):
        return (self.centers, self.cores, self.strength, self.spacing, self.offset, self.first,
                self.last)

    def map(self, p):
        m = one.Map(p, self.centers, self.cores, self.strength, self.spacing, self.offset)
        check((m.centers, m.cores, m.strength, m.spacing, m.offset) ==
              (self.centers, self.cores, self.strength, self.spacing, self.offset), 'stored map')
        return m


class Plan:
    """Output of `plan` or `drop`."""

    def __init__(self, row):
        t = Tokens(row)
        self.axes = [Axis(t) for _ in range(3)]
        self.sets = [t.int() for _ in range(3)]
        self.exponents, self.weights = t.numbers(), t.numbers()
        self.step, self.node, self.alias, self.merged, self.rounding = t.numbers(5)
        self.charged, groups = t.int(), t.int()
        self.groups = [t.ints() for _ in range(groups)]
        self.functions, self.factor_bytes, self.grouped_bytes, self.workspace_bytes, \
            self.dense_bytes, self.operations = (t.int() for _ in range(6))
        self.repulsion = next(iter(t.numbers(1)), None) if len(row) and self.more(t) else None

    @staticmethod
    def more(t):
        head = next(t.words, None)
        if head is None:
            return False
        t.words = itertools.chain([head], t.words)
        return True

    @property
    def shape(self):
        return [a.n for a in self.axes]

    @property
    def terms(self):
        return len(self.exponents)

    def triple(self, i):
        nx, ny, _ = self.shape
        return i % nx, i//nx % ny, i//(nx*ny)

    def index(self, t):
        nx, ny, _ = self.shape
        return t[0]+nx*(t[1]+ny*t[2])


class Matrices:
    """Matrices of one set of factors with their records."""

    def __init__(self, t):
        self.n, count = t.int(), t.int()
        self.records = [t.record() for _ in range(count)]
        self.values = []
        for _ in range(count):
            values = t.numbers(self.n**2)
            self.values.append([values[j*self.n:(j+1)*self.n] for j in range(self.n)])

    def error(self, k):
        """Estimate of every element, absolute."""
        return self.records[k]['total']*self.records[k]['scale']


class Factors:
    def __init__(self, row, plan):
        t = Tokens(row)
        self.plan, self.sets = plan, []
        for _ in range(t.int()):
            sites = [(t.number(), t.number()) for _ in range(t.int())]
            self.sets.append((sites, Matrices(t), Matrices(t), Matrices(t)))
        t.end()

    def overlap(self, axis):
        return self.sets[self.plan.sets[axis]][1]

    def kinetic(self, axis):
        return self.sets[self.plan.sets[axis]][2]

    def gaussian(self, axis, nucleus, term):
        """One matrix and the estimate of its elements."""
        x = self.sets[self.plan.sets[axis]][3]
        k = term+self.plan.terms*self.plan.axes[axis].projection[nucleus]
        return x.values[k], x.error(k)


class Request:
    """A molecule and the request of a plan, all numbers rounded to p bits."""

    def __init__(self, p, nuclei, strength='0.28', core='1', spacing='10', margin=None, sites=None,
                 alignment=('first',)*3, bits=None, more=(0, 0), sums=FEW_TERMS):
        def number(v):
            return v if isinstance(v, str) and 'p' in v or v in ('inf', 'nan') \
                else rounded(mpf(v), p)
        self.p, self.nuclei = p, [(z, [number(v) for v in x]) for z, x in nuclei]
        self.strength, self.core, self.spacing = map(number, (strength, core, spacing))
        self.margin = None if margin is None else number(margin)
        self.sites, self.alignment = sites, alignment
        self.bits, self.more = GOAL[p] if bits is None else bits, more
        self.sums = [number(v) for v in sums]

    @property
    def charges(self):
        return [z for z, _ in self.nuclei]

    def words(self):
        text = ['plan', len(self.nuclei)]
        for z, x in self.nuclei:
            text += [z, *map(encode, x)]
        text += map(encode, (self.strength, self.core, self.spacing))
        text += ['margin', encode(self.margin)] if self.sites is None else \
            ['sites', *itertools.chain(*self.sites)]
        return [*text, *self.alignment, self.bits, *self.more, *map(encode, self.sums)]


def upper(n):
    return [(i, j) for j in range(n) for i in range(j+1)]


def excess(a, e):
    """The right side of GPB-EQ-101 as a sum of nonnegative terms."""
    y, z = a[1]+e[1], a[2]+e[2]
    return e[0]*y*z+a[0]*e[1]*z+a[0]*a[1]*e[2]


class Product:
    """All checks of one precision."""

    def __init__(self, probe, p, line):
        self.probe, self.p = probe, p
        self.line, self.text = line, Path(line).read_text()
        self.words = self.text.split()
        self.eps = mpf(2)**-p
        self.source = random.Random(SEED)

    def sides(self, plan, places, exponents, both=True):
        """For each axis the kinetic energy, and I for each place and exponent."""
        jobs = [(mp.prec, self.words, self.p, axis.map(self.p), axis.first, axis.last,
                 sorted(set(x)), exponents, both) for axis, x in zip(plan.axes, places)]
        with multiprocessing.Pool(WORKERS) as pool:
            return pool.map(side, jobs)

    # Exchange with the probe

    def run(self, commands):
        text = self.text+'\n'+'\n'.join(' '.join(map(str, c)) for c in commands)+'\n'
        done = subprocess.run([self.probe, str(self.p)], input=text, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        check(done.returncode == 0, f'probe status {done.returncode}: {done.stderr[:300]}')
        rows = [line.split() for line in done.stdout.splitlines()]
        check(len(rows) == len(commands), 'answers of the probe')
        return rows

    def good(self, commands):
        rows = self.run(commands)
        for command, row in zip(commands, rows):
            check(row[0] == command[0], f'{command[0]}: {" ".join(row)[:300]}')
        return [row[1:] for row in rows]

    def vector(self, n, spread=6):
        """Numbers of both signs with p bits and different magnitudes."""
        return [mp.ldexp(mpf(self.source.getrandbits(min(self.p, 200)-1)*2+1) *
                         self.source.choice((1, -1)),
                         -min(self.p, 200)-self.source.randrange(spread)) for _ in range(n)]

    @staticmethod
    def given(x):
        return [len(x), *map(encode, x)]

    # Plans -------------------------------------------------------------------

    def planned(self, label, request, plan):
        """Every number of a plan from the request alone."""
        p, eps, charges = self.p, self.eps, request.charges
        work = mpf(2)**-max(p, 53)
        cores = [request.core*request.strength/z for z in charges]
        for i, axis in enumerate(plan.axes):
            x = [position[i] for _, position in request.nuclei]
            # GPB-EQ-003 in exact arithmetic; the tests keep clear of its rounding.
            order = sorted(range(len(x)), key=lambda a: (cores[a], a))
            made, center = [], {}
            for b in order:
                at = next((k for k, a in enumerate(made) if abs(x[a]-x[b]) <= cores[b]/4), None)
                if at is None:
                    at = len(made)
                    made.append(b)
                center[b] = at
            name = f'{label}, axis {AXES[i]}'
            check([center[a] for a in range(len(x))] == axis.center, f'{name}: centers')
            check([x[a] for a in made] == axis.centers, f'{name}: positions of the centers')
            check(all(abs(c/cores[a]-1) <= 3*eps for c, a in zip(axis.cores, made)),
                  f'{name}: core sizes')
            check(axis.spacing == request.spacing, f'{name}: outer spacing')
            mapping = axis.map(p)
            size = 64*(len(made)+4)*max(work, eps)*(2+abs(axis.offset))
            check(abs(mapping.u(axis.centers[0])) <= size, f'{name}: first center on site zero')
            if request.alignment[i] == 'both' and len(made) == 2:
                gap = abs(axis.centers[1]-axis.centers[0])
                length = sum(mp.asinh(gap/c) for c in axis.cores)
                site = mp.ceil(gap/axis.spacing+length/request.strength)
                site *= 1 if axis.centers[1] > axis.centers[0] else -1
                check(abs(mapping.u(axis.centers[1])-site) <= size, f'{name}: second center')
                check(axis.strength < request.strength, f'{name}: lowered strength')
            else:
                check(axis.strength == request.strength, f'{name}: strength')
            if request.sites is None:
                ends = min(axis.centers)-request.margin, max(axis.centers)+request.margin
                check((axis.first, axis.last) == (mp.ceil(mapping.u(ends[0])),
                                                  mp.floor(mapping.u(ends[1]))), f'{name}: sites')
            else:
                check((axis.first, axis.last) == tuple(request.sites[i]), f'{name}: sites')
            for value, distance in zip(x, axis.distances):
                u = mapping.u(value)
                check(abs(abs(u-mp.nint(u))-distance) <= size, f'{name}: distance from a site')
            distinct = list(dict.fromkeys(x))
            check(axis.projections == distinct and
                  [distinct[k] for k in axis.projection] == x, f'{name}: projections')
        # Shared factors.
        keys = [(a.key(), a.projections) for a in plan.axes]
        expected = []
        for key in keys:
            first = keys.index(key)
            expected.append(expected[first] if first < len(expected) else
                            max(expected, default=-1)+1)
        check(plan.sets == expected, f'{label}: shared factors')
        self.grouped(label, plan, len(charges))
        # Sizes; the bytes of one number are those of the two vectors.
        nx, ny, nz = plan.shape
        n, terms, groups = nx*ny*nz, plan.terms, len(plan.groups)
        number, rest = divmod(plan.workspace_bytes, 2*n)
        check(rest == 0 and number == {24: 4, 53: 8, 113: 16}.get(p, number) and number*8 >= p,
              f'{label}: workspace')
        matrices = {s: (terms*len(a.projections)+2)*a.n**2 for s, a in zip(plan.sets, plan.axes)}
        grouped = sum(len(g) > 1 for g in plan.groups)*terms*plan.shape[plan.charged]**2
        check((plan.functions, plan.dense_bytes, plan.operations, plan.factor_bytes,
               plan.grouped_bytes) ==
              (n, n*n*number, (terms*groups+1)*n*(nx+ny+nz), number*sum(matrices.values()),
               number*grouped), f'{label}: sizes')
        if plan.repulsion is not None:  # the closed form GEO-EQ-004
            total = mpf(0)
            for (z, a), (y, b) in itertools.combinations(request.nuclei, 2):
                square = sum((Fraction(*self.ratio(s))-Fraction(*self.ratio(t)))**2
                             for s, t in zip(a, b))
                total += z*y/mp.sqrt(mpf(square.numerator)/square.denominator)
            within('nuclear repulsion', plan.repulsion-total, 8*len(charges)**2*eps*(total or 1))

    @staticmethod
    def ratio(v):
        sign, man, exponent, _ = v._mpf_
        value = Fraction(int(man))*Fraction(2)**exponent*(-1 if sign else 1)
        return value.numerator, value.denominator

    def grouped(self, label, plan, nuclei):
        """Fewest groups; z before y before x."""
        best = None
        for third in (2, 1, 0):
            others = [plan.axes[i].projection for i in range(3) if i != third]
            groups = {}
            for a in range(nuclei):
                groups.setdefault(tuple(o[a] for o in others), []).append(a)
            if best is None or len(groups) < len(best[1]):
                best = third, list(groups.values())
        check((plan.charged, plan.groups) == best, f'{label}: groups')

    # Estimates and exact products of the stored factors -----------------------

    def matrix(self, row, n):
        t = Tokens(row)
        check(t.int() == n, 'order of the matrix')
        values = t.numbers(n*n)
        t.end()
        return [values[j*n:(j+1)*n] for j in range(n)]

    def tolerances(self, plan, factors, charges):
        """GPB-EQ-101 for every element, the kinetic terms and the dense rounding."""
        n, eps = plan.functions, float(self.eps)
        products = []
        for q, weight in enumerate(plan.weights):
            for a, z in enumerate(charges):
                three = [factors.gaussian(i, a, q) for i in range(3)]
                products.append((z*float(weight),
                                 [[[abs(float(v)) for v in row] for row in m] for m, _ in three],
                                 [float(e) for _, e in three]))
        kinetic = [(factors.kinetic(i).values[0], float(factors.kinetic(i).error(0)))
                   for i in range(3)]
        count = (plan.terms*len(charges)+8)*eps
        place = [plan.triple(i) for i in range(n)]
        result = {}
        for i, j in upper(n):
            a, b = place[i], place[j]
            error = size = 0.
            for weight, values, e in products:
                m = [values[k][b[k]][a[k]] for k in range(3)]
                error += weight*excess(m, e)
                size += weight*m[0]*m[1]*m[2]
            for k in range(3):
                if all(a[m] == b[m] for m in range(3) if m != k):
                    error += kinetic[k][1]
                    size += abs(float(kinetic[k][0][b[k]][a[k]]))
            result[i, j] = error*(1+1e-9)+count/(1-count)*size*(1+1e-9)
        return result

    def oracle(self, plan, charges, places=None):
        """Elements of h with panels; `places` replaces the positions of the nuclei."""
        n = plan.functions
        x = places or [[axis.projections[k] for k in axis.projection] for axis in plan.axes]
        found = self.sides(plan, x, plan.exponents)
        kinetic = [k for k, _ in found]
        sides = [[values[v] for v in row] for (_, values), row in zip(found, x)]
        spot = {pair: k for m in range(max(plan.shape)) for k, pair in
                enumerate(upper(m+1))}
        place = [plan.triple(i) for i in range(n)]

        def at(a, b):
            return spot[(a, b) if a <= b else (b, a)]
        values, doubts = {}, {}
        terms = [(z*w, [sides[i][a][q] for i in range(3)])
                 for q, w in enumerate(plan.weights) for a, z in enumerate(charges)]
        for i, j in upper(n):
            a, b = place[i], place[j]
            k = [at(s, t) for s, t in zip(a, b)]
            value, doubt = mpf(0), 0.
            for weight, three in terms:
                m = [three[s][0][k[s]] for s in range(3)]
                value -= weight*m[0]*m[1]*m[2]
                doubt += float(weight)*excess([abs(float(v)) for v in m],
                                              [float(t[1]) for t in three])
            for s in range(3):
                if all(a[m] == b[m] for m in range(3) if m != s):
                    value += kinetic[s][0][k[s]]
                    doubt += float(kinetic[s][1])
            values[i, j], doubts[i, j] = value, doubt
        return values, doubts

    def exact(self, plan, factors, charges, v, absolute=False, parts='VT'):
        """h v, or the sum of absolute terms, from the single factors axis by axis."""
        nx, ny, nz = plan.shape
        read = abs if absolute else (lambda x: x)
        v = list(map(read, v))
        out = [mpf(0)]*len(v)

        def along(m, x, stride, size):
            """Own loop: sum over the index with this stride."""
            result = []
            for i in range(len(x)):
                k = i//stride % size
                base = i-k*stride
                row = m[k]
                result.append(mp.fdot((row[s], x[base+s*stride]) for s in range(size)))
            return result
        steps = (1, nx), (nx, ny), (nx*ny, nz)
        if 'V' in parts:
            for q, weight in enumerate(plan.weights):
                for a, z in enumerate(charges):
                    x = v
                    for i, (stride, size) in enumerate(steps):
                        m = [list(map(read, row)) for row in factors.gaussian(i, a, q)[0]]
                        x = along(m, x, stride, size)
                    for i, value in enumerate(x):
                        out[i] += (1 if absolute else -1)*z*weight*value
        if 'T' in parts:
            for i, (stride, size) in enumerate(steps):
                m = [list(map(read, row)) for row in factors.kinetic(i).values[0]]
                for k, value in enumerate(along(m, v, stride, size)):
                    out[k] += value
        return out

    def count(self, plan, charges):
        """Roundings of one path through the action of h, from the text of the design."""
        nx, ny, nz = plan.shape
        return 2*(nx+ny)+(plan.terms*len(plan.groups)+1)*nz+len(charges)+2

    # Groups of checks --------------------------------------------------------

    def cases(self):
        """Two unequal nuclei off all axes on 3 x 4 x 5 sites."""
        return Request(self.p, [(3, ('0.1', '-0.15', '0.2')), (1, ('0.9', '0.7', '-1.1'))],
                       sites=((-1, 1), (-2, 1), (-1, 3)), alignment=('first', 'both', 'first'),
                       sums=FEW_TERMS if self.p > 53 else ('1e-2', '20', '1e3'))

    def compared(self, label, request, places=None, wrong=None):
        """All elements against the panels with the stored sum."""
        rows = self.good([request.words(), ['prepare'], ['matrix', 2**40]])
        plan = Plan(rows[0])
        self.planned(label, request, plan)
        factors = Factors(rows[1], plan)
        n = plan.functions
        found = self.matrix(rows[2], n)
        charges = request.charges
        limits = self.tolerances(plan, factors, charges)
        values, doubts = self.oracle(plan, charges, places)
        largest = max(abs(v) for row in found for v in row)
        if self.p == 53:
            within(f'{label}: largest tolerance / ceiling 2^-30',
                   max(limits[k]+2*doubts[k] for k in limits), mpf(2)**-30*largest)
        for i, j in upper(n):
            check(found[j][i] == found[i][j], f'{label}: symmetry')
            limit = limits[i, j]+2*doubts[i, j]
            within(f'{label}: element, panels', found[j][i]-values[i, j], limit)
        within(f'{label}: uncertainty of the panels / estimate of production',
               max(doubts[k]/limits[k] for k in limits), 1)
        if wrong:  # an operator with other positions must be told apart
            others, more = self.oracle(plan, charges, wrong)
            check(max(abs(others[k]-values[k])/(limits[k]+doubts[k]+more[k]) for k in limits) > 100,
                  f'{label}: test cannot see the merged positions')
        print(f'  {label}: {plan.shape} sites, {plan.terms} terms, groups {plan.groups}',
              flush=True)
        return plan, factors, found, limits

    def elements(self):
        self.compared('elements', self.cases())

    def full(self):
        """The same set with the sum of the pilot systems."""
        request = self.cases()
        request.sums = [rounded(mpf(v), self.p) for v in FULL_SUM]
        self.compared('elements, 95 terms', request)

    def fields(self, label, plan, factors, charges, found):
        """The fields of the record of errors, GPB-EQ-102, GPB-EQ-103 and GPB-EQ-114."""
        shape, form = plan.shape, mpf(3)/2
        kinetic = sum(n*factors.kinetic(i).error(0) for i, n in enumerate(shape))
        defects = []
        for i, n in enumerate(shape):
            s = factors.overlap(i)
            rows = [sum(abs(v-(a == b)) for b, v in enumerate(row))
                    for a, row in enumerate(s.values[0])]
            defects.append(max(rows)+n*s.error(0))
        metric = mp.fprod(1+d for d in defects)-1
        attraction = mpf(0)
        for q, weight in enumerate(plan.weights):
            for a, z in enumerate(charges):
                norms, errors = [], []
                for i, n in enumerate(shape):
                    matrix, e = factors.gaussian(i, a, q)
                    trace = max(sum(matrix[k][k] for k in range(n)), 0)
                    errors.append(n*e)
                    norms.append(min(1+defects[i], trace+n*e)+n*e)
                attraction += z*weight*(mp.fprod(m+e for m, e in zip(norms, errors)) -
                                        mp.fprod(norms))
        whole = attraction+(1+metric)*kinetic+metric*form
        for name, value, own in zip(('kinetic', 'metric', 'attraction', 'form'), found,
                                    (kinetic, metric, attraction, whole)):
            check(0 <= value/own-1 <= mpf(2)**-18 if own else value == 0,
                  f'{label}: field {name}: {mp.nstr(value, 10)}, own {mp.nstr(own, 10)}')

    def action(self, label, request, commands=(), charges=None):
        """h, its kinetic part and its bound for two vectors against the stored factors."""
        charges = charges or request.charges
        plan = Plan(self.good([request.words()])[0])
        n = math.prod(plan.shape)
        u, v = self.vector(n), self.vector(n)
        shift = rounded(mpf('0.7'), self.p)
        form = encode(mpf(3)/2)
        rows = self.good([request.words(), ['prepare'], *commands, ['errors', form],
                          *([name, *self.given(x)] for x in (u, v)
                            for name in ('apply', 'rounding', 'kinetic')),
                          ['inverse', encode(shift), *self.given(u)]])
        plan, factors = Plan(rows[0]), None
        factors = Factors(rows[1], plan)
        rows = rows[2+len(commands):]
        self.fields(label, plan, factors, charges, Tokens(rows[0]).numbers(4))
        images, bounds = [], []
        nu = self.count(plan, charges)
        eps = self.eps
        high = mpf(2)**(20-mp.prec)  # of this comparison
        for x, (h, b, t) in zip((u, v), (rows[1:4], rows[4:7])):
            h, t = Tokens(h).numbers(), Tokens(t).numbers()
            tokens = Tokens(b)
            check(tokens.int() == nu, f'{label}: count of the roundings')
            b = tokens.numbers()
            value = self.exact(plan, factors, charges, x)
            size = self.exact(plan, factors, charges, x, True)
            smallest, least = nu*eps/(1-nu*eps), mpf(2)**(one.NORMAL[self.p]+80)
            most = mpf('1.01')*nu*eps/(1-2*nu*eps)
            for i in range(n):
                within(f'{label}: rounding of the action / bound', h[i]-value[i],
                       b[i]+high*size[i])
                check(b[i] >= smallest*size[i], f'{label}: bound of the rounding too small')
                check(b[i] <= most*size[i]+least, f'{label}: bound of the rounding too large')
            value = self.exact(plan, factors, charges, x, parts='T')
            size = self.exact(plan, factors, charges, x, True, 'T')
            most = (sum(plan.shape)+2)*eps*mpf('1.01')
            for i in range(n):
                within(f'{label}: kinetic action', t[i]-value[i], most*size[i])
            images.append(h)
            bounds.append(b)
        # u.hv = v.hu with exact inner products.
        gap = mp.fdot(u, images[1])-mp.fdot(v, images[0])
        limit = mp.fdot(map(abs, u), bounds[1])+mp.fdot(map(abs, v), bounds[0])
        within(f'{label}: symmetry of the action', gap, limit)
        self.inverted(label, plan, factors, shift, u, Tokens(rows[7]).numbers())
        print(f'  {label}: groups {plan.groups} on axis {AXES[plan.charged]}, {nu} roundings',
              flush=True)
        return plan, factors

    def inverted(self, label, plan, factors, shift, x, y):
        back = self.exact(plan, factors, (), y, parts='T')
        rest = mp.sqrt(mp.fsum((t+shift*s-r)**2 for t, s, r in zip(back, y, x)))
        largest = sum(max(mp.eigsy(mp.matrix(factors.kinetic(i).values[0]), eigvals_only=True))
                      for i in range(3))
        limit = 1000*self.eps*sum(plan.shape)*(1+largest/shift)*mp.sqrt(mp.fsum(s*s for s in x))
        within(f'{label}: shifted inverse', rest, limit)

    def atom(self):
        """One nucleus: the three axes share one set of factors."""
        mp.prec = max(4*self.p+60, 400)
        plan, _ = self.action('atom', Request(self.p, [(2, ('0', '0', '0'))], sites=((-1, 1),)*3))
        check(plan.sets == [0, 0, 0], 'atom: one set of factors')

    def actions(self):
        """Off the axes: every nucleus is a group."""
        mp.prec = max(4*self.p+60, 400)
        self.action('two groups', self.cases())

    def linear(self):
        """A linear molecule along each axis, with one group."""
        mp.prec = max(4*self.p+60, 400)
        sites = (-1, 1), (-2, 1), (-1, 3)
        for i in range(3):
            def at(v, i=i):
                return tuple(v if k == i else '0.25' for k in range(3))
            plan, _ = self.action(f'linear along {AXES[i]}', Request(
                self.p, [(3, at('0')), (1, at('1.5')), (2, at('-1'))], sites=sites,
                sums=FEW_TERMS))
            check(plan.charged == i and plan.groups == [[0, 1, 2]], 'one group')

    def groups(self):
        """Three nuclei of which two agree in two projections, and none in all three axes."""
        mp.prec = max(4*self.p+60, 400)
        sites = (-1, 1), (-1, 2), (-2, 2)
        plan, _ = self.action('bent', Request(
            self.p, [(3, ('0', '0', '0')), (1, ('0', '1.25', '0')), (2, ('0', '-0.5', '1'))],
            sites=sites, sums=FEW_TERMS))
        check(plan.charged == 1 and plan.groups == [[0, 1], [2]], 'groups of the bent molecule')
        # One projection of the second nucleus differs by the last bit.
        near = one.adjacent(mpf('0.25'), self.p, True)
        plan, _ = self.action('almost linear', Request(
            self.p, [(3, ('0.25', '0', '0')), (1, (near, '0', '1.25'))], sites=sites,
            sums=FEW_TERMS))
        check(len(plan.groups) == 2 and len(plan.axes[0].centers) == 1, 'almost linear molecule')
        # Contributions that cancel in a group: the bound keeps their absolute sum.
        request = Request(self.p, [(1, ('0', '0', '0')), (1, ('0', '0', '1'))],
                          sites=((0, 0), (0, 0), (0, 1)), sums=FEW_TERMS)
        plan = Plan(self.good([request.words()])[0])
        third = rounded(mpf(1)/3, self.p)
        inject = []
        for q in range(plan.terms):
            for k, sign in ((q, 1), (q+plan.terms, -1)):
                values = [sign*v for v in (third, third/2, third/2, third)]
                inject.append(['inject', 'gaussian', plan.sets[2], k, *self.given(values),
                               encode(mpf(0))])
        # Without kinetic energy, which would hide the attraction.
        inject += [['inject', 'kinetic', k, 0, *self.given([mpf(0)]*n**2), '0p0']
                   for k, n in dict(zip(plan.sets, plan.shape)).items()]
        rows = self.good([request.words(), ['prepare'], *inject, ['rounding', 2, '1p0', '1p0']])
        factors, t = Factors(rows[1], plan), Tokens(rows[-1])
        nu, bound = t.int(), t.numbers()
        size = mp.fsum(w*2*(third+third/2)*factors.gaussian(0, 0, q)[0][0][0] *
                       factors.gaussian(1, 0, q)[0][0][0] for q, w in enumerate(plan.weights))
        check(min(bound) >= nu*self.eps*size, 'groups that cancel: bound of the rounding')

    def underflow(self):
        """Vectors at the end of the range: losses that no relative bound covers."""
        mp.prec = 2*abs(one.NORMAL[self.p])+400
        request = self.cases()
        least = mpf(2)**(one.NORMAL[self.p]-self.p+1)
        x = [self.source.randrange(-2**12, 2**12)*least
             for _ in range(math.prod(b-a+1 for a, b in request.sites))]
        rows = self.good([request.words(), ['prepare'], ['apply', *self.given(x)],
                          ['rounding', *self.given(x)]])
        plan = Plan(rows[0])
        factors, t = Factors(rows[1], plan), Tokens(rows[3])
        nu, bound = t.int(), t.numbers()
        value = self.exact(plan, factors, request.charges, x)
        size = self.exact(plan, factors, request.charges, x, True)
        errors = [abs(a-b) for a, b in zip(Tokens(rows[2]).numbers(), value)]
        check(min(bound) > 0, 'underflow: no allowance')
        for error, b in zip(errors, bound):
            within('underflow in the action / bound', error, b)
        check(any(e > 2*nu*self.eps*s for e, s in zip(errors, size)), 'no loss by underflow')
        print('  underflow: covered by the allowance')

    def single(self):
        """One function on each axis, three sets. All values will be declared, so the
        integrals behind them need no accuracy."""
        request = Request(self.p, [(2, ('0', '0', '0'))], sites=((0, 0), (1, 1), (2, 2)),
                          sums=FEW_TERMS, bits=10)
        plan = Plan(self.good([request.words()])[0])
        check(plan.sets == [0, 1, 2], 'three sets')
        return request, plan

    def injected(self):
        """GPB-EQ-101 and GPB-EQ-103 with declared large errors; one function on each axis."""
        request, plan = self.single()
        a, e = (mpf(1)/4, mpf(1)/8, mpf(3)/8), (mpf(1)/8, mpf(1)/4, mpf(1)/16)
        commands = [['inject', 'gaussian', i, q, *self.given([a[i]]), encode(e[i])]
                    for i in range(3) for q in range(plan.terms)]
        commands += [['inject', 'overlap', i, 0, *self.given([mpf(1)]), encode(mpf(i)/64)]
                     for i in range(3)]
        commands += [['inject', 'kinetic', i, 0, *self.given([mpf(1)]), encode(mpf(1)/2**(i+4))]
                     for i in range(3)]
        rows = self.good([request.words(), ['prepare-only'], *commands, ['errors', encode(mpf(3))]])
        kinetic, metric, attraction, form = Tokens(rows[-1]).numbers(4)
        # With 1 x 1 matrices a true factor a + e is possible: the change is the product.
        actual = 2*sum(plan.weights)*(mp.fprod(x+y for x, y in zip(a, e))-mp.fprod(a))
        check(attraction >= actual, 'declared errors: a possible change above the bound')
        norms = [min(1+mpf(i)/64, x+y)+y for i, (x, y) in enumerate(zip(a, e))]
        bound = 2*sum(plan.weights)*(mp.fprod(x+y for x, y in zip(norms, e))-mp.fprod(norms))
        delta = (1+mpf(1)/64)*(1+mpf(2)/64)-1
        whole = bound+(1+delta)*mpf(7)/64+delta*3
        for name, value, own in (('attraction', attraction, bound), ('metric', metric, delta),
                                 ('kinetic', kinetic, mpf(7)/64), ('form', form, whole)):
            check(0 <= value/own-1 <= mpf(2)**-18, f'declared errors: {name}')
        print('  declared errors: fields')

    def lost(self):
        """Declared errors whose products leave the range of the preparation type.

        The factors are 1 x 1 matrices of three sets, the charge is 2.
        """
        request, plan = self.single()

        def give(kind, axes, matrices, value, *record):
            """One value in some matrices, then the scale, the rounding and D of the record."""
            return [x for i in axes for k in matrices for x in (
                ['inject', kind, i, k, *self.given([value]), '0p0'],
                ['declare', kind, i, k, *map(encode, record)])]
        work = max(self.p, 53)
        zero, one_, bits = mpf(0), mpf(1), -one.NORMAL[work]+work
        root, cube = mpf(2)**-(bits//2+5), mpf(2)**-(bits//3+5)
        every, ask = range(3), ['errors', '0p0']
        commands = [*give('overlap', every, [0], one_, one_, zero, zero),
                    *give('kinetic', every, [0], zero, one_, zero, zero),
                    *give('gaussian', every, range(1, plan.terms), zero, one_, zero, zero),
                    # Values 0 with the errors e: norms 2e, thus 27 e^3 - 8 e^3.
                    *give('gaussian', every, [0], zero, one_, cube, zero), ask,
                    *give('gaussian', every, [0], zero, one_, zero, zero),
                    *give('kinetic', [0], [0], zero, root, root, zero), ask,
                    *give('kinetic', [0], [0], zero, one_, zero, root), ask,
                    *give('kinetic', [0], [0], zero, one_, zero, zero),
                    *give('overlap', [0], [0], one_, one_, root, zero), ['errors', encode(root)]]
        single = range(3) if self.p in (53, 113) else ()  # c^3 has no value in binary32
        for i in single:  # one axis with an error, the two others with a value
            commands += [*give('gaussian', [i], [0], zero, one_, cube, zero),
                         *give('gaussian', [k for k in every if k != i], [0], cube, one_, zero,
                               zero), ask]
        rows = self.good([request.words(), ['prepare-only'], *commands])
        found = [Tokens(row).numbers(4) for c, row in zip(commands, rows[2:]) if c[0] == 'errors']
        room = mpf(2)**one.NORMAL[work]*32*(1+plan.weights[0])
        for (name, field, own), values in zip((
                ('three errors', 2, 2*plan.weights[0]*19*cube**3),
                ('error times scale', 0, root**2),
                ('square of the alternation', 0, root**2),
                ('metric times kinetic energy', 3, root**2),
                *((f'one error, axis {AXES[i]}', 2, 2*plan.weights[0]*cube**3) for i in single)),
                found, strict=True):
            check(own <= values[field] <= own*(1+mpf(2)**-18)+room,
                  f'products below the range: {name}: {mp.nstr(values[field], 5)}, own '
                  f'{mp.nstr(own, 5)}')
        print('  declared errors: products below the range')

    # Invariances --------------------------------------------------------------

    def dense(self, request, commands=(), charges=None):
        rows = self.good([request.words(), *commands, ['prepare'], ['matrix', 2**40]])
        plan = Plan(rows[len(commands)])
        if not commands:
            self.planned('invariance', request, plan)
        factors = Factors(rows[-2], plan)
        charges = charges or request.charges
        return plan, self.matrix(rows[-1], plan.functions), \
            self.tolerances(plan, factors, charges)

    def same(self, label, a, b, turn=lambda t: t):
        """Element (i, j) of `a` is element (turn i, turn j) of `b`."""
        plan, values, limits = a
        other, found, more = b
        place = [other.index(turn(plan.triple(i))) for i in range(plan.functions)]
        for i, j in upper(plan.functions):
            s, t = sorted((place[i], place[j]))
            within(f'invariance, {label}', values[j][i]-found[t][s], limits[i, j]+more[s, t])

    def dyadic(self):
        """A geometry whose numbers are exact in every type."""
        nuclei = [(3, ('0.125', '-0.25', '0.5')), (1, ('1', '0.75', '-1.25'))]

        def ask(nuclei, sites, **more):
            return Request(self.p, nuclei, sites=sites, spacing='8', sums=FEW_TERMS, **more)
        return nuclei, ((-1, 1), (-2, 1), (-1, 3)), ask

    def invariances(self):
        nuclei, sites, ask = self.dyadic()
        base = self.dense(ask(nuclei, sites))
        for order in ((1, 2, 0), (1, 0, 2)):
            other = self.dense(ask([(z, [x[k] for k in order]) for z, x in nuclei],
                                   [sites[k] for k in order]))
            self.same('order of the axes', base, other,
                      lambda t, order=order: tuple(t[k] for k in order))
            check([base[0].axes[k].key() for k in order] == [a.key() for a in other[0].axes],
                  'maps of permuted axes')
        turned = self.dense(ask([(z, [x[0], -mpf(x[1]), x[2]]) for z, x in nuclei],
                                (sites[0], (-1, 2), sites[2])))
        self.same('reflection', base, turned, lambda t: (t[0], 3-t[1], t[2]))
        # The order of the nuclei does not matter for different cores.
        swapped = self.dense(ask(nuclei[::-1], sites))
        self.same('order of the nuclei', base, swapped)
        check([a.key() for a in base[0].axes] == [a.key() for a in swapped[0].axes] and
              [a.center for a in base[0].axes] == [a.center[::-1] for a in swapped[0].axes],
              'order of the nuclei: maps')
        # The attraction is a sum over the nuclei on the same map.
        parts = [self.dense(ask(nuclei, sites), [['drop', 1-k]], [nuclei[k][0]]) for k in (0, 1)]
        plan, values, limits = base
        rows = self.good([ask(nuclei, sites).words(), ['prepare']])
        factors = Factors(rows[1], Plan(rows[0]))
        for i, j in upper(plan.functions):
            a, b = plan.triple(i), plan.triple(j)
            kinetic = sum(factors.kinetic(k).values[0][b[k]][a[k]] for k in range(3)
                          if all(a[m] == b[m] for m in range(3) if m != k))
            total = parts[0][1][j][i]+parts[1][1][j][i]-kinetic
            within('invariance, sum over the nuclei', values[j][i]-total,
                   limits[i, j]+parts[0][2][i, j]+parts[1][2][i, j])
        print('  invariances: axes, reflection, nuclei, sum')

    def translations(self):
        """Dyadic vectors; far away the positions allow a smaller goal only."""
        nuclei, sites, ask = self.dyadic()
        for move, bits in ((('0.5', '-0.25', '2'), None), (('1024', '1024', '-1024'), 30)):
            if self.p == 24 and bits:
                bits = 4
            start = self.dense(ask(nuclei, sites, bits=bits))
            other = self.dense(ask([(z, [mpf(a)+mpf(b) for a, b in zip(x, move)])
                                    for z, x in nuclei], sites, bits=bits))
            self.same('translation' if bits is None else 'translation by 1024', start, other)
        print('  invariances: translations')

    # Centers ------------------------------------------------------------------

    def centers(self):
        """GPB-EQ-003 with cores that are powers of two."""
        def ask(nuclei, alignment=('first',)*3, margin='4', **more):
            return Request(self.p, nuclei, strength='0.25', spacing='8', margin=margin,
                           alignment=alignment, sums=('0.5', '64', '100'), **more)

        def line(*places):
            """Nuclei along z with the given charges and positions."""
            return [(z, ('0', '0', v)) for z, v in places]
        quarter = mpf(1)/16  # of the core 1/4 of charge 1
        outside = one.adjacent(quarter, self.p, True)
        inside = one.adjacent(quarter, self.p, False)
        cases = [  # charges and positions, centers on z
            (line((4, 0), (1, inside)), [0, 0]),
            (line((4, 0), (1, quarter)), [0, 0]),  # equality is accepted
            (line((4, 0), (1, outside)), [0, 1]),
            (line((1, quarter), (4, 0)), [0, 0]),
            (line((1, outside), (4, 0)), [1, 0]),
            # Within a quarter of the larger core but not of the smaller one, 1/64.
            (line((4, 0), (1, quarter/2)), [0, 0]),
            # Chains: the second joins the first; the third is near the second only.
            (line((4, 0), (2, quarter/2), (1, 3*quarter/2)), [0, 0, 1]),
            (line((4, 0), (1, 3*quarter/2), (2, quarter/2)), [0, 1, 0]),
            (line((4, 0), (2, quarter/2+quarter/4), (1, 3*quarter/2)), [0, 1, 1]),
            # A nucleus near two centers belongs to the first one.
            (line((2, 0), (2, 3*quarter/4), (1, 3*quarter/8)), [0, 1, 0]),
            # Equal cores: the first of the input makes the center.
            (line((1, 0), (1, quarter/2)), [0, 0]),
            (line((1, quarter/2), (1, 0)), [0, 0])]
        requests = [ask(nuclei) for nuclei, _ in cases]
        for request, row, (nuclei, center) in zip(
                requests, self.good([r.words() for r in requests]), cases):
            plan = Plan(row)
            self.planned('centers', request, plan)
            check(plan.axes[2].center == center, f'centers of {nuclei}')
            check(plan.axes[0].center == [0]*len(nuclei) and len(plan.axes[0].centers) == 1 and
                  plan.axes[0].cores[0] == mpf(1)/4/max(request.charges) and
                  plan.sets[:2] == [0, 0], 'coinciding projections')
        # A factor of the cores that is not one, on both sides of a quarter of the core.
        for core, center in (('0.75', [0, 1]), ('1.5', [0, 0])):
            request = ask(line((4, 0), (1, quarter)), core=core)
            plan = Plan(self.good([request.words()])[0])
            self.planned('factor of the cores', request, plan)
            check(plan.axes[2].center == center, 'centers with a factor of the cores')
        # Both orders of two equal nuclei: valid and reproducible, center at the first.
        both = [Plan(row) for row in self.good([r.words() for r in requests[-2:]*2])]
        check([p.axes[2].centers for p in both] == [[0], [quarter/2]]*2 and
              [vars(a) for a in both[0].axes] == [vars(a) for a in both[2].axes],
              'equal cores in both orders')
        # Two centers on an axis: both on sites, or only the first.
        nuclei = [(2, ('0', '1.5', '0.5')), (1, ('1', '1.5', '-0.75'))]
        for alignment in itertools.product(('both', 'first'), repeat=3):
            request = ask(nuclei, alignment)
            self.planned('alignment', request, Plan(self.good([request.words()])[0]))
        print('  centers: limits, chains, equal cores, alignment')

    def merged(self):
        """An eighth of the larger core between two projections, one center."""
        # Every projection of the second nucleus is moved by an eighth of its core.
        request = Request(self.p, [(3, ('0', '0', '0')), (1, ('0.035', '-0.035', '0.75'))],
                          sites=((-1, 1), (0, 1), (-1, 1)),
                          sums=FEW_TERMS if self.p > 53 else ('1e-2', '20', '1e3'))
        wrong = [[mpf(0), mpf(0)], [mpf(0), mpf(0)], [v[1][2] for v in request.nuclei]]
        plan, *_ = self.compared('merged', request, wrong=wrong)
        check([a.center for a in plan.axes] == [[0, 0], [0, 0], [0, 1]], 'merged centers')

    def three(self):
        """Three nuclei whose projections on z are far apart; two of them off the sites."""
        request = Request(self.p, [(3, ('0', '0.1', '-0.3')), (2, ('0.4', '0', '2.25')),
                                   (1, ('0', '-0.3', '-3.5'))],
                          sites=((-1, 1), (0, 1), (11, 14)),
                          sums=FEW_TERMS if self.p > 53 else ('1e-1', '20', '1e3'))
        plan, *_ = self.compared('three centers', request)
        axis = plan.axes[2]
        check(axis.center == [0, 1, 2] and min(axis.distances[1:]) > mpf(2)/5,
              'three centers: nuclei off the sites')
        mp.prec = max(4*self.p+60, 400)
        self.action('three centers', request)

    # 1/r ----------------------------------------------------------------------

    def cells(self, mapping, first, last):
        """Bounds of |G| on cells of 1/16 of a site, and positions of all cell ends.

        Every primitive takes its extreme value in a cell. Floating point, with room for its
        rounding.
        """
        g, parts = one.Function(self.words, 130), 16
        height = float(mp.ldexp(mpf(g.height), -g.bits))
        reach = int((g.half+9*g.rho)/g.stride)+1
        steep, bounds = float(g.stride/g.rho), {}
        for k in range(-reach*parts, reach*parts):
            low, high, most, least = k/parts, (k+1)/parts, 0., 0.
            for n, tap in enumerate(g.taps, -g.half):
                c, t = float(mp.ldexp(mpf(tap), -g.bits)), n/g.stride
                near = max(low-t, t-high, 0.)*steep
                far = max(abs(low-t), abs(high-t))*steep
                a, b = math.exp(-near*near/2), math.exp(-far*far/2)
                most += c*(a if c > 0 else b)
                least += c*(b if c > 0 else a)
            bounds[k] = height*max(most, -least)*(1+1e-9)+1e-16
        centers = [(float(x), float(c)) for x, c in zip(mapping.centers, mapping.cores)]
        strength, spacing = float(mapping.strength), float(mapping.spacing)

        def reference(x):
            return x/spacing-float(mapping.offset) + \
                sum(math.asinh((x-y)/c) for y, c in centers)/strength
        ends, x = {}, -1e6
        for k in range((first-reach)*parts, (last+reach)*parts+1):
            low, high = x, 1e6
            for _ in range(80):
                middle = (low+high)/2
                low, high = (middle, high) if reference(middle) < k/parts else (low, middle)
            ends[k] = x = low

        def density(low, high):
            room = 1e-6*(high-low)
            return 1/spacing+sum(1/math.hypot(max(low-y-room, y-high-room, 0.), c)
                                 for y, c in centers)/strength
        return bounds, ends, density, parts

    @staticmethod
    def supremum(cells, site):
        """Bound of |chi| on the line."""
        bounds, ends, density, parts = cells
        shift = site*parts
        return max(v*math.sqrt(density(ends[k+shift], ends[k+shift+1]))
                   for k, v in bounds.items())*(1+1e-9)

    @staticmethod
    def beyond(cells, site, center, distance):
        """Bound of the integral of chi^2 beyond a distance; the density cancels."""
        bounds, ends, _, parts = cells
        shift = site*parts
        return sum(v*v/parts for k, v in bounds.items() if
                   max(abs(ends[k+shift+m]-center) for m in (0, 1)) > distance*(1-1e-6))*(1+1e-9)

    def coulomb(self, label, request, last, count=20):
        """Elements against 1/r: panels in the logarithm of tau, CGS-EQ-101."""
        rows = self.good([request.words(), ['prepare'], ['matrix', 2**40]])
        plan, charges = Plan(rows[0]), request.charges
        self.planned(label, request, plan)
        factors = Factors(rows[1], plan)
        found, limits = self.matrix(rows[2], plan.functions), \
            self.tolerances(plan, factors, charges)
        sample = [(i, i) for i in range(plan.functions)]
        self.source.shuffle(sample)
        rest = [k for k in upper(plan.functions) if k[0] != k[1]]
        sample = sample[:count//2]+self.source.sample(rest, count-count//2)
        # One panel from zero, then equal panels in ln(tau). The two highest Legendre
        # coefficients that the nodes resolve stand for the error of a panel.
        low, high, order = mpf(1)/100, mpf(2)**last, 12
        steps = int(mp.ceil(mp.log(high/low)*3/2))
        width = mp.log(high/low)/steps
        nodes = [(0, t, low*(1+t)/2, low*w/2) for t, w in one.legendre(order)]
        for panel in range(steps):
            for t, w in one.legendre(order):
                tau = low*mp.exp(width*(panel+(1+t)/2))
                nodes.append((panel+1, t, tau, w*tau*width/2))
        sides = self.sides(plan, [a.projections for a in plan.axes],
                           [tau**2 for _, _, tau, _ in nodes], False)
        kinetic = [k for k, _ in sides]
        spot = {pair: k for m in range(max(plan.shape)) for k, pair in enumerate(upper(m+1))}
        fine, spread = ({k: mpf(0) for k in sample} for _ in range(2))
        for _, group in itertools.groupby(enumerate(nodes), lambda x: x[1][0]):
            top = {k: [mpf(0), mpf(0)] for k in sample}
            for q, (_, t, _, w) in group:
                heights = [mp.legendre(order-k, t)*(2*(order-k)+1) for k in (1, 2)]
                for a, z in enumerate(charges):
                    three = [values[axis.projections[axis.projection[a]]][q][0]
                             for (_, values), axis in zip(sides, plan.axes)]
                    for i, j in sample:
                        r, s = plan.triple(i), plan.triple(j)
                        value = -2/mp.sqrt(mp.pi)*w*z
                        for m in range(3):
                            value *= three[m][spot[tuple(sorted((r[m], s[m])))]]
                        fine[i, j] += value
                        for k in (0, 1):
                            top[i, j][k] += value*heights[k]
            for k in sample:
                spread[k] += sum(map(abs, top[k]))
        # GPB-EQ-104 with the bounds of the ideal sum and the estimate of the stored terms.
        plus = one.alias_bound(plan.step)+plan.rounding
        first = mp.nint(mp.log(plan.exponents[1])/2/plan.step)
        merged = one.merged_bound(plan.step, first, request.sums[1])
        cells = [self.cells(a.map(self.p), a.first, a.last) for a in plan.axes]
        peaks = [[self.supremum(x, a.first+k) for k in range(a.n)]
                 for x, a in zip(cells, plan.axes)]
        far = float(request.sums[1]/mp.sqrt(3))
        tails = [[[self.beyond(x, a.first+k, float(a.projections[a.projection[n]]), far)
                   for k in range(a.n)] for n in range(len(charges))]
                 for x, a in zip(cells, plan.axes)]
        slopes = {}
        for i, j in sample:
            s, t = plan.triple(i), plan.triple(j)
            value = mpf(0)
            for m in range(3):
                if all(s[k] == t[k] for k in range(3) if k != m):
                    value += kinetic[m][0][spot[tuple(sorted((s[m], t[m])))]]
            slopes[i, j] = value

        def diagonal(i):
            t = plan.triple(i)
            return sum(kinetic[m][0][spot[t[m], t[m]]] for m in range(3))

        def allowance(i, j, tau):
            """For chi_i, or for the sum and the difference of two functions."""
            s, t = plan.triple(i), plan.triple(j)
            tops = [mp.fprod(peaks[m][k[m]] for m in range(3)) for k in (s, t)]
            result = mpf(0)
            for a, z in enumerate(charges):
                outer = [sum(tails[m][a][k[m]] for m in range(3)) for k in (s, t)]
                if i == j:
                    forms = [(1, 2*diagonal(i), tops[0]**2, outer[0], 1)]
                else:
                    forms = [(2, 2*(diagonal(i)+diagonal(j)+2*sign*slopes[i, j]),
                              (tops[0]+tops[1])**2,
                              (mp.sqrt(outer[0])+mp.sqrt(outer[1]))**2, mpf(1)/4)
                             for sign in (1, -1)]
                for square, slope, top, outside, share in forms:
                    result += share*z*((plus+merged)*mp.sqrt(square*slope) *
                                       (1+mpf(2)**-30)+mp.pi/tau**2*top +
                                       plan.weights[0]*outside)
            return result
        visible = 0
        for i, j in sample:
            exact = fine[i, j]+slopes[i, j]
            doubt = spread[i, j]+allowance(i, j, high)-allowance(i, j, mpf(2)**400)
            limit = limits[i, j]+allowance(i, j, mp.exp(plan.step*mp.nint(mp.log(plan.node) /
                                                                          plan.step)))
            within(f'{label}: element, 1/r', found[j][i]-exact, limit+2*doubt)
            within(f'{label}: uncertainty of 1/r / limit', doubt, limit/4)
            # What the merged term contributes there.
            term = mpf(0)
            for a, z in enumerate(charges):
                s, t = plan.triple(i), plan.triple(j)
                term += z*plan.weights[0]*mp.fprod(
                    factors.gaussian(m, a, 0)[0][t[m]][s[m]] for m in range(3))
            visible = max(visible, abs(term)/(limit+2*doubt))
        print(f'  {label}: {len(sample)} elements, merged term up to {mp.nstr(visible, 3)} limits',
              flush=True)
        return visible

    def near(self):
        request = self.cases()
        request.sums = [rounded(mpf(v), self.p) for v in ('1e-10', '200', '4e4')]
        self.coulomb('near', request, 20)

    def distant(self):
        """Functions far from the nucleus, where the merged term counts."""
        request = Request(self.p, [(2, ('0', '0', '0'))], sites=((3, 4), (8, 10), (12, 15)),
                          sums=('1e-10', '400', '4e4'))
        check(self.coulomb('distant', request, 17) > 100, 'merged term not visible')

    # Refusals -----------------------------------------------------------------

    def cores(self):
        """Core sizes next to the smallest normal number. Below it the product with the strength
        or the quotient by the charge loses bits, and mpfr rounds up to it. That number itself
        is accepted; then the next refusal is that of three centers."""
        low, mpfr = one.NORMAL[self.p], self.p == 256
        # Few cases for mpfr, because the probe needs seconds for each such number.
        half = low if mpfr else low//2
        cases = [(1, mpf(1), True), (1, 1-mpf(2)**-6, False), (2, mpf(3)/2, False)]
        if not mpfr:
            cases += [(1, mpf(5)/8, False), (2, mpf(2), True), (1, mpf(2)**(2-self.p), False)]

        def ask(charges, x, core, strength, sites, **more):
            return Request(self.p, [(z, (v, '0', '0')) for z, v in zip(charges, x)], bits=10,
                           core=core, strength=strength, sites=sites, **more).words()
        rows = self.run([ask([z]*3, ('0', '1', '-1'), mpf(2)**half, size*mpf(2)**(low-half),
                             ((-1, 1),)*3, alignment=('both',)*3) for z, size, _ in cases])
        for (z, size, good), row in zip(cases, rows):
            reason = 'More than two centers' if good else 'Core size outside'
            check(row[:2] == ['error', 'invalid_input'] and reason in ' '.join(row),
                  f'core size {mp.nstr(size, 5)}/{z}: not {reason}: {" ".join(row)[:300]}')
        if self.p == 24:  # a complete plan, far from such a nucleus
            row, = self.good([ask([1], ['0'], mpf(2)**low, '1', ((200, 200),)*3, spacing='0.0005',
                                  more=(40, 0))])
            check(Plan(row).axes[0].cores == [mpf(2)**low], 'smallest normal core changed')
        print('  core sizes: both sides of the smallest normal number')

    def refusals(self):
        bad, no, failed = 'invalid_input', 'unsupported', 'numerical_failure'

        def ask(nuclei=((1, ('0', '0', '0')),), **more):
            more = {'sites': ((-1, 1), (-1, 0), (0, 0)), 'bits': 10, **more}
            return Request(self.p, nuclei, **more).words()
        # One process for all: a refusal must leave the next command unharmed.
        commands, expected = [], []

        def accept(some):
            commands.extend(some)
            expected.extend([None]*len(some))

        def refuse(some, kind, reason, after=()):
            accept(some[:-1])
            commands.append(some[-1])
            expected.append((kind, reason))
            accept(after)
        good = ask()
        accept([good])
        for name, reason in (('strength', 'Invalid strength'), ('core', 'Invalid factor'),
                             ('spacing', 'Invalid outer spacing'), ('margin', 'Invalid margin')):
            for value in ('0', '-1', 'inf', 'nan'):
                more = {name: value}
                if name == 'margin':
                    more['sites'] = None
                refuse([ask(**more)], bad, reason)
        refuse([ask(nuclei=[(1, ('0', '0', '0'))]*2)], bad, 'same position')
        refuse([ask(sites=((-1, 1), (1, 0), (0, 0)))], bad, 'No site in the range')
        # Three centers cannot all be on sites; merged ones count once.
        three = [(1, ('0', '0', v)) for v in ('0', '1', '-1')]
        both = ('both',)*3
        refuse([ask(three, alignment=both)], bad, 'More than two centers')
        accept([ask(three, alignment=('both', 'both', 'first')),
                ask([*three[:2], (1, ('0', '0', '1.01'))], alignment=both)])
        # Two nuclei so close that G1 refuses to align them; the axis is named.
        close = [(1, ('0', '0', '0')), (1, ('0', '0.0836', '0'))]
        refuse([ask(close, alignment=both)], failed, 'Axis y: Alignment lowers')
        # Counts: the functions, and the bytes of one dense matrix.
        wide, some = (0, 2**22), (0, 2**10)
        sums = ('0.5', '1e6', '100')
        refuse([ask(sites=(wide,)*3, sums=sums)], no, 'not representable')
        refuse([ask(sites=(some, some, (0, 2**11)), sums=sums)], no, 'not representable')
        accept([ask(sites=(some, some, (0, 2**8)), sums=sums)])
        refuse([ask(sites=((-2**62, 2**62), (0, 0), (0, 0)))], no, 'not representable')
        # The range of the sum against the box of the sites and the nuclei.
        far = [(1, ('0', '0', '0')), (1, ('0', '0', '-9'))]
        rows = self.good([good, *(ask(x, sums=('0.5', '64', '100')) for x in (far[:1], far))])
        size, *plans = Plan(rows[0]).dense_bytes, *map(Plan, rows[1:])
        for nuclei, plan in zip((far[:1], far), plans):
            square = mpf(0)
            for i, axis in enumerate(plan.axes):
                ends = [axis.map(self.p).locate(v) for v in (axis.first, axis.last)]
                ends += [rounded(mpf(x[i]), self.p) for _, x in nuclei]
                square += (max(ends)-min(ends))**2
            for factor, accepted in ((1-mpf(2)**-10, False), (1+mpf(2)**-10, True)):
                command = ask(nuclei, sums=('0.5', mp.sqrt(square)*factor, '100'))
                if accepted:
                    accept([command])
                else:
                    refuse([command], bad, 'below the diagonal')
        # Refusals of the one-dimensional module and of the sum pass through.
        refuse([ask(bits=self.p), ['prepare-only']], no, 'Axis x: Accuracy beyond')
        refuse([ask(sites=((0, 0), (0, 0), (10**6, 10**6)), sums=('0.5', '1e8', '100')),
                ['prepare-only']], no, 'Axis z: Site outside the certificate')
        refuse([ask(sums=('0', '12', '100'))], bad, 'Invalid tolerance')
        # One preparation for the rest; a refusal leaves the factors usable.
        ones, use = self.given([mpf(1)]*6), ['apply', *self.given([mpf(1)]*6)]
        cases = [(['matrix', size-1], no, 'Dense matrix above'),
                 (['apply', 6, *['inf']+['0p0']*5], failed, 'not finite'),
                 (['rounding', *self.given([mpf(1)]*5)], bad, 'wrong length')]
        cases += [(['inverse', value, *ones], bad, 'Shift is not')
                  for value in ('0p0', '-1p0', 'inf', 'nan')]
        cases += [(['misuse', kind], bad, reason) for kind, reason in (
            ('long-input', 'wrong length'), ('short-output', 'wrong length'),
            ('increment', 'not contiguous'), ('same', 'overlap'), ('overlap', 'overlap'),
            ('kinetic-overlap', 'overlap'), ('inverse-overlap', 'overlap'),
            ('workspace', 'another plan'), ('moved-workspace', 'another plan'))]
        cases += [(['misuse', f'workspace-{action}-{role}-{buffer}'], bad, 'workspace overlap')
                  for action in ('apply', 'kinetic', 'inverse', 'rounding')
                  for role in ('in', 'out')[:1 if action == 'rounding' else 2]
                  for buffer in ('first', 'second')]
        cases += [(['misuse', kind], 'internal_error', 'do not belong')
                  for kind in ('one-set-less', 'one-set-more', 'one-array-less',
                               'one-site-less')]
        cases += [(['misuse', kind], failed, reason) for kind, reason in (
            ('site', 'Factor is not finite'), ('site-error', 'negative or not finite'),
            ('weight', 'Factor is not finite'), ('weight-error', 'negative or not finite'))]
        # Indices next to the range.
        terms = Plan(rows[0]).terms
        cases += [(command, 'internal_error', reason) for command, reason in (
            (['attraction', -1, 0], 'No such term'), (['attraction', terms, 0], 'No such term'),
            (['attraction', 0, -1], 'No such group'), (['attraction', 0, 1], 'No such group'),
            (['charge', -1], 'No such nucleus'), (['charge', 1], 'No such nucleus'))]
        # Declared values and records from which no estimate can be formed.
        cases += [(['inject', kind, 2, 0, *self.given([value]), error], failed, reason)
                  for kind in ('overlap', 'kinetic', 'gaussian')
                  for value, error, reason in (('nan', '0p0', 'Factor is not finite'),
                                               ('inf', '0p0', 'Factor is not finite'),
                                               ('1p0', '-1p0', 'negative or not finite'),
                                               ('1p0', 'nan', 'negative or not finite'))]
        if self.p < 256:
            most = encode(mpf(2)**(one.TOP[self.p]-1))
            cases += [([name, 6, *[most]*6], failed, 'not finite')
                      for name in ('apply', 'rounding')]
        accept([good, ['prepare-only'], ['matrix', size], ['misuse', 'neighbors'], use])
        uses = [len(commands)-1]
        accept([['attraction', terms-1, 0], ['charge', 0], ['errors', '0p0'],
                ['kept', *self.given([mpf(1)]*6)]])
        kept = len(commands)-1
        for case in cases:
            refuse([case[0]], *case[1:], [use])
            uses.append(len(commands)-1)
        # The smallest denominator of the shifted inverse, zero and positive.
        lower = ['inject', 'kinetic', 0, 0, *self.given([mpf(-1), 0, 0, 0, mpf(1), 0, 0, 0, 1]),
                 '0p0']
        flat = [['inject', 'kinetic', s, 0, *self.given([mpf(0)]*n**2), '0p0']
                for s, n in ((1, 2), (2, 1))]
        refuse([lower, *flat, ['inverse', '1p0', *ones]], failed, 'not positive',
               [['inverse', '11p-1', *ones]])
        if self.p < 256:  # the largest denominator beyond the range
            large = mpf(2)**(one.TOP[self.p]-1)
            tall = ['inject', 'kinetic', 0, 0, *self.given([0, 0, 0, 0, 0, 0, 0, 0, large]), '0p0']
            wide = [['inject', 'kinetic', k, 0, *self.given(x), '0p0']
                    for k, x in ((1, [0, 0, 0, large]), (2, [large]))]
            refuse([tall, *wide, ['inverse', '1p0', *ones]], failed, 'energy is not finite',
                   [*flat, ['inverse', '1p0', *ones]])
        # The shift may be an element of the output.
        accept([good, ['prepare-only'], ['inverse', '1p0', *ones], *(
            ['alias', '1p0', *ones, k] for k in (0, 5)), ['allocations'], ['moved']])
        shifted = len(commands)-5
        accept([['summands', 2**30-1]])
        refuse([['summands', 2**30]], no, 'Too many terms')
        # The count of roundings times the roundoff must stay below one half.
        half = 2**(self.p-1)
        if self.p <= 53:
            refuse([['inflation', half]], failed, 'Too many roundings')
            accept([['inflation', half-1]])
            count = mpf(half-1)*self.eps
        else:
            accept([['inflation', 2**40]])
            count = 2**40*self.eps
        rows = self.run(commands)
        for command, row, want in zip(commands, rows, expected, strict=True):
            text = ' '.join(map(str, command))[:200]+': '+' '.join(row)[:300]
            if want is None:
                check(row[0] == command[0], f'next to a refusal: {text}')
            else:
                check(row[:2] == ['error', want[0]] and want[1] in ' '.join(row[2:]),
                      f'not refused: {want[1]}: {text}')
        check(all(rows[k] == rows[uses[0]] for k in uses), 'action changed after a refusal')
        # References of the caller reach neither arrays nor line; the site and the weight
        # stand twice, the three numbers of the line three times.
        action, fields, rest = rows[uses[0]][1:], rows[kept-1][1:4], rows[kept][1:]
        end = len(action)
        check(rest[:end] == action and rest[end:end+3] == fields, 'factors changed from outside')
        rest = rest[end+3:]
        check(len(rest) == 13 and rest[:2] == rest[2:4], 'sites or weights changed from outside')
        check(rest[4:7] == rest[7:10] == rest[10:], 'line changed from outside')
        check(all(rows[shifted+k][1:] == rows[shifted][1:] for k in (1, 2)),
              'shift changed by its own output')
        if self.p <= 53:  # numbers of the wide types may allocate
            check(rows[shifted+3][1:] in (['0']*3, ['uncounted']),
                  f'allocations in an action {rows[shifted+3]}')
        check(rows[shifted+4][1:] == rows[0][1:len(rows[shifted+4])], 'plan changed by a move')
        within('inflation', decode(rows[-1][1])-count/(1-2*count), 8*self.eps*count/(1-2*count))
        print('  refusals: both sides of each')

    # Energies -----------------------------------------------------------------

    def solved(self, request, starts):
        """For each start vector: quotient E, its uncertainty and the parts of it."""
        size = sum(request.charges)**2
        limits = [rounded(mpf(size)*mpf(10)**-7*factor, self.p) for _, factor in starts]
        rows = self.good([request.words(), ['summary'], ['errors', '0p0'],
                          *(['solve', start, encode(limit)]
                            for (start, _), limit in zip(starts, limits))])
        plan = Plan(rows[0])
        self.planned('energy', request, plan)
        found = Tokens(rows[2]).numbers(4)
        if self.p == 53:
            within('attraction field / ceiling', found[2], mpf(CEILING))
        fields = self.summarized(plan, request.charges, rows[1], found)
        nu = self.count(plan, request.charges)
        return [{'plan': plan, **self.quotient(Tokens(row), plan.functions, nu, limit, *fields)}
                for row, limit in zip(rows[3:], limits)]

    def quotient(self, t, n, nu, tolerance, total, metric, attraction):
        """E = c.hc/c.c with integers of one common unit, the last bit of all numbers."""
        steps, pairs = t.int(), []
        for _ in range(4):
            check(t.int() == n, 'length of a vector of the solver')
            words = [next(t.words).split('p') for _ in range(n)]
            pairs.append([(int(digits, 2), int(exponent)) for digits, exponent in words])
        t.end()
        unit = -min(e for x in pairs for v, e in x if v)
        c, hc, tc, bound = ([v << e+unit if v else 0 for v, e in x] for x in pairs)
        # GPB-EQ-111 from below: with g = nu eps/(1 - nu eps) the bound b is at least g times
        # the sum y of absolute terms, and |Tc| + |hc - Tc| <= y + 3b for the computed images.
        whole = 2**self.p+2*nu
        check(all(b > 0 and b*whole >= nu*(abs(k)+abs(h-k)) for h, k, b in zip(hc, tc, bound)),
              'bound of the rounding below the images')

        def inner(a, b):
            return mpf((sum(x*y for x, y in zip(a, b)), -2*unit))
        norm = inner(c, c)
        energy, kinetic = inner(c, hc)/norm, inner(c, tc)/norm
        e = int(mp.ldexp(energy, 80))
        rest = [h-(e*v >> 80) for h, v in zip(hc, c)]
        residual = mp.sqrt(inner(rest, rest)/norm)
        check(residual <= tolerance, f'residual {mp.nstr(residual, 5)}')
        rounding = inner([abs(v) for v in c], bound)/norm
        form = attraction+(1+metric)*total+metric*kinetic
        return {'E': energy, 'u': form+rounding, 'delta': metric, 'steps': steps,
                'attraction': attraction, 'rounding': rounding}

    def summarized(self, plan, charges, row, found):
        """Fields of GPB-EQ-114 from the records and traces of production."""
        t, sets = Tokens(row), []
        for _ in range(t.int()):
            n = t.int()
            overlap = Matrices(t)
            energy = t.record()
            gaussian = [(t.record(), mp.fsum(t.numbers(n))) for _ in range(t.int())]
            sets.append((n, overlap, energy, gaussian))
        t.end()
        defects, total = [], mpf(0)
        for s in plan.sets:
            n, overlap, energy, _ = sets[s]
            defects.append(max(sum(abs(v-(a == b)) for b, v in enumerate(r))
                               for a, r in enumerate(overlap.values[0]))+n*overlap.error(0))
            total += n*energy['total']*energy['scale']
        metric = mp.fprod(1+d for d in defects)-1
        attraction = mpf(0)
        for q, weight in enumerate(plan.weights):
            for a, z in enumerate(charges):
                norms, errors = [], []
                for i, s in enumerate(plan.sets):
                    n, _, _, gaussian = sets[s]
                    r, trace = gaussian[q+plan.terms*plan.axes[i].projection[a]]
                    e = n*r['total']*r['scale']
                    errors.append(e)
                    norms.append(min(1+defects[i], max(trace, 0)+e)+e)
                attraction += z*weight*excess(norms, errors)
        for name, value, own in zip(('kinetic', 'metric', 'attraction'), found,
                                    (total, metric, attraction)):
            check(0 <= value/own-1 <= mpf(2)**-18, f'energy: field {name}')
        return total, metric, attraction

    def energy(self, label, request, reference):
        """Two vectors of one problem; the lower limit GPB-EQ-105 for each."""
        results = []
        for r in self.solved(request, (('sites', 1), ('smooth', mpf(1)/100))):
            plus = one.alias_bound(r['plan'].step)+r['plan'].rounding
            low, doubt = reference(1+plus)
            floor = (1+r['delta'])*(low-doubt)-r['u']
            check(r['E'] >= floor, f'{label}: {mp.nstr(r["E"], 15)} below {mp.nstr(floor, 15)}')
            r['floor'] = floor
            results.append(r)
        first, second = results
        change = abs(first['E']-second['E'])
        first['change'] = change
        first['whole'] = first['u']+change
        exact, doubt = reference(mpf(1))
        first['error'], first['reference'] = first['E']-exact, doubt
        print(f'  {label}: N = {first["plan"].functions}, E = {mp.nstr(first["E"], 13)}, error '
              f'{mp.nstr(1000*first["error"], 5)} mEh, above the floor '
              f'{mp.nstr(1000*(first["E"]-first["floor"]), 5)} mEh, u_E '
              f'{mp.nstr(first["u"], 3)}, rounding {mp.nstr(first["rounding"], 3)}, attraction '
              f'{mp.nstr(first["attraction"], 3)}, delta_S {mp.nstr(first["delta"], 3)}, change '
              f'{mp.nstr(change, 3)}, steps {first["steps"]}, {second["steps"]}', flush=True)
        return first

    def one_nucleus(self, z):
        def reference(scale):
            return -(scale*z)**2/2, mpf(0)
        found = []
        for strength in ('0.35', '0.28'):
            request = Request(self.p, [(z, ('0', '0', '0'))], strength=strength, margin='10',
                              alignment=('both',)*3, sums=FULL_SUM)
            found.append(self.energy(f'Z = {z}, strength {strength}', request, reference))
            check(found[-1]['plan'].terms == 95, 'terms of the sum')
        # The error falls with a power of the spacing, for all values in the uncertainty.
        a, b = found
        ratio = [(a['error']+s*a['whole'])/(b['error']-s*b['whole']) for s in (-1, 1)]
        check(b['error'] > b['whole'] and 3 <= ratio[0] and ratio[1] <= 5,
              f'ratio of errors {ratio}')
        axis = b['plan'].axes[0]
        spacing = 1/axis.map(self.p).density(mpf(0), 60)
        c = (b['error']+b['u']+b['delta']*abs(b['E']))/(z**2*(z*spacing)**3)
        print(f'  Z = {z}: ratio {mp.nstr(ratio[0], 6)} to {mp.nstr(ratio[1], 6)}, cusp '
              f'coefficient without the change by a finer sum {mp.nstr(c, 6)}')
        if z == 4:
            within('cusp coefficient, without the change by a finer sum', c, mpf('0.020'))

    def two_nuclei(self, charges, distance, axis='z', strength='0.28'):
        i = AXES.index(axis)
        nuclei = [(z, tuple(v if k == i else '0' for k in range(3)))
                  for z, v in zip(charges, ('0', distance))]
        request = Request(self.p, nuclei, strength=strength, margin='10',
                          alignment=('both',)*3, sums=FULL_SUM)
        length = request.nuclei[1][1][i]  # as stored
        name = f'Z = {charges[0]}, {charges[1]}, R = {distance} along {axis}'
        r = self.energy(name, request, lambda s: solve_two_centers.energy(
            length, *(s*z for z in charges)))
        limit = mpf('0.04')/1000
        for a, z in enumerate(charges):
            spacing = max(1/x.map(self.p).density(x.projections[x.projection[a]], 60)
                          for x in r['plan'].axes)
            limit += mpf('0.020')*z**2*(z*spacing)**3
        within(f'{name}: error above the reference', r['error']+r['u']+r['reference'], limit)
        return r

    def energy_axes(self):
        """The same molecule along x, y and z, at the larger strength."""
        with multiprocessing.Pool(WORKERS) as pool:
            found = pool.map(along, [(mp.prec, self.probe, self.p, self.line, x) for x in AXES])
        for a, b in itertools.combinations(found, 2):
            within('energies along the axes', a[0]-b[0], a[1]+b[1])

    def energy_1(self):
        self.one_nucleus(1)

    def energy_2(self):
        self.one_nucleus(2)

    def energy_4(self):
        self.one_nucleus(4)

    def hydrogen(self):
        """binary32 against binary64, within the estimates of both."""
        found = []
        for run in (self, Product(self.probe, 53, self.line)):
            request = Request(run.p, [(1, ('0', '0', '0'))], strength='0.5', margin='10',
                              alignment=('both',)*3, sums=('1e-6', '75', '4e4'))
            r, = run.solved(request, (('sites', 1000 if run.p == 24 else 1),))
            plan = r['plan']
            plus = one.alias_bound(plan.step)+plan.rounding
            floor = -(1+r['delta'])*(1+plus)**2/2-r['u']
            check(r['E'] >= floor, 'hydrogen: below the floor')
            # The kernels differ by the rounding of the stored terms, times <1/r> < 2.
            found.append((r['E'], r['u']+2*plan.rounding))
            print(f'  hydrogen, {run.p} bits: N = {plan.functions}, E = {mp.nstr(r["E"], 10)}, '
                  f'u_E {mp.nstr(r["u"], 3)}, rounding {mp.nstr(r["rounding"], 3)}, attraction '
                  f'{mp.nstr(r["attraction"], 3)}', flush=True)
        (a, u), (b, v) = found
        within('hydrogen, binary32 against binary64', a-b, u+v)

    def energy_h2_2(self):
        self.two_nuclei((1, 1), '2')

    def energy_h2(self):
        self.two_nuclei((1, 1), '1.4')

    def energy_lih(self):
        self.two_nuclei((3, 1), '3.015')


def along(job):
    mp.prec, probe, p, line, axis = job
    r = Product(probe, p, line).two_nuclei((1, 1), '2', axis, '0.35')
    return r['E'], r['whole']


GROUPS = ('elements', 'full', 'atom', 'actions', 'linear', 'groups', 'underflow', 'injected',
          'lost', 'invariances', 'translations', 'centers', 'merged', 'three', 'near', 'distant',
          'cores', 'refusals', 'hydrogen', 'energy_1', 'energy_2', 'energy_4', 'energy_h2_2',
          'energy_h2', 'energy_lih', 'energy_axes')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe')
    parser.add_argument('--precision', type=int, required=True, choices=sorted(GOAL))
    parser.add_argument('--line', required=True, help='line data of the checker of G1')
    parser.add_argument('--groups', nargs='+', choices=GROUPS, required=True)
    args = parser.parse_args()
    print(f'precision {args.precision}')
    for group in args.groups:
        mp.prec = 440 if args.precision > 53 else 180
        getattr(Product(args.probe, args.precision, args.line), group)()
    for label, ratio in sorted(one.WORST.items()):
        print(f'  {label}: {mp.nstr(ratio, 5)}')


if __name__ == '__main__':
    main()
