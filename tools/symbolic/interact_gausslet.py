#!/usr/bin/env python3
"""Independent verification of the interaction of the product basis (G2, part B).

Equations: GPB-EQ-006 and GPB-EQ-007 of the formulation; GPB-EQ-101, GPB-EQ-102, GPB-EQ-106,
GPB-EQ-107, GPB-EQ-108 and GPB-EQ-111 of docs/derivations/gausslet/product-basis.md; CGS-EQ-101
for 1/r. Criteria: docs/verification/gausslet-product.md, "Part B". This is numerics, not
symbolic proof.

The probe prints numbers of production only. This program owns all expected values:

elements    pair factors from the stored panels of G1 (modules/gausslet/tests/pair_panels.json),
            or from own panels in binary64 that first reproduce the stored ones in the same run;
            weights from the panels of the checker of G1; an own index loop;
1/r         the panels in binary64 at the nodes of Gauss-Legendre panels in ln(tau);
actions     the stored factors, multiplied element by element in higher precision;
dense       the same for elements whose products leave the range of the type;
order       the plain operations on integers, each rounded to the bits of the type;
fields      GPB-EQ-107 again from the printed records, weights and traces.

Common inputs are the amplitudes of the line, the definition of the map and the request.
Assumptions: charges, core sizes, strength, spacing and exponents positive, all real.
"""
import argparse
import bisect
import json
import math
import multiprocessing
from operator import mul
from pathlib import Path

from mpmath import mp, mpf

import integrate_gausslet as one
import product_gausslet as product
from integrate_gausslet import check, decode, encode, rounded, within
from pair_gausslet import lengthen
from product_gausslet import AXES, FULL_SUM, GOAL, Matrices, Plan, Request, Tokens, excess, upper

try:
    from math import sumprod
except ImportError:  # before Python 3.12
    def sumprod(a, b):
        return math.fsum(map(mul, a, b))

SITES = (-1, 1), (-2, 1), (-2, 2)
STORED = -2, 2  # sites of the case He 5
DYADIC = '1p-4', '1p-2', '11p-1', '101p0', '111p1', '1001p3'  # own weights of the stored terms
CEILING = 1e-6  # hartree, both fields of the pilot systems
ORDERS = 10, 14
HALO = 44  # sites on each side; the bound of the rest is part of the uncertainty


# Panels in binary64 ------------------------------------------------------------

class FloatPanels:
    """GIN-EQ-004 by Gauss-Legendre panels of half a site, summed in binary64.

    Positions, functions and weights of the outer rule come from the map and the function of the
    checker of G1. For a sharp Gaussian the inner integral has own panels in
    t = sqrt(zeta)(x' - x), with the functions evaluated in binary64.
    """

    def __init__(self, words, mapping, first, last):
        mp.prec = 170
        self.map, self.first, self.last, self.n = mapping, first, last, last-first+1
        self.g = g = one.Function(words, 100)
        room = 400  # zero amplitudes on both sides
        height = math.ldexp(g.height, -g.bits)
        self.taps = [0.]*room+[height*math.ldexp(t, -g.bits) for t in g.taps]+[0.]*room
        self.half = g.half+room
        self.near = int(9*g.rho)+1
        breaks = sorted({mapping.locate(mpf(k)/2)
                         for k in range(2*(first-HALO), 2*(last+HALO)+1)} | set(mapping.centers))
        # A nucleus and the site found on it are almost the same number.
        self.breaks = breaks[:1]+[b for a, b in zip(breaks, breaks[1:])
                                  if b-a > mpf(2)**-30*(1+abs(a))]
        self.ends = [float(b) for b in self.breaks]
        self.rules = {order: sorted((float(t), float(w)) for t, w in one.legendre(order))
                      for order in ORDERS}
        self.grids = {}
        self.centers = [(float(x), float(c)) for x, c in zip(mapping.centers, mapping.cores)]
        self.strength, self.spacing = float(mapping.strength), float(mapping.spacing)
        self.offset = float(mapping.offset)
        self.natural = 1/float(min(mapping.density(mapping.locate(j), 28) for j in (first, last)))
        # What the halo leaves out, on both levels, by the absolute amplitudes.
        cells, top = g.cells, mapping.rough(mapping.centers[0])*1.01
        self.outside = 4*math.sqrt(self.spacing)*sum(cells[HALO:])
        self.inside = 2*math.sqrt(self.spacing)*sum(cells), math.sqrt(top)*max(cells)

    def points(self, order):
        """Positions, and w chi_j there for all sites j."""
        if order not in self.grids:
            mp.prec = 170
            x, f = [], [[] for _ in range(self.n)]
            for a, b in zip(self.breaks, self.breaks[1:]):
                for t, w in sorted(one.legendre(order)):
                    y = (a+b)/2+(b-a)/2*t
                    factor = float(w*(b-a)/2*mp.sqrt(self.map.density(y, 28)))
                    x.append(float(y))
                    for column, v in zip(f, self.g.values(self.map.u(y), self.first, self.last)):
                        column.append(factor*math.ldexp(v, -self.g.bits))
            check(x == sorted(x), 'order of the points')
            self.grids[order] = x, f
        return self.grids[order]

    def functions(self, x):
        """All chi_j(x) in binary64."""
        u, density = x/self.spacing-self.offset, 1/self.spacing
        for y, c in self.centers:
            u += math.asinh((x-y)/c)/self.strength
            density += 1/(self.strength*math.hypot(x-y, c))
        v, reach, rho = u*self.g.stride, self.near, float(self.g.rho)
        m = round(v)
        fall = [math.exp(-((v-m-q)/rho)**2/2) for q in range(-reach, reach+1)]
        root, result = math.sqrt(density), []
        for j in range(self.first, self.last+1):
            k = self.half+m-self.g.stride*j-reach
            row = self.taps[k:k+2*reach+1] if k >= 0 else []
            result.append(root*sumprod(fall, row) if len(row) == len(fall) else 0.)
        return result

    def own(self, x, root, order, limit):
        """The inner integral at x from panels around x."""
        reach = limit*root
        low, high = bisect.bisect_left(self.ends, x-limit), bisect.bisect_right(self.ends, x+limit)
        breaks = sorted({k*reach/5 for k in range(-5, 6)} |
                        {(b-x)*root for b in self.ends[low:high] if abs(b-x) < limit})
        total = [0.]*self.n
        for a, b in zip(breaks, breaks[1:]):
            if b-a < 1e-9:
                continue
            for t, w in self.rules[order]:
                t = (a+b)/2+(b-a)/2*t
                w *= (b-a)/2*math.exp(-t*t)
                for j, v in enumerate(self.functions(x+t/root)):
                    total[j] += w*v
        return [v/root for v in total]

    def single(self, exponent, order):
        x, f = self.points(order)
        root, inner = math.sqrt(exponent), [[] for _ in range(self.n)]
        limit = 6.2/root
        for i, y in enumerate(x):
            if self.map.rough(y)/(math.sqrt(2)*root) >= 0.25:
                low, high = bisect.bisect_left(x, y-limit), bisect.bisect_right(x, y+limit)
                fall = [math.exp(-exponent*(y-z)**2) for z in x[low:high]]
                values = [sumprod(fall, column[low:high]) for column in f]
            elif max(abs(column[i]) for column in f) < 1e-19:
                values = [0.]*self.n
            else:
                values = self.own(y, root, order, limit)
            for column, v in zip(inner, values):
                column.append(v)
        return [[sumprod(a, b) for b in inner] for a in f]

    def scale(self, exponent):
        return min(self.natural, 1/math.sqrt(exponent))

    def matrix(self, exponent, rough=False):
        """The finer rule, and its uncertainty: the change between the rules, the defect of
        symmetry, the omitted sites and an allowance for the rounding. Or `rough`: the coarser
        rule alone, without an uncertainty."""
        coarse, n = self.single(exponent, ORDERS[0]), range(self.n)
        if rough:
            return coarse, None
        fine = self.single(exponent, ORDERS[1])
        doubt = max(max(abs(coarse[i][k]-fine[i][k]), abs(fine[i][k]-fine[k][i]))
                    for i in n for k in n)
        whole, density = self.inside
        doubt += 2e-15*self.scale(exponent) + \
            self.outside*min(whole, density*math.sqrt(math.pi/exponent))
        return [[(fine[i][k]+fine[k][i])/2 for i in n] for k in n], doubt


# Plain operations ---------------------------------------------------------------

# Numbers (m, e) = m 2^e of integers. Every operation is exact and then rounded to p bits, to
# even on a tie, with exponents of any size: what the types do within their normal range.

def nearest(m, e, p, unit=None):
    """With `unit`, a multiple of 2^unit, as below the normal range."""
    size = abs(m)
    cut = max(size.bit_length()-p, 0 if unit is None else unit-e, 0)
    if cut:
        half, rest = 1 << (cut-1), size & ((1 << cut)-1)
        size >>= cut
        size += rest > half or (rest == half and size & 1)
        e += cut
    if size == 0:
        return 0, 0
    zeros = (size & -size).bit_length()-1
    return (size >> zeros)*(1 if m > 0 else -1), e+zeros


def times(a, b, p):
    return nearest(a[0]*b[0], a[1]+b[1], p)


def plus(a, b, p):
    e = min(a[1], b[1]) if a[0] and b[0] else a[1]+b[1]  # that of a zero is zero
    return nearest((a[0] << a[1]-e if a[0] else 0)+(b[0] << b[1]-e if b[0] else 0), e, p)


def over(a, b, p):
    """The last bit of the longer quotient stands for all that follow."""
    room = p+3+b[0].bit_length()
    q, rest = divmod(abs(a[0]) << room, b[0])
    return nearest((2*q+(rest > 0))*(1 if a[0] > 0 else -1), a[1]-b[1]-room-1, p)


def height(a):
    """The exponent of the leading bit."""
    return a[1]+abs(a[0]).bit_length()-1


def text(a):
    return f'{a[0]:b}p{a[1]}'


WORKER = {}  # the panels of one process


def panel(task):
    """One matrix; tasks of one axis share their points."""
    line, words, first, last, *exponent = task
    key = line, words, first, last
    if key not in WORKER:
        WORKER.clear()
        WORKER[key] = FloatPanels(Path(line).read_text().split(), mapped(words), first, last)
    return WORKER[key].matrix(*exponent)


def mapped(words):
    take = iter(words.split())
    centers, cores, strength = ([decode(next(take)) for _ in range(int(next(take)))]
                                for _ in range(3))
    return one.Map(53, centers, cores, strength[0], decode(next(take)), decode(next(take)))


def spelled(mapping):
    return ' '.join(map(str, mapping.words()))


class Interaction:
    """Output of `interact`."""

    def __init__(self, row, plan):
        t = Tokens(row)
        self.plan, self.bytes, self.operations = plan, t.int(), t.int()
        self.sets = []
        for _ in range(t.int()):
            weights, record = t.numbers(), t.record()
            pairs = Matrices(t)
            self.sets.append((weights, record['total']*record['scale'], pairs))
        t.end()

    def weights(self, axis):
        return self.sets[self.plan.sets[axis]][0]

    def weight_error(self, axis):
        return self.sets[self.plan.sets[axis]][1]

    def pair(self, axis, term):
        x = self.sets[self.plan.sets[axis]][2]
        return x.values[term], x.error(term)

    def change(self):
        """(1 + rho)^2 - 1 of GPB-EQ-107."""
        whole = mpf(1)
        for axis in range(3):
            whole /= 1-self.weight_error(axis)/min(self.weights(axis))
        return whole**2-1

    def weight(self, i):
        return mp.fprod(self.weights(axis)[k] for axis, k in enumerate(self.plan.triple(i)))


class Checks(product.Product):
    """All checks of one precision."""

    def __init__(self, probe, p, line, stored):
        super().__init__(probe, p, line)
        self.stored = json.loads(Path(stored).read_text())

    # Sums and sets ---------------------------------------------------------------

    def helium(self, bits=None, more=None):
        """S1: the map of the stored case He 5."""
        more = more or ((1, 0) if self.p <= 53 else (2, 0))
        return Request(self.p, [(2, ('0', '0', '0'))], sites=SITES, bits=bits, more=more)

    def terms(self):
        """The stored exponents of He 5 with own weights."""
        panels = self.stored[f'He 5, {self.p}']['panels']
        names = sorted(panels, key=int)
        return names, [panels[k]['exponent'] for k in names], DYADIC[-len(names):]

    def given_sum(self):
        _, exponents, weights = self.terms()
        return ['sum', len(exponents), *exponents, len(weights), *weights]

    def prepared(self, request, *rest):
        """S1 with its sum, or another request with its own."""
        given = [self.given_sum()] if request.nuclei[0][1] == [0, 0, 0] else []
        rows = self.good([request.words(), *given, ['prepare'], ['interact'], *rest])
        plan = Plan(rows[len(given)])
        factors = product.Factors(rows[len(given)+1], plan)
        pairs = Interaction(rows[len(given)+2], plan)
        self.sizes(plan, pairs)
        return plan, factors, pairs, rows[len(given)+3:]

    def sizes(self, plan, pairs):
        number = plan.workspace_bytes//(2*plan.functions)
        whole = sum({s: a.n**2 for s, a in zip(plan.sets, plan.axes)}.values())
        check((pairs.bytes, pairs.operations) ==
              (plan.terms*number*whole, plan.terms*plan.functions*sum(plan.shape)),
              'sizes of the interaction')
        for weights, _, x in pairs.sets:
            check(len(weights) == x.n and len(x.values) == plan.terms, 'arrays of the interaction')
            check(all(m[i][j] == m[j][i] for m in x.values for i, j in upper(x.n)),
                  'symmetry of the pair factors')

    # Oracles ---------------------------------------------------------------------

    def exact_weights(self, plan):
        """The weights by the panels of the checker of G1, with their uncertainty."""
        result, known = [], {}
        for axis in plan.axes:
            key = str(axis.key()[:5])
            if key not in known:
                precision = mp.prec
                same = [a for a in plan.axes if a.key()[:5] == axis.key()[:5]]
                first, last = min(a.first for a in same), max(a.last for a in same)
                found = one.Reference(self.words, self.p, axis.map(self.p), first, last).weights()
                mp.prec = precision
                known[key] = first, *found
            first, values, doubt = known[key]
            result.append((values[axis.first-first:axis.last-first+1], doubt))
        return result

    def stored_pairs(self, plan):
        """For each axis and term a part of the stored matrix and its uncertainty."""
        case, (names, exponents, _) = self.stored[f'He 5, {self.p}'], self.terms()
        check([encode(z) for z in plan.exponents] == exponents, 'exponents of the stored panels')
        result = []
        for axis in plan.axes:
            check(case['request'] == f'{spelled(axis.map(self.p))} {STORED[0]} {STORED[1]}',
                  'map of the stored panels')
            matrices = []
            for name in names:
                panel_ = case['panels'][name]
                values = [lengthen(v) for v in panel_['values']]
                shift = axis.first-STORED[0]

                def at(i, k, values=values, shift=shift):
                    i, k = sorted((i+shift, k+shift))
                    return values[k*(k+1)//2+i]
                matrices.append(([[at(i, k) for i in range(axis.n)] for k in range(axis.n)],
                                 lengthen(panel_['uncertainty'])))
            result.append(matrices)
        return result

    def float_pairs(self, plan, exponents, rough=()):
        """The same from panels in binary64, which first reproduce the stored panels. Those for
        the exponents in `rough` stand at the end of each axis and have no uncertainty."""
        cases = [(f'{key}, {name}', x['request'].rsplit(' ', 2), x['panels'][name])
                 for key, x in self.stored.items() if key in ('He 5, 53', 'LiH 9, 53')
                 for name in x['panels']]
        check(len(cases) == 12, 'stored panels')
        tasks = [(self.line, words, int(first), int(last), float(decode(x['exponent'])))
                 for _, (words, first, last), x in cases]
        tasks += [(self.line, spelled(axis.map(self.p)), axis.first, axis.last, float(z), k)
                  for axis in plan.axes for k, some in enumerate((exponents, rough)) for z in some]
        with multiprocessing.Pool(product.WORKERS) as pool:
            # Consecutive tasks of one axis stay together.
            found = pool.map(panel, tasks, 6 if len(exponents) < 30 else 30)
        for (label, _, x), (matrix, doubt), task in zip(cases, found, tasks):
            n, values = len(matrix), [lengthen(v) for v in x['values']]
            limit = doubt+lengthen(x['uncertainty'])
            gap = max(abs(matrix[k][i]-v) for (i, k), v in zip(upper(n), values, strict=True))
            within('panels in binary64 against the stored ones', gap, limit)
            within('uncertainty of the panels in binary64 / 2^-44 of 1/sqrt(zeta)', doubt,
                   2.**-44/math.sqrt(task[4]))
        found = found[len(cases):]
        size = len(found)//3
        return [found[k*size:(k+1)*size] for k in range(3)]

    def elements_of(self, plan, sides, weights, kernel):
        """Own index loop: V and its uncertainty for all pairs. `kernel` are the weights of the
        terms. The oracle divides by its own weights."""
        n = plan.functions
        place = [plan.triple(i) for i in range(n)]
        sizes = [[[[abs(float(v)) for v in row] for row in m] for m, _ in side] for side in sides]
        doubts = [[float(d) for _, d in side] for side in sides]
        w = [mp.fprod(weights[a][0][k] for a, k in enumerate(t)) for t in place]
        spread = 1/mp.fprod(1-d/min(v) for v, d in weights)
        values, doubt = {}, {}
        for i, j in upper(n):
            a, b = place[i], place[j]
            total, slack, size = mpf(0), 0., 0.
            for q, omega in enumerate(kernel):
                x, y, z = (sides[s][q][0][b[s]][a[s]] for s in range(3))
                total += omega*mpf(x)*y*z
                m = [sizes[s][q][b[s]][a[s]] for s in range(3)]
                e = [doubts[s][q] for s in range(3)]
                slack += float(omega)*excess(m, e)
                size += float(omega)*(m[0]+e[0])*(m[1]+e[1])*(m[2]+e[2])
            product_ = w[i]*w[j]
            values[i, j] = total/product_
            doubt[i, j] = (slack+float(spread**2-1)*size)/float(product_)
        return values, doubt

    def tolerances(self, plan, pairs):
        """GPB-EQ-107 for two unit charges with absolute elements, and the dense rounding."""
        n, change = plan.functions, float(pairs.change())
        place = [plan.triple(i) for i in range(n)]
        weights = [float(pairs.weight(i)) for i in range(n)]
        terms = []
        for q, omega in enumerate(plan.weights):
            three = [pairs.pair(s, q) for s in range(3)]
            terms.append((float(omega), [[[abs(float(v)) for v in row] for row in m]
                                         for m, _ in three], [float(e) for _, e in three]))
        count = (plan.terms+8)*float(self.eps)
        result = {}
        for i, j in upper(n):
            a, b = place[i], place[j]
            error = size = most = 0.
            for omega, values, e in terms:
                m = [values[s][b[s]][a[s]] for s in range(3)]
                error += omega*excess(m, e)
                size += omega*m[0]*m[1]*m[2]
                most += omega*(m[0]+e[0])*(m[1]+e[1])*(m[2]+e[2])
            result[i, j] = (change*most+error+count/(1-count)*size)*(1+1e-9)/weights[i]/weights[j]
        return result

    def multiplied(self, pairs, v, absolute=False, shift=0, right=None):
        """V v from the stored factors, or a sum of absolute terms; `shift` adds the errors to
        the factors. With `right`, the inner product with it before the last division."""
        plan, read = pairs.plan, abs if absolute else (lambda x: x)
        nx, ny, nz = plan.shape
        n = nx*ny*nz
        w = [pairs.weight(i) for i in range(n)]
        start, out = [read(x)/y for x, y in zip(v, w)], [mpf(0)]*n
        for q, omega in enumerate(plan.weights):
            x = start
            for axis, (stride, size) in enumerate(((1, nx), (nx, ny), (nx*ny, nz))):
                m, e = pairs.pair(axis, q)
                m = [[read(t)+shift*e for t in row] for row in m]
                x = [mp.fdot((m[i//stride % size][s], x[i+(s-i//stride % size)*stride])
                             for s in range(size)) for i in range(n)]
            for i, value in enumerate(x):
                out[i] += omega*value
        if right is not None:
            return mp.fsum(abs(r)/y*x for r, y, x in zip(right, w, out))
        return [x/y for x, y in zip(out, w)]

    # Elements --------------------------------------------------------------------

    def compared(self, label, plan, pairs, dense, sides, kernel, extra=None):
        found = self.matrix(dense, plan.functions)
        weights = self.exact_weights(plan)
        for axis, (values, doubt) in enumerate(weights):
            for w, own in zip(pairs.weights(axis), values, strict=True):
                within(f'{label}: weights', w-own, pairs.weight_error(axis)+self.eps*abs(w)+doubt)
        limits = self.tolerances(plan, pairs)
        values, doubts = self.elements_of(plan, sides, weights, kernel)
        largest = max(abs(v) for row in found for v in row)
        applied = [limits[k]+2*doubts[k] for k in limits]
        if self.p == 53:
            within(f'{label}: largest tolerance / ceiling 2^-30', max(applied),
                   mpf(2)**-30*largest)
        for i, j in upper(plan.functions):
            check(found[j][i] == found[i][j], f'{label}: symmetry')
            within(f'{label}: element', found[j][i]-values[i, j], limits[i, j]+2*doubts[i, j])
        within(f'{label}: uncertainty of the oracle / estimate of production',
               max(doubts[k]/limits[k] for k in limits), 1)
        print(f'  {label}: {plan.shape} sites, {plan.terms} terms, largest element '
              f'{mp.nstr(largest, 6)}, tolerance {mp.nstr(mpf(min(limits.values())), 3)} to '
              f'{mp.nstr(mpf(max(limits.values())), 3)}, with the uncertainty of the oracle '
              f'{mp.nstr(mpf(min(applied)), 3)} to {mp.nstr(mpf(max(applied)), 3)}', flush=True)
        return found, values, limits

    def elements(self):
        """S1 with the stored panels; also the forms of vectors against GPB-EQ-107."""
        n, unit = 60, [mpf(0)]*60
        unit[31] = mpf(1)
        vectors = self.vector(n), [abs(v) for v in self.vector(n)], unit
        plan, _, pairs, rows = self.prepared(
            self.helium(), ['interaction-matrix', 2**40],
            *(['interaction-errors', *self.given(u), *self.given(v)]
              for u in vectors for v in vectors))
        found, values, limits = self.compared('S1', plan, pairs, rows[0], self.stored_pairs(plan),
                                              plan.weights)
        self.semidefinite(found, limits)
        # GPB-EQ-107 for complete vectors, and for unit charges: the exact form is that of the
        # oracle, the computed one that of the stored factors.
        images = [self.multiplied(pairs, v) for v in vectors]
        whole = [[values[min(i, k), max(i, k)] for i in range(n)] for k in range(n)]
        exact = [[mp.fdot(row, v) for row in whole] for v in vectors]
        for k, row in enumerate(rows[1:]):
            u, v = divmod(k, 3)
            weights, factors = Tokens(row).numbers(2)
            within('S1: form / GPB-EQ-107', mp.fdot(vectors[u], images[v]) -
                   mp.fdot(vectors[u], exact[v]), weights+factors)

    @staticmethod
    def semidefinite(found, limits):
        """V plus a bound of its error has a Cholesky factor."""
        n = len(found)
        shift, rows = n*mpf(max(limits.values())), []
        for i in range(n):
            row = []
            for j in range(i+1):
                rest = found[j][i]-mp.fdot(row[:j], rows[j][:j] if j < i else row[:j])
                if j == i:
                    check(rest+shift > 0, 'interaction is not positive semidefinite')
                    row.append(mp.sqrt(rest+shift))
                else:
                    row.append(rest/rows[j][j])
            rows.append(row)

    def two(self, strength, sums):
        """S2 and S3."""
        return Request(self.p, [(2, ('0.125', '-0.25', '0.5')), (1, ('1.25', '0.875', '-1'))],
                       strength=strength, sites=SITES, more=(1, 0), sums=sums)

    def real(self):
        """S2 with 24 terms of a real sum."""
        request = self.two('0.28', ('1e-3', '5', '4e4'))
        plan, _, pairs, rows = self.prepared(request, ['interaction-matrix', 2**40])
        self.planned('S2', request, plan)
        check(plan.terms == 24, f'terms of the sum: {plan.terms}')
        self.compared('S2', plan, pairs, rows[0], self.float_pairs(plan, plan.exponents),
                      plan.weights)

    # Actions, fields -------------------------------------------------------------

    def actions(self):
        mp.prec = max(4*self.p+60, 400)
        n, eps = 60, self.eps
        u, v = self.vector(n), self.vector(n)
        plan, factors, pairs, rows = self.prepared(
            self.helium(), *([name, *self.given(x)] for x in (u, v)
                             for name in ('interaction', 'interaction-rounding')),
            ['interaction-errors', *self.given(u), *self.given(v)],
            ['interaction-matrix', 2**40], ['matrix', 2**40], ['attraction-matrix', 2**40],
            ['allocations'])
        nx, ny, nz = plan.shape
        nu = nx+ny+plan.terms*nz+8
        smallest, most = nu*eps/(1-nu*eps), mpf('1.01')*nu*eps/(1-2*nu*eps)
        least, high = mpf(2)**(one.NORMAL[self.p]+120), mpf(2)**(20-mp.prec)
        images, bounds = [], []
        for x, image, bound in zip((u, v), rows[0:4:2], rows[1:4:2]):
            image, t = Tokens(image).numbers(), Tokens(bound)
            check(t.int() == nu, 'count of the roundings')
            bound = t.numbers()
            value, size = self.multiplied(pairs, x), self.multiplied(pairs, x, True)
            for i in range(n):
                within('action: rounding / bound', image[i]-value[i], bound[i]+high*size[i])
                check(smallest*size[i] <= bound[i] <= most*size[i]+least,
                      'action: size of the bound')
            images.append(image)
            bounds.append(bound)
        within('action: symmetry', mp.fdot(u, images[1])-mp.fdot(v, images[0]),
               mp.fdot(map(abs, u), bounds[1])+mp.fdot(map(abs, v), bounds[0]))
        self.fields('S1', pairs, factors, u, v, Tokens(rows[4]).numbers(2))
        # The dense matrix and the action check each other.
        dense, limits = self.matrix(rows[5], n), self.tolerances(plan, pairs)
        count = (plan.terms+8)*eps
        for i in range(n):
            size = mp.fsum(abs(dense[k][i]*u[k]) for k in range(n))
            within('dense matrix against action', mp.fdot((dense[k][i], u[k]) for k in range(n)) -
                   images[0][i], bounds[0][i]+2*count*(size+self.multiplied_row(limits, i, u)))
        # h less its attraction is the kinetic energy.
        h, a = self.matrix(rows[6], n), self.matrix(rows[7], n)
        for i, j in upper(n):
            s, t = plan.triple(i), plan.triple(j)
            kinetic = [factors.kinetic(k).values[0][t[k]][s[k]] for k in range(3)
                       if all(s[m] == t[m] for m in range(3) if m != k)]
            check(a[j][i] == a[i][j], 'attraction: symmetry')
            within('attraction alone', h[j][i]-a[j][i]-mp.fsum(kinetic),
                   4*eps*(abs(h[j][i])+abs(a[j][i])+2*mp.fsum(map(abs, kinetic))))
        if self.p <= 53:
            check(rows[8] in (['0']*4, ['uncounted']), f'allocations in an action {rows[8]}')

    @staticmethod
    def multiplied_row(limits, i, u):
        return mp.fsum(limits[min(i, k), max(i, k)]*abs(x) for k, x in enumerate(u))

    def objects(self):
        """Adding makes a new object; neither it nor the first one feels the other."""
        n = 60
        u, start = self.given(self.vector(n)), [self.helium(10).words(), self.given_sum(),
                                                ['prepare-only']]
        *_, row, one_body, _, interaction = self.good(
            [*start, ['added', *u], ['apply', *u], ['interact-only'], ['interaction', *u]])
        take = iter(row)

        def image():
            check(int(next(take)) == n, 'length of an image')
            return [next(take) for _ in range(n)]
        parts = [image(), image()]
        check([next(take), next(take)] == ['0', '1'], 'only the new object has the interaction')
        parts += [image() for _ in range(5)]
        for k, (part, own) in enumerate(zip(parts, (one_body, one_body, interaction, one_body,
                                                    interaction, interaction, interaction))):
            own = own[1:]  # without the length
            check(part == own, f'objects: image {k} changed')
        rest = list(take)
        half = len(rest)//2
        check(half > 0 and rest[:half] == rest[half:], 'record changed from outside')

    def fields(self, label, pairs, factors, u, v, found):
        """Both terms of GPB-EQ-107 with the norms of GPB-EQ-102."""
        form = pairs.change()*self.multiplied(pairs, v, True, 1, u)
        plan, total = pairs.plan, mpf(0)
        defects = [self.defect(factors.overlap(i)) for i in range(3)]
        for q, omega in enumerate(plan.weights):
            sides = [pairs.pair(i, q) for i in range(3)]
            total += omega*self.norms(plan, plan.exponents[q], defects, [
                (mp.fsum(m[k][k] for k in range(len(m))), e) for m, e in sides])
        lengths = [mp.sqrt(mp.fsum((x/pairs.weight(i))**2 for i, x in enumerate(y)))
                   for y in (u, v)]
        for name, value, own in zip(('weights', 'interaction'), found,
                                    (form, total*lengths[0]*lengths[1])):
            check(0 <= value/own-1 <= mpf(2)**-18, f'{label}: field {name}: '
                  f'{mp.nstr(value, 10)}, own {mp.nstr(own, 10)}')

    @staticmethod
    def defect(s):
        return max(sum(abs(v-(a == b)) for b, v in enumerate(row))
                   for a, row in enumerate(s.values[0]))+s.n*s.error(0)

    @staticmethod
    def norms(plan, exponent, defects, sides):
        """D(p, epsilon) of one term from traces and errors of elements."""
        norms, errors = [], []
        for n, defect, (trace, e) in zip(plan.shape, defects, sides):
            regular = mp.sqrt(mp.pi/exponent)*(1+defect)
            errors.append(n*e)
            norms.append(min(regular, max(trace, 0)+n*e)+n*e)
        return excess(norms, errors)

    def constant(self):
        """One term with a tiny exponent and the weight one: V is one everywhere."""
        request = self.helium()
        rows = self.good([request.words(), ['sum', 1, '1p-80', 1, '1p0'], ['prepare'], ['interact'],
                          ['interaction-matrix', 2**40]])
        plan = Plan(rows[1])
        pairs = Interaction(rows[3], plan)
        found, limits = self.matrix(rows[4], plan.functions), self.tolerances(plan, pairs)
        # |1 - exp(-zeta r^2)| <= zeta r^2 with absolute densities below (2 w)^2 and r < 2^14.
        for i, j in upper(plan.functions):
            within('constant term: element', found[j][i]-1, limits[i, j]+mpf(2)**-40*mpf(2)**-8)
        q = [abs(v) for v in self.vector(plan.functions)]
        for row in found:
            within('constant term: charge', mp.fdot(row, q)-mp.fsum(q),
                   mp.fsum(q)*(max(limits.values())+mpf(2)**-48))

    # 1/r -------------------------------------------------------------------------

    def coulomb(self, label, strength):
        """Twenty elements against 1/r, CGS-EQ-101 with panels in ln(tau) and GPB-EQ-108."""
        request = self.two(strength, FULL_SUM)
        plan, factors, pairs, rows = self.prepared(request, ['interaction-matrix', 2**40])
        self.planned(label, request, plan)
        check(plan.terms == 95, f'terms of the sum: {plan.terms}')
        found, limits = self.matrix(rows[0], plan.functions), self.tolerances(plan, pairs)
        diagonal = [(i, i) for i in range(plan.functions)]
        sample = self.source.sample(diagonal, 8)+self.source.sample(
            [k for k in upper(plan.functions) if k[0] != k[1]], 12)
        # One panel from zero and equal panels in ln(tau). Two rules with different panels; the
        # value is that of the finer one, the difference its uncertainty.
        low, high = mpf(1)/50, mpf(3000)

        def rule(steps):
            width, points = mp.log(high/low)/steps, one.legendre(10)
            return [(low*(1+t)/2, low*w/2) for t, w in points] + \
                [(tau, w*tau*width/2) for k in range(steps) for t, w in points
                 for tau in [low*mp.exp(width*(k+(1+t)/2))]]
        fine, other = rule(9), rule(8)
        fine.append((high, mpf(0)))  # for the rest beyond it
        nodes = [*fine, *other]
        sides = self.float_pairs(plan, *([tau**2 for tau, _ in x] for x in (fine, other)))
        weights = self.exact_weights(plan)
        kernel = [2/mp.sqrt(mp.pi)*w for _, w in nodes]
        # Of the stored weights: what a product of six denominators can lose, and the least ones.
        change = 1/mp.fprod(1-d/min(v) for v, d in weights)**2-1
        kinetic = [side[0] for side in self.sides(plan, [[]]*3, [])]
        spot = {pair: k for k, pair in enumerate(upper(max(plan.shape)))}
        bounds = [self.absolute(a) for a in plan.axes]
        plus = one.alias_bound(plan.step)+plan.rounding
        first = mp.nint(mp.log(plan.exponents[1])/2/plan.step)
        merged = one.merged_bound(plan.step, first, request.sums[1])
        node = mp.exp(plan.step*mp.nint(mp.log(plan.node)/plan.step))
        norm = mp.fprod(1+self.defect(factors.overlap(i)) for i in range(3))
        visible = most = mpf(0)
        for i, j in sample:
            a, b = plan.triple(i), plan.triple(j)
            own = [mp.fprod(weights[s][0][k] for s, k in enumerate(t)) for t in (a, b)]
            least = [mp.fprod(weights[s][0][k]-weights[s][1] for s, k in enumerate(t))
                     for t in (a, b)]
            products = [[sides[s][q][0][b[s]][a[s]] for s in range(3)] for q in range(len(nodes))]
            values = [k*mp.fprod(map(mpf, x)) for k, x in zip(kernel, products)]
            value = mp.fsum(values[:len(fine)])
            spread = abs(value-mp.fsum(values[len(fine):]))
            slack = mp.fsum(kernel[q]*excess([abs(v) for v in products[q]],
                                             [sides[s][q][1] for s in range(3)])
                            for q in range(len(fine)))
            present = [s for s in range(3) if all(a[m] == b[m] for m in range(3) if m != s)]
            slope = mp.fsum(kinetic[s][0][spot[tuple(sorted((a[s], b[s])))]] for s in present)
            unsure = mp.pi*mp.fsum(kinetic[s][1] for s in present)  # of pi times the slope
            slack += unsure/(4*high**4)

            def rest(tau, i=i, j=j, slope=slope):
                return mp.pi*(i == j)/tau**2-mp.pi*slope/(4*tau**4)
            # The next order falls as tau^-7 below the integral: what it is at the end, times
            # tau/6. Twice that covers the orders after it.
            last = 2/mp.sqrt(mp.pi)*mp.fprod(map(mpf, products[len(fine)-1])) - \
                (2*mp.pi*(i == j)/high**3-mp.pi*slope/high**5)
            end = 2/mp.sqrt(mp.pi)*excess([abs(v) for v in products[len(fine)-1]],
                                          [sides[s][len(fine)-1][1] for s in range(3)]) + \
                unsure/high**5
            total = value+rest(high)
            doubt = (spread+slack+(abs(last)+end)*high/3+abs(total)*change)/(least[0]*least[1])
            exact = total/(own[0]*own[1])
            # GPB-EQ-108 for two unit charges.
            y = [1/w for w in least]
            whole, outside = ([mp.fprod(bounds[s][0][k] for s, k in enumerate(t))/w
                               for t, w in zip((a, b), least)],
                              [mp.fsum(bounds[s][1][t[s]]*mp.fprod(
                                  bounds[m][0][t[m]] for m in range(3) if m != s)
                                  for s in range(3))/w for t, w in zip((a, b), least)])
            contact = norm*mp.pi/node**2*y[0]*y[1]
            pairs_ = []
            for s, t in ((0, 1), (1, 0)):
                c, d = whole[s], mp.sqrt(4*mp.pi*norm)*y[s]
                radius = (2*c/d)**(mpf(2)/3)
                pairs_.append(whole[t]*(c/radius+d*mp.sqrt(radius)))
            allowance = contact+(plus+merged)*min(pairs_) + \
                plan.weights[0]*(whole[0]*outside[1]+outside[0]*whole[1])
            limit = limits[i, j]+allowance
            difference = found[j][i]-exact
            kind = 'diagonal' if i == j else 'others'
            within(f'{label}: 1/r, {kind}', difference, limit+2*doubt)
            within(f'{label}: uncertainty of 1/r / limit', doubt, limit/4)
            most = max(most, abs(difference))
            term = plan.weights[0]*mp.fprod(pairs.pair(s, 0)[0][b[s]][a[s]] for s in range(3)) / \
                (pairs.weight(i)*pairs.weight(j))
            visible = max(visible, term/(limit+2*doubt))
            print(f'  {label}, {kind} {a} {b}: {mp.nstr(found[j][i], 10)}, less 1/r '
                  f'{mp.nstr(difference, 3)}, uncertainty {mp.nstr(doubt, 2)}, contact term '
                  f'{mp.nstr(contact, 3)}, limit {mp.nstr(limit, 3)}', flush=True)
        print(f'  {label}: largest difference {mp.nstr(most, 3)}, merged term up to '
              f'{mp.nstr(visible, 3)} limits', flush=True)
        return visible

    def absolute(self, axis):
        """Bounds of the integral of |chi| for each site, all of it and what lies farther than
        R_max/(2 sqrt 3) from the middle of the sites."""
        mapping = axis.map(self.p)
        bounds, ends, _, parts = self.cells(mapping, axis.first, axis.last)
        centers = [(float(x), float(c)) for x, c in zip(mapping.centers, mapping.cores)]
        middle = (ends[axis.first*parts]+ends[axis.last*parts])/2
        distance = float(FULL_SUM[1])/2/math.sqrt(3)
        whole, outside = [], []
        for site in range(axis.first, axis.last+1):
            total = far = 0.
            for k, v in bounds.items():
                low, high = ends[k+site*parts], ends[k+site*parts+1]
                density = 1/float(mapping.spacing)+sum(
                    1/math.hypot(max(abs(low-y), abs(high-y)), c) for y, c in centers) / \
                    float(mapping.strength)
                part = v/math.sqrt(density)/parts*(1+1e-6)
                total += part
                if max(abs(low-middle), abs(high-middle)) > distance*(1-1e-6):
                    far += part
            whole.append(total)
            outside.append(far)
        return whole, outside

    def near(self):
        check(self.coulomb('S2, 95 terms', '0.28') > 1, 'merged term not visible')

    def wide(self):
        check(self.coulomb('S3, 95 terms', '0.7') > 100, 'merged term not visible')

    # Weights, declared numbers -----------------------------------------------------

    def weights(self):
        """GPB-EQ-007 for given arrays."""
        half, w, first = mpf(1)/2, mpf(3)/4, 5
        work = max(self.p, 53)
        error = mpf(2)**-10*w
        commands, expected = [], []

        def ask(ratios, weights, e, refused=None):
            commands.append(['check-weights', first, *self.given(weights), *self.given(ratios),
                             encode(e)])
            expected.append(None if refused is None else f'Weight of site {first+refused} is')
        good, ones = [w]*3, [mpf(1)]*3
        for ratio in (half, one.adjacent(half, work, True)):
            for k in range(3):
                ask([ratio if m == k else 1 for m in range(3)], good, error/4)
        ask(ones, good, error)
        for k in range(3):
            below = [one.adjacent(half, work, False) if m == k else 1 for m in range(3)]
            ask(below, good, error/4, k)
            ask([0 if m == k else 1 for m in range(3)], [0 if m == k else w for m in range(3)],
                error/4, k)
            ask([-1 if m == k else 1 for m in range(3)], [-w if m == k else w for m in range(3)],
                error/4, k)
            # The error against this weight alone.
            ask(ones, [w if m == k else 2*w for m in range(3)], one.adjacent(error, work, True), k)
        ask(ones, good, mpf(0))
        commands.append(['check-weights', first, *self.given(good), 3, '1p0', 'nan', '1p0', '0p0'])
        expected.append(f'Weight of site {first+1} is')
        self.answers(commands, expected)

    def products(self):
        """The range of the products of the weights, for given arrays."""
        commands, expected = [], []

        def ask(x, y, z, refused):
            commands.append(['check-products', *self.given(x), *self.given(y), *self.given(z)])
            expected.append('Product of the weights' if refused else None)
        bits, top = one.NORMAL[self.p], one.TOP[self.p]
        a, b = mpf(2)**(bits//2), mpf(2)**(bits-bits//2)
        few, plenty = [mpf(1), mpf(2)], mpf(2)**((top+1)//2)
        ask(few, [mpf(4), a], [2*b, mpf(4)], False)
        # The smallest normal number is accepted as an exact or correctly rounded product, but
        # mpfr also rounds up to it from everything above half of it.
        unit, mpfr = mpf(2)**-self.p, self.p == 256
        ask(few, [mpf(4), a], [b, mpf(4)], False)
        ask([mpf(1)/4, mpf(1)], [a], [4*b], False)
        ask([mpf(2)**bits], [mpf(1)], [mpf(1)], False)
        if not mpfr:  # only the weight itself is too small
            ask([mpf(2)**(bits-1)], [mpf(4)], [mpf(4)], True)
        ask(few, [mpf(4), a*(1-2*unit)], [b*(1+2*unit), mpf(4)], False)
        ask(few, [mpf(4), a*(1-unit)], [b, mpf(4)], mpfr)  # the others: a tie, to even
        ask([(1-unit)/4, mpf(1)], [a], [4*b], mpfr)
        ask(few, [mpf(4), a*(1-mpf(2)**-6)], [b, mpf(4)], True)
        ask([(1-mpf(2)**-6)/4, mpf(1)], [a], [4*b], True)
        ask(few, [mpf(4), a], [b/2, mpf(4)], True)
        ask([4*mpf(1), 8*mpf(1)], [a], [b/2], True)  # only the first product is too small
        ask([mpf(1)/4, mpf(1)], [a], [2*b], True)  # only the second one
        ask([mpf(1)/4, 1], [a], [mpf(8)*b], False)
        ask([mpf(1)/4], [plenty], [plenty], True)  # only the first product is too large
        ask([mpf(1), mpf(4)], [plenty], [plenty/4], True)
        ask([mpf(1)], [plenty], [plenty/4], False)
        self.answers(commands, expected)

    def answers(self, commands, expected):
        """Text of the refusal, or None."""
        for command, row, text in zip(commands, self.run(commands), expected, strict=True):
            answer = ' '.join(row)
            if text is None:
                check(row == [command[0]], f'weights refused: {command}: {answer[:300]}')
            else:
                check(answer.startswith(f'error numerical_failure {text}'),
                      f'weights not refused: {command}: {answer[:300]}')
        print('  given weights: both sides of each limit')

    def ratios(self):
        """The ratio that production forms from map and line, in the message of a refusal."""
        request = self.helium(10)
        start = [request.words(), self.given_sum(), ['prepare']]
        rows = self.good([*start, ['apply', *self.given([mpf(1)]*60)]])
        plan = Plan(rows[1])
        weights = self.exact_weights(plan)
        # Area of G_0 from the amplitudes: each primitive integrates to sqrt(2 pi) sigma.
        g = one.Function(self.words, 200)
        area = mpf((sum(g.taps)*g.height, -2*g.bits))*mp.sqrt(2*mp.pi)*g.rho/g.stride
        mapping = plan.axes[0].map(self.p)
        regular = [[area/mp.sqrt(mapping.density(mapping.locate(a.first+k), 60))
                    for k in range(a.n)] for a in plan.axes]

        def give(axis, k, ratio):
            changed = [rounded(mpf(ratio)*regular[axis][m] if m == k else v, self.p)
                       for m, v in enumerate(weights[axis][0])]
            return (['inject-weights', plan.sets[axis], *self.given(changed), '0p0'], changed[k],
                    changed[k]/regular[axis][k])
        commands, expected = start, [None]*3
        for axis, a in enumerate(plan.axes):
            for k in (0, a.n-1):
                for ratio in ('0.499', '-1', '0'):
                    command, weight, exact = give(axis, k, ratio)
                    commands = [*commands, command, ['interact-only'],
                                ['apply', *self.given([mpf(1)]*60)]]
                    expected += [None, (AXES[axis], a.first+k, exact, weight), rows[-1]]
            commands.append(give(axis, 0, '0.501')[0])  # accepted at the end
            expected.append(None)
        commands.append(['interact-only'])
        expected.append(None)
        for command, row, want in zip(commands, self.run(commands), expected, strict=True):
            text = ' '.join(row)[:300]
            if want is None:
                check(row[0] == command[0], f'weights: {text}')
            elif isinstance(want, list):
                check(row[1:] == want, 'one-body operator changed by a refusal')
            else:
                axis, site, ratio, weight = want
                head = f'error numerical_failure Axis {axis}: Weight of site {site} is not safe'
                check(text.startswith(head), f'weights: expected {head}: {text}')
                found = [mpf(x.split(',')[0]) for x in (text.split('weight ')[-1],
                                                        text.split('regular value ')[-1])]
                within('weights: ratio in the message', found[1]-ratio, mpf(2)**-20)
                within('weights: weight in the message', found[0]-weight, mpf(2)**-20)

    def alone(self, weights):
        """One function on each axis with declared weights and without errors of the overlap."""
        request, _ = self.single()
        rows = [request.words(), self.given_sum(), ['prepare-only']]
        rows += [['inject', 'overlap', i, 0, 1, '1p0', '0p0'] for i in range(3)]
        rows += [['blank-pairs']]
        rows += [['inject-weights', i, 1, encode(w), encode(e)] for i, (w, e) in
                 enumerate(weights)]
        return rows

    def regular(self):
        """Weights close to those of the three sites 0, 1, 2, and their errors."""
        _, plan = self.single()
        values = [rounded(w[0][0], 12) for w in self.exact_weights(plan)]
        return [(w, w*mpf(2)**-10*s) for w, s in zip(values, (mpf(1), mpf(3)/4, mpf(1)/2))]

    def declared(self):
        """GPB-EQ-106 and GPB-EQ-107 with large declared errors, on one function. The true
        factors stay below sqrt(pi/zeta), as those of any orthonormal functions."""
        weights = self.regular()
        a, e = (mpf(1)/4, mpf(1)/8, mpf(3)/8), (mpf(1)/8, mpf(1)/4, mpf(1)/16)
        names, exponents, kernel = self.terms()
        omega = [decode(w) for w in kernel]
        size = [mpf(2)**mp.floor(mp.log(mp.sqrt(mp.pi/decode(z)), 2)) for z in exponents]
        whole = mp.fsum(o*s**3 for o, s in zip(omega, size))
        q, other = mpf(3)/2, mpf(-5)/4
        commands = self.alone(weights)
        commands += [['inject-pair', i, k, 1, encode(a[i]*s), encode(e[i]*s)]
                     for i in range(3) for k, s in enumerate(size)]
        commands += [['interaction-errors', 1, encode(q), 1, encode(other)],
                     ['interaction', 1, encode(q)], ['interaction-matrix', 2**40]]
        rows = self.good(commands)
        field, factors = Tokens(rows[-3]).numbers(2)
        w = mp.fprod(x for x, _ in weights)
        y = abs(q*other)/w**2
        computed = q*other*whole*mp.fprod(a)/w**2
        # True factors a + e and true weights less their errors are possible.
        possible = q*other*whole*mp.fprod(x+s for x, s in zip(a, e)) / \
            mp.fprod(x-s for x, s in weights)**2
        change = 1/mp.fprod(1-s/x for x, s in weights)**2-1
        own = change*y*whole*mp.fprod(x+s for x, s in zip(a, e))
        within('declared errors: possible change / GPB-EQ-107', possible-computed, field+factors)
        norms = mpf(0)
        for z, o, s in zip(map(decode, exponents), omega, size):
            p = [min(mp.sqrt(mp.pi/z), (x+t)*s)+t*s for x, t in zip(a, e)]
            norms += o*excess(p, [t*s for t in e])
        for name, value, want in (('weights', field, own), ('interaction', factors, y*norms)):
            check(0 <= value/want-1 <= mpf(2)**-18, f'declared errors: {name}: '
                  f'{mp.nstr(value, 8)}, own {mp.nstr(want, 8)}')
        self.uncertain_overlap(weights, exponents, omega, size)
        value = whole*mp.fprod(a)/w**2
        for row, factor in ((rows[-2], q), (rows[-1], 1)):
            within('one function', Tokens(row[1:]).number()/factor-value, 20*self.eps*value)
        print('  declared errors: fields')

    def uncertain_overlap(self, weights, exponents, omega, size):
        """Traces above sqrt(pi/zeta), so that the norms contain the defect of the overlap."""
        a, e = (mpf(2), mpf(5)/2, mpf(9)/4), (mpf(1), mpf(3)/2, mpf(5)/4)
        overlaps = (mpf(1), mpf(1)/16), (mpf(33)/32, mpf(0)), (mpf(31)/32, mpf(1)/32)
        commands = self.alone(weights)
        commands += [['inject', 'overlap', i, 0, 1, encode(s), encode(d)]
                     for i, (s, d) in enumerate(overlaps)]
        commands += [['inject-pair', i, k, 1, encode(a[i]*s), encode(e[i]*s)]
                     for i in range(3) for k, s in enumerate(size)]
        found = Tokens(self.good([*commands, ['interaction-errors', 1, '1p0', 1, '1p0']])[-1])
        value, y = found.numbers(2)[1], 1/mp.fprod(x for x, _ in weights)**2

        def field(defects):
            total = mpf(0)
            for z, o, s in zip(map(decode, exponents), omega, size):
                regular = mp.sqrt(mp.pi/z)
                check(all(regular*(1+d) < (x+t)*s for x, t, d in zip(a, e, defects)),
                      'declared overlaps: trace too small')
                total += o*excess([regular*(1+d)+t*s for t, d in zip(e, defects)],
                                  [t*s for t in e])
            return y*total
        defects = [abs(s-1)+d for s, d in overlaps]
        want = field(defects)
        for i in range(3):  # each of them is visible
            less = field([0 if k == i else d for k, d in enumerate(defects)])
            check(less < want*(1-mpf(2)**-8), 'declared overlaps: defect not visible')
        check(0 <= value/want-1 <= mpf(2)**-18, f'declared overlaps: interaction: '
              f'{mp.nstr(value, 8)}, own {mp.nstr(want, 8)}')

    def dense(self):
        """Elements within the range, whose products leave it in between. One function on each
        axis; the first two terms of the sum have values, the other factors are zero."""
        names, _, kernel = self.terms()
        omega, terms = [decode(w) for w in kernel], len(names)
        weights = [(w, mpf(0)) for w, _ in self.regular()]
        w = mp.fprod(x for x, _ in weights)
        p, low, top = self.p, one.NORMAL[self.p], one.TOP[self.p]
        odd = [rounded(mpf(k)/7, p) for k in (5, 6, 8)]
        room = min(p, 60)

        def three(*exponents):
            return [mp.ldexp(m, k) for m, k in zip(odd, exponents)]
        # The probe needs seconds for a number with an exponent near 2^30, so mpfr has one order
        # only and one case with two terms. It also needs room for the last bit of the input.
        end = low+(4 if p < 256 else 300)
        tiny, part, huge = 2*low//3, (low-room//2)//2, 2*top//3
        cases = {'lost': (tiny, tiny, top-4), 'partly lost': (part, part, top//2),
                 'too large': (huge, huge, end)}
        cases = [(f'{name}, last {AXES[k]}', three(*(x[(m-k) % 3-1] for m in range(3))))
                 for name, x in cases.items() for k in (range(3) if p < 256 else (2,))]
        zero = [encode(mpf(0))]*2
        commands = self.alone(weights)
        commands += [[*kind, i, k, 1, *zero] for i in range(3) for k in range(terms)
                     for kind in (['inject-pair'], ['inject', 'gaussian'])]
        commands += [['inject', 'kinetic', i, 0, 1, *zero] for i in range(3)]
        start = len(commands)

        def give(term, x):
            return [[*kind, i, term, 1, encode(v), '0p0'] for i, v in enumerate(x)
                    for kind in (['inject-pair'], ['inject', 'gaussian'])]
        ask = [[name, 2**40] for name in ('interaction-matrix', 'attraction-matrix', 'matrix')]
        count, wanted = (terms+8)*self.eps, []

        def expect(label, values, floor=mpf(0)):
            """The value with the absolute error of the end of the range, or a refusal."""
            wanted.extend((label, v, None if v is None else count*size+floor)
                          for v, size in values)
        for label, x in cases:
            product_ = mp.fprod(x)
            # The second term has the same size without leaving the range.
            k = int(mp.floor(mp.log(product_, 2)))
            y = three(k//3, k//3, k-2*(k//3))
            commands += [*give(0, x), *give(1, [mpf(0)]*3), *ask]
            sums = [omega[0]*product_]
            if p < 256 or label == cases[-1][0]:
                commands += [*give(1, y), *ask]
                sums.append(sums[0]+omega[1]*mp.fprod(y))
            for v in sums:
                expect(label, ((v/w**2, v/w**2), (-2*v, 2*v), (-2*v, 2*v)))
        # A kinetic energy of the size of the attraction.
        t = mp.ldexp(odd[0], int(mp.floor(mp.log(v, 2))))
        commands += [['inject', 'kinetic', 1, 0, 1, encode(t), '0p0'], *ask,
                     ['inject', 'kinetic', 1, 0, 1, *zero], *give(1, [mpf(0)]*3)]
        expect('kinetic energy', ((v/w**2, v/w**2), (-2*v, 2*v), (t-2*v, t+2*v)))
        # The end of the range: the error is that of its last unit, and above it is a refusal.
        x = three(low//2, low-low//2-7, 0)
        v = omega[0]*mp.fprod(x)
        commands += [*give(0, x), *ask]
        expect('subnormal element', ((v/w**2, v/w**2), (-2*v, 2*v), (-2*v, 2*v)),
               mpf(2)**(low if p == 256 else low-p+1))
        commands += [*give(0, three(top//2, top-top//2, 8)), *ask]
        expect('element above the range', ((None, 0),)*3)
        rows = self.run(commands)
        check(all(row[0] == c[0] for row, c in zip(rows[:start], commands)), 'dense: start')
        rows = [row for row, c in zip(rows, commands) if c in ask]
        kinds = 'interaction', 'attraction', 'h'
        for k, (row, (label, value, limit)) in enumerate(zip(rows, wanted, strict=True)):
            name = f'dense {kinds[k % 3]}: {label}'
            if value is None:
                check(row[:2] == ['error', 'numerical_failure'] and row[-1] == 'finite',
                      f'{name}: not refused: {" ".join(row)[:200]}')
                continue
            check(row[0] != 'error', f'{name}: {" ".join(row)[:200]}')
            within(name, decode(row[2])-value, limit)
        print('  dense elements: products beyond the range')

    def order(self):
        """Each element is the result of the plain operations in the order of the design, bit by
        bit: GPB-EQ-001 term by term, then the kinetic energies, and GPB-EQ-006 with both
        divisions. One site on y and z, so that the factors on x give every element of the
        matrix its own terms."""
        n = 20 if self.p <= 53 else 10
        request = Request(self.p, [(2, ('0', '0', '0'))], bits=10, more=(1, 0),
                          sites=((0, n-1), (1, 1), (2, 2)))
        _, exponents, _ = self.terms()
        omega = [(1, k) for k in (-4, 2, 0, 1, -1, 3)][:len(exponents)]
        start = [request.words(), ['sum', *self.words_of(exponents), *self.words_of(omega)],
                 ['prepare-only'], ['blank-pairs']]
        stages = [('ties', 3), ('factors', 2)]
        if self.p < 256:  # mpfr: group `dense`, because such numbers are slow in the probe
            stages.append(('ends', 3))
        cases = [(stage, *self.ordered(stage, n, omega)) for stage, k in stages for _ in range(k)]
        asked = [['interaction-matrix', 2**40], ['attraction-matrix', 2**40], ['matrix', 2**40]]
        commands = [*start, *(x for case in cases for x in (*case[1], *asked))]
        rows = [r for c, r in zip(commands, self.good(commands)) if c in asked]
        for k, (stage, _, wanted, exact) in enumerate(cases):
            for m, (name, _) in enumerate(asked):
                self.plain(f'order, {stage}: {name}', n, rows[3*k+m],
                              {at: v[m] for at, v in wanted.items()},
                              {at: v[m] for at, v in exact.items()}, len(omega)+8)
        print('  dense elements: plain operations, bit by bit')

    def plain(self, label, n, row, wanted, exact, count):
        p, unit = self.p, one.NORMAL[self.p]-self.p+1  # of the numbers below the normal range
        for (i, j), v in wanted.items():
            want = text(nearest(*v, p, unit))
            for found in (row[1+i+n*j], row[1+j+n*i]):
                check(found == want, f'{label} {i} {j}: {found}, not {want}')
        for at, (value, size) in exact.items():
            within(f'{label}, exact sum', decode(text(nearest(*wanted[at], p, unit)))-value,
                   count*self.eps*size+mpf(2)**unit)

    @staticmethod
    def words_of(x):
        return [len(x), *(v if isinstance(v, str) else text(v) for v in x)]

    def shaped(self, k):
        """A number of at most p bits between 2^k and 2^(k+1), of either sign."""
        p, some = self.p, self.source
        m = some.choice((1, 3, 2**p-1, 2**(p-1)+1, 2**p-3, some.getrandbits(p-1)+2**(p-1),
                         some.getrandbits(p-1)+2**(p-1)))
        return nearest(m*some.choice((1, -1)), k-m.bit_length()+1, p)

    def series(self, k, count):
        """Terms that cancel, that are ties, or whose exponents are far apart."""
        p, some = self.p, self.source
        reach = min(5*p, 100 if p == 24 else 1280)
        kind = some.randrange(5)
        if kind < 2:
            result = [self.shaped(k+some.randint(*((-3, 3), (-reach, 0))[kind]))
                      for _ in range(count)]
        elif kind == 2:  # each at the edge of what the sum before it can feel
            result = [self.shaped(k)]
            while len(result) < count:
                k -= some.randint(-1, 2) if len(result) > 1 else some.randint(p-2, p+3)
                result.append(self.shaped(k))
        else:  # a sum that vanishes, or all but its last bit, and what comes after it
            first = self.shaped(k)
            m, e = first
            shift = p-abs(m).bit_length()
            second = nearest(-(m << shift)+some.choice((1, -1))*(kind == 4), e-shift, p)
            result = [first, second]
            if kind == 4 and some.random() < 0.5:  # just below a power of two
                rest = plus(first, second, p)
                third = self.shaped(height(rest)-some.randint(p-1, p+2))
                result.append((-abs(third[0]) if rest[0] > 0 else abs(third[0]), third[1]))
            while len(result) < count:
                result.append(self.shaped(k-some.choice((some.randint(p-3, reach), reach))))
            if some.random() < 0.3:
                some.shuffle(result)
        return [(0, 0) if some.random() < 0.1 else x for x in result]

    def ordered(self, stage, n, omega):
        """The commands that give the factors, the elements of V, of the attraction and of h by
        plain operations, and at the ends of the range also the exact sums."""
        p, some, ends = self.p, self.source, stage == 'ends'
        low, top, terms = one.NORMAL[p], one.TOP[p], range(len(omega))
        # In `ties` the terms are the constructed ones; else products are rounded as well.
        if ends:
            side = [tuple(int(v*top)+some.randint(-5, 5) for v in some.choice(
                ((0.6, -0.95), (-0.6, 0.95), (0.7, -0.4), (-0.7, 0.4)))) for _ in terms]
        else:
            side = [(some.randint(-2, 2), some.randint(-2, 2)) for _ in terms]
        yz = [[(1, k) if stage == 'ties' else self.shaped(k) for k in pair] for pair in side]
        kinetic = [self.shaped(some.randint(-3, 3)) for _ in range(2)]
        weights = [[(abs(m), e) for m, e in (self.shaped(some.randint(1, 2)) for _ in range(size))]
                   for size in (n, 1, 1)]  # far above the limit of GPB-EQ-007
        x = [[[(0, 0)]*n for _ in range(n)] for _ in terms]
        t = [[(0, 0)]*n for _ in range(n)]
        wanted, exact, left_range = {}, {}, 0
        for i, j in upper(n):
            i, j = min(i, j), max(i, j)
            k = some.randint(0, 5)+some.choice((0, 3*p))  # values above and below one
            if ends:
                k = some.choice((some.randint(low-p-3, low+6), top-16, some.randint(low, top-16),
                                 int(some.choice((0.25, -0.25))*top)))
            series = self.series(k, len(omega))
            for q, v in enumerate(series):
                e = v[1]-omega[q][1]-sum(side[q])
                if v[0] and low <= e and e+p < top:
                    x[q][i][j] = x[q][j][i] = v[0], e
            seen = []  # every intermediate number

            def product_(omega, q, i=i, j=j, seen=seen):
                for v in (x[q][i][j], *yz[q]):
                    omega = times(omega, v, p)
                    seen.append(omega)
                return omega

            def total(values, seen=seen):
                result = 0, 0
                for v in values:
                    result = plus(result, v, p)
                    seen.append(result)
                return result

            def weight(i, seen=seen):
                seen.append(times(weights[1][0], weights[2][0], p))
                seen.append(times(seen[-1], weights[0][i], p))
                return seen[-1]
            value = total([product_(o, q) for q, o in enumerate(omega)])
            for w in (weight(i), weight(j)):
                value = over(value, w, p)
                seen.append(value)
            attraction = total([product_((-o[0], o[1]+1), q) for q, o in enumerate(omega)])
            t[i][j] = t[j][i] = nearest(*some.choice(
                (self.shaped(k), (0, 0), (-attraction[0], attraction[1]))), p, low-p+1)
            h = total([attraction, t[i][j], *(kinetic if i == j else ())])
            outside = any(v[0] and not low <= height(v) < top for v in seen)
            left_range += outside
            check(ends or not outside, 'order: a case beyond the normal range')
            wanted[i, j] = value, attraction, h
            if ends:  # the exact sums and those of the absolute terms
                parts = [mp.fprod(mpf(v) for v in (omega[q], x[q][i][j], *yz[q])) for q in terms]
                whole = mp.fprod(mpf(v) for v in (*weights[1], *weights[2], *weights[1],
                                                  *weights[2], weights[0][i], weights[0][j]))
                rest = list(map(mpf, (t[i][j], *(kinetic if i == j else ()))))
                exact[i, j] = [(mp.fsum(v)/w, mp.fsum(map(abs, v))/w) for v, w in (
                    (parts, whole), ([-2*v for v in parts], 1),
                    ([*(-2*v for v in parts), *rest], 1))]
        commands = [*(['inject-weights', i, *self.words_of(w), '0p0']
                      for i, w in enumerate(weights))]
        for q in terms:
            for kind in (['inject-pair'], ['inject', 'gaussian']):
                commands.append([*kind, 0, q, *self.words_of([v for r in x[q] for v in r]), '0p0'])
                commands += [[*kind, i+1, q, *self.words_of([v]), '0p0'] for i, v in
                             enumerate(yz[q])]
        commands += [['inject', 'kinetic', i, 0, *self.words_of(m), '0p0'] for i, m in
                     enumerate(([v for r in t for v in r], [kinetic[0]], [kinetic[1]]))]
        check(not ends or left_range > len(wanted)//4, 'order: products stay within the range')
        return commands, wanted, exact

    def close(self):
        """The same from a public request in binary32: sites so close that the numerator is lost,
        partly and at last completely, while the product of the weights is normal. In the wider
        types G1 refuses such pair factors."""
        for gamma in (26, 28):
            request = Request(self.p, [(2, ('0', '0', '0'))], strength=mpf(2)**-gamma,
                              sites=((0, 0),)*3, bits=10, more=(40, 0))
            rows = self.good([request.words(), ['prepare-only'], ['interact'],
                              ['interaction-matrix', 2**40]])
            plan = Plan(rows[0])
            pairs = Interaction(rows[2], plan)
            check(plan.terms == 6, f'terms of the sum: {plan.terms}')
            value = mp.fsum(o*pairs.pair(0, q)[0][0][0]**3 for q, o in enumerate(plan.weights)) / \
                pairs.weight(0)**2
            within('dense interaction of close sites', decode(rows[3][1])-value,
                   (plan.terms+8)*self.eps*value)
        print('  dense elements: close sites')

    def lost(self):
        """Products that leave the range of the preparation type: no field may vanish."""
        weights, (names, _, kernel) = self.regular(), self.terms()
        terms, omega = len(names), [decode(w) for w in kernel]
        work = max(self.p, 53)
        least = mpf(2)**one.NORMAL[work]
        cube, root = (mpf(2)**-((work-one.NORMAL[work])//k+5) for k in (3, 2))
        none = [(w, mpf(0)) for w, _ in weights]
        w = mp.fprod(x for x, _ in weights)
        zero = [['inject-pair', i, k, 1, '0p0', '0p0'] for i in range(3) for k in range(terms)]

        def ask(q, other):
            return ['interaction-errors', 1, encode(q), 1, encode(other)]
        cases = [
            # Values zero and errors e: norms 2e, thus 27 e^3 - 8 e^3.
            ('three errors', none, [['inject-pair', i, 0, 1, '0p0', encode(cube)]
                                    for i in range(3)], (1, 1), (0, 19*omega[0]*cube**3/w**2))]
        if self.p != 24:  # values and charges beyond the range of binary32
            cases += [
                ('error of a weight', [(weights[0][0], root), *none[1:]],
                 [['inject-pair', i, 0, 1, encode(mpf(v)), '0p0']
                  for i, v in enumerate((root, 1, 1))],
                 (1, 1), (2*root**2/weights[0][0]*omega[0]/w**2, 0)),
                ('charges', weights, [['inject-pair', i, 0, 1, '1p0', '1p-3'] for i in range(3)],
                 (root, root), None)]
        commands = []
        for k, (_, given, some, charges, _) in enumerate(cases):
            commands += [*self.alone(given)[0 if k == 0 else -3:], *zero, *some,
                         ask(*map(mpf, charges))]
        rows = [r for c, r in zip(commands, self.good(commands)) if c[0] == 'interaction-errors']
        for (name, given, _, charges, own), row in zip(cases, rows, strict=True):
            if own is None:
                y = root**2/w**2*omega[0]
                change = 1/mp.fprod(1-s/x for x, s in given)**2-1
                own = change*y*mpf(9)**3/8**3, y*(mpf(11)**3/8**3-mpf(10)**3/8**3)
            for value, want in zip(Tokens(row).numbers(2), own):
                room = least*4096*(1+omega[0])/w**2
                check(want <= value <= want*(1+mpf(2)**-18)+room and (value > 0) == (want > 0),
                      f'products below the range, {name}: {mp.nstr(value, 5)}, own '
                      f'{mp.nstr(want, 5)}')

    def underflow(self):
        """Charges at the end of the range: losses that no relative bound covers."""
        mp.prec = 2*abs(one.NORMAL[self.p])+400
        least = mpf(2)**(one.NORMAL[self.p]-self.p+1)
        x = [self.source.randrange(-2**12, 2**12)*least for _ in range(60)]
        _, _, pairs, rows = self.prepared(self.helium(10), ['interaction', *self.given(x)],
                                          ['interaction-rounding', *self.given(x)])
        t = Tokens(rows[1])
        nu, bound = t.int(), t.numbers()
        value, size = self.multiplied(pairs, x), self.multiplied(pairs, x, True)
        errors = [abs(a-b) for a, b in zip(Tokens(rows[0]).numbers(), value)]
        check(min(bound) > 0, 'underflow: no allowance')
        for error, b in zip(errors, bound):
            within('underflow in the interaction / bound', error, b)
        check(any(e > 2*nu*self.eps*s for e, s in zip(errors, size)), 'no loss by underflow')

    # Refusals --------------------------------------------------------------------

    def refusals(self):
        bad, failed, internal = 'invalid_input', 'numerical_failure', 'internal_error'
        # S1 has 60 functions; three sites in x and two in y are enough here.
        request = self.helium(10)
        request.sites = (-1, 1), (-1, 0), (0, 0)
        ones = self.given([mpf(1)]*6)
        use, act = ['apply', *ones], ['interaction', *ones]
        start = [request.words(), self.given_sum(), ['prepare-only']]
        commands, expected = [*start, use], [None]*4
        # Without an interaction, each entry; the one-body operator works on.
        for command in (act, ['interaction-rounding', *ones], ['interaction-matrix', 2**40],
                        ['interaction-errors', *ones, *ones], ['pair', 0, 0]):
            commands += [command, use]
            expected += [(bad, 'Factors have no interaction'), 3]
        commands += [['misuse', 'pairs-size'], ['interact-only'], use, act]
        expected += [(bad, 'Probe without pair factors'), None, 3, None]
        first = len(commands)-1
        size = 36*Plan(self.good(start)[0]).workspace_bytes//12
        terms = len(self.terms()[0])
        cases = [(['interact-only'], bad, 'have an interaction already'),
                 (['interaction-matrix', size-1], 'unsupported', 'Dense matrix above'),
                 (['interaction', 6, *['inf']+['0p0']*5], failed, 'not finite'),
                 (['interaction-errors', 6, *['nan']+['0p0']*5, *ones], failed,
                  'Charge is not finite'),
                 (['interaction-errors', *ones, 6, *['0p0']*5, 'inf'], failed,
                  'Charge is not finite'),
                 (['interaction', *self.given([mpf(1)]*5)], bad, 'wrong length'),
                 (['misuse', 'v-errors'], bad, 'wrong length'),
                 (['misuse', 'v-long'], bad, 'wrong length'),
                 (['misuse', 'v-same'], bad, 'overlap'), (['misuse', 'v-overlap'], bad, 'overlap')]
        cases += [(['misuse', f'workspace-{action}-{role}-{buffer}'], bad, 'workspace overlap')
                  for action, roles in (('interaction', ('in', 'out')),
                                        ('interactionrounding', ('in',)))
                  for role in roles for buffer in ('first', 'second')]
        cases += [(['misuse', f'pairs-{kind}'], internal, 'do not belong')
                  for kind in ('none', 'set', 'more', 'record', 'value', 'size', 'terms')]
        cases += [(['check-products', *(w for m in range(3) for w in
                                        ([0] if m == k else [1, '1p0']))], internal,
                   'Axis without a weight') for k in range(3)]
        cases += [(['misuse', f'pairs-part-{k}'], failed, 'negative or not finite')
                  for k in range(14)]
        cases += [(['misuse', 'pairs-nan'], failed, 'Factor is not finite'),
                  (['misuse', 'pairs-error'], failed, 'negative or not finite')]
        cases += [(['pair', axis, term], internal, text) for axis, term, text in (
            (3, 0, 'No such axis'), (-1, 0, 'No such axis'), (0, -1, 'No such term'),
            (0, terms, 'No such term'))]
        # Factors with an interaction cannot be made with weights that it refuses.
        cases.append((['inject-weights', 1, 2, '1p0', '-1p0', '0p0'], failed,
                      'Axis y: Weight of site 0 is not safe'))
        if self.p < 256:  # a charge whose quotient or image leaves the range
            most = encode(mpf(2)**(one.TOP[self.p]-1))
            cases += [([name, 6, *[most]*6], failed, 'not finite')
                      for name in ('interaction', 'interaction-rounding')]
        for command, kind, reason in cases:
            commands += [command, act]
            expected += [(kind, reason), first]
        commands += [['pair', 0, terms-1], ['interaction-matrix', size]]
        expected += [None, None]
        rows = self.run(commands)
        for command, row, want in zip(commands, rows, expected, strict=True):
            text = ' '.join(map(str, command))[:200]+': '+' '.join(row)[:300]
            if want is None:
                check(row[0] == command[0], f'next to a refusal: {text}')
            elif isinstance(want, int):
                check(row == rows[want], f'changed after a refusal: {text}')
            else:
                check(row[:2] == ['error', want[0]] and want[1] in ' '.join(row[2:]),
                      f'not refused: {want[1]}: {text}')
        # Without more sites the halo of three sites is too short for the smallest exponent.
        if self.p == 53:
            request = Request(self.p, [(2, ('0', '0', '0'))], sites=SITES)
            zero = ['inject-weights', 2, *self.given([mpf(0)]*5), '0p0']
            row = self.run([request.words(), self.given_sum(), ['prepare-only'],
                            ['interact-only'], ['apply', *self.given([mpf(1)]*60)], zero,
                            ['interact-only']])
            check(row[3][:3] == ['error', failed, 'Axis'] and row[4][0] == 'apply',
                  f'refusal of G1 without the axis: {" ".join(row[3])[:200]}')
            # The weights are tested before any integral that could be refused.
            check('Axis z: Weight of site -2' in ' '.join(row[6]),
                  f'weights not tested first: {" ".join(row[6])[:200]}')
        print('  refusals: both sides of each')

    # Pilot systems ------------------------------------------------------------------

    def system(self, label, nuclei, roots, even):
        """Fields for the density of the lowest roots of h, 95 terms."""
        request = Request(self.p, nuclei, margin='10', alignment=('both',)*3, sums=FULL_SUM)
        rows = self.good([request.words(), ['prepare-only'], ['interact-only'],
                          ['interaction-summary'],
                          ['density', roots, *even, encode(rounded(mpf('1e-6'), self.p))]])
        plan = Plan(rows[0])
        self.planned(label, request, plan)
        check(plan.terms == 95, 'terms of the sum')
        t, sets = Tokens(rows[3]), []
        for _ in range(t.int()):
            weights, record = t.numbers(), t.record()
            overlap, pairs = Matrices(t), []
            for _ in range(plan.terms):
                r = t.record()
                pairs.append((mp.fsum(t.numbers(len(weights))), r['total']*r['scale']))
            sets.append((weights, record['total']*record['scale'], self.defect(overlap), pairs))
        t.end()
        t = Tokens(rows[4])
        energies = t.numbers(roots)
        charges, image = t.numbers(), t.numbers()
        field, factors, attraction = t.numbers(3)
        t.end()
        three = [sets[s] for s in plan.sets]
        within(f'{label}: charge', mp.fsum(charges)-2*roots, mpf(2)**-40)
        total = mp.fsum(omega*self.norms(plan, plan.exponents[q], [s[2] for s in three],
                                         [s[3][q] for s in three])
                        for q, omega in enumerate(plan.weights))
        x, y, z = ([float(w) for w in s[0]] for s in three)
        length = math.fsum((float(c)/(a*b*d))**2 for c, (d, b, a) in zip(
            charges, ((d, b, a) for d in z for b in y for a in x), strict=True))
        own = total*length
        check(0 <= factors/own-1 <= mpf(2)**-18, f'{label}: field interaction: '
              f'{mp.nstr(factors, 8)}, own {mp.nstr(own, 8)}')
        # The factors are positive but for small elements far from the diagonal, so the
        # positive form is close to the form itself.
        change = 1/mp.fprod(1-s[1]/min(s[0]) for s in three)**2-1
        form = mp.fdot(charges, image)
        check(1-mpf(2)**-20 <= field/(change*form) <= mpf('1.01'), f'{label}: field weights')
        for name, value in (('interaction', factors), ('weights', field)):
            within(f'field {name} / ceiling', value, mpf(CEILING))
        print(f'  {label}: N = {plan.functions}, |y|^2 = {length:.4g}, interaction '
              f'{mp.nstr(factors, 3)}, weights {mp.nstr(field, 3)}, attraction '
              f'{mp.nstr(attraction, 3)}, roots {[mp.nstr(e, 9) for e in energies]}, half the '
              f'form {mp.nstr(form/2, 9)}', flush=True)
        return form

    def helium_density(self):
        form = self.system('He', [(2, ('0', '0', '0'))], 1, (1, 1, 1))
        # Four times the self-repulsion 5 Z/8 of 1s. An own coarse limit: basis and orbital are
        # approximate, and part C measures the difference.
        within('He: self-repulsion of 1s', form/4-mpf(5)/4, mpf(1)/1000)

    def beryllium_density(self):
        self.system('Be', [(4, ('0', '0', '0'))], 2, (1, 1, 1))

    def hydrogen_density(self):
        self.system('H2', [(1, ('0', '0', '0')), (1, ('0', '0', '1.4'))], 1, (1, 1, 0))

    def lithium_density(self):
        self.system('LiH', [(3, ('0', '0', '0')), (1, ('0', '0', '3.015'))], 2, (1, 1, 0))


GROUPS = ('elements', 'actions', 'objects', 'constant', 'weights', 'products', 'ratios',
          'declared', 'lost', 'dense', 'order', 'close', 'underflow', 'refusals', 'real', 'near',
          'wide', 'helium_density', 'beryllium_density', 'hydrogen_density', 'lithium_density')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe')
    parser.add_argument('--precision', type=int, required=True, choices=sorted(GOAL))
    parser.add_argument('--line', required=True, help='line data of the checker of G1')
    parser.add_argument('--stored', required=True, help='pair_panels.json of G1')
    parser.add_argument('--groups', nargs='+', choices=GROUPS, required=True)
    args = parser.parse_args()
    print(f'precision {args.precision}')
    for group in args.groups:
        mp.prec = 440 if args.precision > 53 else 180
        getattr(Checks(args.probe, args.precision, args.line, args.stored), group)()
    for label, ratio in sorted(one.WORST.items()):
        print(f'  {label}: {mp.nstr(ratio, 5)}')


if __name__ == '__main__':
    main()
