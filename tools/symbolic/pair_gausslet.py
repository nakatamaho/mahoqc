#!/usr/bin/env python3
"""Independent numerical verification of the pair factors of G1, part D.

GIN-EQ-004 of docs/formulation/gausslet/mapped-integrals.md; GCM-EQ-109, GIN-EQ-106
and the charges GIN-EQ-108 to GIN-EQ-117 of the derivations. Assumptions: core
sizes, strength, spacing and exponents positive, all real; GIN-AS-002 and
GCM-AS-003. Criteria, tests and mutations: docs/verification/gausslet-integrals.md,
"Part D plan". This is high-precision numerics, not symbolic proof.

Production sums equal steps in u or in the scaled distance, with the sums over
nodes and primitives exchanged. The checker integrates with Gauss-Legendre panels
in x and in the scaled difference of both coordinates, evaluates each function
without the exchange, and differentiates u(x) numerically. Common inputs are the
amplitudes of the line, the definition of the map and the request. Panels that
take long are stored with their uncertainty in modules/gausslet/tests/pair_panels.json;
--panels computes them again. The probe prints numbers and records of production;
every expected value is formed here.
"""
import argparse
import json
import math
import random
import subprocess
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

from mpmath import mp, mpf
from mpmath.libmp.libelefun import exp_fixed

import integrate_gausslet as one
from integrate_gausslet import (GOAL, Function, Map, check, decode, encode, legendre, rounded,
                                within, WORST)

SEED = 20261225
INDICES = (0, 37, 50, 62, 63, 93)  # of the 94 terms for 1e-10, 55 bohr and 4e4
WIDE = (0, 62, 63, 93)
STEPS = ('sharp_step', 'inner_alternation', 'outer_alternation', 'inner_refinement',
         'outer_refinement', 'comparison', 'asymmetry', 'before')
COUNTS = ('uniform', 'local', 'compared', 'unresolved', 'row', 'column')
WORDS = 4+len(one.RECORD)+len(STEPS)+len(COUNTS)
EXPONENTIAL = {53: 1, 113: 3, 256: mpf(1)/2}  # GIN-AS-002, units in the last place
SINE = {53: 1, 113: 3, 256: mpf(1)/2}         # GCM-AS-003
ORDERS = {24: (8, 10, 12), 53: (14, 18, 22), 113: (24, 30, 36), 256: (24, 30, 36)}


# Panels ---------------------------------------------------------------------

class PairPanels:
    """GIN-EQ-004 for the stored functions: Gauss-Legendre panels of half a site in x, and
    inside, for a sharp Gaussian, panels in t = sqrt(zeta)(x'-x)."""

    def __init__(self, words, p, mapping, first, last):
        self.p, self.ceiling, self.k = p, GOAL[p], 28 if p <= 53 else 48
        self.bits = self.ceiling+60
        mp.prec = self.bits+self.k+60
        self.g = Function(words, self.bits)
        self.map, self.first, self.last, self.n = mapping, first, last, last-first+1
        self.breaks, self.grids = {}, {}
        self.nuclei = sorted(mapping.centers)

    def point(self, x, w):
        """w chi_j(x) for all sites j, in fixed point."""
        h = self.map.step(x, self.k)
        low, high = self.map.u(x-h), self.map.u(x+h)
        factor = int(mp.ldexp(w*mp.sqrt((high-low)/(2*h)), self.bits))
        return [factor*v >> self.bits for v in self.g.values(self.map.u(x), self.first, self.last)]

    def reach(self, exponent):
        """Sites on each side beyond which the absolute amplitudes are negligible, with a bound of
        what is left out of P on both levels."""
        ell, cells = float(self.map.spacing), self.g.cells
        top = 1/ell+sum(1/float(self.map.strength*c) for c in self.map.cores)
        whole = 2*math.sqrt(ell)*sum(cells)
        inner = min(whole, math.sqrt(top)*max(cells)*math.sqrt(math.pi/float(exponent)))
        goal, tail = 2.**-(self.ceiling+10)*float(self.natural(exponent)), 0.
        for k in reversed(range(len(cells))):
            more = tail+2*2*math.sqrt(ell)*cells[k]*inner
            if more > goal:
                return k+1, mpf(tail)
            tail = more
        raise AssertionError('range of the panels')

    def natural(self, exponent):
        least = min(self.map.density(self.map.locate(j), 28) for j in (self.first, self.last))
        return min(1/least, 1/mp.sqrt(exponent))

    def grid(self, halo, order):
        if halo not in self.breaks:
            ends = 2*(self.first-halo), 2*(self.last+halo)
            self.breaks[halo] = sorted({self.map.locate(mpf(k)/2)
                                        for k in range(ends[0], ends[1]+1)} | set(self.nuclei))
        breaks = self.breaks[halo]
        if (halo, order) not in self.grids:
            self.grids[halo, order] = [
                (x, self.point(x, (b-a)/2*w)) for a, b in zip(breaks, breaks[1:])
                for t, w in legendre(order) for x in [(a+b)/2+(b-a)/2*t]]
        return self.grids[halo, order]

    def own(self, x, root, order, halo):
        """The inner integral at x from panels around x."""
        reach = mp.sqrt((self.ceiling+22)*mp.log(2))
        ends = self.breaks[halo][0], self.breaks[halo][-1]
        steps = int(mp.ceil(reach/mpf('1.25')))
        breaks = {k*reach/steps for k in range(-steps, steps+1)}
        for b in self.breaks[halo]:
            t = (b-x)*root
            if abs(t) < reach:
                breaks.add(t)
        # A nucleus and the site found on it are almost the same number: one break for both.
        joined = [-reach]
        for b in sorted(breaks):
            if b-joined[-1] > mpf(2)**-20 and reach-b > mpf(2)**-20:
                joined.append(b)
        breaks, total = [*joined, reach], [0]*self.n
        for a, b in zip(breaks, breaks[1:]):
            for t, w in legendre(order):
                t = (a+b)/2+(b-a)/2*t
                y = x+t/root
                if ends[0] < y < ends[1]:
                    for j, v in enumerate(self.point(y, (b-a)/2*w*mp.exp(-t*t))):
                        total[j] += v
        return [mp.ldexp(mpf(v), -self.bits)/root for v in total]

    def matrix(self, exponent, order, start=0, stride=1):
        """The sum over every `stride`-th outer point from `start` on."""
        halo, tail = self.reach(exponent)
        grid, bits, n = self.grid(halo, order), self.bits, self.n
        root = mp.sqrt(exponent)
        limit = int((bits+2)*mp.log(2)) << bits
        scaled = [int(mp.ldexp(root*x, bits)) for x, _ in grid]
        total = [[mpf(0)]*n for _ in range(n)]
        for a, (x, left) in enumerate(grid):
            if a % stride != start:
                continue
            if self.map.rough(x)/math.sqrt(2*float(exponent)) < 0.25:
                inner = self.own(x, root, order, halo)
            else:
                sums = [0]*n
                for b, (_, right) in enumerate(grid):
                    d = scaled[b]-scaled[a]
                    square = d*d >> bits
                    if square < limit:
                        e = exp_fixed(-square, bits)
                        for j in range(n):
                            sums[j] += e*right[j]
                inner = [mpf((v, -2*bits)) for v in sums]
            for i in range(n):
                for k in range(n):
                    total[i][k] += left[i]*inner[k]
        return [[mp.ldexp(v, -bits) for v in row] for row in total], tail


def resolved(found):
    """Matrix and uncertainty from three orders: four times the largest change between them or
    defect of symmetry, and the omitted range."""
    last, tail = found[-1]
    n = len(last)
    change = [max(abs(a-b) for r, s in zip(x, y) for a, b in zip(r, s))
              for (x, _), (y, _) in zip(found, found[1:])]
    defect = max(abs(last[i][k]-last[k][i]) for i in range(n) for k in range(i+1))
    mean = [[(last[i][k]+last[k][i])/2 for i in range(n)] for k in range(n)]
    return mean, 4*max(*change, defect)+tail


# Cases of the plan: map, sites and exponents ----------------------------------

class Case:
    def __init__(self, name, mapping, first, last, more_sites=0):
        self.name, self.map, self.first, self.last = name, mapping, first, last
        self.more_sites = more_sites


def helium(p, first=-2, last=2, name='He 5'):
    return Case(name, Map(p, ['0'], ['0.14'], '0.28', '10'), first, last)


class Pairs(one.Integrals):
    """Pair factors of one precision. The terms of the sum need the line of binary64 too."""

    def __init__(self, probe, p, line, binary64=None, stored=None):
        super().__init__(probe, p, line)
        self.binary64, self.stored = binary64 or line, stored or {}
        self.work = max(p, 53)
        self.eps = mpf(2)**-self.work
        self.uncut = self.sizes = None
        self.seen = {}  # change by the halved step over the estimate, by rule

    def exponents(self):
        """All terms of the sum, always those of binary64, in the type."""
        with mp.workprec(300):
            source = self if self.p == 53 else Pairs(self.probe, 53, self.binary64)
            row, = source.run([['sum', *(encode(rounded(mpf(v), 53)) for v in ('1e-10', 55, '4e4'))]])
            check(row[0] == 'sum' and len(row) == 95, 'terms of the sum')
            return [self.number(decode(v)) for v in row[1:]]

    def lithium(self, first=-4, last=4, more_sites=1):
        """LiH along its axis. With nine sites the halo of the basis needs one site more."""
        third = rounded(self.number('0.28')/3, self.p)
        centers, cores = [mpf(0), self.number('3.015')], [third, self.number('0.28')]
        row, = self.run([['align', 2, *map(encode, centers), 2, *map(encode, cores),
                          *(encode(self.number(v)) for v in ('0.28', 10, 10))]])
        check(row[0] == 'align', ' '.join(row[:20]))
        mapping = Map(self.p, centers, cores, decode(row[1]), '10', decode(row[2]))
        if first is None:
            first, last, more_sites = int(row[3]), int(row[4]), 0
        return Case(f'LiH {last-first+1}', mapping, first, last, more_sites)

    def outer(self):
        """LiH 9 and the exponent that puts the switch at the site -4."""
        case = self.lithium()
        x = case.map.locate(case.first)
        return case, self.number(mpf(25)/2*case.map.density(x, 40)**2)

    def request(self, case, bits=None):
        return self.basis(case.map, case.first, case.last, bits, case.more_sites)

    def stored_cases(self):
        """Key, case and exponents by index of everything that is compared with panels."""
        terms = self.exponents()
        indices = WIDE if self.p > 53 else INDICES
        yield f'He 5, {self.p}', helium(self.p), {str(k): terms[k] for k in indices if
                                                  self.p <= 53 or k != 62}
        if self.p == 53:
            yield 'LiH 9, 53', self.lithium(), {str(k): terms[k] for k in INDICES}
            case, exponent = self.outer()
            yield 'outer, 53', case, {'switch': exponent}


    # Output of the probe ----------------------------------------------------------

    @staticmethod
    def record(words):
        middle = 4+len(one.RECORD)
        result = one.record(words[:middle])
        result.update(zip(STEPS, map(decode, words[middle:])))
        result.update(zip(COUNTS, map(int, words[middle+len(STEPS):])))
        return result

    def factors(self, row):
        """Records and matrices of the command `pairs`."""
        check(row[0] == 'pairs', ' '.join(row[:60]))
        n, exponents, rest = int(row[1]), int(row[2]), row[3:]
        step, result = WORDS+n*n, []
        check(len(rest) == step*exponents, 'arrays of the probe')
        for k in range(exponents):
            part = rest[k*step:(k+1)*step]
            values = [decode(v) for v in part[WORDS:]]
            matrix = [values[j*n:(j+1)*n] for j in range(n)]
            check(all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(i)), 'symmetry')
            result.append((self.record(part[:WORDS]), matrix))
        return result

    def attempt(self, row):
        check(row[0] == 'attempt', ' '.join(row[:60]))
        return int(row[1]), self.record(row[2:2+WORDS]), [decode(v) for v in row[2+WORDS:]]

    def side(self, row, n):
        """Nodes of one part: positions, factors and the errors of the factors by source."""
        check(row[0] == 'side', ' '.join(row[:60]))
        count, outer, values = int(row[1]), int(row[2]), [decode(v) for v in row[3:]]
        x, radius, values = values[:count], values[count:2*count], values[2*count:]
        parts = [[values[(m*n+j)*count:(m*n+j+1)*count] for j in range(n)] for m in range(3)]
        return {'x': x, 'radius': radius, 'count': count, 'outer': outer, 'factor': parts[0],
                'position': parts[1], 'amplitude': parts[2]}

    def view(self, row, n):
        """The window, and for each node the inner values with their estimates."""
        check(row[0] == 'view', ' '.join(row[:60]))
        window, rest, step, nodes = int(row[1]), row[2:], 5+8*n, []
        for start in range(0, len(rest), step):
            node = rest[start:start+step]
            values = [decode(v) for v in node[1:]]
            sites = [dict(zip(('value', 'all', 'position', 'amplitude', 'rounding', 'alternation',
                               'refinement', 'comparison'), values[4+8*j:12+8*j])) for j in range(n)]
            nodes.append({'local': int(node[0]), 'x': values[0], 'hidden': values[1],
                          'inside': values[2], 'window': values[3], 'sites': sites})
        return window, nodes

    @staticmethod
    def ask_view(exponent, nodes, part=0, level=0):
        return ['view', encode(exponent), part, level, len(nodes), *nodes]

    @staticmethod
    def roles(outer_halo=-1, outer_radius=-1, inner_halo=-1, inner_radius=-1):
        return ['roles', outer_halo, encode(mpf(outer_radius)), inner_halo, encode(mpf(inner_radius))]

    def sound(self, label, q):
        """The acceptance of the design from the numbers of the record alone."""
        parts = max(q['alternation']**2, q['refinement'])+max(q['omitted'], q['enlargement']) + \
            q['amplitude']+q['position']+q['rounding']
        tiny = mpf(2)**-20
        check(abs(parts-q['total']) <= tiny*q['total'] and q['total'] < self.ceiling and
              q['alternation']**2 <= one.LIMIT_D and
              max(q['omitted'], q['enlargement']) <= self.ceiling/8 and
              min(q[name] for name in (*one.RECORD, *STEPS)) >= 0, f'{label}: record')
        check(q['alternation'] == max(q['inner_alternation'], q['outer_alternation']) and
              q['refinement'] == max(q['inner_refinement'], q['outer_refinement'], q['comparison']),
              f'{label}: steps in the record')
        # The estimate before the symmetrization is at least the mean, without the conversion.
        check(q['asymmetry'] <= min(self.ceiling, 2*q['before']), f'{label}: asymmetry')
        check(q['uniform']+q['local'] == q['nodes'], f'{label}: nodes by rule')
        within('asymmetry', q['asymmetry'], self.ceiling)
        within('estimate', q['total'], self.ceiling)

    def counted(self, label, q, basis, case):
        """Nodes, steps, halo and window of one record from the request and the basis."""
        parts = 2 if q['halved'] else 1
        n = case.last-case.first+1
        check(q['halo'] == basis['halo'] and
              q['nodes'] == parts*basis['steps']*(n-1+2*basis['halo'])+1, f'{label}: outer nodes')
        check(abs(q['step']*parts*basis['steps']-1) < mpf(2)**-50 and
              abs(q['sharp_step']*parts/basis['sharp']-1) < mpf(2)**-50, f'{label}: steps')
        check((q['window'] > 0) == (q['local']+q['compared'] > 0), f'{label}: window')

    def on_basis(self, case, commands, bits=None, line=None):
        """Runs commands on one basis; returns its numbers and the rows."""
        done = self.execute([self.request(case, bits), *commands], line)
        check(done.returncode == 0, f'probe status {done.returncode}: {done.stderr[:200]}')
        head, *rows = [r.split() for r in done.stdout.splitlines()]
        check(head[0] == 'basis' and len(rows) == len(commands), ' '.join(head[:40]))
        return {'size': int(head[1]), 'steps': int(head[2]), 'halo': int(head[3]),
                'sharp': decode(head[4])}, rows

    @staticmethod
    def ask(exponents):
        return ['pairs', len(exponents), *map(encode, exponents)]

    # Values ------------------------------------------------------------------------

    def panels(self, indices=None):
        """GIN-EQ-004 against the stored panels, all elements."""
        for key, case, exponents in self.stored_cases():
            if not key.startswith('outer'):
                self.against(key, case, {k: v for k, v in exponents.items()
                                         if not indices or k in indices})

    def against(self, key, case, exponents):
        if not exponents:
            return
        stored = self.stored[key]
        check(stored['request'] == described(case), f'{key}: another request than the stored one')
        n, natural = case.last-case.first+1, 1/min(
            case.map.density(case.map.locate(j), 28) for j in (case.first, case.last))
        basis, (row,) = self.on_basis(case, [self.ask(list(exponents.values()))])
        for (name, exponent), (q, matrix) in zip(exponents.items(), self.factors(row), strict=True):
            panel = stored['panels'][name]
            check(panel['exponent'] == encode(exponent), f'{key}: another exponent')
            label = f'{key}, {name}'
            self.counted(label, q, basis, case)
            values = [lengthen(v) for v in panel['values']]
            check(len(values) == n*(n+1)//2, f'{key}: stored elements')
            self.compare('P', one.triangle(matrix), q, values, lengthen(panel['uncertainty']),
                         min(natural, 1/mp.sqrt(exponent)))
            check(q['halved'] == (self.p > 53 and name in ('62', '63')), f'{label}: retry')
            print(f'  {label}: total {mp.nstr(q["total"]/self.ceiling, 3)} of the goal, nodes by '
                  f'rule U {q["uniform"]}, V {q["local"]}, both {q["compared"]}, asymmetry '
                  f'{mp.nstr(q["asymmetry"], 3)}', flush=True)

    def retried(self):
        """In the wide types an exponent with both rules, which needs half of all steps."""
        case, exponent = helium(self.p), self.exponents()[62]
        basis, (row,) = self.on_basis(case, [self.ask([exponent])])
        (q, _), = self.factors(row)
        self.counted('62', q, basis, case)
        self.sound('62', q)
        check(q['halved'] == 1 and q['uniform'] and q['local'] and q['compared'], '62: retry')

    # Helpers of the checker ----------------------------------------------------------

    def density(self, mapping, x):
        """du/dx by a difference, wrong by far less than a rounding of the type."""
        return mapping.density(x, self.work//2+20)

    def estimate(self, mapping, x):
        """GCM-EQ-109 without a target."""
        n, l = len(mapping.centers), SINE[self.work]
        arcs = sum(abs(mp.asinh((x-a)/c))/mapping.strength for a, c in
                   zip(mapping.centers, mapping.cores))
        return self.eps*(1+mpf(2)**-10)*(1+n*(2*l+2)+(n+4+2*l)*arcs+3*abs(x/mapping.spacing) +
                                         abs(mapping.offset))

    def functions(self, u, first, last):
        g = self.function
        return [mp.ldexp(mpf(v), -g.bits) for v in g.values(u, first, last)]

    @property
    def function(self):
        if self.uncut is None:
            self.uncut = Function(self.text.split(), max(2*self.goal, self.work)+100)
        return self.uncut

    def rule_v(self, case, x, exponent, basis, window, spread=None, first=0):
        """The finite sum of rule V at x, each function without exchange and cuts. With `spread`
        the sum of the largest changes if each u moves by at most spread(point)."""
        h, root, total = basis['sharp'], mp.sqrt(exponent), [mpf(0)]*basis['size']
        for n in range(-window, window+1):
            if abs(n) < first:
                continue
            y = x+n*h/root
            weight = h/root*mp.exp(-(n*h)**2)*mp.sqrt(self.density(case.map, y))
            u = case.map.u(y)
            g = self.functions(u, case.first, case.last)
            if spread:
                sides = [self.functions(u+s*spread(y), case.first, case.last) for s in (-1, 1)]
                g = [max(abs(a-b) for a in pair) for b, *pair in zip(g, *sides)]
            total = [t+weight*v for t, v in zip(total, g)]
        return total

    def blocks(self, terms):
        """The relative rounding of GIN-EQ-115 with blocks of 128."""
        x = (min(terms, 128)-(-terms//128))*self.eps
        return x/(1-x)

    @property
    def absolute(self):
        """The function with the magnitudes of all amplitudes."""
        if self.sizes is None:
            self.sizes = Function(self.text.split(), self.function.bits)
            self.sizes.taps = [abs(t) for t in self.sizes.taps]
        return self.sizes

    def parts_v(self, case, x, exponent, basis, window):
        """Even and odd nodes of rule V, each as a complete rule: the values, the same with the
        magnitudes of the amplitudes, and the weights."""
        h, root, n = basis['sharp'], mp.sqrt(exponent), basis['size']
        parts = [[[mpf(0)]*n, [mpf(0)]*n, mpf(0)] for _ in range(2)]
        for m in range(-window, window+1):
            y, part = x+m*h/root, parts[m % 2]
            weight = 2*h/root*mp.exp(-(m*h)**2)*mp.sqrt(self.density(case.map, y))
            u = case.map.u(y)
            for total, g in zip(part, (self.function, self.absolute)):
                for k, v in enumerate(g.values(u, case.first, case.last)):
                    total[k] += weight*mp.ldexp(mpf(v), -g.bits)
            part[2] += weight
        return parts

    @staticmethod
    def fraction(y):
        sign, man, exponent, _ = mpf(y)._mpf_
        return Fraction(-int(man) if sign else int(man))*Fraction(2)**exponent

    # The nearest integer, the primitives, the cells ------------------------------------

    def nearest(self):
        """Injected numbers: y = m + f exactly with |f| <= 1/2, and the cell of the exact quotient."""
        source, p = random.Random(SEED), self.work
        half = mpf(1)/2
        numbers = [half-mpf(2)**(-p-1), half, half+mpf(2)**-p, 1-mpf(2)**-p, mpf(2)**-60, mpf(0),
                   mpf(3)/2, 12345+half, mpf(2)**39+half, mpf(3)-mpf(2)**(2-p)]
        numbers += [rounded(mpf(source.uniform(0, 200)), p) for _ in range(200)]
        numbers += [mpf(k)/16 for k in range(50)]
        numbers += [-y for y in numbers]
        for stride in (3, 9):
            row, = self.run([['nearest', stride, len(numbers), *map(encode, numbers)]])
            for y, integer, cell, rest in zip(numbers, row[1::3], row[2::3], row[3::3], strict=True):
                integer, cell, rest = int(integer), int(cell), decode(rest)
                check(integer+rest == y and abs(rest) <= half, f'nearest integer of {y}')
                exact = self.fraction(y)
                check(cell == math.floor(exact*16/stride), f'cell of {y}/{stride}')
        row, = self.run([['nearest', 3, 1, encode(numbers[0])]])
        check(int(row[1]) == 0 and decode(row[3]) == numbers[0], 'largest number below one half')

    def gaussians(self):
        """GIN-EQ-114: the true change over the interval, and the count of the function."""
        cases = [(mpf(y), mpf(2)**-k) for y in (0, 0.5, 1, 3, 6) for k in (0, 3, 10, 20, 40)]
        cases += [(mpf(1)/4, mpf(1)), (mpf(3), mpf(4)), (mpf(20), mpf(17)), (mpf(0), mpf(3))]
        row, = self.run([['gaussian', 2*len(cases), *(encode(v) for c in cases for v in c)]])
        values, reached = [decode(v) for v in row[1:]], {}
        units = 1+2*mpf(EXPONENTIAL[self.work])
        for (y, d), moved, count, skipped in zip(cases, values[::3], values[1::3], values[2::3]):
            value, near = mp.exp(-y*y), mp.exp(-max(y-d, 0)**2)
            change = max(near-value, value-mp.exp(-(y+d)**2))
            slack = 1+mpf(2)**-40
            check(moved*slack >= change, f'displaced Gaussian at {y}, {d}')
            check(skipped*slack >= near, f'skipped Gaussian at {y}, {d}')
            check(abs(count/((y*y+units)*self.eps*value)-1) < mpf(2)**-40, 'count of the Gaussian')
            kind = 'y = 0' if y == 0 else 'beyond' if d > y else 'slope'
            reached[kind] = max(reached.get(kind, 0), change/moved)
        check(all(v >= 0.1 for v in reached.values()) and len(reached) == 3, f'charges {reached}')

    def given(self, taps, storage, width, stages, preparation, bits):
        """The command for injected amplitudes and the checker's own numbers for them."""
        half, rho, stride = len(taps)//2, mpf(width[0])/width[1], 3**stages
        words = ['primitives', bits, 1, *width, stages, len(taps), *map(encode, taps),
                 len(storage), *map(encode, storage), encode(preparation)]
        a, s = 1/(2*rho**2), rho/stride
        height = (mp.pi*s**2)**mpf('-0.25')
        size = [abs(c)+r for c, r in zip(taps, storage)]
        share = mpf(2)**-(bits+17)
        near = next(k for k in range(1000) if mp.exp(-a*(k+mpf(1)/2)**2) <= share)
        reach = next(m for m in range(half, -1, -1) if m == 0 or
                     sum(size[:half-m+1])+sum(size[half+m:]) > share)
        beta = mp.exp(-a*(near+mpf(1)/2)**2)
        left, right = sum(size[:half-reach]), sum(size[half+reach+1:])
        dropped = height*(left+right+min(beta*sum(size), 2*beta*max(size)/-mp.expm1(-2*a*(near+1))))
        # The rounding of the width as a quotient enters the rate twice.
        error = 2*abs(rounded(rho, self.work)-rho)/(self.eps*rho)
        e, units = mpf(EXPONENTIAL[self.work]), mpf(0)
        for i in range(-near, near+1):
            k = abs(i)
            units += ((4+error)*a*(k+mpf(1)/2)**2+(2*e+2)*k+4*e+2)*mp.exp(-a*max(k-mpf(1)/2, 0)**2)
        own = {'stride': stride, 'reach': reach, 'near': near, 'beta': beta, 'left': left,
               'right': right, 'dropped': dropped, 'computed': self.eps*height*max(size)*units,
               'prepared': [height*(preparation+sum(storage)+k*self.eps*sum(size)) for k in (1, 10)],
               'curvature': height/s**2*sum(size), 'rho': rho, 's': s, 'height': height,
               'size': size, 'taps': taps, 'half': half,
               'area': mp.sqrt(2*mp.pi)*s*height*sum(size)}
        return words, own

    @staticmethod
    def primitives(row):
        check(row[0] == 'primitives', ' '.join(row[:40]))
        found = dict(zip(('stride', 'reach', 'near'), map(int, row[1:4])))
        found.update(zip(('beta', 'left', 'right', 'dropped', 'prepared', 'computed', 'largest',
                          'curvature', 'area'), map(decode, row[4:13])))
        found['end'] = int(row[13])
        return found

    @staticmethod
    def direct(own, y):
        """GIN-EQ-107 at y = stride u without cuts, and its first two derivatives in u."""
        total = [mpf(0)]*3
        for m, c in enumerate(own['taps'], -own['half']):
            z = (y-m)/own['rho']
            g = c*mp.exp(-z*z/2)
            for r, factor in enumerate((1, -z, z*z-1)):
                total[r] += factor*g
        return [own['height']*t/own['s']**r for r, t in enumerate(total)]

    def cuts(self):
        """Forced cuts of unsymmetric amplitudes: every number of GIN-EQ-110, and the change."""
        source = random.Random(SEED)
        taps = [rounded(mpf(source.uniform(0.5, 1))*(-1)**m *
                        mp.exp(-abs(m)*(mpf('0.4') if m < 0 else mpf('0.7'))), self.work)
                for m in range(-45, 46)]
        storage = [abs(t)*mpf(2)**-(self.work+3) for t in taps]
        for bits, stages, width in ((4, 1, (1, 1)), (5, 2, (3, 2)), (4, 2, (5, 7))):
            words, own = self.given(taps, storage, width, stages, mpf(2)**-(self.work+5), bits)
            points = [mpf(k)/2+s*mpf(2)**-20 for k in range(-90, 91) for s in (0, 1)]
            first, row = self.run([words, ['function', len(points), *map(encode, points)]])
            found = self.primitives(first)
            for name in ('stride', 'reach', 'near'):
                check(found[name] == own[name], f'forced cut, {name}: {found[name]} {own[name]}')
            for name in ('beta', 'left', 'right', 'dropped', 'computed', 'curvature', 'area'):
                check(abs(found[name]/own[name]-1) < mpf(2)**-25, f'forced cut, {name}: '
                      f'{mp.nstr(found[name], 8)} {mp.nstr(own[name], 8)}')
            low, high = own['prepared']
            check(low <= found['prepared'] <= high, f'forced cut, prepared '
                  f'{mp.nstr((found["prepared"]-low)/(high-low), 5)}')
            errors = [abs(decode(v)-self.direct(own, y)[0]) for v, y in zip(row[1:], points)]
            rest = found['computed']+found['prepared']
            within('dropped terms', max(errors), found['dropped']+rest)
            check(mpf(10)**-8 < max(errors) < mpf(10)**-4 and
                  max(errors) >= found['dropped']/1000, f'visible cut {mp.nstr(max(errors), 5)}')

    def phases(self):
        """The stored line at the goal: each phase of the nearest primitive, and the tail."""
        words = self.text.split()
        g = Function(words, max(2*self.goal, self.work)+100)
        half = mpf(1)/2
        points = [k+f for k in (0, 1, 4, 30) for f in
                  (mpf(0), half, -half, half-mpf(2)**-(self.work-10), -half+mpf(2)**-(self.work-10))]
        points += [rounded(mpf(g.half)+v, self.work) for v in (-3, 2, 30)]
        first, row = self.run([['primitives', self.goal, 0, encode(mpf(0))],
                               ['function', len(points), *map(encode, points)]])
        found = self.primitives(first)
        for y, value in zip(points, row[1:], strict=True):
            exact = mp.ldexp(mpf(g.values(y/g.stride, 0, 0)[0]), -g.bits)
            error = abs(decode(value)-exact)
            within('one point, exchanged against uncut', error,
                   min(found['dropped']+found['computed']+found['prepared'],
                       mpf(2)**-(self.goal+4)))

    def cells(self):
        """GIN-EQ-113: above the function everywhere, and equal to the checker's own formula."""
        source = random.Random(SEED)
        # One primitive whose slope is largest in the middle between two samples: s = 85/256.
        one_primitive = [mpf(0), mpf(1), mpf(0)], [mpf(0)]*3, (255, 256), 1
        many = [rounded(mpf(source.uniform(-1, 1))*mp.exp(-abs(m)/mpf(2)), self.work)
                for m in range(-12, 13)]
        for taps, storage, width, stages in (one_primitive, (many, [mpf(0)]*25, (1, 1), 1)):
            words, own = self.given(taps, storage, width, stages, mpf(0), self.goal)
            end = self.primitives(self.run([words])[0])['end']
            cells = list(range(-16*end-3, 16*end+3))
            found, row = self.run([words, ['cells', len(cells), *cells]])
            found = self.primitives(found)
            bounds = dict(zip(cells, zip(map(decode, row[1::2]), map(decode, row[2::2]))))
            stride, tiny = own['stride'], 1+mpf(2)**-45
            points = [own['s'], -own['s']]+[mpf(k)/16 for k in range(-16*end, 16*end+1)]
            points += [mpf(source.uniform(-end-1, end+1)) for _ in range(1000)]
            for u in points:
                value, slope, bend = map(abs, self.direct(own, u*stride))
                cell = int(mp.floor(16*u))
                for c in (cell, cell-1) if 16*u == cell else (cell,):
                    size, rise = bounds.get(c, bounds[cells[0] if c < 0 else cells[-1]])
                    check(value <= size*tiny and slope <= rise*tiny and
                          bend <= found['curvature']*tiny, f'cell bounds at {mp.nstr(u, 8)}')
            samples = [self.direct(own, mpf(-16*end)/16*stride)]
            for c in range(-16*end, 16*end):  # every cell
                samples = [samples[-1]]+[self.direct(own, (mpf(c)/16+mpf(k)/128)*stride)
                                         for k in range(1, 9)]
                bend = mpf(0)
                for m, w in enumerate(own['size'], -own['half']):
                    z = max(mpf(c)/16-mpf(m)/stride, mpf(m)/stride-mpf(c+1)/16, 0)/own['s']
                    bend += w*(1 if z*z < 3 else (z*z-1)*mp.exp(-z*z/2))
                bend *= own['height']/own['s']**2
                rise = max(abs(v[1]) for v in samples)+bend/256
                size = max(abs(v[0]) for v in samples)+rise/256
                check(abs(bounds[c][1]-rise) < 1e-9*own['curvature'] and
                      abs(bounds[c][0]-size) < 1e-9*own['curvature'], f'form of the cell {c}')
            check(abs(found['largest']-max(b[0] for b in bounds.values())) <= 0, 'largest value')

    def weights_beyond(self):
        """The full weights beyond a halo, GIN-TR-009, above the nodes themselves."""
        bits = self.goal
        first, row = self.run([['primitives', bits, 0, encode(mpf(0))], ['beyond', 1, 24]])
        g = Function(self.text.split(), max(2*self.goal, self.work)+100)
        sums, total = {}, mpf(0)
        for k in range(12*(g.half//g.stride+12), 11, -1):
            if k % 12 == 0:
                sums[k//12] = total  # the node at the halo itself is retained
            for side in (-1, 1):
                total += abs(mp.ldexp(mpf(g.values(side*mpf(k)/12, 0, 0)[0]), -g.bits))/12
        for halo, bound in enumerate(map(decode, row[1:]), 1):
            within('weights beyond the halo', sums[halo], bound)
            if halo % 8 == 1:
                check(abs(bound/self.weight_form(g, halo)-1) < mpf(2)**-30,
                      f'weights beyond {halo} sites, form')

    def injected(self):
        """Constructed inner values: one wrong rule, a cancellation in C^T S, one retry."""
        rows = self.run([
            # Two sites, three nodes; at the second node the other rule differs at one site.
            ['steps', 2, 3, *map(encode, map(mpf, (
                1, 2, 3, 4, 5, 6,  1, 2, 3, 4, 5, 8,  1, 2, 3, 4, 5, 7,  1, 2, 3, 4, 1, 7,
                1, 9, 3, 4.5, 5, 7))), 0, 1, 1],
            ['rounding', 2, 1, 1, encode(mpf(1)), encode(mpf(1)), encode(mpf(1)), encode(mpf(-1)), 9]])
        values = [decode(v) for v in rows[0][1:]]
        check(values == [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0.5, 0, 0],
              f'steps of injected values: {values}')
        size = decode(rows[1][1])
        # S as one block of nine nodes, C^T S with two rows; the value itself is zero.
        check(abs(size/(2*(10+3)*self.eps)-1) < mpf(2)**-40, 'rounding with a cancellation inside')

    def retry(self):
        goal, step = encode(mpf(2)**-40), mpf(2)**-19
        rows = self.run([['retry', 2, encode(mpf(a)*step), encode(mpf(b)*step), goal]
                         for a, b in ((1, mpf(1)/4), (mpf(1)/4, 1), (1, 1))])
        check(rows[0] == ['retry', '1'] and rows[1] == ['retry', '0'], 'one retry')
        check(' '.join(rows[2]).startswith('error numerical_failure Goal missed for injected'),
              'second miss')

    def decisions(self):
        """Decisions of production with numbers on both sides of their limits. An upper value
        contains the factor 1+2^-30: a number closer to its limit than that must not pass."""
        near, far, one, quarter = 1-mpf(2)**-32, 1-mpf(2)**-26, mpf(1), mpf(1)/4
        # The exact smallest M, and that of production: one more where the sum is too close.
        limit, least = mpf(2)**-57, mpf(2)**-112
        for tap, exact, reach in ((limit, 1, 1), (limit*near, 0, 1), (limit*far, 0, 0)):
            words, own = self.given([tap, one, least], [mpf(0)]*3, (1, 1), 1, mpf(0), 40)
            row, = self.run([words])
            check(own['reach'] == exact and self.primitives(row)['reach'] == reach,
                  f'dropped amplitudes next to the limit, M = {reach}')
        cases = [('interval', (quarter*far, one), 1), ('interval', (quarter*near, one), 0),
                 ('interval', (one/8, 8*far), 1), ('interval', (one/8, 8*near), 0),
                 ('window', (one, far, one), 1), ('window', (one, near, one), 0),
                 ('allowance', (mpf(2)**-740/far,), 1), ('allowance', (mpf(2)**-740/near,), 0),
                 ('losses', (mpf(2)**156*far, mpf(20)), 1), ('losses', (mpf(2)**156*near, mpf(20)), 0)]
        rows = self.run([['decisions', name, *(encode(rounded(v, 53)) for v in (*x, 0, 0)[:3])]
                         for name, x, _ in cases])
        for (name, x, expected), row in zip(cases, rows, strict=True):
            check(row == ['decisions', name, str(expected)],
                  f'decision {name} next to its limit: {" ".join(row)}')
        rows = self.run([['decisions', 'terms', 2**20-1], ['decisions', 'terms', 2**20]])
        check([row[2] for row in rows] == ['1', '0'], 'decision on the number of terms')
        rows = self.run([['decisions', 'position', encode(q/2), '0p0', '0p0'] for q in (far, near)])
        q = far/2
        check(rows[0][0] == 'decisions' and
              abs(decode(rows[0][2])/(1/mp.sqrt(1-q)-1)-1) < mpf(2)**-45, 'position below the limit')
        check(' '.join(rows[1]).startswith('error numerical_failure Position too uncertain'),
              'position next to the limit')

    def distances(self):
        """Distances less a displacement: never above the exact ones, whatever was rounded."""
        # Both numbers are rounded to binary64, y up and the displacement down.
        y, d = mpf(2)**25+mpf(2)**-28+mpf(2)**-40, mpf(2)**25-3+mpf(2)**-29-mpf(2)**-40
        up, down = rounded(y, 53), rounded(d, 53)
        check(up > y and down < d and mp.exp(-(up-down)**2)*(1+mpf(2)**-30) < mp.exp(-(y-d)**2),
              'case of a lost distance')
        row, = self.run([['gaussian', 2, encode(up), encode(down)]])
        moved, _, skipped = map(decode, row[1:])
        for name, charge in (('displaced', moved), ('skipped', skipped)):
            check(mp.exp(-(y-d)**2) <= charge <= 1, f'{name} Gaussian at a far distance')
        # The nearer end has the smaller radius, the farther one the smaller distance left.
        half, tiny = mpf(1)/2, mpf(2)**-40
        cases = [((1, 3, 3+half, tiny, 2), 1+half), ((2, 3+half, 3, 2, tiny), 3),
                 ((1, 3, 3+half, 2, tiny), 1), ((1, -1, 5, tiny, tiny), 0), ((1, 5, 0, tiny, tiny), 0),
                 ((1, 1, 9, 2, tiny), 0)]
        rows = self.run([['decisions', 'ends', *(encode(mpf(v)) for v in x)] for x, _ in cases])
        for (x, exact), row in zip(cases, rows, strict=True):
            found = decode(row[2])
            check(exact*(1-mpf(2)**-40) <= found <= exact, f'distance from both ends {x}: '
                  f'{mp.nstr(found, 10)}, expected {mp.nstr(mpf(exact), 10)}')

    def ended(self, command):
        """The output of one command within a time limit: a search must end for every input."""
        try:
            done = subprocess.run([self.probe, str(self.p)], input=self.text+'\n'+' '.join(
                map(str, command))+'\n', text=True, capture_output=True, timeout=60)
        except subprocess.TimeoutExpired:
            raise AssertionError(f'search without end: {" ".join(map(str, command))[:80]}') from None
        check(done.returncode == 0, f'probe status {done.returncode}: {done.stderr[:200]}')
        return done.stdout.strip()

    def searches(self):
        """Limits of the searches for K and for the window. a (K+1/2)^2 >= (bits+17) ln 2 and
        a (K+1)^2 <= 600 exclude each other from 849 bits on."""
        for width, bits, message in (
                (1, 792, None), (1, 793, 'Primitives too narrow'), (16, 793, None),
                (16, 848, 'Primitives too narrow'), (16, 849, 'Goal too small for pair factors'),
                (1, 993, 'Goal too small for pair factors'),
                (16, 4095, 'Goal too small for pair factors')):
            rate, order = mpf(1)/(2*width**2), 0
            if (bits+17)*mp.log(2) <= 600:
                while rate*(order+mpf(1)/2)**2 < (bits+17)*mp.log(2):
                    order += 1
                own = None if rate*(order+1)**2 <= 600 else 'Primitives too narrow'
            else:
                own = 'Goal too small for pair factors'
            check(own == message, f'limit of the checker at {width}, {bits}')
            text = self.ended(['primitives', bits, 1, width, 1, 1, 1, '1p0', 1, '0p0', '0p0'])
            if message:
                check(text.startswith(f'error unsupported {message}'), f'{bits} bits: {text[:80]}')
            else:
                check(text.split()[:4] == ['primitives', '3', '0', str(order)], f'{bits} bits')
        step = rounded(mpf('0.35'), 53)
        for power, accept in ((51, True), (800, True), (1000, False)):
            text = self.ended(['decisions', 'search', encode(step), '1p0', f'1p-{power}'])
            if accept:
                own = next(n for n in range(3, 100) if
                           mp.exp(-(n*step)**2)/(n*step) <= mpf(2)**-power)
                check(text == f'decisions search {own}', f'window for 2^-{power}: {text}')
            else:
                check(text.startswith('error unsupported Goal too small for the window'),
                      f'window for 2^-{power}: {text[:80]}')

    def formulas(self):
        self.nearest()
        self.gaussians()
        self.cuts()
        self.phases()
        self.cells()
        self.weights_beyond()
        self.injected()
        self.retry()
        self.decisions()
        self.distances()
        self.searches()

    # Exchanged sums --------------------------------------------------------------------

    def exchange(self, sites=(-4, 4), indices=(50, 93), count=60):
        """GIN-EQ-108: the same nodes and weights with uncut functions; the rounding of
        rule V by its form. u is exact here, so its evaluation is part of the difference and
        must fit into the charges of the functions and the sums as well."""
        case, cancelled, checked = helium(self.p, *sites), mpf(1), []
        found, = self.run([['primitives', self.goal, 0, encode(mpf(0))]])
        found = self.primitives(found)
        rows = found['stride']*(case.last-case.first)+2*found['reach']+1
        for index in indices:
            exponent = self.exponents()[index]
            basis, (_, first) = self.on_basis(case, [self.roles(outer_radius=0),
                                                     self.ask_view(exponent, [])])
            outer = basis['steps']*(case.last-case.first+2*basis['halo']+8)//2+1
            nodes = sorted(random.Random(SEED).sample(range(outer), outer))
            _, (_, row) = self.on_basis(case, [self.roles(outer_radius=0),
                                               self.ask_view(exponent, nodes)])
            window, view = self.view(row, basis['size'])
            local = [v for v in view if v['local']]
            local = random.Random(SEED).sample(local, min(count, len(local)))
            size = max(abs(s['value']) for v in view for s in v['sites'])
            check(len(local) >= count, 'nodes of rule V')
            for node in local:
                parts = self.parts_v(case, node['x'], exponent, basis, window)
                values = [sum(v)/2 for v in zip(*(part[0] for part in parts))]
                for value, site in zip(values, node['sites'], strict=True):
                    error = abs(site['value']-value)
                    within('exchanged against uncut sum / charges', error,
                           site['amplitude']+site['rounding'])
                    within('exchanged against uncut sum / scale', error,
                           mpf(2)**-(self.goal+4)*size)
                checked.append((window, node, parts, values))
        for window, node, parts, values in checked:
            # |C|^T |S|: S has no negative term. Two stages of roundings, then one mean.
            first = (2*2*(window+4)+2)*self.eps
            first, second = first/(1-first), self.blocks(rows)
            relative = first+second*(1+first)
            lost = sum(relative*part[2]*found['dropped'] for part in parts)/2
            for k, site in enumerate(node['sites']):
                own = sum(relative*part[1][k]+self.eps*abs(part[0][k]) for part in parts)/2
                check(abs(site['rounding']-own) <= lost+mpf(2)**-20*own,
                      f'rounding of rule V, {mp.nstr(site["rounding"]/own, 8)} of its form')
                if max(map(abs, values)) > size/100:  # a node among the sites, a site far from it
                    cancelled = min(cancelled, abs(values[k])*2/sum(part[1][k] for part in parts))
        check(cancelled < mpf(1)/100, f'cancellation inside C^T S {mp.nstr(cancelled, 5)}')
        print(f'  smallest value over its absolute terms, among the sites: {mp.nstr(cancelled, 3)}')

    # Displacements: each charge of a position on its own ----------------------------------

    def displaced_factors(self, case, x, reach):
        """Largest relative change of a factor 1/sqrt(density) if the position moves both ways."""
        k = self.density(case.map, x)
        return max(abs(mp.sqrt(k/self.density(case.map, x+s*reach))-1) for s in (-1, 1))

    def displacements(self):
        case = helium(self.p, -1, 1)
        n = 3
        top = self.density(case.map, mpf(0))
        reach = rounded(mpf('0.45')/(case.map.strength*top), 20)
        flat = mpf(2)**-60  # here the Gaussian does not notice any of the moves
        gauss = lambda y: mp.exp(-y*y)
        # The factors of both sums at every node, the largest density at the nucleus included.
        for role in (0, 1):
            radii = {'outer_radius': reach} if role == 0 else {'inner_radius': reach}
            _, (_, row) = self.on_basis(case, [self.roles(**radii), ['side', role, 0]])
            side = self.side(row, n)
            middle = min(range(side['count']), key=lambda p: abs(side['x'][p]))
            for p, x in enumerate(side['x']):
                change = self.displaced_factors(case, x, reach)
                for j in range(n):
                    charge = side['position'][j][p]
                    check(abs(side['factor'][j][p])*change <= charge, 'displaced factor')
                    if p == middle and side['factor'][j][p]:
                        ratio = abs(side['factor'][j][p])*change/charge
                        check(ratio >= 0.1, f'displaced factor at the largest density {ratio}')

        def sides(role, *before):
            _, rows = self.on_basis(case, [*before, ['side', role, 0], ['side', role, 1]])
            return [self.side(r, n) for r in rows[-2:]]
        zero = self.roles(outer_radius=0, inner_radius=0)
        inner, outer = sides(1, zero), sides(0, zero)

        def inside(side):
            return range(side['outer'], side['count']-side['outer'])
        moves = {id(s): [self.displaced_factors(case, x, reach) for x in s['x']]
                 for s in (*inner, *outer)}

        def reached(label, change, charge, least=mpf(1)/10):
            within(f'displacement, {label}', change, charge)
            check(change >= least*charge, f'{label}: charge {mp.nstr(charge/change, 4)} times')
        # An inner node of rule U: its factor. Every node moves to its worse side.
        middle = outer[0]['count']//2
        picks = [middle-30, middle, middle+7]
        _, (_, row) = self.on_basis(case, [self.roles(outer_radius=0, inner_radius=reach),
                                           self.ask_view(flat, picks)])
        slope = [sum(abs(s['factor'][k][q])*moves[id(s)][q] for s in inner for q in inside(s))/2
                 for k in range(n)]
        for node in self.view(row, n)[1]:
            for k, site in enumerate(node['sites']):
                reached('factor of an inner node', slope[k], site['position'])
        # The same charge and that of the outer factor, carried to one element of P.
        area = [sum(s['factor'][k][q] for s in inner for q in inside(s))/2 for k in range(n)]
        size = [sum(abs(s['factor'][k][q]) for s in outer for q in inside(s))/2 for k in range(n)]
        for label, radii, left, right in (
                ('inner factor in P', {'outer_radius': 0, 'inner_radius': reach}, size, slope),
                ('outer factor in P', {'outer_radius': reach, 'inner_radius': 0}, slope, area)):
            _, (_, row) = self.on_basis(case, [self.roles(**radii),
                                               ['attempt', encode(flat), 0, 0]])
            _, q, _ = self.attempt(row)
            i, k = q['row'], q['column']
            change = (left[i]*abs(right[k])+left[k]*abs(right[i]))/2
            reached(label, change, q['position']*q['scale'])
        # The Gaussian of rule U, for an inner and for an outer node.
        exponent, small = self.exponents()[37], mpf(2)**-24
        for label, radii in (('inner node in the Gaussian', {'outer_radius': 0, 'inner_radius': small}),
                             ('outer node in the Gaussian', {'outer_radius': small, 'inner_radius': 0})):
            target = case if 'outer node' in label else Case('uniform', Map(self.p, [], [], '1', '1'),
                                                             -1, 1)
            zeta = exponent if target is case else mpf(1)/2
            _, (_, a, b, c) = self.on_basis(target, [zero, ['side', 1, 0], ['side', 1, 1],
                                                     ['side', 0, 0]])
            parts, first = [self.side(r, n) for r in (a, b)], self.side(c, n)
            picks = [first['count']//2+k for k in (-17, 0, 9)]
            _, (_, row) = self.on_basis(target, [self.roles(**radii), self.ask_view(zeta, picks)])
            root, best = mp.sqrt(zeta), mpf(0)
            for node in self.view(row, n)[1]:
                check(not node['local'], 'rule U for the displaced Gaussian')
                for k, site in enumerate(node['sites']):
                    change = [mpf(0)]*2
                    for s in parts:
                        for q in inside(s):
                            y = root*(s['x'][q]-node['x'])
                            if abs(y) < 9:
                                both = [gauss(y+t*root*small)-gauss(y) for t in (-1, 1)]
                                if target is case:  # one move for all terms
                                    for t in (0, 1):
                                        change[t] += s['factor'][k][q]*both[t]/2
                                else:
                                    change[0] += abs(s['factor'][k][q])*max(map(abs, both))/2
                    change = max(map(abs, change))
                    within(f'displacement, {label}', change, site['position'])
                    best = max(best, change/site['position'])
            check(best >= 0.1, f'{label}: {best}')
        # The outer node in rule V: all shifted points move with it.
        exponent = self.exponents()[93]
        move = rounded(mpf('0.02')/top, 20)
        picks = [outer[0]['count']//2+k for k in (-6, 0, 3)]
        basis, (_, row) = self.on_basis(case, [self.roles(outer_radius=move, inner_radius=0),
                                               self.ask_view(exponent, picks)])
        window, nodes = self.view(row, n)
        best = mpf(0)
        for node in nodes:
            check(node['local'] == 1, 'rule V for the displaced node')
            base, *both = (self.rule_v(case, node['x']+s*move, exponent, basis, window)
                           for s in (0, -1, 1))
            for k, site in enumerate(node['sites']):
                change = max(abs(v[k]-base[k]) for v in both)
                within('displacement, outer node in rule V', change, site['position'])
                best = max(best, change/site['position'])
        check(best >= 0.1, f'outer node in rule V: {best}')
        self.points()

    def points(self):
        """The errors of u and of the shift at the points of rule V, without any radius."""
        far = Case('offset', Map(self.p, ['0'], ['0.14'], '0.28', '10', '1024'), -1, 1)
        moved = Case('moved', Map(self.p, ['1000'], ['0.14'], '0.28', '10', site='1000'), -1, 1)
        for label, case, exponent, spread in (
                ('evaluation of u', far, mpf(1), lambda y: self.estimate(far.map, y)),
                ('shifted point', moved, mpf(2)**40, lambda y: self.eps*abs(y) *
                 self.density(moved.map, y))):
            bits = 32 if self.p == 53 else None  # these positions do not allow the full goal
            basis, (_, row) = self.on_basis(case, [self.roles(outer_radius=0, inner_radius=0),
                                                   ['side', 0, 0]], bits)
            middle = self.side(row, 3)['count']//2
            basis, (_, row) = self.on_basis(
                case, [self.roles(outer_radius=0, inner_radius=0),
                       self.ask_view(exponent, [middle-5, middle+2])], bits)
            window, nodes = self.view(row, 3)
            best = mpf(0)
            for node in nodes:
                check(node['local'] == 1, 'rule V for the evaluation of u')
                change = self.rule_v(case, node['x'], exponent, basis, window, spread)
                for value, site in zip(change, node['sites']):
                    within(f'displacement, {label}', value, site['position'])
                    best = max(best, value/site['position'])
            check(best >= 0.1, f'{label}: {best}')

    # The outer region, the series, the tails -----------------------------------------------

    def outer_region(self):
        """The switch at the last site of LiH 9: values, and the rule of each single node."""
        case, exponent = self.outer()
        self.against('outer, 53', case, {'switch': exponent})
        basis, (row, side) = self.on_basis(case, [self.ask([exponent]), ['side', 0, 0]])
        (q, _), = self.factors(row)
        x = self.side(side, basis['size'])['x']
        _, (row,) = self.on_basis(case, [self.ask_view(exponent, range(len(x)))])
        _, nodes = self.view(row, basis['size'])
        near = 0
        for node in nodes:
            sigma = self.density(case.map, node['x'])/mp.sqrt(2*exponent)
            compared = any(s['comparison'] for s in node['sites'])
            if abs(5*sigma-1) > mpf(2)**-40:
                check(node['local'] == (sigma < mpf(1)/5), f'rule at x = {mp.nstr(node["x"], 8)}')
            check(compared == (mpf(4)/25 <= sigma <= mpf(1)/4), 'comparison of the rules')
            near += abs(5*sigma-1) < mpf(1)/50
        check(near > 0, 'nodes next to the switch')
        check(q['uniform'] > 0 and q['local'] > 0 and q['compared'] > 0, 'both rules in use')

    def series(self):
        """GIN-EQ-106 for the sharpest term, with the overlap of the stored functions."""
        exponent = self.exponents()[93]
        for case in (helium(self.p), self.lithium()):
            reference = one.Reference(self.text.split(), self.p, case.map, case.first, case.last)
            reference.order = 12
            n, bits = reference.n, reference.bits

            def form(points):
                """Overlap, products of the first and second derivatives, squares of the third."""
                total = [[mpf(0)]*(n*(n+1)//2) for _ in range(4)]
                for x, w, _, _ in points:
                    h = mp.ldexp(case.map.step(x, 0), -28)
                    chi = []
                    for m in range(-2, 3):
                        g = reference.g.values(case.map.u(x+m*h), case.first, case.last)
                        root = mp.sqrt(self.density(case.map, x+m*h))
                        chi.append([root*mpf((v, -bits)) for v in g])
                    a, b, c, d, e = chi
                    rows = [c, [(s-r)/(2*h) for r, s in zip(b, d)],
                            [(s-2*r+q)/h**2 for q, r, s in zip(b, c, d)],
                            [(t-2*s+2*r-q)/(2*h**3) for q, r, s, t in zip(a, b, d, e)]]
                    for part, row in zip(total, rows):
                        k = 0
                        for j in range(n):
                            for i in range(j+1):
                                part[k] += w*row[i]*row[j]
                                k += 1
                return [v for part in total for v in part]
            mp.prec, before = 320, mp.prec
            # The integrals of derivatives need few digits: they are divided by the exponent.
            panels, found = one.Panels(reference, list(reference.breaks)), []
            for level in (0, 1):
                found.append(form(panels.points(level)))
            size = n*(n+1)//2
            overlap, first, second, third = (found[1][k*size:(k+1)*size] for k in range(4))
            doubt = [max(abs(a-b) for a, b in zip(found[0][k*size:(k+1)*size],
                                                 found[1][k*size:(k+1)*size])) for k in range(4)]
            limit = self.ceiling/8
            norm = max(third[j*(j+1)//2+j] for j in range(n))+doubt[3]
            remainder = norm/(384*exponent**3)
            check(remainder <= limit, f'remainder of the series {mp.nstr(remainder/limit, 5)}')
            scale = mp.sqrt(mp.pi/exponent)
            values = [scale*(s-a/(4*exponent)+b/(32*exponent**2))
                      for s, a, b in zip(overlap, first, second)]
            rest = scale*(remainder+4*doubt[0]+doubt[1]/exponent+doubt[2]/exponent**2)
            _, (row,) = self.on_basis(case, [self.ask([exponent])])
            (q, matrix), = self.factors(row)
            mp.prec = before
            self.compare('P against the series', one.triangle(matrix), q, values, rest,
                         mp.sqrt(1/exponent))

    def node(self, case, basis, u, x=None):
        """Position and factors of the reference u by the checker's own inverse map."""
        mapping, steps = case.map, 1
        if x is None:
            x, steps = mapping.locate(u), 4
        for _ in range(steps):  # from the rounding of the table, or from 40 bits
            x -= (mapping.u(x)-u)/self.density(mapping, x)
        check(abs(mapping.u(x)-u) < mpf(2)**-80, 'inverse map of the checker')
        weight = mpf(2)/basis['steps']/mp.sqrt(self.density(mapping, x))
        return x, [weight*v for v in self.functions(u, case.first, case.last)]

    @staticmethod
    def nested(outer, inner, exponent, limit=60):
        """Sums over nodes (x, factors) of both levels, and the same in absolute value. Even and
        odd nodes are complete rules, so each term has a quarter. Gaussians below exp(-limit)
        are left out."""
        n = len(outer[0][0][1])
        total, size = ([[mpf(0)]*n for _ in range(n)] for _ in range(2))
        for part in outer:
            for x, left in part:
                sums, sizes = [mpf(0)]*n, [mpf(0)]*n
                for other in inner:
                    for y, right in other:
                        e = float(exponent*(x-y)**2)
                        if e < limit:
                            e = mp.exp(-exponent*(x-y)**2)/4
                            for k in range(n):
                                sums[k] += e*right[k]
                                sizes[k] += e*abs(right[k])
                for i in range(n):
                    for k in range(n):
                        total[i][k] += left[i]*sums[k]
                        size[i][k] += abs(left[i])*sizes[k]
        return total, size

    @staticmethod
    def weight_form(g, halo):
        """The bound W of GIN-TR-009 beyond a halo from all amplitudes, without the spacing."""
        rho, stride, half = g.rho, g.stride, g.half
        height, size = mp.ldexp(mpf(g.height), -g.bits), [abs(mp.ldexp(mpf(t), -g.bits)) for t in g.taps]
        end, own = max(halo, half//stride+1), mpf(0)
        for m in range(-half, half+1):
            c, x = max(size[half+m], size[half-m]), mpf(m)/stride
            for k in range(halo, end):
                own += c*mp.exp(-(max(k-x, x-k-1, 0)*stride/rho)**2/2)
            own += c*rho/stride*mp.sqrt(mp.pi/2)*mp.erfc((end-x)*stride/rho/mp.sqrt(2))
        return 2*height*own

    def halo(self):
        """The ordinary halo of the basis: the terms of the next twelve sites, for the outer and
        for the inner sum alone, with the uncertainty of the checker, against their charges."""
        case, exponent, more = helium(self.p), self.exponents()[0], 12
        n, g = case.last-case.first+1, self.function
        basis, (*rows, attempt) = self.on_basis(
            case, [['side', 0, 0], ['side', 0, 1], ['attempt', encode(exponent), 1, 0]])
        sides, steps = [self.side(r, n) for r in rows], basis['steps']
        picks = [range(s['outer'], s['count']-s['outer']) for s in sides]
        _, rows = self.on_basis(case, [self.ask_view(exponent, p, k) for k, p in enumerate(picks)])
        inside = [[node['inside'] for node in self.view(r, n)[1]] for r in rows]
        with mp.workprec(200):
            kept = [[(s['x'][p], [f[p] for f in s['factor']]) for p in pick]
                    for s, pick in zip(sides, picks)]
            added = [[], []]
            for k in range(1, more*steps+1):
                for u in (case.first-basis['halo']-mpf(k)/steps, case.last+basis['halo']+mpf(k)/steps):
                    added[(k+basis['halo']*steps) % 2].append(self.node(case, basis, u))
            check(all(len(part) == more*steps for part in added), 'nodes beyond the halo')
            weights = [[sum(abs(f[i]) for part in some for _, f in part)/2 for i in range(n)]
                       for some in (kept, added)]
            # The terms beyond the twelve sites, by the bound of the checker for both sums.
            far = mp.sqrt(case.map.spacing)*self.weight_form(g, basis['halo']+more)
            top = 1/case.map.spacing+sum(1/(case.map.strength*c) for c in case.map.cores)
            size = mp.ldexp(mpf(g.height), -g.bits)*sum(abs(mp.ldexp(mpf(t), -g.bits)) for t in g.taps)
            inner = min(mp.sqrt(2*mp.pi*case.map.spacing)*g.rho/g.stride*size,
                        mp.sqrt(top)*mpf(max(g.cells))*mp.sqrt(mp.pi/exponent))
            _, q, _ = self.attempt(attempt)
            found = []
            for label, outer, other in (('outer', added, kept), ('inner', kept, added)):
                change, sizes = self.nested(outer, other, exponent, 100)
                # Omitted Gaussians, and the fixed point of the functions.
                doubt = max(weights[0])*max(weights[1])*(mp.exp(-100)+mpf(2)**(20-g.bits)) + \
                    max(max(r) for r in sizes)*mpf(2)**-150
                for i in range(n):
                    if label == 'outer':
                        rest, charge = far*inner, q['omitted']*q['scale']
                    else:
                        rest = far*weights[0][i]
                        charge = sum(abs(s['factor'][i][p])*z for s, pick, part in
                                     zip(sides, picks, inside) for p, z in zip(pick, part))/2
                    error = max(map(abs, change[i]))
                    within(f'twelve sites beyond the ordinary halo, {label}', error+rest+doubt, charge)
                    found.append((error, rest+doubt))
            check(all(error > 0 for error, _ in found), 'terms beyond the ordinary halo')
            print(f'  beyond the halo {basis["halo"]}: largest change and uncertainty '
                  f'{[mp.nstr(max(v), 3) for v in zip(*found)]}, charge {mp.nstr(q["omitted"], 3)}')

    def tails(self):
        """The terms that a longer halo or window adds, formed here, against their charges."""
        case, terms = helium(self.p), self.exponents()
        n = case.last-case.first+1
        cut, more = 12, 12
        zero, mapping = self.roles(), case.map
        basis, rows = self.on_basis(case, [['side', r, k] for r in (0,) for k in (0, 1)])
        whole = [self.side(r, n) for r in rows]

        def nodes(side, part, low, high):
            """Rows of the table with low < distance from the sites <= high, in sites."""
            for p in range(side['count']):
                k = 2*p+part-basis['steps']*(basis['halo']+4)  # numerator from the first site
                beyond = max(-k, k-basis['steps']*(n-1))
                if low*basis['steps'] < beyond <= high*basis['steps']:
                    yield p, case.first+mpf(k)/basis['steps']

        def exact(x, u):
            return self.node(case, basis, u, x)
        added = [[exact(s['x'][p], u) for p, u in nodes(s, k, cut, cut+more)]
                 for k, s in enumerate(whole)]
        kept = [[(s['x'][p], [f[p] for f in s['factor']]) for p, _ in nodes(s, k, -n, basis['halo'])]
                for k, s in enumerate(whole)]
        short = [[(s['x'][p], [f[p] for f in s['factor']]) for p, _ in nodes(s, k, -n, cut)]
                 for k, s in enumerate(whole)]

        def product(outer, inner, exponent):
            return [max(abs(v) for r in a for v in r) for a in self.nested(outer, inner, exponent)]
        exponent = terms[0]
        _, rows = self.on_basis(case, [
            zero, ['attempt', encode(exponent), 0, 0],
            self.roles(outer_halo=cut), ['attempt', encode(exponent), 0, 0],
            self.roles(inner_halo=cut), ['attempt', encode(exponent), 0, 0]])
        omitted = [q['omitted']*q['scale'] for _, q, _ in map(self.attempt, rows[1::2])]
        for label, outer, inner, charge in (
                ('outer', added, kept, omitted[1]-omitted[0]),
                ('inner', kept, added, omitted[2]-omitted[0])):
            change, size = product(outer, inner, exponent)
            check(charge > 0, f'nodes beyond a cut halo, {label}: no charge')
            within(f'nodes beyond a cut halo, {label}', change, charge)
            check(0 < change and charge < 10**5*size,
                  f'charge beyond a cut halo, {label}: {mp.nstr(charge/size, 4)}')
        check(min(omitted[1:]) > 1000*omitted[0], 'halos cut by hand')
        # The window, and the inner halo of the basis, at single outer nodes.
        middle, side = whole[0]['count']//2, whole[0]
        picks = [middle, middle+5, side['outer'], side['count']-side['outer']-1]
        added = [[exact(s['x'][p], u) for p, u in nodes(s, k, basis['halo'], basis['halo']+4)]
                 for k, s in enumerate(whole)]
        _, rows = self.on_basis(case, [self.ask_view(terms[k], picks) for k in (0, 93)])
        for node in self.view(rows[0], n)[1]:
            for k in range(n):
                change = sum(right[k]*mp.exp(-terms[0]*(node['x']-y)**2) for part in added
                             for y, right in part)/2
                within('inner nodes beyond the halo', change, node['inside'])
        window, found = self.view(rows[1], n)
        for node in found:
            check(node['local'] == 1 and node['inside'] == 0, 'rule V in the tail')
            change = self.rule_v(case, node['x'], terms[93], basis, window+more, first=window+1)
            within('nodes beyond the window', max(map(abs, change)), node['window'])
            check(node['window'] > 0, 'charge of the window')

    # The outer steps ---------------------------------------------------------------------------

    def outer_steps(self):
        """The steps of the outer sum, the asymmetry and the estimates before the mean, formed
        here from the printed factors and inner values, on the first and on the halved grid.
        In ordinary cases these numbers are at rounding level, so these cases are far from
        resolved on purpose; their acceptance is not needed, only its decision."""
        reached = {}
        for strength, exponent in ((3, 100), (2, 3), (3, 3000)):
            case = Case(f'strength {strength}', Map(self.p, ['0'], ['0.02'], strength, '10'), -1, 1)
            for level in (0, 1):
                q = self.attempted(case, self.number(exponent), 4, level)[0]
                for name in ('outer_alternation', 'outer_refinement', 'asymmetry'):
                    reached[level, name] = max(reached.get((level, name), 0), q[name])
            self.halved(case, self.number(exponent), 4)
            self.positions(case, 4)
        check(all(v > mpf(10)**-7 for v in reached.values()), f'visible outer steps {reached}')
        check(all(self.seen.get(rule, 0) > 10 for rule in 'UV'), f'visible inner steps {self.seen}')
        # With a declared radius of the outer nodes the largest estimate is not symmetric: that
        # of a site next to the nucleus, times the integral of the function of another.
        case = helium(self.p, -1, 1)
        reach = rounded(mpf('0.45')/(case.map.strength*self.density(case.map, mpf(0))), 20)
        most = self.attempted(case, mpf(2)**-60, None, 0, self.roles(outer_radius=reach))[2]
        check(most > 1+mpf(2)**-10, f'largest estimate before and after the mean {most}')
        for (level, name), value in sorted(reached.items()):
            print(f'  {name}, level {level}: at most {mp.nstr(value, 5)} of the scale')

    def ordinary_steps(self):
        """The same for ordinary cases, with accepted and refused attempts."""
        terms, flags = self.exponents(), set()
        missed, (exponent,), _ = self.missed()
        for case, exponent, bits, levels in (
                (helium(self.p), terms[37], 12, (0, 1)), (helium(self.p), terms[50], 12, (0, 1)),
                (helium(self.p), terms[50], None, (0,)), (self.lithium(), terms[93], None, (0,)),
                (missed, exponent, None, (0, 1))):
            for level in levels:
                flags.add(self.attempted(case, exponent, bits, level)[1])
        check(flags == {0, 1}, 'accepted and refused attempts')
        self.positions(self.lithium(), None)

    def attempted(self, case, exponent, bits, level, roles=None):
        """One attempt against sums over its printed nodes. Tolerance: the count of GIN-EQ-115
        for the outer sums times their absolute sums, the means, and 2^-20 of the number.
        Returns the record, the decision, and the largest estimate over that after the mean."""
        n, eps, label = case.last-case.first+1, self.eps, f'{case.name}, level {level}'
        roles = roles or self.roles()
        _, (_, row, *sides) = self.on_basis(case, [roles, ['attempt', encode(exponent), 0, level],
                                                   *[['side', 0, k] for k in range(level+3)]], bits)
        accepted, q, printed = self.attempt(row)
        sums, errors, slacks = [], [], []
        steps = [[[mpf(0)]*n for _ in range(n)] for _ in range(3)]
        for part, side in enumerate(self.side(r, n) for r in sides):
            picks = range(side['outer'], side['count']-side['outer'])
            _, (_, row) = self.on_basis(case, [roles, self.ask_view(exponent, picks, part, level)],
                                        bits)
            total, error, size = ([[mpf(0)]*n for _ in range(n)] for _ in range(3))
            share, count = mpf(1)/(4 if level and part < 2 else 2), self.blocks(len(picks))
            for p, node in zip(picks, self.view(row, n)[1], strict=True):
                for i in range(n):
                    x = side['factor'][i][p]
                    own = side['position'][i][p]+side['amplitude'][i][p]
                    for k, site in enumerate(node['sites']):
                        value = abs(site['value'])
                        total[i][k] += x*site['value']
                        size[i][k] += abs(x)*value
                        error[i][k] += abs(x)*(site['all']+count*value)+own*(value+site['all'])
                        if part < level+2:
                            for m, name in enumerate(('alternation', 'refinement', 'comparison')):
                                steps[m][i][k] += share*abs(x)*site[name]
            sums.append(total)
            errors.append(error)
            slacks.append([[count*v for v in r] for r in size])

        def mean(a, b, more=None):
            """The mean, or the error of the mean of two numbers `more`."""
            return [[(a[i][k]+b[i][k]+(eps*(abs(more[0][i][k])+abs(more[1][i][k])) if more else 0))/2
                     for k in range(n)] for i in range(n)]

        def most(a, b):
            return max(abs(a[i][k]-b[i][k]) for i in range(n) for k in range(n))
        even, error, slack = sums[0], errors[0], slacks[0]
        for k in range(1, level+1):
            pair = even, sums[k]
            even, error, slack = (mean(even, sums[k]), mean(error, errors[k], pair),
                                  mean(slack, slacks[k], pair))
        odd, middle, pair = sums[level+1], sums[level+2], (even, sums[level+1])
        full, error, slack = (mean(even, odd), mean(error, errors[level+1], pair),
                              mean(slack, slacks[level+1], pair))
        doubt = max(max(r) for a in (slack, *slacks) for r in a)
        turned = [list(r) for r in zip(*full)]
        own = {'outer_alternation': most(even, odd)/2, 'outer_refinement': most(full, middle)/2,
               'asymmetry': most(full, turned)}
        for name, value in own.items():
            limit = 2*doubt+mpf(2)**-20*value
            check(abs(q[name]*q['scale']-value) <= limit, f'{name} of {label}: '
                  f'{mp.nstr(q[name], 8)}, expected {mp.nstr(value/q["scale"], 8)}')
        symmetric = mean(full, turned)
        check(most(symmetric, [printed[k*n:(k+1)*n] for k in range(n)]) <= 2*doubt+4*eps*q['scale'],
              f'mean of the outer sums, {label}')
        for name, a in zip(('inner_alternation', 'inner_refinement', 'comparison'), steps):
            own[name] = max(max(r) for r in a)
            check(abs(q[name]*q['scale']-own[name]) <= mpf(2)**-20*own[name], f'{name} of {label}')
        d, finer = (max(own[f'{a}_{name}'] for a in ('inner', 'outer'))/q['scale']
                    for name in ('alternation', 'refinement'))
        rest = max(d**2, finer, own['comparison']/q['scale'])+max(q['omitted'], q['enlargement'])
        before = rest+max(max(r) for r in error)/q['scale']
        # The steps at rounding level carry the doubt of the outer sums.
        check(abs(q['before']-before) <= mpf(2)**-20*before+2*doubt/q['scale'],
              f'estimate before the symmetrization, {label}: {mp.nstr(q["before"]/before, 12)}')
        goal = mpf(2)**-(bits or self.goal)
        asymmetry, estimates = own['asymmetry']/q['scale'], q['amplitude']+q['position']+q['rounding']
        good = (rest+estimates < goal and max(q['omitted'], q['enlargement']) <= goal/8 and
                d**2 <= one.LIMIT_D and asymmetry <= goal and asymmetry <= 2*before)
        check(accepted == good, f'acceptance of {label}: {accepted}')
        after = mean(error, [list(r) for r in zip(*error)])
        return q, accepted, max(max(r) for r in error)/max(max(r) for r in after)

    def halved(self, case, exponent, bits):
        """Inner values after a retry: rule V with half of h_v, rule U with half of eta, both from
        their definition. The first steps would give visibly other values."""
        n, root = case.last-case.first+1, mp.sqrt(exponent)
        basis, sides = self.on_basis(case, [['side', 1, k] for k in range(3)], bits)
        sides = [self.side(r, n) for r in sides]
        finer = {**basis, 'sharp': basis['sharp']/2}
        picks = random.Random(SEED).sample(range(sides[2]['count']), 40)
        _, (row,) = self.on_basis(case, [self.ask_view(exponent, picks, 2, 1)], bits)
        window, nodes = self.view(row, n)
        for node in nodes:
            if node['local']:
                own = self.rule_v(case, node['x'], exponent, finer, 2*window)
            else:
                own = [mpf(0)]*n
                for part, s in enumerate(sides):
                    for q in range(s['outer'], s['count']-s['outer']):
                        e = mp.exp(-(root*(s['x'][q]-node['x']))**2)/(4 if part < 2 else 2)
                        for k in range(n):
                            own[k] += e*s['factor'][k][q]
            rule = 'V' if node['local'] else 'U'
            for value, site in zip(own, node['sites']):
                within(f'halved rule {rule}', site['value']-value, site['all'])
                self.seen[rule] = max(self.seen.get(rule, 0), site['alternation']/site['all'])

    def positions(self, case, bits):
        """Every node of the four parts once and in order, on the grid of the checker."""
        n = case.last-case.first+1
        basis, sides = self.on_basis(case, [['side', 0, k] for k in range(4)], bits)
        for part, side in enumerate(self.side(r, n) for r in sides):
            denominator = basis['steps']*(1, 1, 2, 4)[part]
            low, high = ((v+s*(basis['halo']+4))*denominator for v, s in
                         ((case.first, -1), (case.last, 1)))
            grid = range(low+(part > 0), high+1, 2)
            check(side['count'] == len(grid) and 2*side['outer'] == 4*denominator,
                  f'number of nodes, part {part}')
            for k, x, radius in zip(grid, side['x'], side['radius'], strict=True):
                u, y = mpf(k)/denominator, x
                for _ in range(2):  # Newton from the printed position; the test is u alone
                    y -= (case.map.u(y)-u)/self.density(case.map, y)
                check(abs(case.map.u(y)-u) < mpf(2)**-90, 'inverse map of the checker')
                within('position of a node', y-x, radius)

    # Records ---------------------------------------------------------------------------------

    def records(self):
        """Every number of the record from the request, the nodes and the single changes."""
        terms = self.exponents()
        # The last request needs half of all steps once; it is far from the trial maps.
        cases = [(helium(self.p), [terms[k] for k in (0, 50, 62, 93)], None, 0),
                 (helium(self.p), [terms[k] for k in (37, 50)], 12, 0),
                 (*self.missed(), 1)]
        for case, exponents, bits, halved in cases:
            n = case.last-case.first+1
            sides = [['side', 0, k] for k in range(2+halved)]
            basis, rows = self.on_basis(case, [self.ask(exponents), *sides], bits)
            sides = [self.side(r, n) for r in rows[1:]]
            bounds, = self.run([['primitives', bits or self.goal, 0, encode(mpf(0))]])
            top = self.primitives(bounds)['largest']
            for exponent, (q, matrix) in zip(exponents, self.factors(rows[0]), strict=True):
                self.counted('record', q, basis, case)
                check(q['halved'] == halved, 'half of all steps in the record')
                count, steps, unresolved = [0, 0, 0], [mpf(0)]*3, 0
                sums = [[[mpf(0)]*n for _ in range(n)] for _ in range(3)]
                for part, side in enumerate(sides):
                    share = mpf(1)/(4 if halved and part < 2 else 2)
                    picks = range(side['outer'], side['count']-side['outer'])
                    _, (row,) = self.on_basis(case, [self.ask_view(exponent, picks, part, halved)],
                                              bits)
                    window, nodes = self.view(row, n)
                    for p, node in zip(picks, nodes, strict=True):
                        sigma = self.density(case.map, side['x'][p])/mp.sqrt(2*exponent)
                        count[0 if sigma >= mpf(1)/5 else 1] += 1
                        count[2] += mpf(4)/25 <= sigma <= mpf(1)/4
                        unresolved += node['hidden'] > 0
                        for m, name in enumerate(('alternation', 'refinement', 'comparison')):
                            for k, site in enumerate(node['sites']):
                                if site[name]:
                                    for i in range(n):
                                        sums[m][i][k] += share*abs(side['factor'][i][p])*site[name]
                check([q['uniform'], q['local'], q['compared']] == count, f'nodes by rule {count}')
                check(q['unresolved'] == 0 and unresolved == 0, 'hidden peaks')
                for total, name in zip(sums, ('inner_alternation', 'inner_refinement', 'comparison')):
                    size = max(max(r) for r in total)/q['scale']
                    check(abs(q[name]-size) <= mpf(2)**-20*size, f'{name} before cancellation')
                size = max(abs(v) for r in matrix for v in r)
                check(abs(q['largest']-size) <= mpf(2)**(1-self.p)*size, 'largest element')
                if q['window']:
                    self.window(case, basis, q, exponent, sides[:2], top)
                if not halved:
                    check(q['enlargement'] == 0 or exponent == min(exponents) or q['window'] > 0,
                          'enlargement')
                if exponent == min(exponents):
                    check(q['enlargement'] > 0, 'enlargement of the smallest exponent')

    def window(self, case, basis, q, exponent, sides, top):
        """The smallest window whose charge is an eighth of the goal at the floor of the scale."""
        n, k = basis['size'], [self.density(case.map, case.map.locate(j))
                               for j in range(case.first, case.last+1)]
        natural = min(1/min(k), 1/mp.sqrt(exponent))
        most = 1/case.map.spacing+sum(1/(case.map.strength*c) for c in case.map.cores)
        weight = max(sum(abs(s['factor'][j][p])/2 for s in sides
                         for p in range(s['outer'], s['count']-s['outer'])) for j in range(n))

        def charge(m):
            v = m*basis['sharp']
            return mp.sqrt(most/exponent)*top*mp.exp(-v*v)/v*weight
        bits = 40 if q['sharp_step'] < 0.4 else 12
        share = natural*mpf(2)**-(bits+11)
        found = next(m for m in range(1, 1000) if m*basis['sharp'] >= 1 and charge(m) <= share)
        check(q['window'] == found, f'window {q["window"]}, expected {found}')

    def missed(self):
        """A map between two nuclei whose first steps miss the goal, and half of them do not."""
        case = Case('strength 0.7', Map(self.p, ['0'], ['0.07'], '0.7', '10'), -1, 1)
        return case, [self.number('300')], None

    def symmetric(self):
        """The asymmetry is measured before the mean: it cannot vanish everywhere."""
        case, terms = self.lithium(), self.exponents()
        _, (row,) = self.on_basis(case, [self.ask([terms[k] for k in (37, 50, 93)])])
        check(any(q['asymmetry'] > 0 for q, _ in self.factors(row)), 'asymmetry before the mean')

    # Invariants --------------------------------------------------------------------------------

    def invariants(self):
        """Reflection, translation, lengths, a part of the sites, single terms and their order."""
        exponents = [self.number(v) for v in ('0.01', '1', '1e3', '1e6')]
        x, cores = [mpf(-1), mpf(1)/2], ['0.07', '0.28']
        base = Case('base', Map(self.p, x, cores, '0.28', '8', '0.25'), -5, 2)

        def factors(case, some):
            return self.factors(self.on_basis(case, [self.ask(some)])[1][0])
        first = factors(base, exponents)
        n = base.last-base.first+1

        def same(label, other, pick=lambda m, i, k: m[i][k], factor=1, some=first):
            for (q, a), (r, b) in zip(some, other, strict=True):
                limit = q['total']*q['scale']*factor+r['total']*r['scale']
                size = len(b)
                error = max(abs(pick(a, i, k)*factor-b[i][k]) for i in range(size)
                            for k in range(size))
                within(label, error, limit)
        moved = Map(self.p, [v+4 for v in x], cores, '0.28', '8', '0.75')
        same('translation', factors(Case('moved', moved, -5, 2), exponents))
        mirror = Map(self.p, [-v for v in x], cores, '0.28', '8', '-0.25')
        same('reflection', factors(Case('mirror', mirror, -2, 5), exponents),
             lambda m, i, k: m[n-1-i][n-1-k])
        longer = Map(self.p, [2*v for v in x], [2*v for v in base.map.cores], '0.28', '16', '0.25')
        same('lengths', factors(Case('longer', longer, -5, 2), [v/4 for v in exponents]), factor=2)
        same('part of the sites', factors(Case('part', base.map, -4, 1), exponents),
             lambda m, i, k: m[i+1][k+1])
        order = [exponents[k] for k in (2, 0, 3, 1)]
        check(factors(base, order) == [first[k] for k in (2, 0, 3, 1)], 'order of the exponents')
        same('one exponent alone', factors(base, exponents[2:3]), some=first[2:3])
        for q, matrix in first:
            least = min(mp.eigsy(mp.matrix(matrix), eigvals_only=True))
            within('negative eigenvalue', min(least, 0), n*q['total']*q['scale'])

    # Lost positions, hidden peaks and refusals ----------------------------------------------------

    def refuses(self, case, commands, kind, message, bits=None):
        _, rows = self.on_basis(case, commands, bits)
        for row in rows[:-1]:
            check(row[0] != 'error', ' '.join(row[:40]))
        text = ' '.join(rows[-1])
        check(text.startswith(f'error {kind} {message}'), f'not refused, {message}: {text[:300]}')
        return text

    def lost(self):
        def moved(shift):
            place = mpf(2)**shift if shift else mpf(0)
            return Case('one function', Map(self.p, [], [], '1', '1', place), 0, 0)
        for exponent, local in ((mpf(2), False), (mpf(50), True)):
            found = []
            for shift, bits in ((0, None), (10, 20)):
                _, (row,) = self.on_basis(moved(shift), [self.ask([exponent])], bits)
                (q, matrix), = self.factors(row)
                check((q['local'] > 0) == local and (q['uniform'] == 0) == local, 'rule')
                found.append((matrix[0][0], q['total']*q['scale']))
            (a, d), (b, e) = found
            within('moved function', a-b, d+e)
            try:
                _, (row,) = self.on_basis(moved(60), [self.ask([exponent])])
            except AssertionError as error:  # the basis itself is refused
                check('error numerical_failure' in str(error), str(error))
                continue
            if row[0] == 'error':
                text = ' '.join(row)
                check(text.startswith(('error numerical_failure Goal missed for pair factor',
                                       'error numerical_failure Position too uncertain')), text)
            else:
                (q, matrix), = self.factors(row)
                within('lost position', matrix[0][0]-a, q['total']*q['scale']+d)
        self.hidden()

    def hidden(self):
        """A nucleus between two nodes of rule V: the charge, whatever becomes of the request."""
        mapping = Map(self.p, ['0'], ['1e-5'], '1', '10')
        case = Case('hidden peak', mapping, 0, 0)
        exponent = self.number((self.density(mapping, mpf(1))/mpf('0.155'))**2/2)
        basis, (row,) = self.on_basis(case, [['side', 0, 0]], 24)
        side = self.side(row, 1)
        picks = [p for p, x in enumerate(side['x']) if mpf('0.3') < x < 6]
        _, (row, bounds, whole) = self.on_basis(case, [
            self.ask_view(exponent, picks), ['primitives', 24, 0, encode(mpf(0))],
            ['attempt', encode(exponent), 0, 0]], 24)
        window, nodes = self.view(row, 1)
        g, h, root = self.primitives(bounds)['largest'], basis['sharp'], mp.sqrt(exponent)
        charged = compared = other = 0
        for node in nodes:
            own, sigma = mpf(0), self.density(mapping, node['x'])/mp.sqrt(2*exponent)
            for m in range(-window, window):
                a, b = (node['x']+k*h/root for k in (m, m+1))
                apart = mapping.u(b)-mapping.u(a)
                if apart > mpf(1)/4 or mapping.strength*apart > 1:
                    v = min(abs(m), abs(m+1))*h
                    own += mp.sqrt(mapping.spacing)*mp.exp(-v*v)*apart+sum(
                        h/root*mp.exp(-(k*h)**2)*mp.sqrt(self.density(mapping, node['x']+k*h/root))
                        for k in (m, m+1))/2
            near = mpf(4)/25 <= sigma <= mpf(1)/4
            if not node['local']:
                # Rule V is only the comparison: no omission of the value of rule U.
                check(node['hidden'] == 0, 'charge at a node with rule U')
                other += near and own > 0
                continue
            check((node['hidden'] > 0) == (own > 0), 'hidden peak')
            if own:
                charged += 1
                compared += near
                check(abs(node['hidden']/(own*g)-1) < mpf(2)**-20, 'charge of a hidden peak')
        check(charged > 0, 'no hidden peak met')
        check(compared > 0, 'no hidden peak at a node with rule V where both rules are compared')
        check(other > 0, 'no unresolved comparison at a node with rule U')
        _, q, _ = self.attempt(whole)
        check(q['unresolved'] >= charged and q['omitted'] > 0, 'hidden peaks in the record')

    def refusals(self):
        bad, no, failed = 'invalid_input', 'unsupported', 'numerical_failure'
        case, missed = Case('He 3', helium(self.p).map, -1, 1, 1), 'Goal missed for pair factor with exponent '
        good = [self.ask([mpf(1)])]
        self.accepts(case, good)
        self.refuses(case, [['pairs', 0]], bad, 'No exponent')
        for v in ('0p0', '-1p0', 'inf', 'nan'):
            self.refuses(case, [['pairs', 2, encode(mpf(1)), v]], bad, 'Invalid exponent')
        # One exponent of a list is refused: no array at all, also for the others.
        lithium = self.lithium(more_sites=0)
        least = self.exponents()[0]
        if self.p == 53:
            text = self.refuses(lithium, [self.ask([mpf(1), least])], failed, missed)
            for part in ('element (', 'asymmetry', 'D^2 = ', 'refinement', 'omitted', 'total', 'goal'):
                check(part in text, f'refusal without {part}')
            self.accepts(lithium, [self.ask([mpf(1)])])
            self.accepts(self.lithium(), [self.ask([mpf(1), least])])
        # Ranges of the root of the exponent and of the outer spacing.
        limit = 'Pair factor outside the range of its bounds'
        if self.p > 24:
            for power, accept in ((254, True), (256, False), (-254, True), (-256, False)):
                command = [self.ask([mpf(2)**power])]
                if accept:
                    self.accepts(case, command)
                else:
                    self.refuses(case, command, failed, limit)
            for power, accept in ((120, True), (128, False)):
                wide = Case('wide', Map(self.p, [], [], '1', mpf(2)**power), -1, 1)
                command = [self.ask([mpf(4)**-power])]
                if accept:
                    self.accepts(wide, [self.ask([mpf(4)**-120])])
                else:
                    self.refuses(wide, [['attempt', encode(mpf(1)), 0, 0]], failed, limit)
        else:
            small = [Case('small', Map(self.p, [], [], '1', mpf(2)**k), -1, 1) for k in (-100, -122)]
            self.accepts(small[0], [self.ask([mpf(1)])])
            self.refuses(small[1], [self.ask([mpf(1)])], failed,
                         'Scale of an integral too small for the goal')
        # q next to one half, by a declared radius of all outer nodes.
        most = 1/(case.map.strength*self.density(case.map, mpf(0)))/2
        for factor, accept in ((mpf('0.999'), True), (mpf('1.001'), False)):
            ask = [self.roles(outer_radius=rounded(most*factor, 30)), ['side', 0, 0]]
            if accept:
                self.accepts(case, ask)
            else:
                self.refuses(case, ask, failed, 'Position too uncertain for a pair factor')
        one_row = ['rounding', 1, 1, 1, encode(mpf(1)), encode(mpf(1))]
        if self.p <= 53:
            self.accepts(case, [[*one_row, 2**52]])
            self.refuses(case, [[*one_row, 2**53-1]], failed, 'Too many terms for the type')
        self.accepts(case, [['nearest', 3, 1, encode(mpf(2)**39)]])
        self.refuses(case, [['nearest', 3, 1, encode(mpf(2)**40)]], no, 'Fine position range')
        for width, accept in ((32, True), (64, False)):
            words, _ = self.given([mpf(1)], [mpf(0)], (1, width), 1, mpf(0), 12)
            if accept:
                self.accepts(case, [words])
            else:
                self.refuses(case, [words], no, 'Primitives too narrow for pair factors')
        self.certificate()

    def accepts(self, case, commands, bits=None, line=None):
        """The neighbor of a refusal."""
        _, rows = self.on_basis(case, commands, bits, line)
        for command, row in zip(commands, rows):
            check(row[0] == command[0], ' '.join(row[:60]))

    def certificate(self):
        """A domain that covers the basis but not the points of rule V."""
        case = helium(self.p, -1, 1)
        basis, _ = self.on_basis(case, [])
        words = self.text.split()
        check(words[4:6] == ['4096', '4096'], 'domain of the line')
        words[5] = str(basis['size']-1+basis['halo']+4)
        line, exponent = ' '.join(words), self.exponents()[93]
        self.accepts(case, [self.ask([self.number('0.01')])], line=line)
        # Rule V visits every outer node, the farthest one beyond the last certified distance.
        _, (row,) = self.on_basis(case, [self.ask([exponent])], line=line)
        found = self.primitives(self.run([['primitives', self.goal, 0, encode(mpf(0))]])[0])['end']
        if found > int(words[5]):
            check(' '.join(row).startswith('error unsupported Rule V beyond the certificate'),
                  f'certificate: {" ".join(row[:20])}')
        else:
            check(row[0] == 'pairs', ' '.join(row[:40]))

    # All terms of the sum --------------------------------------------------------------------------

    def terms(self, name):
        """The acceptance of the plan for one system: every term, no retry."""
        case, limit = {'he9': (helium(self.p, -4, 4, 'He 9'), 0.3),
                       'he21': (helium(self.p, -10, 10, 'He 21'), 0.3),
                       'be43': (Case('Be 43', Map(self.p, ['0'], ['0.07'], '0.28', '10'), -21, 21), 0.4),
                       'lih76': (self.lithium(None), 0.6)}[name]
        exponents = self.exponents()
        basis, (row,) = self.on_basis(case, [self.ask(exponents)])
        found = [q for q, _ in self.factors(row)]
        for k, q in enumerate(found):
            self.counted(f'{name}, {k}', q, basis, case)
            self.sound(f'{name}, {k}', q)
            check(not q['halved'] and not q['unresolved'], f'{name}, {k}: retry or hidden peak')
            check(q['total'] <= limit*self.ceiling, f'{name}, {k}: total')
            check(q['asymmetry'] <= mpf(2)**-44, f'{name}, {k}: asymmetry')
        worst = max(range(len(found)), key=lambda k: found[k]['total'])
        print(f'  {case.name}: {len(found)} terms, halo {basis["halo"]}, {found[0]["nodes"]} nodes; '
              f'largest total {mp.nstr(found[worst]["total"]/self.ceiling, 3)} of the goal at the '
              f'term {worst}, element ({found[worst]["row"]}, {found[worst]["column"]})')
        for field in ('position', 'amplitude', 'rounding', 'omitted', 'refinement', 'asymmetry'):
            print(f'    {field}: {mp.nstr(found[worst][field], 3)}, largest of all terms '
                  f'{mp.nstr(max(q[field] for q in found), 3)}')


GROUPS = ('formulas', 'exchange', 'displacements', 'panels', 'retried', 'outer_region', 'series',
          'tails', 'halo', 'outer_steps', 'ordinary_steps', 'records', 'symmetric', 'invariants',
          'lost', 'refusals')
SYSTEMS = ('he9', 'he21', 'be43', 'lih76')


# Stored panels ----------------------------------------------------------------

def shorten(v, bits):
    """An exact dyadic with few digits; the rounding is far below the uncertainty."""
    with mp.workprec(bits):
        sign, man, exponent, _ = (+v)._mpf_
    return f'{"-" if sign else ""}{int(man):x}p{exponent}'


def lengthen(text):
    digits, exponent = text.split('p')
    return mpf((int(digits, 16), int(exponent)))


def described(case):
    return ' '.join(map(str, [*case.map.words(), case.first, case.last]))


PANELS = {}  # of one worker


def partial(task):
    """A share of the outer points of one matrix."""
    line, p, words, first, last, exponent, order, start, stride = task
    key = line, p, words, first, last
    if key not in PANELS:
        PANELS.clear()
        mp.prec = 500
        take = iter(words.split())
        lists = [[decode(next(take)) for _ in range(int(next(take)))] for _ in range(3)]
        spacing, offset = decode(next(take)), decode(next(take))
        mapping = Map(p, lists[0], lists[1], lists[2][0], spacing, offset)
        PANELS[key] = PairPanels(Path(line).read_text().split(), p, mapping, first, last)
    return PANELS[key].matrix(decode(exponent), order, start, stride)


def compute(pairs, line, path, keys, jobs):
    """Computes panels and writes them; the result does not depend on the pair factors."""
    data = json.loads(path.read_text()) if path.exists() else {}
    with Pool(jobs) as pool:
        for key, case, exponents in pairs.stored_cases():
            if keys and key not in keys:
                continue
            words = ' '.join(map(str, case.map.words()))
            data[key] = {'request': described(case), 'panels': {}}
            for name, exponent in exponents.items():
                found = []
                for order in ORDERS[pairs.p]:
                    parts = pool.map(partial, [
                        (line, pairs.p, words, case.first, case.last, encode(exponent), order, k, jobs)
                        for k in range(jobs)], 1)
                    n = len(parts[0][0])
                    found.append(([[mp.fsum(part[i][k] for part, _ in parts) for k in range(n)]
                                   for i in range(n)], parts[0][1]))
                values, doubt = resolved(found)
                bits = 2*GOAL[pairs.p]
                data[key]['panels'][name] = {
                    'exponent': encode(exponent), 'uncertainty': shorten(doubt, 20),
                    'values': [shorten(values[k][i], bits) for k in range(n) for i in range(k+1)]}
                size = max(abs(v) for row in values for v in row)
                print(key, name, 'relative uncertainty', mp.nstr(doubt/size, 3), flush=True)
    path.write_text(json.dumps(data, indent=0, sort_keys=True)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe')
    parser.add_argument('--precisions', type=int, nargs='+', required=True, choices=sorted(GOAL))
    parser.add_argument('--line', required=True, help='line data of --prepare')
    parser.add_argument('--binary64', help='line data of binary64, for the terms of the sum')
    parser.add_argument('--stored', type=Path, required=True, help='stored panels')
    parser.add_argument('--groups', nargs='+', choices=GROUPS, default=[])
    parser.add_argument('--indices', nargs='+', help='only these terms against the panels')
    parser.add_argument('--system', choices=SYSTEMS, help='all terms for one system')
    parser.add_argument('--panels', nargs='*', help='compute and write these cases, or all')
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    for p in args.precisions:
        WORST.clear()
        mp.prec = max(300, 2*p+80)
        stored = json.loads(args.stored.read_text()) if args.stored.exists() else {}
        pairs = Pairs(args.probe, p, args.line, args.binary64, stored)
        if args.panels is not None:
            compute(pairs, args.line, args.stored, args.panels, args.jobs)
            continue
        print(f'precision {p}: pair factors')
        for group in args.groups:
            if group == 'panels':
                pairs.panels(args.indices)
            else:
                getattr(pairs, group)()
        if args.system:
            pairs.terms(args.system)
        for label, ratio in sorted(WORST.items()):
            print(f'  {label}: {mp.nstr(ratio, 5)}')


if __name__ == '__main__':
    main()
