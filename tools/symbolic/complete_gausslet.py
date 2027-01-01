#!/usr/bin/env python3
"""Error of the diagonal rule by complete integrals (G2, part C): independent checks.

Equations: GPB-EQ-009 and GPB-EQ-010 of docs/formulation/gausslet/product-basis.md; GPB-EQ-107,
GPB-EQ-110, GPB-EQ-111 and GPB-EQ-113 of docs/derivations/gausslet/product-basis.md. Criteria:
docs/verification/gausslet-product.md, "The error of the diagonal rule" and "Part C". This is
numerics, not symbolic proof.

The probe forms the complete integrals and the diagonal rule and prints numbers only. This
program owns the limits, the gate, the rule for quoting a value and these expected values:

begin        a new run: old records are removed, and all others belong to this run;
nodes        u(x) and its density from the map of the checker of G1, in high precision;
panels       one-dimensional integrals of four functions by panels in x, and
pairs        their products for all pair densities of a small set, by an own index loop (item 1);
contraction  the same products for given orbitals against arrays of three dimensions;
cuts         changes by severe cuts against GPB-EQ-113;
sample       single elements of the factors of GPB-EQ-010 by panels in x (item 2);
two          two electrons in a small set (item 3), no expected value;
share        one integral (item 4): by one of the two rules, or the sum of absolute terms and the
             evaluation from samples of the density;
total        exponents and weights of the sum, each term of the rules against the samples, the
             parts of the uncertainty U, GPB-EQ-009, the gate, the verdict and the wrong weights.
             It needs the records of all other tests that bear on the system;
site         one function on each axis: the roundings of the charges, by integers;
small        the default test: contraction, folding, cuts, factors, map and diagonal rule on
             18 functions with a given sum of six terms;
rules        records, answers, gate, verdict and the bound of the cuts on made-up numbers;
rule         its part on the diagonal rule with the pair factors of production.

Common inputs are the amplitudes of the line, the definition of the map and the request.
Assumptions: charges, core sizes, strength, spacing and exponents positive, all real.
"""
import argparse
import contextlib
import functools
import hashlib
import io
import itertools
import json
import math
import multiprocessing
import os
import re
import resource
import subprocess
import sys
import tempfile
import time
import uuid
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

import mpmath
from mpmath import mp, mpf
from mpmath.libmp import mpf_exp, to_fixed

import integrate_gausslet as one
from integrate_gausslet import WORST, check, decode, encode
from interact_gausslet import mapped, spelled
from pair_gausslet import lengthen
from product_gausslet import FULL_SUM, Product, Request, Tokens, excess, upper

THETA = mpf(2)**-36       # elements of a factor, item 2
THETA_PAIR = mpf(2)**-30  # integrals of the small set, item 1
COMMON = 256              # an error that all rules share: at most this part of the limit
GATE = Fraction(4, 10000)  # hartree, the decimal number
ENLARGED = 1+mpf(2)**-20  # of I+, for its roundings and the errors of its factors
SAMPLED = mpf(2)**-40     # terms of the rules against those from samples of the density
STORED = mpf(2)**-44      # numbers that the probe and this program form alike
SLACK = 1+mpf(2)**-40     # of a bound, for the roundings of its own evaluation
MEMORY, SECONDS = 2., 1740  # GiB and s for one test; CTest stops it at 1800 s
HALO = 16                 # sites on each side of the four-index panels
ORDERS = 10, 14
BITS = 100                # fixed point of the panels
CUT, PAIRS = 80, 144      # amplitudes |m| <= 80, pairs |m - m'|^2 <= 144
ALL = 4096                # no cut: the stored line is shorter
# Name, nodes of u, nodes of v, cutoff exponent, switch in hundredths of a site.
STEPS = 'steps', 12, 3, 45, 25
FINE_STEPS = 'steps', 20, 5, 52, 25
PANELS = 'panels', 12, 10, 64, 45
RULES = STEPS, FINE_STEPS, PANELS
SAMPLES = 8, 10  # steps for each site and most sites on each side, for the samples
LABELS = '(a), coarse', '(a), fine', '(b)'
# Own weights of the stored exponents of He 5, so small that S(0) does not hide the other
# terms of GPB-EQ-113.
WEIGHTS = '1p-14', '1p-1', '11p2', '1p0', '1p-1', '1p-2'
# Weights of the sites -1, 0 and 1 of He 5 in units of 2^-20, close to the true ones, for the
# default test, which gives the probe its factors.
GIVEN_WEIGHTS = 211202, 207202, 211202

# Three weights, three pair factors, the weight of the term and two orbitals at one site, as
# multiples of 2^-52 above one. Found by a random search with the plain operations on integers;
# the test itself shows that they are unlucky enough.
UNLUCKY = (0x107a938b, 0x6052fff, 0x3e6cb5bf, 0x1b74ad1b, 0x3954fed1, 0x263bde9d, 0x358ffdb,
           0x8ea1f49d, 0xa11f27a9)


class Unresolved(Exception):
    """Evidence is missing. No fault is shown, but no gate is passed."""


# Comparisons and records -------------------------------------------------------------------------

COUNT = {}
# Parts that may end without a counted comparison: their tests are not of a number with a limit.
UNCOUNTED = 'verdicts', 'records', 'plan', 'refusals', 'positions', 'panels', 'evidence'


def within(label, value, limit):
    """A comparison that is counted. Every part of a test states how many it has made."""
    check(mp.isfinite(limit) and limit > 0, f'{label}: limit {limit}')
    COUNT[label] = COUNT.get(label, 0)+1
    one.within(label, value, limit)


def strict(text):
    """JSON without the additions of Python and without repeated names."""
    def refuse(word):
        raise ValueError(f'number {word}')

    def pairs(items):
        if len(dict(items)) != len(items):
            raise ValueError('repeated name')
        return dict(items)
    return json.loads(text, parse_constant=refuse, object_pairs_hook=pairs)


def canonical(content):
    return json.dumps(content, sort_keys=True, separators=(',', ':'), allow_nan=False)


class Records:
    """Evidence that one test leaves for another, one file for each test. A record is accepted only
    if it was written by the same programs in the same run, for the same question, and is
    unchanged. Only one invocation of the tests can use a folder at a time."""

    PARTS = {'origin', 'run', 'key', 'content', 'digest'}
    NAMES = 'run', 'passed-*'

    def __init__(self, folder, sources):
        self.folder, self.sources = Path(folder), sources
        self.origin, self.run = self.programs(), None

    def programs(self):
        """The contents of the probe, the data, this program and all modules of the project, and
        the version numbers of the interpreter and of mpmath."""
        folders = {Path(p).resolve().parent for p in (__file__, one.__file__)}
        own = {Path(m.__file__).resolve() for m in list(sys.modules.values())
               if getattr(m, '__file__', None)}
        digest = hashlib.sha256(f'{sys.version} {mpmath.__version__}'.encode())
        for path in [*self.sources, *sorted(p for p in own if p.parent in folders)]:
            content = Path(path).read_bytes()
            digest.update(f' {Path(path).name} {len(content)} '.encode()+content)
        return digest.hexdigest()

    def path(self, name):
        return self.folder/f'{name}.json'

    def install(self, name, content):
        """All of a file or nothing."""
        with tempfile.NamedTemporaryFile('w', dir=self.folder, prefix=f'{name}.', suffix='.part',
                                         delete=False) as file:
            file.write(json.dumps(content, indent=1, allow_nan=False)+'\n')
            file.flush()
            os.fsync(file.fileno())
        os.replace(file.name, self.path(name))

    def begin(self):
        self.folder.mkdir(parents=True, exist_ok=True)
        for name in self.NAMES:
            for old in (*self.folder.glob(f'{name}.json'), *self.folder.glob(f'{name}.*.part')):
                old.unlink()
        self.install('run', {'origin': self.origin, 'run': uuid.uuid4().hex})
        self.open()

    def present(self):
        """The name of the present run."""
        try:
            content = strict(self.path('run').read_text())
            if set(content) != {'origin', 'run'} or not re.fullmatch('[0-9a-f]{32}',
                                                                     content['run']):
                raise ValueError('content')
        except (OSError, ValueError, TypeError) as fault:
            raise Unresolved(f'no run of the tests: {fault}') from None
        if content['origin'] != self.origin or self.programs() != self.origin:
            raise Unresolved('the run belongs to other programs')
        return content['run']

    def open(self):
        self.run = self.present()

    def drop(self, name):
        self.path(name).unlink(missing_ok=True)

    def write(self, name, key, content):
        if self.present() != self.run:
            raise Unresolved('another run has begun')
        body = {'origin': self.origin, 'run': self.run, 'key': key, 'content': content}
        self.install(name, {**body, 'digest': self.digest(body)})

    @staticmethod
    def digest(body):
        return hashlib.sha256(canonical(body).encode()).hexdigest()

    def read(self, name, key, validate):
        """What `validate` makes of the content; it raises for everything that is not as it
        should be."""
        if self.present() != self.run:
            raise Unresolved('another run has begun')
        try:
            body = strict(self.path(name).read_text())
            if set(body) != self.PARTS or body.pop('digest') != self.digest(body):
                raise ValueError('changed or incomplete')
            for part, want in ('origin', self.origin), ('run', self.run):
                if body[part] != want:
                    raise ValueError(f'another {part}')
            if canonical(body['key']) != canonical(key):
                raise ValueError('it belongs to another question')
            return validate(body['content'])
        except FileNotFoundError:
            raise Unresolved(f'no record {name}') from None
        except (AssertionError, ArithmeticError, LookupError, OSError, StopIteration, TypeError,
                ValueError) as fault:
            raise Unresolved(f'record {name}: {fault}') from None


class Plan:
    """Output of `plan` or `sum` of the probe of part C."""

    def __init__(self, row):
        t = Tokens(row)
        self.sites = [(t.int(), t.int()) for _ in range(3)]
        self.sets = [t.int() for _ in range(3)]
        self.exponents, self.weights = t.numbers(), t.numbers()
        self.maps = [(t.numbers(), t.numbers(), t.number(), t.number(), t.number())
                     for _ in range(3)]
        t.end()

    @property
    def shape(self):
        return [last-first+1 for first, last in self.sites]

    def map(self, axis):
        return one.Map(53, *self.maps[axis])

    @property
    def distinct(self):
        return sorted({self.sets.index(s) for s in self.sets})


@functools.cache
def own_sum(tolerance, reach, last, step):
    """CGS-EQ-001 from the request, for a step that is the largest one that the alias bound
    allows, up to the reserve of docs/design/gausslet-integrals.md for its rounding."""
    with mp.workprec(180):
        most = one.steepest(tolerance)
        check(most*(1-130*mpf(2)**-53) <= step <= most and one.alias_bound(step) <= tolerance,
              'step of the sum')
        return one.Ideal(step, *one.node_range(step, tolerance, reach, last))


def fixed_exp(square):
    """exp(-square) in fixed point."""
    return to_fixed(mpf_exp((-square)._mpf_, mp.prec), BITS)


# Item 1: four-index panels -----------------------------------------------------------------------

class PairPanels:
    """Integrals of chi_i chi_j and chi_k chi_l with a Gaussian on one axis, by Gauss-Legendre
    panels of half a site in x. A Gaussian that is sharp at the outer point has own panels in
    t = sqrt(zeta) (x' - x)."""

    def __init__(self, words, mapping, first, last):
        mp.prec = 170
        self.map, self.first, self.last = mapping, first, last
        self.function = one.Function(words, BITS)
        self.pairs = upper(last-first+1)
        breaks = sorted({mapping.locate(mpf(k)/2)
                         for k in range(2*(first-HALO), 2*(last+HALO)+1)} | set(mapping.centers))
        self.breaks = breaks[:1]+[b for a, b in zip(breaks, breaks[1:])
                                  if b-a > mpf(2)**-30*(1+abs(a))]
        self.grids = {}
        # What the halo leaves out of one function squared, by its absolute amplitudes.
        self.outside = 2*sum(c*c for c in self.function.cells[HALO:])
        self.inside = 2*sum(c*c for c in self.function.cells)

    def densities(self, x):
        """chi_i chi_j at x for all pairs, in fixed point."""
        density = to_fixed(self.map.density(x, 28)._mpf_, BITS)
        g = self.function.values(self.map.u(x), self.first, self.last)
        return [(g[i]*g[j] >> BITS)*density >> BITS for i, j in self.pairs]

    def points(self, order):
        if order not in self.grids:
            rows = []
            for a, b in zip(self.breaks, self.breaks[1:]):
                for t, w in one.legendre(order):
                    x = (a+b)/2+(b-a)/2*t
                    weight = to_fixed((w*(b-a)/2)._mpf_, BITS)
                    rows.append((x, [v*weight >> BITS for v in self.densities(x)]))
            self.grids[order] = sorted(rows, key=lambda r: r[0])
        return self.grids[order]

    def single(self, exponent, order):
        rows, n = self.points(order), range(len(self.pairs))
        root = mp.sqrt(exponent)
        sharp = [self.map.rough(x) < 0.35*math.sqrt(2)*float(root) for x, _ in rows]
        total = [[0]*len(n) for _ in n]
        zeta, places = float(exponent), [float(x) for x, _ in rows]
        columns = list(zip(*(r for _, r in rows)))
        for p, (x, outer) in enumerate(rows):
            if max(map(abs, outer)) < 1 << (BITS-62):
                continue
            inner = [0]*len(n)
            if sharp[p]:
                for k in range(-8, 8):
                    for t, w in one.legendre(order):
                        t = k+(1+t)/2
                        fall = to_fixed((w/2*mp.exp(-t*t)/root)._mpf_, BITS)
                        if fall:
                            for m, v in enumerate(self.densities(x+t/root)):
                                inner[m] += fall*v
            else:
                near = [q for q, y in enumerate(places) if zeta*(places[p]-y)**2 < 64]
                low, high = near[0], near[-1]+1
                falls = [fixed_exp(exponent*(x-rows[q][0])**2) for q in range(low, high)]
                inner = [sum(a*b for a, b in zip(falls, c[low:high])) for c in columns]
            for i in n:
                for k in n:
                    total[i][k] += outer[i]*(inner[k] >> BITS)
        return [[mp.ldexp(mpf(v), -2*BITS) for v in row] for row in total]

    def matrix(self, exponent):
        """The finer rule and its uncertainty: the change between the rules, the defect of
        symmetry, the omitted sites and points."""
        mp.prec = 170
        coarse, fine = (self.single(exponent, order) for order in ORDERS)
        n = range(len(self.pairs))
        doubt = max(max(abs(coarse[i][k]-fine[i][k]), abs(fine[i][k]-fine[k][i]))
                    for i in n for k in n)
        doubt += 2*(self.outside+mpf(2)**-60*len(self.breaks))*self.inside
        return [[(fine[i][k]+fine[k][i])/2 for i in n] for k in n], doubt


WORKER = {}


def pair_task(task):
    line, words, first, last, exponent = task
    key = line, words, first, last
    if key not in WORKER:
        WORKER.clear()
        WORKER[key] = PairPanels(Path(line).read_text().split(), mapped(words), first, last)
    start = time.process_time()
    return *WORKER[key].matrix(decode(exponent)), time.process_time()-start


# Item 2: elements of the factors -----------------------------------------------------------------

def element_task(task):
    """P_aa' of GPB-EQ-010 by panels in x, with its uncertainty. The Gaussians are
    exp(-((L u - a/2)/rho)^2)."""
    words, stride, width, a, b, exponent = task
    mp.prec = 170
    mapping, zeta, rho = mapped(words), decode(exponent), mpf(width[0])/width[1]
    root, reach = mp.sqrt(zeta), 9*rho/stride  # sites to exp(-81)

    def gaussian(k, x):
        y = (stride*mapping.u(x)-mpf(k)/2)/rho
        return mp.exp(-y*y)*mapping.density(x, 28) if abs(y) < 9 else mpf(0)

    def grid(k, order):
        center, result = mpf(k)/(2*stride), []
        breaks = {mapping.locate(center+reach*j/9) for j in range(-9, 10)}
        breaks = sorted(breaks | {c for c in mapping.centers if min(breaks) < c < max(breaks)})
        # A nucleus and the site found on it are almost the same number: one break is dropped,
        # and no interval, which would lose a part of the integral.
        breaks = breaks[:1]+[q for p, q in zip(breaks, breaks[1:])
                             if q-p > mpf(2)**-30*(1+abs(p))]
        for low, high in zip(breaks, breaks[1:]):
            for t, w in one.legendre(order):
                x = (low+high)/2+(high-low)/2*t
                result.append((x, w*(high-low)/2*gaussian(k, x)))
        return result

    values = []
    for order in ORDERS:
        inner, total = grid(b, order), mpf(0)
        for x, w in grid(a, order):
            if mapping.rough(x) < 0.35*math.sqrt(2)*float(root):
                part = mp.fsum(v/2*mp.exp(-s*s)*gaussian(b, x+s/root) for k in range(-9, 9)
                               for t, v in one.legendre(order) for s in [k+(1+t)/2])/root
            else:
                part = mp.fsum(v*mp.exp(-zeta*(x-y)**2) for y, v in inner)
            total += w*part
        values.append(total)
    # Omitted ranges, relative to the full Gaussians, and the derivative by differences.
    omitted = mpf(10)**-33*(mp.pi*rho**2/stride**2)
    return values[1], 4*abs(values[1]-values[0])+omitted+mpf(2)**-50*values[1]


# Elements by panels in binary64, for the default test --------------------------------------------

with mp.workprec(170):
    UNIT = [(float((1+t)/2), float(w/2)) for t, w in one.legendre(12)]

class FloatElements:
    """P_aa' of GPB-EQ-010 like `element_task`, but summed in binary64."""

    def __init__(self, mapping, stride, width):
        self.map, self.stride, self.rho = mapping, stride, width[0]/width[1]
        self.centers = [(float(x), float(c)) for x, c in zip(mapping.centers, mapping.cores)]
        self.strength, self.spacing = float(mapping.strength), float(mapping.spacing)
        self.offset, self.grids = float(mapping.offset), {}

    def gaussian(self, k, x):
        """g_k(u(x)) du/dx."""
        u, density = x/self.spacing-self.offset, 1/self.spacing
        for y, c in self.centers:
            u += math.asinh((x-y)/c)/self.strength
            density += 1/(self.strength*math.hypot(x-y, c))
        return math.exp(-((self.stride*u-k/2)/self.rho)**2)*density

    def grid(self, k):
        if k not in self.grids:
            center, reach = mpf(k)/(2*self.stride), 7*self.rho/self.stride
            ends = [float(self.map.locate(center+reach*j/9)) for j in range(-9, 10)]
            ends = sorted(set(ends) | {c for c, _ in self.centers if ends[0] < c < ends[-1]})
            self.grids[k] = [(a+(b-a)*t, (b-a)*w*self.gaussian(k, a+(b-a)*t))
                             for a, b in zip(ends, ends[1:]) if b-a > 1e-12*(1+abs(a))
                             for t, w in UNIT]
        return self.grids[k]

    def element(self, a, b, zeta):
        root, total, inner = math.sqrt(zeta), [], self.grid(b)
        for x, w in self.grid(a):
            if self.map.rough(x) < 0.35*math.sqrt(2)*root:
                part = math.fsum(v*math.exp(-(k+t)**2)*self.gaussian(b, x+(k+t)/root)
                                 for k in range(-7, 7) for t, v in UNIT)/root
            else:
                part = math.fsum(v*math.exp(-zeta*(x-y)**2) for y, v in inner)
            total.append(w*part)
        return math.fsum(total)


# Integrals of a small set from those of its axes -------------------------------------------------

def spread(vectors, shape, kind):
    """A density as coefficients of the products of pairs of functions of the three axes."""
    nx, ny, nz = shape
    number = [{pair: k for k, pair in enumerate(upper(n))} for n in shape]
    place = [(i % nx, i//nx % ny, i//(nx*ny)) for i in range(nx*ny*nz)]
    result = {}
    for a, b in [(v, v) for v in vectors] if kind == 'sum' else \
            [(vectors[kind[0]], vectors[kind[1]])]:
        for i, x in zip(place, a, strict=True):
            for j, y in zip(place, b, strict=True):
                key = tuple(number[s][min(i[s], j[s]), max(i[s], j[s])] for s in range(3))
                result[key] = result.get(key, 0)+x*y
    return result


def product_form(sides, left, right):
    """For each term the integral of two such densities, one axis after the other, and the sum of
    its absolute terms."""
    totals, sizes = [], []
    for q in range(len(sides[0])):
        for absolute in (False, True):
            part = {k: abs(v) for k, v in right.items()} if absolute else right
            for s in range(3):
                matrix, new = sides[s][q], {}
                if absolute:
                    matrix = [[abs(v) for v in row] for row in matrix]
                for key, v in part.items():
                    for p, m in enumerate(matrix[key[s]]):
                        to = (*key[:s], p, *key[s+1:])
                        new[to] = new.get(to, 0)+m*v
                part = new
            if absolute:
                sizes.append(mp.fsum(abs(v)*part[k] for k, v in left.items()))
            else:
                totals.append(mp.fsum(v*part[k] for k, v in left.items()))
    return totals, sizes


def weighted(weights, values):
    return mp.fsum(w*v for w, v in zip(weights, values, strict=True))


def kernel_top(exponents, weights):
    """An upper value of r S(r) at all distances for a sum with positive weights: the largest
    value on a grid in ln(r), and r S(r) grows between two points at most like r."""
    step, zetas = mpf(1)/64, [float(z) for z in exponents]
    low, high = -math.log(max(zetas))/2-3, -math.log(min(zetas))/2+3
    points = [math.exp(low+k*float(step)) for k in range(int((high-low)*64)+2)]
    return max(math.fsum(float(w)*r*math.exp(-z*r*r) for z, w in zip(zetas, weights))
               for r in points)*mp.exp(step)*SLACK


def excess_of_size(size, charge, zero, counts, theta, rounding=0):
    """By how much an exact sum T of positive terms can exceed the computed one, if each element of
    a factor has at most the error of item 2: `theta` times itself and times the largest one over
    the number n of products. In units of the squared integral of a Gaussian all elements are at
    most one, so all products with a floor together are at most the second term of
    ((1+theta)^3-1) T + S(0) C^2 [prod(1+theta+theta/n)-(1+theta)^3], C the `charge`."""
    relative = (1+theta)**3
    floors = zero*charge**2*(mp.fprod(1+theta+theta/n for n in counts)-relative)
    return (size*(1+rounding)+floors)/(2-relative)-size


# The assembly and the verdict --------------------------------------------------------------------

def evaluations(roots):
    """The integrals of one system with their factors in GPB-EQ-009."""
    if roots == 1:
        return {'sum': 1}
    return {'sum': 2, **{(a, b): -1 if a == b else -2 for a, b in upper(roots)}}


def combine(values, roots):
    """Coulomb part, exchange part and their sum. For one orbital both have the same integral."""
    if roots == 1:
        return 2*values['sum'], -values['sum'], values['sum']
    coulomb = 2*values['sum']
    exchange = mp.fsum(f*values[k] for k, f in evaluations(roots).items() if k != 'sum')
    return coulomb, exchange, coulomb+exchange


def exact(v):
    """A finite binary number as a fraction, without a rounding."""
    sign, man, exponent, _ = v._mpf_
    return (-1 if sign else 1)*Fraction(int(man))*Fraction(2)**exponent


def verdict(difference, doubt):
    """The rule of the plan: (gate passed, what may be quoted). In fractions, so that the gate is
    the decimal number at every precision."""
    if difference is None or doubt is None or not (mp.isfinite(difference) and
                                                   mp.isfinite(doubt)) or doubt < 0:
        return False, 'unresolved'
    size, doubt = abs(exact(difference)), exact(doubt)
    return size+doubt <= GATE, 'value' if 2*doubt <= size else 'upper magnitude'


def verdicts():
    """The rules on made-up numbers. The gate is 0.4 mEh, here by its decimal digits."""
    m, last = mpf('1e-3'), mpf(2)**-200
    with mp.workprec(400):
        below = mp.floor(mpf(4)/10000/last)*last  # the last multiple that is not above
    check(exact(below) <= Fraction('0.0004') < exact(below)+exact(last), 'decimal gate')
    with mp.workprec(400):
        above, less = below+last, below-last
    cases = (
        (m/10, m/100, (True, 'value')), (-m/10, m/20, (True, 'value')),
        (m/10, m/19, (True, 'upper magnitude')), (0*m, m/10, (True, 'upper magnitude')),
        (below, 0*m, (True, 'value')), (above, 0*m, (False, 'value')),
        (less, last, (True, 'value')), (below, last, (False, 'value')),
        (-below, last, (False, 'value')), (last, below, (False, 'upper magnitude')),
        (None, m, (False, 'unresolved')), (m, None, (False, 'unresolved')),
        (m, -m/100, (False, 'unresolved')), (mpf('nan'), m, (False, 'unresolved')),
        (m/10, mpf('nan'), (False, 'unresolved')), (m/10, mpf('inf'), (False, 'unresolved')))
    for difference, doubt, want in cases:
        check(verdict(difference, doubt) == want, f'rule for {difference}, {doubt}')
    # One orbital: the exchange part takes away one half of the Coulomb part.
    coulomb, exchange, total = combine({'sum': m}, 1)
    check(total == coulomb/2 == -exchange == m, 'parts of one orbital')
    check(evaluations(2) == {'sum': 2, (0, 0): -1, (0, 1): -2, (1, 1): -1}, 'factors')


# The checks --------------------------------------------------------------------------------------

def parsed(row):
    """Name and value pairs; every name has a list. No other word is accepted."""
    result, take = {}, iter(row)
    for name in take:
        check(re.fullmatch('[a-z][a-z0-9-]*', name) is not None, f'name {name[:40]}')
        word = next(take, '')
        if re.fullmatch('-?[01]+p-?[0-9]+', word):
            value = decode(word)
        else:
            check(re.fullmatch('-?[0-9]+', word) is not None, f'{name}: number {word[:40]}')
            value = int(word)
        result.setdefault(name, []).append(value)
    return result


def fields(label, row, want):
    """An answer with exactly these names, each so often. Counts and times are whole numbers and
    not negative, all other numbers are dyadics."""
    x = parsed(row)
    have = {k: len(v) for k, v in x.items()}
    check(have == want, f'fields of {label}: ' + ', '.join(
        f'{k} {have.get(k, 0)} for {want.get(k, 0)}' for k in sorted({*have, *want})
        if have.get(k, 0) != want.get(k, 0)))
    for name, values in x.items():
        whole = name in ('digest', 'path', 'roundings', 'steps') or name.startswith('ms-')
        check(all(isinstance(v, int) == whole for v in values), f'{name}: kind of number')
        check(not whole or min(values) >= 0, f'{name}: negative')
    return x


@functools.cache
def omitted_pairs(square, width):
    """Sum of the factors of the pairs with |d|^2 > square over all integer triples."""
    rate = Fraction(width[1]**2, 4*width[0]**2)
    end = math.isqrt(int((square*rate+60)/rate))+1
    falls = [math.exp(-float(rate)*d) for d in range(3*end*end+1)]
    return math.fsum(falls[d] for d in (sum(v*v for v in t) for t in itertools.product(
        range(-end, end+1), repeat=3)) if d > square)


def kind_words(kind):
    return ['sum'] if kind == 'sum' else ['product', *kind]


def share_words(densities, even, rules, absolute=()):
    """`densities`: one or two of (kind, cut of the amplitudes, cut of the pairs). `absolute`:
    the rules for the sum of absolute terms."""
    return ['share', len(densities), *(w for kind, *cuts in densities
                                       for w in (*kind_words(kind), *cuts)),
            even, len(rules), *(x for rule in rules for x in rule),
            len(absolute), *(x for rule in absolute for x in rule)]


def sampled_words(kind, cut, square, even, exponents):
    return ['sampled', 1, *kind_words(kind), cut, square, even, SAMPLES[0],
            min(SAMPLES[1], cut//3+3), len(exponents), *map(encode, exponents)]


def cut_bound(x, densities, roots, top=None, without=()):
    """GPB-EQ-113 and Lambda of each density. `top` is the largest r S(r). `without` leaves out
    a term, to show that a test would see it: 'pairs', or the change on one leg."""
    if top is None:
        top = 1+x['alias'][0]+x['stored-sum'][0]
    metric, k, legs = x['metric'][0], 0, []
    for s, (kind, *_) in enumerate(densities):
        count = roots if kind == 'sum' else len(set(kind))
        orbitals = []
        for t, vector, kinetic, square in list(zip(
                x['lost-norm'], x['vector'], x['kinetic'], x['square'], strict=True))[k:k+count]:
            f = mp.sqrt((1+metric)*vector)
            slope = mp.sqrt(2*(1+metric)*(kinetic+vector*x['kinetic-error'][0]))
            orbitals.append((t, f, slope, mp.sqrt(square)))
        k += count
        pairs = [tuple(orbitals)] if kind != 'sum' and count == 2 else [(o, o) for o in orbitals]
        lost = potential = mpf(0)
        for (ta, fa, ga, sa), (tb, fb, gb, sb) in pairs:
            lost += ta*fb+fa*tb+ta*tb
            if 'pairs' not in without:
                lost += x['volume'][0]*sa*sb*x['omitted-pairs'][s]
            potential += top*mp.sqrt(fa*ga*fb*gb)
        legs.append((lost, potential))
    check(k == len(x['lost-norm']), 'orbitals of the densities')
    (la, pa), (lb, pb) = legs[0], legs[-1]
    first = 0 if 'first' in without else la*pb
    second = 0 if 'second' in without else lb*pa
    return SLACK*(first+second+x['kernel-zero'][0]*la*lb), [leg[0] for leg in legs]


def made_up_bound():
    """GPB-EQ-113 on numbers that are exact: the loss 2t+t^2 of two legs with different
    potentials. The mixed difference of the four values is S(0) times both losses."""
    zero, value = mpf(5), {}
    for t in (mpf(0), mpf(1)/4):
        for s in (mpf(0), mpf(1)/8):
            x = {'metric': [mpf(0)], 'kinetic-error': [mpf(0)], 'kernel-zero': [zero],
                 'volume': [mpf(1)], 'omitted-pairs': [mpf(0)]*2, 'lost-norm': [t, s],
                 'vector': [mpf(1)]*2, 'kinetic': [mpf(1)/2, mpf(9)/2], 'square': [mpf(1)]*2}
            bound, lost = cut_bound(x, [((0, 0),), ((1, 1),)], 2, mpf(2))
            value[t, s] = bound/SLACK
            check(lost == [2*t+t*t, 2*s+s*s], 'made-up loss')
            # Potentials 2 sqrt(1 3 1 3) = 6 of the second leg and 2 of the first.
            within('GPB-EQ-113 on made-up numbers', value[t, s]-(
                6*lost[0]+2*lost[1]+zero*lost[0]*lost[1]), SLACK-1)
    (a, b, c, d), lost = value.values(), (mpf(9)/16, mpf(17)/64)
    within('mixed difference of GPB-EQ-113', (d-b-c+a)-zero*lost[0]*lost[1], SLACK-1)
    # The excess for elements that are all one and are all too small by the whole limit, S(0) = 4
    # and charge 1/2, so that the exact sum is one: not less, and more by the second order only.
    theta, counts = mpf(2)**-20, (1, 2, 4)
    size = mp.fprod(1-theta-theta/n for n in counts)
    for rounding in (0, theta):
        more = size+excess_of_size(size, mpf(1)/2, 4, counts, theta, rounding)-1-rounding
        check(more > -rounding*8*theta, 'made-up excess too small')
        within('excess of I+ on made-up numbers', more, 64*theta**2)


class Complete(Product):
    # Orbitals, and whether they are even in z; all are even in x and y.
    ROOTS = {'H': (1, 1), 'He': (1, 1), 'Be': (2, 1), 'H2': (1, 0), 'LiH': (2, 0)}

    def __init__(self, arguments):
        super().__init__(arguments.probe, 53, arguments.line)
        self.arguments = arguments
        self.width, self.stride = (int(self.words[1]), int(self.words[2])), 3**int(self.words[3])
        self.half = one.Function(self.words, 64).half  # last stored amplitude
        self.source.seed(20261227)
        self.records = Records(arguments.records,
                               (arguments.probe, arguments.line, arguments.stored))
        self.parts, self.due = [], {}

    # Completion ----------------------------------------------------------------------------------

    def expect(self, label, number):
        """So many comparisons with this label have to be made before the part ends."""
        if number:
            self.due[label] = self.due.get(label, 0)+number

    def finish(self, part, **_):
        """The end of a part: all its comparisons were made, and no other ones."""
        check(COUNT == self.due, f'{part}: comparisons {COUNT} in place of {self.due}')
        check(COUNT or part in UNCOUNTED, f'{part}: no comparison')
        print(f'  {part}: {sum(COUNT.values())} comparisons', flush=True)
        COUNT.clear()
        self.due = {}
        self.parts.append(part)

    @staticmethod
    def needed(group):
        """The parts of a group, in this order."""
        name, *rest = group.split(':')
        return {'small': ['plan', 'contraction', 'folding', 'cuts', 'elements', 'nodes',
                          'diagonal rule', 'positions'],
                'rules': ['verdicts', 'bound', 'records', 'plan', 'answers', 'refusals',
                          'site'],
                'rule': ['plan', 'diagonal rule'], 'site': ['site'], 'nodes': ['plan', 'nodes'],
                'panels': ['plan', 'panels'], 'pairs': ['plan', 'pairs'],
                'sample': ['plan', 'sample'], 'two': ['plan', 'two'],
                'contraction': ['plan', 'contraction', *(['folding'] if rest == ['S'] else [])],
                'cuts': ['plan', 'cuts'], 'share': ['plan', 'share'],
                'total': ['plan', 'evidence', 'total']}[name]

    @staticmethod
    def record(group, question=None):
        """Name and key of the only record of a group. `question` belongs to its data."""
        return 'passed-'+group.replace(':', '-').replace(',', ''), {'group': group,
                                                                    'question': question}

    def perform(self, group, start):
        """One group from its beginning to its record. An earlier record is removed first, so
        that a failure leaves none."""
        name, *rest = group.split(':')
        self.records.drop(self.record(group)[0])
        self.completed(group, start, getattr(self, name)(*rest))

    def completed(self, group, start, result):
        """The record of a group that has passed, with all its parts and within the limits. It
        also holds the data for other groups, so that there are no data of a group that failed.
        `result`: None, or the question and the data."""
        check(self.parts == self.needed(group), f'{group}: only the parts {self.parts}')
        check(not COUNT and not self.due, f'{group}: comparisons after the last part')
        question, data = result or (None, None)
        content = {'parts': self.parts, 'seconds': time.monotonic()-start, 'data': data,
                   'GiB': self.memory(group, *(resource.getrusage(who).ru_maxrss for who in (
                       resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)))}
        print(f'  {group}: {content["seconds"]:.0f} s, at most {content["GiB"]:.2f} GiB')
        self.passes(group, content)
        name, key = self.record(group, question)
        self.records.write(name, key, content)

    def evidence(self, group, question=None, validate=None):
        """The record of a group that has passed: what `validate` makes of its data, and all."""
        def whole(content):
            self.passes(group, content)
            return validate(content['data']) if validate else None, content
        return self.records.read(*self.record(group, question), whole)

    def passes(self, group, content):
        check(set(content) == {'parts', 'seconds', 'GiB', 'data'}, 'content')
        check(content['parts'] == self.needed(group), 'parts')
        check((content['data'] is not None) == (group.split(':')[0] in ('share', 'panels')), 'data')
        self.resources(content)

    def memory(self, group, own, child):
        """GiB of a group from the peaks of this process and of its largest child in KiB: the
        largest child as often as children can run together. `panels` and `sample` start the
        probe three times at once."""
        together = 3 if group.split(':')[0] in ('panels', 'sample') else 1
        return (own+child*max(self.arguments.workers, together))/2**20

    @staticmethod
    def resources(content):
        """The limits of one test, before any rounding. More is no fault, but no evidence
        either."""
        for name, limit in ('seconds', SECONDS), ('GiB', MEMORY):
            value = content[name]
            check(type(value) in (int, float) and math.isfinite(value) and value >= 0, name)
            if value > limit:
                raise Unresolved(f'{value} {name}')

    def run(self, commands, seconds=None):
        text = self.text+'\n'+'\n'.join(' '.join(map(str, c)) for c in commands)+'\n'
        try:
            done = subprocess.run([self.probe], input=text, text=True, stdout=subprocess.PIPE,
                                  stderr=subprocess.PIPE, timeout=seconds)
        except subprocess.TimeoutExpired:
            raise Unresolved(f'more than {seconds} s') from None
        check(done.returncode == 0, f'probe status {done.returncode}: {done.stderr[:300]}')
        rows = [line.split() for line in done.stdout.splitlines()]
        check(len(rows) == len(commands), 'answers of the probe')
        for command, row in zip(commands, rows):
            check(row and (row[0] == command[0] or 'error' in row), f'answer to {command[0]}')
        return rows

    def good(self, commands):
        """A refusal can follow a part of the answer."""
        rows = super().good(commands)
        for command, row in zip(commands, rows, strict=True):
            check('error' not in row, f'{command[0]}: {" ".join(row[-20:])[-300:]}')
        return rows

    def plan(self, request, row, given=None):
        """The plan of the probe against the request: maps, sites, exponents and weights."""
        plan, prec = Plan(row), mp.prec
        mp.prec = 170
        cores = [request.core*request.strength/z for z in request.charges]
        for axis in range(3):
            centers, sizes, strength, spacing, _ = plan.maps[axis]
            mapping, made = plan.map(axis), {}
            for a in sorted(range(len(cores)), key=lambda a: cores[a]):
                made.setdefault(request.nuclei[a][1][axis], cores[a])
            check(centers == list(made) and spacing == request.spacing, 'centers of a map')
            check(all(abs(c/d-1) <= 4*self.eps for c, d in zip(sizes, made.values(), strict=True)),
                  'cores of a map')
            both = request.alignment[axis] == 'both' and len(centers) == 2
            check(strength < request.strength if both else strength == request.strength,
                  'strength of a map')
            for c in centers[:2 if both else 1]:
                check(abs(mapping.u(c)-mp.nint(mapping.u(c))) < STORED, 'site on a nucleus')
            sites = request.sites[axis] if request.sites is not None else (
                mp.ceil(mapping.u(min(centers)-request.margin)),
                mp.floor(mapping.u(max(centers)+request.margin)))
            check(plan.sites[axis] == tuple(sites), 'sites of an axis')
            check(plan.maps[axis] == plan.maps[plan.sets.index(plan.sets[axis])] and
                  plan.sites[axis] == plan.sites[plan.sets.index(plan.sets[axis])], 'shared axes')
        # Two axes share their factors if the request says the same of them.
        asked = [([x[axis] for _, x in request.nuclei], request.sites and request.sites[axis])
                 for axis in range(3)]
        places = [asked.index(a) for a in asked]
        check(plan.sets == [sorted(set(places)).index(k) for k in places], 'distinct axes')
        if given:  # exactly these numbers
            words = given[1:]
            count = int(words[0])
            check([encode(v) for v in plan.exponents] == list(words[1:count+1]) and
                  [encode(v) for v in plan.weights] == list(words[count+2:]), 'given sum')
            plan.alias, plan.exact, plan.ideal = None, list(plan.weights), list(plan.exponents)
        else:
            tolerance, reach, last = request.sums
            # The step from the first and the last regular node; all other numbers follow.
            step = mp.log(plan.exponents[-1]/plan.exponents[1])/(2*(len(plan.exponents)-2))
            own = own_sum(tolerance, reach, last, step)
            check(len(plan.exponents) == len(plan.weights) == len(own.weights), 'terms of the sum')
            for found, want in ((plan.exponents, own.exponents), (plan.weights, own.weights)):
                for a, b in zip(found, want):
                    within('exponents and weights against CGS-EQ-001', a/b-1, 8*self.eps)
            self.expect('exponents and weights against CGS-EQ-001', 2*len(own.weights))
            node = mp.exp(own.last*own.h)
            low, high = mp.log(2/node), mp.log(reach)
            for k in range(101):  # what the sum is for
                r = mp.exp(low+(high-low)*k/100)
                within('the sum against 1/r', r*one.total(plan.exponents, plan.weights, r)-1,
                       tolerance*(1+(r/reach)**5)+mp.erfc(r*node)+STORED)
            self.expect('the sum against 1/r', 101)
            plan.alias, plan.exact = one.alias_bound(own.h), list(own.weights)
            plan.ideal = own.exponents
        self.finish('plan')
        mp.prec = prec
        return plan

    def answer(self, row, plan, densities, roots, even, runs=0, absolute=0, rule=None):
        """All fields of `share`: these names so often, each number in its domain, and what
        follows from the request. `rule`: None, 'given' for factors without errors, 'own'."""
        terms, legs = len(plan.weights), len(densities)
        orbitals = [roots if kind == 'sum' else len(set(kind)) for kind, *_ in densities]
        want = dict.fromkeys(('volume', 'kernel-zero', 'alias', 'stored-sum', 'metric',
                              'kinetic-error', 'ms-amplitudes'), 1)
        want['omitted-pairs'] = legs
        want |= dict.fromkeys(('lost-norm', 'vector', 'kinetic', 'kinetic-action', 'square'),
                              sum(orbitals))
        if rule:
            want |= dict.fromkeys(('diagonal', 'weights', 'interaction', 'action', 'roundings',
                                   'next', 'next-charge', 'outward', 'outward-charge',
                                   'ms-diagonal'), 1)
        if runs:
            want |= {'charge': legs, 'ms-density': 1, 'term': runs*terms}
            want |= dict.fromkeys(('complete', 'path', 'ms-run'), runs)
        if absolute:
            want |= {'ms-sizes': 1, 'size-charge': legs, 'size-term': absolute*terms}
            want |= dict.fromkeys(('size', 'ms-size-run'), absolute)
        if runs+absolute:
            want['ms-factors'] = runs+absolute
        x = fields('`share`', row, want)
        positive = {'volume', 'kernel-zero', 'metric', 'kinetic-error', 'vector', 'kinetic',
                    'square', 'omitted-pairs', 'path', 'roundings', 'size', 'size-term',
                    'size-charge'}
        (positive.update if rule == 'own' else positive.difference_update)(
            {'weights', 'interaction', 'action'})
        for name, values in x.items():
            if name in positive:
                check(min(values) > 0, f'{name}: not positive')
            elif name in ('lost-norm', 'weights', 'interaction', 'action', 'alias', 'stored-sum'):
                check(min(values) >= 0, f'{name}: negative')
        for form, action in zip(x['kinetic'], x['kinetic-action']):  # by an action of production
            check(abs(form/action-1) < SLACK-1, 'kinetic: not that of the action')
        # What follows from the request, from own formulas.
        def close(name, value, own, limit=STORED):
            check(abs(value/own-1) <= limit, f'{name}: {mp.nstr(value, 10)} for {mp.nstr(own, 10)}')
        rho = mpf(self.width[0])/self.width[1]
        close('volume', x['volume'][0], (mp.sqrt(mp.pi)*rho/self.stride)**3)
        close('kernel-zero', x['kernel-zero'][0], mp.fsum(plan.exact))
        for value, (_, _, square) in zip(x['omitted-pairs'], densities, strict=True):
            close('omitted-pairs', value, omitted_pairs(square, self.width), 1/mpf(2)**40)
        if plan.alias is None:
            check(x['alias'] == x['stored-sum'] == [0], 'errors of a given sum')
        else:
            close('alias', x['alias'][0], plan.alias, mpf(2)**-30)
            check(0 < x['stored-sum'][0] <= 64*self.eps, 'stored-sum')
        check(x['metric'][0] < 1 and x['kinetic-error'][0] < 1, 'errors of the one-body factors')
        cut = min(max(d[1] for d in densities), self.half)
        nx, ny, nz = (2*(self.stride*(n-1)+2*cut+1)-1 for n in plan.shape)
        if even:
            nx, ny = nx//2+1, ny//2+1
        pairs = 0
        for (_, _, square), number in zip(densities, orbitals):
            r = math.isqrt(square)
            count = sum(i*i+j*j+k*k <= square for i in range(-r, r+1) for j in range(-r, r+1)
                        for k in range(-r, r+1))
            pairs += (2 if legs == 1 else 1)*(count//2+4+number)
        least = nx+ny+nx*ny+6+pairs
        check(all(least < v < 2*least+20000 for v in x.get('path', [])), 'count of the roundings')
        if rule:
            shape = plan.shape
            check(x['roundings'] == [sum(shape[:2])+terms*shape[2]+8+(2 if legs == 1 else 1)*sum(
                roots if kind == 'sum' else 1 for kind, *_ in densities)],
                  'count of the roundings of the rule')
        for part in x.get('size-charge', []) and x['size-term']:  # the Gaussian is at most one
            check(part <= SLACK*x['size-charge'][0]*x['size-charge'][-1], 'size-term: too large')
        # The weights and the last sum are formed here again.
        for total, term, number in (('complete', 'term', runs), ('size', 'size-term', absolute)):
            parts = [x[term][k*terms:(k+1)*terms] for k in range(number)]
            for value, part in zip(x.get(total, []), parts, strict=True):
                within(f'{total}: sum over the terms', value-weighted(plan.exact, part),
                       STORED*weighted(plan.exact, map(abs, part)))
            self.expect(f'{total}: sum over the terms', number)
            if number:
                x[term] = parts
        return x

    @staticmethod
    def samples(row, number):
        """The fields of `sampled`."""
        y = fields('the samples', row, {'sampled-charge': 1, 'sampled-absolute': 1,
                                        'sampled-square': 1, 'sampled-term': number,
                                        'ms-sampled': 1})
        check(y['sampled-absolute'][0] > 0 and y['sampled-square'][0] > 0, 'moments of the samples')
        return y

    def against_samples(self, label, plan, y, runs, charge):
        """Each term of each run against the independent evaluation. The scale is an upper value
        of the integral of the absolute density: the Gaussian is at most one, and its integral
        times the square of the density bounds the rest by the Schwarz inequality."""
        size, square = y['sampled-absolute'][0], y['sampled-square'][0]
        scales = [min(size**2, (mp.pi/z)**1.5*square) for z in plan.exponents]
        within(f'{label}: charge against the samples', y['sampled-charge'][0]-charge, SAMPLED*size)
        for run in runs:
            for value, own, scale in zip(run, y['sampled-term'], scales, strict=True):
                within(f'{label}: terms against the samples', value-own, SAMPLED*scale)
        print(f'  terms against the samples: all limits together '
              f'{mp.nstr(1000*SAMPLED*weighted(plan.exact, scales), 3)} mEh')
        self.expect(f'{label}: charge against the samples', 1)
        self.expect(f'{label}: terms against the samples', len(runs)*len(plan.exponents))
        return weighted(plan.exact, y['sampled-term'])

    def batch(self, request, given, *parts):
        """One run of the probe for several parts. Each is a generator that yields its commands
        and gets their answers; before that it gets the plan. The factors stay from one command to
        the next."""
        head = [request.words(), *([given] if given else []), ['keep'], ['prepare']]
        planned = self.good([request.words(), *([given] if given else [])])[-1]
        plan = self.plan(request, planned, given)
        for part in parts:
            next(part)
        commands = [part.send(plan) for part in parts]
        rows = self.good([*head, *(c for some in commands for c in some)])
        check(rows[1 if given else 0] == planned, 'the same plan')
        rows = rows[len(head):]
        mp.prec = 170
        for part, some in zip(parts, commands, strict=True):
            done = len(self.parts)
            try:
                part.send((plan, rows[:len(some)]))
            except StopIteration:
                check(len(self.parts) == done+1, 'part without its end')
            else:
                raise AssertionError('part of a batch')
            rows = rows[len(some):]
        check(not rows, 'answers without a part')

    def system(self, name, strength):
        nuclei = {'H': [(1, 0)], 'He': [(2, 0)], 'Be': [(4, 0)], 'H2': [(1, 0), (1, '1.4')],
                  'LiH': [(3, 0), (1, '3.015')]}[name]
        return Request(53, [(z, ('0', '0', str(x))) for z, x in nuclei], strength=strength,
                       margin='10', sums=FULL_SUM,
                       alignment=('first', 'first', 'both' if len(nuclei) > 1 else 'first'))

    def small_set(self, name, sites=((-1, 1),)*3):
        if name == 'S':  # one map for all axes, even
            return Request(53, [(2, ('0', '0', '0'))], sites=sites, sums=FULL_SUM, more=(1, 0))
        # G: two nuclei off all axes with three different distances, so that the factors of no two
        # axes are equal.
        return Request(53, [(2, ('0.125', '-0.25', '0.5')), (1, ('1.25', '0.5', '-1'))],
                       sites=sites, sums=FULL_SUM, more=(1, 0))

    def pool(self, work, tasks, chunk):
        with multiprocessing.Pool(self.arguments.workers) as pool:
            return pool.map(work, tasks, chunk)

    # Map -----------------------------------------------------------------------------------------

    def nodes(self, name, strength):
        """Every outer node of the three runs, and a sample of the inner nodes of sharp Gaussians:
        u(x) and its density by the map of the checker."""
        request = self.system(name, strength)
        plan = self.plan(request, self.good([request.words()])[0])
        commands, terms = [], {}
        for axis in plan.distinct:
            terms[axis] = self.covered(plan, axis, self.selected(plan, axis))
            chosen = [plan.exponents[k] for k in terms[axis][-4:]]
            commands += [['nodes', axis, CUT, *rule, *self.given(chosen), 997] for rule in RULES]
        rows, seen = self.good([request.words(), *commands]), []
        for command, row in zip(commands, rows[1:], strict=True):
            self.node_checks(plan, command, row, 260, 60)
            seen.append(command)
        self.node_coverage(plan, terms, seen)
        self.finish('nodes')

    def node_coverage(self, plan, terms, seen):
        """The commands that were tested are those of the plan of the tests: each distinct axis,
        by each of the three rules, with the four largest of the ten terms."""
        want = [['nodes', axis, CUT, *rule, 4, *(encode(plan.exponents[k]) for k in
                                                 sorted(terms[axis], reverse=True)[3::-1]), 997]
                for axis in plan.distinct for rule in (STEPS, FINE_STEPS, PANELS)]
        check(seen == want, 'the tested runs of the nodes are not those of the plan')

    def node_checks(self, plan, command, row, precision, bits):
        mp.prec = precision
        axis, cut, rule = command[1], command[2], command[3:8]
        count, *exponents, skip = command[8:]
        exponents = [decode(v) for v in exponents]
        check(len(exponents) == count > 0, 'exponents of the nodes')
        t, mapping, limit = Tokens(row), plan.map(axis), mpf(2)**-bits
        labels = ('map: u of a node', 'map: density of a node')

        def compare(u, x, density):
            within(labels[0], mapping.u(x)-u, limit*(1 if bits == 60 else 1+abs(u)))
            within(labels[1], density/mapping.density(x, precision//6)-1, limit)
        outer = t.int()
        places, densities = [], []
        for _ in range(outer):
            compare(*(node := t.numbers(3)))
            places.append(node[0])
            densities.append(node[2])
        # The nodes cover all products without a gap: equal steps, or panels of half a site.
        first, last = plan.sites[axis]
        reach = mp.sqrt(rule[3])*mpf(self.width[0])/self.width[1]/self.stride
        side = mpf(min(cut, self.half))/self.stride+reach
        gaps = [b-a for a, b in zip(places, places[1:])]
        if rule[0] == 'steps':
            check(all(abs(g*rule[1]-1) < mpf(2)**-30 for g in gaps), 'equal steps')
            distances = 2*int(mp.floor(mp.sqrt(rule[3])*rule[2]))+1
        else:
            check(outer % (2*rule[1]) == 0 and
                  all(0 < g < mpf(1)/2 for g in gaps), 'nodes of the panels')
            check(all(mp.floor(2*u)-mp.floor(2*places[0]) == k//rule[1]
                      for k, u in enumerate(places)), 'panels of half a site')
            distances = 2*int(mp.ceil(mp.sqrt(rule[3])))*rule[2]
        slack = mpf(1)/rule[1]
        check(places[0] <= first-side+slack and places[-1] >= last+side-slack, 'range of the nodes')
        inner = []
        for zeta in exponents:
            inner.append(t.int())
            for _ in range(inner[-1]):
                start, scaled, x, u, density = t.numbers(5)
                compare(u, x, density)
                within('map: place of an inner node',
                       (x-start-scaled/mp.sqrt(zeta))*mapping.density(x, precision//6),
                       limit*(1 if bits == 60 else 1+abs(u)))
            sharp = sum(d < mp.sqrt(2*zeta)*rule[4]/100 for d in densities)
            check(inner[-1] == -(-sharp*distances//skip), 'number of the inner nodes')
        t.end()
        check(sharp == outer, 'the last exponent is not sharp at every node')
        for label in labels:
            self.expect(label, outer+sum(inner))
        self.expect('map: place of an inner node', sum(inner))
        print(f'  axis {axis}, {rule[0]} {rule[1]}: {outer} outer and {sum(inner)} inner nodes',
              flush=True)

    # Item 1 --------------------------------------------------------------------------------------

    def axis_words(self, axis, cut, rule):
        return ['integrals', axis, cut, *rule]

    @staticmethod
    def axis_integrals(row, terms, n):
        """For each term a matrix over the pairs of one axis."""
        values, m = [decode(w) for w in row], n*(n+1)//2  # exact at the precision of the caller
        check(len(values) == terms*m*m, 'integrals of an axis')
        check(all(re.fullmatch('-?[01]+p-?[0-9]+', w) for w in row), 'numbers of an axis')
        return [[values[(q*m+j)*m:(q*m+j+1)*m] for j in range(m)] for q in range(terms)]

    def panels(self, name, axis):
        """One axis of a small set, all stored amplitudes: panels and the three rules, for
        `pairs`."""
        axis, request = int(axis), self.small_set(name)
        _, key = self.panels_key(name, axis)
        start = time.monotonic()
        with ThreadPoolExecutor(3) as pool:
            rows = list(pool.map(self.good, key['commands']))
        print(f'  probe {time.monotonic()-start:.0f} s', flush=True)
        check(rows[0][0] == rows[1][0] == rows[2][0], 'plans of the three runs')
        plan, start = self.plan(request, rows[0][0]), time.monotonic()
        found = self.pool(pair_task, [(self.line, spelled(plan.map(axis)), *plan.sites[axis],
                                       encode(z)) for z in plan.exponents], 4)
        print(f'  panels {time.monotonic()-start:.0f} s, {sum(f[2] for f in found):.0f} core-s, '
              f'slowest {max(f[2] for f in found):.0f} s', flush=True)
        content = {
            'plan': rows[0][0], 'rules': [r[1] for r in rows],
            'panels': [[encode(one.rounded(v, 170)) for line in f[0] for v in line]
                       for f in found],
            'doubt': [float(f[1])*(1+2**-40)+2.**-160 for f in found]}
        self.panels_content(content, rows[0][0], len(plan.exponents))
        self.finish('panels')
        return key, content

    def panels_key(self, name, axis):
        """The group and the question of its data."""
        words = self.small_set(name).words()
        return f'panels:{name}:{axis}', {
            'set': name, 'axis': axis, 'orders': list(ORDERS), 'halo': HALO,
            'commands': [[[str(w) for w in c] for c in (words, self.axis_words(axis, ALL, rule))]
                         for rule in RULES]}

    def panels_content(self, content, plan, terms):
        """Values of the three rules and of the panels for each term, and the uncertainties."""
        check(set(content) == {'plan', 'rules', 'panels', 'doubt'} and content['plan'] == plan,
              'content')
        check(len(content['rules']) == len(RULES) and
              len(content['panels']) == len(content['doubt']) == terms, 'number of terms')
        rules = [self.axis_integrals(row, terms, 3) for row in content['rules']]
        panels = self.axis_integrals([w for m in content['panels'] for w in m], terms, 3)
        check(all(len(m) == 36 for m in content['panels']), 'pairs of a term')
        check(all(type(d) is float and 0 < d < 1 for d in content['doubt']), 'uncertainty')
        return rules, panels, content['doubt']

    def pairs(self, name):
        """All 71631 integrals of the 378 pair densities of 27 functions."""
        request = self.small_set(name)
        row = self.good([request.words()])[0]
        plan, terms = self.plan(request, row), 95
        check(len(plan.exponents) == terms, 'terms of the sum')
        mp.prec = 170
        records = {}
        for axis in plan.distinct:
            records[axis], _ = self.evidence(
                *self.panels_key(name, axis),
                lambda content: self.panels_content(content, row, terms))
        source = [records[plan.sets.index(s)] for s in plan.sets]
        exact = [r[1] for r in source]
        doubts = [r[2] for r in source]
        runs = [[r[0][k] for r in source] for k in range(len(RULES))]
        # An own index loop: function i = (ix, iy, iz), x fastest.
        place = [(i % 3, i//3 % 3, i//9) for i in range(27)]
        number = {pair: k for k, pair in enumerate(upper(3))}
        pairs = [[number[tuple(sorted((place[i][s], place[j][s])))] for s in range(3)]
                 for i, j in upper(27)]
        check(len(pairs) == 378, 'pair densities')
        known = {}

        def integral(i, j):
            """The panels, their uncertainty and the three rules."""
            key = tuple(sorted((pairs[i], pairs[j])))
            key = tuple(map(tuple, key))
            if key not in known:
                a, b = key
                values, slack = [mpf(0)]*(1+len(runs)), 0.
                for q, omega in enumerate(plan.weights):
                    m = [exact[s][q][a[s]][b[s]] for s in range(3)]
                    values[0] += omega*m[0]*m[1]*m[2]
                    slack += float(omega)*excess([abs(float(v)) for v in m],
                                                 [doubts[s][q] for s in range(3)])
                    for k, run in enumerate(runs):
                        values[k+1] += omega*run[0][q][a[0]][b[0]]*run[1][q][a[1]][b[1]] * \
                            run[2][q][a[2]][b[2]]
                known[key] = values, slack
            return known[key]
        found = [integral(i, j) for i, j in upper(378)]
        check(len(found) == 71631, 'number of integrals')
        largest = max(abs(v[0]) for v, _ in found)
        print(f'  {name}: largest integral {mp.nstr(largest, 8)}, uncertainty of the panels at '
              f'most {max(d for _, d in found):.2e}')
        worst = [mpf(0)]*len(runs)
        for (value, *others), slack in found:
            limit = THETA_PAIR*(largest+abs(value))
            within(f'{name}: uncertainty of the panels / a quarter of the limit', slack, limit/4)
            for k, other in enumerate(others):
                worst[k] = max(worst[k], abs(other-value))
                if k > 0:
                    within(f'{name}: rule {LABELS[k]} against the panels', other-value, limit)
            shared = self.shared([v-value for v in others])
            within(f'{name}: common error of the rules / limit/{COMMON}', shared,
                   limit/COMMON+slack)
        print('  largest difference, hartree:', ', '.join(
            f'{label} {mp.nstr(w, 3)}' for label, w in zip(LABELS, worst)))
        for label in ('uncertainty of the panels / a quarter of the limit',
                      f'rule {LABELS[1]} against the panels',
                      f'rule {LABELS[2]} against the panels',
                      f'common error of the rules / limit/{COMMON}'):
            self.expect(f'{name}: {label}', 71631)
        self.finish('pairs')

    @staticmethod
    def shared(errors):
        """What all rules have in common: the smallest error if all have one sign."""
        return min(map(abs, errors)) if min(errors) > 0 or max(errors) < 0 else mpf(0)

    # Item 2 --------------------------------------------------------------------------------------

    @staticmethod
    def spreads(plan, axis):
        """The density of the map along an axis."""
        mapping, (first, last) = plan.map(axis), plan.sites[axis]
        return [mapping.rough(mapping.locate(mpf(k)/4))
                for k in range(4*(first-CUT//3), 4*(last+CUT//3)+1)]

    def covered(self, plan, axis, chosen):
        """The selection, if it is what the plan of the tests asks for: ten terms, both ends, and
        for both rules the terms next to the change from no sharp node to some and from some to
        all. The changes are found by counting the sharp nodes of each term."""
        densities, last = self.spreads(plan, axis), len(plan.exponents)-1
        want = {0, last}
        for rule in (FINE_STEPS, PANELS):
            sharp = [sum(d < math.sqrt(2*float(z))*rule[4]/100 for d in densities)
                     for z in plan.exponents]
            for k in (next(k for k, n in enumerate(sharp) if n > 0), sharp.index(len(densities))):
                want |= {k-1, k}
        check(len(want) == 10 and len(chosen) == 10 and set(chosen) == want,
              f'selected terms {chosen} in place of {sorted(want)}')
        return chosen

    def selected(self, plan, axis):
        """The smallest and the largest exponent, and those on both sides of each switch: where
        the first and where the last node of the axis becomes sharp."""
        densities = self.spreads(plan, axis)
        zetas = [float(z) for z in plan.exponents]
        chosen = {0, len(zetas)-1}
        for rule in (FINE_STEPS, PANELS):
            for density in (min(densities), max(densities)):
                limit = (density/(math.sqrt(2)*rule[4]/100))**2
                k = sum(z < limit for z in zetas)
                chosen |= {k for k in (k-1, k) if 0 <= k < len(zetas)}
        return sorted(chosen)

    def places(self, plan, axis, low, number):
        """20 different places: the nuclei, the middle and both ends, next to the diagonal and
        far from it."""
        starts = [round(2*self.stride*float(plan.map(axis).u(c)))-low
                  for c in plan.map(axis).centers]
        rows = list(dict.fromkeys([starts[0], starts[-1]+3, number//2+7, 5, number-9]))
        result = [(r, r+d) for r in rows for d in (0, 1, 4)]
        result += [(starts[0], 11), (starts[0], number-4), (rows[1], number//5), (3, number-2)]
        result += [(r, r+d) for d in (2, 7) for r in rows]
        result = list(dict.fromkeys(result))[:20]
        check(len(result) == 20 and all(0 <= v < number for p in result for v in p),
              'places of the sample')
        return result

    def sample(self, name, strength, axis):
        """The fixed places, and the largest element by each of the rules. All rules are compared
        at all of them: the largest elements next to two equal nuclei can change places by a
        rounding."""
        axis, request = int(axis), self.system(name, strength)
        plan = self.plan(request, self.good([request.words()])[0])
        check(plan.sets.index(plan.sets[axis]) == axis, 'axis of its own')
        first, last = plan.sites[axis]
        low, number = 2*(self.stride*first-CUT), 2*self.stride*(last-first)+4*CUT+1
        chosen = self.covered(plan, axis, self.selected(plan, axis))
        exponents = [plan.exponents[k] for k in chosen]
        places = self.places(plan, axis, low, number)
        start = time.monotonic()

        def elements(rule):
            command = ['elements', axis, CUT, *rule, *self.given(exponents), len(places),
                       *(x for p in places for x in p)]
            t = Tokens(self.good([request.words(), command])[1])
            result = [self.element_row(t, number, len(places)) for _ in exponents]
            t.end()
            return result
        with ThreadPoolExecutor(len(RULES)) as pool:
            found = list(pool.map(elements, RULES))
        print(f'  probe {time.monotonic()-start:.0f} s', flush=True)
        start, words, tasks = time.monotonic(), spelled(plan.map(axis)), []
        data, due = [], 0
        for k, zeta, rows in zip(chosen, exponents, zip(*found), strict=True):
            tops = sorted({place for place, _, _ in rows})
            points = list(dict.fromkeys([(i, i) for i in tops]+places))
            due += len({*places, *((place, place) for place, _, _ in rows)})
            values = [[diagonal[i] if i == j else dict(zip(places, others))[i, j]
                       for i, j in points] for _, diagonal, others in rows]
            for _, diagonal, others in rows:  # both ways to print an element
                check(all(diagonal[i] == v for (i, j), v in zip(places, others) if i == j),
                      'diagonal of a factor')
            data.append((k, zeta, len(tops), points, values))
            tasks += [(words, self.stride, self.width, i+low, j+low, encode(zeta))
                      for i, j in points]
        panels = iter(self.pool(element_task, tasks, 5))
        mp.prec = 170
        kinds = [f'{name}: uncertainty of the panel / a quarter of the limit',
                 f'{name}: common error of the rules / limit/{COMMON}',
                 *(f'{name}: elements by rule {label}' for label in LABELS)]
        for k, zeta, tops, points, values in data:
            own = [next(panels) for _ in points]
            top = max(value for value, _ in own[:tops])
            worst = [mpf(0)]*len(RULES)
            for m, (value, doubt) in enumerate(own):
                limit = THETA*(value+top/number)
                within(kinds[0], doubt, limit/4)
                errors = [v[m]-value for v in values]
                within(kinds[1], self.shared(errors), limit/COMMON+doubt)
                for r, error in enumerate(errors):
                    within(kinds[2+r], error, limit)
                    worst[r] = max(worst[r], abs(error)/limit)
            print(f'  {name} {strength}, axis {axis}, term {k}, exponent {mp.nstr(zeta, 4)}: '
                  f'{len(points)} elements, {tops} of them largest by a rule; largest '
                  f'{mp.nstr(top, 5)}; error / limit '
                  + ', '.join(f'{a} {mp.nstr(b, 3)}' for a, b in zip(LABELS, worst)), flush=True)
        check(next(panels, None) is None, 'elements by panels')
        for kind in kinds:
            self.expect(kind, due)
        check(len(data) == 10 and due >= 200, 'coverage of the sample')
        print(f'  panels {time.monotonic()-start:.0f} s, {len(tasks)} elements', flush=True)
        self.finish('sample')

    @staticmethod
    def element_row(t, number, places):
        """One exponent of `elements`: the place of the largest element, the diagonal and the
        elements asked for. The kernel is positive, so the largest one is on the diagonal."""
        size, row, column, top = t.int(), t.int(), t.int(), t.number()
        check(size == number, 'products of an axis')
        diagonal = t.numbers(number)
        check(row == column == max(range(number), key=lambda i: diagonal[i]) and
              diagonal[row] == top, 'place of the largest element')
        return row, diagonal, t.numbers(places)

    # Small sets with arrays of three dimensions --------------------------------------------------

    def overlaps(self, cut):
        """For the distance of two sites on one axis the sums of c_m c_m' with the factor of the
        pair: S of the complete orbitals, of the kept and E of the omitted amplitudes; and for
        each m - m' the part of the kept ones."""
        f = one.Function(self.words, 100)
        taps = {m-f.half: math.ldexp(v, -f.bits) for m, v in enumerate(f.taps)}
        rate, result = 1/(4*(self.width[0]/self.width[1])**2), {}

        def at(shift):
            shift = abs(shift)
            if shift not in result:
                whole, omitted, kept = [], [], {d: [] for d in range(-13, 14)}
                for m, x in taps.items():
                    for d in range(-13, 14):
                        k = m-self.stride*shift+d
                        if k in taps:
                            term = x*taps[k]*math.exp(-rate*d*d)
                            whole.append(term)
                            if abs(m) <= cut and abs(k) <= cut:
                                kept[d].append(term)
                            if abs(m) > cut and abs(k) > cut:
                                omitted.append(term)
                kept = {d: math.fsum(v) for d, v in kept.items()}
                result[shift] = math.fsum(whole), math.fsum(kept.values()), \
                    math.fsum(omitted), kept
            return result[shift]
        return at

    def orbital_checks(self, x, densities, vectors, shape):
        """The norms t of GPB-EQ-113 and the charges, from the amplitudes of the line. If pairs
        are left out, the charge is a sum over the kept m - m' of products of the axes."""
        place = [(i, j, k) for k in range(shape[2]) for j in range(shape[1])
                 for i in range(shape[0])]
        lost, charges, norms = iter(x['lost-norm']), iter(x['charge']), iter(x['square'])
        squares = iter(x['vector'])

        def form(at, kinds, a, b):
            return math.fsum(float(p*q)*math.prod(at(i[s]-j[s])[kinds[s]] for s in range(3))
                             for i, p in zip(place, a) for j, q in zip(place, b))
        for kind, cut, square in densities:
            at = self.overlaps(cut)
            for k in range(len(vectors)) if kind == 'sum' else sorted(set(kind)):
                c = vectors[k]
                own = sum(math.sqrt(max(form(at, kinds, c, c), 0.))
                          for kinds in ((2, 0, 0), (1, 2, 0), (1, 1, 2)))
                within('norms of the omitted amplitudes', next(lost)-own,
                       mpf(2)**-20*own+mpf(2)**-46)
                own = math.fsum(float(p*q)*math.prod(at(i[s]-j[s])[3][0] for s in range(3))
                                for i, p in zip(place, c) for j, q in zip(place, c))
                within('norm of the amplitudes', next(norms)*x['volume'][0]-own, STORED*own)
                within('norm of the vector', next(squares)-mp.fsum(v*v for v in c), STORED*own)
            pairs = [(v, v) for v in vectors] if kind == 'sum' else \
                [(vectors[kind[0]], vectors[kind[1]])]
            if square >= PAIRS:
                own = math.fsum(form(at, (1, 1, 1), a, b) for a, b in pairs)
            else:
                reach = range(-math.isqrt(square), math.isqrt(square)+1)
                kept = [d for d in itertools.product(reach, repeat=3)
                        if sum(v*v for v in d) <= square]

                def part(i, j):
                    rows = [at(i[s]-j[s])[3] for s in range(3)]
                    signs = [1 if i[s] >= j[s] else -1 for s in range(3)]
                    return math.fsum(math.prod(rows[s][signs[s]*d[s]] for s in range(3))
                                     for d in kept)
                own = math.fsum(float(p*q)*part(i, j) for a, b in pairs
                                for i, p in zip(place, a) for j, q in zip(place, b))
            size = math.fsum(abs(float(p*q)) for a, b in pairs for p in a for q in b)
            within('charge of the pair density', next(charges)-own, 2.**-44*size)
        for rest in lost, charges, norms, squares:
            check(next(rest, None) is None, 'orbitals of the densities')
        number = sum(len(vectors) if kind == 'sum' else len(set(kind)) for kind, *_ in densities)
        for label in ('norms of the omitted amplitudes', 'norm of the amplitudes',
                      'norm of the vector'):
            self.expect(label, number)
        self.expect('charge of the pair density', len(densities))

    def contractions(self, label, cut, square, vectors, rules):
        """Arrays of three dimensions against products of the integrals of three axes, with the
        same cut, term by term; and the samples of the density against the same products."""
        kinds = [('sum',), ((0, 1),), ((0, 0), (1, 1)), ('sum', (0, 1))]
        plan = yield
        plan, rows = yield [
            self.give(vectors),
            *(self.axis_words(axis, cut, rule) for rule in rules for axis in range(3)),
            *(share_words([(k, cut, square) for k in kind], 0, rules) for kind in kinds),
            sampled_words('sum', cut, square, 0, plan.exponents[::2])]
        rows, shape, terms = rows[1:], plan.shape, len(plan.weights)
        sides = [[self.axis_integrals(rows[3*m+s], terms, shape[s]) for s in range(3)]
                 for m, _ in enumerate(rules)]
        rows = rows[3*len(rules):]
        for k, kind in enumerate(kinds):
            densities = [(d, cut, square) for d in kind]
            x = self.answer(rows[k], plan, densities, len(vectors), 0, runs=len(rules))
            for m, side in enumerate(sides):
                own, size = product_form(side, spread(vectors, shape, kind[0]),
                                         spread(vectors, shape, kind[-1]))
                for value, a, b in zip(x['term'][m], own, size, strict=True):
                    within(f'{label}: contraction against products of axes / 2^-44 of its size',
                           value-a, mpf(2)**-44*b)
            if k == 0:  # every other term
                y = self.samples(rows[len(kinds)], len(plan.exponents[::2]))
                for value, a, b in zip(y['sampled-term'], own[::2], size[::2], strict=True):
                    within(f'{label}: samples of the density against products of axes',
                           value-a, SAMPLED*b)
            self.orbital_checks(x, densities, vectors, shape)
        self.expect(f'{label}: contraction against products of axes / 2^-44 of its size',
                    len(kinds)*len(rules)*terms)
        self.expect(f'{label}: samples of the density against products of axes', (terms+1)//2)
        self.finish('contraction')

    @staticmethod
    def give(vectors):
        return ['give', len(vectors), *(encode(x) for v in vectors for x in v)]

    def severe_cuts(self, label, cuts, rule, reference, vectors, quotient):
        """GPB-EQ-113 for cuts that change the integrals a lot, for a given short sum. The
        complete value has all amplitudes with |m| <= `reference`; what they leave out has its
        own small bound. The largest quotient of change and bound must reach `quotient`, and a
        bound without one of its terms must fail."""
        plan = yield
        plan, rows = yield [self.give(vectors),
                            *(self.axis_words(axis, reference, rule) for axis in range(3)),
                            *(share_words(d, 0, [rule]) for d in cuts)]
        shape = plan.shape
        sides = [self.axis_integrals(rows[1+s], len(plan.weights), shape[s]) for s in range(3)]
        top, best, seen = kernel_top(plan.exponents, plan.weights), {}, set()
        norms = {}
        beyond = self.overlaps(reference)(0)[2] if reference < ALL else 0.
        for densities, row in zip(cuts, rows[4:], strict=True):
            x = self.answer(row, plan, densities, len(vectors), 0, runs=1)
            whole, size = (weighted(plan.exact, v) for v in product_form(
                sides, spread(vectors, shape, densities[0][0]),
                spread(vectors, shape, densities[-1][0])))
            change = abs(x['complete'][0]-whole)
            bound, _ = cut_bound(x, densities, len(vectors), top)
            # Amplitudes beyond the reference, by a wide margin.
            rest = 64*math.sqrt(max(beyond, 0.))*size
            within(f'{label}: change by a cut / GPB-EQ-113', change, bound+rest)
            self.orbital_checks(x, densities, vectors, shape)
            severe = [d[1] < 6 or d[2] < 36 for d in densities]
            family = 'pairs' if any(d[2] < 36 for d in densities) else 'amplitudes'
            key = family, tuple(severe) if len(severe) == 2 else 'both legs'
            best[key] = max(best.get(key, 0), change/bound)
            norm = max(a/mp.sqrt(b) for a, b in zip(
                (mp.sqrt(v*x['volume'][0]) for v in x['square']), x['vector']))
            norms.setdefault(min(d[1] for d in densities), []).append(norm)
            print(f'  {label}: {densities}: integral {mp.nstr(whole, 8)}, change '
                  f'{mp.nstr(change, 5)}, GPB-EQ-113 {mp.nstr(bound, 5)}, |F| {mp.nstr(norm, 4)}',
                  flush=True)
            # What a wrong bound would say.
            wrong = {'pairs': family == 'pairs'}
            if len(severe) == 2 and severe[0] != severe[1]:
                wrong['first' if severe[0] else 'second'] = True
            for name, applies in wrong.items():
                if applies:
                    short, _ = cut_bound(x, densities, len(vectors), top, (name,))
                    if change > short+rest:
                        seen.add(name)
        print(f'  {label}: largest change / bound:', {
            str(k): float(mp.nstr(v, 3)) for k, v in best.items()}, 'largest r S(r)',
              mp.nstr(top, 4))
        check(seen == {'pairs', 'first', 'second'}, f'{label}: the test would only see {seen}')
        check(max(norms[min(norms)]) > mpf('1.1')*max(norms[max(norms)]),
              f'{label}: no cut raises the norm')
        check(max(best.values()) >= quotient, f'{label}: the bound is too wide to be tested')
        self.expect(f'{label}: change by a cut / GPB-EQ-113', len(cuts))
        self.finish('cuts')

    def folds(self, label, cut, square, vectors, rules):
        """Folded against complete arrays, for orbitals that are even in x and y."""
        kinds = [('sum',), ((0, 0),), ((0, 1),), ((0, 1), 'sum')]
        plan = yield
        plan, rows = yield [self.give(vectors), *(
            share_words([(k, cut, square) for k in kind], even, rules, rules[:1])
            for kind in kinds for even in (0, 1)),
            sampled_words((0, 1), cut, square, 1, plan.exponents[1::2])]
        rows = rows[1:]
        for k, kind in enumerate(kinds):
            plain, half = (self.answer(rows[2*k+even], plan, [(d, cut, square) for d in kind],
                                       len(vectors), even, len(rules), 1) for even in (0, 1))
            if kind == ((0, 1),):
                signed = plain
            for run in plain['term']:  # the absolute terms contain those of the integral
                check(all(abs(a) <= ENLARGED*b for a, b in zip(run, plain['size-term'][0],
                                                              strict=True)), 'absolute terms')
            for key in 'complete', 'size', 'charge', 'square':
                for a, b in zip(plain[key], half[key], strict=True):
                    size = plain['size'][0] if key != 'square' else a
                    within(f'{label}: folded against complete arrays, {key}', a-b,
                           mpf(2)**-44*(size+(1 if key == 'charge' else 0)))
        # The absolute terms of a density with both signs are much larger than the integral.
        check(signed['size'][0] > mpf('1.2')*abs(signed['complete'][0]),
              f'{label}: signed terms in I+')
        y = self.samples(rows[-1], len(plan.exponents[1::2]))
        for value, a, b in zip(y['sampled-term'], signed['term'][0][1::2],
                               signed['size-term'][0][1::2], strict=True):
            within(f'{label}: samples of an even density against complete arrays', value-a,
                   SAMPLED*b)
        number = {'complete': 4*len(rules), 'size': 4, 'charge': 5, 'square': 9}
        for key, n in number.items():
            self.expect(f'{label}: folded against complete arrays, {key}', n)
        self.expect(f'{label}: samples of an even density against complete arrays',
                    len(plan.weights)//2)
        self.finish('folding')

    def mirrored(self, v, shape):
        """Even in x and y, exactly."""
        nx, ny, nz = shape
        return [one.rounded(mp.fsum(v[(i if s else nx-1-i)+nx*((j if t else ny-1-j)+ny*k)]
                                    for s in (0, 1) for t in (0, 1)), 53)
                for k in range(nz) for j in range(ny) for i in range(nx)]

    def contraction(self, name):
        """The contraction with all 95 terms, amplitudes |m| <= 24, on S, and on the maps of G
        with another number of sites on each axis, so that no two axes can be exchanged."""
        sites = ((-1, 1),)*3 if name == 'S' else ((-1, 1), (-1, 0), (-1, 2))
        number = math.prod(last-first+1 for first, last in sites)
        vectors = [self.vector(number, 3) for _ in range(2)]
        parts = [self.contractions(name, 24, PAIRS, vectors, (STEPS, PANELS))]
        if name == 'S':
            even = [self.mirrored(v, (3, 3, 3)) for v in vectors]
            parts.append(self.folds(name, 24, PAIRS, even, (STEPS, PANELS)))
        self.batch(self.small_set(name, sites), None, *parts)

    @staticmethod
    def smooth(shape):
        """Three orbitals without fast changes: near the center, away from it, and one that is
        odd in x."""
        result = []
        for m in range(3):
            result.append([one.rounded(mp.exp(-((i-1)**2+(j-1)**2+(k-shape[2]//2)**2)*mpf(3)/(
                4+4*m))*((i-1) if m == 2 else 1)*(1+mpf(i+2*j-k)/16), 53)
                for k in range(shape[2]) for j in range(shape[1]) for i in range(shape[0])])
        return result

    def given_sum(self):
        names = sorted(self.stored()['panels'], key=int)
        return ['sum', len(names), *(self.stored()['panels'][k]['exponent'] for k in names),
                len(WEIGHTS), *WEIGHTS]

    def stored(self):
        return json.loads(Path(self.arguments.stored).read_text())['He 5, 53']

    def cuts(self, name):
        """Severe cuts against all stored amplitudes, a given sum of six terms."""
        cases = []
        for a, b in (('sum', 'sum'), ((0, 1), (0, 1)), ((0, 0), (1, 1)), ((0, 1), 'sum')):
            for one_, other in (((3, 144), (24, 144)), ((24, 4), (24, 144)), ((3, 144), (3, 144)),
                                ((6, 144), (6, 144)), ((24, 4), (24, 4)), ((24, 144), (24, 144)),
                                ((3, 4), (6, 144)), ((24, 6), (24, 144))):
                cases.append([(a, *one_), (b, *other)])
                if one_ != other:
                    cases.append([(a, *other), (b, *one_)])
        cases += [[(k, *c)] for k in ('sum', (0, 0), (0, 1))
                  for c in ((3, 144), (24, 4), (6, 144), (24, 144))]
        check(len(cases) == 60, 'number of the cuts')
        self.batch(self.small_set(name), self.given_sum(),
                   self.severe_cuts(name, cases, STEPS, ALL, self.smooth((3, 3, 3)), 0.05))

    def small(self):
        """The default test: 18 functions, one map, other sites on z, six given terms, pair
        factors from the stored panels of G1. The one-body factors serve only bounds here, so 10
        bits are enough for them."""
        shape = 3, 3, 2
        vectors = [self.vector(18, 3) for _ in range(2)]
        self.batch(
            self.small_request(10), self.given_sum(),
            self.contractions('small', 4, PAIRS, vectors, (STEPS,)),
            self.folds('small', 4, PAIRS, [self.mirrored(v, shape) for v in vectors], (STEPS,)),
            self.severe_cuts('small', [
                [('sum', 3, 144)], [((0, 1), 3, 144)], [((0, 0), 3, 144), ((1, 1), 6, 144)],
                [((0, 0), 6, 144), ((1, 1), 3, 144)], [((0, 0), 6, 4)],
                [((0, 1), 6, 4), ('sum', 6, 144)]], STEPS, 24, self.smooth(shape), 0.05),
            self.small_factors(), self.small_nodes(), self.small_rule(vectors, True),
            self.positions())

    def rules(self):
        """A default test as well: the rules for a verdict, the bound of the cuts, records and
        answers on made-up numbers, and the roundings on one site."""
        verdicts()
        self.finish('verdicts')
        made_up_bound()
        self.expect('GPB-EQ-113 on made-up numbers', 4)
        self.expect('mixed difference of GPB-EQ-113', 1)
        self.expect('excess of I+ on made-up numbers', 2)
        self.finish('bound')
        self.record_rules()
        self.finish('records')
        self.batch(self.small_request(10), self.given_sum(), self.answers())
        self.refusals()
        self.site()

    def positions(self):
        """The difference of two positions keeps what the first of two numbers cannot hold: 1 and
        1 + 2^-55 are the same in binary64. Without binary128 the next number is 1 + 2^-52."""
        k = 55 if self.arguments.wide > 53 else 52
        yield
        _, rows = yield [['split', k]]
        high, ahead, back = map(decode, rows[0])
        check(high == (1 if k == 55 else 1+mpf(2)**-52), 'first part of a position')
        check(ahead == mpf(2)**-k and back == -ahead, 'difference of two positions')
        self.finish('positions')

    def answers(self):
        """Evaluations with a changed answer: every change of the fields has to be refused."""
        plan = yield
        density = [('sum', 1, PAIRS)]
        vectors = [[mpf(1)/4]*18, [mpf(k-8)/32 for k in range(18)]]
        cuts = 2, 0
        single = [[mpf(k == place) for k in range(18)] for place in (0+3*(1+3*1), 1+3*(1+3*0))]
        plan, rows = yield [self.give(vectors), share_words(density, 0, [STEPS], [STEPS]),
                            self.give(single),
                            *(share_words([((0, 1), cut, PAIRS)], 0, [], [STEPS]) for cut in cuts)]
        # The fields of the diagonal rule are made up; the count is 3+3+6*2+8 and two for each leg.
        row = [*rows[1], *(w for name in ('diagonal', 'weights', 'interaction', 'action', 'next',
                                          'next-charge', 'outward', 'outward-charge')
                           for w in (name, '1p-20')), 'roundings', '30', 'ms-diagonal', '1']

        def judged(row):
            return self.outcome(lambda: self.answer(row, plan, density, 2, 0, 1, 1, 'own'))

        def changed(name, value):
            k = row.index(name)
            return row[:k+1]+[value]+row[k+2:]
        check((found := judged(row)) == 'passed', f'answer as it is: {found}')
        place = {name: row.index(name) for name in row[::2]}
        signed = {'diagonal', 'next', 'next-charge', 'outward', 'outward-charge', 'charge', 'term'}
        for name, k in place.items():  # each field missing, twice, without its number
            for label, other in (('missing', row[:k]+row[k+2:]), ('twice', row[:k+2]+row[k:]),
                                 ('no number', row[:k+1]+row[k+2:]),
                                 ('another name', row[:k]+[name+'-x']+row[k+1:])):
                check(judged(other) != 'passed', f'answer with {name} {label}')
            values = ['nan', 'inf', '1.5', '0x1', '', '1p0' if name[:3] == 'ms-' else '1']
            if name not in signed:
                whole = name[:3] == 'ms-' or name in ('path', 'roundings')
                values.append('-1' if whole else '-1p3')
            for value in values:
                check(judged(changed(name, value)) != 'passed', f'{name} {value} accepted')
            if name in ('weights', 'interaction', 'action', 'size', 'size-term', 'size-charge',
                        'square', 'vector', 'kinetic', 'metric', 'path', 'omitted-pairs', 'volume',
                        'kernel-zero', 'kinetic-error'):
                zero = '0' if name == 'path' else '0p0'
                check(judged(changed(name, zero)) != 'passed', f'{name} zero accepted')
        for name in 'term', 'size-term', 'complete', 'size', 'volume', 'kernel-zero', \
                'omitted-pairs':
            old = decode(row[place[name]+1])
            check(judged(changed(name, encode(old*(1+mpf(2)**-26)))) != 'passed',
                  f'{name}: a change by 2^-26')
        check(judged([*row, 'more', '1p0']) != 'passed', 'another field')
        # Single functions: the charge of the absolute amplitudes is a product of the axes. With one
        # amplitude for each function most pairs m, m' have no element.
        falls = [math.exp(-d*d*self.width[1]**2/(4*self.width[0]**2)) for d in range(20)]
        taps = [abs(float(decode(w))) for w in self.words[-self.half-1:]][:5]
        for cut, row in zip(cuts, rows[3:], strict=True):
            x = self.answer(row, plan, [((0, 1), cut, PAIRS)], 2, 0, 0, 1)
            own, reach = 1., range(-cut, cut+1)
            for shift in (1, 0, 1):  # the sites (0, 1, 1) and (1, 1, 0)
                own *= math.fsum(taps[abs(m)]*taps[abs(k)]*falls[abs(self.stride*shift+m-k)]
                                 for m in reach for k in reach)
            within('charge of the absolute amplitudes', x['size-charge'][0]-own, STORED*own)
        self.expect('charge of the absolute amplitudes', len(cuts))
        self.finish('answers')

    def refusals(self):
        """Orbitals of another plan, none at all and an empty grid are refused. A cut beyond the
        stored amplitudes is the same as all of them, also at nodes that are farther away."""
        def sampled(cut, margin, even):
            return ['sampled', 1, 'sum', cut, PAIRS, even, 1, margin, 1, '1p0']
        plan, some = self.small_request(10).words(), self.give([[mpf(1)]*18])
        single = Request(53, [(2, ('0', '0', '0'))], sites=((0, 0),)*3, sums=FULL_SUM, more=(1, 0),
                         bits=10).words()
        users = [sampled(4, 3, 0), share_words([('sum', 4, PAIRS)], 0, [STEPS]), ['rule', 1, 'sum'],
                 ['two', 4, *STEPS]]
        far = self.half//self.stride-2  # nodes to so many sites need more than the last amplitude
        rows = self.run([plan, *users, some, users[0], plan, *users, single, self.give([[mpf(1)]]),
                         sampled(1, 0, 0), sampled(self.half, far, 1), sampled(ALL, far, 1)])
        last = len(users)
        for row in (*rows[1:last+1], *rows[last+4:2*last+4]):
            check('No orbitals of this plan' in ' '.join(row), f'accepted: {row[:3]}')
        check('error' not in rows[last+2], 'samples refused')
        check('No nodes for the samples' in ' '.join(rows[-3]), 'empty grid accepted')
        whole, more = (self.samples(row[1:], 1) for row in rows[-2:])
        check({**whole, 'ms-sampled': 0} == {**more, 'ms-sampled': 0}, 'cut beyond the amplitudes')
        self.finish('refusals')

    def outcome(self, action):
        """What an action ends with. Its comparisons do not count."""
        kept = dict(COUNT), dict(self.due), list(self.parts), dict(WORST)
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                action()
        except Unresolved:
            return 'unresolved'
        except AssertionError as fault:
            return str(fault).split(':')[0]
        finally:
            for target, old in ((COUNT, kept[0]), (WORST, kept[3])):
                target.clear()
                target.update(old)
            self.due, self.parts = kept[1], kept[2]
        return 'passed'

    def record_rules(self):
        """Made-up evaluations and records: what passes, what is a fault, what is unresolved."""
        m = mpf('1e-3')

        def judged(which=None, **changes):
            found = {k: {'digest': 7, 'difference': m/100, 'parts': {'a': m/2000, 'b': m/2000},
                         'next': m*(-1)**s, 'outward': 9*m if k == 'sum' else m}
                     for s, k in enumerate(evaluations(2))}
            for k in found if which is None else [which]:
                found[k].update(changes)
            return self.outcome(lambda: self.judge('made up', found, 2))
        for got, want in (
                (judged(), 'passed'), (judged((0, 0), digest=8), 'orbitals of the integrals'),
                (judged('sum', difference=m/2), 'made up'),
                (judged((0, 1), difference=-m/2), 'made up'),
                (judged((1, 1), parts={'a': m/2, 'b': m/2000}), 'made up'),
                (judged((1, 1), parts={'a': mpf('nan'), 'b': m/2000}), 'unresolved'),
                (judged((1, 1), parts={'b': m/2000}), 'parts of the uncertainty'),
                (judged('sum', outward=2*m), 'gate with the weights of the farther site'),
                (judged(next=m/100), 'weights of the next site not seen')):
            check(got == want, f'made-up evaluation: {got} in place of {want}')
        good = {'seconds': 10., 'GiB': 1.}
        for change, want in (({}, 'passed'), ({'seconds': SECONDS, 'GiB': MEMORY}, 'passed'),
                             ({'seconds': SECONDS+1e-4}, 'unresolved'),
                             ({'GiB': MEMORY+2**-20}, 'unresolved'), ({'GiB': math.nan}, 'GiB'),
                             ({'GiB': '1'}, 'GiB'), ({'seconds': -1}, 'seconds'),
                             ({'seconds': True}, 'seconds')):
            got = self.outcome(lambda: self.resources({**good, **change}))
            check(got == want, f'resources {change}: {got}')
        with tempfile.TemporaryDirectory() as folder:
            records, key = Records(folder, self.records.sources), {'question': [1, '0.28']}
            for text in '{"a": NaN}', '{"a": Infinity}', '{"a": 1, "a": 1}', '{"a": 1':
                try:
                    strict(text)
                except ValueError:
                    continue
                raise AssertionError(f'accepted {text}')

            def read(name='passed-a', key=key, use=records):
                return self.outcome(lambda: use.read(name, key, lambda c: check(
                    c in ({'v': 1}, {'v': 2}), 'content')))

            def altered(change):
                records.write('passed-a', key, {'v': 1})
                text = change(records.path('passed-a').read_text())
                records.path('passed-a').write_text(text)
                return read()

            def renewed(**changes):
                """A record that is consistent in itself."""
                body = {'origin': records.origin, 'run': records.run, 'key': key,
                        'content': {'v': 1}, **changes}
                records.install('passed-a', {**body, 'digest': records.digest(body)})
                return read()
            check(self.outcome(records.open) == 'unresolved', 'records without a run')
            records.begin()
            results = {'missing': read(), 'as it is': altered(lambda s: s)}
            check(results == {'missing': 'unresolved', 'as it is': 'passed'}, f'records {results}')
            results = {
                'changed': altered(lambda s: s.replace('"v": 1', '"v": 2')),
                'cut off': altered(lambda s: s[:len(s)//2]), 'empty': altered(lambda s: ''),
                'nan': altered(lambda s: s.replace('"v": 1', '"v": NaN')),
                'twice': altered(lambda s: s.replace('"v": 1', '"v": 1, "v": 1')),
                'no digest': altered(lambda s: s.replace('"digest"', '"other"')),
                'question': renewed(key={'question': [1, '0.35']}),
                'programs': renewed(origin='0'*64), 'run': renewed(run='0'*32),
                'content': renewed(content={'v': 1, 'w': 1}), 'null': renewed(content=None)}
            check(set(results.values()) == {'unresolved'}, f'records {results}')
            check(renewed() == 'passed', 'record as it is')
            other = Records(folder, self.records.sources)
            other.begin()  # a later run removes the old records and refuses the old writers
            check(read(use=other) == 'unresolved' and not records.path('passed-a').exists(),
                  'later run')
            check(self.outcome(lambda: records.write('passed-a', key, {'v': 1})) == 'unresolved' and
                  not records.path('passed-a').exists(), 'writer of an earlier run')
            check(not list(Path(folder).glob('*.part')), 'parts of records')
            kept, self.records = self.records, other
            self.completions()
            self.records = kept

    def completions(self):
        """Data without a completed test are no evidence, whatever is the reason."""
        group, question, name = 'share:made-up', {'question': 1}, 'passed-share-made-up'

        def good():
            self.parts = self.needed(group)
            return question, [1]

        def short():
            self.parts = self.needed(group)[:-1]
            return question, [1]

        def fault():
            raise AssertionError('fault')

        def attempt(work, seconds=0):
            """What the test ends with, and what a reader of its data makes of it."""
            self.share = lambda _: work()
            return self.outcome(lambda: self.perform(group, time.monotonic()-seconds)), read()

        def read(question=question, group=group):
            return self.outcome(lambda: self.evidence(group, question, lambda data: check(
                data == [1], 'data')))
        lost = 'unresolved'
        check(read() == lost, 'data of a test that did not run')
        for work, seconds, want in (
                (good, 0, ('passed', 'passed')), (fault, 0, ('fault', lost)),
                (good, 0, ('passed', 'passed')), (good, SECONDS+1e-4, (lost, lost)),
                (good, 0, ('passed', 'passed')), (short, 0, (group.split(':')[0], lost)),
                (lambda: (good(), None)[1], 0, ('data', lost)),
                (lambda: (good()[0], [2]), 0, ('passed', lost)), (good, 0, ('passed', 'passed'))):
            check((got := attempt(work, seconds)) == want, f'completion: {got} in place of {want}')
        check(read({'question': 2}) == read(group='share:other') == lost, 'other data accepted')
        content = {'parts': self.needed(group), 'seconds': 1., 'GiB': 1., 'data': [1]}
        for change, want in (({}, 'passed'), ({'seconds': SECONDS+1e-4}, lost),
                             ({'data': None}, lost), ({'GiB': MEMORY+2**-20}, lost),
                             ({'parts': ['plan']}, lost), ({'more': 1}, lost)):
            self.records.write(name, self.record(group, question)[1], {**content, **change})
            check((got := read()) == want, f'completion with {change}: {got}')
        for part in content:
            self.records.write(name, self.record(group, question)[1],
                               {k: v for k, v in content.items() if k != part})
            check(read() == lost, f'completion without {part}')
        del self.share
        count = max(self.arguments.workers, 3)
        check(self.memory('sample:x', 5, 2**20) == count+5/2**20 and
              self.memory('two', 5, 2**20) == self.arguments.workers+5/2**20, 'memory of a test')

    def small_request(self, bits=None):
        return Request(53, [(2, ('0', '0', '0'))], sites=((-1, 1), (-1, 1), (0, 1)),
                       sums=FULL_SUM, more=(1, 0), bits=bits)

    def rule(self):
        """The part of the default test on the diagonal rule with the pair factors of
        production."""
        self.batch(self.small_request(), self.given_sum(),
                   self.small_rule([self.vector(18, 3) for _ in range(2)], False))

    def small_nodes(self):
        """The map at every node of the small set, in the accuracy of the build."""
        exponents = [decode(self.stored()['panels'][k]['exponent']) for k in ('62', '93')]
        command = ['nodes', 2, 4, *STEPS, *self.given(exponents), 97]
        yield
        plan, rows = yield [command]
        self.node_checks(plan, command, rows[0], 260, 60 if self.arguments.wide > 53 else 44)
        mp.prec = 170
        self.finish('nodes')

    def small_factors(self):
        """Elements of the factors against panels in binary64."""
        axis, cut = 2, 4
        first, last = 0, 1
        low, number = 2*(self.stride*first-cut), 2*self.stride*(last-first)+4*cut+1
        places = [(8, 8), (8, 9), (8, 13), (3, 16), (number-2, number-1)]
        exponents = [x['exponent'] for _, x in sorted(self.stored()['panels'].items(),
                                                      key=lambda item: int(item[0]))]
        yield
        plan, rows = yield [['elements', axis, cut, *rule, len(exponents), *exponents,
                             len(places), *(x for p in places for x in p)]
                            for rule in (STEPS, PANELS)]
        check(plan.sites[axis] == (first, last) and
              list(map(encode, plan.exponents)) == exponents, 'plan of the small set')
        panels = FloatElements(plan.map(axis), self.stride, self.width)
        tokens = [Tokens(row) for row in rows]
        for zeta in map(float, plan.exponents):
            found = [self.element_row(t, number, len(places)) for t in tokens]
            own = [panels.element(a+low, b+low, zeta) for a, b in places]
            tops = {place: panels.element(place+low, place+low, zeta) for place, _, _ in found}
            top = max(tops.values())
            for place, diagonal, values in found:
                for value, want in zip([diagonal[place], *values], [tops[place], *own],
                                       strict=True):
                    within('small: elements of the factors against panels', value-want,
                           THETA*(want+top/number))
        for t in tokens:
            t.end()
        self.expect('small: elements of the factors against panels',
                    len(exponents)*2*(1+len(places)))
        self.finish('elements')

    def small_rule(self, vectors, given):
        """The diagonal rule against the stored panels of G1, and GPB-EQ-009 from its definition
        with integrals of two different densities. The factors of the rule are `given`, that is
        the stored panels rounded once, or those of production."""
        kinds = ['sum', (0, 0), (0, 1), (1, 1)]
        blocks = [((0, 0), (0, 0)), ((0, 0), (1, 1)), ((1, 1), (0, 0)), ((1, 1), (1, 1))]
        single = [[(k, 4, PAIRS)] for k in kinds]
        double = [[(a, 4, PAIRS), (b, 4, PAIRS)] for a, b in blocks]
        case = self.stored()
        first, last = map(int, case['request'].split()[-2:])
        take = iter(case['request'].split())
        mapping = mapped(' '.join(next(take) for _ in range(len(case['request'].split())-2)))
        if given:
            weights = [mpf(k)/2**20 for k in GIVEN_WEIGHTS]
        else:
            with mp.workprec(mp.prec):
                weights, doubt = one.Reference(self.words, 53, mapping, -1, 1).weights()
            within('uncertainty of the weights', doubt, mpf(2)**-44)
        matrices = [[lengthen(v) for v in case['panels'][k]['values']]
                    for k in sorted(case['panels'], key=int)]

        def pair(m, a, b):
            i, k = sorted((a-first, b-first))
            return m[k*(k+1)//2+i]
        inject = ['inject']
        for sites in ((-1, 0, 1), (0, 1)):  # the two distinct axes
            inject += self.given([one.rounded(weights[a+1], 53) for a in sites])
            inject += self.given([one.rounded(pair(m, a, b), 53)
                                  for m in matrices for b in sites for a in sites])
        yield
        plan, rows = yield [self.give(vectors), inject if given else ['pairs'],
                            *(share_words(d, 0, [STEPS]) for d in single+double)]
        found = [self.answer(row, plan, d, 2, 0, runs=1, rule='given' if given else 'own')
                 for row, d in zip(rows[2:], single+double, strict=True)]
        check((first, last) == (-2, 2) and spelled(plan.map(0)) == spelled(mapping) and
              plan.sets == [0, 0, 1], 'map of the stored panels')
        sites = [range(first, last+1) for first, last in plan.sites]
        place = [(i, j, k) for k in sites[2] for j in sites[1] for i in sites[0]]
        w = [mp.fprod(weights[s+1] for s in p) for p in place]

        def element(p, q):
            total = mpf(0)
            for omega, m in zip(plan.weights, matrices, strict=True):
                for a, b in zip(p, q):
                    omega = omega*pair(m, a, b)
                total += omega
            return total
        v = [[element(p, q)/(w[i]*w[j]) for j, q in enumerate(place)]
             for i, p in enumerate(place)]

        def charges(kind):
            pairs = [(x, x) for x in vectors] if kind == 'sum' else \
                [(vectors[kind[0]], vectors[kind[1]])]
            return [mp.fsum(a[i]*b[i] for a, b in pairs) for i in range(len(place))]
        for x, densities in zip(found, single+double, strict=True):
            a, b = charges(densities[0][0]), charges(densities[-1][0])
            own = mp.fsum(a[i]*b[j]*v[i][j] for i in range(len(a)) for j in range(len(b)))
            size = mp.fsum(abs(a[i]*b[j])*v[i][j] for i in range(len(a)) for j in range(len(b)))
            within('small: diagonal rule against stored panels / 2^-36 of its size',
                   x['diagonal'][0]-own, mpf(2)**-36*size)
        difference = {k: x['diagonal'][0]-x['complete'][0] for k, x in zip(kinds, found)}
        both = {k: x['diagonal'][0]-x['complete'][0] for k, x in zip(blocks, found[len(kinds):])}
        want = 2*mp.fsum(both.values())-difference[0, 0]-2*difference[0, 1]-difference[1, 1]
        size = mp.fsum(abs(x['complete'][0])+abs(x['diagonal'][0]) for x in found)
        within('small: GPB-EQ-009 from one density and from all pairs',
               combine(difference, 2)[2]-want, mpf(2)**-44*size)
        check(abs(want) > mpf(2)**-20*size, 'small: the two rules agree by chance')
        self.expect('small: diagonal rule against stored panels / 2^-36 of its size', len(found))
        self.expect('small: GPB-EQ-009 from one density and from all pairs', 1)
        if not given:
            self.expect('uncertainty of the weights', 1)
        self.finish('diagonal rule')

    # Roundings of the charges --------------------------------------------------------------------

    def site(self):
        """One function on each axis and one term. With the numbers UNLUCKY nearly every rounding
        is as large as it can be and all have the same sign: the error exceeds the bound with the
        roundings of the charge counted on one leg."""
        request = Request(53, [(1, ('0.125', '-0.25', '0.5'))], sites=((0, 0),)*3, sums=FULL_SUM,
                          more=(2, 0), bits=10)
        numbers = [1+mpf(k)*self.eps*2 for k in UNLUCKY]
        weights, pairs, omega, c = numbers[:3], numbers[3:6], numbers[6], numbers[7:]
        tiny, small = mpf(2)**-500, mpf(2)**-520

        def inject(weights, pairs):
            return ['inject', *(x for t in zip(weights, pairs) for v in t
                                for x in self.given([v]))]
        # A product of the factors that vanishes is in the allowance; a charge below the normal
        # range is refused.
        rows = self.run([request.words(), ['sum', 1, '1p0', 1, encode(omega)], ['prepare'],
                         inject(weights, pairs), self.give([[v] for v in c]),
                         ['rule', 1, 'sum'], ['rule', 1, 'product', 0, 1],
                         inject(weights, [tiny]*3), self.give([[mpf(1)]]), ['rule', 1, 'sum'],
                         self.give([[small]]), ['rule', 1, 'sum']])
        check(not any('error' in row for row in rows[:-1]), 'site: refused')
        lost, refused = rows[9], rows[11]
        check('Charge below the normal range' in ' '.join(refused), 'site: lost charge accepted')
        mp.prec = 1000
        names = dict.fromkeys(('diagonal', 'one-charge', 'one-image', 'weights', 'interaction',
                               'action', 'roundings'), 1)
        for row, q, charge in ((rows[5][1:], c[0]**2+c[1]**2, 2), (rows[6][1:], c[0]*c[1], 1)):
            x = {k: v[0] for k, v in fields('`rule`', row, names).items()}
            exact = q**2*omega*mp.fprod(pairs)/mp.fprod(weights)**2
            error = abs(x['one-charge']*x['one-image']-exact)
            check(x['roundings'] == 11+2*charge, 'site: count of the roundings')
            within(f'site: error of {"a sum of two squares" if charge == 2 else "one product"} '
                   '/ GPB-EQ-111', error, x['action'])
            nu = 11+charge  # the roundings of one leg
            short = nu*self.eps/(1-2*nu*self.eps)*exact
            print(f'  site: error {mp.nstr(error/exact/self.eps, 6)} roundings, counted '
                  f'{x["roundings"]}; with the charge on one leg {nu}')
            if charge == 2:
                check(error > short, 'site: the error does not exceed the smaller count')
        x = {k: v[0] for k, v in fields('`rule`', lost[1:], names).items()}
        check(x['diagonal'] == 0 and x['action'] > 0, 'site: allowance for underflow')
        within('site: lost product / its allowance', omega*tiny**3/mp.fprod(weights)**2,
               x['action'])
        for label in ('site: error of a sum of two squares / GPB-EQ-111',
                      'site: error of one product / GPB-EQ-111',
                      'site: lost product / its allowance'):
            self.expect(label, 1)
        self.finish('site')

    # Item 3 --------------------------------------------------------------------------------------

    def two(self):
        """The lowest singlet of He in all pairs of 125 functions with both interactions."""
        request = Request(53, [(2, ('0', '0', '0'))], sites=((-2, 2),)*3, sums=FULL_SUM,
                          more=(1, 0))
        rows = self.good([request.words(), ['solve', 1, 1, 1, 1, encode(one.rounded(
            mpf('4e-7'), 53))], ['pairs'], *(['two', CUT, *rule] for rule in (STEPS, PANELS))])
        self.plan(request, rows[0])
        found = [fields('`two`', row, {'diagonal': 1, 'complete': 1, 'residual': 2, 'steps': 2})
                 for row in rows[3:]]
        for x in found:
            print(f'  two electrons: diagonal {mp.nstr(x["diagonal"][0], 14)}, complete '
                  f'{mp.nstr(x["complete"][0], 14)}, difference '
                  f'{mp.nstr(1000*(x["diagonal"][0]-x["complete"][0]), 6)} mEh, residuals '
                  f'{[mp.nstr(r, 3) for r in x["residual"]]}, steps {x["steps"]}')
            for r in x['residual']:
                within('two electrons: residual', r, mpf(10)**-8)
        within('two electrons: both rules', found[0]['complete'][0]-found[1]['complete'][0],
               mpf(10)**-9)
        self.expect('two electrons: residual', 4)
        self.expect('two electrons: both rules', 1)
        self.finish('two')

    # Item 4 --------------------------------------------------------------------------------------

    PIECES = {'steps': (STEPS, FINE_STEPS), 'panels': (PANELS,), 'sizes': ()}

    def share_key(self, name, strength, which, piece, plan):
        """The group of one piece and the question of its data: all commands of the probe."""
        request, (roots, even) = self.system(name, strength), self.ROOTS[name]
        check(which in evaluations(roots), 'an integral of this system')
        tolerance = one.rounded(mpf('1e-7')*sum(request.charges)**2, 53)
        absolute = [STEPS] if piece == 'sizes' else []
        commands = [request.words(), ['solve', roots, 1, 1, even, encode(tolerance)],
                    *([['pairs']] if piece == 'steps' else []),
                    share_words([(which, CUT, PAIRS)], 1, self.PIECES[piece], absolute)]
        if piece == 'sizes':  # with own exponents
            commands.append(sampled_words(which, CUT, PAIRS, 1, [
                one.rounded(v, 53) for v in plan.ideal]))
        label = which if which == 'sum' else ','.join(map(str, which))
        return f'share:{name}:{strength}:{label}:{piece}', {
            'system': name, 'strength': strength,
            'integral': which if which == 'sum' else list(which), 'piece': piece,
            'cuts': [CUT, PAIRS], 'commands': [[str(w) for w in c] for c in commands]}

    def share(self, name, strength, which, piece):
        """One integral: `steps` with both sizes of rule (a) and the diagonal rule, `panels` with
        rule (b), or `sizes` with the sum of absolute terms and the samples of the density. Every
        process forms the orbitals again; the digest shows that they are the same numbers."""
        which = which if which == 'sum' else tuple(map(int, which.split(',')))
        request = self.system(name, strength)
        plan = self.plan(request, self.good([request.words()])[0])
        _, key = self.share_key(name, strength, which, piece, plan)
        start = time.monotonic()
        rows = self.run(key['commands'], SECONDS)
        wall = time.monotonic()-start
        memory = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/2**20
        print(f'{name} {strength} {which} {piece}: {wall:.0f} s, {memory:.2f} GiB')
        for row in rows:
            if 'error' in row:  # a refusal, for example of a bound that cannot be formed
                raise Unresolved(' '.join(row[row.index('error'):]))
        solved, x, _ = self.share_content(rows, key, plan, name, which, piece)
        print('  energies', [mp.nstr(e, 12) for e in solved['energy']], 'complete',
              [mp.nstr(v, 16) for v in x.get('complete', [])])
        print('  times, s:', ', '.join(
            f'{k[3:]} {"+".join(str(v/1000) for v in w)}' for row in rows[1:]
            for k, w in parsed(row[1:]).items() if k.startswith('ms-')))
        self.finish('share')
        return key, rows

    def share_content(self, rows, key, plan, name, which, piece):
        """The answers of one piece, with every field tested."""
        check(len(rows) == len(key['commands']) and all(
            row[0] == command[0] and all(type(w) is str for w in row)
            for row, command in zip(rows, key['commands'])), 'answers')
        check(vars(Plan(rows[0][1:])) == {k: v for k, v in vars(plan).items()
                                          if k not in ('alias', 'exact', 'ideal')}, 'plan')
        roots, _ = self.ROOTS[name]
        solved = fields('`solve`', rows[1][1:], {'energy': roots, 'digest': 1, 'ms-orbitals': 1})
        check(solved['digest'][0] > 0, 'digest')
        energies, charges = solved['energy'], self.system(name, '0.28').charges
        check(energies == sorted(energies) and energies[-1] < 0, 'energies')
        if len(charges) == 1:  # s states of one nucleus; the basis raises them by less
            for n, energy in enumerate(energies, 1):
                ideal = -mpf(charges[0])**2/(2*n*n)
                check(abs(energy-ideal) < mpf(charges[0])**2/1000, 'energy of one nucleus')
        steps = piece == 'steps'
        if steps:
            fields('`pairs`', rows[2][1:], {'ms-pairs': 1})
        x = self.answer(rows[3 if steps else 2][1:], plan, [(which, CUT, PAIRS)], roots, 1,
                        len(self.PIECES[piece]), piece == 'sizes', 'own' if steps else None)
        if len(charges) == 1:  # the virial theorem, up to the basis
            orbitals = range(roots) if which == 'sum' else sorted(set(which))
            for k, kinetic in zip(orbitals, x['kinetic'], strict=True):
                check(abs(kinetic+energies[k]) < mpf(charges[0])**2/100, 'kinetic energy')
        y = self.samples(rows[3][1:], len(plan.weights)) if piece == 'sizes' else None
        return solved, x, y

    def joined(self, name, strength, which, plan):
        """The parts of one integral from its three records."""
        pieces = {}
        for piece in self.PIECES:
            group, key = self.share_key(name, strength, which, piece, plan)
            pieces[piece] = self.evidence(group, key, lambda rows: self.share_content(
                rows, key, plan, name, which, piece))
        (solved, x, _), (_, panels, _), (_, sizes, y) = (data for data, _ in pieces.values())
        for (other, found, _), _ in pieces.values():
            check(other['digest'] == solved['digest'] and other['energy'] == solved['energy'],
                  'orbitals of the integrals')
            for key in set(found) & set(x)-{'complete', 'path', 'term'}:
                check(key.startswith('ms-') or found[key] == x[key], f'{key} of the records')
        for key in 'complete', 'path', 'term':
            x[key] += panels[key]
        x['size'], x['size-term'] = sizes['size'], sizes['size-term']
        check(len(x['complete']) == len(x['term']) == len(RULES), 'runs of the quadrature')
        # Every term is contained in the sum of absolute terms.
        for run in x['term']:
            check(all(abs(a) <= ENLARGED*b for a, b in zip(run, x['size-term'][0], strict=True)),
                  'absolute terms')
        counts = [2*self.stride*(n-1)+4*min(CUT, self.half)+1 for n in plan.shape]
        within('errors of the factors of I+ / its reserve', excess_of_size(
            x['size'][0], sizes['size-charge'][0], x['kernel-zero'][0], counts, THETA,
            2*max(x['path'])*self.eps), (ENLARGED-1)*x['size'][0])
        self.expect('errors of the factors of I+ / its reserve', 1)
        times = [r[-1]['seconds'] for r in pieces.values()]
        print(f'{name} {strength} {which}: {", ".join(f"{t:.0f}" for t in times)} s, at most '
              f'{max(r[-1]["GiB"] for r in pieces.values()):.3f} GiB')
        own = self.against_samples('full size', plan, y, x['term'], x['charge'][0])
        print(f'  from the samples {mp.nstr(own, 16)}, less rule (a) '
              f'{mp.nstr(1000*(own-x["complete"][1]), 3)} mEh')
        roots, _ = self.ROOTS[name]
        return {'digest': solved['digest'][0], **self.budget(x, [(which, CUT, PAIRS)], roots)}

    def budget(self, x, densities, roots):
        """Difference of the two rules, the parts of U, and the differences with wrong weights for
        one evaluation, in hartree."""
        single = {k: v[0] for k, v in x.items()}
        coarse, fine, panels = x['complete']
        size = ENLARGED*single['size']
        difference = single['diagonal']-fine
        bound, lost = cut_bound(x, densities, roots)
        # A check against blunders: orthonormal orbitals and the loss that GPB-EQ-113 allows.
        kind = densities[0][0]
        want = mp.fsum(x['vector']) if kind == 'sum' or len(set(kind)) == 1 else mpf(0)
        within('charge of the pair density', single['charge']-want,
               lost[0]+mpf(2)**-40+single['metric']*roots)
        for value in x['vector']:
            within('norm of an orbital', value-1, mpf(2)**-40)
        self.expect('charge of the pair density', 1)
        self.expect('norm of an orbital', len(x['vector']))
        parts = {
            'cuts': bound,
            'quadrature': 2*max(abs(coarse-fine), abs(coarse-panels), abs(fine-panels)) +
            6*THETA*size,
            'arithmetic': 2*max(x['path'])*self.eps*size,
            'integrals and weights': single['weights']+single['interaction'],
            'action': single['action'],
        }
        for name, value in parts.items():
            if not (mp.isfinite(value) and value > 0):
                raise Unresolved(f'part of U: {name}')
        whole = mp.fsum(parts.values())
        print(f'  diagonal {mp.nstr(single["diagonal"], 16)}, complete {mp.nstr(coarse, 16)} '
              f'{mp.nstr(fine, 16)} {mp.nstr(panels, 16)}, I+ {mp.nstr(size, 8)}, lost charge '
              f'{mp.nstr(single["charge"]-want, 3)}')
        print(f'  difference {mp.nstr(1000*difference, 6)} mEh, U {mp.nstr(1000*whole, 4)} mEh;',
              ', '.join(f'{k} {mp.nstr(1000*v, 3)}' for k, v in parts.items()))
        changed = {name: single[name]-fine for name in ('next', 'outward')}
        for name, value in changed.items():
            print(f'  weights of the {name} site: difference {mp.nstr(1000*value, 6)} mEh, charge '
                  f'{mp.nstr(single[name+"-charge"], 8)}')
        return {'difference': difference, 'parts': parts, 'complete': fine, **changed}

    def total(self, name, strength):
        """GPB-EQ-009 for one system."""
        roots, _ = self.ROOTS[name]
        request = self.system(name, strength)
        plan = self.plan(request, self.good([request.words()])[0])
        mp.prec = 170
        groups = {'small', 'rules', 'rule', *(f'{test}:{which}' for test in (
            'contraction', 'cuts', 'pairs') for which in 'SG'), f'nodes:{name}:{strength}',
            *(f'sample:{name}:{strength}:{axis}' for axis in plan.distinct)}
        check(len(groups) == 11+(len(request.nuclei) > 1), 'groups that a total needs')
        for group in sorted(groups):
            self.evidence(group)
        self.finish('evidence')
        found = {k: self.joined(name, strength, k, plan) for k in evaluations(roots)}
        if name in ('He', 'Be'):
            value = found['sum' if roots == 1 else (0, 0)]['complete']
            ideal = mpf(5)/8*self.system(name, strength).charges[0]
            print(f'  complete self-repulsion of 1s less 5Z/8, a basis error: '
                  f'{mp.nstr(1000*(value-ideal), 6)} mEh')
        self.judge(f'{name} {strength}', found, roots)
        self.finish('total')

    @staticmethod
    def judge(label, found, roots):
        """Sum of the evaluations, gate and verdict."""
        check(len({x['digest'] for x in found.values()}) == 1, 'orbitals of the integrals')
        check(len({tuple(x['parts']) for x in found.values()}) == 1, 'parts of the uncertainty')

        def assemble(key):
            return combine({k: x[key] for k, x in found.items()}, roots)
        coulomb, exchange, difference = assemble('difference')
        parts = {part: mp.fsum(abs(f)*found[k]['parts'][part]
                               for k, f in evaluations(roots).items())
                 for part in next(iter(found.values()))['parts']}
        doubt = mp.fsum(parts.values())
        passed, kind = verdict(difference, doubt)
        print(f'{label}: error of the diagonal rule {mp.nstr(1000*difference, 5)} mEh '
              f'(Coulomb {mp.nstr(1000*coulomb, 5)}, exchange {mp.nstr(1000*exchange, 5)}), U '
              f'{mp.nstr(1000*doubt, 4)} mEh:', ', '.join(
                  f'{k} {mp.nstr(1000*v, 3)}' for k, v in parts.items()))
        print(f'  |error|+U {mp.nstr(1000*(abs(difference)+doubt), 5)} mEh, quote as {kind}')
        changed = {key: assemble(key)[2] for key in ('next', 'outward')}
        print('  with wrong weights:', ', '.join(
            f'{k} {mp.nstr(1000*v, 5)} mEh' for k, v in changed.items()))
        if kind == 'unresolved':
            raise Unresolved(label)
        check(passed, f'{label}: gate of 0.4 mEh')
        check(abs(exact(changed['outward']))-exact(doubt) > GATE,
              'gate with the weights of the farther site')
        check(abs(changed['next']-difference) > 10*doubt, 'weights of the next site not seen')


GROUPS = ('begin', 'small', 'rules', 'rule', 'site', 'nodes', 'panels', 'pairs', 'sample',
          'contraction', 'cuts', 'two', 'share', 'total')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('probe')
    parser.add_argument('--line', required=True, help='line data of the checker of G1')
    parser.add_argument('--stored', required=True, help='pair_panels.json of G1')
    parser.add_argument('--records', required=True, help='folder of the records; `begin` clears it')
    parser.add_argument('--workers', type=int, default=1, help='processes for the panels')
    parser.add_argument('--wide', type=int, default=113, help='bits of the wide type of the probe')
    parser.add_argument('--groups', nargs='+', required=True, metavar='GROUP[:ARGUMENT...]',
                        help=', '.join(GROUPS))
    arguments = parser.parse_args()
    status = 0
    for group in arguments.groups:
        name = group.split(':')[0]
        check(name in GROUPS, f'unknown group {name}')
        mp.prec, start = 180, time.monotonic()
        COUNT.clear()
        try:
            job = Complete(arguments)
            if name == 'begin':
                job.records.begin()
                continue
            job.records.open()
            job.perform(group, start)
        except Unresolved as reason:
            print(f'UNRESOLVED {group}: {reason}')
            status = 3
    for label, ratio in sorted(WORST.items()):
        print(f'  {label}: {mp.nstr(ratio, 3)}')
    return status


if __name__ == '__main__':
    raise SystemExit(main())
