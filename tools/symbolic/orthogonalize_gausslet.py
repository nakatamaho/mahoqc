#!/usr/bin/env python3
"""G0 C, independent numerical verification, not symbolic proof.

GLT-EQ-001/002/003 -> GLT-EQ-101/102/103, docs/derivations/gausslet/gausslet.md,
under GLT-AS-001: infinite uniform line, positive spacing and width, certified
finite masks. Lengths are in units of the fine spacing. Transforms of the
real-space Gram series, stage recursions of function samples and of overlaps,
and quadrature. Integers in units of 2^-bits carry tracked error units; the
tail bounds use mpmath intervals. No C++ value enters a reference.
"""
import argparse
from fractions import Fraction as F
import itertools
import math
from pathlib import Path
import resource
import subprocess
import time

import mpmath
from mpmath import iv, mp

import isolate_gausslet as iso
from isolate_gausslet import check, nearest
from refine_gausslet import cpu, encode, power, pullback, reference

RATIOS = {'1': (1, 1), '3/4': (3, 4), '5/4': (5, 4)}
# Orders: twice the smallest low count, except the last group. Literal, so that
# a missing or repeated case cannot pass.
LINES = {
    'single': [(('W212',), 2), (('W220',), 4), (('W432',), 6), (('W440',), 8), (('W652',), 10),
               (('TypeI6',), 6)],
    'wide': [(('W660',), 12), (('W872',), 14)],
    'mixed': [(('W432', 'W432'), 6), (('W432', 'W652'), 6), (('W652', 'W432'), 6),
              (('W872', 'W652', 'W432'), 6), (('W432', 'W652', 'W872'), 6)],
    'high': [(('W872',), 18), (('W872', 'W652', 'W432'), 18), (('W432', 'W652', 'W872'), 18)]}
# Native destinations that must refuse the Gram budget: (classes, width, order,
# bits). Fixed from the error model before the run; every other key must pass.
REFUSALS = frozenset({
    (('TypeI6',), (5, 4), 6, 24), (('W220',), (5, 4), 4, 24), (('W440',), (5, 4), 8, 24),
    (('W872',), (5, 4), 14, 24), (('W872',), (5, 4), 18, 24), (('W660',), (5, 4), 12, 24),
    (('W660',), (5, 4), 12, 53), (('W660',), (5, 4), 12, 113), (('W660',), (5, 4), 12, 256)})
PRECISIONS = {24: (-149, 128), 53: (-1074, 1024), 113: (-16494, 16384)}


def fraction(x):
    """Exact value; the upper endpoint of an interval."""
    sign, man, exponent, _ = x._mpi_[1] if hasattr(x, '_mpi_') else x._mpf_
    return F(-int(man) if sign else int(man))*power(exponent)


def decode(s):
    mantissa, exponent = s.split('p')
    return F(int(mantissa, 2))*power(int(exponent))


def low(name):
    return 3 if name == 'TypeI6' else int(name[-2])


def scaled(x, bits):
    """Integer grid value, at most one unit below x."""
    return (x.numerator << bits)//x.denominator


# Bulk transform -----------------------------------------------------------

class Transform:
    """Radix-two transform with a common bound of the complex error."""
    cache = {}

    def __new__(cls, count, bits):
        key = count, bits
        if key not in cls.cache:
            if len(cls.cache) > 3:
                cls.cache.clear()
            cls.cache[key] = super().__new__(cls)
            cls.cache[key].build(count, bits)
        return cls.cache[key]

    def build(self, count, bits):
        self.count, self.bits = count, bits
        iso.context(bits)
        table, errors = {0: (iso.unit, 0)}, {0: 0}
        step = count//4
        # Fill by binary digits: each product adds both errors and its floors.
        while step:
            c, s = iso.trig(iso.pi.scale(2*step).divide(count))
            a, b = c.mid(), s.mid()
            e = max(c.u-c.l, s.u-s.l)*2+2
            for k in list(table):
                x, y = table[k]
                table[k+step] = (x*a-y*b) >> bits, (x*b+y*a) >> bits
                errors[k+step] = errors[k]+e+3
            step //= 2
        self.w = [table[k] for k in range(count//2)]
        self.error = max(errors.values())
        self.reverse = [0]*count
        for i in range(count):
            self.reverse[i] = (self.reverse[i >> 1] >> 1) | (count//2 if i & 1 else 0)

    def __call__(self, x, error):
        """Transform of real x with entry errors; also the output error."""
        n, bits, w = self.count, self.bits, self.w
        total = sum(map(abs, x))
        re = [x[i] for i in self.reverse]
        im = [0]*n
        half = 1
        while half < n:
            stride = n//(2*half)
            for j in range(half):
                c, s = w[j*stride]
                for a in range(j, n, 2*half):
                    b = a+half
                    u, v = re[b], im[b]
                    p, q = (u*c+v*s) >> bits, (v*c-u*s) >> bits
                    u, v = re[a], im[a]
                    re[a], im[a], re[b], im[b] = u+p, v+q, u-p, v-q
            # Partial transforms never exceed the absolute input sum.
            error = 2*error+3+((total+n*error)*self.error >> bits)+1
            half *= 2
        return re, im, error


def even(values, count):
    x = [0]*count
    for n, v in enumerate(values):
        x[n] += v
        if n:
            x[-n] += v
    return x


def transform(values, error, count, bits):
    re, _, e = Transform(count, bits)(even(values, count), error)
    return re, e


def inverse(values, error, count, bits):
    # An even real spectrum: the forward transform over the period.
    re, _, e = Transform(count, bits)(values, error)
    return [v//count for v in re[:count//2+1]], e//count+2


def product(x, ex, y, ey, bits):
    mx, my = max(map(abs, x)), max(map(abs, y))
    return [a*b >> bits for a, b in zip(x, y)], ((mx*ey+my*ex+ex*ey) >> bits)+2


# Analytic data ------------------------------------------------------------

class Strip:
    """GLT-EQ-102, image-strip estimate at one of the three widths."""

    def __init__(self, ratio):
        iv.prec = 160
        check(ratio in RATIOS.values(), 'unproved strip width')
        rho = iv.mpf(ratio[0])/ratio[1]
        a = iv.pi**2*rho**2
        # Bins from 2 pi outward, both sides, successive ratios below e^(-5A).
        adverse = 2*iv.exp(-4*a)/(1-iv.exp(-5*a))
        check(a.a > 5 and (2*iv.exp(-3*a)/(1-iv.exp(-5*a))).b < (1/iv.sqrt(2)).a,
              'image-strip positivity')
        lower = 2*iv.sqrt(iv.pi)*rho*(iv.exp(-a)/iv.sqrt(2)-adverse)
        self.rate = 1/(8*rho**2)
        self.root = 1/iv.sqrt(lower)
        self.rho, self.floor = rho, lower
        # Bin endpoints, one side of the period and both edges of the strip.
        mp.prec = 160
        r = mp.mpf(ratio[0])/ratio[1]
        for k in range(65):
            for y in (0, 1/(16*r*r), 1/(8*r*r)):
                z = mp.mpc(mp.pi*k/64, y)
                value = 1+2*sum(mp.exp(-mp.mpf(n*n)/(4*r*r))*mp.cos(n*z) for n in range(1, 60))
                check(value.real >= mp.mpf(lower.a), 'strip lower bound')

    def tail(self, first, m, shift=0):
        """Both weighted tails from index `first`, support moved by `shift`."""
        ratio = iv.exp(-self.rate)*(iv.mpf(first+2)/(first+1))**m
        check(ratio.b < 1, 'strip tail ratio')
        bound = 2*iv.mpf(first+1)**m*iv.exp(-self.rate*(first-shift))*self.root/(1-ratio)
        return fraction(bound)


def fine_overlaps(ratio, bits):
    """S_n floors through the last one above a unit; tail below two units."""
    mp.prec = bits+64
    scale = mp.mpf(ratio[1]**2)/(4*ratio[0]**2)
    values = []
    while True:
        v = int(mp.floor(mp.ldexp(mp.exp(-scale*len(values)**2), bits)))
        if not v:
            return values
        values.append(v)


class Line:
    """Reference sequences for one ordered cascade."""
    masks = {}

    def __init__(self, names, records, ratio, bits, extent, claims):
        self.names, self.ratio, self.bits, self.order = names, ratio, bits, len(claims)-1
        self.strip = Strip(ratio)
        self.filters = [self.mask(name, records[name], bits) for name in names]
        self.support = sum(3**r*(len(c)-1) for r, (c, _) in enumerate(self.filters))
        norm = F(1)
        for c, e in self.filters:
            norm *= F(sum(map(abs, even(c, 2*len(c))))+2*len(c)*e, 1 << bits)
        self.norm = norm
        # Reference taps are summed until the strip bound of the rest is small.
        # Claims below the resolution cannot pass the later comparison.
        goal = power(-bits+100)
        while any(64*self.strip.tail(extent+1, m) > max(a, goal) or
                  64*self.strip.tail(extent+1, m, self.support)*norm > max(b, goal)
                  for m, (a, b) in enumerate(claims)):
            extent += extent//4
        # Alias of retained taps: indices of magnitude at least count-extent.
        count = 2
        while count <= 2*extent:
            count *= 2
        while max(self.strip.tail(count-extent, 0, self.support)*norm,
                  self.strip.tail(count-extent, 0)) > goal:
            count *= 2
            check(count <= 131072, 'reference transform limit')
        self.count, self.extent = count, extent
        gram = fine_overlaps(ratio, bits)
        s, e = transform(gram, 3, count, bits)
        # The strip minimum is also a lower bound on the real axis.
        check(min(s)-e > 0, 'reference spectrum')
        root, worst, unit3 = [], 0, 1 << 3*bits
        for v in s:
            q = math.isqrt(unit3//v)
            root.append(q)
        for v in (min(s), max(s)):  # monotone, convex: the least sample costs most
            worst = max(worst, math.isqrt(unit3//(v-e))-math.isqrt(unit3//(v+e))+2)
        self.taps, self.tap_error = inverse(root, worst, count, bits)
        symbol, error = root, worst
        for r, (c, ce) in enumerate(self.filters):
            x = [0]*(3**r*(len(c)-1)+1)
            x[::3**r] = c
            check(2*len(x) < count, 'dilated mask period')
            f, fe = transform(x, 0, count, bits)
            symbol, error = product(symbol, error, f, fe+2*len(c)*ce, bits)
        self.line, self.line_error = inverse(symbol, error, count, bits)

    @classmethod
    def mask(cls, name, record, bits):
        key = name, bits
        if key not in cls.masks:
            center = [iso.exact(s, 256) for s in record['center']]
            angles = reference(name, center, power(record['exponent']), bits)
            column = pullback(angles, False)[0][0]
            origin = len(column)//2
            pairs = list(zip(column[origin:], column[origin::-1]))
            check(all(a.l <= b.u and b.l <= a.u for a, b in pairs), 'reference parity')
            cls.masks[key] = ([a.mid() for a, _ in pairs], max(a.u-a.l for a, _ in pairs))
        return cls.masks[key]

    def excess(self, delivered, reference_taps, error, shift, factor):
        """Upper bounds, per weight, of the distance to the infinite sequence."""
        n = len(delivered)
        check(n <= self.extent+1, 'delivered range')
        unit = F(1, 1 << self.bits)
        result = []
        terms = [abs(a-b)+error+1 for a, b in zip(delivered, reference_taps)]
        outside = [abs(v)+error for v in reference_taps[n:self.extent+1]]
        terms += outside
        for m in range(self.order+1):
            total = terms[0]+2*sum((1+k)**m*v for k, v in enumerate(terms) if k)
            alias = self.strip.tail(self.count-self.extent, m, shift)*factor
            beyond = self.strip.tail(self.extent+1, m, shift)*factor
            result.append(total*unit+alias+beyond)
        return result

    def check_taps(self, root, line, claims, errors):
        ratios = []
        for m, (a, b) in enumerate(zip(
                self.excess(root, self.taps, self.tap_error, 0, 1),
                self.excess(line, self.line, self.line_error, self.support, self.norm))):
            check(a <= claims[m], f'independent tap tail, inverse root, order {m}: '
                  f'{float(a):.2e} above {float(claims[m]):.2e}')
            check(b <= errors[m], f'independent tap tail, cascade, order {m}: '
                  f'{float(b):.2e} above {float(errors[m]):.2e}')
            ratios.append((float(a/claims[m]), float(b/errors[m])))
        return ratios


# Function samples ---------------------------------------------------------

class Samples:
    """GLT-EQ-003 by stages. Samples at child sites, no flattened mask."""

    def __init__(self, line, filters):
        self.line, self.filters = line, filters
        self.cache = {}
        self.bits = line.bits
        self.reach = 1+math.isqrt(math.ceil(2*self.bits*line.ratio[0]**2/line.ratio[1]**2))
        self.gauss = {}

    def kernel(self, x):
        """Scaled Gaussian and two fine-coordinate derivatives on a mesh."""
        if x not in self.gauss:
            mp.prec = self.bits+32
            rho = mp.mpf(self.line.ratio[0])/self.line.ratio[1]
            rows = [[], [], []]
            for n in range(-self.reach, self.reach+2):
                y = (mp.mpf(x.numerator)/x.denominator-n)/rho
                g = mp.ldexp(mp.exp(-y*y/2), self.bits)
                for row, v in zip(rows, (g, -y*g/rho, (y*y-1)*g/rho**2)):
                    row.append(int(mp.nint(v)))
            self.gauss[x] = rows
        return self.gauss[x]

    def expand(self, taps, t):
        """Sum of tap(n) g(t-n) and derivatives for even taps."""
        base = math.floor(t)
        rows = self.kernel(t-base)
        sites = [abs(base+n) for n in range(-self.reach, self.reach+2)]
        values = [taps[n] if n < len(taps) else 0 for n in sites]
        return [sum(a*b for a, b in zip(values, row)) >> self.bits for row in rows]

    def __call__(self, t, stage=None):
        stage = len(self.filters) if stage is None else stage
        key = stage, t
        if key not in self.cache:
            if stage:
                taps = self.filters[stage-1][0]
                total = [0, 0, 0]
                for k in range(1-len(taps), len(taps)):
                    child = self(t-k*3**(stage-1), stage-1)
                    total = [a+taps[abs(k)]*b for a, b in zip(total, child)]
                self.cache[key] = [v >> self.bits for v in total]
            else:
                self.cache[key] = self.expand(self.line.taps[:self.line.extent+1], t)
        return self.cache[key]


def check_samples(line, taps, error):
    """Ordered recursion against the delivered expansion, and the reverse."""
    stride = 3**len(line.names)
    ordered = Samples(line, line.filters)
    points = [F(x)*stride for x in (0, F(1, 6), F(-1, 6), F(1, 2), 1, 4)]
    unit = 1 << line.bits
    # Suprema of the scaled Gaussian derivatives, with a generous
    # charge for mesh roundings of every nested absolute sum.
    rho = F(*line.ratio)
    slack = power(-line.bits+80)
    worst = 0
    for t in points:
        expected, actual = ordered(t), ordered.expand(taps, t)
        for r, (a, b) in enumerate(zip(expected, actual)):
            defect = F(abs(a-b), unit)
            check(defect <= (error+slack)/rho**r, f'translated sample {t} derivative {r}')
            worst = max(worst, defect*rho**r/error)
    t, h = points[3], power(-line.bits//4)
    left, middle, right = (ordered(t+s*h) for s in (-1, 0, 1))
    slope = F(right[0]-left[0], unit)/(2*h)
    curve = F(right[0]-2*middle[0]+left[0], unit)/h**2
    # Taylor remainders with third and fourth derivatives of a short sum.
    check(abs(slope-F(middle[1], unit)) < h*h*2**20 and
          abs(curve-F(middle[2], unit)) < h*h*2**20+slack/h**2, 'numerical differentiation')
    if line.names != line.names[::-1]:
        reverse = Samples(line, line.filters[::-1])
        gap = max(abs(F(a-b, unit)) for t in points
                  for a, b in zip(reverse(t)[:1], ordered.expand(taps, t)))
        check(gap > 2**-20 and gap > 16*error, 'reverse control')
    return float(worst)


# Overlaps -----------------------------------------------------------------

def correlate(taps, tap_error, gram, bits):
    """Linear autocorrelation of even taps against S on a padded period."""
    need = 4*(len(taps)-1)+2*len(gram)+2
    count = 2
    while count < need:
        count *= 2
    x, ex = transform(taps, tap_error, count, bits)
    s, es = transform(gram, 3, count, bits)
    y, ey = product(x, ex, x, ex, bits)
    y, ey = product(y, ey, s, es, bits)
    values, e = inverse(y, ey, count, bits)
    return values[:need//2], e


def stage_rows(line, gram):
    """Metric of successive stages from preceding overlaps, GLT-EQ-003."""
    bits = line.bits
    row, error = correlate(line.taps[:line.extent+1], line.tap_error, gram, bits)
    for c, ce in line.filters:
        extent = len(c)-1
        # Mask pairs at relative shift k; the preceding row is even.
        pair = [sum(c[abs(i)]*c[abs(i-k)] for i in range(k-extent, extent+1)) >> bits
                for k in range(2*extent+1)]
        size = sum(map(abs, pair))*2
        pair_error = 2*(2*extent+1)*ce*2+1
        out = []
        for j in range((len(row)-1+2*extent)//3+1):
            total = 0
            for k in range(-2*extent, 2*extent+1):
                n = abs(3*j+k)
                if n < len(row):
                    total += row[n]*pair[abs(k)]
            out.append(total >> bits)
        peak = max(map(abs, row))
        error = ((error*size+(4*extent+1)*pair_error*(peak+error)) >> bits)+2
        row = out
    return row, error


def nodes(order, bits):
    """Gauss-Legendre on the unit interval by Newton iteration."""
    mp.prec = bits+64
    result = []
    for i in range(order):
        x = mp.cos(mp.pi*(4*i+3)/(4*order+2))
        for _ in range(3+int(math.log2(bits))):
            a, b = mp.one, x
            for k in range(2, order+1):
                a, b = b, ((2*k-1)*x*b-(k-1)*a)/k
            slope = order*(x*b-a)/(x*x-1)
            step = b/slope
            x -= step
            if abs(step) < mp.ldexp(1, -bits-32):
                break
        else:
            raise ValueError('quadrature nodes')
        # Rational mesh positions keep the Gaussian argument exact.
        t = F(int(mp.nint(mp.ldexp((1+x)/2, bits))), 1 << bits)
        result.append((t, int(mp.nint(mp.ldexp(1/((1-x*x)*slope*slope), bits)))))
    return result


def refine_quadrature(estimate, limit):
    """Two successive changes below limit/8 and four changes below limit."""
    previous, changes = estimate(0), []
    for level in range(1, 9):
        current = estimate(level)
        changes.append(max(abs(a-b) for a, b in zip(previous, current)))
        previous = current
        if len(changes) > 1 and max(changes[-2:]) < limit/8 and 4*max(changes[-2:]) < limit:
            return current, level
    raise ValueError('quadrature convergence')


def overlap_quadrature(line, taps, lags, limit):
    """Split product quadrature of the delivered translates by cells."""
    bits = line.bits
    sampler = Samples(line, line.filters)
    stride = 3**len(line.names)
    edge = len(taps)-1+sampler.reach
    mp.prec = bits
    scale = 1/(mp.sqrt(mp.pi)*line.ratio[0]/line.ratio[1])
    factor = fraction(+scale)

    def estimate(level):
        panels, totals = 2**level, [0]*len(lags)
        for x, weight in nodes(16*2**level, bits):
            for piece in range(panels):
                rows = sampler.kernel((x+piece)/panels)[0]
                padded = [0]*(edge+sampler.reach+2-len(taps))
                full = padded+taps[:0:-1]+taps+padded
                width = len(rows)
                # Samples at all cells for one offset reuse the same Gaussian.
                values = [sum(a*b for a, b in zip(full[i:i+width], rows)) >> bits
                          for i in range(len(full)-width+1)]
                for i, lag in enumerate(lags):
                    shift = lag*stride
                    totals[i] += weight*(sum(a*b for a, b in zip(values[shift:], values)) >> bits)
        return [F(v, 1 << 2*bits)*factor/panels for v in totals]

    return refine_quadrature(estimate, limit)


def tap_quadrature(ratio, taps, indices, bits=256):
    """GLT-EQ-002 from the real-space series, split at cosine zeros."""
    # The far taps are tiny; keep digits below the smallest one.
    bits = max(bits, 100-top(min(abs(taps[n]) for n in indices)))
    gram = fine_overlaps(ratio, bits)
    unit3 = 1 << 3*bits
    levels = []
    for index in indices:
        # Resolve digits of the smallest tap, not only its absolute size.
        limit = abs(taps[index])/16
        check(limit > power(80-bits), 'quadrature precision')
        # In units of pi: zero, the zeros of the cosine and the minimum at one.
        edges = [F(0), *(F(2*j+1, 2*index) for j in range(index)), F(1)]
        parts = max(1, 8//(index+1))

        def estimate(level):
            count = parts*2**level
            total = F(0)
            points = nodes(16*2**level, bits)
            mp.prec = bits+32
            for left, right in zip(edges, edges[1:]):
                width, panel = (right-left)/count, 0
                for piece, (x, weight) in itertools.product(range(count), points):
                    z = left+width*(piece+x)
                    z = mp.pi*z.numerator/z.denominator
                    c = int(mp.nint(mp.ldexp(mp.cos(z), bits+1)))
                    a = b = 0
                    for v in reversed(gram[1:]):
                        a, b = v+(c*a >> bits)-b, a
                    s = gram[0]+(c*a >> bits)-2*b
                    panel += weight*(math.isqrt(unit3//s) *
                                     int(mp.nint(mp.ldexp(mp.cos(index*z), bits))) >> bits)
                total += panel*width
            return [total/(1 << 2*bits)]
        (value,), level = refine_quadrature(estimate, limit)
        check(abs(value-taps[index]) < limit, f'quadrature tap {index}')
        levels.append(level)
    return levels


# Production interface -----------------------------------------------------

class Refused(Exception):
    pass


def run(probe, bits, mode, *data):
    text = ' '.join(encode(v) if isinstance(v, F) else str(v) for v in data)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    p = subprocess.run([probe, str(bits), mode], input=text, text=True, stdout=subprocess.PIPE)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    seconds = after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime
    rows = [line.split() for line in p.stdout.splitlines()]
    if p.returncode == 3:
        raise Refused(rows[-1][1], ' '.join(rows[-1][2:]))
    check(p.returncode == 0, 'probe status')
    return rows, seconds


def take(rows, label):
    row = rows.pop(0)
    check(row[0] == label, f'probe record {label}')
    return [decode(s) for s in row[1:]]


class Record:
    pass


# Fine tables --------------------------------------------------------------

class Table:
    """Exchange form of the enclosures of S_n for one destination."""

    def __init__(self, ratio, p, lower, upper, omitted, tail):
        self.ratio, self.p, self.lower, self.upper = ratio, p, lower, upper
        self.omitted, self.tail, self.cutoff = omitted, tail, len(lower)

    def data(self):
        return [*self.ratio, self.p, self.cutoff, len(self.lower), *self.lower, len(self.upper),
                *self.upper, self.omitted, self.tail]


def series_table(ratio, p):
    """Test-only table for builds without MPFR: exponential series in integers."""
    bits = 3*p+128
    unit = 1 << bits

    def enclose(n):
        # exp(x) for x = n/(4 rho^2): directed terms, remainder below the last
        # term once successive ratios are at most one half.
        a, b = n*ratio[1]**2, 4*ratio[0]**2
        low_term = high_term = low_sum = high_sum = unit
        k = 0
        while (k+1)*b < 2*a or high_term > 1:
            k += 1
            low_term = low_term*a//(b*k)
            high_term = -(-high_term*a//(b*k))
            low_sum, high_sum = low_sum+low_term, high_sum+high_term
            if not a:
                break
        high_sum += high_term
        return F(unit*unit//high_sum, unit), F(-(-unit*unit//low_sum), unit)

    lower, upper = [], []
    for n in itertools.count():
        a, b = enclose(n*n)
        q = enclose(2*n+1)[1]
        if n and q < F(1, 2) and b < power(2-2*p):
            tail = 2*b/(1-q)
            return Table(ratio, p, lower, upper, b, F(-(-tail.numerator*unit*unit //
                                                        tail.denominator), unit*unit))
        lower.append(a)
        upper.append(b)


class Fine:
    """Independent Gaussians for one destination, deeper than any radius."""
    cache = {}

    def __new__(cls, ratio, p):
        key = ratio, p
        if key not in cls.cache:
            self = cls.cache[key] = super().__new__(cls)
            self.bits = 5*p+256
            self.unit = power(-self.bits)
            values = fine_overlaps(ratio, self.bits)
            mp.prec = 256
            scale = mp.mpf(ratio[1]**2)/(4*ratio[0]**2)
            self.count = next(n for n in range(1, len(values))
                              if F(values[n]+1)*self.unit < power(2-2*p) and
                              mp.exp(-(2*n+1)*scale) < 0.5)
            # Floors, so each value is at most two units low.
            self.low = [v*self.unit for v in values[:self.count]]
            self.first = values[self.count]*self.unit
            self.tail = 2*sum(values[self.count:])*self.unit
        return cls.cache[key]

    def check_table(self, table):
        check(len(table.lower) == len(table.upper) == table.cutoff == self.count,
              'fine table cutoff')
        for n, (a, b, s) in enumerate(zip(table.lower, table.upper, self.low, strict=True)):
            check(a <= s+2*self.unit and s <= b, f'fine enclosure {n}')
            check(b-a <= b*power(-table.p-32), f'fine enclosure width {n}')
        check(self.first <= table.omitted, 'first omitted overlap')
        check(self.tail <= table.tail <= 2*self.tail, 'omitted fine overlaps')

    def check_received(self, values, radii, tail, p):
        check(len(values) == len(radii) == self.count, 'retained fine overlaps')
        for n, (v, radius, s) in enumerate(zip(values, radii, self.low, strict=True)):
            check(v == rounded(s, p) == rounded(s+2*self.unit, p), f'fine overlap rounding {n}')
            gap = max(abs(v-s), abs(v-s-2*self.unit)) if n else abs(v-1)
            check(gap-2*self.unit <= radius <= gap+s*power(-p-6), f'fine overlap radius {n}')
        check(self.tail <= tail <= 2*self.tail, 'received fine tail')


def fine_table(probe, ratio, p, native=False, cache={}):
    """Production table from a fresh guarded process, checked before its use."""
    if native:
        table = series_table(ratio, p)
    elif (str(probe), ratio, p) in cache:
        return cache[str(probe), ratio, p]
    else:
        rows, _ = run(probe, max(256, 2*p), 'fine', *ratio, p)
        head = list(map(int, rows.pop(0)[1:]))
        lower, upper = take(rows, 'lower'), take(rows, 'upper')
        table = Table(ratio, p, lower, upper, *take(rows, 'tail'))
        check(head == [*ratio, p, len(lower)] and not rows, 'fine table record')
        cache[str(probe), ratio, p] = table
    Fine(ratio, p).check_table(table)
    return table


def consumed(rows):
    """One record of the destination probe."""
    x = Record()
    x.taps, x.storage = take(rows, 'taps'), take(rows, 'storage')
    x.preparation, = take(rows, 'preparation')
    x.fine, x.fine_radii = take(rows, 'fine'), take(rows, 'fine-radius')
    x.fine_tail, = take(rows, 'fine-tail')
    x.values, x.radii = take(rows, 'values'), take(rows, 'radii')
    x.arithmetic, x.omitted, x.transfer, x.defect = take(rows, 'bounds')
    x.total = x.arithmetic+x.omitted+x.transfer
    x.overlaps = [take(rows, 'overlap') for _ in range(4)]
    check(not rows, 'unexpected consumer output')
    check(len(x.values) == len(x.radii) and len(x.taps) == len(x.storage), 'row lengths')
    return x


def row_sum(values):
    return values[0]+2*sum(values[1:])


def prepare(probe, names, records, ratio, order, p, doublings=3, radius=16384, samples=131072):
    """Fresh process per attempt; at most three doublings from max(256,2p)."""
    stages = []
    for name in names:
        center = [iso.exact(s, 256) for s in records[name]['center']]
        stages += [iso.CLASSES.index(name), records[name]['exponent'], len(center), *center]
    result = Record()
    result.seconds = 0
    result.counts = [0]*4
    for attempt in range(doublings+1):
        work = max(256, 2*p)*2**attempt
        rows, seconds = run(probe, work, 'prepare', p, order, radius, samples, *ratio,
                            len(names), *stages)
        result.seconds += seconds
        counts = list(map(int, rows.pop(0)[1:]))
        result.counts = [counts[0]]+[a+b for a, b in zip(result.counts[1:], counts[1:])]
        if rows[0][0] != 'retry':
            break
        check(int(rows[0][1]) > work, 'retry work estimate')
        result.reason = ' '.join(rows[0][2:])
    else:
        raise Refused('retry exhaustion', result.reason)
    result.work, result.retries = work, attempt
    result.root, result.taps = take(rows, 'root'), take(rows, 'taps')
    # The norm bound holds the whole error of a line that was not stored again.
    check(take(rows, 'storage') == [0]*len(result.taps), 'prepared storage radii')
    result.error, result.mass = take(rows, 'error')
    result.masks = [(take(rows, 'mask'), *take(rows, 'mask-radius')) for _ in names]
    result.shares, result.stages = [], []
    for _ in range(order+1):
        result.shares.append(take(rows, 'share'))
        result.stages.append((take(rows, 'mask-stages'), take(rows, 'convolution-stages')))
    check(not rows, 'unexpected producer output')
    for x in (result.root, result.taps):
        check(len(x) % 2 == 1 and x == x[::-1], 'even delivered taps')
    check(all(nearest(v, work) == v for v in result.root+result.taps), 'work precision')
    return result


def sensitivities(names, ratio, order, one_norm, error, gram_sum):
    """Attained scales per order in final units, from GLT-EQ-001 and -104."""
    mp.prec = 128
    rho = mp.mpf(ratio[0])/ratio[1]
    a = mp.mpf(3)**len(names)
    result = []
    for m in range(order+1):
        moment = max(1, rho**m*mp.mpf(2)**(mp.mpf(m)/2)*mp.gamma(mp.mpf(m+1)/2)/mp.sqrt(mp.pi))
        result.append(mp.sqrt(2*mp.sqrt(mp.pi)*rho)*a**(-m-mp.mpf(1)/2)*moment)
    front = (mp.pi*rho**2)**(-mp.mpf(1)/4)
    peak = [1, mp.exp(-mp.mpf(1)/2), 1]
    derivatives = [front*peak[r]*a**(r+mp.mpf(1)/2)/rho**r for r in range(3)]
    legs = mp.mpf(gram_sum.numerator)/gram_sum.denominator
    both = 2*one_norm+error
    result[0] = max(result[0], *derivatives, legs*mp.mpf(both.numerator)/both.denominator)
    return [fraction(+x) for x in result]


def check_shares(x, names, ratio, order, p, gram_sum):
    one_norm = sum(map(abs, x.taps))
    scales = sensitivities(names, ratio, order, one_norm, x.error, gram_sum)
    unit = power(-p)
    worst = [F(0)]*3
    for m, (row, scale) in enumerate(zip(x.shares, scales)):
        for i, (v, label) in enumerate(zip(row, ('root', 'mask', 'convolution'))):
            check(0 <= v <= F(1, 4), f'{label} share order {m}')
            worst[i] = max(worst[i], v)
        check(row[3] < 1, 'weighted residual')
        check(sum(row[:3])*unit*(1+power(-40)) >= row[5]*scale, f'observable scale order {m}')
    check(x.error == x.shares[0][5], 'amplitude bound')
    return worst, scales


def check_charges(x, line, root, p, scales):
    """Floors of each stage charge from mask taps, radii and preceding taps.

    All norms are recomputed here with the dilated weights. The relative
    margin 2^-40 covers the integer grids and the producer roundings, which
    are below 2^-200 relative at every work precision used.
    """
    bits, margin = line.bits, 1-power(-40)
    unit = power(-bits)
    orders = range(line.order+1)
    own, radii, before = [], [], []
    current = root
    for r, ((taps, radius), (center, error)) in enumerate(zip(x.masks, line.filters, strict=True)):
        stride = 3**r
        check(len(taps) == len(center) and radius > 0, 'mask range')
        for a, b in zip(taps, center):
            check(abs(a-F(b, 1 << bits)) <= radius+(error+1)*unit, f'mask input stage {r}')
        weights = [[(1 if k else F(1, 2))*2*(1+stride*k)**m for k in range(len(taps))]
                   for m in orders]
        own.append([sum(w*abs(c) for w, c in zip(row, taps)) for row in weights])
        radii.append([sum(row)*radius for row in weights])
        before.append([v*unit for v in weighted(current, line.order)])
        column = [scaled(c, bits) for c in taps]
        extent, reach = len(column)-1, len(current)-1
        current = [sum(current[abs(n-stride*k)]*column[abs(k)]
                       for k in range(-extent, extent+1) if abs(n-stride*k) <= reach) >> bits
                   for n in range(reach+stride*extent+1)]
    count = len(own)
    for m in orders:
        masks, sums = x.stages[m]
        check(len(masks) == len(sums) == count, 'stage charges')
        for r in range(count):
            later = math.prod((own[s][m]+radii[s][m] for s in range(r+1, count)), start=F(1))
            scale = scales[m]*power(p)*later*margin*before[r][m]
            terms = 2*len(x.masks[r][0])-1
            check(masks[r] >= radii[r][m]*scale, f'mask share floor stage {r} order {m}')
            check(sums[r] >= own[r][m]*terms*power(1-x.work)*scale,
                  f'convolution share floor stage {r} order {m}')
            check(4*count*max(masks[r], sums[r]) <= 1, f'stage split {r} order {m}')
        every = math.prod((a[m]+b[m] for a, b in zip(own, radii)), start=F(1))
        row = x.shares[m]
        check(row[0] >= row[4]*every*scales[m]*power(p)*margin, f'root share floor order {m}')
        for total, parts in ((row[1], masks), (row[2], sums)):
            check(sum(parts) <= total <= sum(parts)*(1+power(-40)), f'stage sum order {m}')


def weighted(values, order):
    return [abs(values[0])+2*sum((1+n)**m*abs(v) for n, v in enumerate(values) if n)
            for m in range(order+1)]


def residual(q, gram, order, bits):
    """Weighted norms of delta - q*S*q with integer convolution bounds."""
    values, error = correlate(q, 1, gram, bits)
    values[0] -= 1 << bits
    lower = [max(0, abs(v)-error) for v in values]
    upper = [abs(v)+error for v in values]
    unit = F(1, 1 << bits)
    return ([v*unit for v in weighted(lower, order)], [v*unit for v in weighted(upper, order)])


def gate(key, exceeded, expected):
    """Both directions: an unexpected refusal and an unexpected success fail."""
    check(expected or not exceeded, f'unexpected native refusal {key}')
    check(exceeded or not expected, f'expected native refusal accepted {key}')


def consume(probe, line, x, p, gram, checkpoints, goal=None, expected=False):
    """One rounding, then the actual finite metric in the destination type.

    The ceiling follows the accuracy goal, by default the destination bits. A
    refused row is evaluated again with a wide budget as evidence only, after
    the outcome was compared with the literal expectation.
    """
    stages = len(line.names)
    # Guard digits resolve radii of the far lags at larger destinations.
    bits = max(line.bits, 3*p+512) if p > 256 else line.bits
    unit = power(-p)
    ceiling = min(power(20-(goal or p)), power(-8))
    first = -(len(x.taps)//2)
    table, reference_fine = fine_table(probe, line.ratio, p), Fine(line.ratio, p)
    known = nearest(x.error*(1+power(-20)), 64)

    def request(budget):
        return run(probe, p, 'gram', *line.ratio, stages, first, 4096, budget, known,
                   *table.data(), *x.taps)

    exceeded = False
    try:
        rows, seconds = request(ceiling/2)
    except Refused as e:
        if e.args != ('numerical_failure', 'Gram budget'):
            raise
        exceeded = True
    gate((tuple(line.names), line.ratio, line.order, p), exceeded, expected)
    if exceeded:
        rows, seconds = request(F(1024))
    x.seconds += seconds
    y = consumed(rows)
    check(y.taps == [rounded(v, p) for v in x.taps], 'one destination rounding')
    # Two least normal numbers cover a bound below the destination range.
    least = power(PRECISIONS[p][0]+p) if p in PRECISIONS else 0
    check(known <= y.preparation <= known*(1+power(4-p))+2*least, 'preparation bound')
    stored = [abs(a-b) for a, b in zip(y.taps, x.taps, strict=True)]
    for n, (a, b) in enumerate(zip(stored, y.storage, strict=True)):
        check(a <= b, f'stored amplitude radius {n}')
    half = [scaled(v, bits) for v in y.taps[-first:]]
    fine_gram = gram if bits == line.bits else fine_overlaps(line.ratio, bits)
    reference_fine.check_received(y.fine, y.fine_radii, y.fine_tail, p)
    values, costs = y.values, y.radii
    actual, e = correlate(half, 1, fine_gram, bits)
    stride = 3**stages
    lags = (2*(len(half)-1)+len(y.fine)-1)//stride
    check(len(values) == lags+1, 'retained Gram lags')
    # Overlap mass beyond the retained fine series over the entire row.
    square, se = correlate(half, 1, [1 << bits], bits)
    dropped = 0
    for j in range(-lags-len(fine_gram)//stride-2, lags+len(fine_gram)//stride+3):
        for n in range(len(y.fine), len(fine_gram)):
            for k in (j*stride-n, j*stride+n):
                if abs(k) < len(square):
                    dropped += fine_gram[n]*max(0, abs(square[abs(k)])-se) >> bits
    one_norm = sum(map(abs, y.taps))
    check(y.omitted >= max(F(dropped, 1 << bits), one_norm**2*reference_fine.tail),
          'omitted fine overlaps')
    # Whole-row transfer floor. Smoothing uses exact taps and exact overlaps.
    reach = len(y.fine)-1
    overlaps = [scaled(v, bits) for v in reference_fine.low]
    mass = row_sum(reference_fine.low)+reference_fine.tail
    residue = [0]*stride
    count, exact_taps = len(y.taps), [scaled(v, bits) for v in y.taps]
    for n in range(-reach, count+reach):
        total = sum(exact_taps[i]*overlaps[abs(n-i)]
                    for i in range(max(0, n-reach), min(count, n+reach+1)))
        # Three units per pair cover both grids of the truncated factors.
        residue[n % stride] += max(0, (abs(total) >> bits)-3*(2*reach+1)*
                                   (1+math.ceil(one_norm)))
    local = sum(a*residue[i % stride] for i, a in enumerate(stored))*power(-bits)
    error = known+sum(stored)
    floor = 2*local+2*sum(stored)*one_norm*reference_fine.tail + \
        (2*known*one_norm+error**2)*mass
    check(y.transfer >= floor*(1-power(-40)), 'Gram transfer floor')
    # Defects of the delivered taps: exact overlaps, rounded overlaps, computed.
    distance = metric = exact_defect = rounded_defect = F(0)
    fine_values = [scaled(v, bits) for v in y.fine]
    for j in range(max(lags+1, len(actual)//stride)):
        exact = F(actual[j*stride] if j*stride < len(actual) else 0, 1 << bits)
        uncertainty = F(e+1, 1 << bits)
        weight = 2 if j else 1
        if j <= lags:
            check(abs(values[j]-exact)+uncertainty <= costs[j]+y.omitted, f'Gram lag {j}')
            distance += weight*(abs(values[j]-exact)+uncertainty)
            pairs = sum(s*(square[abs(j*stride-n)] if abs(j*stride-n) < len(square) else 0) +
                        (s*square[j*stride+n] if n and j*stride+n < len(square) else 0)
                        for n, s in enumerate(fine_values))
            rounded_defect += weight*abs(F(pairs, 1 << 2*bits)-(j == 0))
        else:
            distance += weight*abs(exact)
        exact_defect += weight*abs(exact-(j == 0))
        metric += weight*max(0, abs(exact-(j == 0))-uncertainty)
    check(distance <= y.arithmetic+y.omitted+lags*power(-bits+60), 'Gram row')
    check(metric <= y.transfer, 'delivered metric defect')
    total = row_sum(costs)
    check(total <= y.arithmetic <= total*(1+power(6-p)), 'row arithmetic')
    # The production comparison is inflated by at most five units.
    check(y.total > ceiling/2*(1-power(4-p)) if exceeded else y.total <= ceiling/2,
          'Gram destination budget')
    observed = row_sum([abs(v-(j == 0)) for j, v in enumerate(values)])
    check(abs(y.defect-observed) <= observed*power(5-p), 'reported row defect')
    check(observed <= y.total, 'certified row defect')
    # The metric of the exact line by stages, independently of flattening.
    staged, se = stage_rows(line, gram)
    for j in range(max(len(staged), lags+1)):
        v = F(staged[j] if j < len(staged) else 0, 1 << line.bits)
        margin = F(se, 1 << line.bits)+line.root_tail
        check(abs(v-(j == 0)) <= margin, f'stage overlap {j}')
        if j <= lags:
            check(abs(values[j]-v) <= costs[j]+y.omitted+y.transfer+margin,
                  f'staged Gram lag {j}')
    for (j, l), (v, radius) in zip(((0, 0), (-3, -2), (5, 3), (1, lags+2)), y.overlaps,
                                   strict=True):
        lag = abs(j-l)
        check(v == (values[lag] if lag <= lags else 0), 'overlap by site label')
        check(radius >= (costs[lag] if lag <= lags else 0)+y.omitted+y.transfer and
              abs(v-(j == l)) <= radius, 'overlap bound')
    level = None
    if checkpoints:
        chosen = sorted({0, 1, 2, lags})
        uncertainty = ceiling/64
        found, level = overlap_quadrature(line, half, chosen, uncertainty)
        for j, v in zip(chosen, found):
            check(abs(values[j]-v) <= costs[j]+y.omitted+uncertainty, f'quadrature lag {j}')
    result = Record()
    result.level, result.outcome = level, 'REFUSED' if exceeded else 'passed'
    result.shares = [float(v/(ceiling/2)) for v in (y.arithmetic, y.omitted, y.transfer, y.total)]
    result.defects = [float(v/(ceiling/2)) for v in (exact_defect, rounded_defect, observed)]
    return result


def rounded(v, p):
    """Nearest, ties to even, with the subnormal spacing of the type."""
    if PRECISIONS.get(p):
        least = power(PRECISIONS[p][0])
        spacing = max(least, power(top(v)-p+1)) if v else least
        return round(v/spacing)*spacing
    return nearest(v, p)


def top(v):
    n, d = abs(v.numerator), v.denominator
    return n.bit_length()-d.bit_length()


def check_doubled(line, records, claims):
    """The same reference at twice the bits, inside the tracked errors."""
    fine = Line(line.names, records, line.ratio, 2*line.bits, line.extent, claims)
    check(fine.bits <= 4096 and fine.extent >= line.extent, 'reference doubling')
    alias = sum(x.strip.tail(x.count-x.extent, 0, line.support)*line.norm +
                x.strip.tail(x.count-x.extent, 0) for x in (line, fine))
    for coarse, error, better, small in (
            (line.taps, line.tap_error, fine.taps, fine.tap_error),
            (line.line, line.line_error, fine.line, fine.line_error)):
        margin = F(error+1, 1 << line.bits)+F(small, 1 << fine.bits)+alias
        check(all(abs(F(a, 1 << line.bits)-F(b, 1 << fine.bits)) <= margin
                  for a, b in zip(coarse[:line.extent+1], better)), 'reference bits')


def case(probe, records, names, ratio, order, precisions, checkpoints, limit=False, done=None):
    for p in precisions:
        start, clock = time.monotonic(), cpu()
        x = prepare(probe, names, records, ratio, order, p)
        produced = x.seconds
        bits = max(512, x.work+160)
        extent = max(len(x.taps)//2, len(x.root)//2)
        claims = [(r[4], r[5]) for r in x.shares]
        line = Line(names, records, ratio, bits, extent, claims)
        check_doubled(line, records, claims)
        line.root_tail = 2*line.strip.tail(line.extent+1, 0)*F(max(line.taps), 1 << bits) * \
            len(line.taps)*line.norm**2
        gram = fine_overlaps(ratio, bits)
        gram_sum = F(gram[0]+2*sum(gram[1:]), 1 << bits)
        worst, scales = check_shares(x, names, ratio, order, p, gram_sum)
        root = [scaled(v, bits) for v in x.root[len(x.root)//2:]]
        half = [scaled(v, bits) for v in x.taps[len(x.taps)//2:]]
        check_charges(x, line, root, p, scales)
        tight = line.check_taps(root, half, *zip(*claims))
        below, above = residual(root, gram, order, bits)
        for m, (a, b, row) in enumerate(zip(below, above, x.shares)):
            check(b <= row[3], f'weighted residual order {m}')
        check(sum(x.root) >= x.mass > 0, 'positive inverse-root sum')
        levels = None
        if names == ['W212'] and p in checkpoints and p > 24:
            # The inverse root does not depend on the bank.
            k = len(root)-1
            levels = tap_quadrature(ratio, [F(v, 1 << bits) for v in line.taps[:k+1]],
                                    (0, 1, k//2, k) if limit else (0, 1))
        sample = check_samples(line, half, x.error)
        key = tuple(names), ratio, order, p
        # Only the extended matrix has expected refusals; the guarded runs never.
        row = consume(probe, line, x, p, gram, p in checkpoints,
                      expected=limit and key in REFUSALS)
        done = [] if done is None else done
        done.append((key, None))
        guarded = []
        if limit and p == 256:
            # The required 256-bit goal, with guard digits for cancellation.
            for wide in (512, 1024):
                other = consume(probe, line, x, wide, gram, False, goal=256)
                done.append((key, wide))
                guarded += [f'{wide}:{other.outcome}:{other.shares[3]:.2e}']
        print('->'.join(names), 'rho', '/'.join(map(str, ratio)), 'order', order, 'p', p,
              'work', x.work, 'retries', x.retries, 'radius', len(x.root)//2, len(x.taps)//2,
              'samples', x.counts[0], 'cosines', x.counts[1], 'products', x.counts[2],
              'exps', x.counts[3], 'oracle', line.count,
              'u', f'{float(max(r[3] for r in x.shares)):.2e}',
              'error', f'{float(x.error):.2e}',
              'shares', *(f'{float(v):.2e}' for v in worst),
              'actual/bound', *(f'{max(v):.2e}' for v in zip(*tight)), 'sample', f'{sample:.2e}',
              'gram', row.outcome, *(f'{v:.3e}' for v in row.shares),
              'defects', *(f'{v:.3e}' for v in row.defects), 'guard', *guarded,
              'quadrature', row.level, levels, 'CPU', f'{produced:.2f}',
              f'{x.seconds-produced:.2f}', f'{cpu()-clock:.2f}',
              'wall', f'{time.monotonic()-start:.2f}', flush=True)


# Contracts ----------------------------------------------------------------

def refused(kind, call, *args, message=None, label='', **options):
    try:
        call(*args, **options)
    except Refused as e:
        check(e.args[0] == kind and message in (None, e.args[1]),
              f'expected {kind} {message}, got {e.args}')
        return
    raise ValueError(f'accepted{label}: expected {kind}')


def transfers(probe, p):
    limits = PRECISIONS.get(p)
    one = F(1)
    values = [F(0), one, -one, one+power(-90), one+power(-180), one+power(-p), one+3*power(-p),
              -(one+power(-p)+power(-3*p)), 1-power(-p-1), 1-power(-p-1)+power(-4*p),
              F(12345678901234567891, 2**70), (2-power(-p-3))*power(40)]
    if limits:
        least = power(limits[0])
        values += [least, least/2, least*F(3, 2), least/2+least/2**40, least/4,
                   least*(2**(p-1)-F(1, 2)), least*(2**20+F(1, 2)), -least*F(5, 2),
                   (2-power(1-p))*power(limits[1]-1), (2-power(-p-1))*power(limits[1]-1),
                   (2-power(-p))*power(limits[1]-1), power(limits[1])]
    rows, _ = run(probe, p, 'transfer', len(values), *values)
    for v, row in zip(values, rows, strict=True):
        expected = rounded(v, p)
        if limits and abs(expected) >= power(limits[1]):
            check(row == ['error', 'numerical_failure'], 'transfer overflow')
            continue
        check(row[0] == 'stored', f'transfer refused {encode(v)}')
        stored, error = map(decode, row[1:])
        check(stored == expected, f'transfer rounding {encode(v)}')
        check(abs(stored-v) <= error <= abs(stored-v)+abs(v)*power(-p-7) +
              (power(limits[0]+8) if limits and abs(v) < power(limits[0]+p+8) else 0),
              'transfer error')


def raw(probe, p, ratio, stages, taps, table, known=F(0), budget=F(1024), halo=4096, first=None):
    """A finite contraction of the given taps, not a certified line."""
    first = -(len(taps)//2) if first is None else first
    rows, _ = run(probe, p, 'gram', *ratio, stages, first, halo, budget, known, *table.data(),
                  *taps)
    return consumed(rows)


def tree(leaves, p):
    """Rounded value, sum of absolute computed nodes and inherited radius."""
    if len(leaves) == 1:
        return leaves[0]
    half = len(leaves)//2
    a, b = tree(leaves[:half], p), tree(leaves[half:], p)
    value = rounded(a[0]+b[0], p)
    return value, a[1]+b[1]+abs(value), a[2]+b[2]


def replay(taps, fine, radii, p, stride):
    """Both fixed trees in exact fractions: values and running radii.

    With u = 2^-p a computed node z costs u/(1-u) |z|. Radii are the exact
    formulas, before any inflation by production.
    """
    alpha, radius, reach = F(1, 2**p-1), len(taps)//2, len(fine)-1
    count = len(taps)

    def contract(second, spread, sites):
        leaves = []
        for i, k in sites:
            value = rounded(taps[i]*second[abs(k)], p)
            leaves.append((value, abs(value), abs(taps[i])*spread[abs(k)]))
        value, nodes, inherited = tree(leaves, p)
        return value, inherited+alpha*nodes

    smooth = [contract(fine, radii, [(i, n+radius-i) for i in range(count)
                                     if abs(n+radius-i) <= reach])
              for n in range(radius+reach+1)]
    v, b = map(list, zip(*smooth))
    lags = (2*radius+reach)//stride
    rows = [contract(v, b, [(i, i-radius-j*stride) for i in range(max(0, j*stride-reach), count)])
            for j in range(lags+1)]
    return v, b, rows


def transfer_terms(x, v, b, stride, storage, prepared, tail, mass):
    """Item 5 of the error model from smoothed values and radii, not inflated."""
    one_norm, middle, last = sum(map(abs, x.taps)), len(x.taps)//2, len(v)-1
    error = prepared+sum(storage)
    local = sum(e*sum(abs(v[abs(n)])+b[abs(n)] for n in range(-last, last+1)
                      if (n-i+middle) % stride == 0) for i, e in enumerate(storage))
    return 2*local+2*sum(storage)*one_norm*tail+2*prepared*one_norm*mass+error**2*mass


def term_contracts(probe, p):
    """One small row per charge that is negligible in every genuine row.

    The tables are declared inputs, not Gaussians: exact overlaps, and a tail
    bound chosen freely. The row must charge what the table declares.
    """
    ratio, unit = RATIOS['1'], power(-p)

    def measure(name, taps, overlaps, tail, known=F(0), stages=1, budget=F(1024)):
        table = Table(ratio, p, overlaps, overlaps, power(-4*p), tail)
        x = raw(probe, p, ratio, stages, taps, table, known, budget)
        check(x.fine == overlaps and not any(x.fine_radii), 'declared overlaps')
        check(x.fine_tail >= tail, 'received tail floor')
        v, b, rows = replay(x.taps, overlaps, x.fine_radii, p, 3**stages)
        check([a for a, _ in rows] == x.values, f'{name}: fixed pairwise trees')
        storage = [abs(a-c) for a, c in zip(x.taps, taps, strict=True)]
        low = transfer_terms(x, v, b, 3**stages, storage, known, tail, row_sum(overlaps)+tail)
        check(low <= x.transfer, f'{name} floor')
        return table, x, v, b, rows

    # A tail of order one that rounds down, seen by one inexact or one prepared tap.
    pair, tail = [F(1), F(1, 2)], 1+unit/2
    check(rounded(tail, p) < tail, 'tail rounds down')
    measure('stored error times omitted tail', [1+unit/2], pair, tail)
    measure('omitted tail in the Gram mass', [F(1)], pair, tail, F(1, 8))
    # The smoothed value at the only inexact tap cancels to a few units of either
    # sign, so that its radius is a visible part of the localized sum.
    near = F(4*(2**p//6), 2**p)
    for sign, label in ((1, 'positive'), (-1, 'negative')):
        side = -sign*F(3, 4)
        name = f'smoothing radius at a {label} value'
        _, x, v, b, _ = measure(name, [F(1), side, sign*(1+unit/2), side, F(1)],
                                [F(1), near], power(1-4*p), stages=2)
        check(0 < sign*v[0] < 4*b[0], 'cancelled smoothing')
    # The arithmetic bound is lost in the rounded sum of the three bounds. The
    # budget is the omitted part alone, and the exact arithmetic floor is positive.
    table, x, _, _, rows = measure('absorbed arithmetic', [F(1)], pair, F(1024),
                                  budget=F(4096))
    check(rows[0][1] > 0 == x.transfer and
          rounded(x.omitted+x.arithmetic, p) == x.omitted, 'absorbed arithmetic')
    refused('numerical_failure', raw, probe, p, ratio, 1, [F(1)], table, budget=x.omitted,
            message='Gram budget', label=' budget below the exact sum of bounds')
    if p not in PRECISIONS:
        return
    # Products below the least normal number: only the counted allowance of item 2,
    # two least normal numbers for every node of the second tree, is left.
    least, tiny = power(PRECISIONS[p][0]+p-1), power(PRECISIONS[p][0]//2+9)
    _, x, _, _, rows = measure('underflow', [tiny]*3, pair, power(1-4*p))
    check(max(x.values) < least and len(rows) == 2, 'subnormal row')
    for j, (leaves, (_, floor), radius) in enumerate(zip((3, 1), rows, x.radii, strict=True)):
        check(floor+2*(2*leaves-1)*least <= radius, f'underflow allowance, lag {j}')


def row_contracts(probe, p, native):
    """Trees, transfer terms and budget against the exact formulas."""
    ratio, near = RATIOS['5/4'], 1+power(10-p)
    table, reference_fine = fine_table(probe, ratio, p, native), Fine(ratio, p)
    # Positive taps, no cancellation. The first set is inexact at every target,
    # with different storage radii in the residue classes of the stride.
    third = F((1 << 3*p)//3, 1 << 3*p)
    inexact = [third/2**k*(1+F(k*k, 256)) for k in range(5)]
    for name, half, known, stages in (
            ('stored', inexact, F(0), 1), ('stored', inexact, F(0), 2),
            ('prepared', [F(3, 4), F(1, 2), F(1, 4), F(1, 8)], F(1, 8), 1),
            ('joint', inexact, power(-p-2), 1)):
        taps, stride = half[:0:-1]+half, 3**stages
        x = raw(probe, p, ratio, stages, taps, table, known)
        reference_fine.check_received(x.fine, x.fine_radii, x.fine_tail, p)
        check(x.taps == [rounded(v, p) for v in taps], 'contract rounding')
        v, b, rows = replay(x.taps, x.fine, x.fine_radii, p, stride)
        check([a for a, _ in rows] == x.values, f'{name} row: fixed pairwise trees')
        check(any(x.fine_radii) and len(rows) > 1, 'resolved tree fixture')
        for j, ((_, floor), radius) in enumerate(zip(rows, x.radii, strict=True)):
            check(floor <= radius, f'running radius floor, lag {j}')
            check(radius <= floor*near, f'running radius excess, lag {j}')
        total = row_sum(x.radii)
        check(total <= x.arithmetic <= total*near, 'contract row arithmetic')
        one_norm = sum(map(abs, x.taps))
        exact = [abs(a-c) for a, c in zip(x.taps, taps)]
        check(name == 'prepared' or 0 not in exact, 'inexact fixture')

        low = transfer_terms(x, v, b, stride, exact, known, reference_fine.tail,
                             row_sum(reference_fine.low)+reference_fine.tail)
        high = transfer_terms(x, v, b, stride, x.storage, x.preparation, x.fine_tail,
                              row_sum([a+c for a, c in zip(x.fine, x.fine_radii)])+x.fine_tail)
        check(low <= x.transfer, f'transfer floor, {name} errors')
        check(x.transfer <= high*near, f'transfer excess, {name} errors')
        square = one_norm**2
        check(square*reference_fine.tail <= x.omitted <= square*x.fine_tail*near, 'omitted floor')
        # The budget compares the sum of all three, exactly once.
        below, above = (rounded(x.total*(1+s*power(6-p)), p) for s in (-1, 1))
        check(below < x.total < above < 2*below, 'budget bracket')
        refused('numerical_failure', raw, probe, p, ratio, stages, taps, table, known, below,
                message='Gram budget')
        y = raw(probe, p, ratio, stages, taps, table, known, above)
        check((y.values, y.total) == (x.values, x.total), 'budget changes no number')


def table_contracts(probe, p, native):
    ratio, one = RATIOS['1'], [F(1)]
    good = fine_table(probe, ratio, p, native)
    raw(probe, p, ratio, 1, one, good)

    def broken(**changes):
        bad = Table(ratio, p, good.lower[:], good.upper[:], good.omitted, good.tail)
        for name, value in changes.items():
            setattr(bad, name, value)
        return bad

    ends = good.lower, good.upper
    shorter = [v[:-1] for v in ends]
    swapped = [good.upper[1], good.lower[1]]
    check(swapped[0] > swapped[1], 'resolved table width')
    for bad in (broken(lower=shorter[0]), broken(upper=shorter[1]),
                broken(lower=shorter[0], upper=shorter[1]),
                broken(cutoff=good.cutoff-1), broken(p=p+1), broken(ratio=(2, 2)),
                broken(ratio=(5, 4)), broken(tail=good.omitted), broken(tail=-good.tail),
                broken(omitted=F(0)), broken(omitted=power(4-2*p), tail=power(6-2*p)),
                broken(lower=[1-power(-3*p), *ends[0][1:]]),
                broken(lower=[-v for v in ends[0]]),
                broken(lower=[ends[0][0], swapped[0], *ends[0][2:]],
                       upper=[ends[1][0], swapped[1], *ends[1][2:]])):
        refused('invalid_input', raw, probe, p, ratio, 1, one, bad,
                message='Invalid fine overlap table')
    wide = [ends[1][0], ends[1][1]*(1+power(2-p)), *ends[1][2:]]
    refused('numerical_failure', raw, probe, p, ratio, 1, one,
            broken(upper=[F(v.numerator, v.denominator) for v in wide]),
            message='Unresolved fine overlap')


def contracts(probe, records, precisions):
    # The gate itself, both ways, on one listed and one other key.
    listed, other = (('W660',), (5, 4), 12, 53), (('W212',), (1, 1), 2, 24)
    check(listed in REFUSALS and other not in REFUSALS and len(REFUSALS) == 9, 'refusal keys')
    for key, exceeded, words in ((other, True, 'unexpected native refusal'),
                                 (listed, False, 'expected native refusal accepted')):
        gate(key, not exceeded, not exceeded)
        try:
            gate(key, exceeded, key in REFUSALS)
        except ValueError as e:
            check(str(e).startswith(words), 'gate reason')
        else:
            raise ValueError('gate accepted a wrong outcome')
    native = 256 not in precisions
    for p in precisions:
        transfers(probe, p)
        row_contracts(probe, p, native)
        term_contracts(probe, p)
        table_contracts(probe, p, native)
        # A raw contraction, not a certified line: no identity shortcut.
        budget, unit = F(1, 4), RATIOS['1']
        table = fine_table(probe, unit, p, native)
        x = raw(probe, p, unit, 1, [F(2)], table, budget=budget)
        mp.prec = 400
        for j, v in enumerate(x.values):
            exact = fraction(4*mp.exp(-mp.mpf(9*j*j)/4))
            check(abs(v-exact) <= power(8-p), f'raw squared norm {j}')
        # Both legs and their product are nearly attained at a narrow width.
        narrow = fine_table(probe, (1, 4), p, native)
        x = raw(probe, p, (1, 4), 1, [F(2)], narrow, F(1), F(100))
        check(9-4 <= x.transfer <= F(13, 2), 'overlap error legs and product')
        refused('numerical_failure', raw, probe, p, unit, 1, [F(2)], table,
                budget=power(-p-8), message='Gram budget')
        refused('unsupported', raw, probe, p, unit, 1, [F(1, 8)]*7, table, budget=budget, halo=1)
        refused('numerical_failure', raw, probe, p, unit, 1, [F(1), F(1), F(2)], table,
                budget=budget)
        # No certified positive sum, although this budget covers the row.
        refused('numerical_failure', raw, probe, p, unit, 1, [-F(1, 2), F(1), -F(1, 2)], table,
                budget=F(64))
        refused('invalid_input', raw, probe, p, unit, 1, [F(1)], table, -F(1), budget)
        refused('invalid_input', raw, probe, p, (0, 1), 1, [F(1)], table, budget=budget)
    if 256 not in precisions:
        return
    bits, order = 256, 4
    deep = 1024
    for ratio in RATIOS.values():
        gram = fine_overlaps(ratio, deep)
        # Inverse on a short ring, cut to the line: a legal but poor candidate.
        # The inverse of a coarsely cut Gram sequence has nearly no residual
        # against that sequence: the omitted terms are the whole error.
        for period, cutoff in ((64, power(-260)), (128, power(-24)), (128, power(-260)),
                               (128, power(-600))):
            cut = next(n for n, v in enumerate(gram)
                       if n and F((1+n)**order*v, 1 << deep) < cutoff)
            s, _ = transform(gram[:cut], 3, period, deep)
            ring = inverse([math.isqrt((1 << 3*deep)//v) for v in s], 1, period, deep)[0]
            q = [nearest(F(v, 1 << deep), bits) for v in ring[:period//2]]
            check(sum(q)*2 > q[0], 'ring sum')
            below, above = residual([scaled(v, deep) for v in q], gram, order, deep)
            data = (*ratio, order, cutoff, len(q), *q)
            if below[-1] >= 1:
                refused('numerical_failure', run, probe, bits, 'certify', *data)
                continue
            rows, _ = run(probe, bits, 'certify', *data)
            fine, tail, norm, cost = (take(rows, s) for s in ('fine', 'tail', 'norm', 'cost'))
            claim, mass = take(rows, 'residual'), take(rows, 'mass')
            check(len(fine) == cut, 'Gram cutoff')
            exact = weighted(q, order)
            omitted = [2*F(sum((1+n)**m*v for n, v in enumerate(gram) if n >= len(fine)), 1 << deep)
                       for m in range(order+1)]
            # The Gram cost by its terms. At the last cutoff the omitted terms are
            # far below the radii, so neither can hide the other.
            kept = weighted(fine, order)
            gaps = [max(0, abs(v-F(s, 1 << deep))-power(-deep)) for v, s in zip(fine, gram)]
            radii = weighted(gaps, order)
            check(min(radii) > 0, 'resolved Gram radii')
            chain = (len(q)-1+2*(len(fine)-1)+8)*power(1-bits)
            for m in range(order+1):
                check(cost[m] >= chain*kept[m]+radii[m]+omitted[m], f'certificate Gram cost {m}')
                check(exact[m] <= norm[m] <= exact[m]*(1+power(-200)), f'weighted tap norm {m}')
                check(omitted[m] <= tail[m] <= 2*omitted[m]+power(100-deep),
                      f'omitted Gram norm {m}')
                check(above[m] <= claim[m] <= above[m]+3*norm[m]**2*tail[m]+power(-150),
                      f'residual of a ring candidate {m}')
            check(mass[0] <= q[0]+2*sum(q[1:]) and mass[0] > 0, 'ring candidate mass')
            u = claim[-1]
            correction, = take(rows, 'correction')
            mp.prec = 256
            v = mp.mpf(u.numerator)/u.denominator
            target = fraction(v/(mp.sqrt(1-v)*(1+mp.sqrt(1-v))))*norm[-1]
            check(target*(1-power(-200)) <= correction <= target*(1+power(-200)), 'correction norm')
    # A fresh process repeats the preparation exactly.
    first, second = (prepare(probe, ['W212'], records, RATIOS['3/4'], 2, 24) for _ in range(2))
    check((first.taps, first.root, first.shares) == (second.taps, second.root, second.shares),
          'fresh process')
    # The bare delta leaves the whole off-site metric: norm at least one.
    refused('numerical_failure', run, probe, bits, 'certify', 1, 1, 0, power(-260), 1, F(1))
    ratio = RATIOS['3/4']
    refused('not_converged', prepare, probe, ['W212'], records, ratio, 2, 24, radius=64)
    refused('not_converged', prepare, probe, ['W212'], records, ratio, 2, 24, samples=256)
    refused('retry exhaustion', prepare, probe, ['W872'], records, ratio, 18, 24, doublings=0)
    refused('invalid_input', prepare, probe, ['W212'], records, ratio, -1, 24)
    refused('unsupported', prepare, probe, ['W1092'], {'W1092': records['W872']}, ratio, 2, 24)


def planning():
    """Recompute the documented first-omitted radii at order 18."""
    for ratio, radius in (((3, 4), 1620), ((1, 1), 2990), ((5, 4), 4820)):
        check(Strip(ratio).tail(radius+1, 18) < power(-320), 'planned radius')


def eigensolves(ratio):
    """Growing nonperiodic roots approach the central line tap."""
    bits = 256
    gram = fine_overlaps(ratio, 416)
    s, _ = transform(gram, 3, 8192, 416)
    q = inverse([math.isqrt((1 << 3*416)//v) for v in s], 1, 8192, 416)[0]
    mp.prec = bits
    errors = []
    for n in (17, 33, 65):
        a = mpmath.matrix(n, n)
        for i in range(n):
            for j in range(n):
                k = abs(i-j)
                a[i, j] = mp.ldexp(gram[k], -416) if k < len(gram) else 0
        values, vectors = mp.eigsy(a)
        c = n//2
        central = [sum(vectors[c, k]*vectors[c+i, k]/mp.sqrt(values[k]) for k in range(n))
                   for i in (0, 1)]
        errors.append(max(abs(v-mp.ldexp(q[i], -416)) for i, v in enumerate(central)))
    check(errors[0] > errors[1] > errors[2], 'eigensolve convergence')
    print('eigensolves', ratio, *(mp.nstr(e, 3) for e in errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('probe', type=Path)
    parser.add_argument('--precisions', type=int, nargs='+', required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--contracts', action='store_true')
    mode.add_argument('--line', nargs='+', choices=[n for n in iso.CLASSES if n != 'W1092'])
    mode.add_argument('--long', choices=RATIOS)
    parser.add_argument('--group', choices=('single', 'wide', 'mixed', 'high'), default='single')
    parser.add_argument('--ratio', choices=RATIOS, default='1')
    parser.add_argument('--order', type=int)
    args = parser.parse_args()
    records = iso.pinned(args.records)
    if args.contracts:
        planning()
        contracts(args.probe, records, args.precisions)
    elif args.line:
        order = 2*min(map(low, args.line)) if args.order is None else args.order
        case(args.probe, records, args.line, RATIOS[args.ratio], order, args.precisions, (53,))
    else:
        ratio, done = RATIOS[args.long], []
        if args.group == 'single':
            eigensolves(ratio)
        for names, order in LINES[args.group]:
            check(args.group == 'high' or order == 2*min(map(low, names)), 'highest order')
            case(args.probe, records, list(names), ratio, order, args.precisions,
                 () if args.group == 'high' else (24, 53, 113), True, done)
        expected = [((names, ratio, order, p), wide) for names, order in LINES[args.group]
                    for p in args.precisions
                    for wide in ((None, 512, 1024) if p == 256 else (None,))]
        check(len(set(done)) == len(done) and sorted(done, key=str) == sorted(expected, key=str),
              'extended inventory')
        print('inventory', args.long, args.group, len(done), 'rows',
              sum(key in REFUSALS for key, _ in done if _ is None), 'expected refusals')
    print('peak child KiB', resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
          'checker KiB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == '__main__':
    main()
