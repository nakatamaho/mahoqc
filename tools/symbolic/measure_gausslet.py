#!/usr/bin/env python3
"""G0 D, independent numerical verification, not symbolic proof.

GLT-EQ-001/003/004/005 -> GLT-EQ-104/105/106, docs/derivations/gausslet/gausslet.md,
under GLT-AS-001: infinite uniform line, positive spacing and width, certified
finite masks. Records of docs/verification/gausslet.md, "Approximation
measurements (D)". References come from the transform taps of the part C
verifier, from power series of the generating functions and from quadrature;
no C++ value enters one. Lengths are x = t/a unless stated otherwise.
"""
import argparse
from fractions import Fraction as F
import math
from pathlib import Path
import resource
import subprocess
import time

from mpmath import mp

import isolate_gausslet as iso
from isolate_gausslet import check
import orthogonalize_gausslet as ortho
from orthogonalize_gausslet import RATIOS, Refused, decode, fraction, low, rounded, scaled
from refine_gausslet import cpu, encode, power

EXPONENTS = {'point': (12, 14, 16), 'area': 12, 'moment': 20, 'metric': 20,
             'reconstruction': 18, 'smooth': 18}


def ceiling(name, goal, r=None):
    b = EXPONENTS[name] if r is None else EXPONENTS[name][r]
    return min(power(b-goal), power(-8))


def real(x):
    return mp.mpf(x.numerator)/x.denominator


# Prepared lines -----------------------------------------------------------

class Prepared:
    """Work-precision taps and weighted error norms of one line."""

    def __init__(self, probe, names, records, ratio, order, p, bits=0, known=None):
        self.names, self.ratio, self.order, self.p = names, ratio, order, p
        self.stride = 3**len(names)
        self.seconds = 0
        self.bases = {}
        if known:  # the same production line, another reference
            self.taps, self.work, self.claims = known.taps, known.work, known.claims
            extent = known.line.extent
        elif probe:
            x = ortho.prepare(probe, names, records, ratio, order, p)
            self.taps, self.seconds, self.work = x.taps, x.seconds, x.work
            self.claims = [(r[4], r[5]) for r in x.shares]
            extent = max(len(x.root), len(x.taps))//2
        else:
            # Test-only line for builds without MPFR, from the reference itself.
            # Start where the weighted terms already decrease.
            self.work, extent = 512, 8*self.stride+16*(order+1)
            goal = power(-p-8)
            while ortho.Strip(ratio).tail(extent-8*self.stride, order) > goal:
                extent += 16
            self.claims = [(goal, goal)]*(order+1)
        self.bits = bits or max(512, 2*p+64, self.work+160)
        # One reference length for all destinations; the rest is below 2^-300.
        strip = ortho.Strip(ratio)
        while strip.tail(extent+1, order, 9*self.stride) > power(-310):
            extent += 32
        self.line = ortho.Line(names, records, ratio, self.bits, extent, self.claims)
        if not probe:
            half = [F(v, 1 << self.bits) for v in self.line.line[:extent+1]]
            errors = self.line.excess([scaled(v, self.bits) for v in half], self.line.line,
                                      self.line.line_error, self.line.support, self.line.norm)
            self.taps = half[:0:-1]+half
            self.claims = [(e, e) for e in errors]
        else:
            half = [scaled(v, self.bits) for v in self.taps[len(self.taps)//2:]]
            errors = self.line.excess(half, self.line.line, self.line.line_error,
                                      self.line.support, self.line.norm)
        # Upper bounds in a few digits, never below the claimed ones.
        self.weighted = [iso.nearest(e*(1+power(-20)), 64) for _, e in self.claims]
        for m, (a, b) in enumerate(zip(errors, self.weighted, strict=True)):
            check(a <= b, f'weighted preparation error, order {m}')
        self.table = ortho.fine_table(probe, ratio, p) if probe else None

    def data(self, probe, p, a, budgets, sites=4096, extent=4096, weighted=None, changes=()):
        table = ortho.fine_table(probe, self.ratio, p, native=not probe)
        weighted = self.weighted if weighted is None else weighted
        return [a, *self.ratio, len(self.names), sites, extent, *budgets, len(weighted),
                *weighted, *table.data(), -(len(self.taps)//2), *self.taps, len(changes),
                *(v for change in changes for v in change)]


def budgets(goal, share=F(1, 2)):
    return [ceiling('point', goal, r)*share for r in range(3)] + \
        [ceiling(n, goal)*share for n in ('area', 'moment', 'metric')]


def run(probe, p, data, commands):
    """One destination process. A refusal of one command is a value."""
    text = ' '.join(encode(v) if isinstance(v, F) else str(v)
                    for v in [*data, *(w for c in commands for w in c)])
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    done = subprocess.run([probe, str(p)], input=text, text=True, stdout=subprocess.PIPE)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    seconds = after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime
    rows = [line.split() for line in done.stdout.splitlines()]
    if done.returncode == 3:
        raise Refused(rows[-1][1], ' '.join(rows[-1][2:]))
    check(done.returncode == 0 and rows.pop(0) == ['line'], 'probe status')
    return rows, seconds


def pairs(row):
    """Values with their bounds."""
    v = [decode(s) for s in row[1:]]
    return list(zip(v[::2], v[1::2], strict=True))


# References ---------------------------------------------------------------

class Samples(ortho.Samples):
    """One exponential pair per offset; the squares of n come from a table."""

    def kernel(self, x):
        if x not in self.gauss:
            reach = self.reach+2
            # Rounding of the table grows by exp(|f n|/rho^2), |f| < 1.
            guard = 96+3*reach*self.line.ratio[1]**2//(2*self.line.ratio[0]**2)
            wide = self.bits+guard
            mp.prec = wide+32
            square = real(F(*self.line.ratio))**2
            if not hasattr(self, 'table'):
                self.table = [int(mp.nint(mp.ldexp(mp.exp(-n*n/(2*square)), wide)))
                              for n in range(reach)]
            f = real(x)
            front = int(mp.nint(mp.ldexp(mp.exp(-f*f/(2*square)), wide)))
            steps = [int(mp.nint(mp.ldexp(mp.exp(s*f/square), wide))) for s in (1, -1)]
            values = {}
            for sign, step in zip((1, -1), steps):
                g = front
                for n in range(reach):
                    values[sign*n] = g*self.table[n] >> wide
                    g = g*step >> wide
            rows = [[], [], []]
            top, bottom = self.line.ratio
            for n in range(1-reach+1, reach):
                y, g = (x-n)*F(bottom, top), values[n]
                p, q = y.numerator, y.denominator
                rows[0].append(g >> guard)
                rows[1].append((-p*bottom*g//(q*top)) >> guard)
                rows[2].append(((p*p-q*q)*bottom**2*g//(q*top)**2) >> guard)
            self.gauss[x] = rows
        return self.gauss[x]


class Reference:
    """The exact line in units x = t/a, from the transform taps."""

    def __init__(self, prepared):
        self.line, self.stride, self.bits = prepared.line, prepared.stride, prepared.bits
        self.ratio = prepared.ratio
        self.samples = Samples(self.line, self.line.filters)
        self.amplitudes = [scaled(fraction(v), self.bits) for v in self.scales()]
        self.cache = {}
        one = sum(map(abs, self.line.line[:self.line.extent+1]))*2
        # Rounded kernels, products, taps and the strip tail of the rest.
        tail = 2*self.line.strip.tail(self.line.extent+1, 0, self.line.support)*self.line.norm
        count = 2*self.samples.reach+2
        self.fine_error = (F(one, 1 << self.bits)+count*(self.line.line_error+3)+4) * \
            power(-self.bits)+tail
        self.errors = [2*fraction(v)*self.fine_error+4*power(-self.bits) for v in self.scales()]

    def scales(self):
        mp.prec = self.bits+64
        rho = mp.mpf(self.ratio[0])/self.ratio[1]
        front = (mp.pi*rho**2)**(-mp.mpf(1)/4)
        return [front*mp.mpf(self.stride)**(r+mp.mpf(1)/2) for r in range(3)]

    def __call__(self, x):
        """phi and two derivatives, scaled integers; errors in self.errors."""
        if x not in self.cache:
            v = self.samples.expand(self.line.line[:self.line.extent+1], x*self.stride)
            self.cache[x] = [a*b >> self.bits for a, b in zip(v, self.amplitudes)]
        return self.cache[x]

    def value(self, x, r=0):
        return F(self(x)[r], 1 << self.bits)


def multiply(a, b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a))]


def moments(prepared, order, bits):
    """GLT-EQ-104 as a power series at zero, in units a^(m+1/2)."""
    mp.prec = bits+128
    n = order+1
    rho = mp.mpf(prepared.ratio[0])/prepared.ratio[1]
    gram = ortho.fine_overlaps(prepared.ratio, bits)

    def series(values, step=1):
        return [mp.ldexp(sum(v*(k*step)**m*(1 if k == 0 else 2) for k, v in enumerate(values)),
                         -bits)/mp.factorial(m) if m % 2 == 0 else mp.mpf(0) for m in range(n)]

    s = series(gram)
    # q^2 s = 1 term by term.
    q = [1/mp.sqrt(s[0])]
    inverse = [1/s[0]]
    for m in range(1, n):
        inverse.append(-sum(s[k]*inverse[m-k] for k in range(1, m+1))/s[0])
        q.append((inverse[m]-sum(q[k]*q[m-k] for k in range(1, m)))/(2*q[0]))
    total = multiply(q, [(rho**2/2)**(m//2)/mp.factorial(m//2) if m % 2 == 0 else mp.mpf(0)
                         for m in range(n)])
    for r, (c, _) in enumerate(prepared.line.filters):
        total = multiply(total, series([mp.mpf(v)*mp.mpf(2)**(bits-prepared.bits) for v in c],
                                       3**r))
    front = mp.sqrt(2*mp.sqrt(mp.pi)*rho)
    return [front*mp.factorial(m)*total[m]*mp.mpf(prepared.stride)**(-m-mp.mpf(1)/2)
            for m in range(n)]


# Smooth integrals ---------------------------------------------------------

TESTS = [('constant', F(0)), ('cosine', F(0)), ('cosine', F(1, 3)),
         ('gaussian', F(0)), ('gaussian', F(1, 3))]
SCALES = (1, 2, 4, 8)
PARTS = 8  # least number of mesh points per fine spacing


class Tables:
    """Test functions on the mesh k/(parts stride), by recurrences in integers."""
    cache = {}

    def __new__(cls, stride, scale, last, bits):  # stride times parts
        key = stride, scale, bits
        if key not in cls.cache or cls.cache[key].last < last:
            self = cls.cache[key] = super().__new__(cls)
            self.last = last
            self.rows = [self.build(kind, c, stride, scale, last, bits+64)
                         for kind, c in TESTS[1:]]
        return cls.cache[key]

    @staticmethod
    def build(kind, c, stride, scale, last, wide):
        mp.prec = wide+32
        step, unit = mp.mpf(1)/(stride*scale), mp.ldexp(1, wide)
        shift = mp.mpf(c.numerator)/c.denominator/scale

        def integer(v):
            return int(mp.nint(v*unit))

        def half(sign):
            values = []
            if kind == 'cosine':
                x, y = integer(mp.cos(shift)), integer(-sign*mp.sin(shift))
                a, b = integer(mp.cos(step)), integer(mp.sin(step))
                for _ in range(last+1):
                    values.append(x >> 64)
                    x, y = (x*a-y*b) >> wide, (x*b+y*a) >> wide
            else:
                x = integer(mp.exp(-shift**2/2))
                r = integer(mp.exp(-step**2/2+sign*step*shift))
                q = integer(mp.exp(-step**2))
                for _ in range(last+1):
                    values.append(x >> 64)
                    x, r = x*r >> wide, r*q >> wide
            return values

        return half(-1)[:0:-1]+half(1)


class Mesh:
    """phi and derivatives on the mesh; trapezoid sums of entire integrands.

    The Poisson remainder of a primitive of width s times waves of total
    number at most 2 and Gaussians of total rate at most 1 is Gaussian in the
    first mesh frequency. Products of two primitives have width s/sqrt(2).
    """

    def __init__(self, ref, parts=PARTS):
        line, bits, stride = ref.line, ref.bits, ref.stride
        self.ref, self.bits, self.stride, self.parts = ref, bits, stride, parts
        extent = line.extent
        while extent > 64 and line.strip.tail(extent-31, 0, line.support)*line.norm < power(-290):
            extent -= 32
        full = line.line[extent:0:-1]+line.line[:extent+1]
        reach = ref.samples.reach
        padded = [0]*(2*reach+2)+full+[0]*(2*reach+2)
        self.last = parts*(extent+reach)
        rows = [[0]*(2*self.last+1) for _ in range(3)]
        for part in range(parts):
            kernels = ref.samples.kernel(F(part, parts))
            width = len(kernels[0])
            for base in range(-extent-reach, extent+reach+1):
                k = parts*base+part+self.last
                if k > 2*self.last:
                    continue
                # Sites base-reach ... base+reach+1.
                first = base-reach+extent+2*reach+2
                window = padded[first:first+width]
                for r in range(3):
                    rows[r][k] = (sum(map(int.__mul__, window, kernels[r])) >> bits) * \
                        ref.amplitudes[r] >> bits
        self.rows = rows
        self.step = F(1, parts*stride)
        rho = ref.ratio[0]/ref.ratio[1]
        exponent = min((2*math.pi*parts*rho-2*rho/stride)**2/2/(1+2*(rho/stride)**2),
                       (2*math.pi*parts*rho)**2/4)
        check(exponent > 300*math.log(2), 'mesh remainder')
        self.error = power(-250)  # above remainder, omitted taps and rounding

    def integral(self, values, shift=0):
        return F(sum(values), 1 << self.bits)*self.step

    def smooth(self, scale, j, weight):
        """All defects in the order of the probe."""
        bits, n, shift = self.bits, self.last, self.parts*self.stride*j
        tables = Tables(self.parts*self.stride, scale, n+self.parts*self.stride, bits)
        middle = tables.last
        phi = self.rows[0]
        rows = [t[middle-n+shift:middle+n+1+shift] for t in tables.rows]
        first = [phi]+[[a*b >> bits for a, b in zip(phi, r)] for r in rows]
        single = [self.integral(v)/weight for v in first]
        one = 1 << bits
        site = [F(1)]+[F(t[middle+shift], one) for t in tables.rows]
        both = {}
        for u in range(5):
            for f in range(u, 5):
                both[u, f] = single[f] if u == 0 else \
                    F(sum(map(int.__mul__, first[u], rows[f-1])), one*one)*self.step/weight
        return [single[f]-site[f] for f in range(5)] + \
            [both[min(u, f), max(u, f)]-single[u]*single[f] for u in range(5) for f in range(5)]

    def absolute_moment(self, m):
        """Integral of |phi| |x|^m and an estimate of its uncertainty.

        A sign change is moved to its linear interpolate. The rest of the
        error starts with a fixed multiple of the squared mesh.
        """
        scale = 1 << self.bits
        full = [v/scale for v in self.rows[0]]

        def sums(step):
            first = self.last % step
            v, h = full[first::step], step*float(self.step)
            x = [abs(k-self.last)*float(self.step) for k in range(first, len(full), step)]
            total = [abs(a)*y**m for a, y in zip(v, x)]
            for a, b, y, z in zip(v, v[1:], x, x[1:]):
                if a*b < 0:
                    total.append(a*b/(abs(a)+abs(b))*((y+z)/2)**m)
            return h*math.fsum(total)

        fine, coarse = sums(1), sums(2)
        return (4*fine-coarse)/3, abs(fine-coarse)


def taylor(defects, w, moment, absolute, scale, j):
    """GLT-EQ-106 for samples and products at M = 2 and 4, unscaled integrals."""
    supremum = {'constant': (1, 0, 0, 0, 0), 'cosine': (1,)*5,
                'gaussian': (1, 1, 1, F(7, 5), 3)}
    mp.prec = 128

    def local(kind, c):
        y = (mp.mpf(j)-mp.mpf(c.numerator)/c.denominator)/scale
        if kind == 'constant':
            row = [1, 0, 0, 0]
        elif kind == 'cosine':
            row = [mp.cos(y), -mp.sin(y), -mp.cos(y), mp.sin(y)]
        else:
            row = [v*mp.exp(-y*y/2) for v in (1, -y, y*y-1, 3*y-y**3)]
        return [v/mp.mpf(scale)**m for m, v in enumerate(row)]

    def bound(row, top):
        return min(sum(abs(moment[m]*row[m])/mp.factorial(m) for m in range(1, order)) +
                   top[order]*absolute[order]/mp.factorial(order) for order in (2, 4))

    rows = [local(*t) for t in TESTS]
    tops = [[mp.mpf(v.numerator)/v.denominator/mp.mpf(scale)**m
             for m, v in enumerate(map(F, supremum[kind]))] for kind, _ in TESTS]
    w = abs(w)
    single = [bound(a, b) for a, b in zip(rows, tops)]
    margins = [abs(real(d))*w-b for d, b in zip(defects, single)]
    k = 5
    for u in range(5):
        for f in range(5):
            row = [sum(math.comb(m, i)*rows[u][i]*rows[f][m-i] for i in range(m+1))
                   for m in range(4)]
            top = [sum(math.comb(m, i)*tops[u][i]*tops[f][m-i] for i in range(m+1))
                   for m in range(5)]
            limit = bound(row, top)+abs(rows[u][0])*single[f]+abs(rows[f][0])*single[u] + \
                single[u]*single[f]/w
            margins.append(abs(real(defects[k]))*w-limit)
            k += 1
    check(max(margins) <= mp.ldexp(1, -100), f'Taylor bound at scale {scale}')


# Polynomials --------------------------------------------------------------

POINTS = [F(2*i-255, 512) for i in range(256)]


def polynomial(m, chebyshev):
    """Ascending coefficients of (x/10)^m or T_m(x/10)."""
    if not chebyshev:
        return [F(0)]*m+[F(1, 10**m)]
    # Explicit sum, not the recurrence.
    row = [F(0)]*(m+1)
    if m == 0:
        return [F(1)]
    for k in range(m//2+1):
        row[m-2*k] = F(m*(-1)**k*math.factorial(m-k-1)*2**(m-2*k),
                       2*math.factorial(k)*math.factorial(m-2*k)*10**(m-2*k))
    return row


class Lattice:
    """Monomial records of GLT-EQ-105 and of the constructed coefficients."""

    def __init__(self, ref, degree, weight):
        bits, stride = ref.bits, ref.stride
        mp.prec = bits+64
        rho = mp.mpf(ref.ratio[0])/ref.ratio[1]
        self.error = power(-250)
        unit = mp.ldexp(1, bits)
        # Image side, both signs together. The majorant takes |x| = 1/2.
        damping = 2*mp.pi**2*rho**2
        last = next(k for k in range(1, 99) if damping*k*k > 330)
        self.images = [fraction(+mp.fsum(
            2*mp.exp(-damping*k*k)*(mp.mpf(1)/2+2*mp.pi*k*rho**2/stride)**m
            for k in range(1, last+1))) for m in range(degree+1)]
        self.comb = []
        for x in POINTS:
            total = [mp.mpf(0)]*(degree+1)
            y = real(x)
            for k in range(1, last+1):
                z = 2*mp.exp(-damping*k*k)*mp.expjpi(2*k*stride*y)
                for m in range(degree+1):
                    total[m] += z.real
                    z *= mp.mpc(y, 2*mp.pi*k*rho**2/stride)
            self.comb.append([F(int(mp.nint(v*unit)), 1 << bits) for v in total])
        # Sum over j of j^m phi(x-j), folded over the fine sites.
        line, reach = ref.line.line[:ref.line.extent+1], ref.samples.reach
        window = stride//2+reach+3
        folded = {}
        for n in range(-window, window+1):
            row = [0]*(degree+1)
            for j in range(-(len(line)+window)//stride-1, (len(line)+window)//stride+2):
                i = abs(n-stride*j)
                if i < len(line):
                    v = line[i]
                    for m in range(degree+1):
                        row[m] += v
                        v *= j
            folded[n] = row
        self.lattice = []
        for x in POINTS:
            t = x*stride
            base = math.floor(t)
            kernel = ref.samples.kernel(t-base)[0]
            self.lattice.append([
                F((sum(g*folded[base+n][m] for n, g in enumerate(kernel, -reach)) >> bits) *
                  ref.amplitudes[0] >> bits, 1 << bits) for m in range(degree+1)])
        self.build(ref, degree)
        self.weight = weight

    def build(self, ref, degree):
        """Coefficient polynomials after sqrt(S) and each analysis stage."""
        bits, stride = ref.bits, ref.stride
        mp.prec = bits+128
        rho = mp.mpf(ref.ratio[0])/ref.ratio[1]
        s = rho/stride

        def moments_of(values, step):
            return [mp.ldexp(sum(v*k**m*(1 if k == 0 else 2) for k, v in enumerate(values)),
                             -bits)*step**m if m % 2 == 0 else mp.mpf(0) for m in range(degree+1)]

        # sqrt(S) has the squared moment series S: solve term by term.
        gram = moments_of(ortho.fine_overlaps(ref.ratio, bits), mp.mpf(1)/stride)
        series = [v/mp.factorial(m) for m, v in enumerate(gram)]
        root = [mp.sqrt(series[0])]
        for m in range(1, degree+1):
            root.append((series[m]-sum(root[k]*root[m-k] for k in range(1, m)))/(2*root[0]))
        root = [v*mp.factorial(m) for m, v in enumerate(root)]
        filters = [moments_of([mp.mpf(v) for v in c], mp.mpf(3)**r/stride)
                   for r, (c, _) in enumerate(ref.line.filters)]
        front = 1/(stride*mp.sqrt(2*mp.sqrt(mp.pi)*s))
        self.coefficients, self.details = [], []
        for m in range(degree+1):
            # Derivative of exp(vX - s^2 v^2/2): explicit Hermite sum.
            row = [mp.mpf(0)]*(m+1)
            for k in range(m//2+1):
                row[m-2*k] = front*mp.factorial(m)*(-s*s/2)**k/(mp.factorial(k) *
                                                               mp.factorial(m-2*k))
            before = None
            for weights in [root, *filters]:
                before = row
                row = [sum(math.comb(i, k)*row[i]*weights[i-k] for i in range(k, m+1))
                       for k in range(m+1)]
            self.coefficients.append([F(int(mp.nint(mp.ldexp(v, bits))), 1 << bits) for v in row])
            if len(filters) == 1:
                self.details.append(self.detail(before, row, ref))

    @staticmethod
    def detail(before, row, ref):
        """Part of the last fine sequence outside the coarse span, at three sites."""
        taps, _ = ref.line.filters[0]
        worst = mp.mpf(0)
        for n in (-1, 0, 1):
            total = sum(c*(mp.mpf(n)/3)**k for k, c in enumerate(before))
            for j in range(-(len(taps)//3)-1, len(taps)//3+2):
                if abs(n-3*j) < len(taps):
                    total -= mp.ldexp(taps[abs(n-3*j)], -ref.bits) * \
                        sum(c*mp.mpf(j)**k for k, c in enumerate(row))
            worst = max(worst, abs(total))
        return worst

    def records(self, p):
        """Errors of records 1 to 3 at all points for one polynomial."""
        coefficients = [sum(c*self.coefficients[m][k] for m, c in enumerate(p) if m >= k)
                        for k in range(len(p))]
        rows = [[], [], []]
        for x, comb, lattice in zip(POINTS, self.comb, self.lattice):
            exact = sum(c*x**m for m, c in enumerate(p))
            rows[0].append(sum(c*v for c, v in zip(p, comb)))
            rows[1].append(sum(c*v for c, v in zip(coefficients, lattice))-exact)
            rows[2].append(self.weight*sum(c*v for c, v in zip(p, lattice))-exact)
        return rows


class LeastSquares:
    """Exact truncated solution from the eigenvectors of A^T A."""

    def __init__(self, ref, sites):
        self.ref, self.sites = ref, sites
        nodes = [F(i-128, 32) for i in range(257)]
        self.nodes = nodes
        shift = 1 << ref.bits
        a = [[ref(x-j)[0] for j in range(-sites, sites+1)] for x in nodes]
        n = 2*sites+1
        mp.prec = ref.bits+128
        gram = mp.matrix(n, n)
        for i in range(n):
            for j in range(i, n):
                gram[i, j] = gram[j, i] = mp.mpf(sum(r[i]*r[j] for r in a))/shift**2
        values, self.vectors = mp.eigsy(gram)
        order = sorted(range(n), key=lambda k: -values[k])
        # Squares below the resolution of the matrix have no sign.
        self.values = [mp.sqrt(max(values[k], 0)) for k in order]
        self.order, self.a, self.n = order, a, n

    def __call__(self, p, bits):
        mp.prec = self.ref.bits+128
        cut = self.values[0]*mp.ldexp(1, -(bits//2))
        rank = sum(v > cut for v in self.values)
        b = [real(sum(c*x**m for m, c in enumerate(p))) for x in self.nodes]
        right = [mp.ldexp(mp.fsum(r[j]*v for r, v in zip(self.a, b)), -self.ref.bits)
                 for j in range(self.n)]
        result = [mp.mpf(0)]*self.n
        for value, k in list(zip(self.values, self.order))[:rank]:
            inner = mp.fsum(self.vectors[j, k]*right[j] for j in range(self.n))/value**2
            result = [x+inner*self.vectors[j, k] for j, x in enumerate(result)]
        return rank, result

    def norms(self, p, solution):
        """Of the target, of its rest and of the solution."""
        mp.prec = self.ref.bits+128
        b = [real(sum(c*x**m for m, c in enumerate(p))) for x in self.nodes]
        rest = [v-mp.ldexp(mp.fsum(q*c for q, c in zip(r, solution)), -self.ref.bits)
                for r, v in zip(self.a, b)]
        return [fraction(+mp.sqrt(mp.fsum(v*v for v in w))) for w in (b, rest, solution)]

    def holdout(self, coefficients, p):
        ref = self.ref
        return [sum(c*ref.value(x-j) for j, c in zip(range(-self.sites, self.sites+1),
                                                     coefficients)) -
                sum(c*x**m for m, c in enumerate(p)) for x in POINTS]


# Locality -----------------------------------------------------------------

def legendre(order, bits):
    """Gauss-Legendre on the unit interval, even order; Newton starts in floats."""
    def newton(x, one):
        a, b = one, x
        for k in range(2, order+1):
            a, b = b, ((2*k-1)*x*b-(k-1)*a)/k
        slope = order*(x*b-a)/(x*x-1)
        return x-b/slope, slope

    mp.prec, unit, result = bits+64, 1 << bits, []
    for i in range(order//2):
        x = math.cos(math.pi*(4*i+3)/(4*order+2))
        for _ in range(4):
            x = newton(x, 1.0)[0]
        x, old = mp.mpf(x), mp.inf
        while abs(x-old) >= mp.ldexp(1, -bits-32):
            old = x
            x, slope = newton(x, mp.one)
        t = int(mp.nint(mp.ldexp((1+x)/2, bits)))
        weight = int(mp.nint(mp.ldexp(1/((1-x*x)*slope*slope), bits)))
        # Rational positions keep the Gaussian argument exact.
        result += [(F(t, unit), weight), (F(unit-t, unit), weight)]
    return result


class Quadrature:
    points = {}

    @classmethod
    def nodes(cls, order, bits):
        if (order, bits) not in cls.points:
            cls.points[order, bits] = legendre(order, bits)
        return cls.points[order, bits]


def inside(ref, last, limit):
    """Squared masses on |x| <= 1, 2, ..., last by cells of the fine lattice."""
    bits, reach, stride = ref.bits, ref.samples.reach, ref.stride
    line = ref.line.line[:ref.line.extent+1]
    cells = last*stride
    taps = [line[abs(n)] if abs(n) < len(line) else 0 for n in range(-reach, cells+reach+2)]

    def estimate(level):
        panels, totals = 2**level, [0]*cells
        for t, weight in Quadrature.nodes(16*2**level, bits):
            for piece in range(panels):
                kernel = ref.samples.kernel((t+piece)/panels)[0]
                for i in range(cells):
                    v = sum(map(int.__mul__, taps[i:i+len(kernel)], kernel)) >> bits
                    totals[i] += weight*(v*v >> bits)
        ref.samples.gauss.clear()
        masses, total = [], F(0)
        # The sums miss the squared amplitude; both halves are equal.
        front = 2*F(ref.amplitudes[0], 1 << bits)**2/(panels*stride)
        for i, v in enumerate(totals):
            total += F(v, 1 << 2*bits)
            if (i+1) % stride == 0:
                masses.append(total*front)
        return masses

    return ortho.refine_quadrature(estimate, limit)[0]


def spectrum(ref, limit):
    """Fourier share above pi from the ordered product, GLT-EQ-103."""
    bits, stride = ref.bits, ref.stride
    gram = ortho.fine_overlaps(ref.ratio, bits)

    def cosine(values, c):
        a = b = 0
        for v in reversed(values[1:]):
            a, b = 2*v+(c*a >> bits)-b, a
        return values[0]+(c*a >> bits+1)-b

    def estimate(level):
        panels, total = 2**level, mp.mpf(0)
        points = Quadrature.nodes(16*2**level, bits)
        mp.prec = bits+32
        s = mp.mpf(ref.ratio[0])/ref.ratio[1]/stride
        for t, weight in points:
            for piece in range(panels):
                u = real((t+piece)/panels)
                value = mp.exp(-(mp.pi*s*u)**2)
                value /= mp.ldexp(cosine(gram, int(mp.nint(
                    mp.ldexp(mp.cos(mp.pi*u/stride), bits+1)))), -bits)
                for r, (c, _) in enumerate(ref.line.filters):
                    x = cosine(c, int(mp.nint(mp.ldexp(mp.cos(mp.pi*u*3**r/stride), bits+1))))
                    value *= mp.ldexp(x*x, -2*bits)
                total += weight*value
        return [fraction(+mp.ldexp(total*2*s*mp.sqrt(mp.pi)/panels, -bits))]

    return 1-ortho.refine_quadrature(estimate, limit)[0][0]


# Comparison ---------------------------------------------------------------

def magnitude(bound, limit):
    """Least k with bound <= 2^k limit, exactly."""
    q = F(bound)/F(limit)
    k = ortho.top(q)
    return k if q <= power(k) else k+1


class Report:
    """Largest observed error and bound of every quantity, against ceilings."""

    def __init__(self, line, ratio, p, goal):
        self.key, self.goal = (line, ratio, p), goal
        self.rows, self.refused, self.causes = {}, {}, {}
        self.sensitivity = {}  # comparison S of the fits, with its own ceiling

    def add(self, name, error, bound, limit, reference=0):
        """Independent containment first; the half ceiling decides in `limits`."""
        check(reference < limit/4, f'{name} reference error')
        check(error <= bound+reference, f'{name}: error {float(error):.3e} above bound '
              f'{float(bound):.3e} {self.key}')
        old = self.rows.get(name, (0, 0, 0))
        self.rows[name] = (max(old[0], error), max(old[1], bound), limit)

    def allow(self, name, bound, allowance, reference):
        """Comparison S: the largest ratio of bound and allowance."""
        check(reference <= allowance/8, f'{name} reference error against S')
        old = self.sensitivity.get(name, (F(0), F(1)))
        if not allowance:
            check(bound == 0, 'defect without coefficients')
        elif bound*old[1] > old[0]*allowance:
            self.sensitivity[name] = bound, allowance

    def exceeded(self):
        return {name for name, (_, bound, limit) in self.rows.items() if bound > limit/2}

    def limits(self):
        """name:magnitude, observed error, cause; or name:reason of a refusal.

        e or h: the observed error itself is above C or C/2; b: only the bound.
        """
        result = {f'{k}:{v}' for k, v in self.refused.items()}
        for name in self.exceeded():
            error, bound, limit = self.rows[name]
            seen = 'e' if error > limit else 'h' if error > limit/2 else 'b'
            result.add(f'{name}:{magnitude(bound, limit)}{seen}{self.causes[name]}')
        return result

    def excesses(self):
        return {f'{name}:{magnitude(bound, 2*allowance)}'
                for name, (bound, allowance) in self.sensitivity.items() if bound > allowance}

    def show(self):
        for name, (error, bound, limit) in self.rows.items():
            print('row', *self.key, name, f'error {mp.nstr(real(F(error)), 3)}',
                  f'bound {mp.nstr(real(F(bound)), 3)}', f'ceiling {mp.nstr(real(F(limit)), 3)}',
                  f'bound/ceiling {mp.nstr(real(F(bound)/F(limit)), 5)}',
                  f'limit {self.causes[name]}' if name in self.exceeded() else 'within')
        for name, (bound, allowance) in self.sensitivity.items():
            print('row', *self.key, name, 'comparison S: largest bound/allowance',
                  mp.nstr(real(bound/allowance), 5), 'above' if bound > allowance else 'within',
                  f'(acceptance by {FIT_ACCEPTANCE})')


def settled(report, limits_, excesses, names):
    """Both literal tables, restricted to the measured quantities."""
    for kind, seen, table in (('capability limits', report.limits(), limits_),
                              ('sensitivity excesses', report.excesses(), excesses)):
        expected = {v for v in table.get(report.key, '').split() if v.startswith(names)}
        check(seen == expected, f'{kind} of {report.key}: new {sorted(seen-expected)}, '
              f'missing {sorted(expected-seen)}')


# Name printed with comparison S, no switch: nothing depends on it. `settled`
# pins the excesses of both comparisons. Those of P are limits; the table of S
# is empty, so any excess of S fails. Owner decision 2026-12-23, taken after the
# plain ceiling had failed.
FIT_ACCEPTANCE = 'S'

# Limits: a destination bound above half of its ceiling, never an error of the
# results. (stages, width, bits), then `name:magnitude`, whether the observed
# error alone is above C (e), C/2 (h) or neither (b), and the cause:
#   s  storage of the taps alone forces it, by an independent lower bound;
#   g  row of part C; c  size of the fit coefficients;
#   d, p, f, a  largest removable part of the bound: stored taps, preparation,
#   fine overlaps, or arithmetic and phases.
# Refusals are `name:reason`. Fixed from the pilot before the final run.
LIMITS = {
    ('W212', '3/4', 24): (
        'fit12:cutoff fit16:cutoff'
    ),
    ('W212', '3/4', 113): (
        'fit12:8ec fit16:9ec'
    ),
    ('W212', '3/4', 256): (
        'fit12:9ec fit16:25ec'
    ),
    ('W212', '1', 113): (
        'fit12:6ec fit16:16ec'
    ),
    ('W212', '1', 256): (
        'fit12:7ec fit16:28ec'
    ),
    ('W212', '5/4', 24): (
        'locality:radius'
    ),
    ('W212', '5/4', 113): (
        'fit12:10ec fit16:17ec'
    ),
    ('W212', '5/4', 256): (
        'fit12:11ec fit16:32ec'
    ),
    ('W220', '3/4', 113): (
        'fit12:7ec fit16:9ec'
    ),
    ('W220', '3/4', 256): (
        'fit12:8ec fit16:25ec'
    ),
    ('W220', '1', 113): (
        'fit12:7ec fit16:20ec'
    ),
    ('W220', '1', 256): (
        'fit12:8ec fit16:31ec'
    ),
    ('W220', '5/4', 24): (
        'line:gram locality:radius metric:2bg moment3:0ba moment4:3ba overlap:0bg '
        'smooth:0ba'
    ),
    ('W220', '5/4', 53): (
        'fit16:1bc fourier:1ba'
    ),
    ('W220', '5/4', 113): (
        'fit12:13ec fit16:28ec fourier:2ba mass4:2ba smooth:1ba'
    ),
    ('W220', '5/4', 256): (
        'fit12:14ec fit16:36ec fourier:3ba mass4:5ha mass-before:3ba mass:1ba smooth:2ba'
    ),
    ('W432', '3/4', 113): (
        'fit16:0bc'
    ),
    ('W432', '3/4', 256): (
        'fit16:14ec'
    ),
    ('W432', '1', 113): (
        'fit16:12ec'
    ),
    ('W432', '1', 256): (
        'fit16:14ec'
    ),
    ('W432', '5/4', 24): (
        'locality:radius moment5:0ba moment6:4ba'
    ),
    ('W432', '5/4', 53): (
        'moment6:0ba'
    ),
    ('W432', '5/4', 113): (
        'fit16:19ec moment6:0ba'
    ),
    ('W432', '5/4', 256): (
        'fit16:19ec moment6:0ba'
    ),
    ('W440', '3/4', 24): (
        'moment8:1ba'
    ),
    ('W440', '3/4', 113): (
        'fit16:4hc'
    ),
    ('W440', '3/4', 256): (
        'fit16:16ec'
    ),
    ('W440', '1', 24): (
        'moment5:0ba moment6:3ba moment7:6bs moment8:10es'
    ),
    ('W440', '1', 53): (
        'moment7:2ba moment8:6es'
    ),
    ('W440', '1', 113): (
        'fit16:12ec moment7:2ba moment8:6bs'
    ),
    ('W440', '1', 256): (
        'fit12:0bc fit16:21ec moment7:2ba moment8:6hs'
    ),
    ('W440', '5/4', 24): (
        'line:gram locality:radius metric:3hg moment3:0ba moment4:3bs moment5:7bs '
        'moment6:11es moment7:15hs moment8:19es overlap:0bg smooth:0ba'
    ),
    ('W440', '5/4', 53): (
        'fourier:1ba moment5:3ba moment6:7es moment7:11hs moment8:15es'
    ),
    ('W440', '5/4', 113): (
        'fit12:5hc fit16:25ec fourier:2ba mass4:2ba moment5:3ba moment6:7bs moment7:11bs '
        'moment8:15es smooth:1ba'
    ),
    ('W440', '5/4', 256): (
        'fit12:5hc fit16:26ec fourier:3ba mass4:5ha mass-before:3ba mass:1ba moment5:3ba '
        'moment6:7bs moment7:11bs moment8:15es smooth:2ba'
    ),
    ('W652', '3/4', 24): (
        'moment9:2ba moment10:5ba'
    ),
    ('W652', '3/4', 53): (
        'moment10:1ba'
    ),
    ('W652', '3/4', 113): (
        'moment10:1ba'
    ),
    ('W652', '3/4', 256): (
        'fit16:6ec moment10:1ba'
    ),
    ('W652', '1', 24): (
        'moment7:0ba moment8:3ba moment9:7bs moment10:11es'
    ),
    ('W652', '1', 53): (
        'moment9:3ba moment10:7bs'
    ),
    ('W652', '1', 113): (
        'fit16:3bc moment9:3ba moment10:7es'
    ),
    ('W652', '1', 256): (
        'fit16:4bc moment9:3ba moment10:7hs'
    ),
    ('W652', '5/4', 24): (
        'moment6:1ba moment7:4ba moment8:8hs moment9:11hs moment10:15es'
    ),
    ('W652', '5/4', 53): (
        'moment7:0ba moment8:3ba moment9:7bs moment10:11es'
    ),
    ('W652', '5/4', 113): (
        'fit16:4bc moment7:0ba moment8:3ba moment9:7bs moment10:11es'
    ),
    ('W652', '5/4', 256): (
        'fit16:4bc moment7:0ba moment8:3ba moment9:7bs moment10:11hs'
    ),
    ('TypeI6', '3/4', 113): (
        'fit16:0bc'
    ),
    ('TypeI6', '3/4', 256): (
        'fit16:5hc'
    ),
    ('TypeI6', '1', 24): (
        'moment5:0ba moment6:3ba'
    ),
    ('TypeI6', '1', 113): (
        'fit16:16ec'
    ),
    ('TypeI6', '1', 256): (
        'fit16:16ec'
    ),
    ('TypeI6', '5/4', 24): (
        'line:gram locality:radius metric:0bg moment4:1ba moment5:4bs moment6:8es'
    ),
    ('TypeI6', '5/4', 53): (
        'moment5:0ba moment6:4ba'
    ),
    ('TypeI6', '5/4', 113): (
        'fit16:16ec fourier:0ba moment5:0ba moment6:4ba smooth:0ba'
    ),
    ('TypeI6', '5/4', 256): (
        'fit16:16ec fourier:2ba mass4:2ba mass-before:3ba mass:1ba moment5:0ba moment6:4ba '
        'smooth:1ba'
    ),
    ('W660', '3/4', 24): (
        'moment6:1ba moment7:3ba moment8:6bs moment9:9bs moment10:12es moment11:15es '
        'moment12:18es'
    ),
    ('W660', '3/4', 53): (
        'moment8:2ba moment9:5bs moment10:8es moment11:11hs moment12:14es'
    ),
    ('W660', '3/4', 113): (
        'moment8:2ba moment9:5bs moment10:8es moment11:11es moment12:14es'
    ),
    ('W660', '3/4', 256): (
        'fit16:8ec moment8:2ba moment9:5bs moment10:8es moment11:11hs moment12:14es'
    ),
    ('W660', '1', 24): (
        'locality:radius moment4:0ba moment5:3ba moment6:6hs moment7:10bs moment8:13es '
        'moment9:17es moment10:20es moment11:24es moment12:28es'
    ),
    ('W660', '1', 53): (
        'moment6:2ba moment7:6bs moment8:9es moment9:13hs moment10:16es moment11:20es '
        'moment12:24es'
    ),
    ('W660', '1', 113): (
        'fit16:7ec moment6:2ba moment7:6bs moment8:9es moment9:13es moment10:16es '
        'moment11:20es moment12:24es'
    ),
    ('W660', '1', 256): (
        'fit16:8ec fourier:0ba mass4:0ba moment6:2ba moment7:6bs moment8:9es moment9:13es '
        'moment10:16es moment11:20es moment12:24es smooth:0ba'
    ),
    ('W660', '5/4', 24): (
        'coarse:1ha fit12:cutoff fit16:cutoff line:gram locality:radius metric:6eg '
        'moment2:0ba moment3:3ba moment4:6es moment5:9bs moment6:13es moment7:17es '
        'moment8:21es moment9:26es moment10:30es moment11:35es moment12:39es overlap:3bg '
        'sampled:0ba smooth:2ba'
    ),
    ('W660', '5/4', 53): (
        'coarse:0ba curvature:0ba fourier:4ba gradient:0ba line:gram mass4:3ba metric:2bg '
        'moment4:2ba moment5:5bs moment6:9es moment7:13es moment8:17es moment9:21es '
        'moment10:26es moment11:31es moment12:35es smooth:2ba'
    ),
    ('W660', '5/4', 113): (
        'coarse:0ba curvature:0ba fit16:14ec fourier:6ba gradient:0ba line:gram mass4:5ha '
        'metric:2bg moment4:2ba moment5:5bs moment6:9es moment7:13hs moment8:17es '
        'moment9:21es moment10:26es moment11:31es moment12:35es smooth:3ba'
    ),
    ('W660', '5/4', 256): (
        'coarse:0ba curvature:0ba fit16:15ec fourier:7ba gradient:0ba line:gram mass4:8ea '
        'mass-before:3ba mass:1ba metric:2bg moment4:2ba moment5:5bs moment6:9bs '
        'moment7:13es moment8:17es moment9:21es moment10:26es moment11:31es moment12:35es '
        'smooth:4ba'
    ),
    ('W872', '3/4', 24): (
        'moment6:1ba moment7:4ba moment8:6es moment9:9es moment10:12es moment11:15es '
        'moment12:18es moment13:22es moment14:25es'
    ),
    ('W872', '3/4', 53): (
        'moment7:0ba moment8:2ba moment9:5bs moment10:8es moment11:11es moment12:14es '
        'moment13:18es moment14:21es'
    ),
    ('W872', '3/4', 113): (
        'moment7:0ba moment8:2ba moment9:5bs moment10:8bs moment11:11hs moment12:14es '
        'moment13:18es moment14:21es'
    ),
    ('W872', '3/4', 256): (
        'fit16:4bc moment7:0ba moment8:2ba moment9:5bs moment10:8hs moment11:11es '
        'moment12:14es moment13:18es moment14:21es'
    ),
    ('W872', '1', 24): (
        'fit12:cutoff fit16:cutoff moment5:2ba moment6:6es moment7:9bs moment8:12es '
        'moment9:16es moment10:20es moment11:23es moment12:28es moment13:32es '
        'moment14:36es'
    ),
    ('W872', '1', 53): (
        'moment6:2ba moment7:5bs moment8:8es moment9:12hs moment10:16es moment11:19es '
        'moment12:24es moment13:28es moment14:32es'
    ),
    ('W872', '1', 113): (
        'moment6:2ba moment7:5bs moment8:8es moment9:12es moment10:16es moment11:19es '
        'moment12:24es moment13:28es moment14:32es'
    ),
    ('W872', '1', 256): (
        'moment6:2ba moment7:5bs moment8:8hs moment9:12es moment10:16es moment11:19es '
        'moment12:24es moment13:28es moment14:32es'
    ),
    ('W872', '5/4', 24): (
        'coarse:1ha line:gram locality:radius metric:2bg moment3:1ba moment4:4bs '
        'moment5:8bs moment6:11es moment7:15es moment8:19es moment9:24es moment10:28es '
        'moment11:33es moment12:37es moment13:42es moment14:47es smooth:0ba'
    ),
    ('W872', '5/4', 53): (
        'coarse:0ba fourier:0ba moment4:0ba moment5:4ba moment6:7es moment7:11hs '
        'moment8:15es moment9:20es moment10:24es moment11:29es moment12:33es moment13:38es '
        'moment14:43es smooth:0ba'
    ),
    ('W872', '5/4', 113): (
        'coarse:0ba fit16:5hc fourier:2ba mass4:1ba moment4:0ba moment5:4ba moment6:7es '
        'moment7:11es moment8:15es moment9:20es moment10:24es moment11:29es moment12:33es '
        'moment13:38es moment14:43es smooth:1ba'
    ),
    ('W872', '5/4', 256): (
        'coarse:0ba fit16:5bc fourier:4ba mass4:4ba mass-before:1ba mass:1ba moment4:0ba '
        'moment5:4ba moment6:7hs moment7:11bs moment8:15es moment9:20es moment10:24es '
        'moment11:29es moment12:33es moment13:38es moment14:43es smooth:2ba'
    ),
    ('W432-W432', '3/4', 256): (
        'fit16:35bc'
    ),
    ('W432-W432', '1', 256): (
        'fit16:4bc'
    ),
    ('W432-W432', '5/4', 256): (
        'fit16:6ec'
    ),
    ('W432-W652', '3/4', 256): (
        'fit16:17bc'
    ),
    ('W652-W432', '3/4', 256): (
        'fit16:28bc'
    ),
    ('W872-W652-W432', '3/4', 24): (
        'curvature:5ea'
    ),
    ('W872-W652-W432', '3/4', 53): (
        'curvature:1ba'
    ),
    ('W872-W652-W432', '3/4', 113): (
        'curvature:1ba point2:0ba'
    ),
    ('W872-W652-W432', '3/4', 256): (
        'curvature:1ba fit12:13bc fit16:40bc point2:0ba'
    ),
    ('W872-W652-W432', '1', 24): (
        'curvature:3ba'
    ),
    ('W872-W652-W432', '1', 256): (
        'fit16:31bc'
    ),
    ('W872-W652-W432', '5/4', 24): (
        'curvature:2ba'
    ),
    ('W872-W652-W432', '5/4', 256): (
        'fit16:15bc'
    ),
    ('W432-W652-W872', '3/4', 24): (
        'curvature:3ba'
    ),
    ('W432-W652-W872', '3/4', 53): (
        'curvature:0ba point2:0ba'
    ),
    ('W432-W652-W872', '3/4', 113): (
        'point2:0ba'
    ),
    ('W432-W652-W872', '3/4', 256): (
        'curvature:0ba fit16:24bc point2:0ba'
    ),
    ('W432-W652-W872', '1', 24): (
        'curvature:1ba'
    ),
    ('W432-W652-W872', '5/4', 24): (
        'curvature:1ba'
    ),
}
# The default tests use fewer fit sites and degrees, so they have their own.
COMPACT = {
    ('W212', '1', 113): (
        'fit12:6ec'
    ),
    ('W212', '1', 256): (
        'fit12:6ec'
    ),
}
# Fits whose bound is above the allowance S, full grid and default tests.
SENSITIVITY = {
}
SENSITIVITY_COMPACT = {
}


WIDE = power(60)


def unscale(value, a, twice):
    """value a^(twice/2) as an exact fraction of a high-precision number."""
    if a in (1, F(1, 4)):
        return value*(1 if a == 1 else power(-twice))
    mp.prec = 1400
    return value*fraction(mp.sqrt(real(a))**twice)


def positions(ref, a, p, compact):
    """Sites and positions in bohr, with the resolvable sign change."""
    if compact:
        offsets, sites = [F(0), F(1, 2)], [0]
    else:
        offsets = [s*x for x in (F(1, 6), F(1, 2), F(1), F(4), F(8)) for s in (1, -1)]+[F(0)]
        sites = [-1, 0, 1]
        # Signs beyond the strip tail are not resolved and count as absent.
        v = [ref(F(k, 32))[0] for k in range(257)]
        floor = ref.errors[0]*(1 << ref.bits)
        for k in range(256):
            if v[k]*v[k+1] < 0 and min(abs(v[k]), abs(v[k+1])) > floor:
                offsets += [F(k, 32), F(k+1, 32)]
                break
    points = [(j, rounded(a*(j+x), min(p, 113))) for j in sites for x in offsets]
    # Digits beyond every shorter type.
    sixth = F(round(a*F(1, 6)*power(4*p)))*power(-4*p)  # rounding needs a dyadic
    points.append((0, rounded(sixth, p)))
    return points


def functions(report, ref, prepared, reference_moments, rows, commands, a):
    """Values, derivatives, moments, areas and overlaps in physical units."""
    goal, delivered = report.goal, {}
    row, row_error = ref.row
    for command, answer in zip(commands, rows, strict=True):
        name = command[0]
        check(answer[0] == name, f'command {command} gave {answer}')
        delivered[command] = values = None if name == 'metric' else pairs(answer)
        if name == 'point':
            _, j, t = command
            for r, (v, e) in enumerate(values):
                x = t/a-j
                exact = ref.value(x, r)
                report.add(f'point{r}', abs(unscale(v, a, 2*r+1)-exact),
                           unscale(e, a, 2*r+1), ceiling('point', goal, r), ref.errors[r])
        elif name in ('moment', 'integral'):
            m = command[2] if name == 'moment' else 0
            (v, e), = values
            mp.prec = ref.bits+128
            exact = fraction(+reference_moments[m])
            report.add(f'moment{m}', abs(unscale(v, a, -2*m-1)-exact), unscale(e, a, -2*m-1),
                       ceiling('moment' if m else 'area', goal), power(8-ref.bits//2*2+128))
            if m % 2:
                check(abs(v) <= e, 'odd moment is not a resolved zero')
        elif name == 'overlap':
            (v, e), = values
            lag = abs(command[1]-command[2])
            exact = F(row[lag], 1 << ref.bits) if lag < len(row) else F(0)
            report.add('overlap', abs(v-exact), e, ceiling('metric', goal),
                       F(row_error+1, 1 << ref.bits))
        elif name == 'metric':
            total, delivered_sum = sum(map(decode, answer[2::2][:3])), decode(answer[8])
            exact = [F(v, 1 << ref.bits) for v in row]
            defect = 2*sum(map(abs, exact[1:]))+abs(exact[0]-1)
            # The delivered sum of defects is rounded, a relative error.
            report.add('metric', abs(defect-delivered_sum), total, ceiling('metric', goal),
                       F(2*len(row)*(row_error+1), 1 << ref.bits) +
                       delivered_sum*len(row)*power(2-report.key[2]))
            print('metric', *report.key, 'arithmetic, omitted, transfer',
                  *(mp.nstr(real(decode(v)), 4) for v in answer[2::2][:3]))
    return delivered


def symmetries(delivered, a):
    """Translation, parity and equal areas, within the sums of the bounds."""
    points = {(j, t/a-j): v for (name, j, t), v in
              ((k, v) for k, v in delivered.items() if k[0] == 'point')}
    seen = 0
    for (j, x), values in points.items():
        for other, sign in (((0, x), 0), ((-j, -x), 1)):
            if other != (j, x) and other in points:
                for r, ((v, e), (w, f)) in enumerate(zip(values, points[other])):
                    check(abs(v-w*(-1)**(sign*r)) <= e+f, 'translation or parity')
                seen += 1
    areas = [v for k, v in delivered.items() if k[0] == 'integral']
    check(all(v == areas[0] for v in areas), 'area translation')
    return seen


def discrepancy(report, name, answer, reference, scale, limit):
    """One row of maximum, root mean square and all point errors."""
    check(answer[0] == 'record', 'polynomial record')
    maximum, rms, *points = pairs(answer)
    check(len(points) == len(reference), 'holdout length')
    for (v, e), exact in zip(points, reference):
        report.add(name, abs(v-exact), e, limit, scale)
    peak = max(map(abs, reference))
    mp.prec = 1400
    mean = fraction(+mp.sqrt(real(sum(v*v for v in reference)/len(reference))))
    report.add(name, abs(maximum[0]-peak), maximum[1], limit, scale)
    report.add(name, abs(rms[0]-mean), rms[1], limit, 2*scale)
    return maximum, rms, points


def polynomials(report, ref, weight, rows, degree, order_low, table):
    """Records 1 to 3; the table receives the measured discrepancies."""
    lattice, limit = Lattice(ref, degree, weight), ceiling('reconstruction', report.goal)
    count, limited = map(int, rows.pop(0)[1:])
    print('kernels', *report.key, 'records', count, 'limited by the fine table', limited)
    # The fallback depends on type and width only, not on the offset.
    check(count and limited == (count if report.key[2] == 24 and ref.ratio != (5, 4) else 0),
          f'limited kernels {limited} of {count}')
    (v, e), = pairs(rows.pop(0))
    check(abs(v-weight) <= e, 'normalizing area')
    for chebyshev in (False, True):
        for m in range(degree+1):
            p = polynomial(m, chebyshev)
            images = decode(rows.pop(0)[1])
            majorant = sum(abs(c)*v for c, v in zip(p, lattice.images))
            # An exponential below 2^(-2p) is delivered as that bound, here for the
            # second image, twice, with |x|+4 pi rho^2/L below 1/2+13 rho^2/L.
            floor = 16*power(-2*report.key[2])*sum(
                abs(c)*(F(1, 2)+13*F(*ref.ratio)**2/ref.stride)**k for k, c in enumerate(p))
            check(majorant*(1-power(-300)) <= images <= 2*(majorant+floor),
                  f'noncentral image majorant {float(majorant):.6g} {float(images):.6g}')
            for name, exact in zip(('comb', 'coarse', 'sampled'), lattice.records(p)):
                maximum, rms, points = discrepancy(report, name, rows.pop(0), exact,
                                                   lattice.error, limit)
                if name == 'comb' or name == 'coarse' and m < order_low:
                    check(all(abs(v) <= images+e for v, e in points),
                          f'{name} beyond images at degree {m}')
                table.append((name, 'T' if chebyshev else 'x', m, maximum, rms, images))
                if ref.linear_control and m == 1 and name != 'comb':
                    check(maximum[0] > 8*(maximum[1]+images), 'unresolved linear detail')
    if ref.linear_control:
        check(lattice.details[0] < mp.ldexp(1, -200) and lattice.details[1] > mp.ldexp(1, -10),
              'linear detail of the control')


def fitted(report, ref, solver, rows, degree, bits, table):
    """Record 4: reference solution, then the delivered numbers by themselves.

    P compares the bound with the reconstruction ceiling, S with half of the
    point ceiling times the sum of the coefficient sizes.
    """
    limit, name = ceiling('reconstruction', report.goal), f'fit{solver.sites}'
    rank = int(rows.pop(0)[1])
    singular, charge = pairs(rows.pop(0)), pairs(rows.pop(0))
    slack = power(-200)
    for (v, e), s in zip(singular, solver.values, strict=True):
        check(abs(v-fraction(+s)) <= e+slack, 'singular value')
    matrix, product, left, right, eta = (v for v, _ in charge[:5])
    check(eta >= (matrix+product+(left+right+left*right)*singular[0][0])*(1-power(-12)),
          'matrix defect below its parts')
    cut = solver.values[0]*mp.ldexp(1, -(bits//2))
    print('fit', *report.key, name, 'rank', rank, 'of', len(singular),
          f'last kept over cutoff {mp.nstr(solver.values[rank-1]/cut, 4)}', 'cutoff over next',
          mp.nstr(cut/solver.values[rank], 4) if rank < len(singular) else 'none',
          'matrix defect', mp.nstr(real(charge[4][0]), 3), 'of the least kept',
          mp.nstr(real(singular[rank-1][0]), 3))
    for chebyshev in (False, True):
        for m in range(degree+1):
            p = polynomial(m, chebyshev)
            expected, reference = solver(p, bits)
            check(rank == expected, f'fit rank {rank}, reference {expected}')
            coefficients = pairs(rows.pop(0))
            distance_ = mp.sqrt(sum((real(v)-c)**2 for (v, _), c in zip(coefficients, reference,
                                                                         strict=True)))
            uncertainty, norms = coefficients[0][1], pairs(rows.pop(0))
            check(fraction(+distance_) <= uncertainty+slack, 'fit coefficients: distance '
                  f'{mp.nstr(distance_, 3)} above {float(uncertainty):.3e}')
            expected = distance(*(v for v, _ in (charge[2], charge[3], singular[rank-1],
                                                 singular[rank] if rank < len(singular)
                                                 else (F(0), 0), charge[4], *norms)))
            check(expected is not None and expected*(1-power(-12)) <= uncertainty,
                  'fit distance below its parts')
            # The norms that enter it, from the reference solution. The computed
            # factors turn the kept space by at most the angle.
            angle = eta/(singular[rank-1][0]-(singular[rank][0] if rank < len(singular) else 0)-eta)
            for part, (v, e), w in zip(('target', 'rest', 'size'), norms,
                                       solver.norms(p, reference), strict=False):
                turned = (2*angle*norms[0][0] if part == 'rest' else
                          uncertainty if part == 'size' else 0)
                check(abs(v-w) <= e+turned*(1+power(-12))+slack, f'fit norm of the {part}')
            exact = solver.holdout([v for v, _ in coefficients], p)
            size = sum(abs(v) for v, _ in coefficients)
            maximum, rms, points = discrepancy(report, name, rows.pop(0), exact,
                                               size*ref.errors[0], limit)
            bound = max(e for _, e in (maximum, rms, *points))
            allowance = size*ceiling('point', report.goal, 0)/2
            report.allow(name, bound, allowance, 2*size*ref.errors[0])
            kind = f"{'T' if chebyshev else 'x'}{m}"
            table.append((name, 'T' if chebyshev else 'x', m, maximum, rms, uncertainty))
            print('fit', *report.key, name, kind, 'sum |c|', mp.nstr(real(size), 5),
                  'coefficient distance', mp.nstr(distance_, 3), 'uncertainty',
                  mp.nstr(real(uncertainty), 3), 'defect', mp.nstr(real(maximum[0]), 5),
                  'rms', mp.nstr(real(rms[0]), 5), 'bounds of maximum, rms, largest point',
                  *(mp.nstr(real(v), 3) for v in (maximum[1], rms[1], max(e for _, e in points))),
                  'P bound/C', mp.nstr(real(bound/limit), 4), 'S bound/A',
                  mp.nstr(real(bound/allowance), 4) if allowance else 'zero')
    report.causes[name] = 'c'


def smooth_defects(report, mesh, weight, scale, j, answer, absolute, moment):
    defects, limit = mesh.smooth(scale, j, weight), ceiling('smooth', report.goal)
    values = pairs(answer)
    for (v, e), exact in zip(values, defects, strict=True):
        report.add('smooth', abs(v-exact), e, limit, 16*mesh.error)
    taylor(defects, real(weight), moment, absolute, scale, j)
    return max(abs(v) for v, _ in values[1:5]), max(abs(v) for v, _ in values[5:])


def localities(report, ref, mesh, answer):
    """Norms, masses and the Fourier share: contractions of two legs."""
    limit = ceiling('metric', report.goal)
    radius = int(answer[1])
    values = pairs([answer[0], *answer[2:]])
    norms = []
    mp.prec = ref.bits
    for r in (1, 2):
        square = mesh.integral([v*v >> ref.bits for v in mesh.rows[r]])
        norms.append(fraction(+mp.sqrt(real(square))))
    fine = limit/64
    masses = inside(ref, max(4, radius), fine)
    check(radius >= 2 and 1-masses[radius-1] <= power(-20) < 1-masses[radius-2],
          'locality radius')
    exact = [*norms, 1-masses[3], 1-masses[radius-1], 1-masses[radius-2], spectrum(ref, fine)]
    for name, (v, e), w in zip(NORMS, values, exact, strict=True):
        report.add(name, abs(v-w), e, limit, limit/8)
    return radius, values


PILOT = False
NORMS = ('gradient', 'curvature', 'mass4', 'mass', 'mass-before', 'fourier')
QUANTITIES = {'values': ('line', 'point', 'moment', 'overlap', 'metric'),
              'records': ('comb', 'coarse', 'sampled'), 'fit': ('fit',), 'smooth': ('smooth',),
              'locality': ('locality', 'gradient', 'curvature', 'mass', 'fourier')}


def quantities(kind, commands, rows, a=F(1)):
    """Largest bound of every quantity of one group, in the units of the ceilings."""
    result = {}

    def note(name, bound):
        result[name] = max(result.get(name, 0), bound)

    if kind == 'values':
        for command, row in zip(commands, rows, strict=True):
            if command[0] == 'point':
                for r, (_, e) in enumerate(pairs(row)):
                    note(f'point{r}', unscale(e, a, 2*r+1))
            elif command[0] in ('moment', 'integral'):
                m = command[2] if command[0] == 'moment' else 0
                note(f'moment{m}', unscale(pairs(row)[0][1], a, -2*m-1))
    elif kind == 'records':
        names = [n for r in rows if r[0] == 'record' for n in [r]]
        for k, row in enumerate(names):
            note(('comb', 'coarse', 'sampled')[k % 3], max(e for _, e in pairs(row)))
    elif kind == 'smooth':
        for row in rows:
            note('smooth', max(e for _, e in pairs(row)))
    elif kind == 'locality':
        for name, (_, e) in zip(NORMS, pairs([kind, *rows[0][2:]]), strict=True):
            note(name, e)
    return result


def storage_floors(x, p, order):
    """Move every stored tap to the end of its radius, with the best sign.

    The declared data allow each of these changes, so no certificate of the
    moments that sees only the stored taps can be smaller. Units a^(m+1/2).
    """
    mp.prec = 256
    rho = real(F(*x.ratio))
    sigma, middle = rho/x.stride, len(x.taps)//2
    area = mp.sqrt(2*mp.sqrt(mp.pi)*sigma)
    result = [mp.mpf(0)]*(order+1)
    for k, v in enumerate(x.taps):
        radius = abs(v-rounded(v, p))
        if radius:
            at, before, now = mp.mpf(k-middle)/x.stride, mp.mpf(0), mp.mpf(1)
            for m in range(order+1):
                result[m] += real(radius)*abs(now)*area
                before, now = now, at*now+m*sigma**2*before
    return [fraction(+v) for v in result]


def origins(report, x, probe, source, p, kind, commands, spacings, floors):
    """Cause of every limit of one group, by removing one declared part each."""
    names = {n for n in report.exceeded() if n not in report.causes and
             n.startswith(QUANTITIES[kind])}
    for name in sorted(names):
        if name in ('overlap', 'metric'):
            report.causes[name] = 'g'
        elif name.startswith('moment') and floors[int(name[6:])] > report.rows[name][2]/2:
            report.causes[name] = 's'
            print('cause', *report.key, name, 'storage alone / ceiling',
                  mp.nstr(real(floors[int(name[6:])]/report.rows[name][2]), 4))
    names -= set(report.causes)
    if not names:
        return
    middle = len(x.taps)//2
    table = ortho.fine_table(source, x.ratio, p, native=not source)
    parts = {'d': [('storage', n, F(0)) for n in range(-middle, middle+1)],
             'p': [('weighted', m, F(0)) for m in range(len(x.weighted))],
             'f': [('fine-tail', 0, F(0))]+[('fine-radius', k, F(0))
                                            for k in range(len(table.lower))]}
    parts['a'] = [c for v in parts.values() for c in v]
    left = {}
    for part, changes in parts.items():
        left[part] = {}
        for a in spacings:
            rows, _ = run(probe, p, x.data(source, p, a, [WIDE]*6, changes=changes), commands[a])
            for name, bound in quantities(kind, commands[a], rows, a).items():
                left[part][name] = max(left[part].get(name, 0), bound)
    for name in sorted(names):
        bound = report.rows[name][1]
        share = {q: bound-v[name] if q != 'a' else v[name] for q, v in left.items()}
        report.causes[name] = max(sorted(share), key=share.get)
        print('cause', *report.key, name, 'shares of the bound: taps d, preparation p, fine '
              'overlaps f, arithmetic a', *(f'{q} {float(v/bound):.3f}' for q, v in share.items()))


def refusals(report, commands, strict, wide, limits_, a, p):
    """Each refusal is predicted by the wide delivery of the same command."""
    mp.prec = 400
    root = fraction(mp.sqrt(real(a)))
    count = close = 0
    for command, row, loose in zip(commands, strict, wide, strict=True):
        name = command[0]
        check(loose[0] == name, f'wide delivery {command}: {loose}')
        if name in ('overlap', 'metric'):
            check(row == loose, f'budget changed {command}')
            continue
        bounds = [e for _, e in pairs(loose)]
        if name == 'point':
            check(len(bounds) == 3, 'three derivatives')
            allowed = [limits_[r]*a**-r/root for r in range(3)]
        else:
            m = command[2] if name == 'moment' else 0
            check(len(bounds) == 1, 'one moment')
            allowed = [limits_[4 if m else 3]*a**m*root]
        # At unit spacing the scale is exact. Otherwise the least value of the
        # scaled budget is a few units lower and nothing is claimed between.
        lower = 1 if a == 1 else 1-power(6-p)
        if all(e <= b*lower for e, b in zip(bounds, allowed)):
            check(row == loose, f'refusal within the budget {command} {row}')
        elif any(e > b for e, b in zip(bounds, allowed)):
            check(row == ['error', 'numerical_failure', 'Point' if name == 'point' else 'Moment',
                          'budget'], f'missing refusal {command} {row[:3]}')
            count += 1
        else:
            check(row == loose or row[0] == 'error', f'refusal {command}')
            close += 1
    print('refusals', *report.key, f'spacing {a}', count, 'of', len(commands), 'commands,', close,
          'too close to predict')
    check(not close, f'{close} refusals too close to predict')
    return count


def gram_refusal(report, wide, limit, refused):
    """The row is refused as a whole, from the three parts it delivers."""
    row, = (r for r in wide if r[0] == 'metric')
    total, p = sum(map(decode, row[2::2][:3])), report.key[2]
    # Two outward roundings with the documented relative factor.
    check(not refused or total*(1+power(8-p)) > limit, 'Gram refusal within the budget')
    check(refused or total <= limit, 'missing Gram refusal')


def study(line_probe, probe, names, records, ratio, bits, goal, spacings, compact, groups,
          previous=None):
    """All measurements of one line at one destination precision."""
    label, low_count = '-'.join(names), min(map(low, names))
    width = '/'.join(map(str, ratio)) if ratio[1] != 1 else str(ratio[0])
    begin, wall = cpu(), time.monotonic()
    order = 2*low_count
    top_moment = 2 if compact else 2*low_count
    degree = 1 if compact else low_count+1
    # The widest repeat has its own preparation, 32 bits beyond the goal.
    x = Prepared(line_probe, names, records, ratio, order, goal+32*(bits > 512))
    ref = Reference(x)
    ref.row = ortho.stage_rows(x.line, ortho.fine_overlaps(ratio, x.bits))
    ref.linear_control = names == ['W212'] and ratio == (1, 1)
    exact_moments = moments(x, max(order, 4), x.bits)
    weight = fraction(+exact_moments[0])
    report = Report(label, width, bits, goal)
    production, outputs, signed, by_spacing = 0, {}, [], {}
    lags = [(0, 0), (0, 1)] if compact else \
        [(0, 0), (-1, 0), (1, -1), (0, 2*(len(x.taps)//2)//x.stride)]
    sites = [0] if compact else [-1, 0, 1]
    floors = storage_floors(x, bits, order)
    for a in spacings if 'values' in groups else ():
        commands = [('point', j, t) for j, t in positions(ref, a, bits, compact)]
        commands += [('integral', j) for j in sites]
        # All orders at site zero; the others repeat the low ones and the last.
        commands += [('moment', j, m) for j in sites for m in range(top_moment+1)
                     if not j or m < 3 or m == top_moment]
        commands += [('overlap', *lag) for lag in lags]+[('metric',)]
        by_spacing[a] = commands
        strict = budgets(goal)
        wide, seconds = run(probe, bits, x.data(line_probe, bits, a, [WIDE]*6), commands)
        production += seconds
        status = 'strict'
        try:
            rows, seconds = run(probe, bits, x.data(line_probe, bits, a, strict), commands)
        except Refused as e:
            check(e.args == ('numerical_failure', 'Gram budget'), f'line refusal {e.args}')
            report.refused['line'] = 'gram'
            status = 'row refused'
            # The other budgets, with this one relaxed.
            strict = [*strict[:5], WIDE]
            rows, seconds = run(probe, bits, x.data(line_probe, bits, a, strict), commands)
        production += seconds
        gram_refusal(report, wide, budgets(goal)[5], status != 'strict')
        count = refusals(report, commands, rows, wide, strict, a, bits)
        delivered = functions(report, ref, x, exact_moments, wide, commands, a)
        seen = symmetries(delivered, a)
        check(compact or seen >= 15, 'translation and parity pairs')
        outputs[a] = delivered
        signed.append((a, status, count, delivered))
    if 'values' in groups:
        check(('line' in report.refused) == ('metric' in report.exceeded()) or
              report.rows['metric'][1]*(1+power(8-bits)) > report.rows['metric'][2]/2,
              'row limit and refusal')
        origins(report, x, probe, line_probe, bits, 'values', by_spacing, spacings, floors)
    # Independent of the spacing.
    windows = [12] if compact else [12, 16]
    scales = [2] if compact else SCALES
    commands = [('records', degree, F(0))]
    commands += [('fit', degree, w, min(bits, goal), 'none', F(0)) for w in windows]
    commands += [('smooth', s, j) for s in scales for j in sites]
    tolerance = ceiling('metric', goal)/64
    commands += [('locality', tolerance)]
    answers, table = {}, []
    loose = [WIDE]*6
    for group in groups:
        if group == 'values':
            continue
        chosen = [c for c in commands if c[0] == group]
        rows, seconds = run(probe, bits, x.data(line_probe, bits, spacings[0], loose), chosen)
        production += seconds
        print('cost', *report.key, group, f'{seconds:.2f} s', flush=True)
        failed = [r for r in rows if r[0] == 'error']
        check(not failed or group in ('fit', 'locality'), f'{group} refused {failed}')
        answers[group] = [list(r) for r in rows]
        by_spacing[group] = {spacings[0]: chosen}
        if group == 'smooth':
            outputs[group] = {c: pairs(r) for c, r in zip(chosen, rows, strict=True)}
        elif group == 'locality' and rows[0][0] != 'error':
            outputs[group] = {i: [v] for i, v in enumerate(pairs([group, *rows[0][2:]]))}
        elif group == 'fit':
            # Only one cutoff defines one solution; a refusal has no rows.
            outputs[group], window = {}, iter(windows)
            for r in rows:
                if r[0] in ('rank', 'error'):
                    w, seen = next(window), 0
                elif r[0] == 'coefficients':
                    outputs[group][min(bits, goal)//2, w, seen] = pairs(r)
                    seen += 1
    if 'records' in groups:
        polynomials(report, ref, weight, answers['records'], degree, low_count, table)
        outputs['records'] = {row[:3]: [row[3], row[4]] for row in table}
    for w in windows if 'fit' in groups else ():
        rows = answers['fit']
        if rows[0][0] == 'error':
            reason = ' '.join(rows.pop(0)[1:])
            reasons = {'numerical_failure Unresolved singular value cutoff': 'cutoff',
                       'numerical_failure Unresolved fit subspace': 'subspace'}
            check(reason in reasons, f'fit refusal {reason}')
            report.refused[f'fit{w}'] = reasons[reason]
            continue
        fitted(report, ref, LeastSquares(ref, w), rows, degree, min(bits, goal), table)
    radius, local, largest, absolute = None, [], [], []
    if 'smooth' in groups or 'locality' in groups:
        mesh = Mesh(ref)
        check(abs(mesh.integral(mesh.rows[0])-weight) < 4*mesh.error, 'mesh area')
    if 'smooth' in groups:
        absolute = [mesh.absolute_moment(m) for m in (2, 4)]
        bounds = {m: mp.mpf(v+e) for m, (v, e) in zip((2, 4), absolute)}
        for command, answer in zip([c for c in commands if c[0] == 'smooth'], answers['smooth'],
                                   strict=True):
            largest.append((command[1], command[2],
                            *smooth_defects(report, mesh, weight, *command[1:], answer, bounds,
                                            exact_moments)))
    if 'locality' in groups:
        if answers['locality'][0][0] == 'error':
            check(answers['locality'] == ['error numerical_failure Unresolved locality '
                                          'radius'.split()], 'locality refusal')
            report.refused['locality'] = 'radius'
        else:
            radius, local = localities(report, ref, mesh, answers['locality'][0])
    for group in groups:
        if group not in ('values', 'fit') and group not in report.refused:
            origins(report, x, probe, line_probe, bits, group, by_spacing[group],
                    [spacings[0]], floors)
    report.show()
    show_measurements(report, exact_moments, signed, table, largest, radius, local, absolute)
    print('cost', *report.key, *groups, f'prepare {x.seconds:.2f} s production {production:.2f} s',
          f'total {cpu()-begin:.2f} s wall {time.monotonic()-wall:.2f} s radius',
          len(x.taps)//2, flush=True)
    if not PILOT:
        settled(report, COMPACT if compact else LIMITS,
                SENSITIVITY_COMPACT if compact else SENSITIVITY,
                tuple(q for group in groups for q in QUANTITIES[group]))
    elif report.limits() or report.excesses():
        print('limits', *report.key, *sorted(report.limits()))
        print('excesses', *report.key, *sorted(report.excesses()))
    if previous:
        compare(previous, outputs, previous.get('goal') == goal or groups != ['fit'])
    outputs['goal'] = goal
    return outputs


def compare(first, second, required):
    """Direct agreement of two precisions within the sum of their bounds."""
    common = 0
    for a, delivered in first.items():
        for command, values in delivered.items() if a != 'goal' else ():
            other = second.get(a, {}).get(command)
            if values and other:
                check(all(abs(v-w) <= e+f for (v, e), (w, f) in zip(values, other)),
                      f'precisions disagree {command}')
                common += 1
    check(common or not required, 'common commands')
    print('direct comparison', common, 'commands')


def resolved(value, error, what=''):
    """The sign and a relative eighth of a measured number."""
    check(value and 8*error < abs(value), f'unresolved {what}: {mp.nstr(real(F(value)), 5)} '
          f'+- {mp.nstr(real(F(error)), 3)}')


def signed_moments(delivered, a, j):
    """w_j/sqrt(a)-1, eta_m and odd residuals of the production numbers.

    With bounds: the division uses the least |w|; high-precision roots of the
    spacing add a relative 2^-1300.
    """
    (w, e), = delivered['integral', j]
    low, tiny_ = abs(w)-e, power(-1300)
    check(low > 0, 'sign of the area')
    v, f = unscale(w, a, -1), unscale(e, a, -1)
    area = (v-1, f+tiny_)
    result = {}
    for (name, *at), values in delivered.items():
        if name == 'moment' and at[0] == j and at[1]:
            m, ((u, g),) = at[1], values
            q, s = unscale(u, a, -2*m), unscale(g, a, -2*m)
            eta = q/w
            result[m] = eta, (s+abs(eta)*e)/low+abs(eta)*tiny_
    return area, result


def show_measurements(report, exact, signed, table, largest, radius, local, absolute):
    """Measured defects with their bounds, never pass criteria."""
    def text(v, e):
        return f'{mp.nstr(real(v), 6)}+-{mp.nstr(real(e), 2)}'

    w = exact[0]
    for a, status, refused, delivered in signed:
        for j in sorted(k[1] for k in delivered if k[0] == 'integral'):
            (v, e), eta = signed_moments(delivered, a, j)
            mp.prec = 1400
            check(abs(v-(fraction(+w)-1)) <= e, 'area defect')
            for m, (u, f) in eta.items():
                check(abs(u-fraction(+exact[m]/w)) <= f+power(-300), f'eta {m}')
                check(m % 2 == 0 or abs(u) <= f, f'odd residual {m}')
            print('measured', *report.key, f'spacing {a} site {j} ({status}, {refused} refused)',
                  'w/sqrt(a)-1', text(v, e), 'eta',
                  *(f'{m}:{text(*eta[m])}' for m in sorted(eta) if m % 2 == 0),
                  'odd', *(f'{m}:{text(*eta[m])}' for m in sorted(eta) if m % 2))
    for name, kind, m, maximum, rms, extra in table:
        print('measured', *report.key, name, f'{kind}{m}', *(mp.nstr(real(v), 5) for v in
              (*maximum, *rms, extra)))
    for scale, j, sampled, action in largest:
        print('measured', *report.key, 'smooth', scale, j, mp.nstr(real(sampled), 5),
              mp.nstr(real(action), 5))
    if local:
        print('measured', *report.key, 'locality radius', radius, *(text(*v) for v in local))
    if absolute:
        print('measured', *report.key, 'absolute moments, estimates of the checker',
              *(f'{v:.6g}+-{e:.1g}' for v, e in absolute))


def guard(line_probe, probe, records, width):
    """Depth four: area and second moment below the storage of the short types.

    Guarded preparation and arithmetic at 512 bits; every bound of the result
    must resolve the sign. The 24-bit delivery must not. A second preparation
    with 32 more bits, at 1024 bits and against a reference with twice the bits,
    must agree directly.
    """
    ratio = RATIOS[width]
    x = Prepared(line_probe, ['W432'], records, ratio, 6, 256)
    y = Prepared(line_probe, ['W432'], records, ratio, 6, 288, 2*x.bits)
    commands, seen = [('integral', 0), ('moment', 0, 2)], {}
    for p, line in ((512, x), (1024, y), (24, x)):
        exact = moments(line, 6, line.bits)
        rows, _ = run(probe, p, line.data(line_probe, p, F(1), budgets(256) if p > 256 else
                                          [WIDE]*6), commands)
        delivered = {c: pairs(r) for c, r in zip(commands, rows, strict=True)}
        check(all(len(v) == 1 for v in delivered.values()), 'guarded delivery')
        (v, e), eta = signed_moments(delivered, F(1), 0)
        mp.prec = line.bits+128  # the reference is not rounded to a goal
        (second, f), (u, g) = delivered['moment', 0, 2][0], eta[2]
        for name, value, error, w in (('area defect', v, e, exact[0]-1),
                                      ('second moment', second, f, exact[2]),
                                      ('eta 2', u, g, exact[2]/exact[0])):
            check(abs(value-fraction(+w)) <= error+power(-300), f'guarded {name}')
            if p == 24:
                unresolved(value, error)
                continue
            resolved(value, error, name)
            check(error <= ceiling('area' if name[0] == 'a' else 'moment', 256)/2,
                  f'guard ceiling {name}')
            old, bound = seen.setdefault(name, (value, error))
            check(abs(value-old) <= error+bound, f'guarded preparations {name}')
            print('guard', 'W432', width, p, name, mp.nstr(real(value), 12), '+-',
                  mp.nstr(real(error), 3), 'moved', mp.nstr(real(abs(value-old)), 3),
                  flush=True)


def unresolved(value, error):
    try:
        resolved(value, error)
    except ValueError as e:
        check(str(e).startswith('unresolved'), f'resolution {e}')
        return
    raise ValueError('storage noise taken as a measurement')


def references(line_probe, names, records, ratio):
    """The reference against itself: twice the bits, half the mesh, other goals.

    Masks, square root, convolutions, samples, moments and coefficients are
    formed again at the higher precision; quadratures with a smaller goal. The
    differences are estimates of the uncertainty, no enclosures.
    """
    begin = cpu()
    low_count = min(map(low, names))
    order, degree = 2*low_count, low_count+1
    x = Prepared(line_probe, names, records, ratio, order, 256)
    y = Prepared(line_probe, names, records, ratio, order, 256, 2*x.bits, x)
    worst = {}

    def near(name, a, b, limit):
        d = abs(F(a)-F(b))
        worst[name] = max(worst.get(name, (0, 0)), (d, limit))
        check(d <= limit, f'reference {name}: {float(d):.3e} above {float(limit):.3e}')

    def taps(first, second):
        one, two = F(1, 1 << first.bits), F(1, 1 << second.bits)
        for n in range(first.line.extent+1):
            near('taps', first.line.line[n]*one, second.line.line[n]*two,
                 (first.line.line_error+1)*one+(second.line.line_error+1)*two)

    taps(x, y)
    one, two = Reference(x), Reference(y)
    for t in [*POINTS[::15], F(1), F(-4), F(8), F(1, 6)]:
        for r in range(3):
            near('point', one.value(t, r), two.value(t, r), one.errors[r]+two.errors[r])
    first, second = moments(x, max(order, 4), x.bits), moments(y, max(order, 4), y.bits)
    for a, b in zip(first, second):
        near('moment', fraction(+a), fraction(+b), power(136-x.bits//2*2))
    weights = [fraction(+v[0]) for v in (first, second)]
    a, b = (Lattice(r, degree, w) for r, w in zip((one, two), weights))
    for name in ('comb', 'lattice', 'coefficients'):
        for u, v in zip(getattr(a, name), getattr(b, name), strict=True):
            for c, d in zip(u, v, strict=True):
                near(name, c, d, power(-250)/64)
    coarse, fine = Mesh(one), Mesh(one, 2*PARTS)
    for scale in (SCALES[0], SCALES[-1]):
        for j in (0, 1):
            for u, v in zip(coarse.smooth(scale, j, weights[0]), fine.smooth(scale, j, weights[0]),
                            strict=True):
                near('mesh', u, v, coarse.error)
    for r in (1, 2):
        near('mesh norms', *(m.integral([v*v >> one.bits for v in m.rows[r]])
                             for m in (coarse, fine)), power(-230))
    for m in (2, 4):
        (u, e), (v, _) = coarse.absolute_moment(m), fine.absolute_moment(m)
        near('absolute moments', F(u), F(v), F(e)+F(1, 10**12))
    goal = ceiling('metric', 256)/64
    near('fourier', spectrum(one, goal), spectrum(two, goal*power(-16)), goal)
    for u, v in zip(inside(one, 4, goal), inside(two, 4, goal*power(-16)), strict=True):
        near('mass', u, v, goal)
    for sites in (12, 16):
        solver, again = LeastSquares(one, sites), LeastSquares(two, sites)
        for bits in (24, 53, 113, 256):
            p = polynomial(degree, True)
            (rank, u), (other, v) = solver(p, bits), again(p, bits)
            check(rank == other, 'reference rank')
            for c, d in zip(u, v, strict=True):
                near('fit', fraction(+c), fraction(+d), power(-220))
    if names == ['W432']:
        taps(y, Prepared(line_probe, names, records, ratio, order, 256, 4*x.bits, x))
    print('reference', '-'.join(names), *ratio, f'{x.bits} to {y.bits} bits', *(
        f'{k} {mp.nstr(real(F(d)), 2)}/{mp.nstr(real(F(e)), 2)}' for k, (d, e) in worst.items()),
        f'{cpu()-begin:.1f} s', flush=True)


# Contracts ----------------------------------------------------------------

def operations(probe, p):
    """Every operation of the running bound against exact arithmetic."""
    limits, unit = ortho.PRECISIONS.get(p), power(-p)
    r = power(-p//2)
    pairs_ = [(F(1), F(0), F(1), F(0)), (F(1), F(0), unit*3/2, F(0)), (F(3), r, F(5), F(0)),
              (F(3), F(0), F(5), r), (F(-3), r, F(7), 2*r), (1+2*unit, F(0), 1-2*unit, F(0)),
              (F(1, 8), r, F(-5, 4), r), (F(0), r, F(3), r), (F(3), r, F(-3), r),
              (F(2**20+1), F(0), F(2**11-1, 2**30), F(0))]
    if limits:
        least, normal = power(limits[0]), power(limits[0]+p-1)
        pairs_ += [(3*least, F(0), F(3, 4), F(0)), (normal, F(0), 1-unit, F(0)),
                   (power(limits[0]//2-8), F(0), F(5, 4)*power(limits[0]//2+2), F(0)),
                   (power(limits[0]//2-9), F(0), power(limits[0]//2-9), F(0)),
                   (F(0), power(limits[0]//2-9), F(0), power(limits[0]//2-9)),
                   (5*normal, normal, F(3), F(0)), (least, F(0), least, F(0))]
        # The fused residual vanishes although the quotient is not exact, or the
        # product of quotient and divisor radius vanishes. Then other radii.
        half = power((limits[0]+p)//2)
        lost = [(3*least, F(5, 4)*half), (least, 3*half*power(8)), (5*least, F(9, 8)*half)]
        if p == 24:
            lost += [(F(3, 2)*power(-146), F(int('17019fe', 16), 2**24)*power(-94)),
                     (power(-149), F(3, 2)*power(-90))]
        if p == 53:
            lost += [(3*power(-1074), F(5, 4)*power(-500))]
        pairs_ += [(x, F(0), y, F(0)) for x, y in lost]
        middle = power(limits[0]//2)
        pairs_ += [(middle, F(0), F(1), middle/512)]
        # Exact results whose propagated radius falls below the range.
        pairs_ += [(power(20), least, power(10), F(0)), (power(-10), F(0), F(1), least),
                   (power(-10), least, power(-10), least), (power(20), F(0), power(20), least)]
        pairs_ += [(least, F(0), F(1), F(1, 2)), (3*least, least, lost[0][1], lost[0][1]/4),
                   (normal-least, F(0), F(3), F(0)), (normal+least, least, F(3), F(1))]
    slack = 16*power(limits[0]+p-1) if limits else power(-8*p)
    exact = {'add': lambda x, y: x+y, 'subtract': lambda x, y: x-y,
             'multiply': lambda x, y: x*y, 'divide': lambda x, y: x/y}
    cases = [(name, *v) for name in exact for v in pairs_]
    cases = [c for c in cases if c[0] != 'divide' or c[3]]
    answers = single(probe, p, cases)
    for (name, x, rx, y, ry), answer in zip(cases, answers, strict=True):
        call = exact[name]
        if name == 'divide' and abs(y) <= ry:
            check(answer == ['error', 'numerical_failure', 'Divisor', 'contains', 'zero'],
                  'division through zero')
            continue
        v, e = map(decode, answer[1:])
        check(v == rounded(nearby(call(x, y), p), p), f'{name} rounding')
        worst = max(abs(call(x+s*rx, y+t*ry)-v) for s in (-1, 1) for t in (-1, 1))
        check(worst <= e, f'{name} radius {tuple(map(float, (x, rx, y, ry)))}')
        check(e <= worst*(1+64*unit)*(1+4*r)+slack*(1+1/abs(y) if name == 'divide' else 1),
              f'{name} radius excess {tuple(map(float, (x, rx, y, ry)))}')
    # Functions of one number. The smallest arguments isolate series tails.
    tiny = power(-p-12)
    # At twice the unit the sum with one is exact: only the omitted terms remain.
    points = [(tiny, F(0)), (-tiny, F(0)), (2*unit, F(0)), (F(3, 4), F(0)), (F(-5, 2), F(0)), (F(7), r),
              (F(-9), r), (F(1, 2), F(1, 8)), (F(0), F(0)), (-F(4*p), F(0))]
    functions_ = {'exponential': mp.exp, 'cosine': mp.cos, 'sine': mp.sin,
                  'root': mp.sqrt, 'half-erfc': lambda x: mp.erfc(x)/2}
    cases = [(name, *v, F(0), F(0)) for name in functions_ for v in points
             if v[0] >= 0 or name not in ('root', 'half-erfc')]
    if limits:
        roots = [x for x, *_ in pairs_ if 0 < x < 4*normal]+[7*least, normal, 2*normal-least]
        cases += [('root', x, F(0), F(0), F(0)) for x in dict.fromkeys(roots)]
        cases += [('root', 9*least, 2*least, F(0), F(0)), ('root', 5*normal, normal, F(0), F(0))]
        # Exact roots, also so large that a charge divided by them would vanish.
        cases += [('root', power(k), n*least, F(0), F(0)) for k in (0, 20, 2*p+12) for n in (1, 7)]
    # Both sides of the change from exp(t)-1 to exp(t), many halvings, the range
    # limit and an argument far below the unit.
    signed = [F(3, 16), F(7, 32), F(15, 64), F(9, 32), F(21, 64), F(1, 3*2**9), F(13), F(20), F(p),
              F(2*p-1), power(-3*p) if not limits else 5*normal]
    exponents = [rounded(nearby(v*k, p), p) for v in signed for k in (1, -1)]
    cases += [('exponential', v, F(0), F(0), F(0)) for v in exponents]
    cases += [('exponential', v, F(1, 16), F(0), F(0)) for v in exponents[:4]+exponents[12:16]]
    cases += [('root', r*r, 4*r*r, F(0), F(0)), ('root', F(0), r, F(0), F(0)),
              ('half-erfc', F(30), F(0), F(0), F(0))]
    for (name, x, rx, _, _), answer in zip(cases, single(probe, p, cases), strict=True):
        v, e = map(decode, answer[1:])
        mp.prec = 8*p+512
        ends = [max(x-rx, F(0)) if name == 'root' else x-rx, x, x+rx]
        if name in ('cosine', 'sine'):
            ends += [x-rx+rx*F(k, 32) for k in range(65)]
        if name == 'root':  # exact comparison of squares
            check(max(v-e, F(0))**2 <= ends[0] and ends[2] <= (v+e)**2,
                  f'root radius at {mp.nstr(real(x), 5)}')
        worst = max(abs(functions_[name](real(t))-real(v)) for t in ends)
        check(worst <= real(e), f'{name} bound at {float(x)}')
        if name == 'exponential' and not rx and x > -2*p:
            # A few units for exp(t)-1 up to one quarter, then a doubling with
            # every squaring: at most four |x| of them.
            check(real(e) <= (8+32*abs(real(x)))*real(unit)*mp.exp(real(x)) +
                  4*real(least if limits else unit**4)*2**p,
                  f'exponential accuracy at {float(x)}')
        size = max(abs(functions_[name](real(t))) for t in ends)
        # Each series term carries a fixed number of roundings.
        terms = p+4*real(x)**2 if name == 'half-erfc' else p
        allowed = 4*worst+(4000+64*terms)*real(unit)*max(size, 1)
        if name == 'half-erfc':  # the series does not see that its parts correlate
            allowed += 4*real(rx)*(1+4*real(x)**2)
        check(real(e) <= allowed or x < -p, f'{name} bound excess at {float(x)}')
    locations(probe, p)
    distances(probe, p)
    # The omitted terms alone: the first sum is one.
    cases = [('erf-series', v, F(0), F(0), F(0)) for v in (tiny, F(9, 16))]
    for (_, x, *_), answer in zip(cases, single(probe, p, cases), strict=True):
        v, e = map(decode, answer[1:])
        z = mp.sqrt(real(x))
        error = abs(real(v)-mp.exp(z*z)*mp.erf(z)*mp.sqrt(mp.pi)/(2*z))
        check(error <= real(e) <= 4*error+4000*real(unit), f'erf series bound at {float(x)}')
    (answer,) = single(probe, p, [('pi', F(0), F(0), F(0), F(0))])
    v, e = map(decode, answer[1:])
    mp.prec = 8*p
    check(abs(real(v)-mp.pi) <= real(e) <= 8*real(unit), 'pi')
    check(single(probe, p, [('root', F(-1), F(0), F(0), F(0))])[0][:2] ==
          ['error', 'numerical_failure'], 'negative root')


def locations(probe, p):
    """Fine site and offset of t: exact rational positions, uncertain spacing."""
    unit, third = power(-p), rounded(nearby(F(1, 3), p), p)
    cases = []
    # Spacing one: only the product with the stride rounds. Third: the quotient.
    for a in (F(1), third, F(5, 4)):
        for stride in (3, 9, 27):
            for j, x in ((0, F(22, 7)), (0, F(-31, 7)), (1, F(10, 7)), (-1, F(-13, 7)),
                         (0, F(5, 2)/stride), (0, F(-7, 2)/stride), (1, 1+F(1, 2)/stride)):
                t = rounded(nearby(a*x, p), p)
                cases += [(a, F(0), t, F(0), stride, j)]
    if p in ortho.PRECISIONS:  # the residual of the quotient is lost
        cases += [(third, F(0), k*power(ortho.PRECISIONS[p][0]), F(0), 3, 0) for k in (5, -7)]
    for j, x in ((0, F(4)), (1, F(3)), (-2, F(-5)), (1, F(1)), (3, F(-1))):
        for radius in (power(-10), power(-p-3), power(-p//2)):
            cases += [(F(3, 4), radius, F(3, 4)*x, F(0), 3, j)]
    text = '\n'.join(' '.join(['locate', *map(encode, c[:4]), str(c[4]), str(c[5])])
                     for c in cases)
    for (a, radius, t, _, stride, j), row in zip(cases, answers(probe, p, text), strict=True):
        check(row[0] == 'locate', f'position {row}')
        center, (v, e) = int(row[1]), map(decode, row[2:])
        ends = [(t/b-j)*stride-center-v for b in (a-radius, a, a+radius)]
        worst = max(map(abs, ends))
        label = f'{float(a)} {float(radius)} {float(t)} {stride} {j}'
        check(worst <= e, f'position radius {label}')
        spread = (abs(j)+abs(t/a-j))*stride*radius/(a-radius)
        check(e <= spread*(1+8*radius)+8*unit, f'position radius excess {label}')
        check(abs(v) <= F(1, 2)+4*unit, f'position offset {label}')


def distance(left, right, kept, following, eta, target, rest, size, spread):
    """The documented distance of the fit, or None without a positive gap."""
    gap = kept-following-eta
    if gap <= 0:
        return None
    angle = eta/gap
    turn = angle+eta/kept
    if turn >= 1:
        return None
    stored = spread+(left+right+left*right)*target/kept
    outside = rest+(angle+2*left+left**2)*target
    return (angle*outside/kept+turn*(size+stored))/(1-turn)+stored


def distances(probe, p):
    """Every term of the distance has a visible share in one of these rows."""
    zero = F(0)
    rows = [(zero, zero, F(1), F(1, 4), F(1, 8), F(1), F(1, 2), F(1), F(1, 16)),
            (F(1, 32), F(1, 16), F(1), F(1, 4), F(1, 8), F(1), F(1, 2), F(1), F(1, 16)),
            (zero, zero, F(2), zero, F(1, 64), zero, zero, F(8), zero),
            (zero, zero, F(1, 64), F(1, 128), F(1, 1024), F(16), F(1, 4), F(3), F(1, 512)),
            (zero, F(1, 8), F(1), zero, zero, F(1), zero, F(1), zero),
            (F(1, 8), zero, F(1), zero, F(1, 16), F(1), zero, zero, zero),
            (zero, zero, F(1), F(3, 4), F(1, 4), F(1), zero, F(1), zero),
            (zero, zero, F(1), F(7, 8), F(1, 4), F(1), zero, F(1), zero),
            (zero, zero, F(1), zero, F(7, 16), F(1), zero, F(1), zero)]
    cases = [('distance', *(v for x in row for v in (x, zero))) for row in rows]
    unresolved = 0
    for row, answer in zip(rows, single(probe, p, cases), strict=True):
        expected = distance(*row)
        if expected is None:
            check(answer == 'error numerical_failure Unresolved fit subspace'.split(),
                  f'fit distance without a gap {answer}')
            unresolved += 1
            continue
        v = decode(answer[1])
        check(expected <= v, f'fit distance {float(v)} below {float(expected)}')
        check(v <= expected*(1+power(10-p)), f'fit distance excess {float(v/expected)}')
    check(unresolved == 3, 'unresolved distances')


def nearby(v, p):
    """A dyadic with the same nearest p-bit number."""
    bits = 4*p+64-(ortho.top(v) if v else 0)
    n = v*power(bits)
    return F(2*(n.numerator//n.denominator)+(n.denominator != 1), 2)*power(-bits)


def single(probe, p, cases):
    return answers(probe, p, '\n'.join(' '.join([c[0], *map(encode, c[1:])]) for c in cases))


def answers(probe, p, text):
    done = subprocess.run([probe, str(p), 'operations'], input=text, text=True,
                          stdout=subprocess.PIPE)
    check(done.returncode == 0, 'operation probe')
    return [line.split() for line in done.stdout.splitlines()]


# Rows without results: counts and charges.
PLAIN = ('images', 'cuts', 'rank', 'charge', 'norms', 'quadrature')


def changed(probe, p, prepared, a, commands, first, second, name, power_floor=16):
    """Data moved inside a declared radius must stay inside the bounds.

    The base run gives the size of all other errors: the change must be far
    above it for one output of every command, else the test shows nothing.
    Commands with one row each share the processes, the others run alone.
    """
    single = [c for c in commands if c[0] in ('point', 'moment')]
    for batch in [single]*bool(single)+[[c] for c in commands if c not in single]:
        source, loose = None if prepared.table is None else prepared.probe, [WIDE]*6
        key = (probe, p, a, tuple(prepared.taps), tuple(batch))
        if key not in prepared.bases:
            prepared.bases[key] = run(probe, p, prepared.data(source, p, a, loose), batch)[0]
        base = prepared.bases[key]
        declared, moved = (
            run(probe, p, prepared.data(source, p, spacing, loose, changes=changes), batch)[0]
            for spacing, changes in ((a, first), second))
        check(len(base) == len(batch) or len(batch) == 1, f'{name}: rows')
        strength = [0]*len(batch)
        for k, (zero, left, right) in enumerate(zip(base, declared, moved, strict=True)):
            k = min(k, len(batch)-1)
            check('error' not in (zero[0], left[0], right[0]), f'{name}: {left} {right}')
            if left[0] in PLAIN:
                continue
            skip = 1 if left[0] == 'locality' else 0
            rows = [pairs([r[0], *r[1+skip:]]) for r in (zero, left, right)]
            for (_, b), (v, e), (w, f) in zip(*rows, strict=True):
                check(abs(v-w) <= e+f, f'{name} {batch[k]}: {left[0]} moved '
                      f'{float(abs(v-w)):.2e}, bounds {float(e+f):.2e}')
                strength[k] = max(strength[k], real(abs(v-w))/real(b) if b else 0)
        for command, s in zip(batch, strength):
            check(s > power_floor, f'{name} {command}: no power, {float(s):.2g}')


def fit_charge(probe, p, x, first, second):
    """As `changed` for record 4, which measures the delivered coefficients.

    The two runs deliver different coefficients. So the first record is
    compared with the first coefficients on the translated shapes of the
    second line.
    """
    a, loose, sites, bins = F(1), [WIDE]*6, 12, range(0, 256, 17)
    fit = [('fit', 1, sites, 48, 'none', F(0))]
    points = [('point', j, F(2*i+1, 512)-F(1, 2)) for i in bins for j in range(-sites, sites+1)]
    base, declared, moved = (
        run(probe, p, x.data(None if x.table is None else x.probe, p, a, loose, changes=changes),
            fit+more)[0] for changes, more in (([], []), ([first], []), ([second], points)))
    shapes = [pairs(r)[0] for r in moved[-len(points):]]
    solution = record = 0
    for k, (chebyshev, m) in enumerate((c, m) for c in (False, True) for m in range(2)):
        zero, left, right = (pairs(r[3+3*k]) for r in (base, declared, moved))
        distance = mp.sqrt(sum(real(v-w)**2 for (v, _), (w, _) in zip(left, right, strict=True)))
        check(distance <= real(left[0][1]+right[0][1]), 'fit charge: coefficients')
        solution = max(solution, distance/real(zero[0][1]))
        c, row, old = polynomial(m, chebyshev), pairs(declared[5+3*k]), pairs(base[5+3*k])
        for n, i in enumerate(bins):
            y = shapes[n*(2*sites+1):(n+1)*(2*sites+1)]
            t = F(2*i+1, 512)-F(1, 2)
            exact = sum(q*v for (q, _), (v, _) in zip(left, y, strict=True)) - \
                sum(b*t**d for d, b in enumerate(c))
            slack = sum(abs(q)*e for (q, _), (_, e) in zip(left, y))
            v, e = row[2+i]
            check(abs(v-exact) <= e+slack, f'fit charge: record {float(abs(v-exact)):.2e}, '
                  f'bound {float(e+slack):.2e}')
            record = max(record, real(abs(v-exact))/real(old[2+i][1]))
    check(solution > 16 and record > 16,
          f'fit charge: no power {float(solution):.2g} {float(record):.2g}')


def charges(probe, x, p, part):
    """One row for each kind of declared error, all other data unchanged."""
    kinds = {'values': ('point', 'moment'), 'records': ('records', 'coarse'),
             'smooth': ('smooth',), 'locality': ('locality', 'integrals')}[part]

    def chosen(commands):
        return [c for c in commands if c[0] in kinds]

    a, r = F(1, 2), power(-20)
    middle = len(x.taps)//2
    values = [('point', 0, F(0)), ('point', 0, F(1, 4)), ('point', 1, F(1, 2)),
              ('point', 1, F(5, 8))]
    values += [('moment', 0, m) for m in range(3)]
    measures = [('records', 2, F(0)), ('smooth', 2, 1), ('smooth', 1, 0), ('locality', power(-40)),
                ('coarse', 2), ('integrals', 2, 1)]
    # The spacing: value at the peak has only the second-order term. The first
    # moment is zero by parity at every spacing.
    changed(probe, p, x, a, chosen(c for c in values if c != ('moment', 0, 1)),
            [('spacing', 0, r)], (a+r, ()), 'spacing')
    # Value and slope vanish at the center: only the second order moves it.
    taps, width = x.taps, real(F(*x.ratio))
    beside = -(1+2*mp.exp(-8/width**2))/2*mp.exp(1/(2*width**2))
    half = [F(1), F(0), F(0), rounded(fraction(+beside), p)]
    x.taps = [*half, F(1), *half[::-1]]
    changed(probe, p, x, a, chosen(values[2:3]), [('spacing', 0, power(-8))], (a+power(-8), ()),
            'spacing curvature')
    x.taps = taps

    def stored(n):
        return rounded(x.taps[middle+n], p)

    for n in (1, -4):
        changed(probe, p, x, a, chosen(c for c in values+measures if n == -4 or c != values[4]),
                [('storage', n, r)], (a, [('tap', n, stored(n)+r)]), f'storage {n}')
    if part == 'values':
        fit_charge(probe, p, x, ('storage', 1, power(-32)), ('tap', 1, stored(1)+power(-32)))
    for n in (2, -4):
        claims = [('weighted', m, rounded(e+(1+abs(n))**m*r*(1+power(-10)), p))
                  for m, e in enumerate(x.weighted)]
        changed(probe, p, x, a, chosen(values+measures), claims,
                (a, [('tap', n, stored(n)+r)]), f'preparation {n}')
    table = ortho.fine_table(None, x.ratio, p, native=True)
    for k in (1, 3):
        s = rounded(table.lower[k], p)
        used = [*(values[:4] if k < 3 else []), measures[0], measures[3]]
        changed(probe, p, x, a, chosen(used), [('fine-radius', k, r)], (a, [('fine', k, s+r)]),
                f'fine overlap {k}')
    r = power(-30)
    changed(probe, p, x, a, chosen([measures[0], ('locality', power(-20))]),
            [('fine-tail', 0, 2*r)], (a, [('fine-end', 0, r)]), 'omitted overlaps')


def truncations(probe, x, p):
    """Cut kernels, quadratures and factors against the uncut results."""
    a, loose = F(1), [WIDE]*6
    source = None if x.table is None else x.probe

    def both(first, second, taps=None, name=''):
        old = x.taps
        if taps:
            x.taps = taps
        rows = [run(probe, p, x.data(source, p, a, loose), [c])[0] for c in (first, second)]
        x.taps = old
        worst = 0
        for left, right in zip(*rows, strict=True):
            check('error' not in (left[0], right[0]), f'{name}: {left} {right}')
            if left[0] in ('weight', 'singular', *PLAIN):
                continue
            skip = 1 if left[0] == 'locality' else 0
            u, v = (pairs([r[0], *r[1+skip:]]) for r in (left, right))
            if left[0] == 'coefficients':
                distance = mp.sqrt(sum(real(b-c)**2 for (b, _), (c, _) in zip(u, v)))
                check(distance <= real(u[0][1]+v[0][1]), f'{name}: fit coefficients')
                worst = max(worst, distance/real(v[0][1]))
            elif not name.startswith('factor'):
                for (b, e), (c, f) in zip(u, v, strict=True):
                    check(abs(b-c) <= e+f, f'{name}: {left[0]}')
                    worst = max(worst, real(abs(b-c))/real(f) if f else 0)
        check(worst > 16, f'{name}: no power, {float(worst):.2g}')

    both(('records', 2, power(-6)), ('records', 2, F(0)), name='kernel cut')
    # Two stages make both kernels flat, so the last taps change the share by
    # most of their bound; the first quadrature error below it is far smaller.
    names, x.names, e = x.names, x.names*2, F(3, 256)
    both(('locality', 7*e/2), ('locality', power(-40)), [e, F(0), F(1), F(0), e],
         name='dropped taps')
    x.names = names
    # Large last taps: nothing is dropped, only the node count remains.
    both(('locality', F(1, 2)), ('locality', power(-40)), [F(1), F(1), F(3), F(1), F(1)],
         name='quadrature nodes')
    for kind in ('value', 'left', 'right'):
        both(('fit', 1, 12, 20, kind, power(-24)), ('fit', 1, 12, 20, 'none', F(0)),
             name=f'factor {kind}')
    # No tap within reach: the whole value is an omitted Gaussian.
    far = math.ceil(1.3*math.sqrt(2*math.log(2)*(p+8)))
    taps = x.taps
    x.taps = [F(1)]
    rows, _ = run(probe, p, x.data(source, p, a, loose, weighted=[F(0)]),
                  [('point', 0, F(far, x.stride))])
    x.taps = taps
    mp.prec = 256
    rho = real(F(*x.ratio))
    front = (mp.pi*rho**2)**(-mp.mpf(1)/4)*mp.sqrt(x.stride)
    exact = front*mp.exp(-(far/rho)**2/2)
    for r, (v, e) in enumerate(pairs(rows[0])):
        least = exact*[1, far/rho, (far/rho)**2-1][r]*(x.stride/rho)**r
        check(v == 0 and least > 0, 'position beyond the kernel')
        check(real(e) >= least, f'omitted Gaussian {r}')


def rejections(probe, x, p):
    """Literal refusals of the evaluator."""
    a, loose = F(1), [WIDE]*6
    source = None if x.table is None else x.probe
    outside = {'Site': ('unsupported', 'Site outside the certificate'),
               'Position': ('unsupported', 'Position outside the certificate'),
               'Moment': ('unsupported', 'Moment order outside the certificate'),
               'Degree': ('unsupported', 'Polynomial degree outside the certificate')}
    top = len(x.weighted)-1
    commands = [
        (('point', 3, F(0)), outside['Site']), (('point', -3, F(0)), outside['Site']),
        (('moment', 3, 0), outside['Site']), (('integral', -3), outside['Site']),
        (('overlap', 0, 3), outside['Site']), (('overlap', 3, 0), outside['Site']),
        (('point', 0, F(5)+power(4-p)), outside['Position']),
        (('point', 0, -F(5)-power(4-p)), outside['Position']),
        (('point', 0, 'infinite'), ('invalid_input', 'Nonfinite position')),
        (('point', 0, 'nan'), ('invalid_input', 'Nonfinite position')),
        (('moment', 0, top+1), outside['Moment']),
        (('moment', 0, -1), ('invalid_input', 'Negative moment order')),
        (('records', top+1, F(0)), outside['Degree']), (('records', -1, F(0)), outside['Degree']),
        (('fit', 0, 0, p, 'none', F(0)), ('unsupported', 'Fit window')),
        (('fit', 0, 65, p, 'none', F(0)), ('unsupported', 'Fit window')),
        (('fit', 0, 12, p+1, 'none', F(0)), ('unsupported', 'Fit cutoff precision')),
        (('locality', F(0)), ('invalid_input', 'Invalid tolerance'))]
    accepted = [('point', 2, F(5)), ('point', -2, F(-5)), ('moment', 2, top), ('overlap', -2, 2)]
    data = x.data(source, p, a, loose, 2, 5)
    rows, _ = run(probe, p, data, [*(c for c, _ in commands), *accepted])
    for (command, (kind, message)), row in zip(commands, rows):
        check(row == ['error', kind, *message.split()], f'refusal of {command}: {row}')
    check(all(r[0] != 'error' for r in rows[len(commands):]), 'edge of the certificate')
    # A radius near the cutoff leaves the rank open.
    rows, _ = run(probe, p, x.data(source, p, a, loose, changes=[('storage', 1, power(-4))]),
                  [('fit', 0, 12, p, 'none', F(0))])
    check(rows == ['error numerical_failure Unresolved singular value cutoff'.split()],
          'unresolved rank')
    # Each budget just below and just above the achieved bound.
    names = [('point', 0, F(1, 4)), ('moment', 0, 0), ('moment', 0, top)]
    rows, _ = run(probe, p, x.data(source, p, a, loose), names)
    achieved = [e for _, e in pairs(rows[0])]+[pairs(r)[0][1] for r in rows[1:]]
    margin = power(-10)
    for k, e in enumerate(achieved):
        if p > 113 and k not in (1, 4):
            continue
        for sign in (-1, 1):
            limits = [*loose]
            limits[k] = rounded(e*(1+sign*margin), p)
            rows, _ = run(probe, p, x.data(source, p, a, limits), names)
            row = rows[max(0, k-2)]
            expected = ['error', 'numerical_failure', 'Moment' if k > 2 else 'Point', 'budget']
            check((row == expected) == (sign < 0), f'budget {k} {sign}')
    # The line itself.
    bad = [((F(0), loose, {}), 'invalid_input', 'Invalid spacing'),
           ((F(-1), loose, {}), 'invalid_input', 'Invalid spacing'),
           ((a, [F(0), *loose[1:]], {}), 'invalid_input', 'Invalid budget'),
           ((a, loose, {'sites': 4097}), 'unsupported', 'Domain limit'),
           ((a, loose, {'extent': 4097}), 'unsupported', 'Domain limit'),
           ((a, loose, {'sites': -1}), 'invalid_input', 'Invalid domain'),
           ((a, loose, {'weighted': [power(-20), power(-21)]}), 'invalid_input',
            'Invalid weighted bounds'),
           ((a, [*loose[:5], power(-4*p)], {}), 'numerical_failure', 'Gram budget')]
    for (spacing, limits, options), kind, message in bad:
        ortho.refused(kind, run, probe, p, x.data(source, p, spacing, limits, **options), [],
                      message=message)


def preconditions(probe, x, p):
    """Declared inputs outside the assumptions, refused before any use.

    An oversized factor holds the right one, so a missing size check delivers
    a result instead of reading outside. The swapped pair keeps the product
    and both Gram matrices: no measured defect can replace the order.
    """
    source, loose = None if x.table is None else x.probe, [WIDE]*6
    big, low, overflow = 2**63-1, -2**63, ('unsupported', 'Gausslet index overflow')
    size = ('invalid_input', 'Invalid fit factor dimensions')
    broken = ('invalid_input', 'Nonfinite fit factors')
    order = ('invalid_input', 'Unordered fit singular values')
    spoiled = [('zero', 1, ('invalid_input', 'Zero fit singular values')), ('rising', 1, order),
               ('negative', 1, ('invalid_input', 'Negative fit singular value')),
               *((kind, 1, broken) for kind in ('infinite', 'nan', 'left-nan', 'right-nan')),
               ('left-empty', 1, size),
               *((kind, by, size) for kind in ('left-rows', 'left-columns', 'values-size',
                                               'right-rows', 'right-columns') for by in (1, -1))]
    place, far = ('unsupported', 'Position range'), 2**61//x.stride+1
    commands = [(('fit', 0, 1, 20, kind, F(by)), answer) for kind, by, answer in spoiled]
    commands += [
        (('fit', 0, 12, 20, 'swap', F(1)), order),
        (('fit', 0, 2**62, 20, 'none', F(0)), ('unsupported', 'Fit window')),
        (('shape', 0, -1, 0, 0), ('invalid_input', 'Negative position shift')),
        (('shape', 0, 61, 0, 0), place), (('shape', far, 0, 0, 0), place),
        (('shape', -far, 0, 0, 0), place), (('shape', 0, 0, far, 0), place),
        (('shape', 0, 0, -far, 0), place),
        (('shape', 0, 0, 0, -1), ('invalid_input', 'Derivative order')),
        (('shape', 0, 0, 0, 3), ('invalid_input', 'Derivative order')),
        (('lag', 0, low), overflow), (('lag', -1, big), overflow), (('lag', big, -1), overflow),
        (('polynomial', -1, 0), ('invalid_input', 'Negative polynomial degree')),
        (('polynomial', 53, 1), overflow), (('polynomial', 65, 1), overflow),
        (('binomial', 62, 31), overflow),
        (('receive', low), ('invalid_input', 'Invalid amplitude range')),
        (('receive', -1), ('invalid_input', 'Invalid amplitude range')),
        (('row', low), ('invalid_input', 'Invalid amplitude range or budget')),
        (('receive', big), ('invalid_input', 'Invalid amplitude range')),
        *((('row', first), ('invalid_input', 'Invalid amplitude range or budget'))
          for first in (1, big, 1-len(x.taps)//2)),
        *(((name, e), ('unsupported', 'Transfer exponent range'))
          for name in ('store', 'less', 'more') for e in (big, low))]
    accepted = [('shape', 1, 1, 0, 0), ('lag', 0, big), ('polynomial', 5, 1), ('binomial', 20, 10),
                ('receive', 0), ('row', -(len(x.taps)//2)), ('store', 0), ('less', -1), ('more', 1),
                ('point', 0, F(1, 2)), ('polynomial', 0, 0)]
    rows, _ = run(probe, p, x.data(source, p, F(1), loose), [*(c for c, _ in commands), *accepted])
    for (command, (kind, message)), row in zip(commands, rows):
        check(row == ['error', kind, *message.split()], f'precondition {command}: {row[:9]}')
    left = rows[len(commands):]
    check(all(r[0] == c[0] for r, c in zip(left, accepted, strict=True)), 'accepted neighbors')
    (v, e), (w, f) = pairs(left[0])[0], pairs(left[9])[0]
    check(abs(v-w) <= e+f, 'shape at one half')
    check(pairs(left[1])[0][0] == 0 < pairs(left[1])[0][1], 'lag beyond the row')
    check([pairs(r)[0][0] for r in left[7:9]] == [1, 1], 'order of magnitudes')
    check([v for v, _ in pairs(left[2])][1::2] == [rounded(nearby(c, p), p) for c in
          (F(1, 2), F(-1, 50), F(1, 6250))], 'Chebyshev coefficients')
    check(pairs(left[3])[0] == (184756, 0), 'binomial coefficient')
    # A zero matrix has valid factors but nothing to keep.
    middle = len(x.taps)//2
    zero = [(name, n, F(0)) for n in range(-middle, middle+1) for name in ('tap', 'storage')]
    zero += [('weighted', m, F(0)) for m in range(len(x.weighted))]
    rows, _ = run(probe, p, x.data(source, p, F(1), loose, changes=zero),
                  [('fit', 0, 1, 20, 'none', F(0))])
    check(rows == ['error numerical_failure Empty kept singular subspace'.split()],
          f'empty kept set {rows[0][:9]}')


def digits(probe, x, p):
    """Spacings and positions that only the actual type resolves."""
    shift = power(-(p-1) if p < 113 else -90 if p == 113 else -180)
    a, loose, third = 1+shift, [WIDE]*6, rounded(nearby(F(1, 3), p), p)
    fifth = rounded(nearby(F(1, 5), p), p)  # an offset from the fine site with all digits
    source = None if x.table is None else x.probe
    rows, _ = run(probe, p, x.data(source, p, a, loose),
                  [('point', 0, F(0)), ('point', 1, a), ('point', 1, F(1)), ('point', 0, third),
                   ('point', 0, fifth)])
    check(rows[0] == rows[1], 'translation by a spacing with all digits')
    ref = Reference(x)
    for row, t in ((rows[2], 1/a-1), (rows[3], third/a), (rows[4], fifth/a)):
        for r, (v, e) in enumerate(pairs(row)):
            mp.prec = 1400
            exact = ref.value(t, r)/fraction(mp.sqrt(real(a))**(2*r+1))
            check(abs(v-exact) <= e+4*ref.errors[r], f'digits of the position {r}')
            check(r != 1 or p < 113 or abs(v) > 8*e, 'unresolved slope')


def reproducible(probe, x, p):
    """A fresh process returns the same digits for every kind of command."""
    data = x.data(None if x.table is None else x.probe, p, F(1, 2), [WIDE]*6)
    commands = [('point', 1, F(5, 8)), ('integral', 1), ('moment', 1, 2), ('overlap', 0, 1),
                ('metric',), ('records', 1, F(0)), ('fit', 1, 12, 20, 'none', F(0)),
                ('smooth', 2, 0), ('locality', power(-8))]
    if p > 113:
        commands = commands[:5]  # the wide types are slow, their code is the same
    first, _ = run(probe, p, data, commands)
    check(all(r[0] != 'error' for r in first), 'reproduced commands')
    check(run(probe, p, data, commands)[0] == first, 'fresh process')


def bare(probe, p, ratio, taps, weighted, commands, changes=()):
    """One stage with these raw taps and the native fine table."""
    table = ortho.fine_table(None, ratio, p, native=True)
    data = [F(1), *ratio, 1, 4096, 4096, *[WIDE]*6, len(weighted), *weighted, *table.data(),
            -(len(taps)//2), *taps, len(changes), *(v for c in changes for v in c)]
    return run(probe, p, data, commands)[0]


def kernels(probe, p):
    """Reach by the documented rule, tail and rows against exact sums."""
    unit = power(-p)
    for ratio in RATIOS.values():
        rho = F(*ratio)
        table = ortho.fine_table(None, ratio, p, native=True)
        end = len(table.lower)
        mp.prec = p+256

        def majorant(k):
            return (1+real(k*k/rho**2))*mp.exp(real((F(33, 64)*k-F(k*k, 2))/rho**2))

        offsets = [F(0), F(1, 2), F(-1, 2), F(3, 16), F(65, 128)]
        for cut in (F(0), unit/8, power(-12), unit**2/64):
            first, second = (2*unit*power(-40), unit/128) if not cut else (cut, cut)
            fits = [k for k in range(2, end-1) if majorant(k) < real(first) and
                    majorant(k+1) < majorant(k)/4]
            limited, k = not fits, fits[0] if fits else end-2
            rows = bare(probe, p, ratio, [F(1)], [F(0)], [('kernel', f, cut) for f in offsets])
            if limited and majorant(k) >= real(second):
                check(all(r == 'error numerical_failure Kernel beyond the fine table'.split()
                          for r in rows), 'kernel beyond the table')
                print('kernel', p, *ratio, f'cut {float(first):.3g} refused')
                continue
            for f, row in zip(offsets, rows, strict=True):
                reach = int(row[1])
                check((reach, row[2]) == (k-1, str(int(limited))),
                      f'kernel reach {ratio} {float(cut)}: {row[1:3]}, expected {k-1}')
                (tail, fall), *values = pairs(row[2:])
                excess = real(tail)/(4*majorant(k))-1
                check(0 <= excess <= 2**12*real(unit), f'kernel tail {mp.nstr(excess, 5)}')
                check(real(fall) >= majorant(k+1)/majorant(k), 'kernel ratio')

                def exact(n):
                    y = real((f-n)/rho)
                    g = mp.exp(-y*y/2)
                    return g, -y*g, (y*y-1)*g

                outside = [exact(n) for m in range(reach+1, 4*reach+40) for n in (m, -m)]
                for r in range(3):
                    check(sum(abs(v[r]) for v in outside) <= real(tail), 'omitted Gaussians')
                inner = [exact(n)[r] for r in range(3) for n in range(-reach, reach+1)]
                for (v, e), w in zip(values, inner, strict=True):
                    check(abs(real(v)-w) <= real(e), 'kernel value')
            print('kernel', p, *ratio, f'cut {float(first):.3g} reach {k-1}',
                  'limited by the fine table' if limited else 'complete')


def components(probe, p):
    """One charge at a time.

    Witnesses: a change inside a declared radius that needs the charge. Then
    brackets of the documented charge, for terms whose removal would leave a
    wide but still valid bound; these are regression tests of the design.
    """
    e, far = power(-20), 300

    def moved(ratio, taps, at, order, commands):
        weights = [(1+abs(at))**m*e for m in range(order+1)]
        change = ('tap', at, taps[len(taps)//2+at]+e)
        left = bare(probe, p, ratio, taps, weights, commands)
        right = bare(probe, p, ratio, taps, [F(0)]*(order+1), commands, [change])
        power_ = 0
        for a, b in zip(left, right, strict=True):
            check(a[0] == b[0] != 'error', f'component {a} {b}')
            if a[0] in PLAIN:
                continue
            for (v, f), (w, g) in zip(pairs(a), pairs(b), strict=True):
                check(abs(v-w) <= f+g, f'preparation weight of {a[0]} at {at}: '
                      f'{float(abs(v-w)):.4e} above {float(f+g):.4e}')
                power_ = max(power_, abs(v-w)/(f+g) if f+g else 0)
        check(power_ > F(1, 4), f'component without power {float(power_)}')

    # The weight 1+|n| at n = 0, by a distant tap on one fine site.
    moved((3, 4), [F(0)]*far+[F(1)]+[F(0)]*far, far, 1, [('records', 1, F(0))])
    # The Gaussian mean of the moment weight, by the central tap.
    moved((5, 4), [F(1)], 0, 4, [('moment', 0, 4)])
    moved((5, 4), [F(1)], 0, 4, [('moment', 0, 2)])

    def bracket(name, value, expected):
        check(expected <= real(value) <= expected*(1+mp.ldexp(1, -18)),
              f'{name}: {mp.nstr(real(value)/expected, 8)} of the documented charge')

    for ratio in RATIOS.values():
        mp.prec = 256
        rho = real(F(*ratio))
        sigma, end = rho/3, len(ortho.fine_table(None, ratio, p, native=True).lower)
        # Omitted overlaps in the coefficients: 2 T (X^2 + sigma^2) at degree two.
        t = power(-10)
        row, = bare(probe, p, ratio, [F(1)], [F(0)]*3, [('coarse', 2)], [('fine-tail', 0, t)])
        front = (mp.pi*sigma**2)**(mp.mpf(1)/4)/(mp.sqrt(2*mp.pi)*rho)
        for m, w in enumerate((1, mp.mpf(end)/3, (mp.mpf(end)/3)**2+sigma**2)):
            bracket(f'omitted overlaps in coefficient {m}', pairs(row)[m][1],
                    front*2*real(t)*w)
        # Omitted lags of the derivative norms: 2 T (3 + w^2) on both sides.
        t, unit = power(-34), 1/(2*sigma**2)
        row, _ = bare(probe, p, ratio, [F(1)], [F(0)], [('locality', power(-10))],
                      [('fine-tail', 0, t)])
        first, second = pairs([row[0], *row[2:]])[:2]
        w = mp.mpf(end)**2/(2*rho**2)
        for r, (v, f) in enumerate((first, second), 1):
            bracket(f'omitted lags of derivative {r}', f, 2*real(t)*(3+w*w)*unit**r/real(v))
        # Preparation in the norms: e (2 sqrt x + e) with the norm of the primitive.
        t = power(-30)
        row, _ = bare(probe, p, ratio, [F(1)], [t], [('locality', power(-10))])
        first, second = pairs([row[0], *row[2:]])[:2]
        for r, (v, f) in enumerate((first, second), 1):
            g = real(t)*mp.sqrt((1, 3)[r-1]*unit**r)
            bracket(f'preparation of derivative {r}', f, g*(2*real(v)+g)/real(v))
        # Nodes and remainder of the Fourier quadrature.
        taps = [F(0)]*16+[F(1), F(1), F(3), F(1), F(1)]+[F(0)]*16
        for tolerance in (power(-10), power(-30)):
            got = bare(probe, p, ratio, taps, [F(0)], [('locality', tolerance)])
            check(len(got) == 2, f'locality fixture {got}')
            row = got[1]
            nodes, last = map(int, row[1:3])
            (rest, _), (dropped, _) = pairs(row[2:])
            check(last == 2 and dropped == 0, 'quadrature taps')

            def remainder(n):
                rows = []
                for eighth in range(9, 17):
                    q = mp.mpf(eighth)/8
                    lift = mp.pi*(q-1/q)/4
                    top = sum(real(abs(c))*mp.exp(lift*abs(k-18)/3) for k, c in enumerate(taps))
                    rows.append(8*sigma*mp.sqrt(mp.pi)*top**2*mp.exp((lift*sigma)**2)/(q-1)/q**n)
                return min(rows)

            check(remainder(nodes)*(1-mp.ldexp(1, -20)) <= real(rest) <= real(tolerance)/2,
                  f'quadrature remainder at {nodes} nodes')
            check(nodes == 4 or 2*remainder(nodes-2) >= real(tolerance)*(1-mp.ldexp(1, -20)),
                  f'quadrature nodes {nodes}')


def tables(p):
    """The literal tables fail on every deviation, in both directions."""
    limit = power(-20)

    def report(bound=3*limit, name='fit12', cause='c', error=F(0), excess=3*limit):
        result = Report('line', '1', p, p)
        result.add(name, error, bound, limit)
        result.add('smooth', F(0), limit/2, limit)
        result.causes[name] = cause
        result.allow(name, excess, limit, F(0))
        result.refused['locality'] = 'radius'
        return result

    key = ('line', '1', p)
    pinned, excesses = {key: 'fit12:2bc locality:radius'}, {key: 'fit12:1'}
    names = ('fit', 'smooth', 'locality')
    settled(report(), pinned, excesses, names)
    settled(report(4*limit), pinned, excesses, names)  # the end of the interval
    changed_ = [(report(5*limit), pinned, excesses), (report(2*limit), pinned, excesses),
                (report(limit/2), pinned, excesses), (report(name='fit16'), pinned, excesses),
                (report(cause='a'), pinned, excesses), (report(error=2*limit), pinned, excesses),
                (report(error=F(3, 4)*limit), pinned, excesses), (report(), {}, excesses),
                (report(), pinned, {}), (report(excess=limit), pinned, excesses),
                (report(excess=5*limit), pinned, excesses),
                (report(), {key: 'fit12:2bc'}, excesses),
                (report(), {key: pinned[key]+' smooth:0ba'}, excesses),
                (report(), {key: 'fit12:2bc locality:subspace'}, excesses)]
    for k, case in enumerate(changed_):
        try:
            settled(*case, names)
        except ValueError as e:
            check('new' in str(e), f'table {e}')
        else:
            raise ValueError(f'changed limit {k} accepted')
    zero = Report('line', '1', p, p)
    zero.allow('fit12', F(0), F(0), F(0))
    ortho_failed = False
    try:
        zero.allow('fit12', power(-p), F(0), F(0))
    except ValueError:
        ortho_failed = True
    check(ortho_failed, 'defect without coefficients accepted')
    check([magnitude(v, F(1)) for v in (F(1, 2)+power(-9), F(1), 1+power(-9), F(2), F(5))] ==
          [0, 0, 1, 1, 3], 'magnitudes')


def strictness(line_probe, probe, records):
    """Orders 1 to 11 are refused and 0 is not: the wide single stage."""
    x = Prepared(line_probe, ['W660'], records, (1, 1), 12, 53)
    for a in (F(1), F(1, 2), F(1, 4)):
        commands = [('moment', j, m) for j in (0, 1) for m in range(13)]+[('integral', 0)] + \
            [('point', 0, a*t) for t in (F(0), F(1, 2), F(4))]
        wide = run(probe, 53, x.data(line_probe, 53, a, [WIDE]*6), commands)[0]
        rows = run(probe, 53, x.data(line_probe, 53, a, budgets(53)), commands)[0]
        report = Report('W660', '1', 53, 53)
        count = refusals(report, commands, rows, wide, budgets(53), a, 53)
        check(0 < count < len(commands), 'power of the refusals')
        # Budgets at the delivered bounds: below, equal, above. The scaled
        # radius is exact at unit spacing only.
        if a == 1:
            bounds = [e for _, e in pairs(wide[commands.index(('point', 0, F(1, 2)))])] + \
                [pairs(wide[commands.index(('integral', 0))])[0][1],
                 pairs(wide[commands.index(('moment', 0, 4))])[0][1]]
            for k, e in enumerate(bounds):
                for sign in (-1, 0, 1):
                    limits_ = [WIDE]*6
                    limits_[k] = e*(1+sign*power(-52)) if sign else e
                    limits_[k] = rounded(limits_[k], 53)
                    got = run(probe, 53, x.data(line_probe, 53, a, limits_), commands)[0]
                    refusals(report, commands, got, wide, limits_, a, 53)


CONTRACTS = ('basic', 'operations', 'components', 'refusals', 'truncations', 'values', 'records', 'smooth',
             'locality')


def contracts(line_probe, probe, records, precisions, parts):
    for p in precisions:
        begin = cpu()
        if 'operations' in parts:
            operations(probe, p)
            kernels(probe, p)
        if 'basic' in parts:
            if line_probe:
                ortho.transfers(line_probe, p)
        if 'components' in parts:
            components(probe, p)
        if 'refusals' in parts:
            tables(p)
            strictness(line_probe, probe, records)
        if not set(parts)-{'operations', 'components', 'refusals'}:
            print('contracts', p, *parts, f'{cpu()-begin:.2f} s', flush=True)
            continue
        x = Prepared(line_probe, ['W212'], records, (1, 1), 2, min(p, 256))
        x.probe = line_probe
        for part in parts:
            if part == 'truncations':
                truncations(probe, x, p)
            elif part not in ('basic', 'operations', 'components', 'refusals'):
                charges(probe, x, p, part)
        if 'basic' in parts:
            rejections(probe, x, p)
            preconditions(probe, x, p)
            digits(probe, x, p)
            reproducible(probe, x, p)
        print('contracts', p, *parts, f'{cpu()-begin:.2f} s', flush=True)


def main():
    global PILOT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('probe', type=Path)
    parser.add_argument('--line-probe', type=Path, help='part C producer, needs MPFR')
    parser.add_argument('--precisions', type=int, nargs='+', default=[])
    parser.add_argument('--pilot', action='store_true', help='print limits instead of failing')
    parser.add_argument('--groups', nargs='+', choices=QUANTITIES, default=list(QUANTITIES))
    parser.add_argument('--full', action='store_true', help='all measurements of the grid')
    parser.add_argument('--ratio', choices=RATIOS, default='1')
    parser.add_argument('--contracts', nargs='+', choices=CONTRACTS)
    parser.add_argument('--guard', action='store_true', help='resolved defects of depth four')
    parser.add_argument('--reference', action='store_true', help='refine the references')
    parser.add_argument('--line', nargs='+', choices=[n for n in iso.CLASSES if n != 'W1092'])
    args = parser.parse_args()
    records = iso.pinned(args.records)
    PILOT = args.pilot
    if args.contracts:
        contracts(args.line_probe, args.probe, records, args.precisions, args.contracts)
        return
    if args.guard:
        guard(args.line_probe, args.probe, records, args.ratio)
        return
    if args.reference:
        references(args.line_probe, args.line, records, RATIOS[args.ratio])
        return
    spacings = [F(1, 2), F(1), F(1, 4)] if args.full else [F(1, 2)]
    previous = None
    for p in args.precisions:
        previous = study(args.line_probe, args.probe, args.line, records, RATIOS[args.ratio], p,
                         min(p, 256), spacings, not args.full, args.groups,
                         previous if p >= 256 else None)
        if p < 113:
            previous = None
    print('peak child KiB', resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
          'checker KiB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == '__main__':
    main()
