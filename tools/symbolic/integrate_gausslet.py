#!/usr/bin/env python3
"""Independent numerical verification of the Gaussian sum and the integrals of G1.

Gaussian sum for 1/r, part B:

CGS-EQ-001 and CGS-EQ-002, docs/formulation/gausslet/mapped-integrals.md, and
CGS-EQ-102, CGS-EQ-103, CGS-EQ-105, CGS-EQ-106 of the derivations. Assumptions:
r, R_max, tau_max, h positive; q_- < q_+. Criteria and ceilings:
docs/verification/gausslet-integrals.md, "Coulomb sum". This is high-precision
numerics, not symbolic proof.

The probe reads and writes exact dyadics. The checker solves the alias bound for
the step by bisection and finds the node numbers by search over the exact nodes;
production uses closed forms and logarithms. The sum is compared with 1/r and,
term by term, with the exact nodes. No helper of the other checkers is used.

One-body integrals, part C: GCM-EQ-001, GCM-EQ-002, GIN-EQ-001, GIN-EQ-002 and
GIN-EQ-003 of the formulation, GIN-EQ-102 and GCM-EQ-107 of the derivations.
Production sums equal steps in u or in the scaled distance from the center. The
checker integrates in x with Gauss-Legendre panels, so it needs no inverse map,
and differentiates u(x) and the functions themselves numerically. Common inputs
are the amplitudes of the line, the definition of the map and the request.
Assumptions: core sizes, strength, spacing and exponents positive, all real.
Only --prepare, which writes the line data, calls the G0 programs.
"""
import argparse
import math
import random
import subprocess
from fractions import Fraction
from pathlib import Path

from mpmath import mp, mpf
from mpmath.libmp import from_man_exp, mpf_exp, to_fixed

# Fixed before the first run. The ceiling is that of the evaluation of the sum.
CEILING = {24: 16, 53: 44, 113: 80, 256: 80}  # powers of two
NORMAL = {24: -126, 53: -1022, 113: -16382, 256: -1073741824}  # smallest normal exponent
TOP = {24: 128, 53: 1024, 113: 16384, 256: 1073741823}  # numbers are below 2 to this power
SEED = 20261224
LIMIT = 2**20
# Tolerance, step, terms at tau_max = 1e4 and 1e5 for R_max = 30: design table.
COUNTS = (('1e-6', '0.332', 47, 54), ('1e-10', '0.205', 84, 96), ('1e-14', '0.148', 128, 143),
          ('1e-32', '0.066', 410, 445), ('1e-70', '0.030', 1462, 1538))
WORST = {}


def check(good, message):
    if not good:
        raise AssertionError(message)


def within(label, value, limit):
    """Largest ratio of an error to its limit, which it must not exceed."""
    ratio = abs(value)/limit
    WORST[label] = max(WORST.get(label, mpf(0)), ratio)
    check(ratio <= 1, f'{label}: ratio {mp.nstr(ratio, 8)}')


def rounded(v, p):
    """Nearest number with p bits; the callers stay in the normal range."""
    with mp.workprec(p):
        return +mpf(v)


def adjacent(v, p, up):
    """The next number with p bits above or below a positive one with p bits."""
    significand, exponent = mp.frexp(v)  # 1/2 <= significand < 1
    if not up and significand == 0.5:
        exponent -= 1  # below a power of two the spacing is half as large
    return v+(1 if up else -1)*mp.ldexp(mpf(1), int(exponent)-p)


def fits(v, p):
    """A positive normal number of the type with p bits."""
    return mp.ldexp(mpf(1), NORMAL[p]) <= v < mp.ldexp(mpf(1), TOP[p])


def encode(v):
    if isinstance(v, str):
        return v
    sign, man, exponent, _ = mpf(v)._mpf_
    return ('-' if sign else '')+(f'{int(man):b}p{exponent}' if man else '0p0')


def decode(s):
    digits, exponent = s.split('p')
    return mp.ldexp(mpf(int(digits, 2)), int(exponent))  # exact, p < mp.prec


# The bounds of the ideal sum ------------------------------------------------

def alias_bound(h):
    return 2*mp.sqrt(2)/mp.expm1(mp.pi**2/(2*h))


def alias_amplitude(h):
    """First term of the first line of CGS-EQ-102, the leading alias."""
    return 2/mp.sqrt(mp.cosh(mp.pi**2/h))


def alias_series(h, r):
    """The first two harmonics of the relative alias error, CGS-TR-001."""
    value = mpf(0)
    for m in (1, 2):
        k = 2*mp.pi*m/h
        value += 2*mp.re(mp.expj(k*mp.log(r))*mp.gamma(mp.mpc(0.5, -k/2)))/mp.sqrt(mp.pi)
    return value


def merged_bound(h, q, r):
    return h/mp.sqrt(mp.pi)*(r*mp.exp(q*h))**5/mp.expm1(5*h)


STEPS = {}


def steepest(tolerance):
    """The largest step that keeps the alias bound: bisection in ln h."""
    key = mp.prec, tolerance
    if key not in STEPS:
        STEPS[key] = bisected_step(tolerance)
    return STEPS[key]


def bisected_step(tolerance):
    low, high = mpf(-30), mpf(30)
    while high-low > mpf(2)**(8-mp.prec):
        middle = (low+high)/2
        low, high = (middle, high) if alias_bound(mp.exp(middle)) <= tolerance else (low, middle)
    return mp.exp(low)


def last_integer(holds):
    """The last integer with a condition that holds below it: doubling, bisection."""
    low, high = -1, 1
    while not holds(low):
        low *= 2
    while holds(high):
        high *= 2
    while high-low > 1:
        middle = (low+high)//2
        low, high = (middle, high) if holds(middle) else (low, middle)
    return low


def node_range(h, tolerance, reach, least, slack=0):
    """q_- and q_+ from the exact nodes, with the conditions moved by a slack."""
    first = last_integer(lambda q: merged_bound(h, q, reach) <= tolerance*(1+slack))
    last = 1+last_integer(lambda q: mp.exp(q*h) < least*(1-slack))
    return first, last


class Ideal:
    """The exact sum of a step and a node range."""

    def __init__(self, h, first, last):
        self.h, self.first, self.last = h, first, last
        self.exponents, self.weights = zip(*map(self.term, range(first, last+1)))
        # Total weight and mean exponent of the omitted small nodes, by their
        # series in closed form, CGS-TR-002.
        tau = mp.exp(first*h)
        zeroth, second = tau/mp.expm1(h), tau**3/mp.expm1(3*h)
        self.exponents = (second/zeroth, *self.exponents)
        self.weights = (2*h/mp.sqrt(mp.pi)*zeroth, *self.weights)

    def term(self, q):
        tau = mp.exp(q*self.h)
        return tau**2, 2*self.h/mp.sqrt(mp.pi)*tau


def total(exponents, weights, r):
    """The sum at r. Terms below 2^(-2 prec) of their weight are left out: with at
    most thousands of terms this is far below the working precision."""
    square, limit = r*r, 2*mp.prec*mp.ln2
    return mp.fsum(w*mp.exp(-z*square) for z, w in zip(exponents, weights) if z*square < limit)


class Sum:
    """Decoded output of the probe."""

    def __init__(self, words):
        self.first, self.last, count, weights = map(int, words[:4])
        check(count == weights == self.last-self.first+2 and len(words) == 10+2*count,
              'inventory of terms')
        values = [decode(s) for s in words[4:]]
        self.step, self.node, self.alias, self.merged, self.rounding, self.evaluation = values[:6]
        self.exponents, self.weights = values[6:6+count], values[6+count:]


class Checker:
    def __init__(self, probe, p):
        self.probe, self.p = probe, p
        self.unit = mpf(2)**-p  # roundoff of the stored numbers
        self.eps = mpf(2)**-(53 if p == 24 else p)  # and of the evaluation

    def real(self, v):
        return rounded(mpf(v), self.p)

    def run(self, commands):
        text = '\n'.join(' '.join(map(encode, command)) for command in commands)
        run = subprocess.run([self.probe, str(self.p)], input=text, text=True,
                             stdout=subprocess.PIPE, check=True)
        rows = [line.split() for line in run.stdout.splitlines()]
        check(len(rows) == len(commands), 'probe inventory')
        return rows

    def good(self, commands):
        rows = self.run(commands)
        for row, command in zip(rows, commands):
            check(row[0] == command[0], f'{command[0]}: {" ".join(row)[:200]}')
        return [row[1:] for row in rows]

    def refused(self, command, kind, reason):
        row = self.run([command])[0]
        check(row[:2] == ['error', kind] and reason in ' '.join(row[2:]),
              f'refusal {reason}: {" ".join(row)[:200]}')

    def slack(self, name):
        """Relative rounding near a decision: merged bound (first), node (last)."""
        return {'first': 61, 'last': 8}[name]*self.eps

    # One request -------------------------------------------------------------

    def record(self, s, tolerance, reach, least, label):
        """Every returned number except the behavior of the sum in r."""
        h, eps, unit = s.step, self.eps, self.unit
        check(alias_bound(h) <= tolerance, f'{label}: step above the alias bound')
        check(h >= steepest(tolerance)*(1-128*eps-2*unit), f'{label}: step needlessly small')
        for name, q in ('first', s.first), ('last', s.last):
            slack = self.slack(name)
            low, high = (node_range(h, tolerance, reach, least, x) for x in (-slack, slack))
            i = name == 'last'
            check(min(low[i], high[i]) <= q <= max(low[i], high[i]),
                  f'{label}: {name} node {q}, expected {low[i]} to {high[i]}')
        # The comparisons in `Work` survive the rounding to nearest.
        check(s.node >= least, f'{label}: last node below the request')
        check(s.alias <= tolerance and s.merged <= tolerance, f'{label}: component above tolerance')
        ideal = Ideal(h, s.first, s.last)
        y = mp.pi**2/(2*h)
        for name, value, exact, limit in (
                ('last node', s.node, mp.exp(s.last*h), 8*eps+unit),
                ('alias bound', s.alias, alias_bound(h), (4*y+12)*eps+unit),
                ('merged bound', s.merged, merged_bound(h, s.first, reach),
                 61*eps+unit)):
            within(f'reported {name}', value/exact-1, limit)
        check(all(a < b for a, b in zip(s.exponents, s.exponents[1:])), f'{label}: order of terms')
        for k in range(len(s.exponents)):
            name, zeta, omega = ('merged', 24, 19) if k == 0 else ('regular', 8, 12)
            within(f'{name} exponent', s.exponents[k]/ideal.exponents[k]-1, zeta*eps+unit)
            within(f'{name} weight', s.weights[k]/ideal.weights[k]-1, omega*eps+unit)
        # The stated forms of the two estimates, with the reported alias bound,
        # which was tested above. Its rounding, that of 1 + alias, that of the
        # product and the storage make two roundoffs of either type.
        factor = 1+s.alias
        rounding = (44*eps+3*unit)*factor
        whole = rounding+(len(s.exponents)+9)*unit*factor
        for name, value, form in (('rounding', s.rounding, rounding),
                                  ('evaluation', s.evaluation, whole)):
            check(abs(value/form-1) <= (2*unit+2*eps)*(1+mpf(2)**-10),
                  f'{label}: form of the {name} estimate')
        return ideal

    def distances(self, s, reach, count):
        """Logarithmic distances from 1/(sqrt(2) tau_+) to R_max, rounded inward."""
        low, high = mp.log(1/(mp.sqrt(2)*s.node)), mp.log(reach)
        points = [self.real(mp.exp(low+(high-low)*k/(count-1))) for k in range(count)]
        points[0] *= 1+4*self.unit
        return [self.real(points[0]), *points[1:-1], reach]

    def pointwise(self, s, ideal, reach, direct, label, ceiling=True):
        """CGS-EQ-002 for the ideal sum, and the two estimates of the stored one."""
        alias, node = alias_bound(s.step), mp.exp(s.last*s.step)
        for r, value in direct:
            merged = merged_bound(s.step, s.first, reach)*(r/reach)**5
            tail = mp.erfc(r*node)
            exact = r*total(ideal.exponents, ideal.weights, r)-1
            check(-alias-merged-tail <= exact <= alias, f'{label}: bounds at r = {mp.nstr(r, 8)}')
            within('ideal sum above 1/r / alias bound', max(exact, 0), alias)
            within('ideal sum below 1/r / three bounds', min(exact, 0), alias+merged+tail)
            stored = r*total(s.exponents, s.weights, r)-1
            computed = r*value-1
            within('stored terms / rounding estimate', stored-exact, s.rounding)
            within('direct evaluation / evaluation estimate', computed-exact, s.evaluation)
            if ceiling:
                beyond = max(computed-alias, -alias-merged-tail-computed, 0)
                limit = mpf(2)**-CEILING[self.p]
                within('direct evaluation beyond the bounds / ceiling', beyond, limit)
                within('direct evaluation minus ideal sum / ceiling', computed-exact, limit)

    def request(self, tolerance, reach, least, points=400, label=None, ceiling=True, radii=()):
        """One request with everything above, at own distances or at those given."""
        tolerance, reach, least = map(self.real, (tolerance, reach, least))
        label = label or f'{mp.nstr(tolerance, 5)} {mp.nstr(reach, 5)} {mp.nstr(least, 5)}'
        command = ['sum', tolerance, reach, least]
        s = Sum(self.good([command])[0])
        ideal = self.record(s, tolerance, reach, least, label)
        # Beyond R_max only the merged term changes its size: to 10 R_max.
        radii = [self.real(r) for r in radii]
        if not radii:
            radii = self.distances(s, reach, points)
            radii += [self.real(reach*mpf(10)**(mpf(k)/20)) for k in range(1, 21)]
        rows = self.good([command]+[['value', r] for r in radii])[1:]
        self.pointwise(s, ideal, reach, [(r, decode(row[0])) for r, row in zip(radii, rows)],
                       label, ceiling)
        return s, ideal

    # The three errors apart --------------------------------------------------

    def alias(self, h, tolerance):
        """The infinite sum at 64 phases of ln r over one period h."""
        bound, leading = alias_bound(h), alias_amplitude(h)
        small = bound*mpf(2)**-30
        # Omitted small nodes cost about r tau, omitted large ones erfc(r tau).
        first = int(mp.floor(mp.log(small)/h))-1
        last = int(mp.ceil(mp.log(mp.sqrt(-mp.log(small))+1)/h))+2
        terms = [Ideal.term(self_h(h), q) for q in range(first, last+1)]
        largest = mpf(0)
        for k in range(64):
            r = mp.exp(h*k/64)
            largest = max(largest, abs(r*total(*zip(*terms), r)-1))
        check(largest <= tolerance, 'isolated alias error above the tolerance')
        within('isolated alias error / bound', largest, bound)
        check(largest >= mpf('0.99')*leading, 'isolated alias error below its leading term')

    def phases(self, s, reach):
        """The signed alias error of the stored sum, CGS-TR-001, over one period.

        At R_max/1000 the merged term and the large nodes are negligible.
        """
        for k in range(16):
            r = reach/1000*mp.exp(s.step*k/16)
            stored = r*total(s.exponents, s.weights, r)-1
            limit = (s.rounding+merged_bound(s.step, s.first, r)+mp.erfc(r*mp.exp(s.last*s.step))
                     + alias_bound(s.step)**3)  # the harmonics m > 2
            within('signed alias error', stored-alias_series(s.step, r), limit)

    def small_nodes(self, s, ideal, reach):
        """CGS-EQ-103 for the stored merged term, from R_max to 10 R_max."""
        h, scale = s.step, 2*s.step/mp.sqrt(mp.pi)
        cut = s.first-int(mp.ceil((mp.prec+10)*mp.ln2/h))
        nodes = [mp.exp(q*h) for q in range(cut, s.first)]
        for k in range(5):
            r = reach*mpf(10)**(mpf(k)/4)
            omitted = scale*mp.fsum(t*mp.exp(-(r*t)**2) for t in nodes)
            merged = ideal.weights[0]*mp.exp(-ideal.exponents[0]*r*r)
            stored = s.weights[0]*mp.exp(-s.exponents[0]*r*r)
            check(omitted-merged >= -omitted*mpf(2)**(20-mp.prec), 'CGS-EQ-103 sign')
            within('merged term, error / CGS-EQ-103', omitted-merged,
                   min(ideal.weights[0], merged_bound(h, s.first, r)/r))
            within('merged term as stored', r*(stored-merged), s.rounding)
        # The exponent is a mean: the second-order term cancels, so the error at
        # small r falls as r^4.
        r = 1/(mpf(2)**20*mp.exp(s.first*h))
        omitted = scale*mp.fsum(t*mp.expm1(-(r*t)**2) for t in nodes)
        merged = ideal.weights[0]*mp.expm1(-ideal.exponents[0]*r*r)
        check(abs(omitted/merged-1) < mpf(2)**-36, 'merged term, mean exponent')

    def large_nodes(self, s, least):
        """CGS-EQ-105: the integral of the omitted nodes behind the reported one."""
        h, last = s.step, mp.log(s.node)/s.step
        check(abs(last-s.last) < mpf(2)**-10, 'reported last node')
        count = int(mp.ceil((mp.prec+10)*mp.ln2/(2*h)))
        omitted = mp.fsum(w*(mp.pi/z)**mpf(1.5) for z, w in
                          (Ideal.term(self_h(h), s.last+k) for k in range(1, count)))
        closed = 2*mp.pi*h/(mp.exp(2*s.last*h)*mp.expm1(2*h))
        check(abs(omitted/closed-1) < mpf(2)**(30-mp.prec), 'CGS-EQ-105 closed form')
        within('integral of the omitted large nodes / bound', omitted, mp.pi*mp.exp(-2*s.last*h))
        # The request alone, so that a consistent loss of the last node fails.
        within('integral of the omitted large nodes / request', omitted, mp.pi/least**2)

    # CGS-EQ-106 for one normalized 1s density --------------------------------

    def energies(self, s, ideal, reach, z):
        """Attraction and Hartree energy with the stored sum in closed form.

        The bounds are those of the ideal sum, not the reported ones, which are
        rounded; the storage estimate covers the difference of the two sums.
        """
        extra = 600  # the recursion cancels for small exponents
        attraction = hartree = mpf(0)
        with mp.workprec(mp.prec+extra):
            a = 2*mpf(z)
            for zeta, weight in zip(s.exponents, s.weights):
                m = moments(a, zeta)
                # Density a^3 exp(-a r)/(8 pi) and its autocorrelation.
                attraction += weight*a**3/2*m[2]
                hartree += weight*a**3/16*(m[2]+a*m[3]+a*a*m[4]/3)
            attraction, hartree = z*attraction, hartree/2
        for name, value, exact, local in (
                ('attraction', attraction, mpf(z)**2, z*mpf(z)**3/mp.pi),
                ('Hartree', hartree, mpf(5)*z/16, mpf(z)**3/(16*mp.pi))):
            # Charge or pairs beyond R_max: less than exp(-a R)(1 + a R)^4.
            outside = ideal.weights[0]*mp.exp(-a*reach)*(1+a*reach)**4*z
            relative = alias_bound(s.step)+merged_bound(s.step, s.first, reach)+s.rounding
            bound = relative*exact+mp.pi*mp.exp(-2*s.last*s.step)*local+outside
            within(f'1s {name} energy / CGS-EQ-106', value-exact, bound)

    # Fixed cases -------------------------------------------------------------

    def goals(self):
        goals = ['1e-6'] + ['1e-10']*(self.p >= 53) + ['1e-25']*(self.p >= 113)
        for tolerance in goals:
            for reach, least in (('30', '1e4'), ('30', '1e5'), ('55', '4e4')):
                s, ideal = self.request(tolerance, reach, least, 400 if least != '1e5' else 80)
                table = {row[0]: row for row in COUNTS}.get(tolerance)
                if table and reach == '30':
                    check(len(s.exponents) == table[3 if least == '1e5' else 2],
                          f'terms {tolerance} {least}')
                if reach == '55' and tolerance == '1e-10':
                    check((s.first, s.last, len(s.exponents)) == (-40, 52, 94), 'pilot sum')
                check(least_ok(s, self.real(least)), 'last node outside its period')
                if least != '1e5':
                    self.small_nodes(s, ideal, self.real(reach))
                    self.large_nodes(s, self.real(least))
                    for z in (1, 4):
                        self.energies(s, ideal, self.real(reach), z)
            self.alias(s.step, self.real(tolerance))
            self.phases(s, self.real(reach))

    def counts(self):
        """The design table from the checker alone."""
        with mp.workprec(400):
            for tolerance, step, *counts in COUNTS:
                h = steepest(mpf(tolerance))
                check(mp.nint(1000*h) == mp.nint(1000*mpf(step)), f'step at {tolerance}')
                for least, count in zip(('1e4', '1e5'), counts):
                    first, last = node_range(h, mpf(tolerance), 30, mpf(least))
                    check(last-first+2 == count, f'count at {tolerance}, {least}')

    def others(self):
        """Extreme but allowed tolerances, other scales, random requests."""
        four = 4*self.unit
        # Four roundoffs are below the ceilings only in the wide types.
        self.request(four, 30, 1e4, 40, 'four roundoffs')
        self.request(adjacent(four, self.p, True), 30, 1e4, 3, 'next above four roundoffs')
        self.request(1, 30, 1e4, 40, 'tolerance one', ceiling=False)
        # Four roundoffs of mpfr need thousands of terms; the goals cover that type.
        for tolerance in (mpf(1), four)[:2 if self.p < 256 else 1]:
            command = ['sum', self.real(tolerance), mpf(30), mpf(10**4)]
            self.alias(Sum(self.good([command])[0]).step, tolerance)
        self.request('1e-6', '1e-3', '1e7', 40, 'short distances')
        self.request('1e-6', '1e9', '1e-7', 40, 'long distances')
        source = random.Random(SEED)
        for i in range(12):
            low = max(mp.log10(four*2), -25)
            self.request(mpf(10)**mpf(source.uniform(float(low), -1)),
                         mpf(10)**mpf(source.uniform(-2, 4)), mpf(10)**mpf(source.uniform(3, 7)),
                         20, f'random {i}')

    def around(self, exact, name):
        """The rounded threshold, both true neighbors, and a number on either side
        that is four times the rounding of the decision away."""
        middle = self.real(exact)
        away = max(8*self.unit, 4*self.slack(name))
        return ((self.real(middle*(1-away)), -1), (adjacent(middle, self.p, False), 0), (middle, 0),
                (adjacent(middle, self.p, True), 0), (self.real(middle*(1+away)), 1))

    def boundaries(self):
        """Requests at the computed node or component itself, and their neighbors.

        Every third integer in the wide types, for the test time only, and zero.
        """
        stride = 3 if self.p > 53 else 1
        tolerance = self.real('1e-6')
        reach, least = mpf(30), mpf(10**4)
        h = Sum(self.good([['sum', tolerance, reach, least]])[0]).step
        cases = []  # request, first and last node or None where rounding decides
        for q in sorted({*range(-13, 41, stride), 0}):
            for node, side in self.around(mp.exp(q*h), 'last'):
                cases.append(((tolerance, reach, node), None, {-1: q, 1: q+1}.get(side)))
        # The node with q = 0 is exact in every type and is a power of two.
        for node, last in ((adjacent(mpf(1), self.p, False), 0), (mpf(1), 0),
                           (adjacent(mpf(1), self.p, True), 1)):
            cases.append(((tolerance, reach, node), None, last))
        for q in sorted({*range(-40, 21, stride), 0}):
            for r, side in self.around(self.threshold(tolerance, h, q), 'first'):
                cases.append(((tolerance, r, mpf(10)**5), {-1: q, 1: q-1}.get(side), None))
        # Tolerances for which the threshold of R_max is close to a power of two,
        # whose two neighbors have different distances.
        for q in (-9, 0, 1):
            middle = mpf('1e-4')
            power = mpf(2)**mp.nint(mp.log(self.threshold(middle, steepest(middle), q), 2))

            def distance(x):
                # The step that production is to store, up to its rounding.
                step = bisected_step(mp.exp(x))*(1-64*self.eps)
                return mp.log(self.threshold(mp.exp(x), step, q)/power)
            near = self.real(mp.exp(mp.findroot(distance, (mpf(-14), mpf(-2)), solver='anderson',
                                                tol=mpf(2)**(-2*self.p-8))))
            step = Sum(self.good([['sum', near, power, mpf(10)**5]])[0]).step
            edge = self.threshold(near, step, q)
            check(abs(edge/power-1) < 16*self.unit, 'threshold at a power of two')
            beside = [adjacent(power, self.p, up) for up in (False, True)]
            cases += [((near, r, mpf(10)**5), None, None) for r in (power, *beside)]
            cases += [((near, r, mpf(10)**5), {-1: q, 1: q-1}.get(side), None)
                      for r, side in self.around(edge, 'first')]
        rows = self.good([['sum', *case[0]] for case in cases])
        for (request, first, last), row in zip(cases, rows):
            label = 'boundary '+' '.join(mp.nstr(x, 6) for x in request)
            s = Sum(row)
            self.record(s, *request, label)
            check(last is None or s.last == last, f'{label}: last node {s.last}, wanted {last}')
            check(first is None or s.first == first, f'{label}: first node {s.first}')

    @staticmethod
    def threshold(tolerance, h, q):
        """The R_max at which the merged bound of q reaches the tolerance."""
        return (tolerance*mp.sqrt(mp.pi)*mp.expm1(5*h)/h)**mpf('0.2')/mp.exp(q*h)

    def large_steps(self):
        """Tolerances above one: accepted, of no use, but by the same contract.

        A step of many units makes every power large. Requests with both signs
        of q, some near the ends of the range of the type.
        """
        if self.p == 53:
            # The fifth power is finite, its product with h is not.
            wide = mpf('79.5'), mpf('2e61'), mpf(2)
            s, _ = self.request(*wide, radii=['2e61'], label='large step', ceiling=False)
            check((s.first, s.last, len(s.exponents)) == (0, 1, 3), 'nodes at a large step')
            check(abs(s.merged-mpf('76.8572')) < mpf('1e-4'), 'merged bound at a large step')
            for r, side in self.around(self.threshold(wide[0], s.step, 0), 'first'):
                row = Sum(self.good([['sum', wide[0], r, wide[2]]])[0])
                self.record(row, wide[0], r, wide[2], 'large step, threshold')
                check(side == 0 or row.first == (0 if side < 0 else -1), 'large step, first node')
            s, _ = self.request('28.66452722063037', '2.2173088804114657e136',
                                '4.2135511345959493e-94', radii=['1e136'], ceiling=False)
            check((s.first, s.last) == (-5, -4), 'nodes at a large negative argument')
        source = random.Random(SEED+1)
        # Exponents of ten; the mpfr range itself is too far away for the exchange.
        top = {24: 19, 53: 154, 113: 2465, 256: 2465}[self.p]
        accepted = {-1: 0, 1: 0}
        requests = []
        for _ in range(60 if self.p < 100 else 24):
            tolerance = self.real(mpf(10)**mpf(source.uniform(0, 2.5)))
            reach = self.real(mpf(10)**mpf(source.uniform(-top, top)))
            h = steepest(tolerance)
            first = last_integer(lambda q: merged_bound(h, q, reach) <= tolerance)
            least = mp.exp((first+mpf(source.uniform(0.1, 2.9)))*h)
            if fits(least, self.p):
                requests.append((tolerance, reach, self.real(least)))
        for request, row in zip(requests, self.run([['sum', *request] for request in requests])):
            label = 'large step '+' '.join(mp.nstr(x, 6) for x in request)
            tolerance, reach, least = request
            h = steepest(tolerance)
            first, last = node_range(h, *request)
            ideal = Ideal(h, first, last)
            inside = all(fits(v, self.p) for v in
                         (*ideal.exponents, *ideal.weights, merged_bound(h, first, reach)))
            if row[0] == 'error':
                check(not inside and row[1] == 'numerical_failure', f'{label}: {" ".join(row)}')
                continue
            check(inside, f'{label}: accepted outside the range')
            s = Sum(row[1:])
            self.record(s, *request, label)
            accepted[1 if s.first > 0 else -1] += 1
        check(min(accepted.values()) >= 5, 'large steps at both signs')

    def far_distance(self):
        """r^2 overflows, but the arguments zeta r^2 of the terms are ordinary.

        In mpfr numbers of this size are too long for the exchange.
        """
        if self.p == 256:
            return
        if self.p == 53:
            tolerance, reach, least, r = map(self.real,
                                             ('0.1', '2.48e153', '4.39e-152', '1.35e154'))
        else:  # the lowest sum of the type, for a step that brings it close to the limit
            for k in range(100):
                tolerance = self.real(mpf(100-k)/1000)
                h = steepest(tolerance)
                first = last_integer(lambda q: not fits(Ideal(h, q, q+1).exponents[0], self.p))+1
                if not fits(Ideal(h, first, first+1).exponents[0]/mpf('1.5'), self.p):
                    break
            reach = self.real(self.threshold(tolerance, h, first)*mpf('0.999'))
            least = self.real(mp.exp((first+mpf('2.5'))*h))
            r = self.real(mp.sqrt(mpf(2)**TOP[self.p])*mpf('1.001'))
        check(r*r > mpf(2)**TOP[self.p] and r < 10*reach, 'case of an overflowing square')
        s, _ = self.request(tolerance, reach, least, radii=[r], label='far distance', ceiling=False)
        stored = r*total(s.exponents, s.weights, r)
        check(stored > 16*s.evaluation, 'a sum that counts at the far distance')
        if self.p == 53:
            check(abs(stored-mpf('0.000402475')) < mpf('2e-9'), 'sum at the far distance')

    def integers(self):
        """The two decisions on integers alone, both directions."""
        rows = self.good([['settle', str(3+k), '3'] for k in (-1, 0, 1)] +
                         [['settle', str(-7+k), '-7'] for k in (-1, 0, 1)])
        check([row[0] for row in rows] == ['3']*3+['-7']*3, 'settled integer')
        for guess in (1, 5):
            self.refused(['settle', str(guess), '3'], 'numerical_failure', 'do not settle')
        rows = self.good([['terms', '-1', '0'], ['terms', '5', str(LIMIT+3)]])
        check([row[0] for row in rows] == ['3', str(LIMIT)], 'number of terms')
        for first, last in (0, 0), (1, 0):
            self.refused(['terms', str(first), str(last)], 'invalid_input', 'two regular nodes')
        self.refused(['terms', '5', str(LIMIT+4)], 'unsupported', 'Too many terms')
        # The probe itself refuses integers that its helpers could overflow.
        for low, high in (-2**63, 0), (0, 2**63-1), (-2**63-1, 0), (0, 2**63), (2**61+1, 0):
            for name in 'terms', 'settle':
                self.refused([name, str(low), str(high)], 'invalid_input', 'Probe integer')
                self.refused([name, str(high), str(low)], 'invalid_input', 'Probe integer')

    def refusals(self):
        good = [self.real('1e-6'), mpf(30), mpf(10**4)]
        for i, name in enumerate(('tolerance', 'range', 'last node')):
            for value in ('0p0', '-1p0', 'inf', '-inf', 'nan'):
                command = ['sum', *good]
                command[i+1] = value
                self.refused(command, 'invalid_input', f'Invalid {name} of the sum')
        below = adjacent(4*self.unit, self.p, False)
        self.refused(['sum', below, *good[1:]], 'invalid_input', 'below the roundoff')
        # Reversed node range: the first node for R_max = 30 and the one below.
        s = Sum(self.good([['sum', *good]])[0])
        h, first = s.step, s.first
        self.refused(['sum', *good[:2], self.real(mp.exp((first-mpf(1)/2)*h))], 'invalid_input',
                     'two regular nodes')
        row = self.good([['accept', *good[:2], self.real(mp.exp((first+mpf(1)/2)*h))]])[0]
        check(row == [str(first), str(first+1), '3', '3'], 'smallest sum')
        # A step so large that its powers overflow.
        self.refused(['sum', mpf(2)**(40 if self.p < 256 else 60), *good[1:]],
                     'numerical_failure', 'outside the range')
        if self.p == 24:
            # Every term is normal; only the reported merged bound is not.
            narrow = [self.real(x) for x in ('14.7', '1.135', '21.76')]
            h = steepest(narrow[0])
            first, last = node_range(h, *narrow)
            ideal = Ideal(h, first, last)
            check(all(fits(v, 24) for v in (*ideal.exponents, *ideal.weights, alias_bound(h)))
                  and not fits(merged_bound(h, first, narrow[1]), 24), 'case of the reported bound')
            self.refused(['sum', *narrow], 'numerical_failure', 'outside the range')
            s = Sum(self.good([['sum', narrow[0], mpf(65536), mpf(21)]])[0])
            self.record(s, narrow[0], mpf(65536), mpf(21), 'large step, normal merged bound')
        # Legal numbers at the ends of the type: refused for different reasons.
        if self.p < 256:
            least = mpf(2)**NORMAL[self.p]
            most = mpf(2)**TOP[self.p]*(1-self.unit)
            self.refused(['sum', *good[:2], least], 'invalid_input', 'two regular nodes')
            self.refused(['sum', *good[:2], most], 'numerical_failure', 'outside the range')
            # The neighbor of the wanted node leaves the range of `Work`, which
            # is that of the type except in binary32.
            kind = (('invalid_input', 'two regular nodes') if self.p == 24 else
                    ('numerical_failure', 'do not settle'))
            self.refused(['sum', *good[:2], least*2*self.unit], *kind)
        if self.p == 256:  # the other types cannot reach the limit
            self.refused(['sum', good[0], 'high*1p0', mpf(1)], 'unsupported', 'Too many terms')

    def ends(self):
        """Only the merged term, or only the rounded-up last node, out of range."""
        tolerance = self.real('1e-6')
        h = Sum(self.good([['sum', tolerance, mpf(30), mpf(10**4)]])[0]).step
        with mp.workprec(mp.prec+40):
            low = mpf(NORMAL[self.p])*mp.ln2  # ln of the smallest normal exponent
            edge = self.threshold(tolerance, h, 0)
            ratio = mp.log(mp.expm1(3*h)/mp.expm1(h))

            def request(first, last, base, word):
                """R_max for q_- = first; the last node asked for just above last - 1."""
                r = self.real(edge*mp.exp(base*mpf(NORMAL[self.p])/2*mp.ln2-(first+mpf(1)/2)*h))
                shift = base*mpf(NORMAL[self.p])/2*mp.ln2
                node = self.real(mp.exp((last-1)*h-shift)*(1+mpf(2)**-12))
                other = 'high' if word == 'low' else 'low'
                return ['accept', tolerance, f'{other}*{encode(r)}', f'{word}*{encode(node)}']
            # First node whose merged exponent is normal; the one before still is.
            first = int(mp.ceil((low+ratio)/(2*h)))
            check(2*(first-1)*h > low, 'case of the merged term')
            row = self.good([request(first, first+3, 1, 'low')])[0]
            check(row[:2] == [str(first), str(first+3)], 'lowest sum')
            self.refused(request(first-1, first+2, 1, 'low'), 'numerical_failure',
                         'outside the range')
            top = mpf(TOP[self.p])*mp.ln2
            last = int(mp.floor(top/(2*h)))
            check(2*last*h+mpf(2)**-10 < top < 2*(last+1)*h, 'case of the last node')
            row = self.good([request(last-3, last, -1, 'high')])[0]
            check(row[:2] == [str(last-3), str(last)], 'highest sum')
            self.refused(request(last-2, last+1, -1, 'high'), 'numerical_failure',
                         'outside the range')


def self_h(h):
    """A step without terms, for single nodes."""
    result = object.__new__(Ideal)
    result.h = h
    return result


def least_ok(s, least):
    return least <= s.node < mp.exp(s.step)*least


def moments(a, zeta):
    """Integrals of r^n exp(-a r - zeta r^2) over r > 0 for n = 0 to 4."""
    root = mp.sqrt(zeta)
    values = [mp.sqrt(mp.pi)/(2*root)*mp.exp(a*a/(4*zeta))*mp.erfc(a/(2*root))]
    values.append((1-a*values[0])/(2*zeta))
    for n in range(1, 4):
        values.append((n*values[n-1]-a*values[n])/(2*zeta))
    return values


def check_moments():
    """The closed forms against quadrature, and the exact 1s energies."""
    with mp.workprec(800):
        cases = [(mpf(a), zeta, moments(mpf(a), zeta)) for a in (2, 8)
                 for zeta in (mpf(10)**-6, mpf(1), mpf(10)**6)]
    for a, zeta, values in cases:
        scale = 1/(a+mp.sqrt(zeta))
        panels = [scale*x for x in (0, 1, 2, 4, 8, 16, 32, 64, 128)]
        for n, value in enumerate(values):
            other = mp.quad(lambda r: r**n*mp.exp(-a*r-zeta*r*r), panels)
            check(abs(other/value-1) < mpf(10)**-20, f'moment {n}')
    for a in (2, 8):  # 1s energies with the bare kernel 1/r
        z = mpf(a)/2
        exact = [mp.factorial(n)/mpf(a)**(n+1) for n in range(5)]
        check(abs(z*mpf(a)**3/2*exact[1]-z*z) < mpf(2)**-200, 'attraction with 1/r')
        pairs = mpf(a)**3/16*(exact[1]+a*exact[2]+mpf(a)**2*exact[3]/3)
        check(abs(pairs-5*z/8) < mpf(2)**-200, 'self-repulsion with 1/r')


# One-body integrals ---------------------------------------------------------

# Fixed before the first run: goals and, as powers of two, the ceilings of every
# array, relative to its scale. The uncertainty of the checker must stay below
# one eighth of the ceiling.
GOAL = {24: 12, 53: 40, 113: 80, 256: 80}
ORDER = {24: 8, 53: 8, 113: 12, 256: 12}  # Gauss-Legendre points of one panel
LIMIT_D = mpf(1)/1000
RECORD = ('step', 'largest', 'scale', 'alternation', 'refinement', 'omitted', 'enlargement',
          'amplitude', 'position', 'rounding', 'total')


class Function:
    """The stored function G_0, exact amplitudes in fixed point with `bits`."""

    def __init__(self, words, bits):
        self.bits, take = bits, iter(words)
        skip = [next(take) for _ in range(12)]
        for _ in range(int(next(take))):  # weighted errors
            next(take)
        for _ in range(4):  # fine table: width, precision, cutoff
            next(take)
        for _ in range(2):
            for _ in range(int(next(take))):
                next(take)
        next(take), next(take)
        self.half = -int(next(take))
        self.taps = [int(mp.ldexp(decode(next(take)), bits)) for _ in range(2*self.half+1)]
        check(next(take, None) is None, 'line data')
        self.rho = mpf(int(skip[1]))/int(skip[2])
        self.stride = 3**int(skip[3])
        sigma = self.rho/self.stride
        self.height = int(mp.ldexp((mp.pi*sigma**2)**mpf('-0.25'), bits))
        self.reach = int(self.rho*mp.sqrt(2*bits*mp.log(2)))+2
        self.fall = [int(mp.ldexp(mp.exp(-(k/self.rho)**2/2), bits)) for k in range(self.reach+1)]
        # Largest |G_0| on the cells k <= |u| < k+1, from absolute amplitudes.
        size = [abs(float(mp.ldexp(mpf(t), -bits))) for t in self.taps]
        s, height = float(sigma), float(mp.ldexp(mpf(self.height), -bits))
        self.cells = [height*sum(c*math.exp(-max(0., k-t, t-k-1)**2/(2*s*s))
                                 for c, t in zip(size, (n/self.stride for n in
                                                        range(-self.half, self.half+1))))
                      for k in range(self.half//self.stride+12)]

    def values(self, u, first, last):
        """G_0(u-j) for all sites j, in fixed point."""
        bits = self.bits
        f = to_fixed((u*self.stride)._mpf_, bits)
        near = (f+(1 << (bits-1))) >> bits
        d = mpf((f-(near << bits), -bits))/self.rho
        base = to_fixed(mpf_exp((-d*d/2)._mpf_, mp.prec), bits)
        up = to_fixed(mpf_exp((d/self.rho)._mpf_, mp.prec), bits)
        down = (1 << (2*bits))//up
        e = [0]*(2*self.reach+1)
        for sign, ratio in ((1, up), (-1, down)):
            power = base
            for k in range(self.reach+1):
                e[self.reach+sign*k] = power*self.fall[k] >> bits
                power = power*ratio >> bits
        result = []
        for j in range(first, last+1):
            start = near-self.reach-self.stride*j+self.half  # index of the first amplitude
            low, high = max(0, -start), min(len(e), len(self.taps)-start)
            total = sum(a*b for a, b in zip(self.taps[start+low:start+high], e[low:high])) \
                if low < high else 0
            result.append((total >> bits)*self.height >> bits)
        return result


class Map:
    """GCM-EQ-001 with the numbers of the type. The density comes from u(x) alone."""

    def __init__(self, p, centers, cores, strength, spacing, offset='0', site=None):
        def number(v):
            return rounded(mpf(v), p)
        self.centers, self.cores = [number(v) for v in centers], [number(v) for v in cores]
        self.strength = number(strength) if centers else None
        self.spacing, self.offset = number(spacing), mpf(0)
        # Put a site on a given position, up to the rounding of the offset.
        self.offset = number(offset) if site is None else number(self.u(number(site)))

    def words(self):
        lists = (self.centers, self.cores, [self.strength] if self.centers else [])
        return [w for v in lists for w in (len(v), *map(encode, v))] + \
            [encode(self.spacing), encode(self.offset)]

    def u(self, x):
        value = x/self.spacing-self.offset
        for center, core in zip(self.centers, self.cores):
            y = (x-center)/core
            r = mp.log(abs(y)+mp.sqrt(y*y+1))
            value += (r if y >= 0 else -r)/self.strength
        return value

    def rough(self, x):
        """The density in floating point, for steps and panels only."""
        value = 1/float(self.spacing)
        for center, core in zip(self.centers, self.cores):
            value += 1/math.hypot(float(x-center), float(core))/float(self.strength)
        return value

    def step(self, x, k):
        return mp.ldexp(mpf(1), -k-int(math.floor(math.log2(self.rough(x)))))

    def density(self, x, k):
        """du/dx by a central difference with the step 2^-k of a site."""
        h = self.step(x, k)
        return (self.u(x+h)-self.u(x-h))/(2*h)

    def locate(self, target):
        """A position close to u(x) = target; panels need no more."""
        low, high = mpf(-1), mpf(1)
        while self.u(low) > target:
            low *= 2
        while self.u(high) < target:
            high *= 2
        while high-low > mpf(2)**-40*(abs(low)+abs(high))+mpf(2)**-60:
            middle = (low+high)/2
            low, high = (middle, high) if self.u(middle) < target else (low, middle)
        return rounded((low+high)/2, 53)


LEGENDRE = {}


def legendre(order):
    key = order, mp.prec
    if key not in LEGENDRE:
        rule = []
        for i in range(order):
            x = mp.cos(mp.pi*(i+mpf(3)/4)/(order+mpf(1)/2))
            for _ in range(100):
                a, b = mpf(1), x
                for k in range(2, order+1):
                    a, b = b, ((2*k-1)*x*b-(k-1)*a)/k
                slope = order*(x*b-a)/(x*x-1)
                move = b/slope
                x -= move
                if abs(move) < mpf(2)**(20-mp.prec):
                    break
            rule.append((x, 2/((1-x*x)*slope**2)))
        check(abs(sum(w for _, w in rule)-2) < mpf(2)**(30-mp.prec), 'Gauss-Legendre rule')
        LEGENDRE[key] = rule
    return LEGENDRE[key]


class Panels:
    """Integrals over x on panels that are halved until two changes are small."""

    def __init__(self, reference, breaks, slopes=False):
        self.reference, self.breaks, self.slopes, self.levels = reference, breaks, slopes, []

    def points(self, level):
        while len(self.levels) <= level:
            if self.levels:
                self.breaks = sorted(self.breaks+[(a+b)/2 for a, b in
                                                  zip(self.breaks, self.breaks[1:])])
            self.levels.append([self.reference.point((a+b)/2+(b-a)/2*t, (b-a)/2*w, self.slopes)
                                for a, b in zip(self.breaks, self.breaks[1:])
                                for t, w in legendre(self.reference.order)])
        return self.levels[level]

    def resolve(self, form, scale=None):
        """`form` gives a list from the points; returns it with its uncertainty."""
        target = mpf(2)**-self.reference.ceiling/8/16
        old, changes = None, []
        for level in range(7):
            new = form(self.points(level))
            if old is not None:
                size = max(map(abs, new)) if scale is None else max(scale, max(map(abs, new)))
                changes.append(max(abs(a-b) for a, b in zip(new, old)))
                if len(changes) > 1 and max(changes[-2:]) <= target*size:
                    return new, 4*max(changes[-2:])
            old = new
        raise AssertionError(f'unresolved panels, last changes {changes}')


class Reference:
    """Exact integrals of one mapped basis up to a stated uncertainty."""

    def __init__(self, words, p, mapping, first, last, extra=0, shift=0):
        self.ceiling, self.order = GOAL[p], ORDER[p]
        self.k = 28 if self.ceiling <= 40 else 48  # steps of the differences
        self.bits = 2*self.ceiling+90+extra
        mp.prec = max(p+90, 240, self.bits+3*self.k+40)
        self.g = Function(words, self.bits)
        self.map, self.first, self.last, self.n = mapping, first, last, last-first+1
        self.sites = []
        for j in range(first, last+1):
            x = mapping.locate(j)
            for _ in range(4):  # from 40 bits to far beyond the types
                x -= (mapping.u(x)-j)/mapping.density(x, self.k)
            check(abs(mapping.u(x)-j) < mpf(2)**-(p+30), 'site of the checker')
            self.sites.append(x)
        self.densities = [mapping.density(x, self.k) for x in self.sites]
        self.far = max(map(abs, self.sites))
        # The range: absolute amplitudes outside, largest for w and x^2.
        goal, ell = 2.**-self.ceiling/8/16, float(mapping.spacing)
        cells, far = self.g.cells, float(self.far)
        tail, self.tail = 0., None
        for k in reversed(range(len(cells))):
            weights = 2*cells[k]*math.sqrt(ell*float(min(self.densities)))
            square = 2*(cells[k]*(1+ell*(k+1)/max(far, ell)))**2
            tail += max(weights, square*256)
            if tail > goal:
                break
            self.halo, self.tail = k, mpf(tail)
        check(self.tail is not None, 'range of the checker')
        ends = 2*(first-self.halo), 2*(last+self.halo)
        self.breaks = sorted({mapping.locate(mpf(k)/2+shift) for k in range(ends[0], ends[1]+1)} |
                             set(mapping.centers))
        self.smooth = Panels(self, list(self.breaks))
        self.steep = Panels(self, list(self.breaks), True)

    def point(self, x, w, slopes):
        """x, w, density in fixed point, functions; or their derivatives in x."""
        one, bits = 1 << self.bits, self.bits
        if not slopes:
            density = self.map.density(x, self.k)
            g = self.g.values(self.map.u(x), self.first, self.last)
            return x, w, density, g
        # chi at x-h and x+h with densities from three positions around each.
        h = self.map.step(x, self.k)
        u = [self.map.u(x+m*h) for m in range(-2, 3)]
        left, right = (mp.sqrt((u[i+2]-u[i])/(2*h)) for i in (0, 2))
        a = self.g.values(u[1], self.first, self.last)
        b = self.g.values(u[3], self.first, self.last)
        factor = [int(mp.ldexp(v/(2*h), bits)) for v in (left, right)]
        return x, w, one, [(q*factor[1]-r*factor[0]) >> bits for q, r in zip(b, a)]

    def matrix(self, factor):
        """Upper triangles, column by column, of the integral of f chi_i chi_j."""
        def form(points):
            total, bits = [0]*(self.n*(self.n+1)//2), self.bits
            for x, w, density, g in points:
                weight = factor(x)*w*(density if isinstance(density, mpf) else 1)
                weight = to_fixed(weight._mpf_, 2*bits)
                if weight == 0:
                    continue
                k = 0
                for j in range(self.n):
                    right = g[j]*weight >> bits
                    for i in range(j+1):
                        total[k] += g[i]*right
                        k += 1
            return [mpf((t, -3*bits)) for t in total]
        return form

    def weights(self):
        def form(points):
            total = [mpf(0)]*self.n
            for _, w, density, g in points:
                weight = int(mp.ldexp(w*mp.sqrt(density), self.bits))
                for j in range(self.n):
                    total[j] += mpf((weight*g[j], -2*self.bits))
            return total
        value, doubt = self.smooth.resolve(form)
        return value, doubt+self.tail*max(map(abs, value))

    def power(self, m):
        size = max(self.far, self.map.spacing)**m
        value, doubt = self.smooth.resolve(self.matrix(lambda x: x**m), size/256)
        return value, doubt+self.tail*size/256

    def kinetic(self):
        """Half the integral of chi_i' chi_j', the functions differentiated numerically."""
        value, doubt = self.steep.resolve(self.matrix(lambda x: mpf(1)/2))
        return value, doubt+self.tail*max(self.densities)**2

    def second_form(self):
        """GIN-EQ-102 with all derivatives by differences."""
        def form(points):
            total = [mpf(0)]*(self.n*(self.n+1)//2)
            for x, w, _, _ in points:
                h = self.map.step(x, self.k)
                u = [self.map.u(x+m*h) for m in range(-2, 3)]
                k0 = (u[3]-u[1])/(2*h)
                k1 = (u[3]-2*u[2]+u[1])/h**2
                k2 = (u[4]-2*u[3]+2*u[1]-u[0])/(2*h**3)
                one = mpf(2)**-self.k
                sides = [self.g.values(u[2]+s*one, self.first, self.last) for s in (-1, 1)]
                slope = [(b-a)/(2*one) for a, b in zip(*sides)]
                g = self.g.values(u[2], self.first, self.last)
                term = k1**2/(4*k0**2)-k2/(2*k0)
                k = 0
                for j in range(self.n):
                    for i in range(j+1):
                        total[k] += w*k0/2*(k0**2*slope[i]*slope[j]+term*g[i]*g[j])
                        k += 1
            return [mp.ldexp(t, -2*self.bits) for t in total]
        value, doubt = Panels(self, list(self.breaks)).resolve(form)
        return value, doubt+self.tail*max(self.densities)**2

    def natural(self, exponent, center):
        return min(mpf(1), self.map.density(center, self.k)/mp.sqrt(exponent))

    def factor(self, exponent, center):
        size = self.natural(exponent, center)/256
        width = 1/mp.sqrt(exponent)
        site = 1/mpf(self.map.rough(center))
        panels, reach = self.smooth, width*mp.sqrt(self.bits*mp.log(2))
        if width < site:  # own panels around the center
            low, high = max(self.breaks[0], center-reach), min(self.breaks[-1], center+reach)
            if low >= high:
                return [mpf(0)]*(self.n*(self.n+1)//2), self.tail*size
            steps = int(reach/width)+1
            inner = {center+k*width for k in range(-steps, steps+1)} | set(self.breaks)
            panels = Panels(self, sorted({low, high} | {b for b in inner if low < b < high}))
        value, doubt = panels.resolve(
            self.matrix(lambda x: mp.exp(-exponent*(x-center)**2)), size)
        return value, doubt+self.tail*size


class Basis:
    """Output of the probe for one basis."""

    def __init__(self, row):
        self.n, self.first, self.steps, self.halo = map(int, row[:4])
        n, values = self.n, [decode(v) for v in row[4:7+3*self.n]]
        self.sharp, self.bound, *values = values  # step of rule V, bound of the density
        self.sites = list(zip(values[:2*n:2], values[1:2*n:2]))
        self.weights, self.ratio = values[2*n:3*n], values[3*n]
        self.record = record(row[7+3*n:])

    def counted(self, label, q):
        """Nodes and step of one record: all intervals and one more, without the enlargement."""
        parts = 2 if q['halved'] else 1
        if q['window']:
            intervals, step = 2*q['window'], self.sharp
            check(q['halo'] == 0, f'{label}: one rule')
        else:
            intervals, step = self.steps*(self.n-1+2*self.halo), mpf(1)/self.steps
            check(q['halo'] == self.halo, f'{label}: halo')
        check(q['nodes'] == parts*intervals+1, f'{label}: number of nodes')
        check(abs(q['step']*parts/step-1) < mpf(2)**-50, f'{label}: step in the record')


def record(words):
    check(len(words) == 4+len(RECORD), 'record of the probe')
    result = dict(zip(('nodes', 'halo', 'window', 'halved'), map(int, words)))
    result.update(zip(RECORD, map(decode, words[4:])))
    return result


def arrays(row):
    """Matrices with their records, the exponent faster than the center."""
    n, exponents, centers = map(int, row[:3])
    step, rest, result = 4+len(RECORD)+n*n, row[3:], []
    check(len(rest) == step*exponents*centers, 'arrays of the probe')
    for k in range(exponents*centers):
        part = rest[k*step:(k+1)*step]
        values = [decode(v) for v in part[4+len(RECORD):]]
        matrix = [values[j*n:(j+1)*n] for j in range(n)]
        check(all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(i)), 'symmetry')
        result.append((record(part[:4+len(RECORD)]), matrix))
    return result


def triangle(matrix):
    return [matrix[j][i] for j in range(len(matrix)) for i in range(j+1)]


class Integrals:
    """One-body integrals of one precision."""

    def __init__(self, probe, p, line):
        self.probe, self.p, self.text = probe, p, Path(line).read_text()
        self.waiting = []
        self.ceiling = mpf(2)**-GOAL[p]
        self.goal, self.ceiling_bits = GOAL[p], 2*GOAL[p]
        self.tolerance = mpf(10)**(-6 if p == 24 else -10)

    def number(self, v):
        return rounded(mpf(v), self.p)

    def execute(self, commands, line=None):
        text = (line or self.text)+'\n'+'\n'.join(' '.join(map(str, c)) for c in commands)+'\n'
        return subprocess.run([self.probe, str(self.p)], input=text, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def run(self, commands):
        done = self.execute(commands)
        check(done.returncode == 0, f'probe status {done.returncode}: {done.stderr[:200]}')
        rows = [line.split() for line in done.stdout.splitlines()]
        check(len(rows) == len(commands), 'probe output')
        return rows

    def basis(self, mapping, first, last, bits=None, sites=0, nodes=0):
        return ['basis', *mapping.words(), first, last, bits or self.goal, sites, nodes]

    def sum(self, distance, last):
        """Exponents and weights of 1/r with the trial tolerance of the type."""
        row, = self.run([['sum', *(encode(self.number(v)) for v in
                                   (self.tolerance, distance, last))]])
        check(row[0] == 'sum', ' '.join(row[:20]))
        numbers = [decode(v) for v in row[1:]]
        return numbers[:len(numbers)//2], numbers[len(numbers)//2:]

    @staticmethod
    def factors(exponents, centers):
        return ['factors', len(exponents), *map(encode, exponents),
                len(centers), *map(encode, centers)]

    def results(self, commands):
        """All commands must succeed; a basis or arrays for each."""
        result = []
        for command, row in zip(commands, self.run(commands)):
            check(row[0] == command[0], ' '.join(row[:40]))
            result.append(Basis(row[1:]) if row[0] == 'basis' else
                          None if row[0] == 'change' else arrays(row[1:]))
        return result

    def compare(self, label, values, quadrature, reference, doubt, natural):
        """The acceptance of the verification plan for one array."""
        largest = max(map(abs, reference))
        scale = max(largest, natural/256)
        limit = self.ceiling*scale
        check(doubt <= limit/8, f'{label}: checker unresolved, {mp.nstr(doubt/limit, 5)}')
        error = max(abs(a-b) for a, b in zip(values, reference, strict=True))
        within(f'{label}, error', error+doubt, limit)
        within(f'{label}, checker uncertainty', doubt, limit/8)
        check(error-doubt <= quadrature['total']*scale or error+doubt <= limit/8,
              f'{label}: estimate {mp.nstr(quadrature["total"]*scale, 5)}'
              f' below the error {mp.nstr(error, 5)}')
        check(abs(quadrature['scale']-scale) <= 2*limit and
              abs(quadrature['largest']-largest) <= 2*limit, f'{label}: scale')
        self.sound(label, quadrature)

    def sound(self, label, q):
        parts = max(q['alternation']**2, q['refinement'])+max(q['omitted'], q['enlargement']) + \
            q['amplitude']+q['position']+q['rounding']
        check(abs(parts-q['total']) <= mpf(2)**-20*q['total'] and q['total'] < self.ceiling and
              q['alternation']**2 <= LIMIT_D and
              max(q['omitted'], q['enlargement']) <= self.ceiling/8 and
              min(q[name] for name in RECORD) >= 0, f'{label}: record')

    def widths(self, reference, center):
        """Exponents just on both sides of the switch, sigma = 1/5."""
        density = reference.map.density(center, reference.k)
        return [self.number(density**2/(2*(mpf(1)/5+s*mpf(2)**-14)**2)) for s in (1, -1)]

    def case(self, name, mapping, first, last, exponents, centers, kinetic=False, switch=True,
             halved=()):
        """One basis against the panels. `halved` names arrays that must need half the step."""
        reference = Reference(self.text.split(), self.p, mapping, first, last)
        places = [self.number(c) for c in centers]
        zeta = [sorted([self.number(v) for v in exponents] +
                       (self.widths(reference, c) if switch else [])) for c in places]
        commands = [self.basis(mapping, first, last), *(['power', m] for m in range(3)),
                    ['kinetic'], *(self.factors(z, [c]) for z, c in zip(zeta, places))]
        basis, *powers, energy = (found := self.results(commands))[:5]
        rows = found[5:]
        n = last-first+1
        check((basis.n, basis.first) == (n, first), f'{name}: sites')
        for (x, radius), near, density in zip(basis.sites, reference.sites, reference.densities):
            check(abs(x-near) <= radius and radius < self.ceiling*(abs(x)+1/density),
                  f'{name}: position')
        value, doubt = reference.weights()
        basis.counted('w', basis.record)
        self.compare('w', basis.weights, basis.record, value, doubt,
                     1/mp.sqrt(min(reference.densities)))
        # Area of G_0 from the amplitudes: each primitive integrates to sqrt(2 pi) sigma.
        g = reference.g
        area = mpf((sum(g.taps)*g.height, -2*g.bits))*mp.sqrt(2*mp.pi)*g.rho/g.stride
        ratio = min(w*mp.sqrt(k)/area for w, k in zip(value, reference.densities))
        within('weight ratio', basis.ratio-ratio, 2*self.ceiling*(1+abs(ratio)))
        ones = [mpf(i == j) for j in range(n) for i in range(j+1)]
        within('raw overlap minus identity', max(abs(a-b) for a, b in zip(
            triangle(powers[0][0][1]), ones)), self.ceiling)
        for m, ((quadrature, matrix),) in enumerate(powers):
            basis.counted(f'Q{m}', quadrature)
            value, doubt = reference.power(m)
            self.compare(f'Q{m}', triangle(matrix), quadrature, value, doubt,
                         max(reference.far, mapping.spacing)**m)
        halving = {'w': basis.record['halved'], 'T': energy[0][0]['halved'], 'I': 0}
        if kinetic:
            value, doubt = reference.kinetic()
            self.compare('T', triangle(energy[0][1]), energy[0][0], value, doubt,
                         max(reference.densities)**2)
            if kinetic == 'both':
                other, more = reference.second_form()
                size = max(map(abs, value))
                within('T, direct against GIN-EQ-102', max(
                    abs(a-b) for a, b in zip(value, other)), doubt+more+self.ceiling/64*size)
        basis.counted('T', energy[0][0])
        for center, some, row in zip(places, zeta, rows, strict=True):
            for exponent, (quadrature, matrix) in zip(some, row, strict=True):
                sigma = reference.map.density(center, reference.k)/mp.sqrt(2*exponent)
                sharp = sigma < mpf(1)/5
                check((quadrature['window'] > 0) == sharp and (quadrature['halo'] > 0) != sharp,
                      f'{name}: rule at sigma = {mp.nstr(sigma, 8)}')
                basis.counted('I', quadrature)
                value, doubt = reference.factor(exponent, center)
                self.compare('I, rule V' if sharp else 'I, rule U', triangle(matrix), quadrature,
                             value, doubt, reference.natural(exponent, center))
                halving['I'] |= quadrature['halved']
        halving = {k for k, v in halving.items() if v}
        check(halving >= set(halved), f'{name}: halved {halving}')
        print(f'  {name}: {n} sites, halo {basis.halo}, checker {reference.halo}, '
              f'half the step for {sorted(halving) or "none"}', flush=True)

    # Cases of the verification plan. The numbers of the maps are its table.
    def one(self):
        # A center at half a step of the nodes, and one at a quarter of a site.
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        middle = mapping.locate(mpf(1)/24), mapping.locate(mpf(1)/4), mapping.locate(mpf(1)/2)
        self.case('one center', mapping, -4, 4, ['1e-6', '1e-3', '1', '40', '1e4', '1e10'],
                  ['0', *middle, '3', '-500'], kinetic=True,
                  halved=('I',) if self.p == 53 else ())

    def small(self):
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        self.case('one center', mapping, -1, 3, ['1e-3', '40', '1e10'], [mapping.locate(mpf(1)/4)])

    def tiny(self):
        """The default test of the wide types: one factor by each rule."""
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        self.case('one center', mapping, 0, 1, ['1e-3', '1e10'], [mapping.locate(mpf(1)/4)],
                  switch=False)

    def energy(self):
        """T alone, for two centers off the sites."""
        mapping = Map(self.p, ['0', '0.7'], ['0.07', '0.28'], '0.35', '10')
        reference = Reference(self.text.split(), self.p, mapping, -1, 2)
        row = self.results([self.basis(mapping, -1, 2), ['kinetic']])[1]
        value, doubt = reference.kinetic()
        self.compare('T', triangle(row[0][1]), row[0][0], value, doubt,
                     max(reference.densities)**2)

    def pair(self):
        self.case('two unequal centers',
                  Map(self.p, ['-1.5', '1.515'], ['0.09333333333333333', '0.28'], '0.2712', '10',
                      site='-1.5'), 0, 14, ['1e-3', '1', '1e3', '1e6'], ['-1.5', '1.515', '0'],
                  kinetic=True)

    def shifted(self):
        # The positions alone cost 2^-43 bohr here: only wide factors reach the goal.
        self.case('shifted pair', Map(self.p, ['1000', '1001.4'], ['0.28', '0.28'], '0.28', '10',
                                      site='1000'), -3, 5, ['1e-6', '1e-3'], ['1001'],
                  kinetic=True)

    def three(self):
        self.case('three centers', Map(self.p, ['-2', '0.3', '5'], ['0.07', '0.28', '0.14'],
                                       '0.28', '10', '0.375'), -12, -4,
                  ['1e-3', '10', '1e5'], ['-2', '0.3'], kinetic=True)

    def uniform(self):
        self.case('no center', Map(self.p, [], [], '1', '0.5'), -4, 4,
                  ['1e-3', '1', '1e3'], ['0', '0.125', '7'], kinetic=True)

    def steep(self):
        # Outside the trial maps: the weights differ much from their leading
        # value. Close to the switch the second one is refused, since the tail of
        # the factor reaches the peak of the density.
        self.case('strength 0.7', Map(self.p, ['0'], ['0.7'], '0.7', '10'), -4, 4,
                  ['1'], ['0.1'], kinetic=True)
        self.case('strength 1.5', Map(self.p, ['0'], ['0.07'], '1.5', '10'), -4, 4,
                  ['5', '1e3'], ['3'], switch=False)

    def others(self):
        # The remaining maps of the plan.
        self.case('two equal centers', Map(self.p, ['-0.7', '0.7'], ['0.28', '0.28'], '0.2742',
                                           '10', site='-0.7'), -4, 9, ['1e-3', '10', '1e5'],
                  ['-0.7', '0'], kinetic=True)
        self.case('close pair', Map(self.p, ['0', '0.001'], ['0.07', '0.07'], '0.28', '10'),
                  -5, 5, ['1e-3', '10', '1e5'], ['0', '0.001'], kinetic=True)
        self.case('distant pair', Map(self.p, ['-20', '0'], ['0.07', '0.28'], '0.28', '10',
                                      site='-20'), 10, 24, ['1e-3', '10', '1e5'], ['-20', '0'],
                  kinetic=True)

    def repeat(self):
        """The checker against itself: shifted panels and 64 more bits."""
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        words, results = self.text.split(), []
        for extra, shift in ((0, 0), (64, 0), (0, mpf(1)/5)):
            r = Reference(words, self.p, mapping, -1, 1, extra, shift)
            results.append([r.weights(), r.power(2), r.kinetic(), r.factor(mpf(1)/100, mpf(0)),
                            r.factor(mpf(10)**5, mpf(1)/200)])
        for other in results[1:]:
            for (a, doubt), (b, more) in zip(results[0], other):
                error = max(abs(x-y) for x, y in zip(a, b))
                size = max(map(abs, a))
                within('repeated panels', error, self.ceiling/64*size)
                check(error <= doubt+more+mpf(2)**-self.ceiling_bits*size, 'checker uncertainty')

    def second(self):
        reference = Reference(self.text.split(), self.p,
                              Map(self.p, ['0', '0.7'], ['0.07', '0.28'], '0.35', '10'), -1, 2)
        value, doubt = reference.kinetic()
        other, more = reference.second_form()
        within('T, direct against GIN-EQ-102', max(abs(a-b) for a, b in zip(value, other)),
               self.ceiling/8*max(map(abs, value)))
        check(doubt+more <= self.ceiling/4*max(map(abs, value)), 'unresolved second form')

    def terms(self):
        """Every term of the sum for nuclear charge 4, at the nucleus and off it."""
        exponents, _ = self.sum('55', '4e4')
        if self.p == 53:
            check(len(exponents) == 94, 'number of terms')
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        reference = Reference(self.text.split(), self.p, mapping, -2, 2)
        # Every second term at the nucleus, the others at the second place.
        for start, center in enumerate((mpf(0), self.number(mapping.locate(mpf(1)/3)))):
            some = exponents[start::2]
            check(len(some) == (len(exponents)+1-start)//2, 'terms at one place')
            basis, rows = self.results([self.basis(mapping, -2, 2), self.factors(some, [center])])
            for exponent, (quadrature, matrix) in zip(some, rows, strict=True):
                basis.counted('I, terms of the sum', quadrature)
                value, doubt = reference.factor(exponent, center)
                self.compare('I, terms of the sum', triangle(matrix), quadrature, value, doubt,
                             reference.natural(exponent, center))

    # Contracts: decisions, refusals, tails and invariants. No panels.
    # The probe assembles its line once for all of these.
    def queue(self, commands, verify):
        self.waiting.append(([['reset'], *commands], verify))

    def flush(self):
        rows = iter(self.run([c for commands, _ in self.waiting for c in commands]))
        for commands, verify in self.waiting:
            verify([next(rows) for _ in commands][1:])
        self.waiting.clear()

    def accepts(self, commands):
        def verify(rows):
            for command, row in zip(commands, rows, strict=True):
                check(row[0] == command[0], ' '.join(row[:40]))
        self.queue(commands, verify)

    def refuses(self, commands, kind, message):
        def verify(rows):
            *before, last = rows
            for row in before:
                check(row[0] != 'error', 'before a refusal: '+' '.join(row))
            text = ' '.join(last[:40])
            check(text.startswith(f'error {kind} {message}'),
                  f'not refused: {message}: {text[:200]}')
        self.queue(commands, verify)

    def refusals(self):
        bad, no, failed = 'invalid_input', 'unsupported', 'numerical_failure'
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        good = self.basis(mapping, -1, 1)
        base = self.results([good])[0]
        one = encode(mpf(1))

        def changed(kind, value):
            return ['change', kind, encode(mpf(value))]

        def bits(value, sites=0, nodes=0):
            return ['basis', *mapping.words(), -1, 1, value, sites, nodes]
        unit = 'A mapped basis needs a line of unit spacing'
        self.refuses([changed('spacing', 2), good], bad, unit)
        self.refuses([changed('spacing-error', mpf(2)**-60), good], bad, unit)
        self.accepts([changed('spacing', 1), changed('spacing-error', 0), good])
        self.refuses([self.basis(mapping, 1, 0)], bad, 'No site in the range')
        self.accepts([self.basis(mapping, 1, 1)])
        for first, last in ((-2, 1), (-1, 2)):
            self.refuses([changed('sites', 1), self.basis(mapping, first, last)], no,
                         'Site outside the certificate')
        self.accepts([changed('sites', 1), good])
        for case in ((0,), (self.goal, -1), (self.goal, 0, -1)):
            self.refuses([bits(*case)], bad, 'Invalid accuracy')
        for case in ((self.p,), (self.goal, 4097), (self.goal, 0, 4097)):
            self.refuses([bits(*case)], no, 'Accuracy beyond the type')
        # One bit fewer is admitted, but only binary32 reaches it.
        self.refuses([bits(self.p-1)], failed, 'Goal missed for weights')
        self.accepts([bits(1)])
        need = base.n-1+base.halo+4
        self.refuses([changed('extent', need-1), good], no, 'Halo outside the certificate')
        self.accepts([changed('extent', need), good])
        # The largest admitted enlargement does not fit into the domain.
        self.refuses([bits(self.goal, 4096)], no, 'Halo outside the certificate')
        overlap = 'Raw overlap is not the identity'
        for sign in (1, -1):
            self.refuses([changed('factor', 1+sign*self.ceiling), good], failed, overlap)
            self.accepts([changed('factor', 1+sign*self.ceiling/4), good])
        for m in (-1, 3):
            self.refuses([good, ['power', m]], no, 'Position power beyond two')
        for lists in ((['0'], ['1', one]), (['1', one], ['0'])):
            self.refuses([good, ['factors', *lists[0], *lists[1]]], bad,
                         'No exponent or no center')
        for v in ('0p0', '-1p0', 'inf', 'nan', '-1p-3'):
            self.refuses([good, ['factors', 2, one, v, 1, one]], bad, 'Invalid exponent')
        for v in ('inf', 'nan'):
            self.refuses([good, ['factors', 1, one, 2, one, v]], bad, 'Invalid center')
        self.accepts([good, ['factors', 1, one, 2, one, '-1p0']])
        # A sharp factor that needs the functions beyond the certified domain.
        far = self.number(mapping.locate(need+1))
        sharp = [self.factors([self.number('1e6')], [far])]
        self.refuses([changed('extent', need), good, *sharp], no, '')
        self.accepts([good, *sharp])
        self.flush()
        self.ranges()
        print('  refusals: both sides of each')

    def ranges(self):
        """Refusals that depend on the type: its range and its precision."""
        failed = 'numerical_failure'
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        if self.p == 24:  # prepared in binary64, it reaches the largest goal
            self.accepts([self.basis(mapping, -1, 1, self.p-1)])
        # The range of the type: spacings 2^a of a uniform map. T is of size
        # 4^-a and must stay above the smallest normal number after the goal.
        low, top = NORMAL[self.p], TOP[self.p]
        def spaced(a):
            return self.basis(Map(self.p, [], [], '1', mpf(2)**a), -1, 1)
        limit = (-low-self.goal)//2
        self.refuses([spaced(limit+4), ['kinetic']], failed,
                     'Scale of an integral too small for the goal')
        self.accepts([spaced(limit-4), ['kinetic']])
        self.refuses([spaced(top//2+2), ['power', 2]], failed,
                     'A finite binary64 value exceeds the range of binary32'
                     if self.p == 24 else 'Integral outside the range')
        self.accepts([spaced(top//2-8), ['power', 2]])
        if self.p == 53:
            # x^2 is finite at every node and overflows one site farther, where only
            # the estimate of the omitted nodes looks: the halo must not change.
            base = self.results([self.basis(mapping, -1, 1)])[0]
            wide = self.number(mpf(2)**(top//2)/(base.halo+mpf(3)/2))
            basis, _ = self.results([self.basis(Map(self.p, [], [], '1', wide), -1, 1), ['power', 2]])
            check(basis.halo <= base.halo, 'halo next to the end of the range')
        self.flush()

    def lost(self):
        """Positions that are known worse than the functions vary, and peaks between nodes."""
        failed = 'numerical_failure'

        def moved(shift, exponent, bits=None):
            place = mpf(2)**shift if shift else mpf(0)
            return [self.basis(Map(self.p, [], [], '1', '1', place), 0, 0, bits),
                    self.factors([mpf(exponent)], [place])]
        # The offset and the center move together: every value is that of the origin.
        for exponent, rule in ((2, 'U'), (50, 'V')):
            _, near = self.collect(moved(0, exponent))
            _, far = self.collect(moved(10, exponent, 20))
            check((near[1][1]['window'] > 0) == (rule == 'V'), 'rule of the moved factor')
            self.same(f'moved factor, rule {rule}', near[1:], far[1:])

            def verify(rows, rule=rule, near=near):
                check(rows[0][0] == 'basis', 'basis far away')
                text = ' '.join(rows[1])
                if rows[1][0] == 'error':
                    check(text.startswith(f'error {failed} Goal missed for Gaussian factor') or
                          text.startswith(f'error {failed} Position too uncertain'),
                          f'refusal far away, rule {rule}: {text[:200]}')
                else:
                    (q, matrix), = arrays(rows[1][1:])
                    self.same(f'lost position, rule {rule}', near[1:], [(triangle(matrix), q)])
            self.queue(moved(60, exponent), verify)
        # With centers the density itself becomes uncertain.
        centers = [mpf(2)**44, mpf(2)**44+1]
        self.refuses([self.basis(Map(self.p, centers, ['0.01', '0.01'], '0.28', '1', site=centers[0]),
                                 0, 0, 1)], failed, 'Position too uncertain for the density')
        # A peak of the width 1e-10 bohr between two nodes, which all checks of the sums miss.
        self.refuses([self.basis(Map(self.p, ['0'], ['1e-10'], '1e6', '1', '0.03125'), 0, 0, 12)],
                     failed, 'Density varies too fast for the first step')
        # Rule V at 1 bohr from a nucleus that lies between two of its nodes.
        for strength, bits in (('1', 24), ('0.7', 32)):
            mapping = Map(self.p, ['0'], ['1e-5'], strength, '10')
            sharp = self.number((mapping.density(mpf(1), 40)/mpf('0.155'))**2/2)
            ask = [self.basis(mapping, 0, 0, bits), self.factors([sharp], [mpf(1)])]
            if strength == '1':
                self.refuses(ask, failed, 'Goal missed for Gaussian factor')
            else:
                self.accepts(ask)
        self.flush()
        print('  lost positions and hidden peaks: refused')

    def malformed(self):
        """Numbers that the probe uses before the library sees them end it cleanly."""
        words = self.text.split()
        place = len(words)-2*Function(words, 20).half-2
        check(int(words[place]) < 0, 'first amplitude')
        lowest = ' '.join(words[:place]+[str(-2**63)]+words[place+1:])
        good = self.basis(Map(self.p, [], [], '1', '1'), 0, 0, 12)
        for commands, line in (([], lowest), ([good, ['power', 2**32]], None)):
            done = self.execute(commands, line)
            check(done.returncode == 1 and done.stderr.strip() == 'Probe number out of range',
                  f'malformed input: {done.returncode}, {done.stderr[:200]}')


    def misses(self):
        """Half the step suffices, does not suffice, and is not enough by the positions."""
        narrow = Map(self.p, ['0'], ['0.07'], '5', '10')
        factor = self.factors([self.number('0.3')], [mpf(3)])
        self.refuses([self.basis(narrow, -4, 4), factor], 'numerical_failure',
                     'Goal missed for Gaussian factor')
        if self.p == 53:
            # Positions near 1000 are known to about 2^-43 bohr.
            shifted = Map(self.p, ['1000', '1001.4'], ['0.28', '0.28'], '0.28', '10', site='1000')
            factor = self.factors([self.number('1e3')], [self.number('1000')])
            self.refuses([self.basis(shifted, -1, 1), factor], 'numerical_failure',
                         'Goal missed for Gaussian factor')
            row, = self.results([self.basis(shifted, -1, 1, 32), factor])[1]
            check(row[0]['position'] > mpf(2)**-44, 'position error of the shifted pair')
        self.flush()

    def decisions(self):
        """The acceptance alone, with given sums: both sides of every condition."""
        work = max(self.p, 53)

        def number(v):
            return encode(rounded(mpf(v), work))

        dust = mpf(2)**-20  # keeps the rounding above the smallest numbers of MPFR

        def attempt(verify, sums, goal, level=0, sampled=1, sizes=(dust, 0, 0), natural=1,
                    omitted=0, enlarged=0, smallest=mpf(2)**-100, unit=0, other=0):
            def received(rows):
                (name, accepted, value, *rest), = rows
                check(name == 'attempt', ' '.join(rows[0][:20]))
                verify(int(accepted), decode(value), record(rest))
            command = ['attempt', level, sampled, 4, *map(number, sums), 3, *map(number, sizes), 7,
                       *map(number, (natural, goal, omitted, enlarged, smallest, unit, other))]
            if verify:
                self.queue([command], received)
            return command

        def expect(accepted, value, stepping, *args, rest=0, **kwargs):
            def verify(got, result, q):
                tiny = mpf(2)**(8-work)
                check(got == accepted, f'decision of {args} {kwargs}')
                check(abs(result-value) <= tiny*abs(value), 'value of the rule')
                parts = max(q['alternation']**2, q['refinement'])
                check(abs(parts-stepping) <= tiny, f'step estimate of {args}')
                check(abs(q['total']-stepping-rest) <= tiny, f'total of {args} {kwargs}')
            attempt(verify, *args, **kwargs)
        small, half = mpf(1)/50, mpf(1)/2
        # Even and odd sums with twice the weight: D is half their distance.
        expect(1, 1, small**2, (1+small, 1-small, 1, 1), mpf(2)**-8)
        expect(0, 1, small**2, (1+small, 1-small, 1, 1), mpf(2)**-12)
        for d, good in ((mpf(31)/1000, 1), (mpf(32)/1000, 0)):  # D^2 at 1/1000
            expect(good, 1, d*d, (1+d, 1-d, 1, 1), half)
        # Equal sums that are wrong: only the midpoints show it, if they are used.
        for middle, sampled, good in ((mpf(3)/2, 1, 0), (mpf(3)/2, 0, 1), (1+mpf(2)**-10, 1, 1)):
            expect(good, 1, sampled*(middle-1)/2, (1, 1, middle, 1), mpf(2)**-8, sampled=sampled)
        for other, good in ((mpf(1)/100, 0), (mpf(1)/500, 1)):  # the other rule
            expect(good, 1, other, (1, 1, 1, 1), mpf(2)**-8, other=other)
        # Half the step: the average and the midpoints are the new sums.
        expect(1, 1+small/2, (small/2/(1+small/2))**2, (1+small, 1-small, 1+small, 1+small/2),
               mpf(2)**-8, level=1)
        expect(0, 1, mpf(1)/4, (1, 1, 1, mpf(3)/2), mpf(2)**-8, level=1)
        for tail in ('omitted', 'enlarged'):
            for part, good in ((mpf(1)/8, 1), (mpf(9)/64, 0)):
                expect(good, 1, 0, (1, 1, 1, 1), mpf(2)**-8, rest=part/256, **{tail: part/256})
        for place in (1, 2):  # errors of the functions and of the other factor
            for part, good in ((mpf(15)/16, 1), (mpf(17)/16, 0)):
                sizes = [dust, 0, 0]
                sizes[place] = part/256
                expect(good, 1, 0, (1, 1, 1, 1), mpf(2)**-8, sizes=sizes, rest=part/256)
        for part, good in ((mpf(15)/16, 1), (mpf(17)/16, 0)):  # the output type
            expect(good, 1, 0, (1, 1, 1, 1), mpf(2)**-8, unit=part/256, rest=part/256)
        # Rounding: absolute terms times two nodes and eight more operations.
        size = mpf(2)**(work-12)
        expect(1, 1, 0, (1, 1, 1, 1), mpf(2)**-8, sizes=(size, 0, 0), rest=mpf(10)/4096)
        expect(0, 1, 0, (1, 1, 1, 1), mpf(2)**-8, sizes=(2*size, 0, 0), rest=mpf(20)/4096)
        # The scale has a floor, and a smallest size.
        def floor(got, _, q):
            check(got and q['scale'] == mpf(2)**-8 and q['largest'] == mpf(2)**-20, 'scale floor')
        attempt(floor, (mpf(2)**-20,)*4, mpf(2)**-8)
        attempt(lambda got, *_: check(got, 'smallest scale'), (1, 1, 1, 1), mpf(2)**-8,
                smallest=mpf(2)**-8)
        self.refuses([attempt(None, (1, 1, 1, 1), mpf(2)**-8, smallest=mpf(2)**-7)],
                     'numerical_failure', 'Scale of an integral too small for the goal')
        self.flush()
        print('  decisions: both sides of each')

    def collect(self, commands, reflect=False):
        """All arrays of one basis with weights, as (values, scale, record)."""
        basis, *rows = self.results(commands)
        found = [(basis.weights[::-1] if reflect else basis.weights, basis.record)]
        for row in rows:
            for q, matrix in row:
                if reflect:
                    matrix = [r[::-1] for r in matrix[::-1]]
                found.append((triangle(matrix), q))
        return basis, found

    def same(self, label, a, b, factors=None, part=None):
        """Two results of the same integrals agree within the sum of their estimates."""
        for k, ((x, q), (y, r)) in enumerate(zip(a, b, strict=True)):
            f = factors[k] if factors else 1
            error = max(abs(s*f-t) for s, t in zip(x, y, strict=True))
            pick = part or (lambda v: v['total'])
            within(label, error, pick(q)*q['scale']*abs(f)+pick(r)*r['scale'])

    def requests(self, mapping, first, last, centers, exponents, **more):
        return [self.basis(mapping, first, last, **more), ['power', 0], ['power', 1], ['power', 2],
                ['kinetic'], self.factors([self.number(v) for v in exponents], centers)]

    def tails(self):
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        centers = [mpf(0), self.number(mapping.locate(mpf(5)/2)), mpf(30)]
        exponents = ['1e-6', '1e-3', '10', '1e4', '1e10']
        base, first = self.collect(self.requests(mapping, -2, 2, centers, exponents))

        def cut(q):  # what may change: the omitted nodes and the rounding of the sums
            return max(q['omitted'], q['enlargement'])+q['rounding']
        for more in (4, 12):
            basis, second = self.collect(self.requests(mapping, -2, 2, centers, exponents,
                                                       sites=more))
            check(basis.halo == base.halo+more, 'enlarged halo')
            self.same(f'halo, {more} sites more', first, second, part=cut)
            _, second = self.collect(self.requests(mapping, -2, 2, centers, exponents, nodes=more))
            for (_, q), (_, r) in zip(first, second):
                check(r['window'] == (q['window']+more if q['window'] else 0), 'enlarged window')
            self.same(f'window, {more} nodes more', first, second, part=cut)

    def invariants(self):
        cores, strength, exponents = ['0.07', '0.28'], '0.28', ['1e-3', '1', '1e3', '1e6']
        # Exact in every type, so that a moved map is the same map.
        x, places = [mpf(-1), mpf(1)/2], [mpf(-1), mpf(1)/4]
        request = Map(self.p, x, cores, strength, '8', '0.25')
        n, commands = (-6, 3), self.requests(request, -6, 3, places, exponents)
        _, base = self.collect(commands)
        move = mpf(4)
        moved = Map(self.p, [v+move for v in x], cores, strength, '8', mpf(1)/4+move/8)
        _, other = self.collect(self.requests(moved, *n, [v+move for v in places], exponents))
        # Q^(1) and Q^(2) of the moved basis from those of the first.
        q0, q1, q2 = (base[k][0] for k in (1, 2, 3))
        for k, values in ((2, [b+move*a for a, b in zip(q0, q1)]),
                          (3, [c+2*move*b+move**2*a for a, b, c in zip(q0, q1, q2)])):
            error = max(abs(a-b) for a, b in zip(values, other[k][0]))
            within('translation', error, 4*self.ceiling*other[k][1]['scale'])
        keep = [k for k in range(len(base)) if k not in (2, 3)]
        self.same('translation', [base[k] for k in keep], [other[k] for k in keep])
        mirror = Map(self.p, [-v for v in x], cores, strength, '8', '-0.25')
        _, other = self.collect(self.requests(mirror, -3, 6, [-v for v in places], exponents),
                                reflect=True)
        self.same('reflection', base, other, [1, 1, -1]+[1]*(len(base)-3))
        # All lengths four times larger, all numbers exactly.
        longer = Map(self.p, [4*v for v in x], [4*v for v in request.cores], strength, '32', '0.25')
        scaled = self.requests(longer, *n, [4*v for v in places], exponents)
        scaled[-1] = self.factors([self.number(v)/16 for v in exponents], [4*v for v in places])
        _, other = self.collect(scaled)
        self.same('scaling', base, other, [2, 1, 4, 16, mpf(1)/16]+[1]*(len(base)-5))
        # A part of the sites gives a part of every array.
        basis, other = self.collect(self.requests(request, -4, 1, places, exponents))
        size, inner = n[1]-n[0]+1, range(2, 8)
        pieces = [([base[0][0][j] for j in inner], base[0][1])]
        for values, q in base[1:]:
            pieces.append(([values[j*(j+1)//2+i] for j in inner for i in range(2, j+1)], q))
        self.same('subset of sites', pieces, other)
        for (values, q), label in zip(base, ['w', 'S', 'Q1', 'Q2', 'T']+['I']*(len(base)-5)):
            if label in ('w', 'Q1'):
                continue
            matrix = mp.matrix(size, size)
            for j in range(size):
                for i in range(j+1):
                    matrix[i, j] = matrix[j, i] = values[j*(j+1)//2+i]
            least = min(mp.eigsy(matrix, eigvals_only=True))
            within('negative eigenvalue', min(least, 0), size*q['total']*q['scale'])
        # Weights keep their sign: the negated line has the negative weights.
        first, second = (self.results([*change, commands[0]])[-1] for change in
                         ([], [['change', 'factor', encode(mpf(-1))]]))
        check(first.weights == [-w for w in second.weights] and min(first.weights) > 0 and
              first.ratio == second.ratio, 'sign of the weights')

    def first_steps(self):
        """Nodes per site of rule U and the step of rule V: the table of the design."""
        if self.goal <= 48:
            return (8, mpf(1)/2) if self.goal <= 16 else (12, mpf(35)/100)
        g = Function(self.text.split(), self.p)
        s = mpf(g.rho)/g.stride
        # GIN-EQ-104 for sigma = 4/25 and 1/4, the ends where both rules are compared.
        need = (self.goal+4)*mp.log(2)
        steps = next(n for n in range(2, 1000, 2)
                     if (mp.pi*n)**2/(1/s**2+mpf(625)/32) >= need)
        return steps, mp.pi/mp.sqrt(need*(1+1/(8*s**2)))

    def records(self):
        """What the records must contain, and the order of the matrices."""
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        steps, sharp = self.first_steps()
        basis = self.results([self.basis(mapping, 0, 0)])[0]
        check(basis.steps == steps and abs(basis.sharp/sharp-1) < mpf(2)**(6-max(self.p, 53)),
              'first steps')
        basis.counted('weights', basis.record)
        # With coarse steps their refinement is far above rounding.
        centers = [self.number(mapping.locate(mpf(1)/4)), mpf(0)]
        widths = [mpf(v)/100 for v in (300, 40, 26, 24, 21, 19, 17, 15, 10, 2)]
        exponents = [self.number((mapping.density(centers[0], 40)/w)**2/2) for w in widths]
        rules = self.basis(mapping, -1, 1, 12)
        basis, both, one, two = self.results(
            [rules, self.factors(exponents, centers), *(self.factors(exponents, [c]) for c in centers)])
        check(basis.steps == 8 and basis.sharp == 0.5, 'coarse steps')
        check(both == one+two, 'order of the matrices')
        for q, _ in both:
            basis.counted('coarse steps', q)
        for w, (q, _) in zip(widths, one):
            sampled = w in (widths[0], widths[-1]) or mpf(4)/25 <= w <= mpf(1)/4
            check((q['refinement'] > 0) == sampled, f'refinement at sigma = {mp.nstr(w, 3)}')
            check((q['enlargement'] > 0) == (sampled and w < 0.2) and
                  q['enlargement'] <= q['omitted'], f'enlargement at sigma = {mp.nstr(w, 3)}')
        q = basis.record
        check(0 < q['enlargement'] <= q['omitted'], 'enlargement of the weights')
        # Only the ends and the neighbors of the switch, away from the comparison of the rules.
        wide = [mpf(v)/100 for v in (300, 60, 30, 14, 8, 2)]
        row, = self.results([rules, self.factors(
            [self.number((mapping.density(centers[0], 40)/w)**2/2) for w in wide], centers[:1])])[1:]
        check([q['refinement'] > 0 for q, _ in row] == [True, False, True, True, False, True],
              'refinement next to the switch')
        # One factor of a list misses with the first step: all of its center are halved, and
        # none of the other center. Alone, the first one keeps the step.
        single = Map(self.p, ['0'], ['0.07'], '1', '10')
        places, widths = [mpf(1)/2, mpf(0)], [mpf(v)/100 for v in (300, 21, 14, 5)]
        exponents = [self.number((single.density(places[0], 40)/w)**2/2) for w in widths]
        basis, mixed, alone = self.results(
            [self.basis(single, -1, 1, 12), self.factors(exponents, places),
             self.factors(exponents[:1], places)])
        check([q['halved'] for q, _ in mixed] == [1]*4+[0]*4 and
              [q['halved'] for q, _ in alone] == [0, 0], 'half the step for one center')
        check([q['window'] > 0 for q, _ in mixed[:4]] == [False, False, True, True],
              'rules of the halved factors')
        for q, _ in mixed+alone:
            basis.counted('one miss', q)
        # A map that needs half the step of rule U.
        crowded = Map(self.p, ['0'], ['0.07'], '4', '10')
        basis, (energy,) = self.results([self.basis(crowded, -1, 1, 12), ['kinetic']])
        check(energy[0]['halved'], 'half the step in the record')
        basis.counted('T', energy[0])

    def charges(self):
        """The estimates of the omitted nodes and of the positions, in several maps."""
        # The bound over the whole line, for sites far from both nuclei, where nothing else
        # depends on it. A term has two roundings, and each sum has one.
        pair = Map(self.p, ['0', '1.4'], ['0.03', '0.7'], '0.28', '10')
        first = int(mp.ceil(pair.u(mpf(60))))
        basis, = self.results([self.basis(pair, first, first+1)])
        bound = 1/pair.spacing+sum(1/(pair.strength*c) for c in pair.cores)
        within('bound of the density', basis.bound-bound, 5*mpf(2)**-max(self.p, 53)*bound)
        # Large densities over the whole halo, two different ones, and large distances of the sites.
        for other in (Map(self.p, ['0'], ['0.07'], '0.28', '10'),
                      Map(self.p, ['0'], ['0.001'], '0.1', '10'),
                      pair,
                      Map(self.p, [], [], None, 2**20)):
            self.omitted(other)
        # The same basis 1000 bohr away. The absolute terms of u grow from less than ten to
        # more than 200, and with them the radius of every node: a fourfold charge is safe.
        found = []
        for place in (mpf(0), mpf(1000)):
            pair = Map(self.p, [place, place+self.number('1.4')], ['0.28', '0.28'], '0.28', '10',
                       site=place)
            found.append(self.collect(self.requests(pair, -1, 3, [place], ['1', '1e2', '1e5'],
                                                    bits=32))[1])
        for name, (_, near), (_, far) in zip(('w', 'S', 'Q1', 'Q2', 'T', 'I', 'I', 'I, rule V'),
                                             *found, strict=True):
            part = 'amplitude' if name in ('T', 'I, rule V') else 'position'
            check(far[part]*far['scale'] > 4*near[part]*near['scale'] or name == 'S',
                  f'charge of the positions, {name}')
        # d(x^2) = 2|x|dx, and all these positions exceed 990 bohr.
        first, second = (found[1][k][1]['position']*found[1][k][1]['scale'] for k in (2, 3))
        check(second > 2*990*first, 'charge of the positions, square')

    def omitted(self, mapping):
        """The estimates of the omitted nodes against the terms at these nodes themselves."""
        exponent = self.number((50*mapping.density(mpf(0), 40))**2/2)  # sigma = 1/50
        basis, *powers, energy, sharp = self.results(
            [self.basis(mapping, -1, 1, 12), *(['power', m] for m in range(3)), ['kinetic'],
             self.factors([exponent], [mpf(0)])])
        g, h = Function(self.text.split(), 240), mpf(2)**-40
        found = [mpf(0)]*5
        for side in (-1, 1):
            for k in range(1, 4*basis.steps+1):
                u = side*(1+basis.halo+mpf(k)/basis.steps)
                x = mapping.locate(u)
                density, near, far = (mapping.density(x+m*mapping.step(x, 40), 40)
                                      for m in (0, -1, 1))
                change = (far-near)/(2*mapping.step(x, 40))
                low, value, high = (mp.ldexp(g.values(u+m*h, side, side)[0], -g.bits)
                                    for m in (-1, 0, 1))
                slope = density*(high-low)/(2*h)+change/(2*density)*value
                for i, term in enumerate((abs(value)/mp.sqrt(density), value**2, abs(x)*value**2,
                                          x*x*value**2, slope**2/2)):
                    found[i] += term/basis.steps
        records = [basis.record, *(row[0][0] for row in powers), energy[0][0]]
        for name, term, q in zip(('w', 'S', 'Q1', 'Q2', 'T'), found, records, strict=True):
            check(0 < term <= q['omitted']*q['scale'], f'omitted nodes, {name}')
        q, step = sharp[0][0], basis.sharp
        term = mpf(0)
        for k in range(q['window']+1, q['window']+5):
            for v in (-k*step, k*step):
                x = v/mp.sqrt(exponent)
                value = mp.ldexp(g.values(mapping.u(x), 0, 0)[0], -g.bits)
                term += step/mp.sqrt(exponent)*mapping.density(x, 40)*value**2*mp.exp(-v*v)
        check(0 < term <= q['omitted']*q['scale'], 'omitted nodes, rule V')

    def amplitudes(self):
        """A stored amplitude moved by its declared radius stays within the estimate."""
        mapping = Map(self.p, ['0'], ['0.07'], '0.28', '10')
        size = mpf(2)**-(GOAL[self.p]+2)
        ask = self.requests(mapping, -1, 1, [mpf(0)], ['1e-3', '1e6'])
        _, base = self.collect(ask)
        for sign in (1, -1):
            basis, *rows = self.results([['change', 'storage', encode(size)],
                                         ['change', 'tap', encode(sign*size)], *ask])[2:]
            other = [(basis.weights, basis.record)] + \
                [(triangle(m), q) for row in rows for q, m in row]
            for (x, q), (y, r) in zip(base, other):
                error = max(abs(a-b) for a, b in zip(x, y))
                rest = (q['rounding']+r['rounding'])*r['scale']
                check(r['amplitude'] > q['amplitude'], 'declared amplitude error')
                within('moved amplitude', error, r['amplitude']*r['scale']+rest)

    def contracts(self):
        for part in (self.records, self.charges, self.lost, self.malformed, self.decisions, self.refusals, self.misses, self.tails, self.invariants,
                     self.amplitudes):
            part()

    # One-dimensional problems with exact solutions.
    def problem(self, name, strength, margin=1, length=1, core=1, center=0):
        """The smallest eigenvalues, and the form bound GCM-EQ-107 of the ground state."""
        c, ell, box = {'oscillator': ('2', 3, 9), 'soft': ('1.4', 10, 25),
                       'delta': (strength, 10, 20)}[name]
        mapping = Map(self.p, ['0'], [mpf(c)*core], strength, mpf(ell)*length, center)
        ends = mpf(box)*mpf(margin)
        first, last = int(mp.ceil(mapping.u(-ends))), int(mp.floor(mapping.u(ends)))
        n = last-first+1
        ask = [self.basis(mapping, first, last), ['kinetic']]
        potential, extra = None, mpf(0)
        if name == 'oscillator':
            ask.append(['power', 2])
        elif name == 'soft':
            exponents, weights = self.sum('30', '1e3')
            ask.append(self.factors(exponents, [mpf(0)]))
            extra = 3*self.tolerance  # both bounds of the sum, times the potential
        _, energy, *rows = self.results(ask)
        estimate = energy[0][0]['total']*energy[0][0]['scale']*n
        total = [list(r) for r in energy[0][1]]

        def add(factor, matrix):
            for j in range(n):
                for i in range(n):
                    total[j][i] += factor*matrix[j][i]
        if name == 'oscillator':
            add(mpf(1)/2, rows[0][0][1])
            estimate += rows[0][0][0]['total']*rows[0][0][0]['scale']*n/2
        elif name == 'soft':
            for z, w, (q, matrix) in zip(exponents, weights, rows[0], strict=True):
                add(-w*mp.exp(-2*z), matrix)
                estimate += w*mp.exp(-2*z)*q['total']*q['scale']*n
        else:
            function = Function(self.text.split(), 140)
            root = mp.sqrt(mapping.density(mpf(0), 28))
            at = [root*mp.ldexp(mpf(g), -140) for g in function.values(mapping.u(mpf(0)),
                                                                       first, last)]
            add(-1, [[a*b for b in at] for a in at])
        with mp.workprec(80):
            values = sorted(map(float, mp.eigsy(mp.matrix(total), eigvals_only=True)))
        self.last = mapping, first, last, total
        return values, float(estimate+extra)

    def analytic(self):
        exact = {'oscillator': (0.5, 1.5, 2.5), 'soft': (-0.5,), 'delta': (-0.5,)}
        # Errors stated in the verification plan for the strengths 0.5 and 0.35.
        wanted = {'oscillator': (7.1e-4, 1.1e-4), 'soft': (3.3e-5, 3.4e-6),
                  'delta': (0.031, 0.016)}
        for name, errors in wanted.items():
            for strength, error in zip(('0.5', '0.35'), errors):
                values, estimate = self.problem(name, strength)
                found = values[0]-exact[name][0]
                print(f'  {name}, strength {strength}: {found:.3e}, plan {error:.1e}, estimate '
                      f'{estimate:.1e}; excited '
                      f'{[f"{a-b:.2e}" for a, b in zip(values[1:], exact[name][1:])]}')
                check(error/2 <= found <= 2*error, f'{name}: error {found}')
                check(all(a-b >= -estimate for a, b in zip(values, exact[name])),
                      f'{name}: below the exact eigenvalue')

    def form_bound(self, name):
        """GCM-EQ-107 for the basis of the last problem, from the exact function."""
        mapping, first, last, total = self.last
        reference = Reference(self.text.split(), self.p, mapping, first, last)
        reference.ceiling = 24  # enough for an energy bound

        def wave(x):
            if name == 'oscillator':
                return mp.exp(-x*x/2)/mp.pi**mpf('0.25')
            if name == 'delta':
                return mp.exp(-abs(x))
            r = mp.sqrt(x*x+2)
            return (1+r)*mp.exp(-r)

        def form(points):
            b = [mpf(0)]*reference.n
            for x, w, density, g in points:
                value = w*mp.sqrt(density)*wave(x)
                for j, v in enumerate(g):
                    b[j] += value*v
            return [mp.ldexp(v, -reference.bits) for v in b]
        b, _ = reference.smooth.resolve(form)
        norm = sum(v*v for v in b)
        return float(sum(b[i]*b[j]*total[j][i] for j in range(len(b)) for i in range(len(b)))/norm)

    def sweep(self, name):
        exact = {'oscillator': 0.5, 'soft': -0.5, 'delta': -0.5}[name]
        print(f'  {name}: error, estimate of the integrals, bound GCM-EQ-107')

        def one(label, strength='0.35', **more):
            values, estimate = self.problem(name, strength, **more)
            bound = self.form_bound(name)-exact
            error = values[0]-exact
            print(f'    {label}: {error:.4e} {estimate:.1e} {bound:.4e}', flush=True)
            check(-estimate <= error <= bound+estimate, f'{name}, {label}: form bound')
            return error, estimate
        for strength in ('0.7', '0.5', '0.35', '0.25'):
            one(f'strength {strength}', strength)
        last = None
        for margin in ('0.4', '0.6', '0.8', '1'):  # nested spaces of one map
            error, estimate = one(f'margin times {margin}', margin=margin)
            check(last is None or error <= last[0]+estimate+last[1], f'{name}: order of margins')
            last = error, estimate
        for length in (3, 10, 30):
            one(f'outer spacing {length}', length=mpf(length)/(3 if name == 'oscillator' else 10))
        for core in ('0.7', '1', '1.5'):
            one(f'core size times {core}', core=mpf(core))
        for center in ('0', '0.25', '0.5'):
            one(f'site moved by {center}', center=center)


GROUPS = ('one', 'tiny', 'small', 'energy', 'pair', 'shifted', 'three', 'uniform', 'steep', 'others',
          'repeat', 'second', 'terms',
          'contracts', 'records', 'charges', 'lost', 'malformed', 'decisions', 'refusals', 'ranges',
          'misses', 'tails', 'invariants', 'amplitudes', 'analytic')
SWEEPS = ('oscillator', 'soft', 'delta')


def prepare(p, target, isolators, line_probe, banks):
    """Line data of unit width, one stage for each bank, by the public path of G0. Without
    its MPFR program the reference of the G0 checker supplies the complete set."""
    import isolate_gausslet
    import measure_gausslet
    records = isolate_gausslet.pinned(Path(isolators))
    line = measure_gausslet.Prepared(line_probe, banks, records, (1, 1), 2, max(p, 53))
    if not line_probe:
        # The amplitudes of the reference go down to 2^-300. As in the preparation by
        # MPFR, keep those that the precision needs, and state the error of the rest.
        half, rest = line.taps[len(line.taps)//2:], Fraction(0)
        while (rest := rest+2*len(half)**2*abs(half[-1])) < Fraction(1, 2**(max(p, 53)+40)):
            half.pop()
        half = [isolate_gausslet.nearest(v, max(p, 53)+64) for v in half]
        exact = line.line
        errors = exact.excess([measure_gausslet.scaled(v, line.bits) for v in half], exact.line,
                              exact.line_error, exact.support, exact.norm)
        line.taps = half[:0:-1]+half
        line.weighted = [isolate_gausslet.nearest(e*(1+Fraction(1, 2**20)), 64) for e in errors]
    budgets = [Fraction(1, 2)]*6  # the integrals charge the bounds themselves
    data = line.data(line_probe, max(p, 53), Fraction(1), budgets)[:-1]  # no changes
    Path(target).write_text(' '.join(
        measure_gausslet.encode(v) if isinstance(v, Fraction) else str(v) for v in data)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe', nargs='?')
    parser.add_argument('--precisions', type=int, nargs='+', required=True, choices=sorted(CEILING))
    parser.add_argument('--line', help='line data: run the one-body integrals with it')
    parser.add_argument('--groups', nargs='+', choices=GROUPS, default=[])
    parser.add_argument('--sweep', choices=SWEEPS)
    parser.add_argument('--prepare', metavar='FILE', help='write the line data')
    parser.add_argument('--banks', nargs='+', default=['W652'], help='of the prepared line')
    parser.add_argument('--isolators')
    parser.add_argument('--line-probe')
    args = parser.parse_args()
    for p in args.precisions:
        WORST.clear()
        mp.prec = max(p+90, 240)
        if args.prepare:
            prepare(p, args.prepare, args.isolators, args.line_probe, args.banks)
            continue
        if args.line:
            print(f'precision {p}: one-body integrals')
            integrals = Integrals(args.probe, p, args.line)
            for group in args.groups:
                getattr(integrals, group)()
            if args.sweep:
                integrals.sweep(args.sweep)
        else:
            check_moments()
            checker = Checker(args.probe, p)
            checker.counts()
            checker.integers()
            checker.refusals()
            checker.ends()
            checker.boundaries()
            checker.large_steps()
            checker.far_distance()
            checker.others()
            checker.goals()
            print(f'precision {p}: Gaussian sum')
        for label, ratio in sorted(WORST.items()):
            print(f'  {label}: {mp.nstr(ratio, 5)}')


if __name__ == '__main__':
    main()
