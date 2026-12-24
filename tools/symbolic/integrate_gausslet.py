#!/usr/bin/env python3
"""Independent numerical verification of the Gaussian sum for 1/r, G1 part B.

CGS-EQ-001 and CGS-EQ-002, docs/formulation/gausslet/mapped-integrals.md, and
CGS-EQ-102, CGS-EQ-103, CGS-EQ-105, CGS-EQ-106 of the derivations. Assumptions:
r, R_max, tau_max, h positive; q_- < q_+. Criteria and ceilings:
docs/verification/gausslet-integrals.md, "Coulomb sum". This is high-precision
numerics, not symbolic proof. Later parts add the integrals.

The probe reads and writes exact dyadics. The checker solves the alias bound for
the step by bisection and finds the node numbers by search over the exact nodes;
production uses closed forms and logarithms. The sum is compared with 1/r and,
term by term, with the exact nodes. No helper of the other checkers is used.
"""
import argparse
import random
import subprocess

from mpmath import mp, mpf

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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe')
    parser.add_argument('--precisions', type=int, nargs='+', required=True, choices=sorted(CEILING))
    args = parser.parse_args()
    for p in args.precisions:
        WORST.clear()
        mp.prec = max(p+90, 240)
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
