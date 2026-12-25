#!/usr/bin/env python3
"""Independent numerical verification of the coordinate map, G1 part A.

GCM-EQ-001, GCM-EQ-003, GCM-EQ-004 and the bounds GCM-EQ-101 and GCM-EQ-102,
docs/formulation/gausslet/mapped-integrals.md, under GCM-AS-001: distinct real
centers, positive strength, core sizes and spacing. Criteria and ceilings:
docs/verification/gausslet-integrals.md, "Returned position", "Forward values",
"Integer decisions". This is high-precision numerics, not symbolic proof.

The probe reads and writes exact dyadics. Nothing is shared with the C++ code
except the stored numbers that define a map, and no helper of the other
checkers is used. Roots come from bisection of the forward map, derivatives
from numerical differentiation or, far from a center, from hyperbolic functions,
decisions from exact rational arithmetic.
"""
import argparse
from fractions import Fraction as F
import math
import random
import subprocess

from mpmath import mp, mpf

# Ceilings, as powers of two, fixed before the first run.
THETA = {24: 49, 53: 49, 113: 100, 256: 100}
FORWARD = {24: 20, 53: 49, 113: 100, 256: 100}
LEAST = {24: -149, 53: -1074, 113: -16494}  # smallest subnormal exponents
NORMAL = {53: -1022, 113: -16382}  # smallest normal exponents
SEED = 20261224
HALO = 24
LAMBDA = {53: mpf(1), 113: mpf(3), 256: mpf(1)/2}  # GCM-AS-003, units in the last place
WORST = {}


def check(good, message):
    if not good:
        raise AssertionError(message)


def worst(label, ratio):
    WORST[label] = max(WORST.get(label, mpf(0)), mpf(ratio))


def power(k):
    return F(2)**k


def log2_floor(v):
    k = abs(v.numerator).bit_length()-v.denominator.bit_length()
    return k if abs(v) >= power(k) else k-1


def rounded(v, p):
    """Nearest number, ties to even, with the gradual underflow of the IEEE types."""
    if v == 0:
        return F(0)
    k = log2_floor(v)-p+1
    unit = power(max(k, LEAST.get(p, k)))
    return round(v/unit)*unit


def ulp(v, p):
    """Distance to the next number of larger magnitude."""
    least = LEAST.get(p)
    k = log2_floor(v)-p+1 if v else least
    if k is None:
        return F(0)
    return power(k if least is None else max(k, least))


def encode(v):
    if isinstance(v, str):
        return v
    check(v.denominator.bit_count() == 1, 'dyadic input')
    return f'{v.numerator:b}p{1-v.denominator.bit_length()}'


def decode(s):
    digits, exponent = s.split('p')
    return int(digits, 2)*power(int(exponent))


def big(v):
    return mpf(v.numerator)/v.denominator  # exact for dyadics within mp.prec


def rational(v):
    sign, man, exponent, _ = mpf(v)._mpf_
    return F(-int(man) if sign else int(man))*power(exponent)


class Map:
    def __init__(self, centers, cores, strength, spacing, offset):
        self.exact = centers, cores, strength, spacing, offset
        self.X, self.c = [[big(v) for v in values] for values in (centers, cores)]
        self.g = big(strength) if centers else None
        self.l, self.u0 = big(spacing), big(offset)

    def command(self):
        centers, cores, strength, spacing, offset = self.exact
        return ['map', *listed(centers), *listed(cores), *listed([strength] if centers else []),
                spacing, offset]

    def u(self, x):
        total = x/self.l-self.u0
        for X, c in zip(self.X, self.c):
            total += mp.asinh((x-X)/c)/self.g
        return total

    def size(self, x):
        total = 1+abs(x/self.l)+abs(self.u0)
        for X, c in zip(self.X, self.c):
            total += abs(mp.asinh((x-X)/c))/self.g
        return total

    def powers(self, x, m):
        """Sum of the inverse powers m+1 of the distances rho, over gamma."""
        if not self.X:
            return mpf(0)
        return mp.fsum(mp.hypot(x-X, c)**(-m-1) for X, c in zip(self.X, self.c))/self.g

    def extreme(self, x, d, largest):
        """Bound of the density on [x-d, x+d] from the single terms."""
        total = 1/self.l
        for X, c in zip(self.X, self.c):
            y = abs(x-X)
            y = max(y-d, 0) if largest else y+d
            total += 1/mp.hypot(y, c)/self.g
        return total

    def root(self, target, guess, width, goal):
        """Sign-verified bracket, not wider than the goal, by doubling and bisection."""
        while not self.u(guess-width) <= target <= self.u(guess+width):
            width *= 2
        low, high = guess-width, guess+width
        while high-low > goal:
            middle = (low+high)/2
            value = self.u(middle)-target
            if value == 0:
                return middle, middle
            low, high = (middle, high) if value < 0 else (low, middle)
        return low, high


def listed(values):
    return [str(len(values)), *values]


class Checker:
    def __init__(self, probe, p):
        self.probe, self.p, self.work = probe, p, 53 if p == 24 else p
        self.eps = mpf(2)**-self.work  # unit roundoff of the evaluation
        self.theta = mpf(2)**-THETA[p]
        self.leading = set()  # terms of the estimate that were large on their own

    def real(self, text):
        return rounded(F(text), self.p)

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
            check(row[0] == command[0], f'{command[0]}: {" ".join(row)}')
        return [row[1:] for row in rows]

    def refused(self, command, kind, reason, *before):
        *setup, row = self.run([*before, command])
        for done, wanted in zip(setup, before):
            check(done[0] == wanted[0], f'setup of refusal {reason}: {" ".join(done)[:200]}')
        check(row[:2] == ['error', kind] and reason in ' '.join(row[2:]),
              f'refusal {reason}: {" ".join(row)[:200]}')

    # Integer decisions -------------------------------------------------------

    def decision(self, words, true, estimate, label):
        """Recorded t and e against the table, the exact t and the stated e."""
        placement, floor, ceiling = words[0], int(words[1]), int(words[2])
        t, e = map(decode, words[3:5])
        integers = range(math.ceil(t-e), math.floor(t+e)+1)
        if len(integers) == 0:
            expected = 'inside', math.floor(t), math.ceil(t)
        else:
            check(len(integers) == 1 and e < F(1, 4), f'{label}: ambiguous decision accepted')
            expected = 'tie', integers[0], integers[0]
        check((placement, floor, ceiling) == expected, f'{label}: decision table')
        defect = abs(big(t)-true)
        check(defect <= big(e), f'{label}: decision estimate')
        check(abs(big(e)/estimate-1) < mpf(2)**-20, f'{label}: stated form of the estimate')
        if placement == 'inside':
            check(floor < true < ceiling == floor+1, f'{label}: exact ceiling and floor')
        else:
            check(abs(true-floor) <= 2*big(e), f'{label}: distance of a tie')
        worst('decision error / e', defect/big(e))
        return placement

    def coarse(self, model, x):
        """The estimate of the integer decisions."""
        return 2*(4*len(model.X)+5)*self.eps*model.size(x)

    def estimate(self, model, x, rest=0):
        """GCM-EQ-109 from its definition; `rest` is |u(x)-t| at a target."""
        n, l = len(model.X), LAMBDA[self.work]
        roundings = {'constant': 1+n*(2*l+2), 'linear': 3*abs(x/model.l), 'offset': abs(model.u0),
                     'centers': (n+4+2*l)*mp.fsum(abs(mp.asinh((x-X)/c))/model.g
                                                  for X, c in zip(model.X, model.c))}
        total = mp.fsum(roundings.values())+rest
        for name, part in roundings.items():
            if part > total*mpf(3)/4:
                self.leading.add(name)
        return self.eps*(1+mpf(2)**-10)*total

    def sites(self, model, words, lower, upper, label):
        first, last = int(words[0]), int(words[1])
        found = []
        for x, part in ((lower, words[2:7]), (upper, words[7:12])):
            x = big(x)
            e = self.coarse(model, x)
            if model.X:
                e += self.eps*model.extreme(x, 0, True)*abs(x)
            found.append(self.decision(part, model.u(x), e, label))
        check(first == int(words[4]), f'{label}: first site')
        check(last == int(words[8]), f'{label}: last site')
        return first, last, found

    def table(self):
        near = F(1, 4)-power(-self.work-2)
        eighth = F(1, 8)-power(-self.work-3)
        cases = [(F(5, 2), F(1, 4), 'inside', 2, 3), (F(9, 4), near, 'inside', 2, 3),
                 (F(17, 8), eighth, 'inside', 2, 3), (F(-5, 2), F(1, 8), 'inside', -3, -2),
                 (F(17, 8), near, 'tie', 2, 2), (F(17, 8), F(1, 8), 'tie', 2, 2),
                 (F(15, 8), F(1, 8), 'tie', 2, 2), (F(-17, 8), F(1, 8), 'tie', -2, -2),
                 (F(3), F(0), 'tie', 3, 3), (power(62), F(0), 'tie', 2**62, 2**62),
                 (-power(62), F(0), 'tie', -2**62, -2**62)]
        rows = self.good([['decide', t, e] for t, e, *_ in cases])
        for row, (t, e, *expected) in zip(rows, cases):
            check([row[0], int(row[1]), int(row[2])] == expected, f'decision {t} {e}')
            check([decode(v) for v in row[3:]] == [t, e], 'decision record')
        for t, e in ((F(9, 4), F(1, 4)), (F(17, 8), F(1, 4)), (F(2), F(1, 2)), (F(5, 2), F(1, 2)),
                     (F(5, 2), F(4))):
            self.refused(['decide', t, e], 'numerical_failure', 'Ambiguous integer decision: t = ')
            row = self.run([['decide', t, e]])[0]
            numbers = [F(v.strip(',')) for v in (row[row.index('t')+2], row[row.index('e')+2])]
            check(numbers == [t, e], 'reported t and e')
        for t, e in (('nan', F(0)), ('inf', F(0)), (F(1), 'nan'), (F(1), 'inf'), (F(5, 2), F(-1))):
            self.refused(['decide', t, e], 'numerical_failure', 'Nonfinite integer decision')
        for t in (power(63), -power(63), power(200)):
            self.refused(['decide', t, F(0)], 'unsupported', 'Site range')

    # Forward map and inverse ---------------------------------------------------

    def forward(self, model, points, label):
        rows = self.good([model.command()]+[['forward', x] for x in points])[1:]
        ceiling = mpf(2)**-FORWARD[self.p]
        for x, row in zip(points, rows):
            x = big(x)
            u, e, *density = [big(decode(v)) for v in row]
            defect = abs(u-model.u(x))
            check(defect <= ceiling*model.size(x), f'{label}: reference at {mp.nstr(x, 8)}')
            check(defect <= e, f'{label}: evaluation estimate at {mp.nstr(x, 8)}')
            check(abs(e/self.estimate(model, x)-1) < mpf(2)**-20, f'{label}: form of the estimate')
            worst('u error / (ceiling A)', defect/(ceiling*model.size(x)))
            worst('u error / estimate', defect/e)
            for m, value in enumerate(density):
                exact = mp.diff(model.u, x, m+1)
                if m and not model.X:
                    check(value == 0, f'{label}: derivative without centers')
                    continue
                bound = math.factorial(m)*model.powers(x, m)
                scale = bound+(0 if m else 1/model.l)
                check(abs(value-exact) <= ceiling*scale, f'{label}: density derivative {m}')
                worst(f'density derivative {m} error / ceiling', abs(value-exact)/(ceiling*scale))
                if m:  # GCM-EQ-101
                    check(abs(exact) <= bound*(1+self.theta), f'{label}: GCM-EQ-101 order {m}')
                    limit = math.factorial(m)*model.g**m*density[0]**(m+1)
                    check(bound <= limit*(1+ceiling), f'{label}: GCM-EQ-101 sum order {m}')

    def far(self):
        """Density where sqrt(1 + y^2) rounds to y: with y = sinh(v) the derivatives are hyperbolic."""
        c, g, l = F(3), F(1, 4), power(self.work+47)
        model = Map([F(0)], [c], g, l, F(0))
        edge = c*power(self.work-1)
        points = [s*edge*k for s in (-1, 1) for k in (F(7, 8), F(1), F(9, 8), F(320))]
        rows = self.good([model.command()]+[['forward', x] for x in points])[1:]
        ceiling = mpf(2)**-FORWARD[self.p]
        for x, row in zip(points, rows):
            x = big(x)
            u, e, *density = [big(decode(v)) for v in row]
            check(abs(u-model.u(x)) <= e, 'far: evaluation estimate')
            v, c1 = mp.asinh(x/big(c)), big(c)
            ch, sh = mp.cosh(v), mp.sinh(v)
            exact = (1/big(l)+1/(c1*ch)/big(g), -sh/(c1**2*ch**3)/big(g),
                     (2*sh**2-1)/(c1**3*ch**5)/big(g))
            for m, (value, true) in enumerate(zip(density, exact)):
                scale = math.factorial(m)*model.powers(x, m)+(0 if m else 1/model.l)
                check(abs(value-true) <= ceiling*scale, f'far: density derivative {m}')
                worst(f'far density derivative {m} error / ceiling', abs(value-true)/(ceiling*scale))

    def limits(self, model, x, p):
        """d and L of the acceptance rule at a number of the type with p bits."""
        d = big(ulp(rational(x), p))/2
        return d, self.theta*model.size(x)+d*model.extreme(x, d, True)

    def positions(self, model, targets, label):
        """Both positions, each with its radius, against one bracket of the root."""
        rows = self.good([model.command()]+[['position', t] for t in targets])[1:]
        for t, row in zip(targets, rows):
            value, radius, inner, inner_radius = map(decode, row)
            name = f'{label}: target {float(t):.6g}'
            check(value == rounded(inner, self.p), f'{name}: rounded once')
            t, x = big(t), big(value)
            # Far below the smallest contribution of the evaluation to the radius.
            goal = self.eps/2**12*model.size(x)/model.extreme(x, 0, True)
            low, high = model.root(t, x, max(self.limits(model, x, self.p)[0], goal), goal)
            self.accept(model, t, x, big(radius), self.p, low, high, big(inner),
                        f'{name}:', '')
            self.accept(model, t, big(inner), big(inner_radius), self.work, low, high, big(inner),
                        f'{name}: unrounded', 'unrounded ')
            self.sharp(model, t, low, high, name)

    def accept(self, model, t, x, radius, p, low, high, inner, name, kind):
        """Residual, error and radius of a number of the type with p bits, one rounding of `inner`."""
        limit = self.limits(model, x, p)[1]
        density = model.extreme(x, 0, True)
        error, residual = max(abs(x-low), abs(x-high)), abs(model.u(x)-t)
        check(residual <= limit, f'{name} residual')
        check(error <= radius, f'{name} radius below the error')
        # GCM-EQ-102 with the evaluation estimate and the residual, from which the computed one
        # differs by that estimate at most; less, or plus, an allowance for roundings.
        moved, before = abs(x-inner), abs(model.u(inner)-t)
        slack, most = self.eps*2**8, self.estimate(model, inner, before)
        density = model.extreme(inner, 0, True)
        least = (1-slack)*most
        growth = model.g*least if model.X else 0
        check(growth < 1 and radius >= moved+(1-slack)*least/(density*(1-growth)),
              f'{name} stated form of the radius')
        most = (1+slack)*(before+2*most)
        growth = model.g*most if model.X else 0
        spacing = 2*big(ulp(rational(radius), p))
        check(growth >= 1 or radius <= (1+slack)*(moved+most/(density*(1-growth)))+spacing,
              f'{name} radius above its form')
        density = model.extreme(x, 0, True)
        check(radius <= 8*limit/density, f'{name} radius uselessly large')
        worst(f'{kind}position residual / L', residual/limit)
        worst(f'{kind}position error / radius', error/radius)
        worst(f'{kind}radius / (8 L / density)', radius*density/(8*limit))

    def sharp(self, model, t, low, high, name):
        """The rule itself: a rounded root passes, a moved one fails."""
        root = (low+high)/2
        exact = rounded(rational(root), self.p)
        x = big(exact)
        check(abs(model.u(x)-t) <= self.limits(model, x, self.p)[1], f'{name}: rounded root rejected')
        spacing = 2*big(ulp(exact, self.p))
        reach = spacing
        for _ in range(8):  # largest move compatible with the smallest density on it
            least = model.extreme(root, reach, False)
            move = mpf('1.01')*self.theta*model.size(x)/least+spacing
            if move <= reach:
                break
            reach = 2*move
        for side in (-1, 1):
            moved = big(rounded(rational(x+side*move), self.p))
            check(abs(model.u(moved)-t) > self.limits(model, moved, self.p)[1],
                  f'{name}: moved root accepted')

    def weak(self):
        """Small strength near a center, where 1/gamma magnifies a lost digit."""
        model = Map([F(0)], [F(1)], power(-10), F(10), F(0))
        points = [s*F(k, 7)*power(-j) for s in (-1, 1) for k in (3, 5, 8) for j in (9, 11, 14, 30)]
        points = [rounded(x, self.work) for x in points]
        self.forward(model, points, 'weak')
        targets = [rounded(rational(model.u(big(x))), self.work) for x in points]
        self.positions(model, targets, 'weak')

    def terms(self):
        """Every term of GCM-EQ-109 on its own, for no to five centers, with and without a target."""
        cases = [([F(1, 4)*k for k in range(n)], F(1), F(10), F(0)) for n in range(6)]
        cases += [([F(0)], F(1, 4), F(10), F(s*10**6)) for s in (-1, 1)]  # offset
        cases += [([], None, power(-7), F(0)), ([F(0)], F(1), power(-7), F(0))]  # linear
        cases += [([F(k) for k in range(n)], power(-10), F(10), F(0)) for n in (1, 5)]  # centers
        for centers, strength, spacing, offset in cases:
            model = Map(centers, [power(-3)]*len(centers), strength, spacing, offset)
            points = [F(0), F(1, 3), F(-17, 7), F(40), F(-300)]
            points = [rounded(x, self.work) for x in points]
            label = f'terms, {len(centers)} centers'
            self.forward(model, points, label)
            targets = [rounded(rational(model.u(big(x))), self.work) for x in points]
            self.positions(model, targets, label)
        check(self.leading == {'constant', 'linear', 'offset', 'centers'},
              f'leading terms of the estimate: {self.leading}')

    # Alignment -----------------------------------------------------------------

    def align(self, centers, cores, strength, spacing, label):
        command = ['align', *listed(centers), *listed(cores), strength, spacing]
        row = self.good([command])[0]
        n = len(centers)
        gamma, offset = map(decode, row[:2])
        stored = [decode(v) for v in row[2:2+n]]
        distances = [big(decode(v)) for v in row[2+n:2*n+1]]
        site, words = int(row[2*n+1]), row[2*n+2:]
        check(len(words) == (5 if n == 2 else 0), f'{label}: alignment inventory')
        model = Map(centers, stored, gamma, spacing, offset)
        unit = mpf(2)**-self.p
        first = model.X[0]
        check(abs(model.u(first)) <= 16*unit*model.size(first), f'{label}: first center on site zero')
        worst('first center / (16 units A)', abs(model.u(first))/(16*unit*model.size(first)))
        placement = None
        if n == 2:
            other, wanted, l = model.X[1], big(strength), big(spacing)
            check(abs(model.u(other)-site) <= 16*unit*model.size(other),
                  f'{label}: second center on its site')
            worst('second center / (16 units A)',
                  abs(model.u(other)-site)/(16*unit*model.size(other)))
            distance = abs(other-first)
            lam = sum(mp.asinh(distance/big(c)) for c in cores)
            true = distance/l+lam/wanted
            placement = self.decision(words, true, 26*self.eps*(1+true), label)
            count, e = int(words[2]), big(decode(words[4]))
            check(site == (count if other > first else -count), f'{label}: site of the second center')
            rest = count-distance/l
            check(abs(big(gamma)-lam/rest) <= (3*e/rest+unit)*wanted, f'{label}: GCM-EQ-003')
            check(big(gamma) >= wanted*3/4*(1-unit), f'{label}: three quarters')
            check(big(gamma) <= wanted+(3*e/rest+unit)*wanted, f'{label}: increase after a tie')
        else:
            check(gamma == strength and site == 0, f'{label}: strength kept, no second site')
        check(stored == cores, f'{label}: core sizes unchanged')
        for X, found in zip(model.X[1:], distances):
            u = model.u(X)
            check(0 <= found <= 0.5, f'{label}: distance beyond half a site')
            check(abs(found-abs(u-mp.nint(u))) <= self.theta*model.size(X), f'{label}: distance')
        return model, placement

    def geometry(self, name):
        """Centers, core sizes, strength and spacing of the plan."""
        r = self.real
        third = rounded(r('0.28')/3, self.p)
        table = {'one': (['0'], ['0.07']), 'wide': (['0'], ['0.14']),
                 'equal': (['-0.7', '0.7'], ['0.28']*2),
                 'unequal': (['-1.5', '1.515'], [third, '0.28']),
                 'swapped': (['1.515', '-1.5'], ['0.28', third]),
                 'three': (['-2', '0.3', '5'], ['0.07', '0.28', '0.14']),
                 'close': (['0', '0.001'], ['0.07']*2), 'far': (['-20', '0'], ['0.07', '0.28']),
                 'shifted': (['1000', '1001.4'], ['0.28']*2)}
        centers, cores = table[name]
        return [r(v) for v in centers], [r(v) for v in cores], r('0.28'), r('10')

    def case(self, name):
        """One geometry of the plan: map, sites, forward values and inverse."""
        counts = {'wide': 37, 'one': 43, 'equal': 66, 'unequal': 76, 'swapped': 76}
        if name in ('none', 'offset', 'negative offset', 'close'):
            if name == 'none':
                model = Map([], [], None, F(1, 2), F(0))
            else:
                centers, cores, strength, spacing = self.geometry('close' if name == 'close' else 'one')
                offset = {'close': 0, 'offset': 10**6, 'negative offset': -10**6}[name]
                model = Map(centers, cores, strength, spacing, F(offset))
        else:
            model, _ = self.align(*self.geometry(name), name)
        if name in ('unequal', 'swapped'):
            check(abs(model.g-mpf('0.2712')) < mpf('0.00005'), 'strength of the unequal pair')
        if model.X:
            low, high = min(model.exact[0])-10, max(model.exact[0])+10
            row = self.good([model.command(), ['margin', F(10)]])[1]
        else:
            low, high = F(-6), F(5)
            row = self.good([model.command(), ['box', low, high]])[1]
        first, last, _ = self.sites(model, row, low, high, name)
        if name in counts:
            check(last-first+1 == counts[name], f'{name}: count {last-first+1}')
        targets = {F(j) for j in range(first-HALO, last+HALO+1)}
        targets |= {rounded(j+F(k, 12), self.work)
                    for j in (first-HALO, 0, last+HALO) for k in range(1, 12)}
        points = {low, high, F(0), F(1, 3), F(-17, 7)}
        for X, c in zip(*model.exact[:2]):
            near = {X, X+c*F(3, 8), X-c*F(15, 8), X+c*power(-20), X-c*power(-20), X+c*50}
            points |= near
            targets |= {rounded(rational(model.u(big(x))), self.work) for x in near}
        self.positions(model, sorted(targets), name)
        self.forward(model, sorted({rounded(x, self.work) for x in points}), name)
        return model

    # Constructed cases ---------------------------------------------------------

    def bracket(self):
        """Exact roots at the ends of the doubled bracket, both directions."""
        model = Map([], [], None, F(1, 2), F(0))
        targets = [F(s*(2**k-1)) for s in (-1, 1) for k in range(7)]
        rows = self.good([model.command()]+[['position', t] for t in targets])[1:]
        for t, row in zip(targets, rows):
            check(decode(row[0]) == t/2, f'root on a bracket end {t}')
        self.positions(model, targets, 'bracket')

    def box_ends(self):
        """Box without centers: ends on a site and moved by 1 and 1024 spacings."""
        model = Map([], [], None, F(1, 2), F(0))
        narrow = self.p == 24
        for steps in (0, 1, -1, 1024, -1024):
            low, high = F(-6)+steps*ulp(F(6), self.p), F(5)-steps*ulp(F(5), self.p)
            row = self.good([model.command(), ['box', low, high]])[1]
            first, last, found = self.sites(model, row, low, high, f'box moved {steps}')
            tie = steps == 0 or (abs(steps) == 1 and not narrow)
            check(found == ['tie' if tie else 'inside']*2, f'box moved {steps}: status')
            inward = steps > 0 and not tie
            check((first, last) == ((-11, 9) if inward else (-12, 10)), f'box moved {steps}: sites')

    def center_ends(self):
        """Offsets that put the upper end of a box with a center on a site."""
        centers, cores, strength, spacing = self.geometry('one')
        plain = Map(centers, cores, strength, spacing, F(0))
        u = rational(plain.u(mpf(10)))
        offset = rounded(u-math.floor(u-F(1, 2)), self.p)  # between 1/2 and 3/2
        found = {}
        for steps in (0, 1, -1, 2**13, -2**13):
            model = Map(centers, cores, strength, spacing, offset+steps*ulp(offset, self.p))
            row = self.good([model.command(), ['margin', F(10)]])[1]
            found[steps] = self.sites(model, row, F(-10), F(10), f'center end {steps}')
        if self.p != 24:
            check(found[0][2][1] == 'tie', 'end on a site')
        check(found[2**13][2][1] == found[-2**13][2][1] == 'inside', 'end off a site')
        check(found[-2**13][1] == found[2**13][1]+1, 'site beyond the end dropped')

    def ties(self):
        """Pairs whose count is an integer up to the rounding of the strength."""
        ties = 0
        for n, separation in ((7, '1.4'), (12, '3.015'), (23, '0.9'), (31, '5.3')):
            centers = [F(0), self.real(separation)]
            for c1, c2 in (('0.28', '0.28'), ('0.0933', '0.28')):
                cores, spacing = [self.real(c1), self.real(c2)], self.real('10')
                distance = big(centers[1])
                lam = sum(mp.asinh(distance/big(c)) for c in cores)
                strength = rounded(rational(lam/(n-distance/big(spacing))), self.p)
                for steps in (-2**12, -1, 0, 1, 2**12):
                    _, placement = self.align(centers, cores, strength+steps*ulp(strength, self.p),
                                              spacing, f'tie {n} {steps}')
                    ties += placement == 'tie'
        check(ties > 0 or self.p == 24, 'no tie met')
        print(f'  alignment ties {ties} of 40')

    def alignment_limits(self):
        """Each refusal of the alignment and its accepted neighbor."""
        one, large = F(1), power(20)
        # Two equal cores of 1/8, R=1: count t = L/gamma0 + tiny outer part.
        lam = rational(2*mp.asinh(8))
        for t, accept in ((F(145, 100), False), (F(155, 100), True), (F(230, 100), True),
                          (F(220, 100), False)):
            args = [F(0), one], [F(1, 8)]*2, rounded(lam/t, self.p), large
            if accept:
                self.align(*args, f'count {float(t)}')
            else:
                self.refused(['align', *listed(args[0]), *listed(args[1]), *args[2:]],
                             'numerical_failure', 'below three quarters')
        centers, cores, strength, spacing = self.geometry('close')
        self.refused(['align', *listed(centers), *listed(cores), strength, spacing],
                     'numerical_failure', 'below three quarters')
        # Outer part 2^12-gap, so the denominator is the gap and 3e/gap decides.
        count, gamma = F(4096), self.real('0.28')
        for k, accept in ((9, False), (16, False), (17, True)):
            gap = power(12-self.work+k)
            ratio = 78*self.eps*(1+big(count)-mpf('0.1')*big(gap))/big(gap)*1024  # 3e/gap over the limit
            check(k == 9 or (0.5 < ratio <= 1 if accept else 1 < ratio < 2), 'gap next to the limit')
            core = rounded(rational(2*big(count)/(mpf('0.9')*big(gap*gamma))), self.p)
            args = [gap, count], [core]*2, gamma, one
            if accept:
                self.align(*args, 'denominator')
            else:
                self.refused(['align', *listed(args[0]), *listed(args[1]), gamma, one],
                             'numerical_failure', 'without a reliable denominator')
        # A tie with the outer part alone: the denominator is zero.
        self.refused(['align', *listed([F(0), count]), *listed([power(self.work+3)]*2), gamma, one],
                     'numerical_failure', 'without a reliable denominator')

    def range_ends(self):
        """Underflow that the strength magnifies, overflow of a distance. The words name ends of
        the range, which the probe forms in its type."""
        failure, one = 'numerical_failure', F(1)

        def spec(X=F(0), c=one, g=one, l=one, u=F(0)):
            return ['map', *listed([X]), *listed([c]), *listed([g]), l, u]

        def pair(first, second, core, strength, spacing=one):
            return ['align', *listed([first, second]), *listed([core]*2), strength, spacing]

        def reference(command, x, true):
            u, e = [big(decode(v)) for v in self.good([command, ['reference', x]])[1]]
            check(abs(u-true) <= e, f'range end: u = {mp.nstr(u, 8)}, not {mp.nstr(mpf(true), 8)}')
        if self.p == 24:
            # Subnormal strengths are normal in the evaluation; only the stored result can be lost.
            least = power(LEAST[24])
            self.refused(pair(F(0), least, F(5, 2), least), failure, 'lost in the conversion')
            model, _ = self.align([F(0), least], [F(2)]*2, least, one, 'subnormal strength')
            check(model.exact[2] == least, 'subnormal strength kept')
            self.forward(model, [F(0), least, F(1)], 'subnormal strength')
            return
        low = 'Strength below the evaluation range'
        self.refused(spec(g='below-floor'), failure, low)
        self.refused(['align', *listed([F(0)]), *listed([one]), 'below-floor', one], failure, low)
        self.refused(pair(F(0), one, one, 'below-floor'), failure, low)
        self.refused(pair(F(0), one, one, 'floor'), 'unsupported', 'Site range')
        reference(spec(g='floor', u=F(-1)), F(0), 1)
        reference(spec(c=F(4), g='floor', u=F(-1)), 'least', 1)
        reference(spec(X='tiny', u=F(-1)), 'tiny', 1)
        unit = 2*rational(self.eps)
        steps = spec(X='tiny', c='tiny', g=unit), 'after-tiny'
        neighbors = pair('tiny', 'after-tiny', 'tiny', unit)
        # The density at a distance out of range, next to one at the end of the range.
        self.refused(['density', 'huge'], failure, 'Map evaluation range', spec(c='huge'))
        self.good([spec(c='huge'), ['density', F(0)]])
        if self.p == 256:
            self.refused(spec(c=F(4), g='tiny'), failure, low)
            lost = 'Map difference underflow'
            self.refused(['reference', steps[1]], failure, lost, steps[0])
            self.refused(['density', steps[1]], failure, lost, steps[0])
            self.refused(neighbors, failure, lost)
            return
        end = NORMAL[self.p]
        normal = power(end)
        reference(spec(c=F(4), g='tiny'), 'tiny', mpf(1)/4)
        reference(*steps, 1)
        self.align([normal, normal+power(LEAST[self.p])], [normal]*2, unit, one, 'neighbors')
        self.refused(spec(c=power(40), g=power(end-38)), failure, low)
        x = (power(30)+1)*power(end-20)
        model = Map([F(0)], [power(40)], normal, one, F(0))
        reference(model.command(), x, model.u(big(x)))
        # Requested at the limit, result at 4/5 of it.
        distance = rounded(F(2, 5)*normal*power(60), self.p)
        self.refused(pair(F(0), distance, power(60), normal), failure, low)
        large = power(-end)
        self.refused(['density', 3*large], failure, 'Map evaluation range',
                     spec(c=3*large, g=normal, l=F(1024)))
        row = self.good([spec(c=large, g=normal, l=F(1024)), ['density', large]])[1]
        true = mpf(1)/1024+1/mp.sqrt(2)
        check(abs(big(decode(row[0]))/true-1) <= mpf(2)**-FORWARD[self.p], 'density at a large distance')
        # An unused second derivative beyond the range refuses the inverse, not the forward map.
        small = spec(c=power(end*2//5))
        self.good([small, ['reference', F(0)]])
        self.refused(['position', F(0)], failure, 'Map evaluation range', small)

    def distances(self):
        """Centers on large odd integers, where adding one half would round to the next."""
        if self.p > 24:
            centers = [F(0), power(self.p-1)+1, F(1)]
            command = ['align', *listed(centers), *listed([F(1)]*3), power(100+self.p), F(1)]
            row = self.good([command])[0]
            check([decode(v) for v in row[5:7]] == [0, 0], 'distance of an odd site')
            self.align(centers, [F(1)]*3, power(100+self.p), F(1), 'odd sites')

    def rounding(self):
        """One rounding of the position; for binary32 also ties and subnormal results."""
        self.positions(Map([F(0)], [F(1)], F(1), F(1), F(0)), [F(1), F(-1), F(1, 4)], 'unit')
        if self.p == 24:
            targets = [F(s*k, 4) for s in (-1, 1) for k in (1, 2, 3, 5, 6, 7, 10, 14)]
            self.positions(Map([], [], None, power(LEAST[24]), F(0)), targets, 'subnormal')
            self.positions(Map([], [], None, power(-24), F(0)),
                           [power(24)+k for k in (1, 3, 5)], 'tie')

    def sequences(self):
        """A probe without an accepted map says so, and accepts one afterwards."""
        good = ['map', *listed([F(0)]), *listed([F(1)]), *listed([F(1)]), F(1), F(0)]
        bad = ['map', *listed([F(0)]), *listed([F(0)]), *listed([F(1)]), F(1), F(0)]
        align = ['align', '0', '0', F(1), F(1)]
        uses = [['position', F(0)], ['reference', F(0)], ['density', F(0)], ['forward', F(0)],
                ['margin', F(1)], ['box', F(0), F(1)]]
        for start in ([], [good, bad], [good, align]):
            rows = self.run([*start, *uses, good, uses[0]])
            for row in rows[len(start):-2]:
                check(' '.join(row) == 'error invalid_input Probe without a map', 'use without a map')
            check([row[0] for row in rows[-2:]] == ['map', 'position'], 'map after a refusal')
            check(not start or [rows[0][0], rows[1][0]] == ['map', 'error'], 'refused replacement')

    def refusals(self):
        unit = [F(1)]
        base = {'X': unit, 'c': unit, 'g': unit, 'l': F(1), 'u': F(0)}

        def spec(**change):
            v = {**base, **change}
            return ['map', *listed(v['X']), *listed(v['c']), *listed(v['g']), v['l'], v['u']]
        invalid = 'invalid_input'
        for change, reason in (
                ({'c': []}, 'One core size'), ({'c': [F(1), F(1)]}, 'One core size'),
                ({'g': []}, 'Strength exactly'), ({'X': [], 'c': []}, 'Strength exactly'),
                *(({'l': v}, 'Invalid outer spacing') for v in (F(0), F(-1), 'inf', 'nan')),
                *(({'u': v}, 'Invalid offset') for v in ('inf', 'nan')),
                *(({'g': [v]}, 'Invalid strength') for v in (F(0), F(-1), 'inf', 'nan')),
                *(({'X': [v]}, 'Invalid center') for v in ('inf', 'nan')),
                *(({'c': [v]}, 'Invalid core size') for v in (F(0), F(-1), 'inf', 'nan')),
                ({'X': [F(1), F(2), F(1)], 'c': [F(1)]*3}, 'Coinciding centers')):
            self.refused(spec(**change), invalid, reason)
        self.good([spec(), spec(X=[F(-1)], u=F(-3)), spec(X=[], c=[], g=[]),
                   spec(X=[F(1), 1+ulp(F(1), self.p)], c=[F(1)]*2)])
        empty = spec(X=[], c=[], g=[])
        self.refused(['align', '0', '0', F(1), F(1)], invalid, 'Alignment needs a center')
        self.refused(['align', *listed([F(1)]*2), *listed([F(1)]*2), F(1), F(1)], invalid,
                     'Coinciding centers')
        for v in ('nan', 'inf'):
            self.refused(['position', v], invalid, 'Nonfinite target', spec())
            self.refused(['forward', v], invalid, 'Nonfinite position', spec())
            self.refused(['margin', v], invalid, 'Invalid margin', spec())
            self.refused(['box', F(0), v], invalid, 'Invalid box', empty)
            self.refused(['box', v, F(0)], invalid, 'Invalid box', empty)
        for v in (F(0), F(-1)):
            self.refused(['margin', v], invalid, 'Invalid margin', spec())
        self.refused(['margin', F(1)], invalid, 'A margin needs a center', empty)
        self.refused(['box', F(0), F(1)], invalid, 'excludes centers', spec())
        self.refused(['box', F(1), F(0)], invalid, 'Invalid box', empty)
        # Ranges with one site and with none.
        rows = self.good([empty, ['box', F(1), F(1)], spec(), ['margin', F(2)]])
        check(rows[1][:2] == ['1', '1'], 'one site')
        self.refused(['box', F(5, 4), F(7, 4)], invalid, 'No site in the range', empty)
        half = spec(X=[F(0)], l=F(8), u=F(1, 2))
        self.refused(['margin', F(1, 8)], invalid, 'No site in the range', half)
        # Ranges of the types.
        failure = 'numerical_failure'
        self.refused(['forward', 'huge'], failure, 'Map evaluation range', spec(l=F(1, 8)))
        self.refused(['align', *listed([F(0), 'huge']), *listed([F(1)]*2), F(1), F(1, 2)],
                     failure if self.p != 24 else 'unsupported',
                     'Map evaluation range' if self.p != 24 else 'Site range')
        if self.p != 24:  # the cube of a binary32 number stays in binary64
            self.refused(['forward', F(1)], failure, 'Map evaluation range', spec(c=['tiny']))
        else:
            self.refused(['position', power(50)], failure, 'exceeds the range of binary32',
                         spec(X=[], c=[], g=[], l=power(100)))
        steps = 4*self.work+64
        self.refused(['position', power(steps+8)], 'not_converged', 'Inverse map not converged', empty)
        self.good([empty, ['position', power(100 if self.p == 24 else steps-8)]])
        # Without centers the growth is zero, however large the residual may be.
        self.positions(Map([], [], None, F(1), power(self.work-3)), [F(0)], 'offset without centers')
        for k, accept in ((0, False), (3, True), (8, True)):
            model = Map([F(0)], [self.real('0.07')], self.real('0.28'), F(10), power(self.work-k))
            if accept:
                self.positions(model, [F(0)], 'offset near the limit')
            else:
                self.refused(['position', F(0)], 'numerical_failure', 'Position radius unbounded',
                             model.command())
        if self.p > 53:  # sites near 2^62 are ambiguous in binary64
            self.refused(['box', -power(62), power(62)], 'unsupported', 'overflow', empty)
            row = self.good([empty, ['box', 1-power(62), power(62)-1]])[1]
            check(row[:2] == [str(1-2**62), str(2**62-1)], 'largest range')
            self.refused(['box', 1-power(62), power(62)], 'unsupported', 'overflow', empty)
            row = self.good([empty, ['box', power(63)-1, power(63)-1]])[1]
            check(row[:2] == [str(2**63-1)]*2, 'one site at the end of the site type')
        else:
            self.refused(['box', -power(62), power(62)], 'numerical_failure', 'Ambiguous', empty)

    def random_maps(self):
        source = random.Random(SEED)

        def draw(low, high):
            return self.real(F(source.uniform(low, high)))
        for i in range(20):
            n = i % 5+1
            centers = [draw(-10, 10) for _ in range(n)]
            cores = [self.real(F(math.exp(source.uniform(math.log(0.02), math.log(2)))))
                     for _ in range(n)]
            model = Map(centers, cores, draw(0.1, 1), draw(1, 30), draw(-50, 50))
            points = [rounded(F(source.uniform(-20, 20)), self.work) for _ in range(4)]
            self.forward(model, points, f'random {i}')
            targets = [rounded(rational(model.u(big(x))), self.work) for x in points]
            self.positions(model, targets, f'random {i}')


CASES = ('one', 'wide', 'equal', 'unequal', 'swapped', 'three', 'close', 'far', 'shifted', 'none',
         'offset', 'negative offset')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe')
    parser.add_argument('--precisions', type=int, nargs='+', required=True, choices=sorted(THETA))
    args = parser.parse_args()
    for p in args.precisions:
        WORST.clear()
        mp.prec = max(p+90, 240)
        checker = Checker(args.probe, p)
        checker.sequences()
        checker.table()
        checker.terms()
        checker.refusals()
        checker.alignment_limits()
        checker.bracket()
        checker.box_ends()
        checker.center_ends()
        checker.ties()
        checker.weak()
        checker.far()
        checker.range_ends()
        checker.distances()
        checker.rounding()
        checker.random_maps()
        for name in CASES:
            checker.case(name)
        print(f'precision {p}: {len(CASES)} geometries, 20 random maps')
        for label, ratio in sorted(WORST.items()):
            print(f'  {label}: {mp.nstr(ratio, 5)}')


if __name__ == '__main__':
    main()
