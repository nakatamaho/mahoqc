#!/usr/bin/env python3
"""Independent G0 B0 verification of TWV-EQ-003 from TWV-EQ-001.

See docs/derivations/gausslet/gausslet.md, TWV-AS-001, TWV-EQ-101..103.
Real unwrapped angles, finite layers and integer lattice. This is numerical
interval verification, not symbolic proof. No production tap or tangent input
enters the isolator. Only integers are used in the certificate arithmetic.
"""
import argparse
import hashlib
import json
import re
import math
from pathlib import Path
import subprocess
import time
from fractions import Fraction

CLASSES = ('W220', 'W440', 'W660', 'W212', 'W432', 'W652', 'W872', 'W1092', 'TypeI6')
VERSION = 'v1'
CONVENTIONS = 'TWV-EQ-001:layer-one-first,left-positive,unwrapped-radians'
DISPOSITIONS = {'candidate', 'negative', 'cap', 'condition', 'stagnation', 'unchanged'}


def check(test, message):
    if not test:
        raise ValueError(message)


def exact(text, precision):
    check(re.fullmatch(r'-?[0-9a-f]+p-?[0-9]+', text), 'dyadic syntax')
    digits, exponent = text.split('p')
    m, e = int(digits, 16), int(exponent)
    check(abs(m).bit_length() - (m & -m).bit_length() < precision, 'significand precision')
    return Fraction(m << max(e, 0), 1 << max(-e, 0))


class Interval:
    """Closed endpoints in units of 2^-bits. One grid per attempt."""
    __slots__ = ('l', 'u')

    def __init__(self, low, high=None):
        self.l = low
        self.u = low if high is None else high
        check(self.l <= self.u, 'reversed endpoints')

    def __neg__(self):
        return Interval(-self.u, -self.l)

    def __add__(self, other):
        return Interval(self.l + other.l, self.u + other.u)

    def __sub__(self, other):
        return Interval(self.l - other.u, self.u - other.l)

    def __mul__(self, other):
        a, b = self.l, self.u
        c, d = other.l, other.u
        terms = a*c, a*d, b*c, b*d
        return Interval(min(terms) >> bits, -(-max(terms) >> bits))

    def scale(self, n):
        return Interval(n*self.l, n*self.u) if n >= 0 else Interval(n*self.u, n*self.l)

    def divide(self, n):
        check(n > 0, 'nonpositive divisor')
        return Interval(self.l // n, -(-self.u // n))

    def mid(self):
        return (self.l + self.u) // 2

    def magnitude(self):
        return max(-self.l, self.u)


def enclose(number):
    y = number * unit
    return Interval(math.floor(y), math.ceil(y))


def atan_reciprocal(n):
    total, power, sign = zero, n, 1
    for j in range(bits):
        term = one.divide(power * (2*j+1))
        if term.u <= 1:
            return total + Interval(-1, 1)  # alternating remainder
        total += term.scale(sign)
        power *= n*n
        sign = -sign
    raise ValueError('arctangent tail')


def context(precision):
    global bits, unit, zero, one, pi, h
    bits, unit = precision, 1 << precision
    zero, one = Interval(0), Interval(unit)
    pi = atan_reciprocal(5).scale(16) - atan_reciprocal(239).scale(4)
    lower = math.isqrt(unit*unit // 2)
    h = Interval(lower, lower+1)


def point_trig(t):
    # Halve to |t| <= 1/2. Next absolute series term bounds each remainder.
    halves = max(0, abs(t).bit_length() - bits + 1)
    x = Interval(t).divide(1 << halves)
    minus_square = -(x*x)
    c, s = one, x
    term = one
    for j in range(2, 2*bits, 2):
        term = (term*minus_square).divide(j*(j-1))
        if term.magnitude() <= 1:
            c += Interval(-1, 1)
            s += Interval(-1, 1)
            break
        c += term
        s += (term*x).divide(j+1)
    else:
        raise ValueError('trig tail')
    for _ in range(halves):
        c, s = c*c - s*s, (s*c).scale(2)
    return c, s


def trig(x):
    c, s = point_trig(x.l)
    if x.u == x.l:
        return c, s
    d, t = point_trig(x.u)
    # Insert every possible stationary value, including ambiguous endpoints.
    quarter = pi.divide(2)
    ranges = [[min(c.l, d.l), max(c.u, d.u)], [min(s.l, t.l), max(s.u, t.u)]]
    center = x.mid() // quarter.mid()
    check(quarter.scale(center-2).u < x.l and quarter.scale(center+2).l > x.u,
          'angle interval too wide')
    for k in range(center-1, center+2):
        critical = quarter.scale(k)
        if critical.l <= x.u and critical.u >= x.l:
            ranges[k % 2][int(k % 4 < 2)] = unit if k % 4 < 2 else -unit
    return tuple(Interval(*r) for r in ranges)


def translate(values, offset, alternating):
    # Polynomial at cell j: entry m stands for the m-th centered power at
    # j=0. Translation by one cell adds offset = +/-3 to every input site.
    shifted = []
    for m, value in enumerate(values):
        for k in range(m):
            value += values[k].scale(math.comb(m, k)*offset**(m-k))
        shifted.append(-value if alternating else value)
    return shifted


def analyze(rotations, degree, alternating, edge, derivative):
    # Three residue polynomials; pull back through analysis. Differentiate
    # by replacing one transpose by its derivative (odd projector removed).
    n = len(rotations)
    data = []
    for residue in (-1, 0, 1):
        base = 2*residue - (3 if edge else 0)
        sign = -1 if alternating and residue else 1
        data.append([one.scale(sign*base**m).divide(2**m) for m in range(degree+1)])
    left, middle, right = data
    for k in reversed(range(n)):
        c, s = rotations[k]
        if k == derivative:
            c, s = -s, c
        a, b, d = [], [], []
        for u, v, w in zip(left, middle, right):
            even = h*(u+w)
            odd = zero if k == derivative else (u-w).divide(2)
            outer = h*(c*even - s*v)
            a.append(outer + odd)
            b.append(s*even + c*v)
            d.append(outer - odd)
        left, middle, right = a, b, d
        if k:
            left = translate(d, -3, alternating)
            right = translate(a, 3, alternating)
    if not edge:
        return middle
    other = translate(left, 3, alternating)
    return [h*(a-b if m % 2 and not alternating else a+b)
            for m, (a, b) in enumerate(zip(right, other))]


def system(name, angles, differentiate=True):
    n = len(angles)
    low, high = (3, 3) if name == 'TypeI6' else tuple(map(int, name[-2:]))
    rotations = [trig(t) for t in angles]
    mass = analyze(rotations, 0, False, False, None)[0]

    def column(k):
        rows = analyze(rotations, low-1, False, True, k)
        powers = list(range(low))
        if high:
            rows += analyze(rotations, high-1, True, False, k)[::2]
            powers += list(range(0, high, 2))
        if name == 'TypeI6':
            rows.append(analyze(rotations, 1, True, True, k)[1])
            powers.append(1)
        check(len(rows) == n, 'row inventory')
        return [v.divide((3*n)**m) for m, v in zip(powers, rows)]

    jac = list(zip(*(column(k) for k in range(n)))) if differentiate else []
    return column(None), jac, mass


def inverse(jac):
    # Integer Gauss-Jordan on midpoints supplies a *proposal*, never an
    # inverse enclosure. The certificate tests the returned dyadics directly.
    n = len(jac)
    a = [[x.mid() for x in row]+[unit*int(i == j) for j in range(n)]
         for i, row in enumerate(jac)]
    for k in range(n):
        pivot = max(range(k, n), key=lambda j: abs(a[j][k]))
        a[k], a[pivot] = a[pivot], a[k]
        a[k] = [x*unit // a[k][k] for x in a[k]]
        for i in range(n):
            if i != k:
                a[i] = [x - ((a[i][k]*y) >> bits) for x, y in zip(a[i], a[k])]
    return [[Interval(x) for x in row[n:]] for row in a]


def dot(row, col):
    return sum((a*b for a, b in zip(row, col)), zero)


def contraction(y, jac, residual, radius):
    q, image = 0, 0
    for i, row in enumerate(y):
        defect = sum(((one if i == j else zero) - dot(row, col)).magnitude()
                     for j, col in enumerate(zip(*jac)))
        q = max(q, defect)
        image = max(image, dot(row, residual).magnitude() + (-(-defect*radius >> bits)))
    check(q < unit, 'contraction q >= 1')
    check(image < radius, 'non-strict inclusion')
    return q, image


def aligned(a, b):
    delta = b-a
    period = pi.scale(2)
    turns = (delta.mid()+pi.mid()) // period.mid()
    return delta - period.scale(turns)


def cross_check(name, x, y, radius):
    # Independent fixed-inverse iterations on the polynomial system. Check
    # the depth-two small branches by TWV-EQ-103 (not used as initial data).
    z = x
    for _ in range(3):
        residual = system(name, z, False)[0]
        z = [Interval(v.mid()-dot(row, residual).mid()) for row, v in zip(y, z)]
        check(all((a-b).magnitude() < radius for a, b in zip(z, x)), 'iteration left box')
    values = system(name, z, False)[0]
    limit = unit >> 160  # require another 64 bits beyond the discovery stop
    check(max(v.magnitude() for v in values) < limit, 'independent root iteration')
    if len(z) == 2:
        ca, sa = trig(z[0]+z[1])
        cb, sb = trig(z[1]-z[0])
        c, s = trig(z[1])
        check(min(v.l for v in z) > 0 and max(v.u for v in z) < pi.l//2,
              'small positive control')
        second = cb-h.scale(2)*sb if name == 'W212' else c-h*s-one.divide(3)
        check(max((h.scale(2)*ca-sa).magnitude(), second.magnitude()) < limit,
              'depth-two analytic control')


def isolate(name, first, second, verbose=False, fresh=()):
    size = 6 if name == 'TypeI6' else int(name[1:-2])
    check(len(first) == len(second) == size, 'candidate dimension')
    center = [exact(v, 256) for v in first]
    candidates = [[exact(v, p) for v in vector] for vector, p in
                  [(second, 512), *zip(fresh, (256, 512))]]
    for exponent in range(-40, -97, -8):
        for precision in (512, 1024, 2048, 4096):
            context(precision)
            x = list(map(enclose, center))
            radius = unit >> -exponent
            check(all(v.l == v.u for v in x), 'non-dyadic center')
            try:
                for vector in candidates:
                    for a, v in zip(x, vector, strict=True):
                        check(aligned(a, enclose(v)).magnitude() <= radius, 'common box membership')
                r, jac, _ = system(name, x)
                y = inverse(jac)
                box = [v+Interval(-radius, radius) for v in x]
                _, full, mass = system(name, box)
                check(mass.l > 0, 'scaling sign')
                q, image = contraction(y, full, r, radius)
            except (ValueError, ZeroDivisionError) as exc:
                if verbose:
                    print(name, exponent, precision, 'unresolved:', exc)
                if precision == 4096 and exponent == -96:
                    raise
                continue
            cross_check(name, x, y, radius)
            print(name, 'bits', precision, 'radius exponent', exponent,
                  'q < 2^', q.bit_length()-bits, 'image < 2^', image.bit_length()-bits)
            return exponent
    raise ValueError('no common isolator')


def verify_start(x, ordinal, precision):
    # The first n-1 coordinates have at most three nearest roundings;
    # allow 256 units for the sum, wrap and trigonometric start check.
    tolerance = unit >> (precision-8)
    if ordinal:
        for v, base in zip(x[:-1], (2, 3, 5, 7, 11, 13, 17, 19, 23)):
            digits, value, place = ordinal, Fraction(0), Fraction(1)
            while digits:
                digits, digit = divmod(digits, base)
                place /= base
                value += place*digit
            check((v-pi*enclose(2*value-1)).magnitude() < tolerance, 'radical-inverse order')
    else:
        check(all(v.mid() == x[0].mid() for v in x), 'equal start')
        check(0 < sum(v.l for v in x) and 2*sum(v.u for v in x) < pi.l, 'unwrapped start')
    c, s = trig(sum(x, zero))
    check(c.l > 0 and (h.scale(2)*c-s).magnitude() < tolerance*len(x), 'start sum')
    check(all(-pi.u <= v.l <= v.u <= pi.u for v in x), 'start chart')


def norm_bounds(entries, bounds, label, scale=1):
    # Squared extrema over a box, optionally in common integer units.
    low = sum(max(a, -b, 0)**2 for a, b in entries)
    high = sum(max(-a, b)**2 for a, b in entries)
    check(0 <= bounds[0] and (bounds[0]*scale)**2 <= low and
          (bounds[1]*scale)**2 >= high, label)


def pairs(values):
    return list(zip(values[::2], values[1::2]))


def verify_frames(frames, sigma, jacobian, data):
    # Clear powers of two before the cubic products. For a polar cost c
    # in [0,1), e <= c(2-c) iff 1-sqrt(1-e) <= c.
    n = len(sigma)
    d = max(v.denominator for v in frames + sigma + jacobian)
    def integers(values):
        return [v.numerator*(d//v.denominator) for v in values]

    rows = integers(frames)
    matrices = [rows[i:i+n] for i in range(0, len(rows), n)]
    u, vt = matrices[:n], matrices[n:]
    for frame, cost, side in ((u, data[3], 'left'), (vt, data[5], 'right')):
        gram = sum((sum(a*b for a, b in zip(row, other)) - (i == j)*d*d)**2
                   for i, row in enumerate(frame) for j, other in enumerate(frame))
        check(0 <= cost < 1 and gram <= (cost*(2-cost)*d*d)**2, side+' polar cost')
    weights = integers(sigma)
    product = [sum(a*s*b for a, s, b in zip(row, weights, col))
               for row in u for col in zip(*vt)]
    defects = [(a*d*d-v, b*d*d-v) for (a, b), v in zip(pairs(integers(jacobian)), product)]
    norm_bounds(defects, data[:2], 'reconstruction cost', d**3)


def verify_linear(rows, jacobian, step, small, data):
    residual = []
    entries = iter(pairs(jacobian))
    for a, b in pairs(rows):
        for v in step:
            l, r = next(entries)
            a += (l if v >= 0 else r)*v
            b += (r if v >= 0 else l)*v
        residual.append((a, b))
    norm_bounds(residual, data[:2], 'linear residual')
    check(small[0] > 0 and 0 <= data[2]*small[1] <= data[0] and
          data[3]*small[0] >= data[1], 'step error')
    return data[2:]


def nearest(v, precision):
    # Reduced dyadic; quantize the integer numerator with ties to even.
    spacing = 1 << max(0, abs(v.numerator).bit_length()-precision)
    return Fraction(round(Fraction(v.numerator, spacing))*spacing, v.denominator)


def verify_update(point, step, attempt, precision, k, error, bound):
    scale = 1 << k
    target = [x+s/scale for x, s in zip(point, step)]
    check(attempt == [nearest(v, precision) for v in target], 'scaled trial point')
    squared = sum((a-b)**2 for a, b in zip(attempt, target))
    lo, hi = (b-e/scale for b, e in zip(bound, error))
    check(bound[0] >= 0 and max(lo, 0)**2 <= squared <= hi**2 and hi >= 0, 'update error')


def verify_rank(data, sigma):
    rec, left, right, radius, small, large, margin = data[1], data[3], data[5], data[7], data[8:10], data[10:12], data[12:14]
    check(radius >= rec+sigma[0]*(left+right+left*right), 'missing frame correction')
    for value, limits in ((sigma[-1], small), (sigma[0], large)):
        check(limits[0] <= value-radius and value+radius <= limits[1], 'singular interval')
    floor = Fraction(1, 2**32)
    check(margin[0] <= small[0]-floor*large[1] and margin[1] >= small[1]-floor*large[0],
          'conditioning floor')
    check(margin[0] > 0 or margin[1] <= 0, 'undecided rank')
    return margin[0] > 0


def compare_polynomial(name, angles, rows, jacobian):
    r, jac, _ = system(name, angles)
    for expected, reported, label in ((r, rows, 'independent rows'),
                                      (sum(map(list, jac), []), jacobian, 'independent Jacobian')):
        check(len(reported) == 2*len(expected), label)
        for i, target in enumerate(expected):
            check(reported[2*i]*unit <= target.u and target.l <= reported[2*i+1]*unit,
                  f'{label} entry {i}')


def audit(name, precision, path):
    """Stream the raw trace. Check decisions on exact serialized endpoints."""
    context(2*precision+64)
    prefix = []
    n = 6 if name == 'TypeI6' else int(name[1:-2])
    expected = 'iterate'
    step = backtracks = accepted = 0
    trial = -1
    timing = None
    sizes = {'iterate': n, 'rows': 2*n, 'jacobian': 2*n*n, 'norm': 2, 'sigma': n,
             'frames': 2*n*n, 'rank': 14, 'step': n, 'linear': 4, 'trial': n,
             'trial-rows': 2*n, 'decrease': 6, 'response': 10}
    stop = Fraction(1, 2**96)
    with path.open() as stream:
        for line in stream:
            a, b, k, event, *values = line.split()
            check(timing is None, 'after timing')
            if a == 'time':
                check(expected in ('iterate', 'end') and step == 0, 'unfinished start')
                timing = int(b)/10**9, int(k)/int(event)
                continue
            check(int(a) == len(prefix), 'start ordinal order')
            check(int(b) == step <= 64, 'update order')
            check(event == expected and event != 'end', f'expected {expected}, got {event}')
            check(int(k) == trial, 'trial order')
            check(len(values) == sizes.get(event, 0), event+' dimension')
            data = [exact(v, precision) for v in values]
            if event in ('rows', 'jacobian', 'rank', 'linear', 'trial-rows', 'decrease', 'response'):
                check(all(a <= b for a, b in pairs(data)), event+' reversed endpoints')
            if event == 'iterate':
                check(not step or data == attempt, 'accepted iterate')
                point = values
                x = data
                angles = list(map(enclose, x))
                if not step:
                    verify_start(angles, len(prefix), precision)
                expected = 'rows'
            elif event == 'rows':
                rows, expected = data, 'jacobian'
            elif event == 'jacobian':
                jacobian, expected = data, 'norm'
                if step == 0 and not prefix:
                    compare_polynomial(name, angles, rows, jacobian)
            elif event == 'norm':
                norm_bounds(pairs(rows), data, 'iterate norm')
                low, high = data
                expected = 'sigma'
                check(0 <= low <= high and (high <= stop or low > stop), 'undecided stop')
            elif event == 'sigma':
                sigma, expected = data, 'frames'
                check(sigma == sorted(sigma, reverse=True) and sigma[-1] >= 0, 'singular order')
            elif event == 'frames':
                frames, expected = data, 'rank'
            elif event == 'rank':
                verify_frames(frames, sigma, jacobian, data)
                good = verify_rank(data, sigma)
                small = data[8:10]
                expected = 'step' if good else 'condition'
            elif event == 'step':
                direction, expected = data, 'linear'
            elif event == 'linear':
                error = verify_linear(rows, jacobian, direction, small, data)
                expected = 'response' if high <= stop else 'cap' if step == 64 else 'trial'
                if expected == 'trial':
                    trial = 0
            elif event == 'trial':
                attempt, expected = data, 'trial-rows'
            elif event == 'trial-rows':
                trial_rows, expected = data, 'decrease'
            elif event == 'decrease':
                verify_update(x, direction, attempt, precision, trial, error, data[:2])
                norm_bounds(pairs(trial_rows), data[2:4], 'trial norm')
                _, _, bottom, top, lower, upper = data
                factor = 1-Fraction(1, 2**(trial+10))
                check(lower <= low*factor and upper >= high*factor, 'decrease factor')
                if x == attempt:
                    expected = 'unchanged'
                else:
                    check(top < lower or bottom >= upper, 'undecided decrease')
                    expected = 'accepted' if top < lower else 'backtrack'
            elif event == 'accepted':
                expected, trial = 'iterate', -1
                accepted += 1
                step += 1
            elif event == 'backtrack':
                backtracks += 1
                trial += 1
                expected = 'trial' if trial <= 16 else 'stagnation'
            elif event == 'response':
                check(data[0] > 0 or data[1] < 0, 'scaling sign')
                expected = 'candidate' if data[0] > 0 else 'negative'
                compare_polynomial(name, angles, rows, jacobian)
            elif event in DISPOSITIONS:
                prefix.append(event)
                step, trial = 0, -1
                expected = 'end' if event == 'candidate' else 'iterate'
    check(timing and prefix, 'incomplete trace')
    if name == 'W440':
        check(backtracks > 0, 'missing backtracking witness')
    print(name, precision, 'starts', len(prefix), 'updates', accepted, 'backtracks', backtracks,
          'wall, CPU seconds', timing)
    return prefix, point if prefix[-1] == 'candidate' else None


def paired(name, first, second, stored, regenerate=False):
    prefix, x = first
    other, z = second
    check(prefix == other, '256/512 disposition mismatch')
    check(prefix == stored['prefix'], 'changed prefix')
    if x is None:
        check(len(prefix) == 256 and z is None, 'incomplete exhaustion')
        return False
    if regenerate:
        check(x == stored['center'] and z == stored['replay'], 'changed replay evidence')
    check(isolate(name, stored['center'], stored['replay'], True, (x, z)) == stored['exponent'],
          'changed isolator')
    return True


def replay(probe, name, precision, directory):
    path = directory / f'{name}-{precision}.trace'
    with path.open('w') as out:
        process = subprocess.run([probe, str(precision), str(CLASSES.index(name))], stdout=out)
    result = audit(name, precision, path)
    check(process.returncode == (3 if result[1] is None else 0), 'replay exit status')
    return result


def pinned(path):
    data = json.loads(path.read_text())
    # Pin identity AND evidence independently of fresh last-bit variation.
    check(hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest() ==
          'c4641129b86e3ff4091a326443e0cc71d6efa18d5c7c120ff76adaea4f62d5a6',
          'changed v1 record')
    check(data['version'] == VERSION and data['conventions'] == CONVENTIONS, 'v1 conventions')
    check(set(data['classes']) == set(CLASSES), 'nine classes required')
    return data['classes']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('--probe', type=Path)
    parser.add_argument('--long', action='store_true')
    parser.add_argument('--exact-regeneration', action='store_true',
                        help='require both original vectors in the generating environment')
    args = parser.parse_args()
    if (args.long or args.exact_regeneration) and not args.probe:
        parser.error('fresh replay needs --probe')
    records = pinned(args.records)
    reproduced = {}
    for name in CLASSES:
        record = records[name]
        prefix = record['prefix']
        check(1 <= len(prefix) <= 256 and set(prefix) <= DISPOSITIONS and
              'candidate' not in prefix[:-1], 'invalid decisive prefix')
        if not args.probe:
            if name == 'W1092':
                check(len(prefix) == 256 and 'candidate' not in prefix and set(record) == {'prefix'},
                      'unreviewed depth-ten branch')
                print(name, 'v1 exhausted; extended promotion unresolved')
            else:
                check(prefix[-1] == 'candidate', 'missing isolator')
                check(isolate(name, record['center'], record['replay']) == record['exponent'],
                      'first certified radius')
        elif args.long or name in ('W220', 'W440'):
            start, cpu = time.monotonic(), time.process_time()
            directory = Path('discovery-long' if args.long else 'discovery-default')
            directory.mkdir(exist_ok=True)
            results = [replay(args.probe, name, p, directory) for p in (256, 512)]
            reproduced[name] = paired(name, *results, record, args.exact_regeneration)
            print(name, 'total wall', time.monotonic()-start, 'checker CPU', time.process_time()-cpu)
    if args.probe:
        required = CLASSES if args.long else ('W220', 'W440')
        check(reproduced == {name: name != 'W1092' for name in required},
              'unexpected v1 outcome; review required')


if __name__ == '__main__':
    main()
