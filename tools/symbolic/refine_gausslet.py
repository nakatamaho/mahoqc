#!/usr/bin/env python3
"""G0 B, numerical intervals, not symbolic proof. TWV-EQ-001/003 ->
TWV-EQ-004/105, docs/derivations/gausslet/gausslet.md. Real angles,
finite depth, positive mass, infinite integer lattice. No C++ data enter
reference iteration, analysis, or classification of first failures.
"""
import argparse
from fractions import Fraction as F
import math
from pathlib import Path
import resource
import subprocess
import time

import isolate_gausslet as iso
from isolate_gausslet import Interval, check, nearest


def cpu():
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + children.ru_utime + children.ru_stime


def power(k):
    return F(2)**k


def encode(v):
    return f'{v.numerator:b}p{1-v.denominator.bit_length()}'


def decode(s, p):
    mantissa, exponent = s.split('p')
    v = int(mantissa, 2)*power(int(exponent))
    check(nearest(v, p) == v, 'probe precision')
    return v


class Trace:
    def __init__(self, probe, p, args, data):
        self.p = p
        run = subprocess.run([probe, str(p), *map(str, args)], check=True, text=True,
                             input=' '.join(map(encode, data)), stdout=subprocess.PIPE)
        self.lines = [line.split() for line in run.stdout.splitlines()][::-1]

    def take(self, event, n, *indices):
        row = self.lines.pop()
        check(row[:-n] == [event, *map(str, indices)], f'{event} inventory {indices}')
        return [decode(s, self.p) for s in row[-n:]]

    def next(self, event):
        return self.lines and self.lines[-1][0] == event

    def bank(self, n, *origin):
        return [[self.take('tangent' if k else 'column', 6*n-(0 if h else 3), *origin)
                 for h in range(3)] for k in range(n+1)]


def mid(v):
    return F(v.mid(), iso.unit)


def cost(v, x):
    return max(x-F(v.l, iso.unit), F(v.u, iso.unit)-x)


def reference(name, center, radius, bits):
    # Polynomial analysis; re-establish strict inclusion at this grid,
    # then bound the last fixed-inverse iterate rather than trusting its digits.
    iso.context(bits)
    x = list(map(iso.enclose, center))
    r, jac, _ = iso.system(name, x)
    y = iso.inverse(jac)
    width = int(radius*iso.unit)
    _, full, mass = iso.system(name, [t+Interval(-width, width) for t in x])
    check(mass.l > 0, 'positive mass')
    q, _ = iso.contraction(y, full, r, width)
    z = x
    # Reserve 80 grid places in bits for conditioning and enclosure growth.
    for _ in range(32):
        shift = [iso.dot(row, r) for row in y]
        if max(d.magnitude() for d in shift) < 2**78:
            break
        z = [Interval(t.mid()-d.mid()) for t, d in zip(z, shift)]
        check(all((a-b).magnitude() <= width for a, b in zip(x, z)), 'reference box')
        r = iso.system(name, z, False)[0]
    err = max(iso.dot(row, r).magnitude() for row in y)
    bound = math.ceil(F(err*iso.unit, iso.unit-q))
    check(bound < 2**80, 'reference precision loss')
    return [v+Interval(-bound, bound) for v in z]


def pullback(angles, tangents=True):
    # Three output functionals suffice by translation. Pull them through
    # transposed layers on a zero-padded ring. Replace one rotation by its
    # derivative, including the zero derivative of the odd projector.
    n = len(angles)
    length = 12*n+3
    rotations = list(map(iso.trig, angles))
    banks = []
    for derivative in range(-1, n if tangents else 0):
        rows = []
        for residue in range(3):
            row = [iso.zero]*length
            row[residue] = iso.one
            for k in reversed(range(n)):
                c, s = rotations[k]
                if k == derivative:
                    c, s = -s, c
                for j in range(0, length, 3):
                    u, v, w = row[j-1], row[j], row[j+1]
                    even = (u+w)*iso.h
                    odd = iso.zero if k == derivative else (u-w).divide(2)
                    pair = iso.h*(c*even-s*v)
                    row[j-1], row[j], row[j+1] = pair+odd, s*even+c*v, pair-odd
                if k:
                    row[1::3], row[2::3] = row[2::3], row[1::3]
            rows.append(row)
        columns = [[], [], []]
        for j in range(2-3*n, 3*n+2):
            row = rows[j % 3]
            i = -3*(j//3)
            if j <= 3*n-2:
                columns[0].append(row[i])
            columns[1].append(iso.h*(row[i+1]+row[i+2]))
            columns[2].append(iso.h*(row[i+1]-row[i+2]))
        banks.append(columns)
    return banks


def flatten(bank):
    return [x for columns in bank for col in columns for x in col]


def product(row, intervals):
    lo = hi = 0
    for x, (a, b) in zip(row, intervals, strict=True):
        check(a <= b, 'reversed bounds')
        lo += min(x*a, x*b)
        hi += max(x*a, x*b)
    return lo, hi


def jacobian_derivatives(name, center):
    # TWV-EQ-001: half the opposite quarter-turn difference differentiates
    # any first harmonic exactly, killing the constant odd projector.
    x = list(map(iso.enclose, center))
    quarter = iso.pi.divide(2)
    for k, angle in enumerate(x):
        plus, minus = (iso.system(name, x[:k]+[angle+d]+x[k+1:])[1]
                       for d in (quarter, -quarter))
        yield [[(a-b).divide(2) for a, b in zip(u, v)] for u, v in zip(plus, minus)]


def full_box_bound(y, jac, derivatives, radius):
    # Taylor bound in docs/design/gausslet.md: each differentiated layer
    # has norm <= 1; scaled weights have norm <= sqrt(6N).
    n = len(y)
    remainder = F(math.isqrt(6*n*iso.unit**2)+1, iso.unit)*(n*radius)**2/2
    bound = 0
    for i, row in enumerate(y):
        weights = list(map(iso.enclose, row))
        defect = sum(((iso.one if i == j else iso.zero)-iso.dot(weights, col)).magnitude()
                     for j, col in enumerate(zip(*jac)))
        variation = sum(iso.dot(weights, col).magnitude()
                        for derivative in derivatives for col in zip(*derivative))
        bound = max(bound, (defect+radius*variation)/iso.unit + n*sum(map(abs, row))*remainder)
    return bound


def endpoints(values):
    return [F(x, iso.unit) for v in values for x in (v.l, v.u)]


def solve_trace(t, system):
    residual, jac, _ = system
    n = len(residual)
    sigma = t.take('sigma', n)
    check(sigma == sorted(sigma, reverse=True) and sigma[-1] > 0, 'guard spectrum')
    frames = t.take('frames', 2*n*n)
    rank = t.take('rank', 14)
    matrix = endpoints(v for row in jac for v in row)
    iso.verify_frames(frames, sigma, matrix, rank)
    check(iso.verify_rank(rank, sigma), 'guard conditioning')
    step = t.take('step', n)
    iso.verify_linear(endpoints(residual), matrix, step, rank[8:10], t.take('linear', 4))
    return step, sigma


def guarded(probe, name, center, exponent, p, base, derivatives):
    n = len(center)
    bits = max(256, 2*p)
    t = Trace(probe, bits, (n, iso.CLASSES.index(name), exponent, 'guard', p), center)
    step, _ = solve_trace(t, base)
    entries = t.take('inverse', n*n)
    y = [entries[i:i+n] for i in range(0, n*n, n)]
    jac = iso.pairs(t.take('box-jacobian', 2*n*n))
    q, = t.take('contraction', 1)
    check(0 <= q < 1, 'contraction')
    defects = []
    for i, row in enumerate(y):
        defect = 0
        for j in range(n):
            a, b = product(row, jac[j::n])
            defect += max((i == j)-a, b-(i == j))
        check(defect <= q, 'contraction row sum')
        defects.append(defect)
    independent = full_box_bound(y, base[1], derivatives, power(exponent))
    check(independent <= q, 'full-box contraction')
    previous = None
    updates = 0
    while True:
        point = t.take('point', n)
        check(max(abs(x-c) for x, c in zip(point, center)) <= power(exponent), 'pinned box')
        if previous is None:
            check(point == center, 'unwrapped center')
        else:
            check(point == [nearest(x+d, bits) for x, d in zip(previous, step)], 'Newton step')
        r = t.take('residual', 2*n)
        system = base if previous is None else iso.system(name, list(map(iso.enclose, point)))
        expected = system[0]
        for v, (a, b) in zip(expected, iso.pairs(r)):
            check(a*iso.unit <= v.l <= v.u <= b*iso.unit, 'refined residual enclosure')
        norm, distance = t.take('distance', 2)
        for row, defect in zip(y, defects):
            a, b = product(row, iso.pairs(r))
            check(max(-a, b) <= norm, 'fixed inverse application')
            if previous is None:
                check(max(-a, b) < (1-max(defect, independent))*power(exponent), 'strict inclusion')
        check(distance*(1-q) >= norm, 'fixed-point distance denominator')
        check(previous is None or distance < last, 'distance decrease')
        if distance <= power(-p-48):
            break
        if previous is not None:
            step, _ = solve_trace(t, system)
        previous, last = point, distance
        updates += 1
        check(updates <= 32, 'guard update cap')
    _, sigma = solve_trace(t, system)
    condition = sigma[0]/sigma[-1]
    radii = t.take('bounds', 3)
    check(radii[0] == distance and t.take('angles', n) == point, 'final distance and point')
    residual = t.take('returned-residual', n)
    errors = t.take('returned-radius', n)
    check(t.take('returned-sigma', n) == sigma, 'returned spectrum')
    for v, x, error in zip(expected, residual, errors):
        check(cost(v, x) <= error, 'returned residual enclosure')
    bank = t.bank(n, 2-3*n)
    check(not t.lines, 'unexpected guard output')
    print(name, 'p', p, 'work', bits, 'updates', updates, 'distance', float(distance),
          'tap/tangent', *map(float, radii[1:]), 'condition', float(condition))
    return point, bank, radii


def sum_row(col, first, m, alt, shift):
    return sum((v.scale((-1 if alt and j % 2 else 1)*(2*j-shift)**m)
                for j, v in enumerate(col, first)), iso.zero).divide(2**m)


def diagnostics(t, columns, low, high, unit, budget, report):
    n = (len(columns[0])+3)//6
    first = 2-3*n
    root = math.isqrt(3*iso.unit**2)
    radical = Interval(root, root+1)
    sqrt3, = t.take('sqrt3', 1)
    check(cost(radical, sqrt3) <= 2*unit, 'square root')
    rows = {}
    status = {'zero': [], 'nonzero': [], 'unresolved': []}
    for h, col in enumerate(columns):
        for alt, count in enumerate((low+2 if h else 2*low+1, high+2)):
            for m in range(count):
                key = h, alt, m
                centered, raw = t.take('row', 2, *key)
                # Fourier derivatives at pi, apart from the common (-i)^m.
                unshifted = sum_row(col, first, m, alt, 0)
                # Translate uncentered derivatives by the binomial formula.
                shift = -3 if h else 0
                value = sum((sum_row(col, first, k, alt, 0).scale(
                    math.comb(m, k)*shift**(m-k)).divide(2**(m-k))
                    for k in range(m+1)), iso.zero)
                rows[key] = value
                scale = (3*n)**m
                budget(value, centered, scale, f'centered row {key}')
                budget(unshifted, raw, scale, f'raw row {key}')
                forced = (m + (h == 2) + (alt and h != 0)) % 2
                required = (alt and m < high and (h == 0 or (high == 3 and h == 1))) or (
                    not alt and (m < low if h else 0 < m < 2*low))
                # TWV-EQ-105 at pi forces the even centered difference
                # coefficients below order six after the constant (Type I).
                if forced or required or (high == 3 and alt and h == 2 and m in (2, 4)):
                    check(value.l <= 0 <= value.u, f'zero row {key}')
                    status['zero'].append(key)
                elif max(value.l, -value.u) > 8*(value.u-value.l):
                    status['nonzero'].append(key)
                    if max(value.l, -value.u) > 128*unit*scale*iso.unit:
                        check(centered != 0, f'next nonautomatic row {key}')
                else:
                    status['unresolved'].append(key)
    for h, degree in enumerate((high + high % 2, 3 if high == 3 else 1, 0)):
        check((h, 1, degree) in status['nonzero'], f'first Nyquist failure {h}')
    mass = rows[0, 0, 0]
    check(mass.l > 0 and mass.l <= radical.u and radical.l <= mass.u, 'positive scaling mass')
    for m in range(low, low+2):
        check((1+m % 2, 0, m) in status['nonzero'], 'unresolved leading detail')
    # TWV-EQ-004: collect by coarse site, not by a tap's residue.
    failures = []
    for origin in (0, 1):
        for residue in range(3):
            for m in range(low+1):
                actual, = t.take('polynomial', 1, origin, residue, m)
                projected = iso.zero
                for j in range(-n-1, n+2):
                    index = residue-3*j-first
                    if 0 <= index < len(columns[0]):
                        projected += columns[0][index].scale((3*j-origin)**m)
                projected *= radical
                budget(projected, actual, (6*n)**m, 'monomial residue')
                defect = projected-iso.one.scale((residue-origin)**m)
                # At residue zero an odd leading power cancels by reflection;
                # translating the origin adds only guaranteed lower powers.
                if m < low or (low % 2 and residue == 0):
                    check(defect.l <= 0 <= defect.u, 'polynomial guarantee')
                else:
                    check(max(defect.l, -defect.u) > 8*(defect.u-defect.l), 'first lost degree')
                    failures.append((origin, residue))
    # TWV-EQ-105: compare coefficients after clearing both factorials.
    even = rows[0, 0, 2*low]
    energy = sum((rows[h, 0, low]*rows[h, 0, low] for h in (1, 2)), iso.zero)
    balance = (radical*even).scale(2*(-1)**low) + energy.scale(math.comb(2*low, low))
    check(balance.l <= 0 <= balance.u and (0, 0, 2*low) in status['nonzero'], 'doubled order')
    predicted, = t.take('even', 1)
    budget(even, predicted, (3*n)**(2*low), 'squared leading details')
    if report:
        print('centered rows (channel, alternating, degree)', status, 'lost degree', low,
              'resolved at', failures)


def strides(columns, budget):
    for h, left in enumerate(columns):
        for k, right in enumerate(columns):
            for shift in range(-len(right)//3, len(left)//3+1):
                dot = sum(x*right[i-3*shift] for i, x in enumerate(left)
                          if 0 <= i-3*shift < len(right))
                budget(iso.one if h == k and not shift else iso.zero, dot, 1, 'stride')


def native(t, center, angles, reference_bank, low, high, budget, unit):
    p = t.p
    expected = [nearest(nearest(center[0], p)+power(-8), p), nearest(center[1], p)]
    conditions = []
    while t.next('native'):
        point = t.take('native', 2)
        check(point == expected, 'first-angle displacement' if not conditions else 'native update')
        trig = [iso.h.scale(2)] + [v for x in point for v in iso.trig(iso.enclose(x))]
        for v, x in zip(trig, t.take('elementary', 5)):
            budget(v, x, 1, 'native elementary call')
        large, small = t.take('sigma', 2)
        check(large >= small > 0, 'native spectrum')
        conditions.append(large/small)
        step = t.take('step', 2)
        r, jac, _ = iso.system('W212' if high else 'W220', list(map(iso.enclose, point)))
        # Check the singular pair by invariants, including the repeated
        # singular value case where separate eigenvectors are not unique.
        a, b, c, d = [mid(x) for row in jac for x in row]
        check(abs(a*a+b*b+c*c+d*d-large*large-small*small) <= 128*unit and
              abs(abs(a*d-b*c)-large*small) <= 128*unit, 'native singular invariants')
        for v, row in zip(r, jac):
            check((v+iso.dot(row, list(map(iso.enclose, step)))).magnitude() <= 128*unit*iso.unit,
                  'native Newton equation')
        expected = [nearest(x+d, p) for x, d in zip(point, step)]
    check(1 < len(conditions) <= 33, 'native correction count')
    for v, x in zip(angles, point):
        budget(v, x, 1, 'native angle')
    delivered = t.bank(2)
    for v, x in zip(flatten(reference_bank), flatten(delivered)):
        budget(v, x, 1, 'native columns and tangents')
    strides(delivered[0], budget)
    diagnostics(t, reference_bank[0], low, high, unit, budget, False)
    print('native', p, 'updates', len(conditions)-1, 'condition first/final',
          float(conditions[0]), float(conditions[-1]))


def verify(probe, name, record, precisions):
    start, clock = time.monotonic(), cpu()
    exponent = record['exponent']
    check(iso.isolate(name, record['center'], record['replay']) == exponent, 'pinned certificate')
    center = [iso.exact(s, 256) for s in record['center']]
    n = len(center)
    low, high = (3, 3) if name == 'TypeI6' else map(int, name[-2:])
    bits = max(512, 2*max(precisions)+64)
    coarse = reference(name, center, power(exponent), bits)
    angles = reference(name, center, power(exponent), 2*bits)
    check(all(a.l << bits <= b.u and b.l <= a.u << bits for a, b in zip(coarse, angles)),
          'doubled reference')
    bank = pullback(angles)
    refs = angles+flatten(bank)
    if 256 in precisions:
        base = iso.system(name, list(map(iso.enclose, center)))
        derivatives = list(jacobian_derivatives(name, center))
    for p in precisions:
        unit = power(-p)
        if 256 in precisions:
            point, work, radii = guarded(probe, name, center, exponent, p, base, derivatives)
            data = point+flatten(work)
            costs = [radii[0]]*n+[radii[1]]*(18*n-3)+[radii[2]]*(n*(18*n-3))
            for v, x, radius in zip(refs, data, costs, strict=True):
                check(cost(v, x) <= radius <= unit, 'propagated preparation')
        else:
            data = list(map(mid, refs))
        whole = [F(round(x)) for x in data[:n]]
        fractional = [nearest(x-i, p) for x, i in zip(data, whole)]
        rounded = [nearest(x, p) for x in data[n:]]
        single = max(cost(v, nearest(x, p)) for v, x in zip(angles, data))/unit
        print(name, 'p', p, 'single-scalar angle max u', float(single))
        t = Trace(probe, p, (n, low, high, 'consume', 0),
                  whole+fractional+rounded+[nearest(x, p) for x in center])
        check(t.take('whole', n) == whole and t.take('remainder', n) == fractional,
              'split unwrapped lift')
        point = [a+b for a, b in zip(whole, fractional)]
        delivered = t.bank(n)
        maximum = F(0)

        def budget(v, actual, scale, label):
            nonlocal maximum
            check(v.u-v.l < 64*unit*scale*iso.unit, label+' reference')
            error = cost(v, actual)/(scale*unit)
            check(error <= 128, f'{label}: {float(error)}u')
            maximum = max(maximum, error)

        output = point+flatten(delivered)
        for v, x in zip(refs, output, strict=True):
            budget(v, x, 1, 'guarded column or tangent')
        check(output[n:] == rounded, 'dyadic transfer')
        strides(delivered[0], budget)
        diagnostics(t, bank[0], low, high, unit, budget, p == max(precisions))
        print(name, 'p', p, 'guarded max u', float(maximum))
        if n == 2:
            native(t, center, angles, bank, low, high, budget, unit)
            print(name, 'p', p, 'including native max u', float(maximum))
        check(not t.lines, 'unexpected consumer output')
    print(name, 'wall', time.monotonic()-start, 'CPU', cpu()-clock)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('probe', type=Path)
    parser.add_argument('--precisions', type=int, nargs='+', required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--bank', choices=('W220', 'W212', 'W432'))
    mode.add_argument('--long', action='store_true')
    args = parser.parse_args()
    records = iso.pinned(args.records)
    names = [name for name in iso.CLASSES if name != 'W1092'] if args.long else [args.bank]
    for name in names:
        verify(args.probe, name, records[name], args.precisions)


if __name__ == '__main__':
    main()
