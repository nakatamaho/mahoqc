#!/usr/bin/env python3
"""Energies of two electrons and point nuclei without orbitals: own reference programs, all upper values.

Equations: GCL-EQ-107 to GCL-EQ-109 of docs/derivations/gausslet/gausslet-cc.md. Rules and settings:
docs/verification/gausslet-cc.md, check 4 and "Settings of part C". Hartree and bohr. No symbolic proof.

  distances  He: functions exp(-zeta s) s^l t^(2m) u^n of the three distances with l + 2m + n <= --order,
             with 50 digits and the best zeta, and the condition of their normalized overlap. Needs mpmath
  gaussians  He or H2 at 1.4 bohr: correlated Gaussians, summed over the exchange of the electrons and,
             for H2, the reflection. Growing sets, one inside of the next one; parameters from random
             trials, one function after the other. Needs NumPy, and mpmath for the last energy
  small      both programs for He in small sets, elements in both arithmetics. Exit status 77 without
             NumPy or mpmath

`gaussians` writes its state to --state after each round and goes on from there when it is started again
with the same words. Its time is counted over all starts and holds for the growth of a set too: if a set is
not reached in its time, the run ends with "reached": false and has no result for check 4. At the end the
state has the functions and the vector of the last energy, whose 30 digits are outside of that time.
"""
import argparse
import itertools
import json
import math
import os
import resource
import tempfile
import time
from functools import lru_cache
from pathlib import Path

try:
    import mpmath as mp
    import numpy as np
except ModuleNotFoundError as error:
    print(f'no {error.name}')
    raise SystemExit(77) from None

DIGITS, FINAL_DIGITS = 50, 30
QUIET = 1e-7  # hartree: end of the variation, three rounds together
SYSTEMS = {'He': [('2', '0')], 'H2': [('1', '-0.7'), ('1', '0.7')]}  # charges and places, exact decimals


def check(good, message):
    if not good:
        raise SystemExit(f'two-electron-reference: {message}')


def nuclei(system, number=float):
    return [(number(z), number(r)) for z, r in SYSTEMS[system]]


def repulsion(system, number=float):
    places = nuclei(system, number)
    return sum((z*y/abs(r-q) for k, (z, r) in enumerate(places) for y, q in places[:k]), number(0))


# Functions of three distances -------------------------------------------------------------------------

@lru_cache(None)
def moment(a, b, c):
    """GCL-EQ-107 with 2 zeta = 2."""
    return mp.factorial(a+b+c+2)/((b+1)*(b+c+2)*mp.mpf(2)**(a+b+c+3))


def integral(f, g, weight):
    """Sum over the products of the monomials of f, g and the weight, each a list of (powers, factor)."""
    return mp.fsum(x*y*w*moment(a[0]+b[0]+c[0], a[1]+b[1]+c[1], a[2]+b[2]+c[2])
                   for a, x in f for b, y in g for c, w in weight)


def derivative(f, axis):
    """Of exp(-s) times a monomial in s, t, u."""
    lower = [([p-(k == axis) for k, p in enumerate(f)], f[axis])] if f[axis] else []
    return lower+([(list(f), -1)] if axis == 0 else [])


# GCL-TR-007: volume element, and the factors of the two mixed products of derivatives.
VOLUME = [((2, 0, 1), 1), ((0, 2, 1), -1)]
MIXED_S = [((1, 0, 2), 1), ((1, 2, 0), -1)]
MIXED_T = [((2, 1, 0), 1), ((0, 1, 2), -1)]


def eliminated(m):
    """L D L^T of a symmetric matrix given by its lower rows: L below the diagonal by rows and by columns,
    and D."""
    rows, scaled, pivots, size = [], [], [], len(m)
    for i in range(size):
        row, times = [], []
        for j in range(i+1):
            x = m[i][j]-mp.fdot(row[:j], scaled[j] if j < i else times)
            if j == i:
                pivots.append(x)
            else:
                times.append(x)
                row.append(x/pivots[j])
        rows.append(row)
        scaled.append(times)
    return rows, [[rows[k][i] for k in range(i+1, size)] for i in range(size)], pivots


def solution(factors, right):
    rows, columns, pivots = factors
    y = []
    for i, b in enumerate(right):
        y.append(b-mp.fdot(rows[i], y))
    y = [b/p for b, p in zip(y, pivots)]
    for i in reversed(range(len(y))):
        y[i] -= mp.fdot(columns[i], y[i+1:])
    return y


def symmetric(m, x):
    """Product with a symmetric matrix given by its lower rows."""
    size = len(x)
    return [mp.fdot(m[i], x[:i+1])+mp.fdot((m[k][i] for k in range(i+1, size)), x[i+1:])
            for i in range(size)]


def condition_of(s):
    """Condition of the overlap of the normalized functions, by powers of the matrix and of its inverse."""
    norm, size = [1/mp.sqrt(row[-1]) for row in s], len(s)
    s = [[x*norm[i]*norm[j] for j, x in enumerate(row)] for i, row in enumerate(s)]
    factors, result = eliminated(s), mp.mpf(1)
    check(min(factors[2]) > 0, 'the overlap is not positive')
    for action in (lambda x: symmetric(s, x)), (lambda x: solution(factors, x)):
        x, before = [mp.mpf(1)/(i+1) for i in range(size)], mp.mpf(0)
        for _ in range(500):
            y = action(x)
            now = mp.sqrt(mp.fdot(y, y)/mp.fdot(x, x))
            x = [b/now for b in y]
            if abs(now-before) < now*mp.mpf(10)**-6:
                break
            before = now
        else:
            raise SystemExit('two-electron-reference: no condition of the overlap')
        result *= now
    return result


def distances(order, charge=2):
    mp.mp.dps = DIGITS
    functions = [(l, 2*m, n) for l in range(order+1) for m in range(order//2+1) for n in range(order+1)
                 if l+2*m+n <= order]
    potential = [((1, 0, 1), -4*charge), ((2, 0, 0), 1), ((0, 2, 0), -1)]
    size, slopes = len(functions), [[derivative(f, k) for k in range(3)] for f in functions]
    s, t, v = ([[None]*size for _ in range(size)] for _ in range(3))
    for i, f in enumerate(functions):
        for j, g in enumerate(functions[:i+1]):
            a, b, f_one, g_one = slopes[i], slopes[j], [(f, 1)], [(g, 1)]
            s[i][j] = integral(f_one, g_one, VOLUME)
            v[i][j] = integral(f_one, g_one, potential)
            t[i][j] = sum(integral(a[k], b[k], VOLUME) for k in range(3)) + \
                integral(a[2], b[0], MIXED_S)+integral(a[0], b[2], MIXED_S) + \
                integral(a[2], b[1], MIXED_T)+integral(a[1], b[2], MIXED_T)
    below = mp.mpf('-2.91')  # below the lowest eigenvalue of He, tested by the signs of the elimination

    def lowest(zeta):
        """Lowest eigenvalue by inverse iteration with one elimination L D L^T."""
        h = [[zeta*zeta*t[i][j]+zeta*v[i][j] for j in range(i+1)] for i in range(size)]
        factors = eliminated([[x-below*y for x, y in zip(*both)] for both in zip(h, s)])
        check(min(factors[2]) > 0, 'the shift is not below the lowest eigenvalue')
        x, value = [mp.mpf(1)]+[mp.mpf(0)]*(size-1), None
        for _ in range(60):
            y = solution(factors, symmetric(s, x))
            norm = mp.fdot(y, symmetric(s, y))
            now = mp.fdot(y, symmetric(h, y))/norm
            x = [b/mp.sqrt(norm) for b in y]
            if value is not None and abs(now-value) < mp.mpf(10)**-25:
                return now
            value = now
        raise SystemExit('two-electron-reference: the inverse iteration does not converge')
    # Golden section for zeta.
    ratio = (mp.sqrt(5)-1)/2
    a, b = mp.mpf('1.5'), mp.mpf(3)
    x, y = b-ratio*(b-a), a+ratio*(b-a)
    at_x, at_y = lowest(x), lowest(y)
    while b-a > mp.mpf('0.001'):
        if at_x < at_y:
            b, y, at_y = y, x, at_x
            x = b-ratio*(b-a)
            at_x = lowest(x)
        else:
            a, x, at_x = x, y, at_y
            y = a+ratio*(b-a)
            at_y = lowest(y)
    energy, zeta = min((at_x, x), (at_y, y))
    # The scale zeta drops out of the normalized functions.
    return {'functions': size, 'zeta': float(zeta), 'energy': mp.nstr(energy, 20),
            'condition': float(condition_of([row[:i+1] for i, row in enumerate(s)]))}


# Correlated Gaussians --------------------------------------------------------------------------------

STEP = 1/16
NODES = np.arange(0, 6+STEP, STEP)


def taylor():
    """Taylor coefficients of erf at the nodes, by the recursion of the Hermite polynomials."""
    before, now = np.zeros_like(NODES), 2/math.sqrt(math.pi)*np.exp(-NODES**2)
    rows = [np.array([math.erf(x) for x in NODES])]
    for k in range(1, 11):
        rows.append(now/math.factorial(k))
        before, now = now, -2*NODES*now-2*(k-1)*before
    return np.array(rows)


TAYLOR = taylor()


def inverse_distance(variance, distance):
    """Mean of 1/r of GCL-EQ-109: erf(d/sqrt(sigma))/d, and its limit for d = 0."""
    root = np.sqrt(variance)
    x = np.abs(distance)/root
    near = np.minimum(x, 6)
    node = np.rint(near/STEP).astype(int)
    h, result = near-NODES[node], TAYLOR[-1][node]
    for row in TAYLOR[-2::-1]:
        result = result*h+row[node]
    small = x < 1e-8
    return np.where(small, 2/math.sqrt(math.pi), result/np.where(small, 1, x))/root


def images(q, system):
    """Exchange of the electrons and reflection of the molecule: rows a, b, c, A, B."""
    swapped = q[:, [1, 0, 2, 4, 3]]
    if system == 'He':
        return [q, swapped]
    return [q, swapped, q*[1, 1, 1, -1, -1], swapped*[1, 1, 1, -1, -1]]


def element(p, q, places, exp, inverse):
    """Overlap and energy of two single Gaussians, GCL-EQ-108 and GCL-EQ-109 without the factor pi^3,
    for numbers or arrays."""
    (a, b, c, A, B), (e, f, g, E, F) = p, q
    n, n_other = ((a+c, -c), (-c, b+c)), ((e+g, -g), (-g, f+g))
    v, w = (a*A, b*B), (e*E, f*F)
    m = [[n[i][j]+n_other[i][j] for j in (0, 1)] for i in (0, 1)]
    det = m[0][0]*m[1][1]-m[0][1]*m[1][0]
    inv = ((m[1][1]/det, -m[0][1]/det), (-m[1][0]/det, m[0][0]/det))
    total = v[0]+w[0], v[1]+w[1]
    mu = [inv[i][0]*total[0]+inv[i][1]*total[1] for i in (0, 1)]
    overlap = exp(total[0]*mu[0]+total[1]*mu[1]-a*A*A-b*B*B-e*E*E-f*F*F)/(det*det**0.5)
    kinetic = 0
    for i in (0, 1):
        trace = sum(n[i][j]*inv[j][k]*n_other[k][i] for j in (0, 1) for k in (0, 1))
        one = n[i][0]*mu[0]+n[i][1]*mu[1]-v[i]
        two = n_other[i][0]*mu[0]+n_other[i][1]*mu[1]-w[i]
        kinetic = kinetic+3*trace+2*one*two
    energy = kinetic+inverse(inv[0][0]+inv[1][1]-2*inv[0][1], mu[0]-mu[1])
    for charge, place in places:
        energy = energy-charge*(inverse(inv[0][0], mu[0]-place)+inverse(inv[1][1], mu[1]-place))
    return overlap, overlap*energy


def matrices(p, q, system):
    s = h = 0
    left = [x[:, None] for x in p.T]
    for image in images(q, system):
        one, two = element(left, [x[None] for x in image.T], nuclei(system), np.exp, inverse_distance)
        s, h = s+one, h+two
    return s, h


def own(p, system):
    """Diagonal elements."""
    s = h = 0
    for image in images(p, system):
        one, two = element(p.T, image.T, nuclei(system), np.exp, inverse_distance)
        s, h = s+one, h+two
    return s, h


def solved(b, system):
    """Eigenvalues, vectors for the functions as they are, and condition of the overlap of the normalized
    functions."""
    s, h = matrices(b, b, system)
    norm = 1/np.sqrt(np.diag(s))
    s, h = (m*norm*norm[:, None] for m in (s, h))
    half = np.linalg.inv(np.linalg.cholesky((s+s.T)/2))
    e, x = np.linalg.eigh(half@((h+h.T)/2)@half.T)
    values = np.linalg.eigvalsh((s+s.T)/2)
    return e, (half.T@x)*norm[:, None], float(values[-1]/values[0])


def reduced(s, h, keep):
    s, h = s[np.ix_(keep, keep)], h[np.ix_(keep, keep)]
    norm = 1/np.sqrt(np.diag(s))
    half = np.linalg.inv(np.linalg.cholesky(s*norm*norm[:, None]))
    e, x = np.linalg.eigh(half@(h*norm*norm[:, None])@half.T)
    return e, (half.T@x)*norm[:, None]


def with_one_more(p, b, e, x, system):
    """Lowest energy of the functions b, whose eigenvalues and vectors are given, with each of the trial
    functions p: the lowest root of the secular equation, by bisection."""
    s_own, h_own = own(p, system)
    s, h = matrices(p, b, system)
    norm = 1/np.sqrt(s_own)
    s, h = (s*norm[:, None])@x, (h*norm[:, None])@x
    rest = 1-np.sum(s*s, axis=1)
    good = rest > 1e-7  # nearly dependent functions are not used
    rest = np.where(good, rest, 1)
    coupling = (h-s*e)**2/rest[:, None]
    level = (h_own*norm*norm-2*np.sum(s*h, axis=1)+np.sum(s*s*e, axis=1))/rest
    low, high = np.full(len(p), e[0]-1), np.full(len(p), e[0])
    for _ in range(48):
        middle = (low+high)/2
        above = middle-level-np.sum(coupling/(middle[:, None]-e-1e-300), axis=1) > 0
        low, high = np.where(above, low, middle), np.where(above, middle, high)
    return np.where(good, high, np.inf)


def trials(random, count, system, near=None):
    """Random functions, or changes of a given one."""
    if near is not None:
        x = np.repeat(near[None], count, 0)
        x[:, :3] *= np.exp(random.normal(0, 0.35, (count, 3))*random.integers(0, 2, (count, 3)))
        if system != 'He':
            x[:, 3:] += random.normal(0, 0.15, (count, 2))
        return x
    x = np.zeros((count, 5))
    for column, (low, high) in enumerate(((0.1, 300 if system == 'He' else 80), (0.1, 30), (0.01, 200))):
        x[:, column] = np.exp(random.uniform(math.log(low), math.log(high), count))
    if system != 'He':
        x[:, 3:] = random.choice([-0.7, 0, 0.7], (count, 2))+random.normal(0, 0.2, (count, 2))
    return x


def exact_quotient(b, vector, system):
    """Energy of the vector with 30 digits, from the parameters and coefficients as they are and the exact
    places of the nuclei."""
    mp.mp.dps = FINAL_DIGITS
    places, two = nuclei(system, mp.mpf), 2/mp.sqrt(mp.pi)

    def inverse(variance, distance):
        return mp.erf(abs(distance)/mp.sqrt(variance))/abs(distance) if distance else two/mp.sqrt(variance)
    rows, sums = [[mp.mpf(float(x)) for x in row] for row in b], [mp.mpf(0), mp.mpf(0)]
    others = [[[mp.mpf(float(x)) for x in row] for row in image] for image in images(b, system)]
    c = [mp.mpf(float(x)) for x in vector]
    for i, row in enumerate(rows):
        for j in range(i+1):
            for image in others:
                for k, x in enumerate(element(row, image[j], places, mp.exp, inverse)):
                    sums[k] += (1 if i == j else 2)*c[i]*c[j]*x
    return mp.nstr(sums[1]/sums[0]+repulsion(system, mp.mpf), 20)


def gaussians(system, seed, sizes, limits, path=None, most=10**9, clock=time.monotonic):
    """`most` rounds for each set and another clock for the tests."""
    words = {'system': system, 'seed': seed, 'sizes': sizes, 'limits': limits}
    state = json.loads(path.read_text()) if path and path.exists() else {}
    if state.get('words') != words:
        state = {'words': words, 'functions': [], 'sets': [], 'rounds': [], 'seconds': 0.0,
                 'random': None, 'reached': True}
    random = np.random.default_rng(seed)
    if state['random']:
        random.bit_generator.state = state['random']
        print(f'goes on with {len(state["functions"])} functions after {state["seconds"]:.0f} s')
    b, begin = np.array(state['functions']).reshape(-1, 5), clock()-state['seconds']

    def used():
        return clock()-begin

    def save():
        state.update(functions=b.tolist(), seconds=used(), random=random.bit_generator.state)
        if path:
            new = path.with_name(path.name+'.new')
            new.write_text(json.dumps(state))
            os.replace(new, path)
    if not len(b):
        first = trials(random, 300, system)
        s, h = own(first, system)
        b = first[[np.argmin(h/s)]]
    fixed = repulsion(system)
    for size, limit in list(zip(sizes, limits))[len(state['sets']):] if state['reached'] else ():
        e, x, _ = solved(b, system)
        while len(b) < size and used() <= limit:
            p = trials(random, 300, system)
            best = p[np.argmin(with_one_more(p, b, e, x, system))]
            for _ in range(4):
                p = np.vstack([best, trials(random, 60, system, best)])
                best = p[np.argmin(with_one_more(p, b, e, x, system))]
            b = np.vstack([b, best])
            e, x, _ = solved(b, system)
            if len(b) % 25 == 0 or len(b) == size:
                save()
                print(f'{len(b)} functions: {e[0]+fixed:.10f}, {state["seconds"]:.0f} s', flush=True)
        if len(b) < size:
            state['reached'] = False
            save()
            print(f'{size} functions are not reached in {limit} s')
            break
        # Energies before the first and after each full round; the last round may be a part of one.
        rounds, varied = state['rounds'] or [float(e[0])], 0
        state['rounds'] = rounds
        while True:
            ended = 'quiet' if len(rounds) > 3 and rounds[-4]-rounds[-1] < QUIET else \
                'rounds' if len(rounds) > most else 'time' if used() > limit else None
            if ended:
                break
            s, h = matrices(b, b, system)
            s, h, varied = (s+s.T)/2, (h+h.T)/2, 0
            for i in range(size):
                if used() > limit:
                    break
                keep = np.delete(np.arange(size), i)
                levels, vectors = reduced(s, h, keep)
                p = np.vstack([b[i], trials(random, 50, system, b[i]), trials(random, 20, system)])
                best = p[np.argmin(with_one_more(p, b[keep], levels, vectors, system))]
                p = np.vstack([best, trials(random, 40, system, best)])
                b[i] = p[np.argmin(with_one_more(p, b[keep], levels, vectors, system))]
                for m, row in zip((s, h), matrices(b[[i]], b, system)):
                    m[i] = m[:, i] = row[0]
                varied += 1
            if varied < size:
                ended = 'time'
                break
            varied = 0
            e, _, _ = solved(b, system)
            rounds.append(float(e[0]))
            save()
            print(f'{size} functions, round {len(rounds)-1}: {e[0]+fixed:.10f}, {state["seconds"]:.0f} s',
                  flush=True)
        e, x, condition = solved(b, system)
        state['sets'].append({
            'functions': size, 'energy': float(e[0]+fixed), 'full_rounds': len(rounds)-1,
            'varied_after_them': varied, 'ended': ended, 'condition': condition,
            'last_three_full_rounds': rounds[-4]-rounds[-1] if len(rounds) > 3 else None,
            'seconds': round(used(), 1)})
        state['rounds'] = []
        save()
    result = {'system': system, 'seed': seed, 'reached': state['reached'], 'sets': state['sets'],
              'variation_seconds': round(state['seconds'], 1), 'energy': None}
    if state['reached']:
        if 'vector' not in state:
            state['vector'] = solved(b, system)[1][:, 0].tolist()
            save()
        result['energy'] = exact_quotient(b, state['vector'], system)
    return result


def small():
    """He in small sets. The three distances give upper values that fall with the set, the Gaussians one
    that lies above them and near; the elements in 30 digits agree with binary64."""
    good, energies = True, [float(distances(order)['energy']) for order in (2, 3, 4)]
    print('functions of three distances:', energies)
    good &= energies[0] > energies[1] > energies[2]
    found = gaussians('He', 1, [10, 20], [600, 600], most=40)
    last = found['sets'][-1]
    print('correlated Gaussians:', found)
    good &= 0 < last['energy']-energies[2] < 0.002 and found['sets'][0]['energy'] > last['energy']
    good &= abs(float(found['energy'])-last['energy']) < 1e-11
    # H2 without distance is He without repulsion of the nuclei: tests both nuclei and the reflection.
    b = trials(np.random.default_rng(3), 6, 'He')
    old = SYSTEMS['H2']
    SYSTEMS['H2'] = [('1', '0'), ('1', '0')]
    one, two = (solved(b, system)[0][0] for system in ('He', 'H2'))
    SYSTEMS['H2'] = old
    print(f'He as two nuclei at one place: {two-one:.1e}')
    good &= abs(one-two) < 1e-11
    # Both electrons, both nuclei moved together: nothing changes. Kinetic elements by differences.
    p, q = (trials(np.random.default_rng(k), 1, 'H2')[0] for k in (5, 6))
    mp.mp.dps = 30
    p, q = ([mp.mpf(float(x)) for x in y] for y in (p, q))

    def inverse(variance, distance):
        return mp.erf(abs(distance)/mp.sqrt(variance))/abs(distance)
    at = [element([*r[:3], r[3]+d, r[4]+d], [*t[:3], t[3]+d, t[4]+d], [(1, d-0.7), (1, d+0.7)],
                  mp.exp, inverse) for d in (mp.mpf(0), mp.mpf('0.3')) for r, t in [(p, q)]]
    moved = max(abs(x/y-1) for x, y in zip(*at))
    print(f'molecule moved by 0.3 bohr: {mp.nstr(moved, 2)} of the elements')
    good &= moved < mp.mpf(10)**-20
    # One product of two Gaussians in the middle of H2, by elementary integrals.
    r = mp.mpf('0.7')
    exact = 3+2/mp.sqrt(mp.pi)-4*mp.erf(mp.sqrt(2)*r)/r+1/(2*r)
    found = mp.mpf(exact_quotient(np.array([[1.0, 1, 0, 0, 0]]), [1.0], 'H2'))
    print(f'one product for H2: {mp.nstr(found-exact, 2)}')
    good &= abs(found-exact) < mp.mpf(10)**-18
    # Condition of an overlap with the eigenvalues 3/2 and 1/2, not normalized.
    good &= abs(condition_of([[mp.mpf(4)], [mp.mpf(3), mp.mpf(9)]])-3) < 1e-5
    # Time: a set that is not reached, also when it is started again; a part of a round.
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/'state.json'
        late = [gaussians('He', 1, [3, 60], [600, 0], path, most=1) for _ in range(2)]
        good &= all(not x['reached'] and x['energy'] is None and len(x['sets']) == 1 for x in late)
        path.unlink()
        found, state = gaussians('He', 1, [3], [600], path, most=1), json.loads(path.read_text())
        good &= exact_quotient(np.array(state['functions']), state['vector'], 'He') == found['energy']
    # With a clock that moves one second at each look a round ends after any of its functions.
    done = []
    for limit in range(6, 20):
        last = gaussians('He', 1, [3], [limit], clock=itertools.count().__next__)['sets'][0]
        done.append((last['full_rounds'], last['varied_after_them']))
        good &= last['ended'] == 'time'
    print('full rounds and functions varied after them:', done)
    good &= all(0 <= 3*(k-i)+m-j <= 1 for (i, j), (k, m) in zip(done, done[1:])) and \
        {j for _, j in done} == {0, 1, 2}
    check(good, 'small sets')
    return {}


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('mode', choices=('distances', 'gaussians', 'small'))
    parser.add_argument('--order', type=int, help='largest l + 2m + n')
    parser.add_argument('--system', choices=SYSTEMS)
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--sizes', type=int, nargs='+', help='numbers of functions, growing')
    parser.add_argument('--limits', type=float, nargs='+', help='seconds from the start for each set')
    parser.add_argument('--state', type=Path, help='file for going on, and at the end the functions')
    parser.add_argument('--output', type=Path, help='result as JSON')
    args = parser.parse_args()
    start = time.monotonic()
    if args.mode == 'distances':
        if args.order is None:
            parser.error('--order is required')
        result = distances(args.order)
    elif args.mode == 'gaussians':
        if not (args.system and args.sizes and args.limits) or len(args.sizes) != len(args.limits):
            parser.error('--system, --sizes and as many --limits are required')
        result = gaussians(args.system, args.seed, args.sizes, args.limits, args.state)
    else:
        result = small()
    result = {'mode': args.mode} | result | {
        'seconds': round(time.monotonic()-start, 1),
        'MiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024}
    if args.output:
        new = args.output.with_name(args.output.name+'.new')
        new.write_text(json.dumps(result, indent=1)+'\n')
        os.replace(new, args.output)
    print(result)


if __name__ == '__main__':
    main()
