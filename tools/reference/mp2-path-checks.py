#!/usr/bin/env python3
"""Optimization and frequencies with MP2 against energies and gradients of separate runs with 512 bits: the
comparisons of docs/verification/mp2-gradients.md, "Budgets of part E", with their limits and states.

    python3 tools/reference/mp2-path-checks.py BUILD/bin WORK MODE [CASE ...] [--jobs N]

  hessian h2 oh nh2     printed Hessian (256 bits) against second differences of E_raw of mahoqc-mp2; `h2-short`, for the
                        tests, takes one element, in 6-31G
  bond h2 oh            optimized bond length against the zero of the slope of E_raw, found by bisection
  slope h2 oh           the same limit without the bisection: the slope changes its sign within it. For the tests
  optimized water nh2 oh  the projected gradient with 512 bits at the final geometry, and mahoqc-mp2-gradient there
  lines water oh nh2-uhf nh2-rohf  21 points: errors of energies and gradients in the binary types
  stencil acetylene     24 displaced points in cc-pVDZ, binary64: the run ends without an error

Needs a build with mpfr; `lines` binary128 too. WORK keeps the output of every run, so that an interrupted command can
be given again; `-` is a directory that is removed. Every number with a limit is printed with it; exit status 1 if one is
missed. States and noise are tested before a difference is formed: a point that fails ends the case without a number.
"""
import argparse
from fractions import Fraction
import sys
from tempfile import TemporaryDirectory

from mp2_path_points import BITS, NH2, OH, PI, WATER, Runs, State, case, document, one_gradient, overlap_of, path, text

F = Fraction
WIDE = {'scalar': 'mpfr', 'bits': 512, 'tight': True}
E512 = F(2) ** -511
HESSIANS = {
    'h2': case('HH', [['0', '0', '0'], ['0.3', '0.4', '1.3']], 'sto-3g', 'rhf'),
    'oh': case('OH', [['1/8', '1/4', '0'], ['5/4', '21/16', '3/8']], 'sto-3g', 'uhf', 2, 1),
    'nh2': case('NHH', NH2, 'sto-3g', 'rohf', 2),
}
# Start, ends of the bisection.
BONDS = {
    'h2': (case('HH', [], '6-31g', 'rhf'), F('1.5'), (F('1.2'), F('1.6'))),
    'oh': (case('OH', [], '6-31g', 'uhf', 2, 1, **PI), F('1.9'), (F('1.6'), F('2.2'))),
}
# With the two functions of STO-3G the response vanishes by symmetry, and a missing one is not seen.
HESSIANS['h2-short'] = HESSIANS['h2'] | {'basis': '6-31g', 'pairs': [(1, 5)]}
OPTIMIZED = {
    'water': case('OHH', WATER, '6-31g', 'rhf', 1, 1),
    'nh2': case('NHH', NH2, '6-31g', 'rohf', 2),
    'oh': case('OH', OH, '6-31g', 'uhf', 2, 1, **PI),
}
# Those of optimization-energy-noise.py, with the direction of the line.
LINES = {
    'water': (case('OHH', [['0', '-1/8', '1/4'], ['1/16', '23/16', '-15/16'], ['0', '-23/16', '-31/32']], 'sto-3g', 'rhf', 1, 1),
              [(0, 0, 1), (1, 2, -1), (-1, -2, 0)]),
    'oh': (case('OH', HESSIANS['oh']['places'], 'sto-3g', 'uhf', 2, 1), [(0, 1, 0), (2, 1, -1)]),
    'nh2-uhf': (case('NHH', [['0', '0', '1/4'], ['1/16', '3/2', '-3/4'], ['0', '-3/2', '-25/32']], '6-31g', 'uhf', 2, 1),
                [(1, 1, 0), (0, -1, 2), (2, 0, -1)]),
}
LINES['nh2-rohf'] = (LINES['nh2-uhf'][0] | {'method': 'rohf'}, LINES['nh2-uhf'][1])
ACETYLENE = case('CCHH', [['0', '0', z] for z in ('1.1363', '-1.1363', '3.1453', '-3.1453')], 'cc-pvdz', 'rhf', 1, 2)
SHARE = {'missed': 0}


def require(holds, what):
    """What makes a comparison invalid."""
    if not holds:
        raise RuntimeError(what)


def judge(what, value, limit):
    holds = value <= limit
    SHARE['missed'] += not holds
    print(f'{"" if holds else "MISSED "}{what}: {float(value):.3g} limit {float(limit):.3g} share {float(value / limit):.2g}', flush=True)


def moved(places, displacement):
    """The positions with multiples of a length added to coordinates, {number of the coordinate: length}."""
    out = [list(p) for p in places]
    for k, x in displacement.items():
        out[k // 3][k % 3] += x
    return out


def axis_of(c, places):
    """For a molecule with a hole that can turn about the axis."""
    return [float(b - a) for a, b in zip(*places)] if c['elements'] == 'OH' else None


def second(energies, h):
    e = energies
    return (-e[2 * h] + 16 * e[h] - 30 * e[0] + 16 * e[-h] - e[-2 * h]) / (12 * h * h)


def first(energies, h):
    e = energies
    return (8 * (e[h] - e[-h]) - (e[2 * h] - e[-2 * h])) / (12 * h)


H = F(1, 2 ** 40)
NOISE = F(1, 10 ** 100)  # hartree/bohr, of a slope
STEPS = (-2 * H, -H, -H / 2, H / 2, H, 2 * H)


class Energies:
    """E_raw of mahoqc-mp2 at displaced points, each with a run of mahoqc-mp2-gradient that gives its state and the
    residual term alone."""

    def __init__(self, runs, c, places):
        self.runs, self.c, self.places, self.jobs = runs, c, places, {}
        self.center = self.ask({})
        self.worst = [1.0, 0.0]
        self.correction = self.size = F(0)

    def ask(self, displacement):
        key = tuple(sorted((k, x) for k, x in displacement.items() if x))
        if key not in self.jobs:
            places = moved(self.places, displacement)
            doc = document(self.c, places, **WIDE)
            self.jobs[key] = (self.runs.submit('mp2', doc), self.runs.submit('mp2-gradient', one_gradient(doc, True)),
                              overlap_of(self.runs, doc), places)
        return self.jobs[key]

    def state(self, job):
        return State(job[1].result(), job[2]())

    def energy(self, displacement):
        job = self.ask(displacement)
        value = (raw := job[0].result()).number(raw.results['mp2']['total'])
        r = job[1].result().results
        if value != F(r['mp2']['total']['value']):
            raise RuntimeError('two energies of one point')
        self.correction = max(self.correction, abs(F(r['mp2_gradient']['energy_correction']['value'])))
        self.size = max(self.size, abs(value))
        c, mu = self.state(job).same(self.state(self.center), f'point {displacement}', axis_of(self.c, self.places))
        self.worst = [min(self.worst[0], c), max(self.worst[1], mu)]
        return value

    def along(self, direction):
        """The energies along a direction, {coordinate: factor}."""
        for m in STEPS:
            self.ask({k: m * x for k, x in direction.items()})
        return lambda: {0: self.energy({})} | {m: self.energy({k: m * x for k, x in direction.items()}) for m in STEPS}

    def noise(self, factor, h, power, floor):
        """Both conditions on the noise of the energies asked for so far, for a sum of absolute coefficients `factor`
        over a power of the step. The text for the record."""
        k = self.center[1].result().results['orthogonalization']['ao_count']
        out = [float(factor * x / h ** power) for x in (64 * k * E512 * self.size, self.correction)]
        require(max(out) < floor, f'noise {out} above {float(floor):.3g}')
        return 'noise, rounding {:.2g} and residual {:.2g}, limit {:.3g}'.format(*out, float(floor))

    def like(self, other, what):
        """The state of the center against that of another distance or run."""
        state = other if isinstance(other, State) else other.state(other.center)
        return self.state(self.center).same(state, what, axis_of(self.c, self.places))

    def describe(self, what):
        job = self.center
        state = self.state(job)
        r = job[1].result().results
        print(f'{what}: rank {state.rank} electrons {state.counts} frozen {[f for _, f in state.spins]} odd orbitals',
              [round(x, 6) for x in state.odd(job[3])], 'gaps', [round(x, 4) for x in state.gaps],
              'E_HF', f'{float(F(r["energy"]["total"]["value"])):.10f}', 'E_raw', f'{float(F(r["mp2"]["total"]["value"])):.10f}',
              flush=True)


def hessian(runs, name):
    c = HESSIANS[name]
    n = 3 * len(c['elements'])
    rows = range(n) if name == 'h2' else range(0, n, 3)  # that of the x coordinate of each nucleus

    def frequencies(limits=None):
        return runs.submit('frequencies', path(c, 'mpfr', 256, limits))
    default = frequencies()
    energies = Energies(runs, c, c['places'])
    pairs = c.get('pairs') or sorted({(min(j, k), max(j, k)) for j in rows for k in range(n)})
    wanted = {(j, k): [energies.along({j: 1})] if j == k else [energies.along({j: 1, k: s}) for s in (1, -1)] for j, k in pairs}
    main = default.result()
    limits = {k: main.limit(k) for k in ('energy_change', 'orbital_gradient', 'mp2_response')}
    step = main.limit('finite_difference_step')
    changed = {'thresholds smaller by 2^-10': {k: text(x / 1024) for k, x in limits.items()},
               'step 2H': {'finite_difference_step': text(2 * step)}}
    changed = {} if 'pairs' in c else {what: frequencies(x) for what, x in changed.items()}
    printed = main.numbers(main.results['hessian'])
    energies.describe(f'hessian {name}, default step {float(step):.3g} bohr')
    here = main.results['reference']['energy']['mp2_total']
    judge('  E_raw of the reference against 512 bits, hartree', abs(F(here['value']) - energies.energy({})), F(1, 10 ** 30))
    floor, worst = F(1, 10 ** 30), (0,)
    require(len(printed) == n * n and all(printed[j + n * k] == printed[k + n * j] for j in range(n) for k in range(j)),
            'a Hessian that is not symmetric')
    found = {element: [job() for job in jobs] for element, jobs in wanted.items()}  # with the state of every point
    print(' ', energies.noise(F(16, 3), H / 2, 2, floor))
    for (j, k), parts in found.items():
        wide, narrow = (second(parts[0], h) if j == k else (second(parts[0], h) - second(parts[1], h)) / 4 for h in (H, H / 2))
        limit = 2 * abs(wide - narrow) + floor
        error = abs(printed[j + n * k] - narrow)
        worst = max(worst, (error / limit, error, limit, (j, k), narrow))
        if error > limit:
            judge(f'  element {j} {k}', error, limit)
    judge(f'  largest of {len(wanted)} elements, {worst[3]} of {float(worst[4]):.4g} hartree/bohr^2', worst[1], worst[2])
    print(f'  c at least 1 - {1 - energies.worst[0]:.2g}, mu at most {energies.worst[1]:.2g}, points {len(energies.jobs)}')
    for what, future in changed.items():
        out = future.result()
        change = max(abs(x - y) for x, y in zip(out.numbers(out.results['hessian']), printed))
        print(f'  largest change of an element with {what}: {float(change):.3g}')


def on_axis(r):
    return [[F(0)] * 3, [F(0), F(0), r]]


def optimized_bond(runs, name):
    c, start, ends = BONDS[name]
    out = runs.submit('optimize', path(c, places=on_axis(start))).result()
    places = out.positions('final_geometry')
    apart = [b - a for a, b in zip(*places)]
    # The optimizer moves both nuclei. Off the axis there is rounding alone, which changes the length in second order.
    if max(map(abs, apart[:2])) > F(1, 10 ** 12):
        raise RuntimeError('a bond that left the axis')
    return c, ends, apart[2], out


def slopes(runs, c, r):
    """The energies about a distance; the end force is the only component."""
    energies = Energies(runs, c, on_axis(r))
    return energies, energies.along({5: 1})


def bond_limit(out, curvature):
    return F(11, 10) * (out.limit('max_force') + F(1, 10 ** 8)) / curvature


def slope_at(energies, values, r, reference):
    """Slope and k at a distance, after the state, compared with `reference` and within the displaced points, and the
    noise."""
    energies.like(reference, f'{float(r)} bohr')
    e = values()
    noise = energies.noise(F(3, 2), H / 2, 1, NOISE)
    return first(e, H / 2), second(e, H / 2), noise


def slope_checks(what, energies, values, r, reference):
    """k, which must be positive, and what was tested at a distance."""
    g, k, noise = slope_at(energies, values, r, reference)
    require(k > 0, f'{float(r)} bohr: k {float(k):.3g}')
    print(f'{what} {float(r):.12f} bohr: slope {float(g):.6g} hartree/bohr, k {float(k):.8g} hartree/bohr^2, '
          f'c at least 1 - {1 - energies.worst[0]:.2g}, mu at most {energies.worst[1]:.2g}; {noise}', flush=True)
    return k


def end_state(out, single, overlap, axis):
    """The determinant of the last point of an optimization, after a comparison with that of a run at this geometry."""
    last = State(out, overlap)
    c, mu = State(single, overlap).same(last, 'the last point of the optimization', axis)
    print(f'  last point against {single.scalar} there: c at least 1 - {1 - c:.2g}, mu at most {mu:.2g}')
    apart = abs(out.number(out.results['final_energy']['total']) - single.number(single.results['energy']['total']))
    if apart > F(1, 10 ** 9):
        raise RuntimeError(f'another state, energies {float(apart):.3g} hartree apart')
    return last


def slope(runs, name):
    """The zero of the slope lies within the limit if the slope changes its sign there."""
    c, _, r, out = optimized_bond(runs, name)
    energies, values = slopes(runs, c, r)
    energies.describe('  512 bits')
    optimum = end_state(out, energies.center[1].result(), energies.center[2](), axis_of(c, energies.places))
    k = slope_checks(f'slope {name}, optimized', energies, values, r, optimum)
    limit = bond_limit(out, k)
    # k is taken at the optimized distance here, not at the zero; the limit is made smaller by more than the difference.
    limit *= F(999, 1000)
    both = [(sign, Energies(runs, c, on_axis(r + sign * limit))) for sign in (-1, 1)]
    for _, energies in both:
        for h in (-H, H):
            energies.ask({5: h})
    for sign, energies in both:
        energies.like(optimum, f'{float(sign * limit):+.3g} bohr from the optimized distance')
        up, down = energies.energy({5: H}), energies.energy({5: -H})
        energies.noise(1, H, 1, NOISE)
        g = (up - down) / (2 * H)  # enough for a sign
        judge(f'  slope {float(g):.4g} at the optimized distance {float(sign * limit):+.3g}, sign', int(g * sign <= 0), F(1, 2))


def bond(runs, name):
    c, ends, r, out = optimized_bond(runs, name)
    parts = 4  # of the interval in each round, side by side; the zero is where the sign changes
    known = {}

    def sign_at(points):
        asked = {x: slopes(runs, c, x) for x in points if x not in known}
        for x, (energies, values) in asked.items():
            known[x], _, _ = slope_at(energies, values, x, optimum)
        return [known[x] for x in points]
    middle, _ = slopes(runs, c, r)
    print(f'bond {name}: optimized {float(r):.15f} bohr')
    middle.describe('  512 bits')
    optimum = end_state(out, middle.center[1].result(), middle.center[2](), axis_of(c, middle.places))
    low, high = ends
    a, b = sign_at(ends)
    if not a < 0 < b:
        raise RuntimeError('the slope does not change from minus to plus')
    while high - low > F(1, 10 ** 20):
        points = [low + (high - low) * F(i, parts) for i in range(parts + 1)]
        # Decimal texts must be exact: thirds would not be.
        values = sign_at(points)
        changes = [i for i in range(parts) if values[i] < 0 <= values[i + 1]]
        if len(changes) != 1:
            raise RuntimeError('more than one change of sign')
        low, high = points[changes[0]], points[changes[0] + 1]
    zero = (low + high) / 2
    k = slope_checks('  zero of the slope', *slopes(runs, c, zero), zero, optimum)
    limit = bond_limit(out, k)
    judge('  bond length, bohr', abs(r - zero), limit)
    print(f'  zero {text(zero)[:26]}, signed difference {float(r - zero):.4g}')
    for x in (zero - limit, zero + limit):
        slope_checks('  end of the limit', *slopes(runs, c, x), x, optimum)


def projector(places):
    """1 - the projector on translations and rotations about the centroid, OPT-EQ-001 and OPT-EQ-002, in fractions."""
    n = len(places)
    middle = [sum(p[d] for p in places) / n for d in range(3)]
    vectors = [[F(d == i) for _ in places for d in range(3)] for i in range(3)]
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        v = []
        for p in places:
            w = [F(0)] * 3
            w[k], w[j] = p[j] - middle[j], -(p[k] - middle[k])
            v += w
        vectors.append(v)
    kept, out = [], [[F(i == j) for j in range(3 * n)] for i in range(3 * n)]
    for v in vectors:
        for w, square in kept:
            s = sum(a * b for a, b in zip(v, w)) / square
            v = [a - s * b for a, b in zip(v, w)]
        square = sum(a * a for a in v)
        if square > F(1, 10 ** 20):  # of a linear molecule one rotation is none
            kept.append((v, square))
            for i in range(3 * n):
                for j in range(3 * n):
                    out[i][j] -= v[i] * v[j] / square
    return out, len(kept)


def optimized(runs, name):
    c = OPTIMIZED[name]
    out = runs.submit('optimize', path(c)).result()
    r, places = out.results, out.positions('final_geometry')
    jobs = [runs.submit('mp2-gradient', one_gradient(document(c, places, **kind), True)) for kind in ({}, WIDE)]
    s = overlap_of(runs, document(c, places))()
    narrow, wide = (job.result() for job in jobs)
    states = [State(x, s) for x in (narrow, wide)]
    print(f'optimized {name}: {len(r["iterations"])} evaluations, final geometry', [[float(x) for x in p] for p in places],
          'odd orbitals', [round(x, 6) for x in states[1].odd(places)], 'gaps', [round(x, 4) for x in states[1].gaps],
          'negative curvature', r['final_mp2_gradient']['response']['negative_curvature_observed'])
    for single in (narrow, wide):
        end_state(out, single, s, axis_of(c, places))
    final, single = out.numbers(r['final_gradient']), narrow.numbers(narrow.results['gradient'])
    g = wide.numbers(wide.results['gradient'])
    require({len(final), len(single), len(g)} == {3 * len(places)}, 'a gradient without every component')
    judge('  final gradient against mahoqc-mp2-gradient, hartree/bohr',
          max(abs(x - y) for x, y in zip(final, single, strict=True)), F(2, 10 ** 8))
    p, rank = projector(places)
    projected = [sum(a * b for a, b in zip(row, g, strict=True)) for row in p]
    judge(f'  projected gradient with 512 bits ({rank} rigid motions, largest absolute row sum '
          f'{float(max(sum(map(abs, row)) for row in p)):.3f}), hartree/bohr', max(map(abs, projected)),
          out.limit('max_force') + F(1, 10 ** 8))
    print(f'  final gradient against 512 bits: {float(max(abs(x - y) for x, y in zip(final, g, strict=True))):.3g} hartree/bohr')


def lines(runs, name):
    c, direction = LINES[name]
    kinds = {'mpfr': WIDE} | {t: {'scalar': t} for t in BITS}
    points = []
    for j in range(21):
        places = [[x + F(j * d, 1024) for x, d in zip(p, e)] for p, e in zip(c['places'], direction)]
        doc = {k: document(c, places, **x) for k, x in kinds.items()}
        points.append((places, {k: runs.submit('mp2-gradient', one_gradient(x, True)) for k, x in doc.items()},
                       overlap_of(runs, doc['binary64'])))
    outputs = [{k: x.result() for k, x in jobs.items()} for _, jobs, _ in points]
    states = [{k: State(x, s) for k, x in out.items()} for out, (_, _, get) in zip(outputs, points) for s in [get()]]
    odd = [states[j]['mpfr'].odd(points[j][0]) for j in (0, 20)]
    correction = max(abs(F(o['mpfr'].results['mp2_gradient']['energy_correction']['value'])) for o in outputs)
    print(f'line {name}: odd orbitals', [[round(x, 6) for x in y] for y in odd], 'gaps at least',
          round(min(min(s['mpfr'].gaps) for s in states), 4))
    judge('  E_rc - E_raw with 512 bits, hartree', correction, F(1, 10 ** 100))
    # The states first: a point with another one makes the line invalid.
    for k in kinds:
        worst, near = [(1.0, 0.0)], [(1.0, 0.0)]
        for j, x in enumerate(states):
            axis = axis_of(c, points[j][0])
            if k != 'mpfr':
                worst.append(x[k].same(x['mpfr'], f'{k} at {j}', axis))
            if j:
                near.append(x[k].same(states[j - 1][k], f'{k} at {j} against {j - 1}', axis))
        print(f'  {k}: against 512 bits c at least 1 - {1 - min(x for x, _ in worst):.2g}, mu at most {max(x for _, x in worst):.2g};',
              f'neighbours 1 - {1 - min(x for x, _ in near):.2g}, {max(x for _, x in near):.2g}')
    r = outputs[0]['mpfr'].results
    # Without the magnitudes of the correction, which no output has: they vanish with the residual of 512 bits.
    size = sum(abs(F(x['value'])) for x in [r['energy'][k] for k in ('one_electron', 'two_electron', 'nuclear_repulsion')]
               + [r['mp2'][k] for k in ('same_spin', 'opposite_spin', 'singles') if k in r['mp2']])
    for k, bits in BITS.items():
        own = [o[k] for o in outputs]
        resolution = 16 * F(2) ** (1 - bits) * max(F(1), size)
        for what, get in (('E_rc', lambda o: o.number(o.results['mp2_gradient']['corrected_energy'])),
                          ('E_raw', lambda o: o.number(o.results['mp2']['total']))):
            errors = [get(o) - F(x['mpfr'].results['mp2']['total']['value']) for o, x in zip(own, outputs)]
            half = (max(errors) - min(errors)) / 2
            if what == 'E_rc':
                judge(f'  {k} {what}, half of the spread, hartree', half, 2 * resolution)
            else:
                print(f'  {k} {what}, no limit: {float(half):.3g}, share {float(half / (2 * resolution)):.2g}')
        noise = 2 * own[0].limit('orbital_gradient') + 5 * own[0].limit('mp2_response')
        worst = max(abs(x - F(y)) for o, w in zip(own, outputs)
                    for x, y in zip(o.numbers(o.results['gradient']), w['mpfr'].results['gradient']['values'], strict=True))
        judge(f'  {k} gradient, largest of 21 points, hartree/bohr', worst, 2 * noise)


def stencil(runs, name):
    r = runs.submit('frequencies', path(ACETYLENE)).result().results
    d = r['displacements']
    require(d['count'] == 6 * len(ACETYLENE['elements']) and len(r['wavenumbers']['values']) == 7,
            f'{d["count"]} displaced points')
    print(f'stencil {name}:', {k: x['value'] if isinstance(x, dict) and 'value' in x else x for k, x in d.items()},
          [round(float(x), 2) for x in r['wavenumbers']['values']])


MODES = {'hessian': (hessian, HESSIANS), 'bond': (bond, BONDS), 'slope': (slope, BONDS), 'optimized': (optimized, OPTIMIZED),
         'lines': (lines, LINES), 'stencil': (stencil, ['acetylene'])}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('bins')
    parser.add_argument('work')
    parser.add_argument('mode', choices=MODES)
    parser.add_argument('cases', nargs='*')
    parser.add_argument('--jobs', type=int, default=4)
    options = parser.parse_args()
    action, known = MODES[options.mode]
    if not set(options.cases) <= set(known):
        parser.error(f'cases of {options.mode}: {", ".join(known)}')
    if options.work == '-':
        with TemporaryDirectory() as folder:
            return compare(Runs(options.bins, folder, options.jobs, keep=False), action, options.cases or known)
    return compare(Runs(options.bins, options.work, options.jobs), action, options.cases or known)


def compare(runs, action, names):
    for name in names:
        try:
            action(runs, name)
        except RuntimeError as error:
            SHARE['missed'] += 1
            print('REFUSED', name, error, flush=True)
            break
    runs.pool.shutdown(cancel_futures=True)
    print('missed:', SHARE['missed'])
    return 1 if SHARE['missed'] else 0


if __name__ == '__main__':
    sys.exit(main())
