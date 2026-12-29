"""The plan of compare-mp2-frequencies.py and the judgement of its numbers, without NumPy and the other program, as
gradient_judgement.py, whose judge and readers it uses. Plan and limits: docs/verification/mp2-gradients.md, "Tests of
the evaluator and the programs", outside evidence."""
from math import isfinite

from gradient_judgement import (AGAIN, COMPONENT, OFF, POSITIONS, STATE, TIGHTENING, Case, Judge, attempt, compare_all,
                                component, external_of, largest, minus, numbers, require, results_of)  # noqa: F401

ELEMENT, WAVENUMBER, LOWEST = 1e-7, 1e-2, 100  # hartree/bohr^2; cm^-1, for wavenumbers above the last number
SPACE = 0.5 ** 0.5  # of c and mu, that of the programs
# Of this tool, hartree/bohr^2: E(+h) + E(-h) - 2 E(0) over h^2 is an element of a Hessian, 0.6 here. Another state
# at one point, even in both programs, gives 1e6 for 0.1 hartree.
CURVATURE = 10
# The external settings 0 and 1 are those of the plan; 1 is judged. 2 was added after a result.
SETTINGS = 3
TIGHTENED = {'plan, setting 0 to 1': (0, 1), 'additional, setting 1 to 2': (1, 2)}
# OH in 2Pi: at one geometry the default start can end in 2Sigma+, 0.15 hartree higher.
PI = {'enabled': True, 'subgroup': 'C2v', 'occupations': [{'species': 'R1.2', 'alpha': 1, 'beta': 1},
                                                          {'species': 'R1.3', 'alpha': 1, 'beta': 0},
                                                          {'species': 'R1.4', 'alpha': 3, 'beta': 3}]}
# The geometries are the starts of the optimizations; `symmetry` holds for runs at one geometry.
CASES = {
    'water RHF': Case('rhf', 1, '6-31g', ('O 0.0625 -0.03125 0.125', 'H 0.25 1.4375 -0.875',
                                          'H -0.125 -1.375 -0.9375'), (1,), '', OFF),
    'OH UHF': Case('uhf', 2, '6-31g', ('O 0 0.125 0', 'H 0.3125 0 1.875'), (1,), '', PI),
}


def displaced(case):
    """Coordinate and sign of every point."""
    return [(i, s) for i in range(3 * len(case.atoms)) for s in (1, -1)]


def modes(case):
    n = len(case.atoms)
    return 3 * n - (5 if n == 2 else 6)


def point_name(point):
    return 'reference' if point is None else f'{component(point[0])} {point[1]:+d}'


def programs():
    return ['MahoQC', *(f'setting {k}' for k in range(SETTINGS))]


def states(case):
    """Group and name of every number that is tested before a Hessian is formed."""
    points = [point_name(p) for p in displaced(case)]
    keys = [('condition', x) for x in ('other frozen orbitals', 'a residual above its threshold')]
    keys += [('positions, bohr', '')]
    keys += [(group, name) for group in ('optimization against the reference, hartree',
                                         'MahoQC, one geometry against the reference, hartree') for name in case.names]
    keys += [('same state, hartree', f'setting {k}, {name}') for k in range(SETTINGS) for name in case.names]
    keys += [('same state at displaced points, hartree', f'setting {k}, {p}') for k in range(SETTINGS) for p in points]
    keys += [(group, p) for group in ('1 - c, occupied spaces of MahoQC', 'mu, frozen spaces of MahoQC') for p in points]
    return keys + [('second difference of energies, hartree/bohr^2', f'{who}, {component(i)}') for who in programs()
                   for i in range(3 * len(case.atoms))]


def expected(case):
    n = 3 * len(case.atoms)
    keys = states(case)
    keys += [('gradient at the optimized geometry, hartree/bohr', component(i)) for i in range(n)]
    keys += [('element of the Hessian, hartree/bohr^2', f'{component(i)}, {component(j)}') for i in range(n) for j in range(i, n)]
    keys += [('wavenumber, cm^-1', str(k)) for k in range(modes(case))]
    return keys + [(f'tightening, {pair}', x) for pair in TIGHTENED for x in ('gradient', 'Hessian', 'wavenumbers')]


def hessian_of(gradients, step, n):
    """FRQ-EQ-001: central differences and the average with the transpose; also the largest asymmetry."""
    raw = [[(gradients[i, 1][j] - gradients[i, -1][j]) / (2 * step) for j in range(n)] for i in range(n)]
    return ([[(raw[i][j] + raw[j][i]) / 2 for j in range(n)] for i in range(n)],
            max(abs(raw[i][j] - raw[j][i]) for i in range(n) for j in range(n)))


def furthest(a, b):
    return max(abs(x - y) for p, q in zip(a, b, strict=True) for x, y in zip(p, q, strict=True))


def judge_states(name, case, own, results, judge):
    """Energies of all points and settings, and the spaces of MahoQC."""
    center = own['points'][None]['energies']
    for what, final, a, b in zip(case.names, own['final'], own['energies'], center, strict=True):
        judge.add(name, 'optimization against the reference, hartree', what, final - a, STATE)
        judge.add(name, 'MahoQC, one geometry against the reference, hartree', what, a - b, STATE)
    for k, found in enumerate(results):
        for what, a, b in zip(case.names, own['energies'], found[None]['energies'], strict=True):
            judge.add(name, 'same state, hartree', f'setting {k}, {what}', a - b, STATE)
        for p in displaced(case):
            judge.add(name, 'same state at displaced points, hartree', f'setting {k}, {point_name(p)}',
                      largest(minus(own['points'][p]['energies'], found[p]['energies'])), STATE)
    for p in displaced(case):
        c, mu = numbers(own['spaces'][p], 2, 'MahoQC, spaces')
        judge.add(name, '1 - c, occupied spaces of MahoQC', point_name(p), 1 - c, 1 - SPACE)
        judge.add(name, 'mu, frozen spaces of MahoQC', point_name(p), mu, SPACE)
    for who, points in zip(programs(), (own['points'], *results), strict=True):
        for i in range(3 * len(case.atoms)):
            sums = [a + b - 2 * e for a, b, e in zip(*(points[p]['energies'] for p in ((i, 1), (i, -1), None)), strict=True)]
            judge.add(name, 'second difference of energies, hartree/bohr^2', f'{who}, {component(i)}',
                      largest(sums) / own['step'] ** 2, CURVATURE)


def judge_case(name, case, own, found, judge):
    """`own`: numbers of MahoQC: `final` energies of the optimization; of the frequencies energies, Hessian, wavenumbers,
    step and force threshold; `points`: results of runs at one geometry, None for the reference; `spaces`: c and mu of each
    displaced one against the reference; `spectrum`, a function. `found`: futures of the other program by point, one for
    each setting. All states come first: with one that is another there is no Hessian."""
    n = 3 * len(case.atoms)
    require(own['points'].keys() == {None, *displaced(case)} == found.keys()
            and own['spaces'].keys() == set(displaced(case)) and all(len(x) == SETTINGS for x in found.values()), 'points')
    for point, x in own['points'].items():
        results_of(case, x, True, f'MahoQC, {point_name(point)}')
    for key in ('final', 'energies'):
        numbers(own[key], 2, f'MahoQC, {key} energies')
    require(len(own['hessian']) == n, 'points')
    for row in own['hessian']:
        numbers(row, n, 'MahoQC, Hessian')
    require(all(own['hessian'][i][j] == own['hessian'][j][i] for i in range(n) for j in range(i)),
            'a Hessian of MahoQC that is not symmetric')
    numbers(own['wavenumbers'], modes(case), 'MahoQC, wavenumbers')
    require(isfinite(own['step']) and own['step'] > 0 and 0 < own['max_force'] < 1e-5, 'MahoQC, step or threshold')
    results = [{} for _ in range(SETTINGS)]
    for point, futures in found.items():
        for k, future in enumerate(futures):
            what = f'{point_name(point)}, setting {k}'
            x = attempt(name, judge, what, external_of, case, future.result(), True)
            if x:
                results[k][point] = x
                if x['again']:
                    print(f'  {what}: external calculation made again, {x["again"]} times')
    if any(x.keys() != found.keys() for x in results):
        return  # no Hessian without one of the points
    judge_states(name, case, own, results, judge)
    before = {(r['group'], r['what']) for r in judge.rows if r['case'] == name and r['passed']}
    if not before >= set(states(case)):
        judge.refuse(name, 'no Hessian is formed: a state is not that of the reference')
        return
    series = []
    for k, x in enumerate(results):
        gradients = {p: y['gradients'][0] for p, y in x.items()}
        matrix, asymmetry = hessian_of(gradients, own['step'], n)
        waves = numbers(own['spectrum'](matrix), modes(case), 'external wavenumbers')
        series.append((gradients[None], matrix, waves))
        # What the translations of the whole molecule must leave: recorded, a measure of its noise.
        rest = max(abs(sum(matrix[i][d + 3 * a] for a in range(n // 3))) for i in range(n) for d in range(3))
        print(f'  setting {k}: external asymmetry {asymmetry:.3g}, sums over the nuclei up to {rest:.3g} hartree/bohr^2;',
              f'Hessians apart by {furthest(own["hessian"], matrix):.3g}, wavenumbers', *(f'{x:.4f}' for x in waves))
        for warning in dict.fromkeys(w for y in x.values() for w in y['warnings']):
            print('    the external program warns:', warning)
    gradient, matrix, waves = series[1]
    again, _ = hessian_of({p: x['gradients'][0] for p, x in own['points'].items()}, own['step'], n)
    apart = max(largest(minus(own['points'][p]['gradients'][0], x['gradients'][0])) for p, x in results[1].items())
    print(f'  recorded: Hessian of MahoQC from runs at one geometry, apart by {furthest(own["hessian"], again):.3g}; gradients of',
          f'both programs at all points up to {apart:.3g} hartree/bohr')
    for i, x in enumerate(gradient):
        judge.add(name, 'gradient at the optimized geometry, hartree/bohr', component(i), x, own['max_force'] + COMPONENT)
    for i in range(n):
        for j in range(i, n):
            judge.add(name, 'element of the Hessian, hartree/bohr^2', f'{component(i)}, {component(j)}',
                      own['hessian'][i][j] - matrix[i][j], ELEMENT)
    require(min(*waves, *own['wavenumbers']) > LOWEST, 'a wavenumber that is too small')
    for k, (a, b) in enumerate(zip(own['wavenumbers'], waves, strict=True)):
        print(f'  wavenumber {k}: MahoQC {a:.5f} external {b:.5f}')
        judge.add(name, 'wavenumber, cm^-1', str(k), a - b, WAVENUMBER)
    for pair, (first, second) in TIGHTENED.items():
        a, b = series[first], series[second]
        group = f'tightening, {pair}'
        judge.add(name, group, 'gradient', largest(minus(a[0], b[0])), TIGHTENING * COMPONENT)
        judge.add(name, group, 'Hessian', furthest(a[1], b[1]), TIGHTENING * ELEMENT)
        judge.add(name, group, 'wavenumbers', largest(minus(a[2], b[2])), TIGHTENING * WAVENUMBER)
