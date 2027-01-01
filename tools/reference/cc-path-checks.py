#!/usr/bin/env python3
"""Frequencies with CCSD(T) against energies of separate runs, and energies and gradients of CCSD(T) in the binary types
along a line: the comparisons of docs/verification/cc-gradients.md, "Part F", with their limits.

    python3 tools/reference/cc-path-checks.py BUILD/bin WORK hessian nh2 | line water [--jobs N]

  hessian nh2   the row of N z of the printed Hessian (ROHF, one frozen orbital, 256 bits) against second differences of
                the energies of mahoqc-cc with 256 bits
  line water    21 points: errors of energies and gradients in binary32 and binary64 against 256 bits

Needs a build with mpfr. WORK keeps the output of every run, so that an interrupted command can be given again; `-` is a
directory that is removed. Every number with a limit is printed with it; exit status 1 if one is missed. The state of
every point and the noise are tested before a difference is formed.
"""
import argparse
from fractions import Fraction as F
import sys
from tempfile import TemporaryDirectory

from mp2_path_points import Runs, document, power, case

BITS = 256
E = F(2) ** (1 - BITS)
# That of the energy differences of part D, in its plane; 2B1, one electron in the orbital that is odd there.
NH2 = case('NHH', [['0.0188972612', '0.0566917837', '0'], ['1.5495754222', '0', '1.1905274585'],
                   ['-1.4550891160', '0.0944863062', '1.1527329360']], 'sto-3g', 'rohf', 2, 1)
# That of optimization-energy-noise.py, with the direction of the line.
WATER = case('OHH', [['0', '-1/8', '1/4'], ['1/16', '23/16', '-15/16'], ['0', '-23/16', '-31/32']], 'sto-3g', 'rhf', 1, 1)
LINE = [(0, 0, 1), (1, 2, -1), (-1, -2, 0)]
H, FLOOR = F(1, 2 ** 40), F(1, 10 ** 30)
MISSED = []


def require(holds, what):
    """What makes a comparison invalid."""
    if not holds:
        raise RuntimeError(what)


def judge(what, value, limit):
    if value > limit:
        MISSED.append(what)
    print(f'{"MISSED " if value > limit else ""}{what}: {float(value):.3g} limit {float(limit):.3g} share '
          f'{float(value / limit):.2g}', flush=True)


def tight(*names):
    """The thresholds of the energy differences: e^(9/10) for energies, e^(4/5) for residuals."""
    return {k: power(E, '0.9' if k.endswith('energy_change') else '0.8') for k in names}


SCF, SOLVER = ('energy_change', 'orbital_gradient'), ('cc_residual', 'cc_energy_change')


def cc_document(c, places, scalar='mpfr', limits=None, path=False, **sections):
    """An input with CCSD(T) for one geometry, or for a path from it."""
    doc = document(c, places, scalar, BITS if scalar == 'mpfr' else None, limits=limits, **sections)
    doc['cc'] = {'frozen_core': doc.pop('mp2')['frozen_core'], 'max_iterations': 1000}
    if path:
        doc['method'] = doc['method'] | {'correlation': 'ccsd(t)'}
    else:
        doc['cc']['model'] = 'ccsd(t)'
    return doc


def moved(places, displacement):
    out = [list(p) for p in places]
    for k, x in displacement.items():
        out[k // 3][k % 3] += x
    return out


def same_state(one, other, width, what):
    """The same determinant and the same solution: orbitals of each spin, energy of the determinant, gaps and norms."""
    a, b = (x.results.get('reference', x.results) for x in (one, other))
    for spin in ('alpha', 'beta'):
        for key in ('frozen', 'active_occupied', 'active_virtual'):
            require(a['cc'][spin][key] == b['cc'][spin][key], f'{what}: other orbitals')
    pairs = [(a['energy']['total'], b['energy']['total'])]
    pairs += [(a['cc'][s][k], b['cc'][s][k]) for s in ('alpha', 'beta') for k in ('gap', 'freeze_gap')]
    pairs += [(a['cc']['amplitudes'][k], b['cc']['amplitudes'][k]) for k in ('singles_norm', 'doubles_norm')]
    apart = max(abs(one.number(x) - other.number(y)) for x, y in pairs)
    require(apart <= width, f'{what}: another state, numbers {float(apart):.3g} apart')
    return apart


def second(e, h):
    return (-e[2 * h] + 16 * e[h] - 30 * e[0] + 16 * e[-h] - e[-2 * h]) / (12 * h * h)


def hessian(runs):
    c, row, n = NH2, 2, 9
    # R1.1 is odd under the reflection in the plane.
    held = {'symmetry': {'enabled': True, 'subgroup': 'Cs', 'occupations': [
        {'species': 'R1.1', 'alpha': 1, 'beta': 0}, {'species': 'R1.2', 'alpha': 4, 'beta': 4}]}}
    main = runs.submit('frequencies', cc_document(c, c['places'], path=True, **held))
    jobs = {}

    def ask(displacement):
        key = tuple(sorted((k, x) for k, x in displacement.items() if x))
        if key not in jobs:
            jobs[key] = runs.submit('cc', cc_document(c, moved(c['places'], displacement), limits=tight(*SCF, *SOLVER), **held))
        return jobs[key]
    center = ask({})
    # The residuals of the energies that are differentiated, by the program with multipliers, at the center alone.
    corrected = runs.submit('cc-gradient', cc_document(c, c['places'], limits=tight(*SCF, *SOLVER, 'cc_multipliers', 'cc_response'),
                                                       **held))
    directions = {k: [{row: 1}] if k == row else [{row: 1, k: s} for s in (1, -1)] for k in range(n)}
    steps = [m * H for m in (-2, -1, F(-1, 2), F(1, 2), 1, 2)]
    asked = {k: [{0: center} | {m: ask({i: m * x for i, x in d.items()}) for m in steps} for d in parts]
             for k, parts in directions.items()}
    main, center, corrected = main.result(), center.result(), corrected.result()
    r = center.results
    print(f'hessian NH2: E_HF {float(center.number(r["energy"]["total"])):.10f}, E {float(center.number(r["cc"]["triples"]["total"])):.10f}, '
          f'E(T) {float(center.number(r["cc"]["triples"]["correction"])):.4g} hartree, default step '
          f'{float(main.limit("finite_difference_step")):.3g} bohr, energies {len(jobs)}')
    same_state(main, center, F(1, 10 ** 30), 'the reference')

    def energy(out):
        return out.number(out.results['cc']['triples']['total'])
    judge('  E_raw of the reference against tight thresholds, hartree', abs(energy_of_reference(main) - energy(center)), FLOOR)
    apart = max(same_state(x.result(), center, F(1, 10 ** 9), f'point {key}') for key, x in jobs.items())
    size = 64 * r['orthogonalization']['ao_count'] * E * abs(energy(center))
    correction = abs(corrected.number(corrected.results['cc_gradient']['energy_correction']['total']))
    noise = [float(F(16, 3) * x / (H / 2) ** 2) for x in (size, correction)]
    require(max(noise) < FLOOR, f'noise {noise}')
    print(f'  noise, rounding {noise[0]:.2g} and residuals {noise[1]:.2g} hartree/bohr^2; numbers of the state at most '
          f'{float(apart):.2g} apart')
    printed = main.numbers(main.results['hessian'])
    require(all(printed[j + n * k] == printed[k + n * j] for j in range(n) for k in range(j)), 'a Hessian that is not symmetric')
    for k, parts in asked.items():
        values = [{m: energy(x.result()) for m, x in part.items()} for part in parts]
        wide, narrow = (second(values[0], h) if k == row else (second(values[0], h) - second(values[1], h)) / 4 for h in (H, H / 2))
        judge(f'  element {row} {k}, {float(narrow):.6g} hartree/bohr^2', abs(printed[row + n * k] - narrow),
              2 * abs(wide - narrow) + FLOOR)


def energy_of_reference(out):
    return out.number(out.results['reference']['energy']['cc_total'])


def line(runs):
    c, names = WATER, (*SCF, *SOLVER, 'cc_multipliers', 'cc_response')
    kinds = {'mpfr': tight(*names), 'binary32': None, 'binary64': None}
    points = []
    for j in range(21):
        places = [[x + F(j * d, 1024) for x, d in zip(p, e)] for p, e in zip(c['places'], LINE)]
        points.append({k: runs.submit('cc-gradient', cc_document(c, places, k, x)) for k, x in kinds.items()})
    points = [{k: x.result() for k, x in p.items()} for p in points]

    def total(out):
        return out.number(out.results['cc']['triples']['total'])

    def corrected(out):
        return out.number(out.results['cc_gradient']['corrected_energy'])
    wide = [p['mpfr'] for p in points]
    judge('line water: E_rc - E_raw with 256 bits, hartree', max(abs(corrected(x) - total(x)) for x in wide), F(1, 10 ** 50))
    for j in range(1, 21):
        same_state(wide[j], wide[j - 1], F(1, 100), f'point {j}')
    r = wide[0].results
    # Without the magnitudes of the corrections, which vanish with the residuals of 256 bits.
    parts = [r['energy'][k] for k in ('one_electron', 'two_electron', 'nuclear_repulsion')]
    parts += [r['cc']['ccsd'][k] for k in ('singles', 'same_spin', 'opposite_spin')]
    parts += [r['cc']['triples'][k] for k in ('connected', 'singles', 'fock')]
    scale = sum(abs(F(x['value'])) for x in parts)
    for kind, bits in (('binary32', 24), ('binary64', 53)):
        own = [p[kind] for p in points]
        for j, (x, y) in enumerate(zip(own, wide)):
            same_state(x, y, F(1, 1000), f'{kind} at {j}')
        resolution = 16 * F(2) ** (1 - bits) * max(1, scale)
        errors = [corrected(x) - total(y) for x, y in zip(own, wide)]
        judge(f'  {kind} E_rc, largest of 21 points, hartree', max(map(abs, errors)), 2 * resolution)
        print(f'  {kind} E_rc, half of the spread {float((max(errors) - min(errors)) / 2):.3g} hartree')
        limit = own[0].limit
        noise = 2 * limit('orbital_gradient') + 5 * limit('cc_response') + limit('cc_residual') + limit('cc_multipliers')
        worst = max(abs(a - b) for x, y in zip(own, wide)
                    for a, b in zip(x.numbers(x.results['gradient']), y.numbers(y.results['gradient']), strict=True))
        judge(f'  {kind} gradient, largest of 21 points, hartree/bohr', worst, 2 * noise)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('bin')
    parser.add_argument('work')
    parser.add_argument('mode', choices=('hessian', 'line'))
    parser.add_argument('case', choices=('nh2', 'water'))
    parser.add_argument('--jobs', type=int, default=4)
    options = parser.parse_args()
    if (options.mode, options.case) not in (('hessian', 'nh2'), ('line', 'water')):
        parser.error('hessian nh2 or line water')
    with TemporaryDirectory() as scratch:
        runs = Runs(options.bin, scratch if options.work == '-' else options.work, options.jobs, options.work != '-')
        try:
            (hessian if options.mode == 'hessian' else line)(runs)
        except RuntimeError as error:
            print(f'invalid: {error}')
            runs.pool.shutdown(cancel_futures=True)
            return 1
    return 1 if MISSED else 0


if __name__ == '__main__':
    sys.exit(main())
