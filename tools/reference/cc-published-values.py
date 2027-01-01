#!/usr/bin/env python3
"""HO2 and F2 with CCSD and CCSD(T) against published energies and geometries: the comparison of
docs/verification/cc-gradients.md, "Part F", "Published values", with its limits.

    python3 tools/reference/cc-published-values.py BUILD/bin WORK energies | ho2 | f2 [--hydrogen SET] [--jobs N]

  energies   HO2: the UHF energy, then four coupled-cluster energies at the printed geometries
  ho2        HO2: four optimized geometries
  f2         F2, cc-pVDZ: two optimized distances

--hydrogen is the s set of hydrogen: `scaled` (default, exponents times 1.2^2, the set of the comparison), `unscaled`, or
`rounded` (the four rounded products that Dunning prints, for the diagnosis made afterwards).
WORK keeps the output of every run; `-` is a directory that is removed. Differences are calculated minus printed, in units
of the last printed digit for HO2 and in pm for F2. Exit status 1 if a limit is missed; with `scaled` this is so for one
number of `energies` and one of `ho2`, as recorded. The basis is ho2-basis.json with its provenance record.
"""
import argparse
from decimal import Decimal as D
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from mp2_path_points import Runs

BOHR = 0.529177210544  # angstrom, CODATA 2022
# Watts, Gauss and Bartlett (1992), p. 5, table 1: HO and OO in angstrom, angle in degrees, energy in hartree.
UHF = (('0.9494', '1.3016', '106.21'), '-150.216913')
# The same (1993), p. 8730, table VI.
HO2 = {('rohf', 'ccsd'): (('0.9727', '1.3365', '104.26'), '-150.602950'),
       ('uhf', 'ccsd'): (('0.9728', '1.3361', '104.27'), '-150.603088'),
       ('rohf', 'ccsd(t)'): (('0.9746', '1.3434', '104.04'), '-150.612361'),
       ('uhf', 'ccsd(t)'): (('0.9746', '1.3434', '104.04'), '-150.612353')}
UNITS = (1e-4, 1e-4, 1e-2)
# Helgaker, Jorgensen and Olsen (2000), p. 828, table 15.5, in pm.
F2 = {'ccsd': '143.18', 'ccsd(t)': '145.75'}
ROUNDED = ('19.2406', '2.8992', '0.6534', '0.1776')  # Dunning (1970), p. 2831, table VI.A, note a
MISSED = []


def judge(what, difference, limit, unit):
    if not abs(difference) <= limit:
        MISSED.append(what)
    print(f'{"met   " if abs(difference) <= limit else "MISSED"} {what}: {difference:+.5g} {unit}, limit {limit:g}', flush=True)


def ho2_basis(hydrogen):
    """The basis section for the atoms O, O, H."""
    basis = json.loads(Path(__file__).with_name('ho2-basis.json').read_text(encoding='utf-8'))
    oxygen, own = ([x for x in basis['shells'] if x['atom'] == atom] for atom in (0, 1))
    s = [x for x in own if x['angular_momentum'] == 0]
    if hydrogen == 'scaled':
        for x in s:
            x['exponents'] = [str(D(e) * D('1.2') ** 2) for e in x['exponents']]
    elif hydrogen == 'rounded':
        s[0]['exponents'], s[1]['exponents'] = list(ROUNDED[:3]), list(ROUNDED[3:])
    return basis | {'shells': oxygen + [x | {'atom': 1} for x in oxygen] + [x | {'atom': 2} for x in own]}


def document(atoms, basis, multiplicity, method, **sections):
    return {'schema': {'name': 'mahoqc-input', 'version': 2},
            'system': {'charge': 0, 'multiplicity': multiplicity, 'geometry': {
                'unit': 'angstrom', 'atoms': [{'element': e, 'position': p} for e, p in atoms]}},
            'basis': basis, 'method': method, 'numerics': {'scalar_type': 'binary64'}} | sections


def ho2(geometry, basis, method, **sections):
    r, turn = float(geometry[0]), math.radians(float(geometry[2]))
    atoms = [('O', ['0', '0', '0']), ('O', [geometry[1], '0', '0']),
             ('H', [repr(r * math.cos(turn)), repr(r * math.sin(turn)), '0'])]
    return document(atoms, basis, 2, method, **sections)


def energies(runs, hydrogen):
    basis = ho2_basis(hydrogen)
    unit = '1e-6 hartree'
    out = runs.submit('scf', ho2(UHF[0], basis, {'name': 'uhf'})).result()
    judge(f'UHF, {hydrogen} hydrogen', float(out.number(out.results['energy']['total']) - Fraction(UHF[1])) * 1e6, 1, unit)
    if MISSED and hydrogen != 'rounded':
        print('no coupled-cluster number is compared')
        return
    asked = {k: runs.submit('cc', ho2(geometry, basis, {'name': k[0]}, cc={'model': k[1]})) for k, (geometry, _) in HO2.items()}
    for key, future in asked.items():
        out = future.result()
        state = {(x['alpha'], x['beta']) for x in out.results['symmetry']['occupations']}
        if state != {(2, 1), (7, 7)}:
            raise RuntimeError(f'{key}: not the state 2A": {state}')
        energy = out.results['cc']['triples' if key[1] == 'ccsd(t)' else 'ccsd']['total']
        judge(f'{key[0]} {key[1]}', float(out.number(energy) - Fraction(HO2[key][1])) * 1e6, 1, unit)


def optimized(out):
    return [[float(x) * BOHR for x in p] for p in out.positions('final_geometry')]


def ho2_geometries(runs, hydrogen):
    basis = ho2_basis(hydrogen)
    asked = {k: runs.submit('optimize', ho2(geometry, basis, {'name': k[0], 'correlation': k[1]}))
             for k, (geometry, _) in HO2.items()}
    for key, future in asked.items():
        o, other, h = optimized(future.result())
        a, b = ([x - y for x, y in zip(p, o)] for p in (h, other))
        found = (math.dist(h, o), math.dist(other, o))
        found += (math.degrees(math.acos(sum(x * y for x, y in zip(a, b)) / (found[0] * found[1]))),)
        for name, x, printed, unit in zip(('r(HO)', 'r(OO)', 'angle'), found, HO2[key][0], UNITS):
            judge(f'{key[0]} {key[1]} {name} {x:.6f}', (x - float(printed)) / unit, 1, 'units')


def f2_distances(runs):
    asked = {}
    for model, printed in F2.items():
        atoms = [('F', ['0', '0', '0']), ('F', ['0', '0', str(D(printed) / 100)])]
        asked[model] = runs.submit('optimize', document(atoms, {'name': 'cc-pvdz'}, 1, {'name': 'rhf', 'correlation': model}))
    for model, future in asked.items():
        x = 100 * math.dist(*optimized(future.result()))
        judge(f'F2 {model} {x:.5f} pm', x - float(F2[model]), 0.01, 'pm')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('bin')
    parser.add_argument('work')
    parser.add_argument('mode', choices=('energies', 'ho2', 'f2'))
    parser.add_argument('--hydrogen', choices=('scaled', 'unscaled', 'rounded'), default='scaled')
    parser.add_argument('--jobs', type=int, default=4)
    options = parser.parse_args()
    with TemporaryDirectory() as scratch:
        runs = Runs(options.bin, scratch if options.work == '-' else options.work, options.jobs, options.work != '-')
        try:
            if options.mode == 'energies':
                energies(runs, options.hydrogen)
            elif options.mode == 'ho2':
                ho2_geometries(runs, options.hydrogen)
            else:
                f2_distances(runs)
        except RuntimeError as error:
            print(f'invalid: {error}')
            runs.pool.shutdown(cancel_futures=True)
            return 1
    return 1 if MISSED else 0


if __name__ == '__main__':
    sys.exit(main())
