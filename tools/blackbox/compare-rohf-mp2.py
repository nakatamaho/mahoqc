#!/usr/bin/env python3
# Offline M10 check: <pyscf-venv>/bin/python -I tools/blackbox/compare-rohf-mp2.py BIN.
#
# Total energies of ROHF determinants and of their second-order energy with PySCF's documented
# interface. Systems, settings and limits: docs/verification/mp2.md#rohf-external. Of the external
# calculation only the two total energies and the convergence flag of the SCF are read; no component,
# amplitude, orbital or frozen orbital. An error shows its type only. Exit 1 for a mismatch or an
# unmatched state, 2 for a tool error or a run without all systems. No CTest dependency and no source
# of reference values.
import sys
sys.tracebacklimit = 0

import argparse
from importlib import import_module, metadata
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

TOOLS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(TOOLS), str(TOOLS / 'blackbox')]
from boundary import Refusal, finish, reason
from mahoqc_regression.tree import REMOVED_VARIABLES, THREAD_VARIABLES

for key in THREAD_VARIABLES:
    os.environ[key] = '1'
for key in REMOVED_VARIABLES:
    os.environ.pop(key, None)

import numpy as np
from pyscf import mp, scf

m6 = import_module('compare-mp2')
m2, require, maximum = m6.m2, m6.require, m6.maximum
SETTINGS = ((1e-13, 1e-9), (1e-14, 1e-11))  # conv_tol, conv_tol_grad
ENERGY = 1e-8                               # hartree, for each total energy
MOLECULES = m6.ROOT / 'regressions' / 'molecules'


def occupied(**species):
    return {'enabled': True, 'occupations': [{'species': name, 'alpha': a, 'beta': b}
                                             for name, (a, b) in species.items()]}


def nh2():
    """1.013 angstrom and 103.2 degrees, the published geometry, in angstrom."""
    x, z = 1.013 * np.sin(np.radians(51.6)), 1.013 * np.cos(np.radians(51.6))
    return {'unit': 'angstrom', 'atoms': [{'element': 'N', 'position': [0, 0, 0]},
                                          {'element': 'H', 'position': [x, 0, z]},
                                          {'element': 'H', 'position': [-x, 0, z]}]}


# Geometry, multiplicity, basis, functions, symmetry, frozen orbitals of each spin.
OXYGEN = json.loads((m6.ROOT / 'regressions/M000009/cc-o2-rohf-core/input.json').read_text())['symmetry']
CASES = {
    'NH2 2B1': (nh2(), 2, '6-31g', 'spherical', occupied(**{'R1.2': (1, 0), 'R1.3': (1, 1), 'R1.4': (3, 3)}), (0, 1)),
    'CH2 3B1': ({'file': str(MOLECULES / 'ch2-triplet.xyz')}, 3, '6-31g*', 'cartesian', {'enabled': True}, (0, 1)),
    'O2': ({'file': str(MOLECULES / 'o2.xyz')}, 3, '6-31g', 'spherical', OXYGEN, (0, 2)),
    'OH': ({'file': str(MOLECULES / 'oh.xyz')}, 2, '6-31g', 'spherical', {'enabled': True}, (0, 1)),
}


def matched_basis(bins, work, base, system, basis, results, calibration):
    """The basis data of this repository for the other program, its molecule, and the map of its functions on those of
    `results`, which overlap and kinetic energy must confirm. `system` has the sites in bohr."""
    sites, kind = system['geometry'], basis['functions']
    require(sites['unit'] == 'bohr', 'geometry')
    atoms = [(a['element'], np.array(a['position'])) for a in sites['atoms']]
    ints = m6.native(bins, work, 'mahoqc-integrals', base | {'system': system, 'basis': basis})
    shells, info = m2.shells_from_bse(ints, atoms)
    m2.check_shells(shells, ints)
    print(info['file'], info['pinned_sha256'], sites)
    data = m2.nwchem_basis(atoms, shells)
    mol = m2.pyscf_molecule(atoms, data, kind == 'cartesian', system['charge'], system['multiplicity'])
    require(mol.cart == (kind == 'cartesian') and not mol.symmetry
            and np.array_equal(mol.atom_coords(unit='Bohr'), [xyz for _, xyz in atoms]), 'sites')
    first = [s[f'first_{kind}_function'] for s in results['basis']['shells']]
    perm, signs = m2.signed_permutation(shells, kind, first, calibration)
    mapping = np.eye(len(perm))[perm] * signs[:, None]
    arrays = ints['results'][kind]
    overlap = m2.read_side_car(arrays['overlap'], work)
    # Cartesian functions of one shell have another norm in the other program.
    scale = np.sqrt(np.diag(overlap) / np.diag(mapping @ mol.intor('int1e_ovlp') @ mapping.T))
    mapping = scale[:, None] * mapping
    for key, integral in (('overlap', 'int1e_ovlp'), ('kinetic_energy', 'int1e_kin')):
        matrix = m2.read_side_car(arrays[key], work)
        error = maximum(matrix - mapping @ mol.intor(integral) @ mapping.T)
        print(key, error, 'scales', sorted({round(float(x), 6) for x in scale}))
        require(error <= m2.IDENTIFY_MATCH * maximum(matrix), 'AO map')
    require(results['orthogonalization']['retained_count'] == len(perm), 'rank')
    return data, mol, mapping


def compare(bins, work, case, calibration):
    geometry, multiplicity, name, kind, symmetry, cores = case
    system = {'geometry': geometry, 'charge': 0, 'multiplicity': multiplicity}
    base = {'schema': {'name': 'mahoqc-input', 'version': 2}, 'numerics': {'scalar_type': 'binary64'},
            'output': {'inline_limit': 0}}
    runs = {core: m6.native(bins, work, 'mahoqc-mp2', base | {
        'system': system, 'basis': {'name': name, 'functions': kind}, 'method': {'name': 'rohf'}, 'symmetry': symmetry,
        'mp2': {'frozen_core': core}}) for core in cores}
    r = runs[0]['results']
    print(runs[0]['provenance']['source_revision'], r['electron_counts'])
    _, mol, mapping = matched_basis(bins, work, base, system | {'geometry': r['symmetry']['symmetrized_geometry']},
                                    {'name': name, 'functions': kind}, r, calibration)
    seed = np.stack([mapping.T @ m2.read_side_car(r['densities'][s], work) @ mapping for s in ('alpha', 'beta')])
    reference = [r['energy']['total']] + [runs[c]['results']['mp2']['total'] for c in cores]
    require(all(q['unit'] == 'hartree' for q in reference), 'energy units')
    previous = None
    for energy, gradient in SETTINGS:
        mf = scf.ROHF(mol)
        mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = energy, gradient, 200
        mf.direct_scf, mf.chkfile = False, None
        mf.kernel(dm0=seed)
        require(mf.converged, 'SCF convergence')
        values = [mf.e_tot]
        for core in cores:
            calculation = mp.MP2(mf, frozen=core or None)
            calculation.kernel()
            values.append(calculation.e_tot)
        values = np.array(values, dtype=float)
        print('thresholds', energy, gradient, 'total energies: ROHF, second order with', cores, 'frozen', values.tolist())
        if previous is not None:
            print('tightening', (values - previous).tolist())
            require(maximum(values - previous) < ENERGY / 10, 'tightening')
        previous = values
    difference = np.array([q['value'] for q in reference]) - previous
    print('MahoQC minus PySCF', difference.tolist())
    require(abs(difference[0]) <= ENERGY, 'another ROHF state')
    require(maximum(difference) <= ENERGY, 'energy mismatch')


def main():
    parser = argparse.ArgumentParser(description='Compare ROHF second-order total energies with PySCF.')
    parser.add_argument('bin_dir', type=Path)
    bins = parser.parse_args().bin_dir.resolve()
    print('PySCF', metadata.version('pyscf'), 'NumPy', np.__version__)
    status = completed = 0
    with TemporaryDirectory() as work:
        calibration = {(kind, l): m2.calibrate(bins / 'mahoqc-integrals', kind, l, Path(work))
                       for kind in ('spherical', 'cartesian') for l in (0, 1, 2)}
    for name, case in CASES.items():
        print(name)
        try:
            with TemporaryDirectory() as work:
                compare(bins, Path(work), case, calibration)
            completed += 1
        except Refusal as error:
            print(name, 'failed:', error)
            status = max(status, 1)
        except Exception as error:
            print(name, 'tool error:', reason(error))
            status = 2
    print('systems compared:', completed, 'of', len(CASES))
    return status or (0 if completed == len(CASES) else 2)


if __name__ == '__main__':
    finish('compare-rohf-mp2', main)
