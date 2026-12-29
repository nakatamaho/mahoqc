#!/usr/bin/env python3
"""Offline M9 check: <pyscf-venv>/bin/python -I tools/blackbox/compare-cc.py BIN.

CCSD and CCSD(T) of RHF and UHF references with PySCF's documented interface.
Systems, settings and limits were fixed before the first run:
docs/verification/cc.md#external-cc. The guards on this plan came later. ROHF is not compared, because the
documentation does not say how such a reference is treated.
Exit 1 for a mismatch or an unmatched state, 2 for a tool error, a changed plan
or a run without all systems. Not a CTest
dependency and no source of reference values.
"""

import argparse
from importlib import import_module, metadata
import json
import os
from pathlib import Path
import sys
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
from pyscf import cc, scf

# The native launcher of M6 and the basis transfer and AO calibration of M2.
m6 = import_module('compare-mp2')
m2, require, maximum = m6.m2, m6.require, m6.maximum
# Input, method, multiplicity and frozen orbitals of each spin: the plan, not read from the input.
CASES = (('water-r-triples', 'rhf', 1, 0), ('water-r-core', 'rhf', 1, 1), ('water-2r-triples', 'rhf', 1, 0),
         ('water-2r-core', 'rhf', 1, 1), ('n2-rhf-core', 'rhf', 1, 2), ('nh2-uhf-all', 'uhf', 2, 0),
         ('nh2-uhf-core', 'uhf', 2, 1))
SYSTEMS = 7
SPINS = ('alpha', 'beta')
HF = (1e-13, 1e-11)                          # conv_tol, conv_tol_grad
SETTINGS = ((1e-11, 1e-9), (1e-13, 1e-11))  # conv_tol, conv_tol_normt
ENERGY, BRANCH = 1e-8, 1e-7                  # hartree; projector distance


def check_plan():
    require(len(CASES) == len({name for name, *_ in CASES}) == SYSTEMS, 'the systems are not seven different ones')
    require(len(SETTINGS) == 2 and all(0 < b < a for a, b in zip(*SETTINGS)), 'not two settings, the second tighter')


def five(values):
    require(len(values) == 5 and np.isfinite(np.array(values, dtype=float)).all(), 'not five finite energies')
    return np.array(values, dtype=float)


def compare(bins, work, name, plan, calibration):
    path = m6.ROOT / 'regressions' / 'M000009' / ('cc-' + name) / 'input.json'
    doc = json.loads(path.read_text(encoding='utf-8'))
    system, controls = doc['system'], doc['cc']
    method, frozen = doc['method']['name'], controls.get('frozen_core', 0)
    require((method, system['multiplicity'], frozen) == plan and controls['model'] == 'ccsd(t)', 'input unlike the plan')
    system['geometry']['file'] = str((path.parent / system['geometry']['file']).resolve())
    # Every array in a file, and no other change of the calculation.
    out = m6.native(bins, work, 'mahoqc-cc', doc | {'output': {'inline_limit': 0}})
    r, result = out['results'], out['results']['cc']
    geometry = r['symmetry']['symmetrized_geometry']
    require(geometry['unit'] == 'bohr' and r['symmetry']['geometry_used'] == 'symmetrized', 'geometry')
    atoms = [(a['element'], np.array(a['position'])) for a in geometry['atoms']]
    ints = m6.native(bins, work, 'mahoqc-integrals', {
        'schema': doc['schema'], 'system': system | {'geometry': geometry}, 'numerics': doc['numerics'],
        'basis': doc['basis'] | {'functions': 'spherical'}, 'output': {'inline_limit': 0}})
    shells, info = m2.shells_from_bse(ints, atoms)
    m2.check_shells(shells, ints)
    require(ints['results']['basis'] == r['basis']
            and out['provenance']['data_files'] == ints['provenance']['data_files'], 'basis')
    print(out['provenance']['source_revision'], info['file'], info['pinned_sha256'], geometry, r['electron_counts'])
    mol = m2.pyscf_molecule(atoms, m2.nwchem_basis(atoms, shells), False, system['charge'], system['multiplicity'])
    require(not mol.cart and not mol.symmetry and np.array_equal(mol.atom_coords(unit='Bohr'),
                                                                [xyz for _, xyz in atoms]), 'sites')
    first = [s['first_spherical_function'] for s in r['basis']['shells']]
    perm, signs = m2.signed_permutation(shells, 'spherical', first, calibration)
    mapping = np.eye(len(perm))[perm] * signs[:, None]
    arrays = ints['results']['spherical']
    overlap = m2.read_side_car(arrays['overlap'], work)
    for key, integral in (('overlap', 'int1e_ovlp'), ('kinetic_energy', 'int1e_kin')):
        matrix = m2.read_side_car(arrays[key], work)
        error = maximum(matrix - mapping @ mol.intor(integral) @ mapping.T)
        print(key, error)
        require(error <= m2.IDENTIFY_MATCH * maximum(matrix), 'AO map')
    require(r['orthogonalization']['retained_count'] == len(perm)
            and np.min(np.linalg.eigvalsh(overlap)) > out['thresholds']['overlap_eigenvalue'], 'rank')

    # The branch is that of MahoQC: its density is the start. This is no search for the root.
    rhf = method == 'rhf'
    left = np.stack([m2.read_side_car(r['densities']['total'], work) / 2] * 2 if rhf else
                    [m2.read_side_car(r['densities'][s], work) for s in SPINS])
    seed = mapping.T @ left @ mapping
    mf = (scf.RHF if rhf else scf.UHF)(mol)
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = *HF, 200
    mf.direct_scf, mf.chkfile = False, None
    mf.kernel(dm0=seed.sum(axis=0) if rhf else seed)
    require(mf.converged, 'SCF convergence')
    coefficients = [mapping @ c for c in ([mf.mo_coeff] * 2 if rhf else mf.mo_coeff)]
    require(all(c.shape == overlap.shape for c in coefficients), 'external rank')
    occupied = [np.asarray(mf.mo_occ) > 0] * 2 if rhf else [np.asarray(n) > 0 for n in mf.mo_occ]
    right = np.stack([c[:, n] @ c[:, n].T for c, n in zip(coefficients, occupied)])
    distance = m6.projector_distances(left, right, overlap)
    print('projectors', distance.tolist())
    require(maximum(distance) <= BRANCH, 'occupied branch')
    require(all(result[s]['frozen'] == list(range(frozen)) for s in SPINS), 'frozen selection')
    if frozen:
        native = [m2.read_side_car(r['orbitals'][s if not rhf else 'spatial']['coefficients'], work)[:, :frozen]
                  for s in SPINS]
        distance = m6.projector_distances(np.stack([c @ c.T for c in native]),
                                          np.stack([c[:, :frozen] @ c[:, :frozen].T for c in coefficients]), overlap)
        print('frozen projectors', distance.tolist())
        require(maximum(distance) <= BRANCH, 'frozen branch')

    previous = None
    for energy, amplitude in SETTINGS:
        solver = (cc.RCCSD if rhf else cc.UCCSD)(mf, frozen=frozen or None)
        solver.conv_tol, solver.conv_tol_normt, solver.max_cycle = energy, amplitude, 200
        solver.kernel()
        require(solver.converged, 'CCSD convergence')
        # The documented mask is False for a frozen orbital, for UHF one mask for each spin.
        masks = [solver.get_frozen_mask()] * 2 if rhf else solver.get_frozen_mask()
        require(len(masks) == 2 and all(list(m) == [k >= frozen for k in range(len(perm))] for m in masks),
                'frozen orbitals of the external run')
        correction = float(solver.ccsd_t())
        values = five([mf.e_tot, solver.e_corr, solver.e_tot, correction, solver.e_tot + correction])
        print('thresholds', energy, amplitude, 'HF, CCSD correlation, CCSD, (T), CCSD(T) (hartree)', values.tolist())
        if previous is not None:
            print('tightening', (values - previous).tolist())
            require(maximum(values - previous) <= ENERGY / 10, 'tightening')
        previous = values
    quantities = [r['energy']['total'], result['ccsd']['correlation'], result['ccsd']['total'],
                  result['triples']['correction'], result['triples']['total']]
    require(all(q['unit'] == 'hartree' for q in quantities), 'energy units')
    difference = five([q['value'] for q in quantities]) - values
    print('MahoQC minus PySCF', difference.tolist())
    require(maximum(difference) <= ENERGY, 'energy mismatch')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bin_dir', type=Path)
    bins = parser.parse_args().bin_dir.resolve()
    print('PySCF', metadata.version('pyscf'), 'NumPy', np.__version__)
    try:
        check_plan()
    except Refusal as error:
        print('plan:', error)
        return 2
    status = completed = 0
    with TemporaryDirectory() as work:
        calibration = {('spherical', l): m2.calibrate(bins / 'mahoqc-integrals', 'spherical', l, Path(work))
                       for l in (0, 1, 2)}
    for case, *plan in CASES:
        print(case)
        try:
            with TemporaryDirectory() as work:
                compare(bins, Path(work), case, tuple(plan), calibration)
            completed += 1
        except Refusal as error:
            print(case, 'failed:', error)
            status = max(status, 1)
        except Exception as error:
            print(case, 'tool error:', reason(error))
            status = 2
    print('systems compared:', completed, 'of', SYSTEMS)
    return status or (0 if completed == SYSTEMS else 2)


if __name__ == '__main__':
    finish('compare-cc', main)
