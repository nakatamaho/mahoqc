#!/usr/bin/env python3
"""Offline M6 check: <pyscf-venv>/bin/python -I tools/blackbox/compare-mp2.py BIN.

Public controls and limits: docs/verification/mp2.md#external-mp2.
No CTest dependency. Exit 1 for mismatch/unmatched state, 2 for tool errors.
"""

import argparse
from importlib import import_module, metadata
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

TOOLS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(TOOLS), str(TOOLS / 'blackbox')]
from boundary import Refusal, finish, reason
from mahoqc_regression.scf_checks import ROOT, projector_distances
from mahoqc_regression.tree import REMOVED_VARIABLES, THREAD_VARIABLES

for key in THREAD_VARIABLES:
    os.environ[key] = '1'
for key in REMOVED_VARIABLES:
    os.environ.pop(key, None)

import numpy as np
from pyscf import mp, scf

m2 = import_module('compare-integrals')
CASES = ('rhf-h2', 'rhf-water', 'rhf-water-core', 'uhf-li', 'uhf-oh', 'uhf-o2')
# M2 spherical calibration; each run must match overlap and kinetic energy.
MAP = {('spherical', 0): {'order': [0], 'signs': [1]},
       ('spherical', 1): {'order': [0, 2, 1], 'signs': [1, 1, 1]}}
SETTINGS = ((1e-13, 1e-9), (1e-14, 1e-11))
BRANCH, ENERGY = 1e-7, 1e-8  # M3 projector and absolute HF gates; same energy gate for MP2


def require(condition, message):
    if not condition:
        raise Refusal(message)


def maximum(array):
    require(np.isfinite(array).all(), 'nonfinite observable')
    return float(np.max(np.abs(array)))


def native(bins, work, program, doc):
    path = work / 'input.json'
    path.write_text(json.dumps(doc), encoding='utf-8')
    proc = subprocess.run([bins / program, path], cwd=work, capture_output=True)
    out = json.loads(proc.stdout)
    require(not proc.returncode and out['status'] == 'success', f'{program}: {out.get("error")}')
    prov = out['provenance']
    require(prov['constants_set'] == 'CODATA2022' and prov['scalar_type']['name'] == 'binary64'
            and prov['threads']['linear_algebra'] == 1, 'numerical context')
    return out


def compare(bins, work, name):
    path = ROOT / 'regressions' / 'M000006' / ('mp2-' + name) / 'input.json'
    doc = json.loads(path.read_text(encoding='utf-8'))
    system = doc['system']
    system['geometry']['file'] = str((path.parent / system['geometry']['file']).resolve())
    out = native(bins, work, 'mahoqc-mp2', doc)
    r = out['results']
    geometry = r['symmetry']['symmetrized_geometry']
    require(geometry['unit'] == 'bohr' and r['symmetry']['geometry_used'] == 'symmetrized', 'geometry')
    atoms = [(a['element'], np.array(a['position'])) for a in geometry['atoms']]
    ints = native(bins, work, 'mahoqc-integrals', {
        'schema': doc['schema'], 'system': system | {'geometry': geometry}, 'numerics': doc['numerics'],
        'basis': doc['basis'] | {'functions': 'spherical'}, 'output': {'inline_limit': 0}})
    shells, info = m2.shells_from_bse(ints, atoms)
    m2.check_shells(shells, ints)
    require(ints['results']['basis'] == r['basis'] and info['file'] == 'sto-3g.json'
            and out['provenance']['data_files'] == ints['provenance']['data_files'], 'basis')
    print(name, out['provenance']['source_revision'], geometry, info['pinned_sha256'], r['electron_counts'])
    mol = m2.pyscf_molecule(atoms, m2.nwchem_basis(atoms, shells), False,
                            system['charge'], system['multiplicity'])
    require(not mol.cart and not mol.symmetry and np.array_equal(mol.atom_coords(unit='Bohr'),
                                                                [xyz for _, xyz in atoms]), 'sites')
    first = [s['first_spherical_function'] for s in r['basis']['shells']]
    perm, signs = m2.signed_permutation(shells, 'spherical', first, MAP)
    mapping = np.eye(len(perm))[perm] * signs[:, None]
    arrays = ints['results']['spherical']
    overlap = m2.read_side_car(arrays['overlap'], work)
    for key, integral in [('overlap', 'int1e_ovlp'), ('kinetic_energy', 'int1e_kin')]:
        matrix = m2.read_side_car(arrays[key], work)
        error = maximum(matrix - mapping @ mol.intor(integral) @ mapping.T)
        print(key, error)
        require(error <= m2.IDENTIFY_MATCH * maximum(matrix), 'AO map')
    require(r['orthogonalization']['retained_count'] == len(perm)
            and np.min(np.linalg.eigvalsh(overlap)) > out['thresholds']['overlap_eigenvalue'], 'rank')
    rhf = doc['method']['name'] == 'rhf'
    spins = ('alpha', 'beta')
    densities = r['densities']
    left = np.stack([m2.read_side_car(densities['total'], work)/2]*2 if rhf else
                    [m2.read_side_car(densities[k], work) for k in spins])
    result = r['mp2']
    frozen = doc.get('mp2', {}).get('frozen_core', 0)
    require(all(result[k]['frozen'] == list(range(frozen)) for k in spins), 'frozen selection')
    if frozen:
        require(rhf and frozen == 1, 'only the water core is covered')
        core = m2.read_side_car(r['orbitals']['spatial']['coefficients'], work)[:, :1]
    # For the fixed triplet start the unconstrained solve on the requested branch.
    seed = mapping.T @ left @ mapping if name == 'uhf-o2' else None
    previous = None
    for energy, gradient in SETTINGS:
        mf = (scf.RHF if rhf else scf.UHF)(mol)
        mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = energy, gradient, 200
        mf.direct_scf, mf.chkfile, mf.init_guess = False, None, '1e'
        mf.kernel(dm0=seed)
        require(mf.converged, 'SCF convergence')
        seed = mf.make_rdm1()
        right = mapping @ (np.stack([seed/2]*2) if rhf else np.asarray(seed)) @ mapping.T
        distance = projector_distances(left, right, overlap, oh=name == 'uhf-oh')
        dhf = r['energy']['total']['value'] - mf.e_tot
        print('thresholds', energy, gradient, 'projectors', distance.tolist(), 'HF difference', dhf)
        require(maximum(distance) <= BRANCH and abs(dhf) <= ENERGY, 'occupied branch or HF')
        require(all(c.shape == overlap.shape for c in ([mf.mo_coeff] if rhf else mf.mo_coeff)), 'external rank')
        if frozen:
            other = mapping @ mf.mo_coeff[:, :1]
            dc = projector_distances(np.array([core @ core.T]), np.array([other @ other.T]), overlap)
            print('frozen projector', maximum(dc))
            require(mf.mo_occ[0] == 2 and maximum(dc) <= BRANCH, 'frozen branch')
        calc = mp.MP2(mf, frozen=[0] if frozen else None)
        calc.kernel(with_t2=False)
        values = np.array([mf.e_tot, calc.e_corr, calc.e_tot, calc.e_corr_ss, calc.e_corr_os])
        print('HF corr total SS OS (hartree)', values.tolist())
        if previous is not None:
            print('tightening', (values - previous).tolist())
            require(maximum(values - previous) <= ENERGY/10, 'tightening')
        previous = values
    quantities = [r['energy']['total']] + [result[k] for k in ('correlation', 'total', 'same_spin', 'opposite_spin')]
    require(all(q['unit'] == 'hartree' for q in quantities), 'energy units')
    difference = np.array([q['value'] for q in quantities]) - values
    print('MahoQC minus PySCF', difference.tolist(), 'AA and BB separately: not compared')
    require(maximum(difference) <= ENERGY, 'energy mismatch')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bin_dir', type=Path)
    args = parser.parse_args()
    print('PySCF', metadata.version('pyscf'), 'NumPy', np.__version__)
    status = 0
    for case in CASES:
        try:
            with TemporaryDirectory() as work:
                compare(args.bin_dir.resolve(), Path(work), case)
        except Refusal as error:
            print(case, 'failed:', error)
            status = max(status, 1)
        except Exception as error:
            print(case, 'tool error:', reason(error))
            status = 2
    return status


if __name__ == '__main__':
    finish('compare-mp2', main)
