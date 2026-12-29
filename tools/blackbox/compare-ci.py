#!/usr/bin/env python3
"""Offline M7 check: <pyscf-venv>/bin/python -I tools/blackbox/compare-ci.py BIN.

Public interfaces and a priori gates: docs/verification/ci.md#external-ci.
Exit 1 for a mismatch, 2 for a tool error. Not a CTest dependency.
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
from mahoqc_regression.ci_checks import spin_matches
from mahoqc_regression.tree import REMOVED_VARIABLES, THREAD_VARIABLES

for key in THREAD_VARIABLES:
    os.environ[key] = '1'
for key in REMOVED_VARIABLES:
    os.environ.pop(key, None)

import numpy as np
from pyscf import ci, fci, mcscf, scf, tdscf
from pyscf.tools import fcidump

# Reuse the M6 native launcher, M2 basis transfer and calibrated s,p map.
m6 = import_module('compare-mp2')
m2, require, maximum = m6.m2, m6.require, m6.maximum
CASES = ('fci-water', 'fci-nitrogen', 'fci-o2', 'cisd-water', 'cis-water', 'cis-water-triplet', 'casci-water')
ENERGY, FILE_ENERGY, PROJECTOR = 1e-8, 1e-10, 1e-7
# Gate of the CI design for |<S^2> - S(S+1)|, set here and not read from the MahoQC output.
SPIN_SQUARED = 8 * np.sqrt(np.finfo(np.float64).eps)


def requested_target(doc, name):
    request = doc['ci']
    method = request['method']
    reference = doc['system']['multiplicity']
    multiplicity = request.get('multiplicity', reference)
    twice_ms = request.get('twice_ms', multiplicity - 1)
    require(method == name.split('-')[0] and method in ('cis', 'cisd', 'casci', 'fci'), 'unsupported method')
    require(type(multiplicity) is int and type(twice_ms) is int and twice_ms == multiplicity - 1,
            'unsupported projection')
    if name in ('fci-nitrogen', 'fci-o2'):
        require(doc['method']['name'] == 'rohf' and multiplicity == reference == (4 if name == 'fci-nitrogen' else 3),
                'unsupported ROHF target')
    else:
        require(doc['method']['name'] == 'rhf' and reference == 1
                and multiplicity == (3 if name == 'cis-water-triplet' else 1), 'unsupported water target')
    if method == 'casci':
        require((request['active_electrons'], request['active_orbitals']) == (4, 4), 'unsupported CAS')
        inactive = 3  # water: (10 - 4) / 2
    else:
        inactive = request.get('frozen_core', 0)
        require(inactive == (1 if method == 'cisd' else 0), 'unsupported freeze')
    return method, multiplicity, twice_ms, inactive


def checked_roots(result, method, multiplicity, twice_ms):
    require(result.get('method') == method, 'native CI method mismatch')
    for key, expected in [('multiplicity', multiplicity), ('twice_ms', twice_ms)]:
        require(type(result.get(key)) is int and result[key] == expected, f'native CI target mismatch: {key}')
    roots = result.get('roots')
    # CIS requests all labels: 5 occupied x 2 virtual overall, not a per-label cap.
    count = {'cis': 5 * 2, 'cisd': 2}.get(method, 1)
    require(isinstance(roots, list) and len(roots) == count, 'native CI root count')
    for i, root in enumerate(roots):
        squared = root.get('spin_squared')
        require(isinstance(squared, dict) and squared.get('unit') == 'dimensionless', 'native spin unit')
        q, x = squared.get('value'), root.get('spin')
        require(type(q) in (int, float) and type(x) in (int, float)
                and spin_matches((multiplicity - 1) / 2, q, x, SPIN_SQUARED), f'native CI root {i}: spin mismatch')
    return roots


def matched_reference(bins, work, doc, out, inactive):
    r, system = out['results'], doc['system']
    geometry = r['symmetry']['symmetrized_geometry']
    require(geometry['unit'] == 'bohr' and r['symmetry']['geometry_used'] == 'symmetrized', 'geometry')
    atoms = [(a['element'], np.array(a['position'])) for a in geometry['atoms']]
    ints = m6.native(bins, work, 'mahoqc-integrals', {
        'schema': doc['schema'], 'system': system | {'geometry': geometry}, 'numerics': doc['numerics'],
        'basis': doc['basis'] | {'functions': 'spherical'}, 'output': {'inline_limit': 0}})
    shells, info = m2.shells_from_bse(ints, atoms)
    m2.check_shells(shells, ints)
    require(ints['results']['basis'] == r['basis'] and info['file'] == 'sto-3g.json'
            and out['provenance']['data_files'] == ints['provenance']['data_files'], 'basis')
    print(out['provenance']['source_revision'], geometry, info['pinned_sha256'])
    mol = m2.pyscf_molecule(atoms, m2.nwchem_basis(atoms, shells), False,
                            system['charge'], system['multiplicity'])
    require(not mol.cart and not mol.symmetry and np.array_equal(mol.atom_coords(unit='Bohr'),
                                                                [xyz for _, xyz in atoms]), 'sites')
    first = [s['first_spherical_function'] for s in r['basis']['shells']]
    perm, signs = m2.signed_permutation(shells, 'spherical', first, m6.MAP)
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
    mf = (scf.RHF if rhf else scf.ROHF)(mol)
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-14, 1e-11, 200
    mf.direct_scf, mf.chkfile, mf.init_guess = False, None, '1e'
    # Match the constrained triplet branch without imposing external symmetry.
    seed = None
    if doc.get('symmetry', {}).get('occupations'):
        density = m2.read_side_car(r['densities']['total'], work)
        seed = mapping.T @ density @ mapping
    mf.kernel(dm0=seed)
    require(mf.converged and mf.mo_coeff.shape == overlap.shape, 'external convergence/rank')
    coeff = mapping @ mf.mo_coeff
    for spin, cutoff in [('alpha', 0), ('beta', 1)]:
        native = m2.read_side_car(r['densities']['total' if rhf else spin], work) / (2 if rhf else 1)
        occupied = coeff[:, mf.mo_occ > cutoff]
        distance = m6.projector_distances(np.array([native]), np.array([occupied @ occupied.T]), overlap)
        print(spin, 'projector', maximum(distance))
        require(maximum(distance) <= PROJECTOR, 'occupied branch')
    partition = r['ci']['orbitals']
    require(partition['inactive'] == list(range(inactive)) and partition['secondary'] == 0
            and len(partition['active']) == len(perm)-inactive
            and partition['active_electrons'] == sum(mf.mo_occ)-2*inactive, 'active space')
    if inactive:
        core = m2.read_side_car(r['orbitals']['spatial']['coefficients'], work)[:, :inactive]
        other = coeff[:, :inactive]
        distance = m6.projector_distances(np.array([core @ core.T]), np.array([other @ other.T]), overlap)
        print('inactive projector', maximum(distance))
        require(maximum(distance) <= PROJECTOR, 'inactive branch')
    difference = r['energy']['total']['value'] - mf.e_tot
    print('HF', mf.e_tot, 'difference', difference)
    require(abs(difference) <= ENERGY, 'HF energy')
    return mf, coeff, overlap


def energies(name, roots, external, key='energy', limit=ENERGY):
    require(all(root[key]['unit'] == 'hartree' for root in roots), 'unit')
    native = np.sort([root[key]['value'] for root in roots])
    other = np.sort(np.atleast_1d(external))
    require(native.shape == other.shape, 'root count')
    print(name, 'PySCF', other.tolist(), 'MahoQC minus PySCF', (native-other).tolist())
    require(maximum(native-other) <= limit, f'{name}: energy mismatch')


def export(bins, work, roots):
    proc = subprocess.run([bins / 'mahoqc-fcidump', '-'], cwd=work, capture_output=True,
                          input=b'{"source":"run.json","file":"FCIDUMP"}')
    report = json.loads(proc.stdout)
    require(not proc.returncode and report['status'] == 'success', f"FCIDUMP: {report.get('error')}")
    prov = report['provenance']
    # This converter uses no linear algebra backend.
    require(prov['constants_set'] == 'CODATA2022' and prov['scalar_type']['name'] == 'binary64'
            and prov['libraries']['blas_lapack'] == 'none' and prov['threads']['linear_algebra'] is None,
            'converter numerical context')
    data = fcidump.read(str(work / 'FCIDUMP'), verbose=False)
    require((data['NORB'], data['NELEC']) == (4, 4), 'converted dimensions')
    solver = fci.direct_spin1.FCI()
    solver.conv_tol = 1e-13
    total, _ = solver.kernel(data['H1'], data['H2'], data['NORB'], data['NELEC'], ecore=data['ECORE'])
    require(solver.converged, 'file FCI convergence')
    energies('FCIDUMP', roots, total, limit=FILE_ENERGY)


def compare(bins, work, name):
    path = m6.ROOT / 'regressions' / 'M000007' / ('ci-' + name) / 'input.json'
    doc = json.loads(path.read_text(encoding='utf-8'))
    geometry = doc['system']['geometry']
    geometry['file'] = str((path.parent / geometry['file']).resolve())
    if name in ('fci-nitrogen', 'fci-o2'):
        doc['ci']['frozen_core'] = 0  # Compare the entire retained space.
    method, multiplicity, twice_ms, inactive = requested_target(doc, name)
    # Preserve the exact output tokens for the converter.
    (work / 'input.json').write_text(json.dumps(doc), encoding='utf-8')
    proc = subprocess.run([bins / 'mahoqc-ci', 'input.json'], cwd=work, capture_output=True)
    (work / 'run.json').write_bytes(proc.stdout)
    out = json.loads(proc.stdout)
    require(not proc.returncode and out['status'] == 'success', f"mahoqc-ci: {out.get('error')}")
    prov = out['provenance']
    require(prov['constants_set'] == 'CODATA2022' and prov['scalar_type']['name'] == 'binary64'
            and prov['threads']['linear_algebra'] == 1, 'numerical context')
    roots = checked_roots(out['results']['ci'], method, multiplicity, twice_ms)
    mf, _, _ = matched_reference(bins, work, doc, out, inactive)
    if method == 'cis':
        solver = tdscf.TDA(mf)
        solver.singlet = multiplicity == 1
        solver.conv_tol = 1e-11
        solver.kernel(nstates=10)
        require(np.size(solver.converged) == 10 and np.all(solver.converged), 'TDA convergence')
        energies(name, roots, solver.e, 'relative_energy')
    elif method == 'cisd':
        solver = ci.CISD(mf, frozen=inactive)
        solver.conv_tol = 1e-13
        solver.kernel()
        require(solver.converged, 'CISD convergence')
        energies(name, roots[:1], solver.e_tot)
    elif method == 'casci':
        solver = mcscf.CASCI(mf, 4, 4)
        solver.fcisolver.conv_tol = 1e-13
        solver.kernel()
        require(solver.fcisolver.converged, 'CASCI convergence')
        energies(name, roots, solver.e_tot)
        export(bins, work, roots)
    else:
        solver = fci.FCI(mf)
        solver.conv_tol = 1e-13
        total, _ = solver.kernel()
        require(solver.converged, 'FCI convergence')
        energies(name, roots, total)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bin_dir', type=Path)
    args = parser.parse_args()
    print('PySCF', metadata.version('pyscf'), 'NumPy', np.__version__)
    status = 0
    for case in CASES:
        print(case)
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
    finish('compare-ci', main)
