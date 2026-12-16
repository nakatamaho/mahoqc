#!/usr/bin/env python3
"""Offline M5 black-box check; see docs/verification/gradients.md#black-box-comparison-plan.

Run with <pyscf-venv>/bin/python -I and the directory of MahoQC executables.
Exit 0 for agreement, 1 for a missed limit or unmatched state, 2 for tool errors.
No external optimizer, basis library, source links or CTest dependency.
"""

import argparse
from importlib import import_module
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

TOOLS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(TOOLS), str(TOOLS / 'blackbox')]
from mahoqc_regression.tree import REMOVED_VARIABLES, THREAD_VARIABLES
from mahoqc_regression.scf_checks import ROOT, projector_distances

for key in THREAD_VARIABLES:
    os.environ[key] = '1'
for key in REMOVED_VARIABLES:
    os.environ.pop(key, None)

import numpy as np
import pyscf
from pyscf import grad, hessian, scf

m2 = import_module('compare-integrals')
# D8; projector gate from the M3 black-box protocol.
G, H, NU, BRANCH = 1e-8, 1e-7, 1e-2, 1e-7
SETTINGS = ((1e-13, 1e-9, 1e-10), (1e-14, 1e-11, 1e-12))
# The preliminary gradient gate does not resolve differences divided by 2h.
ROHF_DIFFERENCES = SETTINGS + ((1e-14, 1e-12, 1e-12), (1e-14, 1e-13, 1e-12))


def maximum(x):
    if not np.isfinite(x).all():
        raise ValueError('nonfinite observable')
    return float(np.max(np.abs(x)))


def native(bins, work, name, doc):
    path = work / 'input.json'
    path.write_text(json.dumps(doc), encoding='utf-8')
    result = subprocess.run([bins / ('mahoqc-' + name), path], cwd=work, capture_output=True)
    output = json.loads(result.stdout)
    if result.returncode or output['status'] != 'success':
        raise RuntimeError(f'{name}: {output.get("error")}')
    return output


def request(case):
    path = ROOT / 'regressions' / 'M000005' / case / 'input.json'
    doc = json.loads(path.read_text(encoding='utf-8'))
    geometry = doc['system']['geometry']
    geometry['file'] = str((path.parent / geometry['file']).resolve())
    return doc


def spectrum(matrix, positions, masses):
    # FRQ-EQ-002 through FRQ-EQ-005. Use the reported electron masses and
    # the CODATA2022 factor tabulated in docs/design/units-and-constants.md.
    centered = positions - np.average(positions, weights=masses, axis=0)
    scale = np.sqrt(masses).repeat(3)
    rigid = [np.tile(axis, len(masses)) for axis in np.eye(3)]
    rigid.extend(np.cross(axis, centered).ravel() for axis in np.eye(3))
    vectors = np.array(rigid) * scale
    _, _, vt = np.linalg.svd(vectors, full_matrices=True)
    internal = vt[np.linalg.matrix_rank(vectors):] / scale
    theta = np.linalg.eigvalsh(internal @ matrix @ internal.T)
    return np.sign(theta) * np.sqrt(abs(theta)) * 219474.63136314


def solve(mol, method, settings, seed=None):
    solver = {'rhf': scf.RHF, 'uhf': scf.UHF, 'rohf': scf.ROHF}[method](mol)
    solver.conv_tol, solver.conv_tol_grad, solver.conv_tol_cpscf = settings
    solver.max_cycle, solver.init_guess = 200, '1e'
    solver.direct_scf, solver.chkfile = False, None
    solver.kernel(dm0=seed)
    if not solver.converged:
        raise ValueError(f'{method}: external SCF not converged')
    return solver


def gradient(solver, method):
    module = {'rhf': grad.rhf, 'uhf': grad.uhf, 'rohf': grad.rohf}[method]
    return module.Gradients(solver).kernel()


def external_hessian(solver, method, atoms, molecule, step, settings, check_endpoint):
    n = len(atoms)
    if method != 'rohf':
        module = hessian.rhf if method == 'rhf' else hessian.uhf
        blocks = module.Hessian(solver).kernel()
        if blocks.shape != (n, n, 3, 3):
            raise ValueError('unexpected Hessian axes')
        return blocks.transpose(0, 2, 1, 3).reshape(3*n, 3*n)
    # No documented ROHF analytic Hessian. Carry the matched reference
    # density to both sides of every central difference (FRQ-EQ-001).
    seed = solver.make_rdm1()
    columns = []
    for k, direction in enumerate(np.eye(3*n)):
        pair = []
        for h in (step, -step):
            shifted = [(a, xyz + h*d) for (a, xyz), d in zip(atoms, direction.reshape(n, 3))]
            mol = molecule(shifted)
            mf = solve(mol, method, settings, seed)
            pair.append(gradient(mf, method).ravel())
            check_endpoint(shifted, mol, mf, pair[-1])
        columns.append((pair[0] - pair[1]) / (2*step))
        print('ROHF column', k, 'gradient pair', pair[0].tolist(), pair[1].tolist())
    raw = np.array(columns)
    return (raw + raw.T) / 2


def compare(bins, work, calibration, label, doc, task):
    method = doc['method']['name']
    output = native(bins, work, task, doc)
    r = output['results']
    frequency = task == 'frequencies'
    optimum = task == 'optimize'
    point = r['reference'] if frequency else r
    geometry = point['final_geometry' if optimum else 'geometry']
    g = np.array(point['final_gradient' if optimum else 'gradient']['values'])
    if geometry['unit'] != 'bohr' or output['provenance']['constants_set'] != 'CODATA2022':
        raise ValueError('unexpected units')
    atoms = [(a['element'], np.array(a['position'])) for a in geometry['atoms']]
    system = doc['system'] | {'geometry': geometry}
    single = doc | {'system': system, 'symmetry': {'enabled': False}}
    if frequency:
        # Frequencies do not export orbitals. Identify the branch by a fresh
        # gradient at the actual reference and check agreement before use.
        state = native(bins, work, 'scf-gradient', single)['results']
        if maximum(g - state['gradient']['values']) > G:
            raise ValueError('unmatched MahoQC frequency reference')
    else:
        state = r['final_scf'] if optimum else r
    densities = state['densities']
    spins = np.stack([m2.read_side_car(densities[k], work) for k in ('alpha', 'beta')]
                     if method != 'rhf' else [m2.read_side_car(densities['total'], work)/2]*2)
    integral_input = {k: single[k] for k in ('schema', 'system', 'basis', 'numerics')}
    integral_input['basis'] = doc['basis'] | {'functions': 'spherical'}
    integral_input['output'] = {'inline_limit': 0}
    ints = native(bins, work, 'integrals', integral_input)
    shells, info = m2.shells_from_bse(ints, atoms)
    m2.check_shells(shells, ints)
    record = state['basis']
    if record['function_kinds'] != ['spherical']:
        raise ValueError('basis mismatch')
    basis = m2.nwchem_basis(atoms, shells)

    def molecule(sites):
        mol = m2.pyscf_molecule(sites, basis, False, system['charge'], system['multiplicity'])
        if mol.cart or mol.symmetry or not np.array_equal(mol.atom_coords(unit='Bohr'), [x for _, x in sites]):
            raise ValueError('geometry mismatch')
        return mol

    mol = molecule(atoms)
    first = [s['first_spherical_function'] for s in record['shells']]
    perm, sign = m2.signed_permutation(shells, 'spherical', first, calibration)

    def mapped(matrix):
        return matrix[np.ix_(perm, perm)] * np.outer(sign, sign)

    def check_basis(mol, integrals, reference):
        arrays = integrals['results']['spherical']
        metric = m2.read_side_car(arrays['overlap'], work)
        kinetic = m2.read_side_car(arrays['kinetic_energy'], work)
        s = mapped(mol.intor('int1e_ovlp'))
        ds = maximum(s - metric)
        dt = maximum(mapped(mol.intor('int1e_kin')) - kinetic)
        print('S/T', ds, dt)
        if (reference['basis'] != record or integrals['results']['basis'] != record
                or ds > m2.IDENTIFY_MATCH * maximum(metric) or dt > m2.IDENTIFY_MATCH * maximum(kinetic)
                or reference['orthogonalization']['dropped_count']
                or np.min(np.linalg.eigvalsh(s)) < output['thresholds']['overlap_eigenvalue']):
            raise ValueError('unmatched AO map or rank')
        return metric

    print(label, 'bohr', geometry['atoms'], info['pinned_sha256'], output['provenance']['source_revision'])
    overlap = check_basis(mol, ints, state)

    def check_endpoint(sites, mol, mf, grad_value):
        # For a tilted OH, put its axis along z before M3 azimuth alignment.
        # Only the O p shell rotates. Its native order is x,z,y.
        shifted = {'unit': 'bohr', 'atoms': [{'element': a, 'position': x.tolist()} for a, x in sites]}
        data = single | {'system': system | {'geometry': shifted}}
        ref = native(bins, work, 'scf-gradient', data)['results']
        left = np.stack([m2.read_side_car(ref['densities'][k], work) for k in ('alpha', 'beta')])
        right = np.stack([mapped(d) for d in mf.make_rdm1()])
        z = sites[1][1] - sites[0][1]
        z /= np.linalg.norm(z)
        x = np.cross([0, 1, 0], z)
        x /= np.linalg.norm(x)
        frame = np.eye(6)
        frame[np.ix_([2, 4, 3], [2, 4, 3])] = [x, np.cross(z, x), z]
        ij = integral_input | {'system': data['system']}
        metric = check_basis(mol, native(bins, work, 'integrals', ij), ref)
        distance = maximum(projector_distances(frame @ left @ frame.T, frame @ right @ frame.T,
                                               frame @ metric @ frame.T, oh=True))
        delta = maximum(grad_value - ref['gradient']['values'])
        print('endpoint projector', distance, 'gradient error', delta)
        if distance > BRANCH or delta > G:
            raise ValueError('unmatched ROHF endpoint')

    previous = None
    seed = None
    passed = True
    sequence = ROHF_DIFFERENCES if frequency and method == 'rohf' else SETTINGS
    for settings in sequence:
        solver = solve(mol, method, settings, seed)
        seed = solver.make_rdm1()
        external = np.stack([mapped(seed/2)]*2 if method == 'rhf' else [mapped(d) for d in seed])
        distance = maximum(projector_distances(spins, external, overlap, oh=len(atoms) == 2))
        if distance > BRANCH:
            raise ValueError(f'projector distance {distance}')
        grad_value = gradient(solver, method).ravel()
        if grad_value.shape != g.shape or g.size != 3 * len(atoms):
            raise ValueError('unexpected gradient shape')
        values = [grad_value]
        limits = [G]
        differences = [g - grad_value]
        if optimum:
            peak, rms = maximum(grad_value), float(np.sqrt(np.mean(grad_value**2)))
            print('max/rms', peak, rms)
            passed &= peak <= output['thresholds']['max_force'] + G and rms <= output['thresholds']['rms_force'] + G
        if frequency:
            h = output['thresholds']['finite_difference_step']
            matrix = external_hessian(solver, method, atoms, molecule, h, settings, check_endpoint)
            masses = np.array([a['mass']['value'] for a in r['masses']])
            nu = spectrum(matrix, np.array([x for _, x in atoms]), masses)
            native_nu = np.array(r['wavenumbers']['values'])
            if nu.shape != native_nu.shape or np.min(nu) <= 100 or np.min(native_nu) <= 100:
                raise ValueError('expected matched modes above 100 cm^-1')
            values.extend([matrix, nu])
            limits.extend([H, NU])
            differences.extend([m2.read_side_car(r['hessian'], work) - matrix, native_nu - nu])
        errors = list(map(maximum, differences))
        print(settings, 'projector', distance, 'errors', errors, flush=True)
        if previous is not None:
            changes = [maximum(a-b) for a, b in zip(values, previous)]
            print('tightening', changes, 'signed differences', [a.tolist() for a in differences])
            if settings == sequence[-1]:
                passed &= all(e <= limit and c <= limit/10 for e, c, limit in zip(errors, changes, limits))
        previous = values
    return passed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bin_dir', type=Path)
    bins = parser.parse_args().bin_dir.resolve()
    print('PySCF', pyscf.__version__, 'NumPy', np.__version__, 'optimized energies: not compared')
    passed = True
    with TemporaryDirectory() as folder:
        work = Path(folder)
        calibration = {('spherical', l): m2.calibrate(bins / 'mahoqc-integrals', 'spherical', l, work)
                       for l in (0, 1)}
        print('AO map', calibration)
        for method in ('rhf', 'uhf', 'rohf'):
            name = method + ('-water-sto3g' if method == 'rhf' else '-oh-sto3g')
            for prefix, task in [('grad', 'scf-gradient'), ('opt', 'optimize'), ('freq', 'frequencies')]:
                label = prefix + '-' + name
                if prefix != 'grad' and method == 'rohf':
                    # Optimize OH on its own ROHF surface, not the UHF minimum.
                    doc = request('opt-uhf-oh-sto3g')
                    doc['method']['name'] = method
                    if prefix == 'freq':
                        doc['system']['geometry'] = native(bins, work, 'optimize', doc)['results']['final_geometry']
                else:
                    doc = request(label)
                try:
                    passed &= compare(bins, work, calibration, label, doc, task)
                except ValueError as error:
                    print(label, error, file=sys.stderr)
                    passed = False
    return int(not passed)


if __name__ == '__main__':
    try:
        sys.exit(main())
    except Exception as error:
        print(f'compare-gradients: {error}', file=sys.stderr)
        sys.exit(2)
