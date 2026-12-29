#!/usr/bin/env python3
"""M4 D: offline, binary64 observable comparison. Run with isolated Python.

Only documented PySCF inputs and outputs. No PySCF basis library or tables.
See docs/verification/symmetry.md for the comparison gates and limitations.
"""

import argparse
from importlib import import_module
from itertools import product
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

TOOLS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(TOOLS), str(TOOLS/'blackbox')]
from boundary import Refusal, finish, reason
from mahoqc_regression.tree import Tree, REMOVED_VARIABLES, THREAD_VARIABLES
from mahoqc_regression.scf_checks import ROOT, occupations, projector_distances, run, spin_densities

for variable in THREAD_VARIABLES:
    os.environ[variable] = '1'
for variable in REMOVED_VARIABLES:
    os.environ.pop(variable, None)

import numpy as np
import pyscf
from pyscf import gto, lib, scf, symm

m2 = import_module('compare-integrals')
m3 = import_module('compare-scf')


def solve(mol, method, counts, seed=None):
    energies = []
    for energy, gradient in m3.SETTINGS:
        mf = {'rhf': scf.RHF, 'uhf': scf.UHF, 'rohf': scf.ROHF}[method](mol)
        mf.conv_tol, mf.conv_tol_grad = energy, gradient
        mf.init_guess, mf.max_cycle = '1e', 200
        mf.direct_scf, mf.chkfile = False, None
        if counts is not None:
            mf.irrep_nelec = counts
        mf.kernel(dm0=seed)
        energies.append(float(mf.e_tot))
        if not mf.converged:
            return None, None, energies
        seed = mf.make_rdm1()
    return mf, np.asarray(seed), energies


def allocations(mol, metric, spins, method):
    """Count spin occupations in documented symmetry spaces, not by name."""
    result = {}
    for name, basis in zip(mol.irrep_name, mol.symm_orb, strict=True):
        q = basis @ np.linalg.inv(np.linalg.cholesky(basis.T@metric@basis).T)
        p = q.T@metric@spins@metric@q
        if np.linalg.norm(p@p-p) > m3.BRANCH_LIMIT:
            raise Refusal('incompatible occupied subspace')
        a, b = (int(round(np.trace(block))) for block in p)
        result[name] = a+b if method == 'rhf' else (a, b)
    return result


def actions(record):
    """Spin-independent s,p AO actions in M2 order; axial groups restricted to signs."""
    s = record['symmetry']
    working = s['working']
    sites = len(s['symmetrized_geometry']['atoms'])
    if 'operations' in working:
        for j, op in enumerate(working['operations']):
            q = np.array(op['matrix']['values']).reshape(3, 3, order='F')
            c = next(i for i, group in enumerate(working['classes']) if j in group)
            chars = {t['species']: sum(m['characters']['values'][c][0] for m in t['members'])
                     for t in s['species']}
            yield op['permutation'], q, chars
    else:
        # All linear fixtures lie on laboratory z. Inversion times a
        # transverse sign gives z reversal (SYM-EQ-008).
        for x, y, z in product((1, -1), repeat=3):
            perm = working['reversal'] if z < 0 else range(sites)
            if perm is None:
                continue
            chars = {'sigma+': 1, 'pi': x+y, 'sigma_g+': 1, 'sigma_u+': z,
                     'pi_u': x+y, 'pi_g': z*(x+y)}
            yield perm, np.diag([x, y, z]), chars


def label_check(mol, mf, method, record, mapping, overlap):
    """Infer signs from returned orbitals; restrict the occupied character."""
    s = record['symmetry']
    shells = record['basis']['shells']
    if mf is None:
        # Standalone: restrict the entire AO space, not a determinant.
        sets = [(np.hstack(mol.symm_orb), np.ones(len(mapping)))]
    elif method == 'uhf':
        sets = zip(mf.mo_coeff, mf.mo_occ, strict=True)
    else:
        sets = [(mf.mo_coeff, mf.mo_occ)]*2
    descriptions = []
    for index, (coeff, occ) in enumerate(sets):
        spin = ('alpha', 'beta')[index]
        names = symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, coeff)
        occupied = occ > (0 if method == 'uhf' else index)
        labels = sorted(set(names))
        actual = [int(np.sum(occupied & (names == name))) for name in labels]
        c = mapping@coeff
        if mf is None:
            for name in labels:
                q = c[:, names == name]
                c[:, names == name] = q@np.linalg.inv(np.linalg.cholesky(q.T@overlap@q).T)
        rows, traces = [], []
        for perm, q, chars in actions(record):
            # Move all radial copies in order. Each non-H has two s and one p.
            t = np.zeros_like(overlap)
            for i, target in enumerate(perm):
                src = [sh for sh in shells if sh['atom'] == i]
                dst = [sh for sh in shells if sh['atom'] == target]
                for left, right in zip(dst, src, strict=True):
                    a, b = left['first_spherical_function'], right['first_spherical_function']
                    if left['angular_momentum'] == 0:
                        t[a, b] = 1
                    else:
                        t[a:a+3, b:b+3] = q[np.ix_([0, 2, 1], [0, 2, 1])]
            u = c.T@overlap@t@c
            signs = [np.sign(np.mean(np.diag(u)[names == name])) for name in labels]
            if np.linalg.norm(u-np.diag([signs[labels.index(n)] for n in names])) > m2.IDENTIFY_MATCH:
                continue
            rows.append(signs)
            if mf is None:
                traces.append(sum(b['copies']*chars[b['species']] for b in s['blocks']))
            else:
                dim = {b['species']: b['dimension'] for b in s['blocks']}
                traces.append(sum(o[spin]//dim[o['species']]*chars[o['species']] for o in s['occupations']))
        order = {'C1': 1, 'Cs': 2, 'Ci': 2, 'C2v': 4, 'D2': 4, 'D2h': 8,
                 'Coov': 4, 'Dooh': 8, 'SO3': 8}[mol.groupname]
        if len(rows) != order or np.linalg.norm(np.array(rows).T@rows-order*np.eye(len(labels))) != 0:
            raise Refusal(f'unresolved axis map {mol.groupname} {rows}')
        predicted = np.array(rows).T@traces/order
        if not np.allclose(predicted, actual, rtol=0, atol=m2.IDENTIFY_MATCH):
            raise Refusal(f'occupied character mismatch {predicted} vs {actual}')
        descriptions.append(dict(zip(map(str, labels), actual)))
    return descriptions


def compare(tree, case, bins, work):
    native = run(tree, case, 'binary64', bins/case.comparison.program, work/'native')
    out = json.loads(native.output_path.read_bytes())
    r = out['results']
    method = out['input'].get('method', {}).get('name')
    if method:
        k, rank, alpha, beta = occupations(native.document['results'])
    else:  # H vertices: standalone comparison stops at detection and basis.
        k = r['orthogonalization']['ao_count']
        rank = r['orthogonalization']['retained_count']
        alpha = beta = k//2
    system = dict(out['input']['system'], geometry=r['symmetry']['symmetrized_geometry'])
    atoms = [(a['element'], a['position']) for a in system['geometry']['atoms']]
    shells, witness = m2.shells_from_bse(out, atoms)
    m2.check_shells(shells, out)
    basis = m2.nwchem_basis(atoms, shells)
    # Do not give identical atoms distinct symmetry labels.
    basis = {symbol: basis[f'{symbol}{j+1}'] for j, (symbol, _) in enumerate(atoms)}
    job = dict(schema=out['input']['schema'], system=system, basis=out['input']['basis'])
    ints = m2.run_mahoqc_document(bins/'mahoqc-integrals', job, work, case.name)['results']
    if ints['basis'] != r['basis'] or ints['basis']['function_kinds'] != ['spherical']:
        raise Refusal('M2 basis mismatch')
    overlap, kinetic = [m2.read_side_car(ints['spherical'][key], work) for key in ('overlap', 'kinetic_energy')]
    first = [s['first_spherical_function'] for s in r['basis']['shells']]
    convention = {('spherical', l): dict(order=m2.documented_component_order('spherical', l), signs=[1]*(2*l+1))
                  for l in (0, 1)}
    perm, signs = m2.signed_permutation(shells, 'spherical', first, convention)
    mapping = np.eye(k)[perm]*signs[:, None]
    energy = None
    if method:
        spins = spin_densities(native)
        seed = mapping.T@spins@mapping
        energy = r['energy']['total']['value']
    print(case.name, atoms, witness['pinned_sha256'], rank, alpha, beta, energy, out['provenance']['source_revision'])
    success = True
    for enabled in (False, True):
        mol = gto.M(atom=atoms, basis=basis, unit='Bohr', cart=False, charge=system['charge'],
                    spin=system['multiplicity']-1, symmetry=enabled, verbose=0)
        group = f'{mol.topgroup}/{mol.groupname}' if enabled else 'off'
        metric = mol.intor('int1e_ovlp')
        ds = np.max(abs(mapping@metric@mapping.T-overlap))
        dt = np.max(abs(mapping@mol.intor('int1e_kin')@mapping.T-kinetic))
        print(group, 'S/T', ds, dt, flush=True)
        if not (np.array_equal(mol.atom_coords(unit='Bohr'), [p for _, p in atoms]) and
                tuple(mol.nelec) == (alpha, beta) and not mol.cart and mol.nao_nr() == k == rank and
                np.min(np.linalg.eigvalsh(metric)) >= out['thresholds']['overlap_eigenvalue'] and
                ds <= m2.IDENTIFY_MATCH*np.max(abs(overlap)) and dt <= m2.IDENTIFY_MATCH*np.max(abs(kinetic))):
            raise Refusal('geometry, basis, counts or rank mismatch')
        if not method:
            if enabled:
                if mol.topgroup != r['symmetry']['detected_group']:
                    raise Refusal('point group mismatch')
                print('AO labels', label_check(mol, None, method, r, mapping, overlap))
            continue
        descended = r['symmetry']['selection'] == 'partial_aufbau'
        counts = allocations(mol, metric, seed, method) if enabled and not descended else None
        print('irrep_nelec', counts)
        for initial in ('1e', 'matched'):
            dm0 = None if initial == '1e' else (seed.sum(axis=0) if method == 'rhf' else seed)
            mf, dm, energies = solve(mol, method, counts, dm0)
            if mf is None:
                print(case.name, group, initial, 'not converged', energies)
                continue
            external = np.stack([dm/2]*2) if method == 'rhf' else dm
            mapped = mapping@external@mapping.T
            axes = mapping
            if '-oh-' in case.name:
                # M3 azimuth convention: one common spatial rotation for
                # both densities AND the orbitals used to identify signs.
                print('raw OH distance', max(projector_distances(spins, mapped, overlap)))
                def frame(pair):
                    beta = pair[1][np.ix_([2, 4], [2, 4])]
                    x, y = np.linalg.eigh(beta)[1][:, -1]
                    rotation = np.eye(k)
                    rotation[np.ix_([2, 4], [2, 4])] = [[x, y], [-y, x]]
                    return rotation
                axes = frame(spins).T@frame(mapped)@mapping
                mapped = axes@external@axes.T
            distance = max(projector_distances(spins, mapped, overlap))
            delta = abs(energies[-1]-energy)
            drift = abs(energies[1]-energies[0])
            spin_diff = 0
            if method == 'uhf':
                squared = float(mf.spin_square()[0])
                spin_diff = abs(squared-r['spin_squared']['value'])
                print('spin', squared, spin_diff)
            print(f'| {case.name[4:]} | {group} | {initial} | {energies[-1]:.15f} | {delta:.2e} | '
                  f'{drift:.2e} | {distance:.2e} |', flush=True)
            if not np.isfinite([distance, delta, drift, spin_diff]).all():
                raise Refusal('nonfinite observable')
            if distance > m3.BRANCH_LIMIT:
                # On these z diatomics transverse p is a separate metric
                # block. For the atom report all three individual p lines.
                indices = [i+j for i, sh in zip(first, shells) if sh['angular_momentum'] == 1
                           for j in ((0, 1, 2) if len(atoms) == 1 else (0, 2))]
                for p in (spins, mapped):
                    print('p populations', np.diagonal(p@overlap, axis1=1, axis2=2)[:, indices])
                continue
            if enabled:
                print('labels', label_check(mol, mf, method, r, axes, overlap))
            if delta > m3.ENERGY_LIMIT or drift > m3.ENERGY_LIMIT/100 or spin_diff > m3.SPIN_LIMIT:
                print('DISAGREEMENT', case.name, group)
                success = False
            break
        else:
            print('UNMATCHED', case.name, group)
            success = False
    return success


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bin_dir', type=Path)
    bins = parser.parse_args().bin_dir.resolve()
    lib.num_threads(1)
    print('PySCF', pyscf.__version__, 'NumPy', np.__version__)
    tree = Tree(ROOT/'regressions')
    cases = [tree.load_case(n) for n in dict(tree.milestones())['M4']]
    if len(cases) != 15:
        raise Refusal('expected the fifteen M4 regressions')
    ok = True
    with TemporaryDirectory() as directory:
        for case in cases:
            if not case.comparison.quantities or case.name.endswith('-off'):
                continue
            try:
                ok &= compare(tree, case, bins, Path(directory))
            except Exception as error:
                print(case.name, reason(error))
                ok = False
    return int(not ok)


if __name__ == '__main__':
    finish('compare-symmetry', main)
