#!/usr/bin/env python3
"""Offline M8 check: <pyscf-venv>/bin/python -I tools/blackbox/compare-rdm.py BIN.

Documented conventions and a priori limits: docs/verification/rdm.md#external-rdm.
Exit 1 for a mismatch, 2 for a tool error. Not a CTest dependency.
"""

import argparse
from importlib import import_module, metadata
from itertools import combinations, product
import json
from math import comb, factorial
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path[:0] = [str(Path(__file__).resolve().parent)]
from boundary import Refusal, finish, reason
m7 = import_module('compare-ci')  # sets one thread before NumPy is loaded

import numpy as np
from pyscf import ci, fci, mcscf

m2, m6, require, maximum = m7.m2, m7.m6, m7.require, m7.maximum
# Name, regression input, highest order compared.
CASES = (('fci-water', 'density-fci-water', 4), ('casci-water', 'density-casci-water', 4),
         ('fci-o2', 'density-fci-o2', 2), ('cisd-water', 'density-cisd-water', 2))
UNIT, UNIT_CISD, ORTHOGONAL = 3e-7, 3e-6, 1e-7
GAP, GAP_CISD = 0.01, 0.1


def agree(what, native, external, limit):
    native, external = np.asarray(native), np.asarray(external)
    require(native.shape == external.shape, f'{what}: shape')
    difference = maximum(native - external)
    print(f'  {what}: {difference:.3e} (limit {limit:.1e})')
    require(difference <= limit, f'{what}: mismatch')


# MahoQC files, from docs/design/side-car-format.md: blocks of k_alpha = 0..k, the upper
# triangle by columns, tuples ordered by the largest orbital first.
def packed_blocks(description, work, n, order):
    require(description['packing'] == {'order': order, 'orbitals': n}, 'packing')
    data, blocks, start = m2.read_side_car(description, work), [], 0
    for m in range(order + 1):
        size = comb(n, m) * comb(n, order - m)
        block = np.zeros((size, size))
        rows, columns = np.tril_indices(size)  # column by column of the upper triangle
        block[columns, rows] = data[start:start + len(rows)]
        start += len(rows)
        blocks.append(block + np.triu(block, 1).T)
    require(start == len(data), 'packed length')
    return blocks


def signed_positions(n, k):
    """Position and sign of every tuple of k orbitals; sign 0 for a repeated orbital."""
    places, signs = np.zeros((n,) * k, int), np.zeros((n,) * k)
    for t in product(range(n), repeat=k):
        if len(set(t)) == k:
            places[t] = sum(comb(p, i + 1) for i, p in enumerate(sorted(t)))
            signs[t] = (-1) ** sum(t[i] > t[j] for i, j in combinations(range(k), 2))
    return places.ravel(), signs.ravel()


def full_block(block, n, m, order):
    """All tuples (alpha part, beta part), axes P_1..P_k, Q_1..Q_k."""
    pa, sa = signed_positions(n, m)
    pb, sb = signed_positions(n, order - m)
    place = (pa[:, None] + comb(n, m) * pb).ravel()
    sign = (sa[:, None] * sb).ravel()
    return (sign[:, None] * block[np.ix_(place, place)] * sign).reshape((n,) * (2 * order))


def spin_summed(blocks, n, order):
    """Sum over spin assignments. Moving the alpha positions to the front permutes the
    upper and the lower tuple alike, so the signs cancel."""
    total = np.zeros((n,) * (2 * order))
    for m in range(order + 1):
        tensor = full_block(blocks[m], n, m, order)
        for alpha in combinations(range(order), m):
            front = list(alpha) + [i for i in range(order) if i not in alpha]
            back = np.argsort(front)
            total += tensor.transpose(list(back) + [order + i for i in back])
    return total


# PySCF arrays: dm[p,q,r,s,...] = <p^+ r^+ ... s q>, but 1pdm[p,q] = <q^+ p>.
def external_tensor(array, U):
    """Creation indices first, then annihilation indices, in MahoQC orbitals."""
    array = np.asarray(array)
    order = array.ndim // 2
    result = array.T if order == 1 else array.transpose(
        [2 * i for i in range(order)] + [2 * i + 1 for i in range(order)])
    for axis in range(2 * order):
        result = np.moveaxis(np.tensordot(U, result, (1, axis)), 0, axis)
    return result


def check_trace(what, tensor, electrons, limit):
    n, order = tensor.shape[0], tensor.ndim // 2
    value = np.trace(tensor.reshape(n**order, n**order))
    expected = factorial(electrons) // factorial(electrons - order) if order <= electrons else 0
    require(abs(value - expected) <= limit * n**order, f'{what}: external trace {value}, expected {expected}')


def conditions(ga, gb, aa, ab, bb):
    """Lowest eigenvalues of RDM-EQ-016 to RDM-EQ-018 from the spin-resolved matrices."""
    n = len(ga)
    zero, one = np.zeros((n, n)), np.eye(2 * n)
    gamma = np.block([[ga, zero], [zero, gb]])
    G2 = np.zeros((2 * n,) * 4)
    a, b = slice(0, n), slice(n, 2 * n)
    G2[a, a, a, a], G2[b, b, b, b], G2[a, b, a, b] = aa, bb, ab
    G2[b, a, b, a] = ab.transpose(1, 0, 3, 2)
    G2[a, b, b, a] = -ab.transpose(0, 1, 3, 2)
    G2[b, a, a, b] = -ab.transpose(1, 0, 2, 3)
    term = lambda left, right, order: np.einsum(f'{left},{right}->{order}', one, gamma)  # noqa: E731
    # Lower case: p q r s are P Q R S; gamma[upper, lower].
    Q2 = (np.einsum('pr,qs->pqrs', one, one) - np.einsum('ps,qr->pqrs', one, one)
          - term('pr', 'sq', 'pqrs') - term('qs', 'rp', 'pqrs') + term('ps', 'rq', 'pqrs')
          + term('qr', 'sp', 'pqrs') + G2.transpose(2, 3, 0, 1))
    G = term('pr', 'qs', 'pqrs') - np.einsum('qrsp->pqrs', G2)
    rows, columns = np.triu_indices(2 * n, 1)
    lowest = lambda x: float(np.linalg.eigvalsh((x + x.T) / 2)[0])  # noqa: E731
    pairs = lambda x: x[rows, columns][:, rows, columns]  # noqa: E731
    return {'one_particle': lowest(gamma), 'one_hole': lowest(one - gamma), 'p': lowest(pairs(G2)),
            'q': lowest(pairs(Q2)), 'g': lowest(G.reshape(4 * n * n, -1))}


def complete_solver(n, electrons):
    solver = fci.direct_spin1.FCI()
    dimension = comb(n, electrons[0]) * comb(n, electrons[1])
    solver.pspace_size, solver.davidson_only, solver.conv_tol = dimension, False, 1e-13
    return solver, dimension


def isolation(spectrum, energy, least):
    distances = np.sort(np.abs(spectrum - energy))
    require(distances[0] <= m7.ENERGY, 'no external root at the MahoQC energy')
    require(distances[1] >= least, f'root is not isolated: {distances[1]}')
    print('  isolation', distances[1])
    return int(np.argmin(np.abs(spectrum - energy)))


def compare(bins, work, name, case, highest):
    path = m6.ROOT / 'regressions' / 'M000008' / case / 'input.json'
    doc = json.loads(path.read_text(encoding='utf-8'))
    doc['system']['geometry']['file'] = str((path.parent / doc['system']['geometry']['file']).resolve())
    request = doc['ci']
    if name != 'casci-water':
        request['frozen_core'] = 0  # the entire space
    if name == 'cisd-water':
        request['roots'] = 1
    request['density'] = {'max_order': highest, 'write': list(range(1, highest + 1)),
                          'transitions': name == 'casci-water'}
    (work / 'input.json').write_text(json.dumps(doc), encoding='utf-8')
    proc = subprocess.run([bins / 'mahoqc-ci', 'input.json'], cwd=work, capture_output=True)
    out = json.loads(proc.stdout)
    require(not proc.returncode and out['status'] == 'success', f"mahoqc-ci: {out.get('error')}")
    prov, result = out['provenance'], out['results']['ci']
    require(prov['constants_set'] == 'CODATA2022' and prov['scalar_type']['name'] == 'binary64'
            and prov['threads']['linear_algebra'] == 1, 'numerical context')
    target = (3, 2) if name == 'fci-o2' else (1, 0)
    require((result['method'], result['multiplicity'], result['twice_ms']) == (request['method'], *target),
            'native target')
    inactive = 3 if name == 'casci-water' else 0
    mf, coeff, overlap = m7.matched_reference(bins, work, doc, out, inactive)
    density, roots = result['density'], result['roots']
    # `zip` below would drop unmatched roots.
    expected = 2 if name == 'casci-water' else 1
    require(len(roots) == len(density['roots']) == expected, 'root count')
    require([entry['root'] for entry in density['roots']] == list(range(expected)), 'root order')
    n = len(result['orbitals']['active'])
    electrons = density['electrons']['alpha'], density['electrons']['beta']
    require(electrons[0] - electrons[1] == target[1]
            and sum(electrons) == result['orbitals']['active_electrons'], 'electrons')
    window = slice(inactive, inactive + n)
    own = m2.read_side_car(out['results']['orbitals']['spatial']['coefficients'], work)[:, window]
    U = own.T @ overlap @ coeff[:, window]
    agree('orbital alignment', U.T @ U, np.eye(n), ORTHOGONAL)

    # The complete external spectrum of the determinant space.
    solver, dimension = complete_solver(n, electrons)
    solver.nroots = dimension if dimension <= 400 else 8
    cas = mcscf.CASCI(mf, n, electrons)
    cas.canonicalization, cas.fcisolver = False, solver
    cas.kernel()
    require(np.array_equal(cas.mo_coeff, mf.mo_coeff) and np.all(solver.converged), 'external CASCI')
    spectrum, vectors = np.atleast_1d(cas.e_tot), cas.ci
    # A missing level could hide the neighbour of a root.
    require(solver.nroots > expected and spectrum.shape == (solver.nroots,) and len(vectors) == solver.nroots,
            'incomplete external spectrum')
    print('  dimension', dimension, 'lowest', spectrum[:4].tolist())
    unit = UNIT
    if name == 'cisd-water':
        unit = UNIT_CISD
        cisd = ci.CISD(mf)
        cisd.conv_tol = 1e-13
        cisd.kernel()
        require(cisd.converged, 'CISD convergence')
        gap = spectrum[1] - cisd.e_tot
        print('  isolation, lower bound', gap)
        require(gap >= GAP_CISD, 'root is not isolated')
        m7.energies(name, roots, cisd.e_tot)

    chosen, places = [], []
    for index, (root, entry) in enumerate(zip(roots, density['roots'])):
        print(' root', index)
        if name == 'cisd-water':
            spin = None
            matrices = [cisd.make_rdm1(), cisd.make_rdm2()]
        else:
            energy = root['energy']['value']
            place = isolation(spectrum, energy, GAP)
            require(place not in places, 'two roots match one external level')
            places.append(place)
            m7.energies(name, [root], spectrum[place])
            vector = vectors[place]
            chosen.append(vector)
            spin = solver.make_rdm12s(vector, n, electrons)
            matrices = list(solver.make_rdm12(vector, n, electrons))
            if highest == 4:
                # The calls of the user guide; the lower orders are returned too.
                three = fci.rdm.reorder_dm123(*fci.rdm.make_dm123('FCI3pdm_kern_sf', vector, vector, n, electrons))
                four = fci.rdm.reorder_dm1234(*fci.rdm.make_dm1234('FCI4pdm_kern_sf', vector, vector, n, electrons))
                matrices += [three[2], four[3]]
        cars = entry['side_cars']
        native = {k: packed_blocks(cars[f'ci_rdm{k}_root{index}'], work, n, k) for k in range(1, highest + 1)}
        for k, matrix in enumerate(matrices, 1):
            require(matrix.shape == (n,) * (2 * k), 'external shape')
            other = external_tensor(matrix, U)
            limit = 2**k * unit
            check_trace(f'order {k}', other, sum(electrons), limit)
            agree(f'spin-summed order {k}, from the packed file', spin_summed(native[k], n, k), other, limit)
            if k <= 2:
                summed = m2.read_side_car(cars[f'ci_rdm{k}_sum_root{index}'], work)
                agree(f'spin-summed order {k}, from its own file', summed, other, limit)
            if k == 1:
                occupations = np.sort([x for b in entry['natural_occupations'] for x in b['occupations']])
                agree('natural occupations', occupations, np.linalg.eigvalsh((other + other.T) / 2), 2 * unit)
        if spin:
            (ga, gb), (aa, ab, bb) = ([external_tensor(x, U) for x in part] for part in spin)
            for label, m, k, other in (('alpha', 1, 1, ga), ('beta', 0, 1, gb), ('alpha alpha', 2, 2, aa),
                                       ('alpha beta', 1, 2, ab), ('beta beta', 0, 2, bb)):
                agree(f'spin block {label}', full_block(native[k][m], n, m, k), other, unit)
            for key, value in conditions(ga, gb, aa, ab, bb).items():
                agree(f'lowest eigenvalue {key}', entry['lowest_eigenvalues'][key], value,
                      unit if key.startswith('one') else 2 * n * unit)

    pairs = density.get('transitions', [])
    require(len(pairs) == (1 if name == 'casci-water' else 0), 'pair count')
    if pairs:
        # The documentation leaves the index order open: only quantities that a
        # transposition does not change.
        require((pairs[0]['bra'], pairs[0]['ket']) == (0, 1), 'pair')
        own = m2.read_side_car(pairs[0]['side_car'], work)
        external = [U @ x @ U.T for x in solver.trans_rdm1s(chosen[0], chosen[1], n, electrons)]
        left = np.stack([own[:, :, s] + own[:, :, s].T for s in (0, 1)]) / 2
        right = np.stack([x + x.T for x in external]) / 2
        require(maximum(left) > 100 * unit, 'symmetric part too small for a sign')
        sign = np.sign(np.sum(left * right))
        agree('transition, symmetric part', left, sign * right, unit)
        for s, label in enumerate(('alpha', 'beta')):
            agree(f'transition, singular values {label}', np.linalg.svd(own[:, :, s], compute_uv=False),
                  np.linalg.svd(external[s], compute_uv=False), unit)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bin_dir', type=Path)
    args = parser.parse_args()
    print('PySCF', metadata.version('pyscf'), 'NumPy', np.__version__)
    status = 0
    for name, case, highest in CASES:
        print(name)
        try:
            with TemporaryDirectory() as work:
                compare(args.bin_dir.resolve(), Path(work), name, case, highest)
        except Refusal as error:
            print(name, 'failed:', error)
            status = max(status, 1)
        except Exception as error:
            print(name, 'tool error:', reason(error))
            status = 2
    print('exit status', status)
    return status


if __name__ == '__main__':
    finish('compare-rdm', main)
