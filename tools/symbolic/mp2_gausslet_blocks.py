#!/usr/bin/env python3
"""Second-order energy of a whole gausslet basis from its blocks under reflections, GMP-EQ-107.

Derivation: docs/derivations/gausslet/gausslet-mp2.md, GMP-TR-007. Plan:
docs/verification/gausslet-mp2.md, "Independent checks". It reads the export of one atom or of nuclei
on the z axis from mahoqc-gausslet-scf in binary64 and needs NumPy. All orbitals of the basis are found
by diagonalization of dense blocks: no virtual space, no step, no random vector. Floating-point
arithmetic, no proof.

Tested before the energy: F and V applied to a vector of each block stay in it, and every level of
Pi F Pi in the empty space is above the occupied ones.

Usage: mp2_gausslet_blocks.py DOCUMENT...
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np


def check(good, message):
    if not good:
        raise SystemExit(f'mp2_gausslet_blocks: {message}')


class Basis:
    def __init__(self, path):
        results = json.loads(Path(path).read_text())['results']
        h, folder = results['hamiltonian'], Path(path).parent
        check(h['conventions']['array_type'] == 'binary64', 'the arrays are not binary64')

        def array(x):
            values = np.fromfile(folder/x['file'], '<f8') if 'file' in x else np.array(x['values'], float)
            return values.reshape(x['shape'], order='F')
        self.sets = [axis['set'] for axis in h['axes']]
        self.weights = [array(h['sets'][s]['weights']) for s in self.sets]
        self.kinetic = [array(h['sets'][s]['kinetic']) for s in self.sets]
        self.gaussian = [array(h['sets'][s]['gaussian']) for s in self.sets]
        pairs = h['interaction']['operator']['pairs']
        self.pair = [array(pairs[s]['factors']) for s in self.sets]
        self.omega = array(h['sum']['weights'])
        self.charges = h['system']['charges']
        self.place = [[next(k for k, group in enumerate(axis['nuclei']) if a in group)
                       for a in range(len(self.charges))] for axis in h['axes']]
        self.shape = [len(w) for w in self.weights]
        self.weight = np.einsum('i,j,k->ijk', *self.weights)
        c = array(results['orbitals']['spatial']['coefficients'])
        self.orbitals = [c[:, a].reshape(self.shape, order='F') for a in range(c.shape[1])]
        self.potential = 2*sum(self.v(x*x) for x in self.orbitals)

    @staticmethod
    def product(a, b, c, x):
        x = np.tensordot(a, x, (1, 0))
        x = np.moveaxis(np.tensordot(b, x, (1, 1)), 0, 1)
        return np.tensordot(x, c, (2, 1))

    def v(self, charges):
        y = charges/self.weight
        return sum(w*self.product(*(p[:, :, q] for p in self.pair), y)
                   for q, w in enumerate(self.omega))/self.weight

    def fock(self, x):
        ones = [np.eye(n) for n in self.shape]
        result = self.potential*x
        for axis in range(3):
            result += self.product(*(self.kinetic[a] if a == axis else ones[a] for a in range(3)), x)
        for q, w in enumerate(self.omega):
            for a, charge in enumerate(self.charges):
                result -= charge*w*self.product(*(g[:, :, q, p[a]] for g, p in
                                                  zip(self.gaussian, self.place)), x)
        return result-sum(c*self.v(c*x) for c in self.orbitals)

    def reflected(self, axis):
        """Functions of the axis that are even and odd, in columns with one or two elements, or all
        functions if the operators of this axis have no reflection."""
        n, k = self.shape[axis], self.kinetic[axis]
        attraction = sum(z*self.gaussian[axis][:, :, :, self.place[axis][a]]
                         for a, z in enumerate(self.charges))
        for m in (k, attraction, self.pair[axis]):
            if np.abs(m-m[::-1, ::-1]).max() > 1e-10*np.abs(m).max():
                return [np.eye(n)]
        half, root = n//2, np.sqrt(0.5)
        one = np.eye(n)
        even = [root*(one[i]+one[n-1-i]) for i in range(half)]+([one[half]] if n % 2 else [])
        odd = [root*(one[i]-one[n-1-i]) for i in range(half)]
        return [np.array(even).T, np.array(odd).T]


def summed(weights, factors):
    """sum_q weights[q] A_q x B_q x C_q as a matrix, x slowest."""
    a, b, c = factors
    na, nb, nc = (m.shape[0] for m in factors)
    left = np.einsum('ijq,klq,q->ijklq', a, b, weights).reshape(-1, len(weights))
    whole = (left@c.reshape(-1, len(weights)).T).reshape(na, na, nb, nb, nc, nc)
    return whole.transpose(0, 2, 4, 1, 3, 5).reshape(na*nb*nc, -1)


def whole_energy(path):
    basis = Basis(path)
    parts = [basis.reflected(axis) for axis in range(3)]
    keys = list(itertools.product(*(range(len(p)) for p in parts)))
    generator, worst = np.random.default_rng(1), 0
    for key in keys:
        u = [parts[a][k] for a, k in enumerate(key)]
        x = basis.product(*u, generator.normal(size=[m.shape[1] for m in u]))
        for image in (basis.fock(x), basis.v(x)):
            inside = basis.product(*u, basis.product(*(m.T for m in u), image))
            worst = max(worst, np.abs(image-inside).max()/np.abs(image).max())
    check(worst < 1e-10, f'elements between blocks, {worst:.1e} of the largest')
    for c in basis.orbitals:
        u = [p[0] for p in parts]
        inside = basis.product(*u, basis.product(*(m.T for m in u), c))
        check(np.abs(c-inside).max() < 1e-10, 'an occupied orbital is not even')
    # Canonical occupied orbitals.
    n_o = len(basis.orbitals)
    images = [basis.fock(c) for c in basis.orbitals]
    epsilon = np.array([[np.vdot(a, f) for f in images] for a in basis.orbitals])
    levels, turn = np.linalg.eigh((epsilon+epsilon.T)/2)
    occupied = [sum(turn[a, i]*c for a, c in enumerate(basis.orbitals)) for i in range(n_o)]

    # Blocks that differ by an exchange of equal axes have equal energies.
    def standard(key):
        for a, b in ((0, 1), (1, 2), (0, 1)):
            if basis.sets[a] == basis.sets[b] and basis.place[a] == basis.place[b] and key[a] > key[b]:
                key = list(key)
                key[a], key[b] = key[b], key[a]
        return tuple(key)
    counts = {}
    for key in keys:
        counts[standard(key)] = counts.get(standard(key), 0)+1
    energy = 0
    for key, count in counts.items():
        u = [parts[a][k] for a, k in enumerate(key)]
        # An even function at the sites of the block.
        first = [np.argmax(np.abs(m), axis=0) for m in u]

        def at(x):
            return x[np.ix_(*first)].ravel()

        def inside(matrices):
            return [np.einsum('ip,ijq,jr->prq', m, x, m, optimize=True) for m, x in zip(u, matrices)]
        v = summed(basis.omega, inside(basis.pair))/at(basis.weight)/at(basis.weight)[:, None]
        fock = np.diag(at(basis.potential))
        ones = [np.eye(m.shape[1]) for m in u]
        for axis in range(3):
            x = [u[a].T@basis.kinetic[a]@u[a] if a == axis else ones[a] for a in range(3)]
            fock += np.kron(np.kron(x[0], x[1]), x[2])
        for a, charge in enumerate(basis.charges):
            fock -= charge*summed(basis.omega, inside([g[:, :, :, p[a]] for g, p in
                                                       zip(basis.gaussian, basis.place)]))
        c = [at(x) for x in occupied]
        for x in c:
            fock -= x[:, None]*v*x
        dropped = 0
        if not any(key):  # the block of the occupied orbitals, which go far above all others
            o = np.array([basis.product(*(m.T for m in u), x).ravel() for x in occupied]).T
            fock -= o@(o.T@fock)
            fock -= (fock@o)@o.T
            fock += 4*np.abs(fock).sum(axis=1).max()*(o@o.T)
            dropped = n_o
        e, x = np.linalg.eigh(fock)
        e, x = e[:len(e)-dropped], x[:, :len(e)-dropped]
        check(e[0] > levels[-1], 'a level of the empty space below an occupied one')
        part = 0
        for i in range(n_o):
            for j in range(i, n_o):
                g = (c[i][:, None]*x).T@(v@(c[j][:, None]*x))
                t = g/(levels[i]+levels[j]-e[:, None]-e)
                part += (1 if i == j else 2)*np.sum(t*(2*g-g.T))
        energy += count*part
        print(f'block {key}, {count} of this kind, {len(fock)} functions, lowest level {e[0]:.6f}: '
              f'{1000*part:.6f} mEh', flush=True)
    print(f'{Path(path).name}: whole basis {1000*energy:.6f} mEh; elements between blocks {worst:.1e} of the '
          f'largest')
    return float(energy)


if __name__ == '__main__':
    for name in sys.argv[1:]:
        print(repr(whole_energy(name)))
