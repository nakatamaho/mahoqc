#!/usr/bin/env python3
"""Second-order energy of a whole gausslet basis from its blocks under reflections, GMP-EQ-107.

Derivation: docs/derivations/gausslet/gausslet-mp2.md, GMP-TR-007 and GMP-TR-008. Plan:
docs/verification/gausslet-mp2.md, "Independent checks" and "Measurements on full systems". It reads the
export of one atom or of nuclei on the z axis from mahoqc-gausslet-scf in binary64 and needs NumPy. All
orbitals of the basis are found by diagonalization of dense blocks: no random vector. Floating-point
arithmetic, no proof.

  whole DOCUMENT           energy of the whole basis with the diagonal rule
  complete DOCUMENT FINER  the same with complete integrals from the sites of a finer basis, GMP-EQ-108, in
                           the source and in Coulomb and exchange, for the same occupied space, GMP-EQ-013
  remainder DOCUMENT       what one step leaves and what a second one shows, GMP-EQ-007 and GMP-EQ-014, with
                           exact traces, for a space of given functions (--functions) cut to --space
  integrals DOCUMENT FINER single integrals from the finer sites against quadrature of GPB-EQ-010

Tested before an energy: F and V applied to a vector of each block stay in it, they do not change under an
exchange of equal axes, and every level of Pi F Pi in the empty space is above the occupied ones. A block
with the same parity on two equal axes is divided once more, into functions that are even and odd under
the exchange of these axes.
"""
import argparse
import itertools
import json
import math
import os
import time
from pathlib import Path

import numpy as np

SPACING, SHIFT, SECOND_LENGTH = 1.6, 0.5, 1.2  # design, "Sum of exponentials"; formulation, GMP-EQ-014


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
        self.array, self.line, self.axes = array, h['line'], h['axes']
        self.sets = [axis['set'] for axis in h['axes']]
        self.weights = [array(h['sets'][s]['weights']) for s in self.sets]
        self.sites = [array(h['sets'][s]['positions']) for s in self.sets]
        self.kinetic = [array(h['sets'][s]['kinetic']) for s in self.sets]
        self.gaussian = [array(h['sets'][s]['gaussian']) for s in self.sets]
        pairs = h['interaction']['operator']['pairs']
        self.pair = [array(pairs[s]['factors']) for s in self.sets]
        self.omega, self.exponents = array(h['sum']['weights']), array(h['sum']['exponents'])
        self.charges = h['system']['charges']
        self.positions = array(h['system']['positions'])
        self.place = [[next(k for k, group in enumerate(axis['nuclei']) if a in group)
                       for a in range(len(self.charges))] for axis in h['axes']]
        self.shape = [len(w) for w in self.weights]
        self.weight = np.einsum('i,j,k->ijk', *self.weights)
        c = array(results['orbitals']['spatial']['coefficients'])
        self.orbitals = [c[:, a].reshape(self.shape, order='F') for a in range(c.shape[1])]
        self.hartree_fock = results['energy']['total']['value']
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

    def functions(self, axis, x, labels):
        """Mapped gausslets of the axis at the points x, GCM-EQ-003 and GLT-EQ-003, in columns."""
        given = self.axes[axis]['map']
        strength, spacing = given['strength']['value'], given['spacing']['value']
        u, density = x/spacing-given['offset'], np.full_like(x, 1/spacing)
        for center, core in zip(self.array(given['centers']), self.array(given['cores'])):
            u = u+np.arcsinh((x-center)/core)/strength
            density += 1/np.sqrt((x-center)**2+core**2)/strength
        step = 3.0**-self.line['stages']
        width = step*self.line['width']['numerator']/self.line['width']['denominator']
        result = np.zeros((len(x), len(labels)))
        for k, amplitude in enumerate(self.line['amplitudes'], self.line['first']):
            if abs(amplitude) > 1e-19:
                result += amplitude*np.exp(-((u[:, None]-labels-k*step)/width)**2/2)
        return result*np.sqrt(density)[:, None]/(math.pi*width*width)**0.25, u, density

    def labels(self, axis):
        sites = self.axes[axis]['sites']
        return np.arange(sites['first'], sites['last']+1)


def summed(weights, factors):
    """sum_q weights[q] A_q x B_q x C_q as a matrix, x slowest."""
    a, b, c = factors
    na, nb, nc = (m.shape[0] for m in factors)
    right = c.reshape(-1, len(weights)).T
    result = np.empty((na, nb*nc, na*nb*nc))
    for i in range(na):
        left = np.einsum('jq,klq,q->kjlq', a[i], b, weights, optimize=True).reshape(-1, len(weights))
        part = (left@right).reshape(nb, na*nb, nc, nc)
        result[i] = part.transpose(0, 2, 1, 3).reshape(nb*nc, -1)
    return result.reshape(na*nb*nc, -1)


class Block:
    """Functions of one parity on each axis; `swap` is None, 1 or -1 for even or odd under the exchange
    of the axes `axes`."""

    def __init__(self, basis, parts, key, count, axes=None, swap=None):
        self.basis, self.key, self.count, self.swap = basis, key, count, swap
        self.u = [parts[a][k] for a, k in enumerate(key)]
        self.site = np.ix_(*(np.argmax(np.abs(m), axis=0) for m in self.u))  # one site of each function
        self.even = not any(key) and swap != -1
        shape = [m.shape[1] for m in self.u]
        self.first = np.arange(math.prod(shape))
        self.second, self.factor = self.first, np.full(len(self.first), 1.0)
        if swap:
            place = self.first.reshape(shape)
            other = np.swapaxes(place, *axes).ravel()
            self.first = np.nonzero(self.first <= other if swap == 1 else self.first < other)[0]
            self.second = other[self.first]
            self.factor = np.where(self.first == self.second, 0.5, math.sqrt(0.5))

    def name(self):
        return ''.join('+-'[k] for k in self.key)+{None: '', 1: ' even', -1: ' odd'}[self.swap]

    def reduced(self, m):
        """Matrix of an operator that does not change under the exchange of the axes."""
        if not self.swap:
            return m
        result = m[np.ix_(self.first, self.second)]
        result *= self.swap
        result += m[np.ix_(self.first, self.first)]
        result *= 2*self.factor
        result *= self.factor[:, None]
        return result

    def vector(self, x):
        x = self.basis.product(*(m.T for m in self.u), x).ravel()
        return self.factor*(x[self.first]+self.swap*x[self.second]) if self.swap else x

    def at(self, x):
        """Values of an even function at the sites of the block."""
        return x[self.site].ravel()[self.first]

    def inside(self, matrices):
        return [np.einsum('ip,ijq,jr->prq', m, x, m, optimize=True) for m, x in zip(self.u, matrices)]

    def interaction(self):
        v = summed(self.basis.omega, self.inside(self.basis.pair))
        weight = self.basis.weight[self.site].ravel()
        v /= weight
        v /= weight[:, None]
        return self.reduced(v)

    def kinetic(self):
        return [m.T@k@m for m, k in zip(self.u, self.basis.kinetic)]

    def one_electron(self):
        basis = self.basis
        h = np.zeros((math.prod(m.shape[1] for m in self.u),)*2)
        for a, charge in enumerate(basis.charges):
            h -= charge*summed(basis.omega, self.inside([g[:, :, :, p[a]] for g, p in
                                                         zip(basis.gaussian, basis.place)]))
        for axis, t in enumerate(self.kinetic()):
            x = [t if a == axis else np.eye(m.shape[1]) for a, m in enumerate(self.u)]
            h += np.kron(np.kron(x[0], x[1]), x[2])
        return self.reduced(h)

    def fock(self, v, occupied):
        f = self.one_electron()
        f[np.diag_indices_from(f)] += self.at(self.basis.potential)
        for c in map(self.at, occupied):
            f -= c[:, None]*v*c
        return f

    def occupied(self, orbitals):
        """Occupied orbitals in this block as columns, or None."""
        return np.stack([self.vector(x) for x in orbitals], 1) if self.even else None


def all_blocks(basis, split=True):
    """The blocks, that of the occupied orbitals first. Blocks that differ by an exchange of equal axes
    have equal energies and are counted."""
    parts = [basis.reflected(axis) for axis in range(3)]
    keys = list(itertools.product(*(range(len(p)) for p in parts)))
    equal = [(a, b) for a, b in ((0, 1), (1, 2), (0, 2))
             if basis.sets[a] == basis.sets[b] and basis.place[a] == basis.place[b]]
    generator, worst = np.random.default_rng(1), 0
    for key in keys:
        u = [parts[a][k] for a, k in enumerate(key)]
        x = basis.product(*u, generator.normal(size=[m.shape[1] for m in u]))
        for operator in (basis.fock, basis.v):
            image = operator(x)
            inside = basis.product(*u, basis.product(*(m.T for m in u), image))
            worst = max(worst, np.abs(image-inside).max()/np.abs(image).max())
            for axes in equal if key == keys[0] else ():
                worst = max(worst, np.abs(operator(np.swapaxes(x, *axes))-np.swapaxes(image, *axes)).max() /
                            np.abs(image).max())
    check(worst < 1e-10, f'elements between blocks, {worst:.1e} of the largest')
    for c in basis.orbitals:
        u = [p[0] for p in parts]
        inside = basis.product(*u, basis.product(*(m.T for m in u), c))
        check(np.abs(c-inside).max() < 1e-10, 'an occupied orbital is not even')
        for axes in equal:
            check(np.abs(c-np.swapaxes(c, *axes)).max() < 1e-10, 'an occupied orbital has not the symmetry')
    counts = {}
    for key in keys:
        for a, b in ((0, 1), (1, 2), (0, 1)):
            if (a, b) in equal and key[a] > key[b]:
                key = list(key)
                key[a], key[b] = key[b], key[a]
        counts[tuple(key)] = counts.get(tuple(key), 0)+1
    blocks = []
    for key, count in sorted(counts.items()):
        axes = next(((a, b) for a, b in equal if key[a] == key[b]), None) if split else None
        for swap in (1, -1) if axes else (None,):
            blocks.append(Block(basis, parts, key, count, axes, swap))
    check(sum(b.count*len(b.first) for b in blocks) == math.prod(basis.shape), 'functions of the blocks')
    return blocks, worst


def canonical(basis):
    images = [basis.fock(c) for c in basis.orbitals]
    epsilon = np.array([[np.vdot(a, f) for f in images] for a in basis.orbitals])
    levels, turn = np.linalg.eigh((epsilon+epsilon.T)/2)
    return levels, [sum(turn[a, i]*c for a, c in enumerate(basis.orbitals)) for i in range(len(levels))]


def empty_levels(fock, o, highest):
    """Levels and orbitals of Pi F Pi without the occupied space. Changes `fock`."""
    dropped = 0
    if o is not None:  # the occupied orbitals go far above all others
        o = np.linalg.qr(o)[0]
        fock -= o@(o.T@fock)
        fock -= (fock@o)@o.T
        fock += 4*np.abs(fock).sum(axis=1).max()*(o@o.T)
        dropped = o.shape[1]
    e, x = np.linalg.eigh(fock)
    n = len(e)-dropped
    check(e[0] > highest, 'a level of the empty space below an occupied one')
    return e[:n], x[:, :n]


def spins(g, t):
    """e_S and e_T for a pair."""
    direct, exchange = float(np.sum(g*t)), float(np.sum(g.T*t))
    return np.array([(direct+exchange)/2, (direct-exchange)/2])


class Pairs:
    """Sums of e_S and e_T with the factor 2-delta_ij and without the factor 3."""

    def __init__(self, n):
        self.n, self.values = n, {}

    def all(self):
        return ((i, j, 1 if i == j else 2) for i in range(self.n) for j in range(i, self.n))

    def add(self, i, j, change):
        self.values[i, j] = self.values.get((i, j), 0)+change

    def table(self):
        return [[i, j, float(s), float(t)] for (i, j), (s, t) in sorted(self.values.items())]

    def total(self):
        return float(sum(s+3*t for s, t in self.values.values()))


def whole(path, split=True):
    basis = Basis(path)
    blocks, worst = all_blocks(basis, split)
    levels, occupied = canonical(basis)
    pairs, lowest = Pairs(len(levels)), np.inf
    for block in blocks:
        before = pairs.total()
        v = block.interaction()
        fock = block.fock(v, occupied)
        e, x = empty_levels(fock, block.occupied(occupied), levels[-1])
        del fock
        lowest = min(lowest, e[0])
        c = [block.at(f) for f in occupied]
        for j in range(pairs.n):
            y = v@(c[j][:, None]*x)
            for i in range(j+1):
                g = (c[i][:, None]*x).T@y
                pairs.add(i, j, block.count*(1 if i == j else 2)*spins(
                    g, g/(levels[i]+levels[j]-e[:, None]-e)))
        print(f'block {block.name()}, {block.count} of this kind, {len(v)} functions, lowest level '
              f'{e[0]:.6f}: {1000*(pairs.total()-before)/block.count:.6f} mEh', flush=True)
        del v, x, y, g  # before the arrays of the next block
    return {'energy': pairs.total(), 'pairs': pairs.table(), 'levels': levels.tolist(),
            'lowest_empty': float(lowest), 'between_blocks': float(worst),
            'functions': math.prod(basis.shape), 'hartree_fock': basis.hartree_fock}


def whole_energy(path):
    found = whole(path)
    print(f'{Path(path).name}: whole basis {1000*found["energy"]:.6f} mEh; elements between blocks '
          f'{found["between_blocks"]:.1e} of the largest')
    return found['energy']


def at_finer_sites(basis, finer):
    """GMP-EQ-108 for each axis: weight of the finer site times the function there."""
    return [finer.weights[a][:, None]*basis.functions(a, finer.sites[a], basis.labels(a))[0]
            for a in range(3)]


def complete(path, finer_path):
    basis, finer = Basis(path), Basis(finer_path)
    blocks, worst = all_blocks(basis, split=False)
    finer_blocks = {b.key: b for b in all_blocks(finer, split=False)[0]}
    check(set(finer_blocks) == {b.key for b in blocks}, 'different symmetry of the two bases')
    y = at_finer_sites(basis, finer)
    defect = max(np.abs(m.T@m-np.eye(m.shape[1])).max() for m in y)
    fine = [finer.product(*y, c) for c in basis.orbitals]
    field = 2*sum(finer.v(c*c) for c in fine)
    pairs, levels, turn, n = Pairs(len(fine)), None, None, len(fine)
    for block in blocks:
        other = finer_blocks[block.key]
        v = other.interaction()
        x = [m.T@s@u for m, s, u in zip(other.u, y, block.u)]
        x = np.kron(np.kron(x[0], x[1]), x[2])
        c = [other.at(f) for f in fine]
        g = {}
        for j in range(n):
            image = v@(c[j][:, None]*x)
            for i in range(j+1):
                g[i, j] = (c[i][:, None]*x).T@image
        del v
        fock = block.one_electron()+x.T@(other.at(field)[:, None]*x)-sum(g[i, i] for i in range(n))
        fock = (fock+fock.T)/2
        o = block.occupied(basis.orbitals)
        if o is not None:
            levels, turn = np.linalg.eigh(o.T@fock@o)
        e, orbitals = empty_levels(fock, o, levels[-1])
        for i, j, factor in pairs.all():
            source = sum(turn[a, i]*turn[b, j]*(g[a, b] if a <= b else g[b, a].T)
                         for a in range(n) for b in range(n))
            source = orbitals.T@source@orbitals
            pairs.add(i, j, block.count*factor*spins(
                source, source/(levels[i]+levels[j]-e[:, None]-e)))
        print(f'block {block.name()}, {len(e)} of {len(other.first)} functions: '
              f'{1000*pairs.total():.6f} mEh so far', flush=True)
    return {'energy': pairs.total(), 'pairs': pairs.table(), 'levels': levels.tolist(),
            'overlap_defect': float(defect), 'functions': math.prod(basis.shape),
            'finer_functions': math.prod(finer.shape)}


def given_functions(basis, shells):
    """GMP-EQ-010, normalized. The harmonics are products of (x+iy)^m and a recursion in l."""
    result = []
    for shell in shells:
        l = shell['angular_momentum']
        x, y, z = np.meshgrid(*(s-r for s, r in zip(basis.sites, basis.positions[:, shell['atom']])),
                              indexing='ij')
        square, power, harmonics = x*x+y*y+z*z, np.ones_like(x, complex), []
        for m in range(l+1):
            before, now = np.zeros_like(x), np.ones_like(x)
            for k in range(m+1, l+1):
                before, now = now, ((2*k-1)*z*now-(k+m-1)*square*before)/(k-m)
            harmonics += [now*power.real]+([now*power.imag] if m else [])
            power = power*(x+1j*y)
        for exponent in shell['exponents']:
            for harmonic in harmonics:
                f = basis.weight*harmonic*np.exp(-float(exponent)*square)
                result.append(f/np.linalg.norm(f))
    return result


def remainder(path, shells, space):
    basis = Basis(path)
    blocks, _ = all_blocks(basis, split=False)
    levels, occupied = canonical(basis)
    n = len(levels)
    functions = given_functions(basis, shells)
    limit = 2.0**-43*len(functions)  # 2^10 M_0 epsilon, epsilon = 2^-53
    exact, inside, stored, occupations = Pairs(n), Pairs(n), [], []
    for block in blocks:
        v = block.interaction()
        fock, o = block.fock(v, occupied), block.occupied(occupied)
        c = [block.at(f) for f in occupied]
        g = {(i, j): c[i][:, None]*v*c[j] for i, j, _ in exact.all()}
        del v
        e, x = empty_levels(fock.copy(), o, levels[-1])
        for i, j, factor in exact.all():
            m = x.T@g[i, j]@x
            exact.add(i, j, block.count*factor*spins(m, m/(levels[i]+levels[j]-e[:, None]-e)))

        def projected(a, o=o):
            return a if o is None else a-o@(o.T@a)
        x = projected(np.stack([block.vector(f) for f in functions], 1))
        norms = np.linalg.norm(x, axis=0)
        x = x[:, norms**2 > limit]/norms[norms**2 > limit]
        s, turn = np.linalg.eigh(x.T@x)
        x = np.linalg.qr(projected(x@turn[:, s > limit]/np.sqrt(s[s > limit])))[0]
        e, turn = np.linalg.eigh(x.T@fock@x)
        x, density = x@turn, 0
        for i, j, factor in exact.all():
            m = x.T@g[i, j]@x
            t = m/(levels[i]+levels[j]-e[:, None]-e)
            density = density+factor*((2*t-t.T)@t.T+(2*t-t.T).T@t)
        found, turn = np.linalg.eigh((density+density.T)/2)
        stored.append((block, fock, g, projected, x@turn[:, ::-1], found[::-1]))
        occupations += list(found)*block.count
    occupations = np.sort(occupations)[::-1]
    kept, equal = min(space, len(occupations)), 2.0**-43*len(occupations)*occupations[0]
    while 0 < kept < len(occupations) and occupations[kept-1]-occupations[kept] < equal:
        kept -= 1
    check(kept > 0, 'no virtual function is kept')
    # Sum of exponentials for all pairs, GMP-EQ-105.
    shift = {(i, j): SHIFT+max(0, -levels[i]-levels[j]) for i, j, _ in exact.all()}
    steepest = [[np.linalg.eigvalsh(t)[-1] for t in block.kinetic()] for block in blocks]
    largest = sum(max(row[a] for row in steepest) for a in range(3))
    tau = [0.05/(2*largest+max(shift.values()))]
    while tau[-1] < 6/min(shift.values()):
        tau.append(tau[-1]*math.exp(SPACING))
    first = np.zeros(2)
    steps = []
    for block, fock, g, projected, x, found in stored:
        x = x[:, found >= occupations[kept-1]-equal/2]
        e, turn = np.linalg.eigh(x.T@fock@x)
        x = x@turn
        fx = fock@x
        t, u = zip(*map(np.linalg.eigh, block.kinetic()))
        u = np.kron(np.kron(u[0], u[1]), u[2])
        t = np.add.outer(np.add.outer(t[0], t[1]), t[2]).ravel()

        def both(a, projected=projected):
            return projected(projected(a).T).T

        def step(r, pair, u=u, t=t, both=both):
            v = t[:, None]+t+shift[pair]
            return both(u@((u.T@r@u)*sum(SPACING*k*np.exp(-k*v) for k in tau))@u.T)

        def applied(d, pair, fock=fock, both=both):
            return both(fock@d+d@fock)-(levels[pair[0]]+levels[pair[1]])*d

        def traces(r, d, pair, factor):
            image = applied(d, pair)
            return factor*np.array([s[0]+3*s[1] for s in (spins(r, d), spins(image, d))])
        for i, j, factor in exact.all():
            m = x.T@g[i, j]@x
            a = m/(levels[i]+levels[j]-e[:, None]-e)
            inside.add(i, j, block.count*factor*spins(m, a))
            r = both(g[i, j]+fx@a@x.T+x@a@fx.T-(levels[i]+levels[j])*(x@a@x.T))
            d = step(r, (i, j))
            first += traces(r, d, (i, j), block.count*factor)
            steps.append((r, d, (i, j), block.count*factor, step, applied, traces))
    length = first[0]/first[1]
    second = np.zeros(2)
    for r, d, pair, factor, step, applied, traces in steps:
        r = r-length*applied(d, pair)
        second += traces(r, step(r, pair), pair, factor)
    one = inside.total()-first[0]**2/first[1]
    return {'energy': exact.total(), 'space': inside.total(), 'one_step': float(one),
            'left': float(one-exact.total()), 'length': float(length), 'given': len(functions),
            'independent': len(occupations), 'kept': kept, 'terms': len(tau),
            'occupations_at_cut': [float(n) for n in occupations[kept-1:kept+1]],
            'shown': float(2*SECOND_LENGTH*second[0]-SECOND_LENGTH**2*second[1])}


def integrals(path, finer_path):
    """(ab|cd) of products of functions near the first nucleus: from the finer sites and by quadrature
    of the double integral of each axis, both with the Gaussian sum of the finer basis."""
    basis, finer = Basis(path), Basis(finer_path)
    chosen = [(a, b, c, d) for a, b in ((0, 0), (0, 1), (1, 2)) for c, d in ((0, 0), (0, 1), (2, 2))]
    labels = np.arange(3)
    from_sites, by_quadrature = [], []
    points, gauss = np.polynomial.hermite.hermgauss(40)
    for axis in range(3):
        equal = [a for a in range(axis) if basis.sets[a] == basis.sets[axis] and
                 finer.sets[a] == finer.sets[axis]]
        if equal:
            from_sites.append(from_sites[equal[0]])
            by_quadrature.append(by_quadrature[equal[0]])
            continue
        y = basis.functions(axis, finer.sites[axis], labels)[0]*finer.weights[axis][:, None]**0.5
        from_sites.append(np.array([
            (y[:, a]*y[:, b])@np.einsum('ikq,k->iq', finer.pair[axis], y[:, c]*y[:, d])
            for a, b, c, d in chosen]))
        # Points at equal distances in u: the trapezoidal rule. x(u) by Newton steps.
        u = np.arange(-9, 11.001, 1/32)
        x = np.interp(u, basis.functions(axis, finer.sites[axis], labels)[1], finer.sites[axis])
        for _ in range(60):
            _, now, density = basis.functions(axis, x, labels[:0])
            x = x+np.clip((u-now)/density, -0.5, 0.5)
        f, now, density = basis.functions(axis, x, labels)
        check(np.abs(now-u).max() < 1e-10, 'points of the quadrature')
        result = np.zeros((len(chosen), len(finer.exponents)))
        for q, zeta in enumerate(finer.exponents):
            narrow = density/math.sqrt(2*zeta) < 0.08  # width of the kernel in sites
            inner = np.zeros((len(x), 3, 3))
            kernel = np.exp(-zeta*(x[~narrow, None]-x)**2)/density/32
            inner[~narrow] = np.einsum('ik,kc,kd->icd', kernel, f, f, optimize=True)
            at = (x[narrow, None]+points/math.sqrt(zeta)).ravel()
            h = basis.functions(axis, at, labels)[0].reshape(-1, len(points), 3)
            inner[narrow] = np.einsum('k,ikc,ikd->icd', gauss/math.sqrt(zeta), h, h, optimize=True)
            result[:, q] = [np.sum(f[:, a]*f[:, b]*inner[:, c, d]/density)/32 for a, b, c, d in chosen]
        by_quadrature.append(result)
    one, two = (np.prod(m, axis=0)@finer.omega for m in (from_sites, by_quadrature))
    for row, a, b in zip(chosen, one, two):
        print(f'{row}: {b:.10f}, finer sites less this {1000*(a-b):.6f} mEh')
    return {'functions': chosen, 'finer_sites': one.tolist(), 'quadrature': two.tolist(),
            'largest': float(np.abs(one-two).max())}


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('mode', choices=('whole', 'complete', 'remainder', 'integrals'))
    parser.add_argument('documents', nargs='+', type=Path)
    parser.add_argument('--functions', type=Path, help='input of mahoqc-gausslet-mp2 with the functions')
    parser.add_argument('--space', type=int, help='largest number of functions in the space')
    parser.add_argument('--output', type=Path, help='result as JSON')
    args = parser.parse_args()
    if len(args.documents) != (2 if args.mode in ('complete', 'integrals') else 1):
        parser.error('wrong number of documents')
    start = time.monotonic()
    if args.mode == 'remainder':
        if not (args.functions and args.space):
            parser.error('--functions and --space are required')
        shells = json.loads(args.functions.read_text())['gausslet_mp2']['functions']
        result = remainder(args.documents[0], shells, args.space)
    else:
        result = {'whole': whole, 'complete': complete, 'integrals': integrals}[args.mode](*args.documents)
    result = {'mode': args.mode} | result | {'seconds': round(time.monotonic()-start, 1)}
    if args.output:
        new = args.output.with_name(args.output.name+'.new')
        new.write_text(json.dumps(result, indent=1)+'\n')
        os.replace(new, args.output)
    print({k: v for k, v in result.items() if k != 'pairs'})


if __name__ == '__main__':
    main()
