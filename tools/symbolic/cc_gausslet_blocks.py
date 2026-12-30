#!/usr/bin/env python3
"""CCSD of a whole gausslet basis from its blocks under reflections, and what it is compared with.

Equations: CC-EQ-018 to CC-EQ-022 of docs/formulation/cc/cc.md; GCL-EQ-006 to GCL-EQ-008 of
docs/formulation/gausslet/gausslet-cc.md; GCL-EQ-110 of docs/derivations/gausslet/gausslet-cc.md, and
GMP-EQ-105, GMP-EQ-107, GMP-EQ-108 of docs/derivations/gausslet/gausslet-mp2.md. Plan and settings:
docs/verification/gausslet-cc.md, "Measurements on full systems" and "Settings of part C". It reads
exports of mahoqc-gausslet-scf in binary64 by the classes of mp2_gausslet_blocks.py and needs NumPy.
Floating-point arithmetic, no proof.

  whole DOCUMENT         CCSD with all orbitals of the basis: no active space, step or random vector
  method DOCUMENT        the result GCL-EQ-008 without noise: the residual of the equations for all
                         orbitals, exact traces and the exact second-order energy, in the active space
                         that --functions, --space and --active give. GCL-EQ-003 to GCL-EQ-005 are not used
  complete SPACE FINER   CCSD and second-order energy in the active space of an output of
                         mahoqc-gausslet-mp2, with its integrals and with complete ones from the sites of
                         a finer basis
  test                   small sets by --programs: whole basis against the lowest eigenvalue of two
                         electrons, against the same equations with four-index integrals, and against
                         mahoqc-gausslet-cc. Exit status 77 without NumPy

One solver has two interactions: that of the sites, by blocks, and four-index integrals.
"""
import argparse
import itertools
import json
import math
import os
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

try:
    import numpy as np
except ModuleNotFoundError:
    print('no NumPy')
    raise SystemExit(77) from None

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mp2_gausslet_blocks import (Basis, SHIFT, SPACING, all_blocks, at_finer_sites,  # noqa: E402
                                 canonical, empty_levels, given_functions)

RESIDUAL, CHANGE = 1e-6, 1e-7  # hartree: whole basis, settings of part C
KEPT_STEPS = 5


def check(good, message):
    if not good:
        raise SystemExit(f'cc_gausslet_blocks: {message}')


# Interactions -------------------------------------------------------------------------------------

class Sites:
    """The two-index interaction in blocks. Vectors of the even block are coefficients of its functions;
    a field is the values of a potential at the sites of the even block."""

    def __init__(self, basis):
        blocks, _ = all_blocks(basis, split=False)
        self.levels, orbitals = canonical(basis)
        self.counts = [b.count for b in blocks]
        parts = [basis.reflected(a) for a in range(3)]
        even = [p[0].shape[1] for p in parts]
        self.keys = list(itertools.product(*(range(len(p)) for p in parts)))
        # Number of reflections that leave a site: 2 for each axis on whose mirror it lies.
        fixed = [np.array([2 if len(p) == 2 and p[0].shape[1] > p[1].shape[1] and i == n-1 else 1
                           for i in range(n)], float) for p, n in zip(parts, even)]
        self.fixed = np.einsum('i,j,k->ijk', *fixed).ravel()
        self.value = np.sqrt(self.fixed/len(self.keys))  # value of an even function at its site
        # For each key its representative and, for each site of the even block, the function there or -1.
        equal = [[basis.sets[a] == basis.sets[b] and basis.place[a] == basis.place[b] for b in range(3)]
                 for a in range(3)]
        self.places = {}
        for key in self.keys:
            for n, block in enumerate(blocks):
                turn = next((p for p in itertools.permutations(range(3)) if all(
                    block.key[a] == key[p[a]] and equal[a][p[a]] for a in range(3))), None)
                if turn:
                    break
            shape = [m.shape[1] for m in block.u]
            own = np.indices(shape).reshape(3, -1)
            at = np.empty_like(own)
            for a in range(3):
                at[turn[a]] = own[a]
            place = np.full(math.prod(even), -1)
            place[np.ravel_multi_index(tuple(at), even)] = np.arange(own.shape[1])
            self.places[key] = n, place
        self.own = [np.nonzero(self.places[b.key][1] >= 0)[0] for b in blocks]
        self.blocks, self.basis = blocks, basis
        self.c = [blocks[0].vector(x) for x in orbitals]
        self.v, self.fock, self.one = [], [], []
        for b in blocks:
            v = b.interaction()
            self.fock.append(b.fock(v, orbitals))
            self.v.append(v)
        self.hartree_fock = basis.hartree_fock

    def empty(self):
        """Levels and orbitals of the empty space of each block."""
        found = [empty_levels(f.copy(), b.occupied(self.orbitals()), self.levels[-1])
                 for f, b in zip(self.fock, self.blocks)]
        return [x for _, x in found], [e for e, _ in found]

    def orbitals(self):
        return [self.basis.product(*self.blocks[0].u, c.reshape([m.shape[1] for m in self.blocks[0].u]))
                for c in self.c]

    def one_electron(self, n, x):
        return self.blocks[n].one_electron()@x

    def ladder(self, psi):
        """GCL-EQ-110 for one pair function."""
        result = []
        for n, block in enumerate(self.blocks):
            sites, size = self.own[n], len(self.own[n])
            total, root = np.zeros((size, size)), np.sqrt(self.fixed[sites]/len(self.keys))
            for key in self.keys:
                other = tuple(a ^ b for a, b in zip(block.key, key))
                (m, one), (k, two) = self.places[other], self.places[key]
                one, two = one[sites], two[sites]
                good = np.nonzero((one >= 0) & (two >= 0))[0]
                one, two = one[good], two[good]
                for first in range(0, len(good), 512):
                    rows = slice(first, first+512)
                    product = self.v[m][one[rows]][:, one]
                    product *= psi[k][two[rows]][:, two]
                    total[np.ix_(good[rows], good)] += product
            total *= root
            total *= root[:, None]
            result.append(total)
        return result

    def field(self, k, y):
        """Potential of c_k times the even function y."""
        return self.value*(self.v[0]@(self.value*self.c[k]*y))

    @staticmethod
    def times(field, y):
        return field*y

    def between(self, n, left, field, right):
        return (left*field[self.own[n]][:, None]).T@right

    def prepare(self, x):
        """V (c_k x) for all functions."""
        return [[v@((self.value*c)[own][:, None]*y) for c in self.c]
                for v, own, y in zip(self.v, self.own, x)]

    def mixed(self, n, left, y, k, prepared, right):
        """(l y|c_k r) for the columns of left and right."""
        return (left*(self.value*y)[self.own[n]][:, None]).T@prepared[n][k]


class Integrals:
    """Four-index integrals (pq|rs) over orthonormal functions, the first ones occupied."""

    def __init__(self, h, g, occupied):
        self.g, self.h, self.counts, m = g, h, [1], len(h)
        f = h+2*sum(g[:, :, i, i] for i in range(occupied))-sum(g[:, i, i, :] for i in range(occupied))
        self.fock = [(f+f.T)/2]
        self.levels, c = np.linalg.eigh(self.fock[0][:occupied, :occupied])
        self.c = list(np.vstack([c, np.zeros((m-occupied, occupied))]).T)
        self.occupied = occupied

    def empty(self):
        o = self.occupied
        e, x = np.linalg.eigh(self.fock[0][o:, o:])
        return [np.vstack([np.zeros((o, len(e))), x])], [e]

    def one_electron(self, _, x):
        return self.h@x

    def ladder(self, psi):
        m = len(self.h)
        return [np.array([(self.g[p].transpose(1, 0, 2).reshape(m, m*m))@psi[0].ravel() for p in range(m)])]

    def field(self, k, y):
        m = len(self.h)
        return (self.g.reshape(m*m, m*m)@np.outer(self.c[k], y).ravel()).reshape(m, m)

    @staticmethod
    def times(field, y):
        return field@y

    @staticmethod
    def between(_, left, field, right):
        return left.T@field@right

    @staticmethod
    def prepare(_):
        return None

    def mixed(self, _, left, y, k, prepared, right):
        m = len(self.h)
        both = np.array([self.c[k]@(y@self.g[p].reshape(m, m*m)).reshape(m, m) for p in range(m)])
        return left.T@both@right


# CCSD ---------------------------------------------------------------------------------------------

class Coupled:
    """CC-EQ-018 to CC-EQ-022 with virtual orbitals x[n] of levels e[n] in the blocks n. Doubles are
    t[n][i, j][a, b] for i <= j; singles are in the block 0."""

    def __init__(self, space, x, e):
        self.space, self.x, self.e, self.n = space, x, e, len(space.c)
        self.prepared = space.prepare(x)
        self.pairs = [(i, j) for i in range(self.n) for j in range(i, self.n)]
        self.g = [{(k, l): space.mixed(n, y, space.c[k], l, self.prepared, y) for k, l in self.pairs}
                  for n, y in enumerate(x)]
        self.hx = [space.one_electron(n, y) for n, y in enumerate(x)]
        self.h = [y.T@z for y, z in zip(x, self.hx)]
        self.hx = self.hx[0]
        self.hc = [space.one_electron(0, c) for c in space.c]
        self.f = [x[0].T@(space.fock[0]@c) for c in space.c]

    @staticmethod
    def of(t, i, j):
        return t[i, j] if i <= j else t[j, i].T

    def denominator(self, n, i, j):
        e = self.e[n]
        return self.space.levels[i]+self.space.levels[j]-e[:, None]-e

    def product(self, a, b):
        """Scalar product of doubles that belongs to CC-EQ-022."""
        return sum(count*(1 if i == j else 2)*float(2*np.vdot(p[i, j], q[i, j])-np.vdot(p[i, j], q[i, j].T))
                   for count, p, q in zip(self.space.counts, a, b) for i, j in self.pairs)

    def first(self):
        """First-order doubles."""
        return [{(i, j): g[i, j]/self.denominator(n, i, j) for i, j in self.pairs}
                for n, g in enumerate(self.g)]

    def energy(self, t1, t2):
        singles = sum(count*(1 if i == j else 2)*float(2*np.vdot(g[i, j], np.outer(t1[i], t1[j])) -
                                                       np.vdot(g[i, j], np.outer(t1[j], t1[i])))
                      for count, g in zip(self.space.counts[:1], self.g[:1]) for i, j in self.pairs)
        return self.product(self.g, t2)+singles+2*sum(float(f@t) for f, t in zip(self.f, t1))

    def residual(self, t1, t2):
        s, n_o, of = self.space, range(self.n), self.of
        y = [c+self.x[0]@t for c, t in zip(s.c, t1)]
        field = {(k, i): s.field(k, y[i]) for k in n_o for i in n_o}
        mean = 2*sum(field[k, k] for k in n_o)
        ladder = {}
        for i, j in self.pairs:
            psi = [x@t[i, j]@x.T for x, t in zip(self.x, t2)]
            psi[0] += np.outer(y[i], y[j])
            ladder[i, j] = s.ladder(psi)
            del psi

        def even(i, j):
            return ladder[i, j][0] if i <= j else ladder[j, i][0].T
        whole = [self.hc[j]+self.hx_of(t1[j])+sum(2*(even(j, l)@s.c[l])-even(l, j)@s.c[l] for l in n_o)
                 for j in n_o]
        f_kj = np.array([[c@w for w in whole] for c in s.c])
        four = {(k, l, i, j): s.c[k]@(even(i, j)@s.c[l]) for k in n_o for l in n_o for i, j in self.pairs}
        f_kc = [self.x[0].T@(self.hc[k]+s.times(mean, s.c[k])-sum(s.times(field[k, l], s.c[l]) for l in n_o))
                for k in n_o]
        dressed = self.x[0]-sum(np.outer(c, t) for c, t in zip(s.c, t1))

        def u(t, i, j):
            return 2*of(t, i, j)-of(t, i, j).T
        o1 = []
        for i in n_o:
            r = dressed.T@whole[i]+sum(u(t2[0], i, k)@f_kc[k] for k in n_o)
            for l in n_o:
                r -= sum(u(t2[0], k, l)@(self.x[0].T@s.times(field[k, i], s.c[l])) for k in n_o)
            o1.append(r)
        o2 = []
        for n, (x, t, g) in enumerate(zip(self.x, t2, self.g)):
            left = x if n else dressed
            one = self.h[n] if n else self.h[0]-sum(np.outer(a, self.hc[k]@x) for k, a in enumerate(t1))
            a = {(i, k): s.mixed(n, left, y[i], k, self.prepared, x) for i in n_o for k in n_o}
            q = {(k, i): s.between(n, left, field[k, i], x) for i in n_o for k in n_o}
            f_bc = one+s.between(n, left, mean, x)-sum(a[k, k] for k in n_o) - \
                sum(u(t, k, l)@of(g, k, l).T for k in n_o for l in n_o)
            d = {(i, k): 2*a.pop((i, k))-q[k, i]+sum(
                u(t, i, l)@(2*of(g, l, k)-of(g, k, l)) for l in n_o)/2 for i in n_o for k in n_o}
            c = {(k, i): q.pop((k, i))-sum(of(t, l, i)@of(g, k, l) for l in n_o)/2 for i in n_o for k in n_o}

            def part(i, j, t=t, f_bc=f_bc, c=c, d=d):
                return of(t, i, j)@f_bc.T+sum(
                    -f_kj[k, j]*of(t, i, k)-c[k, i]@of(t, k, j).T/2-c[k, j]@of(t, k, i).T +
                    d[i, k]@u(t, j, k).T/2 for k in n_o)
            found = {}
            for i, j in self.pairs:
                r = part(i, j)
                r = r+(r if i == j else part(j, i)).T
                r += left.T@ladder[i, j][n]@left
                r += sum(four[k, l, i, j]*of(t, k, l) for k in n_o for l in n_o)
                found[i, j] = r
                ladder[i, j][n] = None
            o2.append(found)
        return o1, o2

    def hx_of(self, t):
        return self.hx@t

    def norm(self, o1, o2):
        return math.sqrt(2*sum(float(r@r) for r in o1)+self.product(o2, o2))

    def solve(self, residual=RESIDUAL, change=CHANGE, most=60, told=print):
        """Quasi-Newton steps with extrapolation. For the whole basis the steps are stored in
        binary32. This changes the path and not the residual, which is formed from the amplitudes
        themselves, but it cannot go much below 1e-8."""
        stored = np.float32 if residual > 1e-7 else np.float64
        t1, t2 = [np.zeros_like(f) for f in self.f], self.first()
        self.second_order = self.energy(t1, t2)
        kept, matrix, before, start = [], np.zeros((0, 0)), math.inf, time.monotonic()
        for count in range(1, most+1):
            energy = self.energy(t1, t2)
            o1, o2 = self.residual(t1, t2)
            norm, last = self.norm(o1, o2), energy-before
            told(f'  {count}: {1000*energy:.6f} mEh, residual {norm:.1e}, {time.monotonic()-start:.0f} s',
                 flush=True)
            if norm <= residual and abs(last) <= change:
                self.t1, self.t2 = t1, t2
                return {'energy': energy, 'residual': norm, 'change': last, 'iterations': count}
            before = energy
            for i, r in enumerate(o1):
                r /= self.space.levels[i]-self.e[0]
            for n, r in enumerate(o2):
                for (i, j), m in r.items():
                    m /= self.denominator(n, i, j)
            for i, j in self.pairs:
                for t, r in zip(t2, o2):
                    t[i, j] = t[i, j]+r[i, j]
            t1 = [t+r for t, r in zip(t1, o1)]
            small = [{p: m.astype(stored) for p, m in r.items()} for r in o2]
            del o2
            kept.append((t1, [{p: m.astype(stored) for p, m in t.items()} for t in t2], o1, small))
            size = len(kept)
            grown = np.zeros((size, size))
            grown[:-1, :-1] = matrix
            for k, (_, _, one, two) in enumerate(kept):
                grown[k, -1] = grown[-1, k] = 2*sum(float(a@b) for a, b in zip(one, o1)) + \
                    self.product(two, small)
            if size > KEPT_STEPS:
                kept.pop(0)
                grown = grown[1:, 1:]
            matrix = grown
            # The combination of steps with the sum one and the smallest norm; each step scaled to one.
            scale = np.sqrt(np.diag(matrix)/matrix[-1, -1])
            weights = np.linalg.lstsq(matrix/matrix[-1, -1]/np.outer(scale, scale), 1/scale,
                                      rcond=1e-12)[0]/scale
            weights /= weights.sum()
            t1 = [sum(w*k[0][i] for w, k in zip(weights, kept)) for i in range(self.n)]
            t2 = [{p: sum(float(w)*k[1][n][p].astype(float) for w, k in zip(weights, kept))
                   for p in self.pairs} for n in range(len(self.x))]
        raise SystemExit('cc_gausslet_blocks: CCSD does not converge')


def whole(path, residual=RESIDUAL, change=CHANGE):
    space = Sites(Basis(path))
    x, e = space.empty()
    coupled = Coupled(space, x, e)
    result = coupled.solve(residual, change)
    return result | {'second_order': coupled.second_order, 'hartree_fock': space.hartree_fock,
                     'functions': math.prod(space.basis.shape)}


# The method without noise ---------------------------------------------------------------------------

def natural(coupled, most):
    """Orbitals with the largest occupations, GMP-EQ-011, at most so many and no set of equal ones
    divided, by the limit of the module."""
    found = []
    for t in coupled.first():
        density = 0
        for i, j in coupled.pairs:
            u = 2*t[i, j]-t[i, j].T
            density = density+(1 if i == j else 2)*(u@t[i, j].T+u.T@t[i, j])
        n, v = np.linalg.eigh((density+density.T)/2)
        found.append((n[::-1], v[:, ::-1]))
    every = np.sort(np.concatenate([np.repeat(n, c) for (n, _), c in zip(found, coupled.space.counts)]))[::-1]
    kept, equal = min(most, len(every)), 2.0**-43*len(every)*every[0]
    while 0 < kept < len(every) and every[kept-1]-every[kept] < equal:
        kept -= 1
    check(kept > 0, 'no virtual function is kept')
    return kept, [x@v[:, n >= every[kept-1]-equal/2] for x, (n, v) in zip(coupled.x, found)]


def inside(space, x):
    """The same functions as orbitals with levels."""
    levels, orbitals = [], []
    for f, y in zip(space.fock, x):
        e, turn = np.linalg.eigh(y.T@f@y)
        levels.append(e)
        orbitals.append(y@turn)
    return Coupled(space, orbitals, levels)


def method(path, shells, most, active):
    basis = Basis(path)
    space = Sites(basis)
    functions, x = given_functions(basis, shells), []
    limit = 2.0**-43*len(functions)
    for block in space.blocks:
        o = block.occupied(space.orbitals())

        def projected(a, o=o):
            return a if o is None else a-o@(o.T@a)
        y = projected(np.stack([block.vector(f) for f in functions], 1))
        norms = np.linalg.norm(y, axis=0)
        y = y[:, norms**2 > limit]/norms[norms**2 > limit]
        s, turn = np.linalg.eigh(y.T@y)
        x.append(np.linalg.qr(projected(y@turn[:, s > limit]/np.sqrt(s[s > limit])))[0])
    first, x = natural(inside(space, x), most)
    kept, x = natural(inside(space, x), active)
    small = inside(space, x)
    solution = small.solve(residual=1e-8, change=1e-10)
    # From here on all orbitals of the basis; amplitudes are zero outside of the active space.
    orbitals, levels = space.empty()
    every = Coupled(space, orbitals, levels)
    turn = [a.T@b for a, b in zip(orbitals, small.x)]

    def filled(t):
        return [{p: u@m@u.T for p, m in r.items()} for u, r in zip(turn, t)]
    exact = every.product(every.g, every.first())
    o1, o2 = every.residual([turn[0]@t for t in small.t1], filled(small.t2))
    second = [{(i, j): g[i, j]-t[i, j]*every.denominator(n, i, j) for i, j in every.pairs}
              for n, (g, t) in enumerate(zip(every.g, filled(small.first())))]
    left = max(np.abs(u.T@m@u).max() for r in (o2, second) for u, k in zip(turn, r) if u.shape[1]
               for m in k.values())
    check(left < 1e-7, f'the residual inside of the active space is {left:.1e}')
    singles = sum(2*float(np.sum(r*r/(space.levels[i]-levels[0]))) for i, r in enumerate(o1))
    lowering, theta = zip(*(step(every, r) for r in (o2, second)))
    f, rest = lowering[0]/lowering[1], exact-small.second_order
    return {'energy': solution['energy']+f*rest+singles, 'active_space': solution['energy'],
            'second_order_active': small.second_order, 'second_order': exact, 'ratio': f,
            'lengths': theta, 'lowerings': lowering, 'singles_outside': singles, 'first_space': first,
            'active': kept, 'inside': float(left), 'iterations': solution['iterations']}


def step(every, residual):
    """-b^2/a and theta = b/a of GMP-EQ-007 with exact traces and the sum of exponentials GMP-EQ-105."""
    space, levels = every.space, every.space.levels
    shift = {(i, j): SHIFT+max(0, -levels[i]-levels[j]) for i, j in every.pairs}
    kinetic = [[np.linalg.eigh(t) for t in b.kinetic()] for b in space.blocks]
    largest = sum(max(k[a][0][-1] for k in kinetic) for a in range(3))
    tau = [0.05/(2*largest+max(shift.values()))]
    while tau[-1] < 6/min(shift.values()):
        tau.append(tau[-1]*math.exp(SPACING))
    tau, a, b = np.array(tau), 0, 0
    for n, (parts, x, r) in enumerate(zip(kinetic, every.x, residual)):
        t = np.add.outer(np.add.outer(parts[0][0], parts[1][0]), parts[2][0]).ravel()
        z = np.kron(np.kron(parts[0][1], parts[1][1]), parts[2][1]).T@x
        decay = np.exp(-np.outer(t, tau))
        for i, j in every.pairs:
            d = z@r[i, j]@z.T
            d *= (decay*(SPACING*tau*np.exp(-tau*shift[i, j])))@decay.T
            d = z.T@d@z
            weight = space.counts[n]*(1 if i == j else 2)
            both = 2*d-d.T
            b += weight*float(np.vdot(r[i, j], both))
            a -= weight*float(np.sum(both*d*every.denominator(n, i, j)))
    return -b*b/a, b/a


# Complete integrals ---------------------------------------------------------------------------------

def unpacked(packed):
    """(pq|rs) from the matrix over pairs, number q(q+1)/2+p for p <= q."""
    m = round((math.sqrt(8*len(packed)+1)-1)/2)
    p, q = np.indices((m, m))
    pair = (np.maximum(p, q)*(np.maximum(p, q)+1)//2+np.minimum(p, q)).ravel()
    g = np.empty((m*m, m*m))
    for rows in range(0, m*m, 1024):
        g[rows:rows+1024] = packed[pair[rows:rows+1024]][:, pair]
    return g.reshape(m, m, m, m)


def of_pairs(finer, x):
    """Matrix over pairs from functions at the sites of a basis, one action of V for each pair."""
    m = x.shape[1]
    pairs = [(p, q) for q in range(m) for p in range(q+1)]
    left, right = map(np.array, zip(*pairs))
    weight, result = finer.weight.ravel()[:, None], np.empty((len(pairs), len(pairs)))
    n = finer.shape
    factors = [[np.ascontiguousarray(p[:, :, k]) for k in range(len(finer.omega))] for p in finer.pair]
    for first in range(0, len(pairs), 64):
        columns = slice(first, first+64)
        charges = (x[:, left[columns]]*x[:, right[columns]]/weight).reshape(n[0], -1)
        image = np.zeros((n[0]*n[1]*n[2], charges.shape[1]//(n[1]*n[2])))
        for k, omega in enumerate(finer.omega):
            y = (omega*factors[0][k]@charges).reshape(n[0], n[1], -1)
            y = np.matmul(factors[1][k], y).reshape(n[0]*n[1], n[2], -1)
            image += np.matmul(factors[2][k], y).reshape(image.shape)
        image /= weight
        for rows in range(0, len(pairs), 512):
            r = slice(rows, rows+512)
            result[r, columns] = (x[:, left[r]]*x[:, right[r]]).T@image
    return (result+result.T)/2


def in_the_space(h, packed, occupied):
    space = Integrals(h, unpacked(packed), occupied)
    coupled = Coupled(space, *space.empty())
    solution = coupled.solve(residual=1e-8, change=1e-10)
    return {'energy': solution['energy'], 'second_order': coupled.product(coupled.g, coupled.first()),
            'iterations': solution['iterations']}


def complete(path, finer_path):
    document, folder = json.loads(Path(path).read_text()), Path(path).parent
    given = document['results']['active_space']
    check(given and given['two_body'], 'no active space with integrals')

    def array(x):
        return np.fromfile(folder/x['file'], '<f8').reshape(x['shape'], order='F')
    basis, finer = Basis(folder/document['input']['gausslet_mp2']['reference']), Basis(finer_path)
    c = np.stack([x.ravel(order='F') for x in basis.orbitals], 1)@array(given['rotation'])
    functions = np.hstack([c, array(given['orbitals'])])
    m, occupied, h = functions.shape[1], c.shape[1], array(given['one_body'])
    check(np.abs(functions.T@functions-np.eye(m)).max() < 1e-8, 'orbitals are not orthonormal')
    rows, columns = np.tril_indices(m*(m+1)//2)
    rule = np.empty((m*(m+1)//2,)*2)
    rule[rows, columns] = rule[columns, rows] = array(given['two_body']).ravel()
    del rows, columns
    result = {'rule': in_the_space(h, rule, occupied)}
    del rule
    y = at_finer_sites(basis, finer)
    at = np.stack([finer.product(*y, f.reshape(basis.shape, order='F')).ravel() for f in functions.T], 1)
    result['metric_defect'] = float(np.abs(at.T@at-np.eye(m)).max())
    print(f'{m} functions, metric at the finer sites within {result["metric_defect"]:.1e}', flush=True)
    result['complete'] = in_the_space(h, of_pairs(finer, at), occupied)
    result |= {'occupied': occupied, 'active': m-occupied, 'finer_functions': math.prod(finer.shape)}
    return result


# Tests on small sets --------------------------------------------------------------------------------

def dense(basis):
    """h and V as matrices over all sites, one unit vector after the other."""
    n, h, v = math.prod(basis.shape), [], []
    for k in range(n):
        x = np.zeros(n)
        x[k] = 1
        x = x.reshape(basis.shape)
        exchange = sum(c*basis.v(c*x) for c in basis.orbitals)
        h.append((basis.fock(x)-basis.potential*x+exchange).ravel())
        v.append(basis.v(x).ravel())
    return np.array(h).T, np.array(v).T


def test(programs):
    helium = {'charge': 0, 'multiplicity': 1, 'geometry': {'unit': 'bohr', 'atoms': [
        {'element': 'He', 'position': [0, 0, 0]}]}}
    hydride = {'charge': 0, 'multiplicity': 1, 'geometry': {'unit': 'bohr', 'atoms': [
        {'element': 'Li', 'position': [0, 0, 0]}, {'element': 'H', 'position': [0, 0, 1.3]}]}}
    hydrogen = {'charge': 0, 'multiplicity': 1, 'geometry': {'unit': 'bohr', 'atoms': [
        {'element': 'H', 'position': [0, 0, 0]}, {'element': 'H', 'position': [0, 0, 1.4]}]}}
    # He and LiH on few sites, as S3w and S8n of the plan, and H2. Every axis of He has a mirror with sites on
    # it, the long one of H2 a mirror without, that of LiH none.
    sets = {'He': (helium, 3, [[-1, 1], [-1, 1], [-2, 2]], [(0, 2), (0, 1)], 'both',
                   [(0, 0, [0.5, 3]), (0, 1, [0.7]), (0, 2, [1])], 5),
            'H2': (hydrogen, 3, [[-1, 1], [-1, 1], [-1, 4]], [(0, 1), (1, 1)], 'both',
                   [(0, 0, [0.5]), (1, 0, [0.5]), (0, 1, [0.7]), (1, 1, [0.7])], 4),
            'LiH': (hydride, 0.9, [[-1, 1], [-1, 1], [-2, 3]], [(0, 2.7), (1, 0.7), (0, 1.4)], 'first',
                    [(0, 0, [2]), (0, 1, [1]), (1, 0, [1]), (1, 1, [0.6])], 5)}

    def run(program, folder, text):
        path = folder/f'{program}.json'
        path.with_suffix('.in').write_text(json.dumps({'schema': {'name': 'mahoqc-input', 'version': 2}} |
                                                      text))
        with open(path, 'wb') as output:
            subprocess.run([str(programs/program), path.with_suffix('.in').name], cwd=folder, stdout=output,
                           check=True)
        return path
    for name, (system, core, sites, start, on, functions, active) in sets.items():
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            shells = [{'atom': a, 'angular_momentum': l, 'exponents': x} for a, l, x in functions]
            numerics = {'numerics': {'scalar_type': 'binary64'}, 'system': system}
            path = run('mahoqc-gausslet-scf', folder, numerics | {'method': {'name': 'rhf'}, 'gausslet': {
                'line': 'w652-1', 'strength': 0.6, 'core_factor': core, 'spacing': 10, 'on_sites': on,
                'box': {'sites': sites}, 'integral_bits': 20, 'coulomb_sum': {
                    'tolerance': 1e-3, 'range': 40, 'last_node': 200},
                'start': [{'atom': a, 'exponent': x} for a, x in start]}} | {'numerics': {
                    'scalar_type': 'binary64', 'thresholds': {'gausslet_residual': 1e-7}}})
            space = run('mahoqc-gausslet-mp2', folder, numerics | {'gausslet_mp2': {
                'reference': path.name, 'functions': shells, 'random_vectors': 0,
                'active': {'orbitals': active, 'integrals': True}}})
            program = json.loads(run('mahoqc-gausslet-cc', folder, numerics | {'gausslet_cc': {
                'space': space.name, 'random_vectors': 0}}).read_text())['results']['energy']
            basis = Basis(path)
            found = whole(path, 1e-8, 1e-10)
            h, v = dense(basis)
            c = np.stack([x.ravel() for x in basis.orbitals], 1)
            n, o = len(h), c.shape[1]
            # The product GCL-EQ-110 against that of the sites.
            sites_of = Sites(basis)
            generator, u = np.random.default_rng(1), {}
            parts = [basis.reflected(a) for a in range(3)]
            for key in sites_of.keys:
                u[key] = np.kron(np.kron(*(parts[a][key[a]] for a in (0, 1))), parts[2][key[2]])
            full = sum(a@generator.normal(size=(a.shape[1],)*2)@a.T for a in u.values())
            for a, b in ((0, 1), (1, 2), (0, 2)):  # the same under an exchange of equal axes
                if basis.sets[a] == basis.sets[b] and basis.place[a] == basis.place[b]:
                    order = np.swapaxes(np.arange(n).reshape(basis.shape), a, b).ravel()
                    full = (full+full[np.ix_(order, order)])/2
            product = sites_of.ladder([u[b.key].T@full@u[b.key] for b in sites_of.blocks])
            worst = max(np.abs(m-u[b.key].T@(v*full)@u[b.key]).max()
                        for m, b in zip(product, sites_of.blocks))
            print(f'{name}: product in the blocks within {worst:.1e}')
            good = worst < 1e-12*np.abs(v*full).max()*n
            if o == 1:  # two electrons: lowest eigenvalue of h + h + V
                matrix = np.kron(h, np.eye(n))+np.kron(np.eye(n), h)+np.diag(v.ravel())
                repulsion = math.prod(basis.charges)/1.4 if len(basis.charges) == 2 else 0
                other = float(np.linalg.eigvalsh((matrix+matrix.T)/2)[0]+repulsion-basis.hartree_fock)
            else:  # the same equations with four-index integrals over all orbitals
                q = np.linalg.qr(np.hstack([c, np.eye(n)]))[0][:, :n]
                q[:, :o] = c
                half = np.einsum('ip,iq->ipq', q, q)
                g = np.einsum('ipq,irs->pqrs', half, np.einsum('ij,jrs->irs', v, half, optimize=True),
                              optimize=True)
                integral = Integrals(q.T@h@q, g, o)
                other = Coupled(integral, *integral.empty()).solve(1e-8, 1e-10)['energy']
            small = method(path, shells, 1000, active)
            every = method(path, shells, 1000, 1000)
            for what, one, two, limit in (
                    ('whole basis', found['energy'], other, 1e-9),
                    ('active space, by blocks and by mahoqc-gausslet-cc', small['active_space'],
                     program['active_space']['value'], 1e-9)):
                print(f'{name}: {what} {1000*one:.7f} and {1000*two:.7f} mEh')
                good &= abs(one-two) < limit
            print(f'{name}: without noise, {small["active"]} and {every["active"]} active orbitals: '
                  f'{1000*small["energy"]:.4f} and {1000*every["energy"]:.4f} mEh')
            # The part outside is there and leaves less than a fourth of what it adds.
            good &= abs(small['energy']-other) < abs(small['energy']-small['active_space'])/4
            check(good, f'{name} fails')
    return {}


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('mode', choices=('whole', 'method', 'complete', 'test'))
    parser.add_argument('documents', nargs='*', type=Path)
    parser.add_argument('--functions', type=Path, help='input of mahoqc-gausslet-mp2 with the functions')
    parser.add_argument('--space', type=int, help='largest number of functions in the first space')
    parser.add_argument('--active', type=int, help='largest number of active orbitals')
    parser.add_argument('--programs', type=Path, help='folder of the MahoQC programs, for the test')
    parser.add_argument('--output', type=Path, help='result as JSON')
    args = parser.parse_args()
    if len(args.documents) != {'whole': 1, 'method': 1, 'complete': 2, 'test': 0}[args.mode]:
        parser.error('wrong number of documents')
    start = time.monotonic()
    if args.mode == 'method':
        if not (args.functions and args.space and args.active):
            parser.error('--functions, --space and --active are required')
        shells = json.loads(args.functions.read_text())['gausslet_mp2']['functions']
        result = method(args.documents[0], shells, args.space, args.active)
    elif args.mode == 'test':
        result = test(args.programs.resolve())
    else:
        result = {'whole': whole, 'complete': complete}[args.mode](*args.documents)
    result = {'mode': args.mode} | result | {
        'seconds': round(time.monotonic()-start, 1),
        'MiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024}
    if args.output:
        new = args.output.with_name(args.output.name+'.new')
        new.write_text(json.dumps(result, indent=1)+'\n')
        os.replace(new, args.output)
    print(result)


if __name__ == '__main__':
    main()
