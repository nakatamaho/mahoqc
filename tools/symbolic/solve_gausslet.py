#!/usr/bin/env python3
"""Independent verification of the closed-shell solver in the product basis (G3, part B).

Equations: GRH-EQ-002 and GRH-EQ-004 to GRH-EQ-009 of the formulation; GRH-EQ-103, GRH-EQ-104,
GRH-EQ-107 and GRH-EQ-115 of docs/derivations/gausslet/gausslet-rhf.md. Criteria:
docs/verification/gausslet-rhf.md, part B. This is numerics, not symbolic proof.

The probe prints numbers of production only. This program owns all expected values:

dense       an own self-consistent program with complete matrices of the stored factors in 50
            digits: complete diagonalization, mixed density matrices, no trial space and no
            extrapolation; the matrix GRH-EQ-103 of the second derivatives;
returned    energy, epsilon, residual, estimates and defect again from the returned orbitals;
outcomes    the outcome and the counts that follow from the history and the request;
saddles     states that are no minimum or not even, known in closed form, for the tests that must
            reject them;
selection   the stages of the plan for the choice between solutions, also on made-up records.

Common inputs are the stored factors, which were the subject of G1 and G2.
Assumptions: charges, weights and exponents positive, all numbers real.
"""
import argparse
import json
import math
import os
import random
import resource
from pathlib import Path

from mpmath import mp, mpf

import determinant_gausslet as determinant
import integrate_gausslet as one
import product_gausslet as product
from determinant_gausslet import Arrays, Determinant, Fock, Set, Setup, circle, image, inner
from integrate_gausslet import check, decode, encode, rounded, within
from product_gausslet import FEW_TERMS, FULL_SUM, Request, Tokens

EIGHTEEN = (0, 1), (-1, 1), (-1, 1)
SIXTY = determinant.SITES
THRESHOLD = {24: mpf(2)**-6, 53: mpf(2)**-20, 113: mpf(2)**-60, 256: mpf(2)**-60}
PLENTY = 2**40  # bytes
KEEP = mpf(1)/8  # share of the old density that the dense program keeps
SEED = determinant.SEED
STRENGTH = '0.5'  # of the maps, wider than in part A, for energies that binary32 can resolve
BYTES = {24: 4, 53: 8, 113: 16, 256: 72}  # of a stored number
OBJECT = {24: 4, 53: 8, 113: 16, 256: 32}  # of these the bytes that the counter of the probe sees
ROW, VECTORS = 64, 3  # numbers for each row of the extrapolation; how many of them are vectors
PAIRS = {24: 8, 53: 8, 113: 30, 256: 30}  # longest history of `scf`, from the text of its design
TAU = mpf('1e-6')  # hartree, threshold for the full systems
SAFE = mpf(1)/1000  # largest residual, in units of lambda_1, for the estimates of second order


class Row:
    """One update of the history."""

    def __init__(self, t):
        self.vectors, self.restarted, self.accepted = t.int(), t.int() == 1, t.int() == 1
        self.numbers = [optional(t) for _ in range(6)]
        self.occupied, self.empty, self.energy, self.residual, self.inside, self.noise = \
            self.numbers


def numbers_only(row):
    """The words of `solve` but for times, use of memory and sizes."""
    return row[0], row[11:]


def optional(t):
    word = next(t.words)
    return None if word == '-' else decode(word)


class Solved:
    """Output of `solve`."""

    def __init__(self, row):
        self.refused = None
        if row[0] == 'refused':
            self.bytes, self.refused = int(row[1]), ' '.join(row[2:])
            return
        t = Tokens(row[1:])
        self.seconds, self.peak = t.int()/1000, t.int()
        self.occupied, *self.sizes = (t.int() for _ in range(8))
        # -1 if it is not measured
        check(self.peak <= self.sizes[-1], f'{self.peak} bytes used of {self.sizes[-1]}')
        self.outcome, self.reason = next(t.words), next(t.words)
        self.one_body, self.interaction, *self.rounding_actions = (t.int() for _ in range(4))
        self.history = [Row(t) for _ in range(t.int())]
        self.present = t.int() == 1
        if self.present:
            self.parts, self.total = t.numbers(5), t.number()
            self.residual, self.convergence, self.defect = t.numbers(3)
            self.fields = t.numbers(6)
            self.arrays = t.number()
            self.rounding = [optional(t) for _ in range(2)]
            self.epsilon = [t.numbers() for _ in range(self.occupied)]
        t.end()


class Dense:
    """The own self-consistent program for one set of matrices."""
    DIGITS = 50
    GOAL = mpf(2)**-80

    def __init__(self, model, occupied):
        self.model, self.occupied, self.n = model, occupied, len(model.h)
        with mp.workdps(self.DIGITS):
            self.h = mp.matrix(model.h)

    def fock(self, density):
        """h + 2 J - K for the density matrix of one spin."""
        n, v = range(self.n), self.model.v
        charges = [2*density[i][i] for i in n]
        f = mp.matrix(self.n)
        for i in n:
            for j in n:
                f[i, j] = self.h[i, j]-v[i][j]*density[i][j]
            f[i, i] += mp.fdot(v[i], charges)
        return f

    def lowest(self, matrix):
        """Occupied orbitals and all levels, by a complete diagonalization."""
        levels, vectors = mp.eigsy(matrix)
        self.levels, self.vectors = list(levels), vectors
        return [[vectors[i, a] for i in range(self.n)] for a in range(self.occupied)]

    def density(self, c):
        return [[mp.fsum(x[i]*x[j] for x in c) for j in range(self.n)] for i in range(self.n)]

    def solve(self, label, start=None, keep=KEEP, limit=400):
        """Mixes density matrices, of which `keep` of the old one stays. A residual above the goal
        is a failure."""
        with mp.workdps(self.DIGITS):
            c = self.lowest(self.h) if start is None else start
            density = self.density(c)
            for self.steps in range(1, limit+1):
                c = self.lowest(self.fock(density))
                new = self.density(c)
                change = max(abs(a-b) for x, y in zip(new, density) for a, b in zip(x, y))
                density = [[keep*b+(1-keep)*a for a, b in zip(x, y)]
                           for x, y in zip(new, density)]
                if change < self.GOAL/2**12:
                    break
            self.c = c
            self.energy = self.model.total(self.model.parts(c))
            self.norm = mp.sqrt(mp.fsum(v*v for r in self.residual(c) for v in r))
        check(self.norm <= self.GOAL, f'{label}: residual of the dense program '
              f'{mp.nstr(self.norm, 3)} after {self.steps} updates')
        return self

    def residual(self, c):
        images = [self.model.fock(c, x) for x in c]
        return [[f-mp.fsum(inner(y, images[a])*y[i] for y in c) for i, f in enumerate(images[a])]
                for a in range(len(c))]

    def curvature(self):
        """Eigenvalues of GRH-EQ-103 as a complete matrix over occupied and empty orbitals."""
        with mp.workdps(30):
            c, v = self.c, self.model.v
            empty = [[self.vectors[i, k] for i in range(self.n)]
                     for k in range(self.occupied, self.n)]
            count = range(self.occupied)
            pairs = [[image(v, circle(a, b)) for b in c] for a in c]
            charges = [[circle(a, u) for u in empty] for a in c]
            potentials = [[image(v, q) for q in some] for some in charges]
            index = [(a, u) for a in count for u in range(len(empty))]
            h = mp.matrix(len(index))
            for i, (a, u) in enumerate(index):
                for j, (b, w) in enumerate(index[:i+1]):
                    value = 4*inner(charges[a][u], potentials[b][w])
                    value -= inner(circle(empty[u], empty[w]), pairs[a][b])
                    value -= inner(charges[b][u], potentials[a][w])
                    if a == b and u == w:
                        value += self.levels[self.occupied+u]-self.levels[a]
                    h[i, j] = h[j, i] = value
            return list(mp.eigsy(h, eigvals_only=True))


def projectors(c, other):
    """Spectral norm of the difference of c c^T for two sets of columns."""
    n = range(len(c[0]))
    d = mp.matrix(len(c[0]))
    for i in n:
        for j in range(i+1):
            d[i, j] = d[j, i] = mp.fsum(x[i]*x[j] for x in c)-mp.fsum(x[i]*x[j] for x in other)
    return max(map(abs, mp.eigsy(d, eigvals_only=True)))


def orthonormal(vectors):
    found = []
    for x in vectors:
        for _ in range(2):
            for y in found:
                s = inner(x, y)
                x = [a-s*b for a, b in zip(x, y)]
        size = mp.sqrt(inner(x, x))
        found.append([v/size for v in x])
    return found


class Record:
    """A solution as a file keeps it: the outcome, the energy and what its estimates need."""
    NUMBERS = 'energy', 'residual', 'arrays', 'energy_rounding', 'residual_rounding'

    def __init__(self, outcome, *numbers):
        self.outcome = outcome
        for name, value in zip(self.NUMBERS, numbers, strict=True):
            setattr(self, name, value)

    def complete(self):
        return self.outcome == 'converged' and \
            all(getattr(self, name) is not None for name in self.NUMBERS) and \
            self.residual_rounding <= TAU/2

    def allowance(self, curvature):
        """c(E) of the plan, for a positive curvature."""
        return self.energy_rounding+4*(self.residual+self.residual_rounding)**2/curvature


def agree(a, b, distance, curvature):
    return abs(a.energy-b.energy) <= a.allowance(curvature)+b.allowance(curvature) and \
        near(a, b, distance, curvature)


def near(a, b, distance, curvature):
    return distance <= 8*(a.residual+b.residual)/curvature


class Unresolved(Exception):
    """The energy cannot be used, with the stage that says so."""


def choose(records, tools):
    """The stages of the plan, docs/verification/gausslet-rhf.md#selection, for S1, S2 and all
    further solutions, in their order. `tools` gives, when a stage needs it: curvature(name), the
    smallest eigenvalue or nothing if it is inconclusive; distance(a, b) of two occupied spaces;
    fourth() and escape(name), one more solution each; and odd(name), the norm of the odd part of
    the orbitals. Returned are the name of the solution and its curvature.
    Names with a point, like S3.5, are a list of draws fixed beforehand: those that stalled have no
    further effect, but not all of them may."""
    stalled = [name for name in records if '.' in name and records[name].outcome == 'stalled']
    if stalled and len(stalled) == sum('.' in name for name in records):
        raise Unresolved('complete')
    records = {name: r for name, r in records.items() if name not in stalled}
    escaped = False
    while True:
        if not all(r.complete() for r in records.values()):
            raise Unresolved('complete')
        order = list(records)  # an escape is the last one
        anchor = min(order, key=lambda name: records[name].energy)  # of equal ones the first
        best, curvature = records[anchor], tools.curvature(anchor)
        if curvature is None or curvature == 0 or (curvature < 0 and escaped):
            raise Unresolved('curvature')
        if curvature > 0:
            break
        records['escape'], escaped = tools.escape(anchor), True

    def same(a, b):
        return agree(records[a], records[b], tools.distance(a, b), curvature)
    for name in order:
        r = records[name]
        if abs(r.energy-best.energy) <= r.allowance(curvature)+best.allowance(curvature) and \
                not near(r, best, tools.distance(name, anchor), curvature):
            raise Unresolved('conflict')
    if same('S1', 'S2') and same('S1', anchor) and same('S2', anchor):
        chosen = 'S1'
    else:
        records['S4'] = tools.fourth()
        if not records['S4'].complete():
            raise Unresolved('complete')
        if not same('S4', anchor):
            raise Unresolved('choice')
        chosen = anchor
    r = records[chosen]
    if tools.odd(chosen) > 16*r.residual/curvature:
        raise Unresolved('symmetry')
    if chosen != anchor:
        curvature = tools.curvature(chosen)
        if curvature is None or curvature <= 0:
            raise Unresolved('curvature')
    return chosen, curvature


def lowest(values):
    """The curvature from (value, residual, steps) of three starts, or nothing."""
    if len(values) != 3 or any(r > mpf('1e-3') or abs(v) <= r or n > 60 for v, r, n in values):
        return None
    least, most = (f(v for v, _, _ in values) for f in (min, max))
    return least if most-least <= min(abs(least), abs(most))/100 else None


class Solver(Determinant):
    """The solver on small sets, for one precision."""

    def __init__(self, *arguments):
        super().__init__(*arguments)
        self.rows = {}  # declared factors for `row`
        self.allowed = None

    # The probe -------------------------------------------------------------------

    def ask(self, start, threshold=None, shift=mpf(1)/8, vectors=60, updates=200, rounding=1,
            limit=PLENTY, name='x'):
        self.asked = {'threshold': threshold or THRESHOLD[self.p], 'shift': shift,
                      'vectors': vectors, 'updates': updates, 'rounding': rounding}
        return ['solve', name, *start, encode(self.asked['threshold']), encode(shift), vectors,
                updates, rounding, limit]

    @staticmethod
    def functions(*pairs):
        return ['functions', len(pairs), *(w for a, z in pairs for w in (a, encode(mpf(z))))]

    def given(self, vectors):
        return ['vectors', *self.matrix_words(vectors)]

    def orbitals_of(self, row):
        t = Tokens(row)
        return [t.numbers() for _ in range(t.int())]

    # Sets ------------------------------------------------------------------------

    def few(self, name, sites=EIGHTEEN):
        """D1, D2 or D4 with its factors. D4 has smaller pair factors than in part A, where the
        interaction is 10^7 hartree beside 300 of h, so that the energy has many minima."""
        request = self.request(name, sites)
        request.strength = rounded(mpf(STRENGTH), self.p)
        if name == 'D4':
            start, arrays = self.declared(request)
            for x in arrays.sets:
                x.pair = [([[v/128 for v in row] for row in m], e/128) for m, e in x.pair]
            return self.again(start, arrays), arrays
        start = [*self.start(request), ['prepare']]
        rows = self.good([*start, ['arrays'], ['sites']])
        plan = Setup(rows[-4], request.charges)
        t = Tokens(rows[-2])
        sets = [Set(t, plan.shape[plan.sets.index(s)]) for s in range(max(plan.sets)+1)]
        t.end()
        arrays = Arrays(plan, sets, self.repulsion(request))
        t = Tokens(rows[-1])
        arrays.sites, arrays.nuclei = [t.numbers() for _ in range(3)], request.nuclei
        # Formed once: later runs get the factors back, with the sites.
        given = ['declare', *(w for x in sets for w in x.words())]
        return [*start[:-1], given, ['sites', *rows[-1]]], arrays

    def row(self, t, v, attraction=None, near=False):
        """Sites in a row with these matrices T and V, and nothing else, or with a multiple of
        this attraction. The weights and the sum differ between the types, so V is divided by
        them, with p bits. With `near` two nuclei 2^-(p+13) bohr apart take the place of the
        atom; all matrices and weights keep their bits."""
        n = len(t)
        if (n, near) not in self.rows:
            request = self.request('atom', ((0, n-1), (0, 0), (0, 0)))
            if near:
                request = Request(self.p, [(1, (0, 0, 0)), (1, (1, 0, 0))], sites=request.sites,
                                  sums=FEW_TERMS, more=(1, 0) if self.p <= 53 else (2, 0))
                request.shift = -self.p-13
            self.rows[n, near] = self.declared(request, False)
        start, arrays = self.rows[n, near]
        if near:
            _, atom = self.row(t, v)
            check(arrays.plan.weights == atom.plan.weights and arrays.plan.sets == atom.plan.sets,
                  'the same row for other nuclei')
            for a, b in zip(arrays.sets, atom.sets, strict=True):
                a.weights = b.weights
        x, y, z = arrays.axes
        for a in arrays.sets:
            for some in (a.kinetic, a.gaussian, a.pair):
                some[:] = [([[mpf(0)]*a.n for _ in range(a.n)], mpf(0)) for _ in some]
        for a in (y, z):
            a.pair[1] = a.gaussian[1] = ([[mpf(1)]], mpf(0))
        if attraction:
            x.gaussian[1] = ([[mpf(e) for e in line] for line in attraction], mpf(0))
        x.kinetic = [([[mpf(e) for e in line] for line in t], mpf(0))]
        factor = (y.weights[0]*z.weights[0])**2/arrays.plan.weights[1]
        x.pair[1] = ([[rounded(mpf(v[i][j])*x.weights[i]*x.weights[j]*factor, self.p)
                       for j in range(n)] for i in range(n)], mpf(0))
        return self.again(start, arrays), arrays

    @staticmethod
    def searched(seed):
        """Random matrices with a positive T, and one or two starting vectors."""
        source = random.Random(seed)

        def symmetric(n, divisor):
            a = [[0]*n for _ in range(n)]
            for i in range(n):
                for j in range(i+1):
                    a[i][j] = a[j][i] = source.randrange(-64, 65)/divisor
            return a
        n = source.choice((3, 4, 5, 6))
        t = symmetric(n, 8)
        for i in range(n):
            t[i][i] = sum(map(abs, t[i]))+source.randrange(8)/8
        size = source.choice((1, 2, 4, 8, 16))
        v = [[4*size*x for x in line] for line in symmetric(n, 64)]
        count = source.choice((1, 2))
        return t, v, [[mpf(source.randrange(-16, 17))/16 for _ in range(n)] for _ in range(count)]

    # Rules -----------------------------------------------------------------------

    def allowance(self, now=mpf(0), before=mpf(0)):
        """Of a rise between two energies with these estimates of their rounding: with them, four
        times the threshold of `scf` for the change of the energy. That one comes from an
        exponential of a logarithm up to 142, so the number of the solver is taken after a test."""
        if self.allowed is None:
            self.allowed = decode(self.good([['allowance', '0p0', '0p0']])[0][0])
            want = 64*(2*self.eps)**(mpf(4)/5)
            check(abs(self.allowed-want) <= 2**9*self.eps*want, 'allowance for the energy')
        return self.allowed+now+before

    def noise(self, parts, roundings):
        """The estimate for one energy, from the text of the design."""
        nuclear, one_electron, kinetic, *others = parts
        return mp.sqrt(roundings)*self.eps*mp.fsum(
            map(abs, (nuclear, kinetic, one_electron-kinetic, *others)))

    def computed(self, parts):
        """The total energy with the roundings of the solver."""
        nuclear, one_electron, _, *others = parts
        total = rounded(nuclear+one_electron, self.p)
        for part in others:
            total = rounded(total+part, self.p)
        return total

    def rose(self, now, before):
        """Whether the energy of an update is above that of another one by more than the
        allowance. The difference is rounded once as the solver does. The sum of the allowance is
        not, and a case that this could decide is a failure."""
        with mp.workprec(4*self.p):
            difference = rounded(now.energy-before.energy, self.p)
            allowance = self.allowance(now.noise, before.noise)
            check(abs(difference-allowance) > 8*self.eps*allowance, 'rise next to the allowance')
            return difference > allowance

    def precision_of_scf(self):
        return 8*(2*self.eps)**(mpf(3)/4)

    def consistent(self, label, x, threshold, vectors, updates, rounding, plan,
                   estimable=True, **_):
        """The outcome and the counts that follow from the history, and the history itself.
        `estimable` tells whether the estimate of the rounding does more than a test of ranges."""
        occupied, rows, functions = x.occupied, x.history, plan.functions
        roundings = plan.action()+functions+occupied**2+8
        lost = mpf(2)**(one.NORMAL[self.p]+4)  # by underflow in the noise
        check(1 <= len(rows) <= updates, f'{label}: number of updates')
        check(all(r.accepted for r in rows[:-1]), f'{label}: update after one that failed')
        accepted, last = [r for r in rows if r.accepted], rows[-1]
        check(x.present == bool(accepted), f'{label}: solution without an accepted update')
        for before, r in zip(rows, rows[1:]):
            most = 3*occupied if r.restarted else before.vectors+occupied
            check(r.vectors <= min(most, vectors, functions), f'{label}: size of the space')
            check(r.restarted == (before.vectors+occupied > vectors), f'{label}: restart')
            check(r.restarted or r.vectors > before.vectors, f'{label}: no new direction')
            check(not r.accepted or not self.rose(r, before), f'{label}: energy rose')
        for r in rows:
            check(occupied <= r.vectors <= vectors, f'{label}: vectors')
            check(not r.accepted or None not in (r.energy, r.residual, r.inside, r.occupied),
                  f'{label}: numbers of an accepted update')
            check((r.empty is None) == (r.occupied is None or r.vectors == occupied),
                  f'{label}: empty level')
            # The parts of an energy are returned for the solution only.
            check((r.noise is None) == (r.energy is None) and (r.energy is None or r.noise >= (
                1-16*self.eps)*mp.sqrt(roundings)*self.eps*abs(r.energy)-lost), f'{label}: noise')
        if x.outcome == 'converged':
            check(last.accepted and last.residual <= threshold, f'{label}: not converged')
        elif x.outcome == 'limit_reached':
            check(last.accepted and last.residual > threshold and len(rows) == updates,
                  f'{label}: limit not reached')
        else:
            check(x.outcome == 'stalled' and (not last.accepted or last.residual > threshold),
                  f'{label}: stalled although converged')
            state = {'small_problem': last.occupied is None, 'no_direction': last.accepted,
                     'orthonormality': last.energy is None and not last.accepted,
                     'energy_rise': not last.accepted and last.energy is not None and
                     len(rows) > 1 and self.rose(last, rows[-2])}
            check(state[x.reason], f'{label}: reason {x.reason}')
        check((x.reason == '-') == (x.outcome != 'stalled'), f'{label}: reason')
        check(all(r.residual > threshold for r in accepted[:-1]), f'{label}: went on')
        pairs = occupied*(occupied+1)//2
        check(x.rounding_actions == ([occupied+1, pairs+1] if rounding and x.present and estimable
                                     else [0, 0]), f'{label}: applications for the rounding')
        if x.present:
            check(rounding or x.rounding == [None, None], f'{label}: rounding without a request')
            check((x.total, x.residual) == (accepted[-1].energy, accepted[-1].residual),
                  f'{label}: solution of another update')
            noise = self.noise(x.parts, roundings)
            check(abs(accepted[-1].noise-noise) <= 16*self.eps*noise+lost, f'{label}: noise')
        # Every vector of each space once, but for a last space that is not orthonormal; and the
        # orbitals of every update that has an energy.
        used = rows[:-1] if (x.reason, last.occupied) == ('orthonormality', None) else rows
        spaces = [a.vectors for a, b in zip(used, [*used[1:], None]) if b is None or b.restarted]
        fresh = sum(r.energy is not None for r in rows)
        check(x.one_body == sum(spaces)+fresh*occupied, f'{label}: applications of h')
        check(x.interaction == sum(m*(m+1)//2 for m in spaces)+fresh*pairs,
              f'{label}: applications of V')

    def small_matrices(self, m):
        """Upper value for the bytes of the matrices of a small problem, from the text of the
        design: of the order m, and of the order of the extrapolation."""
        pairs = PAIRS[self.p]
        rows = pairs+1
        return ((4*pairs+16)*m*m+rows*(3*rows+ROW))*BYTES[self.p]

    def iterations(self, label, given):
        """The bytes for the list of iterations of the small problem: 200 rows of three numbers, one
        of which can be absent, and four integers, three times while it grows. The padding of a
        row is less than two numbers."""
        b = BYTES[self.p]
        least = 3*200*(3*b+min(b, 8)+4*8)
        check(least <= given <= least+3*200*2*OBJECT[self.p],
              f'{label}: {given} bytes for the iterations of the small problem, not {least}')

    def lists(self, label, x, shape, vectors, updates, **_):
        """The bytes of the small problem and of both lists of updates, from the text of the design.
        The counter of the probe does not see the significands of MPFR."""
        m, b, work = min(vectors, math.prod(shape)), BYTES[self.p], BYTES[max(self.p, 53)]
        flag = min(b, 8)  # of a number that can be absent, with its padding
        check(x.sizes[3] >= updates*(6*(b+flag)+8), f'{label}: bytes of the history')
        self.iterations(label, x.sizes[2]-self.small_matrices(m)-512*m*b -
                        sum(n*n for n in shape)*(b+work))

    def storage(self, label, x, arrays, vectors, rounding, updates, **_):
        """The sizes from the text of the design."""
        plan, b = arrays.plan, BYTES[self.p]
        n, m = plan.functions, min(vectors, plan.functions)
        check(x.sizes[0] == (2*m+6*x.occupied+6)*n*b, f'{label}: bytes of the vectors')
        check(x.sizes[1] == 2*m**4*b, f'{label}: bytes of the integrals')
        self.lists(label, x, plan.shape, vectors, updates)
        copied = sum(len(some)*a.n**2 for a in arrays.sets
                     for some in (a.overlap, a.kinetic, a.gaussian, a.pair))
        check(plan.groups == len(plan.charges), f'{label}: sums over the nuclei of a group')
        check(x.sizes[4] == rounding*copied*b, f'{label}: bytes of the factors')
        check(sum(x.sizes[:-1]) == x.sizes[-1], f'{label}: bytes in all')

    def solution(self, label, x, c, again, arrays, model, positive, shift, **_):
        """Every returned number from the returned orbitals, by the own loops, and once more by
        the functions of part A, whose bits must be the same."""
        n, plan, count = arrays.plan.functions, arrays.plan, range(len(c))
        check(len(c) == x.occupied and all(len(y) == n for y in c), f'{label}: orbitals')
        fock, errors, rounding = again
        fock = Fock(fock, n, len(c))
        check((x.parts, x.total, x.epsilon, x.residual) ==
              (fock.parts, fock.total, fock.epsilon, fock.norm),
              f'{label}: not the numbers of the returned orbitals')
        nu = plan.action()+n+len(c)**2+8, plan.action()+2*len(c)+8
        self.energies(label, model, positive, c, fock, nu, False)
        self.residuals(label, model, positive, c, fock, rounding, nu)
        errors, rounding = Tokens(errors).numbers(8), Tokens(rounding)
        check(x.fields == errors[:6] and x.arrays == errors[6] and x.defect == errors[7],
              f'{label}: fields')
        check(x.rounding == [rounding.number() for _ in range(2) if rounding.int()],
              f'{label}: fields of the rounding')
        defect, most = self.defect(c)
        check(defect <= x.defect <= defect+most <= 2**10*self.eps, f'{label}: orthonormality')
        # The levels of the last accepted space: the occupied orbitals span the same space, and
        # the lowest empty level is above that of the complete Fock matrix, by GRH-EQ-006.
        row = [r for r in x.history if r.accepted][-1]
        dense = Dense(model, len(c))
        dense.lowest(dense.fock(dense.density(c)))
        inside = mp.eigsy(mp.matrix([[(x.epsilon[a][b]+x.epsilon[b][a])/2 for a in count]
                                     for b in count]), eigvals_only=True)
        within('highest occupied level', row.occupied-max(inside), x.rounding[0])
        if row.empty is not None:
            # `scf` leaves out the coupling to the occupied orbitals, which is the residual. It
            # moves a level in second order, if the levels are far enough apart.
            above, width = row.empty-dense.levels[len(c)], dense.levels[len(c)]-max(inside)
            slack = x.rounding[0]+(2*x.residual**2/width if width > 4*x.residual else x.residual)
            check(above >= -slack, f'{label}: lowest empty level {mp.nstr(above, 3)} below the '
                  'root')
            check(row.vectors < n or above <= slack, f'{label}: lowest empty level')
        # GRH-EQ-009 with a complete matrix of T, for the residual vectors that were returned.
        own, largest = mpf(0), mpf(0)
        levels = mp.eigsy(mp.matrix(model.t), eigvals_only=True)
        for a in count:
            tau = max(-x.epsilon[a][a], shift)
            m = mp.matrix(model.t)
            for i in range(n):
                m[i, i] += tau
            r = fock.residual[a]
            own += 2*inner(r, list(mp.lu_solve(m, mp.matrix(r))))
            largest += 2*inner(r, r)*(levels[n-1]+tau)/(levels[0]+tau)**2
        # Each of the six products and the eigenvectors with a backward error of 8 n u.
        within('estimate of the convergence', x.convergence-own,
               64*max(plan.shape)*self.eps*largest+mpf(2)**one.NORMAL[self.p])

    # Solutions -------------------------------------------------------------------

    def usual(self, name, n):
        return {'D1': self.functions((0, 4), (0, 2)),
                'D2': self.functions((0, 4), (0, 2), (1, 1))}.get(name) or \
            self.given(self.orbitals(n, 3))

    def solve(self, start, *requests):
        """One run of the probe with several solutions; each with its orbitals and the numbers of
        part A for them."""
        commands = list(start)
        for request in requests:
            name = request[1]
            commands += [request, ['orbitals', name], ['again', name]]
        rows, found = self.good(commands)[len(start):], []
        for solved, c, again in zip(rows[::3], rows[1::3], rows[2::3]):
            x = Solved(solved)
            check(x.refused is None, f'refused: {x.refused}')
            found.append((x, self.orbitals_of(c), self.parts(again)))
        return found

    @staticmethod
    def parts(again):
        """The answers of part A in one of `again`: Fock action, errors, rounding."""
        return [p.split()[1:] for p in ' '.join(again).split(' | ')]

    def dense(self, name, sites='18'):
        """The solution of a small set against the dense program, with a large and with the
        smallest space."""
        start, arrays = self.few(name, SIXTY if sites == '60' else EIGHTEEN)
        n, occupied = arrays.plan.functions, 1 if name == 'D1' else 2
        model, positive = arrays.model(), arrays.positive()
        first = self.usual(name, n)
        asked, commands = [], []
        for vectors in (60, 3*occupied):
            commands.append(self.ask(first, vectors=vectors, name=f'v{vectors}'))
            asked.append(self.asked)
        found = self.solve(start, *commands)
        dense = Dense(model, occupied).solve(name)
        curvature = dense.curvature()[0]
        check(curvature > 0, f'{name}: no minimum of the dense program')
        print(f'  {name}, {n} functions, {arrays.plan.terms} terms: dense program {dense.steps} '
              f'updates, residual {mp.nstr(dense.norm, 3)}, E = {mp.nstr(dense.energy, 15)}, '
              f'lambda_1 = {mp.nstr(curvature, 6)}', flush=True)
        energies = []
        for (x, c, again), request in zip(found, asked):
            label = f'{name}, space of {request["vectors"]}'
            self.consistent(label, x, plan=arrays.plan, **request)
            self.storage(label, x, arrays, **request)
            self.solution(label, x, c, again, arrays, model, positive, **request)
            check(x.outcome == 'converged', f'{label}: {x.outcome} {x.reason}')
            print(f'  {label}: {x.outcome}, {len(x.history)} updates, {x.history[-1].vectors} '
                  f'vectors, {sum(r.restarted for r in x.history)} restarts, ||R|| = '
                  f'{mp.nstr(x.residual, 3)}, eta_c = {mp.nstr(x.convergence, 3)}, inside '
                  f'{mp.nstr(x.history[-1].inside, 3)}', flush=True)
            check(x.residual <= SAFE*curvature, f'{label}: residual too large for the estimates')
            spread = 4*(x.residual**2+dense.norm**2)/curvature
            levels = mp.fsum(map(abs, dense.levels[:occupied]))
            # The dense program has 50 digits.
            limit = spread+x.rounding[0]+2*occupied*x.defect*levels
            limit += n**2*mpf(10)**-49*positive.total(positive.parts(dense.c))
            within('energy against the dense program', x.total-dense.energy, limit)
            within('occupied space against the dense program', projectors(c, dense.c),
                   4*(x.residual+dense.norm)/curvature+8*n*self.eps+n**2*mpf(10)**-49)
            energies.append((x, limit))
        (x, a), (y, b) = energies
        within('energy, small and large space', x.total-y.total, a+b)
        restarted = [r.vectors for r in found[1][0].history if r.restarted]
        # Later the present and the previous orbitals are nearly the same.
        check(restarted and restarted[0] == 3*occupied and min(restarted) >= 2*occupied,
              f'{name}: vectors after a restart: {restarted}')

    def minima(self, name):
        """The dense program from 20 random densities, each of which must reach the goal."""
        start, arrays = self.few(name)
        n, occupied = arrays.plan.functions, 1 if name == 'D1' else 2
        model = arrays.model()
        (x, c, again), = self.solve(start, self.ask(self.usual(name, n)))
        check(x.outcome == 'converged', name)
        self.solution(name, x, c, again, arrays, model, arrays.positive(), **self.asked)
        lowest = Dense(model, occupied).solve(f'{name}, reference')
        curvature, found, norms = lowest.curvature()[0], [], [lowest.norm]
        limit = 4*x.residual**2/curvature+x.rounding[0]+2*occupied*x.defect*mp.fsum(
            map(abs, lowest.levels[:occupied]))
        for k in range(20):
            dense = Dense(model, occupied).solve(f'{name}, random start {k}, seed {SEED}',
                                                 orthonormal(self.orbitals(n, occupied)))
            found.append(dense.energy)
            norms.append(dense.norm)
            check(dense.energy >= x.total-limit, f'{name}: a lower minimum, '
                  f'{mp.nstr(dense.energy-x.total, 5)} hartree')
        print(f'  {name}: reference and {len(found)} random starts, largest residual 2^'
              f'{mp.nstr(mp.log(max(norms), 2), 5)}; energies above the solution from '
              f'{mp.nstr(min(found)-x.total, 3)} to {mp.nstr(max(found)-x.total, 3)} hartree')

    def start_functions(self, name):
        """GRH-EQ-008: with as many functions as orbitals the first update has nothing to choose,
        and its solution is the space of the functions."""
        start, arrays = self.few(name)
        pairs = [(0, 4)] if name == 'D1' else [(0, 4), (1, 1)]
        request = self.ask(self.functions(*pairs), threshold=mpf(2)**20, updates=1)
        (x, c, _), = self.solve(start, request)
        check(x.outcome == 'converged' and x.history[0].vectors == len(pairs), 'one update')
        own = []
        for nucleus, exponent in pairs:
            center = arrays.nuclei[nucleus][1]
            own.append([w*mp.exp(-exponent*mp.sqrt(mp.fsum(
                (arrays.sites[s][k]-center[s])**2 for s, k in enumerate(site))))
                for w, site in zip(arrays.weight, arrays.plan.place)])
        # The exponent is at most 64; its error and that of the exponential enter each element,
        # and the smaller part of the second function is at least 2^-10 of it.
        check(max(-mp.log(max(map(abs, y))/max(arrays.weight)) for y in own) < 64, 'exponents')
        within('space of the starting functions', projectors(c, orthonormal(own)),
               2**17*self.eps)

    # The part inside ----------------------------------------------------------------

    def inside(self, name):
        """One update from given vectors, so that the trial space is known: the part of the
        residual inside it, for thresholds at which the small problem stops early."""
        start, arrays = self.few(name)
        n, model, positive = arrays.plan.functions, arrays.model(), arrays.positive()
        occupied, action = 1 if name == 'D1' else 2, arrays.plan.action()
        nu = action+n+occupied**2+8, action+2*occupied+8
        first = self.orbitals(n, 8)
        space = orthonormal(first)
        # From the smallest threshold that is allowed; for larger ones the change of the energy
        # ends the small problem.
        least = 17*self.precision_of_scf()*(16 if self.p == 24 else 1)
        coarse = [rounded(least*2**k, self.p) for k in range(20)]
        requests = [self.ask(self.given(first), threshold=tau, updates=1, vectors=8, name=f't{k}')
                    for k, tau in enumerate(coarse)]
        seen, ratios = 0, []
        for tau, (x, c, (fock, _, rounding)) in zip(coarse, self.solve(start, *requests)):
            row, = x.history
            # The field that serves as the tolerance below is that of these orbitals, and right.
            check(x.rounding == [decode(rounding[1]), decode(rounding[3])], f'{name}: fields')
            self.residuals(name, model, positive, c, Fock(fock, n, occupied), rounding, nu)
            r = Dense(model, occupied).residual(c)
            own = mp.sqrt(mp.fsum(inner(y, v)**2 for y in space for v in r))
            field = x.rounding[1]
            within('part of the residual inside the space', row.inside-own, field)
            check(own <= mpf('0.18')*tau+field, f'{name}: {mp.nstr(own/tau, 4)} of the '
                  'threshold are left inside the space')
            seen += own > 10*field
            ratios.append(own/tau)
        check(seen >= 3 or self.p == 24, f'{name}: the part inside is not visible')
        print(f'  {name}: part inside the space, largest {mp.nstr(max(ratios), 4)} of the '
              f'threshold, visible in {seen} of {len(coarse)} cases')

    # No interaction -------------------------------------------------------------------

    def free(self):
        """D3: the lowest levels of h, and a start from which they are not found."""
        for occupied in (1, 2):
            start, arrays = self.few('D4') if occupied == 2 else self.declared(
                self.request('D1', EIGHTEEN))
            for x in arrays.sets:
                x.pair = [([[mpf(0)]*x.n for _ in range(x.n)], mpf(0)) for _ in x.pair]
            start, n = self.again(start, arrays), arrays.plan.functions
            (x, c, again), = self.solve(start, self.ask(self.given(self.orbitals(n, 2))))
            asked, model, positive = self.asked, arrays.model(), arrays.positive()
            self.consistent('D3', x, plan=arrays.plan, **asked)
            self.solution('D3', x, c, again, arrays, model, positive, **asked)
            check(x.outcome == 'converged', f'D3: {x.outcome}')
            levels = sorted(mp.eigsy(mp.matrix(model.h), eigvals_only=True))
            gap = levels[occupied]-levels[occupied-1]
            within('energy without interaction', x.total-arrays.repulsion-2*mp.fsum(
                levels[:occupied]), 4*x.residual**2/gap+x.rounding[0]+2*occupied*x.defect *
                mp.fsum(map(abs, levels[:occupied])))
            check(x.parts[3] == x.parts[4] == 0, 'interaction of D3')
        start, arrays = self.declared(self.request('atom', EIGHTEEN), False)
        for x in arrays.sets:
            for some in (x.gaussian, x.pair):
                some[:] = [([[mpf(0)]*x.n for _ in range(x.n)], mpf(0)) for _ in some]
        n = arrays.plan.functions
        check(arrays.plan.shape == [2, 3, 3] and arrays.plan.sets == [0, 1, 1], 'two sets')
        for x, d in zip(arrays.sets, ([0, 1], [0, 2, 4]), strict=True):
            x.kinetic = [([[mpf(d[i]) if i == j else mpf(0) for j in range(x.n)]
                           for i in range(x.n)], mpf(0))]
        second = [mpf(i == 1) for i in range(n)]
        (x, c, _), = self.solve(self.again(start, arrays), self.ask(self.given([second])))
        check((x.outcome, x.total, x.residual, len(x.history)) == ('converged', 2, 0, 1) and
              list(map(abs, c[0])) == second, 'the second level of h is a solution')
        print('  D3: the lowest levels of h; from the second function alone `converged` with '
              'E = 2 in place of 0 hartree')

    # Outcomes -------------------------------------------------------------------------

    # Seeds of `searched`, found by a search in binary64 as cases that all types share.
    RISES = 54, 117, 339, 2097
    # Whether an update is accepted before the one that fails. How many are is up to the rounding of
    # the back end.
    FAILURES = (1, False), (45, True)

    def outcomes(self):
        """Each outcome and each reason, with declared arrays."""
        # The energy rises: extrapolation in the small problem ends at a higher point.
        for seed in self.RISES:
            t, v, first = self.searched(seed)
            start, arrays = self.row(t, v)
            (x, c, again), = self.solve(start, self.ask(self.given(first)))
            self.judged(f'seed {seed}', x, c, again, arrays, 'stalled', 'energy_rise')
            self.before_failure(f'seed {seed}', start, arrays, first, x, c)
            self.every_update(f'seed {seed}', t, v, first, x, arrays)
        # The small problem has no solution in 200 iterations, in the first update and later.
        for seed, later in self.FAILURES:
            t, v, first = self.searched(seed)
            start, arrays = self.row(t, v)
            (x, c, again), = self.solve(start, self.ask(self.given(first)))
            self.judged(f'seed {seed}', x, c, again, arrays, 'stalled', 'small_problem')
            check(x.present == later, f'seed {seed}: {len(x.history)} updates')
            if later:
                self.before_failure(f'seed {seed}', start, arrays, first, x, c)
        # No direction: the part of the preconditioned residual outside the space is below the
        # rounding of the part inside, because it has a very large kinetic energy.
        mp.prec = max(mp.prec, 4*self.p)
        # They are coupled by the attraction only, so that the eigenvectors of T stay exact.
        t = [[mpf(5)/4, rounded(mpf(3)/7, self.p), 0], [rounded(mpf(3)/7, self.p), mpf(2), 0],
             [0, 0, mpf(2)**(2*self.p)]]
        start, arrays = self.row(t, ((3, 1, 0), (1, 2, 1), (0, 1, 1)),
                                 ((0, 0, 1), (0, 0, 2), (1, 2, 0)))
        first = [[mpf(1), mpf(1)/3, mpf(0)], [mpf(1)/5, mpf(1), mpf(0)]]
        (x, c, again), = self.solve(start, self.ask(self.given(
            [[rounded(v, self.p) for v in y] for y in first])))
        self.judged('large kinetic energy', x, c, again, arrays, 'stalled', 'no_direction')

    def before_failure(self, label, start, arrays, first, x, c):
        """One update less ends before the failure, with the same solution."""
        (y, d, _), = self.solve(start, self.ask(self.given(first), updates=len(x.history)-1))
        self.consistent(label, y, plan=arrays.plan, **self.asked)
        check(y.outcome == 'limit_reached' and (y.total, y.residual) == (x.total, x.residual) and
              c == d, f'{label}: last accepted solution')

    def every_update(self, label, t, v, first, x, arrays):
        """The energy and its noise in each row, the refused one included, from the parts. These
        are returned for the last accepted update only. So the same matrices are solved beside a
        nuclear repulsion whose rounding is above every rise: it does not enter the orbitals, and
        each update can be the last one and is accepted."""
        start, near = self.row(t, v, near=True)
        found = self.solve(start, *(self.ask(self.given(first), updates=k+1, rounding=0,
                                             name=f'u{k}') for k in range(len(x.history))))
        roundings = arrays.plan.action()+arrays.plan.functions+x.occupied**2+8
        for k, (y, _, _) in enumerate(found):
            self.consistent(f'{label}, update {k+1}', y, plan=near.plan,
                            **{**self.asked, 'updates': k+1})
            last, row = y.history[-1], x.history[k]
            check(len(y.history) == k+1 and last.accepted and
                  (last.vectors, last.occupied, last.empty, last.residual, last.inside) ==
                  (row.vectors, row.occupied, row.empty, row.residual, row.inside),
                  f'{label}, update {k+1}: another update beside the repulsion')
            parts = [mpf(0), *y.parts[1:]]
            check(self.computed(parts) == row.energy, f'{label}, update {k+1}: energy')
            noise = self.noise(parts, roundings)
            check(abs(row.noise-noise) <= 16*self.eps*noise, f'{label}, update {k+1}: noise')

    def rises(self):
        """The allowance for a rise of the energy, its parts and its rule on made-up numbers; and
        solutions whose energy rises by one unit in the last place, by rounding alone."""
        mp.prec = max(mp.prec, 4*self.p)
        commands, wanted = [], []

        def case(now, before, allowance, above):
            commands.append(['rose', *map(encode, (now, before, allowance))])
            wanted.append(int(above))
        for e in (-3, 0, 11):  # energies next to a power of two, of both signs
            unit = mpf(2)**(e+1-self.p)
            for before in (mpf(2)**e+3*unit, -mpf(2)**e-3*unit):
                for k in (1, 2, 5):
                    exact = k*unit
                    for step, allowance in ((k, exact), (k, exact*(1-self.eps)), (k+1, exact),
                                            (k-1, exact), (-k, mpf(0)), (0, mpf(0)), (1, mpf(0))):
                        case(before+step*unit, before, rounded(allowance, self.p),
                             step*unit > allowance)
        # The allowance without noise beside a number so small that the difference is rounded to
        # it, for both signs of either; and beside one that is not so small.
        a = self.allowance()
        for t, above in ((mpf(0), 0), (a*self.eps/2, 0), (-a*self.eps/2, 0), (4*a*self.eps, 1),
                         (-4*a*self.eps, 0)):
            for now, before in ((a, -t), (t, -a)):
                case(now, before, a, above)
                check((rounded(now-before, self.p) > a) == above, 'rounding of the checker')
            case(-a, t, a, 0)
        # Energies with parts, from a hundredth of a hartree to 2^20 hartree, and the largest
        # count of all; then the last energy that is accepted and the first one that is not.
        parts = [[rounded(mpf(v), self.p) for v in x] for x in (
            ('0', '-7.3', '5.1', '3.2', '-1.7'),      # of an atom
            ('1.1', '-12.4', '7.9', '5.2', '-1.8'),   # with two nuclei
            ('900', '40', '30', '20', '-10'),         # positive, mostly of the nuclei
            ('5', '-10', '95', '12', '-6.5'),         # one half in all, parts that cancel
            ('0', '3', '0', '0', '0'), ('0', '0', '0', '0', '-3'))]
        cases = [([v*mpf(2)**step for v in x], count) for x in parts for step in (-9, 0, 17)
                 for count in (30, 7001, 2**31-1)]
        rows = self.good([['noise', n, *map(encode, x)] for x, n in cases])
        noises = [decode(row[0]) for row in rows]
        for (x, n), noise in zip(cases, noises):
            own = self.noise(x, n)
            check(abs(noise-own) <= 16*self.eps*own, f'noise of {[mp.nstr(v, 5) for v in x]}')
        check(all(noises[k+3*j] == mpf(2)**(26 if j == 2 else 9)*noises[k]
                  for i in range(len(parts)) for k in range(9*i, 9*i+3) for j in (1, 2)),
              'noise of scaled energies')
        pairs = [*zip(noises, noises[1:]), *zip(noises, noises)]  # different ones, and equal ones
        limits = [decode(row[0]) for row in self.good(
            [['allowance', *map(encode, pair)] for pair in pairs])]
        for pair, limit in zip(pairs, limits):
            own = self.allowance(*pair)
            check(abs(limit-own) <= 4*self.eps*own, 'allowance with noise')
        for (x, _), limit in zip(cases, limits[-len(cases):]):
            for sign in (1, -1):
                before = sign*rounded(mp.fsum(x), self.p)
                unit = mpf(2)**(mp.floor(mp.log(max(abs(before), limit), 2))+2-self.p)
                before = unit*mp.nint(before/unit)  # so that all differences are exact
                last = mp.floor(limit/unit)
                check(last >= 1, 'allowance below one unit')
                for steps in (last-1, last, last+1, last+2, -last-1):
                    case(before+steps*unit, before, limit, steps > last)
        # The whole test, from the parts of two energies. The sum of the kinetic energy and the
        # attraction moves by the allowance less or more an eighth, or down.
        for x, n in cases:
            for share in (mpf(7)/8, mpf(9)/8, mpf(-9)/8):
                moved = [*x]
                moved[1] = rounded(x[1]+share*self.allowance(*[self.noise(x, n)]*2), self.p)
                now, before = (self.computed(v) for v in (moved, x))
                allowance = self.allowance(self.noise(moved, n), self.noise(x, n))
                check(abs(now-before-share*allowance) < allowance/16, 'numbers of the checker')
                commands.append(['risen', n, *map(encode, (*moved, *x))])
                wanted.append(int(share > 1))
        # Two energies that are equal but for the change, with noises that are not: one has a large
        # kinetic energy and the opposite attraction. The larger noise is 64 times the first part
        # of the allowance, the smaller one a quarter of it or almost nothing. A rule that takes
        # either noise twice gives another answer in one of the orders; the pairs with a quarter also
        # expose one that takes the larger noise alone.
        for x in parts[:2]:
            for n in (30, 7001):
                height = 64*self.allowance()/(2*mp.sqrt(n)*self.eps)
                loud = [*x]
                loud[2] = rounded(height, self.p)
                for quiet in ([*x], [*x[:2], rounded(height/4, self.p), *x[3:]]):
                    for now, before in ((loud, quiet), (quiet, loud)):
                        noises = self.noise(now, n), self.noise(before, n)
                        allowance = self.allowance(*noises)
                        others = [self.allowance(a, a) for a in noises]
                        check(min(others) < allowance*7/8 and allowance*9/8 < max(others),
                              'pair that tells the rules apart')
                        for share in (mpf(7)/8, mpf(9)/8, mpf(-9)/8):
                            moved = [*now]
                            moved[1] = rounded(x[1]+share*allowance, self.p)
                            change = self.computed(moved)-self.computed(before)
                            check(abs(change-share*allowance) < allowance/64 and
                                  abs(self.noise(moved, n)-noises[0]) < allowance/64,
                                  'numbers of the checker')
                            commands.append(['risen', n, *map(encode, (*moved, *before))])
                            wanted.append(int(share > 1))
        # At the end of the range the attraction, twice a part, and the difference of the energies
        # are above it. The noise is finite, and the sign of the difference decides.
        most, zero = mpf(2)**(one.TOP[self.p]-1), mpf(0)
        for x in ([zero, -most, most, zero, zero], [zero, most, -most, zero, zero]):
            noise, own = decode(self.good([['noise', 64, *map(encode, x)]])[0][0]), \
                self.noise(x, 64)
            check(abs(noise-own) <= 16*self.eps*own, 'noise at the end of the range')
        for sign in (1, -1):
            commands.append(['risen', 64, *map(encode, (zero, sign*most, zero, zero, zero,
                                                        zero, -sign*most, zero, zero, zero))])
            wanted.append(int(sign > 0))
        rows = self.good(commands)
        check([row[0] for row in rows] == list(map(str, wanted)), 'rule for the energy')
        check(0 < sum(wanted) < len(wanted), 'both answers')
        print(f'  rule for the energy: {len(rows)} cases, {sum(wanted)} above the allowance')
        size = {24: 11, 53: 17, 113: 29, 256: 59}[self.p]
        unit, gap = mpf(2)**(size+1-self.p), mpf(2)**(size-7)
        level, risen = (mpf(2)**size+unit)/2, 0
        check(self.allowance() < unit, 'one unit is not above the first part of the allowance')
        for k in range(16):
            t = gap*mpf(2)**-(self.p//2)*(64+3*k)/64
            start, arrays = self.row([[level, t, 0], [t, level+gap, 0], [0, 0, level+gap]],
                                     [[0]*3]*3)
            (x, c, _), = self.solve(start, self.ask(self.given(
                [[mpf(1), mpf(0), mpf(0)]]), vectors=3, updates=2, threshold=t/2))
            self.consistent(f'rise {k}', x, plan=arrays.plan, **self.asked)
            check(x.outcome == 'converged', f'rise {k}: {x.outcome} {x.reason}')
            energies = [r.energy for r in x.history]
            check(len(energies) == 2 and energies[0] == 2*level and x.history[0].residual == t,
                  f'rise {k}: {len(energies)} updates, first energy or residual')
            risen += energies[-1] > energies[0]
            # The orbital has the lowest level of the coupled pair, above it by at most the square
            # of its residual over the distance to the next one, which is above half the gap.
            # Twice that for two electrons. All from the returned orbital, without rounding; the
            # energy that the solver gives for it differs by rounding only.
            model, positive = arrays.model(), arrays.positive()
            square, own = inner(c[0], c[0]), model.total(model.parts(c))
            images = model.fock(c, c[0])
            rest = mp.fsum((v-own/(2*square)*y)**2 for v, y in zip(images, c[0]))/square
            nu = arrays.plan.action()+len(c[0])+9
            within('energy next to one unit', x.total-own,
                   self.bound(nu)*positive.total(positive.parts(c)))
            # The first orbital has the residual t. The threshold is t/2, and the rounding of a
            # residual is far below the 0.2 t that are left here.
            check(rest <= t*t/2, f'rise {k}: residual of the returned orbital')
            above = own/square-2*(level+gap/2-mp.sqrt(gap*gap/4+t*t))
            check(-self.eps**2*level <= above <= 4*rest/gap+self.eps**2*level,
                  f'rise {k}: {mp.nstr(above, 3)} above the lowest level')
        # How many rise is up to the rounding of the back end.
        print(f'  energies near {mp.nstr(2*level, 6)} hartree: {risen} of 16 rise by rounding, '
              f'one unit is {mp.nstr(unit/self.allowance(), 4)} of the first part of the '
              'allowance; none stalled')

    def overflow(self):
        """A residual below the threshold, but an estimate of the convergence above the range: in
        twice one product, or only in the sum over two orbitals."""
        most, zero = one.TOP[self.p], [[0]*4]*4
        height = mpf(2)**(most//2)
        start, arrays = self.row(zero, zero, [[0, height, 0, 0], [height, 0, 0, 0],
                                              [0, 0, 0, height], [0, 0, height, 0]])
        size = abs(arrays.model().h[0][1])
        first = [[mpf(i == k) for i in range(4)] for k in (0, 2)]
        for occupied, share, text in ((1, mpf(3)/4, 'twice a product'), (2, mpf(3)/8, 'the sum'),
                                      (1, mpf(3)/8, None), (2, mpf(3)/16, None)):
            # 2 r.g is 2 size^2 / shift for each orbital.
            shift = rounded(size*size/(share*mpf(2)**most), self.p)
            each = 2*size*size/shift
            check((each >= mpf(2)**most) == (text == 'twice a product') and
                  (occupied*each >= mpf(2)**most) == (text is not None), 'sizes')
            commands = [*start, *([['molecule', -2, 1, 'same']] if occupied == 2 else []),
                        self.ask(self.given(first[:occupied]), shift=shift, threshold=4*size,
                                 rounding=0)]
            if text:
                row = ' '.join(self.good(commands)[-1][2:])
                check(row == 'numerical_failure Update 1: Estimate of the convergence is not '
                      'finite', f'{text} above the range: {row[:100]}')
            else:
                x = Solved(self.good(commands)[-1])
                check(x.outcome == 'converged', f'below the range: {x.outcome}')
                within('estimate of the convergence near the end of the range',
                       x.convergence-occupied*each, 32*self.eps*occupied*each)
        print('  estimate of the convergence above the range: refused in update 1; below: given')

    def withheld(self):
        """Solutions without an estimate of the rounding, and the work that was done for it."""
        # Two nuclei at the limit of the distance: a test of ranges only.
        low = one.NORMAL[self.p]
        request = Request(self.p, [(1, (0, 0, 0)), (1, (1, mpf(self.p % 2), 0))],
                          sites=determinant.FEW, sums=FEW_TERMS,
                          more=(1, 0) if self.p <= 53 else (2, 0))
        request.shift = (low+self.p)//2
        runs = [('near nuclei', *self.declared(request, False), False)]
        # One function with an energy at the end of the range: everything is evaluated.
        start, arrays = self.declared(self.request('atom', ((0, 0),)*3), False)
        for x in arrays.sets:
            for some in (x.kinetic, x.gaussian, x.pair):
                some[:] = [([[mpf(0)]], e) for _, e in some]
        arrays.axes[0].kinetic = [([[mpf(2)**(low+8)]], mpf(0))]
        runs.append(('end of the range', self.again(start, arrays), arrays, True))
        for label, start, arrays, estimable in runs:
            n = arrays.plan.functions
            row = self.good([*start, self.ask(self.given([[mpf(1)]+[mpf(0)]*(n-1)]), updates=1,
                                              threshold=mpf(2)**20)])[-1]
            x = Solved(row)
            check(x.outcome == 'converged' and x.rounding == [None, None], f'{label}: {row[3:5]}')
            self.consistent(label, x, plan=arrays.plan, estimable=estimable, **self.asked)
            print(f'  {label}: rounding withheld after {x.rounding_actions} applications')

    @staticmethod
    def coupled(m, seed):
        """Random matrices h and v of a small problem with a strong interaction, whose solution
        needs many iterations."""
        source = random.Random(seed)
        h, v = ([[mpf(0)]*m for _ in range(m)] for _ in range(2))
        for i in range(m):
            for j in range(i):
                h[i][j] = h[j][i] = mpf(source.randrange(-64, 65))/256
                v[i][j] = v[j][i] = mpf(source.randrange(65))/16
            h[i][i], v[i][i] = 2+mpf(i)/8, mpf(4)
        return h, v

    # Order, orbitals and seed, found by a search in binary128, where few problems need so many
    # iterations below the gate of `scf` that its history is full.
    FULL = 14, 4, 255

    def full_history(self):
        """What `scf` holds with the longest history, measured without the solver, against the part
        of `closed_shell_sizes` that stands for it."""
        m, occupied, seed = self.FULL
        h, v = self.coupled(m, seed)
        threshold = rounded(self.precision_of_scf()*mpf('1.01'), self.p)
        row, = self.good([['small', occupied, encode(threshold), *self.matrix_words(h),
                           *self.matrix_words(v)]])
        t = Tokens(row)
        steps, longest, dropped, peak, limit = (t.int() for _ in range(5))
        t.end()
        pairs, matrices = PAIRS[self.p], self.small_matrices(m)
        check(longest == pairs and dropped > 0, f'history of {longest} pairs, not {pairs}')
        self.iterations('small problem', limit-matrices)
        # Three matrices for each pair are in use at once, seen without their significands.
        numbers = 3*pairs*m*m
        check(peak > numbers*OBJECT[self.p], f'{peak} bytes counted for {numbers} numbers')
        # The former value, 48 matrices for eight pairs in every type, is too small for those of 30
        # pairs alone.
        former = 48*m*m*BYTES[self.p]+limit-matrices
        check((numbers*BYTES[self.p] > former) == (pairs > 8), f'formerly {former} bytes')
        # As if all bytes were those of numbers. With MPFR this adds significands to all else too
        # and does not see temporary ones: an estimate there and no measurement.
        full = mpf(peak)*BYTES[self.p]/OBJECT[self.p]
        kind = 'counted' if full == peak else 'estimated with significands'
        use = f'{peak} bytes counted' + (f', {int(full)} {kind}' if full != peak else '')
        check(full <= limit, f'{use}, limit {limit}')
        print(f'  small problem alone, order {m}: {steps} iterations, {longest} pairs, {use}, '
              f'limit {limit}')
        one.WORST[f'use of memory by `scf` alone ({kind}) / its limit'] = full/limit

    def workspace(self):
        """What the sizes assume of the eigensolver, for every order up to 256: those of the
        extrapolation, of the axes and of all trial spaces here and in the four systems. The
        integrals of a trial space of 256 vectors would need 2^33 numbers."""
        most = 256
        row, = self.good([['workspace', most]])
        asked = [int(word) for word in row]
        check(len(asked) == most, f'{len(asked)} orders')
        for n, numbers in enumerate(asked, 1):
            check(3*n-1 <= numbers <= (ROW-VECTORS)*n,
                  f'workspace of the order {n}: {numbers} numbers, more than {ROW-VECTORS} for '
                  'each row or less than the eigensolver needs')
        print(f'  workspace of the eigensolver: orders 1 to {most}, at most '
              f'{mp.nstr(max(mpf(v)/n for n, v in enumerate(asked, 1)), 5)} numbers for each row')

    def memory(self):
        """Shapes in which different arrays decide: the measured use at the exact limit, which one
        byte less refuses."""
        self.full_history()
        most, many = 0, 50 if self.p == 24 else 100  # `system` refuses more than 58 in binary32
        share = None  # of `records` for one nucleus, without the rounding
        for shape, nuclei, terms, occupied in (
                ((1, 1, 1), 1, 95, 1), ((2, 2, 2), 1, 95, 1), ((3, 3, 3), 1, 95, 1),
                ((1, 1, 1), many, 3, 1), ((2, 2, 2), many, 3, 1),
                ((201, 1, 1), 1, 3, 1), ((201, 1, 1), 1, 3, 2), ((201, 1, 1), 1, 3, 3),
                ((65, 1, 1), 1, 95, 1), ((1, 40, 41), 1, 3, 3),
                ((8, 8, 8), 1, 3, 1), ((8, 8, 8), 1, 3, 2), ((8, 8, 8), 1, 3, 3),
                ((6, 6, 6), 1, 95, 3)):
            # The nuclei of the second kind are neither on a line nor in groups.
            places = [(2, (0, 0, 0))] if nuclei == 1 else [
                (1, [mpf(v)/64 for v in (k, k*k % 7, k*k*k % 11)]) for k in range(nuclei)]
            request = Request(self.p, places, more=(0, 0), sites=[(-(n//2), n-1-n//2)
                                                                  for n in shape])
            if max(shape) > 3:
                request.strength, request.spacing = mpf(1)/32, mpf(1)
            request.terms = [encode(mpf(k+1)/8) for k in range(terms)], ['1p0']*terms
            start, arrays = self.zero(request)
            check(arrays.plan.shape == list(shape), 'shape')
            name = f'{"x".join(map(str, shape))}, {nuclei} nuclei, {terms} terms, n_o {occupied}'
            n = math.prod(shape)
            start.append(['molecule', nuclei-2 if nuclei > 1 else 2-2*occupied, 1, 'same'])
            first = self.given([[mpf(i == k) for i in range(n)] for k in range(occupied)])
            for rounding in (0, 1):
                x = self.exact_limit(f'{name}, rounding {rounding}', start, first, 'converged',
                                     vectors=3*occupied, updates=1, threshold=mpf(2)**60,
                                     rounding=rounding)
                self.lists(name, x, shape, **self.asked)
                if rounding == 0:
                    share = share or x.sizes[5]
                    check(x.sizes[5] == nuclei*share >= 3*nuclei*BYTES[self.p],
                          f'{name}: bytes of the nuclei')
                else:
                    check(x.sizes[5] >= nuclei*share+self.least_copy(arrays),
                          f'{name}: bytes of the records')
                most = max(most, mpf(x.peak)/x.sizes[-1])
        # Three sites, but 200 iterations of the small problem in the list of `scf`.
        t, v, first = self.searched(2)
        x = self.exact_limit('200 iterations', self.row(t, v)[0], self.given(first), 'stalled',
                             vectors=3, rounding=0)
        check(x.reason == 'small_problem' and x.history[0].vectors <= 3, '200 iterations')
        most = max(most, mpf(x.peak)/x.sizes[-1])
        if self.p > 53:  # the same problem, now inside the solver
            m, occupied, seed = self.FULL
            start, _ = self.row(*self.coupled(m, seed))
            x = self.exact_limit('long history', [*start, ['molecule', 2-2*occupied, 1, 'same']],
                                 self.given([[mpf(i == k) for i in range(m)] for k in range(m)]),
                                 'converged', vectors=m, updates=1, rounding=0)
            self.lists('long history', x, (m, 1, 1), **self.asked)
            most = max(most, mpf(x.peak)/x.sizes[-1])
        if self.p == 256:  # a small basis whose history needs more than all else
            levels = [mpf(0)]+[mpf(4)**-k for k in range(9)]
            start, _ = self.row([[levels[i]*(i == k) for k in range(10)] for i in range(10)],
                                [[0]*10]*10)
            x = self.exact_limit('1900 updates', start, self.given([[mpf(1)]*10]),
                                 'limit_reached', vectors=3, updates=1900, rounding=0,
                                 shift=mpf(2)**30, threshold=mpf(2)**-165)
            self.lists('1900 updates', x, (10, 1, 1), **self.asked)
            found = sum(v is not None for r in x.history for v in r.numbers)
            check(found == 6*1900-1, f'{found} numbers in the history')
            least = found*BYTES[256]+8*1900
            check(least <= x.sizes[-1], f'history with {least} bytes of {x.sizes[-1]}')
        one.WORST['use of memory / its limit'] = most

    def least_copy(self, arrays):
        """Bytes of each number once that a copy of the factors has beside its matrices: of a
        record of an integral ten numbers, of a pair factor 18, of a site three, and the
        amplitudes of the line, which are the last numbers of its data."""
        words = iter(self.words)
        for _ in range(12):
            next(words)
        for more in (4, 0, 2):  # after the bounds, and after both rows of the overlaps
            for _ in range(int(next(words))+more):
                next(words)
        amplitudes = 1-2*int(next(words))
        check(len(list(words)) == amplitudes, 'data of the line')
        numbers = amplitudes+sum(10*(len(x.gaussian)+3)+18*len(x.pair) for x in arrays.sets)
        return numbers*BYTES[max(self.p, 53)]+3*BYTES[self.p]*sum(x.n for x in arrays.sets)

    def exact_limit(self, label, start, first, outcome, **options):
        """A solution whose limit in bytes is the number that `closed_shell_sizes` gives."""
        def ask(limit):
            return self.ask(first, limit=limit, **options)
        total = Solved(self.good([*start, ask(PLENTY)])[-1]).sizes[-1]
        rows = self.good([*start, ask(total), ask(total-1)])[-2:]
        x = Solved(rows[0])
        check(x.outcome == outcome, f'{label}: {x.outcome}')
        check(0 < x.peak <= total, f'{label}: {x.peak} bytes used of {total}')
        check(Solved(rows[1]).refused == f'unsupported The solution needs {total} bytes, above '
              'the limit of the caller', f'{label}: one byte less')
        print(f'  {label}: {x.peak} of {total} bytes, records {x.sizes[5]}')
        return x

    def zero(self, request):
        """Declared arrays that are zero, without random numbers on the way."""
        self.psd = lambda n: [[mpf(0)]*n]*n
        try:
            return self.declared(request, False)
        finally:
            del self.psd

    # States that must be rejected ---------------------------------------------------

    @staticmethod
    def empty_root(arrays, c):
        """The lowest root of h orthogonal to one orbital c, less the level of c: GRH-EQ-103
        without an interaction, where c need not be the lowest one."""
        n, h = range(len(c)), arrays.model().h
        level, far = inner(c, image(h, c)), mpf(2)**20
        moved = mp.matrix([[h[i][j]+(far-level)*c[i]*c[j] for j in n] for i in n])
        return mp.eigsy(moved, eigvals_only=True)[0]-level

    def saddles(self):
        """Without an interaction, solutions with a small residual that are no minimum: the
        negative curvature is on a site where the orbital vanishes, in one of the seven other
        sectors of the reflections, or in the same sector but out of reach of smooth starts. All
        three starts must find it. And odd and mixed orbitals, whose spaces are equal to their
        mirror images or not, must not pass as even."""
        root = mp.sqrt(mpf(1)/2)
        cases = []
        for sign, odd in ((1, 0), (-1, 1)):
            start, arrays = self.row([[2, 0, -sign], [0, 0, 0], [-sign, 0, 2]], [[0]*3]*3)
            cases.append((f'middle site, orbital {"odd" if odd else "even"} in x', start, arrays,
                          [root, mpf(0), sign*root], mpf(-1), (odd, 0)))
        start, arrays = self.row([[1, 0, 0], [0, 0, 0], [0, 0, 1]], [[0]*3]*3)
        cases.append(('orbital even and odd', start, arrays, [mpf(1), mpf(0), mpf(0)], mpf(-1),
                      (root, 0)))
        start, arrays = self.row([[4, 0, 0, 0, 0], [0, 2, 0, 1, 0], [0, 0, 3, 0, 0],
                                  [0, 1, 0, 2, 0], [0, 0, 0, 0, 4]], [[0]*5]*5)
        cases.append(('odd pair of sites without the orbital', start, arrays,
                      [mpf(i == 2) for i in range(5)], mpf(-2), (0, 0)))
        request = self.request('atom', ((0, 1), (-1, 0), (1, 2)))  # three different axes
        start, arrays = self.bare(request.sites)
        for k, x in enumerate(arrays.axes):
            size = mpf(k+1)
            x.kinetic = [([[4*size, -size], [-size, 4*size]], mpf(0))]
        cases.append(('orbital odd in y', self.again(start, arrays), arrays,
                      [mp.sqrt(mpf(1)/8)*(1-2*(i//2 % 2)) for i in range(8)], mpf(-4), (0, 1)))
        # Even in all axes. In seven sites around the orbital the lower state is orthogonal to
        # every product of the envelope and a cubic polynomial, since 5-8+3 = 5-4*8+9*3 = 0.
        c, w = [mpf(i == 3) for i in range(7)], [mpf(0)]*7
        for i, v in enumerate((5, -8, 3), 1):
            w[3+i] = w[3-i] = v*mp.exp(mpf(i*i)/50)
        size = inner(w, w)
        start, arrays = self.row([[rounded(3*(i == k)-2*c[i]*c[k]-mpf(5)/2*w[i]*w[k]/size, self.p)
                                   for k in range(7)] for i in range(7)], [[0]*7]*7)
        low = self.empty_root(arrays, c)
        check(abs(low+mpf(1)/2) < 2**6*self.eps, 'own root')
        cases.append(('even state that polynomials miss', start, arrays, c, low, (0, 0)))
        for sector in range(1, 8):
            start, arrays = self.bare(request.sites)
            check(arrays.plan.shape == [2, 2, 2] and len(arrays.sets) == 3, 'three sets')
            want, flips = mpf(0), [sector >> k & 1 for k in range(3)]
            for k, (x, flip) in enumerate(zip(arrays.axes, flips)):
                size = mpf(k+1)
                x.kinetic = [([[4*size, size if flip else -size],
                               [size if flip else -size, 4*size]], mpf(0))]
                want -= 2*size*flip
            cases.append((f'sector {flips}', self.again(start, arrays), arrays,
                          [mp.sqrt(mpf(1)/8)]*8, want, (0, 0)))
        for label, start, arrays, c, want, odd in cases:
            check(abs(self.empty_root(arrays, c)-want) < mpf(2)**-100, f'{label}: own root')
            ask = self.ask(self.given([[rounded(v, self.p) for v in c]]))
            rows = self.good([*start, ask, ['odd', 'x'], self.curvature(label, 'x', 1)])[-3:]
            x, parts, found = Solved(rows[0]), list(map(decode, rows[1])), self.curvatures(rows[2])
            check(x.outcome == 'converged' and len(x.history) == 1, f'{label}: {x.outcome}')
            for value, own in zip(parts, odd):
                check(abs(value-own) <= 64*self.eps, f'{label}: odd part {mp.nstr(value, 5)}')
            for value, residual, _ in found:
                check(residual <= mpf('1e-3'), f'{label}: residual {mp.nstr(residual, 3)}')
                # A Ritz value is above the root by at most residual^2 / gap; gaps are one or more.
                check(abs(value-want) <= mpf('1e-6')+2**10*self.eps,
                      f'{label}: curvature {mp.nstr(value, 6)} in place of {mp.nstr(want, 6)}')
            check(lowest(found) < 0, f'{label}: curvature {found}')
            record = Record('converged', x.total, x.residual, *[mpf(0)]*3)
            for good, stage in ((False, 'curvature'), (True, 'symmetry')):
                # With the found curvature, and with a made-up positive one, so that only the
                # parity can fail.
                tools = Made({'S1': mpf(1) if good else lowest(found)}, escape=record,
                             odds={'S1': max(parts)})
                try:
                    end = choose({'S1': record, 'S2': record}, tools)
                except Unresolved as e:
                    end = str(e)
                check(end == stage if not good or any(odd) else end == ('S1', 1),
                      f'{label}: {end}')
        print(f'  saddles: {len(cases)} states, each found by three starts; '
              f'{sum(any(case[-1]) for case in cases)} not even')

    def tilted(self):
        """Orthonormality that cannot be reached: two vectors with one large element, whose plain
        sum of products loses nearly half a unit of the last place in each of many steps, always
        with the same sign. The back end of the wide types sums so."""
        request = self.request('atom', ((-15, 16), (-16, 15), (-15, 16)))
        request.strength = rounded(mpf(1)/10, self.p)
        start, arrays = self.declared(request, False)
        for x in arrays.sets:
            for some in (x.kinetic, x.gaussian, x.pair):
                some[:] = [([[mpf(0)]*x.n for _ in range(x.n)], mpf(0)) for _ in some]
        start, n = self.again(start, arrays), arrays.plan.functions
        check(n == 2**15 and self.p > 53, 'types and size')
        unit = mpf(2)**-(self.p+1)
        product = (mp.floor(1/mpf(2*(n-1))/unit)+mpf(49)/100)*unit
        small, large = rounded(mp.sqrt(product), self.p), rounded(mp.sqrt(mpf(1)/2), self.p)
        (x, _, _), = self.solve(start, self.ask(self.given(
            [[large]+[small]*(n-1), [-large]+[small]*(n-1)])))
        self.consistent('tilted vectors', x, plan=arrays.plan, **self.asked)
        check((x.outcome, x.reason, x.present, len(x.history)) ==
              ('stalled', 'orthonormality', False, 1), f'tilted vectors: {x.outcome} {x.reason}')
        print('  tilted vectors: stalled, orthonormality in update 1, no solution')

    def judged(self, label, x, c, again, arrays, outcome, reason):
        """An outcome with its solution, whose numbers are formed again."""
        request = self.asked
        self.consistent(label, x, plan=arrays.plan, **request)
        check((x.outcome, x.reason) == (outcome, reason), f'{label}: {x.outcome} {x.reason}')
        if x.present:
            self.solution(label, x, c, again, arrays, arrays.model(), arrays.positive(),
                          **request)
        print(f'  {label}: {outcome}, {reason} in update {len(x.history)}, energies ' +
              ', '.join('-' if r.energy is None else mp.nstr(r.energy, 8) for r in x.history),
              flush=True)

    # Starts and refusals ----------------------------------------------------------------

    def starts(self):
        """Which starting vectors are kept, seen in the size of the first space."""
        start, arrays = self.few('D4')
        n = arrays.plan.functions
        x, y, z = self.orbitals(n, 3)
        near, far = (mpf(2)**mp.floor(-mpf(self.p)/2+k) for k in (-3, 4))
        zero = [mpf(0)]*n

        def mixed(size):
            return [rounded(a+size*b, self.p) for a, b in zip(x, z)]
        cases = {'three': ([x, y, z], 3), 'twice the same': ([x, y, x], 2),
                 'zero': ([zero, x, y], 2), 'nearly the same': ([x, mixed(near), y], 2),
                 'nearly the same, kept': ([x, mixed(far), y], 3),
                 'tiny': ([[v*mpf(2)**-60 for v in x], y], 2)}
        found = self.solve(start, *(self.ask(self.given(c), updates=1, name=f's{k}')
                                    for k, (c, _) in enumerate(cases.values())))
        for (label, (_, want)), (solved, c, again) in zip(cases.items(), found):
            self.consistent(label, solved, plan=arrays.plan, **self.asked)
            check(solved.history[0].vectors == want,
                  f'{label}: {solved.history[0].vectors} vectors')
        plain = Solved(self.good([*start, self.ask(self.given([x, y, z]), rounding=0)])[-1])
        self.consistent('without the rounding', plain, plan=arrays.plan, **self.asked)
        request = self.ask(self.given([x, x, zero]))
        x = Solved(self.good([*start, request])[-1])
        check(x.refused == 'invalid_input Fewer independent starting vectors than occupied '
              'orbitals', f'dependent vectors: {x.refused}')
        if self.p < 256:  # finite numbers, but not their norm
            row = self.good([*start, self.ask(self.given([[mpf(2)**(one.TOP[self.p]-1)]*n]*2))])[-1]
            check(' '.join(row[2:]) == 'numerical_failure Update 1: Norm of a vector is not finite',
                  f'norm above the range: {row}')
        print(f'  starting vectors: {len(cases)+1} cases')

    def scaled(self):
        """Starting vectors times powers of two give the same bits. Matrices, thresholds and
        shift times 64 give 64 times the electronic energy."""
        start, arrays = self.few('D4')
        n, vectors = arrays.plan.functions, self.orbitals(arrays.plan.functions, 3)
        commands = [*start, self.ask(self.given(vectors), name='x'), ['orbitals', 'x']]
        for k, step in enumerate((5, -9, 40)):
            vectors[k] = [v*mpf(2)**step for v in vectors[k]]
        commands += [self.ask(self.given(vectors), name='y'), ['orbitals', 'y']]
        commands.append(['again', 'x'])
        *rows, again = self.good(commands)[len(start):]
        check(rows[0][3:] == rows[2][3:] and rows[1] == rows[3], 'starting vectors times powers')
        x, dense = Solved(rows[0]), Dense(arrays.model(), 2)
        dense.c = self.orbitals_of(rows[1])
        self.solution('D4', x, dense.c, self.parts(again), arrays, arrays.model(),
                      arrays.positive(), **self.asked)
        dense.lowest(dense.fock(dense.density(dense.c)))
        curvature = dense.curvature()[0]
        long = arrays.axes[0]
        check(long is not arrays.axes[1] and long is not arrays.axes[2], 'an axis of its own')
        for a in arrays.sets:
            for some in (a.kinetic, *((a.gaussian, a.pair) if a is long else ())):
                some[:] = [([[64*v for v in line] for line in m], 64*e) for m, e in some]
        (y, c, again), = self.solve(self.again(start, arrays), self.ask(
            self.given(vectors), threshold=64*THRESHOLD[self.p], shift=mpf(8)))
        self.solution('D4, scaled', y, c, again, arrays, arrays.model(), arrays.positive(),
                      **self.asked)
        check(x.outcome == y.outcome == 'converged', 'scaled matrices')
        spread = 4*(x.residual**2+(y.residual/64)**2)/curvature
        within('energy, scaled matrices', (y.total-y.parts[0])/64-(x.total-x.parts[0]),
               spread+x.rounding[0]+y.rounding[0]/64)
        print('  scaled starts and matrices')

    def refusals(self):
        """Everything that is refused before an allocation of the size of the basis, between two
        solutions that must agree in every bit."""
        bad, far = 'invalid_input', 'unsupported'
        sites = (-11, 12), (-11, 11), (-10, 11)
        start, arrays = self.bare(sites)
        n = arrays.plan.functions
        # Declared factors have no positions of the sites.
        start.append(['sites', *(w for a in arrays.axes for w in
                                 (a.n, *(encode(mpf(k-a.n//2)/8) for k in range(a.n))))])
        good = self.functions((0, 1), (0, 2))
        least = self.precision_of_scf()*2*12

        def request(threshold=1, shift=1, vectors=12, updates=1, rounding=0, limit=PLENTY,
                    first=good):
            def text(v):
                return v if v in ('inf', 'nan') else encode(mpf(v))
            return ['solve', 'x', *first, text(threshold), text(shift), vectors, updates,
                    rounding, limit]
        total = Solved(self.good([*start, request()])[-1]).sizes[-1]
        shell, start_text = 'Not a closed shell', 'starting vectors'
        cases = [
            (['molecule', 1, 2, 'same'], {}, bad, f'{shell} (electrons: 1, multiplicity: 2)'),
            (['molecule', -1, 2, 'same'], {}, bad, f'{shell} (electrons: 3, multiplicity: 2)'),
            (['molecule', 0, 3, 'same'], {}, bad, f'{shell} (electrons: 2, multiplicity: 3)'),
            (['molecule', 2, 1, 'same'], {}, bad, 'No electrons'),
            (['molecule', -2, 1, 'same'], {}, None, None)]
        same = ['molecule', 0, 1, 'same']
        cases += [(same, options, kind, text) for options, kind, text in (
            ({'threshold': 0}, bad, 'Invalid threshold'), ({'threshold': -1}, bad, 'Invalid thr'),
            ({'threshold': 'inf'}, bad, 'Invalid thr'), ({'threshold': 'nan'}, bad, 'Invalid thr'),
            ({'threshold': rounded(least*mpf('0.99'), 20)}, bad, 'below the precision'),
            ({'threshold': rounded(least*mpf('1.01'), 20)}, None, None),
            ({'shift': 0}, bad, 'Invalid shift'), ({'shift': -1}, bad, 'Invalid shift'),
            ({'shift': 'inf'}, bad, 'Invalid shift'), ({'shift': 'nan'}, bad, 'Invalid shift'),
            ({'vectors': 2}, bad, 'below three vectors'), ({'vectors': 3}, None, None),
            ({'vectors': -1}, bad, 'below three vectors'),
            ({'updates': 0}, bad, 'limit of the updates'), ({'updates': -1}, bad, 'limit of the'),
            ({'limit': 0}, bad, 'limit of the memory'), ({'limit': total}, None, None),
            ({'limit': total-1}, far, f'needs {total} bytes'),
            ({'vectors': 2**50, 'threshold': 2**60}, far, 'above the limit of the caller'),
            ({'updates': 2**62}, far, 'not representable'),
            ({'updates': 2**40}, far, 'above the limit of the caller'),
            ({'first': self.functions()}, bad, 'Fewer ' + start_text),
            ({'first': self.functions((0, 1), (0, 2), (0, 3), (0, 4)), 'vectors': 3}, bad,
             'More ' + start_text),
            ({'first': self.functions((1, 1))}, bad, 'No such nucleus'),
            ({'first': self.functions((-1, 1))}, bad, 'No such nucleus'),
            ({'first': self.functions((0, 0))}, bad, 'Invalid exponent'),
            ({'first': self.functions((0, -1))}, bad, 'Invalid exponent'),
            ({'first': ['functions', 1, 0, 'inf']}, bad, 'Invalid exponent'),
            ({'first': ['functions', 1, 0, 'nan']}, bad, 'Invalid exponent'),
            ({'first': ['vectors', 5, 1, *['1p0']*5]}, bad, 'wrong length'),
            ({'first': ['vectors', n+1, 1, *['1p0']*(n+1)]}, bad, 'wrong length'),
            ({'first': ['vectors', n, 0]}, bad, 'Fewer ' + start_text),
            ({'first': ['vectors', n, 1, *['1p0']*(n-1), 'inf']}, bad, 'is not finite'),
            ({'first': ['vectors', n, 1, 'nan', *['1p0']*(n-1)]}, bad, 'is not finite'))]
        kept = ['orbitals', 'x']
        commands, expected = [*start, same, request(), kept], []
        for molecule, options, kind, text in cases:
            commands += [molecule, request(**options), kept]
            expected.append((kind, text))
        commands += [same, request(), kept, ['one-body-only'], request(), kept]
        expected += [('same', None), (bad, 'Factors have no interaction')]
        rows = self.good(commands)[len(start):]
        self.answers(rows[4::3], expected, rows[1])
        check(rows[2] == rows[-4] and len(rows[2]) > n, 'orbitals changed after refusals')
        # Two nuclei in another order, nuclei that `system` refuses, and too few functions.
        few = self.functions((0, 1), (1, 1))
        pair = self.bare(determinant.FEW, 'D4')[0]
        close = Request(self.p, [(1, (0, 0, 0)), (1, (0, 0, 1))], sums=FEW_TERMS, sites=sites,
                        more=(1, 0) if self.p <= 53 else (2, 0))
        close.shift = one.NORMAL[self.p]//2-1
        single = self.bare(((0, 0),)*3)[0]
        hydrogen = Request(self.p, [(1, (0, 0, 0))], sums=FEW_TERMS, sites=sites,
                           more=(1, 0) if self.p <= 53 else (2, 0))
        runs = [([*pair, ['molecule', 0, 1, 'exchanged']], request(first=few), bad,
                 'other charges or positions'),
                (self.declared(close, False)[0], request(first=few), bad, 'distance'),
                (self.declared(hydrogen, False)[0], request(), bad,
                 f'{shell} (electrons: 1, multiplicity: 2)'),
                ([*single, ['molecule', -2, 1, 'same']], request(first=self.functions(
                    (0, 1), (0, 2))), bad, 'More occupied orbitals than functions')]
        if self.p == 24:
            wide = self.request('atom', ((-32, 32), (-64, 63), (-64, 63)))
            wide.strength = rounded(mpf('0.03'), self.p)
            large, some = self.declared(wide, False)
            for x in some.sets:
                x.gaussian, x.pair = ([([[mpf(0)]*x.n for _ in range(x.n)], mpf(0))]*len(a)
                                      for a in (x.gaussian, x.pair))
            runs.append((self.again(large, some), request(), far, 'Too many terms'))
        rows = [self.good([*first, ask])[-1] for first, ask, _, _ in runs]
        self.answers(rows, [(kind, text) for _, _, kind, text in runs])
        if self.p < 256:  # finite numbers whose products are not, with the number of the update
            start, arrays = self.bare(determinant.FEW)
            # An element of h x is finite, but not the sum of three of them.
            half = one.TOP[self.p]//2
            sizes = mpf(2)**half, rounded(mpf(2)**(half-1)*7/16/arrays.plan.weights[1], 20), 1
            for x, size in zip(arrays.axes, sizes):
                x.gaussian[1] = ([[mpf(size)]*x.n for _ in range(x.n)], mpf(0))
            row = self.good([*self.again(start, arrays), self.ask(self.given(
                [[mpf(1)]*3+[mpf(0)]*3]))])[-1]
            check(' '.join(row[2:]).startswith('numerical_failure Update 1: '), ' '.join(row))
        print(f'  refusals: {sum(bool(k) and k != "same" for k, _ in expected)+len(runs)}')

    def answers(self, rows, expected, first=None):
        most = 0
        for row, (kind, text) in zip(rows, expected, strict=True):
            answer = ' '.join(row)[:200]
            if kind in (None, 'same'):
                check(row[0] == 'done', f'refused: {answer}')
                # All but the times and the use of memory.
                check(kind is None or row[3:] == first[3:], 'changed after refusals')
                continue
            check(row[0] == 'refused' and row[2] == kind and text in ' '.join(row[3:]),
                  f'expected {kind} {text}: {answer}')
            most = max(most, int(row[1]))
        check(most < 10000, f'{most} bytes allocated before a refusal')


class System(Solver):
    """He, H2, Be and LiH in full size, binary64. Every start has its own process, and one more
    chooses."""
    ORIGIN = '0', '0', '0'
    MOLECULES = {'He': [(2, ORIGIN)], 'Be': [(4, ORIGIN)],
                 'H2': [(1, ORIGIN), (1, ('0', '0', '1.4'))],
                 'LiH': [(3, ORIGIN), (1, ('0', '0', '3.015'))]}
    FUNCTIONS = {'He': ((0, 2), (0, 1)), 'Be': ((0, 4), (0, 2), (0, 1)), 'H2': ((0, 1), (1, 1)),
                 'LiH': ((0, 3), (0, 1), (1, 1))}
    # S3: nucleus and exponent of a 1s and of a 2p function, the latter across the axis.
    OTHERS = {'Be': ((0, 4), (0, 1)), 'LiH': ((0, 3), (0, 1))}
    # The starts that are always run; CMakeLists.txt gives the same ones to `choice`. S3 of Be is
    # a list of draws of the random numbers, an owner decision made before the list was run; draw 5
    # at gamma 0.35 had been run by the implementer before the decision.
    STARTS = {'He': ('S1', 'S2'), 'H2': ('S1', 'S2'), 'LiH': ('S1', 'S2', 'S3'),
              'Be': ('S1', 'S2', 'S3.5', 'S3.6', 'S3.7', 'S3.8', 'S3.9')}
    UPDATES = {'He': 11, 'H2': 11, 'Be': 11, 'LiH': 15}  # limits of S1
    DYADIC = ('0.375', '-1.25', '-1')  # a translation
    VARIANTS = {
        'x': ('LiH', [(3, ORIGIN), (1, ('3.015', '0', '0'))]),
        'y': ('LiH', [(3, ORIGIN), (1, ('0', '3.015', '0'))]),
        'order': ('LiH', [(1, ('0', '0', '3.015')), (3, ORIGIN)]),
        'translation': ('LiH', None), 'rotation': ('LiH', MOLECULES['LiH']),
        'reflection': ('H2', [(1, ORIGIN), (1, ('0', '0', '-1.4'))])}

    def full(self, nuclei, strength, sums=FULL_SUM):
        return [Request(self.p, nuclei, strength=strength, margin='10', alignment=('both',)*3,
                        sums=sums).words(), ['prepare']]

    @staticmethod
    def seed(name, label):
        """Of the random numbers of a start. A draw is a word of its own: 'S3 5' for S3.5."""
        return f'{SEED} {name} {label.replace(".", " ")}'

    @classmethod
    def disturbed(cls, name, label):
        """`start` for the functions of S2 and S4, or those of S3, times 1 + a.r + (b.r)^2."""
        print(f'  {label}: random numbers of "{cls.seed(name, label)}"')
        source = random.Random(cls.seed(name, label))
        functions = [(a, z, 1, (0, 0, 0)) for a, z in cls.FUNCTIONS[name]]
        if label.split('.')[0] == 'S3':
            (a, z), (b, y) = cls.OTHERS[name]
            functions = [(a, z, 1, (0, 0, 0)), (b, y, 0, (1, 0, 0))]
        words = ['start', label, len(functions)]
        for nucleus, exponent, constant, slope in functions:
            words += [nucleus, *(encode(mpf(v)) for v in (exponent, constant, *slope))]
            words += [encode(mpf(source.randrange(-512, 513))/1024) for _ in range(6)]
        return words

    def path(self, name, strength, label, kind='json'):
        return self.records/f'gausslet-rhf-{name}-{strength}-{label}.{kind}'

    def commands(self, name, label, first=None, **options):
        """The solution of one start, kept in the probe under its label."""
        options = {'threshold': rounded(TAU, self.p), 'vectors': 24, 'updates': 40, **options}
        if first is None:
            if label == 'S1':
                return [self.ask(self.functions(*self.FUNCTIONS[name]), name=label,
                                 **{**options, 'updates': self.UPDATES[name]})]
            return [self.disturbed(name, label),
                    self.ask(['stored', label], name=label, **options)]
        return [*first, self.ask(['stored', label], name=label, **options)]

    def report(self, label, row, plan, nuclei):
        """One solution: its history against the rules, and a line for the record. `plan` is the
        answer with the shape of the basis for these nuclei."""
        x = Solved(row)
        check(x.refused is None, f'{label}: {x.refused}')
        self.consistent(label, x, plan=Setup(plan, nuclei), **self.asked)
        check(100*x.sizes[5] <= x.sizes[-1], f'{label}: {x.sizes[5]} bytes for records')
        r = Record(x.outcome, *([x.total, x.residual, x.arrays, *x.rounding] if x.present else
                                [None]*5))
        text = 'no solution' if not x.present else (
            f'E = {mp.nstr(x.total, 13)}, ||R|| = {mp.nstr(x.residual, 3)}, eta_c = '
            f'{mp.nstr(x.convergence, 3)}, u_E = {mp.nstr(x.arrays, 3)}, rounding '
            f'{mp.nstr(r.energy_rounding, 3)} and {mp.nstr(r.residual_rounding, 3)}, levels '
            f'{mp.nstr(x.history[-1].occupied, 6)} and {mp.nstr(x.history[-1].empty, 6)}, -V/T = '
            f'{mp.nstr(1-x.total/x.parts[2], 9)}')
        reason = '' if x.reason == '-' else f' ({x.reason})'
        print(f'  {label}: {x.outcome}{reason}, {len(x.history)} updates, {x.history[-1].vectors} '
              f'vectors, h {x.one_body}, V {x.interaction}; {text}; {x.seconds:.1f} s, '
              f'{x.peak/1e6:.0f} of {x.sizes[-1]/1e6:.0f} MB', flush=True)
        return x, r

    def solved(self, name, strength, label):
        """The solution of one start. Its orbitals are kept in a file, if it has any. Nothing of
        an earlier run may stay."""
        path = self.path(name, strength, label, 'bin')
        for old in (path, self.path(name, strength, label)):
            old.unlink(missing_ok=True)
        rows = self.good([*self.full(self.MOLECULES[name], strength),
                          *self.commands(name, label), ['save', label, path]])
        return self.report(f'{name}, {strength}, {label}', rows[-2], rows[0],
                           self.MOLECULES[name])

    def system(self, name, strength, label):
        """One start; energy and orbitals are kept for the choice."""
        check(label in self.STARTS[name], f'{name}: start {label}')
        x, r = self.solved(name, strength, label)
        check(label != 'S1' or x.outcome == 'converged', f'{name}: {x.outcome}')
        numbers = [None if v is None else encode(v)
                   for v in (getattr(r, n) for n in Record.NUMBERS)]
        self.path(name, strength, label).write_text(
            json.dumps([r.outcome, f'{x.outcome} {x.reason}', *numbers]), encoding='utf-8')

    def read(self, name, strength, label):
        outcome, text, *numbers = json.loads(
            self.path(name, strength, label).read_text('utf-8'))
        r = Record(outcome, *(None if v is None else decode(v) for v in numbers))
        r.text = text
        return r

    def choice(self, name, strength, starts):
        """The stages of the plan for one energy, with the curvature. `starts` are those that have
        a test; an unresolved energy is a failure and leaves no file."""
        self.path(name, strength, 'choice').unlink(missing_ok=True)
        check(tuple(starts.split(',')) == self.STARTS[name], f'{name}: starts {starts}')
        records = {label: self.read(name, strength, label) for label in self.STARTS[name]}
        for label, r in records.items():
            energy = 'no energy' if r.energy is None else (
                f'E = {mp.nstr(r.energy, 13)}, above S1 by '
                f'{mp.nstr(r.energy-records["S1"].energy, 4)} hartree')
            print(f'  {label}: {r.text}, {energy}')
        tools = Tools(self, name, strength,
                      {label: r for label, r in records.items() if r.outcome == 'converged'})
        try:
            chosen, curvature = choose(records, tools)
        except Unresolved as e:
            raise AssertionError(f'{name}, {strength}: UNRESOLVED, stage "{e}"') from e
        r = records.get(chosen)
        print(f'  {name}, {strength}: {chosen} chosen, lambda_1 = {mp.nstr(curvature, 6)} '
              'hartree' + ('' if r is None else f', E = {mp.nstr(r.energy, 13)}, c = '
                           f'{mp.nstr(r.allowance(curvature), 3)}, u_E = {mp.nstr(r.arrays, 3)}'))
        self.path(name, strength, 'choice').write_text(
            json.dumps([chosen, encode(curvature)]), encoding='utf-8')

    def chosen_curvature(self, name, strength):
        return decode(json.loads(self.path(name, strength, 'choice').read_text('utf-8'))[1])

    def variant(self, case):
        """Another position, order or start, against S1 with the strength 0.35."""
        name, nuclei = self.VARIANTS[case]
        strength = '0.35'
        first = None
        if case == 'translation':
            nuclei = [(z, [rounded(mpf(a), self.p)+mpf(b) for a, b in zip(x, self.DYADIC)])
                      for z, x in self.MOLECULES[name]]
        pairs = self.FUNCTIONS[name]
        if case == 'order':
            pairs = [(1-a, z) for a, z in pairs]
        plain = ['start', 'S1', len(pairs)]
        for nucleus, exponent in pairs:
            plain += [nucleus, encode(mpf(exponent)), encode(mpf(1)), *['0p0']*9]
        first = [plain]
        if case == 'rotation':  # a reflection that mixes all three functions
            first.append(['turn', 'S1', 'S1', 3, *map(encode, (mpf(1), mpf(-2), mpf(3)))])
        rows = self.good([*self.full(nuclei, strength), *self.commands(
            name, 'S1', first), ['load', 'old', self.path(name, strength, 'S1', 'bin')]] +
            ([['distance', 'S1', 'old']] if case == 'rotation' else []))
        x, r = self.report(f'{name}, {case}', rows[2+len(first)], rows[0], nuclei)
        check(x.outcome == 'converged', f'{case}: {x.outcome}')
        old = self.read(name, strength, 'S1')
        curvature = self.chosen_curvature(name, strength)
        limit = mp.fsum(y.arrays+y.energy_rounding+2*y.residual**2/curvature for y in (r, old))
        within(f'energy, {case}', r.energy-old.energy, limit)
        print(f'  {case}: energy differs by {mp.nstr(r.energy-old.energy, 3)} hartree, limit '
              f'{mp.nstr(limit, 3)}')
        if case == 'rotation':
            within('occupied space, rotation of the start', decode(rows[-1][0]),
                   4*(r.residual+old.residual)/curvature)

    def repeat(self):
        """The same bits from a second run and from factors made again from exported data, with
        one thread; the same energy with four threads of the back end."""
        name, found = 'H2', []
        for threads in (1, 4):
            os.environ['OPENBLAS_NUM_THREADS'] = str(threads)
            ask, = self.commands(name, 'S1')
            commands = [*self.full(self.MOLECULES[name], '0.35'), ask]
            kept = ['orbitals', 'S1']
            commands.append(kept)
            if threads == 1:
                commands += [ask, kept, ['rebuild'], ask, kept]
            answers = self.good(commands)
            rows, orbitals = ([row for command, row in zip(commands, answers) if command[0] == word]
                              for word in ('solve', 'orbitals'))
            check(len(rows) == len(orbitals) == (3 if threads == 1 else 1), 'runs')
            for row, c in zip(rows[1:], orbitals[1:]):
                check(numbers_only(row) == numbers_only(rows[0]) and c == orbitals[0],
                      'another run gives other bits')
                Solved(row)  # for its use of memory
            check(len(orbitals[0]) > 1000, 'orbitals')
            found.append(self.report(f'{name}, {threads} threads', rows[0], answers[0],
                                     self.MOLECULES[name])[1])
        one_, four = found
        curvature = self.chosen_curvature(name, '0.35')
        within('energy with four threads', one_.energy-four.energy, mp.fsum(
            y.energy_rounding+2*y.residual**2/curvature for y in found))

    def larger(self):
        """He in full size with a coarse sum of few terms, for builds with sanitizers."""
        rows = self.good([*self.full(self.MOLECULES['He'], '0.35', ('0.5', '40', '100')),
                          *self.commands('He', 'S1')])
        x, _ = self.report('He, 0.35, few terms', rows[-1], rows[0], self.MOLECULES['He'])
        check(x.outcome == 'converged', x.outcome)

    # The second derivatives ---------------------------------------------------------------

    @staticmethod
    def curvature(name, label, occupied):
        """`curvature` from three starts without symmetry, 18 coefficients for each orbital, and
        noise. No coefficient is small, since the iteration can stop at a higher root if the part
        of the lowest one is."""
        source = random.Random(f'{SEED} curvature {name}')
        words = [encode(mpf(source.choice((-1, 1))*source.randrange(512, 1025))/1024)
                 for _ in range(3*18*occupied)]
        return ['curvature', label, 3, 60, encode(rounded(mpf('0.99e-3'), 53)), SEED, *words]

    @staticmethod
    def curvatures(row):
        t = Tokens(row)
        found = [(t.number(), t.number(), t.int()) for _ in range(3)]
        t.end()
        return found

    def second(self):
        """The iteration for the curvature on D2 against the complete matrix."""
        start, arrays = self.few('D2')
        n = arrays.plan.functions
        rows = self.good([*start, self.ask(self.usual('D2', n)), ['orbitals', 'x'],
                          ['again', 'x'], self.curvature('D2', 'x', 2)])
        x, c = Solved(rows[-4]), self.orbitals_of(rows[-3])
        check(x.outcome == 'converged', x.outcome)
        self.solution('D2', x, c, self.parts(rows[-2]), arrays, arrays.model(),
                      arrays.positive(), **self.asked)
        dense = Dense(arrays.model(), 2)
        dense.lowest(dense.fock(dense.density(c)))
        dense.c = c
        own, above = dense.curvature()[:2]
        for value, residual, steps in self.curvatures(rows[-1]):
            check(residual <= mpf('1e-3') and steps <= 60, 'iteration for the curvature')
            # The orbitals of the complete matrix are those of a diagonalization; both differ by
            # the residual. The value lies above the root by at most the square of its residual,
            # here its limit, over the gap, twice for a value near the lowest root.
            within('curvature of D2 against the complete matrix', value-own,
                   2*mpf('1e-6')/(above-own)+100*x.residual+mpf(2)**20*self.eps*own)
        print(f'  D2: lambda_1 = {mp.nstr(own, 10)}, by the iteration '
              f'{[mp.nstr(v, 10) for v, _, _ in self.curvatures(rows[-1])]}')


class Tools:
    """What the stages ask for, computed by the probe with the kept orbitals."""

    def __init__(self, system, name, strength, labels):  # labels with their records
        self.system, self.name, self.strength = system, name, strength
        self.start = system.full(system.MOLECULES[name], strength)
        self.files = {label: system.path(name, strength, label, 'bin') for label in labels}
        self.occupied = 1 if name in ('He', 'H2') else 2
        # All that the usual way through the stages needs, in one run.
        anchor = min(labels, key=lambda label: labels[label].energy)
        self.known = {}
        first = [('curvature', a) for a in dict.fromkeys((anchor, 'S1'))]
        self.ask([*first, *(('distance', a, b) for a in labels for b in labels
                                           if a < b), *(('odd', a) for a in labels)])

    def ask(self, questions):
        words = {'curvature': lambda a: self.system.curvature(self.name, a, self.occupied),
                 'distance': lambda a, b: ['distance', a, b], 'odd': lambda a: ['odd', a]}
        load = [['load', label, path] for label, path in self.files.items()]
        rows = self.system.good([*self.start, *load, *(words[q[0]](*q[1:]) for q in questions)])
        for q, row in zip(questions, rows[len(self.start)+len(load):]):
            if q[0] == 'curvature':
                found = self.system.curvatures(row)
                self.known[q] = lowest(found)
                text = [f'{mp.nstr(v, 8)} ({mp.nstr(r, 2)}, {n} steps)' for v, r, n in found]
            else:
                self.known[q] = max(map(decode, row))
                text = mp.nstr(self.known[q], 3)
            print(f'  {self.name}, {self.strength}: {" ".join(q)}: {text}', flush=True)

    def answer(self, *question):
        if question not in self.known:
            self.ask([question])
        return self.known[question]

    def curvature(self, a):
        return self.answer('curvature', a)

    def distance(self, a, b):
        return mpf(0) if a == b else self.answer('distance', *sorted((a, b)))

    def odd(self, a):
        return self.answer('odd', a)

    def escape(self, anchor):
        """From the anchor displaced along its vector, by a quarter."""
        label = 'escape'
        path = self.system.path(self.name, self.strength, label, 'bin')
        rows = self.system.good([
            *self.start, ['load', anchor, self.files[anchor]],
            self.system.curvature(self.name, anchor, self.occupied),
            ['displace', label, anchor, encode(mpf(1)/4)],
            *self.system.commands(self.name, label, []), ['save', label, path]])
        self.files[label] = path
        return self.system.report(f'{self.name}, {self.strength}, {label}', rows[-2], rows[0],
                                  self.system.MOLECULES[self.name])[1]

    def fourth(self):
        self.files['S4'] = self.system.path(self.name, self.strength, 'S4', 'bin')
        return self.system.solved(self.name, self.strength, 'S4')[1]


class Made:
    """Made-up answers for the stages, with a record of the questions."""

    def __init__(self, curvatures=None, distances=None, fourth=None, escape=None, odds=None):
        self.curvatures, self.distances = curvatures or {}, distances or {}
        self.others, self.odds, self.asked = {'S4': fourth, 'escape': escape}, odds or {}, []

    def curvature(self, a):
        self.asked.append(f'curvature {a}')
        return self.curvatures.get(a, mpf(1)/2)

    def distance(self, a, b):
        return self.distances.get(frozenset((a, b)), mpf(0))

    def odd(self, a):
        self.asked.append(f'odd {a}')
        return self.odds.get(a, mpf(0))

    def fourth(self):
        self.asked.append('S4')
        return self.others['S4']

    def escape(self, _):
        self.asked.append('escape')
        return self.others['escape']


def stages():
    """The choice between solutions on made-up records, each stage with both answers."""
    unit = mpf(2)**-50
    small, energy = mpf('1e-7'), mpf(-8)

    def made(change=0, residual=small, outcome='converged', rounding=(small, small)):
        return Record(outcome, energy+change, residual, small, *rounding)
    allowance = made().allowance(mpf(1)/2)
    check(allowance == small+4*(2*small)**2*2, 'allowance of an energy')
    limit = 8*2*small*2  # of a distance, for lambda_1 = 1/2
    pair = {'S1': made(), 'S2': made()}
    three = {**pair, 'S3': made(1)}
    stalled = made(1, outcome='stalled')
    nothing = Record('stalled', *[None]*5)  # in the first update

    def draws(*records):
        return {**pair, **{f'S3.{k}': r for k, r in enumerate(records, 5)}}

    def away(*labels):
        """These S3 solutions in one other space, seen from S1, S2 and S4."""
        return {frozenset((x, y)): mpf(1) for x in labels for y in ('S1', 'S2', 'S4')}
    a, b, c = (frozenset(x) for x in (('S1', 'S2'), ('S1', 'S3'), ('S2', 'S3')))
    far, half = mpf(1), mpf(1)/2
    lower = {'S1': made(3*allowance), 'S2': made()}
    cases = [
        ('all equal', pair, Made(), ('S1', half)),
        ('S3 above', three, Made(distances={b: far, c: far}), ('S1', half)),
        ('S2 lower by one unit', {**pair, 'S2': made(-unit)}, Made(), ('S1', half)),
        ('and its curvature', {**pair, 'S2': made(-unit)}, Made({'S1': mpf(2), 'S2': half}),
         ('S1', mpf(2))),
        ('and S1 is no minimum', {**pair, 'S2': made(-unit)}, Made({'S1': -half}), 'curvature'),
        ('energies at the limit', {**pair, 'S2': made(2*allowance*(1-unit*2**10))}, Made(),
         ('S1', half)),
        ('S4 because S2 is above the limit', {**pair, 'S2': made(2*allowance*(1+unit*2**10))},
         Made(fourth=made(1)), 'choice'),
        ('S3 with equal energy and another space', {**pair, 'S3': made()},
         Made(distances={b: far, c: far}), 'conflict'),
        ('S2 with equal energy and another space', pair, Made(distances={a: far}), 'conflict'),
        ('distance at the limit', pair, Made(distances={a: limit}), ('S1', half)),
        ('distance above the limit', pair, Made(distances={a: limit*(1+unit)}), 'conflict'),
        ('S2 lower, S4 agrees', lower, Made(distances={a: far}, fourth=made()), ('S2', half)),
        ('S2 lower, S4 does not', lower, Made(distances={a: far}, fourth=made(1)), 'choice'),
        ('S2 lower, S4 in another space', lower, Made(
            distances={a: far, frozenset(('S2', 'S4')): far}, fourth=made()), 'choice'),
        ('S4 without a field', lower, Made(distances={a: far}, fourth=made(
            rounding=(None, small))), 'complete'),
        ('S4 not converged', lower, Made(distances={a: far}, fourth=made(
            outcome='limit_reached')), 'complete'),
        ('S3 lowest, S4 agrees', {**pair, 'S3': made(-1)}, Made(
            distances={b: far, c: far}, fourth=made(-1)), ('S3', half)),
        ('S3 lowest, S4 with S1', {**pair, 'S3': made(-1)}, Made(
            distances={b: far, c: far}, fourth=made()), 'choice'),
        ('S1 not converged', {**pair, 'S1': made(outcome='stalled')}, Made(), 'complete'),
        ('S3 without a field', {**three, 'S3': made(1, rounding=(small, None))}, Made(),
         'complete'),
        ('rounding of a residual at the limit', {**pair, 'S2': made(rounding=(small, TAU/2))},
         Made(), ('S1', half)),
        ('and above it', {**pair, 'S2': made(rounding=(small, TAU/2*(1+unit)))}, Made(),
         'complete'),
        ('S2 stalled', {**three, 'S2': stalled}, Made(), 'complete'),
        ('S3 stalled, one draw', {**pair, 'S3': stalled}, Made(), 'complete'),
        ('S4 stalled', lower, Made(distances={a: far}, fourth=stalled), 'complete'),
        ('two draws equal', draws(made(), made()), Made(), ('S1', half)),
        ('two draws above', draws(made(1), made(2)), Made(distances=away('S3.5', 'S3.6')),
         ('S1', half)),
        ('stalled beside converged', draws(stalled, made(), nothing), Made(), ('S1', half)),
        ('stalled below all others', draws(made(-1, outcome='stalled'), made()), Made(),
         ('S1', half)),
        ('all stalled', draws(stalled, nothing, stalled, stalled, stalled), Made(), 'complete'),
        ('limit of updates', draws(made(), made(outcome='limit_reached'), stalled), Made(),
         'complete'),
        ('limit of updates, the others stalled', draws(stalled, made(outcome='limit_reached')),
         Made(), 'complete'),
        ('draw without a field', draws(made(), made(rounding=(None, small))), Made(), 'complete'),
        ('S1 stalled beside draws', {**draws(made()), 'S1': stalled}, Made(), 'complete'),
        *((f'draw {k} with equal energy and another space', draws(*[made()]*5),
           Made(distances=away(f'S3.{k}')), 'conflict') for k in range(5, 10)),
        *((f'S3 lowest, draw {k}, S4 {word}', draws(*(made(-(j == k)) for j in range(5, 10))),
           Made(distances=away(f'S3.{k}') if other else {}, fourth=made(-1+other)), want)
          for k in range(5, 10)
          for word, other, want in (('agrees', 0, (f'S3.{k}', half)), ('with S1', 1, 'choice'))),
        ('S3 lowest, first of equal draws', draws(made(), made(-1), made(-1)),
         Made(fourth=made(-1)), ('S3.6', half)),
        ('curvature zero', pair, Made({'S1': mpf(0)}), 'curvature'),
        ('curvature inconclusive', pair, Made({'S1': None}), 'curvature'),
        ('escape', pair, Made({'S1': -half}, {frozenset(('S1', 'escape')): far, frozenset(
            ('S2', 'escape')): far}, fourth=made(-1), escape=made(-1)), ('escape', half)),
        ('escape, S4 does not agree', pair, Made({'S1': -half}, {
            frozenset(('S1', 'escape')): far, frozenset(('S2', 'escape')): far}, fourth=made(),
            escape=made(-1)), 'choice'),
        ('escape without a solution', pair, Made({'S1': -half}, escape=Record(
            'stalled', *[None]*5)), 'complete'),
        ('escape negative again', pair, Made({'S1': -half, 'escape': -half}, escape=made(-1)),
         'curvature'),
        ('escape returns', pair, Made({'S1': -half}, escape=made()), 'curvature'),
        ('without symmetry', pair, Made(odds={'S1': limit*(1+unit)}), 'symmetry'),
        ('symmetry at the limit', pair, Made(odds={'S1': limit}), ('S1', half))]
    for label, records, tools, want in cases:
        try:
            found = choose(records, tools)
        except Unresolved as e:
            found = str(e)
        check(found == want, f'{label}: {found}, expected {want}')
        last = found in ('complete', 'curvature', 'conflict', 'choice') and 'and S1' not in label
        check(not last or not any(q.startswith('odd') for q in tools.asked),
              f'{label}: a later stage was asked')
        check('S4' not in tools.asked or label.startswith(('S2 lower,', 'S4', 'S3 lowest',
                                                           'escape')), f'{label}: S4 was made')
    good = (half, mpf('1e-4'), 5)
    for values, want in (([good]*3, half), ([good]*2, None),
                         ([good, good, (half, mpf('1.1e-3'), 5)], None),
                         ([good, good, (half*mpf('1.02'), mpf('1e-4'), 5)], None),
                         ([good, (half*mpf('1.009'), mpf('1e-4'), 5), good], half),
                         ([(mpf('1e-5'), mpf('1e-4'), 5)]*3, None),
                         ([(-half, mpf('1e-4'), 60)]*3, -half),
                         ([(half, mpf('1e-4'), 61)]*3, None)):
        check(lowest(values) == want, f'curvature from {values}')
    check([System.seed('Be', label) for label in System.STARTS['Be'][2:]] ==
          [f'20261228 Be S3 {k}' for k in (5, 6, 7, 8, 9)] and
          System.STARTS['Be'][:2] == ('S1', 'S2'), 'list of draws of Be')
    # The starts that belong to them: a 1s function with the exponent 4 and a 2p function in x with
    # the exponent 1, each with six numbers of the generator with this text.
    for k in (5, 6, 7, 8, 9):
        source = random.Random(f'20261228 Be S3 {k}')
        draw = [mpf(source.randrange(-512, 513))/1024 for _ in range(12)]
        first, second = [4, 1, 0, 0, 0, *draw[:6]], [1, 0, 1, 0, 0, *draw[6:]]
        check(System.disturbed('Be', f'S3.{k}') ==
              ['start', f'S3.{k}', 2, 0, *map(encode, map(mpf, first)),
               0, *map(encode, map(mpf, second))], f'numbers of draw {k}')
    print(f'  stages of the choice: {len(cases)} made-up cases, 8 of the curvature')


GROUPS = {'stages': 0, 'system': 3, 'choice': 3, 'variant': 1, 'repeat': 0, 'larger': 0,
          'second': 0, 'dense': (1, 2), 'minima': 1, 'start_functions': 1,
          'inside': 1, 'free': 0, 'outcomes': 0,
          'rises': 0, 'overflow': 0, 'withheld': 0, 'memory': 0, 'workspace': 0, 'saddles': 0,
          'tilted': 0, 'starts': 0, 'scaled': 0,
          'refusals': 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('probe')
    parser.add_argument('--precision', type=int, required=True, choices=sorted(product.GOAL))
    parser.add_argument('--line', required=True, help='line data of the checker of G1')
    parser.add_argument('--records', help='directory for the solutions of the full systems')
    parser.add_argument('--groups', nargs='+', required=True, metavar='GROUP[:ARGUMENT]',
                        help=', '.join(GROUPS))
    args = parser.parse_args()
    print(f'precision {args.precision}')
    for group in args.groups:
        name, *rest = group.split(':')
        counts = GROUPS.get(name, ())
        check(len(rest) in (counts if isinstance(counts, tuple) else (counts,)),
              f'unknown group {group}')
        mp.prec = 440 if args.precision > 53 else 180
        if name == 'stages':
            stages()
            continue
        getattr(System(args.probe, args.precision, args.line, {}, args.records), name)(*rest)
    for label, ratio in sorted(one.WORST.items()):
        print(f'  {label}: {mp.nstr(ratio, 5)}')


if __name__ == '__main__':
    main()
