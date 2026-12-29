#!/usr/bin/env python3
"""Error of the diagonal rule and relaxation for self-consistent orbitals (G3, part D).

Equations: GPB-EQ-009 and GPB-EQ-010 of the formulation of G2 with the parts of its uncertainty;
GRH-EQ-002 of docs/formulation/gausslet/gausslet-rhf.md; GRH-EQ-103, GRH-EQ-108 and GRH-EQ-109 of
docs/derivations/gausslet/gausslet-rhf.md. Criteria: docs/verification/gausslet-rhf.md, "Rows of
the promotion table" and "Part D record". This is numerics, not symbolic proof.

The error of the diagonal rule is measured by the programs, rules, sizes and tests of part C of G2
(complete_gausslet.py), which are used as they are. The probe of the open function and that of the
solver print numbers only. This program owns the orbitals of the measurement, all expected values
and the limits. It gives the signed error, its uncertainty, the estimate of the relaxation with the
decision whether it may be used, and how the error may be quoted. The share of the promotion table
and its gate are formed in part E, not here.

begin        a new run: old records are removed, and all others belong to this run;
registered   the tests that CTest knows, against an own list;
rules        estimate, decision, quotation, representative, records, choice and the complete
             assembly on made-up numbers;
small        GRH-EQ-109 on 18 and 24 functions against products of the integrals of the axes;
elements     every element of it against the panels of G2, 95 terms;
minimum      the estimate of the relaxation against the minimum with the complete interaction by
             the own dense program, 18 and 6 functions;
start        one start of part B by its own program, with a record of this run;
choice       the stages of the plan on these records, by the program of part B;
orbitals     one representative of the chosen solution, even in every bit, its energy and its
             residual;
share        one integral of GPB-EQ-009. The three pieces of G2 are five here: rule (a) in its
             larger size with the diagonal rule, in its smaller size, rule (b), the sum of absolute
             terms, and the evaluation from samples of the density;
open         the potential of one product of orbitals with one open function;
total        all identities between these, the relaxation, GPB-EQ-009 and what may be quoted.

Common inputs are the amplitudes of the line, the definition of the map, the request, and the
programs of part B for the solutions, their choice and their smallest curvature.
Assumptions: charges, core sizes, strength, spacing and exponents positive, all real.
"""
import argparse
import contextlib
import hashlib
import io
import itertools
import json
import math
import random
import re
import struct
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

from mpmath import mp, mpf

import complete_gausslet as complete
import integrate_gausslet as one
import solve_gausslet as solve
from complete_gausslet import (CUT, FINE_STEPS, PAIRS, PANELS, SAMPLED, STEPS, THETA_PAIR, WORST,
                               Complete, Records, Unresolved, canonical, combine, evaluations,
                               exact, fields, sampled_words, share_words, within)
from determinant_gausslet import Arrays, Fock, Model, Set, Setup, image, inner
from integrate_gausslet import check, decode, encode, rounded
from product_gausslet import Tokens, upper
from solve_gausslet import Dense

# Limits of the plan as decimal numbers. The solver gets the binary64 number next to 1e-6, and the
# stages of part B compare with it; that is their input and no limit here.
RELAXATION = Fraction(4, 100000)  # hartree, the largest estimate that may be used
RESIDUAL = Fraction(2, 10**6)     # of the even orbitals
ROUNDING = Fraction(5, 10**7)     # of this residual
STORED = mpf(2)**-44  # numbers that the probe and this program form alike
RULE = FINE_STEPS, CUT       # of the open function
COARSE = STEPS, 60           # of its second run, which He at 0.28 has
# Processes for each potential, by the terms of the sum. LiH at 0.28 took up to 960 s in one, and
# the plan admits 900.
DIVIDED = {('LiH', '0.28'): 2}
SMALL_CUT = 4                # of the default test


def decimal(label, value, limit):
    """A counted comparison of a computed number with a fraction, without another rounding."""
    check(value is not None and bool(mp.isfinite(value)), f'{label}: {value}')
    complete.COUNT[label] = complete.COUNT.get(label, 0)+1
    ratio = abs(exact(value))/limit
    shown = mpf(ratio.numerator)/ratio.denominator
    WORST[label] = max(WORST.get(label, mpf(0)), shown)
    check(ratio <= 1, f'{label}: ratio {mp.nstr(shown, 8)}')


# The estimate ------------------------------------------------------------------------------------

def relaxation(residual, doubt, change, curvature):
    """rho_+ of GRH-EQ-108 for half of the smallest eigenvalue: 2/(curvature/2) times the square of
    the sum of three norms, those of the residual, of its rounding and of the change of the
    residual by the complete interaction. Nothing if a part is missing or has no meaning."""
    parts = residual, doubt, change, curvature
    if any(v is None or not mp.isfinite(v) or v < 0 for v in parts) or curvature == 0:
        return None
    return 4*(residual+doubt+change)**2/curvature


def usable(residual, doubt, change, curvature):
    """The decision rule of the plan, rho_+ at most 0.04 mEh, the decimal number. Compared are the
    four numbers as they were computed: 4 (sum of the norms)^2 against the limit times the
    curvature, in fractions, so that the last roundings of the estimate do not decide."""
    if relaxation(residual, doubt, change, curvature) is None:
        return False
    return 4*(exact(residual)+exact(doubt)+exact(change))**2 <= RELAXATION*exact(curvature)


def quotation(difference, doubt):
    """How the error may be quoted, by the rule of G2 with the relaxation in the `doubt`: as a
    value if this is at most half of its size. Compared are the computed numbers, exactly."""
    if any(v is None or not mp.isfinite(v) for v in (difference, doubt)) or doubt < 0:
        return 'unresolved'
    return 'value' if 2*exact(doubt) <= abs(exact(difference)) else 'upper magnitude'


def outside(orbitals, vectors):
    """The vectors less their parts in the space of the orthonormal orbitals."""
    result = []
    for x in vectors:
        for c in orbitals:
            part = inner(c, x)
            x = [a-part*b for a, b in zip(x, c, strict=True)]
        result.append(x)
    return result


def norm(vectors):
    """Of a collection of vectors."""
    return mp.sqrt(mp.fsum(v*v for x in vectors for v in x))


def complete_field(opened, occupied):
    """G c_a = sum over b of [2 (chi c_a|bb) - (chi c_b|ab)]. `opened[c, d][b]` has the integrals
    (chi c_b|cd) for all functions chi."""
    result = []
    for a in range(occupied):
        parts = [(2, opened[b, b][a]) for b in range(occupied)]
        parts += [(-1, opened[min(a, b), max(a, b)][b]) for b in range(occupied)]
        result.append([mp.fsum(f*x[i] for f, x in parts) for i in range(len(parts[0][1]))])
    return result


def change_of_residual(orbitals, opened, diagonal):
    """delta_a: the residual with the complete interaction less that with the diagonal rule."""
    whole = complete_field(opened, len(orbitals))
    return outside(orbitals, [[g-d for g, d in zip(x, y, strict=True)]
                              for x, y in zip(whole, diagonal, strict=True)])


# The representative ------------------------------------------------------------------------------

def representative(columns, shape):
    """Orbitals that are even in x and y in every bit and orthonormal up to one rounding: the mean
    of each with its mirror images, orthogonalized in their order in high precision."""
    nx, ny, nz = shape
    first = [min(i, nx-1-i)+nx*(min(j, ny-1-j)+ny*k)
             for k in range(nz) for j in range(ny) for i in range(nx)]
    found = []
    for x in columns:
        sums, count = {}, {}
        for i, v in zip(first, x, strict=True):
            sums[i] = sums.get(i, mpf(0))+v
            count[i] = count.get(i, 0)+1
        y = {i: v/count[i] for i, v in sums.items()}
        for other in found:
            part = mp.fsum(count[i]*v*other[i] for i, v in y.items())
            y = {i: v-part*other[i] for i, v in y.items()}
        size = mp.sqrt(mp.fsum(count[i]*v*v for i, v in y.items()))
        found.append({i: v/size for i, v in y.items()})
    return [[rounded(y[i], 53) for i in first] for y in found]


def is_even(x, shape):
    nx, ny, _ = shape
    return all(v == x[nx-1-i % nx+i-i % nx] and
               v == x[i+nx*(ny-1-2*(i//nx % ny))] for i, v in enumerate(x))


def defect(columns):
    """Largest element of |C^T C - 1|."""
    return max(abs(inner(x, y)-(a == b)) for b, y in enumerate(columns)
               for a, x in enumerate(columns[:b+1]))


def text_of(columns):
    """One line of text for each column, which takes much less memory than its words."""
    return [' '.join(map(encode, x)) for x in columns]


def numbers_of(lines):
    return [[decode(w) for w in x.split()] for x in lines]


# What the measurement gives -----------------------------------------------------------------------

def measured(label, found, roots, norms):
    """GPB-EQ-009 as in part C of G2, with the relaxation from the four numbers `norms`: signed
    error, uncertainty, estimate and quotation. The size of all together and the gate of the
    promotion table belong to part E, also for the wrong weights, whose errors are returned."""
    check(len({x['digest'] for x in found.values()}) == 1, 'orbitals of the integrals')
    check(len({tuple(x['parts']) for x in found.values()}) == 1, 'parts of the uncertainty')
    estimate = relaxation(*norms)
    if not usable(*norms):
        raise Unresolved(f'{label}: relaxation '
                         f'{"none" if estimate is None else mp.nstr(1000*estimate, 4)} mEh')

    def assemble(key):
        return combine({k: x[key] for k, x in found.items()}, roots)
    coulomb, exchange, difference = assemble('difference')
    parts = {part: mp.fsum(abs(f)*found[k]['parts'][part] for k, f in evaluations(roots).items())
             for part in next(iter(found.values()))['parts']}
    doubt = mp.fsum(parts.values())
    kind = quotation(difference, doubt+estimate)

    def text(v, digits=4):
        return mp.nstr(1000*v, digits)
    print(f'{label}: error of the diagonal rule {text(difference, 5)} mEh (Coulomb '
          f'{text(coulomb, 5)}, exchange {text(exchange, 5)}), U {text(doubt)} mEh:',
          ', '.join(f'{k} {text(v, 3)}' for k, v in parts.items()))
    print(f'  rho_+ {text(estimate)} mEh, to be added; quote as {kind}')
    changed = {key: assemble(key)[2] for key in ('next', 'outward')}
    print('  with wrong weights:', ', '.join(f'{k} {text(v, 5)} mEh' for k, v in changed.items()))
    if kind == 'unresolved':
        raise Unresolved(label)
    for key, value in changed.items():
        check(abs(value-difference) > 10*(doubt+estimate), f'weights of the {key} site not seen')
    return {'coulomb': coulomb, 'exchange': exchange, 'difference': difference, 'parts': parts,
            'uncertainty': doubt, 'relaxation': estimate, **changed}, kind


# The choice between solutions ---------------------------------------------------------------------

def selected(records, tools):
    """Name, curvature and record of the solution that the stages of part B choose. An escape or S4
    is made on the way, and only the stages see its record, so it is kept here."""
    kept = {}

    class Keeping:
        def __getattr__(self, name):
            return getattr(tools, name)

        def escape(self, anchor):
            kept['escape'] = tools.escape(anchor)
            return kept['escape']

        def fourth(self):
            kept['S4'] = tools.fourth()
            return kept['S4']
    try:
        chosen, curvature = solve.choose(records, Keeping())
    except solve.Unresolved as stage:
        raise Unresolved(f'choice of the solution, stage "{stage}"') from None
    return chosen, curvature, {**records, **kept}[chosen]


def summary_words(record):
    return [record.outcome, *(None if v is None else encode(v) for v in (
        getattr(record, name) for name in solve.Record.NUMBERS))]


def summary_of(words):
    outcome, *numbers = words
    check(type(outcome) is str and len(numbers) == len(solve.Record.NUMBERS), 'summary')
    return solve.Record(outcome, *(None if v is None else decode(v) for v in numbers))


def digest_of(content):
    return hashlib.sha256(canonical(content).encode()).hexdigest()


def file_digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# What a program has used --------------------------------------------------------------------------

class Axis:
    """The nodes of the equal steps of rule (a) for one axis, from the plan alone, and the windows
    of both rules, for the comparison with what a probe says of its own arrays."""

    def __init__(self, job, plan, axis, cut):
        self.stride, self.width = job.stride, mpf(job.width[0])/job.width[1]
        self.cut, self.map = min(cut, job.half), plan.map(axis)
        self.sites = plan.shape[axis]
        self.low = 2*(self.stride*plan.sites[axis][0]-self.cut)
        self.products = 2*self.stride*(self.sites-1)+4*self.cut+1

    def window(self, a, order, exponent):
        """First and last node, in units of a step, for one product."""
        reach = mp.sqrt(exponent)*self.width/self.stride
        middle = mpf(a)/(2*self.stride)
        return int(mp.floor((middle-reach)*order)), int(mp.floor((middle+reach)*order))+1

    def steps(self, rule):
        """Number and ends of the outer nodes, number of the inner ones, count of the roundings."""
        _, order, inner, exponent, _ = rule
        first, last = self.window(self.low, order, exponent)[0], \
            self.window(self.low+self.products-1, order, exponent)[1]
        distances = 2*math.isqrt(inner*inner*exponent)+1
        widest = 0
        for a in range(min(2*self.stride, self.products)):  # then the windows repeat
            low, high = self.window(self.low+a, order, exponent)
            widest = max(widest, high-low+1)
        return first, last, distances, 2*max(widest, distances)+8*exponent+16

    def densities(self, rule):
        """du/dx at the outer nodes in floating point."""
        first, last, *_ = self.steps(rule)
        centers, cores = ([float(v) for v in x] for x in (self.map.centers, self.map.cores))
        spacing, offset, strength = (float(v) for v in (
            self.map.spacing, self.map.offset, self.map.strength))

        def at(x):
            return x/spacing-offset+math.fsum(math.asinh((x-c)/d) for c, d in zip(
                centers, cores))/strength
        result, x = [], 0.
        low, high = -1., 1.
        while at(low) > first/rule[1]:
            low *= 2
        x = low
        for p in range(first, last+1):  # u grows with x, so each search starts at the last place
            target, below, high = p/rule[1], x, x+1
            while at(high) < target:
                high = 2*high-below
            for _ in range(200):
                step = (target-at(x))/self.map.rough(x)
                x = min(max(x+step, below), high)
                if abs(step) <= 2e-15*max(1., abs(x)):
                    break
            else:
                raise AssertionError('place of a node')
            result.append(self.map.rough(x))
        return result

    def panels(self, rule):
        """The count of the roundings of rule (b)."""
        _, order, inner, exponent, _ = rule
        per_site = 2*self.stride
        extent = 2*self.width*mp.sqrt(exponent)
        margin = 1+int(mp.ceil(2*extent/per_site))
        most = self.low+self.products-1
        begin = -((-self.low+per_site)*2//per_site)-margin
        end = (most+per_site)*2//per_site+margin
        nodes = [t for t, _ in one.legendre(order)]
        overlaps = 0
        for k in range(begin, end):
            for t in nodes:
                y = (2*k+1+t)*per_site/4-self.low
                low, high = max(int(mp.ceil(y-extent)), 0), \
                    min(int(mp.floor(y+extent)), self.products-1)
                overlaps += max(high-low+1, 0)
        overlaps = overlaps//self.products+2*order
        return overlaps+max(overlaps, 2*int(mp.ceil(mp.sqrt(exponent)))*inner)+8*exponent+16


def whole_sum(parts, number):
    """The terms that several processes have added: each exactly once."""
    check(sorted(itertools.chain(*parts)) == list(range(number)), 'terms of the parts')


def pairs_of_sum(axes, square, even):
    """How many pairs (m, m') with |m - m'|^2 <= square an open sum has: m_x, m_y >= 0 if even."""
    reach = math.isqrt(square)

    def line(axis, half):
        count = (axis.products+1)//2
        first = count//2 if half else 0
        return {d: max(0, min(count, count-d)-max(first, -d)) for d in range(-reach, reach+1)}
    x, y, z = (line(axis, even and s < 2) for s, axis in enumerate(axes))
    return sum(x[i]*y[j]*z[k] for i, j, k in itertools.product(x, y, z)
               if i*i+j*j+k*k <= square)


# Small sets with complete integrals --------------------------------------------------------------

def axis_pair(i, j):
    return min(i, j)+max(i, j)*(max(i, j)+1)//2


class Boxed:
    """Complete integrals of the functions of a small set from those of its axes. `sides[s][q]` is
    a matrix over the pairs i <= j of the functions of the axis s, for the term q."""

    def __init__(self, shape, weights, sides):
        self.shape, self.weights, self.sides = shape, weights, sides
        nx, ny, nz = shape
        self.place = [(i % nx, i//nx % ny, i//(nx*ny)) for i in range(nx*ny*nz)]
        # The pair of every two functions as three pairs of the axes.
        self.pair = [[tuple(map(axis_pair, a, b)) for b in self.place] for a in self.place]

    def potential(self, density, size=lambda m, q, s: m):
        """The integrals of a density with the products of pairs of the three axes. `size` changes
        the matrices, for the sum of absolute terms."""
        result = {}
        for q, w in enumerate(self.weights):
            part = density
            for s in range(3):
                matrix, new = size(self.sides[s][q], q, s), {}
                for key, v in part.items():
                    for p, m in enumerate(matrix[key[s]]):
                        to = (*key[:s], p, *key[s+1:])
                        new[to] = new.get(to, 0)+m*v
                part = new
            for key, v in part.items():
                result[key] = result.get(key, 0)+w*v
        return result

    def opened(self, vectors, kind, doubts=None):
        """(chi f_b|cd) for each function chi and orbital f_b, their absolute terms and what the
        errors `doubts[s][q]` of the elements can add to them."""
        density = complete.spread(vectors, self.shape, kind)
        absolute = {k: abs(v) for k, v in density.items()}
        potentials = [
            self.potential(density),
            self.potential(absolute, lambda m, q, s: [[abs(v) for v in row] for row in m])]
        if doubts is not None:
            potentials.append(self.potential(absolute, lambda m, q, s: [
                [abs(v)+doubts[s][q] for v in row] for row in m]))

        def values(potential, x):
            return [mp.fsum(v*potential[self.pair[i][j]] for j, v in enumerate(x))
                    for i in range(len(self.place))]
        result = []
        for x in vectors:
            some = [values(p, x if k == 0 else list(map(abs, x)))
                    for k, p in enumerate(potentials)]
            if doubts is not None:
                some[2] = [a-b for a, b in zip(some[2], some[1])]
            result.append(some)
        return result

    def table(self):
        """All integrals (ij|kl) as rows over the pairs of functions."""
        number = {}
        for i, j in upper(len(self.place)):
            number.setdefault(self.pair[i][j], len(number))
        rows = [None]*len(number)
        for key, k in number.items():
            found = self.potential({key: mpf(1)})
            rows[k] = [found[other] for other in number]
        return [[number[p] for p in line] for line in self.pair], rows


class Whole(Model):
    """GRH-EQ-002 with the complete integrals, for the dense program."""

    def __init__(self, base, boxed):
        super().__init__(base.repulsion, base.h, base.t, None, 1)
        self.pair, self.rows = boxed.table()
        self.n = len(self.pair)

    def mean(self, density, spin=2):
        """`spin` J - K for the density matrix of one spin."""
        n = range(self.n)
        joined = [mpf(0)]*len(self.rows)
        for i in n:
            for j in n:
                joined[self.pair[i][j]] += density[i][j]
        coulomb = [mp.fdot(row, joined) for row in self.rows]
        result = [[mpf(0)]*self.n for _ in n]
        for i in n:
            for j in range(i+1):
                exchange = mp.fsum(density[k][m]*self.rows[self.pair[i][k]][self.pair[j][m]]
                                   for k in n for m in n)
                result[i][j] = result[j][i] = spin*coulomb[self.pair[i][j]]-exchange
        return result

    def fock(self, c, x):
        if self.kept[0] != c:
            density = [[mp.fsum(y[i]*y[j] for y in c) for j in range(self.n)]
                       for i in range(self.n)]
            self.kept = c, self.mean(density)
        return [a+b for a, b in zip(image(self.h, x), image(self.kept[1], x))]

    kept = None, None

    def parts(self, c):
        """The two-electron part as one number, in the place of the Coulomb part."""
        single = mp.fsum(inner(x, image(self.h, x)) for x in c)
        whole = mp.fsum(inner(x, self.fock(c, x)) for x in c)
        return [self.repulsion, 2*single, mpf(0), whole-single, mpf(0)]


class DenseWhole(Dense):
    """The dense program of part B with the complete integrals."""

    def fock(self, density):
        mean, n = self.model.mean(density), range(self.n)
        f = mp.matrix(self.n)
        for i in n:
            for j in n:
                f[i, j] = self.h[i, j]+mean[i][j]
        return f

    def second_order(self):
        """GRH-EQ-103 with complete integrals: (e_u - e_a) + 4 (au|bw) - (ab|uw) - (aw|bu), over
        occupied and empty orbitals, and these pairs."""
        with mp.workdps(30):
            pair, rows, n = self.model.pair, self.model.rows, range(self.n)
            empty = [[self.vectors[i, k] for i in n] for k in range(self.occupied, self.n)]
            orbitals = [*self.c, *empty]

            def joined(x, y):
                result = [mpf(0)]*len(rows)
                for i in n:
                    for j in n:
                        result[pair[i][j]] += x[i]*y[j]
                return result
            products = {(p, q): joined(orbitals[p], orbitals[q])
                        for p, q in ((q, p) for p, q in upper(self.n))}
            images = {k: [mp.fdot(row, v) for row in rows] for k, v in products.items()
                      if k[1] < self.occupied}

            def integral(p, q, r, s):
                """(pq|rs) with an occupied r."""
                key = max(r, s), min(r, s)
                if key not in images:
                    images[key] = [mp.fdot(row, products[key]) for row in rows]
                return mp.fdot(products[max(p, q), min(p, q)], images[key])
            index = [(a, u) for a in range(self.occupied) for u in range(self.occupied, self.n)]
            h = mp.matrix(len(index))
            for i, (a, u) in enumerate(index):
                for j, (b, w) in enumerate(index[:i+1]):
                    value = 4*integral(a, u, b, w)-integral(u, w, a, b)-integral(a, w, b, u)
                    if a == b and u == w:
                        value += self.levels[u]-self.levels[a]
                    h[i, j] = h[j, i] = value
            return h, [(orbitals[a], orbitals[u]) for a, u in index]

    def curvature(self):
        with mp.workdps(30):
            return list(mp.eigsy(self.second_order()[0], eigvals_only=True))

    def expected(self, orbitals, residual):
        """2 R.(H^-1 R) of GRH-EQ-104 for the residual vectors of these orbitals."""
        h, pairs = self.second_order()
        with mp.workdps(30):  # the frame of the matrix is a rotation of the orbitals
            r = mp.matrix([mp.fsum(inner(a, c)*inner(u, x) for c, x in zip(orbitals, residual))
                           for a, u in pairs])
            y = mp.lu_solve(h, r)
            return 2*mp.fsum(a*b for a, b in zip(r, y))


# The checks --------------------------------------------------------------------------------------

class Relaxed(Complete):
    """The tests of part D with the rules and records of part C of G2."""
    MOLECULES = solve.System.MOLECULES
    # `coarse` and `samples` are processes of their own: for LiH both sizes of rule (a) together
    # took 878 s, the sum of absolute terms and the samples 1001 s. The plan admits 900.
    PIECES = {'steps': (FINE_STEPS,), 'coarse': (STEPS,), 'panels': (PANELS,), 'sizes': (),
              'samples': None}

    def __init__(self, arguments):
        super().__init__(arguments)
        self.records = Records(arguments.records, (
            arguments.probe, arguments.open, arguments.scf, arguments.line, arguments.stored))
        self.known, self.choices, self.used = {}, {}, {}

    @staticmethod
    def needed(group):
        name, *_ = group.split(':')
        return {'registered': ['registration'],
                'rules': ['estimate', 'fields', 'representative', 'quotation', 'records',
                          'choice', 'counts', 'assembly', 'refusals'],
                'small': ['plan', 'open elements'],
                'elements': ['plan', 'open elements'], 'minimum': ['plan', 'minimum'],
                'start': ['start'], 'choice': ['choice'],
                'orbitals': ['plan', 'orbitals'], 'share': ['plan', 'share'],
                'open': ['plan', 'open'],
                # By name: the second run may not depend on what the total itself takes for it.
                'total': ['plan', 'evidence', *(
                    ['second run'] if group == 'total:He:0.28' else []), 'total']}[name]

    DATA = 'elements', 'minimum', 'start', 'choice', 'orbitals', 'share', 'open', 'total'

    def passes(self, group, content):
        check(set(content) == {'parts', 'seconds', 'GiB', 'data'}, 'content')
        check(content['parts'] == self.needed(group), 'parts')
        check((content['data'] is not None) == (group.split(':')[0] in self.DATA), 'data')
        self.resources(content)

    def other(self, probe, commands, arguments=()):
        """The answers of another probe, without their first words."""
        text = self.text+'\n'+'\n'.join(' '.join(map(str, c)) for c in commands)+'\n'
        done = subprocess.run([probe, *arguments], input=text, text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE)
        check(done.returncode == 0, f'probe status {done.returncode}: {done.stderr[:300]}')
        rows = [line.split() for line in done.stdout.splitlines()]
        check(len(rows) == len(commands), 'answers of the probe')
        for command, row in zip(commands, rows, strict=True):
            check(row and row[0] == command[0], f'answer to {command[0]}: {" ".join(row)[:200]}')
        return [row[1:] for row in rows]

    def opened(self, commands):
        rows = self.other(self.arguments.open, commands)
        for command, row in zip(commands, rows, strict=True):
            check('error' not in row, f'{command[0]}: {" ".join(row[-20:])[-300:]}')
        return rows

    def solver(self):
        """The program of part B. Its files are in the folder of the records of this run."""
        with contextlib.redirect_stdout(io.StringIO()):  # it names its seed each time
            return solve.System(self.arguments.scf, 53, self.line, {}, self.arguments.records)

    def planned(self, name, strength):
        """Request and plan of one system. The solver and the open function use the request of
        part B, which names the alignment in another way; its plan must be the same."""
        request = self.system(name, strength)
        return request, self.plan(request, self.good([request.words()])[0])

    def previous(self, groups, panels=False):
        """The evidence of part C of G2, read and tested by its own program from its own records.
        Returned are the name of that run and, with `panels`, the content of those of the set S.
        The name goes into the records of this part, so that one total rests on one run of G2."""
        code = (
            'import argparse, json, sys\n'
            'folder, arguments, groups = sys.argv[1], *map(json.loads, sys.argv[2:4])\n'
            'sys.path.insert(0, folder)\n'
            'import complete_gausslet as c\n'
            'job = c.Complete(argparse.Namespace(**arguments))\n'
            'job.records.open()\n'
            'for group in groups:\n'
            '    job.evidence(group)\n'
            'print(json.dumps([job.records.run, None if sys.argv[4] == "0" else\n'
            '                  job.evidence(*job.panels_key("S", 0), lambda x: x)[0]]))\n')
        arguments = {'probe': self.arguments.probe, 'line': self.line, 'workers': 4,
                     'stored': self.arguments.stored, 'records': self.arguments.previous,
                     'wide': self.arguments.wide}
        done = subprocess.run([sys.executable, '-c', code, str(Path(__file__).resolve().parent),
                               json.dumps(arguments), json.dumps(sorted(groups)), str(int(panels))],
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if done.returncode != 0:
            raise Unresolved(f'evidence of G2: {done.stderr.strip().splitlines()[-1:]}')
        run, content = json.loads(done.stdout)
        check(re.fullmatch('[0-9a-f]{32}', run) is not None, 'run of G2')
        return run, content

    @staticmethod
    def same_plan(row, plan):
        """An answer with a plan against the one that was tested."""
        return vars(complete.Plan(row)) == {
            k: v for k, v in vars(plan).items() if k not in ('alias', 'exact', 'ideal')}

    # What CTest knows -----------------------------------------------------------------------------

    SYSTEMS = {  # integrals, products of orbitals, starts of part B
        'He': ('sum', '00', 'S1,S2'), 'H2': ('sum', '00', 'S1,S2'),
        'Be': ('sum,00,01,11', '00,01,11', 'S1,S2,S3.5,S3.6,S3.7,S3.8,S3.9'),
        'LiH': ('sum,00,01,11', '00,01,11', 'S1,S2,S3')}

    @classmethod
    def groups_of(cls, name, strength):
        """All groups of this part that one total needs, from the plan and in its own words."""
        integrals, products, starts = (x.split(',') for x in cls.SYSTEMS[name])
        halves = (0, 1) if (name, strength) == ('LiH', '0.28') else (0,)
        return {*(f'start:{name}:{strength}:{x}' for x in starts), f'choice:{name}:{strength}',
                f'orbitals:{name}:{strength}',
                *(f'share:{name}:{strength}:{x}:{piece}' for x in integrals
                  for piece in ('steps', 'coarse', 'panels', 'sizes', 'samples')),
                *(f'open:{name}:{strength}:{x}:fine:{half}' for x in products for half in halves),
                *(['open:He:0.28:00:coarse:0'] if (name, strength) == ('He', '0.28') else [])}

    CHECKS = {'registered', 'rules', 'small:D', 'small:G', 'elements', 'minimum:1', 'minimum:2'}

    @staticmethod
    def rules_of(name, strength):
        """The groups of G2 whose records one total needs."""
        axes = (0, 2) if name in ('H2', 'LiH') else (0,)
        return {'small', 'rules', 'rule', *(f'{test}:{which}' for test in (
            'contraction', 'cuts', 'pairs') for which in 'SG'), f'nodes:{name}:{strength}',
            *(f'sample:{name}:{strength}:{axis}' for axis in axes)}

    def registered(self):
        """The generated list of the tests: every group once with its own command, all eight
        totals, and for each of them every producer in the closure of its fixtures."""
        folder = Path(self.arguments.build)
        text = (folder/'CTestTestfile.cmake').read_text('utf-8')
        cache = dict(re.findall(r'^(\w+):\w+=(.*)$', (folder/'CMakeCache.txt').read_text('utf-8'),
                                re.M))

        def on(name):
            return cache.get(name, 'OFF').upper() in ('ON', '1', 'TRUE', 'YES')
        full = on('MAHOQC_ENABLE_LONG_TESTS') and on('MAHOQC_ENABLE_BINARY128') and \
            not on('MAHOQC_ENABLE_SANITIZERS') and cache['CMAKE_BUILD_TYPE'] == 'Release'
        number = self.registration(text, full)
        check(number == (180 if full else 5), f'{number} tests')
        print(f'  {number} tests registered')
        # The same rules must refuse a list with one fault.
        lines = text.splitlines()

        def altered(name, change, family='gausslet-rhf-diagonal'):
            return '\n'.join(change(x) if f'[=[{family}-{name}]=]' in x else x for x in lines)
        faults = [altered('small-g', lambda x: ''),
                  altered('small-g', lambda x: x.replace('"small:G"', '"small:D"'))]
        if full:
            faults += [altered('total-lih-028', lambda x: ''),
                       altered('open-lih-028-01-fine-1', lambda x: x.replace(':1")', ':0")')),
                       altered('open-lih-028-01-fine-1', lambda x: x.replace(
                           'FIXTURES_SETUP "gausslet_diagonal_lih_028"', '')),
                       altered('open-he-028-00-coarse-0', lambda x: ''),
                       altered('start-be-035-s3-7', lambda x: x.replace(
                           'FIXTURES_SETUP "gausslet_diagonal_starts_be_035"', '')),
                       # Tests of G2 whose groups have the names of groups of this part.
                       *(altered(name, lambda x: '', 'gausslet-complete')
                         for name in ('begin', 'rules', 'small'))]
        for k, fault in enumerate(faults):
            check(fault != text and self.outcome(lambda: self.registration(fault, full)) !=
                  'passed', f'fault {k} in the list of the tests accepted')
        self.parts.append('registration')

    def registration(self, text, full):
        """Number of the tests of this part in the generated text, if all are as they should."""
        words = r'"((?:[^"\\]|\\.)*)"'
        tests = {name: re.findall(words, rest) for name, rest in re.findall(
            r'^add_test\(\[=\[(gausslet-[^\]]*)\]=\] (.*)\)$', text, re.M)}
        given = {name: dict(re.findall(r'(\w+) '+words, rest)) for name, rest in re.findall(
            r'^set_tests_properties\(\[=\[(gausslet-[^\]]*)\]=\] PROPERTIES (.*)\)$', text, re.M)}
        own = {name: x for name, x in tests.items() if name.startswith('gausslet-rhf-diagonal-')}
        cases = [(name, strength) for name in self.SYSTEMS for strength in ('0.28', '0.35')]
        want = {'begin', 'registered', 'rules', 'small:D', 'small:G'}
        if full:
            want |= self.CHECKS | {f'total:{name}:{strength}' for name, strength in cases}
            want = want.union(*(self.groups_of(*case) for case in cases))
        groups = {name: x[-1] for name, x in own.items()}
        check(len(groups) == len(want) and set(groups.values()) == want, 'groups of the tests')
        check(len({tuple(x[:-1]) for x in own.values()}) == 1 and
              next(iter(own.values()))[-2] == '--group', 'commands of the tests')
        short = {'begin', 'registered', 'rules', 'small:D', 'small:G'}
        for name, group in groups.items():
            of = given[name]
            check('OPENBLAS_NUM_THREADS=1' in of['ENVIRONMENT'].split(';'), f'{name}: threads')
            check(('long' in of.get('LABELS', '').split(';')) == (group not in short) and
                  (group in short or of.get('TIMEOUT') == '1800'), f'{name}: kind of test')
        needs, makes = ({name: set(of.get(key, '').split(';'))-{''} for name, of in given.items()}
                        for key in ('FIXTURES_REQUIRED', 'FIXTURES_SETUP'))

        def closure(name):
            found, new = set(), {name}
            while new:
                found |= new
                asked = set().union(*(needs.get(x, set()) for x in new))
                new = {x for x, y in makes.items() if y & asked}-found
            return found
        for name, group in groups.items():
            if group.startswith('total:'):
                case = group.split(':')[1:]
                # `begin`, `rules` and others exist in both parts, so a group counts only together
                # with the program that runs it.
                every = {(Path(tests[x][1]).name, tests[x][-1]) for x in closure(name)}
                missing = {(program, x) for program, some in (
                    (Path(__file__).name, {'begin', group} | self.CHECKS | self.groups_of(*case)),
                    (Path(complete.__file__).name, {'begin'} | self.rules_of(*case)))
                    for x in some}-every
                check(not missing, f'{name}: without {sorted(missing)}')
        return len(own)

    # Made-up numbers ------------------------------------------------------------------------------

    def rules(self):
        self.estimates()
        self.finish('estimate')
        self.made_up_fields()
        self.finish('fields')
        self.made_up_orbitals()
        self.finish('representative')
        self.quotations()
        self.finish('quotation')
        self.record_tests()
        self.parts.append('records')
        self.made_up_choices()
        self.parts.append('choice')
        self.made_up_counts()
        self.parts.append('counts')
        self.made_up_totals()
        self.parts.append('assembly')
        self.open_refusals(self.small_request(10), self.given_sum())

    def estimates(self):
        """rho_+ from numbers that differ much, each case with another one as the largest."""
        cases = [((3, 5, 7), 9, Fraction(100)), ((1024, 1, 3), 2, Fraction(4*1028**2, 2)),
                 ((1, 2048, 3), 4, Fraction(2052**2)), ((1, 3, 4096), 8, Fraction(4100**2, 2)),
                 ((0, 0, 3), 16, Fraction(9, 4)), ((3, 0, 0), 1, Fraction(36)),
                 ((0, 3, 0), 4, Fraction(9))]
        for parts, curvature, want in cases:
            found = relaxation(*map(mpf, parts), mpf(curvature))
            within('estimate on made-up numbers', found-mpf(want.numerator)/want.denominator,
                   mpf(2)**-100*want.numerator)
        self.expect('estimate on made-up numbers', len(cases))
        good = [mpf(1), mpf(2), mpf(4), mpf(8)]
        for place in range(4):
            for bad in (None, mpf('nan'), mpf('inf'), mpf(-1)):
                check(relaxation(*good[:place], bad, *good[place+1:]) is None,
                      f'estimate from {bad} in place {place}')
        check(relaxation(*good[:3], mpf(0)) is None, 'estimate with the curvature zero')
        # At the limit 4 (3 + 5 + 7)^2 / l = 4/10^5 in units of 2^-28: this curvature is a binary
        # number, 703125/2^23, so equality occurs. Then the next numbers on both sides.
        parts, equal = [mpf(k)/2**14 for k in (3, 5, 7)], mpf(703125)/2**23
        check(Fraction(4*15**2, 2**28)/exact(equal) == RELAXATION, 'curvature at the limit')
        with mp.workprec(170):
            unit = mpf(2)**-173
            for value, want in (equal, True), (equal+unit, True), (equal-unit, False):
                check(usable(*parts, value) is want, f'use of the relaxation at the limit, {want}')
        # The case of the review: a number below the limit whose estimate is rounded above it.
        residual = mp.ldexp(mpf(15151694165116484807529913109484950378340005483291), -169)
        with mp.workprec(170):
            check(usable(residual, mpf(0), mpf(0), mpf(41)) and
                  exact(relaxation(residual, 0, 0, mpf(41))) > RELAXATION, 'rounded estimate')
        for place in range(4):
            for bad in (None, mpf('nan'), mpf('inf'), mpf(-1)):
                small = [mpf(1)/2**20]*3+[mpf(1)]
                small[place] = bad
                check(not usable(*small), f'use of {bad} in place {place}')
        check(usable(mpf(0), mpf(0), mpf(0), mpf(1)), 'relaxation zero')
        # Decimal limits: the binary numbers next to them on both sides, in both signs, those with
        # more bits than this program uses too.
        for limit, bits in itertools.product((RESIDUAL, ROUNDING), (53, 400)):
            with mp.workprec(bits):
                near = mpf(limit.numerator)/limit.denominator
                step = mp.ldexp(mpf(1), int(mp.frexp(near)[1])-bits)
                less = near if exact(near) < limit else near-step
                more = less+step
                values = less, -less, more, -more
            check(exact(less) < limit < exact(more), 'numbers around a decimal limit')
            for value, want in (*zip(values, ('passed', 'passed', 'made up', 'made up')),
                                (mpf('nan'), 'made up'), (None, 'made up')):
                got = self.outcome(lambda: decimal('made up', value, limit))
                check(got == want, f'decimal limit and {value}: {got}')
        check(exact(solve.TAU) != Fraction(1, 10**6), 'the threshold of the solver is binary')

    def made_up_fields(self):
        """delta for two orbitals of four functions, with integrals that all differ, by an own
        loop over fractions."""
        root = Fraction(1, 2)
        orbitals = [[root]*4, [root, -root, root, -root]]
        pairs = upper(2)
        whole = {(c, d): [[Fraction((-1)**(i+b)*(2**(3*i+b)+7*c+31*d), 64) for i in range(4)]
                          for b in range(2)] for c, d in pairs}
        rule = [[Fraction(5*i+11*a-3, 8) for i in range(4)] for a in range(2)]

        def binary(x):
            return [[mpf(v.numerator)/v.denominator for v in y] for y in x]
        found = change_of_residual(binary(orbitals), {k: binary(v) for k, v in whole.items()},
                                   binary(rule))
        for a in range(2):
            field = [2*sum(whole[b, b][a][i] for b in range(2)) -
                     sum(whole[min(a, b), max(a, b)][b][i] for b in range(2))-rule[a][i]
                     for i in range(4)]
            for i in range(4):  # the empty space has two vectors
                want = sum(field[j]*(Fraction(i == j)-sum(c[i]*c[j] for c in orbitals))
                           for j in range(4))
                within('change of the residual on made-up numbers',
                       found[a][i]-mpf(want.numerator)/want.denominator, mpf(2)**-100)
        self.expect('change of the residual on made-up numbers', 8)
        size = norm([[mpf(3), mpf(0)], [mpf(0), mpf(4)]])
        within('norm of a collection', size-5, mpf(2)**-100)
        self.expect('norm of a collection', 1)

    def made_up_orbitals(self):
        """The representative of two vectors that are neither even nor orthonormal."""
        shape = 3, 5, 2
        columns = [self.vector(30, 3) for _ in range(2)]
        found = representative(columns, shape)
        check(all(is_even(x, shape) for x in found), 'mirror images')
        check(not any(is_even(x, shape) for x in columns), 'made-up vectors are even')
        for change in (1, 6):  # on the plane x = 0, then on y = 0, by one unit in the last place
            other = found[0][:]
            other[change] *= 1+mpf(2)**-52
            check(not is_even(other, shape), 'one changed element not seen')
        within('orthonormality of the representative', defect(found), mpf(2)**-50)
        # The space is that of the even parts.
        even = [[mp.fsum(x[a+3*(b+5*k)] for a in (i, 2-i) for b in (j, 4-j))/4
                 for k in range(2) for j in range(5) for i in range(3)] for x in columns]
        for x in even:
            within('space of the representative', norm(outside(found, [x])), mpf(2)**-50*norm([x]))
        within('first vector of the representative', norm([
            [a-b/norm(even[:1]) for a, b in zip(found[0], even[0])]]), mpf(2)**-50)
        self.expect('orthonormality of the representative', 1)
        self.expect('space of the representative', 2)
        self.expect('first vector of the representative', 1)
        for x, want in ((mpf(1)/4, mpf(3)/2), mpf(21)/16), ((mpf(3)/4, mpf(1)/4), mpf(3)/4):
            within('defect of a made-up pair', defect([[mpf(1), mpf(0)], x])-want, mpf(2)**-100)
        self.expect('defect of a made-up pair', 2)

    def quotations(self):
        """The rules of the quotation with estimates that differ much from U."""
        m = mpf('1e-3')

        def made(roots, difference, doubt, **changes):
            keys = evaluations(roots)
            count = sum(map(abs, keys.values()))
            # The total is `difference`, and all parts together are `doubt`.
            return {k: {'digest': 7, 'difference': difference if k == 'sum' and roots == 1 else
                        (difference/2 if k == 'sum' else mpf(0)),
                        'parts': {'a': doubt/count/4, 'b': 3*doubt/count/4},
                        'next': 3*m*(k == 'sum'), 'outward': 9*m*(k == 'sum'), **changes}
                    for k in keys}

        def judged(roots, difference, doubt, norms, **changes):
            result = []
            end = self.outcome(lambda: result.append(measured('made up', made(
                roots, difference, doubt, **changes), roots, norms)))
            if end != 'passed':
                return end
            (values, kind), = result
            for name, own in ('difference', difference), ('uncertainty', doubt), (
                    'relaxation', 4*mp.fsum(norms[:3])**2/norms[3]):
                within('results on made-up numbers', values[name]-own, mpf(2)**-100)
            for name, own in ('next', 3*m), ('outward', 9*m):
                within('results on made-up numbers', values[name]-own*(1+(roots == 2)),
                       mpf(2)**-100)
            return kind

        def norms(estimate):
            """Four numbers with this estimate, the last norm the largest."""
            if estimate is None or not mp.isfinite(estimate):
                return mpf(0), mpf(0), estimate, mpf(1)
            size = mp.sqrt(estimate/8)
            return size/16, 3*size/16, 3*size/4, mpf(1)/2
        small, limit = m/10**6, mpf(4)/10**5
        cases = [
            ((m/10, small, small), 'value'), ((-m/10, small, small), 'value'),
            ((small, small, small), 'upper magnitude'),
            # U or the relaxation alone is above half of the error.
            ((m/100, m/100*mpf('0.6'), small), 'upper magnitude'),
            ((m/100, small, m/100*mpf('0.6')), 'upper magnitude'),
            ((-m/100, m/100*mpf('0.3'), m/100*mpf('0.3')), 'upper magnitude'),
            ((-m/100, m/100*mpf('0.2'), m/100*mpf('0.2')), 'value'),
            # No gate here: a large error is measured like a small one.
            ((m*4, small, small), 'value'), ((small, m/10, small), 'upper magnitude'),
            # The relaxation may not be used.
            ((small, small, limit*(1+mpf(2)**-40)), 'unresolved'),
            ((small, small, limit*(1-mpf(2)**-40)), 'upper magnitude'),
            ((small, small, None), 'unresolved'), ((small, small, mpf('nan')), 'unresolved'),
            ((small, mpf('nan'), small), 'unresolved'), ((mpf('nan'), small, small), 'unresolved'),
            ((small, -small, small/2), 'unresolved')]
        good = 0
        for roots in (1, 2):
            for (difference, doubt, estimate), want in cases:
                got = judged(roots, difference, doubt, norms(estimate))
                good += want != 'unresolved'
                check(got == want, f'{roots} orbitals, {difference}, {doubt}, {estimate}: {got}, '
                      f'not {want}')
            for name in 'next', 'outward':
                got = judged(roots, small, small, norms(small), **{name: mpf(0)})
                check(got == f'weights of the {name} site not seen', f'wrong weights: {got}')
        self.expect('results on made-up numbers', 5*good)
        for changes, want in (({'digest': 8}, 'orbitals of the integrals'),
                              ({'parts': {'b': m}}, 'parts of the uncertainty')):
            found = made(2, small, small)
            found['sum'].update(changes)
            check(self.outcome(lambda: measured('made up', found, 2, norms(small))) == want,
                  f'{want}: accepted')

    def made_up_choices(self):
        """What the choice returns for S1, S2 and an escape; and records of starts and choices that
        belong to something else."""
        energy, small = mpf(-8), mpf('1e-7')

        def made(change=0, outcome='converged', rounding=small):
            return solve.Record(outcome, energy+change, small, small, small, rounding)
        far, half = mpf(1), mpf(1)/2
        apart = {frozenset((a, 'escape')): far for a in ('S1', 'S2')}
        first, lower, further = made(), made(-1), made(-mpf(3)/2, rounding=2*small)
        cases = (
            ({'S1': first, 'S2': first}, solve.Made(), ('S1', half, first)),
            ({'S1': first, 'S2': lower}, solve.Made({'S2': mpf(3)}, {frozenset(('S1', 'S2')): far},
                                                    fourth=made(-1)), ('S2', mpf(3), lower)),
            ({'S1': first, 'S2': first}, solve.Made({'S1': -half, 'escape': mpf(2)}, apart,
                                                    fourth=made(-mpf(3)/2), escape=further),
             ('escape', mpf(2), further)))
        for records, tools, want in cases:
            check(selected(records, tools) == want, f'choice of {want[0]}')
        check(self.outcome(lambda: selected({'S1': first, 'S2': made(outcome='stalled')},
                                            solve.Made())) == 'unresolved', 'choice of nothing')
        name = 'He'
        with tempfile.TemporaryDirectory() as folder:
            # Every use of a record forms the digest of the programs; here one small file is enough.
            kept, self.records = self.records, Records(folder, (self.arguments.stored,))
            place, self.arguments.records = self.arguments.records, folder
            self.records.begin()

            def orbitals(strength, label):
                return self.solver().path(name, strength, label, 'bin')

            def write(group, question, data):
                body = {'parts': self.needed(group), 'seconds': 1., 'GiB': 1., 'data': data}
                self.records.write(*self.record(group, question), body)

            def begun(strength, label, record, content=None):
                orbitals(strength, label).write_bytes(content or f'{strength} {label}'.encode())
                data = {'summary': [record.outcome, 'text', *summary_words(record)[1:]],
                        'orbitals': file_digest(orbitals(strength, label))}
                self.solver().path(name, strength, label).write_text(json.dumps(data['summary']))
                write(*self.start_key(name, strength, label), data)

            def choose(strength, label, record, curvature=half, **changes):
                data = {'chosen': label, 'curvature': encode(curvature),
                        'summary': summary_words(record),
                        'orbitals': file_digest(orbitals(strength, label)), **changes}
                write(*self.choice_key(name, strength, self.starts(name, strength)), data)

            def read(strength='0.35'):
                self.choices.clear()
                return self.outcome(lambda: self.chosen_solution(name, strength))

            def transplanted(group, source, target):
                """A record with another name, as it is or with everything but its question."""
                names = [self.record(f'{group}:{name}:{x}'.replace('/', ':'))[0]
                         for x in (source, target)]
                old = self.records.path(names[1]).read_text()
                self.records.path(names[1]).write_text(self.records.path(names[0]).read_text())
                got = read()
                self.records.path(names[1]).write_text(old)
                return got
            check(read() == 'unresolved', 'choice without starts')
            for strength, shift in ('0.28', -1), ('0.35', 0):
                for label in 'S1', 'S2':
                    begun(strength, label, made(shift))
                check(read(strength) == 'unresolved', 'starts without a choice')
                choose(strength, 'S1', made(shift))
                check(read(strength) == 'passed', 'choice as it is')
            for group, source, target in (('choice', '0.28', '0.35'),
                                          ('start', '0.28:S1', '0.35:S1'),
                                          ('start', '0.35:S1', '0.35:S2')):
                check(transplanted(group, source, target) == 'unresolved',
                      f'{group} of {source} accepted for {target}')
            check(read() == 'passed', 'choice as it was')
            for changes in ({'chosen': 'S3'}, {'curvature': encode(-half)}, {'more': 1},
                            {'summary': summary_words(made(-1))}, {'orbitals': '0'*64},
                            {'summary': summary_words(made(outcome='limit_reached'))}):
                choose('0.35', 'S1', made(), **changes)
                check(read() == 'unresolved', f'choice with {list(changes)} accepted')
            # An escape is no start: its numbers and orbitals are those of the choice.
            orbitals('0.35', 'escape').write_bytes(b'escape')
            choose('0.35', 'escape', further, mpf(2))
            check(read() == 'passed' and self.choices[name, '0.35'][0] == 'escape' and
                  self.choices[name, '0.35'][1].energy == further.energy and
                  self.choices[name, '0.35'][2] == 2, 'escape')
            orbitals('0.35', 'escape').write_bytes(b'another')
            check(read() == 'unresolved', 'another file for the escape')
            choose('0.35', 'S1', made())
            begun('0.35', 'S2', made())  # again, with the same numbers
            check(read() == 'passed', 'the same start again')
            orbitals('0.35', 'S2').write_bytes(b'another')
            check(read() == 'unresolved', 'another file for a start')
            begun('0.35', 'S2', made(mpf(2)**-40))  # a start after the choice
            check(read() == 'unresolved', 'choice between other starts')
            # The file that part B has written beside the orbitals.
            begun('0.35', 'S2', made())
            check(read() == 'passed', 'the first start again')
            summary = self.solver().path(name, '0.35', 'S2')
            summary.write_text(summary.read_text().replace('converged', 'stalled'))
            check(read() == 'unresolved', 'another summary for a start')
            # A solution with orbitals of 18 functions, even but for small changes.
            vector, = representative([self.vector(18, 3)], (3, 3, 2))
            content = struct.pack('<qq18d', 18, 1, *(
                float(v)*(1+(k % 5)*2.**-30) for k, v in enumerate(vector)))
            solution = made(rounding=small/64)
            for label in 'S1', 'S2':
                begun('0.35', label, solution, content)
            choose('0.35', 'S1', solution)
            check(read() == 'passed', 'choice of a solution with orbitals')
            self.changed_orbitals(name, '0.35', write)
            # Another choice with the same orbitals: by its curvature, then by its energy alone.
            for record, curvature in (solution, half*(1+mpf(2)**-40)), (
                    made(mpf(2)**-30, rounding=small/64), half):
                for label in 'S1', 'S2':
                    begun('0.35', label, record, content)
                choose('0.35', 'S1', record, curvature)
                check(read() == 'passed' and self.outcome(lambda: self.kept_orbitals(
                    name, '0.35', SimpleNamespace(shape=(3, 3, 2)))) == 'unresolved',
                    'orbitals of another choice')
            self.records, self.arguments.records = kept, place
            self.choices.clear()

    def changed_orbitals(self, name, strength, write):
        """The record of the orbitals of a made-up solution, with one number changed and signed
        again: what reading it accepts. A residual that is wrong by less than both roundings and
        a kinetic energy cannot be seen here; `total` compares the latter with the integrals."""
        plan = SimpleNamespace(shape=(3, 3, 2))
        _, record, curvature, path, _ = self.chosen_solution(name, strength)
        columns = stored_columns(path.read_bytes())
        c = representative(columns, plan.shape)
        residual, doubt = record.residual, record.residual_rounding
        right = {'kinetic': mpf(2), 'coulomb': mpf(3), 'exchange': mpf(-1), 'residual': residual,
                 'doubt': doubt, 'curvature': curvature}

        def content(change, c, factor=2):
            numbers = {**right, **change}
            return {'orbitals': text_of(c), 'mean': text_of([[factor*v for v in x] for x in c]),
                    'numbers': [encode(numbers[k]) for k in self.NUMBERS]}

        def ends(change, c=c, factor=2):
            write(*self.orbitals_key(name, strength), content(change, c, factor))
            self.known.clear()
            return self.outcome(lambda: self.kept_orbitals(name, strength, plan))
        unit, near = mpf(2)**-30, 2*doubt
        accepted = {}, {'residual': residual+near*(1-unit)}, {'residual': residual-near*(1-unit)}, \
            {'doubt': doubt*(1+mpf(2)**-21)}, {'doubt': doubt*(1-mpf(2)**-21)}
        refused = (
            {'curvature': curvature*mpf('0.28')}, {'curvature': curvature*(1+mpf(2)**-90)},
            {'residual': residual/2}, {'residual': 2*residual}, {'residual': mpf(0)},
            {'residual': residual+near*(1+unit)}, {'residual': residual-near*(1+unit)},
            {'residual': -residual}, {'doubt': doubt/2}, {'doubt': 2*doubt}, {'doubt': mpf(0)},
            {'doubt': doubt*(1+mpf(2)**-19)}, {'doubt': doubt*(1-mpf(2)**-19)},
            {'residual': doubt, 'doubt': residual}, {'coulomb': 3*(1+unit)},
            {'exchange': -1-unit}, {'kinetic': mpf(-2)})
        for changes, want in (accepted, 'passed'), (refused, 'unresolved'):
            for change in changes:
                got = ends(change)
                check(got == want, f'orbitals with another {list(change)}: {got}')
        # The orbitals of a solution that is nearly the same are even and orthonormal too.
        other = representative([[v*(1+k//9*unit) for k, v in enumerate(x)] for x in columns],
                               plan.shape)
        check(other != c and ends({}, other) == 'unresolved', 'orbitals of another solution')
        check(ends({}, factor=2+unit) == 'unresolved', 'another mean field')
        # A residual as small as its rounding: here only the sign tells that a number is wrong.
        low = solve.Record('converged', record.energy, doubt, doubt, doubt, doubt)
        for value, want in (doubt/2, 'passed'), (-doubt/2, 'signs of the residual and of its '
                                                 'rounding'):
            got = self.outcome(lambda: self.orbital_content(content(
                {'residual': value}, c), name, plan, (None, low, curvature, path, None)))
            check(got == want, f'residual {value}: {got}')
        check(ends({}) == 'passed', 'orbitals as they were')
        self.known.clear()

    def made_up_counts(self):
        """The number of pairs of an open sum by a direct count, the terms of several parts, and
        the sizes of the plan once more."""
        coarse, fine = ('steps', 12, 3, 45, 25), ('steps', 20, 5, 52, 25)
        check((RULE, COARSE, PAIRS) == ((fine, 80), (coarse, 60), 144) and self.PIECES == {
            'steps': (fine,), 'coarse': (coarse,), 'panels': (('panels', 12, 10, 64, 45),),
            'sizes': (), 'samples': None}, 'sizes of the plan')
        for sizes, square, even in ((3, 5, 4), 5, 0), ((3, 5, 4), 5, 1), ((7, 3, 2), 11, 1):
            axes = [SimpleNamespace(products=2*n-1) for n in sizes]
            spans = [range(n) for n in sizes]
            first = [n//2 if even and s < 2 else 0 for s, n in enumerate(sizes)]
            count = sum(sum((a-b)**2 for a, b in zip(x, y)) <= square and
                        all(a >= f for a, f in zip(x, first))
                        for x in itertools.product(*spans) for y in itertools.product(*spans))
            check(pairs_of_sum(axes, square, even) == count, f'pairs for {sizes}')
        for parts, want in (([[0, 2, 4], [1, 3]], True), ([[0, 1, 2, 3, 4]], True),
                            ([[0, 2, 4], [0, 2, 4]], False), ([[0, 2, 4]], False),
                            ([[0, 2, 4], [1, 3, 5]], False), ([[0, 2, 4], [1, 3, 3]], False),
                            ([[1, 2, 3, 4]], False)):
            check((self.outcome(lambda: whole_sum(parts, 5)) == 'passed') is want, f'terms {parts}')

    def made_up_totals(self):
        """The complete assembly in `total` on made-up evidence, for one orbital with a second run
        and for two orbitals, once with two parts of each potential. The model has a diagonal
        interaction and complete integrals that differ from it by two products of matrices, so all
        identities hold and the results are known. The numbers differ much in size, and the
        results are formed here in another way."""
        request, given = self.small_request(10), self.given_sum()
        plan = self.plan(request, self.good([request.words(), given])[1], given)
        self.parts.remove('plan')  # it is no part of this test
        for name, strength in ('He', '0.28'), ('Be', '0.35'), ('LiH', '0.28'):
            made = MadeUp(self, plan, name, strength)
            want, kind = made.expected()
            for doubtful, quoted in (False, kind), (True, 'upper magnitude'):
                if doubtful:  # the largest part of U ten times the error
                    made.doubt(want)
                    want, _ = made.expected()
                data, end = made.total()
                check(end == 'passed', f'assembly for {name}: {end}')
                check(data['quotation'] == quoted, f'{name}: {data["quotation"]}, not {quoted}')
                check(set(data) == {'quotation', *want}, 'results of the assembly')
                for key, own in want.items():
                    pairs = [(decode(data[key][k]), own[k]) for k in own] if key == 'parts' else \
                        [(decode(data[key]), own)]
                    for value, other in pairs:
                        check(abs(value/other-1) < mpf(2)**-36, f'{name}: {key} '
                              f'{mp.nstr(value, 12)} in place of {mp.nstr(other, 12)}')
            for label, fault in made.faults():
                made = MadeUp(self, plan, name, strength)
                fault(made)
                _, end = made.total()
                check(end == label, f'{name}: {end} in place of {label}')

    def record_tests(self):
        """Data of a test that has not passed are no evidence here either."""
        with tempfile.TemporaryDirectory() as folder:
            # Every use of a record forms the digest of the programs; here one small file is enough.
            kept, self.records = self.records, Records(folder, (self.arguments.stored,))
            parts = self.parts[:]
            self.records.begin()
            group, question = 'open:made-up', {'question': 1}

            def perform(work):
                self.open = lambda _: work()
                self.parts = []
                return self.outcome(lambda: self.perform(group, time.monotonic()))

            def good():
                self.parts = self.needed(group)
                return question, [1]

            def fault():
                raise AssertionError('fault')

            def read():
                return self.outcome(lambda: self.evidence(group, question, lambda data: check(
                    data == [1], 'data')))
            check(read() == 'unresolved', 'record without a test')
            check((perform(good), read()) == ('passed', 'passed'), 'record of a test')
            check((perform(fault), read()) == ('fault', 'unresolved'), 'record of a failed test')
            for name in ('start:x', 'choice:x', 'orbitals:x', 'share:x', 'open:x', 'elements',
                         'minimum:1', 'total:He:0.28', 'total:He:0.35', 'small:D', 'rules',
                         'registered'):
                content = {'parts': self.needed(name), 'seconds': 1., 'GiB': 1., 'data': None}
                has = name not in ('small:D', 'rules', 'registered')
                for data, want in ((None, not has), ([1], has)):
                    got = self.outcome(lambda: self.passes(name, {**content, 'data': data}))
                    check((got == 'passed') is want, f'record of {name} with {data}: {got}')
                right = [1] if has else None
                for change in {'parts': content['parts'][1:]}, {'GiB': 2.1}, {'more': 1}:
                    got = self.outcome(lambda: self.passes(name, {
                        **content, 'data': right, **change}))
                    check(got != 'passed', f'record of {name} with {change} accepted')
            del self.open
            check('second run' in self.needed('total:He:0.28') and not any(
                'second run' in self.needed(f'total:{x}') for x in ('He:0.35', 'H2:0.28')),
                'second run of He at 0.28')
            # A failure before the test begins, here a program that is missing, leaves none either.
            values = {**vars(self.arguments), 'records': folder, 'probe': f'{folder}/missing'}
            command = [sys.executable, str(Path(__file__).resolve()), values.pop('probe')]
            for word in 'open', 'scf', 'line', 'stored', 'records', 'previous', 'build', 'wide':
                command += [f'--{word}', str(values[word])]
            for group, name in (('small:D', 'passed-small-D'), ('begin', 'run')):
                self.records.path(name).write_text('{}')
                done = subprocess.run([*command, '--group', group], stdout=subprocess.PIPE,
                                      stderr=subprocess.PIPE, text=True)
                check(done.returncode == 1 and 'FileNotFoundError' in done.stderr and
                      not self.records.path(name).exists(), f'old record of {group}')
            self.records, self.parts = kept, parts

    # The open function on 18 functions ------------------------------------------------------------

    @staticmethod
    def open_words(pair, cut, even, rule, square=PAIRS, part=(1, 0)):
        """`part`: the number of parts of the sum over the terms, and which one."""
        return ['open', *pair, cut, square, even, *rule[1:], *part]

    def settings(self, plan, command):
        """What an answer to `open` must say of itself, by the plan and the request."""
        _, _, _, cut, square, even, *rule, parts, part = command
        cut, square, even, parts, part = map(int, (cut, square, even, parts, part))
        rule = 'steps', *map(int, rule)
        key = repr((cut, square, even, rule, parts, part, plan.sites, plan.sets, plan.maps,
                    plan.exponents, plan.weights))
        if key not in self.used:
            axes = [Axis(self, plan, s, cut) for s in range(3)]
            lines, densities = [], []
            for s in plan.distinct:
                x = axes[s]
                first, last, distances, roundings = x.steps(rule)
                lines.append(((x.products, x.cut, x.sites*(2*x.cut+1), last-first+1), first, last,
                              (distances, roundings)))
                densities.append(x.densities(rule))
            terms = []
            for q in range(part, len(plan.exponents), parts):
                limit = float(mp.sqrt(2*plan.exponents[q]))*rule[4]/100
                # A density next to the switch may fall on either side.
                terms.append((q, plan.exponents[q], plan.weights[q], [
                    (sum(d < limit*(1-1e-10) for d in some), sum(d < limit*(1+1e-10) for d in some))
                    for some in densities]))
            self.used[key] = rule, lines, terms, pairs_of_sum(axes, square, even), square
        return self.used[key]

    def open_answer(self, row, command, plan, columns):
        """The answer to `open`, every word in its place: what was used against the own numbers,
        the vectors (chi f_b|cd) for each b, the integrals (ab|cd) for a <= b, the times and the
        visited terms."""
        words = iter(row)

        def name(want):
            word = next(words, None)
            check(word == want, f'{str(word)[:40]} in place of {want}')

        def whole():
            word = next(words, '')
            check(re.fullmatch('[0-9]+', word) is not None, f'count {word[:40]}')
            return int(word)

        def number():
            word = next(words, '')
            check(re.fullmatch('-?[01]+p-?[0-9]+', word) is not None, f'number {word[:40]}')
            return decode(word)
        rule, lines, terms, pairs, square = self.settings(plan, command)
        times, visited = {}, []

        def lap(want):
            name(f'ms-{want}')
            times[want] = whole()
        name('precision')
        check((whole(), whole()) == (53, int(self.arguments.wide)), 'arithmetic')
        name('pairs')
        check(whole() == square, 'cut of the pairs')
        lap('density')
        for sizes, first, last, others in lines:
            name('axis')
            check(tuple(whole() for _ in range(4)) == sizes, 'sizes of an axis')
            for node in first, last:
                check(abs(number()*rule[1]-node) < mpf(2)**-40, 'ends of the nodes')
            check((whole(), whole()) == others, 'inner nodes and roundings')
        for q, exponent, weight, sharp in terms:
            name('term')
            visited.append(whole())
            check(visited[-1] == q and number() == exponent and number() == weight,
                  'term of the sum')
            for least, most in sharp:
                check(least <= whole() <= most, 'sharp nodes of a term')
        lap('potential')
        vectors, functions = [], math.prod(plan.shape)
        for _ in range(columns):
            name('open')
            check(whole() == pairs, 'pairs of an open sum')
            check(whole() == functions, 'functions of an open vector')
            vectors.append([number() for _ in range(functions)])
        lap('open')
        integrals = {}
        for pair in upper(columns):
            name('integral')
            integrals[pair] = number()
        lap('integrals')
        check(next(words, None) is None, 'words after the answer')
        return vectors, integrals, times, visited

    def contracted(self, label, orbitals, vectors, integrals):
        """The relation of GRH-EQ-109 for one potential: the open vectors, contracted with the
        orbitals here, against the integrals of the same rule."""
        for a, x in enumerate(orbitals):
            for b, y in enumerate(vectors):  # without lists of all products, for the memory
                check(len(x) == len(y), 'functions of an open vector')
                size = mp.fdot((abs(v), abs(w)) for v, w in zip(x, y))
                within(f'{label}: open function contracted with an orbital',
                       mp.fdot(zip(x, y))-integrals[min(a, b), max(a, b)], SAMPLED*size)
        self.expect(f'{label}: open function contracted with an orbital', len(orbitals)**2)

    def small(self, name):
        """The default tests. Every element, one cut, against products of the integrals of the axes
        by the same rule. D has equal axes x and y, and even orbitals are folded; on G no two axes
        are alike, and a sum of five terms is divided in three and in two, so that no part has as
        many terms as the first one. Pairs that a shorter cut leaves out are the same in the open
        vectors and in the density."""
        sites = (-1, 1), (-1, 0), (-1, 2)
        request = self.small_request(10) if name == 'D' else self.small_set('G', sites)
        given = self.given_sum()
        if name == 'G':
            exponents, weights = given[2:2+given[1]], given[3+given[1]:]
            given = ['sum', 5, *exponents[:5], 5, *weights[:5]]
        rows = self.good([request.words(), given, *(
            self.axis_words(axis, SMALL_CUT, STEPS) for axis in range(3))])
        plan = self.plan(request, rows[1], given)
        shape, n, count = plan.shape, math.prod(plan.shape), 0
        check((shape, len(plan.weights)) == {
            'D': ([3, 3, 2], 6), 'G': ([3, 2, 4], 5)}[name], 'shape of a small set')
        mp.prec = 170
        sides = [self.axis_integrals(rows[2+s], len(plan.weights), m)
                 for s, m in enumerate(shape)]
        divisions = (1,) if name == 'D' else (3, 2)
        vectors = [self.vector(n, 3) for _ in range(2)]
        commands, cases = [request.words(), given], []
        for some, folded in ((vectors, 0), (representative(vectors, shape), 1))[
                :2 if name == 'D' else 1]:
            commands.append(self.give(some))
            for pair in upper(2) if name == 'D' else [(0, 1)]:
                for parts in divisions:
                    for k in range(parts):
                        boxed = Boxed(shape, [w if q % parts == k else mpf(0)
                                              for q, w in enumerate(plan.weights)], sides)
                        cases.append((len(commands), some, folded, pair, parts, boxed))
                        commands.append(self.open_words(pair, SMALL_CUT, folded, STEPS,
                                                        part=(parts, k)))
            cases.append((len(commands), some, folded, None, None, None))
            commands.append(self.open_words((0, 1), SMALL_CUT, folded, STEPS, 9))
        answers = self.opened(commands)
        check(answers[1] == rows[1], 'plan of the open function')
        added, terms = {}, {}  # by the division: (01|01) and the visited terms
        for place, some, folded, pair, parts, boxed in cases:
            found, integrals, _, visited = self.open_answer(answers[place], commands[place], plan,
                                                            2)
            self.contracted('small', some, found, integrals)
            if pair is None:
                for parts in divisions:
                    whole_sum(terms[folded, parts], len(plan.weights))
                    check(abs(integrals[0, 1]/mp.fsum(added[folded, parts])-1) > mpf(2)**-10,
                          'no pair left out')
                continue
            if pair == (0, 1):
                added.setdefault((folded, parts), []).append(integrals[0, 1])
                terms.setdefault((folded, parts), []).append(visited)
            for value, (want, size) in zip(found, boxed.opened(some, pair), strict=True):
                for v, w, s in zip(value, want, size, strict=True):
                    # The sum over amplitudes has larger terms than that over functions.
                    within('small: open function against products of axes', v-w,
                           STORED*(s+max(size)))
                    count += 1
        check(count == {'D': 6*2*18, 'G': (3+2)*2*24}[name], 'elements of a small set')
        self.expect('small: open function against products of axes', count)
        self.changed_answers(answers[-1], commands[-1], plan)
        self.finish('open elements')

    def changed_answers(self, row, command, plan):
        """An answer that does not say what was asked, or not once, is refused."""
        def ends(words, asked=command):
            return self.outcome(lambda: self.open_answer(words, asked, plan, 2))

        def put(place, *words, gone=1):
            return [*row[:place], *words, *row[place+gone:]]
        check(ends(row) == 'passed', 'an answer as it is')
        first = {word: row.index(word) for word in (
            'precision', 'pairs', 'axis', 'term', 'open', 'integral', 'ms-density', 'ms-open')}
        second, term = row.index('term', first['term']+1), row[first['term']:]
        term = term[:second-first['term']]
        faults = {
            'time twice': [*row, *row[-2:]], 'time negative': put(len(row)-1, '-5'),
            'time in front': put(first['ms-density'], 'ms-density', '-99', 'ms-density'),
            'later time in front': put(first['ms-density'], 'ms-open', '-99', 'ms-density'),
            'term lost': put(first['term'], gone=second-first['term']),
            'term twice': put(first['term'], *term, *term, gone=len(term)),
            'number of a term': put(first['term']+1, '1'),
            'exponent of a term': put(first['term']+2, row[second+2]),
            'weight of a term': put(first['term']+3, row[second+3]),
            'cut short': row[:-2], 'integral lost': put(first['integral'], gone=2),
            'vector lost': put(first['open'], gone=3+math.prod(plan.shape))}
        for label, place in (('arithmetic', first['precision']+1),
                             ('wide arithmetic', first['precision']+2),
                             ('cut of the pairs', first['pairs']+1),
                             *((f'number {k} of an axis', first['axis']+k) for k in (1, 2, 3, 4, 7,
                                                                                      8)),
                             ('pairs of a sum', first['open']+1),
                             ('sharp nodes', second-1)):
            faults[label] = put(place, str(int(row[place])+(1 if label != 'sharp nodes' else 2)))
        faults['first node'] = put(first['axis']+5, row[first['axis']+6])
        for label, words in faults.items():
            check(ends(words) != 'passed', f'changed answer accepted: {label}')
        # The answer to another question: each number of the request alone.
        for place in range(3, len(command)-2):
            other = [*command]
            other[place] = 1-int(command[place]) if place == 5 else int(command[place])*64+1
            check(ends(row, other) != 'passed', f'accepted for word {place} changed')
        check(ends(row, [*command[:-2], 2, 0]) != 'passed', 'accepted for a part of the sum')

    def open_refusals(self, request, given):
        """Folding needs even axes; orbitals of another plan are refused, also of an equal one."""
        give, good = self.give([self.vector(18, 3)]), self.open_words((0, 0), 1, 0, STEPS)
        rows = self.other(self.arguments.open, [
            request.words(), good, give, given, good, self.small_set('G').words(),
            self.give([[mpf(1)]*27]), self.open_words((0, 0), 1, 1, STEPS), request.words(), good,
            give, good, self.open_words((0, 1), 1, 0, STEPS), request.words(), good])
        for place, text in ((1, 'No orbitals of this plan'), (4, 'No orbitals of this plan'),
                            (7, 'Axes are not symmetric'), (9, 'No orbitals of this plan'),
                            (12, 'No orbitals of this plan'), (14, 'No orbitals of this plan')):
            check(text in ' '.join(rows[place]), f'accepted: {rows[place][:3]}')
        check('error' not in rows[11], 'orbitals of the present plan refused')
        self.parts.append('refusals')

    # Panels of G2 ---------------------------------------------------------------------------------

    def panel_box(self, sites=((-1, 1), (-1, 1), (0, 1))):
        """The set D with 95 terms, or one with other sites on the same maps, and the four-index
        panels that G2 has for the axis of the set S."""
        request = self.small_request()
        request.sites = sites
        row = self.good([request.words()])[0]
        plan = self.plan(request, row)
        mp.prec = 170
        run, content = self.previous(['pairs:S'], True)
        other = complete.Plan(content['plan'])
        check(other.maps[0] == plan.maps[0] == plan.maps[2] and
              other.exponents == plan.exponents and other.weights == plan.weights and
              other.sites[0] == (-1, 1) and tuple(plan.sites) == sites, 'panels of another set')
        _, panels, doubts = self.panels_content(content, content['plan'], 95)
        sides = []
        for first, last in sites:
            kept = [axis_pair(first+1+i, first+1+j) for i, j in upper(last-first+1)]
            sides.append([[[m[p][q] for q in kept] for p in kept] for m in panels])
        doubts = [list(map(mpf, doubts))]*3
        return request, row, plan, Boxed(plan.shape, plan.weights, sides), doubts, run

    def against_panels(self, label, boxed, doubts, vectors, pair, found):
        """Every element against the panels, with the limit of item 1 of G2."""
        count = len(vectors)*math.prod(boxed.shape)  # so many have to be made
        for value, (want, _, doubt) in zip(found, boxed.opened(vectors, pair, doubts), strict=True):
            largest = max(map(abs, want))
            for v, w, d in zip(value, want, doubt, strict=True):
                limit = THETA_PAIR*(largest+abs(w))
                within(f'{label}: uncertainty of the panels / a quarter of the limit', d, limit/4)
                within(f'{label}: open function against panels', v-w, limit)
        self.expect(f'{label}: uncertainty of the panels / a quarter of the limit', count)
        self.expect(f'{label}: open function against panels', count)

    def elements(self):
        """Every element on D for the rule and the cut of the measurement, folded: the three
        potentials of two even orbitals. Complete arrays are in `minimum` with two orbitals."""
        request, row, plan, boxed, doubts, run = self.panel_box()
        orbitals = representative([self.vector(18, 3) for _ in range(2)], boxed.shape)
        rule, cut = RULE
        commands = [self.open_words(pair, cut, 1, rule) for pair in ((0, 0), (0, 1), (1, 1))]
        rows = self.opened([request.words(), self.give(orbitals), *commands])
        check(rows[0] == row, 'plan of the open function')
        for command, answer in zip(commands, rows[2:], strict=True):
            pair = command[1], command[2]
            found, integrals, _, visited = self.open_answer(answer, command, plan, 2)
            whole_sum([visited], 95)
            self.against_panels('elements', boxed, doubts, orbitals, pair, found)
            self.contracted('elements', orbitals, found, integrals)
        self.finish('open elements')
        return None, {'previous': run}

    def minimum(self, occupied):
        """The estimate against the true relaxation: a converged solution of production and the
        minimum with complete integrals. One orbital on D, where the arrays are folded, also after
        its first update, where the residual counts. Two on six functions with complete arrays; on
        D their closed shell would have an empty level equal to an occupied one."""
        occupied = int(occupied)
        box = self.panel_box(*([] if occupied == 1 else [((0, 1), (0, 0), (-1, 1))]))
        request, _, plan, boxed, _, run = box
        solver, n = self.solver(), math.prod(plan.shape)
        rows = self.other(self.arguments.scf, [request.words(), ['prepare'], ['arrays']], ['53'])
        setup, t = Setup(rows[0], request.charges), Tokens(rows[2])
        sets = [Set(t, setup.shape[setup.sets.index(s)]) for s in range(max(setup.sets)+1)]
        t.end()
        check(setup.shape == plan.shape and setup.exponents == plan.exponents, 'plan of the solver')
        diagonal = Arrays(setup, sets, mpf(0)).model()
        whole = Whole(diagonal, boxed)
        # From s functions alone two orbitals end at a saddle point: both are even in z.
        start = solver.functions((0, 2), (0, 1)) if occupied == 1 else \
            solver.given([self.vector(n, 3) for _ in range(3)])
        head = [request.words(), ['prepare'], ['molecule', 2-2*occupied, 1, 'as-given']]
        outcomes = ('converged', 'limit_reached')[:3-occupied]
        rows = self.other(self.arguments.scf, [*head, *(w for updates, _ in zip((60, 1), outcomes)
                                                        for w in (solver.ask(
            start, mpf(2)**-20, vectors=n, updates=updates), ['orbitals', 'x']))], ['53'])
        found = [(solve.Solved(rows[k]), solver.orbitals_of(rows[k+1]))
                 for k in range(3, len(rows), 2)]
        check(len(found) == {1: 2, 2: 1}[occupied], 'solutions')
        reference = DenseWhole(whole, occupied).solve(
            f'complete, {occupied} orbitals', solve.orthonormal(found[0][1]), mpf(1)/2)
        least = reference.curvature()[0]
        check(least > 0, 'the state with complete integrals is no minimum')
        print(f'  {occupied} orbitals: min F = {mp.nstr(reference.energy, 14)}, smallest curvature '
              f'{mp.nstr(least, 6)} hartree', flush=True)
        for (x, c), outcome in zip(found, outcomes, strict=True):
            check(x.outcome == outcome, f'{outcome}: {x.outcome}')
            c = representative(c, plan.shape) if occupied == 1 else [
                [rounded(v, 53) for v in y] for y in solve.orthonormal(c)]
            self.one_minimum(outcome, c, diagonal, whole, reference, box)
        self.finish('minimum')
        return None, {'previous': run}

    def one_minimum(self, label, c, diagonal, whole, reference, box):
        request, row, plan, boxed, doubts, _ = box
        occupied, n, (rule, cut) = len(c), len(c[0]), RULE
        even = int(occupied == 1)
        if not even:  # complete arrays, for which a shorter cut is enough
            cut = 40
        commands = [self.open_words(pair, cut, even, rule) for pair in upper(occupied)]
        rows = self.opened([request.words(), self.give(c), *commands])
        check(rows[0] == row, 'plan of the open function')
        opened = {}
        for pair, command, answer in zip(upper(occupied), commands, rows[2:], strict=True):
            opened[pair], integrals, _, visited = self.open_answer(answer, command, plan, occupied)
            whole_sum([visited], 95)
            self.against_panels('minimum', boxed, doubts, c, pair, opened[pair])
            self.contracted('minimum', c, opened[pair], integrals)
        # The residuals of both interactions by complete matrices.
        own = [outside(c, [m.fock(c, x) for x in c]) for m in (diagonal, whole)]
        rule_field = [[2*a-b for a, b in zip(diagonal.coulomb(c, x), diagonal.exchange(c, x))]
                      for x in c]
        change = change_of_residual(c, opened, rule_field)
        want = [[b-a for a, b in zip(x, y)] for x, y in zip(*own)]
        within('minimum: change of the residual / its norm',
               norm([[a-b for a, b in zip(x, y)] for x, y in zip(change, want)]),
               norm(want)/2**20)
        curvature = framed(Dense(diagonal, occupied), c).curvature()[0]
        energy, complete_energy = (m.total(m.parts(c)) for m in (diagonal, whole))
        # The error of the rule by the programs of the measurement. The allowance is that of the
        # comparison with panels for the largest integral here, the whole two-electron energy.
        size = 8*THETA_PAIR*whole.parts(c)[3]
        shares = self.good([request.words(), ['prepare'], ['pairs'], self.give(c), *(
            share_words([(kind, cut, PAIRS)], even, [rule])
            for kind in evaluations(occupied))])[4:]
        found = {}
        for kind, answer in zip(evaluations(occupied), shares, strict=True):
            x = self.answer(answer, plan, [(kind, cut, PAIRS)], occupied, even, 1, 0, 'own')
            found[kind] = x['diagonal'][0]-x['complete'][0]
        _, _, error = combine(found, occupied)
        within('minimum: error of the rule against both energies',
               error-(energy-complete_energy), size)
        # The local relaxation twice: with the measured error of the rule, as the estimate is used,
        # and from the dense energies alone, without that error and its allowance.
        rest = energy-reference.energy-error
        direct = complete_energy-reference.energy
        estimate = relaxation(norm(own[0]), mpf(0), norm(change), curvature)
        check(estimate is not None, f'{label}: no estimate')
        # Before the smallest curvature takes the place of the matrix: that of the complete
        # interaction at these orbitals, with the residual by the programs.
        model = framed(DenseWhole(whole, occupied), c).expected(
            c, [[a+b for a, b in zip(x, y)] for x, y in zip(own[0], change)])
        print(f'  {label}: residual {mp.nstr(norm(own[0]), 4)}, change of the residual '
              f'{mp.nstr(norm(change), 4)}, curvature {mp.nstr(curvature, 6)} hartree; error of '
              f'the rule {mp.nstr(1000*error, 6)}, relaxation {mp.nstr(1000*rest, 6)}, from the '
              f'dense energies {mp.nstr(1000*direct, 9)}, to second order '
              f'{mp.nstr(1000*model, 9)}, rho_+ {mp.nstr(1000*estimate, 6)} mEh; allowance '
              f'{mp.nstr(1000*size, 3)} mEh', flush=True)
        check(rest >= -size, f'{label}: negative relaxation')
        check(rest > 16*size, f'{label}: the relaxation is within the allowance')
        within('minimum: relaxation / rho_+', rest, estimate+size)
        # A converged solution lies next to the minimum, one after a single update does not. The
        # limits are parts of the model.
        near = mpf(2)**-16 if label == 'converged' else mpf(2)**-4
        within(f'minimum: relaxation against second order, {label}', rest-model, model*near+size)
        within(f'minimum: difference of the dense energies against second order, {label}',
               direct-model, model*near)
        within('minimum: relaxation / rho_+, dense energies', direct, estimate)
        for name in ('change of the residual / its norm', 'relaxation / rho_+',
                     'relaxation / rho_+, dense energies',
                     'error of the rule against both energies',
                     f'relaxation against second order, {label}',
                     f'difference of the dense energies against second order, {label}'):
            self.expect(f'minimum: {name}', 1)

    # Full size ------------------------------------------------------------------------------------

    def start_key(self, name, strength, label):
        """The question of one start: all commands of the solver but the name of its file."""
        solver = self.solver()
        check(label in solver.STARTS[name], f'{name}: start {label}')
        with contextlib.redirect_stdout(io.StringIO()):
            commands = [*solver.full(solver.MOLECULES[name], strength),
                        *solver.commands(name, label)]
        return f'start:{name}:{strength}:{label}', {
            'system': name, 'strength': strength, 'start': label,
            'commands': [[str(w) for w in c] for c in commands]}

    def start(self, name, strength, label):
        """One start by the program of part B, which tests it and writes two files. The record has
        its summary and a digest of the file with the orbitals."""
        _, key = self.start_key(name, strength, label)
        solver = self.solver()
        solver.system(name, strength, label)
        data = {'summary': json.loads(solver.path(name, strength, label).read_text('utf-8')),
                'orbitals': file_digest(solver.path(name, strength, label, 'bin'))}
        self.start_content(data, name, strength, label)
        self.parts.append('start')
        return key, data

    def start_content(self, data, name, strength, label):
        check(set(data) == {'summary', 'orbitals'}, 'content')
        outcome, _, *numbers = data['summary']
        record = summary_of([outcome, *numbers])
        path = self.solver().path(name, strength, label)
        check(json.loads(path.read_text('utf-8')) == data['summary'], 'file of the summary')
        check(file_digest(self.solver().path(name, strength, label, 'bin')) == data['orbitals'],
              'file of the orbitals')
        return record, data

    def starts(self, name, strength):
        """The solutions of all starts of the plan, with their data."""
        return {label: self.evidence(*self.start_key(name, strength, label), lambda data: (
            self.start_content(data, name, strength, label)))[0]
            for label in self.solver().STARTS[name]}

    @staticmethod
    def choice_key(name, strength, found):
        """The question of the choice: exactly these solutions."""
        return f'choice:{name}:{strength}', {
            'system': name, 'strength': strength,
            'starts': {label: digest_of(data) for label, (_, data) in found.items()}}

    def choice(self, name, strength):
        """The stages of the plan by the program of part B, on the records of this run."""
        found, solver = self.starts(name, strength), self.solver()
        records = {label: record for label, (record, _) in found.items()}
        tools = solve.Tools(solver, name, strength, {
            label: r for label, r in records.items() if r.outcome == 'converged'})
        chosen, curvature, record = selected(records, tools)
        data = {'chosen': chosen, 'curvature': encode(curvature),
                'summary': summary_words(record), 'orbitals': file_digest(tools.files[chosen])}
        print(f'{name} {strength}: {chosen} chosen, E = {mp.nstr(record.energy, 13)}, curvature '
              f'{mp.nstr(curvature, 6)} hartree')
        self.choice_content(data, name, strength, found)
        self.parts.append('choice')
        return self.choice_key(name, strength, found)[1], data

    def choice_content(self, data, name, strength, found):
        """Name, record, curvature, file and digest of the choice. A chosen start has the numbers
        and the orbitals of its own record; an escape has only what the choice says of it."""
        check(set(data) == {'chosen', 'curvature', 'summary', 'orbitals'}, 'content')
        chosen, record = data['chosen'], summary_of(data['summary'])
        curvature = decode(data['curvature'])
        check(chosen in (*found, 'escape'), f'solution {chosen}')
        if chosen in found:
            check(summary_words(found[chosen][0]) == data['summary'] and
                  found[chosen][1]['orbitals'] == data['orbitals'], 'another solution')
        check(record.complete() and record.energy_rounding > 0 and record.residual_rounding > 0,
              'the chosen solution is not complete')
        check(curvature > 0, 'curvature')
        path = self.solver().path(name, strength, chosen, 'bin')
        check(file_digest(path) == data['orbitals'], 'file of the orbitals')
        return chosen, record, curvature, path, digest_of(data)

    def chosen_solution(self, name, strength):
        if (name, strength) not in self.choices:
            found = self.starts(name, strength)
            self.choices[name, strength], _ = self.evidence(
                *self.choice_key(name, strength, found),
                lambda data: self.choice_content(data, name, strength, found))
        return self.choices[name, strength]

    def orbitals_key(self, name, strength):
        """The question of the orbitals: the choice that they come from."""
        chosen, *_, digest = self.chosen_solution(name, strength)
        return f'orbitals:{name}:{strength}', {'system': name, 'strength': strength,
                                               'chosen': chosen, 'choice': digest}

    NUMBERS = ('kinetic', 'coulomb', 'exchange', 'residual', 'doubt', 'curvature')

    def orbitals(self, name, strength):
        """The orbitals of the measurement from the chosen solution of part B, with their energy
        and residual by the same factors, and 2 J c - K c by the diagonal rule."""
        request, plan = self.planned(name, strength)
        solver, (_, key) = self.solver(), self.orbitals_key(name, strength)
        solution = self.chosen_solution(name, strength)
        _, record, curvature, path, _ = solution
        occupied = self.ROOTS[name][0]
        c = representative(stored_columns(path.read_bytes()), plan.shape)
        matrix = solver.matrix_words(c)
        full = solver.full(self.MOLECULES[name], strength)
        rows = solver.good([*full, ['fock', *matrix], ['rounding', *matrix],
                            ['field', *matrix, *matrix]])
        setup = Setup(rows[0], request.charges)
        check(setup.shape == plan.shape and setup.sets == plan.sets and
              setup.exponents == plan.exponents and setup.weights == plan.weights,
              'plan of the solver')
        check(self.opened(full[:1])[0] == self.good([request.words()])[0],
              'maps of the solver and of G2')
        fock = Fock(rows[2], len(c[0]), occupied)
        levels = [[inner(y, x) for y in c] for x in fock.image]
        own = [[v-mp.fsum(e*y[i] for e, y in zip(epsilon, c)) for i, v in enumerate(x)]
               for x, epsilon in zip(fock.image, levels)]
        # All absolute terms of these vectors, for their rounding in the program.
        terms = [[abs(v)+mp.fsum(e*abs(y[i]) for e, y in zip(epsilon, c)) for i, v in enumerate(x)]
                 for x, epsilon in zip(fock.image, [[
                     mp.fdot((abs(a), abs(b)) for a, b in zip(y, x)) for y in c]
                     for x in fock.image])]
        t, rounding = Tokens(rows[3]), []
        while (given := next(t.words, None)) is not None:
            if given != '1':
                raise Unresolved('rounding of the energy or of the residual withheld')
            rounding.append(t.number())
        check(len(rounding) == 2, 'fields of the rounding')
        t, mean = Tokens(rows[4]), []
        for _ in c:
            coulomb, exchange = t.numbers(), t.numbers()
            mean.append([2*a-b for a, b in zip(coulomb, exchange, strict=True)])
        t.end()
        allowed = record.allowance(curvature)
        numbers = (fock.parts[2], fock.parts[3], fock.parts[4], norm(own), rounding[1], curvature)
        data = {'orbitals': text_of(c), 'mean': text_of(rounded_columns(mean)),
                'numbers': [encode(rounded(v, 100)) for v in numbers]}
        # First the record as later tests read it, then what needs the answers of the program.
        self.orbital_content(data, name, plan, solution)
        within('energy of the even orbitals / c(E)', fock.total-record.energy, allowed)
        # The returned norm against that of the returned images; the limit is an own count of the
        # roundings.
        within('returned residual against the own one', norm(own)-fock.norm,
               2*(len(c[0])+2*occupied+8)*self.eps*norm(terms))
        within('rounding of the energy against that of the solution',
               rounding[0]/record.energy_rounding-1, mpf(2)**-20)
        for label in ('energy of the even orbitals / c(E)',
                      'returned residual against the own one',
                      'rounding of the energy against that of the solution'):
            self.expect(label, 1)
        print(f'{name} {strength}: {key["chosen"]}, energy of the even orbitals '
              f'{mp.nstr(fock.total, 14)}, change {mp.nstr(fock.total-record.energy, 3)} of '
              f'{mp.nstr(allowed, 3)} hartree; residual {mp.nstr(norm(own), 4)}, its rounding '
              f'{mp.nstr(rounding[1], 4)}, curvature {mp.nstr(curvature, 6)} hartree')
        self.finish('orbitals')
        return key, data

    def orbital_content(self, data, name, plan, solution):
        """The record of `orbitals` against the chosen solution, the only place of these rules:
        the test that writes the record and every test that reads it come through here. The
        orbitals are formed again from the file of the solution, the curvature is that of the
        choice. The other numbers were measured, so they are compared with the solution and with
        each other: the orbitals are nearly the same, and no number can come from another
        solution or from another place of the answers."""
        _, record, curvature, path, _ = solution
        check(set(data) == {'orbitals', 'mean', 'numbers'}, 'content')
        occupied, functions = self.ROOTS[name][0], math.prod(plan.shape)
        columns = stored_columns(path.read_bytes())
        check(len(columns) == occupied and len(columns[0]) == functions, 'shape of the solution')
        for part in 'orbitals', 'mean':
            check(len(data[part]) == occupied and
                  all(x.count(' ') == functions-1 for x in data[part]), part)
        with mp.workprec(180):  # that of the test that writes them
            check(text_of(representative(columns, plan.shape)) == data['orbitals'],
                  'orbitals of the solution')
        c = numbers_of(data['orbitals'])
        check(all(is_even(x, plan.shape) for x in c), 'orbitals are not even')
        within('orthonormality of the orbitals', defect(c), mpf(2)**-50)
        within('change to the even orbitals', norm([[a-b for a, b in zip(x, y)] for x, y in zip(
            c, columns)]), 8*record.residual/curvature)
        numbers = dict(zip(self.NUMBERS, map(decode, data['numbers']), strict=True))
        coulomb, exchange = numbers['coulomb'], numbers['exchange']
        check(numbers['kinetic'] > 0 and coulomb > 0 > exchange, 'energies')
        within('mean field of the rule against the energies beside it', mp.fsum(
            inner(x, y) for x, y in zip(c, numbers_of(data['mean']), strict=True)) -
               coulomb-exchange, SAMPLED*(coulomb-exchange))
        check(numbers['curvature'] == curvature, 'curvature of the choice')
        residual, doubt = numbers['residual'], numbers['doubt']
        check(residual >= 0 and doubt > 0, 'signs of the residual and of its rounding')
        decimal('residual of the even orbitals / 2e-6', residual, RESIDUAL)
        decimal('rounding of this residual / 5e-7', doubt, ROUNDING)
        within('residual against that of the solution', residual-record.residual,
               doubt+record.residual_rounding)
        within('rounding of the residual against that of the solution',
               doubt/record.residual_rounding-1, mpf(2)**-20)
        for label in ('orthonormality of the orbitals', 'change to the even orbitals',
                      'mean field of the rule against the energies beside it',
                      'residual of the even orbitals / 2e-6',
                      'rounding of this residual / 5e-7',
                      'residual against that of the solution',
                      'rounding of the residual against that of the solution'):
            self.expect(label, 1)
        return c, data['mean'], numbers, data['orbitals']

    def kept_orbitals(self, name, strength, plan):
        """Orbitals, the text of 2 J c - K c, numbers, text of the orbitals and digest."""
        if (name, strength) not in self.known:
            group, key = self.orbitals_key(name, strength)
            found, _ = self.evidence(group, key, lambda data: self.orbital_content(
                data, name, plan, self.chosen_solution(name, strength)))
            digest = hashlib.sha256(json.dumps(found[3]).encode()).hexdigest()
            self.known[name, strength] = *found, digest
        return self.known[name, strength]

    def share_key(self, name, strength, which, piece, plan):
        """As in G2, with given orbitals in place of a solution. The question has their digest."""
        check(which in evaluations(self.ROOTS[name][0]), 'an integral of this system')
        digest = self.kept_orbitals(name, strength, plan)[-1]
        head, give = self.system(name, strength).words(), ['give', digest]
        if piece == 'samples':  # with own exponents
            commands = [head, give, sampled_words(which, CUT, PAIRS, 1, [
                rounded(v, 53) for v in plan.ideal])]
        else:
            commands = [head, ['prepare'], *([['pairs']] if piece == 'steps' else []), give,
                        share_words([(which, CUT, PAIRS)], 1, self.PIECES[piece],
                                    [STEPS] if piece == 'sizes' else [])]
        return f'share:{name}:{strength}:{"".join(map(str, which))}:{piece}', {
            'system': name, 'strength': strength,
            'integral': which if which == 'sum' else list(which), 'piece': piece,
            'cuts': [CUT, PAIRS], 'commands': [[str(w) for w in c] for c in commands]}

    def share(self, name, strength, which, piece):
        which = which if which == 'sum' else tuple(map(int, which))
        _, plan = self.planned(name, strength)
        _, key = self.share_key(name, strength, which, piece, plan)
        lines = self.kept_orbitals(name, strength, plan)[3]
        give = ['give', len(lines), *lines]
        start = time.monotonic()
        rows = self.run([give if c[0] == 'give' else c for c in key['commands']],
                        complete.SECONDS)
        print(f'{name} {strength} {which} {piece}: {time.monotonic()-start:.0f} s')
        for row in rows:
            if 'error' in row:  # a refusal, for example of a bound that cannot be formed
                raise Unresolved(' '.join(row[row.index('error'):]))
        _, x = self.share_content(rows, key, plan, name, which, piece)
        print('  complete', [mp.nstr(v, 16) for v in x.get('complete', [])])
        self.finish('share')
        return key, rows

    def share_content(self, rows, key, plan, name, which, piece):
        """The answers of one piece, with every field tested as in G2."""
        check(len(rows) == len(key['commands']) and all(
            row[0] == command[0] and all(type(w) is str for w in row)
            for row, command in zip(rows, key['commands'])), 'answers')
        check(self.same_plan(rows[0][1:], plan), 'plan')
        digest = {'digest': next(c[1] for c in key['commands'] if c[0] == 'give')}
        if piece == 'samples':
            check(rows[1] == ['give'], 'answer to the orbitals')
            y = self.samples(rows[2][1:], len(plan.weights))
            charge = self.ROOTS[name][0] if which == 'sum' else int(len(set(which)) == 1)
            # Up to the metric and the omitted amplitudes, whose estimates the total uses.
            within('charge of the samples', y['sampled-charge'][0]-charge, mpf(2)**-30)
            self.expect('charge of the samples', 1)
            return digest, y
        steps = piece == 'steps'
        check(rows[1] == ['prepare'] and rows[-2] == ['give'], 'answers of the preparation')
        if steps:
            fields('`pairs`', rows[2][1:], {'ms-pairs': 1})
        x = self.answer(
            rows[-1][1:], plan, [(which, CUT, PAIRS)], self.ROOTS[name][0], 1,
            len(self.PIECES[piece]), piece == 'sizes', 'own' if steps else None)
        # The probe of G2 counts its roundings from the nodes of the rule that has run.
        for rule, path in zip(self.PIECES[piece], x.get('path', []), strict=True):
            check(path == self.path_of(rule, plan, self.ROOTS[name][0] if which == 'sum' else
                                       len(set(which))), 'the rule of the quadrature')
        return digest, x

    def path_of(self, rule, plan, orbitals):
        """What the probe of G2 counts for one density that is even in x and y: roundings of the
        three factors, one more for each, of the contraction and of the pair density on both
        sides."""
        axes = [Axis(self, plan, s, CUT) for s in range(3)]
        reach = math.isqrt(PAIRS)
        pairs = sum(i*i+j*j+k*k <= PAIRS for i, j, k in itertools.product(
            range(-reach, reach+1), repeat=3))
        nx, ny = ((x.products+1)//2 for x in axes[:2])
        kept = [axes[s].steps(rule)[3] if rule[0] == 'steps' else axes[s].panels(rule)
                for s in plan.distinct]
        return sum(kept[s]+1 for s in plan.sets)+nx+ny+nx*ny+6+2*(pairs//2+4+orbitals)

    def joined(self, name, strength, which, plan):
        """The parts of one integral from its records, with every test that G2 makes of them."""
        found, times = {}, []
        for piece in self.PIECES:
            group, key = self.share_key(name, strength, which, piece, plan)
            found[piece], content = self.evidence(group, key, lambda rows: self.share_content(
                rows, key, plan, name, which, piece))
            times.append((content['seconds'], content['GiB']))
        digest, x = found['steps']
        for other, y in found.values():
            check(other == digest, 'orbitals of the integrals')
            for part in set(x) & set(y)-{'complete', 'path', 'term'}:
                check(part.startswith('ms-') or x[part] == y[part], f'{part} of the records')
        sizes, samples = (found[piece][1] for piece in ('sizes', 'samples'))
        runs = [found[piece][1] for piece in ('coarse', 'steps', 'panels')]  # as in G2
        x = {**x, **{part: [v for run in runs for v in run[part]]
                     for part in ('complete', 'path', 'term')},
             **{part: sizes[part] for part in ('size', 'size-term')}}
        check(len(x['complete']) == len(x['term']) == len(complete.RULES), 'runs of the quadrature')
        for run in x['term']:
            check(all(abs(a) <= complete.ENLARGED*b for a, b in zip(
                run, x['size-term'][0], strict=True)), 'absolute terms')
        counts = [2*self.stride*(n-1)+4*min(CUT, self.half)+1 for n in plan.shape]
        label = 'errors of the factors of I+ / its reserve'
        within(label, complete.excess_of_size(
            x['size'][0], sizes['size-charge'][0], x['kernel-zero'][0], counts, complete.THETA,
            2*max(x['path'])*self.eps), (complete.ENLARGED-1)*x['size'][0])
        self.expect(label, 1)
        print(f'{name} {strength} {which}: {", ".join(f"{t:.0f}" for t, _ in times)} s, at most '
              f'{max(m for _, m in times):.3f} GiB')
        self.against_samples('full size', plan, samples, x['term'], x['charge'][0])
        return {**digest, **self.budget(x, [(which, CUT, PAIRS)], self.ROOTS[name][0])}

    def budget(self, x, densities, roots):
        """That of G2, and what the identities of this part need."""
        return {**super().budget(x, densities, roots), 'diagonal': x['diagonal'][0],
                'size': complete.ENLARGED*x['size'][0], 'kinetic': x['kinetic']}

    def open_key(self, name, strength, pair, run, part, plan):
        rule, cut = {'fine': RULE, 'coarse': COARSE}[run]
        digest = self.kept_orbitals(name, strength, plan)[-1]
        check(pair in upper(self.ROOTS[name][0]), 'a product of orbitals of this system')
        parts = DIVIDED.get((name, strength), 1)
        check(0 <= part < parts, 'a part of the sum')
        return f'open:{name}:{strength}:{"".join(map(str, pair))}:{run}:{part}', {
            'system': name, 'strength': strength, 'orbitals': digest,
            'commands': [[str(w) for w in c] for c in (
                self.solver().full(self.MOLECULES[name], strength)[0],
                self.open_words(pair, cut, 1, rule, part=(parts, part)))]}

    def open(self, name, strength, pair, run, part):
        pair, part = tuple(map(int, pair)), int(part)
        _, plan = self.planned(name, strength)
        _, key = self.open_key(name, strength, pair, run, part, plan)
        c, _, _, lines, _ = self.kept_orbitals(name, strength, plan)
        start = time.monotonic()
        give = ['give', len(lines), *lines]
        rows = self.opened([key['commands'][0], give, key['commands'][1]])
        print(f'{name} {strength} {pair} {run} {part}: {time.monotonic()-start:.0f} s')
        data = {'plan': ' '.join(rows[0]), 'answer': ' '.join(rows[2])}
        rows.clear()  # the words take more memory than their text
        vectors, integrals, times, _ = self.open_content(data, key, plan, len(c))
        print('  s:', ', '.join(f'{k} {v/1000:.0f}' for k, v in times.items()))
        self.contracted('full size', c, vectors, integrals)
        self.finish('open')
        return key, data

    def open_content(self, data, key, plan, occupied):
        check(set(data) == {'plan', 'answer'}, 'content')
        check(self.same_plan(data['plan'].split(), plan), 'plan')
        return self.open_answer((x.group() for x in re.finditer(r'\S+', data['answer'])),
                                key['commands'][1], plan, occupied)

    def open_vectors(self, name, strength, pair, run, plan):
        """Open vectors and integrals of one potential, the sum of its records with every term
        once, its relation again, and the settings of the first record."""
        c = self.kept_orbitals(name, strength, plan)[0]
        parts, visited, asked = [], [], []
        for part in range(DIVIDED.get((name, strength), 1)):
            group, key = self.open_key(name, strength, pair, run, part, plan)
            (vectors, integrals, _, terms), _ = self.evidence(
                group, key, lambda data: self.open_content(data, key, plan, len(c)))
            parts.append((vectors, integrals))
            visited.append(terms)
            asked.append(key['commands'][1])
        whole_sum(visited, len(plan.weights))
        vectors = [[mp.fsum(v) for v in zip(*some, strict=True)]
                   for some in zip(*(p[0] for p in parts), strict=True)]
        integrals = {k: mp.fsum(p[1][k] for p in parts) for k in parts[0][1]}
        self.contracted('full size', c, vectors, integrals)
        return vectors, integrals, self.settings(plan, asked[0])[1]

    def total(self, name, strength):
        """All identities, the relaxation, GPB-EQ-009 and what may be quoted for one system. The
        results are the data of its record, for part E."""
        roots = self.ROOTS[name][0]
        _, plan = self.planned(name, strength)
        mp.prec = 170
        run, _ = self.previous(self.rules_of(name, strength))
        for group in self.CHECKS:
            self.evidence(group, None, lambda data: check(data in (None, {'previous': run}) and (
                (data is None) == (group.split(':')[0] not in self.DATA)), 'another run of G2'))
        self.parts.append('evidence')
        c, mean, numbers, *_, digest = self.kept_orbitals(name, strength, plan)
        mean = numbers_of(mean)
        found = {k: self.joined(name, strength, k, plan) for k in evaluations(roots)}
        check(all(x['digest'] == digest for x in found.values()), 'orbitals of the integrals')
        opened, integrals, used = {}, {}, []
        for pair in upper(roots):
            opened[pair], integrals[pair], lines = self.open_vectors(name, strength, pair, 'fine',
                                                                     plan)
            used.append(lines)
        change = change_of_residual(c, opened, mean)
        if (name, strength) == ('He', '0.28'):
            self.second_run(name, strength, c, mean, change, plan, used[0])
        self.identities(found, integrals, numbers, roots)
        within('mean field of the rule against its energies', mp.fsum(
            inner(x, y) for x, y in zip(c, mean))-numbers['coulomb']-numbers['exchange'],
               SAMPLED*2*found['sum']['size'])
        self.expect('mean field of the rule against its energies', 1)
        norms = numbers['residual'], numbers['doubt'], norm(change), numbers['curvature']
        print(f'{name} {strength}: residual {mp.nstr(norms[0], 4)}, its rounding '
              f'{mp.nstr(norms[1], 4)}, change by the complete interaction '
              f'{mp.nstr(norms[2], 5)} ({", ".join(mp.nstr(norm([x]), 5) for x in change)}), '
              f'curvature {mp.nstr(norms[3], 6)} hartree')
        values, kind = measured(f'{name} {strength}', found, roots, norms)
        self.finish('total')
        return {'system': name, 'strength': strength, 'orbitals': digest, 'previous': run}, {
            'quotation': kind, **{k: {part: encode(v) for part, v in x.items()} if k == 'parts'
                                  else encode(x) for k, x in values.items()}}

    def identities(self, found, integrals, numbers, roots):
        """What several programs have formed: (ab|cd) from the density and from the potential of
        each side, the sums over the orbitals, and the energies of the solver."""
        def size(pair):
            return found['sum' if roots == 1 else pair]['size']
        pairs, number = upper(roots), {1: (1, 0), 2: (3, 3)}[roots]
        for k, left in enumerate(pairs):
            value = found['sum' if roots == 1 else left]['complete']
            within('potential against the pair density', integrals[left][left]-value,
                   SAMPLED*size(left))
            for right in pairs[:k]:  # by the Schwarz inequality
                within('integrals of two products, both ways',
                       integrals[left][right]-integrals[right][left],
                       SAMPLED*mp.sqrt(size(left)*size(right)))
        self.expect('potential against the pair density', number[0])
        self.expect('integrals of two products, both ways', number[1])
        whole = mp.fsum(integrals[a, a][b, b] for a in range(roots) for b in range(roots))
        within('potentials against the summed density', whole-found['sum']['complete'],
               SAMPLED*found['sum']['size'])
        self.expect('potentials against the summed density', 1)
        # The energies of the solver, with its own sums over the same factors.
        coulomb, exchange, _ = combine({k: x['diagonal'] for k, x in found.items()}, roots)
        for part, value, own, most in (
                ('Coulomb', numbers['coulomb'], coulomb, 2*found['sum']['size']),
                ('exchange', numbers['exchange'], exchange, found['sum']['size']),
                ('kinetic', numbers['kinetic'], 2*mp.fsum(found['sum']['kinetic']),
                 2*mp.fsum(found['sum']['kinetic']))):
            within(f'energy of the solver, {part}', value-own, SAMPLED*most)
            self.expect(f'energy of the solver, {part}', 1)

    def second_run(self, name, strength, c, mean, change, plan, used):
        """The coarse rule with a shorter cut. The contraction with the orbitals does not see the
        part of delta that is used. `used`: the arrays of the first run."""
        vectors, _, other = self.open_vectors(name, strength, (0, 0), 'coarse', plan)
        for one_, two in zip(used, other, strict=True):  # as the programs have said themselves
            (sizes, _, _, (inner_nodes, _)), (sizes2, _, _, (inner_nodes2, _)) = one_, two
            check(sizes2[1] < sizes[1] and sizes2[3] < sizes[3] and inner_nodes2 < inner_nodes,
                  'the second run has the arrays of the first one')
        again = change_of_residual(c, {(0, 0): vectors}, mean)
        difference = norm([[a-b for a, b in zip(x, y)] for x, y in zip(change, again)])
        print(f'{name} {strength}: change of the residual by the coarse rule '
              f'{mp.nstr(norm(again), 5)}, difference {mp.nstr(difference, 3)}')
        check(difference > 0, 'the second run has the numbers of the first one')
        within('second run / a tenth of the change of the residual', 10*difference, norm(change))
        self.expect('second run / a tenth of the change of the residual', 1)
        self.finish('second run')


def stored_columns(raw):
    """Orbitals as the probe of part B writes them: rows, columns, binary64."""
    rows, columns = struct.unpack('<qq', raw[:16])
    check(rows > 0 and columns > 0 and len(raw) == 16+8*rows*columns, 'length of the file')
    return [[mpf(v) for v in struct.unpack_from(f'<{rows}d', raw, 16+8*rows*k)]
            for k in range(columns)]


def rounded_columns(columns):
    """Sums of a few binary64 numbers with 64 bits."""
    return [[rounded(v, 64) for v in x] for x in columns]


def framed(dense, c):
    """The dense program at given orbitals: levels and vectors that diagonalize its Fock matrix
    inside the occupied space and outside it. At a stationary point these are the usual ones."""
    n = range(dense.n)
    with mp.workdps(dense.DIGITS):
        f = dense.fock(dense.density(c))
        own = mp.matrix(dense.density(c))
        rest = mp.eye(dense.n)-own
        shift = 4*mp.mnorm(f, 'f')
        levels, vectors = mp.eigsy(own*f*own+rest*f*rest-shift*own)
        dense.levels = [v+(shift if k < len(c) else 0) for k, v in enumerate(levels)]
        dense.vectors = vectors
        dense.c = [[vectors[i, a] for i in n] for a in range(len(c))]
    return dense


class MadeUp:
    """Evidence for `total` from a small model with known results. With the orbitals c, a symmetric
    matrix V and two symmetric matrices S, (ab|cd) = sum_ik c_ai c_bi V_ik c_ck c_dk by the
    diagonal rule, and the complete integral has in addition e sum_S (a S b)(c S d)."""
    RUN = 'c0'*16

    def __init__(self, job, plan, name, strength):
        self.job, self.plan, self.name, self.strength = job, plan, name, strength
        self.roots, self.n = job.ROOTS[name][0], math.prod(plan.shape)
        source = random.Random(f'20261229 {name}')

        def matrix(size):
            m = [[mpf(source.randrange(-size, size))/2**10 for _ in range(self.n)]
                 for _ in range(self.n)]
            return [[m[min(i, j)][max(i, j)] for j in range(self.n)] for i in range(self.n)]
        # Orthonormal without a rounding.
        signs = [1]*8+[-1]*8
        self.c = [[mpf(1)/4]*16+[mpf(0)]*2, [mpf(s)/4 for s in signs]+[mpf(0)]*2][:self.roots]
        self.v = [[v+2 for v in row] for row in matrix(2**9)]
        self.s = [matrix(2**10), matrix(2**9)]
        self.e = mpf(1)/2**15
        self.numbers = {'residual': mpf(5)/2**21, 'doubt': mpf(3)/2**23, 'curvature': mpf(5)/8}
        self.source, self.run, self.asked, self.digests = source, self.RUN, [], None
        self.shares = {k: self.share(k) for k in evaluations(self.roots)}
        self.numbers['kinetic'] = 2*mp.fsum(self.shares['sum']['steps']['kinetic'])
        ends = combine({k: x['steps']['diagonal'][0] for k, x in self.shares.items()}, self.roots)
        self.numbers['coulomb'], self.numbers['exchange'] = ends[:2]
        self.mean = [[2*mp.fsum(self.v[i][k]*b[k]**2 for b in self.c for k in range(self.n))*a[i] -
                      mp.fsum(b[i]*self.v[i][k]*b[k]*a[k] for b in self.c for k in range(self.n))
                      for i in range(self.n)] for a in self.c]
        halves = (0, 1) if (name, strength) == ('LiH', '0.28') else (0,)
        self.opened = {(pair, 'fine', part): self.open(pair, part, len(halves))
                       for pair in upper(self.roots) for part in halves}
        if (name, strength) == ('He', '0.28'):
            vectors, integrals, times, terms = self.open((0, 0), 0, 1)
            vectors = [[v+mpf(i % 3-1)/2**32 for i, v in enumerate(x)] for x in vectors]
            integrals = {(0, 0): mp.fdot(self.c[0], vectors[0])}
            self.opened[(0, 0), 'coarse', 0] = vectors, integrals, times, terms

    def form(self, m, a, b):
        return mp.fsum(a[i]*mp.fdot(m[i], b) for i in range(self.n))

    def potential(self, c, d):
        """The complete potential of a pair as a function that acts on an orbital."""
        site = [mp.fsum(self.v[i][k]*c[k]*d[k] for k in range(self.n)) for i in range(self.n)]
        sizes = [self.e*self.form(m, c, d) for m in self.s]
        return lambda b: [site[i]*b[i]+mp.fsum(z*mp.fdot(m[i], b) for z, m in zip(sizes, self.s))
                          for i in range(self.n)]

    def open(self, pair, part, parts):
        act = self.potential(*(self.c[k] for k in pair))
        share = {1: (mpf(1),), 2: (mpf(3)/8, mpf(5)/8)}[parts][part]
        vectors = [[share*v for v in act(b)] for b in self.c]
        integrals = {(a, b): mp.fdot(self.c[a], vectors[b]) for a, b in upper(self.roots)}
        return vectors, integrals, {}, list(range(part, len(self.plan.weights), parts))

    def share(self, kind):
        """The pieces of one integral. Every number that enters U has its own size."""
        pairs = [(a, a) for a in range(self.roots)] if kind == 'sum' else [kind]
        orbitals = sorted({a for p in pairs for a in p})
        rho = [mp.fsum(self.c[a][i]*self.c[b][i] for a, b in pairs) for i in range(self.n)]
        diagonal = self.form(self.v, rho, rho)
        whole = diagonal+self.e*mp.fsum(
            mp.fsum(self.form(m, self.c[a], self.c[b]) for a, b in pairs)**2 for m in self.s)

        def some(power):
            return mpf(self.source.randrange(64, 128))/2**(power+6)
        weights = self.plan.exact
        parts = [mpf(1)/2, mpf(1)/4, mpf(1)/8, mpf(1)/16, mpf(1)/32, mpf(1)/32]
        terms = [whole*p/w for p, w in zip(parts, weights, strict=True)]
        moved = {'steps': mpf(0), 'coarse': some(44), 'panels': -some(43)}

        def run(piece):
            return {'complete': [whole+moved[piece]], 'path': [self.source.randrange(6, 9)*10**4],
                    'term': [[t+(moved[piece]/w if w == max(weights) else 0)
                              for t, w in zip(terms, weights)]]}
        larger = [abs(t)*(1+some(3)) for t in terms]
        charge = mpf(len(pairs)) if pairs[0][0] == pairs[0][1] else mpf(0)
        steps = {**run('steps'), 'diagonal': [diagonal], 'charge': [charge],
                 'weights': [some(35)], 'interaction': [some(33)], 'action': [some(37)],
                 'next': [whole+3*some(6)], 'outward': [whole-some(3)],
                 'next-charge': [charge], 'outward-charge': [charge],
                 'lost-norm': [some(36) for _ in orbitals], 'vector': [mpf(1) for _ in orbitals],
                 'kinetic': [some(-a) for a in orbitals], 'square': [some(1) for _ in orbitals],
                 'metric': [some(40)], 'kinetic-error': [some(39)], 'alias': [some(41)],
                 'stored-sum': [some(45)], 'volume': [some(0)],
                 'kernel-zero': [mp.fsum(weights)], 'omitted-pairs': [some(36)]}
        return {'steps': steps, 'coarse': run('coarse'), 'panels': run('panels'),
                'sizes': {'size-charge': [mpf(3)], 'size-term': [larger],
                          'size': [mp.fsum(w*t for w, t in zip(weights, larger))]},
                'samples': {'sampled-charge': [charge], 'sampled-absolute': [mpf(8)],
                            'sampled-square': [mpf(2)**60], 'sampled-term': terms}}

    def doubt(self, want):
        for x in self.shares.values():
            x['steps']['interaction'][0] += 10*abs(want['difference'])

    # The results in another way ----------------------------------------------------------------

    def uncertainty(self, kind):
        """The parts of U of one integral, GPB-EQ-009 and GPB-EQ-113 written out."""
        x, sizes = self.shares[kind]['steps'], self.shares[kind]['sizes']
        runs = [self.shares[kind][k] for k in ('panels', 'steps', 'coarse')]
        values = sorted(r['complete'][0] for r in runs)
        size = sizes['size'][0]*(1+mpf(1)/2**20)
        metric, lost, height = 1+x['metric'][0], [], []
        for k in range(len(x['vector'])):
            f = mp.sqrt(metric*x['vector'][k])
            g = mp.sqrt(2*metric*(x['kinetic'][k]+x['kinetic-error'][0]*x['vector'][k]))
            lost.append((x['lost-norm'][k], f, g, mp.sqrt(x['square'][k])))
        pairs = [lost] if kind == (0, 1) else [[y, y] for y in lost]
        first = second = mpf(0)
        for (t, f, g, r), (t2, f2, g2, r2) in pairs:
            first += (t+f)*(t2+f2)-f*f2+x['volume'][0]*x['omitted-pairs'][0]*r*r2
            second += mp.sqrt(f*g)*mp.sqrt(f2*g2)*(1+x['alias'][0]+x['stored-sum'][0])
        return {'cuts': (first*second*2+first*first*x['kernel-zero'][0])*(1+mpf(1)/2**40),
                'quadrature': 2*(values[2]-values[0])+6*size/2**36,
                'arithmetic': size*max(r['path'][0] for r in runs)/2**52,
                'integrals and weights': x['weights'][0]+x['interaction'][0],
                'action': x['action'][0]}

    def expected(self):
        """Results and quotation. The error is minus e times sums of squares of the matrices, and
        the change of the residual has only the products with them."""
        a = range(self.roots)
        m = [[[self.form(s, self.c[i], self.c[j]) for j in a] for i in a] for s in self.s]
        squares = mp.fsum(mp.fsum(x[i][i] for i in a)**2 for x in m)
        single = mp.fsum(x[i][j]**2 for x in m for i in a for j in a)
        change = mpf(0)
        for i in a:
            field = [self.e*mp.fsum(
                2*mp.fdot(s[k], self.c[i])*mp.fsum(x[b][b] for b in a) -
                mp.fsum(mp.fdot(s[k], self.c[b])*x[i][b] for b in a)
                for s, x in zip(self.s, m)) for k in range(self.n)]
            change += mp.fdot(field, field)-mp.fsum(mp.fdot(field, c)**2 for c in self.c)
        times = {'sum': 1} if self.roots == 1 else {'sum': 2, (0, 0): 1, (0, 1): 2, (1, 1): 1}
        kinds = {k: self.uncertainty(k) for k in times}
        parts = {p: mp.fsum(f*kinds[k][p] for k, f in times.items()) for p in kinds['sum']}
        norm_ = self.numbers['residual']+self.numbers['doubt']+mp.sqrt(change)
        result = {'coulomb': -2*self.e*squares, 'exchange': self.e*single,
                  'difference': self.e*(single-2*squares), 'parts': parts,
                  'uncertainty': mp.fsum(parts.values()),
                  'relaxation': 4*norm_*norm_/self.numbers['curvature']}
        for word in 'next', 'outward':
            v = {k: x['steps'][word][0]-x['steps']['complete'][0] for k, x in self.shares.items()}
            result[word] = v['sum'] if self.roots == 1 else \
                2*v['sum']-v[0, 0]-2*v[0, 1]-v[1, 1]
        return result, 'value' if 2*(result['uncertainty']+result['relaxation']) <= \
            abs(result['difference']) else 'upper magnitude'

    # The evidence -------------------------------------------------------------------------------

    def evidence(self, group, question=None, validate=None):
        self.asked.append(group)
        name, *rest = group.split(':')
        if name not in ('orbitals', 'share', 'open'):
            data = {'previous': self.RUN} if name in ('elements', 'minimum') else None
            return validate(data), {}
        check(rest[:2] == [self.name, self.strength], f'evidence for {group}')
        if name == 'orbitals':
            lines = text_of(self.c)
            self.digest = hashlib.sha256(json.dumps(lines).encode()).hexdigest()
            return (self.c, text_of(self.mean), self.numbers, lines), {}
        kind = 'sum' if rest[2] == 'sum' else tuple(map(int, rest[2]))
        if name == 'share':
            return ({'digest': self.digests or self.digest}, self.shares[kind][rest[3]]), {
                'seconds': 1., 'GiB': 1.}
        return self.opened[kind, rest[3], int(rest[4])], {}

    def total(self):
        """The data of `total` with this evidence, and its end."""
        job, result = self.job, []
        stubs = {'evidence': self.evidence, 'planned': lambda *_: (None, self.plan),
                 'chosen_solution': lambda *_: ('S1', 'digest'),
                 'previous': lambda groups: (self.asked.extend(f'G2 {x}' for x in groups),
                                             (self.run, None))[1]}

        def work():
            job.parts, job.known = [], {}
            for key, stub in stubs.items():
                setattr(job, key, stub)
            _, data = job.total(self.name, self.strength)
            check(['plan', *job.parts] == job.needed(f'total:{self.name}:{self.strength}'),
                  f'parts {job.parts}')
            want = {x for x in job.groups_of(self.name, self.strength)
                    if x.split(':')[0] not in ('start', 'choice')} | job.CHECKS | {
                        f'G2 {x}' for x in job.rules_of(self.name, self.strength)}
            check(set(self.asked) == want, 'evidence that was asked for')
            result.append(data)
        self.asked = []
        try:
            end = job.outcome(work)
        finally:
            for key in stubs:
                delattr(job, key)
            job.known = {}
        return result[0] if result else None, end

    def faults(self):
        """Evidence with one fault, and the check that has to see it."""
        first = 'sum' if self.roots == 1 else (0, 1)

        def number(key, factor):
            return lambda x: x.numbers.update({key: x.numbers[key]*factor})

        def steps(key, change):
            def work(x):
                x.shares[first]['steps'][key][0] += change
            return work

        def vector(x):
            x.opened[(0, 0), 'fine', 0][0][0][3] += mpf(1)/2**20

        def mean(x):
            x.mean[0][3] += mpf(1)/2**20

        def terms(x):
            x.opened[(0, 0), 'fine', 0][3][-1] -= 1

        def other(x):
            x.run = '0'*32

        def sample(x):
            x.shares[first]['samples']['sampled-term'][-1] += mpf(1)/2**20

        def absolute(x):
            x.shares[first]['sizes']['size-term'][0][-1] /= 2

        def orbitals(x):
            x.digests = '0'*64
        little = 1+mpf(1)/2**30
        yield 'energy of the solver, kinetic', number('kinetic', little)
        yield 'energy of the solver, Coulomb', number('coulomb', little)
        yield 'energy of the solver, exchange', number('exchange', little)
        yield 'unresolved', number('curvature', mpf(1)/2**20)
        yield 'unresolved', number('residual', 2**12)
        yield 'unresolved', number('doubt', 2**14)
        yield 'full size', vector
        yield 'mean field of the rule against its energies', mean
        yield 'terms of the parts', terms
        yield 'another run of G2', other
        yield 'full size', sample
        yield 'absolute terms', absolute
        yield 'orbitals of the integrals', orbitals
        yield f'energy of the solver, {"Coulomb" if self.roots == 1 else "exchange"}', steps(
            'diagonal', mpf(1)/2**25)
        if ((0, 0), 'coarse', 0) in self.opened:
            def again(x):
                x.opened[(0, 0), 'coarse', 0] = x.opened[(0, 0), 'fine', 0]

            def away(x):
                x.opened[(0, 0), 'coarse', 0][0][0][17] += mpf(1)/2**10
            yield 'the second run has the numbers of the first one', again
            yield 'second run / a tenth of the change of the residual', away


GROUPS = ('begin', 'registered', 'rules', 'small', 'elements', 'minimum', 'start', 'choice',
          'orbitals', 'share', 'open', 'total')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('probe', help='that of the complete integrals of G2')
    parser.add_argument('--open', required=True, help='probe of the open function')
    parser.add_argument('--scf', required=True, help='probe of the solver')
    parser.add_argument('--line', required=True, help='line data of the checker of G1')
    parser.add_argument('--stored', required=True, help='pair_panels.json of G1')
    parser.add_argument('--records', required=True, help='folder of the records; `begin` clears it')
    parser.add_argument('--previous', required=True, help='folder of the records of G2')
    parser.add_argument('--build', required=True, help='folder with the generated list of tests')
    parser.add_argument('--wide', type=int, default=113, help='bits of the wide type of the probes')
    parser.add_argument('--group', required=True, metavar='GROUP[:ARGUMENT...]',
                        help=', '.join(GROUPS))
    arguments = parser.parse_args()
    arguments.workers = 1
    name = arguments.group.split(':')[0]
    check(name in GROUPS, f'unknown group {name}')
    mp.prec, start, status = 180, time.monotonic(), 0
    # First of all the old record goes, so that no failure can leave it, whatever it comes from.
    old = 'run' if name == 'begin' else Complete.record(arguments.group)[0]
    (Path(arguments.records)/f'{old}.json').unlink(missing_ok=True)
    try:
        job = Relaxed(arguments)
        if name == 'begin':
            for path in Path(arguments.records).glob('gausslet-rhf-*'):  # files of the solver
                path.unlink()
            job.records.begin()
            return 0
        job.records.open()
        job.perform(arguments.group, start)
    except Unresolved as reason:
        print(f'UNRESOLVED {arguments.group}: {reason}')
        status = 3
    for label, ratio in sorted(WORST.items()):
        print(f'  {label}: {mp.nstr(ratio, 3)}')
    return status


if __name__ == '__main__':
    raise SystemExit(main())
