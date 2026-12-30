#!/usr/bin/env python3
"""Second-order energy of gausslets on small sets: the dense program (G5, part A; the step
is in mp2_gausslet_step.py).

Formulation: docs/formulation/gausslet/gausslet-mp2.md. Plan, limits and sets:
docs/verification/gausslet-mp2.md. This is arithmetic with 64 bits more than the scalar type on the
arrays that production has read, and no symbolic proof. Standard library only.

It shares with production the exported arrays and orbitals, read by the independent reader of G4,
and nothing else:

              here                                          production
functions     recursion for the harmonics                   table of coefficients
space         Gram-Schmidt in the given order               eigenvectors of the overlap matrix
operators     dense matrices (up to 125 functions),         factors, by products of matrices
              one-dimensional sums otherwise
eigenvalues   rotations of Jacobi                           LAPACK, MPLAPACK
whole space   the pair equation GMP-EQ-002 by correction    all orbitals
              of an approximate solution

  set NAME       functions at the sites, space, levels, pair energies, both cuts, frozen core, turned
                 orbitals, comparison with posthf::mp2
  whole NAME     all functions of the basis against the pair equation; more functions lower the energy
  limits         refusals, dropped functions, planned memory
  same           He with the functions of a Gaussian basis against mahoqc-mp2

Limits. nu is the count of the roundings of one energy of G3, eps = 2^-p. A relative error nu eps of
the arrays is enlarged by 1/sqrt(s), s the smallest eigenvalue of the overlap matrix of the
functions. From it `Space.limits` forms those of the results to first order.
"""
import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from decimal import Decimal, getcontext
from operator import add, mul
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'tools/symbolic'))
import read_gausslet  # noqa: E402

TYPES = {24: 'binary32', 53: 'binary64', 113: 'binary128', 256: 'mpfr'}
ZERO, ONE = Decimal(0), Decimal(1)
FINE = {'tolerance': '1e-3', 'range': 40, 'last_node': 200}
FEW = {'tolerance': 0.5, 'range': 12, 'last_node': 100}
# S8 has six electrons and occupied levels above zero. Its three orbitals are even in x and y, and
# orbitals of p functions lie below the last one, so it gets s functions only, and `limits` tests that
# the others are refused. S8n is the same molecule without a charge in a box that is long
# in z only: both orbitals are the lowest ones among all functions.
# The sets of mahoqc-gausslet-scf (docs/verification/gausslet-executable.md, "Tests"): nuclei on the
# z axis, start, changes. Then the functions here: nucleus, l, exponents; and the two cuts.
SETS = {
    'S1': ([('He', 0)], [(0, 2), (0, 1)], {},
           [(0, 0, ['0.5', '2.5', '9']), (0, 1, ['1', '4']), (0, 2, ['2'])], (10, 5)),
    'S2': ([('H', 0), ('H', '1.4')], [(0, 1.2), (1, 1.2), (0, 0.8), (1, 0.8)], {},
           [(0, 0, ['0.3', '1.5']), (1, 0, ['0.3', '1.5']), (0, 1, ['0.8']), (1, 1, ['0.8'])], (8, 4)),
    'S3': ([('He', 0)], [(0, 2), (0, 1)], {'sites': [[-2, 2]]*3, 'more_sites': 6},
           [(0, 0, ['0.5', '3']), (0, 1, ['0.7']), (0, 2, ['1'])], (8, 3)),
    'S4': ([('Be', 0)], [(0, 3.7), (0, 2), (0, 1), (0, 0.6)], {},
           [(0, 0, ['0.2', '1.5']), (0, 1, ['0.4'])], (4, 3)),
    'S8': ([('Li', 0), ('H', '1.3')], [(0, 2.7), (1, 0.7), (0, 1.4)],
           {'sites': [[-1, 1], [-2, 2], [-1, 3]], 'charge': -2, 'more_sites': 8, 'more_nodes': 2,
            'core_factor': '0.9', 'on_sites': 'first', 'least_shift': 0.25},
           [(0, 0, ['0.5', '3', '12']), (1, 0, ['0.6', '4'])], (4, 2)),
}
SETS['S8n'] = SETS['S8'][:2]+({**SETS['S8'][2], 'charge': 0, 'sites': [[-1, 1], [-1, 1], [-2, 3]]},
                              [(0, 0, ['2']), (0, 1, ['1']), (1, 0, ['1'])], (4, 2))
# Fewer and wider sites than S3: the occupied level is negative.
SETS['S3w'] = SETS['S3'][:2]+({**SETS['S3'][2], 'core_factor': 3, 'sites': [[-1, 1], [-1, 1], [-2, 2]]},
                              SETS['S3'][3], (6, 3))


def check(good, message):
    if not good:
        raise SystemExit(f'mp2_gausslet: {message}')


# Linear algebra. A matrix is a list of rows; a set of vectors is a list of them. ------------------

def dot(a, b):
    return sum(map(mul, a, b))


def turned(m):
    return [list(c) for c in zip(*m)]


def times(a, b):
    """a b for matrices of rows."""
    columns = turned(b)
    return [[dot(r, c) for c in columns] for r in a]


def combined(vectors, u):
    """The vectors sum_k vectors[k] u[k][a] for each column a of u."""
    sites = turned(vectors)
    return [[dot(s, c) for s in sites] for c in turned(u)]


def size(x):
    """Sum of squares, its root."""
    return sum(v*v for r in x for v in r)**(Decimal('0.5') if isinstance(x[0][0], Decimal) else 0.5)


def jacobi(m, small):
    """Eigenvalues, ascending, and eigenvectors as columns of a matrix of rows, of a symmetric matrix
    of Decimal or float numbers. Stops if no element beside the diagonal is above small times the
    largest element."""
    n, m = len(m), [list(r) for r in m]
    one = type(m[0][0])(1)
    v = [[one if i == j else 0*one for j in range(n)] for i in range(n)]  # rows are vectors
    largest = max(abs(x) for r in m for x in r) or one
    for _ in range(60):
        done = True
        for p in range(n):
            for q in range(p+1, n):
                x = m[p][q]
                if abs(x) <= small*largest:
                    continue
                done = False
                d = (m[q][q]-m[p][p])/(2*x)
                root = (d*d+1).sqrt() if isinstance(d, Decimal) else math.sqrt(d*d+1)
                t = 1/(d+root) if d >= 0 else 1/(d-root)
                c = 1/((t*t+1).sqrt() if isinstance(t, Decimal) else math.sqrt(t*t+1))
                s = t*c
                a, b = m[p], m[q]
                m[p] = [c*y-s*z for y, z in zip(a, b)]
                m[q] = [s*y+c*z for y, z in zip(a, b)]
                for r in m:
                    y, z = r[p], r[q]
                    r[p], r[q] = c*y-s*z, s*y+c*z
                a, b = v[p], v[q]
                v[p] = [c*y-s*z for y, z in zip(a, b)]
                v[q] = [s*y+c*z for y, z in zip(a, b)]
        if done:
            order = sorted(range(n), key=lambda i: m[i][i])
            return [m[i][i] for i in order], turned([v[i] for i in order])
    raise SystemExit('mp2_gausslet: rotations do not converge')


# The basis ----------------------------------------------------------------------------------------

class Basis:
    """Arrays, orbitals and operators of one exported set."""

    def __init__(self, path, shift=ZERO):
        """With a shift, which production has added to the kinetic energy of each distinct axis."""
        document = json.loads(Path(path).read_bytes(), parse_float=str)['results']
        form = Path(path).with_name('form.json')
        orbitals = document['orbitals']['spatial']['coefficients']
        form.write_text(json.dumps({'hamiltonian': document['hamiltonian']}))
        self.x = x = read_gausslet.Export(form)
        self.p, self.shape, self.n = x.p, x.shape, x.size
        self.eps = ONE/2**self.p
        self.residual_limit = 2*Decimal(document['solver']['residual']['value'])

        def decimals(array):
            return [Decimal(v)/array.scale for v in array.values]

        def matrices(array):
            """[last index][row][column] of an array."""
            n, values = array.shape[0], decimals(array)
            return [[values[k+n*i:k+n*i+n] for i in range(n)] for k in range(0, len(values), n*n)]
        self.weights = [decimals(x.weights[s]) for s in x.sets]
        kinetic = [matrices(a)[0] for a in x.kinetic]
        self.kinetic = [kinetic[s] for s in x.sets]
        for m in {id(m): m for m in self.kinetic}.values() if shift else ():
            for i, row in enumerate(m):
                row[i] += shift
        pairs, gaussian = [matrices(a) for a in x.pair], [matrices(a) for a in x.gaussian]
        self.pair = [pairs[s] for s in x.sets]
        self.omega = decimals(x.omega)
        hamiltonian = document['hamiltonian']
        self.sites = [[Decimal(str(v)) for v in hamiltonian['sets'][s]['positions']['values']]
                      for s in x.sets]
        # As the binary numbers that the document means.
        self.sites = [[self.exact(v) for v in axis] for axis in self.sites]
        places = [self.exact(v) for v in hamiltonian['system']['positions']['values']]
        self.nuclei = [places[3*a:3*a+3] for a in range(len(x.charges))]
        # Nuclei with equal places on x and y in one term: their charges go to the factor of z.
        self.attraction = []
        for q, omega in enumerate(self.omega):
            groups = {}
            for a, charge in enumerate(x.charges):
                k = [x.place[i][a] for i in range(3)]
                parts = [gaussian[s][q+x.terms*k[i]] for i, s in enumerate(x.sets)]
                key = k[0], k[1]
                z = [[-omega*charge*v for v in r] for r in parts[2]]
                if key in groups:
                    z = [[u+v for u, v in zip(r, t)] for r, t in zip(groups[key][2], z)]
                groups[key] = parts[0], parts[1], z
            self.attraction += groups.values()
        wx, wy, wz = self.weights
        self.weight = [a*b*c for c in wz for b in wy for a in wx]
        c = x.file(orbitals, 'dimensionless')
        self.orbitals = [[Decimal(v)/c.scale for v in c.values[a*self.n:(a+1)*self.n]]
                         for a in range(c.shape[1])]
        self.count = max(x.counts())+self.n+c.shape[1]**2+8
        self.dense = None
        if self.n <= 125:
            self.fill()
        else:  # one-dimensional sums, on integers
            self.bits = self.p+88
            self.attraction = [[list(map(self.whole, m)) for m in term] for term in self.attraction]
            self.repulsion = [[list(map(self.whole, m)) for m in
                               (x, y, [[omega*v for v in r] for r in z])]
                              for omega, x, y, z in zip(self.omega, *self.pair)]

    def exact(self, text):
        x = read_gausslet.nearest(str(text), self.p)
        return Decimal(x.numerator)/x.denominator

    def fill(self):
        """h, V, and h with the absolute values of its terms, element by element: GPB-EQ-004 and 006."""
        nx, ny, nz = self.shape
        place = [(i, j, k) for k in range(nz) for j in range(ny) for i in range(nx)]
        one, two, positive = [], [], []
        tx, ty, tz = self.kinetic
        for r, (i, j, k) in enumerate(place):
            h, v, a = [], [], []
            for s, (l, m, n) in enumerate(place):
                parts = [tx[i][l] if (j, k) == (m, n) else ZERO, ty[j][m] if (i, k) == (l, n) else ZERO,
                         tz[k][n] if (i, j) == (l, m) else ZERO]
                parts += [x[i][l]*y[j][m]*z[k][n] for x, y, z in self.attraction]
                h.append(sum(parts))
                a.append(sum(map(abs, parts)))
                v.append(sum(w*x[i][l]*y[j][m]*z[k][n] for w, x, y, z in
                             zip(self.omega, *self.pair))/(self.weight[r]*self.weight[s]))
            one.append(h)
            two.append(v)
            positive.append(a)
        self.dense = one, two, positive

    def whole(self, values):
        """Integers over 2^bits: sums of these are several times faster than those of Decimal."""
        scale = 2**self.bits
        return [round(v*scale) for v in values]

    def product(self, factors, v):
        """(A x B x C) v, x fastest, on such integers."""
        nx, ny, nz = self.shape
        (x, y, z), bits = factors, self.bits
        v = [dot(r, v[s:s+nx]) >> bits for s in range(0, self.n, nx) for r in x]
        lines = [v[i+nx*ny*k:i+nx*ny*(k+1):nx] for k in range(nz) for i in range(nx)]
        v = [dot(r, lines[i+nx*k]) >> bits for k in range(nz) for r in y for i in range(nx)]
        lines = [v[i::nx*ny] for i in range(nx*ny)]
        return [dot(r, line) for r in z for line in lines]

    def products(self, terms, v):
        """The sum of such products for the terms, as Decimal numbers."""
        v, result = self.whole(v), [0]*self.n
        for factors in terms:
            result = list(map(add, result, self.product(factors, v)))
        scale = 2**(2*self.bits)
        return [Decimal(r)/scale for r in result]

    def h(self, v):
        if self.dense:
            return [dot(r, v) for r in self.dense[0]]
        nx, ny, nz = self.shape
        result = self.products(self.attraction, v)
        for i in range(self.n):
            a, b, c = i % nx, i//nx % ny, i//nx//ny
            result[i] += dot(self.kinetic[0][a], v[i-a:i-a+nx])
            result[i] += dot(self.kinetic[1][b], v[a+nx*ny*c:a+nx*ny*(c+1):nx])
            result[i] += dot(self.kinetic[2][c], v[a+nx*b::nx*ny])
        return result

    def potential(self, charges):
        if self.dense:
            return [dot(r, charges) for r in self.dense[1]]
        result = self.products(self.repulsion, [q/w for q, w in zip(charges, self.weight)])
        return [r/w for r, w in zip(result, self.weight)]

    def functions(self, shells):
        """GMP-EQ-010, normalized. Real harmonics from (x + i y)^m and the recursion in l; for each
        exponent m = l, ..., -l."""
        nx, ny, _ = self.shape
        points = [(self.sites[0][i % nx], self.sites[1][i//nx % ny], self.sites[2][i//nx//ny])
                  for i in range(self.n)]
        result = []
        for nucleus, l, exponents in shells:
            harmonics, squares = [], []
            for point in points:
                x, y, z = (a-b for a, b in zip(point, self.nuclei[nucleus]))
                square, values = x*x+y*y+z*z, {}
                real, imaginary = ONE, ZERO
                for m in range(l+1):
                    before, now = ZERO, ONE
                    for k in range(m+1, l+1):
                        before, now = now, ((2*k-1)*z*now-(k+m-1)*square*before)/(k-m)
                    values[m] = now*real
                    if m > 0:
                        values[-m] = now*imaginary
                    real, imaginary = real*x-imaginary*y, real*y+imaginary*x
                harmonics.append(values)
                squares.append(square)
            for exponent in exponents:
                alpha = self.exact(exponent)
                radial = [w*(-alpha*s).exp() for w, s in zip(self.weight, squares)]
                for m in range(l, -l-1, -1):
                    result.append(normalized([r*v[m] for r, v in zip(radial, harmonics)]))
        return result


def normalized(v):
    norm = dot(v, v).sqrt()
    return [x/norm for x in v]


class Reference:
    """Canonical occupied orbitals and F on any vector."""

    def __init__(self, basis):
        self.basis, c = basis, basis.orbitals
        n_o = len(c)
        self.phi = [2*sum(u) for u in zip(*[basis.potential([v*v for v in x]) for x in c])]
        self.c = c
        images = [self.fock(x)[0] for x in c]
        epsilon = [[dot(a, f) for f in images] for a in c]
        self.residual = size([[f-dot([epsilon[b][a] for b in range(n_o)], [c[b][i] for b in range(n_o)])
                               for i, f in enumerate(images[a])] for a in range(n_o)])
        mean = [[(epsilon[a][b]+epsilon[b][a])/2 for b in range(n_o)] for a in range(n_o)]
        self.levels, u = jacobi(mean, basis.eps/2**60)
        self.c = combined(c, u)
        self.signs = None  # of the orbitals of production, where these are +1
        self.between = {}

    def take_signs(self, answer):
        """From the answer of production to `reference`."""
        n_o = len(self.c)
        answer.numbers(1+n_o), answer.vectors(n_o)  # residual and levels, rotation
        self.signs = [1 if dot(a, b) > 0 else -1 for a, b in zip(answer.vectors(n_o), self.c)]

    def occupied_potential(self, i, j):
        """V (c_i c_j), formed once."""
        k = min(i, j), max(i, j)
        if k not in self.between:
            self.between[k] = self.basis.potential(list(map(mul, self.c[i], self.c[j])))
        return self.between[k]

    def fock(self, v):
        """F v, and the potentials V (c_j v) for all occupied orbitals."""
        b = self.basis
        potentials = [b.potential(list(map(mul, c, v))) for c in self.c]
        image = [x+p*y for x, p, y in zip(b.h(v), self.phi, v)]
        for c, w in zip(self.c, potentials):
            image = [x-y*z for x, y, z in zip(image, c, w)]
        return image, potentials


class Space:
    """X with levels and pair integrals, and what follows from them: GMP-EQ-005 and GMP-EQ-011."""

    def __init__(self, reference, vectors, matrix, integrals, least):
        """F and the integrals (ia|jb) [i, j][a][b] of all occupied pairs in these vectors."""
        self.reference, self.least = reference, least
        small = reference.basis.eps/2**60
        self.levels, u = jacobi(matrix, small)
        self.vectors, self.m = combined(vectors, u), len(vectors)
        self.g = {k: times(turned(u), times(x, u)) for k, x in integrals.items()}

    @staticmethod
    def of(reference, functions):
        """The space of functions by Gram-Schmidt, and how many of them are dependent."""
        limit = 1024*len(functions)*reference.basis.eps
        vectors, projected, left_out = [], [], [0, 0]
        for f in functions:
            for a in reference.c+reference.c:
                f = [x-y*s for s in [dot(a, f)] for x, y in zip(f, a)]
            if dot(f, f) <= limit:
                left_out[0] += 1
                continue
            f = first = normalized(f)
            for a in vectors+vectors:
                f = [x-y*s for s in [dot(a, f)] for x, y in zip(f, a)]
            if dot(f, f) <= limit:
                left_out[1] += 1
                continue
            projected.append(first)
            vectors.append(normalized(f))
        overlap = [[float(dot(a, b)) for b in projected] for a in projected]
        least = jacobi(overlap, 1e-13)[0][0]
        images, potentials = zip(*[reference.fock(x) for x in vectors])
        matrix = [[dot(a, f) for f in images] for a in vectors]
        occupied, integrals = range(len(reference.c)), {}
        for i in occupied:
            left = [list(map(mul, a, reference.c[i])) for a in vectors]
            for j in occupied:
                if i <= j:
                    integrals[i, j] = [[dot(a, v[j]) for v in potentials] for a in left]
        return Space(reference, vectors, matrix, integrals, least), left_out

    def energy(self, frozen):
        """Pair energies {(i, j): (e_S, e_T)}, amplitudes, density of the virtual functions."""
        e, m, result, amplitudes = self.reference.levels, range(self.m), {}, {}
        density = [[ZERO]*self.m for _ in m]
        for (i, j), g in self.g.items():
            if i < frozen:
                continue
            t = [[g[a][b]/(e[i]+e[j]-self.levels[a]-self.levels[b]) for b in m] for a in m]
            parts = []
            for sign in (1, -1):
                parts.append(sum((g[a][b]+sign*g[b][a])*(t[a][b]+sign*t[b][a]) for a in m for b in m)/4)
            result[i, j], amplitudes[i, j] = parts, t
            for u in (t, turned(t)) if i != j else (t,):  # the pairs i, j and j, i
                w = [[2*u[a][b]-u[b][a] for b in m] for a in m]
                for part in (times(w, turned(u)), times(turned(w), u)):
                    density = [[x+y for x, y in zip(r, s)] for r, s in zip(density, part)]
        return result, amplitudes, density

    def natural(self, frozen):
        values, u = jacobi(self.energy(frozen)[2], self.reference.basis.eps/2**60)
        return values[::-1], [r[::-1] for r in u]

    def cut(self, u, kept):
        """The space of the first columns of X u."""
        u = [r[:kept] for r in u]
        diagonal = [[e*v for v in r] for e, r in zip(self.levels, u)]
        return Space(self.reference, combined(self.vectors, u), times(turned(u), diagonal),
                     {k: times(turned(u), times(g, u)) for k, g in self.g.items()}, self.least)

    def limits(self, frozen):
        """Limits of the levels, of e_S and e_T of each pair and of the occupations."""
        b, r = self.reference.basis, self.reference
        share = b.count*b.eps/Decimal(self.least).sqrt()
        level = max(map(abs, self.levels+r.levels))
        e, amplitudes, _ = self.energy(frozen)
        pairs, density = {}, ZERO
        for k in e:
            g, t = size(self.g[k]), size(amplitudes[k])
            gap = 2*self.levels[0]-r.levels[k[0]]-r.levels[k[1]]
            pairs[k] = share*4*(t*g+t*t*level)
            density += (1 if k[0] == k[1] else 2)*8*t*share*(g+4*t*level)/gap
        return share*level, pairs, density

    def lowest_curvature(self):
        """Smallest eigenvalue of the projected derivative of the residual, G3, for changes in this
        space: (e_a - e_i) + 4 (ai|bj) - (ab|ij) - (aj|bi)."""
        r, x, m = self.reference, self.vectors, range(self.m)
        n_o = range(len(r.c))
        rows = {}
        for i in n_o:
            for j in n_o:
                w = r.occupied_potential(i, j)
                g = self.g[i, j] if i <= j else turned(self.g[j, i])
                for a in m:
                    left = list(map(mul, x[a], w))
                    for b in m:
                        value = 4*g[a][b]-dot(left, x[b])-g[b][a]
                        if (i, a) == (j, b):
                            value += self.levels[a]-r.levels[i]
                        rows.setdefault((i, a), []).append(float(value))
        return Decimal(jacobi(list(rows.values()), 1e-10)[0][0])


# Production ---------------------------------------------------------------------------------------

def dyadic(x, bits=None):
    """The text of the number, binary digits and exponent, of the type that is nearest to x. A Decimal here can have fewer digits
    than the binary number that it stands for, and gives it back."""
    x = read_gausslet.nearest(x, bits or dyadic.bits)
    return f'{x.numerator:b}p{1-x.denominator.bit_length()}'


class Answer:
    def __init__(self, text):
        self.text, self.words, self.at = text, text.split(), 0

    def word(self):
        self.at += 1
        return self.words[self.at-1]

    def count(self):
        return int(self.word())

    def number(self):
        m, e = self.word().split('p')
        return Decimal(int(m, 2))*Decimal(2)**int(e)

    def numbers(self, n):
        return [self.number() for _ in range(n)]

    def vectors(self, n):
        result = []
        for _ in range(n):
            result.append(self.numbers(self.count()))
        return result

    def end(self):
        check(self.at == len(self.words), 'an answer has more words')


class Probe:
    def __init__(self, path, bits):
        self.process = subprocess.Popen([path, str(bits)], stdin=subprocess.PIPE,
                                        stdout=subprocess.PIPE, text=True)

    def ask(self, command):
        self.process.stdin.write(command+'\n')
        self.process.stdin.flush()
        answer = Answer(self.process.stdout.readline())
        check(answer.words, f'the probe ended at {command[:60]}')
        if answer.words[0] != 'error':
            check(answer.word() == command.split()[0], answer.text[:200])
        return answer

    def good(self, command):
        answer = self.ask(command)
        check(answer.words[0] != 'error', f'{command[:60]}: {answer.text}')
        return answer

    def refused(self, command, kind, part):
        text = self.ask(command).text.strip()
        check(text.startswith(f'error {kind} ') and part in text, f'{command[:60]}: {text[:200]}')

    def close(self):
        self.process.stdin.close()
        check(self.process.wait() == 0, 'exit status of the probe')


class Found:
    """What production says about a space."""

    def __init__(self, answer, pairs=None):
        n = answer.count()
        self.gap, self.defect = answer.number(), answer.number()
        self.levels = answer.numbers(n)
        self.pairs = {}
        for _ in range(answer.count()):
            key = answer.count(), answer.count()
            self.pairs[key] = answer.numbers(2)
        self.opposite, self.same, self.total = answer.numbers(3)
        self.vectors = answer.vectors(n)
        if answer.count():
            self.images = answer.vectors(n)
            self.g = {k: turned(answer.vectors(n)) for k in self.pairs}
            self.t = {k: turned(answer.vectors(n)) for k in self.pairs}
        answer.end()


class Shares:
    """Largest share of each limit."""

    def __init__(self):
        self.worst = {}

    def within(self, label, found, exact, limit):
        share = float(abs(found-exact)/limit)
        self.worst[label] = max(self.worst.get(label, 0), share)
        check(share <= 1, f'{label}: {float(found)!r} for {float(exact)!r}, {share:.3g} of the limit')

    def show(self, title):
        print(f'{title}:', ', '.join(f'{k} {v:.1g}' for k, v in self.worst.items()))


def shells_text(shells, basis):
    parts = [f'{a} {l} {len(x)} '+' '.join(dyadic(basis.exact(v)) for v in x) for a, l, x in shells]
    return f'{len(shells)} '+' '.join(parts)


def export(args, name, directory):
    """The output document of mahoqc-gausslet-scf for a set."""
    nuclei, start, more, _, _ = SETS[name]
    more = dict(more)
    sites = more.pop('sites', None)
    value = {'schema': {'name': 'mahoqc-input', 'version': 2},
             'system': {'geometry': {'unit': 'bohr', 'atoms': [
                 {'element': e, 'position': [0, 0, z]} for e, z in nuclei]},
                 'charge': more.pop('charge', 0), 'multiplicity': 1},
             'method': {'name': 'rhf'}, 'numerics': {'scalar_type': TYPES[args.bits]},
             'gausslet': {'line': 'w652-1', 'strength': '0.6', 'core_factor': 1, 'spacing': 10,
                          'box': {'sites': sites} if sites else {'margin': 4}, 'on_sites': 'both',
                          'integral_bits': 12 if args.bits == 24 else 20,
                          'coulomb_sum': FEW if sites else FINE,
                          'start': [{'atom': a, 'exponent': x} for a, x in start]} | more}
    if name[:2] == 'S8' and args.bits == 24:  # as in the tests of the program
        value['numerics']['thresholds'] = {'gausslet_residual': 0.1}
    return run(args.program, value, Path(directory)/f'{name}.json')


def run(program, value, path):
    """The output document beside its input. The path of the output is returned."""
    source = path.with_suffix('.in.json')
    source.write_text(json.dumps(value))
    done = subprocess.run([program, str(source)], capture_output=True, text=True)
    path.write_text(done.stdout)
    check(done.returncode == 0, f'{path.name}: {done.stdout[-600:]} {done.stderr}')
    return path


# Tests --------------------------------------------------------------------------------------------

def compare(shares, found, expected, frozen, label=''):
    """One space of production with that of the dense program."""
    basis, reference = expected.reference.basis, expected.reference
    level, pairs, _ = expected.limits(frozen)
    check(len(found.levels) == expected.m, f'{label} {len(found.levels)} functions for {expected.m}')
    for a, b in zip(found.levels, expected.levels):
        shares.within('levels', a, b, level)
    e = expected.energy(frozen)[0]
    check(found.pairs.keys() == e.keys(), f'pairs {found.pairs.keys()}')
    weight = {k: 1 if k[0] == k[1] else 2 for k in e}
    for k in e:
        for part, name in enumerate(('singlet', 'triplet')):
            shares.within(name, found.pairs[k][part], e[k][part], pairs[k])
    whole = 2*sum(weight[k]*(pairs[k]) for k in e)
    opposite = sum(weight[k]*(e[k][0]+e[k][1]) for k in e)
    total = sum(weight[k]*(e[k][0]+3*e[k][1]) for k in e)
    shares.within('opposite spin', found.opposite, opposite, whole)
    shares.within('same spin', found.same, total-opposite, whole)
    shares.within('energy', found.total, total, 2*whole)
    # The vectors of production: orthonormal, no occupied part, in the space.
    limit = 1024*basis.eps
    for a, x in enumerate(found.vectors):
        for b in range(a+1):
            shares.within('orthonormal', dot(x, found.vectors[b]), Decimal(int(a == b)), limit)
        for c in reference.c:
            shares.within('orthogonal', dot(x, c), ZERO, limit)
    check(found.defect <= limit, 'defect')
    outside = Decimal(expected.least).sqrt()
    if expected.m < basis.n-len(reference.c):
        for x in found.vectors:
            rest = [v-w for v, w in zip(x, combined(expected.vectors, [[dot(q, x)] for q in
                                                                       expected.vectors])[0])]
            shares.within('span', size([rest]), ZERO, limit/outside)
    scale = max([ONE]+[abs(x) for x in reference.levels+expected.levels])
    gap = max(8*(2*basis.eps).sqrt()*scale, 4*reference.residual)
    shares.within('gap', found.gap, gap, gap/1000)
    return total, 2*whole


def dense_elements(shares, found, space, frozen):
    """F x_a, (ia|jb) and the amplitudes of production, element by element, with the sums of absolute
    terms. All are in the vectors of production and for its occupied orbitals, each with one sign for
    all pairs. The amplitudes are judged by the signed equation of GMP-EQ-005, (e_i+e_j-e_a-e_b)
    tau_ab = (ia|jb), with integrals and levels of this program: a the function of i, b that of j."""
    reference, levels, level = space.reference, space.levels, space.limits(frozen)[0]
    basis = reference.basis
    _, two, positive = basis.dense
    share = 4*(basis.count+4*len(found.levels))*basis.eps
    absolute = [[abs(v) for v in r] for r in two]
    c = reference.c
    c_size = [[abs(v) for v in x] for x in c]
    phi_size = [2*sum(dot(r, [v*v for v in x]) for x in c) for r in absolute]
    for x, image in zip(found.vectors, found.images):
        exact, _ = reference.fock(x)
        x = [abs(v) for v in x]
        for i, value in enumerate(image):
            limit = dot(positive[i], x)+phi_size[i]*x[i]
            limit += sum(o[i]*dot(absolute[i], list(map(mul, o, x))) for o in c_size)
            shares.within('F x', value, exact[i], share*limit)
    for (i, j), g in found.g.items():
        right = [[basis.potential(list(map(mul, c[j], x))) for x in found.vectors],
                 [[dot(r, [abs(u*v) for u, v in zip(c[j], x)]) for r in absolute] for x in found.vectors]]
        left = [list(map(mul, c[i], x)) for x in found.vectors]
        exact = [[dot(a, v) for v in right[0]] for a in left]
        limit = [[dot(map(abs, a), v) for v in right[1]] for a in left]
        limit = max(map(max, limit))  # the rotation adds rows and columns
        sign = reference.signs[i]*reference.signs[j]
        pair, tau = reference.levels[i]+reference.levels[j], found.t[i, j]
        for a, r in enumerate(g):
            for b, value in enumerate(r):
                shares.within('(ia|jb)', value, sign*exact[a][b], share*limit)
                shares.within('amplitudes', (pair-levels[a]-levels[b])*tau[a][b], sign*exact[a][b],
                              share*limit+4*level*abs(tau[a][b]))


def compare_functions(shares, probe, basis, shells):
    """Functions at the sites, each up to its norm and sign. Returns those of this program."""
    answer = probe.good(f'functions {shells_text(shells, basis)}')
    functions, given = basis.functions(shells), answer.vectors(answer.count())
    check(len(given) == len(functions), 'number of functions')
    for f, x in zip(functions, given):
        x = normalized(x)
        sign = 1 if dot(f, x) > 0 else -1
        for a, b in zip(f, x):
            shares.within('functions', sign*b, a, 1024*basis.eps)
    return functions


def compare_cut(shares, probe, space, frozen, request):
    """One cut of the present space in both programs.

    The kept functions of production can mix with those that it drops, by the error of the density over
    the distance of the occupations. So its space is judged by the occupation that it has, the largest
    one that is possible for so many functions, which such a mixture lowers in second order only. The
    energies are then those of this space in the dense program."""
    occupations, u = space.natural(frozen)
    limit = space.limits(frozen)[2]
    equal = 1024*space.m*space.reference.basis.eps*occupations[0]
    kind, value = request
    kept = min(value, space.m) if kind == 'count' else sum(n >= value for n in occupations)
    asked = kept
    while 0 < kept < space.m and occupations[kept-1]-occupations[kept] < equal:
        kept -= 1
    print('occupations', ' '.join(f'{float(n):.3g}' for n in occupations), f'keep {kept} for {asked}')
    small = space.reference.basis.dense is not None
    answer = probe.good(f'cut {int(small)} {kind} '+(str(value) if kind == 'count' else dyadic(value)))
    for exact, found in zip(occupations, answer.numbers(answer.count()), strict=True):
        shares.within('occupations', found, exact, limit)
    found = Found(answer)
    check(len(found.levels) == kept, f'{len(found.levels)} functions are kept, not {kept}')
    columns = []  # the kept vectors in those of the dense space, orthonormal in all digits
    for x in found.vectors:
        x = [dot(q, x) for q in space.vectors]
        for c in columns+columns:
            x = [v-w*k for k in [dot(c, x)] for v, w in zip(x, c)]
        columns.append(normalized(x))
    density = space.energy(frozen)[2]
    held = sum(dot(x, [dot(r, x) for r in density]) for x in columns)
    shares.within('occupation kept', held, sum(occupations[:kept]), limit)
    cut = space.cut(turned(columns), kept)
    compare(shares, found, cut, frozen, 'cut')
    if small:
        dense_elements(shares, found, cut, frozen)
    return cut, found, asked-kept


def test_set(args, name, directory):
    shares = Shares()
    path = export(args, name, directory)
    basis = Basis(path)
    reference = Reference(basis)
    shells, cuts = SETS[name][3:]
    probe = Probe(args.probe, args.bits)
    check(probe.good(f'read {path}').text.split()[1:] == [str(basis.n), str(len(basis.orbitals))], 'sizes')

    limit = dyadic(basis.exact(max(basis.residual_limit, 100*basis.count*basis.eps)))
    reference.take_signs(probe.good(f'reference 0 {limit}'))
    answer = probe.good(f'reference 0 {limit}')
    n_o = len(basis.orbitals)
    share = basis.count*basis.eps
    level = max(map(abs, reference.levels))
    shares.within('residual', answer.number(), reference.residual, 10*share*max(level, ONE)*n_o)
    for a, b in zip(answer.numbers(n_o), reference.levels):
        shares.within('occupied levels', a, b, share*max(level, ONE)*10)
    u, c = answer.vectors(n_o), answer.vectors(n_o)
    turned_given = combined(basis.orbitals, turned(u))
    for a in range(n_o):
        sign = reference.signs[a]
        distance = min([abs(reference.levels[a]-e) for b, e in enumerate(reference.levels) if b != a]
                       or [ONE])
        for i in range(basis.n):
            shares.within('rotation', c[a][i], turned_given[a][i], 16*n_o*basis.eps)
            shares.within('canonical', sign*c[a][i], reference.c[a][i],
                          16*basis.eps+10*share*max(level, ONE)/distance)
    phi = answer.numbers(answer.count())
    for a, b in zip(phi, reference.phi):
        shares.within('potential', a, b, share*max(reference.phi))
    answer.end()

    # Functions at the sites, each up to its norm and sign.
    functions = compare_functions(shares, probe, basis, shells)
    small = basis.dense is not None
    space, left_out = Space.of(reference, functions)
    answer = probe.good(f'space {int(small)}')
    check([answer.count(), answer.count()] == left_out, f'{left_out} functions left out')
    found = Found(answer)
    first, _ = compare(shares, found, space, 0)
    if small:
        dense_elements(shares, found, space, 0)
    one, found, dropped = compare_cut(shares, probe, space, 0, ('count', cuts[0]))
    two, found, more = compare_cut(shares, probe, one, 0, ('count', cuts[1]))
    if name in ('S1', 'S3'):  # p functions with three equal occupations
        check(dropped+more > 0, 'no cut through a set of equal occupations')
    print(f'{name}: {space.m}, {one.m}, {two.m} functions; {float(1000*first):.6f} mEh, least overlap '
          f'{space.least:.2g}, residual {float(reference.residual):.2g}, levels '
          f'{[round(float(e), 3) for e in reference.levels]} {float(space.levels[0]):.3f}')
    if name[:2] != 'S8' or args.bits != 24:  # its residual is too large there
        compare_posthf(shares, probe, two, found, 0)

    # A frozen core. The projector still has all occupied orbitals.
    if n_o > 1:
        reference.take_signs(probe.good(f'reference 1 {limit}'))
        answer = probe.good('space 0')
        answer.count(), answer.count()
        compare(shares, Found(answer), space, 1, 'frozen')
        occupations, _ = space.natural(1)
        # By the smallest occupation, between two that differ.
        k = max(range(1, space.m), key=lambda p: occupations[p-1]/occupations[p]
                if occupations[p] > occupations[0]/10**4 else ZERO)
        middle = basis.exact((occupations[k-1]+occupations[k])/2)
        one, found, _ = compare_cut(shares, probe, space, 1, ('occupation', middle))
        check(one.m == k, 'cut by occupation')
        if name[:2] != 'S8' or args.bits != 24:
            compare_posthf(shares, probe, one, found, 1)
        if args.bits == 53:  # the given orbitals turned among themselves
            probe.good('turn 0 1')
            probe.good(f'reference 1 {limit}')
            answer = probe.good('space 0')
            answer.count(), answer.count()
            compare(shares, Found(answer), space, 1, 'turned')
    probe.close()
    shares.show(name)


def compare_posthf(shares, probe, space, found, frozen):
    """E(2)[X_act] by posthf::mp2, which solves the determinant again in the space and can relax."""
    reference, basis = space.reference, space.reference.basis
    answer = probe.good('posthf')
    m, energies = answer.count(), answer.numbers(3)
    n_o = len(reference.c)
    check(m == n_o+space.m, 'functions of posthf')
    solved = answer.vectors(n_o)
    answer.end()
    curvature = space.lowest_curvature()
    check(curvature > 0, 'the determinant is no minimum in the space')
    # `scf` ends at its own threshold for the largest element, e^(3/4).
    residual = reference.residual+m*(2*basis.eps)**Decimal('0.75')
    _, pairs, _ = space.limits(frozen)
    rounding = 2*sum(4*v for v in pairs.values())
    for value, own in zip(energies, (found.opposite, found.same, found.total)):
        shares.within('posthf', value, own, rounding+8*abs(found.total)*residual/curvature)
    projector = [[sum(c[p]*c[q] for c in solved)-(p == q < n_o) for q in range(m)] for p in range(m)]
    shares.within('occupied space', size(projector), ZERO,
                  2*residual/curvature+basis.count*basis.eps)


def whole_energy(reference, frozen):
    """E(2) of the whole basis from GMP-EQ-002 without any orbital list: an approximate inverse from
    a diagonalization with float numbers corrects the solution until it has all digits. Returns
    pair energies and the norms of the integrals and amplitudes."""
    basis, c = reference.basis, reference.c
    n, sites = basis.n, range(basis.n)
    one, two, _ = basis.dense
    fock = [[one[i][k]-sum(o[i]*two[i][k]*o[k] for o in c)+(reference.phi[i] if i == k else ZERO)
             for k in sites] for i in sites]

    # Orthonormal in all digits here, for one projector whose square is itself.
    c, given = [], c
    for x in given:
        for o in c+c:
            x = [v-w*k for k in [dot(o, x)] for v, w in zip(x, o)]
        c.append(normalized(x))

    def projected(m):
        """Pi m Pi."""
        for _ in range(2):  # from the right, and after the exchange of rows and columns again
            right = [[dot(o, r) for r in m] for o in c]
            m = turned([[v-sum(r[i]*o[k] for r, o in zip(right, c)) for k, v in enumerate(row)]
                        for i, row in enumerate(m)])
        return m
    fock = projected(fock)
    # The occupied orbitals far above, where nothing couples to them.
    high = 4*max(sum(map(abs, r)) for r in fock)
    levels, u = jacobi([[float(v+high*sum(o[i]*o[k] for o in c)) for k, v in enumerate(r)]
                        for i, r in enumerate(fock)], 1e-14)
    check(levels[0] > float(reference.levels[-1]), 'a level of the whole space below an occupied one')
    v = turned(u)
    result, norms = {}, {}
    for i in range(frozen, len(c)):
        for j in range(i, len(c)):
            g = projected([[given[i][a]*two[a][b]*given[j][b] for b in sites] for a in sites])
            pair = reference.levels[i]+reference.levels[j]
            t = [[ZERO]*n for _ in sites]
            for _ in range(40):
                left, right = times(fock, t), times(t, fock)
                rest = [[a+b+d-pair*e for a, b, d, e in zip(*rows)] for rows in zip(g, left, right, t)]
                left = size(rest)
                if left <= size(g)*basis.eps/2**50:
                    break
                scale = max(max(map(abs, r)) for r in rest)
                w = times(times(v, [[float(x/scale) for x in r] for r in rest]), u)
                w = [[x/(float(pair)-a-b) for x, b in zip(r, levels)] for r, a in zip(w, levels)]
                w = times(times(u, w), v)
                t = projected([[a+scale*Decimal(b) for a, b in zip(r, s)] for r, s in zip(t, w)])
            else:
                check(False, 'the pair equation does not converge')
            back = turned(t)
            result[i, j] = [sum(dot([x+s*y for x, y in zip(*r)], [x+s*y for x, y in zip(*q)])
                                for r, q in zip(zip(g, turned(g)), zip(t, back)))/4 for s in (1, -1)]
            norms[i, j] = size(g), size(t)
    return result, norms


def test_whole(args, name, directory):
    shares = Shares()
    path = export(args, name, directory)
    basis = Basis(path)
    reference = Reference(basis)
    probe = Probe(args.probe, args.bits)
    probe.good(f'read {path}')
    probe.good(f'reference 0 {dyadic(basis.exact(max(basis.residual_limit, 100*basis.count*basis.eps)))}')
    # More functions: the energy falls each time.
    energies = []
    shells = [(0, 0, ['0.5', '3']), (0, 1, ['0.7']), (0, 2, ['1'])]
    for k in range(1, 4):
        probe.good(f'functions {shells_text(shells[:k], basis)}')
        answer = probe.good('space 0')
        answer.count(), answer.count()
        energies.append(Found(answer).total)
    probe.good('units')
    answer = probe.good('space 0')
    left_out = answer.count(), answer.count()
    found, n_o = Found(answer), len(reference.c)
    check(sum(left_out) == n_o and len(found.levels) == basis.n-n_o, f'whole space: {left_out}')
    energies.append(found.total)
    check(all(b < a for a, b in zip(energies, energies[1:])), f'energies {energies}')
    expected, norms = whole_energy(reference, 0)
    level = max(map(abs, found.levels))
    total = limit = ZERO
    for k, (g, t) in norms.items():
        weight = 1 if k[0] == k[1] else 2
        one = 4*basis.count*basis.eps*(t*g+t*t*level)
        for part, name_of in enumerate(('singlet', 'triplet')):
            shares.within(name_of, found.pairs[k][part], expected[k][part], one)
        total += weight*(expected[k][0]+3*expected[k][1])
        limit += 4*weight*one
    shares.within('energy', found.total, total, limit)
    probe.close()
    print(f'{name}: whole space {float(1000*total):.6f} mEh; spaces '
          f'{[round(float(1000*e), 4) for e in energies]}')
    shares.show(name)


def test_limits(args, directory):
    path = export(args, 'S3', directory)
    basis = Basis(path)
    reference = Reference(basis)
    n = basis.n
    probe = Probe(args.probe, args.bits)
    probe.good(f'read {path}')
    good = f'reference 0 {dyadic(basis.exact(max(basis.residual_limit, 100*basis.count*basis.eps)))}'
    invalid, numerical = 'invalid_input', 'numerical_failure'
    for command, kind, part in (
            ('reference 1 1p0', invalid, 'All occupied orbitals are frozen'),
            ('reference -1 1p0', invalid, 'Negative number'),
            ('reference 0 0p0', invalid, 'limit of the residual'),
            (f'reference 0 1p{-2*args.bits-900}' if args.bits > 24 else 'reference 0 1p-120', numerical,
             'Residual of the occupied orbitals above the limit'),
            ('functions 1 1 0 1 1p0', invalid, 'No such nucleus'),
            ('functions 1 0 7 1 1p0', invalid, 'Angular momentum'),
            ('functions 1 0 -1 1 1p0', invalid, 'Angular momentum'),
            ('functions 1 0 0 1 0p0', invalid, 'Invalid exponent'),
            ('functions 1 0 0 0', invalid, 'No exponent'),
            ('functions 0', invalid, 'No virtual function'),
            ('sizes 1 1 5', invalid, 'No active occupied orbital'),
            (f'sizes 1 0 {2**40}', 'unsupported', 'not representable')):
        probe.refused(command, kind, part)
    reference.take_signs(probe.good(good))

    # Every degree. The sites are at different distances on an axis, so no harmonic vanishes.
    shares = Shares()
    compare_functions(shares, probe, basis, [(0, l, ['1']) for l in range(7)])

    # Dropped functions: the occupied orbital itself, one that is zero at every site, and one twice.
    def column(x):
        return ' '.join(map(dyadic, x))
    shells = [(0, 0, ['0.5', '3', '0.5']), (0, 1, ['0.7'])]
    probe.good(f'functions {shells_text(shells, basis)}')
    probe.good(f'columns 2 {column(basis.orbitals[0])} {column([ZERO]*n)}')
    functions = basis.functions(shells)+[basis.orbitals[0]]
    space, left_out = Space.of(reference, functions)
    check(left_out == [1, 1], f'dense program: {left_out}')
    answer = probe.good('space 0')
    check((answer.count(), answer.count()) == (2, 1), f'left out: {answer.words[1:3]}')
    compare(shares, Found(answer), space, 0)
    # The three p functions have the largest occupations, and these are equal.
    occupations = space.natural(0)[0]
    print(f'occupations {[float(x) for x in occupations]}')
    probe.refused('cut 0 count 0', invalid, 'No virtual orbital is kept')
    probe.refused(f'cut 0 occupation {dyadic(2)}', invalid, 'No virtual orbital is kept')
    probe.refused('cut 0 occupation 0p0', invalid, 'smallest occupation')
    check(occupations[0]-occupations[2] < occupations[0]*Decimal('1e-4') < occupations[2]-occupations[3],
          'the first set does not have three functions')
    for most in (1, 2):
        probe.refused(f'cut 0 count {most}', invalid, 'larger than the cut')
    compare_cut(shares, probe, space, 0, ('count', 3))
    probe.good(f'columns 1 {column([ZERO]*(n-1)+[ONE])}')
    probe.good(f'functions 1 0 1 1 1p{40 if args.bits == 24 else 200}')  # zero at every site
    probe.refused('space 0', invalid, 'No independent virtual function')
    # Orbitals that are not the lowest ones, and orbitals that are not orthonormal.
    other = export(args, 'S8', directory)
    probe.good(f'read {other}')
    probe.good(f'reference 0 {dyadic(Basis(other).residual_limit)}')
    probe.good('functions 1 0 1 1 1p0')
    probe.refused('space 0', numerical, 'Lowest virtual level not above')
    probe.good(f'read {path}')
    high = basis.functions([(0, 1, ['0.7'])])[0]
    rounded = [basis.exact(x) for x in high]
    probe.good(f'orbitals 1 {column(rounded)}')
    probe.good(f'reference 0 {dyadic(2**20)}')
    probe.good(f'functions {shells_text(shells, basis)}')
    probe.refused('space 0', numerical, 'Lowest virtual level not above')
    probe.good(f'orbitals 1 {column([2*x for x in rounded])}')
    probe.refused(f'reference 0 {dyadic(2**20)}', numerical, 'not orthonormal')
    # A frozen and an active orbital with equal levels, those of x and y. The function at one site only is
    # so high that no other gap is too small, as the same space without a frozen orbital shows.
    x, _, y = basis.functions([(0, 1, ['1.5'])])
    probe.good(f'orbitals 2 {column(map(basis.exact, x))} {column(map(basis.exact, y))}')
    probe.good('functions 1 0 0 1 1p10')
    probe.good(f'reference 0 {dyadic(2**20)}')
    probe.good('space 0')
    probe.good(f'reference 1 {dyadic(2**20)}')
    probe.refused('space 0', numerical, 'First active level not above the last frozen one')

    # Planned bytes against those in use, with and without cuts.
    many = [(0, 0, ['0.3', '1', '3']), (0, 1, ['0.5', '2']), (0, 2, ['0.5', '2'])]  # two batches
    cases = [('S3', SETS['S3'][3]), ('S3', many), ('S8', SETS['S8'][3])]
    if args.bits < 113:
        cases.append(('S1', SETS['S1'][3]))
    for name, shells in cases:
        target = path if name == 'S3' else export(args, name, directory)
        for frozen, first, second in ((0, 0, 0), (0, 6, 0), (0, 6, 4), (int(name == 'S8'), 100, 100)):
            probe.good(f'read {target}')
            answer = probe.good(f'memory {shells_text(shells, basis)} {frozen} {first} {second}')
            peak, total = answer.count(), answer.count()
            print(f'{name}, cuts {first} and {second}: {peak} of {total} bytes; parts {answer.words[3:]}')
            check(peak <= total, 'more bytes in use than planned')
    probe.close()
    shares.show('limits')


# He at the strength 0.35. Functions: first exponent, ratio and number for each l; six digits after the
# point.
HE = {'geometry': {'unit': 'bohr', 'atoms': [{'element': 'He', 'position': [0, 0, 0]}]},
      'charge': 0, 'multiplicity': 1}
HE_EXPONENTS = {l: [str(round(Decimal(a)*Decimal(q)**k, 6)) for k in range(n)] for l, (a, q, n) in
                enumerate([('0.12', '2.4', 11), ('0.3', '2.3', 8), ('0.6', '2.4', 7), ('1', '2.5', 6)])}


def he_grid(args, directory):
    return run(args.program, {
        'schema': {'name': 'mahoqc-input', 'version': 2}, 'system': HE, 'method': {'name': 'rhf'},
        'numerics': {'scalar_type': 'binary64'},
        'gausslet': {'line': 'w652-1', 'strength': '0.35', 'core_factor': 1, 'spacing': 10,
                     'box': {'margin': 10}, 'on_sites': 'both', 'integral_bits': 40,
                     'coulomb_sum': {'tolerance': '1e-7', 'range': 40, 'last_node': 2000},
                     'start': [{'atom': 0, 'exponent': 2}, {'atom': 0, 'exponent': 1}]}},
        Path(directory)/'grid.json')


def he_space(args, grid):
    """The probe with the space of all functions, how many were left out, and the space."""
    results = json.loads(grid.read_text(), parse_float=str)['results']
    probe = Probe(args.probe, 53)
    probe.good(f'read {grid}')
    residual = Decimal(2*float(results['solver']['residual']['value']))
    probe.good(f'reference 0 {dyadic(residual)}')
    text = [f'0 {l} {len(xs)} '+' '.join(dyadic(Decimal(float(x))) for x in xs)
            for l, xs in HE_EXPONENTS.items()]
    probe.good(f'functions {len(text)} '+' '.join(text))
    answer = probe.good('space 0')
    left_out = answer.count(), answer.count()
    return probe, left_out, Found(answer)


def test_same(args, directory):
    """The virtual functions of a Gaussian basis: docs/verification/gausslet-mp2.md, "Measurements"."""
    exponents = HE_EXPONENTS
    schema, numerics = {'name': 'mahoqc-input', 'version': 2}, {'scalar_type': 'binary64'}
    start = time.monotonic()
    grid = he_grid(args, directory)
    shells = [{'atom': 0, 'angular_momentum': l, 'exponents': [x], 'coefficients': [1]}
              for l, xs in exponents.items() for x in xs]
    middle = time.monotonic()
    gaussian = run(args.mp2, {
        'schema': schema, 'system': HE, 'method': {'name': 'rhf'}, 'mp2': {'memory_mib': 20000}, 'numerics': numerics |
        {'thresholds': {'overlap_eigenvalue': '1e-7'}},
        'basis': {'functions': 'spherical', 'shells': shells}}, Path(directory)/'gaussian.json')
    end = time.monotonic()
    expected = Decimal(json.loads(gaussian.read_text(), parse_float=str)
                       ['results']['mp2']['correlation']['value'])
    results = json.loads(grid.read_text(), parse_float=str)['results']
    probe, left_out, found = he_space(args, grid)
    probe.close()
    difference = 1000*(found.total-expected)
    print(f'He, {results["basis"]["functions"]} functions, {len(found.levels)} virtual, left out {left_out}: '
          f'{1000*found.total:.5f} mEh, mahoqc-mp2 {1000*expected:.5f} mEh, difference {difference:.5f}; '
          f'{middle-start:.1f} s, {end-middle:.1f} s, {time.monotonic()-end:.1f} s')
    check(left_out == (0, 1) or left_out == (0, 0) or left_out == (1, 0), 'functions left out')
    check(abs(difference) <= Decimal('0.02'), 'the energies differ by more than 0.02 mEh')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('test', choices=['set', 'whole', 'limits', 'same'])
    parser.add_argument('names', nargs='*', help='sets')
    parser.add_argument('--bits', type=int, default=53, choices=TYPES)
    parser.add_argument('--program', required=True, help='mahoqc-gausslet-scf')
    parser.add_argument('--probe', required=True, help='test_gausslet_mp2')
    parser.add_argument('--mp2', help='mahoqc-mp2, for `same`')
    args = parser.parse_args()
    dyadic.bits = args.bits
    getcontext().prec = math.ceil((args.bits+64)*math.log10(2))+4
    getcontext().Emin, getcontext().Emax = -999999999, 999999999
    with tempfile.TemporaryDirectory() as directory:
        if args.test in ('set', 'whole'):
            check(args.names, 'no set')
            for name in args.names:
                (test_set if args.test == 'set' else test_whole)(args, name, directory)
        else:
            (test_limits if args.test == 'limits' else test_same)(args, directory)


if __name__ == '__main__':
    main()
