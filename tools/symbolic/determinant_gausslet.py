#!/usr/bin/env python3
"""Independent verification of one closed-shell determinant in the product basis (G3, part A).

Equations: GRH-EQ-002, GRH-EQ-003, GRH-EQ-004, GRH-EQ-005 and GRH-EQ-010 of the formulation;
GRH-EQ-105, GRH-EQ-106 and GRH-EQ-107 of docs/derivations/gausslet/gausslet-rhf.md with
GPB-EQ-105, GPB-EQ-107 and GPB-EQ-114. Criteria: docs/verification/gausslet-rhf.md, part A.
This is numerics, not symbolic proof.

The probe prints numbers of production only. This program owns all expected values:

actions     h and V as complete matrices from the stored factors by an own index loop, in higher
            precision; energies, Fock action and residual from them;
derivative  the five-point rule with this energy, in integers;
order       the plain operations on integers, each rounded to the bits of the type, from the
            images that the operators of G2 give;
fields      GRH-EQ-106 and GRH-EQ-107 again from the records of the factors;
sums        exact dyadic norms, defects and sums that plain sums get wrong;
control     neutral hydrogen with the solver, the quotients and the floor of G2.

Common inputs are the stored factors, which were the subject of G1 and G2.
Assumptions: charges, weights and exponents positive, all numbers real.
"""
import argparse
import math
import random
from operator import mul
from pathlib import Path

from mpmath import mp, mpf

import complete_gausslet as complete
import integrate_gausslet as one
import product_gausslet as product
from integrate_gausslet import check, decode, encode, rounded, within
from interact_gausslet import nearest, plus, times
from product_gausslet import FEW_TERMS, FULL_SUM, Request, Tokens, excess

SEED = 20261228
SITES = (-1, 1), (-2, 1), (-2, 2)
FEW = (-1, 1), (-1, 0), (0, 0)  # six functions, for refusals
THREE = ('1p-3', '11p-1', '101p4'), ('11p-2', '1p0', '101p0')  # sum for the wide types
NARROW = mpf(2)**-18  # a field against its own formula
# Neutral hydrogen in the record of part A of G2: energy and its uncertainty.
HYDROGEN = {'0.35': ('-0.4999692356', '1.6e-9'), '0.28': ('-0.4999921070', '5.4e-9')}


class Setup:
    """Output of `plan` or `sum`."""

    def __init__(self, row, charges):
        t = Tokens(row)
        self.charges, self.shape = charges, [t.int() for _ in range(3)]
        self.sets, self.groups, self.terms = [t.int() for _ in range(3)], t.int(), t.int()
        self.exponents, self.weights = t.numbers(self.terms), t.numbers(self.terms)
        self.projection = [[t.int() for _ in charges] for _ in range(3)]
        t.end()
        self.functions = math.prod(self.shape)
        nx, ny, _ = self.shape
        self.place = [(i % nx, i//nx % ny, i//(nx*ny)) for i in range(self.functions)]

    def action(self):
        """Roundings of the longer of the two actions, from the text of the design of G2."""
        nx, ny, nz = self.shape
        return max(2*(nx+ny)+(self.terms*self.groups+1)*nz+len(self.charges)+2,
                   nx+ny+self.terms*nz+8)


def short(error):
    """An error estimate with 40 bits, so that the probe can take it back."""
    return rounded(error, 40)


class Set:
    """Factors of one axis: values and the absolute errors of their elements."""

    def __init__(self, t=None, n=0):
        if t is None:
            return
        self.n = n
        self.weights, self.weight_error = t.numbers(n), short(t.number()*t.number())
        self.overlap, self.kinetic, self.gaussian, self.pair = (self.several(t) for _ in range(4))

    def several(self, t):
        count = t.int()
        errors = [short(t.number()*t.number()) for _ in range(count)]
        flat = [t.numbers(self.n**2) for _ in range(count)]
        return [([v[j*self.n:(j+1)*self.n] for j in range(self.n)], e)
                for v, e in zip(flat, errors)]

    def words(self):
        text = [self.n, *map(encode, self.weights), encode(self.weight_error)]
        for some in (self.overlap, self.kinetic, self.gaussian, self.pair):
            values = [v for m, _ in some for row in m for v in row]
            text += [len(values), *map(encode, values), len(some), *(encode(e) for _, e in some)]
        return text

    def changed(self, source):
        """Arrays that differ by at most the declared errors, symmetric."""
        def sign():
            return source.choice((-1, 1, mpf(1)/2))
        other = Set()
        other.n = self.n
        other.weights = [w+sign()*self.weight_error for w in self.weights]
        other.weight_error, other.overlap = self.weight_error, self.overlap
        for name in ('kinetic', 'gaussian', 'pair'):
            some = []
            for m, e in getattr(self, name):
                x = [row[:] for row in m]
                for i in range(self.n):
                    for j in range(i+1):
                        x[i][j] = x[j][i] = m[i][j]+sign()*e
                some.append((x, e))
            setattr(other, name, some)
        return other


class Arrays:
    """The factors of three axes, and complete matrices from them by an own index loop."""

    def __init__(self, plan, sets, repulsion):
        self.plan, self.repulsion = plan, repulsion
        self.axes = [sets[s] for s in plan.sets]
        self.sets = sets
        self.weight = [mp.fprod(a.weights[k] for a, k in zip(self.axes, t)) for t in plan.place]

    def gaussian(self, axis, nucleus, term):
        return self.axes[axis].gaussian[term+self.plan.terms*self.plan.projection[axis][nucleus]]

    def loop(self, element):
        n = self.plan.functions
        rows = [[None]*n for _ in range(n)]
        for j, b in enumerate(self.plan.place):
            for i, a in enumerate(self.plan.place[:j+1]):
                rows[i][j] = rows[j][i] = element(i, j, a, b)
        return rows

    def kinetic(self, read=lambda x: x):
        """T."""
        t = [a.kinetic[0][0] for a in self.axes]

        def element(_i, _j, a, b):
            return mp.fsum(read(t[s][a[s]][b[s]]) for s in range(3)
                           if all(a[m] == b[m] for m in range(3) if m != s))
        return self.loop(element)

    def attraction(self, read=lambda x: x):
        """The sum over nuclei and terms, without the sign of the operator."""
        three = [(z*w, *(self.gaussian(s, a, q)[0] for s in range(3)))
                 for q, w in enumerate(self.plan.weights)
                 for a, z in enumerate(self.plan.charges)]
        return self.loop(lambda _i, _j, a, b: mp.fsum(
            w*read(x[a[0]][b[0]]*y[a[1]][b[1]]*z[a[2]][b[2]]) for w, x, y, z in three))

    def interaction(self, read=lambda x: x, shift=0):
        three = [(w, *(x for s in self.axes for x in s.pair[q]))
                 for q, w in enumerate(self.plan.weights)]

        def element(i, j, a, b):
            return mp.fsum(w*(read(x[a[0]][b[0]])+shift*d)*(read(y[a[1]][b[1]])+shift*e) *
                           (read(z[a[2]][b[2]])+shift*f)
                           for w, x, d, y, e, z, f in three)/(self.weight[i]*self.weight[j])
        return self.loop(element)

    def model(self):
        t, v = self.kinetic(), self.attraction()
        return Model(self.repulsion, [[x-y for x, y in zip(a, b)] for a, b in zip(t, v)], t,
                     self.interaction(), 1)

    def positive(self):
        t, v = self.kinetic(abs), self.attraction(abs)
        return Model(self.repulsion, [[x+y for x, y in zip(a, b)] for a, b in zip(t, v)], t,
                     self.interaction(abs), -1)


def inner(x, y):
    return mp.fdot(zip(x, y))


def image(matrix, x):
    return [mp.fdot(zip(row, x)) for row in matrix]


def circle(x, y):
    return [a*b for a, b in zip(x, y)]


class Model:
    """GRH-EQ-002 and GRH-EQ-004 with complete matrices. `sign` is -1 for the sum of absolute
    terms: it takes the magnitudes of all vectors, and the exchange is added."""

    def __init__(self, repulsion, h, t, v, sign):
        self.repulsion, self.h, self.t, self.v, self.sign = repulsion, h, t, v, sign

    def read(self, x):
        return x if self.sign > 0 else list(map(abs, x))

    def coulomb(self, c, x):
        charges = [mp.fsum(v*v for v in site) for site in zip(*c)]
        return circle(self.read(x), image(self.v, charges))

    def exchange(self, c, x):
        x = self.read(x)
        parts = [circle(b, image(self.v, circle(b, x))) for b in map(self.read, c)]
        return [mp.fsum(site) for site in zip(*parts)]

    def fock(self, c, x):
        return [a+2*b-self.sign*d for a, b, d in zip(
            image(self.h, self.read(x)), self.coulomb(c, x), self.exchange(c, x))]

    def parts(self, c):
        """Nuclear, one-electron, kinetic, Coulomb, exchange."""
        c = list(map(self.read, c))
        density = [mp.fsum(v*v for v in site) for site in zip(*c)]
        pairs = [circle(a, b) for a in c for b in c]
        return [self.repulsion, 2*mp.fsum(inner(x, image(self.h, x)) for x in c),
                2*mp.fsum(inner(x, image(self.t, x)) for x in c),
                2*inner(density, image(self.v, density)),
                -self.sign*mp.fsum(inner(q, image(self.v, q)) for q in pairs)]

    @staticmethod
    def total(parts):
        return parts[0]+parts[1]+parts[3]+parts[4]


class Fock:
    """Output of `fock`."""

    def __init__(self, row, n, occupied):
        t = Tokens(row)
        self.parts, self.total = t.numbers(5), t.number()
        self.image = [t.numbers() for _ in range(occupied)]
        self.epsilon = [t.numbers() for _ in range(occupied)]  # columns
        self.residual, self.norm = [t.numbers() for _ in range(occupied)], t.number()
        t.end()
        check(all(len(x) == n for x in self.image+self.residual), 'length of the images')


class Plain:
    """Operations of the type on numbers (m, e) = m 2^e."""

    def __init__(self, p):
        self.p = p

    @staticmethod
    def of(v):
        sign, man, exponent, _ = mpf(v)._mpf_
        return (-int(man) if sign else int(man)), int(exponent) if man else 0

    @staticmethod
    def back(a):
        return mp.ldexp(mpf(a[0]), a[1])

    def times(self, a, b):
        return times(a, b, self.p)

    def plus(self, a, b):
        return plus(a, b, self.p)

    def minus(self, a, b):
        return plus(a, (-b[0], b[1]), self.p)

    def dot(self, x, y):
        total = 0, 0
        for a, b in zip(x, y):
            total = self.plus(total, self.times(a, b))
        return total


class Determinant(product.Product):
    """All checks of one precision."""

    def __init__(self, probe, p, line, others, records=None):
        super().__init__(probe, p, line)
        self.records = records and Path(records)
        self.others = others  # the probes of G2
        self.source = random.Random(SEED)
        self.work = mpf(2)**-max(p, 53)
        print(f'  seed {SEED}')

    # Sets ------------------------------------------------------------------------

    def request(self, name, sites=SITES):
        nuclei = [(2, ('0', '0', '0'))] if name in ('D1', 'atom') else [
            (3, ('0.1', '-0.15', '0.2')), (1, ('0.9', '0.7', '-1.1'))]
        return Request(self.p, nuclei, sites=sites, sums=FEW_TERMS,
                       more=(1, 0) if self.p <= 53 else (2, 0))

    def start(self, request):
        """The plan, in the wide types with three terms. The attribute `shift` of the request
        scales the positions by a power of two inside the probe, which would read them slowly, and
        `terms` has exponents and weights in place of those of the plan."""
        rows = [['shift', request.shift]] if hasattr(request, 'shift') else []
        rows.append(request.words())
        if self.p > 53 or hasattr(request, 'terms'):
            exponents, weights = getattr(request, 'terms', THREE)
            rows.append(['sum', len(exponents), *exponents, len(weights), *weights])
        return rows

    @staticmethod
    def repulsion(request):
        """GEO-EQ-004 from the stored positions."""
        total = mpf(0)
        for k, (z, a) in enumerate(request.nuclei):
            for y, b in request.nuclei[:k]:
                total += z*y/mp.sqrt(mp.fsum((s-t)**2 for s, t in zip(a, b)))
        return total*mpf(2)**-getattr(request, 'shift', 0)

    def psd(self, n, bits=3):
        """B B^T of a random integer matrix, with the trace one at most, and all bits exact."""
        b = [[self.source.randrange(1, 2**bits)*self.source.choice((1, 1, -1)) for _ in range(n)]
             for _ in range(n)]
        m = [[sum(map(mul, x, y)) for y in b] for x in b]
        scale = mpf(2)**-sum(m[i][i] for i in range(n)).bit_length()
        return [[v*scale for v in row] for row in m]

    def declared(self, request, errors=True, scale=1):
        """D4: arrays in which axes, terms, nuclei and sites differ, with known errors. The true
        factors are positive and small enough for the norms that G2 uses. `scale` multiplies T and
        the factors I and P of the axis x."""
        start = self.start(request)
        rows = self.good([*start, ['regular']])
        plan = Setup(rows[-2], request.charges)
        t = Tokens(rows[-1])
        regular = [t.numbers(n) for n in plan.shape]
        size = mpf(2)**-12 if errors else mpf(0)
        sets = []
        for s in range(max(plan.sets)+1):
            axis = plan.sets.index(s)
            new = Set()
            n = new.n = plan.shape[axis]
            new.weights = [rounded(w*self.source.randrange(12, 25)/16, 12) for w in regular[axis]]
            low = mpf(2)**mp.floor(mp.log(min(new.weights), 2))
            new.weight_error = low/1024 if errors else mpf(0)
            defect = size*(axis+1)
            new.overlap = [([[1+defect if i == j else defect/4 for j in range(n)]
                             for i in range(n)], size/4)]
            factor = scale if axis == 0 else mpf(1)
            new.kinetic = [([[16*scale*v for v in row] for row in self.psd(n)],
                            scale*size*(axis+1))]
            new.gaussian, new.pair = [], []
            for k in range(len(set(plan.projection[axis]))*plan.terms):
                new.gaussian.append(([[factor*v/2 for v in row] for row in self.psd(n)],
                                     factor*size*(k % 5+1)/16))
            for z in plan.exponents:
                most = mpf(2)**(mp.floor(mp.log(mp.sqrt(mp.pi/z), 2))-1)
                new.pair.append(([[factor*most*v for v in row] for row in self.psd(n)],
                                 factor*most*size*(axis+1)/16))
            sets.append(new)
        command = ['declare', *(w for x in sets for w in x.words())]
        return [*start, command], Arrays(plan, sets, self.repulsion(request))

    def taken(self, name):
        """Commands for a set, and its stored factors as the probe prints them."""
        if name == 'D4':
            start, arrays = self.declared(self.request(name))
        else:
            start, arrays = [*self.start(self.request(name)), ['prepare']], None
        rows = self.good([*start, ['arrays']])
        request = self.request(name)
        plan = Setup(rows[-3], request.charges)
        t = Tokens(rows[-1])
        sets = [Set(t, plan.shape[plan.sets.index(s)]) for s in range(max(plan.sets)+1)]
        t.end()
        found = Arrays(plan, sets, self.repulsion(request))
        if arrays:
            check(all(a.words() == b.words() for a, b in zip(sets, arrays.sets, strict=True)),
                  'declared arrays')
        check(plan.functions == 60, 'sixty functions')
        for x in sets:
            check(all(m[i][j] == m[j][i] for some in (x.kinetic, x.gaussian, x.pair)
                      for m, _ in some for i in range(x.n) for j in range(i)), 'symmetry')
        # What a run took from the integrals is given back, so that they are formed once.
        given = ['declare', *(w for x in sets for w in x.words())]
        return [*start[:-1], given], found

    def orbitals(self, n, count, against=()):
        """Random orthonormal vectors with p bits, orthogonal to `against`."""
        found = []
        for _ in range(count):
            x = [mpf(self.source.gauss(0, 1)) for _ in range(n)]
            for _ in range(2):
                for y in (*against, *found):
                    s = inner(x, y)/inner(y, y)
                    x = [a-s*b for a, b in zip(x, y)]
            size = mp.sqrt(inner(x, x))
            found.append([v/size for v in x])
        return [[rounded(v, self.p) for v in x] for x in found]

    @staticmethod
    def matrix_words(c):
        return [len(c[0]), len(c), *(encode(v) for x in c for v in x)]

    # Values ----------------------------------------------------------------------

    def bound(self, count):
        return count*self.eps/(1-count*self.eps)

    def norm_error(self, elements):
        """Relative error of a norm, from the text of the design."""
        return 8*self.eps+2*((elements+1)*self.eps)**2

    def residual_field(self, errors, terms):
        """Norm of the errors of the elements, and the error of the norm that is returned."""
        share = self.norm_error(len(errors))
        errors, terms = (mp.sqrt(mp.fsum(v*v for v in x)) for x in (errors, terms))
        return errors+share*(terms+2*errors)

    def defect(self, c):
        """Largest element of |C^T C - 1|, and the error that production may add at most."""
        found, unit, n = [], self.work, len(c[0])
        lost = 16*n*mpf(2)**one.NORMAL[max(self.p, 53)]
        with mp.workprec(4*max(self.p, 53)):
            for b, x in enumerate(c):
                for a, y in enumerate(c[:b+1]):
                    v = abs(inner(x, y)-(a == b))
                    size = inner(map(abs, x), map(abs, y))+(a == b)
                    found.append((v, 4*unit*v+4*((n+1)*unit)**2*size+lost))
        return max(v for v, _ in found), max(e for _, e in found)

    def values(self, name):
        """F_C x, energies, epsilon, residual, their rounding fields and the order of all sums."""
        start, arrays = self.taken(name)
        plan, n = arrays.plan, arrays.plan.functions
        model, positive = arrays.model(), arrays.positive()
        cases, commands = [], []
        for occupied in (1, 2, 3):
            c, x = self.orbitals(n, occupied), self.orbitals(n, 2)
            pairs = [self.charges(c, a, b) for a in range(occupied) for b in range(a+1)]
            cases.append((c, x, pairs))
            commands += [['fock', *self.matrix_words(c)], ['rounding', *self.matrix_words(c)],
                         ['field', *self.matrix_words(c), *self.matrix_words([*c, *x])],
                         ['actions', *self.matrix_words([*c, *x, *pairs])]]
        rows = self.good([*start, *commands])[len(start):]
        for k, (c, x, pairs) in enumerate(cases):
            fock, rounding, field, actions = rows[4*k:4*k+4]
            label = f'{name}, {len(c)} orbitals'
            fock = Fock(fock, n, len(c))
            nu = plan.action()+n+len(c)**2+8, plan.action()+2*len(c)+8
            self.energies(label, model, positive, c, fock, nu)
            self.residuals(label, model, positive, c, fock, rounding, nu)
            t = Tokens(actions)
            images = [[t.numbers() for _ in range(3)] for _ in range(len(c)+len(x)+len(pairs))]
            t.end()
            t = Tokens(field)
            for number, y in enumerate([*c, *x]):
                self.field(label, model, positive, c, y, images[number][0], t.numbers(),
                           t.numbers(), nu[1])
            t.end()
            self.order(label, c, fock, images[:len(c)], images[len(c)+len(x):])
        print(f'  {name}: {plan.shape} functions, {plan.terms} terms, {plan.groups} groups, '
              f'{plan.action()} roundings of an action', flush=True)

    def charges(self, c, a, b):
        o = Plain(self.p)
        return [o.back(o.times(o.of(s), o.of(t))) for s, t in zip(c[a], c[b])]

    def energies(self, label, model, positive, c, fock, nu, visible=True):
        own, size = model.parts(c), positive.parts(c)
        for part, value, want, most in zip(('nuclear', 'one-electron', 'kinetic', 'Coulomb',
                                            'exchange'), fock.parts, own, size):
            limit = self.bound(nu[0])*most
            check(value == want if limit == 0 else True, f'{label}: {part}')
            if limit:
                within(f'energy, {part}', value-want, limit)
        total, whole = model.total(own), positive.total(size)
        within('energy', fock.total-total, self.bound(nu[0])*whole)
        # GRH-EQ-003: what a program would add that writes the energy with site charges.
        extra = mp.fsum(model.v[i][i]*mp.fsum(x[i]**2 for x in c) for i in range(len(c[0])))
        check(not visible or abs(fock.total-(total+extra)) > extra/2 > 100*self.bound(nu[0])*whole,
              f'{label}: one-body term of the self-interaction not visible')
        for a, x in enumerate(c):
            want, most = model.fock(c, x), positive.fock(c, x)
            for i, value in enumerate(fock.image[a]):
                within('Fock action on the occupied orbitals', value-want[i],
                       self.bound(nu[1])*most[i])

    def residuals(self, label, model, positive, c, fock, rounding, nu):
        images, sizes = ([m.fock(c, x) for x in c] for m in (model, positive))
        whole = positive.total(positive.parts(c))
        count, change = range(len(c)), mpf(0)
        own, limits, terms = mpf(0), [], []
        for a in count:
            r = images[a]
            for b in count:
                e, size = inner(c[b], images[a]), inner(map(abs, c[b]), sizes[a])
                within('epsilon', fock.epsilon[a][b]-e, self.bound(nu[0])*size)
                r = [s-e*t for s, t in zip(r, c[b])]
            for i, value in enumerate(fock.residual[a]):
                rest = mp.fsum(abs(c[b][i])*inner(map(abs, c[b]), sizes[a]) for b in count)
                limit = self.bound(nu[1])*sizes[a][i]+self.bound(nu[0])*rest
                within('residual, elements', value-r[i], limit)
                limits.append(limit)
                terms.append(sizes[a][i]+rest)
                change += (value-r[i])**2
                own += r[i]**2
        self.length(label, fock)
        t = Tokens(rounding)
        check(t.int() == 1, f'{label}: rounding of the energy withheld')
        energy = t.number()
        check(t.int() == 1, f'{label}: rounding of the residual withheld')
        residual = t.number()
        t.end()
        for part, value, size in (('energy', energy, self.bound(nu[0])*whole),
                                  ('residual', residual, self.residual_field(limits, terms))):
            check(size <= value <= size*mpf('1.01'),
                  f'{label}: rounding of the {part}: {mp.nstr(value/size, 8)}')
        within('energy / field of its rounding', fock.total-model.total(model.parts(c)), energy)
        within('residual / field of its rounding', mp.sqrt(change), residual)
        within('norm of the residual / field of its rounding', fock.norm-mp.sqrt(own), residual)

    def length(self, label, fock):
        """The returned norm against the returned vectors."""
        own = mp.sqrt(mp.fsum(v*v for x in fock.residual for v in x))
        if own:
            within('norm of the returned residual', fock.norm-own,
                   self.norm_error(sum(map(len, fock.residual)))*own)
        else:
            check(fock.norm == 0, f'{label}: norm of a residual zero')

    def field(self, label, model, positive, c, x, h, j, k, nu):
        want, size = ([m.coulomb(c, x), m.exchange(c, x)] for m in (model, positive))
        for name, value, w, s in zip(('Coulomb', 'exchange'), (j, k), want, size):
            for a, b, most in zip(value, w, s):
                within(f'{name} operator', a-b, self.bound(nu)*most)
        want, most = model.fock(c, x), positive.fock(c, x)
        for a, b, d, w, s in zip(h, j, k, want, most):
            within('h + 2 J - K', a+2*b-d-w, self.bound(nu)*s)
        if len(c) == 1:  # one spin orbital
            for a, b, d, w, u, s in zip(h, j, k, want, model.coulomb(c, x), most):
                within('h + J - K', a+b-d-(w-u), self.bound(nu)*s)
            if x is c[0]:
                check(j == k, f'{label}: J c and K c differ')

    def order(self, label, c, fock, images, pairs):
        """All numbers again from the images of G2, with the rounded operations in the order of
        the design. Every bit must agree."""
        o, count = Plain(self.p), range(len(c))
        c, f = [[o.of(v) for v in x] for x in c], [[o.of(v) for v in x[0]] for x in images]
        t = [[o.of(v) for v in x[1]] for x in images]
        sites = range(len(c[0]))
        one_electron = kinetic = coulomb = exchange = potential = None

        def add(total, value, factor):
            value = value[0]*factor, value[1]
            return nearest(*value, self.p) if total is None else o.plus(total, value)
        for a in count:
            one_electron = add(one_electron, o.dot(c[a], f[a]), 2)
            kinetic = add(kinetic, o.dot(c[a], t[a]), 2)
        place = {(a, b): k for k, (a, b) in enumerate((a, b) for a in count for b in range(a+1))}
        v = {k: [o.of(x) for x in pairs[i][2]] for k, i in place.items()}
        for (a, b), y in v.items():
            for i in sites:
                f[a][i] = o.minus(f[a][i], o.times(c[b][i], y[i]))
                if a != b:
                    f[b][i] = o.minus(f[b][i], o.times(c[a][i], y[i]))
            q = [o.times(s, u) for s, u in zip(c[a], c[b])]
            own = [o.times(s, s) for s in c[a]]
            coulomb = add(coulomb, o.dot(own, v[b, b]), 2 if a == b else 4)
            exchange = add(exchange, o.dot(q, y), -1 if a == b else -2)
        for b in count:
            twice = [(2*m, e) for m, e in v[b, b]]
            potential = twice if potential is None else [
                o.plus(s, u) for s, u in zip(potential, twice)]
        for a in count:
            f[a] = [o.plus(s, o.times(p, x)) for s, p, x in zip(f[a], potential, c[a])]
        epsilon = [[o.dot(c[b], f[a]) for b in count] for a in count]
        r = [x[:] for x in f]
        for a in count:
            for b in count:
                r[a] = [o.minus(s, o.times(x, epsilon[a][b])) for s, x in zip(r[a], c[b])]
        nuclear = o.of(fock.parts[0])
        total = o.plus(o.plus(o.plus(nuclear, one_electron), coulomb), exchange)

        def same(part, found, own):
            check(found == [o.back(x) for x in own], f'{label}: order of the sums, {part}')
        same('energy', [*fock.parts[1:], fock.total],
             [one_electron, kinetic, coulomb, exchange, total])
        for a in count:
            same('Fock action', fock.image[a], f[a])
            same('epsilon', fock.epsilon[a], epsilon[a])
            same('residual', fock.residual[a], r[a])

    # Derivative -------------------------------------------------------------------

    def derivative(self, name):
        """4 F_C c against the five-point rule for the own energy, which has the degree four."""
        start, arrays = self.taken(name)
        plan, n = arrays.plan, arrays.plan.functions
        model, positive = arrays.model(), arrays.positive()
        cases = [self.orbitals(n, occupied) for occupied in (1, 2, 3)]
        rows = self.good([*start, *(['fock', *self.matrix_words(c)] for c in cases)])
        # Integers: matrices with the unit 2^-u, coefficients with 2^-s.
        u, s = self.p+140, self.p+40
        h, v = ([[int(mp.nint(mp.ldexp(x, u))) for x in row] for row in m]
                for m in (model.h, model.v))

        def form(m, x, y):
            return sum(a*sum(map(mul, row, y)) for a, row in zip(x, m) if a)

        def energy(c):
            """In units of 2^-(u + 4 s), without the nuclear repulsion."""
            density = [sum(x*x for x in site) for site in zip(*c)]
            total = 2*sum(form(h, x, x) for x in c) << 2*s
            total += 2*form(v, density, density)
            for a, x in enumerate(c):
                for b in range(a+1):
                    q = list(map(mul, x, c[b]))
                    total -= (1 if a == b else 2)*form(v, q, q)
            return total
        for c, row in zip(cases, rows[len(start):]):
            fock = Fock(row, n, len(c))
            count = plan.action()+2*len(c)+8
            whole = [[int(mp.ldexp(x, s)) for x in y] for y in c]
            check(all(mp.ldexp(mpf(a), -s) == b for x, y in zip(whole, c) for a, b in zip(x, y)),
                  'coefficients are integers')
            for a in range(len(c)):
                size = positive.fock(c, c[a])
                for i in range(n) if len(c) < 3 else self.source.sample(range(n), 20):
                    found = []
                    for step in (-2, -1, 1, 2):
                        moved = [x[:] for x in whole]
                        moved[a][i] += step << s
                        found.append(energy(moved))
                    slope = mp.ldexp(mpf(found[0]-8*found[1]+8*found[2]-found[3]), -u-4*s)/12
                    # Each element of h and V is wrong by half a unit; charges are below 9 n_o.
                    doubt = mp.ldexp(mpf(18*(9*len(c)+n)**2*4), -u)
                    within('derivative of the energy', 4*fock.image[a][i]-slope,
                           4*self.bound(count)*size[i]+doubt)
        print(f'  {name}: derivative for 1 and 2 orbitals, all elements, and for 3, 60 elements', flush=True)

    # Error fields -----------------------------------------------------------------

    def fields(self, name):
        start, arrays = self.taken(name)
        plan, n = arrays.plan, arrays.plan.functions
        cases = [self.orbitals(n, occupied) for occupied in (1, 2, 3)]
        # A defect that is far above the rounding.
        cases.append([[rounded(v*(1+mpf(k+1)/512), self.p) for v in x]
                      for k, x in enumerate(self.orbitals(n, 2))])
        rows = self.good([*start, *([command, *self.matrix_words(c)] for c in cases
                                    for command in ('fock', 'errors'))])[len(start):]
        plus_ = arrays.interaction(abs, 1)
        changes = [Arrays(plan, [x.changed(self.source) for x in arrays.sets],
                          arrays.repulsion).model() for _ in range(3)] if name == 'D4' else []
        base = arrays.model()
        defects = [max(sum(abs(v-(i == j)) for j, v in enumerate(row))
                       for i, row in enumerate(a.overlap[0][0]))+a.n*a.overlap[0][1]
                   for a in arrays.axes]
        metric = mp.fprod(1+d for d in defects)-1
        elements = mp.fsum(a.n*a.kinetic[0][1] for a in arrays.axes)

        def norms(three, regular):
            norm, error = [], []
            for (m, e), d in zip(three, defects):
                k = len(m)
                error.append(k*e)
                norm.append(min(regular*(1+d), max(mp.fsum(m[i][i] for i in range(k)), 0)+k*e)+k*e)
            return excess(norm, error)
        attraction = mp.fsum(z*w*norms([arrays.gaussian(s, a, q) for s in range(3)], 1)
                             for q, w in enumerate(plan.weights)
                             for a, z in enumerate(plan.charges))
        pairs = mp.fsum(w*norms([a.pair[q] for a in arrays.axes], mp.sqrt(mp.pi/z))
                        for q, (w, z) in enumerate(zip(plan.weights, plan.exponents)))
        change = 1/mp.fprod(1-a.weight_error/min(a.weights) for a in arrays.axes)**2-1
        for number, c in enumerate(cases):
            fock, found = Fock(rows[2*number], n, len(c)), Tokens(rows[2*number+1]).numbers(8)
            count, twice = range(len(c)), 2*len(c)
            levels = mp.fsum(map(abs, mp.eigsy(mp.matrix(
                [[(fock.epsilon[a][b]+fock.epsilon[b][a])/2 for a in count] for b in count]),
                eigvals_only=True)))
            charges = [(1, circle(map(abs, x), map(abs, y))) for x in c for y in c]
            charges.append((2, [mp.fsum(v*v for v in site) for site in zip(*c)]))
            length = mp.fsum(f*mp.fsum((x/w)**2 for x, w in zip(q, arrays.weight))
                             for f, q in charges)
            form = mp.fsum(f*inner(q, image(plus_, q)) for f, q in charges)
            defect, most = self.defect(c)
            with mp.workprec(4*max(self.p, 53)):
                check(found[7] >= defect, f'{name}: defect of the orbitals above its field')
                within('defect of the orbitals', found[7]-defect, most)
            own = [twice*(1+metric)*elements, twice*attraction,
                   metric*(fock.parts[2]+2*levels), length*pairs, change*form,
                   2*len(c)*defect*levels]
            own.append(mp.fsum(own[:5]))
            for part, value, want in zip(('kinetic', 'attraction', 'metric', 'interaction',
                                          'weights', 'orthonormality', 'arrays'), found, own):
                check(0 <= value/want-1 <= NARROW if want else value == 0,
                      f'{name}, {len(c)} orbitals: field {part}: {mp.nstr(value, 10)}, own '
                      f'{mp.nstr(want, 10)}')
            for other in changes:
                shift = other.total(other.parts(c))-base.total(base.parts(c))
                within('change by known errors / fields of the arrays', shift, found[6]-found[2])
            print(f'  {name}, {len(c)} orbitals: ' + ', '.join(
                f'{part} {mp.nstr(value, 3)}' for part, value in zip(
                    ('kinetic', 'attraction', 'metric', 'interaction', 'weights',
                     'orthonormality'), found)), flush=True)

    # One occupied spin orbital on small sets -----------------------------------------

    def spin(self, name):
        """GRH-AS-001 for all elements, and x.(J - K)x >= 0 where it holds, GRH-EQ-105."""
        start, arrays = self.taken(name)
        plan, n = arrays.plan, arrays.plan.functions
        v, size = arrays.interaction(), arrays.interaction(abs)
        negative = sum(x < 0 for row in v for x in row)
        print(f'  {name}: {negative} of {n*n} elements of V are negative, smallest '
              f'{mp.nstr(min(map(min, v)), 5)}, largest {mp.nstr(max(map(max, v)), 5)}')
        c = self.orbitals(n, 1)
        others = [self.orbitals(n, 1, c)[0] for _ in range(10)]
        row = self.good([*start, ['field', *self.matrix_words(c),
                                  *self.matrix_words([*c, *others])]])[-1]
        t, found = Tokens(row), []
        for x in [*c, *others]:
            j, k = t.numbers(), t.numbers()
            found.append(inner(x, j)-inner(x, k))
            a = list(map(abs, x))
            q, r = circle(map(abs, c[0]), map(abs, c[0])), circle(a, map(abs, c[0]))
            limit = self.bound(plan.action()+10)*(inner(circle(a, a), image(size, q)) +
                                                  inner(r, image(size, r)))
            if x is c[0]:
                check(j == k, f'{name}: J c and K c differ')
                continue
            square = mp.fsum(v[i][l]*(c[0][i]*x[l]-c[0][l]*x[i])**2
                             for i in range(n) for l in range(n))/2
            within('x.(J - K)x against the sum of squares', found[-1]-square, limit)
            if not negative:
                check(found[-1] >= -limit, f'{name}: x.(J - K)x is negative')
        print(f'  {name}: x.(J - K)x from {mp.nstr(min(found[1:]), 5)} to '
              f'{mp.nstr(max(found[1:]), 5)}', flush=True)

    # Rounding ----------------------------------------------------------------------

    def tiny(self):
        """D5: products below the range, once in the exchange only, once everywhere."""
        low = one.NORMAL[self.p]
        mp.prec = max(mp.prec, 4*self.p+200)
        request = self.request('atom')
        start, arrays = self.declared(request, False)
        plan, n = arrays.plan, arrays.plan.functions
        tau = mpf(2)**((low-self.p)//2-16)  # its square is lost, times any element of V
        halves = [[v if (i % 2 == 0) == (k == 0) else mpf(0) for i, v in enumerate(x)]
                  for k, x in enumerate(self.orbitals(n, 2))]
        c = []
        for k, x in enumerate(halves):
            size = mp.sqrt(inner(x, x))
            c.append([rounded(v/size, self.p) if v else
                      tau*self.source.randrange(2**9, 2**10)/2**9*(-1)**i
                      for i, v in enumerate(x)])
        commands = [['fock', *self.matrix_words(c)], ['rounding', *self.matrix_words(c)],
                    ['field', *self.matrix_words(c[:1]), *self.matrix_words(c[1:])]]
        rows = self.good([*start, *commands])[len(start):]
        model, positive = arrays.model(), arrays.positive()
        fock = Fock(rows[0], n, 2)
        self.residuals('tiny products', model, positive, c, fock, rows[1],
                       (plan.action()+n+12, plan.action()+12))
        k = Tokens(rows[2])
        k.numbers()
        found, own = k.numbers(), model.exchange(c[:1], c[1])
        size = positive.exchange(c[:1], c[1])
        lost = sum(abs(a-b) > 2*self.bound(plan.action()+10)*s
                   for a, b, s in zip(found, own, size))
        check(lost > 0, 'no loss by underflow in the exchange')
        print(f'  tiny products: {lost} of {n} elements of K c lost')
        c = self.orbitals(n, 2)
        for shift, present in ((-low-self.p-4, 0), (-low-self.p-60 if self.p > 24 else 40, 1)):
            start, arrays = self.declared(request, False, mpf(2)**-shift)
            rows = self.good([*start, ['fock', *self.matrix_words(c)],
                              ['rounding', *self.matrix_words(c)]])[len(start):]
            t = Tokens(rows[1])
            if not present:
                check([t.int(), t.int()] == [0, 0], 'rounding given in spite of underflow')
                t.end()
                continue
            self.residuals('small numbers', arrays.model(), arrays.positive(), c,
                           Fock(rows[0], n, 2), rows[1], (plan.action()+n+12, plan.action()+12))
        print('  small arrays: rounding withheld, and given above the limit')

    def edge(self):
        """The rule for withholding with a single number near the end of the range, on one
        function. It needs few of the numbers for which the probe takes seconds with MPFR."""
        low = one.NORMAL[self.p]
        start, arrays = self.declared(self.request('atom', ((0, 0),)*3), False)
        for some in (some for x in arrays.sets for some in (x.kinetic, x.gaussian, x.pair)):
            some[:] = [([[mpf(0)]], e) for _, e in some]
        c, nu = [[mpf(1)]], arrays.plan.action()
        for height in (None, 8, 2*self.p+20):
            arrays.axes[0].kinetic = [([[mpf(0) if height is None else mpf(2)**(low+height)]],
                                       mpf(0))]
            start[-1] = ['declare', *(w for x in arrays.sets for w in x.words())]
            rows = self.good([*start, ['fock', *self.matrix_words(c)],
                              ['rounding', *self.matrix_words(c)]])[len(start):]
            if height in (None, 8):
                check(rows[1] == ['0', '0'], 'rounding given at the end of the range')
                continue
            fock = Fock(rows[0], 1, 1)
            check(fock.total == 2*arrays.kinetic()[0][0] > 0, 'energy at the end of the range')
            self.residuals('end of the range', arrays.model(), arrays.positive(), c, fock,
                           rows[1], (nu+1+9, nu+10))
        if self.p < 256:  # the Fock matrix is finite, twice its element is not
            arrays.axes[0].kinetic = [([[mpf(2)**(one.TOP[self.p]-2)]], mpf(0))]
            start[-1] = ['declare', *(w for x in arrays.sets for w in x.words())]
            row = self.run([*start, ['fock', *self.matrix_words(c)]])[-1]
            check(' '.join(row) == 'error numerical_failure Energy is not finite',
                  f'energy above the range: {row}')
        print('  one function: rounding withheld for zero and at the end of the range, given above')

    def counts(self):
        """The counts and both conditions on made-up numbers."""
        most = 2**(self.p-1) if self.p < 60 else None  # nu epsilon = 1/2
        far = 'error', 'unsupported', 'Too'
        cases = [(['roundings', 1000, 70, 3], ['1087', '1014']),
                 (['roundings', 7, 100000, 1], ['100016', '17']),
                 (['nuclear', 1], ['12']), (['nuclear', 101], ['5112']),
                 (['roundings', 7, 2**29, 1], [str(7+2**29+9), '17']),
                 (['roundings', 7, 2**30, 1], far), (['roundings', 7, 2**15, 2**15], far)]
        if most:
            cases += [(['countable', most-1], ['1']), (['countable', most], ['0'])]
        cases.append((['countable', 2**22], ['1']))
        unit = self.eps
        near = mpf(2)**-10
        for loss, positive, good in ((mpf(64), 64/unit, 1), (mpf(64), 64/unit*(1-near), 0),
                                     (mpf(64), 128/unit, 1), (mpf(128), 64/unit, 0),
                                     (mpf(0), mpf(0), 1), (mpf(1), mpf(0), 0)):
            cases.append((['negligible', encode(loss),
                           encode(rounded(positive, min(self.p, 40)))], [str(good)]))
        # 12 (N n_o)^2 m^5 times the allowance of an action
        for functions, occupied, largest in ((64, 1, 1), (100, 3, 1), (7, 2, 3)):
            cases.append((['loss', functions, occupied, encode(mpf(largest)), encode(mpf(1)/8)],
                          [encode(mpf(12*(functions*occupied)**2*largest**5)/8)]))
        # The charges: the largest number of orbitals with 2 n (n + 1) u <= 1, or 2^40 pairs.
        last = {24: 2895}.get(self.p, 2**20-1)
        for occupied in (1, 3, last):
            value = 1+2*(occupied+1)*unit
            check(value*(1-unit)**(2*occupied) >= 1, 'inflation of the charges')
            cases.append((['inflation', occupied], [encode(value)]))
        cases.append((['inflation', last+1], far))
        last = 2**min(self.p-4, 60)  # terms of a compensated sum
        cases += [(['terms', last], []), (['terms', last+1], far), (['terms', -1], far)]
        commands = [c for c, _ in cases]
        rows = [row if row[0] == 'error' else row[1:] for row in self.run(commands)]
        for (command, want), row in zip(cases, rows, strict=True):
            check(row[:len(want)] == list(want) if want is far else row == want,
                  f'{command}: {row}, expected {want}')
        print(f'  made-up numbers: {len(cases)} cases')

    def hidden(self):
        """A row of T whose products cancel, so that a residual can vanish."""
        request = self.request('atom', ((-1, 2), (0, 0), (0, 0)))
        start, arrays = self.declared(request, False)
        big = mpf(2)**(self.p+2)
        t = [[big, 2, -big, 0], [2, 0, 0, -2], [-big, 0, big, 0], [0, -2, 0, 2]]
        for x in arrays.sets:
            for some in (x.gaussian, x.pair):
                some[:] = [([[mpf(0)]*x.n for _ in range(x.n)], e) for _, e in some]
            x.kinetic = [([[mpf(v) for v in row] for row in t] if x.n == 4 else
                          [[mpf(0)]], mpf(0))]
        start[-1] = ['declare', *(w for x in arrays.sets for w in x.words())]
        c = [[mpf(1)/2]*4]
        rows = self.good([*start, ['fock', *self.matrix_words(c)],
                          ['rounding', *self.matrix_words(c)]])[len(start):]
        model, positive, fock = arrays.model(), arrays.positive(), Fock(rows[0], 4, 1)
        check(model.fock(c, c[0]) == [1, 0, 0, 0], 'exact image')
        nu = arrays.plan.action()
        self.residuals('hidden residual', model, positive, c, fock, rows[1], (nu+4+9, nu+10))
        print(f'  hidden residual: computed norm {mp.nstr(fock.norm, 5)}, exact '
              f'{mp.nstr(mp.sqrt(mpf(3)/4), 5)}, field {mp.nstr(decode(rows[1][3]), 5)}')

    # Sums that decide ----------------------------------------------------------------

    def bare(self, sites, name='atom'):
        """Declared arrays that are zero, on many sites."""
        start, arrays = self.declared(self.request(name, sites), False)
        for x in arrays.sets:
            for some in (x.kinetic, x.gaussian, x.pair):
                some[:] = [([[mpf(0)]*x.n for _ in range(x.n)], mpf(0)) for _ in some]
        return start, arrays

    @staticmethod
    def again(start, arrays):
        return [*start[:-1], ['declare', *(w for x in arrays.sets for w in x.words())]]

    def norms(self):
        """One large element of the residual and thousands of small ones, whose squares are all
        lost one by one in a plain sum."""
        start, arrays = self.bare(((-11, 12), (-11, 11), (-10, 11)))
        plan, n = arrays.plan, arrays.plan.functions
        check(plan.shape == [24, 23, 22], 'shape')
        k = (self.p+3)//2
        for x in arrays.sets:
            x.gaussian[0] = ([[mpf(1)/32]*x.n for _ in range(x.n)], mpf(0))
        unit = 2*plan.weights[0]/32**3  # the attraction is this in all elements
        t = arrays.axes[0].kinetic[0][0]
        t[0][0], t[0][1], t[1][1] = (unit*mpf(2)**e for e in (k-6, k, k+6))
        t[1][0] = t[0][1]
        c = [[mpf(1)]+[mpf(0)]*(n-1)]
        rows = self.good([*self.again(start, arrays), ['fock', *self.matrix_words(c)],
                          ['rounding', *self.matrix_words(c)]])[-2:]
        fock = Fock(rows[0], n, 1)
        check(fock.residual[0] == [0, rounded((2**k-1)*unit, self.p)]+[-unit]*(n-2),
              'residual vector')
        exact = unit*mp.sqrt((2**k-1)**2+n-2)
        self.length('large and small elements', fock)
        t = Tokens(rows[1])
        found = [t.int(), t.number(), t.int(), t.number()]
        check(found[0] == found[2] == 1, 'rounding withheld')
        sizes = [t+unit for t in (unit*mpf(2)**(k-6), unit*mpf(2)**k)]+[unit]*(n-2)
        terms = [2*sizes[0], *sizes[1:]]
        nu = plan.action()
        errors = [self.bound(nu+10)*v for v in sizes]
        errors[0] += self.bound(nu+n+9)*sizes[0]
        own = self.residual_field(errors, terms)
        check(own <= found[3] <= own*mpf('1.01'), 'field of the residual')
        within('norm, large and small elements / field', fock.norm-exact, found[3])
        print(f'  norm of {n} elements: error {mp.nstr(fock.norm/exact-1, 3)}, field '
              f'{mp.nstr(found[3]/exact, 3)} of the norm')

    def below(self):
        """The absolute allowance of the norm at the bottom of the range."""
        start, arrays = self.bare(FEW)
        low = one.NORMAL[self.p]
        t = mpf(2)**(low if self.p == 256 else low-self.p+1)  # MPFR has no subnormal numbers
        arrays.axes[0].kinetic[0] = ([[t]*3 for _ in range(3)], mpf(0))
        c = self.matrix_words([[mpf(1)]+[mpf(0)]*5])
        rows = self.good([*self.again(start, arrays), ['fock', *c], ['rounding', *c]])[-2:]
        fock = Fock(rows[0], 6, 1)
        own = mp.sqrt(mp.fsum(v*v for v in fock.residual[0]))
        check(own == mp.sqrt(2)*t, 'residual vector at the end of the range')
        relative, error = self.norm_error(6)*own, abs(fock.norm-own)
        check((error > relative) == (self.p < 256), 'norm at the end of the range')
        within('norm at the end of the range', error, relative+mpf(2)**low)
        check(rows[1] == ['0', '0'], 'rounding given despite the tiny absolute scale')
        print(f'  norm at the end of the range: relative error {mp.nstr(error/own, 3)}, '
              'rounding withheld')

    def near(self):
        """Two nuclei: both fields are withheld below and at the limit of the distance, given above."""
        low = one.NORMAL[self.p]
        last = (low+self.p)//2  # with two equal components for odd p the square is the limit
        for e, tilt, given in ((low//2, 1, 0), (last, 2*(self.p % 2), 0),
                               (last+1, 1, 1)):
            request = Request(self.p, [(1, (0, 0, 0)), (1, (1, mpf(tilt)/2, 0))], sites=FEW,
                              sums=FEW_TERMS, more=(1, 0) if self.p <= 53 else (2, 0))
            request.shift = e
            start, arrays = self.declared(request, False)
            c = [[mpf(1)]+[mpf(0)]*5]
            rows = self.good([*start, ['fock', *self.matrix_words(c)],
                              ['rounding', *self.matrix_words(c)]])[-2:]
            fock, error = Fock(rows[0], 6, 1), None
            if given:
                nu = arrays.plan.action()
                self.residuals('near nuclei', arrays.model(), arrays.positive(), c, fock, rows[1],
                               (nu+6+9, nu+10))
            else:
                check(rows[1] == ['0', '0'], 'rounding given for nuclei that are too near')
            error = fock.parts[0]/arrays.repulsion-1
            check((abs(error) > mpf(1)/10) == (self.p == 256 and e == low//2),
                  'repulsion of near nuclei')
            print(f'  nuclei 2^{e} bohr apart in x: repulsion wrong by {mp.nstr(error, 3)}, rounding '
                  f'{"given" if given else "withheld"}', flush=True)

    def nuclei(self):
        """Nuclei that `system` refuses, before any allocation of the size of the basis."""
        cases = [([(0, 0, 0), (0, 0, 1)], one.NORMAL[self.p]//2-1, 'distance')]
        if self.p == 24:
            cases.append(([(0, 0, i) for i in range(59)], -10, '58'))
        for places, shift, text in cases:
            request = Request(self.p, [(1, x) for x in places], sums=FEW_TERMS,
                              sites=((-11, 12), (-11, 11), (-10, 11)),
                              more=(1, 0) if self.p <= 53 else (2, 0))
            request.shift = shift
            start, _ = self.declared(request, False)
            sizes = []
            for kind in ('nuclei-fock', 'nuclei-rounding'):
                size, *row = self.good([*start, ['guard', kind]])[-1]
                check(row[0] == 'invalid_input' and text in ' '.join(row), f'{kind}: {row}')
                sizes.append(int(size))
            if sizes == [-1, -1]:
                print(f'  {len(places)} nuclei refused, allocation not counted', flush=True)
                continue
            check(all(0 <= size < 10000 for size in sizes),
                  f'{sizes} bytes allocated before the refusal')
            print(f'  {len(places)} nuclei refused, at most {max(sizes)} bytes before', flush=True)

    def defects(self):
        """A column whose defect is lost if the sum begins with -1; both orders of the sites."""
        start, _ = self.bare(((-11, 12), (-11, 11), (-10, 11)))
        n, e = 24*23*22, max(self.p, 53)//2+1
        column = [mpf(2)**-e]*(n-1)+[mpf(1)]
        exact = (n-1)*mpf(2)**(-2*e)
        cases = [[column], [column[::-1]]]
        commands = [[name, *self.matrix_words(c)] for c in cases for name in ('defect', 'errors')]
        rows = self.good([*start, *commands])[len(start):]
        for c, alone, fields in zip(cases, rows[::2], rows[1::2]):
            own, most = self.defect(c)
            check(own == exact, 'exact defect')
            for value in (Tokens(alone).number(), Tokens(fields).numbers(8)[7]):
                check(value >= exact, f'defect too small: {mp.nstr(value, 5)}')
                within('defect, both orders', value-exact, most)
        print(f'  defect of a column with {n} elements: {mp.nstr(exact, 8)} in both orders')
        # Two columns, and squares above the range of the preparation type, which is larger than
        # that of the exchanged numbers with MPFR.
        c = [[mpf(1), mpf(2)**-e]+[mpf(0)]*(n-2), [mpf(0), mpf(1)]+[mpf(0)]*(n-2)]
        own, most = self.defect(c)
        value, = map(decode, self.good([['defect', *self.matrix_words(c)]])[0])
        with mp.workprec(4*max(self.p, 53)):
            check(own == mpf(2)**-e <= value <= own+most, 'defect of two columns')
        high = one.TOP[self.p]//2
        row = ' '.join(self.run([['defect', *self.matrix_words([[mpf(2)**high]])]])[0])
        if self.p in (53, 113):
            check(row == 'error numerical_failure Defect of the orbitals is not finite', row)
        else:
            check(0 <= decode(row.split()[1])-(mpf(2)**(2*high)-1) <= mpf(2)**(2*high-50), row)

    def products(self):
        """The compensated sum and its bound against exact sums with cancellation."""
        cases, unit = [], self.eps
        for count in (0, 1, 2, 50, 1000):
            for spread in (0, self.p//2, self.p):
                x, y = ([mp.ldexp(mpf(self.source.randrange(-2**self.p+1, 2**self.p)),
                                  self.source.randrange(-spread, spread+1)//2-self.p)
                         for _ in range(count)] for _ in range(2))
                if count > 2:  # the first half again, with the other sign
                    x[count//2:], y[count//2:] = ([-v for v in x[:count//2]], y[:count//2])
                    order = list(range(count))
                    self.source.shuffle(order)
                    x, y = [x[i] for i in order], [y[i] for i in order]
                    x[0] = rounded(x[0]*(1+mpf(2)**(3-self.p)), self.p)
                cases.append((mpf(self.source.choice((-1, 0, 1))), x, y))
        rows = self.good([['products', encode(a), len(x), *map(encode, x), len(y),
                           *map(encode, y)] for a, x, y in cases])
        with mp.workprec(6*self.p+200):
            for (a, x, y), row in zip(cases, rows, strict=True):
                value, error = map(decode, row)
                exact = a+mp.fsum(s*t for s, t in zip(x, y))
                size = abs(a)+mp.fsum(abs(s*t) for s, t in zip(x, y))
                if value != exact:
                    within('compensated sum / its bound', value-exact, error)
                own = 4*unit*abs(exact)+4*((len(x)+1)*unit)**2*size+16*len(x)*mpf(2)**one.NORMAL[
                    self.p]
                check(error <= own, 'bound of the compensated sum')
        print(f'  compensated sums: {len(cases)} cases')

    def scales(self):
        """An attraction that vanishes in every product. Beside a nuclear repulsion the energy
        hides the loss and the residual does not; beside a kinetic energy between two functions,
        one of them empty, the residual hides it and the energy does not."""
        low = one.NORMAL[self.p]
        for name, hidden in (('D4', 'energy'), ('atom', 'residual')):
            start, arrays = self.bare(FEW, name)
            for x, e in zip(arrays.axes, (low, -self.p-10, 0)):
                x.gaussian[0] = ([[mpf(2)**e]*x.n for _ in range(x.n)], mpf(0))
            if hidden == 'residual':
                t = arrays.axes[0].kinetic[0][0]
                t[0][1] = t[1][0] = mpf(1)
            n = arrays.plan.functions
            c = [[mpf(1)]+[mpf(0)]*(n-1)]
            rows = self.good([*self.again(start, arrays), ['fock', *self.matrix_words(c)],
                              ['rounding', *self.matrix_words(c)]])[-2:]
            fock, model = Fock(rows[0], n, 1), arrays.model()
            image, parts = model.fock(c, c[0]), model.parts(c)
            residual = mp.sqrt(mp.fsum(v*v for v in image[1:]))
            check(parts[1] < 0 == fock.parts[1] and residual > 0, 'a lost attraction')
            if hidden == 'energy':
                check(fock.norm == 0 and fock.total > mpf(1)/10, 'a lost residual')
            else:
                check(fock.norm == 1 and fock.total == 0, 'a lost energy')
            check(rows[1] == ['0', '0'], f'rounding given, the {hidden} hides a loss')
            print(f'  mixed scales, {name}: energy {mp.nstr(model.total(parts), 5)}, computed '
                  f'{mp.nstr(fock.total, 5)}; residual {mp.nstr(residual, 5)}, computed '
                  f'{mp.nstr(fock.norm, 5)}; rounding withheld')

    def early(self):
        """Refusals before any allocation of the size of the basis."""
        start = [self.request('atom', FEW).words(), *self.declared(self.request('D4'))[0]]
        kinds = 'field', 'fock', 'residual', 'defect', 'errors', 'rounding', 'field-workspace'
        rows = self.good([*start, *(['guard', kind] for kind in kinds)])[len(start):]
        for kind, (size, *text) in zip(kinds, rows, strict=True):
            want = 'invalid_input '+('Workspace of another plan' if '-' in kind
                                     else 'No occupied orbital')
            check(' '.join(text) == want, f'{kind}: {text}')
            check(int(size) < 200, f'{kind}: {size} bytes allocated before the refusal')
        print(f'  refusals before an allocation: {len(kinds)}, at most '
              f'{max(int(row[0]) for row in rows)} bytes')

    # Refusals ----------------------------------------------------------------------

    def refusals(self):
        bad, failed = 'invalid_input', 'numerical_failure'
        start, arrays = self.declared(self.request('D4', FEW))
        n = arrays.plan.functions
        check(n == 6, 'six functions')
        c = self.orbitals(n, 2)
        words = self.matrix_words(c)
        x = self.matrix_words(self.orbitals(n, 1))
        good = ['fock', *words]
        every = {'fock': [], 'field': x, 'errors': [], 'rounding': []}
        cases = []
        for name, rest in every.items():
            def ask(orbitals, name=name, rest=rest):
                return [name, *orbitals, *rest]
            for value in ('inf', 'nan'):
                damaged = words[:]
                damaged[-1] = value
                cases.append((ask(damaged), bad, 'Orbital is not finite'))
            cases += [(ask([n, 0]), bad, 'No occupied orbital'),
                      (ask(self.matrix_words([y[:-1] for y in c])), bad, 'wrong length'),
                      (ask(self.matrix_words([[*y, mpf(0)] for y in c])), bad, 'wrong length'),
                      (ask([n, n+1, *['0p0']*(n*(n+1))]), bad, 'More occupied orbitals')]
        for action in ('coulomb', 'exchange'):
            cases += [(['misuse', f'{action}-{kind}'], sort, text) for kind, sort, text in (
                ('long', bad, 'wrong length'), ('short', bad, 'wrong length'),
                ('overlap', bad, 'Input and output overlap'),
                ('orbitals', bad, 'Output and orbitals overlap'),
                ('workspace', bad, 'workspace overlap'), ('infinite', failed, 'not finite'))]
            cases += [(['misuse', f'{action}-{kind}'], None, None)
                      for kind in ('good', 'neighbor', 'input-orbital')]
        cases += [(['misuse', kind], bad, 'Fock action of other orbitals') for kind in (
            'residual-orbitals', 'residual-length', 'errors-orbitals')]
        if self.p < 256:  # finite numbers whose products are not
            most = self.matrix_words([[mpf(2)**(one.TOP[self.p]*3//4)]*n])
            cases += [([name, *most, *rest], failed, 'not finite')
                      for name, rest in every.items()]
        commands, expected = [*start, good], [None]*(len(start)+1)
        for command, kind, text in cases:
            commands += [command, good]
            expected += [(kind, text) if kind else None, len(start)]
        # The same arrays without an interaction, and then complete again.
        none = [['fock', *words], ['field', *words, *x], ['rounding', *words]]
        commands += [['one-body-only'], *none]
        expected += [None, *[(bad, 'Factors have no interaction')]*len(none)]
        early = [['guard', kind] for kind in ('field', 'fock', 'errors', 'rounding')]
        commands += [*early, start[-1], good]
        expected += [*early, None, len(start)]
        rows = self.run(commands)
        for command, row, want in zip(commands, rows, expected, strict=True):
            text = ' '.join(map(str, command))[:120]+': '+' '.join(row)[:300]
            if want is None:
                check(row[0] == command[0], f'next to a refusal: {text}')
            elif isinstance(want, int):
                check(row == rows[want], f'changed after a refusal: {text}')
            elif want in early:
                check(row[2:] == 'invalid_input Factors have no interaction'.split() and
                      int(row[1]) < 200, f'refusal without an interaction: {text}')
            else:
                check(row[:2] == ['error', want[0]] and want[1] in ' '.join(row[2:]),
                      f'not refused: {want[1]}: {text}')
        print(f'  refusals: {sum(kind is not None for _, kind, _ in cases)}, without an '
              f'interaction {len(none)+len(early)}')

    def unprepared(self):
        """Factors of production without an interaction."""
        request = self.request('atom', FEW)
        request.bits = 10
        n = 6
        x = self.matrix_words(self.orbitals(n, 1))
        commands = [*self.start(request), ['one-body'], ['fock', *x], ['field', *x, *x],
                    ['rounding', *x]]
        rows = self.run(commands)
        for command, row in zip(commands, rows, strict=True):
            text = ' '.join(row)[:200]
            if command[0] in ('fock', 'field', 'rounding'):
                check(text == 'error invalid_input Factors have no interaction', text)
            else:
                check(row[0] == command[0], text)
        print('  refusals without an interaction')

    # Neutral hydrogen ----------------------------------------------------------------

    def quotient(self, t, *rest):
        """The solver of G2; its vector is kept."""
        words = list(t.words)
        self.vectors.append([decode(w) for w in words[2:2+rest[0]]])
        check(words[1] == str(rest[0]), 'length of the vector')
        return super().quotient(Tokens(words), *rest)

    def hydrogen(self, strength):
        return Request(self.p, [(1, ('0', '0', '0'))], strength=strength, margin='10',
                       alignment=('both',)*3, sums=FULL_SUM)

    def piece(self, strength, number, count):
        """Factors of neutral hydrogen for every `count`-th term, stored for `control`."""
        request, number, count = self.hydrogen(strength), int(number), int(count)
        plan = Setup(self.good([request.words()])[0], request.charges)
        some = [x[number::count] for x in (plan.exponents, plan.weights)]
        command = ['sum', *(w for x in some for w in (len(x), *map(encode, x)))]
        row = self.good([request.words(), command, ['prepare'], ['arrays']])[-1]
        self.stored(strength, number, count).write_text(' '.join(row), encoding='utf-8')
        print(f'  H, strength {strength}: {len(some[0])} of {plan.terms} terms')

    def stored(self, strength, number, count):
        return self.records/f'gausslet-rhf-control-{strength}-{number}-{count}.txt'

    def joined(self, strength, request, count):
        """`prepare` replaced by the pieces."""
        plan, pieces = Setup(self.good([request.words()])[0], request.charges), []
        for k in range(count):
            path = self.stored(strength, k, count)
            t = Tokens(path.read_text(encoding='utf-8').split())
            path.unlink()  # none is used twice
            pieces.append([Set(t, plan.shape[plan.sets.index(s)]) for s in range(max(plan.sets)+1)])
            t.end()
        words = []
        for parts in zip(*pieces, strict=True):
            whole = parts[0]
            for x in parts[1:]:
                check((x.weights, x.overlap, x.kinetic) ==
                      (whole.weights, whole.overlap, whole.kinetic), 'common arrays of the pieces')
            whole.gaussian, whole.pair = (
                [getattr(parts[q % count], name)[q//count] for q in range(plan.terms)]
                for name in ('gaussian', 'pair'))
            words += whole.words()
        return ['declare', *words]

    def control(self, strength, pieces='0'):
        """One electron: J - K on its orbital vanishes, and the energy is that of h."""
        self.vectors, probe = [], self.probe
        request = self.hydrogen(strength)
        self.probe = self.others['product']
        result, = self.solved(request, (('sites', 1),))
        self.probe = probe
        plan, energy = result['plan'], result['E']
        kernel = one.alias_bound(plan.step)+plan.rounding
        floor = -(1+result['delta'])*(1+kernel)**2/2-result['u']
        check(energy >= floor, f'below the floor: {mp.nstr(energy, 15)}')
        before, doubt = map(mpf, HYDROGEN[strength])
        within('error of the energy against part A of G2', energy-before,
               result['u']+doubt+mpf('5e-11'))
        c, n = self.vectors[0], plan.functions
        others = []
        for k in range(10):  # five smooth vectors, five of noise
            weight = [mpf(self.source.gauss(0, 1)) for _ in range(n)] if k > 4 else \
                self.smooth(plan, k)
            s = inner(c, weight)/inner(c, c)
            x = [a-s*b for a, b in zip(weight, c)]
            size = mp.sqrt(inner(x, x))
            others.append([rounded(v/size, self.p) for v in x])
        prepare = self.joined(strength, request, int(pieces)) if int(pieces) else ['prepare']
        row = self.good([request.words(), prepare, ['field', *self.matrix_words([c]),
                                                        *self.matrix_words([c, *others])]])[-1]
        t = Tokens(row)
        j, k = t.numbers(), t.numbers()
        check(j == k and any(j), 'J c and K c differ')
        check(inner(c, j)-inner(c, k) == 0, 'energy of one electron with itself')
        forms = []
        for x in others:
            j_x, k_x = t.numbers(), t.numbers()
            forms.append(inner(x, j_x)-inner(x, k_x))
        t.end()
        print(f'  H, strength {strength}: N = {n}, E = {mp.nstr(energy, 12)}, E + 1/2 = '
              f'{mp.nstr(1000*(energy+mpf(1)/2), 5)} mEh, above the floor '
              f'{mp.nstr(1000*(energy-floor), 5)} mEh, u_E {mp.nstr(result["u"], 3)}')
        print(f'  (cc|cc) by the diagonal rule {mp.nstr(inner(c, j), 13)} hartree; x.(J - K)x, '
              f'smooth {[mp.nstr(v, 5) for v in forms[:5]]}, noise '
              f'{[mp.nstr(v, 5) for v in forms[5:]]}')

    def smooth(self, plan, k):
        """A polynomial of low degree times a Gaussian, at labels of the sites."""
        middle = [(m-1)/2 for m in plan.shape]
        result = []
        for i in range(plan.functions):
            u = [(a-b)/6 for a, b in zip(plan.triple(i), middle)]
            factor = (1, u[0], u[1], u[2], u[0]*u[1])[k]
            result.append(mpf((factor+0.25)*math.exp(-sum(v*v for v in u))))
        return result

    def complete(self, strength):
        """(cc|cc) by the diagonal rule less its complete integral, reported."""
        request = Request(53, [(1, ('0', '0', '0'))], strength=strength, margin='10',
                          sums=FULL_SUM)
        words = complete.share_words([('sum', complete.CUT, complete.PAIRS)], 1, [complete.STEPS])
        self.probe = self.others['complete']
        rows = self.good([request.words(), ['solve', 1, 1, 1, 1, encode(rounded('1e-7', 53))],
                          ['pairs'], words])
        x = complete.parsed(rows[-1])
        whole, rule = x['complete'][0], x['diagonal'][0]
        print(f'  H, strength {strength}: (cc|cc) complete {mp.nstr(whole, 13)}, by the diagonal '
              f'rule {mp.nstr(rule, 13)} hartree, difference {mp.nstr(1000*(rule-whole), 4)} mEh; '
              'no uncertainty is formed')
        check(abs(rule-mpf(5)/8) < mpf(1)/1000 and abs(rule-whole) < mpf(1)/1000,
              'size of the self-repulsion')


GROUPS = {'values': 1, 'derivative': 1, 'fields': 1, 'spin': 1, 'tiny': 0, 'edge': 0, 'counts': 0,
          'hidden': 0, 'norms': 0, 'below': 0, 'defects': 0, 'products': 0, 'scales': 0,
          'near': 0, 'nuclei': 0, 'early': 0, 'refusals': 0, 'unprepared': 0, 'control': (1, 2),
          'piece': 3, 'complete': 1}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('probe')
    parser.add_argument('--precision', type=int, required=True, choices=sorted(product.GOAL))
    parser.add_argument('--line', required=True, help='line data of the checker of G1')
    parser.add_argument('--product', help='probe of parts A and B of G2, for `control`')
    parser.add_argument('--complete', help='probe of part C of G2, for `complete`')
    parser.add_argument('--records', help='directory for the pieces of `control`')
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
        getattr(Determinant(args.probe, args.precision, args.line, {
            'product': args.product, 'complete': args.complete}, args.records), name)(*rest)
    for label, ratio in sorted(one.WORST.items()):
        print(f'  {label}: {mp.nstr(ratio, 5)}')


if __name__ == '__main__':
    main()
