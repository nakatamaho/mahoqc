#!/usr/bin/env python3
"""The step in the whole space of the gausslet MP2 energy on small sets: dense matrices (G5, part B).

Formulation: docs/formulation/gausslet/gausslet-mp2.md. Plan and limits:
docs/verification/gausslet-mp2.md. Arithmetic with 64 bits more than the scalar type on the arrays
that production has read, by the classes of mp2_gausslet.py, and no symbolic proof. Standard library
only.

              here                                          production
residual      GMP-EQ-006 as an N x N matrix                 its images of vectors
step          each element of R in the eigenvectors of T    sums of images e_k R (e_k z)
              times sum_k w_k exp(-tau_k v), v the sum of
              both kinetic energies and the shift
a             D : A D with the matrix A D                   2 y . F y - (e_i + e_j) y . y
traces        matrices                                      all unit vectors, or random signs

  step NAME [SHIFT]  residual, step, traces of each pair and spin, second step, order of the energies,
                 single random vectors, arrays of the active space
  frozen NAME    frozen core; the given orbitals turned among themselves
  scatter        results with different seeds against the exact variance GMP-EQ-106
  far            two far atoms against one
  refusals       test values of the signs, refusals, planned memory
  blocks         He against the energy of the whole basis by reflections
"""
import argparse
import json
import math
import sys
import tempfile
import time
from decimal import Decimal, getcontext
from operator import mul
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'tools/symbolic'))
import mp2_gausslet as g5  # noqa: E402
from mp2_gausslet import ONE, ZERO, check, dot, dyadic, size, times, turned  # noqa: E402

SECOND = Decimal('1.2')  # length of the second step
FAR = 1e-5
BATCH = 64  # potentials that production holds at once for the active space
WHOLE_HE = -0.03732069012240986  # hartree, by mp2_gausslet_blocks.py
MASK = 2**64-1


# The random signs, docs/design/gausslet-mp2.md#random-signs -----------------------------------------

def mixed(x):
    x = (x ^ (x >> 30))*0xBF58476D1CE4E5B9 & MASK
    x = (x ^ (x >> 27))*0x94D049BB133111EB & MASK
    return x ^ (x >> 31)


def chained(before, following):
    return mixed((before ^ following)+0x9E3779B97F4A7C15 & MASK)


def signs(seed, kind, vector, sites):
    stream = chained(chained(0, seed), (kind << 40)+vector)
    return [-1 if chained(stream, k) >> 63 else 1 for k in range(sites)]


# The dense step -------------------------------------------------------------------------------------

def plus(*parts):
    """The sum of factor times matrix for pairs of them."""
    rows = zip(*[m for _, m in parts])
    factors = [f for f, _ in parts]
    return [[dot(factors, v) for v in zip(*r)] for r in rows]


def rough(m):
    return [[float(v) for v in r] for r in m]


def magnitudes(m):
    return [[abs(v) for v in r] for r in m]


def product_trace(a, b):
    return sum(dot(r, s) for r, s in zip(a, b))


class Step:
    """All matrices of one space: R, D, A D for the pairs i <= j of active orbitals."""

    def __init__(self, space, frozen):
        self.space, self.reference = space, space.reference
        self.basis = basis = self.reference.basis
        n_o, sites = len(self.reference.c), range(basis.n)
        self.c, self.levels = self.reference.c, self.reference.levels
        self.pairs = [(i, j) for j in range(frozen, n_o) for i in range(frozen, j+1)]
        one, two, positive = basis.dense
        self.fock = [[one[i][k]-sum(o[i]*two[i][k]*o[k] for o in self.c)
                      + (self.reference.phi[i] if i == k else ZERO) for k in sites] for i in sites]
        _, self.tau, _ = space.energy(frozen)
        # Kinetic energy: eigenvectors of the three axes, their products in rows.
        axes = [g5.jacobi(m, basis.eps/2**60) for m in basis.kinetic]
        nx, ny, nz = basis.shape
        places = [(a, b, c) for c in range(nz) for b in range(ny) for a in range(nx)]
        self.kinetic = [axes[0][0][a]+axes[1][0][b]+axes[2][0][c] for a, b, c in places]
        x, y, z = (turned(u) for _, u in axes)
        self.modes = [[p*q*r for r in z[c] for q in y[b] for p in x[a]] for a, b, c in places]
        # GMP-EQ-105 by the design: step 1.6, from 0.05/v_max to the first one from 6/v_min on.
        self.shift = {(i, j): Decimal('0.5')+max(ZERO, -self.levels[i]-self.levels[j])
                      for i, j in self.pairs}
        self.lowest = min(self.shift.values())
        highest = 2*max(self.kinetic)+max(self.shift.values())
        step = Decimal('1.6')
        self.exponents = [Decimal('0.05')/highest]
        while self.exponents[-1] < 6/self.lowest:
            self.exponents.append(self.exponents[-1]*step.exp())
        self.weights = [step*t for t in self.exponents]
        self.known, self.rough = {}, []
        # Limits, to first order. An element of R has the error `share` times the sum of its absolute
        # terms, `absolute`. Since D = P R, b = R : P R changes by 2 D : dR and a = D : A D by
        # 2 (P A D) : dR; the last multiplication by F adds its own rounding.
        absolute = [[abs(v) for v in r] for r in two]
        phi = [2*sum(dot(r, [v*v for v in o]) for o in self.c) for r in absolute]
        self.fock_terms = [[positive[i][k]+sum(abs(o[i]*o[k]) for o in self.c)*absolute[i][k]
                            + (phi[i] if i == k else ZERO) for k in sites] for i in sites]
        self.share = 4*(basis.count+4*space.m)*basis.eps/Decimal(space.least).sqrt()
        self.fock_terms = rough(self.fock_terms)
        self.first, self.absolute = {}, {}
        for i, j in self.pairs:
            source = [[self.c[i][a]*two[a][b]*self.c[j][b] for b in sites] for a in sites]
            x = turned(space.vectors)
            u = times(times(x, self.tau[i, j]), space.vectors)
            level = self.levels[i]+self.levels[j]
            r = self.projected(plus((ONE, source), (ONE, times(self.fock, u)),
                                    (ONE, times(u, self.fock)), (-level, u)))
            self.first[i, j] = self.with_step(r, i, j)
            u = rough(magnitudes(u))
            self.absolute[i, j] = plus((1, rough(magnitudes(source))), (1, times(self.fock_terms, u)),
                                       (1, times(u, self.fock_terms)), (float(abs(level)), u))

    def like(self, m):
        """Orbitals, F and eigenvectors of T in the numbers of m: float for the limits only."""
        if isinstance(m[0][0], Decimal):
            return self.c, self.fock, self.modes
        if not self.rough:
            self.rough += [rough(self.c), rough(self.fock), rough(self.modes)]
        return self.rough

    def projected(self, m):
        """Pi m Pi, twice, because the orbitals are orthonormal to rounding only."""
        c = self.like(m)[0]
        for _ in range(2):
            right = [[dot(o, r) for r in m] for o in c]
            m = turned([[v-sum(r[i]*o[k] for r, o in zip(right, c)) for k, v in enumerate(row)]
                        for i, row in enumerate(m)])
        return m

    def inverse(self, v):
        """The sum GMP-EQ-105."""
        key = v.quantize(Decimal(1).scaleb(-getcontext().prec+12))
        if key not in self.known:
            self.known[key] = dot(self.weights, [(-t*v).exp() for t in self.exponents])
        return self.known[key]

    def with_step(self, r, i, j):
        """R, D and A D."""
        d = self.applied(r, i, j)
        return r, d, self.raised(d, i, j)

    def raised(self, d, i, j):
        """A D."""
        fock, kind = self.like(d)[1], type(d[0][0])
        return self.projected(plus((kind(1), times(fock, d)), (kind(1), times(d, fock)),
                                   (kind(-self.levels[i]-self.levels[j]), d)))

    def applied(self, r, i, j):
        """Pi [P r] Pi."""
        modes, kind = self.like(r)[2], type(r[0][0])
        inner = times(times(modes, r), turned(modes))
        s, t = self.shift[i, j], self.kinetic
        inner = [[v*kind(self.inverse(t[p]+t[q]+s)) for q, v in enumerate(row)]
                 for p, row in enumerate(inner)]
        return self.projected(times(times(turned(modes), inner), modes))

    def second(self, theta):
        """The same after the first step, and the absolute terms of what the residual gets."""
        result, absolute = {}, {}
        for (i, j), (r, d, raised) in self.first.items():
            result[i, j] = self.with_step(plus((ONE, r), (-theta, raised)), i, j)
            d, one = rough(magnitudes(d)), float(theta)
            absolute[i, j] = plus((one, times(self.fock_terms, d)), (one, times(d, self.fock_terms)),
                                  (one*float(abs(self.levels[i]+self.levels[j])), d))
        return result, absolute

    def traces(self, matrices, theta=ZERO, extra=None):
        """{(i, j): [(b, its limit, a, its limit) for S, T]}, and the sums b and a with limits. After
        a first step, dR^ = (1 - theta A P) dR + the rounding of theta A D."""
        result, total, theta, share = {}, [ZERO]*4, float(theta), float(self.share)
        for (i, j), (r, d, raised) in matrices.items():
            result[i, j], level = [], self.levels[i]+self.levels[j]
            # The matrices that dR is multiplied by, for b and for a.
            weights = [rough(d), self.applied(rough(raised), i, j)]
            for sign, factor in ((1, 1), (-1, 3)):
                rs, ds, up, *both = (split(m, sign) for m in (r, d, raised, *weights))
                small = rough(magnitudes(ds))
                rounding = share*product_trace(rough(magnitudes(rs)), small)
                action = share*(2*product_trace(small, times(self.fock_terms, small))
                                + float(abs(level))*size(small)**2)
                values = []
                for value, w, own in ((product_trace(rs, ds), both[0], rounding),
                                      (product_trace(ds, up), both[1], action)):
                    limit = own
                    if extra:
                        limit += 2*share*product_trace(magnitudes(w), extra[i, j])
                        w = plus((1, w), (-theta, self.applied(self.raised(w, i, j), i, j)))
                    limit += 2*share*product_trace(magnitudes(w), self.absolute[i, j])
                    values += [value, Decimal(limit)]
                result[i, j].append(values)
                weight = factor*(1 if i == j else 2)
                total = [t+weight*v for t, v in zip(total, values)]
        return result, total


def split(m, sign):
    """The symmetric or the antisymmetric part."""
    return [[(u+sign*v)/2 for u, v in zip(p, q)] for p, q in zip(m, turned(m))]


class Vector:
    """R z and D z of every ordered pair for one vector, b(z) and a(z), with limits: to first order for
    the residual; for its images under the step by norms, that is, much wider."""

    def __init__(self, step, matrices, z, extra=None):
        self.z = [Decimal(v) for v in z]
        for o in step.c:
            self.z = [v-w*k for k in [dot(o, self.z)] for v, w in zip(self.z, o)]
        length, share = [float(abs(v)) for v in self.z], float(step.share)
        widest = float(step.inverse(step.lowest))
        self.images, self.limits, self.traces, self.total = {}, {}, {}, [ZERO]*4
        for (i, j), (r, d, _) in matrices.items():
            most = plus((1, step.absolute[i, j]), *([(1, extra[i, j])] if extra else []))
            for k, turn in (((i, j), False), ((j, i), True)):
                r, d, most = (turned(m) if turn else m for m in (r, d, most))
                self.images[k] = [[dot(q, self.z) for q in m] for m in (r, d)]
                near = size([[dot(q, length) for q in most]])
                far = widest*size(most)*size([length])
                if extra:  # the error of D z times A
                    near += size(step.fock_terms)*far
                    far = widest*size(step.fock_terms)*far
                self.limits[k] = Decimal(2*share*near), Decimal(2*share*far)
            self.traces[i, j] = []
            level = step.levels[i]+step.levels[j]
            for sign, factor in ((1, 1), (-1, 3)):
                rz, y = ([(u+sign*v)/2 for u, v in zip(self.images[i, j][p], self.images[j, i][p])]
                         for p in (0, 1))
                er, ed = (max(self.limits[i, j][p], self.limits[j, i][p]) for p in (0, 1))
                fy = [2*dot(q, y)-level*v for q, v in zip(step.fock, y)]
                small = [float(abs(v)) for v in y]
                terms = [2*dot(q, small)+float(abs(level))*v for q, v in zip(step.fock_terms, small)]
                values = [dot(rz, y), er*size([y])+ed*size([rz])+step.share*size([rz])*size([y]),
                          dot(y, fy), 2*ed*size([fy])+Decimal(share*dot(small, terms))]
                self.traces[i, j].append(values)
                weight = factor*(1 if i == j else 2)
                self.total = [t+weight*v for t, v in zip(self.total, values)]


# Production -----------------------------------------------------------------------------------------

class Sample:
    """b and a of one vector, or of all unit vectors."""

    def __init__(self, answer, pairs):
        start = answer.at
        self.pairs = {}
        for _ in range(pairs):
            key = answer.count(), answer.count()
            self.pairs[key] = answer.numbers(4)  # b of S and T, a of S and T
        self.b, self.a = answer.numbers(2)
        self.words = answer.words[start:answer.at]


class Mean:
    def __init__(self, answer, pairs):
        self.theta, self.mean, self.deviation = answer.numbers(3)
        self.samples = [Sample(answer, pairs) for _ in range(answer.count())]


def compare_traces(shares, sample, traces, total, label):
    check(sample.pairs.keys() == traces.keys(), 'pairs of the traces')
    for k, parts in traces.items():
        for spin, (b, limit_b, a, limit_a) in enumerate(parts):
            if k[0] == k[1] and spin == 1:
                check(sample.pairs[k][1] == sample.pairs[k][3] == 0, 'triplet part of one orbital')
                continue
            shares.within(f'{label} b', sample.pairs[k][spin], b, limit_b)
            shares.within(f'{label} a', sample.pairs[k][2+spin], a, limit_a)
    shares.within(f'{label} sums', sample.b, total[0], total[1])
    shares.within(f'{label} sums', sample.a, total[2], total[3])


def compare_vector(shares, probe, step, matrices, theta, place, extra=None):
    """The images of one random vector, element by element, and its traces."""
    seed, kind, vector = place
    exact = Vector(step, matrices, signs(seed, kind, vector, step.basis.n), extra)
    answer = probe.good(f'images {dyadic(theta)} {seed} {kind} {vector}')
    ordered = answer.count()
    active = sorted({i for i, _ in step.pairs})
    check(ordered == len(active)**2, 'ordered pairs')
    for a, b in zip(answer.vectors(1)[0], exact.z):
        shares.within('projected z', a, b, step.share)
    found = [answer.vectors(ordered), answer.vectors(ordered)]
    signs_of = step.reference.signs
    for (i, j), images in exact.images.items():
        at = active.index(i)+len(active)*active.index(j)
        sign = signs_of[i]*signs_of[j]
        for part, name in enumerate(('R z', 'D z')):
            for a, b in zip(found[part][at], images[part]):
                shares.within(name+(' second' if extra else ''), sign*a, b, exact.limits[i, j][part])
    sample = Sample(answer, len(step.pairs))
    compare_traces(shares, sample, exact.traces, exact.total, 'vector, second' if extra else 'vector')
    answer.end()
    return sample


def compare_active(shares, probe, reference, found):
    """GMP-EQ-012, every element: all indices occupied to all virtual. Returns the number of pairs."""
    basis = reference.basis
    functions = [[s*v for v in c] for s, c in zip(reference.signs, reference.c)]+found.vectors
    m = len(functions)
    answer = probe.good('active')
    check(answer.count() == m, 'functions of the active space')
    h, count = answer.vectors(m), answer.count()
    values = answer.numbers(count)
    answer.end()
    pairs = [(p, q) for q in range(m) for p in range(q+1)]
    check(count == len(pairs)*(len(pairs)+1)//2, 'number of integrals')
    share = 4*(basis.count+4*m)*basis.eps
    _, two, positive = basis.dense
    size_of = [[abs(v) for v in f] for f in functions]
    for q, f in enumerate(functions):
        image, most = basis.h(f), [dot(r, size_of[q]) for r in positive]
        for p in range(m):
            shares.within('h', h[q][p], dot(functions[p], image), share*dot(size_of[p], most))
    products = [list(map(mul, functions[p], functions[q])) for p, q in pairs]
    at = 0
    for k, right in enumerate(products):
        potential = basis.potential(right)
        most = [dot([abs(v) for v in r], [abs(v) for v in right]) for r in two]
        for left in products[:k+1]:
            shares.within('(pq|rs)', values[at], dot(left, potential),
                          share*dot([abs(v) for v in left], most))
            at += 1
    return len(pairs)


def begin(args, name, directory, shift=ZERO):
    path = g5.export(args, name, directory)
    basis = g5.Basis(path, shift)
    reference = g5.Reference(basis)
    probe = g5.Probe(args.probe, args.bits)
    probe.good(f'shifted {path} {dyadic(shift)}' if shift else f'read {path}')
    return path, basis, reference, probe


def refer(probe, basis, reference, frozen):
    limit = dyadic(basis.exact(max(basis.residual_limit, 100*basis.count*basis.eps)))
    reference.take_signs(probe.good(f'reference {frozen} {limit}'))


def space_of(probe, basis, reference, shells):
    probe.good(f'functions {g5.shells_text(shells, basis)}')
    space, left_out = g5.Space.of(reference, basis.functions(shells))
    answer = probe.good('space 1')
    check([answer.count(), answer.count()] == left_out, 'functions left out')
    return space, g5.Found(answer)


# Tests ----------------------------------------------------------------------------------------------

def test_step(args, name, shift, directory):
    shares = g5.Shares()
    path, basis, reference, probe = begin(args, name, directory, shift)
    shells, cuts = g5.SETS[name][3:]
    refer(probe, basis, reference, 0)
    space, found = space_of(probe, basis, reference, shells)
    g5.compare(shares, found, space, 0)
    if shift:  # a constant in F changes nothing in the energy of the space
        plain = g5.Space.of(g5.Reference(g5.Basis(path)), basis.functions(shells))[0]
        old, new = plain.energy(0)[0], space.energy(0)[0]
        limits = space.limits(0)[1]
        for k in old:
            for a, b in zip(old[k], new[k]):
                shares.within('without the shift', b, a, limits[k])
        check(plain.reference.levels[-1] < 0 < reference.levels[0], 'levels before and after')
    pairs = compare_active(shares, probe, reference, found)
    # One set must need a second batch of potentials, which is not full.
    check(name != 'S3w' or (pairs > BATCH and pairs % BATCH), 'one batch holds all pairs')
    # The smaller space of the first cut, as in the order of work.
    space, found, _ = g5.compare_cut(shares, probe, space, 0, ('count', cuts[0]))
    compare_active(shares, probe, reference, found)
    step = Step(space, 0)
    for (i, j), (r, d, _) in step.first.items():
        inside = times(times(space.vectors, r), turned(space.vectors))
        check(size(inside) <= size(r)*basis.eps, 'X^T R X is not zero')
    answer = probe.good('sum')
    check(answer.count() == len(step.exponents), 'terms of the sum')
    for a, b in zip(answer.numbers(2*len(step.exponents)), step.exponents+step.weights):
        shares.within('sum', a, b, basis.count*basis.eps*b)

    # Exact traces, each pair and spin by itself.
    exact, total = step.traces(step.first)
    sample = Sample(probe.good(f'exact {dyadic(0)}'), len(step.pairs))
    compare_traces(shares, sample, exact, total, 'exact')
    b, a = total[0], total[2]
    theta = b/a
    rounded = basis.exact(theta)
    second, extra = step.second(rounded)
    after, summed = step.traces(second, rounded, extra)
    sample = Sample(probe.good(f'exact {dyadic(rounded)}'), len(step.pairs))
    compare_traces(shares, sample, after, summed, 'second')
    # The order of the energies with exact traces.
    left = 2*SECOND*summed[0]-SECOND**2*summed[2]
    e = space.energy(0)[0]
    weight = {k: 1 if k[0] == k[1] else 2 for k in e}
    in_space = sum(weight[k]*(v[0]+3*v[1]) for k, v in e.items())
    if args.bits in (24, 53) or basis.n < 60:
        whole, _ = g5.whole_energy(reference, 0)
        whole = sum(weight[k]*(v[0]+3*v[1]) for k, v in whole.items())
        one = in_space-b*b/a
        check(whole < one < in_space, 'order of the energies')
        check(0 < left < one-whole, 'the second step shows more than is left')
        print(f'{name}: E2 {float(1000*whole):.6f}, with one step {float(1000*one):.6f}, space '
              f'{float(1000*in_space):.6f} mEh; left {float(1000*(one-whole)):.6f}, shown '
              f'{float(1000*left):.6f}; theta {float(theta):.4f}, {len(step.exponents)} terms, '
              f'levels {[round(float(x), 3) for x in reference.levels]}')

    random_path(args, shares, probe, step, found, in_space)
    probe.close()
    shares.show(name)


def test_frozen(args, name, directory):
    """The lowest orbital without excitations: it stays in the projector and in F. And the given orbitals
    turned among themselves."""
    shares = g5.Shares()
    _, basis, reference, probe = begin(args, name, directory)
    shells = g5.SETS[name][3]
    refer(probe, basis, reference, 1)
    space, _ = space_of(probe, basis, reference, shells)
    step = Step(space, 1)
    exact, total = step.traces(step.first)
    compare_traces(shares, Sample(probe.good(f'exact {dyadic(0)}'), 1), exact, total, 'frozen')
    second, extra = step.second(ONE)
    after, summed = step.traces(second, ONE, extra)
    compare_traces(shares, Sample(probe.good(f'exact {dyadic(1)}'), 1), after, summed, 'second')
    compare_vector(shares, probe, step, second, ONE, (3, 2, 0), extra)
    probe.good('turn 0 1')
    refer(probe, basis, reference, 1)
    probe.good('space 0')
    compare_traces(shares, Sample(probe.good(f'exact {dyadic(0)}'), 1), exact, total, 'turned')
    probe.close()
    shares.show(name)


def random_path(args, shares, probe, step, found, in_space):
    """step_energy with few vectors: each sample against the dense matrices, and what is made of them."""
    basis, pairs, seed, count, more = step.basis, len(step.pairs), 5, 6, 2
    answer = probe.good(f'step {seed} {count} {more}')
    opposite, same, energy, theta, inside, most = answer.numbers(6)
    changes = answer.numbers(2*pairs)
    lengths = [Sample(answer, pairs) for _ in range(answer.count())]
    check(len(lengths) == 16, 'vectors for the length')
    check(answer.count() == 2, 'means')
    first, second = Mean(answer, pairs), Mean(answer, pairs)
    magnitude = answer.number()
    answer.end()
    check(0 <= inside <= most, 'part in the space')
    shares.worst['inside'] = float(inside/most)
    eps = 64*basis.eps
    shares.within('theta', theta, sum(s.b for s in lengths)/sum(s.a for s in lengths), eps*theta)
    check(first.theta == theta and len(first.samples) == count and len(second.samples) == more, 'samples')
    shares.within('second length', second.theta, SECOND, eps)
    for x in (first, second):
        q = [2*x.theta*s.b-x.theta**2*s.a for s in x.samples]
        scale = max(2*x.theta*abs(s.b)+x.theta**2*s.a for s in x.samples)
        mean = sum(q)/len(q)
        shares.within('mean', x.mean, mean, eps*scale)
        shares.within('deviation', x.deviation**2, sum((v-mean)**2 for v in q)/(len(q)*(len(q)-1)),
                      eps*scale**2)
    scale = eps*(abs(in_space)+scale+sum(map(abs, changes)))+step.basis.count*basis.eps*abs(in_space)
    shares.within('energy with step', energy, found.total-first.mean, scale)
    shares.within('spin parts', opposite+same, energy, scale)
    shift = ZERO
    for p, k in enumerate(step.pairs):
        for spin in (0, 1):
            change = -sum(2*theta*s.pairs[k][spin]-theta**2*s.pairs[k][2+spin] for s in first.samples)/count
            shares.within('changes', changes[2*p+spin], change, scale)
            shift += (1 if k[0] == k[1] else 2)*change
    shares.within('opposite spin', opposite, found.opposite+shift, scale)
    shares.within('magnitude', magnitude, Decimal('1.5')*(second.mean+3*second.deviation),
                  eps*magnitude)
    # Three disjoint sets of vectors; one of them alone in a new process has the same bits.
    matrices, extra = step.second(theta)
    for kind, samples, m, length, more in ((0, lengths, step.first, ZERO, None),
                                           (1, first.samples[:1], step.first, ZERO, None),
                                           (2, second.samples[:1], matrices, theta, extra)):
        for k, s in enumerate(samples):
            alone = compare_vector(shares, probe, step, m, length, (seed, kind, k), more)
            check(alone.words == s.words, 'bits of a sample depend on the other vectors')
    longer = Mean(probe.good(f'lowering 1 {dyadic(theta)} {seed} {count+3}'), pairs)
    check([s.words for s in longer.samples[:count]] == [s.words for s in first.samples],
          'bits depend on the number of vectors')
    other = Mean(probe.good(f'lowering 1 {dyadic(theta)} {seed+1} 2'), pairs)
    check(other.samples[0].words != first.samples[0].words, 'the seed has no effect')


def test_scatter(args, directory):
    """GMP-EQ-106 and the printed deviation. 256 results have a relative uncertainty of 4.4 % in
    their scatter, so 20 % are 4.5 standard deviations."""
    path, basis, reference, probe = begin(args, 'S8n', directory)
    refer(probe, basis, reference, 0)
    space, _ = space_of(probe, basis, reference, g5.SETS['S8n'][3])
    step = Step(space, 0)
    _, total = step.traces(step.first)
    theta = basis.exact(total[0]/total[2])
    mean = float(2*theta*total[0]-theta**2*total[2])
    # The matrix of q(z) with Pi on both sides, and its symmetric part.
    n = basis.n
    matrix = [[ZERO]*n for _ in range(n)]
    for (i, j), (r, d, _) in step.first.items():
        level = step.levels[i]+step.levels[j]
        for sign, factor in ((1, 1), (-1, 3)):
            rs, ds = ([[(u+sign*v)/2 for u, v in zip(p, q)] for p, q in zip(m, turned(m))] for m in (r, d))
            f = [[2*v-(level if a == b else ZERO) for b, v in enumerate(row)]
                 for a, row in enumerate(step.fock)]
            weight = factor*(1 if i == j else 2)
            matrix = plus((ONE, matrix), (2*theta*weight, times(turned(rs), ds)),
                          (-theta**2*weight, times(turned(ds), times(f, ds))))
    m = step.projected([[(u+v)/2 for u, v in zip(p, q)] for p, q in zip(matrix, turned(matrix))])
    check(abs(sum(m[k][k] for k in range(n))-Decimal(mean)) < Decimal('1e-12'), 'trace of the matrix')
    vectors, results = 64, 256
    exact = math.sqrt(2*float(sum(v*v for r in m for v in r)-sum(m[k][k]**2 for k in range(n)))/vectors)
    answer = probe.good(f'scatter {dyadic(theta)} {vectors} {results}')
    values = [float(v) for v in answer.numbers(2*results)]
    means, deviations = values[::2], values[1::2]
    middle = sum(means)/results
    scatter = math.sqrt(sum((v-middle)**2 for v in means)/(results-1))
    printed = math.sqrt(sum(v*v for v in deviations)/results)
    probe.close()
    print(f'exact {1000*mean:.6f}, mean of the results {1000*middle:.6f} mEh, off by '
          f'{(middle-mean)/(exact/math.sqrt(results)):.2f} standard deviations; deviation of one result: '
          f'exact {1000*exact:.6f}, scatter {1000*scatter:.6f}, printed {1000*printed:.6f}')
    check(abs(middle-mean) <= 4*exact/math.sqrt(results), 'the mean is biased')
    check(abs(scatter/exact-1) <= 0.2 and abs(printed/exact-1) <= 0.2, 'the deviation is wrong')


def test_far(args, directory):
    """Two He atoms 100 bohr apart against one alone, in the same basis and with the nucleus of the
    other atom without its charge. Exact traces."""
    g5.SETS['far'] = ([('He', 0), ('He', 100)], [(0, 2), (1, 2), (0, 1), (1, 1)],
                      {'core_factor': 3, 'spacing': 50, 'box': {'margin': 2},
                       'coulomb_sum': {'tolerance': '1e-3', 'range': 200, 'last_node': 200}}, None, None)
    path = g5.export(args, 'far', directory)
    basis = g5.Basis(path)
    probe = g5.Probe(args.probe, args.bits)
    results = []
    for command, atoms in (('read', (0, 1)), ('alone', (0,))):
        probe.good(f'{command} {path}')
        residual = probe.good('reference 0 1p-10').number()
        shells = [(a, l, x) for a in atoms for l, x in ((0, ['0.4', '1.5']), (1, ['0.8']))]
        probe.good(f'functions {g5.shells_text(shells, basis)}')
        answer = probe.good('space 0')
        answer.count(), answer.count()
        found = g5.Found(answer)
        pairs = len(found.pairs)
        first = Sample(probe.good(f'exact {dyadic(0)}'), pairs)
        theta = first.b/first.a
        results.append([found.total, first.b, first.a])
        print(f'{len(atoms)} atoms, {basis.n} functions, {len(found.levels)} virtual: residual '
              f'{float(residual):.1e}, theta {float(theta):.6f}', [float(1000*x) for x in results[-1]])
    probe.close()
    differences = [float(a/(2*b)-1) for a, b in zip(*results)]
    print('relative differences from twice one atom', differences)
    check(max(map(abs, differences)) < FAR, 'two far atoms are not twice one')


def test_refusals(args, directory):
    invalid, numerical = 'invalid_input', 'numerical_failure'
    path, basis, reference, probe = begin(args, 'S3', directory)
    # The test values of the design, and other seeds, sets and numbers.
    for seed, kind, vector in ((1, 0, 0), (1, 1, 0), (1, 2, 0), (2, 0, 0), (2**64-1, 1, 2**40-1), (0, 0, 7)):
        text = ''.join('-' if s < 0 else '+' for s in signs(seed, kind, vector, 300))
        check(probe.good(f'signs {seed} {kind} {vector} 300').words[1] == text, 'random signs')
        print(seed, kind, vector, text[:32], text.count('-'))
    probe.refused('signs 1 0 -1 1', invalid, 'outside the range')
    probe.refused(f'signs 1 0 {2**40} 1', invalid, 'outside the range')
    refer(probe, basis, reference, 0)
    shells = g5.SETS['S3'][3]
    space_of(probe, basis, reference, shells)
    probe.refused('step 1 1 0', invalid, 'Fewer than two random vectors for a mean')
    probe.refused('step 1 2 1', invalid, 'Fewer than two random vectors for a mean')
    probe.refused('step 1 2 -1', invalid, 'Fewer than two random vectors for a mean')
    # Too many vectors are refused by the plan and before the first one, in every type.
    most = 2**24
    check(probe.good(f'step-sizes {most} {most}').count() > most, 'planned bytes')
    for counts in (f'{most+1} 0', f'2 {most+1}', f'{2**40} 0'):
        for command in ('step-sizes', 'step 1'):
            probe.refused(f'{command} {counts}', invalid, 'More than 2^24')
    probe.refused(f'lowering 1 1p0 1 {most+1}', invalid, 'More than 2^24')
    probe.refused('step-sizes 1 0', invalid, 'Fewer than two random vectors for a mean')
    probe.refused('lowering 1 0p0 1 2', invalid, 'Invalid length')
    check(probe.good('step 1 2 0').count is not None, 'step without a second one')
    # Bytes in use, for both kinds of the second step.
    for vectors, more in ((2, 0), (2, 2), (200, 0)):
        answer = probe.good(f'step-memory {vectors} {more}')
        peak, planned, active, planned_active = (answer.count() for _ in range(4))
        print(f'{vectors} and {more} vectors: {peak} of {planned} bytes, active space {active} of '
              f'{planned_active}')
        check(peak <= planned and active <= planned_active, 'more bytes in use than planned')
    # Amplitudes that are not those of the space leave a residual in it.
    probe.good('mix double')
    probe.refused('step 1 2 0', numerical, 'part in the space')
    # An occupied orbital above empty levels that the space does not contain.
    x = basis.functions([(0, 1, ['1.5'])])[0]
    probe.good('orbitals 1 '+' '.join(dyadic(basis.exact(v)) for v in x))
    probe.good(f'reference 0 {dyadic(2**20)}')
    probe.good('functions 1 0 0 1 1p10')
    probe.good('space 0')
    probe.refused('step 1 2 0', numerical, 'below the occupied ones')
    probe.close()


def test_blocks(args, directory):
    """Check 1 of the plan for He at the strength 0.35: E1 with 128 vectors, seed 1, against the energy
    of the whole basis by reflections, which needs NumPy. Without it, against the recorded value."""
    directory = args.name or directory
    start = time.monotonic()
    grid = g5.he_grid(args, directory)
    probe, _, found = g5.he_space(args, grid)
    middle = time.monotonic()
    answer = probe.good('step 1 128 8')
    end = time.monotonic()
    probe.close()
    energies = [1000*float(v) for v in answer.numbers(4)]
    one, theta = energies[2], energies[3]/1000
    answer.numbers(4)  # part in the space with its limit, changes of the pair
    [Sample(answer, 1) for _ in range(answer.count())]
    answer.count()
    first, second = Mean(answer, 1), Mean(answer, 1)
    left, sigma = 1000*float(answer.number()), 1000*float(first.deviation)
    print(f'E2[X] {float(1000*found.total):.6f} with {len(found.levels)} functions, E1 {one:.6f} +- '
          f'{sigma:.6f}, theta {theta:.4f}; second step {float(1000*second.mean):.6f} +- '
          f'{float(1000*second.deviation):.6f}, magnitude {left:.6f} mEh; {middle-start:.0f} s before the '
          f'step, {end-middle:.0f} s for it')
    compare_whole(1000*WHOLE_HE, one, sigma, left, 'recorded')
    try:
        import mp2_gausslet_blocks
    except ModuleNotFoundError:
        print('no NumPy: compared with the recorded value only')
        return
    whole = mp2_gausslet_blocks.whole_energy(grid)
    check(abs(whole-WHOLE_HE) < 1e-10, f'whole basis {whole!r}, recorded {WHOLE_HE!r}')
    compare_whole(1000*whole, one, sigma, left, 'blocks')


def compare_whole(whole, one, sigma, left, name):
    print(f'{name}: whole basis {whole:.6f}, E1 less this {one-whole:.6f} mEh = '
          f'{(one-whole)/sigma:.2f} standard deviations')
    check(sigma <= 0.02 and -4*sigma <= one-whole <= 4*sigma+left, 'check 1 of the plan')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('test', choices=['step', 'frozen', 'scatter', 'far', 'refusals', 'blocks'])
    parser.add_argument('name', nargs='?', help='a set, or for `blocks` a directory to keep the files')
    parser.add_argument('shift', nargs='?', default='0')
    parser.add_argument('--bits', type=int, default=53, choices=g5.TYPES)
    parser.add_argument('--program', required=True, help='mahoqc-gausslet-scf')
    parser.add_argument('--probe', required=True, help='test_gausslet_mp2')
    parser.add_argument('--mp2', help='not used')
    args = parser.parse_args()
    dyadic.bits = args.bits
    getcontext().prec = math.ceil((args.bits+64)*math.log10(2))+4
    getcontext().Emin, getcontext().Emax = -999999999, 999999999
    with tempfile.TemporaryDirectory() as directory:
        if args.test == 'step':
            test_step(args, args.name, Decimal(args.shift), directory)
        elif args.test == 'frozen':
            test_frozen(args, args.name, directory)
        else:
            {'scatter': test_scatter, 'far': test_far, 'refusals': test_refusals,
             'blocks': test_blocks}[args.test](args, directory)


if __name__ == '__main__':
    main()
