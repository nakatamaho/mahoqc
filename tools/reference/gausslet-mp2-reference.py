#!/usr/bin/env python3
"""Second-order energies of closed shells without gausslets and Gaussians: one task, one result file.

Equations: GMP-EQ-110 (atom) and GMP-EQ-111, GMP-EQ-112 (two nuclei) of
docs/derivations/gausslet/gausslet-mp2.md. Settings and rules: docs/verification/gausslet-mp2.md,
"References". Needs NumPy. Floating-point arithmetic, no proof.

  atom     He or Be: radial functions on finite elements, one term of the series for each l
  nuclei   two charges on an axis, the second one may be zero: associated Legendre functions with
           l <= L times finite elements in xi, all m; one energy for each L

The result has the energies e_S and e_T of each pair with the factor 2-delta_ij and without the
factor 3 of T: for `atom` for each l, for `nuclei` summed over all m. The tail GMP-EQ-113 and the
uncertainty are formed from these files by measure-gausslet-mp2.py. Hartree and bohr.

The elements of the orbitals grow geometrically from --first to --extent. The potential of a product
has the same elements, each divided into --split parts, and more of them up to --far. For `atom` what
lies beyond --far is exact; for `nuclei` the potential is zero there, so 1/r12 is too small by nearly the
constant 1/far: every repulsion of two charges falls by it, and every difference of a virtual and an
occupied level by the same number, 1e-9 hartree with the default. The change of --far covers both.
"""
import argparse
import json
import math
import os
import time
from pathlib import Path

import numpy as np
from numpy.polynomial import legendre

RESIDUAL = 1e-8  # hartree, largest element of the commutator of Fock and density matrix


def check(good, message):
    if not good:
        raise SystemExit(f'gausslet-mp2-reference: {message}')


class Elements:
    """Polynomials on finite elements, continuous, one function for each node of Gauss and Lobatto."""

    def __init__(self, edges, order):
        self.edges, self.order = np.asarray(edges, float), order
        inner = legendre.legroots(legendre.legder([0]*order+[1])).real
        self.nodes = np.concatenate([[-1], np.sort(inner), [1]])
        self.inverse = np.linalg.inv(legendre.legvander(self.nodes, order))
        self.size = (len(edges)-1)*order+1

    def points(self, count):
        x, w = legendre.leggauss(count)
        half = np.diff(self.edges)/2
        return (self.edges[:-1, None]+half[:, None]*(x+1)).ravel(), (half[:, None]*w).ravel()

    def at(self, x):
        """Values and derivatives, points by functions; zero outside of the elements."""
        values, slopes = np.zeros((len(x), self.size)), np.zeros((len(x), self.size))
        place = np.searchsorted(self.edges, x)-1
        for e in range(len(self.edges)-1):
            rows = np.nonzero(place == e)[0]
            half = (self.edges[e+1]-self.edges[e])/2
            local = (x[rows]-self.edges[e])/half-1
            derived = np.stack([legendre.legval(local, legendre.legder(row))
                                for row in np.eye(self.order+1)], 1)
            columns = slice(e*self.order, (e+1)*self.order+1)
            values[rows, columns] = legendre.legvander(local, self.order)@self.inverse
            slopes[rows, columns] = derived@self.inverse/half
        return values, slopes


def divided(edges, parts):
    return np.concatenate([[edges[0]]]+[a+(b-a)*np.arange(1, parts+1)/parts
                                        for a, b in zip(edges, edges[1:])])


def half_inverse(matrix):
    """X with X^T M X = 1."""
    return np.linalg.inv(np.linalg.cholesky(matrix)).T


def lowest(matrix, x):
    levels, c = np.linalg.eigh(x.T@matrix@x)
    return levels, x@c


def self_consistent(core, x, occupied, two_electron):
    """Orbitals, levels, electronic energy and residual. The Fock matrices are extrapolated."""
    c = lowest(core, x)[1][:, :occupied]
    overlap = np.linalg.inv(x@x.T)
    matrices, errors = [], []
    for iteration in range(60):
        fock = core+two_electron(c)
        density = c@c.T
        energy = float(np.sum(density*(core+fock)))
        error = fock@density@overlap
        error = x.T@(error-error.T)@x
        residual = float(np.abs(error).max())
        if residual < RESIDUAL:
            levels, c = lowest(fock, x)
            return c[:, :occupied], levels[:occupied], energy, residual, iteration+1
        matrices, errors = (matrices+[fock])[-8:], (errors+[error])[-8:]
        n = len(errors)
        system = np.ones((n+1, n+1))
        system[n, n] = 0
        system[:n, :n] = [[np.sum(a*b) for a in errors] for b in errors]
        system[:n, :n] /= system[n-1, n-1]
        part = np.linalg.lstsq(system, np.eye(n+1)[n], rcond=None)[0][:n]
        c = lowest(sum(p*m for p, m in zip(part, matrices)), x)[1][:, :occupied]
    raise SystemExit(f'gausslet-mp2-reference: no convergence, residual {residual:.1e}')


def pair_energies(integrals, occupied, virtual):
    """[i, j, e_S, e_T] with the factor 2-delta_ij, from the matrices (ia|jb)."""
    found = []
    for (i, j), g in integrals.items():
        t = g/(occupied[i]+occupied[j]-virtual[:, None]-virtual)
        direct, exchange = float(np.sum(g*t)), float(np.sum(g.T*t))
        factor = 1 if i == j else 2
        found.append([i, j, factor*(direct+exchange)/2, 0.0 if i == j else factor*(direct-exchange)/2])
    return found


def atom(args):
    """GMP-EQ-110."""
    occupied = args.charge//2
    check(args.charge in (2, 4), 'the atom has to be He or Be')
    edges = np.concatenate([[0], np.geomspace(args.first, args.extent, args.elements)])
    orbital = Elements(edges, args.order)
    edges = divided(edges, args.split)
    if args.far > args.extent:
        count = max(1, round(math.log(args.far/args.extent)/math.log(1.3)))
        edges = np.concatenate([edges, np.geomspace(args.extent, args.far, count+1)[1:]])
    potential, end = Elements(edges, args.order), edges[-1]
    r, w = potential.points(2*args.order+6)
    p, dp = (m[:, 1:-1] for m in orbital.at(r))  # zero at both ends
    v, dv = (m[:, 1:-1] for m in potential.at(r))

    def form(a, weight, b):
        return a.T@((w*weight)[:, None]*b)
    x = half_inverse(form(p, np.ones_like(r), p))
    inverse_square = form(p, r**-2, p)/2
    core = form(dp, np.ones_like(r), dp)/2-args.charge*form(p, 1/r, p)
    v0, v2 = form(dv, np.ones_like(r), dv), form(v, r**-2, v)

    def repulsion(l):
        """For radial functions a, b: the matrix of the products a x, b y in the kernel r<^l/r>^(l+1)."""
        half = np.linalg.inv(np.linalg.cholesky(v0+l*(l+1)*v2))

        def one(a):
            return math.sqrt(2*l+1)*half@form(v, a/r, p), (w*a*(r/end)**l)@p/math.sqrt(end)
        return lambda a, b: one(a)[0].T@one(b)[0]+np.outer(one(a)[1], one(b)[1])

    def coulomb(c):
        density = 2*np.sum((p@c)**2, axis=1)
        u = v@np.linalg.solve(v0, v.T@(w*density/r))/r+np.sum(w*density)/end
        return form(p, u, p)
    zero = repulsion(0)
    c, levels, energy, residual, iterations = self_consistent(
        core, x, occupied, lambda c: coulomb(c)-sum(zero(f, f) for f in (p@c).T))
    f, field, waves = (p@c).T, coulomb(c), []
    for l in range(args.waves+1):
        g = repulsion(l)
        fock = core+l*(l+1)*inverse_square+field-sum(g(a, a) for a in f)/(2*l+1)
        virtual, y = lowest(fock, x)
        if l == 0:
            check(np.abs(virtual[:occupied]-levels).max() < 1e-7, 'levels of the occupied orbitals')
            virtual, y = virtual[occupied:], y[:, occupied:]
        check(virtual[0] > levels[-1], 'a virtual level below an occupied one')
        found = pair_energies({(i, j): y.T@g(f[i], f[j])@y for i in range(occupied)
                               for j in range(i, occupied)}, levels, virtual)
        waves.append([[i, j, s/(2*l+1), t/(2*l+1)] for i, j, s, t in found])
    return {'hartree_fock': energy, 'levels': levels.tolist(), 'residual': residual,
            'iterations': iterations, 'functions': len(core), 'waves': waves}


class Azimuth:
    """Matrices for one m, GMP-EQ-111. Order of the functions: xi slow, l fast."""

    def __init__(self, two, m):
        self.two, self.l = two, np.arange(m, two.last+1)
        x, w, half = two.x, two.w, two.half
        root = np.sqrt(x*x-1) if m % 2 else np.ones_like(x)

        def with_root(values, slopes, first):
            slopes = slopes*root[:, None]+(values*(x/root)[:, None] if m % 2 else 0)
            return (values*root[:, None])[:, first:-1], slopes[:, first:-1]
        first = 1 if m >= 2 else 0
        g, dg = with_root(*two.orbital, first)
        v, dv = with_root(*two.potential, first)
        self.p = two.legendre(m)

        def forms(f, df):
            return (df.T@((w*(x*x-1))[:, None]*df), f.T@(w[:, None]*f),
                    m*m*f.T@((w/(x*x-1))[:, None]*f))
        a, b, c = forms(v, dv)
        # Products of orbitals end with the elements of the orbitals: only this corner of the inverse.
        self.inside = np.abs(v[two.inner]).max(axis=0) > 0
        self.half = []
        for l in self.l:
            corner = np.linalg.inv(half*(a+l*(l+1)*b+c))[np.ix_(self.inside, self.inside)]
            self.half.append(np.linalg.cholesky((corner+corner.T)/2))
        self.g, self.v = g[two.inner], v[np.ix_(two.inner, self.inside)]
        n = np.eye(len(self.l))
        a, b, c = forms(g, dg)
        self.kinetic = half/2*(np.kron(a+c, n)+np.kron(b, np.diag(self.l*(self.l+1.0))))
        self.overlap = self.multiplied(np.ones_like(two.volume))
        charge, other = two.charges
        self.attraction = self.multiplied(-half**2*(charge*(two.xi-two.eta)+other*(two.xi+two.eta)) *
                                          two.weight/two.volume)

    def angular(self, weights):
        """For each xi the matrix of a function in the Legendre functions."""
        products = (self.p[:, :, None]*self.p[:, None, :]).reshape(len(self.p), -1)
        return weights@products

    def multiplied(self, function):
        """Matrix of a function of xi, eta over the orbitals, with the volume element."""
        n, k = self.g.shape[1], len(self.l)
        pairs = (self.g[:, :, None]*self.g[:, None, :]).reshape(len(self.g), -1)
        found = (pairs.T@self.angular(function*self.two.volume)).reshape(n, n, k, k)
        return found.transpose(0, 2, 1, 3).reshape(n*k, n*k)

    def products(self, orbital):
        """Z with (ia|jb) = Z_i^T Z_j, GMP-EQ-112."""
        n, k, f = self.g.shape[1], len(self.l), self.v.shape[1]
        pairs = (self.v[:, :, None]*self.g[:, None, :]).reshape(len(self.g), -1)
        beta = (pairs.T@self.angular(orbital*self.two.volume)).reshape(f, n, k, k)
        return np.concatenate([math.sqrt(2)*half.T@beta[:, :, i].reshape(f, n*k)
                               for i, half in enumerate(self.half)])


class TwoNuclei:
    def __init__(self, args):
        self.charges, self.last, self.half = args.charges, args.last, args.distance/2
        ends = [args.extent/self.half-1, args.far/self.half-1]  # xi-1
        check(ends[1] > ends[0] and args.outer >= 1, 'the potential has to reach farther than the orbitals')
        edges = 1+np.concatenate([[0], np.geomspace(args.first, ends[0], args.elements)])
        orbital = Elements(edges, args.order)
        outside = 1+np.geomspace(*ends, args.outer+1)[1:]
        potential = Elements(np.concatenate([divided(edges, args.split), outside]), args.order)
        self.x, self.w = potential.points(3*args.order//2+4)
        self.orbital, self.potential = orbital.at(self.x), potential.at(self.x)
        self.inner = self.x < edges[-1]
        self.eta_line, w = legendre.leggauss(3*self.last//2+8)
        self.xi, self.eta = self.x[self.inner][:, None], self.eta_line[None]
        self.weight = self.w[self.inner][:, None]*w
        self.volume = self.half**3*(self.xi**2-self.eta**2)*self.weight

    def legendre(self, m):
        """Normalized associated Legendre functions, l = m..L, by the recursion in l."""
        x = self.eta_line
        found = [np.full_like(x, math.sqrt(0.5))]
        for k in range(1, m+1):
            found[0] = found[0]*math.sqrt((2*k+1)/(2*k))*np.sqrt(1-x*x)
        before, factor = np.zeros_like(x), 0.0
        for l in range(m+1, self.last+1):
            new = math.sqrt((4*l*l-1)/(l*l-m*m))
            found.append(new*(x*found[-1]-factor*before))
            before, factor = found[-2], 1/new
        return np.stack(found, 1)


def nuclei(args):
    two = TwoNuclei(args)
    electrons = sum(args.charges)
    check(electrons in (2, 4) and min(args.charges) >= 0, 'two or four electrons')
    occupied, zero = electrons//2, Azimuth(two, 0)
    core, x = zero.kinetic+zero.attraction, half_inverse(zero.overlap)

    def on_grid(c):
        return [zero.g@column.reshape(zero.g.shape[1], -1)@zero.p.T for column in c.T]

    def field(f):
        """Coulomb potential of the occupied orbitals, m = 0."""
        moments = zero.v.T@(2*sum(a*a for a in f)*two.volume)@zero.p
        inside = np.stack([half@(half.T@moments[:, i]) for i, half in enumerate(zero.half)], 1)
        return 2*zero.v@inside@zero.p.T

    def two_electron(c):
        f = on_grid(c)
        return zero.multiplied(field(f))-sum(z.T@z for z in map(zero.products, f))
    c, levels, energy, residual, iterations = self_consistent(core, x, occupied, two_electron)
    f = on_grid(c)
    coulomb, total = field(f), {}
    for m in range(args.last+1):
        block = Azimuth(two, m) if m else zero
        z = [block.products(a) for a in f]
        fock = block.kinetic+block.attraction+block.multiplied(coulomb)-sum(a.T@a for a in z)
        virtual, y = lowest(fock, half_inverse(block.overlap) if m else x)
        if m == 0:
            check(np.abs(virtual[:occupied]-levels).max() < 1e-7, 'levels of the occupied orbitals')
            virtual, y = virtual[occupied:], y[:, occupied:]
        check(virtual[0] > levels[-1], 'a virtual level below an occupied one')
        z = [a@y for a in z]
        for i, j, s, t in pair_energies({(i, j): z[i].T@z[j] for i in range(occupied)
                                         for j in range(i, occupied)}, levels, virtual):
            old = total.setdefault((i, j), [0.0, 0.0])
            old[0] += s*(2 if m else 1)
            old[1] += t*(2 if m else 1)
    repulsion = args.charges[0]*args.charges[1]/args.distance
    return {'hartree_fock': energy+repulsion, 'levels': levels.tolist(), 'residual': residual,
            'iterations': iterations, 'functions': len(core),
            'pairs': [[i, j, s, t] for (i, j), (s, t) in total.items()]}


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    kinds = parser.add_subparsers(dest='kind', required=True)
    for kind in 'atom', 'nuclei':
        one = kinds.add_parser(kind)
        if kind == 'atom':
            one.add_argument('--charge', type=int, required=True)
            one.add_argument('--waves', type=int, default=30, help='largest l')
        else:
            one.add_argument('--charges', type=int, nargs=2, required=True)
            one.add_argument('--distance', type=float, required=True)
            one.add_argument('--last', type=int, required=True, help='L, largest l and m')
            one.add_argument('--outer', type=int, default=37, help='elements of the potential outside')
        one.add_argument('--order', type=int, default=10, help='of the polynomials')
        one.add_argument('--elements', type=int, required=True, help='of the orbitals')
        one.add_argument('--first', type=float, required=True, help='end of the first element, r or xi-1')
        one.add_argument('--extent', type=float, required=True, help='end of the orbitals, bohr')
        one.add_argument('--split', type=int, default=1)
        one.add_argument('--far', type=float, help='end of the potential, bohr',
                         default=0 if kind == 'atom' else 1e9)
        one.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    start = time.monotonic()
    result = {'kind': args.kind, 'settings': {k: v for k, v in vars(args).items() if k != 'output'}}
    result |= atom(args) if args.kind == 'atom' else nuclei(args)
    result['seconds'] = round(time.monotonic()-start, 1)
    new = args.output.with_name(args.output.name+'.new')
    new.write_text(json.dumps(result, indent=1)+'\n')
    os.replace(new, args.output)
    pairs = [x for wave in result['waves'] for x in wave] if args.kind == 'atom' else result['pairs']
    print(f'Hartree-Fock {result["hartree_fock"]:.10f}, residual {result["residual"]:.1e}, up to the '
          f'largest l {1000*sum(s+3*t for _, _, s, t in pairs):.6f} mEh, {result["seconds"]} s')


if __name__ == '__main__':
    main()
