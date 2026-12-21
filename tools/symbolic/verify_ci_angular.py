#!/usr/bin/env python3
"""M7 E: exact finite checks of docs/derivations/ci/ci.md, not general proofs.

CI-TR-007: SYM-EQ-006/009 and GBS-EQ-015 -> CI-EQ-112/113.
CI-TR-008: SYM-EQ-008 and CI-EQ-113 -> CI-EQ-114.
CI-TR-009: DET-EQ-101 and CI-EQ-114 -> CI-EQ-115/116.
CI-TR-010: CI-EQ-115/116 -> CI-EQ-117/118/119.
CI-AS-001/002: real orthonormal spatial orbitals common to both spins,
whole levels in each class, frame-sign blocking. One-centre normalized
Cartesian primitives with the same positive exponent, rotations about the
centre, M2 real harmonics. In the expectation identity the basis starts
with a normalized eigenvector and an orthogonal unit vector, O symmetric.
"""
from itertools import product

from verify_ci import act, require, sector, sympy as s
import verify_gaussian_basis as g


def shells():
    xyz = (g.X, g.Y, g.Z)
    t = s.Symbol('theta', real=True)
    for l in range(4):
        powers = g.triples(l)
        n = len(powers)
        factors = list(map(g.component_normalization, powers))
        overlap = s.Matrix(n, n, lambda i, j: factors[i] * factors[j]
                           * g.primitive_normalization(l, g.XI)**2
                           * s.prod(g.moment(a+b, 2*g.XI) for a, b in zip(powers[i], powers[j])))
        harmonics = [s.Poly(g.real_solid_harmonic(l, m), *xyz) for m in range(l, -l-1, -1)]
        u = s.Matrix(n, 2*l+1, lambda i, j: harmonics[j].coeff_monomial(powers[i]) / factors[i])
        cart, sph = s.zeros(n), s.zeros(2*l+1)
        for k in range(3):
            i, j = (k+1) % 3, (k+2) % 3
            coords = list(xyz)
            coords[i] = s.cos(t)*xyz[i] + s.sin(t)*xyz[j]
            coords[j] = s.cos(t)*xyz[j] - s.sin(t)*xyz[i]
            a = s.zeros(n)
            for col, p in enumerate(powers):
                poly = s.prod(x**m for x, m in zip(coords, p))
                exact = s.Poly(s.diff(poly, t).subs(t, 0), *xyz)
                for src, dst, sign in [(i, j, 1), (j, i, -1)]:
                    if p[src]:
                        b = list(p)
                        b[src] -= 1
                        b[dst] += 1
                        row = powers.index(tuple(b))
                        a[row, col] = sign*p[src]*factors[col]/factors[row]
                for row, b in enumerate(powers):
                    require(a[row, col] == exact.coeff_monomial(b)*factors[col]/factors[row],
                            'shell derivative')
            require(a.T*overlap + overlap*a == s.zeros(n), 'metric skew')
            h = u.T*overlap*a*u
            require(u*h == a*u and h == -h.T, 'spherical restriction')
            cart -= a*a
            sph -= h*h
        require(sph == l*(l+1)*s.eye(2*l+1), 'atomic square')
        require(cart.eigenvals() == {j*(j+1): 2*j+1 for j in range(l, -1, -2)}, 'traces')
    j = s.Matrix([[0, -1], [1, 0]])
    for a in range(5):
        c, d = s.cos(a*t), s.sin(a*t)
        z = s.Matrix([[c, -d], [d, c]]).diff(t).subs(t, 0)
        require(z*z == -a*a*s.eye(2), 'axial square')
    for sign in [-1, 1]:
        w = s.Matrix([[3, -4*sign], [4, 3*sign]])/5
        require(w.T*w == s.eye(2) and w.T*j*w == w.det()*j, 'orientation')
    print('CI-TR-007/008: s through f, three axes, frequencies 0..4, both orientations')


def operators(n, basis):
    index = {d: j for j, d in enumerate(basis)}

    def matrix(*ops):
        entries = {}
        for col, d in enumerate(basis):
            result = act(d, ops)
            if result:
                entries[index[result[0]], col] = result[1]
        return s.SparseMatrix(len(basis), len(basis), entries)

    def pair(p, q):
        return matrix((True, p), (False, q))

    e = {(p, q): pair(p, q) + pair(n+p, n+q) for p, q in product(range(n), repeat=2)}
    return matrix, pair, e


def commutators():
    n = 4
    matrix, pair, e = operators(n, range(1 << (2*n)))
    zero = s.SparseMatrix.zeros(1 << (2*n))
    plus = sum((pair(i, i+n) for i in range(n)), zero)
    sz2 = sum((pair(i, i)-pair(n+i, n+i) for i in range(n)), zero)
    a = e[1, 0]-e[0, 1] + 2*(e[3, 2]-e[2, 3])
    for (p, q), x in e.items():
        for (r, t), y in e.items():
            expected = (e[p, t] if q == r else zero) - (e[r, q] if p == t else zero)
            require(x*y-y*x == expected, 'excitation bracket')
        for spin in (plus, plus.T, sz2):
            require(x*spin == spin*x, 'spin bracket')
    for (p, q), x in e.items():
        # B' ranges over matrix units. Contract B B' - B' B before lifting.
        coefficients = {(1, 0): 1, (0, 1): -1, (3, 2): 2, (2, 3): -2}
        bracket = zero
        for (r, t), value in coefficients.items():
            if t == p:
                bracket += value*e[r, q]
            if r == q:
                bracket -= value*e[p, t]
        require(a*x-x*a == bracket, 'lifted bracket')
    for i in (0, 2):
        count = e[i, i]+e[i+1, i+1]
        require(a*count == count*a, 'class bracket')
    for p in range(2*n):
        creator = matrix((True, p))
        require(a*creator-creator*a == (1 if p % 4 < 2 else 2)*(-1)**p*matrix((True, p ^ 1)),
                'creation bracket')
    for signs in product((-1, 1), repeat=3):
        d = s.diag(*signs)
        for i, j in [(0, 1), (1, 2), (2, 0)]:
            z = s.zeros(3)
            z[i, j], z[j, i] = -1, 1
            require(d*z*d == signs[i]*signs[j]*z, 'image character')
    print('CI-TR-009: four orbitals, full 256-state Fock space; eight frame signs')


def spectra():
    for n, na, expected in [(2, 1, {0: 2, 4: 2}), (3, 1, {0: 1, 2: 3, 6: 5}),
                            (3, 2, {0: 1, 2: 3, 6: 5})]:
        basis = sector(n, na, 1)
        _, _, e = operators(n, basis)
        square = s.zeros(len(basis))
        for i in range(n):
            for j in range(i):
                a = e[i, j]-e[j, i]
                square -= a*a
        require(square.eigenvals() == expected, 'many-electron spectrum')
    c, d, v, u = s.symbols('c d v u', real=True)
    x = s.Matrix([c, d])
    error = (x.T*s.diag(v, u)*x)[0]-v-d**2*(u-v)
    require(s.rem(error, c**2+d**2-1, c) == 0, 'second-order expectation')
    for l in range(9):
        trace = sum((-1)**abs(m) for m in range(-l, l+1))
        for row in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]:
            count = s.Rational(2*l+1+sum(row)*trace, 4)
            require(count.is_integer and 4*count == 2*l+1+(-1)**l*(3 if min(row) == 1 else -1),
                    'D2 multiplicity')
    print('CI-TR-010: pi^2, p^2, p^3, expectation polynomial and D2 degrees 0..8')


if __name__ == '__main__':
    shells()
    commutators()
    spectra()
