#!/usr/bin/env python3
"""Exact M3 A checks for docs/derivations/scf/hartree-fock.md.

SCF-EQ-101 to RHF-EQ-101 and RHF-EQ-001; RHF-EQ-102 and SCF-EQ-102
for real AOs and paired, orthonormal occupied spin orbitals. ERIs obey the
real permutations only. The AO metric is nonsingular and nonidentity in
the variation test; the separate Galerkin example drops one mode.
DII-EQ-101 to DII-EQ-002 for real errors in one orthogonal frame.
"""

from itertools import product
import sys

try:
    import sympy as sp
except ImportError:
    sys.exit(77)


def zero(value):
    if isinstance(value, sp.MatrixBase):
        assert all(sp.expand(x) == 0 for x in value)
    else:
        assert sp.expand(value) == 0


def determinant():
    h00, h01, h11 = sp.symbols("h00 h01 h11", real=True)
    h = sp.Matrix([[h00, h01], [h01, h11]])
    eri = {}
    for a, b, c, d in product(range(2), repeat=4):
        pair = sorted((sorted((a, b)), sorted((c, d))))
        eri[a, b, c, d] = sp.Symbol("g" + "".join(str(i) for ab in pair for i in ab), real=True)
    # Paired spin orbitals share this spatial column; expand both ordered spins.
    x, y = sp.symbols("x y", real=True)
    c = sp.Matrix([x, y])
    one = c.dot(h * c)
    two = sum(eri[a, b, i, j] * c[a] * c[b] * c[i] * c[j]
              for a, b, i, j in eri)
    spin_energy = sum(one for _ in range(2)) + sum(
        two - (two if sigma == tau else 0) for sigma, tau in product(range(2), repeat=2)) / 2
    paired_energy = 2 * one + two
    zero(spin_energy - paired_energy)
    p = 2 * c * c.T
    j = sp.Matrix(2, 2, lambda a, b: sum(p[i, k] * eri[a, b, i, k]
                                         for i, k in product(range(2), repeat=2)))
    k = sp.Matrix(2, 2, lambda a, b: sum(p[i, l] * eri[a, i, b, l]
                                         for i, l in product(range(2), repeat=2)))
    g = j - k / 2
    zero(sp.trace(p * h + p * g / 2) - paired_energy)
    f = h + g
    q = sp.Matrix([[1, 1], [0, 2]])
    s = q.inv().T * q.inv()
    lagrange = sp.Symbol("lagrange", real=True)
    constrained = paired_energy - 2 * lagrange * (c.T * s * c)[0]
    zero(sp.Matrix([sp.diff(constrained, value) for value in c]) - 4 * (f * c - lagrange * s * c))
    # One arbitrary interclass rotation about a normalized occupied direction.
    at = dict(zip(c, q[:, 0]))
    generator = sp.Matrix([[0, -1], [1, 0]])
    pt = (q.inv() * p * q.inv().T).subs(at, simultaneous=True)
    ft = (q.T * f * q).subs(at, simultaneous=True)
    derivative = sum(sp.diff(paired_energy, value).subs(at, simultaneous=True) * change
                     for value, change in zip(c, q[:, 1]))
    zero(derivative - sp.trace((pt * ft - ft * pt) * generator))


def rectangular():
    s = sp.diag(sp.Rational(7, 4), sp.Rational(1, 4))
    x = sp.Matrix([2 / sp.sqrt(7), 0])
    p = 2 * x * x.T
    f = sp.Matrix([[2, 1], [1, 3]])
    zero(x.T * s * x - sp.eye(1))
    zero(p * s * p - 2 * p)
    zero(sp.trace(p * s) - 2)
    ao_error = f * p * s - s * p * f
    assert ao_error != sp.zeros(2)
    zero(x.T * ao_error * x)


def diis():
    t, ell, x, y, u, v = sp.symbols("t ell x y u v", real=True)
    errors = sp.Matrix([[x, u], [y, v]])
    h = errors.T * errors
    c = sp.Matrix([1 - t, t])
    bordered = h * c + sp.ones(2, 1) * ell
    zero(sp.diff((errors * c).dot(errors * c) / 2, t) - (bordered[1] - bordered[0]))
    for errors, unique in ((sp.eye(2), True), (sp.ones(2), False),
                           (sp.Matrix([[1, -3], [0, 0]]), True)):
        h = errors.T * errors
        a = h.row_join(sp.ones(2, 1)).col_join(sp.Matrix([[1, 1, 0]]))
        assert (a.det() != 0) == unique
        if unique:
            z = a.inv() * sp.Matrix([0, 0, 1])
            zero(z[0] + z[1] - 1)
            if h.det() == 0:
                zero(errors * z[:2, :])
                zero(z[0] - sp.Rational(3, 4))


if __name__ == "__main__":
    determinant()
    rectangular()
    diis()
    print("Verified the RHF determinant, variation, Galerkin and affine DIIS identities")
