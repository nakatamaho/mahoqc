#!/usr/bin/env python3
"""Exact checks for docs/derivations/scf/hartree-fock.md.

SCF-EQ-101 to UHF-EQ-003 and UHF-EQ-101 with real ERI permutations,
independent real spin columns and a positive, nonidentity metric. Check
UHF-EQ-102 to UHF-EQ-004 with real orthonormal spin orbitals by explicitly
applying the spin raising operator to small determinants.
"""

from itertools import combinations, product
import sys

try:
    import sympy as sp
except ImportError:
    sys.exit(77)


def determinant():
    def integral(a, b, c, d):
        pairs = sorted((sorted((a, b)), sorted((c, d))))
        return sp.Symbol("g" + "".join(str(i) for pair in pairs for i in pair), real=True)

    h00, h01, h11 = sp.symbols("h00 h01 h11", real=True)
    h = sp.Matrix([[h00, h01], [h01, h11]])
    a = sp.Matrix(sp.symbols("a0 a1", real=True))
    b = sp.Matrix(sp.symbols("b0 b1", real=True))
    indices = list(product(range(2), repeat=2))
    # Only the opposite-spin pair survives: like-spin self pairs cancel.
    energy = a.dot(h*a) + b.dot(h*b) + sum(
        a[i]*a[j]*b[l]*b[m]*integral(i, j, l, m) for i, j in indices for l, m in indices)
    pa, pb = a*a.T, b*b.T
    p = pa + pb
    direct = sp.Matrix(2, 2, lambda i, j: sum(p[l, m]*integral(i, j, l, m) for l, m in indices))
    def exchange(density):
        return sp.Matrix(2, 2, lambda i, j: sum(density[l, m]*integral(i, l, j, m) for l, m in indices))

    ka, kb = exchange(pa), exchange(pb)
    trace_energy = sp.trace(p*h + (p*direct-pa*ka-pb*kb)/2)
    assert sp.expand(energy-trace_energy) == 0
    s = sp.Matrix([[2, 1], [1, 2]])
    la, lb = sp.symbols("l_a l_b", real=True)
    constrained = energy - la*a.dot(s*a) - lb*b.dot(s*b)
    for c, k, lagrange in ((a, ka, la), (b, kb, lb)):
        difference = sp.Matrix([sp.diff(constrained, x) for x in c]) - 2*((h+direct-k)*c-lagrange*s*c)
        assert difference.applyfunc(sp.expand) == sp.zeros(2, 1)


def raise_spin(a, b):
    """Use exterior-product coefficients and explicit fermionic signs."""
    k, na, nb = a.rows, a.cols, b.cols
    raised = {}
    for alpha in combinations(range(k), na):
        for beta in combinations(range(k), nb):
            amplitude = a.extract(alpha, range(na)).det() * b.extract(beta, range(nb)).det()
            for j, hole in enumerate(beta):
                if hole not in alpha:
                    insert = sum(i < hole for i in alpha)
                    state = (tuple(sorted((*alpha, hole))), beta[:j]+beta[j+1:])
                    raised[state] = raised.get(state, 0) + (-1)**(na+j+insert)*amplitude
    return sum(value**2 for value in raised.values())


def spin():
    i = sp.eye(3)
    a = i[:, :2]
    for b in (i[:, :1], i[:, 2:], (3*i[:, 0]+4*i[:, 2])/5, sp.zeros(3, 0)):
        overlap = a.T*b
        ms = sp.Rational(a.cols-b.cols, 2)
        assert ms*(ms+1)+raise_spin(a, b) == ms*(ms+1)+b.cols-sum(x*x for x in overlap)


if __name__ == "__main__":
    determinant()
    spin()
    print("Verified UHF spin-pair energy, independent variations and spin raising")
