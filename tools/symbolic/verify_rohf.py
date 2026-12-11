#!/usr/bin/env python3
"""Exact checks of docs/derivations/scf/hartree-fock.md.

Check ROH-EQ-102 -> ROH-EQ-002 and SCF-EQ-101 -> ROH-EQ-101 ->
SCF-EQ-004 for a nested real determinant in a positive nonidentity metric.
Use one orbital per occupation class, and only the real ERI permutations.
"""

from itertools import combinations, product
import sys

try:
    import sympy as sp
except ImportError:
    sys.exit(77)


def verify():
    indices = list(product(range(3), repeat=2))

    def integral(i, j, k, l):
        pairs = sorted((sorted((i, j)), sorted((k, l))))
        return sp.Symbol("g" + "".join(str(a) for pair in pairs for a in pair), real=True)

    def contract(p, exchange=False):
        return sp.Matrix(3, 3, lambda i, j: sum(
            p[k, l]*(integral(i, k, j, l) if exchange else integral(i, j, k, l)) for k, l in indices))

    h = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"h{min(i,j)}{max(i,j)}", real=True))
    # This rational common MO frame is orthonormal in the positive metric S.
    c = sp.Matrix([[1, 1, 0], [0, 1, 1], [0, 0, 2]])
    s = c.inv().T*c.inv()
    pc, po = (c[:, i]*c[:, i].T for i in (0, 1))
    pa, pb = pc+po, pc
    p = pa+pb
    j = contract(p)
    fa, fb = (h+j-contract(density, exchange=True) for density in (pa, pb))
    w, b = pc+po/2, contract(po, exchange=True)
    correction = s*w*b + b*w*s - b
    # Assemble the source coupling term by orbital projector contributions.
    ko = contract(po/2, exchange=True)
    mt = sp.zeros(3)
    for i, weight in enumerate((1, sp.Rational(1, 2))):
        column = c[:, i]
        mt += weight*(s*column*column.T*ko + ko*column*column.T*s)
    assert (correction-2*(mt-ko)).applyfunc(sp.expand) == sp.zeros(3)
    f = (fa+fb)/2+correction
    mo = c.T*f*c
    occ = sp.diag(2, 1, 0)
    assert (c.T*(f*p*s-s*p*f)*c-(mo*occ-occ*mo)).applyfunc(sp.expand) == sp.zeros(3)
    weights = (1, sp.Rational(1, 2), 0)
    for i, j in indices:
        expected = ((c.T*(fa+fb)*c)[i,j]/2 + (weights[i]+weights[j]-1)*(c.T*b*c)[i,j])
        assert sp.expand(mo[i,j]-expected) == 0
    # Without open orbitals the coupling reduces to the closed-shell Fock.
    spin_fock = h+contract(2*pc)-contract(pc, exchange=True)
    paired_fock = h+contract(2*pc)-contract(2*pc, exchange=True)/2
    assert (spin_fock-paired_fock).applyfunc(sp.expand) == sp.zeros(3)

    states = [(0, 0), (0, 1), (1, 0)]  # Spin and common MO index.
    t = sp.Symbol("t", real=True)
    for i, j in combinations(range(3), 2):
        trial = [c[:, k] for k in range(3)]
        # First-order jet of the shared orthogonal rotation at t=0.
        trial[i], trial[j] = trial[i]+t*trial[j], trial[j]-t*trial[i]

        def mo_eri(a, b, d, e):
            return sum(a[i]*b[j]*d[k]*e[l]*integral(i, j, k, l) for i, j in indices for k, l in indices)

        energy = sum((trial[k].T*h*trial[k])[0] for _, k in states)
        for (spin, k), (other, l) in combinations(states, 2):
            a, b = trial[k], trial[l]
            energy += mo_eri(a, a, b, b) - (mo_eri(a, b, b, a) if spin == other else 0)
        derivative = sp.expand(energy).coeff(t, 1)
        spin_block = (c.T*(fb if (i, j) == (0, 1) else fa if (i, j) == (1, 2) else fa+fb)*c)[i,j]
        assert sp.expand(derivative-2*spin_block) == 0
        assert sp.expand(derivative+2*(mo*occ-occ*mo)[i,j]) == 0


if __name__ == "__main__":
    verify()
    print("ROHF coupling and shared rotations verified exactly")
