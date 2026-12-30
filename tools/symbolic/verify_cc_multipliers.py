#!/usr/bin/env python3
"""Verification of docs/derivations/cc/ccsd-multipliers.md, CCG-TR-001 to 007.

Multipliers and densities of CCSD. The equations are written here from
docs/formulation/cc/ccsd-multipliers.md, one term of the text for one line of
code. Integers and fractions, nothing is rounded, every difference must vanish.
Finite evidence for the sizes and random numbers run, not a proof for every
size; the derivation is the general argument. A line marked control is a
comparison that must NOT hold.

Transformations (source -> target; assumptions):
CCG-TR-001  CCG-EQ-101 to 103 -> CCG-EQ-007, 008; CC-AS-001. The Lagrangian of
            CCG-EQ-005 from the energy and the residual of M9.
CCG-TR-002  CCG-EQ-104 to 106 -> CCG-EQ-009 to 011, the transpose CCG-EQ-006;
            CC-AS-001.
CCG-TR-003  CCG-EQ-107 -> CCG-EQ-012 to 014, on determinants; CC-AS-001.
CCG-TR-004  CCG-EQ-108 to 110 -> CCG-EQ-015 to 026; CC-AS-001, spin blocks.
CCG-TR-005  CCG-EQ-111, 112 -> CCG-EQ-027 to 032; CC-AS-003.
CCG-TR-006  CCG-EQ-113, 114 -> CCG-EQ-022, 034 to 037; real integrals.
CCG-TR-007  CCG-EQ-118, 119, first order only; CCG-AS-001 to 003. The
            Hamiltonian is determined so that chosen amplitudes solve it.

Real numbers throughout. The residual, the energy and the helpers for tensors
and determinants are those of verify_cc.py. The independent numerical verifier
of M11 is another program; neither reads the other.

Usage: verify_cc_multipliers.py [--only N ...]
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import argparse
import itertools
import sys
from fractions import Fraction

from verify_cc import (
    FAILURES, HALF, QUARTER, Blocks, Numbers, P, antisymmetrized, both_spins, check, chem_cut, closed_dressed,
    closed_intermediates, closed_model, cut, dressed, dressing, ein, exponential, fock, inner, intermediates, lin,
    nonzero, one_terms, operator, perm, reference_energy, scalar, shifted, spin_dressed, spin_intermediates,
    spin_orbital, string, swap, t_terms, times, transform, vacuum, with_exchange,
)


class Dual:
    """A number with its first derivative: a + b e, e^2 = 0. Exact."""

    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    def __add__(self, other):
        if isinstance(other, Dual):
            return Dual(self.a + other.a, self.b + other.b)
        return Dual(self.a + other, self.b)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Dual):
            return Dual(self.a * other.a, self.a * other.b + self.b * other.a)
        return Dual(self.a * other, self.b * other)

    __rmul__ = __mul__

    def __eq__(self, other):
        if isinstance(other, Dual):
            return self.a == other.a and self.b == other.b
        return self.b == 0 and self.a == other

    __hash__ = None

    def __bool__(self):
        return bool(self.a) or bool(self.b)


def value(x):
    return x.a if isinstance(x, Dual) else x


def slope(x):
    return x.b if isinstance(x, Dual) else 0


def values(t):
    return nonzero({k: value(x) for k, x in t.items()})


def slopes(t):
    return nonzero({k: slope(x) for k, x in t.items()})


def along(t, change):
    """t + e change"""
    return {k: Dual(t.get(k, 0), change.get(k, 0)) for k in {*t, *change}}


def solution(rows, right):
    """One exact solution of a consistent linear system, free unknowns zero."""
    size = len(rows[0])
    rows = [[*map(Fraction, row), Fraction(b)] for row, b in zip(rows, right)]
    pivots, top = [], 0
    for column in range(size):
        pivot = next((r for r in range(top, len(rows)) if rows[r][column]), None)
        if pivot is None:
            continue
        rows[top], rows[pivot] = rows[pivot], rows[top]
        factor = 1 / rows[top][column]
        rows[top] = [x * factor if x else x for x in rows[top]]
        for r in range(len(rows)):
            if r != top and rows[r][column]:
                factor = rows[r][column]
                rows[r] = [x - factor * y if y else x for x, y in zip(rows[r], rows[top])]
        pivots.append(column)
        top += 1
    if any(row[size] for row in rows[top:]):
        raise ArithmeticError("the linear system has no solution")
    out = [Fraction(0)] * size
    for r, column in enumerate(pivots):
        out[column] = rows[r][size]
    return out


def transposed(t):
    return perm(t, 1, 0)


def pairing(x, y):
    """CCG-EQ-001 for (singles, doubles) of spin orbitals"""
    return scalar(ein("IA,IA->", x[0], y[0])) + times(QUARTER, scalar(ein("IJAB,IJAB->", x[1], y[1])))


def wedge(a, b):
    """(U ^ V)_PQRS = U_PR V_QS - U_PS V_QR"""
    return lin(1, ein("PR,QS->PQRS", a, b), -1, ein("PS,QR->PQRS", a, b))


# Spin orbitals ---------------------------------------------------------------


def order_one(t2, l1, l2):
    """CCG-EQ-007"""
    return lin(
        1, transposed(l1),
        1, ein("IA,IKAC->KC", l1, t2),
        HALF, ein("IJBA,IJCA->BC", l2, t2),
        -HALF, ein("JIAB,KIAB->KJ", l2, t2),
    )


def images(t):
    """The other orders of a block with a hole and a particle in both pairs,
    or in one: signed exchanges inside the pairs, each element once."""
    out = {}
    for (p, q, r, s), x in t.items():
        for key, y in (((p, q, r, s), x), ((q, p, r, s), -x), ((p, q, s, r), -x), ((q, p, s, r), x)):
            out[key] = y
    return out


def order_two(t2, l1, l2, d, o, v, ring=1):
    """CCG-EQ-008"""
    klij = lin(HALF, ein("IJAB,KLAB->KLIJ", l2, t2))
    kbcj = ein("IJAB,IKAC->KBCJ", l2, t2)
    klcd = lin(
        1, t2,
        HALF, ein("KLIJ,IJCD->KLCD", klij, t2),
        ring, P(ein("KBCJ,JLBD->KLCD", kbcj, t2), 0, 1),
        1, P(ein("KJ,JLCD->KLCD", cut(d, o, o), t2), 0, 1),
        -1, P(ein("BC,KLBD->KLCD", cut(d, v, v), t2), 2, 3),
    )
    return lin(
        1, perm(l2, 2, 3, 0, 1),
        HALF, ein("IJAB,IJCD->ABCD", l2, t2),
        1, klij,
        1, images(kbcj),
        1, images(ein("IA,IKCD->AKCD", l1, t2)),
        -1, images(ein("IA,KLAC->KLIC", l1, t2)),
        1, klcd,
    )


def ring_bar(g, gd, t2, o, v, factor=1):
    """CCG-EQ-011"""
    return lin(1, cut(gd, o, v, v, o), factor, ein("JLBD,KLCD->JCBK", cut(g, o, o, v, v), t2))


def multiplier_residual(h, g, t1, t2, l1, l2, o, v, active, ring=1):
    """CCG-EQ-009 and 010. o: all occupied orbitals, active: those with amplitudes"""
    _, gd, fd = dressed(h, g, t1, [*o, *v], o)
    d = order_one(t2, l1, l2)
    c = order_two(t2, l1, l2, d, o, v)
    first = lin(
        1, cut(fd, o, v),
        1, cut(ein("PA,PI->IA", fd, d), o, v),
        -1, cut(ein("IQ,AQ->IA", fd, d), o, v),
        1, cut(ein("PQ,PIQA->IA", d, gd), o, v),
        HALF, cut(ein("PQAR,PQIR->IA", gd, c), o, v),
        -HALF, cut(ein("IQRS,AQRS->IA", gd, c), o, v),
    )
    f_bc, f_kj, w_klij, _ = intermediates(g, gd, fd, t2, o, v)
    oovv = cut(g, o, o, v, v)
    second = lin(
        1, oovv,
        1, P(P(ein("IA,JB->IJAB", l1, cut(fd, o, v)), 0, 1), 2, 3),
        1, P(ein("IC,CJAB->IJAB", l1, cut(gd, v, o, v, v)), 0, 1),
        -1, P(ein("KA,IJKB->IJAB", l1, cut(gd, o, o, o, v)), 2, 3),
        1, P(ein("IJAC,CB->IJAB", l2, f_bc), 2, 3),
        -1, P(ein("IKAB,JK->IJAB", l2, f_kj), 0, 1),
        HALF, ein("IJCD,CDAB->IJAB", l2, cut(gd, v, v, v, v)),
        HALF, ein("KLAB,IJKL->IJAB", l2, w_klij),
        1, P(P(ein("IKAC,JCBK->IJAB", l2, ring_bar(g, gd, t2, o, v, ring)), 0, 1), 2, 3),
        HALF, ein("KLIJ,KLAB->IJAB", cut(c, o, o, o, o), oovv),
        -1, P(ein("AC,IJCB->IJAB", cut(d, v, v), oovv), 2, 3),
        1, P(ein("KI,KJAB->IJAB", cut(d, o, o), oovv), 0, 1),
    )
    return cut(first, active, v), cut(second, active, active, v, v)


def raw_densities(t1, t2, l1, l2, o, v):
    """CCG-EQ-012: D and Gamma_c before the symmetrization"""
    d = order_one(t2, l1, l2)
    c = order_two(t2, l1, l2, d, o, v)
    x, y = (transposed(m) for m in dressing(t1, [*o, *v]))
    # dressing() gives X[P,M] with the dressed index first and Y[M,Q]; here X[P,P'], Y[R,R'] have it last
    y = transposed(y)
    moved = ein("PM,MN,QN->PQ", x, d, y)
    whole = ein("PM,MNKL->PNKL", x, c)
    whole = ein("QN,PNKL->PQKL", x, whole)
    whole = ein("PQKL,RK->PQRL", whole, y)
    whole = ein("PQRL,SL->PQRS", whole, y)
    singles = dict(t1)
    return lin(1, singles, 1, moved), lin(
        1, whole, 1, wedge(singles, singles), 1, wedge(moved, singles), 1, wedge(singles, moved)
    )


def symmetrized(one, two):
    """CCG-EQ-013"""
    return lin(HALF, one, HALF, transposed(one)), lin(HALF, two, HALF, perm(two, 2, 3, 0, 1))


def densities(t1, t2, l1, l2, o, v):
    return symmetrized(*raw_densities(t1, t2, l1, l2, o, v))


def theta_from(gamma, g):
    """CCG-EQ-004, first form: keys R, P"""
    return ein("RQST,PQST->RP", g, gamma)


def real_model(occupied, virtual, frozen, seed, size=2):
    """h, <||> of real orbitals, amplitudes and multipliers, no relation between them"""
    n = occupied + virtual
    o, v = range(occupied), range(occupied, n)
    active = o[frozen:]
    numbers = Numbers(seed, False, size)
    h, g = numbers.hermitian(n), antisymmetrized(numbers.chemist(n))
    sets = [(numbers.singles(active, v), numbers.antisymmetric(active, v)) for _ in range(3)]
    return h, g, o, v, active, sets


MODELS = ((3, 3, 0, 101), (4, 3, 1, 102), (2, 4, 0, 103))


def lagrangian(h, g, t, l, o, v):
    energy, *omega = spin_orbital(h, g, *t, o, v)
    return energy + pairing(l, omega)


def tr_001():
    for occupied, virtual, frozen, seed in MODELS:
        h, g, o, v, active, (t, l, _) = real_model(occupied, virtual, frozen, seed)
        name = f"{occupied} occupied, {frozen} frozen, {virtual} virtual"
        hd, gd, fd = dressed(h, g, t[0], [*o, *v], o)
        d = order_one(t[1], *l)
        left = lagrangian(h, g, t, l, o, v)

        def right(ring):
            c = order_two(t[1], *l, d, o, v, ring)
            total = reference_energy(hd, gd, o) + scalar(ein("PQ,PQ->", fd, d))
            return total + QUARTER * scalar(ein("PQRS,PQRS->", gd, c)), c

        total, c = right(1)
        check(f"CCG-EQ-101 with CCG-EQ-007, 008: E + <lambda, Omega>, {name}", total == left)
        check(f"c is antisymmetric in both pairs, {name}", all(c == lin(-1, swap(c, *p)) for p in ((0, 1), (2, 3))))
        check(f"one half in the ring term of c_KLCD, {name}", right(HALF)[0] != left, "control")


def tr_002():
    for occupied, virtual, frozen, seed in MODELS:
        h, g, o, v, active, (t, l, r) = real_model(occupied, virtual, frozen, seed)
        name = f"{occupied} occupied, {frozen} frozen, {virtual} virtual"
        moved = [along(x, y) for x, y in zip(t, r)]
        exact = slope(lagrangian(h, g, moved, l, o, v))
        eta = multiplier_residual(h, g, *t, *l, o, v, active)
        check(f"CCG-EQ-009, 010: <eta, r> = d/ds [E + <lambda, Omega>](t + s r), {name}", pairing(eta, r) == exact)
        only = [(r[0], {}), ({}, r[1])]
        for kind, part in zip(("singles", "doubles"), only):
            moved = [along(x, y) for x, y in zip(t, part)]
            ok = pairing(eta, part) == slope(lagrangian(h, g, moved, l, o, v))
            check(f"the same along {kind} alone, {name}", ok)
        # Transposition: the part of eta that contains lambda against the derivative of the residual
        free = multiplier_residual(h, g, *t, {}, {}, o, v, active)
        change = [slopes(x) for x in spin_orbital(h, g, *[along(x, y) for x, y in zip(t, r)], o, v)[1:]]
        ok = pairing(l, change) == pairing(eta, r) - pairing(free, r)
        check(f"CCG-EQ-006: <lambda, J r> = <J^T lambda, r>, {name}", ok)
        wrong = multiplier_residual(h, g, *t, *l, o, v, active, HALF)
        check(f"one half in the second term of W-bar, {name}", pairing(wrong, r) != exact, "control")


def tr_003():
    for occupied, virtual, frozen, seed in ((3, 3, 0, 301), (4, 3, 1, 302)):
        _, _, o, v, active, (t, l, _) = real_model(occupied, virtual, frozen, seed)
        n, name = occupied + virtual, f"{occupied} occupied, {frozen} frozen, {virtual} virtual"

        def adjoint(terms):
            return [(x, [(p, not dagger) for p, dagger in reversed(ops)]) for x, ops in terms]

        cluster = t_terms(t[0]) + t_terms(t[1])
        raised = operator(t_terms(l[0]) + t_terms(l[1]))  # the transpose of Lambda
        ref = vacuum(o)
        ket = exponential(operator(cluster), 1, ref)
        bra = exponential(operator(adjoint(cluster)), -1, lin(1, ref, 1, raised(ref)))
        check(f"<L|R> = 1, {name}", inner(bra, ket) == 1)
        occupations = {(i, i): 1 for i in o}
        one, two = raw_densities(*t, *l, o, v)
        gamma = lin(1, occupations, 1, one)
        whole = lin(1, wedge(occupations, occupations), 1, wedge(one, occupations), 1, wedge(occupations, one), 1, two)
        ok, count = True, 0
        for p, q in itertools.product(range(n), repeat=2):
            ok &= inner(bra, string(ket, [(p, True), (q, False)])) == gamma.get((p, q), 0)
        check(f"CCG-EQ-107, 012: every element of order one on determinants, {name}", ok)
        ok = True
        for (p, q), (r, s) in itertools.product(itertools.combinations(range(n), 2), repeat=2):
            exact = inner(bra, string(ket, [(p, True), (q, True), (s, False), (r, False)]))
            ok &= exact == whole.get((p, q, r, s), 0)
            count += bool(exact)
        check(f"CCG-EQ-012: every element of order two, {count} not zero, {name}", ok)
        check(f"order two is antisymmetric, {name}", two == lin(-1, swap(two, 0, 1)) == lin(-1, swap(two, 2, 3)))
        # CCG-EQ-014
        (t1, _), (l1, _) = t, l
        d = order_one(t[1], *l)
        written = lin(
            1, cut(d, o, o), -1, ein("IA,JA->IJ", t1, l1),
            1, cut(d, v, v), 1, ein("IA,IB->AB", l1, t1),
            1, transposed(l1),
            1, t1, 1, cut(d, o, v), 1, ein("IJ,JA->IA", cut(d, o, o), t1), -1, ein("IB,BA->IA", t1, cut(d, v, v)),
            -1, ein("IB,JB,JA->IA", t1, l1, t1),
        )
        check(f"CCG-EQ-014, {name}", written == one)
        empty = all(not cut(one, *([o[:frozen], range(n)][x] for x in y)) for y in ((0, 1), (1, 0)))
        check(f"no element with a frozen index, {name}", empty and all(k not in o[:frozen] for key in two for k in key))


# Spin blocks -----------------------------------------------------------------


class Multipliers:
    """The multipliers of a model of the class Blocks, with the same symmetries"""

    def __init__(self, m, numbers):
        occ, virt = sorted(m.occ[0] + m.occ[1]), sorted([*m.virt[0], *m.virt[1]])
        self.one = {k: x for k, x in numbers.singles(occ, virt).items() if m.allowed(k)}
        self.two = numbers.antisymmetric(occ, virt, m.allowed)


def block_order(m, l):
    """CCG-EQ-015 to 018: d[s], R[s, t], S[s] and c[s, t] with places p q r s"""
    t = m.t2_block
    one = [cut(l.one, m.occ[s], m.virt[s]) for s in (0, 1)]
    w = [[HALF, 1], [1, HALF]]

    def lam(s, r):
        return cut(l.two, m.occ[s], m.occ[r], m.virt[s], m.virt[r])

    d = []
    for s in (0, 1):
        terms = [1, transposed(one[s])]
        for r in (0, 1):
            terms += [1, ein("ia,ikac->kc", one[r], t(r, s))]
            terms += [w[s][r], ein("ijba,ijca->bc", lam(s, r), t(s, r))]
            terms += [-w[s][r], ein("jiab,kiab->kj", lam(s, r), t(s, r))]
        d.append(lin(*terms))
    big_r = {
        (s, r): lin(1, ein("ijab,ikac->kcbj", lam(0, r), t(0, s)), 1, ein("ijab,ikac->kcbj", lam(1, r), t(1, s)))
        for s in (0, 1) for r in (0, 1)
    }
    big_s = [ein("jiab,kiac->kjbc", lam(s, 1 - s), t(s, 1 - s)) for s in (0, 1)]
    c = {}
    for s, r in itertools.product((0, 1), repeat=2):
        half = {}  # blocks whose images under (pq|rs) -> (qp|sr) belong to c[r, s]
        half["akcd"] = ein("ia,ikcd->akcd", one[s], t(s, r))
        half["klic"] = lin(-1, ein("ia,klac->klic", one[s], t(s, r)))
        half["kbcj"] = perm(big_r[s, r], 0, 2, 1, 3)
        if s == r:
            half["kbjc"] = lin(-1, perm(big_r[s, s], 0, 2, 3, 1))
        else:
            half["kbjc"] = lin(-1, perm(big_s[s], 0, 2, 1, 3))
        klij = lin(w[s][r], ein("ijab,klab->klij", lam(s, r), t(s, r)))
        whole = [
            1, perm(lam(s, r), 2, 3, 0, 1),
            w[s][r], ein("ijab,ijcd->abcd", lam(s, r), t(s, r)),
            1, klij,
        ]
        if s == r:
            rings = lin(*(x for q in (0, 1) for x in (1, ein("kcbj,jlbd->klcd", big_r[s, q], t(q, s)))))
            klcd = lin(
                1, t(s, s),
                HALF, ein("klij,ijcd->klcd", klij, t(s, s)),
                1, P(rings, 0, 1),
                1, P(ein("kj,jlcd->klcd", cut(d[s], m.occ[s], m.occ[s]), t(s, s)), 0, 1),
                -1, P(ein("bc,klbd->klcd", cut(d[s], m.virt[s], m.virt[s]), t(s, s)), 2, 3),
            )
        elif s == 0:
            klcd = lin(
                1, t(0, 1),
                1, ein("klij,ijcd->klcd", klij, t(0, 1)),
                1, ein("kcbj,jlbd->klcd", big_r[0, 0], t(0, 1)),
                1, ein("kcbj,jlbd->klcd", big_r[0, 1], t(1, 1)),
                1, ein("ljbc,kjbd->klcd", big_s[1], t(0, 1)),
                1, ein("kj,jlcd->klcd", cut(d[0], m.occ[0], m.occ[0]), t(0, 1)),
                1, ein("lj,kjcd->klcd", cut(d[1], m.occ[1], m.occ[1]), t(0, 1)),
                -1, ein("bc,klbd->klcd", cut(d[0], m.virt[0], m.virt[0]), t(0, 1)),
                -1, ein("bd,klcb->klcd", cut(d[1], m.virt[1], m.virt[1]), t(0, 1)),
            )
        else:
            klcd = {}
        c[s, r] = [whole + [1, klcd], half]
    out = {}
    for s, r in itertools.product((0, 1), repeat=2):
        other = [x for y in c[r, s][1].values() for x in (1, perm(y, 1, 0, 3, 2))]
        mine = [x for y in c[s, r][1].values() for x in (1, y)]
        out[s, r] = lin(*c[s, r][0], *mine, *other)
    out[1, 0] = lin(1, out[1, 0], 1, perm(cut(out[0, 1], *m.occ, *m.virt), 1, 0, 3, 2))
    return d, big_r, big_s, out


def block_rings(m, dressed_block, bare):
    """CCG-EQ-019: M, N with the places j b c k; L with i k c b"""
    t, out = m.t2_block, {"M": [], "N": [], "L": []}
    for s in (0, 1):
        z = 1 - s
        same, mixed = bare("ovov", s, s), bare("ovov", s, z)
        bracket = lin(1, same, -1, swap(same, 1, 3))
        out["M"].append(lin(
            1, dressed_block("ovvo", s, s),
            -1, perm(dressed_block("oovv", s, s), 0, 3, 2, 1),
            1, ein("jbld,klcd->jbck", bracket, t(s, s)),
            1, ein("jbld,klcd->jbck", mixed, t(s, z)),
        ))
        out["N"].append(lin(
            1, dressed_block("ovvo", s, z),
            1, ein("jbld,klcd->jbck", bracket, t(z, s)),
            1, ein("jbld,klcd->jbck", mixed, t(z, z)),
        ))
        out["L"].append(lin(
            -1, dressed_block("oovv", s, z),
            1, ein("idlb,kldc->ikcb", mixed, t(s, z)),
        ))
    return out


def ladder(w, left_s, left_t, lam, m, s, r):
    """The first form of CCG-EQ-022: sum (cp|dq)~ lambda_ij^cd, places i j p q"""
    return ein("cpdq,ijcd->ijpq", cut(w, m.virt[s], left_s, m.virt[r], left_t), lam)


def block_multiplier_residual(m, l):
    """CCG-EQ-020, 021, 024 and, for comparison, CCG-EQ-108"""
    _, w, fd = spin_dressed(m)
    x = spin_intermediates(m, w, fd)
    d, big_r, big_s, c = block_order(m, l)
    sets = {"o": m.occ, "v": m.virt}
    dr, u, t = chem_cut(w, sets), chem_cut(m.chem, sets), m.t2_block
    rings = block_rings(m, dr, u)
    one = [cut(l.one, m.occ[s], m.virt[s]) for s in (0, 1)]
    weight = [[HALF, 1], [1, HALF]]

    def lam(s, r):
        return cut(l.two, m.occ[s], m.occ[r], m.virt[s], m.virt[r])

    def f(s, a, b):
        return cut(fd, sets[a][s], sets[b][s])

    def exchanged(y):
        return lin(1, y, -1, swap(y, 1, 3))  # [pq|rs]

    def product(s, r):
        """CCG-EQ-025, places i a j b"""
        return lin(
            1, ein("ic,cajb->iajb", one[s], dr("vvov", s, r)),
            -1, ein("ka,ikjb->iajb", one[s], dr("ooov", s, r)),
        )

    out, first = {}, {}
    for s in (0, 1):
        z = 1 - s
        # Singles, all blocks of c: CCG-EQ-108
        every = m.all
        ok = m.occ[s], m.virt[s]
        fock_terms = [
            1, f(s, "o", "v"),
            *(y for q in (0, 1) for y in (1, cut(ein("pq,pqia->ia", d[q], cut(w, every[q], every[q], *ok)), *ok))),
            -1, ein("pq,paiq->ia", d[s], cut(w, every[s], m.virt[s], m.occ[s], every[s])),
        ]
        terms = [
            *fock_terms,
            1, cut(ein("pa,pi->ia", cut(fd, every[s], every[s]), d[s]), *ok),
            -1, cut(ein("iq,aq->ia", cut(fd, every[s], every[s]), d[s]), *ok),
        ]
        for r in (0, 1):
            terms += [
                1, cut(ein("paqr,pqir->ia", cut(w, every[s], m.virt[s], every[r], every[r]), c[s, r]), *ok),
                -1, cut(ein("irqs,aqrs->ia", cut(w, m.occ[s], every[s], every[r], every[r]), c[s, r]), *ok),
            ]
        first[s] = lin(*terms)
        # Singles with ladders and blocks: CCG-EQ-023, 024
        terms = [
            *fock_terms,
            1, ein("ib,ba->ia", one[s], x["Fv"][s]),
            -1, ein("ja,ij->ia", one[s], x["Fo"][s]),
            1, ein("ki,ka->ia", cut(d[s], m.occ[s], m.occ[s]), f(s, "o", "v")),
            -1, ein("ac,ic->ia", cut(d[s], m.virt[s], m.virt[s]), f(s, "o", "v")),
            -1, ein("kabc,kcbi->ia", dr("ovvv", s, s), big_r[s, s]),
            -1, ein("kabc,kibc->ia", dr("ovvv", s, z), big_s[s]),
            1, ein("ickj,kcaj->ia", dr("ovoo", s, s), big_r[s, s]),
            1, ein("ickj,kjac->ia", dr("ovoo", s, z), big_s[z]),
        ]
        for r in (0, 1):
            bar = ein("cadj,ijcd->ia", dr("vvvo", s, r), lam(s, r))  # sum_j of CCG-EQ-022 at p, q = a, j
            q_ib = ein("icbd,klcd->klib", dr("ovvv", s, r), t(s, r))
            terms += [
                1, bar,
                1, ein("klij,kalj->ia", cut(c[s, r], m.occ[s], m.occ[r], m.occ[s], m.occ[r]), dr("ovoo", s, r)),
                -1, ein("klab,ikbl->ia", lam(s, r), dr("oovo", s, r)),
                -weight[s][r], ein("klab,klib->ia", lam(s, r), q_ib),
                1, ein("bakc,kcbi->ia", dr("vvov", s, r), big_r[r, s]),
                -1, ein("ijkc,kcaj->ia", dr("ooov", s, r), big_r[r, s]),
            ]
        out[s,] = lin(*terms)
        # Equal spins: CCG-EQ-020
        lss, bracket = lam(s, s), exchanged(u("ovov", s, s))
        ring_sum = lin(1, ein("ikac,jbck->ijab", lss, rings["M"][s]), 1, ein("ikac,jbck->ijab", lam(s, z), rings["N"][s]))
        out[s, s] = lin(
            1, perm(bracket, 0, 2, 1, 3),
            1, P(P(ein("ia,jb->ijab", one[s], f(s, "o", "v")), 0, 1), 2, 3),
            1, P(P(perm(product(s, s), 0, 2, 1, 3), 0, 1), 2, 3),
            1, P(ein("ijac,cb->ijab", lss, x["Fv"][s]), 2, 3),
            -1, P(ein("ikab,jk->ijab", lss, x["Fo"][s]), 0, 1),
            1, ladder(w, m.virt[s], m.virt[s], lss, m, s, s),
            HALF, ein("klab,ijkl->ijab", lss, x["W"][s]),
            1, P(P(ring_sum, 0, 1), 2, 3),
            1, ein("klij,kalb->ijab", cut(c[s, s], *[m.occ[s]] * 4), u("ovov", s, s)),
            -1, P(ein("ac,icjb->ijab", cut(d[s], m.virt[s], m.virt[s]), bracket), 2, 3),
            1, P(ein("ki,kajb->ijab", cut(d[s], m.occ[s], m.occ[s]), bracket), 0, 1),
        )
        written = lin(  # the two products as they stand in CCG-EQ-020
            1, P(ein("ic,cajb->ijab", one[s], lin(1, dr("vvov", s, s), -1, perm(dr("vvov", s, s), 0, 3, 2, 1))), 0, 1),
            -1, P(ein("ka,ikjb->ijab", one[s], lin(1, dr("ooov", s, s), -1, perm(dr("ovoo", s, s), 0, 3, 2, 1))), 2, 3),
        )
        first[s, s] = written == P(P(perm(product(s, s), 0, 2, 1, 3), 0, 1), 2, 3)
    ab, mixed = lam(0, 1), u("ovov", 0, 1)
    dv = [cut(d[s], m.virt[s], m.virt[s]) for s in (0, 1)]
    do = [cut(d[s], m.occ[s], m.occ[s]) for s in (0, 1)]
    out[0, 1] = lin(
        1, perm(mixed, 0, 2, 1, 3),
        1, ein("ia,jb->ijab", one[0], f(1, "o", "v")),
        1, ein("ia,jb->ijab", f(0, "o", "v"), one[1]),
        1, ein("ic,cajb->ijab", one[0], dr("vvov", 0, 1)),
        1, ein("jc,iacb->ijab", one[1], dr("ovvv", 0, 1)),
        -1, ein("ka,ikjb->ijab", one[0], dr("ooov", 0, 1)),
        -1, ein("kb,iajk->ijab", one[1], dr("ovoo", 0, 1)),
        1, ein("ijac,cb->ijab", ab, x["Fv"][1]),
        1, ein("ijcb,ca->ijab", ab, x["Fv"][0]),
        -1, ein("ikab,jk->ijab", ab, x["Fo"][1]),
        -1, ein("kjab,ik->ijab", ab, x["Fo"][0]),
        1, ladder(w, m.virt[0], m.virt[1], ab, m, 0, 1),
        1, ein("klab,ijkl->ijab", ab, x["W"][2]),
        1, ein("ikac,jbck->ijab", lam(0, 0), rings["N"][1]),
        1, ein("ikac,jbck->ijab", ab, rings["M"][1]),
        1, ein("jkbc,iack->ijab", lam(1, 1), rings["N"][0]),
        1, ein("kjcb,iack->ijab", ab, rings["M"][0]),
        1, ein("kjac,ikcb->ijab", ab, rings["L"][0]),
        1, ein("ikcb,jkca->ijab", ab, rings["L"][1]),
        1, ein("klij,kalb->ijab", cut(c[0, 1], *m.occ, *m.occ), mixed),
        -1, ein("ac,icjb->ijab", dv[0], mixed),
        -1, ein("bc,iajc->ijab", dv[1], mixed),
        1, ein("ki,kajb->ijab", do[0], mixed),
        1, ein("kj,iakb->ijab", do[1], mixed),
    )
    products = lin(1, perm(product(0, 1), 0, 2, 1, 3), 1, perm(product(1, 0), 2, 0, 3, 1))
    first[0, 1] = products == lin(
        1, ein("ic,cajb->ijab", one[0], dr("vvov", 0, 1)), 1, ein("jc,iacb->ijab", one[1], dr("ovvv", 0, 1)),
        -1, ein("ka,ikjb->ijab", one[0], dr("ooov", 0, 1)), -1, ein("kb,iajk->ijab", one[1], dr("ovoo", 0, 1)),
    )
    return out, first, c, d


def block_densities(m, c, d):
    """CCG-EQ-026 and its symmetrization: D[s], Gamma_c[s, t] with places p q r s"""
    every = m.all
    x, y = dressing(m.t1, every[0] + every[1])
    x, y = transposed(x), y  # X[p, p'], Y[r, r']
    single = [cut(m.t1, m.occ[s], m.virt[s]) for s in (0, 1)]
    moved = [ein("pm,mn,qn->pq", x, d[s], y) for s in (0, 1)]
    one, two = [], {}
    for s in (0, 1):
        raw = lin(1, single[s], 1, moved[s])
        one.append(lin(HALF, raw, HALF, transposed(raw)))
        for r in (0, 1):
            whole = ein("pm,mnkl->pnkl", x, c[s, r])
            whole = ein("qn,pnkl->pqkl", x, whole)
            whole = ein("pqkl,rk->pqrl", whole, y)
            whole = ein("pqrl,sl->pqrs", whole, y)
            pairs = ((single[s], single[r]), (moved[s], single[r]), (single[s], moved[r]))
            terms = [1, whole]
            for a, b in pairs:
                terms += [1, ein("pr,qs->pqrs", a, b)]
                if s == r:
                    terms += [-1, ein("ps,qr->pqrs", a, b)]
            raw = lin(*terms)
            two[s, r] = lin(HALF, raw, HALF, perm(raw, 2, 3, 0, 1))
    return one, two


def block_model(full, virtual, frozen, seed, size=2):
    m = Blocks(full, virtual, frozen).random(Numbers(seed, False, size))
    return m, Multipliers(m, Numbers(seed + 50, False, size))


BLOCK_MODELS = (
    ("sets 3 2 2 3", (range(3), range(5, 7)), (range(3, 5), range(7, 10)), (0, 0), 401),
    ("sets 3 2 2 3, one frozen in each spin", (range(3), range(5, 7)), (range(3, 5), range(7, 10)), (1, 1), 402),
    ("sets 2 0 2 3", (range(2), range(0)), (range(2, 4), range(4, 7)), (0, 0), 403),
)


def tr_004():
    for name, full, virtual, frozen, seed in BLOCK_MODELS:
        m, l = block_model(full, virtual, frozen, seed)
        g = antisymmetrized(m.chem)
        eta = multiplier_residual(m.h, g, m.t1, m.t2, l.one, l.two, m.f(), m.v(), m.o())
        blocks, other, c, d = block_multiplier_residual(m, l)
        d_so = order_one(m.t2, l.one, l.two)
        c_so = order_two(m.t2, l.one, l.two, d_so, m.o(), m.v())
        check(f"CCG-EQ-015, {name}", all(d[s] == cut(d_so, m.all[s], m.all[s]) for s in (0, 1)))
        for s, r in itertools.product((0, 1), repeat=2):
            want = cut(c_so, m.all[s], m.all[r], m.all[s], m.all[r])
            check(f"CCG-EQ-017, 018 spins {s}{r}, {name}, {len(want)} elements", c[s, r] == want)
        for s in (0, 1):
            want = cut(eta[0], m.occ[s], m.virt[s])
            check(f"CCG-EQ-108 spin {s}, {name}", other[s] == want)
            check(f"CCG-EQ-022 to 024 spin {s}, {name}", blocks[s,] == want)
        for s, r in ((0, 0), (1, 1), (0, 1)):
            want = cut(eta[1], m.occ[s], m.occ[r], m.virt[s], m.virt[r])
            equation = "020" if s == r else "021"
            check(f"CCG-EQ-{equation} spins {s}{r}, {name}, {len(want)} elements", blocks[s, r] == want)
            check(f"CCG-EQ-025 spins {s}{r}, {name}", other[s, r])
        one, two = block_densities(m, c, d)
        one_so, two_so = densities(m.t1, m.t2, l.one, l.two, m.f(), m.v())
        check(f"CCG-EQ-026 order one, {name}", all(one[s] == cut(one_so, m.all[s], m.all[s]) for s in (0, 1)))
        ok = all(two[s, r] == cut(two_so, m.all[s], m.all[r], m.all[s], m.all[r]) for s, r in two)
        check(f"CCG-EQ-026 order two, {name}", ok)


# Closed shell ----------------------------------------------------------------


def closed_order(t2, l1, l2, o, v):
    """CCG-EQ-027, 028: d, c with places p q r s, R and S with places k c b j"""
    u, tilde = with_exchange(t2), with_exchange(l2)
    d = lin(
        1, transposed(l1),
        1, ein("ia,ikac->kc", l1, u),
        1, ein("ijba,ijca->bc", tilde, t2),
        -1, ein("jiab,kiab->kj", tilde, t2),
    )
    big_s = ein("ijba,ikca->kcbj", l2, t2)
    big_r = lin(HALF, ein("ijab,ikac->kcbj", tilde, u), -HALF, big_s)
    klij = ein("ijab,klab->klij", l2, t2)
    doo, dvv = cut(d, o, o), cut(d, v, v)
    klcd = lin(
        1, t2,
        1, ein("klij,ijcd->klcd", klij, t2),
        1, ein("kcbj,jlbd->klcd", big_r, u),
        1, ein("kcbj,jlbd->klcd", big_s, t2),
        1, ein("lcbj,kjbd->klcd", big_s, t2),
        1, ein("kj,jlcd->klcd", doo, t2),
        -1, ein("bc,klbd->klcd", dvv, t2),
        1, ein("lj,jkdc->klcd", doo, t2),
        -1, ein("bd,lkbc->klcd", dvv, t2),
    )
    half = lin(
        1, ein("ia,ikcd->akcd", l1, t2),
        -1, ein("ia,klac->klic", l1, t2),
        1, perm(big_r, 0, 2, 1, 3),
        -1, perm(big_s, 0, 2, 3, 1),
    )
    c = lin(
        1, perm(l2, 2, 3, 0, 1), 1, ein("ijab,ijcd->abcd", l2, t2), 1, klij, 1, klcd,
        1, half, 1, perm(half, 1, 0, 3, 2),
    )
    return d, c, big_r, big_s


def closed_multiplier_residual(h, chem, t1, t2, l1, l2, o, v, active):
    """CCG-EQ-029 to 031 and, for comparison, CCG-EQ-112"""
    _, w, f = closed_dressed(h, chem, t1, len(o) + len(v), o)
    f_bc, f_kj, _, _ = closed_intermediates(chem, w, f, t2, o, v)
    d, c, big_r, big_s = closed_order(t2, l1, l2, o, v)
    u, tilde, ovov = with_exchange(t2), with_exchange(l2), cut(chem, o, v, o, v)
    fov, doo, dvv = cut(f, o, v), cut(d, o, o), cut(d, v, v)

    def b(kinds):
        return cut(w, *({"o": o, "v": v}[k] for k in kinds))

    big_n = lin(
        1, b("ovvo"), 1, ein("jbld,klcd->jbck", ovov, u), -1, ein("jdlb,klcd->jbck", ovov, t2)
    )
    big_l = lin(-1, b("oovv"), 1, ein("jdlb,kldc->jkcb", ovov, t2))
    part = lin(
        1, ein("ia,jb->ijab", l1, fov),
        1, ein("ic,cajb->ijab", l1, b("vvov")),
        -1, ein("ka,ikjb->ijab", l1, b("ooov")),
        1, ein("ijac,cb->ijab", l2, f_bc),
        -1, ein("ikab,jk->ijab", l2, f_kj),
        1, ein("ikac,jbck->ijab", tilde, big_n),
        1, ein("ikac,jkcb->ijab", l2, big_l),
        1, ein("ikcb,jkca->ijab", l2, big_l),
        1, ein("ki,kajb->ijab", doo, ovov),
        -1, ein("ac,icjb->ijab", dvv, ovov),
    )
    holes = lin(1, perm(b("oooo"), 0, 2, 1, 3), 1, ein("icjd,klcd->ijkl", ovov, t2))
    klij = cut(c, o, o, o, o)
    second = lin(
        1, perm(ovov, 0, 2, 1, 3),
        1, ein("ijcd,cadb->ijab", l2, b("vvvv")),
        1, ein("klab,ijkl->ijab", l2, holes),
        1, ein("klij,kalb->ijab", klij, ovov),
        1, part, 1, perm(part, 1, 0, 3, 2),
    )
    every = [*o, *v]
    fock_terms = [
        1, fov,
        2, ein("pq,pqia->ia", d, cut(w, every, every, o, v)),
        -1, ein("pq,paiq->ia", d, cut(w, every, v, o, every)),
    ]
    hat = with_exchange(c)
    first = lin(
        *fock_terms,
        1, cut(ein("pa,pi->ia", f, d), o, v),
        -1, cut(ein("iq,aq->ia", f, d), o, v),
        1, cut(ein("paqr,pqir->ia", w, hat), o, v),
        -1, cut(ein("irqs,aqrs->ia", w, hat), o, v),
    )
    big_t, big_v = lin(2, big_r, 1, big_s), lin(2, big_s, 1, big_r)
    singles = lin(
        *fock_terms,
        1, ein("ib,ba->ia", l1, f_bc),
        -1, ein("ja,ij->ia", l1, f_kj),
        1, ein("ki,ka->ia", doo, fov),
        -1, ein("ac,ic->ia", dvv, fov),
        2, ein("ijcd,cadj->ia", l2, b("vvvo")),
        -1, ein("ijcd,cjda->ia", l2, b("vovv")),
        1, ein("klij,kalj->ia", with_exchange(klij), b("ovoo")),
        -1, ein("klab,ikbl->ia", tilde, b("oovo")),
        -1, ein("klab,klib->ia", tilde, ein("icbd,klcd->klib", b("ovvv"), t2)),
        1, ein("bakc,kcbi->ia", b("vvov"), big_t),
        -1, ein("kabc,kcbi->ia", b("ovvv"), big_v),
        -1, ein("ijkc,kcaj->ia", b("ooov"), big_t),
        1, ein("ickj,kcaj->ia", b("ovoo"), big_v),
    )
    return cut(singles, active, v), cut(second, active, active, v, v), cut(first, active, v)


def closed_densities(t1, t2, l1, l2, o, v):
    """CCG-EQ-032 and its symmetrization, sums over the spins"""
    d, c, _, _ = closed_order(t2, l1, l2, o, v)
    x, y = dressing(t1, [*o, *v])
    x = transposed(x)
    moved = ein("pm,mn,qn->pq", x, d, y)
    whole = ein("pm,mnkl->pnkl", x, with_exchange(c))
    whole = ein("qn,pnkl->pqkl", x, whole)
    whole = ein("pqkl,rk->pqrl", whole, y)
    whole = ein("pqrl,sl->pqrs", whole, y)
    terms = [2, whole]
    for a, b in ((t1, t1), (moved, t1), (t1, moved)):
        terms += [4, ein("pr,qs->pqrs", a, b), -2, ein("ps,qr->pqrs", a, b)]
    return symmetrized(lin(2, t1, 2, moved), lin(*terms))


def closed_data(occupied, virtual, frozen, seed, size=2):
    h, chem, t1, t2, o, v = closed_model(occupied, virtual, seed, size)
    _, _, l1, l2, _, _ = closed_model(occupied, virtual, seed + 50, size)
    active = o[frozen:]
    one = lambda x: cut(x, active, v)
    two = lambda x: cut(x, active, active, v, v)
    return h, chem, one(t1), two(t2), one(l1), two(l2), o, v, active


def tr_005():
    for occupied, virtual, frozen, seed in ((2, 2, 0, 501), (3, 2, 1, 502), (2, 3, 0, 503)):
        h, chem, t1, t2, l1, l2, o, v, active = closed_data(occupied, virtual, frozen, seed)
        n, name = occupied + virtual, f"{occupied} occupied, {frozen} frozen, {virtual} virtual"
        m, other = both_spins(h, chem, t1, t2, o, v), both_spins(h, chem, l1, l2, o, v)
        g = antisymmetrized(m.chem)
        active_so = [p for p in m.o() if p % n >= frozen]
        eta = multiplier_residual(m.h, g, m.t1, m.t2, other.t1, other.t2, m.o(), m.v(), active_so)
        first, second, all_blocks = closed_multiplier_residual(h, chem, t1, t2, l1, l2, o, v, active)
        check(f"CCG-EQ-112, {name}", all_blocks == cut(eta[0], o, v))
        check(f"CCG-EQ-031, {name}", first == cut(eta[0], o, v) and shifted(first, n, n) == cut(eta[0], *([x + n for x in y] for y in (o, v))))
        want = cut(eta[1], o, [i + n for i in o], v, [a + n for a in v])
        check(f"CCG-EQ-029, 030, {name}, {len(want)} elements", shifted(second, 0, n, 0, n) == want)
        same = lin(1, second, -1, swap(second, 2, 3))
        check(f"equal spins: eta - eta', {name}", same == cut(eta[1], o, o, v, v))
        one, two = closed_densities(t1, t2, l1, l2, o, v)
        one_so, two_so = densities(m.t1, m.t2, other.t1, other.t2, m.o(), m.v())
        every = range(n)
        check(f"CCG-EQ-032 order one, {name}", one == lin(2, cut(one_so, every, every)))
        total = {}
        for (p, q, r, s), x in two_so.items():
            if p // n == r // n and q // n == s // n:
                key = p % n, q % n, r % n, s % n
                total[key] = total.get(key, 0) + x
        check(f"CCG-EQ-032 order two, {name}", two == nonzero(total))


# Contractions over basis functions -------------------------------------------


def fock_map(ao, b, both):
    """CCG-EQ-035 with the matrix b of this spin and the sum over the spins"""
    return lin(1, ein("mnlk,lk->mn", ao, both), -1, ein("mkln,lk->mn", ao, b))


def tr_006():
    # Basis functions without orthonormality; integer coefficients. alpha 0..3, beta 4..7
    n, numbers = 4, Numbers(601, False, 2)
    ao = numbers.chemist(n)
    m = Blocks((range(2), range(4, 5)), (range(2, 4), range(5, 8)))
    m.amplitudes(numbers)
    l = Multipliers(m, numbers)
    coefficient = [
        nonzero({(mu, p): numbers() for mu in range(n) for p in m.all[s]}) for s in (0, 1)
    ]
    m.h, m.chem = {}, {}
    for s, r in itertools.product((0, 1), repeat=2):
        m.chem.update(transform(ao, coefficient[s], coefficient[s], coefficient[r], coefficient[r]))
    _, w, _ = spin_dressed(m)
    x, y = dressing(m.t1, m.all[0] + m.all[1])
    x_ao = [ein("mq,pq->mp", c, x) for c in coefficient]  # dressing(): X[P, M]
    y_ao = [ein("mq,qp->mp", c, y) for c in coefficient]

    def lam(s, r):
        return cut(l.two, m.occ[s], m.occ[r], m.virt[s], m.virt[r])

    for s, r in ((0, 0), (1, 1), (0, 1)):
        a = ein("mc,ld,ijcd->mlij", x_ao[s], x_ao[r], lam(s, r))
        second = ein("mnlk,mlij->nkij", ao, a)
        second = ein("np,nkij,kq->ijpq", y_ao[s], second, y_ao[r])
        first = ladder(w, m.all[s], m.all[r], lam(s, r), m, s, r)
        check(f"CCG-EQ-022 both forms, spins {s}{r}, all projections", first == second and (bool(first) or not lam(s, r)))
    # CCG-EQ-113 with an arbitrary array
    z = nonzero({(i, j, p, q): numbers() for i in m.occ[0] for j in m.occ[1] for p in m.all[0] for q in m.all[1]})
    t = m.t2_block(0, 1)
    ket = ein("nc,kd,ijcd->nkij", coefficient[0], coefficient[1], t)
    q_ij = ein("mp,mnlk,nkij,lq->ijpq", x_ao[0], ao, ket, x_ao[1])
    bra = ein("mp,lq,ijpq->mlij", x_ao[0], x_ao[1], z)
    left = scalar(ein("ijpq,ijpq->", z, q_ij))
    check("CCG-EQ-113", left == scalar(ein("nkij,mnlk,mlij->", ket, ao, bra)) and bool(left))
    # CCG-EQ-033, 034
    d, big_r, big_s, c = block_order(m, l)
    for s, r in itertools.product((0, 1), repeat=2):
        want = ein("bakc,kcbi->ia", cut(w, m.virt[s], m.virt[s], m.occ[r], m.virt[r]), big_r[r, s])
        row = ein("mnlk,nb->mblk", ao, cut(x_ao[s], range(n), m.virt[s]))
        row = ein("mblk,lj->mbjk", row, cut(coefficient[r], range(n), m.occ[r]))
        row = ein("mbjk,kc->mbjc", row, cut(coefficient[r], range(n), m.virt[r]))
        row = ein("mbjc,jcbi->mi", row, big_r[r, s])
        got = ein("ma,mi->ia", cut(coefficient[s], range(n), m.virt[s]), row)
        check(f"CCG-EQ-034 spins {s}{r}", got == want)
    # CCG-EQ-035, 036 against CCG-EQ-004
    _, two = block_densities(m, c, d)
    single = [cut(m.t1, m.occ[s], m.virt[s]) for s in (0, 1)]
    to_right, to_left = transposed(x), y  # X[p, p'], Y[r, r']
    moved = [ein("pm,mn,qn->pq", to_right, d[s], to_left) for s in (0, 1)]

    def over_ao(s, matrix):
        return ein("mp,pq,nq->mn", coefficient[s], matrix, coefficient[s])

    def phi(s, matrices):
        b = [over_ao(q, matrices[q]) for q in (0, 1)]
        return fock_map(ao, b[s], lin(1, b[0], 1, b[1]))

    for s in (0, 1):
        exact, prime, second = {}, {}, {}
        for r in (0, 1):
            left = ein("mnlk,nr->mrlk", ao, coefficient[s])
            left = ein("mrlk,lq->mrqk", left, coefficient[r])
            left = ein("mrqk,ks->mrqs", left, coefficient[r])
            exact = lin(1, exact, 2, ein("mrqs,pqrs->mp", left, two[s, r]))
            creation = ein("mnlk,lq,ks->mnqs", ao, x_ao[r], y_ao[r])
            prime = lin(1, prime, 1, ein("mnqs,nr,pqrs->mp", creation, y_ao[s], c[s, r]))
            second = lin(1, second, 1, ein("mnqs,np,pqrs->mr", creation, x_ao[s], c[s, r]))
        v = [lin(1, single[q], 1, moved[q]) for q in (0, 1)]
        flip = lambda pair: [transposed(q) for q in pair]
        cs = coefficient[s]
        got = lin(
            1, ein("mq,pq->mp", prime, to_right),
            1, ein("mq,pq->mp", second, to_left),
            1, ein("mn,nr,pr->mp", phi(s, v), cs, single[s]),
            1, ein("mn,nr,pr->mp", phi(s, single), cs, moved[s]),
            1, ein("mn,nr,rp->mp", phi(s, flip(v)), cs, single[s]),
            1, ein("mn,nr,rp->mp", phi(s, flip(single)), cs, moved[s]),
        )
        check(f"CCG-EQ-036 against CCG-EQ-004, spin {s}, AO row", got == exact and bool(exact))
    # Closed shell, CCG-EQ-037; the row runs over orbitals, C = 1
    _, chem, t1, t2, l1, l2, o, v, _ = closed_data(2, 2, 0, 602)
    _, two = closed_densities(t1, t2, l1, l2, o, v)
    exact = lin(2, ein("mrqs,pqrs->mp", chem, two))
    d, c, _, _ = closed_order(t2, l1, l2, o, v)
    hat = with_exchange(c)
    x, y = dressing(t1, [*o, *v])
    x_last = transposed(x)
    creation = ein("mnlk,ql,ks->mnqs", chem, x, y)
    prime = ein("mnqs,nr,pqrs->mp", creation, y, hat)
    second = ein("mnqs,pn,pqrs->mr", creation, x, hat)
    moved = ein("pm,mn,qn->pq", x_last, d, y)
    both = lin(1, t1, 1, moved)
    phi_one = lambda b: fock_map(chem, b, lin(2, b))
    got = lin(
        2, ein("mq,pq->mp", prime, x_last),
        2, ein("mq,pq->mp", second, y),
        2, ein("mr,pr->mp", phi_one(both), t1),
        2, ein("mr,pr->mp", phi_one(t1), moved),
        2, ein("mr,rp->mp", phi_one(transposed(both)), t1),
        2, ein("mr,rp->mp", phi_one(transposed(t1)), moved),
    )
    check("CCG-EQ-037 against CCG-EQ-004, closed shell", got == exact and bool(exact))


# First order around a solution -----------------------------------------------


def amplitude_places(o, v):
    """Unique singles and doubles"""
    singles = [(i, a) for i in o for a in v]
    return singles, [(*i, *a) for i in itertools.combinations(o, 2) for a in itertools.combinations(v, 2)]


def unit_double(key):
    i, j, a, b = key
    return {(i, j, a, b): 1, (j, i, a, b): -1, (i, j, b, a): -1, (j, i, b, a): 1}


def unpacked(numbers, singles, doubles):
    one = dict(zip(singles, numbers))
    two = {}
    for key, x in zip(doubles, numbers[len(singles) :]):
        two.update({k: s * x for k, s in unit_double(key).items()})
    return nonzero(one), nonzero(two)


def packed(pair, singles, doubles):
    return [pair[0].get(k, 0) for k in singles] + [pair[1].get(k, 0) for k in doubles]


def solving_hamiltonian(f, g, t, o, v, active, unknown):
    """Adds multiples of the units in `unknown` (pairs of changes of f and <||>)
    so that the amplitudes t solve CCSD. Omega is linear in f and <||>."""
    singles, doubles = amplitude_places(active, v)

    def residual(f, g):
        h = lin(1, f, -1, fock({}, g, o))
        return packed(spin_orbital(h, g, *t, o, v)[1:], singles, doubles)

    columns = [residual(*unit) for unit in unknown]
    factors = solution([list(row) for row in zip(*columns)], [-x for x in residual(f, g)])
    for factor, (df, dg) in zip(factors, unknown):
        if factor:
            f, g = lin(1, f, factor, df), lin(1, g, factor, dg)
    if any(residual(f, g)):
        raise ArithmeticError("the amplitudes do not solve the equations")
    return f, g


def pair_units(o, v):
    """Units of <IJ||AB> = <AB||IJ>"""
    out = []
    for key in amplitude_places(o, v)[1]:
        unit = unit_double(key)
        out.append(({}, lin(1, unit, 1, perm(unit, 2, 3, 0, 1))))
    return out


def solve_multipliers(h, g, t, o, v, active, source=({}, {})):
    """The exact solution of eta + source = 0"""
    singles, doubles = amplitude_places(active, v)
    zero = packed(multiplier_residual(h, g, *t, {}, {}, o, v, active), singles, doubles)
    columns = []
    for place in range(len(singles) + len(doubles)):
        unit = unpacked([int(k == place) for k in range(len(singles) + len(doubles))], singles, doubles)
        image = packed(multiplier_residual(h, g, *t, *unit, o, v, active), singles, doubles)
        columns.append([a - b for a, b in zip(image, zero)])
    right = [-a - b for a, b in zip(zero, packed(source, singles, doubles))]
    return unpacked(solution([list(row) for row in zip(*columns)], right), singles, doubles)


def tr_007():
    occupied, virtual = 3, 2
    n = occupied + virtual
    o, v = range(occupied), range(occupied, n)
    numbers = Numbers(701, False, 2)
    f = {(p, p): x for p, x in enumerate((-9, -7, -6, 5, 8))}
    f = lin(1, f, 1, {k: x for k, x in numbers.hermitian(n).items() if k[0] != k[1]})
    g = antisymmetrized(numbers.chemist(n))
    t = numbers.singles(o, v), numbers.antisymmetric(o, v)
    unknown = pair_units(o, v) + [({(i, a): 1, (a, i): 1}, {}) for i in o for a in v]
    f, g = solving_hamiltonian(f, g, t, o, v, o, unknown)
    h = lin(1, f, -1, fock({}, g, o))
    check("chosen amplitudes solve the CCSD equations", not any(spin_orbital(h, g, *t, o, v)[1:]))
    l = solve_multipliers(h, g, t, o, v, o)
    check("multipliers solve their equation", not any(multiplier_residual(h, g, *t, *l, o, v, o)) and any(l))
    dt = numbers.singles(o, v), numbers.antisymmetric(o, v)
    dl = numbers.singles(o, v), numbers.antisymmetric(o, v)
    moved_t, moved_l = ([along(x, y) for x, y in zip(*pair)] for pair in ((t, dt), (l, dl)))
    check("CCG-EQ-118: no first-order error of E + <lambda, Omega>", slope(lagrangian(h, g, moved_t, moved_l, o, v)) == 0)
    check("first-order error of E alone", slope(spin_orbital(h, g, *moved_t, o, v)[0]) != 0, "control")
    # CCG-EQ-119. A change of h and <||>, exact derivatives of the solution
    h_x, g_x = numbers.hermitian(n), antisymmetrized(numbers.chemist(n))
    singles, doubles = amplitude_places(o, v)

    def residuals(h, g, t, l):
        return packed(spin_orbital(h, g, *t, o, v)[1:], singles, doubles) + packed(
            multiplier_residual(h, g, *t, *l, o, v, o), singles, doubles
        )

    size = len(singles) + len(doubles)
    columns = []
    for place in range(2 * size):
        step = [int(k == place) for k in range(2 * size)]
        parts = unpacked(step[:size], singles, doubles), unpacked(step[size:], singles, doubles)
        moved = [[along(x, y) for x, y in zip(base, part)] for base, part in zip((t, l), parts)]
        columns.append([slope(x) for x in residuals(h, g, *moved)])
    right = [-slope(x) for x in residuals(along(h, h_x), along(g, g_x), t, l)]
    change = solution([list(row) for row in zip(*columns)], right)
    t_x, l_x = unpacked(change[:size], singles, doubles), unpacked(change[size:], singles, doubles)

    def derivative(t, l):
        """The explicit derivative: the Lagrangian of the changes of h and <||>"""
        return lagrangian(h_x, g_x, t, l, o, v)

    whole = slope(lagrangian(along(h, h_x), along(g, g_x), *[[along(x, y) for x, y in zip(a, b)] for a, b in ((t, t_x), (l, l_x))], o, v))
    check("the derivative at the solution is the explicit one", whole == derivative(t, l))
    omega = [slopes(x) for x in spin_orbital(h, g, *moved_t, o, v)[1:]]
    eta = [slopes(x) for x in multiplier_residual(h, g, *moved_t, *moved_l, o, v, o)]
    error = slope(derivative(moved_t, moved_l))
    check("CCG-EQ-119, first order", error == -pairing(eta, t_x) - pairing(omega, l_x) and error != 0)


def run_parts(description, parts):
    """The command line common to the programs of M11"""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--only", type=int, nargs="+", metavar="N")
    chosen = parser.parse_args().only or list(parts)
    for number in chosen:
        title, run = parts[number]
        print(f"CCG-TR-{number:03d}: {title}")
        run()
    print(f"{len(FAILURES)} failed")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(run_parts("Verification of CCG-TR-001 to CCG-TR-007.", {
        1: ("CCG-EQ-101 to 103 -> CCG-EQ-007, 008", tr_001),
        2: ("CCG-EQ-104 to 106 -> CCG-EQ-009 to 011", tr_002),
        3: ("CCG-EQ-107 -> CCG-EQ-012 to 014", tr_003),
        4: ("CCG-EQ-108 to 110 -> CCG-EQ-015 to 026", tr_004),
        5: ("CCG-EQ-111, 112 -> CCG-EQ-027 to 032", tr_005),
        6: ("CCG-EQ-113, 114 -> CCG-EQ-022, 034 to 037", tr_006),
        7: ("CCG-EQ-118, 119", tr_007),
    }))
