#!/usr/bin/env python3
"""Verification of the M9 derivation, docs/derivations/cc/cc.md, CC-TR-001 to 010.

The equations are written here from docs/formulation/cc/cc.md, one term of the
text for one line of code, and compared with operators acting on determinants or
with each other. Integers, fractions and their complex pairs are exact: nothing
is rounded and every difference must vanish. Kinds of evidence:

  finite     exact, for the sizes and the random coefficients run only. Not a
             proof for every size; the derivation is the general argument.
  numerical  CC-TR-008, error orders with decimal numbers; not a proof of any kind.
  control    a comparison that must NOT hold. It shows that the check next to it
             can fail.

Transformations (source -> target; assumptions):
CC-TR-001  CC-EQ-101, 102 -> CC-EQ-004 to 006; CC-AS-001. Complex.
CC-TR-002  CC-EQ-103 to 105, 118 -> CC-EQ-007 to 011, and the degree in
           CC-EQ-024; CC-AS-001. Complex, f not diagonal.
CC-TR-003  CC-EQ-106, 116, 117 -> CC-EQ-012 to 017; CC-AS-001, 002. Complex.
CC-TR-004  CC-EQ-107 -> CC-EQ-018 to 022; CC-AS-003. Real.
CC-TR-005  CC-EQ-108 -> CC-EQ-025, 027; CC-AS-001, unitary rotations. Complex.
CC-TR-006  CC-EQ-109, 119 -> CC-EQ-026; CC-AS-002, common orbitals. Complex.
CC-TR-007  CC-EQ-110, 112, 122 -> CC-EQ-028 to 032; CC-AS-001, 002. Complex.
CC-TR-008  CC-EQ-111, 120, 121 -> CC-EQ-029; CC-AS-004. Order test NUMERICAL,
           excitation ranks and leading derivatives exact.
CC-TR-009  CC-EQ-113, 114 -> CC-EQ-033, 034; CC-AS-003, f diagonal inside the
           classes, f_ia not zero. Real.
CC-TR-010  CC-EQ-035, 123; CC-AS-001; closed shell: CC-AS-003. Complex, and real
           for the closed shell.

This program is not the independent verifier: tools/reference/cc-oracle.py is,
and neither reads the other.

Usage: verify_cc.py [--long] [--only N ...]
  --long    also the order test with four electrons (about twice the time)
  --only    only the transformations with these numbers
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import argparse
import itertools
import random
import sys
from decimal import Decimal, localcontext
from fractions import Fraction

FAILURES = []


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


class C:
    """A complex number with exact parts."""

    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re, self.im = re, im

    def __add__(self, other):
        if isinstance(other, C):
            return C(self.re + other.re, self.im + other.im)
        return C(self.re + other, self.im)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.re, -self.im)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, C):
            return C(
                self.re * other.re - self.im * other.im, self.re * other.im + self.im * other.re
            )
        return C(self.re * other, self.im * other)

    __rmul__ = __mul__

    def __eq__(self, other):
        if isinstance(other, C):
            return self.re == other.re and self.im == other.im
        return self.im == 0 and self.re == other

    __hash__ = None

    def __bool__(self):
        return bool(self.re) or bool(self.im)


I = C(0, 1)
HALF, QUARTER = Fraction(1, 2), Fraction(1, 4)


def cc(x):
    return C(x.re, -x.im) if isinstance(x, C) else x


def real(x):
    return x.re if isinstance(x, C) else x


def imag(x):
    return x.im if isinstance(x, C) else 0


# Tensors: dictionaries from index tuples to numbers; zeros are left out ------


def nonzero(t):
    return {k: v for k, v in t.items() if v}


def ein(spec, *tensors):
    """Sum over the indices that are not in the result, from left to right.
    The domain of a sum is that of the elements present, see cut()."""
    names, out = spec.split("->")
    names = names.split(",")
    assert len(names) == len(tensors)
    left, current = names[0], tensors[0]
    for step in range(1, len(names)):
        right = names[step]
        later = set(out).union(*names[step + 1 :])
        common = [x for x in left if x in right]
        keep_left = [x for x in left if x in later]
        keep_right = [x for x in right if x in later and x not in left]
        at_l, at_r = [left.index(x) for x in common], [right.index(x) for x in common]
        out_l, out_r = [left.index(x) for x in keep_left], [right.index(x) for x in keep_right]
        groups = {}
        for key, value in tensors[step].items():
            groups.setdefault(tuple(key[p] for p in at_r), []).append(
                (tuple(key[p] for p in out_r), value)
            )
        result = {}
        for key, value in current.items():
            group = groups.get(tuple(key[p] for p in at_l))
            if group:
                head = tuple(key[p] for p in out_l)
                for tail, factor in group:
                    full = head + tail
                    term = value * factor
                    result[full] = result[full] + term if full in result else term
        left, current = "".join(keep_left + keep_right), result
    places = [left.index(x) for x in out]
    if len(places) == len(left):
        return nonzero({tuple(key[p] for p in places): v for key, v in current.items()})
    result = {}
    for key, value in current.items():
        short = tuple(key[p] for p in places)
        result[short] = result.get(short, 0) + value
    return nonzero(result)


def times(factor, x):
    """A fraction times a number, also for Decimal (CC-TR-008)"""
    if not x:
        return 0
    if isinstance(x, Decimal) and isinstance(factor, Fraction):
        return x * factor.numerator / factor.denominator
    return factor * x


def lin(*terms):
    """lin(c1, t1, c2, t2, ...): the sum of c times t."""
    out = {}
    for factor, tensor in zip(terms[::2], terms[1::2]):
        if isinstance(factor, Fraction) and isinstance(next(iter(tensor.values()), 0), Decimal):
            factor = Decimal(factor.numerator) / factor.denominator
        for key, value in tensor.items():
            out[key] = out.get(key, 0) + factor * value
    return nonzero(out)


def perm(t, *places):
    """Result index n is the index places[n] of t."""
    return {tuple(k[p] for p in places): v for k, v in t.items()}


def swap(t, p, q):
    order = list(range(len(next(iter(t), ()))))
    if not order:
        return {}
    order[p], order[q] = order[q], order[p]
    return perm(t, *order)


def P(t, p, q):
    """P(pq) of the formulation for the index places p and q."""
    return lin(1, t, -1, swap(t, p, q))


def P3(t, p, q, r):
    """P(p/qr)."""
    return lin(1, t, -1, swap(t, p, q), -1, swap(t, p, r))


def cut(t, *domains):
    domains = [set(d) for d in domains]
    if len(domains) == 4:
        p, q, r, s = domains
        return {k: v for k, v in t.items() if k[0] in p and k[1] in q and k[2] in r and k[3] in s}
    return {k: v for k, v in t.items() if all(p in d for p, d in zip(k, domains))}


def trace(t):
    return sum((v for k, v in t.items() if k[0] == k[1]), 0)


def scalar(t):
    return t.get((), 0)


def star(t):
    return {k: cc(v) for k, v in t.items()}


def norm2(t):
    return sum((real(v * cc(v)) for v in t.values()), 0)


# Operators on determinants ---------------------------------------------------


def string(state, ops):
    """Apply a product of (orbital, dagger), the rightmost first."""
    for p, dagger in reversed(ops):
        out = {}
        for d, v in state.items():
            if bool(d >> p & 1) != dagger:
                out[d ^ (1 << p)] = -v if (d & ((1 << p) - 1)).bit_count() & 1 else v
        state = out
        if not state:
            break
    return state


def operator(terms):
    """The linear map of a sum of (number, ops)."""

    def act(state):
        out = {}
        for factor, ops in terms:
            for d, v in string(state, ops).items():
                out[d] = out.get(d, 0) + factor * v
        return nonzero(out)

    return act


def plus(*parts):
    """plus(c1, A1, c2, A2, ...)"""
    return lambda s: lin(*(x for c, a in zip(parts[::2], parts[1::2]) for x in (c, a(s))))


def product(a, b):
    return lambda s: a(b(s))


def commutator(a, b):
    return plus(1, product(a, b), -1, product(b, a))


def exponential(a, sign, state):
    out, term, order = dict(state), state, 0
    while term:
        order += 1
        term = lin(Fraction(sign, order), a(term))
        out = lin(1, out, 1, term)
    return out


def one_terms(h):
    return [(v, [(p, True), (q, False)]) for (p, q), v in h.items()]


def two_terms(g):
    """1/4 sum <PQ||RS> P+ Q+ S R over unique pairs."""
    return [
        (v, [(p, True), (q, True), (s, False), (r, False)])
        for (p, q, r, s), v in g.items()
        if p < q and r < s
    ]


def t_terms(t):
    """T_n: 1/n!^2 sum t a+ b+ .. j i over unique indices."""
    out = []
    for key, v in t.items():
        n = len(key) // 2
        holes, particles = key[:n], key[n:]
        if list(holes) == sorted(holes) and list(particles) == sorted(particles):
            ops = [(a, True) for a in particles] + [(i, False) for i in reversed(holes)]
            out.append((v, ops))
    return out


def normal_ordered(terms, occ):
    """{...} for the vacuum |0>: operators that annihilate it to the right."""
    out = []
    for factor, ops in terms:
        kills = [(p in occ) == dagger for p, dagger in ops]
        order = sorted(range(len(ops)), key=lambda n: kills[n])
        odd = sum(order[m] > order[n] for m in range(len(ops)) for n in range(m + 1, len(ops))) % 2
        out.append((-factor if odd else factor, [ops[n] for n in order]))
    return out


def vacuum(occ):
    return {sum(1 << i for i in occ): 1}


def project(state, occ, virt, n):
    """<0| i+ j+ .. b a | state> for all index orders."""
    ref = vacuum(occ)
    out = {}
    for holes in itertools.combinations(occ, n):
        for particles in itertools.combinations(virt, n):
            ops = [(a, True) for a in particles] + [(i, False) for i in reversed(holes)]
            ((d, sign),) = string(ref, ops).items()
            if d in state:
                for h, sh in signed(holes):
                    for a, sa in signed(particles):
                        out[h + a] = sign * sh * sa * state[d]
    return nonzero(out)


def signed(items):
    items = tuple(items)
    for order in itertools.permutations(range(len(items))):
        odd = sum(order[m] > order[n] for m in range(len(order)) for n in range(m + 1, len(order)))
        yield tuple(items[n] for n in order), -1 if odd % 2 else 1


def inner(bra, ket):
    return sum((cc(v) * ket[d] for d, v in bra.items() if d in ket), 0)


# Random data -----------------------------------------------------------------


class Numbers:
    def __init__(self, seed, is_complex=True, size=3):
        self.random, self.is_complex, self.size = random.Random(seed), is_complex, size

    def __call__(self, is_real=False):
        def one():
            return self.random.randint(-self.size, self.size)

        return C(one(), one()) if self.is_complex and not is_real else one()

    def hermitian(self, n):
        out = {}
        for p in range(n):
            for q in range(p + 1):
                v = self(p == q)
                out[p, q], out[q, p] = v, cc(v)
        return nonzero(out)

    def chemist(self, n):
        """(pq|rs), a Hermitian operator; real orbitals: eight equal elements."""
        out = {}
        for p, q, r, s in itertools.product(range(n), repeat=4):
            if (p, q, r, s) in out:
                continue
            same = {(p, q, r, s), (r, s, p, q)}
            other = {(q, p, s, r), (s, r, q, p)}
            if not self.is_complex:
                other |= {(q, p, r, s), (p, q, s, r), (r, s, q, p), (s, r, p, q)}
            v = self(bool(same & other))
            out.update(dict.fromkeys(same, v))
            out.update(dict.fromkeys(other, cc(v)))
        return nonzero(out)

    def singles(self, occ, virt):
        return nonzero({(i, a): self() for i in occ for a in virt})

    def antisymmetric(self, occ, virt, allowed=lambda key: True, n=2):
        out = {}
        for holes in itertools.combinations(occ, n):
            for particles in itertools.combinations(virt, n):
                if allowed(holes + particles):
                    v = self()
                    for h, sh in signed(holes):
                        for a, sa in signed(particles):
                            out[h + a] = sh * sa * v
        return nonzero(out)


def antisymmetrized(chem):
    """<PQ||RS> = (PR|QS) - (PS|QR), NOT-EQ-007 and NOT-EQ-015."""
    direct = perm(chem, 0, 2, 1, 3)
    return lin(1, direct, -1, swap(direct, 2, 3))


def fock(h, g, occ):
    """CC-EQ-001."""
    out = dict(h)
    for (p, k, q, m), v in g.items():
        if k == m and k in occ:
            out[p, q] = out.get((p, q), 0) + v
    return nonzero(out)


def reference_energy(h, g, occ):
    """CC-EQ-001 without the nuclear repulsion."""
    pairs = (v for (i, j, k, m), v in g.items() if i == k and j == m and i in occ and j in occ)
    return trace(cut(h, occ, occ)) + times(HALF, sum(pairs, 0))


# CCSD in spin orbitals -------------------------------------------------------


def unit(n):
    return {(p, p): 1 for p in n}


def dressing(t1, n):
    """CC-EQ-004: X[P,M] of <chi'_P|, Y[M,Q] of |chi''_Q>."""
    x = lin(1, unit(n), -1, perm(t1, 1, 0))
    y = lin(1, unit(n), 1, perm(t1, 1, 0))
    return x, y


def dressed(h, g, t1, n, occ):
    """CC-EQ-005"""
    x, y = dressing(t1, n)
    hd = ein("PM,MN,NQ->PQ", x, h, y)
    gd = ein("PM,MNKL->PNKL", x, g)
    gd = ein("QN,PNKL->PQKL", x, gd)
    gd = ein("PQKL,KR->PQRL", gd, y)
    gd = ein("PQRL,LS->PQRS", gd, y)
    return hd, gd, fock(hd, gd, occ)


def intermediates(g, gd, fd, t2, o, v):
    """CC-EQ-010"""
    oovv = cut(g, o, o, v, v)
    f_bc = lin(1, cut(fd, v, v), -HALF, ein("KLCD,KLBD->BC", oovv, t2))
    f_kj = lin(1, cut(fd, o, o), HALF, ein("KLCD,JLCD->KJ", oovv, t2))
    w_klij = lin(1, cut(gd, o, o, o, o), HALF, ein("KLCD,IJCD->KLIJ", oovv, t2))
    w_kbcj = lin(1, cut(gd, o, v, v, o), -HALF, ein("KLCD,JLDB->KBCJ", oovv, t2))
    return f_bc, f_kj, w_klij, w_kbcj


def ring(w_kbcj, t2):
    return P(P(ein("KBCJ,IKAC->IJAB", w_kbcj, t2), 0, 1), 2, 3)


def spin_orbital(h, g, t1, t2, o, v):
    """CC-EQ-007 to 010; the energy is without E_nuc."""
    hd, gd, fd = dressed(h, g, t1, [*o, *v], o)
    energy = reference_energy(hd, gd, o)
    energy += times(QUARTER, scalar(ein("IJAB,IJAB->", cut(g, o, o, v, v), t2)))
    omega1 = lin(
        1, perm(cut(fd, v, o), 1, 0),
        1, ein("KC,IKAC->IA", cut(fd, o, v), t2),
        HALF, ein("AKCD,IKCD->IA", cut(gd, v, o, v, v), t2),
        -HALF, ein("KLIC,KLAC->IA", cut(gd, o, o, o, v), t2),
    )
    f_bc, f_kj, w_klij, w_kbcj = intermediates(g, gd, fd, t2, o, v)
    omega2 = lin(
        1, perm(cut(gd, v, v, o, o), 2, 3, 0, 1),
        1, P(ein("BC,IJAC->IJAB", f_bc, t2), 2, 3),
        -1, P(ein("KJ,IKAB->IJAB", f_kj, t2), 0, 1),
        HALF, ein("ABCD,IJCD->IJAB", cut(gd, v, v, v, v), t2),
        HALF, ein("KLIJ,KLAB->IJAB", w_klij, t2),
        1, ring(w_kbcj, t2),
    )
    return energy, omega1, omega2


def energy_undressed(f, g, t1, t2, o, v):
    """CC-EQ-011, spin-orbital form of E - E_ref"""
    tau = lin(1, t2, 1, P(ein("IA,JB->IJAB", t1, t1), 2, 3))
    oovv = cut(g, o, o, v, v)
    singles = scalar(ein("IA,IA->", cut(f, o, v), t1))
    return singles + QUARTER * scalar(ein("IJAB,IJAB->", oovv, tau))


# CC-TR-001 --------------------------------------------------------------------


def rational_unitary(n, numbers):
    """A product of plane rotations with exact entries, no zero block."""
    c = unit(range(n))
    planes = [(p, q) for p in range(n) for q in range(p)]
    angles = [(3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25)]
    for count, (p, q) in enumerate(planes):
        cosine, sine, r = angles[count % 4]
        phase = 1
        if numbers.is_complex:
            phase = (C(Fraction(3, 5), Fraction(4, 5)), I, C(Fraction(-5, 13), Fraction(12, 13)))[
                count % 3
            ]
        turn = {(m, m): 1 for m in range(n) if m not in (p, q)}
        turn[p, p] = turn[q, q] = Fraction(cosine, r)
        turn[p, q], turn[q, p] = -Fraction(sine, r) * cc(phase), Fraction(sine, r) * phase
        c = ein("mk,kn->mn", c, turn)
    return c


def transform(chem, bra1, ket1, bra2, ket2):
    """(pq|rs) with coefficient matrices [mu, p]; the bras are conjugated."""
    out = ein("mp,mnkl->pnkl", star(bra1), chem)
    out = ein("pnkl,nq->pqkl", out, ket1)
    out = ein("kr,pqkl->pqrl", star(bra2), out)
    return ein("pqrl,ls->pqrs", out, ket2)


def tr_001():
    n, o, v = range(6), range(3), range(3, 6)
    numbers = Numbers(1001)
    h, g = numbers.hermitian(6), antisymmetrized(numbers.chemist(6))
    t1 = numbers.singles(o, v)
    t = operator(t_terms(t1))
    basis = [{d: 1} for d in range(64)]

    def similar(ops):
        """exp(-T1) A exp(T1) on every state of the Fock space"""
        a = operator(ops)
        return [exponential(t, -1, a(exponential(t, 1, s))) for s in basis]

    def same(ops, terms):
        a = operator(terms)
        return similar(ops) == [a(s) for s in basis]

    ok = [True] * 4
    for p in n:
        up, down = [(1, [(p, True)])], [(1, [(p, False)])]
        if p in o:
            ok[0] &= same(up, up + [(-t1.get((p, a), 0), [(a, True)]) for a in v])
            ok[3] &= same(down, down)
        else:
            ok[1] &= same(up, up)
            ok[2] &= same(down, down + [(t1.get((i, p), 0), [(i, False)]) for i in o])
    for text, good in zip(("I+", "A+", "A", "I"), ok):
        check(f"CC-EQ-101, operator {text}, on all 64 states of six orbitals", good)

    hd, gd, fd = dressed(h, g, t1, n, o)
    x, y = dressing(t1, n)
    check("CC-EQ-004: <chi'_P|chi''_Q> = delta_PQ", ein("PM,MQ->PQ", x, y) == unit(n))
    hamiltonian = one_terms(h) + two_terms(g)
    check("CC-EQ-005: exp(-T1) H exp(T1) has the dressed integrals", same(hamiltonian, one_terms(hd) + two_terms(gd)))
    constant = [(reference_energy(hd, gd, o), [])]
    normal = constant + normal_ordered(one_terms(fd) + two_terms(gd), set(o))
    check("CC-EQ-102: normal-ordered form with E_0, f and <PQ||RS> dressed", same(hamiltonian, normal))
    check("integrals <IJ||AB> are not changed", cut(gd, o, o, v, v) == cut(g, o, o, v, v))
    check("dressed integrals keep the exchange of particles", perm(gd, 1, 0, 3, 2) == gd)
    check("dressed integrals are not Hermitian", star(perm(gd, 2, 3, 0, 1)) != gd, "control")

    # CC-EQ-006: AO form, two spins with different orbitals and occupations
    ao_h, ao_v = numbers.hermitian(4), numbers.chemist(4)
    counts = (3, 1)
    c = [rational_unitary(4, numbers)]
    c.append(ein("mk,kn->mn", c[0], c[0]))
    t1s = [numbers.singles(range(k), range(k, 4)) for k in counts]
    xs = [lin(1, c[s], -1, ein("ia,mi->ma", star(t1s[s]), c[s])) for s in (0, 1)]
    ys = [lin(1, c[s], 1, ein("ia,ma->mi", t1s[s], c[s])) for s in (0, 1)]
    density = [
        ein("nk,mk->nm", cut(ys[s], range(4), range(counts[s])), star(c[s])) for s in (0, 1)
    ]
    total = lin(1, density[0], 1, density[1])
    for s, name in enumerate(("alpha", "beta")):
        coulomb = lin(1, ao_h, 1, ein("mnlk,kl->mn", ao_v, total))
        for transposed in (False, True):
            d = swap(density[s], 0, 1) if transposed else density[s]
            f_ao = lin(1, coulomb, -1, ein("mkln,kl->mn", ao_v, d))
            result = ein("mp,mn,nq->pq", star(xs[s]), f_ao, ys[s])
            expected = ein("mp,mn,nq->pq", star(xs[s]), ao_h, ys[s])
            for other in (0, 1):
                w = transform(ao_v, xs[s], ys[s], xs[other], ys[other])
                for (p, q, k, m), value in w.items():
                    if k == m and k < counts[other]:
                        expected[p, q] = expected.get((p, q), 0) + value
            w = transform(ao_v, xs[s], ys[s], xs[s], ys[s])
            for (p, k, m, q), value in w.items():
                if k == m and k < counts[s]:
                    expected[p, q] = expected.get((p, q), 0) - value
            if transposed:
                check(f"exchange with the transposed density, {name}", result != nonzero(expected), "control")
            else:
                check(f"CC-EQ-006: dressed Fock matrix from the AO density, {name}", result == nonzero(expected))


# CC-TR-002 --------------------------------------------------------------------


def residual_on_determinants(h, g, t1, t2, o, v):
    """CC-EQ-003 and the complete state exp(-T) H exp(T)|0>"""
    t = operator(t_terms(t1) + t_terms(t2))
    state = operator(one_terms(h) + two_terms(g))(exponential(t, 1, vacuum(o)))
    state = exponential(t, -1, state)
    (ref,) = vacuum(o)
    return state.get(ref, 0), project(state, o, v, 1), project(state, o, v, 2)


def quadratic_classes(g, t2, o, v):
    """The four terms of CC-EQ-105, in the order of the text"""
    w = cut(g, o, o, v, v)
    return (
        lin(QUARTER, ein("KLCD,IJCD,KLAB->IJAB", w, t2, t2)),
        P(ein("KLCD,IKAC,JLBD->IJAB", w, t2, t2), 0, 1),
        lin(-HALF, P(ein("KLCD,JLCD,IKAB->IJAB", w, t2, t2), 0, 1)),
        lin(-HALF, P(ein("KLCD,KLBD,IJAC->IJAB", w, t2, t2), 2, 3)),
    )


def tr_002():
    for no, nv, seed in ((2, 3, 2001), (3, 3, 2002), (4, 4, 2003)):
        o, v = range(no), range(no, no + nv)
        numbers = Numbers(seed)
        h, g = numbers.hermitian(no + nv), antisymmetrized(numbers.chemist(no + nv))
        t1, t2 = numbers.singles(o, v), numbers.antisymmetric(o, v)
        size = f"{no} occupied, {nv} virtual"
        exact = residual_on_determinants(h, g, t1, t2, o, v)
        mine = spin_orbital(h, g, t1, t2, o, v)
        check(f"CC-EQ-007 energy, {size}", mine[0] == exact[0])
        check(f"CC-EQ-008 singles, {size}, {len(exact[1])} elements", mine[1] == exact[1])
        check(f"CC-EQ-009, 010 doubles, {size}, {len(exact[2])} elements", mine[2] == exact[2])
        f = fock(h, g, o)
        other = reference_energy(h, g, o) + energy_undressed(f, g, t1, t2, o, v)
        check(f"CC-EQ-011 = CC-EQ-007, {size}", other == mine[0])

        # CC-EQ-103 to 105 one by one
        hd, gd, fd = dressed(h, g, t1, range(no + nv), o)
        dressed_h = operator(
            [(reference_energy(hd, gd, o), [])]
            + normal_ordered(one_terms(fd) + two_terms(gd), set(o))
        )
        t = operator(t_terms(t2))
        ref = vacuum(o)
        first = commutator(dressed_h, t)
        states = dressed_h(ref), first(ref), lin(HALF, commutator(first, t)(ref))
        (d0,) = ref
        check(f"CC-EQ-103 energy, {size}", states[0].get(d0, 0) + states[1].get(d0, 0) == exact[0])
        level1 = lin(*(x for s in states[:2] for x in (1, project(s, o, v, 1))))
        check(f"CC-EQ-103 singles, {size}", level1 == exact[1] and not project(states[2], o, v, 1))
        parts = [project(s, o, v, 2) for s in states]
        check(f"CC-EQ-103 doubles, {size}", lin(1, parts[0], 1, parts[1], 1, parts[2]) == exact[2])
        linear = lin(
            1, P(ein("BC,IJAC->IJAB", cut(fd, v, v), t2), 2, 3),
            -1, P(ein("KJ,IKAB->IJAB", cut(fd, o, o), t2), 0, 1),
            HALF, ein("ABCD,IJCD->IJAB", cut(gd, v, v, v, v), t2),
            HALF, ein("KLIJ,KLAB->IJAB", cut(gd, o, o, o, o), t2),
            1, ring(cut(gd, o, v, v, o), t2),
        )
        check(f"CC-EQ-104 linear doubles, {size}", linear == parts[1])
        classes = quadratic_classes(g, t2, o, v)
        total = lin(*(x for c in classes for x in (1, c)))
        check(f"CC-EQ-105 quadratic doubles, {size}", total == parts[2])

    # CC-EQ-118
    x, y = C(2, 1), C(3, -4)
    o, v = range(2), range(2, 4)
    t2 = {h + a: sh * sa * x for h, sh in signed(o) for a, sa in signed(v)}
    g = {h + a: sh * sa * y for h, sh in signed(o) for a, sa in signed(v)}
    g.update({k[2:] + k[:2]: cc(value) for k, value in list(g.items())})
    classes = [c.get((0, 1, 2, 3), 0) for c in quadratic_classes(g, t2, o, v)]
    unit_ = y * x * x
    check("CC-EQ-118: the classes are 1, 2, -2, -2 times y x^2", classes == [unit_, 2 * unit_, -2 * unit_, -2 * unit_])
    t, w = operator(t_terms(t2)), operator(normal_ordered(two_terms(g), {0, 1}))
    ref = vacuum(o)
    double = project(lin(HALF, commutator(commutator(w, t), t)(ref)), o, v, 2)
    twt = project(t(w(t(ref))), o, v, 2)
    check(
        "CC-EQ-118: double commutator = - T2 V T2 = -y x^2",
        double[0, 1, 2, 3] == -unit_ and twt[0, 1, 2, 3] == unit_,
    )

    # Degree four, and CC-EQ-024: fifth difference zero, derivative = commutator
    o, v = range(3), range(3, 6)
    numbers = Numbers(2004, size=2)
    h, g = numbers.hermitian(6), antisymmetrized(numbers.chemist(6))
    t1, t2 = numbers.singles(o, v), numbers.antisymmetric(o, v)
    r1, r2 = numbers.singles(o, v), numbers.antisymmetric(o, v)
    line = {
        s: spin_orbital(h, g, lin(1, t1, s, r1), lin(1, t2, s, r2), o, v)[1:] for s in range(-2, 4)
    }
    for n in (0, 1):
        fifth = lin(*(x for s, c in zip(range(-2, 4), (-1, 5, -10, 10, -5, 1)) for x in (c, line[s][n])))
        fourth = lin(*(x for s, c in zip(range(-2, 3), (1, -4, 6, -4, 1)) for x in (c, line[s][n])))
        name = ("singles", "doubles")[n]
        check(f"degree of the {name} residual at most four", not fifth)
        if n:
            check("the doubles have degree four, not three", bool(fourth), "control")
        slope = lin(
            Fraction(1, 12), line[-2][n], Fraction(-8, 12), line[-1][n],
            Fraction(8, 12), line[1][n], Fraction(-1, 12), line[2][n],
        )
        t, r = operator(t_terms(t1) + t_terms(t2)), operator(t_terms(r1) + t_terms(r2))
        ref, ham = vacuum(o), operator(one_terms(h) + two_terms(g))

        def similar(state):
            return exponential(t, -1, ham(exponential(t, 1, state)))

        exact = project(commutator(similar, r)(ref), o, v, n + 1)
        check(f"CC-EQ-024: derivative of the {name} = <mu|[exp(-T)H exp(T), R]|0>", slope == exact)


# CCSD in spin blocks ----------------------------------------------------------


class Blocks:
    """Data of a model with two spins. Every spin orbital has its own number, so
    the four sets are disjoint and a sum over the set of the other spin finds no
    element. `full` are the occupied orbitals with the frozen ones."""

    def __init__(self, full, virtual, frozen=(0, 0)):
        self.full, self.virt = full, virtual
        self.occ = [list(full[s])[frozen[s] :] for s in (0, 1)]
        self.all = [[*full[s], *virtual[s]] for s in (0, 1)]

    def spin(self, p):
        return 0 if p in self.all[0] else 1

    def random(self, numbers):
        size = len(self.all[0]) + len(self.all[1])
        self.h = {k: v for k, v in numbers.hermitian(size).items() if self.spin(k[0]) == self.spin(k[1])}
        self.chem = {
            k: v
            for k, v in numbers.chemist(size).items()
            if self.spin(k[0]) == self.spin(k[1]) and self.spin(k[2]) == self.spin(k[3])
        }
        self.amplitudes(numbers)
        return self

    def allowed(self, key):
        """Holes and particles have the same number of beta spins."""
        n = len(key) // 2
        return sum(map(self.spin, key[:n])) == sum(map(self.spin, key[n:]))

    def amplitudes(self, numbers):
        occ, virt = sorted(self.occ[0] + self.occ[1]), sorted([*self.virt[0], *self.virt[1]])
        t1 = numbers.singles(occ, virt)
        self.t1 = {k: v for k, v in t1.items() if self.allowed(k)}
        self.t2 = numbers.antisymmetric(occ, virt, self.allowed)

    def o(self):
        return self.occ[0] + self.occ[1]

    def f(self):
        return [*self.full[0], *self.full[1]]

    def v(self):
        return [*self.virt[0], *self.virt[1]]

    def t2_block(self, s, t):
        """t_ij^ab,st: i, a of spin s; j, b of spin t"""
        return cut(self.t2, self.occ[s], self.occ[t], self.virt[s], self.virt[t])


def chem_cut(chem, sets):
    """Function (kinds, s, t) -> block of (pq|rs)^{st}, kinds such as "ovvv"."""

    def block(kinds, s, t):
        return cut(chem, *(sets[k][spin] for k, spin in zip(kinds, (s, s, t, t))))

    return block


def spin_dressed(m):
    """CC-EQ-005 for each spin: dressed h, (pq|rs) and f."""
    every = m.all[0] + m.all[1]
    x, y = dressing(m.t1, every)
    hd = ein("pm,mn,nq->pq", x, m.h, y)
    w = ein("pm,mnkl->pnkl", x, m.chem)
    w = ein("pnkl,nq->pqkl", w, y)
    w = ein("rk,pqkl->pqrl", x, w)
    w = ein("pqrl,ls->pqrs", w, y)
    fd = dict(hd)
    for s in (0, 1):
        for (p, q, k, l), value in w.items():
            if k == l and k in m.f() and p in m.all[s]:
                fd[p, q] = fd.get((p, q), 0) + value
        for (p, k, l, q), value in w.items():
            if k == l and k in m.full[s] and p in m.all[s] and q in m.all[s]:
                fd[p, q] = fd.get((p, q), 0) - value
    return hd, w, nonzero(fd)


def spin_intermediates(m, w, fd):
    """CC-EQ-013 and CC-EQ-014: dictionaries by the spin s"""
    sets = {"o": m.occ, "v": m.virt}
    d, u = chem_cut(w, sets), chem_cut(m.chem, sets)
    t = m.t2_block
    out = {"d": d, "u": u, "Fv": [], "Fo": [], "M": [], "N": [], "L": [], "W": []}
    for s in (0, 1):
        z = 1 - s
        out["Fv"].append(
            lin(
                1, cut(fd, m.virt[s], m.virt[s]),
                -1, ein("kcld,klbd->bc", u("ovov", s, 0), t(s, 0)),
                -1, ein("kcld,klbd->bc", u("ovov", s, 1), t(s, 1)),
            )
        )
        out["Fo"].append(
            lin(
                1, cut(fd, m.occ[s], m.occ[s]),
                1, ein("kcld,jlcd->kj", u("ovov", s, 0), t(s, 0)),
                1, ein("kcld,jlcd->kj", u("ovov", s, 1), t(s, 1)),
            )
        )
        same = u("ovov", s, s)
        out["M"].append(
            lin(
                1, d("ovvo", s, s),
                -1, perm(d("oovv", s, s), 0, 3, 2, 1),
                HALF, ein("kcld,jlbd->kcbj", lin(1, same, -1, swap(same, 1, 3)), t(s, s)),
                HALF, ein("kcld,jlbd->kcbj", u("ovov", s, z), t(s, z)),
            )
        )
        other = u("ovov", z, z)
        out["N"].append(
            lin(
                1, d("ovvo", z, s),
                HALF, ein("kcld,jlbd->kcbj", u("ovov", z, s), t(s, s)),
                HALF, ein("kcld,jlbd->kcbj", lin(1, other, -1, swap(other, 1, 3)), t(s, z)),
            )
        )
        out["L"].append(
            lin(-1, d("oovv", s, z), HALF, ein("kdlc,ildb->kibc", u("ovov", s, z), t(s, z)))
        )
        direct = perm(d("oooo", s, s), 0, 2, 1, 3)
        out["W"].append(
            lin(1, direct, -1, swap(direct, 2, 3), 1, ein("kcld,ijcd->klij", same, t(s, s)))
        )
    out["W"].append(
        lin(
            1, perm(d("oooo", 0, 1), 0, 2, 1, 3),
            1, ein("kcld,ijcd->klij", u("ovov", 0, 1), t(0, 1)),
        )
    )
    return out


def spin_block(m):
    """CC-EQ-011 (parts) and CC-EQ-015 to 017; keys (0,), (1,), (0,0), (1,1), (0,1)"""
    _, w, fd = spin_dressed(m)
    x = spin_intermediates(m, w, fd)
    d, t = x["d"], m.t2_block
    out = {}
    for s in (0, 1):
        z = 1 - s
        terms = [1, perm(cut(fd, m.virt[s], m.occ[s]), 1, 0)]
        for r in (0, 1):
            terms += [1, ein("kc,ikac->ia", cut(fd, m.occ[r], m.virt[r]), t(s, r))]
            terms += [1, ein("ackd,ikcd->ia", d("vvov", s, r), t(s, r))]
            terms += [-1, ein("kilc,klac->ia", d("ooov", s, r), t(s, r))]
        out[s,] = lin(*terms)
        direct = perm(d("vovo", s, s), 1, 3, 0, 2)
        rings = lin(
            1, ein("kcbj,ikac->ijab", x["M"][s], t(s, s)),
            1, ein("kcbj,ikac->ijab", x["N"][s], t(s, z)),
        )
        out[s, s] = lin(
            1, direct,
            -1, swap(direct, 0, 1),
            1, P(ein("bc,ijac->ijab", x["Fv"][s], t(s, s)), 2, 3),
            -1, P(ein("kj,ikab->ijab", x["Fo"][s], t(s, s)), 0, 1),
            1, ein("acbd,ijcd->ijab", d("vvvv", s, s), t(s, s)),
            HALF, ein("klij,klab->ijab", x["W"][s], t(s, s)),
            1, P(P(rings, 0, 1), 2, 3),
        )
    ab = t(0, 1)
    out[0, 1] = lin(
        1, perm(d("vovo", 0, 1), 1, 3, 0, 2),
        1, ein("bc,ijac->ijab", x["Fv"][1], ab),
        1, ein("ac,ijcb->ijab", x["Fv"][0], ab),
        -1, ein("kj,ikab->ijab", x["Fo"][1], ab),
        -1, ein("ki,kjab->ijab", x["Fo"][0], ab),
        1, ein("acbd,ijcd->ijab", d("vvvv", 0, 1), ab),
        1, ein("klij,klab->ijab", x["W"][2], ab),
        1, ein("kcbj,ikac->ijab", x["N"][1], t(0, 0)),
        1, ein("kcbj,ikac->ijab", x["M"][1], ab),
        1, ein("kcai,jkbc->ijab", x["N"][0], t(1, 1)),
        1, ein("kcai,kjcb->ijab", x["M"][0], ab),
        1, ein("kibc,kjac->ijab", x["L"][0], ab),
        1, ein("kjac,ikcb->ijab", x["L"][1], ab),
    )
    return out


def spin_energy_parts(m, f):
    """CC-EQ-011: E_S, E_SS, E_OS"""
    sets = {"o": m.occ, "v": m.virt}
    u = chem_cut(m.chem, sets)
    t1 = [cut(m.t1, m.occ[s], m.virt[s]) for s in (0, 1)]
    singles = sum(scalar(ein("ia,ia->", f, t1[s])) for s in (0, 1))
    same = 0
    for s in (0, 1):
        tau = lin(1, m.t2_block(s, s), 1, P(ein("ia,jb->ijab", t1[s], t1[s]), 2, 3))
        same += HALF * scalar(ein("iajb,ijab->", u("ovov", s, s), tau))
    tau = lin(1, m.t2_block(0, 1), 1, ein("ia,jb->ijab", t1[0], t1[1]))
    return singles, same, scalar(ein("iajb,ijab->", u("ovov", 0, 1), tau))


# CC-TR-003 --------------------------------------------------------------------


def tr_003():
    models = (
        ("sets 3 2 2 3", Blocks((range(3), range(5, 7)), (range(3, 5), range(7, 10))).random(Numbers(3005))),
        ("sets 2 1 2 3", Blocks((range(2), range(4, 5)), (range(2, 4), range(5, 8))).random(Numbers(3001))),
        ("sets 1 3 3 2", Blocks((range(1), range(4, 7)), (range(1, 4), range(7, 9))).random(Numbers(3002, size=2))),
        ("sets 3 0 2 2", Blocks((range(3), range(0)), (range(3, 5), range(5, 7))).random(Numbers(3003))),
        ("sets 2 2 0 3", Blocks((range(2), range(2, 4)), (range(0), range(4, 7))).random(Numbers(3004))),
    )
    for name, m in models:
        name = f"{name} (occupied, virtual)"
        g = antisymmetrized(m.chem)
        o, v = m.o(), m.v()
        energy, omega1, omega2 = spin_orbital(m.h, g, m.t1, m.t2, o, v)
        blocks = spin_block(m)
        for s, spin in enumerate(("alpha", "beta")):
            check(f"CC-EQ-015 {spin}, {name}", blocks[s,] == cut(omega1, m.occ[s], m.virt[s]))
        for s, t in ((0, 0), (1, 1), (0, 1)):
            want = cut(omega2, m.occ[s], m.occ[t], m.virt[s], m.virt[t])
            equation = "017" if s != t else "016"
            check(f"CC-EQ-{equation} spins {s}{t}, {name}, {len(want)} elements", blocks[s, t] == want)
        f = fock(m.h, g, o)
        parts = spin_energy_parts(m, f)
        check(f"CC-EQ-011 spin parts, {name}", sum(parts) + reference_energy(m.h, g, o) == energy)

    name, m = models[0]
    g, o, v = antisymmetrized(m.chem), m.o(), m.v()
    ok = perm(m.t2_block(1, 0), 1, 0, 3, 2) == m.t2_block(0, 1)
    for s, t in itertools.product((0, 1), repeat=2):
        block = m.t2_block(s, t)
        particles = cut(m.t2, m.occ[s], m.occ[t], m.virt[t], m.virt[s])
        holes = cut(m.t2, m.occ[t], m.occ[s], m.virt[s], m.virt[t])
        ok &= bool(block)
        ok &= particles == lin(-1, swap(block, 2, 3)) and holes == lin(-1, swap(block, 0, 1))
    check("CC-EQ-012: order of the amplitude indices", ok)
    _, gd, fd = dressed(m.h, g, m.t1, o + v, o)
    f_bc, f_kj, w_klij, w_kbcj = intermediates(g, gd, fd, m.t2, o, v)
    _, w, fs = spin_dressed(m)
    check("dressed spin Fock matrices", fs == fd)
    x = spin_intermediates(m, w, fs)
    check("CC-EQ-013", all(
        x["Fv"][s] == cut(f_bc, m.virt[s], m.virt[s]) and x["Fo"][s] == cut(f_kj, m.occ[s], m.occ[s])
        for s in (0, 1)
    ))
    pairs = ((0, 0), (1, 1), (0, 1))
    check("CC-EQ-106, W_klij in the three spin cases", all(
        x["W"][n] == cut(w_klij, m.occ[s], m.occ[t], m.occ[s], m.occ[t]) for n, (s, t) in enumerate(pairs)
    ))
    for s in (0, 1):
        z = 1 - s
        # W_KBCJ has the places k, b, c, j
        check(f"CC-EQ-014 M, spin {s}", perm(x["M"][s], 0, 2, 1, 3) == cut(w_kbcj, m.occ[s], m.virt[s], m.virt[s], m.occ[s]))
        check(f"CC-EQ-014 N, spin {s}", perm(x["N"][s], 0, 2, 1, 3) == cut(w_kbcj, m.occ[z], m.virt[s], m.virt[z], m.occ[s]))
        check(f"CC-EQ-117 L, spin {s}", perm(x["L"][s], 0, 2, 3, 1) == cut(w_kbcj, m.occ[s], m.virt[z], m.virt[z], m.occ[s]))
        rest = cut(w_kbcj, m.occ[s], m.virt[z], m.virt[s], m.occ[s])
        check(f"other spins of W_KBCJ vanish, case {s}", not rest)

    # CC-EQ-116, the six rows of the table and the spins not listed
    ext = m.occ[0], m.occ[1], m.virt[0], m.virt[1]
    ab = m.t2_block(0, 1)
    terms = {
        1: ("KBCJ,IKAC->IJAB", 1), 2: ("KBCI,JKAC->IJAB", -1),
        3: ("KACJ,IKBC->IJAB", -1), 4: ("KACI,JKBC->IJAB", 1),
    }
    rows = {
        (1, 0, 0): ein("kcbj,ikac->ijab", x["N"][1], m.t2_block(0, 0)),
        (1, 1, 1): ein("kcbj,ikac->ijab", x["M"][1], ab),
        (2, 0, 1): ein("kibc,kjac->ijab", x["L"][0], ab),
        (3, 1, 0): ein("kjac,ikcb->ijab", x["L"][1], ab),
        (4, 1, 1): ein("kcai,jkbc->ijab", x["N"][0], m.t2_block(1, 1)),
        (4, 0, 0): ein("kcai,kjcb->ijab", x["M"][0], ab),
    }
    absent, total = True, {}
    for n, (spec, sign) in terms.items():
        for sk, sc in itertools.product((0, 1), repeat=2):
            part = cut(w_kbcj, m.occ[sk], v, m.virt[sc], o)
            value = lin(sign, cut(ein(spec, part, m.t2), *ext))
            total = lin(1, total, 1, value)
            if (n, sk, sc) in rows:
                row = rows[n, sk, sc]
                check(f"CC-EQ-116 table, term ({n}), spins {sk}{sc}", value == row and bool(row))
            else:
                absent &= not value
    check("CC-EQ-116: the ten spin cases not listed vanish", absent)
    check("CC-EQ-116: the sum is the alpha beta ring term", total == cut(ring(w_kbcj, m.t2), *ext))


# CC-TR-004 --------------------------------------------------------------------


def closed_dressed(h, chem, t1, n, o):
    """Dressed h and (pq|rs) of spatial orbitals, and F of the section."""
    x, y = dressing(t1, range(n))
    hd = ein("pm,mn,nq->pq", x, h, y)
    w = ein("pm,mnkl->pnkl", x, chem)
    w = ein("rk,pqkl->pqrl", x, ein("pnkl,nq->pqkl", w, y))
    w = ein("pqrl,ls->pqrs", w, y)
    f = dict(hd)
    for (p, q, r, s), value in w.items():
        if r == s and r in o:
            f[p, q] = f.get((p, q), 0) + 2 * value
        if q == r and q in o:
            f[p, s] = f.get((p, s), 0) - value
    return hd, w, nonzero(f)


def with_exchange(t):
    """2 t_ij^ab - t_ij^ba"""
    return lin(2, t, -1, swap(t, 2, 3))


def closed_intermediates(chem, w, f, t2, o, v):
    """CC-EQ-021"""
    ovov, u = cut(chem, o, v, o, v), with_exchange(t2)
    lbar = lin(2, ovov, -1, swap(ovov, 1, 3))
    f_bc = lin(1, cut(f, v, v), -1, ein("klbd,kcld->bc", u, ovov))
    f_kj = lin(1, cut(f, o, o), 1, ein("jlcd,kcld->kj", u, ovov))
    c_kiac = lin(1, cut(w, o, o, v, v), -HALF, ein("liad,kdlc->kiac", t2, ovov))
    d_aikc = lin(
        2, cut(w, v, o, o, v),
        -1, perm(cut(w, o, o, v, v), 2, 1, 0, 3),
        HALF, ein("ilad,ldkc->aikc", u, lbar),
    )
    return f_bc, f_kj, c_kiac, d_aikc


def closed_shell(h, chem, t1, t2, o, v):
    """CC-EQ-018 (first form), 019, 020"""
    hd, w, f = closed_dressed(h, chem, t1, len(o) + len(v), o)
    ovov, u = cut(chem, o, v, o, v), with_exchange(t2)
    energy = trace(cut(hd, o, o)) + trace(cut(f, o, o)) + scalar(ein("kcld,klcd->", ovov, u))
    omega1 = lin(
        1, perm(cut(f, v, o), 1, 0),
        1, ein("kc,ikac->ia", cut(f, o, v), u),
        1, ein("ackd,ikcd->ia", cut(w, v, v, o, v), u),
        -1, ein("kilc,klac->ia", cut(w, o, o, o, v), u),
    )
    f_bc, f_kj, c, d = closed_intermediates(chem, w, f, t2, o, v)
    lam = lin(
        1, ein("ijac,bc->ijab", t2, f_bc),
        -1, ein("ikab,kj->ijab", t2, f_kj),
        -HALF, ein("kjbc,kiac->ijab", t2, c),
        -1, ein("kibc,kjac->ijab", t2, c),
        HALF, ein("jkbc,aikc->ijab", u, d),
    )
    holes = lin(1, perm(cut(w, o, o, o, o), 0, 2, 1, 3), 1, ein("kcld,ijcd->klij", ovov, t2))
    omega2 = lin(
        1, perm(cut(w, v, o, v, o), 1, 3, 0, 2),
        1, ein("acbd,ijcd->ijab", cut(w, v, v, v, v), t2),
        1, ein("klij,klab->ijab", holes, t2),
        1, lam,
        1, perm(lam, 1, 0, 3, 2),
    )
    return energy, omega1, omega2


def closed_model(no, nv, seed, size=3):
    """Real h, (pq|rs), t_i^a and t_ij^ab = t_ji^ba"""
    o, v = range(no), range(no, no + nv)
    numbers = Numbers(seed, False, size)
    h, chem = numbers.hermitian(no + nv), numbers.chemist(no + nv)
    t2 = {}
    for i, j, a, b in itertools.product(o, o, v, v):
        if (i, j, a, b) not in t2:
            t2[i, j, a, b] = t2[j, i, b, a] = numbers()
    return h, chem, numbers.singles(o, v), nonzero(t2), o, v


def both_spins(h, chem, t1, t2, o, v):
    """The same model with separate numbers for the beta orbitals"""
    n = len(o) + len(v)

    def copies(t, shifts):
        return {
            tuple(p + x for p, x in zip(k, shift)): value
            for shift in shifts
            for k, value in t.items()
        }

    m = Blocks((o, range(n, n + len(o))), (v, range(n + len(o), 2 * n)))
    m.h, m.t1 = copies(h, ((0, 0), (n, n))), copies(t1, ((0, 0), (n, n)))
    m.chem = copies(chem, ((0, 0, 0, 0), (n, n, n, n), (0, 0, n, n), (n, n, 0, 0)))
    same = lin(1, t2, -1, swap(t2, 2, 3))
    m.t2 = lin(
        1, copies(same, ((0, 0, 0, 0), (n, n, n, n))),
        1, copies(t2, ((0, n, 0, n), (n, 0, n, 0))),
        -1, copies(swap(t2, 2, 3), ((0, n, n, 0), (n, 0, 0, n))),
    )
    return m


def shifted(t, *shift):
    return {tuple(p + x for p, x in zip(k, shift)): value for k, value in t.items()}


def tr_004():
    for no, nv, seed in ((2, 2, 4001), (2, 3, 4002), (3, 2, 4003), (1, 3, 4004)):
        h, chem, t1, t2, o, v = closed_model(no, nv, seed)
        size, n = f"{no} occupied, {nv} virtual", no + nv
        energy, omega1, omega2 = closed_shell(h, chem, t1, t2, o, v)
        m = both_spins(h, chem, t1, t2, o, v)
        blocks, g = spin_block(m), antisymmetrized(m.chem)
        full = spin_orbital(m.h, g, m.t1, m.t2, m.o(), m.v())[0]
        check(f"CC-EQ-018 first form, {size}", energy == full)
        reference = reference_energy(m.h, g, m.o())
        f = cut(fock(m.h, g, m.o()), range(n), range(n))
        tau = lin(1, t2, 1, ein("ia,jb->ijab", t1, t1))
        second = 2 * scalar(ein("ia,ia->", f, t1))
        second += scalar(ein("iajb,ijab->", chem, with_exchange(tau)))
        check(f"CC-EQ-018 second form, {size}", second + reference == full)
        check(f"CC-EQ-019, {size}", omega1 == blocks[0,] and shifted(omega1, n, n) == blocks[1,])
        check(f"CC-EQ-020, 021, {size}, {len(omega2)} elements", shifted(omega2, 0, n, 0, n) == blocks[0, 1])
        same = lin(1, omega2, -1, swap(omega2, 2, 3))
        check(
            f"spin structure t_ss = t - t' kept by the residual, {size}",
            same == blocks[0, 0] and shifted(same, n, n, n, n) == blocks[1, 1],
        )
        unique = sum(norm2(blocks[s,]) for s in (0, 1)) + norm2(blocks[0, 1])
        for s in (0, 1):
            unique += norm2({k: x for k, x in blocks[s, s].items() if k[0] < k[1] and k[2] < k[3]})
        whole = spin_orbital(m.h, g, m.t1, m.t2, m.o(), m.v())
        closed = 2 * norm2(omega1) + scalar(ein("ijab,ijab->", omega2, with_exchange(omega2)))
        check(f"CC-EQ-022 three forms, {size}", norm2(whole[1]) + QUARTER * norm2(whole[2]) == unique == closed)
        if no > 1 and nv > 1:
            check(f"t_ij^ab is not symmetric in a, b, {size}", t2 != swap(t2, 2, 3), "control")

    # CC-EQ-107 for dressed blocks without any relation but particle exchange
    _, chem, _, t2, o, v = closed_model(2, 3, 4005)
    numbers = Numbers(4006, False)
    w = {k: numbers() for k in itertools.product(range(5), repeat=4)}
    w = nonzero(lin(1, w, 1, perm(w, 2, 3, 0, 1)))
    empty = both_spins({}, chem, {}, t2, o, v)
    spin_w = both_spins({}, w, {}, t2, o, v).chem
    x = spin_intermediates(empty, spin_w, {})
    _, _, c, d = closed_intermediates(chem, w, {}, t2, o, v)
    # M, N have the places k c b j; L and C the places k i b c; D has b j k c
    big_m, big_n, big_l = x["M"][0], shifted(x["N"][0], -5, -5, 0, 0), shifted(x["L"][0], 0, 0, -5, -5)
    c_at = perm(c, 0, 3, 2, 1)
    check("CC-EQ-107: L = -C", big_l == lin(-1, c))
    check("CC-EQ-107: M = N - C", big_m == lin(1, big_n, -1, c_at))
    check("CC-EQ-107: N = (D + C)/2", big_n == lin(HALF, perm(d, 2, 3, 0, 1), HALF, c_at))


# CC-TR-005 --------------------------------------------------------------------


def rotated(t, matrices):
    """One factor for each index; matrices[n] has the places old, new."""
    names, out = "PQRS"[: len(matrices)], "pqrs"
    for n, u in enumerate(matrices):
        target = names[:n] + out[n] + names[n + 1 :]
        t = ein(f"{names},{names[n]}{out[n]}->{target}", t, u)
        names = target
    return t


def block_unitary(numbers, *sets):
    """Unitary, no element between the sets"""
    out = {}
    for s in sets:
        s = list(s)
        out.update({(s[p], s[q]): value for (p, q), value in rational_unitary(len(s), numbers).items()})
    return out


def tr_005():
    o, v = range(3), range(3, 6)
    numbers = Numbers(5001)
    h, g = numbers.hermitian(6), antisymmetrized(numbers.chemist(6))
    t1, t2 = numbers.singles(o, v), numbers.antisymmetric(o, v)
    u = block_unitary(numbers, o, v)
    check("the rotation is unitary", ein("mp,mq->pq", star(u), u) == unit(range(6)))
    # An occupied index of t is that of an annihilation operator: V; virtual: U*
    single, double = [u, star(u)], [u, u, star(u), star(u)]
    h2, g2 = rotated(h, [star(u), u]), rotated(g, [star(u), star(u), u, u])
    before = spin_orbital(h, g, t1, t2, o, v)
    after = spin_orbital(h2, g2, rotated(t1, single), rotated(t2, double), o, v)
    check("CC-EQ-108: energy", before[0] == after[0])
    check("CC-EQ-108: singles residual", rotated(before[1], single) == after[1])
    check("CC-EQ-108: doubles residual", rotated(before[2], double) == after[2])
    norms = [norm2(x[1]) + QUARTER * norm2(x[2]) for x in (before, after)]
    check("CC-EQ-022: norm unchanged", norms[0] == norms[1])
    wrong = spin_orbital(h2, g2, rotated(t1, [star(u), u]), rotated(t2, double), o, v)
    check("rotation of the singles with the conjugate matrix", wrong[0] != before[0], "control")

    # CC-EQ-025. All orbitals of both spins from one common spatial basis.
    nuclear = 7
    base_h, base_v = numbers.hermitian(4), numbers.chemist(4)
    for same_core in (True, False):
        c = [unit(range(4)), unit(range(4)) if same_core else rational_unitary(4, numbers)]
        m = Blocks((range(3), range(4, 6)), (range(3, 4), range(6, 8)), (1, 1))
        m.h, m.chem = {}, {}
        for s in (0, 1):
            part = ein("mp,mn,nq->pq", star(c[s]), base_h, c[s])
            m.h.update(shifted(part, 4 * s, 4 * s))
            for t in (0, 1):
                part = transform(base_v, c[s], c[s], c[t], c[t])
                m.chem.update(shifted(part, 4 * s, 4 * s, 4 * t, 4 * t))
        m.amplitudes(numbers)
        name = "equal cores" if same_core else "different cores"
        g, core = antisymmetrized(m.chem), [0, 4]
        active = m.o() + m.v()
        folded = dict(m.h)
        for (p, k, q, l), value in g.items():
            if k == l and k in core:
                folded[p, q] = folded.get((p, q), 0) + value
        constant = nuclear + reference_energy(m.h, g, core)
        folded = cut(folded, active, active)
        small_g = cut(g, *[active] * 4)
        full = spin_orbital(m.h, g, m.t1, m.t2, m.f(), m.v())
        fold = spin_orbital(folded, small_g, m.t1, m.t2, m.o(), m.v())
        check(f"CC-EQ-025, {name}: energy", full[0] + nuclear == fold[0] + constant)
        check(f"CC-EQ-025, {name}: active singles", cut(full[1], m.o(), m.v()) == fold[1])
        check(
            f"CC-EQ-025, {name}: active doubles",
            cut(full[2], m.o(), m.o(), m.v(), m.v()) == fold[2],
        )
        check(f"{name}: residuals with a frozen index do not vanish", full[1] != fold[1], "control")
        exact = residual_on_determinants(m.h, g, m.t1, m.t2, m.f(), m.v())
        check(f"{name}: the equations with all orbitals on determinants", full == exact)
        blocks = spin_block(m)
        check(
            f"spin blocks with all occupied orbitals in the traces, {name}",
            all(blocks[s,] == cut(fold[1], m.occ[s], m.virt[s]) for s in (0, 1))
            and all(
                blocks[s, t] == cut(fold[2], m.occ[s], m.occ[t], m.virt[s], m.virt[t])
                for s, t in ((0, 0), (1, 1), (0, 1))
            ),
        )
        # Folded operators in the common basis. The active parts alone do not
        # show the difference, so the orbitals of both spins are taken back.
        operators = []
        for s in (0, 1):
            whole = {k: value for k, value in m.h.items() if m.spin(k[0]) == s}
            for (p, k, q, l), value in g.items():
                if k == l and k in core and m.spin(p) == s:
                    whole[p, q] = whole.get((p, q), 0) + value
            whole = shifted(whole, -4 * s, -4 * s)
            operators.append(ein("mp,pq,nq->mn", c[s], whole, star(c[s])))
        if same_core:
            check("equal cores: one folded operator for both spins", operators[0] == operators[1])
        else:
            check("different cores: one folded operator for both spins", operators[0] != operators[1], "control")

    # CC-EQ-027: Fock matrix diagonal in the classes after the full rotation
    levels = {(p, p): value for p, value in enumerate((-9, -7, -4, 2, 3, 8))}
    u = block_unitary(numbers, o, v)
    f = rotated(levels, [u_star := star(u), u])
    couple = Numbers(5002)
    for i, a in itertools.product(o, v):
        f[i, a] = couple()
        f[a, i] = cc(f[i, a])
    g = antisymmetrized(couple.chemist(6))
    h = lin(1, f, -1, fock({}, g, o))
    check("f with chosen blocks", fock(h, g, o) == nonzero(f) and bool(cut(f, [0], [1, 2])))
    back = {(q, p): value for (p, q), value in u_star.items()}
    h2, g2 = rotated(h, [star(back), back]), rotated(g, [star(back), star(back), back, back])
    f2 = fock(h2, g2, o)
    check(
        "CC-EQ-027: diagonal classes, first occupied orbital decoupled from the others",
        lin(1, cut(f2, o, o), 1, cut(f2, v, v)) == levels and bool(cut(f2, o, v)),
    )
    t1, t2 = couple.singles(o, v), couple.antisymmetric(o, v)
    left = spin_orbital(h, g, t1, t2, o, v)[0]
    t1b, t2b = rotated(t1, [back, star(back)]), rotated(t2, [back, back, star(back), star(back)])
    check("CC-EQ-027: the energy does not change", left == spin_orbital(h2, g2, t1b, t2b, o, v)[0])


# CC-TR-006 --------------------------------------------------------------------


def tr_006():
    n, closed, opened = 5, (0, 1), (2,)
    virtual = (3, 4)
    numbers = Numbers(6001)
    h, chem = numbers.hermitian(n), numbers.chemist(n)
    occupied = ((*closed, *opened), closed)
    focks = []
    for s in (0, 1):
        f = dict(h)
        for (p, q, r, t), value in chem.items():
            if r == t:
                f[p, q] = f.get((p, q), 0) + sum(r in occupied[x] for x in (0, 1)) * value
            if q == r and q in occupied[s]:
                f[p, t] = f.get((p, t), 0) - value
        focks.append(nonzero(f))

    def energy(coefficients):
        """Determinant energy polynomial, occupied columns [mu, i], not normalized
        and not orthogonal beyond first order in the angle"""
        total, direct = 0, {}
        for s in (0, 1):
            c = {k: value for k, value in coefficients.items() if k[1] in occupied[s]}
            density = ein("mi,ni->mn", star(c), c)
            total += scalar(ein("mn,mn->", h, density))
            total += -HALF * scalar(ein("mnkl,ml,kn->", chem, density, density))
            direct = lin(1, direct, 1, density)
        return total + HALF * scalar(ein("mnkl,mn,kl->", chem, direct, direct))

    def derivative(p, q, factor_p, factor_q):
        values = {}
        for x in (-2, -1, 1, 2):
            c = unit(range(n))
            c[q, p], c[p, q] = factor_p * x, factor_q * x
            values[x] = energy(c)
        # The energy is a polynomial of degree four in the angle
        return Fraction(1, 12) * (values[-2] - 8 * values[-1] + 8 * values[1] - values[2])

    alpha, beta = focks
    for name, rows, columns, f in (
        ("closed-open", closed, opened, beta),
        ("open-virtual", opened, virtual, alpha),
        ("closed-virtual", closed, virtual, lin(1, alpha, 1, beta)),
    ):
        pairs = [(p, q) for p in rows for q in columns]
        ok = all(derivative(p, q, 1, -1) == 2 * real(f.get((p, q), 0)) for p, q in pairs)
        check(f"CC-EQ-109 {name}, {len(pairs)} real rotations", ok and any(real(f.get(k, 0)) for k in pairs))
        ok = all(derivative(p, q, I, I) == -2 * imag(f.get((p, q), 0)) for p, q in pairs)
        check(f"CC-EQ-119 {name}, {len(pairs)} imaginary rotations", ok and any(imag(f.get(k, 0)) for k in pairs))
    for name, pairs in (("closed", [(0, 1)]), ("virtual", [(3, 4)])):
        ok = all(derivative(p, q, 1, -1) == 0 and derivative(p, q, I, I) == 0 for p, q in pairs)
        check(f"rotations inside the {name} class do not change the energy", ok)
    exchange = {}
    for (p, k, m, q), value in chem.items():
        if k == m and k in opened:
            exchange[p, q] = exchange.get((p, q), 0) + value
    check("f_alpha - f_beta = -K[P_open]", lin(1, alpha, -1, beta) == lin(-1, exchange))
    # CC-EQ-026: subtract the gradient from h; both Fock matrices change alike in
    # cv, and co and ov are changed separately only through an operator per class.
    shift = {}
    for p, q in itertools.product(closed, virtual):
        shift[p, q] = HALF * (alpha.get((p, q), 0) + beta.get((p, q), 0))
    for p, q in itertools.product(closed, opened):
        shift[p, q] = beta.get((p, q), 0)
    for p, q in itertools.product(opened, virtual):
        shift[p, q] = alpha.get((p, q), 0)
    shift.update({(q, p): cc(value) for (p, q), value in list(shift.items())})
    h = lin(1, h, -1, shift)
    alpha, beta = lin(1, alpha, -1, shift), lin(1, beta, -1, shift)
    outer = [(p, q) for a, b in ((closed, opened), (opened, virtual), (closed, virtual)) for p in a for q in b]
    ok = all(derivative(p, q, 1, -1) == 0 and derivative(p, q, I, I) == 0 for p, q in outer)
    check("a model with the conditions CC-EQ-026 is stationary in all rotations", ok)
    cv = cut(alpha, closed, virtual)
    check("CC-EQ-026: f_alpha,cv = -f_beta,cv, not zero", bool(cv) and cv == lin(-1, cut(beta, closed, virtual)))


# Perturbative triples ---------------------------------------------------------


def triples_terms(f, g, t1, t2, o, v):
    """p_IA, h_IA, u_IA of CC-EQ-122 (u in its two parts), places I J K A B C"""
    return (
        ein("JKAD,BCDI->IJKABC", t2, cut(g, v, v, v, o)),
        lin(-1, ein("ILBC,LAJK->IJKABC", t2, cut(g, o, v, o, o))),
        ein("IA,BCJK->IJKABC", t1, cut(g, v, v, o, o)),
        ein("AI,JKBC->IJKABC", cut(f, v, o), t2),
    )


def nine(t):
    """P(I/JK) P(A/BC)"""
    return P3(P3(t, 0, 1, 2), 3, 4, 5)


def numerators(f, g, t1, t2, o, v):
    """CC-EQ-028"""
    p, h, us, uf = triples_terms(f, g, t1, t2, o, v)
    return nine(lin(1, p, 1, h)), nine(us), nine(uf)


def denominator(f, key):
    n = len(key) // 2
    diagonal = [f.get((p, p), 0) for p in key]
    return real(sum(diagonal[:n], 0) - sum(diagonal[n:], 0))


def divided(t, f):
    return {k: value * (Fraction(1) / denominator(f, k)) for k, value in t.items()}


def dot(a, b):
    """sum conj(a) b"""
    return sum((cc(value) * b[k] for k, value in a.items() if k in b), 0)


def fock_action(f, t3, o, v):
    """Right-hand side of CC-EQ-030"""
    foo, fvv = cut(f, o, o), cut(f, v, v)
    return lin(
        1, ein("LI,LJKABC->IJKABC", foo, t3),
        1, ein("LJ,ILKABC->IJKABC", foo, t3),
        1, ein("LK,IJLABC->IJKABC", foo, t3),
        -1, ein("AD,IJKDBC->IJKABC", fvv, t3),
        -1, ein("BD,IJKADC->IJKABC", fvv, t3),
        -1, ein("CD,IJKABD->IJKABC", fvv, t3),
    )


def choose_fock(m, levels, numbers):
    """Replaces h so that f is diagonal in the classes with f_ia random"""
    f = dict(levels)
    for s in (0, 1):
        for i, a in itertools.product(m.full[s], m.virt[s]):
            f[i, a] = numbers() or 1
            f[a, i] = cc(f[i, a])
    m.h = lin(1, f, -1, fock({}, antisymmetrized(m.chem), m.f()))
    return nonzero(f)


def mixed_w(m, f, s):
    """CC-EQ-031: i, j, a, b of spin s, k, c of the other; places i j k a b c.
    Returns W and U."""
    z = 1 - s
    sets = {"o": m.occ, "v": m.virt}
    u, tss, tsz = chem_cut(m.chem, sets), m.t2_block(s, s), m.t2_block(s, z)
    one = [cut(m.t1, m.occ[x], m.virt[x]) for x in (s, z)]
    fvo = [cut(f, m.virt[x], m.occ[x]) for x in (s, z)]

    def pij(t):
        return P(t, 0, 1)

    def pab(t):
        return P(t, 3, 4)

    vvvo, voov = u("vvvo", s, s), u("oovo", s, s)
    vv_exchange = lin(1, vvvo, -1, swap(vvvo, 0, 2))  # (ad|bj) - (bd|aj)
    oo_exchange = lin(1, voov, -1, swap(voov, 1, 3))  # (li|bj) - (lj|bi)
    vovo = u("vovo", s, s)
    w = lin(
        1, pab(ein("ijad,bdck->ijkabc", tss, u("vvvo", s, z))),
        1, pij(pab(ein("ikad,bjcd->ijkabc", tsz, u("vovv", s, z)))),
        1, pij(ein("ikdc,adbj->ijkabc", tsz, vv_exchange)),
        -1, pij(ein("ilab,ljck->ijkabc", tss, u("oovo", s, z))),
        -1, pij(pab(ein("ilac,bjlk->ijkabc", tsz, u("vooo", s, z)))),
        -1, pab(ein("lkac,libj->ijkabc", tsz, oo_exchange)),
    )
    disconnected = lin(
        1, pij(pab(ein("ia,bjck->ijkabc", one[0], u("vovo", s, z)))),
        1, pij(pab(ein("ai,jkbc->ijkabc", fvo[0], tsz))),
        1, ein("kc,aibj->ijkabc", one[1], lin(1, vovo, -1, swap(vovo, 1, 3))),
        1, ein("ck,ijab->ijkabc", fvo[1], tss),
    )
    return w, disconnected


def table_of_choices(m, f, s):
    """The table of CC-EQ-122: {(H, P): (particle, hole, disconnected)}"""
    z = 1 - s
    u = chem_cut(m.chem, {"o": m.occ, "v": m.virt})
    tss, tsz = m.t2_block(s, s), m.t2_block(s, z)
    t1s, t1z = cut(m.t1, m.occ[s], m.virt[s]), cut(m.t1, m.occ[z], m.virt[z])
    fs, fz = cut(f, m.virt[s], m.occ[s]), cut(f, m.virt[z], m.occ[z])

    def e(sign, spec, *tensors):
        return lin(sign, ein(spec + "->ijkabc", *tensors))

    vocv, volk = u("vovv", s, z), u("vooo", s, z)
    vdvo, vdck = u("vvvo", s, s), u("vvvo", s, z)
    ooo, oock, vovo, vock = u("oovo", s, s), u("oovo", s, z), u("vovo", s, s), u("vovo", s, z)
    return {
        "ia": (
            e(-1, "jkad,bicd", tsz, vocv), e(1, "ilbc,ajlk", tsz, volk),
            lin(1, e(1, "ia,bjck", t1s, vock), 1, e(1, "ai,jkbc", fs, tsz)),
        ),
        "ib": (
            e(1, "jkbd,aicd", tsz, vocv), e(-1, "ilac,bjlk", tsz, volk),
            lin(1, e(-1, "ib,ajck", t1s, vock), 1, e(-1, "bi,jkac", fs, tsz)),
        ),
        "ic": (
            lin(1, e(1, "jkdc,bdai", tsz, vdvo), 1, e(-1, "jkdc,adbi", tsz, vdvo)),
            e(-1, "ilab,ljck", tss, oock), {},
        ),
        "ja": (
            e(1, "ikad,bjcd", tsz, vocv), e(-1, "jlbc,ailk", tsz, volk),
            lin(1, e(-1, "ja,bick", t1s, vock), 1, e(-1, "aj,ikbc", fs, tsz)),
        ),
        "jb": (
            e(-1, "ikbd,ajcd", tsz, vocv), e(1, "jlac,bilk", tsz, volk),
            lin(1, e(1, "jb,aick", t1s, vock), 1, e(1, "bj,ikac", fs, tsz)),
        ),
        "jc": (
            lin(1, e(1, "ikdc,adbj", tsz, vdvo), 1, e(-1, "ikdc,bdaj", tsz, vdvo)),
            e(1, "jlab,lick", tss, oock), {},
        ),
        "ka": (
            e(1, "ijad,bdck", tss, vdck),
            lin(1, e(1, "lkbc,liaj", tsz, ooo), 1, e(-1, "lkbc,ljai", tsz, ooo)), {},
        ),
        "kb": (
            e(-1, "ijbd,adck", tss, vdck),
            lin(1, e(-1, "lkac,libj", tsz, ooo), 1, e(1, "lkac,ljbi", tsz, ooo)), {},
        ),
        "kc": (
            {}, {},
            lin(1, e(1, "kc,aibj", t1z, vovo), 1, e(-1, "kc,ajbi", t1z, vovo), 1, e(1, "ck,ijab", fz, tss)),
        ),
    }


# CC-TR-007 --------------------------------------------------------------------


def tr_007():
    # Spin orbitals without a spin structure, f not diagonal
    o, v = range(4), range(4, 8)
    numbers = Numbers(7001, size=2)
    h, g = numbers.hermitian(8), antisymmetrized(numbers.chemist(8))
    f = fock(h, g, o)
    t1, t2 = numbers.singles(o, v), numbers.antisymmetric(o, v)
    ref = vacuum(o)
    big_t1, big_t2 = operator(t_terms(t1)), operator(t_terms(t2))
    potential = operator(normal_ordered(two_terms(g), set(o)))
    w, us, uf = numerators(f, g, t1, t2, o, v)
    exact = project(commutator(potential, big_t2)(ref), o, v, 3)
    check(f"CC-EQ-110: W = <3|[V, T2]|0>, 4 occupied, 4 virtual, {len(exact)} elements", w == exact)
    unlinked = project(big_t2(potential(ref)), o, v, 3)
    check("T2 V|0> has no triples, so the commutator is V T2|0> here", not unlinked)
    t3 = numbers.antisymmetric(o, v, n=3)
    big_t3 = operator(t_terms(t3))
    ket = big_t3(ref)
    lowering = operator(one_terms(cut(f, o, v)))
    a, b = big_t2(ref), big_t1(ref)
    small = Fraction(1, 36)
    check("CC-EQ-112: <T2|V|T3> = 1/36 sum W* t3", inner(a, potential(ket)) == small * dot(w, t3))
    form = QUARTER * scalar(ein("IA,JKBC,IJKABC->", star(t1), cut(g, o, o, v, v), t3))
    check("CC-EQ-112: <T1|V|T3>", inner(b, potential(ket)) == form == small * dot(us, t3))
    form = QUARTER * scalar(ein("IA,JKBC,IJKABC->", cut(f, o, v), star(t2), t3))
    check("CC-EQ-112: <T2|F_ov|T3>", inner(a, lowering(ket)) == form == small * dot(uf, t3))
    check("U is not zero in either part", bool(us) and bool(uf), "control")
    inside = lin(1, cut(f, o, o), 1, cut(f, v, v))
    act = operator(normal_ordered(one_terms(inside), set(o)))
    exact = project(commutator(act, big_t3)(ref), o, v, 3)
    check("CC-EQ-030: the left side is -<3|[F_class, T3]|0>, f not diagonal", fock_action(f, t3, o, v) == lin(-1, exact))
    check("f is not diagonal inside the classes", any(p != q for p, q in inside), "control")

    # Rotation of diagonal f: CC-EQ-030 against CC-EQ-029
    levels = {(p, p): e for p, e in enumerate((-11, -8, -5, -3, 2, 3, 6, 9))}
    for i, a in itertools.product(o, v):
        levels[i, a] = numbers()
        levels[a, i] = cc(levels[i, a])
    f = nonzero(levels)
    w, us, uf = numerators(f, g, t1, t2, o, v)
    total = lin(1, w, 1, us, 1, uf)
    t3 = divided(w, f)
    check("CC-EQ-030 for diagonal classes: t3 = W / denominator", fock_action(f, t3, o, v) == w)
    energy = small * dot(total, t3)
    u = block_unitary(numbers, o, v)
    single, double = [u, star(u)], [u, u, star(u), star(u)]
    f2, g2 = rotated(f, [star(u), u]), rotated(g, [star(u), star(u), u, u])
    turned = numerators(f2, g2, rotated(t1, single), rotated(t2, double), o, v)
    t3b = t3
    for place in range(6):
        names = "IJKABC"
        out = names[:place] + "x" + names[place + 1 :]
        t3b = ein(f"{names},{names[place]}x->{out}", t3b, u if place < 3 else star(u))
    check("CC-EQ-030: the rotated t3 solves the equations with the rotated f", fock_action(f2, t3b, o, v) == turned[0])
    second = small * dot(lin(1, turned[0], 1, turned[1], 1, turned[2]), t3b)
    check("CC-EQ-030: the energy is the same in rotated orbitals", second == energy)
    shortcut = small * dot(lin(1, turned[0], 1, turned[1], 1, turned[2]), divided(turned[0], f2))
    check("diagonal denominators in the rotated orbitals", shortcut != energy, "control")

    # Spin blocks
    m = Blocks((range(3), range(5, 7)), (range(3, 5), range(7, 10))).random(Numbers(7002, size=2))
    spectrum = {(p, p): e for p, e in enumerate((-9, -7, -4, 2, 5, -8, -3, 1, 4, 6))}
    f = choose_fock(m, spectrum, Numbers(7003, size=2))
    g = antisymmetrized(m.chem)
    o, v = m.o(), m.v()
    check("model with f diagonal in the classes, f_ia not zero", fock(m.h, g, o) == f)
    w, us, uf = numerators(f, g, m.t1, m.t2, o, v)
    disconnected = lin(1, us, 1, uf)
    terms = triples_terms(f, g, m.t1, m.t2, o, v)
    terms = terms[0], terms[1], lin(1, terms[2], 1, terms[3])
    energy, blocks = small * dot(lin(1, w, 1, disconnected), divided(w, f)), 0
    for s, name in enumerate(("alpha alpha beta", "beta beta alpha")):
        z = 1 - s
        where = m.occ[s], m.occ[s], m.occ[z], m.virt[s], m.virt[s], m.virt[z]
        mine_w, mine_u = mixed_w(m, f, s)
        check(f"CC-EQ-031 W {name}, {len(mine_w)} elements", bool(mine_w) and mine_w == cut(w, *where))
        check(f"CC-EQ-031 U {name}", bool(mine_u) and mine_u == cut(disconnected, *where))
        table = table_of_choices(m, f, s)
        for n_h, n_p in itertools.product(range(3), repeat=2):
            entry = "ijk"[n_h] + "abc"[n_p]
            sign = (-1) ** ((n_h > 0) + (n_p > 0))
            for column, term in zip(range(3), terms):
                moved = term
                if n_h:
                    moved = swap(moved, 0, n_h)
                if n_p:
                    moved = swap(moved, 3, 3 + n_p)
                value = lin(sign, cut(moved, *where))
                if column < 2:
                    absent = entry == "kc"
                else:
                    absent = entry != "kc" and ("k" in entry or "c" in entry)
                kind = ("particle", "hole", "disconnected")[column]
                ok = value == table[entry][column] and bool(value) != absent
                check(f"CC-EQ-122 table {entry} {kind}, {name}", ok)
        numerator = lin(1, mine_w, 1, mine_u)
        blocks += QUARTER * dot(numerator, divided(mine_w, f))
        where = [m.occ[s]] * 3 + [m.virt[s]] * 3
        same = cut(w, *where)
        blocks += small * dot(lin(1, same, 1, cut(disconnected, *where)), divided(same, f))
    check("CC-EQ-032 = CC-EQ-029", blocks == energy and bool(energy))
    m = Blocks((range(3), range(6, 7)), (range(3, 6), range(7, 8))).random(Numbers(7004, size=2))
    spectrum = {(p, p): e for p, e in enumerate((-9, -7, -4, 2, 5, 7, -8, 1))}
    f = choose_fock(m, spectrum, Numbers(7005, size=2))
    g, o, v = antisymmetrized(m.chem), m.o(), m.v()
    w, us, uf = numerators(f, g, m.t1, m.t2, o, v)
    energy, blocks = small * dot(lin(1, w, 1, us, 1, uf), divided(w, f)), 0
    for s in (0, 1):
        mine_w, mine_u = mixed_w(m, f, s)
        blocks += QUARTER * dot(lin(1, mine_w, 1, mine_u), divided(mine_w, f))
        # The equal-spin block from quantities of this spin only
        only = cut(m.t1, m.occ[s], m.virt[s]), m.t2_block(s, s)
        mine = numerators(f, cut(g, *[m.all[s]] * 4), *only, m.occ[s], m.virt[s])
        blocks += small * dot(lin(1, mine[0], 1, mine[1], 1, mine[2]), divided(mine[0], f))
        if s == 0:
            check("equal-spin block not zero", bool(mine[0]), "control")
    check("CC-EQ-032 with an equal-spin block and an empty mixed block", blocks == energy)


# CC-TR-009 --------------------------------------------------------------------


def closed_numerators(f, chem, t1, t2, o, v):
    """CC-EQ-033"""
    one = lin(
        1, ein("ijad,ckbd->ijkabc", t2, cut(chem, v, o, v, v)),
        -1, ein("ilab,cklj->ijkabc", t2, cut(chem, v, o, o, o)),
    )
    w = {}
    for order in itertools.permutations(range(3)):
        w = lin(1, w, 1, perm(one, *order, *(3 + x for x in order)))
    ovov, fvo = cut(chem, o, v, o, v), cut(f, v, o)
    z = lin(
        1, ein("ia,jbkc->ijkabc", t1, ovov),
        1, ein("jb,iakc->ijkabc", t1, ovov),
        1, ein("kc,iajb->ijkabc", t1, ovov),
        1, ein("ai,jkbc->ijkabc", fvo, t2),
        1, ein("bj,ikac->ijkabc", fvo, t2),
        1, ein("ck,ijab->ijkabc", fvo, t2),
    )
    return w, z


def virtual_order(t, order):
    """t_ijk with the virtual labels in another order: "bca" gives t^{bca}"""
    places = ["abc".index(x) for x in order]
    # The result at a b c is the element whose particle places hold bca
    inverse = [places.index(n) for n in range(3)]
    return perm(t, 0, 1, 2, *(3 + x for x in inverse))


def tr_009():
    for no, nv, seed in ((2, 2, 9001), (2, 3, 9002), (3, 2, 9003), (3, 3, 9004)):
        size = f"{no} occupied, {nv} virtual"
        n = no + nv
        _, chem, t1, t2, o, v = closed_model(no, nv, seed, 2)
        numbers = Numbers(seed + 50, False)
        f = {(p, p): value for p, value in enumerate((-9, -7, -4)[-no:] + (2, 3, 7)[:nv])}
        for i, a in itertools.product(o, v):
            f[i, a] = f[a, i] = numbers() or 1
        m = both_spins({}, chem, t1, t2, o, v)
        both = lin(1, f, 1, shifted(f, n, n))
        w, z = closed_numerators(f, chem, t1, t2, o, v)
        mixed = [shifted(x, 0, 0, -n, 0, 0, -n) for x in mixed_w(m, both, 0)]
        for name, x, block in (("W", w, mixed[0]), ("U", z, mixed[1])):
            ok = bool(block) and block == lin(1, x, -1, virtual_order(x, "bac"))
            check(f"CC-EQ-113 mixed block, {name}, {size}", ok)
        g = antisymmetrized(m.chem)
        everything = numerators(both, g, m.t1, m.t2, m.o(), m.v())
        blocks = everything[0], lin(1, everything[1], 1, everything[2])
        for name, x, block in (("W", w, blocks[0]), ("U", z, blocks[1])):
            signs = (("abc", 1), ("bca", 1), ("cab", 1), ("cba", -1), ("acb", -1), ("bac", -1))
            full = lin(*(y for order, sign in signs for y in (sign, virtual_order(x, order))))
            check(f"CC-EQ-113 equal spins, {name}, {size}, {len(full)} elements", full == cut(block, o, o, o, v, v, v))
        energy = Fraction(1, 36) * dot(lin(1, blocks[0], 1, blocks[1]), divided(blocks[0], both))
        r = lin(
            4, w, 1, virtual_order(w, "bca"), 1, virtual_order(w, "cab"),
            -2, virtual_order(w, "cba"), -2, virtual_order(w, "acb"), -2, virtual_order(w, "bac"),
        )
        weighted = divided(r, f)
        each = {}
        sources = lin(1, w, 1, z)
        for key, value in weighted.items():
            each[key[:3]] = each.get(key[:3], 0) + value * sources.get(key, 0)
        third = Fraction(1, 3)
        check(f"CC-EQ-034 full sum = CC-EQ-029, {size}", bool(energy) and third * sum(each.values()) == energy)
        ordered = 0
        for (i, j, k), value in each.items():
            if i >= j >= k:
                ordered += {1: 0, 2: 3, 3: 6}[len({i, j, k})] * value
        check(f"CC-EQ-034 ordered sum with the weights 6, 3, 0, {size}", third * ordered == energy)
        check(f"r = 0 for i = j = k, {size}", not any(i == j == k for i, j, k, *_ in r) and any(i == j == k for i, j, k, *_ in w))
        without = lin(1, w, 1, lin(1, z, -1, closed_numerators({}, chem, {}, t2, o, v)[1]))
        check(f"adding z changes the numerator, {size}", without != w, "control")


# CC-TR-010 --------------------------------------------------------------------


def projected_ladder(chem, c_s, c_t, x_s, x_t, t):
    """CC-EQ-035: keys p, q, i, j"""
    a = ein("nc,kd,ijcd->nkij", c_s, c_t, t)
    b = ein("mnlk,nkij->mlij", chem, a)
    return ein("mp,mlij,lq->pqij", star(x_s), b, star(x_t))


def tr_010():
    numbers = Numbers(10001)
    n, counts = 4, (2, 1)
    ao = numbers.chemist(n)
    c = [rational_unitary(n, numbers)]
    c.append(ein("mk,kn->mn", c[0], c[0]))
    m = Blocks((range(2), range(4, 5)), (range(2, 4), range(5, 8)))
    m.amplitudes(numbers)
    m.h, m.chem = {}, {}
    for s, t in itertools.product((0, 1), repeat=2):
        m.chem.update(shifted(transform(ao, c[s], c[s], c[t], c[t]), 4 * s, 4 * s, 4 * t, 4 * t))
    _, w, _ = spin_dressed(m)
    columns = [{(mu, p + 4 * s): value for (mu, p), value in c[s].items()} for s in (0, 1)]
    xs, ys = [], []
    for s in (0, 1):
        t1 = cut(m.t1, m.occ[s], m.virt[s])
        xs.append(lin(1, columns[s], -1, ein("ia,mi->ma", star(t1), columns[s])))
        ys.append(lin(1, columns[s], 1, ein("ia,ma->mi", t1, columns[s])))
    d = chem_cut(w, {"o": m.occ, "v": m.virt})
    virtual = [cut(columns[s], range(n), m.virt[s]) for s in (0, 1)]
    projections = {}
    for s, t in ((0, 0), (0, 1), (1, 0)):
        amplitudes = m.t2_block(s, t)
        q = projected_ladder(ao, virtual[s], virtual[t], xs[s], xs[t], amplitudes)
        projections[s, t] = q
        for kinds in ("vv", "vo", "ov", "oo"):
            sets = {"o": m.occ, "v": m.virt}
            part = cut(q, sets[kinds[0]][s], sets[kinds[1]][t], range(8), range(8))
            direct = ein("pcqd,ijcd->pqij", d(f"{kinds[0]}v{kinds[1]}v", s, t), amplitudes)
            check(f"CC-EQ-035 projection {kinds}, spins {s}{t}", part == direct and bool(part))
    bare = ein("kcld,ijcd->klij", cut(m.chem, m.occ[0], m.virt[0], m.occ[1], m.virt[1]), m.t2_block(0, 1))
    check("projection oo has no dressing", cut(projections[0, 1], m.occ[0], m.occ[1], range(8), range(8)) == bare)
    wrong = projected_ladder(ao, virtual[0], virtual[1], ys[0], ys[1], m.t2_block(0, 1))
    check("Y in place of X", wrong != projections[0, 1], "control")
    q = projections[0, 1]
    for s in (0, 1):
        z = 1 - s
        want = lin(
            1, ein("ackd,ikcd->ia", d("vvov", s, z), m.t2_block(s, z)),
        )
        got = {}
        for (p, r, i, j), value in q.items():
            if s == 0 and p in m.virt[0] and r == j:
                got[i, p] = got.get((i, p), 0) + value
            if s == 1 and r in m.virt[1] and p == i:
                got[j, r] = got.get((j, r), 0) + value
        check(f"singles term with unlike spins from the pairs alpha beta, spin {s}", nonzero(got) == want)
    whole = projections[0, 0]
    triangle = {k: value for k, value in whole.items() if k[2] < k[3]}
    check("equal spins: all pairs from i < j", lin(1, triangle, -1, swap(triangle, 2, 3)) == whole)
    check("equal spins: Q(q,p) = -Q(p,q)", swap(whole, 0, 1) == lin(-1, whole))

    # Closed shell, CC-EQ-123
    for no, nv, seed in ((2, 2, 10002), (3, 2, 10003)):
        _, ao, t1, t2, o, v = closed_model(no, nv, seed)
        n = no + nv
        c = rational_unitary(n, Numbers(seed, False))
        chem = transform(ao, c, c, c, c)
        _, w, _ = closed_dressed({}, chem, t1, n, o)
        x = lin(1, c, -1, ein("ia,mi->ma", t1, c))
        cv = cut(c, range(n), v)
        lower = {k: value for k, value in t2.items() if k[0] >= k[1]}
        triangle = projected_ladder(ao, cv, cv, x, x, lower)
        whole = dict(triangle)
        for (p, q, i, j), value in triangle.items():
            whole[q, p, j, i] = value
        full = projected_ladder(ao, cv, cv, x, x, t2)
        name = f"{no} occupied, {nv} virtual"
        check(f"closed shell: all pairs from i >= j, {name}", whole == full)
        want = ein("ackd,ikcd->ia", cut(w, v, v, o, v), with_exchange(t2))
        got = {}
        for (p, q, i, k), value in whole.items():
            if p in v and q == k:
                got[i, p] = got.get((i, p), 0) + 2 * value
            if q in v and p == k:
                got[i, q] = got.get((i, q), 0) - value
        check(f"CC-EQ-123 singles, {name}", nonzero(got) == want and bool(want))
        ladder = ein("acbd,ijcd->abij", cut(w, v, v, v, v), t2)
        check(f"closed shell: ladder of the doubles, {name}", cut(whole, v, v, o, o) == ladder)


# CC-TR-008, numerical ---------------------------------------------------------

# The rules of docs/verification/cc.md, "Order test of the triples", fixed before
# the first run. They are not to be changed because of a result.
EXPONENTS = range(4, 13)
PRECISIONS = (45, 90, 180)
RESOLVED = 10**6
SLOPE_LIMIT = Decimal("0.1")
COLUMNS = ("CCSD", "CCSD(T)", "without the Fock term", "without the t1 term")


class OrderModel:
    """H(lambda) - E_ref = F_0 + lambda (V + F_od), one set of real orbitals.
    Orbitals: closed, open, virtual. Off-diagonal f of the ROHF pattern:
    f_alpha,cv = -f_beta,cv, all other occupied-virtual elements zero."""

    def __init__(self, closed, opened, virtual, seed, coupling):
        n = closed + opened + virtual
        numbers = Numbers(seed, False, 4)
        chem = numbers.chemist(n)
        cv = {(i, a): numbers() or 1 for i in range(closed) for a in range(closed + opened, n)}
        self.occ = [*range(closed + opened), *range(n, n + closed)]
        self.virt = [*range(closed + opened, n), *range(n + closed, 2 * n)]
        self.v = antisymmetrized(
            {
                (p + s, q + s, r + t, u + t): value
                for (p, q, r, u), value in chem.items()
                for s in (0, n)
                for t in (0, n)
            }
        )
        # Gaps of at least three that differ between the spins: with equal gaps the
        # reversal of all spins removes the terms with f_IA at the order four
        self.levels = {}
        for p in range(n):
            self.levels[p] = -3 * (closed + opened - p) if p < closed + opened else 2 * p
            self.levels[n + p] = -4 * (closed - p) + 1 if p < closed else 3 * p + 1
        self.off = {}
        self.start = {}
        if coupling:
            for (i, a), value in cv.items():
                for s, sign in ((0, 1), (n, -1)):
                    self.off[i + s, a + s] = self.off[a + s, i + s] = sign * value

    def at(self, exponent):
        """h, <PQ||RS>, f; the integrals are eighths"""
        strength = Decimal(1) / 2 ** (exponent + 3)
        g = {k: strength * value for k, value in self.v.items()}
        f = {(p, p): Decimal(e) for p, e in self.levels.items()}
        f.update({k: strength * value for k, value in self.off.items()})
        h = lin(1, f, -1, fock({}, g, set(self.occ)))
        return h, g, f

    def errors(self, exponent, digits):
        """Absolute errors against full CI, in the order of COLUMNS. Amplitudes of
        a lower precision are the start of the iteration."""
        h, g, f = self.at(exponent)
        o, v = self.occ, self.virt
        t1, t2 = self.start.get(exponent, ({}, {}))
        limit = Decimal(10) ** (3 - digits)
        for _ in range(1000):
            total, omega1, omega2 = spin_orbital(h, g, t1, t2, o, v)
            if all(abs(x) < limit for omega in (omega1, omega2) for x in omega.values()):
                break
            t1 = lin(1, t1, 1, {k: x / denominator(f, k) for k, x in omega1.items()})
            t2 = lin(1, t2, 1, {k: x / denominator(f, k) for k, x in omega2.items()})
            # Rounding breaks the antisymmetry, and that part decays slowly
            t2 = {k: x for k, x in t2.items() if k[0] < k[1] and k[2] < k[3]}
            t2 = lin(1, t2, -1, perm(t2, 1, 0, 2, 3), -1, perm(t2, 0, 1, 3, 2), 1, perm(t2, 1, 0, 3, 2))
        else:
            raise ArithmeticError("the CCSD iteration did not converge")
        self.start[exponent] = t1, t2
        w, us, uf = numerators(f, g, t1, t2, o, v)
        t3 = {k: x / denominator(f, k) for k, x in w.items()}
        connected, singles, coupling = (times(Fraction(1, 36), dot(x, t3)) for x in (w, us, uf))
        exact = self.full_ci(h, g, digits)
        ccsd = total - exact
        return (
            abs(ccsd),
            abs(ccsd + connected + singles + coupling),
            abs(ccsd + connected + singles),
            abs(ccsd + connected + coupling),
        )

    def full_ci(self, h, g, digits):
        """The root connected to the reference: inverse iteration from |0>. Its
        vector must keep more than half of its weight on |0>."""
        n = (len(self.occ) + len(self.virt)) // 2
        alpha = sum(p < n for p in self.occ)
        patterns = [
            sum(1 << p for p in a + b)
            for a in itertools.combinations(range(n), alpha)
            for b in itertools.combinations(range(n, 2 * n), len(self.occ) - alpha)
        ]
        (ref,) = vacuum(self.occ)
        patterns.sort(key=lambda d: d != ref)
        act = operator(one_terms(h) + two_terms(g))
        place = {d: k for k, d in enumerate(patterns)}
        size = len(patterns)
        rows = [[Decimal(0)] * size for _ in patterns]
        for d in patterns:
            for image, value in act({d: Decimal(1)}).items():
                rows[place[image]][place[d]] = value
        energy, step = rows[0][0], 1
        while abs(step) > Decimal(10) ** (5 - digits):
            # With vector[0] = 1 the other rows give the other components
            block = [[x - energy if j == k else x for j, x in enumerate(row)] for k, row in enumerate(rows)]
            vector = [Decimal(1), *linear_solution([row[1:] for row in block[1:]], [-row[0] for row in block[1:]])]
            norm = sum(x * x for x in vector)
            image = [sum(a * x for a, x in zip(row, vector) if a) for row in rows]
            new = sum(a * x for a, x in zip(image, vector)) / norm
            step, energy = new - energy, new
        if norm > 2:
            raise ArithmeticError("the root is not connected to the reference")
        return energy


def linear_solution(a, b):
    """Elimination without exchanges: a is diagonally dominant here."""
    a, b, size = [list(row) for row in a], list(b), len(b)
    for k in range(size):
        for i in range(k + 1, size):
            if a[i][k]:
                factor = a[i][k] / a[k][k]
                a[i] = a[i][: k + 1] + [x - factor * y for x, y in zip(a[i][k + 1 :], a[k][k + 1 :])]
                b[i] -= factor * b[k]
    out = [Decimal(0)] * size
    for k in reversed(range(size)):
        out[k] = (b[k] - sum(a[k][j] * out[j] for j in range(k + 1, size))) / a[k][k]
    return out


def order_run(name, model, targets, limits):
    """The fixed procedure for one model. `limits` are the recorded values of
    error / lambda^target."""
    tables = {}

    def table(digits):
        if digits not in tables:
            with localcontext() as context:
                context.prec = digits
                tables[digits] = [model.errors(m, digits) for m in EXPONENTS]
        return tables[digits]

    for column, target in enumerate(targets):
        for digits in PRECISIONS:
            low, high = table(digits), table(2 * digits)
            with localcontext() as context:
                context.prec = 2 * digits
                good = [
                    high[k][column] > 0
                    and high[k][column] > RESOLVED * abs(high[k][column] - low[k][column])
                    for k in range(len(EXPONENTS))
                ]
                slopes = [
                    (high[k][column] / high[k + 1][column]).ln() / Decimal(2).ln()
                    if good[k] and good[k + 1]
                    else None
                    for k in range(len(EXPONENTS) - 1)
                ]
            if None not in slopes:
                break
        near = [s is not None and abs(s - target) <= SLOPE_LIMIT for s in slopes]
        ok = None not in slopes and any(a and b for a, b in zip(near, near[1:]))
        shown = " ".join("-" if s is None else f"{s:.3f}" for s in slopes)
        check(f"{name}, {COLUMNS[column]}: order {target}; slopes {shown}; {digits} digits", ok, "numerical")
        last = high[-1][column] * 2 ** (target * EXPONENTS[-1])
        text = f"{name}, {COLUMNS[column]}: error / lambda^{target} tends to {limits[column]}, found {last:.4e}"
        check(text, abs(last - limits[column]) <= abs(limits[column]) / 100, "numerical")


# Name; orbitals, seed, f_IA present; orders; limits for lambda -> 0; long run only.
# One seed serves both electron counts. Of 8001 to 8006 it is the one with the
# largest value of the smallest coefficient of the two ROHF patterns together; it
# need not be the best one for each of them.
ORDER_MODELS = (
    (
        "three electrons, ROHF pattern",
        (1, 1, 2, 8006, True),
        (4, 5, 4, 4),
        ("2.6911e-04", "4.5903e-06", "4.0551e-05", "9.0124e-05"),
        False,
    ),
    (
        "three electrons, f_IA = 0",
        (1, 1, 2, 8006, False),
        (4, 5, 5, 5),
        ("3.9979e-04", "1.9087e-05", "1.9087e-05", "2.3515e-05"),
        False,
    ),
    (
        "four electrons, ROHF pattern",
        (2, 0, 2, 8006, True),
        (4, 5, 4, 4),
        ("1.5247e-04", "1.5386e-05", "4.4867e-06", "1.4149e-05"),
        True,
    ),
    (
        "four electrons, f_IA = 0",
        (2, 0, 2, 8006, False),
        (4, 5, 5, 5),
        ("1.7110e-04", "1.2608e-05", "1.2608e-05", "2.2477e-05"),
        True,
    ),
)


def tr_008(with_long):
    # Excitation ranks, exact
    o, v = range(4), range(4, 8)
    numbers = Numbers(8000, size=2)
    h, g = numbers.hermitian(8), antisymmetrized(numbers.chemist(8))
    (d0,) = ref = vacuum(o)
    occupied = set(o)
    potential = operator(normal_ordered(two_terms(g), occupied))
    lowering, raising = operator(one_terms(cut(h, o, v))), operator(one_terms(cut(h, v, o)))
    t1 = operator(t_terms(numbers.singles(o, v)))
    t2 = operator(t_terms(numbers.antisymmetric(o, v)))
    t3 = operator(t_terms(numbers.antisymmetric(o, v, n=3)))
    t4 = operator(t_terms(numbers.antisymmetric(o, v, n=4)))

    def ranks(state):
        return sorted({(d0 & ~d).bit_count() for d in state})

    first = commutator(potential, t2)
    for name, map_, expected in (
        ("[V, T1]", commutator(potential, t1), [1, 2]),
        ("[V, T2]", first, [0, 1, 2, 3]),
        ("[F_ov, T2]", commutator(lowering, t2), [1]),
        ("[F_vo, T1 + T2]", commutator(raising, plus(1, t1, 1, t2)), []),
        ("[[V, T2], T2]", commutator(first, t2), [2, 3, 4]),
        ("[V, T3]", commutator(potential, t3), [1, 2, 3, 4]),
        ("[F_ov, T3]", commutator(lowering, t3), [2]),
        ("[V, T4]", commutator(potential, t4), [2, 3, 4]),
    ):
        found = ranks(map_(ref))
        check(f"levels reached by {name}|0>: {found}", found == expected)

    # CC-EQ-120: derivatives at t = 0, and the Jacobian for lambda = 0
    levels = {(p, p): e for p, e in enumerate((-9, -7, -4, -2, 3, 5, 6, 8))}
    free = operator(normal_ordered(one_terms(levels), occupied))
    f = cut(h, o, v)
    f.update(cut(h, v, o))
    perturbation = operator(normal_ordered(one_terms(f) + two_terms(g), occupied))
    source = perturbation(ref)
    ok_energy = ok_jacobian = True
    for n in (1, 2):
        for holes in itertools.combinations(o, n):
            for particles in itertools.combinations(v, n):
                tau = operator(t_terms({holes + particles: 1}))
                ((d, sign),) = tau(ref).items()
                ok_energy &= perturbation(tau(ref)).get(d0, 0) == cc(sign * source.get(d, 0))
                delta = denominator(levels, holes + particles)
                ok_jacobian &= commutator(free, tau)(ref) == {d: -delta * sign}
    check("CC-EQ-120: dE/dt = <0|H_1|mu> = conjugate of the driving term", ok_energy)
    check("CC-EQ-120: Jacobian -denominator on the diagonal for lambda = 0", ok_jacobian)

    for name, data, targets, limits, is_long in ORDER_MODELS:
        if with_long or not is_long:
            order_run(name, OrderModel(*data), targets, [Decimal(x) for x in limits])


def main():
    parser = argparse.ArgumentParser(description="Verification of CC-TR-001 to CC-TR-010.")
    parser.add_argument("--long", action="store_true")
    parser.add_argument("--only", type=int, nargs="+", metavar="N")
    options = parser.parse_args()
    parts = {
        1: ("CC-EQ-101, 102 -> CC-EQ-004 to 006", tr_001),
        2: ("CC-EQ-103 to 105 -> CC-EQ-007 to 011", tr_002),
        3: ("CC-EQ-106, 116, 117 -> CC-EQ-012 to 017", tr_003),
        4: ("CC-EQ-107 -> CC-EQ-018 to 022", tr_004),
        5: ("CC-EQ-108 -> CC-EQ-025, 027", tr_005),
        6: ("CC-EQ-109, 119 -> CC-EQ-026", tr_006),
        7: ("CC-EQ-110, 112, 122 -> CC-EQ-028 to 032", tr_007),
        8: ("CC-EQ-111, 120, 121 -> CC-EQ-029", lambda: tr_008(options.long)),
        9: ("CC-EQ-113, 114 -> CC-EQ-033, 034", tr_009),
        10: ("CC-EQ-035, 123", tr_010),
    }
    chosen = options.only or list(parts)
    for number in chosen:
        title, run = parts[number]
        print(f"CC-TR-{number:03d}: {title}")
        run()
    print(f"{len(FAILURES)} failed")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
