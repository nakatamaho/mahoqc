#!/usr/bin/env python3
"""Verification of docs/derivations/cc/triples-gradient.md, CCG-TR-008 to 012.

What the triples correction adds to a derivative: sources, densities, weights.
The equations are written here from docs/formulation/cc/triples-gradient.md, one
term of the text for one line of code. Integers and fractions, nothing is
rounded, every difference must vanish. Finite evidence for the sizes and random
numbers run, not a proof for every size. A line marked control is a comparison
that must NOT hold.

The reference is the energy CC-EQ-030 with its linear equation for the triples.
Every number carries its first derivative, so the equation is solved with a
changed Fock matrix. No multiplier and no density enters it.

Transformations (source -> target; assumptions):
CCG-TR-008  CCG-EQ-131 to 134 -> CCG-EQ-041 to 045; CCG-AS-004.
CCG-TR-009  CCG-EQ-138 -> CCG-EQ-046 to 048; CCG-AS-004.
CCG-TR-010  CCG-EQ-137, equal levels inside the spaces; CCG-AS-004.
CCG-TR-011  CCG-EQ-139 -> CCG-EQ-049 to 053; CCG-AS-004, semicanonical f.
CCG-TR-012  CCG-EQ-140, 141 -> CCG-EQ-054 to 058; CCG-AS-004, CC-AS-003.

Real numbers throughout; the amplitudes solve no equation. The numerators
CC-EQ-028, 031, 033 are those of verify_cc.py, which checks them on
determinants.

Usage: verify_cc_triples_gradient.py [--only N ...]
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import sys
from fractions import Fraction

from verify_cc import (
    HALF, QUARTER, Blocks, Numbers, P, antisymmetrized, block_unitary, both_spins, check, chem_cut, closed_model,
    closed_numerators, cut, divided, dot, ein, fock_action, lin, mixed_w, numerators, perm, rotated, scalar,
    shifted, swap, times, trace, virtual_order,
)
from verify_cc_multipliers import along, run_parts, slope, slopes, solution, theta_from, transposed, values

SMALL, THIRD = Fraction(1, 36), Fraction(1, 3)


def unique_triples(o, v):
    return [(*i, *a) for i in itertools.combinations(o, 3) for a in itertools.combinations(v, 3)]


def spread(numbers, keys):
    """Antisymmetric array from its unique elements"""
    orders = []
    for order in itertools.permutations(range(3)):
        odd = sum(order[a] > order[b] for a in range(3) for b in range(a + 1, 3)) % 2
        orders.append((order, -1 if odd else 1))
    out = {}
    for x, key in zip(numbers, keys):
        if x:
            for (p, s), (q, r) in itertools.product(orders, repeat=2):
                out[tuple(key[n] for n in p) + tuple(key[3 + n] for n in q)] = s * r * x
    return out


def inverse_action(f, x, o, v):
    """The solution y of F3 y = x, CCG-EQ-041, as a linear system"""
    keys = unique_triples(o, v)
    columns = []
    for place in range(len(keys)):
        image = fock_action(f, spread([int(n == place) for n in range(len(keys))], keys), o, v)
        columns.append([image.get(k, 0) for k in keys])
    return spread(solution([list(row) for row in zip(*columns)], [x.get(k, 0) for k in keys]), keys)


def solved(f, x, o, v):
    """The same with derivatives: y' = F3^-1 (x' - F3' y)"""
    base = inverse_action(values(f), values(x), o, v)
    right = lin(1, slopes(x), -1, fock_action(slopes(f), base, o, v))
    if not right:
        return base
    return along(base, inverse_action(values(f), right, o, v))


def triples_energy(f, g, t1, t2, o, v):
    """CC-EQ-030, any orbitals of the spaces"""
    w, us, uf = numerators(f, g, t1, t2, o, v)
    return times(SMALL, dot(lin(1, w, 1, us, 1, uf), solved(f, w, o, v)))


def triples_arrays(f, g, t1, t2, o, v):
    """CCG-EQ-042: t3 and q, and the parts of the energy"""
    w, us, uf = numerators(f, g, t1, t2, o, v)
    diagonal = not any(p != q for block in (cut(f, o, o), cut(f, v, v)) for p, q in block)
    invert = (lambda x: divided(x, f)) if diagonal else (lambda x: inverse_action(f, x, o, v))
    t3 = invert(w)
    return t3, invert(lin(1, w, 1, us, 1, uf)), [times(SMALL, dot(x, t3)) for x in (w, us, uf)]


def triples_source(f, g, t3, q, o, v):
    """CCG-EQ-043"""
    y = lin(1, t3, 1, q)
    return lin(QUARTER, ein("IJKABC,BCJK->IA", t3, cut(g, v, v, o, o))), lin(
        HALF, P(ein("IJKACD,CDBK->IJAB", y, cut(g, v, v, v, o)), 2, 3),
        -HALF, P(ein("IKLABC,JCKL->IJAB", y, cut(g, o, v, o, o)), 0, 1),
        1, ein("KC,IJKABC->IJAB", cut(f, o, v), t3),
    )


def triples_densities(t1, t2, t3, q):
    """CCG-EQ-044, 045"""
    y, small = lin(1, t3, 1, q), Fraction(1, 24)
    holes = ein("IKLABC,JKLABC->IJ", q, t3)
    particles = ein("IJKACD,IJKBCD->AB", q, t3)
    mixed = lin(Fraction(1, 8), ein("IJKABC,JKBC->IA", t3, t2))
    one = lin(
        -small, holes, -small, transposed(holes),
        small, particles, small, transposed(particles),
        1, mixed, 1, transposed(mixed),
    )
    abci = lin(QUARTER, ein("IJKABD,JKDC->ABCI", y, t2))
    ijka = lin(QUARTER, ein("IJLABC,KLBC->IJKA", y, t2))
    ijab = lin(HALF, ein("KC,IJKABC->IJAB", t1, t3))
    half = lin(1, abci, -1, swap(abci, 2, 3), 1, ijka, -1, swap(ijka, 2, 3), 1, ijab)
    return one, lin(1, half, 1, perm(half, 2, 3, 0, 1))


def random_model(occupied, virtual, seed, levels=None):
    """f symmetric with f_IA not zero, <||>, amplitudes; f diagonal in the spaces if levels are given"""
    n = occupied + virtual
    o, v = range(occupied), range(occupied, n)
    numbers = Numbers(seed, False, 2)
    f = {(p, p): x for p, x in enumerate(levels or [*range(-3 * occupied - 4, -4, 3), *range(5, 5 + 3 * virtual, 3)])}
    for (p, q), x in numbers.hermitian(n).items():
        if p != q and (levels is None or (p in o) != (q in o)):
            f[p, q] = x
    g = antisymmetrized(numbers.chemist(n))
    return numbers, f, g, numbers.singles(o, v), numbers.antisymmetric(o, v), o, v


def explicit(s, one, two, dt1, dt2, df, dg):
    """CCG-EQ-002 for the part of the triples"""
    return (
        scalar(ein("IA,IA->", s[0], dt1)) + times(QUARTER, scalar(ein("IJAB,IJAB->", s[1], dt2)))
        + scalar(ein("PQ,PQ->", one, df)) + times(QUARTER, scalar(ein("PQRS,PQRS->", two, dg)))
    )


def tr_008():
    numbers, f, g, t1, t2, o, v = random_model(4, 4, 801)
    n = len(o) + len(v)
    t3, q, parts = triples_arrays(f, g, t1, t2, o, v)
    check("CCG-EQ-041: energy", sum(parts) == triples_energy(f, g, t1, t2, o, v) and all(parts))
    s = triples_source(f, g, t3, q, o, v)
    one, two = triples_densities(t1, t2, t3, q)
    ok = all(two == lin(-1, swap(two, *p)) for p in ((0, 1), (2, 3))) and two == perm(two, 2, 3, 0, 1)
    check("symmetries of the two-particle density", ok)
    symmetric = numbers.hermitian(n)
    changes = {
        "t1": (numbers.singles(o, v), {}, {}, {}),
        "t2": ({}, numbers.antisymmetric(o, v), {}, {}),
        "f, occupied block": ({}, {}, cut(symmetric, o, o), {}),
        "f, virtual block": ({}, {}, cut(symmetric, v, v), {}),
        "f, occupied-virtual block": ({}, {}, lin(1, cut(symmetric, o, v), 1, cut(symmetric, v, o)), {}),
        "the integrals": ({}, {}, {}, antisymmetrized(numbers.chemist(n))),
    }
    for name, change in changes.items():
        exact = slope(triples_energy(*[along(x, y) for x, y in zip((f, g), change[2:])],
                                     *[along(x, y) for x, y in zip((t1, t2), change[:2])], o, v))
        check(f"CCG-EQ-043 to 045: derivative along {name}", explicit(s, one, two, *change) == exact and bool(exact))
        if "block" in name and "occupied-" not in name:
            only = {k: x for k, x in one.items() if k[0] == k[1]}
            check(f"diagonal elements alone, {name}", explicit(s, only, two, *change) != exact, "control")


def rotation_terms(t1, t2, s):
    """CCG-EQ-048"""
    return lin(
        1, ein("RA,IA->RI", t1, s[0]), HALF, ein("RJAB,IJAB->RI", t2, s[1]),
        1, ein("IR,IA->RA", t1, s[0]), HALF, ein("IJRB,IJAB->RA", t2, s[1]),
    )


def tr_009():
    _, f, g, t1, t2, o, v = random_model(4, 4, 901)
    t3, q, (e_c, e_s, e_f) = triples_arrays(f, g, t1, t2, o, v)
    s = triples_source(f, g, t3, q, o, v)
    one, two = triples_densities(t1, t2, t3, q)
    inside = scalar(ein("PQ,PQ->", cut(one, o, o), f)) + scalar(ein("PQ,PQ->", cut(one, v, v), f))
    check("CCG-EQ-046: trace", trace(one) == 0 and trace(cut(one, o, o)) != 0)
    check("CCG-EQ-046: Fock matrix inside the spaces", inside == -(e_c + e_s + e_f))
    check("CCG-EQ-046: f_IA", 2 * scalar(ein("IA,IA->", cut(one, o, v), f)) == e_f)
    check("CCG-EQ-046: s1", scalar(ein("IA,IA->", s[0], t1)) == e_s)
    check("CCG-EQ-046: s2", QUARTER * scalar(ein("IJAB,IJAB->", s[1], t2)) == 2 * e_c + e_s + 2 * e_f)
    check("CCG-EQ-046: integrals", QUARTER * scalar(ein("PQRS,PQRS->", two, g)) == 2 * e_c + 2 * e_s + e_f)
    product = ein("PR,RQ->PQ", f, one)
    without = lin(1, theta_from(two, g), 2, product)
    whole = lin(1, without, 1, rotation_terms(t1, t2, s))
    difference = [lin(1, x, -1, transposed(x)) for x in (whole, without)]
    for name, space in (("occupied", o), ("virtual", v)):
        check(f"CCG-EQ-047, 048, {name} pairs", not cut(difference[0], space, space))
        check(f"CCG-EQ-047 without the sources, {name} pairs", bool(cut(difference[1], space, space)), "control")


def tr_010():
    # Two equal occupied and two equal virtual levels, f diagonal at the point
    numbers, f, g, t1, t2, o, v = random_model(4, 4, 1001, (-9, -7, -7, -4, 2, 5, 5, 8))
    t3, q, parts = triples_arrays(f, g, t1, t2, o, v)
    s = triples_source(f, g, t3, q, o, v)
    one, two = triples_densities(t1, t2, t3, q)
    for name, pair in (("occupied", (1, 2)), ("virtual", (5, 6))):
        change = {pair: 1, pair[::-1]: 1}
        exact = slope(triples_energy(along(f, change), g, t1, t2, o, v))
        check(f"off-diagonal change of f between two equal {name} levels", exact == 2 * one.get(pair, 0) and bool(exact))
    # CCG-EQ-137: an exact rotation inside both spaces
    u = block_unitary(numbers, o, v)
    turn = lambda x: rotated(x, [u] * len(next(iter(x))))
    f2, g2, a2, b2 = map(turn, (f, g, t1, t2))
    check("the rotated f is not diagonal", any(p != r for p, r in cut(f2, o, o)), "control")
    t3b, qb, partsb = triples_arrays(f2, g2, a2, b2, o, v)
    sb = triples_source(f2, g2, t3b, qb, o, v)
    oneb, twob = triples_densities(a2, b2, t3b, qb)
    check("CCG-EQ-137: energy in rotated orbitals, each part", parts == partsb)
    check("CCG-EQ-137: one-particle density", turn(one) == oneb)
    check("CCG-EQ-137: two-particle density", turn(two) == twob)
    check("CCG-EQ-137: sources", [turn(x) for x in s] == list(sb))


# Spin blocks -----------------------------------------------------------------


def block_arrays(m, f):
    """CCG-EQ-042 and 049: t3, q, y for all eight combinations of spins, from the two computed kinds"""
    g = antisymmetrized(m.chem)
    t3, q = {}, {}
    for s in (0, 1):
        z = 1 - s
        only = cut(m.t1, m.occ[s], m.virt[s]), m.t2_block(s, s)
        w, us, uf = numerators(cut(f, m.all[s], m.all[s]), cut(g, *[m.all[s]] * 4), *only, m.occ[s], m.virt[s])
        t3[s, s, s], q[s, s, s] = divided(w, f), divided(lin(1, w, 1, us, 1, uf), f)
        w, u = mixed_w(m, f, s)
        for store, x in ((t3, divided(w, f)), (q, divided(lin(1, w, 1, u), f))):
            store[s, s, z] = x
            store[s, z, s] = perm(x, 0, 2, 1, 3, 5, 4)  # x_ijk^abc = x_ikj^acb of the computed block
            store[z, s, s] = perm(x, 2, 0, 1, 5, 3, 4)  # x_ijk^abc = x_jki^bca of the computed block
    return t3, q, {k: lin(1, t3[k], 1, q[k]) for k in t3}


SPINS = (0, 1)


def pair_weight(s, r):
    return HALF if s == r else 1


def triple_weight(s, r, z):
    return Fraction(1, 12) if s == r == z else QUARTER


def total(terms):
    return lin(*(x for factor, tensor in terms for x in (factor, tensor)))


def block_source(m, f, t3, y):
    """CCG-EQ-050"""
    u = chem_cut(m.chem, {"o": m.occ, "v": m.virt})
    one = [
        total((HALF, ein("ijkabc,jbkc->ia", t3[s, r, z], u("ovov", r, z))) for r in SPINS for z in SPINS)
        for s in SPINS
    ]
    two = {}
    for s, r in itertools.product(SPINS, repeat=2):
        terms = []
        for z in SPINS:
            terms += [
                (1, ein("ijkacd,bckd->ijab", y[s, r, z], u("vvov", r, z))),
                (1, ein("ijkcbd,ackd->ijab", y[s, r, z], u("vvov", s, z))),
                (-1, ein("iklabc,jklc->ijab", y[s, r, z], u("ooov", r, z))),
                (-1, ein("kjlabc,iklc->ijab", y[s, r, z], u("ooov", s, z))),
                (1, ein("kc,ijkabc->ijab", cut(f, m.occ[z], m.virt[z]), t3[s, r, z])),
            ]
        two[s, r] = total(terms)
    return one, two


def block_one(m, t3, q):
    """CCG-EQ-051"""
    out = []
    for s in SPINS:
        holes = total((triple_weight(s, r, z), ein("iklabc,jklabc->ij", q[s, r, z], t3[s, r, z])) for r in SPINS for z in SPINS)
        particles = total((triple_weight(s, r, z), ein("ijkacd,ijkbcd->ab", q[s, r, z], t3[s, r, z])) for r in SPINS for z in SPINS)
        mixed = total((QUARTER * pair_weight(r, z), ein("ijkabc,jkbc->ia", t3[s, r, z], m.t2_block(r, z))) for r in SPINS for z in SPINS)
        out.append(lin(
            -HALF, holes, -HALF, transposed(holes), HALF, particles, HALF, transposed(particles),
            1, mixed, 1, transposed(mixed),
        ))
    return out


def block_weights(m, t3, y):
    """CCG-EQ-052: G with places b d c i, H with l j k a, K with j b k c"""
    t, big_g, big_h, big_k = m.t2_block, {}, {}, {}
    for s, r in itertools.product(SPINS, repeat=2):
        big_g[s, r] = total((pair_weight(s, z), ein("jkibac,jkda->bdci", y[s, z, r], t(s, z))) for z in SPINS)
        big_h[s, r] = total((-pair_weight(s, z), ein("jikbca,libc->ljka", y[s, z, r], t(s, z))) for z in SPINS)
        big_k[s, r] = total((HALF, ein("ia,ijkabc->jbkc", cut(m.t1, m.occ[z], m.virt[z]), t3[z, s, r])) for z in SPINS)
    return big_g, big_h, big_k


def theta_from_weights(big_g, big_h, big_k, chem):
    """CCG-EQ-053 for one pair of spins: contributions with G^{st}, H^{st}, K^{st} to Theta^s and Theta^t"""
    first = lin(
        1, ein("bdci,rdci->rb", lin(1, big_g, 1, swap(big_g, 0, 1)), chem),
        2, ein("jbkc,jrkc->rb", big_k, chem),
        1, ein("ijka,rjka->ri", lin(1, big_h, 1, swap(big_h, 0, 1)), chem),
        2, ein("ibkc,rbkc->ri", big_k, chem),
    )
    second = lin(
        1, ein("debi,deri->rb", big_g, chem),
        1, ein("ljkb,ljkr->rb", big_h, chem),
        1, ein("bdci,bdcr->ri", big_g, chem),
        1, ein("ljia,ljra->ri", big_h, chem),
    )
    return first, second


def block_model(full, virtual, levels, seed):
    m = Blocks(full, virtual).random(Numbers(seed, False, 2))
    numbers = Numbers(seed + 1, False, 2)
    f = {(p, p): x for p, x in enumerate(levels)}
    for s in SPINS:
        for i, a in itertools.product(m.occ[s], m.virt[s]):
            f[i, a] = f[a, i] = numbers() or 1
    return m, f


def tr_011():
    for name, full, virtual, levels, seed in (
        ("3 2 occupied, 3 2 virtual", (range(3), range(6, 8)), (range(3, 6), range(8, 10)), (-9, -7, -4, 2, 5, 9, -8, -3, 1, 4), 1101),
        ("3 1 occupied, 2 3 virtual", (range(3), range(5, 6)), (range(3, 5), range(6, 9)), (-9, -7, -4, 2, 5, -8, 1, 4, 6), 1102),
    ):
        m, f = block_model(full, virtual, levels, seed)
        g, o, v = antisymmetrized(m.chem), m.o(), m.v()
        t3_so, q_so, _ = triples_arrays(f, g, m.t1, m.t2, o, v)
        s_so = triples_source(f, g, t3_so, q_so, o, v)
        one_so, two_so = triples_densities(m.t1, m.t2, t3_so, q_so)
        t3, q, y = block_arrays(m, f)
        place = lambda key: [m.occ[x] for x in key] + [m.virt[x] for x in key]
        check(f"CCG-EQ-049, {name}", all(t3[k] == cut(t3_so, *place(k)) and q[k] == cut(q_so, *place(k)) for k in t3))
        one, two = block_source(m, f, t3, y)
        check(f"CCG-EQ-050 singles, {name}", all(one[s] == cut(s_so[0], m.occ[s], m.virt[s]) for s in SPINS))
        ok = all(two[s, r] == cut(s_so[1], m.occ[s], m.occ[r], m.virt[s], m.virt[r]) for s, r in two)
        check(f"CCG-EQ-050 doubles, all spins, {name}", ok and bool(two[0, 1]))
        d = block_one(m, t3, q)
        check(f"CCG-EQ-051, {name}", all(d[s] == cut(one_so, m.all[s], m.all[s]) for s in SPINS))
        big_g, big_h, big_k = block_weights(m, t3, y)
        ok = True
        for s, r in itertools.product(SPINS, repeat=2):
            ok &= big_g[s, r] == lin(2, perm(cut(two_so, m.virt[s], m.virt[r], m.virt[s], m.occ[r]), 0, 2, 1, 3))
            # Gamma_{l a j k} -> places l j k a
            ok &= big_h[s, r] == lin(2, perm(cut(two_so, m.occ[s], m.virt[r], m.occ[s], m.occ[r]), 0, 2, 3, 1))
            ok &= big_k[s, r] == perm(cut(two_so, m.occ[s], m.occ[r], m.virt[s], m.virt[r]), 0, 2, 1, 3)
        check(f"CCG-EQ-052, the weights as elements of the density, {name}", ok)
        change = Blocks(full, virtual).random(Numbers(seed + 2, False, 2)).chem
        left = QUARTER * scalar(ein("PQRS,PQRS->", two_so, antisymmetrized(change)))
        right = sum(scalar(ein("pqrs,pqrs->", x[k], change)) for x in (big_g, big_h, big_k) for k in x)
        check(f"CCG-EQ-052, the differential, {name}", left == right and bool(left))
        theta, parts = theta_from(two_so, g), [{}, {}]
        for s, r in itertools.product(SPINS, repeat=2):
            chem = cut(m.chem, m.all[s], m.all[s], m.all[r], m.all[r])
            first, second = theta_from_weights(big_g[s, r], big_h[s, r], big_k[s, r], chem)
            parts[s] = lin(1, parts[s], 1, first)
            parts[r] = lin(1, parts[r], 1, second)
        check(f"CCG-EQ-053, {name}", all(parts[s] == cut(theta, m.all[s], m.all[s]) for s in SPINS))


# Closed shell ----------------------------------------------------------------


def r_operator(x):
    """CCG-EQ-054"""
    return lin(
        4, x, 1, virtual_order(x, "bca"), 1, virtual_order(x, "cab"),
        -2, virtual_order(x, "cba"), -2, virtual_order(x, "acb"), -2, virtual_order(x, "bac"),
    )


def closed_triples(f, chem, t1, t2, o, v):
    """CCG-EQ-054 to 056: energy, barred source, density, weights (sums over the spins)"""
    w, z = closed_numerators(f, chem, t1, t2, o, v)
    t3, q = divided(w, f), divided(lin(1, w, 1, z), f)
    rt, ry = r_operator(t3), r_operator(lin(1, t3, 1, q))
    energy = times(THIRD, dot(rt, lin(1, w, 1, z)))
    singles = ein("ijkabc,jbkc->ia", rt, cut(chem, o, v, o, v))
    a = lin(
        1, ein("kc,ijkabc->ijab", cut(f, o, v), rt),
        2, ein("ijkacd,bckd->ijab", ry, cut(chem, v, v, o, v)),
        -2, ein("iklabc,jklc->ijab", ry, cut(chem, o, o, o, v)),
    )
    doubles = lin(HALF, a, HALF, perm(a, 1, 0, 3, 2))
    holes, particles = ein("iklabc,jklabc->ij", q, rt), ein("ijkacd,ijkbcd->ab", q, rt)
    mixed = lin(HALF, ein("ijkabc,jkbc->ia", rt, t2))
    one = lin(
        -HALF, holes, -HALF, transposed(holes), HALF, particles, HALF, transposed(particles),
        1, mixed, 1, transposed(mixed),
    )
    big_g = lin(2, ein("ijkabc,ijad->bdck", ry, t2))
    big_h = lin(-2, ein("ijkabc,ilab->ljkc", ry, t2))
    big_k = ein("ia,ijkabc->jbkc", t1, rt)
    return energy, (singles, doubles), one, (big_g, big_h, big_k)


def converted(barred):
    """CCG-EQ-058"""
    return lin(HALF, barred[0]), lin(Fraction(2, 3), barred[1], THIRD, swap(barred[1], 2, 3))


def tr_012():
    for occupied, virtual, seed in ((2, 3, 1201), (3, 2, 1202), (3, 3, 1203)):
        name, n = f"{occupied} occupied, {virtual} virtual", occupied + virtual
        _, chem, t1, t2, o, v = closed_model(occupied, virtual, seed, 2)
        numbers = Numbers(seed + 50, False, 2)
        f = {(p, p): x for p, x in enumerate((-9, -7, -4)[-occupied:] + (2, 3, 7)[:virtual])}
        for i, a in itertools.product(o, v):
            f[i, a] = f[a, i] = numbers() or 1
        m = both_spins({}, chem, t1, t2, o, v)
        both = lin(1, f, 1, shifted(f, n, n))
        t3, q, y = block_arrays(m, both)
        one, two = block_source(m, both, t3, y)
        d = block_one(m, t3, q)
        weights = block_weights(m, t3, y)
        g = antisymmetrized(m.chem)
        w, us, uf = numerators(both, g, m.t1, m.t2, m.o(), m.v())
        exact = SMALL * dot(lin(1, w, 1, us, 1, uf), divided(w, both))
        energy, barred, density, closed = closed_triples(f, chem, t1, t2, o, v)
        check(f"CCG-EQ-054, {name}", energy == exact and bool(exact))
        opposite, same = shifted(two[0, 1], 0, -n, 0, -n), two[0, 0]
        ok = barred[0] == lin(2, one[0]) and barred[1] == lin(2, opposite, -1, swap(opposite, 2, 3))
        ok &= same == lin(1, opposite, -1, swap(opposite, 2, 3)) and density == lin(2, d[0])
        check(f"CCG-EQ-055, 056, 057, {name}", ok)
        source = converted(barred)
        check(f"CCG-EQ-058, {name}", source == (one[0], opposite))
        check(f"the barred doubles in place of the source, {name}", barred[1] != opposite, "control")
        for letter, block, mine in zip("GHK", weights, closed):
            summed = lin(*(x for (s, r), b in block.items() for x in (1, shifted(b, -n * s, -n * s, -n * r, -n * r))))
            check(f"CCG-EQ-056, weight {letter}, every element, {name}", summed == mine and bool(mine))
        theta = theta_from_weights(*closed, chem)
        _, two_so = triples_densities(m.t1, m.t2, *triples_arrays(both, g, m.t1, m.t2, m.o(), m.v())[:2])
        want = lin(2, cut(theta_from(two_so, g), range(n), range(n)))
        check(f"CCG-EQ-053 without spins, {name}", lin(1, theta[0], 1, theta[1]) == want)


if __name__ == "__main__":
    sys.exit(run_parts("Verification of CCG-TR-008 to CCG-TR-012.", {
        8: ("CCG-EQ-131 to 134 -> CCG-EQ-041 to 045", tr_008),
        9: ("CCG-EQ-138 -> CCG-EQ-046 to 048", tr_009),
        10: ("CCG-EQ-137, equal levels", tr_010),
        11: ("CCG-EQ-139 -> CCG-EQ-049 to 053", tr_011),
        12: ("CCG-EQ-140, 141 -> CCG-EQ-054 to 058", tr_012),
    }))
