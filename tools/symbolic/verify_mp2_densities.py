#!/usr/bin/env python3
"""Verification of docs/derivations/mp2/mp2-densities.md, MPG-TR-001 to MPG-TR-008.

Fractions of integers throughout: nothing is rounded and every difference must
vanish. Kinds of evidence:

  finite   exact, for the models run only. Not a proof for every size; the
           derivation is the general argument.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

The models, the operators on determinants and the first-order function come from
verify_rohf_mp2.py: ROHF determinants with singles, closed shells, and one kind that is
new here, a determinant that is stationary for UHF with different orbitals for the two
spins. The reference of every check is an operator acting on determinants, or an
integral over orbitals that were really changed. It knows none of the MPG equations.

Transformations (source -> target; assumptions MP2-AS-003, MP2-AS-004, MPG-AS-001, real):
MPG-TR-001  MP2-EQ-114, 116 -> MPG-EQ-101 -> MPG-EQ-001, 002: densities as expectation
            values, the functional at arbitrary amplitudes.
MPG-TR-002  MPG-EQ-102 -> MPG-EQ-003: change of the integrals with the orbitals.
MPG-TR-003  MPG-EQ-103 -> MPG-EQ-004: traces and energies.
MPG-TR-004  MPG-EQ-104 -> MPG-EQ-005: rotations inside the spaces, each space apart. It holds for
            the doubles and for the singles alone, too. Controls, each space apart: amplitudes
            that are not stationary, a density without its occupied-virtual block.
MPG-TR-005  MP2-EQ-117 -> MPG-EQ-006: densities in rotated orbitals; MPG-EQ-005 where f is not diagonal.
MPG-TR-006  MPG-EQ-105 -> MPG-EQ-007, 008: spin blocks with an AO row.
MPG-TR-007  MPG-EQ-106 -> MPG-EQ-009: closed shell.
MPG-TR-008  MPG-EQ-107 -> MPG-EQ-010: one-electron operator at fixed orbitals, with the determinant part.
TR-004, 006 and 008 are repeated for determinants with f_IA not zero and no singles in the
functional, as for RHF and UHF before convergence (MPG-AS-001).

Usage: verify_mp2_densities.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F

from verify_rohf_mp2 import (ALPHA, BETA, Orbitals, act, add, amplitudes, closed_shell, components, congruent, cost, inner,
                             lowest, mean_field, one_body, open_shell, oracle, orthogonal, prescribed, random_repulsion,
                             substitutions, times, transformed, transposed, turned, with_focks, zeros)

FAILURES = []


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


# ---- models ------------------------------------------------------------------------------
def unrestricted(seed, shape=(3, 2, 5)):
    """A determinant with nested occupied spaces that solves UHF: no coupling between the
    occupied and the virtual space of either spin. The canonical orbitals of the spins differ:
    those of alpha mix the first n_beta orbitals with the rest of its occupied space, those of
    beta mix that rest with the virtual space."""
    numbers = random.Random(seed)
    na, nb, k = shape
    levels = [[F(-9 + 2 * i) + F(numbers.randint(0, 3), 4) for i in range(n)]
              + [F(3 + 2 * a) + F(numbers.randint(0, 3), 4) for a in range(k - n)] for n in (na, nb)]
    made = [prescribed((orthogonal(n, numbers), orthogonal(k - n, numbers)), e, [[F(0)] * (k - n) for _ in range(n)])
            for n, e in zip((na, nb), levels)]
    return with_focks(random_repulsion(k, numbers), (na, nb), made[0][1], made[1][1], (made[0][0], made[1][0]), levels)


def cases():
    """(name, model, frozen orbitals of each spin, singles expected)"""
    yield "ROHF (3,2) in 5", open_shell(2, 2, 11), lowest(0), True
    yield "ROHF (3,2) in 5, one frozen", open_shell(2, 2, 11), lowest(1), True
    yield "ROHF (2,1) in 5, one frozen", open_shell(1, 3, 12), lowest(1), True
    yield "UHF (3,2) in 5", unrestricted(51), lowest(0), False
    yield "UHF (3,2) in 5, one frozen", unrestricted(51), lowest(1), False
    yield "UHF (3,2) in 5, unequal cores", unrestricted(52), ((0,), ()), False
    yield "UHF (3,2) in 5, beta all frozen", unrestricted(52), ((), (0, 1)), False
    yield "UHF (3,0) in 5, no beta electron", unrestricted(54, (3, 0, 5)), lowest(0), False
    yield "UHF (3,1) in 4, one virtual alpha orbital", unrestricted(53, (3, 1, 4)), lowest(0), False


# ---- the equations of docs/formulation/mp2/mp2-densities.md ----------------------------------
def unrelaxed(x, t1, t2):
    """MPG-EQ-002"""
    d, zero = zeros(x.size, x.size), F(0)
    for i, j in itertools.product(x.hol, x.hol):
        d[i][j] = (-F(1, 2) * sum((t2.get((i, k, a, b), zero) * t2.get((j, k, a, b), zero)
                                   for k in x.hol for a in x.vir for b in x.vir), zero)
                   - sum((t1.get((i, a), zero) * t1.get((j, a), zero) for a in x.vir), zero))
    for a, b in itertools.product(x.vir, x.vir):
        d[a][b] = (F(1, 2) * sum((t2.get((i, j, a, c), zero) * t2.get((i, j, b, c), zero)
                                  for i in x.hol for j in x.hol for c in x.vir), zero)
                   + sum((t1.get((i, a), zero) * t1.get((i, b), zero) for i in x.hol), zero))
    for (i, a), t in t1.items():
        d[i][a] = d[a][i] = t
    return d


def theta(x, t2):
    """MPG-EQ-003, all orbitals as rows"""
    out = zeros(x.size, x.size)
    for (i, j, a, b), t in t2.items():
        if t:
            for r in range(x.size):
                out[r][i] += t * x.v[r, j, a, b]
                out[r][a] += t * x.v[i, j, r, b]
    return out


def four_index(g, dimension, matrices):
    """(pq|rs) with one coefficient matrix for each place, AO rows; None leaves an AO index."""
    size = [dimension] * 4
    for place, m in enumerate(matrices):
        if m is not None:
            size[place] = len(m[0])
            g = {key: sum((m[p][key[place]] * g[key[:place] + (p,) + key[place + 1:]] for p in range(dimension)
                           if m[p][key[place]]), F(0)) for key in itertools.product(*map(range, size))}
    return g


def spin_doubles(g, dimension, c, n, e, frozen):
    """Doubles of MP2-EQ-012 with spatial indices, same spin antisymmetrized. t[s, u][i, j, a, b] with i, a of spin s."""
    k = len(c[0][0])
    hol = [[i for i in range(n[s]) if i not in frozen[s]] for s in (ALPHA, BETA)]
    vir = [range(n[s], k) for s in (ALPHA, BETA)]
    t = {}
    for s, u in itertools.product((ALPHA, BETA), repeat=2):
        v = four_index(g, dimension, (c[s], c[s], c[u], c[u]))
        t[s, u] = {(i, j, a, b): (v[i, a, j, b] - (v[i, b, j, a] if s == u else 0)) / (e[s][i] + e[u][j] - e[s][a] - e[u][b])
                   for i in hol[s] for j in hol[u] for a in vir[s] for b in vir[u]}
    return hol, vir, t


def spin_blocks(g, dimension, c, n, e, frozen, singles=({}, {})):
    """MPG-EQ-007 and MPG-EQ-008: densities in the canonical orbitals c (AO rows), Theta with an AO row; the doubles."""
    k = len(c[0][0])
    hol, vir, t = spin_doubles(g, dimension, c, n, e, frozen)
    d, th = [zeros(k, k), zeros(k, k)], [zeros(dimension, k), zeros(dimension, k)]
    for s in (ALPHA, BETA):
        for u in (ALPHA, BETA):
            w, y = (F(1, 2) if s == u else F(1)), t[s, u]
            for i, j in itertools.product(hol[s], hol[s]):
                d[s][i][j] -= w * sum((y[i, m, a, b] * y[j, m, a, b] for m in hol[u] for a in vir[s] for b in vir[u]), F(0))
            for a, b in itertools.product(vir[s], vir[s]):
                d[s][a][b] += w * sum((y[i, j, a, q] * y[i, j, b, q] for i in hol[s] for j in hol[u] for q in vir[u]), F(0))
            v = four_index(g, dimension, (None, c[s], c[u], c[u]))
            for (i, j, a, b), value in y.items():
                for m in range(dimension):
                    th[s][m][i] += 2 * value * v[m, a, j, b]
                    th[s][m][a] += 2 * value * v[m, i, j, b]
        for (i, a), value in singles[s].items():
            for j in hol[s]:
                d[s][i][j] -= value * singles[s][j, a]
            for b in vir[s]:
                d[s][a][b] += value * singles[s][i, b]
            d[s][i][a] += value
            d[s][a][i] += value
    return d, th, t


# ---- references ------------------------------------------------------------------------------
def first_order(x):
    coupled, psi, _ = oracle(x)
    return coupled, psi, *amplitudes(x, psi)


def expectation(x, psi, p, q):
    """<Psi| {P+ Q} |Psi> for P, Q in one space, <0| {P+ Q} |Psi> + <Psi| {P+ Q} |0> otherwise: the places
    in which f_PQ enters the functional MP2-EQ-116. Psi is the first-order function without the reference."""
    image = lambda state: ((new, sign * y) for bits, y in state.items()
                           for sign, new in [act(((p, True), (q, False)), bits)] if sign)
    if (p in x.occ) == (q in x.occ):
        return sum((y * psi.get(b, F(0)) for b, y in image(psi)), F(0)) - F(p == q and p in x.occ) * inner(psi, psi)
    return sum((y * psi.get(b, F(0)) for b, y in image({x.reference: F(1)})), F(0)) + dict(image(psi)).get(x.reference, F(0))


def pair_energy(x, psi):
    """2 <0| V |doubles>: half the sum over t <IJ||AB>, from determinants."""
    doubles = {b: (sign, holes, particles) for b, (sign, holes, particles) in substitutions(x).items() if len(holes) == 2}
    return 2 * sum((sign * psi.get(b, F(0)) * x.v[holes + particles] for b, (sign, holes, particles) in doubles.items()), F(0))


def slope(function):
    """The derivative at zero of a polynomial of degree four, exact."""
    return (8 * (function(F(1)) - function(F(-1))) - (function(F(2)) - function(F(-2)))) / 12


# ---- transformations ---------------------------------------------------------------------------
def tr_001(name, x, psi, coupled, d, numbers):
    pairs = [(p, q) for p in range(x.size) for q in range(x.size)]
    check(f"TR-001 {name}: MPG-EQ-002 from operators on determinants", all(d[p][q] == expectation(x, psi, p, q) for p, q in pairs))
    shift = {b: psi.get(b, F(0)) + F(numbers.randint(-3, 3), 5) for b in substitutions(x)}
    t1, t2 = amplitudes(x, shift)
    dm = unrelaxed(x, t1, t2)
    value = F(1, 2) * sum((t * x.v[key] for key, t in t2.items()), F(0)) + sum(
        (dm[p][q] * x.f[p][q] for p, q in pairs), F(0))
    check(f"TR-001 {name}: MPG-EQ-001 at arbitrary amplitudes is the functional MP2-EQ-116",
          value == 2 * inner(coupled, shift) + inner(shift, cost(x, shift)))
    check(f"TR-001 {name}: that value is the second-order energy", value != inner(coupled, psi), "control")


def tr_002(name, x, frame, frozen, psi, th, numbers):
    """The orbitals are changed by C(1 + eta U) with one amplitude vector kept."""
    k, model = x.k, x.model
    u = [[[F(numbers.randint(-2, 2), 3) for _ in range(k)] for _ in range(k)] for _ in (ALPHA, BETA)]

    def moved(eta):
        turn = [times(c, [[F(p == q) + eta * m[p][q] for q in range(k)] for p in range(k)]) for c, m in zip(frame, u)]
        return pair_energy(Orbitals(model, turn, frozen), psi)

    whole = sum((th[s * k + r][s * k + p] * u[s][r][p] for s in (ALPHA, BETA) for r in range(k) for p in range(k)), F(0))
    reference = slope(moved)
    check(f"TR-002 {name}: MPG-EQ-003 is the derivative of the integrals along a change of all orbitals", whole == reference)
    if x.core:
        check(f"TR-002 {name}: columns of frozen orbitals are zero", not any(th[r][m] for r in range(x.size) for m in x.core))
        if any(any(row) for row in th) and any(x.spin(m) == x.spin(i) for m in x.core for i in x.hol):
            check(f"TR-002 {name}: rows of frozen orbitals are zero", any(th[m][i] for m in x.core for i in x.hol), "control")
    if any(any(row) for row in th):
        half = sum((th[s * k + r][s * k + p] * u[s][r][p] for s in (ALPHA, BETA) for r in range(k) for p in range(model.n[s])),
                   F(0))
        check(f"TR-002 {name}: the occupied columns alone", half != reference, "control")


def tr_003(name, x, coupled, psi, d, th):
    found = components(x, coupled, psi)
    singles, doubles = found["a"] + found["b"], found["aa"] + found["bb"] + found["ab"]
    k = x.k
    check(f"TR-003 {name}: trace of the correction zero for each spin",
          all(sum((d[s * k + p][s * k + p] for p in range(k)), F(0)) == 0 for s in (ALPHA, BETA)))
    check(f"TR-003 {name}: both traces of Theta are four times the doubles energy",
          sum((th[i][i] for i in x.hol), F(0)) == sum((th[a][a] for a in x.vir), F(0)) == 4 * doubles)
    contracted = sum((d[p][q] * x.f[p][q] for p in range(x.size) for q in range(x.size)), F(0))
    check(f"TR-003 {name}: contraction with f gives singles minus doubles", contracted == singles - doubles)


def redundant(x, d, th):
    """Largest element of MPG-EQ-005, Theta - Theta^T + 2 (f D - D f), in the active occupied and in the virtual space."""
    worst, every = {}, range(x.size)
    for label, space in (("active occupied", x.hol), ("virtual", x.vir)):
        worst[label] = F(0)
        for p, q in itertools.product(space, space):
            commutator = sum((x.f[p][r] * d[r][q] - d[p][r] * x.f[r][q] for r in every), F(0))
            worst[label] = max(worst[label], abs(th[p][q] - th[q][p] + 2 * commutator))
    return worst["active occupied"], worst["virtual"]


def rotations(x):
    """(name, whether two orbitals of one spin exist in it) for the active occupied and the virtual space"""
    return [(label, any(x.spin(p) == x.spin(q) for p, q in itertools.combinations(space, 2)))
            for label, space in (("active occupied", x.hol), ("virtual", x.vir))]


def refused(x, name, defects):
    """A control for each space that has a rotation: the check of one space must not stand for the other."""
    for (label, exists), defect in zip(rotations(x), defects):
        if exists:
            check(f"{name}, {label} space", defect != 0, "control")


def tr_004(name, x, psi, d, th, t1, t2, numbers):
    check(f"TR-004 {name}: MPG-EQ-005 for the active occupied and the virtual space", redundant(x, d, th) == (0, 0))
    if any(t2.values()):
        shifted = amplitudes(x, {b: psi.get(b, F(0)) + F(numbers.randint(1, 3), 7) for b in substitutions(x)})
        refused(x, f"TR-004 {name}: MPG-EQ-005 for amplitudes that do not solve their equation",
                redundant(x, unrelaxed(x, *shifted), theta(x, shifted[1])))
    if any(t1.values()):
        # H0 does not mix singles and doubles: the relation cannot see that one of the two sets is missing.
        parts = [redundant(x, unrelaxed(x, {}, t2), th), redundant(x, unrelaxed(x, t1, {}), theta(x, {}))]
        check(f"TR-004 {name}: MPG-EQ-005 for the doubles alone and for the singles alone", parts == [(0, 0)] * 2)
        cut = [[y if (p in x.occ) == (q in x.occ) else F(0) for q, y in enumerate(row)] for p, row in enumerate(d)]
        refused(x, f"TR-004 {name}: MPG-EQ-005 without the occupied-virtual block", redundant(x, cut, th))


def tr_005(name, model, frozen, x, d, th, numbers):
    frame = turned(model, frozen, numbers)
    y = Orbitals(model, frame, frozen)
    _, _, t1, t2 = first_order(y)
    d_turned, th_turned, k = unrelaxed(y, t1, t2), theta(y, t2), x.k
    u = zeros(x.size, x.size)
    for s in (ALPHA, BETA):
        for p, row in enumerate(times(transposed(model.frame[s]), frame[s])):
            u[s * k + p][s * k:(s + 1) * k] = row
    rotate = lambda a: times(transposed(u), times(a, u))
    check(f"TR-005 {name}: MPG-EQ-006 for D and Theta", d_turned == rotate(d) and th_turned == rotate(th))
    check(f"TR-005 {name}: f is not diagonal in the rotated orbitals, and MPG-EQ-005 holds there",
          any(y.f[p][q] for part in (y.hol, y.vir) for p, q in itertools.combinations(part, 2))
          and redundant(y, d_turned, th_turned) == (0, 0))
    check(f"TR-005 {name}: the matrices themselves do not change", d_turned != d or not any(map(any, d)), "control")


def tr_006(name, model, frozen, x, d, th, with_singles=True):
    k = model.k
    singles = []
    for s in (ALPHA, BETA):
        field = mean_field(model.g, model.n, k, s)
        f, e = congruent(model.frame[s], [[p + q for p, q in zip(*rows)] for rows in zip(model.h, field)]), model.levels[s]
        singles.append({(i, a): f[i][a] / (e[i] - e[a]) for i in range(model.n[s]) if i not in frozen[s]
                        for a in range(model.n[s], k)} if with_singles else {})
    d_block, th_block, _ = spin_blocks(model.g, k, model.frame, model.n, model.levels, frozen, singles)
    ok_d = ok_t = True
    for s in (ALPHA, BETA):
        part = lambda a: [row[s * k:(s + 1) * k] for row in a[s * k:(s + 1) * k]]
        ok_d = ok_d and d_block[s] == part(d)
        ok_t = ok_t and times(transposed(model.frame[s]), th_block[s]) == part(th)
    check(f"TR-006 {name}: MPG-EQ-007 equals the spin-orbital densities", ok_d)
    check(f"TR-006 {name}: MPG-EQ-008 with an AO row, transformed, equals the spin-orbital Theta", ok_t)
    if model.frame[0] != model.frame[1]:
        check(f"TR-006 {name}: the two spins have the same densities", d_block[0] != d_block[1], "control")


def tr_007(count):
    model = closed_shell(2, 3, 22, F(0))
    frozen, k, n = lowest(count), model.k, model.n[0]
    name, c, e = f"closed shell (2,2) in 5, {count} frozen", model.frame[0], model.levels[0]
    x = Orbitals(model, model.frame, frozen)
    coupled, psi, t1, t2 = first_order(x)
    d, th = unrelaxed(x, t1, t2), theta(x, t2)
    hol, vir = range(count, n), range(n, k)
    g = transformed(model.g, k, c, c)
    t = {(i, j, a, b): g[i, a, j, b] / (e[i] + e[j] - e[a] - e[b]) for i in hol for j in hol for a in vir for b in vir}
    tt = {(i, j, a, b): 2 * y - t[i, j, b, a] for (i, j, a, b), y in t.items()}
    ds, ths, half = zeros(k, k), zeros(k, k), four_index(model.g, k, (None, c, c, c))
    for i, j in itertools.product(hol, hol):
        ds[i][j] = -2 * sum((tt[i, m, a, b] * t[j, m, a, b] for m in hol for a in vir for b in vir), F(0))
    for a, b in itertools.product(vir, vir):
        ds[a][b] = 2 * sum((tt[i, j, a, q] * t[i, j, b, q] for i in hol for j in hol for q in vir), F(0))
    for (i, j, a, b), y in tt.items():
        for m in range(k):
            ths[m][i] += 4 * y * half[m, a, j, b]
            ths[m][a] += 4 * y * half[m, i, j, b]
    total = lambda a: [[a[p][q] + a[k + p][k + q] for q in range(k)] for p in range(k)]
    check(f"TR-007 {name}: MPG-EQ-009, D summed over the spins", ds == total(d))
    check(f"TR-007 {name}: MPG-EQ-009, Theta summed over the spins", times(transposed(c), ths) == total(th))
    check(f"TR-007 {name}: energy MP2-EQ-006 from the same combination",
          sum((tt[key] * g[key[0], key[2], key[1], key[3]] for key in t), F(0)) == inner(coupled, psi))


def tr_008(name, model, frozen, coupled, psi, d, numbers, ranks=(1, 2)):
    """h -> h + eta V with the orbitals kept: <0|V|0> and the derivative of the first-order equation, by determinants.
    `ranks`: the numbers of holes that the functional contains."""
    x, k = Orbitals(model, model.frame, frozen), model.k
    v = zeros(x.size, x.size)
    for s in (ALPHA, BETA):
        for p, q in itertools.combinations_with_replacement(range(k), 2):
            v[s * k + p][s * k + q] = v[s * k + q][s * k + p] = F(numbers.randint(-4, 4), 3)
    space = {b: y for b, y in substitutions(x).items() if len(y[1]) in ranks}
    change = {}
    for a, i in itertools.product(x.vir, x.hol):  # the coupling V|0> with singles
        sign, bits = act(((a, True), (i, False)), x.reference)
        if 1 in ranks:
            add(change, bits, sign * v[a][i])
    image = cost(x, psi, v)  # the change of H0, projected on the active space
    level = {b: cost(x, {b: F(1)})[b] for b in space}  # canonical orbitals: H0 is diagonal
    slope_psi = {b: -(change.get(b, F(0)) + image.get(b, F(0))) / level[b] for b in space}
    every = range(x.size)
    mean = one_body(v, itertools.product(every, every), {x.reference: F(1)}).get(x.reference, F(0))
    reference = inner(change, psi) + inner(coupled, slope_psi)
    value = sum((d[p][q] * v[p][q] for p in range(x.size) for q in range(x.size)), F(0))
    whole = sum(((F(p == q and p in x.occ) + d[p][q]) * v[p][q] for p in every for q in every), F(0))
    check(f"TR-008 {name}: MPG-EQ-010 at fixed orbitals, correlation part and total", value == reference and whole == mean + reference)
    if any(any(row) for row in d):
        blocks = sum((d[p][q] * v[p][q] for p in x.occ for q in x.occ), F(0))
        check(f"TR-008 {name}: the occupied block alone", blocks != reference, "control")


def doubles_only():
    """RHF and UHF before convergence: f_IA is not zero and the functional has no singles, MPG-AS-001."""
    numbers = random.Random(92)
    for name, model, count in (("closed shell (2,2) in 4, no singles", closed_shell(2, 2, 21, F(1, 16)), 0),
                               ("closed shell (2,2) in 4, no singles, one frozen", closed_shell(2, 2, 21, F(1, 16)), 1),
                               ("(3,2) in 5, no singles", open_shell(2, 2, 11), 0),
                               ("(3,2) in 5, no singles, one frozen", open_shell(2, 2, 11), 1)):
        frozen = lowest(count)
        x = Orbitals(model, model.frame, frozen)
        coupled, psi, t1, t2 = first_order(x)
        pairs = {b: y for b, y in psi.items() if len(substitutions(x)[b][1]) == 2}
        d, th = unrelaxed(x, {}, t2), theta(x, t2)
        check(f"{name}: f couples occupied and virtual orbitals, D does not",
              any(t1.values()) and not any(d[i][a] or d[a][i] for i in x.occ for a in x.vir))
        check(f"TR-003 {name}: contraction with f gives minus the doubles energy",
              sum((d[p][q] * x.f[p][q] for p in range(x.size) for q in range(x.size)), F(0)) == -inner(coupled, pairs))
        check(f"TR-004 {name}: MPG-EQ-005 for the active occupied and the virtual space", redundant(x, d, th) == (0, 0))
        tr_006(name, model, frozen, x, d, th, with_singles=False)
        tr_008(name, model, frozen, coupled, pairs, d, numbers, ranks=(2,))


def main():
    numbers = random.Random(91)
    for name, model, frozen, singles in cases():
        x = Orbitals(model, model.frame, frozen)
        coupled, psi, t1, t2 = first_order(x)
        d, th = unrelaxed(x, t1, t2), theta(x, t2)
        check(f"{name}: singles are {'present' if singles else 'absent'}, f is diagonal in both spaces",
              any(t1.values()) == singles and all(x.f[p][q] == 0 for part in (x.occ, x.vir) for p in part for q in part if p != q))
        tr_001(name, x, psi, coupled, d, numbers)
        tr_002(name, x, model.frame, frozen, psi, th, numbers)
        tr_003(name, x, coupled, psi, d, th)
        tr_004(name, x, psi, d, th, t1, t2, numbers)
        if all(list(core) == list(range(len(core))) for core in frozen):
            tr_005(name, model, frozen, x, d, th, numbers)
        tr_006(name, model, frozen, x, d, th)
        tr_008(name, model, frozen, coupled, psi, d, numbers)
    for count in (0, 1):
        tr_007(count)
    doubles_only()
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
