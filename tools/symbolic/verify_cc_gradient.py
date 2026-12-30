#!/usr/bin/env python3
"""Verification of docs/derivations/gradients/coupled-cluster-gradients.md and
of the part of docs/derivations/gradients/orbital-response.md with an
occupied-virtual block, CCG-TR-013 to 020.

Integers and fractions, nothing is rounded, every difference must vanish.
Finite evidence for the sizes and random numbers run, not a proof for every
size. A line marked control is a comparison that must NOT hold.

Models with a solution: the amplitudes and the Fock matrix are chosen first; the
two-electron numbers are then determined so that the amplitudes solve the CCSD
equations. Multipliers and response equation are solved exactly.

The reference for a derivative carries the first derivative of h, <||> and the
overlap through the calculation: turns of the orbitals from the conditions of
the determinant and of the frozen core, amplitudes from the residual CC-EQ-008,
009, triples from CC-EQ-030, then the energy. It uses no multiplier, no density
and no response equation.

Transformations (source -> target; assumptions):
CCG-TR-013  RSP-EQ-126 to 129 -> RSP-EQ-028 to 030; RSP-AS-008.
CCG-TR-014  CCG-EQ-161 -> CCG-EQ-064, RSP-EQ-013, 014, 016 with a CC density;
            CCG-AS-001, 002, 004, RSP-AS-001 to 003, 005 to 008.
CCG-TR-015  CCG-EQ-163 -> CCG-EQ-061 to 063; the same.
CCG-TR-016  CCG-EQ-164 -> CCG-EQ-067, first order only; the same.
CCG-TR-017  CCG-EQ-165 -> CCG-EQ-068, 069; CC-AS-003.
CCG-TR-018  CCG-EQ-166 to 168 -> CCG-EQ-070; none.
CCG-TR-019  CCG-EQ-162 -> CCG-EQ-065, 066; real integrals.
CCG-TR-020  Two active electrons; CCG-AS-001, 002.

Real numbers throughout. No dropped overlap mode.

Usage: verify_cc_gradient.py [--only N ...]
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import sys
from fractions import Fraction

from verify_cc import (
    HALF, QUARTER, Blocks, Numbers, antisymmetrized, both_spins, check, closed_model, cut, dressing, ein, exponential,
    fock, inner, lin, nonzero, operator, perm, reference_energy, scalar, shifted, spin_orbital, string, swap, t_terms,
    trace, transform, vacuum, with_exchange,
)
from verify_cc_multipliers import (
    Dual, Multipliers, along, block_densities, block_order, closed_densities, closed_multiplier_residual,
    densities, order_one, pair_units, pairing, raw_densities, run_parts, slope, slopes, solution, solve_multipliers,
    solving_hamiltonian, theta_from, transposed, wedge,
)
from verify_cc_triples_gradient import (
    closed_triples, converted, triples_arrays, triples_densities, triples_energy, triples_source,
)


def full_contraction(a, b):
    names = "PQRS"[: len(next(iter(a), next(iter(b), ())))]
    return scalar(ein(f"{names},{names}->", a, b))


def commutator(a, b):
    return lin(1, ein("PR,RQ->PQ", a, b), -1, ein("PR,RQ->PQ", b, a))


def response_map(density, g):
    """G[D], RSP-EQ-001 in spin orbitals: sum D_PQ <RP||SQ>"""
    return ein("PQ,RPSQ->RS", density, g)


def symmetric_pairs(pairs, factor=1):
    return {k: factor for p, q in pairs for k in ((p, q), (q, p))}


SIXTH, THIRD = Fraction(1, 6), Fraction(1, 3)


# Models ----------------------------------------------------------------------


class Model:
    """A determinant with its orbitals, conditions and a CC solution.

    turns: one entry for each condition of the determinant, (moved, both):
    the pairs (virtual, occupied) of spin orbitals that turn together, and the
    pairs of the same orbitals in every spin, occupied and virtual or not."""

    def __init__(self, spin, occupied, frozen, virtual, turns):
        self.spin, self.occ, self.frozen, self.virt, self.turns = spin, occupied, frozen, virtual, turns
        self.active = [i for i in occupied if i not in frozen]
        self.n = {(i, i): 1 for i in occupied}
        self.every = [*occupied, *virtual]
        self.cores = [(i, k) for i in frozen for k in self.active if spin[i] == spin[k]]

    def allowed(self, key):
        half = len(key) // 2
        return sum(self.spin[p] for p in key[:half]) == sum(self.spin[p] for p in key[half:])

    def keep(self, t):
        return {k: x for k, x in t.items() if self.allowed(k)}

    def random_amplitudes(self, numbers):
        return self.keep(numbers.singles(self.active, self.virt)), numbers.antisymmetric(self.active, self.virt, self.allowed)

    def finish(self, f, g, t):
        """The solution for given f, <||> and amplitudes"""
        self.f, self.g, self.t = f, g, t
        self.h = lin(1, f, -1, fock({}, g, self.occ))
        self.l = solve_multipliers(self.h, g, t, self.occ, self.virt, self.active)
        t3, q, parts = triples_arrays(f, g, *t, self.active, self.virt)
        self.source = triples_source(f, g, t3, q, self.active, self.virt)
        self.l_triples = solve_multipliers(self.h, g, t, self.occ, self.virt, self.active, self.source)
        self.triples = triples_densities(*t, t3, q)
        self.e_triples = sum(parts)
        return self

    def model_densities(self, triples):
        """D0 and Gamma_c of the model, by the rules of the conventions"""
        one, two = densities(*self.t, *(self.l_triples if triples else self.l), self.occ, self.virt)
        if triples:
            one, two = lin(1, one, 1, self.triples[0]), lin(1, two, 1, self.triples[1])
        return one, two


def spin_units(m, kinds):
    """Units of <PQ||RS> = <RS||PQ> with spin conservation; kinds are sets of index lists"""
    out, seen = [], set()
    for (a, b), (c, d) in kinds:
        for p, q, r, s in itertools.product(a, b, c, d):
            if p == q or r == s or not m.allowed((p, q, r, s)):
                continue
            unit = {(p, q, r, s): 1, (q, p, r, s): -1, (p, q, s, r): -1, (q, p, s, r): 1}
            unit = {**unit, **perm(unit, 2, 3, 0, 1)}
            name = frozenset(unit)
            if name not in seen:
                seen.add(name)
                out.append(({}, unit))
    return out


def spin_integrals(m, numbers):
    """Random <PQ||RS> from real repulsion integrals, spin conserved"""
    size = len(m.every)
    return m.keep(antisymmetrized(numbers.chemist(size)))


def spin_operator(m, numbers, flip):
    """Random W_PQRS, antisymmetric in each pair and symmetric under their exchange, every unit a number of
    its own. flip: unchanged if the spins are exchanged at all four indices, for RHF"""
    w = lin(*(x for _, unit in spin_units(m, [((m.every, m.every), (m.every, m.every))]) for x in (numbers(), unit)))
    if flip:
        half = len(m.every) // 2
        w = lin(1, w, 1, {tuple((p + half) % (2 * half) for p in k): x for k, x in w.items()})
    return w


def cyclic(m, w):
    """W_PQRS + W_PRSQ + W_PSQR for alpha alone, zero for antisymmetrized real repulsion integrals"""
    w = cut(w, *[[p for p in m.every if not m.spin[p]]] * 4)
    return lin(1, w, 1, perm(w, 0, 3, 1, 2), 1, perm(w, 0, 2, 3, 1))


def unrestricted(seed):
    """alpha: 0 frozen, 1 2 active, 3 4 virtual; beta: 5 frozen, 6 active, 7 8 virtual"""
    spin = {p: int(p > 4) for p in range(9)}
    occupied, virtual = [0, 1, 2, 5, 6], [3, 4, 7, 8]
    turns = [([(a, i)], [(a, i)]) for i in occupied for a in virtual if spin[a] == spin[i]]
    m = Model(spin, occupied, [0, 5], virtual, turns)
    levels = dict(zip(range(9), (-15, -8, -6, 3, 5, -13, -7, 2, 6)))
    return solved_model(m, {(p, p): x for p, x in levels.items()}, seed)


def restricted_open(seed):
    """Common orbitals: 0 closed and frozen, 1 closed, 2 open, 3 4 virtual; beta has the numbers + 5"""
    spin = {p: int(p > 4) for p in range(10)}
    occupied, virtual = [0, 1, 2, 5, 6], [3, 4, 7, 8, 9]
    both = lambda r, p: [(r, p), (r + 5, p + 5)]
    turns = [(both(r, p), both(r, p)) for p in (0, 1) for r in (3, 4)]
    turns += [([(r, 2)], both(r, 2)) for r in (3, 4)] + [([(7, p + 5)], both(2, p)) for p in (0, 1)]
    m = Model(spin, occupied, [0, 5], virtual, turns)
    f = {(p, p): x for p, x in zip(range(10), (-15, -9, -5, 3, 6, -14, -7, 1, 4, 8))}
    # closed-virtual blocks opposite in the spins, the other conditions zero, CC-EQ-026
    for p, r, x in ((0, 3, 1), (0, 4, -2), (1, 3, 2), (1, 4, 1)):
        f.update(symmetric_pairs([(p, r)], x))
        f.update(symmetric_pairs([(p + 5, r + 5)], -x))
    return solved_model(m, f, seed)


def solved_model(m, f, seed):
    numbers = Numbers(seed, False, 1)
    g, t = spin_integrals(m, numbers), m.random_amplitudes(numbers)
    o, v = m.active, m.virt
    unknown = [u for u in pair_units(o, v) if all(m.allowed(k) for k in u[1])]
    unknown += spin_units(m, [((o, o), (o, v))])
    f, g = solving_hamiltonian(f, g, t, m.occ, v, o, unknown)
    return m.finish(f, g, t)


def restricted_closed(seed):
    """Spatial orbitals: 0 frozen, 1 2 active, 3 4 virtual; beta has the numbers + 5"""
    n = 5
    numbers = Numbers(seed, False, 1)
    spatial, active, virtual = range(3), (1, 2), (3, 4)
    _, chem, t1, t2, _, _ = closed_model(3, 2, seed, 1)
    t1, t2 = cut(t1, active, virtual), cut(t2, active, active, virtual, virtual)
    spin = {p: int(p >= n) for p in range(2 * n)}
    pair = lambda r, p: [(r, p), (r + n, p + n)]
    turns = [(pair(r, p), pair(r, p)) for p in spatial for r in virtual]
    m = Model(spin, [0, 1, 2, 5, 6, 7], [0, 5], [3, 4, 8, 9], turns)
    f = {(p, p): x for p, x in enumerate((-15, -8, -6, 3, 5))}

    def lift(x):
        return both_spins({}, x, {}, {}, spatial, virtual).chem

    units, seen = [], set()
    for p, q, r, s in [*itertools.product(active, virtual, active, virtual), *itertools.product(active, active, active, virtual)]:
        same = {(p, q, r, s), (q, p, r, s), (p, q, s, r), (q, p, s, r)}
        same |= {(c, d, a, b) for a, b, c, d in same}
        if frozenset(same) not in seen:
            seen.add(frozenset(same))
            units.append((dict.fromkeys(same, 1)))
    both = both_spins({}, chem, t1, t2, spatial, virtual)
    relabel = lambda x: {tuple(order[p] for p in k): value for k, value in x.items()}
    order = {p: p for p in range(2 * n)}  # both_spins numbers beta from n on, occupied first, as here
    t = relabel(both.t1), relabel(both.t2)
    f_so = lin(1, f, 1, shifted(f, n, n))
    unknown = [({}, antisymmetrized(lift(x))) for x in units]
    start = antisymmetrized(both.chem)
    f_so, g = solving_hamiltonian(f_so, start, t, m.occ, m.virt, m.active, unknown)
    m.finish(f_so, g, t)
    m.closed = (f, spatial_integrals(g, n), t1, t2, spatial, range(3, 5), range(1, 3))
    m.numbers = numbers
    return m


def spatial_integrals(g, n):
    """(pr|qs) from the opposite-spin block of <pq||rs>"""
    return {(p, r, q - n, s - n): x for (p, q, r, s), x in g.items() if p < n <= q and r < n <= s}


# Reference derivative --------------------------------------------------------


def first_change(matrix, t):
    """sum over the places of t with one index changed by the matrix M[R, P]"""
    if len(next(iter(t))) == 2:
        return lin(1, ein("RP,RQ->PQ", matrix, t), 1, ein("RQ,PR->PQ", matrix, t))
    return lin(
        1, ein("XP,XQRS->PQRS", matrix, t), 1, ein("XQ,PXRS->PQRS", matrix, t),
        1, ein("XR,PQXS->PQRS", matrix, t), 1, ein("XS,PQRX->PQRS", matrix, t),
    )


def turn(pairs):
    return {k: s for r, p in pairs for k, s in (((r, p), 1), ((p, r), -1))}


def turn_conditions(m, f):
    """f_ai of UHF, g_rp of RSP-EQ-012: sums over the spins that a common turn moves"""
    return [sum(f.get(pair, 0) for pair in moved) for moved, _ in m.turns]


def core_conditions(m, f):
    return [f.get(pair, 0) for pair in m.cores]


def fock_change(m, h_x, g_x):
    return fock(h_x, g_x, m.occ)


def orbital_turns(m, h_x, g_x, s_x, fixed=None):
    """The changes of h and <||> with orbitals that follow. Two steps: common turns
    between the classes, which move the orbitals of both spins for RHF and ROHF, from the
    conditions of the determinant; then turns between frozen and active orbitals of each
    spin alone. Returns the result and the Fock matrix after the first step.
    `fixed`: given common turns, the determinant is then not stationary."""

    def change(matrix, start):
        if not matrix:
            return start
        return lin(1, start[0], 1, first_change(matrix, m.h)), lin(1, start[1], 1, first_change(matrix, m.g))

    def follow(start, units, read):
        right = read(m, fock_change(m, *start))
        columns = [read(m, fock_change(m, *change(u, ({}, {})))) for u in units]
        factors = solution([list(row) for row in zip(*columns)], [-x for x in right])
        return change(lin(*(y for x, u in zip(factors, units) for y in (x, u))), start)

    start = change(lin(-HALF, s_x), (h_x, g_x))
    if fixed is None:
        start = follow(start, [turn(both) for _, both in m.turns], turn_conditions)
    else:
        start = change(fixed, start)
    return follow(start, [turn([pair]) for pair in m.cores], core_conditions), fock_change(m, *start)


def amplitude_change(m, h1, g1):
    """t^x from the derivative of the residual"""
    singles = [(i, a) for i in m.active for a in m.virt if m.allowed((i, a))]
    doubles = [(*i, *a) for i in itertools.combinations(m.active, 2) for a in itertools.combinations(m.virt, 2)]
    doubles = [k for k in doubles if m.allowed(k)]

    def pack(pair):
        return [pair[0].get(k, 0) for k in singles] + [pair[1].get(k, 0) for k in doubles]

    def unpack(numbers):
        one, two = dict(zip(singles, numbers)), {}
        for (i, j, a, b), x in zip(doubles, numbers[len(singles):]):
            two.update({(i, j, a, b): x, (j, i, a, b): -x, (i, j, b, a): -x, (j, i, b, a): x})
        return nonzero(one), nonzero(two)

    size = len(singles) + len(doubles)
    columns = []
    for place in range(size):
        moved = [along(x, y) for x, y in zip(m.t, unpack([int(k == place) for k in range(size)]))]
        columns.append([slope(x) for x in pack(spin_orbital(m.h, m.g, *moved, m.occ, m.virt)[1:])])
    right = [-slope(x) for x in pack(spin_orbital(along(m.h, h1), along(m.g, g1), *m.t, m.occ, m.virt)[1:])]
    return unpack(solution([list(row) for row in zip(*columns)], right))


def energy_slopes(m, h1, g1, change):
    """Derivatives of E_CCSD and of E_CCSD(T)"""
    h, g = along(m.h, h1), along(m.g, g1)
    t = [along(x, y) for x, y in zip(m.t, change)]
    first = slope(spin_orbital(h, g, *t, m.occ, m.virt)[0])
    f = fock(h, g, m.occ)
    return first, first + slope(triples_energy(f, g, *t, m.active, m.virt))


# Response and assembly -------------------------------------------------------


class Relaxed:
    """RSP-EQ-028, 029 or 013, 014, 016, 018 at a stationary determinant, then the generalized matrix"""

    def __init__(self, m, one, two, core=True, commute=True, overwrite=False):
        f, g = m.f, m.g
        theta = theta_from(two, g)
        prime = dict(one)
        for i, k in m.cores if core else ():
            x = theta.get((i, k), 0) + 2 * sum(f.get((i, a), 0) * one.get((a, k), 0) for a in m.virt)
            prime.update(symmetric_pairs([(i, k)], x / Fraction(2 * (f[k, k] - f[i, i]))))
        prime = nonzero(prime)
        product, two_electron = commutator(f, prime), response_map(prime, g)
        y = []
        for moved, _ in m.turns:
            total = 0
            for a, i in moved:
                total += HALF * (theta.get((i, a), 0) - theta.get((a, i), 0)) - two_electron.get((a, i), 0)
                if commute:
                    total -= product.get((a, i), 0)
            y.append(total)
        columns = []
        for moved, _ in m.turns:
            z = symmetric_pairs(moved)
            left, right = commutator(f, z), response_map(z, g)
            columns.append([
                sum(left.get(pair, 0) for pair in both) + sum(right.get(pair, 0) for pair in go) for go, both in m.turns
            ])
        self.matrix = [list(row) for row in zip(*columns)]
        self.z = solution(self.matrix, y)
        big_z = lin(*(x for number, (moved, _) in zip(self.z, m.turns) for x in (number, symmetric_pairs(moved))))
        if overwrite:
            prime = lin(1, cut(prime, m.occ, m.occ), 1, cut(prime, m.virt, m.virt))
        self.density = lin(1, prime, 1, big_z)
        self.theta, self.prime = theta, prime
        self.x = generalized(m, theta, self.density)
        self.omega = lin(QUARTER, self.x, QUARTER, transposed(self.x))


def generalized(m, theta, density):
    """RSP-EQ-002 with orbital rows"""
    return lin(
        1, theta, 2, ein("RQ,QP->RP", m.f, lin(1, m.n, 1, density)),
        2, ein("RQ,QP->RP", response_map(density, m.g), m.n),
    )


def assembled(m, density, two, omega, h_x, g_x, s_x):
    """CCG-EQ-064 without the nuclear term and the dropped modes"""
    trace_x = fock({}, g_x, m.occ)
    return (
        full_contraction(lin(1, m.n, 1, density), h_x) + reference_energy({}, g_x, m.occ)
        + full_contraction(density, trace_x) + QUARTER * full_contraction(two, g_x)
        - (full_contraction(omega, s_x) if s_x else 0)
    )


def matrices(m, density, two):
    """CCG-EQ-061"""
    return lin(1, m.n, 1, density), lin(1, wedge(m.n, m.n), 1, wedge(density, m.n), 1, wedge(m.n, density), 1, two)


def random_change(m, numbers, kind):
    """h^x, <||>^x, S^x that keep the kind of the determinant"""
    n = len(m.every)
    if kind == "RHF":
        half = n // 2
        double = lambda x: lin(1, x, 1, shifted(x, half, half))
        chem = both_spins({}, numbers.chemist(half), {}, {}, range(3), range(3, 5)).chem
        return double(numbers.hermitian(half)), antisymmetrized(chem), double(numbers.hermitian(half))
    s_x = m.keep(numbers.hermitian(n))
    if kind == "ROHF":
        one = numbers.hermitian(n // 2)
        s_x = lin(1, one, 1, shifted(one, n // 2, n // 2))
    return m.keep(numbers.hermitian(n)), spin_integrals(m, numbers), s_x


STORE = {}


def models():
    if not STORE:
        STORE.update({"UHF": unrestricted(1401), "ROHF": restricted_open(1402), "RHF": restricted_closed(1403)})
    return STORE


# CCG-TR-013 ------------------------------------------------------------------


def tr_013():
    # Arbitrary Theta and D0, no solution of anything: RSP-EQ-126, 129 at a residual
    numbers = Numbers(1301, False, 2)
    frozen, active, virtual = [0], [1, 2], [3, 4, 5]
    occupied, n = frozen + active, 6
    g = antisymmetrized(numbers.chemist(n))
    f = {(p, p): x for p, x in enumerate((-11, -8, -5, 2, 4, 7))}
    for i, a in itertools.product(occupied, virtual):
        f.update(symmetric_pairs([(i, a)], numbers()))
    f = nonzero(f)
    moving = active + virtual
    d0 = cut(numbers.hermitian(n), moving, moving)
    theta = {(r, p): numbers() for r in range(n) for p in moving}
    z = {(a, i): numbers() for a in virtual for i in occupied}
    big_z = nonzero(lin(1, z, 1, transposed(z)))
    count = {(i, i): 1 for i in occupied}

    def prepared(f, d0):
        prime = dict(d0)
        for i, k in itertools.product(frozen, active):
            x = theta[i, k] + 2 * sum(f.get((i, a), 0) * d0.get((a, k), 0) for a in virtual)
            prime.update(symmetric_pairs([(i, k)], Fraction(x, 2 * (f[k, k] - f[i, i]))))
        return nonzero(prime)

    def right_side(f, prime):
        a, b = commutator(f, prime), response_map(prime, g)
        return {
            (p, i): HALF * (theta.get((i, p), 0) - theta.get((p, i), 0)) - a.get((p, i), 0) - b.get((p, i), 0)
            for p in virtual for i in occupied
        }

    def image(f, big_z):
        b = response_map(big_z, g)
        return {(a, i): (f[a, a] - f[i, i]) * big_z.get((a, i), 0) + b.get((a, i), 0) for a in virtual for i in occupied}

    prime = prepared(f, d0)
    density = lin(1, prime, 1, big_z)
    x = lin(
        1, theta, 2, ein("RQ,QP->RP", f, lin(1, count, 1, density)), 2, ein("RQ,QP->RP", response_map(density, g), count)
    )
    difference = lin(1, x, -1, transposed(x))
    rest = lin(1, right_side(f, prime), -1, image(f, big_z))
    levels = {(p, p): f[p, p] for p in range(n)}
    want = lin(
        2, commutator(lin(1, f, -1, levels), lin(1, count, 1, big_z)), -2, rest, 2, transposed(rest)
    )
    # Inside the active spaces the relation MPG-EQ-005 is not fulfilled by random numbers; its left side is added
    relation = lin(1, theta, -1, transposed(theta), 2, commutator(f, prime))
    want = lin(1, want, 1, cut(relation, active, active), 1, cut(relation, virtual, virtual))
    check("RSP-EQ-028, 029, 129 at a residual, every element, any z", difference == want and bool(rest))
    # RSP-EQ-127 at f_ia = 0
    f0 = levels
    without = {k: value for k, value in d0.items() if (k[0] in occupied) == (k[1] in occupied)}
    block = lin(1, d0, -1, without)
    left = right_side(f0, prepared(f0, d0))
    right = lin(1, right_side(f0, prepared(f0, without)), -1, image(f0, block))
    check("RSP-EQ-127: the block as -A d in the right-hand side", nonzero(left) == right and bool(block))
    # RSP-EQ-128, 030: closed shell with f_ia not zero, quantities summed over the spins
    size = 5
    occ, vir = [0, 1, 2], [3, 4]
    chem = numbers.chemist(size)
    f = {(p, p): value for p, value in enumerate((-11, -8, -5, 2, 4))}
    for i, a in itertools.product(occ, vir):
        f.update(symmetric_pairs([(i, a)], numbers() or 1))
    d0 = cut(numbers.hermitian(size), [1, 2, 3, 4], [1, 2, 3, 4])  # of one spin
    theta_one = {(r, p): numbers() for r in range(size) for p in (1, 2, 3, 4)}
    both = lambda t: lin(1, t, 1, shifted(t, size, size))
    g_so = antisymmetrized(both_spins({}, chem, {}, {}, occ, vir).chem)

    def bar_g(d):
        """G-bar of RSP-EQ-006 with real integrals"""
        return lin(1, ein("lk,mnlk->mn", d, chem), -HALF, ein("lk,mlnk->mn", d, chem))

    def core(theta, d, f):
        out = dict(d)
        for k in (1, 2):
            value = theta.get((0, k), 0) + 2 * sum(f.get((0, a), 0) * d.get((a, k), 0) for a in vir)
            out.update(symmetric_pairs([(0, k)], Fraction(value, 2 * (f[k, k] - f[0, 0]))))
        return nonzero(out)

    one = core(theta_one, d0, f)
    summed_theta, summed = lin(2, theta_one), core(lin(2, theta_one), lin(2, d0), f)
    check("RSP-EQ-028 with spin sums", summed == lin(2, one))
    spin_c, spin_g = commutator(both(f), both(one)), response_map(both(one), g_so)
    c, bar = commutator(f, summed), bar_g(summed)
    ok = True
    for a, i in itertools.product(vir, occ):
        y_alpha = HALF * (theta_one.get((i, a), 0) - theta_one.get((a, i), 0)) - spin_c.get((a, i), 0) - spin_g.get((a, i), 0)
        y = HALF * (summed_theta.get((i, a), 0) - summed_theta.get((a, i), 0)) - c.get((a, i), 0) - 2 * bar.get((a, i), 0)
        ok &= 2 * y_alpha == y
    check("RSP-EQ-030: right-hand side is twice that of one spin", ok)
    z = nonzero({(a, i): numbers() for a in vir for i in occ})
    z_one = lin(1, z, 1, transposed(z))
    spin_g, bar = response_map(both(z_one), g_so), bar_g(lin(2, z_one))
    ok = all(2 * spin_g.get((a, i), 0) == 2 * bar.get((a, i), 0) for a in vir for i in occ)
    check("RSP-EQ-030: two-electron part of the left-hand side", ok and any(bar.get((a, i), 0) for a in vir for i in occ))


# CCG-TR-014 to 016 -----------------------------------------------------------


def tr_014():
    for number, (name, m) in enumerate(models().items()):
        change = random_change(m, Numbers(1410 + number, False, 1), name)
        (h1, g1), _ = orbital_turns(m, *change)
        exact = energy_slopes(m, h1, g1, amplitude_change(m, h1, g1))
        check(f"{name}: E_(T) and f_ia as wanted", m.e_triples != 0 and bool(cut(m.f, m.occ, m.virt)) == (name == "ROHF"))
        for triples in (False, True):
            model = "CCSD(T)" if triples else "CCSD"
            one, two = m.model_densities(triples)
            relaxed = Relaxed(m, one, two)
            check(f"{name} {model}: D0 has an occupied-virtual block", bool(cut(one, m.occ, m.virt)))
            symmetric = relaxed.x == transposed(relaxed.x)
            if name == "ROHF":  # one matrix for both spins
                summed = common(relaxed.x)
                symmetric = summed == transposed(summed)
            check(f"{name} {model}: generalized matrix symmetric", symmetric)
            total = assembled(m, relaxed.density, two, relaxed.omega, *change)
            check(f"CCG-EQ-064: total derivative, {name}, {model}", total == exact[triples])
            for label, options in (
                ("no frozen-active multipliers", {"core": False}), ("no commutator", {"commute": False}),
                ("occupied-virtual block overwritten", {"overwrite": True}),
            ) if triples else ():
                wrong = Relaxed(m, one, two, **options)
                total = assembled(m, wrong.density, two, wrong.omega, *change)
                check(f"{label}, {name}", total != exact[True], "control")
        if name == "RHF":
            closed_chain(m, change, exact)


def common(x):
    """Sum over the spins of a matrix over the common orbitals"""
    out = {}
    for (p, q), value in x.items():
        out[p % 5, q % 5] = out.get((p % 5, q % 5), 0) + value
    return nonzero(out)


def closed_chain(m, change, exact):
    """The whole closed-shell path with quantities summed over the spins"""
    f, chem, t1, t2, o, v, active = m.closed
    n = len(o) + len(v)
    h = {k: x for k, x in m.h.items() if max(k) < n}
    h_x, s_x = ({k: x for k, x in change[k].items() if max(k) < n} for k in (0, 2))
    chem_x = spatial_integrals(change[1], n)
    _, barred, one_t, weights = closed_triples(f, chem, t1, t2, active, v)
    for triples in (False, True):
        one, two = m.l_triples if triples else m.l
        l1 = {k: x for k, x in one.items() if max(k) < n}
        l2 = {(i, j - n, a, b - n): x for (i, j, a, b), x in two.items() if i < n <= j and a < n <= b}
        first, second, _ = closed_multiplier_residual(h, chem, t1, t2, l1, l2, o, v, active)
        source = converted(barred) if triples else ({}, {})
        solved = not lin(1, first, 1, source[0]) and not lin(1, second, 1, source[1])
        name = "CCSD(T)" if triples else "CCSD"
        check(f"CCG-EQ-030, 031{' with CCG-EQ-058' if triples else ''} vanish, {name}", solved)
        one, two = closed_densities(t1, t2, l1, l2, o, v)
        if triples:
            one, two = lin(1, one, 1, one_t), lin(1, two, 1, summed_weights(weights))
        theta = lin(2, ein("mrqs,pqrs->mp", chem, two))
        prime = dict(one)
        for k in active:
            x = theta.get((0, k), 0) + 2 * sum(f.get((0, a), 0) * one.get((a, k), 0) for a in v)
            prime.update(symmetric_pairs([(0, k)], x / Fraction(2 * (f[k, k] - f[0, 0]))))
        bar = lambda d: lin(1, ein("lk,mnlk->mn", d, chem), -HALF, ein("lk,mlnk->mn", d, chem))
        c, g_prime = commutator(f, prime), bar(prime)
        pairs = [(a, i) for a in v for i in o]
        y = [HALF * (theta.get((i, a), 0) - theta.get((a, i), 0)) - c.get((a, i), 0) - 2 * g_prime.get((a, i), 0) for a, i in pairs]
        columns = []
        for a, i in pairs:
            image = bar(symmetric_pairs([(a, i)]))
            columns.append([(f[a, a] - f[i, i]) * int(p == (a, i)) + 2 * image.get(p, 0) for p in pairs])
        z = solution([list(row) for row in zip(*columns)], y)
        density = lin(1, prime, *(x for value, pair in zip(z, pairs) for x in (value, symmetric_pairs([pair]))))
        count = {(i, i): 1 for i in o}
        g_all = bar(density)
        x_c = lin(1, theta, 2, ein("rq,qp->rp", f, density), 4, ein("rq,qp->rp", g_all, count))
        omega = lin(2, ein("pq,qr->pr", ein("pq,qr->pr", count, f), count), QUARTER, x_c, QUARTER, transposed(x_c))
        # RSP-EQ-023 over orbitals and CCG-EQ-066
        ref = lin(2, count)
        weight = lin(
            HALF, ein("mn,lk->mnlk", ref, ref), 1, ein("mn,lk->mnlk", density, ref),
            -QUARTER, ein("ml,nk->mnlk", ref, ref), -HALF, ein("ml,nk->mnlk", density, ref),
            HALF, perm(two, 0, 2, 1, 3),
        )
        total = full_contraction(lin(1, ref, 1, density), h_x) + full_contraction(weight, chem_x) - full_contraction(omega, s_x)
        check(f"RSP-EQ-028, 030, 010 with CCG-EQ-066: closed-shell derivative, {name}", total == exact[triples])
        if triples:
            bad = closed_multiplier_residual(h, chem, t1, t2, l1, l2, o, v, active)
            check("the barred source does not cancel eta", bool(lin(1, bad[1], 1, barred[1])), "control")


def summed_weights(weights):
    """The part of the triples in the spin sum of Gamma_c, text before CCG-EQ-069, all images"""
    big_g, big_h, big_k = weights
    half = lin(
        HALF, perm(big_g, 0, 2, 1, 3),  # Gamma_{b c d k} from places b d c k
        HALF, perm(big_h, 0, 3, 1, 2),  # Gamma_{l a j k} from places l j k a
        1, perm(big_k, 0, 2, 1, 3),  # Gamma_{j k b c} from places j b k c
    )
    mixed = {k: x for k, x in half.items() if k not in perm(big_k, 0, 2, 1, 3)}
    half = lin(1, half, 1, perm(mixed, 1, 0, 3, 2))
    return lin(1, half, 1, perm(half, 2, 3, 0, 1))


def tr_015():
    for number, (name, m) in enumerate(models().items()):
        numbers = Numbers(1510 + number, False, 1)
        v_x, integrals, _ = random_change(m, numbers, name)
        w_x = spin_operator(m, numbers, name == "RHF")
        check(f"{name}: W is no set of repulsion integrals", bool(cyclic(m, w_x)) and not cyclic(m, integrals))
        fixed = energy_slopes(m, v_x, w_x, amplitude_change(m, v_x, w_x))
        moved, _ = orbital_turns(m, v_x, w_x, {})
        following = energy_slopes(m, *moved, amplitude_change(m, *moved))
        for triples in (False, True):
            model = "CCSD(T)" if triples else "CCSD"
            one, two = m.model_densities(triples)
            relaxed = Relaxed(m, one, two)
            energy = spin_orbital(m.h, m.g, *m.t, m.occ, m.virt)[0] + (m.e_triples if triples else 0)
            for label, density, exact in (("unrelaxed", one, fixed), ("relaxed", relaxed.density, following)):
                gamma, big = matrices(m, density, two)
                value = full_contraction(gamma, v_x) + QUARTER * full_contraction(big, w_x)
                check(f"CCG-EQ-063: {label}, {name}, {model}", value == exact[triples])
                value = full_contraction(gamma, m.h) + QUARTER * full_contraction(big, m.g)
                check(f"CCG-EQ-062: energy, {label}, {name}, {model}", value == energy)
        check(f"the two derivatives differ, {name}", fixed != following, "control")


def tr_016():
    for number, (name, m) in enumerate(models().items()):
        if name == "RHF":
            continue
        numbers = Numbers(1610 + number, False, 1)
        turns = lin(*(x for _, both in m.turns for x in (numbers(), turn(both))))
        (h1, g1), common_fock = orbital_turns(m, {}, {}, {}, fixed=turns)
        residual = turn_conditions(m, along(m.f, common_fock))
        h, g = along(m.h, h1), along(m.g, g1)
        f = fock(h, g, m.occ)
        check(f"{name}: a residual of the determinant, the core stays decoupled",
              any(slope(x) for x in residual) and not any(core_conditions(m, f)))
        t = [along(x, y) for x, y in zip(m.t, m.random_amplitudes(numbers))]
        energy, *omega = spin_orbital(h, g, *t, m.occ, m.virt)
        for triples in (False, True):
            raw = energy + triples_energy(f, g, *t, m.active, m.virt) if triples else energy
            l0 = m.l_triples if triples else m.l
            l = [along(x, y) for x, y in zip(l0, m.random_amplitudes(numbers))]
            one, two = m.model_densities(triples)
            relaxed = Relaxed(m, one, two)
            z = [Dual(x, numbers()) for x in relaxed.z]
            corrected = raw + pairing(l, omega) + 2 * sum((x * y for x, y in zip(z, residual)), 0)
            model = "CCSD(T)" if triples else "CCSD"
            check(f"CCG-EQ-067: no first-order error, {name}, {model}", slope(corrected) == 0)
            check(f"first-order error of the raw energy, {name}, {model}", slope(raw) != 0, "control")
            wrong = raw + pairing(l, omega) + 2 * sum(
                (relaxed.density.get((a, i), 0) * f.get((a, i), 0) for a in m.virt for i in m.occ if m.spin[a] == m.spin[i]), 0
            )
            check(f"D_ai in place of z, {name}, {model}", slope(wrong) != 0, "control")


# CCG-TR-017 to 020 -----------------------------------------------------------


def tr_017():
    occupied, virtual, n = 2, 3, 5
    h, chem, t1, t2, o, v = closed_model(occupied, virtual, 1701, 2)
    _, _, l1, l2, _, _ = closed_model(occupied, virtual, 1702, 2)
    f = {(p, p): x for p, x in enumerate((-7, -4, 2, 3, 7))}
    f.update(symmetric_pairs([(0, 2), (1, 4)], 2))
    m, other = both_spins(h, chem, t1, t2, o, v), both_spins(h, chem, l1, l2, o, v)
    both = lin(1, f, 1, shifted(f, n, n))
    g = antisymmetrized(m.chem)
    _, two = densities(m.t1, m.t2, other.t1, other.t2, m.o(), m.v())
    t3, q, _ = triples_arrays(both, g, m.t1, m.t2, m.o(), m.v())
    _, two_t = triples_densities(m.t1, m.t2, t3, q)
    _, summed = closed_densities(t1, t2, l1, l2, o, v)
    weights = closed_triples(f, chem, t1, t2, o, v)[3]
    every, beta = range(n), range(n, 2 * n)

    def blocks(x):
        return shifted(cut(x, every, beta, every, beta), 0, -n, 0, -n), cut(x, *[every] * 4)

    def inverted(x):
        """CCG-EQ-068"""
        return lin(THIRD, x, SIXTH, swap(x, 2, 3)), lin(SIXTH, x, -SIXTH, swap(x, 2, 3))

    check("CCG-EQ-068, connected part of CCSD", blocks(two) == inverted(summed))
    check("CCG-EQ-068, triples", blocks(two_t) == inverted(summed_weights(weights)))
    count = {(i, i): 1 for i in o}
    whole = lin(1, wedge(lin(1, count, 1, shifted(count, n, n)), lin(1, count, 1, shifted(count, n, n))), 1, two)
    total = lin(4, ein("pr,qs->pqrs", count, count), -2, ein("ps,qr->pqrs", count, count), 1, summed)
    check("CCG-EQ-068, with the products of the reference", blocks(whole) == inverted(total))

    def written(big_g, big_h, big_k):
        """CCG-EQ-069: places b c d k, l a j k, j k b c"""
        a, b = Fraction(1, 12), SIXTH
        g_1, g_2 = perm(big_g, 0, 2, 1, 3), perm(big_g, 2, 0, 1, 3)  # G_{bd,ck} and G_{cd,bk} at b c d k
        h_1, h_2 = perm(big_h, 0, 3, 1, 2), perm(big_h, 0, 3, 2, 1)  # H_{lj,ka} and H_{lk,ja} at l a j k
        k_1, k_2 = perm(big_k, 0, 2, 1, 3), perm(big_k, 0, 2, 3, 1)  # K_{jb,kc} and K_{jc,kb} at j k b c
        opposite = lin(2 * a, g_1, a, g_2), lin(2 * a, h_1, a, h_2), lin(2 * b, k_1, b, k_2)
        return opposite, (lin(a, g_1, -a, g_2), lin(a, h_1, -a, h_2), lin(b, k_1, -b, k_2))

    places = (v, v, v, o), (o, v, o, o), (o, o, v, v)
    exact = [[cut(x, *place) for place in places] for x in blocks(two_t)]
    ok = all(list(x) == y and all(y) for x, y in zip(written(*weights), exact))
    check("CCG-EQ-069, all six lines", ok)
    averaged = [lin(HALF, x, HALF, swap(x, 0, 1)) for x in weights[:2]]
    wrong = written(*averaged, weights[2])
    check("averaged weights do not give the blocks", wrong[0][0] != exact[0][0] and wrong[0][1] != exact[0][1], "control")


def tr_018():
    m = Blocks((range(4), range(7, 9)), (range(4, 7), range(9, 12)), (1, 1)).random(Numbers(1801, False, 2))
    numbers = Numbers(1802, False, 2)
    l = Multipliers(m, numbers)
    g, o, v = antisymmetrized(m.chem), m.o(), m.v()
    f = {(p, p): x for p, x in enumerate((-19, -9, -7, -4, 2, 5, 9, -18, -8, 1, 4, 6))}
    for s in (0, 1):
        for i, a in itertools.product(m.occ[s], m.virt[s]):
            f.update(symmetric_pairs([(i, a)], numbers()))
    f = nonzero(f)
    t3, q, _ = triples_arrays(f, g, m.t1, m.t2, o, v)
    one_t, two_t = triples_densities(m.t1, m.t2, t3, q)
    one, two = densities(m.t1, m.t2, l.one, l.two, m.f(), v)
    count = {(i, i): 1 for i in m.f()}
    electrons = [len(m.full[s]) for s in (0, 1)]
    occupation = lambda p: int(p in m.f())
    ready = {}
    for s in (0, 1):  # multipliers of the determinant: any numbers in their places
        core = m.full[s][0]
        ready.update(symmetric_pairs([(core, i) for i in m.occ[s]], 3))
        ready.update(symmetric_pairs([(a, i) for a in m.virt[s] for i in m.full[s]], 2))
    for model, d0, connected, part in (("CCSD", one, two, {}), ("CCSD(T)", lin(1, one, 1, one_t), lin(1, two, 1, two_t), one_t)):
        for label, density in (("unrelaxed", d0), ("relaxed", lin(1, d0, 1, ready))):
            gamma = lin(1, count, 1, density)
            whole = lin(1, wedge(count, count), 1, wedge(density, count), 1, wedge(count, density), 1, connected)
            defect = lin(1, part, 1, density, -1, d0)
            ok, rule = True, True
            for s, r in itertools.product((0, 1), repeat=2):
                got = {}
                for (p, x, q_, y), value in whole.items():
                    if x == y and x in m.all[r] and p in m.all[s] and q_ in m.all[s]:
                        got[p, q_] = got.get((p, q_), 0) + value
                want = lin(electrons[r] - int(s == r), cut(gamma, m.all[s], m.all[s]))
                rule &= nonzero(got) == want
                if s == r:
                    extra = {k: (1 - occupation(k[0]) - occupation(k[1])) * x for k, x in cut(defect, m.all[s], m.all[s]).items()}
                    want = lin(1, want, 1, extra)
                ok &= nonzero(got) == want
            check(f"CCG-EQ-070, {model}, {label}", ok)
            if (model, label) == ("CCSD", "unrelaxed"):
                check("CCSD, unrelaxed: the rule of a state", rule)
            else:
                check(f"the rule of a state, {model}, {label}", not rule, "control")
            total = sum((x for (p, a, q_, b), x in whole.items() if p == q_ and a == b), 0)
            n = sum(electrons)
            check(f"CCG-EQ-070, whole trace, {model}, {label}", total == n * (n - 1) + 2 * trace(cut(part, v, v)))
            check(f"trace of order one, {model}, {label}", all(trace(cut(density, *[m.all[s]] * 2)) == 0 for s in (0, 1)))


def average(x):
    """The mean over the eight permutations of a real repulsion integral"""
    places = [(0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2)]
    places += [(c, d, a, b) for a, b, c, d in places]
    return lin(*(y for p in places for y in (Fraction(1, 8), perm(x, *p))))


def tr_019():
    # Functions without orthonormality, integer coefficients, integrals with the eightfold symmetry
    n, numbers = 4, Numbers(1901, False, 2)
    change = numbers.chemist(n)
    m = Blocks((range(2), range(4, 5)), (range(2, 4), range(5, 8)))
    m.amplitudes(numbers)
    l = Multipliers(m, numbers)
    c_ao = [nonzero({(mu, p): numbers() for mu in range(n) for p in m.all[s]}) for s in (0, 1)]
    d, _, _, c = block_order(m, l)
    _, two = block_densities(m, c, d)
    weight, exact = {}, 0
    for s, r in itertools.product((0, 1), repeat=2):
        x = ein("mp,pqrs->mqrs", c_ao[s], two[s, r])
        x = ein("nr,mqrs->mqns", c_ao[s], x)
        x = ein("lq,mqns->mlns", c_ao[r], x)
        weight = lin(1, weight, HALF, ein("ks,mlns->mnlk", c_ao[r], x))
        moved = transform(change, c_ao[s], c_ao[s], c_ao[r], c_ao[r])
        exact += HALF * full_contraction(perm(two[s, r], 0, 2, 1, 3), moved)
    full = {}
    for (s, r), x in two.items():  # the same through antisymmetrized integrals of spin orbitals
        full = lin(1, full, 1, x)
        if s != r:
            full = lin(1, full, -1, swap(x, 2, 3))
    chem = {}
    for s, r in itertools.product((0, 1), repeat=2):
        chem.update(transform(change, c_ao[s], c_ao[s], c_ao[r], c_ao[r]))
    left = QUARTER * full_contraction(full, antisymmetrized(chem))
    check("CCG-EQ-162", left == exact == full_contraction(weight, change) and bool(left))
    mean = average(weight)
    check("CCG-EQ-065", full_contraction(mean, change) == left and all(mean == perm(mean, *p) for p in ((1, 0, 2, 3), (2, 3, 0, 1))))
    check("the weight before the average is not symmetric", mean != weight, "control")
    # Four virtual indices from back-transformed pairs
    x, _ = dressing(m.t1, m.all[0] + m.all[1])
    x_ao = [ein("mq,pq->mp", c_ao[s], x) for s in (0, 1)]
    parts, pairs = {}, {}
    for s, r in itertools.product((0, 1), repeat=2):
        places = m.occ[s], m.occ[r], m.virt[s], m.virt[r]
        a = ein("ma,lb,ijab->mlij", x_ao[s], x_ao[r], cut(l.two, *places))
        b = ein("nc,kd,ijcd->nkij", c_ao[s], c_ao[r], cut(m.t2, *places))
        pairs = lin(1, pairs, QUARTER if s == r else HALF, ein("mlij,nkij->mnlk", a, b))
        block = cut(c[s, r], m.virt[s], m.virt[r], m.virt[s], m.virt[r])
        moved = ein("ma,abcd->mbcd", x_ao[s], block)
        moved = ein("lb,mbcd->mlcd", x_ao[r], moved)
        moved = ein("nc,mlcd->mlnd", c_ao[s], moved)
        parts = lin(1, parts, HALF, ein("kd,mlnd->mnlk", c_ao[r], moved))
    check("part with four virtual indices from pairs, spin blocks", parts == pairs and bool(parts))
    # Closed shell, CCG-EQ-066
    _, _, t1, t2, o, v = closed_model(2, 2, 1902, 2)
    _, _, l1, l2, _, _ = closed_model(2, 2, 1903, 2)
    m, other = both_spins({}, change, t1, t2, o, v), both_spins({}, change, l1, l2, o, v)
    _, whole = densities(m.t1, m.t2, other.t1, other.t2, m.o(), m.v())
    _, summed = closed_densities(t1, t2, l1, l2, o, v)
    left = QUARTER * full_contraction(whole, antisymmetrized(m.chem))
    check("CCG-EQ-066", left == HALF * full_contraction(perm(summed, 0, 2, 1, 3), change) and bool(left))
    x, _ = dressing(t1, range(4))
    a = ein("am,bl,ijab->mlij", x, x, with_exchange(l2))
    pairs = ein("mlij,ijnk->mnlk", a, t2)
    hat = with_exchange(ein("ijab,ijcd->abcd", l2, t2))
    check("part with four virtual indices from pairs, closed shell", pairs == perm(ein("am,bl,abcd->mlcd", x, x, hat), 0, 2, 1, 3))


def tr_020():
    frozen, active, v = [0], [1, 2], [3, 4, 5]
    o, n = frozen + active, 6
    numbers = Numbers(2001, False, 2)
    f = {(p, p): x for p, x in enumerate((-14, -8, -5, 3, 4, 7))}
    f = lin(1, f, 1, {k: x for k, x in numbers.hermitian(n).items() if k[0] != k[1]})
    g = antisymmetrized(numbers.chemist(n))
    t = numbers.singles(active, v), numbers.antisymmetric(active, v)
    unknown = pair_units(active, v) + [({(i, a): 1, (a, i): 1}, {}) for i in active for a in v]
    f, g = solving_hamiltonian(f, g, t, o, v, active, unknown)
    h = lin(1, f, -1, fock({}, g, o))
    l = solve_multipliers(h, g, t, o, v, active)
    state = exponential(operator(t_terms(t[0]) + t_terms(t[1])), 1, vacuum(o))
    norm = inner(state, state)
    count = {(i, i): 1 for i in o}
    raw_one, raw_two = raw_densities(*t, *l, o, v)
    one, two = densities(*t, *l, o, v)
    check("both matrices are symmetric before the symmetrization", raw_one == one and raw_two == two)
    gamma = lin(1, count, 1, one)
    whole = lin(1, wedge(count, count), 1, wedge(one, count), 1, wedge(count, one), 1, two)
    ok = all(
        Fraction(inner(state, string(state, [(p, True), (q, False)])), norm) == gamma.get((p, q), 0)
        for p, q in itertools.product(range(n), repeat=2)
    )
    check("order one of the full CI state", ok)
    ok = all(
        Fraction(inner(state, string(state, [(p, True), (q, True), (s, False), (r, False)])), norm) == whole.get((p, q, r, s), 0)
        for (p, q), (r, s) in itertools.product(itertools.combinations(range(n), 2), repeat=2)
    )
    check("order two of the full CI state", ok)
    other = numbers.singles(active, v), numbers.antisymmetric(active, v)
    check("other multipliers do not give the matrix of the state", densities(*t, *other, o, v)[0] != one, "control")


if __name__ == "__main__":
    sys.exit(run_parts("Verification of CCG-TR-013 to CCG-TR-020.", {
        13: ("RSP-EQ-126 to 129 -> RSP-EQ-028 to 030", tr_013),
        14: ("CCG-EQ-161 -> CCG-EQ-064", tr_014),
        15: ("CCG-EQ-163 -> CCG-EQ-061 to 063", tr_015),
        16: ("CCG-EQ-164 -> CCG-EQ-067", tr_016),
        17: ("CCG-EQ-165 -> CCG-EQ-068, 069", tr_017),
        18: ("CCG-EQ-166 to 168 -> CCG-EQ-070", tr_018),
        19: ("CCG-EQ-162 -> CCG-EQ-065, 066", tr_019),
        20: ("two active electrons", tr_020),
    }))
