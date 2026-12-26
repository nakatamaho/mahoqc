#!/usr/bin/env python3
"""Verification of docs/derivations/mp2/mp2-density-matrices.md, MPG-TR-009 to MPG-TR-016.

Fractions of integers throughout: nothing is rounded and every difference must
vanish. Kinds of evidence:

  finite   exact, for the models run only. Not a proof for every size; the
           derivation is the general argument.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

Models: determinants of RHF, UHF and ROHF over nonorthogonal functions from verify_orbital_response.py and
verify_rohf_response.py, with frozen orbitals, dropped modes, one or no beta electron, two open orbitals, stationary or
with a residual. The multipliers of the relaxed matrices come from those programs too, so that they are not tested here
again except through MPG-TR-010.

References: a one- and a two-electron operator, the latter with no other symmetry than that of an antisymmetric Hermitian
operator that conserves the electrons of each spin, that act on determinants one creation or annihilation operator at a time; for the relaxed matrices the orbitals
turn with the operator, their first-order rotation being solved from the conditions of the determinant without a multiplier.
The amplitudes are kept: that the second-order functional is stationary in them is MPG-TR-001.

Transformations (source -> target; assumptions MP2-AS-003, MP2-AS-004, MPG-AS-001; relaxed also RSP-AS-001 to 007):
MPG-TR-009  MPG-EQ-108, 109 -> MPG-EQ-011, 012, 013: every element of the unrelaxed matrices, one operator at a time.
MPG-TR-010  MPG-EQ-110 -> MPG-EQ-013: relaxed matrices, random operators, orbitals that follow.
MPG-TR-011  MPG-EQ-111 -> MPG-EQ-012: what real integrals leave open; link to the weights RSP-EQ-021, 022.
MPG-TR-012  MPG-EQ-014: energies of both pairs, at a residual, and for arbitrary D and t.
MPG-TR-013  MPG-EQ-112 -> MPG-EQ-015: partial traces for each spin; trace. One beta electron.
MPG-TR-014  MPG-EQ-016, 018: spin blocks, update from the unrelaxed to the relaxed matrix.
MPG-TR-015  MPG-EQ-017: common orbitals of ROHF.
MPG-TR-016  MPG-EQ-113 -> MPG-EQ-019, 020: natural occupations over AOs with dropped modes; bounds; occupations above one.

Usage: verify_mp2_density_matrices.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import math
import random
import sys
from fractions import Fraction as F

from verify_correlated_gradient import average, nonseparable, plus, separable_symmetric, spread, uneven
from verify_mp2_densities import four_index, unrestricted
from verify_orbital_response import Point, Response, combine, determinant, hartree_fock, outer
from verify_rohf_mp2 import (ALPHA, BETA, act, add, closed_shell, congruent, cost, inner, lowest, solve, substitutions, times,
                             transposed, zeros)
from verify_rohf_response import OpenPoint, OpenResponse, open_model

FAILURES = []
SPINS = (ALPHA, BETA)


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


# ---- spin orbitals ----------------------------------------------------------------------------
class SpinOrbitals:
    """Integrals over the orbitals `c` of each spin (AO rows), alpha first; the names of Orbitals of verify_rohf_mp2.py."""

    def __init__(self, x, c=None):
        c = c or x.c
        k = self.k = x.k
        self.size, self.n = 2 * k, x.n
        self.occ = [s * k + p for s in SPINS for p in range(x.n[s])]
        self.vir = [p for p in range(self.size) if p not in self.occ]
        self.core = [s * k + p for s in SPINS for p in x.frozen[s]]
        self.hol = [p for p in self.occ if p not in self.core]
        self.reference = sum(1 << p for p in self.occ)
        self.h = zeros(self.size, self.size)
        chemist = {}
        for s in SPINS:
            for p, row in enumerate(congruent(c[s], x.h0)):
                self.h[s * k + p][s * k:(s + 1) * k] = row
            for u in SPINS:
                part = four_index(x.g0, x.size, (c[s], c[s], c[u], c[u]))
                chemist.update({(s * k + p, s * k + r, u * k + q, u * k + t): y for (p, r, q, t), y in part.items()})
        zero, every = F(0), range(self.size)
        self.v = {(p, q, r, t): chemist.get((p, r, q, t), zero) - chemist.get((p, t, q, r), zero)
                  for p, q, r, t in itertools.product(every, repeat=4)}
        self.f = mean_operator(self.h, self.v, self.occ)

    def spin(self, p):
        return BETA if p >= self.k else ALPHA


def mean_operator(h, v, occupied):
    n = range(len(h))
    return [[h[p][q] + sum((v[p, i, q, i] for i in occupied), F(0)) for q in n] for p in n]


def whole(x, parts):
    """One matrix over spin orbitals from those of both spins"""
    k = len(parts[0])
    out = zeros(2 * k, 2 * k)
    for s in SPINS:
        for p, row in enumerate(parts[s]):
            out[s * k + p][s * k:(s + 1) * k] = row
    return out


def spin_amplitudes(x, blocks):
    """t_IJ^AB for all spin orbitals from the blocks t[s, u][i, j, a, b]"""
    k, out = x.k, {}
    for (s, u), t in blocks.items():
        for (i, j, a, b), y in t.items():
            i, j, a, b = s * k + i, u * k + j, s * k + a, u * k + b
            out[i, j, a, b] = y
            if s != u:
                out[i, j, b, a] = -y
    return out


# ---- the equations of docs/formulation/mp2/mp2-density-matrices.md --------------------------------
def order_one(x, d):
    """MPG-EQ-011"""
    return [[y + (p == q and p in x.occ) for q, y in enumerate(row)] for p, row in enumerate(d)]


def order_two(x, d, t):
    """MPG-EQ-012, all elements"""
    zero, every = F(0), range(x.size)
    n = [F(p in x.occ) for p in every]
    out = {}
    for p, q, r, s in itertools.product(every, repeat=4):
        y = n[p] * n[q] * ((p == r and q == s) - (p == s and q == r))
        if q == s:
            y += d[p][r] * n[q]
        if p == r:
            y += n[p] * d[q][s]
        if q == r:
            y -= d[p][s] * n[q]
        if p == s:
            y -= n[p] * d[q][r]
        out[p, q, r, s] = y + t.get((p, q, r, s), zero) + t.get((r, s, p, q), zero)
    return out


def contracted(h, v, one, two):
    """Sum of h gamma and one quarter of the antisymmetric v with Gamma"""
    return sum((a * b for x, y in zip(h, one) for a, b in zip(x, y)), F(0)) + F(1, 4) * sum(
        (y * two[key] for key, y in v.items() if y), F(0))


def block_elements(x, d, blocks):
    """MPG-EQ-016 with spatial indices: {(s, u): {(p, q, r, t): value}} for p, r of spin s and q, t of spin u, (s, u) equal or alpha, beta"""
    k, out, zero = x.k, {}, F(0)
    n = [[F(p < x.n[s]) for p in range(k)] for s in SPINS]
    for s, u in ((ALPHA, ALPHA), (ALPHA, BETA), (BETA, BETA)):
        t, part = blocks[s, u], {}
        for p, q, r, w in itertools.product(range(k), repeat=4):
            y = (p == r) * (q == w) * n[s][p] * n[u][q] + (q == w) * d[s][p][r] * n[u][q] + (p == r) * n[s][p] * d[u][q][w]
            if s == u:
                y -= (p == w) * (q == r) * n[s][p] * n[s][q] + (q == r) * d[s][p][w] * n[s][q] + (p == w) * n[s][p] * d[s][q][r]
            part[p, q, r, w] = y + t.get((p, q, r, w), zero) + t.get((r, w, p, q), zero)
        out[s, u] = part
    return out


def updated(x, old, change):
    """MPG-EQ-018 for one element after the other"""
    n = [F(p in x.occ) for p in range(x.size)]
    return {(p, q, r, s): y + (q == s) * change[p][r] * n[q] + (p == r) * n[p] * change[q][s]
            - (q == r) * change[p][s] * n[q] - (p == s) * n[p] * change[q][r] for (p, q, r, s), y in old.items()}


# ---- references ----------------------------------------------------------------------------------------
def first_function(x, t, singles):
    """The first-order function on determinants from amplitudes over spin orbitals"""
    out = {}
    for bits, (sign, holes, particles) in substitutions(x).items():
        y = singles.get(holes + particles, F(0)) if len(holes) == 1 else t.get(holes + particles, F(0))
        if y:
            out[bits] = sign * y
    return out


def applied(x, h, v, state, sources=None):
    """h_PQ P+ Q + sum over P<Q, R<S of v_PQRS P+ Q+ S R on a state. h, v: dictionaries of the nonzero elements."""
    out = {}
    for (p, q), y in h.items():
        for bits, z in state.items():
            sign, new = act(((p, True), (q, False)), bits)
            if sign:
                add(out, new, sign * y * z)
    for (p, q, r, s), y in v.items():
        if p < q and r < s and y:
            for bits, z in state.items():
                sign, new = act(((p, True), (q, True), (s, False), (r, False)), bits)
                if sign:
                    add(out, new, sign * y * z)
    return out


def operator_fock(x, h, v):
    """The one-electron operator that H0 takes from an operator, by determinants with one electron more or less."""
    reference, f = {x.reference: F(1)}, zeros(x.size, x.size)
    mean = applied(x, h, v, reference).get(x.reference, F(0))
    for space, more in ((x.vir, True), (x.occ, False)):
        for q in space:
            # <0| P W Q+ |0> for particles, <0| Q+ W P |0> for holes, each less the mean value
            sign, start = act(((q, more),), x.reference)
            image = applied(x, h, v, {start: F(sign)})
            for p in space:
                if x.spin(p) == x.spin(q):
                    back, end = act(((p, not more),), start_of(x, p, more))
                    value = back * image.get(end_of(x, p, more), F(0))
                    f[p][q] = value - (p == q) * mean if more else (p == q) * mean - value
    return f, mean


def start_of(x, p, more):
    return act(((p, more),), x.reference)[1]


def end_of(x, p, more):
    return start_of(x, p, more)


def operator_slope(x, psi, h, v):
    """Derivative of <0|H|0> and of the second-order functional for an added operator, orbitals and function kept"""
    f, mean = operator_fock(x, h, v)
    image = applied(x, h, v, {x.reference: F(1)})
    image.pop(x.reference, None)
    return mean + 2 * inner(image, psi) + inner(psi, cost(x, psi, f))


def unit_operator(p, q, r, s):
    """Antisymmetric Hermitian operator with one independent element"""
    out = {}
    for a, b, c, d in {(p, q, r, s), (r, s, p, q)}:
        out[a, b, c, d] = out[b, a, d, c] = F(1)
        out[b, a, c, d] = out[a, b, d, c] = F(-1)
    return out


def exchanged_spins(x, a):
    """A tensor over spin orbitals with alpha and beta interchanged at every index"""
    turn = lambda p: (p + x.k) % x.size
    return {tuple(map(turn, key)): y for key, y in a.items()}


def random_operators(x, numbers, spins):
    """V symmetric; W antisymmetric, Hermitian and conserving the electrons of each spin, without the symmetry P <-> R of real
    integrals. `spins`: "any"; "even", unchanged when alpha and beta are interchanged at all indices at once, which keeps a closed
    shell closed; "free", built from spatial numbers u[p, r, q, s] = u[q, s, p, r] = u[r, p, s, q] alone."""
    if spins == "even":
        h, v = random_operators(x, numbers, "any")
        return tuple({key: (y + b[key]) / 2 for key, y in a.items()} for a, b in ((h, exchanged_spins(x, h)), (v, exchanged_spins(x, v))))
    spin_free = spins == "free"
    k, h, v, pick = x.k, {}, {}, lambda: F(numbers.randint(-3, 3), 4)
    for s in SPINS:
        for p, q in itertools.combinations_with_replacement(range(k), 2):
            y = h[p, q] if spin_free and s else pick()
            h[s * k + p, s * k + q] = h[s * k + q, s * k + p] = y
    if spin_free:
        u = {}
        for key in itertools.product(range(k), repeat=4):
            if key not in u:
                p, r, q, s = key
                y = pick()
                for at in ((p, r, q, s), (q, s, p, r), (r, p, s, q), (s, q, r, p)):
                    u[at] = y
        value = lambda p, q, r, s: u[p % k, r % k, q % k, s % k] if x.spin(p) == x.spin(r) and x.spin(q) == x.spin(s) else F(0)
        for p, q, r, s in itertools.product(range(x.size), repeat=4):
            v[p, q, r, s] = value(p, q, r, s) - value(p, q, s, r)
        return h, v
    pairs = list(itertools.combinations(range(x.size), 2))
    for a, (p, q) in enumerate(pairs):
        for r, s in pairs[a:]:
            if x.spin(p) + x.spin(q) == x.spin(r) + x.spin(s):
                y = pick()
                for key, sign in unit_operator(p, q, r, s).items():
                    v[key] = sign * y
    for key in itertools.product(range(x.size), repeat=4):
        v.setdefault(key, F(0))
    return h, v


def turning(x, kappa):
    """Change of f along chi_P -> chi_P + sum of chi_R kappa_RP: outer orbitals and those of the density"""
    outer_part = combine((1, times(transposed(kappa), x.f)), (1, times(x.f, kappa)))
    moved = [(a, i, kappa[a][i]) for a in x.vir for i in x.occ if kappa[a][i]]
    return [[outer_part[p][q] + sum((y * (x.v[p, a, q, i] + x.v[p, i, q, a]) for a, i, y in moved), F(0)) for q in range(x.size)]
            for p in range(x.size)]


def rotations_of(point, x):
    """Allowed rotations as matrices over spin orbitals, for each the condition it serves as a function of f', and whether it turns
    the common orbitals of ROHF. RHF: one for both spins; UHF: each spin; ROHF: common ones and those of the core of each spin,
    which turn the semicanonical orbitals alone: the conditions of the common orbitals do not see them."""
    k, out = x.k, []

    def one(entries):
        m = zeros(x.size, x.size)
        for a, i, y in entries:
            m[a][i] += y
            m[i][a] -= y
        return m

    if isinstance(point, OpenPoint):
        for r, p in point.shared():
            common = zeros(k, k)
            common[r][p], common[p][r] = F(1), F(-1)
            m = whole(point, [congruent(point.turn[s], common) for s in SPINS])
            back = [[(point.turn[s][r][a] * point.turn[s][p][b], s * k + a, s * k + b) for a in range(k) for b in range(k)]
                    for s in point.movers(r, p)]
            out.append((m, lambda f, back=back: sum((y * f[a][b] for part in back for y, a, b in part), F(0)), True))
    elif point.c[0] == point.c[1] and point.n[0] == point.n[1]:
        for a, i in point.rotations(0):
            out.append((one([(a, i, F(1)), (k + a, k + i, F(1))]), lambda f, a=a, i=i: f[a][i] + f[k + a][k + i], False))
        for m, i in point.cuts(0):
            out.append((one([(m, i, F(1)), (k + m, k + i, F(1))]), lambda f, a=m, i=i: f[a][i] + f[k + a][k + i], False))
        return out
    else:
        for s in SPINS:
            for a, i in point.rotations(s):
                out.append((one([(s * k + a, s * k + i, F(1))]), lambda f, a=s * k + a, i=s * k + i: f[a][i], False))
    for s in SPINS:
        for m, i in point.cuts(s):
            out.append((one([(s * k + m, s * k + i, F(1))]), lambda f, a=s * k + m, i=s * k + i: f[a][i], False))
    return out


def following_slope(point, x, psi, h, v):
    """Total derivative along an operator with orbitals that keep the conditions of the determinant and of the core"""
    dense = zeros(x.size, x.size)
    for (p, q), y in h.items():
        dense[p][q] = y
    direct = mean_operator(dense, {key: v.get(key, F(0)) for key in x.v}, x.occ)
    unknown = rotations_of(point, x)
    changes = [turning(x, m) for m, _, _ in unknown]
    kappa, shared = zeros(x.size, x.size), zeros(x.size, x.size)
    if unknown:
        rows = [[condition(change) if common or not seen_common else F(0) for change, (_, _, common) in zip(changes, unknown)]
                for _, condition, seen_common in unknown]
        for y, (m, _, common) in zip(solve(rows, [-condition(direct) for _, condition, _ in unknown]), unknown):
            kappa = combine((1, kappa), (y, m))
            shared = combine((1, shared), (y * common, m))
    moved, moved_shared = turning(x, kappa), turning(x, shared)
    fixed = all(condition(combine((1, direct), (1, moved_shared if common else moved))) == 0 for _, condition, common in unknown)
    # The integrals with two annihilators in occupied and any two creators, moved with the orbitals
    coupled, every = {}, range(x.size)
    steps = [[(t, kappa[t][p]) for t in every if kappa[t][p]] for p in every]
    for (r, s), (p, q) in itertools.product(itertools.combinations(x.occ, 2), itertools.combinations(every, 2)):
        y = v.get((p, q, r, s), F(0)) + sum((z * x.v[t, q, r, s] for t, z in steps[p]), F(0)) + sum((z * x.v[p, t, r, s] for t, z in steps[q]), F(0))
        y += sum((z * x.v[p, q, t, s] for t, z in steps[r]), F(0)) + sum((z * x.v[p, q, r, t] for t, z in steps[s]), F(0))
        if y:
            coupled[p, q, r, s] = y
    one = combine((1, dense), (1, times(transposed(kappa), x.h)), (1, times(x.h, kappa)))
    image = applied(x, {(p, q): one[p][q] for p in every for q in x.occ if one[p][q]}, coupled, {x.reference: F(1)})
    mean = image.pop(x.reference, F(0))
    return mean + 2 * inner(image, psi) + inner(psi, cost(x, psi, combine((1, direct), (1, moved)))), fixed


# ---- spectra -------------------------------------------------------------------------------------------------
def characteristic(a):
    """Coefficients of det(l - A), highest first, by the recursion with traces"""
    n, out, m = len(a), [F(1)], zeros(len(a), len(a))
    for step in range(1, n + 1):
        m = [[y + (out[-1] if p == q else 0) for q, y in enumerate(row)] for p, row in enumerate(m)]
        m = times(a, m)
        out.append(-sum((m[p][p] for p in range(n)), F(0)) / step)
    return out


def positive_roots(a, shift=F(0)):
    """Number of eigenvalues of a symmetric matrix above `shift`: the sign changes of its characteristic polynomial, whose roots
    are all real"""
    n = len(a)
    signs = [y > 0 for y in characteristic([[a[p][q] - shift * (p == q) for q in range(n)] for p in range(n)]) if y]
    return sum(p != q for p, q in zip(signs, signs[1:]))


def frozen_plane(gamma, m):
    """MPG-EQ-113 for the frozen orbital m: c and v^2, or None without an element beside the diagonal"""
    row = [y if p != m else F(0) for p, y in enumerate(gamma[m])]
    square = sum((y * y for y in row), F(0))
    if not square:
        return None
    return 1 - sum((a * gamma[p][w] * b for p, a in enumerate(row) for w, b in enumerate(row)), F(0)) / square, square


def sign(x):
    return (x > 0) - (x < 0)


def signs_beyond(a, c, square, more=F(0)):
    """Signs of the coefficients of det(l + 1 + mu + more - A), highest first, with mu the positive root of mu^2 + c mu - square.
    Exact: numbers p + q mu, products reduced with the equation of mu, signs by squaring."""
    def number_sign(p, q):  # 2 (p + q mu) = (2 p - q c) + q sqrt(c^2 + 4 square)
        rest = 2 * p - q * c
        if sign(rest) == sign(q) or not q or not rest:
            return sign(rest) or sign(q)
        return sign(rest) * sign(rest * rest - q * q * (c * c + 4 * square))

    out = [(y, F(0)) for y in characteristic(a)]
    for stop in range(len(out) - 1, 0, -1):  # shift of the polynomial by repeated division
        for i in range(1, stop + 1):
            p, q = out[i - 1]
            out[i] = (out[i][0] + (1 + more) * p + square * q, out[i][1] + p + (1 + more - c) * q)
    return [number_sign(p, q) for p, q in out]


def reaches(a, c, square, more=F(0)):
    """Whether the largest eigenvalue is at least 1 + mu + more. All roots are real: no positive root and no zero means that every
    coefficient is positive."""
    return min(signs_beyond(a, c, square, more)) <= 0


def at_bound(gamma, m, more=F(0)):
    """MPG-EQ-020 for the frozen orbital m, equality included; with `more` a larger bound"""
    return reaches(gamma, *frozen_plane(gamma, m), more)


def root(x):
    y = F(math.isqrt(x.numerator), math.isqrt(x.denominator))
    assert y * y == x
    return y


# ---- cases -----------------------------------------------------------------------------------------------------------
def cases():
    """(name, point, response)"""
    yield "RHF (2,2) in 4, one frozen, one mode dropped", Point(closed_shell(2, 2, 21, F(0)), lowest(1), 31, dropped=1), Response
    yield "UHF (3,2) in 5, unequal cores", Point(unrestricted(52), ((0,), ()), 33), Response
    yield "UHF (2,1) in 4, one frozen alpha orbital, one mode dropped", Point(unrestricted(55, (2, 1, 4)), ((0,), ()), 34, dropped=1), Response
    yield "ROHF (3,2) in 5, one frozen of each spin", OpenPoint(open_model(2, 1, 2, 73), lowest(1), 37), OpenResponse
    yield ("ROHF (4,2) in 5, two open, one frozen of each spin, one mode dropped",
           OpenPoint(open_model(2, 2, 1, 74), lowest(1), 36, dropped=1), OpenResponse)


def residual_cases():
    size = F(1, 16)
    yield "RHF (2,2) in 4, one frozen", Point(closed_shell(2, 2, 21, size), lowest(1), 41), Response
    yield "UHF (3,2) in 5, alpha core, one mode dropped", Point(uneven(size), ((0,), ()), 38, dropped=1), Response
    yield "ROHF (3,1) in 5, two open", OpenPoint(open_model(1, 2, 2, 71, size), lowest(0), 42), OpenResponse


class Set:
    """What the checks need of one case"""

    def __init__(self, point, kind):
        self.point, self.r = point, kind(point)
        self.x = SpinOrbitals(point)
        self.t = spin_amplitudes(point, self.r.t)
        self.singles = {}
        if isinstance(point, OpenPoint):
            for s, part in zip(SPINS, point.singles()):
                self.singles.update({(s * point.k + i, s * point.k + a): y for (i, a), y in part.items() if y})
        self.d0, self.d = whole(point, self.r.unrelaxed), whole(point, self.r.d)
        self.psi = first_function(self.x, self.t, self.singles)
        self.one0, self.one = order_one(self.x, self.d0), order_one(self.x, self.d)
        self.two0, self.two = order_two(self.x, self.d0, self.t), order_two(self.x, self.d, self.t)


# ---- transformations ------------------------------------------------------------------------------------------------------
def tr_009(name, q):
    """Every element: one operator with one independent element at a time, on determinants"""
    x, wrong, seen = q.x, 0, 0
    for a in range(x.size):
        for b in range(a, x.size):
            if x.spin(a) == x.spin(b):
                seen += 1
                wrong += operator_slope(x, q.psi, {(a, b): F(1), (b, a): F(1)}, {}) != (1 + (a != b)) * q.one0[a][b]
    check(f"TR-009 {name}: all {seen} independent elements of the unrelaxed matrix of order one", not wrong and seen == x.k * (x.k + 1))
    pairs, wrong, seen = list(itertools.combinations(range(x.size), 2)), 0, 0
    for a, upper in enumerate(pairs):
        for lower in pairs[a:]:
            key = upper + lower
            if sum(map(x.spin, upper)) == sum(map(x.spin, lower)):
                seen += 1
                wrong += operator_slope(x, q.psi, {}, unit_operator(*key)) != (1 + (upper != lower)) * q.two0[key]
    like, unlike = x.k * (x.k - 1) // 2, x.k ** 2  # pairs of equal and of unequal spins
    check(f"TR-009 {name}: all {seen} independent elements of order two",
          not wrong and seen == like * (like + 1) + unlike * (unlike + 1) // 2)
    check(f"TR-009 {name}: the products of n and D alone, without the amplitudes", order_two(x, q.d0, {}) != q.two0, "control")
    check(f"TR-009 {name}: antisymmetric in each pair, symmetric under exchange of the pairs, zero between spins",
          all(y == -q.two0[b, a, c, d] == -q.two0[a, b, d, c] == q.two0[c, d, a, b] for (a, b, c, d), y in q.two0.items())
          and all(y == 0 for (a, b, c, d), y in q.two0.items() if x.spin(a) + x.spin(b) != x.spin(c) + x.spin(d)))


def single_like(x, key):
    """An element with one more occupied index on one side. For RHF and UHF the derivative with respect to its operator is zero at
    fixed orbitals, because the functional has no singles: the value zero is measured and no convention."""
    p, q, r, s = key
    holes = sum(a in x.occ for a in (p, q)), sum(a in x.occ for a in (r, s))
    return abs(holes[0] - holes[1]) == 1


def tr_009_zeros(name, q):
    x = q.x
    zero = all(y == 0 for key, y in q.two0.items() if single_like(x, key))
    check(f"TR-009 {name}: without singles all elements with one more hole on one side are zero", zero)


def direct_of(x, v, p, q, r, s):
    """What the element for equal spins would be if it followed from those for unequal ones"""
    return v[p, x.k + q, r, x.k + s] - v[p, x.k + q, s, x.k + r]


def tr_010(name, q, numbers):
    x, closed = q.x, isinstance(q.r, Response) and not isinstance(q.point, OpenPoint) and q.point.c[0] == q.point.c[1]
    for label, use in (("both operators", (1, 1)), ("two-electron operator alone", (0, 1))):
        h, v = random_operators(x, numbers, "even" if closed else "any")
        if not use[0]:
            h = {}
        reference, fixed = following_slope(q.point, x, q.psi, h, v)
        dense = zeros(x.size, x.size)
        for (a, b), y in h.items():
            dense[a][b] = y
        if closed:
            check(f"TR-010 {name}, {label}: the operators used here are even and not free of spin",
                  exchanged_spins(x, h) == h and exchanged_spins(x, v) == v
                  and any(v[key] != direct_of(x, v, *key) for key in itertools.product(range(x.k), repeat=4)))
        check(f"TR-010 {name}, {label}: on the reference the conditions hold", fixed)
        check(f"TR-010 {name}, {label}: the relaxed matrices give the derivative", contracted(dense, v, q.one, q.two) == reference)
        check(f"TR-010 {name}, {label}: the unrelaxed ones give it", contracted(dense, v, q.one0, q.two0) != reference, "control")
        check(f"TR-010 {name}, {label}: relaxed order one with unrelaxed order two gives it",
              contracted(dense, v, q.one, q.two0) != reference, "control")


def tr_010_closed(name, q, numbers):
    """What fixes the matrices of a closed shell: they are even, and even operators see every even tensor. Spin-free ones do not."""
    x, k = q.x, q.x.k
    check(f"TR-010 {name}: both pairs are unchanged when alpha and beta are interchanged",
          all(exchanged_spins(x, a) == a for a in (q.two0, q.two)) and all(
              m[p][r] == m[(p + k) % x.size][(r + k) % x.size] for m in (q.one0, q.one) for p in range(x.size) for r in range(x.size)))
    h, v = random_operators(x, numbers, "even")
    check(f"TR-010 {name}: the operators are unchanged too, with numbers for equal spins that do not follow from those for unequal ones",
          exchanged_spins(x, h) == h and exchanged_spins(x, v) == v
          and any(v[key] != direct_of(x, v, *key) for key in itertools.product(range(k), repeat=4)))
    pairs, extra = list(itertools.combinations(range(k), 2)), {}
    for a, (p, r) in enumerate(pairs):
        for s, u in pairs[a:]:
            y = F(numbers.randint(1, 3))
            for (b, c, d, e), z in unit_operator(p, r, s, u).items():
                extra[b, c, d, e] = extra[k + b, k + c, k + d, k + e] = z * y
                extra[b, k + c, d, k + e] = extra[k + b, c, k + d, e] = -z * y
                extra[b, k + c, k + e, d] = extra[k + b, c, e, k + d] = z * y
    legal = extra == exchanged_spins(x, extra) and all(y == -extra[b, a, c, d] == extra[c, d, a, b] for (a, b, c, d), y in extra.items())
    seen = lambda v: sum((v[key] * y for key, y in extra.items()), F(0))
    check(f"TR-010 {name}: spin-free operators do not see an even tensor that is opposite in equal and unequal spins",
          legal and all(seen(random_operators(x, numbers, "free")[1]) == 0 for _ in range(3)))
    check(f"TR-010 {name}: nor do even operators", seen(random_operators(x, numbers, "even")[1]) != 0, "control")


def tr_011(name, q, numbers):
    x, k, point, r = q.x, q.x.k, q.point, q.r
    a, b = ([[F(0)] * k for _ in range(k)] for _ in range(2))
    for m in (a, b):
        for p, s in itertools.combinations(range(k), 2):
            m[p][s] = F(numbers.randint(1, 3))
            m[s][p] = -m[p][s]
    extra = {}
    for p, u, s, w in itertools.product(range(k), repeat=4):
        y = a[p][s] * b[u][w]
        extra[p, k + u, s, k + w] = extra[k + u, p, k + w, s] = y
        extra[p, k + u, k + w, s] = extra[k + u, p, s, k + w] = -y
    other = {key: y + extra.get(key, F(0)) for key, y in q.two.items()}
    check(f"TR-011 {name}: another antisymmetric Hermitian matrix has the same contraction with the real integrals of the model",
          any(extra.values()) and contracted(x.h, x.v, q.one, other) == contracted(x.h, x.v, q.one, q.two)
          and all(y == -other[d, c, e, f] == other[e, f, c, d] for (c, d, e, f), y in other.items()))
    for s, u in ((ALPHA, BETA), (BETA, ALPHA)):  # not one tensor only: no real integral has a part along it
        part = {(p, m, w, n): extra[s * k + p, u * k + w, s * k + m, u * k + n] for p, m, w, n in itertools.product(range(k), repeat=4)}
        carried = spread(part, (point.c[s], point.c[s], point.c[u], point.c[u]))
        check(f"TR-011 {name}: over AOs its average over the eight permutations is zero, spins {s} and {u}",
              any(carried.values()) and not any(average(carried, point.size).values()))
    _, v = random_operators(x, numbers, "any")
    check(f"TR-011 {name}: and with a general operator", contracted(x.h, v, q.one, other) != contracted(x.h, v, q.one, q.two), "control")
    for label, d, two in (("unrelaxed", r.unrelaxed, q.two0), ("relaxed", r.d, q.two)):
        parts = []
        for s, u in itertools.product(SPINS, repeat=2):
            part = {(p, m, w, n): y for (p, w, m, n) in itertools.product(range(k), repeat=4)
                    if (y := two[s * k + p, u * k + w, s * k + m, u * k + n])}
            parts.append((F(1, 2), spread(part, (point.c[s], point.c[s], point.c[u], point.c[u]))))
        found = average(plus(*parts), point.size)
        weights = plus((1, separable_symmetric(r.p, [outer(point.c[s], d[s]) for s in SPINS])), (1, average(nonseparable(r), point.size)))
        check(f"TR-011 {name}, {label}: half of the matrix over AOs, averaged, is the sum of the weights RSP-EQ-021 and RSP-EQ-022",
              {key: y for key, y in found.items() if y} == weights)


def energies(point, q):
    """E_HF, second-order energy from determinants"""
    e = hartree_fock(point.h0, point.g0, determinant(point.c, point.n))[1]
    image = applied(q.x, {(a, i): q.x.f[a][i] for a in q.x.vir for i in q.x.occ if q.singles}, {}, {q.x.reference: F(1)})
    doubles = {key: y for key, y in q.x.v.items() if y and key[0] in q.x.vir and key[1] in q.x.vir and key[2] in q.x.hol and key[3] in q.x.hol}
    image.update(applied(q.x, {}, doubles, {q.x.reference: F(1)}))
    return e, inner(image, q.psi)


def tr_012(name, q, residual, numbers):
    x, point = q.x, q.point
    e, second = energies(point, q)
    raw = contracted(x.h, x.v, q.one0, q.two0)
    check(f"TR-012 {name}: energy from the unrelaxed matrices", raw == e + second and second != 0)
    if isinstance(point, OpenPoint):
        g = point.conditions()
        shift = 2 * sum((z * g[pair] for pair, z in zip(q.r.pairs, q.r.z)), F(0))
    else:
        shift = 2 * sum((z * x.f[s * x.k + a][s * x.k + i] for (s, a, i), z in zip(q.r.pairs, q.r.z)), F(0))
    relaxed = contracted(x.h, x.v, q.one, q.two)
    check(f"TR-012 {name}: energy from the relaxed ones is the corrected energy", relaxed == raw + shift and (shift != 0) == residual)
    if residual:
        check(f"TR-012 {name}: both pairs have one energy", relaxed != raw, "control")
    trace = sum((q.d[a][b] * x.f[a][b] for a in range(x.size) for b in range(x.size)), F(0))
    pair_part = F(1, 2) * sum((y * x.v[key] for key, y in q.t.items()), F(0))
    check(f"TR-012 {name}: relaxed energy from order one alone, with f and the doubles", relaxed == e + pair_part + trace)
    d = zeros(x.size, x.size)
    for a, b in itertools.combinations_with_replacement(range(x.size), 2):
        if x.spin(a) == x.spin(b):
            d[a][b] = d[b][a] = F(numbers.randint(-3, 3), 5)
    t = {key: 3 * y for key, y in q.t.items()}
    value = e + 3 * pair_part + sum((d[a][b] * x.f[a][b] for a in range(x.size) for b in range(x.size)), F(0))
    check(f"TR-012 {name}: MPG-EQ-014 for an arbitrary D and other amplitudes",
          contracted(x.h, x.v, order_one(x, d), order_two(x, d, t)) == value)


def tr_013(name, q):
    x, k = q.x, q.x.k
    for label, d, one, two in (("unrelaxed", q.d0, q.one0, q.two0), ("relaxed", q.d, q.one, q.two)):
        ok = plain = True
        for p, r in itertools.product(range(x.size), repeat=2):
            if x.spin(p) != x.spin(r):
                continue
            sign = 1 - (p in x.occ) - (r in x.occ)
            for u in SPINS:
                left = sum((two[p, m, r, m] for m in range(u * k, (u + 1) * k)), F(0))
                same = u == x.spin(p)
                ok = ok and left == (x.n[u] - same) * one[p][r] + same * sign * d[p][r]
                plain = plain and left == (x.n[u] - same) * one[p][r]
        check(f"TR-013 {name}, {label}: partial traces for each removed spin", ok)
        if any(map(any, d)):
            check(f"TR-013 {name}, {label}: they are those of a state, RDM-EQ-007", not plain, "control")
        count = len(x.occ)
        total = sum((two[p, m, p, m] for p in range(x.size) for m in range(x.size)), F(0))
        check(f"TR-013 {name}, {label}: whole trace", total == count * (count - 1) + 2 * sum((d[a][a] for a in x.vir), F(0)))


def tr_013_one_beta():
    point = Point(unrestricted(53, (3, 1, 4)), lowest(0), 51)
    q = Set(point, Response)
    x, k = q.x, q.x.k
    i = k
    found = [(q.two0[i, a, i, a], q.d0[a][a]) for a in x.vir if a >= k]
    check("TR-013 one beta electron: the elements with two beta indices on each side are D_aa, none negative and one positive",
          all(y == d >= 0 for y, d in found) and max(found)[0] > 0)
    check("TR-013 one beta electron: this block is zero, as for a state",
          any(y for key, y in q.two0.items() if all(p >= k for p in key)), "control")
    q = Set(Point(unrestricted(59, (2, 0, 4)), lowest(0), 52), Response)
    check("TR-013 no beta electron: every element with a beta index is zero, relaxed too",
          not any(y for two in (q.two0, q.two) for key, y in two.items() if any(p >= q.x.k for p in key)) and any(q.t.values()))


def tr_014(name, q):
    x, k, r = q.x, q.x.k, q.r
    for label, d, two in (("unrelaxed", r.unrelaxed, q.two0), ("relaxed", r.d, q.two)):
        ok = all(y == two[s * k + a, u * k + b, s * k + c, u * k + e]
                 for (s, u), part in block_elements(q.point, d, r.t).items() for (a, b, c, e), y in part.items())
        check(f"TR-014 {name}, {label}: spin blocks", ok)
    change = combine((1, q.d), (-1, q.d0))
    check(f"TR-014 {name}: the relaxed matrix is the updated unrelaxed one", updated(x, q.two0, change) == q.two and q.two != q.two0)


def tr_015(name, q):
    """The matrices in the common orbitals: every index turned, against the same formula with turned D and t"""
    point, x, k = q.point, q.x, q.x.k
    turn = whole(point, point.turn)
    back = lambda m: times(turn, times(m, transposed(turn)))
    common = SpinOrbitals(point, [point.common] * 2)
    dimension = range(x.size)

    def turned(a):
        for place in range(4):
            out = {}
            for key, y in a.items():
                if y:
                    for p in dimension:
                        if turn[p][key[place]]:
                            at = key[:place] + (p,) + key[place + 1:]
                            out[at] = out.get(at, F(0)) + turn[p][key[place]] * y
            a = out
        return a

    t = turned(q.t)
    for label, d, two in (("unrelaxed", q.d0, q.two0), ("relaxed", q.d, q.two)):
        moved = {key: y for key, y in turned(two).items() if y}
        built = {key: y for key, y in order_two(common, back(d), t).items() if y}
        check(f"TR-015 {name}, {label}: order two in the common orbitals", moved == built)
        check(f"TR-015 {name}, {label}: energy with the integrals of the common orbitals",
              contracted(common.h, common.v, order_one(common, back(d)), order_two(common, back(d), t)) == contracted(x.h, x.v, order_one(x, d), two))
    core = [m for m in x.core]
    check(f"TR-015 {name}: a frozen orbital is one common orbital", any(sum(1 for p in dimension if turn[p][m]) > 1 for m in core), "control")
    check(f"TR-015 {name}: amplitudes of the common orbitals have no element with the lowest closed orbitals",
          any(y for key, y in t.items() if y and key[0] in (0, k)), "control")


def tr_016(name, q):
    point, x, k, r = q.point, q.x, q.x.k, q.r
    frame = [[y / root(point.s[j]) for j, y in enumerate(row[:point.kept])] for row in point.u]  # retained orthonormal frame, AO rows
    into = times(transposed(frame), point.s0)
    closed = not isinstance(point, OpenPoint) and point.c[0] == point.c[1]
    for label, d in (("unrelaxed", r.unrelaxed), ("relaxed", r.d)):
        gamma = [combine((1, d[s]), (1, [[F(p == m and p < point.n[s]) for m in range(k)] for p in range(k)])) for s in SPINS]
        ao = [outer(point.c[s], gamma[s]) for s in SPINS]
        over = [times(into, times(a, transposed(into))) for a in ao]
        check(f"TR-016 {name}, {label}: occupations of each spin from orbitals and from AO matrices in the retained frame",
              all(characteristic(over[s]) == characteristic(gamma[s]) for s in SPINS))
        both = combine((1, over[0]), (1, over[1]))
        check(f"TR-016 {name}, {label}: they add up to the electrons", sum((both[p][p] for p in range(k)), F(0)) == sum(point.n)
              and all(sum((gamma[s][p][p] for p in range(k)), F(0)) == point.n[s] for s in SPINS))
        if closed:
            check(f"TR-016 {name}, {label}: spin-summed occupations are twice those of a spin", both == combine((2, over[0])))
        else:
            check(f"TR-016 {name}, {label}: sum of the matrices in orbitals of different spins in place of the common frame",
                  characteristic(both) != characteristic(combine((1, gamma[0]), (1, gamma[1]))), "control")
        dropped, total = [F(0)] * (point.size - point.kept), combine((1, ao[0]), (1, ao[1]))
        check(f"TR-016 {name}, {label}: gamma S over all functions has the same eigenvalues and {len(dropped)} zeros, spins and sum",
              all(characteristic(times(a, point.s0)) == characteristic(g) + dropped for a, g in (*zip(ao, gamma), (total, both))))
        check(f"TR-016 {name}, {label}: so has gamma without S", characteristic(total) != characteristic(both) + dropped, "control")
        if label == "unrelaxed" and not q.singles:
            part = lambda s, space: [[gamma[s][p][m] for m in space] for p in space]
            check(f"TR-016 {name}: without singles occupied occupations are at most one, virtual ones not negative",
                  all(positive_roots(part(s, range(point.n[s])), F(1)) == 0 for s in SPINS if point.n[s])
                  and all(positive_roots(combine((-1, part(s, range(point.n[s], k))))) == 0 for s in SPINS if point.n[s] < k))
        if label == "relaxed":
            for s in SPINS:
                for m in point.frozen[s]:
                    plane = frozen_plane(gamma[s], m)
                    if plane is None:
                        continue
                    c, square = plane
                    u = [y if p != m else F(0) for p, y in enumerate(gamma[s][m])]  # not normalized: u u = v^2
                    e = [F(p == m) for p in range(k)]
                    form = lambda a, b: sum((a[p] * (gamma[s][p][w] - (p == w)) * b[w] for p in range(k) for w in range(k)), F(0))
                    check(f"TR-016 {name}: frozen orbital {m} of spin {s}, MPG-EQ-113",
                          (form(e, e), form(e, u), form(u, u)) == (0, square, -c * square))
                    check(f"TR-016 {name}: frozen orbital {m} of spin {s}, MPG-EQ-020, an occupation above one",
                          square > 0 and at_bound(gamma[s], m))
                    check(f"TR-016 {name}: spin {s}, occupations lie between zero and one",
                          positive_roots(gamma[s], F(1)) != 0 or positive_roots(combine((-1, gamma[s]))) != 0, "control")


def tr_016_bound():
    """MPG-EQ-020 where it is an equality, and its size for two ways to a small row"""
    plane = lambda c, v: [[F(1), v, F(0)], [v, 1 - c, F(0)], [F(0), F(0), F(1, 3)]]
    for c, v, value in ((F(3), F(2), F(1)), (F(-3, 2), F(1), F(2)), (F(0), F(1, 5), F(1, 5))):
        g = plane(c, v)
        found = frozen_plane(g, 0)
        at = signs_beyond(g, *found)
        check(f"TR-016 a plane alone, c = {c}, v = {v}: the largest occupation is the bound, {1 + value}",
              found == (c, v * v) and at_bound(g, 0) and at[-1] == 0 and min(at) == 0 and positive_roots(g, 1 + value) == 0
              and positive_roots(g, 1 + value - F(1, 10 ** 9)) == 1)
        check(f"TR-016 a plane alone, c = {c}, v = {v}: it is larger", not at_bound(g, 0, F(1, 10 ** 9)), "control")
    # c = x and v = x: the excess (sqrt 5 - 1) x / 2 is of first order in the row, between x / 2 and x
    small = [F(1, 10 ** n) for n in (2, 4, 6)]
    check("TR-016 depletion of the size of the row: the excess is of first order",
          all(positive_roots(plane(x, x), 1 + x / 2) == 1 and positive_roots(plane(x, x), 1 + x) == 0 for x in small))
    check("TR-016 c = 1: the excess is between v^2 / 2 and v^2",
          all(positive_roots(plane(F(1), x), 1 + x * x / 2) == 1 and positive_roots(plane(F(1), x), 1 + x * x) == 0 for x in small))


def main():
    numbers = random.Random(43)
    for index, (name, point, kind) in enumerate(cases()):
        q = Set(point, kind)
        check(f"{name}: amplitudes present, singles {'present' if q.singles else 'absent'}",
              any(q.t.values()) and bool(q.singles) == isinstance(point, OpenPoint))
        if index in (0, 1, 3):
            tr_009(name, q)
        if not q.singles:
            tr_009_zeros(name, q)
        tr_010(name, q, numbers)
        if kind is Response and point.c[0] == point.c[1]:
            tr_010_closed(name, q, numbers)
        tr_011(name, q, numbers)
        tr_012(name, q, False, numbers)
        tr_013(name, q)
        tr_014(name, q)
        if isinstance(point, OpenPoint):
            tr_015(name, q)
        tr_016(name, q)
    tr_013_one_beta()
    tr_016_bound()
    for name, point, kind in residual_cases():
        tr_012(f"{name}, at a residual", Set(point, kind), True, numbers)
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
