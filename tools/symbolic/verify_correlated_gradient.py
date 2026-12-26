#!/usr/bin/env python3
"""Verification of docs/derivations/gradients/correlated-gradients.md, RSP-TR-018 to RSP-TR-023.

Fractions of integers throughout: nothing is rounded and every difference must
vanish. Kinds of evidence:

  finite   exact, for the models run only. Not a proof for every size; the
           derivation is the general argument.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

Models: determinants of RHF, UHF and ROHF over nonorthogonal functions from verify_orbital_response.py
and verify_rohf_response.py, with frozen orbitals and dropped modes, two open orbitals, stationary or with a
residual. The derivative integrals are random with the symmetry of real integrals. The functions are grouped
into shells of one and two functions for the sums over shells. There are no nuclear coordinates and no nuclear term:
every term is an electronic one, and the "forces" of RSP-TR-023 belong to random derivative integrals.

References: the derivative of the energy by one response calculation for the coordinate, without a multiplier; the
contraction over spin orbitals of RSP-EQ-009; full sums over all functions; a family of determinants that is rotated
together with its functions.

Transformations (source -> target; assumptions RSP-AS-001 to RSP-AS-007 for the reference, real orbitals):
RSP-TR-018  RSP-EQ-121 -> RSP-EQ-020 to 023: weights over AOs, every term apart and the total.
RSP-TR-019  RSP-EQ-122, 123 -> RSP-EQ-025: symmetrized weights; canonical shell quartets with their multiplicity.
RSP-TR-020  RSP-EQ-022, 023 -> RSP-EQ-024: weights for one pair of shells from a half-transformed array.
RSP-TR-021  RSP-EQ-026: reference parts against a calculation without correlation on the same determinant, correlation
            parts from the generalized matrix without the reference; without correlation the gradient of M5.
RSP-TR-022  RSP-EQ-124: derivative of the corrected energy along any family of determinants.
RSP-TR-023  RSP-EQ-125 -> RSP-EQ-027: sums of forces of each term, torque of the total.

Usage: verify_correlated_gradient.py [weights | families]
       weights: RSP-TR-018 to 021; families: RSP-TR-022, 023; without an argument both.
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F

from verify_mp2_densities import four_index, unrestricted
from verify_orbital_response import Point, Response, closed_form, columns, combine, coulomb, exchange, follow, outer, trace, two_electron
from verify_rohf_mp2 import (ALPHA, BETA, closed_shell, congruent, lowest, orthogonal, prescribed, random_repulsion, times,
                             transposed, with_focks, zeros)
from verify_rohf_response import OpenPoint, OpenResponse, open_model
from verify_rohf_response import follow as follow_open

FAILURES = []
SPINS = (ALPHA, BETA)


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


# ---- weights over AOs -----------------------------------------------------------------------
def spread(values, matrices):
    """Sum of values[p, q, r, s] m0[mu][p] m1[nu][q] m2[la][r] m3[ka][s] for a sparse array."""
    for place, m in enumerate(matrices):
        out = {}
        for key, y in values.items():
            if y:
                for mu, row in enumerate(m):
                    if row[key[place]]:
                        at = key[:place] + (mu,) + key[place + 1:]
                        out[at] = out.get(at, F(0)) + y * row[key[place]]
        values = out
    return values


def plus(*terms):
    out = {}
    for factor, a in terms:
        for key, y in a.items():
            out[key] = out.get(key, F(0)) + factor * y
    return {key: y for key, y in out.items() if y}


def nonseparable(r):
    """RSP-EQ-121, last term: not symmetrized."""
    c, parts = r.x.c, []
    for (s, u), t in r.t.items():
        parts.append((1, spread({(i, a, j, b): y for (i, j, a, b), y in t.items()}, (c[s], c[s], c[u], c[u]))))
    return plus(*parts)


def separable(p, d):
    """RSP-EQ-121, first terms: not symmetrized. `d` zero gives those of the reference."""
    n, out = range(len(p[0])), {}
    whole, extra = combine((1, p[0]), (1, p[1])), combine((1, d[0]), (1, d[1]))
    for m, v, l, k in itertools.product(n, repeat=4):
        out[m, v, l, k] = (F(1, 2) * whole[m][v] + extra[m][v]) * whole[l][k] - sum(
            ((F(1, 2) * p[s][m][l] + d[s][m][l]) * p[s][v][k] for s in SPINS), F(0))
    return out


def separable_symmetric(p, d):
    """RSP-EQ-021"""
    n, out = range(len(p[0])), {}
    whole, extra = combine((1, p[0]), (1, p[1])), combine((1, d[0]), (1, d[1]))
    for m, v, l, k in itertools.product(n, repeat=4):
        direct = whole[m][v] * whole[l][k] + extra[m][v] * whole[l][k] + whole[m][v] * extra[l][k]
        cross = F(0)
        for s in SPINS:
            a, b = p[s], d[s]
            cross += a[m][l] * a[v][k] + a[m][k] * a[v][l]
            cross += b[m][l] * a[v][k] + a[m][l] * b[v][k] + b[m][k] * a[v][l] + a[m][k] * b[v][l]
        out[m, v, l, k] = F(1, 2) * direct - F(1, 4) * cross
    return out


def images(key):
    m, v, l, k = key
    return ((m, v, l, k), (v, m, l, k), (m, v, k, l), (v, m, k, l), (l, k, m, v), (k, l, m, v), (l, k, v, m), (k, l, v, m))


def average(w, size):
    """RSP-EQ-122"""
    return {key: sum((w.get(at, F(0)) for at in images(key)), F(0)) / 8 for key in itertools.product(range(size), repeat=4)}


def full(w, g):
    return sum((y * g[key] for key, y in w.items() if y), F(0))


# ---- shells -------------------------------------------------------------------------------------
def shells_of(size):
    """Shells of one and two functions"""
    out, at = [], 0
    for count in itertools.cycle((1, 2)):
        if at >= size:
            return out
        out.append(range(at, min(at + count, size)))
        at += count


def canonical(w, g, shells):
    """RSP-EQ-025: each canonical quartet of shells once, whole blocks, with its multiplicity."""
    total, count = F(0), len(shells)
    for i in range(count):
        for j in range(i + 1):
            for k in range(i + 1):
                for l in range(k + 1):
                    ij, kl = i * (i + 1) // 2 + j, k * (k + 1) // 2 + l
                    if kl <= ij:
                        many = (1 if i == j else 2) * (1 if k == l else 2) * (1 if ij == kl else 2)
                        total += many * sum((w.get(key, F(0)) * g[key] for key in itertools.product(*(shells[q] for q in (i, j, k, l)))), F(0))
    return total


def pair_weights(sets, shells, size, both=True):
    """RSP-EQ-024. sets: (t, c1, c2) with t[i, j, a, b], one entry for each pair of spins, i, a over c1 and j, b over c2.
    Yields (M, N, weights) for N <= M; only functions of the shells up to M appear as the second pair."""
    for m, shell in enumerate(shells):
        done = range(shell[-1] + 1)
        half = []
        for t, c1, c2 in sets:
            b = {}
            first, second = {}, {}
            for (i, j, a, q), y in t.items():
                if y:
                    for mu in shell:
                        first[mu, a, j, q] = first.get((mu, a, j, q), F(0)) + c1[mu][i] * y
                        second[mu, i, j, q] = second.get((mu, i, j, q), F(0)) + c1[mu][a] * y
            for part in ((first, second) if both else (first,)):
                for (mu, p, j, q), y in part.items():
                    for nu in done:
                        b[mu, nu, j, q] = b.get((mu, nu, j, q), F(0)) + F(1, 2) * c1[nu][p] * y
            half.append((b, c2))
        for n in range(m + 1):
            out = {}
            for b, c2 in half:
                for mu, nu in itertools.product(shell, shells[n]):
                    flat = [(j, q, y) for (m1, n1, j, q), y in b.items() if (m1, n1) == (mu, nu) and y]
                    for la, ka in itertools.product(done, repeat=2):
                        value = sum((y * (c2[la][j] * c2[ka][q] + c2[ka][j] * c2[la][q]) for j, q, y in flat), F(0))
                        out[mu, nu, la, ka] = out.get((mu, nu, la, ka), F(0)) + F(1, 2) * value
            yield m, n, out


# ---- gradient over AOs ------------------------------------------------------------------------------
def truncation(x, big):
    """RSP-EQ-008 for one matrix"""
    total = F(0)
    for d in range(x.kept, x.size):
        for j in range(x.kept):
            gone, kept = columns(x.u, [d]), columns(x.u, [j])
            element = lambda a: times(transposed(gone), times(a, kept))[0][0]
            total += element(x.s1) * element(big) / (x.s[j] - x.s[d])
    return total


def reference_matrices(r):
    """RSP-EQ-026, first parts of the energy-weighted density and of the matrix of the dropped modes"""
    return (combine(*((1, times(q, times(f, q))) for q, f in zip(r.p, r.fock))), combine(*((2, times(f, q)) for q, f in zip(r.p, r.fock))))


def correlation_matrices(x, r):
    """RSP-EQ-026, second parts, from the generalized matrix without the reference: AO rows, no difference is formed."""
    omega, big, g = zeros(x.size, x.size), zeros(x.size, x.size), two_electron(x.g0, r.d_ao)
    for s in SPINS:
        c = x.c[s]
        occupied = [[y if p < x.n[s] else F(0) for p, y in enumerate(row)] for row in c]
        part = combine((1, r.theta[s]), (2, times(r.fock[s], times(c, r.d[s]))), (2, times(g[s], occupied)))
        half = times(transposed(c), part)
        omega = combine((1, omega), (F(1, 4), outer(c, combine((1, half), (1, transposed(half))))))
        big = combine((1, big), (1, times(part, transposed(c))))
    return omega, big


def terms(x, r, weights=None):
    """RSP-EQ-020 and RSP-EQ-026: reference and correlation part of each term."""
    zero = [zeros(x.size, x.size)] * 2
    p, d = combine((1, r.p[0]), (1, r.p[1])), combine((1, r.d_ao[0]), (1, r.d_ao[1]))
    (reference, big), (omega_c, big_c) = reference_matrices(r), correlation_matrices(x, r)
    if weights is None:
        weights = [separable_symmetric(r.p, zero), separable_symmetric(r.p, r.d_ao), average(nonseparable(r), x.size)]
    first = full(weights[0], x.g1)
    return {"one": (trace(p, x.h1), trace(d, x.h1)), "two": (first, full(weights[1], x.g1) - first), "pairs": (F(0), full(weights[2], x.g1)),
            "overlap": (-trace(reference, x.s1), -trace(omega_c, x.s1)),
            "dropped": (truncation(x, big), truncation(x, big_c))}


def total(parts):
    return sum((a + b for a, b in parts.values()), F(0))


def uncorrelated(x, kind):
    """The equations of parts B and B2 on the same determinant with all occupied orbitals frozen"""
    y = same_determinant(x)
    y.s1, y.h1, y.g1, y.frozen = x.s1, x.h1, x.g1, tuple(tuple(range(n)) for n in x.n)
    y.known = {key: x.known[key] for key in ("fock", "common fock", "matrix", ("matrix", True)) if key in x.known}
    return kind(y)


# ---- cases ---------------------------------------------------------------------------------------------
def uneven(residual, seed=71, shape=(3, 2, 5)):
    """UHF with canonical orbitals inside the spaces of each spin and a coupling between them: a residual in both spins."""
    numbers, (na, nb, k) = random.Random(seed), shape
    made = []
    for n in (na, nb):
        levels = [F(-9 + 2 * i) + F(numbers.randint(0, 3), 4) for i in range(n)] + [F(3 + 2 * a) + F(numbers.randint(0, 3), 4) for a in range(k - n)]
        coupling = [[residual * F(numbers.choice((-3, -2, -1, 1, 2, 3)), 4) for _ in range(k - n)] for _ in range(n)]
        made.append((*prescribed((orthogonal(n, numbers), orthogonal(k - n, numbers)), levels, coupling), levels))
    (qa, fa, ea), (qb, fb, eb) = made
    return with_focks(random_repulsion(k, numbers), (na, nb), fa, fb, (qa, qb), (ea, eb))


def cases(residual=F(0)):
    """(name, point, response, reference family)."""
    shell = lambda: closed_shell(2, 2, 21, residual)
    yield "RHF (2,2) in 4, one frozen, one mode dropped", Point(shell(), lowest(1), 31, dropped=1), Response, follow
    yield "RHF (2,2) in 4", Point(shell(), lowest(0), 32), Response, follow
    if not residual:
        yield "UHF (3,2) in 5, unequal cores", Point(unrestricted(52), ((0,), ()), 33), Response, follow
        yield "UHF (2,1) in 4, one mode dropped", Point(unrestricted(55, (2, 1, 4)), lowest(0), 34, dropped=1), Response, follow
    else:
        yield "UHF (3,2) in 5, alpha core, one mode dropped", Point(uneven(residual), ((0,), ()), 38, dropped=1), Response, follow
    yield "ROHF (3,1) in 5, two open, all active", OpenPoint(open_model(1, 2, 2, 71, residual), lowest(0), 35), OpenResponse, follow_open
    yield ("ROHF (4,2) in 5, two open, one frozen of each spin, one mode dropped",
           OpenPoint(open_model(2, 2, 1, 74, residual), lowest(1), 36, dropped=1), OpenResponse, follow_open)
    yield ("ROHF (3,2) in 5, one frozen of each spin", OpenPoint(open_model(2, 1, 2, 73, residual), lowest(1), 37), OpenResponse, follow_open)


# ---- transformations ---------------------------------------------------------------------------------------
def tr_018_to_021(name, x, kind, walk, numbers):
    r = kind(x)
    family = walk(x, numbers)
    reference = family.reference_slope() + family.correlation_slope()
    plain_pairs, plain, bare = nonseparable(r), separable(r.p, r.d_ao), separable(r.p, [zeros(x.size, x.size)] * 2)
    pairs, both, alone = average(plain_pairs, x.size), separable_symmetric(r.p, r.d_ao), separable_symmetric(r.p, [zeros(x.size, x.size)] * 2)
    parts = terms(x, r, [alone, both, pairs])
    check(f"TR-018 {name}: gradient from weights over AOs against the derivative of the energy", total(parts) == reference)
    first = two_electron(x.g1, r.p)
    check(f"TR-018 {name}: separable weight against spin orbitals, reference and correlation part",
          parts["two"] == (F(1, 2) * sum((trace(q, w) for q, w in zip(r.p, first)), F(0)), sum((trace(d, w) for d, w in zip(r.d_ao, first)), F(0))))
    orbital = F(0)
    for (s, u), t in r.t.items():
        v = four_index(x.g1, x.size, (x.c[s], x.c[s], x.c[u], x.c[u]))
        orbital += sum((y * v[i, a, j, b] for (i, j, a, b), y in t.items()), F(0))
    check(f"TR-018 {name}: nonseparable weight against spin orbitals", parts["pairs"][1] == orbital != 0)
    for key, (a, b) in parts.items():
        if b:
            check(f"TR-018 {name}: total without the correlation part of the term '{key}'", total(parts) - b != reference, "control")

    size = x.size
    check(f"TR-019 {name}: RSP-EQ-021 and RSP-EQ-022 are the averages RSP-EQ-122 of RSP-EQ-121",
          average(plain, size) == both and average(bare, size) == alone and all(pairs[key] == pairs[at] for key in pairs for at in images(key)))
    check(f"TR-019 {name}: the weights of RSP-EQ-121 have this symmetry without the average",
          any(plain_pairs.get(key, F(0)) != plain_pairs.get(at, F(0)) for key in pairs for at in images(key)), "control")
    shells = shells_of(size)
    whole = plus((1, both), (1, pairs))
    check(f"TR-019 {name}: canonical shell quartets give the full sum", canonical(whole, x.g1, shells) == full(whole, x.g1)
          == full(plain, x.g1) + full(plain_pairs, x.g1))
    wild = {key: F(numbers.randint(-4, 4), 3) for key in pairs}
    check(f"TR-019 {name}: the same for arbitrary weights after the average", canonical(average(wild, size), x.g1, shells) == full(wild, x.g1))
    check(f"TR-019 {name}: arbitrary weights without the average", canonical(wild, x.g1, shells) != full(wild, x.g1), "control")

    sets = [(t, x.c[s], x.c[u]) for (s, u), t in r.t.items()]
    stream = lambda **o: all(y == pairs[key] for _, _, w in pair_weights(sets, shells, size, **o) for key, y in w.items())
    seen = sum(len(w) for _, _, w in pair_weights(sets, shells, size))
    expected = sum(len(a) * len(b) * (a[-1] + 1) ** 2 for i, a in enumerate(shells) for b in shells[:i + 1])
    check(f"TR-020 {name}: weights of every pair of shells from the half-transformed array", seen == expected and stream())
    check(f"TR-020 {name}: with one of the two assignments of the first pair", not stream(both=False), "control")
    if name.startswith("RHF"):
        c, n, e = x.c[0], x.n[0], x.e[0]
        v = four_index(x.g0, size, (c, c, c, c))
        hol, vir = x.active(0), range(n, x.k)
        t = {(i, j, a, b): v[i, a, j, b] / (e[i] + e[j] - e[a] - e[b]) for i in hol for j in hol for a in vir for b in vir}
        tilde = {(i, j, a, b): 2 * y - t[i, j, b, a] for (i, j, a, b), y in t.items()}
        same = all(2 * w[key] == pairs[key] for _, _, w in pair_weights([(tilde, c, c)], shells, size) for key in w)
        check(f"TR-020 {name}: closed-shell form RSP-EQ-023", same)
        if len(hol) > 1:  # with one active hole both are the same
            check(f"TR-020 {name}: closed-shell form with the bare amplitudes",
                  not all(2 * w[key] == pairs[key] for _, _, w in pair_weights([(t, c, c)], shells, size) for key in w), "control")
        d = closed_form(x)[0]
        d_ao, p = outer(c, d), combine((2, r.p[0]))
        closed = {}
        for m, q, l, k in itertools.product(range(size), repeat=4):
            closed[m, q, l, k] = (F(1, 2) * (p[m][q] * p[l][k] + d_ao[m][q] * p[l][k] + p[m][q] * d_ao[l][k])
                                  - F(1, 8) * (p[m][l] * p[q][k] + p[m][k] * p[q][l] + d_ao[m][l] * p[q][k] + p[m][l] * d_ao[q][k]
                                               + d_ao[m][k] * p[q][l] + p[m][k] * d_ao[q][l]))
        check(f"TR-018 {name}: closed-shell separable weight RSP-EQ-023", closed == both)

    single = uncorrelated(x, kind)
    (omega, big), (omega_c, big_c) = reference_matrices(r), correlation_matrices(x, r)
    check(f"TR-021 {name}: reference matrices, those of the same determinant without correlation", (omega, big) == (single.omega, single.big))
    found = (trace(combine((1, r.p[0]), (1, r.p[1])), x.h1), F(1, 2) * sum((trace(q, w) for q, w in zip(r.p, first)), F(0)), F(0),
             -trace(single.omega, x.s1), truncation(x, single.big))
    check(f"TR-021 {name}: every reference term, that of the same determinant without correlation",
          tuple(a for a, _ in parts.values()) == found and sum(found, F(0)) == single.slope())
    check(f"TR-021 {name}: correlation matrices from the generalized matrix without the reference",
          combine((1, omega), (1, omega_c)) == r.omega and combine((1, big), (1, big_c)) == r.big and any(map(any, omega_c)))
    check(f"TR-021 {name}: terms of the reference and of the correlation add up to RSP-EQ-009", total(parts) == r.slope())
    if x.kept < x.size:
        check(f"TR-021 {name}: the term of dropped modes has no correlation part", parts["dropped"][1] != 0, "control")


def tr_021_limit():
    for name, x, kind in (("RHF", Point(closed_shell(2, 2, 21, F(1, 16)), lowest(2), 41, dropped=1), Response),
                          ("ROHF, two open", OpenPoint(open_model(2, 2, 1, 74, F(1, 16)), ((0, 1, 2, 3), (0, 1)), 42, dropped=1), OpenResponse)):
        r = kind(x)
        parts = terms(x, r)
        check(f"TR-021 {name}, all occupied orbitals frozen, at a residual, one mode dropped: every correlation part is zero",
              not any(b for _, b in parts.values()) and total(parts) == r.slope() and parts["dropped"][0] != 0)


def conditions(x, r):
    """Pairs, their conditions and their multipliers: (spin or None, upper, lower) -> value"""
    if isinstance(x, OpenPoint):
        g = x.conditions()
        return [((None, a, i), g[a, i], z) for (a, i), z in zip(r.pairs, r.z)]
    f = [congruent(x.c[s], r.fock[s]) for s in SPINS]
    return [((s, a, i), f[s][a][i], z) for (s, a, i), z in zip(r.pairs, r.z)]


def skew_parts(x, r):
    """Antisymmetric parts of the generalized matrix: one summed matrix for ROHF, else one for each spin"""
    parts = [r.summed()] if isinstance(x, OpenPoint) else r.generalized
    return [combine((1, m), (-1, transposed(m))) for m in parts]


def frames(x):
    return [x.common] if isinstance(x, OpenPoint) else x.c


def defect_of_gradient(x, r, turns, dz):
    """Right-hand side of RSP-EQ-124 without the gradient. turns: antisymmetric part of C^T S C' for each frame."""
    value = F(0)
    for skew, k in zip(skew_parts(x, r), turns):
        value += sum((k[p][q] * skew[p][q] for p in range(x.k) for q in range(p)), F(0))
    metric = [congruent(c, x.s1) for c in frames(x)]
    for ((s, a, i), g, _), y in zip(conditions(x, r), dz):
        value += 2 * g * y - g * metric[s or 0][a][i]
    return value


def tr_022(numbers):
    for name, x, kind, walk in cases(F(1, 16)):
        x_open = isinstance(x, OpenPoint)
        r = kind(x, extra=lambda q: [F(numbers.randint(-3, 3), 4) for _ in q.pairs])
        if x_open:
            fixed = {pair: F(numbers.randint(-3, 3), 2) for pair in r.pairs}
        else:
            one = {pair: F(numbers.randint(-3, 3), 2) for pair in x.rotations(0)}
            fixed = [one, one] if name.startswith("RHF") else [{pair: F(numbers.randint(-3, 3), 2) for pair in x.rotations(s)} for s in SPINS]
        family, turns, change = walk(x, numbers, fixed), [], {}
        if x_open:
            action = times(transposed(x.common), times(x.s0, family.dcommon))
            turns.append(combine((F(1, 2), action), (F(-1, 2), transposed(action))))
            change = {(None, *pair): y for pair, y in family.condition_change().items()}
        else:
            for s in SPINS:
                # The rotations inside the spaces belong to the canonical orbitals and are taken off: the frame of z follows
                # the virtual-occupied rotation alone.
                k = zeros(x.k, x.k)
                for (a, i), y in fixed[s].items():
                    k[a][i], k[i][a] = y, -y
                turns.append(k)
                action = times(transposed(x.c[s]), times(x.s0, family.dc[s]))
                own = combine((F(1, 2), action), (F(-1, 2), transposed(action)), (-1, k))
                f, df = congruent(x.c[s], r.fock[s]), family.mo_change(s)
                rest = combine((1, df), (-1, times(f, own)), (1, times(own, f)))
                change.update({(s, a, i): rest[a][i] for a, i in x.rotations(s)})
        dz = [F(numbers.randint(-3, 3), 5) for _ in r.pairs]
        listed = conditions(x, r)
        reference = family.reference_slope() + family.correlation_slope()
        reference += 2 * sum((z * change[pair] + g * y for (pair, g, z), y in zip(listed, dz)), F(0))
        gradient = total(terms(x, r))
        extra = defect_of_gradient(x, r, turns, dz)
        check(f"TR-022 {name}, at a residual, arbitrary multipliers: derivative of the corrected energy along a family", reference == gradient + extra)
        check(f"TR-022 {name}, at a residual: the gradient alone is this derivative", extra != 0, "control")


def same_determinant(x):
    """A copy for other derivative integrals. What depends on the determinant alone is kept."""
    y = x.still()
    y.known = {key: value for key, value in x.known.items() if key != "fock of g1" and "g1" not in key}
    return y


def turned_functions(x, a):
    """Derivatives of S, h and the integrals if the functions change by the matrix 1 + x A."""
    y = same_determinant(x)
    both = lambda m: combine((1, times(transposed(a), m)), (1, times(m, a)))
    y.s1, y.h1 = both(x.s0), both(x.h0)
    y.g1 = {key: F(0) for key in x.g0}
    for place in range(4):
        part = four_index(x.g0, x.size, [a if q == place else None for q in range(4)])
        y.g1 = {key: value + part[key] for key, value in y.g1.items()}
    return y


def tr_023(numbers):
    for residual in (F(0), F(1, 16)):
        for name, x, kind, _ in cases(residual):
            size = x.size
            skew = zeros(size, size)
            for p, q in itertools.combinations(range(size), 2):
                skew[p][q] = F(numbers.randint(-3, 3), 2)
                skew[q][p] = -skew[p][q]
            kind(x)  # fills what later points of this determinant share
            y = turned_functions(x, skew)
            label = f"TR-023 {name}{', at a residual' if residual else ''}"
            if not residual:
                r = kind(y)
                parts = terms(y, r)
                check(f"{label}: no torque if the functions turn by an orthogonal matrix", total(parts) == 0)
                check(f"{label}: no torque in each term", any(a + b for a, b in parts.values()), "control")
                wild = [[F(numbers.randint(-3, 3), 2) for _ in range(size)] for _ in range(size)]
                w = turned_functions(x, wild)
                value = total(terms(w, kind(w)))
                if x.kept == x.size:
                    check(f"{label}: nor for any linear change of the functions", value == 0)
                else:
                    check(f"{label}, dropped modes: nor for any linear change of the functions", value != 0, "control")
            else:
                r = kind(y, extra=lambda q: [F(numbers.randint(-3, 3), 4) for _ in q.pairs])
                turns = []
                for c in frames(y):
                    action = combine((-1, times(transposed(c), times(y.s0, times(skew, c)))))
                    turns.append(combine((F(1, 2), action), (F(-1, 2), transposed(action))))
                predicted = -defect_of_gradient(y, r, turns, [F(0)] * len(r.pairs))
                check(f"{label}, arbitrary multipliers: torque by RSP-EQ-125", total(terms(y, r)) == predicted != 0)
    # Forces: three centers whose derivative integrals add to zero.
    for name, x, kind, _ in cases():
        r, centers = kind(x), []
        for seed in (1, 2):
            y = kind_point(x, seed)
            centers.append(y)
        last = same_determinant(x)
        last.s1, last.h1 = (combine((-1, getattr(centers[0], m)), (-1, getattr(centers[1], m))) for m in ("s1", "h1"))
        last.g1 = {key: -value - centers[1].g1[key] for key, value in centers[0].g1.items()}
        found = [terms(y, r) for y in (*centers, last)]
        check(f"TR-023 {name}: the forces of every term add to zero, reference and correlation apart",
              all(sum((parts[key][q] for parts in found), F(0)) == 0 for key in found[0] for q in (0, 1)) and total(found[0]) != 0)


def kind_point(x, seed):
    """The same determinant with other random derivative integrals"""
    numbers, y = random.Random(seed), same_determinant(x)
    pick = lambda: F(numbers.randint(-3, 3), 4)
    for name in ("s1", "h1"):
        a = zeros(x.size, x.size)
        for p, q in itertools.combinations_with_replacement(range(x.size), 2):
            a[p][q] = a[q][p] = pick()
        setattr(y, name, a)
    y.g1 = {}
    for key in x.g0:
        if key not in y.g1:
            value = pick()
            for at in images(key):
                y.g1[at] = value
    return y


def main(part):
    numbers = random.Random(29)
    if part != "families":
        for name, x, kind, walk in cases():
            tr_018_to_021(name, x, kind, walk, numbers)
        tr_021_limit()
    if part != "weights":
        tr_022(numbers)
        tr_023(numbers)
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["weights"], ["families"]):
        raise SystemExit(__doc__)
    raise SystemExit(main(*(sys.argv[1:] or ["all"])))
