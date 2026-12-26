#!/usr/bin/env python3
"""Exact verification of the M8 derivation, docs/derivations/rdm/rdm.md.

Every number is a complex rational (Python integers and fractions); nothing is
rounded and every difference is required to vanish exactly. Operators act on
states of a finite Fock space as in NOT-EQ-011. Each check is printed with its
kind:

  universal  proves the identity for any number of orbitals: every coincidence
             pattern of its indices (every set partition of the index places) on
             every basis state of six modes. Relabelling modes keeps the
             anticommutation rules, and with the used modes placed first the
             operators act on the others as the identity
             (docs/verification/rdm.md, "Mathematical checks").
  finite     finite evidence: proved for the sizes and vectors run only.

RDM-TR-001  RDM-EQ-101 -> RDM-EQ-102 -> RDM-EQ-004, and RDM-EQ-002, 003, 005.
            Assumptions RDM-AS-001 without the normalization, RDM-AS-002 for 005.
RDM-TR-002  RDM-EQ-103 -> RDM-EQ-006, RDM-EQ-007; RDM-EQ-104 -> RDM-EQ-008,
            RDM-EQ-009. Assumption RDM-AS-003 for RDM-EQ-104.
RDM-TR-003  RDM-EQ-105 to RDM-EQ-109 -> RDM-EQ-010 to RDM-EQ-013, RDM-EQ-025.
            Assumption: the Hamiltonian is Hermitian. The indices of
            RDM-EQ-013 are summed over increasing pairs, which uses the
            antisymmetry of w and of the density matrices.
RDM-TR-004  RDM-EQ-112 to RDM-EQ-116 -> RDM-EQ-017 to RDM-EQ-022. Positivity by an
            exact L D L^+ factorization.
RDM-TR-005  RDM-EQ-110, RDM-EQ-111 -> RDM-EQ-014 to RDM-EQ-016.
RDM-TR-006  RDM-EQ-117 -> RDM-EQ-023, as squared inequalities. Assumption: the
            root is isolated.
RDM-TR-007  RDM-EQ-118 -> RDM-EQ-024.

States are not normalized unless stated: the constant term of an operator
identity is then multiplied by <Psi|Psi>.

Exit status 0 when every check holds, 1 otherwise. Standard library only.
"""

from __future__ import annotations

import itertools
import math
import random
import sys
from fractions import Fraction

FAILURES = []


def check(name, kind, ok):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}")
    if not ok:
        FAILURES.append(name)


class C:
    """A complex rational."""

    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re
        self.im = im

    def __add__(self, other):
        other = as_c(other)
        return C(self.re + other.re, self.im + other.im)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.re, -self.im)

    def __sub__(self, other):
        return self + -as_c(other)

    def __rsub__(self, other):
        return as_c(other) - self

    def __mul__(self, other):
        other = as_c(other)
        return C(self.re * other.re - self.im * other.im, self.re * other.im + self.im * other.re)

    __rmul__ = __mul__

    def __eq__(self, other):
        other = as_c(other)
        return self.re == other.re and self.im == other.im

    def __bool__(self):
        return bool(self.re or self.im)

    def conj(self):
        return C(self.re, -self.im)

    def abs2(self):
        return self.re * self.re + self.im * self.im


def as_c(value):
    return value if isinstance(value, C) else C(value)


# Fock space: a state maps occupation patterns to numbers.


def apply(operators, state):
    """A product written left to right; +(P+1) creates P, -(P+1) annihilates P."""
    for operator in reversed(operators):
        orbital, creates = abs(operator) - 1, operator > 0
        bit = 1 << orbital
        result = {}
        for pattern, value in state.items():
            if bool(pattern & bit) != creates:
                odd = (pattern & (bit - 1)).bit_count() & 1
                result[pattern ^ bit] = -value if odd else value
        state = result
    return state


def cr(p):
    return p + 1


def an(p):
    return -(p + 1)


def dot(bra, ket):
    total = C()
    for pattern, value in ket.items():
        if pattern in bra:
            total += as_c(bra[pattern]).conj() * value
    return total


def combine(terms):
    """The sum of coefficient * state, without zero entries."""
    result = {}
    for factor, state in terms:
        if factor:
            for pattern, value in state.items():
                result[pattern] = result.get(pattern, 0) + factor * value
    return {pattern: value for pattern, value in result.items() if value}


def norm2(state):
    return sum((as_c(value).abs2() for value in state.values()), 0)


def operator_sum(terms, state):
    return combine((factor, apply(ops, state)) for factor, ops in terms if factor)


def delta(p, q):
    return 1 if p == q else 0


def parity(values):
    values = list(values)
    return -1 if sum(a > b for a, b in itertools.combinations(values, 2)) % 2 else 1


def coincidence_patterns(places):
    """All restricted growth strings: one representative per set partition."""

    def extend(prefix):
        if len(prefix) == places:
            yield tuple(prefix)
            return
        for value in range(max(prefix, default=-1) + 2):
            yield from extend(prefix + [value])

    yield from extend([])


def universal(name, places, left, right):
    """left(*indices) and right(*indices) give lists of (factor, product)."""
    count, ok = 0, True
    for indices in coincidence_patterns(places):
        count += 1
        difference = left(*indices) + [(-factor, ops) for factor, ops in right(*indices)]
        for pattern in range(1 << 6):
            if operator_sum(difference, {pattern: 1}):
                ok = False
    check(f"{name} ({count} patterns, 64 states)", "universal", ok)


class Rdm:
    """Density matrices of one state (or a pair) from RDM-EQ-101."""

    def __init__(self, bra, ket=None):
        self.bra, self.ket = bra, bra if ket is None else ket
        self.vectors = ({}, {})
        self.elements = {}

    def vector(self, side, tuple_):
        cache = self.vectors[side]
        if tuple_ not in cache:
            state = self.ket if side else self.bra
            cache[tuple_] = apply([an(q) for q in reversed(tuple_)], state)
        return cache[tuple_]

    def __call__(self, upper, lower):
        if len(set(upper)) < len(upper) or len(set(lower)) < len(lower):
            return C()
        key = (tuple(sorted(upper)), tuple(sorted(lower)))
        if key not in self.elements:
            self.elements[key] = dot(self.vector(0, key[0]), self.vector(1, key[1]))
        sign = parity(upper) * parity(lower)
        return self.elements[key] if sign > 0 else -self.elements[key]


def random_number(rng, bound=3):
    while True:
        value = C(rng.randint(-bound, bound), rng.randint(-bound, bound))
        if value:
            return value


def determinants(n, alpha, beta):
    return [
        sum(1 << p for p in a) | sum(1 << (n + p) for p in b)
        for a in itertools.combinations(range(n), alpha)
        for b in itertools.combinations(range(n), beta)
    ]


def random_state(rng, patterns):
    return {pattern: random_number(rng) for pattern in patterns}


def spin(p, n):
    return 0 if p < n else 1


def ladder(n, raising, state):
    pairs = [(cr(p), an(n + p)) if raising else (cr(n + p), an(p)) for p in range(n)]
    return operator_sum([(1, list(pair)) for pair in pairs], state)


def spin_projected(rng, n, alpha, beta, twice_spin):
    """A random state of definite spin: annihilates the other components of S^2."""
    state = random_state(rng, determinants(n, alpha, beta))
    mz = Fraction(alpha - beta, 2)
    lowest = abs(alpha - beta)
    for other in range(lowest, min(alpha + beta, 2 * n - alpha - beta) + 1, 2):
        if other != twice_spin:
            value = Fraction(other, 2) * (Fraction(other, 2) + 1)
            squared = combine([(1, ladder(n, False, ladder(n, True, state))), (mz * (mz + 1), state)])
            state = combine([(1, squared), (-value, state)])
    assert state
    return state


# RDM-TR-001


def transformation_1(rng):
    modes = 6
    n = 3
    ok_form = ok_phase = ok_selection = ok_symmetry = True
    truncated = rng.sample(determinants(n, 2, 2), 5)
    cases = [determinants(n, a, b) for a, b in itertools.product(range(4), repeat=2)]
    cases.append(truncated)
    electron_counts = list(itertools.product(range(4), repeat=2)) + [(2, 2)]
    for patterns, (alpha, beta) in zip(cases, electron_counts):
        bra, ket = random_state(rng, patterns), random_state(rng, patterns)
        exchanged = Rdm(ket, bra)
        gamma = Rdm(bra, ket)

        def nu(string, removed):
            return sum((string & ((1 << p) - 1)).bit_count() for p in removed)

        for k in range(1, 5):
            vectors = {}
            for t in itertools.combinations(range(modes), k):
                a = [p for p in t if p < n]
                b = [p - n for p in t if p >= n]
                mask_a, mask_b = sum(1 << p for p in a), sum(1 << p for p in b)
                sides = []
                for state in (bra, ket):
                    # The string form; the common factor is kept apart.
                    vector = {}
                    for ka, kb in itertools.product(range(1 << n), repeat=2):
                        if ka & mask_a or kb & mask_b:
                            continue
                        value = state.get((ka | mask_a) | (kb | mask_b) << n)
                        if value:
                            odd = (nu(ka, a) + nu(kb, b)) % 2
                            vector[ka | kb << n] = -value if odd else value
                    sides.append(vector)
                common = (-1) ** (len(b) * (alpha - len(a)))
                expected = {p: common * v for p, v in sides[1].items()}
                ok_phase &= expected == gamma.vector(1, t)
                vectors[t] = (sides, len(a))
            for p, q in itertools.product(vectors, repeat=2):
                value = expectation(bra, p, q, ket)
                if vectors[p][1] == vectors[q][1]:
                    ok_form &= value == dot(vectors[p][0][0], vectors[q][0][1])
                else:
                    ok_selection &= not value
                if vectors[p][1] > alpha or k - vectors[p][1] > beta:
                    ok_selection &= not value
                ok_symmetry &= value == exchanged(q, p).conj()
    check("RDM-EQ-102 against operator action, all electron counts of 3 orbitals", "finite", ok_phase)
    check("RDM-EQ-101 -> RDM-EQ-004, orders 1 to 4, also a truncated set", "finite", ok_form)
    check("RDM-EQ-002 spin selection and electron counts", "finite", ok_selection)
    check("RDM-EQ-003 exchange of bra and ket", "finite", ok_symmetry)
    universal(
        "RDM-EQ-003 antisymmetry of annihilators",
        2,
        lambda p, q: [(1, [an(p), an(q)])],
        lambda p, q: [(-1, [an(q), an(p)])],
    )
    labels = (1, 2, 3)

    def label(pattern):
        code = 0
        for p in range(modes):
            if pattern >> p & 1:
                code ^= labels[p % n]
        return code

    ok, forbidden = True, 0
    for first, second in itertools.product(range(4), repeat=2):
        states = [
            random_state(rng, [d for d in determinants(n, 2, 1) if label(d) == wanted])
            for wanted in (first, second)
        ]
        gamma = Rdm(*states)
        for k in (1, 2, 3):
            for p, q in itertools.product(itertools.combinations(range(modes), k), repeat=2):
                codes = [label(sum(1 << i for i in t)) for t in (p, q)]
                if first ^ codes[0] != second ^ codes[1]:
                    forbidden += 1
                    ok &= not gamma(p, q)
    check(f"RDM-EQ-005 label selection ({forbidden} elements)", "finite", ok and forbidden > 0)


def expectation(bra, upper, lower, ket):
    """The full operator product of NOT-EQ-011 on the ket."""
    return dot(bra, apply([cr(p) for p in upper] + [an(q) for q in reversed(lower)], ket))


# RDM-TR-002


def transformation_2(rng):
    n, modes = 3, 6
    contraction = traces = True
    zero_factor = False
    for alpha, beta in itertools.product(range(4), repeat=2):
        patterns = determinants(n, alpha, beta)
        bra, ket = random_state(rng, patterns), random_state(rng, patterns)
        gamma, own = Rdm(bra, ket), Rdm(bra)
        counts = (alpha, beta)
        for k in range(1, 5):
            for k_alpha in range(k + 1):
                total = C()
                for t in itertools.combinations(range(modes), k):
                    if sum(p < n for p in t) == k_alpha:
                        total += own(t, t)
                exact = math.comb(alpha, k_alpha) * math.comb(beta, k - k_alpha)
                traces &= total == exact * norm2(bra)
            for p, q in itertools.product(itertools.combinations(range(modes), k - 1), repeat=2):
                occupied = sum(i < n for i in p)
                if occupied != sum(i < n for i in q):
                    continue
                partial = [C(), C()]
                for r in range(modes):
                    partial[spin(r, n)] += gamma(p + (r,), q + (r,))
                lower = gamma(p, q)
                factors = (counts[0] - occupied, counts[1] - (k - 1 - occupied))
                zero_factor |= sum(counts) == 1 and k == 2 and sum(factors) == 0
                for s in (0, 1):
                    contraction &= partial[s] == factors[s] * lower
                contraction &= partial[0] + partial[1] == (alpha + beta - k + 1) * lower
    check("RDM-EQ-103 -> RDM-EQ-006 traces per spin block", "finite", traces)
    check("RDM-EQ-103 -> RDM-EQ-007 for each spin and summed, zero factors", "finite",
          contraction and zero_factor)

    def summed(gamma, upper, lower):
        total = C()
        for spins in itertools.product((0, n), repeat=len(upper)):
            total += gamma(
                tuple(p + s for p, s in zip(upper, spins)),
                tuple(q + s for q, s in zip(lower, spins)),
            )
        return total

    top = spin_projected(rng, n, 2, 0, 2)
    singlet = spin_projected(rng, n, 1, 1, 0)
    middle = ladder(n, False, top)
    bottom = ladder(n, False, middle)
    states = [(Rdm(s), norm2(s)) for s in (top, middle, bottom)]
    mixed = Rdm(singlet, middle)
    ok = vanishes = differs = True
    for k in (1, 2):
        for upper in itertools.product(range(n), repeat=k):
            for lower in itertools.product(range(n), repeat=k):
                values = [summed(g, upper, lower) * Fraction(1, size) for g, size in states]
                ok &= values[0] == values[1] == values[2]
                vanishes &= not summed(mixed, upper, lower)
    differs = states[0][0]((0,), (0,)) * Fraction(1, states[0][1]) != states[2][0]((0,), (0,)) * Fraction(
        1, states[2][1]
    )
    check("RDM-EQ-104 -> RDM-EQ-008 equal spin sums of a triplet, unequal blocks", "finite",
          ok and differs)
    check("RDM-EQ-104 spin-summed transition between spins vanishes", "finite", vanishes)
    ok = True
    for state in (singlet, middle, spin_projected(rng, n, 2, 2, 0)):
        gamma = Rdm(state)
        for k in (1, 2, 3):
            for p, q in itertools.product(itertools.combinations(range(modes), k), repeat=2):
                flipped = [tuple((i + n) % modes for i in t) for t in (p, q)]
                ok &= gamma(*flipped) == gamma(p, q)
    check("RDM-EQ-009 spin exchange, orders 1 to 3", "finite", ok)


# RDM-TR-003


def random_hamiltonian(rng, n):
    f, g = {}, {}
    for p, q in itertools.product(range(n), repeat=2):
        if (p, q) not in f:
            value = random_number(rng, 2)
            f[p, q] = C(value.re) if p == q else value
            f[q, p] = f[p, q].conj()
    for p, q, r, s in itertools.product(range(n), repeat=4):
        if (p, q, r, s) not in g:
            value = random_number(rng, 2)
            if (p, q, r, s) in ((q, p, s, r), (s, r, q, p)):
                value = C(value.re)
            g[p, q, r, s] = g[r, s, p, q] = value
            g[q, p, s, r] = g[s, r, q, p] = value.conj()
    return f, g


def hamiltonian_action(n, f, g, state):
    """CI-EQ-003 without the core energy."""

    def excite(p, q, vector):
        return operator_sum([(1, [cr(p + s), an(q + s)]) for s in (0, n)], vector)

    singles = {(p, q): excite(p, q, state) for p in range(n) for q in range(n)}
    terms = [(value, singles[key]) for key, value in f.items()]
    for (p, q, r, s), value in g.items():
        terms.append((value * Fraction(1, 2), excite(p, q, singles[r, s])))
        if q == r:
            terms.append((value * Fraction(-1, 2), singles[p, s]))
    return combine(terms)


def squared_from_densities(n, f, g, gamma):
    """RDM-EQ-013 over increasing pairs."""
    modes = range(2 * n)
    pairs = list(itertools.combinations(modes, 2))
    one, two = {}, {}
    for p, q in itertools.product(modes, repeat=2):
        if spin(p, n) == spin(q, n) and f[p % n, q % n]:
            one[p, q] = f[p % n, q % n]
    for p, q, r, s in itertools.product(modes, repeat=4):
        value = C()
        if spin(p, n) == spin(r, n) and spin(q, n) == spin(s, n):
            value += g[p % n, r % n, q % n, s % n]
        if spin(p, n) == spin(s, n) and spin(q, n) == spin(r, n):
            value -= g[p % n, s % n, q % n, r % n]
        if value:
            two[p, q, r, s] = value
    ordered = [(key, value) for key, value in two.items() if key[0] < key[1] and key[2] < key[3]]
    total, cross = C(), C()
    for (p, q), x in one.items():
        for (t, v), y in one.items():
            total += x * y * gamma((p, t), (q, v))
            if q == t:
                total += x * y * gamma((p,), (v,))
        for (t, u, v, w), y in ordered:
            cross += x * y * gamma((p, t, u), (q, v, w))
    # 1/2 sum over all T, U, V, W, of which V < W is taken twice.
    for (t, u, v, w), y in two.items():
        if v < w:
            for p in modes:
                if (p, t) in one:
                    cross += one[p, t] * y * gamma((p, u), (v, w))
    total += C(2 * cross.re)
    for (p, q, r, s), x in ordered:
        for (t, u, v, w), y in ordered:
            total += x * y * gamma((p, q, t, u), (r, s, v, w))
    # -1/4 sum over all: P < Q and V < W are each taken twice.
    for (p, q, r, s), x in two.items():
        if p < q:
            for u in modes:
                for v, w in pairs:
                    y = two.get((r, u, v, w))
                    if y:
                        total -= x * y * gamma((p, q, u), (v, w, s))
    # 1/8 sum over all: three pairs, each taken twice.
    for (p, q, r, s), x in ordered:
        for v, w in pairs:
            y = two.get((r, s, v, w))
            if y:
                total += x * y * gamma((p, q), (v, w))
    return total


def transformation_3(rng):
    universal(
        "RDM-EQ-105, RDM-EQ-106, RDM-EQ-107 for every spin assignment",
        4,
        lambda p, q, r, s: [(1, [cr(p), an(q), cr(r), an(s)])],
        lambda p, q, r, s: [(delta(q, r), [cr(p), an(s)]), (1, [cr(p), cr(r), an(s), an(q)])],
    )
    universal(
        "RDM-EQ-108",
        4,
        lambda r, s, t, u: [(1, [an(s), an(r), cr(t), cr(u)])],
        lambda r, s, t, u: [
            (1, [cr(t), cr(u), an(s), an(r)]),
            (-delta(r, t), [cr(u), an(s)]),
            (delta(r, u), [cr(t), an(s)]),
            (delta(s, t), [cr(u), an(r)]),
            (-delta(s, u), [cr(t), an(r)]),
            (delta(r, t) * delta(s, u) - delta(r, u) * delta(s, t), []),
        ],
    )
    energy = spins = one_body = squares = leakage = True
    seen = {"zero": 0, "nonzero": 0}
    # (orbitals, alpha, beta, determinants kept): full, leaking, and complete
    # by itself although only one electron pair is present.
    for n, alpha, beta, kept in (
        (2, 1, 1, None), (2, 2, 1, None), (3, 2, 2, None), (3, 2, 2, 5), (3, 1, 1, None), (3, 2, 1, 4),
    ):
        everything = determinants(n, alpha, beta)
        space = everything if kept is None else rng.sample(everything, kept)
        state = random_state(rng, space)
        size = norm2(state)
        gamma = Rdm(state)
        f, g = random_hamiltonian(rng, n)
        core = rng.randint(-5, 5)
        image = hamiltonian_action(n, f, g, state)

        def bar(upper, lower):
            total = C()
            for shifts in itertools.product((0, n), repeat=len(upper)):
                total += gamma(tuple(p + s for p, s in zip(upper, shifts)),
                               tuple(q + s for q, s in zip(lower, shifts)))
            return total

        value = C(core * size)
        for (p, q), x in f.items():
            value += x * bar((p,), (q,))
        for (p, q, r, s), x in g.items():
            value += x * bar((p, r), (q, s)) * Fraction(1, 2)
        energy &= value == core * size + dot(state, image)

        mz, electrons = Fraction(alpha - beta, 2), alpha + beta
        raised, lowered = ladder(n, True, state), ladder(n, False, state)
        spin2 = mz * mz * size + Fraction(norm2(raised) + norm2(lowered), 2)
        mixed = summed = C()
        for p, q in itertools.product(range(n), repeat=2):
            mixed += gamma((p, n + q), (q, n + p))
            summed += bar((p, q), (q, p))
        spins &= C(spin2) == (mz * mz + Fraction(electrons, 2)) * size - mixed
        spins &= C(spin2) == (electrons - Fraction(electrons**2, 4)) * size - summed * Fraction(1, 2)

        a = {key: random_number(rng, 2) for key in itertools.product(range(n), repeat=2)}
        rotated = operator_sum(
            [(x, [cr(p + s), an(q + s)]) for (p, q), x in a.items() for s in (0, n)], state
        )
        total = C()
        for (p, q), x in a.items():
            for (r, s), y in a.items():
                total += x.conj() * y * bar((q, r), (p, s))
                if p == r:
                    total += x.conj() * y * bar((q,), (s,))
        one_body &= total == norm2(rotated)

        squared = norm2(image)
        squares &= squared_from_densities(n, f, g, gamma) == squared
        # RDM-EQ-025 multiplied by <Psi|Psi>; `mean` is E - E_core.
        mean = dot(state, image).re * Fraction(1, size)
        inside = {d: v for d, v in image.items() if d in space}
        outside = {d: v for d, v in image.items() if d not in space}
        leak = norm2(outside)
        seen["nonzero" if leak else "zero"] += 1
        leakage &= squared == mean * mean * size + norm2(combine([(1, inside), (-mean, state)])) + leak
        leakage &= kept is not None or leak == 0
    check("RDM-EQ-105 -> RDM-EQ-010 energy", "finite", energy)
    check("RDM-EQ-106 -> RDM-EQ-011 both forms", "finite", spins)
    check("RDM-EQ-107 -> RDM-EQ-012", "finite", one_body)
    check("RDM-EQ-108 -> RDM-EQ-109 -> RDM-EQ-013", "finite", squares)
    check(f"RDM-EQ-025 with {seen['zero']} leak-free and {seen['nonzero']} leaking spaces", "finite",
          leakage and seen["zero"] >= 1 and seen["nonzero"] >= 1)


# RDM-TR-004


def triple(p, q, r):
    return [an(r), an(q), an(p)]


def triple_w(p, q, r):
    return [cr(p), an(r), an(q)]


def dagger(product):
    return [-operator for operator in reversed(product)]


def permutations3(values):
    for order in itertools.permutations(range(3)):
        yield parity(order), [values[i] for i in order]


def t1_terms(p, q, r, s, t, u):
    """The operator of RDM-EQ-019 with all 36 terms."""
    terms = []
    for sign_row, (a, b, c) in permutations3((p, q, r)):
        for sign_column, (d, e, f) in permutations3((s, t, u)):
            if a == d:
                sign = sign_row * sign_column
                terms.append((Fraction(sign, 6) * delta(b, e) * delta(c, f), []))
                terms.append((Fraction(-sign, 2) * delta(b, e), [cr(c), an(f)]))
                terms.append((Fraction(sign, 4), [cr(b), cr(c), an(f), an(e)]))
    return terms


def t2_terms(p, q, r, s, t, u, three=0):
    """RDM-EQ-020; three = +1 or -1 gives the lines of RDM-EQ-115 instead."""
    string = [cr(q), cr(r), cr(s), an(p), an(u), an(t)]
    if three == -1:
        return [(delta(p, s), [cr(q), cr(r), an(u), an(t)]), (-1, string)]
    terms = [(1, string)] if three == 1 else []
    for (sign_row, b, c), (sign_column, e, f) in itertools.product(
        ((1, q, r), (-1, r, q)), ((1, t, u), (-1, u, t))
    ):
        sign = sign_row * sign_column
        terms.append((Fraction(sign, 2) * delta(b, e) * delta(c, f), [cr(s), an(p)]))
        terms.append((-sign * delta(b, e), [cr(s), cr(c), an(f), an(p)]))
        if three == 0:
            terms.append((Fraction(sign, 4) * delta(p, s), [cr(b), cr(c), an(f), an(e)]))
    return terms


def inertia(matrix):
    """Signs (positive, zero, negative) of an exact L D L^+ with diagonal pivots.

    A Hermitian matrix with a zero diagonal and a nonzero element is indefinite;
    this is reported as a negative direction.
    """
    a = [row[:] for row in matrix]
    active = list(range(len(a)))
    positive = negative = 0
    while active:
        pivot = next((i for i in active if a[i][i]), None)
        if pivot is None:
            if any(a[i][j] for i in active for j in active):
                return positive, 0, negative + 1
            break
        active.remove(pivot)
        d = a[pivot][pivot]
        assert d.im == 0
        positive, negative = positive + (d.re > 0), negative + (d.re < 0)
        for i in active:
            if a[i][pivot]:
                factor = a[i][pivot] * Fraction(1, d.re)
                for j in active:
                    if a[pivot][j]:
                        a[i][j] = a[i][j] - factor * a[pivot][j]
    return positive, len(active), negative


def transformation_4(rng):
    universal(
        "RDM-EQ-112, first line",
        4,
        lambda p, q, r, s: [(1, [an(q), an(p), cr(r), cr(s)])],
        lambda p, q, r, s: [
            (1, [cr(r), cr(s), an(q), an(p)]),
            (delta(p, r) * delta(q, s) - delta(p, s) * delta(q, r), []),
            (-delta(p, r), [cr(s), an(q)]),
            (delta(p, s), [cr(r), an(q)]),
            (-delta(q, s), [cr(r), an(p)]),
            (delta(q, r), [cr(s), an(p)]),
        ],
    )
    universal(
        "RDM-EQ-112, second line",
        4,
        lambda p, q, r, s: [(1, [cr(q), an(p), cr(r), an(s)])],
        lambda p, q, r, s: [(delta(p, r), [cr(q), an(s)]), (-1, [cr(q), cr(r), an(p), an(s)])],
    )
    universal(
        "RDM-EQ-113, RDM-EQ-114 -> RDM-EQ-019 as operators",
        6,
        lambda *i: [
            (1, dagger(triple(*i[:3])) + triple(*i[3:])),
            (1, triple(*i[3:]) + dagger(triple(*i[:3]))),
        ],
        t1_terms,
    )
    universal(
        "RDM-EQ-115, first line",
        6,
        lambda *i: [(1, dagger(triple_w(*i[:3])) + triple_w(*i[3:]))],
        lambda *i: t2_terms(*i, three=-1),
    )
    universal(
        "RDM-EQ-115, second line",
        6,
        lambda *i: [(1, triple_w(*i[3:]) + dagger(triple_w(*i[:3])))],
        lambda *i: t2_terms(*i, three=1),
    )
    universal(
        "RDM-EQ-115 -> RDM-EQ-020 as operators",
        6,
        lambda *i: [
            (1, dagger(triple_w(*i[:3])) + triple_w(*i[3:])),
            (1, triple_w(*i[3:]) + dagger(triple_w(*i[:3]))),
        ],
        t2_terms,
    )
    universal(
        "RDM-EQ-116 border",
        4,
        lambda p, q, r, s: [(1, dagger(triple_w(p, q, r)) + [an(s)])],
        lambda p, q, r, s: [(1, [cr(q), cr(r), an(p), an(s)])],
    )

    # Three orbitals: with two, delta_PS and delta_QR of RDM-EQ-017 meet only
    # elements of gamma between different spins, which are zero.
    n = 3
    modes = range(2 * n)
    pairs = list(itertools.combinations(modes, 2))
    forms = positive = nonzero_border = True
    counterexample = False
    for alpha, beta in ((1, 1), (2, 1), (1, 0), (2, 2)):
        state = random_state(rng, determinants(n, alpha, beta))
        size = norm2(state)
        gamma = Rdm(state)

        def value(terms):
            """The mean value of normal-ordered terms from the density matrices."""
            total = C()
            for factor, ops in terms:
                if factor:
                    half = len(ops) // 2
                    upper = tuple(o - 1 for o in ops[:half])
                    lower = tuple(-o - 1 for o in reversed(ops[half:]))
                    total += factor * (gamma(upper, lower) if ops else C(size))
            return total

        def q_element(row, column):
            (p, q), (r, s) = row, column
            return (
                (delta(p, r) * delta(q, s) - delta(p, s) * delta(q, r)) * C(size)
                - delta(p, r) * gamma((s,), (q,)) - delta(q, s) * gamma((r,), (p,))
                + delta(p, s) * gamma((r,), (q,)) + delta(q, r) * gamma((s,), (p,))
                + gamma((r, s), (p, q))
            )

        def g_element(row, column):
            (p, q), (r, s) = row, column
            return delta(p, r) * gamma((q,), (s,)) - gamma((q, r), (s, p))

        def prime_element(row, column):
            if len(row) == 3 and len(column) == 3:
                return value(t2_terms(*row, *column))
            if len(row) == 3:
                return gamma(row[1:], (column[0], row[0]))
            if len(column) == 3:
                return gamma(column[1:], (row[0], column[0])).conj()
            return gamma(row, column)

        triples = list(itertools.combinations(modes, 3))
        w_rows = [(p, q, r) for p in modes for q, r in pairs]
        # name: rows, closed form, operator of a row, whether the second
        # product occurs for the row
        families = {
            "P": (pairs, lambda a, b: gamma(a, b), lambda r: [an(r[1]), an(r[0])], lambda r: False),
            "Q": (pairs, q_element, lambda r: [cr(r[0]), cr(r[1])], lambda r: False),
            "G": (list(itertools.product(modes, repeat=2)), g_element,
                  lambda r: [cr(r[0]), an(r[1])], lambda r: False),
            "T1": (triples, lambda a, b: value(t1_terms(*a, *b)), lambda r: triple(*r),
                   lambda r: True),
            "T2'": (w_rows + [(s,) for s in modes], prime_element,
                    lambda r: triple_w(*r) if len(r) == 3 else [an(r[0])], lambda r: len(r) == 3),
        }
        for name, (rows, element, product, both) in families.items():
            matrix = [[element(a, b) for b in rows] for a in rows]
            # The full quadratic form for complex vectors x, against the squared
            # norms of RDM-EQ-114 and RDM-EQ-116.
            for _ in range(3):
                x = [random_number(rng) for _ in rows]
                quadratic = C()
                for i, j in itertools.product(range(len(rows)), repeat=2):
                    quadratic += x[i].conj() * matrix[i][j] * x[j]
                first = operator_sum(((c, product(r)) for c, r in zip(x, rows)), state)
                second = operator_sum(
                    ((c.conj(), dagger(product(r))) for c, r in zip(x, rows) if both(r)), state
                )
                forms &= quadratic == norm2(first) + norm2(second)
            positive &= inertia(matrix)[2] == 0
            if name == "T2'":
                count = len(w_rows)
                border = [matrix[i][j] for i in range(count) for j in range(count, len(rows))]
                if (alpha, beta) != (1, 0):
                    nonzero_border &= any(border)
                positive &= inertia([row[:count] for row in matrix[:count]])[2] == 0
                # The border is tied to the rest: doubling it breaks positivity.
                doubled = [
                    [2 * v if (i < count) != (j < count) else v for j, v in enumerate(row)]
                    for i, row in enumerate(matrix)
                ]
                counterexample |= inertia(doubled)[2] > 0
        one = [[gamma((p,), (q,)) for q in modes] for p in modes]
        hole = [[size * delta(p, q) - one[p][q] for q in modes] for p in modes]
        positive &= inertia(one)[2] == 0 and inertia(hole)[2] == 0
    check("RDM-EQ-114, RDM-EQ-116 -> RDM-EQ-017 to RDM-EQ-021 full quadratic forms", "finite", forms)
    check("RDM-EQ-021 border is nonzero, and doubled it is not positive", "finite",
          nonzero_border and counterexample)
    check("RDM-EQ-022 exact inertia of gamma, 1 - gamma, P, Q, G, T1, T2, T2'", "finite", positive)


# RDM-TR-005


def determinant(matrix):
    size = len(matrix)
    total = C()
    for order in itertools.permutations(range(size)):
        term = C(parity(order))
        for i, j in enumerate(order):
            term = term * matrix[i][j]
        total += term
    return total


def transformation_5(rng):
    modes = 6
    ok = True
    for pattern in (0b011011, 0b001011, 0b000111, 0b110101):
        gamma = Rdm({pattern: C(1)})

        def one(p, q):
            return C(delta(p, q) * (pattern >> p & 1))

        for k in range(1, 5):
            tuples = list(itertools.combinations(range(modes), k))
            for p, q in itertools.product(tuples, repeat=2):
                shuffled = tuple(rng.sample(p, k))
                ok &= gamma(shuffled, q) == determinant([[one(a, b) for b in q] for a in shuffled])
    check("RDM-EQ-110 -> RDM-EQ-014, orders 1 to 4", "finite", ok)

    # Orbital 0 inactive, orbitals 1 and 2 active, one active electron per spin.
    n, inactive = 3, (0, 3)
    active = random_state(rng, [1 << a | 1 << (3 + b) for a in (1, 2) for b in (1, 2)])
    size = norm2(active)
    total = Rdm(apply([cr(0), cr(3)], active))
    part = Rdm(active)

    def gi(p, q):
        return delta(p, q) * (p in inactive)

    ok = True
    for p, q in itertools.product(range(2 * n), repeat=2):
        ok &= total((p,), (q,)) == gi(p, q) * C(size) + part((p,), (q,))
    for p, q, r, s in itertools.product(range(2 * n), repeat=4):
        ok &= total((p, q), (r, s)) == (
            (gi(p, r) * gi(q, s) - gi(p, s) * gi(q, r)) * C(size) + part((p, q), (r, s))
            + gi(p, r) * part((q,), (s,)) + gi(q, s) * part((p,), (r,))
            - gi(p, s) * part((q,), (r,)) - gi(q, r) * part((p,), (s,))
        )
    check("RDM-EQ-111 -> RDM-EQ-015, all elements", "finite", ok)

    # One electron: the occupied eigenvector is c^*, the natural orbital is c.
    c = [C(1), C(0, 1), C(2, -1)]
    state = {1 << p: value for p, value in enumerate(c)}
    size = norm2(state)
    gamma = Rdm(state)
    ok = differs = True
    for p in range(3):
        ok &= sum((gamma((p,), (q,)) * c[q].conj() for q in range(3)), C()) == size * c[p].conj()
    plain = [sum((gamma((p,), (q,)) * c[q] for q in range(3)), C()) for p in range(3)]
    differs = plain != [size * value for value in c]
    # The projector on the natural orbital, sum_p v_p^* phi_p, is c c^+.
    v = [value.conj() for value in c]
    for p, q in itertools.product(range(3), repeat=2):
        ok &= v[p].conj() * v[q] == c[p] * c[q].conj()
        ok &= gamma((q,), (p,)) == c[p] * c[q].conj()
    check("RDM-EQ-016 conjugated coefficients of one complex electron", "finite", ok and differs)
    # b_i^+ b_i for a rational unitary: occupations are diagonal elements.
    unitary = [[C(Fraction(3, 5)), C(0, Fraction(4, 5))], [C(0, Fraction(4, 5)), C(Fraction(3, 5))]]
    occupations = (Fraction(3, 2), Fraction(1, 2))
    matrix = [
        [sum((unitary[p][i] * occupations[i] * unitary[q][i].conj() for i in (0, 1)), C()) for q in (0, 1)]
        for p in (0, 1)
    ]
    ok = all(
        sum((matrix[p][q] * unitary[q][i] for q in (0, 1)), C()) == occupations[i] * unitary[p][i]
        for p in (0, 1) for i in (0, 1)
    )
    check("RDM-EQ-016 eigenvalue equation and trace on a rational example", "finite",
          ok and matrix[0][0] + matrix[1][1] == 2)


# RDM-TR-006


def transformation_6(rng):
    n, modes = 2, range(4)
    patterns = determinants(n, 1, 1)
    size = len(patterns)
    energies = [Fraction(-3), Fraction(-1), Fraction(1, 2), Fraction(2)]
    # A rational unitary: a product of reflections 1 - 2 x x^+ / <x|x>.
    unitary = [[C(delta(i, j)) for j in range(size)] for i in range(size)]
    for _ in range(3):
        x = [random_number(rng) for _ in range(size)]
        weight = Fraction(2, sum(value.abs2() for value in x))
        for j in range(size):
            amount = sum((x[i].conj() * unitary[i][j] for i in range(size)), C()) * weight
            for i in range(size):
                unitary[i][j] = unitary[i][j] - x[i] * amount
    orthonormal = all(
        sum((unitary[k][i].conj() * unitary[k][j] for k in range(size)), C()) == delta(i, j)
        for i in range(size) for j in range(size)
    )
    ok = trials = 0
    for root in range(size):
        exact = {p: unitary[i][root] for i, p in enumerate(patterns)}
        for number in range(6):
            # Unit vectors (1 - t^2, 2 t) / (1 + t^2) mix in another eigenvector.
            other = rng.choice([i for i in range(size) if i != root])
            t = Fraction(rng.choice((-1, 1)) * rng.randint(1, 5), 10 * 4 ** (number % 3))
            cosine, sine = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
            mixed = {
                p: cosine * unitary[i][root] + sine * unitary[i][other]
                for i, p in enumerate(patterns)
            }
            ritz = cosine**2 * energies[root] + sine**2 * energies[other]
            residual2 = (cosine * (energies[root] - ritz)) ** 2 + (sine * (energies[other] - ritz)) ** 2
            gap = min(abs(energies[i] - ritz) for i in range(size) if i != root)
            if gap == 0:
                continue
            trials += 1
            distance2 = norm2(combine([(1, mixed), (-1, exact)]))
            holds = sine**2 <= residual2 / gap**2 and distance2 <= 2 * sine**2
            old, new = Rdm(exact), Rdm(mixed)
            for k in (1, 2):
                tuples = list(itertools.combinations(modes, k))
                for p, q in itertools.product(tuples, repeat=2):
                    change2 = (new(p, q) - old(p, q)).abs2()
                    holds &= change2 <= 4 * distance2 and change2 <= 8 * residual2 / gap**2
            ok += holds
    check(f"RDM-EQ-117 -> RDM-EQ-023, {trials} vectors with known spectrum", "finite",
          orthonormal and trials > 0 and ok == trials)


# RDM-TR-007


def transformation_7():
    ok = True
    for n in range(6):
        for size in range(5):
            tuples = sorted(itertools.combinations(range(n), size), key=lambda t: t[::-1])
            for position, t in enumerate(tuples):
                closed = sum(math.comb(value, l) for l, value in enumerate(t, 1))
                recursive = math.comb(t[-1], size) + sum(
                    math.comb(value, l) for l, value in enumerate(t[:-1], 1)
                ) if t else 0
                ok &= closed == position == recursive
            ok &= len(tuples) == math.comb(n, size)
    check("RDM-EQ-118 -> positions of all tuples, n <= 5, m <= 4", "finite", ok)
    ok = True
    for n, k in itertools.product(range(5), range(1, 5)):
        address = 0
        dimensions = [math.comb(n, m) * math.comb(n, k - m) for m in range(k + 1)]
        for m, dimension in enumerate(dimensions):
            before = sum(t * (t + 1) // 2 for t in dimensions[:m])
            for j in range(dimension):
                for i in range(j + 1):
                    ok &= before + i + j * (j + 1) // 2 == address
                    address += 1
    check("RDM-EQ-024 addresses are consecutive, n <= 4, k <= 4", "finite", ok)


def main():
    if len(sys.argv) != 1:
        print("usage: verify_rdm.py", file=sys.stderr)
        return 1
    rng = random.Random(20261223)
    for number, action in enumerate(
        (transformation_1, transformation_2, transformation_3, transformation_4, transformation_5,
         transformation_6), 1
    ):
        print(f"RDM-TR-00{number}")
        action(rng)
    print("RDM-TR-007")
    transformation_7()
    print(f"{len(FAILURES)} failure(s)")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
