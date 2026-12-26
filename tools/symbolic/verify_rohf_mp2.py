#!/usr/bin/env python3
"""Verification of the ROHF part of docs/derivations/mp2/mp2.md, MP2-TR-005 to 012.

Fractions of integers throughout: nothing is rounded and every difference must
vanish. Kinds of evidence:

  finite   exact, for the models run only. Not a proof for every size; the
           derivation is the general argument.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

Models. One spatial h and one set of (pq|rs) for both spins, over the closed (c),
open (o) and virtual (v) orbitals of a determinant that fulfils CC-EQ-026 exactly.
With one open orbital o the exchange matrix of the open shell is (po|oq), so that
both spin Fock matrices can be prescribed: their diagonal blocks are chosen as
Q e Q^T with rational orthogonal Q (Cayley) and rational levels e. The
semicanonical orbitals of both spins are therefore known without a square root.
With more open orbitals one integral of each sum over them is adjusted instead.
A second kind of model is invariant under the group C4, with one occupied and one
empty copy of its conjugate pair of species.

The reference values come from operators acting on determinants written as bits,
one operator at a time. That part knows no formula for an amplitude or an energy.

Transformations (source -> target; assumptions MP2-AS-003, MP2-AS-004, real):
MP2-TR-005  MP2-EQ-113, 114, 115 -> MP2-EQ-009, 010. Any orbitals that do not
            couple frozen and active ones.
MP2-TR-006  MP2-EQ-116 -> MP2-EQ-011, value, excess and sign.
MP2-TR-007  MP2-EQ-117 -> MP2-EQ-012, 013 for each spin component, with and
            without a frozen core. Controls: division in other orbitals, core
            frozen before the semicanonical step. With a conjugate pair of species,
            SYM-EQ-110: singles between different rows. Control: a mask by rows.
MP2-TR-008  MP2-EQ-118, a second zeroth-order operator.
MP2-TR-009  MP2-EQ-119, correlation energy of the first CCSD step.
MP2-TR-010  MP2-EQ-120 and the closed shell, MP2-EQ-006, stationary or not; orders
            of singles and doubles in a rotation of the orbitals.
MP2-TR-011  MP2-EQ-121, projection of the spin. S^2 itself is checked on a singlet
            and a triplet pair and by the norm of S+.
MP2-TR-012  MP2-EQ-112 with singles, two systems, union of both cores.

Usage: verify_rohf_mp2.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F

FAILURES = []
ALPHA, BETA = 0, 1


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


# ---- matrices as lists of rows -------------------------------------------------------
def zeros(n, m):
    return [[F(0)] * m for _ in range(n)]


def unit(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def times(a, b):
    return [[sum((x * y for x, y in zip(row, column)), F(0)) for column in zip(*b)] for row in a]


def transposed(a):
    return [list(row) for row in zip(*a)]


def congruent(c, a):
    """C^T A C"""
    return times(transposed(c), times(a, c))


def solve(a, b):
    """The solution of a x = b by elimination; a regular matrix is required."""
    n = len(b)
    rows = [list(a[i]) + [b[i]] for i in range(n)]
    for k in range(n):
        pivot = next(i for i in range(k, n) if rows[i][k])
        rows[k], rows[pivot] = rows[pivot], rows[k]
        scale = rows[k][k]
        rows[k] = [x / scale for x in rows[k]]
        for i in range(n):
            factor = rows[i][k]
            if i != k and factor:
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[k])]
    return [row[n] for row in rows]


def orthogonal(n, numbers):
    """Cayley transform (1 + A)^-1 (1 - A) of a skew matrix A with entries from `numbers`."""
    a = zeros(n, n)
    for i, j in itertools.combinations(range(n), 2):
        a[i][j] = F(numbers.choice((-2, -1, 1, 2)), numbers.choice((2, 3)))
        a[j][i] = -a[i][j]
    return cayley(a)


def cayley(a):
    n = len(a)
    plus = [[F(i == j) + a[i][j] for j in range(n)] for i in range(n)]
    columns = [solve(plus, [F(i == j) - a[i][j] for i in range(n)]) for j in range(n)]
    return transposed(columns)


def direct_sum(*parts):
    n = sum(len(p) for p in parts)
    out, at = zeros(n, n), 0
    for p in parts:
        for i, row in enumerate(p):
            out[at + i][at:at + len(p)] = row
        at += len(p)
    return out


# ---- models ----------------------------------------------------------------------------
class Model:
    """h, g = (pq|rs) in the common orbitals; occupied numbers of alpha and beta; per spin
    the semicanonical orbitals `frame` (columns) and their levels."""

    def __init__(self, h, g, occupied, frame, levels):
        self.h, self.g, self.n = h, g, occupied
        self.frame, self.levels, self.k = frame, levels, len(h)


def random_repulsion(k, numbers):
    g = {}
    for p, q, r, s in itertools.product(range(k), repeat=4):
        if (p, q, r, s) not in g:
            value = F(numbers.randint(-6, 6), 8)
            for a, b, c, d in ((p, q, r, s), (r, s, p, q)):
                for key in ((a, b, c, d), (b, a, c, d), (a, b, d, c), (b, a, d, c)):
                    g[key] = value
    return g


def mean_field(g, n, k, spin):
    """Coulomb of both spins minus exchange of one; the first n[spin] orbitals are occupied."""
    return [[sum((g[p, q, i, i] for s in (ALPHA, BETA) for i in range(n[s])), F(0))
             - sum((g[p, i, i, q] for i in range(n[spin])), F(0)) for q in range(k)] for p in range(k)]


def prescribed(turns, levels, coupling):
    """Q e Q^T in the occupied and in the virtual block; `coupling` between them."""
    q = direct_sum(*turns)
    f = times(q, times([[e if i == j else F(0) for j in range(len(q))] for i, e in enumerate(levels)],
                       transposed(q)))
    o = len(turns[0])
    for i, row in enumerate(coupling):
        for a, x in enumerate(row):
            f[i][o + a] = f[o + a][i] = x
    return q, f


def open_shell(nc, nv, seed, no=1):
    """A stationary ROHF determinant with `no` open orbitals."""
    numbers = random.Random(seed)
    k, na, nb = nc + no + nv, nc + no, nc
    x = [[F(numbers.choice((-3, -2, 2, 3)), 8) for _ in range(nv)] for _ in range(nc)]
    level = lambda low, count: [F(low) + F(2 * i) + F(numbers.randint(0, 3), 4) for i in range(count)]
    e_alpha, e_beta = level(-9, na) + level(3, nv), level(-8, nb) + level(2, k - nb)
    # CC-EQ-026: alpha has no open-virtual block, beta no closed-open one, the others cancel.
    alpha_coupling = [[-y for y in row] for row in x] + [[F(0)] * nv for _ in range(no)]
    beta_coupling = [[F(0)] * no + row for row in x]
    q_alpha, f_alpha = prescribed((orthogonal(na, numbers), orthogonal(nv, numbers)), e_alpha, alpha_coupling)
    q_beta, f_beta = prescribed((orthogonal(nb, numbers), orthogonal(k - nb, numbers)), e_beta, beta_coupling)
    g = random_repulsion(k, numbers)
    return with_focks(g, (na, nb), f_alpha, f_beta, (q_alpha, q_beta), (e_alpha, e_beta))


def with_focks(g, n, f_alpha, f_beta, frame, levels):
    """The model whose spin Fock matrices are the given ones: sum over the open o of (po|oq) is
    their difference, by one integral for each pair p, q that no other pair contains; then h."""
    k, opened = len(f_alpha), range(n[1], n[0])
    for p, q in itertools.combinations_with_replacement(range(k), 2):
        o = q if q in opened else p if p in opened else opened[0]
        value = f_beta[p][q] - f_alpha[p][q] - sum((g[p, i, i, q] for i in opened if i != o), F(0))
        for i, j in ((p, q), (q, p)):
            for a, b, c, d in ((i, o, o, j), (o, i, o, j), (i, o, j, o), (o, i, j, o)):
                g[a, b, c, d] = value
    field = mean_field(g, n, k, ALPHA)
    h = [[f_alpha[p][q] - field[p][q] for q in range(k)] for p in range(k)]
    return Model(h, g, n, frame, levels)


def conjugate_pair(seed, same, other):
    """Closed (x, y), open z, virtual (x, y): invariant under the quarter turn (x, y, z) ->
    (y, -x, z), a group whose species E is a conjugate pair. By SYM-EQ-110 a coupling of the two
    copies of E may be `same` between equal rows and +-`other` between different rows."""
    numbers, k, n = random.Random(seed), 5, (3, 2)
    turn = {0: (1, 1), 1: (0, -1), 2: (2, 1), 3: (4, 1), 4: (3, -1)}  # orbital -> image, sign
    start, g = random_repulsion(k, numbers), {}
    for key in itertools.product(range(k), repeat=4):
        total, at, sign = F(0), key, 1
        for _ in range(4):
            total += sign * start[at]
            for p in at:
                sign *= turn[p][1]
            at = tuple(turn[p][0] for p in at)
        g[key] = total / 4
    block = [[same, -other], [other, same]]
    e_alpha, e_beta = [F(-9), F(-9), F(-6), F(3), F(3)], [F(-8), F(-8), F(2), F(4), F(4)]
    _, f_alpha = prescribed((unit(3), unit(2)), e_alpha, [[-y for y in row] for row in block] + [[F(0)] * 2])
    _, f_beta = prescribed((unit(2), unit(3)), e_beta, [[F(0)] + row for row in block])
    return with_focks(g, n, f_alpha, f_beta, (unit(k), unit(k)), (e_alpha, e_beta)), turn


def closed_shell(nc, nv, seed, residual):
    """A closed-shell determinant; it is stationary for residual = 0 only."""
    numbers = random.Random(seed)
    k = nc + nv
    levels = [F(-7 + 2 * i) for i in range(nc)] + [F(2 + 3 * i, 2) for i in range(nv)]
    coupling = [[residual * numbers.choice((-3, -1, 1, 2)) for _ in range(nv)] for _ in range(nc)]
    q, f = prescribed((orthogonal(nc, numbers), orthogonal(nv, numbers)), levels, coupling)
    g = random_repulsion(k, numbers)
    field = mean_field(g, (nc, nc), k, ALPHA)
    h = [[f[p][r] - field[p][r] for r in range(k)] for p in range(k)]
    return Model(h, g, (nc, nc), (q, q), (levels, levels))


def side_by_side(one, two):
    """Two systems without any mixed integral, high-spin coupled. Order: closed of both, open
    of both, virtual of both."""
    place = []
    for low, high in (((0, 0), (one.n[1], two.n[1])), ((one.n[1], two.n[1]), (one.n[0], two.n[0])),
                      ((one.n[0], two.n[0]), (one.k, two.k))):
        place += [(m, p) for m in (0, 1) for p in range(low[m], high[m])]
    parts, k = (one, two), len(place)
    pick = lambda get: [[get(parts[m])[p][q] if m == n else F(0) for n, q in place] for m, p in place]
    g = {}
    for key in itertools.product(range(k), repeat=4):
        systems = {place[i][0] for i in key}
        g[key] = parts[systems.pop()].g[tuple(place[i][1] for i in key)] if len(systems) == 1 else F(0)
    n = one.n[0] + two.n[0], one.n[1] + two.n[1]
    frame, levels = [], []
    for s in (ALPHA, BETA):
        frame.append(pick(lambda m, s=s: m.frame[s]))
        levels.append([parts[m].levels[s][p] for m, p in place])
    return Model(pick(lambda m: m.h), g, n, frame, levels), place


# ---- one set of spin orbitals ------------------------------------------------------------
class Orbitals:
    """Integrals over the spin orbitals with the columns of `frame`, alpha first. `frozen` are
    the numbers of the frozen orbitals of each spin."""

    def __init__(self, model, frame, frozen=((), ())):
        k, self.k, self.model = model.k, model.k, model
        self.size = 2 * k
        self.occ = [p for p in range(model.n[0])] + [k + p for p in range(model.n[1])]
        self.vir = [p for p in range(self.size) if p not in self.occ]
        self.core = [p for p in frozen[0]] + [k + p for p in frozen[1]]
        self.hol = [p for p in self.occ if p not in self.core]
        self.h = [[F(0)] * self.size for _ in range(self.size)]
        chem = {}
        for s in (ALPHA, BETA):
            for p, row in enumerate(congruent(frame[s], model.h)):
                self.h[s * k + p][s * k:(s + 1) * k] = row
        for s, t in itertools.product((ALPHA, BETA), repeat=2):
            part = transformed(model.g, k, frame[s], frame[t])
            chem.update({(s * k + p, s * k + q, t * k + r, t * k + u): x for (p, q, r, u), x in part.items()})
        zero = F(0)
        self.v = {(p, q, r, s): chem.get((p, r, q, s), zero) - chem.get((p, s, q, r), zero)
                  for p, q, r, s in itertools.product(range(self.size), repeat=4)}
        self.f = [[self.h[p][q] + sum((self.v[p, i, q, i] for i in self.occ), zero)
                   for q in range(self.size)] for p in range(self.size)]
        self.reference = sum(1 << p for p in self.occ)

    def spin(self, p):
        return BETA if p >= self.k else ALPHA


def transformed(g, k, left, right):
    """(pq|rs) with the columns of `left` for p, q and of `right` for r, s."""
    r4 = [range(k)] * 4
    for place, c in enumerate((left, left, right, right)):
        out = {}
        for key in itertools.product(*r4):
            total = F(0)
            for m in range(k):
                factor = c[m][key[place]]
                if factor:
                    total += factor * g[key[:place] + (m,) + key[place + 1:]]
            out[key] = total
        g = out
    return g


# ---- operators on determinants ---------------------------------------------------------
def act(string, bits):
    """string of (orbital, creates), the rightmost operator first: sign and result."""
    sign = 1
    for p, creates in reversed(string):
        if bool(bits >> p & 1) == creates:
            return 0, 0
        if bin(bits & ((1 << p) - 1)).count("1") % 2:
            sign = -sign
        bits ^= 1 << p
    return sign, bits


def add(state, bits, value):
    if value:
        state[bits] = state.get(bits, F(0)) + value


def one_body(matrix, pairs, state):
    out = {}
    for p, q in pairs:
        if matrix[p][q]:
            for bits, value in state.items():
                sign, new = act(((p, True), (q, False)), bits)
                add(out, new, sign * matrix[p][q] * value)
    return out


def hamiltonian(x, state):
    """h_PQ P+ Q + 1/4 <PQ||RS> P+ Q+ S R"""
    every = range(x.size)
    out = one_body(x.h, itertools.product(every, every), state)
    pairs = list(itertools.combinations(every, 2))
    for (p, q), (r, s) in itertools.product(pairs, pairs):
        if x.v[p, q, r, s]:
            for bits, value in state.items():
                sign, new = act(((p, True), (q, True), (s, False), (r, False)), bits)
                add(out, new, sign * x.v[p, q, r, s] * value)
    return {b: y for b, y in out.items() if y}


def cost(x, state, f=None):
    """(H0 - E_HF) of MP2-EQ-009: f inside the whole occupied and inside the virtual space, with
    the contraction of the occupied part taken off."""
    f = x.f if f is None else f
    out = one_body(f, itertools.chain(itertools.product(x.occ, x.occ), itertools.product(x.vir, x.vir)), state)
    trace = sum(f[i][i] for i in x.occ)
    for bits, value in state.items():
        add(out, bits, -trace * value)
    return {b: y for b, y in out.items() if y}


def substitutions(x):
    """All determinants with one or two active holes: bits -> (sign, holes, particles)."""
    out = {}
    for rank in (1, 2):
        for holes, particles in itertools.product(itertools.combinations(x.hol, rank),
                                                  itertools.combinations(x.vir, rank)):
            if sum(map(x.spin, holes)) == sum(map(x.spin, particles)):
                string = [(a, True) for a in particles] + [(i, False) for i in reversed(holes)]
                sign, bits = act(string, x.reference)
                out[bits] = sign, holes, particles
    return out


def oracle(x, f=None):
    """First-order function in the space of active substitutions from the projected linear
    equation, by blocks of determinants that H0 connects. Returns the coupling H|0> without
    the reference, the function, and <0|H|0>."""
    coupled = hamiltonian(x, {x.reference: F(1)})
    mean = coupled.pop(x.reference)
    space = substitutions(x)
    images = {b: cost(x, {b: F(1)}, f) for b in space}
    psi, left = {}, set(space)
    while left:
        block, new = [], [min(left)]
        while new:
            b = new.pop()
            if b in left:
                left.remove(b)
                block.append(b)
                new += [c for c in images[b] if c in left]
        a = [[images[c].get(b, F(0)) for c in block] for b in block]
        for b, y in zip(block, solve(a, [-coupled.get(b, F(0)) for b in block])):
            if y:
                psi[b] = y
    return coupled, psi, mean


def inner(a, b):
    return sum((y * b[k] for k, y in a.items() if k in b), F(0))


def components(x, coupled, psi):
    """<0|W|1> by the spins of the holes: singles alpha, beta; doubles aa, bb, ab."""
    out = dict.fromkeys(("a", "b", "aa", "bb", "ab"), F(0))
    for bits, (_, holes, _) in substitutions(x).items():
        name = "".join("ab"[x.spin(i)] for i in holes)
        out[name] += coupled.get(bits, F(0)) * psi.get(bits, F(0))
    return out


# ---- the equations of docs/formulation/mp2/mp2.md ----------------------------------------
def amplitudes(x, psi):
    """t_I^A and the antisymmetric t_IJ^AB of a function given on determinants."""
    t1, t2 = {}, {}
    for bits, (sign, holes, particles) in substitutions(x).items():
        value = sign * psi.get(bits, F(0))
        if len(holes) == 1:
            t1[holes + particles] = value
        else:
            (i, j), (a, b) = holes, particles
            t2[i, j, a, b] = t2[j, i, b, a] = value
            t2[j, i, a, b] = t2[i, j, b, a] = -value
    return t1, t2


def first_order_defect(x, t1, t2):
    """Largest left-hand side minus right-hand side of MP2-EQ-010."""
    f, v, hol, vir, zero = x.f, x.v, x.hol, x.vir, F(0)
    get1, get2 = (lambda *key: t1.get(key, zero)), (lambda *key: t2.get(key, zero))
    worst = zero
    for i, a in itertools.product(hol, vir):
        left = sum((f[i][j] * get1(j, a) for j in hol), zero) - sum((f[a][b] * get1(i, b) for b in vir), zero)
        worst = max(worst, abs(left - f[i][a]))
    for i, j, a, b in itertools.product(hol, hol, vir, vir):
        left = sum((f[i][l] * get2(l, j, a, b) + f[j][l] * get2(i, l, a, b) for l in hol), zero)
        left -= sum((f[a][c] * get2(i, j, c, b) + f[b][c] * get2(i, j, a, c) for c in vir), zero)
        worst = max(worst, abs(left - v[i, j, a, b]))
    return worst


def contraction(x, t1, t2):
    """MP2-EQ-011"""
    return (sum((x.f[i][a] * t for (i, a), t in t1.items()), F(0))
            + F(1, 4) * sum((x.v[key] * t for key, t in t2.items()), F(0)))


def divided(x):
    """MP2-EQ-012, with the diagonal elements of f whether or not f is diagonal."""
    e = [x.f[p][p] for p in range(x.size)]
    t1 = {(i, a): x.f[i][a] / (e[i] - e[a]) for i, a in itertools.product(x.hol, x.vir) if x.spin(i) == x.spin(a)}
    t2 = {(i, j, a, b): x.v[i, j, a, b] / (e[i] + e[j] - e[a] - e[b])
          for i, j, a, b in itertools.product(x.hol, x.hol, x.vir, x.vir)
          if x.spin(i) + x.spin(j) == x.spin(a) + x.spin(b)}
    return t1, t2


def spin_parts(model, frozen):
    """MP2-EQ-013 with spatial indices: MP2-EQ-002, 004, 005 in the semicanonical orbitals."""
    k, n, c, e = model.k, model.n, model.frame, model.levels
    hol = [[i for i in range(n[s]) if i not in frozen[s]] for s in (ALPHA, BETA)]
    vir = [range(n[s], k) for s in (ALPHA, BETA)]
    out = {}
    for s in (ALPHA, BETA):
        field = mean_field(model.g, n, k, s)
        f = congruent(c[s], [[x + y for x, y in zip(*rows)] for rows in zip(model.h, field)])
        out["ab"[s]] = sum((f[i][a] ** 2 / (e[s][i] - e[s][a]) for i in hol[s] for a in vir[s]), F(0))
        g = transformed(model.g, k, c[s], c[s])
        out["ab"[s] * 2] = F(1, 4) * sum(((g[i, a, j, b] - g[i, b, j, a]) ** 2 / (e[s][i] + e[s][j] - e[s][a] - e[s][b])
                                          for i in hol[s] for j in hol[s] for a in vir[s] for b in vir[s]), F(0))
    g = transformed(model.g, k, c[0], c[1])
    out["ab"] = sum((g[i, a, j, b] ** 2 / (e[0][i] + e[1][j] - e[0][a] - e[1][b])
                     for i in hol[0] for j in hol[1] for a in vir[0] for b in vir[1]), F(0))
    return out


# ---- frames ------------------------------------------------------------------------------
def turned(model, frozen, numbers):
    """Semicanonical orbitals rotated inside the active occupied and inside the virtual space."""
    out = []
    for s in (ALPHA, BETA):
        core = [i for i in range(model.n[s]) if i in frozen[s]]
        if core != list(range(len(core))):
            raise ValueError("the frozen orbitals must come first")
        parts = [unit(len(core)), orthogonal(model.n[s] - len(core), numbers), orthogonal(model.k - model.n[s], numbers)]
        out.append(times(model.frame[s], direct_sum(*parts)))
    return out


def lowest(count):
    return tuple(tuple(range(count)) for _ in (ALPHA, BETA))


# ---- transformations -----------------------------------------------------------------------
def cases():
    """(name, model, frozen, frames): common orbitals only without a frozen core."""
    numbers = random.Random(77)
    for name, model in (("(3,2) in 5", open_shell(2, 2, 11)), ("(2,1) in 5", open_shell(1, 3, 12)),
                        ("(4,2) in 6", open_shell(2, 2, 13, 2))):
        same = [unit(model.k)] * 2
        yield name, model, lowest(0), (("common", same), ("semicanonical", model.frame),
                                       ("rotated", turned(model, lowest(0), numbers)))
        yield name + ", one frozen", model, lowest(1), (("semicanonical", model.frame),
                                                        ("rotated", turned(model, lowest(1), numbers)))


def tr_005(runs):
    for name, model, frozen, frames in runs:
        for label, frame in frames:
            x = Orbitals(model, frame, frozen)
            coupled, psi, mean = oracle(x)
            energy = sum((x.h[i][i] for i in x.occ), F(0)) + F(1, 2) * sum(
                (x.v[i, j, i, j] for i in x.occ for j in x.occ), F(0))
            check(f"TR-005 {name}, {label}: <0|H|0> and H0|0> = E|0>", mean == energy and not cost(x, {x.reference: F(1)}))
            # MP2-EQ-113: H|0> has f_AI and <AB||IJ> as its only elements.
            whole = Orbitals.__new__(Orbitals)
            whole.__dict__.update(x.__dict__)
            whole.hol = x.occ
            expected = {}
            for bits, (sign, holes, particles) in substitutions(whole).items():
                add(expected, bits, sign * (x.f[particles[0]][holes[0]] if len(holes) == 1 else x.v[particles + holes]))
            check(f"TR-005 {name}, {label}: H|0> by f and antisymmetrized integrals", expected == coupled)
            t1, t2 = amplitudes(x, psi)
            check(f"TR-005 {name}, {label}: amplitudes of the determinants solve MP2-EQ-010",
                  first_order_defect(x, t1, t2) == 0)
            inside = all(b in substitutions(x) for b in cost(x, psi))
            check(f"TR-005 {name}, {label}: H0 keeps the frozen orbitals filled", inside)
            active = {b: -y for b, y in coupled.items() if b in substitutions(x)}
            check(f"TR-005 {name}, {label}: first-order equation in the active space", cost(x, psi) == active)
            if x.core:
                check(f"TR-005 {name}, {label}: W|0> has no part with a hole in the core", len(active) < len(coupled),
                      "control")
            if label == "common":
                diagonal = all(x.f[p][q] == 0 for part in (x.occ, x.vir) for p in part for q in part if p != q)
                check(f"TR-005 {name}: f is not diagonal in the common orbitals", not diagonal, "control")
                k, (na, nb) = model.k, model.n
                still = (all(x.f[i][a] == 0 for i in range(nb, na) for a in range(na, k))
                         and all(x.f[k + i][k + a] == 0 for i in range(nb) for a in range(nb, na))
                         and all(x.f[i][a] == -x.f[k + i][k + a] != 0 for i in range(nb) for a in range(na, k)))
                check(f"TR-005 {name}: CC-EQ-026 holds and one coupling is left", still)


def tr_006(runs):
    numbers = random.Random(5)
    for name, model, frozen, frames in runs:
        label, frame = frames[-1]
        x = Orbitals(model, frame, frozen)
        coupled, psi, _ = oracle(x)
        value = inner(coupled, psi)
        t1, t2 = amplitudes(x, psi)
        functional = lambda y: 2 * inner(coupled, y) + inner(y, cost(x, y))
        shift = {b: F(numbers.randint(-3, 3), 4) for b in substitutions(x)}
        moved = {b: psi.get(b, F(0)) + y for b, y in shift.items()}
        excess = inner(shift, cost(x, shift))
        check(f"TR-006 {name}, {label}: contraction MP2-EQ-011 and value of the functional",
              contraction(x, t1, t2) == value == functional(psi) and value < 0)
        check(f"TR-006 {name}, {label}: excess of the functional is the cost of the shift",
              functional(moved) - value == excess > 0)


def tr_007(runs):
    for name, model, frozen, frames in runs:
        parts = spin_parts(model, frozen)
        values, by_label = set(), {}
        for label, frame in frames:
            x = Orbitals(model, frame, frozen)
            coupled, psi, _ = oracle(x)
            found = components(x, coupled, psi)
            check(f"TR-007 {name}, {label}: five spin components equal MP2-EQ-013", found == parts)
            values.add(sum(found.values()))
            by_label[label] = x, amplitudes(x, psi)
        check(f"TR-007 {name}: one energy in all orbitals", values == {sum(parts.values())})
        x, exact = by_label["semicanonical"]
        diagonal = all(x.f[p][q] == 0 for part in (x.occ, x.vir) for p in part for q in part if p != q)
        nonzero = lambda pair: [{key: y for key, y in t.items() if y} for t in pair]
        check(f"TR-007 {name}: f diagonal in both spaces and amplitudes by division, MP2-EQ-012",
              diagonal and nonzero(divided(x)) == nonzero(exact))
        x, exact = by_label["rotated"]
        # Two empty tables would agree below.
        check(f"TR-007 {name}: amplitudes in rotated orbitals are present",
              any(exact[0].values()) and any(exact[1].values()) == any(parts[key] for key in ("aa", "bb", "ab")))
        check(f"TR-007 {name}: division by diagonal elements in rotated orbitals", contraction(x, *divided(x)) not in values,
              "control")
        # MP2-EQ-117: the amplitudes of the rotated orbitals from the semicanonical ones.
        (_, (s1, _)), k = by_label["semicanonical"], model.k
        s2 = by_label["semicanonical"][1][1]
        turn = [times(transposed(model.frame[s]), dict(frames)["rotated"][s]) for s in (ALPHA, BETA)]
        u = direct_sum(*turn)
        same = all(exact[0].get((i, a), F(0)) == sum((u[j][i] * u[b][a] * t for (j, b), t in s1.items()), F(0))
                   for i, a in itertools.product(x.hol, x.vir))
        check(f"TR-007 {name}: singles transform with one factor for each index", same)
        for place in range(4):  # one index after the other: K, L, C, D of MP2-EQ-117
            turned_index = {}
            for key, t in s2.items():
                if t:
                    for p in range(x.size):
                        if u[key[place]][p]:
                            add(turned_index, key[:place] + (p,) + key[place + 1:], u[key[place]][p] * t)
            s2 = turned_index
        nonzero2 = lambda t: {key: y for key, y in t.items() if y}
        check(f"TR-007 {name}: doubles transform with one factor for each index", nonzero2(exact[1]) == nonzero2(s2))
        if frozen[0]:
            first = Orbitals(model, [unit(k)] * 2, frozen)  # a common closed orbital as the core
            coupled, psi, _ = oracle(first)
            check(f"TR-007 {name}: core frozen before the semicanonical step", inner(coupled, psi) not in values, "control")
        if model.n[1] > len(frozen[1]):
            check(f"TR-007 {name}: singles of both spins are negative", parts["a"] < 0 and parts["b"] < 0)
        else:
            check(f"TR-007 {name}: no double is possible, and the energy is that of the alpha singles alone",
                  parts["a"] < 0 and not any(parts[key] for key in ("b", "aa", "bb", "ab")))


def tr_007_rows():
    """Singles between different rows of a conjugate pair."""
    same, other = F(1, 8), F(3, 8)
    model, turn = conjugate_pair(41, same, other)
    sign = lambda key: 1 if sum(turn[p][1] < 0 for p in key) % 2 == 0 else -1
    image = lambda key: tuple(turn[p][0] for p in key)
    k, name = model.k, "TR-007 conjugate pair"
    invariant = (all(model.h[p][q] == sign((p, q)) * model.h[turn[p][0]][turn[q][0]] for p in range(k) for q in range(k))
                 and all(y == sign(key) * model.g[image(key)] for key, y in model.g.items()))
    check(f"{name}: h and the integrals are invariant under the quarter turn", invariant)
    x = Orbitals(model, model.frame)
    diagonal = all(x.f[p][q] == 0 for part in (x.occ, x.vir) for p in part for q in part if p != q)
    stationary = (all(x.f[2][a] == 0 for a in (3, 4)) and all(x.f[k + i][k + 2] == 0 for i in (0, 1))
                  and all(x.f[i][a] == -x.f[k + i][k + a] for i in (0, 1) for a in (3, 4)))
    check(f"{name}: the determinant is stationary and its orbitals are semicanonical", diagonal and stationary)
    coupled, psi, _ = oracle(x)
    found, parts = components(x, coupled, psi), spin_parts(model, lowest(0))
    check(f"{name}: five spin components equal MP2-EQ-013", found == parts)
    rows = {(0, 3), (1, 4)}
    for s, spin_name in enumerate("ab"):
        e = model.levels[s]
        across = sum((x.f[s * k + i][s * k + a] ** 2 / (e[i] - e[a]) for i in (0, 1) for a in (3, 4) if (i, a) not in rows), F(0))
        check(f"{name}, spin {spin_name}: the pairs of different rows give {across}",
              across == 2 * other ** 2 / (e[0] - e[3]) and found[spin_name] - across == 2 * same ** 2 / (e[0] - e[3]))
        check(f"{name}, spin {spin_name}: singles of equal rows alone", found[spin_name] - across != parts[spin_name], "control")


def tr_008():
    model = open_shell(2, 2, 11)
    x = Orbitals(model, [unit(model.k)] * 2)
    k, (na, nb) = model.k, model.n
    kind = [0 if p % k < nb else 1 if p % k < na else 2 for p in range(x.size)]
    kept = [[y if kind[p] == kind[q] else F(0) for q, y in enumerate(row)] for p, row in enumerate(x.f)]
    coupled, one, _ = oracle(x)
    _, two, _ = oracle(x, kept)
    difference = inner(coupled, two) - inner(coupled, one)
    image, other = cost(x, one), cost(x, one, kept)
    delta = {b: image.get(b, F(0)) - other.get(b, F(0)) for b in {*image, *other}}
    check("TR-008 second operator without the blocks between classes: MP2-EQ-118", difference == -inner(two, delta))
    check("TR-008 the two second-order energies differ", difference != 0, "control")
    middle = [[(y + z) / 2 for y, z in zip(*rows)] for rows in zip(x.f, kept)]
    _, half, _ = oracle(x, middle)
    step = {b: y / 2 for b, y in delta.items()}
    check("TR-008 operator halfway between the two: MP2-EQ-118", inner(coupled, half) - inner(coupled, one) == -inner(half, step))
    check("TR-008 the energy is linear in the zeroth-order operator",
          2 * inner(coupled, half) != inner(coupled, one) + inner(coupled, two), "control")


def tr_009(runs):
    for name, model, frozen, _ in runs:
        x = Orbitals(model, model.frame, frozen)
        coupled, psi, mean = oracle(x)
        t1, t2 = amplitudes(x, psi)
        # exp(T1 + T2)|0> up to two holes, by operators.
        singles = lambda state: {b: y for b, y in one_body(
            [[t1.get((q, p), F(0)) for q in range(x.size)] for p in range(x.size)],
            itertools.product(x.vir, x.hol), state).items() if y}
        once = singles({x.reference: F(1)})
        state = {x.reference: F(1)}
        for part, weight in ((psi, F(1)), (singles(once), F(1, 2))):
            for b, y in part.items():
                add(state, b, weight * y)
        total = inner({**coupled, x.reference: mean}, state)  # <0|H exp(T)|0>, the total energy
        energy = total - mean
        product = sum((x.v[i, j, a, b] * t * t1.get((j, b), F(0)) for (i, a), t in t1.items() for j in x.hol for b in x.vir), F(0)) / 2
        check(f"TR-009 {name}: correlation energy of the first CCSD step, MP2-EQ-119", energy - inner(coupled, psi) == product)
        check(f"TR-009 {name}: MP2-EQ-119 without the reference energy", total - inner(coupled, psi) != product, "control")
        if model.n[1] > len(frozen[1]):
            check(f"TR-009 {name}: it is not the second-order energy", product != 0, "control")


def tr_010():
    doubles = {}
    for residual in (F(0), F(1, 16)):
        model = closed_shell(2, 2, 21, residual)
        for count in (0, 1):
            frozen, name = lowest(count), f"closed shell, coupling {residual}, {count} frozen"
            x = Orbitals(model, model.frame, frozen)
            coupled, psi, _ = oracle(x)
            found, parts = components(x, coupled, psi), spin_parts(model, frozen)
            check(f"TR-010 {name}: components equal MP2-EQ-013", found == parts)
            n, e = model.n[0], model.levels[0]
            hol, vir = range(count, n), range(n, model.k)
            g = transformed(model.g, model.k, model.frame[0], model.frame[0])
            restricted = sum((g[i, a, j, b] * (2 * g[i, a, j, b] - g[i, b, j, a]) / (e[i] + e[j] - e[a] - e[b])
                              for i in hol for j in hol for a in vir for b in vir), F(0))
            singles = found["a"] + found["b"]
            norm = sum((x.f[i][a] ** 2 for i in hol for a in vir), F(0))
            doubles.setdefault(count, set()).add(restricted)
            check(f"TR-010 {name}: doubles equal MP2-EQ-006", found["aa"] + found["bb"] + found["ab"] == restricted)
            bound = 2 * norm / (min(e[a] for a in vir) - max(e[i] for i in hol))
            check(f"TR-010 {name}: singles {'vanish' if not residual else 'within MP2-EQ-120'}",
                  singles == 0 if not residual else 0 < -singles <= bound)
    check("TR-010 closed shell: a coupling put into f alone does not change the doubles",
          all(len(values) == 1 for values in doubles.values()))
    # Orbitals of the stationary closed shell turned between the occupied and the virtual space;
    # density and Fock matrix follow. Orders of the changes at two small angles.
    model, change = closed_shell(2, 2, 21, F(0)), []
    n, k = model.n[0], model.k
    for step in (F(0), F(1, 2 ** 12), F(1, 2 ** 13)):
        a = zeros(k, k)
        for i, b, y in ((0, 2, 1), (0, 3, -2), (1, 2, 2), (1, 3, 1)):
            a[i][b], a[b][i] = step * y, -step * y
        x = Orbitals(model, [cayley(a)] * 2)
        coupled, psi, _ = oracle(x)
        found = components(x, coupled, psi)
        change.append((found["a"] + found["b"], found["aa"] + found["bb"] + found["ab"]))
    (s0, d0), (s1, d1), (s2, d2) = change
    check("TR-010 turned closed shell: singles of second order", s0 == 0 and s2 < 0 and abs(s1 / s2 - 4) < F(1, 100))
    check("TR-010 turned closed shell: change of the doubles of first order",
          d2 != d0 and abs((d1 - d0) / (d2 - d0) - 2) < F(1, 100))
    for seed, shape in ((11, (2, 2, 11)), (12, (1, 3, 12)), (13, (2, 2, 13, 2))):
        model = open_shell(*shape)
        parts, x = spin_parts(model, lowest(0)), Orbitals(model, model.frame)
        ok = True
        for s, name in enumerate("ab"):
            hol, vir = [p for p in x.occ if x.spin(p) == s], [p for p in x.vir if x.spin(p) == s]
            norm = sum((x.f[i][a] ** 2 for i in hol for a in vir), F(0))
            gap = min(x.f[a][a] for a in vir) - max(x.f[i][i] for i in hol)
            ok = ok and 0 <= -parts[name] <= norm / gap
        check(f"TR-010 open shell, seed {seed}: MP2-EQ-120 for each spin", ok)


def spin_squared(k, state):
    """S- S+ + Sz (Sz + 1) in orbitals common to both spins."""
    out, mask = {}, (1 << k) - 1
    for bits, value in state.items():
        sz = F(bin(bits & mask).count("1") - bin(bits >> k).count("1"), 2)
        add(out, bits, sz * (sz + 1) * value)
        for p, q in itertools.product(range(k), repeat=2):
            sign, new = act(((k + q, True), (q, False), (p, True), (k + p, False)), bits)
            add(out, new, sign * value)
    return {b: y for b, y in out.items() if y}


def raised(k, state):
    """S+ in orbitals common to both spins."""
    out = {}
    for bits, value in state.items():
        for p in range(k):
            sign, new = act(((p, True), (k + p, False)), bits)
            add(out, new, sign * value)
    return {b: y for b, y in out.items() if y}


def tr_011():
    # Two electrons in orbitals 0 and 1: a0+ b1+ |> -+ b0+ a1+ |>, triplet and singlet with M = 0.
    k = 2
    (sign_one, one), (sign_two, two) = (act(((p, True), (k + q, True)), 0) for p, q in ((0, 1), (1, 0)))
    for name, relative, value in (("triplet", -1, F(2)), ("singlet", 1, F(0))):
        pair = {one: F(sign_one), two: F(relative * sign_two)}
        check(f"TR-011 {name} pair: S^2 has the eigenvalue {value}",
              spin_squared(k, pair) == {b: value * y for b, y in pair.items() if value})
    for shape in ((2, 2, 11), (1, 3, 12), (2, 2, 13, 2)):
        model, seed = open_shell(*shape), shape[2]
        x = Orbitals(model, [unit(model.k)] * 2)
        _, psi, _ = oracle(x)
        s = F(model.n[0] - model.n[1], 2)
        image = spin_squared(model.k, psi)
        check(f"TR-011 seed {seed}: the reference is a spin eigenfunction",
              spin_squared(model.k, {x.reference: F(1)}) == {x.reference: s * (s + 1)})
        check(f"TR-011 seed {seed}: no projection of S^2 of the first order on it, MP2-EQ-121", x.reference not in image)
        up = raised(model.k, psi)
        norm, mean = inner(psi, psi), inner(psi, image)
        check(f"TR-011 seed {seed}: <S^2> of the first order is M(M+1) and the norm of S+",
              mean == s * (s + 1) * norm + inner(up, up) and mean >= s * (s + 1) * norm)
        # Equality of Cauchy and Schwarz would mean an eigenfunction, whatever the eigenvalue.
        check(f"TR-011 seed {seed}: the first-order function is a spin eigenfunction",
              mean ** 2 < norm * inner(image, image), "control")


def tr_012():
    one, two = open_shell(1, 1, 31), open_shell(1, 2, 32)
    both, place = side_by_side(one, two)
    for count in (0, 1):
        # The union of the cores: the first semicanonical orbital of each system and spin.
        union = tuple(tuple(i for i, (_, p) in enumerate(place) if p < count) for _ in (ALPHA, BETA))
        x = Orbitals(both, both.frame, union)
        coupled, psi, _ = oracle(x)
        found = components(x, coupled, psi)
        single = [spin_parts(m, lowest(count)) for m in (one, two)]
        check(f"TR-012 two systems, {count} frozen in each: every component adds",
              found == {name: single[0][name] + single[1][name] for name in found} and found["a"] < 0)
        t1, t2 = amplitudes(x, psi)
        system = lambda p: place[p % both.k][0]
        mixed = [t for key, t in itertools.chain(t1.items(), t2.items()) if len({system(p) for p in key}) > 1]
        check(f"TR-012 two systems, {count} frozen in each: {len(mixed)} mixed amplitudes vanish", mixed and not any(mixed))


def main():
    runs = list(cases())
    tr_005(runs)
    tr_006(runs)
    tr_007(runs)
    tr_007_rows()
    tr_008()
    tr_009(runs)
    tr_010()
    tr_011()
    tr_012()
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
