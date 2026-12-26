#!/usr/bin/env python3
"""Verification of docs/derivations/gradients/rohf-response.md, RSP-TR-009 to RSP-TR-017.

Fractions of integers throughout: nothing is rounded and every difference must
vanish. Kinds of evidence:

  finite   exact, for the models run only. Not a proof for every size; the
           derivation is the general argument.
  order    ratio of two exact differences at two small residuals. It shows the
           order of a term and is no identity.
  control  a comparison that must NOT hold. It shows that the check next to it
           can fail.

Models. High-spin determinants with none, one or two closed, one or two open and one to three virtual
orbitals, over nonorthogonal functions; S, h and the repulsion integrals are linear in one
parameter x, which stands for a nuclear coordinate. Both spin Fock matrices are prescribed, so that the
semicanonical orbitals of both spins are rational; those of alpha mix closed with open orbitals, those of beta open
with virtual ones, and a frozen orbital is such a mixture. With `residual` the three conditions of ROHF are violated.
One case has frozen levels above active ones. It does not fulfil RSP-AS-003 and no program accepts it; the identities
need divisors that are not zero, and it tests just these, with a core that is not in front.

The reference does not contain a multiplier. It is the reference of verify_orbital_response.py with one rotation for both
spins: the first-order change of the orbitals follows from the three conditions and from the uncoupled core of
each spin, then those of singles, doubles and energies.

Transformations (source -> target; assumptions RSP-AS-003, RSP-AS-005 to RSP-AS-007, real orbitals):
RSP-TR-009  RSP-EQ-112 -> RSP-EQ-113: derivative of the Lagrangian along a change of the common coefficients and along a
            change of the semicanonical orbitals alone; arbitrary multipliers, also of the orthonormality, at a residual.
RSP-TR-010  RSP-EQ-114, 115 -> RSP-EQ-013, 014, 016, 018: symmetry conditions of both kinds.
RSP-TR-011  RSP-EQ-116 -> RSP-EQ-016, 017: response matrix as the derivative of the conditions, by elements, and as
            the second-order term of the energy.
RSP-TR-012  RSP-EQ-117 -> RSP-EQ-015: antisymmetric part of the matrix at a residual; the projected matrix, also as
            half the second derivatives of the energy with fixed one-electron operators added.
RSP-TR-013  RSP-EQ-018 -> RSP-EQ-007, 008, 009 for ROHF: derivative of the energy with frozen cores and dropped modes;
            one-electron operator alone. Controls: one changed factor or sign at a time.
RSP-TR-014  RSP-EQ-118: antisymmetric part of the summed generalized matrix at a residual, for any multipliers;
            Hartree-Fock limit.
RSP-TR-015  RSP-EQ-119 -> RSP-EQ-019: corrected energy, first order in a common rotation.
RSP-TR-016  RSP-EQ-120: a closed shell in the ROHF equations and in those of RHF.
RSP-TR-017  RSP-EQ-110 for ROHF: a singular response matrix, open orbital with an axial symmetry.

Usage: verify_rohf_response.py [response | residual | derivative | derivative-six]
       response: RSP-TR-010, 011, 015; residual: RSP-TR-009, 012, 014, 016, 017; derivative: RSP-TR-013 for models with
       four and five orbitals; derivative-six: with six; without an argument everything.
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F

from verify_mp2_densities import four_index, slope, spin_blocks
from verify_orbital_response import (FirstOrder, Point, Response, axial, closed_form, combine, determinant, expected_blind,
                                     hartree_fock, outer, symmetric, trace, two_electron)
from verify_rohf_mp2 import (ALPHA, BETA, closed_shell, congruent, lowest, orthogonal, prescribed, random_repulsion, solve,
                             times, transposed, unit, with_focks, zeros)

FAILURES = []
SPINS = (ALPHA, BETA)


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


def back(u, a):
    """U A U^T: from the orbitals of a spin to the common ones"""
    return times(u, times(a, transposed(u)))


def commutator(a, b):
    return combine((1, times(a, b)), (-1, times(b, a)))


# ---- models ---------------------------------------------------------------------------------
def open_model(nc, no, nv, seed, residual=F(0)):
    """Common orbitals in the order closed, open, virtual. `residual` scales what violates CC-EQ-026."""
    numbers = random.Random(seed)
    k, na, nb = nc + no + nv, nc + no, nc
    level = lambda low, count: [F(low) + 2 * i + F(numbers.randint(0, 3), 4) for i in range(count)]
    e_alpha, e_beta = level(-9, na) + level(3, k - na), level(-8, nb) + level(2, k - nb)
    off = lambda: residual * numbers.choice((-2, -1, 1, 2))
    x = [[F(numbers.choice((-3, -2, 2, 3)), 8) for _ in range(nv)] for _ in range(nc)]
    alpha = [[-y + off() for y in row] for row in x] + [[off() for _ in range(nv)] for _ in range(no)]
    beta = [[off() for _ in range(no)] + row for row in x]
    q_alpha, f_alpha = prescribed((orthogonal(na, numbers), orthogonal(k - na, numbers)), e_alpha, alpha)
    q_beta, f_beta = prescribed((orthogonal(nb, numbers), orthogonal(k - nb, numbers)), e_beta, beta)
    return with_focks(random_repulsion(k, numbers), (na, nb), f_alpha, f_beta, (q_alpha, q_beta), (e_alpha, e_beta))


class OpenPoint(Point):
    """Point with the common orbitals `common` and the rotation `turn` of each spin, c[s] = common turn[s]."""

    def __init__(self, inner, frozen, seed, **options):
        super().__init__(inner, frozen, seed, **options)
        self.turn = inner.frame
        self.common = times(self.c[ALPHA], transposed(self.turn[ALPHA]))

    def still(self):
        out = OpenPoint.__new__(OpenPoint)
        out.__dict__.update(super().still().__dict__)
        return out

    def movers(self, r, p):
        """Spins for which p is occupied and r virtual; RSP-EQ-012"""
        return [s for s in SPINS if p < self.n[s] <= r]

    def shared(self):
        return [(r, p) for p in range(self.k) for r in range(self.k) if self.movers(r, p)]

    def spin_fock(self):
        return self.once("fock", lambda: hartree_fock(self.h0, self.g0, determinant(self.c, self.n))[0])

    def common_fock(self):
        return self.once("common fock", lambda: [congruent(self.common, f) for f in self.spin_fock()])

    def conditions(self, f=None):
        f = f or self.common_fock()
        return {(r, p): sum((f[s][r][p] for s in self.movers(r, p)), F(0)) for r, p in self.shared()}

    def singles(self):
        out = []
        for s in SPINS:
            f = congruent(self.c[s], self.spin_fock()[s])
            out.append({(i, a): f[i][a] / (self.e[s][i] - self.e[s][a]) for i in self.active(s) for a in range(self.n[s], self.k)})
        return out


def rotation(x, values):
    """Antisymmetric matrix with the values in the elements (upper, lower)."""
    out = zeros(x.k, x.k)
    for (r, p), y in values.items():
        out[r][p], out[p][r] = y, -y
    return out


# ---- reference ------------------------------------------------------------------------------------
class OpenFirstOrder(FirstOrder):
    """One antisymmetric rotation `shared` of the common orbitals and one more of the semicanonical orbitals of each spin."""

    def __init__(self, point, shared, own):
        super().__init__(point, [combine((1, congruent(point.turn[s], shared)), (1, own[s])) for s in SPINS])
        s = ALPHA
        self.dcommon = times(combine((1, self.dc[s]), (-1, times(point.c[s], own[s]))), transposed(point.turn[s]))

    def condition_change(self):
        x, f = self.point, []
        for s in SPINS:
            half = times(transposed(self.dcommon), times(self.f[s], x.common))
            f.append(combine((1, half), (1, transposed(half)), (1, congruent(x.common, self.df[s]))))
        return x.conditions(f)

    def correlation_slope(self):
        x, total = self.point, super().correlation_slope()
        t = x.singles()
        for s in SPINS:
            df, f, hol, vir = self.mo_change(s), congruent(x.c[s], self.f[s]), x.active(s), range(x.n[s], x.k)
            for (i, a), y in t[s].items():  # MP2-EQ-010, first equation, differentiated
                move = sum((df[i][j] * t[s][j, a] for j in hol), F(0)) - sum((df[a][b] * t[s][i, b] for b in vir), F(0))
                total += df[i][a] * y + f[i][a] * (df[i][a] - move) / (x.e[s][i] - x.e[s][a])
        return total


def follow(x, numbers, fixed=None):
    """The first-order family on which the three conditions hold (or whose common rotation is `fixed`) and the frozen
    orbitals of each spin stay uncoupled. Rotations inside the classes and inside the spaces are arbitrary."""
    kind = [sum(p >= n for n in x.n) for p in range(x.k)]
    base = {(r, p): F(numbers.randint(-2, 2), 3) for p, r in itertools.combinations(range(x.k), 2) if kind[r] == kind[p]}
    base.update(fixed or {})
    own = []
    for s in SPINS:
        inside = {(q, p): F(numbers.randint(-2, 2), 3) for space in (x.active(s), range(x.n[s], x.k), x.frozen[s])
                  for p, q in itertools.combinations(space, 2)}
        own.append(rotation(x, inside))
    unknown = ([] if fixed else [("common", r, p) for r, p in x.shared()]) + [(s, m, i) for s in SPINS for m, i in x.cuts(s)]

    def family(values):
        shared, extra = dict(base), [{}, {}]
        for (which, r, p), y in zip(unknown, values):
            (shared if which == "common" else extra[which])[r, p] = y
        return OpenFirstOrder(x, rotation(x, shared), [combine((1, own[s]), (1, rotation(x, extra[s]))) for s in SPINS])

    def defects(values):
        one = family(values)
        conditions, change = one.condition_change(), [one.mo_change(s) for s in SPINS]
        return [conditions[r, p] if which == "common" else change[which][r][p] for which, r, p in unknown]

    if not unknown:
        return family([])
    start, rows = defects([F(0)] * len(unknown)), []
    for q in range(len(unknown)):
        rows.append([a - b for a, b in zip(defects([F(m == q) for m in range(len(unknown))]), start)])
    return family(solve(transposed(rows), [-y for y in start]))


# ---- the equations of docs/formulation/gradients/rohf-response.md ------------------------------------
class OpenResponse(Response):
    """`change` replaces a factor by another one, for the controls. `project`: RSP-EQ-015 in the response matrix."""

    def __init__(self, x, change=None, extra=None, project=True):
        w = lambda name: (change or {}).get(name, F(1))
        self.x, self.project = x, project
        k = x.k
        doubles, self.theta, self.t = x.once("doubles", lambda: spin_blocks(x.g0, x.size, x.c, x.n, x.e, x.frozen))
        self.unrelaxed = [[list(row) for row in m] for m in doubles]
        for s, part in zip(SPINS, x.once("singles", x.singles)):  # the singles of MPG-EQ-007
            t = {key: w("single") * y for key, y in part.items()}
            for (i, a), y in t.items():
                self.unrelaxed[s][i][a] = self.unrelaxed[s][a][i] = y
                for j in x.active(s):
                    self.unrelaxed[s][i][j] -= y * t[j, a]
                for b in range(x.n[s], k):
                    self.unrelaxed[s][a][b] += y * t[i, b]
        self.d = d = [[list(row) for row in m] for m in self.unrelaxed]
        self.p, self.fock = determinant(x.c, x.n), x.spin_fock()
        th = x.once("theta in orbitals", lambda: [times(transposed(x.c[s]), self.theta[s]) for s in SPINS])
        f = x.once("fock in orbitals", lambda: [congruent(x.c[s], self.fock[s]) for s in SPINS])
        for s in SPINS:  # RSP-EQ-013
            for m, i in x.cuts(s):
                coupling = sum((f[s][m][a] * self.unrelaxed[s][a][i] for a in range(x.n[s], k)), F(0))
                d[s][m][i] = d[s][i][m] = w("cut") * (th[s][m][i] + 2 * w("cut_f") * coupling) / (2 * (x.e[s][i] - x.e[s][m]))
        self.amplitude = [[list(row) for row in m] for m in d]
        g, right = x.once(("G", w("single"), w("cut"), w("cut_f")), lambda: self.fock_like(d)), []
        for s in SPINS:  # RSP-EQ-014
            mixed, y = commutator(f[s], d[s]), zeros(k, k)
            for a, i in x.rotations(s):
                y[a][i] = (F(1, 2) * (w("y_ia") * th[s][i][a] - w("y_ai") * th[s][a][i]) - w("y_f") * mixed[a][i]
                           - w("y_G") * g[s][a][i])
            right.append(back(x.turn[s], y))
        self.pairs = x.shared()
        self.y = [sum((right[s][r][p] for s in x.movers(r, p)), F(0)) for r, p in self.pairs]
        self.matrix = x.once(("matrix", project), self.elements)
        self.z = solve(self.matrix, self.y) if extra is None else extra(self)
        self.shift = self.spread(self.z)
        for s in SPINS:  # RSP-EQ-018
            d[s] = combine((1, d[s]), (w("z") * (w("z_beta") if s == BETA else 1), congruent(x.turn[s], self.shift[s])))
        self.finish(w)

    def response_fock(self):
        """RSP-EQ-015, or the physical matrices"""
        x = self.x
        f = [[list(row) for row in m] for m in x.common_fock()]
        if self.project:
            for r, p in x.shared():
                spins = x.movers(r, p)
                if len(spins) == 2:
                    half = (f[ALPHA][r][p] - f[BETA][r][p]) / 2
                    f[ALPHA][r][p] = f[ALPHA][p][r] = half
                    f[BETA][r][p] = f[BETA][p][r] = -half
                else:
                    f[spins[0]][r][p] = f[spins[0]][p][r] = F(0)
        return f

    def spread(self, z):
        """The symmetric matrices Z^s of both spins in the common orbitals"""
        out = [zeros(self.x.k, self.x.k) for _ in SPINS]
        for (r, p), y in zip(self.pairs, z):
            for s in self.x.movers(r, p):
                out[s][r][p] = out[s][p][r] = y
        return out

    def product(self, z):
        """RSP-EQ-016 by one Fock build and commutators"""
        x, parts = self.x, self.spread(z)
        g = [congruent(x.common, w) for w in two_electron(x.g0, [outer(x.common, part) for part in parts])]
        mixed = combine(*((1, commutator(f, part)) for f, part in zip(self.response_fock(), parts)))
        return [mixed[r][p] + sum((g[s][r][p] for s in x.movers(r, p)), F(0)) for r, p in self.pairs]

    def elements(self):
        """RSP-EQ-017"""
        x, f = self.x, self.response_fock()
        v = x.once("common integrals", lambda: four_index(x.g0, x.size, (x.common,) * 4))
        out = []
        for r, p in self.pairs:
            row = []
            for u, q in self.pairs:
                value = F(0)
                for s, w in itertools.product(x.movers(r, p), x.movers(u, q)):
                    value += 2 * v[r, p, u, q] - ((v[r, u, p, q] + v[r, q, p, u]) if s == w else 0)
                for w in x.movers(u, q):
                    value += ((p == q) * f[w][r][u] - (r == u) * f[w][q][p] + (p == u) * f[w][r][q] - (r == q) * f[w][u][p])
                row.append(value)
            out.append(row)
        return out

    def summed(self):
        """Generalized matrix summed over the spins in the common orbitals"""
        return combine(*((1, back(self.x.turn[s], self.generalized[s])) for s in SPINS))


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), F(0))


def bilinear(matrix, u, v):
    return dot(u, [dot(row, v) for row in matrix])


# ---- cases --------------------------------------------------------------------------------------------
def cases():
    yield "(3,1) in 5, two open", OpenPoint(open_model(1, 2, 2, 71), lowest(0), 1)
    yield "(3,1) in 5, two open, one frozen, beta empty then", OpenPoint(open_model(1, 2, 2, 71), lowest(1), 2)
    yield "(4,2) in 6, two open, one frozen of each spin", OpenPoint(open_model(2, 2, 2, 72), lowest(1), 3)
    yield "(4,2) in 6, two open, unequal cores", OpenPoint(open_model(2, 2, 2, 72), ((0, 1), (0,)), 20)
    yield "(4,2) in 6, two open, unequal cores, not the lowest", OpenPoint(open_model(2, 2, 2, 72), ((0, 2), (1,)), 4)
    yield "(3,2) in 5, one frozen of each spin, one mode dropped", OpenPoint(open_model(2, 1, 2, 73), lowest(1), 5, dropped=1)
    yield "(4,2) in 5, two open, one virtual, two modes dropped", OpenPoint(open_model(2, 2, 1, 74), lowest(1), 6, dropped=2, equal=True)
    yield "(2,0) in 4, no closed orbital", OpenPoint(open_model(0, 2, 2, 75), lowest(0), 7)
    yield "(4,2) in 4, no virtual orbital of alpha", OpenPoint(open_model(2, 2, 0, 76), lowest(0), 8)
    yield "(2,1) in 5, one frozen of each spin, singles alone", OpenPoint(open_model(1, 1, 3, 77), lowest(1), 9)
    yield "(3,1) in 5, two open, alpha core only", OpenPoint(open_model(1, 2, 2, 78), ((0,), ()), 10)


# ---- transformations --------------------------------------------------------------------------------------
def tr_009(numbers):
    """The Lagrangian as a function of all coefficients, multipliers chosen at random, no stationarity."""
    for name, x in (("(3,1) in 5, two open, with a residual", OpenPoint(open_model(1, 2, 2, 71, F(1, 16)), lowest(1), 11)),
                    ("(3,2) in 5, one frozen, with a residual", OpenPoint(open_model(2, 1, 2, 73, F(1, 16)), lowest(1), 12))):
        r = OpenResponse(x, extra=lambda q: [F(numbers.randint(-3, 3), 4) for _ in q.pairs])
        plain = [[list(row) for row in m] for m in r.amplitude]
        for s in SPINS:
            for m, i in x.cuts(s):
                plain[s][m][i] = plain[s][i][m] = F(numbers.randint(-3, 3), 4)
        d = [combine((1, plain[s]), (1, congruent(x.turn[s], r.shift[s]))) for s in SPINS]
        g = two_electron(x.g0, [outer(x.c[s], d[s]) for s in SPINS])
        occupied = [[[F(p == q and p < x.n[s]) for q in range(x.k)] for p in range(x.k)] for s in SPINS]
        metric = symmetric(numbers, x.k, 4)  # an arbitrary multiplier of the orthonormality

        def value(common, c):
            fock, energy = hartree_fock(x.h0, x.g0, determinant([common] * 2, x.n))
            for s, w, weight in ((0, 0, 1), (1, 1, 1), (0, 1, 2)):
                if r.t[s, w]:
                    v = four_index(x.g0, x.size, (c[s], c[s], c[w], c[w]))
                    energy += weight * sum((y * v[i, a, j, b] for (i, j, a, b), y in r.t[s, w].items()), F(0))
            energy -= trace(metric, combine((1, congruent(common, x.s0)), (-1, unit(x.k))))
            return energy + sum((trace(plain[s], congruent(c[s], fock[s])) + trace(r.shift[s], congruent(common, fock[s]))
                                 for s in SPINS), F(0))

        u = [[F(numbers.randint(-2, 2), 3) for _ in range(x.k)] for _ in range(x.size)]
        move = lambda eta: combine((1, x.common), (eta, u))
        reference = slope(lambda eta: value(move(eta), [times(move(eta), x.turn[s]) for s in SPINS]))
        total = -2 * trace(u, times(x.s0, times(x.common, metric)))
        for s in SPINS:
            generalized = combine((1, r.theta[s]), (2, times(r.fock[s], times(x.c[s], combine((1, occupied[s]), (1, d[s]))))),
                                  (2, times(g[s], times(x.c[s], occupied[s]))))
            total += trace(times(u, x.turn[s]), generalized)
        check(f"TR-009 {name}: one change of the common coefficients, sum of both spins", total == reference)
        for s in SPINS:
            w = zeros(x.k, x.k)
            for space in (range(x.n[s]), range(x.n[s], x.k)):
                for p, q in itertools.product(space, space):
                    w[p][q] = F(numbers.randint(-2, 2), 3)
            turned = lambda eta: [combine((1, x.c[m]), (eta if m == s else F(0), times(x.c[m], w))) for m in SPINS]
            own = slope(lambda eta: value(x.common, turned(eta)))
            alone = combine((1, times(transposed(x.c[s]), r.theta[s])), (2, times(congruent(x.c[s], r.fock[s]), plain[s])))
            check(f"TR-009 {name}: change of the semicanonical orbitals of spin {s} alone", trace(w, alone) == own)
            if any(r.z):
                full = combine((1, alone), (2, times(congruent(x.c[s], r.fock[s]), congruent(x.turn[s], r.shift[s]))))
                check(f"TR-009 {name}: the same with the common multipliers, spin {s}", trace(w, full) != own, "control")


def own_condition(x, r, s, density):
    """Theta + 2 f D minus its transpose for one spin; the largest element inside its occupied and its virtual space."""
    half = combine((1, times(transposed(x.c[s]), r.theta[s])), (2, times(congruent(x.c[s], r.fock[s]), density)))
    return max([F(0)] + [abs(half[p][q] - half[q][p]) for p in range(x.k) for q in range(x.k) if (p < x.n[s]) == (q < x.n[s])])


def tr_010(name, x, r, numbers):
    check(f"TR-010 {name}: rotations of the semicanonical orbitals of each spin, frozen ones included",
          all(own_condition(x, r, s, r.amplitude[s]) == 0 for s in SPINS))
    coupled = [s for s in SPINS if any(any(row[x.n[s]:]) for row in (congruent(x.c[s], r.fock[s])[m] for m in x.frozen[s])) and x.active(s)]
    if coupled:
        short = OpenResponse(x, {"cut_f": F(0)})
        check(f"TR-010 {name}: multipliers of the core without the singles",
              any(own_condition(x, short, s, short.amplitude[s]) for s in coupled), "control")
    whole = r.summed()
    check(f"TR-010 {name}: the generalized matrix summed over the spins is symmetric in the common orbitals", whole == transposed(whole))
    if all(any(s in x.movers(*pair) for pair in r.pairs) for s in SPINS):
        check(f"TR-010 {name}: that of one spin is symmetric", any(m != transposed(m) for m in r.generalized), "control")
    if any(r.z):
        wrong = OpenResponse(x, extra=lambda _: [y + F(numbers.randint(1, 3), 9) for y in r.z]).summed()
        check(f"TR-010 {name}: it is symmetric for other multipliers", wrong != transposed(wrong), "control")
    traces = [sum((r.d[s][p][p] for p in range(x.k)), F(0)) for s in SPINS]
    check(f"TR-010 {name}: the trace of the relaxed correction is zero for each spin", traces == [0, 0])


def second_order(x, kappa, added=None):
    """Coefficients one and two of the energy along C exp(eta K), exact: the exponential is needed to second order.
    `added`: a fixed one-electron operator for each spin, given in the common orbitals of the point."""
    move, points = rotation(x, kappa), range(-4, 5)
    square = times(move, move)
    values = []
    for eta in points:
        turned = combine((1, unit(x.k)), (F(eta), move), (F(eta * eta, 2), square))
        energy = hartree_fock(x.h0, x.g0, determinant([times(x.common, turned)] * 2, x.n))[1]
        for s in SPINS if added else ():
            energy += sum((congruent(turned, added[s])[p][p] for p in range(x.n[s])), F(0))
        values.append(energy)
    return solve([[F(eta) ** q for q in range(9)] for eta in points], values)[1:3]


def tr_011(name, x, r, numbers):
    trial = [F(numbers.randint(-3, 3), 2) for _ in r.pairs]
    dense = [dot(row, trial) for row in r.matrix]
    kappa = dict(zip(r.pairs, trial))
    change = OpenFirstOrder(x.still(), rotation(x, kappa), [zeros(x.k, x.k)] * 2).condition_change()
    check(f"TR-011 {name}: the matrix is the derivative of the three conditions along a common rotation",
          dense == [change[pair] for pair in r.pairs])
    check(f"TR-011 {name}: product by one Fock build and commutators", dense == r.product(trial))
    check(f"TR-011 {name}: the matrix is symmetric", r.matrix == transposed(r.matrix))
    check(f"TR-011 {name}: energy to second order in the rotation", second_order(x, kappa) == [0, dot(trial, dense)])


def tr_012(numbers):
    for name, model in (("(3,1) in 5, two open", open_model(1, 2, 2, 71, F(1, 16))), ("(4,2) in 6, two open", open_model(2, 2, 2, 72, F(1, 16))),
                        ("(4,2) in 4, no virtual", open_model(2, 2, 0, 76, F(1, 16))), ("(2,0) in 4, no closed", open_model(0, 2, 2, 75, F(1, 16)))):
        x = OpenPoint(model, lowest(0), 13)
        plain = OpenResponse(x, extra=lambda q: [F(0)] * len(q.pairs), project=False)
        r = OpenResponse(x, extra=lambda q: [F(0)] * len(q.pairs))
        u, v = ([F(numbers.randint(-3, 3), 2) for _ in r.pairs] for _ in range(2))
        g = x.conditions()
        turn = commutator(rotation(x, dict(zip(r.pairs, u))), rotation(x, dict(zip(r.pairs, v))))
        predicted = sum((y * turn[a][i] for (a, i), y in g.items()), F(0))
        check(f"TR-012 {name}, at a residual: RSP-EQ-117 for the matrix with the physical Fock matrices",
              any(g.values()) and bilinear(plain.matrix, u, v) - bilinear(plain.matrix, v, u) == predicted)
        three = all(x.n[s] not in (0, x.k) for s in SPINS)
        check(f"TR-012 {name}, at a residual: that matrix is {'not ' if three else ''}symmetric",
              (plain.matrix == transposed(plain.matrix)) != three)
        check(f"TR-012 {name}, at a residual: the projected matrix is symmetric", r.matrix == transposed(r.matrix))
        away = [combine((1, f), (-1, m)) for f, m in zip(x.common_fock(), r.response_fock())]
        check(f"TR-012 {name}, at a residual: RSP-EQ-015 takes off the conditions, for closed-virtual pairs half in each spin",
              not any(x.conditions(r.response_fock()).values())
              and all(sum((abs(row[q]) for row in away[s]), F(0)) == sum((abs(y) / len(x.movers(*pair)) for pair, y in g.items()
                                                                         if q in pair and s in x.movers(*pair)), F(0))
                      for s in SPINS for q in range(x.k))
              and all(away[s][a][i] == y / len(x.movers(a, i)) for (a, i), y in g.items() for s in x.movers(a, i)))
        check(f"TR-012 {name}, at a residual: its product by one Fock build", r.product(u) == [dot(row, u) for row in r.matrix])
        first, second = second_order(x, dict(zip(r.pairs, u)))
        check(f"TR-012 {name}, at a residual: energy along the exponential, with the physical matrix",
              first == 2 * dot(u, [g[pair] for pair in r.pairs]) and second == bilinear(plain.matrix, u, u))
        check(f"TR-012 {name}, at a residual: with the operators that the projection takes off the determinant is stationary, and "
              "the projected matrix is half the second derivatives",
              second_order(x, dict(zip(r.pairs, u)), [combine((-1, a)) for a in away]) == [0, bilinear(r.matrix, u, u)])
        if three:
            half = [[(a + b) / 2 for a, b in zip(*rows)] for rows in zip(plain.matrix, transposed(plain.matrix))]
            check(f"TR-012 {name}, at a residual: the projection is the average with the transpose", half != r.matrix, "control")
            check(f"TR-012 {name}, at a residual: the second derivatives of the energy alone are those of the projected matrix",
                  second != bilinear(r.matrix, u, u), "control")


FACTORS = ("theta", "fD", "Gn", "z", "z_beta", "cut", "cut_f", "single", "y_ia", "y_ai", "y_f", "y_G")


def blind(x, r):
    """Factors of terms that are absent in a case."""
    out = expected_blind(x, r)
    singles = x.singles()
    if not any(any(t.values()) for t in singles):
        out |= {"single", "cut_f", "y_f"} if not any(any(row[x.n[s]:]) for s in SPINS for row in congruent(x.c[s], r.fock[s])[:x.n[s]]) else {"single"}
    if not any(r.amplitude[s][m][i] for s in SPINS for m, i in x.cuts(s)):
        out.add("cut")
    if not any(sum((congruent(x.c[s], r.fock[s])[m][a] * r.unrelaxed[s][a][i] for a in range(x.n[s], x.k)), F(0)) for s in SPINS for m, i in x.cuts(s)):
        out.add("cut_f")
    if not any(any(map(any, part)) for part in r.theta):
        out |= {"theta", "y_ia", "y_ai"}
    if not any(map(any, r.shift[BETA])):
        out.add("z_beta")
    return out


def tr_013(name, x, r, numbers):
    family = follow(x, numbers)
    settled = not any(family.condition_change().values()) and all(family.mo_change(s)[m][i] == 0 for s in SPINS for m, i in x.cuts(s))
    check(f"TR-013 {name}: on the reference family the three conditions hold and the cores stay uncoupled", settled)
    if x.kept < x.size:
        check(f"TR-013 {name}: the family stays in the retained space, from S C = C B", family.leaves() == 0)
    reference = family.reference_slope() + family.correlation_slope()
    check(f"TR-013 {name}: derivative of the total energy", r.slope() == reference)
    seen = [f"{key} times {factor}" for key in FACTORS for factor in (F(0), F(2), F(-1))
            if OpenResponse(x, {key: factor}).slope() == reference]
    seen += [f"{key} times {factor}" for key in ("omega", "separable", "same", "opposite", "dropped") for factor in (F(0), F(2), F(-1))
             if r.slope({key: factor}) == reference]
    absent = blind(x, r)
    seen = [y for y in seen if y.split(" times ")[0] not in absent]
    note = f"; {', '.join(sorted(absent))} without effect here" if absent else ""
    check(f"TR-013 {name}: derivative with one changed factor or sign{note}{': ' + str(seen) if seen else ''}", not seen, "control")


def tr_013_operator(numbers):
    for count in (0, 1):
        x = OpenPoint(open_model(2, 2, 2, 72), lowest(count), 14, only=("h",))
        r, family = OpenResponse(x), follow(x, numbers)
        reference = family.reference_slope() + family.correlation_slope()
        name = f"(4,2) in 6, two open, {count} frozen, one-electron operator alone"
        value = lambda d: trace(combine((1, r.p[0]), (1, r.p[1]), *((1, outer(x.c[s], d[s])) for s in SPINS)), x.h1)
        check(f"TR-013 {name}: the relaxed density gives the derivative", value(r.d) == reference)
        check(f"TR-013 {name}: the unrelaxed density gives it", value(r.unrelaxed) != reference, "control")


def tr_014():
    """RSP-EQ-118 for multipliers that do not solve their equation."""
    for name, x in (("(3,1) in 5, two open", OpenPoint(open_model(1, 2, 2, 71, F(1, 16)), lowest(0), 15)),
                    ("(4,2) in 6, two open, one frozen of each spin", OpenPoint(open_model(2, 2, 2, 72, F(1, 16)), lowest(1), 16))):
        r = OpenResponse(x, extra=lambda q: [y + F(1 + m % 3, 9) for m, y in enumerate(solve(q.matrix, q.y))])
        left = [y - w for y, w in zip(r.y, r.product(r.z))]
        rest = [combine((1, f), (-1, m)) for f, m in zip(x.common_fock(), r.response_fock())]
        filled = [[[F(p == q and p < x.n[s]) for q in range(x.k)] for p in range(x.k)] for s in SPINS]
        expected = combine(*((2, commutator(rest[s], combine((1, filled[s]), (1, r.shift[s])))) for s in SPINS))
        for (a, i), y in zip(r.pairs, left):
            expected[a][i] -= 2 * y
            expected[i][a] += 2 * y
        whole = r.summed()
        found = combine((1, whole), (-1, transposed(whole)))
        check(f"TR-014 {name}, at a residual: antisymmetric part of the summed generalized matrix", any(left) and found == expected)
        kind = [sum(p >= n for n in x.n) for p in range(x.k)]
        check(f"TR-014 {name}, at a residual: it is zero inside the classes",
              any(found[p][q] for p in range(x.k) for q in range(x.k) if kind[p] == kind[q]), "control")
        forced = OpenResponse(x, extra=lambda q: solve(OpenResponse(x, project=False, extra=lambda _: q.y).matrix,
                                                       [y - x.conditions()[pair] for pair, y in zip(q.pairs, q.y)]))
        whole = forced.summed()
        check(f"TR-014 {name}, at a residual: there are multipliers that make the pair elements symmetric",
              all(whole[a][i] == whole[i][a] for a, i in r.pairs))
        check(f"TR-014 {name}, at a residual: they solve the response equation, or make the whole matrix symmetric",
              forced.z != solve(r.matrix, r.y) and whole != transposed(whole), "control")
        check(f"TR-014 {name}, at a residual: rotations of the semicanonical orbitals still have no slope",
              all(own_condition(x, r, s, r.amplitude[s]) == 0 for s in SPINS))
    x = OpenPoint(open_model(2, 2, 2, 72, F(1, 16)), ((0, 1, 2, 3), (0, 1)), 17)
    r = OpenResponse(x)
    m5 = combine(*((1, times(p, times(f, p))) for p, f in zip(r.p, r.fock)))
    fock_slope = trace(combine((1, r.p[0]), (1, r.p[1])), x.h1) - trace(m5, x.s1)
    fock_slope += F(1, 2) * sum((trace(p, w) for p, w in zip(r.p, two_electron(x.g1, r.p))), F(0))
    check("TR-014 all occupied orbitals frozen, at a residual: the gradient is that of GRD-EQ-005",
          not any(map(any, r.d[0] + r.d[1])) and r.omega == m5 and r.slope() == fock_slope)
    check("TR-014 all frozen, at a residual: symmetrizing the whole matrix gives the same energy-weighted density", r.whole != m5, "control")
    x = OpenPoint(open_model(1, 1, 3, 77), lowest(1), 18)
    r = OpenResponse(x)
    m5 = combine(*((1, times(p, times(f, p))) for p, f in zip(r.p, r.fock)))
    check("TR-014 one frozen orbital of each spin, stationary: no double is possible", not any(any(t.values()) for t in r.t.values()))
    check("TR-014 one frozen orbital of each spin, stationary: no correlation part", r.omega != m5 and any(map(any, r.d[ALPHA])), "control")


def tr_015(name, x, r, numbers):
    kappa = {pair: F(numbers.randint(-3, 3), 2) for pair in r.pairs}
    family = follow(x.still(), numbers, kappa)
    change = family.condition_change()
    raw = family.reference_slope() + family.correlation_slope()
    part = sum((y * change[pair] for pair, y in zip(r.pairs, r.z)), F(0))
    check(f"TR-015 {name}: energy of the determinant has no first-order change", family.reference_slope() == 0)
    check(f"TR-015 {name}: corrected energy RSP-EQ-019 has none either", raw + 2 * part == 0)
    if any(r.z):
        check(f"TR-015 {name}: the second-order energy has none", raw != 0, "control")
        other = sum(((y + F(1, 8)) * change[pair] for pair, y in zip(r.pairs, r.z)), F(0))
        check(f"TR-015 {name}: a multiplier with an error leaves the first order zero", raw + 2 * other != 0, "control")
    singles = x.singles()
    if any(any(t.values()) for t in singles):
        f = [congruent(x.c[s], r.fock[s]) for s in SPINS]
        wrong = 2 * sum((r.d[s][a][i] * f[s][a][i] for s in SPINS for a, i in x.rotations(s)), F(0))
        double = 2 * sum((f[s][i][a] * y for s in SPINS for (i, a), y in singles[s].items()), F(0))
        check(f"TR-015 {name}: with all of D in place of z the correction of a stationary determinant is twice the singles energy",
              wrong == double != 0)


def tr_016_sides(x, one):
    """Closed shell: the commutator of RSP-EQ-120 summed over the spins, and the right-hand side of RSP-EQ-006 for the
    density D' of the ROHF equations, assembled from one spin-summed density. Both in the common orbitals."""
    whole = combine(*((1, back(x.turn[s], commutator(congruent(x.c[s], one.fock[s]), one.amplitude[s]))) for s in SPINS))
    d = combine(*((1, outer(x.c[s], one.amplitude[s])) for s in SPINS))
    g = congruent(x.common, two_electron(x.g0, [combine((F(1, 2), d))] * 2)[ALPHA])  # J[d] - K[d] / 2
    theta = back(x.turn[ALPHA], times(transposed(x.c[ALPHA]), combine(*((1, m) for m in one.theta))))
    return whole, [F(1, 2) * (theta[i][a] - theta[a][i]) - 2 * g[a][i] for a, i in one.pairs]


def half_of_closed_form(x, one):
    """z of RSP-EQ-006 for each pair, taken from the canonical to the common orbitals, times one half."""
    z = zeros(x.k, x.k)
    for (a, i), y in zip(x.rotations(ALPHA), closed_form(x)[3]):
        z[a][i] = y
    z = back(x.turn[ALPHA], z)
    return [F(1, 2) * z[a][i] for a, i in one.pairs]


def tr_016(numbers):
    off = {"single": F(0), "cut_f": F(0), "y_f": F(0)}
    for count in (0, 1):
        differences = []
        for residual in (F(0), F(1, 16), F(1, 2 ** 20), F(1, 2 ** 21)):
            x = OpenPoint(closed_shell(2, 2, 21, residual), lowest(count), 19)
            one, two = OpenResponse(x), Response(x)
            same = one.d_ao == two.d_ao and one.omega == two.omega and one.big == two.big
            name = f"TR-016 closed shell, {count} frozen, residual {residual}"
            if not residual:
                check(f"{name}: densities of the ROHF equations equal those of RHF and UHF", same)
                check(f"{name}: the multipliers are half of those of RSP-EQ-006 in the same orbitals", one.z == half_of_closed_form(x, one))
                whole, closed = tr_016_sides(x, one)
                check(f"{name}: the right-hand sides are equal, the virtual-closed block of the commutator is zero",
                      one.y == closed and not any(whole[r][p] for r, p in one.pairs))
                if count:
                    check(f"{name}: the whole commutator is zero", any(map(any, whole)), "control")
                continue
            bare = OpenResponse(x, off)
            check(f"{name}: they are equal without singles and without the commutator in the right-hand side",
                  bare.d_ao == two.d_ao and bare.omega == two.omega and bare.big == two.big)
            check(f"{name}: they are equal", not same, "control")
            whole, closed = tr_016_sides(x, one)
            check(f"{name}: RSP-EQ-120, right-hand side against RSP-EQ-006 at the same density",
                  [a - b for a, b in zip(one.y, closed)] == [-whole[r][p] for r, p in one.pairs])
            check(f"{name}: half of the closed-shell multipliers solve the equation", one.z != half_of_closed_form(x, one), "control")
            without = OpenResponse(x, {"single": F(0), "cut_f": F(0)})
            differences.append((one.slope() - two.slope(), one.slope() - without.slope()))
        (_, _), (a1, b1), (a2, b2) = differences
        check(f"TR-016 closed shell, {count} frozen: derivatives of the two sets of equations differ in first order",
              a2 != 0 and abs(a1 / a2 - 2) < F(1, 100), "order")
        check(f"TR-016 closed shell, {count} frozen: the singles alone act in second order", b2 != 0 and abs(b1 / b2 - 4) < F(1, 100), "order")


def tr_017():
    """One electron in a pi level: closed sigma, open x, empty y and sigma'."""
    source, _ = axial(61, coupled=True)
    x = OpenPoint.__new__(OpenPoint)
    x.__dict__.update(source.__dict__)
    x.known, x.turn, x.common = {}, [unit(4), unit(4)], unit(4)
    name = "TR-017 axial determinant"
    f = x.common_fock()
    inside = all(f[s][p][q] == 0 for s in SPINS for p, q in itertools.permutations(range(4), 2) if (p < x.n[s]) == (q < x.n[s]))
    check(f"{name}: stationary, semicanonical, with singles", inside and not any(x.conditions().values()) and any(any(t.values()) for t in x.singles()))
    turn = [[F(1), F(0), F(0), F(0)], [F(0), F(3, 5), F(-4, 5), F(0)], [F(0), F(4, 5), F(3, 5), F(0)], [F(0), F(0), F(0), F(1)]]
    check(f"{name}: h, the integrals and their derivatives are invariant under a rotation about the axis",
          all(congruent(turn, h) == h for h in (x.h0, x.h1)) and all(four_index(g, 4, (turn,) * 4) == g for g in (x.g0, x.g1)))
    probe = OpenResponse(x, extra=lambda q: [F(0)] * len(q.pairs))
    place = probe.pairs.index((2, 1))
    null = [F(q == place) for q in range(len(probe.pairs))]
    check(f"{name}: turning the open orbital about the axis is a null vector", not any(probe.product(null)))
    check(f"{name}: the right-hand side has no component on it", probe.y[place] == 0 and any(probe.y))
    rest = [q for q in range(len(null)) if q != place]
    base = [F(0)] * len(null)
    for q, y in zip(rest, solve([[probe.matrix[p][q] for q in rest] for p in rest], [probe.y[q] for q in rest])):
        base[q] = y
    found = [OpenResponse(x, extra=lambda _, m=m: [y + m * l for y, l in zip(base, null)]) for m in (F(0), F(3, 2))]
    check(f"{name}: two solutions, both with a symmetric summed matrix", all(r.summed() == transposed(r.summed()) for r in found))
    check(f"{name}: one derivative along a path that keeps the axis", found[0].slope() == found[1].slope())
    check(f"{name}: one relaxed density", found[0].d_ao != found[1].d_ao, "control")
    y = x.still()
    y.h1 = zeros(4, 4)
    y.h1[1][2] = y.h1[2][1] = F(1)
    values = [OpenResponse(y, extra=lambda _, m=m: [z + m * l for z, l in zip(base, null)]).slope() for m in (F(0), F(3, 2))]
    check(f"{name}, operator that couples the two orbitals: one value for all solutions", values[1] != values[0], "control")
    check(f"{name}, operator that couples the two orbitals: change by twice the projection, 1", values[1] - values[0] == 2 * F(3, 2))


def main(part):
    numbers = random.Random(23)
    for name, x in cases() if part != "residual" else ():
        slope_part = "derivative-six" if x.k == 6 else "derivative"
        if part not in ("all", "response", slope_part):
            continue
        r = OpenResponse(x)
        stationary = not any(x.conditions().values())
        check(f"{name}: stationary, some amplitude is present", stationary and any(any(t.values()) for t in [*r.t.values(), *x.singles()]))
        lowest_first = all(x.e[s][m] < x.e[s][i] for s in SPINS for m, i in x.cuts(s))
        check(f"{name}: the frozen levels are {'' if lowest_first else 'not '}the lowest of their spin", lowest_first != ("not the lowest" in name))
        if part in ("all", "response"):
            tr_010(name, x, r, numbers)
            tr_011(name, x, r, numbers)
            tr_015(name, x, r, numbers)
        if part in ("all", slope_part):
            tr_013(name, x, r, numbers)
    if part in ("all", "derivative-six"):
        tr_013_operator(numbers)
    if part in ("all", "residual"):
        tr_009(numbers)
        tr_012(numbers)
        tr_014()
        tr_016(numbers)
        tr_017()
    if FAILURES:
        print(f"{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["response"], ["residual"], ["derivative"], ["derivative-six"]):
        raise SystemExit(__doc__)
    raise SystemExit(main(*(sys.argv[1:] or ["all"])))
