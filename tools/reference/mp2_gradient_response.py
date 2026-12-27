"""Part B of the independent verifier, mp2-gradient-oracle.py: the orbital response of RHF and UHF.

docs/verification/mp2-gradients.md, "Independent verifier, part B"; quantities of
docs/formulation/gradients/orbital-response.md. Written before the production code of this part. It
imports nothing from MahoQC but mp2_gradient_densities.py beside it: the numbers, matrices, integrals
and the iteration of part A, and both of its ways to D(0) and Theta. For the response itself there are
two ways again:

  Varied    values of the energy functional RSP-EQ-101 for changed coefficients. It is a polynomial of
            degree four along each change, so that four values give its slope at zero. D_mi and y follow
            from slopes along rotations, X from one change for EVERY coefficient, dropped modes
            included, A from second derivatives of the Hartree-Fock energy: <0|exp(-K) H exp(K)|0> with
            operators on determinants in exact models, the second order of C exp(k) n exp(-k) C^T
            otherwise. N_A by elimination, the signs of the eigenvalues from pivots.
  Rotated   the conditions of the derivation (X - X^T = 0) for all spin orbitals together, with
            antisymmetric integrals, in orbitals turned at random inside the frozen, the active and the
            virtual space of each spin, where f is not diagonal; everything turned back. N_A and the
            signs from eigenvectors.

They share the integrals, S, orbitals, D(0) and Theta of a model, the lists of columns, Fock matrices
for F itself, elimination, and the definitions RSP-EQ-007 of Omega and RSP-EQ-008 of M. y and D_mi of a
determinant that is not stationary are defined with the levels alone (RSP-EQ-111); Varied takes f_ia
away with a fixed operator, Rotated leaves the block out. X, Omega and M have the physical f.

21 exact models over nonorthogonal functions, fractions; 7 numerical models with 200 digits: the five
RHF and UHF ones of part A, unchanged, and two solutions that are no minimum. Checks of a run, exit
status 1 if one fails: both ways agree to 180 digits in every number; A = A^T, A z = y, RSP-EQ-111 for
every element, the table of blocks of Omega, M along every dropped mode, the smallest eigenvalue by
counting; the closed shell as RHF and as UHF; two pairs of inputs with the same f and another F; the
purpose of each model; no levels that are nearly equal; the repetition with 240 digits; every scale as it
is written against a second derivation by whole matrices; the formulas in the order of the design with 24
and 53 bits against the budgets, and the change of their results with z against its factors; the start of
the scales against those of part A.

Format of modules/response_gradient/tests/data/response.json. As in mp2_gradient_densities.py: names,
numbers as strings, fractions in exact models and in every input, otherwise 200 significant digits, a
matrix as a list of COLUMNS, indices from 0, hartree. Besides, a TRIANGLE is one list a_00, a_10, a_11,
a_20, ... of a symmetric matrix by rows p >= q, and the triangle of an antisymmetric one has p > q.

  format, version, digits, repeated_digits, generator
  models[]:
    name ... overlap_modes   as in part A
    spins[]            one entry `both` for RHF, otherwise `alpha`, `beta`:
      occupied, frozen, levels, orbitals     as in part A
      coupling         f_ia: one row for each occupied i, a from the first virtual column. Inside the
                       spaces f is diagonal and holds the levels
      density, fock    triangles over functions: P and F of ONE spin, also for RHF
      correction       triangle, D(0) over the orbitals; theta: columns with a row for each function
      core_multipliers [m, i, D_mi], m frozen, i active
      relaxed          triangle, C D C^T over functions
      asymmetry        triangle p > q of X - X^T over the orbitals; null if stationary, then zero
                       For RHF D(0), Theta, D_mi, D and X - X^T are SUMS over the spins
    energies           reference (without nuclear repulsion), doubles, residual_correction 2 sum z f,
                       corrected: E_rc, the sum of the three
    response           the unknowns: alpha before beta, i outer over ALL occupied columns, a fastest.
                       For RHF one set, the equation RSP-EQ-006 of the sum over the spins
      right_hand_side, solution      y, z
      matrix           triangle, A; these and `product` are strings, `vector` holds JSON integers
      negative_eigenvalues           their number; exact in exact models
      smallest_eigenvalue            smallest magnitude, a decimal in every model; null without unknowns
      inverse_norm     N_A, the largest sum of magnitudes in a row of the inverse; 0 without unknowns
      vector, product  integers v and A v
    energy_weighted    triangle, Omega over functions, reference included. Its correlation part is
                       Omega - sum P F P
    truncation         columns, M over functions, reference included; also without a dropped mode. Its
                       correlation part is M - 2 sum F P
    scales             of "Budgets of part B", below; rounded to six digits, what is below 10^-30 is 0

Scales. The verifier propagates everything that follows from the numbers of the model and the rounding
unit alone; what needs a run, sigma = max |y - A z^| and max |z^|, is left to the test. The rules are
those of the plan, in the order: P = C_occ C_occ^T; F; C^T Theta; D_mi; C D C^T; G over functions, then
C^T G C; X = Theta + 2 (F C) D + 2 G C n; C^T X; C (X + X^T) C^T; P F P; X C^T; F P. A column of A is this
product for a unit vector. A plain factor 2, 1/2 or 1/4 is no rounded number. h counts as an integral, but M is
the largest of L and the two-electron integrals, as in part A. A product of two amplitudes, or of an amplitude and
an integral, exists only if every amplitude in it does: none with equal spins and i = j or a = b.
  binary32, wider      for e = 2^-23, and for e = 2^-52 and every smaller e. In units of e: the budget is e
                       times the number. A scale divided by e falls with e; from 2^-52 to 2^-511 by less than
                       3 10^-9 of itself here, and no written digit changes. null, like
                       `solution`, if there is no gap, and in binary32 if a divisor is not usable
    core_multipliers, right_hand_side        in the order of the values, alpha before beta; max of the
                       second is max delta y
    matrix_norm        the norm |delta A|_inf. Its columns are the scales of A v for unit vectors, whose
                       elements 1 round in a product like any other number
    product            for A v
    residual           largest scale of y - A z for exact data, rounding alone: s_z against sigma. At the z
                       of the fixture; for the z^ of a run without success the test forms it itself
    relaxed, energy_weighted, energy_weighted_correlation, truncation, truncation_correlation,
    residual_correction, asymmetry           with z held fixed. `relaxed` and `asymmetry` are lists with one
                       entry for each set, for RHF too
  solution             the same members from `relaxed` on, factors of delta z (asymmetry: of the change of
                       z, through RSP-EQ-111)
  reference            triangle, 64 K sum |P||F||P| in units of e: Omega without a correlation part
The test forms delta z = N_A (sigma + e max(right_hand_side) + e matrix_norm max |z^|), and the budget
e x + delta z w of each element, for X - X^T with 2 sigma added in the elements between occupied and
virtual orbitals. Where there is no gap the correlation quantities are exactly zero.
"""

import itertools
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

from mp2_gradient_densities import (
    DIGITS, NAMES, REPEATED, SPINS, Exact, Fault, General, Model, Numbers, Results, add_to, along_changes,
    agree, by_column, columns, combine, copy, coulomb, density, eigen, exchange, finish, flip, focks, frame, full, general,
    groups, inner, iterate, key_of, keys, layout, lower, make, mpf, mpmath, number, numerical_models, peak, precision, real, reals,
    relations, repeated, require, solve, times, triangle, turned_real, unit, upper, zeros)
from mp2_gradient_densities import scales as densities_scales

VERSION = 1
FORMAT = "mahoqc-response-reference"


# ---- exact models over nonorthogonal functions -----------------------------------------------
# The functions are chi = phi W with W = diag(sqrt s) U^T. phi are orthonormal; they are the modes
# of S = U s U^T themselves, the retained ones first. Determinant, integrals and couplings are
# chosen over phi with small denominators and carried to chi, so that the results stay short enough.
def modes_of(k):
    """A rational orthogonal matrix without zeros in most places: reflections with |v|^2 = 4."""
    if k < 4:
        out = [[F(3, 5), F(4, 5)], [F(-4, 5), F(3, 5)]]
        return out if k == 2 else [[F((p == q) * 3 - 2, 3) for q in range(3)] for p in range(3)]
    out = [[F(x) for x in row] for row in unit(k)]
    for at in range(k - 3):
        v = [int(at <= p < at + 4) for p in range(k)]
        out = times(out, [[F(int(p == q)) - F(v[p] * v[q], 2) for q in range(k)] for p in range(k)])
    return out


def rotated(c, *planes):
    """Columns p, q turned by an angle with cosine 3/5, 4/5 or 24/25."""
    c = [list(row) for row in c]
    for p, q, cosine in planes:
        x, y = {3: (F(3, 5), F(4, 5)), 4: (F(4, 5), F(3, 5)), 24: (F(24, 25), F(7, 25))}[cosine]
        for row in c:
            row[p], row[q] = x * row[p] - y * row[q], y * row[p] + x * row[q]
    return c


def fitted(unique, difference, target):
    """Integrals over phi with exchange matrix `target` for the density `difference`, whose first row
    and column are those of the unit matrix: phi_0 is occupied by alpha alone. Each element (p, q) is
    then fixed by the one integral (p 0|q 0), in the order below. One h serves both spins."""
    size, out = len(target), dict(unique)
    require(all(difference[p][0] == int(p == 0) for p in range(size)), "the first function is alpha's alone")
    lines = [(p, q) for p in range(size) for q in range(p + 1)]
    for p, q in sorted(lines, key=lambda x: (x[0] == 0, x[1] == 0)):
        rest = sum(difference[r][s] * out[key_of(p, r, q, s)] for r in range(size) for s in range(size) if r or s)
        out[key_of(p, 0, q, 0)] = target[p][q] - rest
    return out


def given(name, method, note, seed, n, frozen, levels, planes, kept, dropped=(), coupled=False, outside=0):
    """An exact model. levels and planes for each spin: the diagonal of f, and the turns that make the
    orbitals from phi. coupled: f_ia is not zero. outside: another coupling of kept and dropped modes."""
    size, numbers = len(kept), Numbers(f"response/{seed}")
    own, operators = [], []
    for s in SPINS:
        order = list(range(size))
        if s and n[0] > n[1]:  # phi_0 is empty for beta
            order = order[1 : n[1] + 1] + [0] + order[n[1] + 1 :]
        start = [[F(int(p == q)) for q in order] for p in range(size)]
        own.append(rotated(start, *planes[s]))
        f = [[F(levels[s][p]) if p == q else F(0) for q in range(size)] for p in range(size)]
        for i, a in itertools.product(range(n[s]), range(n[s], size)):
            f[i][a] = f[a][i] = (numbers.part(3, 4) or F(1, 4)) if coupled else F(0)
        operators.append(times(own[s], f, flip(own[s])))
    if n[0] == n[1]:  # a closed shell, also for UHF
        own[1], operators[1] = own[0], operators[0]
    return over_functions(name, method, note, seed, numbers, n, frozen, levels, own, operators, kept, dropped, coupled, outside)


def over_functions(name, method, note, seed, numbers, n, frozen, levels, own, operators, kept, dropped, coupled, outside=0):
    """The model over chi from the orbitals `own` and the Fock matrices `operators` of each spin over the kept phi."""
    size, k = len(kept), len(kept) + len(dropped)
    unique = {key: numbers.part(4, 8) for key in keys(k)}
    pad = lambda a: [row + [F(0)] * (k - size) for row in a] + [[F(0)] * k for _ in range(k - size)]
    densities = [density(own[s], n[s]) if n[s] else [[F(0)] * size for _ in range(size)] for s in SPINS]
    difference = combine(*densities, 1, -1)
    if peak(difference):
        unique = fitted(unique, difference, combine(operators[1], operators[0], 1, -1))
    field = focks([[F(0)] * k for _ in range(k)], full(unique, k), [pad(d) for d in densities])
    h = combine(pad(operators[0]), field[0], 1, -1)
    for p in range(k):
        for d in range(size, k):
            h[p][d] = h[d][p] = F(3) if p == d else numbers.part(9, 2) + outside * numbers.part(9, 2)
    for p, q in itertools.product(range(size), repeat=2):
        require(h[p][q] == operators[1][p][q] - field[1][p][q], f"{name}: one h for both spins")
    # to the functions chi
    turn, values = modes_of(k), [F(x) for x in (*kept, *dropped)]
    roots = [F(math.isqrt(x.numerator), math.isqrt(x.denominator)) for x in values]
    require(all(x * x == y for x, y in zip(roots, values)), "eigenvalues of S that are squares")
    w = [[r * x for x in column] for r, column in zip(roots, flip(turn))]
    back = [[x / r for x, r in zip(row, roots)] for row in turn]
    table = full(unique, k)
    for _ in range(4):  # one index at a time, each new one goes to the end
        table = [[[[sum(table[p][q][r][s] * w[p][mu] for p in range(k)) for mu in range(k)] for s in range(k)] for r in range(k)] for q in range(k)]
    chosen = lambda part: [[row[p] for p in part] for row in turn]
    return Model(name, method, note, n, frozen, times(flip(w), h, w), {key: table[key[0]][key[1]][key[2]][key[3]] for key in keys(k)},
                 times(flip(w), w), seed=seed, stationary=not coupled, cutoff=F(1, 1000),
                 orbitals=[times(back, c + [[F(0)] * size for _ in range(k - size)]) for c in own],
                 levels=[[F(x) for x in row] for row in levels],
                 modes={"kept": (values[:size], chosen(range(size))), "dropped": (values[size:], chosen(range(size, k)))})


def exact_models():
    """name -> maker. The frozen orbitals have the lowest levels, but are not the first columns."""
    five = [-4, -12, -8, 2, 3], [-6, -3, 1, 6, 8]
    turns = [(0, 1, 3)], [(0, 3, 24), (1, 4, 24)]  # occupied with virtual columns for beta: general position
    four, small = [-6, -4, 2, 3], [[(0, 1, 3), (2, 3, 4)], []]
    well, drop = (1, F(9, 4), F(1, 4), 4, F(9, 16)), (F(1, 10000),)
    closed, core = [-4, -1, F(1, 2), 2], [-4, -9, -5, 2, 3]
    pair, triple = [[(0, 1, 3), (2, 3, 4)]] * 2, [[(0, 2, 3), (3, 4, 4)]] * 2
    makers = [
        ("rhf-2-2", "rhf", "(2,2), stationary; the determinant of uhf-closed", 162, (2, 2), ((), ()), [closed] * 2, pair, well[:4]),
        ("uhf-closed", "uhf", "the determinant of rhf-2-2 as UHF", 162, (2, 2), ((), ()), [closed] * 2, pair, well[:4]),
        ("rhf-core", "rhf", "(3,3), one frozen orbital, not the first column", 2, (3, 3), ((1,), (1,)), [core] * 2, triple, well),
        ("rhf-residual", "rhf", "(3,3), f_ia not zero, one frozen; the determinant of uhf-closed-residual", 3, (3, 3), ((1,), (1,)),
         [core] * 2, triple, well, (), True),
        ("uhf-closed-residual", "uhf", "the determinant of rhf-residual as UHF", 3, (3, 3), ((1,), (1,)), [core] * 2, triple, well, (), True),
        ("rhf-dropped", "rhf", "(2,2), one frozen, one dropped mode", 4, (2, 2), ((0,), (0,)), [closed] * 2, pair, well[:4], drop),
        ("rhf-dropped-other-fock", "rhf", "rhf-dropped with another coupling of the kept and the dropped modes: same f, other F", 4, (2, 2),
         ((0,), (0,)), [closed] * 2, pair, well[:4], drop, False, 1),
        ("rhf-indefinite", "rhf", "(2,2), stationary, no minimum", 21, (2, 2), ((), ()), [[-4, -1, F(-1, 2), 3]] * 2, pair, well[:4]),
        ("rhf-all-frozen", "rhf", "(1,1), every electron frozen", 6, (1, 1), ((0,), (0,)), [[-5, 1, 3]] * 2, [[(1, 2, 3)]] * 2, well[:3]),
        ("uhf-3-2", "uhf", "(3,2), stationary, nothing frozen", 99, (3, 2), ((), ()), five, turns, well),
        ("uhf-3-2-core", "uhf", "(3,2), one frozen orbital of each spin, different columns", 99, (3, 2), ((2,), (1,)),
         ([-4, -8, -12, 2, 3], [-3, -6, 1, 8, 6]), turns, well),
        ("uhf-unequal-cores", "uhf", "(3,2), one alpha orbital frozen, no beta orbital", 24, (3, 2), ((1,), ()), five, turns, well),
        ("uhf-residual", "uhf", "(3,2), every f_ia not zero, one frozen orbital of each spin", 84, (3, 2), ((1,), (0,)), five, turns, well, (), True),
        ("uhf-no-beta", "uhf", "(2,0), no beta electron", 18, (2, 0), ((), ()), (four, [1, 2, 3, 5]), small, well[:4]),
        ("uhf-beta-frozen", "uhf", "(3,2), every beta orbital frozen", 27, (3, 2), ((), (0, 1)), five, turns, well),
        ("uhf-no-alpha-virtual", "uhf", "(4,2) in four orbitals, alpha without unknowns", 13, (4, 2), ((), ()),
         ([-6, -4, -3, -2], [-5, -3, 1, 2]), [[(0, 1, 3)], [(0, 3, 3)]], well[:4]),
        ("uhf-no-virtual", "uhf", "(2,2) in two orbitals, no unknowns", 14, (2, 2), ((), ()), [[-3, -2]] * 2, [[(0, 1, 3)]] * 2, well[:2]),
        ("uhf-all-frozen", "uhf", "(2,1), every electron frozen", 15, (2, 1), ((0, 1), (0,)), ([-9, -4, 2], [-5, 1, 6]), [[(0, 1, 3)], [(0, 2, 24)]],
         well[:3]),
        ("uhf-dropped", "uhf", "(2,1), f_ia not zero, one alpha orbital frozen, one dropped mode", 86,
         (2, 1), ((0,), ()), ([-9, -4, 2, 3], [-5, 1, 6, 8]),
         [[(0, 1, 3)], [(0, 2, 24), (1, 3, 4)]], well[:4], drop, True),
        ("uhf-dropped-other-fock", "uhf", "uhf-dropped with another coupling of the kept and the dropped modes: same f, other F", 86, (2, 1),
         ((0,), ()), ([-9, -4, 2, 3], [-5, 1, 6, 8]), [[(0, 1, 3)], [(0, 2, 24), (1, 3, 4)]], well[:4], drop, True, 1),
        ("uhf-indefinite", "uhf", "(2,1), stationary, no minimum", 63, (2, 1), ((), ()), ([-4, -1, 1, 3], [-2, 0, 1, 4]),
         [[(0, 1, 3)], [(0, 2, 24), (1, 3, 4)]], well[:4]),
    ]
    return {maker[0]: (given, *maker) for maker in makers}


# What the models are for: sizes of the groups of equal levels, A with negative eigenvalues, D(0) = 0.
EQUAL = {"scf-rhf-degenerate": [2, 2], "scf-uhf-degenerate": [2, 2, 2, 2]}
INDEFINITE = {"scf-uhf-dropped", "uhf-closed", "rhf-indefinite", "uhf-indefinite", "scf-rhf-indefinite", "scf-uhf-indefinite"}
EMPTY = {"rhf-all-frozen", "uhf-all-frozen", "uhf-no-virtual"}


# ---- results ----------------------------------------------------------------------------------
def unknowns(m):
    """The rotations of the response equation, alpha before beta, occupied i outer, virtual a fastest;
    every occupied i, frozen ones too. Each is a list of (spin, i, a) that turn together: both spins
    for RHF, one otherwise."""
    sets = [(0, 1)] if m.paired() else [(0,), (1,)]
    return [[(s, i, a) for s in spins] for spins in sets for i in range(m.n[spins[0]]) for a in range(m.n[spins[0]], m.kr)]


def core_pairs(m, s):
    return [(p, i) for p in m.frozen[s] for i in m.active(s)[0]]


class Response:
    """The results of a way for a model. For RHF everything is summed over the spins and there is one
    set, `sets` = 1; otherwise two. density, fock: of each spin; matrices over functions."""

    def __init__(self, m):
        self.sets = 1 if m.paired() else 2
        self.core, self.y, self.matrix, self.z = [], [], [], []
        self.density, self.fock, self.coupling = [], [], []
        self.relaxed, self.asymmetry = [], []
        self.omega = self.truncation = self.shift = None
        self.negative = self.inverse_norm = self.smallest = None

    def total(self, blocks):
        """Matrices of both spins -> those of the sets."""
        return [combine(*blocks)] if self.sets == 1 else blocks

    def values(self):
        """Every number with a label."""
        yield "the energy correction", self.shift
        yield "the largest row sum of the inverse", self.inverse_norm
        for name in ("y", "z"):
            for j, x in enumerate(getattr(self, name)):
                yield f"{name} {j}", x
        for s, core in enumerate(self.core):
            for pair, x in core.items():
                yield f"core multiplier {s} {pair}", x
        tables = {"A": [self.matrix], "Omega": [self.omega], "M": [self.truncation], "P": self.density, "F": self.fock,
                  "f_ia": self.coupling, "D over functions": self.relaxed, "X - X^T": self.asymmetry}
        for name, blocks in tables.items():
            for s, block in enumerate(blocks):
                for p, row in enumerate(block):
                    for q, x in enumerate(row):
                        yield f"{name} {s} {p} {q}", x


def couplings(m, f):
    return [[row[m.n[s] :] for row in f[s][: m.n[s]]] for s in range(1 if m.paired() else 2)]


def inertia(a, shift=0):
    """The number of eigenvalues below `shift`, from the signs of the pivots of a symmetric elimination."""
    a = [[x - shift * (p == q) for q, x in enumerate(row)] for p, row in enumerate(a)]
    below = 0
    for j in range(len(a)):
        require(a[j][j] != 0, "a zero pivot")
        below += a[j][j] < 0
        for i in range(j + 1, len(a)):
            if a[i][j]:
                x = a[i][j] / a[j][j]
                a[i] = [p - x * q for p, q in zip(a[i], a[j])]
    return below


# ---- first way: changes of the energy functional itself ------------------------------------------
class Varied:
    """Multipliers and the generalized matrix from the functional of RSP-EQ-101 and its values for
    changed coefficients. As a function of one coefficient, or along C -> C + s C kappa, it is a
    polynomial of degree four in s, whose slope at 0 follows exactly from s = -2, -1, 1, 2. The
    Fock matrix is formed again from the changed orbitals each time. No equation RSP-EQ-002 to 006.
    At a determinant that is not stationary y and D_mi are those of the Lagrangian in which a fixed
    one-electron operator of each spin takes f_ia away, so that the levels alone remain; X, Omega
    and M are made with the physical f."""

    def __init__(self, m, r, exact=None):
        self.m, self.r, k = m, r, m.k
        cast = (lambda a: a) if m.digits is None else reals
        self.one = F(1) if m.digits is None else mpf(1)
        self.h, metric, self.c = cast(m.h), cast(m.overlap), [cast(c) for c in m.orbitals]
        self.g = full(m.unique, k, (lambda x: x) if m.digits is None else real)
        densities = self.densities(self.c)
        fs = focks(self.h, self.g, densities)
        f = [times(flip(c), x, c) for c, x in zip(self.c, fs)]
        take = []
        for s in SPINS:
            off = [[-x if (p < m.n[s]) != (q < m.n[s]) else 0 for q, x in enumerate(row)] for p, row in enumerate(f[s])]
            side = times(metric, self.c[s])
            take.append(None if m.stationary else times(side, off, flip(side)))
        out = self.out = Response(m)
        out.density, out.fock, out.coupling = densities[: out.sets], fs[: out.sets], couplings(m, f)
        directions, share = unknowns(m), 3 - out.sets
        theta = [times(flip(c), t) for c, t in zip(self.c, r.theta)]
        d = [[list(row) for row in x] for x in r.correction]
        for s in SPINS:
            pairs = core_pairs(m, s)
            slopes = lambda blocks: [self.slope(self.turn([(s, i, p)]), blocks, take) for p, i in pairs]
            jumps = [theta[s][p][i] - theta[s][i][p] for p, i in pairs]
            start = [x + y for x, y in zip(jumps, slopes(d))]
            rows = []
            for p, i in pairs:
                one = [zeros(m.kr, m.kr) for _ in SPINS]
                one[s][p][i] = one[s][i][p] = 1
                rows.append(slopes(one))
            for (p, i), x in zip(pairs, solve(flip(rows), [-x for x in start]) if pairs else ()):
                d[s][p][i] = d[s][i][p] = x
        for s in range(out.sets):
            out.core.append({(p, i): d[s][p][i] * share for p, i in core_pairs(m, s)})
        unrelaxed = d
        for u in directions:
            jump = sum(theta[s][a][i] - theta[s][i][a] for s, i, a in u)
            out.y.append(-self.one * (jump + self.slope(self.turn(u), d, take)) / 2)
        curvature = self.determinants(exact, directions) if exact else self.expansion(f, directions)
        out.matrix = [[x / (2 * share) for x in row] for row in curvature]
        out.z = solve(out.matrix, out.y) if directions else []
        d = [[list(row) for row in x] for x in d]
        for u, x in zip(directions, out.z):
            for s, i, a in u:
                d[s][i][a] = d[s][a][i] = x / share
        self.d = d
        out.shift = self.functional(self.c, d)[1] - self.functional(self.c, unrelaxed)[1]
        self.weights(densities, fs)
        self.solution()

    def densities(self, c):
        return [density(c[s], self.m.n[s]) for s in SPINS]

    def functional(self, c, d, take=(None, None)):
        """E_HF and sum D_PQ f_PQ for any coefficients, D kept."""
        ds = self.densities(c)
        fs = focks(self.h, self.g, ds)
        first, second = 0, 0
        for s in SPINS:
            carried = times(c[s], d[s], flip(c[s]))
            for p, q in itertools.product(range(self.m.k), repeat=2):
                first += ds[s][p][q] * (self.h[p][q] + fs[s][p][q])
                second += carried[p][q] * (fs[s][p][q] + (take[s][p][q] if take[s] else 0))
        return first / 2, second

    def moved(self, change, step):
        return [combine(c, x, 1, step) if x else c for c, x in zip(self.c, change)]

    def slopes(self, change, d, take=(None, None)):
        """The slopes of both functionals along C + s change; exact for the degree four."""
        at = {s: self.functional(self.moved(change, s), d, take) for s in (-2, -1, 1, 2)}
        return [self.one * (8 * (at[1][j] - at[-1][j]) - (at[2][j] - at[-2][j])) / 12 for j in (0, 1)]

    def slope(self, change, d, take):
        return self.slopes(change, d, take)[1]

    def turn(self, places):
        """d chi_i = chi_a, d chi_a = -chi_i for the pairs (spin, i, a)."""
        out = [None, None]
        for s, i, a in places:
            out[s] = zeros(self.m.k, self.m.kr)
            for new, old in zip(out[s], self.c[s]):
                new[i], new[a] = old[a], -old[i]
        return out

    def expansion(self, f, directions):
        """Second derivatives of E_HF along pairs of rotations from the density C exp(k) n exp(-k) C^T
        to second order; E_HF is quadratic in the densities."""
        m, first, kappas = self.m, [], []
        for u in directions:
            kappa = [zeros(m.kr, m.kr) for _ in SPINS]
            for s, i, a in u:
                kappa[s][a][i], kappa[s][i][a] = 1, -1
            kappas.append(kappa)
        n = [[[int(p == q and p < m.n[s]) for q in range(m.kr)] for p in range(m.kr)] for s in SPINS]
        for kappa in kappas:
            first.append([times(self.c[s], combine(times(kappa[s], n[s]), times(n[s], kappa[s]), 1, -1), flip(self.c[s])) for s in SPINS])
        fields = [focks(zeros(m.k, m.k), self.g, x) for x in first]
        out = zeros(len(directions), len(directions))
        for u, v in itertools.product(range(len(directions)), repeat=2):
            total = 0
            for s in SPINS:
                total += sum(x * y for a, b in zip(first[u][s], fields[v][s]) for x, y in zip(a, b))
                a, b = kappas[u][s], kappas[v][s]
                both = combine(times(a, b), times(b, a))
                second = combine(combine(times(both, n[s]), times(n[s], both)), combine(times(a, n[s], b), times(b, n[s], a)), 1, -2)
                total += sum(x * y for p, q in zip(second, f[s]) for x, y in zip(p, q)) * self.one / 2
            out[u][v] = total
        return out

    def determinants(self, part, directions):
        """The same from <0|exp(-K) H exp(K)|0>, K = sum (A+ I - I+ A), operators applied one at a time."""
        size = self.m.kr

        def turned(state, u):
            out = {}
            for s, i, a in u:
                i, a = s * size + i, s * size + a
                add_to(out, upper(lower(state, i), a))
                add_to(out, upper(lower(state, a), i), -1)
            return out

        single = [turned(part.reference, u) for u in directions]
        images = [part.hamiltonian(x) for x in single]
        return [[inner(part.source, turned(single[v], directions[u])) + inner(part.source, turned(single[u], directions[v]))
                 + 2 * inner(single[u], images[v]) for v in range(len(directions))] for u in range(len(directions))]

    def weights(self, densities, fs):
        """X with a row for each function from changes of single coefficients; Omega by RSP-EQ-007, M."""
        m, out, share = self.m, self.out, 3 - self.out.sets
        omega = truncation = zeros(m.k, m.k)
        for s in range(out.sets):
            hf, corr = zeros(m.k, m.kr), [list(row) for row in self.r.theta[s]]
            for mu, p in itertools.product(range(m.k), range(m.kr)):
                change = [None, None]
                change[s] = zeros(m.k, m.kr)
                change[s][mu][p] = 1
                hf[mu][p], x = self.slopes(change, self.d)
                corr[mu][p] += x
            whole = combine(hf, corr)
            inside = times(flip(self.c[s]), corr)
            middle = combine(inside, flip(inside), share * self.one / 4, share * self.one / 4)
            omega = combine(omega, combine(times(densities[s], fs[s], densities[s]), times(self.c[s], middle, flip(self.c[s])), share))
            truncation = combine(truncation, times(whole, flip(self.c[s])), 1, share)
            inside = times(flip(self.c[s]), whole)
            out.asymmetry.append(combine(inside, flip(inside), share, -share))
            out.relaxed.append([[x * share for x in row] for row in times(self.c[s], self.d[s], flip(self.c[s]))])
        out.omega, out.truncation = omega, truncation

    def solution(self):
        """N_A from the inverse by elimination, the number of negative eigenvalues from the pivots."""
        a, out = self.out.matrix, self.out
        inverse = flip([solve(a, column) for column in unit(len(a))]) if a else []
        out.inverse_norm = max((sum(abs(x) for x in row) for row in inverse), default=self.one * 0)
        out.negative = inertia(a)


# ---- second way: spin-orbital equations in turned orbitals ----------------------------------------
class Rotated:
    """The conditions of the derivation, RSP-EQ-102 with f that is NOT diagonal, for all spin
    orbitals together, in orbitals turned at random inside the frozen, the active and the virtual
    space of each spin. The multipliers D_MI solve linear equations, A holds antisymmetric integrals and
    both blocks of f. Everything is turned back. f_ia does not enter the
    conditions, as they are defined; X has it. Always 200 digits or more."""

    def __init__(self, m, r):
        self.m, size, k = m, m.kr, m.k
        numbers = Numbers(f"rotate/{m.name}")
        self.turn = []
        for s in SPINS:
            t = reals(unit(size))
            for space in (m.frozen[s], *m.active(s)):
                for p, row in zip(space, turned_real(len(space), numbers)):
                    for q, x in zip(space, row):
                        t[p][q] = x
            self.turn.append(t)
        if m.paired():
            self.turn[1] = self.turn[0]
        old = [reals(c) for c in m.orbitals]
        c = self.c = [times(x, t) for x, t in zip(old, self.turn)]
        g = full(m.unique, k, real)
        h = reals(m.h)
        densities = [density(x, m.n[s]) for s, x in enumerate(c)]
        fs = focks(h, g, densities)
        f = [times(flip(x), y, x) for x, y in zip(c, fs)]
        self.f = f  # the conditions below use its blocks inside the spaces only
        d = [times(flip(t), reals(x), t) for t, x in zip(self.turn, r.correction)]
        theta = [times(reals(x), t) for t, x in zip(self.turn, r.theta)]
        inside = [times(flip(x), t) for x, t in zip(c, theta)]
        self.tables(g)
        out = self.out = Response(m)
        share = 3 - out.sets
        out.density, out.fock = densities[: out.sets], fs[: out.sets]
        out.coupling = couplings(m, [times(t, x, flip(t)) for t, x in zip(self.turn, f)])
        for s in SPINS:
            pairs = core_pairs(m, s)
            rows = [[2 * ((self.f[s][p][q] if i == j else 0) - (self.f[s][j][i] if p == q else 0)) for q, j in pairs] for p, i in pairs]
            for (p, i), x in zip(pairs, solve(rows, [-inside[s][p][i] for p, i in pairs]) if pairs else ()):
                d[s][p][i] = d[s][i][p] = x
            back = times(self.turn[s], d[s], flip(self.turn[s]))
            if s < out.sets:
                out.core.append({(p, i): back[p][i] * share for p, i in pairs})
        directions = unknowns(m)
        field = self.field(d, True)
        y = [sum((inside[s][i][a] - inside[s][a][i]) / 2 - field[s][a][i] for s, i, a in u) for u in directions]
        a = [[sum(self.element(*x, *y) for x in u for y in v) / share for v in directions] for u in directions]
        z = solve(a, y) if directions else []
        for u, x in zip(directions, z):
            for s, i, v in u:
                d[s][i][v] = d[s][v][i] = x / share
        # back to the orbitals of the model: the turn of a rotation is the product of those of i and a
        turn = [[self.turn[u[0][0]][u[0][1]][v[0][1]] * self.turn[u[0][0]][u[0][2]][v[0][2]] if u[0][0] == v[0][0] else mpf(0)
                 for v in directions] for u in directions]
        apply = lambda x: [sum(p * q for p, q in zip(row, x)) for row in turn]
        out.y, out.z = apply(y), apply(z)
        out.matrix = times(turn, a, flip(turn)) if directions else []
        out.shift = 2 * sum((d[s][i][a] * f[s][i][a] for s in SPINS for i in range(m.n[s]) for a in range(m.n[s], size)), mpf(0))
        field = self.field(d, False)
        out.omega, out.truncation = zeros(k, k), zeros(k, k)
        for s in SPINS:
            whole, corr = zeros(k, size), zeros(k, size)
            carried = times(fs[s], c[s])
            for mu, p in itertools.product(range(k), range(size)):
                corr[mu][p] = theta[s][mu][p] + 2 * sum(carried[mu][q] * d[s][q][p] for q in range(size))
                if p < m.n[s]:
                    corr[mu][p] += 2 * field[s][mu][p]
                whole[mu][p] = corr[mu][p] + (2 * carried[mu][p] if p < m.n[s] else 0)
            # sum over R, P of C_R X_RP C_P^T / 4 and its transpose; C C^T S projects on the orbital space
            project = times(c[s], flip(c[s]))
            half = times(project, corr, flip(c[s]))
            out.omega = combine(out.omega, combine(half, flip(half), mpf(1) / 4, mpf(1) / 4))
            out.omega = combine(out.omega, self.occupied(c[s], f[s], m.n[s]))
            out.truncation = combine(out.truncation, times(whole, flip(c[s])))
            x = times(self.turn[s], times(flip(c[s]), whole), flip(self.turn[s]))
            if s < out.sets:
                out.asymmetry.append(combine(x, flip(x), share, -share))
                out.relaxed.append([[x * share for x in row] for row in times(c[s], d[s], flip(c[s]))])
        self.solution()

    @staticmethod
    def occupied(c, f, n):
        """P F P as the sum of C_I f_IJ C_J^T."""
        k = range(len(c))
        return [[sum((c[p][i] * f[i][j] * c[q][j] for i in range(n) for j in range(n)), mpf(0)) for q in k] for p in k]

    def tables(self, g):
        """(mu q|r s) for the spins of the two pairs, q, r, s orbitals, and the same with an orbital first.
        Fixed point with 64 bits more than the working precision, for speed."""
        k, size, bits = range(self.m.k), range(self.m.kr), mpmath.mp.prec + 64
        require(bits >= mpmath.mp.prec, "the fixed point has fewer bits than the working precision")
        fixed = lambda x: int(mpmath.ldexp(x, bits))
        whole = lambda a: [[[[mpmath.ldexp(mpf(x), -bits) for x in z] for z in y] for y in w] for w in a]
        g = [[[[fixed(x) for x in z] for z in y] for y in w] for w in g]
        columns_of = [[[fixed(x) for x in column] for column in flip(c)] for c in self.c]
        dot = lambda a, b: sum(x * y for x, y in zip(a, b)) >> bits
        self.half, self.whole = {}, {}
        for t in SPINS:
            c = columns_of[t]
            one = [[[[dot(z, column) for column in c] for z in y] for y in w] for w in g]
            two = [[[[dot(z, column) for z in flip(y)] for column in c] for y in w] for w in one]
            for s in SPINS:
                if self.m.paired() and (s, t) != (0, 0):
                    self.half[s, t], self.whole[s, t] = self.half[0, 0], self.whole[0, 0]
                    continue
                three = [[[[dot([w[x][p][q] for x in k], column) for q in size] for p in size] for column in columns_of[s]] for w in two]
                four = [[[[dot([three[x][n][p][q] for x in k], column) for q in size] for p in size] for n in size] for column in columns_of[s]]
                self.half[s, t], self.whole[s, t] = whole(three), whole(four)

    def field(self, d, inside):
        """G[D]_RS = sum D_PQ <R P||S Q> = sum D_PQ ((R S|P Q) - (R Q|P S)); R an orbital or a function."""
        table, size = self.whole if inside else self.half, range(self.m.kr)
        rows = size if inside else range(self.m.k)
        out = []
        for s in SPINS:
            same = table[s, s]
            pairs = [(t, p, q, d[t][p][q]) for t in SPINS for p in size for q in size if d[t][p][q]]
            out.append([[sum((x * (table[s, t][r][v][p][q] - (same[r][q][p][v] if t == s else 0)) for t, p, q, x in pairs), mpf(0))
                         for v in size] for r in rows])
        return out

    def element(self, s, i, a, t, j, b):
        """f_AB d_IJ - f_IJ d_AB + <AB||IJ> + <AJ||IB>."""
        g = self.whole
        x = 2 * g[s, t][a][i][b][j]
        if s == t:
            x -= g[s, s][a][j][b][i] + g[s, s][a][b][j][i]
            x += (self.f[s][a][b] if i == j else 0) - (self.f[s][i][j] if a == b else 0)
        return x

    def solution(self):
        """N_A, the smallest eigenvalue and the number of negative ones from the eigenvectors."""
        out = self.out
        if not out.matrix:
            out.negative, out.inverse_norm = 0, mpf(0)
            return
        values, vectors = eigen(out.matrix)
        out.negative, out.smallest = sum(x < 0 for x in values), min(abs(x) for x in values)
        inverse = times(vectors, [[y / x for y in row] for x, row in zip(values, flip(vectors))])
        out.inverse_norm = max(sum(abs(x) for x in row) for row in inverse)


# ---- scales of the budgets -----------------------------------------------------------------------
class Unusable(Exception):
    """A divisor whose error reaches half its size: the case is not used in that type."""


class Given:
    """A number with an error by the propagation rules of "Budgets of part B". A factor that is a plain
    integer (2, 1/2 as a division by 2, 1/4) is no rounded number and only multiplies the error."""

    __slots__ = ("x", "d")
    rounding = 0  # 64 K e

    def __init__(self, x, d):
        self.x, self.d = x, d

    def __add__(self, other):
        return Given(self.x + other.x, self.d + other.d) if isinstance(other, Given) else Given(self.x + other, self.d)

    __radd__ = __add__

    def __neg__(self):
        return Given(-self.x, self.d)

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        if not isinstance(other, Given):
            return Given(self.x * other, self.d * abs(other))
        a, b = abs(self.x), abs(other.x)
        return Given(self.x * other.x, a * other.d + b * self.d + Given.rounding * a * b)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Given):
            return Given(self.x / other, self.d / abs(other))
        size = abs(other.x)
        if other.d * 2 >= size:
            raise Unusable
        ratio = self.x / other.x
        return Given(ratio, (self.d + abs(ratio) * other.d) / (size - other.d) + Given.rounding * abs(ratio))


class Formulas:
    """The canonical equations in the order of the steps of the design, for numbers of any kind: with
    `Given` they carry the errors, with numbers of few bits they stand for a program. One spin for
    RHF, with its half of every sum; results are those of the sets. Inputs: orbitals, integrals, f of
    each spin as levels and f_ia, D(0), Theta (row of functions), z."""

    def __init__(self, m, c, h, g, levels, coupling, correction, theta):
        self.m, self.c, self.g, self.levels, self.coupling = m, c, g, levels, coupling
        self.sets = len(c)
        self.share = 3 - self.sets
        self.correction, self.theta = correction, theta
        self.density = [self.square(c[s], m.n[s]) for s in range(self.sets)]
        field = self.two_electron(self.density)
        self.fock = [combine(h, x) for x in field]

    def square(self, c, n):
        return times(columns(c, range(n)), flip(columns(c, range(n)))) if n else zeros(self.m.k, self.m.k)

    def two_electron(self, d):
        whole = coulomb(self.g, combine(d[0], d[-1]))
        return [combine(whole, exchange(self.g, x), 1, -1) for x in d]

    def inside(self, d):
        """G[D] over orbitals for D over orbitals."""
        fields = self.two_electron([times(c, x, flip(c)) for c, x in zip(self.c, d)])
        return [times(flip(c), x, c) for c, x in zip(self.c, fields)]

    def places(self):
        return [(s, i, a) for s in range(self.sets) for i in range(self.m.n[s]) for a in range(self.m.n[s], self.m.kr)]

    def multipliers(self, divisor):
        """RSP-EQ-003, RSP-EQ-004 up to y."""
        self.core, self.before = [], []
        orbital = [times(flip(c), t) for c, t in zip(self.c, self.theta)]
        for s in range(self.sets):
            d = [list(row) for row in self.correction[s]]
            self.core.append({})
            for p, i in core_pairs(self.m, s):
                d[p][i] = d[i][p] = orbital[s][p][i] / divisor(s, p, i)
                self.core[s][p, i] = d[p][i] * self.share
            self.before.append(d)
        field = self.inside(self.before)
        self.y = [((orbital[s][i][a] - orbital[s][a][i]) / 2 - field[s][a][i]) * self.share for s, i, a in self.places()]

    def product(self, v):
        """RSP-EQ-005 or RSP-EQ-006 applied to numbers."""
        d = [zeros(self.m.kr, self.m.kr) for _ in range(self.sets)]
        for (s, i, a), x in zip(self.places(), v):
            d[s][i][a] = d[s][a][i] = x
        field = self.inside(d)
        # RHF: v is the sum over the spins and G of v in both places twice G of its halves
        return [(self.levels[s][a] - self.levels[s][i]) * x + field[s][a][i] for (s, i, a), x in zip(self.places(), v)]

    def rows(self, one=1):
        """A from the product for unit vectors. For the scales `one` is a number of the program like any element
        of a vector, so that its products round; only then the rows bound the error of A v for every v."""
        size = len(self.places())
        return flip([self.product([one if p == q else 0 for q in range(size)]) for p in range(size)])

    def weights(self, z):
        """RSP-EQ-002, 007, 010, 011 and the matrix of RSP-EQ-008, the correlation parts apart."""
        m, k, quarter = self.m, self.m.k, 4
        d = [[list(row) for row in x] for x in self.before]
        self.shift = 0
        for (s, i, a), x in zip(self.places(), z):
            d[s][i][a] = d[s][a][i] = x / self.share
            self.shift = self.shift + 2 * (x * self.coupling[s][i][a - m.n[s]])
        over = [times(c, x, flip(c)) for c, x in zip(self.c, d)]
        self.relaxed = [[[x * self.share for x in row] for row in a] for a in over]
        field = self.two_electron(over)
        self.omega_c = self.reference = self.truncation_c = self.whole = zeros(k, k)
        self.asymmetry = []
        for s in range(self.sets):
            c, n = self.c[s], m.n[s]
            fc, gc = times(self.fock[s], c), times(field[s], c)
            corr = combine(self.theta[s], times(fc, d[s]), 1, 2)
            corr = [[x + 2 * gc[p][q] if q < n else x for q, x in enumerate(row)] for p, row in enumerate(corr)]
            x = times(flip(c), corr)
            middle = [[y / quarter for y in row] for row in combine(x, flip(x))]
            self.omega_c = combine(self.omega_c, times(c, middle, flip(c)), 1, self.share)
            self.reference = combine(self.reference, times(self.density[s], self.fock[s], self.density[s]), 1, self.share)
            self.truncation_c = combine(self.truncation_c, times(corr, flip(c)), 1, self.share)
            self.whole = combine(self.whole, times(self.fock[s], self.density[s]), 1, 2 * self.share)
            total = [[x + 2 * fc[p][q] if q < n else x for q, x in enumerate(row)] for p, row in enumerate(corr)]
            x = times(flip(c), total)
            self.asymmetry.append(combine(x, flip(x), self.share, -self.share))
        self.omega = combine(self.omega_c, self.reference)
        self.whole = combine(self.whole, self.truncation_c)

    def results(self):
        """name -> list of numbers."""
        flat = lambda a: [x for row in a for x in row]
        return {"relaxed": [x for a in self.relaxed for x in flat(a)], "omega": flat(self.omega), "omega_c": flat(self.omega_c),
                "truncation": flat(self.whole), "truncation_c": flat(self.truncation_c), "shift": [self.shift],
                "asymmetry": [x for a in self.asymmetry for x in flat(a)]}


class Sizes:
    """L, M, gamma, cond_r and the scales A_D, A_Theta of "Budgets of part A" at a rounding unit e, before
    they are carried to functions. For a set of RHF those of one spin. `real` is the kind of number: working
    precision for what is written, binary64 for the comparison in --check."""

    def __init__(self, m, real):
        self.m = m
        self.sets = 1 if m.paired() else 2
        self.levels = [[real(x) for x in row] for row in m.levels]
        self.big_l = max([real(F(1))] + [abs(x) for row in self.levels for x in row])
        self.big_m = max([self.big_l] + [abs(real(x)) for x in m.unique.values()])
        kept = [real(x) for x in m.modes["kept"][0]]
        self.cond, gaps = max(kept) / min(kept), []
        for s in SPINS:
            occupied, virtual = m.active(s)
            level = self.levels[s]
            if m.n[s] and virtual:
                gaps.append(min(level[a] for a in virtual) - max(level[: m.n[s]]))
            if m.frozen[s] and occupied:
                gaps.append(min(level[i] for i in occupied) - max(level[i] for i in m.frozen[s]))
        self.gap = min(gaps) if gaps else None
        reals = lambda a: [[real(x) for x in row] for row in a]
        c, g = [reals(x) for x in m.orbitals], full(m.unique, m.k, real)
        self.rows, k = {}, range(m.k)  # (mu p|j b)
        for t in SPINS:
            for j, b in itertools.product(*m.active(t)):
                pair = [[c[t][r][j] * c[t][x][b] for x in k] for r in k]
                block = coulomb(g, pair)
                for s in range(self.sets):
                    self.rows[s, t, j, b] = times(block, c[s])
        self.c = c

    def start(self, e):
        """A_D and A_Theta for each set, from the products of MPG-EQ-007 and MPG-EQ-008."""
        m, big = self.m, self.big_m
        theta0 = max(64 * m.k, self.cond) * e * big
        out = []
        for s in range(self.sets):
            occupied, virtual = m.active(s)
            d, th = zeros(m.kr, m.kr), zeros(m.k, m.kr)
            for t in SPINS:
                size = {}
                inside = {key: times(flip(self.c[s]), self.rows[(s, t, *key)]) for key in itertools.product(*m.active(t))}
                for i, a, (j, b) in itertools.product(occupied, virtual, inside):
                    x = inside[j, b][i][a] - (inside[j, a][i][b] if s == t else 0)
                    gap = abs(self.levels[s][i] + self.levels[t][j] - self.levels[s][a] - self.levels[t][b])
                    # equal spins with i = j or a = b are no amplitude: such a product does not exist
                    size[i, a, j, b] = (0, 0) if s == t and (i == j or a == b) else ((abs(x) + theta0) / gap, big / gap)
                for (i, a, j, b), (x, x0) in size.items():
                    # both orders of a pair of products add up in the sum over the ordered pairs
                    for o in occupied:
                        y, y0 = size[o, a, j, b]
                        d[i][o] += (x0 * y + x * y0) / (2 if s == t else 1)
                    for v in virtual:
                        y, y0 = size[i, v, j, b]
                        d[a][v] += (x0 * y + x * y0) / (2 if s == t else 1)
                    row = self.rows[s, t, j, b]
                    for mu in range(m.k):
                        th[mu][i] += 2 * (x0 * (abs(row[mu][a]) + theta0) + x * big)
                        th[mu][a] += 2 * (x0 * (abs(row[mu][i]) + theta0) + x * big)
            out.append((d, th))
        return out


TYPES = {"binary32": 23, "wider": 52}  # e = 2^-23, and 2^-52 for binary64 and every wider type


def carried(m, r, z, sizes, e, dz, real):
    """The formulas with errors: inputs by the plan at the rounding unit e, z with the error dz."""
    Given.rounding = 64 * m.k * e
    level = 64 * m.k * e * sizes.big_l * sizes.big_l / sizes.gap
    factor = level / sizes.big_l
    integral = 64 * m.k * e * sizes.big_m
    # equal integrals are one object; the table is read only
    g = full(m.unique, m.k, lambda x: Given(real(x), integral))
    h = [[Given(real(x), integral) for x in row] for row in m.h]
    c = [[[Given(real(x), e * abs(real(x))) for x in row] for row in a] for a in m.orbitals[: sizes.sets]]
    levels = [[Given(x, level) for x in row] for row in sizes.levels[: sizes.sets]]
    f = [[[Given(real(x), level) for x in row] for row in block] for block in r.coupling]
    start = sizes.start(e)
    mark = lambda a, scale: [[Given(real(x), factor * y) for x, y in zip(*rows)] for rows in zip(a, scale)]
    way = Formulas(m, c, h, g, levels, f, [mark(r.correction[s], start[s][0]) for s in range(sizes.sets)],
                   [mark(r.theta[s], start[s][1]) for s in range(sizes.sets)])
    # the error of the divisor is that of the plan, not the sum of those of two levels
    way.multipliers(lambda s, p, i: Given(2 * (sizes.levels[s][i] - sizes.levels[s][p]), level))
    way.weights([Given(real(x), dz) for x in z])
    return way


def commutator(m, r, z, real):
    """The share of an error of z in X - X^T, by RSP-EQ-111 with f - e = f_ia; y - A z is counted apart."""
    out = []
    Given.rounding = 0
    places = iter(z)
    for s, block in enumerate(r.coupling):
        n, size = m.n[s], m.kr
        f, d = zeros(size, size), zeros(size, size)
        for i, a in itertools.product(range(n), range(n, size)):
            f[i][a] = f[a][i] = Given(real(block[i][a - n]), 0)
            d[i][a] = d[a][i] = Given(real(next(places)), 1)
        x = combine(times(f, d), times(d, f), 2, -2)  # RHF: D in the sum over the spins already
        out += [y for row in x for y in row]
    return errors(out)


def errors(x):
    return [y.d if isinstance(y, Given) else 0 for y in x]


def scales(m, r, x, vector, real=real):
    """The scales of "Budgets of part B" that follow from the numbers of the model: r with D(0), Theta,
    x a Response. See the format. In units of e, except those of an error of z."""
    sizes, out = Sizes(m, real), {}
    k, zero = m.k, real(F(0))
    p, f = x.density, x.fock
    magnitude = lambda a: [[abs(real(y)) for y in row] for row in a]
    share = 3 - len(p)
    reference = zeros(k, k)
    for a, b in zip(p, f):
        reference = combine(reference, times(magnitude(a), magnitude(b), magnitude(a)), 1, share * 64 * k)
    out["reference"] = [y for row in reference for y in row]
    if sizes.gap is None:
        return out | {"binary32": None, "wider": None, "solution": None}
    r.coupling = x.coupling
    for name, power in TYPES.items():
        e = real(F(1, 2**power))
        try:
            way = carried(m, r, x.z, sizes, e, zero, real)
        except Unusable:
            require(name != "wider", f"{m.name}: a divisor that is not usable in binary64")
            out[name] = None
            continue
        rows = way.rows(Given(real(F(1)), zero))
        found = {"core": errors(y for core in way.core for y in core.values()), "y": errors(way.y),
                 "matrix": [max((sum(errors(row)) for row in rows), default=mpf(0))],
                 "product": errors(way.product([Given(real(v), zero) for v in vector]))}
        found |= {key: errors(y) for key, y in way.results().items()}
        # y - A z for exact data: rounding alone
        exact = lambda a: [[Given(y.x, zero) for y in row] for row in a]
        table = full(m.unique, k, lambda y: Given(real(y), zero))
        way.g, way.c, way.levels = table, [exact(c) for c in way.c], exact(way.levels)
        found["residual"] = [max(errors(way.product([Given(real(y), zero) for y in x.z])), default=mpf(0))]
        out[name] = {key: [y / e for y in values] for key, values in found.items()}
    way = carried(m, r, x.z, sizes, zero, real(F(1)), real)
    out["solution"] = {key: errors(y) for key, y in way.results().items()} | {"asymmetry": commutator(m, r, x.z, real)}
    return out


def test_vector(m):
    """Integers for the product A v."""
    numbers = Numbers(f"vector/{m.seed}")
    return [numbers.integer(1, 9) * (1 if numbers.integer(0, 1) else -1) for _ in unknowns(m)]


# ---- the scales a second time ------------------------------------------------------------------
def unique_scales(m, c, level, coul, theta0, big):
    """A_D and A_Theta of each spin from the list of the unique doubles I < J, A < B of all spin orbitals.
    A forbidden one is never in it, and the factors w of MPG-EQ-007 do not appear."""
    k = range(m.k)
    holes, parts = ([(s, p) for s in SPINS for p in m.active(s)[w]] for w in (0, 1))
    over = {}  # (mu P|J B), a list over mu

    def line(p, j, b):
        if (p, j, b) not in over:
            pair = [[c[j[0]][x][j[1]] * c[b[0]][y][b[1]]] for x in k for y in k]
            half = times(coul, pair)
            over[p, j, b] = [sum(half[mu * m.k + x][0] * c[p[0]][x][p[1]] for x in k) for mu in k]
        return over[p, j, b]

    doubles = {}
    for (i, j), (a, b) in itertools.product(itertools.combinations(holes, 2), itertools.combinations(parts, 2)):
        terms = [sign * sum(c[i[0]][mu][i[1]] * y for mu, y in enumerate(line(v, j, w)))
                 for v, w, sign in ((a, b, 1), (b, a, -1)) if (i[0], j[0]) == (v[0], w[0])]
        if terms:
            gap = abs(sum(level[s][p] for s, p in (a, b)) - sum(level[s][p] for s, p in (i, j)))
            doubles[(i, j), (a, b)] = (abs(sum(terms)) + theta0) / gap, big / gap
    d, th = [zeros(m.kr, m.kr) for _ in SPINS], [zeros(m.k, m.kr) for _ in SPINS]
    for ((h, p), (x, x0)), ((h2, p2), (y, y0)) in itertools.product(doubles.items(), repeat=2):
        for one, two in ((h, h2),) * (p == p2) + ((p, p2),) * (h == h2):
            for u, v in itertools.product((0, 1), repeat=2):
                if one[1 - u] == two[1 - v]:
                    d[one[u][0]][one[u][1]][two[v][1]] += x0 * y + x * y0
    for (h, p), (x, x0) in doubles.items():
        for (i, j), (a, b) in itertools.product((h, h[::-1]), (p, p[::-1])):
            if (i[0], j[0]) == (a[0], b[0]):
                for own, other in ((i, a), (a, i)):
                    for mu, g in enumerate(line(other, j, b)):
                        th[own[0]][mu][own[1]] += 2 * (x0 * (abs(g) + theta0) + x * big)
    return d, th


def second_scales(m, r, x, e):
    """The scales of the file for a rounding unit e, or for e = 0 the factors of an error of z, by whole matrices in
    binary64: for a product the rules add up to |A| dB + dA |B| + 64 K e |A||B|. A matrix is a pair of values and
    errors. The two-electron part is a product with a matrix of K^2 rows. Nothing of Given, Formulas and Sizes is used."""
    low = lambda a: [[float(y) for y in row] for row in a]
    size = lambda a: [[abs(y) for y in row] for row in a]
    k, n, sets, t = m.k, m.kr, len(x.density), 64 * m.k * e
    share, spins, both = 3 - sets, range(sets), range(k * k)
    turn = lambda a: (flip(a[0]), flip(a[1]))
    plus = lambda a, b, p=1, q=1: (combine(a[0], b[0], p, q), combine(a[1], b[1], abs(p), abs(q)))

    def product(a, *others, t=t):
        for b in others:
            one, two = size(a[0]), size(b[0])
            a = times(a[0], b[0]), combine(times(one, b[1]), times(combine(a[1], one, 1, t), two))
        return a

    level, whole = low(m.levels), [low(a) for a in m.orbitals]
    g = full(m.unique, k, float)
    coul, exch = ([[g[p][q][u][v] if direct else g[p][u][q][v] for u in range(k) for v in range(k)] for p in range(k) for q in range(k)]
                  for direct in (True, False))
    big_l = max(1.0, *(abs(y) for row in level for y in row))
    big = max(big_l, *(abs(y) for row in coul for y in row))
    active = [m.active(s) for s in SPINS]
    edges = [(low_, high, s) for s in SPINS for low_, high in ((m.frozen[s], active[s][0]), (range(m.n[s]), active[s][1])) if low_ and high]
    gamma = min(min(level[s][p] for p in high) - max(level[s][p] for p in low_) for low_, high, s in edges)
    d_level, factor, d_int, dz = t * big_l**2 / gamma, t * big_l / gamma, t * big, float(e == 0)
    kept = low([m.modes["kept"][0]])[0]
    found = unique_scales(m, whole, level, coul, max(64 * k, max(kept) / min(kept)) * e * big, big)
    grow = lambda a, y=factor: [[y * z for z in row] for row in a]
    c = [(a, grow(size(a), e)) for a in whole[:sets]]
    before, theta = ([(low(a), grow(b)) for a, b in zip(values[:sets], start)] for values, start in zip((r.correction, r.theta), found))

    def field(ds, error=d_int):
        flat, square = lambda a: [[y] for row in a for y in row], lambda a: [[y[0] for y in a[p * k : (p + 1) * k]] for p in range(k)]
        table = [[error] * (k * k) for _ in both]
        split = lambda a, d: tuple(square(y) for y in product((a, table), tuple(flat(y) for y in d)))
        coulomb_part = split(coul, plus(ds[0], ds[-1]))
        return [plus(coulomb_part, split(exch, d), 1, -1) for d in ds]

    def inside(ds, c=c, error=d_int):
        return [product(turn(a), b, a) for a, b in zip(c, field([product(a, d, turn(a)) for a, d in zip(c, ds)], error))]

    places = [(s, i, a) for s in spins for i in range(m.n[s]) for a in range(m.n[s], n)]

    def response(v, c=c, error=d_int, d_level=d_level):
        """The errors of A v for a vector without error."""
        ds = [(zeros(n, n), zeros(n, n)) for _ in spins]
        for (s, i, a), y in zip(places, v):
            ds[s][0][i][a] = ds[s][0][a][i] = y
        fields = inside(ds, c, error)
        return [fields[s][1][a][i] + (2 * d_level + t * abs(level[s][a] - level[s][i])) * abs(y) for (s, i, a), y in zip(places, v)]

    core = []
    orbital = [product(turn(a), b) for a, b in zip(c, theta)]
    for s in spins:
        for p, i in core_pairs(m, s):
            divisor = 2 * (level[s][i] - level[s][p])
            if 2 * d_level >= divisor:
                return None
            value = orbital[s][0][p][i] / divisor
            error = (orbital[s][1][p][i] + abs(value) * d_level) / (divisor - d_level) + t * abs(value)
            core.append(share * error)
            for a, b in ((p, i), (i, p)):
                before[s][0][a][b], before[s][1][a][b] = value, error
    fields = inside(before)
    y = [share * ((orbital[s][1][i][a] + orbital[s][1][a][i]) / 2 + fields[s][1][a][i]) for s, i, a in places]
    density = []
    for s, a in enumerate(c):
        cut = tuple([[y if q < m.n[s] else 0 for q, y in enumerate(row)] for row in b] for b in a)
        density.append(product(cut, turn(cut)))
    h = low(m.h)
    fock = [plus((h, [[d_int] * k for _ in h]), a) for a in field(density)]
    # with z
    shift = 0
    for (s, i, a), z in zip(places, map(float, x.z)):
        near = abs(float(x.coupling[s][i][a - m.n[s]]))
        shift += 2 * (dz * near + abs(z) * d_level + t * abs(z) * near)
        for p, q in ((i, a), (a, i)):
            before[s][0][p][q], before[s][1][p][q] = z / share, dz / share
    over = [product(a, d, turn(a)) for a, d in zip(c, before)]
    omega = truncation = omega_c = truncation_c = (zeros(k, k), zeros(k, k))
    asymmetry = []
    for s, gd in enumerate(field(over)):
        occupied = lambda a, s=s: tuple([[y if q < m.n[s] else 0 for q, y in enumerate(row)] for row in b] for b in a)
        fc = product(fock[s], c[s])
        corr = plus(plus(theta[s], product(fc, before[s]), 1, 2), occupied(product(gd, c[s])), 1, 2)
        own = product(turn(c[s]), corr)
        omega_c = plus(omega_c, product(c[s], plus(own, turn(own), 0.25, 0.25), turn(c[s])), 1, share)
        omega = plus(omega, product(density[s], fock[s], density[s]), 1, share)
        truncation_c = plus(truncation_c, product(corr, turn(c[s])), 1, share)
        truncation = plus(truncation, product(fock[s], density[s]), 1, 2 * share)
        own = product(turn(c[s]), plus(corr, occupied(fc), 1, 2))
        if e:
            asymmetry.append(below(plus(own, turn(own), share, -share)[1]))
        else:  # RSP-EQ-111: 2 sum_a (|f_ia| + |f_ja|) for i, j; a, b alike; nothing between the spaces
            f = size(low(x.coupling[s]))
            sums = [sum(row) for row in f] + ([sum(row) for row in flip(f)] if f else [0] * n)
            asymmetry.append(below([[2 * (sums[p] + sums[q]) * ((p < m.n[s]) == (q < m.n[s])) for q in range(n)] for p in range(n)]))
    out = {"relaxed": [low_triangle(grow(a[1], share)) for a in over], "energy_weighted": low_triangle(plus(omega, omega_c)[1]),
           "energy_weighted_correlation": low_triangle(omega_c[1]), "truncation": flip(plus(truncation, truncation_c)[1]),
           "truncation_correlation": flip(truncation_c[1]), "residual_correction": shift, "asymmetry": asymmetry}
    if e:
        columns_of = [response([float(p == q) for q in range(len(places))]) for p in range(len(places))]
        free = [(a, zeros(k, n)) for a, _ in c]
        out |= {"core_multipliers": core, "right_hand_side": y, "matrix_norm": max(map(sum, zip(*columns_of))),
                "product": response(test_vector(m)), "residual": max(response([float(z) for z in x.z], free, 0.0, 0.0))}
    return out


def second_derivation(m, r, x, written):
    """The scales as they are written against second_scales: six digits, 10^-9 of the largest one of a list where
    numbers cancel in binary64, and 10^-30, which is written as 0. The limit for a divisor at a case made for it."""
    def near(one, two, unit, what):
        if isinstance(two, dict):
            require(set(one) == set(two), f"{m.name}: the members of the scales")
            for key in two:
                near(one[key], two[key], unit, f"{what} {key}")
        elif isinstance(two, list) and any(isinstance(y, list) for y in two):
            for a, b in zip(one, two, strict=True):
                near(a, b, unit, what)
        else:
            one, two = (y if isinstance(y, list) else [y] for y in (one, two))
            top = max((float(F(y)) for y in two), default=0)
            require(len(one) == len(two) and all(abs(a / unit - float(F(b))) <= 6e-6 * float(F(b)) + 1e-9 * top + 1e-30 for a, b in zip(one, two)),
                    f"{m.name}: the second derivation of the scales, {what}")

    require(list(written) == ["binary32", "wider", "solution", "reference"], f"{m.name}: the blocks of the scales")
    k, share = range(m.k), 3 - len(x.density)
    pairs = [[[[abs(float(y)) for y in row] for row in a] for a in both] for both in zip(x.density, x.fock)]
    near([64 * m.k * share * sum(a[p][u] * b[u][v] * a[v][q] for a, b in pairs for u in k for v in k) for p in k for q in range(p + 1)],
         written["reference"], 1.0, "without a correlation part")
    # whether there are blocks follows from the numbers of electrons and orbitals, not from what is written
    gaps = any(0 < m.n[s] < m.kr or 0 < len(m.frozen[s]) < m.n[s] for s in SPINS)
    require(gaps or written["binary32"] is written["wider"] is written["solution"] is None, f"{m.name}: scales without a gap")
    if gaps:
        for name, unit in (("binary32", 2.0**-23), ("wider", 2.0**-52), ("solution", 0.0)):
            found = second_scales(m, r, x, unit)
            require(found or name == "binary32", f"{m.name}: a divisor that is not usable, {name}")
            require((found is None) == (written[name] is None), f"{m.name}: whether the scales are written, {name}")
            if found:
                near(found, written[name], unit or 1.0, name)
    for error, usable in ((F(199, 100), True), (F(2), False)):
        try:
            Given(F(1), F(0)) / Given(F(4), error)
            require(usable, "a divisor with an error of half its size is refused")
        except Unusable:
            require(not usable, "a divisor with a smaller error is used")


def trial(m, r, x, scale, bits):
    """The canonical formulas with numbers of `bits` bits in place of a program, every input converted with
    this precision; A, A v and the residual too; z by elimination there. sigma from the same rounded inputs with guard
    digits. Returns the largest share of a budget. It shows that the scales are not too small for a plain
    calculation; it says nothing on their factor 64."""
    kept = mpmath.mp.prec
    e, old = mpf(2) ** (1 - bits), {key: [real(y) for y in values] for key, values in listed(x).items()}
    try:
        mpmath.mp.prec = bits
        low = lambda a: [[+real(y) for y in row] for row in a]
        sets = len(x.density)
        h, g = low(m.h), full(m.unique, m.k, real)
        way = Formulas(m, [low(c) for c in m.orbitals[:sets]], h, g, low(m.levels[:sets]),
                       [low(b) for b in x.coupling], [low(a) for a in r.correction[:sets]], [low(a) for a in r.theta[:sets]])
        way.multipliers(lambda s, p, i: 2 * (way.levels[s][i] - way.levels[s][p]))
        rows = way.rows()
        z = solve(rows, way.y) if way.y else []
        way.weights(z)
        product, reported = way.product(test_vector(m)), [p - q for p, q in zip(way.y, way.product(z))]
        mpmath.mp.prec = kept
        residual = [p - q for p, q in zip(way.y, Formulas(m, way.c, h, g, way.levels, way.coupling, way.correction, way.theta).product(z))]
        sigma = max((abs(y) for y in residual), default=mpf(0))
    finally:
        mpmath.mp.prec = kept
    name = "binary32" if bits == 24 else "wider"
    if scale[name] is None:
        return 0.0
    s, w = scale[name], scale["solution"]
    dz = x.inverse_norm * (sigma + e * max(s["y"], default=0) + e * s["matrix"][0] * max((abs(y) for y in z), default=0))
    worst = mpf(0)
    found = {"core": [y for core in way.core for y in core.values()], "y": way.y, "z": z, "product": product} | way.results()
    old["product"] = [sum(real(a) * v for a, v in zip(row, test_vector(m))) for row in x.matrix]
    # the residual that a program reports, against the true one; the rows of A
    found["residual"], old["residual"] = [max(abs(p - q) for p, q in zip(reported, residual))], [0]
    found["matrix"], old["matrix"] = [max(sum(abs(p - real(q)) for p, q in zip(*pair)) for pair in zip(rows, x.matrix))], [0]
    for key, values in found.items():
        rounding = [dz] * len(z) if key == "z" else [e * a + dz * b for a, b in zip(s[key], w.get(key, [mpf(0)] * len(s[key])))]
        extra = [mpf(0)] * len(values)
        if key == "asymmetry":
            extra = [2 * sigma if (p < n) != (q < n) else mpf(0) for n in m.n[:sets] for p in range(m.kr) for q in range(m.kr)]
        for y, true, a, b in zip(values, old[key], rounding, extra, strict=True):
            error = abs(y - true)
            if a + b == 0:
                require(error == 0, f"{m.name}: {key} must be exact")
            else:
                worst = max(worst, error / (a + b))
    require(worst < 1, f"{m.name}: a calculation with {bits} bits misses a budget")
    return float(worst)


def starting(m):
    """The scales of D(0) and Theta at 512 bits, carried to functions, against those that part A forms."""
    sizes, e = Sizes(m, real), mpf(2) ** -511
    if sizes.gap is None:
        return
    factor, old = 64 * m.k * e * sizes.big_l / sizes.gap, densities_scales(m)
    for s, (d, th) in enumerate(sizes.start(e)):
        c = [[abs(real(y)) for y in row] for row in m.orbitals[s]]
        parts = {"correction": times(c, d, flip(c))}
        for name, space in (("occupied", range(m.n[s])), ("virtual", range(m.n[s], m.kr))):
            parts[name] = times(columns(th, space), flip(columns(c, space))) if space else zeros(m.k, m.k)
        for name, a in parts.items():
            for x, y in zip((x for row in a for x in row), (y for row in old[name][s] for y in row), strict=True):
                require(abs(float(factor * x) - y) <= 1e-9 * y, f"{m.name}: the scales of part A, {name}")


def turned_solution(m, r, x, scale):
    """The factors of an error of z against the change of every result for changes +1 and -1 of the unknowns,
    chosen at random: none may be larger. The equations are linear in z."""
    numbers, sets = Numbers(f"solution/{m.name}"), len(x.density)
    way = Formulas(m, [reals(c) for c in m.orbitals[:sets]], reals(m.h), full(m.unique, m.k, real), reals(m.levels[:sets]),
                   [reals(b) for b in x.coupling], [reals(a) for a in r.correction[:sets]], [reals(a) for a in r.theta[:sets]])
    way.multipliers(lambda s, p, i: 2 * (way.levels[s][i] - way.levels[s][p]))
    found = []
    for turn in (0, 1):
        z = [real(y) + turn * (1 - 2 * numbers.integer(0, 1)) for y in x.z]
        way.weights(z)
        residual = [p - q for p, q in zip(way.y, way.product(z))]
        found.append(way.results())
        # y - A z in the elements between the spaces is counted apart, RSP-EQ-111
        for (s, i, a), y in zip(way.places(), residual):
            at = s * m.kr**2 + a * m.kr + i, s * m.kr**2 + i * m.kr + a
            found[turn]["asymmetry"][at[0]] += 2 * y
            found[turn]["asymmetry"][at[1]] -= 2 * y
    for key, w in scale["solution"].items():
        for y, y2, limit in zip(found[0][key], found[1][key], w, strict=True):
            require(abs(y2 - y) <= limit + mpf(10) ** (20 - DIGITS) * (1 + abs(y)), f"{m.name}: the factor of an error of z, {key}")


def listed(x):
    """The numbers of a Response in the order of the scales."""
    flat = lambda a: [y for row in a for y in row]
    share = 3 - len(x.density)
    reference = zeros(len(x.omega), len(x.omega))
    whole = reference
    for p, f in zip(x.density, x.fock):
        reference = combine(reference, times(p, f, p), 1, share)
        whole = combine(whole, times(f, p), 1, 2 * share)
    return {"core": [y for core in x.core for y in core.values()], "y": x.y, "z": x.z,
            "relaxed": [y for a in x.relaxed for y in flat(a)], "omega": flat(x.omega), "omega_c": flat(combine(x.omega, reference, 1, -1)),
            "truncation": flat(x.truncation), "truncation_c": flat(combine(x.truncation, whole, 1, -1)), "shift": [x.shift],
            "asymmetry": [y for a in x.asymmetry for y in flat(a)]}


# ---- numerical models --------------------------------------------------------------------------
def scf_models():
    """The RHF and UHF models of part A, unchanged, and two saddle points."""
    well = ("7/10", "4/5", "1", "6/5")
    out = {name: maker for name, maker in numerical_models().items() if maker[2] != "rohf"}
    for maker in ((general, "scf-rhf-indefinite", "rhf", "(2,2), a solution that is no minimum", 32, (2, 2), ((), ()), (-3, -1, 0, 2), well),
                  (general, "scf-uhf-indefinite", "uhf", "(2,1), a solution that is no minimum", 62, (2, 1), ((), ()), (-3, -1, 0, 2), well)):
        out[maker[1]] = maker
    return out


def all_models():
    return exact_models() | scf_models()


def separated(m):
    """Levels of one space and modes are equal by the symmetry of the model or clearly different: no
    difference between 10^-180 and 10^-6, so that the limit used for grouping decides nothing. Returns the
    sizes of the groups of equal levels, occupied and virtual, over the sets."""
    spaces = [m.modes["kept"][0], m.modes["dropped"][0]]
    levels = [[real(m.levels[s][p]) for p in space] for s in range(1 if m.paired() else 2) for space in (m.frozen[s], *m.active(s))]
    for values in spaces + levels:
        for x, y in itertools.combinations(values, 2):
            gap = real(abs(x - y))
            require(gap <= mpf(10) ** -180 or gap >= mpf(10) ** -6, f"{m.name}: levels or modes that are nearly equal")
    return sorted(len(g) for values in levels for g in groups(values, [range(len(values))], mpf(10) ** -180) if len(g) > 1)


def conditions(m, r, x, limit):
    """Relations of the results, at most `limit` times the size of their terms; exact for limit 0. RSP-EQ-111
    for every element, A z = y, the table of blocks of Omega at a stationary determinant, M and the modes."""
    cast = (lambda a: a) if limit == 0 else reals
    share, k, size = 3 - len(x.density), m.k, m.kr
    c = [cast(a) for a in m.orbitals]

    def small(a, scale, what):
        require(peak(a) <= limit * (1 + scale), f"{m.name}: {what}")

    if x.matrix:
        small(combine(x.matrix, flip(x.matrix), 1, -1), peak(x.matrix), "A is not symmetric")
        small([[sum(p * q for p, q in zip(row, x.z)) - y for row, y in zip(x.matrix, x.y)]], peak(x.matrix), "A z = y")
        edge = x.smallest * (1 - mpf(10) ** -30), x.smallest * (1 + mpf(10) ** -30)
        a = reals(x.matrix)
        counts = [inertia(a, y) for y in (-edge[1], -edge[0], mpf(0), edge[0], edge[1])]
        require(counts[1] == counts[2] == counts[3] == x.negative and counts[4] > counts[0], f"{m.name}: the smallest eigenvalue")
    places, d = iter(x.z), []
    for s in range(len(x.density)):
        block = [[real(y) * 0 if limit else F(0) for y in row] for row in r.correction[s]]
        block = combine(block, cast(r.correction[s]))
        for (p, i), y in x.core[s].items():
            block[p][i] = block[i][p] = y / share
        for i, a in itertools.product(range(m.n[s]), range(m.n[s], size)):
            block[i][a] = block[a][i] = next(places) / share
        d.append(block)
    carried = [times(a, b, flip(a)) for a, b in zip(c, d)]
    field = focks(zeros(k, k), full(m.unique, k, (lambda y: y) if limit == 0 else real), [carried[0], carried[-1]])
    parts = zeros(k, k)
    for s in range(len(x.density)):
        n = m.n[s]
        small(combine(x.relaxed[s], carried[s], 1, -share), 1, "D over functions")
        f = [[cast([[m.levels[s][p]]])[0][0] if p == q else 0 for q in range(size)] for p in range(size)]
        off = zeros(size, size)
        for i, a in itertools.product(range(n), range(n, size)):
            off[i][a] = off[a][i] = x.coupling[s][i][a - n]
        whole = combine(d[s], [[int(p == q < n) for q in range(size)] for p in range(size)])
        should = combine(times(off, whole), times(whole, off), 2 * share, -2 * share)
        small(combine(x.asymmetry[s], should, 1, -1), 100, "RSP-EQ-111")
        if m.stationary:
            small(x.asymmetry[s], 100, "X is not symmetric")
            t, g = times(flip(c[s]), cast(r.theta[s])), times(flip(c[s]), field[s], c[s])
            w = zeros(size, size)
            for p, q in itertools.product(range(size), repeat=2):
                i, j = min(p, q), max(p, q)
                if i >= n:
                    w[p][q] = t[p][q] / 2 + f[p][p] * d[s][p][q]
                elif j >= n:
                    w[p][q] = t[i][j] / 2 + f[i][i] * d[s][i][j]
                elif i in m.frozen[s] and j in m.frozen[s]:
                    w[p][q] = g[p][q]
                elif i in m.frozen[s] or j in m.frozen[s]:
                    w[p][q] = f[j if i in m.frozen[s] else i][j if i in m.frozen[s] else i] * d[s][i][j] + g[p][q]
                else:
                    w[p][q] = t[p][q] / 2 + f[p][p] * d[s][p][q] + g[p][q]
                if p == q < n:
                    w[p][q] += f[p][p]
            parts = combine(parts, times(c[s], w, flip(c[s])), 1, share)
    if m.stationary:
        small(combine(parts, x.omega, 1, -1), 100, "the table of blocks of Omega")
    small(combine(x.omega, flip(x.omega), 1, -1), 100, "Omega is not symmetric")
    if m.modes["dropped"][0]:
        small(times(x.truncation, cast(m.modes["dropped"][1])), 100, "M outside the orbital space in its columns")


def purpose(m, r, x):
    """Every model shows what it is there for."""
    name = m.name
    require(separated(m) == EQUAL.get(name, []), f"{name}: the equal levels")
    require((x.negative > 0) == (name in INDEFINITE), f"{name}: the sign of A")
    empty = name in EMPTY
    require(all((y == 0) == empty for y in x.y) and all((y == 0) == empty for y in x.z) if m.digits is None
            else any(real(abs(y)) > mpf(10) ** -6 for y in x.y), f"{name}: the right-hand side")
    for s in range(len(x.density)):
        occupied, virtual = m.active(s)
        # in scf-rhf-degenerate they are zero by symmetry
        require(all((real(abs(y)) > mpf(10) ** -6) != (name in EQUAL) for y in x.core[s].values())
                and len(x.core[s]) == len(m.frozen[s]) * len(occupied), f"{name}: core multipliers")
        require(m.stationary or all(abs(y) > F(1, 100) for row in x.coupling[s] for y in row), f"{name}: f_ia")
        level = m.levels[s]
        if m.frozen[s] and occupied:
            require(max(level[i] for i in m.frozen[s]) < min(level[i] for i in occupied), f"{name}: the cut")
        if m.n[s] and virtual:
            require(max(level[: m.n[s]]) < min(level[a] for a in virtual), f"{name}: the gap")
    require(m.stationary or min(peak(a) for a in x.asymmetry) > F(1, 10), f"{name}: X is symmetric")
    dropped = m.modes["dropped"]
    require(bool(dropped[0]) == (m.kr < m.k) == ("dropped" in name or name == "scf-uhf-degenerate"), f"{name}: dropped modes")
    if dropped[0]:
        outside = times(flip(dropped[1]), x.truncation)
        require(all(real(peak([row])) > mpf(10) ** -4 for row in outside), f"{name}: M has no part along a dropped mode")
    if m.method == "uhf" and m.n[0] != m.n[1] and m.n[1] and m.n[0] < m.kr and name != "scf-uhf-degenerate":
        a, b = (columns(reals(m.orbitals[s]), range(m.n[s])) for s in SPINS)
        cross = times(flip(b), reals(m.overlap), a)
        require(eigen(times(cross, flip(cross)))[0][-1] < mpf("0.9999"), f"{name}: the occupied spaces share an orbital")


def again(m, r, x, scale, other, x2):
    """The repetition: x2 from `other` against x. Matrices over functions as they are; what belongs to orbitals
    after the frames inside equal levels and the signs are aligned. Largest ratios to the limits."""
    near, metric, ratios = mpf(10) ** -180, reals(m.overlap), [mpf(0), mpf(0)]
    sets, e = range(len(x.density)), mpf(2) ** -511
    turns = []
    for s in sets:
        spaces = [m.frozen[s], *m.active(s)]
        turns.append(frame(m.orbitals[s], other.orbitals[s], metric, groups(m.levels[s], spaces, near)))
    places = [u[0] for u in unknowns(m)]
    turn = [[turns[s][j][i] * turns[s][b][a] if s == t else mpf(0) for t, j, b in places] for s, i, a in places]
    apply = lambda v: [sum(p * q for p, q in zip(row, v)) for row in turn]
    moved = listed(x2)
    moved["y"], moved["z"] = apply(x2.y), apply(x2.z)
    core = []
    for s in sets:
        block = zeros(m.kr, m.kr)
        for (p, i), y in x2.core[s].items():
            block[p][i] = y
        block = times(flip(turns[s]), block, turns[s])
        core += [block[p][i] for p, i in x.core[s]]
    moved["core"] = core
    moved["asymmetry"] = [y for s in sets for row in times(flip(turns[s]), x2.asymmetry[s], turns[s]) for y in row]
    matrix = times(turn, x2.matrix, flip(turn))
    s, w = scale["wider"], scale["solution"]
    dz = x.inverse_norm * e * (max(s["y"]) + s["matrix"][0] * max(abs(y) for y in x.z))
    for key, values in listed(x).items():
        limits = [dz] * len(values) if key == "z" else [e * a + dz * b for a, b in zip(s[key], w.get(key, [mpf(0)] * len(values)))]
        for y, y2, limit in zip(values, moved[key], limits, strict=True):
            ratio = abs(y - y2) / (limit / 1000) if limit else mpf(int(y != y2) * 2)
            ratios[0] = max(ratios[0], ratio)
            require(ratio <= 1, f"{m.name}: the repetition changes {key} by more than its budget")
    norm = max(sum(abs(y) for y in row) for row in flip([solve(matrix, column) for column in unit(len(matrix))]))
    plain = [(x.inverse_norm, norm), (x.smallest, x2.smallest)]
    for one, two in ((x.matrix, matrix), *zip(x.density, x2.density), *zip(x.fock, x2.fock)):
        plain += [pair for rows in zip(one, two) for pair in zip(*rows)]
    for y, y2 in plain:
        ratio = abs(y - y2) / (e * max(mpf(1), abs(y)) / 1000)
        ratios[1] = max(ratios[1], ratio)
        require(ratio <= 1, f"{m.name}: the repetition changes a number")
    require(x.negative == x2.negative, f"{m.name}: the repetition changes the number of negative eigenvalues")
    return [float(y) for y in ratios]


def same(m, one, two, digits):
    """Both ways, every number. Only Rotated finds the smallest eigenvalue; Varied has none, a file has one."""
    limit = mpf(10) ** -digits
    for (what, x), (label, y) in zip(one.values(), two.values(), strict=True):
        require(what == label and abs(real(x) - y) <= limit * (1 + abs(real(x))), f"{m.name}: the ways differ in {what}")
    require(one.negative == two.negative, f"{m.name}: the ways differ in the number of negative eigenvalues")
    require(one.smallest is None or abs(one.smallest - two.smallest) <= limit * (1 + two.smallest), f"{m.name}: the smallest eigenvalue")


# ---- one model, all ways ---------------------------------------------------------------------------
def run_exact(name):
    precision(DIGITS)
    m = make(exact_models()[name])
    for c in m.orbitals:
        require(times(flip(c), m.overlap, c) == unit(m.kr), f"{name}: the orbitals are not orthonormal")
    part = Exact(m)
    r = Results(m, part)
    relations(m, r, 0)
    agree(m, r, Results(m, General(m)), DIGITS - 15)
    x, other = Varied(m, r, part).out, Rotated(m, r).out
    same(m, x, other, DIGITS - 20)
    x.smallest = other.smallest
    conditions(m, r, x, 0)
    purpose(m, r, x)
    scale = scales(m, r, x, test_vector(m))
    shares = [0.0]
    if scale["solution"]:
        shares = [trial(m, r, x, scale, bits) for bits in (24, 53)]
        turned_solution(m, r, x, scale)
        starting(m)
    done = record(m, r, x, scale)
    second_derivation(m, r, x, done["scales"])
    return done, f"{name}: exact; the ways agree; at most {max(shares):.0e} of a budget used with 24 and 53 bits"


def run_numerical(name):
    first, runs = make(scf_models()[name]), []
    for digits in (DIGITS, REPEATED):
        precision(digits)
        m = copy.copy(first)
        iterate(m, digits)
        r = Results(m, General(m))
        relations(m, r, mpf(10) ** (20 - digits))
        x = Rotated(m, r).out
        if not runs:
            along_changes(m, r)
            varied = Varied(m, r).out
            same(m, varied, x, DIGITS - 20)
            varied.smallest = x.smallest
            x = varied
        conditions(m, r, x, mpf(10) ** (20 - digits))
        purpose(m, r, x)
        runs += [m, r, x]
    m, r, x, m2, r2, x2 = runs
    repeated(m, r, m2, r2)
    scale = scales(m, r, x, test_vector(m))
    ratios = again(m, r, x, scale, m2, x2)
    precision(DIGITS)
    share = max(trial(m, r, x, scale, bits) for bits in (24, 53))
    turned_solution(m, r, x, scale)
    starting(m)
    text = f"{name}: residual {float(m.residual):.0e} and {float(m2.residual):.0e}; the ways agree; the repetition uses"
    text += f" {ratios[0]:.0e} (budgets) and {ratios[1]:.0e} (other numbers) of what is allowed"
    done = record(m, r, x, scale)
    second_derivation(m, r, x, done["scales"])
    return done, f"{text}; {share:.0e} of a budget used with few bits"


# ---- the file --------------------------------------------------------------------------------------
def low_triangle(a):
    return [a[p][q] for p in range(len(a)) for q in range(p + 1)]


def below(a):
    return [a[p][q] for p in range(len(a)) for q in range(p)]


def six(x):
    """A scale with six significant digits."""
    return number(x if isinstance(x, (int, F)) else mpf(x), 6) if x == 0 or abs(x) > 1e-30 else "0"


def scale_record(m, found):
    """The scales in the order of the fixture's numbers."""
    if found is None:
        return None
    sets, k, size, out = 1 if m.paired() else 2, m.k, m.kr, {}
    short = lambda values: [six(x) for x in values]
    square = lambda flat, n: [flat[p * n : (p + 1) * n] for p in range(n)]
    for key, values in found.items():
        name = MEMBERS[key]
        if key in ("matrix", "shift", "residual"):
            out[name] = six(values[0])
        elif key in ("relaxed", "asymmetry"):
            n, chosen = (k, low_triangle) if key == "relaxed" else (size, below)
            out[name] = [short(chosen(square(values[s * n * n : (s + 1) * n * n], n))) for s in range(sets)]
        elif key in ("omega", "omega_c"):
            out[name] = short(low_triangle(square(values, k)))
        elif key in ("truncation", "truncation_c"):
            out[name] = [short(row) for row in flip(square(values, k))]
        else:
            out[name] = short(values)
    return out


MEMBERS = {"core": "core_multipliers", "y": "right_hand_side", "matrix": "matrix_norm", "product": "product", "residual": "residual",
           "relaxed": "relaxed", "omega": "energy_weighted", "omega_c": "energy_weighted_correlation", "truncation": "truncation",
           "truncation_c": "truncation_correlation", "shift": "residual_correction", "asymmetry": "asymmetry"}


def record(m, r, x, scale):
    modes = {w: {"values": [number(y) for y in m.modes[w][0]], "vectors": by_column(m.modes[w][1])} for w in ("kept", "dropped")}
    spins, vector = [], test_vector(m)
    whole = lambda blocks, s: combine(*blocks) if m.paired() else blocks[s]
    plain = lambda values: [number(y) for y in values]
    for s in range(len(x.density)):
        spins.append({
            "spin": "both" if m.paired() else NAMES[s], "occupied": m.n[s], "frozen": m.frozen[s],
            "levels": plain(m.levels[s]), "orbitals": by_column(m.orbitals[s]), "coupling": [plain(row) for row in x.coupling[s]],
            "density": plain(low_triangle(x.density[s])), "fock": plain(low_triangle(x.fock[s])),
            "correction": plain(low_triangle(whole(r.correction, s))), "theta": by_column(whole(r.theta, s)),
            "core_multipliers": [[p, i, number(y)] for (p, i), y in x.core[s].items()],
            "relaxed": plain(low_triangle(x.relaxed[s])),
            "asymmetry": None if m.stationary else plain(below(x.asymmetry[s]))})
    return {
        "name": m.name, "note": m.note, "seed": m.seed, "exact": m.digits is None, "reference": m.method,
        "stationary": m.stationary, "functions": m.k, "orbital_count": m.kr,
        "overlap": triangle(m.overlap), "one_electron": triangle(m.h),
        "repulsion": [[*key, number(y)] for key, y in sorted(m.unique.items()) if y],
        "overlap_modes": {"cutoff": number(m.cutoff)} | modes, "spins": spins,
        "energies": {"reference": number(r.reference), "doubles": number(r.doubles), "residual_correction": number(x.shift),
                     "corrected": number(r.reference + r.doubles + x.shift)},
        "response": {
            "right_hand_side": plain(x.y), "matrix": plain(low_triangle(x.matrix)), "solution": plain(x.z),
            "negative_eigenvalues": x.negative, "smallest_eigenvalue": None if x.smallest is None else number(x.smallest),
            "inverse_norm": number(x.inverse_norm), "vector": vector,
            "product": plain(sum(a * v for a, v in zip(row, vector)) for row in x.matrix)},
        "energy_weighted": plain(low_triangle(x.omega)), "truncation": by_column(x.truncation),
        "scales": scale and scales_record(m, scale),
    }


def scales_record(m, scale):
    return {name: scale_record(m, scale[name]) for name in (*TYPES, "solution")} | {
        "reference": scale_record(m, {"omega": scale["reference"]})["energy_weighted"]}


def check_scales(m, r, x, written):
    """The scales formed again are the same text: in binary64, or with the working precision where binary64 rounds
    the sixth digit to the other side or leaves something of numbers that cancel."""
    for kind in (float, real):
        if layout(scales_record(m, scales(m, r, x, test_vector(m), kind))) == layout(written):
            return
    raise Fault(f"{m.name}: a scale")


def text_of(models):
    return layout({"format": FORMAT, "version": VERSION, "digits": DIGITS, "repeated_digits": REPEATED,
                   "generator": "tools/reference/mp2-gradient-oracle.py", "models": models}) + "\n"


def generate(jobs, only=None):
    names = [name for name in all_models() if not only or name in only]
    found = {}
    with ProcessPoolExecutor(jobs) as pool:
        # the models of the iteration take longest and start first
        waiting = {name: pool.submit(run_numerical if name in scf_models() else run_exact, name) for name in reversed(names)}
        for name in names:
            found[name], text = waiting[name].result()
            print(text, file=sys.stderr, flush=True)
    precision(DIGITS)
    between(found)
    return [found[name] for name in names]


# ---- reading and checking a file ----------------------------------------------------------------------
def read_model(name, data):
    """The model of this name, built again, with the results of its record. Of the inputs only what an
    iteration gives is read; the others are compared when the record is written again."""
    m = make(all_models()[name])
    cast = F if m.digits is None else (lambda text: real(F(text)))
    paired = m.paired()
    spins = data["spins"]

    def matrix(a, rows, width):
        require([len(column) for column in a] == [rows] * width, f"{name}: the shape of a matrix")
        return flip([[cast(y) for y in column] for column in a]) if a else [[] for _ in range(rows)]

    def symmetric(a, n, sign=1):
        values, out = iter(a), zeros(n, n)
        for p in range(n):
            for q in range(p + (sign > 0)):
                out[p][q] = cast(next(values))
                out[q][p] = sign * out[p][q]
        require(next(values, None) is None, f"{name}: the length of a triangle")
        return out

    if m.digits:
        modes = data["overlap_modes"]
        m.modes = {w: ([cast(y) for y in modes[w]["values"]], matrix(modes[w]["vectors"], m.k, len(modes[w]["values"])))
                   for w in ("kept", "dropped")}
        m.orbitals = [matrix(s["orbitals"], m.k, len(m.modes["kept"][0])) for s in spins] * (2 if paired else 1)
        m.levels = [[cast(y) for y in s["levels"]] for s in spins] * (2 if paired else 1)
    r = Results.__new__(Results)
    half = (lambda a: [[y / 2 for y in row] for row in a]) if paired else (lambda a: a)
    r.correction = [half(symmetric(s["correction"], m.kr)) for s in spins] * (2 if paired else 1)
    r.theta = [half(matrix(s["theta"], m.k, m.kr)) for s in spins] * (2 if paired else 1)
    r.reference, r.doubles, r.singles = cast(data["energies"]["reference"]), cast(data["energies"]["doubles"]), cast("0")
    x, response = Response(m), data["response"]
    for n, s in zip(m.n, spins):
        require([len(row) for row in s["coupling"]] == [m.kr - n] * n, f"{name}: the shape of the coupling")
        x.core.append({(p, i): cast(y) for p, i, y in s["core_multipliers"]})
        x.coupling.append([[cast(y) for y in row] for row in s["coupling"]])
        x.density.append(symmetric(s["density"], m.k))
        x.fock.append(symmetric(s["fock"], m.k))
        x.relaxed.append(symmetric(s["relaxed"], m.k))
        x.asymmetry.append(zeros(m.kr, m.kr) if s["asymmetry"] is None else symmetric(s["asymmetry"], m.kr, -1))
    x.y, x.z = ([cast(y) for y in response[w]] for w in ("right_hand_side", "solution"))
    x.matrix = symmetric(response["matrix"], len(x.y))
    # the one number that is copied as it is: true and 1.0 are equal to 1
    require(type(response["negative_eigenvalues"]) is int, f"{name}: the number of negative eigenvalues")
    x.negative, x.inverse_norm = response["negative_eigenvalues"], cast(response["inverse_norm"])
    x.smallest = None if response["smallest_eigenvalue"] is None else real(F(response["smallest_eigenvalue"]))
    x.shift = cast(data["energies"]["residual_correction"])
    x.omega, x.truncation = symmetric(data["energy_weighted"], m.k), matrix(data["truncation"], m.k, m.k)
    return m, r, x


def check_numbers(name, data):
    precision(DIGITS)
    m, r, x = read_model(name, data)
    repeat = Results(m, General(m))
    r.amplitudes = repeat.amplitudes
    again = record(m, r, x, None) | {"scales": data["scales"]}
    # two numbers are formed from rounded ones, and may differ in the last place in a numerical model
    for block, member in (("energies", "corrected"), ("response", "product")):
        one, two = again[block][member], data[block][member]
        require(type(one) is type(two) and all(isinstance(y, str) for y in two), f"{name}: the form of {member}")
        one, two = ([y] if isinstance(y, str) else y for y in (one, two))
        require(m.digits is None and one == two or m.digits and len(one) == len(two)
                and all(abs(real(F(y)) - real(F(z))) <= mpf(10) ** (20 - DIGITS) and z == number(real(F(z)))
                        for y, z in zip(one, two)), f"{name}: {member}")
        again[block][member] = data[block][member]
    require(layout(again) == layout(data), f"{name}: the inputs or the form of the record")
    check_scales(m, r, x, data["scales"])
    second_derivation(m, r, x, data["scales"])
    limit = 0 if m.digits is None else mpf(10) ** (20 - DIGITS)
    metric, one = (m.overlap, unit(m.kr)) if limit == 0 else (reals(m.overlap), unit(m.kr))

    def small(a, what):
        require(peak(a) <= limit, f"{name}: {what}")

    for c in m.orbitals:
        small(combine(times(flip(c), metric, c), one, 1, -1), "orthonormal orbitals")
        if m.modes["dropped"][0]:
            small(times(flip(m.modes["dropped"][1]), c), "orbitals outside the kept modes")
    values = m.modes["kept"][0] + m.modes["dropped"][0]
    vectors = [a + b for a, b in zip(m.modes["kept"][1], m.modes["dropped"][1])]
    require(len(values) == m.k and all((real(y) >= real(m.cutoff)) == (p < m.kr) for p, y in enumerate(values)), f"{name}: the kept modes")
    small(combine(times(flip(vectors), vectors), unit(m.k), 1, -1), "orthonormal modes")
    small(combine(times(metric, vectors), [[y * v for y, v in zip(row, values)] for row in vectors], 1, -1), "the modes of the overlap")
    r.structure(m)
    relations(m, r, limit)
    agree(m, r, repeat, DIGITS - 20)
    same(m, x, Rotated(m, r).out, DIGITS - 20)
    conditions(m, r, x, limit)
    purpose(m, r, x)


def check_model(name, data):
    try:
        check_numbers(name, data)
    except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError, AttributeError, StopIteration) as error:
        raise Fault(f"{name}: a malformed model: {error!r}") from error


CLOSED = (("rhf-2-2", "uhf-closed"), ("rhf-residual", "uhf-closed-residual"))
OTHER_FOCK = (("rhf-dropped", "rhf-dropped-other-fock"), ("uhf-dropped", "uhf-dropped-other-fock"))


def between(records):
    """Relations between models, exact: one closed shell in both forms; two inputs with the same f and
    different F over the functions."""
    for one, two in CLOSED:
        if one in records and two in records:
            (_, r1, x1), (_, r2, x2) = (read_model(name, records[name]) for name in (one, two))
            total = combine(*x2.relaxed)
            require(x1.relaxed[0] == total and x1.omega == x2.omega and x1.truncation == x2.truncation and x1.shift == x2.shift
                    and (r1.reference, r1.doubles) == (r2.reference, r2.doubles) and x1.density[0] == x2.density[0] == x2.density[1]
                    and x1.asymmetry[0] == combine(*x2.asymmetry), f"{one}, {two}: the closed shell in two forms")
    for one, two in OTHER_FOCK:
        if one in records and two in records:
            (m, r1, x1), (m2, r2, x2) = (read_model(name, records[name]) for name in (one, two))
            for what in ("core", "y", "matrix", "z", "density", "coupling", "relaxed", "asymmetry", "omega", "shift"):
                require(getattr(x1, what) == getattr(x2, what), f"{one}, {two}: {what} must be equal")
            require(m.levels == m2.levels and m.orbitals == m2.orbitals and r1.correction == r2.correction and r1.theta == r2.theta,
                    f"{one}, {two}: the inputs over orbitals")
            kept, dropped = m.modes["kept"][1], m.modes["dropped"][1]
            expected, share = zeros(m.k, m.k), 3 - len(x1.density)
            for s in range(len(x1.density)):
                change = combine(x2.fock[s], x1.fock[s], 1, -1)
                require(peak(change) > 0 and peak(times(flip(kept), change, kept)) == 0 == peak(times(flip(dropped), change, dropped)),
                        f"{one}, {two}: F may differ in the coupling of kept and dropped modes only")
                # n + D over the functions, D summed over the spins for RHF
                weight = combine(x1.density[s], x1.relaxed[s], share, 1)
                expected = combine(expected, times(change, weight), 1, 2)
            require(peak(expected) > F(1, 1000) and combine(x2.truncation, x1.truncation, 1, -1) == expected, f"{one}, {two}: the change of M")


def check(path, jobs):
    with open(path, encoding="utf-8", newline="") as file:
        text = file.read()
    try:
        data = json.loads(text)
    except ValueError as error:
        raise Fault(f"no JSON document: {error}") from error
    require(isinstance(data, dict) and isinstance(data.get("models"), list), "the members of the file")
    require(text == text_of(data["models"]), "the format or the form of the file")
    names = list(all_models())
    require([x.get("name") if isinstance(x, dict) else None for x in data["models"]] == names, "the models of the file")
    with ProcessPoolExecutor(jobs) as pool:
        list(pool.map(check_model, names, data["models"]))
    precision(DIGITS)
    between(dict(zip(names, data["models"])))
    print(f"mp2-gradient-oracle: {len(names)} models of the response hold")


# ---- differences of energies: an experiment of its own, no fixture ---------------------------------------
STEP = F(1, 10**8)


def moved_model(m, change, x):
    """The model with S, h and the integrals moved by x along `change`."""
    out = copy.copy(m)
    s, h, g = change
    out.overlap, out.h = combine(m.overlap, s, 1, x), combine(m.h, h, 1, x)
    out.unique = {key: y + x * g[key] for key, y in m.unique.items()}
    return out


def derivative(m, r, x, change):
    """RSP-EQ-009 from the numbers that the fixture holds, over functions: P, D, Omega, M, amplitudes."""
    ds, dh, dg = reals(change[0]), reals(change[1]), full(change[2], m.k, real)
    share, k = 3 - len(x.density), range(m.k)
    trace = lambda a, b: sum((p * q for rows in zip(a, b) for p, q in zip(*rows)), mpf(0))
    p = [x.density[0], x.density[-1]]
    d = [[[y / share for y in row] for row in a] for a in (x.relaxed[0], x.relaxed[-1])]
    fields = focks(dh, dg, p)
    total = -trace(x.omega, ds)
    for s in SPINS:
        total += (trace(p[s], dh) + trace(p[s], fields[s])) / 2 + trace(d[s], fields[s])
    # 1/2 sum t <IJ||AB>^x, twice the sum over the unique amplitudes
    size, vectors = m.kr, [column for c in m.orbitals for column in flip(c)]
    halves = {}
    for ((i, j), (a, b)), t in r.amplitudes.items():
        for v, w, sign in ((a, b, 1), (b, a, -1)):
            if i // size == v // size and j // size == w // size:
                if (i, v) not in halves:
                    halves[i, v] = [[sum(vectors[i][e] * vectors[v][f] * dg[e][f][g][h] for e in k for f in k) for h in k] for g in k]
                total += 2 * sign * t * sum(vectors[j][g] * vectors[w][h] * halves[i, v][g][h] for g in k for h in k)
    # RSP-EQ-008
    (kept, u), (dropped, v) = m.modes["kept"], m.modes["dropped"]
    if dropped:
        one, two = times(flip(v), ds, u), times(flip(v), x.truncation, u)
        total += sum(one[b][a] * two[b][a] / (kept[a] - dropped[b]) for a in range(len(kept)) for b in range(len(dropped)))
    return total


def run_differences(task):
    """One direction of one model with 40 digits: orbitals optimized again at four points, formula of fourth
    order. The energies come from the iteration and the general amplitude equations alone."""
    name, direction = task
    precision(40)
    m = make(scf_models()[name])
    numbers = Numbers(f"difference/{name}/{direction}")

    def random(size):
        out = zeros(m.k, m.k)
        for p in range(m.k):
            for q in range(p + 1):
                out[p][q] = out[q][p] = numbers.part(size, 8)
        return out

    change = random(2), random(8), {key: numbers.part(4, 8) for key in m.unique}
    values = {}
    for step in (-2, -1, 0, 1, 2):
        point = moved_model(m, change, step * STEP)
        iterate(point, 40)
        r = Results(point, General(point))
        values[step] = r.reference + r.singles + r.doubles
        if step == 0:
            x = Rotated(point, r).out
            slope = derivative(point, r, x, change)
    found = (8 * (values[1] - values[-1]) - (values[2] - values[-2])) / (12 * real(STEP))
    return f"{name}, direction {direction}", slope, abs(found - slope)


def run_order(name):
    """RSP-EQ-109: orbitals turned by exp(-theta kappa), canonical ones made again. The error of the energy is of
    first order in theta, that of the corrected one of second order."""
    precision(DIGITS)
    m = make(scf_models()[name])
    iterate(m, DIGITS)
    r = Results(m, General(m))
    best, numbers = r.reference + r.doubles, Numbers(f"order/{name}")
    kappa = {(s, i, a): numbers.part(6, 4) for s in SPINS for i in range(m.n[s]) for a in range(m.n[s], m.kr)}
    errors = []
    for power in (60, 61, 62):
        angle, c = mpf(2) ** -power, []
        for s in SPINS:
            k, used = zeros(m.kr, m.kr), 0 if m.paired() else s
            for (t, i, a), y in kappa.items():
                if t == used:
                    k[a][i], k[i][a] = -angle * real(y), angle * real(y)
            term = whole = reals(unit(m.kr))
            for n in range(1, 40):
                term = [[y / n for y in row] for row in times(term, k)]
                whole = combine(whole, term)
            c.append(times(m.orbitals[s], whole))
        point = copy.copy(m)
        point.stationary = False
        finish(point, [(None, y) for y in c], focks(reals(m.h), full(m.unique, m.k, real), [density(c[s], m.n[s]) for s in SPINS]))
        q = Results(point, General(point))
        shift = Rotated(point, q).out.shift
        raw = q.reference + q.doubles - best
        errors.append((raw, raw + shift))
    ratios = [errors[j][w] / errors[j + 1][w] for w in (0, 1) for j in (0, 1)]
    return name, ratios


def differences(jobs, only=None):
    names = [name for name in scf_models() if not only or name in only]
    with ProcessPoolExecutor(jobs) as pool:
        orders = [pool.submit(run_order, name) for name in names]
        for text, slope, error in pool.map(run_differences, [(name, d) for name in names for d in (1, 2)]):
            print(f"{text}: derivative {mpmath.nstr(slope, 12)}, error {float(error):.1e} hartree", flush=True)
            require(error <= mpf(10) ** -26, f"{text}: the derivative")
        for order in orders:
            name, ratios = order.result()
            print(f"{name}: ratios {', '.join(mpmath.nstr(x, 8) for x in ratios)} for the raw and the corrected energy", flush=True)
            require(all(abs(x - y) <= mpf("0.01") for x, y in zip(ratios, (2, 2, 4, 4))), f"{name}: the order of an energy")
