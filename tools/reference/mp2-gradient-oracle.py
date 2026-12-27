#!/usr/bin/env python3
"""Independent verifier of the MP2 densities, milestone M10, part A.

docs/verification/mp2-gradients.md, "Independent verifier"; quantities of
docs/formulation/mp2/mp2-densities.md. Written before the production code of this part. It
imports nothing from MahoQC, neither a program nor another tool. Two parts derive the results in
different ways. They share the input of a model (h, integrals, orbitals, levels), the lists of
active columns and general helpers: matrix products, elimination, symmetry of the integrals:

  exact      fractions. The first-order function solves MP2-EQ-102 with MP2-EQ-009 between
             determinants, operators being applied one at a time; H0 is taken from energies of
             determinants with one electron more or less. D(0) is the expectation value of
             {P+ Q}, between the spaces <0|I+ A|Phi>. Theta is the difference of the
             two-electron term of MPG-EQ-001 with one coefficient of one orbital raised and
             lowered by one. No spin block, no division by levels, no equation MPG-EQ-002, 003.
  numerical  200 digits. Orbitals from an iteration of its own, dropped overlap modes, levels
             equal by symmetry. MP2-EQ-010 is solved as linear equations in spin orbitals turned
             at random inside the active occupied and the virtual spaces, where f is not
             diagonal; then MPG-EQ-002 and MPG-EQ-003, turned back.

RHF and UHF have no singles by definition, MPG-AS-001. Checks of every run, exit status 1 if one
fails: MPG-EQ-004 and MPG-EQ-005 (exactly, or to 180 digits), f formed again from h and the
integrals, the stationary conditions of the determinant, structural zeros, the active columns and
the number of amplitudes, what each model is there for; the numerical part on every exact model, to 185 digits; Theta of every numerical
model, its part outside the orbital space included, against differences of integrals as in the
exact part, for each orbital along one random change and along every dropped mode; a repetition of every numerical model with
240 digits, whose frames inside equal levels and modes are aligned before the comparison with
1/1000 of the 512-bit budgets of the plan. Those budgets are formed from the numbers of the
fixture and are not written.

Usage:
  mp2-gradient-oracle.py > modules/posthf/tests/data/mp2-densities.json     generate, --jobs N
  mp2-gradient-oracle.py --check FILE     inputs built again and compared, relations, metric, modes
                                          and the numerical part again from the numbers in FILE, to
                                          180 digits; a few seconds. Not the exact part, not the
                                          iterations and not the repetition
  mp2-gradient-oracle.py --compare FILE   generate everything again, compare the bytes
  mp2-gradient-oracle.py --model NAME     only this model; may be repeated
Exit status 77 if mpmath is missing. The bytes depend on basic arithmetic and square roots of
mpmath only, which round correctly, and on SHA-256 for the random integers.

Format: JSON by the profile of docs/design/input-output-schema.md; no input or output document of
a program. Counts, indices, seeds and the members of the first line below are JSON integers or
names. Every other number is a string: a fraction `p/q` or `p` in an exact model and in every
input (h, integrals, S, cutoff), otherwise a decimal rounded to 200 significant digits, zeros at
its end left out. Numerators and denominators have up to 175 digits, beyond the range of binary32:
scale both before the division. A decimal below 10^-190 is the rounding error of a zero in these
models and is `0`; one between 10^-190 and 10^-30 stops the program. Energies are in hartree. All
indices start at 0. A matrix is a list of COLUMNS.

  format, version, digits, repeated_digits, generator     version counts changes of this format or
                                                          of the models
  models[]:
    name, note, seed   the seed of its random integers; those of the exact open shells were
                       chosen so that the adjusted integrals stay small
    exact              true for fractions
    reference          rhf, uhf or rohf
    stationary         whether the determinant solves its Hartree-Fock equations. If not, f_ia is
                       not zero also for RHF and UHF, which nevertheless have no singles
    functions, orbital_count        K and K_r
    overlap, one_electron           [p, q, x] with p >= q, nonzero elements of S and h
    repulsion          [p, q, r, s, x], (pq|rs) with p >= q, r >= s, (p, q) >= (r, s); one of the
                       eight equal elements, zeros left out
    overlap_modes      cutoff; kept (at least the cutoff) and dropped, each with values and
                       vectors (K rows, orthonormal without S) of S
    common_orbitals    ROHF: closed, open, virtual columns; null otherwise
    spins[]            one entry `both` for RHF, otherwise `alpha`, `beta`:
      occupied         number of occupied columns of this spin (RHF: of one spin); they come first
      frozen           numbers of the frozen columns, ascending, all below `occupied`, not always
                       the first ones
      levels           K_r numbers, the diagonal of f; they need not ascend
      orbitals         K_r columns with K rows, f diagonal inside the occupied and the virtual
                       space; for ROHF semicanonical orbitals
      correction       D(0), K_r x K_r, over these orbitals
      theta            Theta, K_r columns with one row for each function
                       For RHF both matrices are SUMS over the two spins
    energies           reference (without nuclear repulsion), singles E_S, doubles E_D
    amplitudes         null if two active occupied or two virtual levels of one spin are equal.
                       Otherwise every active amplitude, zeros included, by column numbers of
                       the own spin, ascending:
      alpha, beta      ROHF: [i, a, x], t_i^a
      alpha_alpha, beta_beta   [i, j, a, b, x] with i < j, a < b, antisymmetric in both pairs,
                       so zero for i = j or a = b
      alpha_beta       [i, j, a, b, x], i, a of alpha, j, b of beta. For RHF this is the only
                       block, the bare t_ij^ab = (ia|jb) / (e_i + e_j - e_a - e_b)

The scales K, L, M, gamma and cond_r of the budgets follow from these numbers: L from the levels
(f is diagonal there) and one, M from L and the integrals, gamma from the levels and the frozen
columns, cond_r from the kept modes. Where nothing is active or virtual there may be no gap; then
D(0) and Theta are exactly zero.
"""

import argparse
import copy
import hashlib
import itertools
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

try:
    import mpmath
    from mpmath import mpf
except ImportError:
    mpmath = None

VERSION = 1
FORMAT = "mahoqc-mp2-densities-reference"
DIGITS, REPEATED = 200, 240
SPINS = (0, 1)
NAMES = ("alpha", "beta")
PAIRS = {"alpha_alpha": (0, 0), "beta_beta": (1, 1), "alpha_beta": (0, 1)}


class Fault(Exception):
    """A check that does not hold."""


def require(ok, what):
    if not ok:
        raise Fault(what)


# ---- numbers and matrices, for fractions and for mpmath alike ----------------------------
class Numbers:
    """Reproducible integers: SHA-256 of a seed and a counter. No library generator, whose
    sequence could change with the version of Python."""

    def __init__(self, seed):
        self.seed, self.count = seed, 0

    def integer(self, low, high):
        self.count += 1
        digest = hashlib.sha256(f"{self.seed}/{self.count}".encode()).digest()
        return low + int.from_bytes(digest[:8], "big") % (high - low + 1)

    def part(self, size, scale):
        return F(self.integer(-size, size), scale)


def zeros(n, m):
    return [[0] * m for _ in range(n)]


def unit(n):
    return [[int(p == q) for q in range(n)] for p in range(n)]


def flip(a):
    return [list(row) for row in zip(*a)]


def times(a, *others):
    for b in others:
        columns = flip(b)
        a = [[sum(x * y for x, y in zip(row, column)) for column in columns] for row in a]
    return a


def combine(a, b, x=1, y=1):
    return [[x * p + y * q for p, q in zip(*rows)] for rows in zip(a, b)]


def columns(a, chosen):
    return [[row[p] for p in chosen] for row in a]


def direct(*blocks):
    """The block-diagonal matrix."""
    size = sum(len(b) for b in blocks)
    out, at = zeros(size, size), 0
    for b in blocks:
        for p, row in enumerate(b):
            out[at + p][at : at + len(b)] = row
        at += len(b)
    return out


def peak(a):
    return max((abs(x) for row in a for x in row), default=0)


def solve(rows, right):
    """A square linear system by elimination with the largest pivot of each column."""
    n = len(rows)
    rows, right = [list(row) for row in rows], list(right)
    for j in range(n):
        best = max(range(j, n), key=lambda i: abs(rows[i][j]))
        require(rows[best][j] != 0, "a singular linear system")
        rows[j], rows[best], right[j], right[best] = rows[best], rows[j], right[best], right[j]
        head = [(k, rows[j][k]) for k in range(j, n) if rows[j][k]]
        for i in range(j + 1, n):
            if rows[i][j]:
                factor = rows[i][j] / head[0][1]
                for k, x in head:
                    rows[i][k] -= factor * x
                right[i] -= factor * right[j]
    out = [0] * n
    for j in reversed(range(n)):
        value = right[j] - sum(rows[j][k] * out[k] for k in range(j + 1, n) if rows[j][k])
        out[j] = value / rows[j][j]
    return out


def turned(n, numbers):
    """A rational orthogonal matrix with determinant one, a product of plane rotations."""
    out = [[F(x) for x in row] for row in unit(n)]
    for p, q in itertools.combinations(range(n), 2):
        if n > 3 and numbers.integer(0, 2) == 0:
            continue
        c, s = ((F(3, 5), F(4, 5)), (F(4, 5), F(-3, 5)), (F(5, 13), F(12, 13)))[numbers.integer(0, 2)]
        for row in out:
            row[p], row[q] = c * row[p] - s * row[q], s * row[p] + c * row[q]
    return out


# ---- integrals over the functions ----------------------------------------------------------
def key_of(p, q, r, s):
    """The representative of the eight equal integrals (pq|rs) of real functions."""
    return max((max(p, q), min(p, q)), (max(r, s), min(r, s))) + min((max(p, q), min(p, q)), (max(r, s), min(r, s)))


def keys(k):
    return sorted({key_of(*x) for x in itertools.product(range(k), repeat=4)})


def full(unique, k, convert=lambda x: x):
    """unique dictionary -> nested lists g[p][q][r][s]."""
    table = {key: convert(x) for key, x in unique.items()}
    zero = convert(F(0))
    return [[[[table.get(key_of(p, q, r, s), zero) for s in range(k)] for r in range(k)] for q in range(k)] for p in range(k)]


def coulomb(g, d):
    k = range(len(d))
    return [[sum(g[p][q][r][s] * d[r][s] for r in k for s in k) for q in k] for p in k]


def exchange(g, d):
    k = range(len(d))
    return [[sum(g[p][r][q][s] * d[r][s] for r in k for s in k) for q in k] for p in k]


def focks(h, g, densities):
    """SCF-EQ-001 and UHF-EQ-001: the physical Fock matrix of each spin over the functions."""
    whole = combine(h, coulomb(g, combine(*densities)))
    return [combine(whole, exchange(g, d), 1, -1) for d in densities]


def density(c, n):
    occupied = columns(c, range(n))
    return times(occupied, flip(occupied)) if n else zeros(len(c), len(c))


class Model:
    """The input of one case. h and the unique integrals are fractions; orbitals and levels are
    fractions in the exact part and mpf in the other. Occupied columns come before virtual ones;
    `frozen` are column numbers of each spin."""

    def __init__(self, name, method, note, n, frozen, h, unique, overlap=None, **more):
        self.name, self.method, self.note, self.n = name, method, note, n
        self.frozen = [sorted(x) for x in frozen]
        self.h, self.unique, self.k = h, unique, len(h)
        self.overlap = overlap or [[F(x) for x in row] for row in unit(self.k)]
        self.seed = self.common = self.orbitals = self.levels = self.modes = None
        self.cutoff, self.stationary, self.digits = F(1, 2), True, None
        self.__dict__.update(more)

    @property
    def kr(self):
        return len(self.orbitals[0][0])

    def active(self, spin):
        """Active occupied and virtual columns."""
        return [i for i in range(self.n[spin]) if i not in self.frozen[spin]], list(range(self.n[spin], self.kr))

    def degenerate(self, near=0):
        """Whether two active occupied or two virtual levels of one spin are equal."""
        return any(
            abs(self.levels[s][p] - self.levels[s][q]) <= near
            for s in SPINS for space in self.active(s) for p, q in itertools.combinations(space, 2))

    def paired(self):
        return self.method == "rhf"


# ---- exact models --------------------------------------------------------------------------
def repulsion(k, numbers, scale=8):
    return {key: numbers.part(4, scale) for key in keys(k)}


def adjust(unique, k, difference, target):
    """Change some integrals so that the exchange matrix of `difference` is `target`: linear
    equations for the integrals, solved with the largest pivots so that the changes are small.
    With one h for both spins the Fock matrices differ by this exchange matrix only."""
    lines = list(itertools.combinations_with_replacement(range(k), 2))
    order = keys(k)
    place = {key: j for j, key in enumerate(order)}
    now = exchange(full(unique, k), difference)
    rows = []
    for p, q in lines:
        row = [F(0)] * len(order)
        for r, s in itertools.product(range(k), repeat=2):
            row[place[key_of(p, r, q, s)]] += difference[r][s]
        rows.append(row + [target[p][q] - now[p][q]])
    left, chosen = list(range(len(rows))), []
    while left:
        i, j = max(((i, j) for i in left for j in range(len(order))), key=lambda at: abs(rows[at[0]][at[1]]))
        require(rows[i][j] != 0, "the integrals cannot be adjusted")
        head = [x / rows[i][j] for x in rows[i]]
        rows[i] = head
        for other in range(len(rows)):
            if other != i and rows[other][j]:
                factor = rows[other][j]
                rows[other] = [x - factor * y for x, y in zip(rows[other], head)]
        left.remove(i)
        chosen.append((i, j))
    out = dict(unique)
    for i, j in chosen:
        out[order[j]] += rows[i][-1]
    return out


def prescribed(name, method, note, seed, n, frozen, orbitals, levels, couplings, **more):
    """A determinant with the given orbitals of each spin, over which its Fock matrix has the
    given levels and, between occupied and virtual orbitals, the given couplings. h and a few of
    the random integrals are chosen for that."""
    k, numbers = len(orbitals[0]), Numbers(f"{seed}/integrals")
    operators = []
    for s in SPINS:
        f = zeros(k, k)
        for p in range(k):
            f[p][p] = F(levels[s][p])
        for i, a in itertools.product(range(n[s]), range(n[s], k)):
            f[i][a] = f[a][i] = couplings[s][i][a - n[s]]
        operators.append(times(orbitals[s], f, flip(orbitals[s])))
    unique = repulsion(k, numbers)
    densities = [density(orbitals[s], n[s]) for s in SPINS]
    difference = combine(*densities, 1, -1)
    if peak(difference):
        unique = adjust(unique, k, difference, combine(operators[1], operators[0], 1, -1))
    field = focks(zeros(k, k), full(unique, k), densities)
    h = combine(operators[0], field[0], 1, -1)
    require(h == combine(operators[1], field[1], 1, -1), f"{name}: one h for both spins")
    return Model(name, method, note, n, frozen, h, unique, orbitals=orbitals, seed=seed,
                 levels=[[F(x) for x in row] for row in levels],
                 modes={"kept": ([F(1)] * k, [[F(x) for x in row] for row in unit(k)]), "dropped": ([], [[] for _ in range(k)])}, **more)


def nothing(n, k):
    return [[[F(0)] * (k - x) for _ in range(x)] for x in n]


def unrestricted(name, note, seed, n, frozen, levels, coupled=False):
    """UHF: independent orbitals of the spins, so that no occupied space contains the other."""
    k, numbers = len(levels[0]), Numbers(f"{seed}/orbitals")
    orbitals = [turned(k, numbers) for _ in SPINS]
    couplings = nothing(n, k)
    if coupled:
        couplings = [[[numbers.part(3, 4) or F(1, 4) for _ in row] for row in block] for block in couplings]
    return prescribed(name, "uhf", note, seed, n, frozen, orbitals, levels, couplings, stationary=not coupled)


def open_shell(name, note, seed, n, frozen, levels, stationary=True):
    """ROHF: common orbitals, closed, open, virtual, and the semicanonical orbitals of each spin
    made from them. If stationary only f_cv(alpha) = -f_cv(beta) is not zero, CC-EQ-026."""
    k, numbers = len(levels[0]), Numbers(f"{seed}/orbitals")
    common = turned(k, numbers)
    closed_virtual = [[numbers.part(3, 4) or F(1, 2) for _ in range(k - n[0])] for _ in range(n[1])]
    orbitals, couplings = [], []
    for s in SPINS:
        occupied, virtual = turned(n[s], numbers), turned(k - n[s], numbers)
        block = [[F(0)] * (k - n[s]) for _ in range(n[s])]
        for i, a in itertools.product(range(n[1]), range(k - n[0])):
            block[i][a + n[0] - n[s]] = closed_virtual[i][a] * (1 if s == 0 else -1)
        if not stationary:
            block = [[x + numbers.part(2, 4) for x in row] for row in block]
        orbitals.append(times(common, direct(occupied, virtual)))
        couplings.append(times(flip(occupied), block, virtual) if n[s] and k > n[s] else block)
    return prescribed(name, "rohf", note, seed, n, frozen, orbitals, levels, couplings, common=common, stationary=stationary)


def closed_shell(name, note, seed, n, frozen, levels, coupled=False, method="rhf"):
    k, numbers = len(levels), Numbers(f"{seed}/orbitals")
    common = turned(k, numbers)
    coupling = [[(numbers.part(3, 4) or F(1, 4)) if coupled else F(0) for _ in range(k - n)] for _ in range(n)]
    return prescribed(name, method, note, seed, (n, n), (frozen, frozen), [common] * 2, [levels] * 2, [coupling] * 2,
                      common=common if method == "rohf" else None, stationary=not coupled)


def exact_models():
    """name -> maker. The frozen orbitals have the lowest levels, but are not the first columns."""
    five = [-4, -9, -5, 2, 3], [-8, -3, 1, 2, 4]
    late = [-4, -5, -9, 2, 3], [-3, -8, 1, 2, 4]
    six = [-4, -9, -6, -3, 2, 3], [-3, -8, 1, 2, 3, 5]
    four = [-6, -4, 2, 3], [-5, 1, 2, 4]
    same = [-5, -3, 1, 2]
    makers = [
        (open_shell, "rohf-3-2", "(3,2), stationary, nothing frozen", 108, (3, 2), ((), ()), five),
        (open_shell, "rohf-3-2-core", "(3,2), one frozen orbital, not the first column", 62, (3, 2), ((2,), (1,)), late),
        (open_shell, "rohf-unequal-cores", "(3,2), two alpha orbitals and one beta orbital frozen", 81, (3, 2), ((1, 2), (0,)), five),
        (open_shell, "rohf-two-open", "(4,2), two open orbitals", 2, (4, 2), ((), ()), six),
        (open_shell, "rohf-singles-only", "(2,1), one frozen: alpha singles only", 72, (2, 1), ((0,), (0,)), four),
        (open_shell, "rohf-no-alpha-virtual", "(4,2) in four orbitals", 51, (4, 2), ((), ()), ([-6, -4, -3, -2], [-5, -3, 1, 2])),
        (open_shell, "rohf-all-frozen", "(2,1), every electron frozen", 63, (2, 1), ((0, 1), (0,)), four),
        (open_shell, "rohf-not-stationary", "(3,2), every f_ia not zero, one frozen", 125, (3, 2), ((1,), (0,)), five, False),
        (open_shell, "rohf-degenerate", "(3,2), equal active levels, occupied and virtual", 153, (3, 2), ((), ()),
         ([-9, -4, -4, 2, 2], [-3, -3, 1, 1, 4])),
        (unrestricted, "uhf-3-2", "(3,2), stationary, nothing frozen", 108, (3, 2), ((), ()), five),
        (unrestricted, "uhf-3-2-core", "(3,2), one frozen orbital, not the first column", 145, (3, 2), ((2,), (1,)), late),
        (unrestricted, "uhf-unequal-cores", "(3,2), one alpha orbital frozen, no beta orbital", 60, (3, 2), ((1,), ()), five),
        (unrestricted, "uhf-not-stationary", "(3,2), every f_ia not zero, one frozen; no singles by definition", 36, (3, 2),
         ((1,), (0,)), five, True),
        (unrestricted, "uhf-no-beta", "(3,0), no beta electron", 117, (3, 0), ((), ()), ([-4, -9, -5, 2, 3], [1, 2, 3, 4, 5])),
        (unrestricted, "uhf-beta-frozen", "(3,2), every beta orbital frozen", 105, (3, 2), ((), (0, 1)), five),
        (closed_shell, "uhf-no-virtual", "(2,2) in two orbitals", 17, 2, (), [-3, -2], False, "uhf"),
        (closed_shell, "rhf-2-2", "(2,2), stationary", 21, 2, (), same + [4]),
        (closed_shell, "rhf-core", "(3,3), one frozen orbital, not the first column", 22, 3, (1,), [-4, -9, -5, 2, 3]),
        (closed_shell, "rhf-not-stationary", "(2,2), f_ia not zero; no singles by definition", 23, 2, (), same, True),
        (closed_shell, "rohf-closed", "the determinant of rhf-not-stationary as ROHF, with singles", 23, 2, (), same, True, "rohf"),
    ]
    return {maker[1]: maker for maker in makers}


# ---- the exact part: operators on determinants ----------------------------------------------
# A determinant is a bit pattern, spin orbital P = p + spin K_r. Operators are applied one at a
# time, each with the parity of the electrons below it.
def lower(state, p):
    return {bits ^ 1 << p: -x if (bits & (1 << p) - 1).bit_count() & 1 else x for bits, x in state.items() if bits >> p & 1}


def upper(state, p):
    return {bits | 1 << p: -x if (bits & (1 << p) - 1).bit_count() & 1 else x for bits, x in state.items() if not bits >> p & 1}


def add_to(out, state, factor=1):
    for bits, x in state.items():
        out[bits] = out.get(bits, 0) + factor * x


def inner(bra, ket):
    return sum((x * ket[bits] for bits, x in bra.items() if bits in ket), F(0))


class Repulsion:
    """(xy|zw) over any four orbitals given as vectors, by direct summation in integers with a
    common denominator. The half that belongs to a pair is kept."""

    def __init__(self, g, k):
        self.scale = math.lcm(*(x.denominator for a in g for b in a for c in b for x in c))
        self.g = [[[[int(x * self.scale) for x in c] for c in b] for b in a] for a in g]
        self.k, self.halves = range(k), {}

    def half(self, x, y):
        if (x, y) not in self.halves:
            pairs = [(p, q, x[p] * y[q]) for p in self.k for q in self.k if x[p] * y[q]]
            self.halves[x, y] = [[sum(c * self.g[p][q][r][s] for p, q, c in pairs) for s in self.k] for r in self.k]
        return self.halves[x, y]

    def __call__(self, x, y, z, w):
        half = self.half(x, y)
        return sum(half[r][s] * z[r] * w[s] for r in self.k for s in self.k)


class Exact:
    """Everything of one model from operators and from integrals over changed orbitals."""

    def __init__(self, m):
        self.m, self.size = m, m.kr
        self.vectors, self.scale = [], 1
        self.scale = math.lcm(*(x.denominator for c in m.orbitals for row in c for x in row))
        for s in SPINS:
            self.vectors += [tuple(int(x * self.scale) for x in column) for column in flip(m.orbitals[s])]
        self.spin = [s for s in SPINS for _ in range(m.kr)]
        self.repulsion = Repulsion(full(m.unique, m.k), m.k)
        self.unit = F(1, self.repulsion.scale * self.scale**4)
        self.reference = {sum(1 << s * m.kr + i for s in SPINS for i in range(m.n[s])): F(1)}
        self.h = [times(flip(c), m.h, c) for c in m.orbitals]
        self.energy = inner(self.reference, self.hamiltonian(self.reference))
        self.first_order()

    def element(self, p, q, r, s):
        """(pq|rs) over spin orbitals, chemists' order; zero unless the spins agree."""
        if self.spin[p] != self.spin[q] or self.spin[r] != self.spin[s]:
            return 0
        return self.unit * self.repulsion(*(self.vectors[x] for x in (p, q, r, s)))

    def hamiltonian(self, state):
        """sum h P+ Q + 1/2 sum (PR|QS) P+ Q+ S R, electronic."""
        out, k = {}, range(2 * self.size)
        for q in k:
            for p in range(self.spin[q] * self.size, (self.spin[q] + 1) * self.size):
                x = self.h[self.spin[q]][p % self.size][q % self.size]
                if x:
                    add_to(out, upper(lower(state, q), p), x)
        for r, s in itertools.permutations(k, 2):
            empty = lower(lower(state, r), s)
            if empty:
                for p, q in itertools.permutations(k, 2):
                    if self.spin[p] == self.spin[r] and self.spin[q] == self.spin[s]:
                        raised = upper(upper(empty, q), p)
                        if raised:
                            add_to(out, raised, self.element(p, r, q, s) / 2)
        return {bits: x for bits, x in out.items() if x}

    def fock(self):
        """f inside the spaces: the energies of determinants with one electron more or less."""
        (base,) = self.reference
        f = {}
        for spin in SPINS:
            space = range(spin * self.size, (spin + 1) * self.size)
            for q in space:
                filled = bool(base >> q & 1)
                state = lower(self.reference, q) if filled else upper(self.reference, q)
                image = self.hamiltonian(state)
                for p in space:
                    if bool(base >> p & 1) == filled:
                        bra = lower(self.reference, p) if filled else upper(self.reference, p)
                        value = inner(bra, image) - (self.energy if p == q else 0)
                        f[p, q] = -value if filled else value
        return f

    def first_order(self):
        """MP2-EQ-102 with MP2-EQ-009 between determinants: (H0 - E) Phi = -Q W |0>, with Q on
        active holes and unchanged spin populations. For RHF and UHF Q contains no singles
        (MPG-AS-001)."""
        m, size = self.m, self.size
        (base,) = self.reference
        holes = [s * size + i for s in SPINS for i in m.active(s)[0]]
        particles = [s * size + a for s in SPINS for a in m.active(s)[1]]
        self.places = {}
        for rank in (1, 2) if m.method == "rohf" else (2,):
            for down in itertools.combinations(holes, rank):
                for up in itertools.combinations(particles, rank):
                    if sum(self.spin[p] for p in down) == sum(self.spin[p] for p in up):
                        state = self.reference
                        for p in down:
                            state = lower(state, p)
                        for p in reversed(up):
                            state = upper(state, p)
                        ((bits, sign),) = state.items()
                        self.places[bits] = down, up, sign
        self.f = self.fock()
        for spin in SPINS:
            for p, q in itertools.product(range(size), repeat=2):
                x = self.f.get((spin * size + p, spin * size + q))
                require(x is None or x == (m.levels[spin][p] if p == q else 0), f"{m.name}: the orbitals are not semicanonical")
        order = list(self.places)
        images = []
        for bits in order:
            image = {}
            for (p, q), x in self.f.items():
                if x:
                    add_to(image, upper(lower({bits: F(1)}, q), p), x)
            shift = sum(self.f[p, p] for p in range(2 * size) if base >> p & 1)
            add_to(image, {bits: F(1)}, -shift)
            images.append(image)
        self.source = self.hamiltonian(self.reference)
        rows = [[image.get(bits, F(0)) for image in images] for bits in order]
        found = solve(rows, [-self.source.get(bits, F(0)) for bits in order])
        self.phi = dict(zip(order, found))

    def energies(self):
        """<0|W|Phi>, singles and doubles apart."""
        return [sum((x * self.source.get(bits, 0) for bits, x in self.phi.items() if len(self.places[bits][0]) == rank), F(0))
                for rank in (1, 2)]

    def amplitudes(self):
        """(holes, particles) -> amplitude, holes and particles ascending."""
        return {self.places[bits][:2]: self.places[bits][2] * x for bits, x in self.phi.items()}

    def correction(self):
        """<Phi|{P+ Q}|Phi> inside the spaces and <0|I+ A|Phi> between them, for each spin."""
        (base,) = self.reference
        norm, out = inner(self.phi, self.phi), []
        for spin in SPINS:
            d = zeros(self.size, self.size)
            for p, q in itertools.product(range(self.size), repeat=2):
                left, right = spin * self.size + p, spin * self.size + q
                filled = [bool(base >> x & 1) for x in (left, right)]
                if filled[0] == filled[1]:
                    d[p][q] = inner(self.phi, upper(lower(self.phi, right), left)) - (norm if p == q and filled[0] else 0)
                elif filled[0]:
                    d[p][q] = d[q][p] = inner(self.reference, upper(lower(self.phi, right), left))
            out.append(d)
        return out

    def theta(self):
        """The change of 1/2 sum t <IJ||AB> with each coefficient of each orbital, amplitudes
        kept: half the difference of its values with the coefficient raised and lowered by one.
        Every integral holds an orbital at most once, so that this is exact."""
        doubles = {place: x for place, x in self.amplitudes().items() if len(place[0]) == 2 and x}
        out = []
        for spin in SPINS:
            t = zeros(self.m.k, self.size)
            for p in range(self.size):
                changed = spin * self.size + p
                touched = [(down, up, x) for (down, up), x in doubles.items() if changed in down + up]
                for mu in range(self.m.k):
                    values = []
                    for step in (self.scale, -self.scale):
                        vectors = list(self.vectors)
                        vectors[changed] = tuple(x + step * (nu == mu) for nu, x in enumerate(vectors[changed]))
                        values.append(self.functional(touched, vectors))
                    t[mu][p] = (values[0] - values[1]) / 2 * self.unit
            out.append(t)
        return out

    def functional(self, doubles, vectors):
        """1/2 sum over ordered I, J, A, B is twice the sum over the unique ones."""
        total = F(0)
        for (i, j), (a, b), x in doubles:
            value = 0
            if self.spin[i] == self.spin[a]:
                value += self.repulsion(vectors[i], vectors[a], vectors[j], vectors[b])
            if self.spin[i] == self.spin[b]:
                value -= self.repulsion(vectors[i], vectors[b], vectors[j], vectors[a])
            total += 2 * x * value
        return total


# ---- the numerical part: general spin-orbital equations in turned orbitals --------------------
def precision(digits):
    """The working precision in bits, set directly: it must not depend on a rule of the library."""
    mpmath.mp.prec = digits * 3322 // 1000 + 4


def real(x):
    return mpf(x.numerator) / x.denominator if isinstance(x, F) else mpf(x)


def reals(a):
    return [[real(x) for x in row] for row in a]


def eigen(a):
    """Eigenvalues, ascending, and vectors (columns) of a symmetric matrix by cyclic plane
    rotations. The sign is fixed by the first component that is not small."""
    n = len(a)
    a, v = [list(row) for row in a], reals(unit(n))
    small = mpf(2) ** (-mpmath.mp.prec - 8)
    for _ in range(200):
        size = peak(a)
        done = True
        for p, q in itertools.combinations(range(n), 2):
            if abs(a[p][q]) <= small * size:
                a[p][q] = a[q][p] = mpf(0)
                continue
            done = False
            ratio = (a[q][q] - a[p][p]) / (2 * a[p][q])
            t = (1 if ratio >= 0 else -1) / (abs(ratio) + mpmath.sqrt(ratio * ratio + 1))
            c = 1 / mpmath.sqrt(t * t + 1)
            s = t * c
            for row in a:
                row[p], row[q] = c * row[p] - s * row[q], s * row[p] + c * row[q]
            a[p], a[q] = [c * x - s * y for x, y in zip(a[p], a[q])], [s * x + c * y for x, y in zip(a[p], a[q])]
            for row in v:
                row[p], row[q] = c * row[p] - s * row[q], s * row[p] + c * row[q]
            a[p][q] = a[q][p] = mpf(0)
        if done:
            break
    require(done, "the plane rotations do not converge")
    order = sorted(range(n), key=lambda p: a[p][p])
    for p in order:
        lead = next(x for x in (row[p] for row in v) if abs(x) > mpf(10) ** -20)
        if lead < 0:
            for row in v:
                row[p] = -row[p]
    return [a[p][p] for p in order], columns(v, order)


def turned_real(n, numbers):
    """A dense orthogonal matrix, (1 + A)^-1 (1 - A) with a random antisymmetric A."""
    if n < 2:
        return reals(unit(n))
    a = zeros(n, n)
    for p, q in itertools.combinations(range(n), 2):
        a[p][q] = mpf(numbers.integer(1, 9) * (1 if numbers.integer(0, 1) else -1)) / 7
        a[q][p] = -a[p][q]
    plus, minus = combine(reals(unit(n)), a), combine(reals(unit(n)), a, 1, -1)
    return flip([solve(plus, column) for column in flip(minus)])


class General:
    """Densities of one model from MP2-EQ-010, MPG-EQ-002 and MPG-EQ-003 in the orbitals of all
    spins together. They are solved in orbitals turned at random inside the active occupied and
    inside the virtual space of each spin, where f is not diagonal, and turned back."""

    def __init__(self, m):
        self.m, self.size = m, m.kr
        numbers = Numbers(f"turn/{m.name}")
        self.turn, orbitals = [], []
        for s in SPINS:
            occupied, virtual = m.active(s)
            r = reals(unit(self.size))
            for space in (occupied, virtual):
                for p, row in zip(space, turned_real(len(space), numbers)):
                    for q, x in zip(space, row):
                        r[p][q] = x
            self.turn.append(r)
            orbitals.append(times(reals(m.orbitals[s]), r))
        self.g = full(m.unique, m.k, real)
        self.h = reals(m.h)
        densities = [density(reals(m.orbitals[s]), m.n[s]) for s in SPINS]
        self.fock_ao = focks(self.h, self.g, densities)
        self.f = [times(flip(c), f, c) for c, f in zip(orbitals, self.fock_ao)]
        self.reference = sum(
            (x * (p + q) for s in SPINS for a, b, c in zip(densities[s], self.h, self.fock_ao[s]) for x, p, q in zip(a, b, c)), mpf(0)) / 2
        self.holes = [(s, i) for s in SPINS for i in m.active(s)[0]]
        self.particles = [(s, a) for s in SPINS for a in m.active(s)[1]]
        self.blocks = self.charges(orbitals)
        self.solve_singles()
        self.solve_doubles()

    def charges(self, orbitals):
        """(mu p|j b) for the spin of p and that of j b, for every orbital p."""
        k, out = range(self.m.k), {}
        for t in SPINS:
            occupied, virtual = self.m.active(t)
            for j, b in itertools.product(occupied, virtual):
                pair = [[orbitals[t][r][j] * orbitals[t][s][b] for s in k] for r in k]
                matrix = [[sum(self.g[p][q][r][s] * pair[r][s] for r in k for s in k) for q in k] for p in k]
                for spin in SPINS:
                    half = times(matrix, orbitals[spin])
                    out[spin, t, j, b] = half, times(flip(orbitals[spin]), half)
        return out

    def charge(self, row, p, j, b):
        """(row p|j b). `row` is an orbital (spin, number) or a function (spin, number, None)."""
        if row[0] != p[0] or j[0] != b[0]:
            return mpf(0)
        return self.blocks[p[0], j[0], j[1], b[1]][len(row) == 2][row[1]][p[1]]

    def hole(self, row, j, a, b):
        """<row J||A B>."""
        return self.charge(row, a, j, b) - self.charge(row, b, j, a)

    def particle(self, row, i, j, b):
        """<I J||row B> = (I row|J B) - (I B|J row) = (row I|J B) - (row J|I B)."""
        return self.charge(row, i, j, b) - self.charge(row, j, i, b)

    def fock(self, p, q):
        return self.f[p[0]][p[1]][q[1]] if p[0] == q[0] else mpf(0)

    def solve_singles(self):
        """First line of MP2-EQ-010. No singles for RHF and UHF, MPG-AS-001."""
        self.singles = {}
        if self.m.method != "rohf":
            return
        names = [(i, a) for i in self.holes for a in self.particles if i[0] == a[0]]
        rows = [[(self.fock(i, j) if a == b else 0) - (self.fock(a, b) if i == j else 0) for j, b in names] for i, a in names]
        self.singles = dict(zip(names, solve(rows, [self.fock(i, a) for i, a in names])))

    def solve_doubles(self):
        """Second line of MP2-EQ-010 for I < J, A < B; the spin populations are kept."""
        self.doubles = {}
        for spins in PAIRS.values():
            names = [(i, j, a, b) for i, j in itertools.combinations(self.holes, 2) for a, b in itertools.combinations(self.particles, 2)
                     if (i[0], j[0]) == spins == (a[0], b[0])]
            place = {name: x for x, name in enumerate(names)}
            rows = [[mpf(0)] * len(names) for _ in names]

            def term(row, i, j, a, b, x):
                sign = (1 if i < j else -1) * (1 if a < b else -1)
                key = (*sorted((i, j)), *sorted((a, b)))
                if i != j and a != b and key in place:
                    row[place[key]] += sign * x

            for row, (i, j, a, b) in zip(rows, names):
                for x in self.holes:
                    term(row, x, j, a, b, self.fock(i, x))
                    term(row, i, x, a, b, self.fock(j, x))
                for x in self.particles:
                    term(row, i, j, x, b, -self.fock(a, x))
                    term(row, i, j, a, x, -self.fock(b, x))
            for (i, j, a, b), x in zip(names, solve(rows, [self.hole(i, j, a, b) for i, j, a, b in names])):
                for down, up, sign in (((i, j), (a, b), 1), ((j, i), (a, b), -1), ((i, j), (b, a), -1), ((j, i), (b, a), 1)):
                    self.doubles[down + up] = sign * x

    def energies(self):
        """MP2-EQ-011, singles and doubles apart."""
        return [sum((x * self.fock(i, a) for (i, a), x in self.singles.items()), mpf(0)),
                sum((x * self.hole(i, j, a, b) for (i, j, a, b), x in self.doubles.items()), mpf(0)) / 4]

    def back(self, spin, p, q, x, out):
        """Add x to element p, q of a matrix over the turned orbitals, given in those of the model."""
        r = self.turn[spin]
        for u in range(self.size):
            if r[u][p]:
                for v in range(self.size):
                    if r[v][q]:
                        out[u][v] += r[u][p] * r[v][q] * x

    def correction(self):
        """MPG-EQ-002."""
        turned = [zeros(self.size, self.size) for _ in SPINS]
        for (i, k, a, b), x in self.doubles.items():
            for j in self.holes:
                if j[0] == i[0] and (j, k, a, b) in self.doubles:
                    turned[i[0]][i[1]][j[1]] -= x * self.doubles[j, k, a, b] / 2
            for c in self.particles:
                if c[0] == a[0] and (i, k, c, b) in self.doubles:
                    turned[a[0]][a[1]][c[1]] += x * self.doubles[i, k, c, b] / 2
        for (i, a), x in self.singles.items():
            s = i[0]
            for j in self.holes:
                if j[0] == s:
                    turned[s][i[1]][j[1]] -= x * self.singles[j, a]
            for b in self.particles:
                if b[0] == s:
                    turned[s][a[1]][b[1]] += x * self.singles[i, b]
            turned[s][i[1]][a[1]] += x
            turned[s][a[1]][i[1]] += x
        out = [zeros(self.size, self.size) for _ in SPINS]
        for s in SPINS:
            for p, q in itertools.product(range(self.size), repeat=2):
                if turned[s][p][q]:
                    self.back(s, p, q, turned[s][p][q], out[s])
        return out

    def theta(self):
        """MPG-EQ-003 with a function in place of R."""
        out = []
        for s in SPINS:
            t = zeros(self.m.k, self.size)
            for (i, j, a, b), x in self.doubles.items():
                for mu in range(self.m.k):
                    row = (s, mu, None)
                    if i[0] == s:
                        t[mu][i[1]] += x * self.hole(row, j, a, b)
                    if a[0] == s:
                        t[mu][a[1]] += x * self.particle(row, i, j, b)
            back = zeros(self.m.k, self.size)
            for mu, p, q in itertools.product(range(self.m.k), range(self.size), range(self.size)):
                if self.turn[s][p][q] and t[mu][q]:
                    back[mu][p] += t[mu][q] * self.turn[s][p][q]
            out.append(back)
        return out

    def amplitudes(self):
        """The unique amplitudes in the orbitals of the model, keys as in the exact part."""
        out = {}
        for s in SPINS:
            occupied, virtual = self.m.active(s)
            for i, a in itertools.product(occupied, virtual) if self.singles else ():
                x = sum(self.turn[s][i][j] * self.turn[s][a][b] * self.singles[(s, j), (s, b)] for j in occupied for b in virtual)
                out[(s * self.size + i,), (s * self.size + a,)] = x
        rotated = self.doubles
        for index in range(4):
            step = {}
            for key, x in rotated.items():
                s, q = key[index]
                space = self.m.active(s)[index // 2]
                for p in space:
                    new = key[:index] + ((s, p),) + key[index + 1 :]
                    step[new] = step.get(new, 0) + self.turn[s][p][q] * x
            rotated = step
        for (i, j, a, b), x in rotated.items():
            if i < j and a < b and (i[0], j[0]) == (a[0], b[0]):
                out[tuple(s * self.size + p for s, p in (i, j)), tuple(s * self.size + p for s, p in (a, b))] = x
        return out


# ---- the iteration of the numerical part ------------------------------------------------------
def overlap_modes(m):
    """SCF-EQ-002: values and vectors of the modes of S, kept ones (at least the cutoff) and dropped ones."""
    values, vectors = eigen(reals(m.overlap))
    kept = [p for p, x in enumerate(values) if x >= real(m.cutoff)]
    dropped = [p for p in range(m.k) if p not in kept]
    return {"kept": ([values[p] for p in kept], columns(vectors, kept)),
            "dropped": ([values[p] for p in dropped], columns(vectors, dropped))}


def error_vector(operators, pairs, x, s):
    """SCF-EQ-004 for every operator with its density."""
    out = []
    for f, d in zip(operators, pairs):
        left = times(flip(x), f, d, s, x)
        out.append(combine(left, flip(left), 1, -1))
    return out


def iterate(m, digits):
    """Solve the Hartree-Fock equations of the model with extrapolation, DII-EQ-001 and DII-EQ-002.
    Occupied are the lowest levels. Returns the largest element of the last commutator."""
    s, h, g = reals(m.overlap), reals(m.h), full(m.unique, m.k, real)
    m.modes = overlap_modes(m)
    values, vectors = m.modes["kept"]
    x = [[a / mpmath.sqrt(v) for a, v in zip(row, values)] for row in vectors]
    separate = m.method == "uhf"

    def filled(operators):
        found = [eigen(times(flip(x), f, x)) for f in operators]
        found = [(e, times(x, v)) for e, v in found]
        return found if separate else found * 2

    guess = [h, combine(h, reals(m.start), 1, 1)] if separate and m.start else [h] * (2 if separate else 1)
    orbitals = filled(guess)
    history, last = [], None
    for _ in range(400):
        densities = [density(orbitals[t][1], m.n[t]) for t in SPINS]
        physical = focks(h, g, densities)
        if separate:
            operators, pairs = physical, densities
        elif m.method == "rhf":
            operators, pairs = physical[:1], densities[:1]
        else:  # ROH-EQ-002
            half = combine(*densities, mpf(1) / 2, mpf(1) / 2)
            b = exchange(g, combine(*densities, 1, -1))
            swb = times(s, half, b)
            middle = combine(*physical, mpf(1) / 2, mpf(1) / 2)
            operators = [combine(combine(middle, combine(swb, flip(swb))), b, 1, -1)]
            pairs = [combine(*densities)]
        errors = error_vector(operators, pairs, x, s)
        residual = max(peak(e) for e in errors)
        if residual < mpf(10) ** (6 - digits) and last is not None and residual * 4 >= last:
            break
        last = residual
        history = (history + [(operators, [v for e in errors for row in e for v in row])])[-9:]
        scale = max(abs(v) for v in history[-1][1]) or mpf(1)
        while True:
            rows = [[sum(p * q for p, q in zip(a[1], b[1])) / scale**2 for b in history] + [mpf(1)] for a in history]
            rows.append([mpf(1)] * len(history) + [mpf(0)])
            try:
                weights = solve(rows, [mpf(0)] * len(history) + [mpf(1)])[:-1]
                if max(abs(w) for w in weights) < 1000:
                    break
            except Fault:
                pass
            history = history[1:]
        mixed = [zeros(m.k, m.k) for _ in operators]
        for w, (old, _) in zip(weights, history):
            mixed = [combine(p, q, 1, w) for p, q in zip(mixed, old)]
        orbitals = filled(mixed)
    require(residual < mpf(10) ** (6 - digits), f"{m.name}: the iteration does not converge")
    finish(m, orbitals, physical)
    m.residual = residual
    return residual


def finish(m, orbitals, physical):
    """Orbitals of each spin over which its physical Fock matrix is diagonal inside the occupied
    and inside the virtual space: canonical ones, and for ROHF semicanonical ones, CC-EQ-027."""
    if m.method == "rohf":
        m.common_levels, m.common = orbitals[0]
    m.orbitals, m.levels = [], []
    for t in SPINS:
        c = orbitals[t][1]
        parts, levels = [], []
        for space in (range(m.n[t]), range(m.n[t], len(c[0]))):
            if space:
                part = columns(c, space)
                e, v = eigen(times(flip(part), physical[t], part))
                parts.append(times(part, v))
                levels += e
        m.orbitals.append([sum((part[p] for part in parts), []) for p in range(m.k)])
        m.levels.append(levels)


# ---- numerical models --------------------------------------------------------------------------
def nonorthogonal(k, numbers, values):
    """S with the given eigenvalues and finite decimal elements: rotations by (3,4,5)/5."""
    turn = [[F(x) for x in row] for row in unit(k)]
    for p, q in itertools.combinations(range(k), 2):
        if q - p <= 2:
            c, s = (F(3, 5), F(4, 5)) if numbers.integer(0, 1) else (F(4, 5), F(-3, 5))
            for row in turn:
                row[p], row[q] = c * row[p] - s * row[q], s * row[p] + c * row[q]
    return times(turn, [[x * v for x, v in zip(row, values)] for row in unit(k)], flip(turn))


def general(name, method, note, seed, n, frozen, diagonal, modes, cutoff=F(1, 1000)):
    """Random h and integrals over nonorthogonal functions, no symmetry."""
    k, numbers = len(diagonal), Numbers(f"{seed}/general")
    s = nonorthogonal(k, numbers, [F(x) for x in modes])
    h = [[F(0)] * k for _ in range(k)]
    for p in range(k):
        h[p][p] = F(diagonal[p])
        for q in range(p):
            h[p][q] = h[q][p] = numbers.part(3, 8)
    # (S h + h S) / 2 has levels near the diagonal of h, whatever the metric.
    mixed = times(s, h)
    h = combine(mixed, flip(mixed), F(1, 2), F(1, 2))
    start = [[numbers.part(3, 8) if p == q else F(0) for q in range(k)] for p in range(k)]
    return Model(name, method, note, n, frozen, h, repulsion(k, numbers, 8), s, seed=seed, digits=DIGITS,
                 cutoff=cutoff, start=start)


def symmetric(name, method, note, seed, n, frozen, shells, extra=()):
    """Functions s and pairs (x, y) under the eight operations of a square: h, S and the integrals
    are averages over the group, so that levels and modes of the pairs are equal exactly."""
    k, numbers = sum(size for size, _ in shells), Numbers(f"{seed}/symmetric")
    actions = []
    for swap, a, b in itertools.product((False, True), (1, -1), (1, -1)):
        image, at = [], 0
        for size, _ in shells:
            if size == 1:
                image.append((at, 1))
            else:
                image += [(at + 1, a), (at, b)] if swap else [(at, a), (at + 1, b)]
            at += size
        actions.append(image)

    def average(table, rank):
        out = {}
        for key in itertools.product(range(k), repeat=rank):
            total = F(0)
            for image in actions:
                sign = math.prod(image[p][1] for p in key)
                total += sign * table[tuple(image[p][0] for p in key)]
            out[key] = total / 8
        return out

    first, unique = {}, repulsion(k, numbers, 4)
    metric = {}
    for p, q in itertools.combinations_with_replacement(range(k), 2):
        first[p, q] = first[q, p] = numbers.part(4, 8)
        metric[p, q] = metric[q, p] = numbers.part(3, 16)
    at = 0
    for size, level in shells:
        for p in range(at, at + size):
            first[p, p], metric[p, p] = F(level), F(1)
        at += size
    for (p, q), x in extra:
        metric[p, q] = metric[q, p] = x
    h, s = average(first, 2), average(metric, 2)
    g = average({key: unique[key_of(*key)] for key in itertools.product(range(k), repeat=4)}, 4)
    matrix = lambda table: [[table[p, q] for q in range(k)] for p in range(k)]
    return Model(name, method, note, n, frozen, matrix(h), {key: g[key] for key in keys(k)}, matrix(s), seed=seed, digits=DIGITS,
                 cutoff=F(1, 100), start=None)


def numerical_models():
    well = ("7/10", "4/5", "1", "6/5", "8/5")
    drop = ("1/1000000", "7/10", "4/5", "1", "6/5", "8/5")
    five, six = (-9, -5, -3, 2, 4), (-9, -5, -3, 2, 4, 6)
    near = [((p, q), F(127, 128)) for p, q in ((3, 5), (4, 6))]
    makers = [
        (general, "scf-uhf", "uhf", "(3,2), occupied spaces in general position", 31, (3, 2), ((), ()), five, well),
        (general, "scf-uhf-dropped", "uhf", "(3,2), one frozen, one dropped mode", 32, (3, 2), ((0,), (0,)), six, drop),
        (general, "scf-rohf", "rohf", "(3,2), one open orbital", 33, (3, 2), ((), ()), five, well),
        (general, "scf-rohf-dropped", "rohf", "(3,2), one frozen, one dropped mode", 34, (3, 2), ((0,), (0,)), six, drop),
        (general, "scf-rhf-dropped", "rhf", "(2,2), one dropped mode", 35, (2, 2), ((), ()), (-9, -5, 2, 4, 6), drop[:5]),
        (symmetric, "scf-rhf-degenerate", "rhf", "(3,3), one frozen; equal active levels, occupied and virtual", 36, (3, 3),
         ((0,), (0,)), ((1, -9), (2, -4), (1, 5), (2, 3))),
        (symmetric, "scf-uhf-degenerate", "uhf", "(3,1); equal alpha levels, occupied and virtual, and beta levels; two dropped modes", 37,
         (3, 1), ((), ()), ((1, -9), (2, -4), (2, 3), (2, 3)), near),
        (symmetric, "scf-rohf-degenerate", "rohf", "(3,1), an open pair; equal levels as in scf-uhf-degenerate", 38, (3, 1),
         ((), ()), ((1, -9), (2, -4), (1, 5), (2, 3))),
    ]
    return {maker[1]: maker for maker in makers}


def make(maker):
    return maker[0](*maker[1:])


# ---- results and their relations ----------------------------------------------------------------
class Results:
    """What a part gives for a model, one matrix for each spin."""

    def __init__(self, m, part):
        self.reference = part.energy if isinstance(part, Exact) else part.reference
        self.singles, self.doubles = part.energies()
        self.correction, self.theta, self.amplitudes = part.correction(), part.theta(), part.amplitudes()
        self.structure(m)

    def structure(self, m):
        """What follows from the definitions. Frozen and active columns together are all columns, once
        each, and every allowed excitation has its amplitude; counted here, not from the lists that
        both parts use. Elements without any term are exactly zero, before anything is written."""
        sizes = [(m.n[s] - len(m.frozen[s]), m.kr - m.n[s]) for s in SPINS]
        for s in SPINS:
            occupied, virtual = m.active(s)
            require(sorted(m.frozen[s] + occupied) == list(range(m.n[s])) and virtual == list(range(m.n[s], m.kr)),
                    f"{m.name}: the frozen and active columns, {NAMES[s]}")
            blocks = [occupied + virtual] if m.method == "rohf" else [occupied, virtual]
            for p, q in itertools.product(range(m.kr), repeat=2):
                if not any(p in b and q in b for b in blocks):
                    require(self.correction[s][p][q] == 0, f"{m.name}: a structural zero of the density")
            for p in m.frozen[s]:
                require(all(row[p] == 0 for row in self.theta[s]), f"{m.name}: a frozen column of Theta")
        count = sum(math.comb(o, 2) * math.comb(v, 2) + (o * v if m.method == "rohf" else 0) for o, v in sizes)
        require(len(self.amplitudes) == count + math.prod(o * v for o, v in sizes), f"{m.name}: the number of amplitudes")


def relations(m, r, limit):
    """MPG-EQ-004, MPG-EQ-005 and the symmetry of the density, each at most `limit` times the size of its terms. The Fock
    matrices are formed again from the integrals and the orbitals."""
    exact = limit == 0
    cast = (lambda a: a) if exact else reals
    g = full(m.unique, m.k, (lambda x: x) if exact else real)
    c = [cast(x) for x in m.orbitals]
    fs = focks(cast(m.h), g, [density(c[s], m.n[s]) for s in SPINS])
    f = [times(flip(x), y, x) for x, y in zip(c, fs)]

    def near(x, scale, what):
        require(abs(x) <= limit * (1 + scale), f"{m.name}: {what}")

    stationary(m, cast, fs, f, limit)
    size, everything = range(m.kr), 0
    trace, scale = [0, 0], 1
    for s in SPINS:
        name, d, occupied, virtual = NAMES[s], r.correction[s], *m.active(s)
        t = times(flip(c[s]), r.theta[s])
        near(sum(d[p][p] for p in size), peak(d), f"MPG-EQ-004, trace of the density, {name}")
        for number, space in enumerate((occupied, virtual)):
            trace[number] += sum(t[p][p] for p in space)
        everything += sum(d[p][q] * f[s][p][q] for p in size for q in size)
        scale += peak(t) + peak(d) * peak(f[s])
        fd = times(f[s], d)
        for p, q in itertools.product(size, repeat=2):
            near(d[p][q] - d[q][p], peak(d), f"symmetry of the density, {name}")
        for space in (occupied, virtual):
            for p, q in itertools.product(space, repeat=2):
                near(t[p][q] - t[q][p] + 2 * (fd[p][q] - fd[q][p]), scale, f"MPG-EQ-005, {name}")
        for p, q in itertools.product(size, repeat=2):
            if (p < m.n[s]) == (q < m.n[s]):
                near(f[s][p][q] - (cast([[m.levels[s][p]]])[0][0] if p == q else 0), peak(f[s]), f"levels, {name}")
    for x in trace:
        near(x - 4 * r.doubles, scale, "MPG-EQ-004, trace of Theta")
    near(everything - (r.singles - r.doubles), scale, "MPG-EQ-004, density with the Fock matrix")
    require(r.singles <= 0 and r.doubles <= 0, f"{m.name}: the sign of an energy")


def stationary(m, cast, over_functions, over_orbitals, limit):
    """The conditions on the physical Fock matrices themselves, whatever the iteration used: no
    element between occupied and virtual orbitals for RHF and UHF, CC-EQ-026 for ROHF. A model
    that is not meant to be stationary must not fulfil them."""
    if m.method == "rohf":
        c = cast(m.common)
        one, two = (times(flip(c), x, c) for x in over_functions)
        closed, opened, virtual = range(m.n[1]), range(m.n[1], m.n[0]), range(m.n[0], m.kr)
        left = [two[p][q] for p in closed for q in opened] + [one[p][q] for p in opened for q in virtual]
        left += [one[p][q] + two[p][q] for p in closed for q in virtual]
    else:
        left = [over_orbitals[s][i][a] for s in SPINS for i in range(m.n[s]) for a in range(m.n[s], m.kr)]
    size = max((abs(x) for x in left), default=0)
    bound = limit * (1 + max(peak(x) for x in over_orbitals))
    require(size <= bound if m.stationary else size > F(1, 100), f"{m.name}: whether the determinant is stationary")


def agree(m, one, other, digits):
    """The two parts: every number within 10^-digits of its scale."""
    limit = mpf(10) ** -digits

    def near(x, y, what):
        x, y = real(x), real(y)
        require(abs(x - y) <= limit * (1 + abs(x)), f"{m.name}: the parts differ in {what}")

    for what in ("reference", "singles", "doubles"):
        near(getattr(one, what), getattr(other, what), f"the {what} energy")
    require(set(one.amplitudes) == set(other.amplitudes), f"{m.name}: the parts have different amplitudes")
    for key, x in one.amplitudes.items():
        near(x, other.amplitudes[key], f"amplitude {key}")
    for s in SPINS:
        for what in ("correction", "theta"):
            for p, rows in enumerate(zip(getattr(one, what)[s], getattr(other, what)[s])):
                for q, (x, y) in enumerate(zip(*rows)):
                    near(x, y, f"{what} {NAMES[s]} {p} {q}")


def along_changes(m, r):
    """Theta of a numerical model against the change of the two-electron term when one orbital moves
    along a random vector over ALL functions, and along each dropped mode: one mixed direction sees one
    number of a column only. No other part looks at Theta outside the orbital space."""
    numbers, size, k = Numbers(f"change/{m.name}"), m.kr, range(m.k)
    vectors = [column for c in m.orbitals for column in flip(c)]
    g = full(m.unique, m.k, real)
    doubles = [(*key, x) for key, x in r.amplitudes.items() if len(key[0]) == 2]
    halves = {}

    def integral(a, x, b, y):
        """(a x|b y) with vectors x and y in the second places; a and b name fixed orbitals."""
        return sum(x[q] * z * y[s] for q, line in enumerate(half(a, b)) for s, z in enumerate(line))

    def half(a, b):
        if (a, b) not in halves:
            u, v = vectors[a], vectors[b]
            halves[a, b] = [[sum(u[p] * v[t] * g[p][q][t][s] for p in k for t in k) for s in k] for q in k]
        return halves[a, b]

    for changed in range(2 * size):
        mixed = [mpf(numbers.integer(-9, 9)) / 8 for _ in k]
        for step in [mixed] + flip(m.modes["dropped"][1]):
            values = []
            for sign in (1, -1):
                moved = [x + sign * y for x, y in zip(vectors[changed], step)]
                total = mpf(0)
                for (i, j), (a, b), x in doubles:
                    if changed not in (i, j, a, b):
                        continue
                    for c, d, factor in ((a, b, 1), (b, a, -1)):
                        if i // size == c // size and j // size == d // size:
                            # (i c|j d) with the changed orbital in one of the four places
                            first, second = ((c, i) if changed == i else (i, c)), ((d, j) if changed == j else (j, d))
                            x1, x2 = (moved if y == changed else vectors[y] for y in (first[1], second[1]))
                            total += 2 * factor * x * integral(first[0], x1, second[0], x2)
                values.append(total)
            found = sum(y * row[changed % size] for y, row in zip(step, r.theta[changed // size]))
            error = abs((values[0] - values[1]) / 2 - found)
            require(error <= mpf(10) ** (15 - DIGITS), f"{m.name}: Theta along a change of orbital {changed}")


# ---- repetition with more digits -----------------------------------------------------------------
UNIT_512 = 2.0**-511


def scales(m):
    """The budgets of docs/verification/mp2-gradients.md, "Budgets of part A", at 512 bits, in
    ordinary floating point. They judge the repetition only and are not written."""
    k, size, e = m.k, m.kr, UNIT_512
    c = [[[float(x) for x in row] for row in a] for a in m.orbitals]
    level = [[float(x) for x in row] for row in m.levels]
    g = full(m.unique, k, float)
    fs = focks([[float(x) for x in row] for row in m.h], g, [density(c[s], m.n[s]) for s in SPINS])
    f = [times(flip(x), y, x) for x, y in zip(c, fs)]
    big_l = max([1.0] + [abs(x) for s in SPINS for x in level[s]] + [abs(f[s][p][p]) for s in SPINS for p in range(size)])
    big_m = max([big_l] + [abs(float(x)) for x in m.unique.values()])
    kept = [float(x) for x in m.modes["kept"][0]]
    theta0 = max(64 * k, max(kept) / min(kept)) * e * big_m
    gaps = []
    for s in SPINS:
        occupied, virtual = m.active(s)
        if m.n[s] and virtual:
            gaps.append(min(level[s][m.n[s]:]) - max(level[s][: m.n[s]]))
        if m.frozen[s] and occupied:
            gaps.append(min(level[s][i] for i in occupied) - max(level[s][i] for i in m.frozen[s]))
    factor = 64 * k * e * big_l / min(gaps) if gaps else 0.0
    half = {}
    for t in SPINS:
        for j, b in itertools.product(*m.active(t)):
            pair = [[c[t][r][j] * c[t][s][b] for s in range(k)] for r in range(k)]
            half[t, j, b] = [[sum(g[p][q][r][s] * pair[r][s] for r in range(k) for s in range(k)) for q in range(k)] for p in range(k)]
    out = {"singles": 0.0, "doubles": 0.0, "amplitudes": {}, "correction": [], "occupied": [], "virtual": []}
    for s in SPINS:
        occupied, virtual = m.active(s)
        d, th = zeros(size, size), zeros(k, size)
        for t in SPINS:
            w = 0.5 if s == t else 1.0
            holes, particles = m.active(t)
            row = {(j, b): times(half[t, j, b], c[s]) for j in holes for b in particles}
            mo = {key: times(flip(c[s]), x) for key, x in row.items()}
            terms = {}
            for i, j, a, b in itertools.product(occupied, holes, virtual, particles):
                x = mo[j, b][i][a] - (mo[j, a][i][b] if s == t else 0.0)
                gap = abs(level[s][i] + level[t][j] - level[s][a] - level[t][b])
                terms[i, j, a, b] = (abs(x) + theta0) / gap, big_m / gap
                if s < t or (s == t and i < j and a < b):
                    out["doubles"] += (abs(x) + 64 * k * e * big_m) * big_m / gap
                    out["amplitudes"][(s * size + i, t * size + j), (s * size + a, t * size + b)] = factor * big_m / gap
            for (i, j, a, b), (x, x0) in terms.items():
                for o in occupied:
                    y, y0 = terms[o, j, a, b]
                    d[i][o] += w * (x0 * y + x * y0)
                for v in virtual:
                    y, y0 = terms[i, j, v, b]
                    d[a][v] += w * (x0 * y + x * y0)
                for mu in range(k):
                    th[mu][i] += 2 * (x0 * (abs(row[j, b][mu][a]) + theta0) + x * big_m)
                    th[mu][a] += 2 * (x0 * (abs(row[j, b][mu][i]) + theta0) + x * big_m)
        if m.method == "rohf":
            terms = {}
            for i, a in itertools.product(occupied, virtual):
                gap = abs(level[s][i] - level[s][a])
                terms[i, a] = (abs(f[s][i][a]) + theta0) / gap, big_m / gap
                out["singles"] += (abs(f[s][i][a]) + 64 * k * e * big_m) * big_m / gap
                out["amplitudes"][(s * size + i,), (s * size + a,)] = factor * big_m / gap
                d[i][a] = d[a][i] = big_m / gap
            for (i, a), (x, x0) in terms.items():
                for o in occupied:
                    d[i][o] += x0 * terms[o, a][0] + x * terms[o, a][1]
                for v in virtual:
                    d[a][v] += x0 * terms[i, v][0] + x * terms[i, v][1]
        size_c = [[abs(x) for x in row] for row in c[s]]
        carry = lambda a: [[factor * x for x in row] for row in a]
        out["correction"].append(carry(times(size_c, d, flip(size_c))))
        for name, space in (("occupied", range(m.n[s])), ("virtual", range(m.n[s], size))):
            part = times(columns(th, space), flip(columns(size_c, space))) if space else zeros(k, k)
            out[name].append(carry(part))
    out["singles"] *= factor
    out["doubles"] *= factor
    return out


def groups(values, spaces, near):
    """Column numbers with equal values, inside each space."""
    out = []
    for space in spaces:
        for p in sorted(space, key=lambda p: values[p]):
            if out and out[-1][0] in space and abs(values[p] - values[out[-1][-1]]) <= near:
                out[-1].append(p)
            else:
                out.append([p])
    return out


def frame(old, new, metric, parts):
    """The orthogonal matrix, block by block, that turns the columns of `new` to those of `old`."""
    size = len(old[0]) if old and old[0] else 0
    out = zeros(size, size)
    for part in parts:
        x = times(flip(columns(new, part)), metric, columns(old, part))
        for _ in range(60):
            other = flip([solve(x, column) for column in unit(len(part))])
            y = combine(x, flip(other), mpf(1) / 2, mpf(1) / 2)
            change, x = peak(combine(x, y, 1, -1)), y
            if change < mpf(10) ** -(REPEATED - 10):
                break
        for p, row in zip(part, x):
            for q, value in zip(part, row):
                out[p][q] = value
    return out


def repeated(m, r, again, r2):
    """Compare a run with its repetition after the frames are aligned. Returns the largest ratio to
    a limit, for the budgets and for the other numbers."""
    rounding, ratios = 1e-3 * UNIT_512, [0.0, 0.0]

    def plain(x, y, what):
        ratio = float(abs(x - y) / (rounding * max(mpf(1), abs(x))))
        ratios[1] = max(ratios[1], ratio)
        require(ratio <= 1, f"{m.name}: the repetition changes {what}")

    def budget(x, y, limit, what):
        if limit == 0:
            require(x == y == 0, f"{m.name}: {what} has no contribution and is not zero")
            return
        ratio = float(abs(x - y) / (1e-3 * limit))
        ratios[0] = max(ratios[0], ratio)
        require(ratio <= 1, f"{m.name}: the repetition changes {what} by more than its budget")

    def tables(a, b, what):
        for p, q in zip(a, b):
            for x, y in zip(p, q):
                plain(x, y, what)

    s, near = reals(m.overlap), mpf(10) ** -150
    for name in ("kept", "dropped"):
        (v1, u1), (v2, u2) = m.modes[name], again.modes[name]
        require(len(v1) == len(v2), f"{m.name}: the number of {name} modes")
        parts = groups(v1, [range(len(v1))], near)
        require(parts == groups(v2, [range(len(v2))], near), f"{m.name}: groups of the {name} modes")
        tables([v1], [v2], f"the {name} modes")
        if v1:
            tables(u1, times(u2, frame(u1, u2, reals(unit(m.k)), parts)), f"the vectors of the {name} modes")
    if m.common and m.digits:
        classes = [range(m.n[1]), range(m.n[1], m.n[0]), range(m.n[0], m.kr)]
        parts = groups(m.common_levels, classes, near)
        require(parts == groups(again.common_levels, classes, near), f"{m.name}: groups of the common levels")
        tables(m.common, times(again.common, frame(m.common, again.common, s, parts)), "the common orbitals")
    limits, turns, size = scales(m), [], m.kr
    for t in SPINS:
        occupied, virtual = m.active(t)
        spaces = [m.frozen[t], occupied, virtual]
        parts = groups(m.levels[t], spaces, near)
        require(parts == groups(again.levels[t], spaces, near), f"{m.name}: groups of the levels")
        turn = frame(m.orbitals[t], again.orbitals[t], s, parts)
        turns.append(turn)
        tables(m.orbitals[t], times(again.orbitals[t], turn), "the orbitals")
        tables([m.levels[t]], [again.levels[t]], "the levels")
        d, th = times(flip(turn), r2.correction[t], turn), times(r2.theta[t], turn)
        tables(r.correction[t], d, "the density")
        tables(r.theta[t], th, "Theta")
        # Over the functions each run has its own orbitals: no alignment enters.
        c, c2 = m.orbitals[t], again.orbitals[t]
        pairs = [("correction", times(c, r.correction[t], flip(c)), times(c2, r2.correction[t], flip(c2)))]
        for name, space in (("occupied", range(m.n[t])), ("virtual", range(m.n[t], size))):
            if space:
                pairs.append((name, *(times(columns(a, space), flip(columns(b, space))) for a, b in ((r.theta[t], c), (r2.theta[t], c2)))))
        for name, a, b in pairs:
            for x, y, z in zip(a, b, limits[name][t]):
                for p, q, limit in zip(x, y, z):
                    budget(p, q, limit, f"the {name} matrix over the functions")
    moved = r2.amplitudes
    require(set(moved) == set(r.amplitudes) == set(limits["amplitudes"]), f"{m.name}: the amplitudes of the repetition")
    for key, x in r.amplitudes.items():
        total = mpf(0)
        for (down, up), y in moved.items():
            for d2, sign in signed(down):
                for u2, sign2 in signed(up):
                    factor = sign * sign2 * y
                    for p, q in zip(key[0] + key[1], d2 + u2):
                        factor = factor * turns[p // size][q % size][p % size] if p // size == q // size and len(down) == len(key[0]) else 0
                        if not factor:
                            break
                    total += factor
        budget(x, total, limits["amplitudes"][key], "an amplitude")
    budget(r.singles, r2.singles, limits["singles"], "the singles energy")
    budget(r.doubles, r2.doubles, limits["doubles"], "the doubles energy")
    plain(r.reference, r2.reference, "the reference energy")
    if m.stationary:
        top = 1e-3 * 64 * m.k * UNIT_512 * max([1.0] + [abs(float(x)) for t in SPINS for x in m.levels[t]])
        require(max(m.residual, again.residual) <= top, f"{m.name}: the residual of the iteration")
    return ratios


def signed(places):
    return [(places, 1)] + ([(places[::-1], -1)] if len(places) == 2 else [])


# ---- one model, both parts ------------------------------------------------------------------------
def run_exact(name):
    precision(DIGITS)
    m = make(exact_models()[name])
    for c in m.orbitals:
        require(times(flip(c), c) == m.overlap, f"{name}: the orbitals are not orthonormal")
    r = Results(m, Exact(m))
    relations(m, r, 0)
    agree(m, r, Results(m, General(m)), DIGITS - 15)
    shape_checks(m, r)
    return record(m, r), f"{name}: exact; both parts agree"


def run_numerical(name):
    given, runs = make(numerical_models()[name]), []
    for digits in (DIGITS, REPEATED):
        precision(digits)
        m = copy.copy(given)  # both runs have the same fractions; the iteration only adds members
        iterate(m, digits)
        r = Results(m, General(m))
        relations(m, r, mpf(10) ** (20 - digits))
        if not runs:
            along_changes(m, r)
        runs += [m, r]
    ratios = repeated(*runs)
    precision(DIGITS)
    m, r = runs[:2]
    shape_checks(m, r)
    text = f"{name}: residual {float(m.residual):.0e} and {float(runs[2].residual):.0e}; changes of the repetition"
    return record(m, r), f"{text} {ratios[0]:.0e} (budgets) and {ratios[1]:.0e} (other numbers) of what is allowed"


def shape_checks(m, r):
    """Every model shows what it is there for."""
    near = 0 if m.digits is None else mpf(10) ** -150
    doubles = any(len(key[0]) == 2 and x for key, x in r.amplitudes.items())
    name = m.name
    require(m.degenerate(near) == ("degenerate" in name), f"{name}: degenerate levels")
    if "degenerate" in name:
        for number, space in enumerate(("occupied", "virtual")):
            require(any(abs(m.levels[s][p] - m.levels[s][q]) <= near for s in SPINS
                        for p, q in itertools.combinations(m.active(s)[number], 2)), f"{name}: no degenerate {space} level")
    for s in SPINS:
        occupied, virtual = m.active(s)
        if m.n[s] and virtual:
            require(max(m.levels[s][: m.n[s]]) < min(m.levels[s][m.n[s]:]), f"{name}: the gap")
        if m.frozen[s] and occupied:
            require(max(m.levels[s][i] for i in m.frozen[s]) < min(m.levels[s][i] for i in occupied), f"{name}: the cut")
    if "dropped" in name or name == "scf-uhf-degenerate":
        require(m.kr < m.k, f"{name}: no dropped mode")
        outside = [times(flip(m.modes["dropped"][1]), r.theta[s]) for s in SPINS]
        require(float(max(peak(x) for x in outside)) > 0.001, f"{name}: Theta has no part outside the orbital space")
    if m.method == "uhf" and all(m.n) and m.n[0] < m.kr:
        a, b = (columns(m.orbitals[s], range(m.n[s])) for s in SPINS)
        cross = times(flip(reals(b)), reals(m.overlap), reals(a))
        if "degenerate" not in name:
            closest = eigen(times(cross, flip(cross)))[0][-1]
            require(float(closest) < 0.9999, f"{name}: the occupied spaces share an orbital")
    if name in ("rohf-singles-only",):
        require(r.singles < 0 and not doubles, f"{name}: doubles")
    elif name in ("rohf-all-frozen", "uhf-no-virtual"):
        require(not r.amplitudes and all(peak(x) == 0 for x in r.correction + r.theta), f"{name}: not empty")
    else:
        require(doubles and r.doubles < 0, f"{name}: no doubles")
    if m.method == "rohf" and name not in ("rohf-all-frozen", "rohf-no-alpha-virtual"):
        require(r.singles < 0, f"{name}: no singles")


# ---- the file ------------------------------------------------------------------------------------
def number(x):
    """A fraction as p/q, an mpf rounded to 200 significant digits, half away from zero. What is
    below 10^-190 is the rounding error of a zero, for example by symmetry, and is written as 0."""
    if isinstance(x, (int, F)) or x == 0:
        x = F(x) if isinstance(x, (int, F)) else F(0)
        require(max(abs(x.numerator), x.denominator) < 10**299, "a fraction beyond the range of binary64")
        return str(x)
    if abs(x) < mpf(10) ** (10 - DIGITS):
        return "0"
    require(abs(x) > mpf(10) ** -30, "a number between rounding and value")
    sign, mantissa, exponent, _ = x._mpf_
    value = F(int(mantissa)) * F(2) ** exponent
    power = len(str(value.numerator)) - len(str(value.denominator))
    if value < F(10) ** power:
        power -= 1
    scaled = value * F(10) ** (DIGITS - 1 - power)
    digits = str((2 * scaled.numerator + scaled.denominator) // (2 * scaled.denominator))
    if len(digits) > DIGITS:
        digits, power = digits[:-1], power + 1
    rest = digits[1:].rstrip("0")
    return f"{'-' if sign else ''}{digits[0]}{'.' + rest if rest else ''}{f'e{power}' if power else ''}"


def by_column(a):
    return [[number(x) for x in column] for column in flip(a)]


def triangle(a):
    return [[p, q, number(a[p][q])] for p in range(len(a)) for q in range(p + 1) if a[p][q]]


def record(m, r):
    size = m.kr
    modes = {w: {"values": [number(x) for x in m.modes[w][0]], "vectors": by_column(m.modes[w][1])} for w in ("kept", "dropped")}
    out = {
        "name": m.name, "note": m.note, "seed": m.seed, "exact": m.digits is None, "reference": m.method,
        "stationary": m.stationary, "functions": m.k, "orbital_count": size,
        "overlap": triangle(m.overlap), "one_electron": triangle(m.h),
        "repulsion": [[*key, number(x)] for key, x in sorted(m.unique.items()) if x],
        "overlap_modes": {"cutoff": number(m.cutoff)} | modes,
        "common_orbitals": by_column(m.common) if m.method == "rohf" else None,
    }
    spins = []
    for s in (0,) if m.paired() else SPINS:
        d, t = r.correction[s], r.theta[s]
        if m.paired():
            for x in (r.correction, r.theta, m.orbitals):
                require(peak(combine(*(reals(a) for a in x), 1, -1)) < mpf(10) ** (15 - DIGITS), f"{m.name}: the spins differ")
            d, t = combine(d, r.correction[1]), combine(t, r.theta[1])
        spins.append({
            "spin": "both" if m.paired() else NAMES[s], "occupied": m.n[s], "frozen": m.frozen[s],
            "levels": [number(x) for x in m.levels[s]], "orbitals": by_column(m.orbitals[s]),
            "correction": by_column(d), "theta": by_column(t)})
    out["spins"] = spins
    out["energies"] = {"reference": number(r.reference), "singles": number(r.singles), "doubles": number(r.doubles)}
    out["amplitudes"] = None if m.degenerate(0 if m.digits is None else mpf(10) ** -150) else listed(m, r)
    return out


def listed(m, r, write=number):
    size, out = m.kr, {}
    if m.method == "rohf":
        for s in SPINS:
            out[NAMES[s]] = []
    for name in ("alpha_beta",) if m.paired() else PAIRS:
        out[name] = []
    for (down, up), x in sorted(r.amplitudes.items()):
        name = "_".join(NAMES[p // size] for p in down)
        if name in out:
            out[name].append([*(p % size for p in down + up), write(x)])
    return out


def text_of(models):
    """One leaf list on a line; the same bytes for the same content."""
    def write(x, depth):
        pad = " " * depth
        if isinstance(x, dict):
            return "{\n" + ",\n".join(f'{pad} "{key}": {write(y, depth + 1)}' for key, y in x.items()) + f"\n{pad}}}"
        if isinstance(x, list) and any(isinstance(y, (list, dict)) for y in x):
            return "[\n" + ",\n".join(f"{pad} {write(y, depth + 1)}" for y in x) + f"\n{pad}]"
        return json.dumps(x, separators=(",", ":"))

    return write({"format": FORMAT, "version": VERSION, "digits": DIGITS, "repeated_digits": REPEATED,
                  "generator": "tools/reference/mp2-gradient-oracle.py", "models": models}, 0) + "\n"


def generate(jobs, only=None):
    tasks = [(run_numerical, name) for name in numerical_models()] + [(run_exact, name) for name in exact_models()]
    tasks = [task for task in tasks if not only or task[1] in only]
    found = {}
    with ProcessPoolExecutor(jobs) as pool:
        waiting = {name: pool.submit(function, name) for function, name in tasks}
        for name, future in waiting.items():
            found[name], text = future.result()
            print(text, file=sys.stderr, flush=True)
    return [found[name] for name in (*exact_models(), *numerical_models()) if name in found]


# ---- reading and checking a file ---------------------------------------------------------------------
def read_model(name, x):
    """The model of this name, built again, with the results of its record. Of the inputs only what an
    iteration gives is read; the others are compared when the record is written again."""
    m = make((exact_models() | numerical_models())[name])
    cast = F if m.digits is None else (lambda text: real(F(text)))
    spins = x["spins"] * 2 if m.paired() else x["spins"]

    def matrix(a, rows):
        return flip([[cast(y) for y in c] for c in a]) if a else [[] for _ in range(rows)]

    if m.digits:
        m.orbitals = [matrix(s["orbitals"], m.k) for s in spins]
        m.levels = [[cast(y) for y in s["levels"]] for s in spins]
        m.modes = {w: ([cast(y) for y in x["overlap_modes"][w]["values"]], matrix(x["overlap_modes"][w]["vectors"], m.k))
                   for w in ("kept", "dropped")}
        if m.method == "rohf":
            m.common = matrix(x["common_orbitals"], m.k)
    r = Results.__new__(Results)
    share = (lambda a: [[y / 2 for y in row] for row in a]) if m.paired() else (lambda a: a)
    r.correction = [share(matrix(s["correction"], m.kr)) for s in spins]
    r.theta = [share(matrix(s["theta"], m.k)) for s in spins]
    r.reference, r.singles, r.doubles = (cast(x["energies"][w]) for w in ("reference", "singles", "doubles"))
    r.amplitudes = {}
    for block, entries in (x["amplitudes"] or {}).items():
        spin = [NAMES.index(w) for w in block.split("_")]
        for e in entries:
            n = len(spin)
            down, up = (tuple(t * m.kr + p for t, p in zip(spin, part)) for part in (e[:n], e[n:-1]))
            r.amplitudes[down, up] = cast(e[-1])
    return m, r


def check_model(name, x):
    try:
        check_numbers(name, x)
    except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError, AttributeError) as error:
        raise Fault(f"{name}: a malformed model: {error!r}") from error


def check_numbers(name, x):
    """The relations, the metric, and the second part again from the numbers of the file."""
    precision(DIGITS)
    m, r = read_model(name, x)
    # The file lists fewer amplitudes than the relations need: one block for RHF, none with equal levels.
    again = Results(m, General(m))
    r.amplitudes = again.amplitudes | r.amplitudes
    require(text_of([record(m, r)]) == text_of([x]), f"{name}: the inputs or the form of the record")
    limit = 0 if m.digits is None else mpf(10) ** (20 - DIGITS)
    s = m.overlap if limit == 0 else reals(m.overlap)

    def small(a, what):
        require(peak(a) <= limit, f"{m.name}: {what}")

    def metric(a):
        return combine(times(flip(a), s, a), unit(m.kr), 1, -1) if m.kr else [[0]]

    for t in SPINS:
        small(metric(m.orbitals[t]), f"orthonormal orbitals, {NAMES[t]}")
    if m.common:
        small(metric(m.common), "orthonormal common orbitals")
        for t in SPINS:
            small(combine(density(m.common, m.n[t]), density(m.orbitals[t], m.n[t]), 1, -1), f"common occupied orbitals, {NAMES[t]}")
    values = m.modes["kept"][0] + m.modes["dropped"][0]
    vectors = [a + b for a, b in zip(m.modes["kept"][1], m.modes["dropped"][1])]
    require(len(values) == m.k and len(m.modes["kept"][0]) == m.kr, f"{m.name}: the number of modes")
    require(all((real(y) >= real(m.cutoff)) == (p < m.kr) for p, y in enumerate(values)), f"{m.name}: the cutoff")
    small(combine(times(flip(vectors), vectors), unit(m.k), 1, -1), "orthonormal modes")
    small(combine(times(s, vectors), [[y * v for y, v in zip(row, values)] for row in vectors], 1, -1), "the modes of the overlap")
    if m.modes["dropped"][0]:
        for t in SPINS:
            small(times(flip(m.modes["dropped"][1]), m.orbitals[t]), "orbitals outside the kept modes")
    r.structure(m)
    relations(m, r, limit)
    agree(m, r, again, DIGITS - 20)
    shape_checks(m, r)


def check(path, jobs):
    with open(path, encoding="utf-8", newline="") as file:
        text = file.read()
    try:
        data = json.loads(text)
    except ValueError as error:
        raise Fault(f"no JSON document: {error}") from error
    members = ["format", "version", "digits", "repeated_digits", "generator", "models"]
    require(isinstance(data, dict) and list(data) == members, "the members of the file")
    require((data["format"], data["version"], data["digits"], data["repeated_digits"]) == (FORMAT, VERSION, DIGITS, REPEATED), "the format")
    require(text == text_of(data["models"]), "the form of the file")
    names = [*exact_models(), *numerical_models()]
    require(isinstance(data["models"], list) and len(data["models"]) == len(names), "the number of models")
    with ProcessPoolExecutor(jobs) as pool:
        list(pool.map(check_model, names, data["models"]))
    print(f"mp2-gradient-oracle: {len(names)} models hold")


def main():
    parser = argparse.ArgumentParser(description="Reference values of the MP2 densities.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", metavar="FILE", help="check the numbers of a file, without the exact part and the iterations")
    group.add_argument("--compare", metavar="FILE", help="generate everything again and compare the bytes")
    group.add_argument("--model", action="append", metavar="NAME", choices=[*exact_models(), *numerical_models()],
                       help="make and check only this model, print its record")
    parser.add_argument("--jobs", type=int, default=1, help="processes, default 1")
    options = parser.parse_args()
    if options.jobs < 1:
        parser.error("--jobs must be at least 1")
    if mpmath is None:
        print("mp2-gradient-oracle: mpmath is missing", file=sys.stderr)
        return 77
    try:
        if options.check:
            check(options.check, options.jobs)
            return 0
        text = text_of(generate(options.jobs, options.model))
        if options.compare:
            with open(options.compare, encoding="utf-8", newline="") as file:
                require(file.read() == text, "the file differs from what is generated")
            print("mp2-gradient-oracle: equal bytes")
        else:
            sys.stdout.write(text)
    except (Fault, OSError) as error:
        print(f"mp2-gradient-oracle: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
