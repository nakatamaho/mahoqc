"""Part D of the independent verifier, mp2-gradient-oracle.py: the density matrices of orders one and two.

docs/verification/mp2-gradients.md, "Independent verifier, part D"; quantities of
docs/formulation/mp2/mp2-density-matrices.md. Written before the production code of this part. It imports nothing from MahoQC but
the verifiers of parts A, B, B2 and C beside it, and reads the models from their files mp2-densities.json, response.json and
rohf-response.json: orbitals, levels, D(0), D over functions, multipliers. Three ways to both pairs of matrices:

  SpinOrbitals   the path of the plan. One list of spin orbitals, turned at random inside the frozen, the active and the virtual
                 space of each spin; amplitudes from linear equations there; the coefficients of h and v in MPG-EQ-108, averaged as
                 full tensors over the eight images of MPG-EQ-109; then the four indices turned to the frame of the output. D from
                 the matrix over functions. 240 digits, for exact models too.
  Determinants   the definition MPG-EQ-013. For every single element the derivative of the energy with respect to the operator that
                 has only this number, applied to determinants over the frame of the output; its Fock matrix from determinants with
                 one electron more, less or moved. The multipliers stand with their conditions, no relaxed D is formed. Fractions in
                 exact models: these are the numbers of the file.
  Formulas       MPG-EQ-011, 016, 017 and 018, spin block by spin block, as a program will use them: a third calculation, which is
                 compared with the others and carries the scales.

They share h, the integrals, orbitals, D(0) and the multipliers or D of a model, U = C^T S C^sigma, the order of the elements, and
elimination. The amplitudes come from the levels, from linear equations and, in exact models, from operators.

Checks of a run, exit status 1 if one fails, for all 82 models of the three files, of which 48 are written: the first two ways agree
to 180 digits, the last two as fractions in exact models; D from the multipliers against D over functions; the energies
MPG-EQ-014 against those of the source file; the partial traces and the whole trace against MPG-EQ-015, and that the rule of a state fails;
that a part a_pr b_qs of alpha_beta with antisymmetric a, b has no energy and no trace, MPG-EQ-111; gamma over functions; occupations from
eigenvectors against counting on both sides of each at a distance of 10^-196, their sums; the order of the elements against the
index formula, and that three terms of MPG-EQ-016 occur in none of them; one closed shell in two forms; the purpose of the models: for
rare cases the list of the models that show it, for frequent ones a least number; for decimals a repetition with 280 digits from the same
inputs; every scale as it is written against a second derivation; the equations with 24 and 53 bits, and inputs moved by their own
budgets, against the scales; the two targets of the energy at a residual at least 1000 budgets apart. Read again from what is written and
compared: every LIST, the inputs of the singular model, its D, Omega and response from the equations of part B with these inputs, and the
packed files with their descriptions, line ends, checksums and the rounding of every number.
--check: all ways, relations and scales again for the models of the file, and the same text; the packed files, bytes. Not the operators for
the amplitudes, the repetition, few bits, moved inputs and the distance of the targets. --compare: everything, bytes. --model: written
models alone, since the others have no record.
--differences, no fixture: for all 82 models the derivative with respect to a one-electron operator, a general two-electron operator and
one that real integrals do not see, against differences of energies with orbitals that are kept (unrelaxed pair) and optimized again
(relaxed pair, stationary determinants); the singular model along its axis. Here --model takes all 82 names, and a name that stands in two
files means both models.

Format of modules/posthf/tests/data/mp2-density-matrices.json. As in the files of parts B and B2: names, numbers as strings, fractions
in exact models, otherwise 200 significant digits, a TRIANGLE as one list a_00, a_10, a_11, a_20, ... by rows p >= q, a matrix as a list of
COLUMNS, indices from 0, hartree.
A LIST of matrix elements holds JSON integers j that name numbers of the list `values` of the same record (of the same `scales`):
j > 0 is values[j - 1], j < 0 is minus values[-j - 1], and 0 is zero. Zeros by symmetry below 10^-190 are written as 0 too.

FRAME: the orbitals of the output. `orbitals` of the source file for RHF and UHF, each spin its own; `common_orbitals` for ROHF, one set
for both spins. Everything is for one spin, also for RHF, where beta, beta_beta and the partial trace beta_alpha are not written: they equal
alpha, alpha_alpha and alpha_beta.
Elements of order two: Gamma^{p s, q t}_{r s, u t}, creation pair (p, q), annihilation pair (r, u). beta_beta and alpha_alpha: p < q and r < u.
alpha_beta: p, r of alpha, q, u of beta, any values. The pairs of a block are numbered with the second orbital outer, the first inner; an
element has the number of its creation pair not above that of its annihilation pair, the annihilation pair outer. This is the order of
the layout rdm_spin_blocks of docs/design/side-car-format.md with the blocks one after the other: beta_beta, alpha_beta, alpha_alpha. All
others by antisymmetry in (p, q) and (r, u) and the exchange of both pairs.

  format, version, digits, working_digits, repeated_digits, generator
  models[]:
    name, source, exact  the model of this name in this file of modules/response_gradient/tests/data, which holds all inputs
    amplitudes           null if correlated-gradient.json of part C has the model with its doubles. Otherwise as in
                         mp2_gradient_densities.py: alpha, beta [i, a, x] for the singles of ROHF; alpha_alpha, beta_beta, alpha_beta
                         [i, j, a, b, x]; for RHF alpha_beta alone, the bare t_ij^ab. Orbitals of the spin, semicanonical for ROHF, active.
                         Singles are also in `correction` of the source file
    values               the numbers of the LISTs of `unrelaxed` and `relaxed`
    unrelaxed, relaxed
      order_one          alpha, beta: LIST, TRIANGLE of gamma of the spin over the FRAME
      order_one_functions    the same over functions, C gamma C^T; only for models with equal active levels, where the program may
                         have other orbitals inside a level
      order_two          beta_beta, alpha_beta, alpha_alpha: LIST
      partial_traces     alpha_alpha, alpha_beta, beta_alpha, beta_beta: LIST, TRIANGLE of sum_R Gamma^{P R}_{Q R}; the first name
                         is the spin of P and Q, the second that of R
      whole_trace        the sum over all P, R
      energy             MPG-EQ-014 without nuclear repulsion: E_raw for the unrelaxed, E_rc for the relaxed pair
      occupations        spin_summed and, for UHF and ROHF, alpha, beta; decreasing, decimals in every model
    scales               below; `values` with six digits, below 10^-30 it is 0
  singular               one exact UHF model (2,1) over orthonormal functions s, x, y, x', y' of nuclei on the z axis. Its response matrix has one
                         null vector, the turn of all orbitals about the axis, and the right-hand side is orthogonal to it
    name ... spins, energies     inputs as in response.json; amplitudes as above
    response             right_hand_side, matrix, null_vector over the unknowns in the order of response.json; factor
    unit, molecule       as the molecules of correlated-gradient.json, but the derivative integrals are integers over this other unit.
                         z: like a displacement along the axis, no change under a turn. y: like one across it; the components of the
                         gradient are zero. x: any numbers, no symmetry, so that the gradient depends on the solution. It is a test of
                         the algebra: a displacement of a nucleus of a linear molecule whose determinant keeps both mirrors through
                         the axis does not do this
    projection           [x, y, z] for each nucleus: the null vector times the change of f_ai for this coordinate when the orbitals change only
                         as orthonormality asks. Zero: the gradient is the same for all solutions
    solutions[]          two: z orthogonal to the null vector, and this z plus factor times the null vector
      solution           z
      relaxed_functions  alpha, beta: TRIANGLE, D over functions
      energy_weighted, energy_weighted_correlation     TRIANGLE, Omega over functions, and its correlation part
      gradient           terms as in correlated-gradient.json, without the dropped modes, which this model does not have; `total` with the
                         nuclear term. total of the second minus total of the first is 2 factor projection
    values, unrelaxed    as in a model
    relaxed[]            as in a model, one for each solution. Energies and traces are equal
  side_cars[]            descriptions by docs/design/side-car-format.md of four files beside this one: the relaxed matrices of
                         uhf-dropped of order one and two, binary64 and mpfr with 256 bits, each number rounded once to nearest

Scales, "Budgets of part D". The file has what follows from the numbers of a model alone, in units of e:
  binary32, wider        [unrelaxed, relaxed] for e = 2^-23 and for e = 2^-52 and every smaller e
  solution               [relaxed]: factors w of an error of z. The unrelaxed pair does not depend on it
Without a gap all three are null: there D and t are zero and the matrices exact integers.
Members of an entry:
    alpha, beta          LIST as order_one; alpha_functions, beta_functions as order_one_functions
    beta_beta, alpha_beta, alpha_alpha     LIST as order_two
The budget of an element is e x for the unrelaxed and e x + w delta z for the relaxed pair, absolute, without any other term, with
delta z = N_A (sigma + e max(right_hand_side) + e matrix_norm max |z^|) as in parts B and B2, all from the source file. Where a scale is 0
the number is exactly zero on both sides. The test forms sigma, max |z^|, delta z, and by the rules of the plan the budgets of the update,
of the occupations (row sums of these budgets), of the energies and of everything that is compared with data of the same run.

Order of the propagation, rules and data of parts B and B2:
  1. D(0) over the orbitals of a spin: 64 K e (L / gamma) A_D of part A, singles included. t_ij^ab: 64 K e (L / gamma) M / |Delta|, zero for
     frozen orbitals and for equal spins with i = j or a = b.
  2. D: D(0) with D_mi, step 2 of parts B and B2, and D_ai: z for UHF, half of it and of its error for RHF, D(0)_ai + ((U^T Z) U)_ai for ROHF,
     step 5 of part B2.
  3. ROHF: (U D) U^T with the error e |U|; of the result the triangle p >= q is taken, the other one is its copy. t: the four sums with U
     for i, j, a, b in this order, each sum of products with its rounding.
  4. gamma: the error of D plus e (|n| + |D|), D that of step 3. Over functions (C gamma) C^T with the error e |C|, triangle p >= q.
  5. Gamma: the errors of the terms of MPG-EQ-016 that can be different from zero, plus 8 e times the sum of their magnitudes. RHF, equal
     spins: t_ij^ab and t_ij^ba are two terms.
Factors w: the same with e = 0 and the error 1 of every z, 1/2 of it in the matrix of one spin of RHF.
"""

import copy
import functools
import hashlib
import itertools
import json
import math
import re
import struct
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from operator import add, mul
from pathlib import Path

import mp2_gradient_contraction as contraction
import mp2_gradient_densities as densities
import mp2_gradient_response as unrestricted
import mp2_gradient_rohf as restricted_open
from mp2_gradient_densities import (
    DIGITS, NAMES, PAIRS, SPINS, Exact, Fault, General, Model, Numbers, add_to, by_column, columns, combine, density,
    eigen, flip, focks, full, inner, key_of, keys, layout, lower, mpf, mpmath, number, peak, precision, real, reals, require,
    solve, times, triangle, turned_real, unit, upper, zeros)
from mp2_gradient_response import TYPES, Given, Sizes, errors, inertia, low_triangle, moved_model, six
from mp2_gradient_rohf import doubtful, moving, pairs, turns_of

VERSION = 1
FORMAT = "mahoqc-mp2-density-matrices-reference"
WORKING, REPEATED = 240, 280  # digits of the calculation and of its repetition; DIGITS are written
ROOT = Path(__file__).resolve().parents[2]
CONTRACTION = "correlated-gradient.json"
FOLDERS = {"mp2-densities.json": (ROOT / "modules/posthf/tests/data", densities),
           "response.json": (ROOT / "modules/response_gradient/tests/data", unrestricted),
           "rohf-response.json": (ROOT / "modules/response_gradient/tests/data", restricted_open),
           CONTRACTION: (ROOT / "modules/scf_gradient/tests/data", contraction)}
BLOCKS = {"beta_beta": (1, 1), "alpha_beta": (0, 1), "alpha_alpha": (0, 0)}  # in the order of the packed layout
KINDS = ("unrelaxed", "relaxed")


# ---- the elements that are kept ---------------------------------------------------------------------
def position(places):
    """The number of an increasing tuple, docs/design/side-car-format.md, layout rdm_spin_blocks."""
    return sum(math.comb(p, j + 1) for j, p in enumerate(places))


@functools.lru_cache(maxsize=None)
def tuples(size, block):
    """The canonical pairs of a block of order two in the order of their numbers, sorted without the formula: the last
    orbital counts most. (p, q) with p < q for equal spins; for alpha_beta p of alpha, q of beta, q counts more."""
    pool = itertools.combinations(range(size), 2) if block != "alpha_beta" else itertools.product(range(size), repeat=2)
    return sorted(pool, key=lambda x: x[::-1])


@functools.lru_cache(maxsize=None)
def elements(size, block):
    """[(p, q, r, s)] of a block, creation pair (p, q) not after the annihilation pair (r, s), which is outer."""
    pool = tuples(size, block)
    return [i + j for x, j in enumerate(pool) for i in pool[: x + 1]]


def packed_place(size, spins, up, down):
    """The place in a file of layout rdm_spin_blocks from its text: `spins` of the tuple, alpha first; up, down orbitals."""
    order, m = len(spins), sum(s == 0 for s in spins)
    count = lambda a: math.comb(size, a) * math.comb(size, order - a)
    number_of = lambda x: position(x[:m]) + math.comb(size, m) * position(x[m:])
    i, j = number_of(up), number_of(down)
    require(i <= j, "the stored triangle")
    return sum(count(a) * (count(a) + 1) // 2 for a in range(m)) + i + j * (j + 1) // 2


# ---- the numbers of a model ----------------------------------------------------------------------------
class Data:
    """A model of parts A, B or B2 with what the matrices need, each spin for itself, also for RHF. `frame`: the orbitals of the
    output; `u`: the orbitals `c` over them. core: [spin, m, i, D_mi] over `c`; places: [z, spin, r, p] over the frame, one entry
    for each spin that a condition turns. d0, d: D(0) and D over `c`, the latter from D over functions of the source file."""

    def __init__(self, name, file, source, solution=None):
        self.name, self.file = name, file
        self.core, self.places, x = [], [], None
        self.source_scales = source.get("scales") if source else None
        if file == "mp2-densities.json":
            m, r = densities.read_model(name, source)
        elif solution is None:
            m, r, x = FOLDERS[file][1].read_model(name, source)
        else:
            m, r, x = solution
        self.m, self.r, self.x, self.exact = m, r, x, m.digits is None
        self.cast = (lambda a: a) if self.exact else reals
        self.zero = F(0) if self.exact else mpf(0)
        self.c, self.metric = [self.cast(c) for c in m.orbitals], self.cast(m.overlap)
        whole = m.method == "rohf"
        self.u = turns_of(m, self.cast) if whole else [self.cast(unit(m.kr))] * 2
        self.frame = [self.cast(m.common)] * 2 if whole else self.c
        self.n = [[int(p < n) for p in range(m.kr)] for n in m.n]
        self.d0 = [self.cast(d) for d in r.correction]
        self.d, self.relaxed = self.d0, x is not None
        if x is None:
            fs = focks(self.cast(m.h), full(m.unique, m.k, self.one), [density(c, n) for c, n in zip(self.c, m.n)])
            f = [times(flip(c), a, c) for c, a in zip(self.c, fs)]
            self.coupling = [[row[n:] for row in a[:n]] for a, n in zip(f, m.n)]
            return
        share, which = (2, (0, 0)) if m.paired() else (1, SPINS)
        self.coupling = [x.coupling[t] for t in which]
        self.core = [(s, p, i, y / share) for s, t in zip(SPINS, which) for (p, i), y in x.core[t].items()]
        if whole:
            self.places = [(y, s, r_, p) for (r_, p), y in zip(pairs(m.kr, m.n), x.z) for s in moving(m.n, r_, p)]
        else:
            self.places = [(y / share, s, a, i) for turn, y in zip(unrestricted.unknowns(m), x.z) for s, i, a in turn]
        over = [[[y / share for y in row] for row in x.relaxed[t]] for t in which]
        side = [times(self.metric, c) for c in self.c]
        self.d = [times(flip(v), a, v) for v, a in zip(side, over)]
        for s in SPINS:
            self.near(times(self.c[s], self.d[s], flip(self.c[s])), over[s], "D has a part outside the orbitals")

    def one(self, x):
        return x if self.exact else real(x)

    def near(self, a, b, what):
        """Two matrices, equal in exact models."""
        require(len(a) == len(b) and peak(combine(a, b, 1, -1)) <= (0 if self.exact else mpf(10) ** (20 - DIGITS)), f"{self.name}: {what}")

    def multipliers(self):
        """D - D(0) over the orbitals `c` from the multipliers and not from D over functions."""
        out = [[[self.zero] * self.m.kr for _ in range(self.m.kr)] for _ in SPINS]
        for z, s, r, p in self.places:
            out[s][r][p] = out[s][p][r] = z
        out = [times(flip(u), a, u) for u, a in zip(self.u, out)]
        for s, p, i, y in self.core:
            out[s][p][i] = out[s][i][p] = out[s][p][i] + y
        return out


def amplitudes_of(data):
    """The unique amplitudes over the orbitals `c` from the levels, keys as in part A: ((I, J), (A, B)) and ((I,), (A,))."""
    m, out = data.m, dict(contraction.divided(data))
    if m.method == "rohf":
        for s in SPINS:
            for i, a in itertools.product(*m.active(s)):
                out[(s * m.kr + i,), (s * m.kr + a,)] = data.coupling[s][i][a - m.n[s]] / (m.levels[s][i] - m.levels[s][a])
    return out


class Matrices:
    """A pair of matrices over the frame: one[spin][p][q]; two[block] in the order of `elements`."""

    def __init__(self, one, two):
        self.one, self.two = one, two

    def numbers(self):
        for s in SPINS:
            for p, row in enumerate(self.one[s]):
                for q, x in enumerate(row):
                    yield ("gamma", NAMES[s], p, q), x
        for block, values in self.two.items():
            for j, x in enumerate(values):
                yield ("Gamma", block, j), x


# ---- first way: full tensors over turned spin orbitals ---------------------------------------------------
IMAGES = [(g, sign) for g, sign in (((0, 1, 2, 3), 1), ((1, 0, 2, 3), -1), ((0, 1, 3, 2), -1), ((1, 0, 3, 2), 1),
                                    ((2, 3, 0, 1), 1), ((3, 2, 0, 1), -1), ((2, 3, 1, 0), -1), ((3, 2, 1, 0), 1))]


class SpinOrbitals:
    """The path of the plan. One list of spin orbitals, turned at random inside the frozen, the active and the virtual space of
    each spin, where f is not diagonal; amplitudes from the linear equations of part A there; the coefficients of h and v in
    MPG-EQ-108 as they stand, and MPG-EQ-109 by averaging the full tensor over its eight images; at the end the four indices
    turned to the frame of the output. No spin block and no element MPG-EQ-012 or 016. Decimals, also for exact models."""

    def __init__(self, data):
        self.m, m = data.m, data.m
        size, self.general = m.kr, General(m)
        numbers, self.q = Numbers(f"frozen/{m.name}"), []
        for s in SPINS:
            q = [list(row) for row in self.general.turn[s]]
            space = m.frozen[s]
            for p, row in zip(space, turned_real(len(space), numbers)):
                for r, x in zip(space, row):
                    q[p][r] = x
            self.q.append(q)
        self.to_frame = [times(reals(u), q) for u, q in zip(data.u, self.q)]
        self.occupied = [s * size + i for s in SPINS for i in range(m.n[s])]
        correction = self.general.correction()
        for s in SPINS:
            require(peak(combine(correction[s], reals(data.d0[s]), 1, -1)) < mpf(10) ** (20 - DIGITS), f"{m.name}: D(0) of the source")
        self.unrelaxed = self.pair(correction)
        self.relaxed = self.pair([combine(d, combine(reals(a), reals(b), 1, -1)) for d, a, b in zip(correction, data.d, data.d0)])

    def pair(self, d):
        size, d = self.m.kr, [times(flip(q), x, q) for q, x in zip(self.q, d)]
        both = [((s, p), (s, q), d[s][p][q]) for s in SPINS for p in range(size) for q in range(size) if d[s][p][q]]
        one = [[[x + int(p == q < self.m.n[s]) for q, x in enumerate(row)] for p, row in enumerate(d[s])] for s in SPINS]
        raw = {}
        place = lambda x: x[0] * size + x[1]

        def put(p, q, r, s, x):
            raw[p, q, r, s] = raw.get((p, q, r, s), 0) + x

        for i, j in itertools.product(self.occupied, repeat=2):
            put(i, j, i, j, mpf(2))
        for p, r, x in both:
            for j in self.occupied:
                put(place(p), j, place(r), j, 4 * x)
        for (i, j, a, b), x in self.general.doubles.items():
            put(place(i), place(j), place(a), place(b), 2 * x)
        out = {}
        for key, x in raw.items():
            for g, sign in IMAGES:
                image = tuple(key[y] for y in g)
                out[image] = out.get(image, 0) + sign * x / 8
        two = {}
        for block, (s, t) in BLOCKS.items():
            table = [out.get((s * size + p, t * size + q, s * size + r, t * size + u), 0) for p, q, r, u in itertools.product(range(size), repeat=4)]
            table = turned_tensor(table, [self.to_frame[x] for x in (s, t, s, t)])
            two[block] = [table[((p * size + q) * size + r) * size + u] for p, q, r, u in elements(size, block)]
        return Matrices([times(v, x, flip(v)) for v, x in zip(self.to_frame, one)], two)


def turned_tensor(table, turns):
    """sum V_pp' W_qq' ... T_p'q'r's', one index after the other, in integers with a fixed point beyond the working precision."""
    bits = mpmath.mp.prec + 64
    whole = lambda x: int(mpmath.ldexp(x, bits)) if x else 0
    table = [whole(x) for x in table]
    for turn in turns:
        rows = [[whole(x) for x in row] for row in turn]
        rest, new = len(table) // len(rows[0]), []
        for y in range(rest):  # the first index is summed and becomes the last one
            line = table[y::rest]
            new += [sum(map(mul, row, line)) >> bits for row in rows] if any(line) else [0] * len(rows)
        table = new
    return [mpmath.ldexp(mpf(x), -bits) for x in table]


# ---- second way: operators on determinants ----------------------------------------------------------------
class Determinants:
    """MPG-EQ-013 itself, for every single element: the derivative of the energy with respect to an operator that has one
    independent number, a+_P a+_Q a_S a_R with its adjoint, over the frame of the output. The first-order function is a list of
    determinants there: every operator of an excitation is expanded in the orbitals of the frame. The part of the operator in H0
    and in the conditions is its Fock matrix, from determinants with one electron more, less, or moved. The conditions enter with
    their multipliers, so that no relaxed density is formed. Fractions in exact models."""

    def __init__(self, data, amplitudes):
        m, self.size = data.m, data.m.kr
        size, self.data = m.kr, data
        self.base = sum(1 << s * size + i for s in SPINS for i in range(m.n[s]))
        self.vacuum, self.phi = {self.base: 1}, {}
        spread = [[(s * size + p, data.u[s][p][q]) for p in range(size) if data.u[s][p][q]] for s in SPINS for q in range(size)]

        def act(state, orbital, how):
            out = {}
            for p, x in spread[orbital]:
                add_to(out, how(state, p), x)
            return out

        for (down, up), x in amplitudes.items():
            if x:
                state = self.vacuum
                for i in down:
                    state = act(state, i, lower)
                for a in reversed(up):
                    state = act(state, a, upper)
                add_to(self.phi, state, x)
        filled = [bool(self.base >> p & 1) for p in range(2 * size)]
        kets = [lower(self.vacuum, p) if filled[p] else upper(self.vacuum, p) for p in range(2 * size)]
        self.one = [(p, ket) for p, ket in enumerate(kets)]
        self.filled = filled
        self.moved = [(i, a, upper(lower(self.vacuum, i), a)) for s in SPINS for i in range(s * size, s * size + m.n[s])
                      for a in range(s * size + m.n[s], (s + 1) * size)]
        self.weights = {"unrelaxed": self.connected()}
        self.weights["relaxed"] = self.conditions()

    def connected(self):
        """<Phi|{P+ Q}|Phi> inside the spaces: what the Fock matrix of an operator is multiplied with in <Phi|H0|Phi>."""
        out, norm = {}, sum((x * x for x in self.phi.values()), self.data.zero)
        for s in SPINS:
            space = range(s * self.size, (s + 1) * self.size)
            removed = {p: lower(self.phi, p) for p in space}
            for p, q in itertools.product(space, repeat=2):
                if self.filled[p] == self.filled[q]:
                    x = inner(removed[p], removed[q]) if removed[p] and removed[q] else 0
                    out[p, q] = x - (norm if p == q and self.filled[p] else 0)
        return out

    def conditions(self):
        """The same with twice each multiplier on its condition, half of it in either place."""
        out, size, u = dict(self.weights["unrelaxed"]), self.size, self.data.u
        for z, s, r, p in self.data.places:
            for key in ((s * size + r, s * size + p), (s * size + p, s * size + r)):
                out[key] = out.get(key, 0) + z
        for s, m, i, y in self.data.core:
            for p, q in itertools.product(range(size), repeat=2):
                x = (u[s][p][m] * u[s][q][i] + u[s][p][i] * u[s][q][m]) * y
                if x:
                    key = s * size + p, s * size + q
                    out[key] = out.get(key, 0) + x
        return out

    def derivatives(self, up, down):
        """For O = a+_P a+_Q a_S a_R (up = P, Q; down = R, S) or a+_P a_Q: half of dE for O and its adjoint, both pairs."""

        def apply(state):
            for p in down:
                state = lower(state, p)
            for p in reversed(up):
                state = upper(state, p)
            return state

        image = apply(self.vacuum)
        value = image.get(self.base, 0)
        plain = value + inner(self.phi, image)
        through = apply(self.phi)
        plain += through.get(self.base, 0)
        fock = {}
        for q, ket in self.one:
            found = apply(ket)
            if value and self.filled[q]:
                fock[q, q] = value
            elif value:
                fock[q, q] = -value
            for bits, x in found.items():
                # which determinant with one electron more or less this is
                p = (bits ^ self.base).bit_length() - 1
                if bits ^ self.base == 1 << p and self.filled[p] == self.filled[q]:
                    x = x * self.one[p][1][bits]
                    fock[p, q] = fock.get((p, q), 0) + (-x if self.filled[q] else x)
        for i, a, ket in self.moved:
            ((bits, sign),) = ket.items()
            x = apply(ket).get(self.base, 0)
            if x:
                fock[i, a] = x
            if bits in image:
                fock[a, i] = sign * image[bits]
        return [plain + sum((x * self.weights[kind][key] for key, x in fock.items() if x and key in self.weights[kind]), self.data.zero)
                for kind in KINDS]

    def matrices(self):
        size, out = self.size, [Matrices([zeros(self.size, self.size) for _ in SPINS], {block: [] for block in BLOCKS}) for _ in KINDS]
        for s, p, q in itertools.product(SPINS, range(size), range(size)):
            for way, x in zip(out, self.derivatives((s * size + p,), (s * size + q,))):
                way.one[s][p][q] = x
        for block, (s, t) in BLOCKS.items():
            for p, q, r, u in elements(size, block):
                for way, x in zip(out, self.derivatives((s * size + p, t * size + q), (s * size + r, t * size + u))):
                    way.two[block].append(x)
        return out


# ---- a third calculation: the equations of the formulation ----------------------------------------------------
def spin_tables(m, amplitudes, blank):
    """t_ij^ab for (alpha, alpha), (beta, beta), (alpha, beta), all orbitals of the spin in each place: [i][j][a][b], a and b
    from the first virtual one. RHF: the bare amplitude for (alpha, beta) alone."""
    size, out = m.kr, {}
    wanted = [(0, 1)] if m.paired() else list(PAIRS.values())
    for s, t in wanted:
        out[s, t] = [[[[blank] * (size - m.n[t]) for _ in range(size - m.n[s])] for _ in range(m.n[t])] for _ in range(m.n[s])]
    for (down, up), x in amplitudes.items():
        if len(down) == 2:
            (s, i), (t, j) = (divmod(y, size) for y in down)
            a, b = up[0] - s * size - m.n[s], up[1] - t * size - m.n[t]
            if (s, t) in out:
                table = out[s, t]
                table[i][j][a][b] = x
                if s == t:
                    table[j][i][b][a], table[j][i][a][b], table[i][j][b][a] = x, -x, -x
    return out


def lower_copied(a):
    """The triangle p >= q of a product that is symmetric in exact arithmetic, copied to the other one: their errors differ."""
    return [[a[max(p, q)][min(p, q)] for q in range(len(a))] for p in range(len(a))]


class Formulas:
    """MPG-EQ-011, 016 and 017 for numbers of any kind, `Given` with errors among them. For ROHF D and t are turned first, t one
    index after the other in the order i, j, a, b. `sizes`: the sum of the magnitudes of the terms of every element."""

    def __init__(self, m, u, ds, tables, zero):
        self.m, self.zero = m, zero
        self.pairs, self.magnitudes = [], []
        if m.method == "rohf":
            ds = [[lower_copied(times(a, d, flip(a))) for a, d in zip(u, pair)] for pair in ds]
            tables = {(s, t): self.turned(table, s, t, u) for (s, t), table in tables.items()}
        self.ds, self.tables = ds, tables
        for pair in ds:
            one = [[[x + int(p < n) if p == q else x for q, x in enumerate(row)] for p, row in enumerate(d)] for d, n in zip(pair, m.n)]
            two, size = {}, {}
            for block, spins in BLOCKS.items():
                found = [self.element(pair, *spins, *places) for places in elements(m.kr, block)]
                two[block] = [sum((x for x in terms if not isinstance(x, int) or x), zero) for terms in found]
                size[block] = found
            self.pairs.append(Matrices(one, two))
            self.magnitudes.append(size)

    def turned(self, table, s, t, u):
        n, size = self.m.n, self.m.kr
        blocks = ([row[: n[s]] for row in u[s][: n[s]]], [row[: n[t]] for row in u[t][: n[t]]],
                  [row[n[s] :] for row in u[s][n[s] :]], [row[n[t] :] for row in u[t][n[t] :]])
        shape = [n[s], n[t], size - n[s], size - n[t]]
        flat = [x for a in table for b in a for c in b for x in c]
        for block in blocks:
            rest, new = len(flat) // max(len(block), 1), []
            for y in range(rest):
                line = flat[y::rest]
                new += [sum((a * x for a, x in zip(row, line)), self.zero) for row in block]
            flat = new
        values = iter(flat)
        return [[[[next(values) for _ in range(shape[3])] for _ in range(shape[2])] for _ in range(shape[1])] for _ in range(shape[0])]

    def amplitude(self, s, t, p, q, r, u):
        """The terms t_pq^ru + t_ru^pq; two for RHF with equal spins."""
        n = self.m.n
        if p >= n[s] and q >= n[t] and r < n[s] and u < n[t]:
            p, q, r, u = r, u, p, q
        if not (p < n[s] and q < n[t] and r >= n[s] and u >= n[t]):
            return []
        if self.m.paired():
            table = self.tables[0, 1]
            direct = table[p][q][r - n[s]][u - n[t]]
            return [direct] if s != t else [direct, -table[p][q][u - n[t]][r - n[s]]]
        return [self.tables[s, t][p][q][r - n[s]][u - n[t]]]

    def element(self, d, s, t, p, q, r, u):
        """The terms of MPG-EQ-016 that can be different from zero."""
        occupied = lambda spin, x: x < self.m.n[spin]
        out = []
        if q == u and occupied(t, q):
            out += [1] * (p == r and occupied(s, p)) + [d[s][p][r]]
        if p == r and occupied(s, p):
            out.append(d[t][q][u])
        if s == t:
            if q == r and occupied(s, q):
                out += [-1] * (p == u and occupied(s, p)) + [-d[s][p][u]]
            if p == u and occupied(s, p):
                out.append(-d[s][q][r])
        return out + self.amplitude(s, t, p, q, r, u)


def increments(m, change, s, t, p, q, r, v):
    """The terms of MPG-EQ-018 that are added to an element of the unrelaxed matrix."""
    n = lambda spin, y: int(y < m.n[spin])
    out = [change[s][p][r] * (n(t, q) * (q == v)), change[t][q][v] * (n(s, p) * (p == r))]
    if s == t:
        out += [-change[s][p][v] * (n(s, q) * (q == r)), -change[s][q][r] * (n(s, p) * (p == v))]
    return out


def updated(m, before, change):
    """MPG-EQ-018: the relaxed matrix from the unrelaxed one and D - D(0), both over the orbitals of the frame."""
    out = {block: [functools.reduce(add, increments(m, change, *spins, *places), x)
                   for x, places in zip(before.two[block], elements(m.kr, block))] for block, spins in BLOCKS.items()}
    return Matrices([combine(a, b) for a, b in zip(before.one, change)], out)


def update_sizes(m, way):
    """The sum of the budget of the update for every element: the old element, the increments with |D| + |D(0)| in place of
    D - D(0), and the terms of the direct filling of the relaxed matrix."""
    size = lambda a: [[abs(x) for x in row] for row in a]
    both = [combine(size(a), size(b)) for a, b in zip(way.ds[1], way.ds[0])]
    return {block: [abs(x) + sum(map(abs, increments(m, both, *spins, *places))) + sum(map(abs, terms)) for x, places, terms in
                    zip(way.pairs[0].two[block], elements(m.kr, block), way.magnitudes[1][block], strict=True)] for block, spins in BLOCKS.items()}


def equations(data, amplitudes, cast=None):
    """The third calculation. `cast` for inputs rounded to a few bits."""
    cast = cast or (lambda x: x)
    over = lambda a: [[cast(x) for x in row] for row in a]
    zero = cast(data.zero)
    way = Formulas(data.m, [over(u) for u in data.u], [[over(d) for d in pair] for pair in (data.d0, data.d)],
                   spin_tables(data.m, {key: cast(x) for key, x in amplitudes.items()}, zero), zero)
    return way


# ---- what follows from the matrices ------------------------------------------------------------------------
class Reader:
    """All elements of a stored matrix of order two by its symmetries."""

    def __init__(self, m, matrices):
        self.size, self.one, self.table = m.kr, matrices.one, {}
        for block, spins in BLOCKS.items():
            for (p, q, r, s), x in zip(elements(m.kr, block), matrices.two[block]):
                for up, down in (((p, q), (r, s)), ((r, s), (p, q))):
                    self.table[spins, up, down] = x

    def __call__(self, s, t, p, q, r, u):
        """Gamma^{p s, q t}_{r s, u t}."""
        if s > t:
            return self(t, s, q, p, u, r)
        sign = 1
        if s == t:
            if p == q or r == u:
                return 0
            if p > q:
                p, q, sign = q, p, -sign
            if r > u:
                r, u, sign = u, r, -sign
        x = self.table[(s, t), (p, q), (r, u)]
        return x if sign == 1 else -x

    def partial(self, s, t):
        """sum_R Gamma^{P R}_{Q R}, R of spin t."""
        size = range(self.size)
        return [[sum(self(s, t, p, r, q, r) for r in size) for q in size] for p in size]


class Derived:
    """Energies without the nuclear one, partial traces, the whole trace and natural occupations of a pair."""

    def __init__(self, data, matrices, integrals):
        m, read = data.m, Reader(data.m, matrices)
        self.partial = {(s, t): read.partial(s, t) for s, t in itertools.product(SPINS, repeat=2)}
        self.trace = sum((x[p][p] for x in self.partial.values() for p in range(m.kr)), data.zero)
        self.energy = integrals.energy(read)


class Integrals:
    """h and the repulsion over the frame of the output."""

    def __init__(self, data):
        m, self.size, shim = data.m, data.m.kr, copy.copy(data)
        shim.c = data.frame
        self.h = [times(flip(c), data.cast(m.h), c) for c in data.frame]
        self.zero, self.lines = data.zero, contraction.Pairs(shim)
        table = full(m.unique, m.k, data.one)
        both = [(p, q) for p in range(m.k) for q in range(p + 1)]
        self.rows, self.halves, self.known = [[table[p][q][r][s] for r, s in both] for p, q in both], {}, {}

    def repulsion(self, s, p, r, t, q, u):
        """(p r|q u), p and r of spin s, q and u of spin t."""
        key = (s, *((p, r) if p >= r else (r, p))), (t, *((q, u) if q >= u else (u, q)))
        if key not in self.known:
            one, two = key
            if one not in self.halves:
                line = self.lines(*one)
                self.halves[one] = [contraction.dot(line, row) for row in self.rows]
            self.known[key] = contraction.dot(self.halves[one], self.lines(*two)) * self.lines.scale**2
        return self.known[key]

    def energy(self, read):
        """MPG-EQ-014, first line: 1/4 sum <PQ||RS> Gamma is 1/2 sum (pr|qs) Gamma over both spins, Gamma antisymmetric."""
        size, total = range(self.size), self.zero
        for s in SPINS:
            total += sum((self.h[s][p][q] * read.one[s][p][q] for p in size for q in size), self.zero)
        for s, t in itertools.product(SPINS, repeat=2):
            for p, q, r, u in itertools.product(size, repeat=4):
                x = read(s, t, p, q, r, u)
                if x:
                    total += x * self.repulsion(s, p, r, t, q, u) / 2
        return total


def occupations(data, matrices):
    """MPG-EQ-019: eigenvalues over the orbitals of each spin and, for the sum, in the frame X of the kept modes of S.
    Decreasing."""
    m, out = data.m, {}
    (values, vectors) = m.modes["kept"]
    x = [[real(a) / mpmath.sqrt(real(v)) for a, v in zip(row, values)] for row in vectors]
    side = [times(flip(x), reals(data.metric), reals(c)) for c in data.frame]
    both = combine(*(times(v, reals(a), flip(v)) for v, a in zip(side, matrices.one)))
    out["spin_summed"] = eigen(both)[0][::-1]
    if not m.paired():
        for s in SPINS:
            out[NAMES[s]] = eigen(reals(matrices.one[s]))[0][::-1]
    return out


WINDOW = 196  # an occupation is confirmed by counting at this distance


def counted(data, matrices, found):
    """The same numbers by counting: how many eigenvalues lie below a number, from the signs of a symmetric elimination, on
    both sides of every value. The sum over the spins over the orbitals of alpha, no square root of S."""
    m, delta = data.m, mpf(10) ** -WINDOW
    cross = times(flip(reals(data.frame[0])), reals(data.metric), reals(data.frame[1]))
    whole = {"spin_summed": combine(reals(matrices.one[0]), times(cross, reals(matrices.one[1]), flip(cross)))}
    whole |= {} if m.paired() else {NAMES[s]: reals(matrices.one[s]) for s in SPINS}
    require(list(found) == list(whole), f"{m.name}: the kinds of occupations")
    for name, a in whole.items():
        values = [real(x) for x in found[name]]
        require(len(values) == m.kr and values == sorted(values, reverse=True), f"{m.name}: the number or the order of the occupations")
        for x in values:
            near = [y for y in values if abs(x - y) <= 2 * delta]
            below = sum(y < x for y in values if y not in near)
            require(all(abs(x - y) > mpf(10) ** -20 for y in values if y not in near), f"{m.name}: occupations that are nearly equal")
            require(inertia(a, x - delta) == below and inertia(a, x + delta) == below + len(near), f"{m.name}: an occupation, {name}")


def over_functions(data, matrices):
    """gamma of each spin over functions."""
    return [times(c, a, flip(c)) for c, a in zip(data.frame, matrices.one)]


# ---- scales of the budgets -----------------------------------------------------------------------------------
def equal_levels(m):
    """Whether two active occupied, two frozen or two virtual levels of a spin are equal."""
    near = 0 if m.digits is None else mpf(10) ** -150
    return any(abs(m.levels[s][p] - m.levels[s][q]) <= near for s in SPINS for space in (m.frozen[s], *m.active(s))
               for p, q in itertools.combinations(space, 2))


def with_errors(data, amplitudes, sizes, e, dz, kind):
    """`Formulas` with the errors of the plan at the rounding unit e and the error dz of every multiplier z of the source file."""
    m = data.m
    Given.rounding = 64 * m.k * e
    level = 64 * m.k * e * sizes.big_l * sizes.big_l / sizes.gap
    factor, zero, whole = level / sizes.big_l, kind(F(0)), m.method == "rohf"
    start = restricted_open.start_with_singles(m, sizes, data.coupling, e, kind) if whole else sizes.start(e) * (3 - sizes.sets)
    own = lambda a: [[Given(kind(x), e * abs(kind(x))) for x in row] for row in a]
    mark = lambda a, scale: [[Given(kind(x), factor * y) for x, y in zip(*rows)] for rows in zip(a, scale)]
    c, u = [own(x) for x in data.c], [own(x) for x in data.u]
    d0, theta = ([mark(a, start[s][w]) for s, a in enumerate(both)] for w, both in enumerate((data.d0, data.r.theta)))
    d, core = [[list(row) for row in a] for a in d0], []
    for s, p, i, _ in data.core:
        n = m.n[s]
        over = sum((c[s][mu][p] * theta[s][mu][i] for mu in range(m.k)), Given(zero, zero))
        if whole:
            over = over + 2 * sum((Given(kind(data.coupling[s][p][a - n]), level) * d0[s][a][i] for a in range(n, m.kr)), Given(zero, zero))
        d[s][p][i] = d[s][i][p] = over / Given(2 * (sizes.levels[s][i] - sizes.levels[s][p]), level)
        core.append(d[s][p][i])
    z = [zeros(m.kr, m.kr) for _ in SPINS]
    for x, s, r, p in data.places:
        z[s][r][p] = z[s][p][r] = Given(kind(x), dz / (2 if m.paired() else 1))
    for s, n in enumerate(m.n):
        back = times(flip(u[s]), z[s], u[s]) if whole else z[s]
        for a, i in itertools.product(range(n, m.kr), range(n)):
            if data.places:
                d[s][a][i] = d[s][i][a] = d0[s][a][i] + back[a][i]
    tables = {}
    size = m.kr
    for key, x in amplitudes.items():
        if len(key[0]) == 2:
            gap = abs(sum(sizes.levels[y // size][y % size] for y in key[1]) - sum(sizes.levels[y // size][y % size] for y in key[0]))
            tables[key] = Given(kind(x), factor * sizes.big_m / gap)
    way = Formulas(m, u, [d0, d], spin_tables(m, tables, Given(zero, zero)), Given(zero, zero))
    way.core, way.c = core, [own(x) for x in data.frame]
    return way


def lists_of(data, way, kind, e, functions):
    """The scales of both pairs in units of e, or for e = 0 the factors of dz: order one by spins as triangles, order two by
    blocks; over functions too if asked for."""
    m, out = data.m, []
    magnitude = lambda y: abs(y.x) if isinstance(y, Given) else abs(kind(F(y)))
    unit_of = e or 1
    for ds, sizes in zip(way.ds, way.magnitudes):
        found = {}
        for s in (0,) if m.paired() else SPINS:
            table = [[(y.d + e * (int(p == q < m.n[s]) + magnitude(y))) / unit_of for q, y in enumerate(row)] for p, row in enumerate(ds[s])]
            found[NAMES[s]] = low_triangle(table)
            if functions:
                gamma = [[Given(y.x + int(p == q < m.n[s]), x * unit_of) for q, (y, x) in enumerate(zip(*rows))]
                         for p, rows in enumerate(zip(ds[s], table))]
                over = times(way.c[s], gamma, flip(way.c[s]))
                found[f"{NAMES[s]}_functions"] = low_triangle([[y.d / unit_of for y in row] for row in over])
        for block in blocks_of(m):
            found[block] = [(sum(errors(terms)) + 8 * e * sum(map(magnitude, terms))) / unit_of for terms in sizes[block]]
        out.append(found)
    return out


def blocks_of(m):
    """The blocks that a file has: beta_beta of RHF is alpha_alpha."""
    return [block for block in BLOCKS if not (m.paired() and block == "beta_beta")]


def scales(data, amplitudes, kind=real, blocks=(*TYPES, "solution")):
    """{name: [unrelaxed, relaxed]}: for each type in units of e; solution: factors of an error of z, relaxed pair alone."""
    sizes, functions = Sizes(data.m, kind), equal_levels(data.m)
    out = dict.fromkeys((*TYPES, "solution"))
    if sizes.gap is None:
        return out
    for name in blocks:
        e = kind(F(1, 2 ** TYPES[name])) if name in TYPES else kind(F(0))
        way = with_errors(data, amplitudes, sizes, e, kind(F(name not in TYPES)), kind)
        found = lists_of(data, way, kind, e, functions)
        out[name] = found if name in TYPES else found[1:]
        if name in TYPES:
            core_scale(data, way.core, e, name)
    return out


def core_scale(data, core, e, name):
    """The error of D_mi is the one that the source file has for it."""
    if not data.core or data.x is None or data.source_scales is None:
        return
    share, written = 2 if data.m.paired() else 1, [float(F(y)) for y in data.source_scales[name]["core_multipliers"]]
    for x, y in zip(core[: len(written)], written, strict=True):
        require(abs(float(x.d / e) * share - y) <= 6e-6 * y, f"{data.name}: the scale of D_mi in the source file")


def second_scales(data, amplitudes, e):
    """The same numbers in binary64 without Given, Formulas and Sizes: whole matrices with |A| dB + dA |B| + 64 K e |A||B|, the list
    of the unique doubles of all spin orbitals, and the coefficients of MPG-EQ-109 with magnitudes over their eight images."""
    m = data.m
    low, size = (lambda a: [[float(y) for y in row] for row in a]), (lambda a: [[abs(y) for y in row] for row in a])
    k, n, t = m.k, m.kr, 64 * m.k * e

    def product(a, *others):
        for b in others:
            one, two = size(a[0]), size(b[0])
            a = times(a[0], b[0]), combine(times(one, b[1]), times(combine(a[1], one, 1, t), two))
        return a

    turn = lambda a: (flip(a[0]), flip(a[1]))
    own = lambda a: (low(a), [[e * y for y in row] for row in size(low(a))])
    level, c = low(m.levels), [own(a) for a in data.c]
    g = full(m.unique, k, float)
    coul = [[g[p][q][u][v] for u in range(k) for v in range(k)] for p in range(k) for q in range(k)]
    big_l = max(1.0, *(abs(y) for row in level for y in row))
    big = max(big_l, *(abs(y) for row in coul for y in row))
    active = [m.active(s) for s in SPINS]
    edges = [(a, b, s) for s in SPINS for a, b in ((m.frozen[s], active[s][0]), (range(m.n[s]), active[s][1])) if a and b]
    gamma = min(min(level[s][p] for p in b) - max(level[s][p] for p in a) for a, b, s in edges)
    factor, kept = t * big_l / gamma, low([m.modes["kept"][0]])[0]
    d_level, theta0 = factor * big_l, max(64 * k, max(kept) / min(kept)) * e * big
    d_scale, th_scale = unrestricted.unique_scales(m, [a[0] for a in c], level, coul, theta0, big)
    f = [low(a) for a in data.coupling]
    if m.method == "rohf":
        for s in SPINS:
            single = {(i, a): ((abs(f[s][i][a - m.n[s]]) + theta0) / (level[s][a] - level[s][i]), big / (level[s][a] - level[s][i]))
                      for i, a in itertools.product(*active[s])}
            for (i, a), (x, x0) in single.items():
                d_scale[s][i][a] = d_scale[s][a][i] = x0
                for (j, b), (y, y0) in single.items():
                    if a == b:
                        d_scale[s][i][j] += x0 * y + x * y0
                    if i == j:
                        d_scale[s][a][b] += x0 * y + x * y0
    grow = lambda a: [[factor * y for y in row] for row in a]
    d0 = [(low(a), grow(b)) for a, b in zip(data.d0, d_scale)]
    d, share, dz = [(low(a[0]), low(a[1])) for a in d0], 2 if m.paired() else 1, float(e == 0)
    for s, b in enumerate(m.n):
        inside = product(turn(c[s]), (low(data.r.theta[s]), grow(th_scale[s])))
        for p, i in itertools.product(m.frozen[s], active[s][0]) if data.relaxed else ():
            x, dx = inside[0][p][i], inside[1][p][i]
            if m.method == "rohf":
                for a in active[s][1]:
                    y, z = f[s][p][a - b], d0[s][0][a][i]
                    x, dx = x + 2 * y * z, dx + 2 * (abs(y) * d0[s][1][a][i] + abs(z) * d_level + t * abs(y * z))
            gap = 2 * (level[s][i] - level[s][p])
            y = x / gap
            for table, value in zip(d[s], (y, (dx + abs(y) * d_level) / (gap - d_level) + t * abs(y))):
                table[p][i] = table[i][p] = value
    if data.places:
        for s in SPINS:
            z = zeros(n, n), zeros(n, n)
            for x, spin, r, p in data.places:
                if spin == s:
                    z[0][r][p] = z[0][p][r] = float(x)
                    z[1][r][p] = z[1][p][r] = dz / share
            back = product(turn(own(data.u[s])), z, own(data.u[s])) if m.method == "rohf" else z
            for a, i in itertools.product(range(m.n[s], n), range(m.n[s])):
                for table, value in zip(d[s], (d0[s][0][a][i] + back[0][a][i], d0[s][1][a][i] + back[1][a][i])):
                    table[a][i] = table[i][a] = value
    # amplitudes as values and errors over all four places of each pair of spins
    t_of = {}
    for block, (s, r) in BLOCKS.items():
        t_of[s, r] = zeros(n * n * n * n, 1), zeros(n * n * n * n, 1)
    for (down, up), x in amplitudes.items():
        if len(down) == 2:
            gap = sum(level[y // n][y % n] for y in up) - sum(level[y // n][y % n] for y in down)
            for (i, j), one in ((down, 1), (down[::-1], -1)):
                for (a, b), two in ((up, 1), (up[::-1], -1)):
                    key = i // n, j // n
                    if key == (a // n, b // n) and key in t_of:
                        at = ((i % n * n + j % n) * n + a % n) * n + b % n
                        t_of[key][0][at][0], t_of[key][1][at][0] = one * two * float(x), factor * big / gap
    if m.paired():  # two terms, each the bare amplitude of unequal spins
        bare = t_of[0, 1]
        change = lambda table: [[abs(table[at][0]) + abs(table[at - at % (n * n) + at % n * n + at // n % n][0])] for at in range(n**4)]
        t_of[0, 0] = t_of[1, 1] = change(bare[0]), change(bare[1])
    us = [own(u) for u in data.u]
    if m.method == "rohf":
        for (s, r), pair in t_of.items():
            for spin in (s, r, s, r):  # the first index is turned and becomes the last one
                whole = tuple([[row[0] for row in part[q * n**3 : (q + 1) * n**3]] for q in range(n)] for part in pair)
                done = product(us[spin], whole)
                pair = tuple([[y] for column in zip(*part) for y in column] for part in done)
            t_of[s, r] = pair
        mirrored = lambda a: [[a[p][q] if q <= p else a[q][p] for q in range(n)] for p in range(n)]
        d0, d = ([tuple(mirrored(part) for part in product(u, x, turn(u))) for u, x in zip(us, both)] for both in (d0, d))
    out = []
    unit_of = e or 1.0
    for ds in (d0, d):
        found = {}
        for s in (0,) if m.paired() else SPINS:
            table = [[(ds[s][1][p][q] + e * ((p == q and p < m.n[s]) + abs(ds[s][0][p][q]))) / unit_of for q in range(n)] for p in range(n)]
            found[NAMES[s]] = low_triangle(table)
            if equal_levels(m):
                whole = [[x + (p == q and p < m.n[s]) for q, x in enumerate(row)] for p, row in enumerate(ds[s][0])]
                over = product(own(data.frame[s]), (whole, [[x * unit_of for x in row] for row in table]), turn(own(data.frame[s])))
                found[f"{NAMES[s]}_functions"] = low_triangle([[x / unit_of for x in row] for row in over[1]])
        weight = lambda s, p, q, y: ds[s][1][p][q] + 8 * e * abs(ds[s][0][p][q]) if y else 0.0

        def coefficient(x, y, z, w):
            """The terms of MPG-EQ-109 with magnitudes for four spin orbitals (spin, p), errors and 8 e times the sizes."""
            total = 0.0
            if y == w and y[1] < m.n[y[0]] and x[0] == z[0]:
                total += 4 * weight(x[0], x[1], z[1], True) + (2 * 8 * e if x == z and x[1] < m.n[x[0]] else 0.0)
            if all(v[1] < m.n[v[0]] for v in (x, y)) and all(v[1] >= m.n[v[0]] for v in (z, w)) and x[0] + y[0] == z[0] + w[0]:
                (x, y), (z, w) = sorted((x, y)), sorted((z, w))  # the element that is stored: the turns leave other errors for its images
                pair, at = t_of[x[0], y[0]], ((x[1] * n + y[1]) * n + z[1]) * n + w[1]
                total += 2 * (pair[1][at][0] + 8 * e * abs(pair[0][at][0]))
            return total

        for block in blocks_of(m):
            s, r = BLOCKS[block]
            found[block] = []
            for p, q, u, v in elements(n, block):
                places = (s, p), (r, q), (s, u), (r, v)
                found[block].append(sum(coefficient(*(places[y] for y in image)) for image, _ in IMAGES) / 8 / unit_of)
        out.append(found)
    return out


def second_derivation(data, amplitudes, written):
    """Every scale of the record against second_scales; whether there are scales is decided from the numbers of the model."""
    m = data.m
    gap = any(m.n[s] and m.kr > m.n[s] or m.frozen[s] and m.active(s)[0] for s in SPINS)
    require(list(written) == ["values", *TYPES, "solution"], f"{m.name}: the members of the scales")
    if not gap:
        require(written == {"values": []} | dict.fromkeys((*TYPES, "solution")), f"{m.name}: scales without a gap")
        return
    table = [float(F(y)) for y in written["values"]]
    for name in (*TYPES, "solution"):
        found = second_scales(data, amplitudes, 2.0 ** -TYPES[name] if name in TYPES else 0.0)
        found = found if name in TYPES else found[1:]
        require(len(found) == len(written[name]), f"{m.name}: the pairs of the scales")
        for mine, theirs in zip(found, written[name]):
            require(list(mine) == list(theirs), f"{m.name}: the members of the scales, {name}")
            for key, values in mine.items():
                others = [table[y - 1] if y else 0.0 for y in theirs[key]]
                top = max(values, default=0.0)
                for x, y in zip(values, others, strict=True):
                    require(abs(x - y) <= 6e-6 * x + 1e-9 * top + 1e-30, f"{m.name}: a scale of {key}, {name}: {x} {y}")


# ---- few bits, and changed inputs, against the scales ---------------------------------------------------------
def positions(data, pair):
    """The numbers of a pair in the order of its scales."""
    m = data.m
    for s in (0,) if m.paired() else SPINS:
        yield NAMES[s], low_triangle(pair.one[s])
    for block in blocks_of(m):
        yield block, pair.two[block]


def trial(data, amplitudes, truth, scale, bits):
    """The equations with 24 or 53 bits, every input rounded once: the largest share of the budgets without an error of z.
    The update against the direct filling by its own row of the plan, 16 e times `update_sizes`, as well."""
    name, share = {24: "binary32", 53: "wider"}[bits], 0.0
    if scale[name] is None:
        return share
    e = real(F(1, 2 ** (bits - 1)))
    with mpmath.workprec(bits):
        way = equations(data, amplitudes, lambda x: contraction.rounded(x, bits))
        update = updated(data.m, way.pairs[0], [combine(a, b, 1, -1) for a, b in zip(way.ds[1], way.ds[0])])
    for found, right, limits in zip(way.pairs, truth, scale[name]):
        for (key, values), (_, exact) in zip(positions(data, found), positions(data, right)):
            for x, y, limit in zip(values, exact, limits[key], strict=True):
                error, limit = abs(x - real(y)), e * real(limit)
                require(error <= limit, f"{data.name}: {bits} bits leave the budget of {key}")
                share = max(share, float(error / limit) if limit else 0.0)
        if equal_levels(data.m):
            with mpmath.workprec(bits):
                c = [[[contraction.rounded(x, bits) for x in row] for row in a] for a in data.frame]
                over = [low_triangle(times(a, b, flip(a))) for a, b in zip(c, found.one)]
            for s in (0,) if data.m.paired() else SPINS:
                for x, y, limit in zip(over[s], low_triangle(over_functions(data, right)[s]), limits[f"{NAMES[s]}_functions"], strict=True):
                    require(abs(x - real(y)) <= e * real(limit), f"{data.name}: {bits} bits leave the budget over functions")
    sizes = update_sizes(data.m, way)
    for block in BLOCKS:
        for x, y, size in zip(update.two[block], way.pairs[1].two[block], sizes[block], strict=True):
            require(abs(x - y) <= 16 * e * size, f"{data.name}: the update against the filling with {bits} bits")
    return share


def changed_inputs(data, amplitudes, truth, scale):
    """D(0), the multipliers and the amplitudes moved by their own budgets with random signs stay inside the scales: a test of
    their size and not of every error."""
    if scale["wider"] is None:
        return
    numbers, m, sizes = Numbers(f"moved/{data.name}"), data.m, Sizes(data.m, float)
    for name, power in TYPES.items():
        e, dz = 2.0**-power, 2.0**-power
        way = with_errors(data, amplitudes, sizes, e, dz, float)
        sign = lambda: 1 if numbers.integer(0, 1) else -1
        factor = 64 * m.k * e * sizes.big_l / sizes.gap
        moved = copy.copy(data)
        whole = m.method == "rohf"
        start = restricted_open.start_with_singles(m, sizes, data.coupling, e, float) if whole else sizes.start(e) * (3 - sizes.sets)
        pairs_of = [(p, q) for p in range(m.kr) for q in range(p + 1)]
        jumps = [{key: sign() * factor * start[s][0][key[0]][key[1]] for key in pairs_of} for s in SPINS]
        if m.paired():
            jumps[1] = jumps[0]
        shift = lambda a, jump: [[real(x) + jump.get((max(p, q), min(p, q)), 0) for q, x in enumerate(row)] for p, row in enumerate(a)]
        signs = [sign() for _ in data.places] if not m.paired() else [sign() for _ in data.places[::2] for _ in SPINS]
        moved.places = [(real(z) + x * dz / (2 if m.paired() else 1), s, r, p) for (z, s, r, p), x in zip(data.places, signs)]
        core = [sign() * float(x.d) for x in way.core]
        if m.paired():
            core[len(core) // 2 :] = core[: len(core) // 2]
        moved.core = [(s, p, i, real(x) + y) for (s, p, i, x), y in zip(data.core, core)]
        moved.zero, moved.u = mpf(0), [reals(u) for u in data.u]
        moved.d0 = [shift(a, jump) for a, jump in zip(data.d0, jumps)]
        moved.d = [combine(a, b) for a, b in zip(moved.d0, moved.multipliers())]
        t = {}
        for key, x in amplitudes.items():
            gap = abs(sum(sizes.levels[y // m.kr][y % m.kr] for y in key[1]) - sum(sizes.levels[y // m.kr][y % m.kr] for y in key[0]))
            t[key] = real(x) + sign() * factor * sizes.big_m / gap
        found = equations(moved, t).pairs
        for which, (mine, right) in enumerate(zip(found, truth)):
            for (key, values), (_, exact) in zip(positions(data, mine), positions(data, right)):
                more = scale["solution"][0][key] if which else [0] * len(values)
                for x, y, limit, w in zip(values, exact, scale[name][which][key], more, strict=True):
                    limit = e * float(limit) + dz * float(w)
                    require(abs(x - real(y)) <= limit * (1 + 1e-4) + 1e-180, f"{data.name}: a changed input leaves the scale of {key}, {name}")


def planted_residual(data, amplitudes, derived, pair):
    """Whether the two targets of a determinant with a residual are far enough apart: |E_rc - E_raw| over the budget of the relaxed
    energy, in binary128 and with 512 bits, for a multiplier whose equation is solved to the default threshold 8 e^(3/4). The terms of
    `energy_two` of the design, no level defect, a nuclear energy of 100 hartree. The plan asks for a factor of 1000."""
    m, sizes, out = data.m, Sizes(data.m, float), {}
    integrals, size = Integrals(data), range(m.kr)
    f = [zeros(m.kr, m.kr) for _ in SPINS]
    for s, n in enumerate(m.n):
        for p, q in itertools.product(size, repeat=2):
            f[s][p][q] = sizes.levels[s][p] if p == q else float(data.coupling[s][min(p, q)][max(p, q) - n]) if min(p, q) < n <= max(p, q) else 0.0
    conditions = {}
    for z, s, r, p in data.places:
        a = [[real(x) for x in row] for row in f[s]]
        over = times(reals(data.u[s]), a, flip(reals(data.u[s])))[r][p]
        key = (r, p) if m.method != "uhf" else (s, r, p)
        conditions[key] = conditions.get(key, 0) + over / (2 if m.paired() else 1)
    read = Reader(m, pair)
    for bits in (113, 512):
        e = mpf(2) ** (1 - bits)
        theta0 = max(64 * m.k, sizes.cond) * e * sizes.big_m
        total = mpf(0)
        for (down, up), x in amplitudes.items():
            gap = abs(sum(sizes.levels[y // m.kr][y % m.kr] for y in up) - sum(sizes.levels[y // m.kr][y % m.kr] for y in down))
            total += (abs(real(x)) * gap + theta0) * sizes.big_m / gap
        limit = 64 * m.k * e * (sizes.big_l / sizes.gap * total + sum(abs(real(data.d[s][p][q])) * abs(f[s][p][q]) for s in SPINS for p in size for q in size))
        size_h = sum(abs(real(integrals.h[s][p][q]) * real(pair.one[s][p][q])) for s in SPINS for p in size for q in size)
        size_g = magnitude = mpf(0)
        for s, t in itertools.product(SPINS, repeat=2):
            for p, q, r, u in itertools.product(size, repeat=4):
                x = abs(real(read(s, t, p, q, r, u)))
                if x:
                    y = real(integrals.repulsion(s, p, r, t, q, u)) - (real(integrals.repulsion(s, p, u, t, q, r)) if s == t else 0)
                    # <PQ||RS> with P of s, Q of t: for unequal spins also the images with exchanged lower indices
                    size_g += x * abs(y) / 4 * (1 if s == t else 2)
                    magnitude += x * (1 if s == t else 2)
        limit += 64 * m.k * e * (100 + size_h + size_g) + theta0 * magnitude / 2
        x, block = data.x, data.source_scales["wider"]
        z = max(abs(real(y)) for y in x.z)
        dz = real(x.inverse_norm) * (8 * e ** (mpf(3) / 4) + e * (max(real(F(y)) for y in block["right_hand_side"]) + real(F(block["matrix_norm"])) * z))
        limit += 2 * dz * sum(abs(y) for y in conditions.values())
        out[bits] = float(abs(real(derived[1].energy) - real(derived[0].energy)) / limit)
    return out


# ---- a singular response matrix ------------------------------------------------------------------------------
# A linear molecule: functions s, a pair (x, y) and a second pair (x', y'). h and the integrals do not change under a turn about
# the axis, one alpha electron stands in a mixture of x and x' and none in y. The turn of all orbitals is then a null vector of A.
SINGULAR = "uhf-singular"
AXIS_UNIT = 16384  # derivative integrals of this molecule are integers over this number


def turned_functions(table):
    """The generator of the turn about the axis on a tensor over the five functions, given as a dictionary."""
    out = {}
    for key, x in table.items():
        for place, f in enumerate(key):
            if f:  # d/dphi: x -> y, y -> -x
                to, sign = (f + 1, 1) if f % 2 else (f - 1, -1)
                new = key[:place] + (to,) + key[place + 1 :]
                out[new] = out.get(new, 0) + sign * x
    return {key: x for key, x in out.items() if x}


def part_of(table, wanted):
    """The part of a tensor whose components change with exp(+- i wanted phi), the square of the generator being -m^2, and in the
    reflection of y like y^wanted."""
    table = {key: x for key, x in table.items() if sum(f in (2, 4) for f in key) % 2 == wanted}
    for m in range(5):
        if m != wanted:
            twice = turned_functions(turned_functions(table))
            table = {key: F(twice.get(key, 0) + m * m * table.get(key, 0), m * m - wanted * wanted) for key in set(twice) | set(table)}
    return {key: x for key, x in table.items() if x}


def singular_model(seed=111):
    """The determinant (2,1): f is diagonal inside the spaces and zero between them in turned orbitals with rational coefficients;
    four numbers of h and of the integrals are solved for that."""
    numbers, k = Numbers(f"matrices/singular/{seed}"), 5
    everything = lambda rank: itertools.product(range(k), repeat=rank)
    draw = {key: numbers.part(4, 8) for key in keys(k)}
    invariant = part_of({x: draw[key_of(*x)] for x in everything(4)}, 0)
    unique = {key: invariant.get(key, F(0)) for key in keys(k)}
    plane = {"3": (F(3, 5), F(4, 5)), "4": (F(4, 5), F(3, 5)), "24": (F(24, 25), F(7, 25)), "12": (F(12, 13), F(5, 13))}

    def orbitals(first, second, order):
        c = [[F(int(p == q)) for q in range(k)] for p in range(k)]
        for (p, q), name in (((1, 3), first), ((2, 4), second)):
            x, y = plane[name]
            c[p][p], c[q][q], c[q][p], c[p][q] = x, x, y, -y
        return columns(c, order)

    c = [orbitals("24", "12", [0, 1, 2, 3, 4]), orbitals("4", "3", [0, 1, 2, 3, 4])]
    n = 2, 1
    ps = [density(a, x) for a, x in zip(c, n)]
    blank = lambda: [[F(0)] * k for _ in range(k)]

    def one(level_s, pi, mixed, other):
        out = blank()
        out[0][0] = level_s
        for p in (1, 2):
            out[p][p], out[p + 2][p + 2], out[p][p + 2], out[p + 2][p] = pi, other, mixed, mixed
        return out

    # unknown: the coupling of the pairs in h, the difference of their levels, and two kinds of integrals
    exchanged = {key: F(0) for key in keys(k)} | {key_of(1, 3, 1, 3): F(1), key_of(2, 4, 2, 4): F(1), key_of(1, 3, 2, 4): F(1)}
    second = {key: F(0) for key in keys(k)} | {key_of(1, 1, 1, 1): F(2), key_of(2, 2, 2, 2): F(2), key_of(2, 1, 2, 1): F(1)}
    changes = [(one(F(0), F(0), F(1), F(0)), None), (one(F(0), F(0), F(0), F(1)), None), (None, exchanged), (None, second)]
    base = one(F(-6), F(-2), F(0), F(1))

    def wanted(h, g):
        found = []
        for a, f in zip(c, focks(h, full(g, k), ps)):
            a = times(flip(a), f, a)
            found += [a[1][3], a[2][4]]
        return found

    nothing = {key: F(0) for key in keys(k)}
    start = wanted(base, unique)
    rows = flip([wanted(h or blank(), g or nothing) for h, g in changes])
    x = solve(rows, [-y for y in start])
    h = combine(base, combine(changes[0][0], changes[1][0], x[0], x[1]))
    unique = {key: y + x[2] * exchanged[key] + x[3] * second[key] for key, y in unique.items()}
    fs = [times(flip(a), f, a) for a, f in zip(c, focks(h, full(unique, k), ps))]
    levels = [[f[p][p] for p in range(k)] for f in fs]
    kept = [F(1)] * k, [[F(int(p == q)) for q in range(k)] for p in range(k)]
    return Model(SINGULAR, "uhf", "(2,1), an open pair on an axis: the turn of the orbitals is a null vector of the response matrix", n, ((), ()),
                 h, unique, orbitals=c, levels=levels, seed=seed, modes={"kept": kept, "dropped": ([], [[] for _ in range(k)])})


def axis_molecule():
    """Three nuclei on the axis, a shell on each and a fourth nucleus without one. Derivative integrals for every place as in part C:
    along z they do not change under a turn about the axis, as for a displacement on it; along y they change like a
    vector, as for a displacement off it; along x they are any numbers, so that this direction has no such rule."""
    mol = contraction.Molecule("axis", [1, 2, 2], [0, 1, 2], [3, 6, 1, 2],
                               [(F(0), F(0), z) for z in (F(-3, 2), F(1, 4), F(2), F(9, 2))])
    k = range(mol.k)
    square = lambda a, d: {(p, q): F(a[d][p][q]) for p in k for q in k}

    def whole(x):
        require(x.denominator == 1 and abs(x) < 2**24, "a derivative integral that is not exact in every type")
        return x.numerator

    for d, wanted in ((0, None), (1, 1), (2, 0)):
        chosen = (lambda table: table) if wanted is None else (lambda table, wanted=wanted: part_of(table, wanted))
        scaled = lambda table: {key: whole((2048 if wanted is None else 64 * 45) * y) for key, y in chosen(table).items()}
        for a in (*mol.one.values(), *mol.centers):
            table = scaled(square(a, d))
            a[d] = [[table.get((p, q), 0) for q in k] for p in k]
        places = [scaled({x: F(mol.of(d, x)[place]) for x in itertools.product(k, repeat=4)}) for place in range(4)]
        mol.two[d] = {key: tuple(table.get(key, 0) for table in places) for key in mol.two[d]}
    mol.conditions()
    return mol


class Singular(unrestricted.Varied):
    """Part B's way for A + l l^T with the null vector l, which is regular: its solution is the one orthogonal to l if y is."""

    def __init__(self, m, r, part):
        self.null = null_vector(m)
        super().__init__(m, r, part)
        both = [[x * y for y in self.null] for x in self.null]
        self.out.matrix = combine(self.out.matrix, both, 1, -1)

    def determinants(self, part, directions):
        return combine(super().determinants(part, directions), [[2 * x * y for y in self.null] for x in self.null])


def axis_change(m, mol, a, d):
    """The derivative integrals of the molecule for a nucleus and a direction: S, h and the integrals."""
    s, h, g = mol.added(a, d)
    both = [(p, q) for p in range(m.k) for q in range(p + 1)]
    over = lambda table: [[F(y, AXIS_UNIT) for y in row] for row in table]
    return over(s), over(h), {bra + ket: F(g[u][v], AXIS_UNIT) for u, bra in enumerate(both) for v, ket in enumerate(both[: u + 1])}


def null_vector(m):
    """The turn of all orbitals about the axis over the pairs of the response: c_a^T S J c_i."""
    j = [[F(0)] * m.k for _ in range(m.k)]
    for p in (1, 3):
        j[p + 1][p], j[p][p + 1] = F(1), F(-1)
    over = [times(flip(c), m.overlap, j, c) for c in m.orbitals]
    return [over[s][a][i] for ((s, i, a),) in unrestricted.unknowns(m)]


def condition_change(data, change):
    """g_x: the change of f_ai when S, h and the integrals move along `change` and the orbitals only as orthonormality asks:
    C^x = -1/2 C (C^T S^x C)."""
    m, c, (s_x, h_x, g_x) = data.m, data.c, change
    move = [times(x, times(flip(x), s_x, x)) for x in c]
    move = [[[-y / 2 for y in row] for row in a] for a in move]
    ps = [density(x, n) for x, n in zip(c, m.n)]
    p_x = []
    for x, y, n in zip(c, move, m.n):
        half = times(columns(y, range(n)), flip(columns(x, range(n))))
        p_x.append(combine(half, flip(half)))
    g, blank = full(m.unique, m.k, data.one), [[data.zero] * m.k for _ in range(m.k)]
    f = focks(m.h, g, ps)
    f_x = [combine(a, b) for a, b in zip(focks(h_x, full(g_x, m.k, data.one), ps), focks(blank, g, p_x))]
    out = []
    for x, y, a, b in zip(c, move, f, f_x):
        half = times(flip(y), a, x)
        out.append(combine(times(flip(x), b, x), combine(half, flip(half))))
    return [out[s][a][i] for ((s, i, a),) in unrestricted.unknowns(m)]


def shim_of_contraction(data, x, mol):
    """What part C's ways read, for this model."""
    out = copy.copy(data)
    out.p, out.f, out.d, out.dropped, out.molecule = x.density, x.fock, x.relaxed, 0, mol
    out.omega_c, out.truncation_c = x.omega, x.truncation
    for p, f in zip(x.density, x.fock):
        out.omega_c = combine(out.omega_c, times(p, f, p), 1, -1)
        out.truncation_c = combine(out.truncation_c, times(f, p), 1, -2)
    return out


FACTOR = F(1, 2)  # the second solution is the first one with this multiple of the null vector


def run_singular():
    precision(WORKING)
    m, mol = singular_model(), axis_molecule()
    for c in m.orbitals:
        require(times(flip(c), m.overlap, c) == unit(m.k), f"{m.name}: orthonormal orbitals")
    part = Exact(m)
    r = densities.Results(m, part)
    densities.relations(m, r, 0)
    densities.agree(m, r, densities.Results(m, General(m)), DIGITS - 15)
    way = Singular(m, r, part)
    null, x = way.null, way.out
    y_null, along = sum(a * b for a, b in zip(null, x.y)), [sum(a * b for a, b in zip(row, null)) for row in x.matrix]
    require(peak([null]) > 0 and y_null == 0 and not any(along), f"{m.name}: a null vector orthogonal to the right-hand side")
    require(all(sum(a * b for a, b in zip(row, x.z)) == y for row, y in zip(x.matrix, x.y)), f"{m.name}: A z = y")
    values = eigen(reals(x.matrix))[0]
    require(sum(abs(v) < mpf(10) ** -200 for v in values) == 1 and min(abs(v) for v in values if abs(v) > mpf(10) ** -200) > mpf(1) / 100,
            f"{m.name}: one null vector alone")
    c = m.orbitals
    equations_b = unrestricted.Formulas(m, c, m.h, full(m.unique, m.k), m.levels, x.coupling, r.correction, r.theta)
    equations_b.multipliers(lambda s, p, i: 2 * (m.levels[s][i] - m.levels[s][p]))
    require(equations_b.y == x.y and equations_b.rows() == x.matrix, f"{m.name}: the equations of part B")
    solutions, amplitudes = [], None
    for factor in (0, FACTOR):
        x = copy.copy(x)
        x.z = [a + factor * b for a, b in zip(way.out.z, null)]
        if factor:
            for ((s, i, a),), z in zip(unrestricted.unknowns(m), x.z):
                way.d[s][i][a] = way.d[s][a][i] = z
            x.relaxed, x.asymmetry = [], []
            way.out = x
            way.weights(x.density, x.fock)
        equations_b.weights(x.z)
        require(equations_b.relaxed == x.relaxed and equations_b.omega == x.omega and equations_b.whole == x.truncation, f"{m.name}: D, Omega and M")
        data = Data(m.name, None, None, (m, r, x))
        amplitudes = amplitudes_of(data)
        require(part.amplitudes() == amplitudes, f"{m.name}: the amplitudes with operators")
        shim = shim_of_contraction(data, x, mol)
        require(shim.omega_c == equations_b.omega_c, f"{m.name}: the correlation part of Omega")
        first = contraction.Added(shim, amplitudes)
        contraction.same(shim, first, contraction.Placed(shim, General(m)))
        solutions.append((data, x, shim, first.terms, ways(data, amplitudes, part)))
    nuclear, projection = mol.nuclear()[0], []
    share = F(contraction.UNIT, AXIS_UNIT)
    data = solutions[0][0]
    totals = [[[nuclear[a][d] + share * sum(terms[term][a][d] for term in contraction.TERMS) for d in range(3)] for a in mol.nuclei]
              for _, _, _, terms, _ in solutions]
    for a in mol.nuclei:
        projection.append([])
        for d in range(3):
            projection[-1].append(sum(p * q for p, q in zip(null, condition_change(data, axis_change(m, mol, a, d)))))
            require(totals[1][a][d] - totals[0][a][d] == 2 * FACTOR * projection[-1][-1], f"{m.name}: the change of the gradient with the null vector")
    require(all(row[1] == row[2] == 0 for row in projection) and all(row[0] for row in projection[:3]), f"{m.name}: the directions")
    first, second = (x for *_, x in solutions)
    require(first["unrelaxed"].one == second["unrelaxed"].one and peak(combine(first["relaxed"].one[0], second["relaxed"].one[0], 1, -1)) > F(1, 100),
            f"{m.name}: two relaxed matrices")
    done = singular_record(m, mol, r, null, solutions, amplitudes, totals, projection)
    for j, (data, *_, found) in enumerate(solutions):
        read_again(data, found, {kind: done[kind] if kind == "unrelaxed" else done[kind][j] for kind in KINDS} | {"values": done["values"]})
    singular_again(m, r, null, solutions, done)
    # the gradients as they are written: sums of the written terms, and their difference
    force = [[[F(y) for y in row] for row in solution["gradient"]["total"]] for solution in done["solutions"]]
    for a, d in itertools.product(mol.nuclei, range(3)):
        for j, solution in enumerate(done["solutions"]):
            terms = [F(rows[a][d]) for kind in ("reference", "correlation") for rows in solution["gradient"][kind].values()]
            require(force[j][a][d] == sum(terms) + F(done["molecule"]["nuclear"][a][d]), f"{m.name}: a written gradient")
        change = 2 * F(done["response"]["factor"]) * F(done["projection"][a][d])
        require(force[1][a][d] - force[0][a][d] == change, f"{m.name}: the written change of the gradient")
    return done


def singular_again(m, r, null, solutions, done):
    """The inputs of the record against the numbers of the model, and from the inputs of the record alone, by the equations of part B, its
    response, D and Omega."""
    same_as = lambda ok, what: require(ok, f"{m.name}: {what} as written")
    k, numbers = range(m.k), lambda values: [F(y) for y in values]

    def whole(values):
        require(len(values) == m.k * (m.k + 1) // 2, f"{m.name}: the length of a triangle")
        return [[F(values[max(p, q) * (max(p, q) + 1) // 2 + min(p, q)]) for q in k] for p in k]

    def sparse(entries):
        out = zeros(m.k, m.k)
        for p, q, y in entries:
            out[p][q] = out[q][p] = F(y)
        return out

    h, unique = sparse(done["one_electron"]), dict.fromkeys(keys(m.k), F(0)) | {tuple(x[:4]): F(x[4]) for x in done["repulsion"]}
    same_as(sparse(done["overlap"]) == m.overlap and h == m.h and unique == m.unique, "the integrals")
    x, found = solutions[0][1], {}
    same_as([a["spin"] for a in done["spins"]] == list(NAMES), "the spins")
    for s in SPINS:
        a = done["spins"][s]
        same_as((a["occupied"], list(a["frozen"])) == (m.n[s], m.frozen[s]) and numbers(a["levels"]) == m.levels[s], "the occupation or the levels")
        rows = {"orbitals": flip(map(numbers, a["orbitals"])), "coupling": [numbers(row) for row in a["coupling"]], "theta": flip(map(numbers, a["theta"]))}
        rows |= {name: whole(a[name]) for name in ("density", "fock", "correction")}
        for name, right in (("orbitals", m.orbitals), ("coupling", x.coupling), ("theta", r.theta), ("density", x.density), ("fock", x.fock),
                            ("correction", r.correction)):
            same_as(rows[name] == right[s], f"{name} of {NAMES[s]}")
            found.setdefault(name, []).append(rows[name])
    levels = [numbers(a["levels"]) for a in done["spins"]]
    way = unrestricted.Formulas(m, found["orbitals"], h, full(unique, m.k), levels, found["coupling"], found["correction"], found["theta"])
    way.multipliers(lambda s, p, i: 2 * (levels[s][i] - levels[s][p]))
    response = done["response"]
    same_as(way.density == found["density"] and way.fock == found["fock"], "the density or the Fock matrix")
    same_as(numbers(response["right_hand_side"]) == way.y and numbers(response["matrix"]) == low_triangle(way.rows()), "the response")
    same_as(numbers(response["null_vector"]) == null, "the null vector")
    for j, solution in enumerate(done["solutions"]):
        z = numbers(solution["solution"])
        same_as(z == [a + j * F(response["factor"]) * b for a, b in zip(solutions[0][1].z, null)], "a solution")
        way.weights(z)
        same_as([whole(solution["relaxed_functions"][name]) for name in NAMES] == way.relaxed, "D over functions")
        same_as(whole(solution["energy_weighted"]) == way.omega, "Omega")
        same_as(whole(solution["energy_weighted_correlation"]) == way.omega_c, "the correlation part of Omega")


# ---- one model, all ways ----------------------------------------------------------------------------------------
def compared(data, one, two, exactly, what):
    """Two pairs of matrices, equal as fractions or to 180 digits, absolute below 1 and relative above."""
    limit = mpf(10) ** (20 - DIGITS)
    for kind, a, b in zip(KINDS, one, two, strict=True):
        for (label, x), (other, y) in zip(a.numbers(), b.numbers(), strict=True):
            ok = x == y if exactly else abs(real(x) - real(y)) <= limit * (1 + abs(real(x)))
            require(label == other and ok, f"{data.name}: {what}, {kind} {label}")


def ways(data, amplitudes, part=None):
    """All ways and what follows from the matrices. The numbers that are written: fractions from the determinants in exact
    models, otherwise those of the spin orbitals."""
    m, name = data.m, data.name
    clean = lambda x: x if data.exact or abs(x) > mpf(10) ** (10 - DIGITS) else mpf(0)
    near = lambda x, y, what: require(abs(x - y) <= (0 if data.exact else mpf(10) ** (20 - DIGITS)), f"{name}: {what}")
    for s, change in enumerate(data.multipliers()):
        data.near(change, combine(data.d[s], data.d0[s], 1, -1), "D from the multipliers and from the file over functions")
    path = SpinOrbitals(data)
    general = path.general.amplitudes()
    require(set(general) == set(amplitudes) and all(abs(real(x) - real(general[key])) < mpf(10) ** (20 - DIGITS) for key, x in amplitudes.items()),
            f"{name}: the amplitudes from the linear equations")
    if part:
        require(part.amplitudes() == amplitudes, f"{name}: the amplitudes with operators")
    spin, dets, third = [path.unrelaxed, path.relaxed], Determinants(data, amplitudes).matrices(), equations(data, amplitudes)
    compared(data, spin, dets, False, "spin orbitals and determinants")
    compared(data, dets, third.pairs, data.exact, "determinants and equations")
    update = updated(m, dets[0], [combine(a, b, 1, -1) for a, b in zip(third.ds[1], third.ds[0])])
    compared(data, [dets[0], update], dets, data.exact, "the update")
    # rounding errors of zeros are written as zeros, by the rule of part A
    truth = dets if data.exact else [Matrices([[[clean(x) for x in row] for row in a] for a in y.one], {key: [clean(x) for x in v] for key, v in y.two.items()})
                                     for y in spin]
    integrals = Integrals(data)
    derived = [Derived(data, x, integrals) for x in truth]
    raw = sum(data.one(x) for x in (data.r.reference, data.r.singles, data.r.doubles))
    near(derived[0].energy, raw, "the energy of the unrelaxed pair")
    near(derived[1].energy, raw + (data.one(data.x.shift) if data.x else 0), "the energy of the relaxed pair")
    for kind, x, y, ds in zip(KINDS, truth, derived, third.ds):
        relations(data, kind, x, y, ds, near, integrals)
    found = [occupations(data, x) for x in truth]
    for x, y in zip(truth, found):
        counted(data, x, y)
        for spin_name, values in y.items():
            wanted = sum(m.n) if spin_name == "spin_summed" else m.n[NAMES.index(spin_name)]
            require(abs(sum(values) - wanted) < mpf(10) ** (20 - DIGITS), f"{name}: the sum of the occupations")
    for x, ds in zip(truth, (data.d0, data.d)):
        for s, a in enumerate(over_functions(data, x)):
            data.near(a, combine(density(data.c[s], m.n[s]), times(data.c[s], ds[s], flip(data.c[s]))), "the density over functions")
    return {"unrelaxed": truth[0], "relaxed": truth[1], "derived": derived, "occupations": found}


def relations(data, kind, matrices, derived, ds, near, integrals):
    """MPG-EQ-015, the rule of a state that must not hold, MPG-EQ-111, and the symmetries of the whole matrix."""
    m, name, size = data.m, f"{data.name}, {kind}", range(data.m.kr)
    sign = lambda s, p, q: 1 - int(p < m.n[s]) - int(q < m.n[s])
    state = 0
    for (s, t), table in derived.partial.items():
        for p, q in itertools.product(size, repeat=2):
            extra = sign(s, p, q) * ds[s][p][q] if s == t else 0
            near(table[p][q], (m.n[t] - (s == t)) * matrices.one[s][p][q] + extra, f"{kind}: a partial trace")
            state = max(state, abs(extra))
    n = sum(m.n)
    near(derived.trace, n * (n - 1) + 2 * sum(ds[s][p][p] for s in SPINS for p in range(m.n[s], m.kr)), f"{kind}: the whole trace")
    correlated = any(peak(d) for d in ds)
    require((state > 0) == correlated, f"{name}: the rule of a state")
    read = Reader(m, matrices)
    # a part a_pr b_qs with antisymmetric a, b: no energy and no trace sees it, a general operator does
    if m.kr > 1:
        numbers = Numbers(f"unseen/{data.name}")
        a, b = ([[0] * m.kr for _ in size] for _ in SPINS)
        for table in (a, b):
            for p, q in itertools.combinations(size, 2):
                table[p][q] = numbers.integer(1, 9)
                table[q][p] = -table[p][q]
        if m.paired():
            b = a
        energy = data.zero
        for p, q, r, u in itertools.product(size, repeat=4):
            energy += a[p][r] * b[q][u] * integrals.repulsion(0, p, r, 1, q, u)
        near(energy, 0, "the energy of the part that real integrals do not see")
        trace = [sum(a[p][r] * b[q][q] for q in size) for p in size for r in size]
        require(not any(trace) and any(a[p][r] * b[q][u] for p, q, r, u in elements(m.kr, "alpha_beta")), f"{name}: the unseen part")
    derived.unseen = unseen_part(m, matrices)


def unseen_part(m, matrices):
    """The largest element of the part of alpha_beta that is antisymmetric in (p, r) and in (q, u), MPG-EQ-111."""
    read, size = Reader(m, matrices), range(m.kr)
    return max((abs(read(0, 1, p, q, r, u) - read(0, 1, r, q, p, u) - read(0, 1, p, u, r, q) + read(0, 1, r, u, p, q)) / 4
                for p, q, r, u in itertools.product(size, repeat=4)), default=0)


# ---- the file ------------------------------------------------------------------------------------------------------
class Table:
    """The different magnitudes of a record, each once; a number is the signed place in the list, from 1, and 0 for zero."""

    def __init__(self, write):
        self.write, self.places = write, {}

    def __call__(self, x):
        text = self.write(x)
        if text == "0":
            return 0
        sign = -1 if text.startswith("-") else 1
        return sign * self.places.setdefault(text.lstrip("-"), len(self.places) + 1)

    def values(self):
        return list(self.places)


def pair_record(data, matrices, derived, found, table):
    m = data.m
    spins = (0,) if m.paired() else SPINS
    out = {"order_one": {NAMES[s]: [table(x) for x in low_triangle(matrices.one[s])] for s in spins}}
    if equal_levels(m):
        over = over_functions(data, matrices)
        out["order_one_functions"] = {NAMES[s]: [table(x) for x in low_triangle(over[s])] for s in spins}
    out["order_two"] = {block: [table(x) for x in matrices.two[block]] for block in blocks_of(m)}
    out["partial_traces"] = {f"{NAMES[s]}_{NAMES[t]}": [table(x) for x in low_triangle(derived.partial[s, t])] for s in spins for t in SPINS}
    out["whole_trace"], out["energy"] = number(derived.trace), number(derived.energy)
    out["occupations"] = {name: [number(x) for x in values] for name, values in found.items()}
    return out


def scales_record(scale):
    table = Table(lambda x: six(x))
    blocks = {name: pairs_of and [{key: [table(x) for x in values] for key, values in x.items()} for x in pairs_of] for name, pairs_of in scale.items()}
    return {"values": table.values()} | blocks


def amplitudes_record(m, amplitudes):
    r = densities.Results.__new__(densities.Results)
    r.amplitudes = amplitudes
    return densities.listed(m, r)


def record(data, amplitudes, found, scale, known):
    """known: the record of part C with the same amplitudes, or None."""
    listed = amplitudes_record(data.m, amplitudes)
    if known is not None:
        ours = {key: x for key, x in listed.items() if key not in NAMES}
        require(list(ours) == list(known["amplitudes"]), f"{data.name}: the blocks of the amplitudes of part C")
        for key, values in ours.items():
            for x, y in zip(values, known["amplitudes"][key], strict=True):
                close = x[-1] == y[-1] if data.exact else abs(real(F(x[-1])) - real(F(y[-1]))) < mpf(10) ** (20 - DIGITS)
                require(x[:-1] == y[:-1] and close, f"{data.name}: the amplitudes of part C")
        listed = None
    table = Table(number)
    pairs_of = {kind: pair_record(data, found[kind], *rest, table) for kind, *rest in zip(KINDS, found["derived"], found["occupations"])}
    return {"name": data.name, "source": data.file, "exact": data.exact, "amplitudes": listed, "values": table.values()} | pairs_of | {
        "scales": scales_record(scale)}


def read_again(data, found, x):
    """The record gives the numbers: every LIST from its text, traces by adding elements of the text, energies and occupations."""
    m, names = data.m, [NAMES[s] for s in ((0,) if data.m.paired() else SPINS)]
    value = lambda j: F(0) if j == 0 else F(x["values"][j - 1]) if j > 0 else -F(x["values"][-j - 1])
    near = lambda a, b: a == b if data.exact else abs(real(a) - real(b)) <= mpf(10) ** (20 - DIGITS) * (1 + abs(real(b)))
    corners = [(p, q) for p in range(m.kr) for q in range(p + 1)]
    for which, kind in enumerate(KINDS):
        written_pair, matrices, derived = x[kind], found[kind], found["derived"][which]
        over = written_pair.get("order_one_functions")
        require(list(written_pair["order_one"]) == names and (list(over) == names if equal_levels(m) else over is None), f"{data.name}: the parts of order one")
        for name in names:
            values, s = [value(j) for j in written_pair["order_one"][name]], NAMES.index(name)
            require(len(values) == len(corners) and all(near(y, matrices.one[s][p][q]) for y, (p, q) in zip(values, corners)),
                    f"{data.name}: order one as it is written")
            if over:  # the sum over all pairs of orbitals of this spin, from the text of order one
                at = {key: data.one(y) for pq, y in zip(corners, values) for key in (pq, pq[::-1])}
                for (mu, nu), j in zip([(p, q) for p in range(m.k) for q in range(p + 1)], over[name], strict=True):
                    x_y = sum((data.frame[s][mu][p] * y * data.frame[s][nu][q] for (p, q), y in at.items()), data.zero)
                    require(near(value(j), x_y), f"{data.name}: order one over functions as it is written")
        table = {}
        for block, (s, t) in BLOCKS.items():
            values = written_pair["order_two"]["alpha_alpha" if m.paired() and block == "beta_beta" else block]
            for (p, q, r, u), j, y in zip(elements(m.kr, block), values, matrices.two[block], strict=True):
                j = value(j)
                require(near(j, y), f"{data.name}: order two as it is written")
                for a, b, c, d in ((p, q, r, u), (r, u, p, q)):
                    table[s, t, a, b, c, d] = table[t, s, b, a, d, c] = j
                    if s == t:
                        table[s, s, b, a, c, d] = table[s, s, a, b, d, c] = -j
        total = 0
        for s, t in itertools.product(SPINS, repeat=2):
            traces = [sum(table.get((s, t, p, r, q, r), 0) for r in range(m.kr)) for p, q in corners]
            total += sum(y for y, (p, q) in zip(traces, corners) if p == q)
            if NAMES[s] in names:
                listed = written_pair["partial_traces"][f"{NAMES[s]}_{NAMES[t]}"]
                require(len(listed) == len(corners) and all(near(value(j), y) for j, y in zip(listed, traces)), f"{data.name}: a partial trace as it is written")
        require(near(F(written_pair["whole_trace"]), total) and near(F(written_pair["energy"]), derived.energy), f"{data.name}: trace or energy as written")
        for name, values in found["occupations"][which].items():
            limit = mpf(10) ** (1 - DIGITS)
            require(all(abs(real(F(j)) - y) <= limit * max(1, abs(y)) for j, y in zip(written_pair["occupations"][name], values, strict=True)),
                    f"{data.name}: an occupation as it is written")


def zeros_of(data, x):
    """An element is zero in the file wherever its scales are."""
    written = x["scales"]
    if written["wider"] is None:
        return
    for which, kind in enumerate(KINDS):
        chosen = x[kind]["order_one"] | {f"{key}_functions": y for key, y in x[kind].get("order_one_functions", {}).items()} | x[kind]["order_two"]
        require(set(chosen) == set(written["wider"][which]), f"{data.name}: the members of the scales")
        for key, values in chosen.items():
            for y, w in zip(values, written["wider"][which][key], strict=True):
                require(w or not y, f"{data.name}: a number without a scale in {key}")


def singular_record(m, mol, r, null, solutions, amplitudes, totals, projection):
    """The model with a singular response matrix: inputs, both solutions, the molecule and the derivative of the energy."""
    x, plain = solutions[0][1], lambda values: [number(y) for y in values]
    chosen = contraction.molecule_record(mol)
    del chosen["nuclear_scale"]
    table, pairs_of, out = Table(number), [], []
    first = solutions[0]
    unrelaxed = pair_record(first[0], first[4]["unrelaxed"], first[4]["derived"][0], first[4]["occupations"][0], table)
    for data, y, shim, terms, found in solutions:
        share = F(contraction.UNIT, AXIS_UNIT)
        scaled = lambda rows: [[number(share * z) for z in row] for row in rows]
        pairs_of.append(pair_record(data, found["relaxed"], found["derived"][1], found["occupations"][1], table))
        out.append({
            "solution": plain(y.z), "relaxed_functions": {NAMES[s]: plain(low_triangle(y.relaxed[s])) for s in SPINS},
            "energy_weighted": plain(low_triangle(y.omega)), "energy_weighted_correlation": plain(low_triangle(shim.omega_c)),
            "gradient": {kind: {name: scaled(terms[kind, name]) for name in names if name != "truncation"}
                         for kind, names in (("reference", contraction.REFERENCE), ("correlation", contraction.CORRELATION))}
            | {"total": [plain(row) for row in totals[len(out)]]}})
    require(first[4]["derived"][0].energy == solutions[1][4]["derived"][0].energy == first[4]["derived"][1].energy == solutions[1][4]["derived"][1].energy
            and first[4]["derived"][1].trace == solutions[1][4]["derived"][1].trace, f"{m.name}: energies and traces of both solutions")
    spins = [{"spin": NAMES[s], "occupied": m.n[s], "frozen": m.frozen[s], "levels": plain(m.levels[s]), "orbitals": by_column(m.orbitals[s]),
              "coupling": [plain(row) for row in x.coupling[s]], "density": plain(low_triangle(x.density[s])), "fock": plain(low_triangle(x.fock[s])),
              "correction": plain(low_triangle(r.correction[s])), "theta": by_column(r.theta[s])} for s in SPINS]
    return {
        "name": m.name, "note": m.note, "seed": m.seed, "exact": True, "reference": m.method, "stationary": True, "functions": m.k, "orbital_count": m.kr,
        "overlap": triangle(m.overlap), "one_electron": triangle(m.h), "repulsion": [[*key, number(y)] for key, y in sorted(m.unique.items()) if y],
        "spins": spins, "amplitudes": amplitudes_record(m, amplitudes),
        "energies": {"reference": number(r.reference), "doubles": number(r.doubles)},
        "response": {"right_hand_side": plain(x.y), "matrix": plain(low_triangle(x.matrix)), "null_vector": plain(null), "factor": number(FACTOR)},
        "unit": f"1/{AXIS_UNIT}", "molecule": chosen, "projection": [plain(row) for row in projection],
        "solutions": out, "values": table.values(), "unrelaxed": unrelaxed, "relaxed": pairs_of}


# ---- packed files ------------------------------------------------------------------------------------------------------
PACKED = "uhf-dropped"  # one beta electron, so that beta_beta is not zero; five functions and four orbitals
ENCODINGS = (("binary64", "bin"), ("mpfr", "txt"))
PRECISION_BITS = 256


def rounded_text(x, bits):
    """A fraction rounded to nearest with this precision, and this number in the form of docs/design/scalar-types.md for `mpfr`."""
    digits = next(d for d in range(1, bits) if 10**d >= 2**bits) + 1  # ceil(p log10 2) + 1; 2^p is no power of ten
    if x == 0:
        return "0." + "0" * (digits - 1) + "e+00"
    shift = bits - (abs(x.numerator).bit_length() - x.denominator.bit_length())
    whole = round(abs(x) * F(2) ** shift)
    while whole.bit_length() > bits:
        shift -= 1
        whole = round(abs(x) * F(2) ** shift)
    value, power = whole / F(2) ** shift, 0
    power = len(str(value.numerator)) - len(str(value.denominator))
    power -= value < F(10) ** power
    lead = round(value * F(10) ** (digits - 1 - power))
    if lead == 10**digits:
        lead, power = lead // 10, power + 1
    text = str(lead)
    return f"{'-' if x < 0 else ''}{text[0]}.{text[1:]}e{'-' if power < 0 else '+'}{abs(power):02d}"


def packed_files(x, size):
    """name -> bytes, and the descriptions, from the relaxed pair of a record and the text of side-car-format.md alone. Every
    place comes from the index formula, and every place is written once."""
    value = lambda j: F(0) if j == 0 else (1 if j > 0 else -1) * F(x["values"][abs(j) - 1])
    chosen, files, out = x["relaxed"], {}, []
    one = {packed_place(size, (s,), (q,), (p,)): value(chosen["order_one"][NAMES[s]][p * (p + 1) // 2 + q])
           for s in SPINS for p in range(size) for q in range(p + 1)}
    two = {packed_place(size, spins, places[:2], places[2:]): value(y)
           for block, spins in BLOCKS.items() for places, y in zip(elements(size, block), chosen["order_two"][block], strict=True)}
    for order, table in ((1, one), (2, two)):
        length = sum(math.comb(size, m) * math.comb(size, order - m) * (math.comb(size, m) * math.comb(size, order - m) + 1) // 2 for m in range(order + 1))
        require(sorted(table) == list(range(length)), "the places of a packed file")
        for kind, extension in ENCODINGS:
            values = [table[place] for place in range(length)]
            if kind == "binary64":
                data = b"".join(struct.pack("<d", y.numerator / y.denominator) for y in values)
            else:
                data = "".join(rounded_text(y, PRECISION_BITS) + "\n" for y in values).encode("ascii")
            name = f"{PACKED}.mp2_rdm{order}_relaxed.{extension}"
            files[name] = data
            entry = {"unit": "dimensionless", "shape": [length], "file": name, "element_type": kind}
            entry |= {"precision_bits": PRECISION_BITS} if kind == "mpfr" else {}
            entry |= {"complex": False} | ({"byte_order": "little"} if kind == "binary64" else {})
            out.append(entry | {"symmetry": "rdm_spin_blocks", "packing": {"order": order, "orbitals": size}, "sha256": hashlib.sha256(data).hexdigest()})
    return files, out


def nearest(y, exact):
    """Whether the binary64 number y is `exact` rounded to nearest, ties to even: no neighbour is nearer."""
    away = abs(F(y) - exact)
    others = [abs(F(math.nextafter(y, to)) - exact) for to in (-math.inf, math.inf)]
    return away < min(others) or away == min(others) and struct.unpack("<q", struct.pack("<d", y))[0] % 2 == 0


def read_back(files, descriptions, x, size):
    """Every element again from the bytes: the places counted in loops, without the index formula, every number against the fraction
    rounded in another way, and every member of a description."""
    digits = math.ceil(PRECISION_BITS * math.log10(2))  # those behind the point
    form = re.compile(rf"-?[0-9]\.[0-9]{{{digits}}}e[+-][0-9]{{2,}}")
    require([entry["file"] for entry in descriptions] == list(files) and len(files) == 4, "the names of the packed files")
    for entry, order, binary in zip(descriptions, (1, 1, 2, 2), (True, False) * 2, strict=True):
        name, data = f"{PACKED}.mp2_rdm{order}_relaxed.{'bin' if binary else 'txt'}", files[entry["file"]]
        if order == 1:
            places = [("order_one", NAMES[s], p * (p + 1) // 2 + q) for s in (1, 0) for p in range(size) for q in range(p + 1)]
        else:
            places = [("order_two", block, j) for block in ("beta_beta", "alpha_beta", "alpha_alpha") for j in range(len(x["relaxed"]["order_two"][block]))]
        wanted = {"unit": "dimensionless", "shape": [len(places)], "file": name, "complex": False, "symmetry": "rdm_spin_blocks",
                  "packing": {"order": order, "orbitals": size}, "sha256": hashlib.sha256(data).hexdigest()}
        wanted |= {"element_type": "binary64", "byte_order": "little"} if binary else {"element_type": "mpfr", "precision_bits": PRECISION_BITS}
        require(layout(dict(sorted(entry.items()))) == layout(dict(sorted(wanted.items()))), f"{name}: the description")
        if binary:
            found = [y for (y,) in struct.iter_unpack("<d", data)]
        else:
            require(data.endswith(b"\n") and b"\r" not in data, f"{name}: the ends of the lines")
            found = data.decode("ascii")[:-1].split("\n")
            require(all(form.fullmatch(y) for y in found), f"{name}: the form of a number")
        for (part, block, j), y in zip(places, found, strict=True):
            index = x["relaxed"][part][block][j]
            exact = F(0) if index == 0 else (1 if index > 0 else -1) * F(x["values"][abs(index) - 1])
            if binary:
                ok = nearest(y, exact) and (exact != 0 or math.copysign(1, y) == 1)
            else:  # mpmath rounds the quotient once; the text is this number to half a unit of its last digit
                with mpmath.workprec(PRECISION_BITS):
                    rounded = mpf(exact.numerator) / exact.denominator
                    ok = mpf(y) == rounded
                sign, mantissa, power, _ = rounded._mpf_
                unit_of_last = F(10) ** (int(y.partition("e")[2]) - digits)
                ok = ok and 2 * abs(F(y) - (-1) ** sign * int(mantissa) * F(2) ** power) <= unit_of_last and (exact != 0 or y[0] != "-")
            require(ok, f"{name}: element {part} {block} {j}")


# ---- which models ---------------------------------------------------------------------------------------------------------
def sources():
    """file -> {name: record} of the three files with models, and the amplitudes of part C by name. The files have checks of their own."""
    out = {}
    for name, (folder, part) in FOLDERS.items():
        with open(folder / name, encoding="utf-8") as file:
            try:
                data = json.load(file)
                found = [(x["name"], x) for x in data["models"]]
                require(data["format"] == part.FORMAT and data["version"] == part.VERSION, f"the format of {name}")
            except (KeyError, TypeError, ValueError) as error:
                raise Fault(f"{name}: a malformed file: {error!r}") from error
        require(len({x for x, _ in found}) == len(found), f"{name}: a name of a model twice")
        out[name] = dict(found)
    return out


def every_model(found):
    """All models of parts A, B and B2: (file, name). The checks run for all of them."""
    return [(file, name) for file in FOLDERS if file != CONTRACTION for name in found[file]]


def cases(data, found):
    """What a model shows, from its numbers."""
    m, d0, d, size = data.m, data.d0, data.d, range(data.m.kr)
    near = mpf(10) ** -150
    big = lambda x: abs(real(x)) > near
    doubles = lambda s, t: len(m.active(s)[0]) * len(m.active(t)[0]) * len(m.active(s)[1]) * len(m.active(t)[1]) if s != t else (
        math.comb(len(m.active(s)[0]), 2) * math.comb(len(m.active(s)[1]), 2))
    between = any(big(d[s][a][i]) for s in SPINS for i in range(m.n[s]) for a in range(m.n[s], m.kr))
    relaxed, unrelaxed = found["relaxed"], found["unrelaxed"]
    top = max(real(x) for x in found["occupations"][1]["spin_summed"]) if m.kr else 0
    mixed = m.method == "rohf" and any(sum(big(data.u[s][p][i]) for p in size) > 1 for s in SPINS for i in m.frozen[s])
    beta = max((abs(real(x)) for x in relaxed.two["beta_beta"]), default=0)
    shifted = data.x is not None and big(data.x.shift)
    out = {
        "rhf": m.method == "rhf", "uhf": m.method == "uhf", "rohf": m.method == "rohf",
        "unequal cores": m.frozen[0] != m.frozen[1], "different numbers of frozen orbitals": len(m.frozen[0]) != len(m.frozen[1]),
        "frozen orbitals that are not the first columns": any(x and x != list(range(len(x))) for x in m.frozen),
        "a frozen orbital that is a mixture of common ones": mixed,
        "a frozen mixture with doubles of both spins": mixed and doubles(0, 1) > 0 and bool(m.frozen[1]),
        "a dropped mode": m.kr < m.k, "two dropped modes": m.kr < m.k - 1,
        "one beta electron": m.n[1] == 1, "one beta electron, beta_beta not zero": m.n[1] == 1 and beta > 0,
        "no beta electron": m.n[1] == 0, "three open orbitals": m.n[0] - m.n[1] == 3, "two open orbitals": m.n[0] - m.n[1] == 2 and m.method == "rohf",
        "every electron frozen": all(len(x) == n for x, n in zip(m.frozen, m.n)), "one spin frozen": m.method == "uhf" and len(m.frozen[1]) == m.n[1] > 0 and doubles(0, 0) > 0,
        "no virtual orbital": m.kr == m.n[0] == m.n[1], "no virtual orbital of alpha": m.kr == m.n[0] > m.n[1],
        "a residual": not m.stationary, "two targets of the energy": shifted, "singles alone": doubles(0, 0) + doubles(1, 1) + doubles(0, 1) == 0 and any(peak(a) for a in d0),
        "a relaxed matrix between the spaces": between, "a core and multipliers": any(big(y) for *_, y in data.core),
        "equal levels": equal_levels(m), "an occupation above two": top > 2 + mpf(10) ** -100,
        "a part of alpha_beta that real integrals do not see": big(found["derived"][1].unseen),
        "different orbitals of the spins": m.method == "uhf" and peak(combine(reals(data.c[0]), reals(data.c[1]), 1, -1)) > near}
    require(unrelaxed.two["beta_beta"] or m.kr < 2, f"{m.name}: the block of beta")
    return [name for name, holds in out.items() if holds]


# ---- running a model -------------------------------------------------------------------------------------------------------
def calculated(name, file, source, operators):
    data = Data(name, file, source)
    amplitudes = amplitudes_of(data)
    part = Exact(data.m) if operators and data.exact else None
    if part:
        require(part.correction() == data.d0, f"{name}: D(0) of the source with operators")
    return data, amplitudes, ways(data, amplitudes, part)


def run(name, file, source, known, wanted):
    """All checks of a model, and its record if it is `wanted`."""
    precision(WORKING)
    data, amplitudes, found = calculated(name, file, source, True)
    scale = scales(data, amplitudes)
    shows = cases(data, found)
    done = record(data, amplitudes, found, scale, known)
    zeros_of(data, done)
    read_again(data, found, done)
    check_scales(data, amplitudes, done["scales"])
    second_derivation(data, amplitudes, done["scales"])
    truth = found["unrelaxed"], found["relaxed"]
    share = max(trial(data, amplitudes, truth, scale, bits) for bits in (24, 53))
    changed_inputs(data, amplitudes, truth, scale)
    text = f"{file} {name}: the ways agree; {share:.1e} of a budget with 24 and 53 bits"
    if "two targets of the energy" in shows:
        apart = planted_residual(data, amplitudes, found["derived"], found["relaxed"])
        require(min(apart.values()) >= 1000, f"{name}: the two targets of the energy are not far enough apart")
        text += f"; the two targets {apart[113]:.1e} (binary128) and {apart[512]:.1e} (512 bits) budgets apart"
    if not data.exact:
        text += f"; the repetition uses {repeated(name, file, source, data, found, scale):.0e} of what is allowed"
    return done if wanted else None, text, shows


def repeated(name, file, source, data, found, scale):
    """The path of the plan with more digits from the same numbers of the source: at most 1/1000 of the budgets of 512 bits,
    and of the rounding unit of that type for what has no budget here."""
    precision(REPEATED)
    again, unit_512 = calculated(name, file, source, False)[2], densities.UNIT_512
    ratio = 0.0
    for which, kind in enumerate(KINDS):
        for (key, values), (_, others) in zip(positions(data, found[kind]), positions(data, again[kind]), strict=True):
            for x, y, limit in zip(values, others, scale["wider"][which][key], strict=True):
                require(limit or x == y == 0 or abs(x - y) < mpf(10) ** -190, f"{name}: a repeated zero")
                ratio = max(ratio, float(abs(x - y) / (limit * unit_512) * 1000)) if limit else ratio
        plain = [(found["derived"][which].energy, again["derived"][which].energy), (found["derived"][which].trace, again["derived"][which].trace)]
        plain += [xy for key, values in found["occupations"][which].items() for xy in zip(values, again["occupations"][which][key], strict=True)]
        for x, y in plain:
            ratio = max(ratio, float(abs(x - y) / (unit_512 * max(1, abs(x))) * 1000))
    require(ratio <= 1, f"{name}: the repetition")
    precision(WORKING)
    return ratio


def check_scales(data, amplitudes, written):
    """The scales formed again are the same text: in binary64, and with all digits for a block in which that can decide a sixth
    digit. The text of the file has no part in this choice."""
    found = scales(data, amplitudes, float)
    again = [name for name, block in found.items() if block and any(doubtful(x) for x in block)]
    if again:
        exact = scales(data, amplitudes, real, again)
        found |= {name: exact[name] for name in again}
    require(layout(scales_record(found)) == layout(written), f"{data.name}: a scale")
    return found


def text_of(content):
    models, singular, descriptions = content
    return layout({"format": FORMAT, "version": VERSION, "digits": DIGITS, "working_digits": WORKING, "repeated_digits": REPEATED,
                   "generator": "tools/reference/mp2-gradient-oracle.py", "models": models, "singular": singular, "side_cars": descriptions}) + "\n"


# ---- differences of energies: experiments of their own, no fixture ---------------------------------------------------------------
STEP = F(1, 10**10)
DIFFERENCE_DIGITS = 60
OPERATORS = ("one-electron", "two-electron", "unseen by real integrals")


class Perturbed:
    """Energies of a Hamiltonian with any one- and two-electron numbers over spin orbitals, antisymmetric and symmetric under the
    exchange of both pairs, no other symmetry. The orbitals are optimized again from the conditions of the determinant by steps
    with the response matrix of the source file, which decides how fast they converge and not to what. The projectors of the determinant are the only densities."""

    def __init__(self, data, matrix, null=None):
        self.data, self.m, size = data, data.m, data.m.kr
        rows = combine(reals(matrix), [[x * y for y in null] for x in null]) if null else reals(matrix)
        self.inverse = flip([solve(rows, column) for column in unit(len(rows))]) if rows else []
        order = unrestricted.unknowns(self.m) if self.m.method != "rohf" else [[(s, p, r) for s in moving(self.m.n, r, p)] for r, p in pairs(size, self.m.n)]
        self.unknowns = order
        self.integrals(Integrals(data))

    def integrals(self, over):
        size = range(self.m.kr)
        self.h = [reals(a) for a in over.h]
        self.v = {}
        for s, t in BLOCKS.values():
            self.v[s, t] = [real(over.repulsion(s, p, r, t, q, u)) - (real(over.repulsion(s, p, u, t, q, r)) if s == t else 0)
                            for p, q, r, u in itertools.product(size, repeat=4)]

    def focks(self, h, v, ps):
        n = self.m.kr
        size, out = range(n), []
        for s in SPINS:
            f = [list(row) for row in h[s]]
            for t in SPINS:
                table = v[(s, t) if s <= t else (t, s)]
                chosen = [(q, u, x) for q in size for u, x in enumerate(ps[t][q]) if x]
                for p, r in itertools.product(size, repeat=2):
                    if s <= t:
                        f[p][r] += sum((x * table[((p * n + q) * n + r) * n + u] for q, u, x in chosen), mpf(0))
                    else:
                        f[p][r] += sum((x * table[((q * n + p) * n + u) * n + r] for q, u, x in chosen), mpf(0))
            out.append(f)
        return out

    def energy(self, h, v, follow):
        """E_HF + E(2). follow: the orbitals and the frozen ones follow the operator; otherwise both are kept, and f takes part inside
        the active occupied and the virtual space alone."""
        m, n, turn = self.m, self.m.kr, [reals(unit(self.m.kr))] * 2
        for _ in range(60):
            ps = [times(columns(t, range(x)), flip(columns(t, range(x)))) if x else zeros(n, n) for t, x in zip(turn, m.n)]
            fs = self.focks(h, v, ps)
            inside = [times(flip(t), f, t) for t, f in zip(turn, fs)]
            slopes = [sum((inside[s][a][i] for s, i, a in group), mpf(0)) / (len(group) if m.paired() else 1) for group in self.unknowns]
            if not follow or not slopes or max(abs(x) for x in slopes) < mpf(10) ** (6 - DIFFERENCE_DIGITS):
                break
            kappas = [zeros(n, n) for _ in SPINS]
            steps = [-sum((x * y for x, y in zip(row, slopes)), mpf(0)) for row in self.inverse]
            for group, x in zip(self.unknowns, steps):
                for s, i, a in ([(s, i, a) for s in SPINS for _, i, a in group[:1]] if m.method == "rohf" else group):
                    kappas[s][a][i], kappas[s][i][a] = x, -x
            new = []
            for t, kappa in zip(turn, kappas):
                term = whole = reals(unit(n))
                for j in range(1, 12):
                    term = [[y / j for y in row] for row in times(term, kappa)]
                    whole = combine(whole, term)
                new.append(times(t, whole))
            turn = new
        else:
            raise Fault(f"{m.name}: the determinant does not converge")
        total = sum((ps[s][p][q] * (h[s][p][q] + fs[s][p][q]) for s in SPINS for p in range(n) for q in range(n)), mpf(0)) / 2
        chosen, levels = [], []
        for s in SPINS:
            if follow:
                spaces, own = [list(range(m.n[s])), list(range(m.n[s], n))], turn[s]
            else:
                spaces, own = list(m.active(s)), reals(self.data.u[s])
            parts, values = [], []
            for space in spaces:
                part = columns(own, space)
                e, vectors = eigen(times(flip(part), fs[s], part)) if space else ([], [])
                parts.append(times(part, vectors) if space else [[] for _ in range(n)])
                values.append(e)
            cut = len(m.frozen[s]) if follow else 0  # the lowest ones are frozen
            chosen.append([[row[cut:] for row in parts[0]], parts[1]])
            levels.append([values[0][cut:], values[1]])
        for (s, t), table in v.items():
            total += self.pairs_energy(table, s, t, chosen, levels, 1 if s != t else mpf(1) / 4)
        if m.method == "rohf":
            for s in SPINS:
                f = times(flip(chosen[s][0]), fs[s], chosen[s][1])
                total += sum((x * x / (levels[s][0][i] - levels[s][1][a]) for i, row in enumerate(f) for a, x in enumerate(row)), mpf(0))
        return total

    def pairs_energy(self, table, s, t, chosen, levels, factor):
        shape = [len(levels[s][0]), len(levels[t][0]), len(levels[s][1]), len(levels[t][1])]
        if not all(shape):
            return 0
        turned = turned_tensor(table, [flip(chosen[s][0]), flip(chosen[t][0]), flip(chosen[s][1]), flip(chosen[t][1])])
        total = mpf(0)
        for x, (i, j, a, b) in zip(turned, itertools.product(*map(range, shape))):
            total += x * x / (levels[s][0][i] + levels[t][0][j] - levels[s][1][a] - levels[t][1][b])
        return total * factor

    def slope(self, dh, dv, follow):
        values = {}
        for step in (-2, -1, 1, 2):
            x = real(step * STEP)
            h = [combine(a, b, 1, x) for a, b in zip(self.h, dh)]
            v = {key: [y + x * z for y, z in zip(table, dv[key])] for key, table in self.v.items()}
            values[step] = self.energy(h, v, follow)
        return (8 * (values[1] - values[-1]) - (values[2] - values[-2])) / (12 * real(STEP))


def operator(m, kind):
    """Numbers V or W over the frame of the output. For RHF they do not change when both spins are exchanged."""
    numbers, n = Numbers(f"operator/{m.name}/{kind}"), m.kr
    size, draw = range(n), lambda: mpf(numbers.integer(-8, 8)) / 8
    v = [zeros(n, n) for _ in SPINS]
    w = {key: [mpf(0)] * n**4 for key in BLOCKS.values()}
    at = lambda p, q, r, u: ((p * n + q) * n + r) * n + u
    if kind == OPERATORS[0]:
        for a in v:
            for p in size:
                for q in range(p + 1):
                    a[p][q] = a[q][p] = draw()
        if m.paired():
            v[1] = v[0]
    elif kind == OPERATORS[1]:
        for s in SPINS:
            for p, q, r, u in elements(n, "alpha_alpha"):
                x = draw()
                for (a, b, one), (c, d, two) in itertools.product(((p, q, 1), (q, p, -1)), ((r, u, 1), (u, r, -1))):
                    w[s, s][at(a, b, c, d)] = w[s, s][at(c, d, a, b)] = one * two * x
        for p, q, r, u in elements(n, "alpha_beta"):
            x = draw()
            for a, b, c, d in ((p, q, r, u), (r, u, p, q)):
                w[0, 1][at(a, b, c, d)] = x
        if m.paired():
            w[1, 1], old = w[0, 0], w[0, 1]
            w[0, 1] = [(old[at(p, q, r, u)] + old[at(q, p, u, r)]) / 2 for p, q, r, u in itertools.product(size, repeat=4)]
    else:
        a, b = zeros(n, n), zeros(n, n)
        for table in (a, b):
            for p, q in itertools.combinations(size, 2):
                table[p][q] = draw() or mpf(1)
                table[q][p] = -table[p][q]
        b = a if m.paired() else b
        w[0, 1] = [a[p][r] * b[q][u] for p, q, r, u in itertools.product(size, repeat=4)]
    return v, w


def contracted(m, matrices, v, w):
    """The right side of MPG-EQ-013."""
    n, read = m.kr, Reader(m, matrices)
    total = sum((v[s][p][q] * real(matrices.one[s][p][q]) for s in SPINS for p in range(n) for q in range(n)), mpf(0))
    for (s, t), table in w.items():
        part = sum((x * real(read(s, t, p, q, r, u)) for x, (p, q, r, u) in zip(table, itertools.product(range(n), repeat=4)) if x), mpf(0))
        total += part / (4 if s == t else 1)
    return total


def run_operator(name, file, source, kind):
    """One operator on one model. The unrelaxed pair against orbitals that are kept, for every model; the relaxed one against
    orbitals that follow, for a stationary determinant."""
    precision(WORKING)
    data = Data(name, file, source)
    pairs_of = Determinants(data, amplitudes_of(data)).matrices()
    precision(DIFFERENCE_DIGITS)
    m = data.m
    way = Perturbed(data, data.x.matrix if data.x else [])
    v, w = operator(m, kind)
    targets = [contracted(m, x, v, w) for x in pairs_of]
    if kind == OPERATORS[2] and m.kr > 1:
        # a probe that is zero, or that misses the part it is made for, would show nothing
        n, table = m.kr, w[0, 1]
        at = lambda p, q, r, u: table[((p * n + q) * n + r) * n + u]
        require(any(table) and all(at(*x) == -at(x[2], x[1], x[0], x[3]) == -at(x[0], x[3], x[2], x[1]) for x in itertools.product(range(n), repeat=4)),
                f"{file} {name}, {kind}: the operator is zero or not antisymmetric in (p, r) and in (q, u)")
        for pair, target in zip(pairs_of, targets):
            require((abs(target) > mpf(10) ** -6) == (abs(real(unseen_part(m, pair))) > mpf(10) ** -20), f"{file} {name}, {kind}: no signal")
    errors_of = [abs(way.slope(v, w, False) - targets[0])]
    if data.x and m.stationary:
        errors_of.append(abs(way.slope(v, w, True) - targets[1]))
    energies = [F(source["energies"][x]) for x in ("reference", "singles", "doubles") if x in source["energies"]]
    require(abs(way.energy(way.h, way.v, False) - real(sum(energies))) < mpf(10) ** -50, f"{name}: the energy without an operator")
    limit = mpf(10) ** -26
    text = f"{file} {name}, {kind}: "
    require(max(errors_of) <= limit, text + f"the derivative, {', '.join(f'{float(x):.1e}' for x in errors_of)}")
    away = abs(targets[1] - targets[0])
    multipliers = [real(x[-1]) for x in data.core] + [real(x[0]) for x in data.places]
    if kind != OPERATORS[2] and max(map(abs, multipliers), default=0) > mpf(10) ** -20:
        require(away > 1000 * limit, text + "the unrelaxed pair must miss the derivative of the relaxed one")
    return text + f"value {float(targets[-1]):.6f}, errors {', '.join(f'{float(x):.1e}' for x in errors_of)} hartree; both pairs differ by {float(away):.1e}", \
        max(errors_of), len(errors_of)


def run_axis():
    """The model with a singular response: the derivative along the axis against differences of energies, S, h and the integrals
    moving along the derivative integrals of a nucleus."""
    precision(WORKING)
    m, mol = singular_model(), axis_molecule()
    x = run_singular()
    precision(DIFFERENCE_DIGITS)
    matrix, at = zeros(len(x["response"]["right_hand_side"]), len(x["response"]["right_hand_side"])), iter(x["response"]["matrix"])
    for p in range(len(matrix)):
        for q in range(p + 1):
            matrix[p][q] = matrix[q][p] = F(next(at))
    null, lines = [F(y) for y in x["response"]["null_vector"]], []
    for a in mol.nuclei[:3]:
        change = axis_change(m, mol, a, 2)
        values = {}
        for step in (-2, -1, 1, 2):
            point = moved_model(m, change, step * STEP)
            values[step] = axis_energy(point, m, matrix, null)
        slope = (8 * (values[1] - values[-1]) - (values[2] - values[-2])) / (12 * real(STEP))
        total = real(F(x["solutions"][0]["gradient"]["total"][a][2])) - real(mol.nuclear()[0][a][2])
        require(abs(slope - total) <= mpf(10) ** -26, f"{m.name}: the derivative along the axis, {float(abs(slope - total)):.1e}")
        lines.append(f"{m.name}, nucleus {a}, along the axis: derivative {mpmath.nstr(total, 12)}, error {float(abs(slope - total)):.1e} hartree/bohr")
    return lines


def axis_energy(point, m, matrix, null):
    """The energy at a displaced point: the orbitals of the center made orthonormal symmetrically, then optimized again."""
    shim = Data.__new__(Data)
    shim.m, shim.exact, shim.cast, shim.zero, shim.name = point, False, reals, mpf(0), m.name
    metric = reals(point.overlap)
    frames = []
    for c in m.orbitals:
        c = reals(c)
        values, vectors = eigen(times(flip(c), metric, c))
        root = times([[y / mpmath.sqrt(v) for y, v in zip(row, values)] for row in vectors], flip(vectors))
        frames.append(times(c, root))
    shim.frame, shim.c, shim.u = frames, frames, [reals(unit(m.kr))] * 2
    way = Perturbed(shim, matrix, null)
    return way.energy(way.h, way.v, True)


def differences(jobs, only=None):
    """Every operator of every model of parts A, B and B2 is a task of its own."""
    found = sources()
    chosen = [(file, name) for file, name in every_model(found) if not only or name in only]
    worst, count = mpf(0), 0
    with ProcessPoolExecutor(jobs) as pool:
        axis = pool.submit(run_axis) if not only else None
        tasks = [(name, file, kind, pool.submit(run_operator, name, file, found[file][name], kind)) for file, name in chosen for kind in OPERATORS]
        for name, file, kind, task in tasks:
            text, error, number_of = task.result()
            worst, count = max(worst, error), count + number_of
            print(text, flush=True)
        for line in axis.result() if axis else ():
            print(line, flush=True)
    print(f"mp2-gradient-oracle: {count} derivatives with respect to operators, error at most {float(worst):.1e} hartree")


# ---- all models ---------------------------------------------------------------------------------------------------------------------
LEFT_OUT = {  # checked in every generation and not written, for the size of the file
    "rhf-dropped-other-fock", "uhf-dropped-other-fock",  # the matrices of the model without `-other-fock` in its name
    "scf-uhf", "scf-rhf-indefinite", "scf-uhf-indefinite", "scf-rohf-indefinite"}  # nothing that another model does not show


def written(found):
    return [(file, name) for file, name in every_model(found) if file != "mp2-densities.json" and name not in LEFT_OUT]


# What must be shown, and by which written models if they are few.
SHOWS = {
    "a residual": ["rhf-residual", "uhf-closed-residual", "uhf-residual", "uhf-dropped", "rohf-residual", "rohf-small-residual", "rohf-dropped-residual",
                   "rohf-no-closed-residual", "rohf-no-virtual-residual", "rohf-all-frozen", "rohf-closed-residual"],
    "every electron frozen": ["rhf-all-frozen", "uhf-all-frozen", "rohf-all-frozen"],
    "different numbers of frozen orbitals": ["uhf-unequal-cores", "uhf-beta-frozen", "uhf-all-frozen", "uhf-dropped", "rohf-alpha-core", "rohf-unequal-cores",
                                             "rohf-degenerate", "rohf-small-residual", "rohf-dropped-residual", "rohf-all-frozen"],
    "no beta electron": ["uhf-no-beta", "rohf-no-closed", "rohf-no-closed-residual"],
    "one spin frozen": ["uhf-beta-frozen"],  # with UHF; rohf-3-1-core has a fully frozen beta spin too
    "no virtual orbital of alpha": ["uhf-no-alpha-virtual", "rohf-no-virtual", "rohf-no-virtual-residual"],
    "no virtual orbital": ["uhf-no-virtual", "rohf-closed-no-virtual"],
    "equal levels": ["scf-rhf-degenerate", "scf-uhf-degenerate", "rohf-degenerate", "scf-rohf-degenerate"],
    "two dropped modes": ["scf-uhf-degenerate", "rohf-two-dropped"],
    "a frozen mixture with doubles of both spins": ["rohf-4-2-core", "rohf-unequal-cores", "rohf-dropped", "rohf-residual", "rohf-closed-dropped", "scf-rohf-dropped"],
    "three open orbitals": ["rohf-three-open"],
    "singles alone": ["rohf-singles-only", "rohf-no-virtual-residual"]}
MANY = {"rhf": 7, "uhf": 13, "rohf": 25, "unequal cores": 10, "a dropped mode": 10, "one beta electron, beta_beta not zero": 10, "a core and multipliers": 20,
        "a part of alpha_beta that real integrals do not see": 30, "an occupation above two": 15, "two targets of the energy": 10,
        "frozen orbitals that are not the first columns": 10, "different orbitals of the spins": 10, "a relaxed matrix between the spaces": 40}


def order_of_elements():
    """The order of the elements, which the ways, the scales and the reader of the file take from one list, against the index
    formula of the packed layout for every number of orbitals."""
    for size in range(1, 7):
        count = 0
        for block, spins in BLOCKS.items():
            for places in elements(size, block):
                require(packed_place(size, spins, places[:2], places[2:]) == count, f"the order of the elements, {block}, {size} orbitals")
                count += 1
        pairs_of, both = math.comb(size, 2), size * size
        require(count == pairs_of * (pairs_of + 1) + both * (both + 1) // 2, "the number of the elements")
        # n_p n_q delta_ps delta_qr, n_p delta_ps D_qr and the excitation t_rs^pq, p and q virtual, occur in no stored element
        for (block, (s, t)), n in itertools.product(BLOCKS.items(), itertools.product(range(size + 1), repeat=2)):
            for p, q, r, u in elements(size, block):
                require(not (s == t and p == u) and not (p >= n[s] and q >= n[t] and r < n[s] and u < n[t]), f"a term of {block} that no element should have")


def purposes(shown):
    """shown: written model -> its cases."""
    order_of_elements()
    for case, names in SHOWS.items():
        require([name for name, all_of in shown.items() if case in all_of] == names, f"the models with {case}")
    for case, least in MANY.items():
        require(sum(case in all_of for all_of in shown.values()) >= least, f"the number of models with {case}")


# ---- generation ------------------------------------------------------------------------------------------------------------------------
def generate(jobs, only=None):
    found, kept, shown = sources(), {}, {}
    wanted = written(found)
    chosen = [x for x in wanted if x[1] in only] if only else every_model(found)
    require([name for _, name in wanted] == list(dict.fromkeys(name for _, name in wanted)), "a name of a written model twice")
    with ProcessPoolExecutor(jobs) as pool:
        singular = pool.submit(run_singular) if not only or SINGULAR in only else None
        tasks = [(x, pool.submit(run, x[1], x[0], found[x[0]][x[1]], None if x[0] == "mp2-densities.json" else found[CONTRACTION].get(x[1]),
                                 x in wanted)) for x in reversed(chosen)]
        for (_, name), task in reversed(tasks):
            done, text, shows = task.result()
            print(text, file=sys.stderr, flush=True)
            if done:
                kept[name], shown[name] = done, shows
        singular = singular and singular.result()
    if not only:
        purposes(shown)
    precision(WORKING)
    between(kept)
    descriptions = []
    if PACKED in kept:
        size = found["response.json"][PACKED]["orbital_count"]
        files, descriptions = packed_files(kept[PACKED], size)
        read_back(files, descriptions, kept[PACKED], size)
    return list(kept.values()), singular, descriptions


SAME = (("rhf-2-2", "uhf-closed"), ("rhf-residual", "uhf-closed-residual"), ("rhf-core", "rohf-closed"), ("rhf-dropped", "rohf-closed-dropped"))


def between(kept):
    """One closed shell in two forms: the same numbers over functions, so the same occupations, energies and traces; for UHF, in the
    same orbitals, every element."""
    for one, two in SAME:
        if one in kept and two in kept:
            a, b = kept[one], kept[two]
            for kind in KINDS:
                require(all(a[kind][x] == b[kind][x] for x in ("energy", "whole_trace")), f"{one}, {two}: energy and trace")
                require(a[kind]["occupations"]["spin_summed"] == b[kind]["occupations"]["spin_summed"], f"{one}, {two}: the occupations")
                if b["name"].startswith("uhf"):
                    value = lambda x, j: "0" if j == 0 else ("-" if j < 0 else "") + x["values"][abs(j) - 1]
                    for part in ("order_one", "order_two"):
                        for key, values in a[kind][part].items():
                            require([value(a, j) for j in values] == [value(b, j) for j in b[kind][part][key]], f"{one}, {two}: {part} {key}")


# ---- checking a file ---------------------------------------------------------------------------------------------------------------------
def check_model(name, file, source, known, x):
    """All ways again, and the same text of the whole record. Left out are the amplitudes and D(0) from operators, the repetition
    with more digits, the experiments with few bits and with changed inputs, the distance of the two targets, and the models that
    are not in the file."""
    try:
        precision(WORKING)
        data = Data(name, file, source)
        amplitudes = amplitudes_of(data)
        found = ways(data, amplitudes)
        require(isinstance(x["scales"], dict), f"{name}: the scales")
        scale = check_scales(data, amplitudes, x["scales"])
        done = record(data, amplitudes, found, scale, known)
        require(layout(done) == layout(x), f"{name}: the record")
        zeros_of(data, x)
        second_derivation(data, amplitudes, x["scales"])
        return cases(data, found)
    except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError, AttributeError, StopIteration) as error:
        raise Fault(f"{name}: a malformed model: {error!r}") from error


def check(path, jobs):
    path = Path(path)
    with open(path, encoding="utf-8", newline="") as file:
        text = file.read()
    try:
        content = json.loads(text)
    except ValueError as error:
        raise Fault(f"no JSON document: {error}") from error
    require(isinstance(content, dict) and isinstance(content.get("models"), list), "the members of the file")
    require(text == text_of((content["models"], content.get("singular"), content.get("side_cars"))), "the format or the form of the file")
    found = sources()
    wanted = written(found)
    require([x.get("name") if isinstance(x, dict) else None for x in content["models"]] == [name for _, name in wanted], "the models of the file")
    with ProcessPoolExecutor(jobs) as pool:
        singular = pool.submit(run_singular)
        tasks = {name: pool.submit(check_model, name, file, found[file][name], found[CONTRACTION].get(name), x)
                 for (file, name), x in sorted(zip(wanted, content["models"]), key=lambda task: -found[task[0][0]][task[0][1]]["orbital_count"])}
        shown = {name: tasks[name].result() for _, name in wanted}
        require(layout(singular.result()) == layout(content["singular"]), "the singular model")
    purposes(shown)
    precision(WORKING)
    kept = dict(zip(shown, content["models"]))
    between(kept)
    size = found["response.json"][PACKED]["orbital_count"]
    files, descriptions = packed_files(kept[PACKED], size)
    require(layout(descriptions) == layout(content["side_cars"]), "the descriptions of the packed files")
    read_back(files, descriptions, kept[PACKED], size)
    same_bytes(files, path.parent)
    print(f"mp2-gradient-oracle: {len(shown)} models of the density matrices, one with a singular response and {len(files)} packed files hold")


def packed_of(content):
    """name -> bytes of the packed files that a generated content describes."""
    models, _, descriptions = content
    files, again = packed_files({x["name"]: x for x in models}[PACKED], descriptions[0]["packing"]["orbitals"])
    require(again == descriptions, "the packed files")
    return files


def write_packed(content, folder):
    for name, data in packed_of(content).items():
        with open(Path(folder) / name, "wb") as file:
            file.write(data)


def compare_packed(content, folder):
    same_bytes(packed_of(content), folder)


def same_bytes(files, folder):
    for name, data in files.items():
        with open(Path(folder) / name, "rb") as file:
            require(file.read() == data, f"{name}: the file differs from what is calculated")


def model_names(experiment):
    """The names for --model. The generation prints records and takes the models that have one; the experiment with operators takes all
    models of parts A, B and B2, both if a name stands in two files."""
    found = sources()
    return list(dict.fromkeys(name for _, name in every_model(found))) if experiment else [name for _, name in written(found)] + [SINGULAR]
