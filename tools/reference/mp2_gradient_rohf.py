"""Part B2 of the independent verifier, mp2-gradient-oracle.py: the orbital response of ROHF.

docs/verification/mp2-gradients.md, "Independent verifier, part B2"; quantities of
docs/formulation/gradients/rohf-response.md. Written before the production code of this part. It imports nothing
from MahoQC but the verifiers of parts A and B beside it: numbers, matrices, integrals, the iteration, both ways to
D(0) and Theta, the construction of exact models. For the response there are two ways, classes Varied and Turned:

  Varied    the path of the plan. Core multipliers: J + 2 sum D_mi f_mi has no slope when the semicanonical orbitals
            of one spin turn. y: minus half its slope along a common rotation. A: half of the second derivatives of
            E_HF with fixed operators added, which make the conditions g zero and are found by elimination as the
            smallest ones; from the densities to second order, and in exact models from operators on determinants
            too. X: one change for EVERY coefficient, dropped modes included. z, N_A by elimination, signs from pivots.
  Turned    conditions in orbitals turned at random, the common ones inside their classes and the semicanonical ones
            inside their spaces, where f is not diagonal; everything turned back. X - X^T = 0 for the core; y from
            X - X^T summed over both spins; A from the change of the conditions g along a rotation. z and N_A from
            eigenvectors.

They share the integrals, S, orbitals, D(0) and Theta of a model, the lists of columns and pairs, Fock matrices for F
itself, elimination, and the definitions RSP-EQ-007 of Omega and RSP-EQ-008 of M. Neither contains an equation
RSP-EQ-013 to 017; these, class Formulas, are compared with the results afterwards and carry the scales.

22 exact models over nonorthogonal functions, fractions, one more without unknowns, and 3 numerical ones with 200
digits; two further numerical ones serve the differences of energies alone. Checks of a run, exit status 1 if one fails:
both ways agree to 180 digits in every number but the smallest eigenvalue, which the second way alone gives and counting
confirms; A = A^T, A z = y; the order of the pairs against a sorted list; RSP-EQ-012 to 019 in their own form;
RSP-EQ-118 for every element at z and at another z; RSP-EQ-117; X symmetric in the sum at a stationary determinant; the
antisymmetric part inside the spaces of each spin; M along every dropped mode; closed shells against the RHF way of part
B; the occupied orbitals in reverse order, at the same z; the purpose of each model; the repetition with 240 digits; every
scale as it is written against a second derivation; the formulas with 24 and 53 bits against the budgets.
--differences: A against second differences of the energy, the derivative against differences of energies, the orders of
both energies and of the density of a closed shell. Every experiment and every model is a task of its own.

Format of modules/response_gradient/tests/data/rohf-response.json. As in mp2_gradient_densities.py and
mp2_gradient_response.py: names, numbers as strings, fractions in exact models and in every input, otherwise 200
significant digits, which is the working precision and no number of correct digits, a matrix as a list of COLUMNS, a
TRIANGLE as one list a_00, a_10, a_11, a_20, ... by rows p >= q (p > q if antisymmetric), indices from 0, hartree. PAIRS are the unknowns (r, p), r in the later class, over the common
orbitals: closed-virtual, then open-virtual, then closed-open; p of the lower class outer, r fastest. A file has all
models; the output of --model is for inspection and is refused by --check.

  format, version, digits, repeated_digits, generator
  models[]:
    name ... overlap_modes   as in part A; `reference` is always `rohf`
    partner            the RHF model of response.json with the same determinant, functions and core, or null
    classes            the numbers of closed, open and virtual orbitals
    common_orbitals    columns, C
    spins[]            `alpha`, `beta`:
      occupied, frozen, levels, orbitals     as in part A; the orbitals are C U
      rotation         columns, U; elements between the spaces are 0
      coupling         f_ia: one row for each occupied i, a from the first virtual column
      density, fock    triangles over functions, P and F
      projected        triangle, f^ over the common orbitals, RSP-EQ-015
      correction       triangle, D(0) over the orbitals, the singles included; theta: columns with a row for each function
      core_multipliers [m, i, D_mi], m frozen, i active, m outer
      relaxed          triangle, D of this spin over functions, with its own orbitals: (C U) D (C U)^T
    energies           reference (without nuclear repulsion), singles, doubles, residual_correction 2 sum z g, corrected:
                       E_rc, the sum of the four
    response           over the pairs:
      conditions       g
      right_hand_side, solution      y, z
      matrix           triangle, A
      negative_eigenvalues           of A, a JSON integer
      smallest_eigenvalue            the smallest magnitude of one, a decimal in exact models too; null without unknowns
      inverse_norm                   N_A, the largest row sum of |A^-1|; 0 without unknowns
      vectors, products              two vectors v, u of JSON integers, and A v, A u as strings
      missing_symmetry               v^T A u - u^T A v for A with the physical f in place of f^: RSP-EQ-117
    energy_weighted    triangle, Omega over functions, reference included
    truncation         columns, M over functions, reference included; also without a dropped mode
    scales             below; six digits, what is below 10^-30 is 0

Scales, "Budgets of part B2". In the file is what follows from the numbers of a model and the rounding unit alone. The
test adds what a run gives: sigma = max |y - A z^|, max |z^|, and all sums of two budgets. With x and w from the file
  delta z = N_A (sigma + e max(right_hand_side) + e matrix_norm max |z^|), and the budget e x + w delta z of an element;
  asymmetry and spaces compare two numbers of the same run and have no w: e x, for asymmetry 2 sigma more on the pairs.
Not in the file: scales for other vectors, for molecules, for z^ of a run without success, and for turned common orbitals.
A permutation of the occupied orbitals of a spin leaves the scales over functions and over the common orbitals as they
are; those with an index of these orbitals are permuted.
  binary32, wider      for e = 2^-23, and for e = 2^-52 and every smaller e, in units of e. null without a gap, and in
                       binary32 if a divisor is not usable
    core_multipliers   one list of numbers: alpha, then beta, in each m outer and i inner, as the values
    conditions, right_hand_side    in the order of the values; product: a list for each of the two vectors
    projected          a triangle for each spin
    matrix_norm        |delta A|_inf, from the scales of A v for unit vectors, whose elements 1 round like any number
    residual           largest scale of y - A z for exact data, rounding alone, at the z of the fixture
    asymmetry          triangle p > q over the common orbitals, for the sum over the spins of X - X^T
    spaces             for each spin a triangle p > q over its orbitals, for the antisymmetric part of Theta + 2 f D'
                       inside the occupied and inside the virtual space; 0 between them
    relaxed, energy_weighted, energy_weighted_correlation, truncation, truncation_correlation, residual_correction
                       with z held fixed
  solution             the last six, factors of delta z; null without a gap
  reference            triangle, 64 K sum |P||F||P| in units of e: Omega without a correlation part

Data and their errors are those of part B ("Order of the propagation" there). c is the matrix of the orbitals of a spin,
with the error e |c|; it is not formed from C and U. C is the matrix of the common orbitals and occurs only where a step
names it; C and U have the errors e |C| and e |U|, zeros of U between the spaces none. P is formed for its error alone.
A_D has the products with singles of part A. n selects the occupied columns of the spin. F, f are the physical matrices,
f^ occurs in step 4 alone. The order, every product from left to right:
  1. P = c_occ c_occ^T, F = h + G[P] of each spin; f' = (C^T F) C. g is the sum of the elements r p of f' over the spins
     of the pair. f^: these elements for closed-virtual are half of the difference of both spins, with two signs, for the
     other pairs exact zeros; the element p r is a copy of r p. All other elements are those of f', each triangle with its
     own errors.
  2. f of a spin from levels and f_ia of the file, exact zeros elsewhere. B = c^T Theta;
     D_mi = (B_mi + 2 sum_a f_ma D(0)_ai) / b with b = 2 (e_i - e_m), whose error is that of one level. D' is D(0) with
     these elements.
  3. y_ai = (B_ia - B_ai) / 2 - (f D' - D' f)_ai - g[D']_ai, g[D] = (c^T G[(c D) c^T]) c; only the block a i, all others
     exact zeros; y_rp = the sum over the spins of the pair of ((U y) U^T)_rp.
  4. A v: Z of both spins over the common orbitals; ((f^ Z) - (Z f^))_rp over both spins and ((C^T G[(C Z) C^T]) C)_rp
     over those of the pair.
  5. D: D' with D_ai = D(0)_ai + ((U^T Z) U)_ai, a virtual, and the same number for i a.
  6. From here on as in part B with these D, from (c D) c^T on, one spin after the other:
     X_c = Theta + 2 (F c) D + 2 (G[D] c) n, Omega, M.
  7. asymmetry: X = X_c + 2 (F c) n, ((U (c^T X)) U^T) summed over the spins, minus its transpose.
  8. spaces: T = B + 2 f D', T - T^T.
  9. 2 sum z g with the g and the errors of step 1.
The residual is step 4 at z with C, f^, integrals and z without error. Factors w: steps 5, 6 and 9 with e = 0 and the error
1 of every z of a pair, in both triangles and also where z is 0.
"""

import copy
import itertools
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

import mp2_gradient_response as unrestricted
from mp2_gradient_densities import (
    DIGITS, NAMES, REPEATED, SPINS, Exact, General, Numbers, Results, agree, along_changes, by_column, columns, combine,
    coulomb, density, exchange, finish, flip, focks, frame, full, general, groups, iterate, layout, make, mpf, mpmath, number,
    numerical_models, peak, precision, real, reals, relations, repeated, require, solve, times, triangle, turned_real, unit, zeros)
from mp2_gradient_densities import scales as densities_scales
from mp2_gradient_response import (
    TYPES, Fault, Given, Sizes, Unusable, below, core_pairs, derivative, errors, inertia, low_triangle, moved_model,
    over_functions, rotated, separated, six)

VERSION = 1
FORMAT = "mahoqc-rohf-response-reference"


# ---- models -------------------------------------------------------------------------------------
def open_shell(name, note, seed, n, frozen, levels, planes, kept, dropped=(), residual=0):
    """An exact ROHF determinant. The common orbitals are the functions phi themselves, closed ones first; phi_0
    is the first open one, as `fitted` needs it. planes: the turns U of each spin inside its occupied and its
    virtual space. levels: the diagonal of f over the semicanonical orbitals. Between the spaces f is chosen
    over the common ones: it fulfils RSP-EQ-012, or misses each condition by up to 3 parts of size 1/residual."""
    size, numbers = len(kept), Numbers(f"rohf/{seed}")
    first = n[1]
    order = [*range(1, first + 1), 0, *range(first + 1, size)] if n[0] > n[1] else list(range(size))
    common = [[F(int(p == q)) for q in order] for p in range(size)]
    turns, own, operators, f = [], [], [], []
    for s in SPINS:
        u = rotated(unit(size), *planes[s])
        turns.append([[F(x) for x in row] for row in u])
        inside = lambda p, q, s=s: (p < n[s]) == (q < n[s])
        require(all(turns[s][p][q] == 0 for p in range(size) for q in range(size) if not inside(p, q)), f"{name}: a turn between the spaces")
        diagonal = [[F(levels[s][p]) if p == q else F(0) for q in range(size)] for p in range(size)]
        f.append(times(turns[s], diagonal, flip(turns[s])))
    for r, p in pairs(size, n):
        miss = F((numbers.integer(1, 3)) * (1 if numbers.integer(0, 1) else -1), residual) if residual else F(0)
        spins = moving(n, r, p)
        half = (numbers.part(3, 4) or F(1, 2)) if len(spins) == 2 and n[0] > n[1] else F(0)
        for s in spins:
            f[s][r][p] = f[s][p][r] = miss / len(spins) + (half if s == 0 else -half)
    if n[0] == n[1]:
        require(turns[0] == turns[1], f"{name}: one closed shell")
    for s in SPINS:
        own.append(times(common, turns[s]))
        operators.append(times(common, f[s], flip(common)))
    m = over_functions(name, "rohf", note, seed, numbers, n, frozen, levels, own, operators, kept, dropped, bool(residual))
    m.common = times(m.orbitals[0], flip(turns[0]))
    return m


def closed_shell(name, note, partner):
    """The determinant of an RHF model of response.json as ROHF. The common orbitals are turned inside both classes."""
    old = make(unrestricted.exact_models()[partner])
    m = copy.copy(old)
    m.name, m.note, m.method, m.partner = name, note, "rohf", partner
    n = m.n[0]
    m.common = rotated(m.orbitals[0], *((p, q, 3) for p, q in ((0, n - 1), (n, m.kr - 1)) if p < q))
    return m


def exact_models():
    """name -> maker. The frozen orbitals have the lowest levels, but are not always the first columns."""
    well, drop = (1, F(9, 4), F(1, 4), 4, F(9, 16), F(25, 16)), (F(1, 10000), F(1, 250000))
    two = ([-6, -9, -3, 2, 4], [-5, 1, 2, 3, 5])  # (3,1): closed, two open, two virtual
    turn = [(0, 1, 3), (1, 2, 4), (3, 4, 24)], [(1, 3, 3), (2, 4, 24)]
    one = ([-5, -10, -3, 2, 4], [-7, -4, 1, 3, 5])  # (3,2): two closed, one open, two virtual
    lone = [(0, 2, 3), (1, 2, 24), (3, 4, 4)], [(0, 1, 4), (2, 3, 3), (3, 4, 24)]
    six = ([-5, -11, -7, -3, 2, 4], [-8, -4, 1, 2, 3, 6])  # (4,2): two closed, two open, two virtual
    wide = [(0, 2, 3), (1, 3, 4), (4, 5, 24)], [(0, 1, 4), (2, 4, 3), (3, 5, 24)]
    small = ([-8, -3, 2, 4], [-5, 1, 2, 5]), ([(0, 1, 3), (2, 3, 4)], [(1, 2, 4), (2, 3, 24)])  # (2,1)
    bare = ([-6, -3, 1, 3], [1, 2, 3, 5]), ([(0, 1, 3), (2, 3, 4)], [(0, 2, 3), (1, 3, 24)])  # (2,0)
    whole = ([-9, -6, -4, -3], [-7, -4, 1, 3]), ([(0, 2, 3), (1, 3, 4)], [(0, 1, 3), (2, 3, 4)])  # (4,2) in four
    makers = [
        ("rohf-3-1", "(3,1), two open orbitals, nothing frozen", 30, (3, 1), ((), ()), two, turn, well[:5]),
        ("rohf-3-1-core", "(3,1), one frozen orbital of each spin, different columns", 5, (3, 1), ((1,), (0,)), two, turn, well[:5]),
        ("rohf-alpha-core", "(3,1), one alpha orbital frozen, no beta orbital", 51, (3, 1), ((1,), ()), two, turn, well[:5]),
        ("rohf-4-2-core", "(4,2), one frozen orbital of each spin; for the orders of the energies", 193, (4, 2), ((1,), (0,)), six, wide, well),
        ("rohf-unequal-cores", "(4,2), the two lowest alpha orbitals and the lowest beta orbital frozen", 217, (4, 2), ((1, 2), (0,)), six,
         wide, well),
        ("rohf-degenerate", "(3,1), one alpha orbital frozen, equal active levels, occupied and virtual", 19, (3, 1), ((1,), ()),
         ([-4, -9, -4, 2, 2], [-5, 1, 1, 3, 3]), turn, well[:5]),
        ("rohf-three-open", "(4,1), three open orbitals", 39, (4, 1), ((), ()), ([-8, -5, -4, -3, 2, 4], [-6, 1, 2, 3, 4, 6]),
         ([(0, 1, 3), (1, 2, 4), (2, 3, 24), (4, 5, 3)], [(1, 4, 3), (2, 5, 4), (3, 4, 24)]), well),
        ("rohf-no-closed", "(2,0), no closed orbital, no beta electron", 27, (2, 0), ((), ()), *bare, well[:4]),
        ("rohf-no-virtual", "(4,2) in four orbitals, no virtual orbital of alpha", 28, (4, 2), ((), ()), *whole, well[:4]),
        ("rohf-singles-only", "(2,1), one frozen orbital of each spin: alpha singles only", 5, (2, 1), ((0,), (0,)), *small, well[:4]),
        ("rohf-indefinite", "(2,1), stationary, no minimum", 206, (2, 1), ((), ()), ([-4, -1, 1, 3], [-2, 0, 1, 4]), small[1], well[:4]),
        ("rohf-dropped", "(3,2), one frozen orbital of each spin, one dropped mode", 59, (3, 2), ((1,), (0,)), one, lone, well[:5], drop[:1]),
        ("rohf-two-dropped", "(4,2), one virtual orbital, two dropped modes", 20, (4, 2), ((), ()), ([-8, -6, -4, -3, 2], [-7, -4, 1, 2, 4]),
         ([(0, 2, 3), (1, 3, 4)], [(0, 1, 3), (2, 4, 4)]), well[:5], drop),
        ("rohf-residual", "(3,2), every condition missed by 1/4 to 3/4, one frozen orbital of each spin", 46, (3, 2), ((1,), (0,)), one, lone,
         well[:5], (), 4),
        ("rohf-small-residual", "(3,1), every condition missed by about 0.01 to 0.03, one alpha orbital frozen", 26, (3, 1), ((1,), ()), two, turn,
         well[:5], (), 100),
        ("rohf-dropped-residual", "(2,1), every condition missed, one alpha orbital frozen, one dropped mode", 40, (2, 1), ((0,), ()), *small,
         well[:4], drop[:1], 4),
        ("rohf-no-closed-residual", "(2,0), no closed orbital, the only condition missed", 7, (2, 0), ((), ()), *bare, well[:4], (), 4),
        ("rohf-no-virtual-residual", "(4,2) in four orbitals, the only condition missed, one frozen orbital of each spin", 3, (4, 2), ((0,), (0,)),
         *whole, well[:4], (), 4),
        ("rohf-all-frozen", "(2,1), every electron frozen, every condition missed", 1, (2, 1), ((0, 1), (0,)),
         ([-8, -3, 2], [-5, 1, 2]), ([(0, 1, 3)], [(1, 2, 4)]), well[:3], (), 4),
    ]
    out = {maker[0]: (open_shell, *maker) for maker in makers}
    out["rohf-closed-no-virtual"] = (open_shell, "rohf-closed-no-virtual", "(2,2) in two orbitals, no unknowns", 1, (2, 2), ((), ()), [[-3, -2]] * 2,
                                     [[(0, 1, 3)]] * 2, well[:2])
    for name, note, partner in (("rohf-closed", "the determinant of rhf-core of response.json as ROHF", "rhf-core"),
                                ("rohf-closed-dropped", "the determinant of rhf-dropped of response.json as ROHF", "rhf-dropped"),
                                ("rohf-closed-residual", "the determinant of rhf-residual of response.json as ROHF", "rhf-residual")):
        out[name] = closed_shell, name, note, partner
    return out


def scf_models():
    """The ROHF models of part A, unchanged, one with two open orbitals and unequal cores, and a saddle point.
    All serve the differences of energies; those of FIXTURE are written too."""
    out = {name: maker for name, maker in numerical_models().items() if maker[2] == "rohf"}
    for maker in ((general, "scf-rohf-two-open", "rohf", "(4,2), two open orbitals, two alpha and one beta orbital frozen", 41, (4, 2),
                   ((0, 1), (0,)), (-12, -7, -3, -2, 3, 5), ("7/10", "4/5", "1", "6/5", "8/5", "2")),
                  (general, "scf-rohf-indefinite", "rohf", "(2,1), a solution that is no minimum", 158, (2, 1), ((), ()), (-3, -1, 0, 2),
                   ("7/10", "4/5", "1", "6/5"))):
        out[maker[1]] = maker
    return out


FIXTURE = ("scf-rohf-dropped", "scf-rohf-degenerate", "scf-rohf-indefinite")
CLOSED = ("rohf-closed", "rohf-closed-dropped")  # stationary, with a partner in part B


def all_models():
    return exact_models() | {name: maker for name, maker in scf_models().items() if name in FIXTURE}


# ---- pairs and results --------------------------------------------------------------------------
def classes(size, n):
    """Columns of the common orbitals: closed, open, virtual."""
    return range(n[1]), range(n[1], n[0]), range(n[0], size)


def pairs(size, n):
    """The unknowns (r, p), r in the later class: vc, vo, oc; p outer, r fastest."""
    c, o, v = classes(size, n)
    return [(r, p) for lower, upper in ((c, v), (o, v), (c, o)) for p in lower for r in upper]


def moving(n, r, p):
    """The spins for which p is occupied and r virtual."""
    return [s for s in SPINS if p < n[s] <= r]


def spread(m, z):
    """The matrices Z of both spins over the common orbitals."""
    out = [zeros(m.kr, m.kr) for _ in SPINS]
    for (r, p), x in zip(pairs(m.kr, m.n), z):
        for s in moving(m.n, r, p):
            out[s][r][p] = out[s][p][r] = x
    return out


def structural(m, projected):
    """The elements of the projected f that a condition of one spin alone makes zero are exact zeros."""
    for r, p in pairs(m.kr, m.n):
        spins = moving(m.n, r, p)
        if len(spins) == 1:
            a = projected[spins[0]]
            require(real(abs(a[r][p]) + abs(a[p][r])) < mpf(2) ** (60 - mpmath.mp.prec), f"{m.name}: a zero of the projected f")
            a[r][p] = a[p][r] = 0 * a[r][p]
    return projected


def commutator(a, b):
    return combine(times(a, b), times(b, a), 1, -1)


class Response:
    """The results of a way for a model: one entry for each spin, or sums over the spins. `projected` and
    `asymmetry`, X - X^T of the sum, are over the common orbitals; density, fock, relaxed, omega and
    truncation over functions."""

    def __init__(self):
        self.core, self.y, self.matrix, self.z, self.conditions = [], [], [], [], []
        self.density, self.fock, self.coupling, self.projected, self.relaxed = [], [], [], [], []
        self.asymmetry = self.omega = self.truncation = self.shift = None
        self.negative = self.inverse_norm = self.smallest = None

    def values(self):
        """Every number with a label."""
        yield "the energy correction", self.shift
        yield "the largest row sum of the inverse", self.inverse_norm
        for name in ("y", "z", "conditions"):
            for j, x in enumerate(getattr(self, name)):
                yield f"{name} {j}", x
        for s, core in enumerate(self.core):
            for pair, x in core.items():
                yield f"core multiplier {s} {pair}", x
        tables = {"A": [self.matrix], "Omega": [self.omega], "M": [self.truncation], "P": self.density, "F": self.fock,
                  "f_ia": self.coupling, "the projected f": self.projected, "D over functions": self.relaxed, "X - X^T": [self.asymmetry]}
        for name, blocks in tables.items():
            for s, block in enumerate(blocks):
                for p, row in enumerate(block):
                    for q, x in enumerate(row):
                        yield f"{name} {s} {p} {q}", x


# ---- first way: changes of functionals ------------------------------------------------------------
class Common(Exact):
    """Operators on determinants over the common orbitals, with fixed one-electron operators `extra` added."""

    def __init__(self, m, extra):
        self.extra = extra
        model = copy.copy(m)
        model.orbitals = [m.common] * 2
        super().__init__(model)

    def first_order(self):
        self.h = [combine(h, x) for h, x in zip(self.h, self.extra)]
        self.source = self.hamiltonian(self.reference)


class Varied:
    """The verifier of the plan. J holds Theta and f with D(0); amplitudes, Theta and D stay as they are while the
    orbitals change. The determinant follows the common orbitals C alone, the correlation part C U.

      core    J + 2 sum D_mi f_mi has no slope along a rotation of the semicanonical orbitals of ONE spin, at a
              fixed determinant; linear equations with unit perturbations
      y       minus half its slope along the common rotation of r and p
      A       half of the second derivatives of E_HF with the operators f^ - f added, for C exp(kappa); f^ is
              found by elimination as the closest pair of symmetric matrices with g = 0
      X       slopes along every single coefficient of each spin, the determinant following

    Values along C + s Delta are polynomials of degree four, or two at a fixed determinant, so that the slopes
    are exact. No equation RSP-EQ-013 to 017."""

    def __init__(self, m, r, determinants=False):
        self.m, self.r, k, size = m, r, m.k, m.kr
        cast = (lambda a: a) if m.digits is None else reals
        self.one = F(1) if m.digits is None else mpf(1)
        self.h, metric, self.common = cast(m.h), cast(m.overlap), cast(m.common)
        self.g = full(m.unique, k, (lambda x: x) if m.digits is None else real)
        self.c = [cast(c) for c in m.orbitals]
        self.u = [times(flip(self.common), metric, c) for c in self.c]
        out = self.out = Response()
        out.density = [density(c, n) for c, n in zip(self.c, m.n)]
        out.fock = focks(self.h, self.g, out.density)
        own = [times(flip(c), f, c) for c, f in zip(self.c, out.fock)]
        out.coupling = [[row[n:] for row in f[:n]] for f, n in zip(own, m.n)]
        check = [times(flip(self.common), f, self.common) for f in out.fock]
        d = [[list(row) for row in x] for x in r.correction]
        for s in SPINS:
            found = self.core(s, d[s])
            for (p, i), x in found.items():
                d[s][p][i] = d[s][i][p] = x
            out.core.append(found)
        places = pairs(size, m.n)
        out.conditions = [sum(check[s][r][p] for s in moving(m.n, r, p)) for r, p in places]
        for r, p in places:
            change = zeros(k, size)
            for new, old in zip(change, self.common):
                new[p], new[r] = old[r], -old[p]
            own = [times(change, u) for u in self.u]
            jump = sum(self.along(self.r.theta[s], own[s]) for s in SPINS)
            slope = self.slope(lambda x, change=change, own=own: self.functional(
                [density(combine(self.common, change, 1, x), n) for n in m.n], [combine(c, y, 1, x) for c, y in zip(self.c, own)], d)[1])
            out.y.append(-(jump + slope) / 2)
        out.projected = self.closest(check, places)
        extra = [combine(a, b, 1, -1) for a, b in zip(out.projected, check)]
        # the second order of the densities along pairs of rotations, as in part B, with every orbital set the common one
        turns = [[(s, p, r) for s in SPINS] for r, p in places]
        view = copy.copy(self)
        view.c = [self.common] * 2
        second = unrestricted.Varied.expansion(view, out.projected, turns)
        if determinants:
            other = unrestricted.Varied.determinants(view, Common(m, extra), turns)
            require(second == other, f"{m.name}: the second derivatives from operators on determinants")
        out.matrix = [[x / 2 for x in row] for row in second]
        out.z = solve(out.matrix, out.y) if places else []
        over = spread(m, out.z)
        full_d = [combine(x, times(flip(u), y, u)) for x, y, u in zip(d, over, self.u)]
        out.shift = (self.functional(out.density, self.c, full_d)[1] - self.functional(out.density, self.c, d)[1]) * self.one
        self.weights(full_d)
        a = out.matrix
        inverse = flip([solve(a, column) for column in unit(len(a))]) if a else []
        out.inverse_norm = max((sum(abs(x) for x in row) for row in inverse), default=self.one * 0)
        out.negative = inertia(a)

    @staticmethod
    def along(a, b):
        return sum(x * y for p, q in zip(a, b) for x, y in zip(p, q))

    def slope(self, value):
        at = {x: value(x) for x in (-2, -1, 1, 2)}
        return self.one * (8 * (at[1] - at[-1]) - (at[2] - at[-2])) / 12

    def functional(self, ds, cs, d):
        """E_HF of the densities, and sum D_PQ f_PQ over the orbitals cs."""
        fs, first, second = focks(self.h, self.g, ds), 0, 0
        for s in SPINS:
            first += self.along(ds[s], combine(self.h, fs[s]))
            second += self.along(times(cs[s], d[s], flip(cs[s])), fs[s])
        return self.one * first / 2, second

    def core(self, s, start):
        m, places, f, c = self.m, core_pairs(self.m, s), self.out.fock[s], self.c[s]

        def slopes(d, theta):
            out = []
            for p, i in places:
                change = zeros(m.k, m.kr)
                for new, old in zip(change, c):
                    new[i], new[p] = old[p], -old[i]
                value = lambda x, change=change: self.along((lambda y: times(y, d, flip(y)))(combine(c, change, 1, x)), f)
                out.append((value(1) - value(-1)) / 2 + (self.along(self.r.theta[s], change) if theta else 0))
            return out

        rows = []
        for p, i in places:
            one = zeros(m.kr, m.kr)
            one[p][i] = one[i][p] = self.one
            rows.append(slopes(one, False))
        return dict(zip(places, solve(flip(rows), [-x for x in slopes(start, True)]))) if places else {}

    def closest(self, check, places):
        """The symmetric matrices of both spins with g = 0 whose squared distance from f, over all elements, is least:
        gradient and constraints as one linear system."""
        size, n = self.m.kr, self.m.n
        names = [(s, p, q) for s in SPINS for p in range(size) for q in range(p + 1)]
        at, total = {name: j for j, name in enumerate(names)}, len(names) + len(places)
        rows, right = [[self.one * 0] * total for _ in range(total)], [self.one * 0] * total
        for j, (s, p, q) in enumerate(names):
            rows[j][j] = self.one * (2 if p == q else 4)
            right[j] = rows[j][j] * check[s][p][q]
        for j, (r, p) in enumerate(places, len(names)):
            for s in moving(n, r, p):
                rows[j][at[s, r, p]] = rows[at[s, r, p]][j] = self.one
        found, out = solve(rows, right), [zeros(size, size) for _ in SPINS]
        for (s, p, q), x in zip(names, found):
            out[s][p][q] = out[s][q][p] = x
        return structural(self.m, out)

    def weights(self, d):
        """X of each spin with a row for each function; Omega by RSP-EQ-007 and M of RSP-EQ-008 from it."""
        m, out, quarter = self.m, self.out, self.one / 4
        omega = truncation = zeros(m.k, m.k)
        whole_sum = zeros(m.kr, m.kr)
        for s in SPINS:
            hf, corr = zeros(m.k, m.kr), [list(row) for row in self.r.theta[s]]
            for mu, p in itertools.product(range(m.k), range(m.kr)):
                at = {}
                for x in (-2, -1, 1, 2):
                    cs = [[list(row) for row in c] for c in self.c]
                    cs[s][mu][p] += x
                    at[x] = self.functional([density(c, n) for c, n in zip(cs, m.n)], cs, d)
                hf[mu][p], extra = (self.slope(lambda x, j=j: at[x][j]) for j in (0, 1))
                corr[mu][p] += extra
            c, whole = self.c[s], combine(hf, corr)
            inside = times(flip(c), corr)
            omega = combine(omega, combine(times(out.density[s], out.fock[s], out.density[s]),
                                           times(c, combine(inside, flip(inside), quarter, quarter), flip(c))))
            truncation = combine(truncation, times(whole, flip(c)))
            whole_sum = combine(whole_sum, times(self.u[s], flip(c), whole, flip(self.u[s])))
            out.relaxed.append(times(c, d[s], flip(c)))
        out.omega, out.truncation = omega, truncation
        out.asymmetry = combine(whole_sum, flip(whole_sum), 1, -1)


# ---- second way: conditions in turned orbitals ----------------------------------------------------
class Field:
    """F of both spins for many pairs of symmetric densities: integers with 64 bits more than the working precision."""

    def __init__(self, h, g):
        self.h, self.k, self.bits = h, range(len(h)), mpmath.mp.prec + 64
        require(self.bits >= mpmath.mp.prec, "the fixed point has fewer bits than the working precision")
        whole = [[[[self.fixed(x) for x in z] for z in y] for y in w] for w in g]
        flat = lambda a: [x for row in a for x in row]
        self.rows = [(p, q, flat(whole[p][q]), flat([whole[p][r][q] for r in self.k])) for p in self.k for q in range(p + 1)]

    def fixed(self, x):
        return int(mpmath.ldexp(x, self.bits))

    def __call__(self, ds):
        ds = [[self.fixed(x) for row in d for x in row] for d in ds]
        total, out = [x + y for x, y in zip(*ds)], [zeros(len(self.k), len(self.k)) for _ in ds]
        for p, q, direct_row, exchange_row in self.rows:
            whole = sum(x * y for x, y in zip(direct_row, total))
            for a, d in zip(out, ds):
                x = whole - sum(x * y for x, y in zip(exchange_row, d))
                a[p][q] = a[q][p] = self.h[p][q] + mpmath.ldexp(mpf(x), -2 * self.bits)
        return out


class Turned(unrestricted.Rotated):
    """The conditions of the derivation in orbitals turned at random: the semicanonical ones inside the frozen,
    the active and the virtual space of each spin, where f is not diagonal, and the common ones inside their
    classes. Two-electron parts from antisymmetric integrals over spin orbitals.

      core    X - X^T = 0 of one spin for each pair of a frozen and an active orbital, as linear equations
      y       -1/2 of the antisymmetric part of X, made with D' and without E_HF, summed over BOTH spins for every
              pair, which contains rotations inside the occupied or inside the virtual space of a spin
      A       the change of the conditions g along a rotation; the operators that make g zero are the missed
              conditions, shared by the spins of a pair
      z, N_A  from eigenvectors

    Everything is turned back. Always 200 digits or more."""

    def __init__(self, m, r):
        self.m, size, k = m, m.kr, m.k
        numbers = Numbers(f"rotate/{m.name}")

        def turn(spaces):
            t = reals(unit(size))
            for space in spaces:
                for p, row in zip(space, turned_real(len(space), numbers)):
                    for q, x in zip(space, row):
                        t[p][q] = x
            return t

        self.turn = [turn((m.frozen[s], *m.active(s))) for s in SPINS]
        shared = turn(classes(size, m.n))
        metric, h, g = reals(m.overlap), reals(m.h), full(m.unique, k, real)
        c = self.c = [times(reals(x), t) for x, t in zip(m.orbitals, self.turn)]
        common = times(reals(m.common), shared)
        link = [times(flip(common), metric, x) for x in c]
        ds = [density(x, n) for x, n in zip(c, m.n)]
        fs = focks(h, g, ds)
        f = [times(flip(x), y, x) for x, y in zip(c, fs)]
        theta = [times(reals(x), t) for t, x in zip(self.turn, r.theta)]
        inside = [times(flip(x), y) for x, y in zip(c, theta)]
        self.tables(g)
        out = self.out = Response()
        out.density, out.fock = ds, fs
        out.coupling = [[row[n:] for row in times(t, x, flip(t))[:n]] for t, x, n in zip(self.turn, f, m.n)]
        d = [times(flip(t), reals(x), t) for t, x in zip(self.turn, r.correction)]
        for s in SPINS:
            places = core_pairs(m, s)
            jump = combine(combine(inside[s], flip(inside[s]), 1, -1), commutator(f[s], d[s]), 1, 2)
            parts = []
            for q, j in places:
                one = zeros(size, size)
                one[q][j] = one[j][q] = 1
                parts.append(commutator(f[s], one))
            rows = [[2 * part[p][i] for part in parts] for p, i in places]
            for (p, i), x in zip(places, solve(rows, [-jump[p][i] for p, i in places]) if places else ()):
                d[s][p][i] = d[s][i][p] = x
            back = times(self.turn[s], d[s], flip(self.turn[s]))
            out.core.append({(p, i): back[p][i] for p, i in places})
        occupied = [[[int(p == q < n) for q in range(size)] for p in range(size)] for n in m.n]
        # y in the turned common orbitals
        jump, field = zeros(size, size), self.field(d, True)
        for s in SPINS:
            x = combine(combine(inside[s], times(f[s], d[s]), 1, 2), times(field[s], occupied[s]), 1, 2)
            jump = combine(jump, times(link[s], combine(x, flip(x), 1, -1), flip(link[s])))
        places = pairs(size, m.n)
        y = [-jump[p][q] / 2 for p, q in places]
        check = [times(flip(common), x, common) for x in fs]
        missed = [sum(check[s][p][q] for s in moving(m.n, p, q)) for p, q in places]
        take = spread(m, [x / len(moving(m.n, *pair)) for x, pair in zip(missed, places)])
        side = times(metric, common)
        fixed = [times(side, [[-x for x in row] for row in a], flip(side)) for a in take]

        many = Field(h, g)

        def conditions(at):
            fs = many([density(at, n) for n in m.n])
            over = [times(flip(at), combine(x, v), at) for x, v in zip(fs, fixed)]
            return [sum(over[s][p][q] for s in moving(m.n, p, q)) for p, q in places]

        lines = []
        for p, q in places:
            change = zeros(k, size)
            for new, old in zip(change, common):
                new[q], new[p] = old[p], -old[q]
            at = {x: conditions(combine(common, change, 1, x)) for x in (-2, -1, 1, 2)}
            lines.append([(8 * (at[1][j] - at[-1][j]) - (at[2][j] - at[-2][j])) / 12 for j in range(len(places))])
        # back to the common orbitals of the model
        turn = [[shared[r1][r2] * shared[p1][p2] for r2, p2 in places] for r1, p1 in places]
        apply = lambda x: [sum(a * b for a, b in zip(row, x)) for row in turn]
        out.y, out.conditions = apply(y), apply(missed)
        out.matrix = times(turn, flip(lines), flip(turn)) if places else []
        out.projected = structural(m, [times(shared, combine(a, b, 1, -1), flip(shared)) for a, b in zip(check, take)])
        out.z = []
        if places:
            values, vectors = unrestricted.eigen(combine(out.matrix, flip(out.matrix), mpf(1) / 2, mpf(1) / 2))
            weights = [sum(a * b for a, b in zip(v, out.y)) / x for v, x in zip(flip(vectors), values)]
            out.z = [sum(a * b for a, b in zip(row, weights)) for row in vectors]
        over = [times(flip(shared), x, shared) for x in spread(m, out.z)]
        out.shift = sum((a * b for x, y in zip(over, check) for p, q in zip(x, y) for a, b in zip(p, q)), mpf(0))
        d = [combine(x, times(flip(t), y, t)) for x, y, t in zip(d, over, link)]
        field = self.field(d, False)
        out.omega, out.truncation, total = zeros(k, k), zeros(k, k), zeros(size, size)
        for s in SPINS:
            carried = times(fs[s], c[s])
            corr = combine(combine(theta[s], times(carried, d[s]), 1, 2), times(field[s], occupied[s]), 1, 2)
            whole = combine(corr, times(carried, occupied[s]), 1, 2)
            half = times(c[s], flip(c[s]), corr, flip(c[s]))
            out.omega = combine(out.omega, combine(half, flip(half), mpf(1) / 4, mpf(1) / 4))
            out.omega = combine(out.omega, self.occupied(c[s], f[s], m.n[s]))
            out.truncation = combine(out.truncation, times(whole, flip(c[s])))
            x = times(link[s], flip(c[s]), whole, flip(link[s]))
            total = combine(total, combine(x, flip(x), 1, -1))
            out.relaxed.append(times(c[s], d[s], flip(c[s])))
        out.asymmetry = times(shared, total, flip(shared))
        self.solution()


def same(m, one, two, digits):
    """Both ways, every number. Only Turned finds the smallest eigenvalue; Varied has none, a file has one."""
    limit = mpf(10) ** -digits
    for (what, x), (label, y) in zip(one.values(), two.values(), strict=True):
        require(what == label and abs(real(x) - y) <= limit * (1 + abs(real(x))), f"{m.name}: the ways differ in {what}")
    require(one.negative == two.negative, f"{m.name}: the ways differ in the number of negative eigenvalues")
    require(one.smallest is None or two.smallest is not None and abs(one.smallest - two.smallest) <= limit * (1 + two.smallest),
            f"{m.name}: the smallest eigenvalue")


# ---- the canonical equations, for the scales of the budgets ----------------------------------------
class Formulas:
    """RSP-EQ-012 to 019 with RSP-EQ-001, 002, 007, 008 in the order of the steps of the header, for numbers of any
    kind: with `Given` they carry the errors, with few bits they stand for a program, with 200 digits they are a
    third calculation of the results. Nothing of the two ways uses them."""

    def __init__(self, m, common, u, c, h, g, levels, coupling, correction, theta):
        self.m, self.common, self.u, self.c, self.g, self.levels = m, common, u, c, g, levels
        self.correction, self.theta, self.places = correction, theta, pairs(m.kr, m.n)
        size = range(m.kr)
        self.density = [times(columns(x, range(n)), flip(columns(x, range(n)))) if n else zeros(m.k, m.k) for x, n in zip(c, m.n)]
        self.fock = [combine(h, x) for x in self.two_electron(self.density)]
        self.f = [[[levels[s][p] if p == q else coupling[s][min(p, q)][max(p, q) - n] if min(p, q) < n <= max(p, q) else 0
                    for q in size] for p in size] for s, n in enumerate(m.n)]
        self.check = [times(flip(common), x, common) for x in self.fock]
        self.conditions, self.projected = [], [[list(row) for row in a] for a in self.check]
        for r, p in self.places:
            spins = moving(m.n, r, p)
            self.conditions.append(sum(self.check[s][r][p] for s in spins))
            half = (self.check[0][r][p] - self.check[1][r][p]) / 2
            for s in spins:
                x = 0 if len(spins) == 1 else half if s == 0 else -half
                self.projected[s][r][p] = self.projected[s][p][r] = x

    def two_electron(self, d):
        whole = coulomb(self.g, combine(*d))
        return [combine(whole, exchange(self.g, x), 1, -1) for x in d]

    def inside(self, d, c):
        """G[D] over the orbitals c of each spin for D over the same."""
        fields = self.two_electron([times(x, y, flip(x)) for x, y in zip(c, d)])
        return [times(flip(x), y, x) for x, y in zip(c, fields)]

    def multipliers(self, divisor):
        """RSP-EQ-013 and RSP-EQ-014."""
        m, size = self.m, range(self.m.kr)
        self.core, self.before = [], []
        self.orbital = [times(flip(c), t) for c, t in zip(self.c, self.theta)]
        for s in SPINS:
            d = [list(row) for row in self.correction[s]]
            virtual = range(m.n[s], m.kr)
            self.core.append({})
            for p, i in core_pairs(m, s):
                over = self.orbital[s][p][i] + 2 * sum(self.f[s][p][a] * self.correction[s][a][i] for a in virtual)
                self.core[s][p, i] = d[p][i] = d[i][p] = over / divisor(s, p, i)
            self.before.append(d)
        field, own = self.inside(self.before, self.c), []
        for s, n in enumerate(m.n):
            t, turn = self.orbital[s], commutator(self.f[s], self.before[s])
            block = [[(t[i][a] - t[a][i]) / 2 - turn[a][i] - field[s][a][i] if i < n <= a else 0 for i in size] for a in size]
            own.append(times(self.u[s], block, flip(self.u[s])))
        self.y = [sum(own[s][r][p] for s in moving(m.n, r, p)) for r, p in self.places]

    def product(self, v, physical=False):
        """RSP-EQ-016; physical: with f in place of the projected matrices."""
        over = spread(self.m, v)
        field = self.inside(over, [self.common] * 2)
        turn = combine(*(commutator(f, z) for f, z in zip(self.check if physical else self.projected, over)))
        return [turn[r][p] + sum(field[s][r][p] for s in moving(self.m.n, r, p)) for r, p in self.places]

    def rows(self, one=1):
        """A from the product for unit vectors; for the scales `one` is a number like any element of a vector."""
        size = len(self.places)
        return flip([self.product([one if p == q else 0 for q in range(size)]) for p in range(size)])

    def weights(self, z):
        """RSP-EQ-018, 002, 007, 019 and the matrix of RSP-EQ-008, the correlation parts apart."""
        m, k, size = self.m, self.m.k, range(self.m.kr)
        self.shift = sum((2 * (x * g) for x, g in zip(z, self.conditions)), 0)
        d = [[list(row) for row in x] for x in self.before]
        for s, a in enumerate(spread(m, z)):
            back = times(flip(self.u[s]), a, self.u[s])
            for i, a in itertools.product(range(m.n[s]), range(m.n[s], m.kr)):
                d[s][a][i] = d[s][i][a] = self.correction[s][a][i] + back[a][i]
        self.relaxed = [times(c, x, flip(c)) for c, x in zip(self.c, d)]
        field = self.two_electron(self.relaxed)
        self.omega_c = self.reference = self.truncation_c = self.truncation = zeros(k, k)
        total, self.spaces = zeros(m.kr, m.kr), []
        occupied = lambda a, n: [[2 * x if q < n else 0 for q, x in enumerate(row)] for row in a]
        for s, n in enumerate(m.n):
            c, fc = self.c[s], times(self.fock[s], self.c[s])
            corr = combine(combine(self.theta[s], times(fc, d[s]), 1, 2), occupied(times(field[s], c), n))
            x = times(flip(c), corr)
            middle = [[y / 4 for y in row] for row in combine(x, flip(x))]
            self.omega_c = combine(self.omega_c, times(c, middle, flip(c)))
            self.reference = combine(self.reference, times(self.density[s], self.fock[s], self.density[s]))
            self.truncation_c = combine(self.truncation_c, times(corr, flip(c)))
            self.truncation = combine(self.truncation, times(self.fock[s], self.density[s]), 1, 2)
            total = combine(total, times(self.u[s], times(flip(c), combine(corr, occupied(fc, n))), flip(self.u[s])))
            x = combine(self.orbital[s], times(self.f[s], self.before[s]), 1, 2)
            x = combine(x, flip(x), 1, -1)
            self.spaces.append([[x[p][q] if (p < n) == (q < n) else 0 for q in size] for p in size])
        self.asymmetry = combine(total, flip(total), 1, -1)
        self.omega = combine(self.omega_c, self.reference)
        self.truncation = combine(self.truncation, self.truncation_c)

    def results(self):
        """name -> list of numbers."""
        flat = lambda a: [x for row in a for x in row]
        return {"relaxed": [x for a in self.relaxed for x in flat(a)], "omega": flat(self.omega), "omega_c": flat(self.omega_c),
                "truncation": flat(self.truncation), "truncation_c": flat(self.truncation_c), "shift": [self.shift],
                "asymmetry": flat(self.asymmetry), "spaces": [x for a in self.spaces for x in flat(a)]}


WITH_Z = ("relaxed", "omega", "omega_c", "truncation", "truncation_c", "shift")  # those that change with an error of z


def turns_of(m, cast=lambda a: a):
    """U of each spin; exactly zero between the spaces."""
    out = []
    for s, n in enumerate(m.n):
        u = times(flip(cast(m.common)), cast(m.overlap), cast(m.orbitals[s]))
        out.append([[x if (p < n) == (q < n) else 0 for q, x in enumerate(row)] for p, row in enumerate(u)])
    return out


def start_with_singles(m, sizes, coupling, e, real):
    """A_D and A_Theta of part B, whose start has doubles only, with the products of MPG-EQ-007 that hold singles."""
    theta0 = max(64 * m.k, sizes.cond) * e * sizes.big_m
    out = sizes.start(e)
    for s, (d, _) in enumerate(out):
        occupied, virtual = m.active(s)
        size = {(i, a): ((abs(real(coupling[s][i][a - m.n[s]])) + theta0) / gap, sizes.big_m / gap)
                for i in occupied for a in virtual for gap in [abs(sizes.levels[s][a] - sizes.levels[s][i])]}
        for (i, a), (x, x0) in size.items():
            d[i][a] = d[a][i] = x0
            for o in occupied:
                d[i][o] += x0 * size[o, a][0] + x * size[o, a][1]
            for v in virtual:
                d[a][v] += x0 * size[i, v][0] + x * size[i, v][1]
    return out


def carried(m, r, x, sizes, e, dz, real):
    """The formulas with errors: inputs by the plan at the rounding unit e, z with the error dz."""
    Given.rounding = 64 * m.k * e
    level = 64 * m.k * e * sizes.big_l * sizes.big_l / sizes.gap
    factor, integral = level / sizes.big_l, 64 * m.k * e * sizes.big_m
    exact = lambda a, d: [[Given(real(y), d) for y in row] for row in a]
    own = lambda a: [[Given(real(y), e * abs(real(y))) for y in row] for row in a]
    start = start_with_singles(m, sizes, x.coupling, e, real)
    mark = lambda a, scale: [[Given(real(y), factor * w) for y, w in zip(*rows)] for rows in zip(a, scale)]
    way = Formulas(m, own(m.common), [own(u) for u in turns_of(m)], [own(c) for c in m.orbitals], exact(m.h, integral),
                   full(m.unique, m.k, lambda y: Given(real(y), integral)), exact(m.levels, level), [exact(a, level) for a in x.coupling],
                   [mark(r.correction[s], start[s][0]) for s in SPINS], [mark(r.theta[s], start[s][1]) for s in SPINS])
    # in binary64 the zeros of a stationary determinant would be rounding: g itself is taken from the results
    way.conditions = [Given(real(g), y.d) for g, y in zip(x.conditions, way.conditions)]
    # the error of the divisor is that of the plan, not the sum of those of two levels
    way.multipliers(lambda s, p, i: Given(2 * (sizes.levels[s][i] - sizes.levels[s][p]), level))
    way.weights([Given(real(y), dz) for y in x.z])
    return way


def scales(m, r, x, vectors, real=real, blocks=(*TYPES, "solution")):
    """The scales that follow from the numbers of the model, in units of e; `solution`: factors of an error of z.
    A block that is not asked for is None."""
    sizes, out, zero = Sizes(m, real), {}, real(F(0))
    magnitude = lambda a: [[abs(real(y)) for y in row] for row in a]
    reference = zeros(m.k, m.k)
    for p, f in zip(x.density, x.fock):
        reference = combine(reference, times(magnitude(p), magnitude(f), magnitude(p)), 1, 64 * m.k)
    out["reference"] = [y for row in reference for y in row]
    if sizes.gap is None:
        return out | {"binary32": None, "wider": None, "solution": None}
    flat = lambda blocks: errors(y for a in blocks for row in a for y in row)
    out |= dict.fromkeys((*TYPES, "solution"))
    for name in (name for name in TYPES if name in blocks):
        e = real(F(1, 2 ** TYPES[name]))
        try:
            way = carried(m, r, x, sizes, e, zero, real)
        except Unusable:
            require(name != "wider", f"{m.name}: a divisor that is not usable in binary64")
            out[name] = None
            continue
        rows = way.rows(Given(real(F(1)), zero))
        found = {"core": errors(y for core in way.core for y in core.values()), "conditions": errors(way.conditions),
                 "projected": flat(way.projected), "y": errors(way.y), "matrix": [max((sum(errors(row)) for row in rows), default=zero)],
                 "product": [errors(way.product([Given(real(y), zero) for y in v])) for v in vectors]}
        found |= {key: errors(y) for key, y in way.results().items()}
        # y - A z for exact data: rounding alone
        way.g = full(m.unique, m.k, lambda y: Given(real(y), zero))
        free = lambda a: [[Given(y.x, zero) if isinstance(y, Given) else y for y in row] for row in a]
        way.common, way.projected = free(way.common), [free(a) for a in way.projected]
        found["residual"] = [max(errors(way.product([Given(real(y), zero) for y in x.z])), default=zero)]
        found["product"] = [y for part in found["product"] for y in part]
        out[name] = {key: [y / e for y in values] for key, values in found.items()}
    if "solution" in blocks:
        way = carried(m, r, x, sizes, zero, real(F(1)), real)
        out["solution"] = {key: errors(y) for key, y in way.results().items() if key in WITH_Z}
    return out


def test_vectors(m):
    """Two vectors of integers for the product with A and the bilinear form."""
    out = []
    for name in ("vector", "second vector"):
        numbers = Numbers(f"{name}/{m.name}")
        out.append([numbers.integer(1, 9) * (1 if numbers.integer(0, 1) else -1) for _ in pairs(m.kr, m.n)])
    return out


def plain_formulas(m, r, x, cast=reals, one=real):
    return Formulas(m, cast(m.common), turns_of(m, cast), [cast(c) for c in m.orbitals], cast(m.h), full(m.unique, m.k, one),
                    cast(m.levels), [cast(a) for a in x.coupling], [cast(a) for a in r.correction], [cast(a) for a in r.theta])


def difference(way):
    return lambda s, p, i: 2 * (way.levels[s][i] - way.levels[s][p])


def listed(x):
    """The numbers of a Response in the order of the scales."""
    flat = lambda a: [y for row in a for y in row]
    reference = whole = zeros(len(x.omega), len(x.omega))
    for p, f in zip(x.density, x.fock):
        reference, whole = combine(reference, times(p, f, p)), combine(whole, times(f, p), 1, 2)
    return {"core": [y for core in x.core for y in core.values()], "conditions": x.conditions, "projected": [y for a in x.projected for y in flat(a)],
            "y": x.y, "z": x.z, "relaxed": [y for a in x.relaxed for y in flat(a)], "omega": flat(x.omega),
            "omega_c": flat(combine(x.omega, reference, 1, -1)), "truncation": flat(x.truncation),
            "truncation_c": flat(combine(x.truncation, whole, 1, -1)), "shift": [x.shift], "asymmetry": flat(x.asymmetry)}


# ---- the scales a second time ----------------------------------------------------------------------
class Pair:
    """A matrix with its errors by the rules for whole matrices, in binary64: for a product
    |A| dB + dA |B| + t |A||B|, t = 64 K e. Written apart from `Given`; shares `times` and `combine`."""

    t = 0.0

    def __init__(self, a, d=None):
        self.a, self.d = a, d if d is not None else zeros(len(a), len(a[0]) if a else 0)

    def __matmul__(self, other):
        one, two = ([[abs(y) for y in row] for row in x.a] for x in (self, other))
        rounded = combine(self.d, one, 1, Pair.t)
        return Pair(times(self.a, other.a), combine(times(one, other.d), times(rounded, two)))

    def plus(self, other, x=1, y=1):
        return Pair(combine(self.a, other.a, x, y), combine(self.d, other.d, abs(x), abs(y)))

    @property
    def T(self):
        return Pair(flip(self.a), flip(self.d))

    def only(self, wanted):
        return Pair(*([[y if wanted(p, q) else 0.0 for q, y in enumerate(row)] for p, row in enumerate(x)] for x in (self.a, self.d)))


def second_scales(m, r, x, e):
    """The scales of the file for a rounding unit e, or for e = 0 the factors of an error of z. Differences to the
    first derivation: whole matrices; one matrix of K^2 rows for each two-electron part; unique doubles and singles
    of spin orbitals for the start; projectors on the classes in place of lists of pairs; own L, M and gap."""
    low = lambda a: [[float(y) for y in row] for row in a]
    k, n, na, nb = m.k, m.kr, *m.n
    t = Pair.t = 64 * k * e
    scaled = lambda a, y: Pair(a, [[abs(z) * y for z in row] for row in a])
    constant = lambda a, y: Pair(a, [[y] * len(row) for row in a])
    level, cs, common = low(m.levels), [low(c) for c in m.orbitals], low(m.common)
    count = [lambda p: p < na, lambda p: p < nb]
    g = full(m.unique, k, float)
    coul, exch = ([[g[p][q][u][v] if one else g[p][u][q][v] for u in range(k) for v in range(k)] for p in range(k) for q in range(k)]
                  for one in (True, False))
    big_l = max(1.0, *(abs(y) for row in level for y in row))
    big = max(big_l, *(abs(y) for row in coul for y in row))
    active = [m.active(s) for s in SPINS]
    cuts = [(level[s], *cut) for s in SPINS for cut in ((m.frozen[s], active[s][0]), (range(m.n[s]), active[s][1])) if cut[0] and cut[1]]
    gamma = min(min(e_[p] for p in high) - max(e_[p] for p in low_) for e_, low_, high in cuts)
    d_level, factor, d_int, dz = t * big_l**2 / gamma, t * big_l / gamma, t * big, float(e == 0)
    kept = [float(y) for y in m.modes["kept"][0]]
    theta0 = max(64 * k, max(kept) / min(kept)) * e * big
    d0, th0 = unrestricted.unique_scales(m, cs, level, coul, theta0, big)
    f_ia = [low(a) for a in x.coupling]
    singles = {(s, i, a): ((abs(f_ia[s][i][a - m.n[s]]) + theta0) / (level[s][a] - level[s][i]), big / (level[s][a] - level[s][i]))
               for s in SPINS for i in active[s][0] for a in active[s][1]}
    for ((s, i, a), one), ((s2, j, b), two) in itertools.product(singles.items(), repeat=2):
        both = one[0] * two[1] + one[1] * two[0]
        if s == s2 and a == b:
            d0[s][i][j] += both
        if s == s2 and i == j:
            d0[s][a][b] += both
        if s == s2 and (a, i) == (b, j):
            d0[s][i][a] = d0[s][a][i] = one[1]
    grow = lambda a, d: Pair(low(a), [[factor * y for y in row] for row in d])
    c, base = [scaled(a, e) for a in cs], scaled(common, e)
    u = [scaled([[float(y) for y in row] for row in a], e) for a in turns_of(m)]
    start, theta = [grow(a, d) for a, d in zip(r.correction, d0)], [grow(a, d) for a, d in zip(r.theta, th0)]

    def field(d1, d2, error=d_int):
        flat = lambda a: Pair([[y] for row in a.a for y in row], [[y] for row in a.d for y in row])
        square = lambda a: Pair(*([[y[0] for y in b[p * k : (p + 1) * k]] for p in range(k)] for b in (a.a, a.d)))
        whole = square(constant(coul, error) @ flat(d1.plus(d2)))
        return [whole.plus(square(constant(exch, error) @ flat(d)), 1, -1) for d in (d1, d2)]

    ps = [(lambda o: o @ o.T)(a.only(lambda p, q, s=s: count[s](q))) for s, a in enumerate(c)]
    fs = [constant(low(m.h), d_int).plus(a) for a in field(*ps)]
    full_f = []
    for s in SPINS:
        a, d = zeros(n, n), zeros(n, n)
        for p, q in itertools.product(range(n), repeat=2):
            if p == q or count[s](p) != count[s](q):
                a[p][q], d[p][q] = level[s][p] if p == q else f_ia[s][min(p, q)][max(p, q) - m.n[s]], d_level
        full_f.append(Pair(a, d))
    check = [base.T @ a @ base for a in fs]
    # one matrix for each spin that is 1 at the elements r, p that it moves
    moved = [lambda r, p, s=s: count[s](p) and not count[s](r) for s in SPINS]
    lower = [a.only(moved[s]) for s, a in enumerate(check)]
    g_sum = lower[0].plus(lower[1])
    closed_virtual = lambda r, p: p < nb and r >= na
    half = lower[0].only(closed_virtual).plus(lower[1].only(closed_virtual), 0.5, -0.5)
    hat = []
    for s in SPINS:
        a = check[s].only(lambda p, q, s=s: count[s](p) == count[s](q)).plus(half, 1, 1 - 2 * s)
        hat.append(a.plus(half.T, 1, 1 - 2 * s))
    order = pairs(n, m.n)
    pick = lambda a: [a.d[r_][p] for r_, p in order]

    def product(v, base=base, hat=hat, error=d_int):
        z = [Pair(a) for a in spread(m, v)]
        z = [Pair([[float(y) for y in row] for row in a.a]) for a in z]
        fields = field(*(base @ a @ base.T for a in z), error)
        total = Pair(zeros(n, n))
        for s in SPINS:
            total = total.plus(hat[s] @ z[s]).plus(z[s] @ hat[s], 1, -1).plus((base.T @ fields[s] @ base).only(moved[s]))
        return pick(total)

    before, b, core = [], [], []
    for s in SPINS:
        b.append(c[s].T @ theta[s])
        crossed = full_f[s].only(lambda p, q, s=s: count[s](p) and not count[s](q)) @ start[s].only(lambda p, q, s=s: not count[s](p) and count[s](q))
        top = b[s].plus(crossed, 1, 2)
        d = Pair([list(row) for row in start[s].a], [list(row) for row in start[s].d])
        for p, i in core_pairs(m, s):
            divisor = 2 * (level[s][i] - level[s][p])
            if 2 * d_level >= divisor:
                return None
            value = top.a[p][i] / divisor
            d.a[p][i] = d.a[i][p] = value
            d.d[p][i] = d.d[i][p] = (top.d[p][i] + abs(value) * d_level) / (divisor - d_level) + t * abs(value)
            core.append(d.d[p][i])
        before.append(d)
    fields = field(*(a @ d @ a.T for a, d in zip(c, before)))
    y = Pair(zeros(n, n))
    for s in SPINS:
        own = b[s].T.plus(b[s], 0.5, -0.5).plus(full_f[s] @ before[s], 1, -1).plus(before[s] @ full_f[s]).plus(c[s].T @ fields[s] @ c[s], 1, -1)
        y = y.plus((u[s] @ own.only(moved[s]) @ u[s].T).only(moved[s]))
    # with z
    zs = [Pair(low(a), [[dz * spot for spot in row] for row in where]) for a, where in
          zip(spread(m, x.z), spread(m, [1] * len(order)))]
    after = []
    for s in SPINS:
        back = (u[s].T @ zs[s] @ u[s]).only(moved[s])
        after.append(before[s].only(lambda p, q, s=s: count[s](p) == count[s](q)).plus(start[s].only(moved[s]).plus(back))
                     .plus(start[s].only(moved[s]).plus(back).T))
    over = [a @ d @ a.T for a, d in zip(c, after)]
    omega = omega_c = truncation = truncation_c = Pair(zeros(k, k))
    asymmetry, spaces = Pair(zeros(n, n)), []
    for s, gd in enumerate(field(*over)):
        occupied = lambda p, q, s=s: count[s](q)
        fc = fs[s] @ c[s]
        corr = theta[s].plus(fc @ after[s], 1, 2).plus((gd @ c[s]).only(occupied), 1, 2)
        w = c[s].T @ corr
        omega_c = omega_c.plus(c[s] @ w.plus(w.T, 0.25, 0.25) @ c[s].T)
        omega = omega.plus(ps[s] @ fs[s] @ ps[s])
        truncation_c = truncation_c.plus(corr @ c[s].T)
        truncation = truncation.plus(fs[s] @ ps[s], 1, 2)
        asymmetry = asymmetry.plus(u[s] @ (c[s].T @ corr.plus(fc.only(occupied), 1, 2)) @ u[s].T)
        w = b[s].plus(full_f[s] @ before[s], 1, 2)
        spaces.append(below(w.plus(w.T, 1, -1).only(lambda p, q, s=s: count[s](p) == count[s](q)).d))
    # the values of g from the model: in binary64 those of a stationary determinant would be rounding
    terms = [(abs(float(z)), abs(float(y_)), g_sum.d[r_][p]) for (r_, p), z, y_ in zip(order, x.z, x.conditions)]
    shift = sum(2 * (dz * y_ + z * error + t * z * y_) for z, y_, error in terms)
    out = {"relaxed": [low_triangle(a.d) for a in over], "energy_weighted": low_triangle(omega.plus(omega_c).d),
           "energy_weighted_correlation": low_triangle(omega_c.d), "truncation": flip(truncation.plus(truncation_c).d),
           "truncation_correlation": flip(truncation_c.d), "residual_correction": shift}
    if e:
        lines = [product([float(p == q) for q in range(len(order))]) for p in range(len(order))]
        free = Pair(base.a), [Pair(a.a) for a in hat], 0.0
        out |= {"core_multipliers": core, "conditions": pick(g_sum), "projected": [low_triangle(a.d) for a in hat], "right_hand_side": pick(y),
                "matrix_norm": max(map(sum, zip(*lines)), default=0.0), "product": [product(v) for v in test_vectors(m)],
                "residual": max(product([float(z) for z in x.z], *free), default=0.0),
                "asymmetry": below(asymmetry.plus(asymmetry.T, 1, -1).d), "spaces": spaces}
    return out


def second_derivation(m, r, x, written):
    """The scales as they are written against second_scales: six digits, 10^-9 of the largest one of a list where
    numbers cancel in binary64, and 10^-30, which is written as 0."""
    def near(one, two, unit, what):
        if isinstance(two, dict):
            require(set(one) == set(two), f"{m.name}: the members of the scales, {what}")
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
    k = range(m.k)
    both = [[[[abs(float(y)) for y in row] for row in a] for a in pair] for pair in zip(x.density, x.fock)]
    near([64 * m.k * sum(a[p][u] * b[u][v] * a[v][q] for a, b in both for u in k for v in k) for p in k for q in range(p + 1)],
         written["reference"], 1.0, "without a correlation part")
    # whether there are blocks follows from the numbers of electrons and orbitals, not from what is written
    if not any(0 < n < m.kr or 0 < len(frozen) < n for n, frozen in zip(m.n, m.frozen)):
        require(written["binary32"] is written["wider"] is written["solution"] is None, f"{m.name}: scales without a gap")
        return
    for name, e in (("binary32", 2.0**-23), ("wider", 2.0**-52), ("solution", 0.0)):
        found = second_scales(m, r, x, e)
        require(found or name == "binary32", f"{m.name}: a divisor that is not usable, {name}")
        require((found is None) == (written[name] is None), f"{m.name}: whether the scales are written, {name}")
        if found:
            near(found, written[name], e or 1.0, name)


# ---- relations of the results ----------------------------------------------------------------------
def elements(m, common, projected, g):
    """RSP-EQ-017: A from integrals over the common orbitals."""
    k, size, turned = range(m.k), range(m.kr), flip(common)
    half = {(p, q): [[sum(turned[p][a] * turned[q][b] * g[a][b][c][d] for a in k for b in k) for d in k] for c in k] for p in size for q in size}
    chem = {(*pq, r, s): sum(turned[r][c] * turned[s][d] * a[c][d] for c in k for d in k) for pq, a in half.items() for r in size for s in size}
    f, out = projected, []
    for r, p in pairs(m.kr, m.n):
        out.append([])
        for s, q in pairs(m.kr, m.n):
            total, one, two = 0, moving(m.n, r, p), moving(m.n, s, q)
            for t, v in itertools.product(one, two):
                total += 2 * chem[r, p, s, q] - (chem[r, s, p, q] + chem[r, q, p, s] if t == v else 0)
            for t in two:
                total += (f[t][r][s] if p == q else 0) - (f[t][p][q] if r == s else 0) + (f[t][r][q] if p == s else 0) - (f[t][p][s] if r == q else 0)
            out[-1].append(total)
    return out


def conditions(m, r, x, limit):
    """Relations of the results, at most `limit` times the size of their terms; exact for limit 0."""
    cast, one = ((lambda a: a), (lambda y: y)) if limit == 0 else (reals, real)
    k, size, order = m.k, m.kr, pairs(m.kr, m.n)

    def small(a, scale, what):
        require(peak(a) <= limit * (1 + scale), f"{m.name}: {what}")

    if x.matrix:
        small(combine(x.matrix, flip(x.matrix), 1, -1), peak(x.matrix), "A is not symmetric")
        small([[sum(p * q for p, q in zip(row, x.z)) - y for row, y in zip(x.matrix, x.y)]], peak(x.matrix), "A z = y")
        small(combine(x.matrix, elements(m, cast(m.common), x.projected, full(m.unique, k, one)), 1, -1), 1000, "RSP-EQ-017")
        edge = x.smallest * (1 - mpf(10) ** -30), x.smallest * (1 + mpf(10) ** -30)
        a = reals(x.matrix)
        counts = [inertia(a, y) for y in (-edge[1], -edge[0], mpf(0), edge[0], edge[1])]
        require(counts[1] == counts[2] == counts[3] == x.negative and counts[4] > counts[0], f"{m.name}: the smallest eigenvalue")
    turns, over, c, common = turns_of(m, cast), spread(m, x.z), [cast(a) for a in m.orbitals], cast(m.common)
    check = [times(flip(common), f, common) for f in x.fock]
    should = zeros(size, size)
    for s, n in enumerate(m.n):
        small(combine(times(common, turns[s]), c[s], 1, -1), 1, "C U")
        d = [list(row) for row in cast(r.correction[s])]
        for (p, i), y in x.core[s].items():
            d[p][i] = d[i][p] = y
        d = combine(d, times(flip(turns[s]), over[s], turns[s]))
        small(combine(x.relaxed[s], times(c[s], d, flip(c[s])), 1, -1), 1, "D over functions, the singles included")
        # RSP-EQ-118 with y = A z
        occupied = [[int(p == q < n) for q in range(size)] for p in range(size)]
        should = combine(should, commutator(combine(check[s], x.projected[s], 1, -1), combine(over[s], occupied)), 1, 2)
        small(combine(x.projected[s], flip(x.projected[s]), 1, -1), 1, "the projected f is not symmetric")
    small(combine(x.asymmetry, should, 1, -1), 100, "RSP-EQ-118")
    small([[sum(x.projected[s][r_][p] for s in moving(m.n, r_, p)) for r_, p in order]], 1, "the projected f and the conditions")
    if m.stationary:
        small(x.asymmetry, 100, "the summed X is not symmetric")
        small([x.conditions], 1, "the conditions")
        small([y for a, b in zip(x.projected, check) for y in combine(a, b, 1, -1)], 1, "the projected f of a stationary determinant")
    small(combine(x.omega, flip(x.omega), 1, -1), 100, "Omega is not symmetric")
    if m.modes["dropped"][0]:
        small(times(x.truncation, cast(m.modes["dropped"][1])), 100, "M outside the orbital space in its columns")
    canonical(m, r, x, limit)


def canonical(m, r, x, limit):
    """The equations of the formulation in their own form against the results of the two ways, and at another z:
    RSP-EQ-118 with the remainder y - A z, and the antisymmetric part inside the spaces of each spin."""
    cast, one = ((lambda a: a), (lambda y: y)) if limit == 0 else (reals, real)
    way = plain_formulas(m, r, x, cast, one)
    way.multipliers(difference(way))

    def near(a, b, what):
        require(all(abs(p - q) <= limit * (1000 + abs(q)) for p, q in zip(a, b, strict=True)), f"{m.name}: the equations of the formulation, {what}")

    for what, z in (("", x.z), (" at another z", [y + v for y, v in zip(x.z, test_vectors(m)[0])])):
        way.weights(z)
        found = way.results()
        if not what:
            found |= {"core": [y for core in way.core for y in core.values()], "conditions": way.conditions, "y": way.y,
                      "projected": [y for a in way.projected for row in a for y in row]}
            should = listed(x)
        else:
            over, total = spread(m, z), zeros(m.kr, m.kr)
            for s, n in enumerate(m.n):
                occupied = [[int(p == q < n) for q in range(m.kr)] for p in range(m.kr)]
                total = combine(total, commutator(combine(way.check[s], way.projected[s], 1, -1), combine(over[s], occupied)), 1, 2)
            for (r_, p), y, y2 in zip(way.places, way.y, way.product(z)):
                total[r_][p] -= 2 * (y - y2)
                total[p][r_] += 2 * (y - y2)
            should = {"asymmetry": [y for row in total for y in row]}
        for key in should:
            if key in found:
                near(found[key], should[key], key + what)
        near(found["spaces"], [0] * len(found["spaces"]), "the antisymmetric part inside the spaces")
    u, v = test_vectors(m)
    bilinear = sum(a * b for a, b in zip(u, way.product(v, True))) - sum(a * b for a, b in zip(v, way.product(u, True)))
    near([bilinear], [missing_symmetry(m, x, (u, v))], "RSP-EQ-117")


EQUAL = {"rohf-degenerate": [2, 2, 2, 2], "scf-rohf-degenerate": [2, 2, 2, 2]}  # sizes of the groups of equal levels
INDEFINITE = {"rohf-indefinite", "scf-rohf-indefinite"}
EMPTY = {"rohf-all-frozen", "rohf-closed-no-virtual"}  # D(0) = 0


def purpose(m, r, x):
    """Every model shows what it is there for."""
    name, order, floor = m.name, pairs(m.kr, m.n), F(1, 10**4)
    c, o, v = m.n[1], m.n[0] - m.n[1], m.kr - m.n[0]
    require([len(space) for space in classes(m.kr, m.n)] == [c, o, v], f"{name}: the classes")
    require(separated(m) == EQUAL.get(name, []), f"{name}: the equal levels")
    require((x.negative > 0) == (name in INDEFINITE), f"{name}: the sign of A")
    # the order of the unknowns, formed without `pairs`, which both ways, the formulas and the reader of a file use
    rank, blocks = [0] * c + [1] * o + [2] * v, [(2, 0), (2, 1), (1, 0)]
    every = [(r_, p) for r_ in range(m.kr) for p in range(m.kr) if rank[r_] > rank[p]]
    every.sort(key=lambda pair: (blocks.index((rank[pair[0]], rank[pair[1]])), pair[1], pair[0]))
    require(order == every and len(order) == c * v + o * v + c * o, f"{name}: the order of the pairs")
    kinds = {tuple(moving(m.n, *pair)) for pair in order}
    wanted = {"no-closed": {(0,)}, "no-virtual": {(1,)}, "closed": {(0, 1)}, "all": {(0, 1), (0,), (1,)}}
    which = "no-closed" if "no-closed" in name else "closed" if "rohf-closed" in name else "no-virtual" if "no-virtual" in name else "all"
    require(kinds == (set() if name == "rohf-closed-no-virtual" else wanted[which]), f"{name}: the kinds of pairs")
    require(o == {"rohf-three-open": 3}.get(name, o) and (not name.startswith("rohf-closed")) == (o > 0), f"{name}: the open orbitals")
    require(m.stationary != ("residual" in name or name == "rohf-all-frozen"), f"{name}: whether there is a residual")
    require("singles-only" not in name or r.singles < 0 == r.doubles, f"{name}: singles only")
    if name in EMPTY:
        require(all(y == 0 for y in (*x.y, *x.z, x.shift)) and all(peak(a) == 0 for a in (*r.correction, *r.theta)), f"{name}: not empty")
    else:
        require(max(real(abs(y)) for y in x.y) > real(floor), f"{name}: the right-hand side")
        require("degenerate" in name or all(real(abs(y)) > mpf(10) ** -8 for y in x.z), f"{name}: a zero in z")
    for s in SPINS:
        occupied, virtual = m.active(s)
        require(len(x.core[s]) == len(m.frozen[s]) * len(occupied)
                and all((real(abs(y)) > mpf(10) ** -6) == bool(virtual) for y in x.core[s].values()),
                f"{name}: core multipliers")
        level = m.levels[s]
        if m.frozen[s] and occupied:
            require(max(level[i] for i in m.frozen[s]) < min(level[i] for i in occupied), f"{name}: the cut")
        if m.n[s] and virtual:
            require(max(level[: m.n[s]]) < min(level[a] for a in virtual), f"{name}: the gap")
    if o and which == "all" and m.digits is None:
        # alpha mixes c with o, beta o with v; f between the spaces is not zero
        turns = turns_of(m, reals)
        blocks = (turns[0], range(c), range(c, c + o)), (turns[1], range(c, c + o), range(c + o, m.kr))
        require(all(max(abs(u[p][q]) for p in one for q in two) > mpf("0.01") for u, one, two in blocks), f"{name}: U mixes no classes")
        require(peak(x.coupling[0]) > F(1, 100), f"{name}: f_ia")
    if m.digits is None and m.kr > 2:
        # over the functions no orbital is a function, and the occupied spaces are not spanned by some of them
        filled = sum(y != 0 for row in x.density[0] for y in row)
        require(all(sum(y != 0 for y in column) > 1 for column in flip(m.common)) and filled > m.k**2 / 2, f"{name}: a special position")
    if name == "rohf-small-residual":
        require(all(F(1, 200) < abs(y) < F(1, 25) for y in x.conditions), f"{name}: the size of the residual")
    elif not m.stationary:
        require(all(abs(y) > F(1, 20) for y in x.conditions), f"{name}: a condition that is not missed")
    three = c and o and v
    u, w = test_vectors(m)
    missing = missing_symmetry(m, x, (u, w))
    if not m.stationary:
        require(peak(x.asymmetry) > F(1, 100), f"{name}: the summed X is symmetric")
        require((abs(missing) > F(1, 100)) == bool(three), f"{name}: the symmetry of A with the physical f")
    dropped = m.modes["dropped"]
    require(bool(dropped[0]) == (m.kr < m.k) == ("dropped" in name), f"{name}: dropped modes")
    if dropped[0]:
        outside = times(flip(dropped[1]), x.truncation)
        require(all(real(peak([row])) > mpf(10) ** -4 for row in outside), f"{name}: M has no part along a dropped mode")
    if getattr(m, "partner", None):
        partner(m, r, x)


def partner(m, r, x):
    """A closed shell against the RHF equations of part B: A twice as large in the same orbitals; at a stationary
    determinant z half as large and the same D, Omega and M; at a residual another D."""
    old = make(unrestricted.exact_models()[m.partner])
    found = unrestricted.Rotated(old, Results(old, General(old))).out
    turn, near = reals(turns_of(m)[0]), mpf(10) ** (25 - DIGITS)
    for space in (range(m.n[0]), range(m.n[0], m.kr)):
        require(any(abs(turn[p][q]) > mpf("0.1") for p, q in itertools.combinations(space, 2)), f"{m.name}: the common orbitals are canonical")
    places, order = [u[0][1:] for u in unrestricted.unknowns(old)], pairs(m.kr, m.n)
    carry = [[turn[a][b] * turn[p][i] for i, b in places] for a, p in order]
    require(peak(combine(reals(x.matrix), times(carry, found.matrix, flip(carry)), 1, -2)) < near, f"{m.name}: A against RHF")
    total = combine(*(reals(a) for a in x.relaxed))
    change = peak(combine(total, found.relaxed[0], 1, -1))
    if m.stationary:
        z = [sum(a * b for a, b in zip(row, found.z)) / 2 for row in carry]
        require(change < near and peak([[real(a) - b for a, b in zip(x.z, z)]]) < near and abs(real(x.shift) - found.shift) < near
                and all(peak(combine(reals(a), b, 1, -1)) < near for a, b in ((x.omega, found.omega), (x.truncation, found.truncation))),
                f"{m.name}: the densities against RHF")
    else:
        require(change > mpf("0.001"), f"{m.name}: the same density as RHF at a residual")


# ---- calculations with few bits, another order of the orbitals, repetition ----------------------------
def trial(m, r, x, scale, bits):
    """The canonical formulas with numbers of `bits` bits in place of a program, as in part B; sigma from the same
    rounded inputs with guard digits. Returns the largest share of a budget."""
    kept = mpmath.mp.prec
    e, old, vectors = mpf(2) ** (1 - bits), {key: [real(y) for y in values] for key, values in listed(x).items()}, test_vectors(m)
    old["product"] = [sum(real(a) * v for a, v in zip(row, vector)) for vector in vectors for row in x.matrix]
    old |= {"spaces": [0] * (2 * m.kr**2), "residual": [0], "matrix": [0]}
    turns = turns_of(m, reals)
    try:
        mpmath.mp.prec = bits
        low = lambda a: [[+real(y) for y in row] for row in a]
        way = Formulas(m, low(m.common), [low(u) for u in turns], [low(c) for c in m.orbitals], low(m.h), full(m.unique, m.k, real), low(m.levels),
                       [low(a) for a in x.coupling], [low(a) for a in r.correction], [low(a) for a in r.theta])
        way.multipliers(difference(way))
        rows = way.rows()
        z = solve(rows, way.y) if way.y else []
        way.weights(z)
        found = {"core": [y for core in way.core for y in core.values()], "conditions": way.conditions, "y": way.y, "z": z,
                 "projected": [y for a in way.projected for row in a for y in row], "product": [y for v in vectors for y in way.product(v)]}
        found |= way.results()
        reported = [p - q for p, q in zip(way.y, way.product(z))]
        mpmath.mp.prec = kept
        residual = [p - q for p, q in zip(way.y, way.product(z))]
        sigma = max((abs(y) for y in residual), default=mpf(0))
    finally:
        mpmath.mp.prec = kept
    name = "binary32" if bits == 24 else "wider"
    if scale[name] is None:
        return 0.0
    found["residual"] = [max((abs(p - q) for p, q in zip(reported, residual)), default=0)]
    found["matrix"] = [max((sum(abs(p - real(q)) for p, q in zip(*pair)) for pair in zip(rows, x.matrix)), default=0)]
    s, w, worst = scale[name], scale["solution"], mpf(0)
    dz = x.inverse_norm * (sigma + e * max(s["y"], default=0) + e * s["matrix"][0] * max((abs(y) for y in z), default=0))
    # the antisymmetric part of X against the commutator of RSP-EQ-118 with the numbers of the run
    turn, over = zeros(m.kr, m.kr), spread(m, z)
    for s_, n in enumerate(m.n):
        occupied = [[int(p == q < n) for q in range(m.kr)] for p in range(m.kr)]
        turn = combine(turn, commutator(combine(way.check[s_], way.projected[s_], 1, -1), combine(over[s_], occupied)), 1, 2)
    old["asymmetry"] = [y for row in turn for y in row]
    extra = [2 * sigma if (r_, p) in way.places or (p, r_) in way.places else 0 for r_ in range(m.kr) for p in range(m.kr)]
    for key, values in found.items():
        limits = [dz] * len(z) if key == "z" else [e * a + dz * b for a, b in zip(s[key], w.get(key, [0] * len(s[key])))]
        if key == "asymmetry":
            limits = [a + b for a, b in zip(limits, extra)]
        for y, true, limit in zip(values, old[key], limits, strict=True):
            error = abs(y - true)
            if limit == 0:
                require(error == 0, f"{m.name}: {key} must be exact")
            else:
                worst = max(worst, error / limit)
    require(worst < 1, f"{m.name}: a calculation with {bits} bits misses a budget")
    return float(worst)


def changed_solution(m, r, x, scale):
    """The factors of an error of z against the change of every result for changes +1 and -1 of the unknowns, chosen
    at random: none may be larger. The equations are linear in z."""
    numbers, way = Numbers(f"solution/{m.name}"), plain_formulas(m, r, x)
    way.multipliers(difference(way))
    found = []
    for turn in (0, 1):
        way.weights([real(y) + turn * (1 - 2 * numbers.integer(0, 1)) for y in x.z])
        found.append(way.results())
    for key, w in scale["solution"].items():
        for y, y2, limit in zip(found[0][key], found[1][key], w, strict=True):
            require(abs(y2 - y) <= limit + mpf(10) ** (20 - DIGITS) * (1 + abs(y)), f"{m.name}: the factor of an error of z, {key}")


def other_order(m, r, x, scale):
    """Levels, columns, U, lists, D(0) and Theta of the occupied orbitals of each spin in reverse order, at the z of the
    model, which is not solved for again: y, g, D, Omega, M, their correlation parts, the energy correction and X - X^T stay
    the same, and so do their scales and factors w. A frozen orbital in the middle keeps its column."""
    new, r2, x2 = copy.copy(m), copy.copy(r), copy.copy(x)
    turn = [[*reversed(range(n)), *range(n, m.kr)] for n in m.n]
    new.orbitals = [columns(c, t) for c, t in zip(m.orbitals, turn)]
    new.levels = [[level[p] for p in t] for level, t in zip(m.levels, turn)]
    new.frozen = [sorted(n - 1 - p for p in frozen) for n, frozen in zip(m.n, m.frozen)]
    r2.correction = [[[d[p][q] for q in t] for p in t] for d, t in zip(r.correction, turn)]
    r2.theta = [columns(a, t) for a, t in zip(r.theta, turn)]
    x2.coupling = [a[::-1] for a in x.coupling]
    way = plain_formulas(new, r2, x2)
    way.multipliers(difference(way))
    way.weights([real(y) for y in x.z])
    found, should = way.results() | {"y": way.y, "conditions": way.conditions}, listed(x)
    keys = ("y", "conditions", "relaxed", "omega", "omega_c", "truncation", "truncation_c", "shift", "asymmetry")
    for key in keys:
        near = (abs(a - real(b)) < mpf(10) ** (25 - DIGITS) for a, b in zip(found[key], should[key], strict=True))
        require(all(near), f"{m.name}: another order, {key}")
    again = scales(new, r2, x2, test_vectors(m), float)
    for name in ("binary32", "wider", "solution"):
        require((again[name] is None) == (scale[name] is None), f"{m.name}: the scales for another order")
        for key in (key for key in keys if again[name] and key in again[name]):
            top = float(max(scale[name][key], default=0))
            require(all(abs(a - float(b)) <= 1e-9 * (float(b) + top) for a, b in zip(again[name][key], scale[name][key], strict=True)),
                    f"{m.name}: the scales for another order, {key}")


def starting(m, r, x):
    """The scales of D(0) and Theta at 512 bits, carried to functions, against those that part A forms."""
    sizes, e = Sizes(m, real), mpf(2) ** -511
    if sizes.gap is None:
        return
    factor, old = 64 * m.k * e * sizes.big_l / sizes.gap, densities_scales(m)
    for s, (d, th) in enumerate(start_with_singles(m, sizes, x.coupling, e, real)):
        c = [[abs(real(y)) for y in row] for row in m.orbitals[s]]
        parts = {"correction": times(c, d, flip(c))}
        for name, space in (("occupied", range(m.n[s])), ("virtual", range(m.n[s], m.kr))):
            parts[name] = times(columns(th, space), flip(columns(c, space))) if space else zeros(m.k, m.k)
        for name, a in parts.items():
            for y, z in zip((y for row in a for y in row), (z for row in old[name][s] for z in row), strict=True):
                require(abs(float(factor * y) - z) <= 1e-9 * z, f"{m.name}: the scales of part A, {name}")


def again(m, r, x, scale, other, x2):
    """The repetition: x2 from `other` against x, after the frames inside equal levels and the signs are aligned, those
    of the common orbitals and those of each spin apart. Largest ratios to the limits."""
    near, metric, ratios = mpf(10) ** -180, reals(m.overlap), [mpf(0), mpf(0)]
    e, order = mpf(2) ** -511, pairs(m.kr, m.n)
    shared = frame(m.common, other.common, metric, groups(m.common_levels, classes(m.kr, m.n), near))
    turns = [frame(m.orbitals[s], other.orbitals[s], metric, groups(m.levels[s], [m.frozen[s], *m.active(s)], near)) for s in SPINS]
    turn = [[shared[r2][r1] * shared[p2][p1] for r2, p2 in order] for r1, p1 in order]
    apply = lambda v: [sum(p * q for p, q in zip(row, v)) for row in turn]
    back = lambda a: [y for row in times(flip(shared), a, shared) for y in row]
    moved = listed(x2) | {"y": apply(x2.y), "z": apply(x2.z), "conditions": apply(x2.conditions), "asymmetry": back(x2.asymmetry),
                          "projected": [y for a in x2.projected for y in back(a)], "core": []}
    for s in SPINS:
        block = zeros(m.kr, m.kr)
        for (p, i), y in x2.core[s].items():
            block[p][i] = y
        block = times(flip(turns[s]), block, turns[s])
        moved["core"] += [block[p][i] for p, i in x.core[s]]
    s, w = scale["wider"], scale["solution"]
    dz = x.inverse_norm * e * (max(s["y"]) + s["matrix"][0] * max(abs(y) for y in x.z))
    for key, values in listed(x).items():
        limits = [dz] * len(values) if key == "z" else [e * a + dz * b for a, b in zip(s[key], w.get(key, [0] * len(values)))]
        for y, y2, limit in zip(values, moved[key], limits, strict=True):
            ratio = abs(y - y2) / (limit / 1000) if limit else mpf(int(y != y2) * 2)
            ratios[0] = max(ratios[0], ratio)
            require(ratio <= 1, f"{m.name}: the repetition changes {key} by more than its budget")
    matrix = times(turn, x2.matrix, flip(turn))
    norm = max(sum(abs(y) for y in row) for row in flip([solve(matrix, column) for column in unit(len(matrix))]))
    plain = [(x.inverse_norm, norm), (x.smallest, x2.smallest)]
    tables = [(x.matrix, matrix), *zip(x.density, x2.density), *zip(x.fock, x2.fock)]
    tables += [(a, times(flip(shared), b, t)) for a, b, t in zip(turns_of(m, reals), turns_of(other, reals), turns)]
    for one, two in tables:
        plain += [pair for rows in zip(one, two) for pair in zip(*rows)]
    for y, y2 in plain:
        ratio = abs(y - y2) / (e * max(mpf(1), abs(y)) / 1000)
        ratios[1] = max(ratios[1], ratio)
        require(ratio <= 1, f"{m.name}: the repetition changes a number")
    require(x.negative == x2.negative, f"{m.name}: the repetition changes the number of negative eigenvalues")
    return [float(y) for y in ratios]


# ---- one model, all ways ----------------------------------------------------------------------------
def finished(m, r, x, scale):
    """What both kinds of models have in common after their results; the record and the largest share with few bits."""
    share = 0.0
    if scale["solution"]:
        share = max(trial(m, r, x, scale, bits) for bits in (24, 53))
        changed_solution(m, r, x, scale)
        other_order(m, r, x, scale)
    starting(m, r, x)
    done = record(m, r, x, scale)
    ties(m, r, x, done["scales"])
    second_derivation(m, r, x, done["scales"])
    return done, share


def run_exact(name):
    precision(DIGITS)
    m = make(exact_models()[name])
    for c in (m.common, *m.orbitals):
        require(times(flip(c), m.overlap, c) == unit(m.kr), f"{name}: the orbitals are not orthonormal")
    r = Results(m, Exact(m))
    relations(m, r, 0)
    agree(m, r, Results(m, General(m)), DIGITS - 15)
    x, other = Varied(m, r, True).out, Turned(m, r).out
    same(m, x, other, DIGITS - 20)
    x.smallest = other.smallest
    conditions(m, r, x, 0)
    purpose(m, r, x)
    done, share = finished(m, r, x, scales(m, r, x, test_vectors(m)))
    return done, f"{name}: exact; the ways agree; at most {share:.0e} of a budget used with 24 and 53 bits"


def run_numerical(name):
    first, runs = make(scf_models()[name]), []
    for digits in (DIGITS, REPEATED):
        precision(digits)
        m = copy.copy(first)
        iterate(m, digits)
        r = Results(m, General(m))
        relations(m, r, mpf(10) ** (20 - digits))
        x = Turned(m, r).out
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
    scale = scales(m, r, x, test_vectors(m))
    ratios = again(m, r, x, scale, m2, x2)
    precision(DIGITS)
    done, share = finished(m, r, x, scale)
    text = f"{name}: residual {float(m.residual):.0e} and {float(m2.residual):.0e}; the ways agree; the repetition uses"
    text += f" {ratios[0]:.0e} (budgets) and {ratios[1]:.0e} (other numbers) of what is allowed"
    return done, f"{text}; {share:.0e} of a budget used with few bits"


def generate(jobs, only=None):
    names = [name for name in all_models() if not only or name in only]
    found = {}
    with ProcessPoolExecutor(jobs) as pool:
        # the models of the iteration take longest and start first
        waiting = {name: pool.submit(run_numerical if name in scf_models() else run_exact, name) for name in reversed(names)}
        for name in names:
            found[name], text = waiting[name].result()
            print(text, file=sys.stderr, flush=True)
    return [found[name] for name in names]


# ---- the file --------------------------------------------------------------------------------------
MEMBERS = {"core": "core_multipliers", "conditions": "conditions", "projected": "projected", "y": "right_hand_side", "matrix": "matrix_norm",
           "product": "product", "residual": "residual", "asymmetry": "asymmetry", "spaces": "spaces", "relaxed": "relaxed",
           "omega": "energy_weighted", "omega_c": "energy_weighted_correlation", "truncation": "truncation",
           "truncation_c": "truncation_correlation", "shift": "residual_correction"}


def scale_record(m, found):
    if found is None:
        return None
    k, size, out = m.k, m.kr, {}
    short = lambda values: [six(y) for y in values]
    square = lambda flat, n: [flat[p * n : (p + 1) * n] for p in range(n)]
    both = lambda flat, n: [square(flat[s * n * n : (s + 1) * n * n], n) for s in SPINS]
    for key, name in MEMBERS.items():
        if key not in found:
            continue
        values = found[key]
        if key in ("matrix", "shift", "residual"):
            out[name] = six(values[0])
        elif key in ("projected", "spaces", "relaxed"):
            chosen = below if key == "spaces" else low_triangle
            out[name] = [short(chosen(a)) for a in both(values, k if key == "relaxed" else size)]
        elif key == "product":
            count = len(pairs(size, m.n))
            out[name] = [short(values[:count]), short(values[count:])]
        elif key in ("omega", "omega_c", "asymmetry"):
            out[name] = short(below(square(values, size)) if key == "asymmetry" else low_triangle(square(values, k)))
        elif key in ("truncation", "truncation_c"):
            out[name] = [short(row) for row in flip(square(values, k))]
        else:
            out[name] = short(values)
    return out


def scales_record(m, scale):
    return {name: scale_record(m, scale[name]) for name in (*TYPES, "solution")} | {
        "reference": [six(y) for y in low_triangle([scale["reference"][p * m.k : (p + 1) * m.k] for p in range(m.k)])]}


def missing_symmetry(m, x, vectors):
    """u^T A v - v^T A u for A with the physical f: RSP-EQ-117, the sum of g [kappa_u, kappa_v]."""
    turned = []
    for v in vectors:
        kappa = zeros(m.kr, m.kr)
        for (r, p), y in zip(pairs(m.kr, m.n), v):
            kappa[r][p], kappa[p][r] = y, -y
        turned.append(kappa)
    both = commutator(*turned)
    return sum((g * both[r][p] for (r, p), g in zip(pairs(m.kr, m.n), x.conditions)), 0 * x.shift)


def record(m, r, x, scale):
    modes = {w: {"values": [number(y) for y in m.modes[w][0]], "vectors": by_column(m.modes[w][1])} for w in ("kept", "dropped")}
    plain, vectors, turns = (lambda values: [number(y) for y in values]), test_vectors(m), turns_of(m, reals if m.digits else lambda a: a)
    spins = [{
        "spin": NAMES[s], "occupied": m.n[s], "frozen": m.frozen[s], "levels": plain(m.levels[s]), "orbitals": by_column(m.orbitals[s]),
        "rotation": by_column(turns[s]), "coupling": [plain(row) for row in x.coupling[s]], "density": plain(low_triangle(x.density[s])),
        "fock": plain(low_triangle(x.fock[s])), "projected": plain(low_triangle(x.projected[s])),
        "correction": plain(low_triangle(r.correction[s])), "theta": by_column(r.theta[s]),
        "core_multipliers": [[p, i, number(y)] for (p, i), y in x.core[s].items()], "relaxed": plain(low_triangle(x.relaxed[s]))} for s in SPINS]
    return {
        "name": m.name, "note": m.note, "seed": m.seed, "exact": m.digits is None, "reference": m.method, "stationary": m.stationary,
        "partner": getattr(m, "partner", None), "functions": m.k, "orbital_count": m.kr, "classes": [len(space) for space in classes(m.kr, m.n)],
        "overlap": triangle(m.overlap), "one_electron": triangle(m.h),
        "repulsion": [[*key, number(y)] for key, y in sorted(m.unique.items()) if y],
        "overlap_modes": {"cutoff": number(m.cutoff)} | modes, "common_orbitals": by_column(m.common), "spins": spins,
        "energies": {"reference": number(r.reference), "singles": number(r.singles), "doubles": number(r.doubles),
                     "residual_correction": number(x.shift), "corrected": number(r.reference + r.singles + r.doubles + x.shift)},
        "response": {
            "conditions": plain(x.conditions), "right_hand_side": plain(x.y), "matrix": plain(low_triangle(x.matrix)), "solution": plain(x.z),
            "negative_eigenvalues": x.negative, "smallest_eigenvalue": None if x.smallest is None else number(x.smallest),
            "inverse_norm": number(x.inverse_norm), "vectors": vectors,
            "products": [plain(sum(a * v for a, v in zip(row, vector)) for row in x.matrix) for vector in vectors],
            "missing_symmetry": number(missing_symmetry(m, x, vectors))},
        "energy_weighted": plain(low_triangle(x.omega)), "truncation": by_column(x.truncation),
        "scales": scale and scales_record(m, scale),
    }


def text_of(models):
    return layout({"format": FORMAT, "version": VERSION, "digits": DIGITS, "repeated_digits": REPEATED,
                   "generator": "tools/reference/mp2-gradient-oracle.py", "models": models}) + "\n"


# ---- reading and checking a file ----------------------------------------------------------------------
def read_model(name, data):
    """The model of this name, built again, with the results of its record. Of the inputs only what an iteration
    gives is read; the others are compared when the record is written again."""
    m = make(all_models()[name])
    cast, spins, response = F if m.digits is None else (lambda text: real(F(text))), data["spins"], data["response"]
    require(len(spins) == 2, f"{name}: the spins")

    def matrix(a, rows, width):
        require([len(column) for column in a] == [rows] * width, f"{name}: the shape of a matrix")
        return flip([[cast(y) for y in column] for column in a]) if a else [[] for _ in range(rows)]

    def symmetric(a, n):
        require(len(a) == n * (n + 1) // 2, f"{name}: the length of a triangle")
        values, out = iter(a), zeros(n, n)
        for p in range(n):
            for q in range(p + 1):
                out[p][q] = out[q][p] = cast(next(values))
        return out

    if m.digits:
        modes = data["overlap_modes"]
        m.modes = {w: ([cast(y) for y in modes[w]["values"]], matrix(modes[w]["vectors"], m.k, len(modes[w]["values"]))) for w in ("kept", "dropped")}
        size = len(m.modes["kept"][0])
        m.orbitals, m.common = [matrix(s["orbitals"], m.k, size) for s in spins], matrix(data["common_orbitals"], m.k, size)
        m.levels = [[cast(y) for y in s["levels"]] for s in spins]
        require([len(level) for level in m.levels] == [size] * 2, f"{name}: the number of levels")
    r = Results.__new__(Results)
    r.correction, r.theta = [symmetric(s["correction"], m.kr) for s in spins], [matrix(s["theta"], m.k, m.kr) for s in spins]
    r.reference, r.singles, r.doubles = (cast(data["energies"][w]) for w in ("reference", "singles", "doubles"))
    x = Response()
    for n, s in zip(m.n, spins):
        require([len(row) for row in s["coupling"]] == [m.kr - n] * n, f"{name}: the shape of the coupling")
        x.core.append({(p, i): cast(y) for p, i, y in s["core_multipliers"]})
        x.coupling.append([[cast(y) for y in row] for row in s["coupling"]])
        for member, size in (("density", m.k), ("fock", m.k), ("projected", m.kr), ("relaxed", m.k)):
            getattr(x, member).append(symmetric(s[member], size))
    x.conditions, x.y, x.z = ([cast(y) for y in response[w]] for w in ("conditions", "right_hand_side", "solution"))
    x.matrix = symmetric(response["matrix"], len(x.y))
    require(len(x.conditions) == len(x.y) == len(x.z) == len(pairs(m.kr, m.n)), f"{name}: the number of unknowns")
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
    limit = 0 if m.digits is None else mpf(10) ** (20 - DIGITS)
    repeat = Results(m, General(m))
    r.amplitudes = repeat.amplitudes
    found = record(m, r, x, None) | {"scales": data["scales"]}
    # numbers that are formed from rounded ones may differ in the last places in a numerical model
    for spin, old in zip(found["spins"], data["spins"]):
        rounded(m, spin, old, "rotation")
    rounded(m, found["energies"], data["energies"], "corrected")
    for member in ("products", "missing_symmetry"):
        rounded(m, found["response"], data["response"], member)
    require(layout(found) == layout(data), f"{name}: the inputs or the form of the record")
    check_scales(m, r, x, data["scales"])
    second_derivation(m, r, x, data["scales"])
    metric, one = (m.overlap if limit == 0 else reals(m.overlap)), unit(m.kr)

    def small(a, what):
        require(peak(a) <= limit, f"{name}: {what}")

    for c in (m.common, *m.orbitals):
        small(combine(times(flip(c), metric, c), one, 1, -1), "orthonormal orbitals")
        if m.modes["dropped"][0]:
            small(times(flip(m.modes["dropped"][1]), c), "orbitals outside the kept modes")
    for n, c in zip(m.n, m.orbitals):
        small(combine(density(m.common, n), density(c, n), 1, -1), "the occupied spaces of the common orbitals")
    values = m.modes["kept"][0] + m.modes["dropped"][0]
    vectors = [a + b for a, b in zip(m.modes["kept"][1], m.modes["dropped"][1])]
    require(len(values) == m.k and all((real(y) >= real(m.cutoff)) == (p < m.kr) for p, y in enumerate(values)), f"{name}: the kept modes")
    small(combine(times(flip(vectors), vectors), unit(m.k), 1, -1), "orthonormal modes")
    small(combine(times(metric, vectors), [[y * v for y, v in zip(row, values)] for row in vectors], 1, -1), "the modes of the overlap")
    r.structure(m)
    relations(m, r, limit)
    agree(m, r, repeat, DIGITS - 20)
    other = Turned(m, r).out
    x.asymmetry = other.asymmetry if limit else asymmetry(m, r, x)  # not written
    same(m, x, other, DIGITS - 20)
    conditions(m, r, x, limit)
    purpose(m, r, x)


MARGIN = 1e-10, 1e-13  # of a scale, and of the largest one of its list; binary64 is off by less than 10^-15 of both


def doubtful(block):
    """Whether six digits of a scale in binary64 may differ from those with 200 digits: the seventh digit and those after
    it are about 5, as for an exact tie, or something is left of numbers that cancel. Nothing of a file is looked at."""
    for values in block.values() if isinstance(block, dict) else [block]:
        values = [float(y) for y in values or ()]
        top = max(values, default=0.0)
        for y in values:
            near = MARGIN[0] * y + MARGIN[1] * top
            if y and (y - near <= 1e-30 or f"{y - near:.5e}" != f"{y + near:.5e}"):
                return True
    return False


def check_scales(m, r, x, written):
    """The scales formed again are the same text. They are formed in binary64, and with 200 digits for a block in which
    that can decide a digit. The text of the file has no part in this choice: a file with the digits of binary64 would
    otherwise be accepted where they are wrong."""
    vectors = test_vectors(m)
    found = scales(m, r, x, vectors, float)
    again = [name for name, block in found.items() if block and doubtful(block)]
    if again:
        exact = scales(m, r, x, vectors, real, again)
        found |= {name: exact[name] for name in again}
    require(layout(scales_record(m, found)) == layout(written), f"{m.name}: a scale")


TIES = {"rohf-two-dropped"}  # where binary64 rounds a sixth digit to the other side


def ties(m, r, x, written):
    """check_scales accepts what was generated and refuses the digits of binary64 where they are others."""
    check_scales(m, r, x, written)
    fast = scales_record(m, scales(m, r, x, test_vectors(m), float))
    require((layout(fast) != layout(written)) == (m.name in TIES), f"{m.name}: whether binary64 gives other digits of the scales")
    if m.name in TIES:
        try:
            check_scales(m, r, x, fast)
        except Fault:
            return
        raise Fault(f"{m.name}: the check accepts the digits of binary64")


def asymmetry(m, r, x):
    """X - X^T of an exact model in fractions, from the equations of the formulation."""
    way = plain_formulas(m, r, x, lambda a: a, lambda y: y)
    way.multipliers(difference(way))
    way.weights(x.z)
    return way.asymmetry


def rounded(m, one, two, member):
    """Whether a member is the same, in a numerical model up to its last 20 digits; then `one` takes the text of the file."""
    def near(a, b):
        require(type(a) is type(b) and type(a) in (str, list), f"{m.name}: the form of {member}")
        if isinstance(a, list):
            require(len(a) == len(b), f"{m.name}: the shape of {member}")
            for pair in zip(a, b):
                near(*pair)
        else:
            close = m.digits and abs(real(F(a)) - real(F(b))) <= mpf(10) ** (20 - DIGITS) and b == number(real(F(b)))
            require(a == b or close, f"{m.name}: {member}")

    near(one[member], two[member])
    one[member] = two[member]


def check_model(name, data):
    try:
        check_numbers(name, data)
    except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError, AttributeError, StopIteration) as error:
        raise Fault(f"{name}: a malformed model: {error!r}") from error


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
        # the largest models first, so that none of them is left alone at the end
        size = {name: len(x["repulsion"]) if isinstance(x.get("repulsion"), list) else 0 for name, x in zip(names, data["models"])}
        tasks = sorted(zip(names, data["models"]), key=lambda task: -size[task[0]])
        waiting = {name: pool.submit(check_model, name, x) for name, x in tasks}
        for name in names:
            waiting[name].result()
    print(f"mp2-gradient-oracle: {len(names)} models of the ROHF response hold")


# ---- differences of energies: experiments of their own, no fixture ----------------------------------------
STEP, CURVE = F(1, 10**8), F(1, 10**10)


def exponential(kappa):
    term = whole = reals(unit(len(kappa)))
    for n in range(1, 60):
        term = [[y / n for y in row] for row in times(term, kappa)]
        whole = combine(whole, term)
    return whole


def run_curvature(name):
    """Half of the second differences of the energy for C exp(kappa), fixed operators included, against A. 40 digits,
    step 10^-10, formula of second order."""
    precision(40)
    m = make((exact_models() | scf_models())[name])
    if m.digits:
        iterate(m, 40)
    x = Turned(m, Results(m, General(m))).out
    order, c, h, g, side = pairs(m.kr, m.n), reals(m.common), reals(m.h), full(m.unique, m.k, real), times(reals(m.overlap), reals(m.common))
    check = [times(flip(c), f, c) for f in x.fock]
    extra = [times(side, combine(a, b, 1, -1), flip(side)) for a, b in zip(x.projected, check)]
    trace = lambda a, b: sum((p * q for rows in zip(a, b) for p, q in zip(*rows)), mpf(0))

    def energy(steps, operators):
        kappa = zeros(m.kr, m.kr)
        for (r, p), y in steps:
            kappa[r][p] += y * real(CURVE)
            kappa[p][r] -= y * real(CURVE)
        ds = [density(times(c, exponential(kappa)), n) for n in m.n]
        total = sum(trace(d, combine(h, f)) / 2 for d, f in zip(ds, focks(h, g, ds)))
        return total + (sum(trace(d, v) for d, v in zip(ds, extra)) if operators else 0)

    def matrix(operators):
        base, out = energy((), operators), zeros(len(order), len(order))
        for a, one in enumerate(order):
            out[a][a] = (energy([(one, 1)], operators) + energy([(one, -1)], operators) - 2 * base) / (2 * real(CURVE) ** 2)
            for b, two in enumerate(order[:a]):
                values = [i * j * energy([(one, i), (two, j)], operators) for i in (1, -1) for j in (1, -1)]
                out[a][b] = out[b][a] = sum(values) / (8 * real(CURVE) ** 2)
        return out

    error = peak(combine(matrix(True), x.matrix, 1, -1))
    require(error <= mpf(10) ** -17, f"{name}: the second differences, {float(error):.1e}")
    text = f"{name}: A against second differences, error {float(error):.1e} hartree"
    if not m.stationary and all(len(space) for space in classes(m.kr, m.n)):
        plain = peak(combine(matrix(False), x.matrix, 1, -1))
        require(plain > mpf(10) ** -3, f"{name}: the energy alone has the same second derivatives")
        text += f"; without the fixed operators {float(plain):.1e}"
    return text


def run_derivative(name, direction):
    """RSP-EQ-009 against differences of energies with orbitals optimized again, as in part B. 40 digits."""
    precision(40)
    m, numbers = make(scf_models()[name]), Numbers(f"difference/{name}/{direction}")

    def random(size):
        out = zeros(m.k, m.k)
        for p in range(m.k):
            for q in range(p + 1):
                out[p][q] = out[q][p] = numbers.part(size, 8)
        return out

    change, values = (random(2), random(8), {key: numbers.part(4, 8) for key in m.unique}), {}
    for step in (-2, -1, 0, 1, 2):
        point = moved_model(m, change, step * STEP)
        iterate(point, 40)
        r = Results(point, General(point))
        values[step] = r.reference + r.singles + r.doubles
        if step == 0:
            x, doubles = Turned(point, r).out, copy.copy(r)
            doubles.amplitudes = {key: y for key, y in r.amplitudes.items() if len(key[0]) == 2}  # the singles are in D
            slope = derivative(point, doubles, x, change)
    error = abs((8 * (values[1] - values[-1]) - (values[2] - values[-2])) / (12 * real(STEP)) - slope)
    require(error <= mpf(10) ** -26, f"{name}, direction {direction}: the derivative, {float(error):.1e}")
    return f"{name}, direction {direction}: derivative {mpmath.nstr(slope, 12)}, error {float(error):.1e} hartree"


def turned_points(m, name):
    """The model with its common orbitals turned by exp(-theta kappa) for three angles, semicanonical orbitals made
    again; the frozen ones are the lowest."""
    numbers = Numbers(f"order/{name}")
    kappa = {pair: numbers.part(6, 4) for pair in pairs(m.kr, m.n)}
    for power in (60, 61, 62):
        k = zeros(m.kr, m.kr)
        for (r, p), y in kappa.items():
            k[r][p], k[p][r] = -real(y) * mpf(2) ** -power, real(y) * mpf(2) ** -power
        c, point = times(reals(m.common), exponential(k)), copy.copy(m)
        point.stationary, point.frozen = False, [list(range(len(frozen))) for frozen in m.frozen]
        finish(point, [([mpf(0)] * m.kr, c)] * 2, focks(reals(m.h), full(m.unique, m.k, real), [density(c, n) for n in m.n]))
        yield point


def ratios(values):
    return [a / b for a, b in zip(values, values[1:])]


def near_ratios(found, wanted, what):
    require(all(abs(y - wanted) <= mpf("0.01") for y in found), f"{what}: the order, {', '.join(mpmath.nstr(y, 8) for y in found)}")
    return ", ".join(mpmath.nstr(y, 8) for y in found)


def run_order(name):
    """RSP-EQ-119: the error of the energy is of first order in theta, that of the corrected one of second order."""
    precision(DIGITS)
    m = make((exact_models() | scf_models())[name])
    if m.digits:
        iterate(m, DIGITS)
    r = Results(m, General(m))
    best, raw, corrected = r.reference + r.singles + r.doubles, [], []
    for point in turned_points(m, name):
        q = Results(point, General(point))
        raw.append(q.reference + q.singles + q.doubles - best)
        corrected.append(raw[-1] + Turned(point, q).out.shift)
    return f"{name}: ratios {near_ratios(ratios(raw), 2, name)} for the raw and {near_ratios(ratios(corrected), 4, name)} for the corrected energy"


def run_closed(name):
    """RSP-EQ-120 and the text below it: a closed shell turned out of its stationary point. The largest element of D
    over functions: ROHF minus RHF is of first order, ROHF minus the same without the singles of second."""
    precision(DIGITS)
    m = make(exact_models()[name])
    first, second, at = [], [], None
    for point in turned_points(m, name):
        r = Results(point, General(point))
        d = combine(*Turned(point, r).out.relaxed)
        closed = copy.copy(point)
        closed.method = "rhf"
        closed.orbitals, closed.levels = [point.orbitals[0]] * 2, [point.levels[0]] * 2
        bare = Results(closed, General(closed))
        one = combine(d, unrestricted.Rotated(closed, bare).out.relaxed[0], 1, -1)
        two = combine(d, combine(*Turned(point, bare).out.relaxed), 1, -1)
        if at is None:
            at = [max(itertools.product(range(m.k), repeat=2), key=lambda x: abs(a[x[0]][x[1]])) for a in (one, two)]
        for out, a, (p, q) in zip((first, second), (one, two), at):
            out.append(a[p][q])
    return f"{name}: ratios {near_ratios(ratios(first), 2, name)} for D against RHF and {near_ratios(ratios(second), 4, name)} for the singles in D"


def difference_models():
    """The models with at least one experiment: without unknowns there is no matrix, energy or density to turn."""
    return [name for name in (*exact_models(), *scf_models()) if name != "rohf-closed-no-virtual"]


def differences(jobs, only=None):
    """Every experiment is a task of its own."""
    chosen = lambda names: [name for name in names if not only or name in only]
    tasks = [(run_derivative, name, d) for name in chosen(scf_models()) for d in (1, 2)]
    tasks += [(run_order, name) for name in chosen(("rohf-4-2-core", *scf_models()))] + [(run_closed, name) for name in chosen(CLOSED)]
    tasks += [(run_curvature, name) for name in chosen(difference_models())]
    with ProcessPoolExecutor(jobs) as pool:
        for future in [pool.submit(*task) for task in tasks]:
            print(future.result(), flush=True)
