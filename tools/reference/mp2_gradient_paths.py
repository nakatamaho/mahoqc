"""Part E of the independent verifier, mp2-gradient-oracle.py: frozen and active orbitals carried along a path.

docs/verification/mp2-gradients.md, "Independent verifier, part E"; quantities of
docs/formulation/gradients/correlated-paths.md. Written before the production code of this part. It imports nothing
from MahoQC but the verifiers of parts A, B and B2 beside it. Two ways to every result of a model:

  newton     the path of the plan. Z = X^T S C_0 over the retained orthonormal coordinates; its polar factor by
             Newton's iteration Z -> Z [1 + (Z^T Z)^-1] / 2 until it stands; X times the factor. Singular values by
             plane rotations of the columns of the matrix itself: no product M^T M is diagonalized.
  functions  PTH-EQ-001 as it stands, over the functions: Pi_S from the DROPPED modes, (Y^T S Y)^(-1/2) from
             eigenvectors. Singular values as eigenvalues of the symmetric matrix ((0, M), (M^T, 0)).

These are two ways to the polar factor and the singular values. They share S, the orbitals, the lists of frozen columns,
the matrix products, the cut into blocks and the decisions. The singular values of the whole overlap and of the cross
blocks are confirmed by counting, from the signs of an elimination, how many lie above and below. The carried sets T are
tested for what defines the polar factor of Y alone: orthonormal in S, inside the retained space, T^T S Y symmetric and
positive definite, Y = T (T^T S Y). In the models marked `known` the factor was chosen first, in fractions, and Z made
from it.

The path of ROHF with singles alone: four hydrogens on a line with one s function each, charge 1, a doublet, one frozen
orbital of each spin, one dropped mode, two geometries. Its integrals come from the product of two functions and the
Boys function, function `integrals`, and once more from normalized clouds of charge, class Clouds, which starts from the
exponent, charges and positions as they are written and derives every argument and factor again. The iteration is that of
part A; singles from linear equations in turned orbitals and by division; the response in both ways of part B2.

Further checks of a run, exit status 1 if one fails: charge, multiplicity and the turned orbitals from what is written; the
scales of the path a second time; exact metrics and frames; the retained modes against the cutoff; the
bounds of PTH-EQ-002 and PTH-EQ-003, with equality for equal spaces; pairs of models with the same sets in other orbitals;
the purpose of each model; a calculation with 24 and 53 bits in the order of a program against the budgets; which wrong
readings of the definitions each model sees, class Readings, against the list SEEN; a repetition with 280 digits; the
record read again from its text. --check does all of this but the iteration, the repetition and the few bits, and
requires the same text of every record.
--model NAME makes one model; path-rohf-singles, whose sets are the solutions of the path, makes the path too, and without
it `path` is null.

Format of modules/scf_gradient/tests/data/orbital-sets.json. JSON by the profile of docs/design/input-output-schema.md; no
input or output of a program. Names, null, true, false; counts, column numbers from 0 and labels are JSON integers; every other
number is a string, a fraction `p/q` or a decimal. Inputs are exact as they are written, in fractions or, where a root or
an iteration is behind them, with 200 significant digits. Results are calculated from the written inputs with 240 digits and
rounded to 200, zeros at the end left out; what is below 10^-190 is `0`. Scale members have six digits. A matrix is a list of
COLUMNS, a TRIANGLE one list a_00, a_10, a_11, a_20, ... Overlaps are without unit, energies in hartree, lengths in bohr.

  format, version, digits, working_digits, repeated_digits, generator
  models[]:            a model that loses a rank has its inputs, the smallest eigenvalue 0 of each spin that loses it and
                       `expected`. Every other result is null, also for a spin that keeps its rank
    name, note, reference (rhf, uhf, rohf), functions (K), orbital_count (K_r), cutoff
    known              whether the carried sets of the first entry of `spins` were chosen before the model
    same_sets          the model with the same sets in other orbitals, or null: equal mixing, c, own and gram
    old, new           the two geometries. new is what the program works with; old serves C_0^T S_0 C_0 = 1
      overlap          TRIANGLE, S_0 or S over the functions
      frame            K_r columns X with X^T S X = 1, inside the space of the eigenvectors of S at or above the cutoff. For
                       `new` these are the eigenvectors divided by the roots of their eigenvalues. Pi_S = X X^T S
      kept             smallest and largest kept eigenvalue of S; cond_r is their quotient. Six digits
      dropped          the largest dropped one, or null. Six digits
      common_orbitals  ROHF: the closed, then the open common orbitals, n_alpha columns; null otherwise
    spins[]            one entry `both` for RHF, otherwise `alpha`, `beta`
      occupied         number of occupied orbitals n
      old, new         frozen: ascending column numbers, not always the first ones; orbitals: n columns, for ROHF semicanonical
                       orbitals. `new` is null in a model that loses a rank: the program stops before the SCF
      gram             smallest and largest eigenvalue of Y^T S Y = Z^T Z; null without electrons. In a spin that loses its
                       rank 0 and null
      lost             whether the rank of Y is lost
                       In a model that loses a rank and for a spin without electrons all members below are null
      carried          frozen, active: the columns of F~ and A~, in the order of the old frozen and of the old active column
                       numbers. One of the lists is empty without a cut: then the whole set is carried
      cross            null without a cut; frozen_active: F^T S A~, a column for each active orbital; active_frozen: A^T S F~,
                       a column for each frozen one
      cross_norms      null without a cut; the largest singular value of each block
      mixing, mixing_squared         mu, the larger one, and its square; null without a cut
      overlap, overlap_squared       c, the smallest singular value of (F A)^T S (F~ A~), and its square
      own              null without a cut; frozen, active: smallest singular value of F^T S F~ and of A^T S A~
      exchanged        mu > 1/sqrt 2; null without a cut
      scale            64 K cond(Y^T S Y) cond_r, six digits
    continuity_squared the smaller overlap_squared of the spins with electrons; null for a lost rank
    expected           error: `rank` (before the SCF), `exchange` or null; spin: of the exchange, the first one above the limit,
                       alpha before beta, `alpha` for RHF; lost_overlap: whether c < 1/sqrt 2. null after a lost rank
  path:
    name, note, charge, multiplicity, charges (of the nuclei), exponent, cutoff, occupied, frozen_count
    sets               name of the record in models: `old` is the solution at the first point, `new` that at the second
    turns              [p, q, t], one after the other: t = tan(x/2), column p becomes cos x p - sin x q, q becomes sin x p + cos x q
    points[]           two geometries:
      positions        z of the nuclei on one axis; each has one normalized s function
      overlap, one_electron          TRIANGLES
      repulsion        [p, q, r, s, x], p >= q, r >= s, (p, q) >= (r, s)
      nuclear_repulsion              a fraction
      modes            kept, dropped: values and vectors of S, orthonormal without S
      determinants[]   `stationary`: the ROHF solution; `turned`: its common orbitals after `turns`, a residual by hand
        common_orbitals              closed, open, virtual column
        spins[]        occupied, frozen, levels, orbitals (semicanonical), coupling: f_ia, a list for each occupied i with
                       one number for each virtual a, so NOT by columns
        singles        [i, a, t] of alpha; beta has none, and there are no doubles
        terms          [r, p, z, g, 2 z g] over the common orbitals: closed-virtual, open-virtual, closed-open
        energies       one_electron, two_electron, nuclear, singles, same_spin, opposite_spin, raw (their sum), correction 2 sum z g,
                       corrected, term_magnitudes sum |2 z g|, energy_scale S: sum of the magnitudes of the six and term_magnitudes
        scales         six digits, for the budgets below
          binary32, wider     for e = 2^-23, and for e = 2^-52 and every smaller e, in units of e: one_electron, two_electron, singles,
                              correction with z held fixed, right_hand_side (largest one of y), matrix_norm
          solution, inverse_norm     the factor w of an error of z in the correction, and N_A

Budgets, "Budgets of part E". For mixing_squared and overlap_squared of each spin: e times `scale`, absolute, without any
other term; e = 2^-23, 2^-52 ... the spacing at one. For the smaller one of the spins: the larger scale of the two. A null is a null on
both sides, and no budget belongs to it. No row of the plan covers F~, A~, the blocks and the own overlaps: there is no scale for
them here. Lost rank: the smallest eigenvalue is exactly 0, so that the program refuses it in every type.
Path, "Budgets of the path": given are the numbers of the file up to `coupling`, each rounded once. With the scales x and
b(x) = e x: b for one_electron, two_electron, singles; e nuclear; b(correction) + w N_A [sigma + e (right_hand_side + matrix_norm
max |z^|)] for the correction and for term_magnitudes, sigma = max |y - A z^| of the run. Sums: the budgets of the addends
and 8 e energy_scale. The rules of the propagation are those of part B2; one_electron is sum tr(P h), two_electron sum tr(P G[P]) / 2
over the spins, P = c_occ c_occ^T from the semicanonical orbitals; singles 64 K (L/gamma) (|f| + 64 K e M) M / |e_i - e_a|.
"""

import functools
import itertools
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

import mp2_gradient_rohf as rohf
from mp2_gradient_densities import (
    DIGITS, NAMES, SPINS, Fault, General, Model, Numbers, Results, by_column, columns, combine, coulomb, density, eigen, exchange, finish, flip,
    focks, full, iterate, keys, layout, mpf, mpmath, number, overlap_modes, peak, precision, real, reals, require, solve, times, unit, zeros)
from mp2_gradient_response import TYPES, Given, Sizes, inertia, low_triangle, modes_of, rotated, six

VERSION = 1
FORMAT = "mahoqc-orbital-sets-reference"
WORKING, REPEATED = 240, 280


# ---- models ---------------------------------------------------------------------------------------
class Sets:
    """The input of one model, everything in fractions; a decimal of 200 digits is one too. For each spin the occupied
    orbitals of both geometries and the numbers of the frozen ones."""

    def __init__(self, name, method, note, n, **more):
        self.name, self.method, self.note, self.n = name, method, note, n
        self.known = False
        self.same = None
        self.__dict__.update(more)

    @property
    def k(self):
        return len(self.new_metric)

    @property
    def spins(self):
        return (0,) if self.method == "rhf" else SPINS

    def parts(self, s, when):
        """Frozen and active column numbers."""
        frozen = self.frozen[s][when]
        return list(frozen), [i for i in range(self.n[s]) if i not in frozen]

    def cut(self, s):
        return 0 < len(self.frozen[s][0]) < self.n[s]


def inverse(a):
    return flip([solve(a, column) for column in unit(len(a))])


def mixed(size, numbers, strength):
    """A matrix near the unit matrix without symmetry."""
    return [[F(int(p == q)) + numbers.part(strength, 16) for q in range(size)] for p in range(size)]


def stretched(orthogonal, n, numbers, strength):
    """Z of all old orbitals such that the first n of them have the polar factor `orthogonal` exactly: these columns times a
    symmetric positive matrix. The others are arbitrary."""
    size = len(orthogonal)
    block = mixed(size, numbers, strength)
    for p in range(n):
        for q in range(p):
            block[p][q] = block[q][p]
        for q in range(n, size):
            block[q][p] = F(0)
    return times(orthogonal, block)


def placed(size, order, planes, start=None):
    """Orthonormal columns: those of `start` in another order, then turned in planes."""
    start = start or [[F(x) for x in row] for row in unit(size)]
    return rotated(columns(start, order or range(size)), *planes)


def model(name, method, note, seed, n, frozen, old, new, kept, dropped=(), tilt=(), strength=4, known=True, common=((), ()), order=None,
          lost=None, angle=None, same=None, source=None):
    """Old retained orbitals C_0 = U_0 M^-1 Z over the functions, M = X^T S U_0, for a chosen Z, and the metric in which
    they are orthonormal. U_0 are eigenvectors of that metric's retained space, those of S turned by `tilt`.

    old, new: for each spin the order and the planes that make its orbitals from the frame, for ROHF from the common ones of
    `common`. known: Z is made from the polar factor of the first spin, or from other orbitals `source`
    of the same space. order: which modes of S are the old retained
    ones. lost: Z is given itself, by the coefficients of the old orbitals in U_0. angle: sin^2 of an additional turn
    of the first and the last occupied new orbital."""
    size, numbers = len(kept), Numbers(f"path/{seed}")
    k, values = size + len(dropped), [F(x) for x in (*kept, *dropped)]
    roots = [F(mpmath.libmp.isqrt(x.numerator), mpmath.libmp.isqrt(x.denominator)) for x in values]
    require(all(x * x == y for x, y in zip(roots, values)), "eigenvalues of S that are squares")
    modes = modes_of(k)
    metric = times(modes, [[y if p == q else F(0) for q in range(k)] for p, y in enumerate(values)], flip(modes))
    frame = [[x / r for x, r in zip(row, roots)] for row in columns(modes, range(size))]
    before = columns(rotated(modes, *tilt), order or range(k))
    base, gone = columns(before, range(size)), columns(before, range(size, k))
    link = times(flip(frame), metric, base)
    together = [placed(size, None, planes) for planes in common]
    own = [[placed(size, *old[s], together[0]) for s in SPINS], [placed(size, *new[s], together[1]) for s in SPINS]]
    if lost:
        inner = [[F(x) for x in row] for row in lost]
        known = False
    else:
        # Z of the frame: that of the first spin's orbitals, turned back
        first = placed(size, *source) if source else own[0][0]
        z = stretched(first, n[0], numbers, strength) if known else mixed(size, numbers, strength)
        inner = times(inverse(link), z, flip(first) if known else unit(size))
    inner_inverse = inverse(inner)
    before_metric = times(base, flip(inner_inverse), inner_inverse, flip(base))
    if gone[0]:
        before_metric = combine(before_metric, times(gone, [[F(1, 64) if p == q else F(0) for q in range(len(dropped))] for p in range(len(dropped))], flip(gone)))
    frame_old = times(base, inner)
    orbitals = []
    for s in SPINS:
        c1 = own[1][s]
        if angle is not None and s == 0:
            c1 = [list(row) for row in c1]
            x, y = mpmath.sqrt(real(1 - angle)), mpmath.sqrt(real(angle))
            for row in c1:
                a, b = real(row[0]), real(row[n[0] - 1])
                row[0], row[n[0] - 1] = x * a + y * b, -y * a + x * b
            c1 = [[F(number(x)) for x in row] for row in times(reals(frame), c1)]
        else:
            c1 = times(frame, c1)
        orbitals.append((columns(times(frame_old, own[0][s]), range(n[s])), None if lost else columns(c1, range(n[s]))))
    shared = None
    if method == "rohf":
        shared = columns(times(frame_old, together[0]), range(n[0])), columns(times(frame, together[1]), range(n[0]))
    return Sets(name, method, note, n, frozen=frozen, orbitals=orbitals, common=shared, old_metric=before_metric, new_metric=metric, old_frame=frame_old,
                frame=frame, dropped=columns(modes, range(size, k)), cutoff=F(1, 10) if dropped else F(1, 1024), known=known, same=same)


def all_models():
    """name -> arguments of `model`."""
    three, four = (1, F(9, 4), F(1, 4)), (1, F(9, 4), F(1, 4), F(16, 9))
    five = (*four, F(9, 16))
    drop, plain, one = (F(1, 25),), (None, ()), ((0,), (0,))
    out = []

    def add(*data, **more):
        out.append((data, more))

    # the table of the formulation: e1 frozen, e2 active, e3 virtual; three retained modes of four
    table = dict(kept=three, dropped=drop, tilt=((0, 3, 4), (1, 3, 24)))
    unchanged = (plain, plain)
    for name, note, after in (
            ("table-same", "unchanged sets", plain),
            ("table-exchange", "frozen and active exchanged, the whole space unchanged", ((1, 0, 2), ())),
            ("table-loss", "the active orbital goes to the virtual space, 3/5 e2 + 4/5 e3: no exchange", ((0, 1, 2), ((2, 1, 3),))),
            ("table-both", "e2 frozen, e3 active: only the block frozen-active sees the exchange", ((1, 2, 0), ())),
            ("one-sided-frozen", "e3 frozen, e1 active: only the block active-frozen sees the exchange", ((2, 0, 1), ()))):
        add(name, "rhf", note, 1, (2, 2), (one, one), unchanged, (after, after), **table)
    # both sides of the limit, 2 mu^2 = 1 +- 2^-9
    for name, note, angle in (("limit-above", "mu^2 = 1/2 + 2^-10", F(513, 1024)), ("limit-below", "mu^2 = 1/2 - 2^-10", F(511, 1024))):
        add(name, "rhf", note, 2, (2, 2), (one, one), unchanged, unchanged, three, strength=2, angle=angle)
    # one pair of sets in two choices of orbitals: frozen level of two equal ones, active orbitals turned, columns permuted
    sets = dict(kept=(*five, F(25, 16)), dropped=(), strength=5)
    before, after = ((0, 1, 2, 3, 4, 5), ()), ((0, 1, 2, 3, 4, 5), ((0, 2, 4), (1, 3, 24), (3, 4, 24)))
    add("sets", "rhf", "two frozen orbitals of one level, two active ones", 3, (4, 4), (((0, 1), (0, 1)),) * 2, (before,) * 2, (after,) * 2, **sets)
    back = ((3, 0, 2, 1, 4, 5), ((1, 3, 3), (0, 2, 24)))
    ahead = (after[0], (*after[1], (0, 1, 3), (2, 3, 4)))
    add("sets-turned", "rhf", "the sets of `sets`; frozen orbitals turned among themselves, the active ones too, other columns at the old geometry", 3,
        (4, 4), (((1, 3), (0, 1)),) * 2, (back,) * 2, (ahead,) * 2, same="sets", source=before, **sets)
    # UHF
    add("uhf-unequal-cores", "uhf", "(4,3), two frozen alpha and one frozen beta orbital, none the first columns, others at the new geometry", 5, (4, 3),
        (((1, 3), (0, 2)), ((2,), (1,))), (plain, (None, ((0, 3, 4), (1, 4, 24)))),
        (((1, 0, 3, 2, 4, 5), ((0, 1, 24), (2, 3, 4), (1, 4, 24))), ((0, 2, 1, 3, 4, 5), ((0, 3, 4), (1, 2, 24), (0, 4, 24)))), (*five, F(25, 16)), (),
        strength=5)
    add("uhf-one-sided", "uhf", "(4,4), two frozen each: alpha exchanged by the block frozen-active alone, beta by the block active-frozen alone", 6, (4, 4),
        (((0, 1), (0, 1)),) * 2, (plain, plain),
        ((None, ((0, 2, 3), (2, 4, 3), (1, 3, 24))), (None, ((0, 2, 3), (0, 4, 3), (1, 3, 24)))), (*five, F(25, 16)), (), strength=3)
    add("uhf-beta-exchanged", "uhf", "(3,2), one frozen each; beta alone is exchanged", 7, (3, 2), (((0,), (0,)), ((1,), (0,))),
        (plain, (None, ((0, 3, 4),))), ((None, ((0, 1, 24), (2, 3, 24))), (None, ((0, 3, 4), (0, 1, 24)))), five, (), strength=5)
    add("uhf-alpha-exchanged", "uhf", "(3,2), one frozen each; alpha alone is exchanged; a dropped mode", 8, (3, 2), (((2,), (0,)), ((0,), (0,))),
        (plain, (None, ((0, 3, 24), (1, 2, 4)))), ((None, ((0, 1, 4), (1, 2, 24))), (None, ((0, 3, 24), (1, 2, 4), (0, 1, 24)))), five, drop,
        tilt=((0, 5, 4), (2, 5, 24)), strength=5)
    add("uhf-both-exchanged", "uhf", "(2,2), different occupied spaces; both spins are exchanged", 9, (2, 2), (one, one), (plain, (None, ((0, 2, 4),))),
        (((1, 0, 2, 3), ((0, 1, 24),)), ((1, 0, 2, 3), ((1, 2, 4), (0, 3, 24)))), four, (), strength=3)
    add("uhf-beta-no-core", "uhf", "(3,2), one alpha orbital frozen and no beta orbital: no measure for beta, whose space alone is lost in part, c^2 < 1/2", 10, (3, 2),
        (((1,), (0,)), ((), ())), (plain, (None, ((0, 3, 24),))), ((None, ((0, 1, 3), (2, 3, 4))), (None, ((0, 3, 4), (1, 4, 3)))), five, (), strength=5)
    add("uhf-beta-all-frozen", "uhf", "(3,2), no alpha orbital is frozen and every beta orbital is: no measure at all", 11, (3, 2), (((), ()), ((0, 1), (0, 1))),
        (plain, (None, ((0, 3, 24),))), ((None, ((0, 1, 3), (2, 3, 24))), (None, ((0, 1, 4), (1, 4, 24)))), five, (), strength=5)
    add("uhf-no-beta", "uhf", "(3,0), one frozen, no beta electron, a dropped mode", 12, (3, 0), (((2,), (1,)), ((), ())), (plain, plain),
        (((0, 2, 1, 3), ((0, 1, 4), (1, 2, 24), (2, 3, 24))), plain), four, drop, tilt=((1, 4, 3),), strength=5)
    add("rhf-stretched", "rhf", "(3,3), one frozen; the largest condition number of Y^T S Y", 13, (3, 3), (((0,), (0,)),) * 2, (plain, plain),
        ((None, ((0, 1, 4), (0, 2, 24))),) * 2, four, (), strength=14)
    # ROHF: semicanonical orbitals of alpha mix closed and open ones, those of beta the closed ones
    add("rohf-one-open", "rohf", "(3,2), one open orbital, one frozen of each spin, not the first beta column", 14, (3, 2), (((0,), (1,)), ((1,), (0,))),
        ((None, ((0, 2, 24), (1, 2, 24), (0, 1, 24))), (None, ((0, 1, 24),))),
        (((1, 0, 2, 3, 4), ((0, 1, 24), (1, 2, 24))), ((1, 0, 2, 3, 4), ((0, 1, 24),))), five, (),
        strength=5, known=False, common=(((0, 2, 4),), ((1, 3, 24), (2, 3, 24))))
    add("rohf-two-open", "rohf", "(4,2), two open orbitals, two alpha and one beta orbital frozen, a dropped mode", 15, (4, 2),
        (((1, 2), (0, 2)), ((0,), (0,))), ((None, ((0, 3, 24), (0, 1, 24), (1, 2, 3))), (None, ((0, 1, 24),))),
        (((1, 3, 2, 0, 4), ((1, 3, 24), (1, 2, 4))), (None, ((0, 1, 24),))), five, drop, tilt=((0, 5, 4), (3, 5, 24)),
        strength=5, known=False, common=(((0, 3, 24),), ((0, 4, 24), (2, 4, 4))))
    add("rohf-alpha-exchanged", "rohf", "(3,2), one frozen each, alpha alone is exchanged", 16, (3, 2), (((0,), (0,)), ((0,), (0,))),
        ((None, ((1, 2, 24), (0, 2, 24), (0, 1, 24))), (None, ((0, 1, 3),))), (((1, 0, 2, 3, 4), ((0, 1, 3), (0, 2, 24))), (None, ((0, 1, 24),))),
        five, (), strength=5, known=False, common=(((0, 2, 24),), ((0, 3, 24), (1, 3, 24))))
    add("rohf-beta-exchanged", "rohf", "(3,2), one frozen each, beta alone is exchanged", 17, (3, 2), (((0,), (0,)), ((0,), (1,))),
        ((None, ((0, 1, 4), (0, 2, 24), (1, 2, 4))), (None, ((0, 1, 4),))), ((None, ((1, 2, 24), (0, 1, 24))), ((1, 0, 2, 3, 4), ((0, 1, 4),))),
        five, (), strength=5, known=False, common=(((0, 2, 24),), ((2, 4, 24), (1, 3, 4))))
    # the old retained space holds the mode that is dropped now: rank is lost
    outside = dict(order=(0, 1, 3, 2), kept=three, dropped=drop)
    add("lost-active", "rhf", "the old active orbital lies in the mode that is dropped at the new geometry", 18, (2, 2), (one, one), (plain, plain),
        (plain, plain), lost=((1, 0, 0), (F(1, 2), 0, 1), (F(1, 3), F(3, 2), F(1, 4))), **outside)
    add("lost-together", "uhf", "(2,2), beta alone: the projected frozen and active orbital are parallel, and neither is zero", 19, (2, 2), (one, one),
        (plain, ((0, 2, 1), ())), (plain, plain), lost=((1, F(1, 4), F(3, 4)), (F(1, 2), 1, F(3, 8)), (F(1, 2), F(-1, 3), -1)), **outside)
    return {data[0]: (data, more) for data, more in out}


def make(name):
    """A model. The working precision matters for the roots of two of them only, whose orbitals are rounded to 200 digits."""
    data, more = all_models()[name]
    kept = mpmath.mp.prec
    precision(WORKING)
    try:
        return model(*data, **more)
    finally:
        mpmath.mp.prec = kept


# ---- first way: Newton's iteration in the retained coordinates --------------------------------------
def polar(z):
    """The orthonormal polar factor of a matrix of full column rank."""
    small = mpf(2) ** (12 - mpmath.mp.prec)
    for _ in range(100):
        back = inverse(times(flip(z), z))
        new = [[x / 2 for x in row] for row in times(z, combine(reals(unit(len(back))), back))]
        change, z = peak(combine(new, z, 1, -1)), new
        if change <= small * (1 + peak(z)):
            return z
    raise Fault("Newton's iteration does not stand")


def singular(a):
    """The singular values, descending, by plane rotations that make the columns of the matrix orthogonal."""
    a = flip(a) if len(a) >= len(a[0]) else [list(row) for row in a]  # the vectors that are turned, the fewer ones
    small = mpf(2) ** (4 - mpmath.mp.prec)
    dot = lambda x, y: sum(p * q for p, q in zip(x, y))
    size = max(peak(a), mpf(0))
    for _ in range(200):
        done = True
        for p, q in itertools.combinations(range(len(a)), 2):
            x, y, z = dot(a[p], a[p]), dot(a[q], a[q]), dot(a[p], a[q])
            # a vector that is rounding alone has no direction
            if abs(z) <= small * mpmath.sqrt(x * y) or min(x, y) <= (small * size) ** 2:
                continue
            done = False
            ratio = (y - x) / (2 * z)
            t = (1 if ratio >= 0 else -1) / (abs(ratio) + mpmath.sqrt(ratio * ratio + 1))
            c = 1 / mpmath.sqrt(t * t + 1)
            a[p], a[q] = [c * (u - t * v) for u, v in zip(a[p], a[q])], [c * (t * u + v) for u, v in zip(a[p], a[q])]
        if done:
            return sorted((mpmath.sqrt(dot(x, x)) for x in a), reverse=True)
    raise Fault("the rotations of the columns do not converge")


def symmetric_values(a):
    """The same as eigenvalues of ((0, M), (M^T, 0)), of which these are the largest."""
    rows, width = len(a), len(a[0])
    whole = [[mpf(0)] * rows + list(row) for row in a] + [list(row) + [mpf(0)] * width for row in flip(a)]
    return eigen(whole)[0][::-1][: min(rows, width)]


def counted(a, values, what):
    """The number of singular values above and below each of them, at a small distance."""
    rows, width = len(a), len(a[0])
    whole = [[mpf(0)] * rows + list(row) for row in a] + [list(row) + [mpf(0)] * width for row in flip(a)]
    for x in values:
        far = mpf(10) ** (-190 if x > mpf(10) ** -20 else -90)
        for bound in (x - far, x + far):
            if bound > 0:
                above = rows + width - inertia(whole, bound)
                require(above == sum(y > bound for y in values), f"{what}: the number of singular values")


class Spin:
    """The results for one spin; None where the plan says none."""

    def __init__(self, m, s, functions=False, values=singular):
        cast = reals
        self.m, self.s, n = m, s, m.n[s]
        self.cut, self.lost = m.cut(s), False
        self.gram = self.frozen = self.active = self.cross = self.norms = self.mixing = self.overlap = self.own = self.old = None
        if not n:
            return
        frozen, active = m.parts(s, 0)
        self.sizes = len(frozen), len(active)
        metric, old = cast(m.new_metric), columns(cast(m.orbitals[s][0]), frozen + active)
        if functions:
            # Pi_S = 1 - U_d U_d^T, since X X^T S = U_r U_r^T
            gone = cast(m.dropped)
            self.old = combine(old, times(gone, flip(gone), old), 1, -1) if gone[0] else old
            found, vectors = eigen(times(flip(self.old), metric, self.old))
            self.gram = found[0], found[-1]
        else:
            frame = cast(m.frame)
            z = times(flip(frame), metric, old)
            self.old = times(frame, z)
            found = values(z)
            self.gram = found[-1] ** 2, found[0] ** 2
        self.lost = self.gram[0] <= mpf(10) ** -150
        if self.lost:
            return
        if functions:
            weights = [1 / mpmath.sqrt(x) for x in found]
            carried = times(self.old, [[x * w for x, w in zip(row, weights)] for row in vectors], flip(vectors))
        else:
            carried = times(frame, polar(z))
        self.finish(metric, carried, values)

    def finish(self, metric, carried, values):
        """Blocks and their singular values for the carried columns, frozen ones first."""
        m, s = self.m, self.s
        self.whole = carried
        count = len(m.frozen[s][0])
        self.frozen, self.active = columns(carried, range(count)), columns(carried, range(count, m.n[s]))
        if m.orbitals[s][1] is None:
            return
        frozen, active = m.parts(s, 1)
        require((len(frozen), len(active)) == self.sizes, f"{m.name}: the number of frozen orbitals changes")
        over = times(flip(columns(reals(m.orbitals[s][1]), frozen + active)), metric, carried)
        self.over = over
        self.overlap = values(over)[-1]
        if self.cut:
            top, low = over[:count], over[count:]
            self.cross = columns(top, range(count, m.n[s])), columns(low, range(count))
            self.norms = tuple(values(x)[0] for x in self.cross)
            self.mixing = max(self.norms)
            self.own = values(columns(top, range(count)))[-1], values(columns(low, range(count, m.n[s])))[-1]

    def numbers(self):
        """Every number with a label."""
        for what in ("mixing", "overlap"):
            yield what, getattr(self, what)
        for what in ("gram", "norms", "own"):
            for j, x in enumerate(getattr(self, what) or ()):
                yield f"{what} {j}", x
        for what in ("frozen", "active"):
            for p, row in enumerate(getattr(self, what) or ()):
                for q, x in enumerate(row):
                    yield f"{what} {p} {q}", x
        for j, block in enumerate(self.cross or ()):
            for p, row in enumerate(block):
                for q, x in enumerate(row):
                    yield f"cross {j} {p} {q}", x


def same(m, one, two, digits, what):
    for (label, x), (other, y) in zip(one.numbers(), two.numbers(), strict=True):
        require(label == other and (x is None) == (y is None) and (x is None or abs(x - y) <= mpf(10) ** -digits), f"{m.name}, {NAMES[one.s]}: {what}, {label}")


# ---- what must hold ---------------------------------------------------------------------------------
def kept_modes(m, metric):
    """The eigenvalues of a metric on both sides of the cutoff."""
    values = eigen(reals(metric))[0]
    kept = [x for x in values if x >= real(m.cutoff)]
    gone = [x for x in values if x < real(m.cutoff)]
    require(len(kept) == len(m.frame[0]), f"{m.name}: the number of retained modes")
    require(not gone or gone[-1] * 5 / 4 < real(m.cutoff) < kept[0] * 4 / 5, f"{m.name}: a mode near the cutoff")
    return kept, gone


def inputs(m, limit):
    """Orbitals and frames in their metrics, exactly or, with decimals, to 10^-198."""
    def small(a, what):
        require(peak(a) <= limit, f"{m.name}: {what}")

    cast = (lambda a: a) if limit == 0 else reals
    metrics = [cast(m.old_metric), cast(m.new_metric)]
    metric_of = lambda c, s: combine(times(flip(c), s, c), unit(len(c[0])), 1, -1)
    for when, (metric, frame) in enumerate(zip(metrics, (m.old_frame, m.frame))):
        require(all(metric[p][q] == metric[q][p] for p in range(m.k) for q in range(p)), f"{m.name}: a metric that is not symmetric")
        frame = cast(frame)
        small(metric_of(frame, metric), "an orthonormal frame")
        # X X^T S is symmetric only for a space of eigenvectors of S
        projector = times(frame, flip(frame), metric)
        small(combine(projector, flip(projector), 1, -1), "a frame outside the modes of the metric")
        for s in m.spins:
            c = m.orbitals[s][when]
            if m.n[s] and c:
                c = cast(c)
                small(metric_of(c, metric), "orthonormal orbitals")
                small(combine(times(projector, c), c, 1, -1), "orbitals outside the retained space")
                if m.common:
                    p, q = (density(x, m.n[s]) for x in (cast(m.common[when]), c))
                    small(combine(p, q, 1, -1), "the occupied space of the common orbitals")
        if m.common:
            small(metric_of(cast(m.common[when]), metric), "orthonormal common orbitals")
    gone = cast(m.dropped)
    if gone[0]:
        small(metric_of(gone, unit(m.k)), "orthonormal dropped modes")
        small(times(flip(gone), metrics[1], cast(m.frame)), "a dropped mode inside the frame")
        size = len(gone[0]) + len(m.frame[0])
        require(size == m.k, f"{m.name}: the number of modes")


def polar_conditions(m, x, limit):
    """What defines the polar factor T of Y: orthonormal, in the retained space, T^T S Y symmetric and positive definite, and
    Y = T (T^T S Y). Without the last one T could leave the span of Y."""
    metric = reals(m.new_metric)
    carried = [a + b for a, b in zip(x.frozen, x.active)]
    require(peak(combine(times(flip(carried), metric, carried), unit(m.n[x.s]), 1, -1)) <= limit, f"{m.name}: the carried orbitals are not orthonormal")
    if m.dropped[0]:
        require(peak(times(flip(reals(m.dropped)), carried)) <= limit, f"{m.name}: carried orbitals outside the retained space")
    frozen, active = m.parts(x.s, 0)
    old, gone = columns(reals(m.orbitals[x.s][0]), frozen + active), reals(m.dropped)
    product = times(flip(carried), metric, old)
    require(peak(combine(product, flip(product), 1, -1)) <= limit, f"{m.name}: the product with the projected orbitals is not symmetric")
    projected = combine(old, times(gone, flip(gone), old), 1, -1) if gone[0] else old
    require(peak(combine(times(carried, product), projected, 1, -1)) <= limit, f"{m.name}: the carried orbitals do not span the projected ones")
    require(inertia(product) == 0, f"{m.name}: the product with the projected orbitals is not positive")


def bounds(m, x):
    """PTH-EQ-002 and PTH-EQ-003, and equality for equal spaces."""
    if x.overlap is None:
        return
    near = mpf(10) ** -190
    require(-near <= x.overlap <= 1 + near, f"{m.name}: the range of c")
    if not x.cut:
        return
    c, mu = x.overlap**2, x.mixing**2
    require(-near <= mu <= 1 + near and x.own[0] ** 2 >= c - x.norms[1] ** 2 - near and x.own[1] ** 2 >= c - x.norms[0] ** 2 - near,
            f"{m.name}: PTH-EQ-003")
    if abs(x.overlap - 1) < near:
        for y in (*(a**2 for a in x.own), *(1 - a**2 for a in x.norms)):
            require(abs(y - (1 - mu)) < near, f"{m.name}: equal spaces")


def scale_of(m, x, kept):
    """64 K cond(Y^T S Y) cond_r, in units of e."""
    return 64 * m.k * (x.gram[1] / x.gram[0]) * (kept[-1] / kept[0])


# ---- wrong readings ------------------------------------------------------------------------------------
class Readings:
    """mu^2 and c^2 of one spin as a program with one fault finds them, None for a fault that does not exist there. In binary64:
    a control of the models and no result."""

    def __init__(self, m, s):
        self.m, self.s = m, s
        low = lambda a: [[float(real(x)) for x in row] for row in a]
        self.metric, self.old_metric, self.frame = low(m.new_metric), low(m.old_metric), low(m.frame)
        self.c = [low(c) for c in m.orbitals[s]]
        self.common = [low(c) for c in m.common] if m.common else None

    def root(self, y, metric):
        """Y (Y^T S Y)^(-1/2)."""
        if not y[0]:
            return y
        values, vectors = eigen(times(flip(y), metric, y))
        return times(y, [[x / v**0.5 for x, v in zip(row, values)] for row in vectors], flip(vectors))

    def blocks(self, y, counts):
        """Orthonormalized one group after the other, each without the span of those before."""
        done = None
        for first, last in zip((0, *counts), (*counts, len(y[0]))):
            part = columns(y, range(first, last))
            if done and part[0]:
                part = combine(part, times(done, flip(done), self.metric, part), 1, -1)
            part = self.root(part, self.metric)
            done = part if done is None else [a + b for a, b in zip(done, part)]
        return done

    def found(self, fault=None):
        m, s, n = self.m, self.s, self.m.n[self.s]
        lists = [m.parts(s, 0), m.parts(s, 1)]
        old, new = self.c
        metric, frame = self.metric, self.frame
        if fault == "first columns":
            count = len(lists[0][0])
            lists = [(list(range(count)), list(range(count, n)))] * 2
        if fault == "columns of the old geometry":
            lists[1] = lists[0]
        if fault == "cut of the other spin":
            other = m.frozen[1 - s]
            if m.method == "rhf" or any(j >= n for numbers in other for j in numbers):
                return None
            lists = [(list(numbers), [j for j in range(n) if j not in numbers]) for numbers in other]
        if fault == "common orbitals":
            if not self.common:
                return None
            old, new = (columns(c, range(n)) for c in self.common)
        count = len(lists[0][0])
        if not 0 < count < n:
            return None
        c0, c1 = columns(old, lists[0][0] + lists[0][1]), columns(new, lists[1][0] + lists[1][1])
        use = self.old_metric if fault == "old metric" else metric
        y = c0 if fault == "no projection" else times(frame, flip(frame), use, c0)
        if fault == "each set for itself":
            w = [a + b for a, b in zip(self.root(columns(y, range(count)), metric), self.root(columns(y, range(count, n)), metric))]
        elif fault == "frozen first":
            w = self.blocks(y, (count,))
        elif fault == "closed first":
            if m.method != "rohf" or s or m.n[1] in (0, n):
                return None
            w = self.blocks(y, (m.n[1],))
        elif fault == "one column after the other":
            w = self.blocks(y, tuple(range(1, n)))
        elif fault == "not orthonormalized":
            w = y
        elif fault == "unit metric":
            w = self.root(y, [[float(p == q) for q in range(m.k)] for p in range(m.k)])
        else:
            w = self.root(y, use)
        over = times(flip(c1), use, w)
        top, low = over[:count], over[count:]
        size = lambda a: float(singular([[mpf(x) for x in row] for row in a])[0]) if a and a[0] else 0.0
        least = lambda a: float(singular([[mpf(x) for x in row] for row in a])[-1])
        cross = columns(top, range(count, n)), columns(low, range(count))
        own = least(columns(top, range(count))), least(columns(low, range(count, n)))
        mu = max(size(a) for a in cross)
        c = least(over)
        if fault == "block frozen-active alone":
            mu = size(cross[0])
        elif fault == "block active-frozen alone":
            mu = size(cross[1])
        elif fault == "overlap of each set with itself":
            mu = max(0.0, 1 - min(own) ** 2) ** 0.5
        elif fault == "sum of squares":
            mu = max(sum(x * x for row in a for x in row) for a in cross) ** 0.5
        elif fault == "largest element":
            mu = max(peak(a) for a in cross)
        elif fault == "smallest singular value":
            mu = max(least(a) for a in cross)
        elif fault == "c of the sets":
            c = min(own)
        elif fault == "c from one element":
            c = min(abs(over[p][p]) for p in range(n))
        return mu * mu, c * c


# fault -> models of which at least one spin sees it by more than TIMES budgets of binary32
TIMES = 4
# the models with a cut and a full rank
CUT = {"table-same", "table-exchange", "table-loss", "table-both", "one-sided-frozen", "limit-above", "limit-below", "sets", "sets-turned",
       "uhf-unequal-cores", "uhf-one-sided", "uhf-beta-exchanged", "uhf-alpha-exchanged", "uhf-both-exchanged", "uhf-beta-no-core",
       "uhf-no-beta", "rhf-stretched", "rohf-one-open", "rohf-two-open", "rohf-alpha-exchanged", "rohf-beta-exchanged", "path-rohf-singles"}
SEEN = {
    "block frozen-active alone": {"one-sided-frozen", "uhf-unequal-cores", "uhf-one-sided", "uhf-beta-exchanged", "uhf-alpha-exchanged",
        "uhf-both-exchanged", "rohf-one-open", "rohf-two-open", "rohf-alpha-exchanged"},
    "block active-frozen alone": {"table-both", "uhf-one-sided", "rohf-one-open", "rohf-two-open", "rohf-alpha-exchanged",
        "rohf-beta-exchanged"},
    "overlap of each set with itself": CUT - {"table-same", "table-exchange", "table-both", "one-sided-frozen", "limit-above",
        "limit-below", "sets", "sets-turned", "uhf-beta-no-core", "rhf-stretched", "path-rohf-singles"},
    "each set for itself": CUT,
    "frozen first": CUT - {"path-rohf-singles"},
    "closed first": {"rohf-one-open", "rohf-two-open", "rohf-alpha-exchanged", "rohf-beta-exchanged"},
    "one column after the other": CUT - {"path-rohf-singles"},
    "not orthonormalized": CUT,
    "no projection": {"table-same", "table-exchange", "one-sided-frozen", "uhf-alpha-exchanged", "uhf-no-beta", "rohf-two-open"},
    "old metric": CUT,
    "unit metric": CUT - {"one-sided-frozen"},
    "first columns": {"sets-turned", "uhf-unequal-cores", "uhf-beta-exchanged", "uhf-alpha-exchanged", "uhf-beta-no-core", "uhf-no-beta",
        "rohf-one-open", "rohf-two-open", "rohf-beta-exchanged"},
    "columns of the old geometry": {"sets-turned", "uhf-unequal-cores", "uhf-beta-exchanged", "uhf-alpha-exchanged", "uhf-beta-no-core",
        "uhf-no-beta", "rohf-one-open", "rohf-two-open", "rohf-beta-exchanged"},
    "cut of the other spin": {"uhf-unequal-cores", "uhf-beta-exchanged", "uhf-alpha-exchanged", "rohf-one-open", "rohf-two-open",
        "rohf-beta-exchanged"},
    "common orbitals": {"rohf-one-open", "rohf-two-open", "rohf-alpha-exchanged", "rohf-beta-exchanged"},
    "sum of squares": {"sets", "sets-turned", "uhf-unequal-cores", "uhf-one-sided", "rohf-two-open"},
    "largest element": {"sets-turned", "uhf-alpha-exchanged", "uhf-no-beta", "rohf-one-open", "rohf-two-open", "rohf-alpha-exchanged",
        "rohf-beta-exchanged"},
    "smallest singular value": {"sets", "sets-turned", "uhf-unequal-cores", "uhf-one-sided", "rohf-two-open"},
    "c of the sets": CUT - {"table-same", "table-loss", "table-both", "one-sided-frozen", "uhf-beta-no-core", "path-rohf-singles"},
    "c from one element": CUT - {"table-same", "table-loss", "table-both", "one-sided-frozen", "uhf-beta-no-core", "path-rohf-singles"},
}


def readings(m, spins, kept):
    """fault -> the largest error of mu^2 and c^2 in budgets of binary32."""
    out = dict.fromkeys(SEEN, 0.0)
    for x in spins:
        if x.lost or not x.cut or x.overlap is None:
            continue
        tool, limit = Readings(m, x.s), float(scale_of(m, x, kept)) * 2.0**-23
        for fault in SEEN:
            wrong = tool.found(fault)
            if wrong:
                out[fault] = max(out[fault], *(float(abs(a - float(b) ** 2)) / limit for a, b in zip(wrong, (x.mixing, x.overlap))))
    return out


# ---- a calculation with few bits --------------------------------------------------------------------------
def trial(m, spins, kept, bits):
    """The order of a program with `bits` bits: inputs rounded once, the frame from the eigenvectors of S, the carried
    sets by PTH-EQ-001, mu^2 and c^2 from the eigenvalues of M^T M. Returns the largest share of a budget."""
    before, e, worst = mpmath.mp.prec, mpf(2) ** (1 - bits), 0.0
    for x in spins:
        if not m.n[x.s]:
            continue
        frozen, active = m.parts(x.s, 0)
        after = m.orbitals[x.s][1] and sum(m.parts(x.s, 1), [])
        count, n = len(frozen), m.n[x.s]
        exact = reals(m.new_metric), reals(columns(m.orbitals[x.s][0], frozen + active)), after and reals(columns(m.orbitals[x.s][1], after))
        try:
            mpmath.mp.prec = bits
            metric, old, new = ([[+y for y in row] for row in a] if a else None for a in exact)
            values, vectors = eigen(metric)
            chosen = [p for p, y in enumerate(values) if y >= real(m.cutoff)]
            frame = [[row[p] / mpmath.sqrt(values[p]) for p in chosen] for row in vectors]
            y = times(frame, times(flip(frame), times(metric, old)))
            found, vectors = eigen(times(flip(y), times(metric, y)))
            refused = found[0] <= 64 * e * max(1, found[-1])
            if not refused:
                carried = times(y, [[a / mpmath.sqrt(b) for a, b in zip(row, found)] for row in vectors], flip(vectors))
                over = times(flip(new), times(metric, carried)) if new else None
                square = lambda a: eigen(times(flip(a), a))[0]
                results = []
                if over:
                    results.append((square(over)[0], x.overlap**2))
                if over and x.cut:
                    blocks = columns(over[:count], range(count, n)), columns(over[count:], range(count))
                    results.append((max(square(a)[-1] for a in blocks), x.mixing**2))
        finally:
            mpmath.mp.prec = before
        require(refused == x.lost, f"{m.name}, {NAMES[x.s]}: the rank with {bits} bits")
        if not refused:
            for a, b in results:
                worst = max(worst, float(abs(a - b) / (e * scale_of(m, x, kept))))
    require(worst < 1, f"{m.name}: a calculation with {bits} bits misses a budget")
    return worst


# ---- the path of ROHF with singles alone ---------------------------------------------------------------------
CHAIN = {"name": "h4-cation-rohf", "note": "four hydrogens on a line, charge 1, a doublet, one s function each; alpha (2) has a cut, beta (1) "
         "is frozen as a whole; the only amplitude is one alpha single", "sets": "path-rohf-singles",
         "exponent": F(1, 20), "cutoff": F(1, 400), "charges": (1, 1, 1, 1), "n": (2, 1), "frozen": ((0,), (0,))}
PLACES = ((F(0), F(3, 2), F(21, 8), F(9, 2)), (F(0), F(3, 2), F(3), F(17, 4)))
TURNS = ((0, 1, F(1, 64)), (1, 2, F(-1, 48)), (0, 2, F(1, 96)))  # tangents of half the angles, common orbitals


def boys(t):
    """F_0 from its series with positive terms."""
    term = total = mpf(1)
    j = 0
    while term > total * mpf(2) ** (-mpmath.mp.prec - 8):
        j += 1
        term *= 2 * t / (2 * j + 1)
        total += term
    return mpmath.exp(-t) * total


def integrals(places):
    """S, h and the integrals of normalized s functions with one exponent at the given places on a line, from the product
    of two functions and the Boys function."""
    a, r, k = real(CHAIN["exponent"]), [real(x) for x in places], len(places)
    p, norm = 2 * a, (2 * a / mpmath.pi) ** (mpf(3) / 4)
    pair = lambda i, j: norm**2 * mpmath.exp(-a * (r[i] - r[j]) ** 2 / 2)
    s = [[pair(i, j) * (mpmath.pi / p) ** (mpf(3) / 2) for j in range(k)] for i in range(k)]
    h = zeros(k, k)
    for i, j in itertools.product(range(k), repeat=2):
        middle = (r[i] + r[j]) / 2
        h[i][j] = s[i][j] * a / 2 * (3 - a * (r[i] - r[j]) ** 2)
        h[i][j] -= sum(z * pair(i, j) * 2 * mpmath.pi / p * boys(p * (middle - c) ** 2) for z, c in zip(CHAIN["charges"], r))
    unique = {}
    for i, j, l, m in keys(k):
        between = (r[i] + r[j] - r[l] - r[m]) / 2
        unique[i, j, l, m] = pair(i, j) * pair(l, m) * 2 * mpmath.pi ** (mpf(5) / 2) / (p * p * mpmath.sqrt(2 * p)) * boys(a * between**2)
    return s, h, unique


class Clouds:
    """The same integrals from written numbers, with arguments and factors derived again. The square of a normalized s function
    exp(-a r^2) is a cloud of charge one with the variance v = 1/(4a) along each axis.

      Overlap     The function is exp(-r^2/4v). At +d/2 and -d/2 from their middle two of them have the exponent
                  -(2 r^2 + d^2/2)/4v: the cloud of variance v at the middle, times S(d) = exp(-d^2/8v), as S(0) = 1.
      Kinetic     -1/2 of the Laplacian of S(d) with respect to d, which shifts one function:
                  S (3/(4v) - d^2/(16 v^2)) / 2.
      Coulomb     Distances between points of two clouds are distributed like the points of one cloud whose variance V is
                  the sum of both. Its potential at the distance d is the charge inside d over d plus that of the shells outside,
                  erf(d/sqrt(2V))/d, and at its centre the mean of 1/r, sqrt(2/(pi V)). A nucleus has the variance 0."""

    def __init__(self, exponent, charges, places):
        self.v, self.charges, self.places = 1 / (4 * exponent), charges, places

    def overlap(self, i, j):
        return mpmath.exp(-((self.places[i] - self.places[j]) ** 2) / (8 * self.v))

    def middle(self, i, j):
        return (self.places[i] + self.places[j]) / 2

    @staticmethod
    def potential(d, variance):
        return mpmath.erf(abs(d) / mpmath.sqrt(2 * variance)) / abs(d) if d else mpmath.sqrt(2 / (mpmath.pi * variance))

    def one_electron(self, i, j):
        d = self.places[i] - self.places[j]
        kinetic = (3 / (4 * self.v) - d * d / (16 * self.v**2)) / 2
        return self.overlap(i, j) * (kinetic - sum(z * self.potential(self.middle(i, j) - c, self.v) for z, c in zip(self.charges, self.places)))

    def repulsion(self, i, j, l, m):
        return self.overlap(i, j) * self.overlap(l, m) * self.potential(self.middle(i, j) - self.middle(l, m), 2 * self.v)


def written(x):
    """The number that is written, as a fraction."""
    return F(number(x))


def fractions(a):
    return [[written(x) for x in row] for row in a]


class Point:
    """One geometry: integrals, modes, the solution and the turned determinant, all inputs rounded to 200 digits."""

    def __init__(self, places, digits=WORKING, common=None):
        s, h, unique = integrals(places)
        self.places = places
        self.nuclear = sum((F(z * w) / abs(a - b) for (z, a), (w, b) in itertools.combinations(zip(CHAIN["charges"], places), 2)), F(0))
        base = Model(CHAIN["name"], "rohf", CHAIN["note"], CHAIN["n"], CHAIN["frozen"], fractions(h), {key: written(x) for key, x in unique.items()},
                     fractions(s), cutoff=CHAIN["cutoff"], digits=DIGITS)
        if common is None:
            iterate(base, digits)
            self.residual = base.residual
        else:
            base.modes, base.common = overlap_modes(base), common
        base.modes = {w: ([written(x) for x in values], fractions(vectors)) for w, (values, vectors) in base.modes.items()}
        base.common = common or fractions(base.common)
        self.stationary = self.determinant(base, base.common, True)
        c = reals(base.common)
        for p, q, t in TURNS:
            x, y = real((1 - t * t) / (1 + t * t)), real(2 * t / (1 + t * t))
            for row in c:
                row[p], row[q] = x * row[p] - y * row[q], y * row[p] + x * row[q]
        self.turned = self.determinant(base, fractions(c), False)

    @staticmethod
    def determinant(base, common, stationary):
        m = Model(base.name, "rohf", base.note, base.n, base.frozen, base.h, base.unique, base.overlap, cutoff=base.cutoff, digits=DIGITS,
                  modes=base.modes, stationary=stationary)
        ds = [density(reals(common), n) for n in m.n]
        finish(m, [([], reals(common))] * 2, focks(reals(m.h), full(m.unique, m.k, real), ds))
        m.common, m.orbitals, m.levels = common, [fractions(c) for c in m.orbitals], [[written(x) for x in row] for row in m.levels]
        return m


def singles_by_division(m):
    """t = f_ia / (e_i - e_a) and E_S from the orbitals as they are: the third calculation of the singles."""
    c, out, energy = reals(m.orbitals[0]), {}, mpf(0)
    ds = [density(reals(m.orbitals[s]), m.n[s]) for s in SPINS]
    f = times(flip(c), focks(reals(m.h), full(m.unique, m.k, real), ds)[0], c)
    occupied, virtual = m.active(0)
    for i, a in itertools.product(occupied, virtual):
        out[i, a] = f[i][a] / (f[i][i] - f[a][a])
        energy += out[i, a] * f[i][a]
    return out, energy


class Energies:
    """Everything of one determinant of the path, in two ways."""

    def __init__(self, m, nuclear):
        limit = mpf(10) ** (20 - DIGITS)
        self.m, self.nuclear = m, nuclear
        near = lambda x, y, what: require(abs(x - y) <= limit * (1 + abs(x)), f"{m.name}: {what}")
        self.results = r = Results(m, General(m))
        one, two = rohf.Varied(m, r).out, rohf.Turned(m, r).out
        rohf.same(m, one, two, DIGITS - 20)
        self.response, self.other = one, two
        h, g = reals(m.h), full(m.unique, m.k, real)
        ds = [density(reals(m.common), n) for n in m.n]
        along = lambda a, b: sum(x * y for p, q in zip(a, b) for x, y in zip(p, q))
        total = combine(*ds)
        self.one, self.two = along(total, h), along(total, coulomb(g, total)) / 2 - sum(along(d, exchange(g, d)) for d in ds) / 2
        near(self.one + self.two, r.reference, "the reference energy")
        self.singles, energy = singles_by_division(m)
        near(energy, r.singles, "the energy of the singles")
        require(r.doubles == 0 and all(len(key[0]) == 1 for key in r.amplitudes), f"{m.name}: doubles")
        for (i, a), x in self.singles.items():
            near(x, r.amplitudes[(i,), (a,)], "a single")
        require(len(self.singles) == len(r.amplitudes) == 1, f"{m.name}: the singles")
        self.energy = energy
        self.terms = [(*pair, z, g_, 2 * z * g_) for pair, z, g_ in zip(rohf.pairs(m.kr, m.n), one.z, one.conditions)]
        self.correction, self.magnitudes = sum(x[-1] for x in self.terms), sum(abs(x[-1]) for x in self.terms)
        near(self.correction, one.shift, "the energy correction")
        if m.stationary:
            require(all(abs(x[3]) < limit for x in self.terms), f"{m.name}: the solution has a residual")
        else:
            signs = {x[-1] > 0 for x in self.terms}
            require(len(signs) == 2 and abs(self.correction) > mpf(10) ** -5, f"{m.name}: terms of both signs")

    @functools.cached_property
    def scales(self):
        """x of one_electron, two_electron and singles with numbers that carry their errors; read_path forms them again from the
        text. The others are those of part B2, compared here with its second derivation."""
        m, x, sizes = self.m, self.response, Sizes(self.m, real)
        whole = rohf.scales(m, self.results, x, rohf.test_vectors(m))
        self.whole, out = whole, {}
        for name, bits in TYPES.items():
            e = real(F(1, 2**bits))
            Given.rounding = 64 * m.k * e
            error = Given.rounding * sizes.big_m
            c = [[[Given(real(y), e * abs(real(y))) for y in row[:n]] for row in a] for a, n in zip(m.orbitals, m.n)]
            ds = [times(a, flip(a)) for a in c]
            field = focks(zeros(m.k, m.k), full(m.unique, m.k, lambda y: Given(real(y), error)), ds)
            along = lambda a, b: sum(p * q for rows in zip(a, b) for p, q in zip(*rows))
            h = [[Given(real(y), error) for y in row] for row in m.h]
            singles = sum((abs(real(x.coupling[0][i][a - m.n[0]])) + error) * sizes.big_m / abs(sizes.levels[0][i] - sizes.levels[0][a]) for i, a in self.singles)
            out[name] = {"one_electron": sum(along(d, h) for d in ds).d / e, "two_electron": sum(along(d, f) for d, f in zip(ds, field)).d / 2 / e,
                         "singles": 64 * m.k * sizes.big_l / sizes.gap * singles, "correction": whole[name]["shift"][0],
                         "right_hand_side": max(whole[name]["y"]), "matrix_norm": whole[name]["matrix"][0]}
        out |= {"solution": whole["solution"]["shift"][0], "inverse_norm": x.inverse_norm}
        near = lambda a, b: require(abs(float(a) - float(b)) <= 1e-9 * float(b) + 1e-30, f"{m.name}: the second derivation of the scales of the path")
        for name, e in (("binary32", 2.0**-23), ("wider", 2.0**-52)):
            again = rohf.second_scales(m, self.results, x, e)
            for key, y in (("correction", again["residual_correction"]), ("right_hand_side", max(again["right_hand_side"])), ("matrix_norm", again["matrix_norm"])):
                near(out[name][key], y / e)
        near(out["solution"], rohf.second_scales(m, self.results, x, 0.0)["residual_correction"])
        near(out["inverse_norm"], self.other.inverse_norm)
        return out

    def trial(self, bits):
        """The largest share of a budget of a calculation with `bits` bits: of part B2, of the energies and of their sums."""
        m, scale, kept = self.m, self.scales, mpmath.mp.prec
        share = rohf.trial(m, self.results, self.response, self.whole, bits)
        e, x = mpf(2) ** (1 - bits), scale["binary32" if bits == 24 else "wider"]
        try:
            mpmath.mp.prec = bits
            low = lambda a: [[+real(y) for y in row] for row in a]
            ds, h = [density(low(c), n) for c, n in zip(m.orbitals, m.n)], low(m.h)
            along = lambda a, b: sum(p * q for rows in zip(a, b) for p, q in zip(*rows))
            fs = focks(h, full(m.unique, m.k, real), ds)
            (i, a), = self.singles
            f = +self.response.coupling[0][i][a - m.n[0]]
            found = [sum(along(d, h) for d in ds), sum(along(d, combine(f_, h, 1, -1)) for d, f_ in zip(ds, fs)) / 2, real(self.nuclear),
                     f * f / (+real(m.levels[0][i]) - real(m.levels[0][a]))]
            terms = [2 * (+z * +g) for _, _, z, g, _ in self.terms]
            sums = [sum(found), sum(found) + sum(terms), sum(abs(y) for y in found) + sum(abs(y) for y in terms)]
        finally:
            mpmath.mp.prec = kept
        true = [self.one, self.two, real(self.nuclear), self.energy]
        limits = [e * y for y in (x["one_electron"], x["two_electron"], true[2], x["singles"])]
        whole = sum(abs(y) for y in true) + self.magnitudes
        # the terms are the exact ones, so that no error of z enters
        total, fixed = sum(limits) + 8 * e * whole, e * x["correction"]
        true += [sum(true), sum(true) + self.correction, whole]
        shares = [abs(a - b) / c for a, b, c in zip(found + sums, true, limits + [total, total + fixed, total + fixed], strict=True)]
        shares.pop(2)  # a given number: its rounding alone can be half of the budget
        require(max(shares) < 1, f"{m.name}: a calculation with {bits} bits misses a budget of the path")
        return max(share, float(max(shares)))

    def record(self):
        m, x = self.m, self.response
        raw = self.one + self.two + real(self.nuclear) + self.energy
        scale = abs(self.one) + abs(self.two) + real(self.nuclear) + abs(self.energy) + self.magnitudes
        return {
            "name": "stationary" if m.stationary else "turned", "common_orbitals": given_columns(m.common),
            "spins": [{"spin": NAMES[s], "occupied": m.n[s], "frozen": m.frozen[s], "levels": [given(y) for y in m.levels[s]],
                       "orbitals": given_columns(m.orbitals[s]), "coupling": [[number(y) for y in row] for row in x.coupling[s]]} for s in SPINS],
            "singles": [[i, a, number(y)] for (i, a), y in self.singles.items()],
            "terms": [[r, p, *(number(y) for y in rest)] for r, p, *rest in self.terms],
            "energies": {"one_electron": number(self.one), "two_electron": number(self.two), "nuclear": given(self.nuclear), "singles": number(self.energy),
                         "same_spin": "0", "opposite_spin": "0", "raw": number(raw), "correction": number(self.correction),
                         "corrected": number(raw + self.correction), "term_magnitudes": number(self.magnitudes), "energy_scale": number(scale)},
            "scales": {key: {name: six(z) for name, z in y.items()} if isinstance(y, dict) else six(y) for key, y in self.scales.items()}}


def path_sets(points):
    """The start sets of the first point at the second one, as a model like the others."""
    first, second = (p.stationary for p in points)
    x = [[[a / mpmath.sqrt(v) for a, v in zip(row, reals([m.modes["kept"][0]])[0])] for row in reals(m.modes["kept"][1])] for m in (first, second)]
    return Sets(CHAIN["sets"], "rohf", "the solutions of `path`: one frozen orbital of each spin; alpha has a cut, beta has none", CHAIN["n"],
                frozen=[(tuple(first.frozen[s]), tuple(second.frozen[s])) for s in SPINS],
                orbitals=[(columns(first.orbitals[s], range(CHAIN["n"][s])), columns(second.orbitals[s], range(CHAIN["n"][s]))) for s in SPINS],
                common=[columns(m.common, range(CHAIN["n"][0])) for m in (first, second)], old_metric=first.overlap, new_metric=second.overlap,
                old_frame=fractions(x[0]), frame=fractions(x[1]), dropped=second.modes["dropped"][1], cutoff=CHAIN["cutoff"])


# ---- the file ------------------------------------------------------------------------------------------------------
def given(x):
    """An input: a fraction, or a decimal if it was rounded to one."""
    return str(x) if x.denominator < 10**60 else number(real(x))


def given_columns(a):
    return [[given(x) for x in column] for column in flip(a)]


def optional(x):
    return None if x is None else number(x)


def spin_record(m, x, kept, failed):
    """failed: one of the spins loses its rank. Then there is an error and no result but the eigenvalue that shows it."""
    s = x.s
    if failed:
        x, lost = Spin.__new__(Spin), x.lost
        x.gram, x.lost = (mpf(0), None) if lost else None, lost
        x.frozen = x.active = x.cross = x.norms = x.mixing = x.overlap = x.own = None
    none = failed or not m.n[s]
    square = lambda y: None if y is None else number(y * y)
    pair = lambda names, values, write: None if values is None else {name: write(y) for name, y in zip(names, values)}
    sides, whole = ("frozen", "active"), ("frozen_active", "active_frozen")
    return {
        "spin": "both" if m.method == "rhf" else NAMES[s], "occupied": m.n[s],
        "old": {"frozen": list(m.frozen[s][0]), "orbitals": given_columns(m.orbitals[s][0]) if m.n[s] else []},
        "new": None if m.orbitals[s][1] is None else {"frozen": list(m.frozen[s][1]), "orbitals": given_columns(m.orbitals[s][1]) if m.n[s] else []},
        "gram": None if x.gram is None else {"smallest": number(x.gram[0]), "largest": None if x.lost else number(x.gram[1])}, "lost": x.lost,
        "carried": None if none else {name: by_column(a) if a[0] else [] for name, a in zip(sides, (x.frozen, x.active))},
        "cross": pair(whole, x.cross, by_column), "cross_norms": pair(whole, x.norms, number), "mixing": optional(x.mixing),
        "mixing_squared": square(x.mixing), "overlap": optional(x.overlap), "overlap_squared": square(x.overlap), "own": pair(sides, x.own, number),
        "exchanged": None if x.mixing is None else bool(x.mixing**2 > mpf(1) / 2), "scale": None if none else six(scale_of(m, x, kept))}


def expected(m, spins):
    if any(x.lost for x in spins):
        return {"error": "rank", "spin": None, "lost_overlap": None}
    over = [x for x in spins if x.mixing is not None and x.mixing**2 > mpf(1) / 2]
    low = min(x.overlap for x in spins if x.overlap is not None)
    return {"error": "exchange" if over else None, "spin": NAMES[over[0].s] if over else None, "lost_overlap": bool(low**2 < mpf(1) / 2)}


def record(m, spins, ranges):
    geometry = lambda when, metric, frame: {
        "overlap": [given(x) for x in low_triangle(metric)], "frame": given_columns(frame), "kept": [six(ranges[when][0][0]), six(ranges[when][0][-1])],
        "dropped": six(ranges[when][1][-1]) if ranges[when][1] else None, "common_orbitals": given_columns(m.common[when]) if m.common else None}
    lost = any(x.lost for x in spins)
    return {
        "name": m.name, "note": m.note, "reference": m.method, "functions": m.k, "orbital_count": len(m.frame[0]), "cutoff": given(m.cutoff),
        "known": m.known, "same_sets": m.same, "old": geometry(0, m.old_metric, m.old_frame), "new": geometry(1, m.new_metric, m.frame),
        "spins": [spin_record(m, x, ranges[1][0], lost) for x in spins],
        "continuity_squared": None if lost else number(min(x.overlap for x in spins if x.overlap is not None) ** 2), "expected": expected(m, spins)}


def path_record(points, energies):
    return {
        "name": CHAIN["name"], "note": CHAIN["note"], "charge": 1, "multiplicity": 2, "charges": list(CHAIN["charges"]), "exponent": given(CHAIN["exponent"]),
        "cutoff": given(CHAIN["cutoff"]), "occupied": list(CHAIN["n"]), "frozen_count": 1, "sets": CHAIN["sets"],
        "turns": [[p, q, given(t)] for p, q, t in TURNS],
        "points": [{
            "positions": [given(x) for x in p.places], "overlap": [given(x) for x in low_triangle(p.stationary.overlap)],
            "one_electron": [given(x) for x in low_triangle(p.stationary.h)],
            "repulsion": [[*key, given(x)] for key, x in sorted(p.stationary.unique.items())], "nuclear_repulsion": given(p.nuclear),
            "modes": {w: {"values": [given(x) for x in values], "vectors": given_columns(vectors)} for w, (values, vectors) in p.stationary.modes.items()},
            "determinants": [e.record() for e in both]} for p, both in zip(points, energies)]}


# ---- one model ---------------------------------------------------------------------------------------------------------
def results(m):
    """Both ways and everything that must hold; the results of the first."""
    exact = not any(x.denominator >= 10**60 for c in m.orbitals for a in c for row in a or () for x in row)
    inputs(m, 0 if exact else mpf(10) ** -197)
    # rounded frames and dropped modes belong to spaces that differ in the last digits of the inputs
    digits = 225 if exact else 195
    near = mpf(10) ** -digits
    ranges = [kept_modes(m, metric) for metric in (m.old_metric, m.new_metric)]
    spins = [Spin(m, s) for s in m.spins]
    for x in spins:
        other = Spin(m, x.s, True, symmetric_values)
        require(x.lost == other.lost, f"{m.name}: the rank")
        same(m, x, other, digits, "the ways differ")
        if x.lost or not m.n[x.s]:
            continue
        require(abs(1 - scale_of(m, other, ranges[1][0]) / scale_of(m, x, ranges[1][0])) < near, f"{m.name}: the scale")
        polar_conditions(m, x, near)
        bounds(m, x)
        if x.overlap is not None:
            counted(x.over, singular(x.over), m.name)
            for block in x.cross or ():
                counted(block, singular(block), m.name)
        if m.known and x.s == 0:
            z = times(flip(reals(m.frame)), reals(m.new_metric), columns(reals(m.orbitals[0][0]), sum(m.parts(0, 0), [])))
            require(peak(combine(z, polar(z), 1, -1)) > 0.05, f"{m.name}: orbitals that are carried without a change")
    return ranges, spins


def chosen_factor(name, m, spins):
    """In a model marked `known` the carried sets are the frame times the columns from which Z was made."""
    if not m.known:
        return
    data, more = all_models()[name]
    old, common = data[6], more.get("common", ((), ()))
    columns_of = placed(len(m.frame[0]), *old[0], placed(len(m.frame[0]), None, common[0]))
    wanted = reals(times(m.frame, columns(columns_of, sum(m.parts(0, 0), []))))
    found = [a + b for a, b in zip(spins[0].frozen, spins[0].active)]
    require(peak(combine(wanted, found, 1, -1)) < mpf(10) ** -225, f"{name}: the polar factor that was chosen")


# ---- the record read again ---------------------------------------------------------------------------------------------
def value(x):
    return real(F(x))


def matrix(a):
    """Rows from written columns."""
    return [[value(y) for y in row] for row in flip(a)]


def triangular(a, size, name):
    require(len(a) == size * (size + 1) // 2, f"{name}: the record, the length of a triangle")
    return [[value(a[max(p, q) * (max(p, q) + 1) // 2 + min(p, q)]) for q in range(size)] for p in range(size)]


def read_again(data):
    """The written results against each other and against the written inputs, from the text of a record alone."""
    name, near = data["name"], mpf(10) ** -194

    def close(x, y, what):
        require(abs(x - y) <= near * (1 + abs(x)), f"{name}: the record, {what}")

    def equal(a, b, what):
        require([len(row) for row in a] == [len(row) for row in b] and peak(combine(a, b, 1, -1)) <= near, f"{name}: the record, {what}")

    size, cutoff = data["functions"], value(data["cutoff"])
    for when in ("old", "new"):
        x = data[when]
        metric, frame = triangular(x["overlap"], size, name), matrix(x["frame"])
        equal(times(flip(frame), metric, frame), unit(data["orbital_count"]), f"the {when} frame")
        values = eigen(metric)[0]
        kept, gone = [y for y in values if y >= cutoff], [y for y in values if y < cutoff]
        require(len(kept) == data["orbital_count"] and [six(kept[0]), six(kept[-1])] == x["kept"] and x["dropped"] == (six(gone[-1]) if gone else None),
                f"{name}: the record, the modes of the {when} metric")
        require((x["common_orbitals"] is None) == (data["reference"] != "rohf"), f"{name}: the record, the common orbitals")
        for y in data["spins"]:
            if y["occupied"] and y[when]:
                c = matrix(y[when]["orbitals"])
                equal(times(flip(c), metric, c), unit(y["occupied"]), f"the {when} orbitals")
                equal(times(frame, flip(frame), metric, c), c, f"the {when} orbitals in the frame")
                if x["common_orbitals"]:
                    equal(density(matrix(x["common_orbitals"]), y["occupied"]), density(c, y["occupied"]), f"the {when} common orbitals")
    ratio = value(data["new"]["kept"][1]) / value(data["new"]["kept"][0])
    smallest, first, lost = [], None, any(x["lost"] for x in data["spins"])
    for x in data["spins"]:
        n, frozen = x["occupied"], x["old"]["frozen"]
        if not n:
            require(all(x[key] is None for key in list(x)[4:] if key != "lost") and not x["lost"], f"{name}: the record of a spin without electrons")
            continue
        order = frozen + [i for i in range(n) if i not in frozen]
        old = columns(matrix(x["old"]["orbitals"]), order)
        y = times(frame, flip(frame), metric, old)
        gram = eigen(times(flip(y), metric, y))[0]
        require(x["lost"] == (gram[0] < near), f"{name}: the record, the rank")
        if lost:
            require(x["gram"] == ({"smallest": "0", "largest": None} if x["lost"] else None) and x["new"] is None
                    and all(x[key] is None for key in list(x)[6:]), f"{name}: the record of a lost rank")
            continue
        close(gram[0], value(x["gram"]["smallest"]), "the smallest eigenvalue of Y^T S Y")
        close(gram[-1], value(x["gram"]["largest"]), "the largest eigenvalue of Y^T S Y")
        scale = 64 * size * gram[-1] / gram[0] * ratio
        require(abs(scale / value(x["scale"]) - 1) < 3e-5, f"{name}: the record, the scale")
        carried = flip([[value(y) for y in c] for c in x["carried"]["frozen"] + x["carried"]["active"]])
        count = len(frozen)
        require(len(x["carried"]["frozen"]) == count, f"{name}: the record, the number of carried frozen orbitals")
        equal(times(flip(carried), metric, carried), unit(n), "the metric of the carried orbitals")
        product = times(flip(carried), metric, y)
        equal(product, flip(product), "the symmetric product")
        equal(times(carried, product), y, "the span of the carried orbitals")
        require(inertia(product) == 0, f"{name}: the record, the positive product")
        after = x["new"]["frozen"]
        new = columns(matrix(x["new"]["orbitals"]), after + [i for i in range(n) if i not in after])
        over = times(flip(new), metric, carried)
        c = symmetric_values(over)[-1]
        close(c, value(x["overlap"]), "c")
        close(c * c, value(x["overlap_squared"]), "c^2")
        smallest.append(c * c)
        if not 0 < count < n:
            require(all(x[key] is None for key in ("cross", "cross_norms", "mixing", "mixing_squared", "own", "exchanged")), f"{name}: the record without a cut")
            continue
        blocks = columns(over[:count], range(count, n)), columns(over[count:], range(count))
        own = columns(over[:count], range(count)), columns(over[count:], range(count, n))
        sizes = []
        for key, a in zip(("frozen_active", "active_frozen"), blocks):
            equal(a, matrix(x["cross"][key]), f"the block {key}")
            sizes.append(symmetric_values(a)[0])
            close(sizes[-1], value(x["cross_norms"][key]), f"the norm of {key}")
        for key, a in zip(("frozen", "active"), own):
            close(symmetric_values(a)[-1], value(x["own"][key]), f"the overlap of the {key} set with itself")
        close(max(sizes), value(x["mixing"]), "mu")
        close(max(sizes) ** 2, value(x["mixing_squared"]), "mu^2")
        over_limit = max(sizes) ** 2 > mpf(1) / 2
        require(x["exchanged"] is bool(over_limit), f"{name}: the record, whether the sets were exchanged")
        if over_limit and first is None:
            first = "alpha" if x["spin"] == "both" else x["spin"]
    want = {"error": "rank", "spin": None, "lost_overlap": None} if lost else {
        "error": first and "exchange", "spin": first, "lost_overlap": bool(min(smallest) < mpf(1) / 2)}
    require(data["expected"] == want, f"{name}: the record, the expected outcome")
    if lost:
        require(data["continuity_squared"] is None, f"{name}: the record, c after a lost rank")
    else:
        close(min(smallest), value(data["continuity_squared"]), "the smaller c^2")


def read_path(data):
    """The record of the path in the same way: sums, quotients and metrics from its text."""
    name, near = data["name"], mpf(10) ** -192

    def close(x, y, what):
        require(abs(x - y) <= near * (1 + abs(x)), f"{name}: the record, {what}")

    size, (alpha, beta) = len(data["charges"]), data["occupied"]
    require([[F(x) for x in point["positions"]] for point in data["points"]] == [list(places) for places in PLACES]
            and (F(data["exponent"]), F(data["cutoff"])) == (CHAIN["exponent"], CHAIN["cutoff"]), f"{name}: the record, the case that was declared")
    require(data["charge"] == sum(data["charges"]) - alpha - beta and data["multiplicity"] == alpha - beta + 1, f"{name}: the record, charge and multiplicity")
    for point in data["points"]:
        s, h = (triangular(point[key], size, name) for key in ("overlap", "one_electron"))
        places, nuclear = [value(x) for x in point["positions"]], mpf(0)
        for p in range(size):
            nuclear += sum(data["charges"][p] * data["charges"][q] / abs(places[p] - places[q]) for q in range(p))
        close(nuclear, value(point["nuclear_repulsion"]), "the repulsion of the nuclei")
        for w, below_cutoff in (("kept", False), ("dropped", True)):
            for x, v in zip(point["modes"][w]["values"], point["modes"][w]["vectors"], strict=True):
                v = [value(y) for y in v]
                require((value(x) < value(data["cutoff"])) == below_cutoff, f"{name}: the record, the modes")
                close(sum(y * y for y in v), mpf(1), "the length of a mode")
                for row, y in zip(s, v, strict=True):
                    close(sum(a * b for a, b in zip(row, v)), value(x) * y, "a mode")
        table = {tuple(key): value(x) for *key, x in point["repulsion"]}
        require(len(point["repulsion"]) == len(table) and sorted(table) == keys(size), f"{name}: the record, the list of integrals")
        clouds = Clouds(value(data["exponent"]), data["charges"], places)
        for p, q in itertools.product(range(size), repeat=2):
            close(clouds.overlap(p, q), s[p][q], "an overlap from the clouds")
            close(clouds.one_electron(p, q), h[p][q], "a one-electron integral from the clouds")
        for key, x in table.items():
            close(clouds.repulsion(*key), x, "a repulsion integral from the clouds")
        g = full(table, size, lambda x: x)
        for x, wanted in zip(point["determinants"], ("stationary", "turned"), strict=True):
            c, e = matrix(x["common_orbitals"]), {key: value(y) for key, y in x["energies"].items()}
            require(x["name"] == wanted, f"{name}: the record, the determinants")
            require(peak(combine(times(flip(c), s, c), unit(len(c[0])), 1, -1)) < near, f"{name}: the record, the common orbitals")
            if wanted == "stationary":
                start = c
            else:
                turned = start
                for p, q, t in data["turns"]:
                    angle, turn = 2 * mpmath.atan(value(t)), reals(unit(len(c[0])))
                    turn[p][p] = turn[q][q] = mpmath.cos(angle)
                    turn[p][q], turn[q][p] = mpmath.sin(angle), -mpmath.sin(angle)
                    turned = times(turned, turn)
                require(peak(combine(turned, c, 1, -1)) < near, f"{name}: the record, the turned orbitals")
            ds = [density(c, n) for n in (alpha, beta)]
            fs, along = focks(h, g, ds), lambda a, b: sum(p * q for rows in zip(a, b) for p, q in zip(*rows))
            close(sum(along(d, h) for d in ds), e["one_electron"], "the one-electron energy")
            close(sum(along(d, combine(f, h, 1, -1)) for d, f in zip(ds, fs)) / 2, e["two_electron"], "the two-electron energy")
            for d, f, n, spin, y in zip(ds, fs, (alpha, beta), NAMES, x["spins"], strict=True):
                own = matrix(y["orbitals"])
                inside = times(flip(own), f, own)
                require((y["spin"], y["occupied"], y["frozen"]) == (spin, n, list(range(data["frozen_count"]))), f"{name}: the record, the spins")
                require(peak(combine(density(own, n), d, 1, -1)) < near, f"{name}: the record, the semicanonical orbitals")
                for p, q in itertools.product(range(len(inside)), repeat=2):
                    if p < n <= q:
                        close(inside[p][q], value(y["coupling"][p][q - n]), "f_ia")
                    elif (p < n) == (q < n):
                        close(inside[p][q], value(y["levels"][p]) if p == q else mpf(0), "the levels")
            level, coupling = [value(y) for y in x["spins"][0]["levels"]], x["spins"][0]["coupling"]
            require([t[:2] for t in x["singles"]] == [[i, a] for i in range(1, alpha) for a in range(alpha, len(level))], f"{name}: the record, the singles")
            total = mpf(0)
            for i, a, t in x["singles"]:
                f = value(coupling[i][a - alpha])
                close(f / (level[i] - level[a]), value(t), "a single")
                total += f * value(t)
            close(total, e["singles"], "the energy of the singles")
            require(e["same_spin"] == e["opposite_spin"] == 0, f"{name}: the record, the doubles")
            parts = [value(term[4]) for term in x["terms"]]
            both = combine(*(times(flip(c), f, c) for f in fs))
            for r, p, z, slope, part in x["terms"]:
                f = fs[0] if p >= beta else fs[1] if r < alpha else None  # open-virtual: alpha; closed-open: beta; closed-virtual: both
                f = both[r][p] if f is None else times(flip(c), f, c)[r][p]
                close(f, value(slope), "a condition")
                close(2 * value(z) * value(slope), value(part), "a term of the correction")
            require([t[:2] for t in x["terms"]] == [[2, 0], [2, 1], [1, 0]], f"{name}: the record, the pairs")
            close(sum(parts), e["correction"], "the correction")
            close(sum(abs(y) for y in parts), e["term_magnitudes"], "the magnitudes of the terms")
            close(nuclear, e["nuclear"], "the repulsion in the energies")
            raw = [e[key] for key in ("one_electron", "two_electron", "nuclear", "singles", "same_spin", "opposite_spin")]
            close(sum(raw), e["raw"], "the raw energy")
            close(e["raw"] + e["correction"], e["corrected"], "the corrected energy")
            close(sum(abs(y) for y in raw) + e["term_magnitudes"], e["energy_scale"], "the scale of the energy")
            scales_again(name, x, h, table, (alpha, beta))


def scales_again(name, x, h, table, occupied):
    """one_electron, two_electron and singles of the scales from the text, in binary64, with sums written out: P has the
    error (2 + 64 K) e |c||c|^T, a product |a| db + |b| da + 64 K e |a||b|."""
    size, low = len(h), lambda a: [[abs(float(y)) for y in row] for row in a]
    level = [[float(value(y)) for y in spin["levels"]] for spin in x["spins"]]
    big_l = max(1.0, *(abs(y) for row in level for y in row))
    big = max(big_l, *(abs(float(y)) for y in table.values()))
    gap = min(min(row[n:]) - max(row[:n]) for row, n in zip(level, occupied))
    gap = min(gap, *(min(row[i] for i in range(n) if i not in spin["frozen"]) - max(row[i] for i in spin["frozen"])
                     for row, n, spin in zip(level, occupied, x["spins"]) if len(spin["frozen"]) < n))
    cs = [[row[:n] for row in matrix(spin["orbitals"])] for spin, n in zip(x["spins"], occupied)]
    ps, over = [low(times(c, flip(c))) for c in cs], [times(low(c), flip(low(c))) for c in cs]
    signed = [[[float(y) for y in row] for row in times(c, flip(c))] for c in cs]
    g, places = full(table, size, float), list(itertools.product(range(size), repeat=2))
    for key, bits in TYPES.items():
        r = 64 * size
        one = sum(p[u][v] * r * big + abs(float(h[u][v])) * ((2 + r) * o[u][v] + r * p[u][v]) for p, o in zip(ps, over) for u, v in places)
        two = 0.0
        for d, p, o in zip(signed, ps, over):
            for u, v in places:
                field = error = 0.0
                for w, y in places:
                    a, b, t = g[u][v][w][y], g[u][w][v][y], signed[0][w][y] + signed[1][w][y]
                    field += a * t - b * d[w][y]
                    error += abs(a) * (2 + r) * (over[0][w][y] + over[1][w][y]) + abs(t) * r * (big + abs(a))
                    error += abs(b) * (2 + r) * o[w][y] + p[w][y] * r * (big + abs(b))
                two += (p[u][v] * error + abs(field) * ((2 + r) * o[u][v] + r * p[u][v])) / 2
        single = sum(r * big_l / gap * (abs(float(value(x["spins"][0]["coupling"][i][a - occupied[0]]))) + r * 2.0**-bits * big) * big / abs(level[0][i] - level[0][a])
                     for i, a, _ in x["singles"])
        for what, y in (("one_electron", one), ("two_electron", two), ("singles", single)):
            require(abs(y / float(x["scales"][key][what]) - 1) < 6e-6, f"{name}: the record, the scale {what}, {key}")


def path_and_sets(path, sets):
    """The start sets are those of the first solution, the others those of the second one: the same text in both records."""
    require(path["sets"] == sets["name"] and path["cutoff"] == sets["cutoff"] and len(path["points"]) == 2, f"{sets['name']}: the name")
    for when, point in zip(("old", "new"), path["points"]):
        x = point["determinants"][0]
        require(x["name"] == "stationary" and sets[when]["overlap"] == point["overlap"] and sets[when]["common_orbitals"] == x["common_orbitals"][: path["occupied"][0]],
                f"{sets['name']}: the {when} geometry")
        for n, a, b in zip(path["occupied"], sets["spins"], x["spins"], strict=True):
            require(a[when] == {"frozen": b["frozen"], "orbitals": b["orbitals"][:n]} and len(b["frozen"]) == path["frozen_count"], f"{sets['name']}: the {when} sets")


# ---- purposes -------------------------------------------------------------------------------------------------------------
def purpose(m, spins, ranges):
    """Every model shows what it is there for."""
    name, near = m.name, mpf(10) ** -190
    squares = [None if x.mixing is None else x.mixing**2 for x in spins]
    lows = [None if x.overlap is None else x.overlap**2 for x in spins]
    known = {  # mu^2, c^2, both norms squared
        "table-same": (0, 1, 0, 0), "table-exchange": (1, 1, 1, 1), "table-loss": (0, F(9, 25), 0, 0), "table-both": (1, 0, 1, 0),
        "one-sided-frozen": (1, 0, 0, 1), "limit-above": (F(513, 1024), 1, F(513, 1024), F(513, 1024)),
        "limit-below": (F(511, 1024), 1, F(511, 1024), F(511, 1024))}
    if name in known:
        found = (squares[0], lows[0], *(y * y for y in spins[0].norms))
        require(all(abs(x - real(F(y))) < near for x, y in zip(found, known[name])), f"{name}: the known values")
    if name.startswith("limit"):
        limit = float(scale_of(m, spins[0], ranges[1][0])) * 2.0**-23
        require(limit < 2.0**-11, f"{name}: binary32 cannot tell mu^2 from 1/2")
    above = [None if x is None else x > mpf(1) / 2 for x in squares]
    require(all(x is None or abs(x - mpf(1) / 2) > mpf(2) ** -11 for x in (*squares, *lows)), f"{name}: a value at the limit")
    wanted = {"uhf-one-sided": [True, True], "uhf-beta-exchanged": [False, True], "uhf-alpha-exchanged": [True, False], "uhf-both-exchanged": [True, True],
              "uhf-beta-no-core": [False, None], "uhf-beta-all-frozen": [None, None], "uhf-no-beta": [False, None], "rohf-alpha-exchanged": [True, False],
              "rohf-beta-exchanged": [False, True], "sets": [False], "rhf-stretched": [False], "uhf-unequal-cores": [False, False],
              "rohf-one-open": [False, False], "rohf-two-open": [False, False], CHAIN["sets"]: [False, None], "lost-active": [None], "lost-together": [None, None]}
    if name in wanted:
        require(above == wanted[name], f"{name}: which spins are above the limit, {above}")
    if name == "uhf-one-sided":
        (a, b), (c, d) = ([y * y for y in x.norms] for x in spins)
        require(a > 0.55 and b < 0.45 and c < 0.45 and d > 0.55 and min(b, c, *lows) > 0.01, f"{name}: one-sided blocks")
    if name == "uhf-beta-no-core":
        require(lows[1] < 0.5 < lows[0], f"{name}: beta alone loses a part of its space")
    if name == "rhf-stretched":
        require(spins[0].gram[1] / spins[0].gram[0] > 20, f"{name}: the condition number")
    if m.method == "rohf" and name != CHAIN["sets"]:  # there they nearly are
        for s, x in enumerate(spins):
            for when in (0, 1):
                mix = times(flip(reals(columns(m.common[when], range(m.n[s])))), reals((m.old_metric, m.new_metric)[when]), reals(m.orbitals[s][when]))
                require(m.n[s] == 1 or max(min(abs(y), 1 - abs(y)) for row in mix for y in row) > 0.03, f"{name}: semicanonical orbitals that are common ones")
    if m.dropped[0]:
        # the retained space turns, so that Pi_S changes the old orbitals
        moved = max(peak(combine(times(reals(m.frame), flip(reals(m.frame)), reals(m.new_metric), reals(m.orbitals[s][0])), reals(m.orbitals[s][0]), 1, -1))
                    for s in m.spins if m.n[s])
        require(moved > 0.01, f"{name}: Pi_S changes nothing")
    if name.startswith("lost"):
        s = spins[-1].s
        for part in m.parts(s, 0) if name == "lost-together" else [m.parts(s, 0)[0]]:
            y = times(flip(reals(m.frame)), reals(m.new_metric), columns(reals(m.orbitals[s][0]), part))
            require(peak(y) > 0.05, f"{name}: a set that is lost alone")


def pairs_of_models(records):
    """The same sets in other orbitals: every result that does not depend on them is the same text; the orbitals differ."""
    for x in records.values():
        if x["same_sets"] and x["same_sets"] in records:
            other = records[x["same_sets"]]
            require(x["new"] == other["new"] and x["old"]["overlap"] == other["old"]["overlap"], f"{x['name']}: another pair of geometries")
            for a, b in zip(x["spins"], other["spins"]):
                require(all(a[key] == b[key] for key in ("gram", "cross_norms", "mixing", "mixing_squared", "overlap", "overlap_squared", "own", "scale")),
                        f"{x['name']}: a result that depends on the orbitals inside the sets")
                require(a["old"]["frozen"] != b["old"]["frozen"] and a["carried"] != b["carried"], f"{x['name']}: the orbitals are the same")


# ---- runs -------------------------------------------------------------------------------------------------------------------
def repeated(m, spins):
    """The first way from the same inputs with more digits."""
    precision(REPEATED)
    for x in spins:
        same(m, x, Spin(m, x.s), 225, "the repetition")
    precision(WORKING)


def run(name, m=None):
    precision(WORKING)
    m = m or make(name)
    ranges, spins = results(m)
    chosen_factor(name, m, spins)
    purpose(m, spins, ranges)
    repeated(m, spins)
    out = record(m, spins, ranges)
    read_again(json.loads(layout(out)))
    shares = [trial(m, spins, ranges[1][0], bits) for bits in (24, 53)]
    seen = readings(m, spins, ranges[1][0])
    check_readings(name, seen)
    line = "; ".join(f"{x.s and 'b' or 'a'} mu2 {'-' if x.mixing is None else mpmath.nstr(x.mixing**2, 5)} c2 {'-' if x.overlap is None else mpmath.nstr(x.overlap**2, 5)}"
                     for x in spins)
    return out, f"{name}: {line}; shares of the budget with 24 and 53 bits {shares[0]:.1e} {shares[1]:.1e}", seen


def check_readings(name, seen):
    for fault, worst in seen.items():
        require((worst > TIMES) == (name in SEEN[fault]), f"{name}: whether it sees the fault `{fault}`, {worst:.2g} budgets")


def run_path():
    precision(WORKING)
    points = [Point(places) for places in PLACES]
    energies = [[Energies(m, p.nuclear) for m in (p.stationary, p.turned)] for p in points]
    out = path_record(points, energies)
    read_path(json.loads(layout(out)))
    m = path_sets(points)
    first = run(m.name, m)
    precision(REPEATED)
    limit = mpf(10) ** (10 - DIGITS)
    for p, places, both in zip(points, PLACES, energies):
        again = Point(places, REPEATED)
        for one, two in ((p.stationary, again.stationary), (p.turned, again.turned)):
            for a, b in ((one.overlap, two.overlap), (one.h, two.h), (one.common, two.common), (one.levels, two.levels), *zip(one.orbitals, two.orbitals)):
                require(peak(combine(reals(a), reals(b), 1, -1)) < limit, "the repetition of the iteration")
        for x in both:
            y = Energies(x.m, x.nuclear)
            require(all(abs(a - b) < limit for a, b in zip((x.one, x.two, x.energy, x.correction, x.magnitudes), (y.one, y.two, y.energy, y.correction, y.magnitudes))),
                    "the repetition of the energies")
    precision(WORKING)
    residual = max(float(p.residual) for p in points)
    shares = [max(x.trial(bits) for both in energies for x in both) for bits in (24, 53)]
    return out, first, f"{CHAIN['name']}: residual of the iteration at most {residual:.0e}; shares of the budget with 24 and 53 bits {shares[0]:.1e} {shares[1]:.1e}"


def text_of(content):
    return layout({"format": FORMAT, "version": VERSION, "digits": DIGITS, "working_digits": WORKING, "repeated_digits": REPEATED,
                   "generator": "tools/reference/mp2-gradient-oracle.py", **content}) + "\n"


def names():
    return [*all_models(), CHAIN["sets"]]


def generate(jobs, only=None):
    chosen, found, seen, path = [name for name in names() if not only or name in only], {}, {}, None
    with ProcessPoolExecutor(jobs) as pool:
        last = pool.submit(run_path) if CHAIN["sets"] in chosen else None
        waiting = {name: pool.submit(run, name) for name in chosen if name != CHAIN["sets"]}
        for name in chosen:
            if name in waiting:
                found[name], text, seen[name] = waiting[name].result()
            else:
                path, (found[name], text, seen[name]), extra = last.result()
                print(extra, file=sys.stderr, flush=True)
            print(text, file=sys.stderr, flush=True)
    pairs_of_models(found)
    if path:
        path_and_sets(path, found[CHAIN["sets"]])
    if not only:
        for fault in SEEN:
            print(f"wrong reading `{fault}`: seen by {sum(x[fault] > TIMES for x in seen.values())}, at most "
                  f"{max(x[fault] for x in seen.values()):.1e} budgets of binary32", file=sys.stderr)
    return {"models": list(found.values()), "path": path}


# ---- checking a file ---------------------------------------------------------------------------------------------------------
def checked(name, data, m=None):
    """The model built again, both ways again, and the same text of the record."""
    precision(WORKING)
    m = m or make(name)
    ranges, spins = results(m)
    require(layout(record(m, spins, ranges)) == layout(data), f"{name}: the record")
    chosen_factor(name, m, spins)
    purpose(m, spins, ranges)
    read_again(data)
    check_readings(name, readings(m, spins, ranges[1][0]))


def checked_path(data, sets):
    """The path from its common orbitals, which alone come from the iteration; that they solve the equations is tested."""
    precision(WORKING)
    require(len(data["points"]) == len(PLACES), "the points of the path")
    points = []
    for places, x in zip(PLACES, data["points"]):
        common = flip([[F(y) for y in column] for column in x["determinants"][0]["common_orbitals"]])
        require([len(row) for row in common] == [CHAIN["n"][0] + 1] * len(places), "the shape of the common orbitals")
        points.append(Point(places, WORKING, common))
    energies = [[Energies(m, p.nuclear) for m in (p.stationary, p.turned)] for p in points]
    require(layout(path_record(points, energies)) == layout(data), f"{CHAIN['name']}: the record")
    read_path(data)
    checked(CHAIN["sets"], sets, path_sets(points))


def guarded(function, name, *data):
    try:
        function(*data)
    except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError, AttributeError, RecursionError) as error:
        raise Fault(f"{name}: a malformed record: {error!r}") from error


def check(path, jobs):
    with open(path, encoding="utf-8", newline="") as file:
        text = file.read()
    try:
        data = json.loads(text)
        require(isinstance(data, dict) and isinstance(data.get("models"), list) and isinstance(data.get("path"), dict), "the members of the file")
        require(text == text_of({"models": data["models"], "path": data["path"]}), "the format or the form of the file")
    except (ValueError, RecursionError) as error:
        raise Fault(f"no JSON document of this form: {error}") from error
    wanted = names()
    require([x.get("name") if isinstance(x, dict) else None for x in data["models"]] == wanted, "the models of the file")
    with ProcessPoolExecutor(jobs) as pool:
        waiting = [pool.submit(guarded, checked_path, CHAIN["name"], data["path"], data["models"][-1])]
        waiting += [pool.submit(guarded, checked, name, name, x) for name, x in zip(wanted[:-1], data["models"])]
        for future in waiting:
            future.result()
    guarded(pairs_of_models, "pairs", dict(zip(wanted, data["models"])))
    guarded(path_and_sets, "path", data["path"], data["models"][-1])
    print(f"mp2-gradient-oracle: {len(wanted)} models of the carried sets and the path hold")
