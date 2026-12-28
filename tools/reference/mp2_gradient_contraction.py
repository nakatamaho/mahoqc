"""Part C of the independent verifier, mp2-gradient-oracle.py: the contraction with derivative integrals.

docs/verification/mp2-gradients.md, "Independent verifier, part C"; quantities of
docs/formulation/gradients/correlated-gradients.md. Written before the production code of this part. It imports nothing
from MahoQC but the verifiers of parts A, B and B2 beside it, and reads the models from their files response.json and
rohf-response.json: orbitals, levels, P, F, D, Omega, M, modes of S. New are molecules without Gaussian functions, with a
derivative for each PLACE of an integral, the amplitudes, the pair density Gamma^ns, and nine electronic terms and the
nuclear one. Two ways, classes Added and Placed:

  Added     the path of the plan. The places of an integral are added to derivatives with respect to nuclei first; these
            go to spin orbitals and are contracted there with occupations, D_PQ, Omega_PQ, f_IJ and antisymmetric
            integrals, RSP-EQ-009. No weight over functions. Dropped modes: the change of the coefficients outside the kept
            space. Pair density: the slope of 1/2 sum t <IJ||AB> with respect to every single unique integral.
  Placed    every place of every ordered integral is contracted for itself and stays with its function; functions are added
            to shells and nuclei at the end. Two-electron terms with P and D from values of the quadratic energy E[P] and
            (E[P + D] - E[P - D]) / 2; amplitudes from part A's linear equations in orbitals turned at random, all ordered
            ones, both terms of <IJ||AB>. Dropped modes: a linear equation in turned modes, no difference of eigenvalues.
            Pair density: the average over the eight permutations. 200 digits.

They share the molecule, the numbers of the source files, the definitions of Omega and M, and elimination. The equations
RSP-EQ-020 to 026 in the order of the design, class Canonical, are a third calculation: they are compared with the results.
In exact models operators on determinants give the reference and the term of the amplitudes once more. Amplitudes come from
the levels, from linear equations and, in exact models, from determinants.

Checks of a run, exit status 1 if one fails: Omega_c and M_c, differences of numbers of the source, against their equations
with Theta, D and G[D]; the ways agree to 180 digits, the third calculation as equal fractions in exact models, with every
element of the stream, also those that no quartet reads; the structure of the derivative integrals; that no wrong map of shells
to nuclei gives the maps of all molecules; the nuclear term against differences of the repulsion energy; each term adds to
zero over the nuclei; a term is zero exactly where its scale is; one determinant in two forms; orbitals turned inside equal
levels; the purpose of each model; for decimals a repetition with 240 digits from the same inputs; every scale as it is
written, that of the nuclear term included, against a second derivation; the third calculation with 24 and 53 bits, F given or
formed with them, and D, Omega_c, M_c and t moved by their own budgets, against the scales.
--check: molecules, amplitudes, Omega_c, M_c and scales again, the second way and the third calculation against the results,
the relations. Results of exact models are compared as fractions, those with 200 digits to 180 digits, absolute below 1 and
relative above. --compare: everything, bytes. --differences: for models with decimals, the sum of the electronic terms for
every nuclear coordinate against differences of energies, S, h and the integrals moving along their derivatives and the
orbitals optimized again.

Format of modules/scf_gradient/tests/data/correlated-gradient.json. As in the files of parts B and B2: names, numbers as
strings, fractions in exact models and in inputs, otherwise 200 significant digits, which is the working precision, a matrix
as a list of COLUMNS, a TRIANGLE as one list a_00, a_10, a_11, a_20, ... by rows p >= q (BELOW: p > q), indices from 0.
Hartree and bohr. Counts, numbers of functions, shells and nuclei, charges and the derivative integrals are JSON integers.
A TERM is one list [x, y, z] for each nucleus.

  format, version, digits, repeated_digits, generator
  unit               a derivative integral is its JSON integer times this fraction; exact in every type
  molecules[]:
    name, functions
    shells           sizes of the shells, in the order of the functions
    shell_nuclei     the nucleus of each shell; one nucleus has none
    charges, positions     positions: [x, y, z] for each nucleus
    nuclear          TERM, GRD-EQ-001; nuclear_scale: 64 K sum over the pairs of the magnitudes, each pair at both ends, in
                     units of e, TERM; a fraction where all distances are rational, otherwise six digits
    overlap, kinetic_energy    for x, y, z a list BELOW over (p, q), p > q: the derivative of (p|O|q) for the place of p.
                     For the place of q it is the negative, for p = q both are zero
    attraction       for x, y, z the rows p of a matrix over (p, q): the derivative of (p|V|q) for the place of p, V summed over
                     all nuclei with their charges. For the place of q of (p|V|q) it is the element (q, p)
    attraction_centers     for each nucleus but the last, for x, y, z a TRIANGLE: the derivative of (p|V|q) for this nucleus as
                     operator center, charge and sign included. For the last one: minus the sum of both places and of
                     the other centers
    repulsion        for x, y, z one list with three numbers for each canonical (pq|rs), p >= q, r >= s, (rs) <= (pq) in the
                     order p (p + 1) / 2 + q, (pq) outer: the derivatives for the places of p, q and r. For the place of
                     s: minus their sum. A permutation of the functions permutes the places with them
  models[]:
    name, source     the model of this name in this file of modules/response_gradient/tests/data, which holds all other inputs
    molecule, exact
    amplitudes       doubles as in mp2_gradient_densities.py, [i, j, a, b, x] with column numbers of the own spin, active
                     ones only: alpha_beta alone for RHF, the bare t_ij^ab; otherwise alpha_alpha, beta_beta with i < j,
                     a < b, and alpha_beta. Orbitals of the source file as they are, also in equal levels. The singles of
                     ROHF are in D
    energy_weighted_correlation    TRIANGLE, Omega_c
    truncation_correlation         columns, M_c; null without a dropped mode
    pair_density     TRIANGLE over the pairs p >= q, in the order p (p + 1) / 2 + q: Gamma^ns_pqrs, the pair (pq) as row. All
                     others by p <-> q, r <-> s, (pq) <-> (rs). null without doubles: no stream
    gradient
      reference      TERMs one_electron, two_electron, overlap, truncation of GRD-EQ-005, factor 2 of the last one included
      correlation    TERMs one_electron, two_electron_separable, two_electron_nonseparable, overlap, truncation, RSP-EQ-026
      total          TERM, the sum of these nine and of `nuclear` of the molecule
    scales           below; six digits, what is below 10^-30 is 0

Scales, "Budgets of part C". The file has what follows from the numbers of a model alone, in units of e, factor 64 K included:

  pair_density                       64 K times the sum of RSP-EQ-022 or 023 with magnitudes, in the order of the values;
                                     null as these
  pair_density_amplitudes            the same sum with 64 K (L / gamma) M / |Delta| in place of |t|, the budget of a computed t
  reference, correlation             64 K sum |w| |I| for every TERM. `truncation`: propagated, below
  binary32, wider                    for the terms of `correlation`, what is added if D, Omega_c, M_c and t are computed: their
                                     scales in the source file, or those of t, in place of the matrices. null as there
  solution                           the same for the factors of delta z of the source file; t does not depend on z

Budget of an element, absolute, without any other term: given matrices and t, e x with x from `reference`, `correlation`,
`pair_density`; computed ones, e x + e x' + w delta z with x' from binary32 or wider or `pair_density_amplitudes`, w from
`solution`, and delta z = N_A (sigma + e max(right_hand_side) + e matrix_norm max |z^|), both members from `scales` of the
source file. Where x is 0 the number is exactly zero on both sides. The test forms sigma, max |z^|, delta z; the sums of two
budgets for one determinant in two forms; for the sum of the forces the sum of the budgets over the nuclei; for the total the
sum of the ten; and everything for molecules.

How |w| |I| is formed: |I| is a derivative integral for one place or one operator center, and sums run over places, T and V
apart. |w| has the magnitude of every factor: |P| = |P^a| + |P^b|, likewise D; 1/2 |P||P| + 1/4 sum (|P^s||P^s| + |P^s||P^s|) for the
two-electron term, all products of RSP-EQ-021 with one D for the separable one, the multiplicity of the quartet; the sum
over s of |P^s||F^s||P^s| for the overlap term of the reference, |Omega_c| for the other one; 2 |t_ij^ab| + |t_ij^ba| for a
closed shell. F is an input here: the rounding of an F that the program forms itself is not in these budgets.
Dropped modes, by the rules of part B, from left to right: u, s, F, P, M_c rounded once, error e times the magnitude.
  n = ((u'^T F) P) u summed over the spins, or (u'^T M_c) u; b = s_j - s_j' with the error e (|s_j| + |s_j'|); q = n / b;
  N = (u'^T S^A) u, where S^A is the exact sum of the places and in the first product, errors and rounding included, the sum of
  their magnitudes takes the place of |S^A|; then sum q N over the pairs of modes, twice this for the reference.
  The scales are formed with e = 2^-23 for every type; for smaller e they are smaller by less than 2 10^-7 of themselves.
  Computed M_c: (|u'|^T delta M_c) |u| / (|b| - delta b) times |N|.
"""

import copy
import itertools
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path

import mp2_gradient_response as unrestricted
import mp2_gradient_rohf as restricted_open
from mp2_gradient_densities import (
    DIGITS, NAMES, PAIRS, REPEATED, SPINS, UNIT_512, Exact, Fault, General, Numbers, Repulsion, by_column, columns,
    combine, flip, focks, full, inner, iterate, key_of, keys, layout, make, mpf, mpmath, number, peak, precision, real, reals,
    require, solve, times, turned_real, unit, zeros)
from mp2_gradient_response import Given, Sizes, low_triangle, moved_model, six
from mp2_gradient_rohf import doubtful

VERSION = 1
FORMAT = "mahoqc-correlated-gradient-reference"
UNIT = 8  # the derivative integrals are integers over this number
DIRECTIONS = range(3)
SOURCES = {"response.json": unrestricted, "rohf-response.json": restricted_open}
FOLDER = Path(__file__).resolve().parents[2] / "modules/response_gradient/tests/data"
REFERENCE = ("one_electron", "two_electron", "overlap", "truncation")
CORRELATION = ("one_electron", "two_electron_separable", "two_electron_nonseparable", "overlap", "truncation")
TERMS = [("reference", name) for name in REFERENCE] + [("correlation", name) for name in CORRELATION]


# ---- molecules without Gaussian functions ----------------------------------------------------------
def permutations_of_an_integral():
    """The eight permutations of the places of (p q|r s) that leave a real integral as it is."""
    out = [(0, 1, 2, 3)]
    for swap in ((1, 0, 2, 3), (0, 1, 3, 2), (2, 3, 0, 1)):
        out += [tuple(g[x] for x in swap) for g in out]
    return out


IMAGES = permutations_of_an_integral()


class Molecule:
    """Shells, the nucleus of each shell, charges, positions, and for each PLACE of an integral a derivative.
    All derivatives are integers, to be divided by UNIT. `one[kind][d][p][q]` is the derivative of (p|O|q) with
    respect to the place of p, that of the place of q is one[kind][d][q][p]; `centers[c][d]` belongs to nucleus c
    as operator center, its charge and sign included; `two[d][key]` has four numbers, one for each place."""

    def __init__(self, name, sizes, homes, charges, positions):
        self.name, self.sizes, self.homes, self.charges, self.positions = name, sizes, homes, charges, positions
        self.k, self.first = sum(sizes), [sum(sizes[:s]) for s in range(len(sizes))]
        self.shell = [s for s, size in enumerate(sizes) for _ in range(size)]
        self.nuclei, self.home = range(len(charges)), [homes[s] for s in self.shell]
        numbers, k = Numbers(f"gradient/{name}"), range(self.k)
        draw = lambda: numbers.integer(1, 24) * (1 if numbers.integer(0, 1) else -1)
        self.one = {}
        for kind in ("overlap", "kinetic_energy"):
            self.one[kind] = [zeros(self.k, self.k) for _ in DIRECTIONS]
            for a in self.one[kind]:
                for p, q in itertools.combinations(k, 2):
                    a[q][p] = draw()
                    a[p][q] = -a[q][p]
        self.one["attraction"] = [[[draw() for _ in k] for _ in k] for _ in DIRECTIONS]
        self.centers = [[zeros(self.k, self.k) for _ in DIRECTIONS] for _ in charges]
        for d, p in itertools.product(DIRECTIONS, k):
            for q in range(p + 1):
                values = [draw() for _ in charges[1:]]
                values.append(-sum(values) - self.one["attraction"][d][p][q] - self.one["attraction"][d][q][p])
                for center, x in zip(self.centers, values):
                    center[d][p][q] = center[d][q][p] = x
        self.two = [{} for _ in DIRECTIONS]
        for key, d in itertools.product(keys(self.k), DIRECTIONS):
            start = [draw() for _ in range(3)]
            start.append(-sum(start))
            fixed = [g for g in IMAGES if tuple(key[x] for x in g) == key]
            self.two[d][key] = tuple(sum(start[g[place]] for g in fixed) for place in range(4))

    def of(self, d, quad):
        """The four derivatives of (p q|r s) in any order of the functions."""
        key = key_of(*quad)
        values = self.two[d][key]
        for g in IMAGES:
            if tuple(key[x] for x in g) == quad:
                return tuple(values[x] for x in g)
        raise Fault("no image")

    def block(self, s):
        return range(self.first[s], self.first[s] + self.sizes[s])

    def conditions(self):
        """The structure of true derivative integrals, tested apart from the construction."""
        k = range(self.k)
        for d in DIRECTIONS:
            for p, q in itertools.product(k, repeat=2):
                for kind in ("overlap", "kinetic_energy"):
                    require(self.one[kind][d][p][q] + self.one[kind][d][q][p] == 0, f"{self.name}: the sum rule of the {kind}")
                require(all(c[d][p][q] == c[d][q][p] for c in self.centers), f"{self.name}: an operator center")
                require(self.one["attraction"][d][p][q] + self.one["attraction"][d][q][p] + sum(c[d][p][q] for c in self.centers) == 0,
                        f"{self.name}: the sum rule of the attraction")
            for quad in itertools.product(k, repeat=4):
                values = self.of(d, quad)
                p, q, r, s = quad
                require(sum(values) == 0 and self.of(d, (q, p, r, s)) == (values[1], values[0], values[2], values[3])
                        and self.of(d, (p, q, s, r)) == (values[0], values[1], values[3], values[2])
                        and self.of(d, (r, s, p, q)) == (values[2], values[3], values[0], values[1]), f"{self.name}: an integral {quad}")
        require(len(set(self.nuclei) - set(self.homes)) == 1 and len(set(self.homes)) > 1, f"{self.name}: a nucleus without a shell")

    def added(self, nucleus, d):
        """The derivatives with respect to one nuclear coordinate: S, h, and (pq|rs) as a table of pairs p >= q."""
        k, home = range(self.k), self.home
        both = lambda a: [[(a[p][q] if home[p] == nucleus else 0) + (a[q][p] if home[q] == nucleus else 0) for q in k] for p in k]
        s, t, v = (both(self.one[kind][d]) for kind in ("overlap", "kinetic_energy", "attraction"))
        pairs = [(p, q) for p in k for q in range(p + 1)]
        two = [[sum(x for x, f in zip(self.of(d, bra + ket), bra + ket) if home[f] == nucleus) for ket in pairs] for bra in pairs]
        return s, combine(combine(t, v), self.centers[nucleus][d]), two

    def distance(self, a, b, moved=(None, 0, 0)):
        """The square of a distance, nucleus moved[0] being shifted by moved[2] along moved[1]."""
        at = [[x + (moved[2] if (c, d) == moved[:2] else 0) for d, x in enumerate(self.positions[c])] for c in (a, b)]
        return sum((x - y) ** 2 for x, y in zip(*at))

    def nuclear(self):
        """GRD-EQ-001 and the magnitudes of its pairs. A fraction if all distances are rational."""
        out, size = [], []
        for a in self.nuclei:
            row = [[], [], []]
            for b in self.nuclei:
                if b != a:
                    square = self.distance(a, b)
                    root = F(math.isqrt(square.numerator), math.isqrt(square.denominator))
                    if root * root != square:
                        root = mpmath.sqrt(real(square))
                    for d in DIRECTIONS:
                        difference = self.positions[a][d] - self.positions[b][d]
                        exact = isinstance(root, F)
                        row[d].append(-self.charges[a] * self.charges[b] * (difference if exact else real(difference)) / root**3)
            out.append([sum(x) for x in row])
            size.append([sum(abs(y) for y in x) for x in row])
        return out, size

    def nuclear_differences(self):
        """The same from differences of the repulsion energy, fourth order, 1e-45 bohr."""
        def energy(moved):
            return sum((self.charges[a] * self.charges[b] / mpmath.sqrt(self.distance(a, b, moved))
                        for a, b in itertools.combinations(self.nuclei, 2)), mpf(0))
        h, out = mpf(10) ** -45, []
        work, self.positions = self.positions, reals(self.positions)
        for a in self.nuclei:
            values = [[energy((a, d, x * h)) for x in (-2, -1, 1, 2)] for d in DIRECTIONS]
            out.append([(8 * (v[2] - v[1]) - (v[3] - v[0])) / (12 * h) for v in values])
        self.positions = work
        return out


def molecules():
    """name -> Molecule. Nuclei at the corners of a triangle with sides 3, 4 and 5, turned out of the planes of the axes; or
    four in general position, for models with decimals."""
    o, a, b = (F(1, 2), F(-1), F(1, 4)), (1, 2, 2), (F(8, 3), F(4, 3), F(-8, 3))
    corner = lambda v: tuple(x + y for x, y in zip(o, v))
    triangle = [o, corner(a), corner(b)]
    turned = [triangle[x] for x in (1, 2, 0)]
    general = [(F(0), F(1, 8), F(-1, 4)), (F(7, 4), F(-3, 8), F(1, 2)), (F(-5, 8), F(2), F(3, 4)), (F(3, 8), F(-3, 2), F(-9, 4))]
    makers = [
        ("two", [1, 1], [0, 2], [3, 1, 2], triangle),
        ("three", [2, 1], [2, 1], [4, 1, 6], triangle),
        ("four", [1, 2, 1], [1, 0, 1], [8, 1, 3], triangle),
        ("four-pair", [1, 3], [2, 0], [5, 2, 1], turned),
        ("four-single", [1, 1, 2], [2, 0, 2], [1, 6, 7], turned),
        ("five", [1, 3, 1], [2, 1, 2], [2, 8, 1], triangle),
        ("five-wide", [2, 1, 2], [1, 2, 1], [6, 3, 7], turned),
        ("five-large", [4, 1], [0, 1], [9, 1, 4], triangle),
        ("five-small", [1, 1, 3], [0, 2, 0], [7, 2, 5], turned),
        ("six", [1, 3, 2], [0, 1, 0], [8, 6, 1], triangle),
        ("six-large", [5, 1], [2, 0], [3, 4, 9], turned),
        ("seven", [6, 1], [1, 2], [2, 7, 3], triangle),
        ("general-five", [1, 1, 3], [3, 0, 1], [6, 1, 2, 7], general),
        ("general-six", [1, 3, 2], [2, 0, 1], [8, 5, 6, 1], general),
        ("general-seven", [2, 1, 3, 1], [1, 3, 2, 3], [5, 7, 1, 4], general),
    ]
    return {maker[0]: maker for maker in makers}


def molecule(name):
    return Molecule(*molecules()[name])


# ---- models of parts B and B2 ----------------------------------------------------------------------
def all_models():
    """name -> (source file, molecule), in the order of the file. One determinant in several forms has one molecule."""
    chosen = {
        "response.json": {
            "rhf-2-2": "four", "uhf-closed": "four", "rhf-core": "five", "rhf-residual": "five-wide", "uhf-closed-residual": "five-wide",
            "rhf-dropped": "five-small", "rhf-all-frozen": "three", "uhf-3-2": "five", "uhf-3-2-core": "five-large",
            "uhf-unequal-cores": "five-small", "uhf-residual": "five-wide", "uhf-no-beta": "four-pair", "uhf-beta-frozen": "five-large",
            "uhf-no-alpha-virtual": "four-single", "uhf-no-virtual": "two", "uhf-all-frozen": "three", "uhf-dropped": "five",
            "scf-uhf-dropped": "general-six", "scf-rhf-dropped": "general-five", "scf-uhf-degenerate": "general-seven"},
        "rohf-response.json": {
            "rohf-3-1-core": "five-wide", "rohf-unequal-cores": "six", "rohf-degenerate": "five-wide",
            "rohf-no-virtual": "four-single", "rohf-singles-only": "four",
            "rohf-dropped": "six-large", "rohf-two-dropped": "seven", "rohf-residual": "five", "rohf-dropped-residual": "five-small",
            "rohf-no-closed-residual": "four-pair", "rohf-no-virtual-residual": "four", "rohf-all-frozen": "three",
            "rohf-closed-no-virtual": "two", "rohf-closed": "five", "rohf-closed-dropped": "five-small", "rohf-closed-residual": "five-wide",
            "scf-rohf-dropped": "general-six"}}
    return {name: (file, where) for file, models in chosen.items() for name, where in models.items()}


# What the models are for.
EMPTY = {"rhf-all-frozen", "uhf-all-frozen", "uhf-no-virtual", "rohf-all-frozen", "rohf-closed-no-virtual"}  # no correlation part
NO_DOUBLES = EMPTY | {"rohf-singles-only", "rohf-no-virtual-residual"}  # no stream
TWO_DROPPED = {"rohf-two-dropped", "scf-uhf-degenerate"}  # two dropped modes, all others one or none
EQUAL_LEVELS = {"rohf-degenerate", "scf-uhf-degenerate"}  # four pairs of equal levels
RESIDUAL = {"uhf-dropped", "rohf-all-frozen"}  # not stationary, besides those with this word in the name
UNEQUAL = {"uhf-3-2-core", "uhf-unequal-cores", "uhf-residual", "uhf-dropped", "rohf-dropped", "rohf-residual",
           "rohf-dropped-residual", "rohf-two-dropped"}  # numbers of active pairs of alpha and beta that differ, with doubles of opposite spins
SAME = (("rhf-2-2", "uhf-closed"), ("rhf-residual", "uhf-closed-residual"), ("rhf-core", "rohf-closed"), ("rhf-dropped", "rohf-closed-dropped"))
DIFFERENT = (("rhf-residual", "rohf-closed-residual"),)


class Data:
    """The numbers of a model that the contraction needs, over functions: P, D, F of each spin, Omega_c, M_c. The
    record of the source file is `source`. Fractions in exact models, otherwise the working precision."""

    def __init__(self, name, source):
        file, where = all_models()[name]
        self.name, self.file, self.source = name, file, source
        m, r, x = SOURCES[file].read_model(name, source)
        k = m.k
        self.m, self.r, self.exact = m, r, m.digits is None
        self.cast = (lambda a: a) if self.exact else reals
        self.zero = F(0) if self.exact else mpf(0)
        half = lambda blocks: [[[y / 2 for y in row] for row in blocks[0]]] * 2
        self.p = x.density * 2 if m.paired() else x.density
        self.f = x.fock * 2 if m.paired() else x.fock
        self.d = half(x.relaxed) if m.paired() else x.relaxed
        self.omega_c, self.truncation_c = x.omega, x.truncation
        for p, f in zip(self.p, self.f):
            self.omega_c = combine(self.omega_c, times(p, f, p), 1, -1)
            self.truncation_c = combine(self.truncation_c, times(f, p), 1, -2)
        self.dropped = len(m.modes["dropped"][0])
        self.where, self.molecule = where, molecule(where)
        require(self.molecule.k == k, f"{name}: the functions of the molecule")
        self.c = [self.cast(c) for c in m.orbitals]
        self.metric = self.cast(m.overlap)


def spin_orbital(m, x):
    return divmod(x, m.kr)


class Pairs:
    """Products of two orbitals over the pairs p >= q of functions, as integers: (P Q|R S) = scale L_PQ G L_RS."""

    def __init__(self, data):
        m = data.m
        if data.exact:
            top = math.lcm(*(x.denominator for c in data.c for row in c for x in row))
            self.scale, whole = F(1, top**2), lambda x: x.numerator * (top // x.denominator)
        else:
            bits = mpmath.mp.prec + 64
            self.scale, whole = mpmath.ldexp(mpf(1), -2 * bits), lambda x: int(mpmath.ldexp(x, bits))
        self.columns = [[[whole(x) for x in column] for column in flip(c)] for c in data.c]
        self.lines, self.k = {}, range(m.k)

    def __call__(self, s, p, q):
        if (s, p, q) not in self.lines:
            a, b = self.columns[s][p], self.columns[s][q]
            self.lines[s, p, q] = self.lines[s, q, p] = [a[x] * b[y] + (a[y] * b[x] if x != y else 0) for x in self.k for y in range(x + 1)]
        return self.lines[s, p, q]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def doubles_of(m, amplitudes):
    """The unique doubles as [((s, i), (t, j), (s', a), (t', b)), x]."""
    return [(tuple(spin_orbital(m, x) for x in down + up), y) for (down, up), y in amplitudes.items() if len(down) == 2 and y]


def divided(data):
    """The unique doubles from the levels: antisymmetric integrals over differences of levels, for the orbitals of
    the model, in which f is diagonal inside the spaces."""
    m, lines = data.m, Pairs(data)
    table = full(m.unique, m.k, lambda x: x if data.exact else real(x))
    pairs = [(p, q) for p in range(m.k) for q in range(p + 1)]
    g = [[table[p][q][r][s] for r, s in pairs] for p, q in pairs]
    holes, particles = ([s * m.kr + p for s in SPINS for p in m.active(s)[w]] for w in (0, 1))
    halves, out = {}, {}

    def charge(i, a, j, b):
        (s, i), (u, a), (t, j), (v, b) = (spin_orbital(m, x) for x in (i, a, j, b))
        if s != u or t != v:
            return data.zero
        if (s, i, a) not in halves:
            line = lines(s, i, a)
            halves[s, i, a] = [dot(line, row) for row in g]
        return dot(halves[s, i, a], lines(t, j, b)) * lines.scale**2

    level = lambda x: m.levels[x // m.kr][x % m.kr]
    for (i, j), (a, b) in itertools.product(itertools.combinations(holes, 2), itertools.combinations(particles, 2)):
        if i // m.kr + j // m.kr == a // m.kr + b // m.kr:
            out[(i, j), (a, b)] = (charge(i, a, j, b) - charge(i, b, j, a)) / (level(i) + level(j) - level(a) - level(b))
    return out


# ---- first way: places added, then spin orbitals ------------------------------------------------------
class Added:
    """RSP-EQ-009 with RSP-EQ-008 term by term. The places of every integral are added to derivatives with respect to
    nuclear coordinates first; these are carried to spin orbitals and contracted with antisymmetric integrals there.
    No weight over functions. The pair density is the slope of the last two-electron term with respect to every
    unique integral, divided by the number of its different images."""

    def __init__(self, data, amplitudes, components=None):
        m, self.data, self.lines = data.m, data, Pairs(data)
        self.t = doubles_of(m, amplitudes)
        self.occupied = [range(n) for n in m.n]
        side = [times(data.metric, c) for c in data.c]
        inside = lambda a, s: times(flip(side[s]), a, side[s])
        self.d = [inside(a, s) for s, a in enumerate(data.d)]
        self.w = inside(data.omega_c, 0)
        for s in SPINS:
            require(self.near(times(data.c[s], self.d[s], flip(data.c[s])), data.d[s]), f"{data.name}: D has a part outside the orbitals")
        require(self.near(times(data.c[0], self.w, flip(data.c[0])), data.omega_c), f"{data.name}: Omega has a part outside the orbitals")
        self.fock = [times(flip(c), f, c) for c, f in zip(data.c, data.f)]
        self.terms = {term: [[data.zero] * 3 for _ in data.molecule.nuclei] for term in TERMS}
        self.prepare_modes()
        for a, d in components or itertools.product(data.molecule.nuclei, DIRECTIONS):
            self.component(a, d)
        self.density = self.slopes() if self.t else None

    def near(self, a, b):
        return peak(combine(a, b, 1, -1)) <= (0 if self.data.exact else mpf(10) ** (20 - DIGITS))

    def prepare_modes(self):
        """X_c of both spins together and X of the reference, projected on the dropped modes; C over the kept ones."""
        data, m = self.data, self.data.m
        if not data.dropped:
            return
        (self.kept, u), (self.lost, v) = ((m.modes[w][0], data.cast(m.modes[w][1])) for w in ("kept", "dropped"))
        self.u, self.v = u, v
        self.over = [times(flip(u), c) for c in data.c]
        self.rows = [[[2 * y for y in row] for row in times(flip(v), f, columns(c, n))] if n else [[] for _ in self.lost]
                     for f, c, n in zip(data.f, data.c, self.occupied)]
        self.rows_c = times(flip(v), data.truncation_c, data.metric, data.c[0])

    def component(self, a, d):
        data, m, terms = self.data, self.data.m, self.terms
        s, h, g = data.molecule.added(a, d)
        size, one = range(m.kr), F(1, UNIT) if data.exact else mpf(1) / UNIT
        h_mo = [times(flip(c), h, c) for c in data.c]
        s_mo = [times(flip(c), s, c) for c in data.c]
        put = lambda kind, name, x: terms[kind, name][a].__setitem__(d, x * one)
        put("reference", "one_electron", sum((h_mo[t][i][i] for t in SPINS for i in self.occupied[t]), data.zero))
        put("correlation", "one_electron", sum((self.d[t][p][q] * h_mo[t][p][q] for t in SPINS for p in size for q in size), data.zero))
        put("reference", "overlap", -sum((self.fock[t][i][j] * s_mo[t][i][j] for t in SPINS for i in self.occupied[t] for j in self.occupied[t]), data.zero))
        put("correlation", "overlap", -sum((self.w[p][q] * s_mo[0][p][q] for p in size for q in size), data.zero))
        lines, halves = self.lines, {}

        def integral(t, p, q, u, r, w):
            if (t, p, q) not in halves:
                line = lines(t, p, q)
                halves[t, p, q] = halves[t, q, p] = [dot(line, row) for row in g]
            return dot(halves[t, p, q], lines(u, r, w))

        factor = lines.scale**2
        reference = sum(integral(t, i, i, u, j, j) - (integral(t, i, j, t, i, j) if t == u else 0)
                        for t in SPINS for i in self.occupied[t] for u in SPINS for j in self.occupied[u])
        put("reference", "two_electron", reference * factor / 2)
        separable = data.zero
        for t in SPINS:
            for p in size:
                for q in range(p + 1):
                    x = self.d[t][p][q] * (1 if p == q else 2)
                    if x:
                        separable += x * sum(integral(t, p, q, u, j, j) - (integral(t, p, j, t, j, q) if t == u else 0)
                                             for u in SPINS for j in self.occupied[u])
        put("correlation", "two_electron_separable", separable * factor)
        rest = data.zero
        for ((s1, i), (s2, j), (s3, b), (s4, c)), x in self.t:
            y = (integral(s1, i, b, s2, j, c) if s1 == s3 else 0) - (integral(s1, i, c, s2, j, b) if s1 == s4 else 0)
            rest += 2 * x * y
        put("correlation", "two_electron_nonseparable", rest * factor)
        if data.dropped:
            # C' has the part U_d V outside the kept space, V = (u_d S^x u_k) (u_k C) / (s_k - s_d)
            move = [[x / (k - l) for x, k in zip(row, self.kept)] for row, l in zip(times(flip(self.v), s, self.u), self.lost)]
            parts = [times(move, c) for c in self.over]
            put("reference", "truncation", sum((x * y for rows, part in zip(self.rows, parts) for v, w in zip(rows, part) for x, y in zip(v, w)), data.zero))
            put("correlation", "truncation", sum((x * y for v, w in zip(self.rows_c, parts[0]) for x, y in zip(v, w)), data.zero))

    def slopes(self):
        out, lines, data = {}, self.lines, self.data
        pairs = [(p, q) for p in range(data.m.k) for q in range(p + 1)]
        for x, bra in enumerate(pairs):
            for y, ket in enumerate(pairs[: x + 1]):
                total = data.zero
                for ((s1, i), (s2, j), (s3, b), (s4, c)), t in self.t:
                    for ok, one, two, sign in ((s1 == s3, (s1, i, b), (s2, j, c), 1), (s1 == s4, (s1, i, c), (s2, j, b), -1)):
                        if ok:
                            one, two = lines(*one), lines(*two)
                            value = one[x] * two[y] + (one[y] * two[x] if x != y else 0)
                            if value:
                                total += 2 * sign * t * value
                images = len({tuple((bra + ket)[z] for z in g) for g in IMAGES})
                out[bra + ket] = total * lines.scale**2 / images
        return out


# ---- second way: each place for itself -----------------------------------------------------------------
class Placed:
    """Every place of every ordered integral is contracted for itself and added to the function that stands there; the
    functions are added to shells and nuclei at the very end. The Hartree-Fock energy and its change with D are the
    quadratic function E[P] of the densities, for derivative integrals in place of integrals: E[P] and half of
    E[P + D] - E[P - D]. The amplitudes are those of part A's general way, for orbitals turned at random in which f is
    not diagonal, all ordered ones, both terms of <IJ||AB> written out. The change of the retained space solves a linear
    equation in modes turned at random inside the kept and inside the dropped ones, without a difference of
    eigenvalues. Always 200 digits or more."""

    def __init__(self, data, general):
        self.data, m = data, data.m
        self.molecule = data.molecule
        p, d, f = ([reals(a) for a in blocks] for blocks in (data.p, data.d, data.f))
        plus, minus = ([combine(a, b, 1, sign) for a, b in zip(p, d)] for sign in (1, -1))
        self.terms = {}
        self.one("one_electron", p, plus, minus)
        self.overlap(p, f)
        self.two("reference", "two_electron", self.quadratic(p))
        up, down = self.quadratic(plus), self.quadratic(minus)
        self.two("correlation", "two_electron_separable", {quad: (up[quad] - down[quad]) / 2 for quad in up})
        weight = self.amplitude_weights(general)
        self.two("correlation", "two_electron_nonseparable", weight)
        self.density = None if weight is None else {
            key: sum(weight[tuple(key[x] for x in g)] for g in IMAGES) / 8 for key in keys(m.k)}
        self.truncation(p, f)

    def nuclei(self, functions, centers=None):
        """From functions through shells to nuclei."""
        mol = self.molecule
        shells = [[sum((functions[mu][d] for mu in range(first, first + size)), mpf(0)) for d in DIRECTIONS]
                  for first, size in zip(mol.first, mol.sizes)]
        return [[(sum((x[d] for x, home in zip(shells, mol.homes) if home == a), mpf(0)) + (centers[a][d] if centers else 0)) / UNIT
                 for d in DIRECTIONS] for a in mol.nuclei]

    def matrix(self, kinds, weight):
        """sum W_pq (p|O|q)^x; the operator centers with the attraction."""
        mol, k = self.molecule, range(self.molecule.k)
        functions, centers = zeros(mol.k, 3), zeros(len(mol.nuclei), 3)
        for d, p, q in itertools.product(DIRECTIONS, k, k):
            w = weight[p][q]
            for kind in kinds:
                functions[p][d] += w * mol.one[kind][d][p][q]
                functions[q][d] += w * mol.one[kind][d][q][p]
                if kind == "attraction":
                    for a in mol.nuclei:
                        centers[a][d] += w * mol.centers[a][d][p][q]
        return self.nuclei(functions, centers)

    def one(self, name, p, plus, minus):
        parts = [self.matrix(("kinetic_energy", "attraction"), combine(*blocks)) for blocks in (p, plus, minus)]
        self.terms["reference", name] = parts[0]
        self.terms["correlation", name] = combine(parts[1], parts[2], mpf(1) / 2, mpf(-1) / 2)

    def overlap(self, p, f):
        whole = combine(*(times(a, b, a) for a, b in zip(p, f)))
        minus = lambda a: [[-x for x in row] for row in a]
        self.terms["reference", "overlap"] = minus(self.matrix(("overlap",), whole))
        self.terms["correlation", "overlap"] = minus(self.matrix(("overlap",), reals(self.data.omega_c)))

    def quadratic(self, p):
        """The factors of the integrals in 1/2 sum P P (pq|rs) - 1/2 sum P P (pr|qs), as they stand."""
        k, total = range(self.molecule.k), combine(*p)
        return {(a, b, c, e): (total[a][b] * total[c][e] - p[0][a][c] * p[0][b][e] - p[1][a][c] * p[1][b][e]) / 2
                for a, b, c, e in itertools.product(k, repeat=4)}

    def two(self, kind, name, weight):
        mol, out = self.molecule, zeros(self.molecule.k, 3)
        for quad, w in (weight or {}).items():
            if w:
                for d in DIRECTIONS:
                    for f, x in zip(quad, mol.of(d, quad)):
                        out[f][d] += w * x
        self.terms[kind, name] = self.nuclei(out)

    def amplitude_weights(self, general):
        """1/2 sum t_IJ^AB [(IA|JB) - (IB|JA)] over all ordered spin orbitals, turned."""
        if not general.doubles:
            return None
        k = range(self.molecule.k)
        c = [flip(times(reals(a), t)) for a, t in zip(self.data.m.orbitals, general.turn)]
        half = {}
        for (i, j, a, b), t in general.doubles.items():
            for one, two, sign in (((i, a), (j, b), 1), ((i, b), (j, a), -1)):
                if one[0][0] == one[1][0]:
                    block = half.setdefault(two, zeros(len(k), len(k)))
                    x, y = (c[s][p] for s, p in one)
                    for p in k:
                        z = sign * t * x[p] / 2
                        for q in k:
                            block[p][q] += z * y[q]
        out = dict.fromkeys(itertools.product(k, repeat=4), mpf(0))
        for two, block in half.items():
            x, y = (c[s][p] for s, p in two)
            for r, s in itertools.product(k, repeat=2):
                z = x[r] * y[s]
                for p, q in itertools.product(k, repeat=2):
                    out[p, q, r, s] += block[p][q] * z
        return out

    def truncation(self, p, f):
        data, m = self.data, self.data.m
        if not data.dropped:
            for kind in ("reference", "correlation"):
                self.terms[kind, "truncation"] = [[mpf(0)] * 3 for _ in self.molecule.nuclei]
            return
        numbers, metric = Numbers(f"modes/{m.name}"), reals(m.overlap)
        u, v = (times(reals(m.modes[w][1]), turned_real(len(m.modes[w][0]), numbers)) for w in ("kept", "dropped"))
        kept, lost = times(flip(u), metric, u), times(flip(v), metric, v)
        places = list(itertools.product(range(len(lost)), range(len(kept))))
        # Q S_kk - S_dd Q = N; the change of the kept space along x is the same equation with u_d S^x u_k
        rows = [[(kept[b][j] if a == i else 0) - (lost[i][a] if b == j else 0) for a, b in places] for i, j in places]
        reference = combine(*(times(x, y) for x, y in zip(f, p)), 2, 2)
        for kind, matrix in (("reference", reference), ("correlation", reals(data.truncation_c))):
            right = times(flip(v), matrix, u)
            found, q = solve(rows, [right[i][j] for i, j in places]), zeros(len(lost), len(kept))
            for (i, j), x in zip(places, found):
                q[i][j] = x
            self.terms[kind, "truncation"] = self.matrix(("overlap",), times(v, q, flip(u)))


# ---- a third calculation: the equations of the formulation -------------------------------------------------
class Canonical:
    """RSP-EQ-020 to RSP-EQ-026 in the order of the design, for numbers of any kind: pairs of shells M >= N, the stream of
    RSP-EQ-024 for one M, canonical quartets with their multiplicity, blocks taken whole and contracted place by place.
    `density` has the whole square of `fill` for each pair M, N, also the elements (KL) > (MN) that no quartet reads. The
    steps are those of the design, the use of its scratch arrays is not. Compared with the results in fractions or with 200
    digits; with few bits it stands for a program."""

    def __init__(self, data, amplitudes, cast):
        m, mol = data.m, data.molecule
        self.data, self.mol, self.closed, self.k = data, mol, m.paired(), m.k
        table = lambda a: [[cast(x) for x in row] for row in a]
        self.p, self.d, self.f = ([table(a) for a in blocks] for blocks in (data.p, data.d, data.f))
        self.omega_c, self.truncation_c = table(data.omega_c), table(data.truncation_c)
        self.sets = 1 if self.closed else 2
        if self.closed:  # the matrices of the sum, handed over as such
            self.total, self.change = (table([[2 * x for x in row] for row in a[0]]) for a in (data.p, data.d))
        else:
            self.total, self.change = combine(*self.p), combine(*self.d)
        self.c = [table(c) for c in data.c[: self.sets]]
        self.one = cast(F(1)) if data.exact else cast(mpf(1))
        self.t = spin_blocks(m, {key: cast(x) for key, x in amplitudes.items()})
        self.zero = self.one * 0
        self.terms = {term: [[self.zero] * 3 for _ in mol.nuclei] for term in TERMS}
        self.density = {} if any(self.t.values()) else None
        self.pairs()
        self.quartets()
        self.modes(cast)

    def add(self, term, functions, d, values):
        """One product for every place, to the nucleus of its function."""
        for f, x in zip(functions, values):
            self.terms[term][self.mol.home[f]][d] += x

    def pairs(self):
        mol, one = self.mol, self.one / UNIT
        reference = combine(*(times(p, f, p) for p, f in zip(self.p, self.f)))
        for a, b in canonical_pairs(mol):
            many = 1 if a == b else 2
            for p, q in itertools.product(mol.block(a), mol.block(b)):
                for d in DIRECTIONS:
                    for kind, w1, w2, name, sign in (
                            ("kinetic_energy", self.total, self.change, "one_electron", 1), ("attraction", self.total, self.change, "one_electron", 1),
                            ("overlap", reference, self.omega_c, "overlap", -1)):
                        places = mol.one[kind][d][p][q], mol.one[kind][d][q][p]
                        for which, w in (("reference", w1[p][q]), ("correlation", w2[p][q])):
                            self.add((which, name), (p, q), d, [sign * many * w * x * one for x in places])
                    for a_nucleus in mol.nuclei:
                        x = mol.centers[a_nucleus][d][p][q] * one
                        self.terms["reference", "one_electron"][a_nucleus][d] += many * self.total[p][q] * x
                        self.terms["correlation", "one_electron"][a_nucleus][d] += many * self.change[p][q] * x

    def separable(self, p, q, r, s):
        """RSP-EQ-021 and its form for a closed shell, RSP-EQ-023: without and with one D."""
        big, dd = self.total, self.change
        first, second = big[p][q] * big[r][s] / 2, (dd[p][q] * big[r][s] + big[p][q] * dd[r][s]) / 2
        for a, b, part in ((big, dd, 8),) if self.closed else ((a, b, 4) for a, b in zip(self.p, self.d)):
            first -= (a[p][r] * a[q][s] + a[p][s] * a[q][r]) / part
            second -= (b[p][r] * a[q][s] + a[p][r] * b[q][s] + b[p][s] * a[q][r] + a[p][s] * b[q][r]) / part
        return first, second

    def quartets(self):
        mol, one = self.mol, self.one / UNIT
        for a in range(len(mol.sizes)):
            stream = None if self.density is None else half_transformed(self.t, self.c, mol.block(a), self.zero)
            for b in range(a + 1):
                block = {}
                for p, q in itertools.product(mol.block(a), mol.block(b)) if stream else ():
                    block[p, q] = second_pair(stream, self.c, p, q, range(mol.first[a] + mol.sizes[a]), self.closed, self.zero)
                    self.density |= {(p, q, r, s): x for r, row in enumerate(block[p, q]) for s, x in enumerate(row)}
                for c, e in canonical_pairs(mol, (a, b)):
                    many = 2 ** ((a != b) + (c != e) + ((a, b) != (c, e)))
                    for p, q, r, s in itertools.product(*(mol.block(x) for x in (a, b, c, e))):
                        weights = [*self.separable(p, q, r, s), block[p, q][r][s] if stream else 0]
                        for d in DIRECTIONS:
                            values = mol.of(d, (p, q, r, s))
                            for term, w in zip(TWO, weights):
                                self.add(term, (p, q, r, s), d, [many * w * x * one for x in values])

    def modes(self, cast):
        data, mol = self.data, self.mol
        if not data.dropped:
            return
        (kept, u), (lost, v) = ((modes[0], [[cast(x) for x in row] for row in modes[1]]) for modes in (data.m.modes[w] for w in ("kept", "dropped")))
        reference = combine(*(times(flip(v), f, p, u) for f, p in zip(self.f, self.p)))
        parts = ("reference", reference, 2), ("correlation", times(flip(v), self.truncation_c, u), 1)
        for a, d in itertools.product(mol.nuclei, DIRECTIONS):
            s = [[x * (self.one / UNIT) for x in row] for row in mol.added(a, d)[0]]
            change = times(flip(v), s, u)
            for kind, matrix, factor in parts:
                total = self.zero
                for i, j in itertools.product(range(len(lost)), range(len(kept))):
                    total += matrix[i][j] / (cast(kept[j]) - cast(lost[i])) * change[i][j]
                self.terms[kind, "truncation"][a][d] = factor * total


TWO = ("reference", "two_electron"), ("correlation", "two_electron_separable"), ("correlation", "two_electron_nonseparable")


def canonical_pairs(mol, last=None):
    """Pairs of shells M >= N, up to and with `last`, in the order M (M + 1) / 2 + N."""
    out = [(a, b) for a in range(len(mol.sizes)) for b in range(a + 1)]
    return out if last is None else out[: out.index(last) + 1]


def spin_blocks(m, amplitudes, magnitudes=False):
    """(s, t) -> {(i, a, j, b): t}, every ordered double of the four combinations of spins; for a closed shell the one block
    (0, 0) of 2 t_ij^ab - t_ij^ba. With magnitudes in, sums of magnitudes out: no sign, and 2 |t_ij^ab| + |t_ij^ba|."""
    size, out = m.kr, {}
    if m.paired():
        x, y = 2, (1 if magnitudes else -1)
        bare = {}
        for (down, up), t in amplitudes.items():
            if len(down) == 2 and down[0] < size <= down[1]:
                bare[down[0], up[0], down[1] - size, up[1] - size] = t
        return {(0, 0): {(i, a, j, b): x * t + y * bare[i, b, j, a] for (i, a, j, b), t in bare.items()}}
    for (down, up), t in amplitudes.items():
        if len(down) == 2:
            for i, j, sign in ((*down, 1), (*down[::-1], -1)):
                for a, b, other in ((*up, 1), (*up[::-1], -1)):
                    s, r = i // size, j // size
                    if (a // size, b // size) == (s, r):
                        out.setdefault((s, r), {})[i % size, a % size, j % size, b % size] = (1 if magnitudes else sign * other) * t
    return out


def half_transformed(blocks, c, first, zero):
    """B of RSP-EQ-024 for mu in one shell and every nu: {(spin, j, b): {mu: [nu]}}."""
    out, k = {}, range(len(c[0]))
    for (s, r), block in blocks.items():
        by_pair = {}
        for (i, a, j, b), t in block.items():
            by_pair.setdefault((j, b), []).append((i, a, t))
        for (j, b), entries in by_pair.items():
            rows = out.setdefault((r, j, b), {mu: [zero] * len(k) for mu in first})
            for mu in first:
                # one index carried over, then the other one, in both assignments
                over_i, over_a = {}, {}
                for i, a, t in entries:
                    over_i[a] = over_i.get(a, zero) + c[s][mu][i] * t
                    over_a[i] = over_a.get(i, zero) + c[s][mu][a] * t
                for nu in k:
                    one = sum((c[s][nu][a] * x for a, x in over_i.items()), zero)
                    two = sum((c[s][nu][i] * x for i, x in over_a.items()), zero)
                    rows[mu][nu] += (one + two) / 2
    return out


def second_pair(stream, c, p, q, last, closed, zero):
    """The second line of RSP-EQ-024 for one pair of functions: the average of the two triangles."""
    out = [[zero] * len(last) for _ in last]
    for (r, j, b), rows in stream.items():
        x = rows[p][q]
        for mu in last:
            y = x * c[r][mu][j]
            for nu in last:
                out[mu][nu] += y * c[r][nu][b]
    return [[(out[mu][nu] + out[nu][mu]) / (1 if closed else 2) for nu in last] for mu in last]


# ---- scales of the budgets -----------------------------------------------------------------------------------
def source_scales(data, kind):
    """The scales of D, Omega_c and M_c in the source file as matrices: {name: (D of each spin, Omega_c, M_c) or None}."""
    k, out = data.m.k, {}
    cast = lambda text: kind(F(text))

    def square(values):
        a, values = zeros(k, k), iter(values)
        for p in range(k):
            for q in range(p + 1):
                a[p][q] = a[q][p] = cast(next(values))
        return a

    for name in ("binary32", "wider", "solution"):
        block = data.source["scales"][name]
        if block is None:
            out[name] = None
            continue
        relaxed = [square(x) for x in block["relaxed"]]
        if len(relaxed) == 1:  # the scale of the sum over the spins
            relaxed = [[[x / 2 for x in row] for row in relaxed[0]]] * 2
        out[name] = relaxed, square(block["energy_weighted_correlation"]), flip([[cast(x) for x in column] for column in block["truncation_correlation"]])
    return out


def amplitude_errors(data, amplitudes, kind):
    """64 K (L / gamma) M / |Delta| for each unique double: "Tests of part A", returned amplitudes, in units of e."""
    m = data.m
    levels = [[kind(x) for x in row] for row in m.levels]
    big_l = max([kind(F(1))] + [abs(x) for row in levels for x in row])
    big_m = max([big_l] + [abs(kind(x)) for x in m.unique.values()])
    gaps = [levels[s][a] - levels[s][i] for s in SPINS for i in range(m.n[s]) for a in range(m.n[s], m.kr)]
    gaps += [levels[s][i] - levels[s][o] for s in SPINS for o in m.frozen[s] for i in m.active(s)[0]]
    level = lambda x: levels[x // m.kr][x % m.kr]
    return {key: 64 * m.k * big_l / min(gaps) * big_m / abs(sum(map(level, key[0])) - sum(map(level, key[1]))) for key in amplitudes}


def table_of(kind, a):
    return [[abs(kind(x)) for x in row] for row in a]


def scales(data, amplitudes, kind=real):
    """See the header. |w| is formed with the magnitudes of all factors, both spins added, and the sums run over the
    canonical quartets of shells with their multiplicity and over the places of each integral."""
    m, mol, k, zero = data.m, data.molecule, data.m.k, kind(F(0))
    p, d, f = ([table_of(kind, a) for a in blocks] for blocks in (data.p, data.d, data.f))
    given, c = source_scales(data, kind), [table_of(kind, a) for a in data.c[: 1 if m.paired() else 2]]
    factor = 64 * k
    sizes = {key: abs(kind(x)) for key, x in amplitudes.items() if len(key[0]) == 2}
    weights = {"pair_density": sizes, "pair_density_amplitudes": amplitude_errors(data, sizes, kind) if sizes else {}}

    def pair_density(t):
        blocks, out = spin_blocks(m, t, True), {}
        for a in range(k):
            stream = half_transformed(blocks, c, [a], zero)
            for b in range(a + 1):
                rows = second_pair(stream, c, a, b, range(k), m.paired(), zero)
                for r in range(a + 1):
                    for s in range((b if r == a else r) + 1):
                        out[a, b, r, s] = rows[r][s]
        return out

    ns = {name: pair_density(t) for name, t in weights.items()} if sizes else None
    reference = combine(*(times(a, b, a) for a, b in zip(p, f)))

    def one(kinds, w):
        out = [[zero] * 3 for _ in mol.nuclei]
        for a, b in canonical_pairs(mol):
            for x, y in itertools.product(mol.block(a), mol.block(b)):
                many = (1 if a == b else 2) * w[x][y] / UNIT
                for d_, name in itertools.product(DIRECTIONS, kinds):
                    out[mol.home[x]][d_] += many * abs(mol.one[name][d_][x][y])
                    out[mol.home[y]][d_] += many * abs(mol.one[name][d_][y][x])
                    for nucleus in mol.nuclei if name == "attraction" else ():
                        out[nucleus][d_] += many * abs(mol.centers[nucleus][d_][x][y])
        return out

    def two(weight):
        out = [[zero] * 3 for _ in mol.nuclei]
        for a, b in canonical_pairs(mol):
            for x, y in canonical_pairs(mol, (a, b)):
                many = 2 ** ((a != b) + (x != y) + ((a, b) != (x, y)))
                for quad in itertools.product(*(mol.block(z) for z in (a, b, x, y))):
                    w = many * weight(*quad) / UNIT
                    if w:
                        for d_ in DIRECTIONS:
                            for function, x_ in zip(quad, mol.of(d_, quad)):
                                out[mol.home[function]][d_] += w * abs(x_)
        return out

    def separable(change):
        total, moved = combine(*p), combine(*change)
        return lambda x, y, r, s: (moved[x][y] * total[r][s] + total[x][y] * moved[r][s]) / 2 + sum(
            (b[x][r] * a[y][s] + a[x][r] * b[y][s] + b[x][s] * a[y][r] + a[x][s] * b[y][r]) for a, b in zip(p, change)) / 4

    kinds = ("kinetic_energy", "attraction")
    multiple = lambda a: [[factor * x for x in row] for row in a]
    modes = ModeScales(data, kind)
    pair = lambda name: (lambda *quad: ns[name][key_of(*quad)])
    none = [[zero] * 3 for _ in mol.nuclei]
    out = {"pair_density": None, "pair_density_amplitudes": None}
    if ns:
        out = {"pair_density": [factor * x for _, x in sorted(ns["pair_density"].items())],
               "pair_density_amplitudes": [x for _, x in sorted(ns["pair_density_amplitudes"].items())]}
    out["reference"] = {
        "one_electron": multiple(one(kinds, combine(*p))), "two_electron": multiple([[x / 2 for x in row] for row in two(separable(p))]),
        "overlap": multiple(one(("overlap",), reference)), "truncation": modes.reference}
    out["correlation"] = {
        "one_electron": multiple(one(kinds, combine(*d))), "two_electron_separable": multiple(two(separable(d))),
        "two_electron_nonseparable": multiple(two(pair("pair_density"))) if ns else none,
        "overlap": multiple(one(("overlap",), table_of(kind, data.omega_c))), "truncation": modes.correlation}
    for name, block in given.items():
        out[name] = block and {
            "one_electron": one(kinds, combine(*block[0])), "two_electron_separable": two(separable(block[0])),
            "two_electron_nonseparable": two(pair("pair_density_amplitudes")) if ns and name != "solution" else none,
            "overlap": one(("overlap",), block[1]), "truncation": modes.numerator(block[2])}
    return out


class ModeScales:
    """The terms of the dropped modes by the rules of part B, at e = 2^-23 for every type, in units of e. S^(A) is the sum of
    exact numbers; in its product with u' the magnitudes of the places are added in place of its own."""

    def __init__(self, data, kind):
        m, mol, zero = data.m, data.molecule, kind(F(0))
        self.reference = self.correlation = self.none = [[zero] * 3 for _ in mol.nuclei]
        self.dropped = data.dropped
        if not data.dropped:
            return
        self.e = e = kind(F(1, 2**23))
        Given.rounding = 64 * m.k * e
        once = lambda a: [[Given(kind(x), e * abs(kind(x))) for x in row] for row in a]
        (kept, u), (lost, v) = ((modes[0], once(modes[1])) for modes in (m.modes[w] for w in ("kept", "dropped")))
        kept, lost = ([kind(x) for x in values] for values in (kept, lost))
        self.u, self.v = (table_of(kind, m.modes[w][1]) for w in ("kept", "dropped"))
        self.divisors = [[Given(x - y, e * (abs(x) + abs(y))) for x in kept] for y in lost]
        reference = combine(*(times(flip(v), once(f), once(p), u) for f, p in zip(data.f, data.p)))
        correlation = times(flip(v), once(data.truncation_c), u)
        self.change, k = [], range(m.k)
        for a in mol.nuclei:
            row = []
            for d in DIRECTIONS:
                one = mol.one["overlap"][d]
                size = [[kind(F((mol.home[p] == a) * abs(one[p][q]) + (mol.home[q] == a) * abs(one[q][p]), UNIT)) for q in k] for p in k]
                value = [[kind(F((mol.home[p] == a) * one[p][q] + (mol.home[q] == a) * one[q][p], UNIT)) for q in k] for p in k]
                left = [[Given(sum(v[p][i].x * value[p][q] for p in k), sum((v[p][i].d + Given.rounding * abs(v[p][i].x)) * size[p][q] for p in k))
                         for q in k] for i in range(len(lost))]
                row.append(times(left, u))
            self.change.append(row)
        self.reference = self.sizes(reference, 2)
        self.correlation = self.sizes(correlation, 1)

    def sizes(self, matrix, factor):
        """sum of (n / b) N over the pairs of modes."""
        quotient = [[x / b for x, b in zip(*rows)] for rows in zip(matrix, self.divisors)]
        return [[factor * sum((x * y for rows in zip(quotient, change) for x, y in zip(*rows)), Given(0, 0)).d / self.e for change in row]
                for row in self.change]

    def numerator(self, errors):
        """What errors of the elements of M_c add: |u'| delta M_c |u| through the quotient and the product."""
        if not self.dropped:
            return self.none
        carried = times(flip(self.v), errors, self.u)
        quotient = [[x / (abs(b.x) - b.d) for x, b in zip(*rows)] for rows in zip(carried, self.divisors)]
        return [[sum(x * abs(y.x) for rows in zip(quotient, change) for x, y in zip(*rows)) for change in row] for row in self.change]


# ---- the scales a second time ----------------------------------------------------------------------------------
def second_scales(data, amplitudes):
    """Every scale in binary64 in another way: ordered integrals of functions, each place for itself, one weight for all
    images; the amplitudes as a list of ordered spin orbitals; whole matrices for the modes, with the rule |A| dB + dA |B| +
    64 K e |A||B|; gamma, L, M from part B."""
    m, mol, k, e = data.m, data.molecule, range(data.m.k), 2.0**-23
    size = lambda a: table_of(float, a)
    p, d, f, c = (([size(a) for a in blocks]) for blocks in (data.p, data.d, data.f, data.c))
    factor, given = 64.0 * m.k, {name: second_source(data.source["scales"][name], m.k) for name in ("binary32", "wider", "solution")}
    quads = [(quad, [mol.of(d_, quad) for d_ in DIRECTIONS]) for quad in itertools.product(k, repeat=4)]
    orders = {quad: [tuple(quad[x] for x in g) for g in IMAGES] for quad, _ in quads}

    def two(weight):
        out = zeros(m.k, 3)
        for quad, values in quads:
            w = sum(weight(*image) for image in orders[quad]) / 8 / UNIT
            for d_, row in enumerate(values):
                for function, x in zip(quad, row):
                    out[function][d_] += w * abs(x)
        return collect(out)

    def collect(functions):
        out = zeros(len(mol.nuclei), 3)
        for function, row in enumerate(functions):
            for d_, x in enumerate(row):
                out[mol.home[function]][d_] += x
        return out

    def one(kinds, w):
        out, centers = zeros(m.k, 3), zeros(len(mol.nuclei), 3)
        for x, y, d_ in itertools.product(k, k, DIRECTIONS):
            for name in kinds:
                out[x][d_] += (w[x][y] + w[y][x]) * abs(mol.one[name][d_][x][y]) / UNIT
            for a in mol.nuclei if "attraction" in kinds else ():
                centers[a][d_] += w[x][y] * abs(mol.centers[a][d_][x][y]) / UNIT
        return combine(collect(out), centers)

    total = combine(*p)
    # RSP-EQ-121 with magnitudes, before the average
    straight = lambda first, second: (lambda x, y, r, s: first[2][x][y] * second[2][r][s] + first[0][x][r] * second[0][y][s] + first[1][x][r] * second[1][y][s])
    with_total = lambda blocks: (*blocks, combine(*blocks))
    out = {"pair_density": None, "pair_density_amplitudes": None}
    zero, ns = zeros(len(mol.nuclei), 3), {}
    doubles = {key: x for key, x in amplitudes.items() if len(key[0]) == 2}
    if doubles:
        sizes = Sizes(m, float)
        errors = {key: factor * sizes.big_l / sizes.gap * sizes.big_m
                  / abs(sum(sizes.levels[x // m.kr][x % m.kr] for x in key[1]) - sum(sizes.levels[x // m.kr][x % m.kr] for x in key[0])) for key in doubles}
        for name, values in (("pair_density", {key: factor * abs(float(x)) for key, x in doubles.items()}), ("pair_density_amplitudes", errors)):
            table = dict.fromkeys(itertools.product(k, repeat=4), 0.0)
            for (down, up), x in values.items():
                for i, j in (down, down[::-1]):
                    for a, b in (up, up[::-1]):
                        (s, i_), (r, j_), (u, a_), (v, b_) = (spin_orbital(m, y) for y in (i, j, a, b))
                        if m.paired() and s == r:
                            continue  # 2 |t_ij^ab| + |t_ij^ba| of the bare block, not the difference
                        if (s, r) != (u, v):
                            if m.paired():  # the exchanged amplitude of the bare block, once for both orders
                                for quad in table:
                                    table[quad] += x * c[0][quad[0]][i_] * c[0][quad[1]][a_] * c[0][quad[2]][j_] * c[0][quad[3]][b_]
                            continue
                        for quad in table:
                            table[quad] += (2 if m.paired() else 1) * x * c[s][quad[0]][i_] * c[s][quad[1]][a_] * c[r][quad[2]][j_] * c[r][quad[3]][b_]
            ns[name] = table
            out[name] = [sum(table[image] for image in orders[key]) / 8 for key in keys(m.k)]
    lookup = lambda name: (lambda *quad: ns[name][quad])
    times_factor = lambda a: [[factor * x for x in row] for row in a]
    half = [[[x / 2 for x in row] for row in a] for a in p]
    kinds = ("kinetic_energy", "attraction")
    modes = second_modes(data, given, e, zero)
    out["reference"] = {
        "one_electron": times_factor(one(kinds, total)), "two_electron": times_factor(two(straight(with_total(half), with_total(p)))),
        "overlap": times_factor(one(("overlap",), combine(*(times(a, b, a) for a, b in zip(p, f))))), "truncation": modes["reference"]}
    out["correlation"] = {
        "one_electron": times_factor(one(kinds, combine(*d))), "two_electron_separable": times_factor(two(straight(with_total(d), with_total(p)))),
        "two_electron_nonseparable": two(lookup("pair_density")) if ns else zero,
        "overlap": times_factor(one(("overlap",), size(data.omega_c))), "truncation": modes["correlation"]}
    for name, block in given.items():
        out[name] = block and {
            "one_electron": one(kinds, combine(*block[0])), "two_electron_separable": two(straight(with_total(block[0]), with_total(p))),
            "two_electron_nonseparable": two(lookup("pair_density_amplitudes")) if ns and name != "solution" else zero,
            "overlap": one(("overlap",), block[1]), "truncation": modes[name]}
    return out


def second_source(block, k):
    """The scales of the source file read again: D of both spins, Omega_c, M_c."""
    if block is None:
        return None
    place = lambda p, q: max(p, q) * (max(p, q) + 1) // 2 + min(p, q)
    square = lambda values, share=1: [[float(values[place(p, q)]) / share for q in range(k)] for p in range(k)]
    sets = block["relaxed"]
    return ([square(sets[0], 3 - len(sets)), square(sets[-1], 3 - len(sets))], square(block["energy_weighted_correlation"]),
            [[float(block["truncation_correlation"][q][p]) for q in range(k)] for p in range(k)])


def second_modes(data, given, e, zero):
    m, mol, k = data.m, data.molecule, range(data.m.k)
    if not data.dropped:
        return dict.fromkeys(("reference", "correlation", *given), zero)
    rounding = 64 * m.k * e
    plain = lambda a: [[float(x) for x in row] for row in a]
    size = lambda a: [[abs(x) for x in row] for row in a]
    once = lambda a: (plain(a), [[e * abs(float(x)) for x in row] for row in a])

    def product(a, b, magnitude=None):
        left = magnitude or size(a[0])
        out = combine(times(left, b[1]), times(a[1], size(b[0])))
        return times(a[0], b[0]), combine(out, times(left, size(b[0])), 1, rounding)

    (kept, u), (lost, v) = ((modes[0], once(modes[1])) for modes in (m.modes[w] for w in ("kept", "dropped")))
    turn = lambda a: (flip(a[0]), flip(a[1]))
    parts = [product(product(product(turn(v), once(x)), once(y)), u) for x, y in zip(data.f, data.p)]
    sums = {"reference": tuple(combine(*(part[w] for part in parts), 2, 2) for w in (0, 1)),
            "correlation": product(product(turn(v), once(data.truncation_c)), u)}
    bottom = [[(float(x) - float(y), e * (abs(float(x)) + abs(float(y)))) for x in kept] for y in lost]
    out = {name: zeros(len(mol.nuclei), 3) for name in ("reference", "correlation", *given)}
    pairs = list(itertools.product(range(len(lost)), range(len(kept))))
    for a, d in itertools.product(mol.nuclei, DIRECTIONS):
        one, value, places = mol.one["overlap"][d], zeros(m.k, m.k), zeros(m.k, m.k)
        for x, y in itertools.product(k, repeat=2):
            for function, z in ((x, one[x][y]), (y, one[y][x])):
                if mol.home[function] == a:
                    value[x][y] += z / UNIT
                    places[x][y] += abs(z) / UNIT
        # (u' S) u with |S| replaced by the sum over the places in the first product
        first = times(flip(v[0]), value), combine(times(flip(v[1]), places), times(size(flip(v[0])), places), 1, rounding)
        change = product(first, u)
        for name in ("reference", "correlation"):
            for i, j in pairs:
                (b, db), (n, dn), (c, dc) = bottom[i][j], (sums[name][0][i][j], sums[name][1][i][j]), (change[0][i][j], change[1][i][j])
                q = n / b
                dq = (dn + abs(q) * db) / (abs(b) - db) + rounding * abs(q)
                out[name][a][d] += (abs(q) * dc + abs(c) * dq + rounding * abs(q * c)) / e
        for name, block in given.items():
            if block:
                carried = times(size(flip(v[0])), block[2], size(u[0]))
                out[name][a][d] = sum(carried[i][j] / (abs(bottom[i][j][0]) - bottom[i][j][1]) * abs(change[0][i][j]) for i, j in pairs)
    return out


def scale_lists(x):
    """name -> list of numbers, for comparisons."""
    out = {}
    for name, block in x.items():
        for term, values in block.items() if isinstance(block, dict) else [("", block)]:
            if values is not None:
                out[name, term] = [y for row in values for y in row] if isinstance(values[0], list) else list(values)
    return out


def second_derivation(data, amplitudes, written):
    """What is written against the second derivation: 6e-6 of the number, 1e-9 of the largest one of its list and 1e-30."""
    second = second_scales(data, amplitudes)
    one, two = scale_lists(written), scale_lists(second)
    require(list(one) == list(two) and all((written[name] is None) == (second[name] is None) for name in second), f"{data.name}: which scales there are")
    for name, values in two.items():
        require(len(one[name]) == len(values), f"{data.name}: the number of scales, {name}")
        top = max(values, default=0.0)
        for x, y in zip(one[name], values):
            require(abs(float(F(x)) - y) <= 6e-6 * abs(y) + 1e-9 * top + 1e-30, f"{data.name}: the second derivation of the scales, {name}")


def rounded(x, bits):
    """An input rounded once, to nearest: a fraction directly, not numerator and denominator first."""
    if isinstance(x, F):
        return mpmath.mp.make_mpf(mpmath.libmp.from_rational(x.numerator, x.denominator, bits, "n"))
    with mpmath.workprec(bits):
        return +x


def trial(data, amplitudes, results, scale, bits, build=False):
    """The formulas in the order of the design with few bits, inputs rounded once, against the budgets. The largest share. With
    `build`, F comes from h, the integrals and P with plain sums in the same precision; the budgets do not count this error."""
    share, e, cast = 0.0, F(1, 2 ** (bits - 1)), lambda x: rounded(x, bits)
    with mpmath.workprec(bits):
        if build:
            data = copy.copy(data)
            data.f = focks([[cast(x) for x in row] for row in data.m.h], full(data.m.unique, data.m.k, cast),
                           [[[cast(x) for x in row] for row in p] for p in data.p])
        way = Canonical(data, amplitudes, cast)
    for (kind, name), rows in results.terms.items():
        for a, d in itertools.product(data.molecule.nuclei, DIRECTIONS):
            error, limit = abs(real(rows[a][d]) - way.terms[kind, name][a][d]), real(e) * real(scale[kind][name][a][d])
            require(error <= limit, f"{data.name}: {bits} bits leave the budget of {kind} {name}")
            share = max(share, float(error / limit) if limit else 0.0)
    limits = dict(zip(keys(data.m.k), scale["pair_density"] or ()))
    for quad, x in (way.density or {}).items():
        error, limit = abs(real(results.density[key_of(*quad)]) - x), real(e) * real(limits[key_of(*quad)])
        require(error <= limit, f"{data.name}: {bits} bits leave the budget of the pair density")
        share = max(share, float(error / limit) if limit else 0.0)
    return share


def changed_inputs(data, amplitudes, results, scale):
    """D, Omega_c, M_c and the amplitudes moved by their own budgets in binary32 or, without one, in binary64, with random signs:
    the terms move by at most the scales of a run that computes them, and by more than a thousandth of the largest one. A test
    of the size of these scales for one choice of signs, not of every error that they allow, nor of the budget of a test."""
    name, power = ("binary32", 23) if scale["binary32"] else ("wider", 52)
    if not scale[name]:
        return
    e, numbers = mpf(2) ** -power, Numbers(f"signs/{data.name}")
    sign = lambda: 1 if numbers.integer(0, 1) else -1
    blocks, moved = source_scales(data, real)[name], copy.copy(data)
    moved.exact, moved.zero, moved.cast = False, mpf(0), reals

    def symmetric(a, errors):
        out = reals(a)
        for p in range(len(a)):
            for q in range(p + 1):
                out[p][q] = out[q][p] = out[p][q] + sign() * e * errors[p][q]
        return out

    moved.d = [symmetric(a, x) for a, x in zip(data.d, blocks[0])] if not data.m.paired() else [symmetric(data.d[0], blocks[0][0])] * 2
    moved.omega_c = symmetric(data.omega_c, blocks[1])
    moved.truncation_c = [[real(x) + sign() * e * y for x, y in zip(*rows)] for rows in zip(data.truncation_c, blocks[2])]
    errors = amplitude_errors(data, amplitudes, real) if amplitudes else {}
    t = {key: real(x) + sign() * e * errors[key] for key, x in amplitudes.items()}
    if data.m.paired():  # one bare block: the other amplitudes follow from it
        size = data.m.kr
        t = {key: x for key, x in t.items() if key[0][0] < size <= key[0][1]}
    way = Canonical(moved, t, real)
    for term in CORRELATION:
        limits, found = scale[name][term], []
        for a, d in itertools.product(data.molecule.nuclei, DIRECTIONS):
            change, limit = abs(way.terms["correlation", term][a][d] - real(results.terms["correlation", term][a][d])), e * real(limits[a][d])
            require(change <= limit * (1 + mpf(10) ** -4) + mpf(10) ** -180, f"{data.name}: the scale of computed inputs, {term}")
            found.append(float(change / limit) if limit else 0.0)
        require(max(found) > 1e-3 or not any(x for row in limits for x in row), f"{data.name}: a scale of computed inputs is too wide, {term}")


# ---- checks ------------------------------------------------------------------------------------------------------
def inputs(data):
    """D, Omega_c and M_c, which all calculations share, against RSP-EQ-002 and RSP-EQ-026 over functions: b = sum over the spins of
    Theta C^T + 2 F D + 2 G[D] P is M_c, and (C C^T b + b^T C C^T) / 4 is Omega_c. D has no trace."""
    m, limit = data.m, 0 if data.exact else mpf(10) ** (20 - DIGITS)
    g = full(m.unique, m.k, lambda x: x if data.exact else real(x))
    theta = [data.cast(a) for a in data.r.theta]
    b = omega = zeros(m.k, m.k)
    for s, field in enumerate(focks(zeros(m.k, m.k), g, data.d)):
        one = combine(times(theta[s], flip(data.c[s])), combine(times(data.f[s], data.d[s]), times(field, data.p[s]), 2, 2))
        half = times(data.c[s], flip(data.c[s]), one)
        b, omega = combine(b, one), combine(omega, combine(half, flip(half)))
        require(abs(sum(x[p] for p, x in enumerate(times(data.d[s], data.metric)))) <= limit, f"{data.name}: the trace of D")
    for one, two, what in ((b, data.truncation_c, "M_c"), ([[x / 4 for x in row] for row in omega], data.omega_c, "Omega_c")):
        require(peak(combine(one, two, 1, -1)) <= limit * (1 + peak(two)), f"{data.name}: {what} of the source")


def operators(data, part, results):
    """An exact model with operators on determinants: the derivative integrals of each nuclear coordinate in place of h and
    the repulsion. <0|H^x|0> is the sum of the one- and the two-electron term of the reference, 2 <0|H^x|Phi_D> the last
    two-electron term: 1/2 against 1/4 in the energy of the doubles."""
    m, mol = data.m, data.molecule
    pairs = [(p, q) for p in range(m.k) for q in range(p + 1)]
    for a, d in itertools.product(mol.nuclei, DIRECTIONS):
        _, h, two = mol.added(a, d)
        h = [[F(x, UNIT) for x in row] for row in h]
        unique = {bra + ket: F(two[x][y], UNIT) for x, bra in enumerate(pairs) for y, ket in enumerate(pairs[: x + 1])}
        moved = copy.copy(part)
        moved.h, moved.repulsion = [times(flip(c), h, c) for c in m.orbitals], Repulsion(full(unique, m.k), m.k)
        moved.unit = F(1, moved.repulsion.scale * part.scale**4)
        image, terms = moved.hamiltonian(part.reference), results.terms
        require(inner(part.reference, image) == terms["reference", "one_electron"][a][d] + terms["reference", "two_electron"][a][d],
                f"{data.name}: the reference with operators")
        doubles = sum((x * image.get(bits, 0) for bits, x in part.phi.items() if len(part.places[bits][0]) == 2), F(0))
        require(2 * doubles == terms["correlation", "two_electron_nonseparable"][a][d], f"{data.name}: the amplitudes with operators")


def same(data, one, two, exactly=False):
    """Two ways: every term, every element of the pair density. To 180 digits, absolute below 1 and relative above, or as equal
    fractions."""
    limit = mpf(10) ** (20 - DIGITS)

    def near(x, y, what):
        require(x == y if exactly else abs(real(x) - real(y)) <= limit * (1 + abs(real(x))), f"{data.name}: the ways differ in {what}")

    for term in TERMS:
        for x, y in zip(one.terms[term], two.terms[term], strict=True):
            for u, v in zip(x, y, strict=True):
                near(u, v, " ".join(term))
    require((one.density is None) == (two.density is None), f"{data.name}: whether there is a pair density")
    for quad, x in (two.density or {}).items():
        near(one.density[key_of(*quad)], x, f"the pair density {quad}")


def third(data, amplitudes, results):
    """The equations of the formulation against the results, equal fractions in exact models, and the elements of the stream: for
    each pair of shells M >= N every pair of functions of the shells up to M, both orders and also behind (MN)."""
    way, mol = Canonical(data, amplitudes, F if data.exact else real), data.molecule
    same(data, results, way, data.exact)
    if way.density is not None:
        shell, k = mol.shell, range(data.m.k)
        require(set(way.density) == {(p, q, r, s) for p, q, r, s in itertools.product(k, repeat=4) if shell[p] >= max(shell[x] for x in (q, r, s))},
                f"{data.name}: the elements of the stream")


def turned_levels(data, amplitudes, results):
    """Orbitals turned inside every pair of equal active levels, the amplitudes with them: the turned amplitudes are those of
    the turned orbitals, and no result changes; with the amplitudes left as they are the pair density changes. Every pair
    has an angle of its own: one angle for all can be a symmetry of the model, which leaves the amplitudes as they are."""
    m, near = data.m, 0 if data.exact else mpf(10) ** (20 - DIGITS)
    turns, angles, pairs = [data.cast(unit(m.kr)) for _ in SPINS], ((3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25)), 0
    for s, space in ((s, space) for s in SPINS for space in m.active(s)):
        for p, q in itertools.combinations(space, 2):
            if abs(m.levels[s][p] - m.levels[s][q]) <= near:
                (cosine, sine), = data.cast([[F(x, angles[pairs][2]) for x in angles[pairs][:2]]])
                turns[s][p][p], turns[s][p][q], turns[s][q][p], turns[s][q][q] = cosine, -sine, sine, cosine
                pairs += 1
    require(pairs == (4 if data.name in EQUAL_LEVELS else 0), f"{data.name}: the equal levels")
    if not pairs:
        return
    ordered = {}
    for (down, up), x in amplitudes.items():
        ordered |= {(down, up): x, (down[::-1], up): -x, (down, up[::-1]): -x, (down[::-1], up[::-1]): x}
    parts = lambda x: [(x - x % m.kr + p, row[x % m.kr]) for p, row in enumerate(turns[x // m.kr]) if row[x % m.kr]]
    moved, t = copy.copy(data), {}
    for down, up in amplitudes:
        t[down, up] = sum((x * y * z * w * ordered.get(((i, j), (a, b)), 0)
                           for (i, x), (j, y), (a, z), (b, w) in itertools.product(*map(parts, down + up))), data.zero)
    moved.c = [times(c, turn) for c, turn in zip(data.c, turns)]
    again = divided(moved)
    require(set(again) == set(t) and all(abs(again[key] - x) <= near for key, x in t.items()), f"{data.name}: the turned amplitudes")
    third(moved, t, results)
    wrong = Canonical(moved, amplitudes, F if data.exact else real).density
    require(max(abs(real(x - results.density[key_of(*quad)])) for quad, x in wrong.items()) > 1e-5, f"{data.name}: the turned levels show nothing")


def general_doubles(data, general, amplitudes):
    """The amplitudes of part A's linear equations against those from the levels."""
    found = {key: x for key, x in general.amplitudes().items() if len(key[0]) == 2}
    require(set(found) == set(amplitudes) and all(abs(real(x) - found[key]) <= mpf(10) ** (20 - DIGITS) for key, x in amplitudes.items()),
            f"{data.name}: the amplitudes")


def sum_rules(data, results, scale):
    """RSP-EQ-027: the sum over the nuclei of each term, exactly or to 180 digits; a component is zero exactly where its scale is;
    an element of the pair density with the scale zero is zero."""
    mol, limit = data.molecule, 0 if data.exact else mpf(10) ** (20 - DIGITS)
    for kind, name in TERMS:
        rows = results.terms[kind, name]
        require(all(abs(sum(row[d] for row in rows)) <= limit for d in DIRECTIONS), f"{data.name}: the sum of the forces of {kind} {name}")
        for a, d in itertools.product(mol.nuclei, DIRECTIONS):
            x, y = rows[a][d], scale[kind][name][a][d]
            require((y == 0) == (x == 0), f"{data.name}: a zero of {kind} {name}")
    if results.density:
        for x, y in zip((results.density[key] for key in keys(data.m.k)), scale["pair_density"]):
            require(y > 0 or x == 0, f"{data.name}: a zero of the pair density")


def purpose(data, amplitudes, results):
    """Every model shows what it is there for."""
    name, m = data.name, data.m
    size = lambda term: max(abs(real(x)) for row in results.terms[term] for x in row)
    correlation, doubles = [term for term in TERMS if term[0] == "correlation"], any(amplitudes.values())
    active = [len(m.active(s)[0]) * len(m.active(s)[1]) for s in SPINS]
    require((name in EMPTY) == all(size(term) == 0 for term in correlation), f"{name}: no correlation part")
    require((name in NO_DOUBLES) == (not doubles) == (results.density is None), f"{name}: the doubles")
    require(data.dropped == (2 if name in TWO_DROPPED else "dropped" in name), f"{name}: the number of dropped modes")
    require((data.dropped > 0) == (size(("reference", "truncation")) > 0), f"{name}: the dropped modes")
    require(m.stationary != ("residual" in name or name in RESIDUAL), f"{name}: the residual")
    if name not in EMPTY:
        for term in correlation:
            expected = term[1] != "two_electron_nonseparable" or doubles
            require(size(term) > mpf(10) ** -5 or not expected or term[1] == "truncation" and not data.dropped, f"{name}: a term that is too small, {term[1]}")
    opposite = {} if m.paired() else spin_blocks(m, amplitudes).get((0, 1), {})
    if m.n[0] != m.n[1] and opposite:  # t of alpha-beta read as beta-alpha gives other numbers
        require(max(abs(real(x - opposite.get((j, b, i, a), 0))) for (i, a, j, b), x in opposite.items()) > 1e-5, f"{name}: the exchange of the spins")
        require((name in UNEQUAL or name.startswith("scf-")) == (active[0] != active[1]), f"{name}: the sizes of the spins")
    if name in ("uhf-unequal-cores", "rohf-unequal-cores"):
        require(len(m.frozen[0]) != len(m.frozen[1]), f"{name}: the cores")
    if name == "uhf-beta-frozen":
        require(doubles and m.n[1] and not m.active(1)[0], f"{name}: one spin without active orbitals")
    if name in ("rohf-singles-only", "rohf-no-virtual-residual"):
        require(max(peak(r) for r in data.r.correction) > 0, f"{name}: no singles")


def written_total(data, x):
    """The total as it is written against the sum of the ten terms as they are written."""
    parts = [molecule_record(data.molecule)["nuclear"]] + [rows for kind in ("reference", "correlation") for rows in x["gradient"][kind].values()]
    limit = 0 if data.exact else F(1, 10 ** (DIGITS - 20))
    require(len(parts) == 10, f"{data.name}: the number of terms")
    for a, d in itertools.product(data.molecule.nuclei, DIRECTIONS):
        require(abs(sum(F(rows[a][d]) for rows in parts) - F(x["gradient"]["total"][a][d])) <= limit * (1 + abs(F(x["gradient"]["total"][a][d]))),
                f"{data.name}: the total")


def between(records):
    """One determinant in two forms, with the same molecule: the same numbers for RHF and UHF, also at a residual, and for a
    closed shell as ROHF if it is stationary; other ones at a residual."""
    parts = lambda x: (x["gradient"], x["pair_density"], x["energy_weighted_correlation"], x["truncation_correlation"], x["molecule"],
                       x["amplitudes"]["alpha_beta"])
    for one, two in SAME:
        if one in records and two in records:
            require(parts(records[one]) == parts(records[two]), f"{one}, {two}: one determinant in two forms")
    for one, two in DIFFERENT:
        if one in records and two in records:
            (x, y) = (records[name]["gradient"] for name in (one, two))
            require(x["reference"] == y["reference"] and records[one]["molecule"] == records[two]["molecule"], f"{one}, {two}: the reference")
            change = max(abs(F(u) - F(v)) for rows in zip(x["total"], y["total"]) for u, v in zip(*rows))
            require(change > F(1, 1000), f"{one}, {two}: the residual changes nothing")


def second_nuclear_scale(mol):
    """64 K sum of the magnitudes of GRD-EQ-001 again, in binary64: every pair of nuclei once, counted at both ends."""
    out = zeros(len(mol.nuclei), 3)
    for a, b in itertools.combinations(mol.nuclei, 2):
        apart = [float(x) - float(y) for x, y in zip(mol.positions[a], mol.positions[b])]
        for d, x in enumerate(apart):
            size = 64.0 * mol.k * mol.charges[a] * mol.charges[b] * abs(x) / math.hypot(*apart) ** 3
            out[a][d] += size
            out[b][d] += size
    return out


def molecule_checks(mol, written):
    """Structure, the nuclear term against differences of the repulsion energy, its scale as it is written against a second
    derivation."""
    mol.conditions()
    for x, y in zip(written["nuclear_scale"], second_nuclear_scale(mol), strict=True):
        for u, v in zip(x, y, strict=True):
            require(abs(float(F(u)) - v) <= 6e-6 * v, f"{mol.name}: the scale of the nuclear repulsion")
    for x, y in zip(mol.nuclear()[0], mol.nuclear_differences()):
        for u, v in zip(x, y):
            require(abs(real(u) - v) <= mpf(10) ** -140, f"{mol.name}: the nuclear repulsion")


def wrong_homes(homes):
    """Maps from shells to nuclei that a program could use by mistake."""
    n = range(len(homes))
    out = {f"the shell modulo {size}": [homes[s % size] for s in n] for size in (1, 2, 3)}
    out["the shell before"] = [homes[max(s - 1, 0)] for s in n]
    out["the next shell"] = [homes[(s + 1) % len(homes)] for s in n]
    out["the last shell first"] = homes[::-1]
    out["the nuclei in the order of their first shells"] = [list(dict.fromkeys(homes)).index(home) for home in homes]
    out["the last shell with the nucleus of the one before"] = homes[:-1] + homes[-2:-1]
    return out


def shell_sizes():
    """What the molecules show together. Every wrong rule gives another map for at least one molecule: modulo two needs three
    shells on three nuclei, modulo three needs four shells."""
    chosen = [molecule(name) for name in used_molecules(all_models())]
    require({size for mol in chosen for size in mol.sizes} == {1, 2, 3, 4, 5, 6}, "the sizes of the shells")
    require(any(len(mol.homes) > len(set(mol.homes)) for mol in chosen), "several shells on one nucleus")
    require({min(set(mol.nuclei) - set(mol.homes)) for mol in chosen if len(mol.nuclei) == 3} == {0, 1, 2}, "the place of the nucleus without a shell")
    require(any(len(set(mol.homes)) == len(mol.homes) == 3 for mol in chosen) and any(len(mol.homes) > 3 for mol in chosen),
            "three shells on three nuclei, and four shells")
    for rule in wrong_homes([0, 0]):
        require(any(wrong_homes(mol.homes)[rule] != mol.homes for mol in chosen), f"the maps from shells to nuclei do not exclude {rule}")


# ---- one model ------------------------------------------------------------------------------------------------------
def load():
    """The records of the source files, whose own checks are those of parts B and B2. No name in both, each model in its file."""
    out, chosen = {}, all_models()
    for name, part in SOURCES.items():
        with open(FOLDER / name, encoding="utf-8") as file:
            try:
                data = json.load(file)
                found = [(model["name"], model) for model in data["models"]]
                require(data["format"] == part.FORMAT and data["version"] == part.VERSION, f"the format of {name}")
            except (KeyError, TypeError, ValueError) as error:
                raise Fault(f"{name}: a malformed file: {error!r}") from error
        names = [model for model, _ in found]
        require(len(set(names) | set(out)) == len(names) + len(out), f"{name}: a name of a model twice")
        require({model for model, (file, _) in chosen.items() if file == name} <= set(names), f"{name}: a model is missing")
        out |= dict(found)
    return out


def run(name, source):
    precision(DIGITS)
    data = Data(name, source)
    amplitudes, general = divided(data), General(data.m)
    inputs(data)
    general_doubles(data, general, amplitudes)
    results = Added(data, amplitudes)
    same(data, results, Placed(data, general))
    third(data, amplitudes, results)
    turned_levels(data, amplitudes, results)
    text = f"{name}: exact"
    if data.exact:
        part = Exact(data.m)
        require({key: x for key, x in part.amplitudes().items() if len(key[0]) == 2} == amplitudes, f"{name}: the amplitudes with operators")
        require(part.correction() == data.r.correction, f"{name}: D(0) of the source")
        operators(data, part, results)
    scale = scales(data, amplitudes)
    if not data.exact:
        text = f"{name}: 200 digits; the repetition uses {repeated(name, source, data, amplitudes, results, scale):.0e} of what is allowed"
    sum_rules(data, results, scale)
    purpose(data, amplitudes, results)
    done = record(data, amplitudes, results, scales_record(scale))
    written_total(data, done)
    check_scales(data, amplitudes, done["scales"])
    second_derivation(data, amplitudes, done["scales"])
    changed_inputs(data, amplitudes, results, scale)
    given, built = (max(trial(data, amplitudes, results, scale, bits, build) for bits in (24, 53)) for build in (False, True))
    return done, f"{text}; the ways agree; {given:.1e} of a budget used with 24 and 53 bits, {built:.1e} if F is formed with them"


def repeated(name, source, data, amplitudes, results, scale):
    """The second way with 240 digits from the same numbers of the source: at most 1/1000 of the budgets of 512 bits."""
    precision(REPEATED)
    again = Data(name, source)
    t, way, ratio = divided(again), Placed(again, General(again.m)), 0.0
    errors = amplitude_errors(data, amplitudes, real)
    tasks = [(x, t[key], errors[key]) for key, x in amplitudes.items()]
    tasks += [(results.density[key], way.density[key], y) for key, y in zip(keys(data.m.k), scale["pair_density"])]
    tasks += [(x, y, z) for kind, term in TERMS for rows in zip(results.terms[kind, term], way.terms[kind, term], scale[kind][term]) for x, y, z in zip(*rows)]
    for x, y, limit in tasks:
        if limit:
            ratio = max(ratio, float(abs(x - y) / (limit * UNIT_512) * 1000))
    require(ratio <= 1, f"{name}: the repetition")
    precision(DIGITS)
    return ratio


# ---- the file --------------------------------------------------------------------------------------------------------
def molecule_record(mol):
    below = lambda a: [a[p][q] for p in range(mol.k) for q in range(p)]
    nuclear, size = mol.nuclear()
    rows = lambda a, write: [[write(x) for x in row] for row in a]
    return {
        "name": mol.name, "functions": mol.k, "shells": mol.sizes, "shell_nuclei": mol.homes, "charges": mol.charges, "positions": rows(mol.positions, number),
        "nuclear": rows(nuclear, number), "nuclear_scale": rows([[64 * mol.k * x for x in row] for row in size], six),
        "overlap": [below(a) for a in mol.one["overlap"]], "kinetic_energy": [below(a) for a in mol.one["kinetic_energy"]],
        "attraction": mol.one["attraction"], "attraction_centers": [[low_triangle(a) for a in center] for center in mol.centers[:-1]],
        "repulsion": [[x for key in keys(mol.k) for x in mol.two[d][key][:3]] for d in DIRECTIONS]}


def scales_record(scale):
    short = lambda rows: [[six(x) for x in row] for row in rows]
    return {name: block if block is None else {term: short(rows) for term, rows in block.items()} if isinstance(block, dict)
            else [six(x) for x in block] for name, block in scale.items()}


def record(data, amplitudes, results, scale):
    m, plain = data.m, lambda rows: [[number(x) for x in row] for row in rows]
    listed = {name: [] for name in (("alpha_beta",) if m.paired() else PAIRS)}
    for (down, up), x in sorted(amplitudes.items()):
        name = "_".join(NAMES[p // m.kr] for p in down)
        if name in listed:
            listed[name].append([*(p % m.kr for p in down + up), number(x)])
    nuclear, terms = data.molecule.nuclear()[0], results.terms
    if not data.exact:
        nuclear = reals(nuclear)
    total = [[sum((terms[term][a][d] for term in TERMS), nuclear[a][d]) for d in DIRECTIONS] for a in data.molecule.nuclei]
    return {
        "name": data.name, "source": data.file, "molecule": data.where, "exact": data.exact, "amplitudes": listed,
        "energy_weighted_correlation": [number(x) for x in low_triangle(data.omega_c)],
        "truncation_correlation": by_column(data.truncation_c) if data.dropped else None,
        "pair_density": None if results.density is None else [number(results.density[key]) for key in keys(m.k)],
        "gradient": {kind: {name: plain(terms[kind, name]) for name in names} for kind, names in (("reference", REFERENCE), ("correlation", CORRELATION))}
        | {"total": plain(total)},
        "scales": scale}


def text_of(content):
    chosen, models = content
    return layout({"format": FORMAT, "version": VERSION, "digits": DIGITS, "repeated_digits": REPEATED,
                   "generator": "tools/reference/mp2-gradient-oracle.py", "unit": f"1/{UNIT}", "molecules": chosen, "models": models}) + "\n"


def used_molecules(names):
    used = {all_models()[name][1] for name in names}
    return [name for name in molecules() if name in used]


def run_molecule(name):
    precision(DIGITS)
    mol = molecule(name)
    written = molecule_record(mol)
    molecule_checks(mol, written)
    return written


def generate(jobs, only=None):
    shell_sizes()
    names, sources, found = [name for name in all_models() if not only or name in only], load(), {}
    with ProcessPoolExecutor(jobs) as pool:
        waiting = {name: pool.submit(run, name, sources[name]) for name in reversed(names)}
        chosen = list(pool.map(run_molecule, used_molecules(names)))
        for name in names:
            found[name], text = waiting[name].result()
            print(text, file=sys.stderr, flush=True)
    between(found)
    return chosen, [found[name] for name in names]


# ---- checking a file ----------------------------------------------------------------------------------------------------
class Read:
    """The results of a record."""

    def __init__(self, data, x):
        k, nuclei = data.m.k, len(data.molecule.nuclei)

        def rows(values):
            require(len(values) == nuclei and all(len(row) == 3 for row in values), f"{data.name}: the shape of a term")
            return [[cast(y) for y in row] for row in values]

        cast = F if data.exact else (lambda text: real(F(text)))
        self.terms, self.density = {(kind, name): rows(x["gradient"][kind][name]) for kind, name in TERMS}, None
        if x["pair_density"] is not None:
            require(len(x["pair_density"]) == len(keys(k)), f"{data.name}: the length of the pair density")
            self.density = {key: cast(y) for key, y in zip(keys(k), x["pair_density"])}


def check_scales(data, amplitudes, written):
    """The scales formed again are the same text: in binary64, and with 200 digits if that can decide a digit. The text of
    the file has no part in this choice."""
    found = scales(data, amplitudes, float)
    if doubtful(scale_lists(found)):
        found = scales(data, amplitudes, real)
    require(layout(scales_record(found)) == layout(written), f"{data.name}: a scale")
    return found


def check_model(name, x, source):
    try:
        precision(DIGITS)
        data = Data(name, source)
        amplitudes, general, results = divided(data), General(data.m), Read(data, x)
        found = record(data, amplitudes, results, x["scales"])
        if not data.exact:  # a sum of rounded numbers may differ in the last places
            for new, old in zip(found["gradient"]["total"], x["gradient"]["total"], strict=True):
                for d, text in enumerate(old):
                    require(isinstance(text, str) and text == number(real(F(text))) and abs(real(F(text)) - real(F(new[d]))) <= mpf(10) ** (20 - DIGITS),
                            f"{name}: the total")
                    new[d] = text
        require(layout(found) == layout(x), f"{name}: the inputs or the form of the record")
        written_total(data, x)
        scale = check_scales(data, amplitudes, x["scales"])
        second_derivation(data, amplitudes, x["scales"])
        inputs(data)
        general_doubles(data, general, amplitudes)
        same(data, results, Placed(data, general))
        third(data, amplitudes, results)
        turned_levels(data, amplitudes, results)
        sum_rules(data, results, scale)
        purpose(data, amplitudes, results)
    except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError, AttributeError, StopIteration) as error:
        raise Fault(f"{name}: a malformed model: {error!r}") from error


def check(path, jobs):
    with open(path, encoding="utf-8", newline="") as file:
        text = file.read()
    try:
        data = json.loads(text)
    except ValueError as error:
        raise Fault(f"no JSON document: {error}") from error
    require(isinstance(data, dict) and all(isinstance(data.get(name), list) for name in ("models", "molecules")), "the members of the file")
    require(text == text_of((data["molecules"], data["models"])), "the format or the form of the file")
    names, sources = list(all_models()), load()
    require([x.get("name") if isinstance(x, dict) else None for x in data["models"]] == names, "the models of the file")
    shell_sizes()
    with ProcessPoolExecutor(jobs) as pool:
        # the largest models first, so that none of them is left alone at the end
        order = sorted(range(len(names)), key=lambda j: -sources[names[j]]["functions"])
        waiting = [pool.submit(check_model, names[j], data["models"][j], sources[names[j]]) for j in order]
        chosen = list(pool.map(run_molecule, used_molecules(names)))
        for future in waiting:
            future.result()
    require(layout(chosen) == layout(data["molecules"]), "the molecules")
    between(dict(zip(names, data["models"])))
    print(f"mp2-gradient-oracle: {len(names)} models of the contraction hold")


# ---- differences of energies: an experiment of its own, no fixture ------------------------------------------------------
STEP = F(1, 10**10)  # the derivative integrals are large: with 10^-8 the formula misses by up to 2 10^-20, 10^4 times less for each factor of ten


def difference_models():
    return [name for name in all_models() if name.startswith("scf-")]


def run_derivative(name, source, nucleus, d):
    """The sum of the nine electronic terms for one nuclear coordinate against differences of energies: S, h and the integrals
    move along their derivatives with respect to this coordinate, and the orbitals are optimized again at four points. The
    energies come from the iteration and the general amplitude equations alone, no density is formed. 40 digits, fourth order."""
    precision(DIGITS)
    data = Data(name, source)
    terms = Added(data, divided(data), [(nucleus, d)]).terms
    slope = sum(terms[term][nucleus][d] for term in TERMS)
    s, h, two = data.molecule.added(nucleus, d)
    pairs = [(p, q) for p in range(data.m.k) for q in range(p + 1)]
    over = lambda a: [[F(x, UNIT) for x in row] for row in a]
    change = over(s), over(h), {bra + ket: F(two[x][y], UNIT) for x, bra in enumerate(pairs) for y, ket in enumerate(pairs[: x + 1])}
    precision(40)
    first, values = make(SOURCES[data.file].scf_models()[name]), {}
    for step in (-2, -1, 0, 1, 2):
        point = moved_model(first, change, step * STEP)
        iterate(point, 40)
        part = General(point)
        values[step] = part.reference + sum(part.energies())
    energies = [F(source["energies"][x]) for x in ("reference", "singles", "doubles") if x in source["energies"]]
    require(abs(values[0] - real(sum(energies))) < mpf(10) ** -34, f"{name}: another solution of the iteration")
    error = abs((8 * (values[1] - values[-1]) - (values[2] - values[-2])) / (12 * real(STEP)) - slope)
    where = f"{name}, nucleus {nucleus}, direction {'xyz'[d]}"
    require(error <= mpf(10) ** -26, f"{where}: the derivative, {float(error):.1e}")
    return f"{where}: derivative {mpmath.nstr(slope, 12)}, error {float(error):.1e} hartree/bohr"


def differences(jobs, only=None):
    """Every coordinate of every numerical model is a task of its own."""
    sources = load()
    tasks = [(name, sources[name], a, d) for name in difference_models() if not only or name in only
             for a in molecule(all_models()[name][1]).nuclei for d in DIRECTIONS]
    with ProcessPoolExecutor(jobs) as pool:
        for future in [pool.submit(run_derivative, *task) for task in tasks]:
            print(future.result(), flush=True)
