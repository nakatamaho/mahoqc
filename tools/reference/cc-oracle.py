#!/usr/bin/env python3
"""Independent verifier of CCSD and CCSD(T), milestone M9.

docs/verification/cc.md, "Independent verifier". A determinant is a bit pattern
of spin orbitals: orbital p with alpha spin is bit p, with beta spin bit
n_alpha + p. A state is a dictionary from patterns to numbers. Creation and
annihilation operators are applied ONE AT A TIME, each with the parity of the
electrons it passes. For given h, (pq|rs), occupations, frozen numbers and
amplitudes everything follows from the operator definitions:

  CC-EQ-001  reference energy as <0|H|0>, and the Fock matrix
  CC-EQ-002  the cluster operator, exp(T) and exp(-T) by their operator series
  CC-EQ-003  energy, singles and doubles projections of exp(-T) H exp(T) |0>
  CC-EQ-030  the linear equations of T3, as the class-diagonal part of the Fock
             operator acting on triply excited determinants. The numerator W is
             the projection of [V, T2]|0>, V the two-body part of H in normal
             order
  CC-EQ-112  the three expectation values <T2|V|T3>, <T1|V|T3>, <T2|F_ov|T3>.
             The numerator U is defined by the last two: their sum is
             1/36 sum conj(U) t3

and the full CI matrix is <D|H|D'>. This program contains NO working equation:
no dressed integral, no contraction formula of a residual or of a numerator, no
spin block of an equation, no closed-shell formula and no intermediate. It reads
no other MahoQC program. The spin enters only as the label of an orbital.

The series are cut by counting: T raises the excitation level by at least one
and H lowers it by at most two. The projections up to level two thus need only
levels up to four of exp(T)|0>. Nothing is neglected.

Arithmetic is exact (Python integers and fractions). Two kinds of numbers are
not rational or not dyadic and are written as `numeric` records with 170
significant digits, more than the 155 of MPFR with 512 bits: triples energies
(exact fractions, rounded only when written) and full CI roots with the
amplitudes made from their vectors (mpmath, 220 working digits).

Usage:
  cc-oracle.py > modules/cc/tests/data/cc-fixture.txt   regenerate
  cc-oracle.py --check FILE      compare with FILE, and run the self-test
  cc-oracle.py --self-test       facts that do not come from this program
  cc-oracle.py --evaluate FILE   recompute the cases of FILE (`-`: standard
                                 input), for example the data of a run

--evaluate reads cases in the format below, takes every number as the exact
rational number that is written, and prints all results. Numbers are decimal or
hexadecimal floating point (0x1.8p-3) of any length. If the case has result
records, `difference KIND X` gives the largest deviation of each kind from the
recomputed value; the elements that a given kind does not list are zero. A kind
that is not given or not computed is not compared, and neither are the records
`numeric fci` and `numeric solution`: only --check, which compares the text of
the whole file, covers them. Symmetries of the
integrals are required up to the option --symmetry X, default 0, and the
integrals are used as given; for a run in floating point state the limit.
--skip-triples omits the triples. Exit status 0 if the evaluation succeeded; the
caller judges the differences.

Exit status otherwise: 0, 1 for a difference or invalid input, 77 if mpmath is
needed and missing.

Fixture format: one record on a line, the first word being its kind; `#` starts
a comment. X is one number in a `real` case and two, real and imaginary part, in
a `complex` case. S, T are `alpha` or `beta`. Orbitals are numbered from 0 in
each spin, occupied before virtual and frozen first; a and b are numbers in this
same list, thus never below the number of occupied orbitals. Elements that are
not listed are ZERO, for input and results.

  case NAME real|complex            starts a case
  seed N | provenance TEXT | note TEXT
  space S n occupied frozen         one line for each spin
  nuclear r                         E_nuc, one real number
  h S p q X                         one-body elements of spin S
  eri S T p q r s X                 (pq|rs), p and q of spin S, r and s of spin
                                    T; every nonzero element of the pairs alpha
                                    alpha, alpha beta, beta beta
  t1 S i a X                        amplitudes; no frozen i
  t2 S T i j a b X                  i, a of spin S, j, b of T; for equal spins
                                    only i < j, a < b
 results, exact:
  reference r                       E_ref with E_nuc
  fock S p q X
  energy X                          E_CCSD of CC-EQ-003 with E_nuc; at arbitrary
                                    amplitudes it need not be real
  omega1 S i a X | omega2 S T i j a b X    as t1, t2
  w S i j k a b c X | u S i j k a b c X    all spins S: i < j < k, a < b < c
  w S T i j k a b c X | u ...              i, j, a, b of spin S with i < j,
                                    a < b, and k, c of the other spin T. The bra
                                    is <0| i+ j+ k+ c b a
 results, not exact:
  numeric triples doubles|singles|fock X   <T2|V|T3>, <T1|V|T3>, <T2|F_ov|T3>
  numeric triples total r           real part of the sum, CC-EQ-030
  numeric fci N r                   root N, ascending, of the full CI matrix of
                                    the active electrons
  numeric solution root N           the root with the largest weight of the
                                    reference; only for random cases with two
                                    active electrons
  numeric solution t1 ... | numeric solution t2 ...   its CCSD amplitudes
  end NAME COUNT                    number of records from `case` to here,
                                    without this one
"""

import argparse
import itertools
import random
import sys
from fractions import Fraction

try:
    import mpmath
except ImportError:
    mpmath = None

SPINS = ("alpha", "beta")
PAIRS = ((0, 0), (0, 1), (1, 1))
DIGITS = 170


class Complex:
    """A complex number whose parts are integers or fractions."""

    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re, self.im = re, im

    def __add__(self, other):
        if isinstance(other, Complex):
            return Complex(self.re + other.re, self.im + other.im)
        return Complex(self.re + other, self.im)

    __radd__ = __add__

    def __neg__(self):
        return Complex(-self.re, -self.im)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Complex):
            return Complex(
                self.re * other.re - self.im * other.im, self.re * other.im + self.im * other.re
            )
        return Complex(self.re * other, self.im * other)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, Complex):
            size = other.re * other.re + other.im * other.im
            return self * conj(other) * Fraction(1, 1) * (1 / Fraction(size))
        return self * (1 / Fraction(other))

    def __rtruediv__(self, other):
        return Complex(other) / self

    def __eq__(self, other):
        if isinstance(other, Complex):
            return self.re == other.re and self.im == other.im
        return self.re == other and self.im == 0

    __hash__ = None

    def __bool__(self):
        return bool(self.re) or bool(self.im)


def conj(x):
    return Complex(x.re, -x.im) if isinstance(x, Complex) else x


def parts(x):
    return (x.re, x.im) if isinstance(x, Complex) else (x, 0)


# States and operators -------------------------------------------------------


def add_to(out, state, factor=1):
    for pattern, value in state.items():
        out[pattern] = out.get(pattern, 0) + factor * value


def clean(state):
    return {pattern: value for pattern, value in state.items() if value}


def annihilate(state, p):
    below = (1 << p) - 1
    return {
        pattern ^ (1 << p): -value if (pattern & below).bit_count() & 1 else value
        for pattern, value in state.items()
        if pattern >> p & 1
    }


def create(state, p):
    below = (1 << p) - 1
    return {
        pattern | (1 << p): -value if (pattern & below).bit_count() & 1 else value
        for pattern, value in state.items()
        if not pattern >> p & 1
    }


def overlap(bra, ket):
    return sum((conj(value) * ket[p] for p, value in bra.items() if p in ket), 0)


class Model:
    """Input of one case. Keys of the dictionaries are those of the records."""

    def __init__(self, name, is_complex, spaces):
        self.name, self.is_complex, self.spaces = name, is_complex, spaces
        self.seed, self.provenance, self.notes = None, "", []
        self.nuclear = 0
        self.h = ({}, {})
        self.eri = {pair: {} for pair in PAIRS}
        self.t1 = ({}, {})
        self.t2 = {pair: {} for pair in PAIRS}
        self.fci = False

    # Spin orbitals

    def index(self, spin, p):
        return p + (self.spaces[0][0] if spin else 0)

    def orbitals(self):
        return sum(space[0] for space in self.spaces)

    def reference(self):
        """|0> with positive sign."""
        pattern = 0
        for spin, (_, occupied, _) in enumerate(self.spaces):
            for i in range(occupied):
                pattern |= 1 << self.index(spin, i)
        return pattern

    def active(self, spin):
        n, occupied, frozen = self.spaces[spin]
        return range(frozen, occupied), range(occupied, n)

    def spin_of(self, p):
        return int(p >= self.spaces[0][0])

    def prepare(self):
        """Tables of the operators H, F and T in spin orbitals."""
        self.one = {}
        for spin in (0, 1):
            for (p, q), value in self.h[spin].items():
                self.one.setdefault(self.index(spin, q), []).append((self.index(spin, p), value))
        self.integrals = {}
        for (s, t), table in self.eri.items():
            for (p, q, r, u), value in table.items():
                key = (self.index(s, p), self.index(s, q), self.index(t, r), self.index(t, u))
                self.integrals[key] = value
                if s != t:
                    self.integrals[key[2:] + key[:2]] = value
        # H2 = 1/2 sum <PQ|RS> P+ Q+ S R, <PQ|RS> = (PR|QS). The terms (P,Q,R,S)
        # and (Q,P,S,R) are equal, so R < S without the factor 1/2.
        self.two = {}
        for (p, r, q, s), value in self.integrals.items():
            if r < s:
                self.two.setdefault((r, s), {}).setdefault(q, []).append((p, value))
        ref = {self.reference(): 1}
        self.e_ref = self.nuclear + overlap(ref, self.electronic(ref))
        # CC-EQ-001
        occupied = [p for p in range(self.orbitals()) if self.reference() >> p & 1]
        self.fock = {}
        for spin, (n, _, _) in enumerate(self.spaces):
            for p, q in itertools.product(range(n), repeat=2):
                key = self.index(spin, p), self.index(spin, q)
                value = self.h[spin].get((p, q), 0)
                for k in occupied:
                    value += self.integrals.get((*key, k, k), 0)
                    value -= self.integrals.get((key[0], k, k, key[1]), 0)
                if value:
                    self.fock[key] = value
        self.singles = [
            ((self.index(s, i),), (self.index(s, a),), value)
            for s in (0, 1)
            for (i, a), value in self.t1[s].items()
        ]
        # 1/4 sum over all indices = sum over the unique ones
        self.doubles = [
            ((self.index(s, i), self.index(t, j)), (self.index(s, a), self.index(t, b)), value)
            for s, t in PAIRS
            for (i, j, a, b), value in self.t2[s, t].items()
        ]

    # Operators on states

    def electronic(self, state):
        """h and the two-electron operator."""
        out = {}
        for q, column in self.one.items():
            lowered = annihilate(state, q)
            if lowered:
                for p, value in column:
                    add_to(out, create(lowered, p), value)
        for (r, s), table in self.two.items():
            lowered = annihilate(annihilate(state, r), s)
            if lowered:
                for q, column in table.items():
                    raised = create(lowered, q)
                    if raised:
                        for p, value in column:
                            add_to(out, create(raised, p), value)
        return clean(out)

    def hamiltonian(self, state):
        out = self.electronic(state)
        add_to(out, state, self.nuclear)
        return clean(out)

    def one_body(self, table, state):
        out = {}
        for (p, q), value in table.items():
            add_to(out, create(annihilate(state, q), p), value)
        return clean(out)

    def two_body(self, state):
        """V, normal ordered: H - E_ref - (F - <0|F|0>)."""
        out = self.electronic(state)
        add_to(out, self.one_body(self.fock, state), -1)
        reference = self.reference()
        trace = sum((v for (p, q), v in self.fock.items() if p == q and reference >> p & 1), 0)
        add_to(out, state, trace - (self.e_ref - self.nuclear))
        return clean(out)

    def excite(self, holes, particles, state):
        """a_A+ a_B+ .. a_J a_I on a state."""
        for i in holes:
            state = annihilate(state, i)
        for a in reversed(particles):
            state = create(state, a)
        return state

    def cluster(self, terms, state):
        out = {}
        for holes, particles, value in terms:
            add_to(out, self.excite(holes, particles, state), value)
        return clean(out)

    def level(self, pattern):
        return (self.reference() & ~pattern).bit_count()

    def exponential(self, sign, state, highest):
        """The series of exp(sign T); levels above `highest` are dropped."""
        out, term, order = dict(state), state, 0
        while term:
            order += 1
            term = self.cluster(self.singles + self.doubles, term)
            factor = Fraction(sign, order)
            term = {p: factor * v for p, v in term.items() if self.level(p) <= highest}
            add_to(out, term)
        return clean(out)

    # Projections

    def excitations(self, rank):
        """(record key, holes, particles) of all active unique excitations."""
        out = []
        for beta in range(rank + 1):
            alpha = rank - beta
            spins = [0] * alpha + [1] * beta
            if alpha == 1 and beta == 2:
                spins = [1, 1, 0]
            blocks = []
            for spin in sorted(set(spins), key=spins.index):
                occupied, virtual = self.active(spin)
                size = spins.count(spin)
                blocks.append(
                    [
                        (holes, particles)
                        for holes in itertools.combinations(occupied, size)
                        for particles in itertools.combinations(virtual, size)
                    ]
                )
            names = [SPINS[s] for s in (spins if rank == 2 else sorted(set(spins), key=spins.index))]
            for choice in itertools.product(*blocks):
                holes = [i for block in choice for i in block[0]]
                particles = [a for block in choice for a in block[1]]
                out.append(
                    (
                        (*names, *holes, *particles),
                        [self.index(s, i) for s, i in zip(spins, holes)],
                        [self.index(s, a) for s, a in zip(spins, particles)],
                    )
                )
        return out

    def determinant(self, holes, particles):
        """The pattern and the sign of a_A+ a_B+ .. a_J a_I |0>."""
        ((pattern, sign),) = self.excite(holes, particles, {self.reference(): 1}).items()
        return pattern, sign

    def project(self, rank, state):
        out = {}
        for key, holes, particles in self.excitations(rank):
            pattern, sign = self.determinant(holes, particles)
            if state.get(pattern, 0):
                out[key] = sign * state[pattern]
        return out

    def residual(self):
        """CC-EQ-003: energy, singles, doubles."""
        state = self.exponential(1, {self.reference(): 1}, 4)
        state = self.hamiltonian(state)
        state = {p: v for p, v in state.items() if self.level(p) <= 2}
        state = self.exponential(-1, state, 2)
        return state.get(self.reference(), 0), self.project(1, state), self.project(2, state)

    def triples(self):
        """W, U and the expectation values (T2 V T3, T1 V T3, T2 F_ov T3)."""
        ref = {self.reference(): 1}
        t1, t2 = self.cluster(self.singles, ref), self.cluster(self.doubles, ref)
        source = self.two_body(t2)
        add_to(source, self.cluster(self.doubles, self.two_body(ref)), -1)
        w = self.project(3, source)
        excitations = self.excitations(3)
        places = [self.determinant(holes, particles) for _, holes, particles in excitations]
        # Fock elements between active orbitals of one class, and f_IA
        classes = {}
        for spin in (0, 1):
            for number, orbitals in enumerate(self.active(spin)):
                classes.update({self.index(spin, p): number for p in orbitals})
        same = {k: v for k, v in self.fock.items() if classes.get(k[0]) == classes.get(k[1], 2)}
        lowering = {
            k: v for k, v in self.fock.items() if classes.get(k[0]) == 0 and classes.get(k[1]) == 1
        }
        # CC-EQ-030: -(F_same - <0|F_same|0>) T3|0> = the triples part of [V,T2]|0>
        trace = sum((v for (p, q), v in same.items() if p == q and classes[p] == 0), 0)
        patterns = [pattern for pattern, _ in places]
        columns = []
        for pattern in patterns:
            column = self.one_body(same, {pattern: -1})
            add_to(column, {pattern: 1}, trace)
            columns.append(clean(column))
        solved = solve(patterns, columns, [source.get(p, 0) for p in patterns])
        t3 = clean(dict(zip(patterns, solved)))
        image, lowered = self.two_body(t3), self.one_body(lowering, t3)
        energies = overlap(t2, image), overlap(t1, image), overlap(t2, lowered)
        u = {}
        for (key, _, _), (pattern, sign) in zip(excitations, places):
            value = overlap(t1, self.two_body({pattern: sign})) if t1 else 0
            value += overlap(t2, self.one_body(lowering, {pattern: sign}))
            if value:
                u[key] = conj(value)
        return w, u, energies

    def full_ci(self):
        """Patterns with the frozen orbitals occupied, and the matrix of H."""
        choices = []
        for spin, (n, occupied, frozen) in enumerate(self.spaces):
            core = sum(1 << self.index(spin, i) for i in range(frozen))
            choices.append(
                [
                    core + sum(1 << self.index(spin, p) for p in chosen)
                    for chosen in itertools.combinations(range(frozen, n), occupied - frozen)
                ]
            )
        patterns = [alpha + beta for alpha in choices[0] for beta in choices[1]]
        images = [self.hamiltonian({pattern: 1}) for pattern in patterns]
        return patterns, [[image.get(row, 0) for image in images] for row in patterns]


def solve(names, columns, right):
    """Linear equations in exact arithmetic; columns are dictionaries."""
    if all(set(column) <= {name} for name, column in zip(names, columns)):
        if not all(column.get(name, 0) for name, column in zip(names, columns)):
            raise ValueError("the triples equations are singular")
        return [b and b / Fraction(1) / column[n] for n, column, b in zip(names, columns, right)]
    size = len(names)
    rows = [
        {j: column[name] for j, column in enumerate(columns) if name in column} for name in names
    ]
    right = list(right)
    order = []
    left = set(range(size))
    for j in range(size):
        pivot = min((i for i in left if rows[i].get(j, 0)), key=lambda i: len(rows[i]), default=None)
        if pivot is None:
            raise ValueError("the triples equations are singular")
        left.remove(pivot)
        order.append(pivot)
        inverse = Fraction(1) / rows[pivot][j]
        for i in left:
            if rows[i].get(j, 0):
                factor = rows[i][j] * inverse
                for k, value in rows[pivot].items():
                    rows[i][k] = rows[i].get(k, 0) - factor * value
                rows[i] = clean(rows[i])
                right[i] = right[i] - factor * right[pivot]
    out = [0] * size
    for j in reversed(range(size)):
        row = rows[order[j]]
        value = right[order[j]] - sum((row[k] * out[k] for k in row if k > j), 0)
        out[j] = value * (Fraction(1) / row[j])
    return out


# Full CI roots --------------------------------------------------------------


def to_mp(x):
    def one(y):
        y = Fraction(y)
        return mpmath.mpf(y.numerator) / y.denominator

    re, im = parts(x)
    return mpmath.mpc(one(re), one(im)) if im else one(re)


def roots(model):
    """Eigenvalues in ascending order and vectors as states."""
    patterns, matrix = model.full_ci()
    matrix = mpmath.matrix([[to_mp(x) for x in row] for row in matrix])
    solver = mpmath.eighe if model.is_complex else mpmath.eigsy
    values, vectors = solver(matrix)
    order = sorted(range(len(patterns)), key=lambda k: values[k])
    states = [{p: vectors[i, k] for i, p in enumerate(patterns)} for k in order]
    return [values[k] for k in order], states


def two_electron_solution(model, vector):
    """Amplitudes whose exp(T)|0> is the vector, for two active electrons."""
    ref = model.reference()
    c0 = vector[ref]
    t1, t2 = {}, {}
    probe = Model(model.name, model.is_complex, model.spaces)
    for key, holes, particles in model.excitations(1):
        pattern, sign = model.determinant(holes, particles)
        t1[key] = sign * vector[pattern] / c0
        probe.t1[SPINS.index(key[0])][key[1:]] = t1[key]
    probe.prepare()
    # exp(T1)|0> holds the products of the singles; T2 is the rest.
    products = probe.cluster(probe.singles, probe.cluster(probe.singles, {ref: 1}))
    for key, holes, particles in model.excitations(2):
        pattern, sign = model.determinant(holes, particles)
        t2[key] = sign * (vector[pattern] / c0 - products.get(pattern, 0) / 2)
    return t1, t2


# Input data -----------------------------------------------------------------


class Source:
    """Small random numbers: integers, or multiples of 1/scale."""

    def __init__(self, seed, is_complex, size=2, zeros=0.0, scale=1):
        self.random = random.Random(seed)
        self.is_complex, self.size, self.zeros, self.scale = is_complex, size, zeros, scale

    def number(self, real=False):
        def one():
            return self.random.randint(-self.size, self.size)

        if self.random.random() < self.zeros:
            return 0
        value = Complex(one(), one()) if self.is_complex and not real else one()
        return value * Fraction(1, self.scale) if self.scale > 1 else value


def fill_h(source, n):
    table = {}
    for p in range(n):
        for q in range(p + 1):
            value = source.number(real=p == q)
            table[p, q], table[q, p] = value, conj(value)
    return clean(table)


def images(key, equal, is_complex):
    """Elements equal to (pq|rs), each with a flag for complex conjugation."""
    p, q, r, s = key
    out = [((p, q, r, s), False), ((q, p, s, r), True)]
    if not is_complex:
        out += [((q, p, r, s), False), ((p, q, s, r), False)]
    if equal:
        out += [((r, s, p, q), flag) for (p, q, r, s), flag in out]
    return out


def fill_eri(source, sizes, equal):
    table = {}
    for key in itertools.product(range(sizes[0]), range(sizes[0]), range(sizes[1]), range(sizes[1])):
        if key not in table:
            related = images(key, equal, source.is_complex)
            value = source.number(real=(key, True) in related)
            for other, conjugate in related:
                table[other] = conj(value) if conjugate else value
    return clean(table)


def fill_amplitudes(model, source):
    for key, _, _ in model.excitations(1):
        model.t1[SPINS.index(key[0])][key[1:]] = source.number()
    for key, _, _ in model.excitations(2):
        model.t2[SPINS.index(key[0]), SPINS.index(key[1])][key[2:]] = source.number()


def random_model(name, spaces, seed, note, is_complex=False, **numbers):
    model = Model(name, is_complex, spaces)
    source = Source(seed, is_complex, **numbers)
    model.seed, model.notes = seed, [note]
    model.nuclear = source.number(real=True)
    for spin in (0, 1):
        model.h[spin].update(fill_h(source, spaces[spin][0]))
    for s, t in PAIRS:
        model.eri[s, t] = fill_eri(source, (spaces[s][0], spaces[t][0]), s == t)
    fill_amplitudes(model, source)
    return model


def set_fock(model, wanted):
    """Choose h so that the Fock matrix of CC-EQ-001 is the wanted one."""
    model.prepare()
    for spin, (n, _, _) in enumerate(model.spaces):
        for p, q in itertools.product(range(n), repeat=2):
            key = model.index(spin, p), model.index(spin, q)
            change = wanted[spin].get((p, q), 0) - model.fock.get(key, 0)
            model.h[spin][p, q] = model.h[spin].get((p, q), 0) + change
        for key in [key for key, value in model.h[spin].items() if not value]:
            del model.h[spin][key]


def semicanonical(model, levels, source, coupling=True):
    """Diagonal occupied and virtual blocks; f_ia small integers, not zero."""
    wanted = []
    for spin, (n, occupied, _) in enumerate(model.spaces):
        table = {(p, p): levels[spin][p] for p in range(n)}
        for i, a in itertools.product(range(occupied), range(occupied, n)):
            value = source.number() or 1
            if coupling:
                table[i, a], table[a, i] = value, conj(value)
        wanted.append(table)
    set_fock(model, wanted)


def close_shell(model, source):
    """One set of real orbitals; t_ij^ab = t_ji^ba, not symmetric in a, b."""
    n, occupied, frozen = model.spaces[0]
    model.h[1].clear()
    model.h[1].update(model.h[0])
    model.eri[0, 1] = model.eri[1, 1] = model.eri[0, 0]
    model.t1[1].clear()
    model.t1[1].update(model.t1[0])
    mixed = {}
    for i, j in itertools.product(range(frozen, occupied), repeat=2):
        for a, b in itertools.product(range(occupied, n), repeat=2):
            if (i, j, a, b) not in mixed:
                mixed[i, j, a, b] = mixed[j, i, b, a] = source.number()
    model.t2[0, 1] = mixed
    for pair in ((0, 0), (1, 1)):
        model.t2[pair] = {
            (i, j, a, b): value - mixed[i, j, b, a]
            for (i, j, a, b), value in mixed.items()
            if i < j and a < b
        }


def witness(name, spaces, pair, orbitals, x, y):
    """One double x and one integral y only, h = 0."""
    model = Model(name, isinstance(x, Complex), spaces)
    model.provenance = "chosen by hand; expected values in docs/verification/cc.md"
    i, j, a, b = orbitals
    for key, conjugate in images((i, a, j, b), pair[0] == pair[1], model.is_complex):
        model.eri[pair][key] = conj(y) if conjugate else y
    model.t2[pair][i, j, a, b] = x
    model.fci = True
    return model


def cases():
    note = "CC-EQ-118 with x = 3, y = 5: energy 15, omega 5 - 45 = -40"
    model = witness("ring-witness-mixed", ((2, 1, 0), (2, 1, 0)), (0, 1), (0, 0, 1, 1), 3, 5)
    model.notes = [note + "; one alpha and one beta electron"]
    yield model
    model = witness("ring-witness-equal", ((4, 2, 0), (1, 0, 0)), (0, 0), (0, 1, 2, 3), 3, 5)
    model.notes = [note + "; two alpha electrons"]
    yield model
    yield random_model(
        "three-electrons", ((5, 2, 0), (3, 1, 0)), 301, "three different holes; f not diagonal"
    )
    yield random_model(
        "four-electrons", ((4, 2, 0), (4, 2, 0)), 302, "four different holes; f not diagonal"
    )
    yield random_model(
        "unequal-spins",
        ((5, 3, 0), (5, 1, 0)),
        303,
        "occupied 3 and 1, virtual 2 and 4: a sum over the set of the other spin is seen",
    )
    yield random_model(
        "unequal-orbitals",
        ((3, 1, 0), (5, 2, 0)),
        304,
        "more beta than alpha electrons, different numbers of orbitals",
    )
    yield random_model("one-electron", ((4, 1, 0), (3, 0, 0)), 305, "no doubles; no beta electron")
    yield random_model(
        "empty-beta", ((6, 3, 0), (2, 0, 0)), 306, "three alpha electrons, equal-spin triples only"
    )
    yield random_model(
        "no-virtual-alpha", ((2, 2, 0), (4, 2, 0)), 307, "alpha has no virtual orbital"
    )
    yield random_model(
        "quarters", ((4, 2, 0), (4, 1, 0)), 308, "multiples of 1/4", size=5, scale=4, zeros=0.3
    )
    yield random_model(
        "complex-three", ((4, 2, 0), (4, 1, 0)), 309, "complex data", is_complex=True, size=1
    )
    yield random_model(
        "complex-unequal",
        ((4, 1, 0), (5, 3, 0)),
        310,
        "complex data, sets of sizes 1, 3, 3, 2",
        is_complex=True,
        size=1,
        zeros=0.3,
    )

    model = random_model(
        "triples-real",
        ((5, 3, 0), (4, 2, 0)),
        311,
        "occupied and virtual blocks of f diagonal, f_ia not zero",
        size=1,
        zeros=0.3,
    )
    semicanonical(model, ((-9, -7, -4, 3, 6), (-8, -5, 2, 7)), Source(411, False))
    yield model
    model = random_model(
        "triples-complex",
        ((4, 2, 0), (5, 2, 0)),
        312,
        "as triples-real, complex data",
        is_complex=True,
        size=1,
        zeros=0.4,
    )
    semicanonical(model, ((-8, -5, 2, 5), (-9, -4, 3, 4, 8)), Source(412, True, size=1))
    yield model
    model = random_model(
        "triples-equal-spin",
        ((7, 3, 0), (1, 0, 0)),
        313,
        "as triples-real, alpha electrons only",
        size=1,
        zeros=0.3,
    )
    semicanonical(model, ((-9, -6, -4, 1, 3, 4, 8), (5,)), Source(413, False))
    yield model
    model = random_model(
        "triples-no-singles-source",
        ((4, 2, 0), (4, 2, 0)),
        314,
        "f diagonal, thus f_ia = 0; singles not zero",
        size=1,
        zeros=0.3,
    )
    semicanonical(model, ((-9, -6, 2, 5), (-8, -4, 1, 7)), Source(414, False), coupling=False)
    yield model

    for name, spaces, seed, levels in (
        ("closed-shell-2-2", (4, 2, 0), 315, (-9, -5, 2, 6)),
        ("closed-shell-2-3", (5, 2, 0), 316, (-8, -5, 1, 3, 8)),
        ("closed-shell-3-2", (5, 3, 0), 317, (-9, -6, -5, 2, 4)),
        ("closed-shell-core", (5, 3, 1), 318, (-30, -6, -4, 3, 5)),
    ):
        text = "real closed shell, t_ij^ab not symmetric in a, b; f_ia not zero"
        model = random_model(name, (spaces, spaces), seed, text, size=1, zeros=0.3)
        source = Source(seed + 100, False, size=1)
        close_shell(model, source)
        semicanonical(model, (levels, levels), Source(seed + 200, False))
        # Each spin has drawn its own f_ia; keep those of alpha for both. The
        # integrals and occupations are already the same, so f is as well.
        model.h[1].clear()
        model.h[1].update(model.h[0])
        yield model

    text = "one frozen orbital per spin, not the same; three active electrons"
    model = random_model(
        "two-cores", ((5, 3, 1), (5, 2, 1)), 319, text + "; f not diagonal, core coupled", size=1
    )
    yield model
    model = random_model(
        "two-cores-complex",
        ((5, 3, 1), (4, 2, 1)),
        320,
        text + "; f_ia not zero",
        is_complex=True,
        size=1,
        zeros=0.4,
    )
    semicanonical(model, ((-20, -7, -4, 2, 5), (-18, -5, 3, 4)), Source(420, True, size=1))
    yield model

    text = "two active electrons, weak coupling: the solution near t = 0 is a full CI root"
    for name, spaces, seed, levels in (
        ("exact-mixed", ((3, 1, 0), (4, 1, 0)), 321, ((-6, 2, 4), (-5, 1, 3, 6))),
        ("exact-equal", ((5, 2, 0), (2, 0, 0)), 322, ((-7, -5, 1, 3, 4), (2, 5))),
        ("exact-mixed-core", ((4, 2, 1), (4, 2, 1)), 323, ((-20, -5, 2, 4), (-19, -4, 1, 5))),
        ("exact-equal-core", ((5, 3, 1), (4, 1, 1)), 324, ((-20, -6, -4, 2, 3), (-18, 1, 3, 5))),
    ):
        model = random_model(name, spaces, seed, text, size=4, scale=8)
        source = Source(seed + 100, False, size=2, scale=4)
        semicanonical(model, levels, source)
        model.fci = True
        yield model

    model = random_model(
        "triples-complex-beta",
        ((3, 1, 0), (6, 3, 0)),
        325,
        "as triples-complex, triples of three beta and of two beta electrons only",
        is_complex=True,
        size=1,
        zeros=0.3,
    )
    levels = (-5, 2, 6), (-9, -6, -3, 1, 4, 8)
    semicanonical(model, levels, Source(425, True, size=1))
    yield model


# Writing --------------------------------------------------------------------


def exact_text(x):
    """A decimal number equal to the dyadic fraction x; binary32 must hold it."""
    x = Fraction(x)
    odd = abs(x.numerator)
    while odd and odd % 2 == 0:
        odd //= 2
    if x.denominator & (x.denominator - 1) or odd >= 1 << 24:
        raise ValueError(f"{x} is not a number of binary32")
    digits = x.denominator.bit_length() - 1
    if digits == 0:
        return str(x.numerator)
    text = str(abs(x.numerator) * 5**digits).rjust(digits + 1, "0")
    return f"{'-' if x < 0 else ''}{text[:-digits]}.{text[-digits:]}"


def rounded_text(x, digits=DIGITS):
    """Significant decimal digits, half rounded away from zero."""
    if not isinstance(x, (int, Fraction)):
        with mpmath.workdps(digits + 20):
            return mpmath.nstr(x, digits, min_fixed=0, max_fixed=0)
    x = Fraction(x)
    if not x:
        return "0"
    size, exponent = abs(x), 0
    exponent = len(str(size.numerator)) - len(str(size.denominator))
    if size < Fraction(10) ** exponent:
        exponent -= 1
    scaled = size * Fraction(10) ** (digits - 1 - exponent)
    mantissa = (2 * scaled.numerator + scaled.denominator) // (2 * scaled.denominator)
    if mantissa == 10**digits:
        mantissa, exponent = mantissa // 10, exponent + 1
    text = str(mantissa)
    fraction = text[1:].rstrip("0")
    return f"{'-' if x < 0 else ''}{text[0]}{'.' + fraction if fraction else ''}e{exponent:+d}"


class Writer:
    def __init__(self, is_complex, text):
        self.is_complex, self.text, self.lines = is_complex, text, []

    def record(self, *words):
        self.lines.append(" ".join(str(word) for word in words))

    def number(self, x, text=None):
        text = text or self.text
        re, im = parts(x)
        if not self.is_complex:
            if im:
                raise ValueError("a real case has a complex number")
            return text(re)
        return f"{text(re)} {text(im)}"

    def table(self, kind, table, names=()):
        for key, value in sorted(table.items(), key=lambda item: str_key(item[0])):
            if value:
                self.record(kind, *names, *key, self.number(value))


def str_key(key):
    return tuple((0, word) if isinstance(word, str) else (1, word) for word in key)


def results(model, with_triples=True):
    """All exact results as tables and the expectation values of the triples."""
    model.prepare()
    energy, omega1, omega2 = model.residual()
    fock = {}
    for (p, q), value in model.fock.items():
        spin = model.spin_of(p)
        shift = model.index(spin, 0)
        fock[SPINS[spin], p - shift, q - shift] = value
    out = {
        "reference": {(): model.e_ref},
        "fock": fock,
        "energy": {(): energy},
        "omega1": omega1,
        "omega2": omega2,
    }
    values = {}
    if with_triples:
        w, u, (doubles, singles, coupling) = model.triples()
        out["w"], out["u"] = w, u
        total = parts(doubles + singles + coupling)[0]
        values = {"doubles": doubles, "singles": singles, "fock": coupling, "total": total}
    return out, values


def write_results(writer, out, values):
    for kind, table in out.items():
        if kind == "reference":
            writer.record(kind, writer.text(parts(table[()])[0]))
        elif kind == "energy":
            writer.record(kind, writer.number(table[()]))
        else:
            writer.table(kind, table)
    for name, value in values.items():
        text = rounded_text(value) if name == "total" else writer.number(value, rounded_text)
        writer.record("numeric triples", name, text)


def write_case(model):
    writer = Writer(model.is_complex, exact_text)
    writer.record("case", model.name, "complex" if model.is_complex else "real")
    if model.seed is not None:
        writer.record("seed", model.seed)
    writer.record("provenance", model.provenance or "random small numbers from the seed")
    for note in model.notes:
        writer.record("note", note)
    for spin, space in enumerate(model.spaces):
        writer.record("space", SPINS[spin], *space)
    writer.record("nuclear", exact_text(model.nuclear))
    for spin in (0, 1):
        writer.table("h", model.h[spin], [SPINS[spin]])
    for s, t in PAIRS:
        writer.table("eri", model.eri[s, t], [SPINS[s], SPINS[t]])
    for spin in (0, 1):
        writer.table("t1", model.t1[spin], [SPINS[spin]])
    for s, t in PAIRS:
        writer.table("t2", model.t2[s, t], [SPINS[s], SPINS[t]])
    write_results(writer, *results(model))
    if model.fci:
        values, vectors = roots(model)
        for number, value in enumerate(values):
            writer.record("numeric fci", number, rounded_text(value))
    if model.fci and model.seed is not None:
        # Not for the witnesses: their roots are degenerate.
        weights = [abs(vector[model.reference()]) for vector in vectors]
        best = weights.index(max(weights))
        writer.record("numeric solution root", best)
        for kind, table in zip(("t1", "t2"), two_electron_solution(model, vectors[best])):
            for key, value in table.items():
                if abs(value) > mpmath.mpf(10) ** -(DIGITS + 20):
                    writer.record("numeric solution", kind, *key, rounded_text(value))
    writer.record("end", model.name, len(writer.lines))
    return writer.lines


HEADER = """\
# CCSD residuals and triples numerators of small models.
# Written by tools/reference/cc-oracle.py; its header describes the format.
# Provenance: operators acting on determinants only, no working equation, no
# other program. Inputs are random small numbers; every case has its seed
# (Python random.Random) or says that it was chosen by hand.
# Precision: exact, and every number is exact in binary32, except the records
# `numeric`: triples energies and full CI data with 170 significant digits.
# Regenerate: tools/reference/cc-oracle.py > modules/cc/tests/data/cc-fixture.txt"""


def fixture():
    lines = HEADER.splitlines()
    for model in cases():
        lines += write_case(model)
    return lines


# Reading --------------------------------------------------------------------


def read_number(text):
    lowered = text.lower()
    if "0x" not in lowered:
        return Fraction(text)
    sign = -1 if lowered.startswith("-") else 1
    mantissa, _, exponent = lowered.lstrip("+-")[2:].partition("p")
    whole, _, fraction = mantissa.partition(".")
    value = Fraction(int(whole + fraction or "0", 16), 16 ** len(fraction))
    return sign * value * Fraction(2) ** int(exponent or 0)


RESULT_KINDS = {"reference": 0, "energy": 0, "fock": 3, "omega1": 3, "omega2": 6, "w": 0, "u": 0}


def read_cases(stream):
    """Yields (model, results given in the file)."""
    model, given, count = None, None, 0
    for number, line in enumerate(stream, 1):
        words = line.split("#")[0].split() if not line.startswith(("note", "prov")) else [line[:4]]
        if not words:
            continue
        kind, fields = words[0], words[1:]
        try:
            if kind == "case":
                if model or fields[1] not in ("real", "complex"):
                    raise ValueError("unexpected case")
                model, given, count = Model(fields[0], fields[1] == "complex", [None, None]), {}, 0
            elif model is None:
                raise ValueError("record outside a case")
            elif kind == "end":
                if fields[0] != model.name or int(fields[1]) != count or None in model.spaces:
                    raise ValueError("incomplete case")
                yield model, given
                model = None
                continue
            else:
                read_record(model, given, kind, fields)
        except (ValueError, IndexError, KeyError, ZeroDivisionError) as error:
            raise ValueError(f"line {number}: {error}") from error
        count += 1
    if model:
        raise ValueError("the last case has no end")


def read_record(model, given, kind, fields):
    width = 2 if model.is_complex else 1

    def value(words):
        if len(words) != width:
            raise ValueError("wrong number of fields")
        numbers = [read_number(word) for word in words]
        return Complex(*numbers) if model.is_complex else numbers[0]

    def put(table, key, words, allowed):
        if key in table or not allowed:
            raise ValueError(f"index {key} repeated or outside its range")
        table[key] = value(words)

    def inside(spin, i, a):
        occupied, virtual = model.active(spin)
        return i in occupied and a in virtual

    if kind in ("seed", "note", "prov"):
        return
    if kind == "space":
        n, occupied, frozen = map(int, fields[1:])
        if not 0 <= frozen <= occupied <= n:
            raise ValueError("impossible space")
        model.spaces[SPINS.index(fields[0])] = (n, occupied, frozen)
    elif kind == "nuclear":
        model.nuclear = read_number(fields[0])
    elif kind == "h":
        spin, key = SPINS.index(fields[0]), tuple(map(int, fields[1:3]))
        n = model.spaces[spin][0]
        put(model.h[spin], key, fields[3:], all(0 <= p < n for p in key))
    elif kind == "eri":
        pair, key = tuple(map(SPINS.index, fields[:2])), tuple(map(int, fields[2:6]))
        sizes = [model.spaces[s][0] for s in (pair[0], pair[0], pair[1], pair[1])]
        put(model.eri[pair], key, fields[6:], all(0 <= p < n for p, n in zip(key, sizes)))
    elif kind == "t1":
        spin, key = SPINS.index(fields[0]), tuple(map(int, fields[1:3]))
        put(model.t1[spin], key, fields[3:], inside(spin, *key))
    elif kind == "t2":
        pair, key = tuple(map(SPINS.index, fields[:2])), tuple(map(int, fields[2:6]))
        i, j, a, b = key
        allowed = inside(pair[0], i, a) and inside(pair[1], j, b)
        allowed = allowed and (pair[0] != pair[1] or (i < j and a < b))
        put(model.t2[pair], key, fields[6:], allowed)
    elif kind == "numeric":
        if fields[0] == "triples":
            real = fields[1] == "total"
            number = read_number(fields[2]) if real else value(fields[2:])
            given.setdefault("numeric", {})[fields[1]] = number
    elif kind in RESULT_KINDS:
        if kind == "reference":
            given[kind] = {(): read_number(fields[0])}
            return
        end = len(fields) - width
        key = tuple(int(word) if word not in SPINS else word for word in fields[:end])
        if key in given.setdefault(kind, {}):
            raise ValueError("repeated result")
        given[kind][key] = value(fields[end:])
    else:
        raise ValueError(f"unknown record {kind}")


def largest(values):
    return max((max(abs(part) for part in parts(value)) for value in values), default=Fraction(0))


def asymmetry(model):
    """Largest violation of the Hermiticity and of the particle exchange."""
    differences = []
    for table in model.h:
        differences += [v - conj(table.get((q, p), 0)) for (p, q), v in table.items()]
    for (s, t), table in model.eri.items():
        for (p, q, r, u), value in table.items():
            differences.append(value - conj(table.get((q, p, u, r), 0)))
            if s == t:
                differences.append(value - table.get((r, u, p, q), 0))
    return largest(differences)


def differences(given, out, values):
    """(kind, largest deviation) of every kind of result that is given. Only a
    kind that was not computed is left out; a computed table without elements
    says that all of them are zero."""
    for kind, table in given.items():
        computed = values if kind == "numeric" else out.get(kind)
        if computed is None:
            continue
        keys = set(table) if kind == "numeric" else set(table) | set(computed)
        yield kind, largest([computed.get(key, 0) - table.get(key, 0) for key in keys])


def evaluate(stream, limit, with_triples):
    for model, given in read_cases(stream):
        violation = asymmetry(model)
        if violation > limit:
            raise ValueError(f"{model.name}: integrals not symmetric by {float(violation):.3e}")
        writer = Writer(model.is_complex, lambda x: rounded_text(x, 60))
        writer.record("case", model.name, "complex" if model.is_complex else "real")
        out, values = results(model, with_triples)
        write_results(writer, out, values)
        for kind, worst in differences(given, out, values if with_triples else None):
            writer.record("difference", kind, rounded_text(worst, 20))
        for kind in ("omega1", "omega2"):
            writer.record("largest", kind, rounded_text(largest(out[kind].values()), 20))
        writer.record("end", model.name, len(writer.lines))
        print("\n".join(writer.lines))
    return 0


# Self-test ------------------------------------------------------------------

CLOSED_SHELL = ("closed-shell-2-2", "closed-shell-2-3", "closed-shell-3-2", "closed-shell-core")
COMPLEX_TRIPLES = ("triples-complex", "two-cores-complex", "triples-complex-beta")


def equal_tables(first, second):
    """Elements that are not listed are zero."""
    return all(first.get(key, 0) == second.get(key, 0) for key in set(first) | set(second))


def by_spin(table):
    """{spins: {orbitals: value}} of a result table."""
    out = {}
    for key, value in table.items():
        names = tuple(word for word in key if word in SPINS)
        out.setdefault(names, {})[key[len(names) :]] = value
    return out


def closed_shell_faults(model, out):
    """Names of the facts of a spin-symmetric case that do not hold. Both spins
    are described by one set of data, thus also every result."""
    a, b = SPINS
    n, occupied, frozen = model.spaces[0]
    holes, virtual = range(frozen, occupied), range(occupied, n)
    fock, omega1 = by_spin(out["fock"]), by_spin(out["omega1"])
    w, u = by_spin(out["w"]), by_spin(out["u"])
    singles = {(a,): model.t1[0], (b,): model.t1[1]}
    doubles = {(SPINS[s], SPINS[t]): table for (s, t), table in model.t2.items()}
    facts = {
        "spaces": model.spaces[0] == model.spaces[1],
        "h": bool(model.h[0]) and equal_tables(*model.h),
        "integrals": bool(model.eri[0, 0])
        and all(equal_tables(model.eri[0, 0], model.eri[pair]) for pair in ((0, 1), (1, 1))),
        "f": equal_tables(fock[a,], fock[b,]),
        "f_ia not zero": any(fock[a,].get((i, c), 0) for i in holes for c in virtual),
    }
    for name, table in (("t1", singles), ("omega1", omega1)):
        facts[name] = bool(table.get((a,))) and equal_tables(table[a,], table.get((b,), {}))
    for name, table in (("t2", doubles), ("omega2", by_spin(out["omega2"]))):
        mixed = table.get((a, b), {})
        facts[f"{name} pair exchange"] = bool(mixed) and all(
            value == mixed.get((j, i, d, c), 0) for (i, j, c, d), value in mixed.items()
        )
        facts[f"{name} not symmetric in a, b"] = any(
            value != mixed.get((i, j, d, c), 0) for (i, j, c, d), value in mixed.items()
        )
        expected = {
            (i, j, c, d): mixed.get((i, j, c, d), 0) - mixed.get((i, j, d, c), 0)
            for i, j in itertools.combinations(holes, 2)
            for c, d in itertools.combinations(virtual, 2)
        }
        facts[f"{name} equal spins"] = all(
            equal_tables(expected, table.get((spin, spin), {})) for spin in SPINS
        )
    for name, table in (("W", w), ("U", u)):
        facts[f"{name} mixed"] = bool(table.get((a, b))) and equal_tables(
            table[a, b], table.get((b, a), {})
        )
        facts[f"{name} equal spins"] = equal_tables(table.get((a,), {}), table.get((b,), {}))
    facts["no frozen hole"] = all(
        hole >= frozen
        for group in (singles, doubles, omega1, by_spin(out["omega2"]), w, u)
        for table in group.values()
        for key in table
        for hole in key[: len(key) // 2]
    )
    return [name for name, holds in facts.items() if not holds]


def energies_from_numerators(model, out):
    """CC-EQ-112 for a diagonal f: sum conj(W) t3 and sum conj(U) t3 over the
    unique triples, t3 = W / (f_II + f_JJ + f_KK - f_AA - f_BB - f_CC)."""
    first, second = 0, 0
    for key, holes, particles in model.excitations(3):
        gap = sum(model.fock.get((i, i), 0) for i in holes)
        gap -= sum(model.fock.get((a, a), 0) for a in particles)
        t3 = out["w"].get(key, 0) / Fraction(1) / gap
        first += conj(out["w"].get(key, 0)) * t3
        second += conj(out["u"].get(key, 0)) * t3
    return first, second


def one_complex_triple():
    """Three electrons and one triple; docs/verification/cc.md, "One triple"."""
    model = Model("one triple", True, ((4, 2, 0), (2, 1, 0)))
    model.h[0].update({(p, p): value for p, value in enumerate((-1, -2, 1, 2))})
    model.h[1].update({(0, 0): -3, (1, 1): 3, (1, 0): Complex(2, 1), (0, 1): Complex(2, -1)})
    for pair, key, value in (
        ((0, 0), (2, 0, 3, 1), Complex(2, 1)),
        ((0, 1), (2, 2, 1, 0), Complex(1, 2)),
    ):
        for other, conjugate in images(key, pair[0] == pair[1], True):
            model.eri[pair][other] = conj(value) if conjugate else value
    model.t2[0, 0][0, 1, 2, 3] = Complex(1, 1)
    model.t1[1][0, 1] = Complex(2, -1)
    return model


def raises_singular(names, columns, right):
    try:
        solve(names, columns, right)
    except ValueError as error:
        return "singular" in str(error)
    return False


def joined(first, second):
    """Two systems without interaction: orbitals side by side, reordered."""
    model = Model("product", False, [None, None])
    places = []
    for spin in (0, 1):
        (n1, o1, _), (n2, o2, _) = first.spaces[spin], second.spaces[spin]
        model.spaces[spin] = (n1 + n2, o1 + o2, 0)
        places.append(
            (
                [i if i < o1 else i + o2 for i in range(n1)],
                [i + o1 if i < o2 else i + n1 for i in range(n2)],
            )
        )
    model.nuclear = first.nuclear + second.nuclear
    for number, part in enumerate((first, second)):
        place = places[0][number], places[1][number]
        for s in (0, 1):
            for target, table in ((model.h[s], part.h[s]), (model.t1[s], part.t1[s])):
                target.update({tuple(place[s][p] for p in k): v for k, v in table.items()})
        for s, t in PAIRS:
            for (p, q, r, u), value in part.eri[s, t].items():
                key = place[s][p], place[s][q], place[t][r], place[t][u]
                model.eri[s, t][key] = value
            for (i, j, a, b), value in part.t2[s, t].items():
                key = place[s][i], place[t][j], place[s][a], place[t][b]
                model.t2[s, t][key] = value
    return model, places


def moved(table, places, number):
    """Result keys of a part as keys of the product."""
    out = {}
    for key, value in table.items():
        names = [word for word in key if word in SPINS]
        orbitals = key[len(names) :]
        rank = len(orbitals) // 2
        spins = [SPINS.index(name) for name in names]
        if rank == 3:
            spins = spins * 3 if len(spins) == 1 else [spins[0], spins[0], spins[1]]
        out[(*names, *(places[s][number][p] for s, p in zip(spins * 2, orbitals)))] = value
    return out


def turned(model):
    """A real model in rotated orbitals: one plane rotation with the cosine 3/5
    for neighbouring orbitals of a class, applied to every index of the input."""
    out = Model(model.name, False, model.spaces)
    out.nuclear = model.nuclear
    matrices = []
    for n, occupied, _ in model.spaces:
        matrix = {p: {p: 1} for p in range(n)}
        for p in range(n - 1):
            if p + 1 != occupied:
                a, b = matrix[p], matrix[p + 1]
                for q in range(n):
                    x, y = a.get(q, 0), b.get(q, 0)
                    a[q] = Fraction(3, 5) * x + Fraction(4, 5) * y
                    b[q] = Fraction(3, 5) * y - Fraction(4, 5) * x
        matrices.append(matrix)

    def rotate(table, spins):
        for place, spin in enumerate(spins):
            new = {}
            for key, value in table.items():
                for q, factor in matrices[spin][key[place]].items():
                    target = (*key[:place], q, *key[place + 1 :])
                    new[target] = new.get(target, 0) + factor * value
            table = new
        return clean(table)

    for s in (0, 1):
        out.h[s].update(rotate(model.h[s], (s, s)))
        out.t1[s].update(rotate(model.t1[s], (s, s)))
    for s, t in PAIRS:
        out.eri[s, t] = rotate(model.eri[s, t], (s, s, t, t))
        table = model.t2[s, t]
        if s == t:
            table = {
                key: sign * value
                for (i, j, a, b), value in table.items()
                for key, sign in (
                    ((i, j, a, b), 1), ((j, i, a, b), -1), ((i, j, b, a), -1), ((j, i, b, a), 1)
                )
            }
        table = rotate(table, (s, t, s, t))
        if s == t:
            table = {key: v for key, v in table.items() if key[0] < key[1] and key[2] < key[3]}
        out.t2[s, t] = table
    return out


def self_test():
    failures = []

    def check(name, ok):
        print(f"{'PASS' if ok else 'FAIL'} {name}")
        if not ok:
            failures.append(name)

    # Worked out by hand, docs/verification/cc.md
    model = Model("one electron", False, ((2, 1, 0), (0, 0, 0)))
    model.h[0].update({(0, 0): 1, (0, 1): 2, (1, 0): 2, (1, 1): 5})
    model.t1[0][0, 1] = 3
    model.prepare()
    check("one electron, two orbitals: 7 and -4", model.residual()[:2] == (7, {("alpha", 0, 1): -4}))
    for case, x, y, energy, omega in (
        ("real", 3, 5, 15, -40),
        ("complex", Complex(1, 2), Complex(3, 1), Complex(1, 7), Complex(16, -10)),
    ):
        for spaces, pair, orbitals in (
            (((2, 1, 0), (2, 1, 0)), (0, 1), (0, 0, 1, 1)),
            (((4, 2, 0), (0, 0, 0)), (0, 0), (0, 1, 2, 3)),
            (((0, 0, 0), (4, 2, 0)), (1, 1), (0, 1, 2, 3)),
        ):
            model = witness("witness", spaces, pair, orbitals, x, y)
            model.prepare()
            key = (SPINS[pair[0]], SPINS[pair[1]], *orbitals)
            check(
                f"two electrons, {case}, spins {pair}: energy xy, omega conj(y) - y x^2",
                model.residual() == (energy, {}, {key: omega}),
            )

    model = one_complex_triple()
    out, values = results(model)
    key = ("alpha", "beta", 0, 1, 0, 2, 3, 1)
    check("one complex triple: W = -1 + 3i", equal_tables(out["w"], {key: Complex(-1, 3)}))
    check("one complex triple: U = 6 + 3i", equal_tables(out["u"], {key: Complex(6, 3)}))
    for name, expected in (
        ("doubles", Complex(Fraction(-5, 6))),
        ("singles", Complex(Fraction(5, 12), Fraction(-5, 4))),
        ("fock", Complex(Fraction(-2, 3), Fraction(-1, 2))),
        ("total", Fraction(-13, 12)),
    ):
        check(f"one complex triple: expectation value {name}", values[name] == expected)

    # Data that must not be passed over in silence
    text = "case zero real|space alpha 2 1 0|space beta 0 0 0|nuclear 0|omega1 alpha 0 1 99|end zero 5"
    ((model, given),) = read_cases(text.split("|"))
    out, values = results(model)
    check(
        "a result that is zero everywhere is compared with a given 99",
        not out["omega1"] and list(differences(given, out, values)) == [("omega1", 99)],
    )
    given = {"w": {}, "numeric": {"total": Fraction(3)}, "energy": {(): Fraction(2)}}
    out, _ = results(model, with_triples=False)
    check(
        "only a result that was not computed is left out",
        list(differences(given, out, None)) == [("energy", 2)]
        and list(differences(given, *results(model))) == [("w", 0), ("numeric", 3), ("energy", 2)],
    )
    check(
        "a vanishing pivot is refused, whatever the right side",
        all(raises_singular([1, 2], [{1: 2}, column], [4, b]) for column in ({}, {2: 0}) for b in (0, 1))
        and solve([], [], []) == []
        and solve([1, 2], [{1: 2}, {2: 4}], [4, 0]) == [2, 0],
    )

    # Hermitian matrix, reference energy, and the roots of two electrons
    everything = list(cases())
    named = {model.name: model for model in everything}
    for name in CLOSED_SHELL:
        faults = ["missing"]
        if name in named:
            faults = closed_shell_faults(named[name], results(named[name])[0])
        check(f"{name}: both spins alike" + "".join(f"; not so: {x}" for x in faults), not faults)
    for name in COMPLEX_TRIPLES:
        ok = name in named
        if ok:
            out, values = results(named[name])
            expected = values["doubles"], values["singles"] + values["fock"]
            ok = energies_from_numerators(named[name], out) == expected and all(
                parts(x)[1] for x in (*expected[1:], values["singles"], values["fock"])
            )
        check(f"{name}: triples energies from W and U, CC-EQ-112", ok)
    ok = "triples-complex-beta" in named
    if ok:
        model = named["triples-complex-beta"]
        out, _ = results(model)
        w, u, fock = by_spin(out["w"]), by_spin(out["u"]), by_spin(out["fock"])
        ok = all(
            any(parts(x)[1] for x in table.get(spins, {}).values())
            for table in (w, u)
            for spins in (("beta",), ("beta", "alpha"))
        ) and all(
            any(parts(fock[SPINS[spin],].get((i, a), 0))[1] for i in range(o) for a in range(o, n))
            for spin, (n, o, _) in enumerate(model.spaces)
        )
    check("triples-complex-beta: complex W and U of BBB and BBA, complex f_ia", ok)
    ok = True
    for model in everything:
        model.prepare()
        patterns, matrix = model.full_ci()
        size = range(len(patterns))
        ok = ok and all(matrix[i][j] == conj(matrix[j][i]) for i in size for j in range(i + 1))
        place = patterns.index(model.reference())
        ok = ok and matrix[place][place] == model.e_ref
    check(f"full CI matrices of {len(everything)} cases Hermitian, with E_ref", ok)
    check(
        "Fock matrices of all cases from one electron removed, added or moved",
        all(fock_from_energies(model) == model.fock for model in everything),
    )
    count, worst = 0, 0
    for model in everything:
        if sum(space[1] - space[2] for space in model.spaces) != 2 or not model.fci:
            continue
        for value, vector in zip(*roots(model)):
            if abs(vector[model.reference()]) < mpmath.mpf(10) ** -20:
                continue
            t1, t2 = two_electron_solution(model, vector)
            trial = Model(model.name, model.is_complex, model.spaces)
            trial.nuclear, trial.h, trial.eri = to_mp(model.nuclear), model.h, model.eri
            trial.h = tuple({k: to_mp(v) for k, v in table.items()} for table in model.h)
            trial.eri = {
                pair: {k: to_mp(v) for k, v in table.items()} for pair, table in model.eri.items()
            }
            for key, amplitude in t1.items():
                trial.t1[SPINS.index(key[0])][key[1:]] = amplitude
            for key, amplitude in t2.items():
                trial.t2[SPINS.index(key[0]), SPINS.index(key[1])][key[2:]] = amplitude
            trial.prepare()
            energy, omega1, omega2 = mp_residual(trial)
            residual = [abs(x) for table in (omega1, omega2) for x in table.values()]
            worst = max([worst, abs(energy - value), *residual])
            count += 1
    check(
        f"two electrons: {count} full CI roots solve the equations (numerical, "
        f"largest deviation {mpmath.nstr(worst, 2)})",
        count >= 20 and worst < mpmath.mpf(10) ** -170,
    )

    # Two systems without interaction, at arbitrary amplitudes
    first = random_model("A", ((4, 2, 0), (2, 1, 0)), 12, "", size=1)
    second = random_model("B", ((2, 1, 0), (4, 2, 0)), 13, "", size=1)
    semicanonical(first, ((-7, -4, 2, 5), (-6, 3)), Source(3, False))
    semicanonical(second, ((-5, 4), (-8, -3, 1, 6)), Source(4, False))
    # The products of T1 in both parts test the fourth order of the series
    for part in (first, second):
        part.prepare()
        ref = {part.reference(): 1}
        twice = part.cluster(part.singles, part.cluster(part.singles, ref))
        ok = part.electronic(twice).get(part.reference(), 0) != 0
        check(f"product model: T1 T1 of part {part.name} contributes to the energy", ok)
    model, places = joined(first, second)
    (out1, e1), (out2, e2), (out, e) = results(first), results(second), results(model)
    check("product model: energies add", out["energy"][()] == out1["energy"][()] + out2["energy"][()])
    for kind in ("omega1", "omega2", "w"):
        expected = {**moved(out1[kind], places, 0), **moved(out2[kind], places, 1)}
        ok = bool(out1[kind]) and bool(out2[kind]) and same_up_to_order(expected, out[kind])
        check(f"product model: {kind} is that of the parts, mixed elements zero", ok)
    check(
        "product model: every part of the triples energy adds, none is zero",
        all(e[name] == e1[name] + e2[name] and e1[name] and e2[name] for name in e),
    )

    # Rotations inside the occupied and inside the virtual orbitals of each spin
    # change no operator, so no expectation value. f becomes nondiagonal there,
    # and several triples are coupled in CC-EQ-030.
    first = random_model("rotation", ((5, 2, 0), (4, 2, 0)), 7, "")
    semicanonical(first, ((-7, -4, 2, 5, 9), (-6, -3, 1, 6)), Source(8, False))
    second = turned(first)
    (out1, e1), (out2, e2) = results(first), results(second)
    check(
        "rotated orbitals: reference and CCSD energy unchanged",
        out1["reference"] == out2["reference"] and out1["energy"] == out2["energy"],
    )
    ok = ("alpha", 0, 1) in out2["fock"] and ("beta", 2, 3) in out2["fock"]
    check("rotated orbitals: f not diagonal inside the classes", ok and len(out2["w"]) > 10)
    check(
        "rotated orbitals: every part of the triples energy unchanged, none is zero",
        all(e1[name] == e2[name] and e1[name] for name in e1),
    )
    return 1 if failures else 0


def fock_from_energies(model):
    """f_PQ from matrix elements of H alone: <0|I+ H J|0> = delta E_ref - f_JI,
    <0|A H B+|0> = delta E_ref + f_AB and <0|I+ A H|0> = f_AI."""
    pattern = model.reference()
    ref = {pattern: 1}
    everything = range(model.orbitals())
    occupied = [p for p in everything if pattern >> p & 1]
    virtual = [p for p in everything if not pattern >> p & 1]
    out = {}
    for j in occupied:
        image = model.hamiltonian(annihilate(ref, j))
        for i in occupied:
            out[j, i] = (i == j) * model.e_ref - overlap(annihilate(ref, i), image)
    for b in virtual:
        image = model.hamiltonian(create(ref, b))
        for a in virtual:
            out[a, b] = overlap(create(ref, a), image) - (a == b) * model.e_ref
    image = model.hamiltonian(ref)
    for i in occupied:
        for a in virtual:
            out[a, i] = overlap(create(annihilate(ref, i), a), image)
            out[i, a] = conj(out[a, i])
    return clean(out)


def mp_residual(model):
    """The residual with mpmath numbers: 1/k as mpf instead of a fraction."""
    state = {model.reference(): mpmath.mpf(1)}

    def series(sign, state, highest):
        out, term, order = dict(state), state, 0
        while term:
            order += 1
            term = model.cluster(model.singles + model.doubles, term)
            term = {p: sign * v / order for p, v in term.items() if model.level(p) <= highest}
            add_to(out, term)
        return out

    state = model.hamiltonian(series(1, state, 4))
    state = series(-1, {p: v for p, v in state.items() if model.level(p) <= 2}, 2)
    return state[model.reference()], model.project(1, state), model.project(2, state)


def same_up_to_order(expected, actual):
    """The joined numbering keeps the order inside each part, so keys agree."""
    return expected == actual


def main():
    parser = argparse.ArgumentParser(description="Independent verifier of CCSD and CCSD(T).")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", metavar="FILE")
    mode.add_argument("--self-test", action="store_true")
    mode.add_argument("--evaluate", metavar="FILE")
    parser.add_argument("--symmetry", metavar="X", default="0")
    parser.add_argument("--skip-triples", action="store_true")
    options = parser.parse_args()
    if options.evaluate:
        try:
            limit = read_number(options.symmetry)
            if options.evaluate == "-":
                return evaluate(sys.stdin, limit, not options.skip_triples)
            with open(options.evaluate, encoding="utf-8") as stream:
                return evaluate(stream, limit, not options.skip_triples)
        except (OSError, ValueError) as error:
            print(f"cc-oracle.py: {error}", file=sys.stderr)
            return 1
    if mpmath is None:
        print("cc-oracle.py: mpmath is not available", file=sys.stderr)
        return 77
    mpmath.mp.dps = 220
    if options.self_test:
        return self_test()
    lines = fixture()
    if not options.check:
        print("\n".join(lines))
        return 0
    with open(options.check, encoding="utf-8") as stream:
        actual = stream.read().splitlines()
    for number, (left, right) in enumerate(itertools.zip_longest(lines, actual), 1):
        if left != right:
            print(f"line {number}: computed {left!r}, file {right!r}", file=sys.stderr)
            return 1
    print(f"{len(lines)} lines agree with {options.check}")
    return self_test()


if __name__ == "__main__":
    sys.exit(main())
