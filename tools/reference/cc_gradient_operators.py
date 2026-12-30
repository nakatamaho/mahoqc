"""Determinants and operators of the independent verifier cc-gradient-oracle.py, milestone M11.

Energies, multipliers and density matrices of CCSD and CCSD(T) for one model, from the definitions.
A determinant is a bit pattern of spin orbitals; creation and annihilation operators act on it one at
a time, each with the parity of the electrons below it. This file contains NO working equation: no
formula of a residual, a multiplier equation, a density, a triples numerator or a derivative of the
triples energy, no spin block and no closed-shell form of an equation.

  CC-EQ-003  energy and residual: components of exp(-T) H exp(T) |0>
  CC-EQ-024  the derivative of the residual as a matrix, column by column: components of
             exp(-T) H tau exp(T) |0> - tau exp(-T) H exp(T) |0> for each excitation tau
  multipliers: that matrix transposed, a dense linear system
  density matrices: <0|(1 + Lambda) exp(-T)  P+ Q  exp(T)|0> and the same with P+ Q+ S R
  CC-EQ-030  the linear equations of the triples with the Fock operator on determinants, in any
             orbitals, and the energy as <T2|V|T3> + <T1|V|T3> + <T2|F_ov|T3>
  derivatives of that energy: these definitions are linear in t1, t2, V and F_ov, so the derivative
             along one element is the same expression with that element's operator in one place; for
             F between orbitals of one class the linear equations are differentiated. One element at
             a time, forwards; no second linear system for a multiplier of the triples.

Numbers are integers in units of 2^-BITS. Nothing depends on a library, on the order of a dictionary
or on the version of Python.
"""

import itertools
from operator import mul

BITS = 768  # 231 decimal digits
ONE = 1 << BITS


class Fault(Exception):
    """A check that does not hold."""


def require(ok, what):
    if not ok:
        raise Fault(what)


def fixed(x):
    """The nearest unit to a fraction or an integer."""
    return (2 * x.numerator * ONE + x.denominator) // (2 * x.denominator)


def dot(a, b):
    return sum(map(mul, a, b)) >> BITS


def times(rows, x):
    return [dot(row, x) for row in rows]


def transposed(rows):
    return [list(row) for row in zip(*rows)]


def inverse(rows):
    """The inverse of a square matrix, as rows."""
    n = len(rows)
    return transposed(solve(rows, [[ONE * (i == j) for i in range(n)] for j in range(n)]))


def solve(rows, rights):
    """Solutions of a square system for several right sides: elimination with the largest pivot."""
    n = len(rows)
    if all(not x for i, row in enumerate(rows) for j, x in enumerate(row) if i != j):
        require(all(row[i] for i, row in enumerate(rows)), "a singular linear system")
        return [[(x << BITS) // rows[i][i] if x else 0 for i, x in enumerate(b)] for b in rights]
    rows = [list(row) + [b[i] for b in rights] for i, row in enumerate(rows)]
    for j in range(n):
        best = max(range(j, n), key=lambda i: abs(rows[i][j]))
        require(abs(rows[best][j]) > 1 << (BITS // 2), "a singular linear system")
        rows[j], rows[best] = rows[best], rows[j]
        head = [(k, x) for k, x in enumerate(rows[j]) if k >= j and x]
        for i in range(j + 1, n):
            if rows[i][j]:
                row, factor = rows[i], (rows[i][j] << BITS) // rows[j][j]
                for k, x in head:
                    row[k] -= factor * x >> BITS
    out = []
    for column in range(n, n + len(rights)):
        x = [0] * n
        for j in reversed(range(n)):
            x[j] = ((rows[j][column] - dot(rows[j][j + 1 : n], x[j + 1 :])) << BITS) // rows[j][j]
        out.append(x)
    return out


# ---- operators on one determinant: (pattern, sign) or None -------------------------------------
def act(pattern, annihilated, created):
    """The operators of `annihilated` in this order, then those of `created` in this order."""
    sign = 1
    for p in annihilated:
        if not pattern >> p & 1:
            return None
        if (pattern & ((1 << p) - 1)).bit_count() & 1:
            sign = -sign
        pattern ^= 1 << p
    for p in created:
        if pattern >> p & 1:
            return None
        if (pattern & ((1 << p) - 1)).bit_count() & 1:
            sign = -sign
        pattern ^= 1 << p
    return pattern, sign


class Space:
    """Spin orbitals, determinants and tables of signs; no integral. `sizes` are (orbitals, occupied,
    frozen) of alpha and beta; frozen orbitals come first, then active occupied, then virtual."""

    def __init__(self, sizes):
        self.sizes = sizes
        self.offset = (0, sizes[0][0])
        self.n = sizes[0][0] + sizes[1][0]
        self.spin = [0] * sizes[0][0] + [1] * sizes[1][0]
        self.occupied, self.holes, self.virtual = [], [], []
        for (n, o, f), at in zip(sizes, self.offset):
            self.occupied += range(at, at + o)
            self.holes += range(at + f, at + o)
            self.virtual += range(at + o, at + n)
        self.reference = sum(1 << p for p in self.occupied)
        self.active = set(self.holes) | set(self.virtual)
        # determinants by excitation level, frozen orbitals occupied
        self.patterns, self.level = [], []
        for level in range(5):
            for holes in itertools.combinations(self.holes, level):
                for particles in itertools.combinations(self.virtual, level):
                    if sum(self.spin[i] for i in holes) == sum(self.spin[a] for a in particles):
                        self.patterns.append(act(self.reference, holes, particles)[0])
                        self.level.append(level)
        self.place = {pattern: k for k, pattern in enumerate(self.patterns)}
        self.low = self.level.count(0) + self.level.count(1) + self.level.count(2)
        self.triples = [k for k, level in enumerate(self.level) if level == 3]
        # excitations: (holes, particles), and the determinant and sign of a_A+ a_B+ a_J a_I |0>
        self.excitations = []
        for rank in (1, 2):
            for holes in itertools.combinations(self.holes, rank):
                for particles in itertools.combinations(self.virtual, rank):
                    if [self.spin[i] for i in holes] == [self.spin[a] for a in particles]:
                        self.excitations.append((holes, particles))
        self.singles = sum(len(holes) == 1 for holes, _ in self.excitations)
        self.moves = []  # for each excitation: (from, to, sign)
        for holes, particles in self.excitations:
            table = []
            for k, pattern in enumerate(self.patterns):
                if self.level[k] + len(holes) <= 4:
                    image = act(pattern, holes, particles[::-1])
                    if image:
                        table.append((k, self.place[image[0]], image[1]))
            self.moves.append(table)
        self.low_moves = [[move for move in table if move[1] < self.low] for table in self.moves]
        self.target = [table[0][1:] for table in self.moves]  # from the reference, which comes first
        require(all(table[0][0] == 0 for table in self.moves), "the reference is the first determinant")
        self.one, self.two = {}, {}
        self.pairs = list(itertools.combinations(range(self.n), 2))
        self._elements()

    def _elements(self):
        """(bra, ket, sign) of P+ Q and of P+ Q+ S R, P < Q, R < S, for the elements that are needed:
        bra up to level two, and for P+ Q between two triples."""
        for ket, pattern in enumerate(self.patterns):
            for q in range(self.n):
                for p in range(self.n):
                    if self.spin[p] == self.spin[q]:
                        self._element(self.one, (p, q), act(pattern, (q,), (p,)), ket)
            occupied = [p for p in range(self.n) if pattern >> p & 1]
            for r, s in itertools.combinations(occupied, 2):
                lowered, sign = act(pattern, (r, s), ())
                spins = self.spin[r] + self.spin[s]
                for p, q in self.pairs:
                    if self.spin[p] + self.spin[q] == spins:
                        image = act(lowered, (), (q, p))
                        if image:
                            self._element(self.two, (p, q, r, s), (image[0], sign * image[1]), ket)

    def _element(self, table, key, image, ket):
        bra = self.place.get(image[0]) if image else None
        if bra is not None and (bra < self.low or self.level[bra] == self.level[ket] == 3):
            table.setdefault(key, []).append((bra, ket, image[1]))

    def pair_images(self):
        """The pairs (PQ, RS), PQ <= RS, of an electron pair operator that conserves both spins."""
        for x, (p, q) in enumerate(self.pairs):
            for r, s in self.pairs[x:]:
                if self.spin[p] + self.spin[q] == self.spin[r] + self.spin[s]:
                    yield (p, q), (r, s)

    # states are lists over the determinants
    def cluster(self, t, state, low=False):
        """T on a state; with `low` only the part up to level two."""
        out = [0] * len(self.patterns)
        for x, table in zip(t, self.low_moves if low else self.moves):
            if x:
                for start, end, sign in table:
                    if state[start]:
                        out[end] += sign * x * state[start]
        return [x >> BITS for x in out]

    def exponential(self, t, state, sign, low=False):
        """exp(sign T) on a state; levels above four, or with `low` above two, are dropped."""
        out, term = list(state), state
        for order in range(1, 5):
            term = [sign * x // order for x in self.cluster(t, term, low)]
            if not any(term):
                break
            out = [x + y for x, y in zip(out, term)]
        return out

    def raised(self, number, state):
        out = [0] * len(self.patterns)
        for start, end, sign in self.moves[number]:
            out[end] = sign * state[start]
        return out

    def components(self, state):
        return [sign * state[end] for end, sign in self.target]

    def vector(self, amplitudes):
        """sum of amplitude times excitation, on the reference."""
        out = [0] * len(self.patterns)
        for x, (end, sign) in zip(amplitudes, self.target):
            out[end] = sign * x
        return out


class Operators:
    """One Hamiltonian over a Space. h[P, Q] and g[P, Q, R, S] = <PQ||RS> with P < Q, R < S are
    dictionaries of numbers; an element that is missing is zero."""

    def __init__(self, space, h, g, nuclear=0, fock=None):
        self.space, self.h, self.g, self.nuclear = space, h, g, nuclear
        self.field = mean_field(space, g)
        # CC-EQ-001; `fock` can hold the same numbers without the rounding of the sums
        self.fock = fock or added(h, self.field)
        self.rows = None

    def matrix(self, one, two, wanted):
        """Rows, by bra, of a one- and two-electron operator for the kets that are `wanted`."""
        rows = {}
        for operator, table in ((one, self.space.one), (two, self.space.two)):
            for key, x in operator.items():
                if x:
                    for bra, ket, sign in table.get(key, ()):
                        if wanted(bra, ket):
                            row = rows.setdefault(bra, {})
                            row[ket] = row.get(ket, 0) + sign * x
        return {bra: (list(row), list(row.values())) for bra, row in rows.items()}

    def hamiltonian(self, state):
        """H on a state, without the nuclear repulsion, up to level two."""
        space = self.space
        if self.rows is None:
            self.rows = self.matrix(self.h, self.g, lambda bra, ket: bra < space.low)
        out = [0] * len(space.patterns)
        for bra, (kets, values) in self.rows.items():
            out[bra] = sum(x * state[ket] for ket, x in zip(kets, values)) >> BITS
        return out

    def reference_energy(self):
        return self.nuclear + self.hamiltonian(unit_state(self.space))[0]

    def residual(self, t):
        """CC-EQ-003: the energy, the residual, and the states exp(T)|0>, exp(-T) H exp(T)|0>."""
        space = self.space
        ket = space.exponential(t, unit_state(space), 1)
        image = space.exponential(t, self.hamiltonian(ket), -1, low=True)
        return self.nuclear + image[0], space.components(image), ket, image

    def jacobian(self, t, ket, image):
        """Columns of CC-EQ-024, and the derivative of the energy."""
        space, columns, slope = self.space, [], []
        for number in range(len(t)):
            out = space.exponential(t, self.hamiltonian(space.raised(number, ket)), -1, low=True)
            columns.append([x - y for x, y in zip(space.components(out), space.components(space.raised(number, image)))])
            slope.append(out[0])
        return columns, slope

    def amplitudes(self, start=None, inverted=None):
        """The CCSD solution, its energy and the number of plain steps. From t = 0 the steps of CC-EQ-023
        without extrapolation lead near to it; then, or from `start`, steps with a fixed inverse of the
        derivative matrix make it exact."""
        gaps = [sum(self.fock.get((i, i), 0) for i in holes) - sum(self.fock.get((a, a), 0) for a in particles)
                for holes, particles in self.space.excitations]
        t, plain, last = list(start or [0] * len(gaps)), 0, None
        for _ in range(1000):
            energy, omega, ket, image = self.residual(t)
            size = max(map(abs, omega), default=0)
            if last is not None and size < 1 << 40 and 2 * size > last:  # only rounding errors are left
                return t, energy, plain
            require(size < 1 << (BITS + 10), "the amplitudes diverge")
            last = size
            if inverted is None and size > ONE >> 27:
                t = [x + (y << BITS) // gap for x, y, gap in zip(t, omega, gaps)]
                plain += 1
                continue
            if inverted is None:
                inverted = inverse(transposed(self.jacobian(t, ket, image)[0]))
            t = [x - y for x, y in zip(t, times(inverted, omega))]
        raise Fault("the amplitudes do not converge")


def unit_state(space):
    return [ONE] + [0] * (len(space.patterns) - 1)


def added(a, b, factor=1):
    out = dict(a)
    for key, x in b.items():
        out[key] = out.get(key, 0) + factor * x
    return out


def element(g, p, q, r, s):
    """<PQ||RS> from the elements with P < Q, R < S."""
    if p == q or r == s:
        return 0
    x = g.get((min(p, q), max(p, q), min(r, s), max(r, s)), 0)
    return x if (p < q) == (r < s) else -x


def mean_field(space, g):
    """sum over the occupied K of <PK||QK>."""
    out = {}
    for (p, q, r, s), x in g.items():
        for (a, b), (c, d) in (((p, q), (r, s)), ((q, p), (r, s)), ((p, q), (s, r)), ((q, p), (s, r))):
            if b == d and space.reference >> b & 1:
                out[a, c] = out.get((a, c), 0) + (x if ((a, b) == (p, q)) == ((c, d) == (r, s)) else -x)
    return out


# ---- density matrices of a pair of states ------------------------------------------------------
def left_state(space, t, multipliers):
    """<0|(1 + Lambda) exp(-T) as numbers over the determinants up to level two."""
    out = [0] * len(space.patterns)
    # its element with a determinant D is that of exp(-T)|D> with <0|(1 + Lambda)
    weight = space.vector(multipliers)
    weight[0] = ONE
    for number in range(space.low):
        state = [0] * len(space.patterns)
        state[number] = ONE
        out[number] = dot(weight[: space.low], space.exponential(t, state, -1, low=True)[: space.low])
    return out


def expectation_values(space, left, right):
    """<left|P+ Q|right> and <left|P+ Q+ S R|right>, P < Q, R < S, not symmetrized."""
    def lowered(state, orbitals):
        out = {}
        for pattern, x in zip(space.patterns, state):
            image = act(pattern, orbitals, ()) if x else None
            if image:
                out[image[0]] = image[1] * x
        return out

    def product(a, b):
        return sum(x * b[pattern] for pattern, x in a.items() if pattern in b) >> BITS

    bras, kets = ({key: lowered(state, key) for key in [(p,) for p in range(space.n)] + space.pairs} for state in (left, right))
    spins = {key: sum(space.spin[p] for p in key) for key in bras}
    one, two = {}, {}
    for a, b in itertools.product(bras, kets):
        if len(a) == len(b) and spins[a] == spins[b]:
            x = product(bras[a], kets[b])
            if x:
                (one if len(a) == 1 else two)[a + b] = x
    return one, two


# ---- triples -----------------------------------------------------------------------------------
class Triples:
    """E(T) of CC-EQ-030 for amplitudes t, integrals g and a Fock matrix."""

    def __init__(self, operators, t):
        self.operators, self.space, self.t = operators, operators.space, t
        space = self.space
        self.at = {ket: k for k, ket in enumerate(space.triples)}
        self.bra = space.vector(t)
        self.doubles = space.vector([0] * space.singles + t[space.singles :])
        virtual = set(space.virtual)
        self.coupling = {(i, a) for i in space.holes for a in space.virtual}
        self.same = {(p, q) for p in space.active for q in space.active if (p in virtual) == (q in virtual)}
        fock = operators.fock
        self.v = self.two_body(operators.g)
        self.f = self.lowering(fock)
        size = range(len(space.triples))
        self.matrix = [[0] * len(size) for _ in size]
        trace = sum(fock.get((i, i), 0) for i in space.holes)
        for i in size:
            self.matrix[i][i] = trace
        for i, j, x in self.class_operator(fock):
            self.matrix[i][j] -= x
        self.source = self.numerator(self.v, None, self.doubles)
        self.c = self.solved(self.source)
        self.n = self.numerator(self.v, self.f, self.bra)
        self.energy = dot(self.n, self.c)

    def two_body(self, g):
        """V in normal order: the two-electron operator minus its part in the Fock operator. Only elements
        between a triple and a lower determinant are used, where the constants do not matter."""
        field = {key: -x for key, x in mean_field(self.space, g).items()}
        return self.operators.matrix(field, g, lambda bra, ket: bra < self.space.low and ket in self.at)

    def lowering(self, fock):
        """F_ov, which takes a triple to a double."""
        return self.operators.matrix({k: x for k, x in fock.items() if k in self.coupling}, {},
                                     lambda bra, ket: bra < self.space.low and ket in self.at)

    def class_operator(self, fock):
        """Elements of F between active orbitals of one class, on the triples."""
        for key, x in fock.items():
            if key in self.same and x:
                for bra, ket, sign in self.space.one.get(key, ()):
                    if bra in self.at and ket in self.at:
                        yield self.at[bra], self.at[ket], sign * x

    def numerator(self, v, f, state):
        """<state|V + F_ov|triple>; F_ov acts to the doubles. Without F_ov and for the doubles this is, for
        real numbers, the triples part of V T2|0>. T2 V|0> has none: V|0> contains doubles only."""
        out = [0] * len(self.space.triples)
        for operator, bra in ((v, state), (f, self.doubles if state is self.bra else state)):
            for row, (kets, values) in (operator or {}).items():
                if bra[row]:
                    for ket, x in zip(kets, values):
                        out[self.at[ket]] += bra[row] * x
        return [x >> BITS for x in out]

    def solved(self, right):
        """Minus F of one class, without <0|F|0>, on the triples: CC-EQ-030."""
        return solve(self.matrix, [right])[0] if any(right) else right

    def change(self, source=None, numerator=None):
        """The derivative of the energy if the source and the numerator have these derivatives."""
        out = dot(numerator, self.c) if numerator else 0
        return out + (dot(self.n, self.solved(source)) if source else 0)

    def by_amplitudes(self):
        """dE/dt for every excitation."""
        out, space = [], self.space
        for number in range(len(self.t)):
            unit = space.vector([ONE * (k == number) for k in range(len(self.t))])
            double = number >= space.singles
            numerator = self.numerator(self.v, self.f if double else None, unit)
            out.append(self.change(self.numerator(self.v, None, unit) if double else None, numerator))
        return out

    def by_fock(self):
        """D_PQ: dE = sum D_PQ df_PQ for symmetric df, so half of the derivative if P is not Q."""
        out, spin = {}, self.space.spin
        for p, q in itertools.combinations_with_replacement(range(self.space.n), 2):
            if spin[p] != spin[q]:
                continue
            direction = {(p, q): ONE, (q, p): ONE}
            change = self.change(numerator=self.numerator({}, self.lowering(direction), self.bra))
            right = [0] * len(self.c)
            trace = sum(direction.get((i, i), 0) for i in self.space.holes)
            for i, j, x in self.class_operator(direction):
                right[i] += x * self.c[j]
            right = [(x >> BITS) - (trace * y >> BITS) for x, y in zip(right, self.c)]
            change += self.change(source=right)
            out[p, q] = out[q, p] = change if p == q else change // 2
        return out

    def by_integrals(self):
        """Gamma: dE = 1/4 sum Gamma_PQRS d<PQ||RS> over all indices, elements P < Q, R < S."""
        out = {}
        for pq, rs in self.space.pair_images():
            v = self.two_body({pq + rs: ONE, rs + pq: ONE})
            change = self.change(self.numerator(v, None, self.doubles), self.numerator(v, None, self.bra)) if v else 0
            out[pq + rs] = out[rs + pq] = change if pq == rs else change // 2
        return out
