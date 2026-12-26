#!/usr/bin/env python3
"""Independent verifier of reduced density matrices, milestone M8.

docs/verification/rdm.md, "Independent verifier". A determinant is a bit
pattern of spin orbitals in the global order of DET-EQ-001 (orbital p with
alpha spin is bit p, with beta spin bit n + p) and a state is a dictionary from
patterns to complex integers. Creation and annihilation operators are applied
ONE AT A TIME, each with the parity of the electrons it passes, and overlaps are
summed. Every quantity comes from its operator definition:

  density matrices       <a_Pk ... a_P1 Psi | a_Qk ... a_Q1 Psi>  (NOT-EQ-011)
  condition matrices     the products of the row operators on the state, never
                         the closed forms RDM-EQ-017 to RDM-EQ-021
  energy, total spin     the Hamiltonian and S_x^2 + S_y^2 + S_z^2 applied to
                         the state

It uses no string ranks, no phase formula (RDM-EQ-004), no packing
(RDM-EQ-024), no matrix products and no MahoQC program. All of this is exact
integer arithmetic of the Python standard library.

The `lowest` records are the exception: they are numerical references, not exact
data. mpmath diagonalizes each condition matrix with 50 decimal working digits;
at most 40 significant digits are written, and a magnitude below 10^-40 is
written as zero. They prove no positivity; the exact statement is the L D L^+
factorization in tools/symbolic/verify_rdm.py.

The states are NOT normalized: the constant term of an operator identity is
multiplied by <Psi|Psi>, which the fixture states. The coefficients are small
enough for every integer of the fixture to be exact in binary32; the program
stops if one is not below 2^24. A `lowest` value need not be an integer.

Usage:
  rdm-oracle.py > modules/rdm/tests/data/rdm-fixture.txt   regenerate
  rdm-oracle.py --check FILE                               compare with FILE
  rdm-oracle.py --ci PROGRAM                               check test_ci_density
  rdm-oracle.py --states PROGRAM                           check test_ci_states

--ci runs PROGRAM --dump (M8 part B), takes the determinants and coefficients of
every state from it and requires that its elements of orders 1 and 2 are exactly
the nonzero ones computed here. It needs no mpmath. The determinants themselves
are those of the spaces that ci-oracle.py --check-dump verifies.

--states runs PROGRAM --dump (M8 part D) and requires that the transition matrices
of its pairs of states and the condition matrices of its states are exactly those
computed here. The lowest eigenvalues of each condition matrix, computed by the
program in every type of its build, are compared with a 90-digit numerical
reference within the allowance stated in check_conditions; those of complex
matrices with more than 40 rows are not compared.

Exit status 0, 1 for a difference, 77 if mpmath is needed and missing.

Fixture format: one record on a line, the first word being its kind; `#` starts
a comment. Complex numbers are pairs of integers. Tuples are spin orbitals.

  state NAME real|complex n N_alpha N_beta label...      starts a state
  coefficient PATTERN re im                              the input vector
  norm X                                                 <Psi|Psi>
  spin4 X                                                4 <S^2>
  density k P1..Pk Q1..Qk re im     nonzero elements of increasing tuples, for
                                    P <= Q in the order of Python tuples
  sample k P1..Pk Q1..Qk re im      elements of arbitrary tuples, also zeros
  bar1 p q re im; bar2 p q r s re im                     nonzero spin sums
  core X; fock p q re im; integral p q r s re im         a Hermitian operator
  energy2 X                                              twice its expectation
  condition NAME removed_alpha removed_beta label dimension border
  element i j re im                 nonzero upper triangle of the condition, rows
                                    in the order of conditions.hpp
  lowest X                          its lowest eigenvalue, numerical (see above)
  ket PATTERN re im; overlap re im; transition P Q re im
                                    a second state and <Psi|a_P^+ a_Q|ket>
"""

from __future__ import annotations

import itertools
import random
import subprocess
import sys

try:
    import mpmath
except ImportError:
    mpmath = None

SEED = 20261223
ORDERS = (1, 2, 3, 4)


class Gaussian:
    """A complex integer."""

    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = re
        self.im = im

    def __add__(self, other):
        return Gaussian(self.re + other.re, self.im + other.im)

    def __mul__(self, other):
        return Gaussian(
            self.re * other.re - self.im * other.im, self.re * other.im + self.im * other.re
        )

    def __neg__(self):
        return Gaussian(-self.re, -self.im)

    def conj(self):
        return Gaussian(self.re, -self.im)

    def __bool__(self):
        return self.re != 0 or self.im != 0

    def __str__(self):
        for part in (self.re, self.im):
            if abs(part) >= 2**24:
                raise SystemExit("a fixture value is not exact in binary32")
        return f"{self.re} {self.im}"


ZERO = Gaussian(0)


def annihilate(orbital, state):
    result = {}
    for pattern, value in state.items():
        if pattern >> orbital & 1:
            passed = bin(pattern & ((1 << orbital) - 1)).count("1")
            result[pattern ^ (1 << orbital)] = -value if passed % 2 else value
    return result


def create(orbital, state):
    result = {}
    for pattern, value in state.items():
        if not pattern >> orbital & 1:
            passed = bin(pattern & ((1 << orbital) - 1)).count("1")
            result[pattern | (1 << orbital)] = -value if passed % 2 else value
    return result


def act(operators, state):
    """Apply a product written left to right as (orbital, is_creator)."""
    for orbital, creator in reversed(operators):
        state = create(orbital, state) if creator else annihilate(orbital, state)
    return state


def adjoint(operators):
    return [(orbital, not creator) for orbital, creator in reversed(operators)]


def overlap(bra, ket):
    total = ZERO
    for pattern, value in ket.items():
        if pattern in bra:
            total = total + bra[pattern].conj() * value
    return total


def add(target, state, factor):
    for pattern, value in state.items():
        target[pattern] = target.get(pattern, ZERO) + factor * value


def removed(orbitals, state):
    """a_Qk ... a_Q1 |state>: Q1 acts first."""
    for orbital in orbitals:
        state = annihilate(orbital, state)
    return state


def label_of(spin_orbitals, labels):
    code = 0
    for orbital in spin_orbitals:
        code ^= labels[orbital % len(labels)]
    return code


def make_state(rng, n, alpha, beta, labels, label, is_real, keep=None):
    """Random nonzero coefficients on the determinants of one label."""
    patterns = []
    for a in itertools.combinations(range(n), alpha):
        for b in itertools.combinations(range(n, 2 * n), beta):
            if label_of(a + b, labels) == label:
                patterns.append(sum(1 << orbital for orbital in a + b))
    if keep is not None:
        patterns = sorted(rng.sample(patterns, keep))
    state = {}
    for pattern in patterns:
        value = ZERO
        while not value:
            value = Gaussian(rng.randint(-2, 2), 0 if is_real else rng.randint(-2, 2))
        state[pattern] = value
    return state


def write_densities(out, rng, n, state):
    modes = range(2 * n)
    for k in ORDERS:
        vectors = {t: removed(t, state) for t in itertools.combinations(modes, k)}
        for upper, lower in itertools.combinations_with_replacement(vectors, 2):
            value = overlap(vectors[upper], vectors[lower])
            if value:
                out.append(f"density {k} {words(upper)} {words(lower)} {value}")
        # Tuples in any order, half of them a permuted pair with a nonzero element.
        nonzero = [
            (u, l) for u in vectors for l in vectors if overlap(vectors[u], vectors[l])
        ]
        for number in range(24):
            if number % 2 and nonzero:
                upper, lower = (rng.sample(t, k) for t in rng.choice(nonzero))
            else:
                upper, lower = ([rng.randrange(2 * n) for _ in range(k)] for _ in range(2))
            value = overlap(removed(upper, state), removed(lower, state))
            out.append(f"sample {k} {words(upper)} {words(lower)} {value}")


def words(values):
    return " ".join(str(value) for value in values)


def write_spin_sums(out, n, state):
    spins = (0, n)
    for p, q in itertools.product(range(n), repeat=2):
        total = ZERO
        for s in spins:
            total = total + overlap(removed((p + s,), state), removed((q + s,), state))
        if total:
            out.append(f"bar1 {p} {q} {total}")
    for p, q, r, s in itertools.product(range(n), repeat=4):
        total = ZERO
        for a, b in itertools.product(spins, repeat=2):
            total = total + overlap(
                removed((p + a, q + b), state), removed((r + a, s + b), state)
            )
        if total:
            out.append(f"bar2 {p} {q} {r} {s} {total}")


def write_spin(out, n, state):
    # 4 S^2 = (S_+ + S_-)^2 - (S_+ - S_-)^2 + (2 S_z)^2, each square formed as
    # the squared norm of its (anti-)Hermitian factor on the state.
    plus, minus, twice_z = {}, {}, {}
    for p in range(n):
        raised = act([(p, True), (n + p, False)], state)
        lowered = act([(n + p, True), (p, False)], state)
        add(plus, raised, Gaussian(1))
        add(plus, lowered, Gaussian(1))
        add(minus, raised, Gaussian(1))
        add(minus, lowered, Gaussian(-1))
        add(twice_z, act([(p, True), (p, False)], state), Gaussian(1))
        add(twice_z, act([(n + p, True), (n + p, False)], state), Gaussian(-1))
    total = sum(overlap(v, v).re for v in (plus, minus, twice_z))
    out.append(f"spin4 {total}")


def write_energy(out, rng, n, state, is_real):
    def number(real_only):
        return Gaussian(rng.randint(-3, 3), 0 if real_only or is_real else rng.randint(-3, 3))

    fock, integral = {}, {}
    for p, q in itertools.combinations_with_replacement(range(n), 2):
        fock[p, q] = number(p == q)
        fock[q, p] = fock[p, q].conj()
    # (pq|rs) = (rs|pq) and conj (pq|rs) = (qp|sr); no other symmetry.
    for key in itertools.product(range(n), repeat=4):
        if key not in integral:
            p, q, r, s = key
            value = number((p, q, r, s) in ((q, p, s, r), (s, r, q, p)))
            integral[p, q, r, s] = integral[r, s, p, q] = value
            integral[q, p, s, r] = integral[s, r, q, p] = value.conj()
    core = rng.randint(-5, 5)
    # Twice the operator: 2 E_core + 2 sum F_pq E_pq
    # + sum (pq|rs) (E_pq E_rs - delta_qr E_ps), as in CI-EQ-003.
    def excite(p, q, vector):
        result = {}
        for s in (0, n):
            add(result, act([(p + s, True), (q + s, False)], vector), Gaussian(1))
        return result

    image = {}
    add(image, state, Gaussian(2 * core))
    for (p, q), value in fock.items():
        add(image, excite(p, q, state), Gaussian(2) * value)
    for (p, q, r, s), value in integral.items():
        add(image, excite(p, q, excite(r, s, state)), value)
        if q == r:
            add(image, excite(p, s, state), -value)
    total = overlap(state, image)
    assert total.im == 0
    out.append(f"core {core}")
    out.extend(f"fock {words(key)} {value}" for key, value in fock.items() if value)
    out.extend(f"integral {words(key)} {value}" for key, value in integral.items() if value)
    out.append(f"energy2 {total.re}")


def row_operators(name, modes):
    """(row operator, is_border) in the documented order of conditions.hpp."""
    pairs = list(itertools.combinations(modes, 2))
    if name == "p":  # a_Q a_P
        return [([(q, False), (p, False)], False) for p, q in pairs]
    if name == "q":  # a_P^+ a_Q^+
        return [([(p, True), (q, True)], False) for p, q in pairs]
    if name == "g":  # a_P^+ a_Q
        return [([(p, True), (q, False)], False) for p in modes for q in modes]
    if name == "t1":  # a_R a_Q a_P
        return [
            ([(r, False), (q, False), (p, False)], False)
            for p, q, r in itertools.combinations(modes, 3)
        ]
    rows = [([(p, True), (r, False), (q, False)], False) for p in modes for q, r in pairs]
    if name == "t2_prime":
        rows += [([(s, False)], True) for s in modes]
    return rows


def condition_matrices(n, labels, state):
    """(name, key, number of border rows, matrix) of every block, in order."""
    modes = range(2 * n)
    for name in ("p", "q", "g", "t1", "t2", "t2_prime"):
        blocks = {}
        for operators, border in row_operators(name, modes):
            counts = [0, 0]
            for orbital, creator in operators:
                counts[orbital >= n] += -1 if creator else 1
            key = (*counts, label_of([orbital for orbital, _ in operators], labels))
            blocks.setdefault(key, []).append((operators, border))
        for key in sorted(blocks):
            rows = blocks[key]
            # <Psi| O_I^+ O_J |Psi>, and for t1, t2 also <Psi| O_J O_I^+ |Psi>
            # unless the row belongs to the border.
            first = [act(operators, state) for operators, _ in rows]
            second = [
                {} if border or name in ("p", "q", "g") else act(adjoint(operators), state)
                for operators, border in rows
            ]
            size = len(rows)
            matrix = [[ZERO] * size for _ in range(size)]
            for i in range(size):
                for j in range(i, size):
                    value = overlap(first[i], first[j]) + overlap(second[j], second[i])
                    matrix[i][j], matrix[j][i] = value, value.conj()
            yield name, key, sum(border for _, border in rows), matrix


def lowest_eigenvalue(matrix, real_only=False):
    size = len(matrix)
    dense = mpmath.matrix(size, size)
    if real_only and all(value.im == 0 for row in matrix for value in row):
        for i, j in itertools.product(range(size), repeat=2):
            dense[i, j] = mpmath.mpf(matrix[i][j].re)
        return min(mpmath.eigsy(dense, eigvals_only=True))
    for i, j in itertools.product(range(size), repeat=2):
        dense[i, j] = mpmath.mpc(matrix[i][j].re, matrix[i][j].im)
    return min(mpmath.eighe(dense, eigvals_only=True))


def write_conditions(out, n, labels, state):
    for name, key, border_rows, matrix in condition_matrices(n, labels, state):
        size = len(matrix)
        out.append(f"condition {name} {words(key)} {size} {border_rows}")
        for i in range(size):
            for j in range(i, size):
                # T2 is not written: it is the leading part of T2', which
                # follows; its lowest eigenvalue is written.
                if matrix[i][j] and name != "t2":
                    out.append(f"element {i} {j} {matrix[i][j]}")
        lowest = lowest_eigenvalue(matrix)
        if abs(lowest) < mpmath.mpf(10) ** -40:
            lowest = mpmath.mpf(0)
        out.append(f"lowest {mpmath.nstr(lowest, 40)}")


def write_state(out, rng, name, n, alpha, beta, labels, state, conditions=False, energy=True):
    is_real = all(value.im == 0 for value in state.values())
    kind = "real" if is_real else "complex"
    out.append(f"state {name} {kind} {n} {alpha} {beta} {words(labels)}")
    out.extend(f"coefficient {pattern} {value}" for pattern, value in state.items())
    out.append(f"norm {overlap(state, state).re}")
    write_spin(out, n, state)
    write_densities(out, rng, n, state)
    write_spin_sums(out, n, state)
    if energy:
        write_energy(out, rng, n, state, is_real)
    if conditions:
        write_conditions(out, n, labels, state)


def write_transition(out, n, bra, ket):
    out.extend(f"ket {pattern} {value}" for pattern, value in ket.items())
    out.append(f"overlap {overlap(bra, ket)}")
    for p, q in itertools.product(range(2 * n), repeat=2):
        value = overlap(removed((p,), bra), removed((q,), ket))
        if value:
            out.append(f"transition {p} {q} {value}")


def fixture():
    mpmath.mp.dps = 50
    rng = random.Random(SEED)
    out = [
        "# Reduced density matrices of small states, in exact integers.",
        "# Written by tools/reference/rdm-oracle.py; its header describes the format.",
        "# Provenance: operator action on determinants only, no MahoQC program and",
        "# no other program. The input vectors are the `coefficient` and `ket` lines.",
        f"# Seed: {SEED} (Python random.Random). Precision: exact; `lowest`: 50 digits.",
        "# Regenerate: tools/reference/rdm-oracle.py > modules/rdm/tests/data/rdm-fixture.txt",
    ]
    none = [0, 0, 0]
    for is_real in (True, False):
        kind = "real" if is_real else "complex"
        state = make_state(rng, 3, 2, 1, none, 0, is_real)
        write_state(out, rng, f"doublet-{kind}", 3, 2, 1, none, state, conditions=True)
        write_transition(out, 3, state, make_state(rng, 3, 2, 1, none, 0, is_real))
        labels = [1, 2, 1]
        state = make_state(rng, 3, 2, 2, labels, 3, is_real)
        write_state(out, rng, f"labels-{kind}", 3, 2, 2, labels, state, conditions=True)
        # A truncated set of determinants with nonzero blocks of every order.
        state = make_state(rng, 4, 2, 2, [0] * 4, 0, is_real, keep=7)
        write_state(out, rng, f"truncated-{kind}", 4, 2, 2, [0] * 4, state)
    # One electron, c = (1, i): k > N, a zero partial-trace factor.
    one = {1: Gaussian(1), 2: Gaussian(0, 1)}
    write_state(out, rng, "one-electron", 2, 1, 0, [0, 0], one, conditions=True)
    # One electron per spin block exhausted, and one determinant.
    write_state(out, rng, "high-spin", 3, 2, 0, none, make_state(rng, 3, 2, 0, none, 0, False))
    write_state(out, rng, "determinant", 3, 2, 1, none, {0b001011: Gaussian(1)}, conditions=True)
    write_state(out, rng, "closed-shell", 3, 2, 2, none, {0b011011: Gaussian(1)})
    # c1 |1 1bar> + c2 |2 2bar>
    pair = {0b0101: Gaussian(1, 1), 0b1010: Gaussian(2, -1)}
    write_state(out, rng, "pair", 2, 1, 1, [1, 2], pair, conditions=True)
    # The triplet pair at projections 1, 0 and -1; the middle one has norm two.
    triplet = {
        "plus": (2, 0, {0b0011: Gaussian(1)}),
        "zero": (1, 1, act([(2, True), (0, False)], {0b0011: Gaussian(1)})),
        "minus": (0, 2, {0b1100: Gaussian(1)}),
    }
    add(triplet["zero"][2], act([(3, True), (1, False)], {0b0011: Gaussian(1)}), Gaussian(1))
    for name, (alpha, beta, state) in triplet.items():
        write_state(out, rng, f"triplet-{name}", 2, alpha, beta, [0, 0], state, energy=False)
    # The singlet of one excitation from a closed shell of one orbital.
    singlet = {0b1001: Gaussian(1), 0b0110: Gaussian(1)}
    write_state(out, rng, "singlet-excitation", 2, 1, 1, [0, 0], singlet)
    write_state(out, rng, "filled", 2, 2, 2, [0, 0], {0b1111: Gaussian(1)}, conditions=True)
    return "\n".join(out) + "\n"


def check_squared(name, n, state, integrals, dumped):
    """RDM-EQ-013 of the program against the norm of H' |state>, RDM-EQ-025.

    `integrals` maps (p, q) to F_pq and (p, q, r, s) to (pq|rs). The image is
    twice H' |state>, so that it stays an integer. Returns the number of
    failures and whether the image leaves the space.
    """
    image = {}
    for indices, value in integrals.items():
        for spins in itertools.product((0, n), repeat=len(indices) // 2):
            if len(indices) == 2:
                (p, q), (first,) = indices, spins
                operators, factor = [(p + first, True), (q + first, False)], 2 * value
            else:
                (p, q, r, s), (first, second) = indices, spins
                operators = [(p + first, True), (r + second, True)]
                operators += [(s + second, False), (q + first, False)]
                factor = value
            add(image, act(operators, state), Gaussian(factor))
    norm = overlap(image, image).re
    inside = overlap(*[{key: c for key, c in image.items() if key in state}] * 2).re
    total, imaginary, complete = dumped
    if 4 * total != norm or imaginary != 0 or (norm == inside) != bool(complete):
        print(
            f"{name}: squared Hamiltonian: computed {norm}/4 with {inside}/4 inside, "
            f"program {dumped}",
            file=sys.stderr,
        )
        return 1
    return 0


def check_ci_state(name, n, state, dumped):
    expected = {}
    for k in (1, 2, 3, 4):
        vectors = {t: removed(t, state) for t in itertools.combinations(range(2 * n), k)}
        for upper, lower in itertools.combinations_with_replacement(vectors, 2):
            value = overlap(vectors[upper], vectors[lower])
            if value:
                expected[upper, lower] = (value.re, value.im)
    for key in expected.keys() | dumped.keys():
        if expected.get(key) != dumped.get(key):
            print(
                f"{name}: element {key}: computed {expected.get(key)}, "
                f"program {dumped.get(key)}",
                file=sys.stderr,
            )
            return 1
    return 0


def check_ci(program):
    run = subprocess.run([program, "--dump"], capture_output=True, text=True, check=False)
    lines = run.stdout.splitlines()
    if run.returncode != 0 or not lines or lines[-1] != "end":
        print(run.stderr or "incomplete dump", file=sys.stderr)
        return 1
    states = elements = failures = 0
    squares = 0
    name, n, state, dumped, integrals = None, 0, {}, {}, {}
    for line in lines:
        kind, *fields = line.split()
        if kind in ("ci", "end"):
            if name is not None:
                failures += check_ci_state(name, n, state, dumped)
                states += 1
                elements += len(dumped)
            if kind == "ci":
                name, n, state, dumped, integrals = fields[0], int(fields[1]), {}, {}, {}
        elif kind == "coefficient":
            pattern, re, im = map(int, fields)
            state[pattern] = Gaussian(re, im)
        elif kind == "integral":
            *indices, value = map(int, fields)
            integrals[tuple(indices)] = value
        elif kind == "squared":
            failures += check_squared(name, n, state, integrals, tuple(map(int, fields)))
            squares += 1
        else:
            k, *values = map(int, fields)
            key = tuple(values[:k]), tuple(values[k : 2 * k])
            if key in dumped:
                print(f"{name}: element {key} twice", file=sys.stderr)
                return 1
            dumped[key] = tuple(values[2 * k :])
    if states < 100 or elements == 0 or squares < 14:
        print(f"only {states} states and {squares} squares", file=sys.stderr)
        return 1
    if failures:
        print("FAILED")
    else:
        print(f"{states} states, {elements} nonzero elements, {squares} squares agree")
    return 1 if failures else 0


EPSILON_BITS = {"binary32": 23, "binary64": 52, "binary128": 112, "mpfr": 255}


def check_pair(name, n, bra, ket, dumped):
    out = []
    write_transition(out, n, bra, ket)
    expected = {}
    for line in out:
        kind, *fields = line.split()
        if kind == "transition":
            expected[int(fields[0]), int(fields[1])] = tuple(map(int, fields[2:]))
    if expected != dumped:
        print(f"{name}: transition matrix differs", file=sys.stderr)
        return 1
    return 0


def check_conditions(name, n, labels, state, dumped):
    """Matrices exactly; each lowest eigenvalue within 16 eps d^(1/2) ||M||_F.

    That is an allowance for a backward stable eigensolver, not a proven bound.
    Returns the failures, the nonzero border elements and the eigenvalues.
    """
    failures = borders = values = 0
    computed = list(condition_matrices(n, labels, state))
    if [(c[0], c[1], len(c[3]), c[2]) for c in computed] != [entry[0] for entry in dumped]:
        print(f"{name}: condition blocks differ", file=sys.stderr)
        return 1, 0, 0
    for (condition, key, border_rows, matrix), (_, elements, lowest) in zip(computed, dumped):
        size = len(matrix)
        expected = {
            (i, j): (matrix[i][j].re, matrix[i][j].im)
            for i, j in itertools.product(range(size), repeat=2)
            if matrix[i][j]
        }
        if expected != elements:
            print(f"{name}: {condition} {key}: matrix differs", file=sys.stderr)
            failures += 1
        borders += sum(1 for i, j in expected if j < size - border_rows <= i)
        if not lowest:
            failures += 1
            continue
        if size > 40 and any(im for _, im in expected.values()):
            continue  # The matrix is checked; its eigenvalue would take most of the time.
        reference = lowest_eigenvalue(matrix, real_only=True)
        norm = mpmath.sqrt(sum(re * re + im * im for re, im in expected.values()))
        for kind, text in lowest:
            allowed = 16 * mpmath.mpf(2) ** -EPSILON_BITS[kind] * mpmath.sqrt(size) * norm
            values += 1
            if not abs(mpmath.mpf(text) - reference) <= allowed:
                print(
                    f"{name}: {condition} {key}: lowest eigenvalue {text} of {kind}, "
                    f"computed {mpmath.nstr(reference, 20)}",
                    file=sys.stderr,
                )
                failures += 1
    return failures, borders, values


def check_states(program):
    mpmath.mp.dps = 90
    run = subprocess.run([program, "--dump"], capture_output=True, text=True, check=False)
    lines = run.stdout.splitlines()
    if run.returncode != 0 or not lines or lines[-1] != "end":
        print(run.stderr or "incomplete dump", file=sys.stderr)
        return 1
    failures = pairs = states = nonzero = borders = values = 0
    head, vectors, dumped = None, {}, None
    for line in lines:
        kind, *fields = line.split()
        if kind in ("pair", "state", "end"):
            if head and head[0] == "pair":
                failures += check_pair(head[1], head[2], vectors["bra"], vectors["ket"], dumped)
                pairs += 1
                nonzero += len(dumped)
            elif head:
                failed, border, count = check_conditions(*head[1:], vectors["bra"], dumped)
                failures, borders, values = failures + failed, borders + border, values + count
                states += 1
            if kind != "end":
                head = [kind, fields[0], int(fields[1])]
                if kind == "state":
                    head.append(list(map(int, fields[2:])))
                vectors, dumped = {"bra": {}, "ket": {}}, {} if kind == "pair" else []
        elif kind in vectors:
            pattern, re, im = map(int, fields)
            vectors[kind][pattern] = Gaussian(re, im)
        elif kind == "transition":
            p, q, re, im = map(int, fields)
            dumped[p, q] = (re, im)
        elif kind == "condition":
            alpha, beta, label, size, border = map(int, fields[1:])
            dumped.append(((fields[0], (alpha, beta, label), size, border), {}, []))
        elif kind == "element":
            i, j, re, im = map(int, fields)
            dumped[-1][1][i, j] = (re, im)
        else:
            dumped[-1][2].append((fields[0], fields[1]))
    print(
        f"{pairs} pairs with {nonzero} nonzero elements, {states} states with "
        f"{borders} nonzero border elements and {values} lowest eigenvalues, "
        f"{failures} failures"
    )
    if pairs < 400 or states < 24 or nonzero == 0 or borders == 0:
        print("too few cases", file=sys.stderr)
        return 1
    return 1 if failures else 0


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--ci":
        return check_ci(sys.argv[2])
    if mpmath is None:
        print("rdm-oracle.py: mpmath is not available", file=sys.stderr)
        return 77
    if len(sys.argv) == 3 and sys.argv[1] == "--states":
        return check_states(sys.argv[2])
    if len(sys.argv) == 1:
        sys.stdout.write(fixture())
        return 0
    if len(sys.argv) != 3 or sys.argv[1] != "--check":
        print("usage: rdm-oracle.py [--check FILE | --ci PROGRAM | --states PROGRAM]", file=sys.stderr)
        return 1
    expected = fixture().splitlines()
    with open(sys.argv[2], encoding="utf-8") as stream:
        actual = stream.read().splitlines()
    if expected != actual:
        for number, (left, right) in enumerate(itertools.zip_longest(expected, actual), 1):
            if left != right:
                print(f"line {number}: computed {left!r}, file {right!r}", file=sys.stderr)
                return 1
    print(f"{len(expected)} lines agree with {sys.argv[2]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
