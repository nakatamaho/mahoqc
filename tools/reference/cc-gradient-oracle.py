#!/usr/bin/env python3
"""Independent verifier of the CCSD and CCSD(T) multipliers and densities, milestone M11.

Python without further packages. The method is in cc_gradient_operators.py: operators on determinants,
no working equation. This file makes the models, the records and the checks. From other verifiers it
takes the random input data of mp2_gradient_densities.py (orbitals, integrals that give the wanted
Fock matrices, reproducible integers) and the decimal text of cc-oracle.py, no result.

Usage:
  cc-gradient-oracle.py > modules/cc/tests/data/cc-gradient-fixture.txt     generate; --jobs N
  cc-gradient-oracle.py --check FILE    generate again, compare the text, and make the checks below
  cc-gradient-oracle.py --self-test     the checks below alone
  --model NAME                          only this model, may be repeated; not with --check
The checks run in every mode; generation prints them to standard error.
Exit status 0, or 1 if a check fails.

Checks, for every model, CCSD and CCSD(T):
  - the derivative of the converged energy, amplitudes solved again, along a random change of ALL
    elements of h and <PQ||RS> (orbitals and frozen set fixed) against the density matrices;
  - the same comparison must fail if a density matrix lacks a small part of the triples;
  - the energy from the density matrices; traces; no element with a frozen index in the connected part;
  - Theta against the derivative with respect to the orbital coefficients of its two-electron term;
  - the closed shell: both spins equal;
  - one model again in orbitals turned inside the active spaces, where F is not diagonal: the same
    energies and density matrices.

Fixture format: one record on a line, the first word being its kind; `#` starts a comment. S, T are
`alpha` or `beta`. All indices start at 0. Orbitals p of one spin: frozen, active occupied, virtual;
i, j, a, b are numbers in this same list. mu counts basis functions, which are orthonormal here. X is a
decimal number, 170 significant digits. An element that is not listed is ZERO. M is a model of energy
and state: `ccsd`, `ccsd(t)`, or `triples` for the part of (T) alone, at the converged amplitudes and
without the change of the multipliers. In an `rhf` case both spins are equal: only alpha and
alpha alpha, alpha beta are listed.

  case NAME rhf|uhf|rohf | seed N | note TEXT
  functions K
  space S n occupied frozen         n is smaller than K if functions outside the orbitals exist
  h mu nu X                         one-electron integrals, mu >= nu
  eri mu nu la ka X                 (mu nu|la ka), mu >= nu, la >= ka, (mu, nu) >= (la, ka)
  orbital S mu p X                  coefficients
  fock S p q X                      CC-EQ-001, p <= q; both blocks inside a class are diagonal, f_ia is not zero
  reference X                       E_ref; there is no nuclear repulsion
  energy ccsd X                     E_CCSD - E_ref
  energy triples X                  E(T)
  t1 S i a X | t2 S T i j a b X     converged amplitudes, the solution that the steps of CC-EQ-023 reach
                                    from zero; equal spins only i < j, a < b
  source1 S i a X | source2 S T i j a b X      dE(T) = sum s1 dt1 + 1/4 sum s2 dt2 over spin orbitals, so
                                    each unique amplitude once
  closed-source1 i a X | closed-source2 i j a b X    rhf: dE(T) = sum X dt_i^a + sum X dt_ij^ab over all
                                    ordered indices, t_i^a of one spin and t_ij^ab of alpha beta, the
                                    equal-spin amplitudes following them; X of (ij,ab) equals that of (ji,ba)
  lambda1 M S i a X | lambda2 M S T i j a b X        multipliers of `ccsd` and `ccsd(t)`: E + sum lambda1
                                    Omega1 + 1/4 sum lambda2 Omega2 is stationary in t
  correction M S p q X              D(0), p <= q, symmetric, without the occupation numbers; an element
                                    with p < q is half of the derivative with respect to f_pq = f_qp.
                                    For one spin, also in an rhf case. `ccsd(t)` contains `triples`
  connected M S T p q r s X         the connected two-electron part <p+ q+ s r>, p and r of spin S, q and s
                                    of T: the whole matrix minus the products of D(0) and the occupation
                                    numbers. (p,q) <= (r,s); equal spins only p < q, r < s. Listed for
                                    `ccsd` and `triples`
  theta M S mu p X                  sum over Q, S, T of <mu Q||S T> times the connected part (pQ,ST),
                                    for one spin; mu is any function
  matrix1 M S p q X                 gamma, p <= q, of one spin
  matrix2 M S T p q r s X           Gamma = <p+ q+ s r>, as `connected`, frozen orbitals included; `ccsd(t)` of
                                    the case rohf-core only
  end NAME COUNT                    number of records from `case` to here, without this one
"""

import argparse
import importlib.util
import itertools
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from operator import mul

import cc_gradient_operators as det
import mp2_gradient_densities as inputs
from cc_gradient_operators import BITS, ONE, Fault, element, fixed, require

SPINS = ("alpha", "beta")
MODELS = ("ccsd", "ccsd(t)")
DIGITS = 170
NOISE = 1 << (BITS - 640)  # 1e-192: a smaller number is a zero with rounding errors
STEP = BITS - 200          # exponent of the step 2^-200 of the differences
LIMIT = 1 << (BITS - 360)  # 2^-360, 4e-109: the square of the step with a large factor


def rounded_text(x):
    """The text of cc-oracle.py for a fraction."""
    global _text
    if _text is None:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cc-oracle.py")
        spec = importlib.util.spec_from_file_location("cc_oracle", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _text = module.rounded_text
    return _text(x, DIGITS)


_text = None


# ---- models ------------------------------------------------------------------------------------
CLOSE = F(1, 1 << 30)
SEEDS = {"uhf-close-levels": 153, "rohf-core": 42, "uhf-no-beta": 50, "rhf-core": 2}


def slightly_turned(n, numbers):
    """A rational rotation by small angles, tan(angle / 2) = +-1/8, in neighbouring planes."""
    out = [[F(x) for x in row] for row in inputs.unit(n)]
    for p in range(n - 1):
        c, s = F(63, 65), F(16, 65) * (-1) ** numbers.integer(0, 1)
        for row in out:
            row[p], row[p + 1] = c * row[p] - s * row[p + 1], s * row[p] + c * row[p + 1]
    return out


def couplings(numbers, n, k):
    """F_ia, plus or minus 1/4 to 3/4."""
    return [[F(numbers.integer(1, 3) * (-1) ** numbers.integer(0, 1), 4) for _ in range(k - n)] for _ in range(n)]


# The Fock matrices of the spins differ by an exchange matrix, for which some integrals are adjusted.
# Close orbitals and levels of the spins keep these integrals small, so that the amplitudes are small.
def unrestricted(name, note, n, frozen, levels, aligned=False):
    seed, k = SEEDS[name], len(levels[0])
    numbers = inputs.Numbers(f"{seed}/orbitals")
    alpha = inputs.turned(k, numbers)
    beta = alpha if aligned else inputs.times(alpha, slightly_turned(k, numbers))
    return inputs.prescribed(name, "uhf", note, seed, n, frozen, [alpha, beta], levels,
                             [couplings(numbers, x, k) for x in n], stationary=False)


def open_shell(name, note, n, frozen, levels):
    """Common orbitals, closed, open and virtual, with the conditions CC-EQ-026 of a stationary determinant."""
    seed, k = SEEDS[name], len(levels[0])
    numbers = inputs.Numbers(f"{seed}/orbitals")
    shared, closed_virtual = inputs.turned(k, numbers), couplings(numbers, n[1], k - n[0] + n[1])
    orbitals, blocks = [], []
    for s in (0, 1):
        occupied, virtual = slightly_turned(n[s], numbers), slightly_turned(k - n[s], numbers)
        block = [[F(0)] * (k - n[s]) for _ in range(n[s])]
        for i, row in enumerate(closed_virtual):
            for a, x in enumerate(row):
                block[i][a + n[0] - n[s]] = x * (1 - 2 * s)
        orbitals.append(inputs.times(shared, inputs.direct(occupied, virtual)))
        blocks.append(inputs.times(inputs.flip(occupied), block, virtual))
    return inputs.prescribed(name, "rohf", note, seed, n, frozen, orbitals, levels, blocks, common=shared)


def models():
    """name -> maker. Frozen orbitals are the first columns and have the lowest levels."""
    return {
        "uhf-close-levels": lambda: unrestricted(
            "uhf-close-levels", "all spin blocks, one frozen orbital of each spin; two occupied and two virtual levels of alpha differ by 2^-30",
            (4, 3), ((0,), (0,)), ([-24, -12, -9 - CLOSE, -9, 4, 4 + CLOSE, 7], [-23, -11, -8, -2, 5, 6, 8])),
        "rohf-core": lambda: open_shell(
            "rohf-core", "one open orbital; the frozen orbitals of the spins differ; F_ia not zero",
            (4, 3), ((0,), (0,)), ([-24, -12, -9, -8, 4, 6], [-23, -11, -8, -2, 5, 7])),
        "uhf-no-beta": lambda: unrestricted(
            "uhf-no-beta", "four alpha electrons, no beta electron: triples of equal spins only",
            (4, 0), ((), ()), ([-11, -9, -8, -7, 3, 4, 5, 7], [-9, -7, -6, -5, 4, 5, 6, 8]), aligned=True),
        "rhf-core": lambda: without_last(inputs.closed_shell(
            "rhf-core", "closed shell, one frozen orbital; F_ia not zero; one function outside the orbitals",
            SEEDS["rhf-core"], 4, (0,), [-20, -9, -8, -6, 2, 3, 5, 7], coupled=True)),
    }


def without_last(model):
    """The last virtual orbital is taken out of both spins."""
    model.orbitals = [[row[:-1] for row in c] for c in model.orbitals]
    model.levels = [row[:-1] for row in model.levels]
    return model


def common(numbers):
    scale = 1
    for x in numbers:
        scale = scale * x.denominator // math.gcd(scale, x.denominator)
    return scale


class Integrals:
    """<PQ||RS> and (mu r|q s) as integers with one denominator, for integer coefficients c[spin][mu][p]."""

    def __init__(self, space, table, c):
        self.space, self.c = space, c
        self.at = [p - space.offset[space.spin[p]] for p in range(space.n)]
        columns = [list(zip(*rows)) for rows in c]
        self.functions = range(len(table))
        # (mu r|q s) with a function mu: r of spin s1, q and s of spin s2
        self.half = {}
        for s1, s2 in itertools.product((0, 1), repeat=2):
            part = [[[[sum(map(mul, row, column)) for column in columns[s2]] for row in m] for m in a] for a in table]
            part = [[[[sum(map(mul, line, column)) for line in zip(*m)] for column in columns[s2]] for m in a] for a in part]
            self.half[s1, s2] = [
                [[[sum(x * a[m][q][t] for m, x in enumerate(column)) for t in range(len(columns[s2]))]
                  for q in range(len(columns[s2]))] for column in columns[s1]] for a in part]

    def mixed(self, mu, spin, q, r, s):
        """<mu Q||RS> for a function mu with this spin."""
        spins, at, out = self.space.spin, self.at, 0
        if spin == spins[r] and spins[q] == spins[s]:
            out += self.half[spin, spins[q]][mu][at[r]][at[q]][at[s]]
        if spin == spins[s] and spins[q] == spins[r]:
            out -= self.half[spin, spins[q]][mu][at[s]][at[q]][at[r]]
        return out

    def pair(self, p, q, r, s):
        spin = self.space.spin[p]
        return sum(self.c[spin][mu][self.at[p]] * self.mixed(mu, spin, q, r, s) for mu in self.functions)


class Case:
    """Integrals over the orbitals of a model: exact sums, rounded once."""

    def __init__(self, model):
        self.model, k = model, model.k
        require(all(list(x) == list(range(len(x))) for x in model.frozen), "frozen orbitals come first")
        self.space = space = det.Space(tuple((model.kr, model.n[s], len(model.frozen[s])) for s in (0, 1)))
        c = [[[F(x) for x in row] for row in rows] for rows in model.orbitals]
        self.dc = common(x for rows in c for row in rows for x in row)
        self.c = [[[int(x * self.dc) for x in row] for row in rows] for rows in c]
        de = common(model.unique.values())
        self.table = inputs.full(model.unique, k, lambda x: int(x * de))
        dh = common(x for row in model.h for x in row)
        self.integrals = Integrals(space, self.table, self.c)
        self.unit = de * self.dc**4
        exact, h = {}, {}
        for pq, rs in space.pair_images():
            exact[pq + rs] = exact[rs + pq] = self.integrals.pair(*pq, *rs)
        for s in (0, 1):
            columns = list(zip(*self.c[s]))
            for p, q in itertools.product(range(model.kr), repeat=2):
                h[p + space.offset[s], q + space.offset[s]] = F(
                    sum(columns[p][m] * int(model.h[m][n] * dh) * columns[q][n] for m in range(k) for n in range(k)), dh * self.dc**2)
        field = det.mean_field(space, exact)
        fock = {key: x + F(field.get(key, 0), self.unit) for key, x in h.items()}
        for (p, q), x in fock.items():
            if ((space.reference >> p) ^ (space.reference >> q)) & 1 == 0:
                level = model.levels[space.spin[p]][self.integrals.at[p]]
                require(x == (level if p == q else 0), "the Fock matrix has the levels")
        self.fock = fock
        self.operators = det.Operators(space, {key: fixed(x) for key, x in h.items()},
                                       {key: fixed(F(x, self.unit)) for key, x in exact.items()},
                                       fock={key: fixed(x) for key, x in fock.items() if x})

    def theta(self, gamma):
        """Theta over the functions: sum over Q, S, T of <mu Q||ST> Gamma_PQST, as {(P, mu): number}."""
        out = {}
        for (p, q, r, s), x in gamma.items():
            for a, b, sign in ((p, q, 2), (q, p, -2)):  # two orders of S and T
                for mu in self.integrals.functions:
                    out[a, mu] = out.get((a, mu), 0) + sign * x * self.integrals.mixed(mu, self.space.spin[a], b, r, s)
        return {key: x * self.dc // self.unit for key, x in out.items()}

    def two_electron_term(self, gamma, change, factor):
        """1/4 sum <PQ||RS> Gamma with the coefficients c + factor * change."""
        c = [[[x + factor * self.dc * y for x, y in zip(*rows)] for rows in zip(*parts)] for parts in zip(self.c, change)]
        integrals = Integrals(self.space, self.table, c)
        return sum(x * integrals.pair(*key) for key, x in gamma.items()) // self.unit


# ---- density matrices of both models -----------------------------------------------------------
def symmetric(table):
    out = {}
    for key, x in table.items():
        half = len(key) // 2
        for other in (key, key[half:] + key[:half]):
            out[other] = out.get(other, 0) + x
    return {key: x >> 1 for key, x in out.items()}


def products(space, d):
    """D wedge n + n wedge D for P < Q, R < S."""
    out = {}
    for (p, r), x in d.items():
        for k in space.occupied:
            for a, b, first in ((p, k, 1), (k, p, -1)):
                for c, e, second in ((r, k, 1), (k, r, -1)):
                    if a < b and c < e:
                        out[a, b, c, e] = out.get((a, b, c, e), 0) + first * second * x
    return out


def clean(table):
    """Without the rounding errors of zeros."""
    return {key: x for key, x in table.items() if abs(x) > NOISE}


class Result:
    """Everything that follows from the integrals."""

    def __init__(self, operators):
        self.operators, self.space = operators, operators.space
        space = self.space
        occupation = {(i, i): ONE for i in space.occupied}
        pairs = {(i, j, i, j): ONE for i, j in itertools.combinations(space.occupied, 2)}
        self.t, energy, self.steps = operators.amplitudes()
        self.reference = operators.reference_energy()
        self.correlation = energy - self.reference
        _, self.omega, ket, image = operators.residual(self.t)
        columns, slope = operators.jacobian(self.t, ket, image)
        self.inverted = det.inverse(det.transposed(columns))
        self.triples = triples = det.Triples(operators, self.t)
        self.source = triples.by_amplitudes()
        # the transposed system: sum over the projections of multiplier times derivative = - slope - source
        rights = [[-x for x in slope], [-x - y for x, y in zip(slope, self.source)]]
        self.multipliers = {name: det.times(det.transposed(self.inverted), right) for name, right in zip(MODELS, rights)}
        for name, right in zip(MODELS, rights):
            size = max((abs(x - y) for x, y in zip(det.times(columns, self.multipliers[name]), right)), default=0)
            require(size < NOISE, "the equations of the multipliers")
        # D(0) and the connected part: of the triples, then of both models
        self.d = {"triples": triples.by_fock()}
        self.connected = {"triples": triples.by_integrals()}
        self.one, self.two = {}, {}
        for name in MODELS:
            left = det.left_state(space, self.t, self.multipliers[name])
            one, two = map(symmetric, det.expectation_values(space, left, ket))
            d = det.added(one, occupation, -1)
            connected = det.added(det.added(two, pairs, -1), products(space, d), -1)
            if name == "ccsd(t)":
                extra = self.d["triples"]
                one, d = det.added(one, extra), det.added(d, extra)
                two = det.added(det.added(two, products(space, extra)), self.connected["triples"])
                connected = det.added(connected, self.connected["triples"])
            self.d[name], self.connected[name], self.one[name], self.two[name] = d, connected, one, two
        for table in (self.d, self.connected, self.one, self.two):
            for name in table:
                table[name] = clean(table[name])

    def energy(self, name):
        return self.reference + self.correlation + (self.triples.energy if name == "ccsd(t)" else 0)


def contracted(one, two, h, g):
    """sum h gamma + 1/4 sum <PQ||RS> Gamma."""
    return sum(x * one.get(key, 0) for key, x in h.items()) + sum(x * two.get(key, 0) for key, x in g.items()) >> BITS


# ---- checks ------------------------------------------------------------------------------------
def random_change(space, numbers):
    """Symmetric integer changes of every element of h and <PQ||RS> that conserves both spins."""
    h, g = {}, {}
    for p, q in itertools.combinations_with_replacement(range(space.n), 2):
        if space.spin[p] == space.spin[q]:
            h[p, q] = h[q, p] = numbers.integer(1, 5) * (-1) ** numbers.integer(0, 1)
    for pq, rs in space.pair_images():
        g[pq + rs] = g[rs + pq] = numbers.integer(1, 5) * (-1) ** numbers.integer(0, 1)
    return h, g


def check(case, result, say):
    space, operators, name = case.space, result.operators, case.model.name

    def near(a, b, what, limit=NOISE):
        require(abs(a - b) < limit, f"{name}: {what}: {float(F(a - b, ONE)):.1e}")

    near(max(map(abs, result.omega), default=0), 0, "the residual of the amplitudes")
    # derivative of converged energies
    h, g = random_change(space, inputs.Numbers(f"{name}/change"))
    f, energies = det.added(h, det.mean_field(space, g)), []
    for sign in (1, -1):
        moved = det.Operators(space, det.added(operators.h, h, sign << STEP), det.added(operators.g, g, sign << STEP),
                              fock=det.added(operators.fock, f, sign << STEP))
        t, energy, _ = moved.amplitudes(result.t, result.inverted)
        energies.append((energy, energy + det.Triples(moved, t).energy))
    units, worst, slopes = [{key: x * ONE for key, x in table.items()} for table in (h, g)], 0, {}
    for model, plus, minus in zip(MODELS, *energies):
        slopes[model] = plus - minus << 199
        value = contracted(result.one[model], result.two[model], *units)
        near(slopes[model], value, f"derivative of the energy, {model}", LIMIT)
        worst = max(worst, abs(slopes[model] - value))
    # the comparison sees that the largest element of D(T) outside the diagonal is missing
    faulty, extra = dict(result.one["ccsd(t)"]), result.d["triples"]
    key = max((key for key in extra if key[0] != key[1]), key=lambda key: (abs(extra[key]), key))
    faulty[key] = faulty.get(key, 0) - extra[key]
    fault = abs(slopes["ccsd(t)"] - contracted(faulty, result.two["ccsd(t)"], *units))
    require(fault > ONE >> 40, f"{name}: a missing element of the density matrix is not seen")
    # energies, traces, frozen orbitals
    for model in MODELS:
        near(contracted(result.one[model], result.two[model], operators.h, operators.g), result.energy(model),
             f"energy from the matrices, {model}")
        for s in (0, 1):
            near(sum(x for (p, q), x in result.d[model].items() if p == q and space.spin[p] == s), 0, "trace")
    for table in (*result.d.values(), *result.connected.values()):
        require(all(p in space.active for key in table for p in key), f"{name}: an element with a frozen index")
    # Theta: 1/4 sum <PQ||RS> Gamma is a polynomial of degree four in the coefficients
    numbers = inputs.Numbers(f"{name}/orbitals")
    change = [[[numbers.integer(1, 3) * (-1) ** numbers.integer(0, 1) for _ in row] for row in rows] for rows in case.model.orbitals]
    gamma = result.connected["ccsd(t)"]
    one, other, two, last = (case.two_electron_term(gamma, change, x) for x in (1, -1, 2, -2))
    slope = sum(x * change[space.spin[p]][mu][case.integrals.at[p]] for (p, mu), x in case.theta(gamma).items())
    near((8 * (one - other) - (two - last)) // 12, slope, "Theta")
    if case.model.method == "rhf":
        n = case.model.kr
        for table in (*result.d.values(), *result.connected.values()):
            for key, x in table.items():
                other = tuple((p + n) % (2 * n) for p in key)
                near(element(table, *other) if len(key) == 4 else table.get(other, 0), x, "both spins")
        amplitudes = {holes + particles: k for k, (holes, particles) in enumerate(space.excitations)}
        for values in (result.t, result.source, *result.multipliers.values()):
            for key, k in amplitudes.items():
                half = len(key) // 2
                other = [(p + n) % (2 * n) for p in key]
                if half == 2 and other[0] > other[1]:
                    other = [other[1], other[0], other[3], other[2]]
                near(values[amplitudes[tuple(other)]], values[k], "both spins of an amplitude")
    say(f"{name}: {len(result.t)} amplitudes, {len(space.triples)} triples, {result.steps} plain steps; derivative "
        f"{float(F(slopes['ccsd(t)'], ONE)):.6f}, error {float(F(worst, ONE)):.0e}, with a fault {float(F(fault, ONE)):.0e}")


def turns_of(model):
    """For each spin a rotation inside the active occupied and inside the virtual orbitals."""
    numbers = inputs.Numbers(f"{model.name}/turned")
    turns = []
    for s in (0, 1):
        frozen, occupied = len(model.frozen[s]), model.n[s]
        blocks = (inputs.unit(frozen), inputs.turned(occupied - frozen, numbers), inputs.turned(model.kr - occupied, numbers))
        turns.append(inputs.direct(*blocks))
    return turns


def check_turned(case, result, say):
    """h, <PQ||RS> and F in turned orbitals; the amplitudes are solved again from zero."""
    space, operators, name = case.space, result.operators, case.model.name
    turns, n = turns_of(case.model), space.n
    u = [[0] * n for _ in range(n)]
    for p, q in itertools.product(range(n), repeat=2):
        if space.spin[p] == space.spin[q]:
            u[p][q] = fixed(F(turns[space.spin[p]][case.integrals.at[p]][case.integrals.at[q]]))

    def turn_one(table):
        out = {}
        for q, s in itertools.product(range(n), repeat=2):
            if space.spin[q] == space.spin[s]:
                out[q, s] = sum(u[p][q] * (sum(u[r][s] * table.get((p, r), 0) for r in range(n)) >> BITS) for p in range(n)) >> BITS
        return out

    def turn_two(table):
        minors = {(pq, rs): u[pq[0]][rs[0]] * u[pq[1]][rs[1]] - u[pq[0]][rs[1]] * u[pq[1]][rs[0]] >> BITS
                  for pq in space.pairs for rs in space.pairs}
        half, out = {}, {}
        for (p, q, r, s), x in table.items():
            for new in space.pairs:
                if minors[(r, s), new]:
                    half[p, q, new] = half.get((p, q, new), 0) + x * minors[(r, s), new]
        for (p, q, rs), x in half.items():
            for new in space.pairs:
                if minors[(p, q), new]:
                    out[new + rs] = out.get(new + rs, 0) + (x >> BITS) * minors[(p, q), new]
        return {key: x >> BITS for key, x in out.items()}

    other = Result(det.Operators(space, turn_one(operators.h), turn_two(operators.g)))
    classes = [set(space.holes), set(space.virtual)]
    apart = min(max(abs(x) for (p, q), x in other.operators.fock.items() if p != q and {p, q} <= group) for group in classes)
    require(apart > ONE >> 4, f"{name}: the turned Fock matrix is still diagonal")
    worst = 0
    for model in MODELS:
        worst = max(worst, abs(other.energy(model) - result.energy(model)))
    for model in ("triples", *MODELS):
        for turn, first, second in ((turn_one, result.d, other.d), (turn_two, result.connected, other.connected)):
            expected = turn(first[model])
            worst = max(worst, *(abs(expected.get(key, 0) - second[model].get(key, 0)) for key in {*expected, *second[model]}))
    require(worst < NOISE, f"{name}: turned orbitals change the results by {float(F(worst, ONE)):.1e}")
    say(f"{name}: energies and density matrices in turned orbitals, largest difference {float(F(worst, ONE)):.0e}")


# ---- fixture -----------------------------------------------------------------------------------
HEADER = """\
# Multipliers and density matrices of CCSD and CCSD(T) for small models.
# Written by tools/reference/cc-gradient-oracle.py; its header describes the format.
# Provenance: operators acting on determinants only, no working equation, no
# other program. Inputs are random from the seed of each case (SHA-256).
# Precision: 170 significant digits, calculated with 768 binary places.
# Regenerate: tools/reference/cc-gradient-oracle.py > modules/cc/tests/data/cc-gradient-fixture.txt"""
FULL_MATRIX = "rohf-core"


def write_case(case, result):
    model, space, lines = case.model, case.space, []
    at, both = case.integrals.at, (0, 1)
    spins = both if model.method != "rhf" else (0,)
    pairs = ((0, 0), (0, 1), (1, 1)) if model.method != "rhf" else ((0, 0), (0, 1))

    def put(*words):
        lines.append(" ".join(map(str, words)))

    def number(kind, key, x):
        """x is a fraction, or an integer in units."""
        if isinstance(x, int):
            require(abs(x) <= NOISE or abs(x) > ONE >> 100, f"{model.name}: {kind} {key} between zero and 1e-30")
            x = F(x if abs(x) > NOISE else 0, ONE)
        if x:
            put(*kind, *key, rounded_text(x))

    def amplitudes(kinds, values):
        for spin in spins:
            for (holes, particles), x in zip(space.excitations, values):
                if len(holes) == 1 and space.spin[holes[0]] == spin:
                    number((*kinds[0], SPINS[spin]), (at[holes[0]], at[particles[0]]), x)
        for pair in pairs:
            for (holes, particles), x in zip(space.excitations, values):
                if len(holes) == 2 and tuple(space.spin[i] for i in holes) == pair:
                    number((*kinds[1], *(SPINS[s] for s in pair)), [at[p] for p in holes + particles], x)

    def one_body(kind, table):
        for spin in spins:
            for (p, q), x in sorted(table.items()):
                if p <= q and space.spin[p] == spin:
                    number((*kind, SPINS[spin]), (at[p], at[q]), x)

    def two_body(kind, table):
        for pair in pairs:
            for key, x in sorted(table.items()):
                if key[:2] <= key[2:] and (space.spin[key[0]], space.spin[key[1]]) == pair:
                    number((*kind, *(SPINS[s] for s in pair)), [at[p] for p in key], x)

    put("case", model.name, model.method)
    put("seed", model.seed)
    put("note", model.note)
    put("functions", model.k)
    for spin in both:
        put("space", SPINS[spin], *space.sizes[spin])
    for p, row in enumerate(model.h):
        for q in range(p + 1):
            number(("h",), (p, q), F(row[q]))
    for key in sorted(model.unique):
        number(("eri",), key, F(model.unique[key]))
    for spin in both:
        for p in range(model.kr):
            for mu in range(model.k):
                number(("orbital", SPINS[spin]), (mu, p), F(model.orbitals[spin][mu][p]))
    one_body(("fock",), case.fock)
    put("reference", rounded_text(F(result.reference, ONE)))
    put("energy ccsd", rounded_text(F(result.correlation, ONE)))
    put("energy triples", rounded_text(F(result.triples.energy, ONE)))
    amplitudes((("t1",), ("t2",)), result.t)
    amplitudes((("source1",), ("source2",)), result.source)
    if model.method == "rhf":
        closed_sources(case, result, number)
    for name in MODELS:
        amplitudes((("lambda1", name), ("lambda2", name)), result.multipliers[name])
    for name in ("triples", *MODELS):
        one_body(("correction", name), result.d[name])
    for name in ("triples", "ccsd"):
        two_body(("connected", name), result.connected[name])
    for name in ("triples", *MODELS):
        for (p, mu), x in sorted(case.theta(result.connected[name]).items()):
            if space.spin[p] in spins:
                number(("theta", name, SPINS[space.spin[p]]), (mu, at[p]), x)
    for name in MODELS:
        one_body(("matrix1", name), result.one[name])
    if model.name == FULL_MATRIX:
        two_body(("matrix2", "ccsd(t)"), result.two["ccsd(t)"])
    put("end", model.name, len(lines))
    return lines


def closed_sources(case, result, number):
    """The derivative of E(T) along amplitudes that keep the closed shell, from the definition: all spin
    blocks move together, the equal-spin ones as t_ij^ab - t_ij^ba."""
    space, (n, occupied, frozen) = case.space, case.space.sizes[0]
    place = {holes + particles: k for k, (holes, particles) in enumerate(space.excitations)}
    holes, virtual = range(frozen, occupied), range(occupied, n)
    for i, a in itertools.product(holes, virtual):
        number(("closed-source1",), (i, a), result.source[place[i, a]] + result.source[place[i + n, a + n]])
    for i, j, a, b in itertools.product(holes, holes, virtual, virtual):
        change = {}
        for k, l, c, d in {(i, j, a, b), (j, i, b, a)}:
            change[k, l + n, c, d + n] = 1
            if k < l and c != d:
                for s in (0, n):
                    change[k + s, l + s, min(c, d) + s, max(c, d) + s] = 1 if c < d else -1
        total = sum(sign * result.source[place[key]] for key, sign in change.items())
        number(("closed-source2",), (i, j, a, b), total if (i, a) == (j, b) else F(total, 2 * ONE))


def work(task):
    name, write = task
    messages = []
    case = Case(models()[name]())
    result = Result(case.operators)
    lines = write_case(case, result) if write else []
    check(case, result, messages.append)
    if name == FULL_MATRIX:
        check_turned(case, result, messages.append)
    return lines, messages


def main():
    parser = argparse.ArgumentParser(description="Independent verifier of the CC multipliers and densities.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", metavar="FILE")
    mode.add_argument("--self-test", action="store_true")
    parser.add_argument("--model", action="append", choices=list(models()))
    parser.add_argument("--jobs", type=int, default=1)
    options = parser.parse_args()
    if options.check and options.model:
        parser.error("--check needs all models")
    tasks = [(name, not options.self_test) for name in options.model or models()]
    try:
        if options.jobs > 1:
            with ProcessPoolExecutor(options.jobs) as pool:
                parts = list(pool.map(work, tasks))
        else:
            parts = list(map(work, tasks))
        lines = HEADER.splitlines() + [line for part, _ in parts for line in part]
        for _, messages in parts:
            for message in messages:
                print(message, file=sys.stderr)
        if options.check:
            with open(options.check, encoding="utf-8", newline="") as stream:
                actual = stream.read()
            for number, (left, right) in enumerate(itertools.zip_longest(lines, actual.split("\n")[:-1]), 1):
                require(left == right, f"line {number} of the file differs")
            require(actual.endswith("\n"), "the last line has no end")
            print(f"{len(lines)} lines agree with {options.check}")
        elif not options.self_test:
            print("\n".join(lines))
    except (Fault, inputs.Fault, OSError) as error:
        print(f"cc-gradient-oracle: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
