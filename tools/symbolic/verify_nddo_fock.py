#!/usr/bin/env python3
"""Verification of docs/derivations/nddo/nddo.md, NDO-TR-001 to NDO-TR-008.

Fractions of integers throughout: nothing is rounded and every difference must vanish. Kinds of evidence:

  finite   exact, for the models run only. Not a proof for every size; the derivation is the general argument.
  control  a comparison that must NOT hold.

Models: three atoms, two with s and p functions and one with s alone; random integrals that have only the symmetry of the
two-center integrals about the axis (NDI-EQ-009), random one-center numbers, random symmetric spin densities. The numbers of
carbon are those printed by Dewar and Thiel (1977), table III of the first paper and table 6 of the second.

Assumptions: NDO-AS-001 to NDO-AS-003.

Transformations (source -> target):
NDO-TR-001  SCF-EQ-001, NDO-EQ-001 -> NDO-EQ-005, 006: blocks against the general contraction over all four indices.
NDO-TR-002  NDO-EQ-007: the Fock matrices are the derivatives of the energy; closed shell.
NDO-TR-003  NDO-EQ-102 -> NDO-EQ-008: rotation of one-center integrals; control with another exchange integral.
NDO-TR-004  NDO-EQ-103 -> NDO-EQ-010: atoms in one determinant, every shell s^a p^b; carbon.
NDO-TR-005  NDO-EQ-011, 013: a turned molecule, its integrals rebuilt from the turned directions of the bonds; independence
            of the local frame; resonance integrals.
NDO-TR-006  NDO-EQ-104 -> NDO-EQ-106: interaction of two frozen atoms with the leading term of the cores.
NDO-TR-007  NDO-EQ-105 -> NDO-EQ-014: energy of a high-spin determinant from half-electron densities, one to three open orbitals.
NDO-TR-008  NDI-EQ-004 -> NDO-EQ-107: coefficient of R^-3 between two neutral sets of charges with additive terms.

Usage: verify_nddo_fock.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from fractions import Fraction as F

FAILURES = []
RNG = random.Random(20270101)


def check(name, ok, kind="finite"):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


def number():
    return F(RNG.randint(-40, 40), RNG.randint(1, 9))


def rotation(q0, q1, q2, q3):
    m = F(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3)
    o = [[q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 + q0 * q3), 2 * (q1 * q3 - q0 * q2)],
         [2 * (q1 * q2 - q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 + q0 * q1)],
         [2 * (q1 * q3 + q0 * q2), 2 * (q2 * q3 - q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3]]
    return [[x / m for x in row] for row in o]


def frame_of(e):
    """Local axes as rows, the third one the unit vector e: the reflection that exchanges e and the z axis."""
    v = [e[0], e[1], e[2] - 1]
    square = sum(x * x for x in v)
    return [[F(int(i == j)) - (2 * v[i] * v[j] / square if square else 0) for j in range(3)] for i in range(3)]


def shell(o, size):
    """Matrix over (s, x, y, z) or (s) from a 3 x 3 rotation."""
    if size == 1:
        return [[F(1)]]
    return [[F(1), F(0), F(0), F(0)]] + [[F(0)] + row for row in o]


def product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def transposed(a):
    return [list(c) for c in zip(*a)]


def transform(g, a, b):
    """(pq|rs) with rows a for the first pair and b for the second: sum a_pi a_qj b_rk b_sl (pq|rs)."""
    for axis, m in enumerate((a, a, b, b)):
        new = {}
        for key, x in g.items():
            if x:
                for j, factor in enumerate(m[key[axis]]):
                    if factor:
                        target = key[:axis] + (j,) + key[axis + 1:]
                        new[target] = new.get(target, 0) + factor * x
        g = {k: x for k, x in new.items() if x}
    return g


def symmetric_pairs(values):
    g = {}
    for (i, j, k, l), x in values.items():
        for p in {(i, j), (j, i)}:
            for q in {(k, l), (l, k)}:
                g[p + q] = x
    return g


def one_center(size, g_ss, g_sp, g_pp, g_p2, h_sp, h_pp=None):
    """NDO-EQ-008."""
    h_pp = (g_pp - g_p2) / 2 if h_pp is None else h_pp
    values = {(0, 0, 0, 0): g_ss}
    for i in range(1, size):
        values[0, 0, i, i] = values[i, i, 0, 0] = g_sp
        values[0, i, 0, i] = h_sp
        for j in range(1, size):
            values[i, i, j, j] = g_pp if i == j else g_p2
            if i < j:
                values[i, j, i, j] = h_pp
    return symmetric_pairs(values)


def axial(na, nb):
    """Random two-center integrals with the symmetry of NDI-EQ-009 in the local frame."""
    f = number
    values = {(0, 0, 0, 0): f()}
    if na == 4:
        a, b, c = f(), f(), f()
        values.update({(0, 3, 0, 0): a, (1, 1, 0, 0): b, (2, 2, 0, 0): b, (3, 3, 0, 0): c})
    if nb == 4:
        a, b, c = f(), f(), f()
        values.update({(0, 0, 0, 3): a, (0, 0, 1, 1): b, (0, 0, 2, 2): b, (0, 0, 3, 3): c})
    if na == nb == 4:
        sets = [[(0, 3, 0, 3)], [(0, 1, 0, 1), (0, 2, 0, 2)], [(0, 1, 1, 3), (0, 2, 2, 3)], [(1, 3, 0, 1), (2, 3, 0, 2)],
                [(1, 3, 1, 3), (2, 3, 2, 3)], [(0, 3, 1, 1), (0, 3, 2, 2)], [(1, 1, 0, 3), (2, 2, 0, 3)], [(0, 3, 3, 3)],
                [(3, 3, 0, 3)], [(1, 1, 3, 3), (2, 2, 3, 3)], [(3, 3, 1, 1), (3, 3, 2, 2)], [(3, 3, 3, 3)]]
        for group in sets:
            x = f()
            values.update({key: x for key in group})
        x, y = f(), f()
        values.update({(1, 1, 1, 1): x, (2, 2, 2, 2): x, (1, 1, 2, 2): y, (2, 2, 1, 1): y, (1, 2, 1, 2): (x - y) / 2})
    return symmetric_pairs(values)


class Molecule:
    def __init__(self, sizes):
        self.sizes, self.first = sizes, [sum(sizes[:a]) for a in range(len(sizes))]
        self.n = sum(sizes)
        self.atom = [a for a, size in enumerate(sizes) for _ in range(size)]
        self.core = [F(RNG.randint(1, 6)) for _ in sizes]
        self.numbers = [[number() for _ in range(5)] for _ in sizes]
        self.u = [[number(), number()] for _ in sizes]
        self.beta = [[number(), number()] for _ in sizes]
        self.frames, self.local, self.overlap = {}, {}, {}
        for a, b in itertools.combinations(range(len(sizes)), 2):
            self.frames[a, b] = rotation(*[RNG.randint(1, 5) for _ in range(4)])
            self.local[a, b] = axial(sizes[a], sizes[b])
            self.overlap[a, b] = [number() for _ in range(5)]     # ss, s sigma, sigma s, sigma sigma, pi pi

    def integrals(self, turn=None, spin=None):
        """All integrals over the molecular frame. `turn` is the matrix O that moves every nucleus from R to O R: the local axes
        are then made anew from the turned direction of the bond alone. `spin` changes the local x and y axes."""
        h = [[F(0)] * self.n for _ in range(self.n)]
        g = {(a, a): one_center(size, *self.numbers[a]) for a, size in enumerate(self.sizes)}
        for a, size in enumerate(self.sizes):
            for i in range(size):
                h[self.first[a] + i][self.first[a] + i] += self.u[a][min(i, 1)]
        for (a, b), frame in self.frames.items():
            if turn:
                frame = frame_of([sum(o * x for o, x in zip(row, frame[2])) for row in turn])
            frame = product(spin, frame) if spin else frame
            ta, tb = shell(frame, self.sizes[a]), shell(frame, self.sizes[b])
            g[a, b] = transform(self.local[a, b], ta, tb)
            for i, j in itertools.product(range(self.sizes[a]), repeat=2):
                h[self.first[a] + i][self.first[a] + j] -= self.core[b] * g[a, b].get((i, j, 0, 0), 0)
            for i, j in itertools.product(range(self.sizes[b]), repeat=2):
                h[self.first[b] + i][self.first[b] + j] -= self.core[a] * g[a, b].get((0, 0, i, j), 0)
            s = [[F(0)] * self.sizes[b] for _ in range(self.sizes[a])]
            e, (ss, sz, zs, zz, xx) = frame[2], self.overlap[a, b]
            s[0][0] = ss
            for j in range(1, self.sizes[b]):
                s[0][j] = e[j - 1] * sz
            for i in range(1, self.sizes[a]):
                s[i][0] = e[i - 1] * zs
                for j in range(1, self.sizes[b]):
                    s[i][j] = e[i - 1] * e[j - 1] * (zz - xx) + (xx if i == j else 0)
            for i, j in itertools.product(range(self.sizes[a]), range(self.sizes[b])):
                x = (self.beta[a][min(i, 1)] + self.beta[b][min(j, 1)]) / 2 * s[i][j]
                h[self.first[a] + i][self.first[b] + j] = h[self.first[b] + j][self.first[a] + i] = x
        return h, g

    def full(self, g):
        """NDO-EQ-001: the whole array; integrals over a product of functions on two atoms are zero."""
        out = {}
        for (a, b), part in g.items():
            oa, ob = self.first[a], self.first[b]
            for (i, j, k, l), x in part.items():
                out[oa + i, oa + j, ob + k, ob + l] = x
                out[ob + k, ob + l, oa + i, oa + j] = x
        return out

    def blocks(self, h, g, p):
        """NDO-EQ-005, 006."""
        total = [[x + y for x, y in zip(*rows)] for rows in zip(*p)]
        fock = [[row[:] for row in h] for _ in p]
        for (a, b), part in g.items():
            oa, ob = self.first[a], self.first[b]
            for (i, j, k, l), x in part.items():
                m, n, q, r = oa + i, oa + j, ob + k, ob + l
                for f, d in zip(fock, p):
                    f[m][n] += total[q][r] * x
                    if a == b:
                        f[m][q] -= d[n][r] * x
                    else:
                        f[q][r] += total[m][n] * x
                        f[m][q] -= d[n][r] * x
                        f[q][m] -= d[n][r] * x
        return fock

    def general(self, h, g, p):
        """SCF-EQ-001 with the whole array."""
        total = [[x + y for x, y in zip(*rows)] for rows in zip(*p)]
        fock = [[row[:] for row in h] for _ in p]
        for (m, n, q, r), x in self.full(g).items():
            for f, d in zip(fock, p):
                f[m][n] += total[q][r] * x
                f[m][q] -= d[n][r] * x
        return fock


def trace(a, b):
    return sum(x * y for r, q in zip(a, b) for x, y in zip(r, q))


def energy(h, fock, p):
    return sum(trace(d, h) + trace(d, f) for d, f in zip(p, fock)) / 2


def density(n):
    d = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            d[i][j] = d[j][i] = number()
    return d


def added(a, b, factor=1):
    return [[x + factor * y for x, y in zip(r, q)] for r, q in zip(a, b)]


# ---- NDO-TR-001, 002 ---------------------------------------------------------------------------
molecule = Molecule([4, 1, 4])
h, g = molecule.integrals()
p = [density(molecule.n), density(molecule.n)]
fock = molecule.blocks(h, g, p)
check("Fock blocks against the contraction over the whole array", fock == molecule.general(h, g, p))
check("Fock matrices are symmetric", all(f == transposed(f) for f in fock))
ok = True
for spin in (0, 1):
    x = density(molecule.n)
    ends = []
    for factor in (1, -1):
        moved = [added(d, x, factor) if s == spin else d for s, d in enumerate(p)]
        ends.append(energy(h, molecule.blocks(h, g, moved), moved))
    ok &= (ends[0] - ends[1]) / 2 == trace(x, fock[spin])
check("the Fock matrix is the derivative of the energy, both spins", ok)
closed = [p[0], p[0]]
pair = molecule.blocks(h, g, closed)
total = added(p[0], p[0])
check("closed shell: equal Fock matrices, half of P (h + F)",
      pair[0] == pair[1] and energy(h, pair, closed) == (trace(total, h) + trace(total, pair[0])) / 2)

# ---- NDO-TR-003 --------------------------------------------------------------------------------
values = [number() for _ in range(5)]
turns = [rotation(1, 2, -1, 3), rotation(2, 0, 1, 1)]
atom = {k: x for k, x in one_center(4, *values).items() if x}
check("one-center integrals do not change with a rotation",
      all(transform(atom, shell(t, 4), shell(t, 4)) == atom for t in turns))
broken = {k: x for k, x in one_center(4, *values, h_pp=(values[2] - values[3]) / 2 + 1).items() if x}
check("control: another exchange integral between p functions", transform(broken, shell(turns[0], 4), shell(turns[0], 4)) != broken,
      "control")


# ---- NDO-TR-004 --------------------------------------------------------------------------------
def determinant_energy(u, numbers, occupied):
    """Sum over occupied spin orbitals (function, spin) of one atom."""
    full = one_center(4, *numbers)
    value = sum(u[min(i, 1)] for i, _ in occupied)
    for (i, s), (j, t) in itertools.combinations(occupied, 2):
        value += full.get((i, i, j, j), 0) - (full.get((i, j, i, j), 0) if s == t else 0)
    return value


def atom_energy(u, numbers, n_s, n_p):
    """NDO-EQ-010."""
    g_ss, g_sp, g_pp, g_p2, h_sp = numbers
    up = min(n_p, 3)
    down = n_p - up
    parallel_sp = up * min(n_s, 1) + down * max(n_s - 1, 0)
    return (n_s * u[0] + n_p * u[1] + (g_ss if n_s == 2 else 0) + n_s * n_p * g_sp - parallel_sp * h_sp + down * g_pp
            + (F(n_p * (n_p - 1), 2) - down) * g_p2
            - F(up * (up - 1) + down * (down - 1), 2) * (g_pp - g_p2) / 2)


ok = True
for n_s, n_p in itertools.product(range(3), range(7)):
    u = [number(), number()]
    up = min(n_p, 3)
    for a in itertools.combinations((1, 2, 3), up):
        for b in itertools.combinations(a, n_p - up):
            occupied = [(0, s) for s in range(n_s)] + [(i, 0) for i in a] + [(i, 1) for i in b]
            ok &= determinant_energy(u, values, occupied) == atom_energy(u, values, n_s, n_p)
check("atoms s^a p^b, a up to 2, b up to 6, every choice of the p functions", ok)
carbon = atom_energy([F("-52.279745"), F("-39.205558")], [F(x) for x in ("12.23", "11.47", "11.08", "9.84", "2.43")], 2, 2)
check("carbon of MNDO: the printed -120.500606 eV, every digit", carbon == F("-120.500606"))

# ---- NDO-TR-005 --------------------------------------------------------------------------------
turn = rotation(3, -1, 2, 1)
check("the turn is not its own inverse", turn != transposed(turn), "control")
h2, g2 = molecule.integrals(turn=turn)
blocks = [shell(turn, size) for size in molecule.sizes]
big = [[F(0)] * molecule.n for _ in range(molecule.n)]
for a, block in enumerate(blocks):
    for i, row in enumerate(block):
        for j, x in enumerate(row):
            big[molecule.first[a] + i][molecule.first[a] + j] = x


def moved(a):
    """Omega a Omega^T, NDO-EQ-013."""
    return product(big, product(a, transposed(big)))


turned = [moved(d) for d in p]
fock2 = molecule.blocks(h2, g2, turned)
check("core Hamiltonian of the turned molecule is Omega h Omega^T", h2 == moved(h))
check("Fock matrices of the turned molecule are Omega F Omega^T", fock2 == [moved(f) for f in fock])
check("control: Omega^T h Omega is another matrix", h2 != product(transposed(big), product(h, big)), "control")
check("energy does not change with a rotation of the molecule", energy(h2, fock2, turned) == energy(h, fock, p))
bond = Molecule([1, 4])
bond.frames[0, 1] = frame_of([F(1), F(0), F(0)])
quarter = [[F(0), F(-1), F(0)], [F(1), F(0), F(0)], [F(0), F(0), F(1)]]
along_x, along_y = bond.integrals()[0][0][2:], bond.integrals(turn=quarter)[0][0][2:]
check("a bond along x turned to y: the s-p element moves from p_x to p_y with its sign",
      along_x[0] != 0 and along_x[1:] == [0, 0] and along_y == [0, along_x[0], 0])
c, s = F(5, 13), F(12, 13)
h3, g3 = molecule.integrals(spin=[[c, s, F(0)], [-s, c, F(0)], [F(0), F(0), F(1)]])
check("no dependence on the local x and y axes", h3 == h and g3 == g)
plain = molecule.integrals(turn=turn)[0]
check("control: the densities must turn too", energy(plain, molecule.blocks(plain, g2, p), p) != energy(h, fock, p), "control")

# ---- NDO-TR-006 --------------------------------------------------------------------------------
pair = Molecule([1, 1])
pair.overlap[0, 1] = [F(0)] * 5
gamma = pair.local[0, 1][0, 0, 0, 0]
spins = [[[F(1), F(0)], [F(0), F(0)]], [[F(0), F(0)], [F(0), F(1)]]]
pair.core = [F(1), F(1)]
h, g = pair.integrals()
atoms = sum(u[0] for u in pair.u)
check("two neutral atoms with one s electron each: electronic energy is that of the atoms minus (ss|ss)",
      energy(h, pair.blocks(h, g, spins), spins) == atoms - gamma)



def frozen(atoms, d):
    """NDO-EQ-104 plus the leading term of the cores, by switching the integrals between the atoms on and off."""
    ends = []
    kept = atoms.local[0, 1]
    for part in (kept, {}):
        atoms.local[0, 1] = part
        h, g = atoms.integrals()
        ends.append(energy(h, atoms.blocks(h, g, d), d))
    atoms.local[0, 1] = kept
    return ends[0] - ends[1] + atoms.core[0] * atoms.core[1] * kept[0, 0, 0, 0]


def atomic_density(atoms):
    d = density(atoms.n)
    return [[x if atoms.atom[i] == atoms.atom[j] else F(0) for j, x in enumerate(row)] for i, row in enumerate(d)]


atoms = Molecule([4, 4])
atoms.overlap[0, 1] = [F(0)] * 5
d = [atomic_density(atoms), atomic_density(atoms)]
total = added(*d)
excess = [[[total[o + i][o + j] - (z if i == j == 0 else 0) for j in range(4)] for i in range(4)]
          for o, z in zip(atoms.first, atoms.core)]
g = atoms.integrals()[1][0, 1]
check("two frozen atoms: product of the two excess densities",
      frozen(atoms, d) == sum(excess[0][i][j] * excess[1][k][l] * x for (i, j, k, l), x in g.items()))
atoms = Molecule([4, 1])
atoms.overlap[0, 1] = [F(0)] * 5
atoms.core[1] = F(2)
d = [atomic_density(atoms), atomic_density(atoms)]
for a in d:
    a[4][4] = F(1)
check("any atom next to a neutral atom with s electrons only: exactly zero", frozen(atoms, d) == 0)
atoms.core[1] = F(1)
check("control: next to an ion it is not", frozen(atoms, d) != 0, "control")

# ---- NDO-TR-007 --------------------------------------------------------------------------------
# The identity is algebraic in the densities; the vectors need not be orthonormal.
size = molecule.n
h, g = molecule.integrals()


def dyad(u, v):
    return [[x * y for y in v] for x in u]


def combined(terms):
    return [[sum(c * m[i][j] for c, m in terms) for j in range(size)] for i in range(size)]


def exchange_integral(u, v):
    """K_uv = (uv|uv), from the exchange part of the energy: E[u + v as alpha spins] with h = 0."""
    zero = [[F(0)] * size for _ in range(size)]

    def two_electron(a, b):
        return energy(zero, molecule.blocks(zero, g, [a, b]), [a, b])

    p_u, p_v = dyad(u, u), dyad(v, v)
    opposite = two_electron(p_u, p_v)                         # (uu|vv)
    parallel = two_electron(combined([(F(1), p_u), (F(1), p_v)]), zero)
    return opposite - parallel


closed = [[number() for _ in range(size)] for _ in range(2)]
opened = [[number() for _ in range(size)] for _ in range(3)]
p_closed = combined([(F(1), dyad(u, u)) for u in closed])
for m in (1, 2, 3):
    p_open = combined([(F(1), dyad(u, u)) for u in opened[:m]])
    alpha = combined([(F(1), p_closed), (F(1), p_open)])
    half = combined([(F(1), p_closed), (F(1, 2), p_open)])
    e_half = energy(h, molecule.blocks(h, g, [half, half]), [half, half])
    e_high = energy(h, molecule.blocks(h, g, [alpha, p_closed]), [alpha, p_closed])
    k_sum = sum(exchange_integral(u, v) for u in opened[:m] for v in opened[:m])
    check(f"half-electron energy minus a quarter of the exchange sum, {m} open orbitals", e_high == e_half - k_sum / 4)
    check(f"control: without the correction, {m} open orbitals", e_high != e_half, "control")

# ---- NDO-TR-008 --------------------------------------------------------------------------------
def charges(atoms, neutral=True):
    """Point charges of a molecule as (charge, position, additive term): one monopole, dipole and quadrupole for each atom.
    Returns them with the sum of net charge times rho_0 over the atoms."""
    points, net = [], [number() for _ in range(atoms)]
    if neutral:
        net[-1] -= sum(net)
    rho = [F(RNG.randint(1, 9), 5) for _ in range(atoms)]
    for q, r in zip(net, rho):
        y, other = [number() for _ in range(3)], F(RNG.randint(1, 9), 7)
        points.append((q, y, r))
        for weights, shift in (((1, -1), [number() for _ in range(3)]), ((1, -2, 1), [number() for _ in range(3)])):
            w = number()
            points += [(w * c, [a + k * b for a, b in zip(y, shift)], other + len(weights)) for k, c in enumerate(weights)]
    return points, sum(q * r for q, r in zip(net, rho))


def inverse_root(linear, square):
    """Coefficients of t, t^2, t^3 in t (1 + 2 linear t + square t^2)^(-1/2), t = 1/R."""
    return [F(1), -linear, (3 * linear * linear - square) / 2]


def expansion(left, right, e):
    out = [F(0)] * 3
    for q, y, r in left:
        for k, z, s in right:
            d = [b - a for a, b in zip(y, z)]
            terms = inverse_root(sum(a * b for a, b in zip(d, e)), sum(a * a for a in d) + (r + s) ** 2)
            out = [a + q * k * b for a, b in zip(out, terms)]
    return out


linear, square = number(), number()
c = inverse_root(linear, square)
powers = [sum(c[i] * c[n - i] for i in range(n + 1)) for n in range(3)]
check("expansion of the inverse root to second order", [sum(a * b for a, b in zip(powers[:n + 1][::-1], (1, 2 * linear, square)))
                                                        for n in range(3)] == [1, 0, 0])
axis = rotation(2, 1, -3, 1)[2]
left, right = charges(2), charges(3)
moment = [[sum(q * y[i] for q, y, _ in part[0]) for i in range(3)] for part in (left, right)]
along = [sum(a * b for a, b in zip(m, axis)) for m in moment]
limit = sum(a * b for a, b in zip(*moment)) - 3 * along[0] * along[1] - left[1] * right[1]
check("two neutral molecules: no term in 1/R and 1/R^2, coefficient of 1/R^3", expansion(left[0], right[0], axis) == [0, 0, limit])
ion = charges(3, neutral=False)
check("control: next to an ion the term in 1/R^2 stays", expansion(left[0], ion[0], axis)[1] != 0, "control")

print(f"{len(FAILURES)} failures")
sys.exit(1 if FAILURES else 0)
