#!/usr/bin/env python3
"""Reference program for MNDO, AM1 and PM3: energies, orbitals and optimized geometries of molecules.

Written from docs/formulation/nddo/ and the parameter files of modules/nddo/data alone, by another run than the C++ code, as the
oracle for whole molecules (docs/verification/nddo.md, "Oracles for the code"). No other program was used. HOST ONLY: it needs numpy,
which the container does not have; no registered test may import it. The C++ tests read the fixture that nddo_cases.py writes.

Equations: overlap STO-EQ-001 to 009; two-center integrals NDI-EQ-001 to 010; Hamiltonian, Fock matrices and energies NDO-EQ-001 to
014; core terms MND-EQ-001 to 003; constants PM6-EQ-001 and 002. Clear before fast:

  integrals   the 31 point charges of an atom against those of the other one, all pairs at once; no explicit formula of an integral
  gradient    central differences. For RHF and UHF of the energy at fixed densities, since the functions are orthonormal at every
              geometry and the energy is stationary in the orbitals. The half-electron energy is not stationary and is calculated
              anew for every displacement

Searches for a geometry, optimize(): BFGS until the largest derivative is below 4e-4 eV per angstrom. Two exceptions. If no step lowers
the energy any more, 2e-3 is enough, since the derivatives come from differences. A half-electron search also ends if ten steps lower the
energy by less than 4e-5 eV (0.001 kcal/mol), because its lowest energy can lie at a cusp. The derivative left is in the results.
Every quantity printed is calculated at the positions printed, which have all digits.

The overlap sum is scaled, so that its factors may leave the range at long distance. A series without convergence in 20000 terms (some
thousand bohr) and any number that is not finite end the calculation with an error.

Inside, lengths are angstrom and energies eV. An atom has four places (s, x, y, z); H uses the first one only.

Input, one JSON object:
  {"method": "am1", "reference": "rhf" | "uhf" | "half-electron", "charge": 0, "multiplicity": 1,
   "atoms": [["O", 0, 0, 0], ...],                 angstrom; or "zmatrix": "O; H 1 0.96; H 1 0.96 2 104.5", see zmatrix()
   "start": "both" | "core" | "atoms" | {"configurations": [[2, 1], ...]} | {"orbitals": [[0, 1], [0]]},
   "optimize": true, "free": {"r": 0.96}}          names used in the zmatrix; if given, only these numbers are optimized

Usage: nddo_reference.py INPUT.json     prints JSON
       nddo_reference.py --check        the checks of check(); a few seconds
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np

DATA = Path(__file__).resolve().parents[2] / "modules/nddo/data"
BOHR, HARTREE = 0.529167, 27.21                                    # PM6-EQ-001, of the methods
EV_PER_HARTREE = 27.211386245981                                   # CODATA 2022, results only
KCAL_PER_EV = 6.02214076e23 * 1.602176634e-19 / 4184.0             # PM6-EQ-002, exact
H_PP_LIMIT = {"mndo": 0.1, "am1": 0.1, "pm3": 0.1}                 # MND-EQ-003; without effect in MNDO and AM1


# ---- Parameters and derived parameters -----------------------------------------------------------------------------------------
def bisect(function, target, high):
    """The root of a falling function: NDI-EQ-006, NDI-EQ-007 with the upper end of NDI-EQ-008."""
    low, high = 0.0, high * (1 + 1e-12)
    while True:
        middle = 0.5 * (low + high)
        if middle in (low, high):
            return middle
        low, high = (middle, high) if function(middle) > target else (low, middle)


def atom_energy(s, p, e, h_pp):
    """NDO-EQ-010 as a sum over pairs of spin orbitals: s alpha, s beta; p functions alpha first."""
    orbitals = [("s", k) for k in range(s)] + [(k % 3, k // 3) for k in range(p)]
    total = s * e.u[0] + p * e.u[1]
    for (a, sa), (b, sb) in itertools.combinations(orbitals, 2):
        if a == b:
            total += e.g_ss if a == "s" else e.g_pp
        elif "s" in (a, b):
            total += e.g_sp - (e.h_sp if sa == sb else 0)
        else:
            total += e.g_p2 - (h_pp if sa == sb else 0)
    return total


def derive(raw, limit=0.1, h_pp=None):
    """The numbers of one element. h_pp replaces the value of NDO-EQ-008 in the historical check M7 only."""
    e = SimpleNamespace(symbol=raw["symbol"], core=raw["core_charge"], n=raw["n"]["s"], s_only="p" not in raw["n"],
                        configuration=(raw["ground_configuration"]["s"], raw["ground_configuration"].get("p", 0)),
                        alpha=float(raw["alpha"]), gaussians=np.array([[float(t[k]) for k in "abc"] for t in raw["gaussians"]]).reshape(-1, 3))
    e.u, e.beta, e.zeta = ([float(raw[k]["s"]), float(raw[k].get("p", "0"))] for k in ("u", "beta", "zeta"))
    e.g_ss, e.g_sp, e.g_pp, e.g_p2, e.h_sp = (float(raw.get(k, "0")) for k in ("g_ss", "g_sp", "g_pp", "g_p2", "h_sp"))
    e.h_pp = 0.5 * (e.g_pp - e.g_p2) if h_pp is None else h_pp
    e.d1 = e.d2 = 0.0
    e.rho = [0.5 * HARTREE / e.g_ss * BOHR, 1.0, 1.0]              # NDI-EQ-005; H has no charges of order 1 and 2
    if not e.s_only:
        n, (zs, zp) = e.n, e.zeta
        d1 = ((2 * zs * 2 * zp) ** (n + 0.5) / math.factorial(2 * n) * math.factorial(2 * n + 1) / (zs + zp) ** (2 * n + 2)
              / math.sqrt(3))                                      # NDI-EQ-002 with n_s = n_p
        d2 = math.sqrt((2 * n + 1) * (2 * n + 2) / 20) / zp        # NDI-EQ-003
        h1, h2 = e.h_sp / HARTREE, max(e.h_pp, limit) / HARTREE    # MND-EQ-003

        def dipole(r):
            s = math.hypot(r, d1)
            return d1 * d1 / (4 * r * s * (r + s)) if r else math.inf

        def quadrupole(r):
            s1, s2 = math.hypot(r, d2), math.sqrt(r * r + 2 * d2 * d2)
            return d2**4 * (r + s1 + s2) / (4 * r * s1 * s2 * (r + s1) * (s1 + s2) * (r + s2)) if r else math.inf

        e.rho[1:] = [bisect(dipole, h1, 0.5 * (d1**2 / h1) ** (1 / 3)) * BOHR, bisect(quadrupole, h2, 0.5 * (3 * d2**4 / h2) ** 0.2) * BOHR]
        e.d1, e.d2 = d1 * BOHR, d2 * BOHR
    e.energy = atom_energy(*e.configuration, e, e.h_pp)
    return e


@lru_cache(None)
def parameters(method):
    raw = (DATA / method / f"{method}.json").read_bytes()
    data = json.loads(raw)
    elements = {item["symbol"]: derive(item, H_PP_LIMIT[method]) for item in data["elements"]}
    for heat in data["atomic_heats"]:
        elements[heat["symbol"]].heat = float(heat["value"])
    return elements, hashlib.sha256(raw).hexdigest()


# ---- Overlap -------------------------------------------------------------------------------------------------------------------
def multiply(a, b):
    """Product of two polynomials in u, s, t, stored as {(k, i, j): coefficient}."""
    out = {}
    for (x, v), (y, w) in itertools.product(a.items(), b.items()):
        key = (x[0] + y[0], x[1] + y[1], x[2] + y[2])
        out[key] = out.get(key, 0.0) + v * w
    return out


def power(a, n):
    out = {(0, 0, 0): 1.0}
    for _ in range(n):
        out = multiply(out, a)
    return out


@lru_cache(None)
def polynomials(na, nb):
    """STO-EQ-005: arrays k, i, j, w for the five kinds."""
    us, ut = {(1, 0, 0): 1.0, (0, 1, 0): 1.0}, {(1, 0, 0): 1.0, (0, 0, 1): 1.0}
    half = {(1, 1, 0): 0.5, (1, 0, 1): -0.5}
    ga, gb = {(0, 1, 0): 1.0, **half}, {(0, 0, 1): -1.0, **half}
    side = {(2, 1, 1): 1.0, (1, 1, 1): 2.0}
    one = {(0, 0, 0): 1.0}
    kinds = {"ss": (0.5, na, nb, one, one), "sz": (math.sqrt(3) / 2, na, nb - 1, one, gb), "zs": (math.sqrt(3) / 2, na - 1, nb, ga, one),
             "zz": (1.5, na - 1, nb - 1, ga, gb), "xx": (0.75, na - 1, nb - 1, side, one)}
    out = {}
    for kind, (factor, a, b, left, right) in kinds.items():
        if min(a, b) < 0:
            continue
        w = multiply(multiply(power(us, a), power(ut, b)), multiply(left, right))
        keys = np.array([key for key, value in w.items() if value])
        out[kind] = keys[:, 0], keys[:, 1], keys[:, 2], factor * np.array([w[tuple(key)] for key in keys])
    return out


FACTORIAL = np.array([math.factorial(k) for k in range(40)], dtype=float)


def overlap(kind, na, za, nb, zb, r):
    """STO-EQ-003, 004, 006, 007 for an array of distances r in bohr."""
    k, i, j, w = (x[:, None] for x in polynomials(na, nb)[kind])
    p, q = 0.5 * r * (za + zb), 0.5 * r * (za - zb)
    a, b, x = np.where(q >= 0, j, i) + 1.0, i + j + 2.0, 2 * abs(q)
    total = term = np.ones(np.broadcast_shapes(a.shape, x.shape))
    logarithm = np.zeros_like(total)                               # of the factor taken out of term and total
    for m in range(20000):
        term = term * (a + m) / (b + m) * x / (m + 1)
        total = total + term
        if np.all((term <= 1e-17 * total) & (m + 2 > x)):
            break
        large = total > 1e100
        if np.any(large):
            term, total = np.where(large, term * 1e-100, term), np.where(large, total * 1e-100, total)
            logarithm = logarithm + np.where(large, 100 * math.log(10), 0.0)
    else:
        raise FloatingPointError(f"overlap: no convergence for zeta {za} and {zb} at up to {np.max(r):.6g} bohr")
    auxiliary = 2.0 ** (i + j + 1) * FACTORIAL[i] * FACTORIAL[j] / FACTORIAL[i + j + 1]
    norm = [(2 * z) ** (n + 0.5) / math.sqrt(math.factorial(2 * n)) for n, z in ((na, za), (nb, zb))]
    small = -p - abs(q)                                            # by logarithms where a factor of series * exp(small) leaves the range
    series = np.where((small > -600) & (logarithm == 0), total * np.exp(small), np.exp(np.log(total) + logarithm + small))
    out = norm[0] * norm[1] * (0.5 * r) ** (na + nb + 1) * np.sum(
        w * FACTORIAL[k] / p ** (k + 1) * auxiliary * series, axis=0)
    if not np.all(np.isfinite(out)):
        raise FloatingPointError(f"overlap: not finite for zeta {za} and {zb} at up to {np.max(r):.6g} bohr")
    return out


# ---- Point charges -------------------------------------------------------------------------------------------------------------
PAIRS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3)]
PAIR_OF = np.array([[next(n for n, q in enumerate(PAIRS) if q in ((a, b), (b, a))) for b in range(4)] for a in range(4)])


def charges(e):
    """NDI-EQ-001: charge of each of the 31 points in each product (10 x 31), order of its multipole, position."""
    points = []                                                    # product, order, charge, position
    unit = np.vstack([np.zeros(3), np.eye(3)])
    for n, (a, b) in enumerate(PAIRS):
        if b == 0:
            points.append((n, 0, 1.0, unit[0]))
        elif a == 0:
            points += [(n, 1, 0.5 * s, s * e.d1 * unit[b]) for s in (1, -1)]
        elif a == b:
            points += [(n, 0, 1.0, unit[0]), (n, 2, -0.5, unit[0])] + [(n, 2, 0.25, 2 * s * e.d2 * unit[a]) for s in (1, -1)]
        else:
            points += [(n, 2, 0.25 * t, s * e.d2 * (unit[a] + t * unit[b])) for s in (1, -1) for t in (1, -1)]
    table = np.zeros((10, len(points)))
    for column, (n, _, charge, _) in enumerate(points):
        table[n, column] = charge if n == 0 or not e.s_only else 0.0
    return table, np.array([e.rho[q[1]] for q in points]), np.array([q[3] for q in points])


def local_axes(unit, choice):
    """Rows x, y, z = unit. choice 0: x from the Cartesian axis with the smallest component; 1: turned by 0.7 and reflected."""
    helper = np.eye(3)[np.argmin(abs(unit), axis=1)]
    x = helper - np.sum(helper * unit, axis=1)[:, None] * unit
    x /= np.linalg.norm(x, axis=1)[:, None]
    y = np.cross(unit, x)
    if choice:
        x, y = math.cos(0.7) * x + math.sin(0.7) * y, math.sin(0.7) * x - math.cos(0.7) * y
    return np.stack([x, y, unit], axis=1)


class Molecule:
    """All that does not depend on the geometry, and the pair quantities for any vectors between the atoms."""

    def __init__(self, method, symbols, charge=0, multiplicity=1, frame=0):
        self.method, self.symbols, self.frame = method, list(symbols), frame
        table, self.hash = parameters(method)
        self.atoms = [table[s] for s in symbols]
        self.size = len(symbols)
        self.charge, self.multiplicity = charge, multiplicity
        electrons = sum(e.core for e in self.atoms) - charge       # NDO-EQ-009
        if (electrons + multiplicity) % 2 != 1 or electrons < multiplicity - 1:
            raise ValueError("charge and multiplicity do not fit")
        self.occupied = (electrons + multiplicity - 1) // 2, (electrons - multiplicity + 1) // 2
        self.keep = np.array([4 * a + k for a, e in enumerate(self.atoms) for k in range(1 if e.s_only else 4)])
        if self.occupied[0] > len(self.keep):
            raise ValueError("more electrons of one spin than functions")
        self.left, self.right = (np.array(x, dtype=int) for x in zip(*itertools.combinations(range(self.size), 2))) if self.size > 1 else ([], [])
        self.core = np.array([e.core for e in self.atoms], dtype=float)
        parts = [charges(e) for e in self.atoms]
        self.table, self.rho, self.points = (np.array([p[k] for p in parts]) for k in range(3))
        self.u = np.array([[e.u[0]] + [e.u[1]] * 3 for e in self.atoms])
        self.beta = np.array([[e.beta[0]] + [e.beta[1]] * 3 for e in self.atoms])
        self.one_center = np.array([self.atom_integrals(e) for e in self.atoms])
        self.kinds = {}
        for n, (a, b) in enumerate(zip(self.left, self.right)):
            self.kinds.setdefault((self.symbols[a], self.symbols[b]), []).append(n)

    @staticmethod
    def atom_integrals(e):
        """NDO-EQ-008."""
        g = np.zeros((4, 4, 4, 4))
        g[0, 0, 0, 0] = e.g_ss
        if e.s_only:
            return g
        for a in (1, 2, 3):
            g[0, 0, a, a] = g[a, a, 0, 0] = e.g_sp
            g[0, a, 0, a] = g[a, 0, 0, a] = g[0, a, a, 0] = g[a, 0, a, 0] = e.h_sp
            for b in (1, 2, 3):
                if a == b:
                    g[a, a, a, a] = e.g_pp
                else:
                    g[a, a, b, b] = e.g_p2
                    g[a, b, a, b] = g[a, b, b, a] = e.h_pp
        return g

    def pairs(self, vectors):
        """For vectors from the left to the right atom of each pair: integrals (pair,4,4,4,4), resonance (pair,4,4), core energy."""
        r = np.linalg.norm(vectors, axis=1)
        unit = vectors / r[:, None]
        axes = local_axes(unit, self.frame)
        left, right = self.left, self.right
        # NDI-EQ-004 in the local frame; NDI-EQ-009
        between = self.points[right][:, None, :, :] - self.points[left][:, :, None, :]
        between[..., 2] += r[:, None, None]
        inverse = 1 / np.sqrt(np.sum(between**2, axis=3) + (self.rho[left][:, :, None] + self.rho[right][:, None, :]) ** 2)
        local = HARTREE * BOHR * self.table[left] @ inverse @ self.table[right].transpose(0, 2, 1)
        local[:, 7, 7] = 0.5 * (local[:, 4, 4] - local[:, 4, 5])
        full = local[:, PAIR_OF][:, :, :, PAIR_OF]
        turn = np.zeros((len(r), 4, 4))                            # NDI-EQ-010
        turn[:, 0, 0], turn[:, 1:, 1:] = 1, axes
        for _ in range(4):                                         # each step turns the first index and moves it to the end
            full = np.einsum("nijkl,nia->njkla", full, turn)
        # NDO-EQ-004 with STO-EQ-009
        s = np.zeros((len(r), 4, 4))
        for (a, b), which in self.kinds.items():
            ea, eb, e, rr = self.atoms[left[which[0]]], self.atoms[right[which[0]]], unit[which], r[which] / BOHR
            value = lambda kind, la, lb: overlap(kind, ea.n, ea.zeta[la], eb.n, eb.zeta[lb], rr)
            s[which, 0, 0] = value("ss", 0, 0)
            if not eb.s_only:
                s[which, 0, 1:] = e * value("sz", 0, 1)[:, None]
            if not ea.s_only:
                s[which, 1:, 0] = e * value("zs", 1, 0)[:, None]
            if not ea.s_only and not eb.s_only:
                xx = value("xx", 1, 1)
                s[which, 1:, 1:] = e[:, :, None] * e[:, None, :] * (value("zz", 1, 1) - xx)[:, None, None] + np.eye(3) * xx[:, None, None]
        resonance = 0.5 * (self.beta[left][:, :, None] + self.beta[right][:, None, :]) * s
        # MND-EQ-001, MND-EQ-002
        core = np.zeros(len(r))
        for n, (a, b) in enumerate(zip(left, right)):
            x, y = self.atoms[a], self.atoms[b]
            bracket, gaussians = 1.0, 0.0
            for one, other in ((x, y), (y, x)):
                w = r[n] if one.symbol in ("N", "O") and other.symbol == "H" else 1.0
                bracket += w * math.exp(-one.alpha * r[n])
                t = one.gaussians
                gaussians += np.sum(t[:, 0] * np.exp(-t[:, 1] * (r[n] - t[:, 2]) ** 2))
            core[n] = x.core * y.core * (full[n, 0, 0, 0, 0] * bracket + gaussians / r[n])
        for name, numbers in (("integrals", full), ("resonance", resonance), ("core", core)):
            if not np.all(np.isfinite(numbers)):
                raise FloatingPointError(f"{name} not finite")
        return full, resonance, core

    def vectors(self, x):
        return x[self.right] - x[self.left]


class System:
    """Hamiltonian of one geometry; densities are matrices over all 4N places."""

    def __init__(self, molecule, x):
        self.m, self.x = molecule, np.asarray(x, dtype=float).reshape(-1, 3)
        m, n = molecule, molecule.size
        self.h = np.zeros((n, 4, n, 4))
        for a in range(n):
            self.h[a, :, a, :] = np.diag(m.u[a])                   # NDO-EQ-003
        self.w = np.zeros((0, 4, 4, 4, 4))
        self.repulsion = 0.0
        if n > 1:
            self.w, resonance, core = m.pairs(m.vectors(self.x))
            self.repulsion = math.fsum(core)
            for k, (a, b) in enumerate(zip(m.left, m.right)):
                self.h[a, :, a, :] -= m.core[b] * self.w[k, :, :, 0, 0]
                self.h[b, :, b, :] -= m.core[a] * self.w[k, 0, 0, :, :]
                self.h[a, :, b, :], self.h[b, :, a, :] = resonance[k], resonance[k].T
        self.h = self.h.reshape(4 * n, 4 * n)

    def two_electron(self, pa, pb):
        """F - h for both spins: NDO-EQ-005, NDO-EQ-006."""
        m, n = self.m, self.m.size
        spins = [p.reshape(n, 4, n, 4) for p in (pa, pb)]
        blocks = np.einsum("aiaj->aij", spins[0] + spins[1])
        coulomb = np.einsum("aijkl,akl->aij", m.one_center, blocks)
        if n > 1:
            np.add.at(coulomb, m.left, np.einsum("nijkl,nkl->nij", self.w, blocks[m.right]))
            np.add.at(coulomb, m.right, np.einsum("nijkl,nij->nkl", self.w, blocks[m.left]))
        out = []
        for p in spins:
            f = np.zeros((n, 4, n, 4))
            own = coulomb - np.einsum("aikjl,akl->aij", m.one_center, np.einsum("aiaj->aij", p))
            f[range(n), :, range(n), :] = own
            if n > 1:
                x = -np.einsum("nikjl,nkl->nij", self.w, p[m.left, :, m.right, :])
                f[m.left, :, m.right, :] = x
                f[m.right, :, m.left, :] = x.transpose(0, 2, 1)
            out.append(f.reshape(4 * n, 4 * n))
        return out

    def electronic(self, pa, pb):
        """NDO-EQ-007."""
        ga, gb = self.two_electron(pa, pb)
        return 0.5 * (np.sum(pa * (2 * self.h + ga)) + np.sum(pb * (2 * self.h + gb)))


# ---- Self-consistent field -----------------------------------------------------------------------------------------------------
class NotConverged(RuntimeError):
    pass


def spread(molecule, c):
    full = np.zeros((4 * molecule.size, c.shape[1]))
    full[molecule.keep] = c
    return full


def density(c, occupation):
    return (c * occupation) @ c.T


def occupations(molecule, reference):
    """Occupation numbers, lowest orbital first, of the matrices that are diagonalized."""
    na, nb = molecule.occupied
    k = len(molecule.keep)
    fill = lambda full, part=0: np.array([1.0] * full + [0.5] * part + [0.0] * (k - full - part))
    if reference == "uhf":
        return [fill(na), fill(nb)]
    if reference == "rhf" and na != nb:
        raise ValueError("RHF needs multiplicity 1")
    return [fill(nb, na - nb)]                                     # half-electron: each singly occupied orbital has half of each spin


def atom_density(molecule, configurations=None):
    """The diagonal start: s^a p^b with b/3 electrons in each p function; half of it for each spin."""
    diagonal = np.zeros((molecule.size, 4))
    for a, e in enumerate(molecule.atoms):
        s, p = configurations[a] if configurations else e.configuration
        diagonal[a] = [s] + [0 if e.s_only else p / 3] * 3
    return np.diag(0.5 * diagonal.ravel())


def scf(system, reference, start, follow=False, limit=1e-9, steps=1000):
    """One solution. start: "core", "atoms", {"configurations"}, {"orbitals": lists for alpha and beta of orbitals of the atom start},
    or the coefficients of an earlier solution. follow: keep the occupied space by overlap with the last one, not by energy."""
    m = system.m
    occupation = occupations(m, reference)
    cut = np.ix_(m.keep, m.keep)

    def solve(fock, previous=None):
        energies, c = np.linalg.eigh(fock[cut])
        if previous is not None:                                   # columns with the largest part in the previous occupied space first
            numbers = occupation[len(orbitals)]
            order = []
            for value in (1.0, 0.5):
                part = previous[:, numbers == value]
                weight = np.sum((spread(m, c).T @ part) ** 2, axis=1)
                weight[order] = -1
                order += sorted(np.argsort(-weight)[:part.shape[1]])
            order += [k for k in range(len(energies)) if k not in order]
            energies, c = energies[order], c[:, order]
        return energies, spread(m, c)

    def fock_of(coefficients):
        p = [density(c, n) for c, n in zip(coefficients, occupation)]
        pa, pb = p[0], p[-1]
        g = system.two_electron(pa, pb)
        energy = 0.5 * sum(np.sum(x * (2 * system.h + y)) for x, y in zip((pa, pb), g))
        return p, [system.h + y for y in g][:len(p)], energy

    orbitals = []
    if isinstance(start, list):
        orbitals = start
    else:
        if start == "core":
            focks = [system.h] * len(occupation)
        else:
            d = atom_density(m, start.get("configurations") if isinstance(start, dict) else None)
            focks = [system.h + y for y in system.two_electron(d, d)][:len(occupation)]
        for spin, fock in enumerate(focks):
            c = solve(fock)[1]
            if isinstance(start, dict) and "orbitals" in start:
                chosen = list(start["orbitals"][spin])
                c = c[:, chosen + [k for k in range(c.shape[1]) if k not in chosen]]
            orbitals.append(c)
    history = []
    energy = math.inf
    for step in range(steps):
        p, focks, new = fock_of(orbitals)
        error = np.concatenate([(f @ q - q @ f)[cut].ravel() for f, q in zip(focks, p)])
        size, change, energy = np.max(abs(error)), abs(new - energy), new
        if not (math.isfinite(new) and math.isfinite(size)):
            raise NotConverged(f"not finite in step {step}")
        if size < limit and change < 1e-9:
            break
        history = (history + [(focks, error)])[-8:]
        mixed = focks
        if len(history) > 1:                                       # DIIS over the commutators
            n = len(history)
            b = -np.ones((n + 1, n + 1))
            b[n, n] = 0
            b[:n, :n] = [[np.dot(x[1], y[1]) for y in history] for x in history]
            b[:n, :n] /= b[n - 1, n - 1]
            weights = np.linalg.lstsq(b, np.append(np.zeros(n), -1.0), rcond=1e-14)[0][:n]
            mixed = [sum(w * item[0][k] for w, item in zip(weights, history)) for k in range(len(focks))]
        if step > 300 or step > 80 and size > 1e-4:                            # occupied orbitals lowered by 3 eV if DIIS does not settle
            history = []
            mixed = [f - 3.0 * q for f, q in zip(focks, p)]
        old, orbitals = orbitals, []
        for k, fock in enumerate(mixed):
            orbitals.append(solve(fock, old[k] if follow else None)[1])
    else:
        raise NotConverged(f"residual {size:.1e} eV after {steps} steps")
    # orbital energies: eigenvalues of the last Fock matrices within the occupied, the open and the empty space
    energies, final = [], []
    for c, f, numbers in zip(orbitals, focks, occupation):
        values, columns = [], []
        for value in (1.0, 0.5, 0.0):
            part = c[:, numbers == value]
            e, rotation = np.linalg.eigh(part.T @ f @ part)
            values.append(e)
            columns.append(part @ rotation)
        energies.append(np.concatenate(values))
        final.append(np.hstack(columns))
    result = SimpleNamespace(electronic=energy, densities=(p[0], p[-1]), orbitals=final, orbital_energies=energies, steps=step)
    if reference == "half-electron":
        result.electronic += half_electron_correction(system, final[0][:, occupation[0] == 0.5])
    result.total = result.electronic + system.repulsion            # NDO-EQ-011
    return result


def half_electron_correction(system, u):
    """NDO-EQ-014. The integrals (ij|ij) from the two-electron part for the products as densities."""
    total = 0.0
    for i in range(u.shape[1]):
        for j in range(i + 1):
            p = 0.5 * (np.outer(u[:, i], u[:, j]) + np.outer(u[:, j], u[:, i]))
            # J = sum p p (..|..): both spins p/2 give J[p] - K[p/2]; zero spin density of one kind isolates J
            exchange_free = system.two_electron(p, np.zeros_like(p))[1]
            total += (0.25 if i == j else 0.5) * np.sum(p * exchange_free)
    return -total


def lowest(system, reference, starts=("core", "atoms"), follow=False):
    """The lowest of the solutions from several starts, and all energies with their starts."""
    found, log = [], {}
    for start in starts:
        name = start if isinstance(start, str) else json.dumps(start) if isinstance(start, dict) else "previous"
        try:
            found.append(scf(system, reference, start, follow))
            log[name] = found[-1].total
        except NotConverged as error:
            log[name] = str(error)
    if not found:
        raise NotConverged(str(log))
    return min(found, key=lambda s: s.total), log


# ---- Geometry ------------------------------------------------------------------------------------------------------------------
def zmatrix(text, values=None):
    """Positions from "C; H 1 1.09; H 1 1.09 2 109.5; H 1 r 2 109.5 3 120": atom, distance, angle, dihedral, each after the number of
    its atom. A number may be replaced by a name of values, with a sign in front."""
    def number(word):
        sign, name = (-1, word[1:]) if word.startswith("-") and word[1:] in (values or {}) else (1, word)
        return sign * values[name] if name in (values or {}) else float(word)

    symbols, x = [], []
    for line in text.split(";"):
        words = line.split()
        symbols.append(words[0])
        refs, nums = [int(w) - 1 for w in words[1::2]], [number(w) for w in words[2::2]]
        if not refs:
            x.append(np.zeros(3))
            continue
        a = x[refs[0]]
        if len(refs) == 1:
            x.append(a + [0, 0, nums[0]])
            continue
        b = x[refs[1]]
        c = x[refs[2]] if len(refs) > 2 else b + [1.0, 0.3, 0.2]
        angle, turn = math.radians(nums[1]), math.radians(nums[2] if len(refs) > 2 else 0.0)
        e1 = (b - a) / np.linalg.norm(b - a)
        e2 = (c - b) - np.dot(c - b, e1) * e1
        if np.linalg.norm(e2) < 1e-6:
            e2 = np.cross(e1, [0.3, 1.0, 0.2])
        e2 /= np.linalg.norm(e2)
        x.append(a + nums[0] * (math.cos(angle) * e1 + math.sin(angle) * (math.cos(turn) * e2 + math.sin(turn) * np.cross(e1, e2))))
    return symbols, np.array(x)


def gradient(system, solution, step=1e-4):
    """Derivative of the energy at fixed densities, in eV per angstrom; only pairs of atoms contribute."""
    m = system.m
    pa, pb = solution.densities
    spins = [p.reshape(m.size, 4, m.size, 4) for p in (pa, pb)]
    total = spins[0] + spins[1]
    blocks = np.einsum("aiaj->aij", total)
    pl, pr = blocks[m.left], blocks[m.right]
    off = [p[m.left, :, m.right, :] for p in spins]
    base = m.vectors(system.x)

    def energies(vectors):
        w, resonance, core = m.pairs(vectors)
        e = core + 2 * np.einsum("nij,nij->n", resonance, off[0] + off[1])
        e += np.einsum("nijkl,nij,nkl->n", w, pl, pr)
        e -= m.core[m.right] * np.einsum("nij,nij->n", w[..., 0, 0], pl) + m.core[m.left] * np.einsum("nkl,nkl->n", w[:, 0, 0], pr)
        for p in off:
            e -= np.einsum("nikjl,nij,nkl->n", w, p, p, optimize=True)
        return e

    out = np.zeros((m.size, 3))
    for axis in range(3):
        shift = np.eye(3)[axis] * step
        slope = (energies(base + shift) - energies(base - shift)) / (2 * step)
        np.add.at(out[:, axis], m.right, slope)
        np.add.at(out[:, axis], m.left, -slope)
    return out


def model_hessian(x):
    """Springs between all pairs, stiff for short ones. Decides only how fast the search is."""
    n = len(x)
    h = 0.3 * np.eye(3 * n)
    for a, b in itertools.combinations(range(n), 2):
        d = x[b] - x[a]
        r = np.linalg.norm(d)
        k = 60 * math.exp(-2.2 * max(r - 0.9, 0)) * np.outer(d / r, d / r)
        for i, j, s in ((a, a, 1), (b, b, 1), (a, b, -1), (b, a, -1)):
            h[3 * i:3 * i + 3, 3 * j:3 * j + 3] += s * k
    return h


def optimize(molecule, x0, reference="rhf", starts=("core", "atoms"), follow=False, shape=None, q0=None, limit=4e-4, steps=400):
    """A minimum near x0, by BFGS until the largest derivative is below limit (eV per angstrom). With shape and q0 only the numbers q are
    free: shape(q) returns positions, so that any constraint can be written. The solution is followed from step to step.

    The lowest half-electron energy can lie at a cusp, where two solutions cross (CH3O) and no derivative vanishes. So for it the search
    also ends if ten steps lower the energy by less than 4e-5 eV, 0.001 kcal/mol. The last result is the largest derivative left."""
    shape = shape or (lambda q: q.reshape(-1, 3))
    q = np.asarray(x0 if q0 is None else q0, dtype=float).ravel()

    def point(q, previous):
        s = System(molecule, shape(q))
        if previous is None:
            return s, lowest(s, reference, starts, follow)[0]
        try:
            return s, scf(s, reference, previous.orbitals, follow)
        except NotConverged:
            return s, lowest(s, reference, starts, follow)[0]

    def slope(q, s, solution):
        if reference == "half-electron":
            out = np.zeros_like(q)
            for k in range(len(q)):
                d = np.zeros_like(q)
                d[k] = 2e-3
                out[k] = (point(q + d, solution)[1].total - point(q - d, solution)[1].total) / 4e-3
            return out
        g = gradient(s, solution).ravel()
        if q0 is None:
            return g
        d = 1e-5 * np.eye(len(q))
        return np.array([np.dot(g, (shape(q + e) - shape(q - e)).ravel() / 2e-5) for e in d])

    s, solution = point(q, None)
    g = slope(q, s, solution)
    hessian = model_hessian(s.x) if q0 is None else 10 * np.eye(len(q))
    trace = []
    for _ in range(steps):
        trace.append(solution.total)
        if np.max(abs(g)) < limit or (reference == "half-electron" and len(trace) > 10 and trace[-11] - trace[-1] < 4e-5):
            return s, solution, float(np.max(abs(g)))
        values, vectors = np.linalg.eigh(hessian)
        move = -vectors @ ((vectors.T @ g) / np.maximum(abs(values), 0.05))
        move *= min(1.0, 0.25 / np.max(abs(move)))
        for _ in range(12):
            new, trial = point(q + move, solution)
            if trial.total < solution.total + 1e-7:
                break
            move *= 0.3
        else:
            if np.max(abs(g)) < 5 * limit:                          # the noise of the differences
                return s, solution, float(np.max(abs(g)))
            hessian = model_hessian(s.x) if q0 is None else 10 * np.eye(len(q))
            new, trial = point(q - 1e-3 * g / np.max(abs(g)), solution)
            move = -1e-3 * g / np.max(abs(g))
        q = q + move
        s, solution, old = new, trial, g
        g = slope(q, s, solution)
        y, hm = g - old, hessian @ move
        if y @ move > 1e-10:
            hessian = hessian + np.outer(y, y) / (y @ move) - np.outer(hm, hm) / (move @ hm)
    raise NotConverged(f"geometry after {steps} steps, derivative {np.max(abs(g)):.1e}")


# ---- Results -------------------------------------------------------------------------------------------------------------------
def heat_of_formation(molecule, total):
    """NDO-EQ-012, in kcal/mol."""
    return (total - math.fsum(e.energy for e in molecule.atoms)) * KCAL_PER_EV + math.fsum(e.heat for e in molecule.atoms)


def report(system, solution, reference):
    m = system.m
    pa, pb = solution.densities
    population = np.diag(pa + pb).reshape(-1, 4)
    na, nb = m.occupied
    spin = 0.25 * (na - nb) ** 2 + 0.5 * (na + nb) - np.sum(pa * pb) if reference == "uhf" else 0.5 * (na - nb) * (0.5 * (na - nb) + 1)
    return {"method": m.method, "reference": reference, "charge": m.charge, "multiplicity": m.multiplicity, "symbols": m.symbols,
            "positions_angstrom": system.x.tolist(),                 # all digits: they read back to the same numbers
            "energy_electronvolt": {"total": solution.total, "electronic": solution.electronic, "core_repulsion": system.repulsion},
            "energy_hartree": {"total": solution.total / EV_PER_HARTREE, "electronic": solution.electronic / EV_PER_HARTREE,
                               "core_repulsion": system.repulsion / EV_PER_HARTREE},
            "heat_of_formation_kilocalorie_per_mole": heat_of_formation(m, solution.total),
            "orbital_energies_electronvolt": [e.tolist() for e in solution.orbital_energies],
            "s_populations": population[:, 0].tolist(), "net_charges": (m.core - population.sum(axis=1)).tolist(), "spin_squared": float(spin)}


def run(job):
    free = job.get("free")
    if "zmatrix" in job:
        symbols, x = zmatrix(job["zmatrix"], free)
    else:
        symbols, x = [a[0] for a in job["atoms"]], np.array([a[1:] for a in job["atoms"]], dtype=float)
    molecule = Molecule(job["method"], symbols, job.get("charge", 0), job.get("multiplicity", 1))
    reference = job.get("reference", "rhf")
    start = job.get("start", "both")
    starts = ("core", "atoms") if start == "both" else (start,)
    follow = isinstance(start, dict)
    if job.get("optimize"):
        names = list(free or {})
        shape = (lambda q: zmatrix(job["zmatrix"], dict(zip(names, q)))[1]) if names else None
        system, solution, _ = optimize(molecule, x, reference, starts, follow, shape, [free[n] for n in names] if names else None)
        log = {}
    else:
        system = System(molecule, x)
        solution, log = lowest(system, reference, starts, follow)
    return {**report(system, solution, reference), "starts": log, "parameter_sha256": molecule.hash}


# ---- Checks --------------------------------------------------------------------------------------------------------------------
TABLE_IV = {"H": (-11.906276, None, None, 0.560345, None, None), "B": (-64.315950, 0.506893, 0.430113, 0.679822, 0.539446, 0.476128),
            "C": (-120.500606, 0.427284, 0.362563, 0.588660, 0.430254, 0.395734), "N": (-202.581201, 0.338616, 0.287325, 0.529751, 0.337322, 0.324853),
            "O": (-317.868506, 0.282894, 0.240043, 0.466882, 0.275822, 0.278628), "F": (-476.683781, 0.268138, 0.227522, 0.425492, 0.243849, 0.255793)}


def historical():
    """M7: the elements of MNDO with h_pp = 0.70 eV for N, as in 1977 (docs/verification/nddo.md)."""
    data = json.loads((DATA / "mndo/mndo.json").read_text())
    return {item["symbol"]: derive(item, h_pp=0.70 if item["symbol"] == "N" else None) for item in data["elements"]}


def full_array(system):
    """All K^4 integrals over the 4N places, for an evaluation without blocks."""
    n = system.m.size
    g = np.zeros((n, 4) * 4)
    for a in range(n):
        g[a, :, a, :, a, :, a, :] = system.m.one_center[a]
    for k, (a, b) in enumerate(zip(system.m.left, system.m.right)):
        g[a, :, a, :, b, :, b, :] = system.w[k]
        g[b, :, b, :, a, :, a, :] = system.w[k].transpose(2, 3, 0, 1)
    return g.reshape((4 * n,) * 4)


def check():
    bad = []

    def test(name, value, bound):
        print(f"{'PASS' if value <= bound else 'FAIL'} {name}: {value:.2e} (limit {bound:.0e})", flush=True)
        if not value <= bound:
            bad.append(name)

    def at_least(name, value, bound):
        print(f"{'PASS' if value >= bound else 'FAIL'} control, {name}: {value:.2e} (at least {bound:.0e})", flush=True)
        if not value >= bound:
            bad.append(name)

    rng = np.random.default_rng(20270101)
    # 1. table IV of MNDO
    worst = 0.0
    for symbol, e in historical().items():
        for value, text in zip((e.energy, e.d1, e.d2, *e.rho), TABLE_IV[symbol]):
            worst = max(worst, abs(value - text) if text is not None else 0.0)
    test("table IV of MNDO, 32 numbers, N with h_pp = 0.70 eV", worst, 5.1e-7)
    # 2. overlap: quadrature in spherical coordinates about A, no elliptic coordinates
    t, wt = np.polynomial.legendre.leggauss(200)
    worst = 0.0
    for na, za, nb, zb, r in ((1, 1.3, 2, 2.2, 1.8), (2, 3.8, 2, 2.4, 2.3), (3, 1.7, 4, 5.3, 4.0), (5, 7.0, 5, 2.45, 5.0), (3, 1.07, 2, 2.49, 3.1)):
        cuts = [0.0, 0.5 * r, r, 1.5 * r, r + 40 / min(za, zb)]
        rad = np.concatenate([0.5 * (b - a) * t + 0.5 * (a + b) for a, b in zip(cuts, cuts[1:])])
        wr = np.concatenate([0.5 * (b - a) * wt for a, b in zip(cuts, cuts[1:])])
        value = {k: 0.0 for k in ("ss", "sz", "zs", "zz", "xx")}
        for ra, w in zip(rad, wr):
            low, high = abs(ra - r), ra + r
            rb = 0.5 * (high - low) * t + 0.5 * (high + low)        # sin(theta) d(theta) = rb d(rb) / (ra r)
            jac = 0.5 * (high - low) * wt * rb / (ra * r)
            ca = (ra * ra + r * r - rb * rb) / (2 * ra * r)
            cb = (ra * ca - r) / rb
            sa = np.sqrt(np.maximum(0, 1 - ca * ca))
            f = [(2 * z) ** (n + 0.5) / math.sqrt(math.factorial(2 * n)) * d ** (n - 1) * np.exp(-z * d) for n, z, d in ((na, za, ra), (nb, zb, rb))]
            base = w * ra * ra * jac * f[0] * f[1] / 2
            for kind, angular in (("ss", 1), ("sz", math.sqrt(3) * cb), ("zs", math.sqrt(3) * ca), ("zz", 3 * ca * cb), ("xx", 1.5 * sa * ra * sa / rb)):
                value[kind] += np.sum(base * angular)
        for kind, number in value.items():
            if kind in ("ss", "sz") or na > 1:
                worst = max(worst, abs(number - overlap(kind, na, za, nb, zb, np.array([r]))[0]))
    test("overlap against quadrature, 23 integrals", worst, 1e-10)
    # far away, where factors leave the range: recursion in closed form of the 1s-1s integral with unequal exponents
    worst = 0.0
    for za, zb, r in ((1.19, 2.9, 60.0), (1.0, 5.0, 300.0), (0.5, 20.0, 500.0), (2.0, 2.5, 320.0)):
        # integral of exp(-za ra - zb rb) by partial fractions in momentum space, without the common factor exp(-za r)
        d = zb * zb - za * za
        rest = math.exp(-(zb - za) * r)
        closed = 8 * (za * zb) ** 1.5 / (d * d) * (zb * (1 - 4 * za / (d * r)) + rest * (za + 4 * za * zb / (d * r)))
        value = overlap("ss", 1, za, 1, zb, np.array([r]))[0]
        worst = max(worst, abs(value * math.exp(za * r) / closed - 1))
    test("1s-1s overlap at 60 to 500 bohr against its closed form, relative", worst, 1e-10)
    # 3. free atoms: a determinant in the matrices, and the two contractions
    worst = 0.0
    for method in ("mndo", "am1", "pm3"):
        for symbol, e in parameters(method)[0].items():
            s, p = e.configuration
            m = Molecule(method, [symbol], multiplicity=(2 if e.s_only else 1 + min(p, 6 - p)))
            pa, pb = (np.diag([float(s > spin), *(float(p > 3 * spin + k) for k in range(3))]) for spin in (0, 1))
            worst = max(worst, abs(System(m, np.zeros((1, 3))).electronic(pa, pb) - e.energy))
    test("energy of 22 free atoms as determinants", worst, 1e-11)
    # 4. turned, moved and reflected molecule; other local axes
    symbols, x = zmatrix("N; C 1 1.38; O 2 1.22 1 124; H 2 1.10 1 113 3 178; H 1 1.0 2 118 3 9; H 1 1.01 2 121 3 170")
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    worst, axes, fixed = 0.0, 0.0, 0.0
    for method in ("mndo", "am1", "pm3"):
        m, other = Molecule(method, symbols), Molecule(method, symbols, frame=1)
        base = lowest(System(m, x), "rhf")[0]
        for sign in (1, -1):
            worst = max(worst, abs(lowest(System(m, sign * x @ q.T + [3, -1, 2]), "rhf")[0].total - base.total))
        axes = max(axes, abs(lowest(System(other, x), "rhf")[0].total - base.total))
        order = [3, 0, 5, 2, 1, 4]
        fixed = max(fixed, abs(lowest(System(Molecule(method, [symbols[k] for k in order]), x[order]), "rhf")[0].total - base.total))
    test("turned, reflected and moved formamide, integrals made again (eV)", worst, 1e-9)
    test("atoms in another order (eV)", fixed, 1e-9)
    test("two local frames (eV)", axes, 1e-9)
    # bonds along the axes and close to them
    worst = 0.0
    m = Molecule("pm3", ["C", "O"])
    first = lowest(System(m, [[0, 0, 0], [0, 0, 1.15]]), "rhf")[0].total
    for direction in np.vstack([np.eye(3), -np.eye(3), [1e-7, 1, 0], [1, 1, 1], [1, 1 + 1e-9, 1e-9]]):
        worst = max(worst, abs(lowest(System(m, [[0, 0, 0], 1.15 * direction / np.linalg.norm(direction)]), "rhf")[0].total - first))
    test("CO along nine directions (eV)", worst, 1e-9)
    # 5. Fock matrix: derivative of the energy, and contraction of the full array
    m = Molecule("am1", symbols, charge=1, multiplicity=2)
    s = System(m, x)
    size = 4 * m.size
    mask = np.zeros(size)
    mask[m.keep] = 1
    pa, pb = (0.3 * (z + z.T) * np.outer(mask, mask) for z in rng.normal(size=(2, size, size)))
    change = [(z + z.T) * np.outer(mask, mask) for z in rng.normal(size=(2, size, size))]
    ga, gb = s.two_electron(pa, pb)
    exact = np.sum((s.h + ga) * change[0]) + np.sum((s.h + gb) * change[1])
    plus, minus = (s.electronic(pa + d * change[0], pb + d * change[1]) for d in (1e-3, -1e-3))
    test("derivative of the energy against the Fock matrices, relative", abs((plus - minus) / 2e-3 - exact) / abs(exact), 1e-9)
    g = full_array(s)
    general = np.einsum("ijkl,kl->ij", g, pa + pb) - np.einsum("ikjl,kl->ij", g, pa)
    test("Fock matrix against the contraction of the full array (eV)", np.max(abs((general - ga) * np.outer(mask, mask))), 1e-10)
    # 6. gradient at fixed density against the energies of converged solutions
    s = System(Molecule("pm3", symbols), x)
    solution = lowest(s, "rhf")[0]
    g = gradient(s, solution)
    worst = 0.0
    for a, k in ((0, 2), (1, 0), (4, 1)):
        d = np.zeros_like(x)
        d[a, k] = 1e-3
        e = [scf(System(s.m, x + z), "rhf", solution.orbitals, limit=1e-10).total for z in (d, -d)]
        worst = max(worst, abs((e[0] - e[1]) / 2e-3 - g[a, k]))
    test("gradient at fixed densities against converged energies (eV/angstrom)", worst, 1e-4)
    # 7. separation: a neutral atom with s electrons only, and two neutral molecules with frozen densities
    h_far = System(Molecule("am1", ["H", "O", "H", "H"], multiplicity=2), [[0, 0, 40], [0, 0, 0], [0, 0.76, 0.59], [0, -0.76, 0.59]])
    water = lowest(System(Molecule("am1", ["O", "H", "H"]), h_far.x[1:]), "rhf")[0]
    pa, pb = (np.zeros((16, 16)) for _ in range(2))
    pa[4:, 4:], pb[4:, 4:] = water.densities
    pa[0, 0] = 1
    test("H atom at 40 angstrom from water: sum of the energies (eV)",
         abs(h_far.electronic(pa, pb) + h_far.repulsion - water.total - parameters("am1")[0]["H"].energy), 1e-10)
    hf = lowest(System(Molecule("mndo", ["F", "H"]), [[0, 0, 0], [0, 0, 0.956]]), "rhf")[0]
    scaled = []
    for r in (50.0, 100.0, 200.0):
        both = System(Molecule("mndo", ["F", "H", "F", "H"]), [[0, 0, 0], [0, 0, 0.956], [0, 0, r], [0, 0, r + 0.956]])
        p = np.zeros((16, 16))
        p[:8, :8] = p[8:, 8:] = hf.densities[0]
        scaled.append((both.electronic(p, p) + both.repulsion - 2 * hf.total) * r**3)
    # NDO-EQ-107 for a line: the dipole interaction, and the part of the additive terms of the net charges
    f, h = (parameters("mndo")[0][k] for k in "FH")
    p = 2 * hf.densities[0]
    net = 1 - p[4, 4]
    mu = net * 0.956 - 2 * f.d1 * p[0, 3]
    limit = -HARTREE * BOHR * (2 * mu**2 + (net * (h.rho[0] - f.rho[0])) ** 2)
    print("     R^3 dE for HF with HF:", *(f"{v:.5f}" for v in scaled), f"limit {limit:.5f} eV angstrom^3")
    test("HF with HF at 200 angstrom against the limit for large distance, relative", abs(scaled[2] / limit - 1), 2e-4)
    at_least("the same without the additive terms", abs(scaled[2] / (-HARTREE * BOHR * 2 * mu**2) - 1), 2e-3)
    # 8. RHF as UHF; half-electron energy against the determinant in the same orbitals
    s = System(Molecule("pm3", symbols), x)
    test("UHF from the RHF orbitals of a closed shell (eV)", abs(scf(s, "uhf", [solution.orbitals[0]] * 2).total - solution.total), 1e-8)
    s = System(Molecule("mndo", ["O", "O"], multiplicity=3), [[0, 0, 0], [0, 0, 1.15]])
    he = scf(s, "half-electron", "atoms")
    c = he.orbitals[0]
    na, nb = s.m.occupied
    determinant = s.electronic(c[:, :na] @ c[:, :na].T, c[:, :nb] @ c[:, :nb].T)
    test("half-electron energy of O2 against its determinant (eV)", abs(determinant - he.electronic), 1e-10)
    at_least("the correction itself (eV)", abs(half_electron_correction(s, c[:, nb:na])), 1.0)
    # 9. a constraint: water with equal bonds and a fixed angle
    job = {"method": "am1", "zmatrix": "O; H 1 r; H 1 r 2 100", "free": {"r": 1.0}, "optimize": True}
    out = np.array(run(job)["positions_angstrom"])
    a, b = out[1] - out[0], out[2] - out[0]
    test("constraint kept", abs(np.linalg.norm(a) - np.linalg.norm(b)) + abs(a @ b / (a @ a) - math.cos(math.radians(100))), 1e-9)
    print(f"{len(bad)} failures")
    return bool(bad)


def main(arguments):
    if arguments == ["--check"]:
        return check()
    if len(arguments) != 1 or arguments[0].startswith("-"):
        print(__doc__)
        return 2
    print(json.dumps(run(json.loads(Path(arguments[0]).read_text())), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
