#!/usr/bin/env python3
"""Symbolic and exact verification of the derivations of the system module.

Derivations: docs/derivations/system/nuclear-repulsion.md and
docs/derivations/system/electron-counts.md. Normative results:
docs/formulation/system/molecular-system.md. Plan:
docs/verification/system.md, "Mathematical correctness".

Every check uses exact arithmetic (SymPy symbols and rationals, Python
integers, Gaussian rationals); no floating-point number is used. Each
transformation is checked step by step where the derivation has steps.

GEO-TR-001  From GEO-EQ-101 to GEO-EQ-106, using GEO-EQ-102, GEO-EQ-103,
            GEO-EQ-104 (through GEO-EQ-105).
            Assumptions: e > 0, epsilon_0 > 0, a_0 > 0, R_AB > 0 (GEO-AS-003,
            so that the division is defined); Z_A, Z_B integers (GEO-AS-001).
GEO-TR-002  From GEO-EQ-106 and GEO-EQ-107 to GEO-EQ-109, using GEO-EQ-108.
            Assumptions: R_AB = R_BA > 0 for A != B (GEO-AS-003); a finite
            check for N_nuc = 1, ..., 8 of an identity whose general proof is
            the relabelling argument of the derivation.
GEO-TR-003  From GEO-EQ-153, GEO-EQ-154, GEO-EQ-155, GEO-EQ-157 to
            GEO-EQ-159 and GEO-EQ-160, using GEO-EQ-158.
            Assumptions: N, M symbols (the linear algebra holds for all
            values); M >= 1 (GEO-AS-005) is not needed for uniqueness.
GEO-TR-004  From GEO-EQ-159 and GEO-EQ-160 to GEO-EQ-161, GEO-EQ-162,
            GEO-EQ-163, as the equivalence of GEO-EQ-011 with the existence of
            nonnegative integers (N_alpha, N_beta) satisfying GEO-EQ-153 and
            GEO-EQ-158. Exhaustive over the integers 0 <= N <= 300 and
            1 <= M <= 302 (GEO-AS-005: M >= 1), with the pairs found by
            enumeration of N_alpha = 0, ..., N, not by the formulas.
GEO-TR-005  The sufficiency proof of electron-counts.md ("Sufficiency"),
            checked without GEO-EQ-166; and necessity (GEO-EQ-165), checked
            without GEO-EQ-164. For K = 1, ..., 4 spatial orbitals, the
            occupation-number space of the 2K spin orbitals (p, alpha) and
            (p, beta) is built with integer basis vectors (determinants as
            occupation patterns). In this space the sum over electrons of a
            one-electron operator h is sum_{pq} h_pq a+_p a_q, so S_x, S_y, S_z
            are formed from the one-electron spin matrices (one half of the
            Pauli matrices) acting on the spin label of each spatial orbital,
            and S^2 = S_x^2 + S_y^2 + S_z^2, with exact Gaussian-rational
            entries. GEO-AS-007: the operators act on the spin labels only.
            For every N <= 2K and every M admissible by GEO-EQ-011 with
            N_alpha <= K, the determinant Phi of the derivation (orbitals
            1, ..., N_beta doubly occupied, N_beta + 1, ..., N_alpha singly
            occupied by alpha electrons) satisfies S^2 Phi = S(S + 1) Phi and
            S_z Phi = S Phi exactly. For every inadmissible pair with N <= 2K
            and 1 <= M <= 2K + 2, S^2 - S(S + 1) is nonsingular on the
            N-electron space, so no state of N electrons has total spin S.
            (M - 1 = 2K + 1 exceeds every N <= 2K, so this range contains
            inadmissible pairs of both kinds for every N.)

Usage: python3 tools/symbolic/verify_system.py

Exit status 0 when every check holds, 1 when one fails, and 77 when SymPy is
not installed (registered with CTest as SKIP_RETURN_CODE; CI installs SymPy
and fails a skipped test).
"""

from __future__ import annotations

import itertools
import sys

try:
    import sympy
    from sympy.polys.domains import QQ_I
    from sympy.polys.matrices import DomainMatrix
except ImportError:
    print("SymPy is not installed; the symbolic verification of the system module is skipped")
    sys.exit(77)

FAILURES: list[str] = []
CHECKS = 0


def check(name: str, condition: bool) -> None:
    global CHECKS
    CHECKS += 1
    if not condition:
        FAILURES.append(name)
        print(f"FAIL {name}")


def is_zero(expression) -> bool:
    return sympy.simplify(expression) == 0


# ---------------------------------------------------------------------------
# GEO-TR-001


def verify_tr001() -> None:
    e, epsilon_0, a_0, r_ab = sympy.symbols("e epsilon_0 a_0 R_AB", positive=True)
    z_a, z_b = sympy.symbols("Z_A Z_B", integer=True)
    q_1, q_2, r_bar = sympy.symbols("q_1 q_2 rbar", real=True)

    # GEO-EQ-101.
    u_bar = q_1 * q_2 / (4 * sympy.pi * epsilon_0 * r_bar)
    # GEO-EQ-102 and GEO-EQ-103 substituted.
    substituted = u_bar.subs({q_1: z_a * e, q_2: z_b * e, r_bar: r_ab * a_0})
    # GEO-EQ-104.
    hartree = e**2 / (4 * sympy.pi * epsilon_0 * a_0)
    # GEO-EQ-105, its three forms.
    form_1 = z_a * e * z_b * e / (4 * sympy.pi * epsilon_0 * r_ab * a_0)
    form_2 = (z_a * z_b / r_ab) * (e**2 / (4 * sympy.pi * epsilon_0 * a_0))
    form_3 = (z_a * z_b / r_ab) * hartree
    check("GEO-TR-001: GEO-EQ-101 with GEO-EQ-102, GEO-EQ-103 is the first form of GEO-EQ-105",
          is_zero(substituted - form_1))
    check("GEO-TR-001: first and second forms of GEO-EQ-105", is_zero(form_1 - form_2))
    check("GEO-TR-001: second and third forms of GEO-EQ-105 (GEO-EQ-104)", is_zero(form_2 - form_3))
    # GEO-EQ-106.
    check("GEO-TR-001: GEO-EQ-105 divided by GEO-EQ-104 is GEO-EQ-106",
          is_zero(form_1 / hartree - z_a * z_b / r_ab))


# ---------------------------------------------------------------------------
# GEO-TR-002


def verify_tr002() -> None:
    for n in range(1, 9):
        charges = sympy.symbols(f"Z_1:{n + 1}", integer=True)
        # One positive symbol per unordered pair, so that R_AB = R_BA.
        distance = {}
        for a, b in itertools.combinations(range(n), 2):
            symbol = sympy.Symbol(f"R_{a + 1}_{b + 1}", positive=True)
            distance[(a, b)] = symbol
            distance[(b, a)] = symbol

        def pair_energy(a: int, b: int):
            # GEO-EQ-106.
            return charges[a] * charges[b] / distance[(a, b)]

        # GEO-EQ-108.
        for a, b in itertools.permutations(range(n), 2):
            check(f"GEO-TR-002, N_nuc = {n}: GEO-EQ-108 for ({a + 1}, {b + 1})",
                  is_zero(pair_energy(a, b) - pair_energy(b, a)))
        # GEO-EQ-107, split into B > A and B < A.
        upper = sum((pair_energy(a, b) for a in range(n) for b in range(n) if b > a), sympy.Integer(0))
        lower = sum((pair_energy(a, b) for a in range(n) for b in range(n) if b < a), sympy.Integer(0))
        ordered = sum((pair_energy(a, b) for a in range(n) for b in range(n) if b != a),
                      sympy.Integer(0))
        check(f"GEO-TR-002, N_nuc = {n}: the split of GEO-EQ-107", is_zero(ordered - upper - lower))
        check(f"GEO-TR-002, N_nuc = {n}: the two parts are equal", is_zero(upper - lower))
        # GEO-EQ-109.
        unordered = sum((pair_energy(a, b) for a in range(n - 1) for b in range(a + 1, n)),
                        sympy.Integer(0))
        check(f"GEO-TR-002, N_nuc = {n}: GEO-EQ-107 equals GEO-EQ-109",
              is_zero(sympy.Rational(1, 2) * ordered - unordered))
        if n == 1:
            check("GEO-TR-002, N_nuc = 1: empty sum", unordered == 0)


# ---------------------------------------------------------------------------
# GEO-TR-003


def verify_tr003() -> None:
    n, m = sympy.symbols("N M")
    n_alpha, n_beta = sympy.symbols("N_alpha N_beta")
    # GEO-EQ-155 and GEO-EQ-157, then GEO-EQ-154: 2 M_S = N_alpha - N_beta.
    s_value = (m - 1) / 2
    m_s_value = s_value
    check("GEO-TR-003: GEO-EQ-158 from GEO-EQ-154, GEO-EQ-155, GEO-EQ-157",
          is_zero(2 * m_s_value - (m - 1)))
    # GEO-EQ-153 and GEO-EQ-158 as a linear system.
    equations = [sympy.Eq(n_alpha + n_beta, n), sympy.Eq(n_alpha - n_beta, m - 1)]
    matrix, _ = sympy.linear_eq_to_matrix(equations, [n_alpha, n_beta])
    check("GEO-TR-003: the linear system has a nonzero determinant", matrix.det() != 0)
    solutions = sympy.solve(equations, [n_alpha, n_beta], dict=True)
    check("GEO-TR-003: one solution", len(solutions) == 1)
    solution = solutions[0]
    check("GEO-TR-003: GEO-EQ-159", is_zero(solution[n_alpha] - (n + m - 1) / 2))
    check("GEO-TR-003: GEO-EQ-160", is_zero(solution[n_beta] - (n - m + 1) / 2))


# ---------------------------------------------------------------------------
# GEO-TR-004


def admissible(n: int, m: int) -> bool:
    """GEO-EQ-011."""
    return n >= 0 and m - 1 <= n and (n - (m - 1)) % 2 == 0


def verify_tr004() -> None:
    mismatches = 0
    formula_mismatches = 0
    for n in range(0, 301):
        # GEO-EQ-153: N_alpha = 0, ..., N and N_beta = N - N_alpha; the
        # differences N_alpha - N_beta that occur, with the pair.
        differences = {}
        for n_alpha in range(0, n + 1):
            n_beta = n - n_alpha
            differences[n_alpha - n_beta] = (n_alpha, n_beta)
        for m in range(1, 303):
            pair = differences.get(m - 1)  # GEO-EQ-158
            if (pair is not None) != admissible(n, m):
                mismatches += 1
            if pair is not None:
                n_alpha, n_beta = pair
                # GEO-EQ-159, GEO-EQ-160 (exact integers), GEO-EQ-163.
                if (2 * n_alpha != n + m - 1 or 2 * n_beta != n - m + 1
                        or n_alpha - n_beta != m - 1 or n_alpha < n_beta):
                    formula_mismatches += 1
            # GEO-EQ-161 and GEO-EQ-162 separately.
            integral = (n + m - 1) % 2 == 0
            if integral != ((n - (m - 1)) % 2 == 0):
                mismatches += 1
            if integral:
                nonnegative = (n + m - 1) // 2 >= 0 and (n - m + 1) // 2 >= 0
                if nonnegative != (0 <= m - 1 <= n):
                    mismatches += 1
    check("GEO-TR-004: GEO-EQ-011 holds exactly when a pair exists (0 <= N <= 300, 1 <= M <= 302)",
          mismatches == 0)
    check("GEO-TR-004: the pair found agrees with GEO-EQ-159, GEO-EQ-160, GEO-EQ-163",
          formula_mismatches == 0)


# ---------------------------------------------------------------------------
# GEO-TR-005

HALF = QQ_I.convert(sympy.Rational(1, 2))
HALF_I = QQ_I.convert(sympy.I / 2)
ONE = QQ_I.one
ZERO = QQ_I.zero

# One-electron spin matrices, one half of the Pauli matrices, indexed by the
# spin labels 0 (alpha) and 1 (beta).
SPIN_X = [[ZERO, HALF], [HALF, ZERO]]
SPIN_Y = [[ZERO, -HALF_I], [HALF_I, ZERO]]
SPIN_Z = [[HALF, ZERO], [ZERO, -HALF]]


def spin_orbital(p: int, spin: int) -> int:
    """The index of spin orbital (p, spin); spatial orbitals from 0."""
    return 2 * p + spin


def excitation(occupation: int, create: int, annihilate: int):
    """a+_create a_annihilate applied to the determinant with the given
    occupation pattern: (sign, new pattern), or None for zero. The sign is
    (-1) to the number of occupied spin orbitals before the index, for each
    operator, applied right to left."""
    if not occupation >> annihilate & 1:
        return None
    sign = -1 if bin(occupation & ((1 << annihilate) - 1)).count("1") % 2 else 1
    occupation &= ~(1 << annihilate)
    if occupation >> create & 1:
        return None
    if bin(occupation & ((1 << create) - 1)).count("1") % 2:
        sign = -sign
    return sign, occupation | (1 << create)


def spin_operator(matrix, basis: list[int], index: dict[int, int], k: int) -> DomainMatrix:
    """sum_p sum_{s, t} matrix[s][t] a+_{p s} a_{p t} on the N-electron space,
    in the sparse format of DomainMatrix: the operators have few nonzero
    entries, and the products are much faster than in the dense format with
    the same exact arithmetic."""
    size = len(basis)
    rows = [[ZERO] * size for _ in range(size)]
    for column, occupation in enumerate(basis):
        for p in range(k):
            for s in range(2):
                for t in range(2):
                    if matrix[s][t] == ZERO:
                        continue
                    result = excitation(occupation, spin_orbital(p, s), spin_orbital(p, t))
                    if result is None:
                        continue
                    sign, target = result
                    value = matrix[s][t] if sign > 0 else -matrix[s][t]
                    rows[index[target]][column] += value
    return DomainMatrix(rows, (size, size), QQ_I).to_sparse()


def verify_tr005() -> None:
    for k in range(1, 5):
        spin_orbitals = 2 * k
        for n in range(0, spin_orbitals + 1):
            basis = [occupation for occupation in range(1 << spin_orbitals)
                     if bin(occupation).count("1") == n]
            index = {occupation: position for position, occupation in enumerate(basis)}
            size = len(basis)
            s_x = spin_operator(SPIN_X, basis, index, k)
            s_y = spin_operator(SPIN_Y, basis, index, k)
            s_z = spin_operator(SPIN_Z, basis, index, k)
            s_squared = s_x * s_x + s_y * s_y + s_z * s_z
            identity = DomainMatrix.eye(size, QQ_I).to_sparse()
            # The operators commute (GEO-AS-007), a consistency check of the
            # construction.
            check(f"GEO-TR-005, K = {k}, N = {n}: S^2 and S_z commute",
                  (s_squared * s_z - s_z * s_squared).is_zero_matrix)
            for m in range(1, spin_orbitals + 3):
                spin = sympy.Rational(m - 1, 2)
                eigenvalue = QQ_I.convert(spin * (spin + 1))
                shifted = s_squared - identity * eigenvalue
                if admissible(n, m):
                    n_alpha = (n + m - 1) // 2
                    n_beta = (n - m + 1) // 2
                    if n_alpha > k:
                        continue
                    occupation = 0
                    for p in range(n_alpha):
                        occupation |= 1 << spin_orbital(p, 0)
                    for p in range(n_beta):
                        occupation |= 1 << spin_orbital(p, 1)
                    vector = DomainMatrix([[ONE if position == index[occupation] else ZERO]
                                           for position in range(size)], (size, 1), QQ_I).to_sparse()
                    check(f"GEO-TR-005, K = {k}, N = {n}, M = {m}: S^2 Phi = S(S + 1) Phi",
                          (shifted * vector).is_zero_matrix)
                    check(f"GEO-TR-005, K = {k}, N = {n}, M = {m}: S_z Phi = S Phi",
                          ((s_z - identity * QQ_I.convert(spin)) * vector).is_zero_matrix)
                else:
                    check(f"GEO-TR-005, K = {k}, N = {n}, M = {m}: S(S + 1) is not an eigenvalue",
                          shifted.rank() == size)


def main() -> int:
    verify_tr001()
    verify_tr002()
    verify_tr003()
    verify_tr004()
    verify_tr005()
    print(f"{CHECKS} checks, {len(FAILURES)} failures")
    return 0 if not FAILURES and CHECKS > 0 else 1


if __name__ == "__main__":
    sys.exit(main())
