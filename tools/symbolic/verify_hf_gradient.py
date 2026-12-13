#!/usr/bin/env python3
"""Symbolic and exact verification of the Hartree-Fock gradient derivation.

Derivation: docs/derivations/gradients/hartree-fock-gradients.md. Normative
results: GRD-EQ-002 to GRD-EQ-004 of
docs/formulation/gradients/hartree-fock-gradients.md. Plan:
docs/verification/gradients.md, "Mathematical correctness".

Every check uses exact arithmetic (SymPy symbols and rationals); no
floating-point number enters them, and each identity is checked by
simplifying the difference of its two sides to exactly zero.

Assumptions, as in the derivation ("Symbolic verification"): real symmetric
matrices (one-electron matrix h, Fock matrices); repulsion integrals with the
real eight-fold permutation symmetry of ERI-EQ-005 and otherwise symbolic;
occupations zero or one, with nested ROHF occupations (closed, open,
virtual); positive overlap eigenvalues, the retained ones distinct from the
dropped ones. In SymPy the matrix entries and integrals are real symbols;
the overlap family below is rational with an exact eigendecomposition.

GRD-TR-001  From GRD-EQ-101 to GRD-EQ-102. For K = 3 AOs with symbolic h and
            repulsion integrals and symbolic coefficient matrices C^sigma
            (RHF: one occupied orbital shared by both spins; UHF: two alpha
            and one beta occupied orbital, independent; ROHF: a common C with
            alpha occupying two columns and beta the first), the derivative
            d/dt E(C + t dC) at t = 0 of the energy GRD-EQ-101 (with
            P^sigma = C^sigma n^sigma C^sigma^T) equals
            2 sum_sigma Tr(dC^sigma^T F^sigma C^sigma n^sigma) with
            F^sigma = h + J[P] - K[P^sigma] (UHF-EQ-001).
GRD-TR-002  From GRD-EQ-106 to GRD-EQ-107. For symbolic symmetric MO Fock
            matrices of order four and the occupation patterns of RHF/UHF
            (two occupied) and ROHF (one closed, two open, one virtual):
            (1/2)(F n + n F) - n F n equals the matrix with entries
            (1/2)(n_p - n_q)^2 F_pq; for ROHF the sum over spins of each
            unequal-class block is F^beta (closed-open), F^alpha + F^beta
            (closed-virtual) and F^alpha (open-virtual), the combinations of
            ROH-EQ-101.
GRD-TR-003  GRD-EQ-108. For the rational overlap family
            S(lam) = R(lam) diag(s_1(lam), s_2(lam), s_3(lam)) R(lam)^T with a
            Cayley rotation R(lam) and rational eigenvalue functions, the
            eigenvectors u_j(lam) are the columns of R(lam), and for every
            retained j and dropped j' (s_j > s_j'):
            u_j'^T du_j/dlam = (u_j'^T S'(lam) u_j) / (s_j - s_j').
GRD-TR-004  The whole gradient on closed-form models, GRD-EQ-108 -> GRD-EQ-109
            -> GRD-EQ-004 and GRD-EQ-005. Three AOs whose overlap, core and
            repulsion entries are rational functions of one nuclear parameter
            lam, with a parity (AO 2 odd, AOs 0 and 1 even) respected by every
            entry. S(lam) = s_d u_d u_d^T + s_r u_r u_r^T + s_o e_2 e_2^T, the
            even eigenvectors u_d, u_r rotating with lam (Cayley rotation) and
            s_j = q_j(lam)^2 with rational q_j; u_d is dropped (s_d below the
            cutoff, s_r and s_o above it). By parity the determinant is known
            in closed form and exactly stationary in the retained space:
            paired model (RHF, two electrons in u_r / q_r) and spin-polarized
            model (three electrons, alpha in u_r / q_r and e_2 / q_o, beta in
            u_r / q_r; a stationary UHF and ROHF determinant). Checked exactly
            as rational-function identities in lam: the model (eigenpairs,
            normalization, retained-space stationarity X^T (F P S - S P F) X
            = 0 per spin); GRD-EQ-108 for both retained eigenvectors; the
            frame-derivative term of GRD-EQ-103 split into the in-span part
            -Tr(Omega S') and the complement part; GRD-EQ-109, left side from
            the derivative of the canonical frame X(lam), equal to the
            GRD-EQ-004 form; and d E / d lam of the closed-form energy
            GRD-EQ-101 equal to GRD-EQ-005 evaluated with h', S' and the
            repulsion derivatives. The complement term is nonzero in both
            models, and in the spin-polarized model replacing F^beta P^beta by
            F^alpha P^alpha changes it.

Usage: python3 tools/symbolic/verify_hf_gradient.py

Exit status 0 when every check holds, 1 when one fails, and 77 when SymPy is
not installed (registered with CTest as SKIP_RETURN_CODE).
"""

from __future__ import annotations

import itertools
import sys
import time

try:
    import sympy
except ImportError:
    print("SymPy is not installed; the verification of the Hartree-Fock gradient is skipped")
    sys.exit(77)

failures = 0
checks = 0


def check(condition, message):
    global failures, checks
    checks += 1
    if not condition:
        failures += 1
        print("FAILED:", message)


def zero(expression):
    return sympy.expand(expression) == 0


def symmetric_matrix(name, n):
    m = sympy.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            m[i, j] = m[j, i] = sympy.Symbol(f"{name}_{i}{j}", real=True)
    return m


def repulsion_integrals(k):
    """Symbolic (mu nu|la ka) with the real eight-fold symmetry."""
    table = {}
    for index in itertools.product(range(k), repeat=4):
        m, n, l, s = index
        a, b = tuple(sorted((m, n))), tuple(sorted((l, s)))
        key = tuple(sorted((a, b)))
        table[index] = sympy.Symbol("g_" + "".join(map(str, key[0] + key[1])), real=True)
    return table


def energy(h, g, densities):
    """GRD-EQ-101 without the nuclear repulsion."""
    k = h.shape[0]
    p = densities[0] + densities[1]
    one = sum(p[m, n] * h[m, n] for m in range(k) for n in range(k))
    two = 0
    for m, n, l, s in itertools.product(range(k), repeat=4):
        exchange = sum(d[m, l] * d[n, s] for d in densities)
        two += g[m, n, l, s] * (p[m, n] * p[l, s] - exchange)
    return one + two / 2


def fock(h, g, densities, sigma):
    """UHF-EQ-001: F^sigma = h + J[P] - K[P^sigma]."""
    k = h.shape[0]
    p = densities[0] + densities[1]
    f = sympy.zeros(k, k)
    for m, n in itertools.product(range(k), repeat=2):
        f[m, n] = h[m, n] + sum(p[l, s] * g[m, n, l, s] - densities[sigma][l, s] * g[m, l, n, s]
                                for l in range(k) for s in range(k))
    return f


def first_variation():
    """GRD-TR-001."""
    k = 3
    h = symmetric_matrix("h", k)
    g = repulsion_integrals(k)
    t = sympy.Symbol("t", real=True)

    def coefficients(name, columns):
        return sympy.Matrix(k, columns, lambda i, j: sympy.Symbol(f"{name}_{i}{j}", real=True))

    patterns = {
        "RHF": ("shared", 1, (1, 1)),
        "UHF": ("independent", None, (2, 1)),
        "ROHF": ("shared", 2, (2, 1)),
    }
    for name, (kind, columns, (n_alpha, n_beta)) in patterns.items():
        if kind == "shared":
            c = coefficients("c", columns)
            dc = coefficients("d", columns)
            blocks = [(c, dc, n_alpha), (c, dc, n_beta)]
        else:
            ca, cb = coefficients("a", n_alpha), coefficients("b", n_beta)
            da, db = coefficients("x", n_alpha), coefficients("y", n_beta)
            blocks = [(ca, da, n_alpha), (cb, db, n_beta)]

        def densities(shift):
            result = []
            for c, dc, n in blocks:
                moved = c + shift * dc
                occupied = moved[:, :n]
                result.append(occupied * occupied.T)
            return result

        e = energy(h, g, densities(t))
        derivative = sympy.diff(e, t).subs(t, 0)
        d0 = densities(0)
        expected = 0
        for sigma, (c, dc, n) in enumerate(blocks):
            f = fock(h, g, d0, sigma)
            occupation = sympy.diag(*([1] * n + [0] * (c.shape[1] - n)))
            expected += 2 * (dc.T * f * c * occupation).trace()
        check(zero(derivative - expected), f"GRD-TR-001 {name}: first variation")


def energy_weighted_forms():
    """GRD-TR-002."""
    n = 4
    patterns = {"RHF/UHF": [(1, 1, 0, 0)], "ROHF": [(1, 1, 1, 0), (1, 0, 0, 0)]}
    for name, occupations in patterns.items():
        focks = [symmetric_matrix(f"F{sigma}", n) for sigma in range(len(occupations))]
        for f, occ in zip(focks, occupations):
            nn = sympy.diag(*occ)
            left = (f * nn + nn * f) / 2 - nn * f * nn
            right = sympy.Matrix(n, n, lambda p, q: sympy.Rational(1, 2) * (occ[p] - occ[q]) ** 2 * f[p, q])
            check(all(zero(x) for x in left - right), f"GRD-TR-002 {name}: (Fn+nF)/2 - nFn")
        if name == "ROHF":
            # ROHF uses one spatial frame: the same index labels both spins.
            fa = symmetric_matrix("Fa", n)
            fb = symmetric_matrix("Fb", n)
            classes = {0: "closed", 1: "open", 2: "open", 3: "virtual"}
            expected = {("closed", "open"): fb, ("closed", "virtual"): fa + fb, ("open", "virtual"): fa}
            for p, q in itertools.product(range(n), repeat=2):
                cp, cq = classes[p], classes[q]
                if (cp, cq) not in expected:
                    continue
                total = sum(sympy.Rational(1, 2) * (occ[p] - occ[q]) ** 2 * f[p, q]
                            for f, occ in zip((fa, fb), occupations))
                check(zero(2 * total - expected[cp, cq][p, q]),
                      f"GRD-TR-002 ROHF: block {cp}-{cq} is the ROH-EQ-101 combination")


def eigenvector_rotation():
    """GRD-TR-003."""
    lam = sympy.Symbol("lam", real=True)
    t = lam / 3
    c, s = (1 - t ** 2) / (1 + t ** 2), 2 * t / (1 + t ** 2)
    # Rotation in the (0,1) plane followed by one in the (1,2) plane.
    r1 = sympy.Matrix([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    u = (2 * lam + 1) / 5
    cu, su = (1 - u ** 2) / (1 + u ** 2), 2 * u / (1 + u ** 2)
    r2 = sympy.Matrix([[1, 0, 0], [0, cu, -su], [0, su, cu]])
    rotation = sympy.simplify(r1 * r2)
    spectrum = [sympy.Rational(1, 1000) + lam ** 2 / 100, 1 + lam / 7, 2 + lam ** 2 / 5]
    overlap = rotation * sympy.diag(*spectrum) * rotation.T
    derivative = sympy.diff(overlap, lam)
    dropped, retained = [0], [1, 2]
    for point in (sympy.Rational(0), sympy.Rational(1, 2), sympy.Rational(-3, 4)):
        for j in retained:
            for jp in dropped:
                uj = rotation[:, j]
                ujp = rotation[:, jp]
                left = (ujp.T * sympy.diff(uj, lam))[0]
                right = (ujp.T * derivative * uj)[0] / (spectrum[j] - spectrum[jp])
                check(sympy.simplify((left - right).subs(lam, point)) == 0,
                      f"GRD-TR-003 at lam={point}: retained {j}, dropped {jp}")
    # And as an identity in lam (rational functions).
    for j in retained:
        uj = rotation[:, j]
        ujp = rotation[:, 0]
        left = (ujp.T * sympy.diff(uj, lam))[0]
        right = (ujp.T * derivative * uj)[0] / (spectrum[j] - spectrum[0])
        check(sympy.simplify(sympy.together(left - right)) == 0, f"GRD-TR-003 identity in lam, retained {j}")


def closed_form_models():
    """GRD-TR-004. Every quantity is an element of the field Q(lam) of
    rational functions (sympy.field), so that each identity is decided by
    exact rational-function arithmetic; matrices are lists of rows."""
    field, lam = sympy.field("lam", sympy.QQ)
    k = 3
    one, zero = field(1), field(0)
    rational = sympy.Rational

    def matrix(rows):
        return [[field(x) if not hasattr(x, "numer") else x for x in row] for row in rows]

    def mul(a, b):
        return [[sum((a[i][l] * b[l][j] for l in range(len(b))), zero) for j in range(len(b[0]))]
                for i in range(len(a))]

    def add(*terms):
        return [[sum((t[i][j] for t in terms), zero) for j in range(len(terms[0][0]))]
                for i in range(len(terms[0]))]

    def scale(x, a):
        return [[x * v for v in row] for row in a]

    def transpose(a):
        return [list(row) for row in zip(*a)]

    def outer(u, v):
        return [[x * y for y in v] for x in u]

    def column(u):
        return [[x] for x in u]

    def dot(u, a, v):
        return sum((u[i] * a[i][j] * v[j] for i in range(len(u)) for j in range(len(v))), zero)

    def trace(a):
        return sum((a[i][i] for i in range(len(a))), zero)

    def derivative(a):
        return [[v.diff(lam) for v in row] for row in a]

    def is_zero(a):
        return all(v == 0 for row in a for v in row)

    def at(x, point):
        return x.as_expr().subs(field.symbols[0], point)

    # Even eigenvectors: a Cayley rotation in the plane of AOs 0 and 1.
    t = (lam + 1) / 3
    c, s = (1 - t ** 2) / (1 + t ** 2), 2 * t / (1 + t ** 2)
    u_d, u_r, e_2 = [c, s, zero], [-s, c, zero], [zero, zero, one]
    q_d = field(rational(1, 8)) + lam ** 2 / 16
    q_r = 1 + lam / 5
    q_o = field(rational(3, 4)) + lam ** 2 / 8
    s_d, s_r, s_o = q_d ** 2, q_r ** 2, q_o ** 2
    cutoff = rational(1, 20)
    overlap = add(scale(s_d, outer(u_d, u_d)), scale(s_r, outer(u_r, u_r)), scale(s_o, outer(e_2, e_2)))
    retained = [(u_r, s_r), (e_2, s_o)]
    # Core matrix and nuclear repulsion: rational polynomials; h_02 = h_12 = 0.
    h = matrix([[-2 + lam / 3, rational(1, 2) - lam / 7, 0],
                [rational(1, 2) - lam / 7, -1 + lam ** 2 / 5, 0],
                [0, 0, rational(-3, 2) + lam / 4]])
    nuclear = 3 / (2 + lam ** 2)
    # Repulsion integrals with the real eight-fold symmetry and the parity:
    # zero when index 2 occurs an odd number of times.
    g = {}
    for index in itertools.product(range(k), repeat=4):
        m, n, l, r = index
        if index.count(2) % 2:
            g[index] = zero
            continue
        a, b = tuple(sorted((m, n))), tuple(sorted((l, r)))
        key = tuple(sorted((a, b)))
        weight = 1 + key[0][0] + 2 * key[0][1] + 3 * key[1][0] + 5 * key[1][1]
        g[index] = field(rational(weight, 7)) + rational(weight % 3 + 1, 11) * lam + \
            rational(1, 13 + weight) * lam ** 2
    quartets = list(itertools.product(range(k), repeat=4))

    def fock_matrix(densities, sigma):
        """UHF-EQ-001: F^sigma = h + J[P] - K[P^sigma]."""
        p = add(densities[0], densities[1])
        return [[h[m][n] + sum((p[l][r] * g[m, n, l, r] - densities[sigma][l][r] * g[m, l, n, r]
                                for l in range(k) for r in range(k)), zero) for n in range(k)] for m in range(k)]

    def electronic_energy(densities):
        """GRD-EQ-101 without the nuclear repulsion."""
        p = add(densities[0], densities[1])
        first = sum((p[m][n] * h[m][n] for m in range(k) for n in range(k)), zero)
        second = sum((g[m, n, l, r] * (p[m][n] * p[l][r] - sum((q[m][l] * q[n][r] for q in densities), zero))
                      for m, n, l, r in quartets), zero)
        return first + second / 2

    frame = transpose([[x / q_r for x in u_r], [x / q_o for x in e_2]])
    for point in (0, rational(1, 2), rational(-3, 4)):
        check(at(s_d, point) < cutoff < min(at(s_r, point), at(s_o, point)),
              f"GRD-TR-004 model: u_d dropped, u_r and e_2 retained at lam={point}")
    for vector, value in [(u_d, s_d)] + retained:
        check(is_zero(add(mul(overlap, column(vector)), scale(-value, column(vector)))),
              "GRD-TR-004 model: eigenpair")
        check(sum((x * x for x in vector), zero) == 1, "GRD-TR-004 model: unit eigenvector")
    check(is_zero(add(mul(mul(transpose(frame), overlap), frame), scale(field(-1), [[one, zero], [zero, one]]))),
          "GRD-TR-004 model: X^T S X = I")

    occupied = [x / q_r for x in u_r], [x / q_o for x in e_2]
    models = {
        "paired": [[occupied[0]], [occupied[0]]],
        "spin-polarized": [[occupied[0], occupied[1]], [occupied[0]]],
    }
    s_prime, h_prime = derivative(overlap), derivative(h)
    g_prime = {index: value.diff(lam) for index, value in g.items()}
    frame_prime = derivative(frame)
    dropped_part = mul(outer(u_d, u_d), frame_prime)
    for name, orbitals in models.items():
        densities = [add(*[outer(o, o) for o in spin]) for spin in orbitals]
        focks = [fock_matrix(densities, sigma) for sigma in range(2)]
        for sigma in range(2):
            commutator = add(mul(mul(focks[sigma], densities[sigma]), overlap),
                             scale(field(-1), mul(mul(overlap, densities[sigma]), focks[sigma])))
            check(is_zero(mul(mul(transpose(frame), commutator), frame)),
                  f"GRD-TR-004 {name}: retained-space stationarity of spin {sigma}")
        exact = (nuclear + electronic_energy(densities)).diff(lam)

        # The terms of GRD-EQ-005 with the derivative matrices of the model
        # (S^(A iota), h^(A iota) and the repulsion derivatives for lam).
        p_total = add(densities[0], densities[1])
        g_nuc = nuclear.diff(lam)
        g_one = sum((p_total[m][n] * h_prime[m][n] for m in range(k) for n in range(k)), zero)
        g_two = sum((g_prime[m, n, l, r] * (p_total[m][n] * p_total[l][r] -
                                            sum((q[m][l] * q[n][r] for q in densities), zero))
                     for m, n, l, r in quartets), zero) / 2
        omega = add(*[mul(mul(densities[sigma], focks[sigma]), densities[sigma]) for sigma in range(2)])
        g_ovl = -sum((omega[m][n] * s_prime[m][n] for m in range(k) for n in range(k)), zero)
        spin_products = [mul(focks[sigma], densities[sigma]) for sigma in range(2)]

        def complement(products):
            return 2 * sum((dot(u_d, s_prime, vector) * dot(u_d, product, vector) / (value - s_d)
                            for product in products for vector, value in retained), zero)

        g_trunc = complement(spin_products)

        # GRD-EQ-108 for both retained eigenvectors.
        for vector, value in retained:
            d_vector = [x.diff(lam) for x in vector]
            check(sum((a * b for a, b in zip(u_d, d_vector)), zero) - dot(u_d, s_prime, vector) / (value - s_d) == 0,
                  f"GRD-TR-004 {name}: GRD-EQ-108")
        # GRD-EQ-103: the frame-derivative term 2 sum_sigma Tr((X' Ct)^T F C n)
        # with Ct = I (the occupied orbitals are frame columns), split by
        # GRD-EQ-104 into the in-span part and the complement part.
        occupations = [[[one, zero], [zero, one if len(spin) == 2 else zero]] for spin in orbitals]

        def frame_trace(left):
            return 2 * sum((trace(mul(mul(mul(transpose(left), focks[sigma]), frame), occupations[sigma]))
                            for sigma in range(2)), zero)

        frame_term = frame_trace(frame_prime)
        complement_left = frame_trace(dropped_part)
        check(frame_term - complement_left - g_ovl == 0,
              f"GRD-TR-004 {name}: in-span part of the frame derivative is -Tr(Omega S') (GRD-EQ-106, GRD-EQ-107)")
        check(complement_left - g_trunc == 0, f"GRD-TR-004 {name}: GRD-EQ-109 left side equals the GRD-EQ-004 form")
        # The whole gradient GRD-EQ-005 against the derivative of the energy.
        check(exact - (g_nuc + g_one + g_two + g_ovl + g_trunc) == 0, f"GRD-TR-004 {name}: d E / d lam equals GRD-EQ-005")
        check(g_trunc != 0 and at(g_trunc, 0) != 0, f"GRD-TR-004 {name}: the complement term is nonzero")
        check(exact - (g_nuc + g_one + g_two + g_ovl) != 0,
              f"GRD-TR-004 {name}: the gradient without the complement term differs")
        if name == "spin-polarized":
            wrong = complement([spin_products[0], spin_products[0]])
            check(wrong - g_trunc != 0, "GRD-TR-004 spin-polarized: the spin-resolved sum of GRD-EQ-004 is needed")


def main():
    start = time.monotonic()
    first_variation()
    energy_weighted_forms()
    eigenvector_rotation()
    closed_form_models()
    print(f"{checks} checks, {failures} failed, {time.monotonic() - start:.1f} s")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
