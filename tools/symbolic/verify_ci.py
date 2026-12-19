#!/usr/bin/env python3
"""Exact verification of the M7 derivation, docs/derivations/ci/ci.md.

Part A of milestone M7 (docs/verification/ci.md, "Mathematical checks"): every
transformation of the plan except the angular-momentum ones (CI-TR-007 to
CI-TR-010, part E). Integrals are independent symbols represented as exact
linear forms (one coefficient per unique real integral, so the real
eightfold equalities of CI-EQ-108 are imposed) or SymPy symbols; all other
numbers are rationals. Differences are required to vanish exactly.
Exhaustive finite enumerations are labelled as such and prove the stated
finite cases only, not the general case.

DET-TR-001  DET-EQ-101 -> DET-EQ-104. Exhaustive: every string of up to
            eight orbitals and every replacement; the operator product
            reordered by permutation parity against the interval count;
            beta replacements on full determinants of up to four orbitals
            per spin take no sign from the alpha string.
DET-TR-002  Spin-orbital Hamiltonian -> DET-EQ-102 -> DET-EQ-105, real
            orbitals (eightfold integral equalities). Operator matrices on
            the Fock space of three orbitals and on sectors of four orbitals,
            entry by entry; the normal-ordered same-spin line separately.
DET-TR-003  DET-EQ-103 and DET-EQ-106 against the operator matrices of
            DET-TR-002, including signs. Sub-check DET-EQ-107 in the sectors
            of four orbitals with Abelian label codes on the orbitals: the
            determinant label is the exclusive or of its occupied codes
            (doubly occupied orbitals cancel, every character agrees), and
            with the integrals of a nonsymmetric label product set to zero
            every element between different labels vanishes, while elements
            between different determinants of equal label do not.
SPN-TR-001  SPN-EQ-101: S_x^2 + S_y^2 + S_z^2 (complex rational ladder
            operators) against the string form, in every projection sector
            of up to five orbitals; also S_- S_+ + S_z (S_z + 1).
SPN-TR-002  SPN-EQ-103 and SPN-EQ-105: exhaustive multiplet counts for up
            to eight open shells (ten with --long); exact projector
            idempotence, symmetry and rank for up to six open shells; the
            stage factors on exact eigenvectors and the stage bound.
SPN-TR-003  SPN-EQ-106: the coefficient relation on exact spin eigenvectors
            of zero projection (up to four orbitals) and on the exact
            eigenvectors of a rational two-orbital Hamiltonian.
CI-TR-001   CI-EQ-101: full-space operator restricted to filled inactive
            orbitals against the folded active operator.
CI-TR-002   CI-EQ-102: class number operators under exact rational
            orthogonal (Cayley) rotations; CI-EQ-103 by enumeration.
CI-TR-003   CI-EQ-104: energy derivative of a rotated ROHF determinant
            against the Fock combinations; CI-EQ-105: spin-adapted singles
            blocks against determinant blocks.
CI-TR-004   CI-EQ-106 for two orbitals; CI-EQ-107: characteristic
            polynomial of the CISD block reached from the reference for one
            to three noninteracting copies; full CI of two copies is a
            Kronecker sum.
CI-TR-005   CI-EQ-109: spin content of the sector L = 0 for one to six open
            orbitals and every projection; CI-EQ-110: the sector L = 1 at
            M_S = S_ref equals the rank-one determinants plus the sets (a)
            and (b), with the stated size, for every (n_C, k, n_V) with
            entries up to three; RHF sectors equal rank truncation.
CI-TR-006   CI-EQ-111: exact commuting pairs with repeated values of O and
            distinct energies inside them; grouped Rayleigh-Ritz energies
            exact for several bases, the diagonal after the O rotation alone
            not.
DAV-TR-001  DAV-EQ-101 as a polynomial identity in the weights; DAV-EQ-103
            as the exact average of DET-EQ-106 over spin assignments.

Assumptions: real orbitals (CI-AS-001), so (pq|rs) has the eightfold
equalities and h is symmetric; positive orbital counts; spin quantum numbers
with |M_S| <= S and S - M_S integral.
"""

import sys
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial

try:
    import sympy
except ImportError:
    raise SystemExit(77)

LONG = '--long' in sys.argv[1:]


class Failure(Exception):
    pass


def require(ok, message):
    if not ok:
        raise Failure(message)


# --- Fock space -------------------------------------------------------------
# Spin orbital (p, sigma) has number p + n*sigma: alpha first (DET-EQ-101).

def act(bits, operators):
    """Operators written left to right; the right one acts first."""
    sign = 1
    for create, orbital in reversed(operators):
        bit = 1 << orbital
        if bool(bits & bit) == create:
            return None
        if bin(bits & (bit - 1)).count('1') % 2:
            sign = -sign
        bits ^= bit
    return bits, sign


def sector(n, n_alpha, n_beta):
    out = []
    for a in combinations(range(n), n_alpha):
        for b in combinations(range(n), n_beta):
            bits = 0
            for p in a:
                bits |= 1 << p
            for p in b:
                bits |= 1 << (n + p)
            out.append(bits)
    return out


def occupation(bits, n):
    return [((bits >> p) & 1, (bits >> (n + p)) & 1) for p in range(n)]


# --- Linear forms in the unique real integrals ------------------------------

def h_key(p, q):
    return ('h', max(p, q), min(p, q))


def g_key(p, q, r, s):
    a, b = max(p, q), min(p, q)
    c, d = max(r, s), min(r, s)
    if (a, b) < (c, d):
        a, b, c, d = c, d, a, b
    return ('g', a, b, c, d)


def lf(key=None, value=1):
    return {} if key is None else {key: Fraction(value)}


def lf_add(target, form, scale=1):
    for key, value in form.items():
        new = target.get(key, 0) + scale * value
        if new:
            target[key] = new
        else:
            target.pop(key, None)
    return target


def apply_terms(bits, terms, out=None):
    """Sum of (form, operators) terms applied to |bits>; out: bits -> form."""
    out = {} if out is None else out
    for form, operators in terms:
        result = act(bits, operators)
        if result:
            lf_add(out.setdefault(result[0], {}), form, result[1])
    return {k: v for k, v in out.items() if v}


def matrix_of(terms, basis):
    return {d: apply_terms(d, terms) for d in basis}


def same_matrix(first, second, name):
    for d in first:
        a = {k: v for k, v in first[d].items() if v}
        b = {k: v for k, v in second[d].items() if v}
        require(a == b, name)


def E(p, q, sigma, n):
    return [(True, p + n * sigma), (False, q + n * sigma)]


def spin_orbital_hamiltonian(n):
    """sum h_PQ a+_P a_Q + 1/4 sum <PQ||RS> a+_P a+_Q a_S a_R."""
    terms = []
    for sigma in (0, 1):
        for p, q in product(range(n), repeat=2):
            terms.append((lf(h_key(p, q)), E(p, q, sigma, n)))
    orbitals = [(p, s) for s in (0, 1) for p in range(n)]
    for P, Q, R, S in product(orbitals, repeat=4):
        form = {}
        # <PQ|RS> = delta(sP,sR) delta(sQ,sS) (pr|qs).
        if P[1] == R[1] and Q[1] == S[1]:
            lf_add(form, lf(g_key(P[0], R[0], Q[0], S[0])), Fraction(1, 4))
        if P[1] == S[1] and Q[1] == R[1]:
            lf_add(form, lf(g_key(P[0], S[0], Q[0], R[0])), Fraction(-1, 4))
        if form:
            ops = [(True, P[0] + n * P[1]), (True, Q[0] + n * Q[1]),
                   (False, S[0] + n * S[1]), (False, R[0] + n * R[1])]
            terms.append((form, ops))
    return terms


def spin_free_hamiltonian(n):
    """DET-EQ-102."""
    terms = []
    for sigma in (0, 1):
        for p, q in product(range(n), repeat=2):
            terms.append((lf(h_key(p, q)), E(p, q, sigma, n)))
    for p, q, r, s in product(range(n), repeat=4):
        for sigma, tau in product((0, 1), repeat=2):
            terms.append((lf(g_key(p, q, r, s), Fraction(1, 2)), E(p, q, sigma, n) + E(r, s, tau, n)))
        if q == r:
            for sigma in (0, 1):
                terms.append((lf(g_key(p, q, r, s), Fraction(-1, 2)), E(p, s, sigma, n)))
    return terms


def h_effective(p, q, n):
    form = lf(h_key(p, q))
    for r in range(n):
        lf_add(form, lf(g_key(p, r, r, q)), Fraction(-1, 2))
    return form


def split_hamiltonian(n, normal_ordered):
    """DET-EQ-105, first line, or with the normal-ordered same-spin line."""
    terms = []
    for sigma in (0, 1):
        if normal_ordered:
            for p, q in product(range(n), repeat=2):
                terms.append((lf(h_key(p, q)), E(p, q, sigma, n)))
            for p, r in combinations(range(n), 2):
                for q, s in combinations(range(n), 2):
                    form = lf_add(lf(g_key(p, q, r, s)), lf(g_key(p, s, r, q)), -1)
                    if form:
                        terms.append((form, [(True, p + n * sigma), (True, r + n * sigma),
                                             (False, s + n * sigma), (False, q + n * sigma)]))
        else:
            for p, q in product(range(n), repeat=2):
                terms.append((h_effective(p, q, n), E(p, q, sigma, n)))
            for p, q, r, s in product(range(n), repeat=4):
                terms.append((lf(g_key(p, q, r, s), Fraction(1, 2)), E(p, q, sigma, n) + E(r, s, sigma, n)))
    for p, q, r, s in product(range(n), repeat=4):
        terms.append((lf(g_key(p, q, r, s)), E(p, q, 0, n) + E(r, s, 1, n)))
    return terms


# --- DET-TR-001 ---------------------------------------------------------------

def parity(sequence):
    """Sign of the permutation that sorts a sequence of distinct items."""
    order = sorted(range(len(sequence)), key=lambda i: sequence[i])
    seen = [False] * len(order)
    sign = 1
    for start in range(len(order)):
        length = 0
        i = start
        while not seen[i]:
            seen[i] = True
            i = order[i]
            length += 1
        if length and length % 2 == 0:
            sign = -sign
    return sign


def det_tr_001():
    checked = 0
    for n in range(1, 9):
        for size in range(1, n + 1):
            for string in combinations(range(n), size):
                for q in string:
                    for p in range(n):
                        if p in string:
                            continue
                        # a+_p a_q a+_{j1} ... a+_{jN}|vac>: a_q meets a+_q after
                        # passing the creators before it, then a+_p stands in
                        # front of the remaining creators, which are reordered.
                        position = string.index(q)
                        rest = [j for j in string if j != q]
                        sign = (-1) ** position * parity([p] + rest)
                        low, high = min(p, q), max(p, q)
                        interval = (-1) ** sum(1 for j in string if low < j < high)
                        require(sign == interval, f'DET-EQ-104 phase for {string}, E_{p}{q}')
                        bits = sum(1 << j for j in string)
                        result = act(bits, [(True, p), (False, q)])
                        require(result is not None and result[1] == sign, 'DET-EQ-101 bit action')
                        checked += 1
    # Beta replacements on full determinants take no sign from the alpha string.
    for n in range(1, 5):
        for n_alpha, n_beta in product(range(n + 1), repeat=2):
            for bits in sector(n, n_alpha, n_beta):
                beta_bits = bits >> n
                for p, q in product(range(n), repeat=2):
                    if p == q:
                        continue
                    full = act(bits, E(p, q, 1, n))
                    alone = act(beta_bits, [(True, p), (False, q)])
                    require((full is None) == (alone is None), 'beta replacement support')
                    if full:
                        require(full[1] == alone[1] and full[0] >> n == alone[0], 'beta string phase')
    print(f'DET-TR-001: {checked} string replacements (n <= 8) and full determinants (n <= 4)')


# --- DET-TR-002 and DET-TR-003 -------------------------------------------------

def slater_element(left, right, n):
    """DET-EQ-103 with the phases of DET-EQ-101: <left|H|right>."""
    def h(P, Q):
        return lf(h_key(P % n, Q % n)) if P // n == Q // n else {}

    def anti(P, Q, R, S):
        # <PQ||RS> = <PQ|RS> - <PQ|SR>, <PQ|RS> = delta delta (pr|qs).
        form = {}
        if P // n == R // n and Q // n == S // n:
            lf_add(form, lf(g_key(P % n, R % n, Q % n, S % n)))
        if P // n == S // n and Q // n == R // n:
            lf_add(form, lf(g_key(P % n, S % n, Q % n, R % n)), -1)
        return form
    occupied = [P for P in range(2 * n) if right >> P & 1]
    removed = [P for P in occupied if not left >> P & 1]
    added = [R for R in range(2 * n) if left >> R & 1 and not right >> R & 1]
    form = {}
    if not removed:
        for T in occupied:
            lf_add(form, h(T, T))
            for U in occupied:
                lf_add(form, anti(T, U, T, U), Fraction(1, 2))
        return form
    if len(removed) == 1:
        (P,), (R,) = removed, added
        bits, sign = act(right, [(True, R), (False, P)])
        require(bits == left, 'single replacement')
        lf_add(form, h(R, P), sign)
        for T in occupied:
            lf_add(form, anti(R, T, P, T), sign)
        return form
    if len(removed) == 2:
        (P, Q), (R, S) = removed, added
        bits, sign = act(right, [(True, R), (True, S), (False, Q), (False, P)])
        require(bits == left, 'double replacement')
        return lf_add(form, anti(R, S, P, Q), sign)
    return form


def diagonal_occupation(bits, n):
    """DET-EQ-106 without E_0."""
    occ = occupation(bits, n)
    form = {}
    for p in range(n):
        lf_add(form, lf(h_key(p, p)), occ[p][0] + occ[p][1])
    for p, q in product(range(n), repeat=2):
        lf_add(form, lf(g_key(p, p, q, q)), Fraction((occ[p][0] + occ[p][1]) * (occ[q][0] + occ[q][1]), 2))
        for sigma in (0, 1):
            lf_add(form, lf(g_key(p, q, q, p)), Fraction(-occ[p][sigma] * occ[q][sigma], 2))
    return form


def det_eq_107(n, basis, reference, codes):
    """DET-TR-003 sub-check of DET-EQ-107 on the operator matrix of DET-TR-002.

    codes: Abelian label code of each orbital. One-body integrals between
    orbitals of different labels and two-electron integrals whose four codes
    do not combine (exclusive or) to the totally symmetric code 0 are set to
    zero (third relation); the others stay independent symbols.
    """
    def symmetric(key):
        product_code = 0
        for p in key[1:]:
            product_code ^= codes[p]
        return product_code == 0

    def kept(form):
        return {k: v for k, v in form.items() if v and symmetric(k)}

    group = sorted({0} | {a ^ b for a in codes for b in codes} | set(codes))
    labels = {}
    for d in basis:
        occ = occupation(d, n)
        alpha_label = beta_label = single_label = 0
        for p in range(n):
            alpha_label ^= codes[p] * occ[p][0]
            beta_label ^= codes[p] * occ[p][1]
            if occ[p][0] + occ[p][1] == 1:
                single_label ^= codes[p]
        label = alpha_label ^ beta_label
        # First relation: R multiplies every occupied spin orbital by its
        # character; doubly occupied orbitals contribute the square, one.
        require(label == single_label, 'DET-EQ-107: doubly occupied orbitals cancel in the label')
        for k in group:
            sign = 1
            for p in range(n):
                for sigma in (0, 1):
                    if occ[p][sigma] and bin(k & codes[p]).count('1') % 2:
                        sign = -sign
            require(sign == (-1) ** bin(k & label).count('1'), 'DET-EQ-107: character of a determinant')
        labels[d] = label
    vanished = nonzero_equal = 0
    for right in basis:
        for left, form in reference[right].items():
            if left == right or left not in labels:
                continue
            selected = kept(form)
            if labels[left] != labels[right]:
                require(not selected, 'DET-EQ-107: element between different labels does not vanish')
                vanished += 1 if form else 0
            elif selected:
                nonzero_equal += 1
    require(nonzero_equal > 0, 'DET-EQ-107: no nonzero element between different determinants of equal label')
    require(vanished > 0, 'DET-EQ-107: no element between different labels to remove')
    print(f'DET-TR-003 (DET-EQ-107): codes {codes}, {vanished} elements between different labels vanish, '
          f'{nonzero_equal} between different determinants of equal label remain')


def det_tr_002_003():
    bases = [(3, [b for na in range(4) for nb in range(4) for b in sector(3, na, nb)]),
             (4, sector(4, 2, 2) + sector(4, 3, 1) + sector(4, 1, 2))]
    for n, basis in bases:
        reference = matrix_of(spin_orbital_hamiltonian(n), basis)
        same_matrix(reference, matrix_of(spin_free_hamiltonian(n), basis), f'DET-EQ-102 (n = {n})')
        same_matrix(reference, matrix_of(split_hamiltonian(n, False), basis), f'DET-EQ-105 line 1 (n = {n})')
        same_matrix(reference, matrix_of(split_hamiltonian(n, True), basis), f'DET-EQ-105 normal order (n = {n})')
        for right in basis:
            for left in basis:
                if bin(left).count('1') != bin(right).count('1'):
                    continue
                if bin(left & ((1 << n) - 1)).count('1') != bin(right & ((1 << n) - 1)).count('1'):
                    continue
                expected = reference[right].get(left, {})
                got = {k: v for k, v in slater_element(left, right, n).items() if v}
                require(got == expected, f'DET-EQ-103 element (n = {n})')
            require(diagonal_occupation(right, n) == reference[right].get(right, {}), 'DET-EQ-106 diagonal')
        print(f'DET-TR-002, DET-TR-003: {len(basis)} determinants of {n} orbitals, every element')
        if n == 4:
            # Two distinct nonzero codes, and two orbitals of equal nonzero code
            # so that an off-diagonal one-body integral survives.
            det_eq_107(n, basis, reference, [0, 1, 3, 1])


# --- Spin ---------------------------------------------------------------------

def spin_squared_explicit(bits, n):
    """S_x^2 + S_y^2 + S_z^2 with complex rational coefficients."""
    def ladder(vector, raising):
        out = {}
        for b, (re, im) in vector.items():
            for p in range(n):
                ops = [(True, p), (False, n + p)] if raising else [(True, n + p), (False, p)]
                result = act(b, ops)
                if result:
                    old = out.get(result[0], (0, 0))
                    out[result[0]] = (old[0] + result[1] * re, old[1] + result[1] * im)
        return out

    def comb2(x, y, a, b):
        out = {}
        for vector, (cr, ci) in ((x, a), (y, b)):
            for k, (re, im) in vector.items():
                old = out.get(k, (0, 0))
                out[k] = (old[0] + cr * re - ci * im, old[1] + cr * im + ci * re)
        return out

    def sx(v):
        return comb2(ladder(v, True), ladder(v, False), (Fraction(1, 2), 0), (Fraction(1, 2), 0))

    def sy(v):
        return comb2(ladder(v, True), ladder(v, False), (0, Fraction(-1, 2)), (0, Fraction(1, 2)))

    def sz(v):
        out = {}
        for k, (re, im) in v.items():
            m = Fraction(bin(k & ((1 << n) - 1)).count('1') - bin(k >> n).count('1'), 2)
            out[k] = (m * re, m * im)
        return out
    unit = {bits: (Fraction(1), 0)}
    total = {}
    for operator in (sx, sy, sz):
        total = comb2(total, operator(operator(unit)), (1, 0), (1, 0))
    out = {}
    for k, (re, im) in total.items():
        require(im == 0, 'S^2 not real')
        if re:
            out[k] = Fraction(re)
    return out


def spin_squared_string(bits, n):
    """SPN-EQ-101: N_beta + M(M+1) - sum_pq E^alpha_qp E^beta_pq."""
    n_alpha = bin(bits & ((1 << n) - 1)).count('1')
    n_beta = bin(bits >> n).count('1')
    m = Fraction(n_alpha - n_beta, 2)
    out = {bits: n_beta + m * (m + 1)}
    for p, q in product(range(n), repeat=2):
        result = act(bits, E(q, p, 0, n) + E(p, q, 1, n))
        if result:
            out[result[0]] = out.get(result[0], 0) - result[1]
    return {k: v for k, v in out.items() if v}


def spin_squared_ladder(bits, n):
    """S_- S_+ + S_z(S_z + 1), MEST (2.2.38)."""
    out = {}
    for p, q in product(range(n), repeat=2):
        result = act(bits, [(True, n + p), (False, p), (True, q), (False, n + q)])
        if result:
            out[result[0]] = out.get(result[0], 0) + result[1]
    m = Fraction(bin(bits & ((1 << n) - 1)).count('1') - bin(bits >> n).count('1'), 2)
    out[bits] = out.get(bits, 0) + m * (m + 1)
    return {k: v for k, v in out.items() if v}


def spn_tr_001():
    count = 0
    for n in range(1, 6):
        for n_alpha, n_beta in product(range(n + 1), repeat=2):
            for bits in sector(n, n_alpha, n_beta):
                explicit = spin_squared_explicit(bits, n)
                require(explicit == spin_squared_string(bits, n), 'SPN-EQ-101')
                require(explicit == spin_squared_ladder(bits, n), 'MEST (2.2.38)')
                count += 1
    print(f'SPN-TR-001: {count} determinants of up to five orbitals, all projections')


def rank(rows):
    rows = [list(map(Fraction, r)) for r in rows]
    count = 0
    for column in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(count, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[count], rows[pivot] = rows[pivot], rows[count]
        for i in range(len(rows)):
            if i != count and rows[i][column]:
                f = rows[i][column] / rows[count][column]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[count])]
        count += 1
    return count


def kernel(rows):
    n = len(rows)
    rows = [list(map(Fraction, r)) for r in rows]
    pivots = []
    r = 0
    for column in range(n):
        pivot = next((i for i in range(r, n) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        s = rows[r][column]
        rows[r] = [x / s for x in rows[r]]
        for i in range(n):
            if i != r and rows[i][column]:
                f = rows[i][column]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        pivots.append(column)
        r += 1
    basis = []
    for free in (c for c in range(n) if c not in pivots):
        v = [Fraction(0)] * n
        v[free] = Fraction(1)
        for i, column in enumerate(pivots):
            v[column] = -rows[i][free]
        basis.append(v)
    return basis


def dense_spin(basis, n):
    index = {d: i for i, d in enumerate(basis)}
    m = [[Fraction(0)] * len(basis) for _ in basis]
    for j, d in enumerate(basis):
        for k, v in spin_squared_string(d, n).items():
            require(k in index, 'S^2 leaves the configuration space')
            m[index[k]][j] = v
    return m


def multiplet(k, twice):
    lower = k - twice
    if lower < 0 or lower % 2:
        return 0
    lower //= 2
    return comb(k, lower) - (comb(k, lower - 1) if lower >= 1 else 0)


def shift(matrix, value):
    return [[x - (value if i == j else 0) for j, x in enumerate(row)] for i, row in enumerate(matrix)]


def eigen(t):
    return Fraction(t * (t + 2), 4)


def mat_mul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def spn_tr_002():
    top = 10 if LONG else 8
    for k in range(0, top + 1):
        # One configuration: orbitals 0..k-1 singly occupied, orbital k doubly
        # occupied for k <= 6 (doubly occupied orbitals change nothing).
        double = k <= 6
        n = k + (1 if double else 0)
        for n_alpha in range(k + 1):
            n_beta = k - n_alpha
            basis = []
            for alpha in combinations(range(k), n_alpha):
                bits = sum(1 << p for p in alpha) + sum(1 << (n + p) for p in range(k) if p not in alpha)
                if double:
                    bits |= (1 << k) | (1 << (n + k))
                basis.append(bits)
            require(len(basis) == comb(k, n_alpha), 'SPN-EQ-103 dimension')
            s2 = dense_spin(basis, n)
            twice_m = n_alpha - n_beta
            total = 0
            for t in range(abs(twice_m), k + 1, 2):
                count = len(basis) - rank(shift(s2, eigen(t)))
                require(count == multiplet(k, t), f'SPN-EQ-103 count k = {k}, 2S = {t}, 2M = {twice_m}')
                total += count
            require(total == len(basis), 'SPN-EQ-103 completeness')
            if k > 6:
                continue
            # SPN-EQ-105: ordered projector, exact.
            spins = list(range(abs(twice_m), k + 1, 2))
            bases = {t: kernel(shift(s2, eigen(t))) for t in spins}
            identity = [[Fraction(int(i == j)) for j in range(len(basis))] for i in range(len(basis))]
            for t in spins:
                order = [s for s in reversed(spins) if s > t] + [s for s in spins if s < t]
                p = identity
                for other in order:
                    factor = [[x / (eigen(t) - eigen(other)) for x in row] for row in shift(s2, eigen(other))]
                    # Stage factor on exact eigenvectors of every spin present.
                    for t2, vectors in bases.items():
                        m = (eigen(t2) - eigen(other)) / (eigen(t) - eigen(other))
                        for v in vectors:
                            image = [sum(x * y for x, y in zip(row, v)) for row in factor]
                            require(image == [m * x for x in v], 'SPN-EQ-105 stage factor')
                    p = mat_mul(factor, p)
                require(mat_mul(p, p) == p, 'SPN-EQ-003 idempotence')
                require(all(p[i][j] == p[j][i] for i in range(len(p)) for j in range(len(p))), 'SPN-EQ-003 symmetry')
                require(rank(p) == multiplet(k, t), 'SPN-EQ-003 rank')
    # The stage bound of SPN-EQ-105 for every spin set up to the largest case.
    for twice_m in range(0, top + 1):
        for t_max in range(twice_m, top + 1, 2):
            spins = list(range(twice_m, t_max + 1, 2))
            for t in spins:
                upper = [s for s in reversed(spins) if s > t]
                lower = [s for s in spins if s < t]
                growth = {}
                for t2 in spins:
                    alive = True
                    g = Fraction(1)
                    for other in upper:
                        if t2 >= other:
                            alive = False
                            break
                        m = (eigen(t2) - eigen(other)) / (eigen(t) - eigen(other))
                        if t2 >= t:
                            # Components with S <= S'' < S' shrink (0 < m <= 1).
                            require(0 < m <= 1, 'SPN-EQ-105 upper contraction')
                        else:
                            require(m > 1, 'SPN-EQ-105 growth below S')
                        g *= m
                    if alive and t2 < t:
                        growth[t2] = g
                    if alive and t2 <= t:
                        for other in lower:
                            if t2 == other:
                                break
                            m = (eigen(t2) - eigen(other)) / (eigen(t) - eigen(other))
                            if t2 > other:
                                require(0 < m <= 1, 'SPN-EQ-105 lower contraction')
                if growth:
                    require(max(growth.values()) == growth[min(growth)], 'SPN-EQ-105 growth bound at the smallest spin')
    print(f'SPN-TR-002: counts for up to {top} open shells; projectors and stage factors for up to 6')


def flip(bits, n):
    """U a+_{p alpha} U^-1 = a+_{p beta} and vice versa, U|vac> = |vac>."""
    alpha = [p for p in range(n) if bits >> p & 1]
    beta = [p for p in range(n) if bits >> (n + p) & 1]
    operators = [(True, n + p) for p in alpha] + [(True, p) for p in beta]
    return act(0, operators)


def spn_tr_003():
    for n in range(1, 5):
        for electrons in range(0, n + 1):
            basis = sector(n, electrons, electrons)
            index = {d: i for i, d in enumerate(basis)}
            s2 = dense_spin(basis, n)
            for d in basis:
                bits, sign = flip(d, n)
                require(sign == (-1) ** (electrons * electrons), 'flip phase (-1)^{n^2}')
            for t in range(0, 2 * electrons + 1, 2):
                for v in kernel(shift(s2, eigen(t))):
                    for d in basis:
                        alpha = d & ((1 << n) - 1)
                        beta = d >> n
                        swapped = beta | (alpha << n)
                        require(v[index[swapped]] == (-1) ** (t // 2) * v[index[d]], 'SPN-EQ-106 on spin eigenvectors')
    # Exact eigenvectors of a rational two-orbital Hamiltonian at M_S = 0.
    n = 2
    values = {('h', 0, 0): Fraction(-3, 2), ('h', 1, 0): Fraction(1, 5), ('h', 1, 1): Fraction(-1, 3),
              ('g', 0, 0, 0, 0): Fraction(7, 10), ('g', 1, 0, 0, 0): Fraction(1, 9),
              ('g', 1, 0, 1, 0): Fraction(1, 6), ('g', 1, 1, 0, 0): Fraction(3, 5),
              ('g', 1, 1, 1, 0): Fraction(-1, 7), ('g', 1, 1, 1, 1): Fraction(2, 3)}
    basis = sector(n, 1, 1)
    full = matrix_of(spin_free_hamiltonian(n), basis)
    matrix = sympy.zeros(len(basis), len(basis))
    for j, d in enumerate(basis):
        for i, e in enumerate(basis):
            matrix[i, j] = sympy.Rational(sum(values[k] * v for k, v in full[d].get(e, {}).items()))
    s2 = sympy.Matrix(dense_spin(basis, n))
    vectors = matrix.eigenvects()
    require(len(vectors) == len(basis) and all(m == 1 for _, m, _ in vectors), 'nondegenerate spectrum')
    for _, _, (v,) in vectors:
        quotient = (v.T * s2 * v)[0] / (v.T * v)[0]
        # A numerical value only chooses the candidate 2S'; the identity is
        # then required exactly on the unmodified Rayleigh quotient.
        t = 0 if abs(sympy.N(quotient)) < 1 else 2
        require(sympy.simplify(quotient - sympy.Rational(eigen(t).numerator, eigen(t).denominator)) == 0,
                'eigenvector of S^2')
        for i, d in enumerate(basis):
            swapped = (d >> n) | ((d & 3) << n)
            j = basis.index(swapped)
            require(sympy.simplify(v[j] - (-1) ** (t // 2) * v[i]) == 0, 'SPN-EQ-106 on Hamiltonian eigenvectors')
    print('SPN-TR-003: zero-projection spin eigenvectors of up to four orbitals, exact two-orbital eigenvectors')


# --- CI-TR-001 ------------------------------------------------------------------

def ci_tr_001():
    for n, inactive in ((4, [0]), (4, [0, 2]), (5, [1])):
        active = [p for p in range(n) if p not in inactive]
        m = len(active)
        full_terms = spin_orbital_hamiltonian(n)
        fock = {}
        for p, q in product(range(n), repeat=2):
            form = lf(h_key(p, q))
            for i in inactive:
                lf_add(form, lf(g_key(p, q, i, i)), 2)
                lf_add(form, lf(g_key(p, i, i, q)), -1)
            fock[p, q] = form
        energy = {}
        for i in inactive:
            lf_add(energy, lf(h_key(i, i)))
            lf_add(energy, fock[i, i])
        folded = [(energy, [])]
        for a, b in product(range(m), repeat=2):
            for sigma in (0, 1):
                folded.append((fock[active[a], active[b]], E(a, b, sigma, m)))
        for a, b, c, d in product(range(m), repeat=4):
            key = g_key(active[a], active[b], active[c], active[d])
            for sigma, tau in product((0, 1), repeat=2):
                folded.append((lf(key, Fraction(1, 2)), E(a, b, sigma, m) + E(c, d, tau, m)))
            if b == c:
                for sigma in (0, 1):
                    folded.append((lf(key, Fraction(-1, 2)), E(a, d, sigma, m)))
        for n_alpha, n_beta in ((1, 1), (2, 1), (1, 0), (2, 2)):
            if max(n_alpha, n_beta) > m:
                continue
            small = sector(m, n_alpha, n_beta)

            def embed(bits):
                # (inactive creators) times the active determinant in its own
                # canonical order; the phase relative to the canonical full
                # determinant depends on the determinant when inactive and
                # active orbitals interleave.
                operators = [(True, i) for i in inactive] + [(True, n + i) for i in inactive]
                operators += [(True, active[a]) for a in range(m) if bits >> a & 1]
                operators += [(True, n + active[a]) for a in range(m) if bits >> (m + a) & 1]
                return act(0, operators)
            big = {}
            for d in small:
                bits, sign = embed(d)
                big[bits] = (d, sign)
            for d in small:
                bits, sign = embed(d)
                image = apply_terms(bits, full_terms)
                restricted = {}
                for k, v in image.items():
                    if k in big:
                        restricted[big[k][0]] = {key: x * sign * big[k][1] for key, x in v.items()}
                folded_image = apply_terms(d, folded)
                require(restricted == folded_image, f'CI-EQ-101 (n = {n}, inactive {inactive})')
    print('CI-TR-001: folded inactive orbitals for three partitions')


# --- CI-TR-002 ------------------------------------------------------------------

def cayley(size, seed):
    a = [[Fraction(0)] * size for _ in range(size)]
    value = seed
    for i in range(size):
        for j in range(i + 1, size):
            value = (value * 7 + 3) % 11
            a[i][j] = Fraction(value - 5, 4)
            a[j][i] = -a[i][j]
    eye = [[Fraction(int(i == j)) for j in range(size)] for i in range(size)]
    minus = [[eye[i][j] - a[i][j] for j in range(size)] for i in range(size)]
    plus = [[eye[i][j] + a[i][j] for j in range(size)] for i in range(size)]
    inv = invert(plus)
    return mat_mul(minus, inv)


def invert(m):
    n = len(m)
    rows = [list(r) + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(i for i in range(c, n) if rows[i][c])
        rows[c], rows[p] = rows[p], rows[c]
        s = rows[c][c]
        rows[c] = [x / s for x in rows[c]]
        for i in range(n):
            if i != c and rows[i][c]:
                f = rows[i][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[c])]
    return [r[n:] for r in rows]


def ci_tr_002():
    n = 5
    classes = [[0, 1], [2], [3, 4]]
    for cls in classes:
        u = cayley(len(cls), len(cls) + 1)
        require(mat_mul(u, [list(r) for r in zip(*u)]) == [[int(i == j) for j in range(len(cls))]
                                                           for i in range(len(cls))], 'Cayley orthogonality')
        for sigma in (0, 1):
            rotated = []
            for a in range(len(cls)):
                for b, c in product(range(len(cls)), repeat=2):
                    coefficient = u[b][a] * u[c][a]
                    if coefficient:
                        rotated.append(({('x',): coefficient}, E(cls[b], cls[c], sigma, n)))
            plain = [({('x',): Fraction(1)}, E(p, p, sigma, n)) for p in cls]
            for bits in (b for na in range(n + 1) for nb in range(n + 1) for b in sector(n, na, nb)):
                require(apply_terms(bits, rotated) == apply_terms(bits, plain), 'CI-EQ-102')
    count = 0
    for nc, k, nv in product(range(5), repeat=3):
        electrons = 2 * nc + k
        for n_c in range(2 * nc + 1):
            for n_o in range(2 * k + 1):
                n_v = electrons - n_c - n_o
                if not 0 <= n_v <= 2 * nv:
                    continue
                holes = 2 * nc - n_c
                require(holes - n_v == n_o - k, 'CI-EQ-103 conservation')
                require(n_v + max(0, n_o - k) == max(holes, n_v), 'CI-EQ-103 level')
                count += 1
    print(f'CI-TR-002: class number operators under Cayley rotations; {count} class occupations')


# --- CI-TR-003 ------------------------------------------------------------------

def fock_sigma(p, q, sigma, occupied, n):
    """F^sigma_pq = h_pq + sum_T <p sigma T || q sigma T>."""
    form = lf(h_key(p, q))
    for t, tau in occupied:
        lf_add(form, lf(g_key(p, q, t, t)))
        if tau == sigma:
            lf_add(form, lf(g_key(p, t, t, q)), -1)
    return form


def ci_tr_003():
    n = 5
    closed, opened, virtual = [0], [1, 2], [3, 4]
    reference = sum(1 << p for p in closed + opened) + sum(1 << (n + p) for p in closed)
    occupied = [(p, 0) for p in closed + opened] + [(p, 1) for p in closed]
    terms = spin_free_hamiltonian(n)
    for p, q in combinations(range(n), 2):
        p, q = q, p  # p > q
        # Energy derivative 2 <ref| H (E_pq - E_qp) |ref>.
        derivative = {}
        for sign, (a, b) in ((1, (p, q)), (-1, (q, p))):
            for sigma in (0, 1):
                result = act(reference, E(a, b, sigma, n))
                if result:
                    image = apply_terms(result[0], terms)
                    lf_add(derivative, image.get(reference, {}), 2 * sign * result[1])
        cls = {x: 'c' for x in closed} | {x: 'o' for x in opened} | {x: 'v' for x in virtual}
        pair = (cls[p], cls[q])
        expected = {}
        if pair == ('v', 'c'):
            lf_add(expected, fock_sigma(q, p, 0, occupied, n), 2)
            lf_add(expected, fock_sigma(q, p, 1, occupied, n), 2)
        elif pair == ('o', 'c'):
            lf_add(expected, fock_sigma(q, p, 1, occupied, n), 2)
        elif pair == ('v', 'o'):
            lf_add(expected, fock_sigma(q, p, 0, occupied, n), 2)
        require(derivative == expected, f'CI-EQ-104 for ({p},{q})')
    # CI-EQ-105 on an RHF reference.
    closed, virtual = [0, 1], [2, 3]
    n = 4
    reference = sum(1 << p for p in closed) + sum(1 << (n + p) for p in closed)
    terms = spin_free_hamiltonian(n)

    def fock(p, q):
        form = lf(h_key(p, q))
        for j in closed:
            lf_add(form, lf(g_key(p, q, j, j)), 2)
            lf_add(form, lf(g_key(p, j, j, q)), -1)
        return form
    energy = {}
    for j in closed:
        lf_add(energy, lf(h_key(j, j)))
        lf_add(energy, fock(j, j))
    singles = {}
    for i, a, sigma in product(closed, virtual, (0, 1)):
        singles[i, a, sigma] = act(reference, E(a, i, sigma, n))

    def element(left, right):
        bits, sign = singles[right]
        image = apply_terms(bits, terms)
        lbits, lsign = singles[left]
        out = {}
        return lf_add(out, image.get(lbits, {}), sign * lsign)
    for i, a, j, b in product(closed, virtual, closed, virtual):
        same = element((i, a, 0), (j, b, 0))
        other = element((i, a, 0), (j, b, 1))
        a1 = {}
        a3 = {}
        for target, scale in ((a1, 1), (a3, -1)):
            lf_add(target, same)
            lf_add(target, other, scale)
            if (i, a) == (j, b):
                lf_add(target, energy, -1)
        expected1 = {}
        expected3 = {}
        for target in (expected1, expected3):
            if i == j:
                lf_add(target, fock(a, b))
            if a == b:
                lf_add(target, fock(i, j), -1)
            lf_add(target, lf(g_key(i, j, a, b)), -1)
        lf_add(expected1, lf(g_key(i, a, j, b)), 2)
        require(a1 == expected1 and a3 == expected3, 'CI-EQ-105')
    print('CI-TR-003: ROHF energy derivatives for every orbital pair; RHF singlet and triplet singles blocks')


# --- CI-TR-004 ------------------------------------------------------------------

def numeric(form, values):
    return sum(values[k] * v for k, v in form.items())


def ci_tr_004():
    hg, hu, jg, ju, jgu, kgu = sympy.symbols('h_gg h_uu J_gg J_uu J_gu K_gu', real=True)

    def value(key):
        # Integrals with an odd number of u (orbital 1) vanish.
        if key[0] == 'h':
            return {(0, 0): hg, (1, 1): hu}.get(key[1:][::-1], 0) if key[1] == key[2] else 0
        _, a, b, c, d = key
        pairs = sorted([(a % 2, b % 2), (c % 2, d % 2)])
        if (a % 2 + b % 2 + c % 2 + d % 2) % 2:
            return 0
        if a == b and c == d:
            return {(0, 0): jg, (1, 1): ju}.get((a % 2, c % 2), jgu)
        return kgu if pairs == [(1, 0), (1, 0)] else 0

    def symbolic(basis, n, copies_value):
        full = matrix_of(spin_free_hamiltonian(n), basis)
        m = sympy.zeros(len(basis), len(basis))
        for j, d in enumerate(basis):
            for i, e in enumerate(basis):
                m[i, j] = sum(copies_value(k) * v for k, v in full[d].get(e, {}).items())
        return m
    n = 2
    g2, u2 = 0b0101, 0b1010
    block = symbolic([g2, u2], n, value)
    h11, h22 = 2 * hg + jg, 2 * hu + ju
    require(sympy.expand(block - sympy.Matrix([[h11, kgu], [kgu, h22]])) == sympy.zeros(2, 2), 'CI-EQ-106 block')
    lam = sympy.symbols('lambda')
    root = sympy.sqrt((h11 - h22) ** 2 / 4 + kgu ** 2)
    for e in ((h11 + h22) / 2 + root, (h11 + h22) / 2 - root):
        require(sympy.simplify(block.charpoly(lam).as_expr().subs(lam, e)) == 0, 'CI-EQ-106 energies')
    e_rhf = 2 * hg + jg
    eps_g = hg + jg
    eps_u = hu + 2 * jgu - kgu
    delta = eps_u - eps_g
    singlet = e_rhf + delta - jgu + 2 * kgu
    triplet = e_rhf + delta - jgu
    singles = symbolic([0b1001, 0b0110], n, value)  # g alpha u beta, u alpha g beta
    poly = singles.charpoly(lam).as_expr()
    require(sympy.expand(poly - (lam - singlet) * (lam - triplet)) == 0, 'CI-EQ-106 CIS energies')
    high = symbolic([0b0011], n, value)
    require(sympy.expand(high[0, 0] - triplet) == 0, 'CI-EQ-106 triplet M_S = 1')

    # CI-EQ-107: m copies; orbitals 2c (g) and 2c + 1 (u) of copy c.
    for m in (1, 2, 3):
        n = 2 * m
        closed = [2 * c for c in range(m)]
        virtual = [2 * c + 1 for c in range(m)]

        def copy_value(key):
            if key[0] == 'h':
                return value(('h', key[1] % 2, key[2] % 2)) if key[1] // 2 == key[2] // 2 else 0
            if len({x // 2 for x in key[1:]}) != 1:
                return 0
            return value(('g',) + tuple(x % 2 for x in key[1:]))

        def level(bits):
            holes = sum(1 for p in closed for s in (0, 1) if not bits >> (p + s * n) & 1)
            electrons = sum(1 for p in virtual for s in (0, 1) if bits >> (p + s * n) & 1)
            return max(holes, electrons)
        space = [d for d in sector(n, m, m) if level(d) <= 2]
        reference = sum(1 << p for p in closed) | sum(1 << (n + p) for p in closed)
        full = matrix_of(spin_free_hamiltonian(n), space)
        # Closure of the reference under H inside the CISD space.
        reached = [reference]
        for d in reached:
            for e, form in full[d].items():
                if e in full and e not in reached and sympy.expand(sum(copy_value(k) * v for k, v in form.items())):
                    reached.append(e)
        require(len(reached) == m + 1, 'CI-EQ-107 invariant subspace')
        block = symbolic(reached, n, copy_value)
        e0 = m * h11
        ed = e0 - h11 + h22
        poly = block.charpoly(lam).as_expr()
        expected = (lam - ed) ** (m - 1) * ((lam - e0) * (lam - ed) - m * kgu ** 2)
        require(sympy.expand(poly - expected) == 0, f'CI-EQ-107 characteristic polynomial (m = {m})')
        d = (h22 - h11) / 2
        lowest = e0 + d - sympy.sqrt(d ** 2 + m * kgu ** 2)
        require(sympy.simplify(poly.subs(lam, lowest)) == 0, 'CI-EQ-107 correlation energy')
        if m == 2:
            fci = [d for d in sector(n, m, m)]
            fci_full = matrix_of(spin_free_hamiltonian(n), fci)
            reached = [reference]
            for d in reached:
                for e, form in fci_full[d].items():
                    if e not in reached and sympy.expand(sum(copy_value(k) * v for k, v in form.items())):
                        reached.append(e)
            require(len(reached) == 4, 'full CI invariant subspace of two copies')
            pieces = {d: (('g' if d >> 0 & 1 else 'u'), ('g' if d >> 2 & 1 else 'u')) for d in reached}
            order = sorted(reached, key=lambda d: pieces[d])
            big = symbolic(order, n, copy_value)
            # Fragment block in the order (g^2, u^2): Kronecker sum.
            single = sympy.Matrix([[h11, kgu], [kgu, h22]])
            signs = []
            for d in order:
                # Phase of the product determinant relative to the copy order.
                ops = []
                for c in range(m):
                    orb = 2 * c + (0 if pieces[d][c] == 'g' else 1)
                    ops += [(True, orb), (True, n + orb)]
                bits, sign = act(0, ops)
                require(bits == d, 'product determinant')
                signs.append(sign)
            s = sympy.diag(*signs)
            kron = sympy.kronecker_product(single, sympy.eye(2)) + sympy.kronecker_product(sympy.eye(2), single)
            require(sympy.expand(s * big * s - kron) == sympy.zeros(4, 4), 'CI-EQ-107 full CI additivity')
    print('CI-TR-004: two-orbital blocks and energies; CISD of one to three copies; full CI of two copies')


# --- CI-TR-005 ------------------------------------------------------------------

def configuration_of(bits, n):
    return tuple(a + b for a, b in occupation(bits, n))


def ci_tr_005():
    for k in range(1, 7):
        for n_alpha in range(k + 1):
            n_beta = k - n_alpha
            basis = sector(k, n_alpha, n_beta)
            twice_m = n_alpha - n_beta
            # S^2 couples only determinants of one configuration (SPN-EQ-102):
            # checked here, then the kernel dimensions are taken per block.
            groups = {}
            for d in basis:
                groups.setdefault(configuration_of(d, k), []).append(d)
                for e in spin_squared_string(d, k):
                    require(configuration_of(e, k) == configuration_of(d, k), 'S^2 changes the configuration')
            for t in range(abs(twice_m), k + 1, 2):
                count = 0
                for members in groups.values():
                    count += len(members) - rank(shift(dense_spin(members, k), eigen(t)))
                if k <= 4:
                    require(count == len(basis) - rank(shift(dense_spin(basis, k), eigen(t))), 'whole-sector kernel')
                closed = sum(factorial(k) // (factorial(j) ** 2 * factorial(k - 2 * j)) * multiplet(k - 2 * j, t)
                             for j in range(k // 2 + 1))
                require(count == closed, f'CI-EQ-109 for k = {k}, 2S = {t}, 2M = {twice_m}')
                if t == k:
                    require(count == 1, 'CI-EQ-109 reference multiplet')
    cases = 0
    for nc, k, nv in product(range(4), repeat=3):
        n = nc + k + nv
        closed = list(range(nc))
        opened = list(range(nc, nc + k))
        virtual = list(range(nc + k, n))

        def level(bits):
            holes = sum(1 for p in closed for s in (0, 1) if not bits >> (p + s * n) & 1)
            electrons = sum(1 for p in virtual for s in (0, 1) if bits >> (p + s * n) & 1)
            return max(holes, electrons)
        reference = sum(1 << p for p in closed + opened) | sum(1 << (n + p) for p in closed)
        dets = sector(n, nc + k, nc)
        sector1 = {d for d in dets if level(d) == 1}
        rank_one = {d for d in dets if bin(d & ~reference).count('1') == 1}
        extra = set()
        for c in closed:
            for v in virtual:
                for o in opened:
                    r = act(reference, [(True, v), (False, o), (True, n + o), (False, n + c)])
                    extra.add(r[0])
                for o1, o2 in product(opened, repeat=2):
                    if o1 != o2:
                        r = act(reference, [(True, v), (False, o2), (True, n + o1), (False, n + c)])
                        extra.add(r[0])
        require(sector1 == rank_one | extra and not rank_one & extra, f'CI-EQ-110 content {nc, k, nv}')
        size = nc * k + k * nv + 2 * nc * nv + nc * nv * k + nc * nv * k * (k - 1)
        require(len(sector1) == size, 'CI-EQ-110 size')
        if k == 0:
            for limit in (1, 2):
                require({d for d in dets if level(d) <= limit}
                        == {d for d in dets if bin(d & ~reference).count('1') <= limit}, 'RHF rank truncation')
        cases += 1
    print(f'CI-TR-005: sector L = 0 for k = 1..6 open orbitals; sector L = 1 for {cases} class sizes')


# --- CI-TR-006 ------------------------------------------------------------------

def ci_tr_006():
    size = 6
    q = cayley(size, 3)
    delta = Fraction(1, 1000)
    energies = [Fraction(-2), Fraction(-2) + delta, Fraction(-2) + delta / 2, Fraction(-2) + 3 * delta,
                Fraction(1), Fraction(3)]
    spins = [Fraction(0), Fraction(2), Fraction(0), Fraction(2), Fraction(0), Fraction(6)]

    def build(values):
        return [[sum(q[i][k] * values[k] * q[j][k] for k in range(size)) for j in range(size)] for i in range(size)]
    h = build(energies)
    o = build(spins)
    require(mat_mul(h, o) == mat_mul(o, h), 'commuting pair')
    cluster = [[q[i][k] for k in range(4)] for i in range(size)]
    lam = sympy.symbols('lambda')
    for seed in (1, 2, 4, 5):
        r = cayley(4, seed)
        y = mat_mul(cluster, r)
        yt = [list(c) for c in zip(*y)]
        oy = mat_mul(mat_mul(yt, o), y)
        # Exact eigenvectors of Y^T O Y: the columns of R^T, rotated inside
        # each repeated value by an arbitrary rational rotation.
        rt = [list(c) for c in zip(*r)]
        groups = {}
        for column in range(4):
            groups.setdefault(spins[column], []).append([rt[i][column] for i in range(4)])
        diagonal_wrong = False
        for value, vectors in groups.items():
            w = cayley(len(vectors), seed + 7)
            rotated = [[sum(vectors[b][i] * w[b][a] for b in range(len(vectors))) for i in range(4)]
                       for a in range(len(vectors))]
            for v in rotated:
                require([sum(oy[i][j] * v[j] for j in range(4)) for i in range(4)] == [value * x for x in v],
                        'eigenvector of Y^T O Y')
            x = [[sum(y[i][j] * v[j] for j in range(4)) for v in rotated] for i in range(size)]
            xt = [list(c) for c in zip(*x)]
            hx = mat_mul(mat_mul(xt, h), x)
            exact = sorted(e for e, s in zip(energies[:4], spins[:4]) if s == value)
            poly = sympy.Matrix(hx).charpoly(lam).as_expr()
            require(sympy.expand(poly - sympy.prod([lam - sympy.Rational(e) for e in exact])) == 0,
                    'CI-EQ-111 grouped energies')
            for i in range(len(exact)):
                distance = min(abs(hx[i][i] - e) for e in exact)
                require(distance <= (exact[-1] - exact[0]) / 2, 'diagonal error bound')
                diagonal_wrong |= distance != 0
        require(diagonal_wrong, 'the diagonal after the O rotation alone is exact for a generic basis')
    print('CI-TR-006: grouped Rayleigh-Ritz exact for four rational cluster bases; diagonal alone not')


# --- DAV-TR-001 -----------------------------------------------------------------

def dav_tr_001():
    lams = sympy.symbols('l1:5', real=True)
    w = list(sympy.symbols('w1:4', real=True))
    w.append(1 - sum(w))
    theta = sum(l * x for l, x in zip(lams, w))
    residual = sum((l - theta) ** 2 * x for l, x in zip(lams, w))
    identity = residual - (theta - lams[0]) * (lams[1] - theta) - sum(
        (l - lams[0]) * (l - lams[1]) * x for l, x in zip(lams, w))
    require(sympy.expand(identity) == 0, 'DAV-EQ-101 polynomial identity')
    require(sympy.expand(sum((l - theta) * x for l, x in zip(lams, w))) == 0, 'DAV-EQ-101 first moment')
    # DAV-EQ-103: exact average of DET-EQ-106 over the spin assignments.
    n = 5
    configurations = [(2, 1, 1, 0, 1), (1, 1, 1, 1, 0), (2, 2, 1, 0, 0), (1, 1, 0, 2, 1), (2, 0, 1, 0, 0),
                      (1, 1, 1, 1, 1), (2, 2, 2, 0, 0)]
    count = 0
    for config in configurations:
        opened = [p for p in range(n) if config[p] == 1]
        doubly = [p for p in range(n) if config[p] == 2]
        k = len(opened)
        for a in range(k + 1):
            b = k - a
            total = {}
            members = 0
            for alpha in combinations(opened, a):
                bits = 0
                for p in doubly:
                    bits |= (1 << p) | (1 << (n + p))
                for p in opened:
                    bits |= 1 << (p if p in alpha else n + p)
                lf_add(total, diagonal_occupation(bits, n))
                members += 1
            average = {key: value / members for key, value in total.items()}
            formula = {}
            for p in range(n):
                lf_add(formula, lf(h_key(p, p)), config[p])
            for p in doubly:
                lf_add(formula, lf(g_key(p, p, p, p)))
            for p, q in product(range(n), repeat=2):
                if p != q:
                    lf_add(formula, lf(g_key(p, p, q, q)), Fraction(config[p] * config[q], 2))
            for p, q in product(doubly, repeat=2):
                if p != q:
                    lf_add(formula, lf(g_key(p, q, q, p)), -1)
            for p in doubly:
                for q in opened:
                    lf_add(formula, lf(g_key(p, q, q, p)), -1)
            if k >= 2:
                weight = Fraction(a * (a - 1) + b * (b - 1), k * (k - 1))
                for p, q in combinations(opened, 2):
                    lf_add(formula, lf(g_key(p, q, q, p)), -weight)
            require(average == formula, f'DAV-EQ-103 for {config}, {a} alpha')
            count += 1
    print(f'DAV-TR-001: Temple-type identity for four weights; spin-averaged diagonal for {count} assignments')


def main():
    try:
        det_tr_001()
        det_tr_002_003()
        spn_tr_001()
        spn_tr_002()
        spn_tr_003()
        ci_tr_001()
        ci_tr_002()
        ci_tr_003()
        ci_tr_004()
        ci_tr_005()
        ci_tr_006()
        dav_tr_001()
    except Failure as failure:
        print(f'FAILED: {failure}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
