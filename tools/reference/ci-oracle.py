#!/usr/bin/env python3
"""Independent determinant verifier of milestone M7 (parts A–C).

docs/verification/ci.md, "Independent determinant verifier". The verifier
works on determinants as bit patterns of spin orbitals in the global order of
DET-EQ-101 (all alpha spin orbitals, then all beta ones, each by increasing
orbital number) and applies creation and annihilation operators with their
signs one by one. It does not use strings, groups, replacement tables, the
string form of the total spin (SPN-EQ-001), the projector product
(SPN-EQ-003) or any production code. It uses the Python standard library
only (fractions for exact arithmetic); no NumPy.

Part A checks, against the dump written by `test_ci_spaces --dump`
(modules/ci/tests/test_spaces.cpp and cases.hpp):

  * every string of each spin occurs once, its rank is its position in the
    colexicographic order obtained by sorting (not by the binomial formula),
    its class key and label are recounted from the orbital classes, and
    groups and strings are in the documented order;
  * every single and same-spin pair replacement of a covered string is
    complete, in the documented order, and its target and sign equal the
    result of applying the operators to a full determinant;
  * the determinants of the blocks equal the determinants selected directly
    from spin-orbital class counts and labels by CI-EQ-004 and DET-EQ-005, in
    the documented layout;
  * 4 S^2, built here from S_x^2 + S_y^2 + S_z^2 with explicit ladder
    operators and complex rational coefficients, maps the space into itself
    and equals the production matrix exactly; the determinant,
    configuration and spin-state counts equal exact kernel dimensions;
  * each production projector column agrees with the exact orthogonal
    projector V (V^T V)^-1 V^T onto the kernel of S^2 - S(S+1) within a
    forward rounding bound; the summary prints the largest deviation and
    the largest ratio of a deviation to its bound;
  * RHF spaces equal the determinant truncations by replacement rank (at
    M_S = 0) or have the same spin-state counts (M_S != 0), and the ROHF CIS
    space at M_S = S_ref equals the five sets of CI-EQ-110.

Part B supplies the typed tester with exact synthetic AO data and full-space
operator matrices, without using DET-EQ-103, DET-EQ-105 or inactive folding.

Part C brackets spin-resolved eigenvalues by exact characteristic polynomials.

Usage:
  ci-oracle.py --solver PATH_TO_test_ci_solver
  ci-oracle.py --hamiltonian PATH_TO_test_ci_hamiltonian PATH_TO_test_ci_spaces
  ci-oracle.py --check-dump PATH_TO_test_ci_spaces
  ci-oracle.py --check-dump-file DUMP.json
"""

import argparse
import json
import subprocess
import sys
from fractions import Fraction
from itertools import combinations, product
from random import Random

EPSILON_BINARY64 = Fraction(1, 2**52)


class Failure(Exception):
    pass


def require(ok, message):
    if not ok:
        raise Failure(message)


# --- Fock-space primitives (DET-EQ-101) -----------------------------------

def act(bits, operators):
    """Apply operators, written left to right, to |bits>; right one first.

    Each operator is (create, spin_orbital). Returns (bits, sign) or None.
    """
    sign = 1
    for create, orbital in reversed(operators):
        bit = 1 << orbital
        if bool(bits & bit) == create:
            return None
        if bin(bits & (bit - 1)).count('1') % 2:
            sign = -sign
        bits ^= bit
    return bits, sign


def determinant(alpha, beta, n):
    bits = 0
    for p in alpha:
        bits |= 1 << p
    for p in beta:
        bits |= 1 << (n + p)
    return bits


def occupations(bits, n):
    alpha = [p for p in range(n) if bits >> p & 1]
    beta = [p for p in range(n) if bits >> (n + p) & 1]
    return alpha, beta


# --- Spin from explicit operators -----------------------------------------
# Vectors are dicts bits -> (re, im) with Fraction parts.

def add(vector, bits, re, im):
    old = vector.get(bits, (Fraction(0), Fraction(0)))
    value = (old[0] + re, old[1] + im)
    if value[0] == 0 and value[1] == 0:
        vector.pop(bits, None)
    else:
        vector[bits] = value


def ladder(vector, n, raising):
    """S_+ = sum_p a+_{p alpha} a_{p beta}, S_- its adjoint."""
    out = {}
    for bits, (re, im) in vector.items():
        for p in range(n):
            ops = [(True, p), (False, n + p)] if raising else [(True, n + p), (False, p)]
            result = act(bits, ops)
            if result:
                add(out, result[0], result[1] * re, result[1] * im)
    return out


def spin_z(vector, n):
    out = {}
    for bits, (re, im) in vector.items():
        alpha, beta = occupations(bits, n)
        m = Fraction(len(alpha) - len(beta), 2)
        add(out, bits, m * re, m * im)
    return out


def combine(first, second, a, b):
    """a*first + b*second with complex a, b given as (re, im)."""
    out = {}
    for vector, (cr, ci) in ((first, a), (second, b)):
        for bits, (re, im) in vector.items():
            add(out, bits, cr * re - ci * im, cr * im + ci * re)
    return out


def spin_x(vector, n):
    half = (Fraction(1, 2), Fraction(0))
    return combine(ladder(vector, n, True), ladder(vector, n, False), half, half)


def spin_y(vector, n):
    # S_y = (S_+ - S_-) / (2i) = -i/2 S_+ + i/2 S_-.
    return combine(ladder(vector, n, True), ladder(vector, n, False),
                   (Fraction(0), Fraction(-1, 2)), (Fraction(0), Fraction(1, 2)))


def spin_squared(bits, n):
    unit = {bits: (Fraction(1), Fraction(0))}
    total = {}
    for operator in (spin_x, spin_y, spin_z):
        image = operator(operator(unit, n), n)
        total = combine(total, image, (Fraction(1), Fraction(0)), (Fraction(1), Fraction(0)))
    return total


# --- Exact linear algebra ---------------------------------------------------

def rank(matrix):
    rows = [list(map(Fraction, row)) for row in matrix]
    count = 0
    columns = len(rows[0]) if rows else 0
    for column in range(columns):
        pivot = next((r for r in range(count, len(rows)) if rows[r][column] != 0), None)
        if pivot is None:
            continue
        rows[count], rows[pivot] = rows[pivot], rows[count]
        for r in range(len(rows)):
            if r != count and rows[r][column] != 0:
                factor = rows[r][column] / rows[count][column]
                rows[r] = [x - factor * y for x, y in zip(rows[r], rows[count])]
        count += 1
    return count


def kernel(matrix):
    """A basis of the null space of a square rational matrix."""
    n = len(matrix)
    rows = [list(map(Fraction, row)) for row in matrix]
    pivots = []
    r = 0
    for column in range(n):
        pivot = next((i for i in range(r, n) if rows[i][column] != 0), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        scale = rows[r][column]
        rows[r] = [x / scale for x in rows[r]]
        for i in range(n):
            if i != r and rows[i][column] != 0:
                factor = rows[i][column]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[r])]
        pivots.append(column)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for f in free:
        vector = [Fraction(0)] * n
        vector[f] = Fraction(1)
        for i, column in enumerate(pivots):
            vector[column] = -rows[i][f]
        basis.append(vector)
    return basis


def inverse(matrix):
    n = len(matrix)
    rows = [list(map(Fraction, row)) + [Fraction(int(i == j)) for j in range(n)]
            for i, row in enumerate(matrix)]
    for column in range(n):
        pivot = next(i for i in range(column, n) if rows[i][column] != 0)
        rows[column], rows[pivot] = rows[pivot], rows[column]
        scale = rows[column][column]
        rows[column] = [x / scale for x in rows[column]]
        for i in range(n):
            if i != column and rows[i][column] != 0:
                factor = rows[i][column]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[column])]
    return [row[n:] for row in rows]


def projector(basis, n):
    if not basis:
        return [[Fraction(0)] * n for _ in range(n)]
    gram = [[sum(x * y for x, y in zip(u, v)) for v in basis] for u in basis]
    g = inverse(gram)
    k = len(basis)
    # B = G^-1 V^T, then P = V B.
    b = [[sum(g[a][c] * basis[c][j] for c in range(k)) for j in range(n)] for a in range(k)]
    return [[sum(basis[a][i] * b[a][j] for a in range(k)) for j in range(n)] for i in range(n)]


# --- Model selection from spin orbitals (CI-EQ-004, DET-EQ-005) -----------

def class_counts(bits, classes):
    n = len(classes)
    closed = sum(1 for p in range(n) if classes[p] == 'closed')
    in_closed = sum(1 for p in range(n) for s in (0, 1)
                    if classes[p] == 'closed' and bits >> (s * n + p) & 1)
    in_virtual = sum(1 for p in range(n) for s in (0, 1)
                     if classes[p] == 'virtual' and bits >> (s * n + p) & 1)
    return 2 * closed - in_closed, in_virtual


def admitted(bits, case):
    classes = case['classes']
    if case['model'] in ('casci', 'fci'):
        return True
    holes, electrons = class_counts(bits, classes)
    level = max(holes, electrons)
    reference = sum(1 for c in classes if c == 'open')
    if case['model'] == 'cis':
        return level == 1 if case['twice_spin'] == reference else level <= 1
    return level <= 2


def label(bits, labels):
    n = len(labels)
    code = 0
    for orbital in range(2 * n):
        if bits >> orbital & 1:
            code ^= labels[orbital % n]
    return code


def all_determinants(n, n_alpha, n_beta):
    return [determinant(a, b, n) for a in combinations(range(n), n_alpha)
            for b in combinations(range(n), n_beta)]


# --- Checks -----------------------------------------------------------------

def check_strings(case, spin_name):
    n = len(case['classes'])
    spin = case[spin_name]
    electrons = spin['electrons']
    order = case['label_order']
    expected = sorted(combinations(range(n), electrons), key=lambda s: tuple(reversed(s)))
    position = {s: i for i, s in enumerate(expected)}
    seen = []
    previous = None
    for group in spin['groups']:
        key = (group['closed_holes'], group['virtual_electrons'])
        sort_key = (key, order.index(group['label']))
        require(previous is None or previous < sort_key, f"{case['name']} {spin_name}: group order")
        previous = sort_key
        last_rank = -1
        for string in group['strings']:
            occupied = tuple(string['occupied'])
            require(occupied in position, f"{case['name']}: not a string")
            rank_value = position[occupied]
            require(string['rank'] == rank_value, f"{case['name']} {spin_name}: rank of {occupied}")
            require(rank_value > last_rank, f"{case['name']} {spin_name}: rank order in group")
            last_rank = rank_value
            truncated = case['model'] in ('cis', 'cisd')
            closed = sum(1 for p in range(n) if case['classes'][p] == 'closed')
            holes = closed - sum(1 for p in occupied if case['classes'][p] == 'closed') if truncated else 0
            virtual = sum(1 for p in occupied if case['classes'][p] == 'virtual') if truncated else 0
            code = 0
            for p in occupied:
                code ^= case['labels'][p]
            require((holes, virtual) == key and code == group['label'],
                    f"{case['name']} {spin_name}: key or label of {occupied}")
            seen.append(occupied)
    require(sorted(seen) == sorted(expected) and len(seen) == len(set(seen)),
            f"{case['name']} {spin_name}: strings are not every subset once")


def string_of(spin, group, index):
    return tuple(spin['groups'][group]['strings'][index]['occupied'])


def check_replacements(case, spin_name):
    n = len(case['classes'])
    spin = case[spin_name]
    other = case['beta' if spin_name == 'alpha' else 'alpha']
    shift = n if spin_name == 'beta' else 0
    others = [tuple(s['occupied']) for g in other['groups'] for s in g['strings']]
    partners = [others[0], others[-1]]
    covered = 0
    for group in spin['groups']:
        for string in group['strings']:
            if 'singles' not in string:
                continue
            covered += 1
            occupied = tuple(string['occupied'])
            free = [p for p in range(n) if p not in occupied]
            wanted = [(p, q) for q in occupied for p in free]
            require([(e[2], e[3]) for e in string['singles']] == wanted,
                    f"{case['name']} {spin_name}: singles of {occupied} incomplete or out of order")
            wanted_pairs = []
            for q, s in combinations(occupied, 2):
                allowed = sorted(set(free) | {q, s})
                wanted_pairs += [(p, r, q, s) for p, r in combinations(allowed, 2)]
            require([tuple(e[2:6]) for e in string['pairs']] == wanted_pairs,
                    f"{case['name']} {spin_name}: pairs of {occupied} incomplete or out of order")
            for partner in partners:
                def full(o):
                    return determinant(o, partner, n) if spin_name == 'alpha' else determinant(partner, o, n)
                base = full(occupied)
                for target_group, target_index, p, q, sign in string['singles']:
                    result = act(base, [(True, p + shift), (False, q + shift)])
                    require(result is not None, f"{case['name']}: single vanishes")
                    require(result == (full(string_of(spin, target_group, target_index)), sign),
                            f"{case['name']} {spin_name}: single E_{p}{q} on {occupied}")
                for target_group, target_index, p, r, q, s, sign in string['pairs']:
                    result = act(base, [(True, p + shift), (True, r + shift), (False, s + shift), (False, q + shift)])
                    require(result is not None, f"{case['name']}: pair vanishes")
                    require(result == (full(string_of(spin, target_group, target_index)), sign),
                            f"{case['name']} {spin_name}: pair ({p},{r},{s},{q}) on {occupied}")
    return covered


def production_determinants(case):
    n = len(case['classes'])
    dets = []
    offset = 0
    for alpha_group, beta_group, block_offset, rows, columns in case['blocks']:
        require(block_offset == offset, f"{case['name']}: block offsets")
        require(len(case['alpha']['groups'][alpha_group]['strings']) == rows
                and len(case['beta']['groups'][beta_group]['strings']) == columns,
                f"{case['name']}: block shape")
        for column in range(columns):
            for row in range(rows):
                dets.append(determinant(string_of(case['alpha'], alpha_group, row),
                                        string_of(case['beta'], beta_group, column), n))
        offset += rows * columns
    keys = [(b[0], b[1]) for b in case['blocks']]
    require(keys == sorted(keys) and len(keys) == len(set(keys)), f"{case['name']}: block order")
    return dets


def check_space(case, dets):
    n = len(case['classes'])
    n_alpha = case['alpha']['electrons']
    n_beta = case['beta']['electrons']
    selected = [d for d in all_determinants(n, n_alpha, n_beta)
                if admitted(d, case) and label(d, case['labels']) == case['target']]
    require(len(dets) == len(set(dets)), f"{case['name']}: repeated determinant")
    require(set(dets) == set(selected), f"{case['name']}: determinant set differs from CI-EQ-004")
    reference = sum(1 for c in case['classes'] if c == 'open')
    model = case['model']
    if model == 'cis':
        levels = [1] if case['twice_spin'] == reference else [0, 1]
    elif model == 'cisd':
        levels = [0, 1, 2]
    else:
        levels = []
    require(case['levels'] == levels, f"{case['name']}: admitted levels")


def spin_matrix(dets, n, name):
    index = {d: i for i, d in enumerate(dets)}
    size = len(dets)
    matrix = [[0] * size for _ in range(size)]
    for j, d in enumerate(dets):
        for bits, (re, im) in spin_squared(d, n).items():
            require(im == 0, f"{name}: S^2 not real")
            require(bits in index, f"{name}: S^2 leaves the space (not spin complete)")
            value = 4 * re
            require(value.denominator == 1, f"{name}: 4 S^2 not integral")
            matrix[index[bits]][j] = int(value)
    return matrix


def configuration(bits, n):
    alpha, beta = occupations(bits, n)
    return tuple(int(p in alpha) + int(p in beta) for p in range(n))


def spin_state_count(matrix, twice_spin):
    size = len(matrix)
    if size == 0:
        return 0
    shifted = [[matrix[i][j] - (twice_spin * (twice_spin + 2) if i == j else 0) for j in range(size)]
               for i in range(size)]
    return size - rank(shifted)


# The largest deviation of a binary64 projector element from the exact
# projector and the largest ratio of a deviation to its forward bound, each as
# (deviation, ratio, case, 2S); printed in the summary.
PROJECTOR_DEVIATION = {'deviation': (Fraction(0), Fraction(0), '', 0),
                       'ratio': (Fraction(0), Fraction(0), '', 0)}


def check_spin(case, dets):
    n = len(case['classes'])
    name = case['name']
    matrix = spin_matrix(dets, n, name)
    require(matrix == case['spin_squared_times_four'], f"{name}: 4 S^2 differs from the production matrix")
    size = len(dets)
    configurations = len({configuration(d, n) for d in dets})
    spins = sorted(int(t) for t in case['counts'])
    for t in spins:
        determinants, configs, states = case['counts'][str(t)]
        require(determinants == size and configs == configurations, f"{name}: determinant or configuration count")
        require(states == spin_state_count(matrix, t), f"{name}: spin-state count for 2S = {t}")
    require(sum(case['counts'][str(t)][2] for t in spins) == size, f"{name}: spin counts do not add up")
    # Exact projectors against the production columns.
    norm = max((sum(abs(Fraction(x, 4)) for x in row) for row in matrix), default=Fraction(0))
    widest = max((sum(1 for x in row if x) for row in matrix), default=0)
    for t in spins:
        shifted = [[Fraction(matrix[i][j] - (t * (t + 2) if i == j else 0), 4) for j in range(size)]
                   for i in range(size)]
        exact = projector(kernel(shifted), size)
        target = Fraction(t * (t + 2), 4)
        growth = Fraction(1)
        stages = 0
        for other in spins:
            if other != t:
                value = Fraction(other * (other + 2), 4)
                growth *= (norm + value) / abs(target - value)
                stages += 1
        # The forward bound of the typed C++ check, for binary64.
        tolerance = 8 * max(stages, 1) * (widest + 2) * EPSILON_BINARY64 * growth
        produced = case['projectors'][str(t)]
        for j in range(size):
            for i in range(size):
                deviation = abs(Fraction(produced[j][i]) - exact[i][j])
                require(deviation <= tolerance, f"{name}: projector element ({i},{j}) for 2S = {t}")
                ratio = deviation / tolerance
                if deviation > PROJECTOR_DEVIATION['deviation'][0]:
                    PROJECTOR_DEVIATION['deviation'] = (deviation, ratio, name, t)
                if ratio > PROJECTOR_DEVIATION['ratio'][1]:
                    PROJECTOR_DEVIATION['ratio'] = (deviation, ratio, name, t)
    return matrix


def check_special(case, dets, matrix):
    n = len(case['classes'])
    classes = case['classes']
    if case['model'] not in ('cis', 'cisd'):
        return
    closed = [p for p in range(n) if classes[p] == 'closed']
    opened = [p for p in range(n) if classes[p] == 'open']
    virtual = [p for p in range(n) if classes[p] == 'virtual']
    n_alpha = case['alpha']['electrons']
    n_beta = case['beta']['electrons']
    target = case['target']
    name = case['name']
    if not opened:
        # RHF: ordinary determinant truncation by replacement rank.
        half = (n_alpha + n_beta) // 2
        reference = determinant(closed, closed, n)
        low, high = (1, 1) if case['model'] == 'cis' else (0, 2)
        if case['model'] == 'cis' and case['twice_spin'] != 0:
            low = 0

        def ordinary(a, b, lowest):
            return [d for d in all_determinants(n, a, b)
                    if lowest <= bin(d & ~reference).count('1') <= high and label(d, case['labels']) == target]
        if n_alpha == n_beta:
            require(set(dets) == set(ordinary(n_alpha, n_beta, low)), f"{name}: RHF space is not the rank truncation")
        else:
            # Same spin-state count as ordinary CIS (rank one) or CISD at M_S = 0.
            space = ordinary(half, half, 1 if case['model'] == 'cis' else 0)
            ordinary_matrix = spin_matrix(space, n, name)
            t = case['twice_spin']
            require(spin_state_count(ordinary_matrix, t) == case['counts'][str(t)][2],
                    f"{name}: RHF spin-state count differs from the ordinary determinant space")
        return
    k = len(opened)
    if case['model'] != 'cis' or case['twice_spin'] != k or n_alpha - n_beta != k:
        return
    # CI-EQ-110: the sector L = 1 at M_S = S_ref, built by replacements.
    reference = determinant(closed + opened, closed, n)

    def replace(pairs):
        bits, sign = reference, 1
        for created, annihilated in pairs:
            result = act(bits, [(True, created), (False, annihilated)])
            if result is None:
                return None
            bits, sign = result[0], sign * result[1]
        return bits
    sets = []
    sets += [replace([(n + o, n + c)]) for c in closed for o in opened]
    sets += [replace([(v, o)]) for o in opened for v in virtual]
    sets += [replace([(v + s * n, c + s * n)]) for c in closed for v in virtual for s in (0, 1)]
    sets += [replace([(n + o, n + c), (v, o)]) for c in closed for o in opened for v in virtual]
    sets += [replace([(n + o1, n + c), (v, o2)]) for c in closed for o1 in opened for o2 in opened
             for v in virtual if o1 != o2]
    require(None not in sets and len(sets) == len(set(sets)), f"{name}: CI-EQ-110 sets overlap")
    nc, nv = len(closed), len(virtual)
    require(len(sets) == nc * k + k * nv + 2 * nc * nv + nc * nv * k + nc * nv * k * (k - 1),
            f"{name}: CI-EQ-110 count")
    wanted = {d for d in sets if label(d, case['labels']) == target}
    require(set(dets) == wanted, f"{name}: ROHF CIS space differs from CI-EQ-110")


def check_dump(data):
    covered = 0
    determinants = 0
    for case in data['cases']:
        check_strings(case, 'alpha')
        check_strings(case, 'beta')
        covered += check_replacements(case, 'alpha') + check_replacements(case, 'beta')
        dets = production_determinants(case)
        check_space(case, dets)
        matrix = check_spin(case, dets)
        check_special(case, dets, matrix)
        determinants += len(dets)
        print(f"{case['name']}: {len(dets)} determinants agree", flush=True)
    print(f"ci-oracle: {len(data['cases'])} cases, {determinants} determinants, "
          f"{covered} strings with replacements checked")
    for kind, title in (('deviation', 'largest projector deviation'), ('ratio', 'largest deviation/bound')):
        deviation, ratio, name, t = PROJECTOR_DEVIATION[kind]
        print(f"ci-oracle: {title}: {float(deviation):.3g} = {100 * float(ratio):.3g} % of its bound "
              f"({name}, 2S = {t})")


# --- Part B: full spin-orbital Hamiltonian ---------------------------------

def dense_hamiltonian(dets, n, nuclear, h, g):
    """Ordered spin pairs, bare Coulomb integrals, no exchange shortcut."""
    index = {bits: j for j, bits in enumerate(dets)}
    matrix = [[Fraction(0) for _ in dets] for _ in dets]
    terms = []
    for (p, q), value in h.items():
        for spin in (0, n):
            terms.append((value, [(True, spin + p), (False, spin + q)]))
    for (p, q, r, s), value in g.items():
        if value:
            for first, second in product((0, n), repeat=2):
                terms.append((value / 2, [(True, first + p), (True, second + r),
                                          (False, second + s), (False, first + q)]))
    for j, bits in enumerate(dets):
        matrix[j][j] = nuclear
        for value, ops in terms:
            result = act(bits, ops)
            if result and result[0] in index:
                matrix[index[result[0]]][j] += result[1] * value
    require(matrix == list(map(list, zip(*matrix))), 'nonsymmetric full-space reference')
    return matrix


def model_integrals(labels, rng, rotate):
    """Exact direct AO sums, evaluating each permutation independently."""
    k = len(labels)
    orbitals = range(k)
    pairs = list(product(orbitals, repeat=2))
    h, g, values = {}, {}, {}
    for p, q in pairs:
        key = tuple(sorted((p, q)))
        if key not in values:
            values[key] = Fraction(rng.randint(-13, 13), 64) if labels[p] == labels[q] else Fraction(0)
        h[p, q] = values[key]
    for p, q in pairs:
        for r, s in pairs:
            key = tuple(sorted((tuple(sorted((p, q))), tuple(sorted((r, s))))))
            if key not in values:
                allowed = labels[p] ^ labels[q] ^ labels[r] ^ labels[s] == 0
                # 15 clears the odd factors of the spin average for k <= 6.
                values[key] = Fraction(15 * rng.randint(-5, 5), 64) if allowed else Fraction(0)
            g[p, q, r, s] = values[key]
    columns = [[(p, Fraction(1))] for p in orbitals]
    if rotate:
        # A permuted Hadamard frame mixing inactive and active AOs.
        for p, mask in enumerate((2, 0, 3, 1)):
            columns[p] = [(i, Fraction((-1)**bin(i & mask).count('1'), 2)) for i in range(4)]

    def transform(tensor, indices):
        total = Fraction(0)
        for factors in product(*(columns[p] for p in indices)):
            term = tensor[tuple(i for i, _ in factors)]
            for _, coefficient in factors:
                term *= coefficient
            total += term
        return total

    return (columns, h, g, {pq: transform(h, pq) for pq in h},
            {pqrs: transform(g, pqrs) for pqrs in g})


def hamiltonian_input(case, seed):
    n = len(case['classes'])
    dets = production_determinants(case)
    check_space(case, dets)
    # These cases have symmetry off (or a vacuum); inactive columns come
    # first, so reordering the full determinants costs one common phase.
    frozen = {'fci-singlet-off': 1, 'rohf2-cis-singlet': 2, 'fci-empty': 2}.get(case['name'], 0)
    k = n + frozen
    labels = [0] * k if frozen else case['labels']
    columns, h, g, mo_h, mo_g = model_integrals(labels, Random(seed), bool(frozen))
    nuclear = Fraction(11, 32)
    core = list(range(frozen))
    active = range(frozen, k)
    vacuum = determinant(core, core, k)
    one = [determinant(core + [p], core, k) for p in active]
    full = []
    for bits in dets:
        a, b = occupations(bits, n)
        full.append(determinant(core + [frozen + p for p in a], core + [frozen + q for q in b], k))
    matrix = dense_hamiltonian([vacuum] + one, k, nuclear, mo_h, mo_g)
    energy = matrix[0][0]
    expected = dense_hamiltonian(full, k, nuclear, mo_h, mo_g)
    groups = {}
    for i, bits in enumerate(dets):
        groups.setdefault(configuration(bits, n), []).append(expected[i][i])
    averages = {key: sum(entries) / len(entries) for key, entries in groups.items()}
    data = [nuclear]
    data.extend(dict(col).get(i, 0) for col in columns for i in range(k))
    data.extend(h.values())
    data.extend(g.values())
    data.append(energy)
    data.extend(matrix[i][j] - (energy if i == j else 0) for i, j in product(range(1, n + 1), repeat=2))
    data.extend(mo_g[key] for key in product(active, repeat=4))
    data.extend(averages[configuration(bits, n)] for bits in dets)
    data.extend(expected[i][j] for j in range(len(dets)) for i in range(len(dets)))
    # All input and expected values are multiples of 1/1024, including
    # the brute-force means. No floating-point interchange or rounding.
    scaled = [x * 1024 for x in data]
    require(all(int(x) == x and abs(x) < 2**24 for x in scaled), 'not exactly encodable')
    return f"{case['name']} {len(dets)} {frozen} " + ' '.join(str(int(x)) for x in scaled)


def check_hamiltonian(executable, cases):
    require(bool(cases), 'empty Hamiltonian suite')
    text = '\n'.join(hamiltonian_input(case, 7100 + i) for i, case in enumerate(cases))
    run = subprocess.run([executable], input=text, text=True, check=False)
    require(run.returncode == 0, f'Hamiltonian tester exited {run.returncode}')
    print(f"ci-oracle: {len(cases)} exact Hamiltonians, "
          f"{sum(len(production_determinants(c))**2 for c in cases)} elements per type")


# --- Part C: exact simple-root brackets ------------------------------------

def spectrum(h, basis):
    """Newton identities in rational kernel coordinates, then sign brackets."""
    def multiply(a, b):
        return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]

    columns = list(zip(*basis))
    image = multiply(h, columns)
    a = multiply(inverse(multiply(basis, columns)), multiply(basis, image))
    require(multiply(columns, a) == image, 'non-invariant spin kernel')
    degree = len(a)
    power, traces, coefficients = a, [], [Fraction(1)]
    for k in range(1, degree + 1):
        traces.append(sum(power[i][i] for i in range(degree)))
        coefficients.append(-sum(c * t for c, t in zip(coefficients, reversed(traces))) / k)
        power = multiply(power, a)

    def sign(x):
        value = coefficients[0]
        for c in coefficients[1:]:
            value = value * x + c
        require(value != 0, 'root at a bracket endpoint')
        return value > 0

    bound = int(max(sum(map(abs, row)) for row in h)) + 1
    roots = []
    left = Fraction(-bound)
    positive = sign(left)
    for i in range(-64 * bound + 1, 64 * bound + 1):
        right = Fraction(i, 64)
        if sign(right) != positive:
            lo, hi = left, right
            for _ in range(300):
                mid = (lo + hi) / 2
                if sign(mid) == positive:
                    lo = mid
                else:
                    hi = mid
            roots.append((lo + hi) / 2)
            positive = not positive
        left = right
    require(len(roots) == degree, 'not all simple roots bracketed')
    return roots


def check_solver(executable):
    n = 4
    _, h, g, _, _ = model_integrals([0] * n, Random(7200), False)
    core = Fraction(-5, 4)
    pairs = [(i, j) for i in range(n) for j in range(i + 1)]
    data = [core, *h.values(), *(g[p + q] for k, p in enumerate(pairs) for q in pairs[:k+1])]
    for singles in (False, True):
        for spin in (0, 1):
            dets = [d for d in all_determinants(n, 1, 1)
                    if not singles or configuration(d, n)[0] == 1]
            matrix = dense_hamiltonian(dets, n, core, h, g)
            shifted = spin_matrix(dets, n, 'solver')
            for i, row in enumerate(shifted):
                row[i] -= 4 * spin * (spin + 1)
            roots = spectrum(matrix, kernel(shifted))
            data.extend([max(sum(map(abs, row)) for row in matrix), *roots])
            print(f'ci-oracle: singles={singles}, spin={spin}: {len(roots)} disjoint brackets')
    # Exact decimal expansion for dyadic inputs and bracket midpoints.
    def decimal(x):
        bits = x.denominator.bit_length() - 1
        require(x.denominator == 2**bits, 'non-dyadic reference')
        return f'{x.numerator * 5**bits}e-{bits}'

    run = subprocess.run([executable, '--oracle'], input=' '.join(map(decimal, data)),
                         text=True, check=False)
    require(run.returncode == 0, f'solver tester exited {run.returncode}')


def one_body(dets, n, matrix):
    """CI-EQ-010 via DET-EQ-101 on full bit patterns, both spins."""
    index = {d: i for i, d in enumerate(dets)}
    out = [[0 for _ in dets] for _ in dets]
    for j, d in enumerate(dets):
        for p, q, spin in product(range(n), range(n), (0, n)):
            result = act(d, [(True, spin+p), (False, spin+q)])
            if result:
                out[index[result[0]]][j] += result[1]*matrix[p][q]
    return out


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def angular_model(n, na, matrices, dets):
    # Isotropic tensor with a=2, b=1. Check the full joint kernels, not
    # just separate lists of spin and angular eigenvalues.
    g = {(p, q, r, t): Fraction(2*(p == q and r == t) + (p == r and q == t)
                                 + (p == t and q == r))
         for p, q, r, t in product(range(n), repeat=4)}
    h = dense_hamiltonian(dets, n, 0, {}, g)
    spin = spin_matrix(dets, n, 'angular')
    square = [[0 for _ in dets] for _ in dets]
    for a in matrices:
        require(all(a[i][j] == -a[j][i] for i, j in product(range(len(dets)), repeat=2)),
                'generator adjoint')
        for op in (h, spin):
            require(multiply(a, op) == multiply(op, a), 'generator commutator')
        for row, values in zip(square, multiply(a, a)):
            for j, value in enumerate(values):
                row[j] -= value
    if n == 2:
        expected = [(1, 8, 0, 1), (3, 0, 4, 2), (5, 0, 0, 1)]
    elif na == 1:
        expected = [(1, 8, 2, 3), (3, 0, 6, 5), (6, 0, 0, 1)]
    else:
        expected = [(3, 15, 0, 1), (6, 3, 6, 5), (8, 3, 2, 3)]
    for energy, s4, value, count in expected:
        rows = [[x - (target if i == j else 0) for j, x in enumerate(row)]
                for op, target in ((h, energy), (spin, s4), (square, value))
                for i, row in enumerate(op)]
        require(len(dets)-rank(rows) == count, f'joint kernel {energy}, {s4}, {value}')
    print(f'ci-oracle: n={n}, alpha={na}, (energy,4S^2,v,count)={expected}', flush=True)


def check_angular(executable):
    rng = Random(7300)
    data = []
    # Infinitesimal rotation of x,y,z and of the real d functions
    # (x^2-y^2,2xy,xz,yz,2z^2-x^2-y^2) about z. Codes are coordinate flips.
    for labels, na, nb, planes in [([1, 2], 1, 1, [(0, 1, 1)]),
                                    ([1, 2, 4], 1, 1, [(1, 2, 1), (2, 0, 1), (0, 1, 1)]),
                                    ([1, 2, 4], 2, 1, [(1, 2, 1), (2, 0, 1), (0, 1, 1)]),
                                    ([0, 3, 5, 6, 0], 1, 0, [(0, 1, 2), (2, 3, 1)]),
                                    ([0, 1, 2, 1, 3], 2, 2, [])]:
        n = len(labels)
        dets = list(all_determinants(n, na, nb))
        matrices = []
        for i, j, scale in planes:
            a = [[0]*n for _ in range(n)]
            a[j][i], a[i][j] = scale, -scale
            if n == 5 and matrices:
                a = [[x+y for x, y in zip(r, s)] for r, s in zip(a, matrices.pop())]
            matrices.append(a)
        if not planes:
            a = [[rng.randrange(-5, 6) for _ in labels] for _ in labels]
            matrices = [[[x-y for x, y in zip(r, s)] for r, s in zip(a, zip(*a))], a]
        actions = [one_body(dets, n, a) for a in matrices]
        if n < 4:
            angular_model(n, na, actions, dets)
        for a, action in zip(matrices, actions):
            for code in sorted({label(d, labels) for d in dets}):
                x = [rng.randrange(-7, 8) if label(d, labels) == code else 0 for d in dets]
                y = [sum(c*z for c, z in zip(row, x)) for row in action]
                data.extend([n, na, nb, code, *labels, *(v for row in a for v in row), len(dets)])
                for d, c, z in zip(dets, x, y):
                    data.extend([d, c, z])
                data.append(sum(z*z for z in y))
    run = subprocess.run([executable, '--oracle'], input=' '.join(map(str, data+[0])),
                         text=True, check=False)
    require(run.returncode == 0, f'angular tester exited {run.returncode}')


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--check-dump', metavar='EXECUTABLE')
    group.add_argument('--check-dump-file', metavar='JSON')
    group.add_argument('--hamiltonian', nargs=2, metavar=('TESTER', 'SPACES'))
    group.add_argument('--solver', metavar='TESTER')
    group.add_argument('--angular', metavar='TESTER')
    arguments = parser.parse_args()
    if arguments.solver or arguments.angular:
        try:
            if arguments.angular:
                check_angular(arguments.angular)
            else:
                check_solver(arguments.solver)
        except Failure as failure:
            print(f'ci-oracle: FAILED: {failure}', file=sys.stderr)
            return 1
        return 0
    if arguments.check_dump or arguments.hamiltonian:
        spaces = arguments.check_dump or arguments.hamiltonian[1]
        run = subprocess.run([spaces, '--dump'], capture_output=True, text=True, check=False)
        if run.returncode != 0:
            print(run.stderr, file=sys.stderr)
            return 1
        data = json.loads(run.stdout)
    else:
        with open(arguments.check_dump_file, encoding='utf-8') as handle:
            data = json.load(handle)
    try:
        if arguments.hamiltonian:
            check_hamiltonian(arguments.hamiltonian[0], data['cases'])
        else:
            check_dump(data)
    except Failure as failure:
        print(f"ci-oracle: FAILED: {failure}", file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
