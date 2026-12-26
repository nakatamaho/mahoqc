#!/usr/bin/env python3
"""Exact checks of the metric step, docs/derivations/scf/hartree-fock.md
("Rounding errors of the retained frame") and
docs/derivations/symmetry/point-groups.md ("Actions in a stored frame").

PROVED for the stated orders, as identities of polynomials with rational coefficients:
SCF-TR-001: SCF-EQ-002, SCF-EQ-107 -> SCF-EQ-006. Any order; Gram matrix
  1 + E, E = E^T; the powers of E commute.
SCF-TR-002: SCF-EQ-006 -> SCF-EQ-105. Any order; letters that do not commute;
  the measured defect E + Z need not be symmetric.
SCF-TR-003: SCF-EQ-103 from S U = U s + R. Three functions, two columns,
  S = S^T, s_j = (root_j)^2 with root_j != 0, all else general.
SCF-TR-004: SCF-EQ-104, terms and rounded partial sums as free symbols, five
  terms (the sum telescopes; the induction is in the document).
SCF-TR-005: SCF-EQ-107 and the defect of a lift C = X V. Three functions, two
  columns, S = S^T, otherwise general.
SCF-TR-006: RHF-EQ-001 -> SCF-EQ-108. Three MOs, two occupied, orthonormal
  reference, real integrals with the eight-fold symmetry, general E = E^T. The first
  form of SCF-EQ-108; the one for canonical orbitals follows by hand.
SYM-TR-001: SYM-EQ-009 -> SYM-EQ-111. Three functions, two columns, S = S^T,
  T and X general.
SYM-TR-002: SYM-EQ-111 -> SYM-EQ-113, the same for an operator O.
SYM-TR-003: the identity of SYM-EQ-114 for ONE rational orthogonal U and ONE
  rotation D repeated on two copies; p is any symmetric matrix over the copies
  (not only a projector), A_g general. The general proof is in the document.

CHECKED ONLY, examples in rational arithmetic, no proof:
SCF-EQ-104, 106, 109, 110 and 113 with every operation rounded to nearest even
  in 5, 8 or 12 bits, unlimited exponents (SCF-AS-001, SCF-AS-002). The lift of
  SCF-EQ-106 is an ordinary product and has no check of its own.
  SCF-EQ-111 for stored vectors that are not eigenvectors to rounding.
  Square roots are enclosed between two rational numbers, and an inequality is
  accepted only if it holds for the unfavourable ends.
The design limit 8 e sqrt(condition) of docs/design/linear-algebra.md is NOT a
  bound: for 256 equal pairs in binary64 one exactly orthonormal frame exceeds
  it when it is rounded. The ratio for 113 and 256 bits is printed as well.
NOT TREATED HERE: SCF-EQ-112, SYM-EQ-112 and the inequality of SYM-EQ-114.
"""

from fractions import Fraction as Q
from itertools import product
from math import isqrt
import random
import sys

try:
    import sympy as sp
except ImportError:
    sys.exit(77)

HALF = sp.Rational(1, 2)


def require(condition, text):
    if not condition:
        raise AssertionError(text)


def zero(matrix, text):
    require(all(sp.cancel(sp.together(x)) == 0 for x in matrix), text)


def general(name, rows, columns):
    return sp.Matrix(rows, columns, lambda i, j: sp.Symbol(f'{name}{i}{j}', real=True))


def symmetric(name, order):
    return sp.Matrix(order, order, lambda i, j: sp.Symbol(f'{name}{min(i, j)}{max(i, j)}', real=True))


def polynomial_step():
    e = sp.Symbol('E')
    p = 1 - e/2
    require(sp.expand(p*(1 + e)*p - 1 - (-sp.Rational(3, 4)*e**2 + e**3/4)) == 0, 'SCF-EQ-006')
    e, z, zt = sp.symbols('E Z Zt', commutative=False)
    left, right = 1 - (e + zt)/2, 1 - (e + z)/2
    w = e/2 - e**2/2
    claimed = (-sp.Rational(3, 4)*e**2 + e**3/4 - (z + zt)/2 - (zt*w + w*z)/2 + zt*(1 + e)*z/4)
    require(sp.expand(left*(1 + e)*right - 1 - claimed) == 0, 'SCF-EQ-105')
    print('proved: SCF-TR-001, SCF-TR-002, any order')


def formation():
    s, u = symmetric('s', 3), general('u', 3, 2)
    roots = sp.symbols('r0 r1', positive=True)
    sigma, inverse = sp.diag(*(r**2 for r in roots)), sp.diag(*(1/r for r in roots))
    x, residual = u*inverse, s*u - u*sigma
    delta = u.T*u - sp.eye(2)
    zero(x.T*s*x - sp.eye(2) - inverse*(delta*sigma + u.T*residual)*inverse, 'SCF-EQ-103')
    print('proved: SCF-TR-003, three functions, two columns')


def carried_sum():
    terms, kept = sp.symbols('t0:5'), sp.symbols('p0:5')
    partial = (0,) + sp.symbols('c1:6')
    errors = [terms[l] - kept[l] + partial[l] + kept[l] - partial[l+1] for l in range(5)]
    require(sp.expand(sum(terms) - partial[-1] - sum(errors)) == 0, 'SCF-EQ-104')
    print('proved: SCF-TR-004, five terms')


def gram_changes():
    s, ds = symmetric('s', 3), symmetric('d', 3)
    c, z, v = general('c', 3, 2), general('z', 3, 2), general('v', 2, 2)
    one = sp.eye(2)
    defect = c.T*s*c - one
    change = c.T*s*z + z.T*s*c + z.T*s*z
    zero((c+z).T*s*(c+z) - one - defect - change, 'SCF-EQ-107, coefficients')
    zero(c.T*(s+ds)*c - one - defect - c.T*ds*c, 'SCF-EQ-107, overlap')
    zero((c*v).T*s*(c*v) - one - (v.T*defect*v + v.T*v - one), 'defect of a lift')
    print('proved: SCF-TR-005, three functions, two columns')


def energy_response():
    def eri(*index):
        i, j, k, l = index
        pairs = sorted((tuple(sorted((i, j))), tuple(sorted((k, l)))))
        return sp.Symbol('g' + ''.join(str(a) for pair in pairs for a in pair), real=True)

    span, pairs = range(3), list(product(range(3), repeat=2))
    h, e, t = symmetric('h', 3), symmetric('e', 3), sp.Symbol('t', real=True)

    def two_electron(density):
        return sp.Matrix(3, 3, lambda i, j: sum(
            density[k, l]*(eri(i, j, k, l) - HALF*eri(i, k, j, l)) for k, l in pairs))

    start = 2*sp.diag(1, 1, 0)
    fock = h + two_electron(start)
    occupied = (sp.eye(3) + t*e/2)[:, :2]
    density = 2*occupied*occupied.T
    # First order only: drop the square of t before the contraction.
    density = density.applyfunc(lambda a: sp.expand(a).coeff(t, 0) + t*sp.expand(a).coeff(t, 1))
    energy = sp.expand((density*h).trace() + HALF*(density*two_electron(density)).trace())
    slope = energy.coeff(t, 1)
    require(sp.expand(slope - 2*sum(e[p, i]*fock[p, i] for i in range(2) for p in span)) == 0,
            'SCF-EQ-108, general orbitals')
    print('proved: SCF-TR-006, three orbitals, two occupied')


def stored_actions():
    names = ([f's{i}{j}' for i in range(3) for j in range(i, 3)] + [f'o{i}{j}' for i in range(3) for j in range(i, 3)]
             + [f'x{i}{j}' for i in range(3) for j in range(2)] + [f't{i}{j}' for i in range(3) for j in range(3)])
    values = dict(zip(names, sp.ring(names, sp.QQ)[1:]))
    s, o = ([[values[f'{name}{min(i, j)}{max(i, j)}'] for j in range(3)] for i in range(3)] for name in 'so')
    x, t = ([[values[f'{name}{i}{j}'] for j in range(n)] for i in range(3)] for name, n in (('x', 2), ('t', 3)))

    def product_of(*factors):
        result = factors[0]
        for factor in factors[1:]:
            result = times(result, factor)
        return result

    def total(*terms):  # Pairs of a sign and a matrix.
        return [[sum(sign*m[i][j] for sign, m in terms) for j in range(len(terms[0][1][0]))]
                for i in range(len(terms[0][1]))]

    xt, tt = turned(x), turned(t)
    a = product_of(xt, s, t, x)
    at, defect = turned(a), less_one(product_of(xt, s, x))
    leak = total((1, times(t, x)), (-1, times(x, a)))
    lt = turned(leak)
    noise = product_of(xt, total((1, product_of(tt, s, t)), (-1, s)), x)
    difference = total((1, less_one(times(at, a))), (-1, noise), (-1, defect), (-1, product_of(at, defect, a)),
                       (1, product_of(lt, s, leak)))
    require(not any(any(row) for row in difference), 'SYM-EQ-111')
    f = product_of(xt, o, x)
    noise = product_of(xt, total((1, product_of(tt, o, t)), (-1, o)), x)
    difference = total((1, product_of(at, f, a)), (-1, f), (-1, noise),
                       (1, product_of(lt, o, t, x)), (1, product_of(xt, tt, o, leak)), (-1, product_of(lt, o, leak)))
    require(not any(any(row) for row in difference), 'SYM-EQ-113')
    print('proved: SYM-TR-001, SYM-TR-002, three functions, two columns')
    cosine, sine = sp.Rational(3, 5), sp.Rational(4, 5)
    turn = sp.Matrix([[cosine, -sine], [sine, cosine]])
    d, copies = sp.diag(turn, turn), symmetric('q', 2)
    p = sp.Matrix(4, 4, lambda i, j: copies[i//2, j//2] if i % 2 == j % 2 else 0)
    k = sp.Matrix([[0, 1, 2, 0], [-1, 0, 1, 3], [-2, -1, 0, 1], [0, -3, -1, 0]])
    u = (sp.eye(4) - k)*(sp.eye(4) + k).inv()
    zero(u.T*u - sp.eye(4), 'orthogonal frame of SYM-EQ-114')
    a, projector = general('a', 4, 4), u*p*u.T
    b = a - u*d*u.T
    zero((a*projector - projector*a - (b*projector - projector*b)).applyfunc(sp.expand), 'SYM-EQ-114')
    print('proved: SYM-TR-003, one frame, two copies of a two-row species')


def rounded(x, bits):
    """Nearest number of the given precision, ties to even, unlimited exponent."""
    if x == 0:
        return Q(0)
    size = abs(x)
    shift = bits - (size.numerator.bit_length() - size.denominator.bit_length())
    scaled = size*Q(2)**shift
    while scaled >= 2**bits:
        scaled, shift = scaled/2, shift - 1
    while scaled < 2**(bits-1):
        scaled, shift = scaled*2, shift + 1
    result = Q(round(scaled))/Q(2)**shift
    return result if x > 0 else -result


def accumulated(m, unit):
    return m*unit/(1 - m*unit)


def addition_error(x, y, total, bits):
    """x + y - total from operations of the type alone, in either order of size."""
    part = rounded(total - x, bits)
    return rounded(rounded(x - rounded(total - part, bits), bits) + rounded(y - part, bits), bits)


def dot(a, b, bits):
    """Ordinary sum, sum with carried errors, and the exact identity SCF-EQ-104."""
    total = low = carried = Q(0)
    for x, y in zip(a, b):
        term = rounded(x*y, bits)
        following = rounded(total + term, bits)
        product_error, sum_error = x*y - term, total + term - following
        require(rounded(product_error, bits) == product_error, 'product error is not representable')
        require(addition_error(total, term, following, bits) == sum_error, 'sum error is not recovered')
        low = rounded(low + rounded(product_error + sum_error, bits), bits)
        carried += product_error + sum_error
        total = following
    require(sum(x*y for x, y in zip(a, b)) == total + carried, 'SCF-EQ-104 in rounded arithmetic')
    return total, rounded(total + low, bits)


def rounded_sums(random_source):
    worse = 0
    for bits, m in product((5, 8, 12), (1, 2, 3, 6, 11)):
        unit = Q(1, 2**bits)
        # Constants of the short proof of SCF-EQ-110.
        growth = (1 + unit)**m - 1
        require(growth <= accumulated(m, unit), 'SCF-EQ-109, constant')
        require((1 + unit)*growth**2 <= accumulated(m, unit)**2, 'SCF-EQ-110, constant')
        for _ in range(200):
            def number():
                return rounded(Q(random_source.randint(-2**bits, 2**bits), 2**random_source.randint(0, 9)), bits)
            a, b = [number() for _ in range(m)], [number() for _ in range(m)]
            if m > 2 and b[-1]:  # Make the sum cancel.
                a[-1] = rounded(-sum(x*y for x, y in zip(a[:-1], b[:-1]))/b[-1], bits)
            exact, scale = sum(x*y for x, y in zip(a, b)), sum(abs(x*y) for x, y in zip(a, b))
            plain, accurate = dot(a, b, bits)
            require(abs(plain - exact) <= accumulated(m, unit)*scale, 'SCF-EQ-109')
            require(abs(accurate - exact) <= unit*abs(exact) + accumulated(m, unit)**2*scale, 'SCF-EQ-110')
            worse += accurate != rounded(exact, bits)
    require(worse > 0, 'the sums with carried errors were all correctly rounded')
    unit = Q(1, 2**8)
    terms = [Q(1), unit, unit**2, Q(-1), -unit]
    require(sum(terms) == unit**2 and dot(terms, [Q(1)]*5, 8)[1] == 0, 'five-term example')
    print('checked: SCF-EQ-104, 109, 110 in 3000 rounded sums;', worse, 'not correctly rounded')


def root(x, digits=600):
    """Two rational numbers that enclose the square root, 2^-digits apart."""
    low = isqrt(x.numerator*4**digits//x.denominator)
    return Q(low, 2**digits), Q(low + 1, 2**digits)


def times(a, b):
    return [[sum(x*y for x, y in zip(row, column)) for column in zip(*b)] for row in a]


def turned(a):
    return [list(row) for row in zip(*a)]


def absolute(a):
    return [[abs(x) for x in row] for row in a]


def less_one(a):
    return [[x - (i == j) for j, x in enumerate(row)] for i, row in enumerate(a)]


def frobenius_squared(a):
    return sum(x*x for row in a for x in row)


def measured_defects(random_source):
    ratio = Q(0)
    for bits, k in product((8, 12), (2, 3, 5)):
        unit = Q(1, 2**bits)
        for _ in range(20):
            # Nearly dependent functions: equal columns plus small parts.
            factor = [[Q(1) if i == 0 else Q(random_source.randint(-9, 9), 64) for _ in range(k)] for i in range(k)]
            for i in range(1, k):
                factor[i][i] += Q(1, 4)
            s = [[rounded(x, bits) for x in row] for row in times(turned(factor), factor)]
            x = [[rounded(Q(random_source.randint(-99, 99), 16), bits) for _ in range(k)] for _ in range(k)]
            exact = times(s, x)
            columns = turned(x)
            image = [[dot(row, column, bits)[1] for column in columns] for row in s]
            plain = [[dot(row, column, bits)[0] for column in columns] for row in s]
            gram = [[dot(left, right, bits)[0] for right in turned(image)] for left in columns]
            true = times(columns, exact)
            first = times(absolute(columns), absolute(exact))
            second = times(absolute(columns), times(absolute(s), absolute(x)))
            for i, j in product(range(k), repeat=2):
                allowed = (accumulated(k+1, unit)*first[i][j]
                           + (1 + accumulated(k, unit))*accumulated(k, unit)**2*second[i][j])
                require(abs(gram[i][j] - true[i][j]) <= allowed, 'SCF-EQ-113')
                ratio = max(ratio, abs(plain[i][j] - exact[i][j])/unit)
            # One stored step, SCF-EQ-106: the product first, then the subtraction.
            defect = [[rounded(y, bits) for y in row] for row in less_one(gram)]
            update = [[dot(row, column, bits)[0] for column in turned(defect)] for row in x]
            ideal = [[a - b/2 for a, b in zip(*rows)] for rows in zip(x, times(x, defect))]
            scale = times(absolute(x), absolute(defect))
            for i, j in product(range(k), repeat=2):
                stored = rounded(x[i][j] - update[i][j]/2, bits)
                allowed = unit*abs(ideal[i][j]) + (1 + unit)*accumulated(k, unit)*scale[i][j]/2
                require(abs(stored - ideal[i][j]) <= allowed, 'SCF-EQ-106')
    require(ratio > 1, 'the ordinary products lost nothing')
    # SCF-EQ-111 for vectors that are far from eigenvectors.
    for _ in range(50):
        u = [[Q(random_source.randint(-9, 9), 8) for _ in range(2)] for _ in range(3)]
        half = [[Q(random_source.randint(-9, 9), 8) for _ in range(3)] for _ in range(3)]
        s, roots = times(turned(half), half), sorted(Q(random_source.randint(1, 40), 8) for _ in range(2))
        x = [[a/r for a, r in zip(row, roots)] for row in u]
        found = root(frobenius_squared(less_one(times(turned(x), times(s, x)))))[1]
        loss = root(frobenius_squared(less_one(times(turned(u), u))))[0]
        error = [[a - b*r*r for a, b, r in zip(*rows, roots)] for rows in zip(times(s, u), u)]
        residual = root(frobenius_squared(error))[0]
        # The square of the spectral norm of U, from below: closed form for two columns.
        g = times(turned(u), u)
        largest = (g[0][0] + g[1][1] + root((g[0][0] - g[1][1])**2 + 4*g[0][1]**2)[0])/2
        require(2*largest >= g[0][0] + g[1][1], 'larger eigenvalue')
        bound = roots[1]/roots[0]*loss + root(largest)[0]*residual/roots[0]**2
        require(found <= bound, 'SCF-EQ-111')
    print('checked: SCF-EQ-106, 111, 113 in rounded examples')


def pair_metric(bits):
    """256 pairs with overlap 1 - 2^-25, one exact frame turned in the plane, rounded once.

    Returns the defect divided by the design limit, and the first-order bound divided by it.
    """
    small, pairs, unit = Q(1, 2**25), 256, Q(1, 2**bits)
    values = (2 - small, small)
    condition = values[0]/values[1]
    require(condition == 67108863, 'condition number of the pairs')
    t = Q(319, 1024)
    cosine, sine = (1 - t*t)/(1 + t*t), 2*t/(1 + t*t)
    s = [[Q(1), 1 - small], [1 - small, Q(1)]]
    # The exact frame: columns (1, 1) and (1, -1) divided by the roots of their norms in s,
    # which are 2 values[0] and 2 values[1], then turned.
    require(times([[1, 1], [1, -1]], times(s, [[1, 1], [1, -1]])) == [[2*values[0], 0], [0, 2*values[1]]]
            and cosine**2 + sine**2 == 1, 'the frame before rounding is orthonormal')
    even, odd = (root(1/(2*x)) for x in values)
    frames = [[[a*cosine + sign*b*sine, -a*sine + sign*b*cosine] for sign in (1, -1)] for a in even for b in odd]
    # Every entry is linear in the two roots and rounding is monotone: equal results at all
    # corners of the enclosures are the correctly rounded entries of the exact frame.
    choices = [[[rounded(x, bits) for x in row] for row in frame] for frame in frames]
    require(all(choice == choices[0] for choice in choices), 'rounding of the exact frame')
    stored = choices[0]
    if bits == sys.float_info.mant_dig:
        require(all(Q(float(x)) == y for a, b in zip(frames[0], stored) for x, y in zip(a, b)), 'binary64')
    defect = root(pairs*frobenius_squared(less_one(times(turned(stored), times(s, stored)))))
    e, order = 2*unit, 2*pairs
    limit = tuple(8*e*x for x in root(condition))
    require(32*order*e/(1 - order*e) < limit[0], 'second term of the limit')
    # 2 unit (s_max sum 1/s)^(1/2) with the exact sum over 256 pairs.
    storage = tuple(2*unit*x for x in root(pairs*(1 + condition)))
    require(defect[1] < storage[0]*(1 + Q(1, 2**20)), 'first-order bound of the storage')
    return defect[0]/limit[1], storage[0]/limit[1]


if __name__ == '__main__':
    source = random.Random(20261226)
    polynomial_step()
    formation()
    carried_sum()
    gram_changes()
    energy_response()
    stored_actions()
    rounded_sums(source)
    measured_defects(source)
    ratios = {bits: pair_metric(bits) for bits in (53, 113, 256)}
    require(ratios[53][0] > 1, 'storage alone exceeds the design limit')
    print('checked: 512 functions, one rounded frame gives', ', '.join(
        f'{float(ratio):.3f} ({bits} bits)' for bits, (ratio, _) in ratios.items()),
        f'times the design limit; first-order bound {float(ratios[53][1]):.6f}')
