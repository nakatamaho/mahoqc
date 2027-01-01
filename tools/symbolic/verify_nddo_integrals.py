#!/usr/bin/env python3
"""Verification of docs/derivations/nddo/two-center-integrals.md, NDI-TR-001 to NDI-TR-008.

Exact arithmetic: symbols or fractions, nothing is rounded. Kinds of evidence:

  proof    an identity in symbols.
  finite   exact, for the values run only.
  control  a comparison that must NOT hold.

Assumptions: NDI-AS-001 (point-charge model of Dewar and Thiel), NDI-AS-002 (additive terms and separations positive),
STO-AS-001.

Transformations (source -> target):
NDI-TR-001  NDI-EQ-101 -> NDI-EQ-002, 003: radial and angular moments, unequal quantum numbers; moments of the charges.
NDI-TR-002  NDI-EQ-004 -> NDI-EQ-103, 104: explicit interactions against the sum over charges, all 100 integrals, 99 of them
            with the charges and (xy|xy) as replaced by NDI-EQ-009; number of nonzero integrals.
NDI-TR-003  NDI-EQ-004 -> NDI-EQ-105: large distance against derivatives of 1/R contracted with exact moments.
NDI-TR-004  NDI-EQ-106 -> NDI-EQ-006, 007: one-center conditions as integrals, forms without subtraction, leading terms for large
            rho. That the integrals fall with rho and are bounded by these terms is an argument of the text.
NDI-TR-005  NDI-EQ-107 -> NDI-EQ-009: rotation about the axis; control with the square configuration.
NDI-TR-006  NDI-EQ-010 -> NDI-EQ-108: independence of the local frame, orthogonality, form without local axes.
NDI-TR-007  NDI-EQ-009: coincidence limit of the replaced integral, one example.
NDI-TR-008  Places in the print that do not agree with this derivation (controls).

Usage: verify_nddo_integrals.py
Exit status: 0 if every check holds, 1 otherwise, 77 without SymPy.
"""

import itertools
import sys
from fractions import Fraction as F

try:
    import sympy as sp
except ImportError:
    print("SKIP: SymPy is not available")
    sys.exit(77)

FAILURES = []
Q = sp.Rational
AXES = range(3)


def check(name, ok, kind):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


R, A1, A2, B1, B2 = sp.symbols("R D1A D2A D1B D2B", positive=True)
rho = {(a, l): sp.Symbol(f"rho{l}{a}", positive=True) for a in "AB" for l in range(3)}


# ---- charges: index 0 is s, 1 to 3 are p_x, p_y, p_z -------------------------------------------
def unit(i, length):
    return tuple(length if k == i else sp.Integer(0) for k in AXES)


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a):
    return tuple(-x for x in a)


def configuration(i, j, d1, d2):
    """NDI-EQ-001: list of (l, [(charge, position)]) of the distribution phi_i phi_j."""
    i, j = min(i, j), max(i, j)
    origin = unit(0, sp.Integer(0))
    if j == 0:
        return [(0, [(Q(1), origin)])]
    if i == 0:
        v = unit(j - 1, d1)
        return [(1, [(Q(1, 2), v), (Q(-1, 2), minus(v))])]
    if i == j:
        v = unit(i - 1, 2 * d2)
        return [(0, [(Q(1), origin)]), (2, [(Q(1, 4), v), (Q(1, 4), minus(v)), (Q(-1, 2), origin)])]
    a, b = unit(i - 1, d2), unit(j - 1, d2)
    return [(2, [(Q(1, 4), plus(a, b)), (Q(1, 4), minus(plus(a, b))), (Q(-1, 4), plus(a, minus(b))),
                 (Q(-1, 4), plus(b, minus(a)))])]


PAIRS = [(i, j) for i in range(4) for j in range(i, 4)]


def interaction(ca, cb):
    """Sum over charges as a dictionary (l, l', squared distance) -> coefficient; equal terms cancel exactly."""
    result = {}
    for la, qa in ca:
        for lb, qb in cb:
            for x, a in qa:
                for y, b in qb:
                    d = plus(plus(b, (0, 0, R)), minus(a))
                    key = (la, lb, sp.expand(sum(v * v for v in d)))
                    result[key] = result.get(key, 0) + x * y
    return {k: v for k, v in result.items() if v != 0}


SQUARE = {(p, q): interaction(configuration(*p, A1, A2), configuration(*q, B1, B2)) for p in PAIRS for q in PAIRS}


def combine(*terms):
    result = {}
    for factor, part in terms:
        for k, v in part.items():
            result[k] = result.get(k, 0) + factor * v
    return {k: v for k, v in result.items() if v != 0}


MODEL = dict(SQUARE)
MODEL[(1, 2), (1, 2)] = combine((Q(1, 2), SQUARE[(1, 1), (1, 1)]), (Q(-1, 2), SQUARE[(1, 1), (2, 2)]))

# ---- NDI-TR-001 --------------------------------------------------------------------------------
r, za, zb, c, w = sp.symbols("r zeta_a zeta_b cos phi", positive=True)
ok = True
for na, nb, l in itertools.product(range(1, 7), range(1, 7), (1, 2)):
    got = sp.integrate(r**(na + nb + l) * sp.exp(-(za + zb) * r), (r, 0, sp.oo))
    ok &= sp.simplify(got * (za + zb)**(na + nb + l + 1) - sp.factorial(na + nb + l)) == 0
check("radial moments, n from 1 to 6", ok, "proof")
n, zeta = sp.symbols("n zeta", positive=True)
equal = [(sp.factorial(2 * m + 2) / sp.factorial(2 * m) / (2 * zeta)**2 / 5 - (2 * m + 1) * (2 * m + 2) / (20 * zeta**2))
         for m in range(1, 7)]
check("separation D2 for equal exponents", all(sp.simplify(v) == 0 for v in equal), "proof")


def sphere(f):
    return sp.integrate(sp.integrate(sp.expand(f), (w, 0, 2 * sp.pi)), (c, -1, 1)) / (4 * sp.pi)


sine = sp.sqrt(1 - c**2)
direction = (sine * sp.cos(w), sine * sp.sin(w), c)
M1, M2 = sp.symbols("M1 M2", positive=True)       # radial integrals with r^1 and r^2


def exact_moments(i, j):
    """Charge, dipole, traceless quadrupole (3 x_a x_b - r^2 delta)/2 of phi_i phi_j."""
    i, j = min(i, j), max(i, j)
    angular = sp.Integer(1)
    for k in (i, j):
        if k:
            angular *= sp.sqrt(3) * direction[k - 1]
    monopole = sphere(angular) if (i == 0) == (j == 0) else 0
    radial = M1 if (i == 0) != (j == 0) else 0
    dipole = [sp.simplify(sphere(angular * d) * radial) if radial else 0 for d in direction]
    if i and j:
        quad = [[sp.simplify(sphere(angular * (3 * direction[a] * direction[b] - (1 if a == b else 0)) / 2) * M2)
                 for b in AXES] for a in AXES]
    else:
        quad = [[0] * 3 for _ in AXES]
    return sp.simplify(monopole), dipole, quad


def charge_moments(conf):
    q = sum(x for _, part in conf for x, _ in part)
    d = [sp.expand(sum(x * v[a] for _, part in conf for x, v in part)) for a in AXES]
    m = [[sp.expand(sum(x * (3 * v[a] * v[b] - (sum(t * t for t in v) if a == b else 0)) / 2
                        for _, part in conf for x, v in part)) for b in AXES] for a in AXES]
    return q, d, m


ok = True
for p in PAIRS:
    exact = exact_moments(*p)
    model = charge_moments(configuration(*p, M1 / sp.sqrt(3), sp.sqrt(M2 / 5)))
    ok &= exact[0] == model[0]
    ok &= all(sp.simplify(a - b) == 0 for a, b in zip(exact[1], model[1]))
    ok &= all(sp.simplify(exact[2][a][b] - model[2][a][b]) == 0 for a in AXES for b in AXES)
check("moments up to the quadrupole, ten distributions", ok, "proof")


# ---- NDI-TR-002 --------------------------------------------------------------------------------
def v(la, lb, along, across=0):
    """NDI-EQ-102: one reciprocal distance with the shift along the axis and the squared shift across it."""
    return {(la, lb, sp.expand((R + along)**2 + across)): Q(1)}


def total(*terms):
    return combine(*terms)


def explicit():
    """NDI-EQ-103: interactions [A, B] for the names q, mz, mx, Qz, Qx, Qxz."""
    a, b = 2 * A2, 2 * B2
    e = {}
    e["q", "q"] = v(0, 0, 0)
    e["q", "mz"] = total((Q(1, 2), v(0, 1, B1)), (Q(-1, 2), v(0, 1, -B1)))
    e["q", "Qx"] = total((Q(1, 2), v(0, 2, 0, b**2)), (Q(-1, 2), v(0, 2, 0)))
    e["q", "Qz"] = total((Q(1, 4), v(0, 2, b)), (Q(1, 4), v(0, 2, -b)), (Q(-1, 2), v(0, 2, 0)))
    e["mx", "mx"] = total((Q(1, 2), v(1, 1, 0, (A1 - B1)**2)), (Q(-1, 2), v(1, 1, 0, (A1 + B1)**2)))
    e["mz", "mz"] = total((Q(1, 4), v(1, 1, B1 - A1)), (Q(1, 4), v(1, 1, A1 - B1)), (Q(-1, 4), v(1, 1, A1 + B1)),
                          (Q(-1, 4), v(1, 1, -A1 - B1)))
    e["mx", "Qxz"] = total((Q(1, 4), v(1, 2, B2, (A1 - B2)**2)), (Q(-1, 4), v(1, 2, B2, (A1 + B2)**2)),
                           (Q(-1, 4), v(1, 2, -B2, (A1 - B2)**2)), (Q(1, 4), v(1, 2, -B2, (A1 + B2)**2)))
    e["mz", "Qx"] = total((Q(1, 4), v(1, 2, -A1, b**2)), (Q(-1, 4), v(1, 2, A1, b**2)), (Q(-1, 4), v(1, 2, -A1)),
                          (Q(1, 4), v(1, 2, A1)))
    e["mz", "Qz"] = total((Q(1, 8), v(1, 2, b - A1)), (Q(1, 8), v(1, 2, -b - A1)), (Q(-1, 8), v(1, 2, b + A1)),
                          (Q(-1, 8), v(1, 2, A1 - b)), (Q(-1, 4), v(1, 2, -A1)), (Q(1, 4), v(1, 2, A1)))
    e["Qx", "Qx"] = total((Q(1, 8), v(2, 2, 0, (a - b)**2)), (Q(1, 8), v(2, 2, 0, (a + b)**2)), (Q(-1, 4), v(2, 2, 0, a**2)),
                          (Q(-1, 4), v(2, 2, 0, b**2)), (Q(1, 4), v(2, 2, 0)))
    e["Qx", "Qy"] = total((Q(1, 4), v(2, 2, 0, a**2 + b**2)), (Q(-1, 4), v(2, 2, 0, a**2)), (Q(-1, 4), v(2, 2, 0, b**2)),
                          (Q(1, 4), v(2, 2, 0)))
    e["Qx", "Qz"] = total((Q(1, 8), v(2, 2, b, a**2)), (Q(1, 8), v(2, 2, -b, a**2)), (Q(-1, 8), v(2, 2, b)),
                          (Q(-1, 8), v(2, 2, -b)), (Q(-1, 4), v(2, 2, 0, a**2)), (Q(1, 4), v(2, 2, 0)))
    e["Qz", "Qz"] = total(*[(Q(1, 16), v(2, 2, i * b - j * a)) for i in (1, -1) for j in (1, -1)],
                          *[(Q(-1, 8), v(2, 2, i * b)) for i in (1, -1)], *[(Q(-1, 8), v(2, 2, i * a)) for i in (1, -1)],
                          (Q(1, 4), v(2, 2, 0)))
    e["Qxz", "Qxz"] = total(*[(Q(i * j * k, 8), v(2, 2, i * B2 - j * A2, (A2 - k * B2)**2))
                              for i in (1, -1) for j in (1, -1) for k in (1, -1)])
    # NDI-EQ-104: the other order, from exchanging the atoms and turning the axis round
    swap = {A1: B1, B1: A1, A2: B2, B2: A2}
    for first, second in list(e):
        if first != second and (first, second) != ("Qx", "Qy"):
            l1, l2 = (0 if k == "q" else 1 if k[0] == "m" else 2 for k in (first, second))
            sign = (-1)**(l1 + l2)
            e[second, first] = {(lb, la, sp.expand(d.subs(swap, simultaneous=True))): sign * x
                                for (la, lb, d), x in e[first, second].items()}
    return e


NAMED = explicit()
CONTENT = {(0, 0): ["q"], (0, 1): ["mx"], (0, 2): ["my"], (0, 3): ["mz"], (1, 1): ["q", "Qx"], (2, 2): ["q", "Qy"],
           (3, 3): ["q", "Qz"], (1, 2): ["Qxy"], (1, 3): ["Qxz"], (2, 3): ["Qyz"]}


def named(a, b):
    """NDI-EQ-103, 104; y for x on both atoms is the same number, and what is not listed is zero."""
    other = str.maketrans("xy", "yx")
    for key in ((a, b), (a.translate(other), b.translate(other))):
        if key in NAMED:
            return NAMED[key]
    return {}


count, compared, ok = 0, 0, True
for p, q in itertools.product(PAIRS, repeat=2):
    count += bool(MODEL[p, q])
    if (p, q) != ((1, 2), (1, 2)):
        target = combine(*[(1, named(a, b)) for a in CONTENT[p] for b in CONTENT[q]])
        ok &= target == SQUARE[p, q]
        compared += 1
check("explicit interactions against the sum over charges, 99 integrals", ok and compared == 99, "proof")
replaced = combine((Q(1, 2), named("Qx", "Qx")), (Q(-1, 2), named("Qx", "Qy")))
check("the replaced integral from the explicit interactions", replaced == MODEL[(1, 2), (1, 2)], "proof")
check("34 of 100 integrals are not zero", count == 34, "proof")
mirror = {0: 0, 1: 2, 2: 1, 3: 3}
ok = all(MODEL[p, q] == MODEL[tuple(sorted(mirror[i] for i in p)), tuple(sorted(mirror[i] for i in q))]
         for p in PAIRS for q in PAIRS)
check("x and y are equivalent", ok, "proof")

# ---- NDI-TR-003 --------------------------------------------------------------------------------
X = sp.symbols("X Y Z", real=True)
point = {X[0]: 0, X[1]: 0, X[2]: R}
inverse = 1 / sp.sqrt(sum(a * a for a in X))
DERIVATIVES = {}


def derivative(indices):
    indices = tuple(sorted(indices))
    if indices not in DERIVATIVES:
        f = inverse
        for a in indices:
            f = sp.diff(f, X[a])
        DERIVATIVES[indices] = sp.simplify(f.subs(point))
    return DERIVATIVES[indices]


def classical(ma, mb):
    """Interaction of charge, dipole and traceless quadrupole at the origin with those at (0, 0, R)."""
    result = sp.Integer(0)
    parts_a = [((), ma[0])] + [((a,), ma[1][a]) for a in AXES] + [((a, b), ma[2][a][b] / 3) for a in AXES for b in AXES]
    parts_b = [((), mb[0])] + [((a,), mb[1][a]) for a in AXES] + [((a, b), mb[2][a][b] / 3) for a in AXES for b in AXES]
    for ia, x in parts_a:
        for ib, y in parts_b:
            if x != 0 and y != 0:
                # the distance is r_B - r_A + R: a derivative for A changes the sign
                result += (-1)**len(ia) * x * y * derivative(ia + ib)
    return sp.expand(result)


def legendre_coefficients(order):
    """Coefficients g_k(along, rest) of R^-(k+1) in 1/sqrt(R^2 + 2 along R + rest)."""
    along, rest = sp.symbols("along rest")
    g = [sp.Integer(1), -along]
    for k in range(1, order):
        g.append(sp.expand((-(2 * k + 1) * along * g[k] - k * rest * g[k - 1]) / (k + 1)))
    return along, rest, g


along, rest, G = legendre_coefficients(5)


def asymptotic(part, la, lb):
    """Leading power and coefficient of one pair of orders; additive terms included."""
    a = rho["A", la] + rho["B", lb]
    for k in range(6):
        value = 0
        for (i, j, d), x in part.items():
            if (i, j) == (la, lb):
                poly = sp.Poly(d, R)
                value += x * G[k].subs({along: poly.coeff_monomial(R) / 2, rest: poly.coeff_monomial(1) + a**2})
        value = sp.expand(value)
        if value != 0:
            return k + 1, value
    return None


def sector(moments, l):
    return (moments[0] if l == 0 else 0, moments[1] if l == 1 else [0] * 3, moments[2] if l == 2 else [[0] * 3] * 3)


for label, model in (("square configuration", SQUARE), ("with the replaced integral", MODEL)):
    ok = True
    for p, q in itertools.product(PAIRS, repeat=2):
        ma = charge_moments(configuration(*p, A1, A2))
        mb = charge_moments(configuration(*q, B1, B2))
        for la, lb in itertools.product(range(3), repeat=2):
            exact = classical(sector(ma, la), sector(mb, lb))
            got = asymptotic(model[p, q], la, lb)
            if got is None:
                ok &= exact == 0
            else:
                ok &= got[0] == la + lb + 1 and sp.expand(exact - got[1] / R**got[0]) == 0
    check(f"large distance, every pair of orders, {label}", ok, "proof")
LEADING = {k: asymptotic(part, *(0 if n_ == "q" else 1 if n_[0] == "m" else 2 for n_ in k)) for k, part in NAMED.items()}
expected = {("q", "q"): 1, ("q", "mz"): -B1, ("q", "Qx"): -B2**2, ("q", "Qz"): 2 * B2**2, ("mx", "mx"): A1 * B1,
            ("mz", "mz"): -2 * A1 * B1, ("mx", "Qxz"): -3 * A1 * B2**2, ("mz", "Qx"): -3 * A1 * B2**2,
            ("mz", "Qz"): 6 * A1 * B2**2, ("Qx", "Qx"): 9 * A2**2 * B2**2, ("Qx", "Qy"): 3 * A2**2 * B2**2,
            ("Qx", "Qz"): -12 * A2**2 * B2**2, ("Qz", "Qz"): 24 * A2**2 * B2**2, ("Qxz", "Qxz"): -12 * A2**2 * B2**2}
bad = [(k, LEADING[k]) for k in expected if sp.expand(LEADING[k][1] - expected[k]) != 0]
check(f"table of leading terms {bad if bad else ''}", not bad, "proof")

closed = combine((2, NAMED["q", "Qx"]), (1, NAMED["q", "Qz"]))
power = asymptotic(closed, 0, 2)
check(f"closed p shell next to a monopole: leading power R^-{power[0]}", power[0] == 5, "proof")

# ---- NDI-TR-004 --------------------------------------------------------------------------------
g, D = sp.symbols("rho D", positive=True)


def coincident(part, l):
    """Interaction of an atom with itself at R = 0."""
    same = {A1: D, B1: D, A2: D, B2: D, R: 0}
    return sum(x / sp.sqrt(d.subs(same) + 4 * g**2) for (i, j, d), x in part.items() if i == j == l)


dipole = coincident(SQUARE[(0, 3), (0, 3)], 1)
quadrupole = coincident(SQUARE[(1, 3), (1, 3)], 2)
s1, s2 = sp.sqrt(g**2 + D**2), sp.sqrt(g**2 + 2 * D**2)
check("one-center dipole condition", sp.simplify(dipole - (1 / g - 1 / s1) / 4) == 0, "proof")
check("the same for the dipole across the axis", sp.simplify(coincident(SQUARE[(0, 1), (0, 1)], 1) - dipole) == 0, "proof")
check("one-center quadrupole condition", sp.simplify(quadrupole - (1 / g - 2 / s1 + 1 / s2) / 8) == 0, "proof")
a, b, h = sp.symbols("s1 s2 h", positive=True)
# the forms without subtraction, with s1^2 and s2^2 eliminated
d2 = a**2 - g**2
form1 = d2 / (4 * g * a * (g + a))
check("dipole form without subtraction", sp.simplify(form1 - (1 / g - 1 / a) / 4) == 0, "proof")
form2 = d2**2 / 4 * (b + g + a) / (g * a * b * (g + a) * (a + b) * (b + g))
difference = sp.numer(sp.together(form2 - (1 / g - 2 / a + 1 / b) / 8))
remainder = sp.rem(sp.Poly(sp.expand(difference), b), sp.Poly(b**2 - 2 * a**2 + g**2, b))
check("quadrupole form without subtraction", sp.simplify(remainder.as_expr()) == 0, "proof")
t = sp.Symbol("t", positive=True)
x1, x2 = sp.symbols("x1 x2", positive=True)
one = sp.integrate((g**2 + x1)**Q(-3, 2), (x1, 0, D**2)) / 8
check("dipole condition as an integral of a positive, decreasing function", sp.simplify(one - (1 / g - 1 / s1) / 4) == 0, "proof")
inner = sp.integrate((g**2 + x1 + x2)**Q(-5, 2), (x1, 0, D**2))
two = Q(3, 32) * sp.integrate(sp.expand(inner), (x2, 0, D**2))
check("quadrupole condition as such an integral", sp.simplify(two - (1 / g - 2 / s1 + 1 / s2) / 8) == 0, "proof")
series1 = sp.series(((1 / g - 1 / s1) / 4).subs(g, 1 / t), t, 0, 5).removeO()
series2 = sp.series(((1 / g - 2 / s1 + 1 / s2) / 8).subs(g, 1 / t), t, 0, 7).removeO()
check("starting value, dipole", sp.expand(series1 - D**2 * t**3 / 8) == 0, "proof")
check("starting value, quadrupole, with the fourth power of D", sp.expand(series2 - 3 * D**4 * t**5 / 32) == 0, "proof")

# ---- NDI-TR-005 --------------------------------------------------------------------------------
NUMBERS = {A1: F(7, 9), B1: F(2, 3), A2: F(5, 7), B2: F(4, 9), R: F(5, 2)}


def tensor(model):
    """Integrals as linear forms in independent reciprocal distances: dictionary of coefficients."""
    full = {}
    for p, q in itertools.product(PAIRS, repeat=2):
        part = {}
        for (la, lb, d), x in model[p, q].items():
            key = (la, lb, sp.expand(d))
            part[key] = part.get(key, 0) + F(int(x.p), int(x.q))
        for i in {p, p[::-1]}:
            for j in {q, q[::-1]}:
                full[i + j] = part
    return full


def rotate(full, matrix):
    """All four indices with the same matrix over (s, x, y, z)."""
    result = {}
    terms = [(k, part) for k, part in full.items() if part]
    for target in itertools.product(range(4), repeat=4):
        new = {}
        for source, part in terms:
            factor = F(1)
            for i, j in zip(source, target):
                factor *= matrix[i][j]
                if factor == 0:
                    break
            if factor:
                for k, x in part.items():
                    new[k] = new.get(k, 0) + factor * x
        result[target] = {k: x for k, x in new.items() if x != 0}
    return result


def about_z(co, si):
    return [[F(1), 0, 0, 0], [0, co, si, 0], [0, -si, co, 0], [0, 0, 0, F(1)]]


LOCAL, PRINTED = tensor(MODEL), tensor(SQUARE)
turn = about_z(F(3, 5), F(4, 5))
check("rotation about the axis by an angle with cosine 3/5", rotate(LOCAL, turn) == {k: v for k, v in LOCAL.items()}, "finite")
check("reflection x -> -x", rotate(LOCAL, [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]) == LOCAL, "finite")
check("control: square configuration for (xy|xy)", rotate(PRINTED, turn) != PRINTED, "control")
# For every angle: the xy block under rotation by w depends on cos 2w, sin 2w; the condition is linear.
J, K_, L_ = sp.symbols("J K L")
cw, sw = sp.symbols("cw sw")
block = {(0, 0, 0, 0): J, (1, 1, 1, 1): J, (0, 0, 1, 1): K_, (1, 1, 0, 0): K_}
for key in ((0, 1, 0, 1), (0, 1, 1, 0), (1, 0, 0, 1), (1, 0, 1, 0)):
    block[key] = L_
o = ((cw, sw), (-sw, cw))
ok = True
for target in itertools.product(range(2), repeat=4):
    value = sum(x * o[k[0]][target[0]] * o[k[1]][target[1]] * o[k[2]][target[2]] * o[k[3]][target[3]]
                for k, x in block.items())
    change = sp.expand(value - block.get(target, 0))
    reduced = sp.rem(sp.Poly(sp.expand(change.subs(L_, (J - K_) / 2)), sw), sp.Poly(sw**2 + cw**2 - 1, sw)).as_expr()
    ok &= sp.expand(reduced) == 0
check("any angle: the condition (xy|xy) = ((xx|xx)-(xx|yy))/2 suffices", ok, "proof")


# ---- NDI-TR-006 --------------------------------------------------------------------------------
def quaternion(q0, q1, q2, q3):
    """Rational rotation matrix, rows are the local axes."""
    m = F(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3)
    o3 = [[F(q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3), F(2 * (q1 * q2 + q0 * q3)), F(2 * (q1 * q3 - q0 * q2))],
          [F(2 * (q1 * q2 - q0 * q3)), F(q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3), F(2 * (q2 * q3 + q0 * q1))],
          [F(2 * (q1 * q3 + q0 * q2)), F(2 * (q2 * q3 - q0 * q1)), F(q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3)]]
    return [[F(1), 0, 0, 0]] + [[0] + [x / m for x in row] for row in o3]


def times(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


frame = quaternion(1, 2, -1, 3)
identity = [[sum(frame[i][k] * frame[j][k] for k in range(4)) for j in range(4)] for i in range(4)]
check("local axes are orthonormal", identity == [[int(i == j) for j in range(4)] for i in range(4)], "finite")
other = times(turn, frame)                       # same third axis, other first and second
check("the same third axis", other[3] == frame[3] and other[1] != frame[1], "finite")
TURNED = rotate(LOCAL, frame)
check("integrals do not depend on the first two axes", TURNED == rotate(LOCAL, other), "finite")


def without_axes(e):
    """NDI-EQ-108: all integrals from the unit vector e alone."""
    def g(text):
        return LOCAL[tuple("sxyz".index(c) for c in text)]

    def delta(i, j):
        return int(i == j)

    along = combine((1, g("szzz")), (-1, g("szxx")), (-2, g("sxxz")))
    flipped = combine((1, g("zzsz")), (-1, g("xxsz")), (-2, g("xzsx")))
    b, c = combine((1, g("zzxx")), (-1, g("xxyy"))), combine((1, g("xxzz")), (-1, g("xxyy")))
    f = combine((1, g("xzxz")), (-1, g("xyxy")))
    d = combine((1, g("zzzz")), (-1, g("zzxx")), (-1, g("xxzz")), (1, g("xxyy")), (-4, g("xzxz")), (2, g("xyxy")))
    result = {}
    for key in itertools.product(range(4), repeat=4):
        i, j, k, l = key
        p1, p2 = [x for x in (i, j) if x], [x for x in (k, l) if x]
        v = (1, *e)
        if len(p1) == 1 and len(p2) == 1:
            part = combine((delta(p1[0], p2[0]), g("sxsx")), (v[p1[0]] * v[p2[0]], combine((1, g("szsz")), (-1, g("sxsx")))))
        elif len(p1) == 2 and len(p2) == 2:
            part = combine((delta(i, j) * delta(k, l), g("xxyy")), (v[i] * v[j] * delta(k, l), b),
                           (delta(i, j) * v[k] * v[l], c), (v[i] * v[j] * v[k] * v[l], d),
                           (delta(i, k) * delta(j, l) + delta(i, l) * delta(j, k), g("xyxy")),
                           (v[i] * v[k] * delta(j, l) + v[i] * v[l] * delta(j, k) + v[j] * v[k] * delta(i, l)
                            + v[j] * v[l] * delta(i, k), f))
        elif len(p1) + len(p2) == 3:
            (m,), (r_, t_) = (p1, p2) if len(p1) == 1 else (p2, p1)
            first = len(p1) == 1
            part = combine((v[m] * delta(r_, t_), g("szxx" if first else "xxsz")),
                           (delta(m, r_) * v[t_] + delta(m, t_) * v[r_], g("sxxz" if first else "xzsx")),
                           (v[m] * v[r_] * v[t_], along if first else flipped))
        elif len(p1) == len(p2) == 0:
            part = g("ssss")
        elif len(p1) + len(p2) == 1:
            part = combine((v[(p1 + p2)[0]], g("szss" if p1 else "sssz")))
        else:
            (m, r_), names = (p1, ("xxss", "zzss")) if p1 else (p2, ("ssxx", "sszz"))
            part = combine((delta(m, r_), g(names[0])), (v[m] * v[r_], combine((1, g(names[1])), (-1, g(names[0])))))
        result[key] = part
    return result


check("integrals from the direction of the bond alone, 256 components", without_axes(frame[3][1:]) == TURNED, "finite")
check("control: the opposite direction", without_axes([-x for x in frame[3][1:]]) != TURNED, "control")
check("control: with the square configuration they do", rotate(PRINTED, frame) != rotate(PRINTED, other), "control")

# ---- NDI-TR-007 --------------------------------------------------------------------------------
replaced = sum(x / sp.sqrt(d.subs({A2: D, B2: D, R: 0}) + 4 * g**2) for (i, j, d), x in MODEL[(1, 2), (1, 2)].items())
value = sp.simplify(replaced.subs({g: 1, D: 1}))
square = quadrupole.subs({g: 1, D: 1})
check("control: for rho = D = 1 the replaced integral does not meet the one-center condition at R = 0", sp.simplify(value - square) != 0,
      "control")
print(f"       rho = D = 1: replaced {sp.N(value, 6)}, square {sp.N(square, 6)}")

# ---- NDI-TR-008: places in the print ------------------------------------------------------------
wrong = total((Q(1, 4), v(1, 1, B1 - A1)), (Q(-1, 4), v(1, 1, A1 + B1)), (Q(-1, 4), v(1, 1, -A1 - B1)), (Q(1, 4), v(1, 1, -A1)))
check("control: Dewar and Thiel (57), last term without the separation of B", wrong != NAMED["mz", "mz"], "control")
wrong = dict(NAMED["Qxz", "Qxz"])
last = (2, 2, sp.expand((R - A2 + B2)**2 + (A2 + B2)**2))
check("the last term of (65) is negative", wrong[last] == Q(-1, 8), "proof")
halves = (1 / g - 2 / sp.sqrt(g**2 + D**2 / 2) + 1 / s1) / 8
check("control: Thiel and Voityuk (24) with half the squared separation", sp.simplify(halves - quadrupole) != 0, "control")
halves = halves.subs(D, sp.sqrt(2) * D)
check("(24) with twice the squared separation", sp.simplify(halves - quadrupole) == 0, "proof")

print(f"{len(FAILURES)} failures")
sys.exit(1 if FAILURES else 0)
