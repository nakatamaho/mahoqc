"""Bound evaluator for the tolerances of the integral tests.

docs/verification/integrals.md, "Tolerances", requires the tolerance of a
comparison with an oracle to be the bound of docs/design/integrals.md,
"Range of the scalar type",

    (2 n_rnd eps_p + eps_in) Ibar + 11 t_min N_comb Gamma,

with Ibar the absolute companion of the integral and n_rnd counted for the
evaluation order, evaluated by a tool that applies the formulation's
equations to absolute values. This module is that tool. It is used for
tolerances and for the expected outcome of the range checks only; its values
are never used as references (the references come from the oracles of
tools/reference/integral_oracles/).

Method (a first-order running error analysis). The McMurchie-Davidson
expressions of docs/formulation/integrals/molecular-integrals.md are evaluated
in the order of docs/design/integrals.md, "Evaluation order", on nodes that
carry, besides the value v (in binary64 arithmetic, used only for the
expected outcome of the range checks):

    c  the absolute companion: every input replaced by its absolute value and
       every subtraction by an addition (Boys values stay as they are);
    r  a rounding coefficient, i an input coefficient, b a Boys coefficient,

such that, to first order, the computed value of a type with unit roundoff
eps_p = 2^-p differs from the exact value by at most

    (2 r eps_p + i eps_p + b eps_F) c,

where eps_F = c_F eps_p is the relative error of the Boys values of the type
(docs/design/integrals.md, "Boys function", table; the test supplies c_F).
The factor 2 on r is that of the bound of "Range of the scalar type": it
covers the absolute errors of results below t_min admitted by the range
rule. The rules are

    sum or difference   c = c1 + c2, k = (k1 c1 + k2 c2)/c, r += 1
    product             c = c1 c2, k = k1 + k2, r += 1
    quotient a/b        c = c1/|b|, k = k1 + k2 c2/|b|, r += 1 (b > 0)
    square root         c = sqrt(v), k = k_x c_x/(2 v_x), r += 1
    exp(-x)             c = v, k = k_x c_x (all three), i += 4 (the assumed
                        error of exp, docs/design/integrals.md)
    F_n(w)              c = F_n, k = F_{n+1} k_w c_w / F_n, b += 1

for each coefficient k of r, i, b. Inputs are dyadic rationals exact in
every type (k = 0). The normalization factors of the basis enter with the
input coefficients of docs/design/basis.md, "Precision".

The bound is computed in binary64 (Python floats); every case of the test
generator has companions well inside the range of binary64, which the
evaluator checks.

The expected outcome of the range checks is the rule of "Range of the scalar
type" applied to the exact values of the checked quantities and their terms,
with a margin of the error bound of each node: a quantity is surely accepted,
surely refused, or either. A factor that is exactly zero in the computation
(an exact input zero, a product with such a factor, a sum of such zeros) is
tracked separately from a value that is zero only by cancellation.

Only the Python standard library and mpmath (for the Boys values) are used.
"""

from __future__ import annotations

import math
from typing import Dict, List, Sequence, Tuple

import mpmath

#: Unit roundoff exponents p, smallest normal numbers, and largest finite
#: numbers of the IEEE types for which the range rule is evaluated; binary128
#: and mpfr are far from any value of the test cases (checked below).
RULE_TYPES = {
    "binary32": (24, 2.0 ** -126, (2.0 - 2.0 ** -23) * 2.0 ** 127),
    "binary64": (53, 2.0 ** -1022, (2.0 - 2.0 ** -52) * 2.0 ** 1023),
}
#: c_F of the Boys values per type (docs/design/integrals.md, "Boys
#: function", table: (3 k_e + 75) eps_p + 2 eps_E with k_e the largest series
#: term index for top orders up to 24).
BOYS_UNITS = {"binary32": 302.0, "binary64": 362.0, "binary128": 509.0, "mpfr": 1040.0}
#: Values below or above these bounds would be near the range of binary128
#: or mpfr only if they were below 1e-4000 or above 1e4000; a value of the
#: binary64 evaluation outside them makes the outcome for binary128 and mpfr
#: "either" (it does not occur in the test cases).
WIDE_RANGE = (1e-290, 1e290)
EXP_UNITS = 4.0
#: The binary64 evaluation of v carries its own rounding error, of the order
#: of 1e-15 c; the margins of the rule add it.
FLOAT_SLACK = 1e-13


class Node:
    __slots__ = ("v", "c", "r", "i", "b", "z")

    def __init__(self, v, c, r=0.0, i=0.0, b=0.0, z=False):
        self.v = v
        self.c = c
        self.r = r
        self.i = i
        self.b = b
        self.z = z


def exact(x) -> Node:
    """An input that every type stores exactly."""
    v = float(x)
    return Node(v, abs(v), 0.0, 0.0, 0.0, v == 0.0)


def inexact(x, units: float) -> Node:
    """An input with a relative error of `units` eps_p (input coefficient)."""
    v = float(x)
    return Node(v, abs(v), 0.0, units, 0.0, v == 0.0)


def _is_exact(node: Node) -> bool:
    return node.r == 0.0 and node.i == 0.0 and node.b == 0.0


def _combine(v, c, k1: Node, w1, k2: Node, w2, z) -> Node:
    # A sum or difference of two values that every type stores exactly is
    # computed exactly when it is zero (equal coordinates of two centers), so
    # it is an exact zero in every type, like an exactly zero input.
    z = z or (v == 0 and _is_exact(k1) and _is_exact(k2))
    if c == 0.0:
        return Node(v, 0.0, 0.0, 0.0, 0.0, z)
    return Node(v, c,
                (k1.r * w1 + k2.r * w2) / c + 1.0,
                (k1.i * w1 + k2.i * w2) / c,
                (k1.b * w1 + k2.b * w2) / c, z)


def add(a: Node, b: Node) -> Node:
    # Adding an exact zero is exact: the result is the other operand.
    if b.z:
        return a
    if a.z:
        return b
    return _combine(a.v + b.v, a.c + b.c, a, a.c, b, b.c, a.z and b.z)


def sub(a: Node, b: Node) -> Node:
    if b.z:
        return a
    if a.z:
        return neg(b)
    return _combine(a.v - b.v, a.c + b.c, a, a.c, b, b.c, a.z and b.z)


def neg(a: Node) -> Node:
    return Node(-a.v, a.c, a.r, a.i, a.b, a.z)


def mul(a: Node, b: Node) -> Node:
    return Node(a.v * b.v, a.c * b.c, a.r + b.r + 1.0, a.i + b.i, a.b + b.b, a.z or b.z)


def div(a: Node, b: Node) -> Node:
    m = abs(b.v)
    q = b.c / m
    return Node(a.v / b.v, a.c / m, a.r + b.r * q + 1.0, a.i + b.i * q, a.b + b.b * q, a.z)


def sqrt(a: Node) -> Node:
    v = math.sqrt(a.v)
    q = a.c / (2.0 * a.v)
    return Node(v, v, a.r * q + 1.0, a.i * q, a.b * q, False)


def exp_neg(a: Node) -> Node:
    """exp(-x); the value in mpmath, because a prefactor of the test cases can
    be far below the range of binary64. Every node formed from it (the
    contributions, their sums, and the normalized and transformed elements)
    then carries mpmath values."""
    with mpmath.workdps(20):
        v = mpmath.exp(-mpmath.mpf(a.v))
    return Node(v, v, a.r * a.c, a.i * a.c + EXP_UNITS, a.b * a.c, False)


def integer(n: int) -> Node:
    return exact(n)


def boys_values(nmax: int, w: Node) -> List[Node]:
    """F_0(w), ..., F_nmax(w) at the exact argument w.v, with the error of w
    propagated through dF_n/dw = -F_{n+1}."""
    with mpmath.workdps(30):
        values = [float(_boys(n, w.v)) for n in range(nmax + 2)]
    out = []
    for n in range(nmax + 1):
        f, f1 = values[n], values[n + 1]
        if f == 0.0:
            raise ArithmeticError("a Boys value underflows binary64 in the bound evaluator")
        s = f1 * w.c / f
        out.append(Node(f, f, w.r * s, w.i * s, w.b * s + 1.0, False))
    return out


def _boys(n: int, w: float):
    if w == 0.0:
        return mpmath.mpf(1) / (2 * n + 1)
    a = mpmath.mpf(2 * n + 1) / 2
    x = mpmath.mpf(w)
    return mpmath.gammainc(a, 0, x) / (2 * x ** a)


# ---------------------------------------------------------------------------
# The expected outcome of the range checks.

class RangeRule:
    """Accumulates the outcome of the range rule for binary32 and binary64:
    'A' surely accepted, 'R' surely refused, 'E' either; and for binary128
    and mpfr 'A' unless a value leaves WIDE_RANGE."""

    def __init__(self):
        self.state = {name: "A" for name in RULE_TYPES}
        self.wide = "A"
        self.reasons: Dict[str, List[str]] = {name: [] for name in RULE_TYPES}

    @staticmethod
    def _err(node: Node, p: int) -> float:
        eps = 2.0 ** -p
        units = 2.0 * node.r + node.i + node.b * BOYS_UNITS["binary32" if p == 24 else "binary64"]
        return (units * eps + FLOAT_SLACK) * node.c * 1.5

    def _mark(self, name: str, outcome: str, reason: str) -> None:
        current = self.state[name]
        if outcome == "R" or (outcome == "E" and current == "A"):
            self.state[name] = outcome
        if outcome != "A":
            self.reasons[name].append(reason)

    def _wide(self, *nodes: Node) -> None:
        for node in nodes:
            m = abs(node.v)
            if m != 0.0 and (m < WIDE_RANGE[0] or m > WIDE_RANGE[1]):
                self.wide = "E"

    def quantity(self, q: Node, terms: Sequence[Tuple[Node, Node, Node]], what: str) -> None:
        self._wide(q, *(t[0] for t in terms))
        n = len(terms)
        for name, (p, tmin, largest) in RULE_TYPES.items():
            # Finiteness.
            outcome = "A"
            for node in [q] + [t[0] for t in terms] + [f for t in terms for f in t[1:]]:
                e = self._err(node, p)
                if abs(node.v) - e > largest:
                    outcome = "R"
                elif abs(node.v) + e > largest and outcome == "A":
                    outcome = "E"
            if outcome != "A":
                self._mark(name, outcome, what + " overflow")
                if outcome == "R":
                    continue
            eq = self._err(q, p)
            if abs(q.v) - eq >= n * tmin:
                continue
            surely_below = abs(q.v) + eq < n * tmin
            term_outcome = "A"
            for term, f1, f2 in terms:
                if f1.z or f2.z:
                    continue
                et = self._err(term, p)
                if abs(term.v) - et >= tmin:
                    continue
                factors_nonzero = abs(f1.v) > self._err(f1, p) and abs(f2.v) > self._err(f2, p)
                if abs(term.v) + et < tmin and factors_nonzero:
                    term_outcome = "R"
                    break
                term_outcome = "E"
            if term_outcome == "A":
                continue
            if term_outcome == "R" and surely_below:
                self._mark(name, "R", what)
            else:
                self._mark(name, "E", what)

    def term(self, q: Node, f1: Node, f2: Node, what: str) -> None:
        self.quantity(q, [(q, f1, f2)], what)

    def boys(self, values: Sequence[Node]) -> None:
        self._wide(*values)
        for name, (p, tmin, _) in RULE_TYPES.items():
            for f in values:
                e = self._err(f, p)
                if f.v + e < tmin:
                    self._mark(name, "R", "Boys function")
                    break
                if f.v - e < tmin:
                    self._mark(name, "E", "Boys function")

    def cofactor(self, y: Node, prefactors: Sequence[Node]) -> None:
        for name, (p, tmin, _) in RULE_TYPES.items():
            small_sure = any(x.v + self._err(x, p) < tmin for x in prefactors)
            small_maybe = any(x.v - self._err(x, p) < tmin for x in prefactors)
            if not small_maybe:
                continue
            limit = 2.0 ** p
            e = self._err(y, p)
            if abs(y.v) - e > limit and small_sure:
                self._mark(name, "R", "prefactor cofactor")
            elif abs(y.v) + e > limit:
                self._mark(name, "E", "prefactor cofactor")

    def outcome(self) -> str:
        """Four characters: binary32, binary64, binary128, mpfr."""
        return self.state["binary32"] + self.state["binary64"] + self.wide + self.wide

    def names(self, index: int) -> List[str]:
        """The names of the checked quantities (docs/design/integrals.md,
        "Validation and errors") whose evaluation is refused or undecided for
        the type of position `index` of outcome(), in the order found, each
        once; empty for binary128 and mpfr, whose rule records no names."""
        if index >= len(RULE_TYPES):
            return []
        out: List[str] = []
        for reason in self.reasons[list(RULE_TYPES)[index]]:
            name = reason[:-len(" overflow")] if reason.endswith(" overflow") else reason
            if name not in out:
                out.append(name)
        return out


# ---------------------------------------------------------------------------
# The evaluation (docs/design/integrals.md, "Evaluation order").

def _check_range(node: Node) -> None:
    if not mpmath.isfinite(node.c) or node.c > 1e300:
        raise ArithmeticError("a companion leaves the range of binary64 in the bound evaluator")


class Pair:
    """Pair quantities and E~ coefficients of two primitives (exponents and
    centers as decimal text or numbers, exact in every type)."""

    def __init__(self, xa, ra, xb, rb, a_max: int, b_max: int, rule: RangeRule):
        q = "pair quantity"
        self.a_max, self.b_max = a_max, b_max
        ea, eb = exact(xa), exact(xb)
        ca = [exact(x) for x in ra]
        cb = [exact(x) for x in rb]
        self.exponent_b = eb
        self.zeta = add(ea, eb)
        rule.quantity(self.zeta, [(ea, ea, ea), (eb, eb, eb)], q)
        product = mul(ea, eb)
        rule.term(product, ea, eb, q)
        self.reduced = div(product, self.zeta)
        rule.term(self.reduced, product, self.zeta, q)
        ratio_a = div(ea, self.zeta)
        rule.term(ratio_a, ea, self.zeta, q)
        ratio_b = div(eb, self.zeta)
        rule.term(ratio_b, eb, self.zeta, q)
        self.x_ab, x_pa, x_pb, self.center = [], [], [], []
        for d in range(3):
            xab = sub(ca[d], cb[d])
            rule.quantity(xab, [(ca[d], ca[d], ca[d]), (cb[d], cb[d], cb[d])], q)
            scaled = mul(ratio_b, xab)
            rule.term(scaled, ratio_b, xab, q)
            xpa = neg(scaled)
            xpb = mul(ratio_a, xab)
            rule.term(xpb, ratio_a, xab, q)
            p = add(ca[d], xpa)
            rule.quantity(p, [(ca[d], ca[d], ca[d]), (xpa, ratio_b, xab)], q)
            self.x_ab.append(xab)
            x_pa.append(xpa)
            x_pb.append(xpb)
            self.center.append(p)
        two_zeta = mul(integer(2), self.zeta)
        rule.term(two_zeta, self.zeta, self.zeta, q)
        one = exact(1)
        self.inv_two_zeta = div(one, two_zeta)
        rule.term(self.inv_two_zeta, one, two_zeta, q)
        pi = inexact(math.pi, 1.0)
        pi_over_zeta = div(pi, self.zeta)
        rule.term(pi_over_zeta, pi, self.zeta, q)
        self.root_pi_over_zeta = sqrt(pi_over_zeta)
        rule.term(self.root_pi_over_zeta, pi_over_zeta, pi_over_zeta, q)
        two_pi = inexact(2 * math.pi, 1.0)
        two_pi_over_zeta = div(two_pi, self.zeta)
        rule.term(two_pi_over_zeta, two_pi, self.zeta, q)
        self.minus_two_pi_over_zeta = neg(two_pi_over_zeta)
        xx = mul(self.x_ab[0], self.x_ab[0])
        yy = mul(self.x_ab[1], self.x_ab[1])
        zz = mul(self.x_ab[2], self.x_ab[2])
        distance = add(add(xx, yy), zz)
        self.prefactor = exp_neg(mul(self.reduced, distance))
        # E~ tables: e[d][(i, j)] = list over t.
        self.e = []
        for d in range(3):
            table = {(0, 0): [exact(1)]}
            for i in range(a_max):
                table[(i + 1, 0)] = _raise(table[(i, 0)], i, x_pa[d], self.inv_two_zeta, rule)
            for i in range(a_max + 1):
                for j in range(b_max):
                    table[(i, j + 1)] = _raise(table[(i, j)], i + j, x_pb[d], self.inv_two_zeta,
                                               rule)
            self.e.append(table)

    def coefficient(self, d: int, i: int, j: int, t: int) -> Node:
        return self.e[d][(i, j)][t]


def _raise(previous: List[Node], power: int, shift: Node, inv_two_zeta: Node,
           rule: RangeRule) -> List[Node]:
    out = []
    for t in range(power + 2):
        terms = []
        value = None
        if t >= 1:
            lower = mul(previous[t - 1], inv_two_zeta)
            terms.append((lower, previous[t - 1], inv_two_zeta))
            value = lower
        if t <= power:
            same = mul(shift, previous[t])
            terms.append((same, shift, previous[t]))
            value = same if value is None else add(value, same)
        if t + 1 <= power:
            factor = integer(t + 1)
            upper = mul(factor, previous[t + 1])
            terms.append((upper, factor, previous[t + 1]))
            value = add(value, upper)
        rule.quantity(value, terms, "Hermite coefficient")
        out.append(value)
    return out


def hermite_products(pair: Pair, a, b, rule: RangeRule):
    """E~^{ab}_{tuv} = (E~_t E~_u) E~_v, keyed by (t, u, v)."""
    out = {}
    for t in range(a[0] + b[0] + 1):
        ex = pair.coefficient(0, a[0], b[0], t)
        for u in range(a[1] + b[1] + 1):
            ey = pair.coefficient(1, a[1], b[1], u)
            xy = mul(ex, ey)
            rule.term(xy, ex, ey, "Hermite coefficient")
            for v in range(a[2] + b[2] + 1):
                ez = pair.coefficient(2, a[2], b[2], v)
                e = mul(xy, ez)
                rule.term(e, xy, ez, "Hermite coefficient")
                out[(t, u, v)] = e
    return out


def hermite_coulomb(total: int, varpi: Node, x: Sequence[Node], rule: RangeRule):
    """R^(n)_{tuv} for t + u + v <= total, keyed by (n, t, u, v)."""
    xx, yy, zz = mul(x[0], x[0]), mul(x[1], x[1]), mul(x[2], x[2])
    s = add(add(xx, yy), zz)
    rule.quantity(s, [(xx, x[0], x[0]), (yy, x[1], x[1]), (zz, x[2], x[2])], "Boys argument")
    w = mul(varpi, s)
    rule.term(w, varpi, s, "Boys argument")
    f = boys_values(total, w)
    rule.boys(f)
    two_varpi = mul(integer(2), varpi)
    rule.term(two_varpi, varpi, varpi, "power of 2 varpi")
    base = neg(two_varpi)
    r = {}
    power = exact(1)
    for n in range(total + 1):
        if n > 0:
            nxt = mul(power, base)
            rule.term(nxt, power, base, "power of 2 varpi")
            power = nxt
        value = mul(power, f[n])
        rule.term(value, power, f[n], "Hermite Coulomb integral")
        r[(n, 0, 0, 0)] = value
    for s_total in range(1, total + 1):
        for n in range(total - s_total + 1):
            for t in range(s_total, -1, -1):
                for u in range(s_total - t, -1, -1):
                    v = s_total - t - u
                    lower = [t, u, v]
                    d = 0 if t > 0 else (1 if u > 0 else 2)
                    lower[d] -= 1
                    k = lower[d]
                    shifted = r[(n + 1, lower[0], lower[1], lower[2])]
                    second = mul(x[d], shifted)
                    if k > 0:
                        lowest = list(lower)
                        lowest[d] -= 1
                        below = r[(n + 1, lowest[0], lowest[1], lowest[2])]
                        factor = integer(k)
                        first = mul(factor, below)
                        value = add(first, second)
                        rule.quantity(value, [(first, factor, below), (second, x[d], shifted)],
                                      "Hermite Coulomb integral")
                    else:
                        value = second
                        rule.term(value, x[d], shifted, "Hermite Coulomb integral")
                    r[(n, t, u, v)] = value
    return r


def _overlap_1d(pair: Pair, d: int, i: int, j: int, rule: RangeRule) -> Node:
    e = pair.coefficient(d, i, j, 0)
    value = mul(e, pair.root_pi_over_zeta)
    rule.term(value, e, pair.root_pi_over_zeta, "primitive integral")
    return value


def overlap_cofactor(pair: Pair, a, b, rule: RangeRule) -> Node:
    s = [_overlap_1d(pair, d, a[d], b[d], rule) for d in range(3)]
    sxy = mul(s[0], s[1])
    rule.term(sxy, s[0], s[1], "primitive integral")
    w = mul(sxy, s[2])
    rule.term(w, sxy, s[2], "primitive integral")
    return w


class KineticFactors:
    def __init__(self, pair: Pair, b_max: int, rule: RangeRule):
        e = pair.exponent_b
        squared = mul(e, e)
        rule.term(squared, e, e, "pair quantity")
        self.four = mul(integer(4), squared)
        rule.term(self.four, squared, squared, "pair quantity")
        self.middle = []
        for b in range(b_max + 1):
            factor = integer(2 * (2 * b + 1))
            value = mul(factor, e)
            rule.term(value, factor, e, "pair quantity")
            self.middle.append(value)


def _kinetic_1d(pair: Pair, factors: KineticFactors, d: int, i: int, j: int,
                rule: RangeRule) -> Node:
    s_mid = _overlap_1d(pair, d, i, j, rule)
    s_up = _overlap_1d(pair, d, i, j + 2, rule)
    middle = mul(factors.middle[j], s_mid)
    upper = mul(factors.four, s_up)
    terms = []
    if j >= 2:
        s_low = _overlap_1d(pair, d, i, j - 2, rule)
        lf = integer(j * (j - 1))
        lower = mul(lf, s_low)
        difference = sub(lower, middle)
        terms.append((lower, lf, s_low))
    else:
        difference = neg(middle)
    value = add(difference, upper)
    terms += [(middle, factors.middle[j], s_mid), (upper, factors.four, s_up)]
    rule.quantity(value, terms, "primitive integral")
    return value


def kinetic_cofactor(pair: Pair, factors: KineticFactors, a, b, rule: RangeRule) -> Node:
    q = "primitive integral"
    s = [_overlap_1d(pair, d, a[d], b[d], rule) for d in range(3)]
    dd = [_kinetic_1d(pair, factors, d, a[d], b[d], rule) for d in range(3)]
    x1 = mul(dd[0], s[1]); rule.term(x1, dd[0], s[1], q)
    x = mul(x1, s[2]); rule.term(x, x1, s[2], q)
    y1 = mul(s[0], dd[1]); rule.term(y1, s[0], dd[1], q)
    y = mul(y1, s[2]); rule.term(y, y1, s[2], q)
    z1 = mul(s[0], s[1]); rule.term(z1, s[0], s[1], q)
    z = mul(z1, dd[2]); rule.term(z, z1, dd[2], q)
    total = add(add(x, y), z)
    rule.quantity(total, [(x, x1, s[2]), (y, y1, s[2]), (z, z1, dd[2])], q)
    half = exact(0.5)
    scaled = mul(total, half)
    rule.term(scaled, total, half, q)
    return neg(scaled)


def nuclear_tables(pair: Pair, total: int, nuclei, rule: RangeRule):
    """[(charge node, R table)] for nuclei given as (Z, center)."""
    out = []
    for z, rc in nuclei:
        x = []
        for d in range(3):
            c = exact(rc[d])
            xd = sub(pair.center[d], c)
            rule.quantity(xd, [(pair.center[d], pair.center[d], pair.center[d]), (c, c, c)],
                          "pair quantity")
            x.append(xd)
        out.append((exact(z), hermite_coulomb(total, pair.zeta, x, rule)))
    return out


def nuclear_cofactor(pair: Pair, products, tables, rule: RangeRule) -> Node:
    q = "primitive integral"
    acc = None
    terms = []
    for charge, r in tables:
        sterms = []
        s = None
        for (t, u, v), e in products.items():
            term = mul(e, r[(0, t, u, v)])
            sterms.append((term, e, r[(0, t, u, v)]))
            s = term if s is None else add(s, term)
        rule.quantity(s, sterms, q)
        term = mul(charge, s)
        terms.append((term, charge, s))
        acc = term if acc is None else add(acc, term)
    rule.quantity(acc, terms, q)
    w = mul(acc, pair.minus_two_pi_over_zeta)
    rule.term(w, acc, pair.minus_two_pi_over_zeta, q)
    return w


class Quartet:
    def __init__(self, bra: Pair, ket: Pair, rule: RangeRule):
        q = "pair quantity"
        zeta_eta = mul(bra.zeta, ket.zeta); rule.term(zeta_eta, bra.zeta, ket.zeta, q)
        total = add(bra.zeta, ket.zeta)
        rule.quantity(total, [(bra.zeta,) * 3, (ket.zeta,) * 3], q)
        self.theta = div(zeta_eta, total); rule.term(self.theta, zeta_eta, total, q)
        root = sqrt(total); rule.term(root, total, total, q)
        den = mul(zeta_eta, root); rule.term(den, zeta_eta, root, q)
        constant_value = 2.0 * math.pi ** 2.5
        two_pi_52 = Node(constant_value, constant_value, 4.0, 2.5, 0.0, False)
        self.constant = div(two_pi_52, den); rule.term(self.constant, two_pi_52, den, q)
        self.x_pq = []
        for d in range(3):
            xd = sub(bra.center[d], ket.center[d])
            rule.quantity(xd, [(bra.center[d],) * 3, (ket.center[d],) * 3], q)
            self.x_pq.append(xd)


def inner_sum(tuv, ket_products, r, rule: RangeRule) -> Node:
    t, u, v = tuv
    s = None
    terms = []
    for (tk, uk, vk), e in ket_products.items():
        rv = r[(0, t + tk, u + uk, v + vk)]
        product = mul(e, rv)
        terms.append((product, e, rv))
        signed = neg(product) if (tk + uk + vk) % 2 == 1 else product
        s = signed if s is None else add(s, signed)
    rule.quantity(s, terms, "primitive integral")
    return s


def repulsion_cofactor(bra_products, inner, quartet: Quartet, rule: RangeRule) -> Node:
    q = "primitive integral"
    outer = None
    terms = []
    for tuv, e in bra_products.items():
        term = mul(inner(tuv), e)
        terms.append((term, inner(tuv), e))
        outer = term if outer is None else add(outer, term)
    rule.quantity(outer, terms, q)
    w = mul(outer, quartet.constant)
    rule.term(w, outer, quartet.constant, q)
    return w


def contribution(factors: Node, w: Node, prefactors: Sequence[Node], rule: RangeRule) -> Node:
    """Y = factors W (checked), with the cofactor condition; returns Y Xi."""
    y = mul(factors, w)
    rule.term(y, factors, w, "prefactor cofactor")
    rule.cofactor(y, prefactors)
    prefactor = prefactors[0] if len(prefactors) == 1 else mul(prefactors[0], prefactors[1])
    if len(prefactors) == 2:
        rule.cofactor(y, [prefactor])
    out = mul(y, prefactor)
    _check_range(out)
    return out


# ---------------------------------------------------------------------------
# Whole primitive integrals (unnormalized, no contraction factors).

def primitive_one_electron(kind: str, a, xa, ra, b, xb, rb, nuclei, rule: RangeRule) -> Node:
    la, lb = sum(a), sum(b)
    one = exact(1)
    if kind == "overlap":
        pair = Pair(xa, ra, xb, rb, la, lb, rule)
        w = overlap_cofactor(pair, a, b, rule)
    elif kind == "kinetic":
        pair = Pair(xa, ra, xb, rb, la, lb + 2, rule)
        factors = KineticFactors(pair, lb, rule)
        w = kinetic_cofactor(pair, factors, a, b, rule)
    else:
        pair = Pair(xa, ra, xb, rb, la, lb, rule)
        tables = nuclear_tables(pair, la + lb, nuclei, rule)
        w = nuclear_cofactor(pair, hermite_products(pair, a, b, rule), tables, rule)
    return contribution(one, w, [pair.prefactor], rule)


class RepulsionEvaluator:
    """Repulsion integrals of one primitive quartet (one exponent and center
    per position), for any components, with the shared tables cached.

    The checks of the pair and quartet quantities and of the Hermite Coulomb
    table go to `rule`; those of the Hermite products and inner sums of a ket
    component pair to a rule of that pair (all bra Hermite indices with
    t + u + v <= l_a + l_b, as the module evaluates them); those of the bra
    products and the outer sum to the rule passed to `integral`. The outcome
    of one integral is the combination of the three (RangeRule.combine)."""

    def __init__(self, shells, rule: RangeRule):
        (la, xa, ra), (lb, xb, rb), (lc, xc, rc), (ld, xd, rd) = shells
        self.rule = rule
        self.total_bra = la + lb
        self.bra = Pair(xa, ra, xb, rb, la, lb, rule)
        self.ket = Pair(xc, rc, xd, rd, lc, ld, rule)
        self.quartet = Quartet(self.bra, self.ket, rule)
        self.r = hermite_coulomb(la + lb + lc + ld, self.quartet.theta, self.quartet.x_pq, rule)
        self.kets: Dict = {}

    def ket_data(self, c, d, rule: RangeRule = None):
        key = (tuple(c), tuple(d))
        data = self.kets.get(key)
        if data is None:
            ket_rule = rule if rule is not None else RangeRule()
            kp = hermite_products(self.ket, c, d, ket_rule)
            inner = {}
            for s in range(self.total_bra + 1):
                for t in range(s, -1, -1):
                    for u in range(s - t, -1, -1):
                        tuv = (t, u, s - t - u)
                        inner[tuv] = inner_sum(tuv, kp, self.r, ket_rule)
            data = (inner, ket_rule)
            self.kets[key] = data
        return data

    def integral(self, a, b, c, d, factors: Node = None, rule: RangeRule = None,
                 shared_rule: bool = False) -> Tuple[Node, List[RangeRule]]:
        """The contribution Y Xi of one component combination, and the rules
        that decide its outcome. With shared_rule, every check goes to `rule`
        (a block of contracted functions, whose outcome is that of the
        block)."""
        element_rule = rule if rule is not None else RangeRule()
        inner, ket_rule = self.ket_data(c, d, element_rule if shared_rule else None)
        bp = hermite_products(self.bra, a, b, element_rule)
        w = repulsion_cofactor(bp, lambda tuv: inner[tuv], self.quartet, element_rule)
        f = factors if factors is not None else exact(1)
        node = contribution(f, w, [self.bra.prefactor, self.ket.prefactor], element_rule)
        return node, [self.rule, ket_rule, element_rule]


def combine(rules: Sequence[RangeRule]) -> str:
    """The outcome of several rules: R if any refuses, else E if any is
    undecided, else A; per type."""
    out = []
    for k in range(4):
        chars = [rule.outcome()[k] for rule in rules]
        out.append("R" if "R" in chars else ("E" if "E" in chars else "A"))
    return "".join(out)


def quantity_field(rules: Sequence[RangeRule]) -> str:
    """The quantities a refusal may name, per type, for the outcome
    combine(rules): one entry per type separated by '/', '-' where the outcome
    is A, otherwise the names of every quantity of the rules that is refused
    or undecided for that type, joined by '+', with spaces written as '_'
    ('*' where the rule records no names). The module refuses at the first
    check that fails in its evaluation order, which may differ from the order
    of this evaluator, so a refusal must name one of the quantities listed."""
    outcome = combine(rules)
    entries = []
    for k, ch in enumerate(outcome):
        if ch == "A":
            entries.append("-")
            continue
        names: List[str] = []
        for rule in rules:
            for name in rule.names(k):
                if name not in names:
                    names.append(name)
        entries.append("+".join(n.replace(" ", "_") for n in names) if names else "*")
    return "/".join(entries)


def cartesian_components(l: int):
    return [(ax, ay, l - ax - ay) for ax in range(l, -1, -1) for ay in range(l - ax, -1, -1)]


def units(node: Node) -> Tuple[str, str, str, str]:
    """(companion, r, i, b) of a node, rounded up to three significant digits."""
    return (_up(node.c), _up(node.r), _up(node.i), _up(node.b))


def _up(x):
    """x rounded up to three significant digits, as decimal text."""
    if x == 0:
        return "0"
    with mpmath.workdps(30):
        x = mpmath.mpf(x)
        e = int(mpmath.floor(mpmath.log10(abs(x)))) - 2
        m = int(mpmath.ceil(x / mpmath.mpf(10) ** e * (1 + mpmath.mpf(10) ** -12)))
    return f"{m}e{e}"
