#!/usr/bin/env python3
"""Reference values for the tests of the derivative integrals (M5 part A).

The values are written to the line-oriented text file

    modules/integrals/tests/data/derivative-integrals-references.txt

read by modules/integrals/tests/test_derivatives.cpp (docs/verification/
gradients.md, "A. Derivative integrals" and "Implementation correctness").

Oracle (docs/verification/gradients.md, "A. Derivative integrals", primary
oracle). Every reference value is a fourth-order central finite difference

    D(h) = [8 (I(+h) - I(-h)) - (I(+2h) - I(-2h))] / (12 h)

of independent integrals I from oracle 3 of tools/reference/integral_oracles/
(Obara-Saika with the Head-Gordon-Pople horizontal step, verified by double
evaluation), evaluated with one center displaced by +-h, +-2h: the center of
the shell of one center slot (the other shells and the nuclei fixed), or the
position of one nucleus in the attraction of that nucleus alone (the
operator-center term, the shells fixed). The driver does not use raising or
lowering of powers (DRV-EQ-001) and shares no code with the C++ module.

    table   oracle digits   step h        written digits
    ieee    60              2^-34 bohr    40     (binary32, binary64, binary128)
    mpfr    200             2^-100 bohr   100    (mpfr at 256 bits)

The ieee table uses the steps of the verification plan (h between 1e-12 and
1e-10 bohr at 60 digits; 2^-34 = 5.8e-11). Its accuracy, about 1e-30 relative,
is far below the tolerance of binary32 and binary64 and near that of
binary128; the mpfr table applies the same method with more digits and a
smaller step so that mpfr at 256 bits can be compared at its own precision
(clarified in implementation, M5 part A). The difference between D(h) and
D(h/2) estimates the error of the oracle; it is written with each value and
used only as such an estimate (added to the tolerance), never to extrapolate.
A value is accepted only when that estimate is below 1e-25 (ieee) or 1e-85
(mpfr) times the absolute companion of the element, otherwise the generator
stops.

Cross-check (docs/verification/gradients.md, "Exact raising identity"): for
the single-primitive blocks marked `exact`, the overlap and kinetic-energy
derivatives of the Cartesian elements are also computed exactly with SymPy,
by integrating the symbolic derivative of the primitive of GBS-EQ-001 with
respect to its center, and must agree with the finite difference to 1e-25
relative to the companion.

Contraction, normalization (GBS-EQ-005 to GBS-EQ-007, GBS-EQ-019) and the
solid-harmonic transformation (GBS-EQ-015 to GBS-EQ-017) use the functions
of tools/reference/integrals-test-values.py and basis-test-values.py, applied
to the derivative of each Cartesian primitive (DRV-EQ-002: the coefficients
of the original indices are kept).

Tolerance data. The absolute companion and the rounding, input and Boys
coefficients (c, r, i, b) of every element come from the bound evaluator
tools/reference/integral_bounds.py applied to the evaluation order of the
derivative kernels (docs/design/gradients.md, "Derivative integrals (part
A)", evaluation order clarified in implementation, M5 part A), as for the M2
integrals. They are used for the tolerance and for the expected outcome of
the range checks only, never as references. Every block of this file is
accepted by the range checks in every type (the generator stops otherwise).
The tolerance of a comparison is that of modules/integrals/tests/
reference_support.hpp,

    (2 r + i + b c_F) eps_p c / (1 - ...) + 11 t_min N_comb Gamma + 2 eps_p |D|,

plus twice the written estimate of the oracle error.

Inputs: dyadic rationals with at most 24 significant bits, exact in every
type, chosen for these tests (the centers and contracted shells of the M2
test generator and two single-primitive shells with a tight and a diffuse
exponent); none is taken from a published basis set or another program.

Format (lines starting with '#' are comments):

    center <id> <x> <y> <z>
    nuclei <id> <count> (<Z> <center id>)...
    shell <id> <l> <center id> <n> (<exponent> <coefficient>)...
    block <table> one <shell 1> <shell 2> <nuclei id> <N_comb> <Gamma cart> <Gamma sph> <outcome>
    d S|T|V|W <functions> <slot> <dir> <p> <q> <value> <estimate> <c> <r> <i> <b>
    block <table> two <shell 1> <shell 2> <shell 3> <shell 4> <nuclei id> <N_comb> <Gamma cart> <Gamma sph> <outcome>
    d G <functions> <slot> <dir> <p> <q> <r> <s> <value> <estimate> <c> <r> <i> <b>
    basisset <id> <nuclei id> <n> <shell id>...

A shell id is <l>-<center>-<kind>, kind 3, 2, 1 (the contracted shells of
three, two and one primitives of the M2 generator), t (one primitive, exponent
1024) or w (one primitive, exponent 0.050048828125). The `d` lines belong to
the block above them. S, T: overlap and kinetic-energy derivatives at center
slot <slot> (0 or 1, the first or second shell) in direction <dir> (0, 1, 2 for
x, y, z); V: the basis-function part of the attraction of all nuclei of the
nuclei set at that slot; W: the operator-center term of the nucleus at
position <slot> of the nuclei set; G: repulsion derivatives at slot 0 to 3.
<functions> is cartesian or spherical, and the element indices are positions
of GBS-EQ-003 or GBS-EQ-012 from 0. A block lists, for a set of elements (all
of them, or a fixed random sample of a large block), every slot and direction
and, for one-electron blocks, the operator term of every nucleus, so that the
translational sum rules DRV-EQ-008 can be formed from the lines. A basisset
line names a basis of whole shells; the blocks after it are the repulsion
blocks of every ordered shell quartet of that basis, all elements, used for
the comparison of the canonical-quartet weighting with the full loop.

Requires SymPy and mpmath. To regenerate the data file (about 10 to 30
minutes with two processes on a shared machine; --jobs sets the number of
processes):

    python3 tools/reference/derivative-integrals-test-values.py --data modules/integrals/tests/data
"""

from __future__ import annotations

import argparse
import importlib.util
import itertools
import os
import random
import sys
import time
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

import mpmath

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import integral_bounds as ib  # noqa: E402
from integral_oracles import Shell  # noqa: E402
from integral_oracles import obara_saika as oracle3  # noqa: E402


def _load(name, file_name):
    spec = importlib.util.spec_from_file_location(name, HERE / file_name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# The M2 generator: centers, contracted shells, primitive factors, component
# normalizations, U^(l), the solid-harmonic transformation of values and
# bound nodes, and the number format.
ITV = _load("integrals_test_values", "integrals-test-values.py")

#: Oracle digits, step exponent k (h = 2^-k), written digits, and the largest
#: accepted estimate of the oracle error relative to the companion.
TABLES = {
    "ieee": (60, 34, 40, mpmath.mpf("1e-25")),
    "mpfr": (200, 100, 100, mpmath.mpf("1e-85")),
}

CENTERS = {name: ITV.CENTERS[name] for name in ("A", "B", "C", "D", "F", "M", "WO", "WH1", "WH2")}

NUCLEI = {
    "ABC": [(8, "A"), (1, "B"), (3, "C")],
    "ABM": [(8, "A"), (1, "B"), (2, "M")],     # a nucleus at the product center M
    "AFC": [(8, "A"), (1, "F"), (3, "C")],
    "AC": [(8, "A"), (3, "C")],
    "ABCD": [(8, "A"), (1, "B"), (3, "C"), (1, "D")],
    "W": [(8, "WO"), (1, "WH1"), (1, "WH2")],
}

SHELL_KINDS = {
    "3": ITV.THREE,
    "2": ITV.TWO,
    "1": ITV.ONE,
    "t": [("1024", "1")],
    "w": [("0.050048828125", "1")],
}

#: The whole basis of the canonical-quartet test: on the oxygen atom of the
#: water-like molecule W an s shell of two primitives and a p shell of one, on
#: the first hydrogen atom an s shell of one primitive (the p shell exercises
#: the element orders within blocks of the canonical shell quartets).
BASIS_SETS = {"Wsp": ("W", ["0-WO-2", "1-WO-1", "0-WH1-1"])}

#: Blocks with more elements than this have a fixed random sample of
#: SAMPLE[n] elements per kind (n = 2 or 4 indices).
SMALL = {2: 9, 4: 27}
SAMPLE = {2: 4, 4: 6}

PI = "primitive integral"


def shell_data(shell_id):
    l_text, center_name, kind = shell_id.split("-")
    return int(l_text), center_name, SHELL_KINDS[kind]


def center(name):
    return CENTERS[name]


def nuclei_of(name):
    return [(z, center(c)) for z, c in NUCLEI[name]]


def check_exact_inputs() -> None:
    texts = set()
    for c in CENTERS.values():
        texts.update(c)
    for prims in SHELL_KINDS.values():
        for e, d in prims:
            texts.update([e, d])
    for text in texts:
        value = abs(Fraction(text))
        if value == 0:
            continue
        numerator, denominator = value.numerator, value.denominator
        if denominator & (denominator - 1):
            raise SystemExit(f"{text} is not dyadic")
        while numerator % 2 == 0:
            numerator //= 2
        if numerator.bit_length() > 24:
            raise SystemExit(f"{text} has more than 24 significant bits")


# ---------------------------------------------------------------------------
# Finite differences of oracle 3.

def displaced(point, direction, delta):
    """A center (decimal text or mpf) with one coordinate displaced by delta,
    as mpf; exact for the dyadic inputs and steps used here."""
    out = [mpmath.mpf(x) for x in point]
    out[direction] = out[direction] + delta
    return tuple(out)


def central_differences(evaluate, k, dps):
    """D(h) and D(h/2) for h = 2^-k of a function returning a list of mpf.

    `evaluate(delta)` is called at delta in {+-h/2, +-h, +-2h}."""
    with mpmath.workdps(dps + 40):
        h = mpmath.ldexp(1, -k)
        values = {}
        for m in (-4, -2, -1, 1, 2, 4):  # multiples of h/2
            values[m] = evaluate(m * h / 2)
        size = len(values[1])
        d_h, d_half = [], []
        for e in range(size):
            plus_h, minus_h = values[2][e], values[-2][e]
            plus_2h, minus_2h = values[4][e], values[-4][e]
            plus_half, minus_half = values[1][e], values[-1][e]
            d_h.append((8 * (plus_h - minus_h) - (plus_2h - minus_2h)) / (12 * h))
            d_half.append((8 * (plus_half - minus_half) - (plus_h - minus_h)) / (6 * h))
    return d_h, d_half


def contracted_one(la, lb, prims_a, ra, prims_b, rb, nuclei, dps, factors_a, factors_b,
                   key):
    """A contracted Cartesian one-electron block (before the component
    normalizations) of oracle 3: `key` overlap, kinetic, or
    nuclear_attraction; element p + n_a q."""
    na, nb = len(ib.cartesian_components(la)), len(ib.cartesian_components(lb))
    out = [mpmath.mpf(0)] * (na * nb)
    for g1, (xa, _) in enumerate(prims_a):
        for g2, (xb, _) in enumerate(prims_b):
            blocks = oracle3.one_electron_blocks(Shell(la, xa, ra), Shell(lb, xb, rb), nuclei,
                                                 dps=dps)
            f = factors_a[g1] * factors_b[g2]
            for q in range(nb):
                for p in range(na):
                    out[p + na * q] += f * blocks[key][p][q]
    return out


def contracted_two(ls, prims, centers_, dps, factors):
    """A contracted Cartesian repulsion block (before the component
    normalizations) of oracle 3; element p + n_0 (q + n_1 (r + n_2 s))."""
    n = [len(ib.cartesian_components(l)) for l in ls]
    out = [mpmath.mpf(0)] * (n[0] * n[1] * n[2] * n[3])
    for g in itertools.product(*[range(len(p)) for p in prims]):
        shells = [Shell(ls[k], prims[k][g[k]][0], centers_[k]) for k in range(4)]
        values = oracle3.repulsion_components(*shells, dps=dps)
        f = mpmath.mpf(1)
        for k in range(4):
            f *= factors[k][g[k]]
        for (p, q, r, s), v in values.items():
            out[p + n[0] * (q + n[1] * (r + n[2] * s))] += f * v
    return out


# ---------------------------------------------------------------------------
# Bound nodes of the derivative evaluation (docs/design/gradients.md,
# "Derivative integrals (part A)", evaluation order).

def twice_node(x, rule):
    e = ib.exact(x)
    two = ib.mul(ib.integer(2), e)
    rule.term(two, e, e, "pair quantity")
    return two


def derivative_node(two, raised_w, power, lowered_w, rule):
    """DRV-EQ-004 for one primitive cofactor, as the kernel forms it."""
    raised = ib.mul(two, raised_w)
    if power == 0:
        rule.term(raised, two, raised_w, PI)
        return raised
    factor = ib.integer(power)
    lowered = ib.mul(factor, lowered_w)
    value = ib.sub(raised, lowered)
    rule.quantity(value, [(raised, two, raised_w), (lowered, factor, lowered_w)], PI)
    return value


def shifted(powers, direction, step):
    out = list(powers)
    out[direction] += step
    return tuple(out)


def accumulate(nodes, key, node):
    nodes[key] = node if nodes.get(key) is None else ib.add(nodes[key], node)


def normalize_nodes(nodes, ls, sub_blocks):
    """Multiplies the nodes of every element by its component normalizations,
    left to right (2 eps_p input units each, as in the M2 generator)."""
    norms = [ITV.transformation_data(l)[1] for l in ls]
    extents = [len(ib.cartesian_components(l)) for l in ls]
    size = 1
    for e in extents:
        size *= e
    out = [None] * (size * sub_blocks)
    for b in range(sub_blocks):
        for element in range(size):
            node = nodes[element + size * b]
            rest = element
            for k, ext in enumerate(extents):
                index = rest % ext
                rest //= ext
                node = ib.mul(node, ib.inexact(float(norms[k][index]), 2.0))
            out[element + size * b] = node
    return out


def one_electron_nodes(la, lb, prims_a, ra, prims_b, rb, nuclei, rule):
    """Nodes of the S, T, V derivative blocks (2 slots x 3 directions)."""
    comps_a, comps_b = ib.cartesian_components(la), ib.cartesian_components(lb)
    na, nb = len(comps_a), len(comps_b)
    size = na * nb
    _, fna = ITV.primitive_factor_nodes(la, prims_a)
    _, fnb = ITV.primitive_factor_nodes(lb, prims_b)
    nodes = {k: {} for k in "STV"}
    for g1, (xa, _) in enumerate(prims_a):
        for g2, (xb, _) in enumerate(prims_b):
            pair = ib.Pair(xa, ra, xb, rb, la + 1, lb + 3, rule)
            kf = ib.KineticFactors(pair, lb + 1, rule)
            tables = ib.nuclear_tables(pair, la + lb + 1, nuclei, rule)
            factors = ib.mul(fna[g1], fnb[g2])
            rule.term(factors, fna[g1], fnb[g2], "prefactor cofactor")
            two = [twice_node(xa, rule), twice_node(xb, rule)]
            for q, b in enumerate(comps_b):
                for p, a in enumerate(comps_a):
                    element = p + na * q
                    for slot in range(2):
                        own = a if slot == 0 else b
                        for d in range(3):
                            power = own[d]

                            def cofactors(step):
                                sa = shifted(a, d, step) if slot == 0 else a
                                sb = shifted(b, d, step) if slot == 1 else b
                                return (ib.overlap_cofactor(pair, sa, sb, rule),
                                        ib.kinetic_cofactor(pair, kf, sa, sb, rule),
                                        ib.nuclear_cofactor(pair, ib.hermite_products(pair, sa, sb, rule),
                                                            tables, rule))

                            up = cofactors(1)
                            down = cofactors(-1) if power > 0 else (None, None, None)
                            offset = element + size * (d + 3 * slot)
                            for kind, wu, wd in zip("STV", up, down):
                                dn = derivative_node(two[slot], wu, power, wd, rule)
                                node = ib.contribution(factors, dn, [pair.prefactor], rule)
                                accumulate(nodes[kind], offset, node)
    return {k: normalize_nodes([nodes[k][e] for e in range(6 * size)], (la, lb), 6) for k in "STV"}


def center_nodes(la, lb, prims_a, ra, prims_b, rb, charge, rc, rule):
    """Nodes of the operator-center term of one nucleus (3 directions)."""
    comps_a, comps_b = ib.cartesian_components(la), ib.cartesian_components(lb)
    na, nb = len(comps_a), len(comps_b)
    size = na * nb
    _, fna = ITV.primitive_factor_nodes(la, prims_a)
    _, fnb = ITV.primitive_factor_nodes(lb, prims_b)
    nodes = {}
    for g1, (xa, _) in enumerate(prims_a):
        for g2, (xb, _) in enumerate(prims_b):
            pair = ib.Pair(xa, ra, xb, rb, la, lb, rule)
            (z, r), = ib.nuclear_tables(pair, la + lb + 1, [(charge, rc)], rule)
            two_pi = ib.neg(pair.minus_two_pi_over_zeta)
            factors = ib.mul(fna[g1], fnb[g2])
            rule.term(factors, fna[g1], fnb[g2], "prefactor cofactor")
            for q, b in enumerate(comps_b):
                for p, a in enumerate(comps_a):
                    products = ib.hermite_products(pair, a, b, rule)
                    for d in range(3):
                        shift = [1 if k == d else 0 for k in range(3)]
                        s = None
                        terms = []
                        for (t, u, v), e in products.items():
                            rv = r[(0, t + shift[0], u + shift[1], v + shift[2])]
                            term = ib.mul(e, rv)
                            terms.append((term, e, rv))
                            s = term if s is None else ib.add(s, term)
                        rule.quantity(s, terms, PI)
                        scaled = ib.mul(z, s)
                        rule.term(scaled, z, s, PI)
                        w = ib.mul(scaled, two_pi)
                        rule.term(w, scaled, two_pi, PI)
                        node = ib.contribution(factors, w, [pair.prefactor], rule)
                        accumulate(nodes, p + na * q + size * d, node)
    return normalize_nodes([nodes[e] for e in range(3 * size)], (la, lb), 3)


class DerivativePairNodes:
    def __init__(self, la, lb, xa, ra, xb, rb, fa, fb, rule):
        self.pair = ib.Pair(xa, ra, xb, rb, la + 1, lb + 1, rule)
        self.factors = ib.mul(fa, fb)
        rule.term(self.factors, fa, fb, "prefactor cofactor")
        self.two = [twice_node(xa, rule), twice_node(xb, rule)]
        self.rule = rule
        self.cache = {}

    def products(self, a, b):
        key = (tuple(a), tuple(b))
        if key not in self.cache:
            self.cache[key] = ib.hermite_products(self.pair, a, b, self.rule)
        return self.cache[key]


def repulsion_nodes(ls, prims, centers_, rule):
    """Nodes of the repulsion derivative block (4 slots x 3 directions)."""
    comps = [ib.cartesian_components(l) for l in ls]
    n = [len(c) for c in comps]
    bra_count, ket_count = n[0] * n[1], n[2] * n[3]
    size = bra_count * ket_count
    factor_nodes = [ITV.primitive_factor_nodes(ls[k], prims[k])[1] for k in range(4)]
    bras = [DerivativePairNodes(ls[0], ls[1], prims[0][g1][0], centers_[0], prims[1][g2][0],
                                centers_[1], factor_nodes[0][g1], factor_nodes[1][g2], rule)
            for g1 in range(len(prims[0])) for g2 in range(len(prims[1]))]
    kets = [DerivativePairNodes(ls[2], ls[3], prims[2][g3][0], centers_[2], prims[3][g4][0],
                                centers_[3], factor_nodes[2][g3], factor_nodes[3][g4], rule)
            for g3 in range(len(prims[2])) for g4 in range(len(prims[3]))]
    total_bra = ls[0] + ls[1]
    total = total_bra + ls[2] + ls[3] + 1
    nodes = {}

    def inner_table(kp, r, top):
        out = {}
        for s in range(top + 1):
            for t in range(s, -1, -1):
                for u in range(s - t, -1, -1):
                    tuv = (t, u, s - t - u)
                    out[tuv] = ib.inner_sum(tuv, kp, r, rule)
        return out

    for bra in bras:
        for ket in kets:
            quartet = ib.Quartet(bra.pair, ket.pair, rule)
            r = ib.hermite_coulomb(total, quartet.theta, quartet.x_pq, rule)
            factors = ib.mul(bra.factors, ket.factors)
            rule.term(factors, bra.factors, ket.factors, "prefactor cofactor")
            prefactors = [bra.pair.prefactor, ket.pair.prefactor]
            plain_inner = {}
            for cd in range(ket_count):
                c, dd = comps[2][cd % n[2]], comps[3][cd // n[2]]
                plain_inner[cd] = inner_table(ket.products(c, dd), r, total_bra + 1)
            for cd in range(ket_count):
                for ab in range(bra_count):
                    a, b = comps[0][ab % n[0]], comps[1][ab // n[0]]
                    for slot in range(2):
                        own = a if slot == 0 else b
                        for d in range(3):
                            power = own[d]

                            def w(step):
                                sa = shifted(a, d, step) if slot == 0 else a
                                sb = shifted(b, d, step) if slot == 1 else b
                                inner = plain_inner[cd]
                                return ib.repulsion_cofactor(bra.products(sa, sb),
                                                             lambda tuv: inner[tuv], quartet, rule)

                            up = w(1)
                            down = w(-1) if power > 0 else None
                            dn = derivative_node(bra.two[slot], up, power, down, rule)
                            node = ib.contribution(factors, dn, prefactors, rule)
                            accumulate(nodes, ab + bra_count * cd + size * (d + 3 * slot), node)
            for slot in (2, 3):
                for d in range(3):
                    for cd in range(ket_count):
                        c, dd = comps[2][cd % n[2]], comps[3][cd // n[2]]
                        own = c if slot == 2 else dd
                        power = own[d]
                        sc_up = shifted(c, d, 1) if slot == 2 else c
                        sd_up = shifted(dd, d, 1) if slot == 3 else dd
                        inner_up = inner_table(ket.products(sc_up, sd_up), r, total_bra)
                        inner_down = None
                        if power > 0:
                            sc_dn = shifted(c, d, -1) if slot == 2 else c
                            sd_dn = shifted(dd, d, -1) if slot == 3 else dd
                            inner_down = inner_table(ket.products(sc_dn, sd_dn), r, total_bra)
                        for ab in range(bra_count):
                            a, b = comps[0][ab % n[0]], comps[1][ab // n[0]]
                            bp = bra.products(a, b)
                            up = ib.repulsion_cofactor(bp, lambda tuv: inner_up[tuv], quartet, rule)
                            down = None
                            if power > 0:
                                down = ib.repulsion_cofactor(bp, lambda tuv: inner_down[tuv],
                                                             quartet, rule)
                            dn = derivative_node(ket.two[slot - 2], up, power, down, rule)
                            node = ib.contribution(factors, dn, prefactors, rule)
                            accumulate(nodes, ab + bra_count * cd + size * (d + 3 * slot), node)
    return normalize_nodes([nodes[e] for e in range(12 * size)], ls, 12)


# ---------------------------------------------------------------------------
# Exact cross-check (SymPy).

def _exact_gaussian_integral(poly, x, alpha, ca, beta, cb):
    """The exact integral over the real line of poly(x) exp(-alpha (x - ca)^2
    - beta (x - cb)^2), by the Gaussian product rule and the moments
    Gamma((k + 1)/2) / zeta^((k + 1)/2) of even order (SymPy, exact)."""
    import sympy
    zeta = alpha + beta
    centre = (alpha * ca + beta * cb) / zeta
    prefactor = sympy.exp(-alpha * beta / zeta * (ca - cb) ** 2)
    y = sympy.Symbol("y", real=True)
    shifted_poly = sympy.Poly(sympy.expand(poly.subs(x, y + centre)), y)
    total = sympy.Integer(0)
    for (k,), coefficient in shifted_poly.terms():
        if k % 2 == 0:
            total += coefficient * sympy.gamma(sympy.Rational(k + 1, 2)) / zeta ** sympy.Rational(k + 1, 2)
    return prefactor * total


def exact_one_electron_derivative(kind, a, xa, ra, b, xb, rb, slot, direction):
    """The derivative of the overlap or kinetic-energy integral of two
    primitives (GBS-EQ-001) with respect to coordinate `direction` of the
    center of primitive `slot`: the integrand is differentiated symbolically
    with respect to a displacement tau of that center (SymPy), and the
    resulting polynomial times Gaussian is integrated exactly. Returned as a
    SymPy number. The kinetic energy is -1/2 sum_k d_k prod_{j != k} s_j with
    d_k = int G_a^k (G_b^k)'' (KIN-EQ-001 written per direction)."""
    import sympy
    x = sympy.Symbol("x", real=True)
    tau = sympy.Symbol("tau", real=True)
    alpha, beta = sympy.Rational(xa), sympy.Rational(xb)
    s_factors, d_factors = [], []
    for k in range(3):
        ca = sympy.Rational(ra[k])
        cb = sympy.Rational(rb[k])
        moved_a = ca + (tau if slot == 0 and k == direction else 0)
        moved_b = cb + (tau if slot == 1 and k == direction else 0)
        ga = (x - moved_a) ** a[k] * sympy.exp(-alpha * (x - moved_a) ** 2)
        gb = (x - moved_b) ** b[k] * sympy.exp(-beta * (x - moved_b) ** 2)
        gaussian = sympy.exp(alpha * (x - ca) ** 2 + beta * (x - cb) ** 2)
        pair = []
        for integrand in (ga * gb, ga * sympy.diff(gb, x, 2)):
            if k == direction:
                integrand = sympy.diff(integrand, tau)
            integrand = integrand.subs(tau, 0)
            poly = sympy.expand(sympy.simplify(sympy.powsimp(sympy.expand(integrand * gaussian))))
            if not poly.is_polynomial(x):
                raise SystemExit("exact cross-check: the integrand is not a polynomial times the Gaussian")
            pair.append(_exact_gaussian_integral(poly, x, alpha, ca, beta, cb))
        s_factors.append(pair[0])
        d_factors.append(pair[1])
    if kind == "overlap":
        return s_factors[0] * s_factors[1] * s_factors[2]
    # Only the factors of direction `direction` depend on the displacement, so
    # the derivative of d_k prod_{j != k} s_j is the same product with the
    # factor of that direction replaced by its derivative, which is what the
    # lists hold (differentiated in direction `direction`, plain elsewhere).
    total = sympy.Integer(0)
    for kk in range(3):
        product = d_factors[kk]
        for j in range(3):
            if j != kk:
                product *= s_factors[j]
        total += product
    return -sympy.Rational(1, 2) * total


# ---------------------------------------------------------------------------
# Tasks.

def fmt(value, digits):
    if value == 0:
        return "0"
    return mpmath.nstr(value, digits, min_fixed=1, max_fixed=0, strip_zeros=False)


def up(value):
    return ib._up(float(value)) if value != 0 else "0"


def select(extents, rng):
    every = list(itertools.product(*[range(n) for n in extents]))
    if len(every) <= SMALL[len(extents)]:
        return set(every)
    return set(rng.sample(every, SAMPLE[len(extents)]))


def check_estimate(value, estimate, node, limit, block_scale, what):
    scale = node.c if node.c > 0 else block_scale
    if estimate > limit * scale:
        raise SystemExit(f"oracle error estimate {mpmath.nstr(estimate, 3)} too large for {what} "
                         f"(scale {scale})")


def check_rules(rules, what):
    """The outcome words of a block (ITV.outcome_words): the outcome per type
    and, unless it is AAAA, the quantities a refusal may name. A block that
    the range checks surely refuse in some type is not written."""
    outcome = ib.combine(rules)
    if "R" in outcome:
        raise SystemExit(f"the range checks refuse {what}: {outcome} {ib.quantity_field(rules)}")
    return ITV.outcome_words(rules)


def transform_estimates(cart_estimates, ls, sub_blocks):
    size_c = len(cart_estimates) // sub_blocks
    out = []
    for b in range(sub_blocks):
        cur = list(cart_estimates[size_c * b:size_c * (b + 1)])
        extents = [len(ib.cartesian_components(l)) for l in ls]
        for index, l in enumerate(ls):
            u, _ = ITV.transformation_data(l)
            rows, cols = extents[index], 2 * l + 1
            before = 1
            for k in range(index):
                before *= extents[k]
            after = 1
            for k in range(index + 1, len(ls)):
                after *= extents[k]
            nxt = [mpmath.mpf(0)] * (before * cols * after)
            for outer in range(after):
                for m in range(cols):
                    for inner in range(before):
                        s = mpmath.mpf(0)
                        for a in range(rows):
                            s += abs(u[a + rows * m]) * cur[inner + before * (a + rows * outer)]
                        nxt[inner + before * (m + cols * outer)] = s
            cur = nxt
            extents[index] = cols
        out += cur
    return out


def transform_values_nodes(cart_values, cart_nodes, ls, sub_blocks):
    size_c = len(cart_values) // sub_blocks
    values, nodes = [], []
    for b in range(sub_blocks):
        part = slice(size_c * b, size_c * (b + 1))
        sv, sn = ITV.transform_nodes(cart_nodes[part], cart_values[part], ls)
        values += sv
        nodes += sn
    return values, nodes


def task_one(spec):
    table, sa, sb, nuc, exact_check, seed = spec
    dps, k, digits, limit = TABLES[table]
    rng = random.Random(seed)
    la, ca, prims_a = shell_data(sa)
    lb, cb, prims_b = shell_data(sb)
    ra, rb = center(ca), center(cb)
    nuclei = nuclei_of(nuc)
    na, nb = len(ib.cartesian_components(la)), len(ib.cartesian_components(lb))
    size = na * nb
    with mpmath.workdps(dps + 40):
        fa, _ = ITV.primitive_factor_nodes(la, prims_a)
        fb, _ = ITV.primitive_factor_nodes(lb, prims_b)
        norm_a = ITV.transformation_data(la)[1]
        norm_b = ITV.transformation_data(lb)[1]
    rule = ib.RangeRule()
    nodes = one_electron_nodes(la, lb, prims_a, ra, prims_b, rb, nuclei, rule)
    center_rules = []
    w_nodes = []
    for z, rc in nuclei:
        crule = ib.RangeRule()
        w_nodes.append(center_nodes(la, lb, prims_a, ra, prims_b, rb, z, rc, crule))
        center_rules.append(crule)
    outcome = check_rules([rule] + center_rules, f"block {sa} {sb}")

    # Finite differences: per kind a list over slot/nucleus, direction, element.
    keys = {"S": "overlap", "T": "kinetic", "V": "nuclear_attraction"}
    values = {kind: [None] * (6 * size) for kind in "STV"}
    estimates = {kind: [None] * (6 * size) for kind in "STV"}
    for slot in range(2):
        for d in range(3):
            def evaluate(delta, slot=slot, d=d):
                xa_center = displaced(ra, d, delta) if slot == 0 else ra
                xb_center = displaced(rb, d, delta) if slot == 1 else rb
                out = []
                for kind in "STV":
                    out += contracted_one(la, lb, prims_a, xa_center, prims_b, xb_center, nuclei,
                                          dps, fa, fb, keys[kind])
                return out
            d_h, d_half = central_differences(evaluate, k, dps)
            for index, kind in enumerate("STV"):
                for e in range(size):
                    values[kind][e + size * (d + 3 * slot)] = d_h[e + size * index]
                    estimates[kind][e + size * (d + 3 * slot)] = abs(
                        d_h[e + size * index] - d_half[e + size * index])
    w_values = [[None] * (3 * size) for _ in nuclei]
    w_estimates = [[None] * (3 * size) for _ in nuclei]
    for c, (z, rc) in enumerate(nuclei):
        for d in range(3):
            def evaluate(delta, z=z, rc=rc, d=d):
                return contracted_one(la, lb, prims_a, ra, prims_b, rb, [(z, displaced(rc, d, delta))],
                                      dps, fa, fb, "nuclear_attraction")
            d_h, d_half = central_differences(evaluate, k, dps)
            for e in range(size):
                w_values[c][e + size * d] = d_h[e]
                w_estimates[c][e + size * d] = abs(d_h[e] - d_half[e])
    # Component normalizations.
    with mpmath.workdps(dps + 40):
        def normalize(lst, blocks):
            for b in range(blocks):
                for q in range(nb):
                    for p in range(na):
                        lst[p + na * q + size * b] *= norm_a[p] * norm_b[q]
        for kind in "STV":
            normalize(values[kind], 6)
            normalize(estimates[kind], 6)
        for c in range(len(nuclei)):
            normalize(w_values[c], 3)
            normalize(w_estimates[c], 3)

    checks = 0
    if exact_check:
        # Single primitives only: the contracted element is N C_a C_b times
        # the primitive derivative.
        comps_a, comps_b = ib.cartesian_components(la), ib.cartesian_components(lb)
        (xa, _), = prims_a
        (xb, _), = prims_b
        with mpmath.workdps(dps + 40):
            scale_ab = fa[0] * fb[0]
            for kind in "ST":
                for slot in range(2):
                    for d in range(3):
                        for q in range(nb):
                            for p in range(na):
                                e = p + na * q + size * (d + 3 * slot)
                                exact_value = exact_one_electron_derivative(
                                    "overlap" if kind == "S" else "kinetic", comps_a[p], xa, ra,
                                    comps_b[q], xb, rb, slot, d)
                                reference = mpmath.mpf(exact_value.evalf(dps + 30)) * scale_ab \
                                    * norm_a[p] * norm_b[q]
                                diff = abs(reference - values[kind][e])
                                scale = nodes[kind][e].c
                                if diff > limit * max(scale, 1e-300):
                                    raise SystemExit(f"exact and finite-difference derivatives disagree: "
                                                     f"{sa} {sb} {kind} {slot} {d} {p} {q}: "
                                                     f"{mpmath.nstr(reference, 30)} vs "
                                                     f"{mpmath.nstr(values[kind][e], 30)}")
                                checks += 1

    gc, gs = 1.0, 1.0
    for l in (la, lb):
        c_, s_ = ITV.gammas(l)
        gc *= c_
        gs *= s_
    ncomb = len(prims_a) * len(prims_b)
    lines = [f"block {table} one {sa} {sb} {nuc} {ncomb} {ib._up(gc)} {ib._up(gs)} {outcome}"]
    block_scale = max(n.c for kind in "STV" for n in nodes[kind])
    for functions in ("cartesian", "spherical"):
        if functions == "cartesian":
            ext = (na, nb)
            vals, ests, nds = values, estimates, nodes
            wv, we, wn = w_values, w_estimates, w_nodes
        else:
            ext = (2 * la + 1, 2 * lb + 1)
            vals, ests, nds = {}, {}, {}
            for kind in "STV":
                vals[kind], nds[kind] = transform_values_nodes(values[kind], nodes[kind], (la, lb), 6)
                ests[kind] = transform_estimates(estimates[kind], (la, lb), 6)
            wv, we, wn = [], [], []
            for c in range(len(nuclei)):
                v_, n_ = transform_values_nodes(w_values[c], w_nodes[c], (la, lb), 3)
                wv.append(v_)
                wn.append(n_)
                we.append(transform_estimates(w_estimates[c], (la, lb), 3))
        chosen = sorted(select(ext, rng), key=lambda pq: (pq[1], pq[0]))
        sz = ext[0] * ext[1]
        for p, q in chosen:
            e0 = p + ext[0] * q
            for kind in "STV":
                for slot in range(2):
                    for d in range(3):
                        e = e0 + sz * (d + 3 * slot)
                        check_estimate(vals[kind][e], ests[kind][e], nds[kind][e], limit,
                                       block_scale, f"{sa} {sb} {kind}")
                        lines.append(f"d {kind} {functions} {slot} {d} {p} {q} "
                                     f"{fmt(vals[kind][e], digits)} {up(ests[kind][e])} "
                                     f"{ITV.fmt_units(nds[kind][e])}")
            for c in range(len(nuclei)):
                for d in range(3):
                    e = e0 + sz * d
                    check_estimate(wv[c][e], we[c][e], wn[c][e], limit, block_scale,
                                   f"{sa} {sb} W")
                    lines.append(f"d W {functions} {c} {d} {p} {q} {fmt(wv[c][e], digits)} "
                                 f"{up(we[c][e])} {ITV.fmt_units(wn[c][e])}")
    return lines, checks


def task_two(spec):
    table, ids, nuc, spherical, seed = spec
    dps, k, digits, limit = TABLES[table]
    rng = random.Random(seed)
    data = [shell_data(s) for s in ids]
    ls = [x[0] for x in data]
    prims = [x[2] for x in data]
    centers_ = [center(x[1]) for x in data]
    n = [len(ib.cartesian_components(l)) for l in ls]
    size = n[0] * n[1] * n[2] * n[3]
    with mpmath.workdps(dps + 40):
        factors = [ITV.primitive_factor_nodes(ls[i], prims[i])[0] for i in range(4)]
        norms = [ITV.transformation_data(l)[1] for l in ls]
    rule = ib.RangeRule()
    nodes = repulsion_nodes(ls, prims, centers_, rule)
    outcome = check_rules([rule], f"quartet {ids}")
    values = [None] * (12 * size)
    estimates = [None] * (12 * size)
    for slot in range(4):
        for d in range(3):
            def evaluate(delta, slot=slot, d=d):
                cs = [displaced(centers_[i], d, delta) if i == slot else centers_[i] for i in range(4)]
                return contracted_two(ls, prims, cs, dps, factors)
            d_h, d_half = central_differences(evaluate, k, dps)
            for e in range(size):
                values[e + size * (d + 3 * slot)] = d_h[e]
                estimates[e + size * (d + 3 * slot)] = abs(d_h[e] - d_half[e])
    with mpmath.workdps(dps + 40):
        for b in range(12):
            for s in range(n[3]):
                for r in range(n[2]):
                    for q in range(n[1]):
                        for p in range(n[0]):
                            e = p + n[0] * (q + n[1] * (r + n[2] * s)) + size * b
                            f = norms[0][p] * norms[1][q] * norms[2][r] * norms[3][s]
                            values[e] *= f
                            estimates[e] *= f
    gc, gs = 1.0, 1.0
    for l in ls:
        c_, s_ = ITV.gammas(l)
        gc *= c_
        gs *= s_
    ncomb = 1
    for p in prims:
        ncomb *= len(p)
    lines = [f"block {table} two {' '.join(ids)} {nuc} {ncomb} {ib._up(gc)} {ib._up(gs)} {outcome}"]
    block_scale = max(x.c for x in nodes)
    kinds = ("cartesian", "spherical") if spherical else ("cartesian",)
    for functions in kinds:
        if functions == "cartesian":
            ext = tuple(n)
            vals, ests, nds = values, estimates, nodes
        else:
            ext = tuple(2 * l + 1 for l in ls)
            vals, nds = transform_values_nodes(values, nodes, ls, 12)
            ests = transform_estimates(estimates, ls, 12)
        sz = ext[0] * ext[1] * ext[2] * ext[3]
        chosen = sorted(select(ext, rng) if seed >= 0 else
                        set(itertools.product(*[range(x) for x in ext])),
                        key=lambda t: (t[3], t[2], t[1], t[0]))
        for p, q, r, s in chosen:
            e0 = p + ext[0] * (q + ext[1] * (r + ext[2] * s))
            for slot in range(4):
                for d in range(3):
                    e = e0 + sz * (d + 3 * slot)
                    check_estimate(vals[e], ests[e], nds[e], limit, block_scale, f"{ids} G")
                    lines.append(f"d G {functions} {slot} {d} {p} {q} {r} {s} "
                                 f"{fmt(vals[e], digits)} {up(ests[e])} {ITV.fmt_units(nds[e])}")
    return lines, 0


def plan():
    rng = random.Random(20261213)
    one, two, basis_sets = [], [], []

    def seed():
        return rng.randrange(1 << 30)

    # One-electron pairs (docs/verification/gradients.md, "A. Derivative
    # integrals"): s, p, d, f and one g shell, contracted and single
    # primitives, near and far centers, coincident centers, a nucleus on each
    # Gaussian center and one at the product center, tight and diffuse
    # exponents.
    for sa, sb, nuc, exact_check in (
            ("0-A-3", "0-B-3", "ABC", False),
            ("1-A-3", "0-B-2", "ABC", False),
            ("0-A-2", "1-B-3", "ABC", False),
            ("1-A-2", "1-B-2", "ABC", False),
            ("2-A-2", "1-B-3", "ABC", False),
            ("2-A-2", "2-A-3", "AC", False),   # coincident centers
            ("1-A-2", "1-A-2", "AC", False),   # one shell twice
            ("1-A-1", "2-B-1", "ABM", True),   # operator centers on A, B and P = M
            ("0-A-1", "1-A-1", "AC", True),    # coincident single primitives
            ("2-A-t", "0-F-w", "AFC", False),  # tight and diffuse, far
            ("3-A-1", "2-B-2", "ABC", False),
            ("3-A-2", "3-B-1", "ABC", False),
            ("4-A-1", "2-B-1", "ABC", False),
    ):
        one.append(("ieee", sa, sb, nuc, exact_check, seed()))
    # Repulsion quartets.
    for ids, nuc, spherical in (
            (("0-A-2", "0-B-2", "0-C-2", "0-D-1"), "ABCD", False),
            (("1-A-1", "0-B-2", "0-C-1", "1-D-1"), "ABCD", True),
            (("1-A-1", "1-A-1", "1-B-1", "0-C-1"), "ABC", True),   # one shell twice
            (("2-A-1", "0-B-1", "1-C-1", "0-A-1"), "ABC", True),   # A in the bra and the ket
            (("2-A-1", "1-B-1", "1-C-1", "2-D-1"), "ABCD", True),
            (("3-A-1", "0-B-1", "1-C-1", "0-D-1"), "ABCD", True),
            (("0-A-t", "0-B-1", "0-C-w", "0-C-1"), "ABC", False),  # tight and diffuse
    ):
        two.append(("ieee", ids, nuc, spherical, seed()))
    # The whole basis of the canonical-quartet test: every ordered quartet.
    for name, (nuc, ids) in BASIS_SETS.items():
        basis_sets.append((name, nuc, ids))
        for quartet in itertools.product(range(len(ids)), repeat=4):
            two.append(("ieee", tuple(ids[x] for x in quartet), nuc, False, -1))
    # mpfr at 256 bits: a subset at 200 digits.
    for sa, sb, nuc in (("0-A-2", "0-B-2", "ABC"), ("1-A-1", "2-B-1", "ABM"),
                        ("2-A-1", "2-A-2", "AC")):
        one.append(("mpfr", sa, sb, nuc, False, seed()))
    for ids, nuc in ((("0-A-1", "0-B-1", "0-C-1", "0-D-1"), "ABCD"),
                     (("1-A-1", "1-A-1", "0-B-1", "0-C-1"), "ABC")):
        two.append(("mpfr", ids, nuc, True, seed()))
    return one, two, basis_sets


def _run(task):
    kind, spec = task
    started = time.time()
    lines, checks = (task_one if kind == "one" else task_two)(spec)
    return lines, checks, time.time() - started


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--data", required=True, help="directory of the data file")
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args(argv)
    check_exact_inputs()
    one, two, basis_sets = plan()
    tasks = [("one", s) for s in one] + [("two", s) for s in two]
    started = time.time()
    if args.jobs <= 1:
        results = [_run(task) for task in tasks]
    else:
        with Pool(args.jobs) as pool:
            results = pool.map(_run, tasks, chunksize=1)
    checks = sum(r[1] for r in results)
    header = [
        "# Generated by tools/reference/derivative-integrals-test-values.py; do not edit.",
        "# Values: fourth-order central differences of oracle 3 (Obara-Saika, verified by",
        "# double evaluation) at h = 2^-34 bohr, 60 digits (table ieee) and h = 2^-100 bohr,",
        "# 200 digits (table mpfr); estimate: |D(h) - D(h/2)|. Tolerance data:",
        "# tools/reference/integral_bounds.py on the evaluation order of the derivative kernels.",
        f"# Exact SymPy cross-checks passed: {checks}. See the generator for the format.",
    ]
    lines = list(header)
    for name, (x, y, z) in CENTERS.items():
        lines.append(f"center {name} {x} {y} {z}")
    for name, set_ in NUCLEI.items():
        lines.append(f"nuclei {name} {len(set_)} " + " ".join(f"{z} {c}" for z, c in set_))
    shell_ids = set()
    for _, s in tasks:
        if len(s) == 6 and isinstance(s[1], str):
            shell_ids.update([s[1], s[2]])
        else:
            shell_ids.update(s[1])
    for sid in sorted(shell_ids, key=lambda t: (t.split("-")[1], int(t.split("-")[0]), t)):
        l, c, prims = shell_data(sid)
        lines.append(f"shell {sid} {l} {c} {len(prims)} " + " ".join(f"{e} {d}" for e, d in prims))
    basis_lines = {}
    for name, nuc, ids in basis_sets:
        basis_lines[name] = f"basisset {name} {nuc} {len(ids)} {' '.join(ids)}"
    first_basis_block = {}
    for index, (kind, spec) in enumerate(tasks):
        if kind == "two" and spec[4] == -1:
            for name, nuc, ids in basis_sets:
                if all(x in ids for x in spec[1]) and name not in first_basis_block:
                    first_basis_block[name] = index
    for index, ((kind, spec), result) in enumerate(zip(tasks, results)):
        for name, first in first_basis_block.items():
            if index == first:
                lines.append(basis_lines[name])
        lines.extend(result[0])
    out = Path(args.data) / "derivative-integrals-references.txt"
    out.write_text("\n".join(lines) + "\n")
    slowest = max(results, key=lambda r: r[2])
    print(f"wrote {out}: {len(lines)} lines, {checks} exact cross-checks, "
          f"{time.time() - started:.0f} s (slowest task {slowest[2]:.0f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
