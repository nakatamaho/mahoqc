#!/usr/bin/env python3
"""Reference values for the tests of the integrals.

The values are written to two line-oriented text files read by the tests of
modules/integrals (docs/verification/integrals.md, "Implementation
correctness"):

    modules/integrals/tests/data/integrals-primitive-references.txt
    modules/integrals/tests/data/integrals-contracted-references.txt

Every value comes from oracle 3 of tools/reference/integral_oracles/
(Obara-Saika with the Head-Gordon-Pople horizontal step, docs/verification/
integrals.md, "Independent oracles"), with its double-evaluation check on
(verify=True). The generator cross-checks oracle 3 against oracle 1 (exact
SymPy integration) for the one-electron integrals with l <= 3 and the s-type
nuclear attraction, and against oracle 2 (Gaussian-transform quadrature) for
sampled repulsion integrals, and stops on any disagreement. Contraction,
normalization (GBS-EQ-005 to GBS-EQ-007, GBS-EQ-019), and the solid-harmonic
transformation (GBS-EQ-015 to GBS-EQ-017) are applied here with the functions
of the generator of the basis tests, tools/reference/basis-test-values.py.

The tolerance data of every value (absolute companion, rounding, input, and
Boys coefficients) and the expected outcome of the range checks come from the
bound evaluator tools/reference/integral_bounds.py, which is used for nothing
else.

Precision: the values of the table `ieee` (binary32, binary64, binary128)
are computed by oracle 3 at 100 decimal digits and written with 40
significant digits; those of the table `mpfr` (mpfr at 256 bits) at 160
digits and written with 100 (docs/verification/integrals.md, "Independent
oracles": at least twice the working precision of the compared type, and 100
digits for binary128).

Every input (exponent, coordinate, contraction coefficient) is a dyadic
rational with at most 24 significant bits, written as its exact decimal
text, so that every type stores it exactly. The inputs were chosen for these
tests; none is taken from a published basis set or another program.

Format (lines starting with '#' are comments):

    center <id> <x> <y> <z>
    nuclei <id> <count> (<Z> <center id>)...
    pair <table> <l_a> <xi_a> <A> <l_b> <xi_b> <B> <nuclei id> <count>
    S|T|V <p> <q> <value> <c> <r> <i> <b> <outcome>
    quartet <table> <l_a> <xi_a> <A> <l_b> <xi_b> <B> <l_c> <xi_c> <C> <l_d> <xi_d> <D> <count>
    g <p> <q> <r> <s> <value> <c> <r> <i> <b> <outcome>
    shell <id> <l> <center id> <n> (<exponent> <coefficient>)...
    basisset <id> <nuclei id> <n> <shell id>...
    block <table> one <shell 1> <shell 2> <nuclei id> <outcome> <N_comb> <Gamma cart> <Gamma sph>
    block <table> two <shell 1> <shell 2> <shell 3> <shell 4> <outcome> <N_comb> <Gamma cart> <Gamma sph>
    element <kind> <functions> <p> <q> [<r> <s>] <value> <c> <r> <i> <b>
    outcomes <table> <type> <A> <R> <E>

A pair line is followed by the overlap (S), kinetic-energy (T), and
nuclear-attraction (V) integrals of <count> component pairs of two primitive
shells, kind outermost, each with the positions p and q of its components in
the order of GBS-EQ-003 from 0 (the nuclei are used for V only). A quartet line is followed by <count> repulsion integrals of
four primitive shells, each with the positions p, q, r, s of its components
in the order of GBS-EQ-003 from 0. A shell id is
<l>-<center>-<number of primitives>; the shells on the centers At, Bt, Ct,
Dt and Ar, Br, Cr, Dr are the shells on A, B, C, D translated by
(0.5, -0.25, 1) and rotated by 90 degrees about the z axis. A basisset line
lists the shells of a whole basis in order; its blocks are all one-electron
shell pairs (i >= j) and all canonical shell quartets, with the nuclei of the
basis set. In element lines, <kind> is overlap, kinetic, nuclear, or repulsion;
<functions> is cartesian or spherical, and the element indices are positions
of GBS-EQ-003 or GBS-EQ-012 from 0. An element line belongs to the block
above it; a block lists all its elements or a sample of them (see plan()).
<outcome> has one character per type, binary32, binary64,
binary128, mpfr: A (the range checks accept), R (they refuse), or E (either;
the evaluation lies within its error bound of a threshold of the rule). When
<outcome> is not A for every type, it is followed by the quantities a
refusal may name, one entry per type separated by '/': '-' for A, otherwise
the names of the checked quantities (docs/design/integrals.md, "Validation
and errors") that the bound evaluator finds refused or undecided, joined by
'+' with spaces written as '_' ('*' when it records none). The outcomes
lines at the end give the number of values (blocks) of each table whose
outcome for the type is A, R, and E. The tolerance of a comparison is

    (2 r + i + b c_F) eps_p c + 11 t_min N_comb Gamma

(primitive integrals: N_comb = Gamma = 1), with c_F the Boys constant of the type
(integral_bounds.BOYS_UNITS).

The cases are those of the verification plan as representative cases, not
exhaustive grids (owner decision of 2026-12-09 on the test run time): every
shell pair and quartet type the plan names, with all component combinations
of the small ones and a random sample (fixed seed) of the others; see plan().

Requires SymPy and mpmath. To regenerate the data files (14 to 16 minutes with
six processes on a shared machine; --jobs sets the number of processes):

    python3 tools/reference/integrals-test-values.py --data modules/integrals/tests/data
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
from integral_oracles import Primitive, Shell, exact  # noqa: E402
from integral_oracles import obara_saika as oracle3  # noqa: E402
from integral_oracles import transform as oracle2  # noqa: E402


def _load_basis_generator():
    spec = importlib.util.spec_from_file_location("basis_test_values", HERE / "basis-test-values.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BASIS = _load_basis_generator()

#: Oracle precision and written digits per table.
TABLES = {"ieee": (100, 40), "mpfr": (160, 100)}
#: Values below this magnitude are written as 0 in the table `ieee`: they are
#: below the smallest subnormal number of binary128, and the tolerance has an
#: absolute term of at least t_min.
IEEE_ZERO = mpmath.mpf("1e-4960")

# ---------------------------------------------------------------------------
# Inputs: dyadic rationals with at most 24 significant bits.

CENTERS = {
    "A": ("0.125", "-0.25", "0.375"),
    "B": ("0.75", "-1.125", "1.34375"),       # A + (0.625, -0.875, 0.96875), 1.45 bohr from A
    "F": ("2.625", "3.75", "-3.375"),          # A + (2.5, 4, -3.75), 6.03 bohr from A
    "C": ("-0.875", "0.5", "1.25"),
    "D": ("1.5", "0.75", "-0.625"),
    "M": ("0.4375", "-0.6875", "0.859375"),    # midpoint of A and B
    "O": ("0", "0", "0"),
    "X2": ("2", "0", "0"),
    "Q10": ("6", "8", "0"),                    # 10 bohr from O
    "Q15": ("9", "12", "0"),                   # 15 bohr from O
    "Q01": ("0.0625", "0.0625", "0.0625"),     # 0.108 bohr from O
    "Q5": ("3", "4", "0"),                     # 5 bohr from O
    "Q2": ("1.25", "1.5", "0.5625"),           # 2.03 bohr from O
    # Second centers of the tight pairs of the four-center quartets with
    # widely different exponents: 0.054 bohr from A and from C, so that the
    # prefactor of a pair of exponents 10^4 stays in the range of binary32.
    "A2": ("0.15625", "-0.28125", "0.40625"),  # A + (0.03125, -0.03125, 0.03125)
    "C2": ("-0.84375", "0.53125", "1.21875"),  # C + (0.03125, 0.03125, -0.03125)
    # A, B, C, D translated by (0.5, -0.25, 1) and rotated by 90 degrees
    # about the z axis, (x, y, z) -> (-y, x, z).
    "At": ("0.625", "-0.5", "1.375"),
    "Bt": ("1.25", "-1.375", "2.34375"),
    "Ct": ("-0.375", "0.25", "2.25"),
    "Dt": ("2", "0.5", "0.375"),
    "Ar": ("0.25", "0.125", "0.375"),
    "Br": ("1.125", "0.75", "1.34375"),
    "Cr": ("-0.5", "-0.875", "1.25"),
    "Dr": ("-0.75", "1.5", "-0.625"),
    # A water-like molecule in the plane x = 0, and one hydrogen atom.
    "WO": ("0", "0", "0.25"),
    "WH1": ("0", "1.4375", "-0.875"),
    "WH2": ("0", "-1.4375", "-0.875"),
    "H0": ("0", "0", "0"),
}

NUCLEI = {
    "AB": [(8, "A"), (1, "B"), (3, "C")],
    "AF": [(8, "A"), (1, "F"), (3, "C")],
    "A1": [(8, "A"), (3, "C")],
    "M": [(2, "M"), (3, "C")],                 # a nucleus at the product center
    "OX": [(1, "O"), (1, "X2")],
    "O5": [(1, "O"), (1, "Q5")],
    "O2": [(1, "O"), (1, "Q2")],
    "ABt": [(8, "At"), (1, "Bt"), (3, "Ct")],
    "ABr": [(8, "Ar"), (1, "Br"), (3, "Cr")],
    "W": [(8, "WO"), (1, "WH1"), (1, "WH2")],
    "H": [(1, "H0")],
}

# The bases of the whole-basis tests (test_invariants.cpp): the nuclei and the
# shells in order.
BASIS_SETS = {
    "W": ("W", ["2-WO-2", "1-WH1-1", "0-WH2-2"]),
    "H": ("H", ["0-H0-1"]),
}

EXPONENT_SETS = {"moderate": ("0.296875", "1.703125"), "wide": ("50", "0.050048828125")}
GEOMETRIES = {"one": ("A", "A", "A1"), "near": ("A", "B", "AB"), "far": ("A", "F", "AF")}
TIGHT, DIFFUSE = "10000", "0.050048828125"
#: The exponent of the range case with vartheta about 0.01 (zeta = eta =
#: 0.02001953125, vartheta = 0.010009765625).
THETA_001 = "0.010009765625"
ERI_EXPONENTS = ("0.296875", "1.703125", "0.6875", "1.125")

# Contracted shells: (l, [(exponent, coefficient)]), coefficients of both
# signs, written as exact dyadic text (docs/verification/integrals.md,
# "Contracted and solid-harmonic integrals").
THREE = [("3.25", "0.375"), ("0.8125", "-0.25"), ("0.203125", "0.6875")]
TWO = [("1.375", "0.5625"), ("0.34375", "0.4375")]
ONE = [("0.8125", "1")]

KINDS = ("overlap", "kinetic", "nuclear")
KIND_LETTERS = {"overlap": "S", "kinetic": "T", "nuclear": "V"}


def check_exact_inputs() -> None:
    texts = set()
    for c in CENTERS.values():
        texts.update(c)
    for pair in EXPONENT_SETS.values():
        texts.update(pair)
    texts.update(ERI_EXPONENTS)
    texts.update([TIGHT, DIFFUSE, THETA_001, "100", "3", "1000", "0.25", "0.75", "0.0048828125",
                  "200000000"])
    for prims in (THREE, TWO, ONE):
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


def center(name):
    return CENTERS[name]


def nuclei_of(name):
    return [(z, center(c)) for z, c in NUCLEI[name]] if name != "-" else []


def fmt(value, digits: int, table: str) -> str:
    if value == 0 or (table == "ieee" and abs(value) < IEEE_ZERO):
        return "0"
    return mpmath.nstr(value, digits, min_fixed=1, max_fixed=0, strip_zeros=False)


def fmt_units(node: ib.Node) -> str:
    return " ".join(ib.units(node))


def outcome_words(rules) -> str:
    """The outcome of the range checks per type and, when it is not A for
    every type, the quantities a refusal may name (integral_bounds.
    quantity_field)."""
    outcome = ib.combine(rules)
    return outcome if outcome == "AAAA" else f"{outcome} {ib.quantity_field(rules)}"


class Disagreement(SystemExit):
    pass


def agree(x, y, digits: int, scale, what: str) -> None:
    """Agreement of two oracles: relative to the larger value, or both at
    zero level relative to `scale` (docs/verification/integrals.md)."""
    tol = mpmath.mpf(10) ** (-(digits - 10))
    if abs(x - y) <= tol * max(abs(x), abs(y)):
        return
    if abs(x) <= tol * scale and abs(y) <= tol * scale and abs(x - y) <= tol * scale:
        return
    raise Disagreement(f"oracles disagree for {what}: {mpmath.nstr(x, 25)} and "
                       f"{mpmath.nstr(y, 25)}")


# ---------------------------------------------------------------------------
# Primitive one-electron integrals: all components of one shell pair.

def task_one(spec):
    table, la, lb, xa, ca, xb, cb, nuc, pairs = spec
    dps, digits = TABLES[table]
    ra, rb = center(ca), center(cb)
    nuclei = nuclei_of(nuc)
    comps_a, comps_b = ib.cartesian_components(la), ib.cartesian_components(lb)
    if pairs is None:
        pairs = [(p, q) for p in range(len(comps_a)) for q in range(len(comps_b))]
    lines = [f"pair {table} {la} {xa} {ca} {lb} {xb} {cb} {nuc} {len(pairs)}"]
    checks = 0
    functions = {"overlap": oracle3.overlap, "kinetic": oracle3.kinetic,
                 "nuclear": lambda g1, g2, dps: oracle3.nuclear_attraction(g1, g2, nuclei, dps=dps)}
    for kind in KINDS:
        for p, q in pairs:
            a, b = comps_a[p], comps_b[q]
            rule = ib.RangeRule()
            node = ib.primitive_one_electron(kind, a, xa, ra, b, xb, rb, nuclei, rule)
            with mpmath.workdps(dps):
                value = functions[kind](Primitive(a, xa, ra), Primitive(b, xb, rb), dps=dps)
            if table == "ieee" and la <= 3 and lb <= 3 and kind != "nuclear":
                ga, gb = Primitive(a, xa, ra), Primitive(b, xb, rb)
                cof = (exact.overlap_cofactor if kind == "overlap" else exact.kinetic_cofactor)(ga, gb)
                with mpmath.workdps(dps + 20):
                    z = mpmath.mpf(xa) + mpmath.mpf(xb)
                    red = mpmath.mpf(xa) * mpmath.mpf(xb) / z
                    dist = sum((mpmath.mpf(ra[i]) - mpmath.mpf(rb[i])) ** 2 for i in range(3))
                    ref1 = mpmath.mpf(cof.numerator) / cof.denominator * (mpmath.pi / z) ** 1.5 \
                        * mpmath.exp(-red * dist)
                    agree(value, ref1, dps, node.c, f"{kind} {a} {b} (oracle 1)")
                checks += 1
            if table == "ieee" and la == 0 and lb == 0 and kind == "nuclear":
                ref1 = exact.evaluate(exact.nuclear_attraction_s(Primitive(a, xa, ra),
                                                                 Primitive(b, xb, rb), nuclei), dps)
                agree(value, ref1, dps, node.c, "s nuclear attraction (oracle 1)")
                checks += 1
            lines.append(f"{KIND_LETTERS[kind]} {p} {q} {fmt(value, digits, table)} "
                         f"{fmt_units(node)} {outcome_words([rule])}")
    return lines, checks


# ---------------------------------------------------------------------------
# Primitive repulsion integrals of one primitive quartet.

def task_two(spec):
    table, shells, components, oracle2_count, seed = spec
    dps, digits = TABLES[table]
    oshells = [Shell(l, x, center(c)) for l, x, c in shells]
    lmax = [ib.cartesian_components(l) for l, _, _ in shells]
    if components is None:
        components = [(p, q, r, s) for p in range(len(lmax[0])) for q in range(len(lmax[1]))
                      for r in range(len(lmax[2])) for s in range(len(lmax[3]))]
    values = oracle3.repulsion_components(*oshells, components=components, dps=dps)
    header = " ".join(f"{l} {x} {c}" for l, x, c in shells)
    lines = [f"quartet {table} {header} {len(components)}"]
    checks = 0
    rng = random.Random(seed)
    sample = set(rng.sample(range(len(components)), min(oracle2_count, len(components))))
    base = ib.RangeRule()
    evaluator = ib.RepulsionEvaluator([(l, x, center(c)) for l, x, c in shells], base)
    for index, pos in enumerate(components):
        comps = [lmax[k][pos[k]] for k in range(4)]
        node, rules = evaluator.integral(*comps)
        value = values[tuple(pos)]
        if index in sample:
            prims = [Primitive(comps[k], shells[k][1], center(shells[k][2])) for k in range(4)]
            ref2, scale = oracle2.electron_repulsion_with_scale(*prims, dps=30)
            agree(value, ref2, 30, scale, f"repulsion {comps} (oracle 2)")
            checks += 1
        positions = " ".join(str(x) for x in pos)
        lines.append(f"g {positions} {fmt(value, digits, table)} {fmt_units(node)} "
                     f"{outcome_words(rules)}")
    return lines, checks


# ---------------------------------------------------------------------------
# Contracted and solid-harmonic blocks.

def shell_data(shell_id):
    """(l, center name, [(exponent, coefficient)]) of a contracted shell."""
    l_text, center_name, kind = shell_id.split("-")
    return int(l_text), center_name, {"3": THREE, "2": TWO, "1": ONE}[kind]


def primitive_factor_nodes(l, prims):
    """D-bar without C_a for each primitive, as mpf and as bound nodes
    (docs/design/basis.md, "Precision": N_l (l + 8) eps_p; N^c half the error
    of its sum, (N_prim^2 + l + 6) kappa eps_p, plus 2; the product 2)."""
    exponents = [e for e, _ in prims]
    coefficients = [d for _, d in prims]
    with mpmath.workdps(BASIS.WORKING_DIGITS):
        _, kappa, factors = BASIS.contraction_values(l, exponents, coefficients)
    n = len(prims)
    units = 0.5 * (n * n + l + 6) * float(kappa) + 2 + (l + 8) + 2
    values = [mpmath.mpf(f) for f in factors]
    nodes = [ib.inexact(float(v), units) for v in values]
    return values, nodes


def transformation_data(l):
    """U^(l) as mpf (column-major) and the component normalizations C_a."""
    entries = BASIS.transformation(l)
    comps = ib.cartesian_components(l)
    u = [mpmath.mpf(text) if not zero else mpmath.mpf(0) for text, zero in entries]
    c = [BASIS.component_normalization(a) for a in comps]
    return u, c


def gammas(l):
    u, c = transformation_data(l)
    rows, cols = len(c), 2 * l + 1
    cart = max(float(x) for x in c)
    sph = max(sum(abs(float(u[a + rows * m] * c[a])) for a in range(rows)) for m in range(cols))
    return cart, sph


def transform_nodes(cart_nodes, cart_values, ls):
    """Solid-harmonic elements (values and nodes) of a Cartesian block, one
    index at a time, first index first, skipping exact zeros of U."""
    cur_v, cur_n = list(cart_values), list(cart_nodes)
    extents = [len(ib.cartesian_components(l)) for l in ls]
    for index, l in enumerate(ls):
        u, _ = transformation_data(l)
        rows, cols = extents[index], 2 * l + 1
        before = 1
        for k in range(index):
            before *= extents[k]
        after = 1
        for k in range(index + 1, len(ls)):
            after *= extents[k]
        nv, nn = [], []
        for outer in range(after):
            for m in range(cols):
                for inner in range(before):
                    sv, sn = mpmath.mpf(0), None
                    for a in range(rows):
                        coefficient = u[a + rows * m]
                        if coefficient == 0:
                            continue
                        k = inner + before * (a + rows * outer)
                        sv += coefficient * cur_v[k]
                        term = ib.mul(ib.inexact(float(coefficient), 4.0), cur_n[k])
                        sn = term if sn is None else ib.add(sn, term)
                    nv.append(sv)
                    nn.append(sn)
        # Reorder from (outer, m, inner) loops to storage order inner + before (m + cols outer).
        reordered_v = [None] * len(nv)
        reordered_n = [None] * len(nn)
        position = 0
        for outer in range(after):
            for m in range(cols):
                for inner in range(before):
                    reordered_v[inner + before * (m + cols * outer)] = nv[position]
                    reordered_n[inner + before * (m + cols * outer)] = nn[position]
                    position += 1
        cur_v, cur_n = reordered_v, reordered_n
        extents[index] = cols
    return cur_v, cur_n


def block_header(table, kind, shell_ids, nuc, rule, ls, ncomb):
    gc, gs = 1.0, 1.0
    for l in ls:
        c, s = gammas(l)
        gc *= c
        gs *= s
    names = " ".join(shell_ids)
    extra = f" {nuc}" if kind == "one" else ""
    outcome = rule.outcome()
    quantities = "" if outcome == "AAAA" else f" {ib.quantity_field([rule])}"
    return (f"block {table} {kind} {names}{extra} {outcome} {ncomb} {ib._up(gc)} {ib._up(gs)}"
            f"{quantities}")


#: The elements written for a sampled block: all when the block has at most
#: SMALL_BLOCK[n] elements, otherwise SAMPLE_ELEMENTS[n] chosen at random
#: (n = 2 or 4 indices).
SMALL_BLOCK = {2: 9, 4: 16}
SAMPLE_ELEMENTS = {2: 4, 4: 8}


def select_elements(extents, mode, rng, diagonal=False):
    """The element index tuples of a block written to the data file, as a
    set: all of them (mode "all") or a sample (mode "sample"); with
    `diagonal`, the diagonal elements of a two-index block in addition."""
    every = list(itertools.product(*[range(n) for n in extents]))
    if mode == "all" or len(every) <= SMALL_BLOCK[len(extents)]:
        chosen = set(every)
    else:
        chosen = set(rng.sample(every, SAMPLE_ELEMENTS[len(extents)]))
    if diagonal:
        chosen.update((k, k) for k in range(min(extents)))
    return chosen


def task_contracted_one(spec):
    table, sa, sb, nuc, mode, seed = spec
    rng = random.Random(seed)
    dps, digits = TABLES[table]
    la, ca, prims_a = shell_data(sa)
    lb, cb, prims_b = shell_data(sb)
    ra, rb = center(ca), center(cb)
    nuclei = nuclei_of(nuc)
    comps_a, comps_b = ib.cartesian_components(la), ib.cartesian_components(lb)
    na, nb = len(comps_a), len(comps_b)
    with mpmath.workdps(dps + 20):
        fa, fna = primitive_factor_nodes(la, prims_a)
        fb, fnb = primitive_factor_nodes(lb, prims_b)
        _, norm_a = transformation_data(la)
        _, norm_b = transformation_data(lb)
        values = {k: [mpmath.mpf(0)] * (na * nb) for k in KINDS}
        nodes = {k: [None] * (na * nb) for k in KINDS}
        rule = ib.RangeRule()
        one = ib.exact(1)
        for g1, (xa, _) in enumerate(prims_a):
            for g2, (xb, _) in enumerate(prims_b):
                blocks = oracle3.one_electron_blocks(Shell(la, xa, ra), Shell(lb, xb, rb), nuclei,
                                                     dps=dps)
                pair_ovl = ib.Pair(xa, ra, xb, rb, la, lb + 2, rule)
                kf = ib.KineticFactors(pair_ovl, lb, rule)
                tables = ib.nuclear_tables(pair_ovl, la + lb, nuclei, rule)
                factors = ib.mul(fna[g1], fnb[g2])
                rule.term(factors, fna[g1], fnb[g2], "prefactor cofactor")
                fprod = fa[g1] * fb[g2]
                for q, b in enumerate(comps_b):
                    for p, a in enumerate(comps_a):
                        e = p + na * q
                        ws = {"overlap": ib.overlap_cofactor(pair_ovl, a, b, rule),
                              "kinetic": ib.kinetic_cofactor(pair_ovl, kf, a, b, rule),
                              "nuclear": ib.nuclear_cofactor(
                                  pair_ovl, ib.hermite_products(pair_ovl, a, b, rule), tables, rule)}
                        for kind, key in zip(KINDS, ("overlap", "kinetic", "nuclear_attraction")):
                            values[kind][e] += fprod * blocks[key][p][q]
                            node = ib.contribution(factors, ws[kind], [pair_ovl.prefactor], rule)
                            nodes[kind][e] = node if nodes[kind][e] is None else ib.add(nodes[kind][e], node)
        del one
        for kind in KINDS:
            for q in range(nb):
                for p in range(na):
                    e = p + na * q
                    values[kind][e] *= norm_a[p] * norm_b[q]
                    node = ib.mul(nodes[kind][e], ib.inexact(float(norm_a[p]), 2.0))
                    nodes[kind][e] = ib.mul(node, ib.inexact(float(norm_b[q]), 2.0))
        lines = [block_header(table, "one", (sa, sb), nuc, rule, (la, lb),
                              len(prims_a) * len(prims_b))]
        for kind in KINDS:
            # Modes: "all"; "cartesian" (all Cartesian elements, sampled
            # solid-harmonic ones); "sample"; "self" (sampled, with the
            # diagonal of the overlap in both kinds).
            diagonal = mode == "self" and kind == "overlap"
            cart_sel = select_elements((na, nb), "all" if mode in ("all", "cartesian") else "sample",
                                       rng, diagonal)
            sph_sel = select_elements((2 * la + 1, 2 * lb + 1), "all" if mode == "all" else "sample",
                                      rng, diagonal)
            for q in range(nb):
                for p in range(na):
                    if (p, q) not in cart_sel:
                        continue
                    e = p + na * q
                    lines.append(f"element {kind} cartesian {p} {q} {fmt(values[kind][e], digits, table)} "
                                 f"{fmt_units(nodes[kind][e])}")
            sv, sn = transform_nodes(nodes[kind], values[kind], (la, lb))
            for q in range(2 * lb + 1):
                for p in range(2 * la + 1):
                    if (p, q) not in sph_sel:
                        continue
                    e = p + (2 * la + 1) * q
                    lines.append(f"element {kind} spherical {p} {q} {fmt(sv[e], digits, table)} "
                                 f"{fmt_units(sn[e])}")
    return lines, 0


def task_contracted_two(spec):
    table, ids, spherical, mode, seed = spec
    rng = random.Random(seed)
    dps, digits = TABLES[table]
    data = [shell_data(s) for s in ids]
    ls = [d[0] for d in data]
    comps = [ib.cartesian_components(l) for l in ls]
    n = [len(c) for c in comps]
    size = n[0] * n[1] * n[2] * n[3]
    with mpmath.workdps(dps + 20):
        factor_values, factor_nodes, norms = [], [], []
        for l, _, prims in data:
            fv, fn = primitive_factor_nodes(l, prims)
            factor_values.append(fv)
            factor_nodes.append(fn)
            norms.append(transformation_data(l)[1])
        values = [mpmath.mpf(0)] * size
        nodes = [None] * size
        rule = ib.RangeRule()
        ranges = [range(len(d[2])) for d in data]
        for g in itertools.product(*ranges):
            xs = [data[k][2][g[k]][0] for k in range(4)]
            shells = [Shell(ls[k], xs[k], center(data[k][1])) for k in range(4)]
            prim = oracle3.repulsion_components(*shells, dps=dps)
            evaluator = ib.RepulsionEvaluator([(ls[k], xs[k], center(data[k][1])) for k in range(4)],
                                              rule)
            fprod = mpmath.mpf(1)
            for k in range(4):
                fprod *= factor_values[k][g[k]]
            bra = ib.mul(factor_nodes[0][g[0]], factor_nodes[1][g[1]])
            ket = ib.mul(factor_nodes[2][g[2]], factor_nodes[3][g[3]])
            fnode = ib.mul(bra, ket)
            for s in range(n[3]):
                for r in range(n[2]):
                    for q in range(n[1]):
                        for p in range(n[0]):
                            e = p + n[0] * (q + n[1] * (r + n[2] * s))
                            values[e] += fprod * prim[(p, q, r, s)]
                            node, _ = evaluator.integral(comps[0][p], comps[1][q], comps[2][r],
                                                         comps[3][s], fnode, rule, True)
                            nodes[e] = node if nodes[e] is None else ib.add(nodes[e], node)
        for s in range(n[3]):
            for r in range(n[2]):
                for q in range(n[1]):
                    for p in range(n[0]):
                        e = p + n[0] * (q + n[1] * (r + n[2] * s))
                        idx = (p, q, r, s)
                        node = nodes[e]
                        for k in range(4):
                            values[e] *= norms[k][idx[k]]
                            node = ib.mul(node, ib.inexact(float(norms[k][idx[k]]), 2.0))
                        nodes[e] = node
        ncomb = 1
        for d in data:
            ncomb *= len(d[2])
        lines = [block_header(table, "two", ids, None, rule, ls, ncomb)]
        cart_sel = select_elements(n, "all" if mode in ("all", "cartesian") else "sample", rng)
        for s in range(n[3]):
            for r in range(n[2]):
                for q in range(n[1]):
                    for p in range(n[0]):
                        if (p, q, r, s) not in cart_sel:
                            continue
                        e = p + n[0] * (q + n[1] * (r + n[2] * s))
                        lines.append(f"element repulsion cartesian {p} {q} {r} {s} "
                                     f"{fmt(values[e], digits, table)} {fmt_units(nodes[e])}")
        if spherical:
            sv, sn = transform_nodes(nodes, values, ls)
            m = [2 * l + 1 for l in ls]
            sph_sel = select_elements(m, "all" if mode == "all" else "sample", rng)
            for s in range(m[3]):
                for r in range(m[2]):
                    for q in range(m[1]):
                        for p in range(m[0]):
                            if (p, q, r, s) not in sph_sel:
                                continue
                            e = p + m[0] * (q + m[1] * (r + m[2] * s))
                            lines.append(f"element repulsion spherical {p} {q} {r} {s} "
                                         f"{fmt(sv[e], digits, table)} {fmt_units(sn[e])}")
    return lines, 0


# ---------------------------------------------------------------------------
# The plan of cases.

def sample_components(ls, count, rng):
    sizes = [len(ib.cartesian_components(l)) for l in ls]
    total = sizes[0] * sizes[1] * sizes[2] * sizes[3]
    if count >= total:
        return None
    chosen = sorted(rng.sample(range(total), count))
    out = []
    for index in chosen:
        p = index % sizes[0]
        index //= sizes[0]
        q = index % sizes[1]
        index //= sizes[1]
        r = index % sizes[2]
        s = index // sizes[2]
        out.append((p, q, r, s))
    return out


def sample_pairs(la, lb, count, rng, required=()):
    """Component pairs (p, q) of a one-electron group: None (all) when the
    pair of shells has at most SMALL_BLOCK[2] of them, otherwise `required`
    and `count` more chosen at random."""
    na, nb = len(ib.cartesian_components(la)), len(ib.cartesian_components(lb))
    if na * nb <= SMALL_BLOCK[2]:
        return None
    rest = [(p, q) for p in range(na) for q in range(nb) if (p, q) not in required]
    return sorted(set(required) | set(rng.sample(rest, count)))


def sample_quartet(ls, count, rng):
    """Component positions of a repulsion group: None (all) when the quartet
    has at most SMALL_BLOCK[4] of them, otherwise `count` chosen at random."""
    sizes = [len(ib.cartesian_components(l)) for l in ls]
    if sizes[0] * sizes[1] * sizes[2] * sizes[3] <= SMALL_BLOCK[4]:
        return None
    return sample_components(ls, count, rng)


def x_one_pairs(la, lb):
    """The component pairs whose powers in x are both 1 (the pairs of the
    cancellation E~^{11}_0 = 0 along the x axis)."""
    ca, cb = ib.cartesian_components(la), ib.cartesian_components(lb)
    return [(p, q) for p, a in enumerate(ca) for q, b in enumerate(cb) if a[0] == 1 and b[0] == 1]


def plan(quick: bool):
    """The cases of docs/verification/integrals.md, "Implementation
    correctness", as representative cases (owner decision of 2026-12-09 on
    the test run time): every shell pair and quartet type of the plan is
    present, with all component combinations of the small ones and a random
    sample of the others."""
    rng = random.Random(20261209)
    # The cases added after the review of part B draw their samples from a
    # second generator, so that the samples of the other cases are unchanged.
    added = random.Random(20261210)
    one, two, cone, ctwo = [], [], [], []
    lmax = 2 if quick else 6
    # Primitive one-electron integrals: every pair l_a, l_b <= 6, three
    # geometries, two exponent pairs; 3 sampled component pairs per group.
    for geometry, (ca, cb, nuc) in GEOMETRIES.items():
        for exps, (xa, xb) in EXPONENT_SETS.items():
            for la in range(lmax + 1):
                for lb in range(lmax + 1):
                    one.append(("ieee", la, lb, xa, ca, xb, cb, nuc, sample_pairs(la, lb, 3, rng)))
    # A nucleus at the product center (equal exponents, midpoint M) and the
    # exact cancellation E~^{11}_0 = 0 (zeta = 1/2, X_Pa = -X_Pb = 1), with
    # every component pair in which it occurs.
    for la, lb in ((0, 0), (1, 1), (3, 2), (6, 6)):
        if la <= lmax and lb <= lmax:
            one.append(("ieee", la, lb, "0.75", "A", "0.75", "B", "M", sample_pairs(la, lb, 4, rng)))
    for la, lb in ((1, 1), (2, 1), (3, 3)):
        if la <= lmax and lb <= lmax:
            one.append(("ieee", la, lb, "0.25", "O", "0.25", "X2", "OX",
                        sample_pairs(la, lb, 2, rng, x_one_pairs(la, lb))))
    # Range cases of the plan with one-electron values (binary32 refusals,
    # acceptance in the other types).
    if not quick:
        one.append(("ieee", 6, 6, "1000", "A", "1000", "B", "AB",
                    sample_pairs(6, 6, 5, rng, [(0, 0)])))                # Hermite coefficient
    one.append(("ieee", 0, 0, TIGHT, "O", TIGHT, "Q5", "O5", None))      # prefactor underflow
    # Repulsion: every canonical quartet type with l_a + l_b + l_c + l_d <= 8
    # at a general four-center geometry; 6 sampled components of each larger
    # quartet; one integral of each against oracle 2.
    four = ("A", "B", "C", "D")
    for la in range(lmax + 1):
        for lb in range(la + 1):
            for lc in range(lmax + 1):
                for ld in range(lc + 1):
                    if la + lb + lc + ld <= (4 if quick else 8) and (la, lb) >= (lc, ld):
                        ls = (la, lb, lc, ld)
                        shells = [(ls[k], ERI_EXPONENTS[k], four[k]) for k in range(4)]
                        two.append(("ieee", shells, sample_quartet(ls, 6, rng), 1,
                                    rng.randrange(1 << 30)))
    # l = 4, 5, 6 on one, two, and four centers: (l 0|l 0) and (l l|l l), 8
    # sampled components each, 3 of them against oracle 2 (54 in all).
    configurations = {"one": ("A", "A", "A", "A"), "two": ("A", "B", "A", "B"), "four": four}
    if not quick:
        for l in (4, 5, 6):
            for centers in configurations.values():
                for ls in ((l, 0, l, 0), (l, l, l, l)):
                    shells = [(ls[k], ERI_EXPONENTS[k], centers[k]) for k in range(4)]
                    two.append(("ieee", shells, sample_quartet(ls, 8, rng), 3, rng.randrange(1 << 30)))
        # Widely different exponents: (l 0|l 0), l = 4, 5, 6, two and four
        # centers, the four orders of a tight (10^4) and a diffuse (0.05)
        # exponent in the bra and the ket; 4 sampled components each, one of
        # them against oracle 2 (24 in all).
        for l in (4, 5, 6):
            for centers in (configurations["two"], configurations["four"]):
                for bra in ((DIFFUSE, TIGHT), (TIGHT, DIFFUSE)):
                    for ket in ((DIFFUSE, TIGHT), (TIGHT, DIFFUSE)):
                        shells = [(l, bra[0], centers[0]), (0, bra[1], centers[1]),
                                  (l, ket[0], centers[2]), (0, ket[1], centers[3])]
                        two.append(("ieee", shells, sample_quartet([l, 0, l, 0], 4, rng), 1,
                                    rng.randrange(1 << 30)))
        # The four combinations of a tight pair (both exponents 10^4) and a
        # diffuse pair (both 0.05) in the bra and the ket, (l 0|l 0) for
        # l = 4, 5, 6: on two centers (each pair on one center, the bra on A
        # and the ket on B) and on four centers (a tight pair on two centers
        # 0.054 bohr apart, A and A2 or C and C2, so that its prefactor stays
        # in range and binary64 is not refused; a diffuse pair on A and B or
        # C and D); 4 sampled components each, one of them against oracle 2
        # (24 in all).
        pair_centers = {"two": {"bra": {TIGHT: ("A", "A"), DIFFUSE: ("A", "A")},
                                "ket": {TIGHT: ("B", "B"), DIFFUSE: ("B", "B")}},
                        "four": {"bra": {TIGHT: ("A", "A2"), DIFFUSE: ("A", "B")},
                                 "ket": {TIGHT: ("C", "C2"), DIFFUSE: ("C", "D")}}}
        for l in (4, 5, 6):
            for geometry in ("two", "four"):
                for bra in (TIGHT, DIFFUSE):
                    for ket in (TIGHT, DIFFUSE):
                        bc = pair_centers[geometry]["bra"][bra]
                        kc = pair_centers[geometry]["ket"][ket]
                        shells = [(l, bra, bc[0]), (0, bra, bc[1]), (l, ket, kc[0]), (0, ket, kc[1])]
                        two.append(("ieee", shells, sample_quartet([l, 0, l, 0], 4, added), 1,
                                    added.randrange(1 << 30)))
    # The eight orders of ERI-EQ-005 of two primitive quartets (12 and 6
    # sampled components).
    orders = ((0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2),
              (2, 3, 0, 1), (3, 2, 0, 1), (2, 3, 1, 0), (3, 2, 1, 0))
    for base, count in (([(2, "A"), (1, "B"), (1, "C"), (0, "D")], 12),
                        ([(3, "A"), (2, "B"), (1, "C"), (1, "D")], 6)):
        if quick and count == 6:
            continue
        shells = [(l, ERI_EXPONENTS[k], c) for k, (l, c) in enumerate(base)]
        comps = sample_components([l for l, _ in base], count, rng)
        for order in orders:
            permuted = [shells[k] for k in order]
            permuted_comps = [tuple(pos[k] for k in order) for pos in comps]
            two.append(("ieee", permuted, permuted_comps, 0, 0))
    # Range cases of the plan with repulsion values.
    range_quartets = [
        [(6, "100", "O"), (0, "100", "O"), (6, "100", "Q10"), (0, "100", "Q10")],       # L = 12, Boys
        [(6, "3", "O"), (6, "3", "O"), (6, "3", "Q15"), (6, "3", "Q15")],               # L = 24, Boys
        [(6, "100", "O"), (6, "100", "O"), (6, "100", "Q01"), (6, "100", "Q01")],       # overflow
        [(6, "0.0048828125", "O"), (6, "0.0048828125", "O"),
         (6, "0.0048828125", "Q01"), (6, "0.0048828125", "Q01")],                       # power underflow
        [(6, THETA_001, "O"), (6, THETA_001, "O"),
         (6, THETA_001, "Q01"), (6, THETA_001, "Q01")],                                 # R^(n)_000 underflow
        [(0, TIGHT, "O"), (0, TIGHT, "Q5"), (0, TIGHT, "O"), (0, TIGHT, "Q5")],         # prefactor underflow
    ]
    if not quick:
        for shells in range_quartets:
            two.append(("ieee", shells, [(0, 0, 0, 0)], 0, 0))
    # Contracted blocks: shells of three primitives with coefficients of both
    # signs, every pair l_a, l_b <= 6, Cartesian and solid-harmonic, sampled
    # elements; all Cartesian elements of the blocks that have translated and
    # rotated copies.
    copied_pairs = ((1, 0), (2, 1), (3, 1))
    for la in range(lmax + 1):
        for lb in range(lmax + 1):
            mode = "cartesian" if (la, lb) in copied_pairs else "sample"
            cone.append(("ieee", f"{la}-A-3", f"{lb}-B-3", "AB", mode, rng.randrange(1 << 30)))
    ctwo.append(("ieee", ("2-A-3", "1-B-3", "1-C-3", "0-D-3"), True, "sample", rng.randrange(1 << 30)))
    ctwo.append(("ieee", ("2-A-2", "1-B-2", "1-C-2", "0-D-2"), True, "cartesian", rng.randrange(1 << 30)))
    # The self-overlap of every contracted function, l <= 6, in both kinds
    # (GBS-EQ-018; docs/verification/basis.md, "Normalization"): the diagonal
    # of the overlap in both kinds and sampled other elements.
    for l in range(lmax + 1):
        cone.append(("ieee", f"{l}-A-3", f"{l}-A-3", "A1", "self", rng.randrange(1 << 30)))
    # Translated and rotated copies (docs/verification/integrals.md,
    # "Invariants"), compared in the test with the blocks above.
    for suffix, nuc in (("t", "ABt"), ("r", "ABr")):
        for la, lb in copied_pairs:
            if la <= lmax and lb <= lmax:
                cone.append(("ieee", f"{la}-A{suffix}-3", f"{lb}-B{suffix}-3", nuc, "cartesian",
                             rng.randrange(1 << 30)))
        ctwo.append(("ieee", (f"2-A{suffix}-2", f"1-B{suffix}-2", f"1-C{suffix}-2", f"0-D{suffix}-2"),
                     True, "cartesian", rng.randrange(1 << 30)))
    # The whole bases: every one-electron shell pair (i >= j) and every
    # canonical shell quartet, all elements.
    for name, (nuc, ids) in BASIS_SETS.items():
        for i in range(len(ids)):
            for j in range(i + 1):
                cone.append(("ieee", ids[i], ids[j], nuc, "all", 0))
        pairs = [(i, j) for i in range(len(ids)) for j in range(i + 1)]
        for x in range(len(pairs)):
            for y in range(x + 1):
                (i, j), (k, l) = pairs[x], pairs[y]
                ctwo.append(("ieee", (ids[i], ids[j], ids[k], ids[l]), True, "all", 0))
    if not quick:
        for ids in (("6-A-2", "0-B-2", "0-C-2", "0-D-2"), ("6-A-2", "1-B-2", "1-C-2", "0-D-2"),
                    ("4-A-2", "2-B-2", "1-C-2", "0-D-2"), ("3-A-2", "3-B-2", "1-C-2", "0-D-2"),
                    ("2-A-2", "2-B-2", "2-C-2", "2-D-2")):
            ctwo.append(("ieee", ids, True, "sample", rng.randrange(1 << 30)))
    # mpfr at 256 bits: a subset at 160 digits.
    for la, lb in ((0, 0), (1, 0), (2, 1), (3, 3), (5, 2), (6, 6)):
        if la <= lmax and lb <= lmax:
            for exps, (xa, xb) in EXPONENT_SETS.items():
                one.append(("mpfr", la, lb, xa, "A", xb, "B", "AB", sample_pairs(la, lb, 3, rng)))
    one.append(("mpfr", min(6, lmax), min(6, lmax), "0.296875", "A", "1.703125", "A", "A1",
                sample_pairs(min(6, lmax), min(6, lmax), 3, rng)))
    for la in range(3):
        for lb in range(la + 1):
            for lc in range(3):
                for ld in range(lc + 1):
                    if la + lb + lc + ld <= 4 and (la, lb) >= (lc, ld):
                        ls = (la, lb, lc, ld)
                        shells = [(ls[k], ERI_EXPONENTS[k], four[k]) for k in range(4)]
                        two.append(("mpfr", shells, sample_quartet(ls, 4, rng), 0, 0))
    if not quick:
        shells = [(6, ERI_EXPONENTS[0], "A"), (0, ERI_EXPONENTS[1], "B"), (6, ERI_EXPONENTS[2], "C"),
                  (0, ERI_EXPONENTS[3], "D")]
        two.append(("mpfr", shells, sample_components([6, 0, 6, 0], 6, rng), 0, 0))
        shells = [(6, ERI_EXPONENTS[k], four[k]) for k in range(4)]
        two.append(("mpfr", shells, sample_components([6] * 4, 3, rng), 0, 0))
        shells = [(6, DIFFUSE, "A"), (0, TIGHT, "B"), (6, TIGHT, "C"), (0, DIFFUSE, "D")]
        two.append(("mpfr", shells, sample_components([6, 0, 6, 0], 3, rng), 0, 0))
        shells = [(6, TIGHT, "A"), (0, TIGHT, "A"), (6, DIFFUSE, "B"), (0, DIFFUSE, "B")]
        two.append(("mpfr", shells, sample_components([6, 0, 6, 0], 3, added), 0, 0))
    for la, lb in ((0, 0), (3, 1), (6, 0)):
        if la <= lmax and lb <= lmax:
            cone.append(("mpfr", f"{la}-A-3", f"{lb}-B-3", "AB", "sample", rng.randrange(1 << 30)))
    for l in (0, 3):
        if l <= lmax:
            cone.append(("mpfr", f"{l}-A-3", f"{l}-A-3", "A1", "self", rng.randrange(1 << 30)))
    ctwo.append(("mpfr", ("2-A-2", "1-B-2", "1-C-2", "0-D-2"), True, "sample", rng.randrange(1 << 30)))
    ctwo.append(("mpfr", ("3-A-1", "3-B-1", "1-C-1", "0-D-1"), True, "sample", rng.randrange(1 << 30)))
    return one, two, cone, ctwo


def _run(batch):
    """Runs the tasks of a batch in one process, so that the Boys values the
    oracles cache for one set of exponents and centers are reused."""
    out = []
    for index, (kind, spec) in batch:
        start = time.time()
        function = {"one": task_one, "two": task_two, "cone": task_contracted_one,
                    "ctwo": task_contracted_two}[kind]
        lines, checks = function(spec)
        out.append((index, (kind, spec, lines, checks, time.time() - start)))
    return out


def _weight(task):
    kind, spec = task
    if kind == "one":
        la, lb, pairs = spec[1], spec[2], spec[8]
        count = len(pairs) if pairs is not None else \
            len(ib.cartesian_components(la)) * len(ib.cartesian_components(lb))
        return 3 * count * (la + lb + 1) * (3 if spec[0] == "mpfr" else 1)
    if kind == "two":
        shells = spec[1]
        count = len(spec[2]) if spec[2] is not None else 1
        for l, _, _ in shells:
            if spec[2] is None:
                count *= (l + 1) * (l + 2) // 2
        return int(30 * (sum(l for l, _, _ in shells) + 1) ** 2 * count ** 0.5)
    if kind == "cone":
        la, lb = int(spec[1][0]), int(spec[2][0])
        return 27 * len(ib.cartesian_components(la)) * len(ib.cartesian_components(lb))
    size = 1
    for shell_id in spec[1]:
        l, _, prims = shell_data(shell_id)
        size *= len(ib.cartesian_components(l)) * len(prims)
    return 5 * size


def _group(task):
    """The key of the tasks that share their Boys values: the table and the
    exponents and centers (or contracted shells without their angular
    momenta)."""
    kind, spec = task
    if kind == "one":
        return (kind, spec[0], spec[3], spec[4], spec[5], spec[6], spec[7])
    if kind == "two":
        return (kind, spec[0], tuple((x, c) for _, x, c in spec[1]))
    if kind == "cone":
        return (kind, spec[0], spec[1].split("-", 1)[1], spec[2].split("-", 1)[1], spec[3])
    return (kind, spec[0], tuple(s.split("-", 1)[1] for s in spec[1]))


#: The largest number of tasks of a batch, by kind: the one-electron groups
#: share the Boys values of one geometry; the others are dominated by work
#: that is not shared.
BATCH_SIZE = {"one": 8, "two": 3, "cone": 2, "ctwo": 2}


def make_batches(tasks, jobs):
    """Batches of tasks of one group each, a group split into as many
    batches as its weight needs for an even load on `jobs` processes."""
    groups = {}
    for index, task in enumerate(tasks):
        groups.setdefault(_group(task), []).append((index, task))
    total = sum(_weight(t) for t in tasks)
    target = max(1, total // (3 * max(1, jobs)))
    batches = []
    for members in groups.values():
        members.sort(key=lambda item: _weight(item[1]), reverse=True)
        weight = sum(_weight(t) for _, t in members)
        size = BATCH_SIZE[members[0][1][0]]
        count = max(1, min(len(members), max(-(-weight // target), -(-len(members) // size))))
        parts = [[] for _ in range(count)]
        loads = [0] * count
        for item in members:
            k = loads.index(min(loads))
            parts[k].append(item)
            loads[k] += _weight(item[1])
        batches += [(load, part) for load, part in zip(loads, parts)]
    batches.sort(key=lambda b: b[0], reverse=True)
    return [part for _, part in batches]


#: The types of the outcome field, in its order, and the table each reads.
OUTCOME_TYPES = (("binary32", "ieee"), ("binary64", "ieee"), ("binary128", "ieee"), ("mpfr", "mpfr"))


def outcome_counts(lines, group_words, value_words):
    """The lines "outcomes <table> <type> <A> <R> <E>": the number of values
    (of blocks, for the contracted file) of each table whose expected outcome
    for the type is A, R, or E, for the types that read the table. The tests
    count the outcomes they read and require these numbers (L2 of the review
    of part B), so that a change of the expected outcomes is seen."""
    counts = {}
    table = None
    for line in lines:
        words = line.split()
        if words[0] in group_words:
            table = words[1]
        if words[0] not in value_words:
            continue
        if words[0] == "block":
            outcome = words[6] if words[2] == "one" else words[7]
        else:
            # The outcome is the word after the four tolerance words.
            outcome = words[(3 if words[0] != "g" else 5) + 5]
        for k, (name, reads) in enumerate(OUTCOME_TYPES):
            if reads == table:
                entry = counts.setdefault((table, name), {"A": 0, "R": 0, "E": 0})
                entry[outcome[k]] += 1
    return [f"outcomes {table} {name} {c['A']} {c['R']} {c['E']}"
            for (table, name), c in sorted(counts.items(), key=lambda item: (
                item[0][0], [n for n, _ in OUTCOME_TYPES].index(item[0][1])))]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--data", required=True, help="directory of the data files")
    parser.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--quick", action="store_true",
                        help="a reduced plan for development (not for the committed files)")
    args = parser.parse_args(argv)
    check_exact_inputs()
    one, two, cone, ctwo = plan(args.quick)
    tasks = [("one", s) for s in one] + [("two", s) for s in two] + \
        [("cone", s) for s in cone] + [("ctwo", s) for s in ctwo]
    results = [None] * len(tasks)
    start = time.time()
    batches = make_batches(tasks, args.jobs)
    print(f"{len(tasks)} tasks in {len(batches)} batches", file=sys.stderr)
    with Pool(args.jobs) as pool:
        for out in pool.imap_unordered(_run, batches):
            for index, result in out:
                results[index] = result
            print(f"[{time.time() - start:7.1f} s] batch of {len(out)} {out[0][1][0]} tasks, "
                  f"{sum(r[4] for _, r in out):6.1f} s", file=sys.stderr)
    checks = sum(r[3] for r in results)
    header = [
        "# Generated by tools/reference/integrals-test-values.py; do not edit.",
        "# Values: oracle 3 (Obara-Saika, verified by double evaluation); tolerance data and",
        "# expected range outcomes: tools/reference/integral_bounds.py. See the generator for",
        "# the format.",
        f"# Cross-checks passed: {checks} (oracle 1 for l <= 3 and s nuclear attraction,",
        "# oracle 2 for sampled repulsion integrals).",
    ]
    centers = [f"center {name} {' '.join(c)}" for name, c in CENTERS.items()]
    nuclei = [f"nuclei {name} {len(n)} " + " ".join(f"{z} {c}" for z, c in n)
              for name, n in NUCLEI.items()]
    shells = []
    used = set()
    for result in results:
        if result[0] == "cone":
            used.update(result[1][1:3])
        elif result[0] == "ctwo":
            used.update(result[1][1])
    for shell_id in sorted(used, key=lambda x: (x.split("-")[1], int(x.split("-")[0]), x)):
        l, c, prims = shell_data(shell_id)
        text = " ".join(f"{e} {d}" for e, d in prims)
        shells.append(f"shell {shell_id} {l} {c} {len(prims)} {text}")
    shells += [f"basisset {name} {nuc} {len(ids)} {' '.join(ids)}"
               for name, (nuc, ids) in BASIS_SETS.items()]
    out = Path(args.data)
    primitive = [line for r in results if r[0] in ("one", "two") for line in r[2]]
    contracted = [line for r in results if r[0] in ("cone", "ctwo") for line in r[2]]
    with open(out / "integrals-primitive-references.txt", "w") as f:
        f.write("\n".join(header + centers + nuclei + primitive
                          + outcome_counts(primitive, ("pair", "quartet"), ("S", "T", "V", "g"))) + "\n")
    with open(out / "integrals-contracted-references.txt", "w") as f:
        f.write("\n".join(header + centers + nuclei + shells + contracted
                          + outcome_counts(contracted, ("block",), ("block",))) + "\n")
    print(f"done in {time.time() - start:.1f} s, {checks} cross-checks", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
