#!/usr/bin/env python3
"""The inputs and comparison specifications of the M2 regression cases.

Writes, for every case of docs/verification/integrals.md ("Regression cases
and samples"), regressions/M000002/<case>/input.json and comparison.json.
With --check, the files are compared with what would be written and nothing
is written; the exit status is 1 when a file differs or is missing.

Comparisons (docs/verification/integrals.md, "Regression cases"):

  - every array quantity of results.cartesian and results.spherical is
    compared element by element with an absolute tolerance per scalar type
    (kind floating_point): the bound of "Tolerances",

        b_1 = (2 r + i + b c_F) eps_p,
        tolerance = b_1 c / (1 - b_1) + 11 t_min N_comb Gamma + 2 eps_p c,

    with c, r, i, b from the bound evaluator tools/reference/integral_bounds.py
    for the largest element of the array, rounded up to two significant
    digits; the last term covers the rounding of a reference value (as in
    modules/integrals/tests/reference_support.hpp, with c >= |I| in place of
    |I|). The largest element is located in the output of a binary64 run of
    mahoqc-integrals (--program); its value is not used.
  - the counts and the shell list of results.basis are integer results,
    compared exactly (docs/design/regression-harness.md, "Integer results").

The shells are built here from the data files of modules/basis/data/bse/
(after the SHA-256 check against the provenance record) or from the inline
shells of the case, independently of MahoQC, and checked against
results.basis of the run. The bound evaluator assumes inputs exact in every
type; the inputs of these cases are decimal exponents, coefficients, and
coordinates in angstrom, so every input of the evaluator is given a relative
error of 2 eps_p (decimal conversion and the angstrom-to-bohr division), an
upper bound, and the primitive factors 2 eps_p more than the evaluator of the
test data gives them.

The cases of ERROR_CASES expect an error document for each of their scalar
types (docs/design/regression-harness.md, "Expected errors"): their
comparison.json has no quantity and lists expected_errors; nothing is run to
write them.

With --heavy-atom-prediction, the tool prints instead the outcome of the
range rule of docs/design/integrals.md, "Range of the scalar type", from the
bound evaluator, for the one-electron shell blocks of the input of the
binary32 refusal of a heavy-atom basis set
(tests/fixtures/heavy-atom/zn2-sto3g.json).

Usage: integrals-regression-cases.py --program BUILD/bin/mahoqc-integrals [--check] [--case NAME]...
       integrals-regression-cases.py --program X --heavy-atom-prediction
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import os
import shutil
import struct
import subprocess
import sys
import tempfile
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import mpmath

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "tools"))

import integral_bounds as ib  # noqa: E402
from mahoqc_regression.jsontext import JsonNumber, dump_bytes  # noqa: E402


def _load(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BASIS = _load("basis_test_values", "basis-test-values.py")
TEST_VALUES = _load("integrals_test_values", "integrals-test-values.py")

MILESTONE = ROOT / "regressions" / "M000002"
MOLECULES = ROOT / "regressions" / "molecules"
DATA = ROOT / "modules" / "basis" / "data" / "bse"
#: CODATA 2022 bohr radius in angstrom (docs/design/units-and-constants.md).
BOHR_IN_ANGSTROM = Fraction("0.529177210544")
#: Relative input error, in units of eps_p, of every input of the evaluator.
INPUT_UNITS = 2.0

#: Scalar type tag: (precision p, t_min, c_F of the Boys values). t_min is
#: n_min for the IEEE types and 2^p n_min = 2^(256 - 1073741824) for mpfr at
#: 256 bits, for which the upper bound 2^-1000000 is used (exact arithmetic
#: with the true value would need numbers of a billion bits; the term does
#: not change a tolerance rounded to two digits either way).
TYPES = {
    "binary32": (24, Fraction(1, 2 ** 126), 302),
    "binary64": (53, Fraction(1, 2 ** 1022), 362),
    "binary128": (113, Fraction(1, 2 ** 16382), 509),
    "mpfr-256": (256, Fraction(1, 2 ** 1000000), 1040),
}

S_PRIMITIVE = {"exponents": ["0.8125"], "coefficients": ["1"]}
TWO = {"exponents": ["1.375", "0.34375"], "coefficients": ["0.5625", "0.4375"]}


def inline(atom: int, l: int, shell: dict) -> dict:
    return {"atom": atom, "angular_momentum": l, "exponents": shell["exponents"],
            "coefficients": shell["coefficients"]}


# (case, molecule, multiplicity, basis section, types, speed), as in
# docs/verification/integrals.md, "Regression cases". The speed follows the
# rule of docs/design/regression-harness.md, "Measuring the speed" (CPU time
# of each CTest test over 10 s in a GCC Release build; owner decisions of
# 2026-12-10); every M2 case is fast.
CASES = [
    ("integrals-h2-sto3g", "h2", 1, {"name": "sto-3g", "functions": "both"},
     ["binary64", "binary32", "binary128", "mpfr-256"], "fast"),
    ("integrals-water-sto3g", "water", 1, {"name": "sto-3g", "functions": "both"},
     ["binary64", "binary32", "binary128", "mpfr-256"], "fast"),
    ("integrals-water-631g", "water", 1, {"name": "6-31g", "functions": "both"},
     ["binary64", "binary32", "binary128"], "fast"),
    ("integrals-water-ccpvdz", "water", 1, {"name": "cc-pvdz", "functions": "spherical"},
     ["binary64", "binary32"], "fast"),
    ("integrals-h-s-analytic", "h", 2, {"shells": [inline(0, 0, S_PRIMITIVE)], "functions": "both"},
     ["binary64", "binary32", "binary128", "mpfr-256"], "fast"),
    ("integrals-h2-inline-d", "h2", 1,
     {"shells": [inline(0, 0, TWO), inline(0, 2, S_PRIMITIVE), inline(1, 0, TWO), inline(1, 2, S_PRIMITIVE)],
      "functions": "both"},
     ["binary64", "binary32", "binary128"], "fast"),
    ("integrals-h2-inline-f", "h2", 1, {"shells": [inline(0, 3, TWO), inline(1, 3, TWO)], "functions": "both"},
     ["binary64", "binary32"], "fast"),
    # One primitive, not the two of the plan: with two, the case takes about
    # 3 and 4 minutes (binary64, binary128) in the Debug build with
    # sanitizers, beyond the test run time of docs/verification/README.md
    # (amended in implementation, M2 part C, approved by the owner on
    # 2026-12-10; docs/verification/integrals.md). Fast (owner decision of
    # 2026-12-10): its binary128 test took at most 6.6 s of CPU time in the
    # Release build; it had been labelled slow from its ctest -j8 times.
    ("integrals-h-inline-l6", "h", 2, {"shells": [inline(0, 6, S_PRIMITIVE)], "functions": "spherical"},
     ["binary64", "binary128"], "fast"),
    # A heavy atom in the default tests (owner decision of 2026-12-10): ZnH in
    # STO-3G, which binary32 accepts. Solid-harmonic functions only, so that
    # the three self references stay below about 5 MB
    # (docs/verification/integrals.md, "Heavy-atom regression case").
    ("integrals-znh-sto3g", "znh", 2, {"name": "sto-3g", "functions": "both"},
     ["binary64", "binary32"], "fast"),
]

# Cases that expect an error document (docs/design/regression-harness.md,
# "Expected errors"): (case, molecule, multiplicity, basis section, speed,
# {scalar type: (kind, location, message fragments, justification)}).
#
# integrals-zn2-sto3g: the refusal in binary32 of a heavy-atom basis set
# (owner decision of 2026-12-10, option 1; docs/verification/integrals.md,
# "Regression cases and samples"). The geometry is that of
# tests/fixtures/heavy-atom/zn2-sto3g.json, 4.5 bohr, written in angstrom.
# binary32 only: the success in binary64 takes about 90 s in the Debug build
# with sanitizers and writes 13 MB of repulsion integrals, beyond the test run
# time and the reference size of a default case; it stays the long test
# mahoqc-integrals-heavy-atom-binary64, the full check. binary64 of a heavy
# atom in the default tests is integrals-znh-sto3g (CASES).
ERROR_CASES = [
    ("integrals-zn2-sto3g", "zn2", 1, {"name": "sto-3g", "functions": "spherical"}, "fast",
     {"binary32": ("numerical_failure", "basis.name", ["leave the range of binary32 at prefactor cofactor"],
                   "The refusal in binary32 of a heavy-atom basis set is the specification (owner decision of "
                   "2026-12-10, option 1; docs/design/integrals.md, Range of the scalar type): the prefactor of a "
                   "primitive pair of the 2p shells of the two atoms falls below t_min while its cofactor exceeds "
                   "2^p; the bound evaluator predicts the refusal at prefactor cofactor for the shell block 10, 2 "
                   "(tests/fixtures/heavy-atom/README.md)")}),
]

QUANTITIES = [("overlap", "dimensionless"), ("kinetic_energy", "hartree"),
              ("nuclear_attraction", "hartree"), ("electron_repulsion", "hartree")]
SHELL_MEMBERS = ("atom", "angular_momentum", "primitive_count", "first_cartesian_function",
                 "first_spherical_function")


# ---------------------------------------------------------------------------
# Molecules and shells, independent of MahoQC.

def read_xyz(name: str) -> list[tuple[str, list[str]]]:
    lines = (MOLECULES / f"{name}.xyz").read_text(encoding="utf-8").splitlines()
    count = int(lines[0])
    return [(fields[0], fields[1:4]) for fields in (line.split() for line in lines[2:2 + count])]


SYMBOLS = {"H": 1, "He": 2, "Li": 3, "C": 6, "N": 7, "O": 8, "Zn": 30}


def bohr(text: str) -> float:
    return float(Fraction(Decimal(text)) / BOHR_IN_ANGSTROM)


def data_shells(name: str, atoms) -> list[tuple[int, int, list[tuple[str, str]]]]:
    """(atom, l, [(exponent, coefficient)]) in the order of GBS-DEF-002, from
    the data file verified against its provenance record."""
    index = json.loads((DATA / "index.json").read_text(encoding="utf-8"))
    file = index[name]
    record = json.loads((DATA / file.replace(".json", ".provenance.json")).read_text(encoding="utf-8"))
    data_bytes = (DATA / file).read_bytes()
    if hashlib.sha256(data_bytes).hexdigest() != record["sha256"]:
        raise SystemExit(f"{file} does not match its provenance record")
    data = json.loads(data_bytes)
    shells = []
    for atom, (symbol, _) in enumerate(atoms):
        for entry in data["elements"][str(SYMBOLS[symbol])]["electron_shells"]:
            momenta = entry["angular_momentum"]
            for column, coefficients in enumerate(entry["coefficients"]):
                l = momenta[0] if len(momenta) == 1 else momenta[column]
                prims = [(e, d) for e, d in zip(entry["exponents"], coefficients) if not BASIS_ZERO(d)]
                shells.append((atom, l, prims))
    return shells


def BASIS_ZERO(text: str) -> bool:  # noqa: N802 - the rule of decimal_text_is_zero
    return all(c in "-+.0" for c in text.split("e")[0].split("E")[0])


def case_shells(basis: dict, atoms):
    if "name" in basis:
        return data_shells(basis["name"], atoms)
    return [(s["atom"], s["angular_momentum"],
             [(e, d) for e, d in zip(s["exponents"], s["coefficients"]) if not BASIS_ZERO(d)])
            for s in basis["shells"]]


# ---------------------------------------------------------------------------
# The bound of one contracted block.

def factor_nodes(l: int, prims):
    _, nodes = TEST_VALUES.primitive_factor_nodes(l, prims)
    return [ib.Node(n.v, n.c, n.r, n.i + INPUT_UNITS, n.b, n.z) for n in nodes]


def block_nodes(kind: str, shells, centers, nuclei, wanted, inexact_inputs: bool = True):
    """Nodes of the Cartesian elements `wanted` (component index tuples) of a
    contracted block (one-electron kinds or "repulsion"), with the component
    normalization applied, and N_comb."""
    original_exact = ib.exact
    if inexact_inputs:
        ib.exact = lambda x: ib.inexact(x, INPUT_UNITS)
    try:
        ls = [s[1] for s in shells]
        comps = [ib.cartesian_components(l) for l in ls]
        factors = [factor_nodes(s[1], s[2]) if inexact_inputs else TEST_VALUES.primitive_factor_nodes(s[1], s[2])[1]
                   for s in shells]
        rule = ib.RangeRule()
        nodes = {index: None for index in wanted}
        ranges = [range(len(s[2])) for s in shells]
        for g in itertools.product(*ranges):
            xs = [shells[k][2][g[k]][0] for k in range(len(shells))]
            if kind == "repulsion":
                evaluator = ib.RepulsionEvaluator([(ls[k], xs[k], centers[k]) for k in range(4)], rule)
                f = ib.mul(ib.mul(factors[0][g[0]], factors[1][g[1]]), ib.mul(factors[2][g[2]], factors[3][g[3]]))
                for index in wanted:
                    node, _ = evaluator.integral(*[comps[k][index[k]] for k in range(4)], f, rule, True)
                    nodes[index] = node if nodes[index] is None else ib.add(nodes[index], node)
            else:
                pair = ib.Pair(xs[0], centers[0], xs[1], centers[1], ls[0], ls[1] + 2, rule)
                f = ib.mul(factors[0][g[0]], factors[1][g[1]])
                if kind == "kinetic":
                    kf = ib.KineticFactors(pair, ls[1], rule)
                elif kind == "nuclear":
                    tables = ib.nuclear_tables(pair, ls[0] + ls[1], nuclei, rule)
                for index in wanted:
                    a, b = comps[0][index[0]], comps[1][index[1]]
                    if kind == "overlap":
                        w = ib.overlap_cofactor(pair, a, b, rule)
                    elif kind == "kinetic":
                        w = ib.kinetic_cofactor(pair, kf, a, b, rule)
                    else:
                        w = ib.nuclear_cofactor(pair, ib.hermite_products(pair, a, b, rule), tables, rule)
                    node = ib.contribution(f, w, [pair.prefactor], rule)
                    nodes[index] = node if nodes[index] is None else ib.add(nodes[index], node)
        norms = [TEST_VALUES.transformation_data(l)[1] for l in ls]
        for index in wanted:
            node = nodes[index]
            for k in range(len(ls)):
                node = ib.mul(node, ib.inexact(float(norms[k][index[k]]), 2.0))
            nodes[index] = node
    finally:
        ib.exact = original_exact
    combinations = 1
    for s in shells:
        combinations *= len(s[2])
    return nodes, combinations, rule


def spherical_node(nodes: dict, ls, target):
    """The node of the solid-harmonic element `target` from the Cartesian
    nodes, transformed one index at a time, first index first, skipping exact
    zeros of U, with the operations of transform_nodes of the test generator."""
    current = dict(nodes)
    for position, l in enumerate(ls):
        u, _ = TEST_VALUES.transformation_data(l)
        rows = len(ib.cartesian_components(l))
        m = target[position]
        transformed = {}
        keys = sorted({key[:position] + key[position + 1:] for key in current})
        for rest in keys:
            total = None
            for a in range(rows):
                coefficient = u[a + rows * m]
                if coefficient == 0:
                    continue
                key = rest[:position] + (a,) + rest[position:]
                term = ib.mul(ib.inexact(float(coefficient), 4.0), current[key])
                total = term if total is None else ib.add(total, term)
            transformed[rest[:position] + (m,) + rest[position:]] = total
        current = transformed
    return current[tuple(target)]


def element_tolerances(kind: str, spherical: bool, shells, centers, nuclei, element) -> dict[str, Fraction]:
    """The tolerance per type of one element (component indices within the block)."""
    ls = [s[1] for s in shells]
    if spherical:
        support = []
        for position, l in enumerate(ls):
            u, _ = TEST_VALUES.transformation_data(l)
            rows = len(ib.cartesian_components(l))
            support.append([a for a in range(rows) if u[a + rows * element[position]] != 0])
        wanted = list(itertools.product(*support))
    else:
        wanted = [tuple(element)]
    cart_nodes, combinations, _ = block_nodes(kind, shells, centers, nuclei, wanted)
    node = spherical_node(cart_nodes, ls, element) if spherical else cart_nodes[tuple(element)]
    gamma = 1.0
    for l in ls:
        cart, sph = TEST_VALUES.gammas(l)
        gamma *= sph if spherical else cart
    result = {}
    for tag, (p, t_min, c_f) in TYPES.items():
        eps = Fraction(1, 2 ** p)
        b1 = (2 * Fraction(float(node.r)) + Fraction(float(node.i)) + Fraction(float(node.b)) * c_f) * eps
        c = Fraction(float(node.c))
        result[tag] = b1 * c / (1 - b1) + 11 * t_min * combinations * Fraction(float(gamma)) + 2 * eps * c
    return result


def round_up(value: Fraction) -> str:
    """Two significant digits, rounded up, as decimal text."""
    if value == 0:
        return "0"
    exponent = 0
    while value >= 100:
        value /= 10
        exponent += 1
    while value < 10:
        value *= 10
        exponent -= 1
    mantissa = -(-value.numerator // value.denominator)
    if mantissa == 100:
        mantissa, exponent = 10, exponent + 1
    return f"{mantissa // 10}.{mantissa % 10}e{exponent + 1}"


# ---------------------------------------------------------------------------
# The run that locates the largest elements.

def run_case(program: str, document: dict, scratch: Path) -> dict:
    case = scratch / "regressions" / "M000002" / "case"
    case.mkdir(parents=True)
    shutil.copytree(MOLECULES, scratch / "regressions" / "molecules")
    (case / "input.json").write_text(json.dumps(document), encoding="utf-8")
    environment = dict(os.environ)
    environment.pop("MAHOQC_BASIS_DATA_DIR", None)
    completed = subprocess.run([program, "input.json"], cwd=case, capture_output=True, text=True,
                               env=environment, check=False)
    output = json.loads(completed.stdout, parse_float=str, parse_int=str)
    if output.get("status") != "success":
        raise SystemExit(f"the run failed: {output.get('error')}")
    output["_directory"] = case
    return output


def values_of(output: dict, quantity: dict) -> list[float]:
    if "values" in quantity:
        return [float(v) for v in quantity["values"]]
    directory = output["_directory"] / output["input"]["output"]["directory"]
    data = (directory / quantity["file"]).read_bytes()
    return list(struct.unpack(f"<{len(data) // 8}d", data))


def largest_index(values: list[float], extent: int, rank: int) -> tuple[int, ...]:
    position = max(range(len(values)), key=lambda k: abs(values[k]))
    index = []
    for _ in range(rank):
        index.append(position % extent)
        position //= extent
    return tuple(index)


def shell_of(function: int, offsets: list[int]) -> int:
    shell = 0
    while shell + 1 < len(offsets) and offsets[shell + 1] <= function:
        shell += 1
    return shell


# ---------------------------------------------------------------------------
# The files.

def integer_entry(path: str, types: list[str], justification: str) -> dict:
    return {"path": path, "integer": {tag: "exact" for tag in types}, "justification": justification}


def comparison_for(name, molecule, multiplicity, basis, types, speed: str,
                   program: str) -> tuple[dict, dict]:
    document = {
        "schema": {"name": "mahoqc-input", "version": JsonNumber("1")},
        "system": {"geometry": {"file": f"../../molecules/{molecule}.xyz"}, "charge": JsonNumber("0"),
                   "multiplicity": JsonNumber(str(multiplicity))},
        "basis": basis,
        "numerics": {"scalar_type": "binary64"},
    }
    input_document = json.loads(json.dumps(document, default=lambda n: json.loads(n.text)))
    atoms = read_xyz(molecule)
    centers = [tuple(bohr(t) for t in position) for _, position in atoms]
    nuclei = [(SYMBOLS[symbol], centers[k]) for k, (symbol, _) in enumerate(atoms)]
    shells = case_shells(basis, atoms)
    with tempfile.TemporaryDirectory(prefix="mahoqc-m2-cases-") as directory:
        output = run_case(program, input_document, Path(directory))
        record = output["results"]["basis"]
        found = [(int(s["atom"]), int(s["angular_momentum"]), int(s["primitive_count"])) for s in record["shells"]]
        expected = [(a, l, len(p)) for a, l, p in shells]
        if found != expected:
            raise SystemExit(f"{name}: the shells of the run {found} differ from those built here {expected}")
        quantities = []
        kinds = [k for k in ("cartesian", "spherical") if k in output["results"]]
        for kind in kinds:
            spherical = kind == "spherical"
            extent = int(record[f"{kind}_function_count"])
            offsets = [int(s[f"first_{kind}_function"]) for s in record["shells"]]
            for quantity, unit in QUANTITIES:
                values = values_of(output, output["results"][kind][quantity])
                rank = 4 if quantity == "electron_repulsion" else 2
                index = largest_index(values, extent, rank)
                block = [shell_of(f, offsets) for f in index]
                element = [f - offsets[s] for f, s in zip(index, block)]
                block_shells = [shells[s] for s in block]
                block_centers = [centers[shells[s][0]] for s in block]
                bound_kind = {"overlap": "overlap", "kinetic_energy": "kinetic",
                              "nuclear_attraction": "nuclear", "electron_repulsion": "repulsion"}[quantity]
                tolerances = element_tolerances(bound_kind, spherical, block_shells, block_centers, nuclei,
                                                element)
                where = ", ".join(map(str, index))
                quantities.append({
                    "path": f"results.{kind}.{quantity}",
                    "tolerance": {"kind": "floating_point", "unit": unit,
                                  "absolute": {tag: round_up(tolerances[tag]) for tag in types}},
                    "justification": (
                        "The bound of docs/verification/integrals.md, Tolerances, for the largest element of the "
                        f"array ({where}; shells {', '.join(map(str, block))}), with every input taken as carrying "
                        "a relative error of 2 eps_p, rounded up to two digits; "
                        "computed by tools/reference/integrals-regression-cases.py with the bound evaluator "
                        "tools/reference/integral_bounds.py"),
                })
    counts = "A function count of the basis is an integer and must not change (docs/verification/basis.md, " \
             "Regression cases and samples)"
    shell_text = "The shell list of the basis is compared exactly (docs/verification/basis.md, Regression cases " \
                 "and samples)"
    entries = [integer_entry("results.basis.cartesian_function_count", types, counts),
               integer_entry("results.basis.spherical_function_count", types, counts)]
    for s in range(len(shells)):
        for member in SHELL_MEMBERS:
            entries.append(integer_entry(f"results.basis.shells[{s}].{member}", types, shell_text))
    comparison = {"schema": {"name": "mahoqc-comparison", "version": JsonNumber("1")},
                  "program": "mahoqc-integrals", "speed": speed, "quantities": quantities + entries}
    return document, comparison


def error_case_files(name, molecule, multiplicity, basis, speed, errors) -> tuple[dict, dict]:
    """The input and the comparison specification of a case of ERROR_CASES."""
    document = {
        "schema": {"name": "mahoqc-input", "version": JsonNumber("1")},
        "system": {"geometry": {"file": f"../../molecules/{molecule}.xyz"}, "charge": JsonNumber("0"),
                   "multiplicity": JsonNumber(str(multiplicity))},
        "basis": basis,
        "numerics": {"scalar_type": "binary64"},
    }
    comparison = {"schema": {"name": "mahoqc-comparison", "version": JsonNumber("1")},
                  "program": "mahoqc-integrals", "speed": speed, "quantities": [],
                  "expected_errors": {tag: {"kind": kind, "location": location, "message_contains": fragments,
                                            "justification": justification}
                                      for tag, (kind, location, fragments, justification) in errors.items()}}
    return document, comparison


# The input of the binary32 refusal of a heavy-atom basis set
# (docs/verification/integrals.md, "Regression cases and samples"; owner
# decision of 2026-12-10, option 1), checked by the test of the executable.
HEAVY_ATOM_INPUT = ROOT / "tests" / "fixtures" / "heavy-atom" / "zn2-sto3g.json"


def heavy_atom_prediction() -> int:
    """The outcome of the range rule, from the bound evaluator, for every
    one-electron shell block of the heavy-atom input (the repulsion blocks
    are too many to evaluate here): the blocks refused in binary32 and
    whether binary64 accepts them, with the quantities named. The inputs are
    taken as exact, as the evaluator defines its outcome; a block whose
    evaluation lies within its error bound of a threshold is "either" (E)."""
    document = json.loads(HEAVY_ATOM_INPUT.read_text(encoding="utf-8"))
    geometry = document["system"]["geometry"]
    atoms = [(a["element"], [str(x) for x in a["position"]]) for a in geometry["atoms"]]
    centers = [tuple(float(Decimal(t)) for t in position) for _, position in atoms]
    nuclei = [(SYMBOLS[symbol], centers[k]) for k, (symbol, _) in enumerate(atoms)]
    shells = data_shells(document["basis"]["name"], atoms)
    print(f"{HEAVY_ATOM_INPUT.relative_to(ROOT)}: {len(shells)} shells")
    refused = 0
    for i in range(len(shells)):
        for j in range(len(shells)):
            states = {}
            reasons = {}
            for kind in ("overlap", "kinetic", "nuclear"):
                block = [shells[i], shells[j]]
                comps = [ib.cartesian_components(s[1]) for s in block]
                wanted = list(itertools.product(range(len(comps[0])), range(len(comps[1]))))
                _, _, rule = block_nodes(kind, block, [centers[shells[i][0]], centers[shells[j][0]]],
                                         nuclei, wanted, inexact_inputs=False)
                for name, state in rule.state.items():
                    if state != "A" or states.get(name, "A") != "A":
                        states[name] = "R" if "R" in (state, states.get(name)) else "E"
                        reasons.setdefault(name, []).extend(rule.reasons[name])
                    else:
                        states.setdefault(name, "A")
            if states.get("binary32") != "A":
                refused += 1
                names = sorted({r.split(":")[0] for r in reasons.get("binary32", [])})
                print(f"  shells {i}, {j} (atoms {shells[i][0]}, {shells[j][0]}; l = {shells[i][1]}, {shells[j][1]}):"
                      f" binary32 {states['binary32']} at {', '.join(names)}; binary64 {states.get('binary64')}")
    print(f"{refused} one-electron blocks refused or undecided in binary32")
    return 0


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--program", required=True, help="a mahoqc-integrals executable (binary64 run)")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--case", action="append", help="only these cases")
    parser.add_argument("--heavy-atom-prediction", action="store_true",
                        help="print the range-rule outcome of the heavy-atom input and exit")
    options = parser.parse_args(arguments)
    if options.heavy_atom_prediction:
        return heavy_atom_prediction()
    options.program = str(Path(options.program).resolve())
    status = 0
    planned = [(case[0], lambda case=case: comparison_for(*case, options.program)) for case in CASES]
    planned += [(case[0], lambda case=case: error_case_files(*case)) for case in ERROR_CASES]
    for name, make in planned:
        if options.case and name not in options.case:
            continue
        document, comparison = make()
        directory = MILESTONE / name
        for file, content in (("input.json", document), ("comparison.json", comparison)):
            data = dump_bytes(content)
            path = directory / file
            if options.check:
                if not path.is_file() or path.read_bytes() != data:
                    print(f"DIFFERS {path}")
                    status = 1
            else:
                directory.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)
                print(f"wrote {path}")
    return status


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
