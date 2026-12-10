#!/usr/bin/env python3
"""Precision per scalar type of the M2 regression cases.

Makes the measurement planned in docs/verification/integrals.md, "Precision
per scalar type" (and docs/design/integrals.md, "Precision"): every
regression case of regressions/M000002/ that writes arrays is run, with its
input unchanged except numerics, in binary32, binary64, binary128, and mpfr
at 512 bits (by default), and the errors of the first three are measured
against mpfr at 512 bits, element by element, for every array of
results.cartesian and results.spherical. For each case, function kind,
array, and type it reports

  - the largest |I^ - I| / Ibar, in units of eps_p = 2^-p, with Ibar the
    absolute companion of the element;
  - the largest ratio of |I^ - I| to the a priori bound of the element,

        b_1 = (2 r + i + b c_F) eps_p,
        bound = b_1 Ibar / (1 - b_1) + 11 t_min N_comb Gamma,

    the bound of "Tolerances" without the term for the rounding of an oracle
    reference (the reference here is mpfr at 512 bits, whose own bound is
    below 2^-400 of these);
  - the largest |I^ - I| / |I| over the elements with |I| >= 1e-3 Ibar;
  - the distribution of Ibar / |I| by decade, with I = 0 and the elements
    with 0 < |I| <= 2^(64 - q) Ibar (q the mpfr precision; elements that
    vanish in exact arithmetic, nonzero only by the rounding of the
    reference) counted separately;

and every element whose error exceeds its bound, which would be a failure
of the a priori analysis and is listed, not explained away. A run that
writes an error document (a range refusal) is reported with its message.

Ibar, r, i, b, N_comb, and Gamma come from the bound evaluator
tools/reference/integral_bounds.py, applied to every element exactly as
tools/reference/integrals-regression-cases.py applies it to the largest
element of an array (every input taken as carrying a relative error of
2 eps_p): for the shell blocks the module computes (one-electron blocks
(i, j) with i >= j, repulsion blocks of the canonical quartets ij >= kl,
docs/design/integrals.md, "Shell blocks and symmetry"), all components, then
the solid-harmonic transformation one index at a time, first index first,
skipping exact zeros of U; every element of a non-canonical position takes
the data of its canonical element, as the module copies the value. The range
rule of the evaluator is not evaluated here (it does not change the nodes),
which makes the evaluation fast enough for every element.

The outputs are read with the side-car reader of the regression harness
(tools/mahoqc_regression/quantities.py) as exact rational numbers; the
differences are formed exactly and converted to binary64 only for the report.
The bound evaluator works in binary64, as it does for the tolerances.

Large outputs (the mpfr side-car files of water in cc-pVDZ take about 50 MB)
stay in the work directory, which must lie outside the repository.

Usage: integrals-precision-per-type.py --bin-dir BUILD/bin --work-dir DIR
           [--case NAME]... [--mpfr-bits 512] [--jobs N] [--json FILE]

BUILD must enable binary128 and mpfr. Exit status 0 when every element is
within its bound and every run succeeds, 1 otherwise, 2 for a usage error.
"""

from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import math
import multiprocessing
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "tools"))

import integral_bounds as ib  # noqa: E402
from mahoqc_regression import exact  # noqa: E402
from mahoqc_regression.quantities import read_quantity  # noqa: E402
from mahoqc_regression.tree import Tree, run_case  # noqa: E402


def _load(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CASES = _load("integrals_regression_cases", "integrals-regression-cases.py")
TEST_VALUES = CASES.TEST_VALUES

#: The measured types: (tag, p, t_min, c_F), with c_F of the Boys values from
#: docs/design/integrals.md, "Boys function" (as in integrals-regression-cases.py).
MEASURED = [(tag, *CASES.TYPES[tag]) for tag in ("binary32", "binary64", "binary128")]
QUANTITIES = [("overlap", "overlap"), ("kinetic_energy", "kinetic"),
              ("nuclear_attraction", "nuclear"), ("electron_repulsion", "repulsion")]
#: The relative-error statistic uses the elements with |I| >= RELATIVE_FLOOR Ibar (the plan).
RELATIVE_FLOOR = Fraction(1, 1000)


class NoRule(ib.RangeRule):
    """A range rule that records nothing: the nodes do not depend on it."""

    def quantity(self, *arguments, **keywords) -> None:
        pass

    def term(self, *arguments, **keywords) -> None:
        pass

    def boys(self, *arguments, **keywords) -> None:
        pass

    def cofactor(self, *arguments, **keywords) -> None:
        pass


_U_CACHE: dict[int, tuple[list, list]] = {}


def transformation(l: int):
    if l not in _U_CACHE:
        u, c = TEST_VALUES.transformation_data(l)
        _U_CACHE[l] = ([float(x) for x in u], [float(x) for x in c])
    return _U_CACHE[l]


# ---------------------------------------------------------------------------
# Bound data of one shell block.

def cartesian_block(kind: str, shells, centers, nuclei) -> list:
    """Nodes of every Cartesian element of a contracted block, column-major
    over the component indices, with the component normalization applied:
    the computation of block_nodes of integrals-regression-cases.py, without
    the range rule and with the Hermite products of a bra cached."""
    original_exact = ib.exact
    ib.exact = lambda x: ib.inexact(x, CASES.INPUT_UNITS)
    try:
        ls = [s[1] for s in shells]
        comps = [ib.cartesian_components(l) for l in ls]
        extents = [len(c) for c in comps]
        factors = [CASES.factor_nodes(s[1], s[2]) for s in shells]
        rule = NoRule()
        # Column-major: the first index varies fastest.
        wanted = [tuple(reversed(t)) for t in itertools.product(*[range(n) for n in reversed(extents)])]
        nodes = [None] * len(wanted)
        for g in itertools.product(*[range(len(s[2])) for s in shells]):
            xs = [shells[k][2][g[k]][0] for k in range(len(shells))]
            if kind == "repulsion":
                evaluator = ib.RepulsionEvaluator([(ls[k], xs[k], centers[k]) for k in range(4)], rule)
                f = ib.mul(ib.mul(factors[0][g[0]], factors[1][g[1]]), ib.mul(factors[2][g[2]], factors[3][g[3]]))
                prefactors = [evaluator.bra.prefactor, evaluator.ket.prefactor]
                bra_products = {}
                for position, index in enumerate(wanted):
                    a, b, c, d = (comps[k][index[k]] for k in range(4))
                    inner, _ = evaluator.ket_data(c, d, rule)
                    key = (index[0], index[1])
                    if key not in bra_products:
                        bra_products[key] = ib.hermite_products(evaluator.bra, a, b, rule)
                    w = ib.repulsion_cofactor(bra_products[key], inner.__getitem__, evaluator.quartet, rule)
                    node = ib.contribution(f, w, prefactors, rule)
                    nodes[position] = node if nodes[position] is None else ib.add(nodes[position], node)
            else:
                pair = ib.Pair(xs[0], centers[0], xs[1], centers[1], ls[0], ls[1] + 2, rule)
                f = ib.mul(factors[0][g[0]], factors[1][g[1]])
                if kind == "kinetic":
                    kf = ib.KineticFactors(pair, ls[1], rule)
                elif kind == "nuclear":
                    tables = ib.nuclear_tables(pair, ls[0] + ls[1], nuclei, rule)
                for position, index in enumerate(wanted):
                    a, b = comps[0][index[0]], comps[1][index[1]]
                    if kind == "overlap":
                        w = ib.overlap_cofactor(pair, a, b, rule)
                    elif kind == "kinetic":
                        w = ib.kinetic_cofactor(pair, kf, a, b, rule)
                    else:
                        w = ib.nuclear_cofactor(pair, ib.hermite_products(pair, a, b, rule), tables, rule)
                    node = ib.contribution(f, w, [pair.prefactor], rule)
                    nodes[position] = node if nodes[position] is None else ib.add(nodes[position], node)
        norms = [transformation(l)[1] for l in ls]
        for position, index in enumerate(wanted):
            node = nodes[position]
            for k in range(len(ls)):
                node = ib.mul(node, ib.inexact(norms[k][index[k]], 2.0))
            nodes[position] = node
    finally:
        ib.exact = original_exact
    return nodes


def spherical_block(nodes: list, ls) -> list:
    """The solid-harmonic nodes of a Cartesian block (column-major), one index
    at a time, first index first, summing over the Cartesian components in
    increasing order and skipping exact zeros of U, as spherical_node of
    integrals-regression-cases.py does for one element."""
    extents = [len(ib.cartesian_components(l)) for l in ls]
    current = nodes
    for position, l in enumerate(ls):
        u, _ = transformation(l)
        rows, cols = extents[position], 2 * l + 1
        before = math.prod(extents[:position])
        after = math.prod(extents[position + 1:])
        out = [None] * (before * cols * after)
        for outer in range(after):
            for m in range(cols):
                support = [(a, u[a + rows * m]) for a in range(rows) if u[a + rows * m] != 0]
                for inner in range(before):
                    total = None
                    for a, coefficient in support:
                        term = ib.mul(ib.inexact(coefficient, 4.0), current[inner + before * (a + rows * outer)])
                        total = term if total is None else ib.add(total, term)
                    out[inner + before * (m + cols * outer)] = total
        current = out
        extents[position] = cols
    return current


def block_data(task):
    """(task, {kind: [(c, r, i, b) per element, column-major]}, N_comb, {kind: Gamma})."""
    kind, kinds, shells, centers, nuclei = task
    ls = [s[1] for s in shells]
    cartesian = cartesian_block(kind, shells, centers, nuclei)
    out = {}
    gammas = {}
    for function_kind in kinds:
        nodes = spherical_block(cartesian, ls) if function_kind == "spherical" else cartesian
        out[function_kind] = [(float(n.c), float(n.r), float(n.i), float(n.b)) for n in nodes]
        gamma = 1.0
        for l in ls:
            cart, sph = TEST_VALUES.gammas(l)
            gamma *= sph if function_kind == "spherical" else cart
        gammas[function_kind] = gamma
    return out, math.prod(len(s[2]) for s in shells), gammas


# ---------------------------------------------------------------------------
# Bound data of whole arrays.

def array_bound_data(kind: str, kinds, shells, centers, nuclei, offsets, extents, jobs: int):
    """{function kind: list over the array elements (column-major) of
    (c, r, i, b, N_comb, Gamma)}, from the canonical blocks."""
    count = len(shells)
    if kind == "repulsion":
        pairs = [(i, j) for i in range(count) for j in range(i + 1)]
        blocks = [pairs[p] + pairs[q] for p in range(len(pairs)) for q in range(p + 1)]
    else:
        blocks = [(i, j) for i in range(count) for j in range(i + 1)]
    tasks = [(kind, kinds, [shells[s] for s in block], [centers[shells[s][0]] for s in block], nuclei)
             for block in blocks]
    if jobs > 1 and len(tasks) > 1:
        with multiprocessing.get_context("fork").Pool(jobs) as pool:
            results = pool.map(block_data, tasks, chunksize=1)
    else:
        results = [block_data(task) for task in tasks]
    rank = len(blocks[0])
    arrays = {}
    for function_kind in kinds:
        n = extents[function_kind]
        array = [None] * (n ** rank)
        for block, (data, n_comb, gammas) in zip(blocks, results):
            sizes = [(2 * shells[s][1] + 1) if function_kind == "spherical"
                     else len(ib.cartesian_components(shells[s][1])) for s in block]
            first = [offsets[function_kind][s] for s in block]
            for position, (c, r, i, b) in enumerate(data[function_kind]):
                local = []
                rest = position
                for size in sizes:
                    local.append(rest % size)
                    rest //= size
                f = [first[k] + local[k] for k in range(rank)]
                entry = (c, r, i, b, n_comb, gammas[function_kind])
                if rank == 2:
                    images = {(f[0], f[1]), (f[1], f[0])}
                else:
                    a, b_, c_, d = f
                    images = {(a, b_, c_, d), (b_, a, c_, d), (a, b_, d, c_), (b_, a, d, c_),
                              (c_, d, a, b_), (d, c_, a, b_), (c_, d, b_, a), (d, c_, b_, a)}
                for image in images:
                    linear = 0
                    for k in reversed(range(rank)):
                        linear = linear * n + image[k]
                    array[linear] = entry
        if any(entry is None for entry in array):
            raise SystemExit("internal error: an element without bound data")
        arrays[function_kind] = array
    return arrays


# ---------------------------------------------------------------------------
# Runs and measurement.

def run(tree: Tree, case_name: str, tag: str, bin_dir: Path, work: Path):
    case = tree.load_case(case_name)
    program = bin_dir / case.comparison.program
    started = time.process_time()
    result = run_case(tree, case, exact.parse_scalar_tag(tag), program, work)
    return result, time.process_time() - started


def decade(ratio: float) -> str:
    """The decade of Ibar/|I|. Ibar >= |I| in exact arithmetic; the binary64
    evaluation of Ibar may fall below |I| by its rounding, which is counted
    in the first decade; a larger shortfall is reported separately."""
    if ratio < 1 - 1e-9:
        return "<1"
    k = max(0, int(math.floor(math.log10(ratio))))
    return f"1e{k}"


def decade_order(key: str) -> float:
    """Sort key of the histogram: <1, the decades, then I~0 and I=0."""
    if key == "<1":
        return -1.0
    if key.startswith("1e"):
        return float(key[2:])
    return 1e9 if key == "I~0" else 2e9


def measure_case(tree: Tree, name: str, options) -> dict:
    case = tree.load_case(name)
    document = case.input
    molecule = Path(document["system"]["geometry"]["file"]).stem
    basis = json.loads(json.dumps(document["basis"], default=lambda n: json.loads(n.text)))
    atoms = CASES.read_xyz(molecule)
    centers = [tuple(CASES.bohr(t) for t in position) for _, position in atoms]
    nuclei = [(CASES.SYMBOLS[symbol], centers[k]) for k, (symbol, _) in enumerate(atoms)]
    shells = CASES.case_shells(basis, atoms)

    tags = ["binary32", "binary64", "binary128", f"mpfr-{options.mpfr_bits}"]
    outputs = {}
    report = {"case": name, "runs": {}, "arrays": [], "violations": []}
    for tag in tags:
        result, seconds = run(tree, name, tag, options.bin_dir, options.work_dir)
        status = result.document.get("status") if isinstance(result.document, dict) else None
        entry = {"status": status, "exit": result.returncode, "output": str(result.output_path)}
        if status != "success":
            error = result.document.get("error") if isinstance(result.document, dict) else None
            entry["error"] = error
            entry["problems"] = result.problems
            print(f"{name} {tag}: no success document: {error or result.problems}", flush=True)
        outputs[tag] = result
        report["runs"][tag] = entry
    reference_tag = tags[-1]
    if report["runs"][reference_tag]["status"] != "success":
        raise SystemExit(f"{name}: the mpfr reference run failed")
    reference = outputs[reference_tag].document
    record = reference["results"]["basis"]
    found = [(int(s["atom"].text), int(s["angular_momentum"].text), int(s["primitive_count"].text))
             for s in record["shells"]]
    if found != [(a, l, len(p)) for a, l, p in shells]:
        raise SystemExit(f"{name}: the shells of the run differ from those built here")
    kinds = [k for k in ("cartesian", "spherical") if k in reference["results"]]
    extents = {k: int(record[f"{k}_function_count"].text) for k in kinds}
    offsets = {k: [int(s[f"first_{k}_function"].text) for s in record["shells"]] for k in kinds}

    for quantity, bound_kind in QUANTITIES:
        started = time.monotonic()
        bounds = array_bound_data(bound_kind, kinds, shells, centers, nuclei, offsets, extents, options.jobs)
        bound_seconds = time.monotonic() - started
        for function_kind in kinds:
            path = f"results.{function_kind}.{quantity}"
            exact_values = read_quantity(reference["results"][function_kind][quantity], path,
                                         outputs[reference_tag].side_car_directory,
                                         exact.parse_scalar_tag(reference_tag)).values
            data = bounds[function_kind]
            histogram: dict[str, int] = {}
            noise = Fraction(1, 2 ** (options.mpfr_bits - 64))
            for (c, _, _, _, _, _), value in zip(data, exact_values):
                if value == 0:
                    key = "I=0"
                elif abs(value) <= noise * Fraction(c):
                    key = "I~0"
                else:
                    key = decade(float(Fraction(c) / abs(value)))
                histogram[key] = histogram.get(key, 0) + 1
            row = {"function_kind": function_kind, "quantity": quantity, "elements": len(exact_values),
                   "bound_wall_seconds": round(bound_seconds, 1), "ibar_over_i": histogram, "types": {}}
            for tag, p, t_min, c_f in MEASURED:
                if report["runs"][tag]["status"] != "success":
                    row["types"][tag] = None
                    continue
                result = outputs[tag]
                values = read_quantity(result.document["results"][function_kind][quantity], path,
                                       result.side_car_directory, exact.parse_scalar_tag(tag)).values
                eps = Fraction(1, 2 ** p)
                largest_companion = (0.0, None)
                largest_ratio = (0.0, None)
                largest_relative = (0.0, None)
                for position, ((c, r, i, b, n_comb, gamma), value, computed) in enumerate(
                        zip(data, exact_values, values)):
                    error = abs(computed - value)
                    b1 = (2 * Fraction(r) + Fraction(i) + Fraction(b) * c_f) * eps
                    bound = b1 * Fraction(c) / (1 - b1) + 11 * t_min * n_comb * Fraction(gamma)
                    if error > bound:
                        report["violations"].append({"type": tag, "path": path, "element": position,
                                                     "error": float(error), "bound": float(bound)})
                    if error == 0:
                        continue
                    ratio = float(error / bound)
                    if ratio > largest_ratio[0]:
                        largest_ratio = (ratio, position)
                    if c > 0:
                        companion = float(error / (Fraction(c) * eps))
                        if companion > largest_companion[0]:
                            largest_companion = (companion, position)
                    if value != 0 and abs(value) >= RELATIVE_FLOOR * Fraction(c):
                        relative = float(error / abs(value))
                        if relative > largest_relative[0]:
                            largest_relative = (relative, position)
                row["types"][tag] = {"error_over_ibar_eps": largest_companion,
                                     "error_over_bound": largest_ratio,
                                     "relative_error": largest_relative}
            report["arrays"].append(row)
            summary = "; ".join(
                f"{tag}: {row['types'][tag]['error_over_ibar_eps'][0]:.3g} eps, "
                f"{row['types'][tag]['error_over_bound'][0]:.3g} of bound, "
                f"rel {row['types'][tag]['relative_error'][0]:.3g}"
                if row["types"][tag] else f"{tag}: no run" for tag, *_ in MEASURED)
            print(f"{name} {path} ({len(exact_values)}; bounds {bound_seconds:.0f} s): {summary}", flush=True)
            print(f"    Ibar/|I|: {dict(sorted(histogram.items(), key=lambda item: decade_order(item[0])))}",
                  flush=True)
    return report


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bin-dir", type=Path, required=True, help="bin directory of a build with binary128 and mpfr")
    parser.add_argument("--work-dir", type=Path, required=True, help="scratch directory outside the repository")
    parser.add_argument("--case", action="append", help="only these cases (default: every M2 case with arrays)")
    parser.add_argument("--mpfr-bits", type=int, default=512)
    parser.add_argument("--jobs", type=int, default=1, help="worker processes for the bound data")
    parser.add_argument("--json", type=Path, help="write the full report to this file")
    options = parser.parse_args(arguments)
    options.work_dir = options.work_dir.resolve()
    if ROOT.resolve() in options.work_dir.parents or options.work_dir == ROOT.resolve():
        parser.error("the work directory must lie outside the repository")
    options.work_dir.mkdir(parents=True, exist_ok=True)
    names = [case[0] for case in CASES.CASES]
    if options.case:
        unknown = [name for name in options.case if name not in names]
        if unknown:
            parser.error(f"not a case with arrays: {', '.join(unknown)}")
        names = [name for name in names if name in options.case]
    tree = Tree(ROOT / "regressions")
    reports = []
    for name in names:
        reports.append(measure_case(tree, name, options))
    violations = [v | {"case": r["case"]} for r in reports for v in r["violations"]]
    failed = [(r["case"], tag) for r in reports for tag, run_entry in r["runs"].items()
              if run_entry["status"] != "success"]
    print(f"elements above their bound: {len(violations)}")
    for violation in violations[:50]:
        print(f"  {violation}")
    print(f"runs without a success document: {failed if failed else 'none'}")
    if options.json:
        options.json.write_text(json.dumps(reports, indent=1), encoding="utf-8")
    return 1 if violations or failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
