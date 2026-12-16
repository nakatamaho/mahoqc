#!/usr/bin/env python3
"""Tests of the executable mahoqc-integrals.

Runs the executable as a separate process on input documents written by this
program and checks the output documents, side-car files, and exit status
against docs/design/integrals.md ("The executable mahoqc-integrals"),
docs/design/runtime-model.md ("Executables", "Errors"),
docs/design/input-output-schema.md ("Output document", "Quantities"), and
docs/design/side-car-format.md:

  - every enabled type: the analytic special case of one normalized s
    primitive of exponent xi = 0.8125 on a hydrogen nucleus
    (docs/verification/integrals.md, "Invariants"): S = 1, T = 3 xi/2,
    V = -2 sqrt(2 xi/pi), (ss|ss) = 2 sqrt(xi/pi), in both kinds, inline;
  - the document: member order, provenance, the thresholds record (for
    binary64 written exactly as the design shows), the results members, the
    basis record, the units (dimensionless for the overlap);
  - side-car files above the inline limit, binary for the IEEE types and text
    for mpfr, with their descriptions, sizes, and SHA-256, and the elements
    in the order of the design; the choice of function kinds;
  - the errors of the design ("Validation and errors") and of the basis
    module that the executable passes on, and, in binary32, one input of each
    refused kind of the range checks, which gives an error document with
    kind numerical_failure and exit status 1;
  - the data directory (docs/verification/basis.md, "Data directory and
    reading", tests of mahoqc-integrals): MAHOQC_BASIS_DATA_DIR set to the
    fixture directory and to a copy of it, unset (the data directory of the
    build tree, next to the executable), set to a missing directory, to a
    copy with a hash mismatch, and to a path with a byte that is not valid
    UTF-8; provenance.data_files and run.data_directory in success and error
    documents. The expected SHA-256 is computed with hashlib;
  - with --heavy-atom-case, the input of the binary32 refusal of a
    heavy-atom basis set (docs/verification/integrals.md, "Regression cases
    and samples"): refused in binary32 at prefactor cofactor, a success in
    binary64.

Every run has MAHOQC_BASIS_DATA_DIR removed from its environment unless the
test sets it.

The tolerance of the analytic values is relative (for s functions the
absolute companion is the value itself, docs/design/integrals.md,
"Precision"): (2 n_rnd + c_F + n_in) eps_p with n_rnd <= 50 for these
integrals (the bound evaluator gives r <= 46, file
modules/integrals/tests/data/integrals-contracted-references.txt, basis "H"),
c_F <= 1040 (docs/design/integrals.md, "Boys function", table), and n_in <= 40
for exp and the normalization (docs/design/basis.md, "Precision"), plus 5
eps_p for the closed forms evaluated here at 50 digits and rounded: in all
2^11 eps_p.

Usage:
    test_mahoqc_integrals.py --program PATH --types binary32,binary64[,binary128][,mpfr]
        --fixture-data DIR --build-data-directory DIR [--heavy-atom-case INPUT]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import struct
import subprocess
import sys
import tempfile
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

MPFR_BITS = 256
PRECISION = {"binary32": 24, "binary64": 53, "binary128": 113, "mpfr": MPFR_BITS}
ALL_TYPES = ["binary32", "binary64", "binary128", "mpfr"]
PROGRAM = "mahoqc-integrals"
XI = "0.8125"

getcontext().prec = 120


def _pi() -> Decimal:
    """pi by Machin's formula, 16 arctan(1/5) - 4 arctan(1/239), at the
    context precision plus guard digits."""
    getcontext().prec += 10

    def arctan_inverse(x: int) -> Decimal:
        total, term, k = Decimal(0), Decimal(1) / x, 0
        while term != 0:
            total += term / (2 * k + 1) * (-1) ** k
            term /= x * x
            k += 1
            if k > 1000:
                break
        return total

    value = 16 * arctan_inverse(5) - 4 * arctan_inverse(239)
    getcontext().prec -= 10
    return +value


PI = _pi()


def rounds_to(text: str, exact: Fraction, type_name: str) -> bool:
    """Whether the decimal text reads back as `exact` (a normal number of the
    type): it is within half a unit in the last place of it."""
    value = Fraction(Decimal(text))
    return abs(value - exact) <= exact * Fraction(1, 2 ** PRECISION[type_name])


class Checks:
    def __init__(self) -> None:
        self.count = 0
        self.failures = 0

    def check(self, name: str, condition: bool, detail: str = "") -> None:
        self.count += 1
        if not condition:
            self.failures += 1
            print(f"FAIL {name}" + (f": {detail}" if detail else ""))


def numerics(type_name: str) -> dict:
    result = {"scalar_type": type_name}
    if type_name == "mpfr":
        result["precision_bits"] = MPFR_BITS
    return result


def document(atoms, type_name: str, shells=None, functions=None, name=None, extra=None,
             multiplicity=None) -> dict:
    electrons = sum({"H": 1, "He": 2, "Li": 3, "O": 8}[element] for element, _ in atoms)
    basis = {}
    if name is not None:
        basis["name"] = name
    if shells is not None:
        basis["shells"] = shells
    if functions is not None:
        basis["functions"] = functions
    result = {
        "schema": {"name": "mahoqc-input", "version": 2},
        "system": {
            "geometry": {"unit": "bohr",
                         "atoms": [{"element": e, "position": p} for e, p in atoms]},
            "charge": 0,
            "multiplicity": multiplicity if multiplicity is not None else 1 + electrons % 2,
        },
        "basis": basis,
        "numerics": numerics(type_name),
    }
    if extra:
        result.update(extra)
    return result


def shell(atom: int, l: int, exponents, coefficients) -> dict:
    return {"atom": atom, "angular_momentum": l, "exponents": exponents,
            "coefficients": coefficients}


class Runner:
    def __init__(self, program: str, directory: Path) -> None:
        self.program = program
        self.directory = directory
        self.counter = 0

    def run_text(self, text, arguments=None, standard_input=None, data_directory=None):
        """Runs the program with MAHOQC_BASIS_DATA_DIR removed from the
        environment, or set to `data_directory` (str or bytes) when given."""
        if arguments is None:
            self.counter += 1
            path = self.directory / f"input-{self.counter}.json"
            path.write_text(text if text is not None else "", encoding="utf-8")
            arguments = [str(path)]
        environment = os.environb.copy()
        environment.pop(b"MAHOQC_BASIS_DATA_DIR", None)
        if data_directory is not None:
            environment[b"MAHOQC_BASIS_DATA_DIR"] = os.fsencode(data_directory)
        completed = subprocess.run([self.program, *arguments], input=standard_input,
                                   capture_output=True, text=True, check=False, env=environment)
        try:
            parsed = json.loads(completed.stdout, parse_float=str)
        except json.JSONDecodeError:
            parsed = None
        return completed.returncode, completed.stdout, parsed

    def run(self, input_document: dict, data_directory=None):
        return self.run_text(json.dumps(input_document), data_directory=data_directory)


def check_success(checks: Checks, name: str, status: int, output, type_name: str) -> bool:
    checks.check(f"{name}: exit status 0", status == 0, f"status {status}")
    if output is None:
        checks.check(f"{name}: output is JSON", False)
        return False
    checks.check(f"{name}: status", output.get("status") == "success", str(output.get("error")))
    if output.get("status") != "success":
        return False
    checks.check(f"{name}: member order", list(output) == [
        "schema", "status", "provenance", "input", "thresholds", "results", "warnings", "run"],
        str(list(output)))
    provenance = output.get("provenance", {})
    checks.check(f"{name}: program", provenance.get("program") == PROGRAM)
    checks.check(f"{name}: scalar type", (provenance.get("scalar_type") or {}).get("name") == type_name)
    checks.check(f"{name}: warnings", output.get("warnings") == [])
    thresholds = output.get("thresholds", {})
    checks.check(f"{name}: thresholds members", list(thresholds) == [
        "boys_asymptotic_minimum_argument", "boys_series_relative_tolerance",
        "range_minimum_magnitude", "range_cofactor_limit"], str(thresholds))
    p = PRECISION[type_name]
    w_p = -(-((p + 3) * 6932 + 14300) // 20000)
    checks.check(f"{name}: w_p", thresholds.get("boys_asymptotic_minimum_argument") == w_p,
                 str(thresholds))
    checks.check(f"{name}: series tolerance",
                 rounds_to(str(thresholds.get("boys_series_relative_tolerance", "0")),
                           Fraction(1, 2 ** (p + 1)), type_name), str(thresholds))
    checks.check(f"{name}: cofactor limit",
                 rounds_to(str(thresholds.get("range_cofactor_limit", "0")), Fraction(2 ** p),
                           type_name), str(thresholds))
    return True


def check_error(checks: Checks, name: str, status: int, output, kind: str, location,
                message: str | None = None, prefix: str | None = None) -> None:
    checks.check(f"{name}: exit status 1", status == 1, f"status {status}")
    if output is None:
        checks.check(f"{name}: output is JSON", False)
        return
    checks.check(f"{name}: status", output.get("status") == "error")
    checks.check(f"{name}: program", output.get("provenance", {}).get("program") == PROGRAM)
    error = output.get("error", {})
    checks.check(f"{name}: kind", error.get("kind") == kind, str(error))
    checks.check(f"{name}: location", error.get("location") == location, str(error))
    if message is not None:
        checks.check(f"{name}: message", error.get("message") == message, str(error))
    if prefix is not None:
        checks.check(f"{name}: message", str(error.get("message", "")).startswith(prefix), str(error))


def value_of(element) -> Decimal:
    return Decimal(str(element))


def within(value: Decimal, expected: Decimal, type_name: str) -> bool:
    eps = Decimal(2) ** -PRECISION[type_name]
    return abs(value - expected) <= Decimal(2) ** 11 * eps * abs(expected)


def test_analytic(checks: Checks, runner: Runner, types) -> None:
    xi = Decimal(XI)
    expected = {
        "overlap": Decimal(1),
        "kinetic_energy": 3 * xi / 2,
        "nuclear_attraction": -2 * (2 * xi / PI).sqrt(),
        "electron_repulsion": 2 * (xi / PI).sqrt(),
    }
    units = {"overlap": "dimensionless", "kinetic_energy": "hartree",
             "nuclear_attraction": "hartree", "electron_repulsion": "hartree"}
    for type_name in types:
        name = f"one s primitive, {type_name}"
        status, _, output = runner.run(document([("H", ["0", "0", "0"])], type_name,
                                                shells=[shell(0, 0, [XI], ["1"])]))
        if not check_success(checks, name, status, output, type_name):
            continue
        results = output["results"]
        checks.check(f"{name}: results order", list(results) == ["basis", "cartesian", "spherical"],
                     str(list(results)))
        basis = results["basis"]
        checks.check(f"{name}: basis record", basis == {
            "name": None, "data": None, "function_kinds": ["cartesian", "spherical"],
            "cartesian_function_count": 1, "spherical_function_count": 1,
            "shells": [{"atom": 0, "angular_momentum": 0, "primitive_count": 1,
                        "function_type": None, "first_cartesian_function": 0,
                        "first_spherical_function": 0}]}, str(basis))
        for kind in ("cartesian", "spherical"):
            arrays = results[kind]
            checks.check(f"{name}, {kind}: arrays", list(arrays) == list(expected), str(list(arrays)))
            for array, value in expected.items():
                quantity = arrays[array]
                shape = [1, 1, 1, 1] if array == "electron_repulsion" else [1, 1]
                checks.check(f"{name}, {kind}, {array}: inline", quantity.get("shape") == shape and
                             "values" in quantity, str(quantity))
                checks.check(f"{name}, {kind}, {array}: unit", quantity.get("unit") == units[array])
                if "values" in quantity:
                    computed = value_of(quantity["values"][0])
                    checks.check(f"{name}, {kind}, {array}: value", within(computed, value, type_name),
                                 f"{computed} and {value}")


def test_thresholds_text(checks: Checks, runner: Runner) -> None:
    """The binary64 record exactly as docs/design/integrals.md shows it."""
    status, text, output = runner.run(document([("H", ["0", "0", "0"])], "binary64",
                                               shells=[shell(0, 0, [XI], ["1"])]))
    if check_success(checks, "thresholds text", status, output, "binary64"):
        for line in ('"boys_asymptotic_minimum_argument": 21',
                     '"boys_series_relative_tolerance": 5.551115123125783e-17',
                     '"range_minimum_magnitude": 2.2250738585072014e-308',
                     '"range_cofactor_limit": 9.007199254740992e+15'):
            checks.check(f"thresholds text: {line}", line in text)


WATER = [("O", ["0", "0", "0.25"]), ("H", ["0", "1.4375", "-0.875"]),
         ("H", ["0", "-1.4375", "-0.875"])]
WATER_SHELLS = [shell(0, 0, ["3.25", "0.8125", "0.203125"], ["0.375", "-0.25", "0.6875"]),
                shell(0, 1, ["1.375", "0.34375"], ["0.5625", "0.4375"]),
                shell(0, 2, ["0.8125"], ["1"]),
                shell(1, 0, ["1.375", "0.34375"], ["0.5625", "0.4375"]),
                shell(1, 1, ["0.8125"], ["1"]),
                shell(2, 0, ["1.375", "0.34375"], ["0.5625", "0.4375"])]
K = {"cartesian": 15, "spherical": 14}
ELEMENT_SIZE = {"binary32": 4, "binary64": 8, "binary128": 16}


def read_side_car(checks: Checks, name: str, directory: Path, description: dict, type_name: str,
                  shape) -> list | None:
    path = directory / description.get("file", "")
    checks.check(f"{name}: file exists", path.is_file(), str(path))
    if not path.is_file():
        return None
    data = path.read_bytes()
    checks.check(f"{name}: sha256", hashlib.sha256(data).hexdigest() == description.get("sha256"))
    checks.check(f"{name}: shape", description.get("shape") == shape, str(description.get("shape")))
    checks.check(f"{name}: element type", description.get("element_type") == type_name)
    checks.check(f"{name}: symmetry", description.get("symmetry") == "none")
    count = 1
    for n in shape:
        count *= n
    if type_name == "mpfr":
        checks.check(f"{name}: description members", list(description) == [
            "unit", "shape", "file", "element_type", "precision_bits", "complex", "symmetry",
            "sha256"], str(list(description)))
        lines = data.decode("ascii").splitlines()
        checks.check(f"{name}: element count", len(lines) == count)
        return [Decimal(line) for line in lines]
    checks.check(f"{name}: description members", list(description) == [
        "unit", "shape", "file", "element_type", "complex", "byte_order", "symmetry", "sha256"],
        str(list(description)))
    size = ELEMENT_SIZE[type_name]
    checks.check(f"{name}: file size", len(data) == count * size, str(len(data)))
    if type_name == "binary32":
        return list(struct.unpack(f"<{count}f", data))
    if type_name == "binary64":
        return list(struct.unpack(f"<{count}d", data))
    # binary128: compare the encodings (bytes) for the symmetry checks.
    return [data[k * size:(k + 1) * size] for k in range(count)]


def test_side_cars(checks: Checks, runner: Runner, types) -> None:
    for type_name in types:
        name = f"water side-car, {type_name}"
        output_directory = runner.directory / f"out-{type_name}"
        output_directory.mkdir(exist_ok=True)
        extra = {"output": {"directory": f"out-{type_name}", "prefix": "water", "inline_limit": 200}}
        status, _, output = runner.run(document(WATER, type_name, shells=WATER_SHELLS, extra=extra))
        if not check_success(checks, name, status, output, type_name):
            continue
        basis = output["results"]["basis"]
        checks.check(f"{name}: counts", basis["cartesian_function_count"] == 15 and
                     basis["spherical_function_count"] == 14)
        checks.check(f"{name}: shell offsets",
                     [s["first_cartesian_function"] for s in basis["shells"]] == [0, 1, 4, 10, 11, 14]
                     and [s["first_spherical_function"] for s in basis["shells"]] == [0, 1, 4, 9, 10, 13])
        checks.check(f"{name}: primitive counts",
                     [s["primitive_count"] for s in basis["shells"]] == [3, 2, 1, 2, 1, 2])
        for kind in ("cartesian", "spherical"):
            k = K[kind]
            arrays = output["results"][kind]
            for array in ("overlap", "kinetic_energy", "nuclear_attraction"):
                quantity = arrays[array]
                # 15^2 = 225 and 14^2 = 196 elements, limit 200.
                inline = k * k <= 200
                checks.check(f"{name}, {kind} {array}: inline or file", ("values" in quantity) == inline)
                if not inline:
                    checks.check(f"{name}, {kind} {array}: file name",
                                 quantity.get("file") == f"water.{kind}_{array}." +
                                 ("txt" if type_name == "mpfr" else "bin"), str(quantity.get("file")))
                    values = read_side_car(checks, f"{name}, {kind} {array}", output_directory, quantity,
                                           type_name, [k, k])
                else:
                    values = quantity["values"]
                if values is not None and array == "overlap":
                    symmetric = all(values[a + k * b] == values[b + k * a]
                                    for a in range(k) for b in range(k))
                    checks.check(f"{name}, {kind}: overlap symmetric", symmetric)
                    if type_name in ("binary32", "binary64", "mpfr"):
                        diagonal = all(within(Decimal(str(values[a + k * a])), Decimal(1), type_name)
                                       for a in range(k))
                        checks.check(f"{name}, {kind}: unit diagonal", diagonal)
            quantity = arrays["electron_repulsion"]
            checks.check(f"{name}, {kind}: repulsion file", quantity.get("file") ==
                         f"water.{kind}_electron_repulsion." + ("txt" if type_name == "mpfr" else "bin"))
            checks.check(f"{name}, {kind}: repulsion unit", quantity.get("unit") == "hartree")
            values = read_side_car(checks, f"{name}, {kind} repulsion", output_directory, quantity,
                                   type_name, [k, k, k, k])
            if values is not None:
                def at(a, b, c, d):
                    return values[a + k * (b + k * (c + k * d))]
                symmetric = all(at(a, b, c, d) == at(b, a, c, d) == at(c, d, a, b) == at(a, b, d, c)
                                for a in range(k) for b in range(k) for c in range(0, k, 3)
                                for d in range(0, k, 2))
                checks.check(f"{name}, {kind}: repulsion symmetric", symmetric)


def test_function_kinds(checks: Checks, runner: Runner) -> None:
    for functions, members in (("cartesian", ["basis", "cartesian"]),
                               ("spherical", ["basis", "spherical"]),
                               ("both", ["basis", "cartesian", "spherical"])):
        name = f"functions {functions}"
        status, _, output = runner.run(document([("H", ["0", "0", "0"]), ("H", ["0", "0", "1.5"])],
                                                "binary64", functions=functions,
                                                shells=[shell(0, 2, ["0.75"], ["1"]),
                                                        shell(1, 0, [XI], ["1"])]))
        if not check_success(checks, name, status, output, "binary64"):
            continue
        checks.check(f"{name}: members", list(output["results"]) == members,
                     str(list(output["results"])))
        kinds = [m for m in members if m != "basis"]
        checks.check(f"{name}: function kinds", output["results"]["basis"]["function_kinds"] == kinds)
        checks.check(f"{name}: basis echoed", output["input"]["basis"]["functions"] == functions)

    for label, basis in (("named", {"name": "sto-3g"}),
                         ("inline", {"shells": [shell(0, 0, ["0.81250"], [1])]})):
        request = document([("H", [0, "0.00", 0])], "binary64", **basis)
        request["output"] = {"prefix": label, "inline_limit": 0}
        expected = {**basis, "functions": "both"}
        snapshots = []
        for selection in (basis, expected):
            request["basis"] = selection
            status, _, output = runner.run(request)
            if not check_success(checks, label, status, output, "binary64"):
                continue
            checks.check(f"{label}: defaulted basis echo",
                         json.dumps(output["input"]["basis"]) == json.dumps(expected))
            files = {p.name: p.read_bytes() for p in runner.directory.glob(f"{label}.*.bin")}
            checks.check(f"{label}: both sets published", len(files) == 8)
            snapshots.append((without_run(output), files))
            for filename in files:
                (runner.directory / filename).unlink()
        checks.check(f"{label}: omitted equals explicit both",
                     len(snapshots) == 2 and snapshots[0] == snapshots[1])


def test_errors(checks: Checks, runner: Runner, types) -> None:
    atoms = [("H", ["0", "0", "0"])]
    one = [shell(0, 0, [XI], ["1"])]
    request = document(atoms, "binary64", shells=one)
    del request["basis"]
    status, _, output = runner.run(request)
    check_error(checks, "basis missing", status, output, "invalid_input", "basis",
                'mahoqc-integrals requires a "basis" section')
    request = document(atoms, "binary64", shells=one)
    request["numerics"]["thresholds"] = {"boys_series_relative_tolerance": 1e-10}
    status, _, output = runner.run(request)
    check_error(checks, "input thresholds", status, output, "invalid_input", "numerics.thresholds",
                "mahoqc-integrals defines no input thresholds")
    request = document(atoms, "binary64", shells=one)
    request["numerics"]["thresholds"] = {}
    status, _, output = runner.run(request)
    check_success(checks, "empty thresholds", status, output, "binary64")
    # Errors of the basis module, passed on (the unknown name: test_data_directory).
    status, _, output = runner.run(document(atoms, "binary64", shells=[shell(0, 7, ["1"], ["1"])]))
    check_error(checks, "l = 7", status, output, "unsupported", "basis.shells[0].angular_momentum",
                "Angular momentum 7 is not supported; the largest supported is 6")
    # An error of the system module comes before the basis.
    request = document(atoms, "binary64", shells=one, multiplicity=1)
    status, _, output = runner.run(request)
    check_error(checks, "system error", status, output, "invalid_input", "system.multiplicity")
    # A wrong number of arguments.
    for arguments in ([], ["a.json", "b.json"]):
        status, _, output = runner.run_text(None, arguments)
        check_error(checks, f"{len(arguments)} arguments", status, output, "invalid_input", None,
                    "usage: mahoqc-integrals <input.json>, or mahoqc-integrals - to read the input "
                    "from standard input")
    # Standard input without a prefix: side-car files cannot be named.
    text = json.dumps(document(WATER, "binary64", shells=WATER_SHELLS))
    status, _, output = runner.run_text(None, ["-"], standard_input=text)
    check_error(checks, "standard input, side-car without prefix", status, output, "invalid_input",
                "output.prefix")
    checks.check("no success default on publication error",
                 output["input"]["basis"] == json.loads(text)["basis"])
    # A type that this build does not include.
    for type_name in ALL_TYPES:
        if type_name not in types:
            status, _, output = runner.run(document(atoms, type_name, shells=one))
            check_error(checks, f"{type_name} not built", status, output, "unsupported",
                        "numerics.scalar_type")


def test_range_refusals(checks: Checks, runner: Runner) -> None:
    """One input of each refused kind of docs/verification/integrals.md,
    "Range checks", in binary32: an error document, numerical_failure, exit
    status 1, located at the first shell of the refused block."""
    origin = ["0", "0", "0"]
    cases = [
        # Boys values below t_min: l = 6 and s functions with exponent 100 on
        # two nuclei 10 bohr apart; the nuclear attraction of the first block.
        ("Boys function", [("H", origin), ("H", ["6", "8", "0"])],
         [shell(0, 6, ["100"], ["1"]), shell(1, 0, ["100"], ["1"])],
         ("basis.shells[0]", "The integrals of shells 0, 0 leave the range of binary32 at Boys "
                             "function; use a wider type")),
        # Overflow of the powers: one l = 6 shell of exponent 100; the
        # repulsion (L = 24, vartheta = 100).
        ("power of 2 varpi", [("H", origin)], [shell(0, 6, ["100"], ["1"])],
         ("basis.shells[0]", "The integrals of shells 0, 0, 0, 0 leave the range of binary32 at "
                             "power of 2 varpi; use a wider type")),
        # Underflow of the expansion coefficients: l = 6 shells with exponent
        # 1000 (E~^{66}_{12} = 4000^-12).
        ("Hermite coefficient", [("H", ["0.125", "-0.25", "0.375"]), ("H", ["0.75", "-1.125", "1.34375"])],
         [shell(0, 6, ["1000"], ["1"]), shell(1, 6, ["1000"], ["1"])],
         ("basis.shells[0]", "The integrals of shells 0, 0 leave the range of binary32 at Hermite "
                             "coefficient; use a wider type")),
        # A prefactor below t_min with a cofactor above 2^24.
        ("prefactor cofactor", [("H", origin), ("H", ["1.25", "1.5", "0.5625"])],
         [shell(0, 6, ["100"], ["1"]), shell(1, 6, ["100"], ["1"])],
         ("basis.shells[1]", "The integrals of shells 1, 0 leave the range of binary32 at prefactor "
                             "cofactor; use a wider type")),
        # A Boys argument that overflows.
        ("Boys argument", [("H", origin), ("H", ["2e10", "0", "0"])],
         [shell(0, 0, ["1e18"], ["1"]), shell(1, 0, ["1e18"], ["1"])],
         ("basis.shells[0]", "The integrals of shells 0, 0 leave the range of binary32 at Boys "
                             "argument; use a wider type")),
    ]
    for label, atoms, shells, (location, message) in cases:
        name = f"binary32 refusal ({label})"
        status, _, output = runner.run(document(atoms, "binary32", shells=shells, functions="spherical"))
        check_error(checks, name, status, output, "numerical_failure", location, message)


def without_run(output: dict) -> dict:
    return {key: value for key, value in output.items() if key != "run"}


def test_data_directory(checks: Checks, runner: Runner, types, fixture: Path, build_data: Path) -> None:
    """docs/verification/basis.md, "Data directory and reading", the tests of
    mahoqc-integrals."""
    water = [("O", ["0", "0", "0"]), ("H", ["0", "1.4", "1.1"]), ("H", ["0", "-1.4", "1.1"])]
    expected_sha = hashlib.sha256((fixture / "test-set.json").read_bytes()).hexdigest()
    entry = {"kind": "basis_set", "name": "test-set", "file": "test-set.json", "sha256": expected_sha,
             "bse_name": "Test-Set", "bse_version": "1"}
    scratch = runner.directory
    copy = scratch / "second-copy"
    shutil.copytree(fixture, copy)
    for type_name in ("binary32", "binary64"):
        name = f"fixture data, {type_name}"
        # One input file for both runs, so that the echoed output prefix agrees.
        input_path = scratch / f"fixture-{type_name}.json"
        input_path.write_text(json.dumps(document(water, type_name, name="TEST-set")), encoding="utf-8")
        status, _, output = runner.run_text(None, [str(input_path)], data_directory=str(fixture))
        if check_success(checks, name, status, output, type_name):
            checks.check(f"{name}: data_files", output["provenance"].get("data_files") == [entry],
                         str(output["provenance"].get("data_files")))
            checks.check(f"{name}: data_directory", output["run"].get("data_directory") ==
                         {"path": str(fixture), "source": "environment"}, str(output["run"]))
            checks.check(f"{name}: results.basis.data", output["results"]["basis"]["data"] ==
                         {"bse_name": "Test-Set", "bse_version": "1", "sha256": expected_sha})
            # The same data in another directory: identical outside the run record.
            again_status, _, again = runner.run_text(None, [str(input_path)], data_directory=str(copy))
            checks.check(f"{name}: second directory", again_status == 0 and again is not None
                         and without_run(again) == without_run(output)
                         and again["run"]["data_directory"] == {"path": str(copy), "source": "environment"})
    # Unset: the data directory of the build tree, next to the executable.
    status, _, output = runner.run(document(water, "binary64", name="no-such-set"))
    check_error(checks, "variable unset", status, output, "invalid_input", "basis.name")
    if output is not None:
        directory = output.get("run", {}).get("data_directory") or {}
        checks.check("variable unset: source executable", directory.get("source") == "executable", str(directory))
        checks.check("variable unset: the build-tree directory",
                     os.path.realpath(str(directory.get("path"))) == os.path.realpath(build_data), str(directory))
        index = json.loads((build_data / "index.json").read_text(encoding="utf-8"))
        available = ", ".join(index) if index else "none"
        checks.check("variable unset: names listed", output.get("error", {}).get("message") ==
                     f'"no-such-set" is not a basis set of the data directory {directory.get("path")}; '
                     f"available: {available}", str(output.get("error")))
        checks.check("variable unset: data_files", output["provenance"].get("data_files") == [])
    # Inline shells with the variable set to a missing directory: not looked for.
    missing = scratch / "missing"
    status, _, output = runner.run(document([("H", ["0", "0", "0"])], "binary64",
                                            shells=[shell(0, 0, [XI], ["1"])]), data_directory=str(missing))
    if check_success(checks, "inline shells, missing directory", status, output, "binary64"):
        checks.check("inline shells: data_files", output["provenance"].get("data_files") == [])
        checks.check("inline shells: data_directory", output["run"].get("data_directory", 0) is None)
    # Variable set to a missing directory with a name.
    status, _, output = runner.run(document(water, "binary64", name="test-set"), data_directory=str(missing))
    check_error(checks, "missing directory", status, output, "io_failure", "basis.name",
                f"The basis-set data directory {missing} (from MAHOQC_BASIS_DATA_DIR) does not exist or is not "
                f"a directory")
    if output is not None:
        checks.check("missing directory: data_directory", output["run"].get("data_directory") ==
                     {"path": str(missing), "source": "environment"})
        checks.check("missing directory: data_files", output["provenance"].get("data_files") == [])
    # Hash mismatch.
    mismatch = scratch / "mismatch"
    shutil.copytree(fixture, mismatch)
    data = (mismatch / "test-set.json").read_bytes().replace(b'"3.375"', b'"3.376"', 1)
    (mismatch / "test-set.json").write_bytes(data)
    status, _, output = runner.run(document(water, "binary64", name="test-set"), data_directory=str(mismatch))
    check_error(checks, "hash mismatch", status, output, "invalid_input", "basis.name",
                f"The basis-set file {mismatch}/test-set.json does not match its provenance record: its SHA-256 "
                f"is {hashlib.sha256(data).hexdigest()}, the record states {expected_sha}")
    if output is not None:
        checks.check("hash mismatch: data_files", output["provenance"].get("data_files") == [])
        checks.check("hash mismatch: data_directory", output["run"].get("data_directory") ==
                     {"path": str(mismatch), "source": "environment"})
    # Element without functions in a verified file: the file is listed.
    status, _, output = runner.run(document([("H", ["0", "0", "0"]), ("Li", ["0", "0", "3"])], "binary64",
                                            name="test-set"), data_directory=str(fixture))
    check_error(checks, "element without functions", status, output, "invalid_input", "basis.name",
                'The basis set "test-set" has no functions for Li (atoms[1])')
    if output is not None:
        checks.check("element without functions: data_files", output["provenance"].get("data_files") == [entry])
    # Input that is not valid JSON: neither member filled.
    status, _, output = runner.run_text("{", data_directory=str(fixture))
    check_error(checks, "invalid JSON", status, output, "invalid_input", "line 1, column 2")
    if output is not None:
        checks.check("invalid JSON: data_files", output["provenance"].get("data_files") == [])
        checks.check("invalid JSON: data_directory", output["run"].get("data_directory", 0) is None)
    # A path with a byte that is not valid UTF-8: written with U+FFFD.
    odd = os.fsencode(str(scratch)) + b"/data-\xff"
    os.makedirs(odd)
    for item in fixture.iterdir():
        shutil.copy(item, os.fsdecode(odd + b"/" + os.fsencode(item.name)))
    status, text, output = runner.run(document(water, "binary64", name="test-set"), data_directory=odd)
    if check_success(checks, "non-UTF-8 path", status, output, "binary64"):
        checks.check("non-UTF-8 path: replacement character",
                     output["run"]["data_directory"]["path"] == str(scratch) + "/data-\ufffd",
                     str(output["run"]["data_directory"]))


def test_heavy_atom_case(checks: Checks, runner: Runner, path: Path, types: list[str]) -> None:
    """The input of the binary32 refusal of a heavy-atom basis set
    (docs/verification/integrals.md, "Regression cases and samples"; owner
    decision of 2026-12-10, option 1): binary32 refuses with
    numerical_failure at prefactor cofactor; binary64 succeeds. The input
    names its geometry by a relative path, so it is run from a copy next to
    a copy of the geometry."""
    request = json.loads(path.read_text(encoding="utf-8"))
    geometry = request["system"]["geometry"]
    if "file" in geometry:
        source = (path.parent / geometry["file"]).resolve()
        target = runner.directory / "heavy-atom" / source.name
        target.parent.mkdir(exist_ok=True)
        shutil.copy(source, target)
        geometry["file"] = source.name
        base = target.parent
    else:
        base = runner.directory
    for type_name in types:
        request["numerics"] = numerics(type_name)
        input_path = base / f"heavy-atom-{type_name}.json"
        input_path.write_text(json.dumps(request), encoding="utf-8")
        status, _, output = runner.run_text(None, [str(input_path)])
        name = f"heavy-atom basis set, {type_name}"
        if type_name == "binary32":
            check_error(checks, name, status, output, "numerical_failure", "basis.name",
                        "The integrals of shells 10, 2 leave the range of binary32 at prefactor cofactor; use a "
                        "wider type")
            checks.check(f"{name}: data_files", len((output or {}).get("provenance", {}).get("data_files", [])) == 1)
        else:
            check_success(checks, name, status, output, type_name)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--program", required=True)
    parser.add_argument("--types", required=True)
    parser.add_argument("--fixture-data", required=True, type=Path)
    parser.add_argument("--build-data-directory", required=True, type=Path)
    parser.add_argument("--heavy-atom-case", type=Path)
    parser.add_argument("--heavy-atom-types", default="binary32",
                        help="the types of the heavy-atom case (binary32: the refusal; binary64: the success, "
                             "a long check)")
    parser.add_argument("--only-heavy-atom-case", action="store_true",
                        help="run only the heavy-atom case")
    arguments = parser.parse_args()
    types = arguments.types.split(",")
    checks = Checks()
    with tempfile.TemporaryDirectory(prefix="mahoqc-integrals-app-") as directory:
        runner = Runner(arguments.program, Path(directory))
        if not arguments.only_heavy_atom_case:
            test_analytic(checks, runner, types)
            test_thresholds_text(checks, runner)
            test_side_cars(checks, runner, types)
            test_function_kinds(checks, runner)
            test_errors(checks, runner, types)
            test_range_refusals(checks, runner)
            test_data_directory(checks, runner, types, arguments.fixture_data.resolve(),
                                arguments.build_data_directory)
        if arguments.heavy_atom_case is not None:
            test_heavy_atom_case(checks, runner, arguments.heavy_atom_case,
                                 arguments.heavy_atom_types.split(","))
    print(f"{checks.count} checks, {checks.failures} failures")
    return 0 if checks.failures == 0 and checks.count > 0 else 1


if __name__ == "__main__":
    sys.exit(main())
