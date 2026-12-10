#!/usr/bin/env python3
"""Tests of the executable mahoqc-system.

Runs the executable as a separate process on input documents written by this
program and checks the output documents and the exit status against
docs/design/system.md ("The executable mahoqc-system"),
docs/design/runtime-model.md ("Executables", "Errors"), and
docs/design/input-output-schema.md ("Output document"), and the handling of
`method` and `basis` planned in docs/verification/system.md ("`method` and
`basis` in the input").

The numerical oracle is exact rational arithmetic: for two hydrogen atoms at
the integer distance 5 bohr every operation before the division is exact, so
the energy is 1/5 correctly rounded to the scalar type (docs/verification/
system.md, "Nuclear repulsion energy", case 1). The value written in the
output is read back and rounded to the precision of the type; it must give
that number. The binary64 example of docs/design/system.md must be written
exactly as the design document shows it.

Usage:
    test_mahoqc_system.py --program PATH --types binary32,binary64[,binary128][,mpfr]
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

# The precision in bits of each type; mpfr is run at MPFR_BITS.
MPFR_BITS = 320
PRECISION = {"binary32": 24, "binary64": 53, "binary128": 113, "mpfr": MPFR_BITS}
SMALLEST_NORMAL_EXPONENT = {"binary32": -126, "binary64": -1022, "binary128": -16382}
ALL_TYPES = ["binary32", "binary64", "binary128", "mpfr"]


class Checks:
    def __init__(self) -> None:
        self.count = 0
        self.failures = 0

    def check(self, name: str, condition: bool, detail: str = "") -> None:
        self.count += 1
        if not condition:
            self.failures += 1
            print(f"FAIL {name}" + (f": {detail}" if detail else ""))


def floor_log2(value: Fraction) -> int:
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    while Fraction(2) ** exponent > value:
        exponent -= 1
    while Fraction(2) ** (exponent + 1) <= value:
        exponent += 1
    return exponent


def round_to(value: Fraction, type_name: str) -> Fraction:
    """`value` rounded to nearest, ties to even, with the precision of the
    type; subnormal numbers for the IEEE types."""
    if value == 0:
        return Fraction(0)
    precision = PRECISION[type_name]
    sign = -1 if value < 0 else 1
    magnitude = abs(value)
    exponent = floor_log2(magnitude)
    if type_name in SMALLEST_NORMAL_EXPONENT:
        exponent = max(exponent, SMALLEST_NORMAL_EXPONENT[type_name])
    quantum = Fraction(2) ** (exponent - precision + 1)
    scaled = magnitude / quantum
    integer = scaled.numerator // scaled.denominator
    remainder = scaled - integer
    if remainder > Fraction(1, 2) or (remainder == Fraction(1, 2) and integer % 2 == 1):
        integer += 1
    return sign * integer * quantum


def numerics(type_name: str) -> dict:
    result = {"scalar_type": type_name}
    if type_name == "mpfr":
        result["precision_bits"] = MPFR_BITS
    return result


def document(atoms: list[tuple[str, list]], type_name: str, charge=0, multiplicity=1,
             unit="bohr", extra: dict | None = None) -> dict:
    result = {
        "schema": {"name": "mahoqc-input", "version": 1},
        "system": {
            "geometry": {
                "unit": unit,
                "atoms": [{"element": element, "position": position} for element, position in atoms],
            },
            "charge": charge,
            "multiplicity": multiplicity,
        },
        "numerics": numerics(type_name),
    }
    if extra:
        result.update(extra)
    return result


class Runner:
    def __init__(self, program: str, directory: Path) -> None:
        self.program = program
        self.directory = directory
        self.counter = 0

    def run_text(self, text: str | None, arguments: list[str] | None = None,
                 standard_input: str | None = None, environment: dict | None = None):
        """Runs the program; returns (exit status, output text, parsed output
        or None). With `text`, it is written to a new input file whose path is
        the argument."""
        if arguments is None:
            self.counter += 1
            path = self.directory / f"input-{self.counter}.json"
            path.write_text(text if text is not None else "", encoding="utf-8")
            arguments = [str(path)]
        completed = subprocess.run(
            [self.program, *arguments],
            input=standard_input,
            capture_output=True,
            text=True,
            check=False,
            env=None if environment is None else {**os.environ, **environment},
        )
        try:
            parsed = json.loads(completed.stdout, parse_float=str)
        except json.JSONDecodeError:
            parsed = None
        return completed.returncode, completed.stdout, parsed

    def run(self, input_document: dict, environment: dict | None = None):
        return self.run_text(json.dumps(input_document), environment=environment)


def energy_value(output: dict) -> Fraction:
    value = output["results"]["nuclear_repulsion_energy"]["value"]
    return Fraction(value)


def check_success_frame(checks: Checks, name: str, status: int, output, type_name: str) -> bool:
    checks.check(f"{name}: exit status 0", status == 0, f"status {status}")
    if output is None:
        checks.check(f"{name}: output is JSON", False)
        return False
    checks.check(f"{name}: member order", list(output) == [
        "schema", "status", "provenance", "input", "thresholds", "results", "warnings", "run"],
        str(list(output)))
    checks.check(f"{name}: schema", output.get("schema") == {"name": "mahoqc-output", "version": 2})
    check_data_members(checks, name, output)
    checks.check(f"{name}: status", output.get("status") == "success", str(output.get("error")))
    provenance = output.get("provenance", {})
    checks.check(f"{name}: program", provenance.get("program") == "mahoqc-system")
    scalar_type = provenance.get("scalar_type") or {}
    checks.check(f"{name}: scalar type", scalar_type.get("name") == type_name)
    checks.check(f"{name}: precision", scalar_type.get("precision_bits") == PRECISION[type_name])
    checks.check(f"{name}: blas_lapack described",
                 isinstance(provenance.get("libraries", {}).get("blas_lapack"), str))
    checks.check(f"{name}: thresholds", output.get("thresholds") == {})
    checks.check(f"{name}: warnings", output.get("warnings") == [])
    results = output.get("results", {})
    checks.check(f"{name}: results order", list(results) == [
        "nuclear_repulsion_energy", "electron_count", "alpha_electron_count", "beta_electron_count"],
        str(list(results)))
    quantity = results.get("nuclear_repulsion_energy", {})
    checks.check(f"{name}: energy unit", quantity.get("unit") == "hartree")
    # binary32 and binary64 are written as JSON numbers, the others as strings
    # (docs/design/scalar-types.md, "Output"); json.loads with parse_float=str
    # gives a string in both cases, so the raw text is examined instead.
    return status == 0 and output.get("status") == "success"


def check_data_members(checks: Checks, name: str, output: dict) -> None:
    """mahoqc-system reads no data file (mahoqc-output version 2;
    docs/design/basis.md, "Output record"): provenance.data_files is [],
    placed after constants_set and before threads, and run.data_directory is
    null, the third member of the run record."""
    provenance = output.get("provenance", {})
    keys = list(provenance)
    checks.check(f"{name}: data_files", provenance.get("data_files") == [], str(provenance.get("data_files")))
    checks.check(f"{name}: data_files placed", "data_files" in keys and keys.index("data_files") ==
                 keys.index("constants_set") + 1 and keys[keys.index("data_files") + 1] == "threads", str(keys))
    run = output.get("run", {})
    checks.check(f"{name}: run members", list(run) == ["started", "wall_time", "data_directory"], str(run))
    checks.check(f"{name}: data_directory", run.get("data_directory", "missing") is None, str(run))


def check_error(checks: Checks, name: str, status: int, output, kind: str, location,
                message: str | None = None) -> None:
    checks.check(f"{name}: exit status 1", status == 1, f"status {status}")
    if output is None:
        checks.check(f"{name}: output is JSON", False)
        return
    checks.check(f"{name}: member order", list(output) == [
        "schema", "status", "provenance", "input", "thresholds", "error", "warnings", "run"],
        str(list(output)))
    checks.check(f"{name}: status", output.get("status") == "error")
    error = output.get("error", {})
    checks.check(f"{name}: kind", error.get("kind") == kind, str(error))
    checks.check(f"{name}: location", error.get("location") == location, str(error))
    if message is not None:
        checks.check(f"{name}: message", error.get("message") == message, str(error))
    checks.check(f"{name}: program", output.get("provenance", {}).get("program") == "mahoqc-system")
    check_data_members(checks, name, output)


def test_types(checks: Checks, runner: Runner, types: list[str]) -> None:
    """Every enabled type: the energy of two atoms 5 bohr apart, correctly
    rounded; the counts of GEO-EQ-005, GEO-EQ-009, GEO-EQ-010."""
    for type_name in types:
        name = f"pair at distance 5, {type_name}"
        status, _, output = runner.run(
            document([("H", [0, 0, 0]), ("H", [3, 4, 0])], type_name, charge=1, multiplicity=2))
        if not check_success_frame(checks, name, status, output, type_name):
            continue
        expected = round_to(Fraction(1, 5), type_name)
        checks.check(f"{name}: energy", round_to(energy_value(output), type_name) == expected,
                     output["results"]["nuclear_repulsion_energy"]["value"])
        results = output["results"]
        checks.check(f"{name}: counts", (results["electron_count"], results["alpha_electron_count"],
                                         results["beta_electron_count"]) == (1, 1, 0), str(results))
        if type_name == "mpfr":
            checks.check(f"{name}: mpfr precision echoed",
                         output["input"]["numerics"].get("precision_bits") == MPFR_BITS)


def test_design_example(checks: Checks, runner: Runner) -> None:
    """The input and output of docs/design/system.md, "Input document" and
    "Output document"."""
    example = document([("H", [0, 0, 0]), ("H", [0, 0, 1.4])], "binary64")
    status, text, output = runner.run(example)
    if not check_success_frame(checks, "design example", status, output, "binary64"):
        return
    checks.check("design example: energy text",
                 '"value": 7.142857142857143e-01' in text, text)
    checks.check("design example: counts",
                 (output["results"]["electron_count"], output["results"]["alpha_electron_count"],
                  output["results"]["beta_electron_count"]) == (2, 1, 1))
    checks.check("design example: input echo", output["input"]["system"]["charge"] == 0 and
                 output["input"]["system"]["multiplicity"] == 1)
    checks.check("design example: standard output is one JSON document", text.endswith("}\n"))


def test_single_atom(checks: Checks, runner: Runner, types: list[str]) -> None:
    for type_name in types:
        status, text, output = runner.run(document([("Og", [1, 2, 3])], type_name))
        name = f"single atom, {type_name}"
        if not check_success_frame(checks, name, status, output, type_name):
            continue
        checks.check(f"{name}: energy 0", energy_value(output) == 0)
        if type_name in ("binary32", "binary64"):
            checks.check(f"{name}: written 0e+00", '"value": 0e+00' in text, text)
        checks.check(f"{name}: counts", output["results"]["electron_count"] == 118)


def test_method_and_basis(checks: Checks, runner: Runner) -> None:
    """`method` and `basis` of arbitrary content are accepted, not used, and
    echoed as given; a section that is not an object is rejected by io."""
    atoms = [("O", [0, 0, "0.1173"]), ("H", [0, "0.7572", "-0.4692"]), ("H", [0, "-0.7572", "-0.4692"])]
    plain = document(atoms, "binary64", unit="angstrom")
    # The number 2.50 is written with its trailing zero, which the echo keeps.
    method = {"name": "anything", "options": {"nested": {"deeper": [1, "@NUMBER@", "x", None, True]},
                                               "unknown_key": {}}}
    basis = {"name": "no-module-defines-this", "per_element": {"hydrogen": {"shells": []}}}
    with_sections = document(atoms, "binary64", unit="angstrom",
                             extra={"method": method, "basis": basis})
    status_plain, _, plain_output = runner.run(plain)
    status_with, text_with, with_output = runner.run_text(
        json.dumps(with_sections).replace('"@NUMBER@"', "2.50"))
    ok_plain = check_success_frame(checks, "without method and basis", status_plain, plain_output,
                                   "binary64")
    ok_with = check_success_frame(checks, "with method and basis", status_with, with_output,
                                  "binary64")
    if ok_plain and ok_with:
        checks.check("method and basis: same results",
                     plain_output["results"] == with_output["results"])
        echo = with_output["input"]
        expected_method = json.loads(json.dumps(method).replace('"@NUMBER@"', "2.50"),
                                     parse_float=str)
        checks.check("method echoed as given", echo.get("method") == expected_method,
                     str(echo.get("method")))
        checks.check("basis echoed as given", echo.get("basis") == basis, str(echo.get("basis")))
        checks.check("decimal text of the method kept", '2.50' in text_with)
        checks.check("no method without one", "method" not in plain_output["input"])
    for section in ("method", "basis"):
        status, _, output = runner.run(document(atoms, "binary64", extra={section: "text"}))
        check_error(checks, f"{section} not an object", status, output, "invalid_input", section,
                    "Expected an object, found a string")


def test_errors(checks: Checks, runner: Runner, types: list[str]) -> None:
    # An error of the system module after the input was read: the input echo,
    # the scalar type, and the thresholds are present.
    status, _, output = runner.run(document([("H", [0, 0, 0]), ("H", [0, 0, 1])], "binary64",
                                            charge=3))
    check_error(checks, "charge", status, output, "invalid_input", "system.charge",
                "The charge 3 exceeds the sum of the nuclear charges, 2; the electron count "
                "would be -1")
    if output is not None:
        checks.check("charge: input echo", isinstance(output.get("input"), dict))
        checks.check("charge: thresholds", output.get("thresholds") == {})
        checks.check("charge: scalar type known",
                     (output["provenance"].get("scalar_type") or {}).get("name") == "binary64")

    status, _, output = runner.run(document([("H", [0, 0, 0]), ("Xx", [0, 0, 1])], "binary64"))
    check_error(checks, "element", status, output, "invalid_input",
                "system.geometry.atoms[1].element",
                '"Xx" is not an element symbol; the elements with atomic numbers 1 to 118 are '
                'accepted')

    # A geometry in an XYZ file, relative to the input directory.
    molecules = runner.directory / "molecules"
    molecules.mkdir(exist_ok=True)
    (molecules / "coincident.xyz").write_text("3\n\nH 0 0 0\nHe 1 0 0\nH 0 0 0\n", encoding="utf-8")
    file_input = {
        "schema": {"name": "mahoqc-input", "version": 1},
        "system": {"geometry": {"file": "molecules/coincident.xyz"}, "charge": 0,
                   "multiplicity": 1},
        "numerics": {"scalar_type": "binary64"},
    }
    status, _, output = runner.run(file_input)
    check_error(checks, "coincident, XYZ", status, output, "invalid_input", "system.geometry.file",
                "molecules/coincident.xyz, lines 5 and 3: the atoms are at the same position in "
                "binary64; two nuclei cannot coincide")

    # Two coordinates that coincide in binary32 only.
    close = [("H", [0, 0, 1]), ("H", [0, 0, "1.00000001"])]
    status, _, output = runner.run(document(close, "binary32"))
    check_error(checks, "close, binary32", status, output, "invalid_input",
                "system.geometry.atoms[1]",
                "atoms[1] is at the same position as atoms[0] in binary32; two nuclei cannot "
                "coincide")
    status, _, output = runner.run(document(close, "binary64"))
    check_success_frame(checks, "close, binary64", status, output, "binary64")

    # The size limit of binary32 (docs/design/system.md, "Size limit of
    # binary32"): 58 atoms are accepted, 59 rejected; every other type accepts
    # 59.
    for count in (58, 59):
        chain = [("H", [index, 0, 0]) for index in range(count)]
        for type_name in types:
            status, _, output = runner.run(document(chain, type_name, multiplicity=1 + count % 2))
            name = f"{count} atoms, {type_name}"
            if type_name == "binary32" and count == 59:
                check_error(checks, name, status, output, "invalid_input", "system.geometry",
                            "The geometry has 59 atoms; binary32 accepts at most 58, the largest "
                            "number of atoms for which the a priori error bound of the nuclear "
                            "repulsion energy is at most 1/10000; use binary64 or a wider type")
            else:
                check_success_frame(checks, name, status, output, type_name)

    # A failure before the input was parsed: input, thresholds, and scalar type
    # are null.
    status, _, output = runner.run_text("{ not json")
    checks.check("malformed JSON: exit status 1", status == 1)
    if output is not None:
        checks.check("malformed JSON: error", output.get("status") == "error" and
                     output["error"]["kind"] == "invalid_input", str(output.get("error")))
        checks.check("malformed JSON: input null", output.get("input") is None)
        checks.check("malformed JSON: thresholds null", output.get("thresholds") is None)
        checks.check("malformed JSON: scalar type null",
                     output["provenance"].get("scalar_type") is None)
    else:
        checks.check("malformed JSON: output is JSON", False)

    # A file that does not exist.
    status, _, output = runner.run_text(None, [str(runner.directory / "missing.json")])
    check_error(checks, "missing input file", status, output, "io_failure", None)

    # A type that this build does not include.
    for type_name in ALL_TYPES:
        if type_name not in types:
            status, _, output = runner.run(document([("H", [0, 0, 0])], type_name, multiplicity=2))
            check_error(checks, f"{type_name} not built", status, output, "unsupported",
                        "numerics.scalar_type")

    # A wrong number of arguments: an error document as well, with the message
    # of docs/design/system.md, "The executable mahoqc-system".
    for arguments in ([], ["first.json", "second.json"]):
        status, text, output = runner.run_text(None, arguments)
        check_error(checks, f"{len(arguments)} arguments", status, output, "invalid_input", None,
                    "usage: mahoqc-system <input.json>, or mahoqc-system - to read the input "
                    "from standard input")

    # A thread count that linalg rejects is located at numerics.threads: above
    # the range of int with an OpenBLAS thread control, above 1 with a library
    # declared serial; the message is that of linalg.
    over = document([("H", [0, 0, 0]), ("H", [0, 0, 1])], "binary64")
    over["numerics"]["threads"] = 100000000000
    status, _, output = runner.run(over)
    check_error(checks, "threads out of range", status, output, "invalid_input",
                "numerics.threads")
    if output is not None:
        message = output.get("error", {}).get("message", "")
        checks.check("threads out of range: message of linalg", message.startswith("linalg: "),
                     message)


def linear_algebra_threads(output: dict):
    return output["provenance"].get("threads", {}).get("linear_algebra")


def test_threads(checks: Checks, runner: Runner, types: list[str]) -> None:
    """The thread count of numerics.threads reaches the BLAS and LAPACK library
    (docs/design/system.md, "The executable mahoqc-system"). The program runs
    with OPENBLAS_NUM_THREADS=3, which the setting overrides
    (docs/design/linear-algebra.md, "Back-end threads and identity"); the
    library may grant fewer threads than requested. The MPLAPACK types record
    one thread whatever the request."""
    environment = {"OPENBLAS_NUM_THREADS": "3"}
    pair = [("H", [0, 0, 0]), ("H", [3, 4, 0])]
    for type_name in types:
        for requested in (1, 2):
            request = document(pair, type_name, charge=1, multiplicity=2)
            request["numerics"]["threads"] = requested
            status, _, output = runner.run(request, environment)
            name = f"threads {requested}, {type_name}"
            error = (output or {}).get("error") or {}
            if requested > 1 and error.get("location") == "numerics.threads":
                # A library declared serial rejects more than one thread, for
                # every scalar type (docs/design/system.md).
                print(f"SKIP {name}: the library rejects {requested} threads "
                      f"({error.get('message')})")
                continue
            if not check_success_frame(checks, name, status, output, type_name):
                continue
            threads = linear_algebra_threads(output)
            if type_name in ("binary128", "mpfr"):
                checks.check(f"{name}: one thread", threads == 1, str(threads))
            elif threads is None:
                print(f"SKIP {name}: the library cannot report its thread count")
            elif requested == 1:
                checks.check(f"{name}: setting applied", threads == 1, str(threads))
            else:
                checks.check(f"{name}: setting applied", 1 <= threads <= requested, str(threads))


def test_standard_input(checks: Checks, runner: Runner) -> None:
    text = json.dumps(document([("H", [0, 0, 0]), ("H", [0, 0, 1.4])], "binary64"))
    status, output_text, output = runner.run_text(None, ["-"], standard_input=text)
    if check_success_frame(checks, "standard input", status, output, "binary64"):
        checks.check("standard input: energy text",
                     '"value": 7.142857142857143e-01' in output_text)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--program", required=True)
    parser.add_argument("--types", required=True)
    arguments = parser.parse_args()
    types = arguments.types.split(",")
    checks = Checks()
    with tempfile.TemporaryDirectory(prefix="mahoqc-system-app-") as directory:
        runner = Runner(arguments.program, Path(directory))
        test_types(checks, runner, types)
        test_design_example(checks, runner)
        test_single_atom(checks, runner, types)
        test_method_and_basis(checks, runner)
        test_errors(checks, runner, types)
        test_threads(checks, runner, types)
        test_standard_input(checks, runner)
    print(f"{checks.count} checks, {checks.failures} failures")
    return 0 if checks.failures == 0 and checks.count > 0 else 1


if __name__ == "__main__":
    sys.exit(main())
