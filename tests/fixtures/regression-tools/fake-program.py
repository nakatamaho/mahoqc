#!/usr/bin/env python3
"""A stand-in for a MahoQC executable, used only by tests/test_regression_tools.py.

It is invoked as `fake-program.py <input.json>`, like mahoqc-<module>
(docs/design/runtime-model.md, "Executables"), and writes an output document
in the form of modules/io (output.hpp; docs/design/input-output-schema.md,
"Output document") to standard output. It computes nothing: its results are
read from the `method` section of the input, which io passes through as given:

  "method": {
    "name": "fake",
    "results": {
      "<scalar type name>": {
        "total_energy": "<decimal>",
        "orbital_energies": ["<decimal>", ...],
        "amplitude": ["<real>", "<imaginary>"]
      }
    },
    "fail": true,           (optional: write an error document, exit 1)
    "errors": {             (optional: for these scalar type names, write
      "<scalar type name>": an error document with this kind, message, and
        {"kind": "...",     location, exit 1; the status of an expected
         "message": "...",  error of docs/design/regression-harness.md,
         "location": ...,   "Expected errors"; "exit_status", optional,
         "exit_status": 0}  replaces the exit status 1)
    },
    "exit_status": 3        (optional: write a success document, then exit
                             with this status)
  }

An array with more elements than output.inline_limit is written to a side-car
file. Binary encodings are made exactly and only for values the format
represents exactly; the fixtures use such values. The thread count recorded in
the provenance is that of OPENBLAS_NUM_THREADS, or 8 when it is not set, so a
test can see whether the harness set it.

The echo of the input follows docs/design/input-output-schema.md, "Output
document": defaults filled in, and the referenced XYZ file echoed as an inline
geometry in angstrom with the decimal text of the file.
"""

import hashlib
import json
import os
import sys
from fractions import Fraction
from pathlib import Path

FORMATS = {"binary32": (24, 8, 4), "binary64": (53, 11, 8), "binary128": (113, 15, 16)}


def encode(text: str, name: str) -> bytes:
    """The little-endian interchange encoding of an exactly representable value."""
    precision, exponent_bits, size = FORMATS[name]
    value = Fraction(text)
    sign = 1 if value < 0 or text.startswith("-") else 0
    value = abs(value)
    bias = (1 << (exponent_bits - 1)) - 1
    if value == 0:
        bits = 0
    else:
        exponent = value.numerator.bit_length() - value.denominator.bit_length()
        while Fraction(2) ** exponent > value:
            exponent -= 1
        while Fraction(2) ** (exponent + 1) <= value:
            exponent += 1
        if exponent < 1 - bias:
            raise SystemExit("fake-program: subnormal values are not supported")
        significand = value / Fraction(2) ** exponent * (1 << (precision - 1))
        if significand.denominator != 1:
            raise SystemExit(f"fake-program: {text} is not exactly representable in {name}")
        bits = ((exponent + bias) << (precision - 1)) | (significand.numerator - (1 << (precision - 1)))
    bits |= sign << (size * 8 - 1)
    return bits.to_bytes(size, "little")


def main() -> int:
    input_path = Path(sys.argv[1])
    document = json.loads(input_path.read_text(encoding="utf-8"), parse_float=Number, parse_int=Number)
    numerics = document["numerics"]
    name = numerics["scalar_type"]
    bits = int(numerics["precision_bits"].text) if "precision_bits" in numerics else 256
    bits = bits if name == "mpfr" else FORMATS[name][0]
    binary = name in FORMATS

    def real(text: str):
        # binary32 and binary64 reals are JSON numbers, the others strings.
        return Number(text) if binary else text

    method = document.get("method", {})
    output_options = {"directory": ".", "prefix": input_path.stem, "inline_limit": 1024}
    output_options.update(document.get("output", {}))
    limit = output_options["inline_limit"]
    limit = int(limit.text) if isinstance(limit, Number) else limit
    scalar_record = {"name": name, "precision_bits": bits, "rounding": "nearest_even"}
    if name == "mpfr":
        scalar_record["exponent_minimum"] = -1073741821
        scalar_record["exponent_maximum"] = 1073741821
    echo = {"schema": {"name": "mahoqc-input", "version": 1}}
    system = document["system"]
    geometry = system["geometry"]
    if "file" in geometry:
        lines = (input_path.parent / geometry["file"]).read_text(encoding="utf-8").splitlines()
        atoms = []
        for line in lines[2:2 + int(lines[0])]:
            fields = line.split()
            atoms.append({"element": fields[0],
                          "position": [Number(text.lstrip("+")) for text in fields[1:4]]})
        geometry = {"unit": "angstrom", "atoms": atoms}
    echo["system"] = {"geometry": geometry, "charge": system["charge"], "multiplicity": system["multiplicity"]}
    for section in ("method", "basis"):
        if section in document:
            echo[section] = document[section]
    numerics_echo = {"scalar_type": name}
    if name == "mpfr":
        numerics_echo["precision_bits"] = numerics.get("precision_bits", 256)
    numerics_echo["threads"] = numerics.get("threads", 1)
    numerics_echo["thresholds"] = {}
    echo["numerics"] = numerics_echo
    echo["output"] = {"directory": output_options["directory"], "prefix": output_options["prefix"],
                      "inline_limit": output_options["inline_limit"]}
    out = {
        "schema": {"name": "mahoqc-output", "version": 2},
        "status": "success",
        "provenance": {
            "program": "mahoqc-fake",
            "version": "0.0.0",
            "source_revision": "0000000000000000000000000000000000000000",
            "compiler": "fake",
            "libraries": {"c_library": "fake", "blas_lapack": "fake"},
            "processor": "fake",
            "scalar_type": scalar_record,
            "constants_set": "CODATA2022",
            "data_files": [],
            "threads": {"linear_algebra": int(os.environ.get("OPENBLAS_NUM_THREADS", "8"))},
        },
        "input": echo,
        "thresholds": {},
    }
    # The harness removes MAHOQC_BASIS_DATA_DIR from every case run
    # (docs/design/regression-harness.md, "Running a case"); a run that still
    # sees it fails, so that a test of the harness detects it.
    if "MAHOQC_BASIS_DATA_DIR" in os.environ:
        method = dict(method, fail=True)
    requested = method.get("errors", {}).get(name)
    if method.get("fail") or requested is not None:
        out["status"] = "error"
        out["error"] = {"kind": "numerical_failure", "message": "requested by the test", "location": None}
        if requested is not None and not method.get("fail"):
            out["error"] = {"kind": requested["kind"], "message": requested["message"],
                            "location": requested.get("location")}
        out["warnings"] = []
        out["run"] = {"started": "2026-01-01T00:00:00Z", "wall_time": {"value": Number("1e+00"), "unit": "second"},
                      "data_directory": None}
        sys.stdout.write(dumps(out))
        if requested is not None and not method.get("fail"):
            status = requested.get("exit_status", 1)
            return int(status.text) if isinstance(status, Number) else status
        return 1

    values = method["results"][name]
    results = {}
    if "total_energy" in values:
        results["total_energy"] = {"value": real(values["total_energy"]), "unit": "hartree"}
    if "orbital_energies" in values:
        elements = values["orbital_energies"]
        if len(elements) <= limit:
            results["orbital_energies"] = {"unit": "hartree", "shape": [len(elements)],
                                           "values": [real(text) for text in elements]}
        else:
            if binary:
                data = b"".join(encode(text, name) for text in elements)
                file_name = f"{output_options['prefix']}.orbital_energies.bin"
            else:
                data = "".join(f"{text}\n" for text in elements).encode("ascii")
                file_name = f"{output_options['prefix']}.orbital_energies.txt"
            directory = input_path.parent / output_options["directory"]
            (directory / file_name).write_bytes(data)
            description = {"unit": "hartree", "shape": [len(elements)], "file": file_name, "element_type": name}
            if not binary:
                description["precision_bits"] = bits
            description["complex"] = False
            if binary:
                description["byte_order"] = "little"
            description["symmetry"] = "none"
            description["sha256"] = hashlib.sha256(data).hexdigest()
            results["orbital_energies"] = description
    if "amplitude" in values:
        results["amplitude"] = {"value": [real(text) for text in values["amplitude"]], "unit": "hartree"}
    out["results"] = results
    out["warnings"] = []
    out["run"] = {"started": "2026-01-01T00:00:00Z", "wall_time": {"value": Number("1e+00"), "unit": "second"},
                      "data_directory": None}
    sys.stdout.write(dumps(out))
    return int(method.get("exit_status", Number("0")).text) if isinstance(method.get("exit_status"), Number) else 0


class Number:
    """A JSON number written as its text."""

    def __init__(self, text: str) -> None:
        self.text = text


def dumps(value, level: int = 0) -> str:
    """The io writer form: two spaces per level, one member per line."""
    pad = "  " * (level + 1)
    if isinstance(value, Number):
        return value.text
    if value is None or isinstance(value, (bool, int, str)):
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, list):
        if not value:
            return "[]"
        return "[\n" + ",\n".join(pad + dumps(item, level + 1) for item in value) + "\n" + "  " * level + "]"
    if not value:
        return "{}"
    return ("{\n" + ",\n".join(f"{pad}{json.dumps(key)}: {dumps(item, level + 1)}" for key, item in value.items())
            + "\n" + "  " * level + "}") + ("\n" if level == 0 else "")


if __name__ == "__main__":
    sys.exit(main())
