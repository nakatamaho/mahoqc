#!/usr/bin/env python3
"""Tests of the regression-harness tools (docs/design/regression-harness.md).

The tools are tools/run-regression.py, compare-output.py, update-reference.py,
migrate-schema.py, check-regression-files.py, and check-samples.py, with their
shared package tools/mahoqc_regression/. The fixtures are under
tests/fixtures/regression-tools/: a small regression tree (tree/), a small
samples directory (samples/), and fake-program.py, a stand-in for a MahoQC
executable that writes an output document in the form of modules/io.

Expected values come from routes independent of the code under test: exact
rationals written down from the definition of the IEEE 754 interchange formats
(IEEE 754-2019, clause 3.4), analytic bounds such as the half unit in the last
place of 1/3, and decimal arithmetic done by hand in the comments.
"""

from __future__ import annotations

import contextlib
import copy
import hashlib
import importlib.util
import io
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import types
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TOOLS = ROOT / "tools"
FIXTURES = ROOT / "tests" / "fixtures" / "regression-tools"
sys.path.insert(0, str(TOOLS))

from mahoqc_regression import (cc_checks, cc_gradient_checks, ci_checks, density_checks, exact, jsontext, mp2_checks,  # noqa: E402
                               mp2_gradient_checks)
from mahoqc_regression.compare import (ROUNDING_ERROR, compare_with_external_reference,  # noqa: E402
                                       compare_with_self_reference)
from mahoqc_regression.documents import (CURRENT_VERSIONS, DocumentError, case_name_problem, parse_comparison,  # noqa: E402
                                         parse_external_reference)
from mahoqc_regression.jsontext import JsonError, JsonNumber, dump_bytes, load_file, loads  # noqa: E402
from mahoqc_regression import migration  # noqa: E402
from mahoqc_regression.migration import Migration, MigrationError, plan, write  # noqa: E402
from mahoqc_regression.documents import first_difference, integer_value, self_reference_problems  # noqa: E402
from mahoqc_regression.quantities import QuantityError, output_side_car_directory, read_quantity  # noqa: E402
from mahoqc_regression.tree import (Case, Tree, check_output, expected_echo, input_for_scalar_type,  # noqa: E402
                                    run_case, scratch_directory, wide_defaults)

FAILURES: list[str] = []
# The scratch directory of the run; each test group works in a subdirectory,
# SCRATCH (run_group).
SCRATCH_ROOT = Path(tempfile.mkdtemp(prefix="mahoqc-regression-tools-test-"))
SCRATCH = SCRATCH_ROOT
CASE = "fake-h2-basic"
# The directory of milestone M0, which holds the fixture case.
MILESTONE = "M000000"


def check(name: str, condition: bool, detail: str = "") -> None:
    if not condition:
        FAILURES.append(f"{name}{': ' + detail if detail else ''}")


def raises(function, exception_type) -> str | None:
    """The message of the expected exception, or None when none was raised."""
    try:
        function()
    except exception_type as error:
        return str(error)
    return None


def tool(name: str, *arguments: str, environment: dict | None = None) -> tuple[int, str, str]:
    completed = subprocess.run([sys.executable, str(TOOLS / f"{name}.py"), *arguments],
                               capture_output=True, text=True, env=environment, check=False)
    return completed.returncode, completed.stdout, completed.stderr


def number(text: str) -> JsonNumber:
    return JsonNumber(text)


# ---------------------------------------------------------------------------
# JSON with number text


def test_json() -> None:
    document = loads('{"a": 1.50e+00, "b": [-0, 1e-400, 123456789012345678901234567890]}')
    check("number text kept", document["a"].text == "1.50e+00")
    check("negative zero kept", document["b"][0].text == "-0")
    check("tiny number kept", document["b"][1].text == "1e-400")
    check("huge integer kept", document["b"][2].text == "123456789012345678901234567890")
    # The form of the io writer: two spaces per level, ": " after a key,
    # control characters escaped, other characters as UTF-8, final line feed.
    io_form = ('{\n  "schema": {\n    "name": "mahoqc-output",\n    "version": 3\n  },\n'
               '  "empty_object": {},\n  "empty_array": [],\n  "text": "tab\\t\\u001b é",\n'
               '  "values": [\n    -7.602676e+01,\n    "1.5e+00",\n    true,\n    null\n  ]\n}\n')
    check("writer reproduces the io form", jsontext.dumps(loads(io_form)) == io_form, jsontext.dumps(loads(io_form)))
    for label, text in [("duplicate key", '{"a": 1, "a": 2}'), ("NaN", '{"a": NaN}'),
                        ("Infinity", '[Infinity]'), ("lone surrogate", '["\\ud800"]'),
                        ("trailing text", '{} x')]:
        check(f"JSON rejects {label}", raises(lambda t=text: loads(t), JsonError) is not None)
    check("JSON rejects a byte order mark", raises(lambda: loads(b"\xef\xbb\xbf{}"), JsonError) is not None)
    check("JSON rejects invalid UTF-8", raises(lambda: loads(b'["\xff"]'), JsonError) is not None)
    check("path with index", jsontext.get_path(loads('{"a": {"b": [1, 2]}}'), "a.b[1]").text == "2")
    check("missing path", jsontext.get_path(loads('{"a": {}}'), "a.b") is jsontext.MISSING)


# ---------------------------------------------------------------------------
# Exact decoding of IEEE 754 interchange encodings


def test_exact() -> None:
    third = Fraction(1, 3)
    # binary32 1/3 is 0x3EAAAAAB: significand 0xAAAAAB, exponent -2 - 23.
    value = exact.decode_binary(bytes.fromhex("3EAAAAAB")[::-1], "binary32")
    check("binary32 1/3", value == Fraction(0xAAAAAB, 2 ** 25), str(value))
    check("binary32 1/3 within half an ulp", abs(value - third) <= Fraction(1, 2 ** 26))
    value = exact.decode_binary(bytes.fromhex("3FD5555555555555")[::-1], "binary64")
    check("binary64 1/3", value == Fraction(0x15555555555555, 2 ** 54), str(value))
    check("binary64 1/3 within half an ulp", abs(value - third) <= Fraction(1, 2 ** 55))
    value = exact.decode_binary(bytes.fromhex("3FFD" + "5" * 28)[::-1], "binary128")
    check("binary128 1/3", value == Fraction((1 << 112) | int("5" * 28, 16), 2 ** 114), str(value))
    check("binary128 1/3 within half an ulp", abs(value - third) <= Fraction(1, 2 ** 115))
    check("binary128 one", exact.decode_binary(bytes.fromhex("3FFF" + "0" * 28)[::-1], "binary128") == 1)
    check("binary128 minus two",
          exact.decode_binary(bytes.fromhex("C000" + "0" * 28)[::-1], "binary128") == -2)
    check("binary64 smallest subnormal",
          exact.decode_binary((1).to_bytes(8, "little"), "binary64") == Fraction(1, 2 ** 1074))
    check("binary64 largest finite",
          exact.decode_binary(bytes.fromhex("7FEFFFFFFFFFFFFF")[::-1], "binary64")
          == (2 ** 53 - 1) * Fraction(2) ** 971)
    check("negative zero", exact.decode_binary(bytes.fromhex("8000000000000000")[::-1], "binary64") == 0)
    for label, encoding, name in [("binary64 infinity", "7FF0000000000000", "binary64"),
                                  ("binary64 NaN", "7FF8000000000000", "binary64"),
                                  ("binary32 infinity", "7F800000", "binary32"),
                                  ("binary128 NaN", "7FFF8" + "0" * 27, "binary128")]:
        check(f"{label} rejected",
              raises(lambda e=encoding, n=name: exact.decode_binary(bytes.fromhex(e)[::-1], n),
                     exact.EncodingError) is not None)
    check("scalar tag mpfr-256", exact.parse_scalar_tag("mpfr-256") == exact.ScalarType("mpfr", 256))
    for tag in ("mpfr-255", "mpfr-0256", "binary16", "mpfr", "MPFR-256"):
        check(f"scalar tag {tag} rejected", raises(lambda t=tag: exact.parse_scalar_tag(t), ValueError) is not None)
    check("decimal text exact", exact.fraction_of_text("-7.500000010e-01") == Fraction(-750000001, 10 ** 9))


# ---------------------------------------------------------------------------
# Side-car files of every type


def side_car(directory: Path, name: str, data: bytes, element_type: str, shape: list[int],
             is_complex: bool, bits: int | None = None) -> dict:
    (directory / name).write_bytes(data)
    description = {"unit": "hartree", "shape": [number(str(n)) for n in shape], "file": name,
                   "element_type": element_type}
    if bits is not None:
        description["precision_bits"] = number(str(bits))
    description["complex"] = is_complex
    if bits is None:
        description["byte_order"] = "little"
    description["symmetry"] = "none"
    description["sha256"] = hashlib.sha256(data).hexdigest()
    return description


def test_side_cars() -> None:
    directory = SCRATCH / "side-cars"
    directory.mkdir()
    b64 = exact.ScalarType("binary64", 53)
    b32 = exact.ScalarType("binary32", 24)
    b128 = exact.ScalarType("binary128", 113)
    mp = exact.ScalarType("mpfr", 256)

    # binary32, real: 1/3 rounded and -1 (0xBF800000).
    data = bytes.fromhex("3EAAAAAB")[::-1] + bytes.fromhex("BF800000")[::-1]
    quantity = read_quantity(side_car(directory, "a.bin", data, "binary32", [2], False), "r", directory, b32)
    check("binary32 side car", quantity.values == [Fraction(0xAAAAAB, 2 ** 25), Fraction(-1)])

    # binary64, complex, shape [1, 2]: (0.5, -0.25) and (1/3 rounded, 0).
    data = struct.pack("<dddd", 0.5, -0.25, 1 / 3, 0.0)
    quantity = read_quantity(side_car(directory, "b.bin", data, "binary64", [1, 2], True), "r", directory, b64)
    check("binary64 complex side car",
          quantity.values == [(Fraction(1, 2), Fraction(-1, 4)), (Fraction(0x15555555555555, 2 ** 54), Fraction(0))]
          and quantity.shape == (1, 2) and quantity.is_complex)

    # binary128, real and complex: 1, -2, and 1/3 rounded.
    one = bytes.fromhex("3FFF" + "0" * 28)[::-1]
    minus_two = bytes.fromhex("C000" + "0" * 28)[::-1]
    third = bytes.fromhex("3FFD" + "5" * 28)[::-1]
    third_value = Fraction((1 << 112) | int("5" * 28, 16), 2 ** 114)
    quantity = read_quantity(side_car(directory, "c.bin", one + minus_two + third, "binary128", [3], False),
                             "r", directory, b128)
    check("binary128 side car", quantity.values == [1, -2, third_value])
    quantity = read_quantity(side_car(directory, "d.bin", one + third, "binary128", [1], True), "r", directory, b128)
    check("binary128 complex side car", quantity.values == [(Fraction(1), third_value)])

    # mpfr text, real and complex, with 79 digits.
    digits = "3." + "3" * 78 + "e-01"
    data = f"{digits}\n-1.0000000000000000000000000000000000000000000000000000000000000000000000000000e+00\n".encode()
    quantity = read_quantity(side_car(directory, "e.txt", data, "mpfr", [2], False, 256), "r", directory, mp)
    check("mpfr side car", quantity.values == [Fraction(int("3" * 79), 10 ** 79), Fraction(-1)])
    data = f"{digits} -{digits}\n".encode()
    quantity = read_quantity(side_car(directory, "f.txt", data, "mpfr", [1], True, 256), "r", directory, mp)
    check("mpfr complex side car",
          quantity.values == [(Fraction(int("3" * 79), 10 ** 79), -Fraction(int("3" * 79), 10 ** 79))])

    # A tampered checksum, a wrong size, a wrong line count, a wrong type.
    description = side_car(directory, "g.bin", struct.pack("<dd", 1.0, 2.0), "binary64", [2], False)
    (directory / "g.bin").write_bytes(struct.pack("<dd", 1.0, 2.5))
    message = raises(lambda: read_quantity(description, "r", directory, b64), QuantityError)
    check("tampered side car rejected", message is not None and "SHA-256" in message, str(message))
    description = side_car(directory, "h.bin", struct.pack("<ddd", 1.0, 2.0, 3.0), "binary64", [2], False)
    message = raises(lambda: read_quantity(description, "r", directory, b64), QuantityError)
    check("side car of the wrong size rejected", message is not None and "bytes" in message, str(message))
    description = side_car(directory, "i.txt", b"1e+00\n", "mpfr", [2], False, 256)
    message = raises(lambda: read_quantity(description, "r", directory, mp), QuantityError)
    check("mpfr side car with too few lines rejected", message is not None and "lines" in message, str(message))
    description = side_car(directory, "j.bin", struct.pack("<d", 1.0), "binary64", [1], False)
    message = raises(lambda: read_quantity(description, "r", directory, b32), QuantityError)
    check("side car of another type rejected", message is not None and "binary64" in message, str(message))
    # The error records of an exported gausslet Hamiltonian are binary64 for a run in binary32.
    description["unit"] = "mixed"
    check("records of the preparation type", read_quantity(description, "r", directory, b32).values == [Fraction(1)])
    narrow = side_car(directory, "n.bin", struct.pack("<f", 1.0), "binary32", [1], False) | {"unit": "mixed"}
    for scalar in (b32, b64):
        message = raises(lambda: read_quantity(narrow, "r", directory, scalar), QuantityError)
        check("records of the array type rejected", message is not None and "binary32 elements" in message, str(message))
    description = side_car(directory, "k.txt", b"1e+00\n", "mpfr", [1], False, 512)
    message = raises(lambda: read_quantity(description, "r", directory, mp), QuantityError)
    check("mpfr side car of another precision rejected", message is not None and "512" in message, str(message))
    description = side_car(directory, "l.bin", bytes.fromhex("7FF0000000000000")[::-1], "binary64", [1], False)
    message = raises(lambda: read_quantity(description, "r", directory, b64), QuantityError)
    check("side car holding infinity rejected", message is not None and "finite" in message, str(message))
    description = side_car(directory, "m.bin", b"", "binary64", [1], False)
    description["file"] = "../m.bin"
    check("side car name with a directory rejected",
          raises(lambda: read_quantity(description, "r", directory, b64), QuantityError) is not None)


class DensityRun:
    """An archive of an M8 case as the output of a run. `verdict` changes a copy of
    the document and passes it with the unchanged archive to `check_ci`, the call of
    run-regression; the message, or None when it is accepted."""

    def __init__(self, name: str, tag: str = "binary64") -> None:
        self.case = Tree(ROOT / "regressions").load_case(name)
        self.scalar = exact.parse_scalar_tag(tag)
        self.archive = load_file(self.case.self_reference_path(tag))
        self.files = self.case.self_reference_files(tag)

    def changed(self, change) -> dict:
        document = copy.deepcopy(self.archive)
        change(document)
        return document

    def verdict(self, change, files: Path | None = None, saved: dict | None = None) -> str | None:
        result = types.SimpleNamespace(document=self.changed(change), side_car_directory=files or self.files)
        return raises(lambda: ci_checks.check_ci(self.case, result, saved or self.archive, None), DocumentError)

    def echo_verdict(self, change) -> str | None:
        return raises(lambda: expected_echo(self.case, self.scalar, output=self.changed(change)), DocumentError)


def density_of(document: dict) -> dict:
    return document["results"]["ci"]["density"]


def density_record(document: dict, check: str, index: int = 0, root: int = 0) -> dict:
    """A record of a check with a block, or the only one of `energy`."""
    return [c for c in density_of(document)["roots"][root]["checks"]
            if c["check"] == check and (check == "energy" or c["block"] is not None)][index]


def shifted(node: dict | list, key: str | int, amount: float) -> None:
    node[key] = number(repr(float(node[key].text) + amount))


def expect_density(name: str, message: str | None, text: str | None) -> None:
    """`text` of the message that is required, or None for acceptance."""
    check(f"density: {name}", message is None if text is None else message is not None and text in message, str(message))


def test_density_layout() -> None:
    """The packed layout is read for density files only, with the length its packing implies."""
    scalar = exact.ScalarType("binary64", 53)
    # Order 1, two orbitals. Two blocks of the triangle (0,0), (0,1), (1,1):
    # 1 + 2*4 + 9 = 18 and 16 + 2*0 + 25 = 41, traces 4 and 9.
    directory = SCRATCH / "density"
    directory.mkdir()
    packed = side_car(directory, "p.bin", struct.pack("<6d", 1, 2, 3, 4, 0, 5), "binary64", [6], False)
    packed |= {"unit": "dimensionless", "symmetry": "rdm_spin_blocks",
               "packing": {"order": number("1"), "orbitals": number("2")}}

    def read(node: dict, spin_blocks: bool = True):
        return read_quantity(node, "r", directory, scalar, spin_blocks=spin_blocks)

    values = density_checks.read_file(packed, (6,), (1, 2), directory, scalar, "p")
    check("packed norms and traces by hand", density_checks.packed_blocks(values, 1, 2) == [(18, 4), (41, 9)])
    for key, value, text in (("orbitals", "3", "implies [12]"), ("order", "2", "implies [12]"), ("order", "5", "1 to 4")):
        bad = packed | {"packing": packed["packing"] | {key: number(value)}}
        message = raises(lambda b=bad: read(b), QuantityError)
        check(f"packing {key} {value} rejected", message is not None and text in message, str(message))
    message = raises(lambda: read(packed | {"symmetry": "none"}), QuantityError)
    check("packing without the packed layout rejected", message is not None and "packing" in message, str(message))
    message = raises(lambda: read(packed | {"symmetry": "other"}), QuantityError)
    check("unknown layout rejected", message is not None and "symmetry" in message, str(message))
    # Any other reader: the packed layout is unknown, and `packing` has no meaning.
    message = raises(lambda: read(packed, False), QuantityError)
    check("packed layout rejected outside a density", message is not None and "symmetry" in message, str(message))
    check("packing ignored outside a density",
          raises(lambda: read(packed | {"symmetry": "none"}, False), QuantityError) is None)
    # Stored results: admitted by the path.
    for path, accepted in (("density", True), ("other", False)):
        document = {"schema": {"name": "mahoqc-output", "version": number(str(CURRENT_VERSIONS["mahoqc-output"]))},
                    "status": "success", "results": {"ci": {path: {"array": packed}}},
                    "provenance": {"source_revision": "0" * 40, "constants_set": "CODATA2022",
                                   "scalar_type": {"name": "binary64", "precision_bits": number("53")}}}
        problems = self_reference_problems(document, "binary64", "saved", None, directory)
        check(f"stored packed file under {path}", (not problems) == accepted and (accepted or "symmetry" in problems[0]),
              str(problems))

    # Norms: |sqrt(x) - sqrt(y)| <= t for exact squares.
    t = Fraction(1, 1000)
    for a in (Fraction(0), Fraction(1, 3), Fraction(1), Fraction(7)):
        for b, accepted in ((a, True), (a + t, True), (a + t * Fraction(1000001, 1000000), False), (a + 1, False)):
            check(f"norms {a} and {b}", density_checks.norms_agree(a * a, b * b, t) == accepted
                  and density_checks.norms_agree(b * b, a * a, t) == accepted)

    # Only two short names besides the general rule.
    for name, valid in (("density-precision", True), ("density-errors", True), ("density-errors-type", True),
                        ("density-other", False), ("density-water", False)):
        check(f"case name {name}", (case_name_problem(name) is None) == valid)


def test_density_absent() -> None:
    """A CI case without `ci.density`: nothing of the density is evaluated."""
    run = DensityRun("density-casci-water")

    def strip(document: dict) -> None:
        del document["input"]["ci"]["density"], document["results"]["ci"]["density"]
        for key in density_checks.RDM_LIMITS:
            del document["thresholds"][key]

    def plain(document: dict) -> None:
        strip(document)
        del document["provenance"]  # no scalar tag is needed

    saved = run.changed(plain)
    run.case.self_reference_files = None  # and no path: a call would raise
    expect_density("absent, nothing evaluated", run.verdict(plain, saved=saved), None)
    text = "missing or was not requested"
    expect_density("record in the output only", run.verdict(
        lambda d: (plain(d), d["results"]["ci"].update(density={}))[0], saved=saved), text)
    expect_density("record in the archive only", run.verdict(strip), text)
    expect_density("requested in both, missing in both", run.verdict(
        lambda d: d["results"]["ci"].pop("density"), saved=run.changed(lambda d: d["results"]["ci"].pop("density"))), text)
    expect_density("requested, missing in the output", run.verdict(lambda d: d["results"]["ci"].pop("density")), text)


def test_density_checks() -> None:
    """The M8 checks (regression-harness.md, "Density checks") accept an archive
    against itself and what is not an invariant, and detect each change."""
    run, precision = DensityRun("density-casci-water"), DensityRun("density-precision", "binary32")
    mpfr = DensityRun("density-precision", "mpfr-256")
    for name, item in (("binary64", run), ("binary32", precision), ("mpfr-256", mpfr)):
        expect_density(f"{name} archive agrees with itself", item.verdict(lambda d: None), None)
        expect_density(f"{name} echo", item.echo_verdict(lambda d: None), None)
    root = lambda d, r=0: density_of(d)["roots"][r]  # noqa: E731
    pair = lambda d: density_of(d)["transitions"][0]  # noqa: E731
    limits = lambda d, key: d["thresholds"][key]  # noqa: E731

    def lower(d: dict, value: str) -> None:
        """Another least eigenvalue of g, in its block, its summary and its copy."""
        records = [c for c in root(d)["checks"] if c["check"] == "g"]
        least = min((c for c in records if c["block"] is not None), key=lambda c: float(c["value"].text))
        least["value"] = records[-1]["value"] = root(d)["lowest_eigenvalues"]["g"] = number(value)

    def defect(d: dict, value: str) -> None:
        root(d)["energy_defect"]["value"] = number(value)
        density_record(d, "energy")["value"] = number(value.lstrip("-"))

    def undecide(d: dict, warn: bool) -> None:
        """The energy of both roots undecided, as another scalar type would report it."""
        for r in (0, 1):
            density_record(d, "energy", root=r).update(status="not_decisive", limit=None, reason="rounding_not_separated")
        limits(d, "rdm_energy").clear()
        if warn:
            d["warnings"].append("Some density checks are open: spin, energy.")

    changes = {
        # Invariants of the archive.
        "occupation": (lambda d: shifted(root(d)["natural_occupations"][0]["occupations"], 0, 1e-6), "natural occupation"),
        "lowest eigenvalue": (lambda d: lower(d, "1e-6"), "least value"),
        "eigenvalue of a block": (lambda d: shifted(density_record(d, "one_hole", 1), "value", 1e-6), "lowest eigenvalue"),
        "trace": (lambda d: shifted(root(d)["traces"][2], "value", 1e-6), "trace, order 2"),
        "exact trace": (lambda d: root(d)["traces"][2].update(exact=number("2")), "exact traces"),
        "cluster size": (lambda d: root(d).update(cluster_size=number("2")), "cluster_size"),
        "missing file": (lambda d: root(d)["side_cars"].popitem(), "files"),
        "transition trace": (lambda d: shifted(pair(d)["trace"], "alpha", 1e-6), "alpha trace"),
        "transition norm": (lambda d: shifted(pair(d)["frobenius_norm"], "beta", 1e-6), "beta norm"),
        "missing pair": (lambda d: density_of(d)["transitions"].pop(), "pairs are missing"),
        # Check records.
        "missing check": (lambda d: root(d)["checks"].remove(density_record(d, "energy")), "energy"),
        "repeated check": (lambda d: root(d)["checks"].append(density_record(d, "energy")), "repeated"),
        "state without its reason": (lambda d: density_record(d, "trace").update(status="not_decisive"), "reason"),
        "passed trace of value 1": (lambda d: density_record(d, "trace").update(value=number("1.0")), "outside its limit"),
        "limit of one check only": (lambda d: density_record(d, "trace").update(limit=number("1e9")), "limits of the checks"),
        "limit removed": (lambda d: density_record(d, "trace").update(limit=None), "number in the form"),
        "limit zero": (lambda d: density_record(d, "trace").update(limit=number("0.0")), "not positive"),
        "limit member absent": (lambda d: density_record(d, "trace").pop("limit"), "wrong members"),
        "structural zero with a limit": (
            lambda d: density_record(d, "structural_zero").update(limit=number("1e-9")), "exact zero"),
        "structural zero not zero": (
            lambda d: density_record(d, "structural_zero").update(value=number("1e-30")), "exact zero"),
        "summary with a limit": (lambda d: next(c for c in root(d)["checks"] if c["check"] == "q" and c["block"] is None)
                                 .update(limit=number("1e-9")), "has no limit"),
        "check not requested with a value": (lambda d: root(d)["checks"][-1].update(value=number("0.0")), "not applicable"),
        "negative defect": (lambda d: density_record(d, "contraction").update(value=number("-1e-16")), "negative defect"),
        "eigenvalue below minus its limit": (lambda d: lower(d, "-1e-9"), "outside its limit"),
        "undecided without a warning": (lambda d: undecide(d, False), "No warning lists"),
        "undecided unlike the archive": (lambda d: undecide(d, True), "rdm_energy records"),
        # Contraction defects.
        "missing contraction defect": (lambda d: root(d)["contraction_defects"].pop(), "contraction_defects"),
        "no contraction defects": (lambda d: root(d)["contraction_defects"].clear(), "contraction_defects"),
        "repeated contraction defect": (
            lambda d: root(d)["contraction_defects"].append(root(d)["contraction_defects"][0]), "repeated"),
        "contraction defect unlike its check": (
            lambda d: root(d)["contraction_defects"][0].update(value=number("1e-15")), "not that of its check"),
        "energy defect unlike its check": (
            lambda d: root(d)["energy_defect"].update(value=number("1e-12")), "not that of its check"),
        # Members, sizes and forms.
        "repeated occupation label": (
            lambda d: root(d)["natural_occupations"].append(root(d)["natural_occupations"][0]), "repeated occupation"),
        "missing occupation": (lambda d: root(d)["natural_occupations"][0]["occupations"].pop(), "sizes"),
        "norm without a spin": (lambda d: pair(d)["frobenius_norm"].pop("beta"), "wrong members"),
        "energy null": (lambda d: root(d).update(energy=None), "wrong members"),
        "number as text": (lambda d: root(d)["traces"][0].update(value="2.0"), "in the form of"),
    }
    for name, (change, text) in changes.items():
        expect_density(f"changed {name} detected", run.verdict(change), text)

    # Applied limits: one removed, all removed, another identity with the same count. The echo rejects them too.
    def other_identity(d: dict, key: str) -> None:
        record = limits(d, key)[0]
        record.update({"form": "spin_summed"} if key == "rdm_spin" else {"label": "R1.4"})

    for key, item in (("rdm_spin", run), ("rdm_eigenvalue", run), ("rdm_eigenvalue", precision), ("rdm_trace", precision)):
        cases = {"one missing": lambda d, k=key: limits(d, k).pop(), "none left": lambda d, k=key: limits(d, k).clear(),
                 "repeated": lambda d, k=key: limits(d, k).append(limits(d, k)[0])}
        if key != "rdm_trace":
            cases["another identity"] = lambda d, k=key: other_identity(d, k)
        for name, change in cases.items():
            expect_density(f"{item.scalar.tag} {key}, {name}", item.verdict(change), key)
            expect_density(f"{item.scalar.tag} {key}, {name}, echo", item.echo_verdict(change), key)
    expect_density("a limit in a family that is empty", precision.verdict(
        lambda d: limits(d, "rdm_energy").append({"root": number("0"), "limit": number("1e-3")})), "rdm_energy")
    expect_density("binary32 warning removed", precision.verdict(lambda d: d["warnings"].pop(0)), "No warning lists")
    expect_density("mpfr-256 trace", mpfr.verdict(
        lambda d: root(d)["traces"][2].update(value="1.000001e+00")), "trace, order 2")

    # Accepted: not an invariant, or legal.
    expect_density("another rounding defect with its copy", run.verdict(lambda d: defect(d, "-1e-12")), None)
    expect_density("a negative eigenvalue within its limit", run.verdict(lambda d: lower(d, "-9e-14")), None)
    expect_density("order of JSON members", run.verdict(
        lambda d: limits(d, "rdm_eigenvalue").__setitem__(0, dict(reversed(limits(d, "rdm_eigenvalue")[0].items())))), None)
    expect_density("another warning", run.verdict(lambda d: d["warnings"].append("Unrelated")), None)

    def limit_everywhere(d: dict) -> None:
        for record in (density_record(d, "energy"), limits(d, "rdm_energy")[0]):
            record["limit"] = number("8e-12")
    expect_density("another rounding limit of a run", run.verdict(limit_everywhere), None)
    expect_density("another undecided check, both runs", run.verdict(
        lambda d: undecide(d, True), saved=run.changed(lambda d: undecide(d, True))), None)

    # A degenerate root: values are excluded, the members and the traces are not.
    degenerate = lambda d: d["results"]["ci"]["roots"][0].update(full_group_label=None)  # noqa: E731
    saved = run.changed(degenerate)
    for name, text in (("occupation", None), ("trace", "trace, order 2"), ("missing occupation", "sizes"),
                       ("missing contraction defect", "contraction_defects")):
        expect_density(f"degenerate root, {name}", run.verdict(
            lambda d, c=changes[name][0]: (degenerate(d), c(d)), saved=saved), text)


def test_density_files() -> None:
    """Changed files, with the old checksum and with a new one."""
    run, pairs = DensityRun("density-casci-water"), DensityRun("density-fci-labels")

    def verdict(item: DensityRun, find, edit, digest: bool = True) -> str | None:
        """The verdict with one file rewritten; `find` gives its description."""
        directory = Path(tempfile.mkdtemp(dir=SCRATCH))
        shutil.copytree(item.files, directory, dirs_exist_ok=True)
        name = find(density_of(item.archive))["file"]
        data = edit([value for value, in struct.iter_unpack("<d", (item.files / name).read_bytes())])
        data = data if isinstance(data, bytes) else struct.pack(f"<{len(data)}d", *data)
        (directory / name).write_bytes(data)
        change = lambda d: find(density_of(d)).update(sha256=hashlib.sha256(data).hexdigest())  # noqa: E731
        return item.verdict(change if digest else lambda d: None, directory)

    def flip(values: list[float]) -> bytes:
        largest = max(range(len(values)), key=lambda i: abs(values[i]))
        data = bytearray(struct.pack(f"<{len(values)}d", *values))
        data[8 * largest + 5] ^= 1  # a relative change of about 2^-12
        return bytes(data)

    def off_diagonal(values: list[float]) -> list[float]:
        """The largest element off the diagonal of the block of two alpha indices, order 2: 12 diagonal
        elements of the blocks before it are not touched, and no trace changes."""
        start = 21 + 136
        inside = [start + i + j * (j + 1) // 2 for j in range(6) for i in range(j)]
        values[max(inside, key=lambda i: abs(values[i]))] += 1e-3
        return values

    packed = lambda d: d["roots"][0]["side_cars"]["ci_rdm2_root0"]  # noqa: E731
    summed = lambda d: d["roots"][0]["side_cars"]["ci_rdm2_sum_root0"]  # noqa: E731
    pair = lambda d: d["transitions"][0]["side_car"]  # noqa: E731
    negative = lambda values: [-x for x in values]  # noqa: E731
    expect_density("a changed byte, by the checksum", verdict(run, packed, flip, False), "SHA-256")
    expect_density("a changed diagonal element, by the trace", verdict(run, packed, flip), "of the elements")
    expect_density("a changed element, by the norm", verdict(run, packed, off_diagonal), "Frobenius norm 2")
    expect_density("the opposite sign of a packed file", verdict(run, packed, negative), "of the elements")
    expect_density("the opposite sign of a spin-summed file", verdict(run, summed, negative), "of the elements")
    expect_density("the opposite sign of a pair", verdict(run, pair, negative), None)

    # The elements of another pair: same shape, norms and traces, other labels.
    other = [v for v, in struct.iter_unpack("<d", (pairs.files / density_of(pairs.archive)["transitions"][1]["side_car"]
                                                   ["file"]).read_bytes())]
    expect_density("the file of another pair", verdict(pairs, pair, lambda values: other), "RDM-EQ-005")

    def shift(values: list[float]) -> list[float]:
        """A tenth of the squared norm from alpha to beta: the sum of the squares is the same."""
        half = len(values) // 2
        return [x * 0.9 ** 0.5 for x in values[:half]] + [x * 1.1 ** 0.5 for x in values[half:]]
    expect_density("a norm moved between the spins", verdict(pairs, pair, shift), "alpha norm of the elements")


class CcRun(DensityRun):
    """An archive of an M9 case as the output of a run, checked as run-regression does."""

    def verdict(self, change, files: Path | None = None, saved: dict | None = None) -> str | None:
        result = types.SimpleNamespace(document=self.changed(change), side_car_directory=files or self.files)
        return raises(lambda: cc_checks.check_cc(self.case, result, saved or self.archive), DocumentError)


def test_cc_checks() -> None:
    """The M9 checks (regression-harness.md, "CC checks") accept every archive against
    itself and detect each change. Every change is made in the archive, so that nothing
    but the named member is wrong."""
    names = [name for name, milestone in Tree(ROOT / "regressions").case_milestones().items()
             if milestone == "M9" and name.startswith("cc-")]
    runs = {}
    for name in names:
        case = Tree(ROOT / "regressions").load_case(name)
        for tag in case.comparison.success_tags:
            run = runs[name if tag == "binary64" else tag] = CcRun(name, tag)
            for what, message in (("checks", run.verdict(lambda d: None)), ("echo", run.echo_verdict(lambda d: None))):
                check(f"cc: archive {name} {tag}, {what}", message is None, str(message))
    rhf, uhf, rohf = runs["cc-water-r-triples"], runs["cc-nh2-uhf-core"], runs["cc-nh2-rohf-core"]
    ccsd, stretched, mpfr = runs["cc-water-r-ccsd"], runs["cc-water-2r-triples"], runs["mpfr-256"]
    triplet, h2, ch2 = runs["cc-h2-uhf-triplet"], runs["cc-h2-rhf-fci"], runs["cc-ch2-triplet-rohf"]
    single, quadruple = runs["binary32"], runs["binary128"]  # Li

    def cc(d: dict) -> dict:
        return d["results"]["cc"]

    def at(path: str):
        """A function giving the object and the key of a path below results.cc."""
        def find(d: dict) -> tuple:
            node, *keys = cc(d), *(int(k) if k.lstrip("-").isdigit() else k for k in path.split("."))
            for key in keys[:-1]:
                node = node[key]
            return node, keys[-1]
        return find

    def put(path: str, value):
        def change(d: dict) -> None:
            node, key = at(path)(d)
            node[key] = value
        return change

    def shift(path: str, amount: float):
        """Adds to a number, or to the value of a quantity."""
        def change(d: dict) -> None:
            node, key = at(path)(d)
            if isinstance(node[key], dict):
                node, key = node[key], "value"
            shifted(node, key, amount)
        return change

    def scale(path: str, factor: float):
        def change(d: dict) -> None:
            node, key = at(path)(d)
            if isinstance(node[key], dict):
                node, key = node[key], "value"
            node[key] = number(repr(float(node[key].text) * factor))
        return change

    def threshold(key: str, factor: float):
        def change(d: dict) -> None:
            d["thresholds"][key] = number(repr(float(d["thresholds"][key].text) * factor))
        return change

    def every(*changes):
        def change(d: dict) -> None:
            for one in changes:
                one(d)
        return change

    def last_row(d: dict) -> None:
        cc(d)["solver"]["history"].pop()

    def stalled(d: dict) -> None:
        """The last row but one meets both thresholds, so that the run should have ended there."""
        rows = cc(d)["solver"]["history"]
        rows[-2] |= {"correlation_energy": rows[-3]["correlation_energy"], "residual": rows[-1]["residual"],
                     "energy_change": {"value": number("0.0"), "unit": "hartree"}}

    def stationary_scale(d: dict, given: float | None = None) -> None:
        """Another scale with the limit 8 sqrt(e) times it."""
        node = cc(d)["reference_checks"]["stationarity"]
        shifted(node["scale"], "value", 1e-9 if given is None else given - float(node["scale"]["value"].text))
        node["limit"]["value"] = number(repr(float(node["scale"]["value"].text) * 2.0 ** -23))

    def spectrum_scale(d: dict) -> None:
        cc(d)["reference_checks"]["spectrum"] |= {
            "scale": {"value": number("0.5"), "unit": "hartree"},
            **{key: {"value": number(repr(2.0 ** -24)), "unit": "hartree"} for key in ("resolution", "gate")}}

    def unsafe_resolution(d: dict) -> None:
        """The other sign, with the gate that then follows from the defect alone."""
        node = cc(d)["reference_checks"]["spectrum"]
        node["resolution"]["value"] = number("-" + node["resolution"]["value"].text)
        node["gate"]["value"] = number(repr(4 * float(node["defect"]["value"].text)))

    def two_levels(d: dict) -> None:
        """Two levels moved so that the norm of all, and with it reduction_limit, stays."""
        values = cc(d)["semicanonical"]["beta"]["virtual_energies"]["values"]
        ratio = float(values[-1].text) / float(values[-2].text)
        shifted(values, -1, 1e-9)
        shifted(values, -2, -1e-9 * ratio)

    def quoted(*path):
        """The number at the end of the path as a string, or a string as a number."""
        def change(d: dict) -> None:
            node = d
            for key in path[:-1]:
                node = node[key]
            old = node[path[-1]]
            node[path[-1]] = old.text if isinstance(old, JsonNumber) else number(old)
        return change

    def double(spins: str, occupied: tuple, virtual: tuple):
        """The largest double with other spins and orbitals."""
        def change(d: dict) -> None:
            cc(d)["amplitudes"]["largest_doubles"][0] |= {
                "spins": [{"a": "alpha", "b": "beta"}[s] for s in spins],
                "occupied": [number(str(k)) for k in occupied], "virtual": [number(str(k)) for k in virtual]}
        return change

    zero, zero_count, hartree = number("0.0"), number("0"), {"value": number("0.5"), "unit": "hartree"}
    history = "solver.history."
    no_energy = [put(f"ccsd.{key}.value", zero) for key in ("correlation", "singles", "same_spin", "opposite_spin")]
    no_energy += [lambda d: at("ccsd.total")(d)[0].update(total=cc(d)["reference_energy"]),
                  lambda d: put("triples.total.value", number(repr(float(cc(d)["reference_energy"]["value"].text) + float(
                      cc(d)["triples"]["correction"]["value"].text))))(d)]
    # One member more in every object.
    for path in ("", "ccsd", "triples", "solver", "solver.history.2", "amplitudes", "alpha", "beta", "reference_checks",
                 "reference_checks.spectrum", "reference_checks.stationarity", "reference_checks.stationarity.blocks",
                 "reference_checks.metric_defect", "reference_checks.metric_defect.scf",
                 "reference_checks.metric_defect.semicanonical", "reference_checks.fock_coupling", "semicanonical",
                 "semicanonical.alpha", "semicanonical.beta.occupied_energies", "semicanonical.alpha.virtual_energies", "symmetry",
                 "memory", "memory.planned_bytes", "ccsd.total"):
        message = rohf.verdict(put(f"{path}.other" if path else "other", zero))
        check(f"cc: one more member of {path or 'results.cc'}", message is not None and "has wrong members" in message,
              str(message))

    changes = [
        # The record of one run.
        ("model", rhf, put("model", "ccsd"), "differ from the echo"),
        ("formulation", rhf, put("formulation", "spin_orbital"), "differ from the echo"),
        ("a member of results.cc", rhf, lambda d: cc(d).pop("memory"), "results.cc has wrong members"),
        ("the unit of an energy", rhf, put("ccsd.total", {"value": number("-76.2"), "unit": "ev"}), "in hartree"),
        ("reference energy", rhf, shift("reference_energy", 1e-6), "reference_energy is not energy.total"),
        ("a part of CCSD", rhf, shift("ccsd.same_spin", 1e-12), "the parts of CCSD"),
        ("the CCSD total", rhf, shift("ccsd.total", 1e-11), "the CCSD total"),
        ("triples null", rhf, put("triples", None), "triples are null"),
        ("triples for CCSD", ccsd, put("triples", {}), "triples are null"),
        ("a part of the triples", rhf, shift("triples.fock", 1e-12), "the parts of the triples"),
        ("the CCSD(T) total", rhf, shift("triples.total", 1e-11), "the CCSD(T) total"),
        ("plan of the triples null", rhf, put("memory.planned_bytes.triples", None), "the plan of the triples"),
        ("memory limit", rhf, put("memory.limit_bytes", number(str(2 ** 30))), "the memory limit"),
        ("plan above the limit", rhf, put("memory.planned_bytes.ccsd", number(str(2 ** 40))), "the memory limit"),
        ("plan negative", rhf, put("memory.planned_bytes.ccsd", number("-8")), "is not a count"),
        ("plan not a count", rhf, put("memory.planned_bytes.ccsd", number("1.5")), "is not a count"),
        ("warning about the spin", rohf, lambda d: d["warnings"].clear(), "the warning about the spin"),
        ("cc_forbidden null", rhf, lambda d: d["thresholds"].update(cc_forbidden=None), "cc_forbidden is null"),
        # The iteration.
        ("iterations", rhf, put("solver.iterations", number("3")), "number of iterations"),
        ("number of a row", rhf, put(history + "3.iteration", number("9")), "not numbered from one"),
        ("one DIIS pair", rhf, put(history + "4.diis_pairs", number("1")), "DIIS pairs"),
        ("DIIS pairs above the rows", rhf, put(history + "3.diis_pairs", number("4")), "DIIS pairs"),
        ("DIIS pairs above the limit", rhf, put(history + "-1.diis_pairs", number("9")), "DIIS pairs"),
        ("energy change in row 1", rhf, put(history + "0.energy_change", hartree), "the first row"),
        ("an energy change", rhf, shift(history + "5.energy_change", 1e-9), "energy change of row 6"),
        ("residual above its threshold", rhf, every(put(history + "-1.residual", hartree), put("solver.residual", hartree)),
         "against the two thresholds"),
        ("converged too late", rhf, stalled, "against the two thresholds"),
        ("a row left out", rhf, every(last_row, lambda d: cc(d)["solver"].update(
            iterations=number(str(len(cc(d)["solver"]["history"]))))), "against the two thresholds"),
        ("sign of the residual in row 2", rhf, put(history + "1.residual.value", number("-1.0")), "row 2 has a negative residual"),
        ("sign of the residual in row 2 of Li", single, put(history + "1.residual.value", number("-1.0")),
         "row 2 has a negative residual"),
        ("sign of the last residual", ccsd, every(put(history + "-1.residual.value", number("-1.0e-12")),
                                                  put("solver.residual.value", number("-1.0e-12"))), "has a negative residual"),
        ("residual of the last row", rhf, scale("solver.residual", 0.5), "solver.residual is not that"),
        ("energy change of the last row", rhf, scale("solver.energy_change", 0.5), "solver.energy_change is not that"),
        ("energy of the history", rhf, every(shift("ccsd.correlation", 1e-10), shift("ccsd.total", 1e-10),
                                             shift("ccsd.singles", 1e-10), shift("triples.total", 1e-10)),
         "the last energy of the history"),
        ("empty history", rhf, every(put("solver.history", []), put("solver.iterations", number("0"))), "an empty history"),
        ("empty history with a residual", rhf, every(put("solver.history", []), put("solver.iterations", number("0")),
                                                     put("solver.energy_change", None), *no_energy), "an empty history"),
        ("empty history with an energy change", rhf, every(put("solver.history", []), put("solver.iterations", number("0")),
                                                           put("solver.residual", None), *no_energy), "an empty history"),
        ("empty history with an energy", rhf, every(put("solver.history", []), put("solver.iterations", number("0")),
                                                    put("solver.residual", None), put("solver.energy_change", None)),
         "an empty history"),
        # The amplitudes.
        ("negative norm", rhf, put("amplitudes.singles_norm", number("-0.1")), "a negative norm"),
        ("t1_diagnostic", rhf, scale("amplitudes.t1_diagnostic", 1.0001), "t1_diagnostic is not that"),
        ("t1_diagnostic for UHF", uhf, put("amplitudes.t1_diagnostic", zero), "must be null"),
        ("negative t1_diagnostic", rhf, scale("amplitudes.t1_diagnostic", -1), "t1_diagnostic is not that"),
        ("an amplitude above the norm", rhf, put("amplitudes.largest_doubles.0.value", number("0.9")), "do not fit the norm"),
        ("an amplitude that is zero", rhf, put("amplitudes.largest_doubles.-1.value", zero), "do not fit the norm"),
        ("an amplitude null", rhf, put("amplitudes.largest_doubles.-1.value", None), "is not a number"),
        ("order of the amplitudes", rhf, lambda d: cc(d)["amplitudes"]["largest_doubles"].reverse(), "do not fit the norm"),
        ("six amplitudes", rhf, lambda d: cc(d)["amplitudes"]["largest_doubles"].append(
            cc(d)["amplitudes"]["largest_doubles"][-1]), "do not fit the norm"),
        ("no amplitudes", rhf, lambda d: cc(d)["amplitudes"]["largest_singles"].clear(), "do not fit the norm"),
        ("forbidden amplitudes", rhf, put("symmetry.forbidden_doubles", number("1e-6")), "above cc_forbidden"),
        ("limit of the forbidden amplitudes", rhf, threshold("cc_forbidden", 1.001), "cc_forbidden is not that"),
        ("single without occupied", rhf, lambda d: cc(d)["amplitudes"]["largest_singles"][0].pop("occupied"),
         "largest_singles has wrong members"),
        ("one more member of a single", rhf, put("amplitudes.largest_singles.0.other", zero), "largest_singles has wrong members"),
        ("one more member of a double", rhf, put("amplitudes.largest_doubles.0.other", zero), "largest_doubles has wrong members"),
        ("a single among the doubles", rhf, lambda d: cc(d)["amplitudes"]["largest_doubles"].__setitem__(
            0, cc(d)["amplitudes"]["largest_singles"][0]), "largest_doubles has wrong members"),
        ("beta single in closed shell", rhf, put("amplitudes.largest_singles.0.spin", "beta"), "largest_singles: the spins"),
        ("unknown spin", uhf, put("amplitudes.largest_singles.0.spin", "up"), "largest_singles: the spins"),
        ("beta-alpha double", uhf, double("ba", (2, 2), (6, 6)), "largest_doubles: the spins"),
        ("alpha-alpha double in closed shell", rhf, double("aa", (1, 2), (6, 7)), "largest_doubles: the spins"),
        ("three spins", uhf, put("amplitudes.largest_doubles.0.spins", ["alpha"] * 3), "not two of each"),
        ("one occupied orbital in a double", uhf, put("amplitudes.largest_doubles.0.occupied", [number("2")]), "not two of each"),
        ("one virtual orbital in a double", uhf, put("amplitudes.largest_doubles.0.virtual", number("6")), "not two of each"),
        ("virtual orbitals above the retained ones", rhf, double("ab", (2, 2), (99, 99)), "99 is not a virtual orbital"),
        ("first number after the virtual orbitals", rohf, double("ab", (2, 2), (6, 13)), "13 is not a virtual orbital"),
        ("occupied orbital as virtual", rohf, double("ab", (2, 2), (4, 6)), "4 is not a virtual orbital"),
        ("virtual orbital as occupied, of beta only", rohf, double("ab", (4, 4), (6, 6)), "4 is not an active occupied orbital"),
        ("frozen orbital in a single", rohf, put("amplitudes.largest_singles.0.occupied", zero_count),
         "0 is not an active occupied orbital"),
        ("order of the occupied pair", uhf, double("aa", (2, 1), (6, 7)), "equal spins is not increasing"),
        ("order of the virtual pair", uhf, double("bb", (1, 2), (7, 7)), "equal spins is not increasing"),
        ("orbital number as a string", rhf, put("amplitudes.largest_singles.0.virtual", "6"), "is not a count"),
        # Number forms.
        ("norm as a string", rhf, quoted("results", "cc", "amplitudes", "doubles_norm"), "doubles_norm has not the number form"),
        ("amplitude as a string", rhf, quoted("results", "cc", "amplitudes", "largest_doubles", 0, "value"),
         "largest_doubles has not the number form"),
        ("energy as a string", rhf, quoted("results", "cc", "ccsd", "same_spin", "value"), "same_spin has not the number form"),
        ("threshold as a string", rhf, quoted("thresholds", "cc_metric"), "cc_metric has not the number form"),
        ("level as a string", rohf, quoted("results", "cc", "semicanonical", "beta", "virtual_energies", "values", 0),
         "has not the number form"),
        ("energy as a string in binary32", single, quoted("results", "cc", "triples", "fock", "value"),
         "fock has not the number form"),
        ("energy as a number in binary128", quadruple, quoted("results", "cc", "triples", "fock", "value"),
         "fock has not the number form"),
        ("norm as a number in mpfr", mpfr, quoted("results", "cc", "amplitudes", "singles_norm"), "has not the number form"),
        # Each limit is positive.
        *((f"{key} zero", rhf, lambda d, k=key: d["thresholds"].update({k: zero}), f"{key} is not positive")
          for key in ("cc_residual", "cc_energy_change", "cc_metric", "cc_forbidden")),
        ("resolution zero", rohf, every(put("reference_checks.spectrum.resolution.value", zero),
                                        put("reference_checks.spectrum.gate.value", number(repr(4 * float(
                                            cc(rohf.archive)["reference_checks"]["spectrum"]["defect"]["value"].text))))),
         "the resolution is not positive"),
        ("sign of the resolution", rhf, unsafe_resolution, "the resolution is not positive"),
        ("stationarity limit zero", rohf, put("reference_checks.stationarity.limit.value", zero),
         "the stationarity limit is not positive"),
        ("sign of the stationarity limit", rohf, scale("reference_checks.stationarity.limit", -1),
         "the stationarity limit is not positive"),
        ("reduction_limit zero", rohf, put("semicanonical.beta.reduction_limit.value", zero),
         "the reduction_limit of beta is not positive"),
        ("reduction_limit of 1 hartree", rohf, put("semicanonical.alpha.reduction_limit.value", number("1.0")),
         "the reduction_limit of alpha is not that of its levels"),
        ("reduction_limit", rohf, scale("semicanonical.beta.reduction_limit", 1.001),
         "the reduction_limit of beta is not that of its levels"),
        ("smaller reduction_limit", rohf, scale("semicanonical.beta.reduction_limit", 0.999),
         "the reduction_limit of beta is not that of its levels"),
        # Sums smaller than the spacing at one hartree.
        ("sign of the connected triples of Li", single, scale("triples.connected", -1), "the parts of the triples"),
        # The reference.
        ("negative defect", rhf, scale("reference_checks.spectrum.defect", -1), "the gate is not"),
        ("scale below one", rhf, spectrum_scale, "the gate is not"),
        ("stationarity scale below one", rhf, lambda d: stationary_scale(d, 0.5), "the stationarity limit is not"),
        ("gate", rhf, scale("reference_checks.spectrum.gate", 2), "the gate is not"),
        ("resolution and gate", rhf, every(scale("reference_checks.spectrum.resolution", 2),
                                           scale("reference_checks.spectrum.gate", 2)), "the resolution is not"),
        ("stationarity limit", rhf, scale("reference_checks.stationarity.limit", 2), "the stationarity limit is not"),
        ("stationarity", rohf, put("reference_checks.stationarity.blocks.beta_closed_open", hartree), "above the stationarity"),
        ("blocks of another method", uhf, lambda d: at("reference_checks.stationarity.blocks")(d)[0].update(
            blocks=cc(rohf.archive)["reference_checks"]["stationarity"]["blocks"]), "stationarity.blocks has wrong"),
        ("metric", rhf, put("reference_checks.metric_defect.scf.beta", number("1e-3")), "the scf metric is above"),
        ("semicanonical metric", rohf, put("reference_checks.metric_defect.semicanonical.alpha", number("1e-3")),
         "the semicanonical metric is above"),
        ("semicanonical metric missing", rhf, lambda d: cc(d)["reference_checks"]["metric_defect"].pop("semicanonical"),
         "metric_defect has wrong members"),
        ("semicanonical metric for UHF", uhf, put("reference_checks.metric_defect.semicanonical", {}), "metric without ROHF"),
        ("negative fock_coupling", rhf, put("reference_checks.fock_coupling.beta.value", number("-1e-12")),
         "a negative fock_coupling"),
        ("semicanonical for UHF", uhf, put("semicanonical", {}), "orbitals without ROHF"),
        ("frozen orbitals", rhf, put("alpha.frozen", [zero]), "the frozen orbitals"),
        ("frozen orbitals above the occupied ones", rohf, put("beta.frozen", [number("4")]), "the frozen orbitals"),
        ("one more frozen orbital", rohf, put("beta.frozen", [number("0"), number("1")]), "the frozen orbitals"),
        ("active occupied orbitals", uhf, put("alpha.active_occupied", number("5")), "the active orbitals"),
        ("active orbitals", rhf, put("beta.active_virtual", number("18")), "the active orbitals"),
        ("gap null", rhf, put("alpha.gap", None), "alpha gap is null"),
        ("freeze_gap without a core", rhf, put("beta.freeze_gap", hartree), "beta freeze_gap is null"),
        ("gap below the gate", rhf, put("beta.gap", {"value": number("1e-7"), "unit": "hartree"}), "not above the gate"),
        ("a level above the scale", rohf, put("semicanonical.alpha.occupied_energies.values.0", number("-99.0")),
         "above the scale"),
        ("number of levels", rohf, lambda d: cc(d)["semicanonical"]["beta"]["virtual_energies"]["values"].pop(),
         "semicanonical energies"),
        ("shape of the levels", rohf, put("semicanonical.beta.virtual_energies.shape", [number("3")]),
         "semicanonical energies"),
        ("unit of the levels", rohf, put("semicanonical.beta.virtual_energies.unit", "ev"), "semicanonical energies"),
        ("gap unlike the levels", rohf, shift("beta.gap", 1e-9), "the gap of beta"),
        ("reduction", rohf, put("semicanonical.beta.reduction_defect.value", number("1e-3")), "the reduction of beta"),
        ("defect unlike the reduction", rohf, put("reference_checks.spectrum.defect.value", number("1e-16")),
         "not the larger reduction defect"),
        # Against the archive. The record of the run stays consistent.
        ("frozen orbital of another number", rohf, put("alpha.frozen", [number("1")]), "discrete results differ at orbitals"),
        ("plan", rhf, put("memory.planned_bytes.ccsd", number("8")), "discrete results differ at cc.memory"),
        ("detected group", rhf, lambda d: d["results"]["symmetry"].update(detected_group="Cs"), "at symmetry.detected_group"),
        ("doubles norm", rohf, shift("amplitudes.doubles_norm", 1e-9), "doubles_norm differs"),
        ("singles norm", rohf, shift("amplitudes.singles_norm", 1e-9), "singles_norm differs"),
        ("fock_coupling", rohf, shift("reference_checks.fock_coupling.alpha", 1e-9), "alpha fock_coupling differs"),
        ("scale", rhf, stationary_scale, "stationarity.scale differs"),
        ("freeze_gap", rohf, shift("alpha.freeze_gap", 1e-9), "alpha freeze_gap differs"),
        ("two levels", rohf, two_levels, "beta virtual_energies"),
    ]
    for name, run, change, text in changes:
        message = run.verdict(change)
        check(f"cc: changed {name} detected", message is not None and text in message, str(message))
    # An ill-conditioned overlap widens cc_metric, not the limit of the reduction. Both records are
    # changed alike, so that only the checks of one run can object.
    wide = threshold("cc_metric", 8)
    beta = "semicanonical.beta.reduction_"
    limit = float(cc(rohf.archive)["semicanonical"]["beta"]["reduction_limit"]["value"].text)
    between = {"value": number(repr(4 * limit)), "unit": "hartree"}
    for what, change, text in (
            ("alone", wide, None),
            ("with the reduction limit", every(wide, scale(beta + "limit", 8)), "the reduction_limit of beta is not that"),
            ("a defect between both limits", every(wide, put(beta + "defect", between)), "the reduction of beta"),
            ("below 32 K e", threshold("cc_metric", 0.5), "the metric limit is below")):
        message = rohf.verdict(change, saved=rohf.changed(change))
        check(f"cc: wider cc_metric {what}", message is None if text is None else
              message is not None and text in message, str(message))
    message = mpfr.verdict(put("ccsd.same_spin.value", "1.0e-01"))
    check("cc: a part of CCSD in mpfr", message is not None and "the parts of CCSD" in message, str(message))

    # A new default passes every check of one run; the archive tells.
    def residual_limit(d: dict) -> None:
        threshold("cc_residual", 1.01)(d)
        d["input"]["numerics"]["thresholds"]["cc_residual"] = d["thresholds"]["cc_residual"]
    message = rhf.verdict(residual_limit)
    check("cc: residual threshold against the archive", message is not None and "threshold cc_residual" in message, str(message))
    # The boundary is a relative 2^-20.
    for key in ("cc_residual", "cc_energy_change", "cc_metric"):
        for power, text in ((-21, None), (-19, f"threshold {key}")):
            for sign in (1, -1):
                message = rhf.verdict(threshold(key, 1 + sign * 2.0 ** power))
                check(f"cc: {key} changed by {sign} * 2^{power}", message is None if text is None else
                      message is not None and text in message, str(message))
    del_diagnostic = lambda d: (put("amplitudes.t1_diagnostic", None)(d),  # noqa: E731
                                put("amplitudes.singles_norm", zero)(d))
    message = raises(lambda: cc_checks.check_cc(rhf.case, types.SimpleNamespace(
        document=rhf.changed(lambda d: None), side_car_directory=rhf.files),
                                                rhf.changed(del_diagnostic)), DocumentError)
    check("cc: a null in the archive", message is not None and "must be null" not in message, str(message))

    # Energies against other archives and published values: the run and its archive
    # carry the same change, so that only the third number can tell.
    def moved(amount: float, correction: float = 0.0):
        """All energies of CCSD, and the correction, moved consistently."""
        def change(d: dict) -> None:
            for path in ("ccsd.singles", "ccsd.correlation", "ccsd.total", "triples.total"):
                shift(path, amount)(d)
            for path in ("triples.connected", "triples.correction", "triples.total"):
                shift(path, correction)(d)
            total = float(cc(d)["ccsd"]["correlation"]["value"].text)
            rows = cc(d)["solver"]["history"]
            for row in rows[-2:]:
                shifted(row["correlation_energy"], "value", amount)
            shifted(rows[-2]["energy_change"], "value", amount)
            check("cc: moved energy", abs(float(rows[-1]["correlation_energy"]["value"].text) - total) < 1e-12)
        return change

    for name, run, change, text in (
            ("two formulations", runs["cc-water-r-blocks"], moved(1e-9), "differs from cc-water-r-triples"),
            ("spins of two formulations", runs["cc-water-r-blocks"],
             every(shift("ccsd.same_spin", 1e-9), shift("ccsd.opposite_spin", -1e-9)), "ccsd.same_spin differs from"),
            ("triples of two formulations", runs["cc-water-r-blocks"], moved(0, 1e-9), "triples.correction differs from"),
            ("full CI, singlet", h2, moved(1e-9), "not full CI"),
            ("full CI, triplet", triplet, moved(1e-9), "not full CI"),
            ("triples of two electrons", h2, moved(0, 1e-30), "triples of two electrons"),
            ("published CCSD", ch2, moved(-1e-6), "is not the published -39.044087"),
            ("published CCSD(T)", ch2, moved(0, 6e-7), "is not the published -39.045856"),
            ("side of full CI", stretched, moved(0, 5e-3), "other side of full CI")):
        message = run.verdict(change, saved=run.changed(change))
        check(f"cc: {name}", message is not None and text in message, str(message))

    # The Hartree-Fock side-cars of the run.
    same = lambda d: None  # noqa: E731
    for label, run, name in (("rhf", rhf, "spatial"), ("uhf", uhf, "beta"), ("rohf", rohf, "spatial")):
        file = f"input.coefficients_{name}.bin"
        for what in ("missing", "one byte"):
            directory = SCRATCH / f"{label}-{what.replace(' ', '-')}"
            shutil.copytree(run.files, directory)
            check(f"cc: files of {label}", run.verdict(same, files=directory) is None)
            if what == "missing":
                (directory / file).unlink()
            else:
                data = bytearray((directory / file).read_bytes())
                data[100] ^= 1
                (directory / file).write_bytes(data)
            message = run.verdict(same, files=directory)
            check(f"cc: coefficient file of {label}, {what}", message is not None and f"orbitals.{name}.coefficients" in message
                  and ("missing" if what == "missing" else "SHA-256") in message, str(message))
    directory = SCRATCH / "complex"
    shutil.copytree(rhf.files, directory)
    data = (directory / "input.coefficients_spatial.bin").read_bytes()
    twice = side_car(directory, "twice.bin", data * 2, "binary64", [24, 24], True) | {"unit": "dimensionless"}

    def orbitals(d: dict) -> dict:
        return d["results"]["orbitals"]
    for name, run, change, text in (
            ("no orbitals", rhf, lambda d: d["results"].pop("orbitals"), "KeyError('orbitals')"),
            ("no coefficients", rhf, lambda d: orbitals(d)["spatial"].pop("coefficients"), "KeyError('coefficients')"),
            ("orbitals of beta left out", uhf, lambda d: orbitals(d).pop("beta"), "results.orbitals has wrong members"),
            ("orbitals of another method", rhf, lambda d: orbitals(d).update(alpha=orbitals(d)["spatial"]),
             "results.orbitals has wrong members"),
            ("density of alpha left out", rohf, lambda d: d["results"]["densities"].pop("alpha"),
             "results.densities has wrong members"),
            ("densities of spins for RHF", rhf, lambda d: d["results"]["densities"].update(
                alpha=d["results"]["densities"]["total"]), "results.densities has wrong members"),
            ("shape of the coefficients", rhf, lambda d: orbitals(d)["spatial"]["coefficients"].update(
                shape=[number("12"), number("48")]), "orbitals.spatial.coefficients has another form"),
            ("unit of a density", rhf, lambda d: d["results"]["densities"]["total"].update(unit="hartree"),
             "densities.total has another form"),
            ("complex coefficients", rhf, lambda d: orbitals(d)["spatial"].update(coefficients=twice),
             "orbitals.spatial.coefficients has another form"),
            ("type of the coefficients", rhf, lambda d: orbitals(d)["spatial"]["coefficients"].update(
                element_type="binary32", shape=[number("24"), number("48")]), "the file holds binary32")):
        message = run.verdict(change, files=directory if run is rhf else None)
        check(f"cc: {name}", message is not None and text in message, str(message))

    # The echo of `cc`, and the thresholds.
    def echo(key: str, value):
        return lambda d: d["input"]["cc"].update({key: value})
    text = "input"
    for key, value in (("model", "ccsd"), ("formulation", "auto"), ("frozen_core", number("1")),
                       ("max_iterations", number("300")), ("diis_size", number("7")), ("memory_mib", number("511"))):
        document = rhf.changed(echo(key, value))
        difference = first_difference(document["input"], expected_echo(rhf.case, rhf.scalar, output=rhf.archive))
        check(f"cc: echo of {key}", difference == f"cc.{key}", str(difference))
    check("cc: default of max_iterations in mpfr", integer_value(expected_echo(
        mpfr.case, mpfr.scalar, output=mpfr.archive)["cc"]["max_iterations"]) == 300)
    for name, change, text in (
            ("threshold missing", lambda d: d["thresholds"].pop("cc_metric"), "threshold keys"),
            ("threshold not positive", lambda d: d["thresholds"].update(cc_residual=zero), "must be finite and positive"),
            ("record of the run", put("model", "ccsd"), "differ from the echo")):
        message = rhf.echo_verdict(change)
        check(f"cc: {name}, echo", message is not None and text in message, str(message))
    changed = rhf.changed(threshold("cc_residual", 2))
    difference = first_difference(changed["input"], expected_echo(rhf.case, rhf.scalar, output=changed))
    check("cc: residual threshold unlike the echo", difference == "numerics.thresholds.cc_residual", str(difference))
    check("cc: unknown control", raises(lambda: cc_checks.cc_echo({"core": 1}, "rhf", rhf.scalar), DocumentError) is not None)

    # The archive of an RHF run with symmetry off has nulls.
    off = rhf.changed(lambda d: None)
    off["input"]["symmetry"]["enabled"] = False
    off["thresholds"]["cc_forbidden"] = None
    message = raises(lambda: cc_checks.check_record(off, rhf.scalar), DocumentError)
    check("cc: forbidden amplitudes with symmetry off", message is not None and "without symmetry" in message, str(message))
    cc(off)["symmetry"] = None
    check("cc: symmetry off", raises(lambda: cc_checks.check_record(off, rhf.scalar), DocumentError) is None)
    off["results"]["symmetry"] |= {"enabled": False, "selection": "off"}
    case = Tree(ROOT / "regressions").load_case("cc-water-r-triples")
    case.input["symmetry"] = {"enabled": False}
    message = raises(lambda: expected_echo(case, rhf.scalar, output=off), DocumentError)
    check("cc: echo with symmetry off", message is None, str(message))


def rohf_mp2(archive: dict, scalar) -> dict:
    """The archive of `mahoqc-cc` for an ROHF reference as an output of `mahoqc-mp2`: the reference
    is the same record in both; the energies are made up and consistent."""
    form = (lambda x: number(repr(x))) if scalar.name in ("binary32", "binary64") else repr
    d = copy.deepcopy(archive)
    cc, thresholds = d["results"].pop("cc"), d["thresholds"]
    core = d["input"].pop("cc")["frozen_core"]
    d["input"]["mp2"] = {"frozen_core": core, "memory_mib": number("512")}
    d["warnings"] = list(mp2_checks.WARNINGS)
    spectrum = cc["reference_checks"]["spectrum"]
    parts = {"alpha_alpha": -0.25, "beta_beta": -0.125, "same_spin": -0.375, "opposite_spin": -0.5,
             "singles": -2.0 ** -40, "alpha_singles": -2.0 ** -41, "beta_singles": -2.0 ** -41,
             "correlation": -0.875 - 2.0 ** -40}
    parts["total"] = float(exact.real_of_json(d["results"]["energy"]["total"]["value"])) + parts["correlation"]
    d["results"]["mp2"] = {k: {"value": form(x), "unit": "hartree"} for k, x in parts.items()} | {
        k: cc[k] for k in ("alpha", "beta", "reference_checks", "semicanonical")} | {
        "canonical_defect": copy.deepcopy(spectrum["defect"]),
        "blocks": {k: number("1") for k in ("candidates", "forbidden", "transformed", "batch_width", "peak_payload_bytes")}}
    gate = spectrum["gate"]["value"]
    for key in [k for k in thresholds if k.startswith("cc_")]:
        if key != "cc_metric":
            del thresholds[key]
    thresholds |= {"mp2_metric": thresholds.pop("cc_metric"), "mp2_gap": gate,
                   "mp2_resolution": spectrum["resolution"]["value"],
                   "mp2_denominator": form(2 * float(exact.real_of_json(gate)))}
    return d


def test_mp2_checks() -> None:
    """The checks of ROHF results of `mahoqc-mp2` (regression-harness.md, "MP2 checks")."""
    tree = Tree(ROOT / "regressions")
    case = tree.load_case("cc-nh2-rohf-core")
    scalar = exact.parse_scalar_tag("binary64")
    archive = rohf_mp2(load_file(case.self_reference_path("binary64")), scalar)
    lithium = tree.load_case("cc-li-rohf-binary128")
    single = exact.parse_scalar_tag("binary32")
    message = raises(lambda: mp2_checks.check_record(
        rohf_mp2(load_file(lithium.self_reference_path("binary32")), single), single), DocumentError)
    check("mp2: binary32 record", message is None, str(message))

    def mp2(d: dict) -> dict:
        return d["results"]["mp2"]

    def verdict(change, saved=lambda d: None, files: Path | None = None) -> str | None:
        document, reference = copy.deepcopy(archive), copy.deepcopy(archive)
        change(document)
        saved(reference)
        result = types.SimpleNamespace(document=document, side_car_directory=files or case.self_reference_files("binary64"))
        run = types.SimpleNamespace(external=None)
        return raises(lambda: mp2_checks.check_mp2(run, result, reference), DocumentError)

    def put(key: str, x: float):
        return lambda d: mp2(d)[key].update(value=number(repr(x)))

    def add(amount: float, *keys: str):
        def change(d: dict) -> None:
            for key in keys:
                shifted(mp2(d)[key], "value", amount)
        return change

    def every(*changes):
        def change(d: dict) -> None:
            for one in changes:
                one(d)
        return change

    message = verdict(lambda d: None)
    check("mp2: record against itself", message is None, str(message))
    coupling = float(mp2(archive)["reference_checks"]["fock_coupling"]["beta"]["value"].text)
    bound = coupling ** 2 / float(mp2(archive)["beta"]["gap"]["value"].text)
    hartree_fock = float(archive["results"]["energy"]["total"]["value"].text)

    def singles(alpha: float, beta: float):
        """Other singles, with the sums that follow."""
        both = alpha + beta
        return every(put("alpha_singles", alpha), put("beta_singles", beta), put("singles", both),
                     put("correlation", -0.875 + both), put("total", hartree_fock + (-0.875 + both)))
    for name, change, text in (
            ("singles missing in the correlation energy", every(put("correlation", -0.875 + 1e-9), put("singles", -1e-9)),
             "the parts of"),
            ("correlation without singles", every(put("alpha_singles", -1e-9), put("singles", -1e-9 - 2.0 ** -41)),
             "the parts of the correlation energy"),
            ("total without the correlation", lambda d: mp2(d).update(total=d["results"]["energy"]["total"]),
             "the total energy"),
            ("total without singles", add(1e-9, "total"), "the total energy"),
            ("same_spin", add(1e-9, "same_spin"), "the parts of same_spin"),
            ("singles of one spin", add(-1e-9, "alpha_singles"), "the parts of the singles"),
            ("a positive part", every(put("beta_beta", 0.125), put("same_spin", -0.125), put("correlation", -0.625 - 2.0 ** -40),
                                      add(0.25, "total")), "beta_beta is positive"),
            ("positive singles", singles(2.0 ** -41, -2.0 ** -41), "alpha_singles is positive"),
            ("singles at the bound", singles(-2.0 ** -41, -0.999 * bound), None),
            ("singles above the bound", singles(-2.0 ** -41, -1.001 * bound), "the singles of beta are above the bound"),
            ("singles left out", lambda d: mp2(d).pop("singles"), "results.mp2 has wrong members"),
            ("no semicanonical orbitals", lambda d: mp2(d).pop("semicanonical"), "results.mp2 has wrong members"),
            ("a warning left out", lambda d: d["warnings"].pop(), "the warning"),
            ("a warning twice", lambda d: d["warnings"].append(d["warnings"][0]), "the warning"),
            ("canonical defect", put("canonical_defect", 1e-9), "defect of the spectrum has two values"),
            ("gap limit", lambda d: d["thresholds"].update(mp2_gap=number("1e-5")), "gate of the spectrum has two values"),
            ("resolution", lambda d: d["thresholds"].update(mp2_resolution=number("1e-5")), "resolution of the spectrum"),
            ("denominator", lambda d: d["thresholds"].update(mp2_denominator=d["thresholds"]["mp2_gap"]), "is not twice"),
            ("denominator null", lambda d: d["thresholds"].update(mp2_denominator=None), None),
            ("metric limit", lambda d: d["thresholds"].update(mp2_metric=number("1e-16")), "MP2: the"),
            ("a number as a string", lambda d: mp2(d)["singles"].update(value="0.0"), "the number form"),
            ("a check of the reference", lambda d: mp2(d)["reference_checks"].pop("spectrum"), "MP2: reference_checks has wrong"),
            ("a frozen orbital more", lambda d: mp2(d)["beta"].update(frozen=[number("0"), number("1")]), "the frozen orbitals")):
        message = verdict(change)
        check(f"mp2: {name}", message is None if text is None else message is not None and text in message, str(message))
    # No single without an active occupied orbital.
    message = verdict(lambda d: mp2(d)["alpha"].update(active_occupied=number("0")))
    check("mp2: active orbitals", message is not None and "the active orbitals of alpha" in message, str(message))
    # Against the archive.
    level = lambda d: shifted(mp2(d)["reference_checks"]["fock_coupling"]["alpha"], "value", 1e-9)  # noqa: E731
    message = verdict(level)
    check("mp2: coupling of the archive", message is not None and "alpha fock_coupling differs" in message, str(message))
    check("mp2: the same change in both", verdict(level, level) is None)
    message = verdict(lambda d: None, files=SCRATCH)
    check("mp2: files of the run", message is not None and "missing" in message, str(message))
    # RHF and UHF have neither the members nor the warnings.
    closed = tree.load_case("mp2-rhf-water-core")
    plain = load_file(closed.self_reference_path("binary64"))
    check("mp2: RHF archive", raises(lambda: mp2_checks.check_record(plain, scalar), DocumentError) is None)
    for name, change, text in (
            ("singles of RHF", lambda d: mp2(d).update(singles=mp2(d)["total"]), "wrong members"),
            ("reference of RHF", lambda d: mp2(d).update(reference_checks=None), "wrong members"),
            ("warning of RHF", lambda d: d["warnings"].append(mp2_checks.WARNINGS[1]), "the warning")):
        other = copy.deepcopy(plain)
        change(other)
        message = raises(lambda: mp2_checks.check_record(other, scalar), DocumentError)
        check(f"mp2: {name}", message is not None and text in message, str(message))
        # The echo of a stored or new output runs the same checks.
        message = raises(lambda: expected_echo(closed, scalar, output=other), DocumentError)
        check(f"mp2: {name}, echo", message is not None and text in message, str(message))



def test_mp2_gradient_files() -> None:
    """The packed files of `mahoqc-mp2-gradient` against the output and the archive (regression-harness.md,
    "Files of MP2 gradients"), with the archives of two cases."""
    tree = Tree(ROOT / "regressions")
    for name, tag in (("mp2-grad-rohf-nh2-core", "binary64"), ("mp2-grad-uhf-nh2-types", "binary128"),
                      ("mp2-grad-rhf-water-core", "binary64"), ("mp2-grad-uhf-nh2-types", "binary64")):
        case, scalar = tree.load_case(name), exact.parse_scalar_tag(tag)
        archive, stored = load_file(case.self_reference_path(tag)), case.self_reference_files(tag)

        def verdict(change=lambda d: None, files: Path = stored) -> str | None:
            document = copy.deepcopy(archive)
            change(document["results"]["mp2_gradient"]["density"])
            result = types.SimpleNamespace(document=document, side_car_directory=files)
            return raises(lambda: mp2_gradient_checks.check_files(result, archive, stored), DocumentError)

        def expect(what: str, message: str | None, text: str | None) -> None:
            check(f"mp2 gradient files, {name}: {what}",
                  message is None if text is None else message is not None and text in message, str(message))
        expect("the archive against itself", verdict(), None)
        if tag == "binary128":
            expect("a whole trace", verdict(lambda d: d["order_two"]["unrelaxed"]["whole_trace"].update(value="72.1")),
                   "two_particle_unrelaxed: a trace")
            expect("other occupations", verdict(lambda d: d["natural_occupations"]["relaxed"]["alpha"]["values"].pop(0)),
                   "relaxed_mo: a trace")
            expect("a file less", verdict(lambda d: d["side_cars"].pop("relaxed_mo")), "other packed files")
            continue
        node = archive["results"]["mp2_gradient"]["density"]["side_cars"]["two_particle_relaxed"]
        data = (stored / node["file"]).read_bytes()
        if name == "mp2-grad-uhf-nh2-types":
            # The largest element off the diagonal of the mixed block: its sign changes no trace and no norm of a file.
            flipped, folder = bytearray(data), SCRATCH / "sign"
            struct.pack_into("<d", flipped, 8 * 1423, -struct.unpack_from("<d", data, 8 * 1423)[0])
            shutil.copytree(stored, folder)
            (folder / node["file"]).write_bytes(flipped)
            digest = hashlib.sha256(flipped).hexdigest()
            expect("a sign", verdict(lambda d: d["side_cars"]["two_particle_relaxed"].update(sha256=digest), folder),
                   "two_particle_relaxed minus two_particle_unrelaxed: the norm of spin block 1")
            continue
        expect("missing files", verdict(files=SCRATCH), "missing")
        n = int(node["packing"]["orbitals"].text)
        pairs = n * (n - 1) // 2
        # The amplitude of the first excitation of opposite spins lies off the diagonal; the last number of the file is on it.
        mixed = pairs * (pairs + 1) // 2
        largest = max(range(mixed, mixed + 5000), key=lambda i: abs(struct.unpack_from("<d", data, 8 * i)[0])
                      if any(j * (j + 1) // 2 <= i - mixed < j * (j + 1) // 2 + j for j in range(1, 100)) else 0)
        for what, place, change, text in (("an element off the diagonal", largest, 1e-6, "the norm of spin block 1"),
                                          ("rounding", largest, 1e-13, None),
                                          ("an element on the diagonal", len(data) // 8 - 1, 1e-6, "a trace")):
            folder = SCRATCH / f"{name}-{place}-{change}"
            shutil.copytree(stored, folder)
            changed = bytearray(data)
            struct.pack_into("<d", changed, 8 * place, struct.unpack_from("<d", data, 8 * place)[0] + change)
            (folder / node["file"]).write_bytes(changed)
            expect(f"{what}, old checksum", verdict(files=folder), "SHA-256")
            digest = hashlib.sha256(changed).hexdigest()
            expect(what, verdict(lambda d: d["side_cars"]["two_particle_relaxed"].update(sha256=digest), folder), text)



def test_cc_gradient_files() -> None:
    """The same for `mahoqc-cc-gradient`: its packed files and the norms of its multipliers against the archive."""
    case = Tree(ROOT / "regressions").load_case("cc-grad-rohf-nh2-core")
    archive, stored = load_file(case.self_reference_path("binary64")), case.self_reference_files("binary64")

    def verdict(change=lambda d: None, files: Path = stored) -> str | None:
        document = copy.deepcopy(archive)
        change(document["results"]["cc_gradient"])
        return raises(lambda: cc_gradient_checks.check_files(
            types.SimpleNamespace(document=document, side_car_directory=files), archive, stored), DocumentError)
    check("cc gradient files: the archive against itself", verdict() is None, str(verdict()))
    node = archive["results"]["cc_gradient"]["density"]["side_cars"]["two_particle_relaxed"]
    data = bytearray((stored / node["file"]).read_bytes())
    folder = SCRATCH / "cc-element"
    shutil.copytree(stored, folder)
    struct.pack_into("<d", data, len(data) - 8, struct.unpack_from("<d", data, len(data) - 8)[0] + 1e-6)
    (folder / node["file"]).write_bytes(data)
    digest = hashlib.sha256(data).hexdigest()
    for what, change, files, text in (
            ("a norm of the multipliers", lambda r: r["multipliers"].update(singles_norm=number("0.5")), stored, "singles_norm"),
            ("a file less", lambda r: r["density"]["side_cars"].pop("relaxed_mo"), stored, "other packed files"),
            ("missing files", lambda r: None, SCRATCH, "missing"),
            ("an element", lambda r: r["density"]["side_cars"]["two_particle_relaxed"].update(sha256=digest), folder, "a trace")):
        message = verdict(change, files)
        check(f"cc gradient files: {what}", message is not None and text in message and "MP2" not in message, str(message))


def test_cc_run() -> None:
    """run-regression with a program that prints a stored document: the exit status,
    `not_converged` as an expected error, and the comparisons in one report."""
    tree = ROOT / "regressions"
    exhausted, water = "cc-water-rhf-exhausted", "cc-water-r-ccsd"
    archive = load_file(tree / "M000009" / water / "self-reference.binary64.json")
    error = {key: copy.deepcopy(archive[key]) for key in ("schema", "input", "provenance")}
    error |= {"status": "error", "warnings": [], "error": {
        "kind": "not_converged", "location": None,
        "message": "Detected group: C2v; CCSD did not converge after 5 evaluations: energy change -4.5e-04 hartree, "
                   "residual 1.6e-03 hartree"}}

    def report(name: str, document: dict, status: int, tag: str = "binary64") -> tuple[int, str]:
        """The program writes the side-cars of the archive beside its input."""
        (SCRATCH / "output.json").write_bytes(dump_bytes(document))
        program, files = SCRATCH / "program", tree / "M000009" / name / f"self-reference.{tag}"
        program.write_text(f"#!{sys.executable}\nimport shutil, sys\n"
                           f"if {files.is_dir()}:\n    shutil.copytree({str(files)!r}, '.', dirs_exist_ok=True)\n"
                           f"sys.stdout.write(open({str(SCRATCH / 'output.json')!r}).read())\nsys.exit({status})\n")
        program.chmod(0o755)
        code, stdout, stderr = tool("run-regression", "--regression-dir", str(tree), "--case", name, "--scalar-type",
                                    tag, "--program", str(program), "--work-dir", str(SCRATCH / "work"))
        return code, stdout + stderr

    def edited(change, source: dict = archive) -> dict:
        document = copy.deepcopy(source)
        change(document)
        return document

    results = lambda d: d["results"]["cc"]  # noqa: E731
    for label, name, document, status, text in (
            ("archive", water, archive, 0, None),
            ("exit status 1", water, archive, 1, "does not agree"),
            ("norm", water, edited(lambda d: shifted(results(d)["amplitudes"], "doubles_norm", 1e-6)), 0, "FAIL  CC:"),
            ("echo", water, edited(lambda d: d["input"]["cc"].update(max_iterations=number("300"))), 0,
             "echo differs at input.cc.max_iterations"),
            ("record", water, edited(lambda d: results(d).pop("memory")), 0, "results.cc has wrong members"),
            ("symmetry", water, edited(lambda d: d["results"]["symmetry"].update(working_group="Cs")), 0,
             "symmetry.working_group"),
            ("not_converged", exhausted, error, 1, None),
            ("not_converged with status 0", exhausted, error, 0, "does not agree"),
            ("success in place of the error", exhausted, archive, 0, "unexpected success"),
            ("message without the residual", exhausted, error | {"error": error["error"] | {
                "message": "CCSD did not converge after 5 evaluations: energy change 0"}}, 1, "residual")):
        code, shown = report(name, document, status)
        check(f"cc run: {label}", (code == 0) == (text is None) and (text is None or text in shown), shown[-1500:])

    # Li in binary32: the tolerance of each quantity, by faults that keep every sum.
    lithium = "cc-li-rohf-binary128"
    source = load_file(tree / "M000009" / lithium / "self-reference.binary32.json")

    def exchanged(d: dict) -> None:
        part = results(d)["ccsd"]
        part["same_spin"], part["opposite_spin"] = part["opposite_spin"], part["same_spin"]

    def no_triples(d: dict) -> None:
        part = results(d)["triples"]
        for key in ("correction", "connected", "singles", "fock"):
            part[key]["value"] = number("0.0")
        part["total"] = copy.deepcopy(results(d)["ccsd"]["total"])

    def every_quantity(d: dict) -> None:
        """Each compared number moved by more than its tolerance and less than 16 times the threshold."""
        parts = results(d)
        for node, amount in ((d["results"]["energy"]["total"], 6e-5), (parts["reference_energy"], 6e-5),
                             *((parts["ccsd"][key], 3e-6) for key in ("singles", "same_spin", "opposite_spin")),
                             (parts["ccsd"]["correlation"], 9e-6), (parts["ccsd"]["total"], 6.9e-5),
                             *((parts["triples"][key], 1e-8) for key in ("connected", "singles", "fock")),
                             (parts["triples"]["correction"], 3e-8), (parts["triples"]["total"], 6.9e-5),
                             *((row["correlation_energy"], 9e-6) for row in parts["solver"]["history"][1:]),
                             (parts["solver"]["history"][1]["energy_change"], 9e-6),
                             *((parts["reference_checks"]["fock_coupling"][s], 4.2e-4) for s in ("alpha", "beta"))):
            shifted(node, "value", amount)
        shifted(parts["amplitudes"], "singles_norm", 8e-4)
        shifted(parts["amplitudes"], "doubles_norm", 6e-5)

    compared = [q["path"] for q in load_file(tree / "M000009" / lithium / "comparison.json")["quantities"] if "tolerance" in q]
    check("cc run: Li, 16 quantities with a tolerance", len(compared) == 16, str(compared))
    for label, change, paths in (
            ("archive", lambda d: None, ()),
            ("spin parts exchanged", exchanged, ("results.cc.ccsd.same_spin", "results.cc.ccsd.opposite_spin")),
            ("no triples", no_triples, ("results.cc.triples.correction", "results.cc.triples.connected")),
            ("singles_norm", lambda d: shifted(results(d)["amplitudes"], "singles_norm", 8e-4),
             ("results.cc.amplitudes.singles_norm",)),
            ("every quantity", every_quantity, compared)):
        code, shown = report(lithium, edited(change, source), 0, "binary32")
        failed = [line.split()[1].rstrip(":") for line in shown.splitlines() if line.startswith("FAIL")]
        check(f"cc run: Li in binary32, {label}", (code == 0) == (not paths) and sorted(failed) == sorted(paths),
              f"{sorted(failed)}\n{shown[-3000:]}")

    # O2 in binary32: a part that is lost in every sum at once, and each quantity moved by
    # about 1.2 times its budget.
    oxygen = "cc-o2-rohf-core"
    source = load_file(tree / "M000009" / oxygen / "self-reference.binary32.json")
    part = lambda group, key: float(source["results"]["cc"][group][key]["value"].text)  # noqa: E731

    def singles(amount: float, d: dict) -> None:
        parts, rows = results(d), results(d)["solver"]["history"]
        for node in (*(parts["ccsd"][key] for key in ("singles", "correlation", "total")), parts["triples"]["total"],
                     *(row["correlation_energy"] for row in rows[1:]), rows[1]["energy_change"]):
            shifted(node, "value", amount)

    def triples(key: str, amount: float, d: dict) -> None:
        for name in (key, "correction", "total"):
            shifted(results(d)["triples"][name], "value", amount)

    def budgets(d: dict) -> None:
        parts, rows = results(d), results(d)["solver"]["history"]
        spins = parts["reference_checks"]["fock_coupling"]
        for node, amount in ((d["results"]["energy"]["total"], 1.8e-3), (parts["reference_energy"], 1.8e-3),
                             (parts["ccsd"]["singles"], 1.9e-5), (parts["ccsd"]["same_spin"], 1.1e-4),
                             (parts["ccsd"]["opposite_spin"], -2.4e-4), (parts["ccsd"]["correlation"], -1.11e-4),
                             (parts["ccsd"]["total"], 1.689e-3), (parts["triples"]["connected"], 4.8e-6),
                             (parts["triples"]["singles"], 3.6e-7), (parts["triples"]["fock"], 3e-7),
                             (parts["triples"]["correction"], 5.46e-6), (parts["triples"]["total"], 1.69446e-3),
                             *((row["correlation_energy"], -1.11e-4) for row in rows[1:]),
                             (rows[1]["energy_change"], -1.11e-4), *((spins[s], 2.5e-4) for s in ("alpha", "beta"))):
            shifted(node, "value", amount)
        shifted(parts["amplitudes"], "singles_norm", 2.2e-4)
        shifted(parts["amplitudes"], "doubles_norm", 1.7e-4)

    ccsd, connected = "results.cc.ccsd.", "results.cc.triples."
    compared = [q["path"] for q in load_file(tree / "M000009" / oxygen / "comparison.json")["quantities"] if "tolerance" in q]
    check("cc run: O2, 16 quantities with a tolerance", len(compared) == 16, str(compared))
    for label, change, paths in (
            ("archive", lambda d: None, ()),
            ("no singles part", lambda d: singles(-part("ccsd", "singles"), d),
             (ccsd + "singles", ccsd + "correlation", ccsd + "total", connected + "total")),
            ("spin parts exchanged", exchanged, (ccsd + "same_spin", ccsd + "opposite_spin")),
            ("no triples", no_triples, [connected + key for key in results(source)["triples"]]),
            ("no singles part of the triples", lambda d: triples("singles", -part("triples", "singles"), d),
             (connected + "singles", connected + "correction")),
            ("no Fock part of the triples", lambda d: triples("fock", -part("triples", "fock"), d),
             (connected + "fock", connected + "correction")),
            # docs/verification/cc.md, "Part G": the share of equal spins.
            ("no Fock part of equal spins", lambda d: triples("fock", 7.6e-5, d),
             (connected + "fock", connected + "correction")),
            ("every quantity", budgets, compared)):
        code, shown = report(oxygen, edited(change, source), 0, "binary32")
        failed = [line.split()[1].rstrip(":") for line in shown.splitlines() if line.startswith("FAIL")]
        check(f"cc run: O2 in binary32, {label}", (code == 0) == (not paths) and sorted(failed) == sorted(paths),
              f"{sorted(failed)}\n{shown[-3000:]}")


# ---------------------------------------------------------------------------
# Comparison


def comparison(*quantities: tuple[str, dict]) -> object:
    entries = [{"path": path, "tolerance": tolerance, "justification": "test"} for path, tolerance in quantities]
    return parse_comparison({"schema": {"name": "mahoqc-comparison", "version": number("1")},
                             "program": "mahoqc-fake", "speed": "fast", "quantities": entries}, "test")


def absolute(value: str, unit: str = "hartree") -> dict:
    return {"kind": "convergence", "unit": unit, "absolute": {"binary64": value, "mpfr-256": value}}


def relative(value: str, unit: str = "hartree") -> dict:
    return {"kind": "floating_point", "unit": unit, "relative": {"binary64": value, "mpfr-256": value}}


def output(results: dict, tag: str = "mpfr-256") -> dict:
    """An output document. The default type is mpfr, whose inline values are
    not rounded, so that the decimal boundaries below stay exact."""
    scalar_type = exact.parse_scalar_tag(tag)
    return {"schema": {"name": "mahoqc-output", "version": number("3")}, "status": "success",
            "provenance": {"scalar_type": {"name": scalar_type.name,
                                           "precision_bits": number(str(scalar_type.precision_bits)),
                                           "rounding": "nearest_even"}},
            "results": results}


def energy(text: str, unit: str = "hartree") -> dict:
    return {"value": number(text) if "e" in text and not text.startswith('"') else text, "unit": unit}


def statuses(report) -> list[str]:
    return [result.status for result in report.results]


def test_stored_text_integrity() -> None:
    array = side_car(SCRATCH, "a.txt", b"1e+00 -1e+00\n", "mpfr", [1], True, 256)
    document = output({"nested": [{"array": array}], "basis": {"sha256": "a" * 64}})
    document["provenance"].update(source_revision="a" * 40, constants_set="test")

    def problems() -> list[str]:
        return self_reference_problems(document, "mpfr-256", "stored", None, SCRATCH)

    check("nested MPFR control", not problems(), str(problems()))
    array["shape"] = [number("2")]
    check("stored MPFR lines", any("results.nested[0].array.file: a.txt does not hold 2 lines" in p
                                   for p in problems()))
    array["shape"] = [number("1")]
    array["complex"] = False
    check("stored MPFR fields", any("1 number(s) per line" in p for p in problems()))


def test_m5_stored_preflight() -> None:
    source = ROOT / "regressions"
    tree = SCRATCH / "regressions"
    shutil.copytree(source / "molecules", tree / "molecules")
    launched = SCRATCH / "launched"
    program = SCRATCH / "replay"
    gradient = "grad-rhf-water-sto3g"
    water = "opt-rhf-water-sto3g"
    oh = "opt-uhf-oh-sto3g"

    def exercise(name: str, defect: str = "", diagnostic: str = "") -> None:
        original = source / "M000005" / name
        case = tree / "M000005" / name
        if case.exists():
            shutil.rmtree(case)
        shutil.copytree(original, case)
        path = case / "self-reference.binary64.json"
        files = path.with_suffix("")
        document = load_file(path)
        trajectory = files / "input.trajectory.bin"
        if defect == "gradient diagnostic":
            del document["thresholds"]["gradient_symmetry"]
        elif defect == "optimization diagnostic":
            del document["thresholds"]["energy_resolution"]
        elif defect == "order":
            document["results"]["final_geometry"]["atoms"][0]["element"] = "He"
        elif defect == "directory":
            shutil.rmtree(files)
        elif defect == "missing":
            trajectory.unlink()
        elif defect == "size":
            trajectory.write_bytes(trajectory.read_bytes()[:-1])
        elif defect == "unsafe":
            document["results"]["trajectory"]["file"] = "../input.trajectory.bin"
        elif defect in ("file", "sha256", "shape"):
            del document["results"]["trajectory"][defect]
        elif defect == "digest":
            density = files / "input.density_energy_weighted.bin"
            data = bytearray(density.read_bytes())
            data[0] ^= 1
            density.write_bytes(data)
        path.write_bytes(dump_bytes(document))
        # Replay the undamaged fixture, even when only the stored copy is bad.
        launched.unlink(missing_ok=True)
        program.write_text(f"#!{sys.executable}\nfrom pathlib import Path\nimport sys\n"
                           f"Path({str(launched)!r}).touch()\n"
                           f"sys.stdout.buffer.write(Path({str(original / path.name)!r}).read_bytes())\n")
        program.chmod(0o755)
        for command, extra in (("check-regression-files", ()),
                               ("run-regression", ("--program", str(program), "--scalar-type", "binary64",
                                                   "--work-dir", str(SCRATCH / "runs")))):
            code, out, err = tool(command, "--regression-dir", str(tree), "--case", name, *extra)
            label = f"{command} {name} {defect or 'control'}"
            check(label, code == int(bool(defect)) and diagnostic in out + err and "Traceback" not in err,
                  f"exit {code}: {out}{err}")
            if extra:
                check(label + " launch", launched.exists() == (not defect))

    for name in (gradient, water, oh):
        exercise(name)
    exercise(gradient, "gradient diagnostic", "Invalid effective mahoqc-scf-gradient threshold keys")
    exercise(water, "optimization diagnostic", "Invalid effective mahoqc-optimize threshold keys")
    exercise(water, "order", "Invalid results.final_geometry atom order")
    exercise(oh, "directory", "missing or not a regular file")
    exercise(oh, "missing", "results.trajectory.file: missing or not a regular file")
    exercise(oh, "size", "input.trajectory.bin has")
    exercise(oh, "unsafe", "results.trajectory.file: not a plain file name")
    exercise(oh, "shape", "results.trajectory.shape: a shape")
    for member in ("file", "sha256"):
        exercise(oh, member, f"results.trajectory: a side-car description has the member {member}")
    exercise(gradient, "digest", "SHA-256 of input.density_energy_weighted.bin does not match")


def test_final_geometry_cli() -> None:
    case = ROOT / "regressions/M000005/opt-rhf-water-sto3g"
    files = case / "self-reference.binary64"
    clean = load_file(case / "self-reference.binary64.json")
    paths = [SCRATCH / "output.json", SCRATCH / "reference.json"]
    spec = SCRATCH / "comparison.json"
    shutil.copyfile(case / spec.name, spec)

    def compare(documents: list[dict], label: str, diagnostic: str = "") -> None:
        for path, document in zip(paths, documents):
            path.write_bytes(dump_bytes(document))
        code, out, err = tool("compare-output", str(spec), *map(str, paths), "--output-files", str(files),
                              "--reference-files", str(files), "--json")
        check(label, code == int(bool(diagnostic)) and diagnostic in out and not err
              and json.loads(out)["passed"] == (not diagnostic), f"exit {code}: {out}{err}")

    compare([clean, clean], "geometry control")
    for side in (0, 1):
        for defect in ("wrong", "missing", "absent pair", "echo", "both", "malformed"):
            documents = [copy.deepcopy(clean), copy.deepcopy(clean)]
            final = documents[side]["results"]["final_geometry"]["atoms"][0]
            echo = documents[side]["input"]["system"]["geometry"]["atoms"][0]
            diagnostic = "atom order differs from its input"
            if defect == "wrong":
                final["element"] = "He"
            elif defect == "missing":
                del final["element"]
                diagnostic = "expected an element name"
            elif defect == "absent pair":
                del final["element"], echo["element"]
                diagnostic = "expected an element name"
            elif defect == "echo":
                echo["element"] = "He"
            elif defect == "both":
                final["element"] = echo["element"] = "He"
                diagnostic = "atom order differs between output and reference"
            else:
                echo["element"] = []
                diagnostic = "expected an element name"
            compare(documents, f"geometry side {side} {defect}", diagnostic)


def test_m5_comparisons() -> None:
    tree = Tree(ROOT / "regressions")
    scalar = exact.parse_scalar_tag("binary64")
    for name in ("grad-rohf-oh-sto3g", "opt-rhf-water-sto3g"):
        case = tree.load_case(name)
        reference = load_file(case.self_reference_path(scalar.tag))
        bad = copy.deepcopy(reference)
        del bad["thresholds"]["gradient_symmetry"]
        check(f"{name} missing diagnostic", raises(lambda: expected_echo(case, scalar, output=bad),
                                                   DocumentError) is not None)
    case = tree.load_case("opt-rhf-water-sto3g")
    reference = load_file(case.self_reference_path(scalar.tag))
    bad = copy.deepcopy(reference)
    atoms = bad["results"]["final_geometry"]["atoms"]
    atoms.reverse()
    check("final atom order", raises(lambda: expected_echo(case, scalar, output=bad), DocumentError) is not None)
    atoms.reverse()
    files = case.self_reference_files(scalar.tag)
    check("original geometry", compare_with_self_reference(bad, files, reference, files, case.comparison).passed)
    atoms[0]["position"][0] = number("1")
    check("changed geometry", not compare_with_self_reference(bad, files, reference, files, case.comparison).passed)
    atoms[0]["position"].pop()
    check("short position", raises(lambda: read_quantity(bad["results"]["final_geometry"],
                                                         "results.final_geometry", None), QuantityError) is not None)


def test_oh_density_alignment() -> None:
    document = {"schema": {"name": "mahoqc-comparison", "version": number("1")},
                "program": "mahoqc-scf", "speed": "fast", "density_alignment": "oh_sto3g_azimuth",
                "quantities": [{"path": f"results.densities.{spin}", "justification": "fixture",
                                "tolerance": absolute("3.5e-56", "dimensionless")}
                               for spin in ("total", "alpha", "beta")]}
    spec = parse_comparison(document, "test")
    check("OH alignment requires both spin blocks", raises(lambda: parse_comparison(
        dict(document, quantities=document["quantities"][:2]), "test"), DocumentError))

    def densities(x, y, beta_weight=10, alpha_xy=None):
        # Rank-one transverse beta block, plus an alpha block with mixed
        # transverse/sigma entries to distinguish the two half-turn choices.
        beta_line = (0, 0, x, 0, y, 0)
        ax, ay = (x, y) if alpha_xy is None else alpha_xy
        alpha_line = (10, 0, ax, 0, ay, 0)
        beta = [beta_weight * i * j for j in beta_line for i in beta_line]
        alpha = [10 * i * j for j in alpha_line for i in alpha_line]
        return output({"densities": {
            spin: {"unit": "dimensionless", "shape": [number("6"), number("6")],
                   "values": [f"{value}e-3" for value in matrix]}
            for spin, matrix in (("total", [a + b for a, b in zip(alpha, beta)]),
                                 ("alpha", alpha), ("beta", beta))}})

    unchanged = densities(6, -8)
    report = compare_with_self_reference(unchanged, None, unchanged, None, spec)
    check("OH identical densities have zero distance",
          report.passed and all(result.max_absolute == 0 for result in report.results), str(report.lines()))
    reference = densities(10, 0)
    for x, y in ((6, 8), (6, -8), (0, 10)):
        report = compare_with_self_reference(densities(x, y), None, reference, None, spec)
        check("OH shared rotation passes at MPFR margin", report.passed, str(report.lines()))
    report = compare_with_self_reference(densities(6, -8, beta_weight=5), None, reference, None, spec)
    check("OH half-occupation fails total and beta", statuses(report) == ["fail", "pass", "fail"],
          str(report.lines()))
    # An independent alpha azimuth is not in the shared orbit.
    report = compare_with_self_reference(densities(6, -8, alpha_xy=(8, 6)), None, reference, None, spec)
    check("OH spin blocks require one shared azimuth", statuses(report) == ["fail", "fail", "pass"],
          str(report.lines()))
    report = compare_with_self_reference(densities(6, -8, beta_weight=0), None, reference, None, spec)
    check("OH absent beta line fails", not report.passed and "no occupied transverse beta line" in report.problems[0])


def test_comparison() -> None:
    # Absolute tolerance at the boundary. |-0.750000001 - (-0.75)| is exactly
    # 1e-9, which passes a tolerance of 1e-9. In binary64 arithmetic the
    # difference evaluates to about 1.00000008e-9 and would fail.
    spec = comparison(("results.total_energy", absolute("1e-9")))
    reference = output({"total_energy": energy("-7.5e-01")})
    report = compare_with_self_reference(output({"total_energy": energy("-7.50000001e-01")}), None,
                                         reference, None, spec)
    check("absolute boundary passes", report.passed and statuses(report) == ["pass"], "\n".join(report.lines()))
    report = compare_with_self_reference(output({"total_energy": energy("-7.500000010000001e-01")}), None,
                                         reference, None, spec)
    check("just beyond the absolute boundary fails", not report.passed, "\n".join(report.lines()))
    check("reported distance exact", report.results[0].max_absolute == Fraction(10000001, 10 ** 16))

    # Relative tolerance at the boundary: |2.000000002 - 2| = 2e-9 = 1e-9 * 2.
    spec = comparison(("results.total_energy", relative("1e-9")))
    reference = output({"total_energy": energy("2e+00")})
    report = compare_with_self_reference(output({"total_energy": energy("2.000000002e+00")}), None,
                                         reference, None, spec)
    check("relative boundary passes", report.passed, "\n".join(report.lines()))
    report = compare_with_self_reference(output({"total_energy": energy("2.0000000020000001e+00")}), None,
                                         reference, None, spec)
    check("just beyond the relative boundary fails", not report.passed)
    # A relative tolerance of a zero reference admits only zero.
    reference = output({"total_energy": energy("0e+00")})
    report = compare_with_self_reference(output({"total_energy": energy("1e-300")}), None, reference, None, spec)
    check("relative tolerance of zero reference", not report.passed and report.results[0].relative_text() == "inf")
    report = compare_with_self_reference(output({"total_energy": energy("-0e+00")}), None, reference, None, spec)
    check("negative zero equals zero", report.passed)

    # Both bounds must hold: absolute 1e-3 holds, relative 1e-9 does not.
    both = {"kind": "floating_point", "unit": "hartree", "absolute": {"binary64": "1e-3"},
            "relative": {"binary64": "1e-9"}}
    spec = comparison(("results.total_energy", both))
    report = compare_with_self_reference(output({"total_energy": energy("1.0001e+00")}), None,
                                         output({"total_energy": energy("1e+00")}), None, spec)
    check("both bounds must hold", not report.passed)

    # Complex values: the distance is the modulus. (3e-9, 4e-9) has modulus 5e-9.
    spec = comparison(("results.amplitude", absolute("5e-9")))
    reference = output({"amplitude": {"value": [number("1e+00"), number("0e+00")], "unit": "hartree"}})
    near = output({"amplitude": {"value": [number("1.000000003e+00"), number("4e-09")], "unit": "hartree"}})
    report = compare_with_self_reference(near, None, reference, None, spec)
    check("complex at the boundary passes", report.passed, "\n".join(report.lines()))
    spec = comparison(("results.amplitude", absolute("4.999999999e-9")))
    report = compare_with_self_reference(near, None, reference, None, spec)
    check("complex beyond the boundary fails", not report.passed)
    # Complex mpfr values are strings.
    spec_mp = comparison(("results.amplitude", {"kind": "convergence", "unit": "hartree",
                                                "absolute": {"binary64": "1e-9", "mpfr-256": "1e-70"}}))
    reference = output({"amplitude": {"value": ["1.5e+00", "-2.5e-01"], "unit": "hartree"}}, "mpfr-256")
    report = compare_with_self_reference(reference, None, reference, None, spec_mp)
    check("complex mpfr values equal", report.passed and report.results[0].max_absolute == 0)

    # Inline arrays: element-wise.
    spec = comparison(("results.orbitals", absolute("1e-9")))
    def array(values, shape=None, unit="hartree"):
        shape = shape or [len(values)]
        return {"unit": unit, "shape": [number(str(n)) for n in shape], "values": [number(v) for v in values]}
    reference = output({"orbitals": array(["-5e-01", "2.5e-01"])})
    report = compare_with_self_reference(output({"orbitals": array(["-5.000000001e-01", "2.5e-01"])}), None,
                                         reference, None, spec)
    check("array within tolerance", report.passed)
    report = compare_with_self_reference(output({"orbitals": array(["-5e-01", "2.500000011e-01"])}), None,
                                         reference, None, spec)
    check("array element outside tolerance", not report.passed and report.results[0].outside == 1)

    # Structural differences are failures, not skipped comparisons.
    cases = [
        ("different unit", output({"orbitals": array(["-5e-01", "2.5e-01"], unit="bohr")}), "different unit"),
        ("different shape", output({"orbitals": array(["-5e-01", "2.5e-01", "1e+00"])}), "different shape"),
        ("different dimensions", output({"orbitals": array(["-5e-01", "2.5e-01"], [1, 2])}), "different shape"),
        ("scalar instead of array", output({"orbitals": energy("1e+00")}), "different shape"),
        ("missing result", output({}), "missing"),
    ]
    for label, document, text in cases:
        report = compare_with_self_reference(document, None, reference, None, spec)
        check(f"{label} fails", not report.passed and text in report.results[0].message,
              "\n".join(report.lines()))
    report = compare_with_self_reference(reference, None, output({}), None, spec)
    check("result missing from the reference fails", not report.passed)
    complex_array = {"unit": "hartree", "shape": [number("2")], "complex": True,
                     "values": [[number("-5e-01"), number("0e+00")], [number("2.5e-01"), number("0e+00")]]}
    report = compare_with_self_reference(output({"orbitals": complex_array}), None, reference, None, spec)
    check("complex instead of real fails", not report.passed and "different shape" in report.results[0].message)
    spec_bohr = comparison(("results.orbitals", absolute("1e-9", "bohr")))
    report = compare_with_self_reference(reference, None, reference, None, spec_bohr)
    check("unit of the tolerance differs", not report.passed)
    failed = dict(output({"orbitals": array(["-5e-01", "2.5e-01"])}), status="error")
    check("output with status error fails",
          not compare_with_self_reference(failed, None, reference, None, spec).passed)

    # A higher-precision self reference measures the rounding error of a
    # binary64 output; no verdict. The binary64 value is the decimal text
    # rounded to binary64; Python's float() rounds correctly and is the
    # independent route to that value.
    spec = comparison(("results.total_energy", {"kind": "convergence", "unit": "hartree",
                                                "absolute": {"binary64": "1e-20", "mpfr-256": "1e-70"}}))
    report = compare_with_self_reference(output({"total_energy": energy("-1.1171516e+00")}, "binary64"), None,
                                         output({"total_energy": energy("-1.1171516000000000123e+00")}, "mpfr-256"),
                                         None, spec)
    expected = abs(Fraction(float("-1.1171516")) - Fraction("-1.1171516000000000123"))
    check("rounding error measured", report.kind == ROUNDING_ERROR and report.passed
          and statuses(report) == ["measured"] and report.results[0].max_absolute == expected,
          "\n".join(report.lines()))
    check("rounding error is labelled as such", "not a verification" in "\n".join(report.lines()))
    report = compare_with_self_reference(output({"total_energy": energy("-1.1171516e+00")}, "mpfr-256"), None,
                                         output({"total_energy": energy("-1.1171516e+00")}, "binary64"), None, spec)
    check("lower-precision reference refused", not report.passed)
    # Only a binary64 output is measured against a higher precision.
    report = compare_with_self_reference(output({"total_energy": energy("1e+00")}, "binary32"), None,
                                         output({"total_energy": energy("1e+00")}, "binary64"), None, spec)
    check("binary32 output against binary64 reference refused",
          not report.passed and report.kind != ROUNDING_ERROR, "\n".join(report.lines()))
    report = compare_with_self_reference(output({"total_energy": energy("1e+00")}, "binary32"), None,
                                         output({"total_energy": energy("1e+00")}, "binary32"), None, spec)
    check("scalar type without tolerance fails", not report.passed)

    # External references: the tolerance widened by the rounding of the
    # printed value, which may not exceed the tolerance. "-1.1171516" has 8
    # digits; half a unit in the last is 5e-8, below the tolerance 1e-7.
    spec = comparison(("results.total_energy", absolute("1e-7")))
    external_document = {"schema": {"name": "mahoqc-external-reference", "version": number("1")},
                         "sources": [{"kind": "literature", "reference": "boys-1950", "location": "Table 1",
                                      "quantities": [{"path": "results.total_energy", "value": "-1.1171516",
                                                      "unit": "hartree", "digits_reported": number("8")}]}]}
    quantities = parse_external_reference(external_document, "test", None, {"boys-1950"})
    # |-1.11715175 - (-1.1171516)| = 1.5e-7 = 1e-7 + 5e-8: on the widened boundary.
    report = compare_with_external_reference(output({"total_energy": energy("-1.11715175e+00")}), None,
                                             quantities, spec)
    check("external at the widened boundary passes", report.passed, "\n".join(report.lines()))
    report = compare_with_external_reference(output({"total_energy": energy("-1.1171517500000001e+00")}), None,
                                             quantities, spec)
    check("external beyond the widened boundary fails", not report.passed)
    report = compare_with_external_reference(output({"total_energy": energy("-1.1171516e+00", "bohr")}), None,
                                             quantities, spec)
    check("external with a different unit fails", not report.passed)
    report = compare_with_external_reference(output({"total_energy": energy("-1.1171516e+00")}), None, quantities,
                                             comparison(("results.other", absolute("1e-9"))))
    check("external quantity without a tolerance fails", not report.passed)
    # A value printed more coarsely than the tolerance cannot verify the run,
    # even when the output agrees with it exactly.
    report = compare_with_external_reference(output({"total_energy": energy("-1.1171516e+00")}), None, quantities,
                                             comparison(("results.total_energy", absolute("1e-9"))))
    check("external value coarser than the tolerance fails",
          not report.passed and "half a unit" in "\n".join(report.lines()), "\n".join(report.lines()))
    # The reviewer's case: "-1e+00" with one digit against a tolerance of
    # 1e-9; a value 0.117 away must not pass.
    coarse_document = json.loads(json.dumps(external_document, default=lambda n: int(n.text)))
    coarse_document["sources"][0]["quantities"][0].update(value="-1e+00", digits_reported=number("1"))
    coarse_document["schema"]["version"] = number("1")
    coarse = parse_external_reference(coarse_document, "test", None, {"boys-1950"})
    report = compare_with_external_reference(output({"total_energy": energy("-1.1171516e+00")}, "binary64"), None,
                                             coarse, comparison(("results.total_energy", absolute("1e-9"))))
    check("one-digit external value against 1e-9 fails", not report.passed, "\n".join(report.lines()))
    # The widened relative bound is relative to the reference: "1.00" has
    # half a unit 5e-3; with relative 1e-1 the bound is 0.1 * 1 + 0.005 =
    # 0.105. 1.105 is on it; 1.11 is beyond it, though within 0.1 * 1.11 +
    # 0.005 = 0.116, the bound relative to the output.
    relative_document = json.loads(json.dumps(coarse_document, default=lambda n: int(n.text)))
    relative_document["sources"][0]["quantities"][0].update(value="1.00", digits_reported=number("3"))
    relative_document["schema"]["version"] = number("1")
    one = parse_external_reference(relative_document, "test", None, {"boys-1950"})
    spec = comparison(("results.total_energy", relative("1e-1")))
    report = compare_with_external_reference(output({"total_energy": energy("1.105e+00")}), None, one, spec)
    check("external relative bound at the boundary passes", report.passed, "\n".join(report.lines()))
    report = compare_with_external_reference(output({"total_energy": energy("1.11e+00")}), None, one, spec)
    check("external relative bound is relative to the reference", not report.passed, "\n".join(report.lines()))
    external_document["sources"][0]["quantities"][0]["digits_reported"] = number("9")
    check("digits_reported must match the value",
          raises(lambda: parse_external_reference(external_document, "t", None, {"boys-1950"}), DocumentError))
    external_document["sources"][0]["quantities"][0]["digits_reported"] = number("8")
    check("literature anchor must exist",
          raises(lambda: parse_external_reference(external_document, "t", None, set()), DocumentError))

    # The comparison specification itself.
    def bad_spec(change) -> str | None:
        document = {"schema": {"name": "mahoqc-comparison", "version": number("1")}, "program": "mahoqc-fake",
                    "speed": "fast", "quantities": [{"path": "results.e", "tolerance": absolute("1e-9"),
                                                     "justification": "x"}]}
        change(document)
        return raises(lambda: parse_comparison(document, "t"), DocumentError)
    check("comparison without justification", bad_spec(lambda d: d["quantities"][0].pop("justification")))
    check("comparison with unknown tolerance kind",
          bad_spec(lambda d: d["quantities"][0]["tolerance"].update(kind="tight")))
    check("comparison with negative tolerance",
          bad_spec(lambda d: d["quantities"][0]["tolerance"].update(absolute={"binary64": "-1e-9"})))
    check("comparison without binary64",
          bad_spec(lambda d: d["quantities"][0]["tolerance"].update(absolute={"binary32": "1e-3"})))
    check("comparison with a float-like tolerance key",
          bad_spec(lambda d: d["quantities"][0]["tolerance"].update(absolute={"double": "1e-3"})))
    check("comparison with schema version 2",
          bad_spec(lambda d: d["schema"].update(version=number("2"))))


def test_compare_output_cli() -> None:
    directory = SCRATCH / "cli"
    directory.mkdir()
    spec = {"schema": {"name": "mahoqc-comparison", "version": number("1")}, "program": "mahoqc-fake",
            "speed": "fast", "quantities": [{"path": "results.total_energy", "tolerance": absolute("1e-9"),
                                             "justification": "test"}]}
    (directory / "comparison.json").write_bytes(dump_bytes(spec))
    (directory / "reference.json").write_bytes(dump_bytes(output({"total_energy": energy("-7.5e-01")})))
    (directory / "pass.json").write_bytes(dump_bytes(output({"total_energy": energy("-7.50000001e-01")})))
    (directory / "fail.json").write_bytes(dump_bytes(output({"total_energy": energy("-7.5000001e-01")})))
    code, stdout, _ = tool("compare-output", str(directory / "comparison.json"), str(directory / "pass.json"),
                           str(directory / "reference.json"))
    check("compare-output pass exits 0", code == 0 and "== result: PASS" in stdout, stdout)
    code, stdout, _ = tool("compare-output", "--json", str(directory / "comparison.json"),
                           str(directory / "fail.json"), str(directory / "reference.json"))
    report = json.loads(stdout) if stdout else {}
    check("compare-output fail exits 1 with a JSON report",
          code == 1 and report.get("passed") is False and report["quantities"][0]["status"] == "fail", stdout)
    code, _, _ = tool("compare-output", str(directory / "comparison.json"), str(directory / "missing.json"),
                      str(directory / "reference.json"))
    check("compare-output with a missing file exits 1", code == 1)


# ---------------------------------------------------------------------------
# Integer results (docs/design/regression-harness.md, "Integer results")


def integer_entry(path: str = "results.electron_count", tags: tuple[str, ...] = ("binary64", "mpfr-256"),
                  **extra) -> dict:
    entry = {"path": path, "integer": {tag: "exact" for tag in tags}, "justification": "test"}
    entry.update(extra)
    return entry


def comparison_document(*entries: dict) -> dict:
    return {"schema": {"name": "mahoqc-comparison", "version": number("1")}, "program": "mahoqc-fake",
            "speed": "fast", "quantities": list(entries)}


def comparison_problems(*entries: dict) -> list[str]:
    try:
        parse_comparison(comparison_document(*entries), "test")
    except DocumentError as error:
        return error.problems
    return []


def test_integer_specification() -> None:
    energy_entry = {"path": "results.total_energy", "tolerance": absolute("1e-9"), "justification": "test"}
    spec = parse_comparison(comparison_document(energy_entry, integer_entry()), "test")
    entry = spec.find("results.electron_count")
    check("integer entry accepted", entry is not None and entry.integer and entry.tags == ["binary64", "mpfr-256"]
          and entry.tolerances == {})
    check("integer entry first gives the scalar types",
          parse_comparison(comparison_document(integer_entry(), energy_entry), "test").scalar_tags
          == ["binary64", "mpfr-256"])

    both = integer_entry(tolerance=absolute("1e-9"))
    problems = comparison_problems(both)
    check("entry with tolerance and integer rejected",
          any("quantities[0]" in p and "not both" in p for p in problems), str(problems))
    problems = comparison_problems({"path": "results.electron_count", "justification": "test"})
    check("entry with neither rejected", any("quantities[0]" in p and "neither" in p for p in problems),
          str(problems))
    # A tolerance given for an integer is a problem.
    for value in (number("0"), "1e-9", "0", "Exact", None):
        entry = integer_entry()
        entry["integer"]["binary64"] = value
        problems = comparison_problems(entry)
        check(f"integer value {value!r} rejected",
              any("quantities[0].integer.binary64" in p and '"exact" is the only value' in p for p in problems),
              str(problems))
    for member, value in (("unit", "hartree"), ("kind", "floating_point")):
        problems = comparison_problems(integer_entry(**{member: value}))
        check(f"integer entry with {member} rejected",
              any(f"quantities[0].{member}" in p and "no unit and no kind" in p for p in problems), str(problems))
    problems = comparison_problems(integer_entry(tags=()))
    check("empty integer map rejected", any("quantities[0].integer" in p for p in problems), str(problems))
    problems = comparison_problems(integer_entry(tags=("binary64", "mpfr-128")))
    check("integer map with an invalid tag rejected", any("quantities[0].integer" in p for p in problems),
          str(problems))
    problems = comparison_problems(energy_entry, integer_entry(tags=("binary64",)))
    check("integer keys that differ from the other entries rejected",
          any('"results.electron_count"' in p and "same types" in p for p in problems), str(problems))
    problems = comparison_problems(integer_entry(tags=("binary32",)))
    check("integer entry without binary64 rejected", any("binary64" in p for p in problems), str(problems))


def test_integer_comparison() -> None:
    spec = parse_comparison(comparison_document(integer_entry()), "test")
    reference = output({"electron_count": number("10")})
    report = compare_with_self_reference(output({"electron_count": number("10")}), None, reference, None, spec)
    check("equal integers pass", report.passed and statuses(report) == ["pass"], "\n".join(report.lines()))
    check("report of a passing integer",
          "PASS      results.electron_count: reference 10, obtained 10, exact: pass" in report.lines(),
          "\n".join(report.lines()))
    as_json = report.as_json()["quantities"][0]
    check("JSON report of an integer", as_json.get("reference") == "10" and as_json.get("obtained") == "10"
          and as_json.get("comparison") == "exact" and "tolerance" not in as_json, str(as_json))
    for obtained in ("11", "9"):
        report = compare_with_self_reference(output({"electron_count": number(obtained)}), None, reference,
                                             None, spec)
        check(f"off-by-one integer {obtained} fails", not report.passed and statuses(report) == ["fail"])
        check(f"report of a failing integer {obtained}",
              f"FAIL      results.electron_count: reference 10, obtained {obtained}, exact: fail"
              in report.lines(), "\n".join(report.lines()))
    # Not rounded to the scalar type: 2^24 + 1 is not a binary32 number, but
    # it differs from 2^24 as an integer.
    spec32 = parse_comparison(comparison_document(integer_entry(tags=("binary64", "binary32"))), "test")
    report = compare_with_self_reference(output({"electron_count": number("16777217")}, "binary32"), None,
                                         output({"electron_count": number("16777216")}, "binary32"), None, spec32)
    check("integers are not rounded to the scalar type", not report.passed, "\n".join(report.lines()))
    # The range of a signed 64-bit integer is accepted at both ends; one
    # beyond either end, and 19 digits beyond 2^63 - 1, fail. Each kind of
    # non-integer fails with its own message.
    for edge in (str(2 ** 63 - 1), str(-2 ** 63)):
        report = compare_with_self_reference(output({"electron_count": number(edge)}), None,
                                             output({"electron_count": number(edge)}), None, spec)
        check(f"integer {edge} at the int64 boundary passes", report.passed, "\n".join(report.lines()))
    for beyond in (str(2 ** 63), str(-2 ** 63 - 1), "9" * 19):
        report = compare_with_self_reference(output({"electron_count": number(beyond)}), None,
                                             output({"electron_count": number(beyond)}), None, spec)
        message = report.results[0].message if report.results else ""
        check(f"integer {beyond} beyond the int64 range fails",
              not report.passed and "outside the range of a signed 64-bit integer" in message,
              "\n".join(report.lines()))
    cases = {
        "real number": (number("1.0e+01"), "has a fraction or an exponent"),
        "fraction": (number("10.0"), "has a fraction or an exponent"),
        "exponent": (number("1e1"), "has a fraction or an exponent"),
        "quantity object": ({"value": number("10"), "unit": "hartree"}, "a quantity object, not an integer"),
        "string": ("10", "a string, not an integer"),
        "null": (None, "null, not an integer"),
        "array": ([number("10")], "an array, not an integer"),
        "20 digits": (number("1" + "0" * 19), "outside the range of a signed 64-bit integer"),
    }
    for name, (value, expected) in cases.items():
        report = compare_with_self_reference(output({"electron_count": value}), None, reference, None, spec)
        message = report.results[0].message if report.results else ""
        check(f"integer result as {name} fails", not report.passed and expected in message
              and message.startswith("output:"), "\n".join(report.lines()))
        report = compare_with_self_reference(reference, None, output({"electron_count": value}), None, spec)
        message = report.results[0].message if report.results else ""
        check(f"integer reference as {name} fails", not report.passed and expected in message
              and message.startswith("reference:"), "\n".join(report.lines()))
    report = compare_with_self_reference(output({}), None, reference, None, spec)
    check("missing integer fails", not report.passed and "missing from the output" in report.results[0].message,
          "\n".join(report.lines()))

    # A binary64 output against a higher-precision self reference: the
    # integers are compared exactly there as well.
    run = output({"electron_count": number("10")}, "binary64")
    report = compare_with_self_reference(run, None, reference, None, spec)
    check("equal count in a rounding-error measurement passes",
          report.kind == ROUNDING_ERROR and report.passed and statuses(report) == ["pass"],
          "\n".join(report.lines()))
    report = compare_with_self_reference(output({"electron_count": number("11")}, "binary64"), None, reference,
                                         None, spec)
    check("different count in a rounding-error measurement fails",
          report.kind == ROUNDING_ERROR and not report.passed and statuses(report) == ["fail"]
          and "== result: FAIL" in report.lines(), "\n".join(report.lines()))

    # An external reference lists no integer entry.
    external = parse_external_reference({
        "schema": {"name": "mahoqc-external-reference", "version": number("1")},
        "sources": [{"kind": "literature", "reference": "anchor", "location": "Table 1", "quantities": [
            {"path": "results.electron_count", "value": "10", "unit": "hartree", "digits_reported": number("2")}]}],
    }, "test")
    report = compare_with_external_reference(run, None, external, spec)
    check("external value of an integer result fails",
          not report.passed and "an external reference lists no integer entry" in report.results[0].message,
          "\n".join(report.lines()))


def integer_program(bin_directory: Path) -> None:
    """Replaces mahoqc-fake by a wrapper that adds results.electron_count.

    The wrapper runs the fixture program unchanged and adds the integer
    `electron_count` given for the scalar type in the `method` section of the
    input, so that the fixture stays as it is.
    """
    script = bin_directory.parent / "integer-program.py"
    script.write_text(
        "import subprocess, sys\n"
        f"sys.path.insert(0, {str(TOOLS)!r})\n"
        "from mahoqc_regression.jsontext import dumps, loads\n"
        f"done = subprocess.run([sys.executable, {str(FIXTURES / 'fake-program.py')!r}, *sys.argv[1:]],\n"
        "                      capture_output=True, text=True)\n"
        "document = loads(done.stdout)\n"
        "if document.get('status') == 'success':\n"
        "    name = document['provenance']['scalar_type']['name']\n"
        "    count = document['input']['method']['results'][name].get('electron_count')\n"
        "    if count is not None:\n"
        "        document['results']['electron_count'] = count\n"
        "sys.stdout.write(dumps(document))\n"
        "sys.exit(done.returncode)\n")
    wrapper = bin_directory / "mahoqc-fake"
    wrapper.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{script}" "$@"\n')
    wrapper.chmod(0o755)


def test_integer_tree() -> None:
    tree, bin_directory = make_tree("integer")
    integer_program(bin_directory)
    case_directory = tree / MILESTONE / CASE
    path = case_directory / "comparison.json"
    spec = load_file(path)
    spec["quantities"].append(integer_entry(tags=("binary64", "binary32", "binary128", "mpfr-256")))
    path.write_bytes(dump_bytes(spec))
    for tag in ("binary32", "binary64", "binary128", "mpfr"):
        set_result(tree, tag, "electron_count", JsonNumber("2"))
    for tag in ("binary64", "mpfr-256", "binary32", "binary128"):
        code, stdout, stderr = update(tree, bin_directory, tag)
        check(f"update-reference {tag} with an integer", code == 0, stdout + stderr)
    code, stdout, _ = check_files(tree)
    check("tree with an integer entry accepted", code == 0, stdout)

    code, stdout, _ = update(tree, bin_directory, "binary64")
    check("update-reference reports an unchanged count",
          code == 0 and re.search(r"UNCHANGED\s+results\.electron_count: 2$", stdout, re.M) is not None, stdout)
    set_result(tree, "binary64", "electron_count", JsonNumber("3"))
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                           "binary64", "--bin-dir", str(bin_directory), "--work-dir", str(tree.parent / "work"))
    check("run-regression fails an off-by-one count",
          code == 1 and "results.electron_count: reference 2, obtained 3, exact: fail" in stdout, stdout)
    code, stdout, _ = update(tree, bin_directory, "binary64", "--json")
    report = json.loads(stdout) if code == 0 else {}
    counts = [item for item in report.get("quantities", []) if item["path"] == "results.electron_count"]
    check("update-reference reports a changed count",
          counts and counts[0]["status"] == "changed" and counts[0]["message"] == "old 2, new 3", stdout)
    # The binary64 reference now holds 3, the mpfr reference 2: the
    # rounding-error measurement compares the counts exactly and fails.
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                           "binary64", "--bin-dir", str(bin_directory), "--work-dir", str(tree.parent / "work"))
    check("rounding-error measurement fails a count that differs from mpfr",
          code == 1 and "reference 2, obtained 3, exact: fail" in stdout, stdout)
    set_result(tree, "binary64", "electron_count", JsonNumber("2"))
    update(tree, bin_directory, "binary64")
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--milestone", "M0", "--bin-dir",
                           str(bin_directory), "--work-dir", str(tree.parent / "work"))
    check("run-regression passes equal counts", code == 0 and "4 of 4 run(s) passed" in stdout
          and "results.electron_count: reference 2, obtained 2, exact: pass" in stdout, stdout)

    # A count written as a real number in a self reference is reported.
    reference_path = case_directory / "self-reference.binary32.json"
    saved = reference_path.read_bytes()
    reference = load_file(reference_path)
    reference["results"]["electron_count"] = JsonNumber("2.0")
    reference_path.write_bytes(dump_bytes(reference))
    code, stdout, _ = check_files(tree)
    check("check-regression-files reports a non-integer count",
          code == 1 and "results.electron_count: the number 2.0 has a fraction or an exponent" in stdout, stdout)
    reference_path.write_bytes(saved)

    # An external reference lists no integer entry.
    external_path = case_directory / "external-reference.json"
    saved = external_path.read_bytes()
    external = load_file(external_path)
    external["sources"][0]["quantities"].append(
        {"path": "results.electron_count", "value": "2", "unit": "hartree", "digits_reported": JsonNumber("1")})
    external_path.write_bytes(dump_bytes(external))
    code, stdout, _ = check_files(tree)
    check("check-regression-files reports an external integer entry",
          code == 1 and "results.electron_count is an integer result; an external reference lists no integer "
          "entry" in stdout, stdout)
    external_path.write_bytes(saved)
    code, stdout, _ = check_files(tree)
    check("tree valid again", code == 0, stdout)

    # migrate-schema: the counts of the self references are numbers under the
    # identity check, and an integer entry has no number to change.
    files = sorted(tree.rglob("*.json"))
    original = {path: path.read_bytes() for path in files}

    def change_count(document: dict) -> dict:
        document["results"]["electron_count"] = JsonNumber("3")
        return document
    message = raises(lambda: plan(tree, "mahoqc-output", 3, {("mahoqc-output", 3): Migration(change_count)}),
                     MigrationError)
    check("migration refuses a changed count",
          message is not None and "results.electron_count changes from 2 to 3" in message, str(message))

    def integer_to_tolerance(document: dict) -> dict:
        for entry in document["quantities"]:
            if "integer" in entry:
                entry["tolerance"] = absolute("0")
                entry["tolerance"]["absolute"] = {tag: JsonNumber("0") for tag in entry.pop("integer")}
        return document
    message = raises(lambda: plan(tree, "mahoqc-comparison", 1,
                                  {("mahoqc-comparison", 1): Migration(integer_to_tolerance)}), MigrationError)
    check("migration refuses turning an integer entry into a tolerance",
          message is not None and "not the declared place" in message, str(message))
    planned = plan(tree, "mahoqc-comparison", 1, {("mahoqc-comparison", 1): Migration(lambda d: d)})
    check("migration of a comparison with an integer entry", len(planned) == 1)
    check("planning changes nothing", all(path.read_bytes() == original[path] for path in files))


# ---------------------------------------------------------------------------
# Expected errors (docs/design/regression-harness.md, "Expected errors")

PREFACTOR_MESSAGE = ("The integrals of shells 10, 2 leave the range of binary32 at prefactor cofactor; use a "
                     "wider type")


def expected_entry(**changes) -> dict:
    entry = {"kind": "numerical_failure", "location": "basis.name",
             "message_contains": ["leave the range of binary32 at prefactor cofactor"],
             "justification": "test"}
    entry.update(changes)
    return {key: value for key, value in entry.items() if value is not REMOVED}


REMOVED = object()


def expected_problems(errors: object, *entries: dict) -> list[str]:
    document = comparison_document(*entries)
    document["expected_errors"] = errors
    try:
        parse_comparison(document, "test")
    except DocumentError as error:
        return error.problems
    return []


def test_expected_error_specification() -> None:
    energy_entry = {"path": "results.total_energy", "tolerance": absolute("1e-9"), "justification": "test"}
    energy_entry["tolerance"]["absolute"] = {"binary64": "1e-9", "mpfr-256": "1e-60"}
    document = comparison_document(energy_entry, integer_entry())
    document["expected_errors"] = {"binary32": expected_entry()}
    spec = parse_comparison(document, "test")
    check("mixed case: success types", spec.success_tags == ["binary64", "mpfr-256"], str(spec.success_tags))
    check("mixed case: error types", spec.error_tags == ["binary32"], str(spec.error_tags))
    check("mixed case: every type is run, success types first",
          spec.scalar_tags == ["binary64", "mpfr-256", "binary32"], str(spec.scalar_tags))
    expected = spec.expected_errors["binary32"]
    check("expected error read", expected.kind == "numerical_failure" and expected.location == "basis.name"
          and expected.message_contains == ["leave the range of binary32 at prefactor cofactor"])

    # A case of expected errors alone: no quantity, and binary64 need not be listed.
    document = comparison_document()
    document["expected_errors"] = {"binary32": expected_entry(location=None)}
    spec = parse_comparison(document, "test")
    check("error-only case accepted", spec.success_tags == [] and spec.scalar_tags == ["binary32"]
          and spec.expected_errors["binary32"].location is None)
    problems = comparison_problems()
    check("empty quantities without expected errors rejected",
          any("quantities: a nonempty array is required" in p for p in problems), str(problems))

    without_binary64 = {"path": "results.total_energy", "tolerance": absolute("1e-60"), "justification": "test"}
    without_binary64["tolerance"]["absolute"] = {"mpfr-256": "1e-60"}
    problems = expected_problems({"binary64": expected_entry()}, without_binary64)
    check("quantities without binary64 rejected although binary64 is an expected error",
          any("every case with compared quantities is run for binary64" in p for p in problems), str(problems))
    problems = expected_problems({"binary64": expected_entry()}, energy_entry)
    check("a type both compared and expected to fail rejected",
          any("expected_errors.binary64" in p and "either succeeds" in p for p in problems), str(problems))
    for label, errors, fragment in [
            ("empty map", {}, "expected_errors: an object of scalar types"),
            ("not an object", ["binary32"], "expected_errors: an object of scalar types"),
            ("invalid tag", {"mpfr-128": expected_entry()}, "expected_errors: "),
            ("entry not an object", {"binary32": "numerical_failure"}, "expected_errors.binary32: an object"),
            ("unknown member", {"binary32": expected_entry(message="x")}, 'unknown member "message"'),
            ("unknown kind", {"binary32": expected_entry(kind="range_error")}, "expected_errors.binary32.kind"),
            ("missing kind", {"binary32": expected_entry(kind=REMOVED)}, "expected_errors.binary32.kind"),
            ("missing location", {"binary32": expected_entry(location=REMOVED)},
             "expected_errors.binary32.location: the expected location"),
            ("empty location", {"binary32": expected_entry(location="")}, "expected_errors.binary32.location"),
            ("numeric location", {"binary32": expected_entry(location=number("1"))},
             "expected_errors.binary32.location"),
            ("no fragment", {"binary32": expected_entry(message_contains=[])}, "message_contains"),
            ("fragment not a string", {"binary32": expected_entry(message_contains=[number("1")])},
             "message_contains"),
            ("empty fragment", {"binary32": expected_entry(message_contains=[""])}, "message_contains"),
            ("fragment list missing", {"binary32": expected_entry(message_contains=REMOVED)}, "message_contains"),
            ("missing justification", {"binary32": expected_entry(justification=REMOVED)},
             "expected_errors.binary32.justification")]:
        problems = expected_problems(errors, energy_entry)
        check(f"expected error: {label} rejected", any(fragment in p for p in problems), str(problems))

    # compare_with_expected_error: kind, location, and fragments; a success
    # document is an unexpected success.
    from mahoqc_regression.compare import compare_with_expected_error
    expected = parse_comparison(dict(comparison_document(), expected_errors={"binary32": expected_entry()}),
                                "test").expected_errors["binary32"]

    def error_document(kind: str, message: str, location) -> dict:
        return {"status": "error", "error": {"kind": kind, "message": message, "location": location}}
    report = compare_with_expected_error(error_document("numerical_failure", PREFACTOR_MESSAGE, "basis.name"),
                                         expected)
    check("the expected error passes", report.passed and statuses(report) == ["pass"] * 4,
          "\n".join(report.lines()))
    check("the report names each check",
          'PASS      error.kind: expected "numerical_failure", obtained "numerical_failure"' in report.lines()
          and 'PASS      error.message: contains "leave the range of binary32 at prefactor cofactor"'
          in report.lines(), "\n".join(report.lines()))
    for label, document, failing in [
            ("another kind", error_document("invalid_input", PREFACTOR_MESSAGE, "basis.name"), "error.kind"),
            ("another location", error_document("numerical_failure", PREFACTOR_MESSAGE, "basis.shells[3]"),
             "error.location"),
            ("a null location", error_document("numerical_failure", PREFACTOR_MESSAGE, None), "error.location"),
            ("another quantity", error_document("numerical_failure", PREFACTOR_MESSAGE.replace(
                "prefactor cofactor", "Hermite coefficient"), "basis.name"), "error.message"),
            ("another case of letters", error_document("numerical_failure", PREFACTOR_MESSAGE.replace(
                "prefactor", "Prefactor"), "basis.name"), "error.message")]:
        report = compare_with_expected_error(document, expected)
        failed = [result.path for result in report.results if result.status == "fail"]
        check(f"a different error ({label}) fails", not report.passed and failed == [failing],
              "\n".join(report.lines()))
    report = compare_with_expected_error(error_document("invalid_input", "x", None), expected)
    check("a different error reports what was expected and obtained",
          'FAIL      error.location: expected "basis.name", obtained null' in report.lines()
          and any('does not contain "leave the range' in line and 'the message is "x"' in line
                  for line in report.lines()), "\n".join(report.lines()))
    report = compare_with_expected_error({"status": "success", "results": {}}, expected)
    check("a success document is an unexpected success",
          not report.passed and any("unexpected success" in p and "numerical_failure at basis.name" in p
                                    for p in report.problems), "\n".join(report.lines()))
    report = compare_with_expected_error({"status": "success"}, parse_comparison(
        dict(comparison_document(), expected_errors={"binary32": expected_entry(location=None)}),
        "test").expected_errors["binary32"])
    check("a null location is described", any("numerical_failure at null" in p for p in report.problems),
          str(report.problems))
    expected_null = parse_comparison(dict(comparison_document(), expected_errors={
        "binary32": expected_entry(location=None)}), "test").expected_errors["binary32"]
    report = compare_with_expected_error(error_document("numerical_failure", PREFACTOR_MESSAGE, None),
                                         expected_null)
    check("an expected null location passes", report.passed, "\n".join(report.lines()))
    report = compare_with_expected_error(error_document("numerical_failure", PREFACTOR_MESSAGE, "null"),
                                         expected_null)
    check('the location "null" is not null', not report.passed, "\n".join(report.lines()))

    # The error record has exactly the members kind, message, and location,
    # and an error document has no results (input-output-schema.md, "Errors").
    report = compare_with_expected_error({"status": "error", "error": {
        "kind": "numerical_failure", "message": PREFACTOR_MESSAGE}}, expected_null)
    failed = [result.path for result in report.results if result.status == "fail"]
    check("an error record without a location member fails, also against an expected null",
          not report.passed and failed == ["error", "error.location"]
          and "FAIL      error.location: expected null, obtained no location member" in report.lines(),
          "\n".join(report.lines()))
    document = error_document("numerical_failure", PREFACTOR_MESSAGE, "basis.name")
    document["error"]["detail"] = "x"
    report = compare_with_expected_error(document, expected)
    check("an error record with another member fails",
          not report.passed and "FAIL      error: members detail, kind, location, message; an error record has "
          "exactly the members kind, location, message" in report.lines(), "\n".join(report.lines()))
    document = error_document("numerical_failure", PREFACTOR_MESSAGE, "basis.name")
    document["results"] = {}
    report = compare_with_expected_error(document, expected)
    check("an error document with results fails",
          not report.passed and [r.path for r in report.results if r.status == "fail"] == ["results"],
          "\n".join(report.lines()))
    report = compare_with_expected_error(error_document("numerical_failure", PREFACTOR_MESSAGE, "basis.name"),
                                         expected)
    check("the report states the members of the error record",
          "PASS      error: members kind, location, message" in report.lines(), "\n".join(report.lines()))

    # check_output for an expected error: the stated scalar type and the exit
    # status are checked as for every run.
    document = output({}, "binary64")
    document["provenance"]["threads"] = {"linear_algebra": number("1")}
    document["status"] = "error"
    del document["results"]
    document["error"] = {"kind": "numerical_failure", "message": PREFACTOR_MESSAGE, "location": "basis.name"}
    problems = check_output(document, exact.parse_scalar_tag("binary32"), 1, expected)
    check("an error document stating another scalar type fails",
          problems == ["the output states the scalar type binary64, the run requested binary32"], str(problems))
    problems = check_output(document, exact.parse_scalar_tag("binary64"), 0, expected)
    check("an error document with exit status 0 fails",
          problems == ['the exit status 0 does not agree with the status "error"'], str(problems))
    check("the expected error document passes check_output",
          check_output(document, exact.parse_scalar_tag("binary64"), 1, expected) == [],
          str(check_output(document, exact.parse_scalar_tag("binary64"), 1, expected)))


def expect_error_in_tree(tree: Path, scalar_name: str, tag: str, kind: str = "numerical_failure",
                         message: str = PREFACTOR_MESSAGE, location="basis.name") -> None:
    """Makes the fake program fail for `scalar_name` and moves `tag` from the
    tolerances of the fixture case to expected_errors."""
    path = tree / MILESTONE / CASE / "input.json"
    document = load_file(path)
    document["method"]["errors"] = {scalar_name: {"kind": kind, "message": message, "location": location}}
    path.write_bytes(dump_bytes(document))
    path = tree / MILESTONE / CASE / "comparison.json"
    spec = load_file(path)
    for entry in spec["quantities"]:
        for bound in ("absolute", "relative"):
            entry["tolerance"].get(bound, {}).pop(tag, None)
    spec["expected_errors"] = {tag: expected_entry(message_contains=["leave the range of binary32",
                                                                     "at prefactor cofactor"])}
    path.write_bytes(dump_bytes(spec))


def set_error(tree: Path, scalar_name: str, error: dict | None) -> None:
    path = tree / MILESTONE / CASE / "input.json"
    document = load_file(path)
    if error is None:
        document["method"].pop("errors", None)
    else:
        document["method"]["errors"] = {scalar_name: error}
    path.write_bytes(dump_bytes(document))


def test_expected_error_tree() -> None:
    tree, bin_directory = make_tree("expected-error")
    case_directory = tree / MILESTONE / CASE
    work = tree.parent / "work"
    expect_error_in_tree(tree, "binary32", "binary32")

    def run(tag: str) -> tuple[int, str, str]:
        return tool("run-regression", "--regression-dir", str(tree), "--case", CASE, "--scalar-type", tag,
                    "--bin-dir", str(bin_directory), "--work-dir", str(work))

    for tag in ("binary64", "binary128", "mpfr-256"):
        code, stdout, stderr = update(tree, bin_directory, tag)
        check(f"update-reference {tag} in a case with an expected error", code == 0, stdout + stderr)
    code, stdout, stderr = update(tree, bin_directory, "binary32")
    check("update-reference accepts the expected error and writes nothing",
          code == 0 and "the run gave the expected error (numerical_failure at basis.name)" in stdout
          and "nothing was written" in stdout and not (case_directory / "self-reference.binary32.json").exists()
          and not (case_directory / "self-reference.binary32").exists(), stdout + stderr)
    code, stdout, _ = update(tree, bin_directory, "binary32", "--json")
    report = json.loads(stdout) if stdout.strip().startswith("{") else {}
    check("update-reference --json for an expected error",
          code == 0 and report.get("passed") is True and report.get("written") is False
          and report.get("comparison", {}).get("kind") == "expected_error", stdout)
    code, stdout, _ = check_files(tree)
    check("a case with an expected error and no self reference for it is valid", code == 0, stdout)

    code, stdout, _ = tool("run-regression", "--list", "--regression-dir", str(tree))
    check("the listing marks the expected error",
          code == 0 and f"test\t{CASE}\tbinary32\tM0\tfast\tmahoqc-fake\texpected-error" in stdout.splitlines()
          and f"test\t{CASE}\tbinary64\tM0\tfast\tmahoqc-fake\tsuccess" in stdout.splitlines(), stdout)
    code, stdout, _ = run("binary32")
    check("run-regression passes the expected error",
          code == 0 and "== agreement with the expected error: comparison.json, expected_errors.binary32, "
          "scalar type binary32" in stdout
          and 'PASS      error.location: expected "basis.name", obtained "basis.name"' in stdout
          and 'PASS      error.message: contains "at prefactor cofactor"' in stdout
          and "agreement with the self reference" not in stdout
          and "agreement with the external reference" not in stdout
          and "== case result: PASS" in stdout, stdout)
    code, stdout, _ = tool("run-regression", "--milestone", "M0", "--regression-dir", str(tree), "--bin-dir",
                           str(bin_directory), "--work-dir", str(work))
    check("run-regression passes a milestone with an expected error",
          code == 0 and "4 of 4 run(s) passed" in stdout
          and "rounding error of the run, measured against a higher-precision self reference" in stdout, stdout)
    check("the binary64 run is measured only against success types",
          "self-reference.binary32" not in stdout, stdout)

    # An unexpected success.
    set_error(tree, "binary32", None)
    code, stdout, _ = run("binary32")
    check("run-regression fails an unexpected success",
          code == 1 and "unexpected success: the comparison specification expects an error document "
          "(numerical_failure at basis.name) for binary32" in stdout and "== case result: FAIL" in stdout, stdout)
    code, stdout, _ = update(tree, bin_directory, "binary32")
    check("update-reference refuses an unexpected success and writes nothing",
          code == 1 and "REFUSED unexpected success" in stdout
          and not (case_directory / "self-reference.binary32.json").exists(), stdout)

    # A different error.
    set_error(tree, "binary32", {"kind": "invalid_input", "message": "Multiplicity 1 is not possible",
                                 "location": "system.multiplicity"})
    code, stdout, _ = run("binary32")
    check("run-regression fails a different error, with expected and obtained values",
          code == 1 and 'FAIL      error.kind: expected "numerical_failure", obtained "invalid_input"' in stdout
          and 'FAIL      error.location: expected "basis.name", obtained "system.multiplicity"' in stdout
          and 'does not contain "at prefactor cofactor"; the message is "Multiplicity 1 is not possible"'
          in stdout, stdout)
    code, stdout, _ = update(tree, bin_directory, "binary32")
    check("update-reference refuses a different error", code == 1 and "did not give the expected error" in stdout,
          stdout)
    # The same error in a success type is a failure as before.
    set_error(tree, "binary64", {"kind": "numerical_failure", "message": PREFACTOR_MESSAGE,
                                 "location": "basis.name"})
    code, stdout, _ = run("binary64")
    check("an error in a success type fails",
          code == 1 and 'the output has status "error": numerical_failure' in stdout, stdout)
    code, stdout, _ = update(tree, bin_directory, "binary64")
    check("update-reference refuses an error document for a success type", code == 1 and "REFUSED" in stdout,
          stdout)
    set_error(tree, "binary32", {"kind": "numerical_failure", "message": PREFACTOR_MESSAGE,
                                 "location": "basis.name"})

    # A self reference stored for an expected-error type.
    code, stdout, _ = update(tree, bin_directory, "binary64")
    shutil.copy(case_directory / "self-reference.binary64.json", case_directory / "self-reference.binary32.json")
    code, stdout, _ = check_files(tree)
    check("check-regression-files reports a self reference of an expected-error type",
          code == 1 and "self-reference.binary32.json: the comparison specification expects an error document "
          "for binary32; no self reference is stored" in stdout, stdout)
    code, stdout, _ = run("binary32")
    check("run-regression fails with a self reference of an expected-error type",
          code == 1 and "expects an error document for binary32 but has self-reference.binary32.json;" in stdout,
          stdout)
    code, stdout, _ = update(tree, bin_directory, "binary32")
    check("update-reference reports it and leaves it",
          code == 1 and "left for removal by hand" in stdout
          and (case_directory / "self-reference.binary32.json").exists(), stdout)
    (case_directory / "self-reference.binary32.json").unlink()
    (case_directory / "self-reference.binary32").mkdir()
    code, stdout, _ = check_files(tree)
    check("check-regression-files reports a side-car directory of an expected-error type",
          code == 1 and "side-car directory without its self reference" in stdout, stdout)
    code, stdout, _ = run("binary32")
    check("run-regression fails with a side-car directory of an expected-error type",
          code == 1 and "expects an error document for binary32 but has self-reference.binary32/;" in stdout
          and "== case result: FAIL" in stdout, stdout)
    code, stdout, _ = update(tree, bin_directory, "binary32")
    check("update-reference reports a side-car directory of an expected-error type and leaves it",
          code == 1 and "this directory is left for removal by hand" in stdout
          and (case_directory / "self-reference.binary32").is_dir(), stdout)
    (case_directory / "self-reference.binary32").rmdir()
    code, stdout, _ = check_files(tree)
    check("tree valid again", code == 0, stdout)

    # The expected error document with exit status 0.
    set_error(tree, "binary32", {"kind": "numerical_failure", "message": PREFACTOR_MESSAGE,
                                 "location": "basis.name", "exit_status": number("0")})
    code, stdout, _ = run("binary32")
    check("run-regression fails an expected error document with exit status 0",
          code == 1 and 'the exit status 0 does not agree with the status "error"' in stdout, stdout)
    code, stdout, _ = update(tree, bin_directory, "binary32")
    check("update-reference refuses an expected error document with exit status 0",
          code == 1 and 'REFUSED the exit status 0 does not agree with the status "error"' in stdout, stdout)
    set_error(tree, "binary32", {"kind": "numerical_failure", "message": PREFACTOR_MESSAGE,
                                 "location": "basis.name"})

    # update-reference --from-output for an expected-error type: the output
    # of a run is checked as run-regression checks it, and nothing is written.
    code, stdout, _ = run("binary32")
    error_output = Path(stdout.split(", output ", 1)[1].splitlines()[0]) if ", output " in stdout else None
    check("the output of the expected error is found", code == 0 and error_output is not None
          and error_output.is_file(), stdout)
    saved_error_output = tree.parent / "error-output.json"
    shutil.copy(error_output, saved_error_output)
    code, stdout, stderr = update_from_output(tree, "binary32", str(saved_error_output))
    check("update-reference --from-output accepts the expected error and writes nothing",
          code == 0 and "the run gave the expected error" in stdout
          and not (case_directory / "self-reference.binary32.json").exists()
          and not (case_directory / "self-reference.binary32").exists(), stdout + stderr)
    document = load_file(saved_error_output)
    document["error"]["kind"] = "invalid_input"
    changed_output = tree.parent / "changed-output.json"
    changed_output.write_bytes(dump_bytes(document))
    code, stdout, stderr = update_from_output(tree, "binary32", str(changed_output))
    check("update-reference --from-output refuses a different error",
          code == 1 and 'FAIL      error.kind: expected "numerical_failure", obtained "invalid_input"' in stdout,
          stdout + stderr)
    document = load_file(saved_error_output)
    document["provenance"]["scalar_type"]["name"] = "binary64"
    document["provenance"]["scalar_type"]["precision_bits"] = number("53")
    changed_output.write_bytes(dump_bytes(document))
    code, stdout, stderr = update_from_output(tree, "binary32", str(changed_output))
    check("update-reference --from-output refuses an error document of another scalar type",
          code == 1 and "REFUSED the output states the scalar type binary64, the run requested binary32" in stdout,
          stdout + stderr)
    set_error(tree, "binary32", None)
    code, stdout, _ = run("binary32")
    success_output = Path(stdout.split(", output ", 1)[1].splitlines()[0]) if ", output " in stdout else None
    check("the output of the unexpected success is found", code == 1 and success_output is not None
          and success_output.is_file(), stdout)
    saved_success_output = tree.parent / "success-output.json"
    shutil.copy(success_output, saved_success_output)
    code, stdout, stderr = update_from_output(tree, "binary32", str(saved_success_output))
    check("update-reference --from-output refuses a success document for an expected-error type",
          code == 1 and "REFUSED unexpected success" in stdout
          and not (case_directory / "self-reference.binary32.json").exists(), stdout + stderr)
    set_error(tree, "binary32", {"kind": "numerical_failure", "message": PREFACTOR_MESSAGE,
                                 "location": "basis.name"})

    # A case of expected errors alone, without binary64 among its types.
    only = tree / MILESTONE / "fake-h2-refused"
    only.mkdir()
    shutil.copy(case_directory / "input.json", only / "input.json")
    spec = comparison_document()
    spec["expected_errors"] = {"binary32": expected_entry()}
    (only / "comparison.json").write_bytes(dump_bytes(spec))
    code, stdout, _ = check_files(tree)
    check("a case of expected errors alone is valid", code == 0, stdout)
    code, stdout, _ = tool("run-regression", "--list", "--regression-dir", str(tree))
    listed = [line for line in stdout.splitlines() if "fake-h2-refused" in line]
    check("a case of expected errors alone lists its error types only",
          listed == ["test\tfake-h2-refused\tbinary32\tM0\tfast\tmahoqc-fake\texpected-error"], stdout)
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", "fake-h2-refused",
                           "--scalar-type", "binary32", "--bin-dir", str(bin_directory), "--work-dir", str(work))
    check("run-regression passes a case of expected errors alone", code == 0, stdout)
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", "fake-h2-refused",
                           "--scalar-type", "binary64", "--bin-dir", str(bin_directory), "--work-dir", str(work))
    check("a type the error-only case does not list fails",
          code == 1 and "does not list the scalar type binary64" in stdout, stdout)
    shutil.copytree(case_directory / "external", only / "external")
    shutil.copy(case_directory / "external-reference.json", only / "external-reference.json")
    code, stdout, _ = check_files(tree)
    check("an external reference of a case of expected errors alone is reported",
          code == 1 and "is not listed in comparison.json" in stdout, stdout)
    shutil.rmtree(only)

    # migrate-schema: expected_errors holds no number; an identity migration
    # of the comparison files is planned.
    planned = plan(tree, "mahoqc-comparison", 1, {("mahoqc-comparison", 1): Migration(lambda d: d)})
    check("migration of a comparison with expected errors", len(planned) == 1)


# ---------------------------------------------------------------------------
# The case tree: update-reference, run-regression, check-regression-files


def make_tree(name: str) -> tuple[Path, Path]:
    """A copy of the fixture tree and a bin directory holding mahoqc-fake."""
    base = SCRATCH / name
    shutil.copytree(FIXTURES / "tree", base / "regressions")
    bin_directory = base / "bin"
    bin_directory.mkdir()
    wrapper = bin_directory / "mahoqc-fake"
    wrapper.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{FIXTURES / "fake-program.py"}" "$@"\n')
    wrapper.chmod(0o755)
    return base / "regressions", bin_directory


def set_result(tree: Path, scalar: str, member: str, value) -> None:
    path = tree / MILESTONE / CASE / "input.json"
    document = load_file(path)
    document["method"]["results"][scalar][member] = value
    path.write_bytes(dump_bytes(document))


def update(tree: Path, bin_directory: Path, tag: str, *extra: str) -> tuple[int, str, str]:
    return tool("update-reference", "--regression-dir", str(tree), "--case", CASE, "--scalar-type", tag,
                "--bin-dir", str(bin_directory), "--work-dir", str(tree.parent / "work"), *extra)


def update_from_output(tree: Path, tag: str, output_file: str) -> tuple[int, str, str]:
    return tool("update-reference", "--regression-dir", str(tree), "--case", CASE, "--scalar-type", tag,
                "--from-output", output_file)


def check_files(tree: Path) -> tuple[int, str, str]:
    return tool("check-regression-files", "--regression-dir", str(tree), "--repository-root", str(ROOT))


def test_update_and_run() -> None:
    tree, bin_directory = make_tree("tree")
    case_directory = tree / MILESTONE / CASE

    code, stdout, _ = check_files(tree)
    check("tree without binary64 self reference rejected",
          code == 1 and "self-reference.binary64.json is required" in stdout, stdout)

    for tag in ("binary64", "binary32", "binary128", "mpfr-256"):
        code, stdout, stderr = update(tree, bin_directory, tag)
        check(f"update-reference {tag} writes a new reference", code == 0 and "NEW" in stdout, stdout + stderr)
    reference = load_file(case_directory / "self-reference.binary64.json")
    check("self reference has no run record", "run" not in reference)
    check("self reference side car copied",
          (case_directory / "self-reference.binary64" / "input.orbital_energies.bin").is_file())
    check("mpfr self reference side car copied",
          (case_directory / "self-reference.mpfr-256" / "input.orbital_energies.txt").is_file())
    check("self reference keeps the scalar type",
          reference["provenance"]["scalar_type"]["name"] == "binary64")
    check("self reference echoes the case input",
          reference["input"]["method"] == load_file(case_directory / "input.json")["method"]
          and reference["input"]["system"]["geometry"]["atoms"][1]["position"][2].text == "0.74")

    code, stdout, _ = check_files(tree)
    check("valid tree accepted", code == 0, stdout)

    # The change report: -1.117151601 differs from -1.1171516 by 1e-9.
    set_result(tree, "binary64", "total_energy", "-1.117151601e+00")
    code, stdout, _ = update(tree, bin_directory, "binary64")
    check("update-reference reports the change",
          code == 0 and re.search(r"CHANGED\s+results\.total_energy: largest absolute change 1\.00000e-9, "
                                  r"largest relative change 8\.95134e-10", stdout) is not None, stdout)
    check("update-reference reports unchanged quantities",
          re.search(r"UNCHANGED\s+results\.orbital_energies", stdout) is not None, stdout)
    set_result(tree, "binary64", "orbital_energies", ["-5.78125e-01", "6.25e-01", "1.75e+00"])
    code, stdout, _ = update(tree, bin_directory, "binary64", "--json")
    report = json.loads(stdout) if code == 0 else {}
    orbital = [item for item in report.get("quantities", []) if item["path"] == "results.orbital_energies"]
    # Largest change 0.25 on the element 1.5, relative 0.25 / 1.5 = 1/6.
    check("update-reference JSON report of a side-car array",
          orbital and orbital[0]["status"] == "changed" and orbital[0]["max_absolute"] == "2.50000e-1"
          and orbital[0]["max_relative"] == "1.66667e-1", stdout)
    set_result(tree, "binary64", "orbital_energies", ["-5.78125e-01", "6.25e-01", "1.5e+00"])
    set_result(tree, "binary64", "total_energy", "-1.1171516e+00")
    update(tree, bin_directory, "binary64")

    # Refusals: a failed run, a missing compared quantity.
    before = (case_directory / "self-reference.binary64.json").read_bytes()
    path = case_directory / "input.json"
    document = load_file(path)
    document["method"]["fail"] = True
    path.write_bytes(dump_bytes(document))
    code, stdout, _ = update(tree, bin_directory, "binary64")
    check("update-reference refuses a failed run", code == 1 and "REFUSED" in stdout, stdout)
    del document["method"]["fail"]
    path.write_bytes(dump_bytes(document))
    saved = document["method"]["results"]["binary64"].pop("amplitude")
    path.write_bytes(dump_bytes(document))
    code, stdout, _ = update(tree, bin_directory, "binary64")
    check("update-reference refuses a missing quantity", code == 1 and "amplitude" in stdout, stdout)
    check("refused update leaves the reference", (case_directory / "self-reference.binary64.json").read_bytes() == before)
    document["method"]["results"]["binary64"]["amplitude"] = saved
    path.write_bytes(dump_bytes(document))

    # run-regression: listing, a passing run, and the thread environment.
    code, stdout, _ = tool("run-regression", "--list", "--regression-dir", str(tree),
                           "--enabled-types", "binary32,binary64,mpfr")
    check("run-regression lists one test per enabled type",
          code == 0 and stdout.splitlines() == [f"test\t{CASE}\tbinary64\tM0\tfast\tmahoqc-fake\tsuccess",
                                                f"test\t{CASE}\tbinary32\tM0\tfast\tmahoqc-fake\tsuccess",
                                                f"test\t{CASE}\tmpfr-256\tM0\tfast\tmahoqc-fake\tsuccess"], stdout)
    # MAHOQC_BASIS_DATA_DIR is removed from every case run: the fake program
    # fails when it sees the variable (docs/design/regression-harness.md,
    # "Running a case").
    environment = dict(os.environ, OPENBLAS_NUM_THREADS="4", MAHOQC_BASIS_DATA_DIR="/nonexistent/data")
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--milestone", "M0", "--bin-dir",
                           str(bin_directory), "--work-dir", str(tree.parent / "work"), environment=environment)
    check("run-regression passes, with MAHOQC_BASIS_DATA_DIR removed from the runs",
          code == 0 and "4 of 4 run(s) passed" in stdout, stdout)
    code, stdout_long, _ = tool("run-regression", "--regression-dir", str(tree), "--milestone", MILESTONE,
                                "--bin-dir", str(bin_directory), "--work-dir", str(tree.parent / "work"))
    check("run-regression accepts the milestone directory name",
          code == 0 and "4 of 4 run(s) passed" in stdout_long and "milestone M0" in stdout_long, stdout_long)
    check("self and external agreement reported separately",
          "agreement with the self reference" in stdout and "agreement with the external reference" in stdout)
    rounding = exact.format_fraction(abs(Fraction(float("-1.1171516")) - Fraction("-1.1171516000000000123")))
    check("binary64 rounding error measured against mpfr",
          "rounding error of the run" in stdout and f"max absolute {rounding}" in stdout, stdout)
    scratch_input = load_file(tree.parent / "work" / "mpfr-256" / CASE / MILESTONE / CASE / "input.json")
    check("mpfr run input", scratch_input["numerics"] == {"scalar_type": "mpfr", "precision_bits": number("256")})

    # One case for one scalar type, as CTest runs it.
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                           "binary32", "--program", str(bin_directory / "mahoqc-fake"),
                           "--work-dir", str(tree.parent / "work"))
    check("run-regression single case passes", code == 0 and "1 of 1 run(s) passed" in stdout, stdout)

    # A result can fail against the self reference and pass against the
    # external reference; the two are reported separately. The self
    # reference is regenerated at -1.1171516008; the run then gives
    # -1.1171515995, 1.3e-9 from it but 5e-10 from the external value
    # -1.11715160000000001230..., under the tolerance 1e-9 (the binary64
    # rounding adds less than 2e-16).
    set_result(tree, "binary64", "total_energy", "-1.1171516008e+00")
    update(tree, bin_directory, "binary64")
    set_result(tree, "binary64", "total_energy", "-1.1171515995e+00")
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                           "binary64", "--bin-dir", str(bin_directory), "--work-dir", str(tree.parent / "work"))
    self_part = stdout.split("== agreement with the external reference")[0]
    external_part = stdout.split("== agreement with the external reference")[-1].split("== rounding")[0]
    check("changed result fails", code == 1 and "FAIL      results.total_energy" in self_part, stdout)
    check("external agreement still passes", "PASS      results.total_energy" in external_part, stdout)
    set_result(tree, "binary64", "total_energy", "-1.1171516e+00")
    update(tree, bin_directory, "binary64")

    # A missing executable, a failing run, a wrong thread count.
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                           "binary64", "--program", str(bin_directory / "absent"),
                           "--work-dir", str(tree.parent / "work"))
    check("missing executable fails", code == 1 and "does not exist" in stdout, stdout)
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                           "binary16", "--bin-dir", str(bin_directory))
    check("unknown scalar type fails", code == 1, stdout)
    thread_wrapper = bin_directory / "threads"
    thread_wrapper.write_text(f'#!/bin/sh\nOPENBLAS_NUM_THREADS=2 exec "{sys.executable}" '
                              f'"{FIXTURES / "fake-program.py"}" "$@"\n')
    thread_wrapper.chmod(0o755)
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                           "binary64", "--program", str(thread_wrapper), "--work-dir", str(tree.parent / "work"))
    check("more than one thread fails", code == 1 and "linear-algebra threads" in stdout, stdout)

    # check-regression-files on a valid tree, then on broken copies.
    code, stdout, _ = check_files(tree)
    check("tree valid after the runs", code == 0, stdout)
    broken_checks(tree)


def broken_checks(tree: Path) -> None:
    def broken(label: str, change, expected: str) -> None:
        copy = SCRATCH / f"broken-{re.sub('[^a-z]+', '-', label)}"
        shutil.copytree(tree, copy)
        change(copy)
        code, stdout, _ = check_files(copy)
        check(f"check-regression-files rejects {label}", code == 1 and expected in stdout, stdout)

    case = f"{MILESTONE}/{CASE}"
    broken("a case outside a milestone directory", lambda t: shutil.copytree(t / case, t / "cases/fake-h2-other"),
           "unexpected entry in the regression directory")
    broken("a milestone directory with the short name", lambda t: (t / MILESTONE).rename(t / "M0"),
           "unexpected entry in the regression directory")
    broken("a milestone directory with five digits", lambda t: (t / "M00001").mkdir(),
           "unexpected entry in the regression directory")
    broken("a file at the top level", lambda t: (t / "M000001").write_text("x"),
           "unexpected entry in the regression directory")
    broken("a file in a milestone directory", lambda t: (t / MILESTONE / "notes.txt").write_text("x"),
           "unexpected file in a milestone directory")

    def set_version(path: Path, version: str) -> None:
        document = load_file(path)
        document["schema"]["version"] = number(version)
        path.write_bytes(dump_bytes(document))
    broken("a wrong schema version of a comparison",
           lambda t: set_version(t / case / "comparison.json", "2"), "is not the current version 1")
    broken("a wrong schema version of a self reference",
           lambda t: set_version(t / case / "self-reference.binary64.json", "1"), "is not the current version 3")
    broken("a wrong schema version of an input", lambda t: set_version(t / case / "input.json", "3"),
           "is not the current version 2")

    def tamper(t: Path) -> None:
        path = t / case / "self-reference.binary64" / "input.orbital_energies.bin"
        data = bytearray(path.read_bytes())
        data[0] ^= 1
        path.write_bytes(bytes(data))
    broken("a tampered side car", tamper, "SHA-256")
    broken("a hand-edited self reference", lambda t: (t / case / "self-reference.binary64.json").write_text(
        json.dumps(json.loads((t / case / "self-reference.binary64.json").read_text()))), "form the MahoQC writer")
    broken("an unknown file in a case", lambda t: (t / case / "notes.txt").write_text("x"), "unexpected file")
    broken("a case in two milestone directories",
           lambda t: shutil.copytree(t / case, t / "M000001" / CASE),
           "is in the milestone directories M000000 and M000001")
    broken("a badly named case", lambda t: (t / case).rename(t / MILESTONE / "fakecase"),
           "<method>-<molecule>-<variant>")

    def edit_input(t: Path, change) -> None:
        path = t / case / "input.json"
        document = load_file(path)
        change(document)
        path.write_bytes(dump_bytes(document))
    broken("an input that is not binary64",
           lambda t: edit_input(t, lambda d: d["numerics"].update(scalar_type="binary32")), "names binary64")
    broken("an input with two threads",
           lambda t: edit_input(t, lambda d: d["numerics"].update(threads=number("2"))), "one thread")
    broken("an inline geometry", lambda t: edit_input(t, lambda d: d["system"].update(
        geometry={"atoms": []})), "never copies it")
    broken("a geometry without provenance", lambda t: (t / "molecules/h2.provenance.json").unlink(),
           "has no provenance record")
    broken("a malformed geometry", lambda t: (t / "molecules/h2.xyz").write_text("2\nc\nH 0 0 0\n"),
           "2 atoms are announced")
    broken("a self reference of an unlisted type",
           lambda t: shutil.copy(t / case / "self-reference.binary64.json", t / case / "self-reference.binary128x.json"),
           "does not list the scalar type")


def test_empty_tree() -> None:
    tree = SCRATCH / "empty" / "regressions"
    (tree / "molecules").mkdir(parents=True)
    (tree / "molecules" / ".gitkeep").write_text("")
    (tree / "README.md").write_text("x\n")
    code, stdout, _ = tool("run-regression", "--list", "--regression-dir", str(tree))
    check("empty tree lists no test", code == 0 and stdout == "", stdout)
    code, stdout, _ = tool("check-regression-files", "--regression-dir", str(tree), "--repository-root", str(ROOT))
    check("empty tree is valid", code == 0, stdout)
    # A milestone directory without a case holds only its README.md.
    (tree / MILESTONE).mkdir()
    (tree / MILESTONE / "README.md").write_text("M0 has no case yet.\n")
    code, stdout, _ = tool("check-regression-files", "--regression-dir", str(tree), "--repository-root", str(ROOT))
    check("a milestone directory holding only README.md is valid", code == 0, stdout)
    for name in ("M0", MILESTONE):
        code, stdout, _ = tool("run-regression", "--milestone", name, "--regression-dir", str(tree),
                               "--bin-dir", str(tree), "--work-dir", str(tree.parent / "work"))
        check(f"empty milestone {name} passes", code == 0 and "0 of 0 run(s) passed" in stdout, stdout)
    code, stdout, stderr = tool("run-regression", "--milestone", "M1", "--regression-dir", str(tree),
                                "--bin-dir", str(tree))
    check("missing milestone directory fails", code == 1 and "M000001" in stderr, stderr)
    for name in ("M01", "M0000001", "m0", "M00000", "M\u0660"):
        code, stdout, stderr = tool("run-regression", "--milestone", name, "--regression-dir", str(tree),
                                    "--bin-dir", str(tree))
        check(f"--milestone {name!r} is a usage error", code == 2 and "not a milestone name" in stderr, stderr)
    code, stdout, _ = tool("check-regression-files")
    check("the repository's regression files are valid", code == 0, stdout)


def test_milestone_directories() -> None:
    """Membership is the directory; milestones are ordered and cumulative by number."""
    tree, bin_directory = make_tree("milestones")
    for tag in ("binary64", "binary32", "binary128", "mpfr-256"):
        update(tree, bin_directory, tag)
    # Cases of M2 and M10; M10 sorts after M2 by number (and, padded, by name).
    for directory, name in (("M000010", "fake-h2-tenth"), ("M000002", "fake-h2-second")):
        shutil.copytree(tree / MILESTONE / CASE, tree / directory / name)
    regression_tree = Tree(tree, ROOT)
    check("milestones in numeric order",
          regression_tree.milestones() == [("M0", [CASE]), ("M2", ["fake-h2-second"]), ("M10", ["fake-h2-tenth"])],
          str(regression_tree.milestones()))
    check("cumulative up to M2", regression_tree.cases_up_to("M2") == [CASE, "fake-h2-second"])
    check("cumulative up to M000010",
          regression_tree.cases_up_to("M000010") == [CASE, "fake-h2-second", "fake-h2-tenth"])
    check("a milestone without a directory is refused",
          raises(lambda: regression_tree.cases_up_to("M1"), DocumentError) is not None)
    check("a case knows its milestone", regression_tree.load_case("fake-h2-tenth").milestone == "M10")
    code, stdout, _ = check_files(tree)
    check("a tree with three milestone directories is valid", code == 0, stdout)
    code, stdout, _ = tool("run-regression", "--list", "--regression-dir", str(tree), "--enabled-types", "binary64")
    check("the listing uses the short milestone names in milestone order",
          code == 0 and stdout.splitlines() == [f"test\t{CASE}\tbinary64\tM0\tfast\tmahoqc-fake\tsuccess",
                                                "test\tfake-h2-second\tbinary64\tM2\tfast\tmahoqc-fake\tsuccess",
                                                "test\tfake-h2-tenth\tbinary64\tM10\tfast\tmahoqc-fake\tsuccess"], stdout)
    code, stdout, _ = tool("run-regression", "--milestone", "M000002", "--regression-dir", str(tree),
                           "--enabled-types", "binary64", "--bin-dir", str(bin_directory),
                           "--work-dir", str(tree.parent / "work"))
    check("a milestone run covers its cases and the earlier ones only",
          code == 0 and "2 of 2 run(s) passed" in stdout and "fake-h2-tenth" not in stdout
          and "case fake-h2-second, scalar type binary64, milestone M2" in stdout, stdout)
    scratch_input = tree.parent / "work" / "binary64" / "fake-h2-second" / "M000002" / "fake-h2-second" / "input.json"
    check("the scratch copy mirrors the milestone directory", scratch_input.is_file(), str(scratch_input))


def test_gausslet_series() -> None:
    """G milestones: cumulative among themselves and after all of M; an M milestone needs none."""
    tree, bin_directory = make_tree("series")
    for tag in ("binary64", "binary32", "binary128", "mpfr-256"):
        update(tree, bin_directory, tag)
    for directory, name in (("G000004", "fake-h2-lattice"), ("G000012", "fake-h2-later"),
                            ("M000010", "fake-h2-tenth")):
        shutil.copytree(tree / MILESTONE / CASE, tree / directory / name)
    regression_tree = Tree(tree, ROOT)
    check("the G milestones follow all M milestones",
          [name for name, _ in regression_tree.milestones()] == ["M0", "M10", "G4", "G12"],
          str(regression_tree.milestones()))
    everything = [CASE, "fake-h2-tenth", "fake-h2-lattice", "fake-h2-later"]
    for name, count in (("M0", 1), ("M10", 2), ("M000010", 2), ("G4", 3), ("G000004", 3), ("G12", 4)):
        check(f"cases up to {name}", regression_tree.cases_up_to(name) == everything[:count])
    for name in ("G5", "M4"):
        error = raises(lambda: regression_tree.cases_up_to(name), DocumentError)
        check(f"{name} without a directory is refused", error is not None, str(error))
    check("a case knows its G milestone", regression_tree.load_case("fake-h2-lattice").milestone == "G4")
    code, stdout, _ = check_files(tree)
    check("a tree with G directories is valid", code == 0, stdout)
    code, stdout, _ = tool("run-regression", "--list", "--regression-dir", str(tree), "--enabled-types", "binary64")
    check("the listing has the G names", "test\tfake-h2-lattice\tbinary64\tG4\tfast" in stdout, stdout)
    code, stdout, _ = tool("run-regression", "--milestone", "G000004", "--regression-dir", str(tree),
                           "--enabled-types", "binary64", "--bin-dir", str(bin_directory),
                           "--work-dir", str(tree.parent / "work"))
    check("a run of a G milestone", code == 0 and "3 of 3 run(s) passed" in stdout and "later" not in stdout, stdout)
    for name in ("G04", "g4", "GM4", "H000004", "MG4"):
        code, _, stderr = tool("run-regression", "--milestone", name, "--regression-dir", str(tree),
                               "--bin-dir", str(tree))
        check(f"--milestone {name!r} is a usage error", code == 2 and "not a milestone name" in stderr, stderr)
    (tree / "G4").mkdir()
    code, stdout, _ = check_files(tree)
    check("a directory with the short G name is refused", code == 1 and "unexpected entry" in stdout, stdout)
    samples = make_samples("series-samples")
    shutil.copytree(samples / MILESTONE / "h2-geometry-file", samples / "G000004" / "h2-lattice")
    code, stdout, _ = check_samples_tool(samples)
    check("a sample of a G milestone", code == 0 and "2 sample(s), 0 problem(s)" in stdout, stdout)


def test_reference_case() -> None:
    """Cases that run two and three programs (docs/design/regression-harness.md, "Chains of programs")."""
    base = SCRATCH / "two"
    tree, bin_directory = base / "regressions", base / "bin"
    first = "G000004/gausslet-he-sites"
    shutil.copytree(ROOT / "regressions" / first, tree / first)
    shutil.copytree(ROOT / "regressions" / "molecules", tree / "molecules")
    (tree / "README.md").write_text("x\n")
    name = "gausslet-mp2-he-refused"
    case = tree / "G000005" / name
    case.mkdir(parents=True)
    error = {"kind": "invalid_input", "location": "system.geometry", "message": "another molecule"}
    schema = {"version": 2, "name": "mahoqc-input"}
    system = json.loads((tree / first / "input.json").read_text())["system"]
    (case / "input.json").write_text(json.dumps({
        "schema": schema, "system": system, "numerics": {"scalar_type": "binary64"},
        "gausslet_mp2": {"reference": f"../../{first}/output.json", "functions": []}}))
    (case / "comparison.json").write_text(json.dumps({
        "schema": {"name": "mahoqc-comparison", "version": 1}, "program": "mahoqc-gausslet-mp2",
        "reference_case": "gausslet-he-sites", "speed": "fast", "quantities": [],
        "expected_errors": {"binary64": {"kind": error["kind"], "location": error["location"],
                                         "message_contains": ["another"], "justification": "test"}}}))
    code, stdout, _ = check_files(tree)
    check("a case with a reference case is valid", code == 0, stdout)

    # The first program gives the stored output with its files, the second one needs it.
    bin_directory.mkdir()
    scf, mp2 = bin_directory / "mahoqc-gausslet-scf", bin_directory / "mahoqc-gausslet-mp2"
    stored = tree / first / "self-reference.binary64"
    good = f"#!/bin/sh\ncp '{stored}'/* .\ncat '{stored}.json'\n"
    document = {"schema": {"name": "mahoqc-output", "version": 3}, "status": "error",
                "provenance": {"scalar_type": {"name": "binary64", "precision_bits": 53},
                               "threads": {"linear_algebra": 1}}, "error": error}
    mp2.write_text(f"#!/bin/sh\ntest -s ../../{first}/output.json && test -s ../../{first}/input.gausslet_orbitals.bin"
                   f" || exit 7\ncat <<'END'\n{json.dumps(document)}\nEND\nexit 1\n")

    def run(script: str) -> tuple[int, str]:
        scf.write_text(script)
        for path in (scf, mp2):
            path.chmod(0o755)
        code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", name, "--scalar-type",
                               "binary64", "--bin-dir", str(bin_directory), "--work-dir", str(base / "work"))
        return code, stdout
    code, stdout = run(good)
    check("both programs run, the reference first", code == 0, stdout)
    code, stdout = run("#!/bin/sh\nexit 1\n")
    check("a reference that fails is reported", code == 1 and "reference case gausslet-he-sites: the output is not"
          in stdout, stdout)
    code, stdout = run(good.replace("cat ", "rm input.gausslet_pair_0.bin; cat "))
    check("a reference without a file is reported", code == 1 and "reference case gausslet-he-sites" in stdout
          and "missing" in stdout, stdout)

    def broken(label: str, expected: str, comparison=None, document=None) -> None:
        copy = SCRATCH / f"two-{re.sub('[^a-z0-9]+', '-', label)}" / "regressions"
        shutil.copytree(tree, copy)
        for file, change in (("comparison.json", comparison), ("input.json", document)):
            if change:
                edit_json(copy / "G000005" / name / file, change)
        code, stdout, _ = check_files(copy)
        check(f"check-regression-files rejects {label}", code == 1 and expected in stdout, stdout)
    broken("no reference case", "required for mahoqc-gausslet-mp2", lambda d: d.pop("reference_case"))
    broken("a name that is none", "is not a case name", lambda d: d.update(reference_case="../x"))
    broken("an unknown case", "there is no case directory", lambda d: d.update(reference_case="gausslet-he-none"))
    broken("itself", "is no case of mahoqc-gausslet-scf", lambda d: d.update(reference_case=name))
    broken("another program with a reference case", "for no other program",
           lambda d: d.update(program="mahoqc-gausslet-scf"))
    broken("a type without a reference", "no successful run in binary32", lambda d: d["expected_errors"].update(
        binary32=d["expected_errors"]["binary64"]))
    broken("another path", "output.json is required", document=lambda d: d["gausslet_mp2"].update(reference="x.json"))

    # Three programs: a stored case of mahoqc-gausslet-mp2 with its own reference case is in the middle.
    middle = "G000005/gausslet-mp2-he-sites"
    shutil.copytree(ROOT / "regressions" / middle, tree / middle)
    last = "gausslet-cc-he-refused"
    case = tree / "G000006" / last
    case.mkdir(parents=True)
    (case / "input.json").write_text(json.dumps({
        "schema": schema, "system": system, "numerics": {"scalar_type": "binary64"},
        "gausslet_cc": {"space": f"../../{middle}/output.json"}}))
    comparison = json.loads((tree / "G000005" / name / "comparison.json").read_text())
    comparison |= {"program": "mahoqc-gausslet-cc", "reference_case": "gausslet-mp2-he-sites"}
    (case / "comparison.json").write_text(json.dumps(comparison))
    code, stdout, _ = check_files(tree)
    check("a case with a chain of reference cases is valid", code == 0, stdout)
    coupled, log = bin_directory / "mahoqc-gausslet-cc", base / "order"
    stored_space = tree / middle / "self-reference.binary64"
    second = (f"#!/bin/sh\necho mp2 >> '{log}'\ntest -s ../../{first}/output.json || exit 7\n"
              f"cp '{stored_space}'/* .\ncat '{stored_space}.json'\n")
    coupled.write_text(f"#!/bin/sh\necho cc >> '{log}'\ntest -s ../../{first}/output.json && "
                       f"test -s ../../{middle}/output.json || exit 7\n"
                       f"cat <<'END'\n{json.dumps(document)}\nEND\nexit 1\n")

    def run_chain(scf_script: str, mp2_script: str) -> tuple[int, str, str]:
        log.write_text("")
        scf.write_text(scf_script)
        mp2.write_text(mp2_script)
        for path in (scf, mp2, coupled):
            path.chmod(0o755)
        code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", last, "--scalar-type",
                               "binary64", "--bin-dir", str(bin_directory), "--work-dir", str(base / "work"))
        return code, stdout, log.read_text()
    counted = good.replace("#!/bin/sh\n", f"#!/bin/sh\necho scf >> '{log}'\n")
    code, stdout, order = run_chain(counted, second)
    check("three programs run in their order", code == 0 and order == "scf\nmp2\ncc\n", stdout + order)
    code, stdout, order = run_chain("#!/bin/sh\nexit 1\n", second)
    check("the first of three programs fails", code == 1 and order == "" and
          "reference case gausslet-he-sites" in stdout, stdout)
    code, stdout, order = run_chain(counted, second.replace("cat ", "rm *two_body.bin; cat "))
    check("the second of three programs lacks a file", code == 1 and order == "scf\nmp2\n" and
          "reference case gausslet-mp2-he-sites" in stdout, stdout)
    middle_input = tree / middle / "input.json"
    kept = middle_input.read_text()
    edit_json(middle_input, lambda d: d["gausslet_mp2"].update(reference=str(base / "old.json")))
    code, stdout, order = run_chain(counted, second)
    check("a middle case with a path of its own is not run", code == 1 and order == "" and
          f"gausslet_mp2.reference: ../../{first}/output.json is required" in stdout, stdout + order)
    middle_input.write_text(kept)
    for label, expected, comparison, document in (
            ("no case of the active space", "required for mahoqc-gausslet-mp2 and mahoqc-gausslet-cc",
             lambda d: d.pop("reference_case"), None),
            ("a determinant for an active space", "is no case of mahoqc-gausslet-mp2",
             lambda d: d.update(reference_case="gausslet-he-sites"), None),
            ("another path of the active space", "gausslet_cc.space: ../../G000005/gausslet-mp2-he-sites/output.json",
             None, lambda d: d["gausslet_cc"].update(space="x.json"))):
        copy = SCRATCH / f"three-{re.sub('[^a-z0-9]+', '-', label)}" / "regressions"
        shutil.copytree(tree, copy)
        for file, change in (("comparison.json", comparison), ("input.json", document)):
            if change:
                edit_json(copy / "G000006" / last / file, change)
        code, stdout, _ = check_files(copy)
        check(f"check-regression-files rejects {label}", code == 1 and expected in stdout, stdout)


def make_samples(name: str) -> Path:
    samples = SCRATCH / name / "samples"
    shutil.copytree(FIXTURES / "samples", samples)
    return samples


def check_samples_tool(samples: Path) -> tuple[int, str, str]:
    return tool("check-samples", "--samples-dir", str(samples))


def test_samples() -> None:
    samples = make_samples("samples")
    code, stdout, _ = check_samples_tool(samples)
    check("the fixture samples are valid", code == 0 and "1 sample(s), 0 problem(s)" in stdout, stdout)
    sample = f"{MILESTONE}/h2-geometry-file"

    def broken(label: str, change, expected: str) -> None:
        copy = SCRATCH / f"broken-sample-{re.sub('[^a-z0-9]+', '-', label)}" / "samples"
        shutil.copytree(samples, copy)
        change(copy)
        code, stdout, _ = check_samples_tool(copy)
        check(f"check-samples rejects {label}", code == 1 and expected in stdout, stdout)

    def edit_input(t: Path, change) -> None:
        edit_json(t / sample / "input.json", change)

    broken("a sample outside a milestone directory", lambda t: shutil.copytree(t / sample, t / "h2-other"),
           "unexpected entry in the samples directory")
    broken("a milestone directory with the short name", lambda t: (t / MILESTONE).rename(t / "M0"),
           "unexpected entry in the samples directory")
    broken("a file in a milestone directory", lambda t: (t / MILESTONE / "input.json").write_text("{}"),
           "unexpected file in a milestone directory")
    broken("a badly named sample", lambda t: (t / sample).rename(t / MILESTONE / "H2_Sample"),
           "is not a sample name")
    broken("a sample in two milestone directories",
           lambda t: shutil.copytree(t / sample, t / "M000003" / "h2-geometry-file"),
           "is in the milestone directories M000000 and M000003")
    broken("a sample without README.md", lambda t: (t / sample / "README.md").unlink(), "has a README.md")
    broken("an empty README.md", lambda t: (t / sample / "README.md").write_text("\n"), "is empty")
    broken("a sample without input.json", lambda t: (t / sample / "input.json").unlink(), "has an input.json")
    broken("a self reference in a sample",
           lambda t: (t / sample / "self-reference.binary64.json").write_text("{}"), "carries no reference values")
    broken("a comparison in a sample", lambda t: (t / sample / "comparison.json").write_text("{}"),
           "carries no reference values")
    broken("an unknown file in a sample", lambda t: (t / sample / "notes.txt").write_text("x"),
           "unexpected file in a sample directory")
    broken("an unused XYZ file", lambda t: (t / sample / "other.xyz").write_text("1\nx\nH 0 0 0\n"),
           "unexpected file in a sample directory")
    broken("a wrong schema version", lambda t: edit_input(t, lambda d: d["schema"].update(version=number("3"))),
           "is not the current version 2")
    broken("another schema", lambda t: edit_input(t, lambda d: d["schema"].update(name="mahoqc-output")),
           'not "mahoqc-input"')
    broken("a geometry outside the sample", lambda t: edit_input(
        t, lambda d: d["system"]["geometry"].update(file="../../../tree/molecules/h2.xyz")),
           "in its own directory")
    broken("a missing geometry file", lambda t: edit_input(
        t, lambda d: d["system"]["geometry"].update(file="absent.xyz")), "does not exist in the sample directory")
    broken("a malformed geometry", lambda t: (t / sample / "h2.xyz").write_text("2\nc\nH 0 0 0\n"),
           "2 atoms are announced")
    broken("an output directory outside the sample",
           lambda t: edit_input(t, lambda d: d.update(output={"directory": "../x"})), '".." component')

    # The input of the reference belongs to a sample of mahoqc-gausslet-mp2 only.
    broken("a reference input in another sample",
           lambda t: shutil.copy(t / sample / "input.json", t / sample / "reference-input.json"),
           "unexpected file in a sample directory")
    needs = {"gausslet_mp2": {"reference": "reference.json"}}
    broken("a missing reference input", lambda t: edit_input(t, lambda d: d.update(needs)), "has a reference-input.json")
    broken("a sample without the input of its active space", lambda t: (
        shutil.copy(t / sample / "input.json", t / sample / "reference-input.json"),
        edit_input(t, lambda d: d.update({"gausslet_cc": {"space": "space.json"}}))), "has a space-input.json")

    def wrong_reference(t: Path) -> None:
        shutil.copy(t / sample / "input.json", t / sample / "reference-input.json")
        edit_input(t, lambda d: d.update(needs))
        edit_json(t / sample / "reference-input.json", lambda d: d["schema"].update(version=number("1")))
    broken("a reference input of another version", wrong_reference, "is not the current version 2")

    # An inline geometry needs no file.
    copy = SCRATCH / "inline-sample" / "samples"
    shutil.copytree(samples, copy)
    (copy / sample / "h2.xyz").unlink()
    edit_input(copy, lambda d: d["system"].update(
        geometry={"unit": "bohr", "atoms": [{"element": "H", "position": [number("0"), number("0"), number("0")]}]}))
    code, stdout, _ = check_samples_tool(copy)
    check("a sample with an inline geometry is valid", code == 0, stdout)
    code, stdout, _ = check_samples_tool(SCRATCH / "no-such-samples")
    check("a missing samples directory is reported", code == 1 and "does not exist" in stdout, stdout)
    code, stdout, _ = tool("check-samples")
    check("the repository's samples are valid", code == 0, stdout)


# ---------------------------------------------------------------------------
# Migration


def rename_threads(document: dict) -> dict:
    """Test-only migration v3 -> v4 of mahoqc-output: provenance.threads becomes thread_counts."""
    provenance = document["provenance"]
    document["provenance"] = {("thread_counts" if key == "threads" else key): value
                              for key, value in provenance.items()}
    return document


def restore_threads(document: dict) -> dict:
    """Test-only migration v4 -> v3, the inverse of rename_threads, used for the round trip."""
    provenance = document["provenance"]
    document["provenance"] = {("threads" if key == "thread_counts" else key): value
                              for key, value in provenance.items()}
    return document


def change_digits(document: dict) -> dict:
    """A defective migration: the same value with another digit string."""
    rename_threads(document)
    text = document["results"]["total_energy"]["value"].text
    document["results"]["total_energy"]["value"] = JsonNumber(text.replace("e+00", "0e+00"))
    return document


THREADS_MOVED = {"provenance.threads": "provenance.thread_counts"}
THREADS_RESTORED = {"provenance.thread_counts": "provenance.threads"}


def rotate_results(document: dict) -> dict:
    """The reviewer's defective migration: results keys renamed by position."""
    results = document["results"]
    keys = list(results)
    document["results"] = {key: results[old] for key, old in zip(keys[1:] + keys[:1], keys)}
    return document


def test_m4_migration() -> None:
    case = Path(__file__).resolve().parents[1] / 'regressions/M000003/scf-rhf-water-sto3g'
    path = case / 'self-reference.binary64.json'
    expected = load_file(path)
    old = copy.deepcopy(expected)
    old['schema']['version'] = number('2')
    old['input']['schema']['version'] = number('1')
    del old['input']['symmetry'], old['results']['symmetry']
    convert = migration.MIGRATIONS['mahoqc-output', 2]
    new = convert.convert(copy.deepcopy(old))
    new['schema']['version'] = number('3')
    check('M3 water migration', new == expected and not migration.number_changes(path, old, new, convert))
    for keys in [('schema', 'name'), ('schema', 'version'), ('input', 'schema', 'name'),
                 ('input', 'schema', 'version'), ('provenance', 'version'),
                 ('input', 'system', 'geometry', 'atoms', 0, 'position', 0),
                 ('results', 'orbitals', 'spatial', 'coefficients', 'sha256'),
                 ('results', 'symmetry', 'selection')]:
        bad = copy.deepcopy(new)
        node = bad
        for key in keys[:-1]:
            node = node[key]
        node[keys[-1]] = number('99') if isinstance(node[keys[-1]], JsonNumber) else 'changed'
        check(f'refuse changed {keys}', bool(migration.number_changes(path, old, bad, convert)))
    del old['input']
    check('success needs echo', raises(lambda: convert.convert(old), ValueError) is not None)
    error = {'schema': old['schema'], 'status': 'error', 'error': {'location': None}}
    check('do not invent results on failure', convert.convert(copy.deepcopy(error)) == error)
    error['provenance'] = {'program': 'mahoqc-scf'}
    check('SCF error without echo stays absent', convert.convert(copy.deepcopy(error)) == error)
    for fields in ({}, {'method': {'name': 'foo'}}, {'method': {'name': 'rhf', 'guess': None}},
                   {'method': {'name': 'rhf', 'guess': {'kind': 'restart', 'record': None}}}):
        echo = dict(fields, schema={'name': 'mahoqc-input', 'version': number('1')})
        source = dict(error, input=echo)
        migrated = convert.convert(copy.deepcopy(source))
        migrated['schema']['version'] = number('3')
        check('migrate malformed SCF error echo', migrated['input'] == dict(
            fields, symmetry={'enabled': False}, schema={'name': 'mahoqc-input', 'version': number('2')})
            and not migration.number_changes(path, source, migrated, convert))
        if echo.get('method', {}).get('name') != 'rhf':
            success = dict(source, status='success', results={})
            check('SCF success requires a method', raises(lambda: convert.convert(success), ValueError) is not None)
    for selector in ('record', 'file'):
        guess = {'kind': 'restart', selector: {} if selector == 'record' else '../source/output.json'}
        doc = {'schema': {'name': 'mahoqc-input', 'version': number('1')},
               'method': {'name': 'rhf', 'guess': guess}}
        migrated = migration.input_1_to_2(doc)
        check('historical restart mode', migrated['symmetry'] == {'enabled': False} and
              guess[selector] == ({'symmetry': {'enabled': False}} if selector == 'record' else '../source/output.json'))


def test_migration() -> None:
    test_m4_migration()
    tree, bin_directory = make_tree("migration")
    for tag in ("binary64", "mpfr-256"):
        update(tree, bin_directory, tag)
    files = sorted(tree.rglob("*.json"))
    original = {path: path.read_bytes() for path in files}
    side_cars = {path: path.read_bytes() for path in tree.rglob("*") if path.is_file() and path.suffix != ".json"}
    references = [path for path in files if path.name.startswith("self-reference.")]

    def unchanged() -> bool:
        return all(path.read_bytes() == original[path] for path in files) and \
            all(path.read_bytes() == data for path, data in side_cars.items())

    forward = {("mahoqc-output", 3): Migration(rename_threads, THREADS_MOVED)}
    backward = {("mahoqc-output", 4): Migration(restore_threads, THREADS_RESTORED)}
    planned = plan(tree, "mahoqc-output", 3, forward)
    check("migration plans every self reference", sorted(item.path for item in planned) == references)
    write(planned)
    migrated = load_file(references[0])
    check("migrated to version 4", migrated["schema"]["version"].text == "4"
          and "thread_counts" in migrated["provenance"] and "threads" not in migrated["provenance"])
    check("other schemas untouched", all(path.read_bytes() == original[path] for path in files
                                         if path not in references))
    code, stdout, _ = check_files(tree)
    check("check-regression-files rejects the version-4 files", code == 1 and "version 4" in stdout, stdout)
    message = raises(lambda: plan(tree, "mahoqc-output", 3, forward), MigrationError)
    check("migration refuses files at another version", message is not None and "version 4, not 3" in message)
    write(plan(tree, "mahoqc-output", 4, backward, to_version=3))
    check("migration round trip is byte-identical", unchanged())

    # A number that moves without being declared is refused: the same
    # renaming without its path map.
    message = raises(lambda: plan(tree, "mahoqc-output", 3, {("mahoqc-output", 3): Migration(rename_threads)}),
                     MigrationError)
    check("migration refuses an undeclared move", message is not None and "provenance.thread_counts" in message,
          str(message))
    # The reviewer's key rotation keeps the sequence of numbers in document
    # order but moves every result to another key.
    message = raises(lambda: plan(tree, "mahoqc-output", 3, {("mahoqc-output", 3): Migration(rotate_results)}),
                     MigrationError)
    check("migration refuses the key rotation", message is not None and "results.total_energy" in message,
          str(message))
    message = raises(lambda: plan(tree, "mahoqc-output", 3, {
        ("mahoqc-output", 3): Migration(change_digits, THREADS_MOVED)}), MigrationError)
    check("migration refuses a changed number", message is not None and "changes from -1.1171516e+00" in message,
          str(message))
    message = raises(lambda: plan(tree, "mahoqc-output", 3, {
        ("mahoqc-output", 3): Migration(lambda d: dict(rename_threads(d), warnings=[JsonNumber("1")]),
                                        THREADS_MOVED)}), MigrationError)
    check("migration refuses an added number", message is not None and "not the declared place" in message,
          str(message))

    def change_checksum(document: dict) -> dict:
        description = document["results"]["orbital_energies"]
        description["sha256"] = "0" * 63 + "1"
        return document
    message = raises(lambda: plan(tree, "mahoqc-output", 3, {("mahoqc-output", 3): Migration(change_checksum)}),
                     MigrationError)
    check("migration refuses a changed side-car checksum", message is not None and "sha256" in message,
          str(message))
    check("refused migrations leave the files", unchanged())

    # Comparison specifications and external references are checked too: a
    # tolerance or an external value may not change.
    def change_tolerance(document: dict) -> dict:
        document["quantities"][0]["tolerance"]["absolute"]["binary32"] = "2e-3"
        return document
    message = raises(lambda: plan(tree, "mahoqc-comparison", 1,
                                  {("mahoqc-comparison", 1): Migration(change_tolerance)}), MigrationError)
    check("migration refuses a changed tolerance", message is not None and "1e-3" in message, str(message))

    def change_external(document: dict) -> dict:
        document["sources"][0]["quantities"][0]["value"] = "-1.1171516"
        return document
    message = raises(lambda: plan(tree, "mahoqc-external-reference", 1,
                                  {("mahoqc-external-reference", 1): Migration(change_external)}), MigrationError)
    check("migration refuses a changed external value", message is not None and "-1.1171516" in message,
          str(message))

    def rename_kind(document: dict) -> dict:
        for source in document["sources"]:
            source["origin"] = source.pop("kind")
        return document
    planned = plan(tree, "mahoqc-external-reference", 1,
                   {("mahoqc-external-reference", 1): Migration(rename_kind)})
    check("migration of external references without number changes", len(planned) == 1)
    check("planning changes nothing", unchanged())

    code, stdout, _ = tool("migrate-schema", "--schema", "mahoqc-output", "--from-version", "3",
                           "--regression-dir", str(tree))
    check("migrate-schema without a registered migration exits 1",
          code == 1 and "no migration" in stdout and unchanged(), stdout)
    code, stdout, _ = tool("migrate-schema", "--schema", "mahoqc-nothing", "--from-version", "1",
                           "--regression-dir", str(tree))
    check("migrate-schema with an unknown schema exits 1", code == 1, stdout)

    # The command line with a registered migration, run in this process so
    # that the registration is seen: the step of raising CURRENT_VERSIONS is
    # printed, and an unwritable directory gives exit 1 with every original
    # file unchanged.
    module = load_tool("migrate-schema")
    migration.MIGRATIONS[("mahoqc-output", 3)] = Migration(rename_threads, THREADS_MOVED)
    try:
        if hasattr(os, "geteuid") and os.geteuid() == 0:
            print("note: running as root; the unwritable-directory case of migrate-schema is skipped")
        else:
            locked = references[-1].parent
            locked.chmod(0o555)
            try:
                code, stdout, stderr = run_in_process(module.main, ["--schema", "mahoqc-output", "--from-version",
                                                                    "3", "--regression-dir", str(tree)])
            finally:
                locked.chmod(0o755)
            leftovers = [path for path in tree.rglob("*.partial")]
            check("migrate-schema with an unwritable directory exits 1 and changes nothing",
                  code == 1 and "Traceback" not in stderr and "not written" in stdout and unchanged()
                  and not leftovers, stdout + stderr)
        code, stdout, _ = run_in_process(module.main, ["--schema", "mahoqc-output", "--from-version", "3",
                                                       "--regression-dir", str(tree)])
        check("migrate-schema prints the CURRENT_VERSIONS step",
              code == 0 and 'NEXT STEP: raise CURRENT_VERSIONS["mahoqc-output"]' in stdout, stdout)
    finally:
        del migration.MIGRATIONS[("mahoqc-output", 3)]

    # The registered migration of mahoqc-output from version 1 to version 2
    # (M2 part C): a self reference taken back to version 1 (without
    # provenance.data_files) gains "data_files": [] after constants_set, a run
    # record gains "data_directory": null, and no number moves or changes.
    fresh, fresh_bin = make_tree("migration-1-2")
    for tag in ("binary64", "mpfr-256"):
        update(fresh, fresh_bin, tag)
    original = {path: path.read_bytes() for path in fresh.rglob("*.json")}
    version_1 = fresh.parent / "version-1"
    shutil.copytree(fresh, version_1)
    for path in sorted(version_1.rglob("self-reference.*.json")):
        document = load_file(path)
        document["schema"]["version"] = JsonNumber("1")
        del document["provenance"]["data_files"]
        path.write_bytes(dump_bytes(document))
    before = {path: path.read_bytes() for path in version_1.rglob("self-reference.*.json")}
    planned = plan(version_1, "mahoqc-output", 1)
    check("the registered migration plans every self reference", len(planned) == len(before) > 0)
    write(planned)
    for path in before:
        migrated = load_file(path)
        keys = list(migrated["provenance"])
        check(f"migration 1 -> 2 of {path.name}", migrated["schema"]["version"].text == "2"
              and migrated["provenance"]["data_files"] == []
              and keys[keys.index("constants_set") + 1] == "data_files"
              and path.read_bytes() == original[fresh / path.relative_to(version_1)].replace(b'"version": 3', b'"version": 2', 1), str(keys))
    with_run = {"schema": {"name": "mahoqc-output", "version": JsonNumber("1")},
                "provenance": {"constants_set": "CODATA2022", "threads": {}},
                "run": {"started": "x", "wall_time": {"value": JsonNumber("1e+00"), "unit": "second"}}}
    converted = migration.output_1_to_2(copy.deepcopy(with_run))
    check("migration 1 -> 2 adds run.data_directory", list(converted["run"]) == ["started", "wall_time",
                                                                                 "data_directory"]
          and converted["run"]["data_directory"] is None)
    check("migration 1 -> 2 refuses a document with data_files",
          raises(lambda: migration.output_1_to_2(converted), ValueError) is not None)

    # The inputs of the samples are migrated with the inputs of the cases: by
    # default from samples/ next to the regression directory.
    samples = tree.parent / "samples"
    shutil.copytree(FIXTURES / "samples", samples)
    sample_input = samples / MILESTONE / "h2-geometry-file" / "input.json"
    case_input = tree / MILESTONE / CASE / "input.json"
    identity = {("mahoqc-input", 2): Migration(lambda document: document)}
    planned = plan(tree, "mahoqc-input", 2, identity, other_roots=(samples,))
    check("an input migration covers the case and sample inputs",
          sorted(item.path for item in planned) == sorted([case_input, sample_input]),
          str([item.path for item in planned]))
    check("an absent samples directory is skipped",
          [item.path for item in plan(tree, "mahoqc-input", 2, identity, other_roots=(SCRATCH / "none",))]
          == [case_input])
    migration.MIGRATIONS[("mahoqc-input", 2)] = identity[("mahoqc-input", 2)]
    try:
        code, stdout, _ = run_in_process(module.main, ["--schema", "mahoqc-input", "--from-version", "2",
                                                       "--regression-dir", str(tree), "--dry-run"])
        check("migrate-schema finds the samples next to the regression directory",
              code == 0 and f"would migrate {sample_input}" in stdout and f"would migrate {case_input}" in stdout,
              stdout)
        empty_samples = SCRATCH / "empty-samples"
        empty_samples.mkdir()
        code, stdout, _ = run_in_process(module.main, ["--schema", "mahoqc-input", "--from-version", "2",
                                                       "--regression-dir", str(tree), "--dry-run",
                                                       "--samples-dir", str(empty_samples)])
        check("migrate-schema --samples-dir replaces the default",
              code == 0 and str(sample_input) not in stdout, stdout)
        # Only the default samples directory may be absent: an explicit one
        # that does not exist is a usage error.
        code, stdout, stderr = run_in_process(module.main, ["--schema", "mahoqc-input", "--from-version", "2",
                                                            "--regression-dir", str(tree), "--dry-run",
                                                            "--samples-dir", str(SCRATCH / "none")])
        check("migrate-schema with a missing explicit --samples-dir is a usage error",
              code == 2 and "--samples-dir" in stderr and "would migrate" not in stdout, stdout + stderr)
        # A symbolic link under the samples refuses the migration.
        link = samples / MILESTONE / "h2-linked"
        link.symlink_to(samples / MILESTONE / "h2-geometry-file", target_is_directory=True)
        try:
            code, stdout, _ = run_in_process(module.main, ["--schema", "mahoqc-input", "--from-version", "2",
                                                           "--regression-dir", str(tree), "--dry-run"])
            check("migrate-schema refuses a symbolic link under samples/",
                  code == 1 and f"REFUSED {link}: a symbolic link" in stdout, stdout)
        finally:
            link.unlink()
    finally:
        del migration.MIGRATIONS[("mahoqc-input", 2)]


# ---------------------------------------------------------------------------
# Symbolic links, ignored entries, escaped names, and the top-level entries
# (docs/design/regression-harness.md, "Milestone directories" and "Samples")


def test_links_and_ignored_entries() -> None:
    tree, bin_directory = make_tree("links")
    for tag in ("binary64", "binary32", "binary128", "mpfr-256"):
        update(tree, bin_directory, tag)
    code, stdout, _ = check_files(tree)
    check("the tree for the link tests is valid", code == 0, stdout)
    case = f"{MILESTONE}/{CASE}"
    outside = SCRATCH / "links-outside"
    shutil.copytree(tree / case, outside / "fake-h2-outside")

    def copy_of(label: str) -> Path:
        copy = SCRATCH / f"links-{re.sub('[^a-z0-9]+', '-', label)}" / "regressions"
        shutil.copytree(tree, copy)
        return copy

    def listing(copy: Path) -> tuple[int, str, str]:
        return tool("run-regression", "--list", "--regression-dir", str(copy))

    # A symbolic milestone directory, pointing outside the tree, is reported
    # and not followed: its case is never listed.
    copy = copy_of("milestone")
    (copy / "M000004").symlink_to(outside, target_is_directory=True)
    code, stdout, _ = check_files(copy)
    check("check-regression-files reports a symbolic milestone directory",
          code == 1 and f"{copy / 'M000004'}: a symbolic link" in stdout and "fake-h2-outside" not in stdout, stdout)
    code, stdout, stderr = listing(copy)
    check("a symbolic milestone directory stops the listing and is not followed",
          code == 1 and "symbolic link" in stderr and "fake-h2-outside" not in stdout + stderr, stdout + stderr)

    copy = copy_of("case directory")
    (copy / "M000001").mkdir()
    (copy / "M000001" / "fake-h2-outside").symlink_to(outside / "fake-h2-outside", target_is_directory=True)
    code, stdout, _ = check_files(copy)
    check("check-regression-files reports a symbolic case directory",
          code == 1 and f"{copy / 'M000001' / 'fake-h2-outside'}: a symbolic link" in stdout, stdout)
    check("a symbolic case directory is not listed", "fake-h2-outside" not in listing(copy)[1])

    # A symbolic file of a case makes the case invalid: no file is read
    # through the link.
    for label, name in (("input", "input.json"), ("comparison", "comparison.json"),
                        ("self reference", "self-reference.binary64.json"),
                        ("side car", "self-reference.binary64/input.orbital_energies.bin")):
        copy = copy_of(f"case file {label}")
        path = copy / case / name
        target = outside / "fake-h2-outside" / name
        path.unlink()
        path.symlink_to(target)
        code, stdout, _ = check_files(copy)
        check(f"check-regression-files reports a symbolic {label} of a case",
              code == 1 and f"{path}: a symbolic link" in stdout, stdout)
        code, stdout, _ = listing(copy)
        check(f"a case with a symbolic {label} is listed as invalid",
              code == 0 and stdout.startswith(f"invalid\t{CASE}\tM0\t") and "symbolic link" in stdout, stdout)
    copy = copy_of("molecule")
    geometry = copy / "molecules" / "h2.xyz"
    geometry.unlink()
    geometry.symlink_to(tree / "molecules" / "h2.xyz")
    code, stdout, _ = check_files(copy)
    check("check-regression-files reports a symbolic geometry in molecules/",
          code == 1 and f"{geometry}: a symbolic link" in stdout, stdout)
    code, stdout, _ = listing(copy)
    check("a case whose geometry is a symbolic link is listed as invalid",
          code == 0 and stdout.startswith(f"invalid\t{CASE}\t") and "symbolic link" in stdout, stdout)
    copy = copy_of("molecules directory")
    shutil.move(copy / "molecules", copy.parent / "molecules")
    (copy / "molecules").symlink_to(copy.parent / "molecules", target_is_directory=True)
    code, stdout, _ = check_files(copy)
    check("check-regression-files reports a symbolic molecules directory",
          code == 1 and f"{copy / 'molecules'}: a symbolic link" in stdout, stdout)

    # The top-level README.md is a regular file and molecules a directory.
    copy = copy_of("readme directory")
    (copy / "README.md").unlink(missing_ok=True)
    (copy / "README.md").mkdir()
    code, stdout, _ = check_files(copy)
    check("check-regression-files reports a top-level README.md that is a directory",
          code == 1 and "README.md of the regression directory is a regular file" in stdout, stdout)
    copy = copy_of("molecules file")
    shutil.rmtree(copy / "molecules")
    (copy / "molecules").write_text("x")
    code, stdout, _ = check_files(copy)
    check("check-regression-files reports a top-level molecules that is a file",
          code == 1 and "molecules of the regression directory is a directory" in stdout, stdout)

    # Entries whose name begins with "." are ignored at every level.
    copy = copy_of("ignored")
    for directory in (copy, copy / MILESTONE, copy / case, copy / "molecules",
                      copy / case / "self-reference.binary64"):
        (directory / ".DS_Store").write_text("x")
    (copy / ".hidden-directory").mkdir()
    code, stdout, _ = check_files(copy)
    check("check-regression-files ignores .DS_Store at every level", code == 0, stdout)
    code, stdout, _ = listing(copy)
    check("the listing ignores .DS_Store at every level",
          code == 0 and stdout.startswith(f"test\t{CASE}\t"), stdout)

    # A name with a control character is shown escaped.
    copy = copy_of("escaped")
    (copy / MILESTONE / "fake\x1bh2\nbad").mkdir()
    code, stdout, _ = check_files(copy)
    check("check-regression-files escapes control characters of a name",
          code == 1 and "fake\\x1bh2\\nbad" in stdout and "\x1b" not in stdout, repr(stdout))
    code, stdout, stderr = listing(copy)
    check("run-regression escapes control characters of a name",
          code == 1 and "fake\\x1bh2\\nbad" in stderr and "\x1b" not in stderr, repr(stderr))

    # The samples.
    samples = make_samples("links-samples")
    sample = samples / MILESTONE / "h2-geometry-file"
    outside_sample = SCRATCH / "links-samples-outside" / "h2-outside"
    shutil.copytree(sample, outside_sample)

    def sample_copy(label: str) -> Path:
        copy = SCRATCH / f"links-samples-{re.sub('[^a-z0-9]+', '-', label)}" / "samples"
        shutil.copytree(samples, copy)
        return copy

    copy = sample_copy("milestone")
    (copy / "M000004").symlink_to(outside_sample.parent, target_is_directory=True)
    code, stdout, _ = check_samples_tool(copy)
    check("check-samples reports a symbolic milestone directory and does not follow it",
          code == 1 and f"{copy / 'M000004'}: a symbolic link" in stdout and "1 sample(s)" in stdout, stdout)
    copy = sample_copy("sample directory")
    (copy / MILESTONE / "h2-outside").symlink_to(outside_sample, target_is_directory=True)
    code, stdout, _ = check_samples_tool(copy)
    check("check-samples reports a symbolic sample directory",
          code == 1 and f"{copy / MILESTONE / 'h2-outside'}: a symbolic link" in stdout and "1 sample(s)" in stdout,
          stdout)
    for name in ("h2.xyz", "input.json", "README.md"):
        copy = sample_copy(f"file {name}")
        path = copy / MILESTONE / "h2-geometry-file" / name
        path.unlink()
        path.symlink_to(outside_sample / name)
        code, stdout, _ = check_samples_tool(copy)
        check(f"check-samples reports a symbolic {name} of a sample",
              code == 1 and stdout.count(f"{path}: a symbolic link") == 1, stdout)
    copy = sample_copy("extra file")
    (copy / MILESTONE / "h2-geometry-file" / "notes.txt").symlink_to(outside_sample / "README.md")
    code, stdout, _ = check_samples_tool(copy)
    check("check-samples reports another symbolic file of a sample",
          code == 1 and "notes.txt: a symbolic link" in stdout, stdout)

    copy = sample_copy("ignored")
    for directory in (copy, copy / MILESTONE, copy / MILESTONE / "h2-geometry-file"):
        (directory / ".DS_Store").write_text("x")
    code, stdout, _ = check_samples_tool(copy)
    check("check-samples ignores .DS_Store at every level", code == 0 and "1 sample(s)" in stdout, stdout)
    copy = sample_copy("hidden geometry")
    shutil.move(copy / MILESTONE / "h2-geometry-file" / "h2.xyz", copy / MILESTONE / "h2-geometry-file" / ".h2.xyz")
    edit_json(copy / MILESTONE / "h2-geometry-file" / "input.json",
              lambda d: d["system"]["geometry"].update(file=".h2.xyz"))
    code, stdout, _ = check_samples_tool(copy)
    check("check-samples rejects a geometry file whose name begins with a dot",
          code == 1 and "does not begin with" in stdout, stdout)

    copy = sample_copy("escaped")
    edit_json(copy / MILESTONE / "h2-geometry-file" / "input.json",
              lambda d: d["system"]["geometry"].update(file="\u0000.xyz"))
    (copy / MILESTONE / "h2\x07bell").mkdir()
    code, stdout, _ = check_samples_tool(copy)
    check("check-samples escapes control characters of names",
          code == 1 and "\\x00.xyz" in stdout and "h2\\x07bell" in stdout and "\x00" not in stdout
          and "\x07" not in stdout, repr(stdout))


def load_tool(name: str):
    """A tool loaded as a module, so that a test can call its main()."""
    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), TOOLS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run_in_process(main, arguments: list[str]) -> tuple[int, str, str]:
    stdout, stderr = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
        try:
            code = main(arguments)
        except SystemExit as exit_request:
            code = exit_request.code
    return code, stdout.getvalue(), stderr.getvalue()


# ---------------------------------------------------------------------------
# Command lines and agreement with modules/io


def test_command_lines() -> None:
    for name in ("run-regression", "compare-output", "update-reference", "migrate-schema", "check-regression-files",
                 "check-samples"):
        code, stdout, _ = tool(name, "--help")
        check(f"{name} --help exits 0", code == 0 and "usage:" in stdout)
        code, _, stderr = tool(name, "--no-such-option")
        check(f"{name} usage error exits 2", code == 2 and "usage:" in stderr)
    code, _, _ = tool("run-regression", "--case", CASE)
    check("run-regression --case without --scalar-type exits 2", code == 2)


def test_versions_agree_with_io() -> None:
    for header, name in (("input.hpp", "mahoqc-input"), ("output.hpp", "mahoqc-output")):
        text = (ROOT / "modules" / "io" / "include" / "mahoqc" / "io" / header).read_text()
        match = re.search(r"_schema_version = ([0-9]+);", text)
        check(f"{name} version agrees with modules/io",
              match is not None and int(match.group(1)) == CURRENT_VERSIONS[name])


def test_input_for_scalar_type() -> None:
    document = load_file(FIXTURES / "tree" / MILESTONE / CASE / "input.json")
    for tag, expected in (("binary32", {"scalar_type": "binary32"}),
                          ("mpfr-512", {"scalar_type": "mpfr", "precision_bits": number("512")})):
        changed = input_for_scalar_type(document, exact.parse_scalar_tag(tag))
        rest_equal = {k: v for k, v in changed.items() if k != "numerics"} == \
            {k: v for k, v in document.items() if k != "numerics"}
        check(f"input for {tag} changes only numerics", changed["numerics"] == expected and rest_equal)
    check("input for the case left unchanged", document["numerics"] == {"scalar_type": "binary64"})


def test_scf_threshold_echo() -> None:
    original = Tree(FIXTURES / "tree").load_case(CASE)
    document = copy.deepcopy(original.input)
    document["numerics"]["thresholds"] = {"energy_change": "1.0e-8"}
    spec = parse_comparison(dict(comparison_document(integer_entry()), program="mahoqc-scf"), "test")
    case = Case(CASE, original.directory, document, spec, None)
    scalar = exact.parse_scalar_tag("binary64")
    effective = {"energy_change": number("1e-8"), "overlap_eigenvalue": number("1e-14"),
                 "orbital_gradient": number("1e-11")}
    echo = expected_echo(case, scalar, output={"thresholds": effective})
    check("SCF threshold echo preserves overrides and uses recorded defaults",
          echo["numerics"]["thresholds"] == dict(effective, energy_change="1.0e-8"))
    for malformed in (None, {}, dict(effective, orbital_gradient="0"), dict(effective, extra="1")):
        check("invalid effective SCF thresholds are rejected",
              raises(lambda: expected_echo(case, scalar, output={"thresholds": malformed}), DocumentError)
              is not None)

    document['numerics']['thresholds'] = {'symmetry_distance': '0.0010'}
    document['basis'] = {'name': 'sto-3g'}
    for program in ('mahoqc-scf', 'mahoqc-symmetry'):
        spec = parse_comparison(dict(comparison_document(integer_entry()), program=program), 'test')
        case = Case(CASE, original.directory, document, spec, None)
        defaults = effective if program == 'mahoqc-scf' else {'overlap_eigenvalue': number('1e-14')}
        limits = dict(defaults, symmetry_distance='1e-3', symmetry_arithmetic='1e-14')
        echo = expected_echo(case, scalar, output={'thresholds': limits})
        check('only the requested distance enters the echo',
              echo['numerics']['thresholds'] == dict(defaults, symmetry_distance='0.0010'))
        check('override requires symmetry diagnostics', raises(lambda: expected_echo(
            case, scalar, output={'thresholds': defaults}), DocumentError) is not None)
        for key in ('symmetry_distance', 'symmetry_arithmetic'):
            for bad in (None, number('0'), '-1', 'garbage', 'NaN', '1e999', '1e-999', True):
                malformed = dict(limits, **{key: bad})
                check(f'{program} rejects invalid {key}: {bad}', raises(lambda: expected_echo(
                    case, scalar, output={'thresholds': malformed}), DocumentError) is not None)
            missing = dict(limits)
            del missing[key]
            check(f'{program} rejects missing {key}', raises(lambda: expected_echo(
                case, scalar, output={'thresholds': missing}), DocumentError) is not None)
        # Exact binary32 rounding of 0.001 is 8589935 / 2**33. A binary64
        # calculation must distinguish it from the original override.
        rounded = dict(limits, symmetry_distance='0.001000000047497451305389404296875')
        echo = expected_echo(case, exact.parse_scalar_tag('binary32'), output={'thresholds': rounded})
        check('rounded effective distance leaves echo text intact',
              echo['numerics']['thresholds']['symmetry_distance'] == '0.0010')
        check('different positive distance rejected', raises(lambda: expected_echo(
            case, scalar, output={'thresholds': rounded}), DocumentError) is not None)
        del limits['overlap_eigenvalue']
        check('missing cutoff refused', raises(lambda: expected_echo(
            case, scalar, output={'thresholds': limits}), DocumentError) is not None)


def test_wide_defaults() -> None:
    """A default of `optimization` in a wide type: any text of the rounded default, and none of its neighbors."""
    def given(value):
        return {"value": value, "unit": "bohr"}
    for tag, digits in (("binary128", 36), ("mpfr-256", 80)):
        scalar = exact.parse_scalar_tag(tag)
        for text in ("3e-01", "1e+00", "5e-01"):
            rounded = exact.round_significand(Fraction(text), scalar.precision_bits)
            spacing = Fraction(2)**-scalar.precision_bits  # half of the one above 1, that below 1, twice that below 1/2

            def verdict(output) -> str | None:
                section = {"max_iterations": number("100"), "radius": given(number(text))}
                message = raises(lambda: wide_defaults(section, {}, output, scalar), DocumentError)
                if message is None:
                    check(f"wide default {text}: text of the output",
                          section["radius"] == output["input"]["optimization"]["radius"])
                return message

            def written(value):
                return {"input": {"optimization": {"radius": given(value)}}}
            decimal = [f"{int((rounded + k * spacing) * 10**digits)}e-{digits}" for k in (0, -1, 2)]
            check(f"wide default {text} in {tag}", verdict(written(decimal[0])) is None)
            for bad in (*decimal[1:], "0", "-1", "nan", "x", "1e99999999999999999999", number(text), None, {}):
                check(f"wide default {text} in {tag}: {bad}", verdict(written(bad)) is not None)
            for bad in (None, {}, {"input": None}, {"input": {"optimization": []}}, {"input": {"optimization": {"radius": text}}}):
                check(f"wide default {text} in {tag}: {bad}", verdict(bad) is not None)
    section = {"radius": given("0.30")}
    wide_defaults(section, section, None, scalar)
    check("a supplied radius keeps its text", section == {"radius": given("0.30")})


def test_symmetry_regression() -> None:
    tree = Tree(ROOT / 'regressions')
    case = tree.load_case('sym-detect-octahedron')
    scalar = exact.parse_scalar_tag('binary32')
    output = load_file(case.self_reference_path(scalar.tag))
    # Substitute a working group without touching geometry, rank or any
    # comparison.json quantity. Exercise the runner, not just the helper.
    program = SCRATCH / 'stand-in'
    program.write_text('#!/bin/sh\ncat "$(dirname "$0")/result.json"\n')
    program.chmod(0o755)

    def run():
        (SCRATCH / 'result.json').write_bytes(dump_bytes(output))
        return tool('run-regression', '--case', case.name, '--scalar-type', scalar.tag,
                    '--program', str(program), '--work-dir', str(SCRATCH / 'work'))

    code, stdout, stderr = run()
    check('unchanged Oh accepted', code == 0, stdout + stderr)
    output['results']['symmetry']['working_group'] = 'C1'
    code, stdout, stderr = run()
    check('same-rank C1 rejected', code == 1 and 'working_group' in stdout, stdout + stderr)
    output['results']['symmetry']['working_group'] = 'Oh'
    output['thresholds']['symmetry_arithmetic'] = 'garbage'
    code, stdout, stderr = run()
    check('fresh invalid arithmetic rejected', code == 1 and 'symmetry_arithmetic' in stdout, stdout + stderr)

    for name in ('sym-rhf-water', 'sym-detect-octahedron'):
        case = tree.load_case(name)
        output = load_file(case.self_reference_path(scalar.tag))
        del output['thresholds']['symmetry_distance'], output['thresholds']['symmetry_arithmetic']
        check('defaults require both effective limits', raises(lambda: expected_echo(
            case, scalar, output=output), DocumentError) is not None)
    for name in ('sym-rohf-b-auto', 'sym-rhf-water-off'):
        case = tree.load_case(name)
        output = load_file(case.self_reference_path(scalar.tag))
        if name.endswith('-off'):
            output['results']['symmetry']['detected_group'] = 'undetermined'
            output['thresholds'].update(symmetry_distance=None, symmetry_arithmetic=None)
        check('atom or unavailable detection permits null lengths',
              expected_echo(case, scalar, output=output) == output['input'])


# ---------------------------------------------------------------------------
# Inline values of binary types are rounded to their type


def test_inline_rounding() -> None:
    b32 = exact.ScalarType("binary32", 24)
    b64 = exact.ScalarType("binary64", 53)

    def inline(text: str, scalar_type) -> Fraction:
        return read_quantity({"value": number(text), "unit": "hartree"}, "r", None, scalar_type).values[0]

    # Python's float() rounds decimal text correctly: an independent route to
    # the nearest binary64 value.
    check("binary64 inline 1/10 rounded", inline("1e-01", b64) == Fraction(float("0.1")))
    # binary32 1/10 is 0x3DCCCCCD: significand 0xCCCCCD, exponent -4 - 23.
    check("binary32 inline 1/10 rounded", inline("1e-01", b32) == Fraction(0xCCCCCD, 2 ** 27))
    # 2^24 + 1 lies halfway between 2^24 and 2^24 + 2: ties to the even 2^24;
    # 2^24 + 3 lies halfway between 2^24 + 2 and 2^24 + 4: ties to 2^24 + 4.
    check("ties to even, down", inline("16777217", b32) == 16777216)
    check("ties to even, up", inline("16777219", b32) == 16777220)
    check("binary64 smallest subnormal", inline("4.9406564584124654e-324", b64) == Fraction(1, 2 ** 1074))
    # 2e-324 is below 2^-1075, half the smallest subnormal: it rounds to zero.
    check("below half the smallest subnormal", inline("2e-324", b64) == 0)
    check("binary32 overflow rejected",
          raises(lambda: inline("1e+39", b32), QuantityError) is not None)
    check("mpfr inline value not rounded",
          inline("1e-01", exact.ScalarType("mpfr", 256)) == Fraction(1, 10))

    # The same binary64 value inline and in a side-car file compares equal at
    # tolerance zero.
    directory = SCRATCH / "inline-rounding"
    directory.mkdir()
    values = ["1e-01", "-3.333333333333333e-01", "2.2250738585072014e-308"]
    data = struct.pack("<ddd", *(float(text) for text in values))
    reference = output({"orbitals": side_car(directory, "o.bin", data, "binary64", [3], False)}, "binary64")
    inline_document = output({"orbitals": {"unit": "hartree", "shape": [number("3")],
                                           "values": [number(text) for text in values]}}, "binary64")
    spec = comparison(("results.orbitals", absolute("0")))
    report = compare_with_self_reference(inline_document, None, reference, directory, spec)
    check("inline and side-car forms compare equal", report.passed and report.results[0].max_absolute == 0,
          "\n".join(report.lines()))


# ---------------------------------------------------------------------------
# Documents written by modules/io (tests/fixtures/regression-tools/io)


def parse_hexadecimal(text: str) -> Fraction:
    """The exact value of MPFR's %Ra form, such as -0x5.5555555555554p-4."""
    negative = text.startswith("-")
    body = text.lstrip("+-")
    if not body.startswith("0x"):
        raise ValueError(text)
    mantissa, exponent = body[2:].split("p")
    whole, _, fraction_digits = mantissa.partition(".")
    value = Fraction(int(whole + fraction_digits, 16), 16 ** len(fraction_digits)) * Fraction(2) ** int(exponent)
    return -value if negative else value


def nearest(value: Fraction, precision: int) -> Fraction:
    """The nearest value with a significand of `precision` bits, ties to even,
    with an unbounded exponent (the mpfr format at that precision)."""
    if value == 0:
        return Fraction(0)
    magnitude = abs(value)
    exponent = magnitude.numerator.bit_length() - magnitude.denominator.bit_length()
    while Fraction(2) ** exponent > magnitude:
        exponent -= 1
    while Fraction(2) ** (exponent + 1) <= magnitude:
        exponent += 1
    quantum = Fraction(2) ** (exponent - precision + 1)
    rounded = round(magnitude / quantum) * quantum
    return rounded if value > 0 else -rounded


def test_io_interop() -> None:
    for tag in ("binary32", "binary64", "binary128", "mpfr-256"):
        directory = FIXTURES / "io" / tag
        raw = (directory / "output.json").read_bytes()
        document = loads(raw)
        scalar_type = exact.parse_scalar_tag(tag)
        check(f"io {tag}: the writer layout is reproduced byte for byte", dump_bytes(document) == raw)
        check(f"io {tag}: the output passes the checks of a run", check_output(document, scalar_type, 0) == [],
              str(check_output(document, scalar_type, 0)))
        files = output_side_car_directory(document, directory / "output.json")
        check(f"io {tag}: the side-car directory is the echoed output.directory", files == directory / "files")
        oracle_real, oracle_complex = [], []
        for line in (directory / "oracle.txt").read_text().splitlines():
            fields = line.split()
            if fields[0] == "real":
                oracle_real.append(parse_hexadecimal(fields[2]))
            else:
                oracle_complex.append((parse_hexadecimal(fields[2]), parse_hexadecimal(fields[3])))

        def values(name: str) -> list:
            return read_quantity(document["results"][name], f"results.{name}", files, scalar_type).values
        if scalar_type.is_binary:
            check(f"io {tag}: side-car reals decode to the oracle", values("file_real") == oracle_real)
            check(f"io {tag}: side-car complex values decode to the oracle",
                  values("file_complex") == oracle_complex)
        else:
            # mpfr side-car files hold decimal text: it must round back to
            # the exact binary value of the oracle at the working precision.
            check(f"io {tag}: side-car reals round to the oracle",
                  [nearest(value, 256) for value in values("file_real")] == oracle_real)
            check(f"io {tag}: side-car complex values round to the oracle",
                  [(nearest(a, 256), nearest(b, 256)) for a, b in values("file_complex")] == oracle_complex)
        check(f"io {tag}: inline and side-car reals agree", values("inline_real") == values("file_real"))
        check(f"io {tag}: inline and side-car complex values agree",
              values("inline_complex") == values("file_complex"))
        check(f"io {tag}: scalars agree with the arrays", values("energy") == [values("file_real")[3]]
              and values("amplitude") == [values("file_complex")[3]])

        # Comparisons at tolerance zero: the document with itself, and with the
        # inline arrays replaced by the side-car descriptions of the same values.
        tolerance = {"kind": "floating_point", "unit": "hartree", "absolute": {"binary64": "0", tag: "0"}}
        names = ("energy", "amplitude", "inline_real", "inline_complex", "file_real", "file_complex")
        spec = comparison(*((f"results.{name}", tolerance) for name in names))
        report = compare_with_self_reference(document, files, document, files, spec)
        check(f"io {tag}: the document equals itself", report.passed, "\n".join(report.lines()))
        swapped = loads(raw)
        swapped["results"]["inline_real"] = swapped["results"]["file_real"]
        swapped["results"]["inline_complex"] = swapped["results"]["file_complex"]
        report = compare_with_self_reference(swapped, files, document, files, spec)
        check(f"io {tag}: inline and side-car forms compare equal", report.passed and all(
            result.max_absolute == 0 for result in report.results), "\n".join(report.lines()))

        # The echo of the input: what io wrote equals the harness's statement
        # of the expected echo.
        case = Case(tag, directory, load_file(directory / "input.json"), None, None)
        difference = first_difference(document["input"], expected_echo(case, scalar_type))
        check(f"io {tag}: the expected echo is the echo io writes", difference is None, str(difference))


# ---------------------------------------------------------------------------
# Very high precision and the decimal exponent bound


def mpfr_document(bits: int, inline_value: str, directory: Path, file_lines: list[str]) -> dict:
    data = "".join(f"{line}\n" for line in file_lines).encode()
    description = side_car(directory, "big.txt", data, "mpfr", [len(file_lines)], False, bits)
    document = output({"energy": {"value": inline_value, "unit": "hartree"}, "orbitals": description}, "mpfr-256")
    document["provenance"]["scalar_type"]["precision_bits"] = number(str(bits))
    document["input"] = {"output": {"directory": "."}}
    return document


def big_spec(directory: Path, tag: str) -> Path:
    path = directory / "comparison.json"
    tolerance = {"kind": "floating_point", "unit": "hartree", "absolute": {"binary64": "1e-9", tag: "0"}}
    path.write_bytes(dump_bytes({"schema": {"name": "mahoqc-comparison", "version": number("1")},
                                 "program": "mahoqc-fake", "speed": "fast",
                                 "quantities": [{"path": "results.energy", "tolerance": tolerance,
                                                 "justification": "test"},
                                                {"path": "results.orbitals", "tolerance": tolerance,
                                                 "justification": "test"}]}))
    return path


def test_high_precision() -> None:
    # mpfr at 15000 bits: about 4516 significant decimal digits, beyond
    # Python's default limit of 4300 digits for integer conversion.
    directory = SCRATCH / "mpfr-15000"
    directory.mkdir()
    third = "3." + "3" * 4520 + "e-01"
    document = mpfr_document(15000, third, directory, [third, "-" + third])
    (directory / "output.json").write_bytes(dump_bytes(document))
    spec = big_spec(directory, "mpfr-15000")
    code, stdout, stderr = tool("compare-output", str(spec), str(directory / "output.json"),
                                str(directory / "output.json"))
    check("mpfr-15000 document compares with itself", code == 0 and "Traceback" not in stderr, stdout + stderr)
    value = read_quantity(document["results"]["energy"], "e", directory, exact.ScalarType("mpfr", 15000)).values[0]
    check("mpfr-15000 value decoded exactly", value == Fraction(int("3" * 4521), 10 ** 4521))
    # An integer member with more digits than a 64-bit integer is refused,
    # not converted.
    document["results"]["orbitals"]["precision_bits"] = number("1" * 5000)
    (directory / "bad.json").write_bytes(dump_bytes(document))
    code, stdout, stderr = tool("compare-output", str(spec), str(directory / "bad.json"),
                                str(directory / "output.json"))
    check("oversized integer member fails without a traceback",
          code == 1 and "Traceback" not in stderr and "precision_bits" in stdout, stdout + stderr)
    # An integer member is accepted up to the ends of the signed 64-bit range.
    from mahoqc_regression.documents import is_integer
    check("integer member 2^63 - 1 accepted", is_integer(number(str(2 ** 63 - 1))))
    check("integer member -2^63 accepted", is_integer(number(str(-2 ** 63))))
    check("integer member 2^63 rejected", not is_integer(number(str(2 ** 63))))
    check("integer member -2^63 - 1 rejected", not is_integer(number(str(-2 ** 63 - 1))))


def test_exponent_bound() -> None:
    check("exponent 100000 accepted", exact.fraction_of_text("1e+100000") == 10 ** 100000)
    check("exponent -100000 accepted", exact.fraction_of_text("-2.5E-100000") == Fraction(-25, 10 ** 100001))
    for text in ("1e+100001", "1e-100001", "7e-300000000", "1e+" + "9" * 5000):
        started = time.monotonic()
        message = raises(lambda t=text: exact.fraction_of_text(t), exact.NumberError)
        check(f"exponent of {text[:20]} rejected quickly", message is not None and "not supported" in message
              and time.monotonic() - started < 5, str(message))

    directory = SCRATCH / "exponent"
    directory.mkdir()
    document = mpfr_document(256, "7e-300000000", directory, ["1e+00"])
    (directory / "huge.json").write_bytes(dump_bytes(document))
    spec = big_spec(directory, "mpfr-256")
    started = time.monotonic()
    code, stdout, stderr = tool("compare-output", str(spec), str(directory / "huge.json"),
                                str(directory / "huge.json"))
    check("an output value with a huge exponent fails quickly",
          code == 1 and "not supported" in stdout and "Traceback" not in stderr
          and time.monotonic() - started < 60, stdout + stderr)
    document = mpfr_document(256, "1e+00", directory, ["1e-100001"])
    (directory / "huge-file.json").write_bytes(dump_bytes(document))
    code, stdout, stderr = tool("compare-output", str(spec), str(directory / "huge-file.json"),
                                str(directory / "huge-file.json"))
    check("a side-car value with a huge exponent fails", code == 1 and "not supported" in stdout, stdout + stderr)
    message = raises(lambda: comparison(("results.e", absolute("1e-100001"))), DocumentError)
    check("a tolerance with a huge exponent is rejected", message is not None, str(message))
    external = {"schema": {"name": "mahoqc-external-reference", "version": number("1")},
                "sources": [{"kind": "literature", "reference": "boys-1950", "location": "Table 1",
                             "quantities": [{"path": "results.e", "value": "1e-100001", "unit": "hartree",
                                             "digits_reported": number("1")}]}]}
    message = raises(lambda: parse_external_reference(external, "t", None, {"boys-1950"}), DocumentError)
    check("an external value with a huge exponent is rejected", message is not None and "not supported" in message,
          str(message))


# ---------------------------------------------------------------------------
# The findings of the second review: the case tree


def snapshot(directory: Path) -> dict:
    return {path.relative_to(directory): path.read_bytes() for path in sorted(directory.rglob("*"))
            if path.is_file()}


def edit_json(path: Path, change) -> None:
    document = load_file(path)
    change(document)
    path.write_bytes(dump_bytes(document))


def copy_tree(tree: Path, name: str) -> Path:
    copy = SCRATCH / name / "regressions"
    shutil.copytree(tree, copy)
    return copy


def run_tool(tree: Path, bin_directory: Path, tag: str, *extra: str) -> tuple[int, str, str]:
    return tool("run-regression", "--regression-dir", str(tree), "--case", CASE, "--scalar-type", tag,
                "--bin-dir", str(bin_directory), "--work-dir", str(tree.parent / "work"), *extra)


def test_review_findings() -> None:
    tree, bin_directory = make_tree("review")
    for tag in ("binary64", "binary32", "binary128", "mpfr-256"):
        update(tree, bin_directory, tag)
    code, stdout, _ = check_files(tree)
    check("review tree valid", code == 0, stdout)
    case_directory = tree / MILESTONE / CASE

    # F1: --case is a case name in a milestone directory, never a path.
    before = snapshot(case_directory)
    absolute_case = str(case_directory.resolve())
    code, stdout, stderr = tool("run-regression", "--regression-dir", str(tree), "--case", absolute_case,
                                "--scalar-type", "binary64", "--bin-dir", str(bin_directory),
                                "--work-dir", str(tree.parent / "work"))
    check("run-regression refuses an absolute --case", code == 2 and "not a case name" in stderr, stderr)
    code, stdout, stderr = tool("update-reference", "--regression-dir", str(tree), "--case", absolute_case,
                                "--scalar-type", "binary64", "--bin-dir", str(bin_directory),
                                "--work-dir", str(tree.parent / "work"))
    check("update-reference refuses an absolute --case", code == 2 and "not a case name" in stderr, stderr)
    check("the case directory is intact", snapshot(case_directory) == before)
    code, stdout, _ = tool("run-regression", "--regression-dir", str(tree), "--case", "hf-none-here",
                           "--scalar-type", "binary64", "--bin-dir", str(bin_directory))
    check("run-regression refuses a case that is in no milestone directory",
          code == 1 and "no case directory" in stdout,
          stdout)
    # The scratch directory is removed only when it lies strictly inside the
    # work directory: a symbolic link out of it is refused.
    work = SCRATCH / "guard" / "work"
    victim = SCRATCH / "guard" / "victim"
    victim.mkdir(parents=True)
    (victim / "keep.txt").write_text("keep")
    (work / "binary64").mkdir(parents=True)
    (work / "binary64" / CASE).symlink_to(victim, target_is_directory=True)
    case = Tree(tree).load_case(CASE)
    result = run_case(Tree(tree), case, exact.ScalarType("binary64", 53), bin_directory / "mahoqc-fake", work)
    check("run_case refuses a scratch directory outside the work directory",
          result.problems and "not inside the work directory" in result.problems[0]
          and (victim / "keep.txt").is_file(), str(result.problems))
    check("scratch_directory refuses a path as a case name",
          raises(lambda: scratch_directory(work, exact.ScalarType("binary64", 53), "../../victim"),
                 DocumentError) is not None)

    # F2: every listed type has a self reference; an external reference does
    # not stand in for it.
    copy = copy_tree(tree, "f2")
    (copy / MILESTONE / CASE / "self-reference.binary32.json").unlink()
    code, stdout, _ = check_files(copy)
    check("check-regression-files requires a self reference per listed type",
          code == 1 and "self-reference.binary32.json is required" in stdout, stdout)
    code, stdout, _ = run_tool(copy, bin_directory, "binary32")
    check("run-regression fails a listed type without a self reference",
          code == 1 and "has no self reference" in stdout and "case result: FAIL" in stdout, stdout)

    # F5: an external value printed too coarsely for a listed type.
    copy = copy_tree(tree, "f5")
    edit_json(copy / MILESTONE / CASE / "external-reference.json",
              lambda d: d["sources"][0]["quantities"][0].update(value="-1e+00", digits_reported=number("1")))
    code, stdout, _ = check_files(copy)
    check("check-regression-files reports a coarse external value", code == 1 and "half a unit" in stdout, stdout)
    code, stdout, _ = run_tool(copy, bin_directory, "binary64")
    check("run-regression fails with a coarse external value", code == 1 and "half a unit" in stdout, stdout)

    # A run to provide an output document for the next checks.
    code, stdout, _ = run_tool(tree, bin_directory, "binary64")
    check("binary64 run passes", code == 0, stdout)
    run_output = tree.parent / "work" / "binary64" / CASE / MILESTONE / CASE / "output.json"

    # F6: the echoed input must be the case input for the scalar type.
    other = SCRATCH / "f6-output"
    shutil.copytree(run_output.parent, other)
    edit_json(other / "output.json", lambda d: d["input"]["system"].update(charge=number("5")))
    before = snapshot(case_directory)
    code, stdout, _ = tool("update-reference", "--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                           "binary64", "--from-output", str(other / "output.json"))
    check("update-reference refuses an output of another input",
          code == 1 and "echoed input" in stdout and "input.system.charge" in stdout, stdout)
    check("refused update leaves the case", snapshot(case_directory) == before)
    copy = copy_tree(tree, "f6")
    edit_json(copy / MILESTONE / CASE / "self-reference.binary32.json",
              lambda d: d["input"]["numerics"].update(scalar_type="binary64"))
    code, stdout, _ = check_files(copy)
    check("check-regression-files reports a self reference of another input",
          code == 1 and "echoed input" in stdout, stdout)

    # Partb F2: a self reference records a commit. An output whose source
    # revision is unknown or ends in -modified is refused by update-reference
    # unless --allow-dirty is given; check-regression-files and run-regression
    # report such a reference.
    for revision in ("27e56161c20a8c51b291f15c0ea64f1ef01a09ea-modified", "unknown"):
        dirty = SCRATCH / f"dirty-output-{revision[-7:]}"
        shutil.copytree(run_output.parent, dirty)
        edit_json(dirty / "output.json", lambda d, r=revision: d["provenance"].update(source_revision=r))
        before = snapshot(case_directory)
        code, stdout, _ = tool("update-reference", "--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                               "binary64", "--from-output", str(dirty / "output.json"))
        check(f"update-reference refuses source revision {revision}",
              code == 1 and "does not identify a commit" in stdout and "--allow-dirty" in stdout, stdout)
        check(f"refused {revision} update leaves the case", snapshot(case_directory) == before)
        copy = copy_tree(tree, f"dirty-{revision[-7:]}")
        code, stdout, stderr = tool("update-reference", "--regression-dir", str(copy), "--case", CASE,
                                    "--scalar-type", "binary64", "--from-output", str(dirty / "output.json"),
                                    "--allow-dirty")
        check(f"update-reference --allow-dirty writes source revision {revision}",
              code == 0 and "WARNING" in stderr
              and load_file(copy / MILESTONE / CASE / "self-reference.binary64.json")["provenance"]
              ["source_revision"] == revision, stdout + stderr)
        code, stdout, _ = check_files(copy)
        check(f"check-regression-files reports source revision {revision}",
              code == 1 and "does not identify a commit" in stdout, stdout)
        code, stdout, _ = run_tool(copy, bin_directory, "binary64")
        check(f"run-regression refuses source revision {revision}",
              code == 1 and "does not identify a commit" in stdout and "run:" not in stdout, stdout)
        code, stdout, _ = run_tool(copy, bin_directory, "binary32")
        check(f"run-regression of another type is not affected by {revision}", code == 0, stdout)
    # A binary64 run also compares with the higher-precision references.
    copy = copy_tree(tree, "dirty-mpfr")
    edit_json(copy / MILESTONE / CASE / "self-reference.mpfr-256.json",
              lambda d: d["provenance"].update(source_revision="unknown"))
    code, stdout, _ = run_tool(copy, bin_directory, "binary64")
    check("run-regression of binary64 refuses an mpfr reference of revision unknown",
          code == 1 and "self-reference.mpfr-256.json" in stdout and "does not identify a commit" in stdout, stdout)
    code, stdout, _ = run_tool(copy, bin_directory, "binary32")
    check("run-regression of binary32 does not use the mpfr reference", code == 0, stdout)

    # F7: output.directory of a case input is relative, nonempty, without "..".
    outside = SCRATCH / "f7-outside"
    for value, text in ((str(outside), "not a relative path"), ("../x", '".." component'),
                        ("", "nonempty")):
        copy = copy_tree(tree, f"f7-{len(value)}")
        edit_json(copy / MILESTONE / CASE / "input.json", lambda d, v=value: d["output"].update(directory=v))
        code, stdout, _ = check_files(copy)
        check(f"check-regression-files rejects output.directory {value!r}", code == 1 and text in stdout, stdout)
        code, stdout, _ = run_tool(copy, bin_directory, "binary64")
        check(f"run-regression refuses output.directory {value!r}", code == 1 and text in stdout, stdout)
    check("no directory was created outside the work directory", not outside.exists())

    # F8 and F13: compare-output against the tree's self references, whose
    # side-car files are found in self-reference.<tag>/ by default.
    spec = str(case_directory / "comparison.json")
    code, stdout, stderr = tool("compare-output", spec, str(run_output),
                                str(case_directory / "self-reference.binary64.json"))
    check("compare-output finds the side-car files of a tree self reference", code == 0, stdout + stderr)
    code, stdout, stderr = tool("compare-output", spec, str(run_output),
                                str(case_directory / "self-reference.mpfr-256.json"))
    check("compare-output measures binary64 against mpfr", code == 0 and "MEASURED" in stdout, stdout + stderr)
    code, stdout, stderr = tool("compare-output", spec, str(case_directory / "self-reference.binary32.json"),
                                str(case_directory / "self-reference.binary64.json"))
    check("compare-output refuses binary32 against binary64", code == 2 and "binary32" in stderr, stdout + stderr)
    code, stdout, stderr = tool("compare-output", spec, str(case_directory / "self-reference.binary128.json"),
                                str(case_directory / "self-reference.mpfr-256.json"))
    check("compare-output refuses binary128 against mpfr", code == 2, stdout + stderr)

    # A recorded thread count other than 1, and a null one, fail.
    document = load_file(run_output)
    check("one recorded thread passes", check_output(document, exact.ScalarType("binary64", 53), 0) == [])
    document["provenance"]["threads"]["linear_algebra"] = None
    check("a null thread count fails",
          any("linear-algebra threads" in p for p in check_output(document, exact.ScalarType("binary64", 53), 0)))
    del document["provenance"]["threads"]
    check("a missing thread count fails",
          any("linear-algebra threads" in p for p in check_output(document, exact.ScalarType("binary64", 53), 0)))

    # F15: an exit status that disagrees with a success document fails.
    edit_json(case_directory / "input.json", lambda d: d["method"].update(exit_status=number("3")))
    code, stdout, _ = run_tool(tree, bin_directory, "binary64")
    check("exit status 3 with a success document fails", code == 1 and "does not agree" in stdout, stdout)
    edit_json(case_directory / "input.json", lambda d: d["method"].pop("exit_status"))

    # A fast case that runs too long is reported with a warning; the limit is
    # lowered in this process instead of running a case for ten seconds.
    module = load_tool("run-regression")
    module.FAST_CASE_SECONDS = -1
    code, stdout, _ = run_in_process(module.main, ["--regression-dir", str(tree), "--case", CASE, "--scalar-type",
                                                   "binary64", "--bin-dir", str(bin_directory),
                                                   "--work-dir", str(tree.parent / "work")])
    check("a slow fast case is warned about", code == 0 and "WARNING the case is labelled fast" in stdout, stdout)

    # F16: when the JSON file cannot be replaced, the old side-car directory
    # is restored and no temporary is left behind.
    copy = copy_tree(tree, "f16")
    copy_case = copy / MILESTONE / CASE
    side_car_before = snapshot(copy_case / "self-reference.binary64")
    reference_path = copy_case / "self-reference.binary64.json"
    reference_path.unlink()
    reference_path.mkdir()
    (reference_path / "blocker").write_text("x")
    code, stdout, stderr = update(copy, bin_directory, "binary64")
    leftovers = [path.name for path in copy_case.iterdir() if path.name.startswith(".")]
    check("update-reference fails when the JSON file cannot be replaced",
          code == 1 and "Traceback" not in stderr, stdout + stderr)
    check("the old side-car directory is restored",
          snapshot(copy_case / "self-reference.binary64") == side_car_before)
    check("no temporary is left", leftovers == [], str(leftovers))

    # F3: a case that cannot be loaded is listed as invalid; the listing as a
    # whole fails only when the layout of the tree has a problem.
    copy = copy_tree(tree, "f3")
    edit_json(copy / MILESTONE / CASE / "comparison.json", lambda d: d.update(speed="quick"))
    code, stdout, stderr = tool("run-regression", "--list", "--regression-dir", str(copy))
    lines = stdout.splitlines()
    check("an invalid case is listed as invalid", code == 0 and len(lines) == 1
          and lines[0].startswith(f"invalid\t{CASE}\tM0\t") and "speed" in lines[0], stdout + stderr)
    code, stdout, _ = tool("check-regression-files", "--regression-dir", str(copy), "--repository-root", str(ROOT),
                           "--case", CASE)
    check("check-regression-files --case reports the invalid case", code == 1 and "speed" in stdout, stdout)
    code, stdout, _ = tool("check-regression-files", "--regression-dir", str(tree), "--repository-root", str(ROOT),
                           "--case", CASE)
    check("check-regression-files --case passes a valid case", code == 0, stdout)
    code, stdout, _ = tool("run-regression", "--milestone", "M0", "--regression-dir", str(copy),
                           "--bin-dir", str(bin_directory), "--work-dir", str(copy.parent / "work"))
    check("a milestone run fails the invalid case on its own", code == 1 and "0 of 1 run(s) passed" in stdout,
          stdout)
    (copy / MILESTONE / "Not-A-Case").mkdir()
    code, stdout, stderr = tool("run-regression", "--list", "--regression-dir", str(copy))
    check("a misnamed case directory fails the listing", code == 1 and "not a case name" in stderr, stderr)


# The test groups, in the order of the report. They are independent: each
# works in its own scratch directory (run_group).
GROUPS = (test_json, test_exact, test_side_cars, test_comparison, test_oh_density_alignment, test_m5_comparisons,
          test_stored_text_integrity, test_m5_stored_preflight, test_final_geometry_cli,
          test_compare_output_cli,
          test_update_and_run, test_empty_tree, test_milestone_directories, test_gausslet_series, test_samples,
          test_migration, test_links_and_ignored_entries, test_command_lines,
          test_versions_agree_with_io, test_input_for_scalar_type, test_scf_threshold_echo, test_wide_defaults,
          test_symmetry_regression, test_inline_rounding,
          test_io_interop, test_high_precision, test_exponent_bound, test_review_findings,
          test_integer_specification, test_integer_comparison, test_integer_tree,
          test_expected_error_specification, test_expected_error_tree, test_density_layout,
          test_density_absent, test_density_checks, test_density_files, test_cc_checks, test_cc_run,
          test_mp2_checks, test_mp2_gradient_files, test_cc_gradient_files, test_reference_case)

# Worker processes for the groups. Most of the run time is spent in the
# subprocesses of the tools, so the groups run side by side; CTest reserves as
# many processors for the test (PROCESSORS in CMakeLists.txt).
WORKERS = 4
# The groups that take seconds (most tool runs), started first so that the
# workers finish together.
STARTED_FIRST = (test_review_findings, test_update_and_run, test_links_and_ignored_entries,
                 test_integer_tree, test_expected_error_tree)


def run_group(index: int) -> list[str]:
    """Runs GROUPS[index] in a scratch directory of its own and returns its
    failures. A group that raises is reported, and the others still run."""
    global SCRATCH
    test = GROUPS[index]
    SCRATCH = SCRATCH_ROOT / test.__name__
    SCRATCH.mkdir()
    del FAILURES[:]
    try:
        test()
    except Exception as error:
        import traceback
        FAILURES.append(f"{test.__name__} raised {type(error).__name__}: {error}\n{traceback.format_exc()}")
    return list(FAILURES)


def main() -> int:
    failures: list[str] = []
    try:
        # Forked workers inherit the loaded modules and SCRATCH; each changes
        # only its own copy of the globals. Without fork, the groups run here,
        # one after the other.
        import multiprocessing
        if "fork" in multiprocessing.get_all_start_methods():
            order = sorted(range(len(GROUPS)), key=lambda index: GROUPS[index] not in STARTED_FIRST)
            with multiprocessing.get_context("fork").Pool(WORKERS) as pool:
                results = dict(zip(order, pool.map(run_group, order, chunksize=1)))
            for index in range(len(GROUPS)):
                failures += results[index]
        else:
            for index in range(len(GROUPS)):
                failures += run_group(index)
    finally:
        shutil.rmtree(SCRATCH_ROOT, ignore_errors=True)
    if failures:
        print("Regression-tool tests failed:")
        for failure in failures:
            print(f"  {failure}")
        return 1
    print("Regression-tool tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
