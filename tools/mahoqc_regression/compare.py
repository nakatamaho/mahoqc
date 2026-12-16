"""Comparison of an output document with a reference.

The rules are those of docs/design/regression-harness.md, "Comparison rules":

- values are compared as exact rationals obtained from their decimal text or
  from the bits of a side-car file, never after conversion to float;
- a value passes when its distance from the reference is within the stated
  tolerance; the distance of a complex value is the modulus of the difference;
- an array passes when every element passes (element-wise comparison),
  after a shared azimuth alignment for the opt-in OH self comparisons;
- when a tolerance gives both an absolute and a relative bound, both must hold;
- a missing result, a different unit, and a different shape are failures;
- a comparison of a binary64 output with a self reference of higher precision
  measures the rounding error of the run and has no verdict of its own
  (status "measured"); no other pair of different scalar types is compared;
- an inline value of a binary type is first rounded to that type
  (quantities.read_quantity), so inline and side-car forms compare equal;
- an external value is compared under the tolerance widened by half a unit in
  its last printed digit, and only when that half unit does not exceed the
  tolerance;
- an integer result ("Integer results") is a JSON integer in both documents
  and passes when the two integers are equal; it has no unit, no distance, and
  no rounding to the scalar type, it is compared exactly in a rounding-error
  measurement as well, and an external reference lists none;
- for a scalar type with an expected error ("Expected errors") the output is
  an error document whose kind and location equal the expected ones and whose
  message contains every expected fragment; a success document is an
  unexpected success, and there is no self reference to compare with.

The tests of the bounds are made on squares, so that the modulus of a complex
difference never needs a square root; square roots are used for reported
magnitudes and to normalize the optional OH rotation.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path

from . import exact
from .documents import (Comparison, ExpectedError, ExternalQuantity, Tolerance, external_precision_problems,
                        integer_value, printable)
from .jsontext import MISSING, get_path
from .quantities import Quantity, QuantityError, read_integer, read_quantity
from .scf_checks import CheckError, OH_DENSITIES, align_oh_regression

# The failure of an external value for an integer result.
INTEGER_EXTERNAL_PROBLEM = ("an integer result; an external reference lists no integer entry, integer results "
                            "are compared with self references only")

SELF_REFERENCE = "self_reference"
EXTERNAL_REFERENCE = "external_reference"
ROUNDING_ERROR = "rounding_error"
EXPECTED_ERROR = "expected_error"
#: The members of the error record of an error document, sorted
#: (input-output-schema.md, "Errors").
ERROR_RECORD_MEMBERS = ("kind", "location", "message")


class QuantityResult:
    """The outcome for one quantity: status "pass", "fail", or "measured"."""

    def __init__(self, path: str, status: str, message: str = "", tolerance: Tolerance | None = None,
                 max_absolute: Fraction | None = None, max_relative: Fraction | None = None,
                 relative_infinite: bool = False, elements: int = 0, outside: int = 0,
                 source: str = "", reference_integer: int | None = None,
                 obtained_integer: int | None = None) -> None:
        self.path = path
        self.status = status
        self.message = message
        self.tolerance = tolerance
        self.max_absolute = max_absolute
        self.max_relative = max_relative
        self.relative_infinite = relative_infinite
        self.elements = elements
        self.outside = outside
        self.source = source
        # Set for an integer result that both documents hold.
        self.reference_integer = reference_integer
        self.obtained_integer = obtained_integer

    @property
    def is_integer(self) -> bool:
        return self.reference_integer is not None and self.obtained_integer is not None

    def integer_text(self) -> str:
        """`reference 10, obtained 10, exact: pass` (docs/design/regression-harness.md)."""
        return (f"reference {self.reference_integer}, obtained {self.obtained_integer}, exact: "
                f"{'pass' if self.reference_integer == self.obtained_integer else 'fail'}")

    def relative_text(self) -> str:
        if self.relative_infinite:
            return "inf"
        return exact.format_fraction(self.max_relative) if self.max_relative is not None else "-"

    def absolute_text(self) -> str:
        return exact.format_fraction(self.max_absolute) if self.max_absolute is not None else "-"

    def as_json(self) -> dict:
        result = {"path": self.path, "status": self.status}
        if self.source:
            result["source"] = self.source
        if self.message:
            result["message"] = self.message
        if self.is_integer:
            result["reference"] = str(self.reference_integer)
            result["obtained"] = str(self.obtained_integer)
            result["comparison"] = "exact"
        if self.max_absolute is not None:
            result["max_absolute"] = self.absolute_text()
            result["max_relative"] = self.relative_text()
            result["elements"] = self.elements
            result["elements_outside_tolerance"] = self.outside
        if self.tolerance is not None:
            tolerance = {"kind": self.tolerance.kind, "unit": self.tolerance.unit}
            if self.tolerance.absolute is not None:
                tolerance["absolute"] = exact.format_fraction(self.tolerance.absolute, 17)
            if self.tolerance.relative is not None:
                tolerance["relative"] = exact.format_fraction(self.tolerance.relative, 17)
            result["tolerance"] = tolerance
        return result


class Report:
    """The outcome of one comparison."""

    def __init__(self, kind: str, scalar_tag: str, reference_label: str) -> None:
        self.kind = kind
        self.scalar_tag = scalar_tag
        self.reference_label = reference_label
        self.results: list[QuantityResult] = []
        self.problems: list[str] = []

    @property
    def passed(self) -> bool:
        return not self.problems and all(result.status != "fail" for result in self.results)

    def as_json(self) -> dict:
        return {
            "kind": self.kind,
            "scalar_type": self.scalar_tag,
            "reference": self.reference_label,
            "passed": self.passed,
            "problems": list(self.problems),
            "quantities": [result.as_json() for result in self.results],
        }

    def lines(self) -> list[str]:
        heading = {
            SELF_REFERENCE: "agreement with the self reference",
            EXTERNAL_REFERENCE: "agreement with the external reference",
            ROUNDING_ERROR: "rounding error of the run, measured against a higher-precision self "
                            "reference (not a verification of the algorithm)",
            EXPECTED_ERROR: "agreement with the expected error",
        }[self.kind]
        lines = [f"== {heading}: {self.reference_label}, scalar type {self.scalar_tag}"]
        for problem in self.problems:
            lines.append(f"FAIL  {problem}")
        for result in self.results:
            label = result.status.upper()
            where = f"{result.path} [{result.source}]" if result.source else result.path
            if result.is_integer and result.status in ("pass", "fail"):
                lines.append(f"{label:<9} {where}: {result.integer_text()}")
                continue
            if result.max_absolute is None:
                lines.append(f"{label:<9} {where}: {result.message}")
                continue
            text = (f"{label:<9} {where}: max absolute {result.absolute_text()}, "
                    f"max relative {result.relative_text()}")
            if result.tolerance is not None and result.status != "measured":
                text += f"; tolerance {result.tolerance.describe()}"
            if result.outside:
                text += f"; {result.outside} of {result.elements} element(s) outside"
            lines.append(text)
            if result.message:
                lines.append(f"          {result.message}")
        verdict = "MEASURED" if self.kind == ROUNDING_ERROR and self.passed else ("PASS" if self.passed else "FAIL")
        lines.append(f"== result: {verdict}")
        # Paths and messages echo names from the documents compared.
        return [printable(line) for line in lines]


def document_scalar_type(document: object) -> exact.ScalarType | None:
    """The scalar type a document states in provenance.scalar_type."""
    provenance = document.get("provenance") if isinstance(document, dict) else None
    record = provenance.get("scalar_type") if isinstance(provenance, dict) else None
    if not isinstance(record, dict):
        return None
    name = record.get("name")
    bits = integer_value(record.get("precision_bits"))
    if name in exact.BINARY_FORMATS and bits == exact.BINARY_FORMATS[name][0]:
        return exact.ScalarType(name, bits)
    if name == "mpfr" and bits is not None and bits >= exact.MINIMUM_MPFR_BITS:
        return exact.ScalarType("mpfr", bits)
    return None


def _squares(output: Fraction | tuple, reference: Fraction | tuple) -> tuple[Fraction, Fraction]:
    """|output - reference|^2 and |reference|^2."""
    if isinstance(output, tuple):
        real = output[0] - reference[0]
        imaginary = output[1] - reference[1]
        return real * real + imaginary * imaginary, reference[0] * reference[0] + reference[1] * reference[1]
    difference = output - reference
    return difference * difference, reference * reference


def _measure(result: QuantityResult, output: Quantity, reference: Quantity, tolerance: Tolerance | None,
             widening: Fraction = Fraction(0)) -> None:
    """Fills in the distances and, with a tolerance, counts elements outside it.

    `widening` is added to each bound; it is nonzero only for an external
    value, whose elements are real.
    """
    largest_square = Fraction(0)
    largest_ratio = Fraction(0)
    infinite = False
    outside = 0
    for out_value, ref_value in zip(output.values, reference.values):
        difference_square, reference_square = _squares(out_value, ref_value)
        largest_square = max(largest_square, difference_square)
        if reference_square == 0:
            infinite = infinite or difference_square != 0
        else:
            largest_ratio = max(largest_ratio, difference_square / reference_square)
        if tolerance is not None:
            within = True
            if widening == 0:
                if tolerance.absolute is not None and difference_square > tolerance.absolute * tolerance.absolute:
                    within = False
                if tolerance.relative is not None and \
                        difference_square > tolerance.relative * tolerance.relative * reference_square:
                    within = False
            else:
                distance = abs(out_value - ref_value)
                if tolerance.absolute is not None and distance > tolerance.absolute + widening:
                    within = False
                if tolerance.relative is not None and distance > tolerance.relative * abs(ref_value) + widening:
                    within = False
            outside += 0 if within else 1
    result.max_absolute = _root(largest_square)
    result.max_relative = _root(largest_ratio)
    result.relative_infinite = infinite
    result.elements = len(output.values)
    result.outside = outside


def _root(square: Fraction) -> Fraction:
    """The square root of a square, exactly when it is the square of a rational."""
    numerator = _integer_root(square.numerator)
    denominator = _integer_root(square.denominator)
    if numerator is not None and denominator is not None:
        return Fraction(numerator, denominator)
    return exact.square_root_for_report(square)


def _integer_root(value: int) -> int | None:
    from math import isqrt
    root = isqrt(value)
    return root if root * root == value else None


def _read(document: object, path: str, directory: Path | None, scalar_type: exact.ScalarType | None,
          side: str) -> Quantity | str:
    node = get_path(document, path)
    if node is MISSING:
        return f"the result is missing from the {side}"
    try:
        return read_quantity(node, path, directory, scalar_type)
    except QuantityError as error:
        return f"{side}: {error}"


def _read_integer(document: object, path: str, side: str) -> int | str:
    node = get_path(document, path)
    if node is MISSING:
        return f"the result is missing from the {side}"
    try:
        return read_integer(node, path)
    except QuantityError as error:
        return f"{side}: {error}"


def _compare_integer(result: QuantityResult, output: object, reference: object, path: str,
                     output_side: str = "output", reference_side: str = "reference") -> None:
    """An integer result: both must be JSON integers, and they pass when equal."""
    out = _read_integer(output, path, output_side)
    ref = _read_integer(reference, path, reference_side)
    message = out if isinstance(out, str) else (ref if isinstance(ref, str) else None)
    if message is not None:
        result.status, result.message = "fail", message
        return
    result.obtained_integer = out
    result.reference_integer = ref
    result.status = "pass" if out == ref else "fail"


def _geometry_problem(output: object, reference: object) -> str | None:
    """Coordinates are comparable only with the same ordered atom labels."""
    output_order = None
    for side, document in (("output", output), ("reference", reference)):
        final_order = None
        for path in ("results.final_geometry.atoms", "input.system.geometry.atoms"):
            atoms = get_path(document, path)
            if not isinstance(atoms, list) or not atoms:
                return f"{side} {path}: expected a nonempty atom list"
            elements = []
            for index, atom in enumerate(atoms):
                element = atom.get("element") if isinstance(atom, dict) else None
                if not isinstance(element, str) or not element.strip():
                    return f"{side} {path}[{index}].element: expected an element name"
                elements.append(element)
            if final_order is None:
                final_order = elements
            elif final_order != elements:
                return f"{side} final_geometry atom order differs from its input"
        if output_order is None:
            output_order = final_order
        elif output_order != final_order:
            return "final_geometry atom order differs between output and reference"
    return None


def _structure_problem(output: Quantity, reference: Quantity, tolerance: Tolerance | None) -> str | None:
    if output.unit != reference.unit:
        return f'different unit: the output has "{output.unit}", the reference "{reference.unit}"'
    if tolerance is not None and tolerance.unit != output.unit:
        return f'different unit: the result has "{output.unit}", the tolerance "{tolerance.unit}"'
    if output.shape != reference.shape or output.is_complex != reference.is_complex:
        return f"different shape: the output is a {output.shape_text()}, the reference a {reference.shape_text()}"
    return None


def _output_problems(output: object) -> list[str]:
    problems = []
    if not isinstance(output, dict) or output.get("status") != "success":
        problems.append('the output document does not have status "success"')
    return problems


def measures_rounding_error(output_type: exact.ScalarType | None, reference_type: exact.ScalarType | None) -> bool:
    """Whether the pair is a rounding-error measurement: a binary64 output and
    a self reference of higher precision (docs/design/regression-harness.md)."""
    return output_type is not None and reference_type is not None and output_type.name == "binary64" and \
        reference_type.precision_bits > output_type.precision_bits


def compare_with_self_reference(output: object, output_files: Path | None, reference: object,
                                reference_files: Path | None, comparison: Comparison,
                                reference_label: str = "self reference") -> Report:
    """Compares an output with a self reference of the same scalar type, or
    measures the rounding error of a binary64 output against a self reference
    of higher precision."""
    output_type = document_scalar_type(output)
    reference_type = document_scalar_type(reference)
    tag = output_type.tag if output_type else "unknown"
    if measures_rounding_error(output_type, reference_type):
        report = Report(ROUNDING_ERROR, tag, f"{reference_label} ({reference_type.tag})")
    else:
        report = Report(SELF_REFERENCE, tag, reference_label)
    report.problems += _output_problems(output)
    if output_type is None:
        report.problems.append("the output does not state a valid scalar type in provenance.scalar_type")
    if reference_type is None:
        report.problems.append("the reference does not state a valid scalar type in provenance.scalar_type")
    if report.problems:
        return report
    if report.kind == SELF_REFERENCE and reference_type != output_type:
        report.problems.append(f"the reference was computed in {reference_type.tag}, the output in {tag}; "
                               f"outputs of different scalar types are compared only to measure the "
                               f"rounding error of a binary64 output against a higher precision")
        return report
    if report.kind == SELF_REFERENCE and tag not in comparison.success_tags:
        report.problems.append(f"the comparison specification gives no tolerance for {tag}")
        return report
    aligned, density_reference = {}, {}
    if comparison.density_alignment:
        densities = {}
        for path in OH_DENSITIES:
            out = _read(output, path, output_files, output_type, "output")
            ref = _read(reference, path, reference_files, reference_type, "reference")
            message = out if isinstance(out, str) else (ref if isinstance(ref, str) else None)
            if message is not None:
                report.problems.append(f"OH azimuth alignment, {path}: {message}")
                return report
            densities[path], density_reference[path] = out, ref
        try:
            aligned = align_oh_regression(densities, density_reference)
        except CheckError as error:
            report.problems.append(str(error))
            return report
    for quantity in comparison.quantities:
        if quantity.integer:
            # Exact in a rounding-error measurement as well.
            result = QuantityResult(quantity.path, "pass")
            _compare_integer(result, output, reference, quantity.path)
            report.results.append(result)
            continue
        tolerance = quantity.tolerances.get(tag) if report.kind == SELF_REFERENCE else None
        result = QuantityResult(quantity.path, "pass", tolerance=tolerance)
        if quantity.path in aligned:
            out, ref = aligned[quantity.path], density_reference[quantity.path]
        else:
            out = _read(output, quantity.path, output_files, output_type, "output")
            ref = _read(reference, quantity.path, reference_files, reference_type, "reference")
        message = out if isinstance(out, str) else (ref if isinstance(ref, str) else None)
        if message is None:
            message = _structure_problem(out, ref, tolerance)
        if message is None and quantity.path == "results.final_geometry":
            message = _geometry_problem(output, reference)
        if message is not None:
            result.status = "fail"
            result.message = message
        else:
            _measure(result, out, ref, tolerance)
            if report.kind == ROUNDING_ERROR:
                result.status = "measured"
            elif result.outside:
                result.status = "fail"
        report.results.append(result)
    return report


def unexpected_success(expected: ExpectedError) -> str:
    """The failure of a run that succeeded where an error document is expected."""
    return (f"unexpected success: the comparison specification expects an error document "
            f"({expected.describe()}) for {expected.tag}, and the run wrote a success document; no self "
            f"reference is stored for {expected.tag}, so its results are not compared")


def compare_with_expected_error(output: object, expected: ExpectedError,
                                reference_label: str = "comparison.json") -> Report:
    """Compares an error document with the expected error of its scalar type.

    The error document has an error record with exactly the members kind,
    message, and location and no results member (input-output-schema.md,
    "Errors"). The kind and the location must equal the expected ones (a null
    location only null), and every fragment must occur in the message, case
    and characters exactly. A success document fails as an unexpected success.
    The checks of the run itself (schema, exit status, scalar type, threads)
    are tree.check_output's.
    """
    report = Report(EXPECTED_ERROR, expected.tag, f"{reference_label}, expected_errors.{expected.tag}")
    status = output.get("status") if isinstance(output, dict) else None
    if status == "success":
        report.problems.append(unexpected_success(expected))
        return report
    error = output.get("error") if isinstance(output, dict) else None
    if status != "error" or not isinstance(error, dict):
        report.problems.append(f'the output has status "{status}" and no error record; an error document is '
                               f"expected ({expected.describe()})")
        return report

    def shown(value: object) -> str:
        return "null" if value is None else (f'"{value}"' if isinstance(value, str) else type(value).__name__)

    members = sorted(error)
    report.results.append(QuantityResult(
        "error", "pass" if members == list(ERROR_RECORD_MEMBERS) else "fail",
        f"members {', '.join(members) if members else '(none)'}" +
        ("" if members == list(ERROR_RECORD_MEMBERS) else
         f"; an error record has exactly the members {', '.join(ERROR_RECORD_MEMBERS)}")))
    if "results" in output:
        report.results.append(QuantityResult(
            "results", "fail", "present in an error document, which has an error record in place of results"))

    kind = error.get("kind")
    report.results.append(QuantityResult(
        "error.kind", "pass" if kind == expected.kind else "fail",
        f"expected {shown(expected.kind)}, obtained {shown(kind)}"))
    location = error.get("location")
    same_location = ("location" in error and location == expected.location
                     and (location is None) == (expected.location is None))
    report.results.append(QuantityResult(
        "error.location", "pass" if same_location else "fail",
        f"expected {shown(expected.location)}, obtained "
        f"{shown(location) if 'location' in error else 'no location member'}"))
    message = error.get("message")
    for fragment in expected.message_contains:
        found = isinstance(message, str) and fragment in message
        report.results.append(QuantityResult(
            "error.message", "pass" if found else "fail",
            f"contains {shown(fragment)}" if found else
            f"does not contain {shown(fragment)}; the message is {shown(message)}"))
    return report


def compare_with_external_reference(output: object, output_files: Path | None,
                                    quantities: list[ExternalQuantity], comparison: Comparison,
                                    reference_label: str = "external reference") -> Report:
    """Compares an output with the values of an external reference.

    The tolerance is that of the comparison specification for the scalar type
    of the output, widened by half a unit in the last printed digit of the
    external value; a quantity of the external reference that the
    specification does not list is a failure.
    """
    output_type = document_scalar_type(output)
    tag = output_type.tag if output_type else "unknown"
    report = Report(EXTERNAL_REFERENCE, tag, reference_label)
    report.problems += _output_problems(output)
    if output_type is None:
        report.problems.append("the output does not state a valid scalar type in provenance.scalar_type")
        return report
    for external in quantities:
        entry = comparison.find(external.path)
        tolerance = entry.tolerances.get(tag) if entry is not None else None
        result = QuantityResult(external.path, "pass", tolerance=tolerance, source=external.source)
        if entry is not None and entry.integer:
            result.status = "fail"
            result.message = INTEGER_EXTERNAL_PROBLEM
            report.results.append(result)
            continue
        if tolerance is None:
            result.status = "fail"
            result.message = f"the comparison specification gives no tolerance for this result in {tag}"
            report.results.append(result)
            continue
        out = _read(output, external.path, output_files, output_type, "output")
        if isinstance(out, str):
            result.status, result.message = "fail", out
            report.results.append(result)
            continue
        ref = Quantity(external.unit, None, False, [external.value])
        message = _structure_problem(out, ref, tolerance)
        coarse = external_precision_problems(comparison, [external], "", [tag])
        if message is not None:
            result.status, result.message = "fail", message
        elif coarse:
            result.status = "fail"
            result.message = coarse[0]
        else:
            _measure(result, out, ref, tolerance, external.half_unit)
            result.message = (f"reference {external.value_text} {external.unit}, {external.digits} digits "
                              f"reported; the tolerance is widened by their rounding, at most the "
                              f"tolerance itself, "
                              f"{exact.format_fraction(external.half_unit, 2)}")
            if result.outside:
                result.status = "fail"
        report.results.append(result)
    return report


def change_report(new: object, new_files: Path | None, old: object | None, old_files: Path | None,
                  comparison: Comparison) -> list[QuantityResult]:
    """The change of every compared quantity between two self references.

    Status "changed" or "unchanged" with the largest absolute and relative
    change, "new" when there is no old reference, or "fail" when a quantity
    cannot be compared.
    """
    results = []
    new_type = document_scalar_type(new)
    old_type = document_scalar_type(old) if old is not None else None
    for quantity in comparison.quantities:
        result = QuantityResult(quantity.path, "new")
        if old is None:
            result.message = "no earlier self reference"
            results.append(result)
            continue
        if quantity.integer:
            _compare_integer(result, new, old, quantity.path, "new reference", "old reference")
            if result.status != "fail":
                # _compare_integer passes only equal integers.
                result.status, result.message = "unchanged", str(result.obtained_integer)
            elif result.is_integer:
                # Two integers that differ: a change, not a failure to compare.
                result.status = "changed"
                result.message = f"old {result.reference_integer}, new {result.obtained_integer}"
            results.append(result)
            continue
        out = _read(new, quantity.path, new_files, new_type, "new reference")
        ref = _read(old, quantity.path, old_files, old_type, "old reference")
        message = out if isinstance(out, str) else (ref if isinstance(ref, str) else None)
        if message is None:
            message = _structure_problem(out, ref, None)
        if message is not None:
            result.status, result.message = "fail", message
        else:
            _measure(result, out, ref, None)
            unchanged = result.max_absolute == 0
            result.status = "unchanged" if unchanged else "changed"
        results.append(result)
    return results
