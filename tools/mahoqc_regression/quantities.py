"""Quantities of an output document, inline or in side-car files.

The forms are those of docs/design/input-output-schema.md, "Quantities", and
docs/design/side-car-format.md:

  scalar          { "value": v, "unit": u }, v a real or [real, imaginary]
  inline array    { "unit": u, "shape": [...], "values": [...] } with an
                  optional "complex": true
  side-car array  { "unit": u, "shape": [...], "file": f, "element_type": t,
                    "precision_bits": p (mpfr only), "complex": c,
                    "byte_order": "little" (binary only), "symmetry": "none",
                    "sha256": h }; the files of `ci.density` and those of
                    `mp2_gradient.density` and `cc_gradient.density` may have the layout "rdm_spin_blocks" with "packing":
                    { "order": k, "orbitals": n }

The members PLAIN_NUMBERS of `results.cc.amplitudes` are numbers without an
object and are read as dimensionless scalars.

Every element is returned as an exact Fraction, or a pair of Fractions for a
complex element.
"""

from __future__ import annotations

import hashlib
import math
import re
from fractions import Fraction
from pathlib import Path
from typing import Tuple, Union

from . import exact
from .jsontext import JsonNumber

# As documents.MAXIMUM_INTEGER_DIGITS and documents.INT64_MIN/INT64_MAX: an
# integer is in the range of a signed 64-bit integer. Text longer than 19
# digits is rejected before it is converted.
MAXIMUM_INTEGER_DIGITS = 19
INT64_MIN = -2 ** 63
INT64_MAX = 2 ** 63 - 1


def _int64_value(value: JsonNumber) -> int | None:
    """The value of an integer token, or None outside the signed 64-bit range."""
    if len(value.text.lstrip("-")) > MAXIMUM_INTEGER_DIGITS:
        return None
    number = int(value.text)
    return number if INT64_MIN <= number <= INT64_MAX else None

PLAIN_FILE_NAME = re.compile(r"[A-Za-z0-9_\-][A-Za-z0-9_.\-]*")
SHA256_HEX = re.compile(r"[0-9a-f]{64}")

# Dimensionless results that the output schema of mahoqc-cc gives as plain numbers
# and that a comparison specification may name. Anywhere else a unit is required.
PLAIN_NUMBERS = ("results.cc.amplitudes.singles_norm", "results.cc.amplitudes.doubles_norm")

Element = Union[Fraction, Tuple[Fraction, Fraction]]


class QuantityError(Exception):
    """A quantity that cannot be read."""


class Quantity:
    """A quantity: unit, shape (None for a scalar), complexity, and elements."""

    def __init__(self, unit: str, shape: tuple[int, ...] | None, is_complex: bool, values: list[Element]) -> None:
        self.unit = unit
        self.shape = shape
        self.is_complex = is_complex
        self.values = values

    def shape_text(self) -> str:
        kind = "complex" if self.is_complex else "real"
        if self.shape is None:
            return f"{kind} scalar"
        return f"{kind} array of shape [{', '.join(str(n) for n in self.shape)}]"


def _real(value: object, where: str) -> Fraction | None:
    try:
        return exact.real_of_json(value)
    except exact.NumberError as error:
        raise QuantityError(f"{where}: {error}") from None


def _element(value: object, is_complex: bool, where: str, binary: str | None = None) -> Element:
    """An inline element; with `binary`, rounded to that binary format.

    Inline values are decimal text. A value of a binary scalar type is rounded
    to its type, ties to even, so that it equals the bits the same value has in
    a side-car file (docs/design/regression-harness.md, "Comparison rules").
    """
    if is_complex:
        if not (isinstance(value, list) and len(value) == 2):
            raise QuantityError(f"{where}: a complex value is an array of two reals")
        real = _real(value[0], where)
        imaginary = _real(value[1], where)
        if real is None or imaginary is None:
            raise QuantityError(f"{where}: a complex value is an array of two reals")
        return (_rounded(real, binary, where), _rounded(imaginary, binary, where))
    real = _real(value, where)
    if real is None:
        raise QuantityError(f"{where}: the value is not a real number")
    return _rounded(real, binary, where)


def _rounded(value: Fraction, binary: str | None, where: str) -> Fraction:
    if binary is None:
        return value
    try:
        return exact.round_to_binary(value, binary)
    except exact.EncodingError as error:
        raise QuantityError(f"{where}: {error}") from None


def _integer(value: object, where: str) -> int:
    if not (isinstance(value, JsonNumber) and value.is_integer_token()):
        raise QuantityError(f"{where}: an integer is required")
    number = _int64_value(value)
    if number is None:
        raise QuantityError(f"{where}: the integer is outside the range of a signed 64-bit integer")
    return number


def _shape(value: object, where: str) -> tuple[int, ...]:
    if not isinstance(value, list) or not value:
        raise QuantityError(f"{where}: a shape is a nonempty array of integers")
    shape = tuple(_integer(item, f"{where}[{index}]") for index, item in enumerate(value))
    if any(dimension < 0 for dimension in shape):
        raise QuantityError(f"{where}: a dimension is negative")
    return shape


def _count(shape: tuple[int, ...]) -> int:
    count = 1
    for dimension in shape:
        count *= dimension
    return count


def read_quantity(node: object, path: str, side_car_directory: Path | None,
                  scalar_type: exact.ScalarType | None = None, *, spin_blocks: bool = False) -> Quantity:
    """The quantity at `path`. Raises QuantityError, and only QuantityError.

    When `scalar_type` is given, a side-car file must hold elements of that
    type and precision (side-car-format.md, "Reading"), and an inline value of
    a binary type is rounded to that type. `spin_blocks` admits the packed
    layout, for the files of `ci.density`, `mp2_gradient.density` and `cc_gradient.density` only.
    """
    try:
        return _read_quantity(node, path, side_car_directory, scalar_type, spin_blocks)
    except QuantityError:
        raise
    except (ValueError, ArithmeticError, MemoryError, RecursionError) as error:
        # A decoding failure not foreseen above is still a quantity that
        # cannot be read, reported as such and never as a traceback.
        raise QuantityError(f"{path}: the value cannot be decoded: {type(error).__name__}: "
                            f"{str(error)[:200]}") from None


def _read_quantity(node: object, path: str, side_car_directory: Path | None,
                   scalar_type: exact.ScalarType | None, spin_blocks: bool) -> Quantity:
    binary = scalar_type.name if scalar_type is not None and scalar_type.is_binary else None
    if path in PLAIN_NUMBERS and not isinstance(node, dict):
        return Quantity("dimensionless", None, False, [_element(node, False, path, binary)])
    if not isinstance(node, dict) or "unit" not in node:
        raise QuantityError(f"{path}: not a quantity (an object with a unit)")
    unit = node["unit"]
    if not isinstance(unit, str):
        raise QuantityError(f"{path}.unit: the unit is a string")
    if path == "results.final_geometry":
        # Comparison checks identities against both echoes before measuring.
        atoms = node.get("atoms")
        if unit != "bohr" or not isinstance(atoms, list) or not atoms:
            raise QuantityError(f"{path}: expected atoms in bohr")
        values = []
        for i, atom in enumerate(atoms):
            xyz = atom.get("position") if isinstance(atom, dict) else None
            if not isinstance(xyz, list) or len(xyz) != 3:
                raise QuantityError(f"{path}.atoms[{i}]: expected three coordinates")
            values.extend(_element(x, False, f"{path}.atoms[{i}].position[{j}]", binary)
                          for j, x in enumerate(xyz))
        return Quantity(unit, (3, len(atoms)), False, values)
    if "value" in node:
        value = node["value"]
        is_complex = isinstance(value, list)
        return Quantity(unit, None, is_complex, [_element(value, is_complex, f"{path}.value", binary)])
    if "shape" not in node:
        raise QuantityError(f"{path}: a quantity has a value or a shape")
    shape = _shape(node["shape"], f"{path}.shape")
    count = _count(shape)
    complex_flag = node.get("complex", False)
    if not isinstance(complex_flag, bool):
        raise QuantityError(f"{path}.complex: a boolean is required")
    if "values" in node:
        values = node["values"]
        if not isinstance(values, list):
            raise QuantityError(f"{path}.values: an array is required")
        if len(values) != count:
            raise QuantityError(f"{path}.values: {len(values)} values, but the shape has {count} elements")
        return Quantity(unit, shape, complex_flag,
                        [_element(item, complex_flag, f"{path}.values[{index}]", binary)
                         for index, item in enumerate(values)])
    if "file" in node:
        if side_car_directory is None:
            raise QuantityError(f"{path}: a side-car file is described, but no side-car directory is known")
        return Quantity(unit, shape, complex_flag,
                        read_side_car(node, path, shape, side_car_directory, scalar_type,
                                      spin_blocks=spin_blocks))
    raise QuantityError(f"{path}: an array quantity has values or a file")


def _shortened(text: str) -> str:
    """`text`, cut to 30 characters for a message."""
    return text if len(text) <= 30 else text[:27] + "..."


def read_integer(node: object, path: str) -> int:
    """The integer result at `path` (docs/design/regression-harness.md, "Integer results").

    A JSON integer: a number token without a fraction and without an
    exponent, in the range of a signed 64-bit integer. Anything else raises
    QuantityError, and only QuantityError, with a message naming what was
    found.
    """
    if isinstance(node, JsonNumber):
        if not node.is_integer_token():
            raise QuantityError(f"{path}: the number {node.text} has a fraction or an exponent; an integer "
                                f"result is a JSON integer")
        number = _int64_value(node)
        if number is None:
            raise QuantityError(f"{path}: the integer {_shortened(node.text)} is outside the range of a "
                                f"signed 64-bit integer, [-2^63, 2^63 - 1]")
        return number
    if isinstance(node, dict):
        found = "a quantity object" if "unit" in node else "an object"
    elif isinstance(node, str):
        found = "a string"
    elif isinstance(node, list):
        found = "an array"
    elif node is None:
        found = "null"
    elif isinstance(node, bool):
        found = "a boolean"
    else:
        found = type(node).__name__
    raise QuantityError(f"{path}: {found}, not an integer; an integer result is a JSON integer")


def _check_spin_blocks(node: dict, path: str, shape: tuple[int, ...]) -> None:
    """The length implied by `packing` (side-car-format.md, "Layout rdm_spin_blocks")."""
    packing = node.get("packing")
    if not isinstance(packing, dict) or packing.keys() != {"order", "orbitals"}:
        raise QuantityError(f"{path}.packing: an object with the members order and orbitals is required")
    order = _integer(packing["order"], f"{path}.packing.order")
    orbitals = _integer(packing["orbitals"], f"{path}.packing.orbitals")
    if not 1 <= order <= 4 or orbitals < 0:
        raise QuantityError(f"{path}.packing: the order is 1 to 4 and the number of orbitals not negative")
    rows = [math.comb(orbitals, m) * math.comb(orbitals, order - m) for m in range(order + 1)]
    length = sum(r * (r + 1) // 2 for r in rows)
    if shape != (length,):
        raise QuantityError(f"{path}.shape: {list(shape)}, but the packing implies [{length}]")


def read_side_car(node: dict, path: str, shape: tuple[int, ...], directory: Path,
                  scalar_type: exact.ScalarType | None = None, *, decode: bool = True,
                  spin_blocks: bool = False) -> list[Element]:
    """Check file integrity; return elements only for numerical reads."""
    for member in ("file", "element_type", "complex", "symmetry", "sha256"):
        if member not in node:
            raise QuantityError(f"{path}: a side-car description has the member {member}")
    name = node["file"]
    if not isinstance(name, str) or PLAIN_FILE_NAME.fullmatch(name) is None or name.startswith("."):
        raise QuantityError(f"{path}.file: not a plain file name")
    element_type = node["element_type"]
    is_complex = node["complex"]
    if not isinstance(is_complex, bool):
        raise QuantityError(f"{path}.complex: a boolean is required")
    if spin_blocks and node["symmetry"] == "rdm_spin_blocks":
        _check_spin_blocks(node, path, shape)
    elif node["symmetry"] != "none":
        raise QuantityError(f'{path}.symmetry: only "none" is defined' +
                            (' besides "rdm_spin_blocks"' if spin_blocks else ''))
    elif spin_blocks and "packing" in node:
        raise QuantityError(f'{path}.packing: given only for the layout "rdm_spin_blocks"')
    # The error records of an exported gausslet Hamiltonian, unit `mixed`, are in the preparation type
    # of the integrals, which is binary64 for binary32 (docs/design/gausslet-executable.md, "Format").
    expected = scalar_type.name if scalar_type is not None else None
    if expected == "binary32" and node.get("unit") == "mixed":
        expected = "binary64"
    if expected is not None and element_type != expected:
        raise QuantityError(f"{path}.element_type: the file holds {element_type} elements; "
                            f"the document was computed in {scalar_type.name}")
    checksum = node["sha256"]
    if not isinstance(checksum, str) or SHA256_HEX.fullmatch(checksum) is None:
        raise QuantityError(f"{path}.sha256: 64 lower-case hexadecimal digits are required")
    count = _count(shape)
    parts = 2 if is_complex else 1

    if isinstance(element_type, str) and element_type in exact.BINARY_FORMATS:
        if "precision_bits" in node:
            raise QuantityError(f"{path}.precision_bits: given only for mpfr elements")
        if node.get("byte_order") != "little":
            raise QuantityError(f'{path}.byte_order: "little" is required for a binary file')
        size = exact.BINARY_FORMATS[element_type][2]
        expected_size = count * parts * size
    elif element_type == "mpfr":
        if "byte_order" in node:
            raise QuantityError(f"{path}.byte_order: given only for binary files")
        bits = node.get("precision_bits")
        if not (isinstance(bits, JsonNumber) and bits.is_integer_token()) or _int64_value(bits) is None:
            raise QuantityError(f"{path}.precision_bits: an integer is required for mpfr elements")
        if scalar_type is not None and int(bits.text) != scalar_type.precision_bits:
            raise QuantityError(f"{path}.precision_bits: the file holds {bits.text}-bit elements; "
                                f"the document was computed with {scalar_type.precision_bits} bits")
        expected_size = None
    else:
        raise QuantityError(f'{path}.element_type: unknown element type "{element_type}"')

    file_path = Path(directory) / name
    try:
        # The size is checked before the contents are read, so a description
        # whose shape exceeds the file reserves nothing.
        if not file_path.is_file():
            raise QuantityError(f"{path}.file: missing or not a regular file: {file_path}")
        actual_size = file_path.stat().st_size
        if expected_size is not None and actual_size != expected_size:
            raise QuantityError(f"{path}.file: {name} has {actual_size} bytes; the shape implies {expected_size}")
        data = file_path.read_bytes()
    except OSError as error:
        raise QuantityError(f"{path}.file: cannot read {file_path}: {error.strerror}") from None
    if hashlib.sha256(data).hexdigest() != checksum:
        raise QuantityError(f"{path}.sha256: the SHA-256 of {name} does not match its description")

    values: list[Element] = []
    if expected_size is not None:
        if not decode:
            return []
        try:
            reals = [exact.decode_binary(data[offset:offset + size], element_type)
                     for offset in range(0, len(data), size)]
        except exact.EncodingError as error:
            raise QuantityError(f"{path}.file: {name}: {error}") from None
    else:
        if data.count(b"\n") != count or (data and not data.endswith(b"\n")):
            raise QuantityError(f"{path}.file: {name} does not hold {count} lines")
        reals = []
        for line_number, line in enumerate(data.split(b"\n")[:-1], start=1):
            try:
                fields = line.decode("ascii").split(" ")
            except UnicodeDecodeError:
                raise QuantityError(f"{path}.file: {name}, line {line_number}: not ASCII text") from None
            if len(fields) != parts or not all(fields):
                raise QuantityError(f"{path}.file: {name}, line {line_number}: {parts} number(s) per line are required")
            if not decode:
                continue
            for field in fields:
                try:
                    reals.append(exact.fraction_of_text(field))
                except exact.NumberError as error:
                    raise QuantityError(f"{path}.file: {name}, line {line_number}: {error}") from None
    if is_complex:
        values = [(reals[index], reals[index + 1]) for index in range(0, len(reals), 2)]
    else:
        values = list(reals)
    return values


def side_car_descriptions(node: object, path: str = "", *, stored_results: bool = False) -> list[tuple[str, dict]]:
    """Find side-cars; inside stored results include incomplete declarations too.

    A checksum alone can describe basis data. A shape with values is inline.
    Whole-document migration also visits input files and provenance, where
    file names alone do not identify arrays.
    """
    found: list[tuple[str, dict]] = []
    if isinstance(node, dict):
        if stored_results:
            candidate = ("file" in node or "element_type" in node or "byte_order" in node
                         or ("shape" in node and "values" not in node))
        else:
            candidate = "file" in node and "sha256" in node and "shape" in node
        if candidate:
            found.append((path, node))
        for key, member in node.items():
            found.extend(side_car_descriptions(member, f"{path}.{key}" if path else key,
                                               stored_results=stored_results))
    elif isinstance(node, list):
        for index, element in enumerate(node):
            found.extend(side_car_descriptions(element, f"{path}[{index}]", stored_results=stored_results))
    return found


def check_stored_side_car(node: dict, path: str, directory: Path | None, scalar: exact.ScalarType, *,
                          spin_blocks: bool = False) -> None:
    if directory is None:
        raise QuantityError(f"{path}: no side-car directory is known")
    if "value" in node or "values" in node or not isinstance(node.get("unit"), str):
        raise QuantityError(f"{path}: expected a side-car array with a unit and no inline values")
    read_side_car(node, path, _shape(node.get("shape"), f"{path}.shape"), directory, scalar, decode=False,
                  spin_blocks=spin_blocks)


def output_side_car_directory(document: object, document_path: Path) -> Path | None:
    """Where an output document's side-car files lie by default.

    docs/design/side-car-format.md places them at
    <input directory>/<output.directory>/<file>. The output alone does not
    state the input directory; the default takes the directory of the document
    file, which is where run-regression writes it. None when the echoed
    output.directory breaks the rule of input-output-schema.md (a nonempty
    relative path without a ".." component); a side-car file is then not read.
    """
    from .documents import output_directory_problem  # avoids an import cycle

    directory: object = "."
    echoed = document.get("input") if isinstance(document, dict) else None
    if isinstance(echoed, dict) and isinstance(echoed.get("output"), dict):
        directory = echoed["output"].get("directory", ".")
    if output_directory_problem(directory) is not None:
        return None
    return Path(document_path).parent / directory
