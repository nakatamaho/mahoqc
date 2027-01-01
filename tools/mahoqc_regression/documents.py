"""The files under regressions/ and samples/ and their validation.

The formats are those of docs/design/regression-harness.md. Where that document
is silent, the choices made here are listed in the module docstrings of the
tools and in the report of the change that added them.
"""

from __future__ import annotations

import os
import re
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

from . import exact
from .jsontext import JsonError, JsonNumber, PathError, dump_bytes, load_file, parse_path
from .scf_checks import OH_ALIGNMENT, OH_DENSITIES

# The current version of every schema. The versions of mahoqc-input and
# mahoqc-output are those of modules/io (input.hpp, output.hpp); a test checks
# that the two agree.
CURRENT_VERSIONS = {
    "mahoqc-input": 2,
    "mahoqc-output": 3,
    "mahoqc-comparison": 1,
    "mahoqc-external-reference": 1,
    "mahoqc-molecule-provenance": 1,
}

TOLERANCE_KINDS = ("floating_point", "algorithmic", "convergence")
SPEEDS = ("fast", "slow")
# The kinds of error of docs/design/runtime-model.md, "Errors"; an expected
# error names one of them (docs/design/regression-harness.md, "Expected errors").
ERROR_KINDS = ("invalid_input", "unsupported", "not_converged", "numerical_failure", "io_failure",
               "internal_error")
# The M7 and M8 verification tables also name families without a variant.
CASE_NAME = re.compile(r"[a-z0-9]+(?:-[a-z0-9]+){2,}|ci-(?:davidson|ohrohf|precision|errors|fcidump)"
                       r"|density-(?:precision|errors)")
# The short name of a milestone, as ROADMAP.md writes it (M0, M12), and the
# name of its directory under regressions/ and samples/: M and the number
# padded to six digits (M000000, M000012), so that `ls` lists the directories
# in milestone order. The milestones of the gausslet line have G in place of M
# (G4, G000004).
MILESTONE_NAME = re.compile(r"([MG])(0|[1-9][0-9]*)")
MILESTONE_DIRECTORY = re.compile(r"([MG])([0-9]{6})")
MILESTONE_DIGITS = 6
MILESTONE_SERIES = "MG"
PROGRAM_NAME = re.compile(r"mahoqc-[a-z0-9]+(?:-[a-z0-9]+)*")
ANCHOR = re.compile(r'<a id="([^"]+)"></a>')
SELF_REFERENCE = re.compile(r"self-reference\.(.+)\.json")


def is_ignored(name: str) -> bool:
    """Whether an entry of regressions/ or samples/ is ignored, at every level.

    An entry whose name begins with "." (.gitkeep, .DS_Store) is ignored: it
    cannot be a milestone, case, or sample name, nor a file a case or sample
    holds (docs/design/regression-harness.md, "Milestone directories").
    """
    return name.startswith(".")


def printable(text: str) -> str:
    """`text` with every non-printable character escaped as repr() escapes it.

    A problem message echoes names from the tree and from documents; a control
    character in such a name is shown as \\x00, \\n, or \\u200b and never written
    to the terminal or a log as it is. Printable text, including non-ASCII
    letters, is kept; applying the function twice gives the same text.
    """
    return "".join(character if character.isprintable() else repr(character)[1:-1] for character in text)


def symlink_problem(path: Path, tree: str) -> str:
    """The problem of a symbolic link under regressions/ or samples/; it is never followed."""
    return f"{path}: a symbolic link; no symbolic link belongs under {tree}/, and it is not followed"


def symlinks_below(directory: Path) -> list[Path]:
    """Every symbolic link below `directory`, without following any; ignored entries are skipped."""
    links = []
    for current, directories, files in os.walk(directory, followlinks=False):
        directories[:] = sorted(name for name in directories if not is_ignored(name))
        for name in directories + sorted(files):
            path = Path(current) / name
            if not is_ignored(name) and path.is_symlink():
                links.append(path)
    return sorted(links)


def symlinks_on_path(root: Path, path: Path) -> list[Path]:
    """The symbolic links among the components of `path` below `root`, read lexically.

    `path` is normalised without resolving links; a path that does not lie
    lexically below `root` gives no link (the caller reports where it points).
    """
    root = Path(os.path.normpath(root))
    normal = Path(os.path.normpath(path))
    try:
        parts = normal.relative_to(root).parts
    except ValueError:
        return []
    links = []
    current = root
    for part in parts:
        current = current / part
        if current.is_symlink():
            links.append(current)
    return links


class DocumentError(Exception):
    """A file that is not valid. Carries every problem found, with non-printable characters escaped."""

    def __init__(self, problems: list[str]) -> None:
        problems = [printable(problem) for problem in problems]
        super().__init__("; ".join(problems))
        self.problems = problems


# The most digits an integer member (a version, a precision, a thread count, a
# dimension) may have: those of a signed 64-bit integer, the range io reads.
# Longer integer text is not converted, so that no conversion is unbounded;
# text of 19 digits is then checked against the range [INT64_MIN, INT64_MAX].
MAXIMUM_INTEGER_DIGITS = 19
INT64_MIN = -2 ** 63
INT64_MAX = 2 ** 63 - 1


def is_integer(value: object) -> bool:
    return isinstance(value, JsonNumber) and value.is_integer_token() and \
        len(value.text.lstrip("-")) <= MAXIMUM_INTEGER_DIGITS and INT64_MIN <= int(value.text) <= INT64_MAX


def integer_value(value: object) -> int | None:
    return int(value.text) if is_integer(value) else None


def case_name_problem(name: object) -> str | None:
    """Why `name` is not a case name, or None when it is one."""
    if not isinstance(name, str) or CASE_NAME.fullmatch(name) is None:
        shown = printable(name) if isinstance(name, str) and len(name) <= 80 else "(the given name)"
        return (f'"{shown}" is not a case name: <method>-<molecule>-<variant>, in lower case with '
                f'hyphens, naming a case directory in a milestone directory')
    return None


def output_directory_problem(value: object) -> str | None:
    """Why `value` is not a valid output.directory, or None when it is valid.

    The rule of docs/design/input-output-schema.md, "Output options": a
    nonempty relative path without a ".." component (and without NUL).
    """
    if not isinstance(value, str) or value == "":
        return "output.directory is a nonempty string"
    if value.startswith("/") or "\0" in value:
        return f'output.directory "{value}" is not a relative path'
    if ".." in value.split("/"):
        return f'output.directory "{value}" has a ".." component'
    return None


def schema_of(document: object) -> tuple[str | None, int | None]:
    """The schema name and version of a document, or None for what is absent."""
    if not isinstance(document, dict) or not isinstance(document.get("schema"), dict):
        return None, None
    record = document["schema"]
    name = record.get("name") if isinstance(record.get("name"), str) else None
    return name, integer_value(record.get("version"))


def check_schema(document: object, expected_name: str, where: str) -> list[str]:
    """The schema record must name `expected_name` at its current version."""
    name, version = schema_of(document)
    if name is None or version is None:
        return [f"{where}: the document has no schema record with a name and an integer version"]
    if name != expected_name:
        return [f'{where}: the schema is "{name}", not "{expected_name}"']
    current = CURRENT_VERSIONS[expected_name]
    if version != current:
        return [f"{where}: schema {name} version {version} is not the current version {current}"]
    return []


def unknown_members(document: dict, allowed: set[str], where: str) -> list[str]:
    return [f'{where}: unknown member "{key}"' for key in document if key not in allowed]


def nonempty_string(value: object) -> bool:
    return isinstance(value, str) and value != ""


def bibliography_anchors(repository_root: Path) -> set[str]:
    path = repository_root / "docs" / "references" / "bibliography.md"
    try:
        return set(ANCHOR.findall(path.read_text(encoding="utf-8")))
    except OSError:
        return set()


def load(path: Path, expected_name: str) -> tuple[object, list[str]]:
    """A document and the problems of its schema record."""
    try:
        document = load_file(path)
    except JsonError as error:
        return None, [str(error)]
    return document, check_schema(document, expected_name, str(path))


# ---------------------------------------------------------------------------
# Comparison specification


class Tolerance:
    """The tolerance of one quantity for one scalar type."""

    def __init__(self, kind: str, unit: str, absolute: Fraction | None, relative: Fraction | None) -> None:
        self.kind = kind
        self.unit = unit
        self.absolute = absolute
        self.relative = relative

    def describe(self) -> str:
        parts = []
        if self.absolute is not None:
            parts.append(f"absolute {exact.format_fraction(self.absolute, 3)} {self.unit}")
        if self.relative is not None:
            parts.append(f"relative {exact.format_fraction(self.relative, 3)}")
        return ", ".join(parts) + f" ({self.kind})"


class ComparedQuantity:
    """One entry of a comparison specification.

    A quantity entry has `tolerance`: `tolerances` maps each scalar type to its
    Tolerance. An integer entry has `integer` (docs/design/regression-harness.md,
    "Integer results"): `integer` is True, `tolerances` is empty, and the
    result is compared exactly for every type of `tags`.
    """

    def __init__(self, path: str, tolerances: dict[str, Tolerance], justification: str,
                 integer: bool = False, integer_tags: list[str] | None = None) -> None:
        self.path = path
        self.tolerances = tolerances
        self.justification = justification
        self.integer = integer
        self.tags = list(integer_tags or []) if integer else list(tolerances)


class ExpectedError:
    """The error document a case expects for one scalar type
    (docs/design/regression-harness.md, "Expected errors").

    `kind` is an error kind, `location` the exact location (a string, or None
    for null), and `message_contains` the fragments that must each occur in
    the message.
    """

    def __init__(self, tag: str, kind: str, location: str | None, message_contains: list[str],
                 justification: str) -> None:
        self.tag = tag
        self.kind = kind
        self.location = location
        self.message_contains = message_contains
        self.justification = justification

    def describe(self) -> str:
        where = "null" if self.location is None else self.location
        return f"{self.kind} at {where}"


class Comparison:
    """A comparison specification.

    Members beyond the design's `schema` and `quantities`: `program`, the
    executable that runs the case, `speed`, `fast` or `slow`, and
    `expected_errors`, the scalar types for which the case expects an error
    document. `density_alignment` opts into the OH azimuth rule.
    `reference_case` names the case whose program runs first. See
    docs/design/regression-harness.md.
    """

    def __init__(self, program: str, speed: str, quantities: list[ComparedQuantity],
                 expected_errors: dict[str, ExpectedError] | None = None,
                 density_alignment: str | None = None, reference_case: str | None = None) -> None:
        self.program = program
        self.speed = speed
        self.quantities = quantities
        self.expected_errors = dict(expected_errors or {})
        self.density_alignment = density_alignment
        self.reference_case = reference_case

    @property
    def success_tags(self) -> list[str]:
        """The scalar types whose runs succeed and are compared with self
        references: the types of the quantities, in the order of the first."""
        return list(self.quantities[0].tags) if self.quantities else []

    @property
    def error_tags(self) -> list[str]:
        """The scalar types for which the case expects an error document."""
        return list(self.expected_errors)

    @property
    def scalar_tags(self) -> list[str]:
        """Every scalar type the case is run for: the success types, then the
        expected-error types."""
        return self.success_tags + self.error_tags

    def find(self, path: str) -> ComparedQuantity | None:
        for quantity in self.quantities:
            if quantity.path == path:
                return quantity
        return None


def _tolerance_value(value: object, where: str, problems: list[str]) -> Fraction | None:
    try:
        real = exact.real_of_json(value)
    except exact.NumberError as error:
        problems.append(f"{where}: {error}")
        return None
    if real is None:
        problems.append(f"{where}: a tolerance is a decimal number or a string holding one")
        return None
    if real < 0:
        problems.append(f"{where}: a tolerance is not negative")
        return None
    return real


# The only value of an integer map (docs/design/regression-harness.md, "Integer results").
INTEGER_EXACT = "exact"


def _integer_entry(entry: dict, at: str, problems: list[str]) -> list[str] | None:
    """The scalar types of an integer entry, or None after recording its problems.

    `integer` is a nonempty map from scalar type tag to the string "exact";
    the entry has no `unit` and no `kind`.
    """
    count = len(problems)
    for member in ("unit", "kind"):
        if member in entry:
            problems.append(f'{at}.{member}: an integer entry has no unit and no kind; it is compared '
                            f'exactly')
    table = entry["integer"]
    if not isinstance(table, dict) or not table:
        problems.append(f'{at}.integer: an object of scalar types, each "{INTEGER_EXACT}", is required')
        return None
    tags = []
    for tag, value in table.items():
        try:
            exact.parse_scalar_tag(tag)
        except ValueError as error:
            problems.append(f"{at}.integer: {error}")
            continue
        if not (isinstance(value, str) and value == INTEGER_EXACT):
            shown = value if isinstance(value, str) else getattr(value, "text", type(value).__name__)
            problems.append(f'{at}.integer.{tag}: "{INTEGER_EXACT}" is the only value; an integer result '
                            f'has no tolerance, not {shown}')
            continue
        tags.append(tag)
    return tags if len(problems) == count else None


def _expected_errors(table: object, at: str, problems: list[str]) -> dict[str, ExpectedError]:
    """The member `expected_errors`: a nonempty map from scalar type tag to an
    object with `kind`, `location`, `message_contains`, and `justification`
    (docs/design/regression-harness.md, "Expected errors")."""
    result: dict[str, ExpectedError] = {}
    if not isinstance(table, dict) or not table:
        problems.append(f"{at}: an object of scalar types, each with its expected error, is required")
        return result
    for tag, entry in table.items():
        try:
            exact.parse_scalar_tag(tag)
        except ValueError as error:
            problems.append(f"{at}: {error}")
            continue
        eat = f"{at}.{tag}"
        if not isinstance(entry, dict):
            problems.append(f"{eat}: an object is required")
            continue
        count = len(problems)
        problems += unknown_members(entry, {"kind", "location", "message_contains", "justification"}, eat)
        kind = entry.get("kind")
        if kind not in ERROR_KINDS:
            problems.append(f"{eat}.kind: one of {', '.join(ERROR_KINDS)} is required")
        if "location" not in entry:
            problems.append(f"{eat}.location: the expected location, a string or null, is required")
        location = entry.get("location")
        if location is not None and not nonempty_string(location):
            problems.append(f"{eat}.location: a nonempty string or null is required")
        fragments = entry.get("message_contains")
        if not (isinstance(fragments, list) and fragments and all(nonempty_string(item) for item in fragments)):
            problems.append(f"{eat}.message_contains: a nonempty array of nonempty strings is required")
        if not nonempty_string(entry.get("justification")):
            problems.append(f"{eat}.justification: a nonempty string is required")
        if len(problems) == count:
            result[tag] = ExpectedError(tag, kind, location, list(fragments), entry["justification"])
    return result


def parse_comparison(document: object, where: str) -> Comparison:
    """A comparison specification. Raises DocumentError."""
    problems = check_schema(document, "mahoqc-comparison", where)
    if problems:
        raise DocumentError(problems)
    problems += unknown_members(document, {"schema", "program", "speed", "quantities", "expected_errors",
                                           "density_alignment", "reference_case"}, where)
    expected_errors: dict[str, ExpectedError] = {}
    if "expected_errors" in document:
        expected_errors = _expected_errors(document["expected_errors"], f"{where}: expected_errors", problems)
    program = document.get("program")
    if not (isinstance(program, str) and PROGRAM_NAME.fullmatch(program)):
        problems.append(f"{where}: program: the name of a MahoQC executable, mahoqc-<module>, is required")
    speed = document.get("speed")
    if speed not in SPEEDS:
        problems.append(f'{where}: speed: "fast" or "slow" is required')
    entries = document.get("quantities")
    quantities: list[ComparedQuantity] = []
    if not isinstance(entries, list):
        problems.append(f"{where}: quantities: an array is required")
        entries = []
    elif not entries and "expected_errors" not in document:
        # An empty array only in a case of expected errors alone.
        problems.append(f"{where}: quantities: a nonempty array is required (it is empty only in a case that "
                        f"lists expected_errors alone)")
    seen_paths: set[str] = set()
    for index, entry in enumerate(entries):
        at = f"{where}: quantities[{index}]"
        if not isinstance(entry, dict):
            problems.append(f"{at}: an object is required")
            continue
        problems += unknown_members(entry, {"path", "tolerance", "integer", "justification"} |
                                    ({"unit", "kind"} if "integer" in entry else set()), at)
        path = entry.get("path")
        try:
            parse_path(path if isinstance(path, str) else "")
        except PathError as error:
            problems.append(f"{at}.path: {error}")
            continue
        if path in seen_paths:
            problems.append(f'{at}.path: "{path}" is listed twice')
        seen_paths.add(path)
        if not nonempty_string(entry.get("justification")):
            problems.append(f"{at}.justification: a nonempty string is required")
        if "tolerance" in entry and "integer" in entry:
            problems.append(f'{at}: an entry has exactly one of "tolerance" and "integer", not both')
            continue
        if "tolerance" not in entry and "integer" not in entry:
            problems.append(f'{at}: an entry has exactly one of "tolerance" and "integer"; it has neither')
            continue
        if "integer" in entry:
            tags = _integer_entry(entry, at, problems)
            if tags is not None:
                quantities.append(ComparedQuantity(path, {}, entry.get("justification"), True, tags))
            continue
        tolerance = entry.get("tolerance")
        if not isinstance(tolerance, dict):
            problems.append(f"{at}.tolerance: an object is required")
            continue
        problems += unknown_members(tolerance, {"kind", "unit", "absolute", "relative"}, f"{at}.tolerance")
        kind = tolerance.get("kind")
        if kind not in TOLERANCE_KINDS:
            problems.append(f"{at}.tolerance.kind: one of {', '.join(TOLERANCE_KINDS)} is required")
        unit = tolerance.get("unit")
        if not nonempty_string(unit):
            problems.append(f"{at}.tolerance.unit: the unit of the quantity is required")
        bounds: dict[str, dict[str, Fraction | None]] = {}
        for bound in ("absolute", "relative"):
            if bound not in tolerance:
                continue
            table = tolerance[bound]
            if not isinstance(table, dict) or not table:
                problems.append(f"{at}.tolerance.{bound}: an object of scalar types is required")
                continue
            for tag, value in table.items():
                try:
                    exact.parse_scalar_tag(tag)
                except ValueError as error:
                    problems.append(f"{at}.tolerance.{bound}: {error}")
                    continue
                bounds.setdefault(tag, {"absolute": None, "relative": None})[bound] = _tolerance_value(
                    value, f"{at}.tolerance.{bound}.{tag}", problems)
        if not bounds:
            problems.append(f"{at}.tolerance: an absolute or a relative tolerance is required")
        tolerances = {tag: Tolerance(kind, unit, values["absolute"], values["relative"])
                      for tag, values in bounds.items()}
        quantities.append(ComparedQuantity(path, tolerances, entry.get("justification")))
    if quantities:
        tags = set(quantities[0].tags)
        for quantity in quantities[1:]:
            if set(quantity.tags) != tags:
                problems.append(f'{where}: quantity "{quantity.path}" lists the scalar types '
                                f'{sorted(quantity.tags)}, the first quantity {sorted(tags)}; '
                                f'every quantity lists the same types')
        if quantities and "binary64" not in tags:
            problems.append(f"{where}: every case with compared quantities is run for binary64, with a self "
                            f"reference")
        for tag in expected_errors:
            if tag in tags:
                problems.append(f"{where}: expected_errors.{tag}: the scalar type {tag} has tolerances or integer "
                                f"entries; a type either succeeds and is compared, or is expected to fail")
    alignment = document.get("density_alignment")
    if "density_alignment" in document:
        if alignment != OH_ALIGNMENT:
            problems.append(f'{where}: density_alignment: "{OH_ALIGNMENT}" is the only supported rule')
        elif program != "mahoqc-scf" or not set(OH_DENSITIES) <= {q.path for q in quantities if not q.integer}:
            problems.append(f"{where}: density_alignment requires mahoqc-scf and numerical total, alpha and beta densities")
    first = document.get("reference_case")
    if "reference_case" in document and case_name_problem(first) is not None:
        problems.append(f"{where}: reference_case: {case_name_problem(first)}")
    if problems:
        raise DocumentError(problems)
    return Comparison(program, speed, quantities, expected_errors, alignment, first)


# ---------------------------------------------------------------------------
# External reference


class ExternalQuantity:
    """A value of an external reference.

    `half_unit` is half a unit in the last digit of the value as printed: the
    rounding of the printed value. The comparison bound is the tolerance
    widened by exactly this half unit, which must not exceed the tolerance
    (external_precision_problems).
    """

    def __init__(self, source: str, path: str, value_text: str, unit: str, digits: int) -> None:
        self.source = source
        self.path = path
        self.value = exact.fraction_of_text(value_text)
        self.value_text = value_text
        self.unit = unit
        self.digits = digits
        exponent = Decimal(value_text).as_tuple().exponent
        self.half_unit = Fraction(1, 2) * Fraction(10) ** exponent


def significant_digits(text: str) -> int:
    """The number of significant digits of decimal text, trailing zeros included."""
    return len(Decimal(text).as_tuple().digits)


def parse_external_reference(document: object, where: str, case_directory: Path | None = None,
                             anchors: set[str] | None = None) -> list[ExternalQuantity]:
    """The quantities of an external reference. Raises DocumentError.

    A program source has `program`, `version`, `date`, `input` (a path below
    the case directory), and `quantities`. A literature source has
    `reference` (a bibliography anchor), `location` (the table or equation),
    and `quantities`.
    """
    problems = check_schema(document, "mahoqc-external-reference", where)
    if problems:
        raise DocumentError(problems)
    problems += unknown_members(document, {"schema", "sources"}, where)
    sources = document.get("sources")
    result: list[ExternalQuantity] = []
    if not isinstance(sources, list) or not sources:
        raise DocumentError(problems + [f"{where}: sources: a nonempty array is required"])
    for index, source in enumerate(sources):
        at = f"{where}: sources[{index}]"
        if not isinstance(source, dict):
            problems.append(f"{at}: an object is required")
            continue
        kind = source.get("kind")
        if kind == "program":
            problems += unknown_members(source, {"kind", "program", "version", "date", "input", "quantities"}, at)
            for member in ("program", "version", "date", "input"):
                if not nonempty_string(source.get(member)):
                    problems.append(f"{at}.{member}: a nonempty string is required")
            label = f"{source.get('program')} {source.get('version')}"
            input_path = source.get("input")
            if case_directory is not None and isinstance(input_path, str) and input_path:
                relative = Path(input_path)
                if relative.is_absolute() or ".." in relative.parts:
                    problems.append(f"{at}.input: a path below the case directory is required")
                elif not (case_directory / relative).is_file():
                    problems.append(f"{at}.input: {input_path} does not exist in the case directory")
        elif kind == "literature":
            problems += unknown_members(source, {"kind", "reference", "location", "quantities"}, at)
            reference = source.get("reference")
            if not nonempty_string(reference):
                problems.append(f"{at}.reference: the anchor of a bibliography entry is required")
            elif anchors is not None and reference not in anchors:
                problems.append(f'{at}.reference: "{reference}" is not an anchor of docs/references/bibliography.md')
            if not nonempty_string(source.get("location")):
                problems.append(f"{at}.location: the table or equation of the value is required")
            label = f"literature {reference}"
        else:
            problems.append(f'{at}.kind: "program" or "literature" is required')
            continue
        quantities = source.get("quantities")
        if not isinstance(quantities, list) or not quantities:
            problems.append(f"{at}.quantities: a nonempty array is required")
            continue
        for number, quantity in enumerate(quantities):
            qat = f"{at}.quantities[{number}]"
            if not isinstance(quantity, dict):
                problems.append(f"{qat}: an object is required")
                continue
            problems += unknown_members(quantity, {"path", "value", "unit", "digits_reported"}, qat)
            path = quantity.get("path")
            try:
                parse_path(path if isinstance(path, str) else "")
            except PathError as error:
                problems.append(f"{qat}.path: {error}")
                continue
            value = quantity.get("value")
            if not (isinstance(value, str) and exact.is_number_text(value)):
                problems.append(f"{qat}.value: the value is decimal text in a string")
                continue
            try:
                exact.decimal_exponent(value)
            except exact.NumberError as error:
                problems.append(f"{qat}.value: {error}")
                continue
            unit = quantity.get("unit")
            if not nonempty_string(unit):
                problems.append(f"{qat}.unit: a unit is required")
                continue
            digits = integer_value(quantity.get("digits_reported"))
            if digits is None or digits < 1:
                problems.append(f"{qat}.digits_reported: a positive integer is required")
                continue
            if digits != significant_digits(value):
                problems.append(f'{qat}.digits_reported: {digits}, but the value "{value}" has '
                                f'{significant_digits(value)} significant digits')
                continue
            result.append(ExternalQuantity(label, path, value, unit, digits))
    if problems:
        raise DocumentError(problems)
    return result


def external_precision_problems(comparison: Comparison, quantities: list[ExternalQuantity],
                                where: str, tags: list[str] | None = None) -> list[str]:
    """The external values printed too coarsely for a listed scalar type.

    For every scalar type the comparison lists, half a unit in the last
    printed digit of an external value must not exceed the tolerance of the
    quantity for that type: the absolute bound itself, and the relative bound
    times the magnitude of the value (docs/design/regression-harness.md,
    "External references").
    """
    problems = []
    for quantity in quantities:
        entry = comparison.find(quantity.path)
        if entry is None or entry.integer:
            continue
        for tag, tolerance in entry.tolerances.items():
            if tags is not None and tag not in tags:
                continue
            limits = []
            if tolerance.absolute is not None:
                limits.append(("absolute", tolerance.absolute))
            if tolerance.relative is not None:
                limits.append(("relative", tolerance.relative * abs(quantity.value)))
            for bound, limit in limits:
                if quantity.half_unit > limit:
                    prefix = f"{where}: {quantity.path} [{quantity.source}]: " if where else ""
                    problems.append(
                        f'{prefix}the value "{quantity.value_text}" is '
                        f'printed to half a unit of {exact.format_fraction(quantity.half_unit, 3)}, more than '
                        f'the {bound} tolerance for {tag}, {exact.format_fraction(limit, 3)}; it cannot '
                        f'verify a run of that type')
    return problems


# ---------------------------------------------------------------------------
# Milestone names and molecule provenance


def milestone_number(name: str) -> tuple[int, int]:
    """The series and the number of a milestone given by its short name (M0, G4) or its directory
    name (M000000, G000004).

    In the order of these pairs every M milestone comes before every G milestone. So the milestones
    up to a G milestone are the lower ones of G and all of M, and those up to an M milestone contain
    none of G (docs/design/regression-harness.md, "Milestone directories").
    """
    match = MILESTONE_NAME.fullmatch(name) or MILESTONE_DIRECTORY.fullmatch(name)
    if match is None:
        raise ValueError(f'"{printable(name)}" is not a milestone name: M0, M1, ... or its directory name '
                         f'M000000, M000001, ..., and G in place of M for the gausslet line')
    return MILESTONE_SERIES.index(match.group(1)), int(match.group(2))


def milestone_short_name(milestone: tuple[int, int]) -> str:
    """The name ROADMAP.md uses: M0, M1, M12, G4."""
    return f"{MILESTONE_SERIES[milestone[0]]}{milestone[1]}"


def milestone_directory_name(milestone: tuple[int, int]) -> str:
    """The directory of a milestone: M000000, M000001, M000012, G000004."""
    return f"{MILESTONE_SERIES[milestone[0]]}{milestone[1]:0{MILESTONE_DIGITS}d}"


def check_molecule_provenance(document: object, where: str, anchors: set[str]) -> list[str]:
    problems = check_schema(document, "mahoqc-molecule-provenance", where)
    if problems:
        return problems
    problems += unknown_members(document, {"schema", "kind", "description", "reference"}, where)
    kind = document.get("kind")
    if kind not in ("experiment", "literature", "constructed"):
        problems.append(f'{where}: kind: "experiment", "literature", or "constructed" is required')
    if not nonempty_string(document.get("description")):
        problems.append(f"{where}: description: a nonempty string is required")
    reference = document.get("reference", "absent")
    if kind == "constructed":
        if reference is not None:
            problems.append(f"{where}: reference: null for a constructed geometry")
    elif kind in ("experiment", "literature"):
        if not nonempty_string(reference):
            problems.append(f"{where}: reference: the anchor of a bibliography entry is required")
        elif reference not in anchors:
            problems.append(f'{where}: reference: "{reference}" is not an anchor of docs/references/bibliography.md')
    return problems


XYZ_COORDINATE = re.compile(r"\+?-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][-+]?[0-9]+)?")
XYZ_ELEMENT = re.compile(r"[A-Z][a-z]?")


def check_xyz(path: Path) -> list[str]:
    """The XYZ rules of docs/design/input-output-schema.md, "Geometry"."""
    return parse_xyz(path)[1]


def parse_xyz(path: Path) -> tuple[list[tuple[str, list[str]]], list[str]]:
    """The atoms of an XYZ file, as (element, coordinate texts), and its problems."""
    try:
        text = path.read_bytes().decode("utf-8")
    except (OSError, UnicodeDecodeError) as error:
        return [], [f"{path}: cannot be read as UTF-8 text: {error}"]
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    lines = [line[:-1] if line.endswith("\r") else line for line in lines]
    if len(lines) < 2:
        return [], [f"{path}: an XYZ file has a count line and a comment line"]
    count_text = lines[0].strip(" \t")
    if not re.fullmatch(r"[1-9][0-9]{0,8}", count_text):
        return [], [f"{path}, line 1: the number of atoms is a positive decimal integer"]
    count = int(count_text)
    atoms = lines[2:2 + count]
    if len(atoms) != count:
        return [], [f"{path}: {count} atoms are announced, {len(atoms)} lines follow"]
    problems = []
    parsed: list[tuple[str, list[str]]] = []
    for number, line in enumerate(atoms, start=3):
        fields = line.strip(" \t").replace("\t", " ").split()
        if len(fields) != 4 or XYZ_ELEMENT.fullmatch(fields[0]) is None or not all(
                XYZ_COORDINATE.fullmatch(field) and not field.startswith("+-") for field in fields[1:]):
            problems.append(f"{path}, line {number}: an atom line is an element symbol and three coordinates")
        else:
            parsed.append((fields[0], fields[1:]))
    for number, line in enumerate(lines[2 + count:], start=3 + count):
        if line.strip(" \t") != "":
            problems.append(f"{path}, line {number}: only blank lines may follow the last atom")
    return parsed, problems


# ---------------------------------------------------------------------------
# Self references


def first_difference(left: object, right: object, path: str = "") -> str | None:
    """The path of the first place where two documents differ, or None."""
    where = path or "(the document)"
    if isinstance(left, dict) and isinstance(right, dict):
        if set(left) != set(right):
            return f"{where} (members {sorted(left)} against {sorted(right)})"
        for key in left:
            found = first_difference(left[key], right[key], f"{path}.{key}" if path else key)
            if found is not None:
                return found
        return None
    if isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            return f"{where} ({len(left)} elements against {len(right)})"
        for index, (a, b) in enumerate(zip(left, right)):
            found = first_difference(a, b, f"{path}[{index}]")
            if found is not None:
                return found
        return None
    if type(left) is not type(right) or left != right:
        return where
    return None


def revision_problem(document: object, where: str) -> str | None:
    """Why the source revision of a self reference does not identify a commit, or None.

    A revision that is not a string, is `unknown`, or ends in `-modified`
    (a build of a tree with uncommitted changes) does not identify a commit
    (docs/design/regression-harness.md, "Self reference").
    """
    provenance = document.get("provenance") if isinstance(document, dict) else None
    revision = provenance.get("source_revision") if isinstance(provenance, dict) else None
    if isinstance(revision, str) and revision != "unknown" and not revision.endswith("-modified"):
        return None
    shown = printable(revision) if isinstance(revision, str) else "(none)"
    return (f"{where}: provenance.source_revision {shown} does not identify a commit; a self reference "
            f"is generated from a clean build of a committed revision")


# Where the packed layout `rdm_spin_blocks` is admitted (docs/design/side-car-format.md).
PACKED_FILES = ("results.ci.density.", "results.mp2_gradient.density.side_cars.",
                "results.cc_gradient.density.side_cars.")


def self_reference_problems(document: object, tag: str, where: str, comparison: Comparison | None,
                            side_car_directory: Path, raw: bytes | None = None,
                            expected_input: object = None, require_commit: bool = True) -> list[str]:
    """The problems of a self reference for the scalar type `tag`.

    With `expected_input`, the echoed input must equal it: the case input for
    this scalar type, as the MahoQC reader echoes it (tree.expected_echo).
    With `require_commit`, the source revision must identify a commit
    (revision_problem).
    """
    from .quantities import (QuantityError, check_stored_side_car, read_integer, read_quantity,
                             side_car_descriptions)  # avoids an import cycle
    from .jsontext import MISSING, get_path

    problems = check_schema(document, "mahoqc-output", where)
    if problems:
        return problems
    if document.get("status") != "success":
        problems.append(f'{where}: status: a self reference is the output of a successful run')
    if "run" in document:
        problems.append(f"{where}: a self reference is stored without its run record")
    provenance = document.get("provenance")
    if not isinstance(provenance, dict):
        return problems + [f"{where}: provenance: a provenance record is required"]
    for member in ("source_revision", "constants_set"):
        if not nonempty_string(provenance.get(member)):
            problems.append(f"{where}: provenance.{member}: a string is required")
    if require_commit and nonempty_string(provenance.get("source_revision")):
        problem = revision_problem(document, where)
        if problem is not None:
            problems.append(problem)
    try:
        expected = exact.parse_scalar_tag(tag)
    except ValueError as error:
        return problems + [f"{where}: {error}"]
    record = provenance.get("scalar_type")
    if not isinstance(record, dict) or record.get("name") != expected.name or \
            integer_value(record.get("precision_bits")) != expected.precision_bits:
        problems.append(f"{where}: provenance.scalar_type does not state {expected.name} with "
                        f"{expected.precision_bits} bits, as the file name {tag} requires")
    if expected_input is not None:
        difference = first_difference(document.get("input"), expected_input)
        if difference is not None:
            problems.append(f"{where}: the echoed input is not the input of the case for {tag}; "
                            f"they differ at input.{difference}")
    if raw is not None and dump_bytes(document) != raw:
        problems.append(f"{where}: the file is not in the form the MahoQC writer produces; "
                        f"a self reference is written only by update-reference")
    # Selected arrays already get integrity checks during numerical reading.
    checked = set()
    if comparison is not None:
        for quantity in comparison.quantities:
            node = get_path(document, quantity.path)
            if node is MISSING:
                problems.append(f"{where}: the compared quantity {quantity.path} is missing")
                continue
            try:
                if quantity.integer:
                    read_integer(node, quantity.path)
                else:
                    read_quantity(node, quantity.path, side_car_directory, expected)
                    if (isinstance(node, dict) and "file" in node and "value" not in node and "values" not in node
                            and quantity.path != "results.final_geometry"):
                        checked.add(quantity.path)
            except QuantityError as error:
                problems.append(f"{where}: {error}")
    for path, node in side_car_descriptions(document.get("results"), "results", stored_results=True):
        if path not in checked:
            try:
                check_stored_side_car(node, path, side_car_directory, expected,
                                      spin_blocks=path.startswith(PACKED_FILES))
            except QuantityError as error:
                problems.append(f"{where}: {error}")
    return problems
