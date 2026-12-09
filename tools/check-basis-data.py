#!/usr/bin/env python3
"""Check the basis-set data and its provenance records.

The data tests of docs/verification/basis.md, "Data files", for a data
directory in the layout of docs/design/basis.md, "Location" (by default
modules/basis/data/bse/):

  - index.json maps lower-case MahoQC names to plain file names ending in
    .json, and every file named there exists and has a provenance record
    <stem>.provenance.json;
  - every record has every member of docs/design/basis.md, "Provenance
    record", including the terms, names the basis set and the file of the
    index, and states the SHA-256 of the file; the file states the name and
    version of the record (bse_name, bse_version);
  - every entry of every element has the structure of docs/design/basis.md,
    "Source and format" and "Shells from basis-set data", positive exponents,
    and a nonzero coefficient in every column; an angular momentum above 6 or
    an effective core potential is reported (such elements are refused at run
    time with `unsupported`);
  - the condition number of the normalization sum of GBS-EQ-007 of every
    shell, sum |D_g D_g'| rho^(l+3/2) / sum D_g D_g' rho^(l+3/2), is computed
    with mpmath at 50 digits and reported (docs/design/basis.md, "Precision").

This program is independent of the C++ reader: it does not call MahoQC. The
configure-time check of the SHA-256 is cmake/MahoqcBasisData.cmake.

Usage: python3 tools/check-basis-data.py [--verbose] [data-directory]

Exit status 0 when every check holds and 1 otherwise.
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

try:
    import mpmath
except ImportError:  # The condition numbers need mpmath; the other checks do not.
    mpmath = None

REPOSITORY = Path(__file__).resolve().parents[1]
DEFAULT_DIRECTORY = REPOSITORY / "modules" / "basis" / "data" / "bse"
MAX_ANGULAR_MOMENTUM = 6
DECIMAL = re.compile(r"-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?")
DATE = re.compile(r"[0-9]{4}-[0-9]{2}-[0-9]{2}")
PLAIN_FILE = re.compile(r"[A-Za-z0-9_-][A-Za-z0-9_.-]*\.json")

RECORD_MEMBERS = {
    "schema": dict,
    "name": str,
    "bse_name": str,
    "bse_version": str,
    "retrieved": str,
    "retrieval_url": str,
    "file": str,
    "sha256": str,
    "format": dict,
    "publications": list,
    "terms": dict,
}
FORMAT_MEMBERS = ("name", "version", "specification", "specification_version")
TERMS_MEMBERS = ("statement", "source", "checked", "checked_by")


class Report:
    def __init__(self) -> None:
        self.errors: list[str] = []

    def error(self, message: str) -> None:
        self.errors.append(message)
        print(f"error: {message}", file=sys.stderr)


def is_zero(text: str) -> bool:
    mantissa = re.split("[eE]", text)[0]
    return all(character in "-.0" for character in mantissa)


def is_positive(text: str) -> bool:
    return not text.startswith("-") and not is_zero(text)


def condition_number(l: int, exponents: list[str], coefficients: list[str]) -> "mpmath.mpf":
    with mpmath.workdps(50):
        xs = [mpmath.mpf(text) for text in exponents]
        ds = [mpmath.mpf(text) for text in coefficients]
        total = mpmath.mpf(0)
        absolute = mpmath.mpf(0)
        for g in range(len(xs)):
            for h in range(len(xs)):
                rho = 2 * mpmath.sqrt(xs[g] * xs[h]) / (xs[g] + xs[h])
                term = ds[g] * ds[h] * rho ** (l + mpmath.mpf(3) / 2)
                total += term
                absolute += abs(term)
        return absolute / total


def check_entries(name: str, data: dict, report: Report, verbose: bool) -> None:
    elements = data.get("elements")
    if not isinstance(elements, dict):
        report.error(f"{name}: \"elements\" is not an object")
        return
    largest_condition = None
    shells = 0
    for key, element in elements.items():
        where = f"{name}: elements.{key}"
        if not re.fullmatch(r"[1-9][0-9]*", key) or not 1 <= int(key) <= 118:
            report.error(f"{where}: the key is not an atomic number")
            continue
        if not isinstance(element, dict):
            report.error(f"{where} is not an object")
            continue
        if "ecp_potentials" in element or "ecp_electrons" in element:
            print(f"{where}: effective core potential; refused at run time", file=sys.stderr)
        entries = element.get("electron_shells", [])
        if not isinstance(entries, list):
            report.error(f"{where}.electron_shells is not a list")
            continue
        for index, entry in enumerate(entries):
            at = f"{where}.electron_shells[{index}]"
            if not isinstance(entry, dict):
                report.error(f"{at} is not an object")
                continue
            momenta = entry.get("angular_momentum")
            exponents = entry.get("exponents")
            columns = entry.get("coefficients")
            if not (isinstance(momenta, list) and momenta and all(isinstance(l, int) and l >= 0 for l in momenta)):
                report.error(f"{at}: angular_momentum is not a nonempty list of nonnegative integers")
                continue
            if not (isinstance(exponents, list) and exponents and all(isinstance(t, str) and DECIMAL.fullmatch(t) for t in exponents)):
                report.error(f"{at}: exponents is not a nonempty list of decimal strings")
                continue
            if not all(is_positive(t) for t in exponents):
                report.error(f"{at}: an exponent is not positive")
            if not (isinstance(columns, list) and columns):
                report.error(f"{at}: coefficients is not a nonempty list of columns")
                continue
            good = True
            for column_index, column in enumerate(columns):
                if not (isinstance(column, list) and len(column) == len(exponents) and all(isinstance(t, str) and DECIMAL.fullmatch(t) for t in column)):
                    report.error(f"{at}: coefficient column {column_index} is not a list of {len(exponents)} decimal strings")
                    good = False
                elif all(is_zero(t) for t in column):
                    report.error(f"{at}: coefficient column {column_index} is zero")
                    good = False
            if "function_type" in entry and not isinstance(entry["function_type"], str):
                report.error(f"{at}: function_type is not a string")
            if len(momenta) >= 2 and len(columns) != len(momenta):
                report.error(f"{at}: {len(momenta)} angular momenta and {len(columns)} columns")
                good = False
            if any(l > MAX_ANGULAR_MOMENTUM for l in momenta):
                print(f"{at}: angular momentum above {MAX_ANGULAR_MOMENTUM}; refused at run time", file=sys.stderr)
                good = False
            if not good:
                continue
            for column_index, column in enumerate(columns):
                l = momenta[0] if len(momenta) == 1 else momenta[column_index]
                kept = [(e, d) for e, d in zip(exponents, column) if not is_zero(d)]
                shells += 1
                if mpmath is None:
                    continue
                kappa = condition_number(l, [e for e, _ in kept], [d for _, d in kept])
                if largest_condition is None or kappa > largest_condition[0]:
                    largest_condition = (kappa, f"{at}, column {column_index}")
                if verbose:
                    print(f"{at}, column {column_index}: l = {l}, condition number {mpmath.nstr(kappa, 6)}")
    if largest_condition is not None:
        print(f"{name}: {shells} shells; largest condition number of the normalization sum "
              f"{mpmath.nstr(largest_condition[0], 6)} at {largest_condition[1]}")
    else:
        print(f"{name}: {shells} shells")


def check_directory(directory: Path, verbose: bool) -> Report:
    report = Report()
    index_path = directory / "index.json"
    try:
        index = json.loads(index_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        report.error(f"{index_path}: {error}")
        return report
    if not isinstance(index, dict):
        report.error(f"{index_path} is not an object")
        return report
    for name, file_name in index.items():
        if name != name.lower():
            report.error(f"index.json: \"{name}\" is not in lower case")
        if not isinstance(file_name, str) or not PLAIN_FILE.fullmatch(file_name):
            report.error(f"index.json: the file of \"{name}\" is not a plain file name ending in .json")
            continue
        file_path = directory / file_name
        record_path = directory / (file_name[: -len(".json")] + ".provenance.json")
        if not file_path.is_file():
            report.error(f"{file_path} does not exist")
            continue
        if not record_path.is_file():
            report.error(f"{record_path} does not exist")
            continue
        content = file_path.read_bytes()
        try:
            record = json.loads(record_path.read_text(encoding="utf-8"))
        except ValueError as error:
            report.error(f"{record_path}: {error}")
            continue
        for member, kind in RECORD_MEMBERS.items():
            if not isinstance(record.get(member), kind):
                report.error(f"{record_path}: member \"{member}\" missing or not a {kind.__name__}")
        if record.get("schema") != {"name": "mahoqc-basis-provenance", "version": 1}:
            report.error(f"{record_path}: schema is not mahoqc-basis-provenance, version 1")
        for member in FORMAT_MEMBERS:
            if not isinstance(record.get("format", {}).get(member), str):
                report.error(f"{record_path}: format.{member} missing")
        for member in TERMS_MEMBERS:
            if not isinstance(record.get("terms", {}).get(member), str) or not record["terms"][member]:
                report.error(f"{record_path}: terms.{member} missing or empty")
        for date_member in (record.get("retrieved"), record.get("terms", {}).get("checked")):
            if isinstance(date_member, str) and not DATE.fullmatch(date_member):
                report.error(f"{record_path}: \"{date_member}\" is not a date YYYY-MM-DD")
        for publication in record.get("publications", []):
            if not isinstance(publication, dict) or not isinstance(publication.get("citation"), str):
                report.error(f"{record_path}: a publication has no citation")
        if record.get("name") != name:
            report.error(f"{record_path}: name \"{record.get('name')}\" differs from the index, \"{name}\"")
        if record.get("file") != file_name:
            report.error(f"{record_path}: file \"{record.get('file')}\" differs from the index, \"{file_name}\"")
        actual = hashlib.sha256(content).hexdigest()
        if str(record.get("sha256", "")).lower() != actual:
            report.error(f"{record_path}: the SHA-256 of {file_name} is {actual}; the record states {record.get('sha256')}")
        try:
            data = json.loads(content.decode("utf-8"))
        except (UnicodeDecodeError, ValueError) as error:
            report.error(f"{file_path}: {error}")
            continue
        if str(data.get("name")) != record.get("bse_name"):
            report.error(f"{file_path}: name \"{data.get('name')}\" differs from bse_name of the record")
        if str(data.get("version")) != record.get("bse_version"):
            report.error(f"{file_path}: version \"{data.get('version')}\" differs from bse_version of the record")
        check_entries(name, data, report, verbose)
    print(f"{len(index)} basis sets checked in {directory}")
    return report


def main() -> int:
    arguments = sys.argv[1:]
    verbose = "--verbose" in arguments
    arguments = [argument for argument in arguments if argument != "--verbose"]
    if len(arguments) > 1:
        print("usage: check-basis-data.py [--verbose] [data-directory]", file=sys.stderr)
        return 2
    directory = Path(arguments[0]) if arguments else DEFAULT_DIRECTORY
    report = check_directory(directory, verbose)
    if report.errors:
        print(f"{len(report.errors)} errors", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
