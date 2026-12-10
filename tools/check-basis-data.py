#!/usr/bin/env python3
"""Check a basis-set data directory and its provenance records (version 2).

The data tests of docs/verification/basis.md, "Data files", for a data
directory in the layout of docs/design/basis.md, "Data directory" (by default
modules/basis/data/bse/):

  - the directory: README.md, BSE-LICENSE.txt, and index.json are present,
    and every other entry is one of the three files <stem>.json,
    <stem>.references.json, <stem>.provenance.json of an indexed basis set,
    so that no unrecorded file is installed;
  - the index: an object whose keys are in lower case and in increasing byte
    order, whose file names are distinct, each the stem rule of
    docs/design/basis.md, "Names and files", applied to its key, followed by
    .json; within the size limit of the run-time reader (1 MiB);
  - every record against version 2 of docs/design/basis.md, "Provenance
    record": every member present and no other member; name and file equal
    to the index entry; bse equal to the members of the data file; the
    SHA-256 of the data file and of the reference file; terms.license_sha256
    equal to the SHA-256 of BSE-LICENSE.txt; doi and doi_verified_on present
    together; retrieval.method bse_api with a url that the URL policy of
    tools/import-basis-set.py accepts and obtained null, or file with url
    null and a nonempty obtained; within the size limit (1 MiB);
  - every data file: within the size limit (64 MiB), and the structure,
    exponents, columns, function types, and angular momenta as in step 4 of
    the import procedure (the checks of tools/import-basis-set.py); the
    reference file is a JSON array that holds every reference key the data
    file cites;
  - the condition number of the normalization sum of GBS-EQ-007 of every
    shell, sum |D_g D_g'| rho^(l+3/2) / sum D_g D_g' rho^(l+3/2), computed
    with mpmath at 50 digits and reported (docs/design/basis.md,
    "Precision"); without mpmath the condition numbers are not reported.

This program is independent of the C++ reader: it does not call MahoQC.

Usage: python3 tools/check-basis-data.py [--verbose] [data-directory]

Exit status 0 when every check holds and 1 otherwise.
"""

from __future__ import annotations

import hashlib
import importlib.util
import re
import sys
from pathlib import Path

try:
    import mpmath
except ImportError:  # The condition numbers need mpmath; the other checks do not.
    mpmath = None

REPOSITORY = Path(__file__).resolve().parents[1]
DEFAULT_DIRECTORY = REPOSITORY / "modules" / "basis" / "data" / "bse"
DATE = re.compile(r"[0-9]{4}-[0-9]{2}-[0-9]{2}")
HEX64 = re.compile(r"[0-9a-f]{64}")
COMMIT = re.compile(r"[0-9a-f]{40}")


def load_import_tool():
    """tools/import-basis-set.py as a module, for its URL policy, name rules, and checks."""
    path = Path(__file__).resolve().parent / "import-basis-set.py"
    spec = importlib.util.spec_from_file_location("mahoqc_import_basis_set", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


TOOL = load_import_tool()

RECORD_MEMBERS = ("schema", "name", "file", "sha256", "bse", "retrieval", "references", "format",
                  "publications", "terms")
BSE_MEMBERS = ("name", "version", "revision_date", "revision_description", "role", "elements", "ecp_elements")
RETRIEVAL_MEMBERS = ("method", "url", "obtained", "date", "by", "tool", "tool_revision")
REFERENCES_MEMBERS = ("file", "sha256", "url")
FORMAT_MEMBERS = ("schema_type", "schema_version", "specification", "specification_revision")
TERMS_MEMBERS = ("license_file", "license_sha256", "statement", "source", "checked", "checked_by")
PUBLICATION_MEMBERS = {
    "basis_set_exchange": ({"key", "role", "citation"}, set()),
    "basis_set": ({"key", "role", "elements", "description", "citation"}, set()),
}


class Report:
    def __init__(self) -> None:
        self.errors: list[str] = []

    def error(self, message: str) -> None:
        self.errors.append(message)
        print(f"error: {message}", file=sys.stderr)


def members_problems(value, expected: tuple[str, ...] | set[str], where: str, optional: set[str] = frozenset()):
    if not isinstance(value, dict):
        return [f"{where} is not an object"]
    problems = [f"{where}: member \"{m}\" is missing" for m in expected if m not in value]
    problems += [f"{where}: member \"{m}\" is not allowed" for m in value
                 if m not in expected and m not in optional]
    return problems


def nonempty_string(value) -> bool:
    return isinstance(value, str) and bool(value.strip())


def condition_number(l: int, exponents: list[str], coefficients: list[str]):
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


def report_conditions(name: str, data: dict, verbose: bool) -> None:
    shells = 0
    largest = None
    for key, element in data["elements"].items():
        for index, entry in enumerate(element.get("electron_shells", []) or []):
            for column_index, column in enumerate(entry["coefficients"]):
                momenta = entry["angular_momentum"]
                l = momenta[0] if len(momenta) == 1 else momenta[column_index]
                kept = [(e, d) for e, d in zip(entry["exponents"], column) if not TOOL.is_zero(d)]
                shells += 1
                if mpmath is None:
                    continue
                kappa = condition_number(l, [e for e, _ in kept], [d for _, d in kept])
                at = f"elements.{key}.electron_shells[{index}], column {column_index}"
                if largest is None or kappa > largest[0]:
                    largest = (kappa, at)
                if verbose:
                    print(f"{name}: {at}: l = {l}, condition number {mpmath.nstr(kappa, 6)}")
    if largest is not None:
        print(f"{name}: {shells} shells; largest condition number of the normalization sum "
              f"{mpmath.nstr(largest[0], 6)} at {largest[1]}")
    else:
        print(f"{name}: {shells} shells" + ("" if mpmath else " (mpmath not available: no condition numbers)"))


def check_publication(publication, at: str, report: Report) -> None:
    if not isinstance(publication, dict):
        report.error(f"{at} is not an object")
        return
    role = publication.get("role")
    if role not in PUBLICATION_MEMBERS:
        report.error(f"{at}: role {role!r} is not basis_set_exchange or basis_set")
        return
    required, _ = PUBLICATION_MEMBERS[role]
    for problem in members_problems(publication, required, at, {"doi", "doi_verified_on"}):
        report.error(problem)
    if ("doi" in publication) != ("doi_verified_on" in publication):
        report.error(f"{at}: doi and doi_verified_on must be present together")
    if "doi_verified_on" in publication and not (isinstance(publication["doi_verified_on"], str)
                                                 and DATE.fullmatch(publication["doi_verified_on"])):
        report.error(f"{at}: doi_verified_on is not a date YYYY-MM-DD")
    if "doi" in publication and not nonempty_string(publication["doi"]):
        report.error(f"{at}: doi is not a nonempty string")
    for member in ("key", "citation"):
        if member in publication and not nonempty_string(publication[member]):
            report.error(f"{at}: {member} is not a nonempty string")
    if role == "basis_set" and "elements" in publication and not (
            isinstance(publication["elements"], list) and all(isinstance(e, str) for e in publication["elements"])):
        report.error(f"{at}: elements is not a list of strings")


def check_record(record_path: Path, record, name: str, file: str, data_bytes: bytes, data: dict,
                 references_bytes: bytes | None, license_sha256: str | None, report: Report) -> None:
    for problem in members_problems(record, RECORD_MEMBERS, str(record_path)):
        report.error(problem)
    if not isinstance(record, dict):
        return
    if record.get("schema") != {"name": "mahoqc-basis-provenance", "version": 2}:
        report.error(f"{record_path}: schema is not mahoqc-basis-provenance, version 2")
    if record.get("name") != name:
        report.error(f"{record_path}: name {record.get('name')!r} differs from the index, {name!r}")
    if record.get("file") != file:
        report.error(f"{record_path}: file {record.get('file')!r} differs from the index, {file!r}")
    actual = hashlib.sha256(data_bytes).hexdigest()
    recorded = record.get("sha256")
    if not (isinstance(recorded, str) and HEX64.fullmatch(recorded)):
        report.error(f"{record_path}: sha256 is not 64 lower-case hexadecimal digits")
    elif recorded != actual:
        report.error(f"{record_path}: the SHA-256 of {file} is {actual}; the record states {recorded}")
    # bse: the members of the data file.
    bse = record.get("bse")
    for problem in members_problems(bse, BSE_MEMBERS, f"{record_path}: bse"):
        report.error(problem)
    if isinstance(bse, dict) and isinstance(data, dict):
        elements = data.get("elements") if isinstance(data.get("elements"), dict) else {}
        expected = {member: data.get(member) for member in ("name", "version", "revision_date",
                                                           "revision_description", "role")}
        expected["elements"] = sorted(elements, key=lambda k: int(k) if k.isdigit() else -1)
        expected["ecp_elements"] = [k for k in expected["elements"] if isinstance(elements[k], dict) and (
            "ecp_potentials" in elements[k] or "ecp_electrons" in elements[k])]
        for member, value in expected.items():
            if bse.get(member) != value:
                report.error(f"{record_path}: bse.{member} {bse.get(member)!r} differs from the data file, {value!r}")
    # retrieval.
    retrieval = record.get("retrieval")
    for problem in members_problems(retrieval, RETRIEVAL_MEMBERS, f"{record_path}: retrieval"):
        report.error(problem)
    references = record.get("references")
    for problem in members_problems(references, REFERENCES_MEMBERS, f"{record_path}: references"):
        report.error(problem)
    if isinstance(retrieval, dict) and isinstance(references, dict):
        method = retrieval.get("method")
        if method == "bse_api":
            for url, prefix, at in ((retrieval.get("url"), "/api/basis/", "retrieval.url"),
                                    (references.get("url"), "/api/references/", "references.url")):
                try:
                    TOOL.url_policy(url if isinstance(url, str) else "")
                    if not url.split("www.basissetexchange.org", 1)[1].startswith(prefix):
                        raise TOOL.ImportFailure(f"the path does not begin with {prefix}")
                except TOOL.ImportFailure as error:
                    report.error(f"{record_path}: {at} is not accepted: {error}")
            if retrieval.get("obtained") is not None:
                report.error(f"{record_path}: retrieval.obtained must be null for bse_api")
        elif method == "file":
            if retrieval.get("url") is not None or references.get("url") is not None:
                report.error(f"{record_path}: retrieval.url and references.url must be null for file")
            if not nonempty_string(retrieval.get("obtained")):
                report.error(f"{record_path}: retrieval.obtained must be a nonempty statement for file")
        else:
            report.error(f"{record_path}: retrieval.method {method!r} is not bse_api or file")
        if not (isinstance(retrieval.get("date"), str) and DATE.fullmatch(retrieval["date"])):
            report.error(f"{record_path}: retrieval.date is not a date YYYY-MM-DD")
        if not nonempty_string(retrieval.get("by")):
            report.error(f"{record_path}: retrieval.by is empty")
        if retrieval.get("tool") != "tools/import-basis-set.py":
            report.error(f"{record_path}: retrieval.tool is not tools/import-basis-set.py")
        if not (isinstance(retrieval.get("tool_revision"), str) and COMMIT.fullmatch(retrieval["tool_revision"])):
            report.error(f"{record_path}: retrieval.tool_revision is not a commit")
    # references: the reference file.
    if isinstance(references, dict):
        expected_file = file[: -len(".json")] + ".references.json"
        if references.get("file") != expected_file:
            report.error(f"{record_path}: references.file is not {expected_file}")
        if references_bytes is not None and references.get("sha256") != hashlib.sha256(references_bytes).hexdigest():
            report.error(f"{record_path}: the SHA-256 of {expected_file} is "
                         f"{hashlib.sha256(references_bytes).hexdigest()}; the record states {references.get('sha256')}")
    # format.
    form = record.get("format")
    for problem in members_problems(form, FORMAT_MEMBERS, f"{record_path}: format"):
        report.error(problem)
    if isinstance(form, dict) and isinstance(data, dict):
        schema = data.get("molssi_bse_schema") if isinstance(data.get("molssi_bse_schema"), dict) else {}
        for member in ("schema_type", "schema_version"):
            if form.get(member) != schema.get(member):
                report.error(f"{record_path}: format.{member} differs from the data file")
        if not nonempty_string(form.get("specification")) or not nonempty_string(form.get("specification_revision")):
            report.error(f"{record_path}: format.specification and specification_revision must be nonempty")
    # publications.
    publications = record.get("publications")
    if not isinstance(publications, list) or not publications:
        report.error(f"{record_path}: publications is not a nonempty list")
    else:
        if not isinstance(publications[0], dict) or publications[0].get("role") != "basis_set_exchange":
            report.error(f"{record_path}: the first publication is not that of the Basis Set Exchange")
        for index, publication in enumerate(publications):
            check_publication(publication, f"{record_path}: publications[{index}]", report)
    # terms.
    terms = record.get("terms")
    for problem in members_problems(terms, TERMS_MEMBERS, f"{record_path}: terms"):
        report.error(problem)
    if isinstance(terms, dict):
        for member in TERMS_MEMBERS:
            if member in terms and not nonempty_string(terms[member]):
                report.error(f"{record_path}: terms.{member} is empty")
        if terms.get("license_file") != "BSE-LICENSE.txt":
            report.error(f"{record_path}: terms.license_file is not BSE-LICENSE.txt")
        if license_sha256 is not None and terms.get("license_sha256") != license_sha256:
            report.error(f"{record_path}: terms.license_sha256 differs from the SHA-256 of BSE-LICENSE.txt, "
                         f"{license_sha256}")
        if not (isinstance(terms.get("checked"), str) and DATE.fullmatch(terms["checked"])):
            report.error(f"{record_path}: terms.checked is not a date YYYY-MM-DD")


def read_limited(path: Path, limit: int, report: Report) -> bytes | None:
    if not path.is_file():
        report.error(f"{path} does not exist or is not a regular file")
        return None
    size = path.stat().st_size
    if size > limit:
        report.error(f"{path} is larger than {limit} bytes, the limit for this file")
        return None
    return path.read_bytes()


def parse(data: bytes, path: Path, report: Report):
    try:
        return TOOL.parse_json(data, str(path))
    except TOOL.ImportFailure as error:
        report.error(str(error))
        return None


def check_directory(directory: Path, verbose: bool) -> Report:
    report = Report()
    if not directory.is_dir():
        report.error(f"{directory} is not a directory")
        return report
    for required in ("README.md", "BSE-LICENSE.txt", "index.json"):
        if not (directory / required).is_file():
            report.error(f"{directory / required} is missing")
    license_path = directory / "BSE-LICENSE.txt"
    license_sha256 = hashlib.sha256(license_path.read_bytes()).hexdigest() if license_path.is_file() else None
    index_bytes = read_limited(directory / "index.json", TOOL.INDEX_LIMIT, report)
    index = parse(index_bytes, directory / "index.json", report) if index_bytes is not None else None
    if index is None:
        return report
    if not isinstance(index, dict):
        report.error(f"{directory / 'index.json'} is not an object")
        return report
    keys = list(index)
    if keys != sorted(keys, key=lambda k: k.encode("utf-8")):
        report.error("index.json: the keys are not in increasing byte order")
    files = [value for value in index.values()]
    if len(set(map(str, files))) != len(files):
        report.error("index.json: a file name occurs more than once")
    allowed = {"README.md", "BSE-LICENSE.txt", "index.json"}
    for name, file in index.items():
        if name != TOOL.mahoqc_name(name) or not name:
            report.error(f"index.json: {name!r} is not in lower case")
        try:
            expected = TOOL.stem_of(name) + ".json"
        except TOOL.ImportFailure as error:
            report.error(f"index.json: {error}")
            continue
        if file != expected:
            report.error(f"index.json: the file of {name!r} is {file!r}, not {expected!r} (the stem rule)")
            continue
        stem = file[: -len(".json")]
        allowed.update({file, f"{stem}.references.json", f"{stem}.provenance.json"})
        data_path = directory / file
        record_path = directory / f"{stem}.provenance.json"
        references_path = directory / f"{stem}.references.json"
        data_bytes = read_limited(data_path, TOOL.DATA_LIMIT, report)
        record_bytes = read_limited(record_path, TOOL.RECORD_LIMIT, report)
        references_bytes = read_limited(references_path, TOOL.DATA_LIMIT, report)
        if data_bytes is None or record_bytes is None:
            continue
        record = parse(record_bytes, record_path, report)
        data = parse(data_bytes, data_path, report)
        if record is None:
            continue
        check_record(record_path, record, name, file, data_bytes, data if isinstance(data, dict) else {},
                     references_bytes, license_sha256, report)
        if not isinstance(data, dict):
            continue
        bse = record.get("bse") if isinstance(record.get("bse"), dict) else {}
        if name != TOOL.mahoqc_name(str(data.get("name"))):
            report.error(f"index.json: {name!r} is not the name of {file}, {data.get('name')!r}, in lower case")
        try:
            cited, _ = TOOL.verify_data(data, str(data.get("name")), str(bse.get("version")),
                                        normalization_sums=False)
        except TOOL.ImportFailure as error:
            report.error(f"{data_path}: {error}")
            continue
        if references_bytes is not None:
            references = parse(references_bytes, references_path, report)
            if references is not None:
                try:
                    present = [key for key, _, _, _ in TOOL.reference_entries(references)]
                    missing = [key for key in cited if key not in present]
                    if missing:
                        report.error(f"{references_path}: the reference keys {', '.join(missing)} are missing")
                except TOOL.ImportFailure as error:
                    report.error(f"{references_path}: {error}")
        report_conditions(name, data, verbose)
    for entry in sorted(directory.iterdir()):
        if entry.name not in allowed or not entry.is_file() or entry.is_symlink():
            report.error(f"{entry}: not a file of the data directory (README.md, BSE-LICENSE.txt, index.json, "
                         f"or a file of an indexed basis set)")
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
