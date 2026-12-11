#!/usr/bin/env python3
"""Regenerate the self reference of a case for one scalar type.

The case is run as run-regression runs it (or an existing output is taken with
--from-output). The output, without its run record, becomes
<milestone>/<case>/self-reference.<tag>.json, written in the form of the MahoQC
writer; its side-car files are copied, after their checksums are verified,
into <milestone>/<case>/self-reference.<tag>/. The tool then reports, for every
compared quantity, the largest absolute and relative change from the previous
self reference. That report belongs in the commit that contains the new file
(docs/design/regression-harness.md, "Updating references").

The new reference is refused, and nothing is written, when the output is not a
successful run of the requested scalar type, lacks a compared quantity, or
echoes an input other than the case input for that scalar type (the case
input after the scalar-type substitution, completed as the MahoQC reader
echoes it). It is also refused when the source revision of the output does
not identify a commit (`unknown`, or ending in `-modified`), unless
--allow-dirty is given for a local experiment; check-regression-files and
run-regression report such a reference.

The new JSON file and the new side-car directory are first written to
temporaries in the case directory. The old side-car directory is then moved
aside, the new one moved in, and the JSON file replaced last; if a step fails,
the old directory is restored and the old JSON file is left in place.

A scalar type listed in expected_errors of the comparison specification has
no self reference (docs/design/regression-harness.md, "Expected errors"). For
such a type the tool runs the case (or takes --from-output) and checks the
output as run-regression does: an error document of the expected kind and
location whose message contains every expected fragment. With --from-output
there is no exit status to check, so the agreement of exit status and status
is not checked, as for a success type. It writes nothing in either case. It
reports an unexpected success or a different error and exits with 1; the
expectation is changed only by editing comparison.json. A stored
self-reference.<tag>.json or self-reference.<tag>/ for such a type is
reported and left in place.

Exit status: 0 when the reference was written, or, for a type with an
expected error, when the run gave that error; 1 otherwise; 2 for a usage
error.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from mahoqc_regression import exact  # noqa: E402
from mahoqc_regression.compare import change_report, compare_with_expected_error  # noqa: E402
from mahoqc_regression.documents import (DocumentError, case_name_problem, printable,  # noqa: E402
                                         revision_problem, self_reference_problems)
from mahoqc_regression.jsontext import JsonError, dump_bytes, load_file  # noqa: E402
from mahoqc_regression.quantities import output_side_car_directory, side_car_descriptions  # noqa: E402
from mahoqc_regression.tree import Tree, check_output, expected_echo, run_case  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def install(reference: dict, descriptions: list, output_files: Path, reference_path: Path,
            files_directory: Path, case_directory: Path) -> None:
    """Writes the self reference and its side-car directory. Raises OSError.

    Everything new is written to temporaries first: the side-car files, each
    verified against its checksum, to a staging directory, and the JSON file
    to a temporary file. Then the old side-car directory is moved aside, the
    staging directory moved in, and the JSON file replaced last. On a failure
    the old side-car directory is moved back, so the old JSON file and the old
    side-car files stay together; the temporaries are removed.
    """
    staging = Path(tempfile.mkdtemp(prefix=f".{files_directory.name}.new.", dir=case_directory))
    temporary: str | None = None
    backup: Path | None = None
    moved_in = False
    try:
        for path, description in descriptions:
            source_file = Path(output_files) / description["file"]
            data = source_file.read_bytes()
            if hashlib.sha256(data).hexdigest() != description["sha256"]:
                raise OSError(f"{path}: the SHA-256 of {source_file} does not match its description")
            (staging / description["file"]).write_bytes(data)
        handle, temporary = tempfile.mkstemp(prefix=f".{reference_path.name}.", dir=case_directory)
        with os.fdopen(handle, "wb") as stream:
            stream.write(dump_bytes(reference))
        if files_directory.exists():
            backup = Path(tempfile.mkdtemp(prefix=f".{files_directory.name}.old.", dir=case_directory))
            backup.rmdir()
            os.rename(files_directory, backup)
        if descriptions:
            os.rename(staging, files_directory)
            moved_in = True
        os.replace(temporary, reference_path)
        temporary = None
    except BaseException:
        if moved_in:
            shutil.rmtree(files_directory, ignore_errors=True)
        if backup is not None and backup.exists() and not files_directory.exists():
            os.rename(backup, files_directory)
            backup = None
        raise
    finally:
        if temporary is not None and os.path.exists(temporary):
            os.unlink(temporary)
        if staging.exists():
            shutil.rmtree(staging, ignore_errors=True)
        if backup is not None and backup.exists():
            shutil.rmtree(backup, ignore_errors=True)


def check_expected_error(case, tag: str, output: object, problems: list[str], as_json: bool = False) -> int:
    """The outcome for a scalar type with an expected error: nothing is written.

    `problems` are those of the run (check_output: an unexpected success, the
    exit status, the scalar type, the thread record). Exit status 0 when the
    output is the expected error and no self reference is stored for the
    type, 1 otherwise. With `as_json`, the outcome is one JSON document.
    """
    expected = case.comparison.expected_errors[tag]
    for path in case.stored_self_reference_entries(tag):
        problems = problems + [f"{path}: the comparison specification expects an error document for {tag}; no "
                               f"self reference is stored for an expected error, and this "
                               f"{'directory' if path.is_dir() else 'file'} is left for removal by hand"]
    report = None
    if output is not None and not any(problem.startswith("unexpected success") for problem in problems):
        report = compare_with_expected_error(output, expected)
    passed = not problems and report is not None and report.passed
    if as_json:
        print(json.dumps({"case": case.name, "scalar_type": tag, "expected_error": True, "written": False,
                          "passed": passed, "problems": [printable(problem) for problem in problems],
                          "comparison": report.as_json() if report is not None else None}, indent=2))
        return 0 if passed else 1
    if report is not None:
        print("\n".join(report.lines()))
    for problem in problems:
        print(printable(f"REFUSED {problem}"))
    if not passed:
        print(f"update-reference: case {case.name}, scalar type {tag}: the run did not give the expected error "
              f"({expected.describe()}); nothing was written, and the expectation in comparison.json is changed "
              f"only by editing it")
        return 1
    print(f"update-reference: case {case.name}, scalar type {tag}: the run gave the expected error "
          f"({expected.describe()}); no self reference is stored for an expected error, nothing was written")
    return 0


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="update-reference",
        description="Regenerate a self reference and report, per quantity, how much it changed.",
        epilog="Exit status: 0 written, 1 refused or failed, 2 usage error.")
    parser.add_argument("--case", required=True, help="the case name")
    parser.add_argument("--scalar-type", required=True, metavar="TAG",
                        help="binary32, binary64, binary128, or mpfr-<bits>")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--program", type=Path, help="the executable to run")
    source.add_argument("--bin-dir", type=Path, help="directory holding the executable the case names")
    source.add_argument("--from-output", type=Path, metavar="FILE",
                        help="take an existing output document instead of running the case")
    parser.add_argument("--output-files", type=Path, metavar="DIR",
                        help="with --from-output: directory of its side-car files (default: the directory "
                             "of the output joined with its echoed output.directory)")
    parser.add_argument("--work-dir", type=Path, help="scratch directory for the run (default: a new temporary one)")
    parser.add_argument("--timeout", type=float, default=None, help="seconds the run may take")
    parser.add_argument("--regression-dir", type=Path, default=ROOT / "regressions",
                        help="the regression directory (default: regressions/ of this repository)")
    parser.add_argument("--json", action="store_true", help="write the change report as one JSON document")
    parser.add_argument("--allow-dirty", action="store_true",
                        help="write the reference even when its source revision does not identify a commit "
                             "(unknown or -modified); for local experiments only, such a reference is not "
                             "committed")
    options = parser.parse_args(arguments)
    if options.output_files and not options.from_output:
        parser.error("--output-files is given only with --from-output")
    if case_name_problem(options.case) is not None:
        parser.error(f"--case: {case_name_problem(options.case)}")

    tree = Tree(options.regression_dir)
    try:
        case = tree.load_case(options.case)
        scalar_type = exact.parse_scalar_tag(options.scalar_type)
    except (DocumentError, ValueError) as error:
        print(printable(f"update-reference: {error}"), file=sys.stderr)
        return 1
    tag = scalar_type.tag
    if tag not in case.comparison.scalar_tags:
        print(f"update-reference: the comparison specification of {case.name} does not list {tag}", file=sys.stderr)
        return 1
    expected = case.comparison.expected_errors.get(tag)

    if options.from_output:
        try:
            output = load_file(options.from_output)
        except JsonError as error:
            print(printable(f"update-reference: {error}"), file=sys.stderr)
            return 1
        output_files = options.output_files or output_side_car_directory(output, options.from_output)
        problems = check_output(output, scalar_type, None, expected)
    else:
        program = options.program or Path(options.bin_dir) / case.comparison.program
        work = options.work_dir or Path(tempfile.mkdtemp(prefix="mahoqc-update-reference-"))
        run = run_case(tree, case, scalar_type, program, work, options.timeout, expected)
        output, problems = run.document, list(run.problems)
        output_files = run.side_car_directory if output is not None else None
        if problems and run.stderr.strip():
            problems.append("standard error of the program:\n" + run.stderr.rstrip())

    if expected is not None:
        return check_expected_error(case, tag, output, problems, options.json)

    if not problems:
        reference = {key: value for key, value in output.items() if key != "run"}
        try:
            expected = expected_echo(case, scalar_type, output=reference)
        except DocumentError as error:
            expected = None
            problems += error.problems
        problems += self_reference_problems(reference, tag, "new self reference", case.comparison, output_files,
                                            expected_input=expected, require_commit=False)
        dirty = revision_problem(reference, "new self reference")
        if dirty is not None and not options.allow_dirty:
            problems.append(dirty + " (give --allow-dirty to write it for a local experiment)")
    if problems:
        for problem in problems:
            print(printable(f"REFUSED {problem}"))
        print("update-reference: the self reference was not written")
        return 1

    reference_path = case.self_reference_path(tag)
    files_directory = case.self_reference_files(tag)
    old = None
    if reference_path.is_file():
        try:
            old = load_file(reference_path)
        except JsonError as error:
            print(printable(f"NOTE    the previous self reference cannot be read and is not compared: {error}"))
    changes = change_report(reference, output_files, old, files_directory, case.comparison)

    descriptions = side_car_descriptions(reference.get("results"), "results")
    try:
        install(reference, descriptions, output_files, reference_path, files_directory, case.directory)
    except OSError as error:
        print(printable(f"update-reference: {error}"), file=sys.stderr)
        print("update-reference: the self reference was not written; the previous one is unchanged")
        return 1

    provenance = reference.get("provenance", {})
    revision = provenance.get("source_revision")
    if options.json:
        print(json.dumps({
            "case": case.name,
            "scalar_type": tag,
            "file": str(reference_path),
            "source_revision": revision,
            "constants_set": provenance.get("constants_set"),
            "side_car_files": len(descriptions),
            "quantities": [result.as_json() for result in changes],
        }, indent=2))
    else:
        print(f"update-reference: case {case.name}, scalar type {tag}")
        print(f"source revision {revision}, constants set {provenance.get('constants_set')}")
        for result in changes:
            label = "NOT COMPARABLE" if result.status == "fail" else result.status.upper()
            if result.max_absolute is None:
                print(printable(f"{label:<14} {result.path}: {result.message}"))
            else:
                print(printable(f"{label:<14} {result.path}: largest absolute change {result.absolute_text()}, "
                                f"largest relative change {result.relative_text()}"))
        print(f"wrote {reference_path} and {len(descriptions)} side-car file(s)")
    if revision_problem(reference, "new self reference") is not None:
        print(printable(f"WARNING the source revision {revision} does not identify a commit (written with "
                        f"--allow-dirty); check-regression-files and run-regression report this reference"),
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
