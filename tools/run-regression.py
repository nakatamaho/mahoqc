#!/usr/bin/env python3
"""Run regression cases and compare their outputs with their references.

A case is run for a scalar type by writing its input, with numerics.scalar_type
and numerics.precision_bits replaced and nothing else changed, into a scratch
copy of the regression tree, and running the program the comparison
specification names, with one back-end thread. The output is then compared
with the self reference of the same scalar type and with the external
reference, and the two results are reported separately. Every scalar type a
case lists has a self reference; a run without one fails, and an external
reference never stands in for it. A binary64 run is also measured against every
higher-precision self reference of the case; that measures its rounding error
and is reported as such. A run of a case labelled fast that takes longer than
10 seconds is reported with a warning.

A scalar type listed in expected_errors of the comparison specification has
no self reference: its run must write an error document whose kind and
location equal the expected ones and whose message contains every expected
fragment. A success document is reported as an unexpected success, and a
different error with the expected and the obtained kind, location, and
message; both fail the run (docs/design/regression-harness.md, "Expected
errors"). The error record must have exactly the members kind, message, and
location. A self-reference.<tag>.json or self-reference.<tag>/ of such a type
fails the run before the program is run.

Modes:

  --milestone M      the cases of milestone M and of all earlier milestones,
                     for every scalar type each case lists and the build enables;
                     M is the short name (M0) or the directory name (M000000);
                     for a milestone of the gausslet line (G4 or G000004) all
                     cases of the M milestones are earlier, and for an M
                     milestone no case of the gausslet line is
  --case C --scalar-type T
                     one case for one scalar type: one CTest test
  --list             the tests to register, one per line, tab-separated:
                     "test", case, scalar type, milestone, speed, program,
                     outcome ("success" or "expected-error");
                     or "invalid", case, milestone, message for a case that
                     cannot be loaded (registered as a failing test); the
                     milestone is its short name (M0)

The cases of a milestone are the case directories of its milestone directory
(M000000 for M0). The case name of --case must be a case name
(<method>-<molecule>-<variant>) naming a case directory in one milestone
directory.

The program is --program PATH, or <bin-dir>/<program> with --bin-dir DIR.

Exit status: 0 when every run passes, 1 otherwise, 2 for a usage error.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from mahoqc_regression import exact  # noqa: E402
from mahoqc_regression.compare import (compare_with_expected_error, compare_with_external_reference,  # noqa: E402
                                       compare_with_self_reference)
from mahoqc_regression.documents import DocumentError, case_name_problem, milestone_number, printable  # noqa: E402
from mahoqc_regression.jsontext import JsonError, load_file  # noqa: E402
from mahoqc_regression import cc_gradient_checks  # noqa: E402
from mahoqc_regression.cc_checks import check_cc  # noqa: E402
from mahoqc_regression.mp2_checks import check_mp2  # noqa: E402
from mahoqc_regression.mp2_gradient_checks import check_files  # noqa: E402
from mahoqc_regression.ci_checks import check_ci  # noqa: E402
from mahoqc_regression.symmetry_checks import check_symmetry  # noqa: E402
from mahoqc_regression.tree import (EXTENDED_SCF_PROGRAMS, FAST_CASE_SECONDS, GAUSSLET_PROGRAMS, MP2_PROGRAMS, Tree, case_external_problems,  # noqa: E402
                                   reference_revision_problems, run_case)

ROOT = Path(__file__).resolve().parent.parent
TYPE_NAMES = ("binary32", "binary64", "binary128", "mpfr")


def run_one(tree: Tree, name: str, tag: str, milestone: str, options: argparse.Namespace,
            work_directory: Path) -> bool:
    """Runs one case for one scalar type and prints its report."""
    print(f"== case {name}, scalar type {tag}, milestone {milestone}")
    try:
        case = tree.load_case(name)
        scalar_type = exact.parse_scalar_tag(tag)
    except (DocumentError, ValueError) as error:
        print(printable(f"FAIL  {error}"))
        print("== case result: FAIL")
        return False
    problems = []
    expected = case.comparison.expected_errors.get(tag)
    if tag not in case.comparison.scalar_tags:
        problems.append(f"the comparison specification of {name} does not list the scalar type {tag}")
    elif expected is not None:
        for path in case.stored_self_reference_entries(tag):
            problems.append(f"{name} expects an error document for {tag} but has {path.name}"
                            f"{'/' if path.is_dir() else ''}; no self reference is stored for an expected error")
    elif not case.self_reference_path(tag).is_file():
        problems.append(f"{name} lists {tag} but has no self reference self-reference.{tag}.json; every "
                        f"listed scalar type has one, and an external reference does not replace it")
    else:
        # The self references this run compares with: its own type and, for
        # binary64, every listed type of higher precision.
        used = [tag] + ([other for other in case.comparison.success_tags if other != tag and
                         exact.parse_scalar_tag(other).precision_bits > scalar_type.precision_bits]
                        if tag == "binary64" else [])
        if case.comparison.program in (*EXTENDED_SCF_PROGRAMS, *GAUSSLET_PROGRAMS):
            # Validate stored echoes and side-cars as well as revisions. Live
            # runs independently expand the case for their requested type.
            problems += tree.check_one(name)
        else:
            problems += reference_revision_problems(case, used)
    problems += case_external_problems(case)
    if problems:
        for problem in problems:
            print(printable(f"FAIL  {problem}"))
        print("== case result: FAIL")
        return False
    program = options.program if options.program else Path(options.bin_dir) / case.comparison.program
    result = run_case(tree, case, scalar_type, program, work_directory, options.timeout, expected)
    seconds = f", {result.seconds:.1f} s" if result.seconds is not None else ""
    print(f"run: {program}, exit status {result.returncode}{seconds}, output {result.output_path}")
    if case.comparison.speed == "fast" and result.seconds is not None and result.seconds > FAST_CASE_SECONDS:
        print(f"WARNING the case is labelled fast but the run took {result.seconds:.1f} s, more than "
              f"{FAST_CASE_SECONDS} s; label it slow in comparison.json")
    if result.problems:
        for problem in result.problems:
            print(printable(f"FAIL  {problem}"))
        if result.stderr.strip():
            print("standard error of the program:")
            print(result.stderr.rstrip())
        print("== case result: FAIL")
        return False

    if expected is not None:
        # No self reference, no external comparison, and no rounding-error
        # measurement for an expected error.
        report = compare_with_expected_error(result.document, expected)
        print("\n".join(report.lines()))
        if not report.passed and result.stderr.strip():
            print("standard error of the program:")
            print(result.stderr.rstrip())
        print(f"== case result: {'PASS' if report.passed else 'FAIL'}")
        return report.passed

    passed = True
    reference_path = case.self_reference_path(tag)
    try:
        reference = load_file(reference_path)
    except JsonError as error:
        print(printable(f"FAIL  {error}"))
        print("== case result: FAIL")
        return False
    if case.comparison.program == 'mahoqc-ci':
        try:
            check_ci(case, result, reference, program)
        except DocumentError as error:
            print(printable(f'FAIL  {error}'))
            passed = False
    if case.comparison.program in ("mahoqc-cc", "mahoqc-cc-gradient"):
        try:
            check_cc(case, result, reference)
            if case.comparison.program == "mahoqc-cc-gradient":
                cc_gradient_checks.check_files(result, reference, case.self_reference_files(tag))
        except DocumentError as error:
            print(printable(f"FAIL  {error}"))
            passed = False
    if case.comparison.program in MP2_PROGRAMS:
        try:
            check_mp2(case, result, reference)
            if case.comparison.program == "mahoqc-mp2-gradient":
                check_files(result, reference, case.self_reference_files(tag))
        except DocumentError as error:
            print(printable(f"FAIL  {error}"))
            passed = False
    if (case.comparison.program in MP2_PROGRAMS or
            (milestone == "M4" and case.comparison.program in ("mahoqc-scf", "mahoqc-symmetry"))):
        try:
            check_symmetry(case, scalar_type, result.document, reference)
        except DocumentError as error:
            print(printable(f"FAIL  {error}"))
            passed = False
    report = compare_with_self_reference(result.document, result.side_car_directory, reference,
                                         case.self_reference_files(tag), case.comparison,
                                         str(reference_path.relative_to(tree.root)))
    print("\n".join(report.lines()))
    passed = passed and report.passed
    if case.external is not None:
        report = compare_with_external_reference(result.document, result.side_car_directory, case.external,
                                                 case.comparison, "external-reference.json")
        print("\n".join(report.lines()))
        passed = passed and report.passed
    if tag == "binary64":
        for other in case.comparison.success_tags:
            if other == tag or exact.parse_scalar_tag(other).precision_bits <= scalar_type.precision_bits:
                continue
            if not case.self_reference_path(other).is_file():
                print(printable(f"FAIL  {name} lists {other} but has no self reference self-reference.{other}.json"))
                passed = False
                continue
            path = case.self_reference_path(other)
            try:
                other_reference = load_file(path)
            except JsonError as error:
                print(printable(f"FAIL  {error}"))
                passed = False
                continue
            report = compare_with_self_reference(result.document, result.side_car_directory, other_reference,
                                                 case.self_reference_files(other), case.comparison,
                                                 str(path.relative_to(tree.root)))
            print("\n".join(report.lines()))
            passed = passed and report.passed
    print(f"== case result: {'PASS' if passed else 'FAIL'}")
    return passed


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="run-regression",
        description="Run the regression cases of a milestone and of all earlier milestones, "
                    "and compare each output with its references.",
        epilog="Exit status: 0 pass, 1 failure, 2 usage error.")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--milestone", help="run the cases of this milestone (M0 or M000000) and of all earlier ones")
    mode.add_argument("--case", help="run one case (requires --scalar-type)")
    mode.add_argument("--list", action="store_true", help="print the tests to register with CTest")
    parser.add_argument("--scalar-type", metavar="TAG",
                        help="binary32, binary64, binary128, or mpfr-<bits>; with --case")
    parser.add_argument("--program", type=Path, help="the executable to run (with --case)")
    parser.add_argument("--bin-dir", type=Path, help="directory holding the executables the cases name")
    parser.add_argument("--work-dir", type=Path, help="scratch directory for the runs (default: a new temporary one)")
    parser.add_argument("--enabled-types", default=",".join(TYPE_NAMES),
                        help="comma-separated scalar type names the build enables (default: all)")
    parser.add_argument("--timeout", type=float, default=None, help="seconds a run may take")
    parser.add_argument("--regression-dir", type=Path, default=ROOT / "regressions",
                        help="the regression directory (default: regressions/ of this repository)")
    options = parser.parse_args(arguments)

    enabled = {name for name in options.enabled_types.split(",") if name}
    unknown = enabled - set(TYPE_NAMES)
    if unknown:
        parser.error(f"unknown scalar type names: {', '.join(sorted(unknown))}")
    if options.case and not options.scalar_type:
        parser.error("--case requires --scalar-type")
    if options.case and case_name_problem(options.case) is not None:
        parser.error(f"--case: {case_name_problem(options.case)}")
    if options.milestone is not None:
        try:
            milestone_number(options.milestone)
        except ValueError as error:
            parser.error(f"--milestone: {error}")
    if options.scalar_type and not options.case:
        parser.error("--scalar-type is given only with --case")
    if options.program and not options.case:
        parser.error("--program is given only with --case")
    if not options.list and not options.program and not options.bin_dir:
        parser.error("--program or --bin-dir is required")

    tree = Tree(options.regression_dir)
    try:
        if options.list:
            for entry in tree.test_list(enabled):
                print("\t".join(entry))
            return 0
        if options.case:
            try:
                milestone = tree.find_case(options.case)[0]
            except DocumentError:
                milestone = "(no milestone)"  # run_one reports why
            runs = [(options.case, options.scalar_type, milestone)]
        else:
            milestones = tree.case_milestones()
            runs = []
            for name in tree.cases_up_to(options.milestone):
                try:
                    tags = tree.load_case(name).comparison.scalar_tags
                except DocumentError:
                    # A broken case fails on its own; run_one reports why.
                    runs.append((name, "(invalid case)", milestones[name]))
                    continue
                for tag in tags:
                    if exact.parse_scalar_tag(tag).name in enabled:
                        runs.append((name, tag, milestones[name]))
    except (DocumentError, JsonError, ValueError) as error:
        print(printable(f"run-regression: {error}"), file=sys.stderr)
        return 1

    work_directory = options.work_dir or Path(tempfile.mkdtemp(prefix="mahoqc-regression-"))
    failed = [f"{name} {tag}" for name, tag, milestone in runs
              if not run_one(tree, name, tag, milestone, options, work_directory)]
    print(f"run-regression: {len(runs) - len(failed)} of {len(runs)} run(s) passed; scratch files in {work_directory}")
    for item in failed:
        print(f"failed: {item}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
