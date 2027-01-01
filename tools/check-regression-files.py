#!/usr/bin/env python3
"""Check the files of the regression suite.

Verifies, under docs/design/regression-harness.md and regressions/README.md:

- the regression directory holds the regular file README.md, the directory
  molecules/, and milestone directories named M and the milestone number
  padded to six digits (M000000 for M0), or G in place of M for the
  gausslet line, nothing else; a milestone directory holds README.md and
  case directories, nothing else; a case name is unique across all
  milestone directories;
- every JSON file parses and carries its schema at the current version;
- every geometry is a valid XYZ file with a provenance record, and every
  provenance record is valid;
- every case directory is named <method>-<molecule>-<variant>, holds a valid
  input (binary64, one thread, geometry by reference to molecules/, a valid
  output.directory), a valid comparison specification, a self reference for
  every scalar type the quantities of the comparison list (binary64 among
  them when there are quantities), none for a scalar type with an expected
  error (expected_errors), and only known files; every self reference is a
  successful output without its run record,
  in the form the MahoQC writer produces, states the scalar type of its file
  name, echoes the case input for that scalar type, and holds every compared
  quantity, with intact side-car files;
- every external reference is valid, lists only compared quantities, and
  prints each value finely enough: half a unit in its last digit does not
  exceed the tolerance of any listed scalar type.

No entry at any level of the regression directory is a symbolic link; a
link is reported and never followed. Entries whose name begins with "." are
ignored at every level. Non-printable characters of names are escaped in the
problems.

The samples under samples/ are checked by check-samples.py.

With --case, only that case is checked (the failing CTest test of a case that
cannot be registered runs this).

Exit status: 0 when no problem is found, 1 otherwise, 2 for a usage error.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from mahoqc_regression.documents import case_name_problem  # noqa: E402
from mahoqc_regression.tree import Tree  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="check-regression-files",
        description="Verify that every regression file is valid and at the current schema version, "
                    "and that every case is in a milestone directory.",
        epilog="Exit status: 0 valid, 1 problems found, 2 usage error.")
    parser.add_argument("--regression-dir", type=Path, default=ROOT / "regressions",
                        help="the regression directory (default: regressions/ of this repository)")
    parser.add_argument("--repository-root", type=Path, default=None,
                        help="the repository whose bibliography holds the reference anchors "
                             "(default: the parent of the regression directory)")
    parser.add_argument("--case", help="check only this case")
    options = parser.parse_args(arguments)
    if options.case is not None and case_name_problem(options.case) is not None:
        parser.error(f"--case: {case_name_problem(options.case)}")

    tree = Tree(options.regression_dir, options.repository_root)
    if options.case is not None:
        problems = tree.check_one(options.case)
        for problem in problems:
            print(f"ERROR {problem}")
        print(f"check-regression-files: case {options.case}, {len(problems)} problem(s)")
        return 1 if problems else 0
    problems = tree.check()
    for problem in problems:
        print(f"ERROR {problem}")
    cases = len(tree.case_names()) if tree.root.is_dir() else 0
    print(f"check-regression-files: {cases} case(s), {len(problems)} problem(s)")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
