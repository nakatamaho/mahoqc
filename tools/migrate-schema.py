#!/usr/bin/env python3
"""Migrate every file of one schema in the regression tree and the samples to the next version.

Every JSON file under the regression directory and under the samples directory
(samples/ next to the regression directory, skipped when it does not exist,
unless --samples-dir is given; an explicit --samples-dir must exist, or the
call is a usage error) whose schema record names the given schema is
converted from version N to N + 1 by the migration registered for (schema, N)
in tools/mahoqc_regression/migration.py, with the path map of every number it
moves. Entries whose name begins with "." are ignored, and a symbolic link
under either directory refuses the migration. Before anything is written, every file of the schema
must be at version N, and every number of every self reference, comparison
specification, and external reference must be identical, digit for digit, at
its declared path, with the side-car files of self references unchanged
(docs/design/regression-harness.md, "Migration"). If any check fails, no file
is changed. Files are written in the form of the MahoQC writer: all
temporaries first, then the renames.

After a migration the current version in
tools/mahoqc_regression/documents.py (CURRENT_VERSIONS) is raised in the same
commit, so that check-regression-files and check-samples accept the new files; the tool
checks it and prints the step when it is still to be done.

The migrations registered are listed in tools/mahoqc_regression/migration.py
(MIGRATIONS): mahoqc-output 1 to 2 (M2 part C); mahoqc-input 1 to 2 and
mahoqc-output 2 to 3, including echoed inputs (M4 part C).

Exit status: 0 when the files were migrated (or, with --dry-run, would be),
1 otherwise, 2 for a usage error.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from mahoqc_regression.documents import CURRENT_VERSIONS, printable  # noqa: E402
from mahoqc_regression.migration import MigrationError, plan, write  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="migrate-schema",
        description="Convert every input, reference, and comparison file of one schema "
                    "from one version to the next, and verify that no number of a self reference changes.",
        epilog="Exit status: 0 migrated, 1 refused or failed, 2 usage error.")
    parser.add_argument("--schema", required=True,
                        help="the schema name, for example mahoqc-output or mahoqc-input")
    parser.add_argument("--from-version", type=int, required=True, metavar="N", help="the current version")
    parser.add_argument("--regression-dir", type=Path, default=ROOT / "regressions",
                        help="the regression directory (default: regressions/ of this repository)")
    parser.add_argument("--samples-dir", type=Path, default=None,
                        help="the samples directory, which must exist (default: samples/ next to the regression "
                             "directory, skipped when it does not exist)")
    parser.add_argument("--dry-run", action="store_true", help="check the migration without writing")
    options = parser.parse_args(arguments)
    # Only the default samples directory may be absent: an explicit one that
    # does not exist is a usage error, so that a mistyped path never leaves the
    # samples unmigrated.
    if options.samples_dir is not None and not options.samples_dir.is_dir():
        parser.error(printable(f"--samples-dir: {options.samples_dir} is not a directory"))

    try:
        samples = options.samples_dir if options.samples_dir else options.regression_dir.parent / "samples"
        planned = plan(options.regression_dir, options.schema, options.from_version, other_roots=(samples,))
    except MigrationError as error:
        for problem in error.problems:
            print(printable(f"REFUSED {problem}"))
        print("migrate-schema: no file was changed")
        return 1
    for item in planned:
        print(f"{'would migrate' if options.dry_run else 'migrated'} {item.path}")
    if not options.dry_run:
        try:
            write(planned)
        except OSError as error:
            print(printable(f"migrate-schema: {error}"), file=sys.stderr)
            print("migrate-schema: the migration was not written; the original files are unchanged")
            return 1
    target = options.from_version + 1
    print(f"migrate-schema: {len(planned)} file(s) of {options.schema} "
          f"{'checked' if options.dry_run else 'migrated'} from version {options.from_version} "
          f"to {target}")
    if CURRENT_VERSIONS[options.schema] == target:
        print(f"CURRENT_VERSIONS[\"{options.schema}\"] is {target}, as required")
    else:
        print(f"NEXT STEP: raise CURRENT_VERSIONS[\"{options.schema}\"] in tools/mahoqc_regression/documents.py "
              f"from {CURRENT_VERSIONS[options.schema]} to {target} in the same commit"
              + (", together with the schema version in modules/io"
                 if options.schema in ("mahoqc-input", "mahoqc-output") else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
