#!/usr/bin/env python3
"""Check the sample inputs under samples/.

Verifies, under samples/README.md and docs/design/regression-harness.md,
"Samples":

- the samples directory holds README.md and milestone directories named M and
  the milestone number padded to six digits (M000000 for M0), or G in place of M for the
  gausslet line, nothing else;
- a milestone directory holds README.md and sample directories, nothing else;
- a sample name is lower-case words of letters and digits joined by hyphens,
  unique across all milestone directories;
- a sample directory holds input.json, a nonempty README.md, and the XYZ file
  the input refers to, if any, and nothing else; in particular no reference
  values;
- input.json carries the mahoqc-input schema at the current version, refers to
  its geometry, if by file, with the plain name of a valid XYZ file in the
  sample directory, and gives a valid output.directory, if any.

No entry at any level is a symbolic link; a link is reported and never
followed. Entries whose name begins with "." are ignored at every level.
Non-printable characters of names are escaped in the problems.

The complete validation of each input by the MahoQC reader is the separate
CTest test sample:<sample> of each sample, which runs io_check_input
(modules/io/tests/check_input.cpp).

Exit status: 0 when no problem is found, 1 otherwise, 2 for a usage error.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from mahoqc_regression.samples import check_samples  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="check-samples",
        description="Verify the naming and layout of the sample inputs and the files of each sample.",
        epilog="Exit status: 0 valid, 1 problems found, 2 usage error.")
    parser.add_argument("--samples-dir", type=Path, default=ROOT / "samples",
                        help="the samples directory (default: samples/ of this repository)")
    options = parser.parse_args(arguments)
    count, problems = check_samples(options.samples_dir)
    for problem in problems:
        print(f"ERROR {problem}")
    print(f"check-samples: {count} sample(s), {len(problems)} problem(s)")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
