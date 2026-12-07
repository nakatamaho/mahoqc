#!/usr/bin/env python3
"""Check the compiler options of every MahoQC translation unit.

Reads the compilation database of a build directory and verifies, for every
source file under `modules/` and `apps/`, that floating-point contraction is
disabled and that no option relaxes IEEE semantics. See
docs/design/scalar-types.md, "Floating-point environment".

Usage: check-compile-flags.py <build directory>
"""

from __future__ import annotations

import json
import shlex
import sys
from pathlib import Path

REQUIRED = "-ffp-contract=off"
FORBIDDEN_PREFIXES = (
    "-ffast-math",
    "-Ofast",
    "-funsafe-math-optimizations",
    "-ffinite-math-only",
    "-fassociative-math",
    "-freciprocal-math",
    "-fno-signed-zeros",
    "-fno-rounding-math",
    "-ffp-contract=fast",
    "-ffp-contract=on",
    "-mdaz-ftz",
)


def check_command(arguments: list[str]) -> list[str]:
    """Return the problems with one compiler command line."""
    problems = []
    contraction = [argument for argument in arguments if argument.startswith("-ffp-contract=")]
    if not contraction or contraction[-1] != REQUIRED:
        problems.append(f"{REQUIRED} is missing or overridden")
    for argument in arguments:
        if argument.startswith(FORBIDDEN_PREFIXES) and argument != REQUIRED:
            problems.append(f"forbidden option {argument}")
    return problems


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    root = Path(__file__).resolve().parent.parent
    database = Path(sys.argv[1]) / "compile_commands.json"
    if not database.is_file():
        print(f"No compilation database at {database}", file=sys.stderr)
        return 1
    entries = json.loads(database.read_text(encoding="utf-8"))
    checked = 0
    failures = 0
    for entry in entries:
        source = Path(entry["file"]).resolve()
        try:
            relative = source.relative_to(root)
        except ValueError:
            continue
        if relative.parts[0] not in {"modules", "apps"}:
            continue
        arguments = entry["arguments"] if "arguments" in entry else shlex.split(entry["command"])
        checked += 1
        for problem in check_command(arguments):
            print(f"{relative}: {problem}", file=sys.stderr)
            failures += 1
    if failures:
        return 1
    if checked == 0:
        print("The compilation database lists no MahoQC source file", file=sys.stderr)
        return 1
    print(f"Compiler options are as required for {checked} translation unit(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
