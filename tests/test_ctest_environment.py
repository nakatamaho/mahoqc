#!/usr/bin/env python3
"""Every registered test isolates itself from MAHOQC_BASIS_DATA_DIR.

docs/design/basis.md, "Finding the data directory" ("Tests and the regression
harness"), and docs/verification/basis.md, "Data directory and reading": every
CTest test of the project is registered with the property
ENVIRONMENT_MODIFICATION holding MAHOQC_BASIS_DATA_DIR=unset:, or
MAHOQC_BASIS_DATA_DIR=set:<path> for a test that sets the variable itself.
The tests are read from `ctest --show-only=json-v1` of the build directory.

Usage: test_ctest_environment.py <ctest> <build directory>
"""

from __future__ import annotations

import json
import subprocess
import sys


def main(arguments: list[str]) -> int:
    if len(arguments) != 2:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 2
    ctest, build = arguments
    completed = subprocess.run([ctest, "--show-only=json-v1", "--test-dir", build],
                               capture_output=True, text=True, check=False)
    if completed.returncode != 0:
        print(completed.stdout + completed.stderr)
        return 1
    tests = json.loads(completed.stdout).get("tests", [])
    problems = []
    for test in tests:
        modifications = []
        for item in test.get("properties", []):
            if item.get("name") == "ENVIRONMENT_MODIFICATION":
                modifications = item.get("value", [])
        entries = [m for m in modifications if m.startswith("MAHOQC_BASIS_DATA_DIR=")]
        if len(entries) != 1 or not (entries[0] == "MAHOQC_BASIS_DATA_DIR=unset:"
                                     or entries[0].startswith("MAHOQC_BASIS_DATA_DIR=set:/")):
            problems.append(f"{test.get('name')}: ENVIRONMENT_MODIFICATION {modifications}")
    for problem in problems:
        print(f"FAIL {problem}")
    print(f"{len(tests)} tests checked, {len(problems)} without the entry for MAHOQC_BASIS_DATA_DIR")
    return 0 if tests and not problems else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
