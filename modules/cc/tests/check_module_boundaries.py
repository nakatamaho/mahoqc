#!/usr/bin/env python3
"""The cc module links only what it uses, within the list of docs/design/cc.md.

Usage: check_module_boundaries.py SOURCE_DIR LINKED_TARGET...

The linked targets are the LINK_LIBRARIES property of mahoqc_cc, read by CMake
from its target graph. The includes of the library sources are read here: each
included module is permitted by the design and linked, and each linked module is
included.
"""

import re
import sys
from pathlib import Path

PERMITTED = {"core", "linalg", "scf", "symmetry", "posthf", "rdm"}


def main():
    source, targets = Path(sys.argv[1]), set(sys.argv[2:]) - {"mahoqc_warnings"}
    module = source / "modules" / "cc"
    files = sorted((module / "include").rglob("*.hpp")) + sorted((module / "src").iterdir())
    included = {}
    for path in files:
        for name in re.findall(r'#include\s+[<"]mahoqc/([^/">]+)', path.read_text("utf-8")):
            if name != "cc":
                included.setdefault(name, path.relative_to(source))
    failures = [f"{path} includes mahoqc/{name}" for name, path in included.items()
                if name not in PERMITTED]
    if targets != {f"mahoqc::{name}" for name in included}:
        failures.append(f"mahoqc_cc links {sorted(targets)} and includes {sorted(included)}")
    if not files:
        failures.append("no source file found")
    for failure in failures:
        print(failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
