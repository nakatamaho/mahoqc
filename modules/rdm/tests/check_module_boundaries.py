#!/usr/bin/env python3
"""The rdm module depends on core and linalg only (docs/design/rdm.md).

Usage: check_module_boundaries.py SOURCE_DIR LINKED_TARGET...

The linked targets are the LINK_LIBRARIES property of mahoqc_rdm, read by CMake
from its target graph. The includes of the library sources are read here.
"""

import re
import sys
from pathlib import Path

ALLOWED = {"core", "linalg", "rdm"}


def main():
    source, targets = Path(sys.argv[1]), set(sys.argv[2:])
    failures = []
    if targets != {"mahoqc::core", "mahoqc::linalg", "mahoqc_warnings"}:
        failures.append(f"mahoqc_rdm links {sorted(targets)}")
    module = source / "modules" / "rdm"
    files = sorted((module / "include").rglob("*.hpp")) + sorted((module / "src").iterdir())
    if not files:
        failures.append("no source file found")
    for path in files:
        for name in re.findall(r'#include\s+[<"]mahoqc/([^/">]+)', path.read_text("utf-8")):
            if name not in ALLOWED:
                failures.append(f"{path.relative_to(source)} includes mahoqc/{name}")
    for failure in failures:
        print(failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
