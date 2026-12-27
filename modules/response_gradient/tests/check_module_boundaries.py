#!/usr/bin/env python3
"""The response_gradient module links only what it uses and what docs/design/mp2-gradients.md,
"Interfaces of response_gradient", permits: no method of correlation and no gradient.

Usage: check_module_boundaries.py SOURCE_DIR LINKED_TARGET...

The linked targets are the LINK_LIBRARIES property of mahoqc_response_gradient.
"""

import re
import sys
from pathlib import Path

PERMITTED = {"core", "linalg", "scf", "symmetry"}


def main():
    source, targets = Path(sys.argv[1]), set(sys.argv[2:]) - {"mahoqc_warnings"}
    module = source / "modules" / "response_gradient"
    files = sorted((module / "include").rglob("*.hpp")) + sorted((module / "src").iterdir())
    failures = [] if files else ["no source file found"]
    included = set()
    for path in files:
        for name in re.findall(r'#include\s+[<"]mahoqc/([^/">]+)', path.read_text("utf-8")):
            if name != "response_gradient":
                included.add(name)
                if name not in PERMITTED:
                    failures.append(f"{path.relative_to(source)} includes mahoqc/{name}")
    if targets != {f"mahoqc::{name}" for name in included}:
        failures.append(f"linked {sorted(targets)}, included {sorted(included)}")
    for failure in failures:
        print(failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
