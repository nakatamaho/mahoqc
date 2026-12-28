#!/usr/bin/env python3
"""The module gausslet_scf depends on core, linalg, system, gausslet and gausslet_product only
(docs/design/gausslet-rhf.md). The solver of part B will add scf.

Usage: check_module_boundaries.py SOURCE_DIR LINKED_TARGET...

The linked targets are the INTERFACE_LINK_LIBRARIES of the library, read by CMake.
"""

import re
import sys
from pathlib import Path

ALLOWED = {"core", "linalg", "system", "gausslet", "gausslet_product"}


def main():
    source, targets = Path(sys.argv[1]), set(sys.argv[2:])
    failures = []
    if targets != {f"mahoqc::{name}" for name in ALLOWED}:
        failures.append(f"the library links {sorted(targets)}")
    files = sorted((source / "modules/gausslet_scf/include").rglob("*.hpp"))
    if not files:
        failures.append("no header found")
    for path in files:
        for name in re.findall(r'#include\s+[<"]mahoqc/([^/">]+)', path.read_text("utf-8")):
            if name not in ALLOWED | {"gausslet_scf"}:
                failures.append(f"{path.relative_to(source)} includes mahoqc/{name}")
    # The layers below must not know the module.
    for name in sorted(ALLOWED | {"scf"}):
        for path in (source / "modules" / name).rglob("*.[ch]pp"):
            if "mahoqc/gausslet_scf/" in path.read_text("utf-8"):
                failures.append(f"{path.relative_to(source)} includes gausslet_scf")
    for failure in failures:
        print(failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
