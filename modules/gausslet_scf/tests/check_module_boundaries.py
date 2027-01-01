#!/usr/bin/env python3
"""The module gausslet_scf depends on core, linalg, system, gausslet, gausslet_product and scf only
(docs/design/gausslet-rhf.md), the programs for its reference energies on core and linalg only.

Usage: check_module_boundaries.py SOURCE_DIR LINKED_TARGET... {--program LINKED_TARGET...}

The linked targets are the INTERFACE_LINK_LIBRARIES of the library and the LINK_LIBRARIES of the
programs, read by CMake.
"""

import re
import sys
from pathlib import Path

ALLOWED = {"core", "linalg", "system", "gausslet", "gausslet_product", "scf"}


def main():
    source, groups = Path(sys.argv[1]), [[]]
    for argument in sys.argv[2:]:
        if argument == "--program":
            groups.append([])
        else:
            groups[-1].append(argument)
    targets, *linked = map(set, groups)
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
    for name in sorted(ALLOWED):
        for path in (source / "modules" / name).rglob("*.[ch]pp"):
            if "mahoqc/gausslet_scf/" in path.read_text("utf-8"):
                failures.append(f"{path.relative_to(source)} includes gausslet_scf")
    # The programs for the reference energies share nothing with the gausslet line or with `scf`.
    programs = sorted((source / "modules/gausslet_scf/tests").glob("*reference*.[ch]pp"))
    if len(programs) != 3 or len(linked) != 2:  # two routes and their frame
        failures.append("not two reference programs and their frame")
    for links in linked:
        if links != {"mahoqc::core", "mahoqc::linalg", "mahoqc_warnings"}:
            failures.append(f"a reference program links {sorted(links)}")
    for path in programs:
        for name in re.findall(r'^\s*#\s*include\s*[<"]([^">]+)', path.read_text("utf-8"), re.M):
            standard = re.fullmatch(r"[a-z_]+", name)  # a header of the language
            if not (standard or name == "reference.hpp" or
                    name.startswith(("mahoqc/core/", "mahoqc/linalg/"))):
                failures.append(f"{path.relative_to(source)} includes {name}")
    for failure in failures:
        print(failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
