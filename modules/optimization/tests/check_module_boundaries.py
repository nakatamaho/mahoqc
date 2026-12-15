"""Module boundaries of M5 part C (owner decision D2, judge decision J2;
docs/verification/gradients.md, "Implementation correctness", "Module
boundaries"): every source and header of `optimization` includes MahoQC
headers only of core, linalg, system and itself, and its CMake target links
only those modules; `system` includes no linalg header and links only core
and io.

Usage: check_module_boundaries.py REPOSITORY_ROOT
"""

import re
import sys
from pathlib import Path

INCLUDE = re.compile(r'#include\s+"mahoqc/([a-z_]+)/')
ALLOWED = {
    "optimization": {"core", "linalg", "system", "optimization"},
    "frequencies": {"core", "linalg", "system", "frequencies"},
    "system": {"core", "io", "system"},
}
LINKS = {"optimization": {"mahoqc::core", "mahoqc::linalg", "mahoqc::system"},
         "frequencies": {"mahoqc::core", "mahoqc::linalg", "mahoqc::system"},
         "system": {"mahoqc::core", "mahoqc::io"}}


def main():
    root = Path(sys.argv[1]).resolve()
    problems = []
    for module, allowed in ALLOWED.items():
        directory = root / "modules" / module
        for path in sorted(list((directory / "include").rglob("*.hpp")) + list((directory / "src").rglob("*.[ch]pp"))):
            for match in INCLUDE.finditer(path.read_text(encoding="utf-8")):
                if match.group(1) not in allowed:
                    problems.append(f"{path.relative_to(root)} includes a header of {match.group(1)}")
        text = (directory / "CMakeLists.txt").read_text(encoding="utf-8")
        target = re.search(r"target_link_libraries\(mahoqc_" + module + r"\s+PUBLIC\s+([^)]*?)\s+PRIVATE", text, re.S)
        if target is None:
            problems.append(f"modules/{module}/CMakeLists.txt: no PUBLIC link list found")
        elif set(target.group(1).split()) != LINKS[module]:
            problems.append(f"modules/{module}/CMakeLists.txt links {sorted(set(target.group(1).split()))}")
    for problem in problems:
        print(problem)
    print(f"module boundaries: {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
