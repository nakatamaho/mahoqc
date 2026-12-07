#!/usr/bin/env python3
"""Check permanent equation declarations and the MahoQC equation registry."""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EQUATION_ID = re.compile(r"^[A-Z][A-Z0-9]*-EQ-[0-9]{3}$")
ANCHOR = re.compile(r'^<a id="([a-z0-9-]+)"></a>$')
VISIBLE = re.compile(r"^\*\*Equation `([A-Z][A-Z0-9]*-EQ-[0-9]{3})`\*\*$")
FENCE = re.compile(r"^\s*(```+|~~~+)")


def markdown_equations(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    declarations = []
    errors = []
    in_fence = False
    fence_marker = ""
    display_open = False
    for index, line in enumerate(lines):
        fence = FENCE.match(line)
        if fence:
            marker = fence.group(1)[0]
            if not in_fence:
                in_fence = True
                fence_marker = marker
            elif marker == fence_marker:
                in_fence = False
            continue
        if in_fence:
            continue
        anchor = ANCHOR.match(line)
        if anchor:
            for lookahead in lines[index + 1 : index + 4]:
                visible = VISIBLE.match(lookahead)
                if visible:
                    identifier = visible.group(1)
                    if anchor.group(1) != identifier.lower():
                        errors.append(
                            f"{path}:{index + 1}: anchor {anchor.group(1)} does not match {identifier}"
                        )
                    declarations.append((identifier, anchor.group(1)))
                    break
        stripped = line.strip()
        if r"\[" in line or r"\]" in line:
            errors.append(
                f"{path}:{index + 1}: legacy \\[...\\] display syntax is not canonical; use $$...$$"
            )
        if (
            stripped.startswith("$$")
            and stripped.endswith("$$")
            and stripped != "$$"
            and stripped.count("$$") == 2
        ):
            prior = lines[max(0, index - 4) : index]
            if not any(ANCHOR.match(candidate) for candidate in prior):
                errors.append(f"{path}:{index + 1}: displayed equation has no anchor")
            continue
        if stripped == "$$":
            if display_open:
                display_open = False
            else:
                prior = lines[max(0, index - 4) : index]
                if not any(ANCHOR.match(candidate) for candidate in prior):
                    errors.append(f"{path}:{index + 1}: displayed equation has no anchor")
                display_open = True
    if display_open:
        errors.append(f"{path}: unclosed $$ display equation")
    return declarations, errors


def main() -> int:
    registry_path = ROOT / "docs/provenance/equation-id-registry.tsv"
    registry = {}
    errors = []
    with registry_path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            identifier = row["id"]
            if identifier in registry:
                errors.append(f"registry duplicate: {identifier}")
            if not EQUATION_ID.fullmatch(identifier):
                errors.append(f"invalid equation ID: {identifier}")
            registry[identifier] = (row["document"], row["anchor"], row["status"])

    declarations = {}
    for directory in (ROOT / "docs/formulation", ROOT / "docs/derivations"):
        for path in sorted(directory.rglob("*.md")):
            found, file_errors = markdown_equations(path)
            errors.extend(file_errors)
            for identifier, anchor in found:
                if identifier in declarations:
                    errors.append(f"document duplicate: {identifier}")
                declarations[identifier] = (path.relative_to(ROOT).as_posix(), anchor)

    for identifier, (document, anchor) in declarations.items():
        if identifier not in registry:
            errors.append(f"missing registry entry: {identifier}")
        elif registry[identifier][:2] != (document, anchor):
            errors.append(
                f"registry mismatch: {identifier}: registry={registry[identifier][:2]} "
                f"document={(document, anchor)}"
            )
    for identifier, (document, anchor, status) in registry.items():
        if status == "active" and identifier not in declarations:
            errors.append(f"active registry entry has no declaration: {identifier}")

    if errors:
        for error in errors:
            print(error, file=sys.stderr)
        return 1
    print(f"Equation-ID check passed: {len(declarations)} active declarations")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
