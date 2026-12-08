#!/usr/bin/env python3
"""Check internal Markdown links and explicit fragment anchors offline."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from urllib.parse import unquote

FENCE = re.compile(r"^\s*(```+|~~~+)")
LINK = re.compile(r"(?<!!)\[[^\]\n]+\]\(([^)\s]+)(?:\s+[^)]*)?\)")
EXPLICIT_ANCHOR = re.compile(r'<a\s+id="([^"]+)"></a>')


MARKDOWN_DIRECTORIES = ("docs", "regressions", "samples", "tests")


def markdown_files(root: Path) -> list[Path]:
    files = [
        root / name
        for name in ("README.md", "ROADMAP.md", "CONTRIBUTING.md", "AGENTS.md", "SOURCE_INDEPENDENCE.md")
        if (root / name).is_file()
    ]
    # The documentation, and the README files of the regression suite, the
    # samples, and the tests.
    for directory in MARKDOWN_DIRECTORIES:
        files.extend(sorted((root / directory).rglob("*.md")))
    return sorted(set(files))


def is_external(target: str) -> bool:
    return target.startswith(("http://", "https://", "mailto:", "tel:"))


def check_file(path: Path, root: Path) -> list[str]:
    errors: list[str] = []
    lines = path.read_text(encoding="utf-8").splitlines()
    in_fence = False
    fence_marker = ""
    for line_number, line in enumerate(lines, start=1):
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
        for match in LINK.finditer(line):
            raw_target = match.group(1).strip("<>")
            if is_external(raw_target):
                continue

            target_path, separator, fragment = raw_target.partition("#")
            target_path = unquote(target_path)
            fragment = unquote(fragment) if separator else ""
            if target_path:
                resolved = (path.parent / target_path).resolve()
            else:
                resolved = path.resolve()

            try:
                relative = resolved.relative_to(root.resolve())
            except ValueError:
                errors.append(
                    f"{path}:{line_number}: broken internal link: {raw_target}: "
                    "target leaves the repository"
                )
                continue

            if "local" in relative.parts:
                errors.append(
                    f"{path}:{line_number}: tracked documentation must not link into local/: "
                    f"{raw_target}"
                )
                continue
            if not resolved.exists():
                errors.append(
                    f"{path}:{line_number}: broken internal link: {raw_target}: target does not exist"
                )
                continue
            if fragment:
                anchors = set(EXPLICIT_ANCHOR.findall(resolved.read_text(encoding="utf-8")))
                if fragment not in anchors:
                    errors.append(
                        f"{path}:{line_number}: broken internal link: {raw_target}: "
                        f"anchor '{fragment}' does not exist"
                    )
    return errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.root.resolve()
    errors = [error for path in markdown_files(root) for error in check_file(path, root)]
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    print(f"Documentation link check passed: {len(markdown_files(root))} Markdown files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
