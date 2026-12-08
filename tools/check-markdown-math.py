#!/usr/bin/env python3
"""Check GitHub-compatible Markdown math structure without network access."""

from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass
from pathlib import Path

FENCE = re.compile(r"^\s*(```+|~~~+)")
INLINE_CODE = re.compile(r"(`+)(.+?)\1")
LEGACY_DELIMITER = re.compile(r"\\(?:\[|\]|\(|\))")


@dataclass
class MathStatistics:
    display_blocks: int = 0
    inline_expressions: int = 0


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


def without_inline_code(line: str) -> str:
    return INLINE_CODE.sub("", line)


def unescaped_dollar_count(line: str) -> int:
    count = 0
    index = 0
    while index < len(line):
        if line[index] == "$" and (index == 0 or line[index - 1] != "\\"):
            count += 1
        index += 1
    return count


def check_file(path: Path) -> tuple[list[str], MathStatistics]:
    lines = path.read_text(encoding="utf-8").splitlines()
    errors: list[str] = []
    statistics = MathStatistics()
    in_fence = False
    fence_marker = ""
    display_open = False
    inline_delimiters = 0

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

        source = without_inline_code(line)
        if LEGACY_DELIMITER.search(source):
            errors.append(
                f"{path}:{index + 1}: legacy math delimiter found; use $...$ or $$...$$"
            )

        stripped = source.strip()
        if (
            stripped.startswith("$$")
            and stripped.endswith("$$")
            and stripped != "$$"
            and stripped.count("$$") == 2
        ):
            statistics.display_blocks += 1
            continue
        if stripped == "$$":
            if display_open:
                display_open = False
                statistics.display_blocks += 1
                if index + 1 < len(lines) and lines[index + 1].strip():
                    errors.append(
                        f"{path}:{index + 1}: closing $$ must be followed by a blank line"
                    )
            else:
                display_open = True
                if index == 0 or lines[index - 1].strip():
                    errors.append(
                        f"{path}:{index + 1}: opening $$ must be preceded by a blank line"
                    )
            continue

        if "$$" in source:
            errors.append(
                f"{path}:{index + 1}: display math must be a standalone $$...$$ line "
                "or use paired standalone $$ lines"
            )
        if not display_open:
            delimiters = unescaped_dollar_count(source)
            if delimiters % 2:
                errors.append(
                    f"{path}:{index + 1}: inline math has an unmatched $ delimiter"
                )
            inline_delimiters += delimiters

    if display_open:
        errors.append(f"{path}: unclosed $$ display block")
    if inline_delimiters % 2:
        errors.append(f"{path}: inline math has an unmatched $ delimiter")
    statistics.inline_expressions = inline_delimiters // 2
    return errors, statistics


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.root.resolve()
    errors: list[str] = []
    display_blocks = 0
    inline_expressions = 0
    files = markdown_files(root)
    for path in files:
        file_errors, statistics = check_file(path)
        errors.extend(file_errors)
        display_blocks += statistics.display_blocks
        inline_expressions += statistics.inline_expressions
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    print(
        f"Markdown math check passed: {len(files)} files, "
        f"{display_blocks} display blocks, {inline_expressions} inline expressions"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
