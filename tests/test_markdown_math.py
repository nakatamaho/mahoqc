#!/usr/bin/env python3
"""Unit tests for the offline Markdown math-structure checker."""

from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


CHECKER_PATH = Path(__file__).resolve().parents[1] / "tools/check-markdown-math.py"
SPEC = importlib.util.spec_from_file_location("check_markdown_math", CHECKER_PATH)
assert SPEC and SPEC.loader
CHECKER = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = CHECKER
SPEC.loader.exec_module(CHECKER)


class MarkdownMathTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        (self.root / "docs").mkdir()

    def tearDown(self) -> None:
        self.tempdir.cleanup()

    def check(self, content: str) -> list[str]:
        path = self.root / "docs" / "example.md"
        path.write_text(content, encoding="utf-8")
        errors, _ = CHECKER.check_file(path)
        return errors

    def test_valid_display_and_inline_math(self) -> None:
        self.assertEqual(
            self.check(
                "Text $x^2$.\n\n"
                "<a id=\"x-eq-001\"></a>\n"
                "**Equation `X-EQ-001`**\n\n"
                "$$\n"
                r"x^2\,\mathrm{d}x" "\n"
                "$$\n\n"
                "Done.\n"
            ),
            [],
        )

    def test_fenced_examples_are_ignored(self) -> None:
        self.assertEqual(
            self.check("```markdown\n$$ x $$\n\\[x\\]\n```\n"), []
        )

    def test_single_line_display_is_accepted(self) -> None:
        self.assertEqual(self.check("$$ x^2 $$\n"), [])

    def test_malformed_display_is_rejected(self) -> None:
        errors = self.check("Text $$ x $$\n")
        self.assertTrue(any("display math" in error for error in errors))

    def test_unclosed_display_and_legacy_delimiters_are_rejected(self) -> None:
        errors = self.check("\n$$\nx\n\\[y\\]\n")
        self.assertTrue(any("unclosed" in error for error in errors))
        self.assertTrue(any("legacy" in error for error in errors))

    def test_unmatched_inline_delimiter_is_rejected(self) -> None:
        errors = self.check("Text $x.\n")
        self.assertTrue(any("unmatched" in error for error in errors))


if __name__ == "__main__":
    unittest.main()
