#!/usr/bin/env python3
"""Unit tests for the offline repository Markdown-link checker."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path


CHECKER_PATH = Path(__file__).resolve().parents[1] / "tools/check-doc-links.py"
SPEC = importlib.util.spec_from_file_location("check_doc_links", CHECKER_PATH)
assert SPEC and SPEC.loader
CHECKER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CHECKER)


class DocumentationLinkCheckerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        (self.root / "docs").mkdir()
        (self.root / "local" / "references").mkdir(parents=True)
        (self.root / "README.md").write_text(
            '<a id="root-anchor"></a>\n# Root\n', encoding="utf-8"
        )
        (self.root / "docs" / "target.md").write_text(
            '<a id="target-anchor"></a>\n# Target\n', encoding="utf-8"
        )

    def tearDown(self) -> None:
        self.tempdir.cleanup()

    def errors_for(self, content: str) -> list[str]:
        source = self.root / "docs" / "source.md"
        source.write_text(content, encoding="utf-8")
        return CHECKER.check_file(source, self.root)

    def test_valid_relative_file_and_anchor_links(self) -> None:
        errors = self.errors_for(
            "[file](target.md) [anchor](target.md#target-anchor) "
            "[parent](../README.md#root-anchor)"
        )
        self.assertEqual(errors, [])

    def test_same_document_anchor(self) -> None:
        errors = self.errors_for('<a id="local-anchor"></a>\n[here](#local-anchor)')
        self.assertEqual(errors, [])

    def test_missing_file_and_anchor_are_reported(self) -> None:
        errors = self.errors_for(
            "[file](missing.md) [anchor](target.md#missing-anchor)"
        )
        self.assertEqual(len(errors), 2)
        self.assertIn("target does not exist", errors[0])
        self.assertIn("anchor 'missing-anchor' does not exist", errors[1])

    def test_local_links_are_rejected(self) -> None:
        errors = self.errors_for("[private](../local/references/book.md)")
        self.assertEqual(len(errors), 1)
        self.assertIn("must not link into local/", errors[0])

    def test_fenced_examples_and_external_urls_are_ignored(self) -> None:
        errors = self.errors_for(
            "```markdown\n[missing](missing.md)\n```\n"
            "[external](https://example.com/missing)"
        )
        self.assertEqual(errors, [])


if __name__ == "__main__":
    unittest.main()
