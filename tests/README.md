# Tests

Tests of the repository tools. Tests of a module live in
`modules/<name>/tests/`; regression cases live in
[`../regression/`](../regression/README.md).

- `test_doc_links.py`: the Markdown link checker.
- `test_markdown_math.py`: the Markdown math checker.
- `test_scalar_rules.py`: the checker of the rules for templated code.

Reference values for module tests are produced by the scripts in
`tools/reference/`, from routes independent of the code under test.
