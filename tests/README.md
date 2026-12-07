# Tests

Tests of the repository tools. Tests of a module live in
`modules/<name>/tests/`; regression cases live in
[`../regression/`](../regression/README.md).

- `test_doc_links.py`: the Markdown link checker.
- `test_markdown_math.py`: the Markdown math checker.
- `test_scalar_rules.py`: the checker of the rules for templated code.
- `test_regression_tools.py`: the regression-harness tools of
  [`../docs/design/regression-harness.md`](../docs/design/regression-harness.md).
  Its fixtures are in `fixtures/regression-tools/`: a small regression tree and
  `fake-program.py`, a stand-in for a MahoQC executable that writes an output
  document in the form of the `io` module, and `io/`, documents written by the
  `io` module itself with the generator and commands stated in
  [`fixtures/regression-tools/io/README.md`](fixtures/regression-tools/io/README.md).
  The fixtures are not regression cases and are not listed under
  `regression/`.
- `test_regression_cmake.py`: the CTest registration of the regression suite
  (`cmake/MahoqcRegression.cmake`), checked in throwaway projects configured
  with the CMake and CTest of the build.

Reference values for module tests are produced by the scripts in
`tools/reference/`, from routes independent of the code under test.
