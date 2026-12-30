# Tests

Tests of the repository tools. Tests of a module live in
`modules/<name>/tests/`; regression cases live in
[`../regressions/`](../regressions/README.md) and samples in
[`../samples/`](../samples/README.md). Some module tests are registered only
with `-DMAHOQC_ENABLE_LONG_TESTS=ON` and have the label `long`, among them 46 selected
tests of the MP2 gradients with 256 bits
([long checks](../docs/verification/README.md#test-run-time)).

- `test_doc_links.py`: the Markdown link checker.
- `test_markdown_math.py`: the Markdown math checker.
- `test_check_manual.py`: the checker of the user manual, `tools/check-manual.py`.
- `test_source_revision.py`: the version text and the source revision written by
  `cmake/source_revision.cmake`, on scratch Git repositories.
- `test_mp2_path_tools.py`: what `mp2-path-checks.py` and `mp2-path-calibration.py`
  in `tools/reference/` refuse: kept runs, arrays and logs that are not complete, and
  a determinant in another state, without its gaps or its frozen orbitals.
- `test_blackbox_validators.py`: the validators of `tools/blackbox/`, without the
  program with which they compare and without NumPy. Made-up results of both
  programs are judged as in `compare-mp2-gradients.py` and
  `compare-mp2-frequencies.py`, complete and with one
  fault at a time (a missing core, energy, component or point, NaN, a negative
  number, a point that is there twice or not expected). For every validator, and
  for `mp2-total-energies.py`, an
  exception with foreign text, in a comparison, a calibration or an import, must
  not leave its text in an output.
- `test_scalar_rules.py`: the checker of the rules for templated code.
- `test_regression_tools.py`: the regression-harness tools of
  [`../docs/design/regression-harness.md`](../docs/design/regression-harness.md),
  including `check-samples.py`. Its fixtures are in `fixtures/regression-tools/`:
  a small regression tree (`tree/`, with its case in `tree/M000000/`), a small
  samples directory (`samples/`), and `fake-program.py`, a stand-in for a MahoQC executable that writes an output
  document in the form of the `io` module, and `io/`, documents written by the
  `io` module itself with the generator and commands stated in
  [`fixtures/regression-tools/io/README.md`](fixtures/regression-tools/io/README.md).
  The fixtures are not regression cases or samples and are not placed under
  `regressions/` or `samples/`. Its independent test groups run in four forked
  worker processes, each in a scratch directory of its own, and CTest reserves
  four processors for it.
  (Amended for the test run-time decision (2026-12-10).)
- `test_regression_cmake.py`: the CTest registration of the regression suite
  (`cmake/MahoqcRegression.cmake`) and of the samples
  (`cmake/MahoqcSamples.cmake`), checked in throwaway projects configured with
  the CMake and CTest of the build.
- `fixtures/io-check-input/`: an invalid input for the CTest test
  `io-check-input-rejects` of `io_check_input`
  ([`../modules/io/tests/check_input.cpp`](../modules/io/tests/check_input.cpp)),
  which validates the sample inputs.
- `fixtures/basis-data/`: basis-set data directories written for the tests of
  the configure-time embedding (`basis-data-embedding`,
  `basis-data-embedding-modified`) and of `tools/check-basis-data.py`
  (`basis-data-records-*`); see
  [`fixtures/basis-data/README.md`](fixtures/basis-data/README.md).

Reference values for module tests are produced by the scripts in
`tools/reference/`, from routes independent of the code under test.
