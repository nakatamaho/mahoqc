# Verification

Verification separates three questions:

1. **Source fidelity**: the definition in the permitted source was read and
   mapped into MahoQC notation correctly.
2. **Mathematical correctness**: the derivation from that definition is sound.
3. **Implementation correctness**: the code evaluates the formulation correctly,
   checked against an oracle that does not reproduce its implementation path.

Evidence is recorded here, one record per module. Regression reference
values under [`../../regressions/`](../../regressions/README.md) detect unintended
changes; they are not verification evidence by themselves.

<a id="hostile-environment"></a>
## Hostile environment

The tests of `core`, `linalg`, and `io` run twice. The second run sets every
environment variable that gmpfrxx_mkII reads to a value that would change
results if the numerical context did not override it
([`runtime-model.md`](../design/runtime-model.md#numerical-context)), and sets
`LC_ALL=de_DE.UTF-8`, a locale with a decimal comma, together with
`MAHOQC_TEST_HOSTILE_LOCALE=1`. The test program then calls
`setlocale(LC_ALL, "")`, so the locale is the C locale of the process and any
locale-dependent conversion in MahoQC would change a result. When the locale is
not installed, `setlocale` fails and the program exits with status 77, which
CTest registers as `SKIP_RETURN_CODE`: the run is reported as skipped, not as
passed. In CI a skipped test is a failure: the workflow generates the locale
and runs the tests through
[`tools/ci/run-ctest.sh`](../../tools/ci/run-ctest.sh), which fails the job
when any test is skipped or disabled. The same script can be used locally to
obtain the CI behaviour.

| Record | Scope |
| --- | --- |
| [`linalg.md`](linalg.md) | Oracles and tolerances of the `linalg` tests |
| [`io.md`](io.md) | Oracles of the `io` tests: JSON, SHA-256, XYZ, input and output documents, side-car files |
| [`system.md`](system.md) | Plan (M1): element table, electron counts, nuclear repulsion energy, binary32 adequacy, regression cases |
| [`basis.md`](basis.md) | Plan (M2): solid harmonics, normalization, orders, basis-set data |
| [`integrals.md`](integrals.md) | Plan (M2): independent oracles, Boys function references, invariants, precision per scalar type, black-box comparison, regression cases and samples |
