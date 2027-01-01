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

The second run tests the independence of the numerical context from the
environment, not the accuracy; a test with large reference data may compare a
subset of it there (the integral tests compare every 10th group,
[`integrals.md`](integrals.md#implementation-record-part-b)).

| Record | Scope |
| --- | --- |
| [`linalg.md`](linalg.md) | Oracles and tolerances of the `linalg` tests; the [linear solver](linalg.md#solver-results) of M10, part B |
| [`io.md`](io.md) | Oracles of the `io` tests: JSON, SHA-256, XYZ, input and output documents, side-car files |
| [`system.md`](system.md) | Plan (M1): element table, electron counts, nuclear repulsion energy, binary32 adequacy, regression cases |
| [`basis.md`](basis.md) | Plan (M2): solid harmonics, normalization, orders, basis-set data |
| [`integrals.md`](integrals.md) | Plan (M2): independent oracles, Boys function references, invariants, precision per scalar type, black-box comparison, regression cases and samples |
| [`scf.md`](scf.md) | Plan (M3): Hartree–Fock oracles, occupations, DIIS, restart replay, precision calibration and regressions; the metric step between M9 and M10 (2026-12-26) with its [closure run](scf.md#metric-closure); the [length of the DIIS history](scf.md#diis-history) (2026-12-28) |
| [`symmetry.md`](symmetry.md) | Plan (M4): group certificates, projected geometry, AO actions, constrained SCF and black-box comparison |
| [`gradients.md`](gradients.md) | M5 plan and records A–E: derivative-integral and gradient oracles, optimization and frequency checks, binary32 measurement, regressions, samples and bounded black-box comparisons |
| [`mp2.md`](mp2.md) | M6: direct AO and determinant oracles, symmetry blocks, spin energies, regressions and external comparison; plan for ROHF (M10, part A0) and results of its [first](mp2.md#rohf-step-1-results) and [second step](mp2.md#rohf-step-2-results) |
| [`mp2-gradients.md`](mp2-gradients.md) | MP2 gradients (M10, closed on 2026-12-30): plans, exact checks, independent verifiers, budgets, mutations and results of parts [A](mp2-gradients.md#part-a-results), [B](mp2-gradients.md#part-b-results), [B2](mp2-gradients.md#part-b2-results), [C](mp2-gradients.md#part-c-results), [D](mp2-gradients.md#part-d-results), [E](mp2-gradients.md#part-e-results) and [F](mp2-gradients.md#part-f); comparisons with another program for [gradients](mp2-gradients.md#part-d-step-3) and [frequencies](mp2-gradients.md#part-e-step-3); [second reading of the sources](mp2-gradients.md#source-fidelity); [closure run](mp2-gradients.md#closure-run), [exit criteria](mp2-gradients.md#exit-criteria) and [what the owner accepted](mp2-gradients.md#owner-acceptance) |
| [`ci.md`](ci.md) | Configuration interaction (M7): symbolic checks, independent determinant verifier, analytic cases, invariances, spin and angular-momentum checks, regressions, integral-file round trip and PySCF comparison |
| [`rdm.md`](rdm.md) | Plan (M8, accepted by the owner on 2026-12-23) and results of parts A, B and C (all reviewed and judged on 2026-12-23) and D, E and F (reviewed and judged on 2026-12-24; M8 closed on 2026-12-24), with the calibration of all rounding checks: independent operator verifier, analytic cases, invariances, conditions, mutations, regressions and bounded PySCF comparison |
| [`cc.md`](cc.md) | Plan (M9, accepted by the owner on 2026-12-24) and results; M9 closed on 2026-12-26: independent determinant verifier, exact cases, invariances, order test of the triples, mutations, published water and CH2 energies, regressions and bounded PySCF comparison; records of parts A to G, closure run and exit criteria |
| [`cc-gradients.md`](cc-gradients.md) | CCSD and CCSD(T) gradients (M11): record of the [exact programs](cc-gradients.md#symbolic) and the [independent verifier](cc-gradients.md#oracle) of part A, plan for parts B to F with its [limits](cc-gradients.md#limits), reviewed, judged and accepted by the owner on 2026-12-30, and results of [part B](cc-gradients.md#part-b-results), [part C](cc-gradients.md#part-c-results) and [both together](cc-gradients.md#part-bc-results), reviewed, judged and accepted by the owner on 2026-12-30, and of [part D](cc-gradients.md#part-d-results) with its [measurements](cc-gradients.md#part-d-measured), likewise accepted, of [part E](cc-gradients.md#part-e-results), [reviewed and judged](cc-gradients.md#review-e), accepted on 2026-12-31, of [part F, step 1](cc-gradients.md#part-f-results), and of its [published values](cc-gradients.md#part-f-published), [reviewed and judged](cc-gradients.md#review-f) on 2027-01-01, acceptance by the owner open; [second reading of the sources](cc-gradients.md#source-fidelity); [closure run](cc-gradients.md#closure-run), [exit criteria](cc-gradients.md#exit-criteria) and [what the owner accepts](cc-gradients.md#owner-acceptance) |
| [`gausslet.md`](gausslet.md) | Done (G0): independent filter, refinement, orthogonality, localization and sampling checks |
| [`gausslet-integrals.md`](gausslet-integrals.md) | Plan and records A–E (G1): map, integrals and Coulomb sum; independent panels, analytic one-dimensional problems, promotion thresholds, bank comparison, exit criteria |
| [`gausslet-product.md`](gausslet-product.md) | Plan and records of parts A to D (G2): elements of the one-body operator and of the interaction against panels and $1/r$, hydrogenic and two-center energies, error of the diagonal rule by complete integrals, rebuild from the exported data, promotion rows, exit criteria, mutations, parts |
| [`gausslet-rhf.md`](gausslet-rhf.md) | Plan and records of parts A to E (G3; C, reference energies, and D, error of the diagonal rule and relaxation, reviewed by AI, corrected and accepted by the owner; E, [shares of the error](gausslet-rhf.md#part-e-record), the same) with the [exit criteria](gausslet-rhf.md#exit-criteria): dense self-consistent oracle, H control, reference energies in separated coordinates, Gaussian and published energies, shares of the error for He, H2, Be and LiH, relaxation, mutations, parts |
| [`gausslet-executable.md`](gausslet-executable.md) | Plan and records of parts A to C (G4): export against a reader without MahoQC code, line data, keys and errors, one calculation in several scalar types, four full systems, regressions, parts with their estimated times |
| [`gausslet-mp2.md`](gausslet-mp2.md) | Plan and records of parts A to D (G5): whole basis by reflections, same functions as a Gaussian calculation, exact and random traces, second step, diagonal rule against finer sites, own reference programs, shares, parts with their estimated times |
| [`gausslet-cc.md`](gausslet-cc.md) | Plan (G6): CCSD of the whole basis by reflections, same functions as `mahoqc-cc`, exact energies of two electrons by own programs, shares, parts with their estimated times; records of parts A to C with the measured shares for He, H2, Be and LiH |

<a id="test-run-time"></a>
## Test run time

Decision record: owner decision of 2026-12-09 on the test run time.

- **Default run.** A plain `ctest` (with `-j8`) is the run of every change. Each
  test takes at most about 30 s and the whole suite at most about 2 min, in
  every configuration, the Debug build with AddressSanitizer and
  UndefinedBehaviorSanitizer included. The owner approved retaining
  `regression:scf-rhf-water-ccpvdz:mpfr-256` in the default suite on
  2026-12-11 as an exception to this target: about 239 s wall in Debug
  with sanitizers, 17.8 s CPU in Release, labelled `slow`
  (see [M3 timings](scf.md#speed-labels)).
  On 2026-12-22 the owner also accepted the tests above the target in the M7
  closure run, because other work loaded the shared host. The exception covers
  that run only; every affected test and its measured time per configuration
  are in the [M7 closure run](ci.md#closure-run).
  On 2026-12-24 the owner accepted the same for the
  [M8 closure run](rdm.md#closure-timing), again for that run only.
  The [M9 closure run](cc.md#closure-timing) also has tests above the target;
  on 2026-12-26 the owner accepted them as an exception for that run only.
  On 2026-12-27 the owner accepted the same for the
  [closure run of the metric step](scf.md#metric-closure) after M9, again for
  that run only.
  The [M10 closure run](mp2-gradients.md#closure-timing) has 41 tests above the target;
  on 2026-12-30 the owner accepted them as an exception for that run only.
  Those of the [M11 closure run](cc-gradients.md#closure-timing) are in its record;
  the exception for that run is open for the owner.
- **Reference data.** Reference data are representative cases, not exhaustive
  grids: every case type of a verification plan is present, with a sample of
  the combinations where there are many, about 1 MB per module.
- **Long checks.** Checks that need longer, such as the self-checks of the
  integral oracles, carry the CTest label `long` and are registered only in a
  build configured with `-DMAHOQC_ENABLE_LONG_TESTS=ON` (default `OFF`), so that
  a plain `ctest` does not run them. They are run before pushes and at
  milestone checkpoints, with `ctest -L long` in such a build, and in CI by two
  jobs that run weekly and by hand
  ([`.github/workflows/ci.yml`](../../.github/workflows/ci.yml)). The two weekly jobs
  cover the default-type long tests and the MPFR long tests of M10 and M11, not the other
  wide-type long tests: these, 27 of M4 to M6, need `ctest -L long` in a local build
  with all types ([last run](cc-gradients.md#closure-long)).
- **Hostile-environment runs.** The second run of a test (above) may compare
  a subset of its reference data.

Tests that predate this decision and exceed the per-test limit are listed in
the records of their modules and are handled separately.
(Amended for the test run-time decision (2026-12-10): they were handled on
2026-12-10, because each exceeded the per-test limit in at least one
configuration. `integrals-boys` reads a representative grid, with the full
grid of its plan as the long check `integrals-boys-full-grid`
([`integrals.md`](integrals.md#boys-function-references));
`system-binary32_adequacy` takes the molecules of up to 125 atoms, with the
whole series as the long check `system-binary32_adequacy-full-series`
([`system.md`](system.md#binary32-adequacy)); `symbolic-boys`,
`symbolic-system`, and `regression-tools-tests` keep every check and were made
faster. The run times before and after are in
[`integrals.md`](integrals.md#test-run-time-2026-12-10).)

On 2026-12-27 the owner added the published ROHF second-order energy of Li3 as
the long check `cc-rohf-mp2-published-li3`
([`mp2.md`](mp2.md#rohf-step-2-published)).
M10, part B2, adds `rohf-response-li3-binary64` for the same determinant
([`mp2-gradients.md`](mp2-gradients.md#part-b2-molecules)),
accepted by the owner on 2026-12-30.
M10, part C, adds 41 long checks of the MP2 gradient against differences of energies
with 512 bits ([`mp2-gradients.md`](mp2-gradients.md#part-c-step-2-tests)). They need
the scalar type mpfr and run weekly in a CI job of their own, `long-mpfr`.
Part D adds two to this job, the derivatives of the energy of NH2 (UHF) with respect to a one-
and a two-electron operator ([`mp2-gradients.md`](mp2-gradients.md#part-d-operators)); the
owner accepted both for this job on 2026-12-29. Part E adds eight
([`mp2-gradients.md`](mp2-gradients.md#part-e-step-3-tests)), accepted by the owner on 2026-12-30.
M11, part D, adds 18 differences of energies of coupled cluster
([`cc-gradients.md`](cc-gradients.md#part-d-slopes)), part F one row of a Hessian
([`cc-gradients.md`](cc-gradients.md#part-f-hessian)) and, by decision of the owner on 2027-01-01,
the printed bond lengths of F2 ([`cc-gradients.md`](cc-gradients.md#part-f-f2-case)).
Part F of M10 [merges tests](mp2-gradients.md#part-f-time), and by decision of the owner on
2026-12-30 46 selected tests of the MP2 gradients with 256 bits, whose twins with 512 bits stay in
the default run, are long checks of this job too, run weekly and at milestone closure, for
their number and not for their length.
