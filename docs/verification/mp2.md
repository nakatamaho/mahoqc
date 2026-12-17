# Verification of conventional MP2

M6, 2026-12-17. [Part A results](#part-a-results) are recorded below;
the remaining work is planned. The
[three policy choices](../notes/mp2/m6-mp2-notes.md#proposals) were approved by the owner on 2026-12-17.
Use the [derivation](../derivations/mp2/mp2.md), [specification](../formulation/mp2/mp2.md)
and [parts A–E](../design/mp2.md). Record results and failures separately
for source fidelity, mathematical correctness and implementation correctness.

## Source fidelity

The [AI second reading](../notes/mp2/m6-mp2-notes.md#second-reading)
records the MEST, Loos and two UHF paper conversions and the 1976 print
check separately from initial metadata. Møller and Plesset (1934) remains
metadata only, **source fidelity pending**. Do not infer agreement from
later papers. Review the independent UHF split, freeze projection and
mask and record any remaining source hold at exit.

## Mathematical checks

Use [verify_mp2.py](../../tools/symbolic/verify_mp2.py) with exact SymPy arithmetic
(MP2-TR-003 implemented; the other checks are planned). Identify
assumptions, equation IDs and transformation in its header. Require exact
zero differences, not floating-point substitutions.

| Transformation | Independent check |
| --- | --- |
| MP2-TR-001: [`MP2-EQ-101`](../derivations/mp2/mp2.md#mp2-eq-101) to [`MP2-EQ-103`](../derivations/mp2/mp2.md#mp2-eq-103) | Match coefficients of a finite Hermitian model through order two with nonzero gaps; solve for reference projection and each orthogonal component separately. |
| MP2-TR-002: [`MP2-EQ-106`](../derivations/mp2/mp2.md#mp2-eq-106) to [`MP2-EQ-004`](../formulation/mp2/mp2.md#mp2-eq-004)–[`MP2-EQ-006`](../formulation/mp2/mp2.md#mp2-eq-006) | Enumerate all four spin labels, impose orthogonality, group antisymmetric permutations and compare coefficients of independent real direct and exchanged symbols; identify spin sets only in the last step. |
| MP2-TR-003: [`MP2-EQ-109`](../derivations/mp2/mp2.md#mp2-eq-109) to [`MP2-EQ-002`](../formulation/mp2/mp2.md#mp2-eq-002) | Expand for two AO rows and distinct rectangular coefficient factors. Compare coefficients of each formal AO entry before imposing permutation symmetry. |
| MP2-TR-004: [`MP2-EQ-110`](../derivations/mp2/mp2.md#mp2-eq-110) to [`MP2-EQ-008`](../formulation/mp2/mp2.md#mp2-eq-008) | Build exact generator tensor products for small groups. Compare the joint fixed-space dimension by elimination with the trace and check projector identities. This verifies examples, not every group. |

## Independent numerical oracles

Plan `tools/reference/mp2-test-values.py` using Python integers, rational
models and `mpmath`, not a port of the blocked calculation. As with the
[M3 paired](../../tools/reference/scf-paired-oracle.py) and [unrestricted](../../tools/reference/scf-uhf-oracle.py)
oracles, keep generation separate from the production path. Record input,
precision, convergence, provenance and a regeneration command per fixture.

1. **A: AO path.** Contract all four AO indices directly for each requested
   MO tuple, no partial transforms, labels or selection rules. Use nonsymmetric
   synthetic tensors for the multilinear kernel and physically symmetric
   ones for energies. Include mixed alpha/beta rectangular blocks, a
   truncated metric, Cartesian and spherical examples. For molecular checks
   use independent [M2 integral oracles](integrals.md), not just M2 production
   values. Also compare at identical rounded AO and MO inputs to isolate
   contraction error from reference error.
2. **B: block path.** For tiny representations solve the stacked generator
   fixed-space equations, not the character sum. For continuous groups use
   infinitesimal generators on each tensor slot summed together, then impose
   mirror or inversion. Generate invariant test tensors by projecting generic
   data with this null space. Compare *all* entries with the dense AO path,
   including predicted zeros and nonzero mixed partners. Check mask closure
   under virtual exchange and distinguish allowed but numerically zero blocks.
3. **C: determinant path.** In a few orthonormal spatial functions build
   fermion operator products by signed bit-string actions (sign from
   occupied predecessors), indexing only fixed-population endpoints to
   compress the solve. Assemble the one- and two-body Hamiltonian
   directly from spatial input, summing electron spins and both orders with
   the one-half interaction factor. Use the full fixed-population sector;
   no production doubles list or spin-energy formula. Form the reference
   vector from minors of the two occupied frames. Construct the auxiliary
   one-body operator from the reference mean field. Verify the reference
   eigenpair and singles decoupling. Restrict frozen occupations by number
   projectors in the chosen orbital frame, not by deleting core interactions.
   On the reference complement solve the projected linear system of
   [`MP2-EQ-102`](../derivations/mp2/mp2.md#mp2-eq-102) and take the
   perturbation expectation with the solution. Resolve the response by
   virtual number operators per spin: counts (2,0), (0,2), (1,1) give the
   three separate contributions. Test unequal spin populations and distinct
   spatial frames with both SS contributions nonzero and unequal, and a
   nontrivial UHF freeze leaving active holes. Compare AA, BB and OS
   separately. This is a tiny oracle, not an M7 production CI solver.
4. **Second check.** For a separated model eigenvalue, diagonalize the
   interpolated Hamiltonian at opposite small couplings. Subtract twice the
   zero-coupling eigenvalue from their sum and divide by **twice** the
   squared step. Follow the reference by overlap. Halve the step and verify
   quadratic error decay where the fourth-order term is nonzero; raise
   precision to rule out cancellation. Record this as numerical evidence.

### Analytic cases and invariances

- Zero electrons, one electron, no virtuals or no active holes: zero in
  each sector. For one RHF occupied and one virtual with gap $d>0$ and
  transition integral $x$, expect $-x^2/(2d)$ entirely opposite-spin.
  The lower eigenvalue of a two-state matrix with diagonal $0,2d$ and
  off-diagonal $zx$ is $d-\sqrt{d^2+z^2x^2}$, giving the coefficient
  independently. Use different gaps for an unlike-spin UHF pair: replace
  $2d$ by their sum. For two alpha holes and two alpha particles and no
  beta electrons there is one same-spin double: squared direct-minus-exchange
  divided by the signed denominator. Set direct equal to exchange to test
  cancellation and choose unequal values to expose a spurious quarter.
- Equal spin frames must reduce UHF to RHF component by component. Exchange
  spin names in a model and swap alpha–alpha and beta–beta. Independently
  flip phases, permute within classes, and rotate exact degenerate active
  levels by orthogonal matrices (including mixing copies). Compare energies,
  not individual entries; compare a rotation mixing species on the dense
  path. A change of occupied projector or frozen projector is not this test.
- Form a direct sum of two noninteracting models with all mixed integrals
  zero. Check each spin energy and total against the fragment sums, then
  mix degenerate fragment partners. Require the combined branch itself
  to qualify, including cross-fragment gaps. Repeat with compatible frozen spaces.
  Include a counterexample where a global count freezes the wrong fragment;
  do not claim additivity for that comparison.

## Implementation acceptance

- **A:** Test each intermediate by direct partial sums. Exercise one-row,
  uneven last and full batches, unequal species sizes, zero-work bypass,
  checked size overflow and both sides of the exact payload limit. Compare
  reported bytes with instrumented live rank-four allocations including
  MPFR mantissas (reserved capacities, not RSS). Include exactly fitting
  and one-byte-short width one, clipped batches and MiB overflow. Confirm
  no disk spill. Compare rectangular intermediate and output bits across
  widths in the same one-thread context.
- **B:** Test all finite M4 families by reusing [M4 group coverage](symmetry.md),
  including a real conjugate pair in C3, C3v with four E factors (rank
  three), cubic and icosahedral partners, both linear groups and O(3).
  Include an odd-parity quartet, nonmatching axial frequencies, a scalar
  pair channel absent from the AO catalogue, and atomic four-p (rank three).
  Use known ranks for large families. Test sorted-key permutation agreement,
  signed endpoint extrema, integer at an endpoint, excessive width, no
  admissible integer and deliberately inconsistent traces; not all
  perturbations are detectable. Exercise nonidentity retained transform,
  truncated overlap with positive dropped weights, omitted finite copies,
  skipped frequencies and Cartesian radial copies. Rotate C3 multiplicities
  with a nonzero imaginary part. Inject impossible label/row mappings.
  Independently enumerate emitted tuple sets and visited prefixes; count
  each edge once and check products, forbidden omissions, allowed row zeros
  and mixed partners. Pair unequal swapped widths with interleaved IDs and
  direct entries in the later leaf. Test equal-species swaps and single OS
  leaves. Instrument concurrent reservations against the plan across widths,
  including width one, paired peak, exact capacity boundaries and no work.
- **C:** Compare actual summed tuples and work counters with independent
  global-ID enumeration, including RHF reuse. Require demonstrable omissions
  in both transformation and summation, and identical component and total
  bits across fitting widths at one thread. Compare the determinant solve,
  rotations, spin interchange and additivity above. Compare symmetry on/off at the same projected geometry, rank,
  occupied and frozen projectors and SCF branch. Check whole nontrivial
  occupations, automatic descent, explicit subgroup and symmetry-broken
  UHF off. Inject a broken spin projector at the library boundary, including
  opposite changes hidden in the total; do not assume an SCF failure or
  equate different roots. With [M4 water](../../regressions/M000004/sym-rhf-water/input.json)
  binary64 set both SCF stopping overrides to 0.1: require SCF success and
  $4r$ below the gap but refusal on measured convergence. Compare defaults,
  tighter controls and a loose request with adequate achieved accuracy.
  Check a resolved frozen cut, full freeze, over-count,
  accidental tie, split multiplet, an inverted fixed occupation, exact zero,
  and values just below, at and above each numerical gate including the
  metric off. Inject nonfinite data, cancellation, subnormals, lost squares
  and quotients. Check the signed denominator invariant even at zero
  numerator. No shifts or fallback.
- **D:** Test default and explicit controls, valid SCF file and archived
  replay, incompatible restart, nonconvergence, ROHF, unknown keys,
  unavailable scalar, malformed limits and late I/O failure. Compare JSON
  units, echo, counts, side-car digests, exit codes, error locations and
  absence of partial calculation results. Replay echoed input with local
  guess copies after removing the original; refuse MP2 output as restart
  and `mp2` in other apps. Combine unreadable restart with bad count versus
  postsolve split to check precedence. Exercise null thresholds, off/C1,
  all-forbidden and empty counts. Run a [hostile subset](README.md#hostile-environment)
  including MPFR, echo and replay. Require executable manual and coverage.
- **E:** Complete cumulative cases, samples and comparisons below, review
  sources and provenance, reread and rerun the entire manual and record
  milestone verification on every page.

### Precision per type

Run binary32, binary64, enabled binary128, MPFR 256 and a higher precision
repeat. Separate fixed-input rounding, SCF stopping and model conditioning.
For fixed input bound a dot of length $q$ by $qu/(1-qu)$ times the absolute
product sum, $u=e/2$, only for $qu<1$ and normal operations without
overflow. Separate three absolute budgets: dense high-precision forbidden
contributions left by rounded AO data in the adapted frame, changes from
frame defects and masking coefficient leakage at fixed AO data, and
rounding of slice formation and the four contractions. Propagate outward
through exchange, squares, division and each compensated operation. Require
strictly positive lower bounds on denominator magnitudes; otherwise the
bound cannot qualify a comparison. Compare absolute errors against these
envelopes, not relative errors near zero. Treat subnormals separately with absolute rounding units;
exercise refusal where specified. Regenerate references with at least twice
the target precision and double again until changes are below one tenth of
the comparison budget, reserving that fraction for oracle uncertainty.

Before fixing constants, preregister a bounded calibration matrix, per-type
absolute budgets, refusal criteria and disjoint holdouts. Include binary32,
near ties, tight and diffuse bases, and matched models with and without a
decoupled +1000 hartree spectator virtual. Compare the global scale against
using only the two boundary energies with the same unit floor, keeping
$r$ fixed for each comparison. This is a calibration contrast, not a runtime
fallback. Include exact-rank controls for the empirical character allowance.
Report pass and refusal counts by reason and component accuracy by type on
calibration and holdouts separately.

For end-to-end runs record gap, canonical defect, condition number, SCF
residual, block counts and component changes on tightening SCF and raising
precision. Check branch identity first. Failure to resolve a budget is a
review hold, not permission to increase a tolerance. Integer and categorical results compare exactly.

## Test cost and registration

Follow the [runtime rules](README.md#test-run-time). Default to tiny exact
generator examples, the compressed fixed-population solve, known ranks
and representative offline-generated fixtures. Measure Release and sanitizer
Debug (ASan/UBSan), including hostile reruns, against about 30 seconds per test
and two minutes for the suite at `-j8`; no inherited M6 exception. Register
heavy sweeps, regeneration, precision doubling and curvature studies only
as opt-in `long` with `MAHOQC_ENABLE_LONG_TESTS=ON`. External runs remain
separate.

<a id="part-a-results"></a>
## Part A results

The [symbolic check](../../tools/symbolic/verify_mp2.py) matched all 64
formal AO coefficients for two AO rows and output shape 1 by 2 by 2 by 1
(MP2-TR-003). This is a finite identity check, not a source rereading.

The [typed test](../../modules/posthf/tests/test_transform.cpp) checks the
[rectangular kernel](../../modules/posthf/src/transform.cpp) at $K=5,6$ with
separate padded spin views, five columns each, and output shape 3 by 2 by
2 by 3. For each intermediate and output it fixes any remaining AO indices
and sums directly over the original nonsymmetric tensor. Inputs are small
integers divided by four. Even the sum of absolute product numerators is
bounded by $6^4\cdot7\cdot3^4<2^{24}$, so the required error is exactly
zero for every type. No rounded oracle or tolerance is needed. The bit
comparison uses IEEE object bytes or MPFR precision, exact finite value
and sign including signed zero.

At $K=5$ three more rectangles use ascending spin-local subsets in
$i,a,j,b$ order: `(01,24,13,4)`, `(01,24,0,4)` and `(023,4,0,24)`
(each digit is one ID). Width two splits the last first-hole list into
`[0,2]` and `[3]`. At every width from full through one, the test requires
complete batch coverage, depth, extent and all four expected parent or AO
identity lists. Per scalar precision this gives 7,636 exact direct comparisons
across all four depths and 24 batch visits, using
[`MP2-EQ-002`](../formulation/mp2/mp2.md#mp2-eq-002) for the output and
partial sums for [`MP2-EQ-109`](../derivations/mp2/mp2.md#mp2-eq-109).

Measured width-one concurrent payload in bytes on this host. The original
rectangles have 207 and 324 slots; the sparse cases above have 199, 162
and 157 respectively.

| Scalar | K = 5 | K = 6 | Sparse 1 | Sparse 2 | Sparse 3 |
| --- | ---: | ---: | ---: | ---: | ---: |
| binary32 | 828 | 1296 | 796 | 648 | 628 |
| binary64 | 1656 | 2592 | 1592 | 1296 | 1256 |
| binary128 | 3312 | 5184 | 3184 | 2592 | 2512 |
| MPFR 256 | 13248 | 20736 | 12736 | 10368 | 10048 |
| MPFR 257 | 14904 | 23328 | 14328 | 11664 | 11304 |
| MPFR 512 | 19872 | 31104 | 19104 | 15552 | 15072 |

In all builds the test reconstructs logical payload, checking each MPFR
precision against the process and using `mpfr_custom_get_size` per element.
It compares the sum against independent shape totals for the clipped width
and the production reservation counter. In sanitizer builds, after reading
all expected values and verifying extents, it also queries ASan for a poisoned
address immediately past each live array at these visits, without dereferencing
it. Inspection found an exact-size `new[]` in the kernel and `delete[]`
before decrement in the [deleter](../../modules/posthf/src/transform.hpp).
A sentinel thrown with four live blocks unwound the counter to zero. These
checks do not independently intercept allocation requests or frees, measure
backend heap usage or RSS, or exclude transient allocations between visits.

All exact comparisons passed. Widths 1, 2 (clipped tail) and 3 gave
identical bits at all four stages, also on a separate inexact run with the
six-row AO data divided by seven. The latter checks reproducibility, not
accuracy. A rank-five diagonal metric model with a dropped sixth row,
permuted spin frames and noncontiguous selections matched the single-entry
AO prediction. Observed peaks equaled the table times the chosen width.
Empty axes bypassed allocation, one byte below minimum failed, one byte
below full selected width two, and overflow of the AO extent or MiB
conversion was refused. Lost products and overflow raised numerical errors
and released the buffers. The path uses no spill storage.

A separate order test isolated each of the four AO dots with unit factors
and selectors on the other axes. At precision $p$ the terms were
$2^{p+1},-2^{p+1},1,0,0$. Each visit returned one as required; reversing
loses the unit under nearest-even rounding. The truncated model required
one visit with 16 outputs.

Full default CTest runs on one host (`-j2`, one OpenBLAS thread), all
passed without skips. Times in seconds; the main process includes MPFR
256 when enabled, with 257 and 512 in separate MPFR-only processes.
All Part A tests were below the 30-second target; these are not `-j8`
suite-budget measurements.

| Configuration | Passed | Suite | Symbolic | Main | 257 | 512 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| GCC sanitizer Debug | 315 | 1276.32 | 0.51 | 0.49 | — | — |
| Clang Release | 315 | 214.64 | 0.57 | 0.01 | — | — |
| GCC all-types sanitizer Debug | 480 | 3085.62 | 0.52 | 1.95 | 1.27 | 1.35 |
| GCC all-types Release | 480 | 380.90 | 0.51 | 0.14 | 0.10 | 0.14 |

Independent scratch mutations used matching GCC all-types controls, which
passed all three invocations in sanitizer Debug and Release. One extra
array element with unchanged accounting failed the ASan tail assertion in
all three Debug invocations. In Release, flooring the MPFR limb count passed
at 256 and 512 but failed live bytes at 257. The remaining Release main
mutants failed as follows:

- Direct AO mismatch: subtracting the first ID for second-hole lookup,
  collapsing first-particle gaps to one, transposing the first two AO
  indices, selecting the first spin for the second hole, swapping both
  spin views, or restarting first-hole lookup locally while retaining IDs.
- Wrong parent IDs: restarting the batch ID list or changing contraction
  order to 0,1,2,3 (zero-based).
- Ascending dot: reversing all AO reductions.
- Batch coverage: omitting the clipped sparse visit; separately, omitting
  the truncated visit failed retained batch coverage.

These AI-assisted review checks used MahoQC materials and review directions
only. No new source-fidelity or external validation evidence. Multi-leaf
scheduling, molecular Cartesian and spherical AO comparisons and end-to-end
checks remain open.

## Part E: regressions, samples and external comparison

Plan [regressions](../../regressions/README.md) under `regressions/M000006/`
using shared geometries and initially STO-3G unless stated otherwise:

| Case | Purpose |
| --- | --- |
| `mp2-rhf-h2` | Single opposite-spin double, linear inversion |
| `mp2-rhf-water`, `mp2-rhf-water-core` | All-electron versus one frozen pair, nonzero same spin |
| `mp2-uhf-li` | Open shell, O(3), independent spin spaces |
| `mp2-uhf-o2` | [M4 geometry and fixed triplet occupations](../../regressions/M000004/sym-uhf-o2/input.json), Dinfh, 9/7, zero AA (one alpha virtual), substantial BB |
| `mp2-uhf-oh`, `mp2-uhf-oh-off` | M4 descent and unconstrained run; record branches separately |
| `mp2-rhf-methane` | Full degenerate finite-group transformation and exchange |
| `mp2-uhf-h` | Empty double space |
| `mp2-rhf-water-bad-core` | Expected out-of-range `invalid_input` at `mp2.frozen_core` |

Li and OH do not exercise substantial SS. Require independent AA, BB and
OS checks for O2, not just the sum. **Open discrepancy:** reported reviewer
and judge O2 OS probes differ by about $5.87\times10^{-7}$ hartree.
Neither is a reference. Reproduce on identical inputs, branch, orbitals,
energies and precision and resolve independently by direct AO contraction
before using any value.

Compare all components, total, reference, active counts, group and masking
diagnostics. Record self-reference commit, scalar and constants; never
regenerate an external value to follow code. Run M0–M6 cumulatively. Plan
self-contained [samples](../../samples/README.md) in `samples/M000006/`:
`mp2-water-all`, `mp2-water-frozen`, `mp2-oh-uhf`, `mp2-methane-blocks`.
Each has a runnable input, geometry and README, no reference values. Time
larger probes under the [test runtime rules](README.md#test-run-time).

Use PySCF only as a separate executable black box through its documented
user interface, following the [M5 protocol](gradients.md#black-box-comparison-plan).
Before running, verify public controls and observables for the installed
version without source links. Record version, invocation, one-thread
binary64 context, explicit matching spherical basis, geometry in bohr,
charge, spin populations, reference type, conventional non-fitted algorithm,
convergence and frozen selections. Start with RHF H2 and water (both core
choices), then UHF Li, OH and O2 where controls permit. For OH align both
spin projectors by **one common spatial rotation**, not independent fits.
Match overlap, occupied projectors, HF energy,
rank and frozen subspaces before comparing correlation and total energies
in hartree. Compare spin components only when separately documented outputs;
mark unavailable observables or unmatched branches **not compared**.
Record limits, differences and discrepancies separately from derivation.
No source, generated intermediates, internals or external test fixtures.
Reduce disagreements to the independent oracles and return to the equations.
