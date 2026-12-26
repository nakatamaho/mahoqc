# Verification of conventional MP2

M6, 2026-12-19. [Part A](#part-a-results), [part B](#part-b-results),
[part C](#part-c-results), [part D](#part-d-results) and [part E](#part-e)
results are recorded below. The owner accepted M6 on 2026-12-19. The size of
an MPFR number was [corrected](#stored-size) on 2026-12-24; that change was
reviewed and judged on 2026-12-24. The [plan for ROHF](#rohf-plan) (M10, part A0) is proposed. The
[three policy choices](../notes/mp2/m6-mp2-notes.md#proposals) were approved by the owner on 2026-12-17.
Use the [derivation](../derivations/mp2/mp2.md), [specification](../formulation/mp2/mp2.md)
and [parts A–E](../design/mp2.md). Record results and failures separately
for source fidelity, mathematical correctness and implementation correctness.

<a id="source-fidelity"></a>
## Source fidelity

The [AI second reading](../notes/mp2/m6-mp2-notes.md#second-reading)
records the MEST, Loos and two UHF paper conversions and the 1976 print
check separately from initial metadata.
The [1934 page-image check](../notes/mp2/m6-mp2-notes.md#mp1934-reading)
by an independent AI second reader on 2026-12-19 gives qualified agreement,
not human sign-off. The scalar shift redistributes the electronic HF energy
between orders zero and one but changes neither the spectral sum (29)
nor the doubles denominator.
Read (40) once per distinct determinant; its pair counting is ambiguous,
not an explicit ordered-sum prefactor. Apparent omissions in (21) and (33)
preclude line-by-line endorsement. This closes the metadata-only hold for
the core result. The spatial spin reductions, frozen-space projection and
symmetry mask rely on the [M6 derivation](../derivations/mp2/mp2.md), not
on the 1934 comparison.

## Mathematical checks

Use [verify_mp2.py](../../tools/symbolic/verify_mp2.py) with exact SymPy arithmetic
(MP2-TR-001 through MP2-TR-004 implemented for finite examples). Identify
assumptions, equation IDs and transformation in its header. Require exact
zero differences, not floating-point substitutions.

| Transformation | Independent check |
| --- | --- |
| MP2-TR-001: [`MP2-EQ-101`](../derivations/mp2/mp2.md#mp2-eq-101) to [`MP2-EQ-103`](../derivations/mp2/mp2.md#mp2-eq-103) | Match coefficients of a finite Hermitian model through order two with nonzero gaps; solve for reference projection and each orthogonal component separately. |
| MP2-TR-002: [`MP2-EQ-106`](../derivations/mp2/mp2.md#mp2-eq-106) to [`MP2-EQ-004`](../formulation/mp2/mp2.md#mp2-eq-004)–[`MP2-EQ-006`](../formulation/mp2/mp2.md#mp2-eq-006) | Enumerate all four spin labels, impose orthogonality, group antisymmetric permutations and compare coefficients of independent real direct and exchanged symbols; identify spin sets only in the last step. |
| MP2-TR-003: [`MP2-EQ-109`](../derivations/mp2/mp2.md#mp2-eq-109) to [`MP2-EQ-002`](../formulation/mp2/mp2.md#mp2-eq-002) | Expand for two AO rows and distinct rectangular coefficient factors. Compare coefficients of each formal AO entry before imposing permutation symmetry. |
| MP2-TR-004: [`MP2-EQ-110`](../derivations/mp2/mp2.md#mp2-eq-110) to [`MP2-EQ-008`](../formulation/mp2/mp2.md#mp2-eq-008) | Build exact generator tensor products for small groups. Compare the joint fixed-space dimension by elimination with the trace and check projector identities. This verifies examples, not every group. |

## Independent numerical oracles

The [part C oracle](../../tools/reference/mp2-test-values.py) uses exact
rational arithmetic. For nonrational extensions use `mpmath`, not a port
of the blocked calculation. As with the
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

### Original part C matrix (historical record)

The implementer attests that the cases and limits, including the extra
sign challenge, were specified before measurement and tolerances were not
changed. Concrete plans and results appear together in one uncommitted
diff, not an independently timed preregistration. Retain the original
criteria and counts as historical evidence, not new confirmation.

Keep the design constants fixed. At 24, 53, 113, 256 and 512 bits use
absolute per-component fixed-input ceilings of respectively 1e-5, 2e-14,
2e-32, 2e-75 and 2e-152 hartree for the following bounded matrix. Require
also the tighter operation-specific envelope; reserve ten percent for
oracle uncertainty. Exact rational controls need no precision extrapolation.

- Calibration: two-level paired reference with hole zero, transition
  integral 1/64, gaps 1/2, half, one and twice the unit-scale design
  resolution. Holdout: integral 1/128, gaps 3/4, three quarters and three
  times that resolution. Cross with absent/present uncoupled +1000
  spectator. For near ties scale the integral by the gap to keep the
  response bounded. Compare global and boundary-only decisions at the same
  measured defect. Demand refusal exactly at or below the design gate.
- Basis stress: paired two-function single-centre normalized s Gaussians,
  exponents (1,64) and (1,1/64); hold out (1,256) and (1,1/256).
  Use the physical overlap with a manufactured stationary one-body
  spectrum (0,1), zero interaction, so the exact correction is zero.
  Require acceptance and no leakage of correlation. This isolates metric
  conditioning, not molecular SCF convergence.
- Character controls: exact scalar parity ranks for even and odd sign
  counts in order two, holding out the corresponding order-four product
  group. Demand exact ranks and no ambiguity. Any unexpected refusal,
  acceptance, component outside budget or unresolved comparison is a
  review hold. Report molecular probes separately from this matrix.

**Original additional fixed-input envelope challenge.**
Use a three-column sign model with one paired hole at zero, particles at
1 and 2, unit metric, signs +,+,−. The transition-pair matrix has diagonal
1/64 and 1/128 and off-diagonal $e$. Perturb the first virtual column by
adding $e$ times each virtual axis. Use the same absolute ceilings as above
for each of the forbidden, frame and arithmetic contributions separately;
require acceptance. This stress case is neither calibration nor a holdout.
Use exact rational arithmetic at the rounded inputs to separate all three
changes and bound the floating-point reduction. Keep the same review rule.

<a id="c-confirmation"></a>
### Supplementary confirmation plan (C-01 and C-05)

Freeze this section through the end marker before new runs. This is a
local prospective check, not independent time certification, a replacement
matrix or a tuning set. Any unexpected outcome or unresolved bound stops
review. At 24, 53, 113, 256 and 512 bits respectively retain absolute
ceilings 1e-5, 2e-14, 2e-32, 2e-75 and 2e-152 hartree per AA, BB and OS;
these are acceptance choices, not derived constants. Reserve 10% for
oracle uncertainty. Use nearest-even arithmetic, $u=2^{-p}$.

**New paired cases.** Identity metric and columns, off, one RHF hole at
zero, no freeze. Put $d=8\sqrt{2u}$ rounded in type. Use gap $D=5/8$
with coupling $x=1/256$, or rounded $D=d/4,5d/4$ with $x=D/256$.
Set the virtual core diagonal to rounded $D+x$, only transition ERI
$(01|01)=x$ and permutations, all other core and ERI entries zero except
an optional uncoupled virtual diagonal +1000. Cross all three with both
spectator choices. Neither ordinary nor near gaps or coupling factors
repeat the original paired sets. No Gaussian, rank or sign case is reused.

Require $D>\max(Ld,4r)$ strictly, with $L=1000$ for spectator, otherwise
one; contrast boundary-only $L=1$ with the same defect measured by
subtracting x from the stored diagonal then comparing with D. No fallback.
Without spectator accept ordinary and upper near, refuse lower near; with
spectator refuse both near and accept ordinary except at 24 bits. All
refusals must be alpha reference gap numerical failures with null location.
Local prediction: four passes per type. Require exact zero AA and BB,
OS $-x^2/(2D)$: compare to $-1/81920$ ordinary or $-D/131072$ near.
Selectors and denominator scaling are exact; one square and one division
cost at most $(2u+u^2)$ times magnitude; single-term reduction exact.
Require target difference at most three u times magnitude (ordinary square
exact, near oracle exact; close subtraction exact), and within 90% ceiling.

**Fixed determinant challenge.** Keep the five-site interaction, levels,
3/2 populations, beta virtual 3–4 rotation, both core choices and exact
signed-action tuples in [part C](#part-c-results). Also check the existing
frozen permutation and unfrozen spin swap. Bound each sector using the sum
of squared absolute AO product sums (combine direct and exchange before
squaring) divided by positive excitation energies. Require this sum below
0.01, 0.03, 0.04 hartree for AA, BB, OS respectively, swapping sectors
with spins; frozen nonempty sectors below 0.001, empty exactly zero.
Allow 17u times these caps through quotient (including input rounding),
4u per compensated level on its absolute inputs, hence 26u overall and
27u including rational conversion for the target comparison. Require
both this bound and the reserved-budget test. Verify caps and bounds with
exact rationals, recover actual binary values for discrepancies against
unrounded truth, and separate rounded-column effects from evaluation.
Keep the sign/leakage check separate.

<!-- end C confirmation plan -->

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

**Correction of 2026-12-24.** The MPFR rows above and the test described next left out one word per number.
The rows are now 14904, 23328, 14328, 11664 and 11304 (256 bits), 16560, 25920, 15920, 12960 and 12560 (257) and
21528, 33696, 20696, 16848 and 16328 (512); see the [record](#stored-size).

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

<a id="part-b-results"></a>
## Part B results

The initial evidence below predates the [part B review fixes](#part-b-review-results).

**Mathematical checks.** [MP2-TR-004](../../tools/symbolic/verify_mp2.py)
checked [`MP2-EQ-110`](../derivations/mp2/mp2.md#mp2-eq-110) on four
planes by exact elimination. The C3 and C3v averages were symmetric,
idempotent and annihilated by the fixed-space constraints, with trace
and nullity 6 and 3 respectively. Summing infinitesimal actions across
slots and imposing a mirror gave dimensions 3, 0 and 1 for frequencies
`1111`, `1114` and `1124`. Two atomic generators gave 3 for four vectors
and 1 for three vectors and a scalar; inversion removed the latter.
These are finite examples, not a proof for arbitrary input.

**Implementation checks.** The [typed adaptation test](../../modules/symmetry/tests/test_species.cpp)
found degrees 0 and 2 in the Cartesian radial example and frequency 2
in both parity sectors after excluding lower frequencies. The
[blocking test](../../modules/posthf/tests/test_blocks.cpp) used final M4
adaptations, including a three-copy C3 unitary with a nonzero imaginary
part, and synthetic invariant AO tensors, not molecular integral values.
The methane model used two s and one p shell on carbon and four vertex s
functions. Catalogue blocks 1 and 4 survived the basis restriction; of
16 ordered candidates only the four with exactly one vector were forbidden.

The dense oracle ran the [part A quarters](../../modules/posthf/src/transform.cpp)
on the original spin columns without species restrictions. It shares the
quarter kernel, not the masking or slice calculation. On these small models
with unit-bounded tensor entries and orthogonal columns the absolute check
used $32\cdot6K^3 e$: six length-K reduction allowances, a factor $K^2$
for the product of column one-norms and the M4 safety factor. This is a
model comparison tolerance, not a certified forward bound. Every predicted
omission was zero within it. The independent global-ID enumeration matched
both the direct domains and the swapped values, including direct tuples in
the second rectangle. The test compared each visited prefix and its extent
once; each entry costs K products. A separate rotated-frame test rejected
leakage into a dropped positive overlap mode.

Observed at width one, including all executed tasks (AA and AB for a
shared frame, AA, BB and AB for the two-frame sign case). Edges count
actual contractions, not species candidates. Payload is the live reservation
counter, not RSS; the independent check sums prefix and paired leaf sizes.

| Model | K | Surviving/candidate | Direct tuples | Edges | Peak bytes, binary64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| D2h, two populated signs | 6 | 8/16 | 45 | 54 | 2656 |
| C3 | 9 | 12/16 | 335 | 55 | 8248 |
| C3v | 9 | 12/16 | 335 | 55 | 8248 |
| Td methane | 9 | 12/16 | 421 | 109 | 8856 |
| Dinfh | 8 | 21/81 | 82 | 98 | 5696 |
| O(3) | 8 | 8/16 | 154 | 58 | 6616 |

At full methane width (3), 49 edges gave the same 421 direct tuples.
Measured peaks in bytes were 13284, 26568, 53136, 212544 and 318816 for
binary32, binary64, binary128, MPFR 256 and MPFR 512 respectively. Exact
fits passed; one byte below the width-one minimum was refused before any
reservation. Empty and entirely forbidden requests needed no payload.

Full registered suites, sequential configurations on one host with one
OpenBLAS thread and CTest `-j2`; times in seconds. Main includes MPFR 256
when enabled. No failures or skips.

| Configuration | Passed | Suite | Symbolic | Blocks main | Blocks 512 |
| --- | ---: | ---: | ---: | ---: | ---: |
| GCC sanitizer Debug | 316 | 1464.83 | 2.36 | 1.12 | — |
| Clang Release | 316 | 173.16 | 2.15 | 0.02 | — |
| GCC all-types sanitizer Debug | 482 | 2772.59 | 2.21 | 6.90 | 5.26 |
| GCC all-types Release | 482 | 369.81 | 2.26 | 0.43 | 0.33 |

Separate all-types Release mutations failed with an unmodified passing
control. Replacing X by B in the pullback failed off-species leakage;
projecting L instead of Y failed the occupied commutator and supplying X
instead of Y failed dimensions. Removing cross-row imaginary mixing failed
reconstruction. Losing the second rectangle failed the pairing check and
incrementing the finite catalogue index failed the typed index check.

The seven existing Release executables matched a Release build of archived
`cc25629` on all 58 regression and 20 sample inputs as supplied (71 successes,
7 errors), including status, JSON with numeric spellings, stderr and hashes
of 149 side-car files. Exclusions: source revision, start and wall times,
and run-specific build and temporary roots. The first comparison omitted
the required output directories for two integral samples; both builds
failed there with different temporary filenames. The complete repeat with
the documented directories produced the counts above.

The [rank implementation](../../modules/posthf/src/rank.hpp) also recovered three
for four icosahedral vectors and refused a damaged trace. Signed endpoint
products, closed endpoints, excessive width, no admissible integer and
nonfinite outward stepping were exercised. The finite character allowance
remains empirical. This AI-assisted work used MahoQC documents, review
directions and MahoQC code only; no other QC implementation was consulted,
copied or translated, and no relevant prior exposure was identified. No
new source reading, external comparison or energy verification is claimed.

### Part B review criteria

- Isolate a lost binary32 product at each coefficient stage; require the
  numerical error and exact indices, including the first loss in the coupled
  probe. Test overflow, zeros, cancellation and surviving subnormals.
- Resolve the retained overlap scale as well as rotation and dropped weight.
  Distinguish a split copy input error from a broken frozen projector with
  invariant total occupation. Check surviving original IDs.
- With fresh finite rank caches bracket the empirical trace expansion and
  reject a wide interval containing zero. Count actual entries against
  independent multiset keys across permutations and spin requests.
- Require same-species mixed rows in all three finite partner models,
  a later direct domain with unequal widths, refusal before any visit or
  reservation, and the full dense and schedule checks on a detected Cinfv
  line (8 of 16 candidates, 148 direct tuples).

<a id="part-b-review-results"></a>
### Part B review results

The [coefficient dots](../../modules/posthf/src/slices.cpp) now check each
product and running sum. The [binary32 probes](../../modules/posthf/tests/test_blocks.cpp)
confirmed that $t=2^{-75}$ squares to zero while $(2t)t$ gives the smallest
positive subnormal. In the coupled probe the first lost product was in
$X^T(SC)$ at (row, original MO, contracted index) `(0,0,1)`. In the
fusion-only probe $L_{r0}=t$ as well as $L_{r3}=t$ for $r=1,2$, so the
first fusion refusal was `(0,0,1)`, not the initially expected `(0,3,1)`.
Setting $C_{r0}=-t$ cancels the former exactly and exposed the latter on
repeat. Independent $SC$ and $U^T Y$ losses were refused at `(0,3,1)`.
Overflow of a product and of a finite-term sum failed separately; genuine
zeros, exact cancellation and a surviving minimum subnormal passed. These
are synthetic arithmetic tests, not physical references or checks inside
diagnostic BLAS or eigensolvers.

The rotated retained frame with overlap weight four reconstructed every
column with the expected IDs, retaining the positive dropped-mode refusal.
Freezing the first plane left IDs 2 and 3. Splitting it failed at
`mp2.frozen_core`; exchanging one partner between planes passed the whole
occupied and reconstruction checks without a freeze but failed specifically
on the frozen projector with it. No energy-based cut was tested.

At each precision the one-class unit trace shifted by 64 spacings at one
recovered rank one; 512 spacings failed. For traces $(1/e,0,1,1)$, the
second interval spans at least $[-128e,128e]$, so multiplying by the first
and the two unit intervals encloses $[-128,128]$. Zero would be the first
admissible integer without the width check. The per-dimension allowance was
between $128e$ and $129e$, not vacuous. All 12 permutations of `1123`
used one actual entry; `1113` added another. The interleaved AA, BB and AB
requests matched a separate multiset count. These probes do not calibrate
the empirical allowance.

Detected H/F with synthetic s,p shells gave Cinfv, frequencies 0 and 1,
no inversion and a positive mirror sign only at zero. With four occupied
columns the independent mask kept 8 of 16 leaves and 148 direct tuples.
The dense values, omissions, prefixes and payload matched: 72 edges at
width one, 44 at two. Width-one bytes were 2880, 5760, 11520, 46080 and
69120 in increasing precision order (24, 53, 113, 256, 512 bits); width two
doubled each. C3, C3v and Td each showed allowed zeros and nonzero entries
with different rows of the same species. The interleaved sign case needed
a direct SS tuple from the later leaf with unequal particle widths.

Full default suites on one host, sequential builds, one OpenBLAS thread,
CTest `-j2`, seconds. All passed without skips. The all-types main includes
MPFR 256; 512 runs separately. The existing regression-tools test took
31.52 seconds in all-types Release; no new long test or timing exemption.

| Configuration | Passed | Suite | Symbolic MP2 | Blocks main | Blocks 512 |
| --- | ---: | ---: | ---: | ---: | ---: |
| GCC sanitizer Debug | 316 | 1191.46 | 2.21 | 1.32 | — |
| Clang Release | 316 | 173.00 | 2.16 | 0.03 | — |
| GCC all-types sanitizer Debug | 482 | 3099.11 | 2.93 | 9.32 | 7.01 |
| GCC all-types Release | 482 | 447.64 | 2.66 | 0.50 | 0.39 |

**Review mutations.** In separate scratch copies of the affected sources,
GCC all-types Debug without sanitizers, the unchanged and restored controls
passed main and MPFR 512. Each fault below was built separately (including
header users); the main test exited 1 in binary32. No build failure or crash
counts as detection.

| Fault | First discriminating check |
| --- | --- |
| Omit S in the pullback | Exact cancellation; running frames first also gave reconstruction defect 0.75 |
| Skip all projector checks; separately keep frozen holes | Missing frozen refusal; wrong active IDs |
| Zero trace expansion; omit sorting; use unit class weights | Shifted C1 rank; permutation cache size; icosahedral rank |
| Use alpha coefficients for both AB factors | Dense leaf value (changing lists too hit reservation first, not used as value evidence) |
| Admit equality at SS batch cutoff; charge one unequal leaf | Prefix coverage; deliberate edge visit on short payload |
| Disable SC or fusion range checks separately | Missing respective range refusal |
| Disable Y or L range checks separately | Wrong first failure: fusion instead of the required earlier stage |
| Skip split validation; omit width gate | Projector failure instead of input error; wide finite case accepted |
| Inject Cinfv inversion | Typed descriptor |
| Replace C3, C3v or Td tensor individually by a scalar-only invariant | Missing same-species mixed partners |
| Order away later unequal-width direct tuples; omit their traversal separately | Later-domain assertion; tuple coverage |

An extra change to the **test** selecting equal widths instead also passed:
BB supplies such a tuple. Swapping only the first two alpha virtual species
removed the unequal-width witness while preserving BB and failed the intended
check. The initial B controls were also repeated: using B for X failed
leakage with frames first, projecting L or X failed the occupied commutator
or dimensions, dropping imaginary mixing failed reconstruction, and losing
the paired leaf or shifting catalogue indices failed the corresponding
structural checks. These are AI-assisted implementation checks, not new
source or energy evidence.

A fresh all-types GCC Release archive comparison against `cc25629` matched
all seven existing programs on the stored inputs, including required output
directories: 58 regressions (51 successes, 7 errors), 20 successful samples,
149 side-car SHA-256 hashes. Compared exit status, stderr and JSON including
number spellings, excluding only source revision, start and wall times and
run-specific build and temporary roots. This checks compatibility, not
external scientific accuracy.

<a id="part-c-results"></a>
## Part C results

### Determinant and reduction checks

[Symbolic verification](../../tools/symbolic/verify_mp2.py) matched both
first-order orthogonal components and the first- and second-order reference
projections for a three-state real symmetric model. The spin check matched
all sixteen assignments, identifying the two sets only for the last
closed-shell pairing. These are finite checks, not a source rereading.

`python3 tools/reference/mp2-test-values.py` assembled the full 100-state
sector of five sites with populations 3/2 by signed fermion actions. The
occupied frames are coordinate columns, so only one minor is nonzero.
Every interaction has four different indices: the occupied contractions
vanish, leaving the input diagonal one-body operator as the mean field.
The reference was isolated, the Hamiltonian symmetric and all reference
singles zero. With the reference removed, the exact projected solve is
diagonal in site determinants; there is no enumeration of doubles in
this oracle. The [typed comparison](../../modules/posthf/tests/test_energy.cpp)
rotates the beta virtual pair by a 3–4–5 rotation. The rational responses
by virtual number were:

| Frozen per spin | AA | BB | OS |
| --- | ---: | ---: | ---: |
| 0 | −731/286720 | −223/24576 | −7099/430080 |
| 1 | −1/5120 | 0 | −1/5120 |

The independent paired two-state curvature probe (`--curvature`) followed
the reference by overlap at positive and negative steps. At steps 1/256,
1/512 and 1/1024 the errors from the exact −1/32 coefficient were
7.45057704421e-9, 1.86264492719e-9 and 4.65661273430e-10 hartree at
both 128 and 256 bits to the digits shown. Both ratios agreed with four
within the square of the largest step. This is numerical evidence only.

The sign model with two noninteracting fragments and four holes per spin
kept 8 of 16 ordered candidate leaves. Independent global IDs generated
the expected terms and prefix sets. The observer counted actual insertions
into hole sums and measured each contracted extent; the counts below are
entries (eight products each), not distinct species. Both widths gave
identical bits for AA, BB, SS, OS, correlation and total, with one BLAS
thread. RHF executed no BB stream.

| Reference | Summed / eligible | Fourth entries, width 1 / 2 | Dense fourth entries |
| --- | ---: | ---: | ---: |
| RHF | 148 / 292 | 192 / 224 | 512 |
| UHF | 168 / 328 | 256 / 320 | 768 |

Spin interchange swapped the unequal responses. Phase reversal and a
hole permutation carried the frozen IDs to alpha 2 and beta 0 without
changing the frozen result. Additivity held with compatible frozen and
unfrozen projections, including after mixing degenerate fragment partners.
Moving both lowest holes onto the same fragment instead selected IDs 0
and 1, not the one-per-fragment freeze. Opposite occupied–virtual rotations
cancelled the off-diagonal total density but failed the alpha projector;
restoring alpha alone exposed the beta failure.

The [typed tests](../../modules/posthf/tests/test_energy.cpp) used adjacent
representable values on both sides of equality. Energy change, orbital
gradient, both resolution- and defect-dominated reference gaps, cut and
signed denominator rejected equality; metric off, projector, off-species
and reconstruction norms accepted it. The latter three use isolated
single-entry injections, not new physical group actions. The denominator
probe used zero coupling. Binary32 exact cancellation and a surviving
minimum subnormal passed; nonfinite data, overflow and both losses to zero
failed. The fixed O2 occupation exposed a real split-copy cut.

### Calibration and holdouts

Counts below include two Gaussian metric controls per set, not the two
separate rank checks. Each refusal was the pre-freeze reference gap;
no other reason occurred. Local counts cover only the paired gap models
(8 calibration, 6 holdout). The spectator raised the global scale but did
not enter the boundary scale. At 24 bits it even excluded the ordinary
1/2 and 3/4 gaps. No fallback or margin change was made.

| Bits | Calibration pass / refuse | Local pass | Max absolute AA, BB, OS discrepancy | Holdout pass / refuse | Local pass | Max absolute AA, BB, OS discrepancy |
| ---: | ---: | ---: | --- | ---: | ---: | --- |
| 24 | 4 / 6 | 4 | 0, 0, 0 | 4 / 4 | 4 | 0, 0, 0 |
| 53 | 5 / 5 | 4 | 0, 0, 0 | 5 / 3 | 4 | 0, 0, 0 |
| 113 | 5 / 5 | 4 | 0, 0, 0 | 5 / 3 | 4 | 0, 0, 0 |
| 256 | 5 / 5 | 4 | 0, 0, 0 | 5 / 3 | 4 | 0, 0, 0 |
| 512 | 5 / 5 | 4 | 0, 0, 0 | 5 / 3 | 4 | 0, 0, 0 |

These zeros are differences from the **target-rounded** analytic values,
not exact real arithmetic claims. The accepted near ties have transition
integral equal to the rounded gap divided by a power of two. Cancelling
one gap gives a representable oracle. For the ordinary 3/4 holdout the
only oracle rounding is the reciprocal, followed by exact power-of-two
scaling. Its uncertainty is bounded by one unit roundoff times the exact
magnitude, below the reserved tenth at each precision. The other ordinary
case is dyadic. The contraction dots have one nonzero term with unit
selectors. A square and division each cost at most one relative rounding
unit; zero spectator terms and merging a single nonzero hole add no error.
All admitted denominators are at least twice the positive input gap in
magnitude. The two scalar parity controls per set returned 1 and 0 at all
five precisions. Reciprocal ratios give the identical normalized overlap
$(2\sqrt{t}/(1+t))^{3/2}$, so the two Gaussian controls per set are
not distinct conditioning stresses or measurements of realistic basis error.

In the additional sign challenge the [rational calculation](../../tools/reference/mp2-test-values.py)
separates the dense response using the given columns from that using only
matching species coordinates, then removes the two forbidden terms.
All columns of the adaptation are selectors. The fused coefficient is
exactly $1+e$ in its own species; the contaminating $e$ in the other is
removed. The remaining denominators have magnitudes 2 and 4. The first
nontrivial contraction is exact power-of-two scaling; the next drops the
quadratic term in $(1+e)^2$. The square rounds once more. The oracle
propagates both errors with exact rationals and verifies that the two
increments and sum are representable in a common spacing, so neither
compensated update nor the one-hole merge adds error. No numerical
precision extrapolation is needed for these exact bounds. Rounded display
of the absolute changes and arithmetic upper bound, hartree:

| Bits | Frame | Forbidden | Rounding bound |
| ---: | ---: | ---: | ---: |
| 24 | 5.944e-16 | 9.474e-15 | 1.041e-17 |
| 53 | 2.062e-33 | 3.287e-32 | 3.611e-35 |
| 113 | 1.552e-69 | 2.473e-68 | 2.717e-71 |
| 256 | 1.248e-155 | 1.989e-154 | 2.185e-157 |
| 512 | 9.307e-310 | 1.483e-308 | 1.630e-311 |

### Fresh references

The [context test](../../apps/scf/tests/mp2_reference.cpp) stopped before
publication. It ran the water comparison on the same projected geometry
and AO data with fresh off solves, checking rank, occupied density, frozen
projector, HF and frozen MP2 energies. With both stopping controls 0.1,
SCF succeeded, $r=0.02909179945$ and gap 0.9961745911 hartree. Despite
$4r$ below that gap, the achieved absolute change 0.01693682405 failed
the 4.800341815e-12 limit. A fresh off solve initialized from the converged
occupied frame passed with those same loose requests. Tightening both
controls to 1e-13 on the C2v branch changed each SS component by about
7.3e-17 and OS by 8.4e-15 hartree. The requested C1 solve retained all
work. OH descended to C2v; the off solve is reported separately, without
asserting a common transverse orientation.

| Solve | Bits | Rank | Overlap condition | Alpha gap | Defect | Last residual | Kept / candidate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Water | 53 | 7 | 5.602 | 0.993992 | 1.15e-12 | 1.36e-12 | 10 / 36 |
| Water tight | 53 | 7 | 5.602 | 0.993992 | 1.88e-14 | 1.91e-14 | 10 / 36 |
| Water C1 | 53 | 7 | 5.602 | 0.993992 | 7.63e-13 | 8.44e-13 | 1 / 1 |
| OH descent | 53 | 6 | 4.287 | 1.040369 | 9.03e-12 | 4.91e-12 | 3 / 14 |
| OH off | 53 | 6 | 4.287 | 1.040369 | 9.04e-12 | 4.91e-12 | 1 / 1 |
| O2 | 53 | 10 | 4.697 | 1.104469 | 5.43e-13 | 2.88e-13 | 10 / 38 |
| O2 | 113 | 10 | 4.697 | 1.104469 | 1.48e-31 | 8.11e-32 | 10 / 38 |

<a id="oxygen-resolution"></a>
### O2 historical inference and identical-input comparison

For the [fixed M4 triplet](../../regressions/M000004/sym-uhf-o2/input.json)
the reported approximate BB −0.04581302 and OS −0.05044573 are consistent
with binary64 BB and binary32 OS. This is an inference, not a precision-tagged
transcript. The original arithmetic and provenance of the pair are not
established. Neither number is a fixture.

At each precision the library and independent check borrowed the **same**
Dinfh 9/7 solve, orbital energies, coefficients and projected AO tensor.
The latter contracted four AO indices literally without any A/B kernel,
mask or exchange pairing, summing ordered SS with the quarter. AA was zero
in both paths. The table gives hartree, with extra digits to show the
fixed-input difference. The 113-bit test is `mp2-oxygen-113` in long builds.

| Bits | Path | BB | OS |
| ---: | --- | ---: | ---: |
| 53 | Direct | −0.04581301760675325 | −0.05044631675781404 |
| 53 | Library | −0.04581301760675327 | −0.05044631675781412 |
| 113 | Direct | −0.0458130176067543344201019829258424967 | −0.0504463167578202657997919038961547350 |
| 113 | Library | −0.0458130176067543344201019829258424847 | −0.0504463167578202657997919038961546327 |

On raising precision the fixed-occupation branch retained rank 10 and
HF near −147.6339227503826 hartree. BB changed by about 1.1e-15 and OS
by 6.1e-15 hartree including the SCF change. These are implementation
cross-checks at shared M2 inputs, not independent molecular integrals or
external validation. Neither earlier probe is a reference.

### Registered suites

Sequential configurations on one host, builds `-j4`, CTest `-j2`, one
OpenBLAS thread. Times in seconds. All default tests passed in these runs;
the last three columns are the new library tests. These are not suite
budget measurements at `-j8`.

| Configuration | Passed | Suite | Energies | Energies 512 | Fresh solves |
| --- | ---: | ---: | ---: | ---: | ---: |
| GCC sanitizer Debug | 318 | 1650.06 | 0.74 | — | 6.37 |
| Clang Release | 318 | 270.64 | 0.03 | — | 0.14 |
| GCC all-types sanitizer Debug | 485 | 4209.96 | 5.78 | 4.55 | 6.58 |
| GCC all-types Release | 485 | 618.21 | 0.25 | 0.14 | 0.16 |

The initial GCC sanitizer run failed only scalar rules (317/318).
After correcting the type declarations and exceptional-value construction,
the full repeat passed. Clang then flagged unused internal provenance
helpers in the test driver. The molecular test now checks the basis data
record; that test and scalar rules passed again in GCC sanitizer Debug
(6.21 seconds for the molecular test), before the Clang rebuild and the
remaining full suites. The long oxygen and oracle probes were invoked
individually, not included in the counts.

### Compatibility and mutation probes

A GCC all-types Release build from `git archive 01b1680` matched all seven
existing programs on the 58 stored regressions (51 successes, 7 errors)
and 20 samples (all successful). Compared exit status, stderr, JSON including
number spellings and hashes of 149 side-cars. Excluded source revision,
start and wall time and build- and temporary-directory roots only.

With Clang and the two native types the unmodified scratch control passed.
The wrong denominator sign failed the signed invariant. Dropping exchange
turned exact cancellation into a lost quotient. Swapping AA and BB failed
the determinant response; doubling the reused RHF component failed paired
reduction. Allowing a zero separation to split a degenerate level and,
separately, allowing a separation equal to the positive frozen gate each
missed a required refusal. Rejecting equality at the metric bound refused the exact boundary. Removing
the lost-square and lost-quotient guards separately missed the respective
range refusals. Each mutant compiled and exited 1. An earlier interrupted
compiler run during test editing is not counted as mutation evidence.

<a id="c-review-results"></a>
## Part C review results

The [supplementary section](#c-confirmation) was saved locally before
execution over `01b1680` plus uncommitted C. SHA-256 of its UTF-8 lines
from the explicit anchor through the end comment, both inclusive with LF:
`465791c8400445177aa26f5d6ec5305341e21177b8b6ff5033b047b4af9fe45d`.
This identifies the plan, not an independent timestamp. First runs in
GCC all-types Release passed. Reproduce with one OpenBLAS thread from the
repository root, using a writable temporary directory for the two logs:

```bash
b=build/pi-full-release
"$b/modules/posthf/test_mp2_energy" > "$TMPDIR/main.log"
"$b/modules/posthf/test_mp2_energy" 512 > "$TMPDIR/512.log"
python3 tools/reference/mp2-test-values.py --curvature "$TMPDIR/main.log" "$TMPDIR/512.log"
python3 tools/symbolic/verify_mp2.py
"$b/apps/scf/test_mp2_reference" "$PWD/regressions"
"$b/apps/scf/test_mp2_reference" "$PWD/regressions" 113
```

### Supplementary paired matrix only

All refusals were alpha reference gaps, including the binary32 ordinary
spectator case. No other refusals. Local is a contrast only. Max absolute
errors in hartree against the exact response at the stored gap:

| Bits | Global pass / refuse | Local pass / refuse | AA | BB | OS |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 2 / 4 | 4 / 2 | 0 | 0 | 1.819e-13 |
| 53 | 3 / 3 | 4 / 2 | 0 | 0 | 6.7763e-22 |
| 113 | 3 / 3 | 4 / 2 | 0 | 0 | 5.8775e-40 |
| 256 | 3 / 3 | 4 / 2 | 0 | 0 | 2.6355e-83 |
| 512 | 3 / 3 | 4 / 2 | 0 | 0 | 2.2761e-160 |

Every accepted near response was exact. For the ordinary case conversion
costs at most $u/81920$, below the reserve. The analytic magnitude never
exceeds $1/81920$, so the three-unit comparison fits even allowing rounding
of its bound. All admitted excitation magnitudes are at least $2D>0$.

### Fixed-input determinant error analysis

The [rational tool](../../tools/reference/mp2-test-values.py) checks both
compiled fixture rows **after** the signed-action solve. A separate literal
AO expansion checks the scale, not the determinant truth. In each unique
SS or alpha-first OS term let A be the sum of absolute products in the
ideal expansion, **adding** exchange's absolute sum where present. Let H
be the sum of $A^2/|\Delta|$ in that sector. The tool verifies the frozen
plan's strict caps directly. Phases, hole permutations and spin interchange
only reorder these scales. All gaps and sums are small exact integers;
$2\le |\Delta|\le10$. Off uses the columns directly, so no adapted slice
arithmetic, discarded frame entries or forbidden contributions occur.

Both occupied contractions are signed selectors. A particle is a selector
or has two entries. The 3/5 and 4/5 input divisions each round once per
rotated factor. In each particle dot a path has at most one product and one
addition of nonzero terms; other operations are exact. Thus each ideal AO
product carries at most six roundings including input formation. Subtracting
exchange adds one, so the absolute amplitude error is at most
$A((1+u)^7-1)$ even under cancellation. Squaring and dividing give absolute
error at most $((1+u)^{16}-1)A^2/|\Delta|$, below $17u A^2/|\Delta|$ for
nonzero A. For the rounded-column comparison remove the two input roundings
and use absolute sums at most $(1+u)^2 A$; the same cap suffices. Input
formation alone costs at most $((1+u)^4-1)H$ by the same expansion.

All absent paths multiply exact zeros. The only two-rotation SS pair with
both particles in the plane has direct and exchanged numerators
$5(3^2)-2(4^2)$ and $2(3^2)-5(4^2)$ over 800. Other nonempty paths have
selectors or a single rotated factor per product, with the unrotated AA
exchange difference also nonzero. Nonzero intermediate amplitudes are at
least 1/800 in ideal magnitude, with A below one; no near-range product
or quotient occurs. In particular nonzero rounded terms exceed $2^{-24}$
in magnitude and are below one. Sums and differences remain on a lattice
no finer than $2^{-24-p}$, normal even at 24 bits. Empty frozen BB has no
double. These are model-specific arguments.

For either compensated level write T for the sum of absolute input terms,
including zero updates. There are at most 18 updates per hole (also after
spin swap), at most three on merge. For old sum v and correction c write
$y=t-c+f$, $v'=v+y+h$, recovered increment $v'-v+j$ and
$c'=h+j+k$, where f, h, j, k are the four local rounding errors in order.
For $u\le2^{-24}$ induction gives $|v|\le2T$, $|c|\le5uT$:
$|y|\le1.001T$, $|h|\le3.01uT$, $|j|\le1.01uT$ and
$|k|\le5u^2T$; summing increments bounds every partial sum by
$T+18(5+1.01+3.01)uT<1.001T$. More sharply, the sum of absolute y values
is at most $(1+u)(1+90u)T$. Thus the sums of absolute f and j errors are
each below $1.01uT$ (for j include the 18 h errors), and the last h is
below $1.01uT$ by the same partial-input bound including the last y.
Telescoping cancels every earlier h against the next correction. Only
all f, earlier j and k, and the last h remain: error below $4uT$ for
positive T, exactly zero otherwise. Applying this twice, including the
rounded hole totals, gives $((1+17u)(1+4u)^2-1)H<26uH$ for positive H.

Integer tuple entries are exact. One division costs at most u times the
absolute rational, within the reserved tenth. The typed check uses 27u
times the sector cap including conversion. The compared nonzero values
are within a factor two (even the smallest nonzero rational exceeds
0.00019), so subtraction is exact. Rounding the comparison limit once is
covered by the slack from 16 to 17 and the two reductions (combined factor
below 25u before conversion using the exact power bound). The rational
audit independently checks unrounded discrepancies against 26u times the
caps. Largest 27u cap by precision: 6.438e-8, 1.200e-16, 1.041e-34,
9.328e-78, 8.056e-155 hartree (rounded up), each below 90% of its ceiling.

Absolute discrepancies in hartree from exact binary transcripts, rounded
for display. Each triple is AA, BB, OS. Left compares to the signed-action
rational, right to exact evaluation on the stored columns. The per-row
bound for both triples is $26\cdot2^{-p}$ times (0.01, 0.03, 0.04) or
(0.001, 0, 0.001) hartree respectively.

| Bits | Core | Ideal | Stored columns |
| ---: | ---: | --- | --- |
| 24 | 0 | 8.648e-11, 3.1044e-10, 9.2245e-10 | 8.648e-11, 1.7462e-10, 5.1566e-10 |
| 24 | 1 | 2.9104e-12, 0, 1.7462e-11 | 2.9104e-12, 0, 8.1491e-12 |
| 53 | 0 | 4.9564e-20, 1.1565e-18, 5.2868e-19 | 4.9564e-20, 7.0473e-19, 9.0753e-19 |
| 53 | 1 | 1.0842e-20, 0, 1.0842e-20 | 1.0842e-20, 0, 2.1684e-21 |
| 113 | 0 | 4.299e-38, 1.0031e-36, 4.5855e-37 | 4.299e-38, 6.1126e-37, 7.8716e-37 |
| 113 | 1 | 9.404e-39, 0, 9.404e-39 | 9.404e-39, 0, 1.8808e-39 |
| 256 | 0 | 1.9277e-81, 4.498e-80, 2.0562e-80 | 1.9277e-81, 2.5301e-80, 7.9502e-80 |
| 256 | 1 | 4.2169e-82, 0, 4.2169e-82 | 4.2169e-82, 0, 9.2771e-82 |
| 512 | 0 | 2.4972e-158, 3.8846e-157, 5.1054e-157 | 2.4972e-158, 2.1851e-157, 1.0196e-156 |
| 512 | 1 | 3.6418e-159, 0, 2.1851e-158 | 3.6418e-159, 0, 1.0197e-158 |

The permuted and spin-reversed comparisons also passed those bounds with
sectors relabelled. SS, correlation and HF plus correlation were checked
in addition order with HF −8. Fragment rotations test invariance; the
molecular direct sums are shared-input diagnostics. Neither supplies this
bound or a general forward-error guarantee.

### Isolated library checks

The [typed test](../../modules/posthf/tests/test_energy.cpp) shifts only
alpha's reported energy by one eighth of the unit-scale gate in the beta
boundary probes. Thus alpha passes, its defect cannot set g, and the beta
boundary alone straddles equality. A tied alpha cut and full freeze still
leave the beta reference check first. Separate single-spin defects of 1/8
set g to 1/2 in either order. Asymmetric half/double stopping requests use
[M3 defaults](../design/scf.md#thresholds) independently. The two-alpha
case gives zero or $-(3/8-1/8)^2/4=-1/64$; the unlike pair gives
$-(1/4)^2/(3/2+5/2)=-1/64$. The equal-frame comparison includes all six
energies and nonzero HF.

For compensation only diagonal transition pairs survive. In ascending ID
order start at −1/2, then add eight negative increments, in one hole or
as separate hole totals. With coupling $2^{-\lfloor(p+2)/2\rfloor}$ and
gap one for odd p, one half for even p, each magnitude is $2^{-p}/4$,
a quarter of the outward spacing. All products and quotients are exact.
Zero terms leave the quarter-step residual recoverable; nearest-even ties
carry at most half a spacing. Each four increments reach the next exact
spacing, so require $-1/2-2^{1-p}$, not the naive −1/2.

<a id="part-d-results"></a>
## Part D results

The [manual example](../manual/mahoqc-mp2.md) on GCC sanitizer Debug
returned HF −1.1167143251757694, opposite spin −0.013157870046229422,
same spin zero and corrected total −1.1298721952219988 hartree. The
single ordered H2 block used width one and 120 bytes. This checks the
published fields, not the physical accuracy of the energy.

In the [executable test](../../apps/mp2/tests/test_mp2.py) the triplet
three-hydrogen cation had two occupied alpha orbitals of opposite parity
and two even virtuals. The single candidate was forbidden, with no
transformation, payload or denominator test. Atomic H had no candidates.
A neon cut after three occupied columns split the alpha multiplet. With
an unreadable guess this cut instead reported the file error, whereas
six frozen columns still failed at `mp2.frozen_core`.

### Application runs

One default CTest pass per configuration, sequential builds at `-j4`,
CTest at `-j2`, nice 19 and one OpenBLAS thread on a shared host. Times
are wall seconds; the last three columns are the new executable tests.
No timeout or skip occurred.

| Configuration | Passed / total | Suite | Contract | Replay | Hostile |
| --- | ---: | ---: | ---: | ---: | ---: |
| GCC sanitizer Debug | 320 / 321 | 2833.14 | 10.57 | 4.38 | 5.19 |
| Clang Release | 321 / 321 | 193.11 | 0.49 | 0.24 | 0.26 |
| GCC all-types sanitizer Debug | 488 / 488 | 3441.59 | 11.24 | 12.25 | 11.92 |
| GCC all-types Release | 488 / 488 | 463.34 | 0.70 | 0.71 | 0.77 |

The first suite failed only `scalar-rules` on four deduced types in the
[application](../../apps/mp2/main.cpp). After making the types explicit,
the rebuilt Debug target passed the checker and all three executable tests
(4/4, 10.60 s); the whole suite was not repeated. During test development,
the H2 check initially overlooked the existing constrained-SCF warning and
the inline triplet shells were not in atom order. The corrected checks
compare the HF results, thresholds and warnings with `mahoqc-scf` and use
atom-ordered shells.

Replay covered binary32 RHF and binary64 UHF, plus binary128 RHF and
256-bit MPFR UHF when built. It checked local starting copies byte for
byte, checked all file digests, removed the SCF archive and compared the
replayed output outside `run`, retaining JSON number tokens. The
[hostile subset](README.md#hostile-environment) also compared with a
clean-environment replay. A damaged local copy was refused. Neither the
SCF nor MP2 program accepted MP2 output as a restart file.

### Compatibility and mutation checks

All seven earlier programs matched an all-types GCC Release build of
`git archive 02b39a8` on the 58 regression inputs as stored (51 successes,
7 errors) and 20 samples (all successful). Exit status, stderr, stdout
bytes and digests of 149 side-cars matched after excluding only source
revision, start and wall time and different build and scratch roots.
Input v2 and output v3 did not change.

The Clang scratch control passed. Seven separately compiled mutants each
failed the contract test: ROHF located at `method` rather than `method.name`,
control validation moved after solve (missing restart won over excessive
count), omitted default `memory_mib`, `mahoqc-system` opting into `mp2`,
`results` on nonconvergence, dimensionless correlation and transformed
count written as forbidden count. These are application checks, not an
independent molecular oracle or external validation.

### Part D review checks

The binary64 contract distinguished the active occupied/virtual counts
for atomic H (alpha 1/0, beta 0/1) and linear doublet H4+ (2/2, 1/3).
For H4+, alpha–alpha was negative and beta–beta was zero.
H2 retained both 0.1 SCF overrides but reported the tighter defaults for
MP2. Its metric allowance matched the [two-AO gate](../design/symmetry.md#arithmetic-gates).
With a valid Ne file restart, the alpha split at boundary 3 left the new
directory empty and returned no results.

On all-types GCC Release, scratch contract and replay controls exited 0.
Each injected fault below made the indicated test exit 1. These were
changes to observed output or files, not production defects.

| Injection (separate runs unless combined) | Detecting check |
| --- | --- |
| Copy alpha selection to beta, alone or together with alpha–alpha to beta–beta | Atomic H beta counts |
| Copy only alpha–alpha to beta–beta; swap both spins' `gap` and `freeze_gap` | H4+ zero beta–beta; H4+ null cuts, respectively |
| Add `extra: 1` to `results.mp2`, `alpha`, `beta` or `blocks` | Exact member sets |
| Replace `mp2_metric` with `mp2_resolution`; replace each loose H2 MP2 minimum separately with its SCF override | H2 arithmetic allowance; corresponding default |
| Set total density SHA-256 to 64 zeros | Contract HF comparison and replay digest recomputation |
| Publish the starting coefficient copy on Ne failure | Unchanged directory in `invoke` |

One default suite per build at `-j2`, nice 19, one OpenBLAS thread and
German decimal-comma locale for hostile tests. Times are wall seconds.
No skips, disabled tests or timeouts. Both all-types builds included
256-bit MPFR in replay and hostile mode.

| Configuration | Passed / total | Suite | Contract | Replay | Hostile |
| --- | ---: | ---: | ---: | ---: | ---: |
| GCC sanitizer Debug | 321 / 321 | 1595.73 | 10.87 | 3.97 | 4.94 |
| Clang Release | 321 / 321 | 241.64 | 0.72 | 0.28 | 0.29 |
| GCC all-types sanitizer Debug | 488 / 488 | 3628.73 | 11.28 | 10.80 | 12.40 |
| GCC all-types Release | 488 / 488 | 420.16 | 0.63 | 0.63 | 0.71 |

Repeating the archive comparison above against `02b39a8` found no
differences across seven programs, 58 regressions
(including seven expected errors), 20 samples and 149 side-cars. M4 accounted
for 19 inputs and 44 files; M5 for 12 inputs and 43 files.

<a id="part-e"></a>
## Part E: regressions, samples and external comparison

The [M6 cases](../../regressions/M000006/README.md) use shared geometries,
neutral systems, spherical STO-3G and binary64:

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

The [reference producer](../design/regression-harness.md#self-reference) was
a clean GCC 15.2.0 Release build of `7bcdd08`, CODATA2022, one thread.
`tools/update-reference.py` wrote nine archives and 33 side-cars; the
population error stores no output. These detect changes only. For HF, AA,
BB, SS, OS, correlation and total use absolute differences in hartree:
zero for structurally empty sectors and otherwise 1e-10 (about seven
binary64 SCF residual thresholds for solver and reduction variation, not
a forward bound). Check retained rank, active counts, all five block
fields, frozen IDs and [group and occupation fields](../../tools/mahoqc_regression/symmetry_checks.py)
exactly. OH with descent kept 3/14 candidates; off kept 1/1. These are
separate runs, not a claim that the transverse orbitals coincide.

Li and OH do not exercise substantial SS. For O2 the separate archived
AA, BB and OS values agree with the 53-bit library row of the
[part C direct AO comparison](#oxygen-resolution); the earlier estimates
are not fixtures. The four [samples](../../samples/M000006/README.md)
use local XYZ files, with no references. The frozen-water sample exercises
explicit opt-in to `mp2` in the [sample reader](../../modules/io/tests/check_input.cpp).

### Runtime and cumulative coverage

[Speed measurements](../design/regression-harness.md#measuring-the-speed),
2026-12-19: Core i5-9600, GCC 15.2.0 Release with binary128 and MPFR,
OpenBLAS 0.3.32, one thread, nice 19, one-minute load 9.44–9.98.
Separate timing registration using the [CTest harness](../../cmake/MahoqcRegression.cmake)
with the archive executable and current cases and tools. User plus system
CPU seconds including children, three isolated `-j1` measurements each:

| Case | Run 1 | Run 2 | Run 3 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| `mp2-rhf-h2` | 0.16 | 0.14 | 0.14 | 0.16 |
| `mp2-rhf-methane` | 0.19 | 0.22 | 0.20 | 0.22 |
| `mp2-rhf-water` | 0.17 | 0.17 | 0.18 | 0.18 |
| `mp2-rhf-water-bad-core` | 0.18 | 0.15 | 0.13 | 0.18 |
| `mp2-rhf-water-core` | 0.16 | 0.22 | 0.21 | 0.22 |
| `mp2-uhf-h` | 0.20 | 0.19 | 0.15 | 0.20 |
| `mp2-uhf-li` | 0.16 | 0.17 | 0.16 | 0.17 |
| `mp2-uhf-o2` | 0.19 | 0.22 | 0.19 | 0.22 |
| `mp2-uhf-oh` | 0.18 | 0.17 | 0.16 | 0.18 |
| `mp2-uhf-oh-off` | 0.17 | 0.17 | 0.25 | 0.25 |

All qualify as `fast`. One default cumulative CTest run per configuration
on the shared host, sequential builds `-j4`, tests `-j2`, nice 19, one
OpenBLAS thread. Wall seconds, not `-j8` budget measurements. The final
column covers only the ten new cases and four sample checks.

| Configuration | Passed / total | M6 passed / total | Suite | Longest new test |
| --- | ---: | ---: | ---: | ---: |
| GCC sanitizer Debug | 335/335 | 22/22 | 3084.86 | 2.11 |
| Clang Release | 335/335 | 22/22 | 396.43 | 0.30 |
| GCC all-types sanitizer Debug | 501/502 | 26/26 | 6784.43 | 5.07 |
| GCC all-types Release | 502/502 | 26/26 | 1176.18 | 0.96 |

The all-types sanitizer suite timed out on the existing M4
`regression:sym-rhf-ethylene:mpfr-256` at 300.14 s. No rerun or limit
change. The scheduled all-types Release suite passed that case in 23.54 s
and covered all 208 regression case/type pairs. The Debug timeout is not
a passing result. No M6 test required a `long` designation in part E.

The standalone binary64 M0–M6 runner passed 67/67. As a separate
compatibility check, compared GCC all-types Release against the same build
of `git archive 7bcdd08` on every earlier input as supplied: 51 successful
regressions, seven errors and 20 samples. Exit statuses and stderr matched,
as did stdout byte for byte after normalizing build and work roots,
`source_revision`, `started` and `wall_time.value`. All 149 side-car
SHA-256 digests matched. This checks compatibility, not scientific accuracy.

Reviewed the [manual](../manual/README.md) against the all-types Release
installation. Ran all eight programs, including all 24 sample inputs,
the water walkthrough, side-car reads, restart and replay examples,
precision variants and expected refusals. The four MP2 samples ran as
programs in addition to the CTest input checks. The verification markers
record this review, not a change to milestone status.
The original part E run used the four configurations above and an installed
all-types Release PATH instead of the literal preset and build paths. The
Debug builds used sanitizers. We used an existing test locale and configured
build trees rather than replaying the installation guide’s setup from scratch.
The M3 and regression tests ran within the default suites, not as separate
label selections. We did not repeat the guide’s opt-in long build and full
long run. The standalone regression commands used the all-types Release
binary directory.
The owner accepted these substitutions for the M6 manual check on
2026-12-19.

<a id="e-review-results"></a>
### Part E review checks

The [runner test](../../apps/mp2/tests/test_regression_fields.py) uses the
binary64 frozen-water archive as a successful run and loads the reference
independently. The matching control passed. Changing only the in-memory
reference rejected each of `enabled`, `detected_group`, `working_group`,
`selection`, `geometry_used`, `occupations` and the alpha and beta frozen
IDs separately. Each rejection named the field or spin; the live echo and
ordinary quantity comparisons passed.

In scratch copies, omitting any one of the eight comparisons made just
that mismatch pass unexpectedly. Bypassing MP2 dispatch in the runner or
the MP2 branch in the comparator separately let all eight through. Each
of the ten mutants exited 1 on the case-verdict assertion; the original
and restored controls exited 0. This checks the harness, not the energies.

**Focused long checks, 2026-12-19.** From the part E working tree, configured
a fresh Ninja build with GCC 15.2.0 Release, binary128, MPFR and long tests
enabled, MPLAPACK `f1575f6` and `/usr/bin/python3`. Built only
`test_mp2_reference` and dependencies (`-j4`); the oracle runs in Python.
With one OpenBLAS thread, ran once:

```bash
nice -n 19 ctest --test-dir "$long_build" -j2 --output-on-failure --no-tests=error -L '^long$' -R '^(mp2-oracle-regeneration|mp2-oxygen-113)$'
```

`mp2-oracle-regeneration` passed in 0.37 s and `mp2-oxygen-113` passed
in 1.75 s (2/2, no skips, 1.79 s wall). This was not a repository-wide
checkpoint, pre-push run or replay of the manual’s long recipe.
On 2026-12-19 the owner accepted these two M6 long checks in place of a
full `ctest -L long` checkpoint for this milestone.

**Default suites, 2026-12-19.** One run per configuration after adding
`mp2-regression-fields`, with long tests off, nice 19, one OpenBLAS thread,
builds `-j4` and CTest `-j2`. No failures, skips or disabled tests. Counts
below are separate from the original part E runs. Regression counts include
expected errors and cover every enabled M0–M6 case/type pair. Times are
wall seconds.

| Configuration | Passed / total | M6 | Regression pairs | Samples | Suite | New field test |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| GCC sanitizer Debug | 336/336 | 23/23 | 117/117 | 22/22 | 1860.31 | 0.36 |
| Clang Release | 336/336 | 23/23 | 117/117 | 22/22 | 275.72 | 0.35 |
| GCC all-types sanitizer Debug | 503/503 | 27/27 | 208/208 | 24/24 | 5588.08 | 0.39 |
| GCC all-types Release | 503/503 | 27/27 | 208/208 | 24/24 | 866.73 | 1.29 |

The M4 ethylene MPFR case passed in 165.48 s in all-types sanitizer Debug
and 19.51 s in all-types Release. These passes do not erase the original
300.14 s timeout. The fresh all-types GCC Release comparison with archived
`7bcdd08` used the same exclusions as above. All 58 earlier regressions
(including seven errors), 20 samples and 149 named side-car digests matched.
M4 accounted for 19 inputs and 44 files; M5 for 12 inputs and 43 files.

<a id="external-mp2"></a>
### External MP2 comparison

Owner-authorized offline comparison, 2026-12-19. Run
`<pyscf-venv>/bin/python -I tools/blackbox/compare-mp2.py build/pi-full-release/bin`
with the [validator](../../tools/blackbox/compare-mp2.py) in the repository.
Measured with PySCF 2.15.1, NumPy 2.5.5 and GCC all-types Release executables
from `git archive 7bcdd08` (archive revision field `unknown`). This is a
cross-check, not a dependency, CTest test or source of reference values.

Before running, checked the public 2.15 [molecule](https://pyscf.org/user/gto.html),
[SCF](https://pyscf.org/user/scf.html) and [MP2](https://pyscf.org/user/mp.html)
guides and [GTO](https://pyscf.org/pyscf_api_docs/pyscf.gto.html),
[SCF](https://pyscf.org/pyscf_api_docs/pyscf.scf.html) and
[MP2](https://pyscf.org/pyscf_api_docs/pyscf.mp.html) API documentation.
Used `gto.M`, `basis.parse`, `atom_pure_symbol`, `atom_coords`, `intor`,
`scf.RHF`/`UHF`, `kernel(dm0=...)`, `converged`, `make_rdm1`, `mo_coeff`,
`mo_occ`, `e_tot` and `mp.MP2(mf, frozen=...).kernel(with_t2=False)`.
RMP2 and UMP2 share the documented `MP2Base` energy outputs `e_corr`,
`e_tot`, `e_corr_ss` and `e_corr_os`. **AA and BB separately: not compared**;
no separate public outputs identified. No source links, package internals,
amplitudes or generated intermediates inspected.

Followed the [M5 protocol](gradients.md#black-box-comparison-plan). Used the
six [case inputs](../../regressions/M000006/README.md) below with default
MahoQC convergence and the actual `symmetrized_geometry` in bohr, in atom
order, for both the fresh integral check and external molecule. The tool
prints the sites. Both programs used one thread and binary64. Expanded the
pinned BSE STO-3G v1 file (SHA-256
`6e9edeb7ae5ee1c4155dbc84b8bad9b74f07077f8136c7531f86d7f0d358b638`)
per atom, spherical, using the [M2](../../tools/blackbox/compare-integrals.py)
positive s identity and p permutation 0,2,1. Required overlap and kinetic
entry errors at most 1e-10 times their respective maximum magnitudes;
observed maxima 5.55e-16 (dimensionless) and 1.07e-14 hartree, respectively. Full ranks in table order: 2, 7, 7, 5, 6, 10.

External symmetry off, ordinary HF (`direct_scf=False`, `chkfile=None`,
`max_cycle=200`) and conventional MP2 without density fitting. First
`1e` guess except O2, seeded with the mapped MahoQC spin densities to
select the fixed triplet branch, not an independent search for the root.
Tightened `(conv_tol, conv_tol_grad)` from `(1e-13,1e-9)` to
`(1e-14,1e-11)` with the preceding external density. At both settings
required convergence, matching rank and HF, and each occupied projector
distance at most 1e-7 in the orthonormalized AO Frobenius norm. For OH
[one azimuth from the beta line](../../tools/mahoqc_regression/scf_checks.py)
rotates both spins together. Only frozen water excludes column 0 in both
spins (`frozen=[0]`); its frozen projector distances were 2.48e-14 and
7.04e-15 against the same limit. All other runs used `frozen=None`.

Used the [M3 HF limit](scf.md#black-box-comparison) of 1e-8 hartree also
for each unscaled MP2 observable, absolute to cover vanishing components.
Required tightening changes below a tenth of that budget to separate
convergence sensitivity. These are empirical comparison limits, not
accuracy guarantees. All six passed. Signed raw differences (MahoQC minus
tighter PySCF, hartree, rounded for display), maximum final spin projector
distance and maximum absolute tightening change over the five energies:

| Neutral reference (alpha/beta) | HF | Correlation | Total | SS | OS | Projector | Tightening |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RHF H2 (1/1) | −1.909584e-14 | −1.285430e-15 | −2.042810e-14 | 0 | −1.285430e-15 | 3.98e-16 | 0 |
| RHF water (5/5) | −1.989520e-13 | +1.686151e-15 | −1.989520e-13 | −5.412337e-16 | +2.227385e-15 | 8.39e-13 | 2.01e-14 |
| RHF water frozen (5/5) | −1.989520e-13 | +1.575129e-15 | −1.989520e-13 | −5.412337e-16 | +2.116363e-15 | 8.39e-13 | 2.02e-14 |
| UHF Li (2/1) | −2.664535e-15 | −7.047314e-19 | −2.664535e-15 | 0 | −7.047314e-19 | 5.28e-16 | 2.93e-18 |
| UHF OH (5/4) | +2.842171e-14 | +1.392081e-13 | +1.563194e-13 | 0 | +1.392081e-13 | 1.38e-11 | 9.74e-13 |
| UHF O2 (9/7) | +3.410605e-13 | +1.748601e-15 | +3.410605e-13 | −4.718448e-16 | +2.220446e-15 | 1.17e-13 | 2.84e-14 |

<a id="stored-size"></a>
## Size of an MPFR number (2026-12-24)

Owner decision of 2026-12-24; reviewed and judged on 2026-12-24. The planner and the
reservations of `posthf` counted the object and the limbs of an MPFR number,
but not the word in which MPFR keeps the number of limbs
([observation](rdm.md#record-part-c)). They now use the
[size defined in `core`](../design/scalar-types.md#stored-size), as the module
`rdm` does. No equation, energy formula, message text, error kind or location
changed.

**Effect.** On the measured build the planned bytes of one MPFR number grow
from 64 to 72 at 256 bits and from 96 to 104 at 512. The batches may keep their
width or become narrower, or the run may be refused. This holds for
`mp2.memory_mib` and for the transformation of `mahoqc-ci` under
`ci.memory_mib`. At 256 bits a nonzero MP2 peak rises by one eighth at fixed
width; a narrower batch can lower it.

| Property | Test and oracle |
| --- | --- |
| Size of a number | [`core-stored_bytes`](../../modules/core/tests/test_stored_bytes.cpp), at 256, 300 and 1024 bits: the bytes GMP and MPFR request for seven numbers, seen by replaced allocation functions; binary types 4, 8 and 16 bytes |
| Rectangle, reservations | [`mp2-transform`](../../modules/posthf/tests/test_transform.cpp), at 256, 257 and 512 bits: limbs from `mpfr_custom_get_size` and one `mp_size_t`, and the bytes of a number by value |
| Limit of `transform_active` | The same test, K = n = 5: at each width 1 to 5 the exact limit gives that width and one byte less the next smaller one; one byte less than width one is refused with its minimum, 620 numbers. The byte limit is reached through a private entry below the conversion from MiB |
| Limit of MP2 | [`mp2-energy`](../../modules/posthf/tests/test_energy.cpp), K = 7, RHF and UHF, 256 and 512 bits: the same for widths 1 to 4 with 659 numbers per column |
| Smaller batch because of the word | `mp2-energy`: four columns of 64-byte numbers now hold three. [`ci-oracle-hamiltonian`](../../modules/ci/tests/test_hamiltonian.cpp): six columns in 8 MiB, seven before |
| Binary types unchanged | The bytes, peaks and widths of these tests are written as values that also follow from the old size |

**Do narrower batches change results?** The computed integrals and energies are
the same, bit for bit, if both runs succeed in the same numerical context. The
plan (`batch_width`, `peak_payload_bytes`) and range refusals can differ.

- An element of a [quarter transformation](../../modules/posthf/src/transform.cpp)
  is one sum over the atomic orbitals in ascending order. The first index of a
  batch only selects which elements are formed together.
- `transform_active` copies elements and adds nothing.
- The [energy](../../modules/posthf/src/energy.cpp) has one compensated sum per
  first hole and task. For a fixed first hole the species, second hole and
  particles come in the same order in every batch, and the sums of the holes
  are merged in a fixed order after the last batch.

The two limit tests compare every bit of the elements and energies at all widths
with those of the largest one, using terms that are not dyadic. A refusal can
depend on the width: a batch decides which element out of range is met first,
and a wider one can form same-spin elements that no energy term needs.

**Previous program.** The previous executables report the revision `00bb042-modified`; the corrected build is uncommitted work over
`6c50538`. The previous executables are not claimed to come from a clean checkout. No regression input was compared.

*Comparisons of the implementer.* Both programs ran `mp2-water-all`, `mp2-oh-uhf` and `ci-casci-water` of the
[samples](../../samples/README.md) in binary32, binary64, binary128 and MPFR(256): twelve comparisons with the default memory limits, in which only
the scalar type of the sample was varied.

- Exit status: equal in all twelve.
- Parsed JSON, without source revision, wall times and data directory: equal, except the peaks below. All reported MP2 widths are unchanged.
- Side-car files: equal.
- `peak_payload_bytes` of MP2 in MPFR: 102720 became 115560 and 66240 became 74520, a factor of 72/64.
- `ci-casci-water` in binary32: refused by both with the documented contraction range failure, so there are no results to compare.

*Comparisons of the reviewer* (Pi, Claude Opus 5.6), with the memory limits below: RHF water, 6-31G, MPFR(256), inputs derived from
`mp2-water-all` and `ci-casci-water`. MP2 ran with `symmetry.enabled` false:

| `mp2.memory_mib` | Program | `batch_width` | `peak_payload_bytes` |
| ---: | --- | ---: | ---: |
| 1 | previous | 4 | 993792 |
| 1 | corrected | 3 | 838512 |
| 8 | corrected | 5 | 1397520 |

`results.mp2` without `blocks` is equal in the three runs. The previous program was not run at 8 MiB.

CASCI(4,7) with `write_integrals` true ran in both programs with `ci.memory_mib` 2 and 8. `results.ci` and the side-car files
`ci_one_body` and `ci_two_body` are equal in the four runs. The program does not report the width of this transformation. The widths
**calculated, not observed**, from 13 AOs, 7 active orbitals, 406 retained numbers and 4360 numbers per column are:

| `ci.memory_mib` | Previous | Corrected |
| ---: | ---: | ---: |
| 2 | 7 | 6 |
| 8 | 7 | 7 |

**Mutations.** One fault at a time in a scratch copy, Release build with all types. The tests named are among those that failed;
without a fault all passed.

| Fault | Failing tests |
| --- | --- |
| Definition: word missing, one limb too many, binary types with a word | `core-stored_bytes`, `mp2-blocks`, `mp2-transform`, `mp2-energy`, `ci-oracle-hamiltonian`, `ci-plan` |
| Definition: number of limbs rounded down | `core-stored_bytes-300`, `mp2-transform-257`, `rdm-ci-plan-mpfr` |
| Word missing in `rdm::scalar_bytes` only | `rdm-ci-density-memory`, `ci-plan`, `rdm-ci-plan-mpfr` |
| Word missing in `plan_rectangle` only, in `transform_active` only, or in its result array only | `mp2-transform`, `ci-oracle-hamiltonian` |
| Word missing in `quarter` only | `mp2-blocks`, `mp2-transform`, `mp2-energy`, `ci-oracle-hamiltonian` |
| Word missing in the planner of `stream` only | `mp2-blocks`, `mp2-energy` |
| Refusal or width one byte early or late: `transform_active`, `plan_rectangle` | `mp2-transform` |
| Refusal or width one byte early or late: planner of `stream` | `mp2-energy` |
| Reservation refused one byte early or late | `mp2-transform` |
| Energy summed per batch and then over batches | `mp2-energy` |

The late reservation first survived; the check of a single reservation was added for it.

**Runs** (2026-12-24, final sources, `ctest -j2`, one BLAS thread, shared host): `core-*`, `mp2-blocks*`, `mp2-transform*`,
`mp2-energy*`, `mp2-executable-replay` and `-hostile`, `ci-oracle-hamiltonian`, `ci-plan`, `rdm-ci-plan-mpfr`, `rdm-packed`,
`rdm-density*`, `rdm-module-boundaries`, `rdm-ci-density-memory` and `rdm-ci-states-memory`. No complete suite and no regression was run.

| Build | Tests | Time |
| --- | --- | --- |
| Release, binary128 and MPFR | 34, all passed | 15 s |
| Clang | 26, all passed | 2 s |
| Debug with sanitizers | 26, all passed | 36 s |
| Debug with sanitizers, binary128 and MPFR | 34, all passed | 120 s |

**What is not shown.** The word was measured with one version of MPFR. The charge is the payload of the arrays, not the memory of the process.

<a id="metric-step"></a>
## Metric step: plan (2026-12-26)

For the [change](../design/mp2.md#metric-step), written before the code ([results](#metric-results)).

- [Weak orbital](scf.md#metric-fixtures): the metric test and the slices accept it, and refuse it with the ordinary loop.
- Reconstruction and projectors: a fault of known size on both sides of the new limits. The limit of the off-species
  entries is unchanged: a fault just above it is refused also for an ill-conditioned spectrum.
- The test of lost products in the slices still refuses the cases of [part B](#part-b-results).
- Which value of the invariance limit opens which test, with the commutator [fixture](scf.md#metric-fixtures); invalid values are refused.
- Butadiyne and four H atoms with symmetry on, off and in a subgroup; all stored inputs, previous against new. [Budgets](scf.md#metric-budgets).
- Mutations: ordinary product in the metric and in the slices, each limit wider or narrower, the invariance limit not handed over.

<a id="metric-results"></a>
## Metric step: results (2026-12-26)

- [`test_reference.cpp`](../../modules/posthf/tests/test_reference.cpp): `metric_defect` measures the weak orbital within a fifth of $\tau_X$; the written loop would refuse it.
- [`test_blocks.cpp`](../../modules/posthf/tests/test_blocks.cpp), `metric_limits`: a reconstruction fault of 15/16 of the limit is accepted and one of 17/16 refused; commutators of 200 $e$ and 232 $e$ on both sides of $e\operatorname{cond}_{\mathrm r}=208e$,
  and 180 $e$ and 200 $e$ on both sides of $a_6$ without it; an off-species entry of 4096 $e$ is refused whatever both limits are; the weak orbital passes the slices, a written loop would miss the reconstruction limit; invalid limits are `internal_error`.
- [`test_energy.cpp`](../../modules/posthf/tests/test_energy.cpp): `mp2_metric` with the condition number, accepted at the limit and refused at the next number; the same for projectors, off-species entries and `mp2_leakage` through the whole calculation, with both limits from one spectrum of condition number $2^{16}$ that SCF result and adaptation share; a spectrum that does not fit the cutoff.
- The refusals of lost products of [part B](#part-b-results) are unchanged.

Largest defects in real runs, in units of the limit in use: metric 0.51 (butadiyne cc-pVDZ, binary32), projectors 0.016, reconstruction 0.042, off-species entries 0.25. In units of the previous limits the four H atoms at full rank reach 16.5, 4.0 and 4.7 in MPFR(256).
The off-species entries never exceed a quarter of their unchanged limit, because of the accurate $SC$. Energies, budgets, restart, times and mutations are in the [record of the step](scf.md#metric-results), with the four [regression cases](scf.md#metric-cases) and a comparison of butadiyne with [PySCF](scf.md#metric-external).

<a id="rohf-plan"></a>
## ROHF energy (M10, part A0): plan (2026-12-26)

Proposed by an AI agent before any production code of this part, reviewed by a second and corrected after a judgement by a third; acceptance by the owner is open. For the [design](../design/mp2.md#rohf-branch) in two steps and [`MP2-EQ-009`](../formulation/mp2/mp2.md#mp2-eq-009)–[`MP2-EQ-014`](../formulation/mp2/mp2.md#mp2-eq-014).
All budgets below are fixed now. A result above its budget is a failure to be explained; no budget is widened afterwards. What exists today is the [symbolic program](#rohf-symbolic) and [step 1](#rohf-step-1-results); everything else is planned.

### Three questions

1. **Source fidelity.** Two readings by AI agents, 2026-12-26: the drafter ([notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-comparison)), and a second reader who derived the energy from page images of the papers before reading the draft and then compared every equation. The second reader saw among others pages 21–23 and 6606–6610 of Lauderdale et al., 130–135 of Knowles et al. and 259, 260 and 263 of Amos et al. and found no wrong page or equation number. No human reading.
2. **Mathematical correctness.** The [derivation](../derivations/mp2/mp2.md#rohf) and its exact checks.
3. **Implementation correctness.** Rational reference values, comparison with the CC reference and solver, invariances, published energies and total energies of one external program, below.

<a id="rohf-symbolic"></a>
### Mathematical checks

[`verify_rohf_mp2.py`](../../tools/symbolic/verify_rohf_mp2.py), CTest `symbolic-rohf-mp2`: `MP2-TR-005` to `MP2-TR-012` in exact rational arithmetic, standard library only. A line marked `control` is a comparison that must not hold. The reference is second quantization on determinants; it contains no amplitude or energy formula. It shares with the formulas the integrals of the model, the change of the orbitals and the choice of $\hat H_0$, so that it does not test these three.

The models have one spatial $h$ and one set of integrals for both spins, fulfil [`CC-EQ-026`](../formulation/cc/cc.md#cc-eq-026) exactly and have semicanonical orbitals with rational coefficients.

Result of 2026-12-26 (Python 3.12, and 3.14 in the environment of the CI, about 10 s): all 223 lines pass, 187 of kind `finite` and 36 of kind `control`. The models:

- (3,2) and (2,1) in five orbitals and (4,2) in six, the last with **two** open orbitals, each with zero and one frozen orbital for each spin. In (2,1) with one frozen no double exists and the energy is that of the alpha singles alone.
- (3,2) in five orbitals with a quarter turn as symmetry. Its closed and its virtual pair belong to one conjugate pair of species, coupled with $x=\tfrac18$, $y=\tfrac38$ hartree. The pairs of different rows give nine tenths of the singles.
- Two closed shells, one of them also with turned orbitals, and two separate open-shell systems with seven orbitals together.

*Mutations of the program:* 42 changed copies, each with one fault in a sign, factor, index, energy, exchange term, core, block of $\hat H_0$, bound, row, fermion sign or model condition. All end with status 1; each of the eight transformations fails in at least one of them.
Two faults had passed the first version, a wrong sign of the ladder term of $\hat{\mathcal S}^2$ and missing doubles in rotated orbitals; the review found this, and checks for both were added.
Not shown: sizes beyond these models, orbitals of a real molecule, rounding, complex orbitals.

<a id="rohf-step-1"></a>
### Step 1: extraction of the reference

| Check | Requirement |
| --- | --- |
| Programs | All executables; those that link changed code are `mahoqc-cc`, `mahoqc-mp2` and `mahoqc-ci`. Inputs: every one of `regressions/` and `samples/`, each in its own type and in every type with a stored reference |
| Comparison with the commit before the step | JSON including number spelling, side-car files, exit status and standard error bit for bit; excluded are revision, version, start and wall time and run-specific paths. Same machine, library and kernel, one thread |
| Errors | Inputs or library calls that fail at **each** of: the three stationarity blocks, metric and reduction of each spin after the step, gap of each spin, split copy, cut; two faults at once in the order of `cc`. Same message and location |
| Tests | `cc-reference*`, `cc-ch2*`, `cc-oracle-core*`, `cc-molecules*`, `mp2-*`, `posthf-*`, the executable tests of the three programs, module boundaries. New direct tests of the header: values against hand-made matrices, all statuses, empty classes, coupled copies, a conjugate pair with a coupling between different rows that must survive the step |

### Step 2: independent references

1. **Rational fixture.** `tools/reference/rohf-mp2-test-values.py` (planned) writes $h$, integrals, orbitals and the five components as fractions, from the determinant equation in the common orbitals and not from the division formulas or from transformations like those of the program. Cases:
   (3,2) with zero and one frozen orbital, unequal cores; one with **two** open orbitals that interact; (2,1) with one frozen, where only alpha singles exist; no beta electron; no alpha virtual orbital; a conjugate pair with $x\ne0$, $y\ne0$; two systems side by side; a closed shell with $f_{ia}=0$, and one with $\lVert f_{ia}\rVert_{\mathrm F}=d_{\mathrm s}/4$ for one spin.
   The closed shell passes this check at $\lVert f_{ia}\rVert_{\mathrm F}=d_{\mathrm s}/2$ and is refused above it, because the tested sum of both spins is $2f_{ia}$. For the open shell in turn $f^{\beta}_{\mathrm{co}}$, $f^{\alpha}_{\mathrm{ov}}$ and the sum of the closed–virtual blocks are given the norm $d_{\mathrm s}/4$, and the singles of each spin are compared. Because the step mixes the classes, such a block enters the singles linearly. The fixture is used only if setting the block to zero changes the exact singles by at least ten times the budget below; this is checked in fractions.
   The C++ test gives them to `mp2` as a hand-made SCF record with unit overlap, also in orbitals rotated inside the classes. All four types, and MPFR with 512 bits.
2. **Coupled cluster.** On molecules the test forms the sum $X$ of [`MP2-EQ-119`](../derivations/mp2/mp2.md#mp2-eq-119) from the semicanonical integrals and compares $E^{(2)}+X$ with `correlation_energy` in the second row of the [solver history](../design/cc.md#solver), which does not contain the reference energy.
   For NH2 at the first [published geometry](#rohf-published) $\lvert X\rvert$ must exceed the budget by a factor of $10^3$; in general $X$ may be zero. The reference values and cores of `mahoqc-mp2` and `mahoqc-cc` are equal bit for bit. Since both use one reference, this comparison does not test the reference itself.
3. **Published energies** and **PySCF**, below.

### Budgets

$e$, $\tau_X$, $\tau_g$, $W$, $B_{\mathrm S}$, $B_{\mathrm c}$ are those of the [metric step](scf.md#metric-budgets); $E_x$ is one of the five components, $\gamma$ the smallest semicanonical gap among those that exist (occupied–virtual of each spin with both, cut of each spin with a cut), $L$ the spectrum scale, $M$ the larger of $L$ and the largest absolute value of an AO integral. A component is a sum of terms $w\,x^2/\Delta$ with $x$ a coupling $f_{ia}$, an integral or a difference of two; $w=1$ for the singles, for opposite spins and for equal spins with $i<j$, $a<b$, and $w=\tfrac14$ if all orders are summed. $A_x=\sum w(\lvert x\rvert+64KeM)M/\lvert\Delta\rvert$ over the same terms: an error of the size $eM$ in each $x$, also where $x$ cancels.

A component without terms is exactly zero on both sides, and no $\gamma$ is needed. Only sums that do not depend on the orbitals inside a degenerate level are compared, never single terms or eigenvectors: no factor bounds the turn inside such a level.

| Comparison | Budget in hartree | Kind and reason |
| --- | --- | --- |
| Rational fixture against the program, each component | $64Ke(L/\gamma)A_x$ | Rounding. Twice the factor of the arithmetic gate $a_K$; $L/\gamma$ for the turn of the spaces by a rounded $f$. Empirical, no bound |
| First CC step against [`MP2-EQ-119`](../derivations/mp2/mp2.md#mp2-eq-119), same orbitals | $256e\,(\lvert E_{\mathrm S}\rvert+\lvert E_{\mathrm{SS}}\rvert+\lvert E_{\mathrm{OS}}\rvert+\lvert X\rvert)$, $X$ the added sum | Rounding, the 256 spacings of M3; no convergence error, since both use one SCF result |
| Rotations of the ROHF orbitals inside the closed, open and virtual class; mask against dense sums; ROHF against UHF with one hand-made determinant that solves both. Each component | $64Ke(L/\gamma)A_x$ | As the first row; no equal bits, since the order of the sums differs |
| ROHF against UHF on a molecule, after their occupied spaces agree | Total $B_{\mathrm S}+B_{\mathrm c}$, components $B_{\mathrm c}$ | Two convergences |
| Symmetry on, off, subgroup; two starts | Total $B_{\mathrm S}+B_{\mathrm c}$, components $B_{\mathrm c}$, with $E^{(2)}$ for $E_{\mathrm c}$ and $W$ over spins | Convergence and metric, as in the metric step |
| binary64 against binary128 | The row above plus $32Ke\operatorname{cond}_{\mathrm r}\max(1,W)$ with the $e$ of binary64 | As there |
| Closed shell as `rohf` against `rhf`, both converged | Doubles $B_{\mathrm c}$; singles, for each spin with a gap, $0\le-E_{\mathrm S}^{\sigma}\le(1+256e)\lVert f_{ia}^{\sigma}\rVert_{\mathrm F}^2/g_{\sigma}$ from the reported values | [`MP2-EQ-120`](../derivations/mp2/mp2.md#mp2-eq-120) |
| Closed-shell model, MPFR(256), its stationary orbitals turned by $\exp(-\theta\kappa)$ with a fixed $\kappa$ between the occupied and the virtual space, $\theta=2^{-132},2^{-133},2^{-134}$; densities and Fock matrices formed again | For each halving of $\theta$: ratio of the singles $4\pm0.01$, ratio of the **change** of the doubles from their value at $\theta=0$ $2\pm0.01$ | Orders of the [derivation](../derivations/mp2/mp2.md#mp2-eq-120). $\kappa$ is chosen before, on a nonzero first-order coefficient of the doubles alone; every residual is checked to lie below the refusal. Changing $f_{ia}$ alone would leave the doubles as they are |
| Two systems, high-spin coupled, exact product model | As the first row for each component | Additivity |
| Published energies | Half a unit of the last printed digit plus $10^{-9}$, from unrounded output | Rule of M9 |
| PySCF, each **total** energy | $10^{-8}$; change on tightening below $10^{-9}$ | [M6 limits](#external-mp2) |

In binary32 $B_{\mathrm c}$ is about $10^{-3}$ hartree and shows only a wrong branch or a lost block; the fixture and the CC comparison carry the evidence there.

<a id="rohf-cases"></a>
### Cases, limits and failures

- *Exact:* one electron, one alpha orbital, and no active hole give zero doubles. Hydrogen in a minimal basis gives exactly zero, having no virtual alpha orbital and no beta hole; in a larger basis its singles are of the size of the squared residual only. Zeros are expected where they follow from the case, not for every closed or open shell.
- *UHF equivalence:* one determinant that solves both, with the same occupied spaces for each spin; the spaces are compared first. Limits in the table above.
- *Core:* different cores of the spins; a cut through a degenerate level, a split copy in **one** spin; all beta orbitals frozen; the control with the core taken before the semicanonical step, which must be refused by the published energy of NH2.
- *Symmetry:* coupled copies, a degenerate species; mask against dense. A conjugate pair whose $f_{ia}$ between **different rows** is not zero (the test asserts this), in the fixture and in a molecule in $C_3$: symmetry on equals symmetry off. A semicanonical orbital put out of its species by hand is refused by the slices.
- *Gates:* each test of the reference at its limit and one number beyond it, order of two faults, a [scale of the reduction](../design/mp2.md#reduction-scale) that is infinite and one that is NaN, both refused, inverted gap in one spin, denominators of singles just above $-g$, $f_{ia}$ near both ends of the range, a tiny $f_{ia}$ between **inequivalent** species in binary32 that must **not** be refused, nonfinite $f_{ia}$.
- *Memory:* the plan equals that of UHF for equal basis size, type and precision, slices, species, mask, core and limit; exact limit accepted, one byte less refused, both in the library test since the input counts whole MiB; same bits for every accepted width.
- *Program:* new members and their order, both warnings with symmetry on, off and in $C_1$, no new warning for RHF and UHF, nulls, echo, replay of an ROHF restart, all four types, hostile environment; `mp2` stays refused by the other programs.
- *Unchanged:* every input of `regressions/` and `samples/` against the commit before step 2, bit for bit as in step 1; today none of them asks `mahoqc-mp2` for ROHF.

<a id="rohf-published"></a>
### Published energies

| System | Source | Print | [Drafting value](../notes/mp2/m10-mp2-gradients-notes.md#drafting-checks) | Use |
| --- | --- | ---: | ---: | --- |
| NH2 ${}^2B_1$, 6-31G, 1.013 Å, 103.2°, core frozen: $E_{\mathrm{HF}}$ | [Knowles et al.](../references/bibliography.md#knowles-1991), table 1 | -55.530177 | -55.5301768 | Required |
| the same: $E^{(2)}$ | Knowles et al., table 1 | -0.087095 | -0.0870951 | Required |
| Li3 ${}^2B_2$, 6-31G*, Cartesian d, 2.856 Å, 74.30°, all electrons: total | [Lauderdale et al. (1992)](../references/bibliography.md#lauderdale-1992), table XII | -22.333167 | -22.3331671 | Required |
| NH2 at 1.5 times the length: $E^{(2)}$ | Knowles et al., table 2 | -0.122238 | -0.1222373 | Recorded: differs by $7.4\cdot10^{-7}$ |
| NH2 at twice the length: $E^{(2)}$ | Knowles et al., table 3 | -0.176024 | -0.1760218 | Recorded: differs by $2.2\cdot10^{-6}$ |

- *Settings of these runs*, binary64, default thresholds. NH2: N at the origin, H at $(\pm R\sin51.6°,0,R\cos51.6°)$ with $R$ of 1.013, 1.5195 and 2.026 Å; three orbitals of $a_1$ and the one odd in $x$ doubly occupied, the one odd in $y$ singly.
  Li3: two sides of 2.856 Å with 74.30° between them; alpha three orbitals of $a_1$ and two odd in the plane, beta three and one. Table XII prints the optimized geometry and the total energy; Cartesian d functions, all electrons and these occupations are settings of this test.
- The last two are **open discrepancies**. The printed Hartree–Fock energies agree there. The cause is not known, no wider limit is made for them, and they are no regression references.
- The core matters: freezing before the semicanonical step changes the first energy of NH2 by about $3\cdot10^{-6}$ hartree, six times the rounding of the print. The ROMP2 energy of the same table is $-0.087211$. Both must be refused.
- *State.* NH2 needs given occupations; automatic filling was seen to end in the ${}^2A_1$ state. The state is checked by the Hartree–Fock energy. For Li3 the symmetric solution is wanted, which is no minimum of the ROHF energy.
- CN in STO-3G of the same papers is **not** used: the ROHF iteration of MahoQC was seen not to converge there.

<a id="rohf-external"></a>
### PySCF

Black box, version 2.15.1. **Total energies only**: those of the ROHF determinant and of `mp.MP2(mf).kernel()` for it. Components, amplitudes, frozen orbitals and other data of the object are neither read nor compared. The components are accepted on the determinants of the fixture and on [`MP2-EQ-119`](../derivations/mp2/mp2.md#mp2-eq-119).
Same projected coordinates in bohr, same basis data and the density of MahoQC as start, as in the [M6 comparison](#external-mp2). The branch is judged by the Hartree–Fock total energy, within the same limit. Every script starts with `sys.tracebacklimit = 0`, so that an error shows no source line.
Only the user guide and what is written here may be used for the calls. Pages generated from the program are not opened, also not to explain a difference ([rule and reason](../provenance/derivation-map.md#mp2-gradients-m10)). A difference is followed on the side of MahoQC and in the literature.

| System | Basis | Geometry, occupations | Frozen |
| --- | --- | --- | ---: |
| NH2 ${}^2B_1$ | 6-31G | [Published](#rohf-published) equilibrium geometry and occupations | 0, 1 |
| CH2 ${}^3B_1$ | 6-31G*, Cartesian d | [`ch2-triplet.xyz`](../../regressions/molecules/ch2-triplet.xyz); automatic | 0, 1 |
| O2 triplet | 6-31G | [`o2.xyz`](../../regressions/molecules/o2.xyz); those of [`cc-o2-rohf-core`](../../regressions/M000009/cc-o2-rohf-core/input.json) | 0, 2 |
| OH doublet | 6-31G | [`oh.xyz`](../../regressions/molecules/oh.xyz); one component of $\pi$ singly occupied. Its direction is free and does not change a total energy | 0, 1 |

How the external program chooses an integer core for each spin of an ROHF object is unknown here; for NH2 the energies with a core agreed in the [preparation](../notes/mp2/m10-mp2-gradients-notes.md#drafting-checks). The runs without a core decide the definition of the energy; those with a core test the order of step and freezing only through the total. The earlier statement on ROHF in the [M9 plan](cc.md#external-cc) concerns coupled cluster and stays.

<a id="rohf-mutations"></a>
### Mutations

Each fault is put into a copy of the code with fixed input and must be found by the named test.

| Fault | Found by |
| --- | --- |
| Singles missing; twice; sign; beta missing; alpha used twice | Fixture |
| Singles only between equal rows of a species | Fixture and molecule with a conjugate pair |
| $\epsilon$ of the Roothaan operator, or diagonal elements of $f^{\sigma}$ in the SCF orbitals, in place of semicanonical energies | Fixture; NH2 |
| Step inside the three classes only | Fixture; published NH2 ($-0.087211$) |
| Core before the step; core of alpha for both spins; frozen $i$ kept in the singles | Fixture with unequal cores; published NH2 |
| Occupied–virtual block, or one of the three stationarity blocks, set to zero before the singles | Fixture with $f_{ia}\ne0$; each stationarity block with its own perturbed fixture. A stationary fixture cannot show the latter |
| Energy of the first CC step reported | [`MP2-EQ-119`](../derivations/mp2/mp2.md#mp2-eq-119) test |
| $a_K$ for $\tau_X$ after the step; $\tau_X$ for $a_K$ in the reduction | Gate tests with a condition number between the limits |
| Labels of the SCF orbitals kept for the new ones | Slices with coupled copies |
| Closed shell handed to RHF | Closed-shell fixture with $f_{ia}\ne0$; order test of the turned orbitals |
| Range rule of the doubles used for the singles | Tiny $f_{ia}$ between inequivalent species |
| Singles left out of `correlation` or of `total` | Program test and harness |
| In step 1: norms summed in another order; reduction tested before metric | Bit comparison; double fault |

### Regressions and samples

Planned for `regressions/M000010/`, self references from the committed program: `mp2-rohf-nh2-all`, `mp2-rohf-nh2-core` (published), `mp2-rohf-li3` (published), `mp2-rohf-o2-core` (occupations given), `mp2-rohf-n-core` (atom), `mp2-rohf-h2-triplet` (no beta electron), `mp2-rohf-li` in binary32, binary64, binary128 and MPFR(256), `mp2-rohf-water` (closed shell, against `mp2-rhf` of the same input), `mp2-rohf-split-core` and `mp2-rohf-memory` (expected errors).
`samples/M000010/`: NH2 with all electrons and with a frozen core. As tests of the suite they run at closure only. Before, part A0 runs the programs directly on these inputs and compares the outputs; this is not the regression run.

### Configurations and acceptance

GCC Debug with sanitizers and GCC Release with all types; GCC Debug with sanitizers and Clang Release with binary32 and binary64: tests of the part and of the changed code, selected by name, each default test within the [time rule](README.md#test-run-time). No whole suite and no test of the regression suite before closure.

| Item before the code | State |
| --- | --- |
| Notation | [Symbols](../formulation/notation.md#m10-notation) |
| References, metadata | [Bibliography](../references/bibliography.md#m10-references) |
| Notes, derivation, formulation, IDs | [Notes](../notes/mp2/m10-mp2-gradients-notes.md), [derivation](../derivations/mp2/mp2.md#rohf), [formulation](../formulation/mp2/mp2.md#rohf), [registry](../provenance/equation-id-registry.tsv) |
| Algorithm, assumptions | [Design](../design/mp2.md#rohf-branch); [MP2-AS-003, MP2-AS-004](../derivations/mp2/mp2.md#rohf) |
| Verification strategy, independent oracle | This section; determinants in rational arithmetic |
| Provenance | [Derivation map](../provenance/derivation-map.md#mp2-gradients-m10) |
| Review of the documents | By an AI agent, 2026-12-26; findings judged and applied by another. No human review |
| Source independence | [Disclosure](../provenance/derivation-map.md#mp2-gradients-m10) of a page that had been read, with the owner decision and the independent check |
| Acceptance by the owner | Open |

Step 1 is accepted when its comparison is empty; step 2 when every row above is met or its failure is explained and decided, with manual, schema, harness and provenance in the same commit. ROHF gradients need A0.

<a id="rohf-step-1-results"></a>
## ROHF energy, step 1: results (2026-12-27)

The open-shell reference is now in [`open_shell.hpp`](../../modules/posthf/include/mahoqc/posthf/open_shell.hpp) and `cc` calls it ([design](../design/mp2.md#open-shell-reference), [plan](#rohf-step-1)). The implementer, a reviewer and a judge, all AI agents, ran the checks below; [who ran what](#rohf-step-1-review) is said at the end.

**Outputs.** The programs of `7fd0632` and the new ones, both GCC Release with all types, on the same computer and kernel (Zen), one thread: 129 runs, **no difference**.

| Program | Runs | Of these other types than binary64 |
| --- | ---: | --- |
| `mahoqc-cc` | 38 | binary32 2, binary128 1, MPFR(256) 1 |
| `mahoqc-mp2` | 21 | binary128 2, MPFR(256) 1 |
| `mahoqc-ci` | 70 | binary32 2, binary128 2, MPFR(256) 2 |

- These are all inputs of `regressions/` and `samples/` for the three programs, each in its own type and in every type with a stored reference. 110 runs end with a result and 19 with the error that the case expects.
- Compared: every line of the JSON as text, every written file byte for byte, exit status, standard error. Left out: version, revision, start and wall time.

**Errors and numbers of a reference.** A program outside the repository calls `make_reference` with the [synthetic records](../../modules/cc/tests/handmade.hpp) of the tests, built once with the library of `7fd0632` and once with the new one, GCC Release. It prints, for a refusal, kind, location and text; for a result, every member of `ScfReference`: all checks with their limits, energies, labels, cores, matrices and one-electron integrals.
Numbers are printed so that they read back to the same value, and NaN, $+\infty$ and $-\infty$ would be told apart; no result contained one. 55216 records in the four types, 37519 results and 17697 refusals; the printed records are **equal**.

| Records | Content |
| --- | --- |
| Named, 5216 | Every combination of the three stationarity blocks, also with reduction, gap and split copy at once; metric after the step and reduction for alpha and for beta; gap, split copy and cut of each spin; pairs: metric with reduction of the same, the other and both spins or with the gap, reduction with reduction of the other spin, gap or cut, gap with cut, both gaps, both splits, both cuts, split of alpha with cut of beta and the reverse; elements, norms and a scale that are not finite; an overflow inside the step |
| Random, 50000 | Two to seven orbitals and all three references with up to four faults, from the size of rounding to that of the levels |

That a named record really has its faults is asserted for each fault without the other: 2928 assertions, equal in both builds. The metric after the step alone is refused in 25 to 41 of 64 rotations, depending on the type.
A first version of this program left out some members, wrote every number that is not finite alike, and named three kinds of record after faults that they did not have. It was corrected after the review and run again against both libraries; the numbers above are those of the corrected version.

**Tests.** New: [`posthf-open-shell`](../../modules/posthf/tests/test_open_shell.cpp), and with 512 bits `posthf-open-shell-512`. Its matrices are made from chosen energies, couplings and rational rotations, over basis functions that are not orthogonal, so that every expected number is known without the module:

- the blocks of [`CC-EQ-026`](../formulation/cc/cc.md#cc-eq-026) with everything that must not be read set to NaN; the ends of the range; classes without orbitals;
- the step with rotation, energies, coefficients, Fock matrix and both norms; one orbital; two coupled copies of a species with every species, copy and row of the new labels; a conjugate pair whose $f_{ia}$ between **different rows** is not zero before and after the step;
- each status of each value alone, and that one does not hide the other; the scale of the reduction limit that is not finite beside an exact reduction, and the reverse.

[`cc-reference`](../../modules/cc/tests/test_reference.cpp) gained checks: metric and reduction failing together, for each spin and across the spins; a Fock matrix that is not finite for one spin only; an overflow inside the step, named with its spin; $f_{ia}$ that differs between the spins; one orbital. No test was removed or weakened.

*Runs.* Tests of the part and of the changed code, selected by name as in the [plan](#rohf-step-1): `cc-reference*`, `cc-ch2*`, `cc-oracle-core*`, `cc-molecules*`, `mp2-*`, `posthf-*`, the executable tests of the three programs, the module boundaries. Four trees side by side on a shared computer, three tests at a time in each; no warning of a compiler, no failed or skipped test, no whole suite and no CTest `regression:*`. The selection contains `ci-precision-nehalem`, which runs the regression tool on one case of `mahoqc-ci`.

| Build | Tests passed | `posthf-open-shell` | `cc-reference` | Longest |
| --- | --- | ---: | ---: | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 60 of 60 | 0.07 s | 7.8 s | `cc-executable-water-2R-closed_shell`, 24 s |
| Clang Release, binary32 and binary64 | 60 of 60 | 0.01 s | 0.3 s | `rdm-executable-oracle`, 2.6 s |
| GCC Debug with sanitizers, all types | 84 of 84 | 0.28 s; 512 bits 0.25 s | 7.8 s | `cc-reference-mpfr-classes`, 32 s |
| GCC Release, all types | 84 of 84 | 0.02 s; 512 bits 0.02 s | 0.3 s | `cc-reference-binary128`, 7.2 s |

These are the runs after the corrections of the review. The longest tests are not new; their times depend on the load of the computer. `posthf-open-shell` and `cc-reference` also pass with the OpenBLAS kernels Haswell, Zen, Sandybridge and Nehalem, in the GCC and in the Clang Release build.

**Mutations.** 61 faults, one at a time in scratch copies, GCC Release with all types: 46 before the review, and 15 after it, 10 of them from the review. **All 61 are found by a test of the repository** in its final form: the new test, `cc-reference`, `cc-reference-symmetry` or `cc-ch2`. A clean copy passes, before and after the others.
In the table "records" is the program above and "runs" the comparison of the 38 runs of `mahoqc-cc`, which was made for the first 46 only.

| Fault | Found by |
| --- | --- |
| Norms summed in another order | `posthf-open-shell`, 21 of 38 runs, records |
| Reduction judged before metric | `cc-reference`, records; no run |
| Sum of $f_{\mathrm{cv}}$ judged first; nonfinite diagonal of beta not judged; reduction limited by $\tau_X$ (3) | `cc-reference` |
| Occupied and virtual exchanged in the step, in the reduction or in $f_{ia}$; closed and open exchanged; defect of one class only (6) | `posthf-open-shell`, runs |
| Labels of the SCF kept or lost; labels, energies or $F$ of alpha used for beta (5) | `cc-reference`, runs |
| $f_{ia}$, a class, or one of the three blocks set to zero; blocks of the wrong spin; wrong sign or spin in the sum (9) | `posthf-open-shell`, `cc-reference`, runs |
| $f_{ia}$ between different rows set to zero | `posthf-open-shell` only |
| Rotation transposed in the coefficients | `posthf-open-shell`, `cc-reference`, runs |
| Stored rotation transposed or missing; $F$ transposed; number of occupied orbitals missing (4) | `posthf-open-shell` only: `cc` uses none of these, or $F$ is symmetric |
| $f$ over the SCF orbitals kept; metric of the SCF orbitals, or with the written product; energies from the diagonal of $f$ (4) | `posthf-open-shell` or `cc-reference`, runs |
| Norm of both blocks incomplete or missing; no scaling; diagonal without magnitude, or of alpha alone (5) | `posthf-open-shell` or `cc-reference`, runs |
| Status or value of a norm that is not finite; nonfinite elements, shapes and numbers not tested (6) | `posthf-open-shell` |
| *After the review:* step left early, or $f$ set to zero, for a single orbital (2) | `posthf-open-shell`, `cc-reference` |
| Copy numbers exchanged, or counted anew in each class; rows exchanged; labels of a conjugate pair dropped (4) | `posthf-open-shell` |
| Scale missing beside a reduction that is not finite; nonfinite scale replaced by one; defects of the classes added (3) | `posthf-open-shell` |
| $f_{ia}$ of alpha, or of beta, reported for both spins; block of one spin for the other; reduction used as its own scale; stage without the spin (5) | `cc-reference` |
| Stage of the caller ignored | `posthf-open-shell`, `cc-reference` |

Not shown: that the orbitals are right for a molecule beyond the existing tests of `cc`, whose results did not change, and equal bits on another computer or with another kernel. `mahoqc-mp2` still refuses ROHF.

<a id="rohf-step-1-review"></a>
**Review and judgement** (2026-12-27, two further AI agents; no human). The implementer made the comparison of the outputs, the first record program and the first 46 mutations. The reviewer repeated all 129 pairs of runs with a build of its own, also without a difference, and the 84 tests with sanitizers, and found no error in the program.
Six faults of its own survived the tests, and the record of the errors claimed more than had been printed. The judge corrected the record program and ran it again, added the missing tests and ran the tests and mutations given above. The three programs built after these corrections are the same files, byte for byte, as those compared.
The review also showed that `cc` does not notice a scale of the reduction limit that is NaN. This is as in M9 and was not changed; the [design](../design/mp2.md#reduction-scale) states it and the rule for step 2.
