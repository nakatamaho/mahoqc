# Conventional MP2: transformation and energy

M6, accepted by the owner on 2026-12-19; normative. The [scope](../notes/mp2/m6-mp2-notes.md#scope)
is binding. The owner approved the
[three policy choices](../notes/mp2/m6-mp2-notes.md#proposals) on 2026-12-17. Technical design follows the [specification](../formulation/mp2/mp2.md)
and [derivation](../derivations/mp2/mp2.md).
For calibration and its limits see the [part C results](../verification/mp2.md#part-c-results)
and [review checks](../verification/mp2.md#c-review-results).
Part A implements the rectangular kernel; part B adds the final-group stream.
Part C consumes that stream in the library. Part D exposes the library through
[mahoqc-mp2](../../apps/mp2/main.cpp).

## Module and lifetime

Use [layer 4](architecture.md), module and namespace `posthf`, depending on
`core`, `linalg`, `scf` and `symmetry` through public headers. No general
correlation framework. The application owns JSON, `io`, `system`, `basis`,
`integrals` and the SCF driver. In the [driver extension](../../apps/common/scf_calculate.hpp)
consume `ScfContext` after the solve and before publication. Construct a
borrowed `Mp2Reference<Real>` from the same `ScfProblem`, successful
`ScfResult`, effective `ScfOptions` and the final symmetry data exposed by
[Spatial](../../apps/common/scf_symmetry.hpp). Keep application types out of
the library. Identity and unchanged lifetime through return are caller
preconditions, including geometry, ordered basis, integrals and retained span.

`mp2<Real>(Mp2Reference<Real> const&, Mp2Options const&)` takes core count
and memory limit and returns an owning `Mp2Result<Real>` with energies,
selections and diagnostics. Validate method, dimensions, finite data,
history, populations and label consistency; do not certify arbitrary
supplied orbitals. Use signed `Index`, column-major `linalg` views and the
resident unpacked [M2 tensor](integrals.md#ordering). Rectangular `PairBlock`
buffers keep chemist's order, first index fastest, with four local-to-parent
lists. MO column IDs are spin-local, not interchangeable across spins.

## Reference policy (owner)

Run [M3/M4](scf.md#iteration-and-final-orbitals) afresh for closed-shell RHF
or UHF only, in enabled real binary32, binary64, binary128 or MPFR at run
precision. No demotion or complex reference. A compatible v3 `mahoqc-scf`
restart via `method.guess` supplies initial occupied spaces only. Keep final
physical orbitals, energies, geometry, retained rank and spin projectors;
never restore dropped AOs. No stability or spin-purity certification.

Use [M4](symmetry.md#c-scf-contract) by default. After requested subgroup
selection or M4 descent use the final working group for both spins and both
stages; no M6 descent. Fixed whole multiplets and determinant signs are
legal. Broken symmetry requires a compatible final group or explicit
`symmetry.enabled:false` (M3 geometry, no spatial exclusions). Cancellation
of broken spin projectors in the total density is insufficient. Preserve
M4 warnings and input errors. No averaging, reordering an inverted root,
retry or partial result.

## Core selection (owner)

`mp2.frozen_core` is one integer from zero (default) to the smaller spin
population. Freeze that many lowest occupied columns independently by
physical energy per spin, original ID breaking ties. Pair RHF columns;
UHF spatial cores need not coincide. Require whole copies and a resolved
cut even off (single-column copies); accidental ties across species count.
No cut for zero or all occupied in a spin. No element or irrep lists or
virtual freeze. Validate first, then return exact zero for each sector
without a possible double.

<a id="gates"></a>
## Reference checks

The [SCF finalization](../../modules/scf/src/scf.cpp) rotates **within**
classes. A successful solve and separated levels do not establish sufficient
stationarity. Under the reference policy require the last history
row's absolute total-energy change and maximum physical residual each
strictly below the smaller of its requested threshold and corresponding
[M3 default](scf.md#thresholds). Judge achieved accuracy, not override size.
An inadequate success fails numerically without another solve; keep M3
`not_converged` distinct.

Rebuild physical Focks with public `scf::spin_fock`, compensated exactly
when SCF used blocking, passing half the total density twice for RHF or
actual UHF spin densities. For each spin require the Frobenius norm of
$C^T S C-I$ at most $\tau_X$ of the [metric step](#metric-step) even off. Use [M4 allowances](symmetry.md#arithmetic-gates)
$a_q=32qe/(1-qe)$ with $e=2^{1-p}$ for $p$ bits; reject $qe\ge1$ or
$a_q\ge1/4$. Let $r$ be the maximum over spins of the Frobenius norm of
$C^T F C-\operatorname{diag}(\epsilon)$ using that spin's physical Fock.
Set $L_E=\max(1\ \mathrm{hartree},\max_{p,\sigma}|\epsilon_p^{\sigma}|)$,
$d=8\sqrt e\,L_E$ and $g=\max(d,4r)$. Record $r,d,g$; no overrides.

| Scalar | Bits | $d/L_E$ (rounded illustration) |
| --- | ---: | ---: |
| binary32 | 24 | 2.76e-3 |
| binary64 | 53 | 1.19e-7 |
| binary128 | 113 | 1.11e-16 |
| MPFR | 256 | 3.32e-38 |
| MPFR | 512 | 9.77e-77 |

At separation of order $\sqrt e L_E$, operand errors of order $eL_E$
can cost half the digits. Eight allows four errors and a twofold margin.
The observed Hermitian defect has spectral norm at most $r$; two ordered
eigenvalues can approach by $2r$, for which we allow another factor two.
These safeguards are conservative and the global scale is
shift-sensitive. Neither defect nor gap bounds SCF root error.

- Before freezing, lowest virtual minus highest occupied must exceed $g$
  in each spin with both classes, across species, even for fixed roots
  and uncoupled levels. First active minus last frozen must exceed $g$
  wherever there is a cut.
- For every included double, even with zero numerator, compute the negative
  sum of the two positive particle–hole gaps. Check strictly below $-2g$:
  an arithmetic invariant, not another tunable threshold. Never shift,
  reverse sign or screen. Reject nonfinite or range-losing arithmetic
  throughout, including nonzero products lost to underflow, a nonzero
  integral or difference squaring to zero or a nonzero numerator dividing
  to zero. Distinguish exact cancellation from range loss.

### Borrowed state and reduction (clarified in implementation (M6 part C))

The [library interface](../../modules/posthf/include/mahoqc/posthf/mp2.hpp)
accepts no guess, orbitals file or solve callback. The caller attests that
these are the objects of the fresh solve. The presence of `options.prepare`
must agree with both final symmetry pointers. Its callback is not invoked
again. M3 history carries **signed** changes; take the magnitude only at
the gate. The [reference check](../../modules/posthf/src/energy.cpp) scales
MO defects by their largest entry before the Frobenius reduction. Check
both reference gaps before either cut, and both cuts before gathering.
A split partner copy takes diagnostic precedence over a small separation
at that same cut. Keep the measured gaps distinct from the common gate.

The measurements and the core selection are public and neutral in
[`reference.hpp`](../../modules/posthf/include/mahoqc/posthf/reference.hpp)
since M9 (clarified in implementation (M9 part A); [contract](cc.md#neutral-interfaces)).
The MP2 caller keeps the validation, limits, order, texts and paths stated
here, and still accepts only RHF and UHF.

Per-task compensated sums are indexed by first-hole ID, not by the
current batch. Use the Kahan update (subtract the stored rounding error
from the next term, add, then recover the rounding error from the increment)
both within holes and on merging their final values. No extra correction
is added at the end. [Private observation hooks](../../modules/posthf/src/energy.hpp)
see only completed contributions and contracted edges; no tuples or rank-four
arrays are retained for diagnostics.

<a id="metric-step"></a>
### Metric step

Implemented on 2026-12-26, between M9 and M10; it replaced $a_K$ in two tests. Limits and functions are those of
[linear algebra](linear-algebra.md#metric-orthonormality).

- The metric defect of the orbitals is measured with the accurate product
  and limited by $\tau_X$ in place of $a_K$. `mp2_metric` reports the limit in use.
- The slices use the accurate $SC$. An ordinary one can lose up to the order
  $e\operatorname{cond}_{\mathrm r}$ and then refuse correct orbitals
  ([`SCF-EQ-113`](../derivations/scf/hartree-fock.md#scf-eq-113)). The ordinary sums still run before it, only to find lost products and values out of range.
- Reconstruction of the slices: $\tau_X\sqrt{K_{\mathrm r}}$ in place of $a_K\sqrt{K_{\mathrm r}}$, reported as `mp2_leakage`. This $\tau_X$ is that of the adaptation. The caller must hand over the adaptation of the same overlap as the SCF result, so that it is also the one of `mp2_metric`; this is not tested. Zero in a hand-made adaptation leaves $a_K$.
- Projectors: the larger of $a_{2K_{\mathrm r}}$ and
  $e\operatorname{cond}_{\mathrm r}$, times the same factors as before.
- Unchanged: the limit of the off-species entries, the test for lost products in
  every running sum, all energy gates, and the order of the checks.
- A spectrum without a limit is `numerical_failure` "the overlap spectrum gives no metric limit in this scalar type".

## Public M4 handover

Extend the [symmetry public interface](../../modules/symmetry/include/mahoqc/symmetry/species.hpp)
with a typed descriptor per adapted block supplied by symmetry, not parsed
from labels. Use final post-descent group, catalogue, adaptation and SCF
assignments together. Preserve original finite catalogue indices through
zero-copy omissions, with class membership, real dimension and conjugate
members. A continuous catalogue is only a rule: adaptation must supply
harmonic degree (including Cartesian radial copies) or absolute axial
frequency, inversion sign where applicable and zero-frequency mirror sign.
Neither ordinal positions nor gaps in populated frequencies determine these.

Use `Adaptation::frame` $X$, `retained` $U$ and `coefficients` $B=XU$.
For each spin form $Y=X^T S C$, then $L=U^T Y$. Use public checks or
these equivalents, never private includes:

1. For occupied, frozen, active occupied and virtual selections of rank $s$,
   test the projector $Y_{\mathrm{sel}}Y_{\mathrm{sel}}^T$ in **X** against
   each `Adaptation::checks` matrix (operations, generators or Fourier
   units). Its commutator Frobenius norm must not exceed
   $a_{2K_{\mathrm r}}\sqrt{s}$ times the supplied generator scale; empty passes.
2. $B$ orders species, row, copy fastest. Final MO copies have contiguous
   rows in occupation, energy, species and seed order. Gather original
   column IDs explicitly from validated species/copy/row assignments,
   mirroring RHF labels and keeping UHF lists separate. Check coverage,
   offsets, dimensions and whole rows. Keep full [realified mixing](../derivations/symmetry/point-groups.md#sym-eq-110),
   including the imaginary multiplicity part, not duplicate real scalars.
3. Before masking, bound the Frobenius norm of all off-species entries of
   $L$ by $a_{\max(K,2K_{\mathrm r})}$. Form actual species slices $B_t L_t$
   with only matching rows of $L$. Reassemble in original column order and
   compare against $C$ in [S norm](../formulation/symmetry/point-groups.md#sym-eq-009),
   at most $\tau_X\sqrt{K_{\mathrm r}}$ ([metric step](#metric-step)) using overlap square-root weights for
   **all** positive modes, even dropped ones. Fail on excessive leakage.
   Off, use $C$ directly.

### Coefficient range (clarified in implementation (M6 part B))

Check every product and running sum forming $SC$, $Y=X^T(SC)$, $L=U^T Y$
and the matching-species $B_t L_t$ slices, in ascending contracted order.
A finite final dot or small reconstruction defect cannot rule out a lost
product. Refuse nonfinite arithmetic or a zero product of nonzero factors
with the stage, output row, original MO column and contracted index. Allow
true zeros, cancellation and nonzero subnormals. Diagnostic-only projector,
leakage and reconstruction norms retain their finite and gate checks;
tiny residual squares are not transformed coefficients. No per-product
instrumentation of diagnostic BLAS or eigensolvers is required. The AO
quarters and subsequent energy arithmetic retain their own range checks.

## Full-group mask

Make one [rank decision](../formulation/mp2/mp2.md#mp2-eq-008) per sorted
species multiset shared across all permutations and spins. For linear and
atomic groups use exact checked integer weight convolution, reflection and
parity rules [derived here](../derivations/mp2/mp2.md#mp2-eq-111); no
frequency truncation or finite subgroup approximation.

For a finite group of order $n$ use final class sizes and catalogue order.
For this calculation only, enclose every elementary endpoint operation by
stepping the rounded result one representable value down for a lower bound
and up for an upper bound in the active scalar (MPFR predecessor/successor
at run precision). Enclose integer conversions if not exact. Require finite
operands, results and outward steps. Start with stored real character parts;
add both conjugate members outwards for paired species. Expand the trace
interval on both sides by the upper bound of $a_{\max(n,4)}$ times real
dimension, computing the radius outwards including the allowance quotient
(positive denominator). Multiply four signed intervals successively using
the minimum lower and maximum upper of all four endpoint products at each
step. Weight by class sizes, sum in class order and divide by positive $n$
outwards. Require upper width bound below one and exactly one integer in
the **closed** interval intersected with zero through the checked product
of dimensions. Reject ambiguity or inconsistency; prune only rank zero.
This models empirical M4 trace accuracy, not a proof, general interval
library or detector of arbitrary corruptions. The decision is public in
[`rank.hpp`](../../modules/posthf/include/mahoqc/posthf/rank.hpp) and returns
a neutral status, which MP2 turns into its errors (clarified in implementation
(M9 part A); [contract](cc.md#neutral-interfaces)).

## Fused transformation and energy schedule

By [multilinearity](../derivations/mp2/mp2.md#mp2-eq-109) and the
[invariant projector](../derivations/mp2/mp2.md#mp2-eq-110), use the validated
MO slices directly on AO slots **1,3,2,4**. Explicit partners can save
little for one populated species. Reduced channels would need multiplicity,
phase and exchange recoupling machinery. No second adapted tensor, reduced
backend, Abelian shortcut or dense OVOV post-filter.

1. In task order AA, BB, AB (reuse RHF AA for BB), enumerate species
   requests in integral order from eligible doubles. SS uses global
   $i<j,a<b$; OS uses all alpha-first pairs. Close SS requests under
   swapping slots 2 and 4 **before** masking. Remove forbidden leaves and
   prune every prefix without an allowed completion before contracting,
   including empty batch restrictions. Use the same tree for summation.
2. For each first-hole species batch keep $U^{(1)}$; for each second-hole
   species under it keep $U^{(2)}$. Build $U^{(3)}$ once per needed first
   particle species at that prefix and retain their union until all its
   children finish. Stream only allowed fourth edges, together for an SS
   exchange pair in the same hole batch, singly for equal species or OS.
3. Traverse species by catalogue (continuous: adaptation) order, leaf pairs
   by lesser then greater tuple, leaves in tuple order. Within species use
   ascending original IDs, including when species interleave. For each first
   hole visit each direct domain in leaf order, then $j,a,b$ in ID order.
   Apply the global SS inequalities regardless of which leaf sorts first;
   fetch exchange by swapped IDs even for unequal widths or an in-block
   swap. Square the difference once without a quarter. OS has no exchange.
   No partner weights. This evaluates [OS](../formulation/mp2/mp2.md#mp2-eq-004)
   and [SS](../formulation/mp2/mp2.md#mp2-eq-005).
4. Use scalar dots in ascending contracted index order. Maintain one
   compensated accumulator per first hole across second species and leaf
   pairs. Merge finished holes with compensation in first-species then ID
   order per task, never batch subtotals. Combine SS, then OS, then HF.
   Require identical energy bits across widths in the [same one-thread context](runtime-model.md#reproducibility),
   without repeating prefixes. No cross-mode or cross-library bit promise.
   A range refusal can depend on the width: a batch decides which failing
   element is met first, and a wider one can form same-spin elements that
   no energy term needs.

Count each visited edge once: $K$ products per output entry. At each depth
unpruned species and first-hole batches partition the corresponding dense
row of [the counts](../derivations/mp2/mp2.md#mp2-eq-109). Exchange closure
cannot exceed that domain. Prefix sharing therefore bounds transformation
by fifth-order work and energy by fourth-order work.

## Payload planner

Under the memory policy charge concurrent **reserved** rank-four
capacities, not RSS. For width $w$ and largest second-hole species width
$h$, a safe live slot bound per task is
$wK^3+whK^2+whV_{\sigma}K+2whV_{\sigma}V_{\tau}$.
Plan actual clipped first and second widths $u,v$: reserve $uK^3$,
$uvK^2$, $uvK$ times the sum of needed third-edge species widths and
$uv$ times the maximum simultaneous sum of fourth-leaf virtual width
products (one or two leaves). Release child reservations before changing
parent, with no transient growth copies. Maximize concurrent bytes over
prefixes, batches and tasks, including last batches. Charge object size
plus backend significand allocation at run precision for MPFR. Exclude
resident M3 AO tensor, SCF storage, matrices, metadata, allocator overhead
and backend scratch. Check extents, products, sums, bytes and MiB conversion.

Choose the largest fitting common width up to the largest working first-hole
species, clipping per batch. Streaming rows never changes whole-copy
selection. No disk. If width one fails report its minimum required bytes.
Width and peak are both zero iff no transformation remains.

### Part A implementation clarification

The public batch-plan fields are for the eventual result. Inside `posthf`,
a single rectangular path takes two borrowed coefficient views indexed by
original spin-local column and four ordered ID lists. Unchanged AO slots
have identity lists. Each quarter returns a separately owned exact-size
array; a shared live-byte counter follows allocation and destruction, not
visits to the final leaf. For MPFR count whole significand limbs at process
precision and the word in which MPFR keeps their number, the
[size defined in `core`](scalar-types.md#stored-size), but not the header of
the allocator. This was corrected on 2026-12-24 (owner decision; reviewed
and judged on 2026-12-24): the word had been taken for an allocator header and left out.
Binary types are unchanged. On this path each live count scales
linearly with the clipped first width, so integer division by the width-one
peak suffices. The individual quarter operations remain available to part B
for shared prefixes; a single-path plan is not a multi-leaf plan.

### Blocking schedule (clarified in implementation (M6 part B))

`Block::descriptor` distinguishes an index into the final catalogue (whose
members supply both paired traces), an axial frequency with optional signs,
and an atomic harmonic with natural parity. `Adaptation::class_sizes` follows
the final class partition. The private spin gather takes the final labels
and already selected frozen IDs; RHF shares one gather. A borrowed visitor
receives one or two live rectangles and can enumerate direct tuples with
their swapped values before either rectangle expires.

Keep whole second-hole species lists. A same-spin second edge is needed
exactly when the batch's first ID precedes the second list's last ID and
there is a surviving particle pair. Subsequent batches only lose edges;
the first is widest. Thus for each working first species the exact peak
is its width-one first-batch peak times the common width clipped to its
length. Take the maximum across species and tasks, not the product of
independent maxima. This also accounts for an empty last batch.

<a id="executable-contract-owner"></a>
## Executable contract (owner)

`mahoqc-mp2` uses [common invocation](runtime-model.md), JSON only on stdout,
additive [input v2/output v3](input-output-schema.md). Keep [SCF inputs](scf.md#input-document)
including system, single-kind basis, `method.name` (`rhf` or `uhf`), guess,
iteration cap, symmetry, numerics and output. No new input thresholds.
Register optional top-level `mp2` in the [IO owned-section allowlist](../../modules/io/src/input.cpp)
and [header](../../modules/io/include/mahoqc/io/input.hpp), run settings and
typed input path, shared schema and [harness echo/replay](../../tools/mahoqc_regression/tree.py).
Only this executable opts in; register refusal by all others. Reject unknown
keys including scale factors. Absent object means both defaults.

| Member | Type, range and default |
| --- | --- |
| `frozen_core` | Integer 0 through smaller occupied spin count; default 0 |
| `memory_mib` | Positive integer times $2^{20}$ bytes, representable; default 512, additional rank-four payload only |

```json
{
  "schema":{"name":"mahoqc-input","version":2},
  "system":{"geometry":{"file":"water.xyz"},"charge":0,"multiplicity":1},
  "basis":{"name":"sto-3g"},"method":{"name":"rhf"},
  "numerics":{"scalar_type":"binary64"},"mp2":{"frozen_core":1}
}
```

Echo validated defaults and M3/M4 provenance. Replay **echoed input** with
its local checksummed SCF guess copies. MP2 output is not an SCF restart.
Keep [HF results](scf.md#output-document-proposed-field-choices) and side-cars,
including `energy.total` at HF and UHF `spin_squared`. No new integral,
amplitude or restart files. Add `results.mp2`:

| Member | Contents |
| --- | --- |
| `alpha_alpha`, `beta_beta`, `same_spin`, `opposite_spin`, `correlation`, `total` | Unscaled components, sums and HF plus correlation, hartree |
| `alpha`, `beta` | Each has `frozen` (ascending inline zero-based original occupied IDs), `active_occupied`, `active_virtual` (counts), `gap` (pre-freeze), `freeze_gap` (cut); gaps in hartree or null without boundary |
| `canonical_defect` | Measured $r$ in hartree |
| `blocks` | Integer `candidates`, `forbidden`, `transformed`, `batch_width` (columns), `peak_payload_bytes` (planned concurrent bytes) |

Count distinct **ordered spatial species tuples** unioned over eligible
spin tasks including required exchange leaves before masking, removed by
mask and retained, respectively. No multiplicity for batches or RHF reuse.
No eligible doubles gives three zeros; all forbidden gives zero transformed.
Off or C1 with work gives 1,0,1; C1 retains M4 geometry and checks.
Keep detailed edge and energy counters private.

Preserve M3/M4 `thresholds`. Add `mp2_energy_change`, `mp2_orbital_gradient`
(effective minima), `mp2_resolution`, `mp2_gap` ($d,g$), `mp2_denominator`
($2g$), all hartree; dimensionless `mp2_metric` ($\tau_X$), `mp2_frame`
(off-species bound), `mp2_leakage` (S-norm bound), `mp2_character_factor`
(trace radius per dimension). Use null for inapplicable checks, including
no evaluated denominators, frame/leakage off and no finite mask evaluation.
No new warnings.

### Encoding (clarified in implementation (M6 part D))

As in M3, energies and non-null gaps and defects under `results` are
quantities with `unit: "hartree"`; top-level thresholds are working-type
reals or null, not quantity objects. Only the SCF controls and any supplied
distance override enter `input.numerics.thresholds`. Both defaulted MP2
integers enter `input.mp2`. The common reader checks the section's object
kind at envelope validation. Its contents are deferred as below. MiB must
convert to bytes in a signed 64-bit index.

<a id="failure-order"></a>
### Failure order

Preserve common and M3/M4 validation, including early method and guess
syntax checks. Reject ROHF at method selection where possible. Validate
MP2 controls and population bound by `before_scf`, after symmetry, basis
and integral construction but before deferred guess loading. A bad count
precedes an unreadable restart; a postsolve split or unresolved cut does
not. After success check reference, gaps, cut, selected spaces, mask,
memory and arithmetic in order.

| Condition | Kind and location |
| --- | --- |
| Invalid method name or MP2 key/value | `invalid_input` at offending path |
| ROHF or unavailable scalar | `unsupported` at `method.name` or `numerics.scalar_type` |
| M3 iteration exhaustion | `not_converged`, null |
| Split copy or unresolved core cut | `invalid_input` at `mp2.frozen_core`, identify spin and boundary |
| Payload limit too small | `invalid_input` at `mp2.memory_mib` |
| Tensor extent beyond representable range | `unsupported`, null |
| Inadequate achieved convergence, metric, projector, leakage, rank, reference gap, denominator or arithmetic failure | `numerical_failure`, null; identify check, spin/indices, measurement and gate as applicable |
| Impossible internal mapping or unexpected allocation failure | `internal_error` per runtime rules |

Exit 0 on success, 1 on error. No partial HF results or success side-cars
on calculation failure. Common late `io_failure` and per-file rules apply.

## Implementation parts and acceptance

Start after scientific review. Follow the [verification plan](../verification/mp2.md)
and update the manual with each user-visible change.

| Part | Acceptance before proceeding |
| --- | --- |
| A. Transformation | Rectangular intermediates and outputs versus direct AO, output bits and allocator across widths and types. |
| B. Symmetry | Typed handover, ranks, emitted tuples, paired leaves, visited prefixes, omissions, zeros and measured peak. |
| C. Energies | Actual sum work counters and bits, determinant resolvent, gates and calibration, freeze, rotations, additivity and on/off comparisons. |
| D. Application | Schema, errors, replay, side-cars, hostile subset, executable manual and coverage. |
| E. Exit | Cumulative M0–M6, samples, independent and bounded external comparisons, source and provenance review and whole-manual rerun against [exit criteria](../../ROADMAP.md). |

No ROHF partition, scaling, fitted, local, Laplace or noncanonical route.
Gradients, densities and natural orbitals belong to M10.
