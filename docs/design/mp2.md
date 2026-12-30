# Conventional MP2: transformation and energy

M6, accepted by the owner on 2026-12-19; normative. The [scope](../notes/mp2/m6-mp2-notes.md#scope)
is binding. The owner approved the
[three policy choices](../notes/mp2/m6-mp2-notes.md#proposals) on 2026-12-17. Technical design follows the [specification](../formulation/mp2/mp2.md)
and [derivation](../derivations/mp2/mp2.md).
For calibration and its limits see the [part C results](../verification/mp2.md#part-c-results)
and [review checks](../verification/mp2.md#c-review-results).
Part A implements the rectangular kernel; part B adds the final-group stream.
Part C consumes that stream in the library. Part D exposes the library through
[mahoqc-mp2](../../apps/mp2/main.cpp). ROHF came with M10, part A0:
[ROHF branch](#rohf-branch). The sections before it state the rules of RHF and UHF.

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
or UHF, since M10 also for [ROHF](#rohf-energy), in enabled real binary32, binary64, binary128 or MPFR at run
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
  reverse sign or screen. Reject nonfinite arithmetic throughout. A nonzero
  product, square or quotient that underflows to zero counts as zero
  ([rule and bounds](#lost-products); owner decision of 2026-12-27, before
  which it was refused).

### Borrowed state and reduction (clarified in implementation (M6 part C))

The [library interface](../../modules/posthf/include/mahoqc/posthf/mp2.hpp)
accepts no guess, orbitals file or solve callback. The caller attests that
these are the objects of the fresh solve. The presence of `options.prepare`
must agree with both final symmetry pointers. Its callback is not invoked
again. M3 history carries **signed** changes; take the magnitude only at
the gate. The [reference check](../../modules/posthf/src/spin_reference.cpp) scales
MO defects by their largest entry before the Frobenius reduction. Check
both reference gaps before either cut, and both cuts before gathering.
A split partner copy takes diagnostic precedence over a small separation
at that same cut. Keep the measured gaps distinct from the common gate.

The measurements and the core selection are public and neutral in
[`reference.hpp`](../../modules/posthf/include/mahoqc/posthf/reference.hpp)
since M9 (clarified in implementation (M9 part A); [contract](cc.md#neutral-interfaces)).
The MP2 caller keeps the validation, limits, order, texts and paths stated
here; those of ROHF are [below](#rohf-energy).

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
  ([`SCF-EQ-113`](../derivations/scf/hartree-fock.md#scf-eq-113)). The ordinary sums still run before it, only to find values that are not finite and to name their place.
- Reconstruction of the slices: $\tau_X\sqrt{K_{\mathrm r}}$ in place of $a_K\sqrt{K_{\mathrm r}}$, reported as `mp2_leakage`. This $\tau_X$ is that of the adaptation. The caller must hand over the adaptation of the same overlap as the SCF result, so that it is also the one of `mp2_metric`; this is not tested. Zero in a hand-made adaptation leaves $a_K$.
- Projectors: the larger of $a_{2K_{\mathrm r}}$ and
  $e\operatorname{cond}_{\mathrm r}$, times the same factors as before.
- Unchanged: the limit of the off-species entries, the test for values that are not
  finite in every running sum, all energy gates, and the order of the checks.
- A spectrum without a limit is `numerical_failure` "the overlap spectrum gives no metric limit in this scalar type".

<a id="public-m4-handover"></a>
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
Refuse one that is not finite with the stage, output row, original MO column
and contracted index. Allow true zeros, cancellation, subnormals and
[products lost to underflow](#lost-products). Diagnostic-only projector,
leakage and reconstruction norms retain their finite and gate checks. No
per-product instrumentation of diagnostic BLAS or eigensolvers is required.
The AO quarters and subsequent energy arithmetic retain their own checks for
values that are not finite.

<a id="lost-products"></a>
### Products lost to underflow

Owner decision of 2026-12-27. Until then a nonzero product that became zero was refused. Now it **counts as zero**, as in [M9](cc.md#residual) and in the singles and densities of M10.
The rule holds in the four quarters of the transformation, also when CI calls it, in the sums of the slices, for the square and the quotient of each double, and for half of the RHF density, which MP2 and CI form for their [reference checks](#gates). Values that are not finite are refused as before.

*Why the old rule was wrong.* Coefficients that vanish by symmetry are rounding errors of any size. Whether the product of two of them underflows depends on the BLAS kernel, so that a correct input was accepted on one processor and refused on another. The test also did not measure accuracy:
a product that is just large enough to stay a subnormal number has an absolute error of the same size as a lost one, and was always accepted.

*One operation.* Let $t_{\min}$ be the smallest normal number and $\lambda$ the largest error of a rounded operation whose exact result is smaller than $t_{\min}$, lost or not. Rounding to nearest gives $\lambda\le\tfrac12t_{\min}$, and in the binary types, which have subnormal numbers ([no flush to zero](scalar-types.md)), $\lambda=\tfrac12e\,t_{\min}$:

| Scalar | $t_{\min}$ | $\lambda$ |
| --- | ---: | ---: |
| binary32 | 1.2e-38 | 7.0e-46 |
| binary64 | 2.2e-308 | 2.5e-324 |
| binary128 | 3.4e-4932 | 3.2e-4966 |

In MPFR $t_{\min}$ is far below these. The bounds that follow are absolute, to first order, and leave out the rounding of the lost amounts themselves. They are bounds on this one cause and not on the whole rounding error. They count every product as lost.

*What the bounds are relative to.* Normalized AOs and orbitals with $C^TSC=1$, energies in hartree. Let $s$ be the smaller of 1 and the smallest retained eigenvalue of $S$; $s\ge64e$ with the [default cutoff](scf.md#thresholds). Then every column of $C$, $X$ and $B$ and every row of $B$ has a Euclidean norm of at most $s^{-1/2}$, thus a sum of magnitudes of at most $c=(K/s)^{1/2}$.
Let $G$ be the largest magnitude of an AO integral, in hartree.

| Sum | Loss of one element, at most |
| --- | --- |
| $SC$ | $K\lambda$. The accurate product, which gives the numbers, has two such errors per product: $2K\lambda$ |
| $Y=X^T(SC)$ | $K\lambda(1+2c)$ |
| $L=U^TY$ | $K\lambda+K^{1/2}$ times the line above |
| Slices $B_tL_t$ | $\delta_C=K\lambda+c$ times the line above, together at most $5K^{5/2}\lambda/s$ |
| Four quarters | $K\lambda(1+c+c^2+c^3)$ from their own products, and $4K\delta_Cc^3G$ from the slices: together $\delta_g$ for each $(ia\vert jb)$ |
| Square and quotient of one double | $\lambda/(2g)+\lambda$, from $\lvert\Delta\rvert>2g\ge16\sqrt e$ hartree |

The denominator cannot magnify the loss further, because the [gate](#gates) has a floor: $g\ge8\sqrt e\,L_E$ and $L_E\ge1$ hartree. Let $x$ bound the magnitude of the coupling of every double, $(ia\vert jb)$ for opposite spins and $(ia\vert jb)-(ib\vert ja)$ for equal spins. Therefore the energy of $N$ doubles changes by at most
$N\left((4x\delta_g+4\delta_g^2+\lambda)/(16\sqrt e)+\lambda\right)$, in hartree.

*Size.* The worst case above is binary32 with the smallest eigenvalue that the default cutoff keeps. For $K=100$, $c=3.6\cdot10^3$, $G=x=1$ hartree and half of the orbitals occupied, $N=9.3\cdot10^6$, it gives $\delta_g\le10^{-21}$ hartree and a change of the energy of at most $10^{-11}$ hartree, while the last digit of a binary32 energy of one hartree is $10^{-7}$. Without small eigenvalues, $s=1$, the change is below $10^{-24}$ hartree.
The two operations of the energy alone contribute less than $2\cdot10^{-36}$ hartree.
These numbers hold for the stated scales and no longer for every input: the bound grows with $K$, $G$, $x$ and $1/s$, and a smaller `overlap_eigenvalue` allows a smaller $s$. With $K=300$ and the other scales as above it is $5\cdot10^{-8}$ hartree. A larger bound is not an observed loss; the [measured one](../verification/mp2.md#m6-range) did not change a printed digit.

- *CI.* The active integrals have the error $\delta_g$ without the part of the slices. With $n$ active orbitals the Hamiltonian changes by an operator of norm at most $2n^4\delta_g$ (four spin combinations, the factor one half, products of creation and annihilation operators of norm at most one), and no eigenvalue changes by more than this norm, counted in ascending order. Within an unresolved cluster of states the single vectors, and with them the densities of single states, are not fixed by this.
- *Half density.* An error of $\lambda$ in each element changes an element of the Fock matrix by at most $3K^2G\lambda$. The matrix serves the [reference checks](#gates) and the densities of M10; no energy is formed from it.
- *Checks.* On these scales a loss changes a projector or an off-species entry only by amounts far below $e$. The denominators come from the orbital energies and do not change; the half density can change the measured defect, and with it the gate, by the amount above. As with any rounding error, a value that lies on its limit can fall on either side, and the bounds hold for a fixed choice of species, orbitals and roots.

*Rounding error or true value.* The program cannot tell a tiny true product from the rounding error of a zero, and need not: both are below the bounds, in hartree. **The bounds are absolute, not relative.** Whoever calculates a quantity that is itself of this size gets a number with few or no correct digits, or exactly zero, without a message.
This is not new: HeH+ in STO-3G at a distance of 14 bohr has a true correlation energy of $-1.3\cdot10^{-36}$ hartree; binary32 gave and gives $-2.7\cdot10^{-41}$, wrong in every digit although no product was lost. From 15 bohr on the old rule refused it, now the result is zero. A wider type extends the range; it does not promise correct digits of such a number.
The [record](../verification/mp2.md#m6-range) has the measurements.

*Integrals.* The rule of the [integrals](integrals.md#range-of-the-scalar-type) is another one and stays: there a lost factor can be multiplied by a large one later.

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
including system, single-kind basis, `method.name` (`rhf`, `uhf` or, since M10, `rohf`), guess,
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
No new warnings for RHF and UHF; [ROHF](#rohf-contract) has two.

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
syntax checks. Validate
MP2 controls and population bound by `before_scf`, after symmetry, basis
and integral construction but before deferred guess loading. A bad count
precedes an unreadable restart; a postsolve split or unresolved cut does
not. After success check reference, gaps, cut, selected spaces, mask,
memory and arithmetic in order.

| Condition | Kind and location |
| --- | --- |
| Invalid method name or MP2 key/value | `invalid_input` at offending path |
| Unavailable scalar | `unsupported` at `numerics.scalar_type` |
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

No scaling, fitted, local, Laplace or noncanonical route. M6 has no ROHF
partition; [M10](#rohf-branch) adds one.
Gradients, densities and natural orbitals belong to M10.

<a id="rohf-branch"></a>
## ROHF branch (M10, part A0)

Proposed on 2026-12-26, reviewed and judged by AI agents, accepted by the owner on 2026-12-30. Both steps are implemented (2026-12-27; results of [step 1](../verification/mp2.md#rohf-step-1-results) and [step 2](../verification/mp2.md#rohf-step-2-results)). Mathematics: [`MP2-EQ-009`](../formulation/mp2/mp2.md#mp2-eq-009)–[`MP2-EQ-014`](../formulation/mp2/mp2.md#mp2-eq-014).
Scope and sources: [M10 notes](../notes/mp2/m10-mp2-gradients-notes.md#scope). Acceptance: [plan](../verification/mp2.md#rohf-plan). RHF and UHF keep every rule, number and message of the sections above.

**Idea.** The doubles of ROHF are those of UHF with other orbitals and energies. The orbitals, checks and core are those that [`cc::make_reference`](cc.md#reference) already made for ROHF before this part. New are the singles, one sum over a matrix, and the output. The code is therefore made in two steps, each reviewed and committed alone:

| Step | Content | Visible change |
| --- | --- | --- |
| 1 | The ROHF part of the reference moves from `cc` down to `posthf`; `cc` calls it | None: every output of every program stays bit-identical, errors and their order included |
| 2 | `posthf::mp2` and `mahoqc-mp2` accept ROHF | ROHF runs; outputs of all inputs accepted before stay bit-identical |

The direction is given by the dependency rule: `cc` depends on `posthf`. A second copy in `posthf` would let the references of MP2 and CC drift apart. No module, no dependency and no input key is new.

<a id="open-shell-reference"></a>
### Step 1: open-shell reference in `posthf`

Implemented on 2026-12-27. The header [`open_shell.hpp`](../../modules/posthf/include/mahoqc/posthf/open_shell.hpp) is neutral like [`reference.hpp`](cc.md#neutral-interfaces): values and a `ReferenceStatus`, no limits, texts, input paths or CC types. The step works on one spin at a time, so that a caller can test between two calls. The provisional names of the plan were kept.

| Function | Returns | Left to the caller |
| --- | --- | --- |
| `over_orbitals(F, C)` | $C^TFC$, for every reference | |
| `open_shell_blocks(f_alpha, f_beta, n_alpha, n_beta)` | `OpenShellBlocks`: Frobenius norms of the three blocks [`CC-EQ-026`](../formulation/cc/cc.md#cc-eq-026) and, for each spin, the largest magnitude of a diagonal element | $d_{\mathrm s}$, the comparison and its order |
| `semicanonical_spin(C, F, f, S, blocks, labels, occupied, stage)` | `SemicanonicalSpin` below, from [`scf::canonicalize`](../../modules/scf/include/mahoqc/scf/scf.hpp) over the **full** occupied and the full virtual space | $\tau_X$, the reduction limit, both comparisons, metric first |
| `occupied_virtual_norm(f, occupied)` | Frobenius norm of $f_{ia}$ over all occupied orbitals, for every reference | Limit, if there is one; reporting |

| Member of `SemicanonicalSpin<Real>` | Content |
| --- | --- |
| `rotation` | $U^{\sigma}$, all retained orbitals, $C^{\sigma}=CU^{\sigma}$ |
| `coefficients`, `energies`, `labels` | $C^{\sigma}$, $\epsilon^{\sigma}$ and labels of **all** retained orbitals, occupied first, numbered from zero for the spin |
| `fock` | Physical $f^{\sigma}$ in $C^{\sigma}$, all blocks as computed, nothing set to zero |
| `occupied` | Number of occupied orbitals |
| `metric`, `reduction`, `block_norm` | Defect $C^{\sigma T}SC^{\sigma}-I$ with the accurate product, defect of the two diagonal blocks, norm $\lVert B_{\sigma}\rVert_F$ of the reduction limit |

- The object owns its matrices and refers to nothing of the SCF result. It keeps the rotation and the single frozen orbitals, which `cc` drops today and which the ROHF gradient needs. RHF and UHF are not given this type in A0; since part A there is [one type for all three references](mp2-gradients.md#spin-reference), into which its members are moved.
- Limits after the [metric step](#metric-step): `scf::metric_limit(result)` for both metric tests; $a_K\max(1,\lVert B_{\sigma}\rVert_F)$ for the reduction, with $a_K$ and not $\tau_X$.
- `cc` keeps its order, texts, `cc.frozen_core` location and types, and builds its active columns, active Fock matrix and frozen density from the object. The arithmetic moves unchanged: same operations in the same order, norms scaled as now. A failure inside the helper is a status that `cc` turns into its present message.
- The core comes from the existing `select_core`, called with the semicanonical energies and labels.

Clarified in implementation (M10 part A0, step 1):

- *Status of each value.* Every norm except the [scale](#reduction-scale) `block_norm` is a `ReferenceDefect` with its own status, since the caller judges them in its own order: `metric` can be refused before `reduction` is looked at, and a block of alpha before one of beta. The diagonal elements are given for each spin, because the message about one that is not finite names the spin.
- *Norm of a block that is not finite* although its elements are: `nonfinite_result`, and `value` holds it, unlike in `metric`, which comes from `metric_defect`. `cc` compares it with the limit in the usual order.
- *Failures inside `scf::canonicalize`* (labels, eigensolver, an operator that is not finite) remain its own errors and pass through; their text names the `stage` of the caller. All others are a status. Matrices whose shapes do not fit give `inconsistent`; for `over_orbitals` this is an `internal_error` of the matrix product.
- *Elements read.* A block is read as $f_{ia}$, never as $f_{ai}$, and the sum of a norm runs over $i$ inside $a$. This fixes the last digit.
- <a id="reduction-scale"></a>*Scale of the reduction limit.* `block_norm` is a plain number without a status. It is set only if `reduction` is `measured` or `nonfinite_result`; otherwise shapes or elements failed, and it means nothing. **It can be infinite or NaN although `reduction` is measured**, and the reverse. Example: levels of 3/4 of the largest number of the type are diagonal, so that the reduction is zero; with one of them in each class the combined norm is infinite, with two in one class the norm of that class is infinite and the combination NaN.
  The caller therefore tests the scale itself before it forms a limit, since $\max(1,\mathrm{NaN})$ is 1 in the code.
- *What the callers do with it.* `cc` and [`mp2`](#rohf-energy) refuse an infinite scale and a NaN alike, as "nonfinite limit of the … semicanonical reduction defect", after the test that the defect is finite and before the comparison. `cc` does so since 2026-12-27 (owner decision). Before, since M9, it refused an infinite scale only: a NaN was not noticed, the limit became $a_K$, and the reference was accepted if its defect was within that. That limit is never larger than one with a finite scale, so that no defect passed that should not. It needs levels near the largest number of the type.
- `cc` moves coefficients, Fock matrix, energies and labels out of the object into its own types and still drops the rotation. The largest diagonal element of RHF and UHF is found in `cc`, as before.

<a id="rohf-energy"></a>
### Step 2: energy

`Mp2Reference` and `Mp2Options` stay as they are. `mp2` accepts `scf::Method::rohf`, also with $N_{\alpha}=N_{\beta}$, which is **not** handed to RHF. `Mp2Result` gets one optional member with the singles and the measured values of the reference, empty for RHF and UHF.

Order after the common validation of the borrowed data; within a step alpha comes before beta:

1. Achieved energy change and orbital gradient, as M6.
2. Metric defect of the SCF orbitals at most $\tau_X$.
3. Physical spin Fock matrices with the compensated sums of the SCF run; the three stationarity blocks at most $d_{\mathrm s}$.
4. Semicanonical step of each spin; metric at most $\tau_X$, then the reduction. The defect must be finite, then the [scale](#reduction-scale) `block_norm`, which is tested itself and before the limit is formed: infinite **or NaN** is `numerical_failure` "nonfinite limit of the … semicanonical reduction defect" with the spin.
5. $L$, $d$, $g$ from the [ROHF row of the M9 table](cc.md#reference), with $r$ the largest reduction defect and never the occupied–virtual block; the gap of each spin above $g$.
6. Core of each spin: whole copies, then a cut above $g$. Errors at `mp2.frozen_core`.
7. [Slices](#public-m4-handover) of both spins from $C^{\sigma}$ and the new labels, with all M6 tests of projectors, off-species entries and reconstruction in their present limits.
8. Memory plan, stream and doubles by the **UHF path**: `aa`, `bb` and `ab` with two sets of slices and $\epsilon^{\sigma}$; mask, gates and summation order unchanged.
9. Singles, sums, total.

Steps 1 to 6 are those of `mahoqc-cc` in its order, elements and scales that are not finite included. An input that both accept must give the same measured values and cores in both programs, bit for bit.

**Singles.** For each spin one compensated sum over active $i$ ascending and, inside, $a$ ascending, of $f_{ia}\,(f_{ia}/\Delta)$ with $\Delta=-(\epsilon_a-\epsilon_i)$. $\Delta$ must be below $-g$; this follows from step 5 and is tested as an invariant for every pair.

- *No mask.* Every active pair is used, also with symmetry. In particular no selection by equal rows: for a conjugate pair of species [elements between different rows are allowed](../formulation/mp2/mp2.md#rohf-symmetry) and can carry the whole contribution.
  Between inequivalent species $f_{ia}$ is a rounding error, expected of order $eL$ in a well-conditioned frame and up to the order $e\operatorname{cond}_{\mathrm r}L$ in a nearly dependent one (an estimate, not a tested limit), and enters squared.
  The [slices](#public-m4-handover) find orbitals that left their species. They say nothing about a coupling in the Fock matrix; that is covered by the comparison of runs with symmetry on and off, which has a [budget](../verification/mp2.md#rohf-plan).
- *Range.* A lost product counts as zero, since 2026-12-27 [as in the doubles](#lost-products). $f_{ia}$ contains rounding errors and SCF residuals of any size, so that a tiny one is normal. As in [M9](cc.md#residual) a lost product changes the sum by at most the smallest normal number for each pair. A result that is not finite is `numerical_failure` "MP2 singles" with the spin and pair.
- *Order of sums.* $E_{\mathrm S}=E_{\mathrm S}^{\alpha}+E_{\mathrm S}^{\beta}$; the correlation is $(E_{\mathrm{SS}}+E_{\mathrm{OS}})+E_{\mathrm S}$; then the total.
- *Empty sets.* Without an active hole or a virtual orbital the singles of the spin are exactly zero. Singles can be nonzero where no double exists, so that the shortcut "no double, zero energy" of M6 holds for the doubles only.

**Memory.** `mp2.memory_mib` keeps its meaning, additional rank-four payload. The doubles go through the planner of UHF. Its minimum, batch width and byte count are those of a UHF run with the same number of basis functions, scalar type and precision, slices, species of the orbitals, mask, core and limit; equal numbers of orbitals alone are not enough. ROHF saves nothing, since the orbitals of the spins differ.
Singles and reference are matrices: at most $U^{\sigma}$, $C^{\sigma}$, $F^{\sigma}$, $f^{\sigma}$ and two temporaries for each spin, about $12K^2$ numbers if all are kept to the end. This is a count of these matrices and not a measured peak: the work arrays of the eigensolver, the accurate product, the conversion of input and the data of the symmetry are not in it. None of this is charged, like the matrices of M6, and the manual says so. The transformation of all three integral sets from a single one, which [Knowles et al.](../references/bibliography.md#knowles-1991) point out, is not used.

**Scalar types.** The four real types, one source, no demotion. All constants follow from $e$, $K$ and measured values as above.

**Cost.** Two spins of the UHF transformation; the singles take $O(n^2)$ after matrix products of $O(K^3)$.

<a id="rohf-energy-clarified"></a>
Clarified in implementation (M10 part A0, step 2), in [`energy.cpp`](../../modules/posthf/src/energy.cpp):

- *Place.* Since M10 part A the reference, steps 1 to 6 for ROHF and the checks of RHF and UHF, is made by [`make_spin_reference`](mp2-gradients.md#spin-reference), which `mp2` calls; order, limits, texts and every measured bit are unchanged.
- *Result.* The optional member is `Mp2Result::open_shell`, of type [`Mp2OpenShell`](../../modules/posthf/include/mahoqc/posthf/mp2.hpp). It has the singles, every measured value with its limit and the semicanonical energies, and no orbitals.
- *Texts.* The checks that exist for RHF and UHF keep their texts: achieved accuracy, `alpha metric`, `reference gap`, `frozen boundary`. The new ones name the check as `cc` does, for example "MP2 alpha open-virtual Fock block=… must be at most …". The metric of the SCF orbitals is one number for both spins and is reported for alpha.
- *Elements of $f$ that are not finite*, corrected after the review: as in `cc` those of all three stationarity blocks are refused, "MP2 nonfinite Fock matrix", before the first norm is compared, and those of $f_{ia}$ of a spin after both gaps and before the core of that spin.
- *Norm that overflows.* A block, metric or reduction whose elements are finite and whose norm is not is refused as "nonfinite …" when its turn comes.
- *`fock_coupling`.* If only the norm of $f_{ia}$ overflows, `mp2` refuses it after the singles, "MP2 nonfinite … occupied-virtual Fock block". `cc` has no such test. An overflow in the singles is reported first, with its pair.
- *Sum of the singles.* The compensated update is the one of the doubles. A sum that is not finite is refused with the pair after which it was seen.
- *Output.* The function that both programs call is `add_reference_checks` in [`reference_checks.hpp`](../../apps/common/reference_checks.hpp); each program fills its argument from its own library types.
- *Data that do not fit*, for example a record without `restricted_open`, are `internal_error` as before. `unsupported` for ROHF is gone from the library and from the program.

<a id="rohf-contract"></a>
### Input, output and errors of `mahoqc-mp2` for ROHF

`method.name` accepts `rohf`. All other keys, defaults and ranges stay; `mp2.frozen_core` counts orbitals of **each** spin among its own semicanonical ones. Restart files are those that `mahoqc-scf` accepts for ROHF. Schema versions stay: the change is additive.

| Member of `results.mp2` | For ROHF |
| --- | --- |
| `alpha_alpha`, `beta_beta`, `same_spin`, `opposite_spin` | Doubles only, as UHF |
| `singles`, `alpha_singles`, `beta_singles` | New, after `opposite_spin`, hartree: $E_{\mathrm S}$ and its two parts. **Absent** for RHF and UHF, whose outputs do not change |
| `correlation`, `total` | Singles included |
| `alpha`, `beta` | As UHF. `frozen` numbers semicanonical orbitals of the spin, **not** columns of the coefficient file; `gap`, `freeze_gap` from semicanonical energies |
| `canonical_defect` | $r$, the largest reduction defect |
| `reference_checks`, `semicanonical` | New, last before `blocks`; the members of [`mahoqc-cc`](cc.md#executable-contract), written by one function in `apps/common` that both programs call. Absent for RHF and UHF |
| `blocks` | Counts for the doubles, as UHF |

Thresholds: `mp2_resolution`, `mp2_gap`, `mp2_metric` and the others keep names and meaning. `mp2_denominator` is that of the doubles and null without one; the singles are tested against `mp2_gap`.

Two warnings, for `rohf` only and always, with symmetry on or off: "spin_squared is that of the reference determinant; the first-order wave function is in general not a spin eigenfunction", and "stability of the ROHF solution was not tested". The second carries out the [owner decision](../notes/mp2/m10-mp2-gradients-notes.md#scope) on stability for this first program of M10. The warning of the [SCF](scf.md) with a constrained symmetry stays beside it. RHF and UHF outputs of `mahoqc-mp2` do not change; the programs of the later parts say the same for every reference. The densities, orbitals and `energy` of the output stay those of the ROHF reference.

| Condition, in this order after the SCF | Kind and location |
| --- | --- |
| SCF accuracy, metric, stationarity, metric or reduction after the step, gap | `numerical_failure`, null; the check, spin, value and limit. Prefix `MP2` in place of `CCSD reference` |
| Core splits a copy, then cut not separated | `invalid_input` at `mp2.frozen_core` |
| Projector, leakage, rank; memory; arithmetic of the doubles, then of the singles | As M6 |

Before the SCF nothing changed, except that `rohf` is no longer refused. An open shell with `rhf` and the like fail as in `mahoqc-scf`. No partial results.

**Regression harness.** The checks of a stored run have for ROHF ([list](regression-harness.md#mp2-checks)): sum of the parts, sign of every component, singles within [`MP2-EQ-120`](../derivations/mp2/mp2.md#mp2-eq-120) computed from `fock_coupling` and `gap` (all occupied orbitals and the gap before freezing: a weaker bound than that over active ones, and valid), and the existing checks of `reference_checks` and `semicanonical`.

**Changed with the code of step 2** (done on 2026-12-27): the refusal tests in [`test_mp2.py`](../../apps/mp2/tests/test_mp2.py) and [`test_energy.cpp`](../../modules/posthf/tests/test_energy.cpp), the [manual page](../manual/mahoqc-mp2.md), the [schema document](input-output-schema.md), the echo and replay tool, the reference policy and failure table above, and the texts of `cc.md` on the neutral interfaces.

**The manual states** ([page](../manual/mahoqc-mp2.md#rohf-second-order-energy)): which orbitals and terms define the energy, with both names in the literature and that ROMP2 of Amos and others is another number; the order of semicanonical step and core, and that the core is that of `mahoqc-cc` and not of `mahoqc-ci`; that singles can be nonzero without doubles; that a closed shell given as `rohf` keeps singles of the size of the squared SCF residual; that occupations should be given where automatic filling ends in another state;
that the first CCSD iteration generally gives a different correlation energy, though the two agree when $X=0$; that neither stability nor spin purity is certified; an open gap and a converged run do not show stability.

**Choices made here.** The names and the cut of the functions, the evaluation order of the singles, the acceptance of lost products, the missing mask, the names and places of the new output members, the texts and the factor and cases of the tests are engineering decisions of this design. They follow from the rules of M6 and M9 or from the equations and have no literature source; they are to be tested as such.

<a id="rohf-deferred"></a>
**Not in A0:** amplitudes kept for later use, densities, gradients, new modules, a common reference type for all methods, other partitions, spin projection. Later parts are listed in the [roadmap](../../ROADMAP.md#m10-parts).
