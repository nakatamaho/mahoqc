# Coupled cluster: the `cc` module and `mahoqc-cc`

M9, documents reviewed, judged, revised and rechecked on 2026-12-24 by AI agents; accepted by the owner on 2026-12-24. M9 was accepted by the owner and closed on 2026-12-26 ([closure run](../verification/cc.md#closure-run)). Part A is implemented, reviewed and judged (AI agents, 2026-12-24): the [neutral interfaces](#neutral-interfaces), the C++ module with [amplitudes](#amplitudes), [interface](#contraction-interface) and [AO backend](#ao-backend), and the [verifier and mathematical checks](../verification/cc.md#record-part-a-verifier). Part B is implemented, reviewed and judged (AI agents, 2026-12-25; [corrections](../verification/cc.md#record-part-b-fixes)), in two steps: the residual and energy in [spin blocks](#residual) and the [memory plan](#memory) of CCSD ([record](../verification/cc.md#record-part-b-first-step)); the [solver](#solver) with its DIIS and the RHF and UHF [references](#reference) ([record](../verification/cc.md#record-part-b-second-step)). Part C, the [closed-shell residual](#closed-shell-residual), its form of the solver and [`t1_diagnostic`](#t1-diagnostic), is implemented, reviewed and judged (AI agents, 2026-12-25; [record](../verification/cc.md#record-part-c), [corrections](../verification/cc.md#record-part-c-fixes)). Part D, the ROHF [reference](#reference), the frozen core of all references and the [symmetry check](#symmetry), is implemented, reviewed and judged (AI agents, 2026-12-25; [record](../verification/cc.md#record-part-d), [corrections](../verification/cc.md#record-part-d-fixes)). Part E, the [triples](#triples) in both forms with their memory plan, is implemented, reviewed and judged (AI agents, 2026-12-25; [record](../verification/cc.md#record-part-e), [corrections](../verification/cc.md#record-part-e-fixes)). Part F, [`mahoqc-cc`](#executable-contract) with its [manual page](../manual/mahoqc-cc.md) and [`--version`](#version-option) for every executable, is implemented, reviewed and judged (AI agents, 2026-12-25; [record](../verification/cc.md#record-part-f), [corrections](../verification/cc.md#record-part-f-fixes)). Part G, the [regression cases, samples, external comparison and calibrations](../verification/cc.md#record-part-g), is implemented, reviewed and judged (AI agents, 2026-12-25; [corrections](../verification/cc.md#record-part-g-fixes)). The [memory of the symmetry check](../verification/cc.md#rank-cache) was corrected after part G; this is implemented, reviewed and judged (AI agents, 2026-12-26). The [default of `cc_residual`](#default-cc-residual) was changed after that; this is implemented, reviewed and judged (AI agents, 2026-12-26; [record](../verification/cc.md#residual-default)). This document maps the
[formulation](../formulation/cc/cc.md) to software; it defines no mathematics.
See the [derivation](../derivations/cc/cc.md), the [notes](../notes/cc/m9-cc-notes.md) with the owner
decisions, and the [verification plan](../verification/cc.md).

<a id="requirements"></a>
## Owner requirements and where they are met

| Requirement | Met by |
| --- | --- |
| RHF, UHF, ROHF; two formulations | [Formulations](#formulations) |
| No integrals with three or four virtual indices in the CCSD path | [Interface](#contraction-interface); the test backend counts requests |
| Other integral representations later | Tagged coefficient matrices are arguments; no operation returns the AO tensor |
| Residual separate from the solver | [Residual](#residual), [solver](#solver) |
| Terms usable for a later Jacobian-vector product [`CC-EQ-024`](../formulation/cc/cc.md#cc-eq-024) | Every term is a product of blocks and at most two amplitude factors, with dressing as the only place where singles enter |
| Independent determinant verifier | [`cc-oracle.py`](../verification/cc.md#record-part-a-verifier), implemented, reviewed and judged |
| Complex orbitals not prevented | [Complex scalars](#complex-scalars) |
| Memory limit only, no disk | [Memory](#memory) |
| Portability | [Portability](#portability) |

<a id="modules"></a>
## Modules and dependencies

`cc` is in [layer 4](architecture.md) and may depend on `core`, `linalg`, `scf`, `symmetry`, `posthf` and, since M11 part E, `rdm` through public headers; it links what it uses, in part A `core` and `linalg` (clarified in implementation (M9 part A)), from part B also `scf`, for its data, `spin_fock` and the DIIS system, and `posthf`, for the measurements of a reference (clarified in implementation (M9 part B)), and from part D `symmetry`, for the species, and more of both: `scf::canonicalize` and the rank decision (clarified in implementation (M9 part D)). It does not
depend on `ci`; `rdm` holds the [density matrices](cc-gradients.md#order-two) of M11. The comparison with full CI is made by tests and by the regression harness. JSON, `io`, `system`, `basis`,
`integrals` and the SCF driver belong to the application, as for M6.

Three pieces of existing private code are needed again. They contain refusals, messages and input paths of MP2 or private types of the SCF, so publishing them is an
extraction and not a move: the public part computes and measures, and the caller supplies limits, paths and texts.

| Piece | Today | Becomes |
| --- | --- | --- |
| Reference measurements and per-spin core selection of [M6](mp2.md#gates) | private in `posthf` | `mahoqc/posthf/reference.hpp`: achieved convergence, metric defect, defect against given energies, gaps, cut and split copy as values; MP2 keeps its order, wording and error paths in its own caller |
| Rank decision [`MP2-EQ-008`](../formulation/mp2/mp2.md#mp2-eq-008) | private in `posthf` | `mahoqc/posthf/rank.hpp`, returning a rank or a neutral status that the caller turns into its message |
| Bordered DIIS system for a **given** Gram matrix ([M3 policy](scf.md#diis-proposed-numerical-test)) | private in `scf` | `mahoqc/scf/extrapolation.hpp`: divides by the largest diagonal, solves, applies the rejection rules, returns coefficients or a rejection |

Acceptance: MP2 and SCF results, messages and the order of errors do not change. The outputs of **every** program that links the changed modules are compared with the
previous commit over the regression and sample inputs: `mahoqc-scf`, `mahoqc-mp2`, `mahoqc-ci`, `mahoqc-scf-gradient`, `mahoqc-optimize`, `mahoqc-frequencies`, and
`mahoqc-symmetry` if its target graph changes. This comparison is made by running the programs, not by running the regression tests. The new ROHF logic has its own tests and is not added to the MP2 path.

<a id="neutral-interfaces"></a>
### Neutral interfaces (clarified in implementation (M9 part A))

The three headers are public, compiled into `posthf` and `scf`, and instantiated for the enabled real types. No text, input path or limit of a method is in them.
A numerical or structural failure of the data is a status, not an exception; only the allocation of memory and, for the extrapolation, a violated argument contract throw.

[`reference.hpp`](../../modules/posthf/include/mahoqc/posthf/reference.hpp) measures one spin at a time, so that RHF, UHF and ROHF use the same functions. The caller supplies the orbitals and
energies of the spin; for ROHF they are the semicanonical ones. There is no ROHF logic in the header; since M10 it has a neighbour, [below](#open-shell-header).

| Function | Returns | Left to the caller |
| --- | --- | --- |
| `achieved_convergence(history)` | Magnitude of the last energy change and the last residual; nothing if the last row has no energy change | Limits, strictness of the comparison |
| `metric_defect(c, overlap)` | Frobenius norm of $C^T S C-I$, with the accurate product | $\tau_X$ of the [metric step](#metric-step) |
| `energy_defect(c, fock, energies)` | Frobenius norm of $C^T F C-\operatorname{diag}(\epsilon)$ for the **given** energies | Maximum over the spins, the gap limit $g$ |
| `reference_gap(energies, occupied)` | Lowest virtual minus highest occupied energy; no gap if either class is empty | Comparison with $g$ |
| `select_core(energies, occupied, count, labels)` | The `count` lowest occupied orbitals in ascending index order (equal energies: lower index first), the cut gap, and whether the cut splits a symmetry copy; no cut gap for a core of none or all | Comparison with $g$; which of the two findings is reported first |

`ReferenceStatus` is `measured`, `inconsistent` (shapes or counts), `nonfinite_entry` or `nonfinite_result`; other fields have a meaning only for `measured`. Labels are optional and are read only at a cut.
An unresolved cut is not a status, because the limit belongs to the caller: the function returns the gap, zero included.

<a id="open-shell-header"></a>
[`open_shell.hpp`](../../modules/posthf/include/mahoqc/posthf/open_shell.hpp) (M10 part A0, step 1, 2026-12-27) has the arithmetic of the ROHF reference, which was private in `cc` until then: $C^TFC$, the three blocks of [`CC-EQ-026`](../formulation/cc/cc.md#cc-eq-026), the semicanonical step of one spin with its measurements, and the norm of $f_{ia}$, which RHF and UHF use as well. The contract is in the [design of MP2](mp2.md#open-shell-reference). `cc` keeps limits, order, texts and `cc.frozen_core`; no result and no message changed. [`posthf::mp2`](mp2.md#rohf-energy) calls the same functions with limits and texts of its own (step 2); a test compares the measured values and the order of both.

[`rank.hpp`](../../modules/posthf/include/mahoqc/posthf/rank.hpp) has the class `InvariantRanks`, which borrows the adaptation and the catalogue and returns a `RankDecision` for four species in any order.
`RankStatus` is `resolved`, `inconsistent`, `unresolved` (no unique integer in the interval), `unresolved_precision` and `vacuous_allowance` (the character allowance), `product_range` or `sum_range` (integer overflow).
Without symmetry every rank is one. Only `resolved` with rank zero permits an omission.

[`extrapolation.hpp`](../../modules/scf/include/mahoqc/scf/extrapolation.hpp) has `extrapolate(gram, conditioning_limit, affine_limit)`. The caller scales its vectors and forms the Gram matrix; the function
owns the division by the largest diagonal, the solve and the tests, and returns the coefficients or the reason of the rejection: `nonpositive_scale`, `nonfinite`, `eigensolver`, `ill_conditioned`, `affine_sum`, `backward_error`,
tested in this order. The limits of the [M3 policy](scf.md#diis-proposed-numerical-test) are $64e$ and $8\sqrt e$. The order is one to 8 in binary32 and binary64 and one to 30 in wider types ([since 2026-12-28](scf.md#diis-length), before one to eight in all); any other shape is `internal_error`. Pruning, the retry, the assembly of the
extrapolated vector and its finiteness stay with the caller. A zero Gram matrix is a rejection; the caller recognizes zero vectors before it forms one.

The per-spin core selection serves all three references; for ROHF `cc` and, since M10, [MP2](mp2.md#rohf-energy) pass it the [semicanonical](#reference) orbitals and energies. The rule of [M7](ci.md) for ROHF, a common core of closed orbitals, is not used here. The rectangular transformation of M6 is **not** reused: it takes one coefficient matrix per spin, evaluates scalar dots and
prunes by species, while the dressed blocks need different matrices for creation and annihilation indices and are formed in every iteration.

Public types, all templated over the scalar:

| Type or function | Content |
| --- | --- |
| `ReferenceSpace<Scalar>` | Per spin: active occupied and virtual coefficients, $f^{\sigma}$ over them, $\epsilon^{\sigma}$, species codes; frozen density per spin; energies; measurements of the checks |
| `Amplitudes<Scalar>` | Singles per spin; doubles $\alpha\alpha$, $\beta\beta$, $\alpha\beta$, or one closed-shell set |
| `ContractionBackend<Scalar>` | The [interface](#contraction-interface) |
| `residual(space, backend, amplitudes)` | Residual and correlation energy; no state, no knowledge of the solver |
| `solve(space, backend, options)` | Converged amplitudes, energies and history; after `not_converged` only an internal trace for tests |
| `solve_with_triples(reference, group, backend, options)` | CCSD(T) in one call: all refusals that need no amplitudes, the iteration, `check_forbidden`, then $E_{(\mathrm T)}$ and its components ([interface](#triples-interface)); clarified in implementation (M9 part E) |

<a id="formulations"></a>
## Formulations

| `method.name` | `auto` | `closed_shell` | `spin_orbital` |
| --- | --- | --- | --- |
| `rhf` | closed shell | [`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021), [`CC-EQ-033`](../formulation/cc/cc.md#cc-eq-033)–[`CC-EQ-034`](../formulation/cc/cc.md#cc-eq-034) | [`CC-EQ-013`](../formulation/cc/cc.md#cc-eq-013)–[`CC-EQ-017`](../formulation/cc/cc.md#cc-eq-017), [`CC-EQ-031`](../formulation/cc/cc.md#cc-eq-031)–[`CC-EQ-032`](../formulation/cc/cc.md#cc-eq-032) with equal orbitals for both spins |
| `uhf`, `rohf` | spin orbitals | `invalid_input` | same |

"Spin orbitals" always means spin blocks; [`CC-EQ-008`](../formulation/cc/cc.md#cc-eq-008)–[`CC-EQ-010`](../formulation/cc/cc.md#cc-eq-010) over a single list of spin orbitals is a definition for tests and is not in the
library. For RHF with `spin_orbital` the equality of the two spins is **not** imposed: all blocks are computed, which makes the run a test
of the closed-shell form. The same-spin blocks are held as full arrays; antisymmetry is kept by construction, by evaluating the unique
elements and copying.

Clarified in implementation (M9 part C). The formulation is an argument of [`make_reference`](../../modules/cc/include/mahoqc/cc/scf_reference.hpp), of type `Formulation`; `resolve` turns `automatic` into one of the other two by the table and refuses `closed_shell` for UHF and ROHF. The `ReferenceSpace` it returns has a form, and that form selects the equations of the residual and of the solver; neither has an argument of its own for it.
In the closed-shell form the space holds **one** set of coefficients, one $f$ and one frozen density, each of one spin, and the second element is empty, so that nothing is held or charged twice. All tests of the reference are the same in both forms.

<a id="reference"></a>
## Reference

Run [M3/M4](scf.md) afresh in the working type, with the [M6 reference policy](mp2.md#gates): achieved convergence within the smaller of the
requested and default thresholds, metric defect at most $\tau_X$ of the [metric step](#metric-step), as in M6. M9 closed with the limit $a_K$, which refused ordinary molecules with nearly dependent bases ([measurement](../verification/cc.md#reference-metric)). A restart file supplies a
guess only. A broken spatial symmetry needs a compatible group or `symmetry.enabled: false`.

**Two stages of limits.** Every limit uses only quantities known when it is applied. With $e=2^{1-p}$ and all energies in hartree:

| Stage | Scale | Measured defect $r$ | Limit |
| --- | --- | --- | --- |
| Stationarity, in the SCF orbitals | $L_{\mathrm s}=\max(1,\max_{p\sigma}\vert f^{\sigma}_{pp}\vert)$ over all orbitals and both spins; for RHF and UHF not less than $L$ | norms of the blocks in step 2 | $d_{\mathrm s}=8\sqrt eL_{\mathrm s}$ |
| Spectrum: gaps, cut and denominators | RHF and UHF: $L=\max(1,\max\vert\epsilon^{\mathrm{SCF}}\vert)$, as M6. ROHF: $L=\max(L_{\mathrm s},\max\vert\epsilon^{\sigma}\vert)$ with the energies of step 3 | Frobenius norm of the deviation of $f^{\sigma}$ from the diagonal matrix of these energies. RHF and UHF: the **full** matrix, maximum over spins, as M6. ROHF: after step 3, the full occupied and the full virtual block, maximum over blocks and spins; never the occupied–virtual block | $d=8\sqrt eL$, $g=\max(d,4r)$ |

The physical spin Fock matrices of ROHF can have large off-diagonal elements in the SCF orbitals, also at the exact solution. This says nothing about the semicanonical energies, so $r$ is measured after the step only. The energies of the Roothaan operator
[`ROH-EQ-002`](../formulation/scf/hartree-fock.md#roh-eq-002) order nothing in `cc` and enter no limit.

<a id="metric-step"></a>
**Metric step (implemented on 2026-12-26).** The metric defects before and after the semicanonical step are measured with the accurate product and limited by
$\tau_X$ of [linear algebra](linear-algebra.md#metric-orthonormality) in place of $a_K$; `cc_metric` reports the limit in use. The reduction of the Fock blocks in step 3 is a different test, in
orthonormal coordinates. Its limit stays $a_K\max(1,\lVert B_{\sigma}\rVert_F)$ and must not follow $\tau_X$. A spectrum without a limit is refused as in [MP2](mp2.md#metric-step).

1. **Operators.** Form both spin Fock matrices with `scf::spin_fock` and the `compensated` flag of the SCF run. For RHF and UHF
   the M6 checks follow: measure $r$, also when nothing is frozen; every spin with both classes has a gap above $g$.
2. **Stationarity**, in the SCF orbitals, over all of them. The Frobenius norm of each block that must vanish is at most $d_{\mathrm s}$: $f^{\sigma}_{ia}$ for RHF and UHF; for ROHF separately
   $f^{\beta}_{\mathrm{co}}$, $f^{\alpha}_{\mathrm{ov}}$ and $f^{\alpha}_{\mathrm{cv}}+f^{\beta}_{\mathrm{cv}}$ [`CC-EQ-026`](../formulation/cc/cc.md#cc-eq-026). The SCF has driven them below a tighter threshold; the check
   detects a wrong handover or class assignment. The blocks are not set to zero: the equations take $f_{ia}$ as measured, for every reference. The three conditions are not imposed again after step 3, where the classes are mixed.
3. **Semicanonical step** (ROHF only) [`CC-EQ-027`](../formulation/cc/cc.md#cc-eq-027), per spin, separately in the **full** occupied and in the **full** virtual space. With symmetry off diagonalize the whole block. With symmetry on form for each species
   one matrix **over all its equivalent copies** in that space, diagonalize it, and apply the same copy rotation to every partner row, with the M4 conventions (one matrix for an ordinary species, one coupled Hermitian problem for a conjugate pair).
   Equivalent copies are coupled in general: a rotation inside each copy only would leave $f^{\sigma}$ nondiagonal. Copies of the closed and the open class mix for alpha, copies of the open and the virtual class for beta. No rotation crosses the occupied and the virtual space. Then test, whatever the gaps are:
   for each spin $\sigma$ require the metric defect of all its new orbitals to be at most $\tau_X$. Let $r_{\sigma}$ be the larger of its occupied and virtual block defects of the spectrum row, and $B_{\sigma}$ the block diagonal matrix of those two Fock blocks. Require $r_{\sigma}\le a_K\max(1,\lVert B_{\sigma}\rVert_F)$ in hartree; use $r=\max_{\sigma}r_{\sigma}$ for the common gate. A failed reduction is an error; raising $g$ would not make the triples denominators valid.
   The factor is provisional; part D [measured](../verification/cc.md#part-d-measurements) at most 0.03 of the limit in every type, and keeps it.
   The new orbitals are numbered from zero for each spin: whole occupied copies in ascending energy, ties in species order, then the virtual copies likewise.
4. **Gaps of ROHF.** The M6 check of step 1 with the semicanonical energies: for each spin with occupied and virtual orbitals the lowest virtual minus the highest occupied energy must exceed $g$. This
   is not implied by a stable solution, and a failure is reported as such. No level shift, no removal of small denominators.
5. **Freezing**, the M6 rule for each spin: the `cc.frozen_core` lowest occupied orbitals, by SCF energy for RHF and UHF and by $\epsilon^{\sigma}$ for ROHF. The same number for both spins; the spatial orbitals agree for RHF and may differ for UHF and ROHF. Range: zero to the smaller spin population.
   Only whole copies of a species, judged for each spin with its own copies. The first retained minus the last frozen energy of the spin must exceed $g$. Zero, or all occupied orbitals of a spin, is no cut there: nothing is compared and `freeze_gap` is null.
   A split copy is reported before a small separation. The virtual space, the energies and the diagonal form of the active blocks do not change, so no second diagonalization and no second gap test is needed.

**Why this order.** Programs differ in whether the core of an ROHF reference is frozen before or after the semicanonical step, and the energies differ. MahoQC follows the order that [Watts, Gauss and Bartlett (1993)](../references/bibliography.md#watts-1993), Section V, p. 8726, report for their own ROHF calculations: diagonalize over all occupied orbitals, then choose the core.
One rule for UHF and ROHF is the choice of MahoQC (owner decision of 2026-12-24); the paper does not require it and compares no programs. That the lowest orbitals are taken, by number, and the tests of the gap and of whole symmetry copies are rules of MahoQC.
All-electron energies do not depend on it. [M7](ci.md) freezes common closed orbitals of an ROHF reference, so that frozen-core ROHF energies of `mahoqc-cc` and `mahoqc-ci` belong to different active spaces.

**Denominators.** A denominator $\Delta$ is computed as the negative sum of positive particle–hole gaps. It must be below $-g$ for singles, $-2g$ for doubles and $-3g$ for triples. This follows from the gap tests and is tested as an
invariant for every excitation, with nonzero numerator or not.

An empty block has defect zero. For ROHF reduce and test every nonempty block and check the full metric even when the other block is empty. Only the gap comparison is skipped for a spin missing either class; its `gap` is null. Freezing all occupied orbitals of a spin preserves its pre-freeze `gap` and leaves no active holes of that spin. If no single and no double excitation exists, the correlation energy is exactly
zero, no iteration is made, and the solver members that would need one are null. If no triple exists, $E_{(\mathrm T)}$ is exactly zero and the triples plan is zero bytes.

**ROHF amplitudes.** For a fixed ROHF determinant and correlated space the CCSD equations are the spin-orbital ones of [Rittby and Bartlett (1988)](../references/bibliography.md#rittby-1988) (4)–(6), with the off-diagonal spin Fock terms, the occupied–virtual coupling included.
Their spin projection (7), (8) acts after the amplitudes are found and leaves the energy, a projection on the reference, unchanged. No spin adaptation is imposed on the amplitudes.

**Interface of the RHF and UHF reference** (clarified in implementation (M9 part B)). [`make_reference`](../../modules/cc/include/mahoqc/cc/scf_reference.hpp) takes the problem, the options and the result of an SCF run and returns the `ReferenceSpace` of both spins, $h$ over the AO functions, and every measured value with its limit. The backend is made from this $h$ and the AO tensor of the problem. RHF fills two equal spins from half of its density.
Metric, defect and gap are measured for both logical spins in every formulation. Two physical sets of orbitals exist only in spin blocks; the closed-shell form makes and keeps one, and its measured stationarity is the value of both spins (clarified after the review of part C).

- Order for RHF and UHF: energy change, orbital gradient, metric, gap, stationarity; within each check alpha before beta. The first two compare with the smaller of the requested and the default threshold and must be below it. An energy change is compared by its magnitude.
  Both metrics are tested before the Fock matrices are built.
- Before these checks the parts must fit together: also the overlap cutoff and the nuclear repulsion of options, problem and result, and the history, which has 2 to `max_iterations` rows numbered from one, a change in every row but the first, no negative residual, and the reported total energy in its last row. Problem, options and result must be those of one run; this is a precondition, and these checks do not prove it.
- A failed check, or a number that is not finite, is `numerical_failure`; the message names the check, the spin, the value and the limit. It has no input location: the library knows no input path. Data that do not fit together are `internal_error`.
- $L$ and $L_{\mathrm s}$ are taken over both spins, also where a limit is applied to one spin.
- The space carries $g$ (`gap_limit`), so that the solver tests the denominators with the same number as the reference.

<a id="reference-part-d"></a>
**ROHF, frozen core and the values for the output** (clarified in implementation (M9 part D)). `make_reference` has two more arguments: `frozen_core` and the `WorkingGroup` of the SCF labels, both members null without symmetry. Neither has a default in C++, because an omitted core would silently be another calculation; zero and an empty group are stated by the caller. The input default of `cc.frozen_core` stays zero. A caller passes the requested number and the **final** group of the SCF run, after any descent, and the same group again to [`check_forbidden`](#symmetry) after convergence and before the triples. The function gives the values of `reference_checks` and `orbitals` of the [output](#executable-contract) as data; the program of part F writes them.

- *Order for ROHF:* energy change, orbital gradient, metric of the SCF orbitals; the three blocks of step 2, the one of alpha first and the sum of both spins last; then for alpha and after it for beta the metric and the reduction of step 3; then the gaps of step 4. $L$ and $g$ need the energies of both spins, so no gap is tested before both reductions.
- *Frozen core.* `check_frozen_core` tests the range from the numbers of electrons alone, for use before the SCF; `make_reference` calls it as well. A split copy and a cut that is not separated are `invalid_input` at `cc.frozen_core`, as in [M6](mp2.md#gates). Alpha is judged completely, copy and separation, before beta. $f_{ia}$ and the stationarity are measured over **all** occupied orbitals.
- *Semicanonical step.* Since M10 [`posthf::semicanonical_spin`](#open-shell-header) makes the step and measures it; the tests stay here. In it [`scf::canonicalize`](../../modules/scf/include/mahoqc/scf/scf.hpp) makes the final in-class step of the SCF available: the same function, so that species, conjugate pairs, numbering and labels follow M4. It tests the structure of the labels, not that copies are equivalent. The metric and reduction tests here show that the new orbitals are orthonormal and that $f$ is diagonal in each class; they do not prove that copies are equivalent, that partners are oriented alike or that a label is physically right. That the labels are those of the same SCF run is a precondition.
  The norm $\lVert B_{\sigma}\rVert_F$ in the limit of the reduction can overflow to infinity or NaN; both are refused as "nonfinite limit of the … semicanonical reduction defect" before the comparison, a NaN since 2026-12-27 ([reason](mp2.md#reduction-scale)).
- *Orbitals.* The result holds for each spin, in every formulation, the energies and labels of all orbitals and the numbers of the frozen and of the active ones. Numbers count from zero.
- *Labels* must name species of the group and whole copies: rows consecutive from zero, inside one class, each copy number from zero to `copies` minus one exactly once over all retained orbitals of the spin. Copies of different species may interleave and copy numbers may come in any order. For ROHF the classes are those of the SCF, closed, open and virtual, with **both** boundaries. RHF and UHF are tested alike, although no step follows. Without symmetry the labels are empty. Anything else is `internal_error`.

The stability of the reference is not checked, nor is spin purity. For UHF and ROHF the CCSD wave function is not a spin eigenfunction in general; the output says
that $\langle\hat{\mathcal S}^2\rangle$ is that of the reference only.

<a id="amplitudes"></a>
## Amplitudes

Clarified in implementation (M9 part A). [`Amplitudes`](../../modules/cc/include/mahoqc/cc/amplitudes.hpp) holds either the blocks of
[`CC-EQ-012`](../formulation/cc/cc.md#cc-eq-012) or the closed-shell set of [`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018). This is the one definition of the index order; the first index varies fastest.

| Array | Element | Index order |
| --- | --- | --- |
| Singles of spin $\sigma$ | $t_i^{a,\sigma}$ | $(a,i)$ |
| Doubles $\alpha\alpha$, $\beta\beta$, $\alpha\beta$ | $t_{ij}^{ab,\sigma\tau}$ | $(a,b,i,j)$, with $a,i$ of the first and $b,j$ of the second spin |

- The matrix $(a,b)$ of a pair $ij$ is contiguous and is the `T` of `pair_ladder`. Every block is held in full. The block $\beta\alpha$ is not held; it follows from [`CC-EQ-012`](../formulation/cc/cc.md#cc-eq-012).
- The closed-shell set has one matrix of singles and the $\alpha\beta$ block. It exists for real scalars only; with a complex scalar it does not compile. Asking for a block that is not held is an `internal_error`.
- Indices count the active orbitals of their spin from zero. A class may be empty. Negative numbers, and numbers of elements beyond the range of `Index`, are an `internal_error` for both spins before anything is allocated. An object that was moved from can only be assigned to or destroyed.

<a id="contraction-interface"></a>
## Contraction interface

The residual and the triples ask for contractions with given coefficient matrices and never for a full integral tensor. Small blocks of the requested orbitals, with at most two virtual-like indices, are results of the interface; they are not a stored representation of the interaction.

A **tagged coefficient** is a matrix with AO rows and a tag for its free index: `hole` or `particle`. The tag names the index class of the columns, whatever was mixed into them: $X$ and $Y$ over virtual columns are `particle`, although $X$ contains occupied orbitals. The backend is constructed
with one one-body operator $h$ and one interaction and keeps them for its lifetime. All coefficients refer to the same AO basis.

| Operation | Result | Used for |
| --- | --- | --- |
| `fock(D_alpha, D_beta)` | AO matrices $\mathcal F^{\sigma}$ [`CC-EQ-006`](../formulation/cc/cc.md#cc-eq-006), for **nonsymmetric** densities with $D_{\nu\mu}$ in the index order of that equation. $D^{\sigma}$ contains the frozen orbitals of spin $\sigma$ and $h$ does not contain them, so that they are counted once and one $h$ serves two different cores | dressed one-body part |
| `block(sigma, tau, K1, K2, K3, K4)` | $\sum K^{\ast}_{1,\mu p}K_{2,\nu q}K^{\ast}_{3,\lambda r}K_{4,\kappa s}(\mu\nu\vert\lambda\kappa)$, `K1`, `K2` of spin $\sigma$, `K3`, `K4` of spin $\tau$ | dressed and undressed blocks with at least two `hole` tags |
| `pair_ladder(sigma, tau, T, R1, R2, L1, L2, consumer)` | for each pair of a batch, one at a time to the consumer, $\sum_{cd}(pc\vert qd)T^{cd}$ [`CC-EQ-035`](../formulation/cc/cc.md#cc-eq-035); `R1`, `L1` of spin $\sigma$, `R2`, `L2` of spin $\tau$, `L1` and `L2` conjugated | ladder terms |
| `hole_slice(sigma, tau, B, D, C, k)` | $(bd\vert ck)^{\sigma\tau}$ for all columns of three `particle` coefficients: `B` (conjugated) and `D` of spin $\sigma$, `C` (conjugated) of spin $\tau$, and **one** `hole` column `k` of spin $\tau$. The coefficients may be the same object | [`CC-EQ-031`](../formulation/cc/cc.md#cc-eq-031), [`CC-EQ-033`](../formulation/cc/cc.md#cc-eq-033) |

- Two operations were added in M11, `two_electron` and `free_row`: [design](cc-gradients.md#backend). The four above did not change.
- For `pair_ladder`, `R1` and `R2` are particle views of the virtual columns of $C$; each of `L1` and `L2` is a pair of separately tagged hole and particle views of $X$ for its spin. The call takes a result consumer. After forming the batch of $A,B$, project one pair at a time and pass its four views of $Q_{ij}(p,q)$ ([`CC-EQ-035`](../formulation/cc/cc.md#cc-eq-035)) to the consumer, valid only until it returns.
  Accumulate directly into the singles and doubles residuals and the occupied intermediate, initializing these destinations before the ladder; never retain a batch of projected pairs.
- **Triangular pairs.** For the closed shell only pairs $i\ge j$ are sent; the others follow from $Q_{ji}(p,q)=Q_{ij}(q,p)$. The singles need $\sum_{kcd}(ac|kd)^{\sim}u_{ik}^{cd}=\sum_k[2Q_{ik}(a,k)-Q_{ik}(k,a)]$
  ([`CC-EQ-123`](../derivations/cc/cc.md#cc-eq-123)), thus **both** mixed projections of a pair, and a sent pair with $i\ne j$ contributes to the singles of $i$ and of $j$. For equal spins only $i<j$ is sent and $Q_{ji}(p,q)=-Q_{ij}(p,q)=Q_{ij}(q,p)$; $\alpha\beta$ pairs are all sent, and their $(a,l)$ and $(k,b)$ projections go to the alpha and the beta singles.
- `block` refuses a request with more than two `particle` tags with `internal_error`, so the promise about storage is enforced by the interface and not by convention. The singles need no exception, because their integral with three virtual indices comes from
  the ladder; the triples have their own operation, which holds one hole at a time.
- `fock` must not be mapped to `scf::spin_fock`, whose contract is a symmetric density. For $t_1=0$ and real orbitals both agree, which is a test.
- An implementation knows nothing of amplitudes other than the matrices `T` it is given. It states its workspace per call in advance, for the [plan](#memory).

<a id="interface-contracts"></a>
**Contracts of the C++ interface** (clarified in implementation (M9 part A)), [`contraction.hpp`](../../modules/cc/include/mahoqc/cc/contraction.hpp):

| Operation | Result, first index fastest | Workspace of the AO backend, elements |
| --- | --- | --- |
| `fock` | Two $n\times n$ matrices $(\mu,\nu)$; the densities are passed as $(\nu,\mu)$ | $n^2$ |
| `block` | $(p,q,r,s)$ in the order of `K1` to `K4` | at most $2n^3$ |
| `pair_ladder` | $Q(p,q)$, $p$ of `L1`, $q$ of `L2`, as the four views $ab$, $ak$, $kb$, $kl$ | $2bn^2$, and $Q$ of one pair, at most $n^2$; here $b$ is the smaller of 32 and the number of pairs sent |
| `hole_slice` | $(b,d,c)$; the hole is given as a `hole` coefficient matrix and the number of its column | at most $2n^3$ |

- The bounds hold for at most $n$ columns in each class and at most $n$ for holes and particles together; the functions `fock_workspace`, `block_workspace`, `pair_ladder_workspace` and `hole_slice_workspace` give the exact number for any shape. They depend on shapes only. A backend allocates nothing else that grows with the problem.
- The caller owns results and workspace. Results are overwritten and must not share memory with the workspace or the inputs; inputs may be the same object.
- The checks of tags, AO dimension, sizes, range of the hole and workspace are made once in the base class, for every backend, before the backend is called. The base class also returns at once for an empty result. A violation is an `internal_error`. Results are not tested for overflow of the scalar type; the caller does that.
- `pair_ladder` asks for `T` through a function of the pair number, once per pair and in ascending order, and calls the consumer once per pair in the same order. The matrices need not be contiguous with each other, so a triangular selection needs no copy.
- In the CCSD terms $Y$ equals $C$ over virtual columns, thus `R1` and `R2` are not dressed, and `L1` and `L2` have $X=C$ over occupied columns.
- The spins of an operation name the electrons. An interaction independent of spin ignores them.

The signatures suffice for other representations without a stored tensor over virtual indices. For real AO functions:

| Operation | Fitted factors, $(\mu\nu\vert\lambda\kappa)=\sum_QB^Q_{\mu\nu}B^Q_{\lambda\kappa}$ | Diagonal two-index interaction, $(\mu\nu\vert\lambda\kappa)=\delta_{\mu\nu}\delta_{\lambda\kappa}V_{\mu\lambda}$ |
| --- | --- | --- |
| `fock` | Coulomb: trace of $B^Q$ with $D$, then the sum over $Q$; exchange: $\sum_QB^QD^{\sigma}B^Q$ with $D$ not symmetrized | Coulomb: $V$ times the diagonal of $D$; exchange: $V_{\mu\nu}D^{\sigma}_{\mu\nu}$, element by element |
| `block` | transform both factors, sum over $Q$ | $\sum_{\mu\lambda}K^{\ast}_{1,\mu p}K_{2,\mu q}V_{\mu\lambda}K^{\ast}_{3,\lambda r}K_{4,\lambda s}$ |
| `pair_ladder` | $\sum_QB^QA(B^Q)^T$, then the projections | $V_{\mu\lambda}A^{\mu\lambda}$, element by element, then the projections |
| `hole_slice` | factors for $bd$ and for $c$ with one column $k$ | as `block`, with one column $k$ |

This is an argument for the signatures and no design for those milestones.

A second implementation in the tests evaluates each operation by direct sums over a small dense tensor. It runs the residual on models
given by $h$ and $(pq|rs)$ only and counts requests. The library never forms the folded operator [`CC-EQ-025`](../formulation/cc/cc.md#cc-eq-025); a comparison that uses it needs one matrix per spin.

<a id="ao-backend"></a>
### AO backend

The tensor is the resident unpacked [M2 tensor](integrals.md#ordering), first index fastest. The ladder contracts, for each AO pair $(\lambda\kappa)$, the contiguous
matrix $(\mu\nu|\cdot\cdot)$ with $A^{\nu\kappa}$ (the free indices $\mu,\lambda$ remain) for a batch of pairs $ij$. No reordered copy of the tensor is made. Blocks are transformed for one hole at a time, so an intermediate has at most $n^3$ elements.

Clarified in implementation (M9 part A), [`ao_backend.cpp`](../../modules/cc/src/ao_backend.cpp). $A(\nu,ij,\kappa)$ and $B(\mu,ij,\lambda)$ are stored with the pair in the middle, so that one matrix product per $(\lambda\kappa)$ serves the whole batch; the intermediates of forming $A$ and of projecting $B$ use the other of the two arrays.
A hole in any of the four places of a block is reached by the permutation symmetry of the real tensor, and of several `hole` indices the one with the fewest columns is taken one at a time. The tensor is referred to, not copied; its symmetry is a precondition and is not tested. The library is instantiated for the enabled real types; complex numbers are handled by the test backend only.

| Step per iteration | Multiply–adds, leading term |
| --- | --- |
| Ladder, closed shell / spin blocks | $\tfrac12n^4o(o+1)$ / $n^4\bigl[\tfrac12o_{\alpha}(o_{\alpha}-1)+\tfrac12o_{\beta}(o_{\beta}-1)+o_{\alpha}o_{\beta}\bigr]$ |
| Blocks | $O(n^4o)$; spin blocks, below |
| Ring terms | $O(o^3v^3)$ |

In spin blocks (clarified after the review of part B) one evaluation makes 9 + 12 = 21 requests of `block`. The backend transforms one hole at a time, so that for equal nonempty spaces the **first** quarter transformations alone cost $21on^4$ multiply–adds, against $(2o^2-o)n^4$ for the ladder; the later quarters come on top.
For $o<11$ the first number alone is the larger one; how the times compare depends on the machine ([observation](../verification/cc.md#record-part-b-review)). The closed shell makes six requests, with $6on^4$ for the first quarters. Requests with the same first transformation could share it, and several holes could be transformed together. Neither is done: both keep more arrays, so the [memory plan](#memory) would have to be derived again first.

| Triples, once | Multiply–adds, leading term |
| --- | --- |
| Slices, closed shell | $n^4N_{\mathrm s}$, $N_{\mathrm s}=(o-1)+\binom o2+\binom{o+1}3$, thus $O(n^4o^3)$ |
| Contractions, closed shell | $6(v^4+ov^3)N_{\mathrm t}$, $N_{\mathrm t}=\binom{o+2}3-o$ hole triples, thus $O(o^3v^4+o^4v^3)$ |

$n$ is the number of AO functions. The ladder costs a factor $(n/v)^4$ more than with stored integrals; this is the price for not storing them. With one slot per hole the slice of an outer hole is kept while the inner ones change:
in the loop $i\ge j\ge k$ the slice of $i$ is made once per $i$, that of $j$ once per pair with $j<i$, that of $k$ once per triple with $k<j$. The inner slice is therefore repeated for every outer pair.
For spin blocks, per spin $\sigma$: equal spins $(o_{\sigma}-2)+\binom{o_{\sigma}-1}2+\binom{o_{\sigma}}3$ slices of size $v_{\sigma}^3$; mixed, with the loop order $i<j$ and then $k$, two slices for each of $o_{\sigma}-1$ holes $i$ and of $\binom{o_{\sigma}}2$ pairs and one for each of
$\binom{o_{\sigma}}2o_{\bar\sigma}$ triples. Counts of spins without triples are zero. A slot for all holes would remove the repetition and need $ov^3$ elements; M9 does not have it.
Contractions in spin blocks (clarified in implementation (M9 part E)): $3(v_s^4+o_sv_s^3)$ for a hole triple of equal spins, and $3v_s^3v_u+2v_s^2v_u^2+(3o_s+2o_u)v_s^2v_u$ for a mixed one, which is $5(v^4+ov^3)$ for equal spaces. A slice that is still held for the same hole is not made again, so the numbers of slices are upper bounds.

<a id="residual"></a>
## Residual

Order of evaluation: $X$, $Y$ and densities; $\tilde f$; blocks; ladder contributions to initialized destinations; completion of intermediates [`CC-EQ-014`](../formulation/cc/cc.md#cc-eq-014) or [`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021); doubles; singles; energy [`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011).
The energy uses undressed quantities and is returned in its parts $E_{\mathrm S}$, $E_{\mathrm{SS}}$ and $E_{\mathrm{OS}}$. The closed-shell form evaluates [`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018) with the same split.

**Range of the scalar type.** A nonzero product that rounds to zero counts as zero, since 2026-12-27 also [in M6](mp2.md#lost-products), which refused it before. Amplitudes that tend to zero are normal, and matrix products do not expose
single products. Under the arithmetic of the [runtime model](runtime-model.md) one lost product changes a sum by at most the smallest normal number $t_{\min}$, so a **single** sum of $m$ products of representable factors has an absolute error of at most $m\,t_{\min}$ from this cause. This is a local statement.
It does not bound an error that is amplified later: by a chain of products, by division through a small gap, in a square, or in the DIIS equations. There the arithmetic is arranged so that nothing of consequence is lost:

- Norms and the Gram matrix are formed from entries divided by their largest absolute value, without forming its reciprocal. A nonzero vector never has norm zero.
- For each hole triple accumulate the total and each reported component separately in fixed order with compensation. Use the actual two factors of each contraction (including the closed-shell permutation combination). A zero factor contributes zero without scaling.
  For nonzero factors separate mantissas and binary exponents before multiplication and division, carrying the combined exponent through accumulation, or refuse with `numerical_failure` if an intermediate range loss cannot be excluded. Do not multiply two scale factors first.
  Underflow of a final hole-triple contribution alone is accepted, with absolute loss below $t_{\min}$ hartree for that sum. This is not a bound on propagated rounding error.
- The parts of the correlation energy are compensated sums of products in a fixed order.
- Outside the recoverable DIIS trials described below, nonfinite results are errors: blocks, residual, scales, energies, norms, steps, triples. So is a nonzero scale that cannot be represented after it is applied to a finite vector, and a zero or nonfinite denominator.

The integrals keep the [M2 rule](integrals.md#range-of-the-scalar-type). No bound on the propagated error is claimed; it is measured by [comparison with higher precision](../verification/cc.md#precision).

**Interface** (clarified in implementation (M9 part B)). [`residual`](../../modules/cc/include/mahoqc/cc/residual.hpp) takes a [`ReferenceSpace`](../../modules/cc/include/mahoqc/cc/reference.hpp), a backend and the amplitudes and returns $\Omega$ and the three parts of the energy. It keeps no state.

- `ReferenceSpace` is plain data: for each spin the occupied and virtual active coefficients, $f$ and the energies over the active orbitals, occupied first, and the part $\sum_kC_{\nu k}C_{\mu k}^{\ast}$ of the density that belongs to the frozen orbitals; and the reference energy, nuclear repulsion included. It tests nothing; the tests of a reference belong to the step that makes it.
- The equal-spin doubles must be antisymmetric in both pairs; this is not tested. Those of $\Omega$ are exactly antisymmetric: the elements $a<b$, $i<j$ are kept and copied to the others.
- Different shapes, and amplitudes of the other [form](#formulations) than the space, are `internal_error`. The singles of both spins and every dimension of the doubles are compared with the numbers of orbitals before an element is read, since a caller may have replaced a block; the number of elements is not enough. A closed-shell space whose second element holds anything, orbital energies included, is also `internal_error`: it is neither ignored nor charged (clarified after the review of part C). Numbers that are not finite, in the amplitudes, a block, an intermediate, $\Omega$ or the energy, are `numerical_failure`.
- The parts of the energy have the scalar type of the amplitudes, since for complex orbitals they need not be real away from a solution.
- The spin-orbital equations on a single list of orbitals, [`CC-EQ-008`](../formulation/cc/cc.md#cc-eq-008)–[`CC-EQ-010`](../formulation/cc/cc.md#cc-eq-010), exist only in the tests. An RHF reference run in spin blocks is not told that its spins are equal.

<a id="closed-shell-residual"></a>
**Closed shell** (clarified in implementation (M9 part C)). [`closed_shell.cpp`](../../modules/cc/src/closed_shell.cpp) evaluates [`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021) in the order above, behind the same `residual`.

- It makes only the doubles $i\ge j$ and copies the elements $(ai)\ge(bj)$ to their exchange at the end, so that $\Omega_{ij}^{ab}=\Omega_{ji}^{ba}$ holds exactly. The same symmetry of the given amplitudes is assumed and not tested.
- The ladder makes one request with the $\tfrac12o(o+1)$ pairs $i\ge j$. The pair $(j,i)$ is $Q_{ij}(q,p)$; for $i\ne j$ both mixed projections enter the singles. $\mathcal W$ is completed for $i\ge j$ only, which is all that is read.
- One evaluation makes six requests of `block`: $(kc\vert ld)$, $(ai\vert bj)$, $(kc\vert bj)$, $(ki\vert bc)$, $(ki\vert lc)$ and $(ki\vert lj)$.
- $u$ and $\bar L$ exist only as reordered factors of the ring phase, which needs two arrays of $x^2$ elements and not the three of the [plan](#memory).

<a id="solver"></a>
## Solver

The solver sees a vector of unique amplitudes, the denominators and the scalar product of [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022). It is real in M9; the residual and the triples are tested with complex numbers without it.

1. $t^{(1)}=0$.
2. Evaluation $m$: residual $\Omega(t^{(m)})$ and correlation energy $E(t^{(m)})$; both must be finite. Append a history row.
3. **Convergence.** For $m\ge2$ stop if $\lVert\Omega(t^{(m)})\rVert<\tau_r$ **and** $|E(t^{(m)})-E(t^{(m-1)})|<\tau_E$. The returned amplitudes are $t^{(m)}$, those whose residual was measured, not a further step.
4. If $m$ equals `max_iterations`, return `not_converged`; convergence in this last evaluation is a success. No energy, no triples.
5. Step [`CC-EQ-023`](../formulation/cc/cc.md#cc-eq-023), written into the storage of $\Omega$. A nonfinite step is `numerical_failure`; it is not a DIIS rejection. Check both the step and the corrected plain vector for finiteness before storing or extrapolating.
6. If `diis_size` is at least 2, store the packed pair $(t+\delta t,\delta t)$, dropping the oldest at the limit, and extrapolate. Otherwise $t^{(m+1)}=t^{(m)}+\delta t$.

**DIIS.** As in [Scuseria, Lee and Schaefer (1986)](../references/bibliography.md#scuseria-1986), Section 2, one vector holds singles and doubles, and the change made by an ordinary iteration is its error; the jump to an extrapolated vector is never an error vector.
Each corrected vector is paired with its own step. The metric, the start, the handling of the history and the stopping tests are MahoQC choices.
The history is at most eight pairs in every type. The [M3 policy](scf.md#diis-proposed-numerical-test) states its limits for this order; the [longer history of the SCF](scf.md#diis-length) in wide types is not used here. The caller owns the scaling of the vectors: it divides all active $\delta t$ by their common largest absolute value and forms the Gram matrix.
If all are zero, only the newest pair is kept and the plain step is taken. The shared solver owns the scaling of the Gram matrix by its largest diagonal and the tests of the spectrum, the affine sum and the backward error. On a rejection, or if the extrapolated vector is not finite, the caller
drops the oldest pair, rescales the rest and tries again; with one pair left it takes the plain step. An invalid argument of the eigensolver is `internal_error`. A numerical DIIS rejection is not a run failure.

| Key or quantity | Default | binary32 | binary64 | binary128 | MPFR(256) |
| --- | --- | ---: | ---: | ---: | ---: |
| `numerics.thresholds.cc_residual`, $\tau_r$, hartree | $\max(8e^{3/4},32\,e\,n)$, [below](#default-cc-residual) | 5.13e-5 to $n=13$, then $3.81\cdot10^{-6}\,n$ | 1.46e-11 | 4.14e-25 | 2.14e-57 |
| `numerics.thresholds.cc_energy_change`, $\tau_E$, hartree | $16e^{4/5}$ | 4.63e-5 | 4.80e-12 | 1.71e-26 | 6.22e-61 |
| `cc.max_iterations`, residual evaluations | by type | 100 | 100 | 100 | 300 |

**Default of `max_iterations`** (owner decision, 2026-12-25). 100 for binary32, binary64 and binary128 and 300 for MPFR at every precision. The scalar type decides, not the precision, so 256 bits have 300 too. A given value of at least 2 always replaces the default, also 100 with MPFR. The default is defined once, in the [options of the solver](../../modules/cc/include/mahoqc/cc/solver.hpp).
The reason is the [measured number of evaluations](../verification/cc.md#record-part-b-review), up to 117 in MPFR(256). 300 is room and no guarantee for every system or precision. The options of the SCF are unchanged.

<a id="default-cc-residual"></a>
**Default of `cc_residual`** (owner decision, 2026-12-26). $\max(8e^{3/4},32\,e\,n)$ hartree with $n$ the number of retained spatial orbitals, one formula for every scalar type. The first term is that of the SCF. The second is an empirical allowance for the rounding of the residual: over 37 systems with 10 to 140 functions the residual came to rest at no more than $20.4\,e\,n$ hartree ([measurement](../verification/cc.md#binary32-residual)), and 32 is the next power of two.
It is the larger one from $n=14$ in binary32. In binary64 the two are equal at $n=2048$ in exact arithmetic, where the integrals would need about 140 TB, so that the second term matters in binary32 only. It is neither a bound of the rounding error nor an accuracy, and it is no guarantee for larger, diffuse or nearly singular systems: with diffuse even-tempered functions [up to $41\,e\,n$](../verification/cc.md#residual-default) was measured. A given threshold always replaces it. The threshold of the energy change is unchanged.

- *$n$* is `orthogonalization.retained_count`: the orbitals that the reduction of the overlap leaves, frozen ones included. It is counted before the frozen core because the integrals, densities and dressed Fock matrices whose rounding the term allows for run over the whole space, and because the measured systems with frozen orbitals were counted so. It is not the number of basis functions if some were dropped.
- *Where.* The formula is one function, [`default_residual`](../../modules/cc/include/mahoqc/cc/solver.hpp). The solver sees the active orbitals only and cannot know $n$; the initial value in its options is the first term, and a caller with a molecule sets the function of $n$ or a given number.
- *When.* A given threshold is read and tested before the SCF, in the [order of failures](#failure-order). The default is known only after the SCF: `mahoqc-cc` then completes the options, `input.numerics.thresholds` and the top-level `thresholds`, before it makes the reference. What an error before that leaves out is stated with the [echo](#output-details).

Both thresholds must be finite and strictly positive in the working type. These are the M7 rules. [Part B](../verification/cc.md#solver-attainable-accuracy) measured the attainable residual per type and size; the defaults hold with room of at least 720 in the wider types; for binary32 see [above](#default-cc-residual) and [part G](../verification/cc.md#binary32-residual).

**A stopping rule is not an accuracy.** The energy has an error of first order in the residual, with a factor that depends on the inverse Jacobian ([`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115)). An example in binary32: one double with denominator $-1$, equal diagonal energies and coupling $5\cdot10^{-5}$ hartree. The residual stays near
$5\cdot10^{-5}$ and the energy changes by $2.5\cdot10^{-9}$ in evaluation 2: both tests pass, far from the solution $t=-1$. Neither test nor their combination certifies the energy of a nearly singular system. In the other direction, a threshold below the rounding level may or may not be met, since a
residual can become exactly zero. If it is not met the run ends in `not_converged`: the library test can inspect the internal trace for stagnation; the executable returns only the error with the last residual and energy change. There is no separate stagnation test.

| History member | First evaluation | Later |
| --- | --- | --- |
| `iteration`, `correlation_energy`, `residual` | number | number |
| `energy_change` (signed) | null | number |
| `diis_pairs`: pairs used for the amplitudes of this row, after rejections | 0 | 0 for a plain step |

**Interface** (clarified in implementation (M9 part B)). [`solve`](../../modules/cc/include/mahoqc/cc/solver.hpp) takes a `ReferenceSpace`, a backend and the options and returns the amplitudes, the three parts of the correlation energy, the total energy, the history and, for the [output](#executable-contract), the bytes of the CCSD plan (zero without an excitation; clarified in implementation (M9 part F)).

- Options out of range (a threshold that is not finite and positive, fewer than two evaluations, `diis_size` outside 0 to 8, a negative memory limit) are `internal_error`: the application has checked its input before.
- Order: options, one set of orbitals in a closed-shell space (`internal_error` otherwise, also without an excitation), denominators, reference energy; without an excitation the result with an empty history, whatever the memory limit; memory plan; iteration.
- `not_converged` states the number of evaluations, the last energy change and the last residual. An internal overload also gives the rows, the planned bytes and the peak of the counter, for a failed run too. Tests use it.
- The gap limit $g$ must be finite and not negative, and $2g$ finite if there is a double; otherwise `numerical_failure`. $g=0$ is allowed.
- A number equal to its threshold has not passed. The thresholds have the type of the run.
- For RHF and UHF the energies in the denominators are the eigenvalues of the SCF, which stand for $f_{pp}$ of [`CC-EQ-023`](../formulation/cc/cc.md#cc-eq-023). The two differ by rounding and by what the SCF left; each difference is at most the full defect $r$ that was [measured](#reference), and $g\ge4r$.
  The residual uses the measured $f$, so this affects the path and not the equations that are solved. The denominators are tested once before the first evaluation and formed again from the energies in every step; they are not stored.
- `diis_size` 0 and 1 are the same iteration, bit for bit. The history is allocated at once, before the first evaluation.
- If a rejected extrapolate was partly written into $t$, the next attempt or the plain step overwrites all of it.

<a id="amplitude-forms"></a>
**Forms of the amplitudes** (clarified in implementation (M9 part B)). The [iteration and its DIIS](../../modules/cc/src/solver.hpp) are written once, for any form of the amplitudes, and know nothing else about them. A form supplies:

| Member | Meaning |
| --- | --- |
| `size` | Number of unique amplitudes |
| `for_each` | Visits the unique amplitudes in one fixed order, each with its number in the packed vector and its place in `Amplitudes` |
| `for_each_denominator` | The same with the denominators of [`CC-EQ-023`](../formulation/cc/cc.md#cc-eq-023) |
| `product` | Scalar product of [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022) for two vectors given by position |
| `complete` | Writes the dependent elements from the unique ones |

Part B has the form of the spin blocks: all singles, $a<b$, $i<j$ for equal spins, all $\alpha\beta$ doubles, and the plain scalar product. Part C added the closed-shell form, with the pairs $(ai)\ge(bj)$ and the second scalar product of [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022), and its residual as the function that the iteration calls; the steps, stopping rules, history rows, scaling and rejections are not written again.
The scalar product is a function of both vectors and not a weight per element, because that of the closed shell couples $\Omega_{ij}^{ab}$ with $\Omega_{ij}^{ba}$.

A CCSD solution is not certified as the physically relevant one: the equations have several solutions, different histories may lead to different ones, and no check here detects a wrong one. The manual states this.

<a id="triples"></a>
## Triples

Runs only after convergence, for `cc.model` `ccsd(t)`. Undressed integrals, energies of the reference step.

- Closed shell: loop $i\ge j\ge k$, skip $i=j=k$, weights of [`CC-EQ-034`](../formulation/cc/cc.md#cc-eq-034). Spin blocks: $i<j<k$ for equal spins; $i<j$ and all $k$ of the other spin, with the weights [`CC-EQ-032`](../formulation/cc/cc.md#cc-eq-032) multiplied by the number of omitted permutations.
- For one triple of holes form $w$ or $W$ for all virtual indices by matrix products, then $z$ or $U$, then the sum. Slices held together: three of $v^3$ for the closed shell and for equal spins; **five** for a mixed
  block, with $s$ the repeated and $u$ the other spin: $(bd|ci)^{ss}$ and $(bd|cj)^{ss}$ of size $v_s^3$, $(cd|bi)^{us}$ and $(cd|bj)^{us}$ of size $v_sv_u^2$, and $(bd|ck)^{su}$ of size $v_s^2v_u$. A slice is a function of its hole and spins alone.
- Each denominator must be below $-3g$ ([above](#reference)).
- Per hole triple one compensated sum for the total and one for each reported part, in fixed index order and with the [range rule](#residual); triples are added with compensation in loop order. Reported parts: the connected part ($W^{\ast}W$), the singles part ($t_1V$ in $U$) and the Fock part ($fT_2$ in $U$), so that a user can see the size of the ROHF term.
- The sign of $E_{(\mathrm T)}$ is not checked. A value below full CI is possible and is not an error.

<a id="triples-interface"></a>
**Interface** (clarified in implementation (M9 part E)). CCSD(T) is one public call, `solve_with_triples(reference, group, backend, options)` in [`triples.hpp`](../../modules/cc/include/mahoqc/cc/triples.hpp). It takes no solution from outside: amplitudes that belong to orbitals of another phase would give a wrong correction that no test of energies or shapes notices. No argument has a default. It makes these steps in this order and ends with the first failure:

| Step | Contract |
| --- | --- |
| `check_triples` | Before the iteration and any request to the backend: options and shapes (`internal_error`); denominators of singles, doubles and triples, reference energy (`numerical_failure`); both plans against `memory_limit` (`invalid_input` at `cc.memory_mib`, with both numbers of bytes; a plan equal to the limit is accepted). Makes no charged array |
| [`solve`](#solver) | CCSD in the form of the reference |
| [`check_forbidden`](#symmetry) | Before any work for the triples |
| `triples` | Options and shapes; a solution that is not one of this space (`internal_error`); a last evaluation that does not meet the thresholds of the options (`not_converged`, with its residual and, if there is one, its energy change); denominators and plans again; numbers that are not finite |

The result holds the CCSD solution, the norms of the forbidden amplitudes (empty without symmetry), the correction with its parts `connected`, `singles` and `fock`, the total energy with the reference, the planned and the peak bytes, and both plans.
Two preconditions are not tested: the backend holds the integrals of this reference, and the group is that given to `make_reference`.

- `check_triples` and `triples` are private to the module. Tests call them; a program cannot leave one out or exchange them.
- `solve` compares only the CCSD plan with the limit, and knows no symmetry.
- What shows that a solution belongs to the space: its shapes, the energy of its last row, and its total energy, which contains the reference energy. They are tested before the convergence. An empty history is accepted only without an excitation; with one it is `not_converged`.
- The denominator of **every** triple that the energy sums is tested, with nonzero numerator or not, before an array is made. Test and energy use one traversal of the particles; a particle that occurs twice in one spin is no triple and refuses nothing. The message names holes and particles, counted from one among the active orbitals of their spin. The gap limit must be finite and not negative, and $3g$ finite if there is a triple.
- The particles are restricted like the holes, $a<b<c$ for equal spins and $a<b$ with all $c$ for mixed ones, so that the weights of [`CC-EQ-032`](../formulation/cc/cc.md#cc-eq-032) cancel. In the closed shell all particles are summed and tested, equal ones included, and the factor $\tfrac13g_{ijk}$ is 2 for three different holes and 1 otherwise.
- The numerators of equal and of mixed spins are formed for all particles and are antisymmetric by construction. The integrals $(lj\vert ck)$ are the complex conjugates of the stored $(jl\vert kc)$ ([access](#array-access)).
- Without a possible triple the backend is asked for nothing, the plan and the peak are zero, and correction and parts are exactly zero, whatever the limit.
- The range rule: each factor and the denominator are written as $mB^k$ with a power of two $B$ and $1/h\le\lvert m\rvert\le h$, $B=h^2$, and the sum carries its own exponent. No division by a maximum is made. The correction of the compensated sum follows the exponent.
- The private overload for given amplitudes, which need not solve anything, exists also for the complex types and shows the numerators to an observer. Tests use it.

<a id="symmetry"></a>
## Point groups

Orbitals and labels come from the symmetric SCF as in M6. Amplitudes are stored without blocks and symmetry saves no work in M9.
It is used as a check: with the final working group, the Frobenius norms of all singles between different species and of all doubles whose four species have rank zero ([`MP2-EQ-008`](../formulation/mp2/mp2.md#mp2-eq-008)) are computed at convergence, reported, and limited by
$8\sqrt e\max(1,\lVert t\rVert)$. Reason: forbidden integrals are rounding errors of order $eL$ and denominators exceed $8\sqrt eL$ in magnitude. This makes a small value plausible for a clean run; it is no bound for the iterated amplitudes. [Calibrated in part G](../verification/cc.md#forbidden-calibration): the largest clean value is 1/200 of the limit in binary32 and far less in the wider types; the limit stays. Exceeding it is `numerical_failure`. Forbidden amplitudes are
**not** set to zero, since that would hide the fault. With symmetry off the member is null. Labels of semicanonical orbitals are those of the species in which they were diagonalized. The frozen copies of the two spins may belong to different species. The rank test does not cover forbidden combinations of partners inside an allowed quartet of
degenerate species; the comparison with symmetry off does.

Clarified in implementation (M9 part D): the check is the function [`check_forbidden`](../../modules/cc/include/mahoqc/cc/forbidden.hpp) of its own; the solver knows no symmetry. For `ccsd` the program calls it after `solve`; for `ccsd(t)` [`solve_with_triples`](#triples-interface) does so before the triples (clarified in implementation (M9 part E)). It works in both formulations with the weights of [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022), so that the norms of a closed shell are those of its spin blocks. $\lVert t\rVert$ is the norm of all amplitudes, and the limit applies to each of the two norms; singles are tested first.
Before anything else, also with symmetry off, it requires that amplitudes and reference have the same form and, for both spins, the same numbers of active orbitals, and that both members of the group are given or neither. Without a group the labels of both spins must be empty: a reference with labels and a forgotten group is `internal_error`, not a null result. With symmetry off the amplitudes are not read. That the group is that of the reference is a precondition.
The rank is decided and kept by [`InvariantRanks`](../../modules/posthf/include/mahoqc/posthf/rank.hpp), once for each combination of four species, in any order, that occurs among the unique doubles. This memory follows the species of the active orbitals, not the number of species of the group, and is [not charged](../verification/cc.md#rank-cache) to the plan (corrected after part G, 2026-12-26). A range of products or sums that the rank decision cannot represent is `unsupported`, as in M6; a rank that is not resolved is `numerical_failure`.

<a id="memory"></a>
## Memory

`cc.memory_mib` limits the additional payload of the amplitude calculation: every array named below, matrices included. Not charged: the AO tensor and the other SCF data, containers of a few numbers (Gram matrix, history rows), the [ranks](#symmetry) kept by the check of forbidden amplitudes, and internal workspace of BLAS and LAPACK. The size of an element is that
[defined in `core`](scalar-types.md#stored-size), twice as many bytes for a complex number. The limit in the library is a number of bytes; the executable multiplies `memory_mib` by $2^{20}$.

**Schedule.** One schedule, the same for every limit. $x=ov$, or $x_{\sigma}=o_{\sigma}v_{\sigma}$; $S=x_{\alpha}^2+x_{\beta}^2+x_{\alpha}x_{\beta}$; $q=\max(x_{\alpha},x_{\beta},o_{\alpha}v_{\beta},o_{\beta}v_{\alpha})$; $n$ AO functions (an upper bound for the number of orbitals); $n_{\mathrm D}$ is `diis_size`;
$b$ the batch, the smaller of 32 and the largest number of pairs in one spin block.

| CCSD array, live for the whole iteration | Closed shell | Spin blocks |
| --- | --- | --- |
| Singles of $t$ and $\Omega$ | $2x$ | $2(x_{\alpha}+x_{\beta})$ |
| Doubles of $t$ and $\Omega$, full | $2x^2$ | $2S$ |
| Blocks $(ai\vert bj)$ and $(kc\vert ld)$ | $2x^2$ | $2S$ |
| Block $(kc\vert bj)$ | $x^2$ | $(x_{\alpha}+x_{\beta})^2$ |
| Block $(ki\vert bc)$ | $x^2$ | $\sum_{s,u}o_s^2v_u^2$, all four ordered pairs |
| Ring intermediates | $2x^2$ | $\sum_s(x_s^2+x_sx_{\bar s}+o_s^2v_{\bar s}^2)$ |
| $(ki\vert lc)$ | $o^3v$ | $\sum_{s,u}o_s^2x_u$ |
| $\mathcal W_{klij}$ with $(ki\vert lj)$ in place | $o^4$ | $o_{\alpha}^4+o_{\beta}^4+o_{\alpha}^2o_{\beta}^2$ |
| Coefficients, densities, Fock matrices, projection of one pair | $10n^2$ | $20n^2$ |
| DIIS history, only for $n_{\mathrm D}\ge2$; $n_{\mathrm D}$ packed pairs of vectors | $2n_{\mathrm D}[x+\tfrac12x(x+1)]$ | $2n_{\mathrm D}[x_{\alpha}+x_{\beta}+\sum_s\tbinom{o_s}2\tbinom{v_s}2+x_{\alpha}x_{\beta}]$ |

| Phase, one at a time, released at its end | Closed shell | Spin blocks |
| --- | --- | --- |
| Transformation of one hole | $2n^3$ | $2n^3$ |
| Ladder batch, $A$ and $B$ | $2bn^2$ | $2bn^2$ |
| Ring products, two reordered factors and the product | $3x^2$ | $3q^2$ |

The CCSD plan is the sum of the first table plus the largest phase. For equal spin dimensions the live $o^2v^2$ rows excluding history and phase buffers add up to $26x^2$; this belongs to this schedule and is no lower bound for others. Consequences that an implementation must keep:

- The listed integral blocks remain beside the ring intermediates, except that the occupied block is converted to $\mathcal W$ in place; exchange counterparts, and the pair combinations $u$ and $\tau$, are read by index or formed in the reordered factors, never as another array.
- The denominators are formed from the energies. The step overwrites $\Omega$. The history receives packed copies directly, and the extrapolated vector is written into $t$. No further packed vector exists.
- The spaces of the two spins are treated one block after the other, so one phase buffer suffices.
- Frozen orbitals are columns of the coefficient matrix of their spin, and the frozen density of each spin is among the $20n^2$. Two different cores, as for UHF, need no further array. The semicanonical step precedes the plan; its matrices, a few $n^2$, belong to the reference and are released before the first charged allocation.

| Triples array | Closed shell | Spin blocks |
| --- | --- | --- |
| $t$, singles and doubles, kept from CCSD | $x+x^2$ | $x_{\alpha}+x_{\beta}+S$ |
| $(ia\vert jb)$ | $x^2$ | $S$ |
| $(ki\vert lc)$ | $o^3v$ | $\sum_{s,u}o_s^2x_u$ |
| Slices, two numerators, one buffer | $6v^3$ | the largest of $6v_s^3$ (equal spins) and $2v_s^3+2v_sv_u^2+3v_s^2v_u+\max(v_s^3,v_sv_u^2,v_s^2v_u)$ (mixed), over the blocks that have a triple |
| Transformation of one hole | $2n^3$ | $2n^3$ |
| Matrices | $10n^2$ | $20n^2$ |

Everything else of CCSD, the history included, is released before the first allocation of the triples. The triples plan is the sum of its table and is zero without a triple; it includes $t$ once. A term of an empty space is zero.

**Rules.** Both plans are computed with checked index arithmetic after the reference step and before the first allocation, and both are compared with the limit. All charged arrays are allocated through one counter. The counter must never exceed the plan of its phase, which is an assertion in tests; an array that is not in the tables is a fault of the design.
The limit accepts or refuses. It never changes a batch, an order of summation or a number.

Clarified in implementation (M9 part B): plan and counter are private to the module. A plan above the limit is `invalid_input` at `cc.memory_mib` and states both numbers of bytes; a plan equal to the limit is accepted. An array beyond the plan is `internal_error`, raised before the array is allocated. The workspace of the ladder contains the projection of one pair, so it may exceed the row $2bn^2$ by at most $n^2$ elements; these are part of the $20n^2$, not an addition to them.
Of $\mathcal W$ for equal spins only the elements with $i<j$ enter the unique elements of $\Omega$.

**What the plan covers** (clarified after the review of part B; the tables are unchanged):

| Data | Treatment |
| --- | --- |
| Active coefficients, $f$ and frozen density of both spins | Made before the plan, with the reference, and kept. Charged when the amplitude calculation starts |
| $t$, $\Omega$, packed DIIS history | Charged; together with the reference the only charged arrays that live from one evaluation to the next |
| Blocks and intermediates | Charged; made again in every evaluation |
| Half densities, Fock build, defects and projections of the reference step | Released before the plan is made; not charged |
| Orbital energies, at most $2K$ real numbers for $K$ AO functions; $h$ of the backend; AO tensor and other SCF data; history rows; internal workspace of BLAS and LAPACK | Not charged |

The plan is thus no bound for the memory before it, for the workspace of an arbitrary backend or for the process. For the two backends of M9 the row $20n^2$ (here $n=K$) also holds for unequal and for empty spaces. With $m_s=o_s+v_s\le K$, the reference, $X$, $Y$ and the dressed Fock matrix of one spin have $3Km_s+2m_s^2+K^2\le6K^2$ elements, so both spins at most $12K^2$.
The Fock phase adds at most $5K^2$ (two results, two densities, one workspace). The projection of a pair, at most $K^2$, belongs to another phase. Each reordered factor of the ring phase has at most $q^2$ elements. This is a statement for spin blocks.

Closed shell (clarified in implementation (M9 part C)): the reference is that of one spin, so the active coefficients, $f$ and the frozen density have $Km+m^2+K^2$ elements with $m=o+v\le K$, and $X$, $Y$ and the dressed Fock matrix $2Km+m^2$. Together these are $3Km+2m^2+K^2\le6K^2$. The Fock phase adds at most $4K^2$ (one density, two results, one workspace), so that the row $10n^2$ is reached with all orbitals active.
The ladder holds these at most $6K^2$ and, beside its batch, one projection of at most $K^2$.

| Estimate, binary64, $n_{\mathrm D}=8$, no frozen core | $n=24$, $o=5$ | $n=60$, $o=8$ | $n=100$, $o=10$ |
| --- | ---: | ---: | ---: |
| CCSD closed shell, MiB | 1.40 | 25.68 | 119.12 |
| of which history | 0.57 | 10.64 | 49.60 |
| Triples closed shell, MiB | 0.73 | 12.85 | 62.45 |
| CCSD spin blocks, equal spins, MiB | 3.73 | 70.05 | 326.84 |
| of which history | 1.54 | 30.29 | 143.10 |
| Triples spin blocks, MiB | 1.20 | 21.17 | 101.12 |
| AO tensor (exists already), MiB | 2.53 | 98.88 | 762.94 |
| Ladder per iteration, closed shell / spin blocks, multiply–adds | 5.0e6 / 1.5e7 | 4.7e8 / 1.6e9 | 5.5e9 / 1.9e10 |
| Triples closed shell, slices, multiply–adds | 1.1e7 | 1.5e9 | 2.2e10 |
| Triples closed shell, contractions, multiply–adds | 3.0e7 | 5.7e9 | 9.2e10 |

| Unequal spins, binary64, bytes | CCSD | of which history | Triples |
| --- | ---: | ---: | ---: |
| $n=60$, $o_{\alpha}=9$, $o_{\beta}=7$ | 74583296 | 31482496 | 22416528 |
| $n=24$, $o_{\alpha}=5$, $o_{\beta}=4$ | 3365224 | 1360000 | 1230464 |
| $n=24$, $o_{\alpha}=2$, $o_{\beta}=0$ | 496064 | 35200 | 0 |
| $n=3$, $o_{\alpha}=3$, $o_{\beta}=2$ | 4232 | 256 | 0 |

These are values of the formulas, not measurements. A smaller `diis_size` is the user's way to reduce memory. It changes the iterations; at convergence to the same solution the energies agree within the accuracy of the stopping rule, but another history may also fail or reach another solution.

<a id="array-access"></a>
### Access to the stored arrays

Clarified in implementation (M9 part A), for parts B, C and E. The arrays of the tables suffice, and no number of the plan changes, if they are used as follows. These are rules for the schedule, not measurements.

| Array | Rule |
| --- | --- |
| $(ki\vert lj)$, later $\mathcal W_{klij}$ | It stays in the order $k,i,l,j$ of `block`. For equal spins antisymmetrize it in $i,j$ in place **before** the ladder adds $Q$. For fixed $l,j$ the product of $t(ab,k)$ and $\mathcal W(k,i)$ goes directly into the residual |
| $(ki\vert lc)$ | For fixed $l,c$ the doubles are read as the matrix $(a,k)$ in place, with leading dimension $v_sv_u$. The exchange counterpart of the closed shell uses the pair symmetry of the amplitudes and the stride of the other hole |
| Mixed doubles read as $\beta\alpha$ | The element is the stored $\alpha\beta$ element $(c,a,l,k)$, where $a$ is not the fastest index. Read it by index, or reuse **one** reordered factor of the ring phase, at most $q^2$ elements, at a time when that phase does not need it. No permanent copy of the $\beta\alpha$ block, of $u$ or of $\mathcal W$ exists |
| $(lj\vert ck)$ in the triples | Request it directly, or take the complex conjugate of $(jl\vert kc)$ of the undressed integrals. For complex orbitals an exchange of the indices of one pair alone is wrong |
| Fock matrices | Both results of `fock` and its $n^2$ workspace are within the $10n^2$ and $20n^2$ elements, also for the closed shell. After a closed-shell call the storage of the beta result serves the half transformation. The densities and the workspace are released before later scratch arrays and $Q$ are allocated |

<a id="model-embedding"></a>
**Test design for part B** (clarified in implementation (M9 part A)). The cases of the [fixture](../verification/cc.md#record-part-a-verifier) have different numbers of orbitals, different $h$ and three independent blocks of integrals for the two spins, while the dense test backend has one $h$ and one tensor.
No other backend is needed: take the direct sum of the alpha and the beta orbitals as the AO space. The coefficients of each spin are columns of the unit matrix, disjoint for the two spins; $h$ is block diagonal; the tensor has the blocks $\alpha\alpha$, $\alpha\beta$, $\beta\beta$ and, by exchange of the electrons, $\beta\alpha$, and every other element is zero.
The density of each spin contains the columns of its own frozen orbitals.

<a id="determinism"></a>
## Determinism

One numerical context per run. The number of pairs per ladder batch (32), one hole per transformation and one hole triple per triples step are constants and do not depend on the memory limit or on the backend's
thread count. Bit-identical results are promised only under the conditions of the [runtime model](runtime-model.md#reproducibility). Phases and rotations inside degenerate levels change amplitudes; regressions compare
energies, norms and diagnostics that are invariant.

<a id="executable-contract"></a>
## Executable contract

`mahoqc-cc` follows the [common invocation](runtime-model.md), JSON on standard output, additive input v2 and output v3, the
[SCF inputs](scf.md#input-document) and an optional top-level `cc` object registered in the IO allowlist for this executable only. Unknown keys are rejected. An absent object means all defaults.

| Member of `cc` | Type, range and default |
| --- | --- |
| `model` | `ccsd` or `ccsd(t)`; default `ccsd` |
| `formulation` | `auto`, `closed_shell`, `spin_orbital`; default `auto` |
| `frozen_core` | Integer from zero to the smaller spin population; default 0 |
| `max_iterations` | Integer at least 2, counting residual evaluations; default 300 for MPFR at every precision, 100 for the other types |
| `diis_size` | Integer from 0 to 8; default 8; 0 and 1 switch extrapolation off |
| `memory_mib` | Positive integer, MiB; default 512 |

The two thresholds are in `numerics.thresholds`, positive finite decimals as for the other programs, with the defaults [above](#solver).

```json
{
  "schema":{"name":"mahoqc-input","version":2},
  "system":{"geometry":{"file":"water.xyz"},"charge":0,"multiplicity":1},
  "basis":{"name":"cc-pvdz"},"method":{"name":"rhf"},
  "numerics":{"scalar_type":"binary64"},
  "cc":{"model":"ccsd(t)","frozen_core":1}
}
```

The Hartree–Fock results and side-cars stay as in M3 and M4, with `energy.total` at the Hartree–Fock level. `results.cc` is added; energies are quantities with unit hartree.

| Member | Contents |
| --- | --- |
| `model`, `formulation` | As run; never `auto` |
| `reference_energy` | The M3 total energy |
| `ccsd` | `correlation`, `total`, and the parts `singles`, `same_spin`, `opposite_spin` [`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011) |
| `triples` | Null for `ccsd`; otherwise `correction`, its parts `connected`, `singles`, `fock`, and `total` [`CC-EQ-029`](../formulation/cc/cc.md#cc-eq-029) |
| `solver` | `iterations`, `residual`, `energy_change` (null without an iteration), `history` with the [members above](#solver), empty without an iteration |
| `amplitudes` | `singles_norm`, `doubles_norm`: the two parts of [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022); `t1_diagnostic`: [below](#t1-diagnostic); `largest_singles`, `largest_doubles`: at most five each, with spins, orbital numbers and value. Numbers are the original ones for RHF and UHF and the [semicanonical ones](#reference) of the spin for ROHF |
| `alpha`, `beta` | `frozen` (orbital numbers as above; the two lists refer to different orbitals for UHF and ROHF), `active_occupied`, `active_virtual`, `gap` (before freezing, null without occupied or virtual orbitals), `freeze_gap` (null without a cut) |
| `reference_checks` | `spectrum`: `defect` $r$, `scale` $L$, `resolution` $d$ and `gate` $g$; `stationarity`: `scale`, `limit` and the measured norm of every tested block; `metric_defect` before and after the semicanonical step; `fock_coupling` (norm of $f^{\sigma}_{ia}$ over all occupied orbitals per spin, large for ROHF by nature) |
| `semicanonical` | Null except for ROHF: energies of all occupied orbitals, frozen ones included, and of the virtual orbitals per spin; `reduction_defect` and `reduction_limit` of step 3 per spin |
| `symmetry` | Null when off; otherwise `forbidden_singles`, `forbidden_doubles` |
| `memory` | `planned_bytes` for CCSD and for the triples (null for `ccsd`, zero without a triple), `limit_bytes` |

Top-level thresholds gain `cc_residual`, `cc_energy_change`, `cc_metric` and `cc_forbidden` (null with symmetry off); the limits that depend on the reference are in `reference_checks`. The largest singles and doubles are single amplitudes in the reported orbitals, not diagnostics that are invariant under rotations.
No amplitude file and no restart of the amplitudes in M9.

<a id="output-details"></a>
**Details of the input and the output** (clarified in implementation (M9 part F)), [`apps/cc`](../../apps/cc/main.cpp):

- *Echo.* `input.cc` has all six members in the order of the table and `input.numerics.thresholds` both CC thresholds, each as given or with its default. The formulation that was used replaces `auto`, as `species` does in [M7](ci.md), so that `auto` occurs nowhere in the output of a success. After an error `input.cc`, where there is an echo, is as given until the object is complete, that is, until the range of the frozen core has been tested. `input.numerics.thresholds` may then lack the CC thresholds, also given ones, because the common driver writes the SCF thresholds first.
  The [default of `cc_residual`](#default-cc-residual) needs the number of retained orbitals. The following holds from the point where the whole object `cc` and the range of the frozen core have been tested. After an error between that point and the end of the SCF, for example an SCF that does not converge, both the echo and the top-level `thresholds` have `cc_energy_change`, and `cc_residual` only if it was given. It is left out, not null, so that such an echo can be run again. After every later error both have the value that was used (2026-12-26). Before the object and the frozen core have been tested, the sentence in front of this paragraph applies: the echo may lack both CC thresholds, also given ones, while the top-level `thresholds` may already have those that were read. An example is `cc.frozen_core` out of range.
- *Quantities.* Energies, residuals, defects of Fock matrices and their limits have the unit hartree. Metric defects, norms, amplitudes and the diagnostic are dimensionless and plain numbers.
- `stationarity.blocks` has `alpha_occupied_virtual` and `beta_occupied_virtual` for RHF and UHF, and `alpha_open_virtual`, `beta_closed_open` and `sum_closed_virtual` for ROHF. `metric_defect` has `scf` and `semicanonical`, the latter null except for ROHF, each with `alpha` and `beta`; so has `fock_coupling`. `spectrum.defect` is $r$, the larger of both spins.
- `semicanonical` has for `alpha` and `beta` the inline arrays `occupied_energies` and `virtual_energies`, which may be empty, and `reduction_defect` and `reduction_limit`.
- `memory.planned_bytes` has `ccsd` and `triples`; `solver` has the rows of `history` with the members in the order `iteration`, `correlation_energy`, `energy_change`, `residual`, `diis_pairs`.
- *Norms and largest amplitudes* come from [`summarize`](../../modules/cc/include/mahoqc/cc/diagnostics.hpp). The norms are those of all unique spin-orbital amplitudes in both forms. The lists hold the unique amplitudes of the form that was solved, by decreasing magnitude, equal ones in the order of the [solver](#amplitude-forms), and no amplitude that is exactly zero.
  In spin blocks these are all singles, $a<b$, $i<j$ for equal spins and all $\alpha\beta$ doubles. In the closed shell they are the alpha singles and the $\alpha\beta$ doubles with $(ai)\ge(bj)$; each stands for the amplitude with both spins exchanged, and the doubles of equal spins, which are differences of these, are not listed. A single has `spin`, `occupied`, `virtual`, `value`; a double `spins`, `occupied`, `virtual`, each with two entries, and `value`.
- *Spin.* That $\langle\hat{\mathcal S}^2\rangle$ is that of the reference only is said by one warning for UHF and ROHF.
- *Largest `memory_mib`:* the largest count whose bytes are representable, 8796093022207, as in M6.
- *Call.* For `ccsd` `solve` and then `check_forbidden`; for `ccsd(t)` `solve_with_triples`. Reference, check and triples get the group and the labels that the SCF ended with. Everything is computed and encoded before the driver writes a file.

<a id="t1-diagnostic"></a>
**`t1_diagnostic`** is the dimensionless real number [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036). It is given for an RHF reference with at least one correlated electron, for either formulation and both models, from the converged CCSD singles; the triples do not enter.
It is null for UHF, for ROHF and without correlated electrons, and zero if there are correlated electrons but no virtual orbital. What decides is `method.name`, not a comparison of the spin blocks. With `spin_orbital` the second form of the equation is used. The library function is [`t1_diagnostic`](../../modules/cc/include/mahoqc/cc/diagnostics.hpp) with the amplitudes and the SCF method; null is an empty `optional` (clarified in implementation (M9 part C)). For RHF every held matrix of singles must have the shape $v\times o$ of the counts of its spin, also without electrons; otherwise `internal_error`, before an element is read (clarified after the review of part C). It sees active orbitals only, so frozen electrons cannot be counted.
No value of it causes a warning or an error. `singles_norm` stays unnormalized and counts both spins; it is not this diagnostic.

<a id="failure-order"></a>
### Failure order

Keys, types and combinations that need no orbitals, including the range of `cc.frozen_core`, come before the SCF. After it: achieved convergence, metric, then steps 1 to 5 of the [reference](#reference) in their order, denominators, both memory plans, iteration, forbidden amplitudes, triples.
Clarified in implementation (M9 part F): before the SCF the order is that of the common driver, as for M6 and M7. First the envelope: the document and its top-level keys, `schema`, the scalar type, the names of the thresholds, `output`, and the sections that are not objects, `system` first and `cc` last. Then `system`, `method`, the SCF thresholds, the controls of `symmetry` with the detection and the subgroup, `basis` and the integrals; then the keys and values of `cc` in the order of its table, the two CC thresholds, `closed_shell` with UHF or ROHF, and the range of the frozen core. The SCF starts with the reduction of the overlap and the contents of `symmetry.occupations`; a restart file is read after that.
Failures of the metric, the stationarity, the semicanonical step, the denominators and the forbidden amplitudes cannot be produced reliably by an input; their order is tested in the library.
The first failure is reported. The gap before freezing thus precedes the cut for all references, as in [M6](mp2.md#failure-order), whose own order for MP2 is not touched. Stationarity precedes the cut for all references, and for ROHF also the semicanonical step.
Within each step check alpha before beta; the ROHF stationarity condition on the sum of both spins comes last. At a given cut a split copy precedes a small separation.

| Condition | Kind and location |
| --- | --- |
| Unknown key, bad type or value | `invalid_input` at the path |
| `closed_shell` with `uhf` or `rohf` | `invalid_input` at `cc.formulation` |
| Unavailable or complex scalar | `unsupported` at `numerics.scalar_type` |
| Count out of range (before the SCF), split copy, unresolved cut | `invalid_input` at `cc.frozen_core` |
| Plan above the limit | `invalid_input` at `cc.memory_mib`, with the bytes needed by CCSD and by the triples |
| Index beyond the representable range | `unsupported`, null |
| SCF or CCSD iterations exhausted | `not_converged`, null, with the last residual and energy change |
| Achieved SCF convergence, metric, stationarity, semicanonical reduction, gap, denominator, forbidden amplitudes, nonfinite or range-losing arithmetic as defined [above](#residual) | `numerical_failure`, null, naming the check and spin, value and limit where they apply |
| Impossible internal mapping, forbidden request to the backend | `internal_error` |

Rejected DIIS systems are not errors. The triples plan is checked before the first CCSD iteration, so that a run does not fail for memory after converging. Exit status 0 on success, 1 on error; no partial results.

<a id="version-option"></a>
### `--version`

Every executable accepts `--version` as its only argument and prints one line,
`<program> <version text> (<revision>)`, for example `mahoqc-cc 20261224-m009-dev (0123abc-modified)`, then exits with 0 without reading an input. The [version text](input-output-schema.md#version-text) is that of `provenance.version`; the revision is the first seven digits of the commit with `-modified` where `source_revision` has it.
Without a known commit or date the line is `mahoqc-cc unknown-m009-dev (unknown)`. The code is one function in `apps/common`.

This is the only output that is not JSON. The owner allowed this narrow exception on 2026-12-24; part F writes it into [`AGENTS.md`](../../AGENTS.md), the [runtime model](runtime-model.md#version-option), the [schema document](input-output-schema.md#version-text) and the [manual](../manual/input-document.md#version) in the same commit as the code.

Clarified in implementation (M9 part F): the function is `answer_version` in [`version.hpp`](../../apps/common/version.hpp). If the write returns an error the exit status is 1, with a message on standard error; if the reader of a pipe has gone, the program [ends by a signal](runtime-model.md#version-option), without a message. The [test](../../apps/common/tests/test_version.py) compares the executables it is given with all those that the build files under `apps/` define, so that a new one without the option fails.

<a id="complex-scalars"></a>
## Complex scalars

The library is templated and the spin-block equations hold for complex orbitals; every conjugation in the formulation is written out. Tests run the residual and the triples with complex numbers on the test backend; solver and DIIS are real in M9. The closed-shell form is
real only, a choice of scope, since [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022) and the triples are written with squares and symmetries of real numbers, and a complex scalar with it is refused at compile time. The executable accepts the real types, as M3 to M8 do. Two-component orbitals would need the spin-orbital form over a single list; the interface does not assume spatial orbitals common to both spins, but the spin blocks
assume $\mathcal M_S$ conservation, so that case is a different residual with the same solver and backend.

<a id="portability"></a>
## Portability

No system calls beyond those already in `core` and `io`. Sizes and counts are `Index`, never `long`. Functions of binary128 only through `core`. No dependence on the case or separator of paths in tests. Allocation failures are reported by the existing runtime rules.

<a id="deferred"></a>
## Deferred

| Subject | Where |
| --- | --- |
| Lambda equations, density matrices, gradients | [M11](cc-gradients.md), parts A to D accepted by the owner on 2026-12-30, part E implemented. `mahoqc-cc` and the interfaces above do not change; the backend gets two more [operations](cc-gradients.md#backend) |
| Amplitude files | Not planned |
| Density fitting, other backends | their milestones |
| Symmetry-blocked amplitudes | not planned |
| Semicanonical MP2 for ROHF | [M10, part A0](mp2.md#rohf-branch), implemented on 2026-12-27, accepted by the owner on 2026-12-30; the open-shell part of the [reference](#reference) moved to `posthf` without a change of any output |
| A $\mathcal T_1$ diagnostic for UHF and ROHF references | not planned ([reason](../notes/cc/m9-cc-notes.md#t1-notes)) |
| Iterative triples and beyond | M12 |
| EOM-CC with [`CC-EQ-024`](../formulation/cc/cc.md#cc-eq-024) | M13 |

<a id="implementation-parts"></a>
## Implementation parts and acceptance

| Part | Content | Acceptance before proceeding |
| --- | --- | --- |
| A | Module `cc`, amplitudes, interface, AO and test backends; neutral pieces of `posthf` and `scf` extracted; the verifier and `verify_cc.py` | Each operation of the AO backend equals direct sums for all types and both spin orders, with dressed, complex (test backend) and nonsymmetric inputs; `block` refuses more than two `particle` tags; `hole_slice` accepts three and one hole column; the ladder streams a batch larger than one through a single projection buffer; triangular reconstruction; outputs, messages and error order of the [programs named above](#modules) identical to the previous commit; `verify_cc.py` passes `CC-TR-001` to `CC-TR-010` |
| B | Residual in spin blocks, solver, memory plan, RHF and UHF references | Every residual component equals the verifier for arbitrary amplitudes, real and complex; the ring witness of two electrons; two-electron systems equal the full CI root concerned; DIIS rejection and fallback; attainable residuals measured per type, binary32 included; counter within the plan; failure paths |
| C | Closed-shell residual | Equals part B on RHF references component by component and as a converged energy; `t1_diagnostic` equal in both formulations; water values of MEST |
| D | ROHF reference, semicanonical step, frozen core for all references, symmetry check | The three stationarity conditions and a nonstationary determinant refused by each; semicanonical step over the full spaces, then the cut per spin, judged by the semicanonical energies and their defect; coupled copies and a degenerate species; metric and reduction tests per spin, also with one empty class; two different cores against the verifier, order of the steps, empty spins; symmetry on and off agree; published [CCSD energies of CH2](../verification/cc.md#published-ch2) with frozen core, ROHF included |
| E | Triples, both forms | Numerators and energy equal the verifier with $f_{ia}\ne0$; all nine choices per term; the order test with its controls; additivity; published [CCSD(T) energies of CH2](../verification/cc.md#published-ch2) with frozen core, ROHF included; counter within the plan, five mixed slices included |
| F | `mahoqc-cc`, manual; `--version` for all executables, with the exception in `AGENTS.md` | Schema, echo, nulls, replay, errors in order, memory refusal at the MiB boundary, manual with links; outputs of the other programs unchanged |
| G | Regressions, samples, PySCF comparison, calibration, closure | The [exit criteria](../../ROADMAP.md), all suites once in every configuration; the recorded [source comparisons](../notes/cc/m9-cc-notes.md#paper-comparison) reviewed against the final text |

Each part follows the test rules of [`AGENTS.md`](../../AGENTS.md): in every build configuration only its own tests and those of the code it changes, selected by name, each default test within about 30 seconds; mutation evidence for every new test; for changed existing code the comparison of program outputs with the previous commit over the regression and sample inputs. Regression tests and whole suites run at closure only. Mutation evidence is named in the [plan](../verification/cc.md#mutations).

<a id="manual-requirements"></a>
## Manual requirements

Besides the general [rules](../../AGENTS.md#docsmanual) the manual page states: which orbitals and which terms define ROHF-CCSD(T) here; that for ROHF the orbitals are made semicanonical in the full spaces first and the core is then frozen for each spin, so that the two cores may differ; that programs differ in this point, and that MahoQC follows the order reported for ROHF by [Watts, Gauss and Bartlett (1993)](../references/bibliography.md#watts-1993) and applies it to both UHF and ROHF; that a frozen-core ROHF energy is therefore not comparable with one of `mahoqc-ci`, which freezes common closed orbitals; that the energies are not variational and can lie below full CI; that (T) is unreliable where one determinant does not dominate; that spin is not projected; that the iteration starts from zero amplitudes and that the solution found is not certified; that convergence is a stopping rule and what the energy change does not show; what
`singles_norm` is not; how `t1_diagnostic` is normalized, when it is null, and that 0.02 in the study of [Lee and Taylor (1989)](../references/bibliography.md#lee-taylor-1989) was an empirical warning level and not a test; the memory estimate; and the error of first order in the residual.
