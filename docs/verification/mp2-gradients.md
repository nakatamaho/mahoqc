# MP2 gradients: verification

M10. Plan, proposed on 2026-12-26 by an AI agent before any production code, reviewed by a second and corrected after a judgement by a third; acceptance by the owner open. This document holds part A of the [parts](../../ROADMAP.md#m10-parts). The energy of ROHF has its [own plan](mp2.md#rohf-plan).
For the [design](../design/mp2-gradients.md) and the [densities](../formulation/mp2/mp2-densities.md).

**Budgets are fixed now.** A result above its budget is a failure to be explained; no budget is widened afterwards. Values that can only be found with the code are listed as [open calibrations](#calibration-a) and decide no acceptance until they are set.

## Three questions

1. **Source fidelity.** Two readings by AI agents on page images, 2026-12-26: the drafter ([notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-sources)), and a reviewer who derived the equations before a close reading of the draft and then compared them. No sign or factor of a displayed equation was changed; statements on the transposed blocks were. No human reading.
2. **Mathematical correctness.** The [derivation](../derivations/mp2/mp2-densities.md) with its exact checks, below.
3. **Implementation correctness.** A rational fixture, identities, invariances, comparison between types, below.

<a id="symbolic-a"></a>
## Mathematical checks of part A

[`verify_mp2_densities.py`](../../tools/symbolic/verify_mp2_densities.py), CTest `symbolic-mp2-densities`: `MPG-TR-001` to `MPG-TR-008` in exact rational arithmetic, standard library only. A line marked `control` is a comparison that must not hold. The references are operators on determinants and integrals over orbitals that were really changed;
the models and the determinant algebra are those of [`verify_rohf_mp2.py`](../../tools/symbolic/verify_rohf_mp2.py).

Result of 2026-12-26: all 229 lines pass, 155 of kind `finite` and 74 of kind `control`, in about 7 s (Python 3.12, and 3.14 in the environment of the CI).

- ROHF: (3,2) in five orbitals with zero and one frozen orbital, (2,1) with one frozen, where only singles exist.
- UHF: (3,2) in five orbitals with no core, equal and unequal cores and a fully frozen beta spin; (3,0) without beta electrons; (3,1) in four orbitals with one virtual alpha orbital. Both spins have different canonical orbitals. The two occupied spaces are **nested**, a special case.
- RHF: (2,2) in five orbitals with zero and one frozen orbital.
- A functional without singles although $f_{IA}\ne0$, as for RHF and UHF before convergence: (2,2) in four and (3,2) in five orbitals, with zero and one frozen orbital.

*Mutations of the program:* 49 changed copies, each with one fault in a factor, sign, spin, index, level, space or scope. All end with status 1, and each of the eight transformations fails in at least one of them. Two of them had passed the first version, in which the check of [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005) could lose one of its two spaces; the review found this, and each space now has a control of its own.
A further copy, with a test of the spin added to $\Theta$, passes because it is no fault: the integrals it skips are zero.
Not shown: larger models, orbitals of a molecule, UHF occupied spaces that are not nested, rounding, complex orbitals.

<a id="oracle"></a>
## Independent verifier (planned)

`tools/reference/mp2-gradient-oracle.py`, Python with `fractions` and `mpmath`. It is written **before** the C++ code of part A from the formulation, by its own path, and imports nothing from the production code. It has two independent parts:

| Part | Method | Written to the fixture |
| --- | --- | --- |
| Exact | Rational models as above. First-order function from the determinant equation; $D^{(0)}$ from operators; $\Theta$ from differences of integrals over changed orbitals. **Not** from spin blocks, division formulas or a transformation by quarters | $h$, integrals, orbitals, levels, $E_{\mathrm S}$, $E_{\mathrm D}$, $D^{(0)}$, $\Theta$ as fractions |
| High precision | Random models with [200 digits](#fixture-precision), orbitals from its own SCF iteration, UHF occupied spaces in general position, dropped overlap modes, degenerate levels. General spin-orbital equations in rotated orbitals, [`MP2-EQ-010`](../formulation/mp2/mp2.md#mp2-eq-010) solved as a linear system | The same with $S$, 200 digits; labelled numerical |

<a id="fixture-precision"></a>
*Precision of the numerical part.* The widest type tested has 512 bits; its rounding budget below is about $5\cdot10^{-152}$ for five functions and scales of one. Forty digits would not do: orbitals written with 40 digits are orthonormal to $10^{-40}$ only, while the budget with 256 bits is about $6\cdot10^{-75}$. The program therefore works and writes with 200 digits, its SCF residual included.
It repeats everything with 240 digits; no written number may move by more than $10^{-3}$ of its budget with 512 bits. For each model it also writes $S$, the eigenvectors of $S$ that are kept and dropped, the electron numbers, the frozen columns of each spin and the orbitals of each spin themselves: the C++ test takes these orbitals, so that there is no freedom of phase or inside a level. Experiments with finite differences keep their own 40 digits and give no fixture.

The program writes `modules/posthf/tests/data/mp2-densities.json` with its version and the numbers of every model. A second run must give the same bytes. Its own checks are the relations [`MPG-EQ-004`](../formulation/mp2/mp2-densities.md#mpg-eq-004), [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005) and the agreement of the two parts on common models. The energy differences and the response are added with part B.

*Cases:* (3,2) with zero and one frozen orbital and unequal cores, for ROHF and UHF; frozen orbitals that are **not** the first columns; two open orbitals; (2,1) with one frozen; no beta electron; one spin fully frozen; no virtual orbital of alpha; no virtual orbital at all; all electrons frozen; degenerate active levels, occupied and virtual; a closed shell for RHF and for ROHF with $f_{ia}\ne0$; nonorthogonal functions with one dropped overlap mode, where $\Theta$ has a part outside the orbital space.

<a id="budgets-a"></a>
## Budgets of part A

$e$, $K$, $L$, $\gamma$, $M$ and the component scales $A_x$ are those of the [ROHF plan](mp2.md#rohf-plan). For a double let $x$ be its numerator (an integral or a difference of two) and

- $\theta_0=\max(64K,\operatorname{cond}_{\mathrm r})\,e\,M$, the error allowed in one integral; $b=(\lvert x\rvert+\theta_0)/\lvert\Delta\rvert$ and $b_0=M/\lvert\Delta\rvert$;
- $A_{D,PQ}=\sum w\,(b_0b'+b\,b_0')$ over the products $w\,t\,t'$ of [`MPG-EQ-007`](../formulation/mp2/mp2-densities.md#mpg-eq-007), singles included with their own $x$ and $\Delta$; a single amplitude $t_i^a$ in the occupied–virtual block counts $b_0$;
- $A_{\Theta,\mu P}=2\sum\bigl(b_0(\lvert g\rvert+\theta_0)+b\,M\bigr)$ over the products $t\,g$ of [`MPG-EQ-008`](../formulation/mp2/mp2-densities.md#mpg-eq-008), and with an orbital row $A_{\Theta,QP}=\sum_{\mu}\lvert C_{\mu Q}\rvert A_{\Theta,\mu P}$.

For a matrix that is summed over the spins the scales of both spins are added. All scales are formed in the orbitals of the fixture, in which $f$ is diagonal inside the spaces, also inside a degenerate level and also if the program is run in rotated orbitals. Carried to AOs they are $\lvert C\rvert A_D\lvert C\rvert^{T}$ and $A_{\Theta}\lvert C\rvert^{T}$. For a molecule the orbitals of the run take the place of those of the fixture.

| Comparison, every element | Budget | Kind and reason |
| --- | --- | --- |
| Fixture against the program, matrices in AOs, for $\Theta$ the occupied and the virtual part of $\Theta C^{T}$ apart | $64Ke(L/\gamma)A$, carried to AOs with $\lvert C\rvert$ | Rounding. The empirical factor of the ROHF energy; no bound. In AOs because orbitals inside a level are not unique |
| [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005), models and molecules | $64Ke(L/\gamma)\bigl[A_{\Theta,PQ}+A_{\Theta,QP}+2\sum_R(\lvert f_{PR}\rvert A_{D,RQ}+A_{D,PR}\lvert f_{RQ}\rvert)\bigr]$ | Rounding; the relation holds at every SCF residual. It is no test of the [solution](../formulation/mp2/mp2-densities.md#mpg-eq-005), which the first row is |
| Trace of $D^{(0)}$ of each spin | $64Ke(L/\gamma)\sum_PA_{D,PP}$ | Rounding |
| Energies of [`MPG-EQ-004`](../formulation/mp2/mp2-densities.md#mpg-eq-004) against `mp2` with symmetry off, same orbitals | $64Ke(L/\gamma)\sum_xA_x$, four times this for a trace of $\Theta$ | Rounding |
| The same against `mp2` with symmetry on | The row above with its $\theta_0$ for $64KeM$ in $A_x$ | The energy leaves out integrals that are zero by symmetry |
| RHF against the spin blocks on the same orbitals; rotations inside the active occupied and the virtual space; ROHF against UHF on one determinant that solves both | First row | Rounding |
| Any accepted memory limit; amplitudes kept or not | Equal bits | No batches |

A matrix without contributions is exactly zero on both sides. In binary32 the budgets are weak; the wider types carry the evidence.

<a id="calibration-a"></a>
**Open calibrations.** (1) Molecules in two scalar types: differences of $D^{(0)}$ and $\Theta$ are of first order in the SCF residuals; they are measured and recorded, and no limit is stated for them now. (2) The largest element between inequivalent species as a multiple of $e\operatorname{cond}_{\mathrm r}$: measured here, limit set in part D. (3) The factor 64 is empirical. If a correct program exceeds a budget, the cause is shown first and the owner decides.

## Tests of part A

Three kinds of input are kept apart. (a) Converged solutions go through `make_spin_reference`; the frozen count is one number for both spins, the frozen columns may differ. (b) Hand-made references, with unequal **numbers** of frozen orbitals or a large residual, go to the density function directly; the checks of the builder would refuse them. (c) Errors of the count, the memory limit, slices and denominators are tested through `mp2`.

- *Reference.* `make_spin_reference` against the measured values of `mp2` bit for bit, RHF, UHF, ROHF; every failure of the energy through `mp2` with its text, location and order, two faults at once included, and those of reference and core through the builder; $C^{\sigma}=CU^{\sigma}$; lifetime: the SCF result is destroyed before the reference is used.
- *Core.* Different frozen columns in the two spins, not the first ones with symmetry; a level at the cut; none; all.
- *Densities.* The fixture in four types and MPFR with 512 bits, with RHF, UHF and ROHF determinants that are not stationary. Molecules: water, distorted ammonia, OH (UHF), O2 (UHF), NH2 (ROHF), methane, each with and without a core; the identities of the table.
- *Amplitudes that are returned.* Each kept block and the singles, element by element, against those of the fixture in orbitals without degenerate levels, budget $64Ke(L/\gamma)b_0$: orientation of the $\alpha\beta$ block, order of the indices, extents, zeros of the padded form, a spin with all orbitals frozen. The densities and the byte count do not see a fault in the copy.
- *Range.* Integrals near both ends of the range; a NaN in one integral; a tiny product that must not be refused.
- *Memory.* For the planner of the phase: the least number of bytes is accepted, one less is refused; a counting allocator of the test build finds the planned bytes, for all types, with and without kept amplitudes, padded and not, for unequal spins and an empty one.
- *Unchanged.* Required at this part, although the regression suite itself runs at closure only: all programs that link `posthf` over every input of `regressions/` and `samples/` against the commit before: JSON with the spelling of numbers, side-car files, exit status and standard error bit for bit, except revision, version, times and run-specific paths.

<a id="mutations-a"></a>
### Mutations of the code

| Fault | Found by |
| --- | --- |
| $w_{\sigma\tau}$ one half for opposite spins, or one for equal spins; factor 2 of $\Theta$ missing | Fixture |
| Exchange missing or with a plus sign in $t^{\sigma\sigma}$; twice, once in $t$ and once in the integral | Fixture; `MPG-EQ-005` |
| Sums for spin $\sigma$ taken over its own spin only | Fixture with $N_{\alpha}\ne N_{\beta}$ |
| Levels of $\sigma$ used for $\tau$ | Fixture |
| Frozen set taken as the first columns; core of alpha for beta | Fixture with unequal cores |
| Row of a frozen orbital in $\Theta$ set to zero | Fixture |
| Singles left out of $D^{(0)}$; entered in one triangle only; entered for RHF or UHF | ROHF fixture; closed shell and UHF determinant with $f_{ia}\ne0$ |
| A kept block or the returned singles changed after the sums; $\tilde t$ kept for $t$; $\alpha\beta$ kept with the other orientation; a pair $a,b$ overwritten before it is read | Returned amplitudes; the last one also the fixture |
| $\Theta$ projected on the orbitals before it is returned | Fixture with a dropped mode |
| Closed-shell matrices returned for one spin | Traces of $\Theta$; RHF against spin blocks |
| Reference of the energy built a second time with another core | Bit comparison of the measured values |
| Rank-three array left out of the plan | Counting allocator |

## Configurations and acceptance

The [four configurations](mp2.md#rohf-plan) of the ROHF plan: tests of the part and of the changed code, selected by name. No whole suite and no regression test before closure.

| Item before the code | State |
| --- | --- |
| Notation | [Symbols](../formulation/notation.md#m10-gradient-notation) |
| References, metadata | [Bibliography](../references/bibliography.md#m10-gradient-references) |
| Notes, derivation, formulation, IDs | [Notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-sources), [derivation](../derivations/mp2/mp2-densities.md), [formulation](../formulation/mp2/mp2-densities.md), [registry](../provenance/equation-id-registry.tsv) |
| Algorithm, assumptions | [Design](../design/mp2-gradients.md#schedule); MP2-AS-003, MP2-AS-004, [MPG-AS-001](../derivations/mp2/mp2-densities.md#mpg-as-001) |
| Verification strategy, independent oracle | This document; the [verifier](#oracle) is planned |
| Provenance | [Derivation map](../provenance/derivation-map.md#mp2-gradients-m10) |
| Review of the documents | By an AI agent, 2026-12-26; findings judged and entered by another. No human review |
| Acceptance by the owner | Open |

Part A is accepted when every row of the tables is met or its failure is explained and decided, with the outputs of all programs unchanged.
