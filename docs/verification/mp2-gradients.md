# MP2 gradients: verification

M10, accepted by the owner and closed on 2026-12-30. Plans and results of parts A to F of the [milestone](../../ROADMAP.md#m10-parts). The plans of parts A to E were proposed by an AI agent before any production code of their part, parts A and B on 2026-12-26, the others on 2026-12-27, reviewed by a second and corrected after a judgement by a third. All parts are implemented; results: [A](#part-a-results), [B](#part-b-results), [B2](#part-b2-results), [C](#part-c-results) and its [step 2](#part-c-step-2), D, steps [1](#part-d-results), [2](#part-d-step-2) and [3](#part-d-step-3), E, steps [1](#part-e-results), [2](#part-e-step-2) and [3](#part-e-step-3), and [F](#part-f). At the end stand the [closure run](#closure-run), the [exit criteria](#exit-criteria) with their limits and [what the owner accepted](#owner-acceptance). The energy of ROHF has its [own plan](mp2.md#rohf-plan).
For the [design](../design/mp2-gradients.md) and the [densities](../formulation/mp2/mp2-densities.md).

**Budgets are fixed now.** A result above its budget is a failure to be explained; no budget is widened afterwards. Values that can only be found with the code are listed as [open calibrations](#calibration-a) and decide no acceptance until they are set.

## Three questions

1. **Source fidelity.** Two readings by AI agents on page images, 2026-12-26: the drafter ([notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-sources)), and a reviewer who derived the equations before a close reading of the draft and then compared them. No sign or factor of a displayed equation was changed; statements on the transposed blocks were. No human reading. A later reading of all parts is recorded [below](#source-fidelity).
2. **Mathematical correctness.** The [derivation](../derivations/mp2/mp2-densities.md) with its exact checks, below.
3. **Implementation correctness.** A rational fixture, identities, invariances, comparison between types, below.

<a id="source-fidelity"></a>
## Source fidelity

**Second reading of the sources, all parts, 2026-12-30.** An AI reader (Pi, GPT 6.3 Astra), not a human reader, compared the documents of M10 at `0d58852` with page images of the textbook and the 21 papers of the bibliography for [the energy](../references/bibliography.md#m10-references) and [the gradients](../references/bibliography.md#m10-gradient-references), those read for M9 included.

*Read:* title pages against the bibliography; the equations named in the [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-comparison), the earlier comparisons as samples and not every step again; conventions and conditions; the published energies of NH2 and Li3 with their settings; every later attribution to a paper.

*Result.* No equation of MahoQC and no literature value had to change. The ten findings concern attributions, conditions and locators.

*Changed afterwards* by the judge (Pi, Claude Opus 5.6), who looked at the pages concerned again:

- Rotations inside a space need no response only if no orbital is frozen ([Handy et al.](../references/bibliography.md#handy-1985)).
- Li3: the frequencies have their table, and the decimal numbers are marked as those of MahoQC.
- The quadratic error of a corrected energy is stated in the source for CI; its use for MP2 is ours.
- Two printed equations are described as printed: the sums in (4) of [Lauderdale et al. (1991)](../references/bibliography.md#lauderdale-1991) and the last term of (11b) of [Trucks et al.](../references/bibliography.md#trucks-1988).
- Definitions of the ROHF energy are said to differ in general, not always; occupied–virtual Fock elements need not vanish.
- Published energies: "six decimal places" in place of six digits, how the rows of the tables of NH2 are [read](mp2.md#rohf-published), and where the agreement of the stretched Hartree–Fock energies comes from. Names of authors and of the two kinds of density.

*Open or of our own.* The two stretched energies of NH2 still [differ](mp2.md#rohf-step-2-published) from the print. The frequencies of Li3 are context and no acceptance test. Corrections for residuals, the test for an exchange of orbitals, gates, limits and constants of calibrations are work of MahoQC and have no source.

*Not checked:* DOI, issue numbers and other metadata that the copies do not show; papers known only through others, among them those on Roothaan's partition; priority; programs and calculations. The lower half of p. 62 of [Salter et al.](../references/bibliography.md#salter-1987) is printed twice over itself in the copy and was read in part. The original AI reader sampled the corrections against all ten findings, without reopening the papers. No human has compared the documents with the sources.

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
## Independent verifier

[`mp2-gradient-oracle.py`](../../tools/reference/mp2-gradient-oracle.py), Python with `fractions` and `mpmath`, written **before** the C++ code of part A from the formulation. It imports nothing from MahoQC, neither the production code nor another tool. It writes [`mp2-densities.json`](../../modules/posthf/tests/data/mp2-densities.json); the header of the program documents the format (since part B in [`mp2_gradient_densities.py`](../../tools/reference/mp2_gradient_densities.py)). Two parts derive the results in different ways:

| Part | Method | Results |
| --- | --- | --- |
| Exact, 20 models | Amplitudes from the linear equation between determinants, with $H_0$ and the perturbation applied as operators; $f$ from energies of determinants with one electron more or less; $D^{(0)}$ as expectation values; $\Theta$ from differences of integrals over changed orbitals, which are exact because each integral is linear in one orbital. **Not** from spin blocks, division by levels or a transformation by quarters | Fractions |
| High precision, 8 models | Orbitals from an SCF iteration of its own. [`MP2-EQ-010`](../formulation/mp2/mp2.md#mp2-eq-010) as linear systems in orbitals turned at random inside the active occupied and the virtual spaces, where $f$ is not diagonal; then [`MPG-EQ-002`](../formulation/mp2/mp2-densities.md#mpg-eq-002) and [`MPG-EQ-003`](../formulation/mp2/mp2-densities.md#mpg-eq-003), turned back. It tests these equations against the operators on the exact models and does not derive them | 200 digits, labelled numerical |

The parts share the input of a model, the lists of active columns, matrix products, elimination and the symmetry of the integrals.

*Written for each model:* $h$, unique integrals, $S$, its kept and dropped eigenvectors, electron numbers, frozen columns, levels and orbitals of each spin, for ROHF also the common orbitals, with $U^{\sigma}=C^{T}SC^{\sigma}$; the reference energy without nuclear repulsion, $E_{\mathrm S}$, $E_{\mathrm D}$, $D^{(0)}$, $\Theta$. For RHF both matrices are sums over the spins.
Without equal active levels also every active amplitude, labelled by spin and orbital: ROHF singles, the bare opposite-spin doubles for RHF, otherwise $\alpha\alpha$, $\beta\beta$ and $\alpha\beta$ doubles. The C++ test maps the labels to the returned layout by itself and takes the orbitals as they are, so that there is no freedom of phase or inside a level.
All inputs are fractions. Numerators and denominators have up to 175 digits, more than the range of binary32: the test scales both before it divides. No scale of a budget is written; all follow from these numbers.

<a id="fixture-precision"></a>
*Precision of the numerical part.* The widest type tested has 512 bits; its rounding budget below is about $5\cdot10^{-152}$ for five functions and scales of one. Orbitals written with 40 digits would be orthonormal to $10^{-40}$ only. The program therefore works and writes with 200 digits, its SCF residual included. This is the working precision and not a number of correct digits.
It repeats the same input with 240 digits. Signs, and orthogonal frames within each degenerate group of overlap modes and orbitals, are first aligned to the run with 200 digits, respecting spin, occupation and core. Matrices over AOs are formed from the orbitals of each run without alignment. A quantity with a comparison budget at 512 bits may change by at most $10^{-3}$ of that budget. Other numerical fields must agree within $10^{-3}e_{512}\max(1,\lvert x\rvert)$ in the stated units, with $e_{512}$ the rounding unit $e$ of that type; discrete data must be equal.
For a stationary model the maximum SCF residual must be at most $10^{-3}\cdot64Ke_{512}L$ in both runs. The repetition tests the fixture, not the production program. Experiments with finite differences keep their own 40 digits and give no fixture.

*Structural zeros.* A zero is structural if the quantity has no permitted term: rows and columns of $D^{(0)}$ and columns of $\Theta$ of a frozen orbital, the occupied–virtual block of $D^{(0)}$ for RHF and UHF, sums without terms, and in the C++ layout repeated indices of equal-spin amplitudes and frozen padding. These are exact zeros before anything is aligned or written. The **row** of a frozen orbital in $\Theta$ is not one of them.
Zeros by symmetry or cancellation are not structural; the numerical part gives rounding errors there, at most about $10^{-200}$. A decimal below $10^{-190}$ is written as `0`, since it would otherwise be refused as input in binary32, and one between $10^{-190}$ and $10^{-30}$ stops the program. This rule was looked at for these models and proves no zero; a model with small physical numbers needs another one. Fractions are never cut.

*Cases.* (3,2) with zero and one frozen orbital and unequal cores, for ROHF and UHF; frozen orbitals that are **not** the first columns; two open orbitals; (2,1) with one frozen; no beta electron; one spin fully frozen; no virtual orbital of alpha; no virtual orbital at all; all electrons frozen; equal active levels, occupied and virtual; determinants that are not stationary, for RHF, UHF and ROHF, with one closed shell given as RHF and as ROHF;
UHF occupied spaces in general position; nonorthogonal functions with one dropped overlap mode for each reference and with two equal ones for UHF, where $\Theta$ has a part outside the orbital space. Without a virtual orbital of alpha the stationary ROHF model has beta doubles and no singles. Every model is tested for what it is there for.

*Checks of the program.*

- Both parts agree to 185 digits on all 20 exact models, in every energy, amplitude and matrix element.
- [`MPG-EQ-004`](../formulation/mp2/mp2-densities.md#mpg-eq-004) and [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005), exactly or to 180 digits; $f$ formed again from $h$ and the integrals; whether the determinant is stationary, on the physical Fock matrices and not on the operator of the iteration.
- Frozen and active columns together are all columns, once each, and the number of amplitudes is that of the allowed excitations. Both parts use the same lists, so that their agreement does not test them.
- No exact model has a dropped mode. $\Theta$ of every numerical model is therefore compared with differences of integrals for each orbital, along one random direction over all functions **and along every dropped mode**. One direction sees one number of a column only and does not verify the part outside the orbital space.

`--check FILE` (CTest `mp2-densities-reference`, skipped without `mpmath`) builds all inputs again and requires the same record, evaluates the relations, and repeats the numerical part from the numbers of the file with an agreement of 180 digits, amplitudes included. It repeats neither the exact part nor the iterations nor the 240 digits. `--compare FILE` generates everything again and compares the bytes; it belongs to reviews and to the closure.

*Results of 2026-12-27.* 28 models, 555,491 bytes. The bytes are the same with one and with five processes and on two systems (Python 3.12 with mpmath 1.2.1, Python 3.14 with mpmath 1.3.0). The full generation takes about 70 s of processor time, the check 3 to 5 s. The iterations end at residuals of at most $10^{-199}$ and $10^{-239}$. The repetition uses at most $6\cdot10^{-47}$ of what is allowed for quantities with a budget and $2\cdot10^{-43}$ for the others.
The reviewer computed all 28 models with a third program from the spin-block equations, without rotations or determinants: the 20 exact ones agree as fractions, the 8 numerical ones to $4.4\cdot10^{-199}$.

*Faults.* 53 copies with one fault each, in factors, signs, exchange, spin, core, singles, projection of $\Theta$, modes, precision and writing, are all found, 49 by the generation and 4 by `--check`. The review found four gaps in the controls, and each has a control and faults of its own now: a wrong multiple of a dropped mode in one column of $\Theta$; an error of $10^{-50}$ in a listed amplitude; records with wrong metadata or a wrong form; an active orbital missing in both parts. No number of the fixture had been wrong.

*Not visible to it:* a common error in the definitions, for example of the zeroth-order operator, of the active space or of [`MPG-AS-001`](../derivations/mp2/mp2-densities.md#mpg-as-001); an error in the input that both parts read in the same way; larger models, complex orbitals, molecules. The exact list has no UHF model with exactly one virtual alpha orbital and no RHF (2,2) model with a core; the formulas are checked for both by the [symbolic program](#symbolic-a), and no planned mutation needs them.
Memory, bit equality, errors and lifetime are tests of the C++ code. The energy differences and the response are in [part B](#oracle-b).

<a id="budgets-a"></a>
## Budgets of part A

$e$, $K$, $L$, $\gamma$, $M$ and the component scales $A_x$ are those of the [ROHF plan](mp2.md#rohf-plan). $\gamma$ is the smallest gap among those that [exist](mp2.md#rohf-budgets): occupied–virtual of each spin that has both, and the cut of each spin that has one. A quantity without terms must be exactly zero on both sides, and no $\gamma$ is formed for it. This is decided for each quantity: without doubles there can still be singles.

For a double let $x$ be its numerator (an integral or a difference of two) and

- $\theta_0=\max(64K,\operatorname{cond}_{\mathrm r})\,e\,M$, the error allowed in one integral; $b=(\lvert x\rvert+\theta_0)/\lvert\Delta\rvert$ and $b_0=M/\lvert\Delta\rvert$;
- $A_{D,PQ}=\sum w\,(b_0b'+b\,b_0')$ over the products that [exist](#budgets-a-zeros) $w\,t\,t'$ of [`MPG-EQ-007`](../formulation/mp2/mp2-densities.md#mpg-eq-007), singles included with their own $x$ and $\Delta$; a single amplitude $t_i^a$ in the occupied–virtual block counts $b_0$;
- $A_{\Theta,\mu P}=2\sum\bigl(b_0(\lvert g\rvert+\theta_0)+b\,M\bigr)$ over the products that [exist](#budgets-a-zeros) $t\,g$ of [`MPG-EQ-008`](../formulation/mp2/mp2-densities.md#mpg-eq-008), and with an orbital row $A_{\Theta,QP}=\sum_{\mu}\lvert C_{\mu Q}\rvert A_{\Theta,\mu P}$.

For a matrix that is summed over the spins the scales of both spins are added. All scales are formed in the orbitals of the fixture, in which $f$ is diagonal inside the spaces, also inside a degenerate level and also if the program is run in rotated orbitals. Carried to AOs they are $\lvert C\rvert A_D\lvert C\rvert^{T}$ and $A_{\Theta}\lvert C\rvert^{T}$. For a molecule the orbitals of the run take the place of those of the fixture.

| Comparison, every element | Budget | Kind and reason |
| --- | --- | --- |
| Fixture against the program, matrices in AOs, for $\Theta$ the occupied and the virtual part of $\Theta C^{T}$ apart | $64Ke(L/\gamma)A$, carried to AOs with $\lvert C\rvert$ | Rounding. The empirical factor of the ROHF energy; no bound. In AOs because orbitals inside a level are not unique |
| [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005), models and molecules | $64Ke(L/\gamma)\bigl[A_{\Theta,PQ}+A_{\Theta,QP}+2\sum_R(\lvert f_{PR}\rvert A_{D,RQ}+A_{D,PR}\lvert f_{RQ}\rvert)\bigr]$ | Rounding; the relation holds at every SCF residual. It is no test of the [solution](../formulation/mp2/mp2-densities.md#mpg-eq-005), which the first row is |
| Trace of $D^{(0)}$ of each spin | $64Ke(L/\gamma)\sum_PA_{D,PP}$ | Rounding |
| Energies of [`MPG-EQ-004`](../formulation/mp2/mp2-densities.md#mpg-eq-004) against `mp2` with symmetry off, same orbitals | $64Ke(L/\gamma)\sum_xA_x$, four times this for a trace of $\Theta$ | Rounding |
| The same against `mp2` with symmetry on | The row above with its $\theta_0$ for $64KeM$ in $A_x$ | The energy leaves out integrals that are zero by symmetry |
| RHF against the spin blocks on the same orbitals; rotations inside the active occupied and the virtual space; ROHF against UHF on one determinant that solves both | First row | Rounding |
| Any accepted memory limit, amplitudes included; matrices with amplitudes kept or not | Equal bits, signs of zeros included | No batches |
| Each reported value against the same sum that the test forms from the returned matrices, for each spin | $64Ke$ times the sum of the magnitudes; the trace of $D^{(0)}$ and its largest element between species in equal bits | Rounding of this one sum. It tests the report, not the identity |

<a id="budgets-a-zeros"></a>
**Exact zeros** are the [structural ones](#oracle) of the matrices and of the returned amplitudes. Without active pairs $D^{(0)}$ and $\Theta$ are exactly zero on both sides; the same holds for the matrix of one spin alone that has no contribution. Zeros by a spatial symmetry are compared within the budget. A product of the scales exists only if **every** amplitude in it does. One with an amplitude of equal spins with $i=j$ or $a=b$ is left out as a whole, with its $\theta_0$ and its $b_0$, also if the other amplitude is allowed. A spin with one active hole has no product of its own spin.

In binary32 the budgets are weak; the wider types carry the evidence.

<a id="calibration-a"></a>
**Open calibrations.** (1) Molecules in two scalar types: differences of $D^{(0)}$ and $\Theta$ are of first order in the SCF residuals; they are measured and recorded, and no limit is stated for them now. (2) The largest element between inequivalent species as a multiple of $e\operatorname{cond}_{\mathrm r}$: measured here, limit set in [part D](#budgets-d). (3) The factor 64 is empirical. If a correct program exceeds a budget, the cause is shown first and the owner decides.

<a id="tests-a"></a>
## Tests of part A

Three kinds of input are kept apart. (a) Converged solutions go through `make_spin_reference`; the frozen count is one number for both spins, the frozen columns may differ. (b) Hand-made references, with unequal **numbers** of frozen orbitals or a large residual, go to the density function directly; the checks of the builder would refuse them. (c) Errors of the count, the memory limit, slices and denominators are tested through `mp2`.

- *Reference.* `make_spin_reference` against the measured values of `mp2` bit for bit, RHF, UHF, ROHF; every failure of the energy through `mp2` with its text, location and order, two faults at once included, and those of reference and core through the builder; $C^{\sigma}=CU^{\sigma}$; lifetime: the SCF result is destroyed before the reference is used.
- *Core.* Different frozen columns in the two spins, not the first ones with symmetry; a level at the cut; none; all.
- *Densities.* The fixture in four types and MPFR with 512 bits, with RHF, UHF and ROHF determinants that are not stationary. Molecules: water, distorted ammonia, OH (UHF), O2 (UHF), NH2 (ROHF), methane, each with and without a core; the identities of the table.
- *Amplitudes that are returned.* Each kept block and the singles, element by element, against those of the fixture in orbitals without degenerate levels, budget $64Ke(L/\gamma)b_0$ for active entries and exact zero for frozen padding, without forming a denominator there: orientation of the $\alpha\beta$ block, order of the indices, extents, zeros of the padded form, a spin with all orbitals frozen. The densities and the byte count do not see a fault in the copy.
- *Range.* Integrals near both ends of the range; a NaN in one integral; a tiny product that must not be refused; a reported sum that is not finite although the matrices are.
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
| Verification strategy, independent oracle | This document; the [verifier](#oracle) with its fixture, 2026-12-27, reviewed and judged by AI agents |
| Provenance | [Derivation map](../provenance/derivation-map.md#mp2-gradients-m10) |
| Review of the documents | By an AI agent, 2026-12-26; findings judged and entered by another. No human review |
| Acceptance by the owner | 2026-12-30 |

Part A is accepted when every row of the tables is met or its failure is explained and decided, with the outputs of all programs unchanged.

<a id="part-a-results"></a>
## Part A: results (2026-12-27)

The [common reference](../design/mp2-gradients.md#spin-reference) and the [densities](../design/mp2-gradients.md#densities) are implemented as designed; the points that the design had left open are entered there. Written by an AI agent, reviewed by a second and corrected after a judgement by a third, [below](#part-a-review); no human review. Budgets, outputs, runs and mutations are those after the corrections, times and memory from before; the calculation did not change. The host is an AMD processor of the kernel Zen, shared with other work.

**Outputs.** `mahoqc-mp2`, `mahoqc-cc` and `mahoqc-ci`, the programs that link `posthf`, against those of `e8e04f0`, both GCC Release with all types: 144 runs over every input of `regressions/` and `samples/`, those of M10 included, each in its own type and in every type with a stored reference or expected error. **No difference** in the JSON text, 438 binary files, other files, exit status and standard error. Left out are revision, version, start and wall time. 21 runs end with the error that the case expects.

**Budgets.** Largest share of the budget in each type; a share of 1 would be the limit. No comparison misses its budget.

| Comparison | binary32 | binary64 | binary128 | 256 bits | 512 bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixture, 28 models: $D^{(0)}$ | 5.5e-4 | 7.3e-4 | 1.2e-3 | 7.2e-4 | 1.3e-3 |
| the same: occupied part of $\Theta C^{T}$ | 2.0e-4 | 1.8e-4 | 3.0e-4 | 3.7e-4 | 1.9e-4 |
| the same: virtual part | 2.1e-4 | 2.6e-4 | 2.9e-4 | 3.0e-4 | 1.9e-4 |
| Returned doubles, 24 models | 5.0e-4 | 7.7e-4 | 8.1e-4 | 6.4e-4 | 9.6e-4 |
| Returned singles | 1.1e-3 | 1.2e-3 | 1.6e-3 | 9.8e-4 | 2.4e-3 |
| Fixture through `make_spin_reference`, 20 models, the largest of the three matrices | 1.0e-3 | 1.3e-3 | 8.6e-4 | 7.7e-4 | 1.1e-3 |
| Turned and exchanged orbitals; RHF against spin blocks; the path of ROHF on UHF determinants: the same | 5.5e-4 | 7.3e-4 | 1.2e-3 | 7.2e-4 | 1.3e-3 |
| [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005), models | 6.3e-5 | 1.1e-4 | 1.4e-4 | 1.3e-4 | 1.3e-4 |
| the same, molecules | 1.1e-6 | 1.0e-6 | 8.8e-7 | 2.0e-6 | |
| Trace of $D^{(0)}$, models; molecules | 5.1e-5; 7.2e-8 | 3.9e-5; 2.2e-7 | 3.6e-5; 1.5e-7 | 5.1e-5; 1.4e-7 | 5.1e-5 |
| Reported values against own sums, models; molecules | 3.0e-3; 2.6e-3 | 3.6e-3; 2.4e-3 | 0; 0 | 0; 0 | 0 |
| Energies of [`MPG-EQ-004`](../formulation/mp2/mp2-densities.md#mpg-eq-004), models | 8.6e-4 | 1.5e-3 | 9.9e-4 | 9.5e-4 | 8.4e-4 |
| the same, molecules, symmetry on and off | 1.0e-5 | 6.4e-6 | 1.5e-5 | 1.3e-5 | |
| RHF against spin blocks, molecules | 6.3e-7 | 9.8e-7 | 1.3e-6 | 6.1e-7 | |
| Planned limit, a wide one, amplitudes kept or not | Equal bits | Equal bits | Equal bits | Equal bits | Equal bits |

- *ROHF against UHF.* Every stationary UHF model is also given to the path of ROHF, where its singles are zero. For most of them no ROHF determinant exists, and the comparison is one of algebra: singles that vanish change nothing. In `scf-uhf-degenerate` the occupied beta orbitals lie in the space of the alpha ones and there are doubles; this is the comparison of the plan, one determinant that solves both, and the test requires such a model. No second SCF is run.
- *Molecules:* water, distorted ammonia, methane, OH, O2 and NH2, each with symmetry off and on and with zero and one (O2: two) frozen orbitals, in STO-3G. With 256 bits they have as many functions with one exponent each, because the contracted integrals take over half a minute with sanitizers. Without symmetry the energy of `mp2` has no mask, so that both rows of the plan are run.
- For molecules the scales grow with sums over magnitudes, and the shares are much smaller than for the models. There a fault is seen in binary64 and wider types; the fixture carries the evidence in binary32.
- UHF of O2 in STO-3G, started from the core Hamiltonian, ends in a solution with a broken axial symmetry (working group $D_{2h}$). It is a stationary determinant like any other for these identities, and no statement on the ground state.

**Open calibrations**, measured; no limit is set here.

1. *Two scalar types*, over basis functions. The largest difference of an element of $D^{(0)}$ and of the two parts of $\Theta C^{T}$, with zero frozen orbitals, beside the larger residual of the two SCF runs:

| Molecule, symmetry | binary32–binary64: $D^{(0)}$, $\Theta$ | Residual | binary64–binary128: $D^{(0)}$, $\Theta$ | Residual |
| --- | --- | ---: | --- | ---: |
| Water, on | 9.9e-8, 4.3e-7 | 3.3e-6 | 1.7e-14, 4.9e-14 | 1.4e-12 |
| Ammonia, off | 1.0e-7, 2.5e-7 | 3.5e-6 | 3.2e-13, 1.4e-12 | 1.3e-11 |
| Methane, on | 7.9e-8, 3.7e-7 | 6.7e-6 | 9.4e-16, 1.2e-15 | 6.5e-14 |
| OH, on | 1.2e-6, 4.1e-6 | 4.5e-5 | 9.5e-14, 2.7e-13 | 4.7e-12 |
| O2, on | 1.4e-6, 3.5e-6 | 3.3e-5 | 5.1e-14, 1.6e-13 | 5.0e-12 |
| NH2, on | 1.6e-5, 5.9e-7 | 1.3e-5 | 8.3e-13, 6.9e-14 | 6.4e-13 |
| NH2, off | 2.8e-5, 4.7e-6 | 1.4e-5 | 1.2e-11, 2.0e-12 | 6.0e-12 |

   The differences follow the residual with a factor of about 0.01 to 2, as expected for a first order. With symmetry **off** OH and O2 differ much more, whatever the residual: these solutions are not axial, and nothing fixes their direction about the axis. The test finds the turn from one direction to the other from the SCF densities alone, not from $D^{(0)}$ or $\Theta$, and applies it to all p functions. What remains is as small as with symmetry:

| Molecule, symmetry off | Turn | $D^{(0)}$ before, after | $\Theta$ before, after |
| --- | ---: | --- | --- |
| OH, binary32–binary64 | -42.1° | 2.3e-4, 1.2e-6 | 6.3e-4, 4.1e-6 |
| OH, binary64–binary128 | -30.4° | 2.1e-4, 9.5e-14 | 5.7e-4, 2.7e-13 |
| O2, binary32–binary64 | -9.2° | 1.8e-3, 1.5e-6 | 3.4e-3, 1.2e-5 |
| O2, binary64–binary128 | 61.3° | 1.1e-2, 5.1e-14 | 2.2e-2, 1.6e-13 |

   This shows that the large differences are a turn; it does not show what decides the direction. A limit for such a comparison needs a fixed direction.

2. *Largest element between inequivalent species*, as a multiple of $e\operatorname{cond}_{\mathrm r}$, largest value of the types and cores; $\operatorname{cond}_{\mathrm r}$ is 4 to 11 here:

| | Water | Methane | OH | O2 | NH2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| $D^{(0)}$ | 0.010 | 0.005 | 4e-5 | 0.006 | 0.35 |
| $\Theta$ with an orbital row | 0.055 | 0.045 | 0.004 | 0.053 | 0.023 |

   NH2 is the only case with an occupied–virtual block. No nearly dependent basis is among them; that is left for part D, where the limit is set.

3. *Factor 64.* The largest share of a budget with this factor and $L/\gamma$ is 2.4e-3. The factor is far from tight. It stays as planned.

**Tests.** All are new unless said otherwise.

| CTest | Content |
| --- | --- |
| [`mp2-densities-fixture`](../../modules/posthf/tests/test_densities.cpp), also with 256 and 512 bits | The fixture by hand-made references and, where the frozen numbers of the spins agree and the determinant is stationary, through the builder with turned ROHF classes and the SCF record destroyed before; returned amplitudes and singles one by one, active and padded; other orbitals; other forms; the reported values against own sums; the planned limit and a wide one with equal bits of matrices and kept blocks. The test takes the models from the file, whatever their number and order |
| `mp2-densities-limits`, the same | Planner by hand and beyond the range; levels and integrals scaled to both ends of the range, with equal bits at the upper one; numbers that are not finite in an integral, $f_{ia}$, amplitude, denominator, one block of $D^{(0)}$ alone, $\Theta$ and each reported value alone; lost products accepted; compensated sums with terms of a quarter of the last digit; the order of two faults; reported values where planted faults set them apart: integrals with $(pq\vert rs)\ne(qp\vert rs)$ and a coupling in $f$; shapes. Every model is used that has what the test needs, at least one for each reference |
| [`mp2-density-memory`](../../modules/posthf/tests/test_density_memory.cpp) | Counting allocator: heap = planned bytes + the matrices, which are counted one by one, + less than 2 KiB and 32 numbers; one byte less is refused before anything is reserved. Ten shapes, three forms, all types |
| [`mp2-densities-*`](../../modules/cc/tests/test_mp2_densities.cpp) for six molecules in each type and, until 2026-12-30, for pairs of types, now [by hand](#part-f-time) | The identities, the two calibrations, $F^{\sigma}$ with the sums of the SCF run |
| `mp2-densities-reference` | [`--check`](#oracle) of the fixture |
| `mp2-energy`, `mp2-rohf-*` (extended) | The calls that go through `Model::run`, `Record::run` and the new test of labelled cores now [also call the builder](../../modules/posthf/tests/builder_check.hpp); the calls with hand-made symmetry data and those for the memory limit call `mp2` alone. A refusal must have the same kind, text and location, a result the same measured values, and the parts of the reference are compared with the SCF record, labels by species, copy and row. As `mp2` runs the same builder, this shows that it is called with the same reference and core; it is no independent test of the checks. New: cores of the spins with symmetry that are different columns; memory limit, then frozen count, before a reference with every fault |

**Runs**, selected by name (`mp2-*`, `posthf-*`, `cc-rohf-mp2-*`, `cc-reference*`, `cc-molecules*`, module boundaries, MP2 samples, scalar rules); no whole suite and no `regression:*`:

| Build | Passed | Longest new test |
| --- | --- | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 52 of 52 | `mp2-densities-o2-types`, 6 s |
| Clang Release, binary32 and binary64 | 52 of 52 | `mp2-densities-reference`, 4 s |
| GCC Debug with sanitizers, all types | 87 of 87 | `mp2-densities-o2-mpfr`, 30 s beside 13 other tests, 19 s alone |
| GCC Release, all types | 87 of 87 | `mp2-densities-reference`, 5 s |

No warning of a compiler, no skipped test. The tests of `posthf` pass with the kernels Haswell, Zen, Sandybridge and Nehalem in both Release builds.

**Time and memory**, GCC Release, one thread, binary64, ethane in cc-pVDZ, $K=58$, two frozen of nine occupied orbitals, 512 MiB as the limit of the energy, [`measure_mp2_densities`](../../modules/cc/tests/measure_mp2_densities.cpp). The computer had a load of about 20 from other work, so that the times are only a rough comparison; ranges of four runs.

| | Energy | Densities | Densities with $t$ | Planned: energy; densities; with $t$ |
| --- | ---: | ---: | ---: | --- |
| RHF | 0.60–0.66 s | 0.08–0.11 s | 0.09–0.12 s | 13.6 MiB; 2.75 MiB; 3.64 MiB |
| UHF | 0.84–0.91 s | 0.20–0.30 s | 0.21–0.27 s | 13.6 MiB; 2.75 MiB; 5.44 MiB |
| ROHF | 0.85–0.91 s | 0.19–0.27 s | 0.18–0.27 s | 13.6 MiB; 2.75 MiB; 5.44 MiB |

- The heap grows by the planned bytes and 0.14 MiB (RHF) or 0.28 MiB of matrices. $K^3+VK^2$ with $V=49$ is 2.75 MiB: the schedule and the plan are those of the design.
- The densities are faster than the energy although they cost more products, because they are matrix products and the quarters of M6 are written sums.

**Mutations.** 129 faults, one at a time in scratch copies, Clang Release, against the final tests; 126 are found. All faults of the [plan](#mutations-a) are found. A test stops at its first failing assertion, so that a run shows that one only: for most faults of the plan it is the comparison of $D^{(0)}$ or $\Theta$ with the fixture. That a second detector of the plan would find the fault too is shown only where another program found it.

| Group | Faults | Found by |
| --- | ---: | --- |
| Table of the plan, every factor, sign and array apart | 38 | Fixture; returned amplitudes; memory; comparison of builder and energy |
| Plan and limits, padded form, kept copies | 11 | Planner by hand, memory, returned amplitudes |
| Denominators, signs, sums over $a,b,j$ and the spins, zeros, symmetry | 16 | Fixture |
| Refusals and range, compensation, order of the spins | 11 | `mp2-densities-limits` |
| Measured values, shapes | 10 | Limits, fixture |
| Builder and energy | 19 | Extended tests of the energy, `cc-rohf-mp2-*`, molecules |
| Added with the review: each reported value wrong, exchanged or not refused; kept blocks between two limits; the core of alpha taken for beta where both numbers agree; labels, densities | 24 | Fixture; `mp2-densities-limits`; tests of the energy |

Not found, and why:

- a spin without active holes left in the maximum of the plan: no number changes, since $V_{\tau}V_{\sigma}K\le K^3$;
- one triangle of $D^{(0)}$ taken for both; the $\alpha\beta$ block kept from the other order of transformation: equal in exact arithmetic, they change rounding only. The design fixes them for reproducible numbers, and no test asserts which digits these are.

Nine more faults passed the first version of the tests: two arrays left out of the plan; no compensation, or one with the wrong sign; a denominator beyond the range; one block of $D^{(0)}$ that alone is not finite, for each block; the reported relation of the occupied orbitals; the frozen count tested after the reference. A shape with larger arrays in step 3, a model with ten orbitals, a second planted fault in $f$ and the order of the first errors were added for them.

<a id="part-a-review"></a>
**Review and corrections** (2026-12-27). The reviewer worked out a closed shell with one pair by hand, read the code against the equations and ran the tests, 22 pairs of program runs and faults of its own. It found no wrong density or energy. Corrected after the judgement:

- *Code:* the traces of $\Theta$ could be returned infinite although every element was finite. Every reported value that is not finite is now refused.
- *Tests:* faults that had passed are found now: the trace of $D^{(0)}$ not reported, the two traces of $\Theta$ or those of the spins exchanged, a second value for a closed shell, a padded kept block that is wrong at one limit only. The tests of the limits had taken the first model that fitted in part and failed with the models of the fixture in reverse order; the fixture passes now in its own, in reverse and in random order. Second holes in descending order are found by the error that they name.
- *Records:* the scope of the comparison of ROHF with UHF, the calls that are compared with the builder, what a mutation run shows, the turn of OH and O2.

*Not shown:* nearly dependent molecules (dropped modes are covered by the fixture), order of the errors beyond the pairs tested, equal bits on another computer. The frozen–active part of $\Theta$ is tested by the fixture, not by an energy difference; that came with [part B](#part-b-results).

<a id="part-b"></a>
## Part B: orbital response (RHF and UHF)

Plan, added on 2026-12-26, reviewed by a second and corrected after a judgement by a third; implemented on 2026-12-27 in two steps, the [solver](linalg.md#solver-results) and the [response](#part-b-results). For the [formulation](../formulation/gradients/orbital-response.md), the [solver](../formulation/linalg/minimum-residuals.md) and their designs ([response](../design/mp2-gradients.md#response), [solver](../design/linear-algebra.md#symmetric-solver)). Part B has no nuclear derivative; what needs one is tested by the verifier here and by the program in part C.

<a id="symbolic-b"></a>
### Mathematical checks of part B

| Program, CTest | Transformations | Result of 2026-12-26 |
| --- | --- | --- |
| [`verify_orbital_response.py`](../../tools/symbolic/verify_orbital_response.py), `symbolic-orbital-response` | `RSP-TR-001` to `RSP-TR-008` | 175 lines pass, 123 `finite` and 52 `control`; about 22 s |
| [`verify_minimum_residuals.py`](../../tools/symbolic/verify_minimum_residuals.py), `symbolic-minimum-residuals` | `MNR-TR-001` to `MNR-TR-006` | 92 lines pass, 77 `finite` and 15 `control`; below 1 s |

Both use exact rational arithmetic and the standard library only, on Python 3.12 and in the environment of the CI. No number of finite precision is used. Each identity is checked for the models named and not in general: `RSP-TR-001` along one random direction and without the orthonormality term, `RSP-TR-006` with orbitals that are turned at random inside the spaces and not made canonical again.

- *Response.* The reference expands orbitals, amplitudes and energies to first order in a parameter of $S$, $h$ and the integrals, over nonorthogonal functions, by one response calculation for this parameter. Nine cases: RHF (2,2) in four orbitals, all active, with one frozen orbital and one dropped mode, and with two dropped modes and equal eigenvalues of $S$ inside the retained and inside the dropped group; UHF (3,2) in five orbitals with no core, equal and unequal cores; (2,1) in four with a frozen orbital of one spin and a dropped mode;
  (2,0) without beta electrons; (2,1) with a fully frozen beta spin. Three further points for closed shell against spin blocks, one of them at a residual; two for the antisymmetric part at a residual; one determinant with an axial symmetry and two operators that break it. That the orbitals stay in the retained space is checked from $SC=CB$, without an eigenvalue in the check.
- *Mutations.* 13 factors, each set to zero, doubled and with the opposite sign, are controls inside the program. Besides, 48 changed copies of the response program and 22 of the solver program, each with one fault. All end with status 1; ten of the solver program stop at an operation that is refused, such as a sum of two different roots, and not at a failed check. Three had passed earlier versions, and a check was added for each: an integral of the axial model that the determinant does not feel; a wrong divisor $s_j+s_{j'}$ in the formula and in the reference together; negative $\beta_k$ in the recorded tridiagonal matrix.
- *Not shown:* larger models, UHF occupied spaces that are not nested, the size of the second-order errors, the bound of [`MNR-EQ-005`](../formulation/linalg/minimum-residuals.md#mnr-eq-005) beyond the first step, everything about rounding. The verifier covers the first two at high precision, **labelled numerical**.

<a id="oracle-b"></a>
### Independent verifier, part B

[`mp2_gradient_response.py`](../../tools/reference/mp2_gradient_response.py), run by `mp2-gradient-oracle.py --part response`, written **before** the C++ code from the formulation, the derivation and this plan. It writes [`response.json`](../../modules/response_gradient/tests/data/response.json); its header documents the format. The program of part A is now the file [`mp2_gradient_densities.py`](../../tools/reference/mp2_gradient_densities.py), and [`mp2-gradient-oracle.py`](../../tools/reference/mp2-gradient-oracle.py) holds the command line: one file for each part. Part B takes from part A numbers, matrices, integrals, the iteration and both ways to $D^{(0)}$ and $\Theta$. The response has two ways of its own:

| Way | Method |
| --- | --- |
| Changes of the functional | The value of [`RSP-EQ-101`](../derivations/gradients/orbital-response.md#rsp-eq-101) is a polynomial of degree four along each change of the coefficients, so that four values give its slope exactly. $D_{mi}$ and $\mathbf y$ from slopes along rotations; $\mathcal X$ from one change of **every** single coefficient, dropped modes included; $\mathbf A$ from second derivatives of the Hartree–Fock energy, in exact models with operators on determinants. $N_A$ and the signs of the eigenvalues by elimination |
| Turned orbitals | The conditions of the derivation for all spin orbitals together, with antisymmetric integrals, in orbitals turned at random inside the frozen, the active and the virtual spaces, where $f$ is not diagonal. $D_{mi}$ from linear equations. $N_A$ and the signs from eigenvectors. 200 digits |

The smallest magnitude of an eigenvalue comes from the second way alone; the first confirms it by counting eigenvalues on both sides of it, at a relative distance of $10^{-30}$.

Both share $h$, the integrals, $S$, orbitals, $D^{(0)}$, $\Theta$, the lists of columns, the function for Fock matrices, elimination, and the definitions [`RSP-EQ-007`](../formulation/gradients/orbital-response.md#rsp-eq-007) and [`RSP-EQ-008`](../formulation/gradients/orbital-response.md#rsp-eq-008).

*Models.* 21 exact ones over nonorthogonal functions, in fractions, and 7 numerical ones with 200 digits, labelled numerical.

- RHF: (2,2); (3,3) with a core that is not the first column, stationary and at a residual; one dropped mode; (1,1) all frozen; indefinite.
- UHF: (3,2) with no core, cores in different columns, unequal cores, at a residual with a core, beta fully frozen; no beta electron; no virtual alpha orbital; no virtual orbital at all; (2,1) all frozen; one dropped mode with a core at a residual; indefinite.
- Two closed shells given as RHF and as UHF, one at a residual. The other has a positive $\mathbf A$ for RHF and one negative eigenvalue for UHF: the instability that RHF does not see.
- Two pairs, RHF and UHF, of inputs with the same $f^{\sigma}$ and different $F^{\sigma}$ over AOs. $f$, $D$, $\Omega$ and all other results are equal, but not $F$, $\mathcal M$ and the scales of the budgets; the change of $\mathcal M$ is $2\sum_{\sigma}\Delta F^{\sigma}C^{\sigma}(n^{\sigma}+D^{\sigma})C^{\sigma T}\ne0$.
- Three small cases of part A have another size here: no beta electron (2,0) in four orbitals for (3,0) in five; RHF (2,2) in four orbitals for five; RHF at a residual (3,3) in five with a core for (2,2) in four without one. The other exact shapes of part A are kept, and all have nonorthogonal functions now. No mutation needs the sizes left out.
- With every electron frozen there are unknowns, and $\mathbf y=\mathbf z=0$; without a virtual orbital there are none.
- Numerical: the five RHF and UHF models of part A, unchanged, and two solutions of the iteration that are no minimum. `scf-uhf-dropped` of part A has a negative eigenvalue too.

*Written:* the inputs, $D^{(0)}$ and $\Theta$ included; $P^{\sigma}$ and $F^{\sigma}$ of one spin; $f_{ia}$; $D_{mi}$, $\mathbf y$, $\mathbf A$, $\mathbf z$; the number of negative eigenvalues, the smallest magnitude of an eigenvalue, $N_A$; $\mathbf A\mathbf v$ for one vector of integers; $D$ over AOs, $\Omega$, $\mathcal M$; $\mathcal X-\mathcal X^{T}$ at a residual; the energies, $E_{\mathrm{rc}}$ without nuclear repulsion; the scales of the [budgets](#budgets-b).

*Who forms the budgets.* The verifier propagates all that follows from the numbers of a model and the rounding unit, in the [order given with the budgets](#scales-b). The C++ test adds what a run gives, $\sigma$ and $\max\lvert\hat z\rvert$. With $x$ and $w$ from the file:

- $\delta z=N_A\bigl[\sigma+e\,(\max x_y+x_A\max\lvert\hat z\rvert)\bigr]$, where $x_y$ is the list `right_hand_side` and $x_A$ the number `matrix_norm` of the scales;
- for each element $e\,x+w\,\delta z$, and $2\sigma$ more for the elements of $\mathcal X-\mathcal X^{T}$ between occupied and virtual orbitals.

The rules are of first order in $\delta z$, so that this split into $x$ and $w$ changes nothing but the rounding to six digits. They are scales for tests, no bounds.
The scales $x$ are in units of $e$: one set for binary32 and one, formed with $e=2^{-52}$, for binary64 and all wider types. With $e=2^{-511}$ they are smaller by less than $3\cdot10^{-9}$ of themselves, and all six digits are the same in every model. What is below $10^{-30}$ is written as `0`.

The scale `residual`, for $s_z$ against $\sigma$, belongs to the $\mathbf z$ of the fixture. It is used for a run that starts at zero and ends with success at a threshold not above the default. For any other $\hat{\mathbf z}$, after the iteration limit or with a component added by the test, the test forms the scale at $\hat{\mathbf z}$ by the [same rule](#scales-b).

For molecules the test needs the same rules at the data of the run and has its own code for them.

*Checks of the program.*

- Both ways agree to 180 digits in every number of every model.
- $\mathbf A=\mathbf A^{T}$, $\mathbf A\mathbf z=\mathbf y$, [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111) for every element, the table of blocks of $\Omega$ at stationary determinants; $\mathcal M$ along every dropped mode. Exact in exact models.
- Levels and modes are equal to $10^{-180}$ or differ by at least $10^{-6}$, and the sizes of the groups of equal orbital levels are given for each model. No limit in between decides anything.
- The repetition with 240 digits, by the rules of [part A](#fixture-precision). It compares the results that both runs form and not the scales, $\mathbf A\mathbf v$ or $f_{ia}$, which follow from compared numbers.
- *Scales, second derivation.* Every scale as it is written is compared with a derivation of its own, in the generation and in `--check`; whether there are scales is decided from the numbers of electrons, frozen orbitals and orbitals. It uses whole matrices, for which the rules of a product add up to $\lvert A\rvert\delta B+\delta A\lvert B\rvert+64Ke\lvert A\rvert\lvert B\rvert$, the two-electron part as a product with a matrix of $K^{2}$ rows, and for $D^{(0)}$ and $\Theta$ the list of the unique doubles $I<J$, $A<B$ of all spin orbitals. A constructed case tests the limit $\tfrac12\lvert b\rvert$ of a divisor. The start is compared with the scales of part A too.
  The comparison is an approximate one, since this derivation works in binary64: it allows $6\cdot10^{-6}$ of the scale, $10^{-9}$ of the largest one in the list and $10^{-30}$. An error of one unit in the last written digit can pass it. The strict test of the digits is the one of `--check` below. Both derivations share the model, the pairs $m,i$, the matrix products and the reading of the plan.
- *Scales against a calculation.* The formulas in the order of the design with 24 and with 53 bits, inputs converted with this precision, stay inside the budgets: all results, $\mathbf A$, $\mathbf A\mathbf v$, and the reported residual against $\sigma$ from the same rounded inputs. They use less than $10^{-3}$ of them. This does not show that the scales are tight. The factors $w$ are compared with the change of the results for a changed $\mathbf z$.

`--check FILE --part response` builds the inputs again, repeats part A's general way and the way with turned orbitals from the numbers of the file to 180 digits, evaluates all relations, and requires the same text of every scale that it forms again, and the same JSON type and shape of every member. `--compare` generates everything and compares the bytes.

*Energy differences.* `--part response --differences`, no fixture. With 40 digits: [`RSP-EQ-009`](../formulation/gradients/orbital-response.md#rsp-eq-009) with [`RSP-EQ-008`](../formulation/gradients/orbital-response.md#rsp-eq-008) against differences of energies for the seven numerical models, two random directions of $S$, $h$ and the integrals each, step $10^{-8}$, orbitals optimized again at each point. Required $10^{-26}$ hartree, found at most $1.7\cdot10^{-27}$. With 200 digits the same option turns the orbitals by $2^{-60}$, $2^{-61}$, $2^{-62}$: the errors of $E_{\mathrm{raw}}$ and $E_{\mathrm{rc}}$ fall in the ratios 2 and 4.

*Results of 2026-12-27.* 28 models, 854,719 bytes; equal bytes with one and with seven processes and on two systems (Python 3.12 with mpmath 1.2.1, Python 3.14 with mpmath 1.3.0). The generation takes about 150 s of processor time, the check 12 s with one process and 4 s with four, the energy differences 19 s with seven. The repetition uses at most $1.2\cdot10^{-46}$ of what is allowed for quantities with a budget and $1.1\cdot10^{-42}$ for the others.
The reviewer computed all 21 exact models with a third program in fractions, from canonical spin blocks and matrices over functions: every value is equal. In a second review the same agent computed the scales of all 28 models from the numbers of the fixture, in fractions and without code of the verifier: all 10,220 numbers are the same after rounding to six digits. After the texts of the [budgets](#scales-b) were completed, their author wrote a short program from these texts, without code of the verifier; it gives the same 10,220 numbers.

*Width of the budgets*, with $\sigma=0$: the largest element over the models is $1.7\cdot10^4$ hartree for $\Omega$ in binary32, $3.1\cdot10^{-5}$ in binary64, $2.7\cdot10^{-23}$ in binary128, $2.4\cdot10^{-66}$ with 256 and $2.1\cdot10^{-143}$ with 512 bits. In binary32 most of these comparisons can find only gross faults; the wider types carry the evidence.

*Faults.* The 74 copies of the author with one fault each are all found: 65 by the generation, 6 by `--check`, 3 by the energy differences. Of 45 new ones, most of them in the scales, 43 are found by the generation. The other two change no byte: the lower limit 1 of $L$, which no model needs, and the rounding unit $2^{-53}$ for $2^{-52}$, which gives the same six digits. Four faults of the first set (no rounding term, exact coefficients, a divisor error four times too large, a level without one factor $L$) had been found only by comparison with the correct program, and one, a fixed point with fewer bits than the working precision, by `--compare` alone.
Of a file, 19 records with a wrong form, sign, type or number and 632 scales changed by one in the sixth digit are all refused.
The second review found two ways past the controls: `false` or `1.0` for the number of negative eigenvalues, and a program that leaves out the scales of a model and then checks its own file. Both are closed. Of 13 further faults of this kind 12 are found by the generation; the last one changes no byte.
In 9 models each kind of member was then replaced in turn by another JSON type, another spelling of the same number, a shorter or a longer list: 7,298 records, all refused, and 2,193 of 7 models of part A. The first run had shown two more members whose **shape** was not tested, the empty rows of $f_{ia}$ without a virtual orbital and the eigenvectors of $S$, these in part A too. Shapes are compared now.
The term $\operatorname{cond}_{\mathrm r}$ of $\theta_0$ is not tested: in every model it is far below $64K$.

*Not visible to it:* a common error in the definitions, such as the convention for $\Omega$ at a residual; a common reading of the budgets, for example of the start or of the order of the products; an error in what both derivations of the scales share; larger models; complex orbitals; a singular $\mathbf A$, for which elimination gives no unique solution.

<a id="budgets-b"></a>
### Budgets of part B

Symbols of [part A](#budgets-a). $s_z$ is the recomputed residual that the run reports, $\hat{\mathbf z}$ the solution that it returns. *Propagation*, carried out by the verifier with the numbers of the fixture: a quantity given with the error $\delta$ passes it on by

- $\delta(ab)=\lvert a\rvert\delta b+\lvert b\rvert\delta a+64Ke\lvert a\rvert\lvert b\rvert$ and $\delta(a+b)=\delta a+\delta b$;
- $\delta(a/b)=(\delta a+\lvert a/b\rvert\,\delta b)/(\lvert b\rvert-\delta b)+64Ke\lvert a/b\rvert$. A case with $\delta b\ge\tfrac12\lvert b\rvert$ is not used in that type.

It starts with the budgets of part A for $D^{(0)}$ and $\Theta$, taken in the orbitals of the fixture and **before** they are carried to AOs, with $64Ke(L/\gamma)L$ for elements of $f$ and levels and $64KeM$ for integrals. The coefficients are inputs, rounded once: $\delta C=e\lvert C\rvert$. $P$, $F$ over AOs and all transformations follow by the rules.
If no gap enters $\gamma$, no spin has both an occupied and a virtual orbital, all correlation quantities must be exactly zero, and $\Omega$ is compared by the row "no correlation part". Without unknowns $\mathbf z$ is empty, with zero steps. These are scales for tests, no certified bounds.

<a id="scales-b"></a>
*Order of the propagation.* The rules take absolute values of intermediate results, so that the order of the products belongs to the budget. The [verifier](#oracle-b) and a test that forms the scales itself, as on molecules, use this order.

*Reading of the rules.*

- For a product of matrices they give, element by element, $\delta(AB)=\lvert A\rvert\,\delta B+\delta A\,\lvert B\rvert+64Ke\,\lvert A\rvert\lvert B\rvert$. Products are formed from left to right, $(AB)C$. Errors add up in sums and differences, also where the values cancel.
- A plain factor 2, $\tfrac12$ or $\tfrac14$ of a formula multiplies the error and is no rounded number. A factor $n$ selects the occupied columns and is no product.
- $G^{\sigma}[D]$ of [`RSP-EQ-001`](../formulation/gradients/orbital-response.md#rsp-eq-001): first $T=\sum_{\tau}D^{\tau}$, then one sum of products $(\mu\nu\vert\lambda\kappa)T_{\lambda\kappa}$ and one of $(\mu\lambda\vert\nu\kappa)D^{\sigma}_{\lambda\kappa}$, each over all ordered pairs $\lambda\kappa$. For orbitals $g^{\sigma}[D]=\bigl(C^{\sigma T}G^{\sigma}[\,(C^{\tau}D^{\tau})C^{\tau T}]\bigr)C^{\sigma}$.
- For RHF everything is calculated for one spin: $D^{(0)}$, $\Theta$ and $\mathbf z$ of the file, sums over the spins, are halved without rounding, and both spins are equal in $T$. The results that are sums over the spins are doubled at the end with their errors.

*Data and their errors.* $L$ is the largest of 1 and all $\lvert\epsilon^{\sigma}_p\rvert$ of both spins, $M$ the largest of $L$ and the $\lvert(\mu\nu\vert\lambda\kappa)\rvert$, without $h$; $\operatorname{cond}_{\mathrm r}$ is the largest retained eigenvalue of $S$ divided by the smallest one; $\gamma$ is the smallest of all $\epsilon_a-\epsilon_i$, $i$ frozen or active, and all $\epsilon_i-\epsilon_m$, over both spins. Let $\delta\epsilon=64Ke(L/\gamma)L$.

| Quantity | Error |
| --- | --- |
| $C$ | $e\lvert C\rvert$ |
| $h$, two-electron integrals | $64KeM$ for each element |
| $\epsilon_p$, $f_{ia}$, both taken from the fixture and not formed from $F$ | $\delta\epsilon$ |
| $D^{(0)\sigma}$, $\Theta^{\sigma}$ with an AO row | $64Ke(L/\gamma)A_D$, $64Ke(L/\gamma)A_{\Theta}$ |
| $\mathbf z$ | None for $x$; for $w$ see below |
| $\mathbf v$, unit vectors included | None. The rounding term of a product with such an element, also with 1, is counted |

$A_D$ and $A_{\Theta}$ are those of [part A](#budgets-a). Written out, with $x_{ij}^{ab}=(ia\vert jb)-\delta_{\sigma\tau}(ib\vert ja)$ for $i,a$ of spin $\sigma$ and $j,b$ of spin $\tau$, all active, $\Delta=\epsilon_i+\epsilon_j-\epsilon_a-\epsilon_b$, $b_0$ and $b$ of part A, and both equal to zero for $\sigma=\tau$ with $i=j$ or $a=b$:

$$
\begin{aligned}
A^{\sigma}_{D,ij}&=\sum_{\tau}w_{\sigma\tau}\sum_{kab}\bigl(b_{0,ik}^{ab}b_{jk}^{ab}+b_{ik}^{ab}b_{0,jk}^{ab}\bigr),&
A^{\sigma}_{D,ab}&=\sum_{\tau}w_{\sigma\tau}\sum_{ijc}\bigl(b_{0,ij}^{ac}b_{ij}^{bc}+b_{ij}^{ac}b_{0,ij}^{bc}\bigr),\\
A^{\sigma}_{\Theta,\mu i}&=2\sum_{\tau}\sum_{jab}\bigl[b_{0,ij}^{ab}(\lvert(\mu a\vert jb)\rvert+\theta_0)+b_{ij}^{ab}M\bigr],&
A^{\sigma}_{\Theta,\mu a}&=2\sum_{\tau}\sum_{ijb}\bigl[b_{0,ij}^{ab}(\lvert(\mu i\vert jb)\rvert+\theta_0)+b_{ij}^{ab}M\bigr],
\end{aligned}
$$

with $w_{\sigma\sigma}=\tfrac12$ and $w_{\sigma\tau}=1$ for $\sigma\ne\tau$. All other elements are zero. For RHF these are the scales of one spin, with both $\tau$ in the sums.

*Steps.*

1. $P=C_{\mathrm{occ}}C_{\mathrm{occ}}^{T}$ with the occupied columns, then $F=h+G[P]$.
2. $B=C^{T}\Theta$; $D_{mi}=D_{im}=B_{mi}/b$ with $b=2(\epsilon_i-\epsilon_m)$ and $\delta b=\delta\epsilon$. $D'$ is $D^{(0)}$ with these elements.
3. $y_{ai}=\tfrac12(B_{ia}-B_{ai})-g[D']_{ai}$, the element with the virtual row.
4. $(\mathbf A\mathbf v)_{ai}=(\epsilon_a-\epsilon_i)v_{ai}+g[V]_{ai}$, $V_{ai}=V_{ia}=v_{ai}$. The difference of the levels has the error $2\,\delta\epsilon$. For RHF $\mathbf v$ is **not** halved: the same $V$ stands for each spin, and the result is not doubled.
   Let $\beta_{rc}$ be the error of element $r$ of this product for the unit vector $c$. Then $\lVert\delta\mathbf A\rVert_{\infty}=\max_r\sum_c\beta_{rc}$. Because the rounding with the element 1 is counted, $\delta(\mathbf A\mathbf v)_r\le\sum_c\beta_{rc}\lvert v_c\rvert$ for every $\mathbf v$.
5. $D$ is $D'$ with $D_{ai}=D_{ia}=z_{ai}$; over AOs $(CD)C^{T}$, and $G[D]$ from this matrix.
6. $R=FC$, $\mathcal X_{\mathrm c}=\Theta+2RD+2(G[D]C)n$ with its AO row.
7. $W=C^{T}\mathcal X_{\mathrm c}$; the correlation part of $\Omega$ is $\sum_{\sigma}\bigl(C\,\tfrac14(W+W^{T})\bigr)C^{T}$, and $\sum_{\sigma}(PF)P$ is added for $\Omega$.
8. The correlation part of $\mathcal M$ is $\sum_{\sigma}\mathcal X_{\mathrm c}C^{T}$, and $2\sum_{\sigma}FP$ is added for $\mathcal M$.
9. $\mathcal X=\mathcal X_{\mathrm c}+2Rn$ first, then $Y=C^{T}\mathcal X$ and $Y-Y^{T}$.
10. $E_{\mathrm{rc}}-E_{\mathrm{raw}}=2\sum zf$, each product with the error $\lvert z\rvert\,\delta\epsilon+\lvert f\rvert\,\delta z+64Ke\lvert z\rvert\lvert f\rvert$. For RHF $\mathbf z$ is the sum over the spins here, and nothing is doubled.

*Residual,* $s_z$ against $\sigma$: step 4 for $\mathbf v=\hat{\mathbf z}$ with $C$, levels, integrals, $\mathbf y$ and $\hat{\mathbf z}$ all without error, so that the rounding terms of the products are left; the subtraction adds none. The largest element counts. $\sigma$ is formed from the same rounded data, so that their errors do not enter.

*Factors $w$ of $\delta z$:* steps 5 to 10 with $e=0$, no error of any other quantity, and the error 1 of every $z_{ai}$, for RHF $\tfrac12$ in the matrix of one spin. For $\mathcal X-\mathcal X^{T}$ see its row.

*Without a correlation part:* $64K\sum_{\sigma}(\lvert P\rvert\lvert F\rvert)\lvert P\rvert$ in units of $e$.

The file has the values $x=\delta/e$ for $e=2^{-23}$ and $e=2^{-52}$, of a symmetric matrix those with $p\ge q$, since the order of the products makes the two triangles differ. A set is missing if $b$ is not usable in that type, and all three if no spin has a gap.
| Comparison | Budget | Kind and reason |
| --- | --- | --- |
| $D_{mi}$, $\mathbf y$ | Propagated through [`RSP-EQ-003`](../formulation/gradients/orbital-response.md#rsp-eq-003), [`RSP-EQ-004`](../formulation/gradients/orbital-response.md#rsp-eq-004); for $b=2(\epsilon_i-\epsilon_m)$ the direct empirical scale $\delta b=64Ke(L/\gamma)L$ is used **instead of** propagating the scales of the two levels | Rounding |
| Product $\mathbf A\mathbf v$ against the explicit matrix, random $\mathbf v$ | Propagated | Rounding |
| $\mathbf z$ against elimination, regular $\mathbf A$ | $\delta z=N_A\,(\sigma+\max\delta y+\lVert\delta\mathbf A\rVert_{\infty}\max\lvert\hat z\rvert)$ | $\sigma=\max\lvert\mathbf y-\mathbf A\hat{\mathbf z}\rvert$ with the $\mathbf y$, orbitals and integrals of the run, evaluated by the test with guard digits. Exact inequality for errors $\delta y$, $\delta\mathbf A$ of the data. It does not hold with the rounded $s_z$, nor with the exact $z$ in the last term |
| $s_z$ against $\sigma$ | Propagated, for the product and the subtraction | Rounding |
| $D$, $\Omega$, $\mathcal M$, $E_{\mathrm{rc}}-E_{\mathrm{raw}}$ in AOs | Propagated from $\delta z$ | Rounding and residual |
| $\mathcal X-\mathcal X^{T}$ on the models, for each spin or, for RHF, in the sum: against zero for a stationary determinant, against its exact value for another one | Propagated; virtual–occupied pairs plus $2\sigma$. "Propagated" means here a rule of first order and no bound: $\mathbf z$ is held fixed, while the errors of $D_{mi}$ and of all data are carried on. At a residual the change of $\mathbf z$ counts besides through $2[f-\epsilon,\delta D]$ of [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111): $2\sum_a(\lvert f_{ia}\rvert+\lvert f_{ja}\rvert)\,\delta z$ for two occupied orbitals $i,j$, and the same with the spaces exchanged for two virtual ones. These are the factors $w$, for one spin and for the RHF sum alike. Between the spaces $w$ is zero, and the change of $\mathbf z$ adds $2\sigma$. | [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111). The factor 2 holds for one spin and for the closed-shell equation, which is the sum |
| The same on molecules: against $2[f-\epsilon,n+D]$ with the numbers of the run | Propagated at the run's data with the tested multiplier held fixed, plus $2\sigma$ on virtual–occupied pairs. No $N_A$ and no budget for an error of the solution is used here | The SCF residual is part of the value, not of the budget |
| RHF against UHF on one closed shell, stationary and at a residual: $D$ over AOs summed over the spins, $\Omega$, $\mathcal M$, $E_{\mathrm{rc}}-E_{\mathrm{raw}}$ | For each quantity the sum of its two budgets in the row "in AOs" | |
| No correlation part, any residual: $\Omega$ against that of `hf_gradient` | $64Ke\sum_{\sigma}\lvert P^{\sigma}\rvert\lvert F^{\sigma}\rvert\lvert P^{\sigma}\rvert$, element by element | Rounding; the convention gives equality in exact arithmetic |
| Order of the energies: closed-shell and UHF model, MPFR(256), orbitals turned by $\exp(-\theta\kappa)$, $\theta=2^{-60},2^{-61},2^{-62}$, densities and canonical orbitals formed again | For each halving: $E_{\mathrm{raw}}-E$ in the ratio $2\pm0.01$, $E_{\mathrm{rc}}-E$ in the ratio $4\pm0.01$ | [`RSP-EQ-109`](../derivations/gradients/orbital-response.md#rsp-eq-109). $\kappa$ is chosen before, on nonzero coefficients of both. Such residuals are refused by the checks of the reference; the test builds the reference by hand |

<a id="solver-tests"></a>
### Tests of the solver

Implemented on 2026-12-27; [results](linalg.md#solver-results). One budget, that of the steps, is missed by [late steps](linalg.md#solver-late-steps) of two systems in the types wider than binary32; the owner accepted the exception for them on 2026-12-27. A Ritz value that is not finite is tested at the second step only, at the limit and before it: after one step it is $\alpha_1$, which is tested before.

- *Steps.* Rational systems of the exact program in four types: every $z_k$ against the exact least-squares solution, for well-conditioned **regular** systems within $64nke\,\operatorname{cond}(A)\operatorname{cond}(M)\max|z_k|$; if the exact $z_k$ is zero, with the largest element of the solution in place of $\max|z_k|$. The function returns its last vector only: $z_k$ is obtained by a run with `max_iterations` $=k$ and a positive threshold that is not reached **before** step $k$. It starts at zero; the exact case with a start $z_0$ is run for $y-Az_0$ and compared with $z_k-z_0$. For singular systems the condition number is infinite: there the residual is tested, and the least $M$-norm in the exact program alone. Orders up to 60 with prescribed spectra, positive, indefinite, singular and solvable.
- *Table.* A list of the 8 combinations of rows 1 to 3 written out by hand, with row 0 in front of each; then runs that produce each collision by a product with a planted error: closed space at the limit; success at the last step; $s$ exactly one half of the value before, just above it, exactly the threshold; an estimate that is too good and is corrected by the recomputed residual; a restart after a wrong product. The number of products equals steps plus residual checks, with a step that is left out counted.
- *Ends.* No unknowns; $y=0$; $n=1$; $A=0$; not solvable; `max_iterations` 1.
- *Range.* $y$ or $A$ scaled towards both ends of the range of each type, $10^{\pm30}$ in binary32 and $10^{\pm200}$ in binary64, the threshold scaled with $y$, since zero steps would otherwise be the correct result for a small $y$: the scaled solution and no overflow. A NaN or an infinity in $y$, a product, $M^{-1}$, a recomputed residual and a Ritz value, each at the first step and at the limit; an overflow in a rotation. $M$ not positive, with a vector that is visited and shows it. Options that are not finite or out of range; an exception thrown by the caller's function.
- *Observations.* $\operatorname{diag}(1,-1)$ with $(1,1)$ and with $(1,0)$: seen and not seen. The first Ritz value zero of a regular matrix alone sets no flag. $\operatorname{diag}(1,h)$ with $h$ far below the resolution, $y=(1,1)$ and $y=(1,0)$: `near_singular` seen and not seen. The matrix of order three of the design with $h=2^{-11}$ and $h=2^{-3}$, two steps: $\beta_3$ and $\theta$ are the same, only $\beta_3|u_2|$ decides. The binary32 example of the [design](../design/linear-algebra.md#solver-observations) with both signs. Flags kept over a new cycle. The resolution changes neither steps nor outcome.

### Tests of the response

- *Fixture* in four types and MPFR with 512 bits: the 28 models of the [verifier](#oracle-b), dropped modes, unequal and empty spins, all electrons frozen. Unequal **numbers** of frozen orbitals come from hand-made views only, since the energy has one count; different frozen columns of equal number are a case of their own. A case of part A whose frozen levels are not the lowest of their spin is refused here. ROHF is a test of the refusal.
- *No correlation at a residual.* `rhf-residual` and `uhf-dropped` with $D^{(0)}=0$ and $\Theta=0$: $\Omega$ against that of `hf_gradient`, budget of the row "no correlation part" (`reference` of the fixture); $D$ and $\mathbf z$ exactly zero.
- *Interface.* The two inputs that differ only in $F$ over AOs give equal $D$, $\Omega$ and different $\mathcal M$. A threshold of the SCF below its default reaches the resolution. A cut with $\epsilon_i-\epsilon_m$ between half the gate and the gate is refused. RHF data with the method `uhf` and the reverse are refused.
- *Finite results.* Finite factors whose sum overflows, in the energy correction, $\mathcal M$ and $D$ over AOs.
- *Molecules:* water and distorted ammonia (RHF, with core), OH and O2 (UHF), NH2 (UHF). Dense $\mathbf A$ from explicit integrals, its eigenvalues and the solution by elimination in binary128 against the program in binary32 and binary64: a numerical cross-check. For the wider types the fixture is the reference.
- *Singular case.* OH with one hole in a $\pi$ level: null vector found from the dense matrix, $|\mathbf l^{T}\mathbf y|$ of the size of rounding, solution accepted. Elimination is no reference here, since the solution is not unique. $\mathbf z$ and $\mathbf z+\mathbf l$ have different densities and both fulfil the row for molecules above, with $2\max\lvert\mathbf A\mathbf l\rvert$ added for the second.
  For any vector $\lvert\mathbf l^{T}\mathbf y\rvert\le\lVert\mathbf l\rVert_1\sigma+\lVert\mathbf A\mathbf l\rVert_1\max\lvert\hat z\rvert$. After a component along $\mathbf l$ has been added, $p=\lvert\mathbf l^{T}\mathbf y\rvert$ is measured with guard digits (target $4\lVert\mathbf l\rVert_1\tau_{\mathrm R}$) and the outcome recorded. If the run succeeds, the inequality is checked with its true residual $\sigma$, not with $s_z$. Only if $p\ge4\lVert\mathbf l\rVert_1\tau_{\mathrm R}$ and $\sigma\le2\tau_{\mathrm R}$ does it require $\lVert\mathbf A\mathbf l\rVert_1\max\lvert\hat z\rvert\ge2\lVert\mathbf l\rVert_1\tau_{\mathrm R}$; for an exact null vector these two premises cannot both hold.
  Flags on OH, and outcomes for smaller components, are recorded for the calibration and are no condition. No test demands that an unvisited direction is found or that a special solution is returned.
- *Indefinite case.* A stretched closed shell with RHF beyond the point where another RHF solution branches off, or a model with prescribed spectrum if none is found: accepted with a warning when the direction is seen.
- *Symmetry on and off:* same $D$ and $\Omega$ over AOs, measured; the wrong form $C^{T}\Omega C$ as mutation.
- *Errors* in the order of the [design](../design/mp2-gradients.md#response-outcomes), texts of both warnings, both at once.
- *Unchanged:* all programs that link `scf` or `linalg`, as in part A.

<a id="calibration-b"></a>
**Open calibrations of part B** ([made](#part-b-calibration) on 2026-12-27; the values are final by [owner decision](../design/mp2-gradients.md#response-settings) of the same day), on the molecules above and the regression molecules of M5 and M6, measured for each run and summarized below: (1) $m_0$: number of steps for 0.01, 0.03, 0.1, 0.3, 1 hartree; (2) default of `mp2_response`: residual reached in each type; it is raised only if a correct run cannot reach it, for all types by one formula; (3) resolution $\tau_{\mathrm S}/m_0$: the flags on molecules with a known null vector and with a known small negative eigenvalue; (4) the limit of the steps, planned with 100, together with (2): for each molecule and type also with thresholds below the default, as a user may ask for, the recomputed residual at several limits for the same data, since [a cycle that goes on below the reach of the type can lose the solution](linalg.md#solver-out-of-reach). The residual of a failed run is recorded as that of the last cycle, not as the smallest one; (5) the size of the
elements between inequivalent species. The constants $c_{\mathrm S},c_{\mathrm R}$ of the [noise](../design/mp2-gradients.md#gradient-noise) need derivatives and are calibrated in part C. Until a value is calibrated it is provisional, and no result is accepted **because** of it.

*Stress case, reported apart:* H2 with UHF at distances just above the point where its solution leaves the RHF one. Errors of $\mathbf z$ and of the energies against the smallest eigenvalue of $\mathbf A$. No limit is stated and no constant is fitted to it.

<a id="mutations-b"></a>
### Mutations of the code

| Fault | Found by |
| --- | --- |
| Active in place of all occupied orbitals in the response; $\Theta_{ia}$ of frozen $i$ dropped | Fixture with a core |
| $D_{mi}$ missing, with the factor 2 missing, or missing in $D'$ of $\mathbf y$ | Fixture; asymmetry of $\mathcal X$ |
| Sign of $\Theta_{ai}$ or of $G[D']$ in $\mathbf y$; factor 2 of $\bar G$ in the closed shell | Fixture |
| Exchange of the other spin; Coulomb term of one spin only | Fixture with UHF |
| Only occupied columns in $\mathcal M$; $\mathcal X$ projected on the retained space | Fixture with a dropped mode |
| $\tfrac14(\mathcal X+\mathcal X^{T})$ or the block table in place of [`RSP-EQ-007`](../formulation/gradients/orbital-response.md#rsp-eq-007) | Determinant with a residual |
| Correction with half its size, or with $D^{(0)}$ | Order test |
| $\mathcal M$ from $f^{\sigma}$ in place of $F^{\sigma}$ over AOs; gate compared with $2(\epsilon_i-\epsilon_m)$; default in place of the applied limit $\tau_{\mathrm S}$ | Interface tests |
| $\theta$ or $\beta_{k+1}$ alone in the second flag; exception of `symmetric_eigen` passed on; step left out not counted | Solver tests |
| Estimated residual accepted; $\beta_1$ in the cut; plain squares in the norms; $\bar\gamma_k$ not tested at the end | Solver tests |
| Rows 1 and 2, or 2 and 3, of the table exchanged; equality at one half refused; flags of the last cycle only | Solver tests |
| Resolution used in the cut or in the acceptance | Solver tests |
| Preconditioner that changes between steps | Steps against least squares |
| Warning left out, or given for unrelaxed densities | Text tests |

*What the budgets can see*, from the change that a fault makes in exact arithmetic, divided by the budget with $\sigma=0$; the largest element over the models. No run of a changed program.

| Fault | Model | binary32 | binary64 |
| --- | --- | ---: | ---: |
| $\tfrac14(\mathcal X+\mathcal X^{T})$ for $\Omega$ | `uhf-dropped` | 0.14 | 7.6e7 |
| Block table for $\Omega$ | `uhf-dropped` | 0.013 | 7.0e6 |
| Correction with half its size | `uhf-dropped` | 0.94 | 5.0e8 |
| Correction with $D^{(0)}$, that is zero | `uhf-dropped` | 1.9 | 1.0e9 |
| $D_{mi}$ missing in $D'$ of $\mathbf y$ alone | `uhf-dropped` | 6.9 | 3.7e9 |
| Only occupied columns in $\mathcal M$ | `scf-rhf-dropped` | 23 | 1.2e10 |
| The same in the correlation part of $\mathcal M$ | `scf-rhf-dropped` | 29 | 1.6e10 |
| $\mathcal X$ projected on the retained space: $(1-Q)\mathcal M$ is lost | `scf-rhf-dropped` | 133 | 7.2e10 |
| $f^{\sigma}$ in place of $F^{\sigma}$ in $\mathcal M$: $2(1-Q)\sum_{\sigma}F^{\sigma}C^{\sigma}(n^{\sigma}+D^{\sigma})C^{\sigma T}$ is lost | `scf-rhf-dropped` | 134 | 7.2e10 |

$Q=SCC^{T}$. For $\mathcal M$ only models with a dropped mode are looked at, since the program returns it for them alone.
The first three are **invisible in binary32**, also in the correlation part of $\Omega$ alone; binary64 and wider types find them, and the order test finds a wrong correction. The faults of the table above that are **not** listed here and change a result of the fixture exceed a budget in binary32 at some model, by a factor of at least 10 in the reviewer's evaluation. A fault in one branch only, RHF or UHF, needs a model of that branch. $D_{mi}$ vanishes by symmetry in `scf-rhf-degenerate` and shows nothing there.
| Item before the code of part B | State |
| --- | --- |
| Notation, references | [Symbols](../formulation/notation.md#m10-response-notation), [bibliography](../references/bibliography.md#m10-gradient-references) |
| Notes, derivation, formulation, IDs | [Notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-comparison); [response](../derivations/gradients/orbital-response.md), [solver](../derivations/linalg/minimum-residuals.md); [registry](../provenance/equation-id-registry.tsv) |
| Assumptions | [RSP-AS-001 to 004](../derivations/gradients/orbital-response.md#assumptions), [MNR-AS-001, 002](../derivations/linalg/minimum-residuals.md) |
| Verification strategy, independent oracle | This part; the [verifier](#oracle-b) with its fixture, 2026-12-27, reviewed and judged by AI agents |
| Review of the documents | By an AI agent, 2026-12-26; findings judged and entered by another. No human review |
| Acceptance by the owner | 2026-12-30 |

Part B is accepted when every row is met or its failure is explained and decided, the calibrations are recorded, and the outputs of all programs are unchanged. It does not need the ROHF response.

<a id="part-b-results"></a>
### Part B, step 2: results (2026-12-27)

The [response](../design/mp2-gradients.md#response) of RHF and UHF is implemented as designed; the points that the design had left open are entered there. The results of step 1, the solver, are [apart](linalg.md#solver-results). Written by an AI agent, reviewed by a second and [corrected](#part-b-review) after a judgement by a third. **Every budget of the table above is met in every type.** At this step no program used the module, so that no page of the manual changes. The host is an AMD processor, shared with other work.

**Outputs.** All programs that link `scf` against those of `60ff224`, both GCC Release with all types: `mahoqc-scf`, `-scf-gradient`, `-optimize`, `-frequencies`, `-mp2`, `-ci`, `-cc` and `-symmetry`, 290 runs over every input of `regressions/` and `samples/`, each in its own type and in every type with a stored reference or expected error, with the restart and the replay of the restart sample. **No difference** in the JSON text, 700 binary files, other files, exit status and standard error. Left out are revision, version, start and wall time. 49 runs end with the error that the case expects.
The library of `linalg` did not change. `scf` has one new function; the existing ones keep their text, except that the test of the shape of the integrals is now a function that both call.

<a id="part-b-shares"></a>
**Budgets.** Largest share of the budget in each type, over both sums of the Fock build, the kernels Haswell, Zen, Sandybridge, Nehalem and Prescott and both compilers; 1 would be the limit.

| Comparison | binary32 | binary64 | binary128 | 256 bits | 512 bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| $D_{mi}$ | 1.5e-5 | 1.9e-5 | 1.5e-5 | 5.6e-5 | 1.9e-5 |
| $\mathbf y$ | 1.6e-5 | 2.1e-5 | 2.1e-5 | 2.1e-5 | 1.1e-5 |
| $\mathbf A\mathbf v$, unit vectors included | 3.6e-4 | 2.1e-4 | 2.7e-4 | 2.7e-4 | 3.0e-4 |
| $s_z$ against $\sigma$ | 2.9e-4 | 4.3e-4 | 4.1e-4 | 1.4e-4 | 3.6e-4 |
| the same, stopped | 2.9e-4 | 4.3e-4 | 4.1e-4 | 1.9e-4 | 3.6e-4 |
| $\mathbf z$ | 8.1e-3 | 5.1e-4 | 3.0e-4 | 3.0e-4 | 5.6e-4 |
| $D$ over functions | 4.2e-3 | 2.9e-4 | 1.7e-4 | 1.7e-4 | 3.2e-4 |
| $\Omega$; its correlation part | 2.1e-4; 2.5e-3 | 1.8e-4; 1.3e-3 | 2.1e-4; 3.9e-4 | 1.4e-4; 2.3e-3 | 3.1e-4; 1.0e-3 |
| $\mathcal M$; its correlation part | 5.4e-5; 2.5e-3 | 1.4e-4; 1.3e-3 | 5.4e-5; 9.2e-4 | 1.4e-4; 2.4e-3 | 5.4e-5; 1.0e-3 |
| $E_{\mathrm{rc}}-E_{\mathrm{raw}}$ | 3.2e-5 | 4.4e-6 | 1.4e-7 | 5.7e-7 | 4.3e-7 |
| $\mathcal X-\mathcal X^{T}$ | 3.5e-3 | 0.012 | 9.6e-4 | 9.1e-4 | 1.6e-3 |
| RHF against UHF, all quantities | 1.8e-5 | 3.6e-7 | 1.4e-7 | 9.4e-8 | 1.2e-7 |
| The same $f$ with another $F$: $D$, $\Omega$, correction | 7.6e-8 | 7.6e-8 | 7.6e-8 | 7.6e-8 | 7.1e-8 |
| No correlation part: $\Omega$ against $\sum PFP$; against `hf_gradient` | 6.0e-3; 3.5e-3 | 4.0e-3; 3.5e-3 | 3.0e-3; 2.2e-3 | 2.1e-3; 2.0e-3 | 2.3e-3; 3.1e-3 |
| Reported values | 8.2e-6 | 0 | 0 | 0 | 0 |
| Molecules: $\mathbf A\mathbf v$, unit vectors | 1.6e-5 | 2.9e-5 | 2.8e-5 |  |  |
| $s_z$ against $\sigma$ | 2.7e-5 | 8.5e-5 | 2.9e-5 |  |  |
| $\mathbf z$ against elimination | 7.2e-6 | 2.4e-3 | 4.9e-5 |  |  |
| $\mathcal X-\mathcal X^{T}$ against [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111) | 3.0e-4 | 0.013 | 5.9e-3 |  |  |
| OH: the same for $\mathbf z+\mathbf l$ | 2.7e-4 | 1.2e-5 | 1.0e-5 |  |  |
| Reported values | 1.1e-3 | 1.4e-3 | 1.6e-3 |  |  |
| OH: $\lvert\mathbf l^{T}\mathbf y\rvert$; with an added component (inequality) | 1.0e-5; 1 | 0.1; 1 | 0.011; 0.95 |  |  |

- *Scales.* The test forms the scales of the [plan](#scales-b) itself, in binary64, since molecules need them. All 10,220 scales of the fixture agree with its own, in 13,556 comparisons, since those that do not depend on the type are compared for both; this is a third derivation of them. The test allows a difference of $6\cdot10^{-6}$ of the scale in the file, which has six digits, plus $10^{-9}$ of the largest scale of the same list, plus $10^{-30}$. For a scale far below the largest one of its list this is no statement about its relative error. The fixture is compared with the scales of the file, the unit vectors of $\mathbf A$ and the molecules with those of the test.
- *Guard digits.* $\sigma$ and the solution by elimination use pairs of numbers with twice the precision: of binary64 for binary32, else of the type itself. The plan names binary128 for the elimination; two of the four configurations do not have it, and pairs of binary64 have 106 bits against 113. The matrix comes from integrals over orbitals, element by element, and not from a Fock build. $\mathbf y$ and $\hat{\mathbf z}$ of the run enter $\sigma$ as exact numbers, as the [scale](#scales-b) of the residual supposes.
- *Stopped* means a run of two steps, whose $s_z$ is compared at its own $\hat{\mathbf z}$.
- *Reported values.* The largest elements of $f$ and of $\mathcal X-\mathcal X^{T}$ agree in all bits, the defect of [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111) and the elements between species within the rounding of one sum.
- *The shares are small,* as those of the verifier's own calculation with 24 and 53 bits. The largest one is 0.013, for $\mathcal X-\mathcal X^{T}$ of ammonia in binary64. The shares of 1.0 in the last row belong to an exact inequality, not to a budget: $\lvert\mathbf l^{T}\mathbf y\rvert$ against $\lVert\mathbf l\rVert_1\sigma+\lVert\mathbf A\mathbf l\rVert_1\max\lvert\hat z\rvert$, where both sides are equal if $\mathbf l$ has one element, as for OH with symmetry. The test forms both with guard digits and allows $4e$ for their rounding.

**Order of the energies**, 256 bits, orbitals turned by $\exp(-\theta\kappa)$. Two models with a core were added, so that the frozen–active multipliers take part. $\kappa$ was chosen before the first run.

| Model | $E_{\mathrm{raw}}-E$ at $2^{-60}$ | $E_{\mathrm{rc}}-E$ | Ratios of both halvings |
| --- | ---: | ---: | --- |
| `rhf-2-2` | 2.2e-19 | 2.9e-35 | 2, 4 |
| `rhf-core` | -3.1e-19 | 6.7e-35 | 2, 4 |
| `uhf-3-2` | 2.9e-18 | 1.3e-34 | 2, 4 |
| `uhf-3-2-core` | 1.8e-18 | 1.2e-34 | 2, 4 |
| `uhf-unequal-cores` | 2.0e-18 | 1.3e-34 | 2, 4 |

The ratios differ from 2 and 4 by less than $10^{-15}$. A wrong multiplier leaves an error of the first order, so that this tests $\mathbf z$, $D_{mi}$, the correction and the densities together without the verifier.

**Molecules**, STO-3G, symmetry off and on, core of the table of part A, binary32, binary64 and binary128. Steps, residual and largest multiplier are in the [calibration](#part-b-calibration).

- Regular matrices: water, ammonia and NH2. $\hat{\mathbf z}$ differs from the elimination by at most 4.7e-5, 1.7e-11 and 6.0e-31 in the three types, as the residual allows.
- With symmetry on and off $D$ and $\Omega$ of water, ammonia and NH2 agree within 6.5e-5, 1.4e-12 and 1.6e-30 in the three types; no limit is stated. OH and O2 differ by up to 0.27, because their solutions without symmetry [point in another direction](#part-a-results) about the axis.
- *Unseen instability.* UHF of NH2 from the core Hamiltonian, which is [$^2A_1$](#part-c-states), has an eigenvalue of $-0.094$ hartree and O2 one of $-0.26$: neither is a minimum, and the run does not say so in most cases, since $\mathbf y$ has no component along this direction. That is what the design promises: no warning is no statement.
- *Indefinite and seen:* H4 at (0.1, −0.1, 0.1), (2.4, 0.1, −0.2), (−0.3, 3.0, 0.1) and (2.1, 2.8, 0) bohr, the upper one of two closed-shell solutions, 0.34 hartree above the lower one, which is reached from it with the second and third orbital exchanged. Lowest eigenvalue $-0.13$ hartree; accepted with the first warning alone, and equal to the elimination. A point that is no minimum repels the iteration of the SCF: from the exchanged orbitals binary32 does not reach it, and binary64 not with the kernels Sandybridge and Prescott. The test therefore starts at the point, with its occupied orbitals from a run in binary128 as numbers in the program; they are a start and no reference.

*OH, null vector* $\mathbf l$ from the matrix of the test, core 0 and 1, symmetry on and off, GCC with the kernel Zen. The outcomes with an added component depend on rounding and are recorded, not required. The table was made with the limit of 100 steps; with 200 the numbers of solved runs are the same (GCC Release, kernel Zen):

| | binary32 | binary64 | binary128 |
| --- | ---: | ---: | ---: |
| Eigenvalue; the next one | 6e-7; 0.23 | 1e-15; 0.23 | 4e-34; 0.23 |
| $\lvert\mathbf l^{T}\mathbf y\rvert$ | up to 1.6e-10 | up to 2.4e-19 | up to 8.3e-38 |
| Component of $4\lVert\mathbf l\rVert_1\tau_{\mathrm R}$ added: solved | 3 of 4 | 3 of 4 | 2 of 4 |
| Of $1024\lVert\mathbf l\rVert_1\tau_{\mathrm R}$: solved | 0 of 4 | 2 of 4 | 0 of 4 |

Every accepted solution with an added component has multipliers from 300 to $3\cdot10^{9}$ and the second warning; the others end with "did not reach the threshold" or at the limit of the steps. $\mathbf z+\mathbf l$ gives another density and fulfils the same relation. All conditions of the plan hold.

<a id="part-b-calibration"></a>
**Calibrations.** [`measure_response`](../../apps/scf/tests/measure_response.cpp), GCC with all types, for the RHF and UHF inputs of M5 and M6 and the five molecules above, symmetry as in the input or on and off, 256 bits for MPFR. All numbers were measured with the default limit of 100 steps that the code had then; none of the solved runs was near it but TiO with 512 bits, so that the limit of 200 changes none of them. Missing entries: the SCF of these cases does not converge or refuses the overlap in binary32. Inputs that give the same calculation are listed once.

Steps and recomputed residual $s_z$ with the default threshold, $\tau_{\mathrm R}$ = 5.1e-5, 1.5e-11, 4.1e-25 and 2.1e-57 hartree; largest elements between species over the types, in units of $e\operatorname{cond}_{\mathrm r}$.

| Case | $K$ | binary32 | binary64 | binary128 | 256 bits | $\max\lvert z\rvert$ | $D$; $\Omega$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Water, `water.xyz` (M5, M6) | 7 | 3; 2.2e-5 | 4; 6.3e-18 | 4; 4.5e-36 | 4; 3.4e-79 | 0.017 | 0.033; 2.2 |
| the same, one frozen | 7 | 3; 3.5e-5 | 4; 7.8e-18 | 4; 6.0e-36 | 4; 5.4e-79 | 0.017 | 0.032; 2.2 |
| Water, minimum (M5) | 7 | 3; 1.2e-5 | 4; 6.9e-18 | 4; 4.5e-36 | 4; 5.4e-79 | 0.018 | 0.032; 1.1 |
| Methane | 9 | 2; 8.1e-6 | 3; 1.7e-18 | 3; 7.5e-37 | 3; 6.7e-80 | 4.9e-4 | 0.048; 1.4 |
| H2 | 2 | 0; 8.4e-10 | 0; 5.4e-17 | 0; 3.5e-35 | 0; 2.0e-78 | 0 | 9.5e-4; 0.049 |
| H4, one mode dropped | 4 | – | 2; 1.8e-13 | 2; 3.6e-31 | 2; 9.0e-74 | 9.7e-3 | 0; 0 |
| the same, symmetry off | 4 | – | 2; 4.3e-13 | 2; 9.1e-31 | 2; 3.1e-74 | 9.7e-3 | – |
| H4, nearly dependent | 4 | – | 4; 9.4e-12 | 4; 6.0e-30 | 4; 5.1e-73 | 0.021 | 0; 0 |
| H6, cc-pVDZ | 30 | – | 10; 1.3e-12 | 19; 1.5e-26 | 22; 2.8e-75 | 0.015 | 0.079; 0.025 |
| H | 1 | 0; 0 | 0; 0 | 0; 0 | 0; 0 | 0 | 0; 0 |
| Li | 5 | 1; 5.8e-11 | 1; 0 | 1; 9.4e-38 | 1; 8.4e-81 | 4.6e-4 | 0; 0 |
| OH, `oh.xyz` (M5, M6) | 6 | 4; 2.6e-5 | 6; 2.6e-18 | 6; 7.5e-37 | 6; 1.3e-79 | 9.5e-3 | 5.7e-9; 1.4e-5 |
| the same, symmetry off | 6 | 4; 2.6e-5 | 6; 3.5e-18 | 6; 3.0e-36 | 6; 3.0e-79 | 9.5e-3 | – |
| OH, minimum (M5) | 6 | 4; 3.3e-5 | 6; 2.6e-18 | 6; 3.8e-36 | 6; 6.7e-80 | 0.012 | 3.7e-9; 2.4e-6 |
| O2 with occupations (M6) | 10 | 3; 5.6e-7 | 4; 1.6e-17 | 4; 5.5e-36 | 4; 1.7e-78 | 0.02 | 0.18; 47 |
| Water of the tests | 7 | 3; 3.5e-5 | 4; 6.7e-18 | 4; 6.0e-36 | 4; 2.7e-79 | 0.017 | 0.031; 1.4 |
| Water of the tests, symmetry off | 7 | 3; 3.5e-5 | 4; 2.6e-17 | 4; 5.3e-36 | 4; 6.1e-79 | 0.017 | – |
| Ammonia | 8 | 3; 4.4e-6 | 9; 3.7e-13 | 15; 8.3e-36 | 15; 3.7e-79 | 0.012 | 0; 0 |
| Ammonia, symmetry off | 8 | 3; 4.4e-6 | 9; 3.7e-13 | 15; 8.3e-36 | 15; 7.3e-79 | 0.012 | – |
| OH of the tests | 6 | 4; 2.3e-5 | 6; 2.6e-18 | 6; 3.0e-36 | 6; 3.4e-79 | 8.8e-3 | 5.9e-3; 0.44 |
| OH of the tests, symmetry off | 6 | 4; 2.3e-5 | 6; 3.5e-18 | 6; 3.0e-36 | 6; 2.4e-79 | 8.8e-3 | – |
| O2 | 10 | 4; 1.3e-6 | 6; 6.6e-18 | 6; 9.0e-36 | 6; 5.4e-79 | 0.028 | 0.14; 24 |
| O2, symmetry off | 10 | 5; 3.0e-6 | 6; 6.8e-12 | 6; 6.1e-30 | 6; 6.0e-71 | 0.028 | – |
| NH2 | 7 | 4; 1.5e-5 | 9; 8.7e-19 | 9; 1.5e-36 | 9; 2.0e-79 | 3.7e-3 | 0.036; 1.5 |
| NH2, symmetry off | 7 | 4; 1.5e-5 | 9; 3.2e-14 | 9; 2.7e-31 | 9; 6.6e-73 | 3.7e-3 | – |

**Wider cases**, added after the review, which had missed them. The generator [`response-calibration.py`](../../tools/reference/response-calibration.py) holds the parameters of every geometry and basis; the groups are its `chain`, `modes`, `anions`, `open` and `cores`. It runs `measure_response` and prints the table; the first argument is the program, the second a new directory. A *set* is one s and one p function for each atom beside 6-31G, each with a third of the exponent before, a rule made for this purpose and no published basis set. STO-3G for the last sixteen, inline shells for H4 and H6; frozen cores: the usual ones for the anions and open shells.
Steps and $s_z$ as above; "–": SCF or MP2 refuses the case in this type, for the metals and heavy atoms in binary32 mostly by the gate of the MP2 gap; empty: not run, for the time it takes. The other columns are those of binary64, or of the next wider type that has a result, else of binary32; the chains with 0.12 and 0.06 drop a mode in binary32 only. * two cycles; † did not reach the threshold.

| Case | $K$; dropped; $\operatorname{cond}_{\mathrm r}$ | Smallest gap; below 0.1, 0.3 | binary32 | binary64 | binary128 | 256 bits | $\max\lvert z\rvert$ | Lowest eigenvalue; nearest to zero | Steps for $m_0$ |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| H4, one s of exponent 0.25 | 4; 0; 7.3e4 | 0.76; 0, 0 | – | 5*; 4.1e-12 | 4; 3.8e-29 | 4; 4.7e-73 | 0.022 | 0.63; 0.63 | 5/5/5/5/5† |
| H4, one s of exponent 0.2 | 4; 0; 1.4e5 | 0.66; 0, 0 | – | – | 4; 1.3e-28 |  | 0.023 | 0.54; 0.54 | same |
| H4, one s of exponent 0.15 | 4; 0; 3.4e5 | 0.56; 0, 0 | – | – | 4; 2.1e-27 | 4; 1.0e-70 | 0.024 | 0.44; 0.44 | same |
| H4, one s of exponent 0.12 | 4; 0; 6.8e5 | 0.50; 0, 0 | 1; 1.3e-5 | – | 4; 1.2e-26 |  | 0.024 | 0.38; 0.38 | same |
| H4, one s of exponent 0.1 | 4; 0; 1.2e6 | 0.45; 0, 0 | – | – | 4; 1.6e-26 | 4; 1.7e-69 | 0.023 | 0.34; 0.34 | same |
| H4, one s of exponent 0.08 | 4; 0; 2.3e6 | 0.41; 0, 0 | – | – | 4; 3.6e-26 |  | 0.022 | 0.30; 0.30 | same |
| H4, one s of exponent 0.06 | 4; 0; 5.5e6 | 0.35; 0, 0 | **refused** | – | – | 4; 4.4e-69 | 0.020 | 0.26; 0.26 | same |
| H6, two s, cutoff 0.0001 | 12; 1; 2.9e4 | 0.44; 0, 0 | 3; 3.4e-5 | 9; 1.1e-12 | 12; 4.0e-25 | 24; 1.5e-76 | 0.027 | 0.28; 0.28 | 9/9/9/9/11 |
| H6, two s, cutoff 0.001 | 12; 2; 980 | 0.43; 0, 0 | 3; 3.4e-5 | 9; 8.8e-13 | 12; 6.1e-28 | 21; 1.6e-78 | 0.028 | 0.28; 0.28 | 9/9/9/9/10 |
| H6, two s, cutoff 0.01 | 12; 3; 160 | 0.48; 0, 0 | 3; 3.4e-5 | 8; 5.1e-12 | 11; 6.5e-27 | 18; 2.2e-78 | 0.027 | 0.29; 0.29 | 8/8/8/8/9 |
| Water, 2 sets, cutoff 0.001 | 37; 3; 2.0e3 | 0.53; 0, 0 | 4; 4.9e-5 | 12; 2.6e-12 | 24; 1.4e-25 |  | 0.038 | 0.32; 0.32 | 12/12/12/12/15 |
| Water, 2 sets, cutoff 0.01 | 37; 5; 540 | 0.53; 0, 0 | 4; 4.1e-5 | 12; 2.6e-12 | 24; 1.3e-25 |  | 0.038 | 0.32; 0.32 | 12/12/12/12/15 |
| Water, 2 sets, cutoff 0.05 | 37; 11; 130 | 0.53; 0, 0 | 5; 1.9e-5 | 12; 1.3e-12 | 24; 3.8e-26 |  | 0.041 | 0.33; 0.33 | 12/12/12/12/15 |
| H⁻, 1 set | 6; 0; 20 | 0.36; 0, 0 | 2; 3.7e-9 | 2; 3.5e-18 | 2; 7.5e-36 | 2; 2.7e-79 | 0.027 | 0.21; 0.21 | same |
| H⁻, 2 sets | 10; 0; 53 | 0.20; 0, 4 | 3; 4.7e-9 | 3; 8.7e-18 | 3; 6.0e-36 | 3; 5.4e-79 | 0.077 | 0.094; 0.094 | same |
| F⁻, 1 set | 13; 0; 29 | 0.76; 0, 0 | 4; 1.3e-5 | 6; 2.1e-17 | 6; 2.7e-35 | 6; 2.4e-78 | 0.056 | 0.43; 0.43 | same |
| F⁻, 2 sets | 17; 0; 69 | 0.45; 0, 0 | 5; 8.8e-7 | 8; 3.4e-12 | 9; 5.5e-35 | 9; 5.1e-78 | 0.071 | 0.25; 0.25 | 8/8/8/8/9 |
| OH⁻, 1 set | 19; 0; 610 | 0.37; 0, 0 | 6; 6.6e-6 | 12; 5.5e-12 | 24; 5.8e-27 | 27; 1.8e-76 | 0.11 | 0.16; 0.16 | 12/12/12/12/16 |
| OH⁻, 2 sets | 27; 0; 7.2e3 | 0.24; 0, 8 | 6; 1.5e-5 | 12; 9.9e-12 | 25; 2.9e-25 |  | 0.083 | 0.13; 0.13 | 12/12/12/13/22 |
| CN⁻, 1 set | 26; 0; 2.7e3 | 0.48; 0, 0 | 5; 3.7e-5 | 13; 4.9e-12 | 26; 1.2e-25 |  | 0.083 | 0.22; 0.22 | 13/13/13/13/18 |
| CN⁻, 2 sets | 34; 0; 1.4e4 | 0.32; 0, 0 | 5; 4.1e-5 | 13; 5.8e-12 | 27; 8.3e-26 |  | 0.085 | 0.21; 0.21 | 13/13/13/13/22 |
| Li⁻, 1 set | 13; 0; 76 | 0.12; 0, 7 | 2; 2.2e-5 | 4; 1.6e-18 | 4; 6.2e-36 | 4; 3.8e-79 | 0.034 | 0.055; 0.055 | same |
| Li⁻, 2 sets | 17; 0; 140 | 0.076; 4, 11 | 2; 2.3e-5 | 6; 3.5e-18 | 6; 2.0e-36 | 6; 4.4e-79 | 0.031 | 0.026; 0.026 | same |
| Na⁻, 1 set | 17; 0; 57 | 0.11; 0, 7 | – | 7; 1.4e-12 | 9; 2.3e-36 | 9; 3.9e-79 | 0.033 | 0.043; 0.043 | 7/7/7/7/8 |
| Na⁻, 2 sets | 21; 0; 110 | 0.065; 4, 11 | – | 8; 5.4e-12 | 13; 5.9e-36 | 13; 1.3e-69 | 0.030 | 0.021; 0.021 | 8/8/8/9/10 |
| Li2⁻, UHF, 1 set | 26; 0; 8.7e3 | 0.13; 0, 38 | 4; 3.3e-5 | 13; 5.9e-12 | 26; 4.8e-26 |  | 0.094 | 0.020; 0.020 | 13/13/13/17/26 |
| Li2⁻, UHF, 2 sets | 34; 0; 2.3e5 | 0.084; 6, 61 | – | 14; 1.3e-11 | – |  | 0.090 | 0.020; 0.020 | 14/14/14/22/32 |
| Na2⁻, UHF, 1 set | 34; 0; 9.8e3 | 0.12; 0, 43 | 4; 4.5e-5 | 14; 9.4e-12 | 28; 3.8e-25 |  | 0.11 | 0.018; 0.018 | 14/14/14/20/30 |
| Na2⁻, UHF, 2 sets | 42; 0; 2.7e5 | 0.072; 9, 67 | – | 16; 2.8e-12 | 31; 3.6e-25 |  | 0.11 | 0.018; 0.018 | 15/15/16/24/36 |
| O2⁻, UHF, 1 set | 26; 0; 2.3e3 | 0.32; 0, 0 | 5; 3.8e-5 | 13; 1.8e-12 | 26; 1.0e-25 |  | 0.033 | -0.18; 1.6e-3 | 13/13/13/13/15 |
| O2⁻, UHF, 2 sets | 34; 0; 6.8e4 | 0.27; 0, 4 | – | 13; 1.2e-11 | 27; 1.2e-25 |  | 0.038 | -0.18; 1.4e-3 | 13/13/13/13/19 |
| Cr, septet | 18; 0; 3.3 | 0.31; 0, 0 | – | 6; 3.9e-13 | 7; 1.5e-36 | 7; 2.7e-79 | 5.8e-3 | -0.13; -0.086 | same |
| Fe, quintet | 18; 0; 3.1 | 0.11; 0, 6 | – | 7; 4.1e-12 | 12; 1.4e-35 | 12; 9.2e-68 | 3.0e-3 | -0.27; 7.9e-15 | same |
| TiO, triplet | 23; 0; 8.6 | 0.35; 0, 0 | – | 23; 4.3e-12 | 38; 2.0e-25 | 63; 5.5e-58 | 0.16 | 1.1e-12; 1.1e-12 | 23/23/23/23/28 |
| VO, quartet | 23; 0; 7.0 | 0.43; 0, 0 | – | 19; 3.9e-12 | 31; 2.3e-25 | 48; 2.1e-57 | 0.21 | -0.067; -0.011 | 19/19/19/19/21 |
| FeO, quintet | 23; 0; 5.2 | 0.43; 0, 0 | – | 18; 5.3e-12 | 31; 1.1e-25 | 45; 7.5e-59 | 0.26 | 7.9e-3; 7.9e-3 | 18/18/18/18/22 |
| CrH, sextet | 19; 0; 5.5 | 0.42; 0, 0 | – | 13; 1.3e-11 | 24; 1.1e-25 | 33; 2.3e-77 | 0.045 | -9.0e-3; -3.0e-15 | 13/13/13/13/15 |
| Ti2, triplet | 36; 0; 78 | 0.29; 0, 1 | – | 25; 5.5e-12 | 37; 1.4e-25 |  | 0.13 | -2.7e-3; 4.3e-12 | 25/25/25/25/31 |
| CN, doublet | 10; 0; 12 | 0.61; 0, 0 | 6; 4.2e-5 | – | – |  | 0.28 | 0.15; 0.15 | 6/6/6/6/7 |
| B2, triplet | 10; 0; 7.8 | 0.36; 0, 0 | 5; 6.7e-6 | 8; 1.8e-15 | 8; 3.9e-34 | 8; 8.8e-77 | 0.16 | -0.19; 0.029 | same |
| HCl, 5 frozen | 10; 0; 4.7 | 0.83; 0, 0 | 3; 4.4e-7 | 5; 1.7e-18 | 5; 7.5e-37 | 5; 4.0e-79 | 0.014 | 0.47; 0.47 | same |
| SiH4, 5 | 13; 0; 6.6 | 0.94; 0, 0 | 3; 4.0e-6 | 5; 3.5e-18 | 5; 4.5e-36 | 5; 1.7e-79 | 7.9e-3 | 0.67; 0.67 | same |
| HBr, 14 | 19; 0; 4.5 | 0.73; 0, 0 | – | 6; 5.6e-12 | 8; 3.0e-36 | 8; 1.3e-79 | 0.012 | 0.42; 0.42 | same |
| Cl2, 10 | 18; 0; 3.6 | 0.54; 0, 0 | 2; 4.3e-6 | 4; 4.0e-18 | 4; 4.5e-36 | 4; 6.7e-79 | 0.018 | 0.21; 0.21 | same |
| HI, 23 | 28; 0; 5.5 | 0.63; 0, 0 | – | 7; 1.1e-14 | 11; 1.5e-36 |  | 0.012 | 0.37; 0.37 | same |
| Br2, 28 | 36; 0; 3.7 | 0.48; 0, 0 | – | 6; 7.0e-15 | 7; 3.0e-36 |  | 0.018 | 0.19; 0.19 | same |
| SeH, doublet, 14 | 19; 0; 4.5 | 0.39; 0, 0 | – | 9; 6.8e-12 | 18; 2.8e-26 | 21; 2.7e-79 | 8.6e-3 | 2.3e-15; 2.3e-15 | same |

1. *$m_0$.* In the first table the steps are the same for 0.01, 0.03, 0.1, 0.3 and 1 hartree in every case and type, except for O2 without symmetry in binary32 (4 in place of 5 with 1 hartree): almost every gap is larger. The wider cases have gaps below the floor, and there it matters: with diffuse functions 0.3 hartree costs up to 60 % more steps than 0.1 (Li2⁻, Na2⁻) and 1 hartree about twice as many; the first H4 chain in binary64 does not reach the threshold with 1 hartree. 0.01, 0.03 and 0.1 differ by one step at most, also in the types that the table does not show.
   **Final: 0.1 hartree** ([owner decision](../design/mp2-gradients.md#response-settings) of 2026-12-27). These runs do not distinguish it from 0.01; larger values are worse. No case has more than nine gaps below 0.1 hartree.
2. *Default threshold.* Reached in every run of both tables **with one exception**; for the numbers of steps see item 4. The exception is H4 with one s function of exponent 0.06 in binary32: one mode dropped, $\operatorname{cond}_{\mathrm r}=8\cdot10^{3}$. Its SCF converges, but the residual of the response does not reach the threshold of 5.1e-5. With $m_0=0.1$ hartree it stays at 1.9e-4 for each of the five limits of the steps; in the other sweep, over $m_0$, it is 1.9e-4 for 0.01, 0.03, 0.1 and 0.3 hartree and 2.3e-4 for 1 hartree. Each of these runs stops after 3 steps, and the module ends with the error "did not reach the threshold". The first version of this record said that the SCF always fails first; it had not tried binary32 there. In binary64 and binary128 that was so in these seven chains.
   Near the limit are also H4 with a condition number of $4\cdot10^{4}$ in binary64 (first table; 9.4e-12 of 1.5e-11, where the smallest residual seen is about 6e-12) and the chain with $7\cdot10^{4}$, which needs a second cycle.
   **Final: unchanged,** $8e^{3/4}$ hartree ([owner decision](../design/mp2-gradients.md#response-settings) of 2026-12-27). The [plan](#calibration-b) raises it only if a correct run cannot reach it, and then for all types. One nearly dependent basis in binary32, refused with a clear error, is no good reason to loosen every run by a factor of four or more. By the same decision this case **stays an error**.
3. *Resolution.* Known null vectors: OH, O2; known negative eigenvalues: O2 ($-0.030$ with the occupations of M6, $-0.26$), NH2 ($-0.094$). For $\mathbf y$ itself and for $\mathbf y$ with a component as large as itself along the vector, with $\tau_{\mathrm S}/m_0$, the 16th and the 256th part of it and zero:
   - a negative eigenvalue that is visited is reported as such in every type with every resolution, and never as nearly singular; the wider and the stretched cases agree;
   - no matrix without a negative eigenvalue was reported to have one, also where the computed eigenvalue of its null vector is negative ($-7\cdot10^{-16}$): the part $64ek$ of the gate is enough for that. If the matrix has a negative eigenvalue elsewhere, as N2, the many steps along the null vector can find it;
   - a null vector that is visited is reported in binary32 always, in the wider types more often with the larger resolutions; for OH in binary64 only $\tau_{\mathrm S}/m_0$ finds it in every case, and with 256 bits none does. These runs are not solved. The accepted ones of the table for OH above all have the flag.

   **Final: unchanged,** $\tau_{\mathrm S}/m_0$ ([owner decision](../design/mp2-gradients.md#response-settings) of 2026-12-27). The [stress case](#part-b-stress) shows what the flag does not see.
4. *Limit of the steps.* With the default threshold and with a fourth to a $4^{8}$th part of it, for 25, 50, 100, 200 and 400 steps on the same data. In the first table every solved run needs at most 31 steps. The wider cases need more, and more with every digit that is asked for: TiO 23 steps in binary64, 38 in binary128, 63 with 256 bits and 81 with 512; VO 19, 31, 48 and 52; with a $4^{8}$th part of the default at most 30 in binary64, 43 in binary128 and 65 with 256 bits. In binary32 no run reaches this part; the solved ones with a larger part need at most 11. With 512 bits only TiO, VO and B2 were run: 81, 53 and 8 steps with the $4^{8}$th part. A limit of 25 or 50 would refuse correct runs.
   A run that is not solved with 100 steps or more ended with `no_progress` in every case of both tables, with a residual near the smallest one observed for this case, so that the limit is not what ends them: in the first table after 3 to 65 steps with 9e-10 to 6e-9 in binary32 with an asked 3e-9 or 8e-10, and in binary64 5e-13 to 2e-12 (H4, one mode dropped), 6e-12 to 1.6e-11 (H4, nearly dependent) and 2e-13 to 4e-13 (H6) with a fourth of the default or less, each the residual of the last cycle.
   The [loss of the solution](linalg.md#solver-out-of-reach) that made this calibration necessary was not seen here. It is seen with a component along a null vector, where up to 100 steps are used in vain.
   **Final: 200 in place of 100** ([owner decision](../design/mp2-gradients.md#response-settings) of 2026-12-27), in the code since then. 100 was enough in every run, but with a factor of 1.2 only for a molecule of two atoms with 512 bits, and larger metal compounds were not run. The higher limit changes no run that is solved; one that is never solved can take twice as long. The first version of this record proposed 100 from a margin of three, without metals.
5. *Elements between inequivalent species*, columns $D$ and $\Omega$ of the first table: at most 0.18 and 47 times $e\operatorname{cond}_{\mathrm r}$, both for O2. In the wider cases at most 3.1 (B2) and 450 (Br2), except for Ti2 in binary128 with $2\cdot10^{6}$ and $6\cdot10^{6}$, that is 3e-26 and 9e-26. Its matrix has a null vector, and the accepted residual of 1.4e-25, far above the rounding, probably leaves a part along it. In the stretched molecules they reach about $10^{3}$ times, since the inverse of $\mathbf A$ multiplies the rounding of $\mathbf y$. No limit is stated.

<a id="part-b-stretched"></a>
**Stretched and distorted closed shells**, binary64, STO-3G, group `stretched` of the generator: 195 inputs, 186 with a result. h4-5, water-3 and beh2-6 end in the SCF with forbidden symmetry blocks, z5, z12, z13, z18, z21 and z29 without convergence.

| Molecules | Inputs; results | Steps | $\max\lvert z\rvert$ | Negative eigenvalue | Warned | Other steps with $m_0=1$ |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| N2, 2 to 6 bohr | 7; 7 | 4 | 0.13 | 7, $-0.38$ to $-0.017$ | 0 | 0 |
| LiH, 3 to 9 | 7; 7 | 4 | 0.41 | 0 | 0 | 0 |
| H4 chain, 1.7 to 5 | 7; 6 | 2 | 0.18 | 0 | 0 | 0 |
| Water, 1 to 3 times | 5; 4 | 4 | 0.84 | 0 | 0 | 0 |
| C2, 2.5 to 6 | 6; 6 | 4 | 0.26 | 6, $-0.34$ to $-0.020$ | 0 | 0 |
| BeH2, 2.5 to 6 | 5; 4 | 3 | 0.13 | 0 | 0 | 0 |
| H4 square, 1.8 to 4 | 6; 6 | 1 | 0.45 | 6, $-0.18$ to $-0.13$ | 0 | 0 |
| F2, 2.4 to 4 | 6; 6 | 2 | 0.22 | 2, $-0.11$ and $-0.049$ | 0 | 0 |
| O3, 2.4 to 4 | 6; 6 | 11 | 1.1 | 2, $-0.23$ and $-0.15$ | 0 | 2 |
| H4 near a square, distorted, q0 to q59 | 60; 60 | 4 | 0.27 | q53, $-0.22$ | 1 | 0 |
| O3, distorted, z0 to z39 | 40; 34 | 15 to 19 | 17 | 26, $-0.20$ to $-2\cdot10^{-5}$ | 8 | 33 |
| H4 near a line, distorted, h0 to h39 | 40; 40 | 4 | 0.25 | 0 | 0 | 0 |

The steps are the same from 0.01 to 0.3 hartree everywhere; with 1 hartree 33 inputs need one to three more and two one less. 50 of the 186 solutions are no minimum and 9 are reported: q53, z4, z7, z10, z15, z17, z26, z28 and z31. Of the wider cases Cr, Fe, VO, CrH, Ti2, B2 and O2⁻ have a negative eigenvalue, down to $-0.27$ hartree, and **none** is reported: symmetry keeps $\mathbf y$ away from the direction.

*Not covered by any run:* molecules of more than 42 functions; more than nine gaps below 0.1 hartree, and any gap below 0.065; metals in binary32, which MP2 refuses, and any metal compound with more than two atoms; published diffuse basis sets; a core that is not the lowest orbitals of its spin (hand-made models of the tests only, since the reference freezes the lowest ones); several dropped modes together with a negative eigenvalue. The defaults are supported for the cases above and shown for no others.

<a id="part-b-stress"></a>
*Stress case.* H2 in 6-31G with UHF beyond the distance of 2.2513167 bohr at which its solution leaves that of RHF, [`measure_stretched_h2`](../../modules/response_gradient/tests/measure_stretched_h2.cpp). Measured again after the review: the first version compared $D$ and called the difference an error of $\mathbf z$. One GCC Release build, kernel Zen.

- *Error of the solver:* largest difference of $\hat{\mathbf z}$ from the solution by elimination **of the same data** with guard digits. This is an error against a reference.
- *Differences from the next wider type* are no errors: each type has its own SCF result, and the wider run is no reference where its own solution is uncertain. $\mathbf z$ is compared after the signs of the orbitals and the names of the spins were matched by the overlap $c^{T}Sc'$, which is above 0.997 for every pair. For binary128 the next type has 256 bits.

| Beyond, bohr | Type | $S^2$ | $r_{\mathrm F}$ | Lowest eigenvalue of $\mathbf A$; of $M^{-1/2}\mathbf AM^{-1/2}$ | $\max\lvert\hat z\rvert$ | Error of the solver | Difference from the next wider type in $\mathbf z$; $D$; $E_{\mathrm{raw}}$; $E_{\mathrm{rc}}$ |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | binary32 | 0.79 | 3.8e-5 | 0.26; 0.42 | 0.023 | 6.1e-9 | 3.7e-5; 1.6e-5; 3.6e-6; 2.9e-7 |
| 1 | binary64 | 0.79 | 3.5e-12 | 0.26; 0.42 | 0.023 | 8.3e-18 | 3.7e-12; 1.6e-12; -3.5e-13; 2.5e-16 |
| 1 | binary128 | 0.79 | 2.9e-25 | 0.26; 0.42 | 0.023 | 6.8e-36 | 2.8e-25; 1.2e-25; 2.7e-26; -2.0e-34 |
| 0.10 | binary32 | 0.15 | 1.3e-5 | 0.044; 0.069 | 0.30 | 1.6e-7 | 1.2e-3; 7.4e-4; 1.8e-5; 3.8e-7 |
| 0.10 | binary64 | 0.14 | 1.9e-12 | 0.044; 0.068 | 0.30 | 4.3e-16 | 1.8e-10; 1.1e-10; 2.6e-12; -7.7e-16 |
| 0.10 | binary128 | 0.14 | 4.9e-33 | 0.044; 0.068 | 0.30 | 3.0e-34 | 4.2e-31; 2.6e-31; -6.2e-33; 1.1e-34 |
| 0.010 | binary32 | 0.018 | 2.5e-5 | 5.9e-3; 9.1e-3 | 0.94 | 6.4e-6 | 0.16; 0.093; 1.2e-4; 8.5e-6 |
| 0.010 | binary64 | 0.016 | 2.7e-12 | 4.7e-3; 7.2e-3 | 1.1 | 4.3e-14 | 2.3e-8; 1.3e-8; 1.3e-11; -2.4e-16 |
| 0.010 | binary128 | 0.016 | 2.8e-31 | 4.7e-3; 7.2e-3 | 1.1 | 4.8e-33 | 2.3e-27; 1.4e-27; -1.4e-30; -2.4e-34 |
| 1.0e-3 | binary32 | 8.6e-3 | 4.6e-5 | 3.7e-3; 5.6e-3 | 1.1 | 1.2e-6 | 2.5; 1.4; 3.1e-4; 9.1e-5 |
| 1.0e-3 | binary64 | 1.6e-3 | 1.0e-11 | 4.7e-4; 7.3e-4 | 3.5 | 1.0e-12 | 8.3e-6; 4.7e-6; -1.6e-10; 1.6e-15 |
| 1.0e-3 | binary128 | 1.6e-3 | 1.3e-29 | 4.7e-4; 7.3e-4 | 3.5 | 6.2e-31 | 1.1e-23; 6.2e-24; -2.1e-28; 5.0e-35 |
| 1.0e-4 | binary32 | 4.5e-3 | 2.0e-5 | 2.0e-3; 3.1e-3 | 1.4 | 6.7e-5 | 9.8; 5.5; 1.9e-4; 6.2e-5 |
| 1.0e-4 | binary64 | 1.6e-4 | 5.0e-12 | 4.7e-5; 7.3e-5 | 11 | 7.6e-11 | 4.1e-4; 2.3e-4; 2.5e-10; 5.3e-15 |
| 1.0e-4 | binary128 | 1.6e-4 | 4.7e-26 | 4.7e-5; 7.3e-5 | 11 | 1.4e-29 | 3.9e-18; 2.2e-18; 2.4e-24; 5.4e-34 |
| 1.0e-5 | binary32 | 4.4e-3 | 2.1e-5 | 2.0e-3; 3.1e-3 | 1.4 | 2.7e-6 | 34; 19; 1.9e-4; 6.5e-5 |
| 1.0e-5 | binary64 | 1.6e-5 | 2.2e-12 | 4.7e-6; 7.3e-6 | 35 | 4.2e-9 | 0.013; 7.2e-3; 2.4e-10; 3.5e-14 |
| 1.0e-5 | binary128 | 1.6e-5 | 2.4e-26 | 4.7e-6; 7.3e-6 | 35 | 2.2e-28 | 1.3e-16; 7.1e-17; -2.4e-24; 4.5e-34 |
| 1.0e-6 | binary32 | 4.4e-3 | 2.1e-5 | 2.0e-3; 3.1e-3 | 1.4 | 5.5e-5 | 110; 62; 1.9e-4; 6.5e-5 |
| 1.0e-6 | binary64 | 1.6e-6 | 4.3e-12 | 4.8e-7; 7.4e-7 | 110 | 4.2e-9 | 1.4; 0.78; 8.6e-10; 5.3e-12 |
| 1.0e-6 | binary128 | 1.6e-6 | 4.6e-26 | 4.7e-7; 7.3e-7 | 110 | 7.3e-26 | 7.6e-15; 4.3e-15; 4.6e-24; -3.1e-32 |
| 1.0e-7 | binary32 | 4.4e-3 | 2.1e-5 | 2.0e-3; 3.1e-3 | 1.4 | 7.1e-5 | 2.6e3; 1.5e3; 1.9e-4; 6.5e-5 |
| 1.0e-7 | binary64 | 4.5e-8 | 1.3e-11 | -3.5e-9; -5.3e-9 | 2.6e3 | 1.8e-4 | 2.9e3; 1.7e3; -4.9e-9; -2.4e-8 |
| 1.0e-7 | binary128 | 1.6e-7 | 5.6e-27 | 4.7e-8; 7.3e-8 | 350 | 1.5e-24 | 2.8e-14; 1.6e-14; 5.3e-25; -6.9e-33 |

What the numbers say:

- *The solver is not the problem.* Its error relative to $\max\lvert\hat z\rvert$ is at most about 6e-5 in binary32 and about 7.2e-8 in binary64, also with an eigenvalue of 5e-7 or below.
- *The point of the SCF is.* In binary64 $\mathbf z$ differs from the wider type by $1.4$ of $110$ at an eigenvalue of 4.8e-7, eight orders more than the error of the solver, with $r_{\mathrm F}=4\cdot10^{-12}$. From 0.01 to $10^{-6}$ bohr the difference in binary64 lies between 0.07 and 0.2 times $r_{\mathrm F}/\lambda^{2}$ with the lowest eigenvalue $\lambda$, an observation in this series and no law. A small residual of the response says nothing about this part.
- *Energies.* In binary64 $E_{\mathrm{rc}}$ differs from the wider type two to five orders less than $E_{\mathrm{raw}}$ down to $10^{-6}$ bohr; at $10^{-7}$ it differs more. In binary32 the gain is a factor of about 3 to about 50.
- *Binary32* stops at one point from $10^{-4}$ bohr on, with $S^{2}=4.4\cdot10^{-3}$ and an eigenvalue of 2e-3, while $S^{2}$ of the wider types goes on falling. The large differences of these rows compare two different points and measure no accuracy of the response.
- *Branch.* In binary128 and with 256 bits $S^{2}$ is 1.6 times the distance beyond the point, in bohr, from 0.01 down to $10^{-7}$: these runs are on the UHF solution throughout. The first version called the last ones "RHF", from a fixed limit on $S^{2}$, which was wrong. In binary64 at $10^{-7}$ bohr $S^{2}$ is 4.5e-8 in place of 1.6e-7 and the eigenvalue $-3.5\cdot10^{-9}$; which solution this run is near is **not** decided here.
- *Flags.* No row has `near_singular`. The solver sees $M^{-1/2}\mathbf AM^{-1/2}$, whose lowest eigenvalue lies above the gate in every row with a positive one: 3e-3 against 5e-4 in binary32, 7e-7 against 1.5e-10 in binary64. The program prints an **estimate** of the gate, from the whole spectrum and all steps; the solver uses the Ritz values and the steps of one cycle. Here both are the resolution, the larger part. The missing flag is therefore correct by its definition, and it does not guard the accuracy of $D$: the resolution belongs to the rounding zeros of a symmetry. That it can never appear here is not shown. The negative eigenvalue of the last binary64 row lies beyond the gate, and the first warning is given.

Nothing is fitted to this case.

<a id="part-b-tests"></a>
**Tests.** All are new unless said otherwise.

| CTest | Content |
| --- | --- |
| [`response-fixture`](../../modules/response_gradient/tests/test_response.cpp), also with 256 and 512 bits in four parts each | The 28 models with plain and with compensated sums: the rows of the budgets; exact zeros without a gap and without a correlation part; exact symmetry; the closed shell in both forms; the two pairs with another $F$; the scales of this test against those of the file; the public call against its parts in all bits |
| [`response-limits`](../../modules/response_gradient/tests/test_response_limits.cpp), also with 256 and 512 bits | Shapes and forms, for both spins where there are two, ROHF and each place of part B2 among them; copies cut by the core; infinities of both signs and a NaN in each kind of input, option and gate, with a second fault before and after it in the order; both gates on both sides and their order, a gate of zero with a gap and without one, with the bad pair at each place of three frozen and three active columns; a core that is not the lowest; the threshold that the solver gets, by whether a step is made; steps, checks, residual and the vector $\mathbf y-\mathbf A\mathbf z$ against a solution whose products are counted, once with a second cycle; $f_{ai}$ and $f_{ia}$ that differ; each outcome with its whole text; both warnings alone, together and absent; a smaller $\tau_{\mathrm S}$ that changes a flag; the preconditioner, also for levels in a wrong order; the sums of the caller; returned quantities that leave the range, each kind once; differences of levels at the end of the range, with an exact result up to it and a refusal beyond; frozen–active multipliers at the lower end, on both sides of the smallest number, for divisors at the end of the range and near one, both signs and spins, refused with MPFR and right within $e$ in the binary types |
| [`response-hf-gradient`](../../modules/response_gradient/tests/test_response_energies.cpp), also with 256 and 512 bits; `response-order-256` | $\Omega$ against `hf_gradient` for the integrals and the determinant of two models at a residual; the orders of the energies |
| [`response-*`](../../modules/response_gradient/tests/test_response_molecules.cpp) for five molecules, `singular` and `indefinite`, three types | As above |
| `response-module-boundaries`, `response-reference` | Includes and links of the module; [`--check`](#oracle-b) of the fixture |
| `scf-typed`, `scf-mpfr-512` (extended) | `two_electron_part`: its definition in integers without rounding, $F-h$, equal bits with `spin_fock` for $h=0$, a density of size $e^{2}$, both kinds of sums, shapes, numbers that are not finite |

*Set after a result*, none of them a budget and none changed by the review: $4e$ for the last rounding of the inequality for OH; in the hand-made models of `response-limits` the error of $\mathbf z$ for a nearly singular element, which is a difference of two numbers near one, is allowed to grow with $\mathbf z$, and two such unknowns may need a further cycle.

**Runs** before the review, selected by name (`response-*`, `scf-*`, `linalg-*`, `mp2-*`, `posthf-*`, `scf_gradient-*`, the scalar rules, the compile flags, the environment of the tests and both symbolic programs of part B); no whole suite and no `regression:*`:

| Build | Passed | Longest new test |
| --- | --- | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 104 of 104 | `response-o2-binary64`, 11 s |
| Clang Release, binary32 and binary64 | 104 of 104 | `response-reference`, 3 s |
| GCC Debug with sanitizers, all types | 173 of 173 | `response-o2-binary128`, 17 s; the parts of the fixture up to 15 s |
| GCC Release, all types | 173 of 173 | `response-o2-binary128`, 7 s |

After these runs the tests, but not the library, changed: the fixture with 256 and 512 bits, which had taken up to 120 s with sanitizers beside other work, was cut into four parts, H4 got its start, and an inequality its guard digits. `response-*`, `scf-typed`, `scf-mpfr-512`, `linalg-symmetric*` and the checks were run again in the four builds: 29, 29, 49 and 49 tests, all passed. No warning of a compiler, no skipped test. The tests of the response pass with the five kernels above in both Release builds, 235 runs.
The runs after the corrections are [below](#part-b-review).

<a id="part-b-mutations"></a>
**Mutations** before the review. 171 faults, one at a time, each compiled apart and linked to the libraries of the GCC Release build with all types; 170 are found, among them every fault of the [plan](#mutations-b) for the response, taken apart into 29. Those for the solver belong to [step 1](linalg.md#solver-mutations).

| Group | Faults | Found by |
| --- | ---: | --- |
| Plan: response over the active orbitals, $\Theta_{ia}$ of frozen $i$; $D_{mi}$ missing, without its 2, with the other sign, missing in $\mathbf y$ alone | 7 | Fixture in binary32 already; orders of the energies |
| Signs in $\mathbf y$, factor 2 of $\bar G$ in $\mathbf y$, $\mathbf A\mathbf v$, $\mathcal X$ or everywhere; exchange of the other spin, Coulomb term of one spin | 8 | Fixture in binary32; orders of the energies, except for $\mathcal X$ |
| $\mathcal M$: occupied columns only, projected, from $f$ | 3 | Fixture with a dropped mode |
| $\Omega$: $\tfrac14(\mathcal X+\mathcal X^{T})$ of the whole $\mathcal X$, one triangle | 2 | Determinant with a residual: binary64 and wider types, as the plan foresees; without a correlation part also in binary32 |
| Correction: half, with $D^{(0)}$, other sign | 3 | Orders of the energies; fixture |
| Gate of $2(\epsilon_i-\epsilon_m)$, default for the applied $\tau_{\mathrm S}$, warnings missing or exchanged, $C^{T}\Omega C$ | 6 | `response-limits`; the last one also OH with symmetry |
| Own: spins, offsets, triangles, factors, floor and sign of the preconditioner, kind of the sums, parts returned | 33 | Fixture, `response-limits` |
| Own: reported values | 13 | Fixture, molecules, `response-limits`; one not found |
| Own: thresholds, step limit, outcomes, both gates, order of the errors | 25 | `response-limits` |
| Own: each test of a number of the input, of a result, and of a form left out | 64 | `response-limits` |
| `scf::two_electron_part` | 7 | `scf-typed` |

*Not found:* the ordinary product in place of the accurate one for $SC$ in the elements between species. The two differ by rounding, and these elements have no limit; the design prescribes the accurate one because of nearly dependent functions.

Tests that were added because a fault had passed: levels in a wrong order for the preconditioner, a sum that only the compensated form keeps, a run whose number of steps needs the preconditioner, whole texts for results that are not finite, a wrong number of integrals and of labels that other conditions let pass. One line of the module was removed, a test of a number that is an element of the tested input.

*Not shown:* the forces and the constants of the [noise](../design/mp2-gradients.md#gradient-noise), which need derivatives (part C); budgets for molecules with a dropped mode, which the [calibration](#part-b-calibration) runs but does not compare (the fixture has seven models with one or two); an exactly singular matrix, which no finite calculation has; equal bits on another computer.

<a id="part-b-review"></a>
**Review and corrections** (2026-12-27). Reviewer Pi, GPT 6.3 Astra; judge, who also made the corrections, Pi, Claude Opus 5.6, the model of the implementer, in another session. No human review; the [second review](#part-b-review-2) follows below. The reviewer derived the equations before reading the code and calculated $\mathbf y$, $\mathbf A$ and all results of two models with a program of its own: agreement within 6e-15. It rejected the step for the first row below. Every finding was reproduced with the old library before anything changed.

| Finding | Correction |
| --- | --- |
| A frozen–active gap whose double overflows gave the multiplier **0** in place of 1/12 without an error. The search for the same fault found it also for a gap that is infinite itself, and an infinite $\epsilon_a-\epsilon_i$ accepted if $\mathbf y=0$ | Refused with `numerical_failure` before the solver. The design has the [rule and all places](../design/mp2-gradients.md#response-range) |
| $-\infty$ as threshold, gap gate or limit of the orbital gradient was `internal_error` | `numerical_failure`, as NaN and $+\infty$ |
| A core that cuts a copy of a species was accepted | `internal_error` with the labels; the design lists [what a view must fulfil](../design/mp2-gradients.md#response-views) |
| Four planted faults passed all tests: requested in place of applied threshold in the solver, constant number of checks, gate of the first active column only, one place of part B2 | A test for each |
| A fifth, $f_{ia}$ for $f_{ai}$ in the correction, is no fault for a symmetric $f$ | Symmetry of $f$ is an assumption up to rounding, not tested; which element is read is now stated and tested |
| The stress case compared $D$, named it an error of $\mathbf z$, and named branches by a fixed limit | [Measured again](#part-b-stress); three statements were wrong and are replaced |
| Classes of molecules missing in the calibration, inputs of the stretched ones not kept | [Generator and tables](#part-b-calibration); one statement on the threshold and one on $m_0$ were wrong and are replaced |

*Ordinary results keep their bits.* All 28 models with both sums in five types and the five molecules in the binary types, symmetry on and off, with and without a core: every returned number of the old and the new library is the same, sign of zero included, 280 and 60 calls. `scf` and `linalg` did not change, so that no program was run again.

*Tests.* One evaluation of the last step now serves the comparison with the public call, the reported values and $\mathcal X-\mathcal X^{T}$, where three were made. In the test for OH only the two ways in which the solver gives up count as an outcome; any other error fails.

*Runs.* `response-*`, `scf-*`, `linalg-*` and the checks of scalar rules, compile flags and environment by name: 55 of 55 in GCC Debug with sanitizers and in Clang Release (binary32 and binary64), 94 of 94 in GCC Debug with sanitizers and in GCC Release with all types. A few tests changed once more while these ran; without the `scf` programs, whose code did not change, 37, 37, 57 and 57 tests passed again after the last change. The longest new test takes 18 s. The tests of the response pass with the kernels Haswell, Zen, Sandybridge, Nehalem and Prescott in both Release builds, 265 runs. The fixture test prints the same shares of the budgets as before. No whole suite and no `regression:*`.

*Mutations.* 223 faults: the 171 above, the 30 of the reviewer and 22 in the corrected lines. 222 are found, the five that had survived among them. Not found is the same one as before.

<a id="part-b-review-2"></a>
**Second review and corrections** (2026-12-27). Reviewer again Pi, GPT 6.3 Astra; judged and corrected by Pi, Claude Opus 5.6, the model of the implementer, in a further session. No human review. The reviewer found all earlier findings closed and rejected the step for the first row. After this round there was no further review.

| Finding | Correction |
| --- | --- |
| The design allowed every multiplier $D_{mi}$ that is lost to underflow, with an argument that holds only for types with subnormal numbers. With MPFR the smallest number times the largest one is about $\tfrac12$. Reproduced with 256 and 512 bits: levels 0 and $L/4$, $\Theta_{mi}=\tfrac1{16}$, $\tfrac18$ and $\tfrac3{16}$ gave $\Omega_{\mathrm c}$ = 0.016, 0.094 and 0.109 in place of 0.031, 0.063 and 0.094, the first by a multiplier of zero, the others by one rounded up | Refused with `numerical_failure`, by an exact comparison before the division and without a new threshold. The design says for each quotient [what an underflow does](../design/mp2-gradients.md#response-range), and where the convention for lost products ends |
| A gate of zero for the gap was not tested | Test with a gap and with equal levels |
| Wording and rounding of the stress case and of the calibration; the residual of H4 for all values of $m_0$ | Corrected in place; `measure_response` prints this residual |

The same construction in the binary types gives $\Omega_{\mathrm c}$ within $e$ and is not refused. For one occupied–virtual pair with such levels and an element of $\mathbf z$ below the smallest number, MPFR ends with "did not reach the threshold": the recomputed residual sees it.

*Decisions of the owner* of the same day: the four [settings](../design/mp2-gradients.md#response-settings) with 200 steps are final, the refused H4 in binary32 stays an error, M10 has no test of stability.

*Ordinary results keep their bits,* the limit of 200 steps included: the 340 calls named above, old library against new, every returned number equal. `scf` and `linalg` did not change.

*Runs.* `response-*`, `scf-typed`, `scf-mpfr-512`, `linalg-*` and the checks by name: 37 of 37 in GCC Debug with sanitizers and in Clang Release (binary32 and binary64), 58 of 58 in GCC Debug with sanitizers and in GCC Release with all types. New is `response-limits-256`. With the five kernels in both Release builds 270 runs of the response pass. No whole suite and no `regression:*`.

*Mutations.* 241 faults: the 223 above and 18 in the lines of this round, among them the one that the reviewer had planted without being found, a gate of zero that is refused. 240 are found; not found is the same one as before.

<a id="part-b2"></a>
## Part B2: orbital response (ROHF)

Plan, proposed on 2026-12-27 by an AI agent before any production code, reviewed by a second and corrected after a judgement by a third; implemented on 2026-12-28 ([results](#part-b2-results)). For the [formulation](../formulation/gradients/rohf-response.md) and the [design](../design/mp2-gradients.md#rohf-response). Symbols, propagation rules, precision of the fixture and all rules of parts A and B hold.

*Source fidelity.* Two readings by AI agents on page images, the drafter ([notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison)) and a reviewer who derived the equations first and then compared. No human reading. No paper read gives a frozen core for the gradient of ROHF, the projected matrix, the corrected energy or our treatment of a finite ROHF stationarity residual; these rest on the derivation and the checks below.

<a id="symbolic-b2"></a>
### Mathematical checks of part B2

[`verify_rohf_response.py`](../../tools/symbolic/verify_rohf_response.py), four CTests because of the run time: `symbolic-rohf-response` (`RSP-TR-010`, `011`, `015`), `symbolic-rohf-residual` (`RSP-TR-009`, `012`, `014`, `016`, `017`), `symbolic-rohf-derivative` and `symbolic-rohf-derivative-six` (`RSP-TR-013` with up to five and with six orbitals). Exact rational arithmetic, standard library only. Result of 2026-12-27: all 318 lines of a run of the whole program pass, 223 of kind `finite`, 91 of kind `control` and 4 of kind `order`; at most about 30 s for each test.

- *Models.* Eleven determinants over nonorthogonal functions: (3,1) in five orbitals with two open ones, all active, with one frozen orbital of each spin, and with an alpha core alone; (4,2) in six with two open ones, with one frozen orbital of each spin, with the two lowest of alpha and the lowest of beta, and with cores of two and one orbital that are not the lowest; (3,2) in five with one frozen orbital of each spin and one dropped mode; (4,2) in five with one virtual orbital and two dropped modes; (2,0) without closed and (4,2) without virtual orbitals; (2,1) with one frozen orbital of each spin, where only singles exist.
  A frozen alpha orbital is a mixture of closed and open common orbitals, an active one too. Further points violate all three conditions at once; four of them serve the symmetry of the matrix, two with two classes only.
- *Case outside the assumptions.* The core that is not the lowest violates [RSP-AS-003](../derivations/gradients/orbital-response.md#rsp-as-003); two of its differences $\epsilon_i-\epsilon_m$ are negative. It tests the algebra with divisors that are only nonzero. The function of the library must refuse it.
- *Reference.* One response calculation for the coordinate, with one rotation for both spins, and exact derivatives of polynomials. No multiplier.
- *Controls inside the program:* 17 factors, each set to zero, doubled and with the opposite sign; the UHF form of the energy correction; one spin alone. *Order:* four ratios of exact differences at residuals of $2^{-20}$ and $2^{-21}$ of the coupling show first and second order; they are no identities.
- *Mutations.* 47 changed copies, each with one change in a factor, sign, spin, space, transposition or matrix of the equations or of the reference. 46 end with status 1, and each of the nine transformations fails in at least one of them. One passes because it is no fault: it takes the arbitrary rotations inside the classes out of the reference, on which nothing depends. A copy with another symmetric choice for the closed–virtual block of [`RSP-EQ-015`](../formulation/gradients/rohf-response.md#rsp-eq-015) had passed the first version; a check of what the projection takes off was added.
- *Not shown:* larger models, three open orbitals, degenerate levels at a cut, rounding, the size of the second-order errors of the corrected energy.

<a id="oracle-b2"></a>
### Independent verifier, part B2

Written on 2026-12-27, reviewed by a second agent and corrected after a judgement by a third; accepted by the owner on 2026-12-30. The C++ code was written after it.

[`mp2_gradient_rohf.py`](../../tools/reference/mp2_gradient_rohf.py), run by `mp2-gradient-oracle.py --part rohf`, written **before** the C++ code from the formulation, the derivation and this plan. It writes [`rohf-response.json`](../../modules/response_gradient/tests/data/rohf-response.json); its header documents the format. It takes numbers, matrices, integrals, the iteration, both ways to $D^{(0)}$ and $\Theta$ and the construction of exact models from the verifiers of parts A and B. The response has two ways of its own; neither contains one of the equations [`RSP-EQ-013`](../formulation/gradients/rohf-response.md#rsp-eq-013) to [`RSP-EQ-017`](../formulation/gradients/rohf-response.md#rsp-eq-017):

| | Changes of functionals | Conditions in turned orbitals, 200 digits |
| --- | --- | --- |
| Core | $\mathcal J+2\sum D_{mi}f_{mi}$ has no slope along a rotation of the semicanonical orbitals of one spin at a fixed determinant; linear system with unit perturbations | $\mathcal X-\mathcal X^{T}=0$ of one spin for each pair of a frozen and an active orbital, in orbitals turned at random inside the frozen, active and virtual spaces, where $f$ is not diagonal |
| $\mathbf y$ | Minus half the slope of the same functional along the common rotation of $r$ and $p$, amplitudes and core multipliers fixed, without the Hartree–Fock energy | $-\tfrac12$ of the antisymmetric part of $\mathcal X_{\mathrm c}$ made with $D'$, **without** the reference term $2F^{\sigma}C^{\sigma}n^{\sigma}$, which counts at a residual; summed over **both** spins for every pair |
| $\hat f^{\sigma}$ | Among all pairs of symmetric matrices with $\mathbf g=0$ the one closest to $\check f^{\sigma}$ in the sum of the squares of all elements, by elimination with constraints | The conditions, shared equally by the spins of a pair, taken off |
| $\mathbf A$ | Half of the second derivatives of the Hartree–Fock energy with $\hat f-\check f$ added as fixed operators, for $Ce^{\kappa}$, from the expansion of the densities; in exact models also from operators on determinants | Change of $\mathbf g$ along a rotation of the common orbitals, which are turned at random inside their classes |
| $\mathbf z$, $N_A$, signs | Elimination, pivots | Eigenvectors |
| $\mathcal X$ | One change of every single coefficient, dropped modes included | [`RSP-EQ-002`](../formulation/gradients/orbital-response.md#rsp-eq-002) in turned orbitals with antisymmetric integrals |

At a residual the symmetry of the generalized matrix is no condition for $\mathbf z$; the verifier checks [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118) there. The projected $\hat f^{\sigma}$ is written and enters $\mathbf A$ alone, and through it the products with $\mathbf A$, its eigenvalues, $N_A$ and $\mathbf z$. Everything else is formed with the physical $F^{\sigma}$.
Both ways share $h$, the integrals, $S$, orbitals, $D^{(0)}$, $\Theta$, the lists of columns and pairs, elimination, the function for Fock matrices, and the definitions [`RSP-EQ-007`](../formulation/gradients/orbital-response.md#rsp-eq-007) and [`RSP-EQ-008`](../formulation/gradients/orbital-response.md#rsp-eq-008). The equations of the [formulation](../formulation/gradients/rohf-response.md) in their own form are a third calculation; they are compared with the results and carry the scales.

The slopes of the first way are formed for the terms with $D$; for the terms with fixed amplitudes $\Theta$ is their derivative and is used as it is.

*Models.* 23 exact ones over nonorthogonal functions, in fractions, and 3 numerical ones with 200 digits, which is the working precision and no number of correct digits.

- Stationary: (3,1) in five orbitals with no core, one frozen orbital of each spin, an alpha core alone, and an alpha core with equal active levels, occupied and virtual; (4,2) in six with one frozen orbital of each spin and with the two lowest of alpha and the lowest of beta; (4,1) in six with three open orbitals; (2,0) without closed and (4,2) without virtual orbitals; (2,1) with one frozen orbital of each spin, where only singles exist; (2,1) with one negative eigenvalue; (3,2) in five with a core and one dropped mode; (4,2) in five with one virtual orbital of alpha and two dropped modes.
- With a residual: (3,2) in five with a core, every condition missed by $\tfrac14$ to $\tfrac34$ hartree; (3,1) with an alpha core, by 0.01 to 0.03, for the bilinear test; (2,1) with an alpha core and a dropped mode; (2,0) without closed and (4,2) without virtual orbitals, where one kind of condition exists; (2,1) with every electron frozen.
- Closed shells with the determinants of `rhf-core`, `rhf-dropped` and `rhf-residual` of [`response.json`](../../modules/response_gradient/tests/data/response.json), named by the member `partner`, with common orbitals turned inside both classes; (2,2) in two orbitals, without unknowns.
- Numerical: `scf-rohf-dropped` and `scf-rohf-degenerate` of part A, unchanged, and a solution (2,1) that is no minimum. `scf-rohf` of part A and a numerical (4,2) model with cores of two and one orbital serve the differences of energies alone, to keep the file below 1 MB.
- The case of the exact program whose core is not the lowest is left out: it violates [RSP-AS-003](../derivations/gradients/orbital-response.md#rsp-as-003), and the library must refuse it. Frozen orbitals are the lowest here, but in most models not the first columns.

*Written:* the inputs with $D^{(0)}$ and $\Theta$; $C$, $U^{\sigma}$, $C^{\sigma}$, $P^{\sigma}$, $F^{\sigma}$, $f_{ia}$, $\hat f^{\sigma}$; $D_{mi}$, $\mathbf g$, $\mathbf y$, $\mathbf A$, $\mathbf z$; the number of negative eigenvalues, the smallest magnitude of an eigenvalue, $N_A$; two vectors of integers, their products with $\mathbf A$, and the value [`RSP-EQ-117`](../derivations/gradients/rohf-response.md#rsp-eq-117) for them; $D$ over AOs, $\Omega$, $\mathcal M$; the energies, $E_{\mathrm{rc}}$ without nuclear repulsion; the scales of the [budgets](#budgets-b2).

*Who forms the budgets.* As in [part B](#oracle-b): the file has what follows from the numbers of a model and the rounding unit, with $\delta z=N_A[\sigma+e(\max x_y+x_A\max\lvert\hat z\rvert)]$ and $e\,x+w\,\delta z$ for each element. The C++ test adds $\sigma$, $\max\lvert\hat z\rvert$, $2\sigma$ on the pairs of `asymmetry`, and the sums of two budgets, for a closed shell with the scales of its partner in `response.json`.
`asymmetry` and `spaces` have no factor $w$, since the test compares two numbers of the same run. Not in the file and formed by the test: scales for other vectors than the two of the file, for the $\hat{\mathbf z}$ of a run that did not end with success, for turned common orbitals, and for molecules.

*What the test makes itself from these models.*

- Permuted cores: a permutation of the occupied columns of a spin changes neither the results nor the scales over functions and over common orbitals; those with an index of these orbitals are permuted. The verifier shows this for the **reversed** order at the $\mathbf z$ of the file, for $\mathbf y$, $\mathbf g$, $D$, $\Omega$, $\mathcal M$, their correlation parts, the energy correction and $\mathcal X-\mathcal X^{T}$ with their $x$ and $w$. It does not solve again and does not compare $D_{mi}$ or $\hat f$. A frozen orbital in the middle stays where it is, as in `rohf-3-1-core`; the test must use a permutation that moves a frozen column.
- No correlation part: $D^{(0)}=\Theta=0$ in the models with a residual, budget `reference`.
- Views that must be refused, among them the core that is not the lowest.
- Order of the energies: `rohf-4-2-core` with a $\boldsymbol\kappa$ that is chosen in advance and for which **both** leading coefficients, that of $E_{\mathrm{raw}}$ and that of $E_{\mathrm{rc}}$, are not zero; $\boldsymbol\kappa=0$ or another special choice has no order. Closed shell: `rohf-closed`, `rohf-closed-dropped` with their partners.
- A warning of negative curvature may appear for `rohf-indefinite` and `scf-rohf-indefinite`; no test demands that it is seen or absent there.

<a id="fixture-limits-b2"></a>
*What the fixture cannot test,* in any type: the gate on $\epsilon_i-\epsilon_m$, the action of the preconditioner, since every positive $M$ leads to the same solution, wrong or missing views, the steps, thresholds and outcomes of the solver, a response that was solved badly, error texts and statuses, warnings. These need the [tests](#tests-b2) made for them.

*Checks of the program.*

- Both ways agree to 180 digits in every number of every model but one: the smallest magnitude of an eigenvalue comes from the second way alone and is confirmed by counting eigenvalues on both sides of it.
- The order of the pairs, which both ways, the formulas and the reader of the file take from one list, is compared with a list sorted by class, lower and upper orbital, and with the number of pairs.
- $\mathbf A=\mathbf A^{T}$, $\mathbf A\mathbf z=\mathbf y$; [`RSP-EQ-012`](../formulation/gradients/rohf-response.md#rsp-eq-012) to [`RSP-EQ-019`](../formulation/gradients/rohf-response.md#rsp-eq-019) in their own form, the elements [`RSP-EQ-017`](../formulation/gradients/rohf-response.md#rsp-eq-017) from integrals over orbitals; [`RSP-EQ-117`](../derivations/gradients/rohf-response.md#rsp-eq-117); [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118) for every element at $\mathbf z$ and at another vector; the summed matrix symmetric at stationary determinants; $\Theta+2fD'$ symmetric inside the spaces of each spin; $\mathcal M$ along every dropped mode. Exact in exact models.
- A closed shell against the RHF way of part B: $\mathbf A$ twice as large in the same orbitals; at a stationary determinant half the $\mathbf z$ and the same $D$, $\Omega$, $\mathcal M$; at a residual a $D$ that differs by more than $10^{-3}$.
- Levels equal to $10^{-180}$ or different by $10^{-6}$; the repetition with 240 digits; every scale as it is written against a second derivation with whole matrices, in binary64, with the allowances of part B; the start of the scales against part A, singles included; the formulas with 24 and 53 bits against the budgets. This last test uses at most $6\cdot10^{-4}$ of a budget.

`--check FILE --part rohf` builds the inputs again, repeats the way with turned orbitals from the numbers of the file to 180 digits, evaluates all relations, and requires the same text of every scale and the same type and shape of every member. The scales are formed again in binary64 and, for a block in which this can decide a sixth digit, with 200 digits. A digit is taken as undecided if a change of the scale by $10^{-10}$ of itself and $10^{-13}$ of the largest one of its list changes it; binary64 is off by less than $10^{-15}$ of either. This choice looks at the numbers formed and never at the file. In `rohf-two-dropped` three factors $w$ have an exact 5 as their seventh and last digit, and binary64 rounds them down; the generation tests that the check refuses them. `--compare` generates everything and compares the bytes. The output of `--model` is for inspection; both options need a file with all models.

*Differences of energies*, `--part rohf --differences`, no fixture; every experiment is a task of its own:

| Experiment | Required | Found |
| --- | --- | --- |
| $\mathbf A$ against half the second differences of the functional with the fixed operators, coordinates $\kappa$ of $Ce^{\kappa}$, 40 digits, step $10^{-10}$, second order; all 27 models with unknowns | $10^{-17}$ hartree | at most $2.8\cdot10^{-19}$ |
| The same without the operators, three classes at a residual: another matrix | more than $10^{-3}$ | 0.015 to 0.38 |
| Derivative of the energy against differences with orbitals optimized again, 40 digits, five numerical models, two directions each | $10^{-26}$ hartree | at most $3.7\cdot10^{-28}$ |
| Orbitals turned by $2^{-60},2^{-61},2^{-62}$: errors of $E_{\mathrm{raw}}$ and $E_{\mathrm{rc}}$; `rohf-4-2-core` and the five numerical models | ratios $2\pm0.01$, $4\pm0.01$ | 2 and 4 to eight digits |
| Two closed shells turned in this way, the largest element of $D$: ROHF minus RHF; ROHF minus the same without singles | ratios $2\pm0.01$, $4\pm0.01$ | 2 and 4 to eight digits |

*Results of 2026-12-27.* 26 models, 879,321 bytes; equal bytes with one and with twelve processes and on two systems (Python 3.12 with mpmath 1.2.1, Python 3.14 with mpmath 1.3.0). The generation takes about 150 s of processor time, about 20 s with twelve processes; the check 26 s with one process and 7 s with four; the energy differences 34 s with twelve. The repetition uses at most $5\cdot10^{-48}$ of what is allowed for quantities with a budget and $4\cdot10^{-43}$ for the others.

*Width of the budgets*, with $\sigma=0$: the largest budget of an element of $\Omega$ over the models, in `rohf-unequal-cores`, is $8.6\cdot10^{5}$ hartree in binary32, $1.6\cdot10^{-3}$ in binary64, $1.4\cdot10^{-21}$ in binary128, $1.3\cdot10^{-64}$ with 256 and $1.1\cdot10^{-141}$ with 512 bits. That is about 50 times the width of part B, from longer products and larger integrals. In binary32 most comparisons find gross faults only.

*Faults.* 93 copies of the program with one fault each, planted by the author, are all found when all models are run: with the final program 82 by the generation and 11 by `--check` of the unchanged program. 11 faults in the experiments and in what they use are found by `--differences`. Three had passed the first version of the generation, and a control was added for each: common orbitals of a closed shell that are canonical, the wrong partner of a closed shell, a fixed point with too few bits. Six further changes were no faults: they change no result, among them equal weights for the elements in the projection and the transposed $\mathbf A$.
Of 30 changes that the reviewer made to the program as it was then, 27 were found; one changes a number that nothing uses, one takes other random vectors, and one doubles a core multiplier in a model without a core. A fault common to both ways, the reversed order of the pairs for three open orbitals, had passed everything. It is found now, by `rohf-three-open` alone. Of ten further faults in the new and changed controls all are found: other orders and counts of the pairs and classes, four ways to spoil the choice between 53 bits and 200 digits (by `rohf-two-dropped` alone), and wrong factors $w$.
Some faults are found by few models: the physical $f$ in $\mathbf A$ and a wrong sign of the fixed operators by the four with three classes and a residual; half the energy correction by the six with a residual and a correlation part; the closed-shell faults by the three with a partner.
In five models each kind of member was replaced in turn by another JSON type, another spelling, another last digit, a shorter or a longer list: 9,936 records, all refused.

*Not visible to it:* a common error in the definitions, in the lists of columns that both ways use, or in the reading of the budgets; the choice of [`RSP-EQ-015`](../formulation/gradients/rohf-response.md#rsp-eq-015) itself, which the plan states for both ways; larger models; complex orbitals; a singular $\mathbf A$; labels of species.

<a id="oracle-b2-review"></a>
*Review and judgement, 2026-12-27.* Before reading the program the reviewer calculated five models in fractions with a program of its own, then all 23 exact ones: every value of $D_{mi}$, $\mathbf g$, $\hat f$, $\mathbf y$, $\mathbf A$, $\mathbf z$, $D$, $\Omega$, $\mathcal M$ and of the energies is equal. For the 22 of them with a gap it propagated $\mathbf y$, the product with the first vector, the norm, $D$, $\Omega$ and $\mathcal M$ with their $w$ by a program of its own and found the same six digits. The three numerical determinants were not optimized a second time by it.
It found one real gap: `--check` accepted three digits of binary64 changed together, because the text of the file decided whether 200 digits were used. Smaller ones: an experiment without content that reported success, two tracebacks for malformed files, no control of the order of the pairs, statements of the texts that went too far, and an order of the propagation that left open which orbitals are meant. All are closed. No number and no byte of the fixture changed. The judge calculated all results of the 25 models with a gap once more in binary64 from the inputs of the file, by a third program without code of the verifier, and from it the table of [visible faults](#visible-b2).

<a id="budgets-b2"></a>
### Budgets of part B2

$\gamma$ and $L$ are taken from the semicanonical levels of both spins. $\delta U=e\lvert U\rvert$ for matrices of the fixture. All else as in [part B](#budgets-b).

<a id="scales-b2"></a>
*Order of the propagation,* fixed on 2026-12-27 before the C++ code. Reading of the rules, data and errors are those of [part B](#scales-b). It is one natural order of the products and not the only one that the design allows; another one gives other budgets. The [verifier](#oracle-b2) and a test that forms the scales itself use this one.

- $C^{\sigma}$ stands for the orbitals of a spin in all steps taken over from part B, $P^{\sigma}$ included. Its error is $e\lvert C^{\sigma}\rvert$ and is **not** formed from those of $C$ and $U^{\sigma}$. The common orbitals $C$, with the error $e\lvert C\rvert$, occur only where a step below names them. The zeros of $U^{\sigma}$ between the spaces have no error.
- $P^{\sigma}=C^{\sigma}_{\mathrm{occ}}C^{\sigma T}_{\mathrm{occ}}$ is formed here for its error; this is no instruction for the program, which takes the saved $P^{\sigma}$. The common occupied columns give the same $P^{\sigma}$, but other errors.
- $n^{\sigma}$ selects the occupied columns and is no product. $F^{\sigma}$, $f^{\sigma}$ are the physical matrices in every step; $\hat f^{\sigma}$ occurs in step 4 alone.
- $K$, $L$, $M$, $\gamma$ are taken over both spins. $A_D$ has besides the products with singles of [part A](#budgets-a), all indices **active**, with $b_{ia}=(\lvert f_{ia}\rvert+\theta_0)/\lvert\epsilon_i-\epsilon_a\rvert$ and $b_{0,ia}=M/\lvert\epsilon_i-\epsilon_a\rvert$: $\sum_a(b_{0,ia}b_{ja}+b_{ia}b_{0,ja})$ for two occupied orbitals $i,j$, $\sum_i(b_{0,ia}b_{ib}+b_{ia}b_{0,ib})$ for two virtual ones, and $b_{0,ia}$ between the spaces.

Every product from left to right:

1. $P^{\sigma}$ and $F^{\sigma}=h+G^{\sigma}[P]$ as in part B. $\check f^{\sigma}=(C^{T}F^{\sigma})C$. $g_{rp}$ is the sum of the elements $rp$ of $\check f^{\sigma}$ over $\varsigma(rp)$. In $\hat f$ the elements $rp$ of a pair vc are $\pm\tfrac12(\check f^{\alpha}_{rp}-\check f^{\beta}_{rp})$ with half the sum of both errors, not an error carried on through $g_{rp}$; for vo in alpha and oc in beta they are exact zeros. Only here the element $pr$ is a copy of $rp$. All other elements are those of $\check f^{\sigma}$, each triangle with its own errors.
2. $f^{\sigma}$ is made from the levels and $f_{ia}$, each with $\delta\epsilon$; its other elements are exact zeros. $B=C^{\sigma T}\Theta^{\sigma}$, $D_{mi}=D_{im}=(B_{mi}+2\sum_af_{ma}D^{(0)}_{ai})/b$ with the $b$ and $\delta b$ of part B. $D'$ is $D^{(0)}$ with these elements.
3. $y^{\sigma}_{ai}=\tfrac12(B_{ia}-B_{ai})-(fD'-D'f)_{ai}-g^{\sigma}[D']_{ai}$ with $g^{\sigma}[D']$ of part B in $C^{\sigma}$. $y^{\sigma}$ has this block alone, its other elements are exact zeros. $y_{rp}=\sum_{\sigma\in\varsigma(rp)}\bigl((U^{\sigma}y^{\sigma})U^{\sigma T}\bigr)_{rp}$.
4. $\mathbf A\mathbf v$: $(\hat f^{\sigma}Z^{\sigma}-Z^{\sigma}\hat f^{\sigma})_{rp}$ over both spins and $\bigl((C^{T}G^{\sigma}[(CZ^{\tau})C^{T}])C\bigr)_{rp}$ over $\varsigma(rp)$, with the common $C$. Norm of $\delta\mathbf A$ and residual as in part B; for the residual $C$, $\hat f$, the integrals, $\mathbf y$ and $\hat{\mathbf z}$ have no error.
5. $D=D'$ except for the two blocks between the spaces: $D_{ai}=D_{ia}=D^{(0)}_{ai}+\bigl((U^{\sigma T}Z^{\sigma})U^{\sigma}\bigr)_{ai}$, the element with the virtual row for both. Then step 5 of part B from its second half on: $(C^{\sigma}D)C^{\sigma T}$ and $G[D]$ from this matrix.
6. $\mathcal X_{\mathrm c}$, $\Omega$ and $\mathcal M$ are steps 6 to 8 of part B with this $D$, with $C^{\sigma}$ and the physical $F^{\sigma}$, one spin after the other.
7. For [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118): $\mathcal X=\mathcal X_{\mathrm c}+2(F^{\sigma}C^{\sigma})n^{\sigma}$, $\sum_{\sigma}\bigl(U^{\sigma}(C^{\sigma T}\mathcal X)\bigr)U^{\sigma T}$ with the product in the inner parentheses first, minus its transpose.
8. Inside the spaces: $T=B+2fD'$, then $T-T^{T}$.
9. $2\sum zg$ with the errors of $g$ from step 1.

The commutators with which the matrices of steps 7 and 8 are compared are evaluated by the test with guard digits from the numbers of the run; the allowance stands on the side of these matrices, as in the table.

*Factors $w$ of $\delta z$:* steps 5, 6 and 9 with $e=0$ and the error 1 of every $z_{rp}$ of a pair, in both triangles of $Z$ and also where $z_{rp}=0$. The rows of steps 7 and 8 have none.

| Comparison | Budget | Kind and reason |
| --- | --- | --- |
| $D^{\sigma}_{mi}$, $\mathbf y$, $\hat f^{\sigma}$, $\mathbf g$ | Propagated through [`RSP-EQ-012`](../formulation/gradients/rohf-response.md#rsp-eq-012) to [`RSP-EQ-015`](../formulation/gradients/rohf-response.md#rsp-eq-015); direct scale of the divisor as in part B | Rounding |
| Product $\mathbf A\mathbf v$ against the elements [`RSP-EQ-017`](../formulation/gradients/rohf-response.md#rsp-eq-017), random $\mathbf v$ | Propagated | Rounding |
| $\mathbf u^{T}(\mathbf A\mathbf v)-\mathbf v^{T}(\mathbf A\mathbf u)$, random vectors, determinants with a residual of order $10^{-2}$ | Sum of the propagated errors of both products, weighted with $\lvert\mathbf u\rvert$ and $\lvert\mathbf v\rvert$. The two scalar products are summed by the test with guard digits | Rounding. Without the projection it has the value [`RSP-EQ-117`](../derivations/gradients/rohf-response.md#rsp-eq-117), which is tested too |
| $\mathbf z$ against elimination; $s_z$ against $\sigma$ | Rows of part B | |
| $D^{\sigma}$, $\Omega$, $\mathcal M$, $E_{\mathrm{rc}}-E_{\mathrm{raw}}$ in AOs | Propagated from $\delta z$ | Rounding and residual |
| Antisymmetric part of $\sum_{\sigma}\check{\mathcal X}^{\sigma}$ against the **commutator** of [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118) alone, with the numbers of the run, models and molecules | Propagated at the data of the run with its multiplier held fixed, plus $2\sigma$ on the pairs | The value contains the SCF residual. The residual of the response equation is left out of the value and is the allowance $2\sigma$; a comparison with the whole equation would have no such allowance |
| Antisymmetric part (matrix minus transpose) of $\Theta^{\sigma}+2f^{\sigma}D'^{\sigma}$ inside the occupied and inside the virtual space, frozen–active pairs included, against $2[\delta^{\sigma},D'^{\sigma}]$ there with the numbers of the run. Here $\delta^{\sigma}$ equals $f^{\sigma}-\epsilon^{\sigma}$ inside each space and is zero **between** the spaces before multiplication, as below [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118) | Propagated through $\Theta+2fD'$ and its transpose by the rules of part B from $\delta\Theta$, $\delta f$ and the $\delta D'$ of the first row; the errors of the two elements are added | Rounding, at every residual, of **first** order in $e$ also where $\Theta$ is zero and singles alone act |
| Closed shell given as ROHF against RHF, determinant stationary in the precision of the fixture: $D$ over AOs in the sum, $\Omega$, $\mathcal M$ | Sum of the budgets of both | |
| All electrons frozen or no correlation part, any residual: $\Omega$ against that of `hf_gradient` | Row of part B | |
| Order of the energies: (4,2) in six orbitals with one frozen orbital of each spin, MPFR(256), common orbitals turned by $\exp(-\theta\kappa)$, $\theta=2^{-60},2^{-61},2^{-62}$ | For each halving $E_{\mathrm{raw}}-E$ in the ratio $2\pm0.01$, $E_{\mathrm{rc}}-E$ in the ratio $4\pm0.01$ | [`RSP-EQ-119`](../derivations/gradients/rohf-response.md#rsp-eq-119); $\kappa$ chosen before, on nonzero coefficients of both |
| Closed shell turned in the same way, the element of $D$ over AOs that is largest at the first $\theta$: ROHF minus RHF; ROHF minus the same with the singles taken out of $D^{(0)}$ | Ratios $2\pm0.01$ and $4\pm0.01$ | [`RSP-EQ-120`](../derivations/gradients/rohf-response.md#rsp-eq-120) and the text below it |

<a id="tests-b2"></a>
### Tests of the ROHF response

- *Fixture* in four types and MPFR with 512 bits, all 26 models of the [verifier](#oracle-b2), among them unequal cores of the lowest orbitals. [None is left out](#needed-b2) in any type. For cores whose columns are not the first, levels, columns, rotations and index lists of such a case are permuted together inside the occupied space; the result over AOs is the same within the sum of both budgets. Views with a wrong class count, a missing rotation, summed densities: refused. A hand-made view with a frozen level above an active one: `internal_error`; the gate is not loosened for it.
- *Molecules*, dense $\mathbf A$ from the elements and its eigenvalues in binary128 against the program in binary32 and binary64: NH2 and CH2 ($^3B_1$) at bent geometries without symmetry, O2 with two open orbitals, the nitrogen atom with three open orbitals, each with and without a core; water given as ROHF.
- *Preconditioner.* The routine alone, on small blocks: its action against $\sum_k\mathbf w_k\mathbf w_k^{T}/\max(\lvert\lambda_k\rvert,m_0)$ with the levels $\lambda_k$ and vectors $\mathbf w_k$ of the matrix $1\otimes h_{\mathrm u}-h_{\mathrm l}\otimes1$, formed and diagonalized as a whole. Operators of two kinds of pairs that do not commute in the class they share, levels on both sides of $m_0$, equal levels, levels in the wrong order, a turned basis. Budget: the propagated rounding of the action. Symmetry and positive sign of $M^{-1}$ are tested as well, but neither they nor the solution show wrong vectors, since every positive $M$ leads to the same solution. In the response, for **regular** systems only: the same $\mathbf z$ for two values of $m_0$ and, turned back, for turned orbitals inside the classes of $C$, each within the row for $\mathbf z$. For a singular matrix the solution may depend on $M$.
- *Singular case.* OH ($^2\Pi$) with a bond of 1.85 bohr, 6-31G: null vector found in the space of **all** pairs and compared with the part of the turn of all orbitals about the axis that lies in this space; its weights in the pairs vc, vo and oc are recorded. A large part in oc is expected, but no kind of pair is excluded, since the closed and the open $\pi$ orbital have different radial parts. All tests of the [singular case](#solver-tests) of part B with the conditions $\mathbf g$; one derivative for all solutions is required under the conditions of the [formulation](../formulation/gradients/orbital-response.md#singular-response) alone. The same for CH ($^2\Pi$) with one $\pi$ electron, where only the pairs vo take part, because no other $\pi$ orbital is occupied.
- *Indefinite case, three separate tests on Li3*, 6-31G* with Cartesian d functions, geometry of [Lauderdale et al.](../references/bibliography.md#lauderdale-1992): (1) symmetric determinant, dense eigenvalues with their signs, solution against elimination; (2) the same matrix with a multiple $10^{-4}$ of the lowest eigenvector added to $\mathbf y$: solved, and the flag for negative curvature is recorded; (3) one nucleus displaced by 0.01 bohr out of the symmetry, SCF from the orbitals of (1): convergence, overlap of the occupied spaces and the eigenvalues found are **recorded**. No outcome of (3) is a condition.
- *Symmetry on and off:* as in part B, with O2 and NH2; a conjugate pair of species with singles between different rows, in the model of the [ROHF energy](mp2.md#rohf-symbolic).
- *Limits of the type,* finite factors with a sum that overflows, texts and order of errors, both warnings: as in part B.
- *Unchanged:* the outputs of part B for RHF and UHF bit for bit, and all programs.

<a id="calibration-b2"></a>
**Open calibrations of part B2** ([made](#part-b2-calibration) on 2026-12-28), measured for each run and summarized there: $m_0$ for the three kinds of pairs, steps for 0.01, 0.03, 0.1, 0.3 and 1 hartree on the molecules above; the residual that each type reaches; the resolution $\tau_{\mathrm S}/m_0$ with OH (zero), CH (zero) and Li3 (known negative); $r_{\mathrm F}$ against the residual of the SCF, whose definitions differ. One value of $m_0$ for all methods is kept unless a case needs more than twice the steps of its best value.

<a id="mutations-b2"></a>
### Mutations of the code, part B2

| Fault | Found by |
| --- | --- |
| The term with $f_{ma}$ missing in $D_{mi}$, or without its factor 2; core of alpha used for beta | Fixture; antisymmetric part inside the spaces |
| Commutator missing in $\mathbf y$; formed with $D^{(0)}$ in place of $D'$; with $\epsilon$ in place of $f$ | Fixture |
| Commutator in the product summed over the spins of the pair only; two-electron part summed over both spins for every pair | Product against elements |
| $U^{\sigma}$ and its transpose exchanged, in $\mathbf y$ or in $D$ | Fixture |
| $Z$ replaces the singles in $D_{ai}$; singles counted twice | Fixture |
| Physical $f$ in the matrix; projection with the plus sign; projected $f$ used in $\mathbf y$, $\Omega$ or the correction | Bilinear test; determinants with a residual |
| $2\sum D_{ai}f_{ai}$ as the correction; a pair vc counted for one spin | Order of the energies; fixture |
| $\Omega$ from the table of blocks of UHF | Fixture |
| One set of vectors for both kinds of pairs of a class; signed differences in $M$; the identity in place of $M^{-1}$ | Action of the preconditioner on small blocks |
| Projection taken for the average with the transpose; gate on $\epsilon_i-\epsilon_m$ left out or compared in magnitude | Determinants with a residual; refused view |
| Closed shell handed to RHF | Closed shell at a residual |

<a id="visible-b2"></a>
*What the budgets can see.* Each row is one change of the equations, evaluated in binary64 with the inputs of the fixture and carried through all later steps, with $\mathbf A\mathbf z=\mathbf y$ solved again. Its largest effect is divided by the budget $e\,x+w\,\delta z$ of the element, with $\sigma=0$ and the $\mathbf z$ of the file in $\delta z$. Compared are $D_{mi}$, $\mathbf g$, $\mathbf y$, $\hat f$, both products $\mathbf A\mathbf v$, $\mathbf z$, the lower triangles of $D$ and of the whole $\Omega$, the energy correction, and the whole $\mathcal M$ if a mode is dropped.
"Models" counts those of the 25 with a gap in which an element exceeds its budget. The ratios grow in the wider types as in binary64. No production code was run: a real run has $\sigma>0$ and wider budgets, so that a ratio near one promises nothing.

| Change | Model with the largest ratio | binary32 | Models | binary64 | Models |
| --- | --- | ---: | ---: | ---: | ---: |
| Term with $f_{ma}$ missing in $D_{mi}$ | `rohf-singles-only` | 730 | 13 | 3.9e11 | 13 |
| The same term without its factor 2 | `rohf-singles-only` | 370 | 13 | 2.0e11 | 13 |
| Frozen columns of alpha, as far as beta occupies them, also for beta; a multiplier that is then not formed is zero | `rohf-4-2-core` | 19 | 4 | 1.0e10 | 4 |
| No commutator in $\mathbf y$ | `rohf-dropped-residual` | 20 | 9 | 1.1e10 | 20 |
| Commutator in $\mathbf y$ with $D^{(0)}$ for $D'$ | `rohf-singles-only` | 0.30 | 0 | 1.6e8 | 13 |
| Commutator in $\mathbf y$ with $\epsilon$ for $f$ | `rohf-dropped-residual` | 2.0 | 1 | 1.1e9 | 20 |
| Commutator in $\mathbf A$ over the spins of the pair alone | `rohf-indefinite` | 30 | 17 | 1.6e10 | 18 |
| Two-electron part of $\mathbf A$ over both spins for every pair | `scf-rohf-indefinite` | 140 | 22 | 7.3e10 | 22 |
| $U^{T}y^{\sigma}U$ for $Uy^{\sigma}U^{T}$ in $\mathbf y$ | `rohf-no-closed-residual` | 26 | 17 | 1.4e10 | 23 |
| $UZU^{T}$ for $U^{T}ZU$ in $D$ | `rohf-indefinite` | 1.4 | 3 | 7.7e8 | 23 |
| $Z$ replaces the singles in $D_{ai}$; or singles twice, the same size | `scf-rohf-degenerate` | 10 | 2 | 5.6e9 | 20 |
| Physical $\check f$ for $\hat f$ in $\mathbf A$ | `rohf-all-frozen` | 25 | 3 | 1.3e10 | 4 |
| Average of that matrix with its transpose | `rohf-all-frozen` | 13 | 3 | 7.0e9 | 4 |
| $\pm\tfrac12(\check f^{\alpha}+\check f^{\beta})$ for vc in $\hat f$, both signs kept | `rohf-indefinite` | 220 | 18 | 1.2e11 | 18 |
| $\hat f$ in the commutator of $\mathbf y$, not in $D_{mi}$ | `rohf-dropped-residual` | 1.5 | 1 | 7.9e8 | 6 |
| $\hat f$ for $F$ in all of $\Omega$, carried to AOs with $SC$ | `rohf-no-closed-residual` | 7.1e-4 | 0 | 3.8e5 | 6 |
| The same in $\mathcal M$ | `rohf-dropped-residual` | 0.012 | 0 | 6.4e6 | 1 |
| $\hat f$ in the correction, which is then zero | `rohf-no-closed-residual` | 2.7 | 2 | 1.5e9 | 6 |
| $2\sum D_{ai}f_{ai}$ as the correction | `scf-rohf-degenerate` | 290 | 14 | 1.6e11 | 20 |
| Correction with $\check f^{\alpha}$ alone for vc | `rohf-indefinite` | 19 | 6 | 1.0e10 | 18 |
| Half the correction | `rohf-no-closed-residual` | 1.4 | 1 | 7.4e8 | 6 |
| [Table of blocks](../formulation/gradients/orbital-response.md#rsp-eq-007) for $\Omega$, averaged over both triangles inside the active and the virtual orbitals | `scf-rohf-degenerate` | 1.03 | 1 | 5.5e8 | 20 |
| Occupied columns alone in $\mathcal M$ | `rohf-dropped-residual` | 0.018 | 0 | 9.7e6 | 5 |
| $SCf^{\sigma}C^{T}S$ for $F^{\sigma}$ in $\mathcal M$ | `scf-rohf-dropped` | 0.13 | 0 | 7.1e7 | 5 |
| Closed shell handed to RHF: $D$ in the sum of the spins, against the sum of both budgets | `rohf-closed-residual` | 0.026 | 0 | 1.4e7 | 1 |
| The same: $\Omega$ | `rohf-closed-residual` | 1.8e-4 | 0 | 9.6e4 | 1 |

- *Invisible in binary32:* the commutator with $D^{(0)}$; the projected matrix in $\Omega$ and in $\mathcal M$; both faults of $\mathcal M$; the closed shell handed to RHF, in $D$ and in $\Omega$. *At the limit there,* below a ratio of 3: the commutator with $\epsilon$, $U$ and its transpose exchanged in $D$, the projected matrix in $\mathbf y$ and in the correction, half the correction, the table of blocks. Binary64 finds every one, by a factor of at least $9\cdot10^{4}$ in the best model.
- *Bilinear test* with the two vectors of the file and the physical $\check f$: in `rohf-small-residual`, the model of the plan for it, the value 0.96 is 0.0075 of the budget in binary32 and $4.0\cdot10^{6}$ times the budget in binary64. In binary32 it is above the budget in `rohf-dropped-residual` alone, by a factor of 1.9. In that type the comparison of the products has to find this fault.

<a id="needed-b2"></a>
*Models that the C++ test must not leave out,* in no type and also not for the time that they take:

| Models | What they alone show |
| --- | --- |
| `rohf-residual`, `rohf-small-residual`, `rohf-dropped-residual`, `rohf-all-frozen` | The physical $\check f$ in $\mathbf A$ and the average with the transpose: three classes and a residual. With two classes both are no fault |
| These without `rohf-all-frozen`, with `rohf-no-closed-residual`, `rohf-no-virtual-residual`, `rohf-closed-residual` | The energy correction and the projected matrix in a wrong place |
| `rohf-dropped-residual` | The projected matrix in $\mathcal M$; in binary32 the commutator with $\epsilon$ or $\hat f$ |
| `rohf-4-2-core`, `rohf-unequal-cores`, `rohf-dropped`, `rohf-residual` | The core of alpha used for beta |
| `rohf-dropped`, `rohf-two-dropped`, `rohf-dropped-residual`, `rohf-closed-dropped`, `scf-rohf-dropped` | $\mathcal M$ |
| `rohf-closed-residual` | The closed shell handed to RHF |
| `rohf-three-open` | An order of the pairs or a count that is wrong for three open orbitals only |
| `rohf-indefinite`, `scf-rohf-indefinite` | Negative eigenvalues |
| `scf-rohf-degenerate` | In binary32 the table of blocks |
| `rohf-closed-no-virtual` | No unknowns |

| Item before the code of part B2 | State |
| --- | --- |
| Notation, references | [Symbols](../formulation/notation.md#m10-rohf-response-notation), [bibliography](../references/bibliography.md#m10-gradient-references) |
| Notes, derivation, formulation, IDs | [Notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison), [derivation](../derivations/gradients/rohf-response.md), [formulation](../formulation/gradients/rohf-response.md), [registry](../provenance/equation-id-registry.tsv) |
| Assumptions | [RSP-AS-005 to 007](../derivations/gradients/rohf-response.md#assumptions) |
| Verification strategy, independent oracle | This part; the [verifier](#oracle-b2) with its fixture, 2026-12-27, [reviewed and judged](#oracle-b2-review) by AI agents. CTest `rohf-response-reference` runs its `--check` |
| Review of the documents | By an AI agent, 2026-12-27; findings judged and entered by another. No human review |
| Acceptance by the owner | 2026-12-30 |

Part B2 is accepted when every row is met or its failure is explained and decided, the calibrations are recorded, and all outputs are unchanged. Gradients of ROHF are part C.

<a id="part-b2-results"></a>
### Part B2: results (2026-12-28)

The [response of ROHF](../design/mp2-gradients.md#rohf-response) is implemented as designed, in the module and the function of part B; what the design had left open is entered there. Written by an AI agent, [reviewed and judged](#part-b2-review) by AI agents. **Every budget of the plan is met in every type**, on molecules with one [supplement](#part-b2-after). At this step no program used the module, so that no page of the manual changes. The host is an AMD processor, shared with other work and about twice as slow as at the time of part B.

**RHF and UHF keep their bits.** Old library (`dc11c2c`) against new, GCC Release, kernels Haswell, Zen, Sandybridge, Nehalem and Prescott: the 28 models of part B with both sums in five types and its five molecules in the binary types, symmetry on and off, with and without a core, 340 calls for each kernel. Every returned number is equal, the sign of zeros included. `scf`, `linalg` and `posthf` did not change, so that no program was run.

<a id="part-b2-shares"></a>
**Budgets.** Largest share of the budget in each type, over both sums of the Fock build, the five kernels and both compilers; 1 would be the limit.

| Comparison | binary32 | binary64 | binary128 | 256 bits | 512 bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| $D_{mi}$ | 8.8e-5 | 3.4e-5 | 1.3e-4 | 4.4e-5 | 3.1e-5 |
| $\mathbf g$ | 9.3e-5 | 1.7e-4 | 1.1e-4 | 9.3e-5 | 9.5e-5 |
| $\hat f^{\sigma}$ | 4.2e-4 | 2.6e-4 | 4.2e-4 | 2.5e-4 | 2.2e-4 |
| $\mathbf y$ | 1.4e-5 | 1.5e-5 | 1.4e-5 | 8.1e-6 | 8.1e-6 |
| $\mathbf A\mathbf v$, unit vectors included | 1.1e-4 | 1.2e-4 | 1.7e-4 | 1.1e-4 | 9.0e-5 |
| Bilinear form; with the physical $\check f$ against [`RSP-EQ-117`](../derivations/gradients/rohf-response.md#rsp-eq-117) | 8.4e-6; 4.9e-7 | 7.0e-6; 1.3e-6 | 4.9e-6; 2.6e-6 | 7.7e-6; 7.7e-7 | 1.1e-5; 1.3e-6 |
| $s_z$ against $\sigma$; the same, stopped | 3.3e-4; 3.3e-4 | 3.8e-4; 3.8e-4 | 3.3e-4; 1.3e-4 | 2.0e-4; 6.1e-5 | 3.5e-4; 3.5e-4 |
| $\mathbf z$ | 3.2e-5 | 1.2e-5 | 1.1e-5 | 6.6e-6 | 1.3e-5 |
| $\mathbf z$ with a floor of 0.01 and of 4 hartree; with turned common orbitals | 3.2e-5; 2.7e-5 | 1.2e-5; 6.3e-6 | 9.1e-6; 8.7e-6 | 4.1e-6; 1.2e-5 | 1.3e-5; 2.8e-6 |
| $D$ over functions; with turned common orbitals | 2.8e-5; 2.8e-5 | 2.9e-5; 2.9e-5 | 1.4e-5; 1.4e-5 | 1.4e-5; 1.4e-5 | 2.9e-5; 2.9e-5 |
| $\Omega$; its correlation part | 5.2e-4; 1.4e-5 | 2.6e-4; 4.2e-6 | 5.2e-4; 4.5e-6 | 2.0e-4; 1.7e-5 | 1.7e-4; 1.1e-5 |
| $\mathcal M$; its correlation part | 2.6e-6; 2.6e-6 | 1.0e-7; 1.0e-7 | 7.3e-8; 6.1e-8 | 4.0e-8; 3.9e-8 | 4.0e-8; 3.5e-8 |
| $E_{\mathrm{rc}}-E_{\mathrm{raw}}$ | 2.2e-5 | 3.1e-5 | 1.4e-5 | 1.5e-5 | 1.2e-5 |
| Antisymmetric part of $\sum\check{\mathcal X}$; any vector | 1.7e-4; 1.8e-5 | 4.0e-5; 1.4e-5 | 2.5e-5; 7.3e-6 | 2.9e-5; 1.3e-5 | 3.7e-5; 9.7e-6 |
| Antisymmetric part inside the spaces | 3.7e-5 | 3.2e-5 | 4.9e-5 | 2.7e-5 | 3.3e-5 |
| Closed shell against RHF, all quantities | 2.5e-7 | 2.0e-7 | 1.8e-7 | 5.2e-8 | 1.1e-7 |
| No correlation part: $\Omega$ against $\sum PFP$; against `hf_gradient` | 6.0e-3; 1.4e-2 | 4.0e-3; 5.4e-3 | 3.0e-3; 1.0e-2 | 2.7e-3; 5.4e-3 | 2.6e-3; 5.4e-3 |
| Reported values | 2.2e-3 | 3.0e-3 | 2.3e-3 | 1.8e-3 | 2.1e-3 |
| Molecules: $D_{mi}$; $\mathbf y$ | 5.7e-6; 8.0e-8 | 4.4e-6; 1.2e-7 | 4.2e-6; 1.3e-7 |  |  |
| $\mathbf g$; $\hat f^{\sigma}$ | 1.9e-5; 1.2e-4 | 1.8e-5; 1.7e-4 | 1.1e-5; 1.2e-4 |  |  |
| $\mathbf A\mathbf v$, unit vectors | 5.7e-5 | 8.8e-5 | 4.2e-5 |  |  |
| $s_z$ against $\sigma$ | 8.1e-5 | 3.7e-5 | 6.0e-5 |  |  |
| $\mathbf z$ against elimination | 2.5e-5 | 6.5e-4 | 9.1e-4 |  |  |
| Antisymmetric part of $\sum\check{\mathcal X}$; OH and CH: the same for $\mathbf z+\mathbf l$ | 1.1e-4; 4.0e-6 | 6.2e-3; 1.0e-3 | 6.3e-3; 5.8e-1 |  |  |
| Antisymmetric part inside the spaces | 1.3e-3 | 1.2e-3 | 6.3e-4 |  |  |
| Reported values | 1.2e-3 | 2.3e-3 | 5.2e-4 |  |  |
| OH and CH: $\lvert\mathbf l^{T}\mathbf y\rvert$; with an added component (inequality) | 1.9e-4; 9.7e-1 | 1.1e-5; 7.8e-1 | 2.3e-1; 9.5e-1 |  |  |

- *Scales.* The test forms all scales itself, in binary64, from the [order of the plan](#scales-b2). All 13,144 scales of the fixture agree with its own, in 16,344 comparisons: the 3,200 that do not depend on the type are compared for both. The allowances are those of [part B](#part-b-shares) and one more, the first of the choices below.
- *Permuted columns.* Every model runs a second time with the occupied orbitals of each spin moved on by one place, a cyclic permutation, so that every frozen column of a spin with active ones changes its number, which the test verifies. The results are compared with the same reference numbers and budgets.
- *Turned common orbitals.* The orbitals inside each class are turned by rotations with $\tfrac35$ and $\tfrac45$. $\mathbf z$ turned back, $D$, $\Omega$ and the correction agree with the file. $N_A$ and the scales are those of the turned matrix.
- *Any vector.* [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118) as a whole for a vector of integers in place of $\mathbf z$, where the residual is of the size of $\mathbf y$. For a solution the residual is as small as the rounding, and an error in this term would not be seen.
- *Closed shell at a residual.* $D$ of `rohf-closed-residual` differs from that of RHF by 0.026 budgets in binary32 and $1.4\cdot10^{7}$ in binary64, the numbers of the [table of visible faults](#visible-b2).
- The shares of 0.97 and less in the row $\lvert\mathbf l^{T}\mathbf y\rvert$ belong to an exact inequality, as in part B.

<a id="part-b2-after"></a>
*Three choices were made after a result.* None changes a number of the plan.

1. *Scale of the energy correction* ([`fixture_scales.hpp`](../../modules/response_gradient/tests/fixture_scales.hpp)). Its factor $w$ is $2\sum\lvert g_{rp}\rvert$, exactly zero in the file for a stationary determinant and a sum of terms that cancel in binary64. $10^{-9}$ of $2\sum(\lvert C\rvert^{T}\lvert F\rvert\lvert C\rvert)_{rp}$ is allowed for it. This concerns the comparison of a scale and no result; it says nothing about the relative error of a $w$ near zero.
2. *Antisymmetric part inside the spaces, molecules* ([`rohf_comparison.hpp`](../../modules/response_gradient/tests/rohf_comparison.hpp)). The plan forms this scale with $f$ exactly zero between two orbitals of a space. A computed $f$ is of the size of rounding there, and between two frozen orbitals the budget would be exactly zero for numbers of about $10^{-20}$: **as written it is not met there.** The test adds the plan's own rule for the products of $\delta^{\sigma}$ and $D'$, $64Ke\lvert\delta\rvert\lvert D'\rvert$, of second order in $e$; on the models it is zero. Since a computed $f$ is symmetric up to rounding only, the comparison uses $2(\delta D'-D'\delta^{T})$.
3. *Small models by hand* ([`test_rohf_limits.cpp`](../../modules/response_gradient/tests/test_rohf_limits.cpp)). Numbers of the size of one are compared within $16e$, where equality had been expected: a step of the solver has square roots. The reviewer measured errors of at most $2e$. It is no general rule for a zero.

**Order of the energies and of the density**, 256 bits. $\boldsymbol\kappa$ was chosen before the first run and has no zero between two classes.

| Model | $E_{\mathrm{raw}}-E$ at $2^{-60}$ | $E_{\mathrm{rc}}-E$ | Ratios of both halvings |
| --- | ---: | ---: | --- |
| `rohf-4-2-core` | -1.4e-18 | 1.9e-34 | 2, 4 |
| `rohf-unequal-cores` | 1.0e-18 | 2.3e-34 | 2, 4 |
| `rohf-three-open` | -9.2e-19 | 2.2e-34 | 2, 4 |

| Closed shell, largest element of $D$ | Against RHF | Against itself without singles |
| --- | --- | --- |
| `rohf-closed` | 3.6e-20; ratios 2, 2 | -3.4e-36; ratios 4, 4 |
| `rohf-closed-dropped` | -7.9e-19; ratios 2, 2 | -3.7e-36; ratios 4, 4 |

All ratios differ from 2 and 4 by less than $10^{-14}$. The plan asks for the first model only; the other two were added for unequal cores and three open orbitals.

<a id="part-b2-molecules"></a>
**Molecules**, binary32, binary64 and binary128, symmetry off and on, no core and the usual one: NH2, CH2 at a geometry without any symmetry, O2, N and water in STO-3G, and LiH6 in $C_3$ of the tests of `cc`, whose singles couple different rows of a conjugate pair. The matrix by elements, elimination with guard digits; $\mathbf y$, $\mathbf g$, $\hat f$ and $D_{mi}$ are compared with the same equations written out by the test.

- $\hat{\mathbf z}$ differs from the elimination by at most 3.7e-4, 7.4e-11 and 9.2e-29, as the residuals of 4.6e-5, 6.9e-12 and 8.9e-30 allow.
- NH2, here [$^2A_1$](#part-c-states), has the lowest eigenvalue $-0.094$ hartree and O2 $-0.030$, twice: neither is a minimum. O2 in binary32 without symmetry has the warning, the other runs have none; symmetry or its rest hides the direction.
- With symmetry on and off $D$ and $\Omega$ agree within 6e-5, 5.3e-11 and 6.6e-29, except for O2 in binary32 with 2.7e-3, whose two SCF results end near a point that is no minimum; no limit is stated.

*Null vectors.* 6-31G, OH with one hole and CH with one electron in the $\pi$ level; core 0 and 1, symmetry on and off.

| | binary32 | binary64 | binary128 |
| --- | ---: | ---: | ---: |
| OH, eigenvalue; the next one | 1e-6; 0.16 | 2e-14; 0.16 | 3e-27; 0.16 |
| CH | 1e-7; 0.12 | 5e-15; 0.12 | 5e-34; 0.12 |
| Sine of the angle between $\mathbf l$ and the turn of all orbitals about the axis: OH; CH | 2e-5; 3e-6 | 3e-8; 5e-8 | 5e-17; 3e-17 |
| $\lvert\mathbf l^{T}\mathbf y\rvert$, both | up to 1.5e-9 | up to 8.1e-18 | up to 7.8e-36 |
| Component of $4\lVert\mathbf l\rVert_1\tau_{\mathrm R}$ added: solved, OH; CH | 2 of 4; 0 of 4 | 4 of 4; 0 of 4 | 4 of 4; 1 of 4 |
| Of $1024\lVert\mathbf l\rVert_1\tau_{\mathrm R}$ | 0; 0 | 0; 0 | 4; 0 |

- Weights of $\mathbf l$ in the pairs vc, vo and oc: OH $8.6\cdot10^{-4}$, $8.6\cdot10^{-4}$ and 0.998, CH 0, 1 and 0, in all types. For OH the closed and the open $\pi$ orbital have indeed different radial parts, a small effect; for CH only vo takes part.
- Every accepted solution with an added component has the second warning and multipliers from 170 to $9\cdot10^{9}$. The numbers of solved runs depend on rounding and are recorded only (GCC Release, default kernel).
- $\mathbf z+\mathbf l$ gives another density and fulfils the same relation. That the derivative is the same for both needs derivative integrals and is left to part C; the [verifier](#oracle-b2) shows it in exact arithmetic for a model (`RSP-TR-017`).

*Li3*, ${}^2B_2$, 6-31G* with Cartesian d functions, 45 functions and 204 unknowns, all electrons, binary64:

1. Lowest eigenvalues $-0.014$, 0.016 and 0.030 hartree, those of the [preparation](../notes/mp2/m10-mp2-gradients-notes.md#gradient-drafting). Solved in 13 steps without a warning; 9.2e-12 from the elimination.
2. With $10^{-4}$ of the lowest eigenvector in $\mathbf y$: solved in 18 steps, and the negative curvature is seen.
3. One nucleus moved by 0.01 bohr: the SCF converges from the orbitals of (1) and from the core Hamiltonian to the same energy, $-22.301776856$ hartree. The smallest singular values of the overlaps of the closed and of the open space with those of (1) are 0.9999996 and 0.999998. The matrix keeps its negative eigenvalue, $-0.014$; the run is solved in 18 steps **with** the warning, since no symmetry hides the direction any more. All of this is recorded and no condition: the test tries each start apart, a failure to converge or a numerical failure is printed as an outcome, and only another error, such as an internal one, fails the test.

Binary32, run by hand, has the same three eigenvalues in the digits given. It needs 3 steps in (1) and 7 in (2), where the curvature is seen. In (3) the SCF from the orbitals of (1) stops after 2 steps at $-22.301758$ hartree and the one from the core Hamiltonian at $-22.301777$; the response at the first is solved in 3 steps **without** a warning. A warning is an observation and no test of stability.

This is the [long check](README.md#test-run-time) `rohf-response-li3-binary64`: 31 s in GCC Release and 17 minutes with sanitizers on the loaded computer, there mostly for the element by element comparisons with guard digits. The reviewer measured 141 s, alone, in the configuration of the weekly CI job (default compiler and types, no build type), before the outcomes of (3) were taken apart. This is an estimate from the local computer and no time of the CI. The test is registered with `-DMAHOQC_ENABLE_LONG_TESTS=ON` only; the owner accepted it on 2026-12-30.

*Negative curvature in a normal test.* The matrix of NH2 has one negative eigenvalue, and its own $\mathbf y$ hides it, as for Li3. With $10^{-2}$ of the lowest eigenvector in $\mathbf y$ all runs of NH2 in the three types, with symmetry on and off, with and without a core, are solved in 5 (binary32) or 8 steps and report the negative curvature, which the test demands. The share is about 200 times the threshold of binary32 and was chosen before the first run. MINRES can make the residual along the eigenvector smaller only if it has a negative Ritz value. This does not replace the 204 unknowns of Li3 or its displaced nucleus.

<a id="part-b2-calibration"></a>
**Calibrations.** [`measure_response`](../../apps/scf/tests/measure_response.cpp) with the group `rohf` of its [generator](../../tools/reference/response-calibration.py): the molecules above and, for small gaps, the open shells of the [wider cases](#part-b-calibration) of part B as ROHF; limit 200 steps, GCC with all types, 256 bits for MPFR. "–": SCF or MP2 refuses the case in this type; empty: not run. The last columns are those of binary64, or of the next type that has a result.

| Case | $K$; dropped; $\operatorname{cond}_{\mathrm r}$ | Smallest gap of vc, vo, oc; below 0.1, 0.3 | binary32 | binary64 | binary128 | 256 bits | $\max\lvert z\rvert$ | Lowest eigenvalue; nearest to zero | Steps for $m_0$; for vo alone |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| nh2-on | 7; 0; 6.7 | 2.0, 1.2, 5.0e-1; 0, 0 | 3; 2.8e-5 | 6; 2.6e-18 | 6; 2.4e-36 | 6; 7.0e-80 | 2.7e-3 | -9.4e-2; -9.4e-2 | same |
| nh2-off | 7; 0; 6.7 | 2.0, 1.2, 5.0e-1; 0, 0 | 3; 2.7e-5 | 6; 6.9e-12 | 6; 4.5e-29 | 6; 4.5e-72 | 2.7e-3 | -9.4e-2; -9.4e-2 | same |
| ch2-on | 7; 0; 6.7 | 2.4, 9.8e-1, 8.4e-1; 0, 0 | 3; 1.7e-5 | 9; 7.2e-13 | 11; 8.2e-37 | 11; 2.4e-79 | 8.1e-3 | 3.8e-1; 3.8e-1 | same |
| ch2-off | 7; 0; 6.7 | 2.4, 9.8e-1, 8.4e-1; 0, 0 | 3; 1.7e-5 | 9; 7.2e-13 | 11; 3.0e-36 | 11; 2.2e-79 | 8.1e-3 | 3.8e-1; 3.8e-1 | same |
| o2-on | 10; 0; 4.7 | 2.6, 1.1, 7.2e-1; 0, 0 | 2; 8.2e-7 | 2; 1.8e-15 | 2; 1.3e-34 | 2; 9.8e-77 | 1.6e-2 | -3.0e-2; -3.0e-2 | same |
| o2-off | 10; 0; 4.7 | 2.6, 1.1, 7.2e-1; 0, 0 | 4; 5.9e-7 | 2; 1.6e-12 | 2; 8.9e-30 | 2; 2.3e-72 | 1.6e-2 | -3.0e-2; -3.0e-2 | same |
| n-on | 5; 0; 1.6 | –, –, 1.0; 0, 0 | 0; 0.0 | 0; 0.0 | 0; 0.0 | 0; 0.0 | 0.0 | 4.6e-1; 4.6e-1 | same |
| n-off | 5; 0; 1.6 | –, –, 1.0; 0, 0 | 0; 5.0e-7 | 0; 3.2e-16 | 0; 2.7e-34 | 0; 9.7e-77 | 0.0 | 4.6e-1; 4.6e-1 | same |
| water-on | 7; 0; 5.6 | 2.0, –, –; 0, 0 | 3; 3.5e-5 | 4; 3.5e-18 | 4; 1.2e-35 | 4; 2.0e-79 | 8.3e-3 | 1.0; 1.0 | same |
| water-off | 7; 0; 5.6 | 2.0, –, –; 0, 0 | 3; 3.5e-5 | 4; 8.7e-18 | 4; 1.2e-35 | 4; 6.7e-79 | 8.3e-3 | 1.0; 1.0 | same |
| oh-split-on | 11; 0; 3.3e1 | 1.5, 8.5e-1, 6.8e-1; 0, 0 | 4; 2.4e-5 | 10; 5.6e-12 | 14; 9.8e-36 | 14; 8.1e-79 | 6.4e-3 | -2.4e-14; -2.4e-14 | same |
| oh-split-off | 11; 0; 3.3e1 | 1.5, 8.5e-1, 6.8e-1; 0, 0 | 4; 2.4e-5 | 10; 5.6e-12 | 14; 1.7e-35 | 14; 1.3e-78 | 6.4e-3 | -2.6e-14; -2.6e-14 | same |
| ch-split-on | 11; 0; 5.8e1 | 1.0, 4.7e-1, 5.8e-1; 0, 0 | 4; 1.0e-5 | 10; 6.2e-13 | 13; 6.0e-36 | 13; 5.4e-79 | 6.5e-3 | -5.2e-16; -5.2e-16 | same |
| ch-split-off | 11; 0; 5.8e1 | 1.0, 4.7e-1, 5.8e-1; 0, 0 | 4; 1.0e-5 | 10; 6.2e-13 | 13; 7.2e-36 | 13; 1.1e-78 | 6.5e-3 | 7.6e-15; 7.6e-15 | same |
| li3-on | 45; 0; 3.9e3 | 4.4e-1, 1.5e-1, 2.2e-1; 0, 11 | 3; 4.6e-5 | 13; 3.7e-12 | 27; 2.7e-25 |  | 1.3e-2 | -1.4e-2; -1.4e-2 | 13/13/13/14/23; vo 13/13/13/14/21 |
| li3-off | 45; 0; 3.9e3 | 4.4e-1, 1.5e-1, 2.2e-1; 0, 11 | 3; 4.6e-5 | 13; 3.7e-12 | 27; 2.7e-25 |  | 1.3e-2 | -1.4e-2; -1.4e-2 | 13/13/13/14/23; vo 13/13/13/14/21 |
| li2-minus-1 | 26; 0; 8.7e3 | 3.2e-1, 1.0e-1, 1.7e-1; 0, 15 | 4; 4.9e-5 | 12; 1.3e-11 | 20; 1.5e-26 |  | 5.0e-2 | -2.0e-2; 2.0e-2 | 12/12/12/13/17; vo 12/12/12/13/16 |
| na2-minus-1 | 34; 0; 9.8e3 | 2.8e-1, 9.3e-2, 1.5e-1; 4, 21 | – | 13; 7.3e-12 | 24; 2.1e-26 |  | 3.1e-2 | -1.6e-2; -1.6e-2 | 13/13/13/15/20; vo 13/13/13/15/18 |
| o2-minus-1 | 26; 0; 2.3e3 | 1.0, 5.6e-1, 5.1e-1; 0, 0 | 5; 2.3e-5 | 12; 3.3e-12 | 24; 4.1e-26 |  | 4.3e-2 | -2.5e-2; 4.9e-13 | same |
| o2-minus-2 | 34; 0; 6.8e4 | 6.0e-1, 3.5e-1, 5.1e-1; 0, 0 | – | 12; 7.4e-12 | 25; 4.0e-25 |  | 4.3e-2 | -2.6e-2; 1.3e-12 | 12/12/12/12/15; vo 12/12/12/12/14 |
| fe | 18; 0; 3.1 | 1.3, 2.8e-1, 5.3e-1; 0, 2 | – | 7; 7.5e-12 | 11; 4.8e-30 | 11; 1.1e-63 | 1.1e-3 | -4.6e-2; 1.5e-14 | same |
| tio | 23; 0; 8.6 | 1.2, 3.6e-1, 4.7e-1; 0, 0 | – | 19; 5.3e-12 | 31; 1.1e-25 | 47; 2.9e-58 | 6.5e-2 | 1.4e-12; 1.4e-12 | 19/19/19/19/22; vo 19/19/19/19/21 |
| vo | 23; 0; 7.0 | 1.2, 5.1e-1, 4.5e-1; 0, 0 | – | 16; 7.9e-12 | 26; 8.2e-27 | 33; 3.2e-64 | 1.0e-1 | -7.1e-2; -1.4e-2 | 16/16/16/16/19; vo 16/16/16/16/17 |
| feo | 23; 0; 5.2 | 8.8e-1, 6.4e-1, 5.0e-1; 0, 0 | – | 18; 3.8e-12 | 30; 4.0e-25 |  | 5.4e-2 | -2.6e-2; -2.4e-12 | 18/18/18/18/19; vo 18/18/18/18/19 |
| crh | 19; 0; 5.5 | 1.3, 3.0e-1, 5.4e-1; 0, 0 | – | 14; 2.4e-12 | 26; 1.2e-26 |  | 1.7e-2 | -6.2e-2; -3.7e-14 | 14/14/14/14/16 |
| ti2 | 36; 0; 7.8e1 | 7.1e-1, 3.9e-1, 2.9e-1; 0, 1 | – | 19; 1.3e-11 | 30; 2.7e-26 |  | 7.8e-2 | -3.0e-3; 6.1e-12 | 19/19/19/19/21; vo 19/19/19/19/21 |
| cn | 10; 0; 1.2e1 | 1.6, 8.8e-1, 5.2e-1; 0, 0 | 6; 2.6e-6 | – | 10; 8.1e-35 | – | 2.2e-1 | 7.2e-2; 7.2e-2 | same |
| b2 | 10; 0; 7.8 | 7.8e-1, 3.6e-1, 4.2e-1; 0, 0 | 3; 1.3e-5 | 4; 1.1e-15 | 4; 1.1e-33 | 4; 1.4e-76 | 9.6e-2 | -2.1e-2; -2.1e-2 | same |

1. *$m_0$, the three kinds of pairs.* 0.01, 0.03 and 0.1 hartree need the same number of steps in every case and type; 0.3 and 1 never need fewer. With the floor changed for one kind alone and 0.1 hartree for the others the steps change most for vo, as its gaps are the smallest: Li3 21 in place of 13 with 1 hartree. No case needs more than twice, or even one step more than, its best value: **one value for all methods, 0.1 hartree, is kept.** Smallest gaps in the calibration: vc 0.28, vo 0.093, oc 0.15 hartree.
2. *Residual.* The default threshold is reached in every run that comes to the response. Smaller ones, from a fourth to a $4^{8}$th part of it, were tried too. Binary64 and the wider types solve every case with all of them but O2⁻ with two sets in binary64: its last success is at $4^{-6}$, 3.5e-15 for a threshold of 3.6e-15, and its first failure at $4^{-7}$, 1.4e-15 for 8.9e-16. In binary32 four of the 20 runs, NH2 and CH2 with symmetry and N with and without, are solved with all of them; the last success of the others lies between $4^{-4}$ and $4^{-7}$, and the residual at the first failure, one step of the threshold further, between 1.9e-9 and 9.8e-8. Limits of 100 and of 200 steps give the same outcome in every run. The threshold stays.
3. *Resolution $\tau_{\mathrm S}/m_0$.* With $\mathbf y$ itself neither OH nor CH nor Li3 has a flag. With a component of the size of $\mathbf y$ along the null vector both are reported as nearly singular in binary32, binary64, binary128 and with 256 bits, with the policy and with a 16th and a 256th part of it; none of these runs is solved within the 100 steps allowed. With the resolution **zero** this fails: OH in binary128 is then reported as negative curvature, from a computed eigenvalue of $-3\cdot10^{-27}$, and CH in binary128 and OH with 256 bits have no flag. With 512 bits only OH was run; after 100 steps it has no flag with these three, and that of negative curvature with zero. Li3 with a component along its lowest eigenvector is solved, and the negative curvature is seen with every resolution in the three types that were run. The resolution stays.
4. *Limit of the steps.* At most 24 steps in binary64, 35 (TiO) in binary128, 48 with 256 bits and with 512 (TiO), also with a $4^{8}$th part of the threshold. 200 stay.
5. *$r_{\mathrm F}$ against the residual of the last SCF step*, whose definitions differ: the ratio lies between 0.37 and 1.9 in all runs in which both are not zero.
6. *Elements between inequivalent species*: at most 3.4 for $D$ and 20 for $\Omega$, except for Ti2 in binary128 with $7.6\cdot10^{3}$ and $2.3\cdot10^{4}$, whose matrix has a null vector, as in part B in units of $e\operatorname{cond}_{\mathrm r}$. No limit is stated.

*Unequal cores.* The input of a program gives both spins the same number of frozen orbitals. The reviewer changed the measuring program in a scratch copy so that beta has none, in binary64: NH2 and OH (one frozen orbital of alpha) need 6 and 11 steps, Fe (five) 7, with residuals of 1.7e-18, 6.4e-13 and 7.3e-12 and the same steps for all five values of $m_0$. No program makes such a case.

*Not covered by any run:* more than 45 functions, a gap below 0.09 hartree, metal compounds with more than two atoms, metals in binary32, an ROHF molecule with a dropped mode (five models of the fixture have one or two), published diffuse sets.

<a id="part-b2-tests"></a>
**Tests.** All are new unless said otherwise.

| CTest | Content |
| --- | --- |
| [`rohf-response-fixture-*`](../../modules/response_gradient/tests/test_rohf_response.cpp), 4 parts for the binary types, 13 each with 256 and 512 bits | The 26 models, none left out in any type: the rows of the budgets, permuted and turned orbitals, two other floors of the preconditioner, no correlation part at a residual, closed shells against their partners of part B, exact zeros and signs of $\hat f$, the public call against its parts in all bits, the scales |
| [`rohf-response-limits`](../../modules/response_gradient/tests/test_rohf_limits.cpp), also with 256 and 512 bits | Every division into classes but the right one; shapes, missing rotations, each place of $U^{\sigma}$ between the spaces; copies across each class; singles of a frozen orbital and in one triangle; one pair of each kind with numbers known by hand, each warning and both together; [small shares](#part-b2-small) compared for equality; $D_{mi}$ with singles; $f$ and $F$ that are not symmetric; $f$ far from the levels inside the spaces; the action of the preconditioner; the gate of each spin and pair; both ends of the range for every new divisor, sum and difference; the order inside step (5); each measured value alone |
| [`response-limits`](../../modules/response_gradient/tests/test_response_limits.cpp) (extended), `response-hf-gradient`, `response-order-256` (extended) | The tests of part B on forms, numbers that are not finite, counts and indices at both ends of their type for all three references (new), both gates, a core that is not the lowest and the counts of the solver, now with models of ROHF as well; the refusal of ROHF is gone. $\Omega$ against `hf_gradient` for the seven models at a residual; the orders above |
| [`rohf-response-*`](../../modules/response_gradient/tests/test_rohf_molecules.cpp) for eight molecules in three types, OH and CH with symmetry on and off apart; `rohf-response-li3-binary64` (long) | As above |

*Action of the preconditioner.* The function $1/\max(\lvert K\rvert,m_0)$ of $K=1\otimes h_{\mathrm u}-h_{\mathrm l}\otimes1$, which the test diagonalizes as a whole, on unit vectors. Budget, fixed before the first run: $64Ne(1+\lVert K\rVert_{\infty}/m_0)/m_0$ with the order $N$ of $K$, since the function changes by at most $\lvert\delta K\rvert/m_0^{2}$. In the equation every class belongs to two kinds, and the test verifies that their operators do not commute there.

**Runs**, selected by name (`response-*`, `rohf-response-*`, both symbolic programs of the response, `scf-typed`, `scf-mpfr-512`, `linalg-*`, the hostile-environment runs, scalar rules, compile flags); no whole suite and no `regression:*`:

| Build | Passed | Longest new test |
| --- | --- | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 95 of 95 | `rohf-response-fixture-binary-0`, 11 s |
| Clang Release, binary32 and binary64 | 95 of 95 | below 1 s |
| GCC Debug with sanitizers, all types | 158 of 158 | parts of the MPFR fixture, up to 19 s beside other work |
| GCC Release, all types | 158 of 158 | `rohf-response-ch-on-binary128`, 7 s |

These are the numbers after the corrections of the review. All programs of the response pass with the kernels Haswell, Zen, Sandybridge, Nehalem and Prescott in both Release builds, 480 runs, every type of a molecule apart; the programs changed after the review were run so again, 310 runs. No warning of a compiler, no skipped test. The code that forms the scales in the tests of part B now contracts with matrix products; its 13,556 comparisons of scales and all shares of part B are as recorded there.

<a id="part-b2-mutations"></a>
**Mutations.** 116 faults, one at a time, each compiled apart and linked to the unchanged tests of the GCC Release build with all types, every type run apart. **All are found** in the last round.

| Group | Faults | Found by |
| --- | ---: | --- |
| Plan, the [table above](#mutations-b2), taken apart, with the two faults of $\mathcal M$ of part B | 33 | Fixture; for the vectors, signs and identity of the preconditioner and for the gate `rohf-response-limits` alone, as foreseen |
| Own: order of the pairs, projection, preconditioner, every test of the range | 24 | Fixture, `rohf-response-limits` |
| Own: right-hand side, product, density, measured values | 37 | Fixture, `rohf-response-limits` |
| Own: each test of a form or a number left out or halved | 22 | `rohf-response-limits`, `response-limits` |

- *Types.* Found from binary64 on and not in binary32: the table of blocks for $\Omega$ and the projected matrix in $\mathcal M$; $f^{\sigma}$ for $F^{\sigma}$ and the occupied columns alone in $\mathcal M$ are found in binary32 only since the [small shares](#part-b2-small) were added; the commutator with $D^{(0)}$ and the projected matrix in $\Omega$ not by the fixture in binary32, but there by `rohf-response-limits`. For the fixture this is what the [table of visible faults](#visible-b2) says, but for the table of blocks, whose ratio of 1.03 there holds without a residual. The three faults in the refusal of lost multipliers exist with MPFR only. All others are found in binary32 already.
- *First rounds.* Of 108 faults six had passed: the residual in the defect of [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118), its second triangle, the mask of $\delta^{\sigma}$, the virtual space and the spin of the new measured value, and a difference of levels that is not the first one. Each of these terms is of the size of rounding in every model and molecule. Tests in which they are of order one were added: any vector in place of $\mathbf z$, and an $f$ far from the levels. In the second round two of 112 passed: the count of the common labels, a superfluous condition that was removed, and a needless test of levels, for which a test was added.

<a id="part-b2-small"></a>
*Small shares.* A fault can be too small for the budgets of the fixture. The reviewer planted relative errors of $10^{-4}$ and $10^{-12}$ in ten places and left out elements below $10^{-8}$, $10^{-4}$, 0.002 or 0.02 in four, 36 faults in all. The tests of that time missed most of these in the half difference of $\hat f$ and in $\mathcal M$, even $10^{-4}$ and 0.02 in binary32.
Models by hand with three functions or fewer were added to `rohf-response-limits`: the half difference with the coupling of vo and oc that it gives in $\mathbf A$, the row of a dropped function in $\mathcal M$, the two-electron part of $\mathbf y$ and the multiplier with singles. Their elements are small integers times 1 or $e^{2}$, no result is rounded in any type, and the comparison is for equality. No budget changed.

| Faults of the reviewer | Now found |
| --- | --- |
| Relative error $10^{-4}$, ten places | All, in every type |
| $10^{-12}$ | All, from binary64 on. In binary32 the factor is rounded to one and is no fault |
| Elements left out in $\hat f$, in $\mathcal M$, in $\mathbf y$ and in $D_{mi}$, four limits | All, in every type |
| Seven faults of structure | All, in every type |

*After the review* the 116 faults, the 43 of the reviewer and seven new ones in the changed lines were run against the final tests: all are found. A solver that never reports negative curvature is found by `rohf-response-nh2-*` in the three types.
What a budget admits elsewhere stays admitted: these examples show the places that they have and are no bound for others.

<a id="part-b2-review"></a>
**Review (2026-12-28).** By Pi, GPT 6.3 Astra, with equations written down before the code was read, two models calculated with 60 digits from the inputs alone (largest difference in binary64 1.2e-14), 43 faults, the calibrations in binary32 and binary64 repeated and the bits of RHF and UHF compared again. No wrong number was found. Judged and corrected by Pi, Claude Opus 5.6, the model of the author, in another session:

- *Counts.* For ROHF $N_{\alpha}-N_{\beta}$ was formed before the counts were tested, and a view with the smallest integer left the range of the type. The counts are tested first now. The module was searched for the same fault, RHF and UHF included, and has no other; the new test tries counts and indices at both ends of their type, and with the old order it ends a build with sanitizers.
- *Li3 (3)* could fail the test by an outcome that the plan only records; see [above](#part-b2-molecules). With planted errors a failure to converge and a numerical failure are recorded, and an `internal_error` fails the test.
- *Small shares* and *negative curvature in a normal test:* the tests above.
- *Statements:* Li3 in binary32, scales and comparisons, last success and first failure of the smaller thresholds, and the choices made after a result, now [in one place](#part-b2-after).
- *Less work:* the test of the fixture forms the scales of a model once for both kinds of sums.

*Not shown:* the forces and one derivative for all solutions of a singular case (part C); a human review; budgets of ROHF molecules with a dropped mode; equal bits on another computer; the products lost to underflow beyond the [quotients of the design](../design/mp2-gradients.md#response-range).

<a id="part-c"></a>
## Part C: contraction and gradient

Plan, proposed on 2026-12-27 by an AI agent before any production code, reviewed by a second and corrected after a judgement by a third. For the [formulation](../formulation/gradients/correlated-gradients.md) and the [design](../design/mp2-gradients.md#contraction). RHF and UHF first; the rows for ROHF are accepted after part B2.

*Source fidelity.* Two readings by AI agents on page images, the drafter ([notes](../notes/mp2/m10-mp2-gradients-notes.md#contraction-comparison)) and a reviewer with a derivation of its own. No human reading. The term of dropped modes with correlation, the derivative of the corrected energy and the torque at a residual have no source and rest on the derivation.

<a id="symbolic-c"></a>
### Mathematical checks of part C

[`verify_correlated_gradient.py`](../../tools/symbolic/verify_correlated_gradient.py), two CTests because of the run time: `symbolic-correlated-weights` (`RSP-TR-018` to `RSP-TR-021`) and `symbolic-correlated-families` (`RSP-TR-022`, `RSP-TR-023`). Exact rational arithmetic, standard library only. Result of 2026-12-27: all 185 lines pass, 113 of kind `finite` and 72 of kind `control`; below 30 s for each test.

- *Models.* Stationary: RHF (2,2) in four orbitals, all active and with one frozen orbital and a dropped mode; UHF (3,2) in five with unequal cores and (2,1) in four with a dropped mode; ROHF (3,1) in five with two open orbitals, (4,2) in five with two open ones, one frozen orbital of each spin and a dropped mode, (3,2) in five with one frozen of each spin. The RHF and ROHF models also with a residual, and UHF (3,2) in five with one frozen alpha orbital, a dropped mode and a residual in both spins. Shells of one and two functions.
- *Reference.* The derivative of the energy from one response calculation for the coordinate; full sums; families of determinants that are turned at random or together with their functions.
- *Reference and correlation part.* Each is checked for itself: the reference part of every term against a calculation without correlation on the same determinant, the correlation parts of $\Omega$ and $\mathcal M$ against matrices formed from $\mathcal X_{\mathrm c}$. The first version tested the sum and the case without correlation only, and two wrong divisions passed it.
- *Mutations.* 38 changed copies, each with one change in a factor, sign, spin, index range, multiplicity or term, in the equations or in the reference. All end with status 1, and each of the six transformations fails in at least one of them.
- *Not shown:* derivative integrals of Gaussian functions, nuclear coordinates and the nuclear term, rounding, the peak of the memory, real rotations of shells, a stationary point of a molecule.

<a id="oracle-c"></a>
### Independent verifier, part C

Written on 2026-12-28 by an AI agent, reviewed by a second and corrected after a judgement by a third the same day; accepted by the owner on 2026-12-30. No C++ code of part C existed.

[`mp2_gradient_contraction.py`](../../tools/reference/mp2_gradient_contraction.py), run by `mp2-gradient-oracle.py --part contraction`, written from the formulation, the derivation, the design and this plan. It writes [`correlated-gradient.json`](../../modules/scf_gradient/tests/data/correlated-gradient.json); its header documents the format. The models are those of [`response.json`](../../modules/response_gradient/tests/data/response.json) and [`rohf-response.json`](../../modules/response_gradient/tests/data/rohf-response.json), named there. The new file has only what these two lack: molecules, amplitudes, $\Omega_{\mathrm c}$, $\mathcal M_{\mathrm c}$, $\Gamma^{\mathrm{ns}}$, the ten terms, scales. A test therefore reads three files, and all parts use the same numbers.

*Molecules.* 15, without Gaussian functions, with 2 to 7 functions in shells of one to six. Every molecule has one nucleus without a shell.

- Twelve for the exact models, three nuclei at the corners of a triangle with sides 3, 4 and 5 that is turned out of the planes of the axes: the nuclear term is rational and none of its components is zero. The shells stand on two nuclei, with three shells as A, B, A. The empty nucleus is the first, the second or the last.
- Three for the models with decimals, four nuclei in general position: three shells on three different nuclei in two molecules, four shells, of which two share a nucleus, in the third. The empty nucleus is the first, the third or the last.

Molecules with shells on two nuclei cannot tell the map from shells to nuclei from "shell index modulo two". In the first version all were of this kind, and this fault passed every model. The program now compares the maps with those of eight wrong rules (the index modulo one, two and three, the shell before or after, the reversed order, the order of the first shells, a last shell that takes the nucleus of the one before) and stops if a rule fits all molecules.

*Derivative blocks for each place of an integral,* as the loop reads them: integers over 8, exact in every type. Overlap and kinetic energy have two places, attraction two places and every nucleus as operator center, repulsion four. A permutation of the functions permutes the places, an operator center is symmetric in the two functions, and all places and centers of an integral add to zero. The attraction contains the charges, and its two places are summed over all nuclei, as the [kernels](../design/gradients.md#part-a-clarifications) return them. What follows from these rules is not stored.

| | Places added first | Each place for itself, 200 digits |
| --- | --- | --- |
| Terms | Derivatives with respect to nuclei by the map; carried to spin orbitals; [`RSP-EQ-009`](../formulation/gradients/orbital-response.md#rsp-eq-009) with $D_{PQ}$, $\Omega_{PQ}$, $f_{IJ}$ and antisymmetric integrals. No weight over AOs | Every place of every ordered integral stays with its function; functions are added to shells and nuclei at the end |
| Two-electron terms with $P$ and $D$ | Sums over occupied spin orbitals | $E[P]$ and $\tfrac12(E[P+D]-E[P-D])$ of the quadratic Hartree–Fock energy |
| Amplitudes | From the levels | Linear equations in orbitals turned at random; all ordered ones, both terms of $\langle IJ\Vert AB\rangle$ |
| $\Gamma^{\mathrm{ns}}$ | Slope of $\tfrac12\sum t\langle IJ\Vert AB\rangle$ with respect to each single unique integral | Average over the eight permutations |
| Dropped modes | Change of the coefficients outside the retained space | A linear equation in modes turned inside the retained and inside the dropped space, no difference of eigenvalues |

Neither way contains [`RSP-EQ-021`](../formulation/gradients/correlated-gradients.md#rsp-eq-021) to [`RSP-EQ-025`](../formulation/gradients/correlated-gradients.md#rsp-eq-025). These, in the order of the design with the stream, canonical quartets and multiplicities, but without its use of scratch arrays, are a third calculation, which is compared with the results and stands for a program with few bits. In exact models operators on determinants give the amplitudes, the sum of the one- and the two-electron term of the reference, and the term of the amplitudes once more.
All share the molecule, the numbers of the source files, the definitions of $\Omega$ and $\mathcal M$, and elimination.

*Models.* 37: 33 exact ones in fractions and 4 with 200 digits, which is the working precision.

| Case | Models |
| --- | --- |
| RHF: all active; core; residual; dropped mode | `rhf-2-2`; `rhf-core`; `rhf-residual`; `rhf-dropped`, `scf-rhf-dropped` |
| One determinant in two forms, same molecule, equal numbers | `rhf-2-2` and `uhf-closed`; `rhf-residual` and `uhf-closed-residual`, not stationary; `rhf-core` and `rohf-closed`; `rhf-dropped` and `rohf-closed-dropped` |
| The same at a residual, RHF and ROHF: other numbers | `rhf-residual`, `rohf-closed-residual` |
| Unequal cores | `uhf-3-2-core` (columns), `uhf-unequal-cores`, `rohf-3-1-core` (columns), `rohf-unequal-cores` |
| Different numbers of active pairs of alpha and beta, with doubles of opposite spins | `uhf-3-2-core`, `uhf-unequal-cores`, `uhf-residual`, `uhf-dropped`, `rohf-dropped`, `rohf-two-dropped`, `rohf-residual`, `rohf-dropped-residual`, `scf-uhf-dropped`, `scf-uhf-degenerate`, `scf-rohf-dropped` |
| $N_{\alpha}\ne N_{\beta}$ with equal numbers of pairs | `uhf-3-2`, `rohf-unequal-cores`, `rohf-degenerate` |
| Dropped modes | The nine models with `dropped` in the name and `scf-uhf-degenerate`; two modes in `rohf-two-dropped` and, equal ones, in `scf-uhf-degenerate` |
| Equal active levels, occupied and virtual | `rohf-degenerate`, `scf-uhf-degenerate` |
| Residual | `rhf-residual`, `uhf-closed-residual`, `uhf-residual`, `uhf-dropped`, `rohf-residual`, `rohf-dropped-residual`, `rohf-no-closed-residual`, `rohf-no-virtual-residual`, `rohf-closed-residual`, `rohf-all-frozen` |
| Correlation without doubles, no stream | `rohf-singles-only`, `rohf-no-virtual-residual` |
| One spin without active orbitals, electrons or virtual orbitals | `uhf-beta-frozen`; `uhf-no-beta`, `rohf-no-closed-residual`; `uhf-no-alpha-virtual`, `rohf-no-virtual` |
| Everything frozen; no virtual orbital of either spin: all correlation parts exactly zero | `rhf-all-frozen`, `uhf-all-frozen`, `rohf-all-frozen`; `uhf-no-virtual`, `rohf-closed-no-virtual` |

Quartets with equal shells and equal pairs occur in every molecule. The 17 other models of parts B and B2 are left out for the size of the file. They have other response matrices, other solutions of the iteration, residuals or sizes of the orbital spaces; the two with `other-fock` in the name also another reference term of the dropped modes. No model has equal levels of which one or both are frozen; the tests of [spaces](#tests-c) must make this case.

*Who forms the budgets.* The file has, in units of $e$ and with the factor $64K$, all that follows from the numbers of a model:

- `pair_density` and, for each term, `reference` and `correlation`, for the nuclear term `nuclear_scale`: the first two rows of the [budgets](#budgets-c), for given matrices and amplitudes;
- `pair_density_amplitudes` and, for the correlation terms, `binary32` and `wider` with the factors `solution`: what is added if $D$, $\Omega_{\mathrm c}$, $\mathcal M_{\mathrm c}$ and $t$ are computed. The budget is then $e\,x+e\,x'+w\,\delta z$, with $\delta z$ of [part B](#oracle-b).

The budgets are absolute and have no further term. Where a scale is zero, the number is exactly zero on both sides. The C++ test forms $\sigma$, $\max\lvert\hat z\rvert$ and $\delta z$, the sums of two budgets for one determinant in two forms, the sums over the nuclei for the sum of the forces and over the ten terms for the total, and everything for molecules, for random weights and for the kernels with their $\delta I$.

*Checks of the program.*

- The two ways agree to 180 digits, absolute below 1 and relative above. The third calculation gives equal fractions in exact models, and it covers for every pair of shells the whole square of $\lambda,\kappa$, also the elements that no quartet reads. The amplitudes give $D^{(0)}$ of the source, by determinants, in exact models. $\Omega_{\mathrm c}$ and $\mathcal M_{\mathrm c}$, differences of numbers of the source, are formed again from $\Theta$, $D$ and $G[D]$.
- In the two models with equal levels each of the four pairs of orbitals is turned by an angle of its own. The amplitudes turned along are those of the turned orbitals, and no result changes; with the amplitudes of the file $\Gamma^{\mathrm{ns}}$ changes.
- The structure of the derivative blocks for every order of the functions; the nuclear term against differences of the repulsion energy; the sum of each term over the nuclei; a term is zero exactly where its scale is; the written total against the ten written terms; the purpose of each model; no name of a model in both source files.
- For decimals a repetition with 240 digits from the same inputs. It uses at most $3\cdot10^{-44}$ of what is allowed, $10^{-3}$ of the budgets at 512 bits. It says nothing about the digits of the inputs.
- Every scale as it is written, that of the nuclear term included, against a second derivation, over ordered integrals and over unordered pairs of nuclei, with its own reading of the source, in binary64: $6\cdot10^{-6}$ of the scale and, but for the nuclear term, $10^{-9}$ of the largest one of its list and $10^{-30}$, as in part B.
- The third calculation with 24 and 53 bits, every input rounded once, uses at most $5.9\cdot10^{-3}$ of a budget with either. This holds for $F^{\sigma}$ from the file and for $F^{\sigma}$ formed with the same bits.
- $D$, $\Omega_{\mathrm c}$, $\mathcal M_{\mathrm c}$ and $t$ moved by their own budgets with random signs stay inside the added scales: a test of their size, not of every error.

`--check FILE --part contraction` forms molecules, amplitudes, $\Omega_{\mathrm c}$, $\mathcal M_{\mathrm c}$ and all scales again and requires the same text, repeats the way with single places and the third calculation from the numbers of the file, and evaluates the relations. It compares the results of exact models as fractions and those with 200 digits to 180 digits. `--compare` generates everything and compares the bytes; only this sees a change of the last 20 digits. Neither repeats what the checks of the two source files do.

*Differences of energies*, `--part contraction --differences`, no fixture. For the four models with decimals and **every** nuclear coordinate, $S$, $h$ and the integrals are moved along their derivatives and the orbitals optimized again at four points, 40 digits, step $10^{-10}$, fourth order. These energies contain neither $D$, $\Omega$, $\Gamma$ nor a contraction. The sum of the nine electronic terms agrees within $1.7\cdot10^{-28}$ hartree/bohr in all 48 cases; required are $10^{-26}$.
With the step $10^{-8}$ of part B 13 of the 48 miss this limit, 11 of `scf-uhf-dropped` and 2 of `scf-rohf-dropped`, by up to $1.5\cdot10^{-20}$. The largest error is $1.5\cdot10^{-24}$ at $10^{-9}$ and $1.7\cdot10^{-28}$ at $10^{-10}$: truncation of the formula, whose error falls with the fourth power, for these larger derivatives. At $10^{-11}$ rounding takes over with $3.8\cdot10^{-28}$. The step was changed, not the limit.

*Results of 2026-12-28.* 37 models, 900,036 bytes; equal bytes with one and with twelve processes and on two systems (Python 3.12 with mpmath 1.2.1, Python 3.14 with mpmath 1.3.0, there also with a German locale and another hash seed). The generation takes 45 to 58 s with one process and 8 to 9 s with twelve; the check 23 s with one process and 5 to 6 s with four; the energy differences 24 s with twelve. MahoQC's JSON reader accepts the file: 25,816 numbers as strings, each of which fits binary32 when a fraction is scaled, and 26,139 integers.
A program of the author that uses the text of the format alone, no code of the verifier, reads the three files and forms $\Gamma^{\mathrm{ns}}$ from the amplitudes, all ten terms by full loops, the total and the scales of the model terms but those of the dropped modes. Every number agrees within 0.01 of a budget of binary64, every scale to its six digits.

*Width of the budgets*, the largest component over the models. Given matrices: 0.63 hartree/bohr in binary32 and $1.2\cdot10^{-9}$ in binary64, both for the two-electron term of the reference in `rohf-two-dropped`. Computed matrices, $\sigma=0$: $2.6\cdot10^{7}$ in binary32, 0.049 in binary64, $4.2\cdot10^{-20}$ in binary128, $3.8\cdot10^{-63}$ with 256 and $3.3\cdot10^{-140}$ with 512 bits, for the overlap term of `rohf-unequal-cores`. These are the widths of $\Omega_{\mathrm c}$ in [part B2](#oracle-b2), summed over the elements.
A component of the correlation terms that is set to zero leaves the budget for given matrices in binary32 in all 972 cases, that for computed ones in 182: 157 of 192 of the amplitude term, 22 of 300 of the one-electron, 3 of 204 of the overlap term, none of the separable term and the dropped modes. In binary64 all 972 leave it, the least by a factor of 7. The comparison with given matrices therefore carries the evidence for the contraction in every type, and that with computed ones in the wider types.

*Faults.* 84 copies of the program with one fault each, planted by the author, are all found, 76 by the generation and 8 by `--check` of the unchanged program: seven in writing and precision, and one that changes a scale by $10^{-7}$ of itself. An 85th change, the average over four in place of eight permutations, is no fault, since the exchange of both pairs changes nothing.
The judge planted 34 more in the new and changed controls: 33 are found, all by the generation, among them five in the map, the second dropped mode left out, an element of the stream lost that no quartet reads, and four in the scale of the nuclear term. Not found is an input with eight bits less in the test with few bits: its error stays inside the factor $64K$.
Of ten faults planted for the differences of energies eight are found. The two others give a derivative block to the wrong nucleus. The energies move along the same added derivatives, so that this experiment **cannot** see the map; the two ways and the program of the author test it.
In eight models each kind of member was replaced by another JSON type, another spelling, sign or digit, a shorter, longer or reversed list, every third of these changes in six models, every 25th and 40th in two large ones: 12,272 records, all refused.

*Not visible to it:* a common error in the definitions, in the reading of the budgets or in the molecule that both ways use; the values of the derivative kernels and their layout in a block; screening, memory, errors, warnings and diagnostics; bit equality with M5; larger models; the torque, since these molecules have no invariance under rotations; four shells on four different nuclei.

<a id="oracle-c-review"></a>
*Review and judgement, 2026-12-28.* Before reading the program the reviewer calculated three models in fractions with a program of its own from the equations, then all 32 exact ones of that version, and found every element of $\Gamma^{\mathrm{ns}}$ and every component equal. It found no wrong number, but: a wrong map that all models passed; no second derivation of the nuclear scale; elements of the stream outside the canonical quartets without a control; comparisons called exact that were made after conversion to decimals; inputs that were rounded more than once in the test with few bits; no equal levels; statements of the texts that were wrong or too strong.
The judge confirmed these and closed them: other maps in the molecules with four nuclei, `rohf-degenerate` and `scf-uhf-degenerate` with a new molecule, and the controls above. Changed in the fixture are the maps of two molecules and with them all terms and their scales of the three models that use them; the pair densities and the other 32 models keep their numbers. No factor and no tolerance changed. The program of the reviewer reproduces all 33 exact models of the final file.

The contraction is therefore written over a source of blocks: production gives it the kernels of `integrals`, the test the blocks of the fixture, before the addition over places, so that the map and the order of the additions of M5 are part of the test. This seam is private; the bit comparison with M5 is made through it.

<a id="budgets-c"></a>
### Budgets of part C

$\lvert w\rvert$ is the sum of the magnitudes of the products that form a weight, its multiplicity included. $\lvert I\rvert$ is the magnitude of a derivative integral for **one place** of a function or one operator center, and sums run over the places, not over nuclear derivatives in which they may have cancelled. For the nuclear repulsion the absolute pair contributions of [`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001) take the place of these products, in the test of the components and in that of the sum, where each end of a pair counts. Propagation as in [part B](#budgets-b); inputs from the fixture are rounded once. $64Ke$ is the empirical scale of the parts before, no bound for the uncompensated additions of the loop.

<a id="scales-c"></a>
*Reading of the first two rows,* fixed on 2026-12-28 before the C++ code. The [verifier](#oracle-c) and a test that forms the scales itself use the same one.

- Every factor of a product enters with its magnitude. A total over the spins enters with the sum of the magnitudes of both, $\lvert P^{\alpha}\rvert+\lvert P^{\beta}\rvert$ and not $\lvert P^{\alpha}+P^{\beta}\rvert$, likewise $D$: a sum that cancels would leave a budget of zero where rounding is not zero. $T$ and $V$ count apart. Derivative blocks of the fixture are exact.
- Two-electron weights: $\tfrac12\lvert P_{\mu\nu}\rvert\lvert P_{\lambda\kappa}\rvert+\tfrac14\sum_{\sigma}(\lvert P^{\sigma}_{\mu\lambda}\rvert\lvert P^{\sigma}_{\nu\kappa}\rvert+\lvert P^{\sigma}_{\mu\kappa}\rvert\lvert P^{\sigma}_{\nu\lambda}\rvert)$ for the reference, with $\lvert P\rvert$ as above; all products of [`RSP-EQ-021`](../formulation/gradients/correlated-gradients.md#rsp-eq-021) with one $D$ for the separable part; those of [`RSP-EQ-022`](../formulation/gradients/correlated-gradients.md#rsp-eq-022) or [`RSP-EQ-023`](../formulation/gradients/correlated-gradients.md#rsp-eq-023) for the rest, with $2\lvert t_{ij}^{ab}\rvert+\lvert t_{ij}^{ba}\rvert$ for $\tilde t$.
- Overlap term: $\sum_{\sigma}(\lvert P^{\sigma}\rvert\lvert F^{\sigma}\rvert)\lvert P^{\sigma}\rvert$ for the reference, products of matrices of one spin; $\lvert\Omega_{\mathrm c}\rvert$ for the correlation part.
- Dropped modes, by the rules of [part B](#scales-b), from left to right, with the error $e\lvert x\rvert$ for $\mathbf u$, $s$, $F$, $P$ and $\mathcal M_{\mathrm c}$: $n=\sum_{\sigma}((\mathbf u_{j'}^{T}F^{\sigma})P^{\sigma})\mathbf u_j$ or $(\mathbf u_{j'}^{T}\mathcal M_{\mathrm c})\mathbf u_j$; $b=s_j-s_{j'}$ with $\delta b=e(\lvert s_j\rvert+\lvert s_{j'}\rvert)$; $q=n/b$; $N=(\mathbf u_{j'}^{T}S^{(A\iota)})\mathbf u_j$; the sum of $qN$, twice this for the reference. In the first product of $N$ the sum of the magnitudes of the places takes the place of $\lvert S^{(A\iota)}\rvert$. This propagated error replaces the sum $\sum\lvert w\rvert\lvert I\rvert$ for this term. The scales of the fixture are formed with $e=2^{-23}$ for all types, a choice; with a smaller $e$ they are smaller by at most $1.2\cdot10^{-7}$ of themselves.
- Computed matrices: $\delta D$, $\delta\Omega_{\mathrm c}$, $\delta\mathcal M_{\mathrm c}$ of parts B and B2 and $\delta t=64Ke(L/\gamma)M/\lvert\Delta\rvert$ of [part A](#tests-a) in place of the matrix in the same sums; for the dropped modes $(\lvert\mathbf u_{j'}\rvert^{T}\delta\mathcal M_{\mathrm c})\lvert\mathbf u_j\rvert/(\lvert b\rvert-\delta b)$ times $\lvert N\rvert$.
- $F^{\sigma}$ is an input of these rows. The rounding of an $F^{\sigma}$ that the loop forms itself from $h$, the integrals and $P^{\sigma}$, as M5 does with compensated sums, is **outside** these budgets. Measured on the models with plain sums, 24 and 53 bits: the overlap term of the reference then uses at most $4.5\cdot10^{-3}$ of its budget instead of $3.6\cdot10^{-3}$, the dropped modes $7\cdot10^{-4}$ instead of $5\cdot10^{-4}$, and the largest share of all terms stays $5.9\cdot10^{-3}$. This is no bound, since $\lvert F\rvert$ can be small where $h$ and the two-electron part cancel. Nothing is widened for it. If a result misses its budget with the formed $F^{\sigma}$ alone, the error of $F^{\sigma}$ against the file is shown first and the owner decides.

| Comparison | Budget | Kind and reason |
| --- | --- | --- |
| $\Gamma^{\mathrm{ns}}$ of every pair of shells against the fixture, every element | $64Ke$ times the same sum with magnitudes, plus the propagated error of $t$ if it is computed | Rounding |
| Each term on the fixture, matrices and $t$ given | $64Ke\sum\lvert w\rvert\lvert I\rvert$. Dropped modes: $\mathbf u_j$ and $s_j$ are inputs of the fixture, rounded once; both projected matrix elements, the difference $s_j-s_{j'}$ and the quotient are propagated by the rules of part B | Rounding |
| The same with the matrices of parts A, B, B2 | The row above plus the propagated errors of $D$, $\Omega_{\mathrm c}$, $\mathcal M_{\mathrm c}$, $t$ times $\lvert I\rvert$; for the dropped modes the error of $\mathcal M_{\mathrm c}$ in the numerator | Rounding and residual |
| Canonical against full loop with the kernels, random weights averaged by the test, repeated shells, d functions | $64Ke\sum\lvert w\rvert\lvert I\rvert$ plus $\sum\lvert w\rvert\,\delta I$ with the tolerance $\delta I$ of the [kernels](gradients.md#part-a-implementation-record) for each integral | Rounding |
| RHF against UHF on **one** determinant, stationary and at a residual, each term | Sum of the budgets of both | Exact equality without rounding |
| Closed shell given as ROHF against RHF, the same determinant, stationary in the precision of the fixture, each term | Sum of the budgets of both | At a residual the two differ in first order. [`RSP-EQ-120`](../derivations/gradients/rohf-response.md#rsp-eq-120) is the difference of two right-hand sides and no tolerance of a gradient |
| Closed shell as ROHF against RHF, and symmetry on against off, on molecules, each with an SCF of its own on the same branch, with the same retained and frozen spaces, at the same nuclear positions in the same axes (the run without symmetry takes the projected geometry of the run with symmetry). MPFR(512) with the thresholds of the energy differences below, each component of the total. The residuals reached are recorded; another point or another branch makes the comparison invalid | $10^{-100}$ hartree/bohr | Residuals of $10^{-120}$. In binary64 the differences are recorded; there the row for the default thresholds decides |
| Without correlation part: all electrons frozen | Correlation terms exactly zero | |
| `reference` against `hf_gradient`; all M5 outputs before and after | Equal bits | |
| Sum of the forces of each of the ten terms | $64Ke\sum\lvert w\rvert\lvert I\rvert$ over the centers | Rounding |
| Gradient against energy differences $\delta(h/2)$, below, with $E_{\mathrm{raw}}$ and with $E_{\mathrm{rc}}$, each for itself | $2\lvert\delta(h)-\delta(h/2)\rvert+10^{-100}$ hartree/bohr | Truncation, by its own estimate: a leading error in $h^4$ is $\tfrac{16}{15}$ of the difference at $h$ and $\tfrac1{15}$ at $h/2$. The floor holds only with the measured noise below it |
| Torque in the same runs, no dropped mode or solid harmonics | $10^{-100}$ hartree | Residuals of $10^{-120}$ |
| Binary64 with default thresholds against MPFR(512), ordinary molecules | $10^{-8}$ hartree/bohr for each component | The M5 limit, also that of the black-box comparison |
| Any accepted memory limit, densities, response and contraction | Equal bits | No batches in these phases. The energy phase of M6 has batches; its record of them depends on the limit |

<a id="near-dependence-budget"></a>
*Budget of the term of the amplitudes in a nearly dependent basis,* added on 2026-12-29 with the [correction](../design/mp2-gradients.md#exchanged-pairs) of the exchange of the two pairs. One determinant: orbitals and levels of a run in binary64, taken as exact numbers. The program contracts its amplitudes and weights in binary64; the wide type gives the number itself as $\sum t\,(ia|jb)^{(A\iota)}$ over orbitals, with $t$ from integrals of the wide type, no weight over functions and no canonical quartets. The errors of the program are

- those of its amplitudes. The part that is symmetric under the exchange of the pairs enters as $\delta t\,(ia|jb)^{(A\iota)}$, with numbers over orbitals and without the size of the coefficients;
- those of the weights and of the loop, products of an amplitude, four coefficients, a derivative and the multiplicity.

The first budget was the rule of the table above, $64Ke$ times the sums of magnitudes, for $\delta t$ with $\lvert C\rvert^4\lvert(\mu\nu|\lambda\kappa)\rvert/\lvert\Delta\rvert$. It adds millions of errors with one sign, is $10^3$ to $10^6$ times as wide as what occurs, and would **not** have seen the fault that the test is for (its effect: $5\cdot10^{-3}$ of this budget). The first version of the test showed this by its control, and a narrower one replaced it:

$$
64e\,\Bigl[\sum(\text{products of the weight})^2+\sum f^2\,(\delta t)^2\,\bigl((ia|jb)^{(A\iota)}\bigr)^2\Bigr]^{1/2},\qquad
(\delta t_{ij}^{ab})^2=\Delta^{-2}\sum_{\mu\nu\lambda\kappa}C_{\mu i}^2C_{\nu a}^2C_{\lambda j}^2C_{\kappa b}^2\,(\mu\nu|\lambda\kappa)^2 ,
$$

with the factor $f$ of $t\,(ia|jb)^{(A\iota)}$ in the sum, both terms of an exchange, and the error of a middle counted twice. It takes the errors as independent, so that their squares add. A product passes four steps of the transformation, the division, four steps of the stream and the loop; with sums of $n\le15$ terms each step adds at most $n/3$ squares of $e/\sqrt{12}$ on average, together about $2e$. The factor 64 leaves a factor of about 30 for what this estimate neglects. It is no bound.
*Control:* the amplitudes get a part that changes its sign under the exchange, of $64e$ times $\lvert\delta t\rvert$, the size that the budget allows for an amplitude. The result must stay within the budget, and the number that this part would add if one order of the pairs were taken must be more than ten budgets.

<a id="energy-differences-c"></a>
**Energy differences.** The decisive test. MPFR with 512 bits, SCF thresholds $e^{9/10}$ and $e^{4/5}$ and `mp2_response` $e^{4/5}$, symmetry off. $\delta(h)=[8(E_{+h}-E_{-h})-(E_{+2h}-E_{-2h})]/12h$ with $h=2^{-40}$ and $2^{-41}$ bohr, energies of the production program with orbitals converged at each point. At **every** point the differences are formed twice, and both must fulfil the row above:

- with $E_{\mathrm{raw}}$. This path contains neither the response nor $D$, $\Omega$, $\Gamma$ or a derivative integral; it shares only the energy with the gradient;
- with $E_{\mathrm{rc}}$, the energy that later parts use with the gradient. It contains $\mathbf z$ and with it $D^{(0)}$, $\Theta$ and the solution of the response equation. It tests the **pair** of energy and gradient and is no independent evidence for the response, however small the correction is. The difference of the two slopes is recorded.

*Noise.* The residuals reached at each point, $r_{\mathrm F}$ and $s_z$, are recorded; the thresholds alone are no evidence. The coefficients of the formula add up to $\tfrac32$. With the largest value over the points, $\tfrac32\max\lvert E_{\mathrm{rc}}-E_{\mathrm{raw}}\rvert/(h/2)$ and $\tfrac32\cdot64Ke\max\lvert E\rvert/(h/2)$ must each lie below $10^{-100}$ hartree/bohr. A case that misses this has no result; the floor is not raised.

| Molecule | Reference, basis | Frozen | Reason |
| --- | --- | ---: | --- |
| Water, distorted, all components | RHF, 6-31G | 0, 1 | Closed shell |
| Ammonia, distorted, all components | RHF, STO-3G | 1 | No symmetry |
| Four hydrogens of the [truncation case](gradients.md#oracles-b), three retained orbitals | RHF; its cation, a doublet, with UHF and ROHF | 0; 1 for ROHF, where singles alone remain | A dropped mode with correlation; the test also shows that the correlation part is needed. The triplet has no virtual alpha orbital and no correlation |
| OH, NH2 at a bent geometry | UHF, 6-31G | 0, 1 | Different orbitals and cores of the spins |
| NH2, CH2 ($^3B_1$) at the geometries of the [table below](#rohf-forces-external) | ROHF, 6-31G | 0, 1 | One and two open orbitals, singles |
| O2, same table | ROHF, 6-31G | 0, 2 | A solution that is a saddle point |
| Water with d functions, two components | RHF, 6-31G*, Cartesian and solid harmonics | 1 | Shell sizes 5 and 6 |
| One helium and one lithium atom | RHF; UHF, ROHF | 0 | Gradient zero |

Retained rank, frozen sets and overlap of the occupied spaces are recorded at each point; a point with another set makes the case invalid, not passed. Cases above the [time target](README.md#test-run-time) carry the label `long`; the short run keeps one case for each reference.

<a id="tests-c"></a>
### Tests of the gradient

- *Fixture,* all [models](#oracle-c), through the private seam for the blocks, in **all** types:
  - $\Gamma^{\mathrm{ns}}$ from the stream: for every pair of shells $\mathrm M\ge\mathrm N$ the **whole** block of `fill`, every $\lambda,\kappa$ up to $\mathrm M$, both orders and also behind $(\mathrm{MN})$; the elements that the file does not list follow from the symmetry. The test counts the elements it compared.
  - *Given matrices, required in every type:* each of the ten terms and the total with the matrices and amplitudes of the files, each input rounded once to the type and not as a quotient of a rounded numerator and denominator. This is the test of the contraction; the budgets for computed matrices are too wide to replace it, in binary32 for most components.
  - $F^{\sigma}$ once from the file and once formed by the loop, both against the same budget; the [rule](#scales-c) for a miss of the second alone holds.
  - *Computed matrices:* the same with $D$, $\Omega_{\mathrm c}$, $\mathcal M_{\mathrm c}$ and $t$ of parts A, B and B2, in every type. The budget takes $\hat{\mathbf z}$ from the run, and as $\sigma$ its residual formed with guard digits, not the reported $s_z$. Evidence comes from the wider types.
  - Where a scale is zero the result is exactly zero. A scale that is null means no correlation part or no stream; the reference terms are compared all the same.
  - Equal levels: `rohf-degenerate` and `scf-uhf-degenerate` with the orbitals of each level turned, every level by another angle, and $t$ along; the same results, budgets formed by the test from the turned numbers.
  - The three files are joined by the member `source` and the name.
  - Given matrices are necessary, not sufficient. They show the contraction for these inputs. The inputs need the tests of parts A, B and B2 on the same files in the same type, the assembly needs the run with computed matrices, the energy differences and the kernels with the full loop.
- *Each term alone,* on molecules in MPFR(512) for one case of each reference: the relaxed density with a one-electron operator that depends on $x$ through $h$ alone (the potential of a point charge that is moved), against differences of energies: the one-electron term is separated from all others. The charge acts on the electrons only; its interaction with the nuclei is left out of the energies. Points, formula and budget of the energy differences.
- *Two separated systems* at 200 bohr, H2 and He, RHF; H and H2, high spin, MPFR(512): for each component the correlation part of the whole minus those of the parts equals the difference quotient, formula and budget as above, of the **correlation interaction energy** $\Delta E=\Delta(E_{\mathrm{rc}}-E_{\mathrm{HF}})$, whole minus parts. The size of both is recorded. An interaction energy is no limit for a force, and that of the determinants says nothing about dispersion.
- *Invariance:* shifted and rotated input; the total rotates along. Permuted atoms and shells.
- *Spaces:* degenerate levels turned inside a level; a core around a whole level, and a frozen level of two equal ones turned inside, which the fixture does not have; one spin without active orbitals; no virtual orbital; an empty stream.
- *Singular response:* OH and CH: the gradient with $\mathbf z+m\mathbf l$ minus the gradient with $\mathbf z$, for solutions of parts B and B2, equals $2m\,\mathbf l^{T}\mathbf g_x$ within the budgets $64Ke\sum\lvert w\rvert\lvert I\rvert$ of **both** contractions plus $2\lvert m\rvert\,\lVert\mathbf l\rVert_1$ times the error of $\mathbf g_x$; for displacements along the axis the projection is zero within that error. $\mathbf g_x$ comes from differences of the conditions in MPFR(512), points and formula as above, error $2\lvert\delta(h)-\delta(h/2)\rvert+10^{-100}$. The orbitals of the center are **not** converged again: they are projected on the retained space of the displaced point and orthonormalized symmetrically, which to first order is the change with $K=0$ of the [derivation](../derivations/gradients/correlated-gradients.md#rsp-eq-124).
- *Inputs of the contraction.* Two values of `response_residual` on both sides of the gate of the torque, the weights unchanged: equal bits in every term, and the warning in one of them only; `reference` with its warnings unchanged. The calls of the overlap reduction after the SCF are counted: exactly one for response and contraction together. A reduction of another rank, a negative residual and a NaN: refused.
- *Reference part:* `reference` of runs with a correlation part that is **not** zero against `hf_gradient`, diagnostics and warnings included, in all types, with and without a dropped mode, bit for bit.
- *Memory:* the least number of bytes is accepted, one less is refused, for the planner of this phase and for the whole plan; the counting allocator finds the planned bytes, for all types, closed shell, two spins, padded amplitudes, a spin without amplitudes; no stream at all, with singles and without; all orbitals frozen with a padded block of zeros. In the last three the phase needs $T$ alone.
- *Errors* of the table in the design, in its order, two at once; a NaN in one derivative integral, one weight, one amplitude.
- *Unchanged:* all M5 programs over all inputs of `regressions/` and `samples/`, bit for bit.

<a id="rohf-forces-external"></a>
### Black-box comparison of ROHF forces

Owner decision of 2026-12-26: forces of ROHF are accepted against differences of PySCF total energies, within $10^{-8}$ hartree/bohr for each component; the limit is not widened, and the owner is asked if one component fails. Everything below is **fixed before any MahoQC force exists**. The rules of the [energy comparison](mp2.md#rohf-external) hold: total energies only, no page generated from the program, `sys.tracebacklimit = 0`. The comparison needs a program and is run with part D at the latest. Forces of ROHF may be called internally verified only after all rows of this part have passed; their acceptance needs the comparison in addition.

| System | Coordinates in bohr | Basis | Frozen |
| --- | --- | --- | ---: |
| NH2 $^2B_1$ | N (0.02, 0.05, 0), H (1.55, 0, 1.20), H (−1.45, 0, 1.15) | 6-31G | 0, 1 |
| CH2 $^3B_1$ | C (0, 0.03, 0), H (1.90, 0, 0.62), H (−1.80, 0, 0.70) | 6-31G*, solid harmonics | 0, 1 |
| O2 triplet | O (0, 0, 0), O (0.10, 0.20, 2.25) | 6-31G | 0, 2 |

- *Settings.* Version 2.15.1, one thread, `ROHF` with energy tolerance $10^{-14}$, orbital gradient $10^{-10}$ and at most 120 iterations, started from the density of the reference geometry; `MP2` on it with `frozen` absent or the number given. A point that has not converged is computed again and never used.
- *Same state.* Reference and total energies of both programs agree within $10^{-9}$ hartree at the geometry of the table for each core. In a trial of the preparation PySCF gave $-55.529512377571$, $-38.912094706909$ and $-149.528477027195$ hartree for ROHF, $-55.617380322704$, $-38.999890390315$ and $-149.795144821877$ for the total with all electrons and $-55.616305112235$, $-38.997876301834$ and $-149.793144559235$ with the core. MahoQC with the basis data of the repository [differs from these nine numbers](#part-c-preparation-numbers) by $9\cdot10^{-9}$ to $6\cdot10^{-8}$ hartree in the same states; this is open for part D, and no limit changes. For every displaced point MahoQC records convergence, final residual and the overlap of the occupied, frozen and active spaces of each spin with the reference. Of the external program only its total energies, that it reports convergence and its documented settings are used; no orbital, frozen set or other member of an object is read. Which orbitals it freezes therefore stays unknown.
- *Differences.* The formula above with 0.005 bohr, repeated with 0.0025 bohr; both must agree within $3\cdot10^{-9}$ hartree/bohr, and **each** of them must agree with the gradient of MahoQC within $10^{-8}$ in every component. The quotient is $\mathrm dE/\mathrm dR$, the gradient and not the force, which has the opposite sign. Estimated error at 0.005 bohr: truncation up to $9\cdot10^{-10}$, seen for the ROHF energy where the program has its own analytic force, and $2\cdot10^{-9}$ from the SCF residual. These are estimates.
- *O2* is a saddle point of the ROHF energy. The comparison follows this solution.
- *What it does not show:* frequencies, dropped modes, and which orbitals the program freezes, beyond the total energies.
- *Li3,* optional and without effect on the acceptance: published geometry of [Lauderdale et al.](../references/bibliography.md#lauderdale-1992).

RHF and UHF, all electrons and frozen core: gradients of PySCF through its documented user interface for water, distorted ammonia, OH and NH2, limit $10^{-8}$ hartree/bohr, with the settings of the [M5 comparison](gradients.md#black-box-comparison-plan), at the same time.

Made on 2026-12-29: [results](#part-d-step-3).

<a id="calibration-c"></a>
**Open calibrations of part C**, recorded with all numbers ([made](#part-c-calibration) on 2026-12-28; the owner decided the constants of the noise the same day):

(1) $c_{\mathrm S}$ and $c_{\mathrm R}$ of the [noise](../design/mp2-gradients.md#gradient-noise), for the molecules above and all three references, in binary64, error of $g$ against MPFR(512). A looser input cannot serve, since $\tau_{\mathrm S}$ and $\tau_{\mathrm R}$ are never larger than their defaults, $2^{-36}\approx1.5\cdot10^{-11}$ hartree in binary64. Two series take its place, each with the two sources of the residual apart and together:

- *accepted runs* with thresholds from the default downwards, until the error no longer falls;
- *a test below the gates:* determinants and response vectors that are not finished, with residuals from the default up to $10^{-6}$, handed as views to the functions behind the checks, as in the order test of part B. No gate of the production code is changed or passed by.

Recorded for each run: requested and effective limits, $r$ of the last SCF row, $r_{\mathrm F}$, $s_z$, the error of each component, the error of the tightest run as floor, and, for the two separate series, the ratio of the absolute error of a component to $r$ (SCF) or to $s_z$ (response). $c_{\mathrm S}$ and $c_{\mathrm R}$ are the largest of these ratios over ordinary molecules. In the combined series the error is compared with $c_{\mathrm S}r+c_{\mathrm R}s_z$; no constant is fitted there. A ratio is formed only for a positive denominator and an error above ten times the floor. "At the floor" is recorded only for errors of at most ten times the floor. Every denominator of zero is reported apart with its error and without a ratio. OH near its zero mode is no part of it, H2 with UHF near the instability is reported apart;
(2) factor 16 of the torque gate, from the same runs and only where the [sum rule](../formulation/gradients/correlated-gradients.md#sum-rules) for rotations holds: the part of the torque above the rounding term of the M5 gate, divided by $r+s_z$ only if this sum is positive; otherwise that part alone is recorded. It stays a policy for a warning; (3) the covariance defect in units of $e\,g_{\mathrm{scale}}$ for water, ammonia, methane and O2, and the factor 256; (4) errors in the four types with default thresholds, recorded as in M5; (5) time and share of derivative integrals. If a correct program exceeds a gate, the cause is shown and the owner decides.

### Mutations of the code, part C

| Fault | Found by |
| --- | --- |
| Factor 2 for opposite spins missing; $\tilde t$ replaced by $t$ | Fixture |
| Only one assignment of $\mu,\nu$; $\lambda,\kappa$ not averaged | Fixture; canonical against full loop |
| $D_{\mu\nu}P_{\lambda\kappa}$ without its image; exchange with the other spin; product of two $D$ added | Fixture |
| $D^{(0)}$ or $D'$ in place of $D$ | Energy differences; one-electron operator |
| Multiplicity wrong for equal pairs; stream shifted by one shell; buffer of the last pair used again | Canonical against full loop; fixture |
| Occupied columns only, or projected matrix, in $\mathcal M_{\mathrm c}$; factor 2 of M5 applied to it | Truncation case |
| Whole $\Omega$ added to the reference part; sign of $\Omega_{\mathrm c}$ | All frozen; energy differences |
| Dropped modes from a second reduction with another cut; $s_z$ left out of the gate or taken into the diagnostics of `reference` | Inputs of the contraction |
| Buffer or arrays counted without a stream; an inactive spin in the maximum | Planner and counting allocator |
| Derivative block given to the wrong nucleus | Fixture, every component, with shells on three nuclei; energy differences of molecules. The sums of the forces do **not** see it |
| Derivative of one place of an integral left out or used twice | Fixture; sums of the forces |
| Correlation added into the accumulators of the reference | Bit comparison |
| $\alpha\beta$ block read without exchange for $\beta\alpha$ | Fixture with $N_{\alpha}\ne N_{\beta}$ |
| Array with one transformed index left out of the plan | Counting allocator |
| $E_{\mathrm{raw}}$ returned as $E_{\mathrm{rc}}$ | Order test with turned orbitals: ratio of the errors as in part B. A threshold above the default does not loosen the SCF |

<a id="visible-c"></a>
*What the budgets can see.* Each row is one change of the equations in the order of the design, evaluated in binary64 on the 37 models with the inputs of the fixture. Its largest effect on a component of a term is divided by the budget of binary32, for given matrices, but for the last row. "Models" counts those in which a component exceeds its budget.
For given matrices the count is the same in the wider types and the ratios are larger, by $2^{29}$ in binary64. For computed matrices this does not hold: their scales have a residual part and differ between binary32 and the wider types; the last row is with $\sigma=0$. No production code was run.

| Change | Model with the largest ratio | Ratio, binary32 | Models |
| --- | --- | ---: | ---: |
| Opposite spins counted once: half of them, for RHF $t_{ij}^{ab}-t_{ij}^{ba}$ | `rohf-closed-dropped` | 2.6e3 | 24 |
| $t$ for $\tilde t$ | `rhf-residual` | 436 | 4 |
| $2t$ for $\tilde t$ | `rhf-dropped` | 1.7e3 | 5 |
| One assignment of $\mu,\nu$, taken whole | `scf-uhf-degenerate` | 5.1e3 | 28 |
| One assignment of $\mu,\nu$, the other left out | `scf-uhf-degenerate` | 5.0e3 | 30 |
| $\lambda,\kappa$ not averaged | `rohf-closed-dropped` | 5.3e3 | 29 |
| $D_{\mu\nu}P_{\lambda\kappa}$ for the mean of it and its image | `rohf-no-virtual` | 5.8e3 | 32 |
| The image left out | `rohf-no-virtual` | 6.0e3 | 32 |
| Exchange with the density of the other spin | `uhf-no-beta` | 3.0e3 | 22 |
| Product of two $D$ added | `rohf-dropped-residual` | 776 | 32 |
| Multiplicity without $[(\mathrm{MN})\ne(\mathrm{KL})]$ | `uhf-no-virtual` | 6.9e3 | 37 |
| Multiplicity without $[\mathrm K\ne\mathrm L]$ | `uhf-no-virtual` | 2.1e4 | 37 |
| Multiplicity without $[\mathrm M\ne\mathrm N]$ | `uhf-no-virtual` | 9.9e3 | 37 |
| Multiplicity 2 for $(\mathrm{MNMN})$, $\mathrm M\ne\mathrm N$ | `uhf-no-virtual` | 3.5e3 | 37 |
| Stream one shell behind | `scf-uhf-degenerate` | 9.1e3 | 30 |
| Buffer of the last pair used again | `scf-uhf-degenerate` | 8.2e3 | 30 |
| Place of $\kappa$ left out | `scf-rhf-dropped` | 4.7e3 | 37 |
| Place of $\mu$ twice, that of $\nu$ left out | `scf-uhf-degenerate` | 5.9e3 | 37 |
| Block of $\nu$ given to the nucleus of $\mu$ | `scf-uhf-degenerate` | 3.3e3 | 37 |
| Blocks of $\lambda$ and $\kappa$ exchanged | `uhf-no-virtual` | 1.8e4 | 37 |
| Nucleus of the shell with the index modulo two | `scf-rhf-dropped` | 3.6e4 | 4 |
| The same modulo three | `scf-uhf-degenerate` | 1.7e4 | 1 |
| The two one-electron blocks exchanged | `rohf-no-closed-residual` | 6.6e4 | 37 |
| Operator center given to the next nucleus, correlation part | `rohf-degenerate` | 4.6e4 | 32 |
| Operator centers left out, correlation part | `uhf-no-beta` | 3.2e4 | 32 |
| $\alpha\beta$ block read as $\beta\alpha$ without exchange | `scf-uhf-degenerate` | 2.2e3 | 14 |
| $D^{\alpha}$ and $D^{\beta}$ exchanged | `uhf-no-beta` | 3.0e3 | 22 |
| Sign of $\Omega_{\mathrm c}$ | `rohf-no-closed-residual` | 6.6e4 | 32 |
| Whole $\Omega$ in the reference part | `rohf-two-dropped` | 1.0e4 | 32 |
| Factor 2 of M5 applied to $\mathcal M_{\mathrm c}$; $\mathcal M_{\mathrm c}$ transposed or projected | `scf-uhf-degenerate` | 2.2e3 | 10 |
| Second dropped mode left out | `scf-uhf-degenerate` | 1.2e3 | 2 |
| Occupied columns only in $\mathcal M_{\mathrm c}$, evaluated for RHF alone | `scf-rhf-dropped` | 932 | 2 |
| $D^{(0)}$ or $D'$ for $D$, against the budget of computed matrices | `scf-rhf-dropped` | 6.0 | 4 (binary64: 32) |

The correct formulas use less than 0.006 of a budget in the same evaluation. A last element $\lambda=\kappa$ of the block of `fill` that is zero for $\mathrm M>\mathrm N$ changes **no term** in any model, since no quartet reads it; the comparison of the whole square sees it in 26.

<a id="needed-c"></a>
*Models that the C++ test must not leave out*, in any type and with given matrices, because few or no others see the fault:

| Fault | Seen by |
| --- | --- |
| $t$ for $\tilde t$ | `rhf-2-2`, `rhf-core`, `rhf-residual`, `scf-rhf-dropped`. In `rhf-dropped` there is one active hole, and then $\tilde t=t$ |
| Occupied columns only in $\mathcal M_{\mathrm c}$ | `rhf-dropped`, `scf-rhf-dropped` (evaluated for RHF alone) |
| Second dropped mode left out | `rohf-two-dropped`, `scf-uhf-degenerate` |
| Other faults of $\mathcal M_{\mathrm c}$ | the ten models with a dropped mode |
| Nucleus of a shell by its index modulo two; operator center of the fourth nucleus left out | `scf-rhf-dropped`, `scf-uhf-dropped`, `scf-uhf-degenerate`, `scf-rohf-dropped` |
| Nucleus by the index modulo three, a fourth shell | `scf-uhf-degenerate` alone |
| $\alpha\beta$ block read without exchange | the fourteen with $N_{\alpha}\ne N_{\beta}$ and doubles of opposite spins |
| Doubles of beta alone left out | `uhf-no-alpha-virtual`, `rohf-no-virtual` |
| Doubles of alpha alone left out although beta has electrons | `uhf-beta-frozen`, `rohf-3-1-core` |
| Correlation part left out without a stream | `rohf-singles-only`, `rohf-no-virtual-residual` |
| Shells of five and of six functions | `rohf-dropped`; `rohf-two-dropped`, each alone |
| $D^{(0)}$ or $D'$ for $D$ in binary32, computed matrices | `uhf-no-beta`, `uhf-no-alpha-virtual`, `scf-rhf-dropped`, `scf-uhf-degenerate` |

| Item before the code of part C | State |
| --- | --- |
| Notation, references | [Symbols](../formulation/notation.md#m10-contraction-notation), [bibliography](../references/bibliography.md#m10-gradient-references) |
| Notes, derivation, formulation, IDs | [Notes](../notes/mp2/m10-mp2-gradients-notes.md#contraction-comparison), [derivation](../derivations/gradients/correlated-gradients.md), [formulation](../formulation/gradients/correlated-gradients.md), [registry](../provenance/equation-id-registry.tsv) |
| Assumptions | [RSP-AS-001 to 007](../derivations/gradients/rohf-response.md#assumptions) |
| Verification strategy, independent oracle | This part; the [verifier](#oracle-c) with its fixture exists since 2026-12-28, reviewed and judged by AI agents. CTest `correlated-gradient-reference` runs its `--check` |
| Review of the documents | By an AI agent, 2026-12-27; findings judged and entered by another. No human review |
| Acceptance by the owner | 2026-12-30 |

Part C is accepted for a reference when every row is met or its failure is explained and decided, the calibrations are recorded and the outputs of all programs are unchanged. The acceptance of ROHF forces needs the black-box comparison in addition.

<a id="part-c-results"></a>
### Part C, step 1: results (2026-12-28)

The contraction, the pair density for one pair of shells and the [common function](../design/mp2-gradients.md#mp2-gradient-run) are implemented for RHF, UHF and ROHF; what the design had left open is entered there. Written by an AI agent, [reviewed and judged](#part-c-review) by AI agents. **This is the first of two steps and accepts no gradient.** Every budget that this step compares is met in every type. The host is an AMD processor, shared with other work.

*Left open by this step:* the [energy differences](#energy-differences-c) of the table (this step has one component for each reference, with other molecules); each term alone; separated systems; singular responses with displaced points; the comparison of binary64 with 512 bits; the [calibrations](#calibration-c) (1) to (5). All these are in [step 2](#part-c-step-2). The [black-box comparison](#rohf-forces-external), which needs the program of part D, is [step 3](#part-d-step-3) of that part.

**The Hartree–Fock gradient keeps its bits.** Old library (`a55063d`) against new, GCC Release, kernels Haswell, Zen, Sandybridge, Nehalem and Prescott: `hf_gradient` for 15 small molecules, RHF, UHF and ROHF, with and without symmetry, dropped modes, d functions of both kinds, in five types, 375 calls. Every returned number is equal, the sign of zeros included, and so are the warnings.
All programs that link `scf`, 290 runs over every input of `regressions/` and `samples/` as in [part B](#part-b-results), the restart and its replay among them: no difference in the JSON text, 700 binary files, other files, exit status and standard error. Left out are revision, version, start and wall time. 49 runs end with the error that the case expects. Of the libraries `posthf`, `scf_gradient` and the version text in `io` changed.

<a id="part-c-shares"></a>
**Budgets.** Largest share of the budget in each type, over the five kernels and, in the binary types, both compilers; 1 would be the limit.

| Comparison | binary32 | binary64 | binary128 | 256 bits | 512 bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixture, given matrices: $\Gamma^{\mathrm{ns}}$ | 4.3e-3 | 6.2e-3 | 5.5e-3 | 5.5e-3 | 4.8e-3 |
| Terms of the reference, $F^{\sigma}$ from the file | 7.7e-3 | 7.4e-3 | 9.6e-3 | 5.0e-3 | 6.5e-3 |
| The same, $F^{\sigma}$ formed by the loop | 7.7e-3 | 7.4e-3 | 9.6e-3 | 5.1e-3 | 6.5e-3 |
| Terms of the correlation | 6.6e-3 | 4.4e-3 | 3.1e-3 | 3.6e-3 | 3.2e-3 |
| Total | 3.6e-3 | 3.6e-3 | 3.1e-3 | 3.0e-3 | 3.2e-3 |
| Fixture, computed matrices: $\Gamma^{\mathrm{ns}}$ | 4.2e-4 | 4.9e-4 | 4.8e-4 | 5.1e-4 | 3.6e-4 |
| Terms of the correlation | 9.5e-4 | 1.1e-4 | 3.9e-5 | 4.5e-5 | 3.9e-5 |
| Total | 3.6e-3 | 3.6e-3 | 3.0e-3 | 3.0e-3 | 2.6e-3 |
| Equal levels turned: $\Gamma^{\mathrm{ns}}$, all terms, total | 6.3e-3 | 5.6e-3 | 9.6e-3 | 5.3e-3 | 6.5e-3 |
| One determinant in two forms, given matrices | 1.0e-4 | 1.2e-4 | 9.8e-5 | 1.5e-4 | 1.1e-4 |
| The same, computed matrices | 3.5e-6 | 4.3e-6 | 4.3e-6 | 2.1e-6 | 4.3e-6 |
| Canonical against all ordered shells: reference | 2.7e-3 | 9.2e-4 | 1.1e-3 | 1.4e-3 | 1.1e-3 |
| The same: correlation | 1.6e-3 | 2.6e-3 | 1.7e-3 | 1.3e-3 | 1.8e-3 |
| Sums of the forces: fixture | 2.5e-3 | 1.7e-3 | 2.1e-3 | 2.5e-3 | 1.9e-3 |
| Kernels with random weights | 7.6e-4 | 1.2e-3 | 1.2e-3 | 7.9e-4 | 1.2e-3 |
| Molecules | 1.6e-3 | 2.0e-3 | 1.3e-3 | 1.1e-3 | 2.6e-3 |
| Frozen level turned: terms of the correlation | 4.8e-2 | 1.2e-2 | 1.9e-3 | 1.4e-2 | 2.0e-3 |
| $\Gamma^{\mathrm{ns}}$ against plain sums, models by hand | 6.6e-3 | 0 | 0 | 0 | 0 |

The numbers are those of 2026-12-29, after the [correction of the weights](#part-c-weights); six rows changed, none by more than the rounding of another SCF or of the middle of two amplitudes.

- *Fixture.* All 37 models in every type, given and computed matrices, $F^{\sigma}$ from the file and formed by the loop. The budget for given matrices is met with the formed $F^{\sigma}$ too, so that the [rule for a miss](#scales-c) is not used. Where a scale is zero, the number is exactly zero.
- *Stream.* For every pair of shells the whole block of `fill`, 76,556 elements in each type: from active and from padded amplitudes, with the first shells in ascending and in descending order.
- *Scales.* The test forms all scales itself, in binary64, from the [reading of the plan](#scales-c). They agree with those of the file in 29,224 comparisons, with the allowances of [part B](#part-b-shares).
- *Equal levels.* `rohf-degenerate` and `scf-uhf-degenerate` with every level turned by another angle, $t$ along: the numbers of the file, with budgets from the turned orbitals. With the amplitudes of the file the term of the amplitudes changes by more than $10^{-3}$ hartree/bohr.
- *Small weights.* The canonical loop with all weights of the correlation times $2^{-40}$, and `fill` with all amplitudes times $2^{-40}$: the same bits, smaller by this factor, in every type. A budget would not show that small elements are left out.
- *All ordered shells.* Kernels of `integrals`, a d shell of both kinds, an s shell that occurs twice, a p shell; random matrices and a random weight without any symmetry, which the test averages. The test sums over all 256 ordered quartets with weights as they come from the energy. The tolerance $\delta I$ of the kernels is **left out** of the budget, because no bound data exist for this basis; the comparison is stricter than planned.
- *Computed matrices, two of the plan's comparisons on molecules:* the sum of the forces of each term for water, OH, NH2 and H4 with a dropped mode, and the frozen level below.

**One determinant in two forms.** RHF against UHF (`rhf-2-2`, and `rhf-residual` at a residual), RHF against a closed shell as ROHF (`rhf-core`, `rhf-dropped`): each of the ten terms within the sum of both budgets, in every type.

**No correlation part.** All electrons frozen, no virtual orbital, and one active electron of one spin with UHF: all correlation terms are exactly zero, the total equals that of the reference and $E_{\mathrm{rc}}$ that of the determinant. With ROHF the same case has singles: no stream, a plan of $T$ alone, and a correlation part that is not zero. Weights of zero, with and without a stream, change neither the total nor the diagnostics.

<a id="part-c-differences"></a>
**One energy difference for each reference**, 512 bits, thresholds and formula of the [plan](#energy-differences-c), one frozen orbital, shells of one primitive written into the test (seven functions, OH six) and no published basis. Hartree/bohr; the residuals are the largest over seven points.

| | Water, RHF | OH, UHF | NH2, ROHF |
| --- | ---: | ---: | ---: |
| Component | 9.980e-2 | 2.251e-3 | -1.192e-2 |
| Its correlation part | 1.239e-2 | -1.429e-3 | -1.538e-3 |
| Error against $\delta(h/2)$ of $E_{\mathrm{raw}}$ | 6.5e-51 | 2.2e-51 | 3.7e-51 |
| The same, $E_{\mathrm{rc}}$ | 6.5e-51 | 2.2e-51 | 3.7e-51 |
| Limit | 1.9e-49 | 6.7e-50 | 1.1e-49 |
| Slopes of both energies apart by | 6.8e-124 | 5.9e-114 | 3.0e-124 |
| $r_{\mathrm F}$; $s_z$ | 5.7e-126; 1.3e-155 | 5.1e-124; 5.7e-146 | 1.3e-124; 1.1e-155 |
| Noise, corrections; rounding | 6.4e-115; 1.2e-137 | 2.9e-113; 9.7e-138 | 2.4e-114; 8.9e-138 |
| Occupied spaces against the center, square of the largest sine | 7.5e-26 | 7.5e-25 | 8.7e-25 |
| Net torque at the center, limit $10^{-100}$ hartree | 2.1e-126 | 9.8e-146 | 1.3e-124 |

- The errors are a thirtieth of the limit, that is $\tfrac1{15}$ of the difference of both quotients, as a leading error in $h^4$ asks for. The retained rank and the frozen columns are the same at all points.
- *States:* OH is $^2\Sigma^+$ here, NH2 $^2B_1$ ([step 2](#part-c-states)).
- *Same state.* The frozen and the active orbitals of each spin at a displaced point are compared with those of the center in **one** metric, the overlap matrix $S_0$ of the center. With $R=B-A(A^TS_0B)$ the table gives an upper bound for the square of the sine of the largest angle, $\operatorname{tr}(R^TS_0R)/(1-\lVert B^TS_0B-1\rVert)$; the denominator corrects for orbitals $B$ that are orthonormal at their own point only. A point above $2^{-30}$ is refused. The test shows that the spaces are close, not that no other solution lies still closer.
- The energies of the displaced points come from the functions of the run without the contraction; at the center they are compared with the run bit for bit.
- Every point has an SCF of its own from the default start, with the default limit of 200 steps; it took 71, 24 or 25, and 73 steps when this was written. In the first version of the test a displaced point began at the orbitals of the center. OH then did not converge in 200 steps, and the other two took 121 to 123. The cause was not examined then; it is the length of the DIIS history ([record of 2026-12-28](scf.md#diis-history), with the steps that these tests take since). No threshold changed.
- This is evidence for these components, not for the table of the plan.

**Moved, turned and renumbered molecules**, each with an SCF of its own; the largest change of $E_{\mathrm{rc}}$ and of a component, turned back. The plan names no budget for this test. The limits are those of its rows for separate SCF runs, $10^{-8}$ in binary64 and $10^{-100}$ with 512 bits.

| | Water, RHF | OH, UHF | NH2, ROHF |
| --- | ---: | ---: | ---: |
| binary64: shifted; turned; nuclei and shells in another order | 7.8e-14; 5.7e-14; 2.8e-14 | 7.4e-12; 1.6e-11; 7.8e-12 | 6.4e-14; 4.3e-14; 2.1e-14 |
| 512 bits | 9.5e-153; 4.8e-153; 9.9e-153 | 2.5e-125; 1.9e-126; 2.7e-124 | 1.3e-153; 1.9e-152; 2.8e-153 |

Symmetry on and off, water and NH2 in $C_{2v}$, at the same projected positions: at most 4.0e-6 in binary32, 1.7e-13 in binary64, 2.5e-31 in binary128, 4.3e-67 with 256 and 3.7e-140 with 512 bits. The response of a run with symmetry has the bits of a direct call with compensated sums, and not those with plain sums. The covariance defect is below its gate by a factor of at least 37 in all types; no factor is calibrated from this.

**A frozen level of two equal orbitals**, which the fixture lacks: MgH$^+$ with five frozen orbitals, the two $\pi$ orbitals of the 2p level turned by the angle with cosine $\tfrac35$ inside the core. All ten terms are the same within 1.9e-9 in binary32, 2.8e-17 in binary64, 2.4e-35 in binary128, 2.7e-79 and 1.2e-156 with 256 and 512 bits; the rows of the level in $D$ are $3\cdot10^{-4}$ and change. The full budget of computed matrices is $10^{10}$ times as wide here and shows nothing. After this was seen the test was given the stricter budgets for given matrices; the largest share is in the table.

**Inputs of the contraction.** With `response_residual` on both sides of the gate only the warning on the torque of the total changes, no bit of a term, of the total or of the reference. The cutoff of the `GradientProblem` is not read, and a scaled eigenvector in the reduction that is handed over scales both terms of the dropped modes. A run makes no overlap reduction beside that of its point: the calls of the eigensolver of binary64 with the overlap matrix are counted at link time. That $s_z$ reaches the contraction is seen in the common function with a spoiled density, whose torque gives a warning with $s_z=0$ and none with a large one.

**Memory.** The planner against the formula written out for 15 shapes in every type, for active and padded amplitudes; the least number of bytes is accepted, one byte less refused. The heap is measured with an allocator that counts, in these intervals, without a gap from the first to the last: from the last block of the one-electron integrals to the first shell; each call of `begin`; from there to the next `fill`; each call of `fill`; from there to the first quartet, between two quartets and to the next shell; from the last quartet to the end of the contraction. The constructor of the stream is one more. In each interval the largest number of bytes held is compared with the arrays that exist at this place and the matrices that the [design](../design/mp2-gradients.md#contraction-memory) names there: the slice of $t$ in `begin`, the two matrices in `fill`, and in the loop the block of derivative integrals, which the test itself hands over. What is left over is at most 48 bytes in the binary types and 760 with 256 bits, of 64 and 2368 allowed (with MPFR the temporary numbers of a product). An additional array of rank three or four, planted at 16 places of the constructor, `begin`, `fill` and the loop, is found at each, and a third matrix in `fill` as well; an array of so few elements that it fits into the rest is not seen for that shape. The one-electron terms before the first interval are not measured. The amplitudes that the test keeps are measured on the heap as well. For a sixteenth shape, twelve shells of one function, the arrays of the shell before would exceed the plan if they were still held. Without a double the phase holds $T$ alone; the loop then holds nothing beyond that of the reference but the matrix $D$ and four terms. The plan of the energy is the least number of bytes with which `mp2` calculates. A contraction that needs more than 1 MiB (helium with two Cartesian g shells) is refused before the energy is calculated; the test counts, at link time, how often a limit is converted. Limits of 1 and of 4096 MiB give equal bits in all terms, densities, response and both energies.

<a id="part-c-tests"></a>
**Tests.** All are new.

| CTest | Content |
| --- | --- |
| [`correlated-gradient-fixture-*`](../../modules/scf_gradient/tests/test_correlated_gradient.cpp), in parts | The fixture through the private seam for the blocks: stream, given and computed matrices, two forms of one determinant, equal levels, sums of the forces, the scales |
| [`correlated-gradient-cartesian-*`, `-spherical-*`](../../modules/scf_gradient/tests/test_correlated_kernels.cpp) | Canonical loop against all ordered shells |
| `correlated-gradient-reference-*`, `-inputs-*`, `-limits-*` (the same file) | `reference` against `hf_gradient` with weights that are not zero, bit for bit, six determinants, three with a dropped mode; weights of zero; the inputs above; every refusal of the design, with a second fault behind it, among them the net force of the total before the covariance of the reference; numbers that are not finite in each weight, in one derivative integral, in the reduction; an error of a kernel before that of a weight; sums that overflow; the covariance gate; the warning on dropped modes |
| [`correlated-gradient-memory`](../../modules/scf_gradient/tests/test_contraction_memory.cpp) | The heap during the loop, all types |
| [`mp2-pair-density`](../../modules/posthf/tests/test_pair_density.cpp), also with 256 and 512 bits | The weight against plain sums, plan, limits, refusals, an amplitude that is not finite |
| [`mp2-gradient-*`](../../apps/common/tests/test_mp2_gradient.cpp) | The common function: molecules, limits and order of the errors, a reference that does not fit in the planner of the energy, another overlap reduction than that of the SCF, no correlation, frozen level, symmetry, moved molecules, energy differences |

The reader of the fixtures of parts B and B2 changed, which this part shares: a fraction is rounded once, by a long division, and no longer as a quotient of two rounded numbers, and each eigenvector of the overlap stands beside its eigenvalue. The response had needed only their number.

*Runs* after the last change of the code, by name, all tests of `posthf`, `response_gradient`, `scf_gradient`, of the common function and those that use the changed code: GCC Debug with sanitizers 127 and with all types 273, Clang Release 127, GCC Release with all types 273. All pass, without a warning of the compilers. No whole suite was run.
With sanitizers and all types `mp2-gradient-difference-nh2-512` takes 31 to 32 s when no other test runs, a little above the [target](README.md#test-run-time) of 30 s. About 23 s of this are the SCF calculations of seven points. It stays in the default run without the label `long`, since it is the one energy difference for ROHF, and nothing was found that makes it shorter without loss of a point, of digits or of a check. Beside other tests, on a host with much other work, the new tests took at most 42 s. In Release this one takes 3.2 s.

<a id="part-c-mutations"></a>
**Mutations.** 167 faults, one at a time in scratch copies, compiled apart and linked to the libraries and the tests of the GCC Release build, every type run apart; 17, which use a number that is not valid, in the Debug build with sanitizers instead. 165 are found.

| Group | Faults | Found by |
| --- | ---: | --- |
| Plan, the [table](#calibration-c) with the tables of [visible faults](#visible-c) and [needed models](#needed-c) as far as they concern the code of this step, taken apart | 45 | Fixture; for the reduction and $s_z$ `inputs`, for the plan `mp2-pair-density` and the counting allocator, for $D^{(0)}$ in place of $D$ the energy differences, for $E_{\mathrm{raw}}$ as $E_{\mathrm{rc}}$ `mp2-gradient-molecules` |
| Own: stream, loop, every test of a form or a number, order, plans, common function | 68, one not found | All tests |
| Own, small: a relative error of $10^{-12}$ in each of the five weights; elements below a limit from $10^{-4}$ to $10^{-10}$ left out | 12 | Fixture; for the elements left out the comparisons with a factor $2^{-40}$ |
| Of the [judgement](#part-c-review): one more array at 17 places, order of the errors, each new refusal, the forms of the stream that changed | 42, one not found | Counting allocator; `limits` of both programs |

- *Not found:* a scratch matrix in `fill` for the particles of the last spin alone: this spin has the most in every determinant that the SCF makes, since the electrons of beta are not more than those of alpha; for another one a view would refuse the size. And the test of $\mathcal M_{\mathrm c}$ for numbers that are not finite. Without it the term itself is not finite and is refused with the same text. The test stays, because a product of matrices may leave out a factor that is zero; none of ours did.
- *Types.* In binary32 the two above are not seen, nor the five errors of $10^{-12}$, which are no fault there, nor $D$ of a closed shell not halved and $D^{\alpha}$ handed over twice in the common function. The last two are found by the energy differences alone, with 512 bits, where the net torque of the center shows them first. $D^{(0)}$ for $D$ is refused in every type, because the product that this fault forms over the basis functions is not exactly symmetric; before there was a test of the symmetry the energy differences found it.
- *Faults that leave an array.* A `begin` without the test of its shell reads outside a list and then reserves an arbitrary amount of memory, in one run 212 GB. The Debug build stops at the read, before any allocation, and this is what counts as found; it is not run in Release any more. `fill` without a shell and `fill` with a block of another size are stopped in the Debug build in the same way.
- *First rounds.* The following had passed, and a test was added or changed for each: $s_z$ in the gate of the reference, the array with one transformed index, the spin without doubles in the maximum, the widest shell, the arrays of the shell before, $\Omega_{\mathrm c}$ and the separable term not finite, `fill` before `begin`, $s_z$ not handed on, plain sums with symmetry, the plan after the energy, and small elements left out of the weights and of $D$.
- *Not planted here:* occupied columns alone or a projected matrix in $\mathcal M_{\mathrm c}$, which belongs to the [response](#part-b-mutations).

*Not shown by this step:* what it left open above; four shells on four nuclei with the kernels; molecules with more than ten functions; equal bits on another computer; a human review.

<a id="part-c-review"></a>
**Review (2026-12-28).** By Pi, GPT 6.3 Astra, with equations written down before the code was read, two models of the fixture calculated with rational numbers from the inputs (largest difference in binary64 $2.9\cdot10^{-13}$ for a component), 26 faults in the stream and the loop, all found in at least one type, and the comparison of the outputs of the old programs and of the old library repeated. No wrong number was found. Judged and corrected by Pi, Claude Opus 5.6, the model of the author, in another session:

- *A number used before it was tested.* The new public planner of the energy read the first and second spin of a reference without a look at their number, and an empty reference ended the program. It is refused now, as is one of another determinant. The new functions of `posthf` and `scf_gradient` were searched for the same fault; one more was found and closed in `correlated_gradient`, the nucleus of a shell that the molecule does not have. `hf_gradient` has the same gap since M5 and was left as it is.
- *Order of two errors.* The covariance of the reference was tested before the net force of the total. The tests of the covariance come last now, as the design orders them; those of `hf_gradient` alone kept their place.
- *Memory.* The test did not see a second block inside `fill`. It measures without a gap now, see above.
- *Sums of the forces.* The comparison with computed matrices had used the budget with the errors of these matrices, which do not enter a sum that vanishes for any weights. It uses that of given matrices now; no other budget changed.
- *Inputs.* A final SCF residual that is not finite would have silenced the warning on the torque, an asymmetric $D$ or $\Omega_{\mathrm c}$ would have given a wrong gradient, and a reduction with other eigenvalues than those of the SCF was accepted. All three are [refused](../design/mp2-gradients.md#contraction-errors).
- *Same state and torque* of the energy differences: the test had taken an overlap of orbitals that are normalized in two metrics for a cosine, and had not compared the torque with its limit.
- *Less work* in the stream: the test for doubles once for each object, and one scratch matrix in `fill`.

<a id="part-c-step-2"></a>
### Part C, step 2: results (2026-12-28)

The evidence that step 1 left open, but for the [black-box comparison](#rohf-forces-external), which needs the program of part D. Written by an AI agent, [reviewed and corrected](#part-c-step-2-review) after a judgement by AI agents. No production code changed. Every comparison made here is met. The black-box comparison is [met as well](#part-d-step-3) since 2026-12-29, and the owner [accepted the gradients](#part-d-acceptance) the same day.

*Programs.* [`test_mp2_gradient_slopes`](../../apps/common/tests/test_mp2_gradient_slopes.cpp) with the [formula and the checks of each point](../../apps/common/tests/mp2_gradient_points.hpp) and the [molecules](../../apps/common/tests/mp2_gradient_cases.hpp). The three energy differences of step 1 use the same functions now and give the same numbers as before.
Every point must have the thresholds of the plan, asked for and applied, the state of its row and the number of dropped modes; `mp2-gradient-cases` compares the registered tests with the table, so that no component is lost or twice.

<a id="part-c-states"></a>
**The states.** An orbital is odd if it changes its sign under a symmetry of the nuclei: the reflection in the plane of three nuclei, half a turn about the line of two, the inversion of an atom. These symmetries exist at displaced points too. The number of odd occupied orbitals of each spin, $\operatorname{tr}(C^{\sigma T}SQC^{\sigma})$ with the projector $Q$ on the odd functions, is an integer for a pure state; it is formed at the center, at **every** displaced point and in binary64, and compared with the row.

| Case | Odd orbitals, alpha and beta | State |
| --- | ---: | --- |
| NH2, 6-31G, UHF and ROHF | 1, 0 | $^2B_1$, the state of the [table](#rohf-forces-external) |
| NH2 from the default start, both | 1, 1 | $^2A_1$, higher by 0.07 hartree; additional |
| CH2, 6-31G, ROHF | 1, 0 | $^3B_1$ |
| O2, 6-31G, ROHF | 4, 2 | $\pi_u^4\pi_g^2$, triplet |
| OH, 6-31G, UHF | 2, 1 | $^2\Pi$ |
| Li, UHF and ROHF | 0, 0 | $^2S$ |
| OH (UHF, ROHF) and CH (ROHF), singular response | 2, 1; 1, 0 | $^2\Pi$ |
| OH with the charge, UHF | 1, 1 in the plane of the three nuclei | Hole in the $p$ orbital across the bond in this plane, that is, from $^2\Pi$ |
| NH2 with the charge, ROHF | 1.00, 0.01; no exact symmetry | Near $^2B_1$ |
| NH2 of the pairs with symmetry on and off, ROHF | 1, 0 | $^2B_1$ |
| H4$^+$ | – | All functions are s functions on a line, so that every state is $\Sigma$ |

*NH2.* In 6-31G the default start, from the core Hamiltonian, ends in $^2A_1$ with both methods: the orbital perpendicular to the plane is doubly occupied, one in the plane singly. The response matrix of this solution has an eigenvalue of $-0.070$ hartree, that of $^2B_1$ has none below 0.070. The first version of this evidence had this state without a word about it; the review found it.
The rows of the plan now start from the calculation of the **same point**: the default start is followed to $2^{-20}$ hartree, then the last closed and the first open orbital are exchanged (ROHF), or the last occupied orbital of beta is replaced by the first empty one (UHF), and the SCF begins again. No orbital comes from the center.

| NH2, hartree | Hartree–Fock | $E_{\mathrm{raw}}$, none frozen | One frozen |
| --- | ---: | ---: | ---: |
| ROHF, $^2B_1$ | -55.529512316555 | -55.617380268218 | -55.616305055587 |
| ROHF, $^2A_1$ | -55.458834563231 | -55.546635877936 | -55.545553753153 |
| UHF, $^2B_1$ | -55.531579691268 | -55.617850278753 | -55.616792661905 |
| UHF, $^2A_1$ | -55.459692289776 | -55.546749359019 | -55.545673683894 |

The higher state stays as an additional row: it is a stationary point of its branch, and its gradient is the slope there as well. With UHF it is the only saddle point of the evidence, since O2 is one for ROHF; its tests run weekly. That of ROHF is run by hand, `test_mp2_gradient_slopes DATA slopes nh2-rohf-2a1`, and is part of the calibration.

*Earlier evidence with another state than the one a reader may expect.* No text of the parts before names a wrong state, but none names it. All numbers there are right for the determinant that was calculated, and none is changed:

- NH2 in $^2A_1$: part A with ROHF in STO-3G ([molecules](../../modules/cc/tests/test_mp2_densities.cpp); the uncontracted set used with 256 bits gives $^2B_1$), part B with UHF and part B2 with ROHF in STO-3G, whose eigenvalue of $-0.094$ hartree is that of this state; the line `nh2-uhf-631g` of the [M5 calibration](gradients.md), which the [plan of part E](#path-lines) takes over with both methods; the cases `cc-nh2-*` of `regressions/M000009` and both NH2 samples of M9, whose descriptions name the state since then.
- NH2 in $^2B_1$: all of M10 part A0 (occupations given) and step 1 of part C, whose shells favour it.
- OH with the shells of step 1 and UHF: $^2\Sigma^+$, the hole in a $\sigma$ level (odd orbitals 2, 2). With ROHF and the same shells it is $^2\Pi$.
- O2 with UHF in STO-3G, symmetry off, parts A and B: odd orbitals 4, 3, 0.25 hartree above the triplet of ROHF.

<a id="part-c-table"></a>
**Energy differences, the whole table.** 512 bits, thresholds and formula of the [plan](#energy-differences-c), every nuclear coordinate but for the two rows with d functions, where the plan asks for two. Each point has an SCF of its own from the default start, NH2 in $^2B_1$ from the [exchanged orbitals](#part-c-states) of its own point. Largest values over the components of a row, hartree/bohr, and over all points; both cores come from the same determinants. "Error" is that against $\delta(h/2)$, and equal to two digits for $E_{\mathrm{raw}}$ and $E_{\mathrm{rc}}$.

| Case | Frozen | Components | Largest component; correlation part | Error | Slopes of both energies apart | $r_{\mathrm F}$; $s_z$ | Noise, corrections; rounding | Occupied spaces, $\sin^2$ | Net torque | binary64 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Water, 6-31G, RHF | 0 | 9 | 6.3e-2; 3.0e-2 | 1.7e-50 | 1.3e-120 | 1.8e-124; 7.8e-155 | 1.6e-114; 3.1e-137 | 2.4e-25 | 1.7e-124 | 9.0e-12 |
| Water, 6-31G, RHF | 1 | 9 | 6.3e-2; 3.0e-2 | 1.7e-50 | 1.3e-120 | 1.8e-124; 7.5e-155 | 1.4e-114; 3.1e-137 | 2.5e-25 | 1.7e-124 | 8.8e-12 |
| Ammonia, STO-3G, RHF | 1 | 12 | 5.6e-2; 2.9e-2 | 1.2e-50 | 4.5e-119 | 6.2e-125; 1.2e-155 | 3.9e-114; 1.4e-137 | 3.1e-25 | 5.6e-125 | 4.9e-12 |
| H4, one mode dropped, RHF | 0 | 12 | 6.4e-1; 1.0e-3 | 8.1e-50 | 1.4e-142 | 5.4e-153; 2.8e-154 | 4.6e-142; 3.8e-141 | 6.3e-26 | 0 | 5.1e-15 |
| Its cation, UHF | 0 | 12 | 6.3e-1; 1.3e-4 | 8.1e-50 | 3.4e-143 | 6.3e-153; 5.4e-155 | 1.2e-142; 3.1e-140 | 1.7e-25 | 0 | 8.3e-14 |
| Its cation, ROHF | 0 | 12 | 6.3e-1; 2.6e-4 | 8.1e-50 | 7.9e-134 | 2.7e-133; 7.8e-155 | 2.6e-123; 3.1e-140 | 1.5e-25 | 0 | 8.0e-15 |
| Its cation, ROHF | 1 | 12 | 6.3e-1; 3.2e-8 | 8.1e-50 | 7.7e-136 | 2.7e-133; 1.7e-156 | 2.3e-125; 3.2e-140 | 1.6e-25 | 0 | 8.4e-15 |
| OH, 6-31G, UHF | 0 | 6 | 1.4e-2; 2.1e-2 | 1.7e-50 | 6.5e-118 | 8.4e-124; 4.0e-155 | 7.7e-113; 2.6e-137 | 3.8e-25 | 2.3e-153 | 1.4e-12 |
| OH, 6-31G, UHF | 1 | 6 | 1.4e-2; 2.1e-2 | 1.7e-50 | 6.5e-118 | 8.4e-124; 4.0e-155 | 7.6e-113; 2.6e-137 | 3.8e-25 | 2.4e-153 | 1.6e-12 |
| NH2, 6-31G, UHF | 0 | 9 | 4.0e-2; 2.1e-2 | 1.1e-50 | 1.3e-121 | 3.7e-124; 4.4e-155 | 8.5e-113; 2.3e-137 | 1.6e-24 | 1.3e-125 | 1.9e-12 |
| NH2, 6-31G, UHF | 1 | 9 | 4.0e-2; 2.1e-2 | 1.1e-50 | 1.3e-121 | 3.7e-124; 5.2e-155 | 8.4e-113; 2.3e-137 | 1.6e-24 | 1.3e-125 | 3.0e-12 |
| NH2, 6-31G, ROHF | 0 | 9 | 4.0e-2; 2.2e-2 | 1.0e-50 | 9.9e-121 | 5.2e-124; 7.6e-155 | 9.2e-114; 2.3e-137 | 1.6e-24 | 3.7e-125 | 1.5e-12 |
| NH2, 6-31G, ROHF | 1 | 9 | 4.0e-2; 2.2e-2 | 1.0e-50 | 1.0e-120 | 5.2e-124; 7.0e-155 | 9.4e-114; 2.3e-137 | 1.6e-24 | 3.7e-125 | 1.4e-12 |
| CH2, 6-31G, ROHF | 0 | 9 | 4.4e-2; 9.3e-3 | 7.7e-51 | 3.2e-116 | 2.9e-124; 4.3e-155 | 6.0e-114; 1.6e-137 | 3.2e-25 | 3.4e-124 | 1.1e-12 |
| CH2, 6-31G, ROHF | 1 | 9 | 4.4e-2; 9.3e-3 | 7.7e-51 | 3.2e-116 | 2.9e-124; 4.8e-155 | 6.0e-114; 1.6e-137 | 3.2e-25 | 3.4e-124 | 2.1e-12 |
| O2, 6-31G, ROHF | 0 | 6 | 1.6e-1; 1.8e-1 | 5.6e-50 | 2.3e-113 | 9.3e-124; 6.1e-124 | 3.9e-113; 8.5e-137 | 6.7e-25 | 5.2e-153 | 2.2e-12 |
| O2, 6-31G, ROHF | 2 | 6 | 1.6e-1; 1.8e-1 | 5.6e-50 | 2.4e-113 | 9.3e-124; 6.1e-124 | 3.9e-113; 8.5e-137 | 6.7e-25 | 5.0e-153 | 4.2e-13 |
| Water, 6-31G*, Cartesian, RHF | 1 | 2 | 6.0e-2; 2.7e-2 | 1.7e-50 | 1.2e-117 | 1.7e-124; 8.2e-155 | 2.2e-113; 4.6e-137 | 1.8e-25 | 9.3e-125 | 4.1e-12 |
| Water, 6-31G*, solid harmonics, RHF | 1 | 2 | 6.0e-2; 2.7e-2 | 1.7e-50 | 9.8e-118 | 2.0e-124; 6.6e-155 | 2.8e-113; 4.3e-137 | 1.9e-25 | 2.5e-125 | 3.5e-12 |
| He, 6-31G, RHF | 0 | 3 | 0; 0 | 0 | 0 | 1.5e-154; 5.8e-157 | 2.6e-144; 1.8e-139 | 2e-308 | 0 | 0 |
| Li, 6-31G, UHF | 0 | 3 | 1e-307; 2e-310 | 1e-307 | 0 | 4.5e-141; 7.3e-158 | 5.1e-132; 2.1e-138 | 3e-308 | 0 | 8.0e-32 |
| Li, 6-31G, ROHF | 0 | 3 | 3e-307; 4e-310 | 3e-307 | 0 | 6.0e-154; 2.3e-157 | 9.3e-145; 2.1e-138 | 8e-308 | 0 | 2.1e-31 |
| Additional: NH2, $^2A_1$, UHF | 0 | 9 | 6.7e-2; 2.2e-2 | 9.2e-51 | 5.6e-120 | 2.1e-124; 7.9e-128 | 9.3e-114; 2.3e-137 | 2.1e-24 | 9.5e-125 | 7.3e-12 |
| Additional: NH2, $^2A_1$, UHF | 1 | 9 | 6.7e-2; 2.2e-2 | 9.2e-51 | 5.5e-120 | 2.1e-124; 8.3e-128 | 9.0e-114; 2.3e-137 | 2.1e-24 | 9.5e-125 | 7.2e-12 |
| Additional: NH2, $^2A_1$, ROHF | 0 | 9 | 6.6e-2; 2.4e-2 | 9.1e-51 | 4.6e-114 | 7.5e-124; 8.1e-124 | 1.8e-113; 2.3e-137 | 2.1e-24 | 2.2e-124 | 1.1e-11 |
| Additional: NH2, $^2A_1$, ROHF | 1 | 9 | 6.6e-2; 2.4e-2 | 9.1e-51 | 4.8e-114 | 7.5e-124; 8.1e-124 | 1.7e-113; 2.3e-137 | 2.1e-24 | 2.2e-124 | 1.1e-11 |

- *Every error is one thirtieth of its limit,* to two digits and in every component that is not zero by symmetry: $\tfrac1{15}$ of the difference of both quotients, as a leading error in $h^4$ asks for. The limits lie between 8e-52 and 2.4e-48. For the atoms the components are below 1e-306, and the limit is the floor.
- *Noise.* Both conditions hold everywhere; the largest value is 8.5e-113 against 1e-100. No case is without a result.
- *binary64:* the largest difference of a component from the run with 512 bits, both at the same decimal input, thresholds of binary64 at their defaults. The limit of the plan is $10^{-8}$.
- *Dropped mode.* Without the correlation part of this term the error is $10^{40}$ to $10^{44}$ times the limit. For the cation as ROHF with a core singles alone remain, and all is met there too.
- *Rank and core* are the same at every point; the overlap of the occupied spaces is that of [step 1](#part-c-differences).

*Three points that the plan does not foresee.*

1. *OH, the place of the hole.* The electron missing in the $\pi$ level can be turned about the axis without a change of energy, and the default start leaves its angle to rounding. At displaced points the occupied spaces were therefore others than at the center, with $\sin^2$ of 0.07 and 0.95, and the test refused these points. In step 1 this could not happen: with its seven functions the hole is in a $\sigma$ level. A displaced determinant is now turned about the axis of **its own** point by the angle that brings its spaces nearest to those of the center. The turn is an exact symmetry of the displaced molecule. No orbital of the center is mixed into the displaced determinant; the test forms the energy of the turned determinant again and requires that of the SCF up to rounding; residuals and all conditions are those of the turned one. After this $\sin^2$ is at most 3.8e-25. The turn is made only for two nuclei with one unpaired electron, and only if a point misses the condition.
2. *NH2, the state,* [above](#part-c-states).
3. *NH2 with UHF, steps of the SCF.* It needed 241 steps in $^2B_1$ and 237 in $^2A_1$ when this was written; after the 200 steps of the default limit the residuals were 3.4e-102 and 4.2e-104 hartree, above the threshold of 8.7e-124. These cases alone had a limit of 400 steps. The other larger cases needed 101 to 185. No threshold is changed, and the energies are those of a converged determinant like all others. Since 2026-12-28 the two states take 150 and 147 steps, and the limit of 400 is removed ([record](scf.md#diis-history)).

<a id="part-c-preparation-numbers"></a>
**Energies against the numbers of the preparation.** The [plan](#rohf-forces-external) has nine energies that another program gave in a trial. The same states here, ROHF, coordinates of the table, binary64 (equal to 512 bits within 1e-11 hartree), MahoQC minus trial, hartree:

| | ROHF | $E_{\mathrm{raw}}$, all electrons | With the core |
| --- | ---: | ---: | ---: |
| NH2, 6-31G | 6.10e-8 | 5.45e-8 | 5.66e-8 |
| CH2, 6-31G*, solid harmonics | 1.45e-8 | 1.83e-8 | 1.83e-8 |
| O2, 6-31G | -1.88e-8 | -8.81e-9 | -8.98e-9 |

These are above the tolerance of $10^{-9}$ hartree for the same state. The states are the same; with $^2A_1$ NH2 would be off by 0.07 hartree. What was tried, on the side of MahoQC alone:

- *Coordinates.* They are decimals in bohr. Scaled by the quotient of two values of the bohr, as if converted there and back with CODATA 2006, 2010, 2014 or 2018 against 2022, no difference changes by more than 1.5e-9.
- *Norm of the contracted functions.* A factor on a contraction leaves the space the same; a factor of 1.0001 changes the energies by 2e-13.
- *Convergence.* The error of a Hartree–Fock energy is of second order in the residual, for which the settings of the trial ask $10^{-10}$ hartree. It is no explanation.
- *Digits of the basis data.* Exponents or coefficients rounded to 6 or 7 digits change the energies by 1e-9 to 5e-7, the size that is seen. No single rule reproduces the numbers, changes added in first order: rounded or cut to 5 to 9 significant digits or 3 to 9 decimals, exponents and coefficients each by any of these rules, for O2 also before the published scale factors, the best leaves 2.3e-9 for O2, and the rules that suit one molecule do not suit another.

The [comparison of M10, part A0](mp2.md#rohf-step-2-external) with the **same basis data** in both programs agrees within 2e-13 hartree for these three molecules at other geometries, and the comparison of [M2](integrals.md) found that the 6-31G set of the other program's own library has fewer digits. This makes the basis data of the trial the likely cause. It is not shown, since the trial does not record which data it used. **Closed on 2026-12-29,** [step 3 of part D](#part-d-step-3-nine): with the data of this repository in both programs the nine energies agree within 1e-12 hartree, and with its own data the other program gives the numbers of the trial again.

<a id="part-c-charge"></a>
**The one-electron term alone.** A nucleus of charge one without functions stands beside the molecule, the number of electrons is that of the molecule, and its repulsion with the nuclei is taken out of the energies. Only the attraction integrals depend on its place. Water (RHF), OH (UHF), NH2 (ROHF) with the shells of step 1 and one frozen orbital, all three directions of the charge. [States](#part-c-states) above.

| | Water, RHF | OH, UHF | NH2, ROHF |
| --- | ---: | ---: | ---: |
| Part of the determinant, largest | 0.62 | 0.57 | 0.58 |
| Part of $D$, smallest and largest | 1.8e-4; 3.5e-4 | 9.2e-6; 7.4e-5 | 1.1e-4; 7.4e-4 |
| Error, both energies | 3.6e-52 | 8.6e-52 | 7.7e-52 |
| Its limit | 1.1e-50 | 2.6e-50 | 2.3e-50 |

All other terms of the charge are exactly zero. NH2 with UHF had been taken first; it was not converged after 200 steps (4.9e-101 hartree), and by the account of the implementer OH took its place before any slope was seen. The cause of the slow convergence was [found later](scf.md#diis-history).

<a id="part-c-separated"></a>
**Two separated systems** at 200 bohr, shells written into the test, with a p shell on the atom. The correlation part of the gradient of the whole minus that of the parts, against the slope of the correlation interaction energy, all nine components.

| | H2 and He, RHF | H2 and H, UHF | H2 and H, ROHF |
| --- | ---: | ---: | ---: |
| Correlation interaction energy, hartree | -1.6e-14 | -2.9e-14 | -2.9e-14 |
| Correlation energy of the whole | -4.0e-2 | -1.6e-2 | -1.6e-2 |
| Difference of the gradients on H2, largest | 9.9e-15 | 1.8e-14 | 1.8e-14 |
| The same on the atom | 3.2e-16 | 5.6e-16 | 5.6e-16 |
| Error, largest; its limit | 1.2e-64; 3.6e-63 | 2.2e-64; 6.5e-63 | 2.2e-64; 6.5e-63 |
| Relative error, largest | 1.5e-50 | 1.4e-50 | 1.4e-50 |

<a id="part-c-singular"></a>
**Singular response.** OH and CH on the axis with the geometries of parts B and B2: OH with UHF in STO-3G, OH and CH with ROHF in 6-31G, one frozen orbital, 512 bits. $\mathbf l$ is the eigenvector of the response matrix with the eigenvalue nearest to zero, $m=\tfrac54$. $\mathbf g_x$ comes from the conditions of the orbitals of the center that follow the overlap alone; no mode is dropped, so that the projection on the retained space is the identity.

| | OH, UHF | OH, ROHF | CH, ROHF |
| --- | ---: | ---: | ---: |
| Eigenvalue of $\mathbf l$; the next in magnitude | 3.9e-154; 0.23 | 2.0e-125; 0.16 | 2.4e-154; 0.12 |
| Largest element of $\mathbf g_x$ | 0.78 | 1.5 | 1.5 |
| $\lvert\mathbf l^{T}\mathbf g_x\rvert$, six displacements; allowed | 3.2e-142; 9.6e-50 to 2.4e-49 | 3.7e-142; 2.5e-49 to 2.1e-48 | 5.1e-142; 1.2e-49 to 9.2e-49 |
| Gradients with $\mathbf z+m\mathbf l$ and $\mathbf z$ apart by | 2.0e-154 | 2.7e-154 | 3.9e-154 |
| With another vector $\mathbf v$: gradients apart by, largest | 0.27 | 0.59 | 0.98 |
| $2m\,\mathbf v^{T}\mathbf g_x$ missed by; limit | 7.3e-51; 1.9e-48 | 1.8e-50; 4.6e-48 | 5.8e-51; 1.4e-47 |

- The projection vanishes for **all** six displacements and not only for the two along the axis: a molecule of two nuclei stays linear. The comparison with $\mathbf l$ therefore tests two zeros. The same comparison with a vector $\mathbf v$ that is no null vector and has no pattern of the molecule was added, where both sides are large.
- That the shift by $m\mathbf l$ is really made is tested apart, since the gradient alone cannot show it: $\mathbf A\mathbf l$ is below $10^{-80}$ with the operator itself, the residual of $\mathbf z+m\mathbf l$ is that of $\mathbf z$, and $D$ over basis functions changes by up to 1.0, 0.54 and 0.45.
- On the axis, at 1.83 bohr, UHF in 6-31G goes from the default start to a state with the hole in a $\sigma$ level: -75.207885810724 hartree, two $\pi$ orbitals occupied in **each** spin, two eigenvalues of -0.1468 hartree. It has no null vector and is not used; the case in the plan is the solution of part B.

**The same determinant in two forms on molecules,** 512 bits, thresholds of the energy differences, limit $10^{-100}$ hartree/bohr:

| | Gradients apart | $E_{\mathrm{rc}}$ apart | $r_{\mathrm F}$ of both | $s_z$ of both |
| --- | ---: | ---: | ---: | ---: |
| Water, closed shell as RHF and as ROHF, no core and one frozen | 4.2e-128 | 0 | 5.7e-126; 1.1e-125 | 8.2e-156; 1.0e-155 |
| Water, symmetry on and off | 3.7e-140 | 9.5e-153 | 6.6e-139; 4.7e-139 | 9.3e-156; 4.7e-156 |
| NH2, ROHF, the same | 1.7e-142 | 9.5e-153 | 4.7e-142; 2.5e-141 | 4.1e-156; 7.1e-156 |

The methods, the thresholds, and the frozen and the active spaces of both are compared too ($\sin^2$ at most 7.9e-283). In binary64 with the default thresholds RHF and ROHF are 3.3e-14 hartree/bohr apart, with and without a core, and each is within 1.9e-12 of its own run with 512 bits; the limit is that for the default thresholds, $10^{-8}$.

<a id="part-c-calibration"></a>
#### Calibrations of part C

[`measure_mp2_gradient`](../../apps/common/tests/measure_mp2_gradient.cpp), GCC Release with all types; [`gradient-calibration.py`](../../tools/reference/gradient-calibration.py) runs it, keeps the raw lines of every calculation in one file for each run, with a record of the program and the basis data, and prints the tables below. It refuses a directory of another program, and it names a constant only if every run is there and complete:

```bash
cmake --build BUILD --target measure_mp2_gradient
python3 tools/reference/gradient-calibration.py BUILD/apps/measure_mp2_gradient \
    BUILD/share/mahoqc/basis/bse DIRECTORY --jobs 10 \
    --kernels Haswell Zen Sandybridge Nehalem Prescott
```

**(1) The noise, $c_{\mathrm S}$ and $c_{\mathrm R}$; (2) the torque.** Binary64 against 512 bits for the rows of the table but the atoms, whose gradient is zero. The [state](#part-c-states) is tested in every calculation.

- *Accepted:* `mp2_gradient_run` with the thresholds of the SCF and of the response at $4^{-k}$ of their defaults, $k=0,\dots,8$, one of them varied with the other at the least one that is reached, and both together. The energy threshold keeps its default.
- *Below the gates:* residuals of 1.5e-11, $10^{-10}$, …, $10^{-6}$ hartree. Determinants: orbitals turned by 32 random antisymmetric matrices, and those at which the SCF itself stands at such a residual. Multipliers: 32 random residual vectors, and the vectors of the solver after each of its steps. No gate is applied here; the lines name the target, the residual that was reached and how the solver ended. The reference is built by the test, since `make_spin_reference` refuses these determinants.
- *Floor:* the largest error of a component in the tightest run of the same series. $r$ is the residual that the SCF prints; for turned orbitals that of its first step from them.

Each cell with a semicolon gives the accepted series first, then the one below the gates. "–": no error above ten times the floor.

| Case, frozen | Default thresholds: $r$; $r_{\mathrm F}$; $s_z$; error | Floor | Error$/r$ | Error$/s_z$ | Together: error over $c_{\mathrm S}r+c_{\mathrm R}s_z$ | Error$/(r+s_z)$ | Torque$/(r+s_z)$: SCF; response; together | Above the gate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Water, 0 | 1.3e-11; 5e-12; 1.4e-11; 9e-12 | 1e-14; 1e-14 | 0.39; 0.43 | 0.6; 1.6 | 0.14; 0.46 | 1.1 | 0.25; 3; 1.5 | 0 of 619 |
| Water, 1 | 1.3e-11; 5e-12; 9.8e-12; 8.8e-12 | 1e-14; 1e-14 | 0.39; 0.43 | 0.78; 1.6 | 0.18; 0.46 | 1.1 | 0.25; 3; 1.5 | 0 of 619 |
| Ammonia, 1 | 1.3e-11; 8.8e-12; 3.7e-13; 4.9e-12 | 5.2e-15; 5.1e-15 | 0.37; 0.37 | 0.66; 1.2 | 0.46; 0.26 | 0.63 | 1; 2.5; 1.2 | 0 of 619 |
| H4, 0 | 4.5e-15; 2e-15; 6.9e-17; 5.1e-15 | 4.4e-15; 4.6e-15 | –; 0.36 | –; 0.75 | –; 0.22 | 0.64 | 0; 0; 0 | 0 of 613 |
| H4$^+$, UHF, 0 | 2.6e-13; 2.6e-13; 1.5e-17; 8.3e-14 | 3.6e-15; 3.6e-15 | 0.31; 0.68 | –; 0.88 | 0.46; 0.32 | 0.79 | 0; 0; 0 | 0 of 614 |
| H4$^+$, ROHF, 0 | 1.7e-14; 1.7e-14; 1.1e-17; 8e-15 | 5.1e-15; 5.1e-15 | –; 0.56 | –; 0.73 | –; 0.22 | 0.71 | 0; 0; 0 | 0 of 613 |
| H4$^+$, ROHF, 1 | 1.7e-14; 1.7e-14; 8.2e-19; 8.4e-15 | 5.2e-15; 5.2e-15 | –; 0.56 | –; 0.73 | –; 0.22 | 0.71 | 0; 0; 0 | 0 of 614 |
| NH2, UHF, 0 | 7.6e-12; 7.5e-12; 8e-12; 1.9e-12 | 4.2e-15; 4.1e-15 | 0.27; 0.27 | 0.32; 2.8 | 0.064; 0.58 | 1.4 | 0.12; 3.3; 2.3 | 0 of 625 |
| NH2, UHF, 1 | 7.6e-12; 7.5e-12; 3.2e-12; 3e-12 | 4.3e-15; 4.4e-15 | 0.27; 0.27 | 0.3; 2.8 | 0.16; 0.58 | 1.4 | 0.12; 3.3; 2.3 | 0 of 624 |
| NH2, ROHF, 0 | 3.3e-12; 3.6e-12; 2.2e-12; 1.5e-12 | 9.6e-15; 9.6e-15 | 0.47; 0.43 | 0.13; 2 | 0.17; 0.41 | 1.5 | 0.48; 3.2; 1.7 | 0 of 621 |
| NH2, ROHF, 1 | 3.3e-12; 3.6e-12; 7e-13; 1.4e-12 | 9.2e-15; 9.2e-15 | 0.47; 0.43 | 0.19; 2 | 0.28; 0.41 | 1.5 | 0.48; 3.2; 1.7 | 0 of 621 |
| CH2, ROHF, 0 | 5.1e-12; 4.2e-12; 1.8e-12; 1.1e-12 | 6.7e-15; 6.7e-15 | 0.25; 0.34 | 0.32; 2.1 | 0.1; 0.42 | 1.4 | 1.2; 4.7; 2.4 | 0 of 623 |
| CH2, ROHF, 1 | 5.1e-12; 4.2e-12; 1.2e-11; 2.1e-12 | 6.9e-15; 6.9e-15 | 0.25; 0.34 | 0.36; 2.1 | 0.066; 0.42 | 1.4 | 1.2; 4.7; 2.4 | 0 of 623 |
| O2, ROHF, 0 | 1.4e-11; 1.2e-11; 1.4e-11; 2.2e-12 | 9.1e-14; 9.1e-14 | 0.47; 0.61 | –; 4.2 | 0.032; 0.86 | 2.1 | 0.074; 7.7; 3.8 | 0 of 621 |
| O2, ROHF, 2 | 1.4e-11; 1.2e-11; 1.2e-11; 4.2e-13 | 8.3e-14; 8.3e-14 | 0.47; 0.61 | –; 4.2 | –; 0.86 | 2.1 | 0.074; 7.7; 3.8 | 0 of 621 |
| Water, 6-31G*, Cartesian, 1 | 1.1e-11; 5.7e-12; 1.2e-11; 4.1e-12 | 2.4e-14; 2.3e-14 | 0.6; 0.44 | 0.097; 1.7 | 0.074; 0.4 | 1.2 | 0.53; 2.3; 1.5 | 0 of 619 |
| Water, 6-31G*, solid harmonics, 1 | 3.4e-12; 1.7e-12; 8.1e-12; 3.5e-12 | 2.8e-14; 2.8e-14 | 0.61; 0.61 | 0.26; 1.8 | 0.29; 0.43 | 1.1 | 0.64; 2.3; 1.7 | 0 of 619 |

The additional state of NH2, with the constants 0.68 and 4.2 of the table above:

| Case, frozen | Default thresholds: $r$; $r_{\mathrm F}$; $s_z$; error | Floor | Error$/r$ | Error$/s_z$ | Together: error over $c_{\mathrm S}r+c_{\mathrm R}s_z$ | Error$/(r+s_z)$ | Torque$/(r+s_z)$: SCF; response; together | Above the gate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NH2, $^2A_1$, UHF, 0 | 1.1e-11; 1.2e-11; 2e-12; 7.3e-12 | 9.6e-15; 9.6e-15 | 1.7; 0.63 | 0.16; 1.9 | 0.94; 0.66 | 2.1 | 1.3; 3.1; 2.5 | 0 of 627 |
| NH2, $^2A_1$, UHF, 1 | 1.1e-11; 1.2e-11; 1.6e-12; 7.2e-12 | 8.8e-15; 8.7e-15 | 1.7; 0.63 | 0.2; 1.9 | 0.92; 0.66 | 2.1 | 1.3; 3.1; 2.5 | 0 of 627 |
| NH2, $^2A_1$, ROHF, 0 | 1.5e-11; 1.6e-11; 1.1e-11; 1.1e-11 | 1e-14; 1e-14 | 1.7; 0.7 | 0.12; 2.3 | 0.62; 0.47 | 1.2 | 1.5; 3.5; 1.8 | 0 of 622 |
| NH2, $^2A_1$, ROHF, 1 | 1.5e-11; 1.6e-11; 6.1e-12; 1.1e-11 | 9.9e-15; 9.9e-15 | 1.7; 0.7 | 0.2; 2.3 | 0.74; 0.47 | 1.2 | 1.5; 3.5; 1.8 | 0 of 621 |

Apart, with the same constants:

| Case, frozen | Default thresholds: $r$; $r_{\mathrm F}$; $s_z$; error | Floor | Error$/r$ | Error$/s_z$ | Together: error over $c_{\mathrm S}r+c_{\mathrm R}s_z$ | Error$/(r+s_z)$ | Torque$/(r+s_z)$: SCF; response; together | Above the gate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| OH, UHF, 0 | 8.4e-12; 6.1e-12; 7.7e-12; 1.4e-12 | 8.9e-15; 9.2e-15 | 0.023; 0.47 | 0.25; 0.93 | 0.062; 22 | 54 | 0.054; 0; 1e2 | 25 of 621 |
| OH, UHF, 1 | 8.4e-12; 6.1e-12; 5.6e-12; 1.6e-12 | 9e-15; 9.1e-15 | 0.023; 0.47 | 0.24; 0.91 | 0.053; 22 | 54 | 0.054; 0; 1e2 | 25 of 621 |
| H2, 1 bohr beyond | 5.4e-14; 8.1e-14; 4.3e-18; 2.4e-15 | 1.5e-16; 1.5e-16 | 0.044; 0.61 | –; 0.62 | 0.065; 0.16 | 0.4 | 0; 0; 0 | 0 of 615 |
| H2, 0.1 bohr beyond | 2.2e-12; 1.9e-12; 1.2e-16; 2.4e-11 | 8.6e-16; 1.1e-15 | 11; 11 | –; 3.3 | 16; 1.5 | 11 | 0; 0; 0 | 0 of 615 |
| H2, 0.01 bohr beyond | 3.5e-12; 3.1e-12; 3.4e-16; 8.3e-10 | 6.8e-15; 2.4e-15 | 2.2e2; 2.4e2 | –; 10 | 3.4e2; 14 | 2.4e2 | 0; 0; 0 | 0 of 615 |
| H2, 0.001 bohr beyond | 1.1e-11; 1e-11; 1.1e-15; 7.9e-8 | 9.6e-14; 1.2e-13 | 7.3e3; 7e3 | –; 28 | 1e4; 1.3e3 | 7e3 | 0; 0; 0 | 0 of 617 |

No denominator was zero. The first table has 10562 accepted or finished calculations and 49568 ratios of components, the second 2505 and 13996, the third 3716 and 5455; 17467, 1115 and 9347 components were at the floor. Refused were 72, 20 and 12 runs with the smallest thresholds, which binary64 does not reach.
For OH 225 of the 390 random residual vectors with each core are no direction at all: the null vector is in them, the solver ends without a solution, and $s_z$ stays where it was. They are marked in the raw lines and named by the tool.

*Largest ratios,* hartree/bohr per hartree:

| | Molecules of the plan | Additional: $^2A_1$ of NH2 |
| --- | ---: | ---: |
| Error$/r$, accepted; below | 0.61 (water, 6-31G*); 0.68 (H4$^+$, UHF) | **1.70** (ROHF); 0.70 |
| Error$/s_z$, accepted; below | 0.78 (water); **4.18** (O2) | 0.20; 2.29 (ROHF) |

| Constants $c_{\mathrm S}$, $c_{\mathrm R}$ | Runs with a larger error, of 10090 of the plan | Of 2426 of $^2A_1$ | Both residuals together at most | $\varepsilon_g$ with the default thresholds, binary32; binary64 | Against 1 and 1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 and 1 | 1850 | 540 | 2.1 | 1.03e-4; 2.91e-11 | 1 |
| 2 and 2.5 | 72 | 0 | 0.93 | 2.31e-4; 6.55e-11 | 2.25 |
| 2 and 5 | 0 | 0 | 0.60 | 3.59e-4; 1.02e-10 | 3.5 |

*What the numbers say.*

- **Extension after the review.** The first run had three random directions of each kind and gave 1.7 and 2.3, and 2 and 2.5 were proposed. The review took 32 directions for five cases and found 4.18 for O2 with two frozen orbitals: seed 28, component $z$ of the second nucleus, $r$ = 2.5e-14, $s_z$ = 1.455e-11, error 6.08e-11. The sample was then fixed at the seeds 0 to 31 for **every** case and both kinds of direction, before the run that these tables show. It contains the three of the first run and the counterexample, which the run confirms, without a frozen orbital too. The rule of the plan is unchanged, and no case was moved.
- $c_{\mathrm R}$: **1 is too small,** and so is 2.5. The largest ratio is that of one of 32 directions of O2; the next ones there are 3.4 and 2.8, the largest of another molecule is 2.8 (NH2, UHF). A sample shows no largest value: with more directions the number can rise.
- $c_{\mathrm S}$: for the molecules of the plan in their states 1 is enough. The 1.70 belongs to $^2A_1$ of NH2, the $y$ component of N in accepted runs with $r$ of 7e-13 hartree. This state is not in the plan, but the default start finds it. In binary32 its error with the default thresholds, 1.1e-4 hartree/bohr, is above the scale with 1 and 1; the largest of the plan is 6.5e-5 (O2). In binary64 the largest errors with the default thresholds are 9.0e-12 and 1.1e-11.
- *What the constants cost in part E.* $\varepsilon_g$ is the floor of the force thresholds and enters the gates of the frequencies with $4H\varepsilon_g$. The default force thresholds, $16e^{1/2}$ and $8e^{1/2}$, are 5.5e-3 and 2.8e-3 in binary32 and 2.4e-7 and 1.2e-7 in binary64: they lie above the floor with all three pairs, and so they do in the wider types. Larger constants refuse a requested threshold between the old and the new floor and make the gates of the frequencies wider by the last column in this part.
- **The constants are 2 and 5** (owner decision, 2026-12-28), the measured values of all rows rounded up. They are a scale for gates, no bound: a residual chosen against one molecule can give more, as the [design](../design/mp2-gradients.md#gradient-noise) says.
- *OH* gives 0.47 and 0.93 apart, but 54 times $r+s_z$ with both together. A random residual has a part along the null vector, so that the multipliers grow to 5900 there; at the finished determinant this part does not enter the gradient, at an unfinished one it multiplies its residual. *H2* beyond its instability gives 11, 240 and 7300 for $r$ at 0.1, 0.01 and 0.001 bohr. No constant covers this, and none is meant to.
- *Torque.* The part above the rounding term is at most 7.7 $(r+s_z)$ for the molecules of the plan (O2) and 3.5 for $^2A_1$ of NH2; $r+s_z$ was never zero, and no such run exceeds the gate. **OH does:** 25 of 621 runs with each core, up to 102 $(r+s_z)$, all with both residuals between $10^{-10}$ and $10^{-6}$ hartree and multipliers of 460 to 5900. The cause is that of the item before. The code refuses such determinants and multipliers; in the runs that it accepts nothing lies above the rounding term. The gate only gives a warning, which would be right there. **The factor 16 can stay.**

**(3) Covariance.** Default thresholds, symmetry on, five kernels for the binary types (with 512 bits they change nothing); units of $e\,g_{\mathrm{scale}}$ for the total and, in brackets, for the reference alone.

| Case, frozen | Group | binary32 | binary64 | binary128 | 512 bits | Defect/gate, largest |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Water, STO-3G, 0 | C2v | 4.7 (4.5) | 3.7 (3.8) | 2.1 (2.2) | 1.3 (1.3) | 0.018 |
| Water, STO-3G, 1 | C2v | 4.6 (4.5) | 3.8 (3.8) | 2.1 (2.2) | 1.2 (1.3) | 0.018 |
| Water, 6-31G, 0 | C2v | 9.5 (9.6) | 14 (14) | 6.6 (6.7) | 16 (17) | 0.064 |
| Water, 6-31G, 1 | C2v | 9.9 (9.6) | 14 (14) | 6.4 (6.7) | 17 (17) | 0.068 |
| Ammonia, STO-3G, 0 | C3v | 7.5 (7.8) | 4.2 (4.5) | 6.6 (6.5) | 8 (7.7) | 0.031 |
| Ammonia, STO-3G, 1 | C3v | 7.6 (7.8) | 4.3 (4.5) | 6.5 (6.5) | 7.5 (7.7) | 0.03 |
| Ammonia, 6-31G, 0 | C3v | 14 (14) | 13 (13) | 10 (10) | 31 (31) | 0.12 |
| Ammonia, 6-31G, 1 | C3v | 14 (14) | 13 (13) | 9.9 (10) | 31 (31) | 0.12 |
| Methane, STO-3G, 0 | Td | 9.9 (9.6) | 14 (14) | 16 (15) | 10 (10) | 0.061 |
| Methane, STO-3G, 1 | Td | 9.7 (9.6) | 15 (14) | 15 (15) | 10 (10) | 0.06 |
| Methane, 6-31G, 0 | Td | 47 (45) | 52 (53) | 58 (57) | 33 (32) | 0.23 |
| Methane, 6-31G, 1 | Td | 44 (45) | 52 (53) | 58 (57) | 33 (32) | 0.23 |
| O2, UHF, STO-3G, 0 | Dinfh | 4.5 (4.7) | 5.5 (5.6) | 1.1 (1.2) | 0.22 (2.4e-154) | 0.022 |
| O2, UHF, STO-3G, 2 | Dinfh | 4.5 (4.7) | 5.4 (5.6) | 1 (1.2) | 0.073 (2.4e-154) | 0.021 |
| O2, UHF, 6-31G, 0 | Dinfh | 11 (11) | 20 (20) | 8.9 (8.7) | 20 (20) | 0.077 |
| O2, UHF, 6-31G, 2 | Dinfh | 11 (11) | 20 (20) | 8.4 (8.7) | 21 (20) | 0.082 |
| O2, ROHF, STO-3G, 0 | Dinfh | 5.5 (5.6) | 5.5 (5.3) | 4.9 (5) | 2.5 (2.8) | 0.021 |
| O2, ROHF, STO-3G, 2 | Dinfh | 5.3 (5.6) | 5.6 (5.3) | 5 (5) | 2.9 (2.8) | 0.022 |
| O2, ROHF, 6-31G, 0 | Dinfh | 28 (29) | 19 (19) | 5.2 (6.3) | 1.8 (1.4) | 0.11 |
| O2, ROHF, 6-31G, 2 | Dinfh | 29 (29) | 20 (19) | 6.7 (6.3) | 1.8 (1.4) | 0.11 |

The maxima of total and reference are similar in every type, 47 and 45, 52 and 53, 58 and 57, 33 and 32. The largest is methane in 6-31G with 58 in binary128, less than a quarter of the gate. **The factor 256 can stay.** With 256 bits no run was made here; [step 1](#part-c-results) has two.

**(4) Errors in four types,** default thresholds, against 512 bits: the largest error of a component in hartree/bohr; the same divided by $\tau_{\mathrm S}$; the same divided by $e\,g_{\mathrm{scale}}$.

| Case, frozen | binary32 | binary64 | binary128 | 256 bits |
| --- | ---: | ---: | ---: | ---: |
| Water, 0 | 4.5e-6; 0.089; 5.9 | 9e-12; 0.62; 6.2e3 | 3.1e-26; 0.075; 2.5e7 | 4.4e-59; 0.021; 3.9e17 |
| Water, 1 | 6.1e-6; 0.12; 7.9 | 8.8e-12; 0.61; 6.1e3 | 3.1e-26; 0.074; 2.4e7 | 4.4e-59; 0.021; 3.9e17 |
| Ammonia, 1 | 5.7e-6; 0.11; 9.3 | 4.9e-12; 0.34; 4.3e3 | 3.1e-26; 0.075; 3.1e7 | 5.7e-58; 0.27; 6.4e18 |
| H4, 0 | 2.9e-6; 0.057; 25 | 5.1e-15; 0.00035; 23 | 1.1e-32; 2.7e-8; 59 | 4.2e-68; 1.9e-11; 2.4e9 |
| H4$^+$, UHF, 0 | 1.5e-5; 0.29; 1.7e2 | 8.3e-14; 0.0057; 5.1e2 | 8.1e-32; 2e-7; 5.7e2 | 2.6e-70; 1.2e-13; 2.1e7 |
| H4$^+$, ROHF, 0 | 6.7e-6; 0.13; 76 | 8e-15; 0.00055; 49 | 1.9e-26; 0.046; 1.4e8 | 1.1e-70; 4.9e-14; 8.3e6 |
| H4$^+$, ROHF, 1 | 1e-5; 0.2; 1.2e2 | 8.4e-15; 0.00058; 52 | 1.9e-26; 0.046; 1.4e8 | 1.1e-70; 4.9e-14; 8.3e6 |
| NH2, UHF, 0 | 7.8e-6; 0.15; 12 | 1.9e-12; 0.13; 1.6e3 | 6.9e-26; 0.17; 6.7e7 | 9.5e-58; 0.44; 1e19 |
| NH2, UHF, 1 | 9.5e-6; 0.19; 15 | 3e-12; 0.21; 2.5e3 | 7.2e-26; 0.17; 7e7 | 9.5e-58; 0.44; 1e19 |
| NH2, ROHF, 0 | 9.6e-6; 0.19; 15 | 1.5e-12; 0.1; 1.3e3 | 8e-26; 0.19; 7.9e7 | 2.4e-58; 0.11; 2.6e18 |
| NH2, ROHF, 1 | 9.6e-6; 0.19; 15 | 1.4e-12; 0.099; 1.2e3 | 6.5e-26; 0.16; 6.3e7 | 2.4e-58; 0.11; 2.6e18 |
| CH2, ROHF, 0 | 1.5e-5; 0.29; 34 | 1.1e-12; 0.075; 1.4e3 | 4.1e-26; 0.099; 5.9e7 | 2.6e-58; 0.12; 4.2e18 |
| CH2, ROHF, 1 | 9.1e-6; 0.18; 21 | 2.1e-12; 0.15; 2.6e3 | 4.8e-26; 0.12; 6.9e7 | 2.6e-58; 0.12; 4.2e18 |
| O2, ROHF, 0 | 6.5e-5; 1.3; 24 | 2.2e-12; 0.15; 4.4e2 | 1.5e-26; 0.036; 3.4e6 | 6.2e-58; 0.29; 1.6e18 |
| O2, ROHF, 2 | 6.5e-5; 1.3; 24 | 4.2e-13; 0.029; 83 | 1.5e-26; 0.036; 3.4e6 | 6.2e-58; 0.29; 1.6e18 |
| Water, 6-31G*, Cartesian, 1 | 2.2e-5; 0.44; 31 | 4.1e-12; 0.28; 3e3 | 2.7e-26; 0.064; 2.3e7 | 2.2e-58; 0.1; 2.1e18 |
| Water, 6-31G*, solid harmonics, 1 | 2.1e-5; 0.41; 29 | 3.5e-12; 0.24; 2.6e3 | 1.4e-26; 0.035; 1.2e7 | 4.3e-58; 0.2; 4e18 |
| NH2, $^2A_1$, UHF, 0 | 1.6e-5; 0.32; 22 | 7.3e-12; 0.5; 5.4e3 | 7.2e-26; 0.17; 6.1e7 | 7e-58; 0.33; 6.7e18 |
| NH2, $^2A_1$, UHF, 1 | 4.3e-5; 0.84; 59 | 7.2e-12; 0.49; 5.3e3 | 7.6e-26; 0.18; 6.4e7 | 7e-58; 0.33; 6.7e18 |
| NH2, $^2A_1$, ROHF, 0 | 0.00011; 2.1; 1.4e2 | 1.1e-11; 0.74; 7.9e3 | 7.5e-26; 0.18; 6.4e7 | 2.9e-58; 0.13; 2.7e18 |
| NH2, $^2A_1$, ROHF, 1 | 0.00011; 2.1; 1.5e2 | 1.1e-11; 0.73; 7.8e3 | 7.5e-26; 0.18; 6.4e7 | 2.9e-58; 0.13; 2.7e18 |
| OH, UHF, 0 | 1.3e-5; 0.26; 24 | 1.4e-12; 0.095; 1.4e3 | 4.3e-26; 0.1; 5e7 | 2.1e-58; 0.097; 2.7e18 |
| OH, UHF, 1 | 1.1e-5; 0.21; 20 | 1.6e-12; 0.11; 1.5e3 | 2.1e-26; 0.05; 2.4e7 | 2.1e-58; 0.097; 2.7e18 |
| Largest | 0.00011; 2.1; 1.7e2 | 1.1e-11; 0.74; 7.9e3 | 8e-26; 0.19; 1.4e8 | 9.5e-58; 0.44; 1e19 |

As for the [determinant](gradients.md) the error follows the thresholds and not the rounding in the types wider than binary32. The calibration of M5 had at most 0.36 $\tau_{\mathrm S}$ for its molecules and types; that number says nothing about the wider types here.

**(5) Time.** Milliseconds in binary64, one thread, GCC Release, kernel Zen, the least of five runs one after the other, no other run of this work beside them, on a shared host. NH2 with the second SCF of its state. "Derivatives" is one evaluation of every block that the loop takes from the kernels.

| Case, frozen | $K$ | AO integrals | SCF | Energy | Densities | Response | Contraction | Derivatives | `hf_gradient` | The whole run |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Water, 6-31G, 1 | 13 | 26.9 | 1.09 | 0.407 | 0.139 | 0.395 | 170 | 167 | 171 | 170 |
| Ammonia, STO-3G, 1 | 8 | 12.3 | 0.324 | 0.0794 | 0.04 | 0.0979 | 72.9 | 72.9 | 72.9 | 73.3 |
| NH2, UHF, 1 | 13 | 26.6 | 3.49 | 0.49 | 0.291 | 0.736 | 167 | 167 | 166 | 169 |
| NH2, ROHF, 1 | 13 | 26.4 | 2.08 | 0.633 | 0.293 | 0.745 | 166 | 166 | 166 | 168 |
| CH2, ROHF, 1 | 13 | 26.6 | 1.25 | 0.592 | 0.243 | 0.738 | 167 | 166 | 166 | 169 |
| O2, ROHF, 2 | 18 | 76.3 | 2.94 | 3.03 | 1.03 | 1.94 | 572 | 572 | 572 | 583 |
| Water, 6-31G*, Cartesian, 1 | 19 | 46.7 | 3.86 | 1.73 | 0.403 | 1.65 | 359 | 356 | 357 | 363 |
| Water, 6-31G*, solid harmonics, 1 | 18 | 47.7 | 3.13 | 1.43 | 0.347 | 1.39 | 368 | 364 | 366 | 371 |

The derivative blocks alone, timed apart, take 98 to 100 % of the time of the contraction (95 to 103 % in the run before the review). These are least times of separate measurements, no shares that add up. The correlated gradient costs little more than that of the determinant for these molecules; the steps of fifth order do not show yet.

<a id="part-c-step-2-mutations"></a>
**Mutations.** 34 faults of the production code and 29 of the new tests, one at a time in scratch copies, GCC Release, against 16 of the new cases, NH2 in $^2B_1$ among them; all run with the final tests after the review.

- *Production, 28 found.* All faults of the plan's table that change a weight or a nucleus are now found by differences of energies on several molecules, among them the two that step 1 had seen by its three differences alone: $D$ of a closed shell not halved, and $D^{\alpha}$ handed over twice. $D^{(0)}$ for $D$, made exactly symmetric so that no test of the form refuses it, is found by the table, by the charge and by the separated systems. Occupied columns alone or a projected matrix in $\mathcal M_{\mathrm c}$, not planted in step 1, and the factor 2 of M5 on it are found by H4 and its cations alone. Relative errors of $2^{-140}$ in the separable weight are found.
- *Small numbers.* Amplitudes below $10^{-10}$ or weights below $10^{-14}$ left out are seen by the separated systems **alone**: this is what that test adds. The net torque shows them first.
- *Not found, six.* The second dropped mode left out: H4 has one; found by the fixture. A second reduction with the same cutoff: the same numbers; found by `inputs`. $E_{\mathrm{rc}}-E_{\mathrm{raw}}$ with the opposite sign or doubled: at a converged determinant it is below 1e-125 hartree, and both slopes agree with any factor; the order test of [part B](#part-b-results) finds both, run again here. Elements of $\Omega_{\mathrm c}$ below $10^{-10}$ left out in the contraction, or below $10^{-16}$ where it is formed: no molecule here has one that meets a derivative of the overlap. The two tests of the next item find both.
- *Small numbers, after the review.* The kernel test of step 1 made all weights smaller by $2^{-40}$ and could not see a cut at $10^{-16}$; it takes $2^{-200}$ now, but for binary32. A cut where $\Omega_{\mathrm c}$ is **formed**, even at $2^{-33}$, passed all 114 tests of the response and of the fixture that were tried. `mp2-gradient-limits-*` now makes $D^{(0)}$ and $\Theta$ smaller by the same power of two, with the threshold of the response, and requires $D$, $\Omega_{\mathrm c}$ and $\mathcal M_{\mathrm c}$ with the same bits, smaller by this factor. Found are cuts at $2^{-53}$ and $2^{-150}$ in the weights, at $2^{-33}$ and $2^{-53}$ where $\Omega_{\mathrm c}$ is formed, and at $2^{-53}$ in $\mathcal M_{\mathrm c}$.
- *Tests, all 29 found:* the step of the formula off by $2^{-140}$ of itself, a step of $2^{-11}$ and of $2^{-101}$ bohr (refused for other spaces and for noise), another nucleus moved, another core or cutoff at the displaced points, the hole not turned, turned the opposite way or about another axis, another vector than the null vector at two places, orbitals that do not follow the overlap, an interaction energy without one part, the repulsion of the charge left in, a place moved by $10^{-60}$ bohr in the comparison with symmetry. The default thresholds in place of the tight ones, at the displaced points, in the response and in the comparison of two forms, had passed the first version, since with 512 bits they fulfil the conditions on the noise too; the thresholds themselves are tested now. New after the review: the shift by the null vector alone left out, RHF or ROHF on both sides, also in binary64 alone, NH2 from the default start at the displaced points or everywhere, another plane for the parity, the cutoff of H4 lost or replaced, $m$ for $2m$.
- Added after the first round: a limit above $10^{-40}$ hartree/bohr is refused, since the limit grows with the truncation and a wide one would show nothing.

<a id="part-c-step-2-tests"></a>
**Tests.** In the default run, with 512 bits: `mp2-gradient-pairs-closed`, `-pairs-water`, `-pairs-nh2`, `mp2-gradient-slopes-he` and `mp2-gradient-cases`, at most 16 s with sanitizers when run alone; the short run keeps the one difference for each reference of step 1. With the label `long` 41 tests, one for each case and, for the larger molecules, for each displaced nucleus.
They need the scalar type mpfr, which the weekly job `long` does not have. A second job, `long-mpfr`, runs them after the job that builds MPLAPACK, in a Release build with four tests side by side; the job of MPLAPACK runs weekly too for this. Times in seconds in its configuration with the command of the job, four tests side by side, on a shared host with a load between 25 and 63 on 64 processors. They are no measurement of single tests: the same case took up to 1.8 times as long in one run as in another.

| Tests `mp2-gradient-` | Seconds |
| --- | ---: |
| `slopes-water-0`, `-1`, `-2` | 194, 190, 191 |
| `slopes-ammonia-0` to `-3` | 83, 99, 98, 89 |
| `slopes-h4`, `-h4-cation-uhf`, `-h4-cation-rohf` | 3, 4, 4 |
| `slopes-oh-uhf-0`, `-1` | 154, 138 |
| `slopes-nh2-uhf-0`, `-1`, `-2` | 314, 296, 298 |
| `slopes-nh2-rohf-0`, `-1`, `-2` | 195, 190, 193 |
| `slopes-nh2-uhf-2a1-0`, `-1`, `-2` | 278, 307, 391 |
| `slopes-ch2-rohf-0`, `-1`, `-2` | 275, 318, 320 |
| `slopes-o2-rohf-0`, `-1` | 656, 651 |
| `slopes-water-cartesian-0`, `-1`, `-spherical-0`, `-1` | 163, 177, 144, 144 |
| `slopes-li-uhf`, `-li-rohf` | 17, 12 |
| `charge-water`, `-oh-uhf`, `-nh2-rohf` | 21, 27, 26 |
| `separated-h2-he`, `-h2-h-uhf`, `-h2-h-rohf` | 17, 122, 33 |
| `singular-oh-uhf`, `-oh-rohf`, `-ch-rohf` | 33, 125, 128 |
| Sum | 7118 |

The whole command took 30.5 minutes here, configuration and build of the one program not counted; the job has a limit of 180 and each test one of 60 minutes. Computers of the CI have not been tried. The three tests of the additional state are 977 s of the sum. A test for each molecule in place of one for each nucleus would save the work at the center, about an eighth of a test of NH2 or of water, less than a tenth of the sum, and would make the longest tests of these molecules three times as long; the tests stay divided.

*Runs* after the last change of code and tests, by name:

- The tests of the contraction, of the common function, of the pair density, of the response of ROHF and of the repository rules, four trees side by side with 14 jobs: GCC Debug with sanitizers 49 and with all types 136, Clang Release 49, GCC Release with all types 136. All pass, no warning of the compilers.
- The 41 long tests with the command of the CI job, four side by side: all pass. Afterwards four places in the tests got written types in place of deduced ones for the scalar rules; the program built again is the same byte for byte, and so is that of the calibration.
- Kernels Haswell, Zen, Sandybridge, Nehalem and Prescott, 155 runs, none failed: for each kernel the ten modes of the two programs of step 1 for the binary types with GCC and with Clang, and eleven runs of the new program, which compare binary64 with 512 bits: RHF against ROHF, and one group for each molecule but CH2, O2 and water. These are not all comparisons of binary64 with five kernels.
- `slopes nh2-rohf-2a1`, all three nuclei, by hand.

With sanitizers and all types `mp2-gradient-difference-nh2-512` took 37 s beside other tests; it is the [known one](#part-c-tests). No whole suite was run.

*Not shown:* the [black-box comparison](#rohf-forces-external); four shells on four nuclei with a published basis beyond ammonia; molecules of more than 19 functions; calibrations with symmetry for the noise; a worst case of the constants; the cause of the [difference](#part-c-preparation-numbers) from the energies of the preparation (found [later](#part-d-step-3-nine)); the job on a computer of the CI; a human review.

<a id="part-c-step-2-review"></a>
**Review (2026-12-28).** By Pi, GPT 6.3 Astra, with the formula derived anew, 66 comparisons formed again from full digits with decimal numbers, 21 faults of its own and more random directions for the noise. It found no wrong gradient and rejected the record. Judged and corrected by Pi, Claude Opus 5.6, the model of the author, in another session, which reproduced the findings on NH2, on the response constant, on the tool, on the shift and on the small weights with the version that was reviewed:

- *NH2 was in $^2A_1$,* not in the $^2B_1$ of the plan. The rows are calculated again in this state, every point names and tests its state, the higher one is kept as what it is, and the [earlier cases](#part-c-states) with another state are listed. The judge found one more, OH of step 1.
- *Energies of the preparation:* the differences are [recorded](#part-c-preparation-numbers) with what does not explain them.
- *$c_{\mathrm R}$:* a direction above the proposed 2.5. The sample is extended for all cases; the proposal is now 5.
- *Calibration:* random vectors that the solver cannot reach were printed like the others, printed digits were cut before ratios were formed, and the tool named constants from incomplete data. All three are changed.
- *Tests that could pass without evidence:* the shift by the null vector, the comparison of RHF with ROHF, the thresholds, the dropped mode, a component missing from the list, small elements. Each has a control and a mutation now. The comparison of RHF with ROHF in binary64 was missing.
- *Wording* on times, on the vector $\mathbf v$, on the turned determinant and on the axial turn in a comment of part B2.

<a id="part-c-weights"></a>
**Correction of the weights (2026-12-29, with part D, step 2).** The review of the program found that the amplitudes of a closed shell and of equal spins are not exactly symmetric under the exchange of their two pairs, and that the canonical loop turns this rounding into an error that grows with the coefficients ([measurement](#part-d-near-dependence), [design](../design/mp2-gradients.md#exchanged-pairs)). None of the tests above has a nearly dependent basis, and with 512 bits the effect is far below every limit. The weights are symmetric now, and what depends on them was calculated again:

- *Fixture, canonical loop, molecules, invariance, memory:* all tests of part C pass in four builds; shares of the budgets in the [table](#part-c-shares).
- *Long tests:* the 41 of this step and the two of part D in a build as that of the weekly job, eight side by side, 13.5 minutes, all pass. In the [table](#part-c-table) one number changed, that of binary64 for H4 as RHF, 6.9e-15 to 5.1e-15 hartree/bohr; no limit, slope or digit with 512 bits did.
- *Calibrations (1) to (4)* with the same program, directions and five kernels: the constants are the same to four digits, $c_{\mathrm S}$ 0.6826 and $c_{\mathrm R}$ 4.182 measured, 2 and 5 decided, and so are all numbers of the torque. The [tables](#part-c-calibration) have the new numbers. In binary64 single last digits and the floor of H4 changed; in the wider types also errors and defects, by up to a factor of about three, those of the reference alone too: this is the longer [DIIS history](scf.md#diis-history) of the SCF, which came after the first calibration, and not the weights. No constant or factor that was decided is affected.
- *A test that tested little.* The orbitals of the models by hand, for [`mp2-pair-density`](../../modules/posthf/tests/pair_density_model.hpp) and the counting allocator, were all one and the same number: their generator began at its fixed point. A weight with two holes exchanged passed the comparison with plain sums in the exact types; the fixture finds such faults. The start is another one now, and all comparisons hold.

<a id="part-d"></a>
## Part D: density matrices and `mahoqc-mp2-gradient`

Plan, proposed on 2026-12-27 by an AI agent before any production code, reviewed by a second and corrected after a judgement by a third. The library code of the matrices ([results of step 1](#part-d-results)) and the program ([step 2](#part-d-step-2)) exist since 2026-12-29. For the [formulation](../formulation/mp2/mp2-density-matrices.md) and the designs of the [matrices](../design/mp2-gradients.md#density-matrices) and the [program](../design/mp2-gradients.md#mp2-gradient-program). Symbols, propagation, precision of the fixture and all rules of the parts before hold.

*Source fidelity.* Two readings by AI agents on page images, the drafter ([notes](../notes/mp2/m10-mp2-gradients-notes.md#density-matrix-comparison)) and a reviewer with a derivation of its own. No human reading. No paper read prints the matrix of order two over orbitals in this form, its partial traces, the frozen core in it, or the occupation above one; these rest on the derivation and the checks below.

<a id="symbolic-d"></a>
### Mathematical checks of part D

[`verify_mp2_density_matrices.py`](../../tools/symbolic/verify_mp2_density_matrices.py), CTest `symbolic-mp2-density-matrices`: `MPG-TR-009` to `MPG-TR-016` in exact rational arithmetic, standard library only. Result of 2026-12-27: all 276 lines pass, 200 of kind `finite` and 76 of kind `control`; about 12 s (Python 3.12, and 3.14 in the environment of the CI).

- *Models.* Stationary: RHF (2,2) in four orbitals with one frozen orbital and one dropped mode; UHF (3,2) in five with unequal cores and (2,1) in four with a frozen alpha orbital and a dropped mode; ROHF (3,2) in five and (4,2) in five with two open orbitals, both with one frozen orbital of each spin, the last with a dropped mode. With a residual: RHF, UHF with a dropped mode, ROHF with two open orbitals. UHF with one and without beta electrons.
- *Reference.* Operators applied to determinants. The unrelaxed matrices are compared element by element, for one model of each reference with operators that have one independent element, those included whose derivative is zero. For the relaxed ones the rotation of the orbitals is solved for each random operator from the conditions of determinant and core. For RHF these operators do not change when both spins are interchanged, with numbers of their own for equal and unequal spins.
- *The bound on an occupation* is tested with its exact value, a number $p+q\mu_{+}$ whose sign is found by squaring, and in three planes where it is an equality.
- *What it shares with the formulas:* the integrals and orbitals of the models, the conditions, and the first-order function, whose stationarity is a check of [part A](#symbolic-a). It contains no multiplier and no matrix of order two.
- *Mutations.* 56 changed copies, each with one change in a factor, sign, spin, index or term, in the equations, in the reference or in what both use. All end with status 1, and each of the eight transformations fails in at least one of them. The first version did not notice $S$ in place of $\gamma S$ and a bound with a thousandth of the excess, and left out the elements whose derivative is zero; the review found this.
- *Not shown:* larger models, three open orbitals, a singular response matrix, rounding, the layout of files.

<a id="oracle-d"></a>
### Independent verifier, part D

Written on 2026-12-28 by an AI agent before any C++ code of part D, [reviewed and judged](#oracle-d-review) by two others the day after; accepted by the owner on 2026-12-30. CTest `mp2-density-matrices-reference`.

[`mp2_gradient_matrices.py`](../../tools/reference/mp2_gradient_matrices.py), run by `mp2-gradient-oracle.py --part matrices`, written from the formulation, the derivation, the design and this plan. It writes [`mp2-density-matrices.json`](../../modules/posthf/tests/data/mp2-density-matrices.json) and four packed files beside it; its header documents the format. The models are those of [`response.json`](../../modules/response_gradient/tests/data/response.json) and [`rohf-response.json`](../../modules/response_gradient/tests/data/rohf-response.json), named there. The new file has only what these two lack. Amplitudes are in it for the 11 models that [`correlated-gradient.json`](../../modules/scf_gradient/tests/data/correlated-gradient.json) does not have.

| Way | Method |
| --- | --- |
| Spin orbitals, the path of the plan; 240 digits, exact models too | One list of spin orbitals, turned at random inside the frozen, the active and the virtual space of each spin. Amplitudes from linear equations. The coefficients of $h$ and $v$ in [`MPG-EQ-108`](../derivations/mp2/mp2-density-matrices.md#mpg-eq-108) as full tensors, averaged over the eight images of [`MPG-EQ-109`](../derivations/mp2/mp2-density-matrices.md#mpg-eq-109), then all indices turned to the frame of the output. $D$ from the matrix over functions |
| Determinants; fractions in exact models | [`MPG-EQ-013`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-013) for **every single element**: the derivative with respect to the operator that has only this number, applied to determinants over the frame of the output. Its Fock matrix comes from determinants with one electron more, less or moved. The multipliers stand with their conditions; no relaxed $D$ is formed |
| Equations of the formulation | [`MPG-EQ-011`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-011), [`016`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-016), [`017`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-017), [`018`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-018), as a program will use them. A third calculation: it is compared with the results, stands for a program with few bits and carries the scales |

All share $h$, the integrals, orbitals, $D^{(0)}$, $U^{\sigma}$, the solution of the response in one form or the other, the order of the elements, and elimination. They are three ways to the matrices and **not** three calculations of the response or of the model.

*Models.* All 82 of the files of parts A, B and B2 are calculated and checked in every generation; those of part A have no response and give the unrelaxed pair only. 48 are written, 42 in fractions and 6 with 200 digits. Not written: the 28 of part A; `rhf-dropped-other-fock` and `uhf-dropped-other-fock`, whose matrices are those of the models without this ending; `scf-uhf` and the three `scf-...-indefinite`. This is a choice for the size of the file and no proof that they are redundant. Every case that this part requires is covered, not every shape: ROHF (4,2) in six orbitals with nothing frozen and ROHF (3,2) with two alpha and one beta orbital frozen exist in part A alone.

| Case | Models |
| --- | --- |
| Different numbers of frozen orbitals | `uhf-unequal-cores`, `uhf-beta-frozen`, `uhf-all-frozen`, `uhf-dropped`, `rohf-alpha-core`, `rohf-unequal-cores`, `rohf-degenerate`, `rohf-small-residual`, `rohf-dropped-residual`, `rohf-all-frozen` |
| Frozen orbitals of ROHF that are mixtures, with doubles of opposite spins | `rohf-4-2-core`, `rohf-unequal-cores`, `rohf-dropped`, `rohf-residual`, `rohf-closed-dropped`, `scf-rohf-dropped` |
| Dropped modes | The nine with `dropped` in the name, of which `rohf-two-dropped` has two, and `scf-uhf-degenerate`, two |
| No beta electron | `uhf-no-beta`, `rohf-no-closed`, `rohf-no-closed-residual` |
| Three open orbitals | `rohf-three-open` |
| Beta fully frozen, doubles of two alpha electrons | `uhf-beta-frozen`; `rohf-3-1-core` |
| Every electron frozen; no virtual orbital | `rhf-all-frozen`, `uhf-all-frozen`, `rohf-all-frozen`; `uhf-no-virtual`, `rohf-closed-no-virtual` |
| Singles alone | `rohf-singles-only`, `rohf-no-virtual-residual` |
| Residual | The ten with `residual` in the name or `uhf-dropped`, all with two targets of the energy; `rohf-all-frozen` with $E_{\mathrm{rc}}=E_{\mathrm{raw}}$ |
| Equal levels, with $\gamma$ over functions | `rohf-degenerate`, `scf-rhf-degenerate`, `scf-uhf-degenerate`, `scf-rohf-degenerate` |
| One closed shell in two forms | `rhf-2-2`, `uhf-closed`; `rhf-residual`, `uhf-closed-residual`; `rhf-core`, `rohf-closed`; `rhf-dropped`, `rohf-closed-dropped` |

In 34 models the $\alpha\beta$ block has a part that [real integrals do not see](../derivations/mp2/mp2-density-matrices.md#mpg-eq-111). For the rare cases of the table the program compares the list of the models with what the numbers show, for frequent ones a least number.

*A singular response,* `singular`: a UHF determinant (2,1) in fractions over five functions $s$, $x$, $y$, $x'$, $y'$ of nuclei on an axis. One alpha electron stands in a mixture of $x$ and $x'$ and none in $y$, so that the turn of all orbitals about the axis is a null vector $\mathbf l$ of $\mathbf A$, exactly, and $\mathbf l^{T}\mathbf y=0$. Written: the inputs, two solutions, for each the relaxed pair, $D$, $\Omega$ and the gradient with its terms, derivative integrals for each place as in [part C](#oracle-c), and $\mathbf l^{T}\mathbf g_x$ for every coordinate.
Energies and whole traces of both solutions are equal fractions; the matrices and, as [`MPG-EQ-015`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-015) requires, elements of the partial traces are not. Along the axis the gradient is the same. For the direction $x$ it differs by $2m\,\mathbf l^{T}\mathbf g_x$, $m=\tfrac12$ the multiple of $\mathbf l$ in the second solution. The derivative integrals of this direction are any numbers without symmetry: it is a test of the algebra and no displacement of a nucleus of a linear molecule.
A linear molecule whose determinant keeps both mirrors through the axis cannot give this control. With the open orbital along $x$ the turn $\mathbf l$ is odd under the reflection of $x$ and under that of $y$. The displacement of a nucleus along $x$, $y$ or the axis is odd under at most one of them, so that $\mathbf l^{T}\mathbf g_x=0$ for every nucleus and direction. Nothing is said of a determinant that breaks a mirror or of other null vectors.

*Written for each model:* $\gamma_0$, $\gamma$, $\Gamma_0$, $\Gamma$ in the frame of the output, every element that a packed file has and in its order; for equal levels $\gamma$ over functions; the four partial traces, the whole trace, the energy, natural occupations; scales. Everything is by spin; for RHF the beta part is left out, the partial trace $\beta\alpha$ included, since it equals the alpha part. A matrix is a list of signed places in a list of the different numbers. $\Omega$ is in the files of parts B and B2 with its scales and is not repeated; its correlation part is $\Omega-\sum P^{\sigma}F^{\sigma}P^{\sigma}$.

*Packed files.* The relaxed matrices of `uhf-dropped`, orders one and two, as binary64 and as `mpfr` with 256 bits, written from the text of the [side-car format](../design/side-car-format.md#rdm-spin-blocks) alone. The text decides everything that was needed. The model has one beta electron, so that the $\beta\beta$ block is not zero, and five functions for four orbitals.

*Who forms the budgets.* The file has the scales $x$ and the factors $w$ of $\delta z$ for every element of both pairs, in units of $e$, and over functions for equal levels. The budget is $e\,x$ for the unrelaxed and $e\,x+w\,\delta z$ for the relaxed pair, absolute, without any other term, with $\delta z$ of [part B](#oracle-b) from the numbers of the source file. Where a scale is zero, the number is exactly zero on both sides; without a gap there are no scales and all elements are exact integers.
The C++ test forms $\sigma$, $\max\lvert\hat z\rvert$, $\delta z$; the budgets of the occupations from the row sums of these budgets with their own terms; the budget of the update; the limits of all checks of the run; the scales of the comparison with [given matrices](#given-d); everything for molecules and for data of one run.

*Checks of the program.*

- The first two ways agree to 180 digits in every element, the last two as fractions in exact models. $D$ from the multipliers equals $D$ over functions.
- The energies [`MPG-EQ-014`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-014) against those of the source files; partial and whole traces against [`MPG-EQ-015`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-015), and that the rule of a state fails; a part $a_{pr}b_{qs}$ has no energy and no trace; $\gamma$ over functions.
- Occupations from eigenvectors, for the sum in the frame $X$, against counting: the number of eigenvalues below and above each value at a distance of $10^{-196}$, from the signs of an elimination over the alpha orbitals.
- The order of the elements, made by sorting, against the index formula for one to six orbitals, and that [three terms](#visible-d) occur in none of them; the repetition with 280 digits from the same inputs, which uses at most $5\cdot10^{-83}$ of $10^{-3}$ of a budget at 512 bits.
- *Two targets.* $E_{\mathrm{rc}}$ and $E_{\mathrm{raw}}$ of the determinants with a residual are at least $1.7\cdot10^{22}$ budgets apart in binary128 and $2\cdot10^{112}$ with 512 bits, for a response solved to the default threshold; required are $10^{3}$.
- *Scales.* Every scale as it is written against a second derivation in binary64, with whole matrices and with the magnitudes over the eight images, with the allowances of part B. The scale of $D_{mi}$ is that of the source file. The equations with 24 and 53 bits, inputs rounded once, stay inside; inputs moved by their own budgets too. The update stays inside its own row of the budgets and uses at most 0.032 of it.
- *What is written, read again.* Every list, that over functions included, against the matrices; traces and energies by sums over the text. The inputs of `singular` against the model, and its response, $D$ and $\Omega$, whole and correlation part, from these inputs by the equations of part B. The packed files with every member of their descriptions, checksum and line ends; every number is the correctly rounded one.

`--check FILE --part matrices` calculates all three ways, the determinants in fractions included, the relations, the scales and the singular model again, requires the same text of every record, and compares the packed files. It leaves out the operators for the amplitudes, the repetition, the experiments with few bits and moved inputs, the distance of the targets, and the 34 models that are not in the file. `--compare` does everything and compares the bytes.

*Derivatives with respect to operators,* `--part matrices --differences`, no fixture. For all 82 models a random one-electron operator, a random general two-electron operator, and one of the form $a_{pr}b_{qs}$ that real integrals do not see; 60 digits, step $10^{-10}$, fourth order. The energies belong to a general antisymmetric $v$; no density of second order is formed. With orbitals and core kept they give the unrelaxed pair, with both optimized again the relaxed one, for stationary determinants. All 372 derivatives agree within $4\cdot10^{-36}$ hartree; required are $10^{-26}$. The operator that real integrals do not see must be antisymmetric and not zero, and it must have a derivative in every model whose matrix has such a part. The gradient of the singular model along the axis agrees within $3\cdot10^{-33}$ hartree/bohr.

*Results of 2026-12-29.* 48 models, 984,302 bytes, packed files of 160, 1,424, 1,707 and 15,149 bytes. Equal bytes with one and with twelve processes and on two systems (Python 3.12 with mpmath 1.2.1, Python 3.14 with mpmath 1.3.0, there also with a German locale and another hash seed). The generation takes 55 to 68 s with one process and 7 to 11 s with twelve; the check 26 s with one process and 7 to 8 s with four; the operators 8 to 9 s with twelve, on a shared machine. MahoQC's JSON reader accepts the file: 11,093 numbers as strings, each of which fits binary32 when a fraction is scaled, and 133,733 integers.
A program of the author that uses the text of the format alone and no code of the verifier reads the files and forms all 47,020 numbers of the 48 models again, exactly or to 180 digits, and the packed files. It does not form the scales. For the singular model it finds the gradients of both solutions as equal fractions from $\gamma$, $\Gamma$ and $\Omega$.

*Width of the budgets*, with $\sigma=0$, the largest element: $\Gamma_0$ $3.0\cdot10^{-3}$ in binary32, $5.6\cdot10^{-12}$ in binary64; $\Gamma$ 44 and $8.1\cdot10^{-8}$, in `rohf-unequal-cores`, $7\cdot10^{-26}$ in binary128, $6.3\cdot10^{-69}$ with 256 and $5.4\cdot10^{-146}$ with 512 bits.

*Faults.* 88 copies of the program with one fault each: 85 are found by the generation, one, results with 190 digits, by `--check` of the unchanged program, and two change no byte: a control switched off, and the sign of a term that no stored element contains, [below](#visible-d). 36 more copies test the controls that the [judgement](#oracle-d-review) added or changed: 35 are found, and the last one only makes the limit of the trial of the update smaller, which still holds. Of ten faults in the experiment with operators nine are found; the tenth changes no result. In seven models each kind of member was replaced by another JSON type, spelling, sign or digit, or a shorter, longer or reversed list, in four of them every eleventh of these changes: 11,807 records, all refused.

*Not visible to it:* a common error in the definitions, in the solution of the response, which it takes from the source files, in the active and frozen spaces, in one permutation of the orbitals of the output applied everywhere, or in the reading of the budgets, since one author wrote both derivations; the order of members in the output, memory, errors, warnings; labels of species; larger models; complex orbitals.

<a id="oracle-d-review"></a>
*Review and judgement, 2026-12-29.* Before reading the program the reviewer derived four models in fractions with a program of its own from the equations, `rhf-dropped`, `uhf-unequal-cores`, `rohf-residual` and `uhf-dropped`: all 2,950 stored elements and partial traces, eight energies, eight whole traces and the packed files are equal. It calculated three scales by hand and found no wrong value, but: a statement on the occupations that holds for the sum over the spins alone; a request for an unwritten model that gave an empty document; written fields without a second reading; a probe that could be zero and still pass; a trial of the update with other scales than those of its row; terms that no stored element contains; statements that were too general.
The judge confirmed these and closed them. No number of the fixture, no factor and no tolerance changed. Two more things came out: the two virtual turns of $\alpha\alpha$ alone are seen by one model, and no model sees the occupied turns of $\beta\beta$ alone. The response file of part B2 has no model for the second, and one more model with its own inputs would exceed 1 MB; a [hand-made determinant](#turns-by-hand) takes this place.

<a id="budgets-d"></a>
### Budgets of part D

| Comparison | Budget | Kind and reason |
| --- | --- | --- |
| Every element of $\gamma_0$, $\gamma$ in the orbitals of the fixture | Propagated $\delta D^{(0)}$ of part A, $\delta D$ of part B or B2, plus $e(\lvert n\rvert+\lvert D\rvert)$ for the sum; for ROHF through [`MPG-EQ-017`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-017) by the product rule of [part B](#budgets-b) with $\delta U=e\lvert U\rvert$ | Rounding and response residual. $U$ is an **input** of the fixture, rounded once. A degenerate block diagonalized anew has another frame and is compared over AOs only |
| Every stored element of $\Gamma_0$, $\Gamma$ | $\delta$ of its terms in $D$ and $t$, with $\delta t=64Ke(L/\gamma)b_0$ of [part A](#budgets-a), plus $8e$ times the sum of the magnitudes of the terms. RHF, $\alpha\alpha$: $\delta t_{ij}^{ab}+\delta t_{ij}^{ba}$. ROHF: $\delta t$ is zero for the frozen padding **before** the turn and goes through the four turns one after the other, each a sum of $n$ products with $\delta U$ by the same product rule | Rounding |
| The same elements with **given** $D^{(0)}$, $D$, $t$, $U$, in every type, beside the two rows above | $e$ times the scales of the [rule below](#given-d); no $\sigma$, no $\delta z$ | Rounding alone. Added on 2026-12-29 before the C++ code, as in part C, since the budgets of computed relaxed matrices are wide in binary32 |
| Relaxed matrix by the update against a direct filling with the same $D$, $t$ | $16e$ times the sum of the magnitudes of all terms of both ways, the old element included and with $\lvert D\rvert+\lvert D^{(0)}\rvert$ in place of $\lvert D-D^{(0)}\rvert$ | Rounding, also where the difference cancels |
| Each [check of the run](../design/mp2-gradients.md#density-checks) on the fixture and on molecules | Its own limit; the ratio value/limit is recorded if the limit is positive | Rounding. Identities at every residual, compared with data of the same run and not with the fixture |
| Energies of both pairs on determinants with a planted residual, against the exact $E_{\mathrm{raw}}$ and $E_{\mathrm{rc}}$ of the fixture | Limit of `energy_two`; for the relaxed pair plus $2\,\delta z\sum_j\lvert g_j\rvert$, where $j$ runs over the unknowns of the response: $g_j=f_{ai}$ for RHF (once), $f^{\sigma}_{ai}$ for UHF and $g_{rp}$ of [`RSP-EQ-012`](../formulation/gradients/rohf-response.md#rsp-eq-012) for ROHF, the absolute value taken **after** the sum over the spins for virtual–closed pairs | In binary128 and MPFR(512) the two targets differ by at least $10^3$ times the budget in this case; the verifier checks this. In the narrower types only the identity is tested. The hand-made determinant is of [kind (b)](#tests-a) and does not go through the gate of the SCF |
| Natural occupations, sorted, against the verifier | Largest row sum of the propagated $\lvert\delta\gamma\rvert$, plus $64Ke\lVert\gamma\rVert_{\infty}$; for the sum over the spins the row sums of both spins, each in its own orbitals, are **added**, plus $64Ke$ and $2\tau_X$ times $\lVert\gamma^{\alpha}\rVert_{\infty}+\lVert\gamma^{\beta}\rVert_{\infty}$ | An eigenvalue of a symmetric matrix moves by at most the spectral norm of the change, which an orthogonal frame leaves unchanged and which adds over the spins |
| $\gamma_{\mathrm{AO}}$ from the files `relaxed_mo` and coefficients against the files of `relaxed_ao`: total, and for UHF and ROHF alpha and beta, each for itself | $64Ke\,\lvert C\rvert\lvert\gamma\rvert\lvert C\rvert^{T}$, element by element, summed over the spins for the total | Rounding |
| The file `energy_weighted_ao` against $\Omega$ of the library function for the same run; $\Omega$ of this function over AOs, whole and with its correlation part apart, against the fixture | Equal bits; the budgets of [part B](#budgets-b) and [B2](#budgets-b2) | No file holds $\Omega$ over orbitals, so that the files cannot be compared with each other |
| Energy [`MPG-EQ-014`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-014) from density and coefficient files with overlap, kinetic energy, attraction and repulsion of `mahoqc-integrals`, both pairs | Limit of `energy_two` | A reader that shares no code with the writer. The input of `mahoqc-integrals` is the geometry **printed** by the run, which is the projected one with symmetry, in the same scalar type, basis and function kind, so that the order of the functions is that of the files. The nuclear energy and the target, $E_{\mathrm{raw}}$ or $E_{\mathrm{rc}}$, are those of the output. The level defects are in the limit and not in the target |
| Derivative with respect to a one- and to a two-electron operator, below: $\delta(\eta/2)$ against its target | $2\lvert\delta(\eta)-\delta(\eta/2)\rvert+10^{-100}$ hartree | Truncation, by its own estimate |
| `results.mp2` against `mahoqc-mp2`; the five terms of `gradient_terms.hartree_fock` against `gradient_terms`, and its `total` against `gradient`, of `mahoqc-scf-gradient`; `gradient` against the library function of part C | Equal bits | One code |
| Any accepted memory limit | Equal bits of `results` except `blocks.batch_width`, `blocks.peak_payload_bytes`, `memory`; equal files | No batches outside the energy phase |
| `species` with symmetry on, molecules in four types | Its limit; the ratio value/limit is recorded for a positive limit only, at zero the exact comparison and no ratio | Fixes the limit that [part A](#calibration-a) left open |

<a id="scales-d"></a>
*Reading of the first two rows,* a clarification of the plan of 2026-12-28, judged on 2026-12-29: made **after** the verifier and **before** any C++ code. The table did not say which triangle of a product, which order of the turns, which $D$ in the last sum and how many terms for a closed shell. No factor changed. The [verifier](#oracle-d) and a test that forms the scales itself use the same reading. Data, errors and rules are those of [part B](#scales-b) and [part B2](#scales-b2).

1. $D^{(0)}$ over the orbitals of a spin has the error $64Ke(L/\gamma)A_D$ of part A, singles included; $t_{ij}^{ab}$ has $64Ke(L/\gamma)M/\lvert\Delta\rvert$, zero for frozen orbitals and for equal spins with $i=j$ or $a=b$.
2. $D$: $D_{mi}$ by step 2 of parts B and B2; $D_{ai}$ is $z$ for UHF, half of it with half its error for RHF, and $D^{(0)}_{ai}+((U^{T}Z)U)_{ai}$ for ROHF.
3. ROHF: $(UD)U^{T}$ with $\delta U=e\lvert U\rvert$. The two triangles of this product have different errors; the one with $p\ge q$ is taken for both. $t$ is turned in the order $i,j,a,b$, the [order of the program](../design/mp2-gradients.md#density-matrices). For equal spins the stored element $p<q$, $r<s$ counts.
4. $\gamma$: the error of $D$ plus $e(\lvert n\rvert+\lvert D\rvert)$ with the turned $D$. Over functions $(C\gamma)C^{T}$ with $\delta C=e\lvert C\rvert$, the triangle $\mu\ge\nu$ for both.
5. $\Gamma$: the errors of those terms of [`MPG-EQ-016`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-016) that the element has, plus $8e$ times the sum of their magnitudes. For RHF with equal spins $t_{ij}^{ab}$ and $t_{ij}^{ba}$ are two terms, also in the magnitudes.

The factors $w$ are the same with $e=0$ and the error 1 of every $z$. The scales for $e=2^{-52}$ serve every smaller $e$. One element of `scf-uhf-degenerate`, zero by symmetry, and its images have a scale that itself falls with $e$; there the written one is larger than the rule gives at 512 bits.

*Reasons.* (3) One triangle must be named, since a test that takes the other one gets other numbers; $p\ge q$ is the triangle of the lists of the fixture. The upper triangle of the container of M8 is a rule of storage and none for this product. The order $i,j,a,b$ is that of the indices as they are written; magnitudes of intermediate results enter, so that another order gives other scales. (4) Not a choice: [`MPG-EQ-011`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-011) after [`MPG-EQ-017`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-017) adds the turned $D$ to $n$. (5) A choice that has to be disclosed: the design forms $t^{\alpha\alpha}$ by one difference of two amplitudes, and both operands count. The sum is never smaller than with the difference as one term, so that this is the weaker reading.

<a id="given-d"></a>
*Given matrices,* the third row. $D^{(0)}$, $D$, $t$, $U$ and, for equal levels, $C$ are inputs with the error $e\lvert x\rvert$, each rounded **once** to the type. Points 3 to 5 above then hold unchanged. $D$ over $C^{\sigma}$ is formed from $D^{(0)}$, the core multipliers and $\mathbf z$ of the files of parts B and B2 with at least 64 bits more than the type; what is zero by structure is set to zero. A build without such a type leaves out this row for its widest type and says so. $t$ is that of part C or of this file. The test forms the scales itself by these rules, which the C++ code under test does not contain; the fixture does not have them. It checks itself on five numbers, calculated from the files of parts B, B2 and C with fractions and without the verifier, indices from zero, in units of $e$:

| Element | Scale |
| --- | --- |
| `rhf-2-2`, $\Gamma$, $\alpha\alpha$, $(0,1;2,3)$: two amplitudes, 899/37500 and 117/12500, each with $1+8$ | 3/10 |
| `rhf-dropped`, $\gamma_0$, $\alpha$, $(1,1)$: $D=-1682713/36000000$, $1+2\lvert D\rvert$ | 19682713/18000000 = 1.0934841 |
| `uhf-dropped`, $\Gamma$, $\beta\beta$, $(0,2;0,2)$: $D^{\beta}_{22}$ alone, $9\lvert D^{\beta}_{22}\rvert$ | 1015730753/1300500000000 = 7.8103095e-4 |
| `rohf-residual`, $\Gamma$, $\alpha\beta$, $(0,0;3,2)$: four turns with $64K=320$, then $8\lvert\check t\rvert$ | 323724725500437/8544921875000 = 37.885042 |
| `rohf-residual`, $\gamma_0$, $\beta$, $(1,0)$: $(UD)U^{T}$, then $\lvert\check D\rvert$ | 156501009550730287/6835937500000000 = 22.893862 |

With these scales the largest budget of an element is $6.4\cdot10^{-5}$ in binary32 and $1.2\cdot10^{-13}$ in binary64, in `rohf-two-dropped`. An unrelaxed matrix in place of the relaxed one is seen in all 43 models in which the two differ, in binary32 by at least $9\cdot10^{3}$ budgets. The equations with 24 and 53 bits use at most 0.25 of the budgets.

A comparison of a **relaxed** quantity with the fixture needs a response matrix without a zero mode. The algebraic rows, the update, the checks of the run and the files, hold for any multipliers.

**Two-electron operator.** The decisive test of $\Gamma$ through the production code. In the library the AO repulsion tensor is replaced by $(\mu\nu|\lambda\kappa)+\eta\,Q_{\mu\nu}Q_{\lambda\kappa}$, and the SCF is converged at every $\eta$. The matrix is fixed **over AOs**: with the numbers $\mu,\nu$ of the functions from zero, $Q_{\mu\nu}=\tfrac18\bigl([(\mu+1)(\nu+1)\bmod7]-3\bigr)$, symmetric and exact in every type.

- *Differences.* $\delta(\eta)$ is the formula of the [energy differences](#energy-differences-c) in $\eta$ in place of the coordinate, $\eta=2^{-40}$ and $2^{-41}$, with $E_{\mathrm{raw}}$ alone; MPFR with 512 bits, symmetry off and the thresholds given there. Its noise condition, with $\eta$ in place of $h$, and the records of retained, frozen and occupied spaces at every point hold here too.
- *Targets,* with the relaxed matrices of **one** solution at $\eta=0$: $\tfrac12\sum_{\sigma\tau}\sum Q^{\sigma}_{pr}Q^{\tau}_{qs}\Gamma^{p\sigma,q\tau}_{r\sigma,s\tau}$ for the two-electron operator and, in a second run with $h+\eta Q$, $\sum_{\sigma}\sum_{pr}Q^{\sigma}_{pr}\gamma^{\sigma}_{pr}$. $Q^{\sigma}=C^{\sigma T}QC^{\sigma}$ is formed for each spin with its orbitals of the output; for UHF the two differ.
- *Cases:* water with a core (RHF); NH2 with a core (UHF and ROHF); the cation of the four hydrogens of part C with a dropped mode (UHF), and with ROHF and one frozen orbital, where the correlation consists of singles alone.
- *Controls.* The unrelaxed matrices must miss each target by more than $10^3$ times the budget, for the case with singles alone too. A case in which they do not, or whose noise or spaces miss their conditions, has **no result** and is replaced by a case with another geometry, recorded; the limit is not changed.

What it does not show: the part of $\Gamma$ that [real integrals do not see](../derivations/mp2/mp2-density-matrices.md#mpg-eq-111). That part is tested by the fixture alone.

<a id="tests-d"></a>
### Tests of the program

- *Fixture,* all 48 models, in four types and MPFR with 512 bits: $\gamma$ and $\Gamma$ from computed and, beside them, from [given matrices](#given-d); energies; traces. Occupations of each spin **and** of the sum: first the number of values as the program returns it, before anything is cut to a common length, then the values. The models named [below](#needed-d) are not left out in any type.
- <a id="turns-by-hand"></a>*Turns by hand.* No model of the fixture sees whether the two occupied turns of $\beta\beta$ are missing: with two active beta holes the frozen beta orbital of its models does not mix with them, and the determinant of the plane is one. A hand-made determinant of five orbitals, three occupied beta orbitals of which the first is frozen, $D=0$, $t_{12}^{34}=x$ as the only amplitude and
  $U_{\mathrm{occ}}=\tfrac13\begin{pmatrix}2&-2&1\\1&2&2\\2&1&-2\end{pmatrix}$, $U_{\mathrm{vir}}=\tfrac15\begin{pmatrix}3&4\\4&-3\end{pmatrix}$ gives $\check t_{01}^{34}=\tfrac23x$, $\check t_{02}^{34}=-\tfrac13x$, $\check t_{12}^{34}=\tfrac23x$. Without the occupied turns the three numbers are $0,0,-x$, without the virtual ones $-\tfrac23x,\tfrac13x,-\tfrac23x$, without any $0,0,x$, with the active block alone $0,0,\tfrac23x$. For $\beta\beta$ and for $\alpha\alpha$, with the scales of given matrices.
- *Keys.* Each key of the [table](../design/mp2-gradients.md#mp2-gradient-program) absent, at its default, at each allowed value, with a wrong type, out of range, unknown, repeated in `write`; each conflict; location and text. `mp2_gradient` and `mp2_response` refused by every other program with the message of today for an unknown key.
- *Output.* Order and presence of all members for the three references, symmetry on and off, `max_order` 1 and 2, no unknowns, everything frozen, one nucleus; units; nulls. Schema check of the harness. Occupations: length, order.
- *Echo and replay.* The echoed input run again with its archived guess: equal bits of `results` and files, for each reference, with a file restart, a given `mp2_response` in decimal text, defaults left out.
- *Files.* Each name alone and all together; read by a program in Python that uses the format document only. The same program reads the packed files that the **verifier** wrote, and the writer of the library is given the matrices of that model: both files must have equal elements at equal places. In addition checksum and length; two columns of $C$ exchanged as control where this changes the energy; ROHF with a frozen orbital that is a mixture; a stdin run without prefix.
- *Publication.* A write that fails at each file in turn, by a directory without permission and by an injected failure in the test build; a check that fails after the first file of order two has been staged: no final name touched, files of guess and SCF included, no temporary file left, files of an earlier run unchanged. Apart from these an injected failure of the second and of a later **rename**: an error, no temporary file left, and for each final name either the complete old or the complete new file.
- *Order of errors.* Two faults at once for each pair of neighbouring steps of the [table](../design/mp2-gradients.md#mp2-gradient-errors) that an input or the library can produce, and in addition: `mp2_gradient` that is no object with a wrong `mp2.frozen_core`; a file that cannot be staged for the unrelaxed matrix with a planted defect of the relaxed one; input from standard input without a prefix. Exit status, no `results`.
- *Checks of a matrix.* For each check, matrix, spin and part a planted defect of **each sign** above the limit, a value equal to the limit, which passes, a NaN and an infinity in an operand, an infinite limit, a failed eigensolver for `occupations`. A limit of zero with a value of zero and with one that is not. No gap at all; ROHF with singles alone; no amplitude.
- *Response.* Warnings and members for each of the two observations, for both and for none, from planted observations; a molecule on which one is seen is recorded with its input and is not required to show it in another environment, since a null direction need not be visited. A singular matrix whose equation can be solved, at a stationary determinant, with two solutions that differ by a null vector: the relaxed matrices differ, the energies and traces agree within their budgets, and the components of the force agree for those directions only for which the verifier shows that $\mathbf g_x$ is orthogonal to the null space of $\mathbf A$. At least one such direction is included. The model `singular` of the [verifier](#oracle-d) has both kinds of directions; a linear molecule whose determinant keeps both mirrors through the axis has only the first kind and does not replace it. Neither relaxed matrix is compared with a unique fixture. `stability` in every run. `max_iterations` 1 gives `not_converged` for a molecule whose run with the default limit has just taken more than one step; an empty set of unknowns and an equation that is solved in one step succeed. A requested `mp2_response` above the default changes only the echo.
- *Memory.* In the library: minimum of each phase accepted, one byte less refused, for each phase that can be the largest one, among them order two for RHF, UHF, ROHF with a turned $t$, empty spins; the counting allocator finds the planned bytes; an extent that cannot be represented. In the program: the least sufficient whole number of MiB and the one below it.
- *Loose input.* SCF thresholds above the defaults: accepted if the iteration went below them anyway, otherwise refused at step 6; no gate is loosened for a test.
- *Types and environment.* Four types; hostile locale and terminal; `--version`; one thread.
- *Unchanged.* All other programs over every input of `regressions/` and `samples/` against the commit before, bit for bit, as in part A. `mahoqc-ci` with `ci.density` is among them, because `rdm` gets a new user.
- *Outside evidence.* The [comparison of ROHF forces](#rohf-forces-external) and that of the RHF and UHF gradients, fixed in part C, are run with this program. Density matrices are **not** compared with another program: the definitions would have to be known.

<a id="calibration-d"></a>
**Open calibrations of part D,** recorded with all numbers: (1) ratios of value and limit of every check with a positive limit (at zero the exact comparison is recorded and no ratio; extrema are taken over defined ratios only) over the molecules of [part A](#budgets-a) and [part C](#energy-differences-c) in four types, and the smallest ratio that a planted fault of each kind of the table below gives. A limit may be made smaller afterwards; if a correct run exceeds one, the cause is shown first and the owner decides. (2) Largest elements between species of $D$ and $\Omega$, without a limit. (3) Largest and smallest occupations met, for the manual. (4) Time and share of order two.

<a id="mutations-d"></a>
### Mutations of the code, part D

| Fault | Found by |
| --- | --- |
| In the **stored** triangle: $t_{pq}^{rs}$ left out or doubled; sign of $D_{ps}n_q\delta_{qr}$; exchange term in the $\alpha\beta$ block | Fixture; `energy_two` |
| In a **full** tensor or a reader: one of the two places of $t$, or any of the exchange terms, wrong | A test of that function with elements on both sides of the diagonal. The stored matrix [does not have](#visible-d) $t_{rs}^{pq}$, $n_p\delta_{ps}D_{qr}$ and $n_pn_q\delta_{ps}\delta_{qr}$: leaving out these terms of the filling is no fault of the matrix |
| Product of two $D$ or of two singles added | Fixture, every element. A trace can miss it: a product of elements between the spaces need not contribute |
| A part $a_{pr}b_{qs}$ with antisymmetric $a$, $b$ added to the $\alpha\beta$ block, [`MPG-EQ-111`](../derivations/mp2/mp2-density-matrices.md#mpg-eq-111) | Fixture alone. Energies, traces and the operators above do **not** see it; the test shows this too |
| $D\cdot f$ left out of `energy_one` or a sign that makes a defect negative; comparison without the magnitude; NaN taken as passed | Checks of a matrix |
| Bare amplitudes for $\alpha\alpha$ of a closed shell; spin-summed $D$ in place of half of it | Fixture; `energy_two` |
| Block with $k_{\sigma}>N_{\sigma}$ left zero | Fixture with one beta electron; `partial_trace` |
| Frozen orbitals left out of $n$ | Fixture; `energy_two`; `partial_trace`; `occupations` |
| $U^{\sigma}$ and its transpose exchanged; one index of $t$ not turned; $t$ turned within the active block only; all turns of one spin block left out | Fixture of ROHF; `energy_two` |
| Two turns of $\beta\beta$ or of $\alpha\alpha$ left out, both occupied or both virtual | [Turns by hand](#turns-by-hand) |
| Unrelaxed matrix written as relaxed; update applied twice, or with $D$ in place of $D-D^{(0)}$ | Fixture; `energy_two` at a residual; two-electron operator |
| Relaxed energy compared with $E_{\mathrm{raw}}$ | Determinant with a planted residual, which must pass |
| Right side of [`RDM-EQ-007`](../formulation/rdm/rdm.md#rdm-eq-007) used | Every correlated case fails |
| Occupations of the sum from matrices in orbitals of different spins | Fixture with UHF |
| Occupations from $\gamma S$ over all functions, all $K$ returned | Fixture with a dropped mode: the number of the values |
| The same, cut to the first $K_{\mathrm r}$ | Fixture with a dropped mode and a negative occupation: the values, for each spin and for the sum |
| Densities written in the semicanonical frame | Files against each other |
| $\Omega$ carried to AOs with $C$ in place of $C^{\sigma}$; its correlation part written alone | Fixture of part B2; equal bits with the library |
| File published before the last check, or in the function that adds the results; staged file left after a failure | Publication tests |
| Correction left out of `corrected_energy`, or added to `mp2.total` | Fixture; bit comparison with `mahoqc-mp2` |
| Requested threshold used where it is looser than the default | Loose input |
| Second packed object; energy check with $t$ still alive; phase left out of the plan | Counting allocator |

<a id="visible-d"></a>
*What the fixture sees.* Each change is made in the equations with the inputs of the fixture and divided by the budget, $\sigma=0$; no production code was run. The budgets are those of **computed** matrices. "Models" counts those above one of the 46 models with scales; where fewer can show a change, their number is given.

| Change | binary32: models, largest ratio | binary64: models, smallest and largest ratio |
| --- | --- | --- |
| $t_{pq}^{rs}$ left out; $2t_{pq}^{rs}$ | 41, 4.0e3 | 41, 4.9e10 to 2.1e12 |
| Sign of $D_{ps}n_q\delta_{qr}$ | 39, 3.3e3 | 43, 8.6e7 to 1.8e12 |
| $t_{rs}^{pq}$ left out; sign of $n_p\delta_{ps}D_{qr}$ | none | none |
| Exchange terms in $\alpha\beta$ | 46, exact zero missed | 46 |
| Product of two $D$ | 43, exact zero missed | 43 |
| Product of two singles (24 ROHF) | 17, 600 | 17, 2.0e9 to 3.2e11 |
| $a_{pr}b_{qs}$ of the size $10^{-4}$ added | 46, exact zero missed | 46 |
| This part of the matrix left out | 34, exact zero missed | 34 |
| Bare $t$ for $\alpha\alpha$ (8 RHF) | 6, 560 | 6, 1.7e10 to 3.0e11 |
| Spin-summed $D$ (8 RHF) | 7, 1.2e3 | 7, 1.3e11 to 6.6e11 |
| Block with $k_{\sigma}>N_{\sigma}$ zero (19 with less than two electrons of a spin) | 11, 1.8e3 | 11, 2.4e10 to 9.6e11 |
| Frozen orbitals left out of $n$ (29) | 29, 8.4e6 | 29, 5.9e12 to 4.5e15 |
| $U$ and $U^{T}$ exchanged (24 ROHF) | 20, 2.7e3 | 22, 8.4e7 to 1.4e12 |
| First or last index of $t$ not turned (24) | 20 and 21, 1.7e3 | 20 and 21, 1.5e10 to 9.1e11 |
| $t$ turned within the active block (16) | 11, 1.1e3 | 11, 1.3e11 to 5.8e11 |
| $t$ not turned at all: $\alpha\beta$ (17), $\alpha\alpha$ (11), $\beta\beta$ (4) | 17, 10, 1; 2.0e3 | 17, 11, 1; 4.4e8 to 1.1e12 |
| Unrelaxed for relaxed; update applied twice | 32, 540 | 43, 2.0e7 to 2.9e11 |
| Update with $D$ | 43, 1.8e3 | 43, 2.3e10 to 9.6e11 |
| Semicanonical frame (24 ROHF) | 21, 2.0e3 | 23, 5.1e7 to 1.1e12 |
| Occupations of the sum in orbitals of different spins (14 UHF) | 9, 440 | 10, 1.0e6 to 2.3e11 |
| Occupations from $\gamma_{\mathrm{AO}}$ without $S$ | 45, 4.8e4 | 45, 1.4e10 to 2.6e13 |
| All $K$ eigenvalues of $\gamma_{\mathrm{AO}}S$ returned (10 with a dropped mode) | 10, the number | 10, the number |
| The first $K_{\mathrm r}$ of them, sum over the spins (10) | none, 0.03 | 4, 9.5e3 to 1.6e7 |
| The same, alpha (8 UHF and ROHF) | 1, 1.9 | 4, 1.6e5 to 1.0e9 |
| The same, beta (8) | 1, 1.8 | 5, 1.4e5 to 9.8e8 |

- Three terms of [`MPG-EQ-016`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-016) occur in **no** stored element: $n_pn_q\delta_{ps}\delta_{qr}$, $n_p\delta_{ps}D_{qr}$ and the reverse excitation $t_{rs}^{pq}$, and with the second its change in the update. For equal spins $p<q$, $r<s$ and $p=s$ put the annihilation pair before the creation pair; in $t_{rs}^{pq}$ the orbital $q$ is virtual and $s$ occupied in the same spin, which does the same in every block. The verifier tests this for all populations up to six orbitals. No test of a stored matrix can find a fault in these terms; in a full tensor all of them occur.
- The additional zeros of $\gamma_{\mathrm{AO}}S$ stand in the wrong place only if an occupation is negative. The sum has one in the relaxed pair of `scf-uhf-dropped`, `rohf-dropped`, `rohf-two-dropped` and `rohf-dropped-residual`; alpha in the same four; beta also in `uhf-dropped`. Of the unrelaxed pairs only `rohf-dropped-residual` has negative ones, in both spins, and they alone are seen in binary32. In the other models the **number** of the values shows the fault.
- Bare $t$ is not seen by `rhf-dropped`, which has one active occupied orbital, nor by `rhf-all-frozen`.
- That $\beta\beta$ is not turned at all is seen by `rohf-two-dropped` alone, in binary32 by 114 budgets. That its two occupied turns are missing is seen by **no** model. That the two virtual turns of $\alpha\alpha$ are missing is seen by `scf-rohf-dropped` alone, in binary32 by 1.7 budgets. [Turns by hand](#turns-by-hand) covers all of these.

<a id="needed-d"></a>
Models that must not be left out: `rohf-three-open`, `uhf-beta-frozen` and the packed `uhf-dropped`, each alone with its case among its reference; the six RHF models with more than one active occupied orbital; the five named with a negative occupation; `rohf-two-dropped`, `scf-rohf-dropped` for the turns; `rohf-closed` and `rohf-closed-residual`, the only ROHF models with a frozen beta orbital and two active beta holes; for ROHF with singles alone `rohf-singles-only` (alpha) and `rohf-no-virtual-residual` (beta); `singular` and the ten with two targets.

| Item before the code of part D | State |
| --- | --- |
| Notation, references | [Symbols](../formulation/notation.md#m10-density-matrix-notation), [bibliography](../references/bibliography.md#m10-gradient-references) |
| Notes, derivation, formulation, IDs | [Notes](../notes/mp2/m10-mp2-gradients-notes.md#density-matrix-comparison), [derivation](../derivations/mp2/mp2-density-matrices.md), [formulation](../formulation/mp2/mp2-density-matrices.md), [registry](../provenance/equation-id-registry.tsv) |
| Assumptions | [MPG-AS-001](../derivations/mp2/mp2-densities.md#mpg-as-001), [RSP-AS-001 to 007](../derivations/gradients/rohf-response.md#assumptions) |
| Verification strategy, independent oracle | This part; the [verifier](#oracle-d) with its fixture exists since 2026-12-28, [reviewed and judged](#oracle-d-review) by AI agents. CTest `mp2-density-matrices-reference` |
| Manual | [Contents fixed](../design/mp2-gradients.md#mp2-gradient-manual); the page is written with the code |
| Review of the documents | By an AI agent, 2026-12-27; findings judged and entered by another. No human review |
| Acceptance by the owner | 2026-12-30 |

Part D is accepted when every row is met or its failure is explained and decided, the calibrations are recorded, the page of the manual is complete, all other programs are unchanged and the outside comparisons have been run. Regression cases and samples are in [part F](#part-f).

<a id="part-d-results"></a>
### Part D, step 1: results (2026-12-29)

The [density matrices](../design/mp2-gradients.md#density-matrices) of orders one and two for RHF, UHF and ROHF, their checks and their memory plan are implemented in the library, and the [common function](../design/mp2-gradients.md#mp2-gradient-run) hands over what they need. Written by an AI agent, [reviewed by a second and corrected after a judgement by a third](#part-d-review) on the same day; accepted by the owner on 2026-12-30. The numbers below are those after the corrections. Every budget that this step compares is met in every type, and no budget, factor or tolerance of the plan was changed. The host is an AMD processor, shared with other work.

*Left open for [step 2](#part-d-step-2):* the program `mahoqc-mp2-gradient` with its keys, output, files, echo and replay, publication, order of its errors and manual page; the energy function that takes an existing reference, and with it the traces and sums of the limits, which order two forms a second time from the matrices that order one has checked; the row of the budgets on files; `mahoqc-integrals` as a reader; the [comparisons with other programs](#rohf-forces-external); the warnings of a response as members of an output.

**What did not change.** All programs that link `scf`, 290 runs over every input of `regressions/` and `samples/` as in [part B](#part-b-results): no difference in the JSON text, 700 binary files, other files, exit status and standard error. Left out are revision, version, start and wall time. 49 runs end with the error that the case expects.
Library of the commit before against the new one, GCC Release, five types, kernels Haswell, Zen, Sandybridge, Nehalem and Prescott: 350 calls of `mp2_gradient_run` for water, OH, NH2 and H4 with a dropped mode, with and without a core, and two with symmetry. All digits of energies, $D^{(0)}$, $\Theta$, singles, the measured values, both forms of the kept amplitudes, $D$, $\Omega$, the ten terms, the total and the warnings are equal. The sums that the densities phase [returns now](../design/mp2-gradients.md#densities) change nothing else.

<a id="part-d-shares"></a>
**Budgets.** Largest share of the budget in each type, over the five kernels and, in the binary types, both compilers; 1 would be the limit.

| Comparison | binary32 | binary64 | binary128 | 256 bits | 512 bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Order one, given matrices | 1.4e-2 | 1.2e-1 | 1.2e-2 | 1.2e-1 | 5.0e-1 |
| Order two, given matrices | 1.0e-1 | 6.2e-2 | 6.2e-2 | 1.0e-1 | 6.2e-2 |
| Order one, computed matrices | 8.1e-3 | 1.8e-3 | 2.1e-3 | 1.8e-3 | 1.6e-3 |
| Order two, computed matrices | 9.9e-3 | 2.0e-2 | 2.0e-2 | 3.7e-2 | 3.7e-2 |
| $\gamma$ over functions, equal levels | 1.8e-3 | 1.3e-3 | 1.2e-3 | 1.9e-3 | 1.3e-3 |
| Partial and whole traces, given and computed | 8.1e-3 | 6.0e-3 | 6.0e-3 | 5.8e-3 | 4.7e-3 |
| Update against direct filling, fixture and molecules | 3.1e-2 | 3.1e-2 | 3.1e-2 | 2.9e-2 | 3.1e-2 |
| Single elements at every place against the stored ones | 1.9e-2 | 2.4e-2 | 2.8e-2 | 1.5e-2 | 3.1e-2 |
| Energies against the exact $E_{\mathrm{raw}}$ and $E_{\mathrm{rc}}$ | 2.8e-3 | 3.4e-3 | 2.8e-3 | 3.4e-3 | 2.8e-3 |
| Occupations against the verifier | 7.9e-3 | 7.8e-3 | 5.3e-3 | 3.9e-3 | 3.9e-3 |
| Equal levels turned | 8.9e-4 | 4.7e-4 | 2.1e-3 | 1.8e-3 | 1.2e-3 |
| One closed shell in two forms | 4.4e-4 | 4.5e-4 | 4.5e-4 | 5.5e-4 | 4.3e-4 |
| Singular response: matrices | 0 | 6.2e-2 | 0 | 0 | 6.2e-2 |
| The same: energies and whole traces | 2.0e-3 | 4.1e-3 | 0 | 5.4e-4 | 4.1e-3 |
| The same: gradient, and differences of forces | 2.3e-3 | 3.1e-3 | 1.3e-3 | 2.2e-3 | 2.0e-3 |
| `trace`, fixture and molecules | 2.3e-3 | 2.7e-3 | 1.5e-3 | 1.5e-3 | 2.3e-3 |
| `theta_trace` | 8.7e-3 | 1.2e-2 | 7.9e-3 | 7.3e-3 | 4.1e-3 |
| `energy_one` | 7.6e-3 | 1.3e-2 | 7.2e-3 | 5.7e-3 | 2.9e-3 |
| `occupations` | 1.6e-2 | 1.7e-2 | 1.3e-2 | 1.1e-2 | 1.0e-2 |
| `partial_trace` | 1.9e-3 | 1.7e-3 | 1.3e-3 | 1.2e-3 | 1.3e-3 |
| `energy_two` | 4.2e-3 | 3.4e-3 | 2.8e-3 | 4.7e-3 | 2.8e-3 |
| `species`, within; symmetry on | 4.3e-6 | 4.2e-6 | 2.1e-6 | 2.7e-6 | 2.0e-6 |
| `species`, between; ROHF, symmetry on | 4.6e-4 | 4.5e-4 | 3.2e-4 | 1.6e-4 | 1.7e-4 |
| Turns by hand | 0 | 0 | 0 | 0 | 0 |

- *Fixture.* All 48 models in every type: 103,262 numbers compared for each type, 68,562 of them with a budget of zero, where both sides are the same number. For [given matrices](#given-d) the test forms the scales itself; the five numbers of the plan are reproduced. $D$ of ROHF between the spaces is formed exactly with GMP and rounded once, so that no type is left out where MPFR is enabled. Without MPFR pairs of binary64 serve for binary32, and this one row, relaxed matrices of ROHF from given numbers, is left out for binary64; the test prints it.
- *Two targets.* In binary128 and wider the ten determinants with a residual have $E_{\mathrm{rc}}$ and $E_{\mathrm{raw}}$ more than $10^3$ budgets apart, and each matrix gives its own.
- *Every place.* The private function for a single element is compared with the stored matrix at **all** places $p,q,r,s$ of the four pairs of spins, those included that [no stored element has](#visible-d): exchange inside the pairs and of both pairs. So is the reader of the packed blocks. This finds a fault in the three terms that no stored matrix shows.
- *Equal levels.* `rohf-degenerate` and `scf-rohf-degenerate` with the semicanonical orbitals of each level turned: the same matrices over the common orbitals.
- *One closed shell in two forms.* RHF against UHF element by element. For a closed shell as ROHF the common orbitals of the fixture are turned inside the spaces, and all four indices are carried over.
- *Unseen part.* $a_{pr}b_{qs}$ added to $\alpha\beta$ passes all checks of the run, as [`MPG-EQ-111`](../derivations/mp2/mp2-density-matrices.md#mpg-eq-111) says; the fixture finds it.
- *Turns by hand.* The six numbers of the [plan](#turns-by-hand) and the order $i,j,a,b$, bit for bit.
- *Small elements.* $D^{(0)}$, $D$ and $t$ times $2^{-200}$ (binary32: $2^{-40}$): every element without the part of the determinant keeps its bits, smaller by the factor.

**The packed files.** The writer of the library, given the numbers of `uhf-dropped`, writes the four files of the verifier byte for byte, binary64 and 256 bits, orders one and two; shape, packing, unit and checksum of the descriptions are equal.

<a id="part-d-operators"></a>
**Derivatives with respect to operators**, 512 bits, thresholds and formula of the [plan](#budgets-d), shells of one primitive written into the test, $E_{\mathrm{raw}}$ alone. Hartree.

| | Derivative | Error | Limit | Unrelaxed matrix off by |
| --- | ---: | ---: | ---: | ---: |
| Water, RHF, one frozen orbital, one-electron | -5.750e-01 | 1.1e-48 | 3.2e-47 | -3.1e-03, 9.6e+43 limits |
| NH2, UHF, one frozen, one-electron | -7.469e-02 | 2.1e-48 | 6.3e-47 | -3.4e-03, 5.4e+43 limits |
| NH2, ROHF, one frozen, one-electron | -7.388e-02 | 2.2e-48 | 6.7e-47 | -2.8e-03, 4.2e+43 limits |
| H4$^+$, UHF, a dropped mode, one-electron | 1.659e+00 | 1.0e-44 | 3.1e-43 | 1.1e-02, 3.6e+40 limits |
| H4$^+$, ROHF, one frozen, a dropped mode, one-electron | 1.672e+00 | 1.2e-44 | 3.5e-43 | -1.6e-04, 4.5e+38 limits |
| Water, RHF, one frozen orbital, two-electron | -1.762e+00 | 2.2e-47 | 6.6e-46 | 1.0e-02, 1.6e+43 limits |
| NH2, UHF, one frozen, two-electron | -1.390e+00 | 6.1e-48 | 1.8e-46 | 1.6e-03, 9.0e+42 limits |
| NH2, ROHF, one frozen, two-electron | -1.394e+00 | 6.2e-48 | 1.9e-46 | 8.3e-05, 4.4e+41 limits |
| H4$^+$, UHF, a dropped mode, two-electron | -6.124e-02 | 8.5e-43 | 2.5e-41 | 2.7e-03, 1.1e+38 limits |
| H4$^+$, ROHF, one frozen, a dropped mode, two-electron | -6.874e-04 | 3.4e-43 | 1.0e-41 | -2.9e-04, 2.9e+37 limits |

- Every error is a thirtieth of its limit, as a leading error in $\eta^4$ asks for. The unrelaxed matrices miss each target by at least $10^{37}$ limits.
- Largest noise from the residuals $8.5\cdot10^{-116}$, from rounding $1.2\cdot10^{-137}$, limit $10^{-100}$. The retained space is that of the center, since the overlap does not change; the frozen columns are the same at all points, and the square of the largest sine between the occupied spaces is at most $2.5\cdot10^{-22}$.
- *States.* NH2 is $^2B_1$ at the center in both forms. For UHF the default start ends in $^2A_1$ with these shells, so that every point starts as in [part C](#part-c-states), with its own orbitals exchanged. The operator has no symmetry, so that a displaced point has no exact state.
- With one frozen orbital the correlation of H4$^+$ as ROHF consists of singles alone.

**A singular response**, the model [`singular`](#oracle-d). For both solutions of the file the matrices, the energies, the whole traces and the gradient agree with it. The matrices of the two differ by more than 100 budgets, elements of the partial traces by more than $10^{-3}$. The gradient is the same along the axis and across it where $\mathbf l^{T}\mathbf g_x=0$, and differs by $2m\,\mathbf l^{T}\mathbf g_x$ in the direction $x$.
The library solves the equation in one step, without an observation: its solution has no part along the null vector, and energy, whole trace and gradient follow the same rule. No warning is a statement here either.

<a id="part-d-checks"></a>
**Checks of a matrix.** For one model of each reference, both matrices and every record: a planted defect of both signs of four limits is refused with its names and numbers, a quarter of the limit passes, and the value is the size of the defect. A NaN and both infinities in each operand are refused: $D$, $C$, $f$, levels, $S$, $T$, $V$, an integral, $E_{\mathrm{nuc}}$, every energy, the elements of $\Theta$, the sums over the amplitudes, an element of $\Gamma$, an eigenvalue; also an infinite limit and a failed eigensolver.
The rule itself: equality passes, the next number does not, zero passes a limit of zero and the smallest number does not, a negative limit never. For every record of these runs a value equal to its limit passes, and the next number and an infinite limit do not. Where a check tests its operands apart, the test sees that it does, whatever the value is.
$\Theta$ is changed itself, after its traces were measured, and `theta_trace` finds it. Without any gap all limits of order one are zero and all values too. For singles alone `between` runs for the spin that has them.
**Every limit** is compared with the formula of the design, written with sums of the test, for four models, with a condition number of the overlap below and above $64K$ and with a Fock matrix that is not diagonal inside the spaces, with both signs on the diagonal and beside it: a limit that is too wide would be seen by nothing else.

**Refused arguments.** Stored values fewer or more than the extents ask for, each extent one less or more, with and without the values for it, extents whose product is right by two signs or that leave the range, blocks too few or too many, another form, another spin form, $D^{(0)}$ and $\Theta$ of another number or shape: `internal_error` for all three references in every type, and for ROHF also a reference without orbitals; the doubles are then the same as before, bit for bit. For the common function also an empty `use` and a run without the amplitudes; after nine refusals the same run gives both matrices. The [design](../design/mp2-gradients.md#density-trust) lists what is tested and what is trusted.
**Flags.** Constructor, orders one and two and the checks leave the overflow flag of the processor and that of MPFR alone, the whole run of the common function in the binary types too. With MPFR the eigensolver of MPLAPACK sets it, for any matrix of two rows.
**Order of the sums.** For orbitals that are the functions, energy, `trace` and `energy_one` have the bits of the sums in the order of the [design](../design/mp2-gradients.md#density-checks), 16 sets of numbers in each type; one long sum has other bits. The turned $D$ has the triangle that the design names.

**Memory.** The plan by hand and beyond the range. The allocator that counts measures the turn, the filling, the checks, the update and the checks again for eleven shapes in every type: the arrays of the [design](../design/mp2-gradients.md#density-memory) and, besides, the partial traces, one fiber and less than 2 KiB and 32 numbers. The amplitudes are released before the first check. For molecules the least number of bytes of the whole plan is accepted, one byte less and the whole number of MiB below it are refused, order two being the largest phase for all three references. Two limits give the same bits of both matrices and of everything of part C, whether the amplitudes are kept for order two or not.

<a id="part-d-calibration"></a>
**Calibration (1)**, as far as the library allows, with [`measure_mp2_gradient`](../../apps/common/tests/measure_mp2_gradient.cpp), mode `matrices`: the 26 rows of the [energy differences](#energy-differences-c) and of the additional states without symmetry, and water, ammonia, methane, O2 (UHF and ROHF) with their point group in STO-3G and 6-31G, two cores each; 46 runs in each of binary32, binary64, binary128 and 512 bits. No run was refused. Largest value divided by its limit:

| Check | binary32 | binary64 | binary128 | 512 bits |
| --- | ---: | ---: | ---: | ---: |
| `species`, within | 1.3e-6 | 1.1e-6 | 2.1e-6 | 1.0e-6 |
| `species`, between | 2.2e-4 | 2.3e-4 | 3.2e-4 | 1.8e-4 |
| `trace` | 1.2e-3 | 1.5e-3 | 2.0e-3 | 1.0e-3 |
| `theta_trace` | 2.5e-2 | 9.4e-3 | 9.3e-3 | 4.1e-3 |
| `energy_one` | 1.8e-2 | 9.7e-3 | 8.2e-3 | 2.8e-3 |
| `occupations` | 1.0e-2 | 1.0e-2 | 1.3e-2 | 9.6e-3 |
| `partial_trace` | 1.5e-3 | 1.6e-3 | 1.3e-3 | 1.4e-3 |
| `energy_two` | 4.2e-3 | 7.0e-3 | 2.5e-3 | 2.3e-3 |

<a id="part-d-blind"></a>
**What the checks do not see.** The largest ratio of any check of order two that a planted fault gives, the smallest over the runs. A run counts as blind if no record fails; ratios are taken for positive limits alone, and there was no other among them:

| Fault | Runs | binary32 | binary64 | Blind runs, binary32; binary64 |
| --- | ---: | ---: | ---: | --- |
| Amplitudes left out, or doubled | 46 | 4.2e-3 | 1.4e-3 | 37; 1 |
| Unrelaxed for relaxed, or update twice | 46 | 4.9e-2 | 3.2e8 | 2; 0 |
| $D$ of both spins for RHF | 19 | 33 | 1.8e10 | 0; 0 |
| Amplitudes not turned, ROHF | 15 | 3.8e-3 | 1.4e-3 | 15; 1 |
| $D$ not turned, ROHF | 15 | 2.5 | 8.9e7 | 0; 0 |

- The run without a signal in binary64 is H4$^+$ with a frozen orbital, which has no doubles: there is nothing to leave out.
- In binary32 the limits of the energies are wider than most faults of the amplitudes, as the [design](../design/mp2-gradients.md#density-checks) says; the fixture finds them there. All amplitudes can be missing, and every check of order two passes in 37 of 46 runs. The faults are planted in $\Gamma$ with the same $D$: this says nothing about the MP2 energy, which has its own tests. The [manual page](../design/mp2-gradients.md#mp2-gradient-manual) of step 2 has to say it with this example.
- The limits of `species` are far from what occurs. Nothing is made smaller now: that is a decision for later, and the owner's if a correct run exceeds a limit.

*(2)* Largest elements between inequivalent species in the runs with a point group, all for O2 as ROHF: of $D$ 1.3e-6, 7.3e-15, 6.5e-32 and 7.0e-152, of $\Omega$ 2.9e-5, 5.9e-14, 4.5e-31 and 4.8e-151 hartree in the four types. *(3)* Occupations in binary64: the largest of the sum over the spins is 2 in the unrelaxed and 2.0000475 in the relaxed matrices (H4), the smallest of one spin $-2.7\cdot10^{-8}$ in a relaxed one (H4$^+$, UHF). *(4)* Order two takes 0.3 to 1.7 % of the time of a run for molecules with published basis sets, at most 10 ms (O2, 18 functions).

<a id="part-d-tests"></a>
**Tests.** All are new unless said otherwise.

| CTest | Content |
| --- | --- |
| [`mp2-density-matrices-fixture-*`](../../modules/posthf/tests/test_density_matrices.cpp), in parts | Fixture: given and computed matrices, traces, energies, occupations, checks, update, every place, equal levels, two forms, the scales of the plan |
| `mp2-density-matrices-checks-*` (until part F `-limits-*`, `-scales-*`), `-planted-*` | Turns by hand; rule of the comparison; planted defects; every limit; empty cases; the unseen part and the rule of a state; small elements; elements with one term alone, bit for bit; order of the sums; refused arguments; flags; shapes; the plan |
| The same `-checks-*` (until part F `-files-*`, `-singular-*`) | Packed files, in a directory of its own for each run; singular response |
| `mp2-density-memory` (extended) | Order two with the counting allocator |
| [`mp2-density-operator-*`](../../apps/common/tests/test_mp2_density_operators.cpp) | Derivatives; the two of NH2 with UHF have the label `long` and run in the weekly job `long-mpfr` |
| [`mp2-gradient-molecules-*`, `-symmetry-*`, `-limits-*`](../../apps/common/tests/test_mp2_gradient.cpp) (extended) | Run with order two against the run without; records and occupations; plan and limits; checks that stop a run before the response, before the contraction and before a matrix is handed on; refusals of order two that leave the run as it was |

*Runs* after the last change of code and tests, by name, all tests of `posthf`, `rdm`, `response_gradient`, `scf_gradient` and the common function, those of `cc` and `ci` that use the changed libraries, module boundaries and the scalar rules: GCC Debug with sanitizers 160 and with all types 352, Clang Release 160, GCC Release with all types 352. All pass, without a warning of the compilers. One test of the common function changed once more after that; all tests with its program were run again in the four builds. No whole suite and no `regression:*` was run.
Under five kernels, both Release builds, the test programs of this step pass in 200 runs. With sanitizers and all types, one test at a time, the longest new one takes 20 s (`mp2-density-matrices-planted-512-1`) and `mp2-density-operator-*-nh2-rohf` 28 s beside three others; of those that became longer `mp2-gradient-limits-512` takes 27 s and `mp2-gradient-molecules-rohf-512` 26 s. The two long ones take 73 s each. The host is shared, so that these are no benchmarks.

<a id="part-d-mutations"></a>
**Mutations.** 196 faults, one at a time in scratch copies, every type run apart: the 129 of the author, 24 of the reviewer and 43 in the lines of the [corrections](#part-d-review). 184 are linked to the libraries and tests of the GCC Release build; the 12 that read by an invalid number run with sanitizers alone, in binary32 and binary64. All are found after the corrections; before them 127 of the 129 were.

| Group | Faults | Found by |
| --- | ---: | --- |
| Plan, the [table](#mutations-d) as far as it concerns the library, taken apart | 50 | Fixture in binary32 already, for all that concern the matrices but the two occupied turns of $\beta\beta$, which the turns by hand find; the three terms without a stored element by the comparison of every place; the rule of the comparison and the magnitude by the planted defects; the plan, a second packed object and living amplitudes by the common function and the counting allocator |
| Own: filling, frame, blocks, occupations; small elements left out; relative errors of $10^{-6}$ in $t$ and $10^{-13}$ in $D$ | 15 | Fixture, `limits` |
| Own: values and limits of the checks, their operands, scales and records | 40 | `scales`, `planted` |
| Own: sums of the densities phase | 9 | `scales`, `limits` |
| Own: plan, memory, common function | 15 | Memory, common function |
| Reviewer: matrices, values, limits, names | 24 | Fixture, `limits`, `scales`, `planted` |
| Corrections: what is tested before it is taken, order of the sums, $\Theta$, flags, signs, each operand, order two of the common function | 31 | `limits`, `planted`, `scales`, common function |
| The same, reading by an invalid number | 12 | `limits` and common function with sanitizers |

- *Not found at first:* the other triangle of $(UD)U^{T}$, equal in exact arithmetic, now found by its bits; the separate test of the operands of `trace`, without which a NaN or an infinity reaches the value in every case tried, now found because the test looks at the operands themselves; and, of the reviewer, the sign of $f-\epsilon$ in the limit of `energy_one`.
- *Types.* A relative error of $10^{-6}$ in $t$ is eight units of the last place in binary32 and one of $10^{-7}$ is one unit. Both are inside the budgets of the fixture there; the elements with one term alone, compared bit for bit, find them. $10^{-13}$ of an element of $D$ and $10^{-14}$ of an amplitude of equal spins are lost when they are added in binary32 and change no number; from binary64 on they are found.
- *First round.* Five faults had passed, and a test was added or changed for each: the order of the turns, the limit without the levels, an empty list of occupations, the check of $D$ left out of the common function, the occupations of $D^{(0)}$ taken twice; in the second round the check of $D^{(0)}$ after the response.
- *Not planted here:* publication, files, a requested threshold and $\Omega$ over functions, which belong to the program or to part B2.

*Not shown by this step:* what it left open above; molecules with more than 25 functions; equal bits on another computer.

<a id="part-d-review"></a>
**Review and corrections** (2026-12-29). Reviewer Pi, GPT 6.3 Astra, in two sessions; judge, who also made the corrections, Pi, Claude Opus 5.6, the model of the implementer, in another session. No human review, and no further review after the corrections. The reviewer derived the equations before reading the code and calculated `rohf-residual` in fractions from the data over functions with a program of its own: all 930 numbers of both pairs agree with the library within $1.3\cdot10^{-16}$. It found no wrong equation and no budget to be widened, and rejected the step for the first row. The first, second, third, fifth and the row on files were reproduced before anything changed.

| Finding | Correction |
| --- | --- |
| `rotate_amplitudes` trusted the extents and the number of stored values of the doubles: a block with fewer values was read and written beyond its end, and what was refused later had been taken already | Everything is compared with the [reference](../design/mp2-gradients.md#density-trust) before anything is taken. The search for the same fault found it in order two of the common function, which now tests all parts of a run first, and an index before its test in the comparison of two overlap reductions without eigenvalues. The pair density of part C, the response and the contraction test first already |
| The constructor of the matrices calculated an infinity in every run and so set the flag of an overflow | Calculated only where a limit does not exist |
| A changed $\Theta$ and a wrong spin form passed the checks of order one; a reference without orbitals ended in an index error | `theta_trace` takes the trace of the matrix that is handed over; form and shapes are tested; what is trusted is [written down](../design/mp2-gradients.md#density-trust) |
| The energy of order two closed its sums over $p$ alone, so that up to $K_{\mathrm r}^2$ terms followed each other, against the design | Order of the [design](../design/mp2-gradients.md#density-checks), the sums of `trace` and `energy_one` likewise. No limit changed. Below: the ratios before and after |
| No test saw the sign of $f-\epsilon$ in the limit of `energy_one` | Both signs in the test of the limits |
| Statements on binary32, on the types of the frames, on the place of a refusal and on limits of zero were too strong | Replaced by what was measured. Elements with one term alone are compared bit for bit, so that relative errors of $10^{-6}$ and $10^{-7}$ in $t$ are now found in binary32 too |
| The calibration divided by every limit and counted by the ratio | Failed records are counted by the rule of the checks. No number of blind runs changed, and there is no limit of zero among these records |
| Two tests of the packed files used and removed one directory; side by side 12 of 120 runs failed | A new directory for each run: 300 runs in 150 pairs without a failure. No other two tests of parts A to D write files |
| Remarks: comparison of every record at its limit; operands tested apart; the triangle of the turned $D$; a test program of 2,020 lines | Tests added; the program is split into three files without a changed check |

Ratios of `energy_two` over the 46 runs of the [calibration](#part-d-calibration), both matrices, before and after the change of the order:

| | binary32 | binary64 | binary128 | 512 bits |
| --- | ---: | ---: | ---: | ---: |
| Largest, before | 4.0e-3 | 7.0e-3 | 2.9e-3 | 2.6e-3 |
| Largest, after | 4.2e-3 | 7.0e-3 | 2.5e-3 | 2.3e-3 |
| Median, before | 8.8e-5 | 1.0e-4 | 8.8e-5 | 1.4e-4 |
| Median, after | 5.2e-5 | 8.4e-5 | 7.8e-5 | 8.8e-5 |

In binary32 the ratio became smaller in 48 of 92 cases and larger in 32. The largest one belongs to H4$^+$ as ROHF with a frozen orbital in both cases.

<a id="part-d-step-2"></a>
### Part D, step 2: results (2026-12-29)

The program [`mahoqc-mp2-gradient`](../design/mp2-gradients.md#mp2-gradient-program) with its keys, output, files, publication, echo and replay, order of errors and [manual page](../manual/mahoqc-mp2-gradient.md), and the energy of `posthf` for a reference that exists. Written by an AI agent, [reviewed and corrected](#part-d-step-2-review) after a judgement by AI agents the same day; accepted by the owner on 2026-12-30. The review found a fault of part C, the [weights of the amplitudes in nearly dependent bases](#part-d-near-dependence), which is corrected here. No budget, limit, gate, factor or tolerance is wider than before, but for the gate of the covariance by the owner decision below. The host is an AMD processor, shared with other work.

**Owner decisions, 2026-12-29,** on the two questions of this step: the [gate of the covariance](#part-d-covariance) of the total contains $5s_z$ per bohr, and [no warning](#part-d-diagnosis) is given with symmetry off. They concern these points only. The comparisons with other programs are [step 3](#part-d-step-3), made after this step; the gradients are [accepted](#part-d-acceptance) since. The owner accepted the density matrices on 2026-12-30. Regression cases and samples are in [part F](#part-f).

<a id="part-d-step-2-unchanged"></a>
**What did not change.** The eight programs that link `scf`, commit before against now, GCC Release: 290 runs over every input of `regressions/` and `samples/` as in [step 1](#part-d-results), 49 of them with the expected error, no difference in the JSON text, 700 binary files, exit status and standard error. In addition 273 inputs, 253 of them refused, for all ten calculating programs: unknown keys, among them `mp2_gradient` and `mp2_response`, wrong values and types, wrong files, missing and closed directories. Error texts, places and files are equal but for the random part of temporary names.
In the tests of the energy every reference goes both ways, through `mp2` with a frozen count and with a reference that was built before: every number has the same bits, every refusal the same kind, text and place. A run of the common function builds one reference; the test counts the calls.

**Against the two older programs.** All 29 inputs of `mahoqc-mp2` in `regressions/` and `samples/`, each in binary32, binary64, binary128 and with 256 bits, `max_order` 2 and all files:

| Outcome | Runs |
| --- | ---: |
| `results.mp2` and all SCF members equal to those of `mahoqc-mp2`, as text; the five Hartree–Fock terms, their sum, the geometry and the SCF members equal to those of `mahoqc-scf-gradient`; thresholds, warnings and SCF files of `mahoqc-mp2` contained; echo and records pass the harness | 94 |
| The error of `mahoqc-mp2`, with the same text | 12 |
| Refused by a check of [order one](#part-d-near-dependence) | 7 |
| Refused by the [covariance gate](#part-d-near-dependence), a chain of six hydrogen atoms; since the [decision](#part-d-covariance-after) two, in binary128 it passes | 3 |

**Files.** A reader in Python that was written from the [format document](../design/side-car-format.md) alone, the [one of M8](../../apps/ci/tests/density_reader.py), reads the files of runs for RHF, UHF and ROHF with a frozen core in every type. From them and from the integrals that `mahoqc-integrals` gives for the printed geometry the test forms the energy [`MPG-EQ-014`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-014) of both pairs and $\gamma$ over functions. Largest share of the budget:

| Comparison | binary32 | binary64 | binary128 | 256 bits |
| --- | ---: | ---: | ---: | ---: |
| Energy from the files against $E_{\mathrm{raw}}$ and $E_{\mathrm{rc}}$ | 1.0e-3 | 5.6e-4 | 5.0e-4 | 9.6e-4 |
| $C\gamma C^{T}$ against `relaxed_ao`, total and each spin | 3.4e-3 | 2.3e-3 | 1.9e-3 | 3.9e-3 |

With two columns of the coefficients exchanged the energy is wrong by more than $10^{-3}$ hartree. The file of $\Omega$ has the bits of the matrix that the library returns. The [determinant part of `relaxed_ao`](../design/mp2-gradients.md#made-with-the-code-d) was taken from the density of the SCF at first; the comparison refused this for elements that are zero by symmetry.

<a id="part-d-step-2-tests"></a>
**Tests,** all in [`test_mp2_gradient.py`](../../apps/mp2_gradient/tests/test_mp2_gradient.py), one CTest `mp2-gradient-executable-*` for each mode. The test program [`test_faults.cpp`](../../apps/mp2_gradient/tests/test_faults.cpp) is the program with I/O calls that fail, a record above its limit, numbers that are not finite among the arguments of a phase, or planted observations and values.

| Mode | Content |
| --- | --- |
| `keys`, `keys-others` | Each key absent, at its default, wrong in type and range, unknown, repeated; the new keys refused by the eleven other programs, for ten of them with the message for any other unknown key |
| `output-rhf`, `-uhf`, `-rohf` | Order and presence of members, symmetry on and off, orders 1 and 2; equal text with the two older programs; order two changes nothing else; without symmetry the least bytes of all four phases from the formulas of the design |
| `special` | No virtual orbital, everything frozen, one nucleus, one electron, a dropped mode, axial group, subgroup |
| `types*`, `types-loose` | Four types, memory limits of 1 and 4096 MiB with equal results and files, two threads, loose and tight thresholds |
| `files*`, `names` | As above; each name alone and all together; $\Omega$ |
| `publication` | Over files of an earlier run: `write`, `close` and `rename` fail at each of the eight density files and at the first one of the driver; four failed checks, one after the first file of order two; a directory in the place of a name; a closed directory |
| `replay*`, `hostile*` | File restart, echoed input run again with its archived guess: equal results and files; German locale and wrong defaults of the wide types; outputs refused as restart files |
| `covariance-uhf`, `-rohf`, `-6-31g-uhf`, `-6-31g-rohf` | NO2 with symmetry passes at four geometries that the gate for rounding alone refuses; [below](#part-d-covariance-after) |
| `errors`, `errors-planted`, `errors-range` | Two faults at once for **every** pair of neighbouring steps of the [table](../design/mp2-gradients.md#mp2-gradient-errors): from inputs up to step 7, then with planted defects and, for the arithmetic of energy, densities and contraction (steps 8 and 12), an infinite number among their arguments, which the library refuses with its own text; standard input without a prefix |
| `response` | None, one and both observations for the three references, warnings and their order; every step limit below the needed one refused, the needed one accepted; one step for one unknown. A planted value of its own for every member that no other member repeats: all numbers of the response with threshold and resolution, the correction of the energy, the five correlation terms, the total |
| `memory-rhf`, `-rohf`, `-one` | Order two for 20 functions: 1 MiB refused before the energy with the number of bytes, 2 MiB accepted, and 1 MiB enough for `mahoqc-mp2`; order one with 1 MiB |
| `memory-energy`, `-densities`, `-contraction` | Each of the other phases as the largest one: 1 MiB refused with its name and the bytes of the formula, 2 MiB enough for all phases |
| `harness` | 343 outputs with one changed member or limit, all refused by the harness, those of the review among them |

UHF is replayed with MPFR too, `replay-mpfr-uhf` and `hostile-mpfr-uhf`. New outside the program: `mp2-gradient-dependent-*` ([below](#part-d-near-dependence)); in `mp2-pair-density-*` amplitudes with a large part that changes its sign under the exchange of the pairs, which must not change a bit, and amplitudes at both ends of the range; in `correlated-gradient-limits-*` the gate of the covariance with its term, a defect just below it and one just above. `mp2-gradient-limits-512` is divided into three parts, `mp2-gradient-molecules-rhf-512` and `-rohf-512` by their cores, and three modes of the program into two each; no check left them.

**Runs** after the last change of code and tests, by name: all tests of `posthf`, `rdm`, `io`, `response_gradient` and `scf_gradient`, those of `optimization` and `frequencies`, those of the executables that use changed code or headers, module boundaries, the tools and the rules. GCC Debug with sanitizers 236 and with all types 451, Clang Release 236, GCC Release with all types 451. All pass, without a warning of the compilers. After that five tests were divided for their time; all of the program and the common function, those of the pair density and the rules were run again, 46 and with all types 99 in the same four builds. No whole suite and no `regression:*` was run. The long tests are [those of part C](#part-c-weights).
Under the kernels Haswell, Zen, Sandybridge, Nehalem and Prescott, both Release builds, the tests of the program, of the common function, of the energy, of the pair density, of the contraction with its fixture and of the nearly dependent bases pass in 450 runs in the binary types. With sanitizers and all types, one test at a time, the longest test of the program takes 25 s (`errors-planted`), of the common function 27 s (`mp2-gradient-limits-256`); the host is shared, and in a busier hour the same tests took up to a third longer. The new weights change the time of a run by 1 % (H6 chain in cc-pVDZ, 30 functions, 1.43 to 1.44 s).

<a id="part-d-step-2-mutations"></a>
**Mutations.** 80 faults of the author, one at a time in scratch copies, linked to the libraries of the Clang Release build, binary32 and binary64; run again with the final tests. All are found. After the table those of the review and the judgement.

| Group | Faults | Found by |
| --- | ---: | --- |
| [Plan](#mutations-d), as far as it concerns the program: correction left out of `corrected_energy` or added to `mp2.total`; densities in the semicanonical frame; $\Omega$ with its correlation part alone; a file published before the last check or with the results; a temporary file left; the requested threshold used where it is looser; a phase left out of the plan | 12 | Equal text with `mahoqc-mp2`, harness, `files`, `names`, `publication`, `types`, `memory` |
| Energy with a reference that exists, limits from the records | 11 | Both ways in the tests of the energy, common function, `errors-planted` |
| Input: ranges, names, order of the tests, echo, restart sources, values not handed on | 14 | `keys`, `errors`, `replay`, `types` and others |
| Output: members, units, records, warnings, memory | 27 | `output`, `harness`, `response`, `files` |
| Files, their content, order and staging | 16 | `files`, `names`, `publication` |

At first seven were not found: diagnostics, gate or warnings of the reference in place of the total, occupations of the two matrices exchanged, the minimum of the energy in place of its plan, `species_defect` of one part or with two members exchanged. An eighth, the residual of the response in place of `condition_residual`, neither. The harness now compares scale, gate, plan and largest `species` value; the squares of the occupations are compared with the files; and the test program plants numbers that no other member shows. One more fault changed no number in any run, since `mp2_gap` and `mp2_resolution` are equal in all of them, and was replaced by another.

*Of the review,* 24: all found now, four of which no test had seen, the largest multiplier halved, the residual checks taken from the steps, the residual divided by four, the resolution tripled. The six that had been seen only as a difference between two builds, among them limits doubled, bytes of the energy halved and those of the contraction taken from the densities, are found by formulas and planted values: 20 of the 24 by a test other than `response`.
*Of the judgement,* 31: nine of the program (places, bytes, units, the order of energy, densities, memory and occupations) and 22 of the weights and the gate. All are found. One order of the pairs, for all spins, for equal spins, or in one of the two terms of a closed shell, is found by `mp2-pair-density` and by `mp2-gradient-dependent`, and **not** by the fixture, whose amplitudes are exactly symmetric; pairs with holes or particles exchanged, the sum in place of the middle and an average over opposite spins by the fixture too; a middle that overflows, loses the smallest numbers or depends on the order by the ends of the range. A constant 2 in the gate of the covariance was refused by the harness, whose constant was zero then; [now](#part-d-covariance-after) both are 5.

<a id="part-d-step-2-calibration"></a>
**Calibration (1)** as the program prints it: the runs of [step 1](#part-d-calibration) that an input can describe, that is all but the four of NH2 in $^2B_1$ without symmetry, which needs exchanged orbitals, and in their place NH2 with its point group and chosen occupations. 46 runs in each type, order two included, 512 bits as the widest. None is refused. In the 42 runs that both have, all names are equal and all limits agree with those of the library within the two digits printed there. Largest value divided by its limit:

| Check | binary32 | binary64 | binary128 | 512 bits |
| --- | ---: | ---: | ---: | ---: |
| `species`, within | 1.3e-6 | 1.1e-6 | 2.1e-6 | 1.0e-6 |
| `species`, between | 2.2e-4 | 2.3e-4 | 3.2e-4 | 1.8e-4 |
| `trace` | 1.2e-3 | 1.5e-3 | 2.0e-3 | 1.0e-3 |
| `theta_trace` | 2.5e-2 | 9.4e-3 | 9.3e-3 | 4.1e-3 |
| `energy_one` | 1.8e-2 | 9.7e-3 | 8.2e-3 | 2.9e-3 |
| `occupations` | 1.0e-2 | 1.0e-2 | 1.3e-2 | 9.6e-3 |
| `partial_trace` | 1.5e-3 | 1.6e-3 | 1.3e-3 | 1.4e-3 |
| `energy_two` | 4.2e-3 | 7.0e-3 | 2.5e-3 | 2.3e-3 |

*(3) Occupations* in binary64: sum over the spins at most 2 in the unrelaxed and 2.0000475 in the relaxed matrices (H4); one spin at most 1 and 1.000378 (O2 as ROHF, STO-3G, two frozen orbitals), at least $-8.8\cdot10^{-13}$ (Li, ROHF) and $-2.7\cdot10^{-8}$ (H4$^+$, UHF).
*(4) Time.* Water, ammonia, methane, O2 (UHF, ROHF) and NH2 in 6-31G and water in 6-31G* with 18 functions, binary64, least of seven runs of the whole program on a quiet host: 0.2 to 0.9 s, of which order two takes at most 2.3 %.

<a id="part-d-observed"></a>
**A negative curvature that is seen.** N2 at 4 bohr, RHF, 6-31G, all electrons, symmetry off, core start, binary64: `negative_curvature_observed`, 12 steps for 77 unknowns, $E_{\mathrm{HF}}=-108.181045565$ and $E_{\mathrm{raw}}=-108.465948885$ hartree. With symmetry on the same determinant gives no observation, since the right-hand side does not reach the direction. Also seen for CO at 4 bohr (RHF), N2$^+$ (UHF) and NO2 (UHF, ROHF), all in STO-3G without symmetry. As the plan says, no test asks for this.

<a id="part-d-near-dependence"></a>
**Nearly dependent bases.** The first version of the program lost up to six digits more in the gradient than in the energy. For a chain of six hydrogen atoms in cc-pVDZ, condition number of the overlap 1.1e6, the nonseparable term was wrong by $1.6\cdot10^{-6}$ hartree/bohr in binary64, and with symmetry off nothing said so. The review found the cause:

- *Cause.* $t_{ij}^{ab}$ and $t_{ji}^{ba}$ come from two orders of the four-index transformation and differ by rounding, here by $8\cdot10^{-12}$ for amplitudes of at most 0.034. The loop over canonical quartets counts one weight for both orders of the pairs ([why](../design/mp2-gradients.md#exchanged-pairs)), so that this difference did not cancel but was contracted with four coefficients of up to 157. A control over orbitals gives the size of this effect from the amplitudes alone, and it is the error that was seen: 2.6e-10 against 2.6e-10 hartree/bohr for five hydrogen atoms (RHF).
- *All references.* Equal spins of UHF and ROHF had the same fault. Opposite spins are one stored number read in both orders and have none; singles are in $D^{\sigma}$, which is exactly symmetric. For ordinary molecules in binary64 it stayed below the other errors.
- *Correction.* The weights are formed from the middle of the two amplitudes. No equation, array, plan, budget or limit changed.

Largest error of a component, hartree/bohr, against binary128; the checks and gates that refuse some of these runs were left out for this measurement alone:

| Case | Condition number | Nonseparable term, before | After | Total, before | After | Error of $E_{\mathrm{raw}}$, hartree |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| *binary64:* H6 chain, cc-pVDZ, RHF, symmetry off | 1.1e6 | 1.6e-6 | 2.9e-12 | 1.6e-6 | 3.4e-11 | 5.4e-13 |
| The same, symmetry on | 1.1e6 | 1.1e-6 | 8.2e-12 | 1.1e-6 | 4.3e-11 | 3.9e-14 |
| `mp2-rhf-h4-full` | 4.2e4 | 4.5e-8 | 1.3e-9 | 4.4e-8 | 2.5e-10 | 1.2e-11 |
| `mp2-rhf-h4-drop`, one mode dropped | 1.2e4 | 2.0e-8 | 1.5e-11 | 2.0e-8 | 1.5e-10 | 2.1e-11 |
| H6$^+$ chain, cc-pVDZ, UHF | 1.1e6 | 1.4e-8 | 1.4e-11 | 1.4e-8 | 5.4e-11 | 4.2e-13 |
| H5 chain, 1 bohr, cc-pVDZ, UHF | 1.6e5 | 1.5e-9 | 1.4e-12 | 1.5e-9 | 4.6e-12 | 4.4e-13 |
| The same, ROHF | 1.6e5 | 4.9e-10 | 1.2e-12 | 5.2e-10 | 3.5e-11 | 3.0e-14 |
| Water, STO-3G, RHF | 5.6 | 6.4e-15 | 6.4e-15 | 5.3e-14 | 5.3e-14 | 3.3e-14 |
| NH2, 6-31G, UHF; ROHF | 73 | 1.7e-13; 7.9e-13 | the same | 7.3e-12; 1.1e-11 | the same | 1.1e-14; 1.1e-13 |
| *binary32:* H3 chain, 1 bohr, cc-pVDZ, ROHF | 2.1e3 | 2.0e-4 | 2.0e-6 | 2.0e-4 | 4.2e-6 | 2.0e-6 |
| H5 chain, 1.5 bohr, cc-pVDZ, UHF | 6.5e3 | 1.1e-4 | 4.2e-6 | 1.5e-4 | 4.5e-5 | 5.8e-6 |
| The same, ROHF | 6.5e3 | 8.1e-5 | 4.8e-6 | 8.6e-5 | 1.8e-5 | 2.0e-6 |

In binary32 the first seven cases do not pass the SCF. The one-electron, separable and overlap terms of the first case have errors of 1e-9 to 4e-9, those of the solution, which cancel in the total.
*Where to make it symmetric.* With symmetric amplitudes in the energy densities and the response too, the nonseparable term is the same, and the total error over 20 cases lies between a quarter of and four times that of the last but one column, without a trend. The weights are therefore the place.

*Test with a budget.* `mp2-gradient-dependent-rhf`, `-uhf` and `-rohf`, one determinant, binary64 against a wide type, with the [budget and the control of the plan](#near-dependence-budget):

| Five hydrogen atoms, s functions | Functions, condition number | Largest error | Budget | Largest share | Effect of one order of the pairs, amplitudes as computed | With the planted part, in budgets, at least |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RHF (H5$^+$) | 10, 3.1e5 | 1.6e-11 | 3.9e-9 | 0.0046 | 3.1e-8 to 1.5e-7 | 2.0e3 |
| UHF | 10, 3.1e5 | 9.2e-12 | 1.1e-8 | 0.0011 | 1.4e-8 to 1.0e-7 | 2.7e3 |
| ROHF | 15, 4.1e4 | 2.7e-13 | 2.2e-11 | 0.017 | 2.1e-12 to 6.7e-12 | 37 |

Values over the five kernels. The rounding of the amplitudes differs from kernel to kernel, so that the effect without the planted part is no reliable control: for ROHF it lies on both sides of the budget. ROHF has the weakest case because `make_spin_reference` refuses stronger ones: the gate of the semicanonical reduction does not grow with the coefficients either. A first choice for UHF did not converge under one kernel; the cases now take 11 to 22 steps of the SCF under all.

*Refused by the checks of order one.* Three regression inputs of `mahoqc-mp2`, four hydrogen atoms 0.4 to 0.6 bohr apart with one $s$ function each, are refused by `theta_trace`. The correction above does not touch this, since these checks see no weight:

| Input | Exponent, retained, condition number | binary64: value, limit | binary128: value, limit |
| --- | --- | --- | --- |
| `mp2-rhf-h4-drop`; `-off` in binary64 alone | 0.05, 3 of 4, 1.2e4 | 1.3e-12, 9.9e-14 | 1.2e-30, 8.6e-32 |
| `mp2-rhf-h4-full` | 0.3, all 4, 4.2e4 | 1.0e-11, 6.8e-14 | 1.8e-29, 5.9e-32 |

- *What it means.* These runs **do lose digits**: their energies are wrong by 1.2e-11 and 2.1e-11 hartree in binary64, thousands of units of the last place. The refusal says so. Their gradients, if they were let through, had errors of 4.4e-8 and 2.0e-8 hartree/bohr before the correction and have 2.5e-10 and 1.5e-10 after it.
  A small value would be no proof of the opposite: in an experiment of the review with longer sums the two transformations that `energy_one` compares agree to 1e-16 hartree, while the energy is still wrong by 1.7e-11.
- *Size.* The unrelaxed `energy_one` is above its limit in the same runs, by a factor of 135 in binary64 and 285 in binary128 for `h4-full` and of 12 for `h4-drop`. An earlier text gave 18 as the largest factor; that was a series with other exponents.
- *A wider type* improves the numbers and not the ratio, because value and limit fall together; a larger cutoff of the overlap helps.
- *Decision.* The limits stay as they are, and so does the refusal. The substitute that was proposed, sums with the magnitudes of the coefficients in place of $\sum_xA_x$, is $6.1\cdot10^5$ (`h4-full`), $1.9\cdot10^5$ (`h4-drop`) and $2.6\cdot10^4$ times (H6 chain) as wide here, 3.3 times for H2 in STO-3G and 4.9 times in 6-31G, and 0.14 times for water in STO-3G. For H2 in 6-31G a planted fault of four times the present limit, which the tests find, would pass. Faults in ordinary small molecules would be hidden.

<a id="part-d-covariance"></a>
**A covariance gate below the residual of the response.** With the gate for rounding alone, NO2 in 6-31G, N at the origin, O at $(\pm2.08,0,0.88)$ bohr, symmetry on, binary64, was refused with a defect of $6.1\cdot10^{-12}$ (UHF) and $2.1\cdot10^{-12}$ hartree/bohr (ROHF) above the gate of $1.6\cdot10^{-12}$; so it was in binary128. The defect of the reference alone is 1e-13. With `mp2_response` $10^{-13}$ the defects are $1.4\cdot10^{-13}$ and $1.5\cdot10^{-13}$ and the runs pass; tighter SCF thresholds do not matter, since the orbitals are adapted to the group. So the defect is the part of the remainder $s_z\le1.5\cdot10^{-11}$ that lacks the symmetry, enlarged by the inverse of a small curvature. It is an error of the gradient, and one within the [scale of the noise](../design/mp2-gradients.md#gradient-noise), which allows $5s_z$ per bohr for the response.

*Measured for the decision,* after the correction of the weights: 250 runs of NO2 in binary64 (UHF and ROHF, five distances from 2.10 to 2.45 bohr, five angles from 110 to 160 degrees, five kernels), and besides 32 cases of 14 molecules in STO-3G, 6-31G or cc-pVDZ in each of the binary types. A term $c\,s_z$ per bohr is added to the gate:

| $c$ | NO2, refused of 250 | Largest defect/gate | Gate of water, 6-31G | Gate of NO2, UHF, first geometry | Largest gate that the default threshold allows, NO2 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0, before | 115 | 24 | 3.7e-13 | 1.6e-12 | 1.8e-12 |
| 1 | 42 | 2.7 | 3.0e-12 | 9.5e-12 | 1.6e-11 |
| 2 | 17 | 1.5 | 5.6e-12 | 1.7e-11 | 3.1e-11 |
| 4 | 0 | 0.78 | 1.1e-11 | 3.3e-11 | 6.0e-11 |
| **5, now** | 0 | 0.63 | 1.3e-11 | 4.1e-11 | 7.5e-11 |
| 16 | 0 | 0.21 | 4.2e-11 | 1.3e-10 | 2.3e-10 |

- *What an error must exceed to be seen.* An error of size one in a single component that lacks the symmetry gives a defect between 1 and 7.8, by the function of the program for every component of every geometry. It is therefore seen for certain above the gate, that is, above the numbers of the last three columns, less or more by the defect that is there already. The fault of the weights before the correction gave 1.1e-6 for the H6 chain, 6.8e-9 for H6$^+$ and 9.3e-10 for H5 with UHF: above the gate for every $c$ of the table.
- *Other molecules.* Water, ammonia, methane, HF, N2, CO2, O2, NH2, ethylene and acetylene have at most 0.14 of the gate for rounding in every type. O3 in 6-31G was refused in binary128 only: 9.3e-30 over 1.1e-30 with $s_z$ = 1.6e-25; every $c\ge1$ lets it pass. NO2 needs 0.3 in binary128 at the first geometry, 3.1 at most in binary64. In binary32 the integrals of NO2 and O3 in 6-31G leave the range.
- *Not made for it:* the H6 chain in cc-pVDZ, refused before with 4.4e-11 over 4.5e-13, although $s_z$ is 1.3e-12. In units of $e\,g_{\mathrm{scale}}$ its defect is 2.5e4 in binary64 and 2.6e4 in binary128: rounding in a nearly dependent basis. What the gate does with it now is [below](#part-d-covariance-after).

**Decided:** $c=5$ in the gate of the total alone (owner decision, 2026-12-29), the constant $c_{\mathrm R}$ that the owner had fixed for the error of the response ([design](../design/mp2-gradients.md#covariance-response)). 4 is the smallest number of the table that covers all runs, with 0.78; 2 does not. A smaller `mp2_response` still lowers the defect: with $10^{-13}$ the ten geometries of NO2 with the largest excess have at most 0.22 of the gate for rounding.

<a id="part-d-covariance-after"></a>
**After the decision** (2026-12-29), with the programs that have the term, GCC Release:

- *NO2.* The 250 runs again: none is refused by this gate, largest defect 0.63 of the gate. Defects, scales and residuals are digit for digit those of the table, whose first three counts were corrected: they had been 114, 35 and 15. A wider set, UHF and ROHF at six distances from 2.25 to 2.5 bohr and 13 angles from 105 to 165 degrees, five kernels, 780 runs: 432 were refused by the gate for rounding, none is refused by the gate now, largest defect 4.2e-11 and 0.67 of the gate. With `mp2_response` $10^{-13}$ the 50 geometries of the table have defects of at most 5.2e-13 and 0.32 of the gate, which is lower then (default kernel). Nine runs of ROHF at 105 degrees end before, as they did, in the SCF, whose [own gate](../design/symmetry.md) for forbidden symmetry blocks they miss by factors of 1.1 to 2.7; that gate is not touched.
- *Other molecules.* Of the 32 cases and ten more geometries of N2, F2 and O3, those that ran before run now, in every type; without NO2 and the H6 chains their defects are at most 0.10 of the gate, NO2 at the first geometry has 0.15. O3 in 6-31G passes in binary128 at all four geometries, with at most $7\cdot10^{-5}$ of it.
- *The H6 chain in cc-pVDZ is not refused in every case,* against the statement on which the decision rested, that it stays refused with every $c$ up to 16. That holds in binary64 with the default kernel of this host:

| Case, symmetry on | Defect | Gate | Outcome | Error of the total |
| --- | ---: | ---: | --- | ---: |
| H6, RHF, binary64, Haswell and Zen; Nehalem; Prescott | 4.4e-11; 7.9e-11; 1.1e-11 | 7.0e-12 | Refused | – |
| The same, Sandybridge | 4.6e-12 | 7.0e-12 | Passes | 5.1e-12 |
| The same, binary128 | 4.0e-29 | 7.4e-26 | Passes | 4.1e-25 |
| The same, 256 bits | 6.8e-73 | 8.4e-74 | Refused | – |
| H6$^+$, UHF, binary64, Haswell and Zen; Sandybridge | 1.2e-11; 9.0e-12 | 1.5e-11 | Passes | 1.4e-10; 1.2e-10 |
| The same, Nehalem; Prescott | 2.4e-11; 2.8e-11 | 1.5e-11 | Refused | – |
| The same, binary128 | 9.9e-30 | 2.3e-25 | Passes | – |

  Errors against binary128 without symmetry, that of binary128 against 256 bits. In binary128 the default threshold $8e^{3/4}$ is far above the rounding, so that the gate does not show lost digits there any more; the digits that are lost do not matter either, since the error comes from the thresholds. In binary64 the errors of the runs that pass have the size of the [noise](../design/mp2-gradients.md#gradient-noise), $10^{-10}$. Without symmetry the errors are 9e-12 to 1.1e-10 over the kernels.
- *Faults that the gate must see,* planted in a copy of the program, binary64. The weights with one order of the pairs, the [old fault](#part-d-near-dependence): refused with 1.1e-6 over 7.0e-12 (H6), 6.8e-9 over 1.5e-11 (H6$^+$) and 2.2e-10 over 9.2e-12 (H5, UHF; the run without the fault is refused too, with 1.2e-11). An error of twice the gate in one component, for every nucleus and direction of water, ammonia (6-31G), NH2 and NO2 (UHF and ROHF, 6-31G): 48 of 57 are refused. The other nine have the symmetry of the group, as an error along the axis on the nucleus that lies on it (ammonia ran in $C_s$), and no gate of this kind sees them. Of errors of one gate 37 are refused, of a tenth of it none.
- *Outputs.* The program before and after over the 29 inputs of `mahoqc-mp2` in four types, order two and all files: 116 runs. 95 end with success now and 94 before; the one between is the H6 chain in binary128. In the 94 the only line that differs is `thresholds.gradient_symmetry`, in 88 of them; in six it is the same number, since the residual is zero or too small to change it. All files have the same bytes. The harness accepts every new output and refuses each of the 88 old ones. Of the 21 runs that are refused 19 have the same document, and the H6 chain in binary64 and with 256 bits has another gate in its text. All other programs are unchanged: eight of the eleven are the same files byte for byte, in both Release builds, and `mahoqc-scf-gradient`, `mahoqc-optimize` and `mahoqc-frequencies`, which contain the changed function without calling it, gave equal outputs with the other five that run on such inputs: 290 runs over all inputs of `regressions/` and `samples/`, 49 of them with the expected error, 700 binary files, no difference, and so were 273 inputs, 253 of them refused, for ten programs.
- *Tests.* The tests that see the gate pass under the five kernels in both Release builds, 140 runs. `correlated-gradient-limits-*`: the gate for given numbers; a residual that puts the gate just above and just below a given defect, by 16 units of rounding; a reference that is not covariant is refused by its own gate whatever the residual is. `mp2-gradient-executable-covariance-*`: NO2 in 6-31G, UHF at 2.30 bohr and 155 degrees and ROHF at 2.35 bohr and 160 degrees, refused before under every kernel by factors of at least 10.7 and 3.0. This takes three minutes with sanitizers, and is registered in optimized builds only; a basis of one primitive for each shell, refused before by factors of at least 4.3 and 2.1, stands for it elsewhere, 17 to 24 s. The test fails if the defect is not above the rounding part, so that it cannot become empty unseen. `mp2-gradient-executable-harness`: outputs whose gate contains the residual 0, 4 or 6 times are refused. The harness had left out the cap $4e^{1/2}$ of the part for rounding and refused H2 in binary32 at 0.14 bohr and less, where the repulsion of the nuclei is above 45 hartree/bohr; it accepts these outputs now. The test takes 0.16 and 0.125 bohr, one on each side of the cap, with one $s$ function of exponent 8 on each proton, and refuses the gate without the cap or with a wrong one, and the factors 4 and 6. With STO-3G, which the test had first, both functions are nearly dependent there: `theta_trace` reached 0.79 of its limit on the host, was above it at 0.155 bohr, and the test failed in the CI (2026-12-29), most likely by this check with the kernel of that processor; the log does not show the text. With exponent 8 it is at most 0.02.
- *Mutations.* 16 faults, one at a time in scratch copies, binary32 and binary64: the constants 0, 1, 4 and 6; the residual or the rounding left out, the larger of both in place of the sum, the residual of the SCF added, the scale of the reference; the total or the reference tested with the gate of the other, the total not tested; another gate printed than applied; in the harness the constant 4 and no comparison. All are found: 13 by the runs of NO2, 13 by `correlated-gradient-limits` and 13 by the harness test. The reference tested with the gate of the total was not found at first; the determinant that is not covariant was added for it.

<a id="part-d-diagnosis"></a>
**What could warn with symmetry off.** Measured on 60 runs in binary64 against binary128, after the correction.

- *`gradient_diagnostics.symmetry_defect` cannot.* With symmetry off the group is still detected, within `symmetry_distance` ($4.3\cdot10^{-11}$ bohr), but the geometry is not projected. The defect then has three parts: rounding, the remainder of the response, and the **distortion** of the given positions times second derivatives of the energy. Water with one hydrogen atom displaced by $10^{-13}$, $10^{-12}$, $10^{-11}$, $4\cdot10^{-11}$ bohr: 2.5e-14, 2.7e-13, 2.9e-12, 1.2e-11 hartree/bohr; ethylene up to 5.4e-11, NO2 1.6e-10, and no loss of accuracy in any of them. Above the tolerance the group is a lower one, Cs here, and the defect falls to 1e-16. For four hydrogen atoms on a line without an exchange of nuclei it is exactly zero, also where the gradient was wrong by 1.4e-7.
  A warning at the gate of the covariance would be false for ordinary input: ammonia in cc-pVDZ from a file with 12 decimals has 4.4e-13 over 3.2e-13. One that allows for the distortion, say $10^{-9}$, would have seen the old fault for H6 and H6$^+$ and nothing that is wrong now.
- *Condition number of the retained overlap.* The error of the total has no clear relation to it: 3.4e-10 at 4.2e4 (H4), 3.4e-11 at 1.1e6 (H6), 2e-13 to 1e-10 for ordinary molecules (5 to 3e3), whose errors come from the thresholds.
- *Sum of the magnitudes $\sum\lvert w\,I\rvert$ of the nonseparable term over its result.* 23 to 880 for ordinary molecules, 540 to 3,100 for hydrogen chains with a condition number up to 3e4, 1,700 to 1e5 for the others: the ranges overlap. $e$ times the sum is a floor for the error of this term: 1.5e-12 for H6, with 2.9e-12 found; 7e-12 for H4, with 1.1e-9 found, which comes from the solution and cancels in the total. It would not have seen the fault of the weights, whose cause lies in the amplitudes.
- *No further digits are lost now.* The largest error of the total in these runs is 3.4e-10 hartree/bohr, in cases that the checks of order one refuse; among accepted ones 1.0e-10 (NO2), of the size that the default thresholds allow.

**Decided:** no warning in the program (owner decision, 2026-12-29). The reason for one was the fault of the weights. The manual page says what nearly dependent bases cost and how to test a doubtful run.

<a id="part-d-step-2-review"></a>
**Review and corrections** (2026-12-29). Reviewer Pi, GPT 6.3 Astra; judge, who also made the corrections, Pi, Claude Opus 5.6, the model of the author, in another session. No human review, and no further review after the corrections. The reviewer formed energies, traces, occupations and slopes from the files with a reader of its own, ran the inputs of every table of the design and planted 24 faults. It found no wrong number for ordinary molecules and rejected the step. The first three rows and the fifth were reproduced before anything changed.

| Finding | Correction |
| --- | --- |
| The nonseparable term is wrong by 1.6e-6 hartree/bohr for the H6 chain, because the two orders of a pair of amplitudes differ by rounding | [Symmetric weights](../design/mp2-gradients.md#exchanged-pairs) for all references, a test with a budget and a control, everything of part C that is affected run again |
| Runs that `theta_trace` and `energy_one` refuse were called correct, the proposed other limit would hide faults | Limits and refusal stay; the [texts](#part-d-near-dependence) say what these runs lose |
| The covariance gate refuses NO2 | Measured, and left to the owner with a term that was switched off. [Decided](#part-d-covariance) the same day: $5s_z$ per bohr |
| The manual called the correction of the energy one of second order | The [page](../manual/mahoqc-mp2-gradient.md#two-energies) says what is of first and what of second order, and no longer that the gradient is wrong by a multiple of the residual |
| The harness accepted wrong counts, a negative residual, unknown members, wrong units, shapes and descriptions of files, an energy of order two of 999 hartree | All are [refused](../design/regression-harness.md#mp2-gradient-checks), with 187 more changed outputs in the test |
| Four faults of the output that no test saw; others seen only because the program and its test version were different builds | Planted values, formulas and a limit that is formed again |
| No restart of UHF with MPFR, no pairs of errors at steps 8 and 12, no boundary of the memory but for order two, a test above 30 s | Added, or divided |
| Units and the resolution in the manual, files after a failure of the SCF files, phases of the errors, statements that were too strong | Rewritten |

Not changed: the shared headers of `apps/common` are included inside a namespace in a fixed order, as those of all other programs since M3; another form would change every program.

*Not shown by this step:* agreement with another program ([step 3](#part-d-step-3)); molecules with more than 30 functions; equal bits on another computer; the program in part E.

<a id="part-d-step-3"></a>
### Part D, step 3: comparison with another program (2026-12-29)

The [black-box comparison](#rohf-forces-external) of the plan, for ROHF, RHF and UHF. **Every number is within its limit**, 240 comparisons of a component among them; no limit was changed. Written by an AI agent, reviewed by a second and [corrected](#part-d-step-3-review) after a judgement by a third; no human review of the code. No production code changed. The [gate of the covariance](#part-d-covariance-after) that changed after this step is in no number below.

<a id="part-d-acceptance"></a>
**Owner decisions, 2026-12-29,** after this comparison, its review and the corrections:

1. The gradients of the second-order energy for RHF, UHF and ROHF, all electrons and frozen core, are **accepted**.
2. The [setting](#part-d-step-3-choice) of the energy quotients of RHF and UHF, $10^{-14}$, $10^{-11}$ and 2000 cycles, which was chosen after two trials had missed, is accepted and fixed for repetitions.

They concern these points only. The acceptance of the density matrices, of the formulation and of the later parts remained open then; "accepted" does not extend what this comparison [does not show](#part-d-step-3-not-shown).

*Run.* [`compare-mp2-gradients.py`](../../tools/blackbox/compare-mp2-gradients.py) with the [plan and the judgement](../../tools/blackbox/gradient_judgement.py) of its numbers, PySCF 2.15.1, NumPy 2.5.5, one thread for each calculation, against GCC Release with all types, programs of `df3e821`, binary64, default thresholds:

```bash
<pyscf-venv>/bin/python -I tools/blackbox/compare-mp2-gradients.py \
    build/pi-full-release/bin build/pi-full-release/apps/measure_mp2_gradient WORK --jobs 13
```

It was run from an empty directory with one command three times: by the author, by the reviewer and, with the corrected tool and the programs that have the new gate of the covariance, by the judge. All 1,711 numbers with a limit are the same, bit for bit, but for the 756 bounds of the spaces, which are printed with all digits now and agree in the four digits that were printed before.

Of a calculation of the other program are read: total energies, the convergence flag of the SCF, for RHF and UHF the gradient that `nuc_grad_method().kernel()` returns, and the warnings that it prints. Before that the basis functions are matched: the number of functions, the coordinates and settings of its molecule object, overlap and kinetic matrices of each molecule, and for a probe of a few artificial shells also attraction and repulsion integrals, of which the matching uses nothing. What else was read of it in this step is in the [provenance](../provenance/derivation-map.md#m10-comparison-provenance). Of its documents, only the [page on MP2](https://pyscf.org/user/mp.html) of the user guide was opened, for the name above. The version is printed and not enforced by the tool.

*Given to both programs.* The basis data of this repository, the decimal coordinates of the plan and the density of MahoQC as start. Overlap and kinetic matrices were matched first ([M2](integrals.md)); the largest differences are 5.6e-16 and 7.1e-15 hartree. RHF and UHF are the molecules of the [table of part C](#part-c-table): water, OH and NH2 in 6-31G, ammonia in STO-3G, each with all electrons and one frozen orbital.

<a id="part-d-step-3-settings"></a>
| Setting of the other program | Energy, orbital gradient, response | Cycles |
| --- | --- | ---: |
| ROHF, all points ([plan](#rohf-forces-external)) | $10^{-14}$, $10^{-10}$, – | 120 |
| RHF, UHF, energies and gradient, tolerances of [M5](gradients.md#black-box-comparison-plan), first and second run | $10^{-13}$, $10^{-9}$, $10^{-10}$; $10^{-14}$, $10^{-11}$, $10^{-12}$ | 200 |
| RHF, UHF, differences of energies, **[not fixed by the plan](#part-d-step-3-choice)** | $10^{-14}$, $10^{-11}$, – | 2000 |

The tolerances and cycles are those of M5, the procedure is not: both runs start from the density of MahoQC, where M5 took a core guess and then the density of its first run, and the occupied spaces are not compared, since no density may be read here.

<a id="part-d-step-3-state"></a>
**How MahoQC is held in the state.** At the geometry of the table `mahoqc-mp2-gradient` runs with symmetry on; NH2 has the occupations `R1.1` 1/0 and `R1.2` 4/4 in $C_s$, since the automatic filling ends in $^2A_1$. OH runs without symmetry.
For each displaced point [`measure_mp2_gradient`](../../apps/common/tests/measure_mp2_gradient.cpp), new mode `spaces`, solves the determinant with 512 bits and without symmetry, from the default start of **this point**, NH2 with the [exchanged orbitals](#part-c-states) of this point; nothing comes from the center. It prints residual and threshold of the SCF, the energies without and with the core, and for each spin an **upper bound** of $\sin^2$ of the largest angle between the occupied, the frozen and the active spaces of the point and of the center, that of [part C](#part-c-states), in the metric $S_0$ of the center. It is no angle and may be larger than one: the sum over all directions stands for the largest of them.
The limit of this tool, $10^{-3}$, follows from part C and not from these runs: there the bound is at most 1.6e-24 for these molecules at $2^{-39}$ bohr, and growth with the square gives 5e-5 at 0.01 bohr. A number below the limit means an angle of at most 1.8 degrees between the coefficients in this metric; it is no overlap in space of functions at two geometries. A number above it would be refused, but need not mean another state. Three numbers tie the parts together: the center has the energies of the production program, the number of [odd orbitals](#part-c-states) is that of the state (not for CH2, whose d functions this test does not know), and at **every** displaced point the energies of both programs agree within the $10^{-9}$ hartree that the plan asks for at the center.

**Largest values,** hartree and hartree/bohr:

| | Energies, table | Energies, displaced points | Bound of $\sin^2$, occupied; frozen; active | Steps apart | Quotient, 0.005 bohr | Quotient, 0.0025 bohr | Other gradient |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Limit* | 1e-9 | 1e-9 | 1e-3 | 3e-9 | 1e-8 | 1e-8 | 1e-8 |
| NH2 ROHF | 3.6e-14 | 1.7e-13 | 4.9e-5; 4.9e-10; 4.9e-5 | 1.7e-10 | 1.7e-10 | 3.3e-11 | – |
| CH2 ROHF | 9.9e-14 | 1.0e-12 | 1.1e-5; 6.6e-10; 1.1e-5 | 3.4e-10 | 3.1e-10 | 3.6e-10 | – |
| O2 ROHF | 9.1e-13 | 1.5e-12 | 2.0e-5; 2.2e-9; 2.0e-5 | 8.6e-10 | 8.8e-10 | 1.2e-10 | – |
| water RHF | 9.9e-14 | 2.0e-13 | 7.3e-6; 3.7e-10; 7.5e-6 | 2.3e-10 | 2.6e-10 | 4.7e-11 | 1.0e-9 |
| ammonia RHF | 5.7e-14 | – | – | – | – | – | 6.8e-10 |
| OH UHF | 3.7e-13 | – | – | – | – | – | 4.3e-10 |
| NH2 UHF | 6.4e-14 | 8.5e-14 | 4.8e-5; 4.9e-10; 4.8e-5 | 1.5e-10 | 1.6e-10 | 1.4e-11 | 6.1e-9 |

- *Quotients.* The quotient formed from the energies of **MahoQC** at the same points estimates the error of the formula; it is no exact truncation error, since these energies are rounded to binary64 before the differences are formed. It is off by up to 8.2e-10 with 0.005 bohr (O2, whose largest difference is 8.8e-10) and by up to 4.9e-11 with 0.0025 bohr.
  For O2, water and NH2 this is most of the largest difference with 0.005 bohr, but not of every component: for H2 $x$ of CH2 the difference is 3.1e-10 and the estimate 1.1e-10, for C $y$ -9.0e-11 and -1.3e-11.
  With 0.0025 bohr the rest is up to 3.6e-10 (CH2). It is consistent with energies of the other program that are not converged further, and with rounding; the SCF residuals that it reached are not known, only the tolerance for the orbital gradient, $10^{-10}$ for ROHF.
- *The gradient that the other program returns* differs more, by up to 6.1e-9 (NH2, UHF). The quotients of **its own energies** agree there with MahoQC within 1.4e-11. It prints a warning for each of the four molecules that its solver ended with a residual of up to 2.8e-8 above a tolerance of $10^{-9}$. The warnings are the same in both runs, so that the settings of M5 do not reach this number, and the change on tightening, 2e-13 for NH2 and at most 6e-13, does not show it. A response that is not solved further is the likely source; this is not shown, nor which solution a warning belongs to. The difference uses 0.61 of the limit, a margin of 0.39, smaller than for the quotients.
- *Points that did not converge.* The tolerance of $10^{-14}$ hartree is 1.4 units in the last place of the energies of CH2 and NH2 and 0.35 of those of O2, so that rounding can keep a finished iteration from being called converged. Two of the 144 points for ROHF, N of NH2 moved by $\pm0.01$ bohr along $x$, did not converge in 120 cycles. They were computed again, as the plan asks, with the same settings, from the density of MahoQC at the same reference geometry with a threshold of the orbital gradient of $4\cdot10^{-12}$ in place of the default, and converged. The tool does this at most twice (then $2\cdot10^{-12}$, not needed) and otherwise reports a miss. The plan asks for the repetition; these two thresholds and the limit of the spaces are choices of the tool.

<a id="part-d-step-3-choice"></a>
**A setting that was chosen after a result.** The plan has no settings for the differences of energies of RHF and UHF. Three were tried for NH2, 54 points; all points of water converged with each:

| Settings | Result for NH2, UHF |
| --- | --- |
| $10^{-14}$, $10^{-11}$, 200 cycles (M5, second run) | 32 points not converged, three starts each; no quotient there, **missed** |
| $10^{-13}$, $10^{-9}$, 200 cycles (M5, first run) | All converged. Two numbers **missed**: the steps are 6.3e-9 apart for N along $y$, with both cores, limit $3\cdot10^{-9}$. The component itself is off by up to 9.6e-9 |
| $10^{-14}$, $10^{-11}$, 2000 cycles | All converged at the first start; steps 1.5e-10 apart, components within 1.6e-10 |

The misses of the second row are an effect of the setting: the steps apart are formed without any number of MahoQC, and with the other tolerances they fall from 6.3e-9 to 2e-11 for this component. At these points the second-order energies differ from those of MahoQC by up to 2.0e-11 hartree with the second setting and by 9e-14 with the third, while the Hartree–Fock energies differ by 9e-14 with both. This is what an error of first order in the residual of the SCF gives, which is expected of a second-order energy; the residuals that were reached are not known, only the tolerances. An error of 2.0e-11 in every energy can change a quotient by up to $\tfrac32\cdot2\cdot10^{-11}/0.0025$, 1.2e-8 hartree/bohr. The third row has the tightest tolerances of the three, and only the number of cycles is not that of M5. The reviewer computed all 54 points of water and of NH2 with the first two settings again, with the same result. The settings of ROHF are those of the plan.

<a id="part-d-step-3-nine"></a>
**The nine energies of the preparation.** The [open difference](#part-c-preparation-numbers) of 9e-9 to 6.1e-8 hartree comes from the basis data that are given to the other program. With the data of this repository in both programs the nine energies agree within 9.1e-13 hartree; with the data that the other program finds under the names `6-31g` and `6-31g*` it gives the numbers of the trial again, within 9.4e-13. Hartree:

| | MahoQC | Other program, data of this repository | Its own data by name | The trial |
| --- | ---: | ---: | ---: | ---: |
| NH2, ROHF | -55.529512316555 | -55.529512316555 | -55.529512377571 | -55.529512377571 |
| NH2, all electrons | -55.617380268218 | -55.617380268218 | -55.617380322704 | -55.617380322704 |
| NH2, core | -55.616305055587 | -55.616305055587 | -55.616305112235 | -55.616305112235 |
| CH2, ROHF | -38.912094692381 | -38.912094692381 | -38.912094706909 | -38.912094706909 |
| CH2, all electrons | -38.999890372040 | -38.999890372040 | -38.999890390316 | -38.999890390315 |
| CH2, core | -38.997876283504 | -38.997876283503 | -38.997876301835 | -38.997876301834 |
| O2, ROHF | -149.528477045969 | -149.528477045970 | -149.528477027195 | -149.528477027195 |
| O2, all electrons | -149.795144830686 | -149.795144830686 | -149.795144821877 | -149.795144821877 |
| O2, core | -149.793144568220 | -149.793144568221 | -149.793144559235 | -149.793144559235 |

Everything else was the same in both runs. Only the energies were read and not the other data, so that it is not known which numbers of them differ. The limit of $10^{-9}$ hartree for the same state is met.

**All components,** hartree/bohr. "Quotients": MahoQC minus the quotient of the other energies with 0.005 and with 0.0025 bohr. The core is one orbital, two for O2.

| System | Component | Gradient, all electrons | Quotients | Gradient, core | Quotients |
| --- | --- | ---: | ---: | ---: | ---: |
| NH2 ROHF | N $x$ | -0.0307282389 | 9.2e-12; -4.2e-12 | -0.0307372640 | 9.1e-12; -4.7e-12 |
|  | N $y$ | -0.0008521526 | -1.8e-11; 3.3e-11 | -0.0008561793 | -1.8e-11; 3.1e-11 |
|  | N $z$ | 0.0195049283 | -1.7e-10; -4.7e-12 | 0.0195993648 | -1.7e-10; -5.0e-12 |
|  | H1 $x$ | -0.0094122964 | 5.1e-11; 1.2e-11 | -0.0094562104 | 5.1e-11; 1.0e-11 |
|  | H1 $y$ | -0.0000945825 | 7.6e-12; -1.8e-11 | -0.0000927599 | 8.2e-12; -1.8e-11 |
|  | H1 $z$ | 0.0020648718 | 4.5e-11; 5.2e-12 | 0.0020213256 | 4.6e-11; 7.5e-12 |
|  | H2 $x$ | 0.0401405353 | -5.9e-11; 3.2e-12 | 0.0401934743 | -5.9e-11; 3.3e-12 |
|  | H2 $y$ | 0.0009467352 | 8.4e-12; -8.9e-12 | 0.0009489392 | 8.4e-12; -1.2e-11 |
|  | H2 $z$ | -0.0215698001 | 6.7e-11; 1.3e-11 | -0.0216206904 | 6.7e-11; 1.2e-11 |
| CH2 ROHF | C $x$ | -0.0307438644 | 2.2e-11; -3.2e-10 | -0.0307598982 | 2.2e-11; -3.2e-10 |
|  | C $y$ | -0.0014404057 | -9.0e-11; -3.6e-10 | -0.0014530546 | -8.8e-11; -3.6e-10 |
|  | C $z$ | 0.0324055638 | 3.1e-11; -6.2e-12 | 0.0326846425 | 3.1e-11; -4.8e-12 |
|  | H1 $x$ | -0.0099568034 | -1.9e-10; -1.8e-10 | -0.0101359513 | -1.8e-10; -1.7e-10 |
|  | H1 $y$ | 0.0004514633 | 2.9e-11; 4.6e-11 | 0.0004574868 | 2.9e-11; 4.5e-11 |
|  | H1 $z$ | -0.0097331799 | -3.3e-11; 1.8e-12 | -0.0098620410 | -3.2e-11; -3.4e-13 |
|  | H2 $x$ | 0.0407006678 | 3.1e-10; 2.9e-10 | 0.0408958496 | 3.1e-10; 2.9e-10 |
|  | H2 $y$ | 0.0009889424 | 1.5e-11; 2.0e-11 | 0.0009955678 | 1.6e-11; 1.9e-11 |
|  | H2 $z$ | -0.0226723840 | -4.3e-11; -1.4e-11 | -0.0228226015 | -4.3e-11; -1.1e-11 |
| O2 ROHF | O1 $x$ | 0.0071978318 | 9.4e-12; -2.7e-11 | 0.0072026143 | 1.0e-11; -3.4e-11 |
|  | O1 $y$ | 0.0143956635 | 4.9e-11; 3.8e-11 | 0.0144052287 | 4.6e-11; 4.1e-11 |
|  | O1 $z$ | 0.1619512145 | 8.8e-10; 2.0e-11 | 0.1620588226 | 8.8e-10; 2.3e-11 |
|  | O2 $x$ | -0.0071978318 | -3.3e-11; 7.0e-11 | -0.0072026143 | -3.4e-11; 7.7e-11 |
|  | O2 $y$ | -0.0143956635 | -4.8e-11; -3.2e-11 | -0.0144052287 | -4.8e-11; -3.4e-11 |
|  | O2 $z$ | -0.1619512145 | -8.7e-10; -1.1e-10 | -0.1620588226 | -8.7e-10; -1.2e-10 |
| water RHF | O $x$ | -0.0049749647 | 4.9e-12; -3.2e-11 | -0.0049760895 | 4.7e-12; -3.2e-11 |
|  | O $y$ | -0.0342187286 | 6.6e-11; 2.2e-11 | -0.0342222583 | 6.9e-11; 2.3e-11 |
|  | O $z$ | -0.0518720176 | 2.6e-10; 3.0e-11 | -0.0519531591 | 2.6e-10; 3.2e-11 |
|  | H1 $x$ | -0.0037262707 | -2.3e-11; -1.9e-11 | -0.0037298304 | -2.5e-11; -1.9e-11 |
|  | H1 $y$ | -0.0286646225 | 3.8e-11; 4.7e-11 | -0.0286935858 | 3.5e-11; 4.5e-11 |
|  | H1 $z$ | 0.0112192305 | -5.9e-11; -3.8e-11 | 0.0112560210 | -6.0e-11; -3.8e-11 |
|  | H2 $x$ | 0.0087012353 | 3.5e-11; 1.3e-11 | 0.0087059198 | 3.5e-11; 1.4e-11 |
|  | H2 $y$ | 0.0628833511 | -1.0e-10; -1.0e-11 | 0.0629158441 | -1.0e-10; -9.0e-12 |
|  | H2 $z$ | 0.0406527872 | -1.4e-10; 4.1e-11 | 0.0406971381 | -1.3e-10; 4.0e-11 |
| NH2 UHF | N $x$ | -0.0307502447 | 2.6e-11; 9.4e-12 | -0.0307587577 | 2.5e-11; 1.0e-11 |
|  | N $y$ | -0.0008503318 | -8.9e-12; 1.0e-11 | -0.0008542550 | -8.1e-12; 1.1e-11 |
|  | N $z$ | 0.0194617893 | -1.6e-10; -1.4e-11 | 0.0195538046 | -1.6e-10; -1.1e-11 |
|  | H1 $x$ | -0.0094810552 | 4.7e-11; 5.2e-12 | -0.0095250287 | 4.7e-11; 3.6e-12 |
|  | H1 $y$ | -0.0000958415 | 1.7e-11; -1.2e-11 | -0.0000940610 | 1.7e-11; -9.8e-12 |
|  | H1 $z$ | 0.0020932994 | 5.6e-11; 3.3e-13 | 0.0020507424 | 5.5e-11; -1.9e-12 |
|  | H2 $x$ | 0.0402312999 | -7.0e-11; -6.8e-12 | 0.0402837864 | -6.9e-11; -5.8e-12 |
|  | H2 $y$ | 0.0009461733 | -2.1e-12; 1.0e-11 | 0.0009483160 | -1.8e-12; 8.5e-12 |
|  | H2 $z$ | -0.0215550888 | 6.5e-11; -2.8e-12 | -0.0216045470 | 6.5e-11; -3.5e-12 |

MahoQC minus the gradient that the other program returns:

| System | Component | Gradient, all electrons | Difference | Gradient, core | Difference |
| --- | --- | ---: | ---: | ---: | ---: |
| water RHF | O $x$ | -0.0049749647 | 4.4e-11 | -0.0049760895 | 8.8e-11 |
|  | O $y$ | -0.0342187286 | 3.1e-10 | -0.0342222583 | 6.3e-10 |
|  | O $z$ | -0.0518720176 | 3.6e-10 | -0.0519531591 | 5.9e-10 |
|  | H1 $x$ | -0.0037262707 | -9.4e-13 | -0.0037298304 | -1.1e-11 |
|  | H1 $y$ | -0.0286646225 | -4.4e-11 | -0.0286935858 | -1.1e-10 |
|  | H1 $z$ | 0.0112192305 | 6.1e-10 | 0.0112560210 | 4.4e-10 |
|  | H2 $x$ | 0.0087012353 | -4.3e-11 | 0.0087059198 | -7.7e-11 |
|  | H2 $y$ | 0.0628833511 | -2.6e-10 | 0.0629158441 | -5.2e-10 |
|  | H2 $z$ | 0.0406527872 | -9.6e-10 | 0.0406971381 | -1.0e-9 |
| ammonia RHF | N $x$ | 0.0056832198 | 2.2e-10 | 0.0056825873 | 8.5e-11 |
|  | N $y$ | -0.0069791457 | -1.8e-10 | -0.0069762211 | -8.8e-11 |
|  | N $z$ | 0.0560151581 | -2.3e-11 | 0.0560618225 | -1.4e-10 |
|  | H1 $x$ | -0.0308556294 | -2.4e-10 | -0.0309026968 | 1.0e-10 |
|  | H1 $y$ | 0.0015916264 | 3.7e-11 | 0.0015918598 | 2.0e-12 |
|  | H1 $z$ | -0.0203895790 | 3.3e-10 | -0.0204050454 | 3.4e-10 |
|  | H2 $x$ | 0.0104725748 | -4.6e-11 | 0.0104949900 | -1.3e-10 |
|  | H2 $y$ | -0.0225767622 | -3.9e-11 | -0.0226188796 | 1.7e-10 |
|  | H2 $z$ | -0.0140375701 | -6.8e-10 | -0.0140511038 | -5.8e-10 |
|  | H3 $x$ | 0.0146998348 | 6.2e-11 | 0.0147251196 | -5.3e-11 |
|  | H3 $y$ | 0.0279642815 | 1.9e-10 | 0.0280032409 | -8.3e-11 |
|  | H3 $z$ | -0.0215880090 | 3.8e-10 | -0.0216056732 | 3.8e-10 |
| OH UHF | O $x$ | -0.0022719560 | 1.3e-11 | -0.0022676845 | -7.1e-11 |
|  | O $y$ | 0.0009087824 | -5.0e-12 | 0.0009070738 | 2.8e-11 |
|  | O $z$ | -0.0136317357 | 7.6e-11 | -0.0136061070 | -4.3e-10 |
|  | H $x$ | 0.0022719560 | -1.3e-11 | 0.0022676845 | 7.1e-11 |
|  | H $y$ | -0.0009087824 | 5.0e-12 | -0.0009070738 | -2.8e-11 |
|  | H $z$ | 0.0136317357 | -7.6e-11 | 0.0136061070 | 4.3e-10 |
| NH2 UHF | N $x$ | -0.0307502447 | -1.3e-9 | -0.0307587577 | 4.4e-10 |
|  | N $y$ | -0.0008503318 | -2.6e-10 | -0.0008542550 | -2.4e-10 |
|  | N $z$ | 0.0194617893 | 6.1e-9 | 0.0195538046 | 5.6e-9 |
|  | H1 $x$ | -0.0094810552 | -2.4e-9 | -0.0095250287 | -2.6e-9 |
|  | H1 $y$ | -0.0000958415 | 9.9e-11 | -0.0000940610 | 1.1e-10 |
|  | H1 $z$ | 0.0020932994 | -2.4e-9 | 0.0020507424 | -2.6e-9 |
|  | H2 $x$ | 0.0402312999 | 3.8e-9 | 0.0402837864 | 2.2e-9 |
|  | H2 $y$ | 0.0009461733 | 1.6e-10 | 0.0009483160 | 1.3e-10 |
|  | H2 $z$ | -0.0215550888 | -3.7e-9 | -0.0216045470 | -2.9e-9 |

<a id="part-d-step-3-sensitivity"></a>
**The comparison can fail.** One fault at a time, in scratch copies of the program or in what it reads and prints, with the calculations of the other program from the run above. "Refused": exit status 1. The program without a fault, built in the same way, passes.

| Fault | Outcome |
| --- | --- |
| Relaxed density replaced by the unrelaxed one: all multipliers zero | All 240 comparisons of a component missed, by 1.3e-5 to 2.4e-2 hartree/bohr. The checks of the program itself see nothing |
| Multipliers between frozen and active orbitals left out | All 120 comparisons with a core missed, by 2.2e-7 to 3.1e-4; none without a core |
| Singles of ROHF left out of the densities | The program refuses to run, by `energy_one`. With its checks removed all 96 comparisons of ROHF missed, by 3.6e-6 to 5.9e-3 |
| One component, or every component, changed by $+2\cdot10^{-8}$ or $-2\cdot10^{-8}$ | Every comparison of a changed component missed |
| Gradient of the determinant alone; of the other core; the force in place of the gradient; directions exchanged | All 240 missed; the other core by 2.3e-7 to 2.8e-4 |
| Other core (one in place of none, two in place of one, one in place of two), also with the report of the frozen orbitals corrected | Energies off by 1.2e-3 to 4.7e-2 hartree, all 240 components |
| NH2 in $^2A_1$, by the automatic filling | Energy of the center off by 0.071 hartree; at the displaced points another state or no convergence |
| Displaced points of MahoQC in $^2A_1$ | Energies of these points off by 0.07 hartree |
| One displaced point of MahoQC not converged by its residual, failed, or missing | Refused; the coordinate is refused if one of its points cannot be read |
| One displaced point of the other program not converged; all of them | Refused, no quotient formed with it |
| One nucleus moved by $10^{-7}$ bohr | Positions, energies and components missed |
| Residual of the response above its threshold in the output | Refused |

In the wrong state of NH2 the energies of both programs agree at the geometry of the table, since the other program starts from the same density and stays there. What refuses it are the energies of the center with 512 bits and those of the displaced points.

The spaces are sensitive too: for OH, where the hole of the $\pi$ level can turn freely, six points moved by up to 0.01 bohr have a bound of up to 0.85 against the center, although their state is the same. OH is therefore not used for quotients.

<a id="part-d-step-3-review"></a>
**Review and corrections** (2026-12-29). Reviewer Pi, GPT 6.3 Astra; judge, who also made the corrections, Pi, Claude Opus 5.6, the model of the author, in another session. No human review, and no further review after the corrections. The reviewer repeated the whole comparison and formed one component of each ROHF molecule with a program of its own; its numbers agree. It rejected the step because of the first two rows, which concern the tool and no number. The first three rows were reproduced before anything changed.

| Finding | Correction |
| --- | --- |
| The text of an exception of the other program could reach output and `results.json` from the matching of the basis, which runs outside the process of a calculation. In the successful runs none occurred | Only errors whose text is written in this repository are printed with it, all others with their type ([`boundary.py`](../../tools/blackbox/boundary.py)). The same hole was in the nine older validators; all use the same rule now, also for a calibration and a failed import. Only their errors are affected: `compare-rohf-mp2.py` prints the same lines as before; the other eight were not run against the other program again |
| A missing gradient of one core, or a missing energy, ended with success and fewer numbers. A NaN or a negative bound of one spin, and a second record of a point, were not seen | What a case must have follows from the table of the plan: every number once, by case, core, component and step; lengths, finite numbers and signs are tested where a result is read |
| The harness refused H2 at 0.125 bohr in binary32 | The [cap of the gate](../design/regression-harness.md#mp2-gradient-checks) is formed there too, with tests on both sides |
| A bound was called an angle; statements on residuals, the last place, the margin and the covariance were stronger than their evidence; the provenance left out integrals and older validators | Rewritten here, in the design, the manual page and the [provenance](../provenance/derivation-map.md#m10-comparison-provenance) |

`blackbox-validator-tests` needs neither the other program nor NumPy and takes 5 s: made-up results that meet every limit are judged, then the same with one of 43 faults, each number of a case left out or given twice, and for each of the ten validators exceptions with a foreign text. The faults of the table above and those of the review were planted again with the corrected tool: all are refused, and the control runs pass with 1,711 numbers.

<a id="part-d-step-3-not-shown"></a>
*What this does not show:* that both programs would agree for larger molecules, other bases, dropped modes, other cores or a singular response; frequencies; which orbitals the other program freezes, beyond the energies and, for RHF and UHF, the gradient; the density matrices, which are not compared. For CH2 no test names the state by its odd orbitals; bounds and energies follow it. O2 is a saddle point of ROHF, and the comparison follows this solution. The energy differences with [512 bits](#part-c-table) remain the sharper evidence. Li3, optional in the plan, was not calculated.

<a id="part-e"></a>
## Part E: optimization and frequencies

Plan, proposed on 2026-12-27 by an AI agent before any production code, reviewed by a second and corrected after a judgement by a third. The [verifier](#oracle-e) with its fixture exists since 2026-12-29, and so do the [library code](#part-e-results) of step 1, the [programs](#part-e-step-2) of step 2, and the [comparisons and calibrations](#part-e-step-3) of step 3. For the [formulation](../formulation/gradients/correlated-paths.md) and the [design](../design/mp2-gradients.md#paths). Symbols, propagation, precision and all rules of the parts before hold; the [M5 plan](gradients.md) holds for everything that is not named here.

*Source fidelity.* No equation was taken from a paper. That the corrected energy has a quadratic and the plain one a linear error goes back to the argument of [Helgaker and Jørgensen](../references/bibliography.md#helgaker-jorgensen-1989), p. 115, on the error of the orbitals in CI, applied here to MP2 on a regular branch. The source does not give the [estimate with both residuals](../derivations/gradients/orbital-response.md#rsp-eq-109) or the gates of a path; these, the mixing and the conditions on errors rest on the derivation and the checks below.

<a id="symbolic-e"></a>
### Mathematical checks of part E

[`verify_correlated_paths.py`](../../tools/symbolic/verify_correlated_paths.py), CTest `symbolic-correlated-paths`: `PTH-TR-001` to `PTH-TR-005` in exact rational arithmetic, standard library only. Result of 2026-12-27: all 88 lines pass, 67 of kind `finite` and 21 of kind `control`; below 1 s (Python 3.12, and 3.14 in the environment of the CI).

- *Cases.* Sets of one to three frozen and one to three active orbitals with one or two virtual ones, metric different from the unit matrix. Polynomials of degree two to four along one coordinate, errors of every combination of signs.
- *Mutations.* 36 changed copies, each with one change in a factor, sign, block, metric or gate. 35 end with status 1, and each of the five transformations fails in at least one of them. One passes because it is no fault: a turn that mixes both sets still fulfils [`PTH-EQ-101`](../derivations/gradients/correlated-paths.md#pth-eq-101), which holds for every orthogonal turn. The first version did not notice a decision from the first cross block alone, the ratio with the opposite sign, or smaller constants in the gates; the review found this. The case with the other one-sided block, signed ratios and both sides of equality of each gate were added.
- *Not shown:* that errors of a molecule fulfil [`PTH-EQ-005`](../formulation/gradients/correlated-paths.md#pth-eq-005); terms of higher order in the step; sets of molecules.

<a id="oracle-e"></a>
### Independent verifier, part E

Written on 2026-12-29 by an AI agent before any C++ code of part E, [reviewed and judged](#oracle-e-review) by two others the same day; accepted by the owner on 2026-12-30. CTest `orbital-sets-reference`.

[`mp2_gradient_paths.py`](../../tools/reference/mp2_gradient_paths.py), run by `mp2-gradient-oracle.py --part paths`, written from the formulation, the derivation, the design and this plan. It writes [`orbital-sets.json`](../../modules/scf_gradient/tests/data/orbital-sets.json); its header documents the format. There are two ways to the polar factor and to the singular values:

| Way | Method |
| --- | --- |
| Newton, the path of the plan | $Z=X^{T}SC_0$ in the retained orthonormal coordinates, $Z\to\tfrac12Z\,[1+(Z^{T}Z)^{-1}]$ until it stands, then $X$ times the result. The polar factor of the AO matrix $Y$ itself would belong to the unit metric and be another matrix. Singular values by plane rotations of the columns of the matrix itself; no $M^{T}M$ is diagonalized |
| Functions | [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001) as it stands: $\Pi_S$ from the **dropped** modes, $(Y^{T}SY)^{-1/2}$ from eigenvectors. Singular values as eigenvalues of $\bigl(\begin{smallmatrix}0&M\\M^{T}&0\end{smallmatrix}\bigr)$ |

Both share $S$, the orbitals, the lists of frozen columns, matrix products, the cut into blocks, maxima, minima and decisions. Inputs are fractions, or decimals of 200 digits that are then taken as exact. Results are calculated with 240 digits and written with 200. Both ways agree to 225 digits, with decimal inputs to 195.

*Models,* 25:

| Case | Models |
| --- | --- |
| The [table](../formulation/gradients/correlated-paths.md#pth-eq-003) | `table-same`, `table-exchange`, `table-loss`, `table-both` |
| One block alone sees the exchange | Frozen–active: `table-both`, alpha of `uhf-one-sided`. Active–frozen: `one-sided-frozen`, beta of `uhf-one-sided`. In the UHF model the squares are 0.64 and 0.23 with $c^2=0.36$ |
| $\mu^2=\tfrac12\pm2^{-10}$ | `limit-above`, `limit-below`; the budget is below $2^{-11}$ in binary32 |
| Sets in other orbitals, with a degenerate frozen level and permuted columns | `sets`, `sets-turned`: the same geometries, equal results |
| Unequal cores; frozen columns that are not the first and change | `uhf-unequal-cores`, `rohf-two-open` |
| Alpha alone, beta alone, both spins exchanged | `uhf-alpha-exchanged`, `uhf-beta-exchanged`, `uhf-both-exchanged`; `rohf-alpha-exchanged`, `rohf-beta-exchanged` |
| A spin without a cut | None frozen: `uhf-beta-no-core`, where beta alone has $c^2<\tfrac12$. All frozen: `uhf-beta-all-frozen`, with nothing frozen in alpha, and `path-rohf-singles`. No electrons: `uhf-no-beta` |
| Dropped mode that turns between the geometries | The four of the table, `one-sided-frozen`, `uhf-alpha-exchanged`, `uhf-no-beta`, `rohf-two-open`, both `lost-...`, `path-rohf-singles` |
| ROHF, semicanonical sets of both spins, one and two open orbitals | The four `rohf-...` |
| Large $\operatorname{cond}(Y^{T}SY)$, 261 | `rhf-stretched` |
| Loss of rank | `lost-active`; `lost-together`, beta alone: the projected frozen and active orbital are parallel and neither is zero, so that two separate calls would not see it |

The degenerate level is one by freedom of the basis: the file gives no levels for these sets, and none for the synthetic ROHF models. A model that loses a rank has its inputs, the smallest eigenvalue zero of the spin that loses it and the expected error, and **no other result, also not for the other spin**: the program stops before the SCF, and the [design](../design/mp2-gradients.md#path-errors) gives no partial result at an error.

*Path of ROHF with singles alone,* `path`: the cation of the four hydrogens of [part C](#energy-differences-c) at $z=0,\tfrac32,\tfrac{21}8,\tfrac92$ and at $0,\tfrac32,3,\tfrac{17}4$ bohr, one dropped mode, one frozen orbital of each spin. Alpha has a cut and one single, beta is frozen as a whole. The integrals come from the product of two functions with the Boys function and, a second time, from normalized clouds of charge, starting from the exponent, charges and positions that are **written**, with every argument and factor derived again. The solution comes from an iteration, the singles from two ways, the response from both ways of [part B2](#oracle-b2). For each geometry two determinants are written. The energy correction of the plan is $E_{\mathrm{rc}}-E_{\mathrm{raw}}=2\sum zg$:

- `stationary`, the solution. There the correction is **zero**. $E_{\mathrm S}$ is $-3.5\cdot10^{-9}$ and $-1.2\cdot10^{-10}$ hartree. Its orbitals are the start sets of the model `path-rohf-singles`.
- `turned`, its common orbitals after three small turns, which the file names: a residual by hand, which the checks of the reference refuse. The correction is $5.8\cdot10^{-4}$ and $6.1\cdot10^{-4}$ hartree, from terms of both signs, and $E_{\mathrm S}$ is $-2.9\cdot10^{-4}$ and $-3.0\cdot10^{-4}$. $S$ with $\sum\lvert2zg\rvert$ is larger than $S$ with $\lvert\sum2zg\rvert$ by $8.0\cdot10^{-5}$ and $8.1\cdot10^{-5}$ hartree.

*Checks of the program.*

- The singular values of the whole overlap and of both cross blocks by counting: how many lie above and below each, from the signs of an elimination. For a zero only the bound above it counts. Those of the overlaps of the sets with themselves have the two ways alone.
- What defines the polar factor $T$ of $Y$: orthonormal in $S$, inside the retained space, $T^{T}SY$ symmetric and positive definite, and $Y=T\,(T^{T}SY)$. Without the last condition $T$ could leave the span of $Y$. Tested on the results and again on the text.
- In 18 models the factor of the first spin was chosen first, in fractions, and $Z$ made from it. The values of the table and of the limit are known.
- [`PTH-EQ-003`](../formulation/gradients/correlated-paths.md#pth-eq-003), with equality for equal spaces.
- All metrics, exactly for inputs in fractions; the retained modes against the cutoff.
- The record of the path from its text: the case that was declared, charge, multiplicity, every integral from the clouds, the turned orbitals from the turns, all energies and sums.
- The scales of the path a second time: those of $E_1$, $E_2$ and $E_{\mathrm S}$ from the text with sums written out, the others with the second derivation of part B2.
- The order of a program with 24 and 53 bits, inputs rounded once: at most $1\cdot10^{-3}$ of a budget, for the path $5\cdot10^{-4}$. It refuses both lost ranks and nothing else.
- A repetition with 280 digits; every record read again from its text.
- 20 wrong readings of the definitions in every model, against a list of the models that see each one in binary32.

`--check FILE --part paths` does everything but the iteration, the repetition and the calculation with few bits, and requires the same text of every record. The path starts from the common orbitals of the file, whose residual is tested. `--compare` does everything and compares the bytes.

*Results of 2026-12-29.* 25 models and the path, 308,730 bytes. Equal bytes with one and with twelve processes and on two systems (Python 3.12 with mpmath 1.2.1, Python 3.14 with mpmath 1.3.0, there also with a German locale and another hash seed). The generation takes 16 to 19 s with one process and 8 to 10 s with twelve, the check 11 to 13 s with one and 5 s with four, on a shared machine. MahoQC's JSON reader accepts the file: 4,465 numbers as strings, each of which fits binary32 when a fraction is scaled.
A program of the author that uses the text of the format alone and the singular value decomposition of `mpmath` finds the 928 results of the 25 models again within $4\cdot10^{-60}$, with 60 digits; it does not read the path. For both solutions of the path `mahoqc-mp2-gradient` in binary128 gives $E_{\mathrm S}$ and $E_{\mathrm{raw}}$ within $5\cdot10^{-30}$ and $E_{\mathrm{rc}}$ within $1\cdot10^{-32}$ hartree. For determinants near the first and the second solution the errors of $E_{\mathrm{raw}}$ and $E_{\mathrm{rc}}$ have the ratios 2 and 4.

*Faults.* 87 copies with one fault each are all found by the generation. 36 more copies test what the [judgement](#oracle-e-review) added or changed, among them eight with a relative or absolute error from $10^{-8}$ to $10^{-180}$ in an argument, a factor or one integral of the first construction and three in the clouds: all stop the generation, 35 by a control and one by an exception. 4,031 records with one changed member, of nine models and the path, are all refused.

*Not visible to it:* a common error in the definitions, or in what both ways share; whether a program hands over the right columns, since the file gives orbitals and lists; the choice of the frozen orbitals by energy, but for the path; order of the calls, errors, texts, lifetime of the sets; paths of real molecules.

<a id="oracle-e-review"></a>
*Review and judgement, 2026-12-29.* Before reading the program the reviewer calculated every carried set, block, norm, $\mu$ and $c$ with a program of its own, equal within $6\cdot10^{-200}$, and the energies and multipliers of the path from derivatives of its own, equal within $5\cdot10^{-200}$. No number was wrong. It refused the first version for what the program claimed: its two formulas for the integrals shared the damping of a pair, the arguments and the factors, and three relative errors of $10^{-8}$ there passed every control; a wrong charge, multiplicity or exponent beside the right integrals passed too; the conditions named for the polar factor did not define it; and the path had no budget that could be formed.
The judge, another agent, reproduced this and closed it: the clouds in place of the second formula, the last condition of the polar factor, the checks of what the path says about itself, the [budgets of the path](#budgets-path-e) with their scales in the file, no results of the surviving spin after a lost rank. Statements above and below were made narrower. No result of a model or of the path changed; no factor of the plan changed.

<a id="budgets-e"></a>
### Budgets of part E

| Comparison | Budget | Kind and reason |
| --- | --- | --- |
| $\mu^2$ and $c^2$ of **each** spin against the verifier, and $c^2$ of the returned `continuity`, the smaller one, four types and 512 bits; cases of full rank | $64Ke\,\operatorname{cond}(Y^{T}SY)\operatorname{cond}_{\mathrm r}$ | Rounding. The squares are compared, because a root of a small number loses digits |
| First evaluation of both programs against `mahoqc-mp2-gradient` with order one, inputs with the same system, basis, SCF, `mp2`, `max_iterations` and threshold: energies, correction, gradient, `mp2`, the **common** members of `mp2_gradient` and, for itself, `gradient_terms`. The optimizer's record comes from a run that is converged at its first point, or is caught by the test build before the store releases it; its row holds no gradient | Equal bits. `density.frame` and `side_cars` differ by design | One function |
| Any program without `method.correlation`, and both with `"none"` | Equal, as described [below](#path-bits) | |
| Final gradient of an optimization against `mahoqc-mp2-gradient` at the printed final geometry, core guess, symmetry off, same branch, binary64. The final geometry is given with all printed digits, in its axes | $2\cdot10^{-8}$ hartree/bohr for each component | The [limit of part C](#budgets-c) for each of two runs. Retained rank, frozen sets and overlap of the occupied spaces are compared first; another branch makes the comparison invalid |
| Energies of separate SCF runs at default thresholds in binary32, binary64 and binary128, on the [21-point lines](#path-lines) for water (RHF), OH (UHF) and NH2 (UHF and ROHF), one frozen orbital each: half of the spread, largest minus smallest value, of $E_{\mathrm{rc}}-E$ over a line, $E$ from MPFR(512) at the same coordinates | $2\varepsilon_E$ | First condition of [`PTH-EQ-005`](../formulation/gradients/correlated-paths.md#pth-eq-005). A constant difference, such as that of rounded exponents, cancels in every combination that the gates form. Half of the spread is no bound for the error itself. The same spread for $E_{\mathrm{raw}}$ is recorded beside it, without a limit |
| Every gradient component at the same points, magnitude of the difference from MPFR(512) | $2\varepsilon_g$ with the calibrated constants | Second condition. If a correct run misses it, the error is split into its part from the residuals and its rounding part first; the owner decides, the budget stays |
| Bond length of H2 (RHF) and OH (UHF, one frozen orbital), 6-31G, optimized in binary64 with default thresholds, against $R^{\ast}$ | $1.1\,(\tau_{F,\max}+10^{-8})/k$ bohr | [Below](#path-roots). Uses no gradient |
| Water (RHF, one frozen) and NH2 (ROHF), 6-31G, optimized in binary64: largest component of the projected gradient at the final geometry, computed in MPFR(512) | $\tau_{F,\max}+10^{-8}$ hartree/bohr | The convergence test of M5 on a gradient that is nearly exact, with the projector of the optimizer formed at this printed geometry. An acceptance target fixed for itself: an error of $10^{-8}$ in each component of the gradient passes the projector with its largest absolute row sum, which is recorded |
| Hessian in STO-3G, symmetry off, MPFR(256) with the default step: H2 (RHF), H (0, 0, 0) and H (0.3, 0.4, 1.3) bohr, in full; OH (UHF, one frozen), first point of its line, and NH2 (ROHF, none frozen), geometry of [part C](#rohf-forces-external), all elements of the row of the $x$ coordinate of each atom. The symmetric matrix that the program prints against second differences $\delta_2(h/2)$ of $E_{\mathrm{raw}}$ | $2\lvert\delta_2(h)-\delta_2(h/2)\rvert+10^{-30}$ hartree/bohr² | [Below](#second-differences-e) |
| Gates of `frequencies` and ratio of the optimizer on synthetic providers | Pass or refusal and ratios as stated [below](#synthetic-gates), within $2^{-12}$ of those of the exact numbers | Exact inputs |
| Any accepted memory limit | Equal bits of `results` except the members of [part D](#budgets-d) | |
| Path of ROHF with singles alone: energies, correction, $S$, four types and 512 bits | [Below](#budgets-path-e) | Rounding and the residual of the response equation |

<a id="budget-readings-e"></a>
*Reading of the first row,* fixed on 2026-12-29 before the C++ code. No factor changed.

- (a) $K$ is the number of functions. $\operatorname{cond}(Y^{T}SY)$ is the largest eigenvalue divided by the smallest, for the occupied orbitals of the **spin**, frozen and active together. $\operatorname{cond}_{\mathrm r}$ belongs to $S$ at the **new** geometry. The budget is absolute and has no other term. The fixture has $64K\operatorname{cond}(Y^{T}SY)\operatorname{cond}_{\mathrm r}$ for each spin; the test multiplies it by $e$. For a molecule the test forms it. It is a scale for given inputs that are rounded once, not for orbitals of separate calculations.
- (b) For $c^2$ of the returned `continuity` the larger one of the budgets of the spins **with electrons** holds, since the smaller one of two numbers changes by no more than the larger one of their changes.
- (c) $\tilde F$, $\tilde A$, the cross blocks and the overlaps of the sets with themselves are in the fixture to find the cause of a difference. They have **no** budget; the one of the squares does not hold for them.
- (d) "None" is compared as such, and the error and the spin that is named apart from the numbers. A lost rank must be refused in every type; the smallest eigenvalue is exactly zero. After an error the test asks for no $\mu$ and no $c$.

<a id="budgets-path-e"></a>
**Budgets of the path,** fixed on 2026-12-29 before the C++ code, from the rules of [part B2](#scales-b2) and an estimate of the additions; no measurement entered.

- *Given,* for each of the four determinants: $S$ with its modes, $h$, the integrals, $E_{\mathrm{nuc}}$, $C$, $C^{\sigma}$, levels and $f_{ia}$ of the file. The test reads each text with guard digits beyond the widest type and rounds it **once** to the tested type. $U^{\sigma}=C^{T}SC^{\sigma}$ is formed with guard digits, rounded once and exactly zero between the spaces.
- *Computed in the tested type:* by the test $P^{\sigma}=C^{\sigma}_{\mathrm{occ}}C^{\sigma T}_{\mathrm{occ}}$, $E_1=\sum_{\sigma}\operatorname{tr}P^{\sigma}h$ and $E_2=\tfrac12\sum_{\sigma}\operatorname{tr}P^{\sigma}G^{\sigma}[P]$, in this order; by the library everything from the amplitudes to $\hat{\mathbf z}$, the correction and $\sum\lvert2zg\rvert$; by the function under test the sums. $z$ and $g$ of the file are only compared.
- *Types:* the four types and 512 bits, as in the first row. The fixture has the scales $x$ for $e=2^{-23}$ (`binary32`) and for $e=2^{-52}$ and every smaller $e$ (`wider`), and $N_A$, $w$.

| Quantity | Budget $b$ in hartree |
| --- | --- |
| $E_1$, $E_2$ | $e\,x$, propagated through the products above by the rules of parts B and B2 |
| $E_{\mathrm{nuc}}$ | $e\,E_{\mathrm{nuc}}$: a given number |
| $E_{\mathrm S}$ | $e\,x=64Ke(L/\gamma)A_{\mathrm S}$, the first row of the [ROHF plan](mp2.md#rohf-budgets) |
| $E_{\mathrm{SS}}$, $E_{\mathrm{OS}}$ | 0, exact zeros |
| $E_{\mathrm{rc}}-E_{\mathrm{raw}}$, and with the same number $\sum\lvert2zg\rvert$ | $e\,x+w\,\delta z$, $\delta z=N_A\,[\sigma+e\,(\max x_y+x_A\max\lvert\hat z\rvert)]$: step 9 of part B2. $\max x_y$ is `right_hand_side`, $x_A$ `matrix_norm`, $\sigma$ the residual of the run formed as in part B. The errors of the single terms are added there, and an absolute value changes by no more than its argument |
| $E_{\mathrm{raw}}$ | $b(E_1)+b(E_2)+b(E_{\mathrm{nuc}})+b(E_{\mathrm S})+8eS$ |
| $E_{\mathrm{rc}}$ and $S$ | That of $E_{\mathrm{raw}}$ plus $b(E_{\mathrm{rc}}-E_{\mathrm{raw}})$, for each of the two |
| $S$ against the sum, with guard digits, of the magnitudes that the test build logs | $8eS$ |

- *The term $8eS$.* The sums have at most nine addends, three of them terms of the correction. Eight additions in any order and grouping are wrong by at most $4eS$ to first order; twice this covers the higher orders. $S$ is that of the file.
- *What they can see.* In binary32 $b(E_{\mathrm{rc}}-E_{\mathrm{raw}})$ is 0.5 and 0.9 hartree at the `turned` determinants with $\sigma=0$, far above the correction itself: only a gross fault is seen. In binary64 it is at most $1.7\cdot10^{-9}$ and $b(S)$ at most $1.9\cdot10^{-9}$, against the $8\cdot10^{-5}$ between both forms of $S$. The row with the log sees this difference in binary32 too, where $8eS=6.8\cdot10^{-6}$. $E_{\mathrm S}$ of the solutions is below its binary32 budgets of $2\cdot10^{-8}$ and $1\cdot10^{-8}$; in binary64 these are below $3\cdot10^{-17}$. $S$ at the second solution does not see in binary64 that $E_{\mathrm S}$ is missing, $1.5\cdot10^{-10}$ against $1.2\cdot10^{-10}$.
- They are scales of first order, as in part B2, and no certified bounds.

<a id="path-bits"></a>
**Equal outputs across two commits.** The *same* old input is run with the build before and the build after, for all inputs of `regressions/` and `samples/`, inputs that are refused and restarts included; then `"none"` is added for the two programs on the **new** build only, since the old one refuses the key, and compared with the run without it. Fixed are paths, compiler and options, linear algebra library, scalar context and threads. Compared are all fields with their order and the spelling of numbers, diagnostics, echo, warnings, errors, exit status, standard error and the bytes of all side-car files. Left out are only version, `source_revision`, `started` and `wall_time`, and in the second comparison the echo of the added key.

<a id="path-lines"></a>
**Lines of 21 points.** Those of the [M5 calibration](../../tools/reference/optimization-energy-noise.py): `water-rhf-sto3g`, `oh-uhf-sto3g` and `nh2-uhf-631g`, the last one with UHF and, with the method changed, with ROHF. Coordinates $r_0+jd/1024$, $j=0,\dots,20$, exact in every type, symmetry off, core start at every point.

- *Values.* Each printed energy is the number of its type: the decimal text is read back in this type and then as an exact fraction. $E$ and the exact gradient come from MPFR(512) with the thresholds of the [energy differences](#energy-differences-c). There $E_{\mathrm{raw}}$ is $E$; it differs from $E_{\mathrm{rc}}$ in first order of residuals that are of the order $10^{-120}$; the difference is measured and must lie below $10^{-100}$ hartree. $\varepsilon_E$ is formed with $S$ of the first point, as in M5.
- *Same state, at each point:* retained rank, occupied numbers, frozen columns by overlap, $c$ and $\mu$ of each spin against the MPFR run at the same point and between neighbours, gaps at the cuts. A point that fails makes the line invalid **before** a difference is formed; the line is replaced by another one with recorded reasons or the owner decides. An observation of the response is no certificate of a branch.
- OH has the zero mode of an axial radical. Its rows count for the acceptance, but its ratios are reported apart and enter no constant, as in [part C](#calibration-c).

<a id="path-roots"></a>
**Bond lengths.** The bond lies on the $z$ axis, H or O fixed at the origin; the end force is then the only component and equals $\mathrm dE/\mathrm dR$ up to its sign. $R^{\ast}$ is the zero of $\delta(h/2)$ of the [energy differences](#energy-differences-c) of $E_{\mathrm{raw}}$ in MPFR(512), found by bisection to $10^{-20}$ bohr between 1.2 and 1.6 bohr for H2 and between 1.6 and 2.2 bohr for OH. The signs at both ends must differ, from minus to plus.
$k$ is $\delta_2(h/2)$, below, at $R^{\ast}$, for the displacement along the axis, and must be positive. The limit $B=1.1\,(\tau_{F,\max}+10^{-8})/k$ is fixed once with it. $\delta_2(h/2)$ at $R^{\ast}\pm B$ is recorded and must be positive too; it does not enlarge $B$. The factor 1.1 is empirical and no bound of the slope. The optimized point, every point of the bisection and every displaced point of the energies fulfil the conditions on the state above, with the checks of rank, spin, overlap and cut. A case that misses one has no result; it is replaced, or the owner decides.

<a id="path-optimizations"></a>
**Optimizations for the projected gradient and for the outside comparison.** They have no constraint and symmetry off, default thresholds, one frozen orbital for water and OH and none for NH2. Every comparison takes the printed final geometry in its axes, the same occupied branch and the same frozen sets; the projected reference gradient has the MPFR(512) thresholds of [part C](#energy-differences-c).

<a id="second-differences-e"></a>
**Second differences.** $E_m=E_{\mathrm{raw}}(r_0+m\,h\,d)$, $m=0,\pm1,\pm2$, and $\delta_2(h)=[-E_2+16E_1-30E_0+16E_{-1}-E_{-2}]/12h^2$ with $h=2^{-40}$, $2^{-41}$ bohr. A mixed element is $\tfrac14[\delta_2$ along $e_j+e_k$ minus $\delta_2$ along $e_j-e_k]$, each with the step $h$ in both coordinates. Energies of the production program in MPFR(512) with the thresholds, records and the noise rule of part C.

- *Noise.* The absolute coefficients add up to $\tfrac{16}3$, for a mixed element to at most $\tfrac83$. With this factor, divided by the square of the step **used**, $h^2$ and $(h/2)^2$, the rounding $64Ke\max\lvert E\rvert$ and the residual $\max\lvert E_{\mathrm{rc}}-E_{\mathrm{raw}}\rvert$ must each lie below $10^{-30}$. The second number needs a response calculation. It is made in a run of its own that supplies nothing else: the energies that are differentiated come from `mahoqc-mp2` and contain no gradient, response or density. This is an independent way of differentiation and no independent energy.
- *Error on the side of the program.* With the default step $H$ and errors of the gradient components up to $b$ an element is wrong by at most $b/H+\tfrac16H^2\max\lvert\partial^3g\rvert$, and the average of two elements by the average of both bounds. $\varepsilon_g/H$ and $H^2$ are of the order $10^{-38}$ here, a scale and no bound near a singular response matrix. The Hessian is therefore made again with thresholds smaller by $2^{-10}$, and with $2H$; both changes are recorded.
- $10^{-30}$ is a **fixed empirical target**. If a case misses it, the cause is shown and the owner decides; it is not raised.

The masses, projection and spectrum are those of M5 and are not tested again.

<a id="gate-tests"></a>
<a id="synthetic-gates"></a>
### Tests of the gates and the optimizer

Synthetic providers in the modules `frequencies` and `optimization`, whose code does not change: a polynomial surface of degree four in two atoms with planted errors of energies and gradients. Default step $h$, $c_{\mathrm S}=c_{\mathrm R}=1/\mathrm{bohr}$ and $S=1$ hartree where nothing else is said. In binary64 with $e=2^{-52}$ then $\varepsilon_E=16e$, $\varepsilon_g=16e^{3/4}$ and $h\varepsilon_g=32e$. Coefficients are chosen so that rounding is below $2^{-12}\varepsilon_E$. The first five rows run in each working type; *Raw against corrected*, *Noise* and the cases of the optimizer are for binary64.

`check_pair` of `frequencies` reports one ratio when it refuses, and the maxima over all coordinates when it does not. The test build therefore gets an observer directly after both ratios are formed and before the refusal, without any change of the production arithmetic or output. **Both** ratios of the coordinate under test are compared there, on success and on refusal, with those of the exact polynomial, absolute error $2^{-12}$. On success the returned maxima over the coordinates are checked too, on refusal the gate that is named and its ratio. "Just below" and "just above" mean a residual of $1-2^{-10}$ and $1+2^{-6}$ times the limit. For the optimizer the signed ratio of a resolved row is compared with its stated value within $2^{-12}$; an unresolved row must have null.

| Case, errors at $r_0+h$, $r_0$, $r_0-h$ | Expected |
| --- | --- |
| *Slope.* Parabola; energies $+\varepsilon_a,0,-\varepsilon_a$, gradients $-\varepsilon_b$ at all three, $\varepsilon_a=2(1-2^{-10})\varepsilon_E$, $\varepsilon_b=2(1-2^{-10})\varepsilon_g$; the same with all signs changed | Passed, ratio $1-2^{-10}$ |
| The same with $\varepsilon_a=2(1+2^{-6})\varepsilon_E$ | Slope refused |
| *Slope with $\hat t\ne0$.* The surface has a third derivative, small enough that the curvature gate passes; energy error at $r_0+h$ alone, just below and just above the whole gate | Passed; refused |
| *Curvature.* Energies $+\varepsilon_a,-\varepsilon_a,+\varepsilon_a$, gradients $-\varepsilon_b,0,+\varepsilon_b$, with the values of the first row | Passed, with the smaller ratio that belongs to $8\varepsilon_E+2h\varepsilon_g$ |
| Energies $+x,-x,+x$, exact gradients, $4x$ just below and just above $16\varepsilon_E+4h\varepsilon_g+\tfrac14K_4h^4$ | Passed; **curvature** refused with a slope residual of zero |
| *Raw against corrected.* First row with $\varepsilon_a=kr$, $k=\tfrac1{10}$, $r=\tau_{\mathrm S}$, $\varepsilon_b=2(1-2^{-10})\varepsilon_g$, $S=169$ hartree; with $\varepsilon_a=2r^2$ | Refused; passed |
| *Noise.* First row, provider with $\tau_{\mathrm S}$ in place of $\varepsilon_g$ | Slope refused. With exact energies the fault stays unseen |

The raw case shows what the correction is for with the sizes of the [derivation](../derivations/gradients/correlated-paths.md#pth-eq-104); it is no statement on a molecule.

- *Ratio.* A quadratic surface whose model is exact, $\Delta E=\Delta m=-\tfrac32\varepsilon_E$ for the first step: with the initial Hessian scale as curvature $\kappa$ along the only direction the gradient of the start is $\sqrt{3\kappa\varepsilon_E}$; the trust radius is above the step and both force thresholds are set to the noise of the provider; the test verifies that the force tests fail for the projected gradient of the start, so that the step is taken. The case is a stretch of two atoms along their axis with the unit direction $(-1,1)/\sqrt2$, $\kappa=\tfrac12$ hartree/bohr² and at most 100 evaluations. Both displacement thresholds equal the norm of the step; a threshold above four times the step is not possible, since the optimizer would then end the run with a collapsed radius and return no rows. Error $+x$ at the trial and $-x$ at the start point. $x=\varepsilon_E$: ratio $-\tfrac13$, refused, radius a quarter of the step. $x=\tfrac18\varepsilon_E$: ratio $\tfrac56$, accepted. All later evaluations are exact, so that the run ends. The **row** of this step is looked at and not whether the run converges.
- *Unresolved step.* $\lvert\Delta m\rvert\le\varepsilon_E$, no ratio is formed. Accepted once for each of the two reasons alone: the trial gradient has no positive component along the step although it is longer, and it is not longer although it has one. Refused if it is longer and has one. Raw and corrected energies alike.
- *Noise in the four places,* each asserted directly and not through a run: `gradient_noise` of the provider returned by `make_optimization_provider` and by `make_frequencies_provider` equals $\varepsilon_g$; the default force thresholds are raised to it; a requested one below it is refused and one equal to it accepted. No run finds a fault in the first of these.

<a id="tests-e"></a>
### Tests of the evaluator and the programs

- *Both paths.* A counter in the test build: the function is called once for every evaluation, the first included. A provider whose first point lacks the correlation part is refused by the slope gate or found by the bit comparison.
- *Exchange.* Hand-made start sets handed to the evaluator at a geometry of a real molecule (water with one and with **two** frozen orbitals; OH; NH2 as ROHF, for alpha and for beta alone): the two frozen orbitals permuted and turned among themselves, no effect; frozen and active exchanged with an unchanged whole space, error in both programs with spin, value and prefix; an active orbital replaced by a virtual one, no exchange, warning in the optimizer and error in the Hessian as in M5; both together, the exchange is reported; no frozen orbital and all frozen, no measure; a cut in one spin only; each of the two one-sided cases. The numeric decision gets numbers just below, equal to and just above the limit; a molecule is not asked to hit equality. The error comes before any amplitude: counted.
- *A real exchange.* A path of a molecule on which the levels at the cut cross is searched among diatomics with two atoms of similar core levels; a run across it is recorded. If none is found this is stated, and the hand-made cases stand alone.
- *Start after a refused trial.* A surface or trust radius that forces one refusal: orbitals **and** sets of the next evaluation are those of the accepted point, compared bit for bit; on success the final record is compared with the evaluation named by `final_evaluation_number`.
- *Noise at the thresholds,* in the program: default force thresholds below $\varepsilon_g$, reached by the constants of the test build, are raised and echoed; the refusal names value and key.
- *Diagnostics.* The test build logs the terms of the correction before they are summed; the returned $S$ is checked against its formula, with a case that has nonzero terms of opposite signs. Rows and maxima against a log of every evaluation written by the test build; maxima leave out evaluation 1; members null where stated. The first call and the provider's copy of the function write into one store: evaluation 1 is in the log of the rows. The number of live **matrix** records after ten evaluations equals that after two; histories, rows and the trajectory grow. Directly after a refusal the record of the accepted point that was kept is looked at through the test hook, and the next `start` is compared with it. On success the final record, thresholds and flags are those of `final_evaluation_number`; at the limit of evaluations and after a collapse of the radius there is an error and no results.
- *Failures.* SCF, reference, cut, response, density check and memory at a later point, by planted faults: kind, location, prefix, exit status, no file. The memory minimum for displaced points refused before any amplitude of the reference, with its text; a limit below both minima gives the refusal of the own plan. No error of the input has a prefix, and no message has two.
- *Runs.* RHF, UHF, ROHF, each with and without a core: optimization of water, OH, NH2; frequencies of water, OH, NH2 at the optimized geometry; symmetry on, off, subgroup; a molecule with a dropped mode: a run that keeps its rank, and one that is refused because the rank changes. All checks of M5 on these programs with MP2: projection of external motions, asymmetry, symmetry defect, nonstationary geometry with its warning.
- *Acetylene,* cc-pVDZ, RHF, one stencil of 24 displaced points in binary64 with a core of two, label `long`: passes. It was refused before the [metric step](../design/linear-algebra.md#metric-orthonormality).
- *Broken symmetry.* A radical whose ROHF solution can lower its symmetry at displaced points (Li3 of [part B2](#part-b2), and NO2 in 6-31G): what the SCF does, which gate reacts and what the frequencies are is **recorded**. No outcome is a condition: the gates find large changes only.
- *Observations.* Planted in the test build: at the final or reference point only, at a refused trial only, at a displaced point only, both kinds, none. Warnings with the texts for a path, the flags of the final point or reference and the counts, each as planted.
- *Singular response.* Optimization and frequencies of OH: bond length and stretching frequency, and which observations were made, recorded; none is required, since a null direction need not be visited. The relaxed density is not looked at. H2 with UHF near its instability: gates and errors recorded apart, no constant fitted.
- *Keys.* Each key of the [table](../design/mp2-gradients.md#paths) and each conflict, for `correlation` absent, `"none"`, `"mp2"`, another string and another type; without `"mp2"` the texts and locations of today for `mp2`, `mp2_gradient` and `mp2_response`, also if their values have a wrong type; `mp2_gradient.density` refused, also as an empty object.
- *Echo and replay* with `"mp2"`: `correlation` and the defaults are there, `density` is not, and the echo is accepted by the program and gives equal bits; restarts from a file and from the archived guess; an output of each of the two programs refused as restart. The harness finds a missing, an additional and a wrong member in each new place.

*Outside evidence*, documented user interface of PySCF 2.15.1, settings of [part C](#rohf-forces-external), RHF water and UHF OH in 6-31G with one frozen orbital each, binary64. The geometries are the final ones of the [optimizations of this part](#path-optimizations), in the axes of MahoQC; convergence settings are those of the RHF and UHF **gradients** of part C, not those of its ROHF energies. For every point convergence, and at the reference the agreement of reference and total energies within $10^{-9}$ hartree, are recorded; a point that has not converged is computed again and never used. If an observable is not available through the documented interface, or an energy shows another state, the owner is asked and nothing is replaced. (1) Hessian: central differences of its MP2 gradients at the same reference geometry, step (the default of `mahoqc-frequencies` in binary64) and frozen number as MahoQC, without symmetry; the branch is checked at every displaced point and not only by the energies at the reference, a change of it makes the stencil invalid and is recorded for the decision of the owner; brought to frequencies by the masses and the projection of MahoQC. Limits of [M5](gradients.md#black-box-comparison-plan): $10^{-7}$ hartree/bohr² for each element, $10^{-2}$ cm⁻¹ above 100 cm⁻¹.
(2) Its MP2 gradient at the final geometry of each optimization: every component below $\tau_{F,\max}+10^{-8}$ hartree/bohr. ROHF has no outside comparison of frequencies; its forces have that of part C. Published frequencies of Li3 ([Lauderdale et al. (1992)](../references/bibliography.md#lauderdale-1992), pp. 6616, 6617, table XIV, at the geometry of table XII) are additional information without effect on the acceptance.

<a id="calibration-e"></a>
**Open calibrations of part E,** recorded with all numbers: (1) $c_{\mathrm S}$ and $c_{\mathrm R}$ of part C repeated over all points of one optimization and one stencil for each reference, water (RHF) and NH2 (UHF, ROHF), with dropped modes and cores; the larger values are taken. OH is recorded apart and not fitted. (2) $\lvert E_{\mathrm{raw}}-E_{\mathrm{rc}}\rvert/\varepsilon_E$ over the same points. (3) Largest slope and curvature ratios, with a frozen core and without, against those of M5. (4) $\mu$ and $c$ over all points. (5) Time of a stencil. No factor of M5 is changed by them.

### Mutations of the code, part E

| Fault | Found by |
| --- | --- |
| Method called after the later SCF only; first point with $E_{\mathrm{raw}}$ | Counter; bit comparison with part D; slope gate |
| $E_{\mathrm{raw}}$ handed to `optimization` or `frequencies`; $E_{\mathrm{rc}}$ printed as `mp2_total` | Comparison of the rows with the log; bit comparison with `mahoqc-mp2` |
| $\tau_{\mathrm S}$ left in one of the four places | The direct assertion for this place; no run finds it in `make_optimization_provider` |
| Function copied with a store of its own; `start` taken as `number` minus one | Diagnostics; start after a refused trial |
| Longer key lists used without `"mp2"`, or in one of both reads only; `density` put into the echo; `correlation` lost in it | Keys; echo and replay |
| Warning of a displaced point reported as a statement on the reference | Observations |
| MP2 parts left out of $S$ | Log against the formula |
| Mixing from the overlap of the sets with themselves; one cross block only | Loss to the virtual space; one-sided case |
| Two calls of `carry_orbitals` for the two sets; closed orbitals first for the sets of ROHF alpha | Fixture |
| Frozen set taken as the first columns; SCF columns for ROHF | Fixture |
| Sets of the refused trial used as start; kept record of the accepted point overwritten by the refused trial | Start after a refused trial; diagnostics directly after the refusal |
| Exchange tested after `continuity`, reported as a warning, or for alpha only | Exchange tests |
| Maxima including evaluation 1; records of released evaluations read | Diagnostics |
| Prefix or location of an error lost | Failures |
| A line of the Hartree–Fock path changed | Bit comparison over all inputs |

<a id="visible-e"></a>
*What the fixture sees.* Number of the 22 models with a cut and a full rank in which a fault changes $\mu^2$ or $c^2$ of a spin by more than four budgets, in binary32 and in binary64. The last column names the spins for which $\mu>1/\sqrt2$ alone is decided otherwise, alpha or RHF if nothing else is said, before the order of the errors. It says nothing about the test of `continuity`: $c$ from the sets, for example, changes that one for `table-exchange`. A fault that a model cannot have, such as the list of the other spin for RHF, is left out there.

| Fault | binary32 | binary64 | Exchange decided otherwise |
| --- | ---: | ---: | --- |
| Block frozen–active alone | 9 | 10 | `one-sided-frozen`, `uhf-one-sided` (beta) |
| Block active–frozen alone | 6 | 7 | `table-both`, `uhf-one-sided`, `rohf-alpha-exchanged` |
| Mixing from the overlaps of the sets with themselves | 11 | 12 | `table-loss`, `rohf-one-open`, `rohf-two-open`, `rohf-alpha-exchanged` (beta) |
| Two calls of `carry_orbitals` | 22 | 22 | `limit-below`, `sets`, `sets-turned`, `uhf-unequal-cores`, `uhf-no-beta`, `rhf-stretched`, `rohf-one-open`, `rohf-beta-exchanged` |
| Frozen orbitals first | 21 | 22 | `limit-below`, `sets`, `sets-turned`, `rhf-stretched`, `rohf-two-open`, `rohf-alpha-exchanged`, `rohf-beta-exchanged` |
| Closed orbitals first, ROHF alpha | 4 | 5 | `rohf-two-open`, `rohf-alpha-exchanged`, `rohf-beta-exchanged` |
| One column after the other | 21 | 22 | `limit-below`, `sets`, `sets-turned`, `rhf-stretched`, `rohf-two-open`, `rohf-alpha-exchanged`, `rohf-beta-exchanged` |
| Not orthonormalized | 22 | 22 | `sets`, `sets-turned`, `uhf-unequal-cores`, `rhf-stretched`, `rohf-one-open`, `rohf-beta-exchanged` |
| $\Pi_S$ left out | 6 | 9 | None |
| $S$ of the old geometry | 22 | 22 | `limit-below`, `uhf-unequal-cores`, `uhf-one-sided`, `uhf-beta-exchanged`, `uhf-beta-no-core`, `rhf-stretched`, `rohf-one-open`, `rohf-one-open` (beta), `rohf-two-open`, `rohf-beta-exchanged` |
| Polar factor in the unit metric | 21 | 22 | `limit-below`, `uhf-unequal-cores`, `uhf-one-sided`, `uhf-beta-no-core`, `uhf-no-beta`, `rhf-stretched`, `rohf-two-open`, `rohf-alpha-exchanged` (beta) |
| First columns taken as the frozen ones | 9 | 9 | `sets-turned`, `uhf-beta-exchanged` (beta), `uhf-alpha-exchanged`, `uhf-beta-no-core`, `rohf-one-open`, `rohf-one-open` (beta), `rohf-two-open`, `rohf-beta-exchanged` (beta) |
| Old column numbers at the new geometry | 9 | 9 | `sets-turned`, `uhf-unequal-cores`, `uhf-unequal-cores` (beta), `uhf-beta-exchanged` (beta), `uhf-alpha-exchanged`, `uhf-beta-no-core`, `uhf-no-beta`, `rohf-one-open`, `rohf-one-open` (beta), `rohf-two-open`, `rohf-beta-exchanged` (beta) |
| Column numbers of the other spin | 6 | 6 | `uhf-unequal-cores`, `uhf-beta-exchanged`, `uhf-beta-exchanged` (beta), `uhf-alpha-exchanged`, `rohf-two-open`, `rohf-beta-exchanged`, `rohf-beta-exchanged` (beta) |
| SCF columns for ROHF | 4 | 5 | `rohf-one-open`, `rohf-one-open` (beta), `rohf-two-open`, `rohf-alpha-exchanged` |
| Frobenius norm | 5 | 5 | None |
| Largest element | 7 | 9 | `rohf-alpha-exchanged` |
| Smallest singular value | 5 | 5 | `uhf-one-sided`, `uhf-one-sided` (beta) |
| $c$ from the sets and not from the whole space | 16 | 17 | None |
| $c$ from the diagonal | 16 | 17 | None |

- *A limit off by a little.* The limit for $\mu^2$ moved up or down by $2^{-9}$ is seen by `limit-above` or by `limit-below`, by one of them each. Moved down by exactly $2^{-10}$ it equals $\mu^2$ of `limit-below`, and nothing is seen. Equality is tested with [numbers](#tests-e) and not with rounded orbitals.
- *Two calls* find no loss of rank in `lost-together`, where only both sets together lose it. It is the only model for this.
- $\Pi_S$ left out changes no exchange and is seen by dropped modes alone. The largest element in place of the norm changes one for `rohf-alpha-exchanged` alone, the smallest singular value for `uhf-one-sided` alone.
- A decision for alpha alone is seen by `uhf-beta-exchanged` and `rohf-beta-exchanged`.

<a id="needed-e"></a>
*What the C++ test needs.*

- *Models that must not be left out:* `table-both` and `one-sided-frozen` or `uhf-one-sided`; `table-loss`; `limit-above`, `limit-below`; the four `rohf-...`; `sets-turned`; `lost-active`, `lost-together`; `uhf-beta-no-core`, `uhf-beta-all-frozen`, `uhf-no-beta`; `uhf-beta-exchanged`.
- *The production code selects the columns itself.* "Frozen set taken as the first columns" and "SCF columns for ROHF" are faults of the code that **makes** the sets. The test gives it the orbitals and the lists of the file and compares what it hands over. A test that picks the columns itself cannot see them. In the path the frozen orbital is the first column, so that the path alone does not show the first fault.
- *Tests of $S$ need the `turned` determinants.* At the solutions all terms of the correction are zero and $E_{\mathrm S}$ is tiny. The test hands the `turned` ones to the library below the checks of the reference, which refuse them; they are no converged SCF.
- *$\mu$ of the path only in the wider types.* $\mu^2=9.7\cdot10^{-4}$ is below its binary32 budget of $9.0\cdot10^{-3}$; in binary32 zero would pass.
- *Tests of their own:* equality at the limit, choice of the frozen orbitals by energy, order of the errors, start after a refused trial, lifetime of the sets, real optimizations and frequencies.

<a id="part-e-results"></a>
### Part E, step 1: results (2026-12-29)

The [evaluator with a method](../design/mp2-gradients.md#path-evaluator), the [common function](../../apps/common/mp2_path.hpp) and the store of the diagnostics, written by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. No program called them before [step 2](#part-e-step-2). No budget, factor or tolerance of the plan was changed, and no source or fixture of the verifier. The host is an AMD processor, shared with other work.

*Left to [step 2](../design/mp2-gradients.md#paths):* every row of the plan that needs an input key or an output, among them the two places of the noise in `apps/optimize`, the prefix of evaluation 1, exit status and files after an error, the texts of the warnings in an output, the limit of evaluations and a collapsed radius with their files, the warnings on stability, the comparison of a program with `mahoqc-mp2-gradient`, and the [synthetic gates](#synthetic-gates). *To step 3:* lines, bond lengths, second differences, calibrations, long runs, broken symmetry, singular response, the outside comparison.

| Test | What it does |
| --- | --- |
| `mp2-path-sets-*`, [source](../../apps/common/tests/test_orbital_sets.cpp) | All 25 models of the fixture in four types and 512 bits. The orbitals and lists of the file are handed over in a reference made by hand; the code of the program takes the columns that the lists name, carries the sets, measures the mixing and forms $c$ with the function of the evaluator. Which orbitals are frozen is not decided there: the tests of `posthf` have the choice by energy. The two lost ranks, the decision, the spin and the text of each exchange, the limit with the numbers just below, equal and just above |
| `mp2-path-energies-*`, [source](../../apps/common/tests/test_mp2_path_energies.cpp) | The four determinants of the path in the same types. The reference is made from the numbers of the file in place of the one that would be tested; from the plan on it is the function of the path itself, with energy, densities, checks, response and contraction. $U^{\sigma}$ is formed exactly from the texts and rounded once |
| `mp2-path-turns-*`, [source](../../apps/common/tests/test_path_turns.py) | The 40 elements of $U^{\sigma}$ that this test supplies, in each type, against fractions |
| `mp2-path-points-*`, [source of this and the following](../../apps/common/tests/test_mp2_path.cpp) | Water with 0, 1, 2, 3 and all 5 orbitals frozen; OH (UHF), NH2 and the cation of H4 (ROHF, one dropped mode); LiH+ (UHF, ROHF) with a cut in alpha alone. Evaluations 1 and 2 against `mp2_gradient_run` with the SCF that the evaluator found, equal bits; against a calculation of its own; the row; $S$ against its formula, the magnitudes in it against terms formed once more. Evaluation 1 is the one that the evaluator returned |
| `mp2-path-limiting-*` | $c$ for LiH+ from starts turned by hand, limited by alpha and by beta (UHF), by all occupied and by the closed orbitals (ROHF) |
| `mp2-path-exchange-*`, `mp2-path-swapped-*`, `mp2-path-one-sided-*` | Water with one and two frozen orbitals, OH, NH2: turns inside the sets; exchange in each spin alone and in both; each block alone; a loss to the virtual space; both together. No amplitude is calculated before the error. LiH through `optimize` and `finite_difference_hessian`: the prefix, once; warning and error of a loss |
| `mp2-path-refused-*` | A trial that is refused by hand, then the next one: equal bits with a run that never saw the refused trial; guess, sets, start, and the kept record directly after the refusal. Water, OH, NH2, LiH+ |
| `mp2-path-store-*` | Two complete records after two and after ten evaluations, and no other evaluation is a start; maxima without evaluation 1, the largest mixing from either spin, zero apart from none; planted observations at the first point, a refused trial, the last point, both kinds, none, with the two texts written out; the noise of both providers and that of a run without a method, which makes no call for one |
| `mp2-path-observed-*` | H2 through both drivers: an observation at a refused trial alone, the final point alone, the reference alone, a displaced point alone |
| `mp2-path-failures-*` | A planted failure in SCF, reference, memory, energy, densities, density check, response, contraction and in $S$, which becomes infinite, at a later point: kind, location, last call; the same through `optimize` and `finite_difference_hessian`, with one prefix; two at once; both sets that lose a rank together, before an SCF that would fail; the exchange between plan and energy; a changed rank and a core that cannot be separated; incomplete settings; returned sets that do not fit |
| `mp2-path-symmetry-*` | Water (RHF) and NH2 (ROHF) in C2v at both points; the memory of displaced points for these and NH2 (UHF) |
| `mp2-path-optimization-*`, `mp2-path-hessian-*` | LiH and NH2 (UHF, ROHF) from a step that is much too long, one to four refused trials; the record of the final evaluation. Hessians of the same and of water with a symmetric reference; a reference without the correlation part is refused by the gates |

*In every later evaluation* of these tests, those of both drivers included, the test compares: the guess of the SCF and the carried sets with those made from the orbitals of the start, bit for bit; $\mu^2$ of each spin in the row and $c^2$ of the returned number with values that it [calculates for itself](../../apps/common/tests/mp2_path_run.hpp), within the budget of the first row of the [plan](#budgets-e), formed for the molecule; and the number of SCF steps. Of a Hessian the smallest $c$ is compared, which is what the driver returns.

*Faults, observations and the log of the calls* are planted where the common function and the evaluator call the library, by [replacing the names](../../apps/common/tests/mp2_path_faults.hpp) in the test alone; for this the test [compiles the source of the evaluator](../../apps/common/tests/mp2_path_evaluator.hpp) itself.
The log pins the order of the design: sets carried, SCF, reference, mixing, exchange, energy, densities, response, contraction, $c$, each once. That $c$ comes after the function cannot be seen in a result: $c$ is a returned number, and an exchange ends the evaluation before anybody compares it. The test pins it all the same, because the design fixes it and a refused step then costs nothing more.

**What did not change.** Old and new Release build with five types, all inputs of `regressions/` and `samples/`: 388 runs, 1,356 binary files, no difference in output, files, exit status and standard error but for revision, version, start and wall time. Of these 98 are `mahoqc-mp2-gradient` with order two and all six files on the inputs of `mahoqc-mp2` in four types, 21 of them with an error in both builds. 619 more inputs, 562 of them refused, for eleven programs: no difference.

**Budgets.** Largest share over the kernels Haswell, Zen, Sandybridge, Nehalem and Prescott and, in the binary types, both compilers; with MPFR on the host alone.

| Comparison | binary32 | binary64 | binary128 | 256 bits | 512 bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| $\mu^2$ of each spin | 6.9e-4 | 6.9e-4 | 8.1e-4 | 5.7e-4 | 3.6e-4 |
| $c^2$ of each spin | 8.7e-4 | 8.1e-4 | 6.2e-4 | 8.5e-4 | 8.5e-4 |
| $c^2$ of the smaller one, for ROHF from the common orbitals | 8.5e-4 | 5.8e-4 | 5.7e-4 | 8.5e-4 | 8.5e-4 |
| Path: $E_1$, $E_2$ | 3.3e-4 | 2.0e-4 | 3.3e-4 | 4.9e-4 | 2.1e-4 |
| $E_{\mathrm S}$ | 9.4e-6 | 9.4e-6 | 9.4e-6 | 6.1e-8 | 9.4e-6 |
| $E_{\mathrm{rc}}-E_{\mathrm{raw}}$ and $\sum\lvert2zg\rvert$ | 1.6e-7 | 9.2e-6 | 1.0e-5 | 6.3e-6 | 1.0e-5 |
| $E_{\mathrm{raw}}$, $E_{\mathrm{rc}}$, $S$ | 4.2e-5 | 3.5e-5 | 3.2e-5 | 4.2e-5 | 2.3e-5 |
| $S$ against the terms that are logged | 3.5e-2 | 6.6e-2 | 5.8e-2 | 3.1e-2 | 8.8e-2 |
| Molecules: $\mu^2$ of each spin and the largest one | 8.1e-5 | 9.2e-5 | 5.5e-5 | 3.5e-5 | |
| Molecules: $c^2$ | 6.1e-3 | 5.9e-3 | 6.2e-3 | 7.1e-3 | |
| $\sum\lvert2zg\rvert$ of the models of parts B and B2 | 1.3e-5 | 3.5e-5 | 2.0e-5 | 1.2e-5 | 1.9e-5 |

**Margins.** No test depends on a check that is close to its limit. The largest quotient of a value and its limit over the same kernels, compilers and binary types. Recorded are metric, reduction, stationarity, gaps, density checks and covariance; other tests of the library, such as the convergence of SCF and response, are not among them:

| Molecule | Quotient | Check |
| --- | ---: | --- |
| H4+, ROHF | 0.18 | Reduction to semicanonical orbitals, binary128 |
| Water, RHF; with C2v | 0.11; 0.07 | Gap at the cut, binary32; metric |
| OH, UHF | 0.11 | Gap, binary32 |
| NH2, ROHF; with C2v | 0.08; 0.07 | Metric |
| NH2, UHF | 0.08 | Gap, binary32 |
| LiH, RHF; LiH+, ROHF; LiH+, UHF | 0.08; 0.08; 0.08 | Metric |
| H2; He2H+; He2 | 0.07; 0.06; 0.05 | Metric; gap at the cut, binary32; metric |
| Path of H4+ by hand | 0.04 | `energy_one` |

A calculation of its own at the second point differs by at most 0.042 of $4\varepsilon_g$ in a component and 0.031 of 16 times the threshold of the energy change. Exchanges that must be refused have $\mu\ge0.99$, steps by hand that must pass at most 0.04 and those of the optimizations at most 0.281. The slope ratios of the small Hessians reach 0.56 in binary64 and 0.67 in binary128. This is truncation and no rounding: for a smooth curve and exact values the ratio is $\tfrac{h^3}3$ over $\tfrac{h^3}2$, by [`PTH-EQ-004`](../formulation/gradients/correlated-paths.md#pth-eq-004). The curvature ratio reaches 0.024.

<a id="part-e-proton"></a>
**A real exchange.** Two helium atoms 8 bohr apart with a proton between them, one frozen orbital of two occupied ones: the frozen one belongs to the atom that is nearer to the proton. From $-0.5$ to $-0.4$ bohr from the middle $\mu=0.0076$. From $-0.4$ to $0.4$ bohr the evaluator refuses the step with $\mu=0.9955$, while $c=0.9973$ in the same step without a core: the whole occupied space hardly changes, and both orbitals exchange their character.
The levels at the cut do **not** cross. Their distance is 0.063 hartree at 0.4 bohr on either side and 0.0049 hartree in the middle; the reviewer found the same with a Hartree–Fock calculation of its own, and 0.0051 hartree at 0.01 bohr. The plan asks for a path on which they cross; an exchange over a finite step does not need it. This is a chain of three nuclei; no diatomic has been searched.

*Not covered:* the molecules with MPFR run in 256 bits only; optimizations and Hessians of three nuclei, and the refused trial of NH2, in the binary types only, for the time. The orbitals that the evaluator holds are not counted; that it can start from two evaluations only is tested. In binary32 $\mu^2$ of most small steps is below its budget, so that a zero is seen in the wider types alone.
*Runs.* The tests of this step, of the evaluator, the providers, `response_gradient`, the common function, both optimizing programs and the two gradient programs pass in the four configurations; so do 160 runs of the new programs and of both response fixtures under the five kernels in both Release builds. With sanitizers and all types no new test takes more than 20 s alone. A name of a part or a type that selects nothing is an error.
The magnitudes $\sum\lvert2zg\rvert$ are compared in the [response tests](../../modules/response_gradient/tests/test_rohf_response.cpp) too, with $z$ and $g$ of the fixtures; `rohf-residual` has eight unknowns and terms of both signs.

<a id="mutations-e-1"></a>
**Mutations.** 170 faults, one at a time in copies of the sources, binary32 and binary64, Clang: 90 of the author, 43 of the reviewer, and 37 of the judge for the checks that were added. All are found; the unchanged copy passes.

- *Of the [table](#visible-e) and the plan:* $E_{\mathrm{raw}}$ returned, or $E_{\mathrm{rc}}$ kept as `total`; $\tau_{\mathrm S}$ left in either provider; a store of its own in a copy; `start` taken as the number minus one, in three places; each part left out of $S$, and $\lvert\sum2zg\rvert$ in it; mixing from the sets with themselves, one block alone, two calls of `carry_orbitals`, one set carried before the other, first columns, SCF columns for ROHF; sets of the refused trial; the record of the accepted point released, or none; the exchange not refused, for alpha only, before the plan, after the energy or after the run; maxima with evaluation 1; warnings of one determinant.
- *Others:* equality as an exchange, the limit for $\mu^2$ moved by $2^{-9}$, metric left out, other norms; every member of a row and of the summary; the factors and the thresholds of $\varepsilon_g$; the tests of what must come together; the plan of the displaced points missing, always made, with the symmetry, or without its text; adaptation, defect, warnings or gradient of the total lost or taken from the reference.
- Only the fixture sees the first columns taken as frozen: in the molecules the frozen orbitals are the first ones. Two calls of `carry_orbitals` and either set carried first are seen by the fixture and by the values that the test calculates for the molecules. Only the `turned` determinants see from the number $S$ that the terms of the correction are missing in it or that $\lvert\sum2zg\rvert$ takes their place.
- *Of the reviewer.* Eighteen of its copies passed the tests of the author, although the text here said that every number of a row had been compared: $c$ set to 1 for UHF or ROHF, small mixings set to zero, the largest mixing of beta alone, scale, warnings, symmetry defect or orbitals of evaluation 1 changed on the way, the SCF steps of a later evaluation, sets carried after the SCF, $c$ formed before the function or twice, the magnitudes of ROHF with more than three unknowns lost, more frozen than active orbitals refused, the plan of displaced points for open shells. The same copies are found now.
- *Of the judge:* each space of $c$ left out or alone, and the largest number in place of the smallest; guess, second guess or labels from other orbitals; released orbitals kept; kind, location or prefix of an error changed; the scale not tested, or after the row is stored; the maximum over alpha alone, the smallest one, and a zero taken as none; one word changed in either text; the mixing of a closed shell solved twice; a call for a method where there is none; the turns of the path from factors that were rounded before.
- Of the 90, four faults were not found at first: warnings and symmetry defect taken from the reference part, and two tests of the arguments. A planted warning, a comparison of the defect and calls with wrong arguments were added, and all faults were run again.
- *Not tried here:* faults of the table that need a program (keys, echo, prefix of evaluation 1, warnings of a run), and a changed line of the Hartree–Fock path, for which the comparison of all outputs stands.

<a id="part-e-step-2"></a>
### Part E, step 2: the programs (2026-12-29)

`method.correlation: "mp2"` in `mahoqc-optimize` and `mahoqc-frequencies`: input, echo, output, errors, warnings, harness and manual pages, written by an AI agent, [reviewed by a second and corrected after a judgement by a third](#part-e-step-2-review); accepted by the owner on 2026-12-30. The [design](../design/mp2-gradients.md#made-with-the-programs-e) lists what it had left open. No budget, factor or tolerance of the plan was changed.

*Left to step 3:* the lines of 21 points, bond lengths, projected gradients in 512 bits, second differences, calibrations, acetylene, broken symmetry, the singular response, the outside comparison; all [made](#part-e-step-3) the same day.

<a id="part-e-step-2-tests"></a>
**Tests.** `mp2-optimize-executable-*` and `mp2-frequencies-executable-*`, one [source](../../apps/common/tests/test_path_programs.py) for both programs. Most molecules have one primitive for each shell, for the time with sanitizers; `runs` uses STO-3G. Successful outputs go through the checks of the [harness](../design/regression-harness.md#mp2-path-checks), except those with a restart guess, those with a planted noise and those of `runs`. A version of each program that is never installed plants faults and [logs](../../apps/common/tests/path_program_faults.hpp) every evaluation: after each call of the function it calls `mp2_gradient_run` once more for the same point and writes these numbers, the mixing from the eigenvalues of $\bigl(\begin{smallmatrix}0&M\\M^{T}&0\end{smallmatrix}\bigr)$ and $S$ from its parts. This shows that the numbers reach their places; it is no independent gradient.

| Mode | What it compares |
| --- | --- |
| `keys` | Without `"mp2"` the errors of `mp2`, `mp2_gradient` and `mp2_response` are those of any other unknown key, for ten kinds of `correlation`; with it wrong sections give kind, place and text of `mahoqc-mp2-gradient`; `density` is refused. Six other programs that read `method` refuse the key as unknown, `mahoqc-symmetry` refuses the section, and `mahoqc-system` and `mahoqc-integrals` succeed and echo it unread |
| `none` | `"none"` and no key: the same document and files but for the echo of the key |
| `first` | The first point, **equal bits**, signs of zeros included: `mp2`, energies, gradient, `mp2_gradient` with `gradient_terms`, common thresholds, and equal warnings, with `mahoqc-mp2-gradient`, and `mp2` with `mahoqc-mp2`. RHF, UHF, ROHF with and without a core, with symmetry, without, in a subgroup |
| `log` | Against the log: in the rows energies, corrections, response, flags, mixing, SCF steps, symmetry defect, forces and the start of each evaluation; the final point or reference; the largest values over the displaced points; $\varepsilon_E$; in binary64 the trajectory, the Hessian and both largest ratios of the gates. One refused trial at least in each optimization. The displacements, radius and ratio of a row are not compared here: they come from the optimizer of M5, which did not change |
| `special` | No unknowns, all electrons frozen, one electron with UHF and ROHF, a dropped mode: the same comparisons, and null where stated |
| `final` | The final point against `mahoqc-mp2-gradient` at the printed geometry, below |
| `replay`, `hostile` | The echo with its archived guess gives equal bits; an output is refused as restart; a German locale and other defaults of MPFR |
| `errors` | At evaluation 1 and 2 each planted failure and each pair of neighbours in the order of the table: kind, place, text, the prefix once, status 1, no file; errors of the input without prefix; exchange, lost branch, another rank; runs that end without a result |
| `observed` | Observations planted at the final point or reference, a refused trial or displaced point, evaluation 1: both texts, their order, flags, counts, and no number changed |
| `noise` | Both force thresholds just below and at $\varepsilon_g$; a default below a planted $\varepsilon_g$ raised, with an echo that the program accepts. The harness has the same rule for a raised default, which no output reaches: the default noise lies below both defaults |
| `memory` | The plan of the displaced points at the reference, one byte below and at the limit, before any amplitude; an optimization needs its own plan alone |
| `types` | binary32, binary128 and MPFR with 256 bits: `first` and `log`; in the wide types a neighbor of a default radius in the echo is refused |
| `runs` | Water, NH2 (UHF, ROHF) and OH, STO-3G, with and without a core: optimized with symmetry, without and in a subgroup, then the frequencies there. Energies within $10^{-11}$ hartree and wavenumbers within 0.05 cm⁻¹ of each other. In optimized builds only |
| `harness` | The members that MP2 adds to the final point or reference, to `displacements` and to three rows, but for `blocks`, removed, replaced and with one more beside them, for each method; then faults that one check alone sees |

*Gates and optimizer:* [`frequencies-gates`](../../modules/frequencies/tests/test_gates.cpp) and [`optimization-energy-errors`](../../modules/optimization/tests/test_energy_errors.cpp) are the tables of the [plan](#synthetic-gates), all rows. All ratios lie within $2^{-12}$ of the exact ones. The raw energy with an error of a tenth of $\tau_{\mathrm S}$ is refused with the ratio 1.21, the corrected one passes with 0.012. The observer in `check_pair` is a macro that is empty in the library: the object file is byte for byte the one of the commit before.

**Results.** Final point against `mahoqc-mp2-gradient` at the printed geometry, symmetry off, core guess, binary64: the same rank and frozen orbitals, and gradient components apart by at most $1.1\cdot10^{-11}$ hartree/bohr (NH2, UHF; the others below $2\cdot10^{-13}$), budget $2\cdot10^{-8}$. This compares two starts of one code and is no independent evidence for the gradient.

**What did not change.** Old and new Release build with five types over all inputs of `regressions/` and `samples/`: 388 runs, 1,356 binary files, no difference but for revision, version, start and wall time. 905 more inputs, 839 of them refused, for eleven programs: no difference.

**Margins.** 1,120 runs in the binary types under five kernels of OpenBLAS: none failed. The largest quotient of a check of the common function and its limit is 0.098 (metric); the slope ratios of the gates reach 0.55, which is truncation.

<a id="mutations-e-2"></a>
**Mutations.** 221 faults of the author in both programs, the harness and the two modules, those of the [table](#visible-e) that concern this step among them: 217 are found, some of them only after tests had been added. Two of the others change no number, and two checks of the harness are redundant.

<a id="part-e-step-2-review"></a>
**Review and corrections** (2026-12-29). Reviewer Pi, GPT 6.3 Astra; judge, who also made the corrections, Pi, Claude Opus 5.6, the model of the author, in another session. No human review, and no further review after the corrections. The reviewer formed Hessians, rows, mixings and largest values for RHF, UHF and ROHF from separate runs of `mahoqc-mp2-gradient` and found no wrong number and no fault of a program.

| Finding | Correction |
| --- | --- |
| The harness accepted a neighbor of a default of `optimization` in a wide type, which the program refuses as input, and stopped with an exception at some malformed outputs | Both values are rounded to the type and compared; malformed ones are refused |
| It no longer required `gradient_diagnostics` of `mahoqc-mp2-gradient` | Required; optional for a path only |
| It accepted null energies and gaps for RHF and UHF and a wrong number of displaced points | Refused |
| "Every other program refuses the key" was wrong for the two programs that hand `method` through | Design, test and this record corrected; the programs stay |
| Manual: floor of the forces with a loose SCF, meaning of the mixing, order of the warnings, order of the errors of the energy | Rewritten |
| This record claimed more than the tests do; equal bits were compared without the sign of a zero | Corrected; the sign is compared |

Each new check was left out or undone once in a copy, seven faults; all were found.

*Not covered:* optimizations with MPFR of more than two electrons; `runs` in Debug builds. The harness cannot know the size of a number that has no limit; the log does.

| Item before the code of part E | State |
| --- | --- |
| Notation, references | [Symbols](../formulation/notation.md#m10-path-notation); no new reference |
| Notes, derivation, formulation, IDs | [Notes](../notes/mp2/m10-mp2-gradients-notes.md#path-notes), [derivation](../derivations/gradients/correlated-paths.md), [formulation](../formulation/gradients/correlated-paths.md), [registry](../provenance/equation-id-registry.tsv) |
| Assumptions | [PTH-AS-001, 002](../derivations/gradients/correlated-paths.md#pth-as-001) and those of the parts before |
| Verification strategy, independent oracle | This part; the [verifier](#oracle-e) exists since 2026-12-29 |
| Manual | [Contents fixed](../design/mp2-gradients.md#paths-manual); [`mahoqc-optimize`](../manual/mahoqc-optimize.md#optimization-with-mp2) and [`mahoqc-frequencies`](../manual/mahoqc-frequencies.md#frequencies-with-mp2) changed with step 2 |
| Review of the documents | By an AI agent, 2026-12-27; findings judged and entered by another. No human review |
| Acceptance by the owner | 2026-12-30 |

Part E is accepted when every row is met or its failure is explained and decided, the calibrations and records are complete, the outside comparison has been run, both pages of the manual are complete and all M5 outputs are bit-identical. Regression cases and samples are in [part F](#part-f).

<a id="part-e-step-3"></a>
### Part E, step 3: comparisons and calibrations (2026-12-29)

Written by an AI agent (Pi, Claude Opus 5.6), [reviewed by a second (GPT 6.3 Astra) and corrected after a judgement by a third](#part-e-step-3-review); accepted by the owner on 2026-12-30. No production code, budget, limit or constant changed. Programs of `ea38bce`, GCC Release with all types, kernel Haswell.

**Every number of the [plan](#budgets-e) that has a limit in the table below is within it. One condition is missed:** the numbers of the [other program](#part-e-step-3-external) change by more than a tenth of the limits when its tolerances are tightened. This rule of [M5](gradients.md#black-box-comparison-plan) holds here too, since the M5 plan holds for all that part E does not name. The validator ends with status 1. Besides, both constants of the noise are exceeded in the [calibration](#part-e-step-3-calibrations). The owner has [decided](#part-e-step-3-decisions) on both.

<a id="part-e-step-3-decisions"></a>
**Owner decisions, 2026-12-30,** after the review and the corrections:

1. The [missed condition](#part-e-step-3-external) on tightening is accepted as an **exception for this comparison alone**. The rule and its limit stay, and so does status 1 of the tool.
2. The constants of the noise [stay 2 and 5](#part-e-step-3-constants), against the recommendation of the judge, 3 and 7.
3. The rows of [OH](#part-e-step-3-oh) with fixed occupations are accepted as additional evidence.
4. The eight [long tests](#part-e-step-3-tests) run in the weekly CI.

They concern these points only. The acceptance of optimization and frequencies with MP2, of the formulation and of the verifier remained open then.

[`mp2-path-checks.py`](../../tools/reference/mp2-path-checks.py) makes the internal comparisons and [`mp2-path-calibration.py`](../../tools/reference/mp2-path-calibration.py) the calibrations. Lengths in bohr, energies in hartree, their derivatives accordingly.

| Comparison | Case | Value | Limit |
| --- | --- | ---: | ---: |
| [Hessian](#second-differences-e), STO-3G, 256 bits, against second differences of $E_{\mathrm{raw}}$ with 512 bits; largest error of an element | H2, RHF, all 21 | 7.7e-39 | 1e-30 |
| | OH, UHF, one frozen, two rows | 7.5e-39 | 1e-30 |
| | NH2, ROHF, three rows | 3.8e-39 | 1e-30 |
| [Bond length](#path-roots), 6-31G, against the zero of the slope | H2, 1.393713077 | 2.4e-9 | 7.0e-7 |
| | OH, one frozen, 1.872556615 | 6.7e-8 | 6.0e-7 |
| [Projected gradient](#path-optimizations) with 512 bits at the final geometry, 6-31G | Water, RHF, one frozen | 7.2e-9 | 2.5e-7 |
| | NH2, ROHF | 6.9e-8 | 2.5e-7 |
| | OH, UHF, one frozen, [additional](#part-e-step-3-oh) | 6.4e-8 | 2.5e-7 |
| Final gradient against `mahoqc-mp2-gradient` there | Water; NH2; OH, additional | 3.8e-12; 8.7e-12; 4.0e-13 | 2e-8 |
| [Lines](#path-lines), half of the spread of $E_{\mathrm{rc}}-E$ over $2\varepsilon_E$: binary32; binary64; binary128 | Water and NH2, largest | 0.091; 0.12; 0.10 | 1 |
| | OH | 0.048; 0.052; 0.040 | 1 |
| Lines, error of a gradient component over $2\varepsilon_g$, the same types | Water and NH2, largest | 0.083; 0.043; 0.030 | 1 |
| | OH | 0.017; 0.0013; 0.019 | 1 |
| [Other program](#part-e-step-3-external), element of the Hessian | Water; OH | 2.9e-8; 3.6e-8 | 1e-7 |
| Wavenumbers, cm⁻¹ | Water; OH | 1.1e-4; 4.9e-6 | 1e-2 |
| Its gradient at the final geometry | Water; OH | 7.3e-9; 6.5e-8 | 2.5e-7 |
| **Its change on tightening,** tolerances of the plan: Hessian | Water; OH | **5.2e-7; 1.2e-6** | 1e-8 |

- *Second differences.* The errors are those of the default step $1.3\cdot10^{-19}$: with twice the step elements change by up to 2.3e-38, with thresholds smaller by $2^{-10}$ by at most 2.7e-46.
- *Lines.* $S$ leaves out $\sum\lvert2zg\rvert$, which no output has; with 512 bits it vanishes with the residual. The spread bounds the variation along a line and not the error itself, which the [calibration](#part-e-step-3-calibrations) has. For $E_{\mathrm{raw}}$ in binary128 the first number is 0.95, 1.9e3, 2.4e3 and 4.4e2 for water, OH and NH2 (UHF, ROHF): this is why the corrected energy is compared.
- *States.* All points of a comparison lie on one branch, tested before a difference is formed: rank, electrons, frozen orbitals and gaps are those asked for, $c$ and $\mu$ are measured against one center, and with bond lengths against the end of the optimization. On the lines $1-c$ and $\mu$ between a type and 512 bits are below 1e-6. NH2 is in $^2A_1$ in every row, the state of the default start, and not in the ground state.
- <a id="part-e-step-3-oh"></a>*OH leaves its state between two programs.* The optimization, symmetry off, ends in $^2\Pi$ with $E_{\mathrm{HF}}=-75.362664$. The default start at this geometry ends in $^2\Sigma^+$, $-75.209061$ ([known](scf.md#diis-higher-state) for OH), and the comparison **fails** there as another state. The runs at one geometry therefore fix the occupations of $^2\Pi$ in C2v. The plan asks for symmetry off and does not name this means, so that the rows of OH at its final geometry are **additional** and do not meet its literal conditions. [What a user can do](../manual/mahoqc-frequencies.md#state-of-an-open-shell).

<a id="part-e-step-3-external"></a>
**Other program.** [`compare-mp2-frequencies.py`](../../tools/blackbox/compare-mp2-frequencies.py), PySCF 2.15.1, 6-31G, one frozen orbital, at the final geometries above; what is read and how the basis functions are matched is that of [part D](#part-d-step-3).

```bash
<pyscf-venv>/bin/python -I tools/blackbox/compare-mp2-frequencies.py build/pi-full-release/bin WORK --jobs 4
```

Its Hessian comes from central differences of its gradients with the step of MahoQC, $2.4\cdot10^{-4}$ bohr. States come first: both energies of both programs agree within 2.2e-11 (first setting) and 2.1e-13 (the other two) hartree at the reference and at each of the 30 displaced points with every setting.

*The missed condition.* M5 asks that a number change by at most a tenth of its limit from the first to the second tolerances:

| Tolerances of energy (hartree) and orbital gradient | Hessian, water; OH | Wavenumbers, water; OH, cm⁻¹ |
| --- | ---: | ---: |
| *Limit* | 1e-8 | 1e-3 |
| $10^{-13}$, $10^{-9}$ to $10^{-14}$, $10^{-11}$: the pair of the plan | **5.2e-7; 1.2e-6** | **1.3e-3**; 5.6e-5 |
| $10^{-14}$, $10^{-11}$ to $10^{-14}$, $10^{-12}$ and up to 2000 cycles: added after the first result was seen | 3.4e-9; **1.4e-8** | 9.4e-6; 2.1e-7 |

The second row is an additional experiment and no substitute: it shows that the first setting is too loose for differences over this step. With the second and the third setting every element agrees with MahoQC within 5.1e-8. A Hessian of MahoQC itself from runs at one geometry differs from the printed one by up to 5.2e-8. The tool judges both rows.
*A limit of this evidence:* only the convergence of its SCF is required and known. Its gradients come with warnings that the solver of its response ended with residuals of up to 3.8e-9 (water) and 1.4e-8 (OH) above a tolerance of $10^{-9}$, as in [part D](#part-d-step-3); the settings do not reach this number.

<a id="part-e-step-3-calibrations"></a>
**[Calibrations](#calibration-e)** at every point of one optimization and of one stencil at its end, 6-31G, binary64 against 512 bits. "Dropped": a cutoff of 0.1, which takes one mode of water and two of NH2, one frozen orbital. At each point the complete protocol of [part C](#part-c-calibration): thresholds $4^{-k}$ of the defaults, $k=0,\dots,8$, and below the gates residuals up to $10^{-6}$ with 32 directions each, both sources apart and together. Error$/r$ and error$/s_z$: accepted runs; below the gates.

| Case, frozen orbitals | Points | Error of the path over $\varepsilon_g$ | Error$/r$ | Error$/s_z$ | Together: error over $2r+5s_z$ | Error of the path over $\varepsilon_E$: $E_{\mathrm{raw}}$; $E_{\mathrm{rc}}$ | Slope and curvature ratio | The same for the determinant alone | Largest $\mu$; smallest $c$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Water, RHF, 0 frozen | 11 + 18 | 0.09 | 0.43; 0.66 | 0.63; 2.33 | 0.11; 0.34 | 0.64; 0.24 | 0.50; 0.018 | 0.50; 0.021 | –; 0.9984 |
| Water, 1 | 11 + 18 | 0.11 | 0.43; 0.66 | 0.80; 2.16 | 0.14; 0.34 | 0.52; 0.23 | 0.48; 0.016 | 0.48; 0.014 | 0.004; 0.9984 |
| Water, 1, dropped | 10 + 18 | 0.06 | 0.35; 0.64 | 0.74; 2.76 | 0.14; 0.40 | 0.62; 0.25 | 0.52; 0.039 | 0.52; 0.038 | 0.0034; 0.9988 |
| NH2, UHF, 0 | 8 + 18 | 0.48 | 2.04; 0.63 | 0.56; **6.16** | 0.59; 0.89 | 1.2; 0.24 | 0.57; 0.032 | 0.58; 0.032 | –; 0.9989 |
| NH2, UHF, 1 | 8 + 18 | 0.48 | 1.68; 0.63 | 0.55; 5.80 | 0.57; 0.90 | 1.1; 0.17 | 0.57; 0.009 | 0.57; 0.007 | 0.0032; 0.9989 |
| NH2, UHF, 1, dropped | 10 + 18 | 0.50 | 0.65; 0.66 | 0.70; 5.87 | 0.17; 0.87 | 0.56; 0.18 | 0.57; 0.016 | 0.58; 0.016 | 0.0032; 0.9989 |
| NH2, ROHF, 0 | 8 + 18 | 0.51 | 2.07; 0.76 | 0.64; 4.44 | 0.58; 0.64 | 0.26; 0.20 | 0.57; 0.013 | 0.57; 0.015 | –; 0.9989 |
| NH2, ROHF, 1 | 8 + 18 | 0.44 | **2.73**; 0.83 | 0.52; 4.21 | 1.003; 0.60 | 0.25; 0.24 | 0.56; 0.015 | 0.57; 0.015 | 0.0032; 0.9989 |
| NH2, ROHF, 1, dropped | 10 + 18 | 0.49 | 1.69; 1.69 | 0.53; 4.55 | 0.44; 0.65 | 0.17; 0.15 | 0.58; 0.014 | 0.58; 0.014 | 0.0032; 0.9989 |
| OH, UHF, 1, apart | 5 + 12 | 0.13 | 0.18; 0.39 | 0.31; 1.61 | 0.04; 312 | 0.78; 0.12 | 0.55; 0.011 | 0.56; 0.011 | 0.0009; 0.9999 |

"Points": evaluations of the optimization and displaced points; the reference of the stencil is the last evaluation.

- *(1)* **Both constants are exceeded.** The largest error$/r$ is **2.73** against $c_{\mathrm S}=2$: NH2, ROHF, one frozen, evaluation 3 of the optimization, SCF threshold $4^{-4}$ of the default, $r=3.7\cdot10^{-14}$, error $1.0\cdot10^{-13}$, 11 times the floor. The largest error$/s_z$ is **6.16** against $c_{\mathrm R}=5$: NH2, UHF, none frozen, evaluation 11 of the stencil, below the gates, $s_z=10^{-6}$; of the accepted runs 0.80 (water, one frozen, evaluation 2, $k=2$). Both cases are in the $^2A_1$ state, which gives 1.7 and 2.3 at the start point in [part C](#part-c-calibration).
  Five accepted runs with the SCF residual alone and one with both together (1.003, the point of 2.73) have an error above $2r+5s_z$, and 156 with the multipliers alone below the gates.
  The plan says "the larger values are taken". Rounded up as in part C they are 3 and 7. The constants are an owner decision, and the owner [kept 2 and 5](#part-e-step-3-constants).
- *What is no ratio.* No denominator is zero. All 1392 refusals are SCF thresholds that binary64 does not reach within 200 iterations, $4^{-6}$ of the default or less; no response was refused. At 80 of 792 pairs of point and series the error still fell with the last threshold that was reached. There the floor is too high rather than too low, which can hide ratios near it.
- *OH* has a null vector of its response: a random multiplier has a part along it, hence 312.
- *What the gates need* is met with 2 and 5: errors of the gradients up to $2\varepsilon_g$ and of the energies up to $2\varepsilon_E$ ([`PTH-EQ-005`](../formulation/gradients/correlated-paths.md#pth-eq-005)). On the paths they are at most 0.51 $\varepsilon_g$ and, for $E_{\mathrm{rc}}$, 0.25 $\varepsilon_E$.
- *(3) and (4)* The ratios of the gates are those of the determinant alone; the slope ratio near 0.5 is truncation. No $\mu$ is above 0.004 and no $c$ below 0.998; no observation of the response was made.
- *(5)* A stencil in binary64, one thread, alone: 4.2 s for water, 4.3 s for NH2 (UHF and ROHF), 1.9 s for OH, one frozen orbital each.

<a id="part-e-step-3-constants"></a>
**Decided:** 2 and 5 stay (owner decision, 2026-12-30), although the plan would take the larger values. The gates allow $2\varepsilon_g=4\tau_{\mathrm S}+10\tau_{\mathrm R}$, which is above $2.73\,\tau_{\mathrm S}+6.16\,\tau_{\mathrm R}$, and the errors on the paths are at most 0.51 $\varepsilon_g$. The constants are a scale and no bound.

*What 3 and 7 would have changed.* $\varepsilon_g$ grows from 7 to 10 times the default threshold, in binary64 from $1.02\cdot10^{-10}$ to $1.46\cdot10^{-10}$ hartree/bohr; with 3 alone to $1.16\cdot10^{-10}$. This changes `thresholds.gradient_noise` of both programs, the smallest force threshold that is accepted, and in the frequencies `max_slope_ratio` and `max_curvature_ratio`: over the ten stencils here they fall by at most 0.0023 and 0.0002. No energy, gradient, geometry, Hessian or wavenumber changes, since the defaults of the force thresholds lie above both values in every type and the gates only widen; no accepted run would be refused, but for a requested force threshold between both values. No stored reference has these numbers. The code takes $c_{\mathrm R}$ from the factor of the [covariance gate](../design/mp2-gradients.md#covariance-response) of the accepted gradients; a new $c_{\mathrm R}$ would be a constant of its own there, so that `mahoqc-mp2-gradient` stays as it is.

<a id="part-e-step-3-records"></a>
**Recorded behaviour,** no condition:

- *Acetylene,* cc-pVDZ, RHF, two frozen orbitals: the 24 displaced points pass, $1-c$ below $10^{-9}$, slope ratio 0.56, in 505 s.
- *An exchange in a diatomic.* Fourteen diatomics in STO-3G, RHF, 1.4 to 7.8 bohr in steps of 0.4, every possible cut. It occurs in F2 and C2 between $\sigma_g$ and $\sigma_u$ of the same shells, in N2 at 6.6 to 7.0 bohr, and in **BCl** with three frozen orbitals, where the levels of B 1s and of a $\sigma$ orbital of Cl 2p cross between 5.30 and 5.35 bohr: the correlation energy changes by $+1.8\cdot10^{-4}$ hartree there and by $-3.5\cdot10^{-4}$ in the steps beside it. An optimization from 5.4 bohr ends at evaluation 2 with the error of the exchange, $\mu=0.99937$; from 5.2 bohr, or with two frozen orbitals, it converges.
- *H2 with UHF beyond its instability* at 2.2513 bohr, 6-31G, the solution of broken symmetry: at 1, 0.1 and 0.01 bohr the gates pass with slope ratios of 0.55, 0.65 and 0.69; at 0.001 bohr the slope gate **refuses** with 2.67. No observation was made at any distance. From the core Hamiltonian the symmetric solution passes everywhere.
- *OH* in $^2\Pi$, UHF and ROHF, 1.8726 and 1.8727 bohr, 3551.27 and 3541.99 cm⁻¹: no observation; the null direction is not visited.
- *Li3* ($^2B_2$, ROHF, 6-31G* with Cartesian d functions, all electrons, [geometry](#part-b2)): 155.3, 282.5 and 316.1 cm⁻¹, with symmetry at the reference and without. 14 of 18 displaced points report negative curvature and the reference none, since symmetry hides the direction there. No point fell to a solution of lower symmetry: with steps of 0.01 and 0.05 bohr the numbers change by at most 0.12 cm⁻¹, and $c$ stays above 0.9998. The gates pass. These are numbers of MahoQC. [Lauderdale et al. (1992)](../references/bibliography.md#lauderdale-1992), table XIV, print 155 ($a_1$), 282 ($b_2$) and 316 ($a_1$) cm⁻¹ for ROHF-MBPT(2), without decimal places and with the symmetry of the wave function enforced: context, no test of the rounding. State, Cartesian d functions and the correlation of all electrons are settings of this run and not stated in the tables.
- *NO2* ($C_{2v}$, ROHF, 6-31G, three frozen orbitals), at its optimized geometry: 722.9, 1215.7 and 2080.3 cm⁻¹ with symmetry at the reference and without; no observation. With UHF near the linear geometry a displaced point stalls in the SCF, without MP2 too.

<a id="part-e-step-3-tests"></a>
**Tests.** `mp2-path-checks-hessian-h2-short` (one element, H2 in 6-31G) and `mp2-path-checks-slope-h2` (the slope changes its sign within the limit of the bond length: a proxy for the zero, with $k$ at the optimized distance) in every build with mpfr, 21 to 30 s with sanitizers and three jobs each. `mp2-path-tools-tests` plants 17 faults in what these tools read, `blackbox-validator-tests` 26 for the new validator. Eight tests with the label `long` run in the weekly job `long-mpfr`: the Hessians of the table, the slope for OH, the three optimized geometries and acetylene. Lines, bisections, calibrations and records are measurements.
*Faults in the production code:* ten, one at a time; all are seen but a force test sixteen times too wide, whose optimizations end at the same points.

<a id="part-e-step-3-review"></a>
**Review and judgement** (2026-12-29). The reviewer calculated the numbers again from the stored outputs and found no defect of a program. The judge applied all nine findings: the missed condition is stated as such; the calibration was made again with the complete protocol; the tools test states, noise and completeness before they form a number, and refuse a Hessian that is not symmetric. The stored outputs give the same numbers with the corrected tools.

*Not shown:* other molecules, bases and cores; NH2 in its ground state along a path; ROHF against another program; dropped modes against differences of energies along a path; the relaxed density at a singular response; the CI on GitHub.

<a id="part-f"></a>
## Part F: cases, samples and time of the tests

<a id="part-f-step-1"></a>
### Part F, step 1 (2026-12-30)

Written by an AI agent (Pi, Claude Opus 5.6), reviewed by another (Pi, GPT 6.3 Astra, 11 findings), judged and corrected by a third (Pi, Claude Opus 5.6, another session); accepted by the owner on 2026-12-30. No production code and no stored number changed after the review.

**Regression cases.** Twelve inputs, 14 runs, listed with [what each guards](../../regressions/M000010/README.md#gradients). Self references from a clean build of `897a6c7`, GCC Release with all types, kernel Haswell. With the kernels Zen, Sandybridge, Nehalem and Prescott energies, gradients, occupations and densities in binary64 moved by at most 2.1e-11, elements of the Hessian by 2.8e-11, wavenumbers by 3e-8 cm⁻¹; all cases passed with Prescott too, and BCl ends in the same error with each.
A case takes at most 1.7 s in Release and 21 s with sanitizers, 13 jobs at a time; all are `fast`.

*External energies.* PySCF 2.15.1, from its own start and with two tolerances, for the [geometries of the plan](#rohf-forces-external), 6-31G and 6-31G*, hartree. Every number of MahoQC agrees within $2\cdot10^{-12}$; the plan asks for $10^{-9}$. The cases ask for $5\cdot10^{-12}$ for the determinant and $10^{-10}$ with the second order, both widened by $5\cdot10^{-13}$, half of the last digit that was printed. Another limit is that of the tool for the two runs of PySCF: both energies finite in both, and their change at most $10^{-10}$. All four molecules:

| Case | Determinant | With the second order |
| --- | ---: | ---: |
| Water, RHF, one frozen | -75.983130774176 | -76.108097982897 |
| NH2, UHF | -55.531579691267 | -55.617850278753 |
| NH2, ROHF, one frozen | -55.529512316555 | -55.616305055587 |
| CH2, ROHF | -38.912094692381 | -38.999890372040 |

*Faults* in a copy of the program, one at a time, against all cases in binary64; the copy without a fault passes:

| Fault | Refused by |
| --- | --- |
| Frozen–active multipliers zero, RHF and UHF | Water core, NH2 types, optimization of water |
| The same for ROHF | NH2 core, frequencies |
| Correlation part of `truncation` left out | Water with a dropped mode, no other |
| Exchange of frozen orbitals not refused | BCl, no other |
| Right side of the response from the alpha matrix for both spins | The six open-shell cases |

**Harness.** Packed files of `mahoqc-mp2-gradient` are [read and compared](../design/regression-harness.md#mp2-gradient-files) by traces and norms of their spin blocks. Since the review also by the norm of relaxed minus unrelaxed where both files exist, which only the case of the types has: the sign of one element of the mixed block, turned with a new checksum, passed before and is refused now. The other cases do not see such a sign. `io_check_input` and the registration of the samples know the two sections and [`method.correlation`](../design/regression-harness.md#samples).

**Samples.** [Four](../../samples/M000010/README.md): gradient, density matrices, optimization, frequencies.

<a id="part-f-time"></a>
**Time of the tests.** Before this step 551 tests had the label M10. CTest kept their times from the runs of the parts, on a loaded computer: 4421 s added up with sanitizers and all types, 605 s in Release. The times below are from one run with 13 jobs, `pi-full` (Debug, sanitizers) and Release.

*Merged,* without a check less:

| Tests | Now | Saved |
| --- | --- | --- |
| `mp2-density-matrices-limits`, `-scales`, `-singular`, `-files` of each type | One test `-checks` for each type, 5 to 12 s: the fixture is read once | 8 tests, about 15 s |
| `mp2-density-matrices-fixture-binary-0` to `-7` | Four parts, 7 to 10 s | 4 tests, about 8 s |
| What the nine **other** programs do with `method.correlation` (two hand it on, one refuses the section, six the key), in `keys-foreign` of optimization and of frequencies with one input | In that of the optimization alone | About 1 s |

*Decided by the owner on 2026-12-30,* from a table of this step with three proposals. The times are sums over the tests, with sanitizers and in Release.

| Tests | Decision | No longer seen in each run | Time |
| --- | --- | --- | --- |
| <a id="part-f-256"></a>46 selected tests with 256 bits, each with a twin with 512 bits and the same numbers: the fixtures of parts A to D and the kernels, limits and gradients beside them. Not `mp2-density-matrices-checks-256` and `mp2-rohf-*-256`, which test something at 256 bits alone | Label `long`: run in the weekly job `long-mpfr` and at the closure of a milestone. The twins stay in every run | What depends on the precision in these models at 256 bits: cancellation, pivots, cuts near a threshold, the number of steps; and a precision that stays at 512 although 256 is asked for. Molecules, paths, programs and regression cases keep 256 bits | 479 s; 32 s |
| Six `mp2-densities-*-types`, a measurement of part A without a limit of accuracy | No longer registered | The differences between two types and the check that they are finite, and that conversion, alignment of the orbitals of OH and O2 and printing run at all. The tests of each type keep the budgets | 17 s; 3.5 s |
| `mp2-gradient-executable-hostile-binary128` and `-mpfr` for RHF and UHF | Stay as they are | Nothing | 33 s; 4.7 s |

The measurement by hand: `BUILD/modules/cc/test_mp2_density_molecules BUILD/share/mahoqc/basis/bse types water ammonia methane oh o2 nh2`, with the absolute path of the build directory for `BUILD`.

The 46 passed once with the command of the weekly job, limited to them, in a Release build with all types: 7 s locally for the 46 alone, four side by side; the 180-minute job limit includes the build and the other 51 tests.

Looked at and kept: `first` and `log` of both programs (equal bits with another program, and a second calculation); the key lists of both programs, which are two lists; the second run of the [linear solver](linalg.md#solver-results) under a hostile environment, a rule for `linalg`; symbolic programs and the generators of the fixtures, each the only check of its equations.

<a id="closure-run"></a>
## Closure run, 2026-12-30

The whole suites were run by Claude Code on `4f8eb05` with a clean tree; the numbers were taken from their logs by a script. The rest was run by an AI agent (Pi, Claude Opus 5.6), which also wrote this record; another (Pi, GPT 6.3 Astra) reviewed it, and a third (Pi, Claude Opus 5.6, another session) judged the findings, corrected it and ran the [27 long tests](#closure-long). After `4f8eb05` documents changed and, by [decision of the owner](#part-f-time), the registration of tests: all numbers here but those of the [27 long tests](#closure-long) are those of `4f8eb05` before this change, after it 823, 1253 and 1263 tests are registered in the three configurations in place of 829, 1305 and 1315.

**Whole suites.** All default tests with the regressions of M0 to M10, once in each configuration, in the Ubuntu 26.04 environment of the CI: GCC 15.2, OpenBLAS with 64-bit integers, kernel Haswell, one BLAS thread, nice 19, on a shared host with 64 cores, the three trees side by side. No test failed, was skipped or was repeated.

| Configuration, all GCC | Types | Jobs | Passed / total | Regressions | Of these M10 | Elapsed (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Debug, `-O1`, address and undefined-behavior sanitizers (`pi-dev`) | binary32, binary64 | 4 | 829/829 | 231 | 22 | 917.58 |
| The same (`pi-full`) | All four | 9 | 1305/1305 | 335 | 26 | 1089.35 |
| Release, `-O2`, no sanitizers (`pi-full-release`) | All four | 3 | 1315/1315 | 335 | 26 | 698.59 |

These are 177 distinct cases (21 of M10) across the builds; Debug with two types omits the MPFR-only `mp2-rohf-memory`. The builds before were incremental and gave no compiler warning; warnings are errors. Not tested: Clang, which has not been tested since 2026-12-29 by owner decision, and, by the whole suites, other kernels than Haswell; [below](#closure-installation) the regressions of the Release build in binary64 and one installed sample ran with Zen. The records of the parts have runs with [both](#part-d-results) up to that date.

<a id="closure-long"></a>
**Long tests without a CI job.** The two weekly jobs cover the default-type long tests and the M10 MPFR long tests, not the other wide-type long tests: 21 of symmetry and SCF (M4), five of gradients and optimization (M5) and `mp2-oxygen-113` (M6). These 27 ran once locally on 2026-12-30, selected by name, in a new Release build with four types of the tree after the test decisions of [part F](#part-f-time), kernel Haswell, up to 14 side by side: 27 of 27 passed in 1268 s, the longest, `scf-symmetry-benzene-512`, in 1268 s. Owner decision of 2026-12-30: they get no CI job and run locally at milestone closures.

<a id="closure-installation"></a>
**[Installation page](../manual/installation.md).** Same environment, but with the OpenBLAS kernel that the host selects, Zen.

- *Regression command* with `--milestone M10 --enabled-types binary64` and the programs of `pi-full-release`: 175 of 175 runs passed, all cases of M0 to M10 that list binary64.
- *Release build with four types* in a new clone of `4f8eb05`: revision `f1575f6` read by the printed `sed` command, configuration, build and `cmake --install` passed without a warning, with `-j6` in place of `-j4`. CTest lists 1315 tests.
- *Installed programs:* the twelve executables of the page, each with `20261230-m010-dev (4f8eb05)` and exit status 0. Installed `mahoqc-frequencies` on the sample [`mp2-freq-water`](../../samples/M000010/mp2-freq-water/README.md), both data variables unset: exit status 0, 1663.03, 3656.66 and 3832.82 cm⁻¹, no imaginary mode.
- *Not run:* the developer preset, the build with long tests, `ctest` in the clone, `build-mplapack.sh`.

<a id="closure-manual"></a>
**Manual.** An AI reader (Pi, GPT 6.3 Astra) compared all 19 pages with the code at `0d58852` and ran their examples and the commands of the samples (programs `897a6c7-modified`, taken as equal in code to `0d58852`), but not the commands that build, install or run whole suites. It says that this is no certificate of an unbroken reading line by line, nor of every bound and error path. The findings were judged and corrected in `4f8eb05` by another agent (Pi, Claude Opus 5.6); a wrong statement on the order in which files appear was the largest. The original AI reader checked the six corrections against code and prior findings; the examples were not rerun in this check. All pages carry "Verified at M10" since the closing commit.

<a id="closure-ci"></a>
**CI of the pushed commit `02ced41` with the long jobs.** Started by hand on 2026-12-30, one run with all jobs, [52681882540](https://github.com/nakatamaho/mahoqc/actions/runs/52681882540). No test failed or was skipped. The run took 1 h 6 min; test times are those that CTest prints.

| Job | Commit | Result |
| --- | --- | --- |
| `checks` | `02ced41` | Success, 823 of 823 tests in 542 s |
| `full` | `02ced41` | Success, 1253 of 1253 in 1916 s |
| `full-release` | `02ced41` | Success, 1263 of 1263 in 625 s |
| `long` | `02ced41` | Success, 22 of 22 in 3623 s |
| `long-mpfr` | `02ced41` | Success, 97 of 97 in 1803 s; the first run of this job with the 46 tests that are [weekly only](#part-f-time) |

The [27 long tests without a CI job](#closure-long) are not in this run.

<a id="closure-timing"></a>
**Times above the target** of [about 30 s](README.md#test-run-time) in at least one configuration: 41 tests, CTest wall seconds, bold above 30 s, a dash for a test not registered there. 10 are above it in `pi-dev`, 40 in `pi-full`, one in Release. No suite meets the target of about 2 min.

- *38 are in the [table of M9](cc.md#closure-timing)* and marked. That exception held for that run only; the owner has a standing one for `regression:scf-rhf-water-ccpvdz:mpfr-256` alone. *Three are not in it,* one test of M9 and two of part D. On 2026-12-30 the owner accepted all 41 as an exception for this run only.
- *Load.* Three trees side by side with 16 jobs, beside other work on the host, can lengthen the elapsed time of a test, since they share memory and clock rate; the logs alone cannot say by how much. The three new tests, run again one after the other in the same build, twice, with a load of about 8 from other work, took 24.9, 17.6 and 17.8 s at most in place of 40.5, 30.8 and 31.7 s, shorter by factors of 1.6 to 1.8, and passed. The load is thus the likely cause for them; the 38 others were not repeated.
- The times are not comparable with those of M9: the sanitizer builds use `-O1` since 2026-12-29.

| Test | In M9 | `pi-dev` | `pi-full` | `pi-full-release` |
| --- | --- | ---: | ---: | ---: |
| `cc-reference-mpfr-classes` | **no** | – | **40.48** | 3.61 |
| `mp2-density-operator-two-nh2-rohf` | **no** | – | **31.70** | 3.37 |
| `mp2-density-operator-one-nh2-rohf` | **no** | – | **30.75** | 3.30 |
| `scf-symmetry-split-53` | yes | **245.07** | **253.96** | 19.55 |
| `scf-symmetry-molecules-512` | yes | – | **246.81** | 27.57 |
| `regression:scf-rhf-water-ccpvdz:mpfr-256` | yes | – | **242.04** | 21.57 |
| `scf-symmetry-split-24` | yes | **225.68** | **221.60** | 16.78 |
| `rdm-ci-calibration` | yes | 26.14 | **208.45** | 23.28 |
| `rdm-ci-density-mpfr` | yes | – | **171.11** | 15.60 |
| `scf-symmetry-molecules-256` | yes | – | **162.99** | 15.09 |
| `rdm-ci-states-mpfr` | yes | – | **154.18** | 21.19 |
| `scf_gradient-typed-mpfr-512` | yes | – | **152.07** | 13.62 |
| `scf_gradient-executable-references-mpfr-256` | yes | – | **139.66** | 10.37 |
| `regression:sym-rhf-ethylene:mpfr-256` | yes | – | **127.64** | 11.59 |
| `regression:sym-detect-icosahedron:mpfr-256` | yes | – | **106.83** | 8.59 |
| `scf-symmetry-benzene-53` | yes | **93.28** | **104.89** | 7.69 |
| `scf-symmetry-restart-512` | yes | – | **99.16** | 11.36 |
| `scf_gradient-typed-mpfr-256` | yes | – | **96.75** | 8.20 |
| `scf-symmetry-benzene-24` | yes | **94.90** | **92.03** | 7.98 |
| `scf_gradient-executable-invariance-mpfr-256` | yes | – | **92.26** | 6.54 |
| `symmetry-focused-512` | yes | – | **80.32** | 7.02 |
| `scf-symmetry-restart-256` | yes | – | **73.33** | 5.48 |
| `scf_gradient-executable-contract-mpfr-256` | yes | – | **72.21** | 5.08 |
| `rdm-ci-density` | yes | **49.66** | **68.66** | 6.43 |
| `rdm-ci-states-memory` | yes | 14.55 | **66.23** | 12.23 |
| `rdm-ci-density-memory` | yes | 21.90 | **65.09** | 15.22 |
| `rdm-ci-states-oracle` | yes | **30.27** | **64.32** | **31.67** |
| `symmetry-focused-256` | yes | – | **63.28** | 7.20 |
| `optimize-executable-water-binary128-113` | yes | – | **59.04** | 19.79 |
| `rdm-ci-states` | yes | **35.45** | **55.58** | 9.21 |
| `rdm-ci-calibration-high` | yes | **38.92** | **55.01** | 7.82 |
| `regression:ci-precision:mpfr-256` | yes | – | **38.12** | 3.74 |
| `regression:ci-fci-water-off:binary64` | yes | **34.25** | **38.07** | 1.61 |
| `rdm-ci-calibration-states` | yes | 8.37 | **36.98** | 10.79 |
| `optimize-executable-open-shell-binary128-113` | yes | – | **36.09** | 9.71 |
| `optimize-executable-contract-mpfr-256` | yes | – | **35.64** | 2.37 |
| `regression:scf-rhf-water-631g:mpfr-256` | yes | – | **35.43** | 3.17 |
| `scf_gradient-executable-references-631g-binary128-113` | yes | – | **34.95** | 13.33 |
| `optimize-executable-ammonia-binary64-53` | yes | **31.22** | 29.60 | 3.57 |
| `frequencies-contract-mpfr` | yes | – | **30.84** | 2.10 |
| `optimize-executable-small-mpfr-256` | yes | – | **30.68** | 1.95 |

<a id="exit-criteria"></a>
## Exit criteria

The [criteria](../../ROADMAP.md#exit-criteria) of the roadmap. The owner accepted M10 on 2026-12-30, with the limits in the table.

| Criterion | Evidence | Limited or open |
| --- | --- | --- |
| 1. References, metadata | Textbook and 21 papers in the bibliography for [the energy](../references/bibliography.md#m10-references) and [the gradients](../references/bibliography.md#m10-gradient-references); [second reading](#source-fidelity) of all parts on page images | No human reader. The original AI reader sampled the corrections against all ten findings, without reopening the papers; DOI and issue numbers that the copies do not show are unchecked |
| 2. Derivation, formulation, IDs | [Energy of ROHF](../formulation/mp2/mp2.md#rohf), [densities](../formulation/mp2/mp2-densities.md), [density matrices](../formulation/mp2/mp2-density-matrices.md), [response](../formulation/gradients/orbital-response.md), [of ROHF](../formulation/gradients/rohf-response.md), [gradient](../formulation/gradients/correlated-gradients.md), [paths](../formulation/gradients/correlated-paths.md), [solver](../formulation/linalg/minimum-residuals.md), each with its derivation and symbolic program; the check of the equation IDs passes | The symbolic checks hold for the sizes run |
| 3. Design | [MP2 gradients](../design/mp2-gradients.md), [ROHF branch](../design/mp2.md#rohf-branch), [solver](../design/linear-algebra.md#symmetric-solver) | – |
| 4. Implementation, every scalar type | Comparison with the independent verifiers of parts [A](#part-a-results), [B](#part-b-results), [B2](#part-b2-results), [C](#part-c-results), [D](#part-d-results) and [E](#part-e-results); builds with binary32, binary64, binary128 and MPFR, [above](#closure-run) | GCC only at closure. Clang not tested there, and kernels other than Haswell only by the binary64 regressions and one installed sample with Zen |
| 5. Verification recorded | Gradients against [energy differences with 512 bits](#part-c-table) and [PySCF](#part-d-step-3); density matrices as [derivatives of the energy](#part-d-operators); Hessians against [energies with 512 bits](#part-e-step-3), and Hessians and wavenumbers of water and OH, with the gradients at MahoQC's final geometries, against [PySCF](#part-e-step-3-external); bond lengths of H2 and OH against zeros of the slope, an internal check; [published energies](mp2.md#rohf-step-2-published) of ROHF | **One condition missed:** the numbers of PySCF change too much on tightening, and the validator exits with status 1; the owner accepted an [exception](#part-e-step-3-decisions) for this comparison only. Budgets missed for [three ROHF energies](mp2.md#rohf-step-2-second-gate) and by [late steps of the solver](linalg.md#solver-late-steps), both decided by the owner. The two stretched NH2 energies [differ](mp2.md#rohf-step-2-published) from the print by 7.4e-7 and 2.2e-6 hartree, open. No ROHF frequencies and no density matrices were compared with another program. Stability of the SCF solution is not tested, by [decision](../design/mp2-gradients.md#response-settings). Code, verifiers and most corrections are by one AI model in separate sessions |
| 6. Regressions of M0 to M10 | [Whole suites](#closure-run) in three configurations; [installation page](#closure-installation) | [CI and both long jobs](#closure-ci) succeeded; they do not run the [27 tests](#closure-long) that passed locally. Of the packed files the cases compare [traces and norms of spin blocks](../design/regression-harness.md#mp2-gradient-files), not elements. Only the case of the types caught the planted sign flip off the diagonal, by the norm of the difference; changes that preserve all these numbers can pass |
| 7. Provenance | [Derivation map](../provenance/derivation-map.md#mp2-gradients-m10) with the two disclosures of part A0 | No human has reviewed it |
| 8. Manual | [`mahoqc-mp2-gradient`](../manual/mahoqc-mp2-gradient.md), sections in [`mahoqc-mp2`](../manual/mahoqc-mp2.md#rohf-second-order-energy), [`mahoqc-optimize`](../manual/mahoqc-optimize.md#optimization-with-mp2) and [`mahoqc-frequencies`](../manual/mahoqc-frequencies.md#frequencies-with-mp2); [whole manual read](#closure-manual); its check passes | Limits of the [reading](#closure-manual) |

<a id="owner-acceptance"></a>
## What the owner accepted

**Decided already.** Each decision holds for its point only.

| Date | Decision |
| --- | --- |
| 2026-12-26 | [Scope of M10](../notes/mp2/m10-mp2-gradients-notes.md#scope) |
| 2026-12-27 | [Second gate](mp2.md#rohf-step-2-second-gate) for three ROHF energies; [Li3](mp2.md#rohf-step-2-published) as a long check; [lost products](../design/mp2.md#lost-products) count as zero; a [scale that is NaN](../design/mp2.md#reduction-scale) is refused by `mahoqc-cc`; exception for [late steps](linalg.md#solver-late-steps) of the solver; [settings of the response](../design/mp2-gradients.md#response-settings), one refused case in binary32, no test of stability |
| 2026-12-28 | Constants of the [noise](../design/mp2-gradients.md#gradient-noise), 2 and 5; up to [30 DIIS pairs](../design/scf.md#diis-decisions) in wide types, their gate on 2026-12-29 |
| 2026-12-29 | **Gradients** of RHF, UHF and ROHF and a [setting](#part-d-acceptance) of their comparison; [gate of the covariance](#part-d-covariance); [no warning](#part-d-diagnosis) for lost digits; two [long tests](README.md#test-run-time) of part D |
| 2026-12-30 | [Part E](#part-e-step-3-decisions): the missed condition as an exception for one comparison, the constants stay, additional rows for OH, eight long tests. [Part F](#part-f-time): 46 selected tests with 256 bits weekly and at closures only, six measurements no longer registered, the hostile runs stay |

**Accepted on 2026-12-30,** with the limits named:

1. **Density matrices of orders one and two.** They agree with the [verifier](#part-d-results) and are [derivatives of the energy](#part-d-operators) with respect to operators, with 512 bits. No other program was compared, and one part of order two, which real integrals do not see, is tested by the fixture alone.
2. **Formulation,** with derivations and designs of all parts, the ROHF energy included. [Exact checks](#symbolic-a) and a [second reading of the sources](#source-fidelity) exist; no human has compared either with the sources.
3. **Verifier of part E.** It finds the carried orbital sets in [two ways](#oracle-e), and the reviewer found them again with a program of its own. It does not see whether a program hands over the right columns, and it has no path of a real molecule.
4. **Optimization and frequencies with MP2.** For few small molecules Hessians agree with [energies of 512 bits](#part-e-step-3), and for water and OH Hessians, wavenumbers and the gradients at MahoQC's final geometries with PySCF, within the limits. PySCF optimized no geometry; the bond lengths of H2 and OH agree with zeros of MahoQC's own slope. ROHF was not compared with another program, and the numbers of PySCF miss the condition on tightening.
5. **Regression cases and samples of part F.** [Twelve cases](#part-f-step-1), four with energies of PySCF, and four samples; planted faults are found. The other references are of MahoQC itself, and of packed files only traces and norms are compared.
6. **Test times.** The exception for the [tests above 30 s](#closure-timing) in this run; the long check [`rohf-response-li3-binary64`](#part-b2-molecules).
7. **M10 as a whole,** after the [CI with the long jobs](#closure-ci), with the energy of ROHF, the library code and verifiers of parts A to D and the limits in the [table](#exit-criteria).
