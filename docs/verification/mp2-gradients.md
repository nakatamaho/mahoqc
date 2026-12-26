# MP2 gradients: verification

M10. Plan, proposed on 2026-12-26 by an AI agent before any production code, reviewed by a second and corrected after a judgement by a third; acceptance by the owner open. This document holds parts A and [B](#part-b) of the [milestone](../../ROADMAP.md#m10-parts). The energy of ROHF has its [own plan](mp2.md#rohf-plan).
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
| Exact | Rational models as above. First-order function from the determinant equation; $D^{(0)}$ from operators; $\Theta$ from differences of integrals over changed orbitals. **Not** from spin blocks, division formulas or a transformation by quarters | $h$, integrals, orbitals, levels, $E_{\mathrm S}$, $E_{\mathrm D}$, $D^{(0)}$, $\Theta$ as fractions; for the nondegenerate comparisons also the individual amplitudes from the determinant coefficients, labelled by spin and orbital indices: ROHF singles, bare opposite-spin doubles for RHF, otherwise $\alpha\alpha$, $\beta\beta$, $\alpha\beta$ doubles. The test maps the labels to the returned layout independently |
| High precision | Random models with [200 digits](#fixture-precision), orbitals from its own SCF iteration, UHF occupied spaces in general position, dropped overlap modes, degenerate levels. General spin-orbital equations in rotated orbitals, [`MP2-EQ-010`](../formulation/mp2/mp2.md#mp2-eq-010) solved as a linear system | The same with $S$, 200 digits; labelled numerical |

<a id="fixture-precision"></a>
*Precision of the numerical part.* The widest type tested has 512 bits; its rounding budget below is about $5\cdot10^{-152}$ for five functions and scales of one. Forty digits would not do: orbitals written with 40 digits are orthonormal to $10^{-40}$ only, while the budget with 256 bits is about $6\cdot10^{-75}$. The program therefore works and writes with 200 digits, its SCF residual included.
It repeats the same input with 240 digits. Signs, and orthogonal frames within each degenerate group of overlap modes and orbitals, are first aligned to the run with 200 digits, respecting spin, occupation and core, and the arrays that depend on them are transformed to that frame. A quantity with a comparison budget at 512 bits may change by at most $10^{-3}$ of that budget, and structural zeros must be exact. Other numerical fields must agree within $10^{-3}e_{512}\max(1,\lvert x\rvert)$ in the stated units, with $e_{512}$ the rounding unit $e$ of that type; discrete data must be equal. For a model meant to be stationary the maximum SCF residual itself must be at most $10^{-3}\cdot64Ke_{512}L$ in both runs. The repetition tests the fixture, not the production program. For each model it also writes $S$, the eigenvectors of $S$ that are kept and dropped, the electron numbers, the frozen columns of each spin and the orbitals of each spin themselves: the C++ test takes these orbitals, so that there is no freedom of phase or inside a level. Experiments with finite differences keep their own 40 digits and give no fixture.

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
- *Amplitudes that are returned.* Each kept block and the singles, element by element, against those of the fixture in orbitals without degenerate levels, budget $64Ke(L/\gamma)b_0$ for active entries and exact zero for frozen padding, without forming a denominator there: orientation of the $\alpha\beta$ block, order of the indices, extents, zeros of the padded form, a spin with all orbitals frozen. The densities and the byte count do not see a fault in the copy.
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

<a id="part-b"></a>
## Part B: orbital response (RHF and UHF)

Plan, added on 2026-12-26, reviewed by a second and corrected after a judgement by a third. For the [formulation](../formulation/gradients/orbital-response.md), the [solver](../formulation/linalg/minimum-residuals.md) and their designs ([response](../design/mp2-gradients.md#response), [solver](../design/linear-algebra.md#symmetric-solver)). Part B has no nuclear derivative; what needs one is tested by the verifier here and by the program in part C.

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
### Independent verifier, part B (planned)

`tools/reference/mp2-gradient-oracle.py` is extended before the C++ code:

1. *Exact models* with nonorthogonal functions: $\mathbf A$, $\mathbf y$, $\mathbf z$ by elimination, $P^{\sigma}$ and $F^{\sigma}$ over AOs, $D$, $\Omega$, $\mathcal M$, $E_{\mathrm{rc}}$ as fractions; the number of negative eigenvalues of $\mathbf A$ and $N_A=\lVert\mathbf A^{-1}\rVert_{\infty}$, exactly.
2. *High precision*, with the digits, the repetition and the orbitals of [part A](#fixture-precision): random models with occupied spaces in general position, truncation, degenerate levels, indefinite $\mathbf A$. $D$ and $\Omega$ from the general spin-orbital equations in rotated orbitals, without canonical formulas; $N_A$ and the smallest magnitude of an eigenvalue for each regular case. Apart from the fixture, with 40 digits, the derivative from them is compared with differences of energies, overlap reduced and orbitals optimized again at each point, formula of fourth order with the step $10^{-8}$; required within $10^{-26}$ hartree. This difference uses no equation under test.
3. Determinants that are not stationary, RHF and UHF, for the conventions of [`RSP-EQ-007`](../formulation/gradients/orbital-response.md#rsp-eq-007), with the exact $\mathcal X-\mathcal X^{T}$ of [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111).
4. A pair of inputs with the same $f^{\sigma}$ and different $F^{\sigma}$ over AOs, the difference being a coupling of retained and dropped modes, chosen such that $\sum_{\sigma}\Delta F^{\sigma}C^{\sigma}(n^{\sigma}+D^{\sigma})C^{\sigma T}\ne0$; the verifier checks this.

It writes `modules/response_gradient/tests/data/response.json`. The solver is **not** part of it: the verifier solves by elimination.

<a id="budgets-b"></a>
### Budgets of part B

Symbols of [part A](#budgets-a). $s_z$ is the recomputed residual that the run reports, $\hat{\mathbf z}$ the solution that it returns. *Propagation*, carried out by the verifier with the numbers of the fixture: a quantity given with the error $\delta$ passes it on by

- $\delta(ab)=\lvert a\rvert\delta b+\lvert b\rvert\delta a+64Ke\lvert a\rvert\lvert b\rvert$ and $\delta(a+b)=\delta a+\delta b$;
- $\delta(a/b)=(\delta a+\lvert a/b\rvert\,\delta b)/(\lvert b\rvert-\delta b)+64Ke\lvert a/b\rvert$. A case with $\delta b\ge\tfrac12\lvert b\rvert$ is not used in that type.

It starts with the budgets of part A for $D^{(0)}$ and $\Theta$, taken in the orbitals of the fixture and **before** they are carried to AOs, with $64Ke(L/\gamma)L$ for elements of $f$ and levels and $64KeM$ for integrals. The coefficients are inputs, rounded once: $\delta C=e\lvert C\rvert$. $P$, $F$ over AOs and all transformations follow by the rules.
If no gap enters $\gamma$, no spin has both an occupied and a virtual orbital, all correlation quantities must be exactly zero, and $\Omega$ is compared by the row "no correlation part". Without unknowns $\mathbf z$ is empty, with zero steps. These are scales for tests, no certified bounds.

| Comparison | Budget | Kind and reason |
| --- | --- | --- |
| $D_{mi}$, $\mathbf y$ | Propagated through [`RSP-EQ-003`](../formulation/gradients/orbital-response.md#rsp-eq-003), [`RSP-EQ-004`](../formulation/gradients/orbital-response.md#rsp-eq-004); for $b=2(\epsilon_i-\epsilon_m)$ the direct empirical scale $\delta b=64Ke(L/\gamma)L$ is used **instead of** propagating the scales of the two levels | Rounding |
| Product $\mathbf A\mathbf v$ against the explicit matrix, random $\mathbf v$ | Propagated | Rounding |
| $\mathbf z$ against elimination, regular $\mathbf A$ | $\delta z=N_A\,(\sigma+\max\delta y+\lVert\delta\mathbf A\rVert_{\infty}\max\lvert\hat z\rvert)$ | $\sigma=\max\lvert\mathbf y-\mathbf A\hat{\mathbf z}\rvert$ with the $\mathbf y$, orbitals and integrals of the run, evaluated by the test with guard digits. Exact inequality for errors $\delta y$, $\delta\mathbf A$ of the data. It does not hold with the rounded $s_z$, nor with the exact $z$ in the last term |
| $s_z$ against $\sigma$ | Propagated, for the product and the subtraction | Rounding |
| $D$, $\Omega$, $\mathcal M$, $E_{\mathrm{rc}}-E_{\mathrm{raw}}$ in AOs | Propagated from $\delta z$ | Rounding and residual |
| $\mathcal X-\mathcal X^{T}$ on the models, for each spin or, for RHF, in the sum: against zero for a stationary determinant, against its exact value for another one | Propagated; virtual–occupied pairs plus $2\sigma$ | [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111). The factor 2 holds for one spin and for the closed-shell equation, which is the sum |
| The same on molecules: against $2[f-\epsilon,n+D]$ with the numbers of the run | Propagated at the run's data with the tested multiplier held fixed, plus $2\sigma$ on virtual–occupied pairs. No $N_A$ and no budget for an error of the solution is used here | The SCF residual is part of the value, not of the budget |
| RHF against UHF on one closed shell, stationary and at a residual: $D$ over AOs summed over the spins, $\Omega$, $\mathcal M$, $E_{\mathrm{rc}}-E_{\mathrm{raw}}$ | For each quantity the sum of its two budgets in the row "in AOs" | |
| No correlation part, any residual: $\Omega$ against that of `hf_gradient` | $64Ke\sum_{\sigma}\lvert P^{\sigma}\rvert\lvert F^{\sigma}\rvert\lvert P^{\sigma}\rvert$, element by element | Rounding; the convention gives equality in exact arithmetic |
| Order of the energies: closed-shell and UHF model, MPFR(256), orbitals turned by $\exp(-\theta\kappa)$, $\theta=2^{-60},2^{-61},2^{-62}$, densities and canonical orbitals formed again | For each halving: $E_{\mathrm{raw}}-E$ in the ratio $2\pm0.01$, $E_{\mathrm{rc}}-E$ in the ratio $4\pm0.01$ | [`RSP-EQ-109`](../derivations/gradients/orbital-response.md#rsp-eq-109). $\kappa$ is chosen before, on nonzero coefficients of both. Such residuals are refused by the checks of the reference; the test builds the reference by hand |

<a id="solver-tests"></a>
### Tests of the solver

- *Steps.* Rational systems of the exact program in four types: every $z_k$ against the exact least-squares solution, for well-conditioned **regular** systems within $64nke\,\operatorname{cond}(A)\operatorname{cond}(M)\max|z_k|$; if the exact $z_k$ is zero, with the largest element of the solution in place of $\max|z_k|$. The function returns its last vector only: $z_k$ is obtained by a run with `max_iterations` $=k$ and a positive threshold that is not reached **before** step $k$. It starts at zero; the exact case with a start $z_0$ is run for $y-Az_0$ and compared with $z_k-z_0$. For singular systems the condition number is infinite: there the residual is tested, and the least $M$-norm in the exact program alone. Orders up to 60 with prescribed spectra, positive, indefinite, singular and solvable.
- *Table.* A list of the 8 combinations of rows 1 to 3 written out by hand, with row 0 in front of each; then runs that produce each collision by a product with a planted error: closed space at the limit; success at the last step; $s$ exactly one half of the value before, just above it, exactly the threshold; an estimate that is too good and is corrected by the recomputed residual; a restart after a wrong product. The number of products equals steps plus residual checks, with a step that is left out counted.
- *Ends.* No unknowns; $y=0$; $n=1$; $A=0$; not solvable; `max_iterations` 1.
- *Range.* $y$ or $A$ scaled towards both ends of the range of each type, $10^{\pm30}$ in binary32 and $10^{\pm200}$ in binary64, the threshold scaled with $y$, since zero steps would otherwise be the correct result for a small $y$: the scaled solution and no overflow. A NaN or an infinity in $y$, a product, $M^{-1}$, a recomputed residual and a Ritz value, each at the first step and at the limit; an overflow in a rotation. $M$ not positive, with a vector that is visited and shows it. Options that are not finite or out of range; an exception thrown by the caller's function.
- *Observations.* $\operatorname{diag}(1,-1)$ with $(1,1)$ and with $(1,0)$: seen and not seen. The first Ritz value zero of a regular matrix alone sets no flag. $\operatorname{diag}(1,h)$ with $h$ far below the resolution, $y=(1,1)$ and $y=(1,0)$: `near_singular` seen and not seen. The matrix of order three of the design with $h=2^{-11}$ and $h=2^{-3}$, two steps: $\beta_3$ and $\theta$ are the same, only $\beta_3|u_2|$ decides. The binary32 example of the [design](../design/linear-algebra.md#solver-observations) with both signs. Flags kept over a new cycle. The resolution changes neither steps nor outcome.

### Tests of the response

- *Fixture* in four types and MPFR with 512 bits: the RHF and UHF cases of part A, dropped modes, unequal and empty spins, all electrons frozen. Unequal **numbers** of frozen orbitals come from hand-made views only, since the energy has one count; different frozen columns of equal number are a case of their own. ROHF is a test of the refusal.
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
**Open calibrations of part B**, made on the molecules above and the regression molecules of M5 and M6, recorded with all numbers: (1) $m_0$: number of steps for 0.01, 0.03, 0.1, 0.3, 1 hartree; (2) default of `mp2_response`: residual reached in each type; it is raised only if a correct run cannot reach it, for all types by one formula; (3) resolution $\tau_{\mathrm S}/m_0$: the flags on molecules with a known null vector and with a known small negative eigenvalue; (4) the limit of 100 steps; (5) the size of the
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

| Item before the code of part B | State |
| --- | --- |
| Notation, references | [Symbols](../formulation/notation.md#m10-response-notation), [bibliography](../references/bibliography.md#m10-gradient-references) |
| Notes, derivation, formulation, IDs | [Notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-comparison); [response](../derivations/gradients/orbital-response.md), [solver](../derivations/linalg/minimum-residuals.md); [registry](../provenance/equation-id-registry.tsv) |
| Assumptions | [RSP-AS-001 to 004](../derivations/gradients/orbital-response.md#assumptions), [MNR-AS-001, 002](../derivations/linalg/minimum-residuals.md) |
| Verification strategy, independent oracle | This part; the verifier is planned |
| Review of the documents | By an AI agent, 2026-12-26; findings judged and entered by another. No human review |
| Acceptance by the owner | Open |

Part B is accepted when every row is met or its failure is explained and decided, the calibrations are recorded, and the outputs of all programs are unchanged. It does not need the ROHF response.
