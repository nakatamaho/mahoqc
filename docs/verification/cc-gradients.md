# Verification of the coupled-cluster gradients

M11, accepted by the owner and closed on 2027-01-01. Record of part A, plan for parts B to F, and results of [part B](#part-b-results), of [part C](#part-c-results) and of [both together](#part-bc-results), implemented, reviewed and judged on 2026-12-30 by AI agents and accepted by the owner on the same day, of part D ([library](#part-d-results), [measurements](#part-d-measured)), [reviewed and judged](#review-d) on 2026-12-30 and accepted by the owner on the same day, and of [part E](#part-e-results), implemented on 2026-12-30, [reviewed and judged](#review-e) and accepted by the owner on 2026-12-31. [Part F](#part-f-results) was implemented on 2026-12-31 and [reviewed and judged](#review-f) on 2027-01-01 and accepted by the owner on 2027-01-01. At the end: [closure run](#closure-run), [exit criteria](#exit-criteria) and [what the owner accepted](#owner-acceptance). Record and plan of part A proposed, [reviewed and judged](#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. All limits below were written down **before any C++ code of M11 exists**. [Design](../design/cc-gradients.md), [conventions](../formulation/cc/cc-gradient-conventions.md), [notes with the owner decisions](../notes/cc/m11-cc-gradients-notes.md#scope), [parts](../../ROADMAP.md#m11-parts).

*Three questions.* Source fidelity: the [comparison with the papers](../notes/cc/m11-cc-gradients-notes.md#comparison) was made by AI agents on page images; a [second reading](#source-fidelity) followed in part F. Mathematical correctness: the [exact programs](#symbolic) and the [verifier](#oracle). Implementation correctness: parts B to F.

*Length.* Each part adds one section of results with the numbers that decide, failures and open points. Tables of every case, histories of corrections and lists of trees and kernels do not belong here.

<a id="part-a"></a>
## Part A: documents and verifier

<a id="symbolic"></a>
### Exact programs

Rational numbers, finite models with random integers; a proof for the sizes that are run and no others. 42 control comparisons among them must fail and do.

| CTest | Shows | Seconds |
| --- | --- | ---: |
| `symbolic-cc-multipliers` | [`CCG-TR-001` to `007`](../derivations/cc/ccsd-multipliers.md#multiplier-checks): Lagrangian, transpose of the Jacobian, every density element against operators on determinants, spin blocks, closed shell, ladder, $\Theta$, inexact amplitudes | 3 |
| `symbolic-cc-triples-gradient` | [`CCG-TR-008` to `012`](../derivations/cc/triples-gradient.md): sources, densities and weights, equal levels, rotations, spin blocks, closed shell | 3 |
| `symbolic-cc-gradient-derivative` | [`CCG-TR-013`, `014`](../derivations/gradients/coupled-cluster-gradients.md#gradient-checks): response at a residual; total derivative for RHF, UHF and ROHF with a frozen core and a changing overlap, both models | 15 |
| `symbolic-cc-gradient-matrices` | `CCG-TR-015`, `017` to `020`: matrices as derivatives, energies, traces, inversion of the spin sum, AO weights, full CI of two electrons | 20 |
| `symbolic-cc-gradient-energy` | `CCG-TR-016`: the corrected energy has no error of first order, UHF and ROHF | 10 |

In `CCG-TR-015` the added two-electron operator is general: every element that the symmetries of [`CCG-EQ-063`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-063) leave free has a random number of its own, so that it is no set of repulsion integrals.
They run in every configuration with SymPy, and the CI requires all five by name.
*Not covered:* dropped overlap modes with a coupled-cluster density (the term contains nothing of the method), the inequality [`CCG-EQ-120`](../derivations/cc/ccsd-multipliers.md#ccg-eq-120), the corrected energy of RHF with exact numbers, singular Jacobians.

<a id="oracle"></a>
### Independent verifier

[`cc-gradient-oracle.py`](../../tools/reference/cc-gradient-oracle.py) with [`cc_gradient_operators.py`](../../tools/reference/cc_gradient_operators.py) calculates multipliers and density matrices of CCSD and CCSD(T) for small models with random real integrals. It applies creation and annihilation operators one at a time to determinants and contains no working equation: no formula of a residual, a multiplier equation, a density or a triples numerator, no spin block and no closed-shell form.

- The amplitudes solve the projections [`CC-EQ-003`](../formulation/cc/cc.md#cc-eq-003). The derivative [`CC-EQ-024`](../formulation/cc/cc.md#cc-eq-024) is built as a matrix, one excitation at a time, and the multipliers solve the transposed linear system, for CCSD(T) with the derivative of $E_{(\mathrm T)}$ on the right.
- The matrices of orders one and two are expectation values between the left state $(1+\hat\Lambda)e^{-\hat T}$ and the right state $e^{\hat T}|0\rangle$, symmetrized.
- $E_{(\mathrm T)}$ is that of [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030) in any orbitals. It is linear in each of its operators, so its derivative along one amplitude, Fock element or integral is the same expression with the operator of this element. For Fock elements inside a space the linear equations of the triples are differentiated. The formulation uses a multiplier of the triples instead; the verifier does not.
- Arithmetic uses integers in units of $2^{-768}$ and no library.

*Models.* `uhf-close-levels`: all spin blocks and two pairs of levels $2^{-30}$ apart; `rohf-core`: different frozen orbitals of the spins; `uhf-no-beta`: four alpha electrons without a beta electron; `rhf-core`: a closed shell with one function outside the orbital space. Three have a frozen core, all have nonzero occupied–virtual Fock elements.

*Evidence.* (1) Along a random change of all one- and two-electron integrals at fixed orbitals the derivative of the converged energies, amplitudes solved again, agrees with the matrices to $3\cdot10^{-119}$ for both models and all four cases. The comparison fails by $2\cdot10^{-4}$ or more if one element of the triples density is left out. (2) Energies from the matrices, traces, absence of frozen indices and equality of the spins of the closed shell hold to $10^{-192}$. (3) $\Theta$ of CCSD(T) agrees with the exact derivative of its two-electron term with respect to the coefficients. (4) In orbitals turned inside the active spaces, where the Fock matrix is not diagonal, energies and matrices are the same to $2\cdot10^{-230}$. (5) The M9 verifier gives the same reference, CCSD and triples energies for two of the cases and a vanishing residual.

*What this does not show.* The derivatives compare the verifier with itself; its energies rest on point 5 and on the [M9 record](cc.md#independent-verifier). Orbitals are fixed, so the orbital response is not tested here.

*Fixture.* [`cc-gradient-fixture.txt`](../../modules/cc/tests/data/cc-gradient-fixture.txt), 170 significant digits, 1.65 MB; the format is described at the head of the program. Two generations, with different versions of Python and numbers of processes, gave the same bytes. The test `cc-gradient-oracle-fixture` generates it again, compares the text and repeats checks 1 to 4 in about 16 s. Python alone, so that nothing can skip it.

*Design.* What the [design](../design/cc-gradients.md) says beyond the formulation was evaluated once on the case `rhf-core`, outside the repository, in binary64: the list of contractions for $\Theta$ is complete, the counting of both passes gives sources, densities and energy, the check `energy_one` is an identity for both models, and $\Gamma^{\alpha\alpha}$ follows from $\Gamma^{\alpha\beta}$; all within $5\cdot10^{-16}$. This only showed that the text can be implemented; parts B, C and E test the code.

<a id="review-a"></a>
### Review and judgement

Reviewed on 2026-12-30 by Pi, GPT 6.3 Astra, with calculations of its own: printed formulas with integer models, the text of the fixture with 70 digits, the verifier and all five exact programs run once, statements of the design against the headers and sources. Judged on the same day by Pi, Claude Opus 5.6, the model of the authors, who checked each finding and each correction again. No human has reviewed part A. Twelve findings, all applied:

| Finding | Change |
| --- | --- |
| The stream of the gradient put the weights of the triples, which belong to bare coefficients, into an array that is transformed with $X$ and $Y$ | The slice is turned into that frame [first](../design/cc-gradients.md#stream). On the case `uhf-close-levels`, singles up to 0.08, against the dense sum over functions: error $2\cdot10^{-5}$ of $1.5\cdot10^{-2}$ before, $3\cdot10^{-18}$ after |
| The limit for the energies of the two passes was zero for $U=-2W$, although energy and rounding are not | Product rule with a [scale for each factor](../design/cc-gradients.md#triples). In binary32, two orders of summation, twelve models with one triple and this cancellation: the old limit refused nine, the new one none |
| Two orders of errors contradicted each other; `check_triples` of M9 would have enforced its own plan | The [common run](../design/cc-gradients.md#cc-run) decides; the private checks of M9 are called without that plan |
| The fixture has no whole CCSD(T) matrix of order two for three cases, and the plan did not say so | The $\lambda$ of each comparison is named in parts [B](#part-b), [C](#part-c) and [E](#part-e). No new data |
| Normalization of the Lagrangian without the term of a changed $\lambda$; full CI statement without "unrelaxed"; names for ROHF | [Conventions](../formulation/cc/cc-gradient-conventions.md#ccg-eq-002) and [density matrices](../formulation/gradients/coupled-cluster-gradients.md#density-matrices) made precise. No equation changed |
| The test of the matrices as derivatives used changes with the symmetry of real integrals only | General operators, without more time |
| Result types, tests that could not be carried out as written, reading table, statement on the shorter route | Corrected in the design, this plan, the [notes](../notes/cc/m11-cc-gradients-notes.md#sources) and the [provenance](../provenance/derivation-map.md#m11-documents-provenance) |

<a id="limits"></a>
## Rules for all limits

- **Rounding budget** of a computed number: $64\,n\,e$ times the same sum with the magnitude of every factor, $n$ the number of functions. The test forms the magnitudes in the widest type of the build with dense spin-orbital loops from [`CCG-EQ-007`](../formulation/cc/ccsd-multipliers.md#ccg-eq-007) to [`CCG-EQ-014`](../formulation/cc/ccsd-multipliers.md#ccg-eq-014) and [`CCG-EQ-043`](../formulation/cc/triples-gradient.md#ccg-eq-043) to [`CCG-EQ-045`](../formulation/cc/triples-gradient.md#ccg-eq-045), which the library does not contain. *Reason:* each sum has at most a few times $n$ terms at each of a few steps; 64 is the factor of M9 and M10, where correct code used a small part of it, with [few exceptions](mp2.md#rohf-step-2-second-gate) that are recorded. It is empirical and no bound.
- **Energy differences**, five-point formula: $\delta(h)=[8(E_{+h}-E_{-h})-(E_{+2h}-E_{-2h})]/12h$ with $h$ and $h/2$, six energies for a component. Limit $2\lvert\delta(h)-\delta(h/2)\rvert$ plus a floor. *Reason:* the error at $h/2$ is $\tfrac1{15}$ of this difference if $h^4$ leads. The floor covers noise and holds only if the noise, from the residuals reached at every point, is **shown** to be below it.
- **A missed limit** is examined and reported. Neither limit nor factor is widened to pass; a change is an owner decision with the numbers.
- *Weak in binary32:* where the budget exceeds a tenth of the number tested, the test says so in its output, and the evidence is that of the wider types.

**Not tested again,** because M9 and M10 have it: amplitudes, energies, numerators, references, semicanonical step and core; the response matrix and its solver with their range rules; derivative integrals, separable weight, sum rules, covariance; carried orbital sets and gates of the paths. One case shows that each is connected.

**Planted faults,** two in the whole milestone, each in a copy of the code:

| Fault | Must be found by | Why this one |
| --- | --- | --- |
| Closed shell: the spin sum $\bar s$ [`CCG-EQ-055`](../formulation/cc/triples-gradient.md#ccg-eq-055) added in place of the converted source [`CCG-EQ-058`](../formulation/cc/triples-gradient.md#ccg-eq-058) | Part C, source against the fixture; part B, $\lambda$ of CCSD(T) | The energy does not change, the multipliers still converge, and `energy_one` holds for every $\lambda$ |
| $D'_{mi}$ of [`RSP-EQ-028`](../formulation/gradients/orbital-response.md#rsp-eq-028) left at zero | Part D, energy differences with a frozen core, for each reference | No check of a run that has a limit sees it: trace, `energy_one` and net force stay right |

<a id="part-b"></a>
## Part B: multipliers and densities of CCSD

| Check | Input | Limit and reason |
| --- | --- | --- |
| `free_row` and `two_electron` against direct sums | Random nonsymmetric coefficients, both spins, each place of the outer hole, unequal sizes, empty shapes, three particles with the switch; both backends, every type | Rounding budget. Refusals of the base class by kind |
| Transposed ladder and ladder with a free AO row by the unchanged operation | The same | Rounding budget |
| $\langle\lambda,\mathsf Jr\rangle+\partial E(r)=\langle\eta,r\rangle$ | Random $t$, $\lambda$, $r$, spin blocks and closed shell, frozen core, $f_{ia}\ne0$. $\mathsf Jr$ from the residual of M9: $\Omega$ is a polynomial of degree four, so that the five-point formula with step one is exact | Rounding budget of both sides. Independent of the new equations, and away from the solution, where a compensated fault cannot hide |
| $\eta$ at the $\lambda$ of the fixture, for CCSD, and for CCSD(T) with its source | All four cases, every type | Rounding budget; the exact value is zero |
| Solved $\lambda$ against the fixture | The same | $100\,(\tau_\lambda+\text{budget})/\lvert\Delta\rvert_{\min}$. *Reason:* the error is the residual times the inverse Jacobian; 100 allows an inverse a hundred times that of its diagonal, for models that plain steps solve |
| $D^{(0)}$, $\Theta$ at the $t$, $\lambda$ of the fixture | At $\lambda$ of `ccsd` against `correction` and `theta` of `ccsd`; at $\lambda$ of `ccsd(t)` against `ccsd(t)` minus `triples`, because the triples are not there yet. All cases, every type | Rounding budget |
| Blocks of $\Gamma_{\mathrm c}$ from the held blocks | At $\lambda$ of `ccsd` against `connected ccsd`; the fixture has no such blocks at the other $\lambda$ | Rounding budget |
| Closed shell against spin blocks: $\eta$, $D^{(0)}$, $\Theta$ | A larger model, 4 holes and 5 particles, arbitrary $t$, $\lambda$ | Sum of both budgets |
| Memory | Counter equals at most the plan, bytes of the [design table](../design/cc-gradients.md#memory); refusal one byte below; equal bits with any accepted limit | Exact |
| `mahoqc-cc` over all regression and sample inputs, before and after | | Equal bytes but `run` and `provenance` |

*Measured, not limited:* the attainable $\lVert\eta\rVert$ in units of $e\,n_{\mathrm r}$ and the number of evaluations beside that of the amplitudes, for the molecules of the [M9 calibration](cc.md#residual-default) up to 60 functions. The default of $\tau_\lambda$ stays if correct runs come to rest below half of it; otherwise the owner gets the numbers.

| Test | Expected time, Release / sanitizers | Run |
| --- | ---: | --- |
| `cc-gradient-backend-<type>` | 1 s / 5 s | Every CI run |
| `cc-multipliers-<type>` | 1 s / 20 s | Every CI run |
| `cc-densities-<type>` | 1 s / 20 s | Every CI run |
| `cc-gradient-memory` | below 1 s | Every CI run |

<a id="part-b-results"></a>
### Results of part B

Implemented on 2026-12-30 by Pi, Claude Opus 5.6; [reviewed and judged](#review-b), accepted by the owner on 2026-12-30. [`multipliers.hpp`](../../modules/cc/include/mahoqc/cc/multipliers.hpp), [`densities.hpp`](../../modules/cc/include/mahoqc/cc/densities.hpp), two operations in [`contraction.hpp`](../../modules/cc/include/mahoqc/cc/contraction.hpp). Every limit of the plan is met; none was changed. Kernel Haswell; Release with all four types, Debug with sanitizers.

| Check | Result |
| --- | --- |
| `free_row`, `two_electron`, both forms of the ladder | Equal to direct sums, **exactly**: small integers in every type, complex ones in the dense backend. `free_row` is also the transpose of `block` |
| Transpose of the Jacobian | Exact with integers in binary64, binary128 and MPFR, spin blocks with a frozen core and unequal spins, closed shell |
| $\eta$ at the $\lambda$ of the fixture | At most $3.1\cdot10^{-4}$ of the budget. The budget is generous here, because the magnitudes of four transformations multiply |
| Solved $\lambda$ | Largest error over the limit: $3\cdot10^{-5}$ in binary32, $1.3\cdot10^{-3}$ in binary64 ($6\cdot10^{-13}$ against $4\cdot10^{-10}$), $2.2\cdot10^{-3}$ in the wider types. In **binary32** the limit, 0.1, is as large as $\lambda$ and shows nothing by itself; the test prints "weak" |
| $D^{(0)}$, $\Theta$ | At most $7\cdot10^{-3}$ of the budget, both models, over all orbitals with the frozen ones |
| Blocks of $\Gamma_{\mathrm c}$ from the held blocks | At most $2.4\cdot10^{-2}$ of the budget, all records of `connected ccsd`, closed shell included |
| 4 holes, 5 particles | Both forms agree within $1.4\cdot10^{-5}$ of the sum of the budgets, and with the dense definition |
| Memory | Bytes of the [design table](../design/cc-gradients.md#memory) exactly, CCSD(T) with order two included; nothing beyond the plan by the counter and by `operator new`, also with more holes than particles; refusal one byte below; equal bits at the plan and at the default limit. Without an excitation no held byte and no array of rank four |
| `mahoqc-cc` | 34 inputs, 30 with results and 4 that end in an error: all of the output but `run` and `provenance`, exit status, messages and 89 side-car files equal to those of the program of `4f8eb05` |

*Spin sum of the source.* The [first planted fault](#limits) as an argument: with $\bar s$ in place of the converted source the solver converges in binary64 to a $\lambda$ that misses the fixture by more than ten limits. The code itself is mutated in part C.

*Two deviations from the plan.* The magnitudes of the budgets are formed in binary64 in every build: sums without cancellation need no wider type. In binary128 and MPFR $\tau_\lambda$ is $2^{-60}$ in the comparison of $\lambda$, inside its limit, to save evaluations; with 256 bits the closed shell is solved in its own form only, and the test runs in five parts (`cc-multipliers-mpfr-<part>`).

<a id="part-b-measured"></a>
**Attainable residual.** Molecules and geometries of the [M9 calibration](cc.md#binary32-residual) with 13 to 60 functions, 24 systems, RHF, UHF and ROHF, by [`measure_multipliers.cpp`](../../modules/cc/tests/measure_multipliers.cpp). Largest residual of rows 21 to 40 after the default run stops:

| | binary32 | binary64 |
| --- | ---: | ---: |
| $\lVert\eta\rVert/(e\,n_{\mathrm r})$, 23 systems | 0.1 to 2.0 | 0.1 to 1.5 |
| H6 chain | 12 | 4.7 |
| $\lVert\Omega\rVert/(e\,n_{\mathrm r})$ of the amplitudes | 1.5 to 18 | 1.4 to 15 |
| Least default over residual | **2.7** (H6 chain), then 16 | 470 |
| Evaluations of $\lambda$; of $t$ | 4 to 7; 6 to 9 | 11 to 22; 13 to 25 |

Every run comes to rest below half of the default, so that by the rule of the plan $\tau_\lambda=\max(8e^{3/4},32\,e\,n_{\mathrm r})$ **stays**. The window begins later than that of M9: in the first twenty rows the residual still falls, in binary64 always, for the H6 chain slowly.

*Times* of the tests: at most 5 s in Release; with sanitizers at most 15 s (`cc-multipliers-mpfr-uhf-close-levels` and `-uhf-no-beta`), the others below 11 s.

*Found while writing:* one wrong exchange in $c_{klcd}$ of the closed shell, by the records of `connected ccsd` and by $\Theta$; the equations of the multipliers do not contain this block.

The owner confirmed this default of $\tau_\lambda$ on 2026-12-30. *Open:* nothing here tests orbitals of a molecule beyond the measurement.

<a id="review-b"></a>
### Review and judgement of part B

Reviewed on 2026-12-30 by Pi, GPT 6.3 Astra, with an own calculation over determinants: $\eta$, $D^{(0)}$, $\Theta$ and the held blocks agree in 24 comparisons in binary64, unequal spins, frozen pairs and sources included, within $1.4\cdot10^{-16}$. No error in an equation, sign or factor was found. Judged on the same day by Pi, Claude Opus 5.6, the model of the author. No human has reviewed part B. Two findings, both applied:

| Finding | Change |
| --- | --- |
| Without an excitation `connected_blocks` still held $o^4$ and $o_\alpha^2v_\beta^2$ zeros and made ring buffers, although the plan of that phase is zero: with 16 functions 0.5 MiB for a full closed shell, 1 MiB for full alpha and empty beta | [Empty blocks](../design/cc-gradients.md#empty-blocks): no held byte. Empty blocks in a space with excitations, one spin alone included, are refused, and so are blocks with elements in a space without one. The common run does not form $\Omega$ again there |
| Four places still called part A not accepted; the provenance named no implementation | Corrected |

<a id="part-c"></a>
## Part C: triples

| Check | Input | Limit and reason |
| --- | --- | --- |
| Source, $D^{(\mathrm T)}$ with all off-diagonal elements, $\mathcal G$, $\mathcal H$, $\mathcal K$ element by element, $\Theta^{(\mathrm T)}$ | Four cases of the fixture, every type, full weights; averaged weights against the average of the full ones | Rounding budget with $\lvert t_3\rvert$ from the magnitudes of the numerators over $\lvert\Delta\rvert$. `uhf-close-levels` has the same budget: levels $2^{-30}$ apart must cost no digit |
| [`CCG-EQ-046`](../formulation/cc/triples-gradient.md#ccg-eq-046), [`CCG-EQ-047`](../formulation/cc/triples-gradient.md#ccg-eq-047) | A larger model, arbitrary $t$ | Rounding budget. The second needs the off-diagonal blocks and knows nothing of the loops |
| Closed shell against spin blocks | 4 holes, 5 particles: all kinds of triples, two equal holes or particles included, in both passes | Sum of both budgets |
| Energy of pass 1 against `evaluate_triples` of M9, the sum and each of its three parts; of pass 2 against pass 1 | Every case | The [limit of the design](../design/cc-gradients.md#triples), for a part with $X$ of this part |
| The same with cancellation | Three holes and three particles of one spin, $f_{ia}$ scaled so that $U=-2W$ up to rounding: $y\approx0$ and $E_{(\mathrm T)}\ne0$; amplitudes and integrals scaled so that $W^2$ leaves the range of the type and the energy does not | The run is accepted, the limit is finite and not zero |
| No triple: two active electrons | Both forms | Exact zeros, no request to the backend, no smallest denominator |
| One spin without electrons, triples of the other | `uhf-no-beta` | Nonzero results of alpha; no block or request with beta |
| A denominator at the gate | | The refusal of M9 |
| Memory | As part B | Exact |

*Calibration:* largest share of the limit of the two passes per type, as for `energy_one` in part D.
*Measured:* time of both passes and of the energy alone for $n=60$, $o=8$ and $n=100$, $o=10$, alone on the host, one thread. The counts give a ratio of 4.3; the time of pass 2 decides nothing but is reported to the owner if the ratio exceeds 8.
*Planted fault 1* is run here.

| Test | Expected time, Release / sanitizers | Run |
| --- | ---: | --- |
| `cc-triples-gradient-<type>` | 1 s / 25 s | Every CI run |
| `cc-triples-gradient-model` (binary64) | 1 s / 10 s | Every CI run |

At most three active holes of a spin in software arithmetic, as in M9.

<a id="part-c-results"></a>
### Results of part C

2026-12-30, by Pi, Claude Opus 5.6; [reviewed and judged](#review-c), accepted by the owner on 2026-12-30. Library code, no program changes. Every limit of the table above is met. In binary32, binary64, binary128 and MPFR(256): the fixture with the energies, cancellation, no triple, refusals, equal numbers with any accepted limit of the memory, and the limit of the two passes against its formula. In binary64 only: the identities, the closed shell against spin blocks with 4 holes, the bytes of the plan, the requests to `operator new` and the memory of $\Theta^{(\mathrm T)}$. No factor was changed.

| Check | Largest share of its limit, over the types |
| --- | --- |
| Fixture, four cases in spin blocks and `rhf-core` also as closed shell, full and averaged weights: source / density / $\mathcal G$, $\mathcal H$, $\mathcal K$ / $\Theta^{(\mathrm T)}$ | $5\cdot10^{-6}$ / $7\cdot10^{-5}$ / $1\cdot10^{-4}$ / $2\cdot10^{-6}$ |
| Identities, 4+3 holes and 4+5 particles, one frozen orbital, binary64 | $1\cdot10^{-5}$; rotations $6\cdot10^{-7}$ |
| Closed shell against spin blocks, 4 holes, 5 particles, binary64 | $7\cdot10^{-5}$ |
| Energies: pass 1 against M9, its parts, pass 2 against pass 1, the record of the fixture | $2\cdot10^{-5}$ |

- *Weak in binary32:* the budget exceeds a tenth of the number for all of $\Theta^{(\mathrm T)}$, nearly all nonzero elements of the source, half of the density and a tenth of the weights. The evidence for these is that of the wider types.
- *Budgets.* The magnitudes are summed in binary64 for every type and not in the widest one: sums without cancellation need no more digits. The other steps are those of the rules.
- *Cancellation.* With $U=-2W$ and the Hamiltonian scaled by $2^{\pm80}$, $2^{\pm540}$, $2^{\pm8300}$ (binary32, binary64, binary128) $W^2$ leaves the range, the run is accepted and the limit is finite and not zero. MPFR has no such range; it runs unscaled.
- *Memory.* The exact bytes and all six numbers in MiB of the design; what `operator new` was asked for is not below the count, and above it by at most the matrices of the result and 4096 bytes for names and function objects; a limit one byte below is refused. With an accepted limit all energies, limits, the least denominator, source, density and weights compare equal as numbers. $\Theta^{(\mathrm T)}$ with 15+11 holes and 1+5 particles takes 9061 of the 9317 elements of its plan, more than the slices of the particles alone would allow.
- *M9 unchanged:* `mahoqc-cc` with the moved and with the former source of the triples, all 36 regression and sample inputs of M9, all types: equal output but `run` and `provenance`, equal side-car files. `cc-triples` and `cc-memory` pass.
- *Planted fault 1* is found by the fixture (in every type tried) and by the comparison of the two forms, also if only the doubles are not converted. In binary32 the doubles miss the limit by a factor of 1.2 only.

- *Limit against its formula,* [`triples_limit.hpp`](../../modules/cc/tests/triples_limit.hpp): all four limits, both forms, term by term with an exponent beside each number. Scales of integrals, levels, singles, doubles and mixed Fock block are drawn one without the other over the range of the type, 120 draws and 14 chosen cases. Largest relative difference $3\cdot10^{-7}$ in binary32 and $1.5\cdot10^{-14}$ otherwise, allowed $6\cdot10^{-5}$ and $1.5\cdot10^{-11}$; the formula is summed in binary64 for every type. A limit beyond the range is refused in each of the 34 to 39 draws that have one. MPFR is tested with the exponents of binary64.
- *Long sum:* $2^{25}$ equal terms in binary32 within $9\cdot10^{-8}$; a plain sum stops at half of it.

*Found by the tests:* for three equal spins $y$ did not vanish exactly for two equal particles and gave $10^{-21}$ where the weights are zero; such elements are now [set to zero](../design/cc-gradients.md#triples-implemented). By reading: one of the sums of $\lvert t\rvert$ in the limit ran over particles in place of holes.

<a id="review-c"></a>
**Review and judgement of part C.** Reviewed on 2026-12-30 by Pi, GPT 6.3 Astra, with direct spin-orbital sums of its own for eleven models in binary64: no error in an equation, sign or count. Judged on the same day by Pi, Claude Opus 5.6, the model of the author, who repeated each finding and each check after the correction. No human has reviewed part C. Seven findings, all applied:

| Finding | Change |
| --- | --- |
| Finite input could make the calculation of the limit run without end, because an infinite or zero number entered `RangeSum` | One arithmetic for the whole limit: [numbers with an exponent beside them](../design/cc-gradients.md#triples-implemented), rounded to the type at the very end. Numbers that are not finite are refused before a sum |
| The limit overflowed, or lost a term of a fifth, where the formula does not | The same |
| In binary32 the plain sums stopped growing: 71 % of the limit for 10 holes and 64 particles | The same, with compensated blocks: the ratio is 1.000 |
| A pointer was moved beyond the end of its array, without being read | Offset from a fixed base |
| Empty weights for a space with triples gave $\Theta=0$ | `internal_error`; both directions tested |
| The statement of what was tested in which type was too wide | This section; the comparison of runs includes $\mathcal K$, the parts of the energy and the least denominator |
| The [plan of the densities](../design/cc-gradients.md#memory) had no slice with two holes | $\max(v_\sigma,o_\sigma)^2v_\tau$ in place of $v_\sigma^2v_\tau$ |

*Found by the judge:* energies below the normal numbers have an absolute error, and a limit that rounded to zero refused a correct run (difference $10^{-323}$ hartree). A difference below the smallest normal number is now accepted.

<a id="pass-limit-calibration"></a>
**Calibration of the limit of the two passes,** [`measure_cc_triples_gradient`](../../modules/cc/tests/measure_triples_gradient.cpp) `passes`, converged amplitudes of water (closed shell and spin blocks) and OH (UHF, ROHF), 6-31G, MPFR in STO-3G; binary64 also water and CH3 (ROHF) in cc-pVDZ:

| | binary32 | binary64 | binary128 | MPFR(256) |
| --- | ---: | ---: | ---: | ---: |
| Pass 2 against pass 1, share | 9.7e-7 | 9.7e-7 | 1.7e-6 | 1.6e-5 |
| Pass 1 against M9, largest share with its parts | 2.9e-6 | 2.4e-6 | 3.2e-6 | 7.7e-6 |
| Limit over $\lvert E_{(\mathrm T)}\rvert$, water, closed shell | 0.55 | 1.0e-9 | 8.8e-28 | 5.3e-71 |

The corrected arithmetic of the limit changes none of these numbers. The largest share of all runs, tests included, is $2.1\cdot10^{-5}$, $1.4\cdot10^{-5}$, $1.4\cdot10^{-5}$ and $1.6\cdot10^{-5}$ in the order of the types. In binary32 the limit is half of the energy itself, so that the check finds gross errors only. A factor of 1 in place of 64 would still leave a share of $1.4\cdot10^{-3}$. The factor stayed 64 until the decision [after part D](#part-d-calibration).

<a id="pass-times"></a>
**Times,** the same program, `time`, closed shell, synthetic binary64 data, one thread, Release, GCC 15.2, on a shared host; processor time in seconds, after the review:

| $n$, $o$ | Energy alone (M9) | Both passes with the integrals | of which integrals | pass 2 | Ratio | Peak bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24, 5 | 0.018 | 0.059 | 0.001 | 0.019 | 3.3 | 968328 |
| 60, 8 | 1.9 | 4.4 to 4.5 | 0.06 | 1.3 | 2.4 | 21988992 |
| 100, 10 | 25 | 57 | 0.6 | 16.6 | 2.3 | 121547200 |

The ratio is below the 4.3 of the counts, which leave out the repeated slices of M9, and far below 8. The arithmetic of the limit costs 5 % of both passes for $n=60$ (4.24 s before, 4.45 s after, runs in turn) and 3 % for $n=100$.

| Test | Release, all types | Sanitizers |
| --- | ---: | ---: |
| `cc-triples-gradient-<type>` | below 0.2 s; binary128 1.2 s | binary32, binary64 2.7 s; binary128 3.5 s |
| `cc-triples-gradient-mpfr-fixture`, `-models`, `-limits` | 0.9 s, 0.1 s, 2.4 s | 7.9 s, 1.1 s, 26 s |
| `cc-triples-gradient-model` | 0.2 s | 3.4 s |

As one test MPFR took 35 s with sanitizers, more than the 25 s of the plan, which the join found; it now runs in three parts without a change of what is tested. The comparison of the limits is still 1 s above the plan.

Shares for larger real molecules and the factor: [part D](#part-d-calibration).

<a id="part-bc-results"></a>
### Parts B and C together

Joined on 2026-12-30 by Pi, Claude Opus 5.6, the model of the authors: `correlated_densities` [adds](../design/cc-gradients.md#join) the triples, and one row of the [memory plan](../design/cc-gradients.md#memory) covers the slices of both parts. Tests in [`test_densities.cpp`](../../modules/cc/tests/test_densities.cpp) and [`test_memory.cpp`](../../modules/cc/tests/test_memory.cpp), run as `cc-densities-<type>` and `cc-gradient-memory`. No limit was changed.

Reviewed on the same day by Pi, GPT 6.3 Astra, without a finding. Its own calculation of the source, the multipliers, $D^{(0)}$ and $\Theta$ of CCSD(T), from determinants and direct spin-orbital sums for random models of 5 orbitals with 3 and 2 electrons and with two pairs, agrees in every element within $1.2\cdot10^{-15}$ in binary64. No human has reviewed the join.

| Check | Result |
| --- | --- |
| $D^{(0)}$, $\Theta$ of CCSD(T) **as a whole** at $t$, $\lambda$ of the fixture, four cases in spin blocks and `rhf-core` also as closed shell, every type; budget: the sum of those of both parts | At most $1.6\cdot10^{-3}$ of the budget |
| Averaged against full weights | $D^{(0)}$ equal; $\Theta$ within $1.1\cdot10^{-5}$ of the budget |
| From the energies on, binary64, both forms: `solve`, `triples_derivative`, `solve_multipliers` with its source, `connected_blocks`, `correlated_densities` | $t$, $\lambda$ off by at most $5.2\cdot10^{-13}$, limit $4.6\cdot10^{-10}$ to $6.9\cdot10^{-10}$; densities at most $9.4\cdot10^{-5}$ of their limit |
| The same with two electrons | No source, and every number that of CCSD |
| Closed shell against spin blocks, 4 holes, 5 particles, arbitrary $t$, $\lambda$ | $2\cdot10^{-5}$ of the sum of the budgets |
| Missing, foreign, unsymmetric and nonfinite contributions; spaces without a triple and without an excitation | Refused, or zeros accepted, as [designed](../design/cc-gradients.md#join) |
| Memory with the triples | Runs at the plan, refused one byte below; what `operator new` was asked for stays within it |
| More holes than particles: largest slice with its workspace against its term of the plan alone | 31 holes, 3 particles, closed shell: 104931 of 108399 elements, with the particles alone 78887. 15+11 holes, 1+5 particles: 11311 of 11567 |

*Limits of the chain.* That of $t$ and $\lambda$ is the one of the [plan](#part-b) for a solved $\lambda$, with $\tau_r+\tau_\lambda$. The densities are compared with the growth of their magnitudes if every amplitude grows by this number, plus the budget; the magnitudes are polynomials without a negative coefficient, so that this bounds the change. This rule was written before the first run. $\Theta^{(\mathrm T)}$ reaches 870 to 2700 times these limits.
*Weak in binary32:* 164 of the 2416 comparisons with a nonzero number of CCSD(T) as a whole; in the wider types none.

*Run of both parts,* `ctest -L cc` without `long`, regressions and samples, on 2026-12-30: 68 of 68 tests with sanitizers and the default types, 102 of 102 with sanitizers and all types, 102 of 102 in Release with all types, no compiler warning. Afterwards only the MPFR test of the triples was divided; its program and tests were run again in all three trees. With sanitizers `cc-densities-binary64` takes 7 s, `cc-densities-mpfr` 22 s, `cc-gradient-memory` 4 s; in Release at most 3 s.
*`mahoqc-cc`* against the program built from `4f8eb05`: 34 regression and sample inputs, of which 4 end in an error; output but `run` and `provenance`, exit status, messages and 89 side-car files equal.

<a id="part-d"></a>
## Part D: gradient of both models

<a id="differences"></a>
**Energy differences, the decisive test.** One displaced run gives $E_{\mathrm{CCSD}}$ and $E_{\mathrm{CCSD(T)}}$, so each energy is made once for both models. The energies are $E_{\mathrm{raw}}$ of the production code with orbitals solved again at every point, for frozen ROHF as well: that path contains no multiplier, response, density or derivative integral.

| | 512 bits | binary128 |
| --- | --- | --- |
| Systems | Water (RHF), NH2 (UHF and ROHF), each without symmetry, STO-3G, no frozen and one frozen orbital: **six systems** | Four hydrogens without symmetry, 6-31G: RHF singlet, UHF and ROHF triplet |
| Geometry, Å | O (0.01, 0.02, 0), H (0.95, 0.03, 0.10), H (−0.25, 0.90, 0.05); N (0.01, 0.03, 0), H (0.82, 0, 0.63), H (−0.77, 0.05, 0.61) | (0, 0, 0), (0.95, 0.05, 0.10), (0.30, 1.05, −0.15), (1.20, 1.00, 0.60) |
| Components | First atom $x$, second $z$, third $y$ | First atom $x$ |
| Step $h$, bohr | $2^{-40}$ | $2^{-16}$ |
| Thresholds | Energy $e^{9/10}$; SCF residual, $\tau_r$, $\tau_\lambda$, response $e^{4/5}$ | The same |
| Floor, hartree/bohr | $10^{-100}$ | $10^{-20}$ |
| Reason of the floor | Truncation near $10^{-49}$ decides; residuals of $10^{-123}$ over $h$ give $10^{-111}$ | Residuals of $10^{-27}$ over $h/2$ give $10^{-22}$; the factor 100 is for the inverse Jacobian |
| Runs | Weekly and at closure, label `long`, job `long-mpfr` | Every CI run |

*Same state:* at every point retained rank, frozen sets and the smallest overlap of the occupied spaces with those of the center (above 0.99) are compared. A point on another state makes the case invalid and not passed. *Triples are there:* $E_{(\mathrm T)}$ and its share of every compared component are recorded, and a component whose triples share is below a thousand limits is replaced before its difference is looked at.

| Further check | Input | Limit and reason |
| --- | --- | --- |
| Response with a block against a dense solution of [`RSP-EQ-029`](../formulation/gradients/orbital-response.md#rsp-eq-029), [`RSP-EQ-030`](../formulation/gradients/orbital-response.md#rsp-eq-030) | Models of the M10 fixture with a random block added to $D^{(0)}$, every type | The budgets of [part B of M10](mp2-gradients.md#budgets-b), whose steps are the same |
| [`RSP-EQ-127`](../derivations/gradients/orbital-response.md#rsp-eq-127): the relaxed density with and without the block | A stationary model | The same |
| A zero block | All response fixtures of M10; all inputs of the three programs with MP2 | Equal bits |
| RHF against UHF, and closed shell as ROHF, gradient of both models | H4 singlet, binary128 | $10^{-20}$ hartree/bohr, as above: residuals |
| `closed_shell` against `spin_orbital` for RHF | Water, binary64, default thresholds | $10\,\varepsilon$ with $\varepsilon=\tau_{\mathrm S}+\tau_{\mathrm R}+\tau_r+\tau_\lambda$ in hartree/bohr: two runs, each with a first-order error of a few thresholds |
| `PairWeights`, every block, against a dense sum of [`CCG-EQ-065`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-065) with bare coefficients | H4, singlet and triplet, all electrons, in every type; water with a d shell in binary64, one frozen orbital; both models. The triplet has unequal spins; its singles and $\mathcal G$, $\mathcal H$, $\mathcal K$, and those of water, must be nonzero, otherwise the case is invalid | Rounding budget, the turn between the frames included |
| Corrected energy: $t$ and $\lambda$ displaced by $\kappa$ times fixed random arrays | H4, three references, both models, binary128, $\kappa=2^{-10},2^{-20}$ | The error of $E_{\mathrm{rc}}$ falls by $2^{20}$ within 10 %, that of $E_{\mathrm{raw}}$ by $2^{10}$ within 10 %. *Reason:* the next order changes a ratio by about $2^{-10}$ times a constant, for which 10 % allows 100 |
| One dropped overlap mode | The [M10 case](mp2-gradients.md#energy-differences-c) of four hydrogens, RHF, CCSD, one component | As the energy differences in binary128 |
| Nearly dependent basis | The H6 chain of M10, CCSD(T), binary64 against binary128 | Recorded beside the MP2 gradient of the same input; more than ten times its error is a finding |
| `energy_one`, `trace` | Every run above | The limits of the [design](../design/cc-gradients.md#checks). *Calibration:* largest share of the limit per type over these runs. A share above one in a correct run goes to the owner; below $10^{-3}$ everywhere the factor may be lowered |
| Memory | The vector of all phases against the exact bytes of the [design](../design/cc-gradients.md#memory); each phase alone at its limit and one byte below; the common gate at the largest phase of a few models, chosen with the planner so that different phases are the largest | Exact. The response never needs more than the densities, which hold the same arrays and more |
| Two errors at once | `cc_gradient_run` with a pass limit of zero and one evaluation allowed for the multipliers, on a case whose passes differ | The error of the passes; no evaluation of the multipliers |

*Constants of the noise.* For water, NH2 (UHF, ROHF), HF, N2 and CH2 in 6-31G, binary64 orbitals and thresholds: change of the gradient, taken against 256 bits, when $\tau_r$ or $\tau_\lambda$ alone is loosened to $10^{-6}$ and $10^{-8}$, divided by the residual reached. The program would not loosen them; the measurement calls the [common run](../design/cc-gradients.md#cc-run), which takes thresholds as given. SCF, response and the other of the two stay at the defaults, and a run with all defaults shows that their share is below a tenth of the change. $c_t$ and $c_\lambda$ proposed: the largest ratio of ordinary molecules, rounded up to an integer; stretched ones are shown apart. The owner decides. *(Plan as written before the measurement; [decided](#part-d-noise) on 2026-12-30: 1 per bohr each.)*
*Planted fault 2* is run here on the 512-bit systems with a core, one component each.

| Test | Expected time | Run |
| --- | ---: | --- |
| `cc-gradient-h4-rhf`, `-uhf`, `-rohf` | 5 to 15 s | Every CI run with binary128 |
| `cc-gradient-pairs-<type>`, `cc-gradient-cases` | below 10 s, sanitizers 30 s | Every CI run |
| `cc-gradient-corrected-energy` | 10 s | Every CI run with binary128 |
| `response-block-<type>` | below 5 s | Every CI run |
| `cc-gradient-slopes-<system>-<component>`, 18 tests | 1 to 4 minutes each, about 45 minutes of processor time in all | Weekly, closure |

*Basis of these times:* single energy runs of `mahoqc-cc` on 2026-12-30, Release, one thread, default thresholds, other runs beside them. 512 bits: water 6 s, NH2 with UHF and one frozen orbital 17 s, NH2 with ROHF 22 s; water in 6-31G would take 73 s, which is why the minimal basis is used. H4 in binary128: 0.4 s, 0.9 s and 0.8 s. The gradient itself is estimated as three energies.

<a id="part-d-results"></a>
### Results of part D, step 1

2026-12-30, by Pi, Claude Opus 5.6, the model of the authors; [reviewed and judged](#review-d), accepted by the owner on 2026-12-30. The [library](../design/cc-gradients.md#cc-run) and the tests that run every time, and one of the 18 long tests; no program changes. The rest is in [step 2](#part-d-measured). Every limit of the table above is met; none was changed. Kernel Haswell; Release with all four types, Debug with sanitizers.

<a id="part-d-differences"></a>
**Energy differences.** E: error, L: limit, both in hartree/bohr; T: part of the triples in the component, against at least 1000 limits.

| Case | CCSD, E / L | CCSD(T), E / L | T |
| --- | ---: | ---: | ---: |
| H4 singlet, RHF, 6-31G, binary128 | 5.2e-21 / 1.7e-19 | 2.8e-20 / 8.6e-19 | 8.4e-3 |
| H4 triplet, UHF | 3.9e-22 / 2.2e-20 | 3.9e-22 / 2.2e-20 | 2.2e-4 |
| H4 triplet, ROHF | 3.9e-22 / 2.2e-20 | 3.9e-22 / 2.2e-20 | 2.3e-4 |
| H4 with a dropped mode, RHF | 1.2e-21 / 4.7e-20 | – | – |
| **NH2, ROHF, one frozen orbital, STO-3G, 512 bits,** second atom $z$ | 3.3e-51 / 1.0e-49 | 3.3e-51 / 1.0e-49 | 1.6e-5 |

Without the correlation part of the dropped modes the fourth case fails by $3\cdot10^{15}$ limits. The noise from the residuals that were reached, estimated with the multipliers of the center and with norms, which no turn of the orbitals changes, is at most $2.7\cdot10^{-23}$ in binary128 and [far below the floor](#part-d-slopes) with 512 bits.

| Check | Result |
| --- | --- |
| Response with a block, 25 models of M10 in every type, plain and compensated sums | At most $1.9\cdot10^{-3}$ of the budgets ($z$); $D'_{mi}$ $2.4\cdot10^{-5}$, $\mathbf y$ $1.0\cdot10^{-4}$. [`RSP-EQ-127`](../derivations/gradients/orbital-response.md#rsp-eq-127) within $1.5\cdot10^{-4}$, [`RSP-EQ-129`](../derivations/gradients/orbital-response.md#rsp-eq-129) within $3.7\cdot10^{-5}$ |
| A zero block | All programs with MP2 [unchanged](#part-d-unchanged); the fixtures of M10 pass |
| `PairWeights`, every block, against the dense sum | At most $5.5\cdot10^{-3}$ of the budget: H4 singlet in both forms and triplet, both models, averaged weights, in the binary types also full ones; water with a d shell and one frozen orbital in binary64. The part of CCSD of the dense sum comes from $t$ and $\lambda$ over spin orbitals, that of the triples from the weights that part C tested |
| RHF in spin blocks, UHF and ROHF against RHF, H4 singlet, binary128 | Gradients within $6.6\cdot10^{-33}$, UHF $3.4\cdot10^{-29}$, limit $10^{-20}$ |
| `closed_shell` against `spin_orbital`, water, binary64, default thresholds | $4.4\cdot10^{-16}$ of $5.8\cdot10^{-10}$ hartree/bohr |
| Corrected energy, three references, both models | Errors fall by 1019 to 1024 for $E_{\mathrm{raw}}$ and by $1.048\cdot10^6$ for $E_{\mathrm{rc}}$ from $\kappa=2^{-10}$ to $2^{-20}$ |
| Memory | The bytes of the [design](../design/cc-gradients.md#memory) for every phase, exact rows and both tables. Nine runs, five of them with more holes than particles in a spin: by the counter, each phase that has a limit runs at its plan exactly and is refused one byte below. What `operator new` was asked for, measured for the residual and the contraction, stays within the plan and an allowance for metadata of 4096 and 16384 bytes. All weights of both runs compared, one at the plan and one without a limit, are equal. These runs have order one; that of order two is compared with the bytes of the design only. The common gate refuses before the first iteration |
| Two errors at once | With a pass limit of zero and one evaluation for the multipliers the error is that of the passes. Eight errors planted together appear in the order of the [common run](../design/cc-gradients.md#cc-run) |
| Source in the multipliers | The doubles of $\eta$ are below $\tau_\lambda$ with the source of the triples and $2\cdot10^{-3}$ or more without it, for each reference. `energy_one` refuses the energies of CCSD(T) if the triples are left out of the densities |
| Without a triple or an excitation | CCSD(T) is CCSD bit for bit; the gradient of Hartree–Fock bit for bit with a limit of zero bytes |

*`energy_one` and `trace`* passed in every run. Largest shares of their limits here: binary64 $2.1\cdot10^{-2}$ and $1.4\cdot10^{-3}$, binary128 $2.6\cdot10^{-2}$ and $8.5\cdot10^{-4}$, 512 bits $6.6\cdot10^{-6}$ and $1.1\cdot10^{-3}$. The largest ones of `energy_one` belong to the hydrogens with a dropped mode; the others are below $10^{-4}$ in the wide types. This is no calibration.

<a id="part-d-unchanged"></a>
*Programs before and after:* those of `c649fb1` against the new ones, 358 runs of eleven programs, all regression and sample inputs with every type of their references, `mahoqc-fcidump` left out because nothing that it links has changed: output but `run` and `provenance`, exit status, messages and side-car files equal.

*Deviations from the plan.* (1) In the energy differences the iterations may take 1000 evaluations: NH2 with ROHF needs 321 for the energy change $e^{9/10}$, and the default for MPFR is 300. (2) `response-block-mpfr` runs in six parts and `cc-gradient-pairs-mpfr` in three, because as one test each took more than 30 s with sanitizers; full weights are not repeated there. The amplitudes of `cc-gradient-pairs` are converged to $2^{-36}$ in the wide types, since the weight is defined for any. (3) The long test took 3 min 14 s with other runs beside it, inside the estimate.

| Test | Release, all types | Sanitizers |
| --- | ---: | ---: |
| `cc-gradient-h4-rhf`, `-uhf`, `-rohf` | 5 s, 11 s, 11 s | 8 s, 15 s, 15 s |
| `cc-gradient-references`, `-corrected-energy`, `-returned-<method>`, `-dropped` | 14 s, 10 s, 3 s, 0.1 s | 20 s, 15 s, 18 s, 0.3 s |
| `cc-gradient-pairs-<type>` | at most 2.4 s | at most 23 s |
| `cc-gradient-cases`, `cc-gradient-memory` | 0.8 s, 1.3 s | 8 s, 5 s |
| `response-block-<type>` | at most 2.2 s | at most 13 s |

*Found while writing:* the plan of the contraction had no term for the buffers of the dressed density, which decide for a high spin with more holes than particles; it is in the [table](../design/cc-gradients.md#part-d-clarified) now, and no number there changes. By a test: a set of orbitals without a virtual one gave a matrix of a wrong shape.

<a id="review-d"></a>
### Review and judgement of part D, step 1

Reviewed on 2026-12-30 by Pi, GPT 6.3 Astra, with differences of its own: water (RHF) and NH2 (UHF, ROHF) at other geometries, one frozen orbital, binary128, energies from the reference of M9, sixth order. Slope and gradient differ by at most $3.6\cdot10^{-23}$ hartree/bohr for both models. Judged on the same day by Pi, Claude Opus 5.6, the model of the author. No human has reviewed part D. Five findings, all applied:

| Finding | Change |
| --- | --- |
| **Major.** The common run did not use a response threshold above the default as given, against its contract | [`as_given`](../design/cc-gradients.md#response). `cc-gradient-cases` runs with a looser and a tighter threshold, and with a limit of steps at which the looser one is reached and the default is not. MP2 keeps its cap |
| The exchange inside the first pair is exact up to rounding only | [Design](../design/cc-gradients.md#stream) corrected; the exact exchange in the last pair is tested |
| The estimate of the noise used largest elements, which change with a turn of the orbitals | Norms; $n$ times the largest element of the commutator bounds its norm |
| No test read the corrected energy that a run returns | `cc-gradient-returned-<method>`, 256 bits, three references, both residuals above the rounding: the terms are $2\cdot10^{-43}$ to $4\cdot10^{-42}$ hartree for the amplitudes and $1\cdot10^{-67}$ to $1.5\cdot10^{-62}$ for the orbitals. $E_{\mathrm{raw}}$ is off by the first, $E_{\mathrm{rc}}$ by at most $4\cdot10^{-70}$, so that both signs are seen |
| The statement on memory was wider than the test | Corrected above; whole blocks are compared |

*Found by the judge:* the weekly job `long-mpfr` required the 18 tests to be registered, but neither built their program nor selected them. Both corrected in `ci.yml`.

<a id="part-d-measured"></a>
### Results of part D, step 2

2026-12-30, by Pi, Claude Opus 5.6, in the session of the judgement; accepted by the owner on 2026-12-30. Reviewed on the same day by Pi, GPT 6.3 Astra, which recomputed the largest ratios from the logs, found no fault of a number and two of the record: the partial series of N2 at 1.5 times its distance was missing, and the comparison with the defaults was called a share. Both are corrected below by Claude, Opus 5.6. No human has reviewed it. Numbers by [`measure_cc_gradient`](../../apps/common/tests/measure_cc_gradient.cpp), kernel Haswell, Release.

<a id="part-d-slopes"></a>
**All 18 energy differences with 512 bits pass** for both models. Largest error and limit of the three components:

| System | No core, E / L | One frozen orbital, E / L | Least part of the triples |
| --- | ---: | ---: | ---: |
| Water, RHF | 3.4e-50 / 1.0e-48 | 3.4e-50 / 1.0e-48 | 8.2e-7 |
| NH2, UHF | 3.4e-51 / 1.1e-49 | 3.4e-51 / 1.1e-49 | 6.9e-7 |
| NH2, ROHF | 3.4e-51 / 1.0e-49 | 3.4e-51 / 1.0e-49 | 2.2e-7 |

Each error is a thirtieth of its limit, as truncation in $h^4$ gives it. The programs of step 1 made these numbers. The judgement changed the entry point of the response threshold alone, so that three were repeated, first atom $x$ with a core for each reference: equal errors and limits. Noise with the new estimate at most $1.7\cdot10^{-121}$ there, and for the others below $5\cdot10^{-120}$, seven times the largest of the old estimate.
*Time:* 56 to 239 s each, 2979 s together. The job runs four tests side by side and took 1803 s for its 97 tests: about 13 minutes more on a computer like this one, 38 if its runner is three times slower. That leaves 100 of the 180 minutes or more.

**Planted fault 2,** $D'_{mi}=0$, in a copy, first atom $x$ with a core: found for each reference, error 1.7e-6 (RHF), 1.9e-6 (UHF) and 2.0e-6 (ROHF) hartree/bohr, more than $10^{42}$ limits. The [reason in the plan](#limits) holds for all checks that refuse a run; the net torque, $1.4\cdot10^{-7}$ to $2.5\cdot10^{-7}$ hartree, gives a **warning**.

<a id="part-d-noise"></a>
**Constants of the noise.** Largest error of a component over the residual that was reached, per bohr. 6-31G, both models, no core and the usual one; $\tau_r$ or $\tau_\lambda$ alone at $10^{-6}$ and $10^{-8}$ hartree as planned, in brackets also at $10^{-5}$ and $10^{-7}$ and all four without DIIS:

| Molecule | Error over $\lVert\Omega\rVert$ | Error over $\lVert\eta\rVert$ | Error with all defaults, for comparison |
| --- | ---: | ---: | ---: |
| Water | 0.039 (0.080) | 0.025 (0.083) | 3.7e-12 |
| NH2, UHF | 0.013 (0.042) | 0.027 (0.056) | 1.8e-11 |
| NH2, ROHF | 0.032 (0.036) | 0.018 (0.035) | 2.7e-12 |
| HF | 0.020 (0.086) | 0.042 (0.088) | 1.7e-12 |
| N2 | 0.132 (**0.149**) | 0.085 (**0.115**) | 2.1e-11 |
| CH2, UHF | 0.044 (0.044) | 0.042 (0.042) | 4.3e-12 |
| CH2, ROHF | 0.035 (0.035) | 0.032 (0.032) | 3.2e-12 |
| *Apart:* water, distances times 1.5; 2 | 0.045 (0.098); 0.150 (0.364) | 0.080 (0.084); 0.066 (0.131) | 1.2e-12 |
| HF, times 1.5; 2 | 0.030 (0.177); 0.010 (0.195) | 0.025 (0.175); 0.074 (0.220) | 7.2e-13 |
| N2, times 1.2; 1.3 | 0.241 (0.330); 0.881 (**2.7**) | 0.119 (0.202); 0.421 (0.483) | 3.0e-11 |

- **Decided by the owner on 2026-12-30: $c_t=c_\lambda=1$ per bohr,** the largest ratios of ordinary molecules rounded up. Of the stretched ones in the table, which had a frozen core only, N2 at 1.3 times its distance exceeds it, with CCSD(T) and $\lVert\Omega\rVert$ of $9.3\cdot10^{-6}$ (1.8) and $8.7\cdot10^{-8}$ (2.7); there CCSD without DIIS does not converge. $c_t=3$ would cover it. *(Found in the [judgement of part E](#n2-determinant): that row and the next item belong to an excited determinant.)* Both hold for one and the same solution of the CC equations. With them $\varepsilon_g$ is 9 in place of 7 times the default threshold, $1.3\cdot10^{-10}$ hartree/bohr in binary64.
- *N2 at 1.5 times its distance* (6-31G, frozen core) is not in the table, because its series was ended after the rows of CCSD. With DIIS their ratios are at most **1.10** ($t$) and 0.88 ($\lambda$). **Without DIIS the gradient differs from the reference by 0.196 hartree/bohr at every threshold,** although all residuals are met: most probably another solution of the CC equations, which these rows do not prove. No constant can cover that, and no check of a run sees it; it is what the [warning](../design/cc-gradients.md#program) of every run is about.
- *Controls:* a run without DIIS has none for $t$ and for $\lambda$. In the series for $\tau_r$ the threshold of the energy change is 1 hartree, so that the residual alone decides. Stretched molecules were allowed 2000 evaluations.
- *Reference:* binary128 with its default thresholds in place of 256 bits, for the time. Its error was not measured; from its thresholds it is estimated near $10^{-25}$, which does not matter here.
- *Run with all defaults,* the last column over the error, a comparison and not a measured share of the other thresholds, since it contains the default residuals of $t$ and $\lambda$ too: below a tenth in 440 of the 448 runs of ordinary molecules. In the other eight, with $10^{-8}$ for NH2 (UHF) and N2, it is 0.12 to 0.56; their ratios are at most 0.009 and decide nothing.
- *Not shown:* residuals in the worst direction. These are residuals of the solver, not random vectors as in M10; a sample gives no bound.

<a id="part-d-covariance"></a>
**Covariance.** With the point group, 6-31G, water, ammonia, methane, ethylene, CH3 and NO2 (UHF, ROHF), the same loosened thresholds: from the defaults to residuals of $10^{-5}$ hartree, a million times larger, the defect stays below $3\cdot10^{-14}$ hartree/bohr but for NO2. There (UHF) it is $7\cdot10^{-14}$ to $1.8\cdot10^{-11}$, at most 0.48 of the gate, and does not follow the residual: $1.4\cdot10^{-11}$ with $\lVert\Omega\rVert=8.5\cdot10^{-9}$ and with $7.5\cdot10^{-6}$. M10 found the [response](mp2-gradients.md#part-d-covariance) as the source of this defect, and its residual is in the gate. **The residuals of $t$ and $\lambda$ should not enter the gate;** no run of the 306 needs it. N2 is not among them: its SCF was refused there.

<a id="part-d-calibration"></a>
**Calibration of the checks.** Water, NH2, HF, N2, CH2, CH3, NH3, C2H4, six hydrogens at 1 bohr and stretched ones, STO-3G (MPFR), 6-31G and cc-pVDZ, up to 48 functions, both forms of a closed shell, default thresholds. Largest share of the limit, closed shell; spin blocks:

| | binary32 | binary64 | binary128 | MPFR(256) |
| --- | ---: | ---: | ---: | ---: |
| `energy_one` | 8.4e-6; 1.2e-5 | 9.0e-6; 1.2e-5 | 1.2e-5; 8.7e-6 | 1.9e-4; 1.4e-4 |
| `trace` | 1.9e-3; 1.9e-3 | 1.0e-3; 8.9e-4 | 8.9e-4; 5.6e-4 | 2.4e-3; 2.8e-3 |
| Two passes, factor 64 | 3.9e-7; 1.2e-6 | 7.9e-7; 2.6e-6 | 1.4e-5; 3.0e-5 | 7.4e-7; 3.2e-5 |

- *`energy_one` and `trace` keep their factors* by the rule of the [plan](#part-d): not every share is below $10^{-3}$. With a dropped mode `energy_one` reaches [$2.6\cdot10^{-2}$](#part-d-results).
- *Limit of the two passes over $\lvert E_{(\mathrm T)}\rvert$ in binary32,* and the largest share of all runs (3.2e-5 with 64) with a smaller factor:

| Factor | HF, 6-31G, spin blocks (least) | Water, cc-pVDZ, closed shell | C2H4, cc-pVDZ, closed shell (largest) | Largest share | Margin |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 4.6 % | 73 % | 332 % | 3.2e-5 | 31000 |
| 8 | 0.6 % | 9 % | 42 % | 2.6e-4 | 3900 |
| 4 | 0.3 % | 5 % | 21 % | 5.1e-4 | 2000 |
| 2 | 0.1 % | 2.3 % | 10 % | 1.0e-3 | 980 |
| 1 | 0.07 % | 1.1 % | 5 % | 2.0e-3 | 490 |

  The six hydrogens have the largest shares, in binary128 with a nearly dependent basis. **Decided by the owner on 2026-12-30: 1.** With 64 the check sees nothing in binary32 for the larger molecules; in the wider types the limit is below $10^{-8}$ of the energy with any of them. The largest share is then $2.0\cdot10^{-3}$, a margin of 490; every caller has the factor since part E. The numbers of the table of shares above and of part C were measured with 64.

<a id="part-d-chain"></a>
**Nearly dependent basis.** Six hydrogens at 1 bohr, cc-pVDZ, condition number of the overlap $1.1\cdot10^6$, binary64 against binary128, hartree/bohr:

| | Residuals of $t$; $\lambda$ | Error of the gradient | Error of $E_{\mathrm{raw}}$, hartree |
| --- | ---: | ---: | ---: |
| MP2 | – | 3.6e-11 | 3.9e-13 |
| CCSD | 6.6e-10; 6.9e-10 | 2.4e-11 | 1.1e-12 |
| CCSD(T) | 6.6e-10; 6.2e-10 | 2.6e-11 | 1.4e-12 |

No digits are lost beside MP2. But these runs have thresholds of $10^{-9}$: **with the defaults CCSD does not converge here in binary64,** neither in `mahoqc-cc`: the residual rests near $3\cdot10^{-10}$ after 1000 evaluations, 20 times the default. The run ends with `not_converged`, as designed. The default is a part of M9 and is not changed (confirmed by the owner on 2026-12-30, with the numbers of evaluations; the [manual](../manual/mahoqc-cc-gradient.md#not-converged) says what a user can do). With $\lVert\eta\rVert=2.8\cdot10^{-9}$ the error is $3.0\cdot10^{-10}$.

<a id="part-d-run"></a>
**Run of part D,** 2026-12-30, after the last change of code, `ctest -L 'cc|response_gradient|scf_gradient|posthf' -LE long` without regressions and samples, the three trees side by side, kernel Haswell: 327 of 327 with sanitizers and the default types (311 s, four jobs), 616 of 616 with sanitizers and all types (769 s, five jobs), 626 of 626 in Release with all types (305 s, three jobs). No test skipped, no compiler warning. Above 30 s with sanitizers are five tests of M5, none of M11: `scf_gradient-typed-mpfr-512` 98 s, `-typed-mpfr-256` 59 s, `scf_gradient-executable-references-mpfr-256` 96 s, `-invariance-mpfr-256` 61 s, `-contract-mpfr-256` 41 s. `mahoqc-mp2-gradient`, `mahoqc-optimize` and `mahoqc-frequencies`, the only programs that the judgement changed, against those of `c649fb1`: 26 regression and sample runs, output but `run` and `provenance`, messages and files equal.

*Refused in these measurements:* N2 at 1.5 times its distance with the default number of evaluations (100), and N2 in STO-3G with 256 bits (300); N2 with its point group in the series of the covariance, in the SCF ("cannot descend after partial multiplet"); two water molecules in cc-pVDZ leave the range of binary32 in the integrals; the SCF of the six hydrogens does not converge in binary32; NH2 (UHF) at 1.5 times its distances in STO-3G does not converge in the SCF, and in 6-31G with binary128 not in the multipliers within 100.

<a id="part-e"></a>
## Part E: density matrices and program

| Check | Input | Limit and reason |
| --- | --- | --- |
| Order one, unrelaxed, element by element | `matrix1` of all cases, both models, each at its own $\lambda$; every type | Rounding budget |
| Order two, unrelaxed, element by element | *CCSD:* `connected ccsd` plus products with `correction ccsd`, all cases, at $\lambda$ of `ccsd`. *Triples:* matrix with minus matrix without the triples, both at the **same** $\lambda$ of `ccsd(t)`, against `connected triples` plus products with `correction triples`, all cases. *CCSD(T) as a whole:* `matrix2` of `rohf-core`; for the closed shell `rhf-core` at $\lambda$ of `ccsd(t)` against the spin blocks. Every type | Rounding budget. The only test that sees elements of order two which real integrals do not |
| Turn to common orbitals | `rohf-core` with a random orthogonal $U$, against a dense turn of four indices | Rounding budget |
| Relaxed pair as a derivative of the energy: a random symmetric operator added to $h$, and one with the symmetry of the integrals to the tensor, orbitals solved again | H4, three references, both models, binary128 | As the energy differences in binary128, step in the strength of the operator |
| Partial traces [`CCG-EQ-070`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070), `energy_two`, occupations | Every run with order two | Limits of the design. The four rows of the table there give different right sides; each is run |
| Averaged weights handed to order two | | `internal_error` |
| Program: `results.cc` against `mahoqc-cc`; `gradient_terms.hartree_fock` against `mahoqc-scf-gradient` | Regression inputs of M9, each with the thresholds in effect in the gradient run | Equal bits for `ccsd`; for `ccsd(t)` all but the energies that contain the triples, and these within the limit of the two passes, each part with its own. Left out: the planned bytes of the triples, which differ by design, and `total` of `hartree_fock`, which is compared with the `gradient` of `mahoqc-scf-gradient` |
| Keys, defaults, echo and replay, order of errors, warnings, names and layout of files, publication after a failed write, memory at the MiB boundary, hostile environment | As the [tests of M10](mp2-gradients.md#tests-d), one input for each statement of the design | Exact |

| Test | Expected time | Run |
| --- | ---: | --- |
| `cc-density-matrices-<type>` | 2 s, sanitizers 25 s | Every CI run |
| `cc-density-derivatives-rhf`, `-uhf`, `-rohf` | 10 to 20 s | Every CI run with binary128 |
| `cc-gradient-executable-<mode>`, about 15 modes | below 30 s each with sanitizers | Every CI run |

<a id="part-e-results"></a>
### Results of part E

2026-12-30, by Pi, Claude Opus 5.6, the model of the authors; [reviewed and judged](#review-e) and accepted by the owner on 2026-12-31. [`CcDensityMatrices`](../../modules/cc/include/mahoqc/cc/density_matrices.hpp), `cc_order_two` in [`cc_gradient.hpp`](../../apps/common/cc_gradient.hpp), [`mahoqc-cc-gradient`](../manual/mahoqc-cc-gradient.md), and the owner decisions of the day in the code. Every limit of the table above is met; none was changed. Kernel Haswell.

| Check | Largest share of its limit, over the four types |
| --- | --- |
| Order one, element by element, both models, four cases in spin blocks, `rhf-core` also as RHF in both forms | $4.8\cdot10^{-3}$ |
| Order two, CCSD; the part of the triples; CCSD(T) as a whole for `rohf-core` | $4.8\cdot10^{-3}$ |
| Closed shell against spin blocks, `rhf-core`, both models; 4 holes and 5 particles, binary64 | $3.0\cdot10^{-3}$; $6.8\cdot10^{-5}$ |
| Turn to the common orbitals, `rohf-core`, against a dense turn of four indices | $1.1\cdot10^{-2}$ |
| 4 holes, 5 particles, CCSD against the definition over spin orbitals | Exact, small integers |

- *Weak in binary32:* the limit exceeds a tenth of the number for 1315 of the 4889 nonzero elements of order two that belong to the triples, and for 2 of 5492 of CCSD; in the wider types for none.
- *Partial traces* with all four right sides of [`CCG-EQ-070`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) and with a $D$ that also has elements inside the spaces. Without its last term the check fails in each case where the formula says so and passes for the unrelaxed CCSD pair.

<a id="part-e-derivatives"></a>
**Derivatives of the energy.** H4 in 6-31G, binary128, orbitals and amplitudes solved again at six points for each operator. E: error, L: limit, hartree; T: part of the triples.

| Case | One-electron operator: CCSD, E / L | CCSD(T), E / L | T | Two-electron operator: CCSD, E / L | CCSD(T), E / L | T |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RHF | 3.3e-22 / 2.0e-20 | 1.8e-21 / 6.5e-20 | 4.6e-3 | 2.9e-20 / 8.7e-19 | 3.8e-20 / 1.2e-18 | 1.8e-3 |
| UHF | 9.7e-22 / 3.9e-20 | 9.9e-22 / 4.0e-20 | 5.5e-5 | 2.4e-21 / 8.1e-20 | 2.7e-21 / 9.1e-20 | 1.5e-4 |
| ROHF | 9.6e-22 / 3.9e-20 | 9.9e-22 / 4.0e-20 | 7.6e-5 | 2.4e-21 / 8.1e-20 | 2.7e-21 / 9.1e-20 | 1.5e-4 |

The unrelaxed matrices miss by more than $10^{13}$ limits. *First run failed:* with the operators of M10 at their own size every error was a thirtieth of its limit, but the limits, $3\cdot10^{-16}$ to $2\cdot10^{-15}$, were above the $10^{-15}$ that the comparison demands as resolution for binary128. The operators are now an eighth as large, which lowers the truncation; no limit or step changed.

**Checks of a run,** largest shares in binary64 for water, NH2 (UHF, ROHF), four hydrogens with a dropped mode and He2: `partial_trace` $1.1\cdot10^{-3}$, `energy_two` $1.1\cdot10^{-3}$, `occupations` $9.8\cdot10^{-3}$, `energy_one` $2.1\cdot10^{-2}$ (the dropped mode), `trace` $1.4\cdot10^{-3}$. Over the fixture in all types at most $5.7\cdot10^{-3}$.

**Factor 1 of the two passes.** The tests of parts C and D pass with it. Largest share there $1.4\cdot10^{-3}$, and $2.2\cdot10^{-3}$ for the constructed cancellation $U=-2W$, against $2.0\cdot10^{-3}$ for the molecules of the [calibration](#part-d-calibration).

**Program,** [`test_cc_gradient.py`](../../apps/cc_gradient/tests/test_cc_gradient.py):

| Mode | Result |
| --- | --- |
| `m9`: the 26 regression inputs of `mahoqc-cc` that have results, in the types of their references | `results.cc` equal in every bit but the energies that contain the triples and the bytes of their phase; `correction`, `connected`, `singles`, `fock` each within its own limit. `gradient_terms.hartree_fock` and its total equal to `mahoqc-scf-gradient` in every bit |
| `output`, `special`, `types` | The same for both models with and without symmetry; no excitation, no triple, a frozen space, one electron, a dropped mode; four types; equal numbers and files with 1 and 4096 MiB |
| `limits` | A larger request for any `cc_` threshold changes no number; a smaller one is in effect |
| `files`, `names`, `publication` | Energies and traces from the files alone reproduce both targets in every type; 27 planted failures of write, close and rename: before the first final name nothing changes |
| `replay`, `hostile` | Equal results, thresholds and files; no output is a restart source |
| `keys`, `errors`, `response`, `memory` | Keys and kinds of errors; pairs of errors at once in the order of the [common run](../design/cc-gradients.md#cc-run); warnings; both sides of one MiB |

*Memory of order two:* nine runs, five of them with more holes than particles in a spin, at the plan exactly and refused one byte below; what `operator new` was asked for stays within it and 8 KiB; equal numbers with any limit.
*Programs before and after,* those of `1136f4a` against the new ones: 358 runs of eleven programs, all regression and sample inputs with every type of their references, `mahoqc-fcidump` left out: output but `run` and `provenance`, exit status, messages and 917 side-car files equal.

*Deviations from the plan.* The larger inputs of M9 (CH2, N2, O2, C2H2, water in cc-pVDZ) need up to minutes with sanitizers and run in optimized builds only. The harness has no rules for this program yet; they come with the regression cases of part F.

| Test | Release, all types | Sanitizers, default types |
| --- | ---: | ---: |
| `cc-density-matrices-<type>` | below 2 s; MPFR at most 2.5 s | 4 s; MPFR at most 18 s |
| `cc-density-derivatives-rhf`, `-uhf`, `-rohf`, `-contract` | 6 s, 15 s, 14 s, 0.2 s | –, –, –, 2 s |
| `cc-gradient-executable-<mode>` | below 8 s; `m9-ch2` 12 s, `m9-water-r`, `-2r` 30 s | at most 18 s |

*Found while writing:* the [plan](../design/cc-gradients.md#part-e-clarified) of the filling has no room for the buffers of `dressed_density`; by the case `uhf-no-beta`, whose spin has 12 pairs. *Tests run* without `long` and regressions: 445 of 445 with sanitizers and the default types, labels `cc`, `posthf`, `response_gradient`, `scf_gradient`, `io` and `samples`; 351 of 351 in Release with all types, labels `M11` and `posthf`.

*Open:* no comparison with another program; matrices of order two of molecules are seen only by our own energies.

<a id="review-e"></a>
### Review and judgement of part E

Reviewed on 2026-12-30 by Pi, GPT 6.3 Astra, with a calculation of its own over determinants, without code of the tests or the fixture: four hydrogens without symmetry, STO-3G, binary64, neutral RHF and the anion with UHF (3 and 2 holes). Amplitudes from $e^{-T}He^{T}$, multipliers and both unrelaxed matrices as derivatives of the stationary functional. All 20 and 178 packed numbers of the files agree within $1.7\cdot10^{-12}$ for CCSD and $1.8\cdot10^{-12}$ for CCSD(T), with solver thresholds of $1.5\cdot10^{-11}$. The traces that give [$d$ without ring buffers](../design/cc-gradients.md#part-e-clarified) were derived again. No error in an equation, a number or the program was found.
Judged on 2026-12-31 by Pi, Claude Opus 5.6, the model of the author. No human has reviewed part E. Four findings, all in texts, all applied:

| Finding | Change |
| --- | --- |
| Different energies do not prove two solutions: with DIIS 8 and 0 the reported energies of H4 differ by $1.3\cdot10^{-13}$ hartree on one solution | [Manual](../manual/mahoqc-cc-gradient.md#another-solution): evidence only if the difference stays with tighter thresholds, the same determinant and core |
| The rule for the trace over equal spins also holds for relaxed CCSD without a frozen core | Manual and design |
| `cc_energy_change` is no residual; two defaults of four grow in binary32; the measured ratios are no bounds; the conditions of the N2 example were missing | Manual |
| The plan of part D and the notes still called the constants of the noise open | Marked as decided |

*Two tests added:* one request between the rank-dependent and the fixed default in binary32, mixed with looser and tighter ones (`cc-gradient-executable-limits`); and the relaxed minus the unrelaxed file of order two against [`MPG-EQ-018`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-018) in every packed place, within 16 units of the type, for `mahoqc-cc-gradient` and `mahoqc-mp2-gradient` in every type (`-executable-files`). The difference is zero for LiH in binary32, where the response starts below its threshold, and with MPFR for H3 in three functions, where CCSD is full CI or a spin is frozen as a whole.

<a id="n2-determinant"></a>
**The N2 example has a wrong determinant.** Found by the judge while checking the third finding. N2, 6-31G, two frozen orbitals, CCSD, binary64, default thresholds, for the first determinant also $10^{-12}$ for both residuals, with the same energies; geometry of [part D](#part-d-noise) times 1.5, 3.1232 bohr:

| Determinant | RHF, hartree | DIIS | Evaluations | $E_{\mathrm{rc}}$, hartree | Gradient along the bond, hartree/bohr |
| --- | ---: | ---: | ---: | ---: | ---: |
| Core guess, symmetry off | -108.329759 | 8 | 565 | -108.570092 | -0.0306 |
| The same | -108.329759 | 0 | 109 | -108.875599 | 0.1665 |
| Occupations of the equilibrium fixed: 3 `sigma_g+`, 2 `sigma_u+`, 2 `pi_u` | -108.515152 | 8 | 24 | -108.889440 | 0.1806 |
| The same | -108.515152 | 0 | 105 | -108.889440 | 0.1806 |

So there are two solutions, now shown by their energies, but both belong to an excited determinant, on which the SCF from the core guess ends from 1.25 times the distance on. This holds for the row of N2 at 1.3 times its distance in part D too: its norms are those of that determinant. The rows at 1 and 1.2 times and the constants of the noise, which rest on the ordinary molecules, are not concerned; the SCF energies of water and HF up to twice their distances are smooth. The ratios at 1.3 times the distance were not measured again, and by owner decision of 2026-12-31 they need not be.

<a id="part-e-run"></a>
**Run of part E,** 2026-12-31, `ctest -L 'cc|posthf|response_gradient|scf_gradient|io|samples' -LE long` without regressions, and the tests `frequencies-*` and `executables-version`, the three trees side by side, kernel Haswell: 454 of 454 with sanitizers and the default types (393 s, four jobs), 768 of 768 with sanitizers and all types (789 s, six jobs), 784 of 784 in Release with all types (300 s, four jobs). No compiler warning. No code of a program or the library changed after the comparison with the programs before.
*Afterwards* four tests of this part with MPFR, which took 36 to 55 s with sanitizers and all types, were divided: `cc-density-matrices-mpfr` by case, `-replay-mpfr` by method, `-types-mpfr` into itself and `-types-limits-mpfr`, and LiH out of `-m9-li`, which with sanitizers and MPFR (44 s) is left out now, like the larger inputs. What is tested stays the same otherwise. The tests `cc-density-matrices` and `cc-gradient-executable` were run again in all trees and pass, each new one of this part below 30 s with sanitizers. Above 30 s there are six older ones, all with sanitizers and all types: `scf_gradient-executable-references-mpfr-256` 99 s, `scf_gradient-typed-mpfr-512` 96 s, `scf_gradient-executable-invariance-mpfr-256` 63 s, `scf_gradient-typed-mpfr-256` 61 s, `optimize-executable-water-binary128-113` 47 s, `scf_gradient-executable-contract-mpfr-256` 43 s.

<a id="part-f"></a>
## Part F: paths, published values, closure

| Check | Limit and reason |
| --- | --- |
| **One Hessian** against second differences of $E_{\mathrm{raw}}$: NH2, ROHF, CCSD(T), one frozen orbital, STO-3G, geometry of part D, the row of N $z$, MPFR(256) | $2\lvert\delta_2(h)-\delta_2(h/2)\rvert+10^{-30}$ hartree/bohr², the [rule of M10](mp2-gradients.md#second-differences-e). The only long comparison of this part; estimated at 20 to 30 minutes, weekly |
| First evaluation of both programs against `mahoqc-cc-gradient` | Equal bits: one function |
| Runs without `method.correlation`, with `"none"` and `"mp2"` | Equal bits |
| Energies and gradients on the [21-point line](mp2-gradients.md#path-lines) of water, binary32 and binary64, against 256 bits | $2\varepsilon_E$ and $2\varepsilon_g$ with the constants of the owner: what the gates of M5 need |
| Exchange of frozen orbitals, force floors before and after the SCF, `cc.model` refused, diagnostics of all points | Exact, one input each |

<a id="published"></a>
**Published values,** fixed here before any MahoQC number of these systems exists.

*F2,* cc-pVDZ, all electrons, RHF, binary64: bond length with CCSD 143.18 pm and with CCSD(T) 145.75 pm, [table 15.5 of the textbook](../references/bibliography.md#helgaker-jorgensen-olsen-mest). Limit **0.01 pm** for each. *Reason:* half of the last printed digit is 0.005 pm; the convergence of the optimizer adds less than 0.001 pm with the default thresholds; the rest allows for a rounding of the printed calculation. The effect of the triples is 2.57 pm, so that a missing term is seen. The table is read again on the page image first; if it says something else, the plan is corrected before the run and this is recorded.

*HO2,* UHF and ROHF, CCSD and CCSD(T), all electrons, 37 Cartesian functions: energies and geometry of [Watts, Gauss and Bartlett (1993)](../references/bibliography.md#watts-1993), table VI, by owner decision once.

1. The basis is typed in from [Dunning (1970)](../references/bibliography.md#dunning-1970) with the two printed exponents and compared by a second reader. It is a test input and is not offered to users.
2. The UHF energy at the printed geometry, −150.216913 hartree, must be met within $10^{-6}$ hartree with the scale factor 1 **or** 1.2 of the hydrogen functions. This decides the factor. If neither meets it, no coupled-cluster number is compared and the owner is told.
3. Total energies at the printed geometries: $10^{-6}$ hartree, one unit of the last printed digit.
4. Optimized distances and angle: one unit of the last printed digit. *Reason for both:* half a unit of rounding in the print and as much for the printed run.

A miss is reported with its size; the limits are not widened. Agreement tests ROHF forces from outside, indirectly through the geometry, for one molecule and within the rounding of the print.

**Regression cases** (about ten) and **samples** (four): gradient of water (RHF, core), NH2 (UHF; ROHF with core, order two), one refused plan, one run that does not converge; optimization of water and F2; frequencies of water; types on H4. They are change detectors. Each runs below 30 s.

**Closure:** [second reading](../notes/cc/m11-cc-gradients-notes.md#sources) of the sources by another agent against the final documents, the publisher's note on Hald et al. included if it is at hand; the whole manual read and its examples run; whole suites in every configuration; CI with all jobs.

<a id="part-f-results"></a>
### Results of part F, step 1

2026-12-31, by Pi, Claude Opus 5.6, the model of the authors; [reviewed and judged](#review-f) on 2027-01-01, accepted by the owner on 2027-01-01. `method.correlation` `"ccsd"` and `"ccsd(t)"` in [`mahoqc-optimize`](../manual/mahoqc-optimize.md#optimization-with-cc) and [`mahoqc-frequencies`](../manual/mahoqc-frequencies.md#frequencies-with-cc), the [harness](../design/regression-harness.md#cc-gradient-checks) for all three programs, nine [regression cases](../../regressions/M000011/README.md), two more [samples](../../samples/M000011/README.md). Every limit of the table above is met and none was changed. Kernel Haswell. The owner decided on the same day that part E is accepted and that no request loosens the four thresholds of `mahoqc-cc-gradient`.

<a id="part-f-hessian"></a>
**Hessian,** [`cc-path-checks.py`](../../tools/reference/cc-path-checks.py) `hessian nh2`: NH2, ROHF, ${}^2B_1$ by fixed occupations in Cs, CCSD(T), one frozen orbital, STO-3G, the row of N $z$, all with 256 bits, against 103 energies of `mahoqc-cc` with $h=2^{-40}$ bohr. All nine elements, 0.002 to 0.50 hartree/bohr², agree within $6.7\cdot10^{-39}$, limit $10^{-30}$ (the difference of both steps is far below it). Noise of the energies at most $2.1\cdot10^{-46}$ hartree/bohr². The part of the triples in the energy is $-4.6\cdot10^{-5}$ hartree. 255 s with four jobs; a long test, run once.
The energies are those of the same library as the gradient, without a multiplier, density, response or derivative integral.

**Line of 21 points,** `line water`: RHF, CCSD(T), one frozen orbital, STO-3G, default thresholds against 256 bits:

| | Largest error of $E_{\mathrm{rc}}$; $2\varepsilon_E$, hartree | Largest error of a component; $2\varepsilon_g$, hartree/bohr |
| --- | ---: | ---: |
| binary32 | 4.5e-5; 6.4e-4 | 2.1e-5; 9.2e-4 |
| binary64 | 1.3e-13; 1.2e-12 | 9.2e-13; 2.6e-10 |

This is a stricter comparison than that of [M10](mp2-gradients.md#path-lines), which takes half of the spread of the energies: here 3.3e-5 and 9.9e-14.

**Programs,** [`test_cc_path_programs.py`](../../apps/common/tests/test_cc_path_programs.py), for each of both programs:

| Mode | Result |
| --- | --- |
| `first` | The first evaluation has the bits of `mahoqc-cc-gradient` in every member, threshold and warning: water (RHF), NH2 (UHF, ROHF), CCSD without and CCSD(T) with a core, with and without symmetry. In `types` and `special` also LiH+, H2, He and HeH+, each type |
| `log` | Every number of rows, displaced points, final point and trajectory against a second calculation, with a refused trial; one plan for all points |
| `keys` | Which keys go with which value; `cc.model` and `cc_gradient.density` refused; the errors of `mahoqc-cc-gradient` for each key; a larger request changes no number |
| `floors` | binary32, 16 orbitals: a force threshold below the first terms is refused before the SCF, one between them and the value of the rank directly after it, both without a prefix; a default raised by the second test, with a planted factor of 11.8, stands in `thresholds` and in the echo |
| `errors` | Nine faults at the first and at the second evaluation, of two neighbours the first; the exchange of frozen orbitals between plan and amplitudes |
| `observed`, `memory`, `replay`, `special` | Texts once and in order, the one on the solution always; the plan of evaluation 1 is that of all points, one byte less is refused; the echo gives the same bits; no excitation, no triple, a frozen space |
| `harness` | Every member that a path adds changed, one at a time: refused but for the size of numbers without a limit. The same for `cc_gradient` in the test of `mahoqc-cc-gradient` |

*Programs before and after,* those of `2e26e14` against the new ones, eleven programs over all regression and sample inputs with every type of their references, `mahoqc-fcidump` left out: 366 of 366 runs equal in output but `run` and `provenance`, exit status, messages and files. Among them are all inputs of both paths without the key and with `"mp2"`. The five new inputs of a path are refused by the old programs.

<a id="part-f-wrong-state"></a>
**An optimization can end in a wrong state without an error.** N2, 6-31G, CCSD, two frozen orbitals, symmetry off, up to 2000 evaluations, started at 2.6 bohr: the core guess ends on the [excited determinant](#n2-determinant), and 13 evaluations, the start and one refused trial included, lead to 4.1345 bohr and -108.603314 hartree with all thresholds met. From 2.0821 bohr the result is 2.1318 bohr and -109.096013 hartree. The smallest `branch_overlap` is 0.99778, no gate reacts; only a warning on negative curvature appears. The [manual](../manual/mahoqc-optimize.md#cc-another-solution) says what the rows show. No check was added, and none will be in M11 (owner decision of 2027-01-01): large amplitudes and the T1 diagnostic do not find a wrong determinant reliably, and a run without a warning would reassure falsely.

*Harness.* The largest changes: the checks of [MP2 gradients](../design/regression-harness.md#mp2-path-checks) and paths take what a method has of its own as an argument; every archive of M10 passes as before.
*Tolerances of the cases* were written before the runs, with two exceptions: that of the triples of H4 in binary32, since the first run was $1.1\cdot10^{-6}$ hartree from binary128 and my estimate $1\cdot10^{-6}$ (now $5\cdot10^{-6}$), and that of the Hartree–Fock energy at optimized geometries, $4\cdot10^{-7}$ in place of $2\cdot10^{-7}$ hartree, which follows from the slope there.

<a id="part-f-run"></a>
**Run,** 2026-12-31, kernel Haswell. Release, all types: 466 of 467, the tests of this part, of `mahoqc-cc-gradient`, `mahoqc-mp2-gradient`, both paths with and without MP2, of `io`, samples and the harness. With sanitizers and the default types 358 tests and with all types 235 of the same kinds; three expectations of `io_check_input` were wrong and are corrected, and these tests pass now. The one failure left in every tree is `regression-tools-tests`, since the [self references](../../regressions/M000011/README.md) of the new cases name a tree with changes; in a copy in which they name the commit it passes, and so do all new cases, in Release and with sanitizers, and the eight older cases of both path programs. They were made again after the commit, with equal numbers, from `64bb648` in `e354672`.
Longest tests of this part with sanitizers: `cc-frequencies-executable-types-mpfr-rohf` 25 s, `-observed` 22 s. `cc-path-checks-line-water` takes 29 s with four jobs and runs in optimized builds only. The seven sources concerned pass the syntax check of Clang 21 without the wide types.

*Open after this step:* the published values of F2 and HO2, now [compared](#part-f-published); the regression case of F2, since [decided](#part-f-f2-case); no comparison of a geometry or a frequency with another program. The N2 example shows that a user must look at the state.

<a id="part-f-published"></a>
### Results of part F, step 2: published values

2026-12-31, by Pi, Claude Opus 5.6, the model of the authors, binary64, kernel Haswell. HO2 and F2 are compared as [planned](#published), and no limit was changed. **Two limits are missed: the energy of UHF-CCSD(T) by $0.03\cdot10^{-6}$ hartree and one distance of ROHF-CCSD(T) by 0.1 unit.** They stay recorded as misses without a known cause. The owner accepted them on 2027-01-01 as exceptions for these two numbers alone; the limits stay.

*Input.* The [basis](../../tools/reference/ho2-basis.json) was typed from [Dunning (1970)](../references/bibliography.md#dunning-1970), p. 2831, tables IV.A and VI.A, by two AI readers, the second without the file of the first (Pi, GPT 6.3 Astra); the files are equal in every number. The set and both polarization exponents are named by [Watts et al. (1992)](../references/bibliography.md#watts-1992), p. 5; the 37 functions follow. [`cc-published-values.py`](../../tools/reference/cc-published-values.py) makes the inputs and all comparisons. It is no test of CTest, since it ends with status 1 because of the misses. Differences below are calculated minus printed.

*Choices that the plan left open:*

| Choice | Taken | When |
| --- | --- | --- |
| Exponents for the scale factor 1.2: exact products with 1.44, or the rounded ones that Dunning prints (0.6534 for 0.653472) | Exact products | Before any energy was calculated |
| Grouping of the primitives: 3.4136 belongs to the group of six and 9.5322 stands alone | As the rules of the table and a note on p. 2825 say | Read alike by the second reader, who calculated no energy |
| p function of hydrogen | 0.7 as printed, not scaled | Not recorded |
| Contraction coefficients | For normalized primitives | Not recorded |

*UHF energy.* Printed −150.216913 hartree. The factor 1 misses by $+1472\cdot10^{-6}$ hartree, the factor **1.2** gives $-0.45\cdot10^{-6}$ and is taken. A check outside the plan: with this s and p set and the factor 1.2 water has −76.009257 hartree, printed −76.0093 (Dunning, p. 2826); it does not test the polarization functions.

*Energies of HO2* at the printed geometries, [Watts et al. (1993)](../references/bibliography.md#watts-1993), p. 8730, table VI; limit $1\cdot10^{-6}$ hartree. State ${}^2A''$; the other occupations that were run have higher energies of the determinant, stability was not tested.

| | Printed, hartree | Difference, $10^{-6}$ hartree | |
| --- | ---: | ---: | --- |
| ROHF-CCSD | −150.602950 | +0.62 | met |
| UHF-CCSD | −150.603088 | +0.78 | met |
| ROHF-CCSD(T) | −150.612361 | +0.84 | met |
| UHF-CCSD(T) | −150.612353 | **+1.03** | **missed** |

*Optimized geometries of HO2,* `mahoqc-optimize`, default thresholds, 6 or 7 evaluations from the printed geometry. Differences in units of the last printed digit, $10^{-4}$ angstrom and 0.01 degrees; limit 1. Eleven of twelve are met.

| | $r(\mathrm{HO})$ | $r(\mathrm{OO})$ | Angle |
| --- | ---: | ---: | ---: |
| ROHF-CCSD | 0.9727: +0.16 | 1.3365: −0.48 | 104.26: +0.12 |
| UHF-CCSD | 0.9728: −0.37 | 1.3361: +0.26 | 104.27: +0.21 |
| ROHF-CCSD(T) | 0.9746: −0.51 | 1.3434: **+1.10, missed** | 104.04: −0.18 |
| UHF-CCSD(T) | 0.9746: −0.25 | 1.3434: −0.45 | 104.04: +0.32 |

*F2,* cc-pVDZ, limit 0.01 pm: CCSD 143.1835 pm, **+0.0035**; CCSD(T) 145.7510 pm, **+0.0010**. Both are met. The [page](../references/bibliography.md#helgaker-jorgensen-olsen-mest) was read again before; the plan needed no correction.

*Diagnosis, made afterwards;* it changes no result. The energies with the rounded exponents were calculated when the four energies above were known, the geometries with them later still, when all numbers were. With the rounded exponents of Dunning, `--hydrogen rounded`, the four coupled-cluster energies differ by −0.31, −0.15, −0.12 and +0.08 in the order of the table, but the UHF energy by −1.12, which misses its limit. So **neither set meets all five limits**. The rounded one is consistent with all four coupled-cluster energies; that does not show which digits the authors used. The distance, optimized again, is off by 1.09 units with it too, so that the exponents do not explain that miss. Our largest force at the printed geometry is $8.5\cdot10^{-5}$ hartree/bohr there; a printed optimization that stopped at such a force would explain it, which is a guess.

*What this shows.* For one open-shell molecule three of four coupled-cluster energies and eleven of twelve coordinates meet limits near the rounding of the print; neither miss is explained. The stationary geometries test the forces **only indirectly**: no printed force was compared, and a missing term of $10^{-4}$ hartree/bohr along the O–O distance would move it by only 1.3 units, which rounding can hide. The forces themselves rest on the [differences of energies](#part-d-slopes). The bond length of F2 tests the closed shell with the triples, whose effect is 2.57 pm.
*What it does not show.* Anything below the last printed digit, a frozen core, other elements, frequencies, single components of a gradient, or the state beyond this one. The choice of the factor 1.2 rests on one of the compared numbers, the UHF energy; its agreement is therefore no evidence of its own. The printed numbers were read by AI agents only.

<a id="part-f-f2-case"></a>
*Regression case of F2.* Prepared and **not added: it takes 41 s in Release and 476 s with sanitizers**, above the 30 s of the plan in both. It passes its comparison in a copy of the tree. A start at the printed distance saves one of four evaluations (31 s in Release); 6-31G in place of cc-pVDZ takes 7 s and 84 s. By owner decision of 2027-01-01 there is no regression case, but the long check `cc-published-values-f2` of optimized builds, `cc-published-values.py f2`, 34 s with two jobs, run weekly in the job `long-mpfr`. It tests against the print and not against an earlier run. The optimization of [water](../../regressions/M000011/README.md) stays the change detector of the closed shell.
The tolerance of its Hartree–Fock energy, $4\cdot10^{-7}$ hartree, follows from the slope of that energy, 0.076 hartree/bohr at the final distance, times $4\cdot10^{-6}$ bohr, twice the tolerance of a coordinate.

<a id="review-f"></a>
### Review and judgement of part F

Reviewed on 2027-01-01 by Pi, GPT 6.3 Astra, the [published values](#part-f-published) included, without a new build. A calculation of its own: the wavenumber of LiH (RHF, CCSD(T), STO-3G, binary64) from two separate gradients of `mahoqc-cc-gradient` and the masses is 1506.3307158200 cm⁻¹, in the output of `mahoqc-frequencies` 1506.3307158182. It reduced the six optimized geometries again and compared the slope of the saved energies of HO2 along O–O with the gradients: for CCSD(T) they agree within $7\cdot10^{-11}$ hartree/bohr, so that an error of the optimizer or of this derivative does not explain the miss. No error in a program was found.
A second agent of the same model read the [manual](../manual/README.md) and ran its examples. Judged on the same day by Pi, Claude Opus 5.6, the model of the author. **No human has reviewed part F.** All findings applied:

| Finding | Change |
| --- | --- |
| The harness accepted sums of evaluations of zero for displaced points with excitations | At least one evaluation of each kind for every point, and for every row of an optimization; changed outputs with lost evaluations are in `-harness` of both programs |
| The record said more on forces than the geometries show, and named the exponents of the authors | [Corrected](#part-f-published) |
| N2 example: 13 evaluations and not steps, smallest overlap about 0.998, comparison at the same geometry | [Here](#part-f-wrong-state) and in the manual |
| **Manual, major:** energies of an optimization and of the reference of frequencies "must agree within about $10^{-10}$ hartree", which in binary32 would make a user change a correct state; water differs there by $2.5\cdot10^{-5}$ | Limited to the example in binary64, with what to compare elsewhere |
| Manual, eight minor: who reads `cc_gradient`, tests of M11, floor of the forces without correlation, gates of net force and torque, iterations of N2 with 256 bits, complex types, one error of the response | Corrected |

*Found by the judge:* the weekly job `long-mpfr` required `cc-path-checks-hessian-nh2` to be registered, but its selection left the test out, so that it would not have run; corrected. The gate of the torque warning was still called "under owner review" in the manual, though the owner accepted it with M5.
*Decided by the owner on 2027-01-01,* as recommended by judge and reviewer: both misses of HO2 accepted as exceptions, F2 as a [long check](#part-f-f2-case), no automatic warning for a doubtful state in M11.

*Run after the changes,* kernel Haswell, Release with all types: the 167 tests of both path programs with MP2 and with coupled cluster, of their regression cases and of the repository tools. 162 pass. The other five, `regression-files`, `regression-tools-tests` and three new cases, fail because the [self references](../../regressions/M000011/README.md) name a tree with changes; in a copy in which they name the commit all five pass. `-harness` and `-special` of both programs also pass with sanitizers. No compiled code changed. The whole suites ran at the [closure](#closure-run).

<a id="manual-limits"></a>
*Limits of the reading of the manual.* The reader ran the examples of all 20 pages and all 48 samples, compared what M11 changed with the code, and searched the full text. It did **not** read every older paragraph line by line, force every error, or run the commands that configure, build, install or run whole suites; some of these ran at the [closure](#closure-installation). Seven pages were corrected by the judge and not read again by another agent: installation, input document, `mahoqc-scf-gradient`, `mahoqc-mp2-gradient`, `mahoqc-cc-gradient`, `mahoqc-optimize`, `mahoqc-frequencies`. "Verified at M11" on a page holds within these limits.

<a id="source-fidelity"></a>
### Second reading of the sources

On 2026-12-31 an AI reader (Pi, GPT 6.3 Astra) compared the documents of M11 at `2e26e14` with page images of the sources and repeated parts of the algebra. Pi, Claude Opus 5.6, the model of the authors, judged the 16 findings, opened the pages concerned again and entered the corrections, which have not been reviewed again. **No human has read the sources.**

| Source | Pages of the reader | Pages of the judge |
| --- | --- | --- |
| [Dunning (1970)](../references/bibliography.md#dunning-1970) | 2823, 2831, 2833 | 2823 |
| [Scheiner et al. (1987)](../references/bibliography.md#scheiner-1987) | 5361, 5369–5373 | 5369–5371 |
| [Salter et al. (1989)](../references/bibliography.md#salter-1989) | 1752, 1757, 1761, 1762, 1766 | 1761 |
| [Koch et al. (1990)](../references/bibliography.md#koch-1990) | 4924–4926, 4928–4932, 4934, 4940 | 4925, 4926, 4929, 4930, 4932 |
| [Gauss, Stanton and Bartlett (1991)](../references/bibliography.md#gauss-stanton-bartlett-1991) | 2623, 2625–2628, 2638 | 2625–2628 |
| [Gauss et al. (1991)](../references/bibliography.md#gauss-1991) | 207, 209–211, 215 | – |
| [Rendell and Lee (1991)](../references/bibliography.md#rendell-lee-1991) | 6219, 6221–6224, 6228 | 6221–6223 |
| [Scuseria (1991)](../references/bibliography.md#scuseria-1991) | 442, 443, 447 | 443 |
| [Lee and Rendell (1991)](../references/bibliography.md#lee-rendell-1991) | 6229–6232, 6236 | 6229–6232 |
| [Watts et al. (1992)](../references/bibliography.md#watts-1992) | 1–5, 7 | 2, 4, 5 |
| [Watts et al. (1993)](../references/bibliography.md#watts-1993) | 8718, 8721–8727, 8729, 8730, 8733 | 8723, 8730 |
| [Halkier et al. (1997)](../references/bibliography.md#halkier-1997) | 849, 851, 852, 865, 866 | 851, 852, 865 |
| [Hald et al. (2003)](../references/bibliography.md#hald-2003) | 2985–2996, 2998 | 2986, 2988, 2990–2994 |
| [Textbook](../references/bibliography.md#helgaker-jorgensen-olsen-mest) | Front matter, 827–829 | 828, 829 |

*Result.* No displayed equation, code, test or reference value changed. Two statements on papers were wrong: Hald et al. **keep** the occupied–virtual block of the density, and (A1)–(A21) of Halkier et al. are multiplier equations and not densities. Corrected or made more precise besides: what Koch et al. assume and how their matrix is normalized, the changes to (22), (49), (58) and (59) of Rendell and Lee, the symmetrization behind (15) of Lee and Rendell, what these authors say on close levels, the condition under which the [response equations](../formulation/gradients/orbital-response.md#rsp-eq-030) become those of M10, the [relaxed pair of two electrons](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-063) without a frozen core, a [normalization](../derivations/gradients/coupled-cluster-gradients.md#ccg-eq-163), and statements that were too general.

*Limits.* The [publisher's note](../references/bibliography.md#hald-2003) on Hald et al. is **not at hand**, so that everything said about that paper is provisional. The reader did not evaluate every long formula again. No registry and no errata were searched.

<a id="closure-run"></a>
## Closure run, 2027-01-01

The whole suites and the long tests were run by Claude Code on `e354672` with a clean tree; a script made the numbers from their logs. This record was written by an AI agent (Pi, Claude Opus 5.6). After `e354672` only documents changed.

**Whole suites.** All default tests with the regressions of M0 to M11, once in each configuration, in the Ubuntu 26.04 environment of the CI: GCC 15.2, OpenBLAS with 64-bit integers, kernel Haswell, one BLAS thread, on a shared host with 64 cores, the three configurations side by side with 12 jobs in all.

| Configuration, all GCC | Types | Passed / total | Regressions | Of these M11 | Elapsed (s) |
| --- | --- | ---: | ---: | ---: | ---: |
| Debug, `-O1`, address and undefined-behavior sanitizers | binary32, binary64 | 926/926 | 241 | 10 | 957.42 |
| The same | All four | 1426/1426 | 347 | 12 | 2097.00 |
| Release, `-O2`, no sanitizers | All four | 1444/1444 | 347 | 12 | 773.11 |

No test failed, was skipped or was repeated. The regressions are 186 distinct cases, 9 of M11.

Not tested: Clang, by owner decision of 2026-12-29, and other kernels than Haswell.

<a id="closure-long"></a>
**Long tests, run locally.** The [27 tests without a CI job](mp2-gradients.md#closure-long), which run at every closure by owner decision, and two new ones of the weekly job `long-mpfr`: the bond lengths of F2 and the Hessian of NH2.

51 of 51 passed in 2528 s, the longest, `scf-symmetry-benzene-512`, in 1300 s. They are the 27, these two and the 22 of default types, which the weekly job `long` also runs. `cc-published-values-f2`, the bond lengths of F2, took 35 s. `cc-path-checks-hessian-nh2`, the Hessian of NH2, took 270 s.

The 18 [energy differences with 512 bits](#part-d-slopes) ran in part D and run again in the CI below.

<a id="closure-installation"></a>
*[Installation page](../manual/installation.md).* Run by Claude Code in a new clone of `e354672`, in the same environment but with the kernel that the host selects. The printed commands for the Release build with four types (`-j4`) and `cmake --install` passed without a warning. The 13 installed programs give `20270101-m011-dev (e354672)`. Installed `mahoqc-frequencies` on the sample [`cc-freq-water`](../../samples/M000011/cc-freq-water/README.md), both data variables unset: 1669.75, 3603.15 and 3766.39 cm⁻¹, no imaginary mode. The regression command with `--milestone M11 --enabled-types binary64`: 184 of 184 runs passed. *Not run:* the developer preset, the build of the page with long tests, `ctest` in the clone, `build-mplapack.sh`.

<a id="closure-ci"></a>
**CI of the pushed commit `28f3d2f` with all long jobs.** Started by hand on 2027-01-01, one run, [53082669764](https://github.com/nakatamaho/mahoqc/actions/runs/53082669764). No test failed or was skipped; test times are those that CTest prints. Against `e354672`, the commit of the closure run, only documents differ.

| Job | Result |
| --- | --- |
| `checks` | Success, 926 of 926 tests in 728 s |
| `full` | Success, 1426 of 1426 in 2555 s |
| `full-release` | Success, 1444 of 1444 in 648 s |
| `long` | Success, 22 of 22 in 4219 s |
| `long-mpfr` | Success, 117 of 117 in 3405 s, with the 18 energy differences with 512 bits, the Hessian of NH2 and the bond lengths of F2 |

*Jobs started again.* `full` ran at its second and `long-mpfr` at its seventh start. The earlier starts stopped after about 20 s, before anything was built: GitHub was changing the runner image, and the key of the MPLAPACK installation on the new image differed from that of the job `mplapack`, which ran on the old one. The commit was the same in all.

The [27 long tests without a CI job](#closure-long) are not in this run.

<a id="closure-timing"></a>
**Times above the target** of [about 30 s](README.md#test-run-time). The exception of M10 held for its closure run only. On 2027-01-01 the owner accepted the tests below as an exception for this run only. Three configurations side by side lengthen the time of a test; in M10 three tests took [1.6 to 1.8 times](mp2-gradients.md#closure-timing) as long as alone.

39 tests are above 30 s in at least one configuration: 7 with sanitizers, two types, 37 with sanitizers, all types, 1 in Release, all types. New tests of M11: 2; older tests that are not in the [table of M10](mp2-gradients.md#closure-timing): 5; in that table: 32. CTest wall seconds, bold above 30 s, a dash for a test not registered there.

| Test | In M10 | Sanitizers, two types | Sanitizers, all types | Release, all types |
| --- | --- | ---: | ---: | ---: |
| `cc-frequencies-executable-observed` | **new test** | **32.22** | 23.67 | 2.41 |
| `cc-path-checks-line-water` | **new test** | – | – | **30.37** |
| `mp2-gradient-molecules-rhf-256` | **no** | – | **42.56** | 1.18 |
| `mp2-frequencies-executable-replay-mpfr-rohf` | **no** | – | **34.11** | 1.24 |
| `symbolic-mp2-densities` | **no** | 6.75 | **31.22** | 8.88 |
| `mp2-optimize-executable-harness-rohf` | **no** | 10.22 | **31.10** | 8.99 |
| `mp2-path-symmetry-rohf-256` | **no** | – | **30.80** | 1.02 |
| `scf-symmetry-molecules-512` | yes | – | **229.23** | 21.83 |
| `scf-symmetry-split-53` | yes | **194.33** | **196.95** | 17.84 |
| `scf-symmetry-split-24` | yes | **182.20** | **178.85** | 19.13 |
| `regression:scf-rhf-water-ccpvdz:mpfr-256` | yes | – | **157.04** | 18.38 |
| `scf-symmetry-molecules-256` | yes | – | **136.59** | 16.01 |
| `rdm-ci-calibration` | yes | 20.73 | **126.24** | 20.69 |
| `rdm-ci-states-mpfr` | yes | – | **124.92** | 15.89 |
| `rdm-ci-density-mpfr` | yes | – | **113.92** | 15.26 |
| `scf_gradient-typed-mpfr-512` | yes | – | **108.36** | 11.87 |
| `regression:sym-rhf-ethylene:mpfr-256` | yes | – | **102.34** | 9.30 |
| `regression:sym-detect-icosahedron:mpfr-256` | yes | – | **100.87** | 11.32 |
| `scf_gradient-executable-references-mpfr-256` | yes | – | **94.57** | 8.97 |
| `scf_gradient-executable-invariance-mpfr-256` | yes | – | **90.09** | 8.51 |
| `scf_gradient-typed-mpfr-256` | yes | – | **90.07** | 7.88 |
| `scf-symmetry-benzene-53` | yes | **76.74** | **89.07** | 9.83 |
| `scf-symmetry-restart-512` | yes | – | **82.06** | 9.91 |
| `scf-symmetry-benzene-24` | yes | **69.53** | **79.92** | 8.97 |
| `rdm-ci-density` | yes | **37.97** | **79.88** | 6.61 |
| `symmetry-focused-512` | yes | – | **65.15** | 7.53 |
| `rdm-ci-states-oracle` | yes | 28.47 | **64.59** | 28.33 |
| `optimize-executable-water-binary128-113` | yes | – | **62.16** | 18.15 |
| `scf_gradient-executable-contract-mpfr-256` | yes | – | **60.80** | 5.81 |
| `symmetry-focused-256` | yes | – | **60.14** | 6.71 |
| `rdm-ci-states-memory` | yes | 14.99 | **59.08** | 12.05 |
| `rdm-ci-states` | yes | 28.38 | **58.33** | 6.96 |
| `scf-symmetry-restart-256` | yes | – | **55.54** | 5.08 |
| `rdm-ci-density-memory` | yes | 16.40 | **43.35** | 14.37 |
| `rdm-ci-calibration-high` | yes | 28.01 | **42.80** | 7.12 |
| `scf_gradient-executable-references-631g-binary128-113` | yes | – | **34.18** | 10.78 |
| `regression:ci-fci-water-off:binary64` | yes | **31.25** | **33.96** | 1.28 |
| `optimize-executable-ammonia-binary64-53` | yes | 23.93 | **33.20** | 2.11 |
| `optimize-executable-contract-mpfr-256` | yes | – | **31.69** | 2.25 |

<a id="exit-criteria"></a>
## Exit criteria

Criteria 1 to 8 are those of the [roadmap](../../ROADMAP.md#exit-criteria), a to f those that the plan of M11 added before any code. The owner accepted M11 on 2027-01-01, with the limits in the table.

| Criterion | Evidence | Limited or open |
| --- | --- | --- |
| 1. References, metadata | 13 papers and the textbook in the [bibliography](../references/bibliography.md#m11-references); [second reading](#source-fidelity) on page images | **No human has read the sources or the printed numbers.** The publisher's note on Hald et al. is not at hand. *Triples for ROHF:* the one source of the gradient is [Watts et al. (1993)](../references/bibliography.md#watts-1993); it was compared [by algebra](../notes/cc/m11-cc-gradients-notes.md#triples-comparison), not evaluated as printed, with (66) not tested. For the frozen core of ROHF and the spin blocks no explicit formulas were [found](../notes/cc/m11-cc-gradients-notes.md#sources); these are our own derivation |
| 2. Derivation, formulation, IDs | [Conventions](../formulation/cc/cc-gradient-conventions.md), [multipliers](../formulation/cc/ccsd-multipliers.md), [triples](../formulation/cc/triples-gradient.md), [response](../formulation/gradients/orbital-response.md#occupied-virtual-block), [gradient and matrices](../formulation/gradients/coupled-cluster-gradients.md), each with a derivation; [exact programs](#symbolic); the check of the equation IDs passes | The exact programs hold for the sizes run |
| 3. Design | [Coupled-cluster gradients](../design/cc-gradients.md) | – |
| 4. Implementation, every scalar type | Comparison with the [verifier](#oracle) in the results of parts [B](#part-b-results), [C](#part-c-results) and [E](#part-e-results); builds with all four types, [above](#closure-run) | **One compiler, GCC, and one kernel, Haswell** |
| 5. Verification recorded | [Energy differences](#part-d-slopes) with 512 bits for three references; density matrices as [derivatives of the energy](#part-e-derivatives); a row of a [Hessian](#part-f-hessian); [published values](#part-f-published) of HO2 and F2 | **Two published numbers missed**, accepted for these two alone. **No forces, density matrices or frequencies were compared with another program**; HO2 tests the forces of ROHF only indirectly. **An optimization can [end on an excited determinant](#part-f-wrong-state)** without an error or a warning of its own. Reviews were made by AI agents; the code, the verifier and the corrections are by one model in separate sessions |
| 6. Regressions of M0 to M11 | [Whole suites](#closure-run) in three configurations | [CI with all long jobs](#closure-ci) passed. The references of M11 are those of MahoQC itself and only detect changes |
| 7. Provenance | [Derivation map](../provenance/derivation-map.md#m11-documents-provenance) | No human has reviewed it |
| 8. Manual | [`mahoqc-cc-gradient`](../manual/mahoqc-cc-gradient.md), sections in [`mahoqc-optimize`](../manual/mahoqc-optimize.md#optimization-with-cc) and [`mahoqc-frequencies`](../manual/mahoqc-frequencies.md#frequencies-with-cc); every page records "Verified at M11"; its check passes | Old pages were **not read line by line again**, seven corrected ones not read again ([limits](#manual-limits)) |
| a. Every limit of parts B to F met, or an owner decision for that one number | [B](#part-b-results), [C](#part-c-results), [D](#part-d-results), [E](#part-e-results), [F](#part-f-results): all met | The two misses of HO2, [decided](#review-f) on 2027-01-01. Two tolerances of regression cases were [set after the first run](#part-f-wrong-state) |
| b. Energy differences with 512 bits for six systems and both models, both planted faults found | [18 of 18](#part-d-slopes); [fault 1](#part-c-results), [fault 2](#part-d-slopes) | Two small molecules in a minimal basis |
| c. $\tau_\lambda$, $c_t$, $c_\lambda$ decided by the owner on measured numbers | [$\tau_\lambda$](#part-b-measured), [constants](#part-d-noise), both 2026-12-30 | Largest values of a sample, no bounds |
| d. F2 and HO2 compared, whatever the result | [17 of 19](#part-f-published) within their limits | The misses have no known cause |
| e. Outputs of `mahoqc-cc` and of the programs with MP2 unchanged over their inputs | `mahoqc-cc` in [34 runs](#part-bc-results); eleven programs in 358, 358 and 366 runs, in parts [D](#part-d-unchanged), [E](#part-e-results) and [F](#part-f-results) | Regression and sample inputs |
| f. The manual says what [no run can show](#open) | [Another solution](../manual/mahoqc-cc-gradient.md#another-solution), [a wrong state](../manual/mahoqc-optimize.md#cc-another-solution) | – |

<a id="open"></a>
## What this plan does not show

- That a CC solution is the intended one, that the determinant is stable, or how accurate a gradient is near a singular Jacobian or response matrix.
- An error shared by energy and forces. The energies rest on M9, with published values and another program.
- ROHF forces against another program; HO2 is one molecule in print.
- Density matrices of order two against anything but the verifier and derivatives of our own energies.
- Molecules of more than about 60 functions, and times or memory there beyond counts and plans.

<a id="owner-acceptance"></a>
## What the owner accepted

**Decided before the closure.** Each decision holds for its point only.

| Date | Decision |
| --- | --- |
| 2026-12-30 | [Scope of M11](../notes/cc/m11-cc-gradients-notes.md#scope); [part A](#owner-acceptance-a); parts [B](#part-b-results) and [C](#part-c-results) with the [default of $\tau_\lambda$](#part-b-measured); [part D](#part-d-results) with $c_t=c_\lambda=1$ [per bohr](#part-d-noise) and the factor 1 of the [two passes](#part-d-calibration); the default thresholds and numbers of evaluations of CCSD [stay](#part-d-chain) |
| 2026-12-31 | [Part E](#part-e-results); no request [loosens](../design/cc-gradients.md#program) the four thresholds of `mahoqc-cc-gradient`; the stretched N2 of part D is [not measured again](#n2-determinant) |
| 2027-01-01 | The [two misses](#part-f-published) of HO2, for these two numbers; F2 as a [long check](#part-f-f2-case) and no regression case; [no automatic warning](#part-f-wrong-state) for a doubtful state in M11 |

**Accepted on 2027-01-01,** with the limits named:

1. **Part F:** [optimization and frequencies](#part-f-results) with CCSD and CCSD(T), nine regression cases, two samples, the [second reading of the sources](#source-fidelity) and the [reading of the manual](#manual-limits). Most important limit: no geometry or frequency was compared with another program, and a run can follow a wrong state without an error.
2. **Test times:** the exception for the [tests above 30 s](#closure-timing) in this run.
3. **M11 as a whole,** after the [CI with all long jobs](#closure-ci), with the limits in the [table](#exit-criteria).

<a id="owner-acceptance-a"></a>
## What the owner accepted in part A

The owner accepted all four points on 2026-12-30, together with the start of parts B and C. The documents had been [reviewed and judged](#review-a).

1. **Formulation and derivations,** the [conventions](../formulation/cc/cc-gradient-conventions.md) as the one place for factors. Limits: finite models, no human reader of the sources.
2. **Verifier and fixture,** its size of 1.65 MB, above the usual megabyte of a module; half of it are the connected parts, which alone test the matrix of order two.
3. **Design,** above all: two new backend operations; one limit for each phase with the memory table; $E_{(\mathrm T)}$ of the gradient programs equal to that of `mahoqc-cc` within rounding only; the old path of the response for a zero block; `cc.model` refused where `method.correlation` names the model; the warning in every run that no check identifies the CC root.
4. **This plan** with its limits, those for the published values of [F2 and HO2](#published) above all, fixed before any result exists; two planted faults; 18 weekly tests, about 45 minutes of processor time in all, and one Hessian of 20 to 30 minutes, both estimated, in the job `long-mpfr`.

$c_t$, $c_\lambda$ and the factor of the two passes ([part D](#part-d-noise)) were decided on 2026-12-30. $\tau_\lambda$ ([measured](#part-b-measured) in part B) was confirmed with the acceptance of parts B and C on 2026-12-30.
