# MP2 gradients: reference, densities, response and program

M10. Proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; all parts are implemented, and their texts state what the code does. Results: [A](../verification/mp2-gradients.md#part-a-results), [solver](../verification/linalg.md#solver-results) and [response](../verification/mp2-gradients.md#part-b-results) of B, [B2](../verification/mp2-gradients.md#part-b2-results), [C](../verification/mp2-gradients.md#part-c-results) with its [second step](../verification/mp2-gradients.md#part-c-step-2), [D](../verification/mp2-gradients.md#part-d-results) with its [program](../verification/mp2-gradients.md#part-d-step-2) and [comparison](../verification/mp2-gradients.md#part-d-step-3), [E](../verification/mp2-gradients.md#part-e-results) with its [programs](../verification/mp2-gradients.md#part-e-step-2) and [comparisons](../verification/mp2-gradients.md#part-e-step-3). The owner [accepted the gradients](../verification/mp2-gradients.md#part-d-acceptance) on 2026-12-29 and [everything else](../verification/mp2-gradients.md#owner-acceptance) on 2026-12-30. The [scope](../notes/mp2/m10-mp2-gradients-notes.md#scope) and the
[parts](../../ROADMAP.md#m10-parts) are fixed by the owner decisions of 2026-12-26. This document holds the designs of part A, of [part B](#response) for RHF and UHF and, added on 2026-12-27 and reviewed and corrected in the same way, of [part B2](#rohf-response) for ROHF, of [part C](#contraction), the gradient, of [part D](#density-matrices), the density matrices with the program [`mahoqc-mp2-gradient`](#mp2-gradient-program), and of [part E](#paths), optimization and frequencies. Mathematics: [densities](../formulation/mp2/mp2-densities.md), [response](../formulation/gradients/orbital-response.md) and [that of ROHF](../formulation/gradients/rohf-response.md), [gradient](../formulation/gradients/correlated-gradients.md), [density matrices](../formulation/mp2/mp2-density-matrices.md), [paths](../formulation/gradients/correlated-paths.md), [energy](../formulation/mp2/mp2.md). Acceptance: [plan](../verification/mp2-gradients.md).

Parts A, B, B2 and C are library code, which the programs of parts D and E call. From part A on `mp2`, and with it the existing programs, uses the [common reference](#spin-reference). Of the existing programs only `mahoqc-optimize` and `mahoqc-frequencies` ask for MP2 densities and a response, with the [new key of part E](#paths); without it **every output of every existing program stays bit-identical**.

M11 uses response, contraction, density containers and paths of this document for coupled cluster; what it extends, and that nothing here changes a bit, is in its [design](cc-gradients.md#unchanged) (accepted by the owner on 2026-12-30).

<a id="modules"></a>
## Modules

| Module | M10 content | Part |
| --- | --- | --- |
| `posthf` (extended) | [Common reference](#spin-reference); amplitudes, $D^{(0)}$, $\Theta$; memory plan; $\Gamma^{\mathrm{ns}}$ for one pair of shells; [density matrices](#density-matrices) of orders one and two with their checks | A, C and D, implemented |
| `linalg` (extended) | [Linear solver for symmetric systems](linear-algebra.md#symmetric-solver) | B, implemented |
| `scf` (extended) | Two-electron part of the Fock matrices alone, `two_electron_part` | B, implemented |
| `response_gradient` (new, layer 4) | Independent of the method: from $D^{(0)}$ and $\Theta$ to the relaxed density, the energy-weighted density and the matrix of the dropped modes, the weights of the gradient | B and, for ROHF, B2, implemented |
| `scf_gradient` (extended) | [Contraction](#contraction) of given weights with the derivative integrals; [evaluator with a method](#path-evaluator) | C and E, implemented |
| `rdm` (unchanged container) | [Filled](#density-matrices) with MP2 matrices by `posthf` | D, implemented |

`response_gradient` must not know MP2: it takes views and names no type of `posthf`, `cc`, `ci` or `rdm`. The parts meet in the executables, where a function of `apps/common` calls `posthf` and passes its result on. That `cc` depends on `posthf` already is no reason to put the common part there.

<a id="spin-reference"></a>
## Common reference

[`posthf::SpinReference<Real>`](../../modules/posthf/include/mahoqc/posthf/spin_reference.hpp), for RHF, UHF and ROHF. This answers the question that [part A0](mp2.md#open-shell-reference) left open: one type serves all three. It owns its matrices and does not depend on the SCF result after its construction. The AO integrals are not in it.

| Member | Content |
| --- | --- |
| `method`, `spin_summed` | The reference; whether RHF is treated with one set of orbitals |
| `common` | ROHF only: the orbitals of the SCF, one set for both spins, with their labels and the class counts $n_{\mathrm c},n_{\mathrm o},n_{\mathrm v}$. Empty for RHF and UHF, where `coefficients` and `labels` of each spin are those of the SCF |
| `spins` | One `SpinOrbitals` for RHF, alpha and beta otherwise, with the members "per spin" below |
| Per spin: `rotation` | $U^{\sigma}$ with $C^{\sigma}=CU^{\sigma}$, over all retained orbitals. The identity for RHF and UHF, then stored as empty |
| Per spin: `coefficients`, `energies`, `labels` | **All** retained orbitals, frozen ones as separate columns with their energies. The frozen–active multipliers of part B need each frozen orbital, not only the space |
| Per spin: `fock` | $f^{\sigma}=C^{\sigma T}F^{\sigma}C^{\sigma}$, all blocks as computed, nothing set to zero |
| Per spin: `density`, `fock_ao` | $P^{\sigma}$ as the SCF saved it (RHF: half of the total) and the physical $F^{\sigma}$ over AOs that the checks of the energy already build from it, with their choice of compensated sums. Not made again from the final orbitals. Part B needs $F^{\sigma}C^{\sigma}$ with its part outside the retained space, which $f^{\sigma}$ does not contain |
| Per spin: `occupied`, `frozen`, `active` | Number of occupied orbitals; column numbers **in this set**. For ROHF they are semicanonical orbitals and no columns of the coefficient file |
| `measured` | The values that `mp2` reports today: accuracy of the SCF, metric, defects, gaps, limits; among them the gap gate and the limits of the SCF accuracy that were applied. Its type `Mp2ReferenceValues` is also the base of `Mp2Result`. The singles of ROHF in it are zero until `mp2` has computed them |

For ROHF the members of a spin are those of `SemicanonicalSpin` of part A0, moved into the common type.

**One construction.** `make_spin_reference(Mp2Reference const&, frozen_core)` runs the checks of `mp2` on the reference and the core, with their order, limits, texts and locations: for RHF and UHF the [M6 checks](mp2.md#gates) with the limits of the [metric step](mp2.md#metric-step), for ROHF the [steps 1 to 6](mp2.md#rohf-energy) of part A0. The frozen count comes first, before anything of the reference is read. `mp2` calls the same function, so that the energy and the densities
cannot use different cores. The arithmetic moves without change. What `mp2` tests before and after stays in `mp2`: the conversion of the memory limit first, then range of the frozen count and reference, then slices, plan, denominators and sums. The builder alone therefore does not produce every error of the energy.
The builder tests the elements of $f_{ia}$ of a spin before its core. Their norm can overflow although all are finite; `fock_coupling` is then not finite, and `mp2` refuses it after the singles.
There is **one** frozen count, valid for both spins, as in M6. The frozen columns may differ between the spins, their number may not. The density function reads the column lists and would accept different numbers; only hand-made references of the tests have them, and such a reference does not pass through the builder. `cc` keeps its own order of checks and builds its reference as in part A0; no CC type enters `posthf`.

The orbital energies are those of the SCF (ROHF: of the semicanonical step), as in the energy. The final step of the SCF diagonalizes the physical Fock matrix inside the classes, so $f^{\sigma}-\epsilon^{\sigma}$ is of the size of rounding except between occupied and virtual orbitals. This is used in part B and is tested there.

<a id="densities"></a>
## Amplitudes and densities

`mp2_densities(SpinReference const&, ScfProblem const&, Mp2DensityOptions)` returns [`Mp2Densities<Real>`](../../modules/posthf/include/mahoqc/posthf/mp2_densities.hpp):

| Member | Content |
| --- | --- |
| `spin_summed` | True for RHF: every matrix is summed over the spins and there is one set. Otherwise one set for each spin. The two forms are never mixed |
| `correction` | $D^{(0)}$, $K_{\mathrm r}\times K_{\mathrm r}$ in $C^{\sigma}$, exactly symmetric: the two triangles of a product can differ in the last digit, and each pair gets the middle of its values. Frozen rows and columns are zero. The occupied–virtual block is nonzero for ROHF only |
| `theta` | $\Theta$, $K\times K_{\mathrm r}$ with an AO row, [`MPG-EQ-008`](../formulation/mp2/mp2-densities.md#mpg-eq-008) or [`MPG-EQ-009`](../formulation/mp2/mp2-densities.md#mpg-eq-009). Frozen columns are zero |
| `amplitudes` | Kept on request, `KeptAmplitudes` `active` or `occupied` in place of `none`: a hole is numbered among the active orbitals or, padded with zeros for [order two](#memory), among all occupied ones, a particle from the first virtual one. $t_{ij}^{ab}$ as a full block over $(i,a,j,b)$, first index fastest; one block of bare $t$ for RHF, $\alpha\alpha$, $\beta\beta$, $\alpha\beta$ otherwise, the last one as computed with a second hole of spin $\beta$. No packing of equal spins, as later steps rotate one index at a time |
| `singles` | ROHF: $t_i^{a\sigma}$ over all occupied $i$, zero if frozen |
| `measured` | For each spin the trace of $D^{(0)}$, summed in the order of the orbitals, and the traces of $\Theta$ over the occupied and over the virtual orbitals, each $4E_{\mathrm D}$ in the sum over the spins; $\sum D^{(0)}f=E_{\mathrm S}-E_{\mathrm D}$ ([`MPG-EQ-004`](../formulation/mp2/mp2-densities.md#mpg-eq-004)); largest defect of [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005); with symmetry the largest element between inequivalent species of $D^{(0)}$ and of $\Theta$ with an orbital row. With one set the second element of a pair is zero |
| `sums` | Added with part D, for the scales of [its checks](#density-checks). Over the doubles and, for ROHF, the singles, each unique amplitude $t=x/\Delta$ once: $\sum w\lvert t\rvert$, $\sum w/\lvert\Delta\rvert$, and the roots of $\sum w\,t^2$ and $\sum w/\Delta^2$, each root as a scale and a sum of scaled squares. Formed in the loop over $j$ behind step 4, from the working array, whatever is kept. They change no other number and are **not** tested here; a check refuses a sum that is not finite |

The measured values are returned without a limit of their own, but a value that is **not finite** is refused like an element of a matrix, so that every number that is returned is finite. Which of them stop a run is decided with the program in part D, from the measurements of this part.

The function divides by levels and does not test that $f$ is diagonal inside both spaces and that every pair has a gap; the builder has tested both. For a hand-made reference the measured defect of [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005) shows a violation of the first, not of the second.

<a id="schedule"></a>
### Schedule

The AO tensor is resident, as in M6. One second hole $j$ of spin $\tau$ at a time; $O_{\sigma}$, $V_{\sigma}$ are active holes and virtual orbitals. The rank-three arrays live together as stated. A spin without active holes or without virtual orbitals is run neither as $\tau$ nor as $\sigma$.

| Step for each $\tau$, $j$ | Result | Size | Products |
| --- | --- | --- | --- |
| 1 | $(j\nu\vert\lambda\kappa)$ | $K^3$ | $K^4$ |
| 2 | $(jb\vert\lambda\kappa)$; then 1 is released | $V_{\tau}K^2$ | $V_{\tau}K^3$ |
| 3, for each $\sigma$ | $(jb\vert\lambda a)$ | $V_{\tau}V_{\sigma}K$ | $V_{\tau}V_{\sigma}K^2$ |
| | $(jb\vert\lambda i)$ | $V_{\tau}O_{\sigma}K$ | $V_{\tau}O_{\sigma}K^2$ |
| | $(jb\vert ia)$ from the first of them | $V_{\tau}O_{\sigma}V_{\sigma}$ | $V_{\tau}V_{\sigma}O_{\sigma}K$ |
| 4 | $t_{ij}^{ab}{}^{\sigma\tau}$ for this $j$, **in place** of $(jb\vert ia)$; then a copy into the kept block, if there is one | none | |
| 5 | Additions to $\Theta^{\sigma}_{\lambda i}$, $\Theta^{\sigma}_{\lambda a}$ and $D^{(0)\sigma}$ | matrices | $V_{\tau}V_{\sigma}O_{\sigma}(2K+O_{\sigma}+V_{\sigma})$ |

- *Storage.* $b$ is the slowest index of every array with a $b$, so that each product is one call for a whole array or one for each $b$. Step 1 contracts the last index of the AO tensor.
- *Step 4 for equal spins.* The exchange integral is the same array with $a$, $b$ exchanged. Each pair $a<b$ is read completely before either element is overwritten; both get the same number with opposite signs. An element with $a=b$ or $i=j$ is set to exactly zero after its division: both integrals are equal in exact arithmetic, and a spin with one active hole would otherwise get rounding errors as $\Theta$. The antisymmetry in $i,j$ holds up to rounding, since the two elements come from different $j$; so does $t_{ij}^{ab}=t_{ji}^{ba}$, also for the closed shell, with an error that grows with the orbital coefficients ([consequence](#exchanged-pairs)). For opposite spins every element is divided alone.
- *Step 4 for the closed shell.* The array holds the bare $t$. Step 5 works for one $b$ at a time with two matrices over $(i,a)$: $t_{ij}^{ab}$ and $\tilde t_{ij}^{ab}=2t_{ij}^{ab}-t_{ij}^{ba}$, the latter formed from the bare array. No second array of rank three exists.
- *Nothing kept.* The steps are the same; only the copy is left out. Every sum is formed from the working array, never from the kept block, so that keeping changes no bit.
- The opposite-spin amplitudes occur twice, once from each spin of $j$, because the sums for $D^{(0)\sigma}$ and $\Theta^{\sigma}$ run over the other spin. Both are always computed. They come from two orders of transformation and need not agree in the last digits; the kept one is that with $j$ of spin $\beta$.
- The whole is of fifth order; closed shells do it once. ROHF costs the same as UHF, since the orbitals of its spins differ. The singles cost $O_{\sigma}V_{\sigma}$ divisions and $O_{\sigma}V_{\sigma}(O_{\sigma}+V_{\sigma})$ products for their part of $D^{(0)\sigma}$.
- Products are formed by `linalg::multiply`. The additions of step 5 are compensated for each element over $j$, in ascending order, alpha before beta. There is no batch, and therefore no number that depends on the memory limit.
- *Range.* As in [M9](cc.md#residual) and in the [energy](mp2.md#lost-products), a product lost to underflow is no error here. A result that is not finite is refused: an amplitude, its denominator (it would make the amplitude zero), an element of $D^{(0)}$ or $\Theta$, or a [measured value](#densities), whose sum can overflow although the matrices are finite. [Texts and order](#errors-a).
- Several of the papers also list the steps of a calculation ([Pople et al.](../references/bibliography.md#pople-1979), p. 235; [Salter et al.](../references/bibliography.md#salter-1987), p. 63; [Frisch et al.](../references/bibliography.md#frisch-1990), p. 277). This schedule was not taken from them. It follows from the sums of [`MPG-EQ-008`](../formulation/mp2/mp2-densities.md#mpg-eq-008) and the resident tensor of M6.

**Symmetry.** By owner decision the new steps are not blocked by species. The energy of M6 leaves out integrals that vanish by symmetry; here they are computed and are rounding errors. Both energies therefore agree only within a [budget](../verification/mp2-gradients.md#budgets-a). $D^{(0)}$ and $\Theta$ between inequivalent species are measured with the labels of the orbitals; an AO index has none.

**Scalar types.** The four real types, one source, no intermediate `double`.

<a id="memory"></a>
## Memory plan

Owner-visible meaning later, in part D: `mp2.memory_mib` limits **each phase** of an evaluation. Phases follow one another; what a phase does not hand on is released at its end.

| Phase | Payload | Part |
| --- | --- | --- |
| Energy | The M6 plan, unchanged and with the same limit, so that batch width and byte count are those of `mahoqc-mp2` | exists |
| Densities | $t$, reserved in full at the start if it is kept, and the rank-three arrays above for the larger spin $\tau$ | A |
| Response | $t$ only: always below the phase before | B, B2 |
| Contraction | $t$ and the arrays for one first shell, [below](#contraction-memory) | C |
| Order two | The packed matrix with $t$, then with the arrays of the energy check, [below](#density-memory) | D |

- *Densities phase*, elements: $T+\max_{\tau}\bigl[\max\bigl(K^3+V_{\tau}K^2,\ V_{\tau}K^2+\max_{\sigma}V_{\tau}(V_{\sigma}K+O_{\sigma}K+O_{\sigma}V_{\sigma})\bigr)\bigr]$ with $T=(OV)^2$ for a closed shell and $x_{\alpha}^2+x_{\beta}^2+x_{\alpha}x_{\beta}$, $x_{\sigma}=O_{\sigma}V_{\sigma}$, otherwise; $T=0$ if the amplitudes are not kept. Both maxima run over the spins with active holes and virtual orbitals; a maximum over nothing is zero. `plan_mp2_densities` returns $T$ and the whole in bytes without reserving anything; later phases take $T$ from it.
- *Order two.* If a density matrix of order two will be requested, ROHF needs $t$ over all occupied orbitals, since the rotation to the common orbitals mixes frozen and active ones. The plan takes this as an option now; the reserved size then uses $n_{\sigma}$ in place of $O_{\sigma}$ in $T$ alone. Elements with a frozen hole are set to zero. The two sizes are independent: a spin whose occupied orbitals are all frozen needs no working array, but keeps a block of zeros.
- *Counted* are arrays of rank three and four with their **reserved** size, in checked integer arithmetic, bytes as in M6 (object and significand words for MPFR). *Not counted*: the AO tensor, SCF data, matrices and vectors, metadata, allocator overhead.
- The plan is made before the first allocation. A limit accepts or refuses and never changes a number. No disk. If the limit is too small the error names the phase and the least sufficient number of bytes.
- The energy phase widens its batches up to the limit, so its peak grows with the limit. Only its **minimum** may be compared with the other phases.

| Example, binary64, MiB | $K=24$, $O=5$ | $K=60$, $O=8$ | $K=100$, $O=10$ |
| --- | ---: | ---: | ---: |
| $t$, closed shell / spin blocks with equal spins | 0.07 / 0.21 | 1.3 / 4.0 | 6.2 / 18.5 |
| Rank-three arrays | 0.19 | 3.1 | 14.5 |
| AO tensor, exists already | 2.5 | 99 | 763 |

These are values of the formulas for $V=K-O$, not measurements.

<a id="errors-a"></a>
## Errors and warnings of part A

| Condition, in this order | Kind and location |
| --- | --- |
| Builder: reference, gaps, core | As the energy: [M6](mp2.md#failure-order), [ROHF](mp2.md#rohf-contract) |
| `mp2_densities`: the memory limit is no positive number of MiB, or its bytes are not representable | `invalid_input` at `mp2.memory_mib` |
| Shapes that do not fit together; all sizes are read from them | `internal_error`, null |
| Extent or byte count not representable | `unsupported`, null |
| Memory limit too small: "MP2 densities phase needs at least … bytes" | `invalid_input` at `mp2.memory_mib` |
| "MP2 densities: nonfinite …": single amplitudes of both spins (ROHF), then double amplitudes in the order of the schedule, each with its orbitals; $D^{(0)}$, then $\Theta$ of alpha, then both of beta | `numerical_failure`, null |
| The same for the measured values: traces of $D^{(0)}$ and $\Theta$ of each spin, then $\sum D^{(0)}f$, the defect of `MPG-EQ-005`, the element of $\Theta$ between species | `numerical_failure`, null |

Texts name the spin, for RHF `closed-shell`.

No warning is new. The [warnings for ROHF](mp2.md#rohf-contract) stay with the energy.

<a id="choices-a"></a>
**Choices without a literature source:** names and members of the types, storage of $t$, the schedule and its order of sums, the exemption from the range rule, the phases of the memory plan. They follow from the rules of M6 and M9 or from the equations and are to be tested as such.

<a id="response"></a>
## Response (part B, RHF and UHF)

Mathematics: [orbital response](../formulation/gradients/orbital-response.md). Added on 2026-12-26, reviewed by a second and corrected after a judgement by a third; implemented on 2026-12-27 ([results](../verification/mp2-gradients.md#part-b-results)). The same function serves ROHF; what differs there is stated with [part B2](#rohf-response).

<a id="response-interfaces"></a>
### Interfaces of `response_gradient`

Header [`mahoqc/response_gradient/response_gradient.hpp`](../../modules/response_gradient/include/mahoqc/response_gradient/response_gradient.hpp), every enabled real type: `relaxed_densities(orbitals, densities, problem, reduction, adaptation, options)` takes the views below and returns `RelaxedDensities<Real>`.

The module depends on `core`, `linalg`, `scf` and `symmetry`, and on none of `scf_gradient`, `posthf`, `cc`, `ci`, `rdm`, `optimization`, `frequencies`. It takes **borrowed views**, which the caller fills from [`SpinReference`](#spin-reference) and [`Mp2Densities`](#densities); their owners stay alive during the call.

| View | Content |
| --- | --- |
| `ResponseOrbitals<Real>` | The method, `rhf`, `uhf` or `rohf`, given explicitly; one set of orbitals or two must fit to it. Per spin $C^{\sigma}$, $\epsilon^{\sigma}$, $f^{\sigma}$ and, over AOs, the saved $P^{\sigma}$ and $F^{\sigma}$ of the [common reference](#spin-reference); column numbers of the frozen and the active orbitals; number of occupied orbitals; labels. The gap gate that the reference applied, and the limit $\tau_{\mathrm S}$ of the orbital gradient that it applied. Places for the common orbitals, their class counts and the rotation $U^{\sigma}$ are filled for [ROHF](#rohf-response) and empty otherwise |
| `CorrelationDensities<Real>` | $D^{(0)}$ in $C^{\sigma}$, $\Theta$ with an AO row, and whether they are summed over the spins (RHF, one set) or given for each spin (UHF, ROHF). A set of the other form is `internal_error` |
| `scf::ScfProblem<Real>` | AO integrals of the SCF, for the Fock builds |
| `scf::Orthogonalization<Real>`, group data | Retained frame and dropped modes, adaptation; made **once** for a point and handed on, so that the dropped modes, species and metric limit are the same everywhere. Here the number of dropped modes and the spectrum are used. The adaptation is null without symmetry; with it the labels of each spin must [fit to its species, the spaces and the core](#response-views) |
| `ResponseOptions<Real>` | Threshold, iteration limit, compensated sums or not in the Fock builds: as in the SCF of the run, that is compensated with symmetry. `default_response_options` gives the default threshold, 200 steps and plain sums |

| `RelaxedDensities<Real>` | Content |
| --- | --- |
| `spin_summed`, `relaxed` | $D$ for each set, in $C^{\sigma}$; one set with the sum over the spins for RHF |
| `relaxed_ao`, `energy_weighted` | $D^{\sigma}$ over AOs; $\Omega$, [`RSP-EQ-007`](../formulation/gradients/orbital-response.md#rsp-eq-007), [`RSP-EQ-010`](../formulation/gradients/orbital-response.md#rsp-eq-010). For [part C](#contraction) its correlation part $\Omega_{\mathrm c}$ is returned as a member of its own, `energy_weighted_correlation`, formed directly and not as a difference |
| `truncation` | $\mathcal M$ of [`RSP-EQ-008`](../formulation/gradients/orbital-response.md#rsp-eq-008), only if a mode was dropped; $\mathcal M_{\mathrm c}$ apart as well, `truncation_correlation` |
| `energy_correction` | $2\sum zf$, [`RSP-EQ-011`](../formulation/gradients/orbital-response.md#rsp-eq-011) |
| `response` | Iterations, residual checks, recomputed residual $s_z$, largest multiplier, the two observations; the threshold $\tau_{\mathrm R}$ and the resolution that were applied |
| `measured` | $r_{\mathrm F}$; largest $f^{\sigma}-\epsilon^{\sigma}$ inside the spaces; largest element of $\mathcal X-\mathcal X^{T}$ and of its difference from [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111); largest elements between inequivalent species of $D$ and $\Omega$, absent without symmetry |
| `warnings` | The [fixed texts](#response-outcomes) of the observations, negative curvature first |

*Why $F^{\sigma}$ over AOs.* [`RSP-EQ-002`](../formulation/gradients/orbital-response.md#rsp-eq-002) and [`RSP-EQ-008`](../formulation/gradients/orbital-response.md#rsp-eq-008) need $F^{\sigma}C^{\sigma}$ with its part outside the retained space. Two matrices $F^{\sigma}$ that differ only in the coupling of retained and dropped modes have the same $f^{\sigma}$ but can give different $\mathcal M$.
The matrix is the one that the checks of the reference have built already from the densities that the SCF saved. These were formed before the last rotation inside the classes and may differ from $C_{\mathrm{occ}}C_{\mathrm{occ}}^{T}$ by rounding. No further Fock build is needed.

<a id="response-views"></a>
**What a borrowed view must fulfil.** The module tests what a mistake of the caller would turn into a wrong number without a sign, as far as this needs no new matrix product. The rest is the caller's: [`make_spin_reference`](#spin-reference) and [`mp2_densities`](#densities) guarantee it, a view made by hand need not.

| Property | |
| --- | --- |
| Shapes, method and form, electron counts of the problem equal to the occupied columns, the places of ROHF filled or empty as the method asks | Tested |
| `frozen` and `active`: ascending, disjoint, together all occupied columns. The frozen ones need not be the first columns, and their number may differ between the spins | Tested |
| Labels: none without an adaptation; with it whole copies of its species, none across the occupied and the virtual space, and **none across the core**: partners that follow each other among the occupied columns are all frozen or all active, the rule of the [energy](mp2.md#gates) | Tested, with the labels and before every gap |
| $D^{(0)}$ exactly symmetric; its zeros and those of $\Theta$ by [RSP-AS-004](../derivations/gradients/orbital-response.md#rsp-as-004). Since M11, part D, elements between the spaces are allowed for RHF and UHF too and select the [general equations](cc-gradients.md#response) | Tested |
| Every number that is read is finite; both gaps | Tested |
| $S$, $P^{\sigma}$, $F^{\sigma}$ symmetric, the integrals with their eightfold symmetry, up to rounding | **Assumed** |
| $f^{\sigma}$ symmetric up to the rounding of $C^{T}FC$, whose blocks are taken as computed | **Assumed.** Exact symmetry cannot be demanded. Where the equations mean one element, the one with the virtual row, $f_{ai}$, is read: in $r_{\mathrm F}$ and in the energy correction. The commutator of [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111) reads both, so that a larger difference appears in its reported defect |
| $C^{T}SC=1$; $\epsilon$, $f$, $F$, $P$, integrals and the reduction belong to one determinant; labels name the true species; levels of partners are equal; for ROHF $C^{\sigma}=CU^{\sigma}$ with an orthogonal $U^{\sigma}$ | **Assumed.** The reported values show some violations: the difference of $f$ and $\epsilon$, the defect of [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111) or [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118), the elements between species. None of them has a limit |

A later evaluation at another geometry is given problem, basis, SCF result, **adaptation and catalogue** by reference. The adaptation is a local object of the evaluator that must not move, so the call must finish before it ends.

### Steps

1. Frozen–active multipliers, [`RSP-EQ-003`](../formulation/gradients/orbital-response.md#rsp-eq-003). $\epsilon_i-\epsilon_m$ is at least the gap at the cut, which the reference has already tested; the test is repeated with the same gate on $\epsilon_i-\epsilon_m$ itself, not on the divisor, which is twice as large.
2. $G[D']$ by one Fock build, then $\mathbf y$. All occupied orbitals, frozen ones included.
3. Solution by the [symmetric solver](linear-algebra.md#symmetric-solver) from zero. RHF: one spin-summed vector and [`RSP-EQ-006`](../formulation/gradients/orbital-response.md#rsp-eq-006); UHF: one vector with alpha first, then beta, $i$ outer, $a$ fastest.
4. $D$, $G[D]$ by one more build, $\mathcal X$ with its AO row, $\Omega$, $\mathcal M$, the correction.

**Fock build.** `scf::two_electron_part` is the two-electron part alone, for any symmetric pair of densities. $h+G-h$ from `spin_fock` would lose digits for small densities, as the vectors of the iteration are. It uses the same private contraction, with the choice of compensated sums as an argument; `spin_fock` is unchanged, bit for bit. It tests shapes only and returns what is not finite, so that this ends in the outcome `invalid_arithmetic` of the solver and not in an error of `scf`; the integrals are tested once, by the response.

**Symmetry.** No blocking (owner decision). Matrices over AOs have no species. For the measurement they are taken to the orbitals: $C^{T}SD^{\mathrm{AO}}SC$ and $C^{T}S\Omega SC$, both being of the form $C(\cdots)C^{T}$; $C^{T}\Omega C$ would be wrong. The products with $S$ are the accurate ones of the [metric step](linear-algebra.md#metric-orthonormality).

<a id="response-solver"></a>
### Solver settings

- *Preconditioner.* $M$ is diagonal: $\max(|\epsilon_a-\epsilon_i|,m_0)$ with $m_0=0.1$ hartree ([owner decision](#response-settings)). It changes the number of steps and which solution is returned for a singular matrix, not the accuracy that is asked for.
- *Threshold.* `mp2_response`, default $8e^{3/4}$ hartree like the orbital gradient ([owner decision](#response-settings)). $\tau_{\mathrm R}$ is the **smaller** of the requested value and the default, $\tau_{\mathrm S}$ likewise for the orbital gradient. A looser input does not loosen a test: the run passes if the iteration went below $\tau_{\mathrm R}$ anyway, and ends in an error if not.
- *Iteration limit.* 200 ([owner decision](#response-settings)), an option of the library here and an input key in part D.
- *Remainder.* The last product of a solved run is that of the recomputed residual. The module keeps it and forms $\mathbf y-\mathbf A\mathbf z$ from it for the check of [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111), so that the number of Fock builds is that of the steps, the residual checks and two more, or one more if there are no unknowns.
- *Resolution of the observations.* $\tau_{\mathrm S}/m_0$ ([owner decision](#response-settings)). This is a **policy** and not the accuracy of $\mathbf A$. At fixed $M$ an error $E$ of $\mathbf A$ moves an eigenvalue of the preconditioned matrix by at most $\lVert E\rVert_2/m_0$; that $\lVert E\rVert_2\le\tau_{\mathrm S}$ does not follow, since $\tau_{\mathrm S}$ limits the largest element of a commutator in another frame, and $M$ changes with the orbitals.
  The resolution can keep a small negative Ritz value, caused by rounding at the zero of an axial symmetry, from being reported as negative curvature. A genuine small negative curvature may be reported as `near_singular`, if it is seen and sufficiently resolved by the test of the Ritz residual. Neither observation is guaranteed.

<a id="response-outcomes"></a>
### Outcomes, errors and warnings

| Outcome of the solver | Result of the run |
| --- | --- |
| `solved` | Goes on. $s_z\le\tau_{\mathrm R}$ |
| `not_converged` | Error `not_converged`, null, with iterations, $s_z$ and $\tau_{\mathrm R}$ |
| `no_progress` | `numerical_failure`, null: "the response solver did not reach the threshold", with $s_z$, $\tau_{\mathrm R}$, $\max\lvert z\rvert$ |
| `invalid_arithmetic` | `numerical_failure`, null: "invalid arithmetic in the response solver". The cause may be a number that is not finite, a preconditioner that is not positive, or an eigensolver that failed |

| Observation, with `solved` only | Reaction |
| --- | --- |
| `negative_curvature` | Warning (owner decision): "Negative curvature was observed in the response equation: the Hartree-Fock solution appears not to be a minimum." The run goes on |
| `near_singular` | Warning: "The response appears nearly singular. Relaxed density matrices and natural occupations may be nonunique or inaccurate. A small residual does not establish the accuracy of the forces." The run goes on |
| Neither | No warning, and **no** statement. The programs of part D say `"stability": "not_tested"` in every case |

Both can be set. The texts are fixed and contain no numbers, so that repeated ones can be merged along a path. Whether the relaxed density is unique is not reported, because the program cannot know it; unrelaxed densities do not contain $\mathbf z$ and get no warning.

Order of errors in this part: (1) shapes or a wrong form, `internal_error`: also labels that do not fit, options and limits that are finite and out of range, and a $D^{(0)}$ or $\Theta$ outside [RSP-AS-004](../derivations/gradients/orbital-response.md#rsp-as-004), that is a $D^{(0)}$ that is not exactly symmetric, elements between the spaces (until M11, whose [general form](cc-gradients.md#response) allows them), or rows and columns of a frozen orbital that are not zero; (2) data that are not finite, options and gates included, `numerical_failure`; an element of a wrong form, an option or a gate that is not finite belongs here, an infinity of either sign included; (3) gap between retained and dropped modes below the [gate of M5](gradients.md#gradient), `numerical_failure`; (4) $\epsilon_i-\epsilon_m$ not above the gate of the reference, `internal_error`, since the reference has tested it; (5) a difference of levels that the equation divides by, or twice a difference between a frozen and an active one, not finite, `numerical_failure`, then a multiplier $D_{mi}$ below the smallest positive number of a type without subnormal numbers, `numerical_failure` ([range](#response-range)): "a multiplier between frozen and active orbitals is below the range of the scalar type"; (6) the solver, table above; (7) any returned quantity not finite, `numerical_failure`: $D$ in orbitals and over AOs, $\mathcal X$, $\Omega$, $\mathcal M$, the energy correction and the measured values. A sum of products can overflow although all factors are finite. No partial result. Empty sets of rotations give no unknowns, zero iterations and no error.

<a id="response-range"></a>
**Range of the scalar type.** *Overflow is refused, never repaired.* A sum or product beyond the range is an infinity or a NaN and stays one in every sum and in every product with a number that is not zero. With an exact zero it gives a NaN, or zero if a BLAS routine leaves the term out, and zero is the true value then. Such a value on the way to a result therefore reaches a number that is tested: the solver ends with `invalid_arithmetic`, or a returned quantity is refused. A sum that no result uses, as those for the energy inside the contraction, is not looked at.
It becomes a finite and wrong number only where something is **divided by it**, and it can be lost in a comparison or a maximum. These are all such places:

| Place | Rule |
| --- | --- |
| $2(\epsilon_i-\epsilon_m)$, divisor of $D_{mi}$ | Refused if it is not finite, also if only the doubling leaves the range and the quotient would not: step (5) |
| $\epsilon_a-\epsilon_i$, in the divisor of the preconditioner and as a factor of $\mathbf A$; RHF and UHF | Refused if it is not finite, also with $\mathbf y=0$: step (5) |
| $\check f^{\sigma}$, $g_{rp}$ and the half difference in $\hat f$; ROHF, if there are unknowns | Refused if an element is not finite, also with $\mathbf y=0$: step (5). An exact zero of $\hat f$ takes the place of an element, and an element that is nowhere multiplied by a number other than zero would not be seen |
| $h$ of a kind of pairs, $e_j-e_k$ in the divisor of the [preconditioner](#rohf-preconditioner) of ROHF | Refused if one is not finite, also with $\mathbf y=0$: step (5). An eigenvalue of $h$ beyond the range is refused by `symmetric_eigen`, with its own text. A kind without pairs has no $h$. The levels of a spin whose differences divide nothing are not looked at |
| Gap between retained and dropped modes; its gate | Only compared. The difference of two finite numbers can be an infinity, which is on the right side of a finite gate. The gate is below $\max(1,s_{\max})$ and finite |
| $\tau_{\mathrm S}/m_0$ | Refused if it is not finite |
| $\tau_{\mathrm R}$, the smaller one of two numbers | Both were tested in step (2) |
| Largest elements that are reported | A value that is not finite stays the largest one and is refused |
| Divisions inside the solver | [Its own rules](linear-algebra.md#symmetric-solver) |

Halves and quarters of sums ($\Theta_{ia}-\Theta_{ai}$, $W+W^{T}$, the mean of two triangles) and the double density of the closed shell are formed in the plain order. They can overflow where the exact result would not, and are then refused as every overflow. No order is changed and nothing is scaled for such inputs, so that ordinary results keep their bits.

*Underflow.* A nonzero product or quotient that is lost counts as zero, the [rule of the energy](mp2.md#lost-products), **except $D_{mi}$** with MPFR. What a loss can cost depends on the type. Let $L$ be the largest finite and $t$ the smallest positive normal number.
The binary types have subnormal numbers: a result below $t$ is wrong by at most half of the smallest one, $et/2$, and $etL\approx4e$. A level at the end of the range makes of this a few $e$ hartree. MPFR has none: a result below $t$ becomes zero or is rounded **up** to $t$, and $tL\approx\tfrac12$. There the same step turns the loss into an error as large as $\Theta$ itself.

| Quotient | With MPFR |
| --- | --- |
| $D_{mi}=\Theta_{mi}/2(\epsilon_i-\epsilon_m)$; for ROHF the numerator with the singles takes the place of $\Theta_{mi}$ here | In $\mathcal X$ it meets levels of the size of its divisor or larger, and no residual contains it. Refused if $\Theta_{mi}\ne0$ and $\lvert\Theta_{mi}\rvert<t\cdot2(\epsilon_i-\epsilon_m)$: step (5). $t$ is a power of two, so that this is exact: for a divisor from one on the product has no rounding, and for a smaller one it is at most $t$ and no quotient is below $t$. It is refused whether or not the loss would matter. The limit is $2^{-1073741824}$ times the divisor, so that no molecule comes near it. The binary types refuse nothing here, and the division itself is unchanged |
| Preconditioner, $v/\max(\lvert\epsilon_a-\epsilon_i\rvert,m_0)$, for ROHF with $\lvert e_j-e_k\rvert$ | Concerned, but not silently. The quotient is only a direction of the search; $\mathbf z$ is judged by the residual recomputed from the numbers that are returned. If an element of $\mathbf z$ itself is too small for the type, the run ends with `no_progress`, or the loss is at most $\tau_{\mathrm R}$ and stands in $s_z$ as every error of $\mathbf z$ does |
| $\tau_{\mathrm S}/m_0$ | Not concerned: division by 0.1 makes the number larger |
| Halves and quarters | At most $t$ is lost, in $\mathbf y$, $\Omega$ or a matrix over AOs. No level multiplies them afterwards |

*Limit of the convention.* For all other products it is a bound for one operation only: with MPFR each loses at most $t$. It is no bound for the result if a later factor is of the size $1/t$, and nothing tests that. Such factors could come from $C$, $S$, $F$ or the integrals, for instance with functions that are scaled by $2^{\pm10^{8}}$ or more. A calculation has to contain numbers near both ends of the exponent range, which only a view made by hand can have; for such a view the module promises nothing about lost products. In the binary types half of the smallest subnormal number takes the place of $t$.

**What a run may claim.** The residual of the equation, recomputed. Not: an error of $\mathbf z$ or of the forces, uniqueness, regularity of $\mathbf A$, a minimum of the SCF energy, or that the branch has a derivative. The derivative at a saddle point is a correct derivative of that branch if $\mathbf A$ is regular and the residuals are small.

<a id="gradient-noise"></a>
### Scale of the noise

Later parts need a scale for the error of the derivative. Its form, with constants that are calibrated in part C, when derivatives exist: $\varepsilon_g=c_{\mathrm S}\tau_{\mathrm S}+c_{\mathrm R}\tau_{\mathrm R}$ in hartree/bohr, $c_{\mathrm S}=2/\mathrm{bohr}$ and $c_{\mathrm R}=5/\mathrm{bohr}$ (owner decision, 2026-12-28; both were 1 before the calibration). Measured on 2026-12-28 in binary64 are 0.68 and 4.2 as the largest ratios over the molecules of the plan, and 1.7 for the first with a higher state of NH2 besides ([calibration](../verification/mp2-gradients.md#part-c-calibration)); the constants are these values rounded up. Along the paths of [part E](../verification/mp2-gradients.md#part-e-step-3-calibrations) 2.73 and 6.2 were found on 2026-12-29; the constants [stay](../verification/mp2-gradients.md#part-e-step-3-constants) (owner decision, 2026-12-30), since the gates allow $2\varepsilon_g$. It is a scale for gates, **not a bound**: a residual vector $\boldsymbol\sigma$ of the response equation changes the derivative along $x$ by $-2\,\mathbf g_x^{T}\mathbf A^{-1}\boldsymbol\sigma$, and the SCF residual enters with further inverses.
The constants come from ordinary molecules. Nearly singular cases are reported apart and are not fitted, since a constant that covers them would make the gates of the optimizer and of the Hessian useless.

### Memory and cost

The response phase holds $t$ if it is kept, and matrices. Matrices and the vectors of the solver are not counted, as in M6. One step costs one Fock build of order $K^4$ from the resident tensor and matrix products.

<a id="response-settings"></a>
**Owner decisions of 2026-12-27**, on the [calibration](../verification/mp2-gradients.md#part-b-calibration). They concern these points only; the formulation was accepted on 2026-12-30.

1. $m_0=0.1$ hartree, the default threshold $8e^{3/4}$ hartree, the resolution $\tau_{\mathrm S}/m_0$ and a limit of **200** steps in place of 100 are final. TiO needs 81 steps with 512 bits.
2. H4 with one nearly dependent basis does not reach the default threshold in binary32. This stays an error; the threshold is not loosened for it.
3. M10 has no test of stability. [Part D](#mp2-gradient-stability) says beside the result that a missing warning does not mean a stable solution.

The supported range of molecules and what no run covers are stated with the calibration. $m_0$ matters only with gaps below it, as with diffuse functions, where values above 0.1 hartree cost steps.
A missing `near_singular` is no sign of accuracy: in the [stress case](../verification/mp2-gradients.md#part-b-stress) $\mathbf z$ loses digits through the SCF residual long before an eigenvalue reaches the resolution. Part D shows the largest multiplier and both residuals beside the flags.

<a id="choices-b"></a>
**Choices without a literature source:** the module boundary and the views, $m_0$, the resolution, thresholds, texts and their order, the convention for $\Omega$ at a residual. The last one is chosen for two exact properties stated in the [formulation](../formulation/gradients/orbital-response.md#rsp-eq-007).

<a id="rohf-response"></a>
## Response of ROHF (part B2)

Mathematics: [response of an ROHF determinant](../formulation/gradients/rohf-response.md). Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; implemented on 2026-12-28 ([results](../verification/mp2-gradients.md#part-b2-results)). Everything of [part B](#response) holds that is not replaced here: modules, solver, thresholds, outcomes, warnings and their texts, memory. No program calls this part before part D.

**Interface.** The same function and views. For `rohf` the places that part B leaves empty are filled:

| Member of `ResponseOrbitals` | Content for ROHF |
| --- | --- |
| Common orbitals, class counts, labels | $C$ of the SCF, $n_{\mathrm c},n_{\mathrm o},n_{\mathrm v}$, species of its columns. $n_{\mathrm o}=0$ is allowed and is **not** handed to RHF |
| Per spin | $U^{\sigma}$, $C^{\sigma}$, $\epsilon^{\sigma}$, $f^{\sigma}$, $P^{\sigma}$, $F^{\sigma}$ over AOs, frozen and active columns of $C^{\sigma}$, as in the [common reference](#spin-reference) |

Tested besides the [properties of part B](#response-views): the class counts against the electron counts and the number of orbitals; whole copies of a species inside each of the three classes, which the labels of the spins do not show; exact zeros of $U^{\sigma}$ between the occupied and the virtual space, since only the blocks inside the spaces are used and an element between them would be dropped without a sign; every number of $C$ and $U^{\sigma}$ finite.

The densities are given for each spin. The occupied–virtual block of $D^{(0)}$ brings the singles, so that no amplitude is handed over. The result has the members of `RelaxedDensities`, $D^{\sigma}$ in $C^{\sigma}$. $\Omega$ and $\mathcal M$ are sums over the spins, as before. `ResponseValues` has one more member, `spin_asymmetry`, filled for ROHF only. $\mathbf z$ is not returned: $D_{ai}$ holds it together with the singles.

**Steps.**

1. $D^{\sigma}_{mi}$, [`RSP-EQ-013`](../formulation/gradients/rohf-response.md#rsp-eq-013), for each spin with its own core and the gap gate of part B.
2. $G[D']$ by one Fock build, $y^{\sigma}$, then $\mathbf y$ in the common orbitals, [`RSP-EQ-014`](../formulation/gradients/rohf-response.md#rsp-eq-014).
3. $\check f^{\sigma}=C^{T}F^{\sigma}C$ directly from the AO matrices, not from $U^{\sigma}f^{\sigma}U^{\sigma T}$; from it the conditions $\mathbf g$ and $\hat f^{\sigma}$. The zeros of $\hat f$ are exact, and its closed–virtual blocks are one number with two signs.
4. Solution from zero by the [symmetric solver](linear-algebra.md#symmetric-solver). One vector: the pairs vc, then vo, then oc; in each the lower class is the outer index and the upper class the fastest.
5. $D^{\sigma}$, [`RSP-EQ-018`](../formulation/gradients/rohf-response.md#rsp-eq-018); $G[D]$ by one more build; $\mathcal X^{\sigma}$ with its AO row, $\Omega$, $\mathcal M$; the correction $2\sum zg$.

**Product**, [`RSP-EQ-016`](../formulation/gradients/rohf-response.md#rsp-eq-016): $Z^{\alpha}$ and $Z^{\beta}$ are formed in the common orbitals and carried to AOs with $C$; one build of the two-electron part gives both $G^{\sigma}$; back with $C$; the two commutators with $\hat f^{\sigma}$ are matrix products. Semicanonical orbitals do not occur, and no list of orbital integrals is made. The cost is that of a UHF step.

<a id="rohf-preconditioner"></a>
**Preconditioner.** Differences of levels exist here for each **kind of pair** apart. Its operator is the one that acts in the commutator:

| Pairs | Operator $h$ |
| --- | --- |
| vc | $\hat f^{\alpha}+\hat f^{\beta}$ |
| vo | $\hat f^{\alpha}$ |
| oc | $\hat f^{\beta}$ |

$h$ is diagonalized once inside the upper and once inside the lower class of the pair, with levels $e_j,e_k$ and vectors $V_{\mathrm u},V_{\mathrm l}$. For the block $R$ of a remainder $M^{-1}$ returns $V_{\mathrm u}\,[(V_{\mathrm u}^{T}RV_{\mathrm l})_{jk}/\max(|e_j-e_k|,m_0)]\,V_{\mathrm l}^{T}$.
A class that belongs to two kinds has two sets of vectors, because the two operators need not commute. $M$ is symmetric, positive and fixed during a solution. $m_0$ is that of part B until the calibration.
The differences $e_j-e_k$ are positive under [RSP-AS-005](../derivations/gradients/rohf-response.md#rsp-as-005), which the reference has tested: a class lies inside the occupied or the virtual space of each spin in $h$, the levels of a block of a symmetric matrix lie between the extreme levels of the whole, and $\hat f$ differs from $\check f$ in no block inside a class. For vo they are at least the gap of alpha, for oc that of beta, for vc the sum of both. They can be small, and the floor limits the inverse. The magnitude keeps $M$ positive for levels in the wrong order too, which only a test hands to this routine.

**Scale.** The equation is the sum over the spins of a rotation. For a closed shell given as ROHF the matrix is twice that of RHF in the same orbitals. The right-hand side is the same and the solution half at a stationary determinant; at a residual both differ from this in first order. $\tau_{\mathrm R}$, $\tau_{\mathrm S}$ and the resolution keep their values; the residual is measured in this equation.

**Measured values.** $r_{\mathrm F}=\max|g_{rp}|$, not the largest $f_{ia}$; the largest element of $\sum_{\sigma}(\check{\mathcal X}^{\sigma}-\check{\mathcal X}^{\sigma T})$ and of its difference from [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118), there with the part of $f-\epsilon$ inside the spaces; for each spin the largest antisymmetric element of $\Theta+2fD'$ inside the occupied and inside the virtual space, a number for each spin.
Elements between inequivalent species as in part B, with the labels of the common orbitals and $C^{T}SD^{\mathrm{AO}}SC$.

**Errors**, in the places of the order of part B: (1) a negative number of beta electrons, more of them than alpha electrons or more alpha electrons than orbitals, tested before a difference of two counts is formed; class counts that do not fit to the occupied numbers of the spins or to $C$, a missing $U^{\sigma}$, or densities summed over the spins: `internal_error`; (4) the gate of each spin, alpha first; (5) the double gaps of both cores, then $\check f$, $\mathbf g$ and $\hat f$, then $h$ and $e_j-e_k$ of the three kinds of pairs, whose text is that of the gap between occupied and virtual levels, then a multiplier $D_{mi}$ that MPFR loses ([range](#response-range)). No new text for a user: the reference has refused such a Fock matrix before. Empty classes and empty sets of rotations are legal; without unknowns $\mathbf z$ is empty.

The warning on negative curvature is more likely than for UHF: symmetric ROHF solutions of some radicals are known to be saddle points ([numbers](../notes/mp2/m10-mp2-gradients-notes.md#gradient-drafting)). The derivative is then that of this branch. Whether an SCF at a displaced geometry stays on the branch is a matter of part E.

<a id="choices-b2"></a>
**Choices without a literature source:** the projection [`RSP-EQ-015`](../formulation/gradients/rohf-response.md#rsp-eq-015), the preconditioner, the order of the unknowns, that a closed shell keeps these equations. The steps above do not fix the order of all matrix products; the budgets of the tests use the [order of the plan](../verification/mp2-gradients.md#scales-b2). *Made with the code:* of two elements of $f$ or $\check f$ that mean one number, the one with the row of the later class is read, as in part B: in $\mathbf g$, in $\hat f$ and in the sum over $a$ of $D_{mi}$. The scheme "response in the common orbitals, integrals over AOs" follows from the equations and the Fock build of part B. [Lauderdale et al.](../references/bibliography.md#lauderdale-1992), p. 6611, and [Watts et al.](../references/bibliography.md#watts-1993), p. 8725, describe procedures that change between both sets of orbitals in each step; they were read and are not used.

<a id="contraction"></a>
## Contraction and gradient (part C)

Mathematics: [gradient over basis functions](../formulation/gradients/correlated-gradients.md). Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third. Its [verifier](../verification/mp2-gradients.md#oracle-c) with reference values and, written after it, the code for RHF, UHF and ROHF exist since 2026-12-28 ([results of step 1](../verification/mp2-gradients.md#part-c-results)). The [complete energy differences and the calibrations](../verification/mp2-gradients.md#part-c-step-2) followed the same day. The [black-box comparison](../verification/mp2-gradients.md#part-d-step-3) is met since 2026-12-29, and the owner [accepted the gradients](../verification/mp2-gradients.md#part-d-acceptance) the same day. No program calls it before part D.

<a id="contraction-interfaces"></a>
### Who does what

| Module | Task |
| --- | --- |
| `scf_gradient` | One loop over derivative integrals for the reference and, if weights are given, for the correlation. It knows no amplitude, response or method of correlation |
| `response_gradient` | $D^{\sigma}$, $\Omega_{\mathrm c}$, $\mathcal M_{\mathrm c}$ over AOs from the equations of parts B and B2. `RelaxedDensities` holds the two correlation parts as members of their own, formed before the reference part is added and not as differences |
| `posthf` | $\Gamma^{\mathrm{ns}}$ for one pair of shells from the kept amplitudes |
| `apps/common` | [One function](#mp2-gradient-run) that runs energy, densities, response and contraction for a converged determinant, adapts the types and holds the memory plan. The same function serves the first and every later geometry in part E |

`posthf` knows no basis set: [`PairDensity`](../../modules/posthf/include/mahoqc/posthf/pair_density.hpp) is given the first function and the size of each shell as plain numbers, which must cover all functions without a gap. `scf_gradient` does not know `posthf`; it defines the interface of the stream, `PairStream`, and `apps/common` connects the two. The header is [`correlated_gradient.hpp`](../../modules/scf_gradient/include/mahoqc/scf_gradient/correlated_gradient.hpp).

| `scf_gradient::CorrelationWeights<Real>`, borrowed | Content |
| --- | --- |
| `density_alpha`, `density_beta` | $D^{\alpha}$, $D^{\beta}$ over AOs, exactly symmetric. RHF hands over one matrix, half of the sum, twice, as M5 does with $P$ |
| `energy_weighted` | $\Omega_{\mathrm c}$, exactly symmetric |
| `truncation` | $\mathcal M_{\mathrm c}$, required if a mode is dropped and refused otherwise |
| `reduction` | The `scf::Orthogonalization<Real>` that the response used, made once for this point with the cutoff of the SCF. **The same object**, not a second reduction. The cutoff of the `GradientProblem` is not read |
| `response_residual` | $s_z$ of the response, recomputed there, in hartree; finite and not negative, zero without unknowns. It enters the gate of the torque only |
| `pairs` | The stream, or none if no amplitude exists: `begin(M)`, then `fill(N, block)` for $\mathrm N=0,\dots,\mathrm M$. `block` has the functions of $\mathrm M$, of $\mathrm N$ and twice all functions of the shells up to $\mathrm M$, first index fastest. It carries the sizes of the shells that it was made for, which are compared with those of the basis |

`correlated_gradient(GradientProblem const&, CorrelationWeights const&)` returns `CorrelatedGradient<Real>`:

| Member | Content |
| --- | --- |
| `reference` | The `Gradient` of M5 with its five terms, its own diagnostics and its own warnings |
| `one_electron`, `two_electron_separable`, `two_electron_nonseparable`, `overlap`, `truncation` | Correlation parts of [`RSP-EQ-026`](../formulation/gradients/correlated-gradients.md#rsp-eq-026), $3\times N_{\mathrm{nuc}}$ |
| `total` | Sum of the ten terms, those of M5 in their order first, then the five above in this order |
| `diagnostics`, `warnings` | Those of `total`, with the members of M5. Nothing is added to or taken from those of `reference` |

**The Hartree–Fock limit.** `hf_gradient` keeps its interface. Both functions run the same loop; its reference part does the same operations in the same order as today, with accumulators of its own: the same grouping of every expression, the same averages, the same order of loops and diagnostics. The correlation parts have other accumulators, so that they cannot change a bit of the reference. The loop takes the overlap reduction as an argument. `hf_gradient` makes it as today; `correlated_gradient` passes the one that it is given on, after the tests of M5 on rank and gap. Both make the same one from the same matrix and cutoff. Therefore

- every output of the M5 programs stays bit-identical, and `reference` of a correlated run is bit for bit the result of `hf_gradient` for the same SCF, diagnostics and warnings included. An error that `hf_gradient` would report is reported here too;
- weights that are zero, with or without a stream, give correlation parts that are exactly zero and `total` equal to `reference.total` as numbers.

The matrices $F^{\sigma}$ of the reference part are those that M5 builds, always with compensated sums. $\mathcal X_{\mathrm c}$ uses the matrices of the [common reference](#spin-reference). Both are the same matrix up to rounding.

<a id="contraction-schedule"></a>
### Schedule

1. Retained count and gap gate of M5 on the overlap reduction that was handed over, before any derivative integral. No second reduction is made.
2. Nuclear term. One-electron and overlap terms over pairs of shells, both parts with one evaluation of the integrals. The matrices $S^{(A\iota)}$ are assembled if a mode is dropped.
3. For each first shell $\mathrm M$ in the order of M5: `begin(M)` forms $B^{\tau}_{\mu\nu,jb}$ of [`RSP-EQ-024`](../formulation/gradients/correlated-gradients.md#rsp-eq-024) for $\mu\in\mathrm M$ and all $\nu$ of the shells up to $\mathrm M$. The pairs $\sigma\tau$ and for each the two assignments of $\mu,\nu$ follow **one after the other**: each has its array with one transformed index in the same scratch and is added into $B$ before the next begins. For each $\mathrm N\le\mathrm M$: `fill` forms $\Gamma^{\mathrm{ns}}$ for all $\lambda,\kappa$ of the shells up to $\mathrm M$; then the canonical quartets $(\mathrm{MNKL})$ in the order of M5, each block of derivative integrals evaluated once and contracted with the reference weight, $\Gamma^{\mathrm{sep}}_{\mathrm c}$ and $\Gamma^{\mathrm{ns}}$.
4. Terms of dropped modes: $\mathbf u_{j'}^{T}\mathcal M_{\mathrm c}\mathbf u_j/(s_j-s_{j'})$ against $\mathbf u_{j'}^{T}S^{(A\iota)}\mathbf u_j$. The reference part has the factor 2 outside as in M5, the correlation part has none.
5. Sums, finiteness, diagnostics.

| Step of the stream | Products, for each $\sigma\tau$ |
| --- | --- |
| $\sum_iC_{\mu i}t_{ij}^{ab}$, $\sum_aC_{\mu a}t_{ij}^{ab}$, all $\mu$ | $2KO_{\sigma}V_{\sigma}O_{\tau}V_{\tau}$ |
| Second index $\nu$, both assignments | at most $K^2(O_{\sigma}+V_{\sigma})O_{\tau}V_{\tau}$ |
| $\lambda,\kappa$ for each pair $\mu\nu$ | at most $K^2(KO_{\tau}V_{\tau}+K^2V_{\tau})$, once for each $\tau$ |

*As implemented.* $B$ has the pair $(j,b)$ as its fastest index and the functions $\mu$, $\nu$ behind it, so that the step to $\lambda,\kappa$ takes each $(j,b)$ block as a matrix. The array with one transformed index has the index that is left in front, then $(j,b)$, then $\mu$; the second index is one product for the whole array. $t$ is read as one matrix over $(i,a)$ for each $(j,b)$, for all three forms alike: this matrix holds $\tilde t$ for a closed shell, the exchanged pair for $\beta\alpha$, and the active holes alone of a padded block. The amplitudes give the same bits, padded or not.
<a id="exchanged-pairs"></a>*Exchange of the two pairs* (corrected on 2026-12-29 with part D, step 2). [`RSP-EQ-025`](../formulation/gradients/correlated-gradients.md#rsp-eq-025) asks for all permutations of the integrals. The two exchanges inside a pair of functions are made exact by the form of the weight: both assignments of $\mu,\nu$, and the average in $\lambda,\kappa$. The exchange of the pairs, $(\mu\nu)\leftrightarrow(\lambda\kappa)$, rests on the amplitudes:

| Amplitudes | What [`RSP-EQ-022`](../formulation/gradients/correlated-gradients.md#rsp-eq-022) or [`RSP-EQ-023`](../formulation/gradients/correlated-gradients.md#rsp-eq-023) needs | As stored |
| --- | --- | --- |
| Closed shell | $t_{ij}^{ab}=t_{ji}^{ba}$, and with it $\tilde t_{ij}^{ab}=\tilde t_{ji}^{ba}$ | Up to rounding: the two come from different second holes $j$ |
| Equal spins, UHF and ROHF | The same. $t_{ij}^{ab}=-t_{ij}^{ba}$ is exact as stored, $t_{ij}^{ab}=-t_{ji}^{ab}$ follows from both | Up to rounding |
| Opposite spins | $t_{ij}^{ab}{}^{\alpha\beta}=t_{ji}^{ba}{}^{\beta\alpha}$; nothing inside one block, whose two pairs belong to different spaces | Exact: one stored number, read in both orders |
| Singles of ROHF | No part of $\Gamma^{\mathrm{ns}}$. They are in $D^{\sigma}$, which is exactly symmetric | – |

A full sum would cancel an antisymmetric part of $t$ exactly. The loop over canonical quartets takes one weight of each pair of images twice; what was to cancel is then added with the size of four orbital coefficients. In a nearly dependent basis this was the largest error of the whole gradient ([measurement](../verification/mp2-gradients.md#part-d-near-dependence)). The slice of $t$ over $(i,a)$ is therefore formed from $\tfrac12(t_{ij}^{ab}+t_{ji}^{ba})$ for a closed shell and for equal spins. The number is the same in either order, equal to $t$ where both are equal, and in the range wherever $t$ is. No equation changes, and neither do arrays, plan and number of products.
*Place.* The weight and not the amplitudes themselves: energy, $D^{(0)}$, $\Theta$ and order two sum over orbitals, where such a part cancels or stays as small as it is. Symmetric amplitudes everywhere gave the same nonseparable term and, over 20 cases in binary64, a total error between a quarter of and four times that with symmetric weights alone, without a trend; they would need all of $t$ at once in a schedule that holds one $j$ at a time.
The loop is written over a source of derivative blocks, as the [plan](../verification/mp2-gradients.md#oracle-c-review) asks: a private header gives it the kernels of `integrals` or, in a test, numbers.

All steps are of fifth order in the size of the molecule. The products are formed by `linalg::multiply`; the opposite-spin block is stored once, with $\alpha$ first, and is read with exchanged pairs for $\beta\alpha$. Frozen elements of a padded block are skipped. For a closed shell $\tilde t$ is formed slice by slice over $(i,a)$ and never as a whole. The step to $\lambda,\kappa$ works for one pair $\mu\nu$ at a time with matrices. The symmetric form in $\lambda,\kappa$ is made by averaging the two triangles of the finished matrix. Accumulators are in `Real`, not compensated, as in M5.
The separable weight is formed from matrices inside the loop, by [`RSP-EQ-021`](../formulation/gradients/correlated-gradients.md#rsp-eq-021). No weight is screened.

[Frisch et al.](../references/bibliography.md#frisch-1990), p. 277, list steps of a program with a stored and a direct variant on a page that was read for its equations. This schedule was not taken from them. It follows from the loop of M5, which visits a first shell on the outside, and from the kept amplitudes of part A.

<a id="contraction-memory"></a>
### Memory of the contraction phase

$s_{\mathrm M}$ is the size of a shell and $k_{\mathrm M}$ the number of functions in the shells up to $\mathrm M$. In elements, with $x_{\sigma}=O_{\sigma}V_{\sigma}$ and $T$ of the [densities phase](#memory):

$T+\max_{\mathrm M}\bigl[s_{\mathrm M}k_{\mathrm M}\sum_{\tau}x_{\tau}+\max\bigl(s_{\mathrm M}\max_{\sigma\tau}\max(V_{\sigma},O_{\sigma})\,x_{\tau},\ s_{\mathrm M}\max_{\mathrm N\le\mathrm M}s_{\mathrm N}\,k_{\mathrm M}^2\bigr)\bigr]$

- The first term in the brackets is $B$ for both spins, the second the array with one transformed index, which is released before the third, the buffer of a pair of shells. For a closed shell there is one $x$.
- *Active spins.* $x_{\sigma}$ is zero for a spin without active holes or without virtual orbitals, and the second term runs only over pairs $\sigma\tau$ with $x_{\sigma}x_{\tau}\ne0$ that have doubles. A block of zeros that is kept for part D counts in $T$ and makes no spin active.
- *No stream.* Without any double the brackets are **zero**, the buffer included, and the phase counts $T$ alone. This is not the case "no correlation": with ROHF the singles still give $D$, $\Omega_{\mathrm c}$ and $\mathcal M_{\mathrm c}$.
- Counted and not counted, the rules on limits, and the conversion are those of the [plan](#memory). Blocks of derivative integrals and matrices are not counted: in `begin` one slice of $t$ over $(i,a)$, in `fill` one matrix over $(\lambda,\kappa)$ and one over $(\lambda,b)$. A limit accepts or refuses and changes no number: there are no batches.
- The plan of all phases is made before the first allocation of the first one. The error names the phase with the largest minimum and this number of bytes.
- $t$ is released at the end of this phase unless part D needs it.

| Example, binary64, MiB, largest shell of 5 functions | $K=24$, $O=5$ | $K=60$, $O=8$ | $K=100$, $O=10$ |
| --- | ---: | ---: | ---: |
| Besides $t$, closed shell | 0.20 | 1.8 | 6.5 |
| Besides $t$, two spins of this size | 0.28 | 2.7 | 10.0 |
| Densities phase besides $t$, for comparison | 0.19 | 3.1 | 14.5 |

Values of the formula for $V=K-O$ and a last shell of 5 functions, not measurements.

<a id="contraction-errors"></a>
### Errors, warnings, diagnostics

| Condition, in this order after those of the response | Kind and location |
| --- | --- |
| Shapes, a stream without its shells, $\mathcal M_{\mathrm c}$ missing or superfluous, no reduction, two finite elements of $D^{\sigma}$ or $\Omega_{\mathrm c}$ that must be equal and are not, overlap eigenvalues that are not in ascending order, a shell whose nucleus the molecule does not have, a retained count that differs from the SCF, a negative or nonfinite `response_residual` or residual of the last SCF row | `internal_error` |
| An eigenvalue or eigenvector of the reduction, or the difference of the outer eigenvalues, not finite; gap between retained and dropped modes | `numerical_failure`, the latter as M5 |
| Range of a derivative integral | As M5, with its location |
| A term of the reference, then a term, a weight or the total not finite; then a component of the net force or torque of the total | `numerical_failure`, null: "The MP2 *name* term of the gradient is not finite", with the names one-electron, separable two-electron, nonseparable two-electron, overlap, retained-space complement, total in this order; "The MP2 net force or torque of the gradient is not finite" |
| After these for both, the covariance defect above its gate with symmetry on, the reference before the total | `numerical_failure`, as M5 |

The memory limit is tested before all of these, at the start. No partial result.

*Symmetry of the weights.* The loop reads one of the two elements for each pair of shells and counts it twice, so that an asymmetric matrix would give a wrong gradient without a sign of it. `response_gradient` writes the same number into both triangles, and a sum or a half of such matrices keeps this bit for bit. The test therefore has no tolerance and refuses no result of that module. The symmetry of the stream is not tested here; `PairDensity` [makes it](#exchanged-pairs). $\mathcal M_{\mathrm c}$ has none.

*Range.* The rules are those of the [response](#response-range). A weight that is not finite gives a term that is not finite by the products of the loop. $D^{\sigma}$, $\Omega_{\mathrm c}$ and $\mathcal M_{\mathrm c}$ are tested apart, because a product of matrices may leave out a factor that is exactly zero. New divisors are the differences $s_j-s_{j'}$, all of which lie between the gap and the difference of the outer eigenvalues. The net force and torque are only compared with their gates, and a NaN would pass; they are refused instead.

- *Net force and torque* of `total`, with the texts of M5. The scale $g_{\mathrm{scale}}$ is the largest component of the ten terms. The gate of the force is that of M5 with this scale. That of the torque is M5's with $16(r+s_z)$ in place of $16r$, where $r$ is the residual of the last SCF row, zero for an empty history as in M5, and $s_z$ is `response_residual`. [`RSP-EQ-125`](../derivations/gradients/correlated-gradients.md#rsp-eq-125) shows that the torque is linear in the conditions and in the residual of the response. It does **not** give the factor 16, whose true size depends on orbitals and multipliers, nor is $r$ the largest condition. The factor is a policy for a warning; [measured](../verification/mp2-gradients.md#part-c-calibration) are at most 7.7 for the molecules of the plan. OH, which has a null vector, reaches 102 with orbitals and multipliers that both miss the gates of the code, and less than one in runs that it accepts. The gate decides nothing else.
- <a id="covariance-response"></a>The *covariance* gate of the total is that of M5 with the new scale plus $5s_z$ per bohr (**owner decision, 2026-12-29**). The part of M5 knows rounding alone; the response equation is not blocked by species, and its remainder $s_z\le\tau_{\mathrm R}$ has parts without the symmetry of the molecule, which reach the gradient enlarged by the inverse of a small curvature. Without the term NO2 was [refused](../verification/mp2-gradients.md#part-d-covariance) with the default threshold. The factor is $c_{\mathrm R}$ of the [noise](#gradient-noise), and like it a scale and no bound. The residual found is taken and not the threshold, so that a smaller `mp2_response` makes the gate stricter. `scf_gradient::covariance_response` is this number in [one place](../../modules/scf_gradient/include/mahoqc/scf_gradient/correlated_gradient.hpp), and `COVARIANCE_RESPONSE` in the [harness](../../tools/mahoqc_regression/mp2_gradient_checks.py) is the same number; the harness refuses an output whose gate differs from its own by more than rounding, so that it finds two different numbers unless the residual is zero or too small to be seen. The gate of the reference, which the refusal tests first, and those of the net force and the net torque do not contain this term, and `thresholds.gradient_symmetry` prints the gate that is applied to the covariance of the total. In units of $e\,g_{\mathrm{scale}}$ the defects of the molecules of part C [measured](../verification/mp2-gradients.md#part-c-calibration) are at most 58, against 256 of the part for rounding, and nearly the same as for the reference alone. This was in question because the multipliers carry rounding errors that are amplified by the inverse of the response matrix, which M5 does not have.
- *Truncated space.* The warning of M5 is given if any component of the reference or of the correlation part is nonzero.
- Not a check: agreement of $g$ with differences of energies. The net force is no check of the densities ([sum rules](../formulation/gradients/correlated-gradients.md#sum-rules)), and the text of the manual must say so.

<a id="gradient-energy-pair"></a>
### Energy that belongs to the gradient

The function of `apps/common` returns $E_{\mathrm{raw}}$, $E_{\mathrm{rc}}$ and $g$ together. The optimizer and the gates of the frequencies in part E pair the gradient with $E_{\mathrm{rc}}$. The verification plan also differentiates $E_{\mathrm{raw}}$ on its own at tight convergence; in part C it tests both slopes separately. No correction is added to $g$: what is missing in it contains the change of the orbitals along the path ([`RSP-EQ-124`](../derivations/gradients/correlated-gradients.md#rsp-eq-124)). The [scale of the noise](#gradient-noise) describes the error of $g$ and is calibrated in this part.

<a id="mp2-gradient-run"></a>
### The common function

[`mp2_gradient_run`](../../apps/common/mp2_gradient.hpp) in the namespace `mahoqc::app` depends on nothing of the SCF driver. It is given the `GradientProblem`, the SCF options, the **one** overlap reduction of the point and the symmetry data, all borrowed; its options are the frozen count, the limit in MiB and threshold and step limit of the response. The caller makes the reduction, as in the [evaluator of part E](#path-evaluator), and the function makes none.

| Returned | Content |
| --- | --- |
| `energy`, `corrected_energy` | The result of `mp2` with $E_{\mathrm{raw}}$ as `total`; $E_{\mathrm{rc}}$ |
| `reference`, `densities`, `response` | Those of parts A, B and B2. The amplitudes are released after the contraction, unless `max_order` is 2 |
| `checks`, `occupations` | Added with part D: the records of the [checks](#density-checks) of order one, all passed, and the occupations of both matrices |
| `gradient` | `CorrelatedGradient` |
| `plan` | The least sufficient bytes of the phases energy, densities, contraction and, with `max_order` 2, order two |

*Order:* one method for the determinant and its options, `internal_error` otherwise; conversion of the limit; reference and core; the eigenvalues of the reduction against those that the SCF saved; the plans and the comparison of their maximum with the limit; `mp2`; densities; checks of $D^{(0)}$ and $\Theta$; response, with compensated sums exactly if there is symmetry; $E_{\mathrm{rc}}$; checks of $D$; occupations of both matrices with their checks; contraction. These are the steps 6 to 12 of the [program](#mp2-gradient-errors). The text of a limit that is too small is "MP2 *phase* phase needs at least *n* bytes", at `mp2.memory_mib`; of equal phases the first one is named.
*Order two.* The option `max_order` is 1, the default, or 2. With 2 the run plans the fourth phase, "order-two", and keeps the amplitudes that [`order_two_amplitudes`](#density-memory) names: for ROHF those over all occupied orbitals, which give the same bits everywhere else. They are kept **not turned**, in the orbitals of the reference, because the contraction reads them after the response.
`mp2_order_two(point, run, use)` follows, or never: it takes the amplitudes out of the run, turns them, fills the unrelaxed matrix, releases them, checks and calls `use`, updates the same object, checks and calls `use` again. `use` is the place where the program stages a file. A run whose parts do not fit together or that has no amplitudes for order two, thus a second call too, a missing limit among the records and an empty `use` are an `internal_error` **before** anything is taken: the run is then what it was. $\Theta$ is not read by order two and not tested there. After a failed check, which is a `numerical_failure`, the amplitudes are gone.

*One reduction.* Number and retained count must be those of the SCF, and each eigenvalue must agree within $64Ke\max(1,s_K)$; otherwise `internal_error`. The two come from the same routine and are usually equal bit for bit. The width is that of the rounding of an eigensolver, so that a run with another number of threads is not refused. An eigenvalue that is not finite is left to the [density matrices](#density-checks), which refuse it as `numerical_failure` before the response, with the text of the response. Eigenvectors are not compared.
`posthf::plan_mp2_energy` gives the minimum of the energy for a reference that exists, by the planner of `mp2`; a reference whose parts do not fit together or to the determinant is an `internal_error`. The energy is that of `mp2` with the reference that exists (part D).

<a id="choices-c"></a>
**Choices without a literature source:** the stream for one first shell, its block and the interfaces; the order of the indices of its arrays; separate accumulators; order of the sums; gates; the common function. That the density is carried to basis functions and not the derivative integrals to orbitals is common to the [papers](../notes/mp2/m10-mp2-gradients-notes.md#contraction-comparison).

<a id="density-matrices"></a>
## Density matrices (part D)

Mathematics: [density matrices](../formulation/mp2/mp2-density-matrices.md). Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third. Its [verifier](../verification/mp2-gradients.md#oracle-d) with reference values exists since 2026-12-28; the library code was written after it (2026-12-29, [results](../verification/mp2-gradients.md#part-d-results)), and this section states what it does. The [program](#mp2-gradient-program) uses it. The definition as energy derivatives and the orders are [owner decisions](../notes/mp2/m10-mp2-gradients-notes.md#scope).

[`posthf::Mp2DensityMatrices<Real>`](../../modules/posthf/include/mahoqc/posthf/density_matrices.hpp) borrows the [common reference](#spin-reference), the integrals of its determinant and the one overlap reduction of the point, and has the functions below. They take $D^{(0)}$ and $D$ as the parts before return them, that is as plain matrices in $C^{\sigma}$, for RHF summed over the spins, and the kept amplitudes. `posthf` depends on `rdm`; it still knows no type of `response_gradient`.

| Function | Task |
| --- | --- |
| `density_one(D)` | $\gamma^{\sigma}$ in the [frame of the output](#density-frame), [`MPG-EQ-011`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-011), as `rdm::DensityMatrix` of order 1 |
| `rotate_density(D)` | The matrix of **one** spin over the orbitals of the output: $(U^{\sigma}D^{\sigma})U^{\sigma T}$ for ROHF, [`MPG-EQ-017`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-017), the triangle $p\ge q$ for both; half of the sum for RHF; a copy for UHF |
| `rotate_amplitudes(densities)` | Takes the doubles out of the result of part A and turns them in place for ROHF; for RHF and UHF they are moved only |
| `density_two(D0, t)` | $\Gamma_0$, [`MPG-EQ-016`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-016), as `rdm::DensityMatrix` of order 2 |
| `relax(density, D0, D)` | [`MPG-EQ-018`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-018) in place: every stored element is visited once and gets its increment |
| `occupations(D)` | [`MPG-EQ-019`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-019): for each spin over orbitals; for the sum in the frame $X$ of the reduction with $X^{T}SC^{\sigma}$ from the accurate product of the [metric step](linear-algebra.md#metric-orthonormality), for RHF too. An empty list if the eigensolver fails |
| `check_one` (for $D^{(0)}$ and for $D$), `check_occupations`, `check_two`, `limits` | Measured values and limits, [below](#density-checks). `limits` gives the limits of `trace` and `energy_one` that the checks of order two contain; the function `limits_of_order_one` outside the class reads them from the records. `check_two` returns the energy, its target and the whole trace besides |
| `require_checks(records)`, outside the class | The error for the first record that has not passed |
| `plan_mp2_order_two`, `order_two_amplitudes`, outside the class | [Memory](#density-memory); which amplitudes a run with order two keeps |

*Two frames, two types.* `density_two`, `relax` and `check_two` take `Mp2FrameDensities` and `Mp2FrameAmplitudes`, normally made by the two `rotate` functions, so that a plain list of matrices in $C^{\sigma}$ cannot be handed over by mistake. They are open structs without a proof of their origin: whoever fills one, as the calibration does for its faults, answers for its orbitals. `check_one` works in $C^{\sigma}$, where the levels $\epsilon^{\sigma}$ belong.

**The container of M8.** `rdm::DensityMatrix` is used as it is: Hermitian, upper triangle, spin blocks of [`RDM-EQ-024`](../formulation/rdm/rdm.md#rdm-eq-024), all labels zero, because the new steps are not blocked. $n$ is the number of retained orbitals and `electrons` the **whole** populations. What differs from a [state of M8](rdm.md):

| Statement of M8 | Here |
| --- | --- |
| Matrices of active orbitals | All retained orbitals and all electrons |
| One set of orbitals for both spins | For UHF orbital $p$ is another function in each spin; the $\alpha\beta$ block has its first index in the alpha and its second in the beta set |
| $k_{\sigma}>N_{\sigma}$ gives zero | [Not so](../formulation/mp2/mp2-density-matrices.md#mpg-eq-016). Every block is filled; none is set to zero for this reason |
| Contraction [`RDM-EQ-007`](../formulation/rdm/rdm.md#rdm-eq-007) | [`MPG-EQ-015`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-015). `rdm::partial_trace` gives the left side; `contraction_defect`, whose right side is that of a state, is not called |
| `rdm::energy` | Not called: it takes one set of spatial orbitals and folded integrals |
| Conditions P, Q, G and the other checks of a state | Not evaluated |

The code of `rdm` does not change; one comment in its header names the matrices that are not those of a state.

**Filling.** For each block and each stored element the terms of [`MPG-EQ-016`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-016) in the order written; amplitudes last. One private function gives any element, those included that [no stored place has](../verification/mp2-gradients.md#visible-d), so that a test can reach all terms. RHF: $t^{\alpha\alpha}$ from the bare block by one difference, $\beta\beta$ filled equal to $\alpha\alpha$. RHF and UHF use the active block of $t$, elements with a frozen index are not read.
For ROHF $t$ was [reserved](#memory) over all occupied orbitals. It is turned one index after the other, in the order $i,j,a,b$ on which the [budgets](../verification/mp2-gradients.md#scales-d) rest, each with the block of $U^{\sigma}$ of its spin and class: a fiber, all values of one index with the others fixed, is computed into one vector and written back. After one of two equal indices is turned the block is not antisymmetric for the moment; that is why it is stored in full. The vector is not counted, as no vector is.

<a id="density-frame"></a>
**Frame.** All matrices over orbitals refer to the orbitals **that the same run writes**: `coefficients_spatial` for RHF and ROHF, `coefficients_alpha` and `coefficients_beta` for UHF. For ROHF they are therefore turned from the semicanonical to the common orbitals, and no file refers to orbitals that the output does not contain. $\gamma^{\sigma}_{\mathrm{AO}}=C\gamma^{\sigma}C^{T}$ with the coefficients of the file. In this frame a frozen orbital of ROHF is in general no single column.

<a id="density-checks"></a>
### Checks

Order one is checked in every run, order two if it is made. $K$, $K_{\mathrm r}$, $e$, $\operatorname{cond}_{\mathrm r}$, $\tau_X$ as in the parts before; $\theta_0=\max(64K,\operatorname{cond}_{\mathrm r})\,e\,M$, $L$, $\gamma_{\min}$ (the smallest gap that exists) and $M$ as in the [budgets](../verification/mp2-gradients.md#budgets-a), formed from the orbitals of the run, $A_x$ with $\theta_0$ in place of $64KeM$. Sums with magnitudes are taken over the same terms as the sum that is tested. The densities phase [returns](#densities) $\sum w\lvert t\rvert$, $\sum w/\lvert\Delta\rvert$ and, as a scale and a sum of scaled squares, $\sum w\,t^2$ and $\sum w/\Delta^2$, so that no square leaves the range while the root is representable. From the first two $\sum_xA_x=M\bigl(\sum w\lvert t\rvert+\theta_0\sum w/\lvert\Delta\rvert\bigr)$, since $\lvert x\rvert/\lvert\Delta\rvert=\lvert t\rvert$. The sum itself cannot be formed there: neither $\operatorname{cond}_{\mathrm r}$ nor $M$ is known to that phase (changed with the code, 2026-12-29).
For RHF the matrices of order one are summed over the spins and a check of them has the spin `summed`. Order two is always by spin: for RHF $\gamma^{\sigma}$ and $D^{\sigma}$ are **half** of the summed matrices, and `partial_trace` is run for a removed index of the same and of the other spin, since [`MPG-EQ-015`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-015) has two right sides.

<a id="density-trust"></a>
*What is tested of the arguments, and what is trusted.* Before anything is read by a number of the caller, taken or changed: the reference as a whole with at least one orbital; the shapes of integrals, reduction and rotations; of the densities the spin form and number and extents of $D^{(0)}$ and $\Theta$; of the doubles the form, the number of blocks, each extent, and the number of stored values against the product of the extents that the **reference** asks for; order, orbitals and electrons of a packed matrix. A mismatch is an `internal_error`, after which the argument is what it was.
Trusted, because only a second calculation would show it: that matrices, amplitudes, the sums of the densities phase and energies belong to one run of this reference; that $D$ is symmetric; that $X$ and the spectrum belong to $S$. The checks below find of this what changes an identity by more than its limit. The values that part A [measured](#densities) are not read: `theta_trace` forms the diagonal of $C^{T}\Theta$ from the matrix that is handed over, at $KK_{\mathrm r}$ products, so that a later change of $\Theta$ is seen. Its value can therefore differ from the reported traces in the last digits.
*Flags.* No limit is found by a calculation beyond the range, so that an ordinary call leaves the overflow flag of the processor and of MPFR alone. Two exceptions: the eigensolver of MPLAPACK sets the flag of MPFR itself for every matrix with more than one row, in `occupations` as in every SCF; and scaled squares of numbers that are far apart can set the flag of an underflow.

*Readings made with the code.* $\operatorname{cond}_{\mathrm r}$, $\tau_X$ and $X$ come from the overlap reduction that is handed over; an eigenvalue in it that is not finite is refused with the text of the response, and a spectrum without a limit $\tau_X$ makes every check with $\tau_X$ fail.
$\lVert\gamma\rVert_{\mathrm F}$ in `occupations` is the norm of the matrix whose eigenvalues are tested, formed from them. In the limit of `energy_two` the sum with $\lvert\langle PQ\Vert RS\rangle\rvert$ runs over all spin orbitals $P,Q,R,S$; $\sum\lvert\Gamma\rvert$ behind $\theta_0$ runs over the terms of the sum that is tested, $\sum_{\sigma\tau}\sum_{pqrs}\lvert\Gamma^{p\sigma,q\tau}_{r\sigma,s\tau}\rvert$, which has $\alpha\beta$ twice and not four times. This is the smaller one of both readings. The limits of `trace` and `energy_one` in the checks of order two are those of order one, for RHF half of the former. `limits_of_order_one` takes them from the records of the run (2026-12-29), so that traces and Fock sums are not formed again; `limits` forms the same bits and serves the tests.

*Rule of every check.* The value is a magnitude: the absolute defect or the largest absolute element. Before the comparison every operand that enters, the value and the limit must be finite, and the limit not negative. The check fails exactly if the value is **greater** than the limit; equality passes. A NaN, an overflow or a failed eigensolver is `numerical_failure` in the same place of the order. In the code every comparison is one record with names, value, limit and whether its operands were usable; the records are made by one function, which takes the magnitude, and judged by one, `passed`.

| `check` | Value | Limit |
| --- | --- | --- |
| `trace` | $\lvert\sum_{\mu\nu}D^{\sigma}_{\mu\nu}S_{\mu\nu}\rvert$ for each spin and both $D$ | $64Ke\sum_{\mu\nu}(\lvert C^{\sigma}\rvert\lvert D^{\sigma}\rvert\lvert C^{\sigma}\rvert^{T})_{\mu\nu}\lvert S_{\mu\nu}\rvert+\tau_X\lVert D^{\sigma}\rVert_{\mathrm F}$ |
| `theta_trace` | $\lvert\sum_i\Theta_{ii}-4E_{\mathrm D}\rvert$ and $\lvert\sum_a\Theta_{aa}-4E_{\mathrm D}\rvert$, summed over the spins, with the doubles energy of `mp2` | $4\cdot64Ke\tfrac L{\gamma_{\min}}\sum_xA_x$ |
| `energy_one`, in $C^{\sigma}$ | $\lvert\sum D^{(0)}_{PQ}f_{PQ}-(E_{\mathrm S}-E_{\mathrm D})\rvert$; relaxed: $\lvert\sum D_{PQ}f_{PQ}-(E_{\mathrm S}-E_{\mathrm D})-E_{\mathrm c}\rvert$ with the correction $E_{\mathrm c}=E_{\mathrm{rc}}-E_{\mathrm{raw}}$ as the response **forms it directly**, not as a difference of two rounded totals | $64Ke\bigl(\tfrac L{\gamma_{\min}}\sum_xA_x+\sum\lvert D_{PQ}\rvert\lvert f_{PQ}\rvert\bigr)+\sum\lvert D_{PQ}\rvert\lvert f_{PQ}-\epsilon_P\delta_{PQ}\rvert$, the last sum inside the spaces |
| `energy_two` | Magnitude of [`MPG-EQ-014`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-014) minus $E_{\mathrm{raw}}$ for the unrelaxed pair, minus $E_{\mathrm{rc}}$ for the relaxed one | The limit above plus $64Ke\bigl(E_{\mathrm{nuc}}+\sum\lvert h\rvert\lvert\gamma\rvert+\tfrac14\sum\lvert\langle PQ\Vert RS\rangle\rvert\lvert\Gamma\rvert\bigr)+\tfrac12\theta_0\sum\lvert\Gamma\rvert$ |
| `partial_trace` | Largest element of the difference of both sides of [`MPG-EQ-015`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-015), for each spin of the kept and of the removed index | $64Ke\max_{PQ}\bigl(\sum_R\lvert\Gamma^{PR}_{QR}\rvert+N_{\tau}\lvert\gamma^P_Q\rvert+\lvert D_{PQ}\rvert\bigr)$ plus the limit of `trace` for $\tau$ |
| `occupations` | Magnitude of the sum of the natural occupations minus $N_{\sigma}$, or $N$ | $64Ke\sum\lvert\nu\rvert+\tau_X\lVert\gamma\rVert_{\mathrm F}$ plus the limits of `trace` |
| `species` | With symmetry on: largest absolute element of $D^{(0)\sigma}$ in $C^{\sigma}$ between inequivalent species | Inside a space $8\theta_0\bigl(\sum w\,t^2\bigr)^{1/2}\bigl(\sum w/\Delta^2\bigr)^{1/2}$; between the spaces (ROHF) $\max(64K,\operatorname{cond}_{\mathrm r})\,e\,L/\gamma_{\min}$ |

- A value above its limit is `numerical_failure`. All but `species` are identities, so that a failure is a fault of the program or of the arithmetic and never a property of the molecule. The factors are the empirical ones of the parts before, no bounds.
- *Empty cases.* Without any gap there is no unknown and no amplitude; $D$ and $\Theta$ are then exactly zero, and so are the values of the first three checks. Every term of a limit with $1/\gamma_{\min}$, $1/\Delta$ or a sum over amplitudes is then defined as zero, and nothing is divided. `energy_two` keeps the terms of the determinant in its limit and is run. With symmetry on, `species` within the spaces is run, and between the spaces for ROHF whenever the space of the singles is not empty, with or without doubles. Without symmetry both are left out. A limit of exactly zero is legal and asks for a value of exactly zero. A ratio of value and limit is recorded for a positive limit only.
- The relation [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005), whose scale would cost as much as the densities, stays a test of the library.
- *Two targets.* The relaxed pair is compared with $E_{\mathrm{rc}}$. Comparing it with $E_{\mathrm{raw}}$ can refuse correct matrices at a finite SCF residual.
- *`species`.* With exact amplitudes a forbidden element is zero, for degenerate species only after the sum over the rows. What remains comes from errors of amplitudes, taken as $4\theta_0/\lvert\Delta\rvert$, one $\theta_0$ for each orbital index, in one of two factors; the inequality of Cauchy and Schwarz gives the form. The elements of $D$ and $\Omega$ between species are [measured](#response-interfaces) and reported **without** a limit: rounding in the right-hand side is multiplied by the inverse of the response matrix, which is large if a null vector of another species exists, as for an axial molecule, and the solution is then not unique anyway. The covariance gate tests only the part of the total force that is not covariant. It can certify neither the densities nor the accuracy of the forces: an error with the symmetry of the molecule passes it.
- <a id="near-dependence"></a>*Nearly dependent bases.* The limits of `theta_trace` and `energy_one` contain no size of the orbital coefficients, while the rounding of $\Theta$ and $f$ grows with them, so that such a run can be refused; three regression inputs of `mahoqc-mp2` are ([measurement](../verification/mp2-gradients.md#part-d-near-dependence)). **The limits and the refusal stay** (judgement of 2026-12-29). These runs do lose digits: their energies are wrong by $10^{-11}$ hartree in binary64. A limit with the magnitudes of the coefficients in place of $\sum_xA_x$ would be $10^4$ to $6\cdot10^5$ times as wide for them and up to 5 times as wide for H2 in 6-31G, where a fault of four times the present limit would pass. A wider type improves the numbers and not the ratio; a larger cutoff of the overlap helps.
- *Weak limits.* In binary32 the limits of the energies can exceed what a fault would cause. The factor 64 is a proposal to be calibrated and no evidence that a fault is found. Value and limit are printed side by side, and the manual says that a passed check proves little there.
- Occupations outside the range of a state are **reported only**; in the relaxed matrix a frozen core can give one above one ([why](../formulation/mp2/mp2-density-matrices.md#mpg-eq-020)).

**Energy check of order two.** $\tfrac12\sum(pr|qs)\Gamma^{p\sigma,q\tau}_{r\sigma,s\tau}$ over all retained orbitals of the frame, for one $s$ at a time and the spin pairs $\alpha\alpha$, $\beta\beta$, twice $\alpha\beta$. The integrals follow from the AO tensor by three more quarters; nothing from the energy or the densities phase is used again. The products are of fifth order. For RHF and ROHF, whose spins share their orbitals, one pass serves all three blocks; UHF takes one pass for each. Every sum is closed over one index before the next begins, $p$, then $r$, then $q$, then $s$, with a total for each block that gets its factor at the end; the sums of `trace`, `energy_one` and $\sum h\gamma$ run over a column, the columns and the spins. No sum has more than $K$ terms at a time, on which the factor $64Ke$ rests; only the sums of magnitudes over the amplitudes and $\sum\lvert D\rvert\lvert f-\epsilon\rvert$, which are limits, are longer.

<a id="density-memory"></a>
### Memory of order two

$\mathsf L_2=\tfrac12\sum_{m=0}^{2}T_m(T_m+1)$ with $T_0=T_2=\binom{K_{\mathrm r}}2$, $T_1=K_{\mathrm r}^2$. $T$ is the reserved size of $t$; the steps in order:

| Step | Payload in elements |
| --- | --- |
| Turn $t$ (ROHF) | $T$ |
| Fill the unrelaxed matrix; then $t$ is released | $\mathsf L_2+T$ |
| Checks of the unrelaxed matrix, then its file is staged | $\mathsf L_2+K^3+K_{\mathrm r}K^2$ |
| Update in place; checks of the relaxed matrix, then its file is staged | The same |

*As implemented,* `plan_mp2_order_two` gives the largest line. The steps are those of `mp2_order_two` in `apps/common`; staging belongs to the program, inside `use`. The functions of `posthf` have no limit of their own: they are called after the plan of all phases was compared with it. Besides the arrays there are, as in the other phases, matrices only: the four partial traces, $h$ over orbitals, one vector for a fiber.

One packed object exists, never two, and the path is the same whichever file is asked for. $K^3+K_{\mathrm r}K^2$ holds the first two quarters for one $s$; the later pairs of arrays, $K_{\mathrm r}K^2+K_{\mathrm r}^2K$ and $K_{\mathrm r}^2K+K_{\mathrm r}^3$, are not larger. Everything of the contraction except $t$ is released before the first step.

| Example, binary64, MiB, no dropped mode | $K=24$, $O=5$ | $K=60$, $O=8$ | $K=100$, $O=10$ |
| --- | ---: | ---: | ---: |
| $\mathsf L_2$ | 1.9 | 73.4 | 568.5 |
| Largest step, closed shell | 2.1 | 76.7 | 583.7 |
| Largest step, two spins of this size | 2.1 | 77.3 | 587.0 |

Values of the formulas, not measurements. The last column exceeds the default limit of 512 MiB and is refused with the number it needs.

<a id="mp2-gradient-program"></a>
## `mahoqc-mp2-gradient` (part D)

Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; implemented on 2026-12-29 ([results](../verification/mp2-gradients.md#part-d-step-2)), and this section states what the [code](../../apps/mp2_gradient/main.cpp) does. New executable by owner decision. It runs the SCF driver of M3 and M4 and then **one** function of `apps/common`, `mp2_gradient_run`, which depends on nothing of the driver but a converged determinant, so that it can be called again at another geometry: common reference and energy, densities, response, contraction, and on request matrices of order two. The common reference is built **once** for energy and densities. `mp2(reference, spins, memory_mib)` of `posthf` takes the one that exists; `mp2` with a frozen count builds one and goes the same way, with unchanged results and order of errors. JSON only on standard output, [`--version`](runtime-model.md#version-option) as everywhere.

### Input

`mahoqc-input` version 2; the additions are of the kind that needs [no new version](input-output-schema.md#schema-identification). An unknown key is an error at its place.

| Key | Type, default | Allowed, conflicts |
| --- | --- | --- |
| `system`, `basis`, `symmetry`, `numerics.scalar_type`, `numerics.precision_bits`, `numerics.threads`, `output` | As for [`mahoqc-scf`](scf.md#input-document) | One function kind. The four real types |
| `method.name` | String, required | `rhf`, `uhf`, `rohf` |
| `method.max_iterations`, `method.guess` | As for `mahoqc-scf` | A restart is a success document of `mahoqc-scf` or `mahoqc-scf-gradient` at the same geometry, as for `mahoqc-optimize`; outputs of `mahoqc-mp2` and of this program are none |
| `mp2` | Object, optional | As for [`mahoqc-mp2`](mp2.md#executable-contract-owner) |
| `mp2.frozen_core` | Integer, 0 | 0 to the smaller spin population; orbitals of **each** spin |
| `mp2.memory_mib` | Integer, 512 | Positive, bytes representable. Limits [each phase](#memory) apart |
| `mp2_gradient` | Object, optional | Part E also accepts `mp2_gradient.max_iterations` with MP2; only this program accepts `mp2_gradient.density` |
| `mp2_gradient.max_iterations` | Integer, 200 ([owner decision](#response-settings)) | At least 1. Steps of the response solver over all cycles |
| `mp2_gradient.density` | Object, optional | |
| `mp2_gradient.density.max_order` | Integer, 1 | 1 or 2. With 2 both matrices of order two are made and checked, also if none is written |
| `mp2_gradient.density.write` | Array of strings, empty | Distinct names of the [files](#mp2-gradient-files). A name of order two needs `max_order` 2; the error is at the element, `mp2_gradient.density.write[<i>]`, for a repeated name at the later one |
| `numerics.thresholds` | The three SCF keys and `symmetry_distance` as for `mahoqc-scf` | Requested values above their defaults do **not** loosen the tests of the reference, as for `mahoqc-mp2` |
| `numerics.thresholds.mp2_response` | Decimal, $8e^{3/4}$ hartree ([owner decision](#response-settings)) | Positive, finite. The value in effect is the smaller of request and default. A program without an MP2 gradient refuses the name |

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf"},
  "mp2": {"frozen_core": 1},
  "mp2_gradient": {"density": {"max_order": 2, "write": ["relaxed_mo", "two_particle_relaxed"]}},
  "numerics": {"scalar_type": "binary64"}
}
```

### Output

`mahoqc-output` version 3. `results` holds, in this order:

| Member | Content, unit |
| --- | --- |
| Members of `mahoqc-scf` | Unchanged, for the reference determinant; `energy`, `densities` and `spin_squared` are **its** values |
| `mp2` | The member of `mahoqc-mp2`, ROHF form included, bit for bit for the same SCF solution and `mp2` object. `total` is $E_{\mathrm{raw}}$ |
| `geometry` | As `mahoqc-scf-gradient` |
| `gradient` | $[3,N_{\mathrm{nuc}}]$, `hartree_per_bohr`, always inline: total of $E_{\mathrm{HF}}+E^{(2)}$ |
| `gradient_terms` | `hartree_fock` with the five terms of M5, bit for bit `gradient_terms` of `mahoqc-scf-gradient`, and their sum `total`, bit for bit its `gradient`; `correlation` with `one_electron`, `two_electron_separable`, `two_electron_nonseparable`, `overlap`, `truncation` |
| `gradient_diagnostics` | Members of M5, of the total |
| `mp2_gradient` | Below |

| Member of `mp2_gradient` | Content, unit |
| --- | --- |
| `energy_correction` | $E_{\mathrm{rc}}-E_{\mathrm{raw}}$, hartree, formed directly from multipliers and conditions |
| `corrected_energy` | $E_{\mathrm{raw}}$ plus this number, hartree. It belongs to the gradient ([why](#gradient-energy-pair)); it is no new definition of the MP2 energy |
| `condition_residual` | $r_{\mathrm F}$, hartree |
| `response` | `unknowns`, `iterations`, `residual_checks` (integers); `residual` ($s_z$, recomputed, hartree); `max_multiplier` (`dimensionless`); `negative_curvature_observed`, `near_singular_observed` (Boolean); `stability`, always the string `"not_tested"` |
| `density` | Below |
| `memory` | `phases`: for `energy`, `densities`, `contraction`, `order_two` in this order `minimum_bytes` and `planned_bytes`, a phase that is not run with zeros; `peak_payload_bytes`, the largest planned number |

<a id="mp2-gradient-stability"></a>
`false` for an observation means that nothing was seen and says nothing about the matrix. By [owner decision](#response-settings) of 2026-12-27 there is no test of stability in M10, and the output says so beside the result: `stability` is `"not_tested"` next to the two observations, and the [warning](#mp2-gradient-warnings) that stability was not tested is given in every run, also when nothing was observed. A missing warning about the response does not mean that the solution is stable. No member claims that the solution is unique, the determinant a minimum or the branch differentiable.

| Member of `mp2_gradient.density` | Content |
| --- | --- |
| `max_order` | As requested |
| `frame` | `alpha`, `beta`: the name of the coefficient quantity of the spin in this output, `coefficients_spatial` for both with RHF and ROHF; `orbitals`, the number of retained orbitals. The side-car descriptions do not name the orbitals; this member does |
| `natural_occupations` | `unrelaxed`, `relaxed`, each with `spin_summed` and, for UHF and ROHF, `alpha`, `beta`; decreasing, `dimensionless`, inline |
| `species_defect` | With symmetry on `unrelaxed`, `relaxed` (`dimensionless`) and `energy_weighted` (hartree): largest absolute elements of $D^{(0)}$, $D$ and $\Omega$ between inequivalent species; null when off |
| `order_two` | Null at `max_order` 1; otherwise for `unrelaxed` and `relaxed` the energy from the matrices and its target, hartree, and the whole trace |
| `checks` | One record for each comparison, [below](#density-check-records). All have passed, otherwise there is no `results` |
| `side_cars` | Object with the names of `write` as keys, empty without them |

<a id="density-check-records"></a>
*Record of a check:* `check`, `matrix` (`unrelaxed`, `relaxed`, `theta`), `spin`, `removed_spin`, `part`, `value`, `limit`. A member that does not apply is null. The records stand in the order in which the [checks run](#mp2-gradient-errors), in each check in the order of this table.

| `check` | `spin` | `removed_spin` | `part` | Unit of value and limit |
| --- | --- | --- | --- | --- |
| `species` | `summed` (RHF) or `alpha`, `beta` | null | `within`, then `between` | `dimensionless` |
| `trace` | the same | null | null | `dimensionless` |
| `theta_trace` | null | null | `occupied`, then `virtual` | `hartree` |
| `energy_one`, `energy_two` | null | null | null | `hartree` |
| `occupations` | `summed`, for UHF and ROHF then `alpha`, `beta` | null | null | `dimensionless` |
| `partial_trace` | `alpha`, `beta` | for each `alpha`, `beta`; for RHF `spin` is `alpha` only | null | `dimensionless` |

`thresholds`: those of `mahoqc-mp2` in their order, then `gradient_symmetry`, the gate of the total with its [part of the response](#covariance-response), `mp2_response` (value in effect, hartree), `mp2_response_resolution` ($\tau_{\mathrm S}/m_0$, `dimensionless`), and `mp2_density`, an array with the limits of `checks` in the same order, each with the first five members of its record and `limit` in its unit.

<a id="mp2-gradient-files"></a>
**Side-car files,** only on request, always as files whatever `output.inline_limit` says. The names of the quantities follow the [side-car rules](side-car-format.md#names-and-location).

| Name in `write` | Quantity | Shape, layout | Unit |
| --- | --- | --- | --- |
| `unrelaxed_mo`, `relaxed_mo` | `mp2_rdm1_unrelaxed`, `mp2_rdm1_relaxed` | $[L]$, [`rdm_spin_blocks`](side-car-format.md#rdm-spin-blocks) of order 1: beta block, then alpha | `dimensionless` |
| `relaxed_ao` | `density_mp2_relaxed_total`; for UHF and ROHF also `density_mp2_relaxed_alpha`, `density_mp2_relaxed_beta` | $[K,K]$ | `dimensionless` |
| `energy_weighted_ao` | `density_mp2_energy_weighted`, the whole $\Omega$ | $[K,K]$ | hartree |
| `two_particle_unrelaxed`, `two_particle_relaxed` | `mp2_rdm2_unrelaxed`, `mp2_rdm2_relaxed` | $[\mathsf L_2]$, `rdm_spin_blocks` of order 2 | `dimensionless` |

All contain the determinant part. An entry of `side_cars` is a description, for `relaxed_ao` an object with `total` and, for UHF and ROHF, `alpha` and `beta`.

**Publication** is that of [M8](rdm.md#publication): each file is staged under a temporary name when its checks have passed; no final name is touched before every check of the run has passed and every density file is staged; then the renames follow in the order of the table, order one first.
All this happens **inside** the calculation, before the extension returns the function that adds its members to the results. The driver writes the copies of the guess and the files of the SCF after this return and before it calls that function; staging or renaming there would come too late to protect them. A failure before the first rename leaves every final name as it was and no temporary file. From the first rename on only the guarantee for each single file holds: if a later rename fails, or the driver cannot write a copy of the guess or a file of the SCF, files that already have their final names stay, the temporary ones are removed, and the run is an error. With an empty `write` this holds for the files of the driver alone.

<a id="mp2-gradient-replay"></a>
**Echo and replay.** `input` holds the defaults filled in: both integers of `mp2`, the whole `mp2_gradient` object with `density`, and `mp2_response` in `numerics.thresholds` as given or, if not given, as its default. Running the echoed input with its archived guess in the same numerical context gives the same `results`, files included. The common reader learns the section `mp2_gradient` and the harness its [echo and replay](../../tools/mahoqc_regression/tree.py); the output is no restart source.

<a id="mp2-gradient-warnings"></a>
### Warnings

| Text | When |
| --- | --- |
| Those of the SCF, of `mahoqc-mp2` for ROHF and of the gradient of M5 (net force, torque, dropped modes) | As there; the last for the total |
| "stability of the RHF solution was not tested", with `UHF`, `ROHF` likewise | Always. For ROHF it is the warning that `mahoqc-mp2` gives, once |
| The two texts on [negative curvature and a nearly singular response](#response-outcomes) | If observed. The second one also stands for every relaxed matrix and its occupations; the unrelaxed ones do not contain $\mathbf z$ |

Occupations outside $[0,1]$ or $[0,2]$ give no warning.

<a id="mp2-gradient-errors"></a>
### Order of checks and errors

Every error gives exit status 1, an error document without `results`, and no new file under a final name, with the reservation above. Success gives 0.

| Step | Condition | Kind and location |
| --- | --- | --- |
| 1 | Envelope, where `mp2` and `mp2_gradient` that are no objects are found with the kinds of the other sections; then system, `method` with its keys and the syntax of `guess`, the values of the SCF thresholds, symmetry, basis, integrals | As `mahoqc-scf`; `invalid_input` at `mp2` or `mp2_gradient` |
| 2 | `mp2`: unknown key, `frozen_core`, `memory_mib` | `invalid_input` at the key |
| 3 | `mp2_gradient`: unknown keys; `max_iterations`; `density` with its unknown keys; `max_order`; `write` in the order of the array | `invalid_input` at the key or element |
| 4 | Value of `mp2_response` | `invalid_input` at `numerics.thresholds.mp2_response` |
| 5 | Reading of the guess record, SCF | As `mahoqc-scf`; `not_converged`, null |
| 6 | Reference, core, slices, mask | As [M6](mp2.md#failure-order) or [ROHF](mp2.md#rohf-contract) |
| 7 | Any size of any phase not representable; then the largest **minimum** of all phases above the limit | `unsupported`, null; `invalid_input` at `mp2.memory_mib` with phase and least number of bytes |
| 8 | Arithmetic of the energy; of the densities | As M6; as [part A](#errors-a) |
| 9 | Checks of the unrelaxed densities: `species`, `trace`, `theta_trace`, `energy_one` | `numerical_failure`, null: "MP2 density check", name, matrix, spin, removed spin and part where they apply, value and limit where they exist |
| 10 | Response | [Its table](#response-outcomes) |
| 11 | Checks of $D$: `trace`, `energy_one`; `occupations` of both | As step 9 |
| 12 | Contraction | [Its table](#contraction-errors) |
| 13 | Order two, one after the other: checks of the unrelaxed matrix, `partial_trace` before `energy_two`; staging of its file if requested; update; the same checks of the relaxed matrix; staging of its file if requested. A failed staging of the first file therefore comes before a defect of the relaxed matrix | As step 9; staging as step 14 |
| 14 | Staging of the other files in the order of the table; publication | A file without a name, for input from standard input without a prefix: `invalid_input` at `output.prefix`. A failed write or rename: `io_failure` at `output.directory` |

Step 7 is the first use of the limit: the plan of **all** phases is made after the core is known and before the first array that it counts; the AO tensor of the driver exists by then. The energy plan of M6 inside it keeps its batches, so `results.mp2.blocks` is that of `mahoqc-mp2`; a run that `mahoqc-mp2` accepts can be refused here. The minimum is refused exactly one byte below; `memory_mib` counts whole MiB. No accepted limit changes a digit of energies, gradient, densities or files; `batch_width`, `peak_payload_bytes` and `memory` depend on it.

<a id="mp2-gradient-manual"></a>
### What the manual page must state

The [page](../manual/mahoqc-mp2-gradient.md) exists since 2026-12-29. Besides every key, member, file, warning and error above, with links to the equations:

1. The energy that is differentiated for each reference, and that `mp2.total` is the number of `mahoqc-mp2` while `corrected_energy` is what goes with the gradient; the sizes to expect, first and second order in the SCF residual, without a promise of an error.
2. The definition of both pairs of matrices as energy derivatives; all retained orbitals and electrons; index order and normalization with one worked element; the frame, and that a frozen ROHF orbital is no column of it.
3. What they are not: not the matrices of a wave function; the word relaxed with orbital response, in contrast to texts that use it for amplitude multipliers; partial traces and the block for one beta electron; occupations above one, which a frozen core can cause in the relaxed matrix, as no sign of an error.
4. How to read a packed file, how to form $\gamma_{\mathrm{AO}}$ and spin densities from the files.
5. That stability is not tested, what the two observations mean and, in these words or plainer ones, that a missing warning does not mean a stable solution ([owner decision](#response-settings)); that a small residual of the response proves neither accurate forces nor a unique density; how to check a doubtful case by tighter thresholds.
6. That a loose threshold does not loosen a test, and what `memory_mib` counts and does not count.
7. That the net force is no check of the densities; that binary32 limits prove little, with the [table of what they do not see](../verification/mp2-gradients.md#part-d-blind) and its example: in most runs in binary32 every check of order two passes although all amplitudes are missing; that the covariance gate tests one part of the total force only.
8. `spin_squared` is that of the reference.

<a id="made-with-the-code-d"></a>
*Made with the code of the program* (2026-12-29). What the text above leaves open, none of it a change of a number that it fixes:

- *Shared code.* The section `mp2`, `results.mp2` and its thresholds are read and written by [`mp2_report.hpp`](../../apps/common/mp2_report.hpp) for both programs, geometry, terms and diagnostics by [`gradient_report.hpp`](../../apps/common/gradient_report.hpp) for all with a gradient, and files are staged and published by [`staged_files.hpp`](../../apps/common/staged_files.hpp), as those of `mahoqc-ci`.
- *Determinant part of `relaxed_ao`.* It is $C\,n\,C^{T}$ with the coefficients that the output has, so that the file is $C\gamma C^{T}$ of the [frame](#density-frame) as stated there. The density that the SCF saved was formed before its last rotation inside the classes. It differs by rounding, and where symmetry makes an element zero this rounding is far above the budget of the plan, which is relative to $\lvert C\rvert\lvert\gamma\rvert\lvert C\rvert^{T}$: in the first run of the comparison $7\cdot10^{-15}$ against $3\cdot10^{-18}$ in binary32. The file of the total is the sum of those of the spins.
- *Units.* Every real number of `mp2_gradient`, `value` and `limit` of the records included, is a quantity with its unit; `limit` in `thresholds.mp2_density` too. The other thresholds are plain numbers as everywhere.
- *`species_defect.unrelaxed`* is the largest value of the `species` records.
- *Order of the warnings:* SCF; the two of `mahoqc-mp2` for ROHF; gradient; stability for RHF and UHF; response.
- *`unknowns`* counts $n_{\mathrm{occ}}n_{\mathrm{vir}}$ for RHF, both spins for UHF and the pairs vc, vo, oc for ROHF, also if the solver needs no step.
- All members are made before the first rename, so that a number that cannot be written stops the run before a final name is touched.

<a id="choices-d"></a>
**Choices without a literature source:** the particular matrix of order two among those with the same forces, fixed by [general operators](../formulation/mp2/mp2-density-matrices.md#mpg-eq-013); the frame; names, layout and order of members and files; the checks and their limits; the order of the steps. The limits are to be calibrated, never widened to let a run pass.

<a id="paths"></a>
## Optimization and frequencies (part E)

Mathematics: [energies, gradients and frozen sets along a path](../formulation/gradients/correlated-paths.md). Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third. The [independent verifier](../verification/mp2-gradients.md#oracle-e) exists since 2026-12-29, the evaluator and the common function since the same day ([step 1](../verification/mp2-gradients.md#part-e-results), [choices](#made-with-the-code-e)), and so do keys, output, errors and manual pages of both programs ([step 2](../verification/mp2-gradients.md#part-e-step-2), [choices](#made-with-the-programs-e)). The [comparisons and calibrations](../verification/mp2-gradients.md#part-e-step-3) followed the same day; no choice here was changed by them. `optimization` and `frequencies` do **not change**. What changes is the evaluator in `scf_gradient`, `apps/common` and both executables. Without `method.correlation` every output stays bit-identical.

<a id="path-evaluator"></a>
### Evaluator with a method

Today the first point is computed by the executable and handed to `HartreeFockEvaluator` as `FirstEvaluation`; later points run integrals, SCF and gradient inside `evaluate`. A method that were added after the later SCF alone would leave the first point at the Hartree–Fock level. Therefore **one** function serves both:

| `scf_gradient::MethodPoint<Real>`, borrowed, given to the function | Content |
| --- | --- |
| `number`, `start` | Number of the evaluation, from 1, and of the one it starts from, none at point 1. The number alone would not tell an accepted predecessor from a refused one |
| `problem`, `options` | `GradientProblem` of this geometry with its AO integrals, SCF result and group; SCF thresholds |
| `reduction` | The overlap reduction of the point, made once |
| `adaptation`, `catalogue` | Those of the SCF at this geometry, or null without symmetry. The adaptation is a local object of the evaluator that must not move: the function returns before it ends |
| `carried` | For each spin the pair $\tilde F$, $\tilde A$ of [`PTH-EQ-001`](../formulation/gradients/correlated-paths.md#pth-eq-001) from the start evaluation; none at point 1 and for a spin without both kinds of orbitals |

| `MethodEvaluation<Real>`, returned | Content |
| --- | --- |
| `energy` | $E_{\mathrm{rc}}$ |
| `energy_scale` | $S=\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}}+\lvert E_{\mathrm{SS}}\rvert+\lvert E_{\mathrm{OS}}\rvert+\lvert E_{\mathrm S}\rvert+\sum\lvert2zg\rvert$, the magnitudes from which the energy is accumulated |
| `gradient`, `symmetry_defect`, `warnings` | Of the total |
| `sets` | For each spin the new frozen and active occupied orbitals over AOs; ROHF: semicanonical ones |

`EvaluatorSettings` gets the function (absent for Hartree–Fock) and an optional `gradient_noise`. The evaluator keeps `sets` with the orbitals it keeps already, under the number of the evaluation and with the same rule of release: the start of the latest call and the latest evaluation. If a trial is refused, the next start is the accepted point again and with it **its** sets.
`scf_gradient` knows of the sets only that they divide the occupied space; it knows no type of `posthf`. The function itself is in `apps/common`: it calls [`mp2_gradient_run`](#mp2-gradient-program) of part D with order one and adapts the types. The executable calls it for point 1 and hands its result over as `FirstEvaluation`, which gets the member `sets`; `evaluate` calls it for all later points. Without a function the present code runs, unchanged line for line.
For this adapter `RelaxedDensities` also returns the sum of the absolute values of the single terms of `energy_correction`, accumulated when the correction is formed: $\sum\lvert2z_{ai}f_{ai}\rvert$ for RHF with its spin-summed multiplier, the sum over both spins for UHF, and $\sum\lvert2z_{rp}g_{rp}\rvert$ in the common orbitals for ROHF. It is zero without unknowns. `mp2_gradient_run` passes this internal number on for $S$; it is no new output member.

**Order at a later point:**

1. Molecule, basis, integrals, overlap reduction; retained rank as today.
2. Guess carried as today. For each spin with frozen and active orbitals both sets carried in **one** call `carry_orbitals(..., closed = 0)`. Loss of rank is the error of today, before the SCF.
3. SCF.
4. In the function: checks of the reference and the new cut as in [part D](#mp2-gradient-errors), steps 6 and 7; then the mixing [`PTH-EQ-002`](../formulation/gradients/correlated-paths.md#pth-eq-002) for each spin, **before** any amplitude; then the steps 8 to 12.
5. `continuity` of the whole occupied spaces as today, returned to `optimization` or `frequencies`.

`scf_gradient::core_mixing(F, A, S, carried)` returns the measure, from the eigenvalues of $M^{T}M$ as `smallest_overlap` does; it resolves $\mu$ to about $e^{1/2}$ near zero, far finer than its limit. The test itself is a comparison of numbers in one place: above $1/\sqrt2$ is an exchange, equality is none. For a molecule at the mathematical limit rounding can decide.

<a id="made-with-the-code-e"></a>
*Made with the code of step 1* (2026-12-29). What the text above leaves open; no number that it fixes was changed:

- *Places.* [`path_method.hpp`](../../modules/scf_gradient/include/mahoqc/scf_gradient/path_method.hpp) has the types, `carry_sets`, `core_mixing`, the decision `core_exchanged` and its error `require_no_exchange`, and `occupied_continuity`, the number $c$ that the evaluator returns, with a method and without one. [`mp2_path.hpp`](../../apps/common/mp2_path.hpp) has the function, made by `mp2_path_method`, the store, $S$, the columns of the sets, the noise and the plan for displaced points. It depends on nothing of the SCF driver. (Since M11, part F, what does not know MP2 is in [`correlated_path.hpp`](../../apps/common/correlated_path.hpp), [shared with coupled cluster](cc-gradients.md#part-f-clarified).)
- *Entries.* `sets` and `carried` have one entry for RHF and two otherwise. The diagnostics and the test of an exchange get the number of RHF for both spins.
- *What must come together.* A function, its `gradient_noise` and the `sets` of the first evaluation: one of them without the others is an `internal_error` when the evaluator is made. So are sets that do not divide the occupied orbitals of their spin, there and after each call.
- *Record of the evaluator.* `EvaluationRecord::gradient` is absent with a method, so that no Hartree–Fock gradient can be printed as that of the total. The store has the gradient of the run with all its terms.
- *Where the exchange is tested.* `mp2_gradient_run` takes one more argument, a function that it calls after it has accepted its plan and before the energy. At a later point it tests the exchange, at evaluation 1 the plan of the displaced points if the caller asks for this. `mahoqc-mp2-gradient` hands over nothing.
- *Mixing.* The smaller one of $M^{T}M$ and $MM^{T}$ is diagonalized; both have the same largest eigenvalue. The comparison is $\mu>1/\sqrt2$ in the working type, with the constant formed as `optimization` and `frequencies` form theirs.
- *Noise.* $\tau_{\mathrm S}$ and $\tau_{\mathrm R}$ in $\varepsilon_g$ are those that are applied, the smaller ones of the requested values and the defaults, because a run whose residuals are above them ends with an error.
- *Sum of the magnitudes.* `correction_magnitude` of `RelaxedDensities` is the one number there that is not refused if it is not finite; `mahoqc-mp2-gradient` does not read it and keeps its errors. The function of the path refuses an $S$ that is not finite, before it stores anything: `numerical_failure`, null location, "MP2 path: nonfinite scale of the energy". `optimization` would report it as a nonfinite energy or gradient, `frequencies` as a nonfinite quantity.
- *Warnings of the function:* those of the gradient of the total, then the two texts for a path. The sentence on stability and the two warnings for ROHF are the same at every point and are left to the programs.
- *A method that is absent* leaves a few tests for it in the Hartree–Fock path and no call: no sets are carried, and SCF, gradient and $c$ are what they were.
- *Errors of the function* have no prefix. `optimization` and `frequencies` put theirs before those of evaluation 2 and later; that of evaluation 1 belongs to the program.
- *An error ends the run.* Nothing is rolled back: the evaluator has used up a number, and an error that comes after the function, from the evaluator or its caller, leaves a row and a complete run of an evaluation that was not completed. Neither the evaluator nor the store may be used for another evaluation. Both executables end with any error.
- *Store.* A row is added when the function has succeeded. References to the rows hold until the next call, a pointer to a complete run until a call releases this run. An evaluation out of order, or one whose start is not kept, is an `internal_error`. The complete runs hold matrices only; the function refuses a run with matrices of order two, which would keep amplitudes.

<a id="path-events"></a>
### Three events

| Event | Measure | Optimizer | Frequencies |
| --- | --- | --- | --- |
| The whole occupied space changed | `continuity` $c<1/\sqrt2$ | Warning, as today | Error, as today |
| Frozen and active orbitals were exchanged | $\mu>1/\sqrt2$ for any spin | **Error** | **Error** |
| SCF, reference, response or density check failed | Their own errors | Error | Error |

The second row is an owner decision. The error is `numerical_failure`, null location: "Frozen and active orbitals of spin *alpha* were exchanged (overlap *v* above 1/sqrt(2))", with the prefix of the evaluation. Equality passes. If the first two events happen together the exchange is reported, since it is found first. The largest value over the spins is not the text: the message names the first spin above the limit, alpha before beta. For RHF, where both spins have the same measure, it names alpha (clarified on 2026-12-29, before any C++ code of part E). Without a cut in a spin, no orbital frozen or all of them, there is no such measure and no such error.
The frozen set is chosen by energy at **each** geometry; its columns need not be the first ones with symmetry and the sets of the spins may differ. The checks find large changes between a point and its start. They do not find a drift over many steps or every change of the branch, and a value above the limit is no proof of anything but itself.

<a id="path-noise"></a>
### Noise and resolution

- $\varepsilon_g=c_{\mathrm S}\tau_{\mathrm S}+c_{\mathrm R}\tau_{\mathrm R}$, the [scale of part B](#gradient-noise) with the constants of part C, takes the place of $\tau_{\mathrm S}$ in **four** places, for MP2 alone: `make_optimization_provider` and `make_frequencies_provider`, which hand over `orbital_gradient` today; in `apps/optimize` the floor to which a default force threshold is raised and the refusal of a requested one below it. Its echo shows the raised value. A forgotten place is not found by the run itself in general: with $\tau_{\mathrm S}$ left in `make_optimization_provider` and the floors raised, the consistency test of `optimization` only gets easier, and that module does not use the number again; the opposite mistake stops it with an internal inconsistency; in `make_frequencies_provider` the gates get the wrong scale. Each place is therefore [tested for itself](../verification/mp2-gradients.md#gate-tests).
- $\varepsilon_E=16e\max(1,S)$ keeps its form and its factor, with the $S$ above. It covers rounding. By [`PTH-EQ-005`](../formulation/gradients/correlated-paths.md#pth-eq-005) the gates of `frequencies` pass, to the orders retained there, if the errors of the energies do not exceed $2\varepsilon_E$, those of the gradients $2\varepsilon_g$ and $\lvert E''''\rvert$ not $3K_4$. This is sufficient and not necessary; the first condition is the reason why $E_{\mathrm{rc}}$ and not $E_{\mathrm{raw}}$ is compared. The conditions on the errors [are to be tested](../verification/mp2-gradients.md#budgets-e) for ordinary molecules at the default thresholds. They are not promised near a singular response matrix, where a gate can refuse a correct run.
- No gate, factor or threshold of M5 is changed. The finite-difference step stays; its balance rests on a gradient noise of the order $e^{3/4}$, which holds for $\varepsilon_g$ too.

<a id="path-states"></a>
### Start states and symmetry

Orbitals start as in M5; the response equation starts from zero at every point, so that a point does not depend on the multipliers of another. Optimization: the working group and its action are fixed, the MP2 reference takes the adaptation of each geometry, and a descent at a later geometry is an error, as today. Frequencies: displaced points run **without** symmetry, reference included as the input says; the energy of the reference then leaves out integrals that vanish by symmetry and those of the displaced points do not, a difference of rounding.

**Memory.** The [contract](#memory) holds for each evaluation. No amplitude, integral over orbitals or weight of rank three or four survives one; the AO integrals of the reference point belong to the driver, live as long as today and are not counted, as before.
In `mahoqc-frequencies` step 7 of the [order of part D](#mp2-gradient-errors) at the reference forms two plans, after rank, shells and the core are known and **before any amplitude**: its own, and the minimum for the same counts without symmetry, which is what the displaced points need. The own plan is tested first. Either refusal is `invalid_input` at `mp2.memory_mib` with the prefix "Evaluation 1 (reference): ", phase and least number of bytes; the second one adds "for the displaced points, which run without symmetry". If the reference runs without symmetry both are the same.

<a id="path-records"></a>
### Diagnostics of every point

The evaluator releases records, and the adapter of `frequencies` copies a fixed list of members. An object of `apps/common` therefore keeps a few numbers for **every** evaluation under its number: SCF total, $E_{\mathrm{raw}}$, $E_{\mathrm{rc}}-E_{\mathrm{raw}}$, $r_{\mathrm F}$, steps, residual checks and residual of the response, largest multiplier, both observations, $\mu$ of each spin or none.
There is **one** such object for a run. The executable, the function at point 1 and every copy of the function that a provider holds share its ownership; a copy of the function does not copy the store.

The complete record of part D, order one, is kept for the start of the latest call and the latest evaluation, by `number` and `start` of the call and with the rule of the evaluator, so that the final point of an optimization can be printed. The final record, its thresholds, its warnings of the gradient and its energy resolution are those of the final **accepted** evaluation, which can be evaluation 1, and for frequencies those of the reference, not of a displaced point.
What may grow with the number of evaluations are these numbers, the rows and the trajectory. The number of matrices kept does not.

### Input

| Key, in `mahoqc-optimize` and `mahoqc-frequencies` | Type, default | Allowed, conflicts |
| --- | --- | --- |
| `method.correlation` | String, `"none"` | `"none"`, `"mp2"`; with `rhf`, `uhf` and `rohf`. Every other program that reads `method` refuses the key as unknown. `mahoqc-system` and `mahoqc-integrals` hand `method` through unread, as before, and `mahoqc-symmetry` refuses the whole section, as before |
| `mp2` | Object as in [part D](#mp2-gradient-program) | Only with `"mp2"`; otherwise an unknown key, with the message of today |
| `mp2_gradient.max_iterations` | As in part D | Only with `"mp2"` |
| `mp2_gradient.density` | | Refused, `invalid_input` at this key: matrices belong to one geometry, and `mahoqc-mp2-gradient` gives them at the final one |
| `numerics.thresholds.mp2_response` | As in part D | Only with `"mp2"` |

`max_force` and `rms_force` must be at least $\varepsilon_g$; the message of the refusal names the gradient noise and its value. Schema versions stay, all additions are optional. Restart sources are those of M5; an output of these programs is none.

*Echo.* `correlation` stands in the echo only if it was given. With `"mp2"` the echo holds both integers of `mp2`, `mp2_gradient` with `max_iterations` **alone** and `mp2_response`, defaults filled in as in part D. `density` is never inserted, because the same program would refuse its own echo. Without correlation none of these members appears. The method section of the echo is written anew by the driver and has to keep the key.

*Which keys are allowed* depends on a value of the document here. The list of sections and that of the threshold names are used **twice**, when the settings are read and when the input is read, and both reads come before `method.name` is looked at. The driver therefore gets, for these two executables only, a function that finds `method.correlation` in the document and returns both lists. It decides nothing else: only an object `method` with the string `"mp2"` at `correlation` selects the longer lists, everything else the lists of today. The value is checked later, in its place of the [order](#path-errors).
Every input without the key gives then the error of today, with text and location: `mp2` and `mp2_response` are unknown keys and no wrong types. All other executables keep fixed lists. The harness learns [both programs](../../tools/mahoqc_regression/tree.py): the sets of keys, the defaults, the additional thresholds, nulls, the raised floors of the forces.

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf", "correlation": "mp2"},
  "mp2": {"frozen_core": 1},
  "optimization": {"max_iterations": 50},
  "numerics": {"scalar_type": "binary64"}
}
```

<a id="path-output"></a>
### Output with `"mp2"`

Every member of M5 stays in its place. Added are:

| Program, member | Content |
| --- | --- |
| Optimize, `iterations[]` | `energy` and `energy_change` are those of $E_{\mathrm{rc}}$. New last member `mp2`: `scf_total`, `total` ($E_{\mathrm{raw}}$), `energy_correction`, `response_iterations`, `response_residual`, `negative_curvature_observed`, `near_singular_observed`, `frozen_active_mixing` with `alpha`, `beta` (equal for RHF), null in row 1 and for a spin without a cut. Energies and the correction in hartree, the residual in hartree, the mixing `dimensionless` |
| Optimize, `final_energy` | The members of M5, energies of the determinant; then `mp2_total` ($E_{\mathrm{raw}}$, the number of `mahoqc-mp2`) and `mp2_corrected` ($E_{\mathrm{rc}}$, that of the last accepted row) |
| Optimize, `final_gradient` | Of the total |
| Optimize, before `final_scf` | `final_mp2`: the member `mp2` of part D. `final_mp2_gradient`: its member `mp2_gradient`, order one, with `gradient_terms` as an additional last member. `density.frame` names quantities of `final_scf` |
| Frequencies, `reference` | `energy` with the same two additions, `gradient` of the total, then `mp2` and `mp2_gradient` as for the final point. `density.frame` is null: this program writes no coefficients |
| Frequencies, `displacements` | New last member `mp2`: `total_response_iterations`, `max_response_residual`, `max_multiplier`, `max_energy_correction` (magnitude), `max_condition_residual`, `max_frozen_active_mixing`, `negative_curvature_points`, `near_singular_points` (counts), all without evaluation 1. Residuals and energies in hartree, multiplier and mixing `dimensionless`. `max_frozen_active_mixing` is the largest value over points **and** the spins that have a cut, null if no spin has one |
| `thresholds` | Those of part D after the SCF keys, hartree or `dimensionless` as there; `gradient_noise` ($\varepsilon_g$, hartree/bohr); `energy_resolution` as today with the new $S$. All are those of the final accepted point or of the reference |

`scf_iterations` stays the number of SCF iterations. The trajectory, Hessian and spectrum have the form of M5.

**Warnings** are collected from all evaluations, equal texts once, in order of first appearance. The sentence on stability has no numbers and appears once. The texts of M5 on net force, torque and dropped modes contain numbers and stay as they are, so that different values give different warnings.
The two texts on the [observations](#response-outcomes) speak of one determinant. Collected over displaced points and refused trials they would say too much about the final one. On a path they are replaced by:

- "Negative curvature was observed in the response equation at one or more evaluations. Inspect the flags of the final or reference point separately; optimization lists the flags by row and frequencies counts the observations at displaced points. Stability was not tested."
- "The response appears nearly singular at one or more evaluations. Relaxed density matrices and natural occupations may be nonunique or inaccurate there. A small residual does not establish the accuracy of the forces."

The run goes on, by owner decision. Even the flag of the final point is an observation and no test of stability.

<a id="path-errors"></a>
### Errors

| Condition, in this order | Kind and location |
| --- | --- |
| `mp2`, `mp2_gradient` that are no objects, with `"mp2"` only; `method.correlation` not one of its values; with `"mp2"` the keys of `mp2`, `mp2_gradient`, `mp2_response` in the order of part D; then the sections of M5 | `invalid_input` at the key |
| `max_force`, `rms_force` below $\varepsilon_g$ | `invalid_input` at the key |
| Point 1: an SCF that has not converged, by the existing hook, and errors of the one call of the function with MP2, its reference, planning and gradient included. Other errors of the driver and of the guess keep their present treatment | As part D, prefix "Evaluation 1 (initial point): " or "(reference)"; the location is kept, for example `mp2.frozen_core`. Today the driver sets it for an SCF that has not converged, and the extension for the gradient. The extension sets it in the same way around the one call of the function with MP2, and nowhere else, so that no error of the input gets it and none gets it twice |
| At a later point: integrals, rank, SCF as today; steps 6 and 7 of part D; exchange; steps 8 to 12 of part D | As part D with the prefix of M5, for example "Evaluation 6 (coordinate 2 +h): ". A core that cannot be separated at a later geometry keeps `mp2.frozen_core`, because another count can help |
| Branch checks, trust radius, iteration limit, analysis | As M5 |

Exit status 1 and no partial result. A run that ends because of an exchange names the point and the spin. What the user can do belongs to the manual: another number of frozen orbitals, another start.

<a id="made-with-the-programs-e"></a>
*Made with the code of step 2* (2026-12-29). What the text above leaves open; no number, text or order that it fixes was changed:

- *Places.* [`mp2_path_program.hpp`](../../apps/common/mp2_path_program.hpp) has what both programs share: the choice of the key lists, the check of `method.correlation`, the controls, evaluation 1 with its prefix, the records of one complete run (since M11, part F, the general half is in [`path_program.hpp`](../../apps/common/path_program.hpp)). [`mp2_gradient_report.hpp`](../../apps/common/mp2_gradient_report.hpp) writes `mp2_gradient`, `gradient_terms` and their thresholds for these two and for `mahoqc-mp2-gradient`, whose code it was.
- *Hooks of the driver.* An extension can have `accepted_keys(document)`, which returns both lists and is asked at both reads, and `check_method_keys(method)`, which takes the place of the fixed list there. All other programs have neither. `correlation` is checked directly after the keys of `method`, before `max_iterations` and `guess`, and stands in the echo after `name`.
- *Sections.* The list has `mp2`, `mp2_gradient` and then the section of M5, so that sections that are no objects are reported in the order of the table of errors.
- *`mp2_gradient.density`* is refused in the place that it has in part D, after the unknown keys and `max_iterations`: "Density matrices belong to one geometry; mahoqc-mp2-gradient gives them".
- *Order of members.* In `reference` of the frequencies `mp2` and `mp2_gradient` stand after `gradient`, before `symmetry`. In `thresholds` the keys of M5 follow those of the SCF as before; then those of `mp2` and of the gradient as in part D, `gradient_noise` and `energy_resolution`.
- *`frozen_active_mixing`* is always an object with `alpha` and `beta`; in row 1 both are null.
- *Warnings.* The sentence on stability and the two for ROHF enter the warnings of evaluation 1 where `mahoqc-mp2-gradient` has them: those for ROHF first; for RHF and UHF after the warnings of the gradient and before the observations. Both modules then collect the distinct texts as without MP2. What an optimization adds for the final SCF stands at the end, as in M5.
- *Dropped modes and gap* of the reference, on which two warnings of `mahoqc-frequencies` rest, are those of the total, the same numbers as for the determinant.
- *Before any file.* `mp2` and `mp2_gradient` of the final point or the reference are made before the copy of the guess is written, so that a number in them that cannot be written leaves no file. The rows, the energies and `displacements.mp2` are formed while the results are written, like those of M5; their numbers were tested as finite in their evaluation. As in M5 a failure of writing after the first complete file leaves that file.
- *Point 1 of an optimization with symmetry off.* The group that detection found is not handed over, as at later points. `mahoqc-mp2-gradient` hands it over for `symmetry_defect`, which neither program prints there.
- *Observer.* `check_pair` of `frequencies` has a macro directly after both ratios, empty in the library, whose object code is byte for byte what it was. The [test of the gates](../verification/mp2-gradients.md#synthetic-gates) compiles the source with it.

<a id="paths-manual"></a>
### What the manual pages must state

Both pages change with the code. Besides the keys, members, messages and links to the equations: that `iterations[].energy` and `mp2_corrected` are the energies that are compared, while `mp2_total` is the number of `mahoqc-mp2`, and that both differ by the printed correction; that `final_energy.total` stays the energy of the determinant; what an exchange of frozen orbitals is and why it stops the run; that a slow drift and many changes of the branch are not found; that with ROHF a displaced point can fall to a solution of lower symmetry;
that the warning on negative curvature can come from a displaced point or a refused trial, that only the flag of the reference or final point speaks of that determinant, and that neither is a test of stability; that near a singular response matrix a gate can refuse a correct run and a passed gate proves nothing; the cost, $6N_{\mathrm{nuc}}+1$ MP2 gradients.

<a id="choices-e"></a>
**Choices without a literature source:** the measure of the exchange and its limit, the interface of the function, the place of the records, names of members and texts, the form of $S$, starting the response from zero, refusing `density`, the texts of the two warnings on a path.
