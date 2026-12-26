# MP2 gradients: reference, densities and response

M10. Proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; **nothing here is implemented**, acceptance by the owner open. The [scope](../notes/mp2/m10-mp2-gradients-notes.md#scope) and the
[parts](../../ROADMAP.md#m10-parts) are fixed by the owner decisions of 2026-12-26. This document holds the designs of part A, of [part B](#response) for RHF and UHF and, added on 2026-12-27 and reviewed and corrected in the same way, of [part B2](#rohf-response) for ROHF. Mathematics: [densities](../formulation/mp2/mp2-densities.md), [response](../formulation/gradients/orbital-response.md) and [that of ROHF](../formulation/gradients/rohf-response.md), [energy](../formulation/mp2/mp2.md). Acceptance: [plan](../verification/mp2-gradients.md).

Parts A, B and B2 are library code. From part A on `mp2`, and with it the existing programs, uses the [common reference](#spin-reference). From the end of part A0 until part D no executable asks for MP2 densities or an MP2 response, no input key or output member is new, and **every output of every existing program stays bit-identical**.

<a id="modules"></a>
## Modules

| Module | M10 content | Part |
| --- | --- | --- |
| `posthf` (extended) | [Common reference](#spin-reference); amplitudes, $D^{(0)}$, $\Theta$; memory plan | A |
| `linalg` (extended) | [Linear solver for symmetric systems](linear-algebra.md#symmetric-solver) | B |
| `scf` (extended) | Two-electron part of the Fock matrices alone | B |
| `response_gradient` (new, layer 4; name provisional) | Independent of the method: from $D^{(0)}$ and $\Theta$ to the relaxed density, the energy-weighted density and later the gradient | B, B2 for ROHF, later C |
| `scf_gradient` (extended) | Contraction of given densities with the derivative integrals; evaluator with a method | C, E |
| `rdm` (unchanged container) | Filled with MP2 matrices | D |

`response_gradient` must not know MP2: it takes views and names no type of `posthf`, `cc`, `ci` or `rdm`. The parts meet in the executables, where a function of `apps/common` calls `posthf` and passes its result on. That `cc` depends on `posthf` already is no reason to put the common part there.

<a id="spin-reference"></a>
## Common reference

`posthf::SpinReference<Real>`, for RHF, UHF and ROHF. This answers the question that [part A0](mp2.md#open-shell-reference) left open: one type serves all three. It owns its matrices and does not depend on the SCF result after its construction. The AO integrals are not in it.

| Member | Content |
| --- | --- |
| `method`, `spin_summed` | The reference; whether RHF is treated with one set of orbitals |
| `common` | Orbitals of the SCF. ROHF: one set with the class counts $n_{\mathrm c},n_{\mathrm o},n_{\mathrm v}$; RHF: one set; UHF: that of each spin |
| Per spin: `rotation` | $U^{\sigma}$ with $C^{\sigma}=CU^{\sigma}$, over all retained orbitals. The identity for RHF and UHF, then stored as empty |
| Per spin: `coefficients`, `energies`, `labels` | **All** retained orbitals, frozen ones as separate columns with their energies. The frozen–active multipliers of part B need each frozen orbital, not only the space |
| Per spin: `fock` | $f^{\sigma}=C^{\sigma T}F^{\sigma}C^{\sigma}$, all blocks as computed, nothing set to zero |
| Per spin: `density`, `fock_ao` | $P^{\sigma}$ as the SCF saved it (RHF: half of the total) and the physical $F^{\sigma}$ over AOs that the checks of the energy already build from it, with their choice of compensated sums. Not made again from the final orbitals. Part B needs $F^{\sigma}C^{\sigma}$ with its part outside the retained space, which $f^{\sigma}$ does not contain |
| Per spin: `occupied`, `frozen`, `active` | Number of occupied orbitals; column numbers **in this set**. For ROHF they are semicanonical orbitals and no columns of the coefficient file |
| `measured` | The values that `mp2` reports today: accuracy of the SCF, metric, defects, gaps, limits; among them the gap gate and the limits of the SCF accuracy that were applied |

For ROHF the members of a spin are those of `SemicanonicalSpin` of part A0, moved into the common type.

**One construction.** `make_spin_reference(Mp2Reference const&, frozen_core)` runs the checks of `mp2` on the reference and the core, with their order, limits, texts and locations: for RHF and UHF the [M6 checks](mp2.md#gates) with the limits of the [metric step](mp2.md#metric-step), for ROHF the [steps 1 to 6](mp2.md#rohf-energy) of part A0. `mp2` calls the same function, so that the energy and the densities
cannot use different cores. The arithmetic moves without change. What `mp2` tests before and after stays in `mp2`: the conversion of the memory limit first, then range of the frozen count and reference, then slices, plan, denominators and sums. The builder alone therefore does not produce every error of the energy.
There is **one** frozen count, valid for both spins, as in M6. The frozen columns may differ between the spins, their number may not. The density function reads the column lists and would accept different numbers; only hand-made references of the tests have them, and such a reference does not pass through the builder. `cc` keeps its own order of checks and builds its reference as in part A0; no CC type enters `posthf`.

The orbital energies are those of the SCF (ROHF: of the semicanonical step), as in the energy. The final step of the SCF diagonalizes the physical Fock matrix inside the classes, so $f^{\sigma}-\epsilon^{\sigma}$ is of the size of rounding except between occupied and virtual orbitals. This is used in part B and is tested there.

<a id="densities"></a>
## Amplitudes and densities

`mp2_densities(SpinReference const&, ScfProblem const&, Mp2DensityOptions)` returns `Mp2Densities<Real>`:

| Member | Content |
| --- | --- |
| `spin_summed` | True for RHF: every matrix is summed over the spins and there is one set. Otherwise one set for each spin. The two forms are never mixed |
| `correction` | $D^{(0)}$, $K_{\mathrm r}\times K_{\mathrm r}$ in $C^{\sigma}$, symmetric. Frozen rows and columns are zero. The occupied–virtual block is nonzero for ROHF only |
| `theta` | $\Theta$, $K\times K_{\mathrm r}$ with an AO row, [`MPG-EQ-008`](../formulation/mp2/mp2-densities.md#mpg-eq-008) or [`MPG-EQ-009`](../formulation/mp2/mp2-densities.md#mpg-eq-009). Frozen columns are zero |
| `amplitudes` | Kept on request: $t_{ij}^{ab}$ as a full block over $(i,a,j,b)$, first index fastest; one block of bare $t$ for RHF, $\alpha\alpha$, $\beta\beta$, $\alpha\beta$ otherwise, the last one as computed with a second hole of spin $\beta$. No packing of equal spins, as later steps rotate one index at a time |
| `singles` | ROHF: $t_i^{a\sigma}$ |
| `measured` | Trace of $D^{(0)}$ of each spin, both traces of $\Theta$, the energies from [`MPG-EQ-004`](../formulation/mp2/mp2-densities.md#mpg-eq-004), largest defect of [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005), largest element between different species |

The measured values are returned without a limit of their own. Which of them stop a run is decided with the program in part D, from the measurements of this part.

<a id="schedule"></a>
### Schedule

The AO tensor is resident, as in M6. One second hole $j$ of spin $\tau$ at a time; $O_{\sigma}$, $V_{\sigma}$ are active holes and virtual orbitals. The rank-three arrays live together as stated.

| Step for each $\tau$, $j$ | Result | Size | Products |
| --- | --- | --- | --- |
| 1 | $(j\nu\vert\lambda\kappa)$ | $K^3$ | $K^4$ |
| 2 | $(jb\vert\lambda\kappa)$; then 1 is released | $V_{\tau}K^2$ | $V_{\tau}K^3$ |
| 3, for each $\sigma$ | $(jb\vert\lambda a)$ | $V_{\tau}V_{\sigma}K$ | $V_{\tau}V_{\sigma}K^2$ |
| | $(jb\vert\lambda i)$ | $V_{\tau}O_{\sigma}K$ | $V_{\tau}O_{\sigma}K^2$ |
| | $(jb\vert ia)$ from the first of them | $V_{\tau}O_{\sigma}V_{\sigma}$ | $V_{\tau}V_{\sigma}O_{\sigma}K$ |
| 4 | $t_{ij}^{ab}{}^{\sigma\tau}$ for this $j$, **in place** of $(jb\vert ia)$; then a copy into the kept block, if there is one | none | |
| 5 | Additions to $\Theta^{\sigma}_{\lambda i}$, $\Theta^{\sigma}_{\lambda a}$ and $D^{(0)\sigma}$ | matrices | $V_{\tau}V_{\sigma}O_{\sigma}(2K+O_{\sigma}+V_{\sigma})$ |

- *Step 4 for equal spins.* The exchange integral is the same array with $a$, $b$ exchanged. Each pair $a<b$ is read completely before either element is overwritten; both get the same number with opposite signs, and $a=b$ gives zero. For opposite spins every element is divided alone.
- *Step 4 for the closed shell.* The array holds the bare $t$. Step 5 works for one $b$ at a time with two matrices over $(i,a)$: $t_{ij}^{ab}$ and $\tilde t_{ij}^{ab}=2t_{ij}^{ab}-t_{ij}^{ba}$, the latter formed from the bare array. No second array of rank three exists.
- *Nothing kept.* The steps are the same; only the copy is left out. Every sum is formed from the working array, never from the kept block, so that keeping changes no bit.
- The opposite-spin amplitudes occur twice, once from each spin of $j$, because the sums for $D^{(0)\sigma}$ and $\Theta^{\sigma}$ run over the other spin. Both are always computed. They come from two orders of transformation and need not agree in the last digits; the kept one is that with $j$ of spin $\beta$.
- The whole is of fifth order; closed shells do it once. ROHF costs the same as UHF, since the orbitals of its spins differ. The singles cost $O_{\sigma}V_{\sigma}$ divisions and $O_{\sigma}V_{\sigma}(O_{\sigma}+V_{\sigma})$ products for their part of $D^{(0)\sigma}$.
- Products are formed by `linalg::multiply`. The additions of step 5 are compensated for each element over $j$, in ascending order, alpha before beta. There is no batch, and therefore no number that depends on the memory limit.
- *Range.* As in [M9](cc.md#residual), a product lost to underflow is no error here. A result that is not finite is `numerical_failure` "MP2 densities" with the quantity and the spin.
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
| Response | $t$ only: always below the phase before | B |
| Later phases | Contraction and density matrices of order two; planned with their documents | C, D |

- *Densities phase*, elements: $T+\max_{\tau}\bigl[\max\bigl(K^3+V_{\tau}K^2,\ V_{\tau}K^2+\max_{\sigma}V_{\tau}(V_{\sigma}K+O_{\sigma}K+O_{\sigma}V_{\sigma})\bigr)\bigr]$ with $T=(OV)^2$ for a closed shell and $x_{\alpha}^2+x_{\beta}^2+x_{\alpha}x_{\beta}$, $x_{\sigma}=O_{\sigma}V_{\sigma}$, otherwise; $T=0$ if the amplitudes are not kept. A spin $\tau$ without active holes or virtual orbitals is not run; a maximum over nothing is zero.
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
| Reference, gaps, core | As the energy: [M6](mp2.md#failure-order), [ROHF](mp2.md#rohf-contract) |
| Extent or byte count not representable | `unsupported`, null |
| Memory limit too small, after all required sizes are representable | `invalid_input` at `mp2.memory_mib` |
| Amplitude, $D^{(0)}$ or $\Theta$ not finite | `numerical_failure`, null |
| Shapes that do not fit together | `internal_error` |

No warning is new. The [warnings for ROHF](mp2.md#rohf-contract) stay with the energy.

<a id="choices-a"></a>
**Choices without a literature source:** names and members of the types, storage of $t$, the schedule and its order of sums, the exemption from the range rule, the phases of the memory plan. They follow from the rules of M6 and M9 or from the equations and are to be tested as such.

<a id="response"></a>
## Response (part B, RHF and UHF)

Mathematics: [orbital response](../formulation/gradients/orbital-response.md). Added on 2026-12-26, reviewed by a second and corrected after a judgement by a third; not implemented. ROHF is added by [part B2](#rohf-response); until then it is refused with `internal_error`, which no program can reach.

<a id="response-interfaces"></a>
### Interfaces of `response_gradient`

The module depends on `core`, `linalg`, `scf` and `symmetry` in part B, later also on `integrals`, `basis`, `system` and `scf_gradient` for the contraction, and on none of `posthf`, `cc`, `ci`, `rdm`, `optimization`, `frequencies`. It takes **borrowed views**, which the caller fills from [`SpinReference`](#spin-reference) and [`Mp2Densities`](#densities); their owners stay alive during the call.

| View | Content |
| --- | --- |
| `ResponseOrbitals<Real>` | The method, `rhf` or `uhf`, given explicitly; one set of orbitals or two must fit to it. Per spin $C^{\sigma}$, $\epsilon^{\sigma}$, $f^{\sigma}$ and, over AOs, the saved $P^{\sigma}$ and $F^{\sigma}$ of the [common reference](#spin-reference); column numbers of the frozen and the active orbitals; number of occupied orbitals; labels. The gap gate that the reference applied, and the limit $\tau_{\mathrm S}$ of the orbital gradient that it applied. Places for the common orbitals, their class counts and the rotation $U^{\sigma}$ exist for part B2 and are empty here |
| `CorrelationDensities<Real>` | $D^{(0)}$ in $C^{\sigma}$, $\Theta$ with an AO row, and whether they are summed over the spins (RHF, one set) or given for each spin (UHF). A set of the other form is `internal_error` |
| `scf::ScfProblem<Real>` | AO integrals of the SCF, for the Fock builds |
| `scf::Orthogonalization<Real>`, group data | Retained frame and dropped modes, adaptation; made **once** for a point and handed on, so that the dropped modes, species and metric limit are the same everywhere |
| `ResponseOptions<Real>` | Threshold, iteration limit, compensated sums or not in the Fock builds: as in the SCF of the run, that is compensated with symmetry |

| `RelaxedDensities<Real>` | Content |
| --- | --- |
| `relaxed` | $D$ for each set, in $C^{\sigma}$ |
| `relaxed_ao`, `energy_weighted` | $D^{\sigma}$ over AOs; $\Omega$, [`RSP-EQ-007`](../formulation/gradients/orbital-response.md#rsp-eq-007), [`RSP-EQ-010`](../formulation/gradients/orbital-response.md#rsp-eq-010) |
| `truncation_matrix` | $\mathcal M$ of [`RSP-EQ-008`](../formulation/gradients/orbital-response.md#rsp-eq-008), only if a mode was dropped |
| `energy_correction` | $2\sum zf$, [`RSP-EQ-011`](../formulation/gradients/orbital-response.md#rsp-eq-011) |
| `response` | Iterations, residual checks, recomputed residual $s_z$, largest multiplier, the two observations |
| `measured` | $r_{\mathrm F}$; largest $f^{\sigma}-\epsilon^{\sigma}$ inside the spaces; largest element of $\mathcal X-\mathcal X^{T}$ and of its difference from [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111); largest elements between inequivalent species of $D$ and $\Omega$ |

*Why $F^{\sigma}$ over AOs.* [`RSP-EQ-002`](../formulation/gradients/orbital-response.md#rsp-eq-002) and [`RSP-EQ-008`](../formulation/gradients/orbital-response.md#rsp-eq-008) need $F^{\sigma}C^{\sigma}$ with its part outside the retained space. Two matrices $F^{\sigma}$ that differ only in the coupling of retained and dropped modes have the same $f^{\sigma}$ but can give different $\mathcal M$.
The matrix is the one that the checks of the reference have built already from the densities that the SCF saved. These were formed before the last rotation inside the classes and may differ from $C_{\mathrm{occ}}C_{\mathrm{occ}}^{T}$ by rounding. No further Fock build is needed.

A later evaluation at another geometry is given problem, basis, SCF result, **adaptation and catalogue** by reference. The adaptation is a local object of the evaluator that must not move, so the call must finish before it ends.

### Steps

1. Frozen–active multipliers, [`RSP-EQ-003`](../formulation/gradients/orbital-response.md#rsp-eq-003). $\epsilon_i-\epsilon_m$ is at least the gap at the cut, which the reference has already tested; the test is repeated with the same gate on $\epsilon_i-\epsilon_m$ itself, not on the divisor, which is twice as large.
2. $G[D']$ by one Fock build, then $\mathbf y$. All occupied orbitals, frozen ones included.
3. Solution by the [symmetric solver](linear-algebra.md#symmetric-solver) from zero. RHF: one spin-summed vector and [`RSP-EQ-006`](../formulation/gradients/orbital-response.md#rsp-eq-006); UHF: one vector with alpha first, then beta, $i$ outer, $a$ fastest.
4. $D$, $G[D]$ by one more build, $\mathcal X$ with its AO row, $\Omega$, $\mathcal M$, the correction.

**Fock build.** `scf` gets a public function for the two-electron part alone, for any symmetric pair of densities. $h+G-h$ from the existing one would lose digits for small densities, as the vectors of the iteration are. It uses the same private contraction, with the choice of compensated sums as an argument; `spin_fock` is unchanged, bit for bit.

**Symmetry.** No blocking (owner decision). Matrices over AOs have no species. For the measurement they are taken to the orbitals: $C^{T}SD^{\mathrm{AO}}SC$ and $C^{T}S\Omega SC$, both being of the form $C(\cdots)C^{T}$; $C^{T}\Omega C$ would be wrong. The products with $S$ are the accurate ones of the [metric step](linear-algebra.md#metric-orthonormality).

<a id="response-solver"></a>
### Solver settings

- *Preconditioner.* $M$ is diagonal: $\max(|\epsilon_a-\epsilon_i|,m_0)$ with $m_0=0.1$ hartree, provisional, calibrated in this part. It changes the number of steps and which solution is returned for a singular matrix, not the accuracy that is asked for.
- *Threshold.* `mp2_response`, default $8e^{3/4}$ hartree like the orbital gradient, provisional until the calibration. $\tau_{\mathrm R}$ is the **smaller** of the requested value and the default, $\tau_{\mathrm S}$ likewise for the orbital gradient. A looser input does not loosen a test: the run passes if the iteration went below $\tau_{\mathrm R}$ anyway, and ends in an error if not.
- *Iteration limit.* 100, provisional, an option of the library here and an input key in part D.
- *Resolution of the observations.* $\tau_{\mathrm S}/m_0$. This is a **policy** and not the accuracy of $\mathbf A$. At fixed $M$ an error $E$ of $\mathbf A$ moves an eigenvalue of the preconditioned matrix by at most $\lVert E\rVert_2/m_0$; that $\lVert E\rVert_2\le\tau_{\mathrm S}$ does not follow, since $\tau_{\mathrm S}$ limits the largest element of a commutator in another frame, and $M$ changes with the orbitals.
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

Order of errors in this part: (1) shapes or a wrong form, `internal_error`; (2) data that are not finite, options and gates included, `numerical_failure`; (3) gap between retained and dropped modes below the [gate of M5](gradients.md#gradient), `numerical_failure`; (4) $\epsilon_i-\epsilon_m$ not above the gate of the reference, `internal_error`, since the reference has tested it; (5) the solver, table above; (6) any returned quantity not finite, `numerical_failure`: $D$ in orbitals and over AOs, $\mathcal X$, $\Omega$, $\mathcal M$, the energy correction and the measured values. A sum of products can overflow although all factors are finite. No partial result. Empty sets of rotations give no unknowns, zero iterations and no error.

**What a run may claim.** The residual of the equation, recomputed. Not: an error of $\mathbf z$ or of the forces, uniqueness, regularity of $\mathbf A$, a minimum of the SCF energy, or that the branch has a derivative. The derivative at a saddle point is a correct derivative of that branch if $\mathbf A$ is regular and the residuals are small.

<a id="gradient-noise"></a>
### Scale of the noise

Later parts need a scale for the error of the derivative. Its form, with constants that are calibrated in part C, when derivatives exist: $\varepsilon_g=c_{\mathrm S}\tau_{\mathrm S}+c_{\mathrm R}\tau_{\mathrm R}$ in hartree/bohr, $c_{\mathrm S}=c_{\mathrm R}=1/\mathrm{bohr}$ at first. It is a scale for gates, **not a bound**: a residual vector $\boldsymbol\sigma$ of the response equation changes the derivative along $x$ by $-2\,\mathbf g_x^{T}\mathbf A^{-1}\boldsymbol\sigma$, and the SCF residual enters with further inverses.
The constants come from ordinary molecules. Nearly singular cases are reported apart and are not fitted, since a constant that covers them would make the gates of the optimizer and of the Hessian useless.

### Memory and cost

The response phase holds $t$ if it is kept, and matrices. Matrices and the vectors of the solver are not counted, as in M6. One step costs one Fock build of order $K^4$ from the resident tensor and matrix products.

<a id="choices-b"></a>
**Choices without a literature source:** the module boundary and the views, $m_0$, the resolution, thresholds, texts and their order, the convention for $\Omega$ at a residual. The last one is chosen for two exact properties stated in the [formulation](../formulation/gradients/orbital-response.md#rsp-eq-007).

<a id="rohf-response"></a>
## Response of ROHF (part B2)

Mathematics: [response of an ROHF determinant](../formulation/gradients/rohf-response.md). Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; not implemented. Everything of [part B](#response) holds that is not replaced here: modules, solver, thresholds, outcomes, warnings and their texts, memory. No program calls this part before part D.

**Interface.** The same function and views. For `rohf` the places that part B leaves empty are filled:

| Member of `ResponseOrbitals` | Content for ROHF |
| --- | --- |
| Common orbitals, class counts, labels | $C$ of the SCF, $n_{\mathrm c},n_{\mathrm o},n_{\mathrm v}$, species of its columns. $n_{\mathrm o}=0$ is allowed and is **not** handed to RHF |
| Per spin | $U^{\sigma}$, $C^{\sigma}$, $\epsilon^{\sigma}$, $f^{\sigma}$, $P^{\sigma}$, $F^{\sigma}$ over AOs, frozen and active columns of $C^{\sigma}$, as in the [common reference](#spin-reference) |

The densities are given for each spin. The occupied–virtual block of $D^{(0)}$ brings the singles, so that no amplitude is handed over. The result has the members of `RelaxedDensities`, $D^{\sigma}$ in $C^{\sigma}$. $\Omega$ and $\mathcal M$ are sums over the spins, as before.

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

**Measured values.** $r_{\mathrm F}=\max|g_{rp}|$, not the largest $f_{ia}$; the largest element of $\sum_{\sigma}(\check{\mathcal X}^{\sigma}-\check{\mathcal X}^{\sigma T})$ and of its difference from [`RSP-EQ-118`](../derivations/gradients/rohf-response.md#rsp-eq-118); for each spin the largest antisymmetric element of $\Theta+2fD'$ inside the occupied and inside the virtual space.
Elements between inequivalent species as in part B, with the labels of the common orbitals and $C^{T}SD^{\mathrm{AO}}SC$.

**Errors**, in the places of the order of part B: (1) class counts that do not fit to the occupied numbers of the spins or to $C$, a missing $U^{\sigma}$, or densities summed over the spins: `internal_error`; (4) the gate of each spin, alpha first. No new text for a user. Empty classes and empty sets of rotations are legal; without unknowns $\mathbf z$ is empty.

The warning on negative curvature is more likely than for UHF: symmetric ROHF solutions of some radicals are known to be saddle points ([numbers](../notes/mp2/m10-mp2-gradients-notes.md#gradient-drafting)). The derivative is then that of this branch. Whether an SCF at a displaced geometry stays on the branch is a matter of part E.

<a id="choices-b2"></a>
**Choices without a literature source:** the projection [`RSP-EQ-015`](../formulation/gradients/rohf-response.md#rsp-eq-015), the preconditioner, the order of the unknowns, that a closed shell keeps these equations. The scheme "response in the common orbitals, integrals over AOs" follows from the equations and the Fock build of part B. [Lauderdale et al.](../references/bibliography.md#lauderdale-1992), p. 6611, and [Watts et al.](../references/bibliography.md#watts-1993), p. 8725, describe procedures that change between both sets of orbitals in each step; they were read and are not used.

<a id="later-parts"></a>
## What later parts add

| Part | On this basis | Not decided here |
| --- | --- | --- |
| C | $D$, $\Omega$, $\mathcal M$ and the amplitudes are contracted with derivative integrals; further phases of the memory plan | The form of the two-particle weights and the interface of `scf_gradient` |
| D | Input keys, output members, density matrices of order two | All names and limits of outputs |
| E | $E_{\mathrm{rc}}$ and $\varepsilon_g$ in the optimizer and the Hessian; exchange of frozen orbitals | The interface of the evaluator |
