# MP2 gradients: reference, densities, response and program

M10. Proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; **nothing here is implemented**, acceptance by the owner open. The [scope](../notes/mp2/m10-mp2-gradients-notes.md#scope) and the
[parts](../../ROADMAP.md#m10-parts) are fixed by the owner decisions of 2026-12-26. This document holds the designs of part A, of [part B](#response) for RHF and UHF and, added on 2026-12-27 and reviewed and corrected in the same way, of [part B2](#rohf-response) for ROHF, of [part C](#contraction), the gradient, and of [part D](#density-matrices), the density matrices with the program [`mahoqc-mp2-gradient`](#mp2-gradient-program). Mathematics: [densities](../formulation/mp2/mp2-densities.md), [response](../formulation/gradients/orbital-response.md) and [that of ROHF](../formulation/gradients/rohf-response.md), [gradient](../formulation/gradients/correlated-gradients.md), [density matrices](../formulation/mp2/mp2-density-matrices.md), [energy](../formulation/mp2/mp2.md). Acceptance: [plan](../verification/mp2-gradients.md).

Parts A, B, B2 and C are library code. From part A on `mp2`, and with it the existing programs, uses the [common reference](#spin-reference). From the end of part A0 until part D no executable asks for MP2 densities or an MP2 response, no input key or output member is new, and **every output of every existing program stays bit-identical**.

<a id="modules"></a>
## Modules

| Module | M10 content | Part |
| --- | --- | --- |
| `posthf` (extended) | [Common reference](#spin-reference); amplitudes, $D^{(0)}$, $\Theta$; memory plan | A |
| `linalg` (extended) | [Linear solver for symmetric systems](linear-algebra.md#symmetric-solver) | B |
| `scf` (extended) | Two-electron part of the Fock matrices alone | B |
| `response_gradient` (new, layer 4; name provisional) | Independent of the method: from $D^{(0)}$ and $\Theta$ to the relaxed density, the energy-weighted density and the matrix of the dropped modes, the weights of the gradient | B, B2 for ROHF |
| `scf_gradient` (extended) | [Contraction](#contraction) of given weights with the derivative integrals; evaluator with a method | C, E |
| `rdm` (unchanged container) | [Filled](#density-matrices) with MP2 matrices by `posthf` | D |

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
| Response | $t$ only: always below the phase before | B, B2 |
| Contraction | $t$ and the arrays for one first shell, [below](#contraction-memory) | C |
| Order two | The packed matrix with $t$, then with the arrays of the energy check, [below](#density-memory) | D |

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

The module depends on `core`, `linalg`, `scf` and `symmetry`, and on none of `scf_gradient`, `posthf`, `cc`, `ci`, `rdm`, `optimization`, `frequencies`. It takes **borrowed views**, which the caller fills from [`SpinReference`](#spin-reference) and [`Mp2Densities`](#densities); their owners stay alive during the call.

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
| `relaxed_ao`, `energy_weighted` | $D^{\sigma}$ over AOs; $\Omega$, [`RSP-EQ-007`](../formulation/gradients/orbital-response.md#rsp-eq-007), [`RSP-EQ-010`](../formulation/gradients/orbital-response.md#rsp-eq-010). For [part C](#contraction) its correlation part $\Omega_{\mathrm c}$ is returned as a member of its own, formed directly and not as a difference |
| `truncation_matrix` | $\mathcal M$ of [`RSP-EQ-008`](../formulation/gradients/orbital-response.md#rsp-eq-008), only if a mode was dropped; $\mathcal M_{\mathrm c}$ apart as well |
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

<a id="contraction"></a>
## Contraction and gradient (part C)

Mathematics: [gradient over basis functions](../formulation/gradients/correlated-gradients.md). Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; not implemented. RHF and UHF come first; ROHF is accepted only after part B2. No program calls this part before part D.

<a id="contraction-interfaces"></a>
### Who does what

| Module | Task |
| --- | --- |
| `scf_gradient` | One loop over derivative integrals for the reference and, if weights are given, for the correlation. It knows no amplitude, response or method of correlation |
| `response_gradient` | $D^{\sigma}$, $\Omega_{\mathrm c}$, $\mathcal M_{\mathrm c}$ over AOs from the equations of parts B and B2. `RelaxedDensities` holds the two correlation parts as members of their own, formed before the reference part is added and not as differences |
| `posthf` | $\Gamma^{\mathrm{ns}}$ for one pair of shells from the kept amplitudes |
| `apps/common` | One function that runs energy, densities, response and contraction for a converged determinant, adapts the types and holds the memory plan. The same function serves the first and every later geometry in part E |

`posthf` knows no basis set: it is given the first function and the size of each shell as plain numbers. `scf_gradient` does not know `posthf`; it defines the interface of the stream, and `apps/common` connects the two.

| `scf_gradient::CorrelationWeights<Real>`, borrowed | Content |
| --- | --- |
| `density_alpha`, `density_beta` | $D^{\alpha}$, $D^{\beta}$ over AOs. RHF hands over one matrix, half of the sum, twice, as M5 does with $P$ |
| `energy_weighted` | $\Omega_{\mathrm c}$ |
| `truncation` | $\mathcal M_{\mathrm c}$, required if a mode is dropped and refused otherwise |
| `reduction` | The `scf::Orthogonalization<Real>` that the response used, made once for this point with the cutoff of the SCF. **The same object**, not a second reduction |
| `response_residual` | $s_z$ of the response, recomputed there, in hartree; finite and not negative, zero without unknowns. It enters the gate of the torque only |
| `pairs` | The stream, or none if no amplitude exists: `begin(M)`, then `fill(N, block)` for $\mathrm N=0,\dots,\mathrm M$. `block` has the functions of $\mathrm M$, of $\mathrm N$ and twice all functions of the shells up to $\mathrm M$, first index fastest |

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
- Counted and not counted, the rules on limits, and the conversion are those of the [plan](#memory). Blocks of derivative integrals and matrices are not counted. A limit accepts or refuses and changes no number: there are no batches.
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
| Shapes, a stream without its shells, $\mathcal M_{\mathrm c}$ missing or superfluous, no reduction, a retained count that differs from the SCF, a negative or nonfinite `response_residual` | `internal_error` |
| Gap between retained and dropped modes | `numerical_failure`, as M5 |
| Range of a derivative integral | As M5, with its location |
| A term, a weight or the total not finite | `numerical_failure`, null: "The MP2 *name* term of the gradient is not finite" |
| Covariance defect above its gate with symmetry on | `numerical_failure`, as M5 |

The memory limit is tested before all of these, at the start. No partial result.

- *Net force and torque* of `total`, with the texts of M5. The scale $g_{\mathrm{scale}}$ is the largest component of the ten terms. The gate of the force is that of M5 with this scale. That of the torque is M5's with $16(r+s_z)$ in place of $16r$, where $r$ is the residual of the last SCF row, zero for an empty history as in M5, and $s_z$ is `response_residual`. [`RSP-EQ-125`](../derivations/gradients/correlated-gradients.md#rsp-eq-125) shows that the torque is linear in the conditions and in the residual of the response. It does **not** give the factor 16, whose true size depends on orbitals and multipliers, nor is $r$ the largest condition. The factor is a provisional policy for a warning and is [calibrated](../verification/mp2-gradients.md#calibration-c). The gate decides nothing else.
- The *covariance* gate is that of M5 with the new scale, also provisional: the multipliers carry rounding errors that are amplified by the inverse of the response matrix, which M5 does not have.
- *Truncated space.* The warning of M5 is given if any component of the reference or of the correlation part is nonzero.
- Not a check: agreement of $g$ with differences of energies. The net force is no check of the densities ([sum rules](../formulation/gradients/correlated-gradients.md#sum-rules)), and the text of the manual must say so.

<a id="gradient-energy-pair"></a>
### Energy that belongs to the gradient

The function of `apps/common` returns $E_{\mathrm{raw}}$, $E_{\mathrm{rc}}$ and $g$ together. The optimizer and the gates of the frequencies in part E pair the gradient with $E_{\mathrm{rc}}$. The verification plan also differentiates $E_{\mathrm{raw}}$ on its own at tight convergence; in part C it tests both slopes separately. No correction is added to $g$: what is missing in it contains the change of the orbitals along the path ([`RSP-EQ-124`](../derivations/gradients/correlated-gradients.md#rsp-eq-124)). The [scale of the noise](#gradient-noise) describes the error of $g$ and is calibrated in this part.

<a id="choices-c"></a>
**Choices without a literature source:** the stream for one first shell, its block and the interfaces; separate accumulators; order of the sums; gates. That the density is carried to basis functions and not the derivative integrals to orbitals is common to the [papers](../notes/mp2/m10-mp2-gradients-notes.md#contraction-comparison).

<a id="density-matrices"></a>
## Density matrices (part D)

Mathematics: [density matrices](../formulation/mp2/mp2-density-matrices.md). Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; not implemented. The definition as energy derivatives and the orders are [owner decisions](../notes/mp2/m10-mp2-gradients-notes.md#scope).

`posthf::Mp2DensityMatrices<Real>` is made from the [common reference](#spin-reference), the kept amplitudes and, as plain matrices, $D^{(0)\sigma}$ and $D^{\sigma}$ in $C^{\sigma}$. `posthf` then depends on `rdm`; it still knows no type of `response_gradient`. The functions, names provisional:

| Function | Task |
| --- | --- |
| `density_one(reference, D)` | $\gamma^{\sigma}$ in the [frame of the output](#density-frame), [`MPG-EQ-011`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-011), as `rdm::DensityMatrix` of order 1 |
| `rotate_amplitudes(reference, t)`, `rotate_density(reference, D)` | ROHF: [`MPG-EQ-017`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-017), $t$ in place |
| `density_two(reference, D0, t)` | $\Gamma_0$, [`MPG-EQ-016`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-016), as `rdm::DensityMatrix` of order 2 |
| `relax(density, n, D0, D)` | [`MPG-EQ-018`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-018) in place: every stored element is visited once and gets its increment |
| `occupations(reference, D)` | [`MPG-EQ-019`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-019): for each spin over orbitals; for the sum in the frame $X$ of the SCF with $X^{T}SC^{\sigma}$ from the accurate product of the [metric step](linear-algebra.md#metric-orthonormality) |
| `check_one`, `check_two` | Measured values and limits, [below](#density-checks) |

For ROHF `density_two`, `relax` and `check_two` get the matrices $D^{(0)}$ and $D$ **turned** to the common orbitals together with the turned $t$, never those in $C^{\sigma}$. `check_one` works in $C^{\sigma}$, where the levels $\epsilon^{\sigma}$ belong.

**The container of M8.** `rdm::DensityMatrix` is used as it is: Hermitian, upper triangle, spin blocks of [`RDM-EQ-024`](../formulation/rdm/rdm.md#rdm-eq-024), all labels zero, because the new steps are not blocked. $n$ is the number of retained orbitals and `electrons` the **whole** populations. What differs from a [state of M8](rdm.md):

| Statement of M8 | Here |
| --- | --- |
| Matrices of active orbitals | All retained orbitals and all electrons |
| One set of orbitals for both spins | For UHF orbital $p$ is another function in each spin; the $\alpha\beta$ block has its first index in the alpha and its second in the beta set |
| $k_{\sigma}>N_{\sigma}$ gives zero | [Not so](../formulation/mp2/mp2-density-matrices.md#mpg-eq-016). Every block is filled; none is set to zero for this reason |
| Contraction [`RDM-EQ-007`](../formulation/rdm/rdm.md#rdm-eq-007) | [`MPG-EQ-015`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-015). `rdm::partial_trace` gives the left side; `contraction_defect`, whose right side is that of a state, is not called |
| `rdm::energy` | Not called: it takes one set of spatial orbitals and folded integrals |
| Conditions P, Q, G and the other checks of a state | Not evaluated |

The classes and their texts in `rdm` do not change except for the comment that names a state.

**Filling.** For each block and each stored element the terms of [`MPG-EQ-016`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-016) in the order written; amplitudes last. RHF: $t^{\alpha\alpha}$ from the bare block by one difference, $\beta\beta$ filled equal to $\alpha\alpha$. RHF and UHF use the active block of $t$, elements with a frozen index are not read.
For ROHF $t$ was [reserved](#memory) over all occupied orbitals. It is turned one index after the other, each with the block of $U^{\sigma}$ of its spin and class: a fiber, all values of one index with the others fixed, is computed into one vector and written back. After one of two equal indices is turned the block is not antisymmetric for the moment; that is why it is stored in full. The vector is not counted, as no vector is.

<a id="density-frame"></a>
**Frame.** All matrices over orbitals refer to the orbitals **that the same run writes**: `coefficients_spatial` for RHF and ROHF, `coefficients_alpha` and `coefficients_beta` for UHF. For ROHF they are therefore turned from the semicanonical to the common orbitals, and no file refers to orbitals that the output does not contain. $\gamma^{\sigma}_{\mathrm{AO}}=C\gamma^{\sigma}C^{T}$ with the coefficients of the file. In this frame a frozen orbital of ROHF is in general no single column.

<a id="density-checks"></a>
### Checks

Order one is checked in every run, order two if it is made. $K$, $K_{\mathrm r}$, $e$, $\operatorname{cond}_{\mathrm r}$, $\tau_X$ as in the parts before; $\theta_0=\max(64K,\operatorname{cond}_{\mathrm r})\,e\,M$, $L$, $\gamma_{\min}$ (the smallest gap that exists) and $M$ as in the [budgets](../verification/mp2-gradients.md#budgets-a), formed from the orbitals of the run, $A_x$ with $\theta_0$ in place of $64KeM$. Sums with magnitudes are taken over the same terms as the sum that is tested. The densities phase adds $\sum_xA_x$ and, over all doubles and singles, $\sum w\,t^2$ and $\sum w/\Delta^2$ to what it returns, in the loop that exists. The last two are kept as a scale and a sum of scaled squares, so that no square leaves the range while the root is representable.
For RHF the matrices of order one are summed over the spins and a check of them has the spin `summed`. Order two is always by spin: for RHF $\gamma^{\sigma}$ and $D^{\sigma}$ are **half** of the summed matrices, and `partial_trace` is run for a removed index of the same and of the other spin, since [`MPG-EQ-015`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-015) has two right sides.

*Rule of every check.* The value is a magnitude: the absolute defect or the largest absolute element. Before the comparison every operand that enters, the value and the limit must be finite, and the limit not negative. The check fails exactly if the value is **greater** than the limit; equality passes. A NaN, an overflow or a failed eigensolver is `numerical_failure` in the same place of the order.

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
- *Weak limits.* In binary32 the limits of the energies can exceed what a fault would cause. The factor 64 is a proposal to be calibrated and no evidence that a fault is found. Value and limit are printed side by side, and the manual says that a passed check proves little there.
- Occupations outside the range of a state are **reported only**; in the relaxed matrix a frozen core can give one above one ([why](../formulation/mp2/mp2-density-matrices.md#mpg-eq-020)).

**Energy check of order two.** $\tfrac12\sum(pr|qs)\Gamma^{p\sigma,q\tau}_{r\sigma,s\tau}$ over all retained orbitals of the frame, for one $s$ at a time and the spin pairs $\alpha\alpha$, $\beta\beta$, twice $\alpha\beta$. The integrals follow from the AO tensor by three more quarters; nothing from the energy or the densities phase is used again. The products are of fifth order.

<a id="density-memory"></a>
### Memory of order two

$\mathsf L_2=\tfrac12\sum_{m=0}^{2}T_m(T_m+1)$ with $T_0=T_2=\binom{K_{\mathrm r}}2$, $T_1=K_{\mathrm r}^2$. $T$ is the reserved size of $t$; the steps in order:

| Step | Payload in elements |
| --- | --- |
| Turn $t$ (ROHF) | $T$ |
| Fill the unrelaxed matrix; then $t$ is released | $\mathsf L_2+T$ |
| Checks of the unrelaxed matrix, then its file is staged | $\mathsf L_2+K^3+K_{\mathrm r}K^2$ |
| Update in place; checks of the relaxed matrix, then its file is staged | The same |

One packed object exists, never two, and the path is the same whichever file is asked for. $K^3+K_{\mathrm r}K^2$ holds the first two quarters for one $s$; the later pairs of arrays, $K_{\mathrm r}K^2+K_{\mathrm r}^2K$ and $K_{\mathrm r}^2K+K_{\mathrm r}^3$, are not larger. Everything of the contraction except $t$ is released before the first step.

| Example, binary64, MiB, no dropped mode | $K=24$, $O=5$ | $K=60$, $O=8$ | $K=100$, $O=10$ |
| --- | ---: | ---: | ---: |
| $\mathsf L_2$ | 1.9 | 73.4 | 568.5 |
| Largest step, closed shell | 2.1 | 76.7 | 583.7 |
| Largest step, two spins of this size | 2.1 | 77.3 | 587.0 |

Values of the formulas, not measurements. The last column exceeds the default limit of 512 MiB and is refused with the number it needs.

<a id="mp2-gradient-program"></a>
## `mahoqc-mp2-gradient` (part D)

Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; not implemented. New executable by owner decision. It runs the SCF driver of M3 and M4 and then **one** function of `apps/common`, `mp2_gradient_run`, which depends on nothing of the driver but a converged determinant, so that it can be called again at another geometry: common reference and energy, densities, response, contraction, and on request matrices of order two. JSON only on standard output, [`--version`](runtime-model.md#version-option) as everywhere.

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
| `mp2_gradient` | Object, optional | Only here; for every other program of today an unknown key |
| `mp2_gradient.max_iterations` | Integer, 100 | At least 1. Steps of the response solver over all cycles |
| `mp2_gradient.density` | Object, optional | |
| `mp2_gradient.density.max_order` | Integer, 1 | 1 or 2. With 2 both matrices of order two are made and checked, also if none is written |
| `mp2_gradient.density.write` | Array of strings, empty | Distinct names of the [files](#mp2-gradient-files). A name of order two needs `max_order` 2; the error is at the element, `mp2_gradient.density.write[<i>]`, for a repeated name at the later one |
| `numerics.thresholds` | The three SCF keys and `symmetry_distance` as for `mahoqc-scf` | Requested values above their defaults do **not** loosen the tests of the reference, as for `mahoqc-mp2` |
| `numerics.thresholds.mp2_response` | Decimal, $8e^{3/4}$ hartree (provisional) | Positive, finite. The value in effect is the smaller of request and default. A program without an MP2 gradient refuses the name |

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

`false` for an observation means that nothing was seen and says nothing about the matrix; no member claims that the solution is unique, the determinant a minimum or the branch differentiable.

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

`thresholds`: those of `mahoqc-mp2` in their order, then `gradient_symmetry` as in M5, `mp2_response` (value in effect, hartree), `mp2_response_resolution` ($\tau_{\mathrm S}/m_0$, `dimensionless`), and `mp2_density`, an array with the limits of `checks` in the same order, each with the first five members of its record and `limit` in its unit.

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
All this happens **inside** the calculation, before the extension returns the function that adds its members to the results. The driver writes the copies of the guess and the files of the SCF after this return and before it calls that function; staging or renaming there would come too late to protect them. A failure before the first rename leaves every final name as it was and no temporary file. From the first rename on only the guarantee for each single file holds: if a later rename fails, files renamed before it stay, the temporary ones are removed, and the run is an error.

<a id="mp2-gradient-replay"></a>
**Echo and replay.** `input` holds the defaults filled in: both integers of `mp2`, the whole `mp2_gradient` object with `density`, and `mp2_response` in `numerics.thresholds` as given or, if not given, as its default. Running the echoed input with its archived guess in the same numerical context gives the same `results`, files included. The common reader learns the section `mp2_gradient` and the harness its [echo and replay](../../tools/mahoqc_regression/tree.py); the output is no restart source.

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

Written with the code; no page is changed by this document. Besides every key, member, file, warning and error above, with links to the equations:

1. The energy that is differentiated for each reference, and that `mp2.total` is the number of `mahoqc-mp2` while `corrected_energy` is what goes with the gradient; the sizes to expect, first and second order in the SCF residual, without a promise of an error.
2. The definition of both pairs of matrices as energy derivatives; all retained orbitals and electrons; index order and normalization with one worked element; the frame, and that a frozen ROHF orbital is no column of it.
3. What they are not: not the matrices of a wave function; the word relaxed with orbital response, in contrast to texts that use it for amplitude multipliers; partial traces and the block for one beta electron; occupations above one, which a frozen core can cause in the relaxed matrix, as no sign of an error.
4. How to read a packed file, how to form $\gamma_{\mathrm{AO}}$ and spin densities from the files.
5. That stability is not tested, what the two observations mean and that their absence means nothing; that a small residual of the response proves neither accurate forces nor a unique density; how to check a doubtful case by tighter thresholds.
6. That a loose threshold does not loosen a test, and what `memory_mib` counts and does not count.
7. That the net force is no check of the densities; that binary32 limits prove little; that the covariance gate tests one part of the total force only.
8. `spin_squared` is that of the reference.

<a id="choices-d"></a>
**Choices without a literature source:** the particular matrix of order two among those with the same forces, fixed by [general operators](../formulation/mp2/mp2-density-matrices.md#mpg-eq-013); the frame; names, layout and order of members and files; the checks and their limits; the order of the steps. The limits are to be calibrated, never widened to let a run pass.

<a id="later-parts"></a>
## What later parts add

| Part | On this basis | Not decided here |
| --- | --- | --- |
| E | $E_{\mathrm{rc}}$ and $\varepsilon_g$ in the optimizer and the Hessian; exchange of frozen orbitals | The interface of the evaluator |
