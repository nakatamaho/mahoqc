# MP2 gradients: reference, densities and response

M10. Proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; **nothing here is implemented**, acceptance by the owner open. The [scope](../notes/mp2/m10-mp2-gradients-notes.md#scope) and the
[parts](../../ROADMAP.md#m10-parts) are fixed by the owner decisions of 2026-12-26. This document holds the design of part A. Mathematics: [densities](../formulation/mp2/mp2-densities.md), [energy](../formulation/mp2/mp2.md). Acceptance: [plan](../verification/mp2-gradients.md).

Parts A and B are library code. From part A on `mp2`, and with it the existing programs, uses the [common reference](#spin-reference). From the end of part A0 until part D no executable asks for MP2 densities or an MP2 response, no input key or output member is new, and **every output of every existing program stays bit-identical**.

<a id="modules"></a>
## Modules

| Module | M10 content | Part |
| --- | --- | --- |
| `posthf` (extended) | [Common reference](#spin-reference); amplitudes, $D^{(0)}$, $\Theta$; memory plan | A |
| `linalg` (extended) | Linear solver for symmetric systems | B |
| `response_gradient` (new, layer 4; name provisional) | Independent of the method: from $D^{(0)}$ and $\Theta$ to the relaxed density, the energy-weighted density and later the gradient | B, later B2 and C |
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
