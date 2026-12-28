# G3 design: closed-shell Hartree–Fock in `gausslet_scf`

2026-12-28, accepted by the owner the same day ([owner decisions](../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)); nothing is implemented. [Notes](../notes/gausslet/g3-gausslet-rhf-notes.md),
[formulation](../formulation/gausslet/gausslet-rhf.md),
[derivations](../derivations/gausslet/gausslet-rhf.md),
[verification plan](../verification/gausslet-rhf.md). It uses [`gausslet_product`](gausslet-product.md) and [`scf`](scf.md) through their public headers and changes neither.

<a id="module"></a>
## Module and dependencies

A new module `gausslet_scf` in **layer 3**, library only, templates only. It depends on `core`, `linalg`, `system`, `gausslet`, `gausslet_product` and `scf`; none of them depends on it. It does not use `basis` or `integrals`. A test reads its includes and links, as for `gausslet_product`.

| Owner | Content |
| --- | --- |
| `gausslet_product` | Plan, factors, actions of $h$, $\mathcal V$ and $(T+\tau)^{-1}$, their error fields, export |
| `scf` | The closed-shell problem [`RHF-EQ-001`](../formulation/scf/hartree-fock.md#rhf-eq-001) of a small order with given integrals |
| `gausslet_scf` | Fock action on orbitals, trial space, residual, convergence, energy and its error fields |
| Tests of G3 | Stability, relaxation, reference programs, shares |
| G4 | Executable, input keys, files, names of defaults |

**Reused.** `scf::solve` for [`GRH-EQ-006`](../formulation/gausslet/gausslet-rhf.md#grh-eq-006): it takes read-only views of $S$, $T$, $V$ and the four-index integrals and knows no basis. The module passes $S=1$, $h^{\mathcal X}$ in the place of $T$ and zero for $V$, with $m\le$ some tens. `linalg` for products, small eigenproblems and containers.

**Not reused, and why.**

- The outer part of `scf` (overlap reduction, Fock matrices, DIIS on matrices, restart, symmetry blocks) needs matrices of order $N$.
- `linalg::davidson` has a diagonal model of the operator and a fixed operator. The preconditioner here is an inverse in factored form, and the operator depends on the solution.

## Interfaces

All in `mahoqc::gausslet_scf`, templated over `Real` and `Work` as in G2.

| Header | Content | Part |
| --- | --- | --- |
| `determinant.hpp` | `MeanField<Real, Work>`: a view on the factors and on given orthonormal orbitals. `coulomb(x)`, `exchange(x)`, each for **one** electron in each orbital; so $F_C=h+2J-K$ for a closed shell and $h+J-K$ for one spin orbital, [`GRH-EQ-010`](../formulation/gausslet/gausslet-rhf.md#grh-eq-010). `closed_shell_fock(factors, C)`: $F_Cc_a$, $\epsilon$ and the energy parts of [`GRH-EQ-002`](../formulation/gausslet/gausslet-rhf.md#grh-eq-002), with $n_o(n_o+1)/2$ applications of $\mathcal V$ | A |
| `errors.hpp` | [`GRH-EQ-107`](../derivations/gausslet/gausslet-rhf.md#grh-eq-107) and the [rounding](#rounding) of energy and residual, each source apart, all numbers in `Work` | A |
| `solver.hpp` | `ClosedShellRequest`, `closed_shell_sizes(plan, request)`, `solve_closed_shell(factors, molecule, request)`, `ClosedShell` | B |

**Request.** The starting functions as a list of (nucleus, exponent) for [`GRH-EQ-008`](../formulation/gausslet/gausslet-rhf.md#grh-eq-008), or given vectors; $\tau_{\mathcal R}$; $\tau_{\min}$; the largest number of trial vectors and of updates; a limit in bytes; whether the [rounding](#rounding) of energy and residual is formed. Nothing has a default. $n_o$ comes from the electron counts of the molecule.

**Result.** One of three outcomes; the *solution*; the history; the counts of applications. The solution belongs to the last [accepted](#solver) update and is **absent** if none was accepted: orbitals ($N\times n_o$) with the signs that the solver has, the matrix $\epsilon_{ab}$, the parts of the energy ($E_{\rm nuc}$, one-electron, kinetic, Coulomb, exchange), $\|\mathcal R\|$, $\eta_{\rm c}$ and the defect of $C^{\mathsf T}C$, all from operators applied to exactly **these** orbitals.
The history has a row for each update, the failed last one included: $m$, energy, residual, its part inside the space, the highest occupied and the lowest empty level of the trial space (absent for $m=n_o$), restart, accepted or not; numbers that were not reached are absent.

| Outcome | Meaning |
| --- | --- |
| `converged` | the **computed** $\Vert\mathcal R\Vert$ is at most $\tau_{\mathcal R}$. This proves neither a stationary point nor the lowest solution |
| `limit_reached` | the last allowed update was accepted, but not converged |
| `stalled` | the solver cannot go on, with one of the [reasons](#stalled) |

No function of the module takes the last two for converged.

**Error fields**, one for each source and never one sum without the list: `kinetic`, `attraction`, `metric`, `interaction`, `weights` as in [G2](gausslet-product.md#cross-terms), now contracted for the determinant (`metric` has the normalization and the transverse kinetic term); `orthonormality`, the measured defect of $C^{\mathsf T}C$ by [`GRH-EQ-106`](../derivations/gausslet/gausslet-rhf.md#grh-eq-106); `convergence`, which is $\eta_{\rm c}$ and called an estimate; `rounding` of energy and of residual on request, because it costs one more Fock application and a copy of the factors with absolute elements. The Gaussian sum, the box and the diagonal rule have **no** field, and the documentation of the result says so.

<a id="solver"></a>
## Solver

1. Form the starting vectors, orthonormalize them. A vector that is zero or loses more than $1-2^{-p/2}$ of its norm is dropped. More starting vectors than the limit of the space, or fewer than $n_o$ that remain, are refused.
2. For each new vector $x_p$: $hx_p$, and $\mathcal V(x_p\circ x_q)$ for all $q\le p$. The integrals $(pq|rs)^{\mathcal X}$ of each potential with all pairs come from one product $\mathcal X^{\mathsf T}\operatorname{diag}(\cdot)\mathcal X$. The potential is then dropped, not stored. Both orders of a pair of pairs get one value, and $h^{\mathcal X}_{pq}$ is the mean of $x_p\cdot hx_q$ and $x_q\cdot hx_p$, so both arrays have the exact symmetry that `scf` tests.
3. Solve the small problem from the previous orbitals, in the first update from its core Hamiltonian, with at most 200 iterations, the default of `scf`. `scf` tests the largest element of $FD-DF$, not $\|\mathcal R\|$. By [`GRH-EQ-115`](../derivations/gausslet/gausslet-rhf.md#grh-eq-115) its threshold $\tau_{\mathcal R}/(2m)$ leaves at most $0.18\tau_{\mathcal R}$ of the residual inside the space, apart from rounding; the history has the part that is found with the fresh images. The threshold for the change of the energy is the default of `scf`. A $\tau_{\mathcal R}$ for which $\tau_{\mathcal R}/(2m)$ at the limit of the space is below the default of `scf` for this type is refused at the start as below its precision (binary64: $1.5\times10^{-11}$; binary32: $5\times10^{-5}$).
4. Form $C=\mathcal XY$ and orthonormalize once more. From here on $C$ is not changed. Test its orthonormality, apply $F_C$ afresh, form energy, $\epsilon_{ab}$ and residual. The update is *accepted* if the energy is not above the last accepted one by more than four times the threshold of `scf` for its change ($2\times10^{-11}$ hartree in binary64), an engineering allowance for rounding; the first update has no such test.
   An accepted update ends the solution as `converged` if $\|\mathcal R\|\le\tau_{\mathcal R}$, otherwise as `limit_reached` if it was the last allowed one.
5. Add $g_a$ of [`GRH-EQ-007`](../formulation/gausslet/gausslet-rhf.md#grh-eq-007). If the space would exceed its limit, restart from the present and the previous orbitals, at most $2n_o$ vectors, and then add; the limit must be at least $3n_o$. The start of the small problem is expressed in the vectors that remain.

Only the existence of a [descent](../formulation/gausslet/gausslet-rhf.md#grh-eq-007) is guaranteed, in exact arithmetic. `scf` extrapolates and can reach another, higher stationary point; hence the test in step 4. Convergence is observed and not proved.

<a id="stalled"></a>
*Reasons for `stalled`:* the small problem ended with `not_converged`; an [orthonormality](#orthonormality) was not reached; the energy rose beyond the allowance; no new direction is left while $\|\mathcal R\|>\tau_{\mathcal R}$ (the update accepted before stays the solution). The first two can happen in the first update, and then there is no solution. There is no second attempt inside the solver: the caller changes the start or a limit.

<a id="orthonormality"></a>
*Orthonormality.* Projection and normalization are repeated until the norm no longer falls by more than a factor of two, at most four times. The largest elements of $|\mathcal X^{\mathsf T}\mathcal X-1|$ and $|C^{\mathsf T}C-1|$ are measured and must be at most $2^{10}\epsilon$, an engineering limit; the second one is reported. The metric is the identity by definition of the model; its defect is an error field and is not repaired.

*Occupation.* `scf` fills the lowest orbitals of its extrapolated Fock matrix, which guarantees nothing for the final one. The solver sees only what start and residuals bring into the space, and a stationary point with the wrong occupied orbitals has no residual. An empty level in the history below an occupied one, or close to it, calls for another start; its absence proves nothing. The [plan](../verification/gausslet-rhf.md#selection) says how the tests choose between solutions.

*Smallest case.* $m=n_o$ is allowed (no empty orbital).

<a id="storage"></a>
## Storage, threads, repeatability

- $2m$ vectors for $\mathcal X$ and $h\mathcal X$, at most $6n_o+4$ further vectors (present and last accepted orbitals, images, residuals, directions, potentials), the two of `Workspace`; $m^4$ integrals twice while the space grows; the matrices of `scf` with its history; one row for each allowed update. For LiH with $m=24$: about 70 MB and 6 MB. With `rounding` one more copy of the factors, 20 MB. `closed_shell_sizes` gives these numbers, with checked products, before any allocation, and a request above its own limit is refused. Not contained: the factors themselves, the numbers of MPFR beyond their nominal size, and the buffers of the back end. No **operator** of the full space is stored as an $N\times N$ matrix. (On tiny sets $m$ may reach $N$.)
- The factors must outlive a `MeanField` and the call of the solver. The result owns all its data and holds no reference; it may outlive factors and plan.
- The module is serial. The back end may use threads by the [run-time model](runtime-model.md#threads). With one thread a run repeats bit for bit.

<a id="rounding"></a>
**Rounding of energy and residual**, both **estimates**. All sums are plain sums in `Real`: for every orbital or pair its own sum over the sites in their order, then over the orbitals or pairs in ascending order, last over the parts of the energy, $E_{\rm nuc}$ being one.

- *Energy:* $\nu\epsilon/(1-2\nu\epsilon)$ times the energy with absolute orbitals, factors made absolute before groups are formed, and all signs positive, formed by the same code. $\nu=\nu_{\rm A}+N+n_o^2+8$ with the larger count $\nu_{\rm A}$ of the two [actions](gausslet-product.md#rounding) (at most about 7500 here). For LiH in binary64 $\nu\epsilon$ is $1.5\times10^{-11}$.
- *Residual:* the same with $\nu_{\rm A}+2n_o+8$ for the elements of $F_Cc_a$, and $\nu$ for the products $c_b\epsilon_{ba}$. These positive numbers are added for each element, and the field is the norm of the sums, formed with scaling. It is needed because cancellation can hide a residual: in binary64 a row $(2^{55},2,-2^{55},0)$ times four equal coefficients $\frac12$ gives 0 in place of 1.
- *Withheld:* both fields are absent if $\nu\epsilon\ge\frac12$, or if $N$ times the allowance of G2 for underflow in one action exceeds $\epsilon$ times the positive energy. So underflow is not counted; where this screen on the scale of the energy fails, no number is given. A number that is not finite is an error.

## Scalar types

Every type compiles and runs all functions. What is meant for what, from the [measured times](../notes/gausslet/g3-gausslet-rhf-notes.md#prototype):

| Type | Full systems | Small sets |
| --- | --- | --- |
| binary64 | yes, 0.1 to 1 minute after the factors | yes |
| binary32 | runs, but no energy at 1 mEh: by the [count](#rounding) the rounding can reach $10^{-2}$ of the absolute terms | yes |
| binary128 | not intended: about 20 s for one application for He, by operation counts | yes |
| MPFR | no | yes |

Thresholds are given by the caller; no literal stands in the code. The module needs no new function in `core` or `linalg`.

## Refusals

Before allocation: a molecule whose multiplicity is not one or with an odd number of electrons, so neutral H too, with a text that names the reason; no electrons; factors without an interaction (`invalid_input`, the [status](gausslet-product.md#export) of G2 has the cause); more occupied orbitals than functions; a nucleus index, exponent, threshold, shift or limit out of range; a threshold below the [precision](#solver) of `scf`; sizes that are not representable or exceed the limit in bytes; factors that belong to other charges or positions than the molecule.
Starting vectors with a wrong length or numbers that are not finite. During the solution a number that is not finite is `numerical_failure` with the number of the update. `not_converged` of `scf::solve` is an [outcome](#stalled); its other errors pass through unchanged.

<a id="for-g4"></a>
## What G4 needs from here

- Orbitals, $\epsilon_a$, energies with their parts, $\|\mathcal R\|$, the outcome with its reason, the history and the error fields as one value type that owns its data, next to `HamiltonianData` of [G2](gausslet-product.md#export); both use the order [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001).
- Every choice as an explicit input: bank, $\gamma$, core, spacing, margin, sum, start, thresholds. Whether some get defaults is decided after the [promotion rows](../verification/gausslet-rhf.md#rows) are measured.
- The statements that the energy contains the error of the diagonal rule and that no field shows it, and that `converged` means a small computed residual.
- A rebuilt Hamiltonian can be solved: the module needs factors only, not the line. The starting functions use sites and weights, which are exported.
