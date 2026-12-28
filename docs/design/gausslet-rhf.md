# G3 design: closed-shell Hartree–Fock in `gausslet_scf`

2026-12-28, accepted by the owner the same day ([owner decisions](../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)). Parts A and B are implemented ([what A decided](#implementation-a), [what B decided](#implementation-b)); parts C to E are not. [Notes](../notes/gausslet/g3-gausslet-rhf-notes.md),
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
| `compensated_sum.hpp` | Internal: the [sum](#compensated) behind the norm of the residual and the defect of orthonormality | A |
| `errors.hpp` | [`GRH-EQ-107`](../derivations/gausslet/gausslet-rhf.md#grh-eq-107) and the [rounding](#rounding) of energy and residual, each source apart, all numbers in `Work` | A |
| `solver.hpp` | `ClosedShellRequest`, `closed_shell_sizes(plan, line, molecule, request)`, `solve_closed_shell(factors, molecule, request)`, `ClosedShell` | B |

**Request.** The starting functions as a list of (nucleus, exponent $\zeta_{\rm start}$ in $\mathrm{bohr}^{-1}$) for [`GRH-EQ-008`](../formulation/gausslet/gausslet-rhf.md#grh-eq-008), or given vectors; $\tau_{\mathcal R}$; $\tau_{\min}$; the largest number of trial vectors and of updates; a limit in bytes; whether the [rounding](#rounding) of energy and residual is formed. Nothing has a default. $n_o$ comes from the electron counts of the molecule.

**Result.** One of three outcomes; the *solution*; the history; the counts of applications. The solution belongs to the last [accepted](#solver) update and is **absent** if none was accepted: orbitals ($N\times n_o$) with the signs that the solver has, the matrix $\epsilon_{ab}$, the parts of the energy ($E_{\rm nuc}$, one-electron, kinetic, Coulomb, exchange), $\|\mathcal R\|$, $\eta_{\rm c}$ and the defect of $C^{\mathsf T}C$, all from operators applied to exactly **these** orbitals.
The history has a row for each update, the failed last one included: $m$, energy, the [estimate of its rounding](#allowance), residual, its part inside the space, the highest occupied and the lowest empty level of the trial space (absent for $m=n_o$), restart, accepted or not; numbers that were not reached are absent.

| Outcome | Meaning |
| --- | --- |
| `converged` | the **computed** $\Vert\mathcal R\Vert$ is at most $\tau_{\mathcal R}$. This proves neither a stationary point nor the lowest solution |
| `limit_reached` | the last allowed update was accepted, but not converged |
| `stalled` | the solver cannot go on, with one of the [reasons](#stalled) |

No function of the module takes the last two for converged.

**Error fields**, one for each source and never one sum without the list: `kinetic`, `attraction`, `metric`, `interaction`, `weights` as in [G2](gausslet-product.md#cross-terms), now contracted for the determinant (`metric` has the normalization and the transverse kinetic term); `orthonormality`, the estimated effect on the energy, in hartree, of the measured defect of $C^{\mathsf T}C$ by [`GRH-EQ-106`](../derivations/gausslet/gausslet-rhf.md#grh-eq-106); `convergence`, which is $\eta_{\rm c}$ and called an estimate; `rounding` of energy and of residual on request, because it costs one more Fock application and a copy of the factors with absolute elements. The Gaussian sum, the box and the diagonal rule have **no** field, and the documentation of the result says so.

<a id="solver"></a>
## Solver

1. Form the starting vectors, orthonormalize them. A vector that is zero or loses more than $1-2^{-p/2}$ of its norm is dropped. More starting vectors than the limit of the space, or fewer than $n_o$ that remain, are refused.
2. For each new vector $x_p$: $hx_p$, and $\mathcal V(x_p\circ x_q)$ for all $q\le p$. The integrals $(pq|rs)^{\mathcal X}$ of each potential with all pairs come from one product $\mathcal X^{\mathsf T}\operatorname{diag}(\cdot)\mathcal X$. The potential is then dropped, not stored. Both orders of a pair of pairs get one value, and $h^{\mathcal X}_{pq}$ is the mean of $x_p\cdot hx_q$ and $x_q\cdot hx_p$, so both arrays have the exact symmetry that `scf` tests.
3. Solve the small problem from the previous orbitals, in the first update from its core Hamiltonian, with at most 200 iterations, the default of `scf`. `scf` tests the largest element of $FD-DF$, not $\|\mathcal R\|$. By [`GRH-EQ-115`](../derivations/gausslet/gausslet-rhf.md#grh-eq-115) its threshold $\tau_{\mathcal R}/(2m)$ leaves at most $0.18\tau_{\mathcal R}$ of the residual inside the space, apart from rounding; the history has the part that is found with the fresh images. The threshold for the change of the energy is the default of `scf`. A $\tau_{\mathcal R}$ for which $\tau_{\mathcal R}/(2m)$ at the limit of the space is below the default of `scf` for this type is refused at the start as below its precision (binary64: $1.5\times10^{-11}$; binary32: $5\times10^{-5}$).
4. Form $C=\mathcal XY$ and orthonormalize once more. From here on $C$ is not changed. Test its orthonormality, apply $F_C$ afresh, form energy, $\epsilon_{ab}$ and residual. The update is *accepted* if the **computed** difference of its energy and the last accepted one, rounded once to the type, is not above the [allowance](#allowance); the first update has no such test. For near energies the difference is exact.
   An accepted update ends the solution as `converged` if $\|\mathcal R\|\le\tau_{\mathcal R}$, otherwise as `limit_reached` if it was the last allowed one.
5. Add $g_a$ of [`GRH-EQ-007`](../formulation/gausslet/gausslet-rhf.md#grh-eq-007). If the space would exceed its limit, restart from the present and the previous orbitals, at most $2n_o$ vectors, and then add; the limit must be at least $3n_o$. The start of the small problem is expressed in the vectors that remain.

Only the existence of a [descent](../formulation/gausslet/gausslet-rhf.md#grh-eq-007) is guaranteed, in exact arithmetic. `scf` extrapolates and can reach another, higher stationary point; hence the test in step 4. Convergence is observed and not proved.

<a id="allowance"></a>
*Allowance for a rise of the energy* (owner decision, 2026-12-29: it takes the rounding of the energy into account). Two energies that differ by rounding only must not end the solution, and how large rounding is depends on the size of the energy, the length of its sums and the kernel of the back end. The allowance is $4\tau_E+s'+s$ with the threshold $\tau_E$ of `scf` for the change of the energy ($4\tau_E\approx1.9\times10^{-11}$ hartree in binary64) and, for the new and the last accepted energy, the estimate $s'$ and $s$ of its rounding

$$ s=\sqrt{\nu}\epsilon\left(|E_{\rm nuc}|+|E_{\rm kin}|+|E_{\rm att}|+|E_{\rm C}|+|E_{\rm x}|\right), $$

with the unit roundoff $\epsilon$, the count $\nu=\nu_{\rm A}+N+n_o^2+8$ of the [rounding of the energy](#rounding) and the computed parts of the energy; the attraction $E_{\rm att}$ is the one-electron part less the kinetic one. It is the field `noise` of the history and costs no application of an operator.

- *Reason.* To first order the error of the energy is a sum over all roundings: each adds at most $\epsilon$ times the magnitude of the number that is rounded, times the factors that multiply it later. For numbers that are formed side by side these magnitudes add up to at most the sum $P$ of all absolute terms, and so the squares of their errors to at most $(\epsilon P)^2$ for each of the at most $\nu$ steps. If the errors are independent with the mean zero, the standard deviation of the energy is therefore at most $\sqrt\nu\epsilon P$. Products of errors, underflow and overflow are left out.
  The two estimates are added, although for independent errors the root of the sum of the squares would be enough. The sum is larger than that root by a factor between 1, if one of them dominates, and $\sqrt2$, if both are equal.
- *What is an estimate.* All of it; there is no bound here, and that rounding alone never ends a solution is the aim and not proved. The errors of plain sums need not be independent. $P$ needs one more Fock action, and the magnitudes of the five parts take its place. They are smaller, because terms of both signs cancel inside a part, and for full systems much smaller: by the [record](../verification/gausslet-rhf.md#b-energies) $P$ is near $2\times10^4$ hartree for LiH, the sum of the parts near 40. So $s$ takes for granted that the errors cancel in the same way. This is an assumption, and only [measurements](../verification/gausslet-rhf.md#b-kernels) support it. The last rounding of the orbitals acts like a few more steps and is not counted.
  $E_{\rm nuc}$ is the same number in both energies, so only its addition is rounded; it is counted like the rest, which is too much. For the same reason $\nu$ is the count of the electronic part alone here, while the optional field takes the larger one of this and the count of the [repulsion](#rounding).
- *What is an engineering value.* $4\tau_E$, which does not know the size of the energy. It matters where $s$ is small: in binary64 $s$ is about $10^{-12}$ hartree for LiH.
- *Why no bound.* $\nu\epsilon P$ in place of $s$ is $3\times10^{-7}$ hartree there and up to $10^{-2}P$ in binary32: it would hide true rises.
- *Scale.* For the same orbitals and the same $\nu$, $s$ is multiplied by $2^k$ if all five parts are, while nothing leaves the normal range. This includes $E_{\rm nuc}$, which does not change with the matrices. $4\tau_E$ is not multiplied, so the rule as a whole is not invariant; for large energies $s$ decides.
- *Range.* $\sqrt\nu\epsilon$ multiplies each part before anything is added, so $s$ is finite for finite parts, also where the sum of the magnitudes or $E_{\rm att}$ is not. An energy that is not finite is refused before the test. The difference of two finite energies of opposite sign can overflow. This is no error: it is infinite with the right sign, so the rise is refused and the fall accepted.

<a id="stalled"></a>
*Reasons for `stalled`:* the small problem ended with `not_converged`; an [orthonormality](#orthonormality) was not reached; the energy rose beyond the allowance; no new direction is left while $\|\mathcal R\|>\tau_{\mathcal R}$ (the update accepted before stays the solution). The first two can happen in the first update, and then there is no solution. There is no second attempt inside the solver: the caller changes the start or a limit.

<a id="orthonormality"></a>
*Orthonormality.* Projection and normalization are repeated until the norm no longer falls by more than a factor of two, at most four times. The largest elements of $|\mathcal X^{\mathsf T}\mathcal X-1|$ and $|C^{\mathsf T}C-1|$ are measured and must be at most $2^{10}\epsilon$, an engineering limit; the second one is reported. The metric is the identity by definition of the model; its defect is an error field and is not repaired.

*Occupation.* `scf` fills the lowest orbitals of its extrapolated Fock matrix, which guarantees nothing for the final one. The solver sees only what start and residuals bring into the space, and a stationary point with the wrong occupied orbitals has no residual. An empty level in the history below an occupied one, or close to it, calls for another start; its absence proves nothing. The [plan](../verification/gausslet-rhf.md#selection) says how the tests choose between solutions.

*Smallest case.* $m=n_o$ is allowed (no empty orbital).

<a id="storage"></a>
## Storage, threads, repeatability

- $2m$ vectors for $\mathcal X$ and $h\mathcal X$, at most $6n_o+4$ further vectors (present and last accepted orbitals, images, residuals, directions, potentials), the two of `Workspace`; $m^4$ integrals twice while the space grows; the matrices of `scf` with its history; for each axis the eigenvectors of the preconditioner and, for the error fields, one matrix of the preparation type; one row for each allowed update, allocated at the start. The vectors of the error fields take the place of the trial space. For LiH with $m=24$: about 70 MB and 6 MB. With `rounding` one more copy of the factors, 20 MB, with their records and the line. `closed_shell_sizes` gives these numbers, with checked products, before any allocation, and a request above its own limit is refused. Not contained: the factors themselves, the numbers of MPFR beyond their nominal size, and the buffers of the back end. No **operator** of the full space is stored as an $N\times N$ matrix, unless two axes have a single site, so that a factor of the third axis is one. (On tiny sets $m$ may reach $N$.)
- The factors must outlive a `MeanField` and the call of the solver. The result owns all its data and holds no reference; it may outlive factors and plan.
- The module is serial. The back end may use threads by the [run-time model](runtime-model.md#threads). With one thread a run repeats bit for bit.

<a id="rounding"></a>
**Rounding of energy and residual**, both **estimates**. All sums are plain sums in `Real`: for every orbital or pair its own sum over the sites in their order, then over the orbitals or pairs in ascending order, last over the parts of the energy, $E_{\rm nuc}$ being one.

- *Energy:* $\nu\epsilon/(1-2\nu\epsilon)$ times the energy with absolute orbitals, factors made absolute before groups are formed, and all signs positive, formed by the same code. $\nu=\nu_{\rm A}+N+n_o^2+8$ with the larger count $\nu_{\rm A}$ of the two [actions](gausslet-product.md#rounding) (at most about 7500 here). For LiH in binary64 $\nu\epsilon$ is $1.5\times10^{-11}$.
- *Residual:* the same with $\nu_{\rm A}+2n_o+8$ for the elements of $F_Cc_a$, and $\nu$ for the products $c_b\epsilon_{ba}$. These positive numbers are added for each element. The field is the norm $f$ of the sums plus $\delta_n(P+2f)$ for the error of the returned norm itself, with the norm $P$ of the absolute terms without the counts and $\delta_n$ from [below](#compensated); no returned vector is longer than $P+2f$. The field is needed because cancellation can hide a residual: in binary64 a row $(2^{55},2,-2^{55},0)$ times four equal coefficients $\frac12$ gives 0 in place of 1.
- *Repulsion of the nuclei:* $\nu$ is at least $\lfloor\frac12N_{\rm nuc}^2\rfloor+12$ for $N_{\rm nuc}$ nuclei, one for each pair and the operations of a term. This matters only for many nuclei on few functions. The nine operations of a term presuppose that the squared distance has a relative error; see *Withheld*.
- *Withheld:* both fields are absent if $\nu\epsilon\ge\frac12$, if two nuclei are too near (*Near nuclei* below), or if the loss by underflow, at most $L=12(Nn_o)^2m_c^5a$, exceeds $\epsilon$ times the positive **energy** or $\epsilon$ times the norm $P$ of the absolute terms of the **residual**. $a$ is the allowance of G2 for one action on numbers up to one, $m_c=\max(1,\max_{\mathbf i,a}|c_{\mathbf ia}|)$. An element of $F_Cc_a$ loses at most $5n_om_c^3a$ (one action of $h$, $n_o$ and $2n_o$ of $\mathcal V$, products), an $\epsilon_{ba}$ at most $6Nn_om_c^4a$, an element of the residual at most $12Nn_o^2m_c^5a$, its norm and the energy at most $L$. $L$ contains the smallest normal number that the last product of the [norm](#compensated) can lose. One unit of the counts covers a loss below the screen. An absolute sum or a field that is not finite is an error.
  The accepted text of 2026-12-28 compared $Na$ with the energy only. That is not enough: beside a nuclear repulsion of one hartree an attraction can vanish in every product, and a residual of $10^{-48}$ was returned as 0 with a field of 0. The rule is therefore stricter, still both fields or none. For real systems $a$ is far below every scale and nothing changes. The owner accepted this change on 2026-12-28.
  *Near nuclei:* $L$ knows only the electrons. The [repulsion of `system`](system.md) squares the components of a distance, and a square that underflows is wrong by up to the smallest normal number $n_{\min}$. This is relative to the squared distance $s$ only for $s\ge n_{\min}/\epsilon$. In every scalar type both fields are therefore absent if a distance is not above $\sqrt{n_{\min}/\epsilon}$, which is $2^{-51}$ bohr in binary32 and $2^{-484.5}$ in binary64. IEEE types would not need this, because their gradual underflow loses less; one rule is simpler, and no molecule is near it. `system` itself refuses only $s<n_{\min}$: in MPFR two nuclei at $(0,0,0)$ and $(z,z/2,0)$ with $z^2=n_{\min}$ get a repulsion that is 12 % too large.

<a id="compensated"></a>
**Norm and defect.** $\|\mathcal R\|$ and $C^{\mathsf T}C-1$ decide convergence and acceptance in the [solver](#solver). A plain sum can lose thousands of small terms next to a large one, or next to the $-1$. Both are therefore formed by [`CompensatedSum`](../../modules/gausslet_scf/include/mahoqc/gausslet_scf/compensated_sum.hpp), and so will be the defect of $\mathcal X$: the $-1$ is the start value, every product and every addition gives its rounding error (`fma`, and the error of a sum of two numbers by five more operations), exactly unless a number underflows or overflows, and a second sum collects these errors.

- *Its own error.* For $n$ products after a start value let $q=(n+1)\epsilon\le\frac18$ and $S$ the sum of the magnitudes. The partial sums are at most $e^qS$, so the $2n$ errors add up to at most $qe^qS$, and each passes at most $n$ roundings of the second sum: together at most $q^2e^{2q}S$. The last addition gives $\epsilon|v|$ for the result $v$. The class returns $2\epsilon|v|+2q^2S$ plus eight smallest normal numbers for each term, one for each operation that can underflow, with the computed $S$; the factors 2 cover $e^{2q}$, the rounding of $S$ and of the bound itself. More than $2^{p-4}$ terms are refused for $p$ bits ($2^{20}$ in binary32), and more than $2^{60}$ in every type.
- *Norm.* The elements are divided by the largest one. With both quotients of a square, the root and the last product the relative error is below $\delta_n=8\epsilon+2q^2$, $n$ the number of elements. This assumes that the last product is a normal number; otherwise at most one smallest normal number is added to the absolute error. When present, the field `rounding` of the residual includes the relative error, and the [screen](#rounding) covers the absolute one. A small norm after a cancellation need not make the field absent.
- *Defect.* `orthonormality_defect` returns an **upper** value: the measured magnitude plus the bound, in `Work`. So it is not zero for exactly orthonormal columns; for $N=36000$ in binary64 the part without $|v|$ is about $10^{-22}$. The field `orthonormality` uses it.
- *Other long sums stay plain.* The energy, its parts, $\epsilon_{ab}$ and the elements of the images have $N$ and the pairs in the count $\nu$, so the fields `rounding` contain their error, also where terms are lost one by one. The sums of the error fields have no cancellation and fewer than $2^{30}$ terms, which the factor $1+2^{-20}$ of G2 covers.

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
Starting vectors with a wrong length or numbers that are not finite. A number that is not finite is `numerical_failure`, with the number of the update if the module finds it in one. `not_converged` of `scf::solve` is an [outcome](#stalled); its other errors pass through unchanged.

<a id="for-g4"></a>
## What G4 needs from here

- Orbitals, $\epsilon_a$, energies with their parts, $\|\mathcal R\|$, the outcome with its reason, the history and the error fields as one value type that owns its data, next to `HamiltonianData` of [G2](gausslet-product.md#export); both use the order [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001).
- Every choice as an explicit input: bank, $\gamma$, core, spacing, margin, sum, start, thresholds. Whether some get defaults is decided after the [promotion rows](../verification/gausslet-rhf.md#rows) are measured.
- The statements that the energy contains the error of the diagonal rule and that no field shows it, and that `converged` means a small computed residual.
- A rebuilt Hamiltonian can be solved: the module needs factors only, not the line. The starting functions use sites and weights, which are exported.

<a id="implementation-a"></a>
## Clarified in implementation (G3 part A)

[`determinant.hpp`](../../modules/gausslet_scf/include/mahoqc/gausslet_scf/determinant.hpp) and [`errors.hpp`](../../modules/gausslet_scf/include/mahoqc/gausslet_scf/errors.hpp); see the [record](../verification/gausslet-rhf.md#part-a-record).

- *Module.* An interface target. It links `core`, `linalg`, `system`, `gausslet` and `gausslet_product`; `scf` is added with the solver, and the test of the boundaries then allows it.
- *Types.* Every public class and function with two scalar types accepts only the pairs of [G1](gausslet-integrals.md): `Work` is binary64 for binary32 and otherwise the same type. Other pairs do not compile.
- *`MeanField`* is a view on factors and orbitals and owns only the potential of the orbitals. Its two functions write to an output like the actions of G2 and take the same workspace. An output that overlaps the orbitals, the input or the workspace is refused; factors that end with the statement are refused at compile time. `exchange` allocates two vectors. For one orbital $c$ and $x=c$ both functions form the same products, so $Jc=Kc$ in every bit.
- *Orbitals* are tested for their length, their number and finite elements, **not** for orthonormality. `orthonormality_defect` [measures it](#compensated) and the field `orthonormality` estimates its effect; a defect above the range is `numerical_failure`. The limit of the [solver](#orthonormality) belongs to part B.
- *Energy.* The nuclear repulsion is that of `system` for the charges and positions of the plan, with its refusals: nuclei whose squared distance is outside the range, and more than 58 nuclei in binary32. The kinetic part comes from an action of its own.
- *Order of the image:* $hc_a$, then the exchange of the pairs $a\ge b$ with ascending $a$ and $b$, last the potential of all orbitals times $c_a$. $\epsilon_{ab}$ is returned as computed, not made symmetric, and `occupied_residual` uses it so. The tests repeat the order bit by bit.
- *Fields.* `ClosedShellErrors::arrays()` is $u_E$ of [`GRH-EQ-107`](../derivations/gausslet/gausslet-rhf.md#grh-eq-107) without the defect of the orbitals. $\sum_a|\epsilon_a|$ is formed from the eigenvalues of the symmetric part. The charges are absolute products in which nothing vanishes. Each side is too small by at most $n_o$ factors $1-\epsilon$, and the allowance $1+2(n_o+1)\epsilon$ for both sides holds for $2n_o(n_o+1)\epsilon\le1$ (2895 orbitals in binary32). In `orthonormality` the norm is replaced by $n_o$ times the largest element. `convergence` needs the preconditioner and comes with part B.
- *Range.* All fields are refused as `unsupported` for $Nn_o\ge2^{30}$, those of the arrays also for more orbitals than the allowance of the charges is derived for, the residual for more elements than the [compensated sum](#compensated) allows.
- *Refusals first.* Every function, the constructor of `MeanField` with its workspace included, tests sizes, orbitals, workspace, ranges and nuclei before it allocates anything that depends on the size of the basis or of a view. Of a Fock action that is given back to a function only the sizes are tested first.
- *Rounding.* Both fields are given or withheld together. Besides the copy of the factors the function costs one evaluation of energy and image and, for the allowance for underflow, one bound of each action for the vector zero.

<a id="implementation-b"></a>
## Clarified in implementation (G3 part B)

[`solver.hpp`](../../modules/gausslet_scf/include/mahoqc/gausslet_scf/solver.hpp); see the [record](../verification/gausslet-rhf.md#part-b-record). Reviewed and corrected ([what changed](../verification/gausslet-rhf.md#b-review)).

- *Module.* It links `scf` now, and the test of the boundaries demands it. `scf`, G1 and G2 are unchanged. Part A changed in two internal functions, whose results keep every bit: the norm takes a view, and the defect can begin at a later column, because the trial vectors are measured once each. The test whether the rounding can be estimated at all is a function of its own, because the solver counts the work by it.
- *Sizes.* `closed_shell_sizes` takes the molecule and the line too. **This changes the accepted interface** `closed_shell_sizes(plan, request)`: $n_o$ enters the sizes, and the plan has the charges but not the electrons; and the copy of the factors for `rounding` contains the line, whose length the plan does not know (null for factors from exported data, which have none). The space counts with at most $N$ vectors. The matrices of `scf` are a generous allowance of 48 of the order $m$, its list of at most 200 iterations counts three times, because a vector that grows holds up to three times its elements for a moment. In every record and row, those of this list and of the history included, each number counts with its [stored size](scalar-types.md#stored-size): with MPFR the size of the object lacks the significands, 40 bytes for each number at 256 bits.
  `records` is an upper value for the copies of the nuclei and, with `rounding`, for all that the copy of the factors holds beside the values of its matrices: the records of every integral, sites, weights, sum, groups, line. For few functions and many terms this is most of the memory. Only the **total** is an upper value of the bytes in use, tested at the exact limit: small containers and what the allocator rounds up have no part of their own and are covered by the parts that are not used at the same time. What the parts do not contain is named [above](#storage).
  *Not tested by it*, but by the solver before it allocates: the limit itself, so that a caller can learn the size; whether the factors have an interaction; whether starting vectors are finite; the refusals of the nuclear repulsion.
- *Request.* Starting vectors are a view that is read during the call only. The limit in bytes is the last member: a request that leaves out members at the end is refused and gets no silent value.
- *Refusals* that need the orthonormalized starting vectors come after allocation: fewer than $n_o$ independent ones. The ranges of the residual and of the error fields are tested before the solution, not after it.
- *History.* Since 2026-12-29 a row has one number more, `noise`, the estimate $s$ of the [allowance](#allowance), so that the caller can see against what a rise was tested. It grows the size `history`. `no_direction` adds no row, because no update was made: its last row is the accepted one with a residual above the threshold. The other reasons end with a row that is not accepted. Only the **empty** level is absent for $m=n_o$. If the trial vectors are not orthonormal, no operator is applied to the new ones.
- *Counts.* The kinetic energy alone, formed for the energy parts, is not counted as an application of $h$; nor are those of the error fields, which work in the preparation type. All counts are of work that was done. The rounding costs $n_o+1$ and $\frac12n_o(n_o+1)+1$ applications, also if the fields are withheld in the end because of underflow, but none if the count $\nu$ or the distance of two nuclei excludes it from the start.
- *Restart* is decided before new directions are tested: if $m+n_o$ exceeds the limit. The operators are applied afresh to all vectors of the new space. The previous orbitals are dropped by the rule for lost norms once they differ from the present ones by less than $2^{-p/2}$; the space then begins with fewer than $3n_o$ vectors.
- *Start of the small problem:* always $\mathcal X^{\mathsf T}C$ of the present orbitals, so that a restart needs no other rule.
- *Memory:* the trial space is given up before the error fields are formed.
- *Errors.* Numbers that are not finite carry the number of the update, those of `scf` do not ("pass through unchanged"), nor does a failure in the eigenvectors of the preconditioner, which are formed before the first update. The estimate $\eta_{\rm c}$ is tested after every addition, so a residual below the threshold with an estimate above the range is `numerical_failure` and not `converged`.
- *Types.* The results `ClosedShell` and `ClosedShellSolution` accept the same pairs of scalar types as the functions.
- *Reach of the orthonormality test.* In the wide types, whose back end adds products one by one, two vectors with 32768 nearly equal products keep a defect above $2^{10}\epsilon$. In binary32 and 64 with OpenBLAS the same two vectors end with a defect below $\epsilon$, so the reason is tested in the wide types only.
- *Occupation in practice.* From 1s²2p² of Be the solver often stalls with `energy_rise` ([record](../verification/gausslet-rhf.md#be-2p)): `scf` ends at a higher stationary point of the energy in the trial space, a saddle point, which the test in step 4 rejects. The message is the intended one; the solver has no way to leave such a state, and the caller chooses another start.

<a id="implementation-c"></a>
## Test code for the reference energies (G3 part C)

No header and no function of the library belongs to it; see the [record](../verification/gausslet-rhf.md#part-c-record).

- [`test_reference_charges.cpp`](../../modules/gausslet_scf/tests/test_reference_charges.cpp) is route 1. One and two nuclei are the same sums on a grid of panels in $r$ or $\xi$ and nodes in $\eta$, with one $l$ and one node for one nucleus, so [`GRH-EQ-111`](../derivations/gausslet/gausslet-rhf.md#grh-eq-111) and [`GRH-EQ-113`](../derivations/gausslet/gausslet-rhf.md#grh-eq-113) share their code. The Coulomb matrix uses the potential, the exchange matrix the last line of [`GRH-EQ-113`](../derivations/gausslet/gausslet-rhf.md#grh-eq-113). Beyond the last node $T$ the integral over $1/((t^2-1)P_l^2)$ is the sum of $1/(nP_{n-1}(T)P_n(T))$ over $n>l$, all terms positive, from the Wronskian of the two solutions of Legendre's equation.
  The recurrence gives $P_n(T)\ge TP_{n-1}(T)$ for $T\ge1$ by induction, so each term is at most $T^{-2}$ times the one before. The sum stops after the smallest $k$ further terms with $T^{-2k}\le\epsilon^2$: with $T\ge2$, which is demanded, the rest is below $\epsilon^2$ times the first term of the shortest sum that is used. The denominators stay below $10^{283}$ at all sizes of the plan. The flags for overflow, invalid operation and division by zero are cleared before the grid is formed, sum included, and must be clear after it.
- [`test_reference_projection.cpp`](../../modules/gausslet_scf/tests/test_reference_projection.cpp) is route 2. The forms of [`GRH-EQ-112`](../derivations/gausslet/gausslet-rhf.md#grh-eq-112) in $x=1/\xi$ are lists of products of a function of $x$ and one of $\eta$; the same lists give the matrices of the polynomials, the matrix $A$ of [`GRH-EQ-114`](../derivations/gausslet/gausslet-rhf.md#grh-eq-114), the volume element on the grid and the integrals of the 1s functions. In $\eta$ the parts of $A$ are diagonal, so one Cholesky factor for each $l$ solves the equation. The exchange matrix is a square $4\pi Y^{\mathsf T}Y$ with $Y=L^{-1}b$, the Coulomb matrix uses the potential on the grid. The Fock matrix is damped by one half; its start is the field of two electrons in the lowest orbital of the one-electron operator, because the bare operator leaves 2s and 2p of one nucleus degenerate.
- *Both* return the sizes of the arrays that did the work, of products of functions both numbers, and the eigenvalues of $C^{\mathsf T}FC$ for the final Fock matrix. The argument `skipped` leaves that number of lowest orbitals empty. It is zero in every run of the plan; one makes a converged state with the wrong occupation, which the checker must refuse. Route 2 also returns the distance of the foci, from its first volume element, and has the command `path`: `solve`, then the first two matrices of the iteration and what they must consist of.
- [`reference.hpp`](../../modules/gausslet_scf/tests/reference.hpp) is what both routes share: arguments and output, no numerical code. Every argument is needed and none may be left over; the last line of a complete output is `end`.
- [`reference_gausslet.py`](../../tools/symbolic/reference_gausslet.py) has the sizes, the limits, the closed forms, the Gaussian inputs, the published numbers and the decisions, and states the interface of both programs. Printed numbers and limits are exact fractions there. Each run that passes its own test, those of the integrals and of `mahoqc-scf` included, writes a record: output as printed, arguments, digest of the program. [`accept`](../verification/gausslet-rhf.md#c-accept) needs the records of a system and evaluates every check of the plan from them; no verdict is stored and no program runs twice.
- The programs include `core` and `linalg` only and link nothing else of MahoQC; the test of the module boundaries demands both.
