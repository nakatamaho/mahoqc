# Verification of G3: closed-shell Hartree–Fock in the product basis

Plan of 2026-12-28, accepted by the owner the same day ([owner decisions](../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)). Part A is implemented, tested, reviewed and corrected ([record](#part-a-record)); part B is implemented, tested, reviewed and corrected, with a later [list of starts](#be-list) for Be and a later [rule for a rising energy](#b-kernels) by owner decisions ([record](#part-b-record)), the latter reviewed and its tests and texts [corrected](#b-kernels-review), and with [sizes for the longer history of `scf`](#b-history), reviewed and [corrected](#b-history-review); part C, both routes of the reference energies and the Gaussian rows, is implemented, tested, reviewed, and corrected twice ([review](#c-review)); the reviewer accepted the last corrections and the owner the part ([decisions](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-c), [record](#part-c-record)); part D, the error of the diagonal rule and the relaxation, is implemented, tested, reviewed by AI, corrected twice and accepted by the reviewer and the owner ([record](#part-d-record)); part E, the shares of the error, is implemented, measured, [reviewed by AI](#e-review), corrected in its text and accepted by the owner ([record](#part-e-record)). The owner accepted G3 on 2026-12-30. What is open for the closure is [below](#exit-criteria). Numbers marked *prototype* come from [private programs](../notes/gausslet/g3-gausslet-rhf-notes.md#prototype) and are planning data.
[Formulation](../formulation/gausslet/gausslet-rhf.md), [derivations](../derivations/gausslet/gausslet-rhf.md),
[design](../design/gausslet-rhf.md). The operators are covered by the [record of G2](gausslet-product.md).

## Correctness questions

**Source fidelity.** New since G2 are the remarks on relaxation and false states and the published energies of the four systems ([sources](../notes/gausslet/g3-gausslet-rhf-notes.md#sources-read)). A second reader compares them in part C.

**Mathematics.** The [symbolic program](../../tools/symbolic/verify_gausslet_rhf.py) checks the exact steps; its header names what it does not prove. It is registered with CTest since part A.

**Implementation.** By the oracles, invariances and mutations below.

<a id="known-numbers"></a>
## What was known when the limits were set

- *Frozen earlier*, 2026-12-24, before all prototypes of G2 and G3: the shares 0.4, 0.4 and 0.2 mEh and all other limits of the [promotion table](gausslet-integrals.md#promotion). None is changed.
- *Known now:* all numbers of the [prototype](../notes/gausslet/g3-gausslet-rhf-notes.md#prototype), for the four systems at $\gamma=0.28$ and 0.35. **The outcome of the gates is therefore expected and no blind prediction.** New limits follow from an estimate or the number format, or are marked *engineering*. **All engineering choices** were made after the prototypes, among them $\tau_{\mathcal R}=10^{-6}$, $\lambda=\frac12\lambda_1$, the 0.04 mEh for the relaxation, all limits for the references, the limits of updates and the goal of the finer preparation. The first limit for the rounding of the residual, $0.1\tau_{\mathcal R}$, would have excluded Be and LiH; $0.5\tau_{\mathcal R}$ was chosen after these estimates were seen.
- *Not known:* everything else, among it every comparison with the dense oracle and the finer preparation for H2, Be and LiH.

<a id="oracles"></a>
## Independent oracles

| Quantity | Production | Oracle |
| --- | --- | --- |
| $F_Cx$, energy parts | actions by factors | own index loops over the **same stored factors**, with at least 64 bits more than the tested type |
| Closed-shell solution, small sets | trial space, `scf::solve` | the checker's own dense program: complete diagonalization of the Fock matrix of order $N$, damped mixing of density matrices, 50 digits; neither trial space nor extrapolation |
| Local minimum | – | $\mathcal H$ of [`GRH-EQ-103`](../derivations/gausslet/gausslet-rhf.md#grh-eq-103) as a dense matrix |
| Two electrons without interaction | the solver with $P=0$ | twice the lowest root of $h$ from the solver of G2 |
| Energy of the physical problem | the whole chain | [two reference programs](#references); published numbers; Gaussian Hartree–Fock of MahoQC |
| Error of the diagonal rule | – | complete integrals of [G2](gausslet-product.md#diagonal-share) |

*Common inputs.* The dense oracle shares the stored factors with production; that these are right was the subject of G1 and G2. The reference programs share nothing with the gausslet line but the constants $Z$ and $R$, and `linalg`. Gaussian Hartree–Fock shares `scf::solve` with production, but not integrals or basis.

## Tests

<a id="small-sets"></a>
**Small sets.** $3\times4\times5$ functions, 60 in all: *D1*, charge 2 on a site, one orbital; *D2*, charges 3 and 1 off all axes, two orbitals. Integrals of production with six terms in binary32 and 64, three in the wide types. Two more with declared arrays: *D3*, $P=0$; *D4*, asymmetric numbers in which every pair of indices, axes and orbitals can be told apart. Declared arrays and random vectors come from seeds that the checker fixes and prints. *D5* is D4 with two orbitals whose products are tiny on every site: once so that only the exchange underflows, once with everything so small that the [rounding](../design/gausslet-rhf.md#rounding) must be withheld.
The default tests solve D1, D2 and D4 on $2\times3\times3$ sites, 18 functions; the 60 functions are used by default for actions and energies, and solved in `long` tests. The time of a dense solution with 50 digits is measured first in part B.

| Compared | Tolerance | Reason |
| --- | --- | --- |
| $F_Cx$ for random orthonormal $C$ and $x$, $n_o=1,2,3$; each energy part | the [count](../design/gausslet-rhf.md#rounding) times the positive sum, both formed by the checker | rounding only; the arrays are the same |
| Production's $4F_Cc$ against the derivative of the **oracle's** energy by the five-point rule $[E(-2)-8E(-1)+8E(1)-E(2)]/12$ with a step of one element | the same, plus the rounding of the four energies of the oracle with their factors | the rule is **exact** for a polynomial of degree four, so there is no step error. It tests the Fock operator; production's energy is tested in the row above |
| $\epsilon_{ab}$, residual and its part inside the space, as returned, against those of the oracle at the returned orbitals | the field `rounding` of the residual, and that field against the oracle's own positive form | tests what decides convergence. One case is built so that the part inside is not zero: it must be at most $0.18\tau_{\mathcal R}$ plus rounding, and `scf` must have received $\tau_{\mathcal R}/(2m)$ |
| Energy with the one-body term added, [`GRH-EQ-003`](../formulation/gausslet/gausslet-rhf.md#grh-eq-003) | must **differ** by $\frac12\sum\mathcal V_{\mathbf i\mathbf i}n_{\mathbf i}$ | documents what is not in the energy |
| Energy of the solution, D1, D2, D4, against the dense program | $2\|\mathcal R\|^2/\lambda_1$ of both, times 2, plus rounding and orthonormality of both | [`GRH-EQ-104`](../derivations/gausslet/gausslet-rhf.md#grh-eq-104) with $\lambda_1$ from the dense $\mathcal H$; the factor 2 for the higher orders. Compared only if $\|\mathcal R\|\le10^{-3}\lambda_1$; this must hold in all types but binary32 |
| Occupied space, spectral norm of the difference of the projectors (never single orbitals) | $4\|\mathcal R\|/\lambda_1$ of both, plus $8N\epsilon$ | first order, factor 4 for the higher ones |
| Lowest minimum: the dense program from 20 random starts, 18 functions, `long` | none may lie below the solution by more than the energy tolerance | a finite sample, no proof |
| D3 | $2\sum e_a[h]$, rounding and residual | the limit without interaction |
| D3 with $h=\operatorname{diag}(0,1,\dots)$, started from the second function only | `converged` with the **wrong** energy, residual zero | documents what the outcome does not say |
| $\eta_{\rm c}$ | formed again by the checker, rounding | |
| Actions counted, without a restart | exactly $m+kn_o$ and $\frac12m(m+1)+\frac12kn_o(n_o+1)$ for $m$ accepted vectors and $k$ updates; those of `rounding` apart | cost; and that nothing is skipped |
| Restart: the counts from the accepted vectors of each epoch in the history; the energy of every row | not above the last accepted one by more than the allowance | the rule of the [solver](../design/gausslet-rhf.md#solver) |

*Thresholds of these solutions*, hartree: $\tau_{\mathcal R}=2^{-6}$, $2^{-20}$, $2^{-60}$, $2^{-60}$ in the four types; the first is large because `scf` cannot do better for energies of some hundred hartree. The dense program must reach a residual of $2^{-80}$. If it does not, the test **fails**; it is not skipped. Where binary32 misses the condition on $\lambda_1$, only its actions, energies, residual and outcome are tested, and the record says so.

**Fields.** Each term of [`GRH-EQ-107`](../derivations/gausslet/gausslet-rhf.md#grh-eq-107) formed again from the records; the field between 1 and $1+2^{-18}$ of it, as in G2. With declared arrays that differ by known errors the change of the energy must stay below the field.

**Positive elements.** [GRH-AS-001](../derivations/gausslet/gausslet-rhf.md#grh-as-001): all elements for the small sets. For the four systems at $\gamma=0.28$ 400 rows are a **screen**, reported without a limit; the assumption stays unverified there and no gate uses it.

**Refusals and outcomes.** Each refusal and each reason for `stalled` of the design, the latter with declared arrays, also in the first update, where no solution may be returned. A run with the smallest allowed space and one with a large space give the same energy within the convergence estimates.

<a id="selection"></a>
**Which solution**, for every energy of the four systems that enters a row. Starts: *S1*, the s functions; *S2* and *S4*, the same functions times $1+\mathbf a\cdot\mathbf r+(\mathbf b\cdot\mathbf r)^2$ with fixed random $\mathbf a$, $\mathbf b$ for each function and start, which break every symmetry. For Be and LiH at the point also *S3*, a 1s and a 2p function, disturbed in the same way; for Be this is the [list](#be-list) of five draws S3.5 to S3.9.
S1, S2 and, where it applies, S3 are always run. Two solutions *agree* if their energies differ by at most $c(E_1)+c(E_2)$ ([below](#rows)) and their projectors by at most $4(\|\mathcal R_1\|+\|\mathcal R_2\|)/\lambda$. The stages are applied in this order, and nothing is chosen before the last one. What is missing or inconclusive at any stage makes the energy *unresolved*.

1. *Complete.* Every solution used is `converged` and has all fields; the rounding of its residual is at most $\frac12\tau_{\mathcal R}$ (*engineering*; *prototype* at most $0.13\tau_{\mathcal R}$). This holds for S4 and an escape too.
2. *Anchor.* The lowest computed energy; of equal ones the first in the order S1, S2, S3 (draws by their number), escape.
3. *Curvature.* $\lambda_1$ of the anchor must be positive; only then $\lambda$, $c$ and *agree* have a meaning. If it is negative, there is **one** escape: a new solution, started from the anchor displaced along the vector, joins the others, and the stages begin again. A second negative value: *unresolved*.
4. *Conflict.* If another solution has the energy of the anchor within $c$ of both, but another projector: *unresolved*.
5. *Choice.* S1, if S1 and S2 agree with the anchor and with each other. Otherwise the anchor, if S4 agrees with it. Otherwise *unresolved*. An S3 above the anchor by more than the sum of their energy allowances is recorded and has no further effect.
6. *Last tests.* The chosen solution must be even in $x$ and $y$ within the limit for projectors, because the programs of G2 need this. If it is not the anchor, its own $\lambda_1$ must be positive too and is the one that the rows use.

<a id="be-list"></a>
*The five draws of S3 for Be.* Owner decision of 2026-12-28, 18:15 JST ([notes](../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)), written here before the runs of this list. With one draw the rule above leaves Be unresolved, because its first draw [stalls](#be-2p); draws 0 to 4 had been run by then, with a rule that is withdrawn.

- S3 is the draws 5, 6, 7, 8 and 9 of the same scheme, at both $\gamma$: the generator is seeded with the text "20261228 Be S3 5" to "20261228 Be S3 9", the functions are 1s with exponent 4 and 2p with exponent 1.
- All five are always run, also after one that converged.
- Every one that converges takes part in the stages as an S3 solution.
- One that ends `stalled` is recorded with its reason and its last accepted energy, and has no further effect.
- If none of the five converges, the energy is *unresolved*.
- Every other end (limit of updates, a missing field, an error) is judged by the first stage: *unresolved*.
- Draws 0 to 4 are evidence and take no part.
- S1, S2 and S4 of all systems and S3 of LiH keep one draw, and a stall of theirs makes the energy *unresolved*.

*Not blind in one place.* Draw 5 at $\gamma=0.35$ had been run by the implementer before the decision, once, as a side result of another test: it converged to $-14.572061$ hartree, the energy of S1. That was not reported and was found after the decision, in the search for earlier runs before this list was started. The list was not changed for it. So at 0.35 it was known beforehand that at least one draw converges; no earlier run of the other nine was found. The owner was told after the runs and confirmed the list with this knowledge the same day.

S1 alone is never enough, because it keeps its symmetry. A row that needs an unresolved energy is unresolved, not passed, and the owner is told. A failed identity or mutation is a **failure**.

$\lambda_1$ is computed at the point for both $\gamma$; the other energies use that of the point with the same $\gamma$ and omit its tests. It comes from an iteration with [`GRH-EQ-103`](../derivations/gausslet/gausslet-rhf.md#grh-eq-103) from three start vectors without symmetry: at most 60 steps, residual at most $10^{-3}$ hartree, the three values equal within 1 % and farther from zero than their residuals; otherwise it is inconclusive. It approaches from above, so a positive value is local evidence and no certificate. The iteration is checked on D2 against the dense $\mathcal H$.
The chosen solution agrees with the lowest computed candidate within these tolerances. This is no proof of a global minimum.

<a id="h-control"></a>
**Neutral H**, one electron, $\gamma=0.35$ and 0.28; $c$ is the lowest root from the solver of G2.

| Compared | Limit |
| --- | --- |
| $Jc-Kc$ from the public operators | zero in every bit: both form the same products |
| $\frac12c\cdot(J-K)c$ | zero, exactly |
| $E$ against the floor [`GPB-EQ-105`](../derivations/gausslet/product-basis.md#gpb-eq-105), and $E+\frac12$ against the energy of [part A of G2](gausslet-product.md#part-a-record) | that limit; equal within both uncertainties |
| $x\cdot(J-K)x$ for ten vectors orthogonal to $c$ | reported; not negative on small sets without a negative element, less rounding |
| $(cc\vert cc)_{\rm d}$ less its complete integral | reported: the error that $J$ and $K$ share |
| Closed-shell solver with this molecule (part B) | refused |

<a id="invariances"></a>
**Invariances**, binary64: LiH at $\gamma=0.35$ along $x$, $y$, $z$; H2 reflected; order of the nuclei of LiH (the cores differ); a translation by a dyadic vector; a rotation among the starting vectors. Energies agree within the sum of both $u_E$, roundings and $2\|\mathcal R\|^2/\lambda_1$. Factors made again from [exported data](../design/gausslet-product.md#export) give the same bits.

**Virial relation.** [`GRH-EQ-110`](../derivations/gausslet/gausslet-rhf.md#grh-eq-110), diagnostic without a limit: $-V/T$ for He and Be; for H2 and LiH the kinetic energy against that of the reference.

**Variational behavior.** From $B=10$ to 20 the map, the sum and the functions of the smaller box are the same. $h$ and $\mathcal V$ of the smaller box are therefore blocks of the larger ones, and orbitals continued by zeros keep their $F_{\rm d}$, with the diagonal rule too. So $E_{\rm d}(20)\le E_{\rm d}(10)$ plus rounding, $u_E$ and convergence of both is required.
From $\gamma=0.35$ to 0.28 the spaces are not nested. $E_{\rm d}$ itself may lie below the limit energy, because the rule is not variational. With the complete interaction and $1/r$ it could not, so $\Delta E_{\rm b}\ge-u_{\rm b}$ is required in the [row](#rows) of the basis. This is a test of consistency and no proof; a violation is an error to be found.

<a id="references"></a>
## References for the physical problem

Fixed now: point nuclei, no relativity, H2 at $R=1.4$ and LiH at $R=3.015$ bohr exactly, atoms at one site. These are the geometries of G1 and G2.

**Two own programs**, test code in C++ with `linalg`, by two routes that share the Hartree–Fock equations, the symmetry of the orbitals and for two nuclei the coordinates, but neither the potentials, the functions, the domain nor the self-consistent iteration:

- *Route 1:* charges inside a surface, [`GRH-EQ-111`](../derivations/gausslet/gausslet-rhf.md#grh-eq-111) for He and Be, [`GRH-EQ-112`](../derivations/gausslet/gausslet-rhf.md#grh-eq-112) and [`GRH-EQ-113`](../derivations/gausslet/gausslet-rhf.md#grh-eq-113) for H2 and LiH; Laguerre functions, panels to an outer end with a tail, extrapolation of Fock matrices. It gives $E_{\rm ref}$.
- *Route 2:* [`GRH-EQ-114`](../derivations/gausslet/gausslet-rhf.md#grh-eq-114), one linear equation for the potential on a finite domain, polynomials in $1/\xi$, the Gauss orders given there, no cumulative integral and no tail, damped iteration. All **four** systems, the atoms with $Z_2=0$ and axial orbitals. It is written by another session than route 1, from the equations.

Sizes, fixed now; *functions* are radial by angular (route 1 for atoms: radial), $\alpha$ is the decay constant in $r$ or $\xi$.

| System | Route 1: functions; $\alpha$; Gauss order of the panels; nodes in $\eta$; largest $l$ | Route 2: orbitals; potential; $R$ of the coordinates | Route 2, smaller |
| --- | --- | --- | --- |
| He | 32; 1.7; 24 (binary128) | 56 by 14; 82 by 24; 0.8 | 48 by 12; 70 by 20 |
| Be | 32; 2; 24 (binary128) | 54 by 22; 80 by 36; 2 | 44 by 20; 64 by 32 |
| H2 | 20 by 14; 1.5; 18; 50; 40 | 54 by 12; 80 by 22; 1.4 | 44 by 10; 64 by 18 |
| LiH | 26 by 20; 3; 18; 60; 60 | 50 by 20; 80 by 34; 3.015 | 40 by 18; 64 by 32 |

Panels of route 1 end at $1.5^k/(8Z)$ bohr below 60 bohr for atoms, and at $\xi=1+1.6^k/8$ up to the first $\xi-1\ge45/\alpha$ for two nuclei, $k=0,1,\dots$ Route 1 is in binary64 where nothing else is said, route 2 always. Both iterate to a residual of at most $10^{-7}$ hartree. They must pass, before their energies are used:

| Check | Limit |
| --- | --- |
| Overlap, kinetic energy and attraction of 1s functions, on either nucleus where there are two | closed forms, $10^{-11}$ hartree |
| Repulsion of $a^2$, $b^2$ and of $a^2-b^2$, which **changes its sign**; $a$, $b$ are 1s functions with exponents 1 and 2.7, by route 2 and by route 1 for two nuclei at the two foci, by route 1 for atoms both at the nucleus | closed forms, $10^{-10}$ hartree. At the foci **all** $l$ count, and $a^2-b^2$ has no charge but a dipole moment $R$. A lost tail for $l=1$ changes its repulsion by about $R^2/r^3$, above $10^{-4}$ hartree for H2 and LiH at the outer end $r$ of route 1. *Prototype* of route 2: within $10^{-13}$ |
| Lowest one-electron energy | [`GPB-EQ-112`](../derivations/gausslet/product-basis.md#gpb-eq-112), $10^{-9}$ hartree |
| Virial relation of the atoms, with [`GRH-EQ-110`](../derivations/gausslet/gausslet-rhf.md#grh-eq-110) | $\lvert2+V/T\rvert\le2\sqrt{u_{\rm ref}/T}$. The best scaling of the orbitals lowers the energy by $\frac T4(2+V/T)^2$, so a larger value would prove $u_{\rm ref}$ too small |
| **Route 1 against route 2**, all four systems | $10^{-8}$ hartree. *Prototype:* $5\times10^{-10}$ for Be, below $2\times10^{-11}$ for the others |
| Route 2, large sizes, with 8 more Gauss nodes both ways | $10^{-11}$ hartree. *Prototype* for the **smaller** sizes of Be and LiH: no change in 13 decimals |
| $u_{\rm ref}$: the difference of the two routes, plus the change of route 2 from its smaller sizes, plus ten times the largest change of route 1 when **each** parameter is changed alone and once all together: functions by 4 in $r$ or $\xi$ and by 2 in $\eta$, the decay constant by a fifth both ways, order of the panels by 4, panels halved, nodes in $\eta$ and largest $l$ by 10, outer end by a fifth | at most 0.005 mEh |

The limits are *engineering* ones. $u_{\rm ref}$ is an estimate; the second route is there for errors that no change of a parameter shows, like the [error of the prototype](../notes/gausslet/g3-gausslet-rhf-notes.md#reference-pilot).

*Order.* Sizes, limits and rules of this section are frozen when this plan is accepted. $E_{\rm ref}$ and $u_{\rm ref}$ are entered in the record of part C, reviewed and committed before part E forms any share, and are not changed afterwards without a new review of the reference itself.

<a id="published"></a>
**Published numbers**, a second check of $E_{\rm ref}$, read in the [papers](../notes/gausslet/g3-gausslet-rhf-notes.md#published-sources). The geometries are ours.

| System | Published, hartree | Source | Allowed difference from $E_{\rm ref}$, beyond $u_{\rm ref}$ | *Prototype*, $E_{\rm ref}$ less published |
| --- | --- | --- | --- | --- |
| He | −2.861 679 995 612 24 | [Cinal (2020)](../references/bibliography.md#cinal-2020), Table 3 | $10^{-12}$ | $4\times10^{-14}$ |
| Be | −14.573 023 168 316 40 | the same | $10^{-12}$ | below $10^{-9}$, the last digit kept |
| H2, 1.4 bohr | −1.133 629 571 5 | finite differences, extrapolated, quoted by [Mitin (2000)](../references/bibliography.md#mitin-2000), p. 010501-4 | $10^{-9}$, which also covers the finite-element value there and Mitin's own on p. 010501-3 | $3\times10^{-11}$ |
| LiH, 3.015 bohr | −7.987 352 4 | [Laaksonen et al. (1986)](../references/bibliography.md#laaksonen-1986), p. 336, Table 8 | $5\times10^{-7}$, five units of the last figure, which the paper calls uncertain | $2\times10^{-7}$ |

*Note added 2026-12-29, after the [second reading](#c-reading); no number changed.* The allowed differences are margins of G3 for a comparison, not bounds of the papers. Those of He and Be are wider than the rounding of the tabulated totals. That of H2 covers the spread of the quoted values, the uncertainty of the finite-element value included. For LiH it is five units of the last figure, because the authors flag that figure and give no bound.

A disagreement stops the evaluation of the share for this system until it is explained. For Be the state is the symmetric restricted one of Cinal, not the lower unrestricted solution with broken symmetry of [Ivanov (1998)](../references/bibliography.md#ivanov-1998).

<a id="gaussian"></a>
**Gaussian Hartree–Fock of MahoQC.** `mahoqc-scf`, binary64, spherical functions, uncontracted shells in the input, thresholds $10^{-7}$ and $10^{-10}$ hartree for gradient and energy. Exponents $\alpha_0b^k$, $k=0,\dots,K_l-1$, fixed here:

| System | Shells $l$: $(\alpha_0,b,K_l)$ | Functions | *Prototype*, above $E_{\rm ref}$, mEh |
| --- | --- | --- | --- |
| He | s (0.06, 1.75, 26) | 26 | 0.00004 |
| Be | s (0.025, 1.75, 28) | 28 | 0.0010 |
| H2, each nucleus | s (0.04, 2.1, 16), p (0.12, 2.2, 6), d (0.35, 2.4, 3) | 98 | 0.0048 |
| LiH, Li | s (0.02, 2, 22), p (0.04, 2.2, 8), d (0.12, 2.4, 4) | 66 | |
| LiH, H | s (0.03, 2, 17), p (0.08, 2.2, 6), d (0.25, 2.4, 3) | 50 | 0.0076 |

A finite basis with exact integrals is variational, so $E_{\rm G}\ge E_{\rm ref}-u_{\rm ref}-10^{-8}$ hartree is required, and $E_{\rm G}-E_{\rm ref}\le0.02$ mEh too; $10^{-8}$ and 0.02 are *engineering* allowances. This is an independent check of functions and integrals. No symmetry is imposed on LiH and H2 beyond that of their s, p and d functions; He and Be have s functions only, so their orbitals are spherical here too, and the row says nothing on a lower energy with broken symmetry. It does not prove $u_{\rm ref}$. $E_{\rm d}-E_{\rm G}$ is reported and decides no share.

<a id="rows"></a>
## Rows of the promotion table

For the candidate (W652, one stage, unit width, $\gamma_0=0.28$, $f_{\rm c}=1$, $\ell=B=10$, `both`), binary64, $\tau_{\mathcal R}=10^{-6}$ hartree, separately for He, H2, Be and LiH. Each start of each energy has its own process; a further test [chooses](#selection) the solution. Two estimates belong to each energy $E$, and $u=u_E+c$:

- $c(E)$: the field `rounding`, plus $2(\|\mathcal R\|+u_{\mathcal R})^2/\lambda$ with the rounding $u_{\mathcal R}$ of the residual and $\lambda=\frac12\lambda_1$ from the point at the same $\gamma$. Without a positive $\lambda_1$ there is no $c$ and no row;
- $u_E(E)$: the estimate [`GRH-EQ-107`](../derivations/gausslet/gausslet-rhf.md#grh-eq-107) of the arrays.

The shares divide the error as in the [table of the formulation](../formulation/gausslet/gausslet-rhf.md#shares), and the [attribution](gausslet-integrals.md#attribution) of G1 holds but for one [joint row](#steps), approved by the owner. Every difference of two energies carries $c$ of **both** ends. The same $c(E_{\rm d})$ in many rows is a reserve, in all below 0.01 mEh (*prototype*). Shares are never added to each other or compared with a total.

**Basis and box**, at most 0.4 mEh: [`GRH-EQ-011`](../formulation/gausslet/gausslet-rhf.md#grh-eq-011) with the finer sum ($10^{-12}$, 150 bohr, $1.6\times10^5$). $\sigma_B=|E_{\rm d}'(B=20)-E_{\rm d}'|+u+u$ of both, $\sigma_\ell$ in the same way with $\ell=3$, all with the finer sum too: reserves, because $\Delta E_{\rm b}$ contains margin and spacing already. The three rows of the sum below stay.

**Diagonal rule**, at most 0.4 mEh: $|\Delta E_{\rm d}(C_{\rm d})|+U+\varrho_+$. $\Delta E_{\rm d}$ and $U$ by the program, the rules, the sizes, the [uncertainty](gausslet-product.md#uncertainty) and the records of part C of G2, for the self-consistent orbitals, Coulomb and exchange apart, both sides with the same kernel. Verdicts *value*, *upper magnitude* and *unresolved* as there, with $U+\varrho_+$ in place of $U$. The orbitals are made even in $x$ and $y$ bit by bit, and orthonormalized. This one representative is $C_{\rm d}$ on both sides, in the relaxation and in the metric. $\hat F_{\rm d}(C_{\rm d})$ is evaluated again with the same computed arrays as $E_{\rm d}$; the absolute change must not exceed $c(E_{\rm d})$ and belongs to the rest; its residual is computed again, with the same demand on the rounding, and must be at most $2\tau_{\mathcal R}$.

<a id="diagonal-division"></a>
*Note added 2026-12-29, when part E started* ([owner decision 1 on part D](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-d)); no number, limit or rule changed. This row is divided between two parts, because the [parts](#parts) ask part D for verdicts and also say that no share is formed before E. Part D gives the signed error, $U$, $\varrho_+$ with the decision whether it may be added, and how the error may be quoted.
Part E forms the sum $|\Delta E_{\rm d}(C_{\rm d})|+U+\varrho_+$, compares it with 0.4 mEh, gives the outcome, and tests that the error with the weights of the farther site exceeds the gate. The sums had been seen before E began ([record](#d-share)), so this row is not blind.

<a id="relaxation"></a>
*Relaxation.* $\varrho_+$ of [`GRH-EQ-108`](../derivations/gausslet/gausslet-rhf.md#grh-eq-108) with $\lambda=\frac12\lambda_1$ and $\delta_a$ from [`GRH-EQ-109`](../derivations/gausslet/gausslet-rhf.md#grh-eq-109), with $\|\mathcal R\|+u_{\mathcal R}$ for $\|\mathcal R\|$. So the whole share is an estimated upper magnitude and no bound.

- *Decision rule, fixed now:* if $\varrho_+\le0.04$ mEh, a tenth of the share (*engineering*), it is added. If it is larger, the system is unresolved and the owner is asked about a self-consistent calculation with the complete interaction.
- *Checks of the open function:* $\sum_{\mathbf i}c_{\mathbf ia}(\chi_{\mathbf i}f_b|cd)=(ab|cd)$ of the same rule within $2^{-40}$ of the absolute terms, for all systems; **every element** against dense complete integrals from panels on the small set D of G2 (18 functions); and for He at 0.28 a second run with the coarse rule (a) and the cut 60, whose $\delta$ may differ from the first by at most a tenth of $\|\delta\|$, because the first check does not see the part of $\delta$ that is used.
- *Check of the estimate:* on that small set the dense program finds $\min F$ with the complete integrals. $F_{\rm d}(C)-\min F-\Delta E_{\rm d}(C)$ must be between zero and $\varrho_+$, within rounding.

<a id="rest"></a>
**Rest**, at most 0.2 mEh: the sum of these rows. By the frozen [attribution](gausslet-integrals.md#attribution) each refinement is made **alone**, with a new calculation; the finer preparation is not. A row is the absolute change of the energy plus $c$ of both ends. The last two are estimates.

| Row | Refinement, or number | *Prototype*, mEh, changes without the allowances of both ends |
| --- | --- | --- |
| Tolerance of the sum | $10^{-12}$ | the three together at most $1.8\times10^{-4}$ |
| Range of the sum | 150 bohr | |
| Largest node of the sum | $1.6\times10^5$ | |
| Halo | 4 more sites, by the request of G1 | – |
| Window | 4 more nodes, by the request of G1 | – |
| **Joint:** finer preparation | steps, arithmetic, line and map, halo, windows, cuts [together](#steps) | $3\times10^{-10}$ for He |
| Budget of the transfer | the amplitudes of the binary128 line, rounded once, in the binary64 line; preparation in binary64 with the same request. Halo, windows and accepted steps of all arrays must be those of production | 0 for He |
| Metric | $2(\delta_{\mathcal S}+\|C^{\mathsf T}C-1\|)\sum_a\lvert\epsilon_a\rvert$, normalization, first order of [`GRH-EQ-106`](../derivations/gausslet/gausslet-rhf.md#grh-eq-106); **plus** $2\delta_{\mathcal S}\sum_ac_a\cdot\hat Tc_a$, the identity for the transverse overlaps in the kinetic form, [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114). For $C_{\rm d}$; the norm is replaced by $n_o$ times the largest element | at most $5.2\times10^{-7}$ (Be) |
| Rounding and convergence of $E_{\rm d}$ | $c(E_{\rm d})$ | at most $3\times10^{-4}$, nearly all rounding |

Halo, window and transfer are contained in the joint row as well: reserves. The two metric terms are charged once, because every calculation has the identity as metric and no refinement shows them. The other parts of $u_E$ are not added, because the rows measure the same errors. Instead each change by halo, window, transfer and finer preparation must be at most $u$ of its two energies together, each with the records of its own arrays, conversion included; otherwise the estimate of the arrays is wrong, and the error is to be found.

<a id="steps"></a>
*Finer preparation, a joint row.* In the [request of G1](../design/gausslet-integrals.md#error-control) the goal alone chooses the steps, together with halo, windows, cuts and rules. So one finer preparation is compared with production: goal $2^{-68}$ in binary128, the weakest with 14 nodes for each site and the step 0.305 in the scaled distance in place of 12 and 0.35, rounded once to binary64. The row is the absolute **net** change of the energy plus $c$ of both ends; the estimate $u_E$ of production stands beside it.
**This departs from the frozen rule "one at a time".** The row does not show the effect of the steps alone, and opposite changes inside it can cancel. The owner [approved the departure](../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions) for this row on 2026-12-28.
The records must show, for every array that both prepare by the same rule, a smaller accepted step than in production and a halo and a window (in the scaled distance) that are not shorter. If not, the row is unresolved too.
*Division.* The public functions of G1 take any list of exponents. So each axis is prepared in several processes, every $k$-th term in one, and a last test puts the arrays together with the public constructor of the factors. A retry halves the step for a whole list, so the division is recorded.
*Cost:* about 8 hours of processor time in some 40 processes for the four systems, scaled for H2 and Be from the [pilot](../notes/gausslet/g3-gausslet-rhf-notes.md#steps-pilot).

**Smoothness**, reported: change of $E_{\rm d}$ and of the shares of the basis and of the diagonal rule from $\gamma=0.35$ to 0.28, and the ratio of the errors. At 0.35 Be and LiH are expected to **miss** the share of the basis; that is no failure of a test. The rest is formed at 0.28 only.

*Outcome.* A share above its limit at 0.28 fails for the candidate, and the owner is told; it is not repaired by a change of the limit or of the settings. A share that cannot be formed is *unresolved* and never passed. No default follows from any row.

| Share at 0.28, *prototype*, mEh ($\varrho_+$ for $\Vert\mathcal R\Vert=10^{-6}$) | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| $\lvert\Delta E_{\rm b}\rvert$ | 0.0426 | 0.0173 | 0.2399 | 0.1088 |
| with the reserves $\sigma_B$ and $\sigma_\ell$, before uncertainties | 0.046 | 0.019 | 0.249 | 0.111 |
| $\lvert\Delta E_{\rm d}(C_{\rm d})\rvert$ | $1.8\times10^{-5}$ | $8\times10^{-6}$ | $2.9\times10^{-5}$ | $3.0\times10^{-5}$ |
| $\varrho_+$ | $3.1\times10^{-8}$ | $2.9\times10^{-8}$ | $7.6\times10^{-7}$ | $3.3\times10^{-7}$ |

<a id="mutations"></a>
## Mutations

| Mutation | Required failing check |
| --- | --- |
| Exchange with factor 2, $\frac12$ or the wrong sign | $F_Cx$, energy, H control |
| Coulomb without the factor 2 | $F_Cx$ |
| Pair $a\ne b$ used for one orbital only | $F_Cx$, $n_o=2$ |
| Pair $a\ne b$ counted once in the energy only | energy parts, $n_o=2$ |
| Weights on one side only | $F_Cx$ with D4 |
| One-body self-interaction term added to the energy only | energy parts |
| $N$ lost in the count of the rounding; the rule for withholding lost | count on made-up numbers; D5 |
| Interaction left out of the residual, right in the energy | returned residual |
| $\epsilon_{ab}$ for $a\ne b$ left out of the residual | returned residual, two orbitals of different energy rotated just before it is formed |
| Integrals of the small problem as $(pr\vert qs)$ in place of $(pq\vert rs)$ | energy in the space against $F_{\rm d}(\mathcal XY)$, D2 |
| Potential of a pair with an old vector not formed | count of the actions; dense solution |
| Residual taken from the small problem and not formed afresh | returned residual, with an error outside the occupied space put into the stored image of the space, not into the fresh one |
| First update fails and the start is returned as a solution; last failed attempt missing in the history | outcomes |
| Threshold of the small problem equal to $\tau_{\mathcal R}$; energy not tested; reason of `stalled` lost | the case with a part inside the space; declared arrays with a higher stationary point; outcomes |
| Previous orbitals lost at a restart; coordinates of the start wrong | first energy after the restart |
| Preconditioner replaced by 1 | limit of updates: 11 for He, H2 and Be, 15 for LiH with S1 (*prototype* 7, 8, 7, 10). Part B first confirms that the fault exceeds it |
| Convergence tested on the energy | a start with a small change of energy and a large residual |
| Nuclear repulsion counted twice or not at all | energy parts with two nuclei |
| Relaxation with $\|\delta\|$ in place of its square, without the residual, or without the projector | small set; made-up numbers |
| *Route 1:* tail beyond the last node only for $l=0$; attraction with $\xi+\eta$ and $\xi-\eta$ exchanged; one $l$ left out; $2l+1$ missing | closed forms of the integrals |
| *Route 2:* factor $1/x^2$ of $\mathrm{d}\xi$ lost; $4\pi$ missing; exchange with the density of one orbital | the same; route 1 |
| Sign or part of [`GRH-EQ-011`](../formulation/gausslet/gausslet-rhf.md#grh-eq-011) or of a row wrong, one end of a difference without its uncertainty, limits from both sides | made-up numbers |
| A stage of the [choice](#selection) left out or moved; joint row passed without approval, or with an equal step | made-up records: S2 lower by one unit in the last place; S3 with equal energy and other projector; S4 without a field; $\lambda_1=0$; escape failed or negative again; exact ties |

<a id="parts"></a>
## Parts and acceptance

Each part is implemented, reviewed, recorded and committed alone; only its own tests run. Default tests below 30 s; `long` below 30 minutes and 2 GiB, one thread each, at most 16 together.

*Admission.* A `long` test is registered only if its measured time, among 15 others on this host, is at most **15 minutes** and its largest memory 1.5 GiB; a default test at most 15 s in every build in which it is default. A preparation that others need counts as a test of its own. What is larger is divided first. If that is impossible, work stops and the owner is asked. Each part begins with the measurement of its largest cases, in the wide types and with sanitizers too.

- **A, determinant.** `determinant.hpp`, `errors.hpp`; the symbolic program is registered. *Accept:* $F_Cx$, energies, derivative, fields, rounding, H control with the public operators, refusals of these functions, on the small sets in all four types; the H control for the full system in binary64. *Tests:* small sets, default in binary32 and 64, wide types `long`; H control 2 minutes, `long`.
- **B, solver.** `solver.hpp`. Depends on A. *First step:* times of the dense program on 18 and 60 functions with 50 digits, and of the small sets in the wide types with sanitizers; $\lambda_1$ of D1, D2 and D4 against the condition for binary32; the number of updates without a preconditioner. *Accept:* dense solutions, counts, restart, outcomes, refusal of H, the [choice of the solution](#selection) with $\lambda_1$, invariances; energies of the four systems at both $\gamma$. *Tests:* small sets default in binary32 and 64, `long` in the wide types (three terms); one `long` test for each system, $\gamma$ and start: 1 to 4 minutes, below 0.5 GiB. No comparison with a physical reference here.
- **C, references.** Test code only; independent of A, B and D. *Accept:* the checks of [both routes](#references), published and Gaussian rows, and the record of $E_{\rm ref}$ and $u_{\rm ref}$, reviewed. *Tests:* references `long`, up to 1.6 minutes for each run of route 2 (*prototype*); Gaussian: He and Be default, H2 and LiH `long`, half a minute and at most 1.42 GiB (*prototype*).
- **D, diagonal rule and relaxation.** Test code only; needs B. *Cost pilot first:* the open function of [`GRH-EQ-109`](../derivations/gausslet/gausslet-rhf.md#grh-eq-109) with the **folded** density for LiH at 0.28, one thread, with its memory. A potential is a sum over independent terms and is divided into two or more processes where it exceeds the admission. *Accept:* the four systems at both $\gamma$, their verdicts, the rule for the relaxation, all identities. *Tests:* 60 of the kind of G2 (3 to 13 minutes each) and one or more for each potential.
- **E, shares and closure.** Needs B, C and D. *Cost pilot first:* the [finer preparation](#steps) for one axis of Be and the long ones of H2 and LiH, with the assembly. *Accept:* the energies with the finer sum, all rows, the complete table for the four systems, smoothness; open items; whole suites, exit review. *Tests:* about 16 energies for each system, 1 to 5 minutes for each start, and the parts of the preparation.

Order: A, B, then C and D in any order, then E. No share is formed before E. The [exit criteria](../../ROADMAP.md#exit-criteria) 6 and 8 are treated as for G0 to G2 ([owner decision](../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)).
In the CI run the default tests and, in the job `long`, the tests in binary64 that need no wide type. Part D and the finer preparation need binary128 and Release and run on the development host only, as part C of G2.

<a id="part-a-record"></a>
## Part A record

2026-12-28, AI assistance: Pi, Claude Opus 5.6 (implementation). Two reviews by Pi, GPT 6.3 Astra and two judgements with corrections by Pi, Claude Opus 5.6 [followed](#a-review); no human has reviewed it, and the CI has not run it. The [probe](../../modules/gausslet_scf/tests/test_determinant.cpp) prints numbers of production only; the [checker](../../tools/symbolic/determinant_gausslet.py) owns all expected values. No limit of the plan and no header of G1, G2 or `scf` was changed.

**Groups.** D1, D2 and D4 have $3\times4\times5$ functions; random orthonormal orbitals, $n_o=1,2,3$, seed 20261228.

| Group | Content | Sets |
| --- | --- | --- |
| `values` | $F_Cx$ on the orbitals and, by `MeanField`, on two more vectors; energy parts; $\epsilon_{ab}$, residual and its norm; both rounding fields; the energy with the one-body term must differ; every bit again from the images of the operators of G2, in the order of the [sums](../design/gausslet-rhf.md#rounding) | D1, D2, D4 |
| `derivative` | five-point rule in integers: every element for $n_o=1,2$, 20 random elements for each of three orbitals | D1, D2, D4; wide types D2, D4 |
| `fields` | the six fields again from the records, also for two orbitals that are not orthonormal; for D4 three sets of arrays that differ by known errors | the same |
| `spin` | sign of every element of $\mathcal V$; $x\cdot(J-K)x$ against the sum of squares of [`GRH-EQ-105`](../derivations/gausslet/gausslet-rhf.md#grh-eq-105); $Jc=Kc$ in every bit | the same; wide types D4 |
| `tiny` | D5 | declared arrays |
| `rounding` | one function with a single number near the end of the range; an attraction that vanishes beside a nuclear repulsion, and beside a kinetic energy; counts, ranges and conditions on made-up numbers; the row whose cancellation hides a residual | declared arrays |
| `sums` | norm of one large and 12142 small elements; a norm below the normal numbers; defect of a column with 12143 small elements before and after a one, and of two columns; [compensated sums](../design/gausslet-rhf.md#compensated) with cancellation against exact ones | six and 12144 functions |
| `nuclei` | two nuclei below, at and above the limit of the relative [distance](../design/gausslet-rhf.md#rounding); two that `system` refuses, and 59 in binary32, with the size of the largest allocation before the refusal (not counted with sanitizers) | six and 12144 functions |
| `refusals` | 43 forbidden calls in binary64, each followed by an allowed one with unchanged results; 7 without an interaction; 7 for a view of $2^{60}$ rows and no column or a workspace of another plan, with the size of the largest allocation before the refusal (not counted with sanitizers) | six and 60 functions |
| `unprepared` | factors of production without an interaction | six functions |
| `control`, `complete` | [neutral H](#h-control) at both $\gamma$; $(cc\vert cc)$ with its complete integral | binary64 |
| `boundaries` | includes and links | – |

**Largest ratio to the limit**, all types and builds:

| Compared | Ratio |
| --- | --- |
| $F_Cc_a$; Coulomb and exchange operator; $h+2J-K$ | 0.075; 0.085 and 0.082; 0.071 |
| Energy; its parts | 0.013; 0.032 |
| $\epsilon_{ab}$; elements of the residual | 0.028; 0.032 |
| Error of the energy and of the residual against the fields `rounding` | 0.021; 0.014 |
| Returned norm against the returned vectors | 0.20 |
| Defect of the orbitals above the exact one, against its own bound | 0.73 |
| Compensated sums against their bound | 0.38 |
| Derivative of the energy | 0.075 |
| Change by known errors against the fields of the arrays without `metric` | 0.018 |
| $x\cdot(J-K)x$ against the sum of squares | 0.012 |

The fields of the arrays and of the orthonormality, the latter with the exact defect, agree with the own formulas within $2^{-18}$, the rounding fields with the own positive form within 1 %, from above. No element of $\mathcal V$ of D1 and D2 is negative, so [GRH-AS-001](../derivations/gausslet/gausslet-rhf.md#grh-as-001) holds there; D4 has negative ones on purpose. The hidden residual is computed as 0 where 0.866 is exact; its field is 351.

**Neutral H**, binary64, 95 terms:

| $\gamma$ | $N$ | $E$, hartree | $E+\frac12$, mEh | $(cc\vert cc)$ by the rule, hartree | less the complete integral, mEh | $x\cdot(J-K)x$, ten vectors, hartree |
| --- | --- | --- | --- | --- | --- | --- |
| 0.35 | 15625 | −0.499969235626 | 0.030764 | 0.624945280742 | $9.1\times10^{-5}$ | 0.266 to 0.549 |
| 0.28 | 35937 | −0.499992106970 | 0.007893 | 0.624986797406 | $1.0\times10^{-5}$ | 0.273 to 0.692 |

$Jc=Kc$ in every bit, so the energy of the electron with itself is exactly zero. Both energies are above the floor and agree with [part A of G2](gausslet-product.md#part-a-record) (ratio 0.008). The difference from the complete integral has no uncertainty of its own.

**Runs.** Development host with other load, private image with Ubuntu 26.04, GCC 15.2, Clang 21.1, Python 3.14, mpmath 1.3, SymPy 1.14; 16 tests at a time; final code after the second [corrections](#a-review). Selection: `gausslet-rhf-*`, `symbolic-gausslet-rhf` and the tests that prepare their line data. The first two builds ran at the same time, and so did the last two.

| Build | Passed | Time, s | Longest tests of this part, s |
| --- | --- | --- | --- |
| Clang Release, binary32 and 64 | 39 of 39 | 23 | below 15 |
| GCC Debug, binary32 and 64 | 31 of 31 | 25 | below 15 |
| GCC Release, all types, `long` | 73 of 73 | 405 | 399, `256-values-d2`; `complete` 153 and 195; `control` 30 and 45 |
| GCC Debug with sanitizers, all types, `long` | 74 of 74 | 452 | 309, `113-derivative-d2`; pieces of the control 224 to 287, `control` 48 and 76; `256-nuclei` 118 |

*Costs.* The largest memory measured was 0.85 GiB (MPFR-256 with sanitizers), otherwise below 0.6 GiB. D1 and D2 are `long` with sanitizers, in binary64 in every Debug build (21 to 28 s, above the limit of 15 s).

*Divided after the review:*

- **Neutral H with sanitizers.** In one process it took 901 s, above the limit of 15 minutes, 780 of them for the preparation of the factors. Now four processes prepare every fourth term each and a fifth joins the arrays, both $\gamma$. For 0.35 the joined factors were compared once with those of one preparation: all elements agree in every bit, 9 error estimates differ by at most $5\times10^{-16}$, because the list of exponents enters them. The complete integral is registered only in Release with binary128.
- **D5 with MPFR-256.** The time went into the exchange of numbers near $2^{-2^{30}}$ as text, in steps of 64 bits. The probe now takes such a power as one factor. The whole group runs in every type and build, 10 s in Release and 88 s with sanitizers, the loss of the exchange alone included.

*Not run, by cost:*

- D1 and D2 with MPFR-256 and sanitizers; D4 has the same logic there, as in [part B of G2](gausslet-product.md#part-b-record). Factors of **production** without an interaction (`unprepared`) are left out there too (468 s, 0.7 GiB for a refusal); `refusals` tests the same calls with declared arrays in every type and build.
- The wide types leave out D1 for derivative and fields, and D1 and D2 for the elements of $\mathcal V$. So the signs there are tested in binary32 and 64 only.

**Mutations.** 67 faults on scratch copies of the headers, one of them in the interaction of G2; Clang, binary32 and binary64. All are caught, two of them by the compiler and 61 in both types; an infinite defect, a defect without its error and too high a limit for near nuclei show in binary64 only, the range of the charges in binary32 only. The first failing checks:

| Mutation | Failed check |
| --- | --- |
| Exchange with factor 2, $\frac12$ or the wrong sign, in the image; in the energy ($\frac12$, sign); in `MeanField` (2, sign) | $F_Cc_a$ and derivative; energy parts; exchange operator and $Jc=Kc$ |
| Coulomb without the factor 2, in the image; in the energy; only the first orbital in `MeanField` | $F_Cc_a$ and derivative; energy parts; Coulomb operator |
| Pair $a\ne b$ for one orbital only; counted once in the energy | $F_Cc_a$ and derivative; energy parts |
| Weights on one side only | energy parts, D4 |
| One-body term added to the energy | energy parts |
| $N$ lost in the count; $2n_o$ lost in the count of the image; condition on the count relaxed; rule for underflow lost; its allowance zero | made-up numbers and size of the field; the same; made-up numbers; D5 and one function; the same |
| Coulomb or exchange left out of the returned image, energy right | $F_Cc_a$ and derivative |
| $\epsilon_{ab}$, $a\ne b$, left out of the residual; its indices exchanged | elements of the residual; bits of the residual |
| Nuclear repulsion twice or not at all | energy, D2 and D4 |
| Kinetic energy taken from $h$; pairs in another order | energy parts; bits of the image |
| Fields: levels once; kinetic part of the metric lost; pairs once; density once; only diagonal $\epsilon_{aa}$; $n_o$ lost for the defect | that field, D4 |
| Compensated sum: collected errors lost; error of the products lost; bound zero, or without its square; limit of the terms lost | norm and defect; the same; sums with cancellation; the same; made-up numbers |
| Norm by a plain sum; the $-1$ after the sum; defect without its error; infinite defect accepted | norm; defect; defect; defect in binary64 |
| Screen on the energy only, or on the residual only; loss of one action only; power of the largest coefficient; count for the nuclei lost | mixed scales; the same; made-up numbers; the same; the same |
| Range $Nn_o<2^{30}$ lost; range of the charges lost; their allowance for one side only | made-up numbers |
| `MeanField` allocates before it tests the orbitals; tests the workspace late | bytes before the refusal |
| Rounding: error of the norm left out of the field; factors not absolute; exchange subtracted; products $c_b\epsilon_{ba}$ left out; norm of the first column only | size of the field |
| Rule for near nuclei lost; its limit at the smallest normal number, or four times too high | near nuclei; the same; the same, in binary64 only |
| Nuclei refused after the workspace; not refused before the rounding | bytes before the refusal; outcome |
| Condition on the types of the defect or of `MeanField` lost | compiler |
| Overlap with the orbitals, infinite orbitals, or an infinite energy accepted | refusals; the same; one function |

The mutations of the plan for the small problem, the outcomes, restart, preconditioner and convergence belong to part B, those of shares and references to C to E.

*Found while testing.* The first D5 did not lose anything in binary32, because its small numbers were too large for the elements of D4; they now follow from the range of the type. The missing test of an energy above the range was found by a mutation that survived. The library did not change after either.

<a id="a-review"></a>
*Review and judgement*, 2026-12-28. Pi, GPT 6.3 Astra reviewed the first version and rejected it. Pi, Claude Opus 5.6, the model of the implementer, judged the findings in another session and made the corrections. All seven were accepted. The faults of the norm, the screen and the defect were reproduced with the old library; the late allocation, the infinite defect and the ranges are shown by mutations that put the old code back; one finding concerned missing runs:

- the plain norm of the residual was wrong by 4.6 times its field in binary32 (12144 elements); it is a compensated sum now, and its error is in the field;
- a residual lost by underflow was reported as 0 with the field 0 beside a nuclear repulsion; the [screen](../design/gausslet-rhf.md#rounding) now protects the residual as well as the energy, which is stricter than the accepted design (accepted by the owner on 2026-12-28);
- the defect of a column of 12144 numbers was 0 where $6.7\times10^{-13}$ is exact, and the checker used the returned defect as its own; now the sum begins with $-1$ in a compensated sum, the result is an upper value, and the checker owns the exact one;
- `MeanField` allocated by the size of a view before it refused it;
- the control of H with sanitizers and D5 with MPFR-256 had been left out without a division; both run now;
- the defect alone could return an infinite number, and counts and allowances had no stated range.

In the same search the count of the nuclear repulsion was found missing for many nuclei. Compared with the first version all numbers of `fock`, `field`, the energy field and the fields of the arrays are unchanged in every bit on D1, D2, D4 in binary32 and 64, but for: the norm (last bits), the residual field (at most 26 % larger on these small sets, the error of the norm), and the defect with its field.

*Second look*, the same day. Pi, GPT 6.3 Astra checked the corrections and rejected them again (2 major and 3 minor findings). Pi, Claude Opus 5.6 judged this in a further session and accepted all five:

- the defect alone accepted a preparation type narrower than the orbitals: in binary32 it gave $5.7\times10^{-14}$ for a binary64 column with the defect $1.9\times10^{-9}$. All public functions now have the same condition on the types, tested at compile time;
- with MPFR two very near nuclei got a repulsion 12 % too large with a field of the energy of about $3.1\times10^{-76}$ times the computed repulsion; both fields are now [withheld](../design/gausslet-rhf.md#rounding), an arithmetic limit that no molecule reaches;
- the relative error of the norm was promised also for a result below the normal numbers, where it is 0.29; the statement is corrected and tested;
- 59 nuclei in binary32 were refused only after allocations; the repulsion is now formed first;
- the record named the wrong model for the review.

No limit of the plan changed in either round. The new conditions concern the range of the arithmetic, and the screen for underflow is stricter than the accepted design. On D1, D2, D4 and the row with a hidden residual all numbers of the second version are unchanged in every bit, in binary32 and 64. A last look by Pi, GPT 6.3 Astra ended with ACCEPT WITH MINOR CHANGES: statements, texts of the checker, and one distance now exactly at the limit in every type. The orchestrating agent, Claude Opus 5.6, entered them. No human has read the corrections.

*Not covered:* the refusal of neutral H and any solution (part B); full systems in the wide types, and with sanitizers the complete integral.

<a id="part-b-record"></a>
## Part B record

2026-12-28, AI assistance: Pi, Claude Opus 5.6 (implementation). Pi, GPT 6.3 Astra reviewed it, and Pi, Claude Opus 5.6 judged and corrected it in another session ([below](#b-review)); no human has reviewed it, and the CI has not run it. The [probe](../../modules/gausslet_scf/tests/solving.hpp) prints numbers of production only; the [checker](../../tools/symbolic/solve_gausslet.py) owns all expected values. No limit or tolerance of the plan was changed. **No energy here is compared with a physical reference**; that is part E.

**First step of the plan**, before the solver was finished:

| Measured | Result |
| --- | --- |
| One diagonalization with 50 digits | 0.14 to 0.22 s for 18 functions, 5 to 7 s for 60 |
| Dense program to a residual of $2^{-80}$ | 5 to 13 s for 18 functions, 3 to 7 minutes for 60, by the share of the old density that is kept; an eighth is used |
| $\lambda_1$ on 18 functions with the strength 0.28 of part A | D1 701, D2 129 hartree. But the energies are 1586 and 12633 hartree: binary32 cannot solve D2 (`small_problem`) |
| $\lambda_1$ on 18 functions with the strength 0.5 | D1 65.3, D2 19.6, D4 36.2 hartree. The condition for binary32 is 15.6: met by all three |
| D4 as in part A | the interaction is $10^7$ hartree beside 300 of $h$; the dense program oscillates between two densities |
| Updates without a preconditioner, $\gamma=0.35$, S1 | not converged in 100 for He, H2, Be and LiH; the residual after 11 is 0.1 to 0.9 hartree. The limits 11 and 15 of the plan are far below |
| Four systems | [below](#b-energies); all within the admission |

So the sets for solutions have the strength 0.5, and D4 has pair factors smaller by 128 on each axis. The plan leaves both open.

**Groups.** The small sets have 18 functions; seed 20261228.

| Group | Content | Types |
| --- | --- | --- |
| `dense` | D1, D2, D4 against the dense program, with a space of up to 60 vectors and with the smallest one of $3n_o$: energy, occupied space, every returned number again from the returned orbitals by own loops and in every bit by the functions of part A, levels, $\eta_{\rm c}$, defect, history, counts, restarts, sizes and largest use of memory. Also with 60 functions | all; 60 functions in binary32 and 64 |
| `inside` | one update from eight given vectors, so that the trial space is known: the part of the residual inside it, for 20 thresholds | all; in binary32 below the rounding |
| `free` | D3 with one and two orbitals; the state that is wrong and has the residual zero | all |
| `outcomes` | matrices of 3 to 6 sites, found by a search among random ones: `energy_rise` (4), `small_problem` in the first and in a later update (in which one is [not demanded](#b-kernels)); `no_direction` with a very large kinetic energy; `limit_reached` one update before each later failure, with the same solution. For the four rises the energy and its estimate `noise` in **every** row, the refused one included, from the parts of that update | all |
| `tilted` | `orthonormality` in the first update, 32768 functions | wide types |
| `rises` | the [allowance](../design/gausslet-rhf.md#allowance), its parts and the rule on made-up numbers of $10^{-3}$ to $10^8$ hartree and both signs: the last energy that is accepted and the first one that is not, also where the difference is rounded to the allowance; the whole test from the parts of two energies, an eighth below and above it, also with estimates that differ by a factor of four or far more, in both orders, and at the end of the range; matrices of three sites whose energy can rise by one unit in the last place, more than the first part of the allowance: two updates, the first with known energy and residual, `converged`, and the lowest level within the square of the residual over the gap | all |
| `solver-kernel`, `solver-kernel-scale`, `solver-kernel-d4`, tests and no groups | `outcomes`, `scaled` and `rises`, and `dense` with D4, with a [request](#b-kernels) for the kernels of Nehalem | binary32 and 64 |
| `overflow` | a residual below the threshold with $\eta_{\rm c}$ above the range, in one term or only in the sum: `numerical_failure` in update 1; and just below the range | all |
| `withheld` | solutions without the fields `rounding`: for near nuclei no application is made for them, at the end of the range all of them | all |
| `memory` | 14 cases on eight distinct shapes, each with and without `rounding`: cubes of 1 to 512 functions, $201\times1\times1$, $65\times1\times1$ and $1\times40\times41$, 3 or 95 terms, one to three orbitals, 1 and 8 functions with 50 nuclei (binary32) or 100; and a small problem that needs all 200 iterations: the measured use at the exact limit, and the refusal of one byte less. The bytes for the nuclei alone. With MPFR the counter sees the numbers without their significands, so the measured use is weak there. Without the counter, in all types: the bytes for the rows of the history and of the iterations hold every number of a row with its stored size. With MPFR-256 also a history of 1900 rows on ten functions, whose rows alone need more than the total had been. Since 2026-12-29 also `scf` alone with a [full history](#b-history) of its extrapolation, against the part of the sizes that stands for it, and in the wide types the same problem inside the solver at the exact limit | all, not with sanitizers |
| `workspace` | what the sizes [assume](../design/gausslet-rhf.md#small-problem) of the eigensolver: at most 61 numbers for each row, for every order from 1 to 256. This contains the orders 9 and 31 of the extrapolation, all axes and all trial spaces of the tests and of the four systems; the integrals of 256 vectors would need $2^{33}$ numbers | all |
| `starts`, `scaled`, `start_functions` | dependent, zero and tiny vectors; starts and matrices times powers of two; [`GRH-EQ-008`](../formulation/gausslet/gausslet-rhf.md#grh-eq-008) | all |
| `refusals` | 40 forbidden requests, in binary32 one more with $2^{20}$ functions, each with the size of the largest allocation before the refusal, between two solutions that agree in every bit, orbitals included; neutral H, ions with one and three electrons, a triplet | all |
| `minima` | the dense program from 20 random densities; reference and every start must reach $2^{-80}$ | binary64 |
| `saddles` | without an interaction, solutions that are no minimum: the lower state is on a site where the orbital vanishes, in one of the seven other sectors of the three reflections, or even in all axes but orthogonal to every smooth part of a start. All three starts for $\lambda_1$ must find each. An orbital that is odd in $x$, and one that is neither even nor odd, must fail the last [stage](#selection) | binary64 |
| `stages`, `second` | the [choice](#selection) on 59 made-up cases and 8 of the curvature, the numbers of the five draws of Be against an own generator with the literal texts; the iteration for $\lambda_1$ against the complete matrix of [`GRH-EQ-103`](../derivations/gausslet/gausslet-rhf.md#grh-eq-103) on D2 | binary64 |
| `system`, `choice`, `variant`, `repeat` | the four systems at both $\gamma$, the choice, the [invariances](#invariances), repeated runs, factors from exported data, four threads | binary64 |
| `larger` | He in full size with a coarse sum of few terms | binary64 with sanitizers |

**Largest ratio to the limit**, all types and builds:

| Compared | Ratio |
| --- | --- |
| Energy against the dense program; small against large space | 0.10; 0.10 |
| Occupied space against the dense program | 0.24 |
| Energy without interaction | 0.025 |
| Energy and its parts, $F_Cc_a$, $\epsilon_{ab}$, elements of the residual, from the returned orbitals | 0.12 |
| Error of the energy and of the residual against the fields `rounding` | 0.049; 0.012 |
| Highest occupied level | 0.078 |
| $\eta_{\rm c}$ formed again | 0.046 |
| Part of the residual inside the space, against its own value; against $0.18\tau_{\mathcal R}$ | 0.0016; 0.33 |
| Space of the starting functions | $6\times10^{-5}$ |
| Scaled matrices | 0.004 |
| $\lambda_1$ of the iteration against the complete matrix | 0.0014 |
| $\eta_{\rm c}$ near the end of the range | 0.019 |
| Use of memory by the solver against `closed_shell_sizes` | 0.99 |
| Invariances; four threads | $9\times10^{-7}$; $4\times10^{-7}$ |

With 60 functions (binary32 and 64 only) $\lambda_1$ is 21.0, 37.8 and 21.1 hartree for D1, D2 and D4. On **18** functions the smallest space of D2 needed 97 updates in place of 9 in binary128, with the threshold $2^{-60}$. None of 20 random densities of the dense program ended below the solution. For D1, D2 and D4 all 60 and the three references reached a residual of at most $2^{-86.7}$ in at most 49 updates, and the energy of the solution within $4\times10^{-13}$ hartree.

<a id="b-energies"></a>
**The four systems**, binary64, 95 terms, $\tau_{\mathcal R}=10^{-6}$ hartree, $\tau_{\min}=\frac18$ hartree, at most 24 trial vectors. Bare energies of S1 without a comparison. S1 is **chosen** for all four at both $\gamma$, for Be with the [five draws](#be-2p) of S3:

| System | $\gamma$ | $E_{\rm d}$, hartree | $\lVert\mathcal R\rVert$ | Updates | Trial vectors | $\lambda_1$, hartree | $u_E$ | $c(E_{\rm d})$ | $-V/T$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| He | 0.35 | −2.861514618231 | $9.7\times10^{-7}$ | 6 | 7 | 0.78810 | $1.5\times10^{-8}$ | $8.3\times10^{-9}$ | 2.000111 |
| He | 0.28 | −2.861637429896 | $1.8\times10^{-8}$ | 7 | 8 | 0.78921 | $4.8\times10^{-8}$ | $3.4\times10^{-8}$ | 2.000032 |
| H2 | 0.35 | −1.133565594481 | $7.5\times10^{-7}$ | 7 | 8 | 0.48596 | $7.7\times10^{-9}$ | $5.4\times10^{-9}$ | 2.006773 |
| H2 | 0.28 | −1.133612253947 | $1.9\times10^{-8}$ | 8 | 9 | 0.48481 | $2.2\times10^{-8}$ | $2.1\times10^{-8}$ | 2.006724 |
| Be | 0.35 | −14.572060583678 | $4.4\times10^{-8}$ | 7 | 15 | 0.22239 | $1.5\times10^{-7}$ | $6.0\times10^{-8}$ | 2.000099 |
| Be | 0.28 | −14.572783269861 | $3.8\times10^{-8}$ | 7 | 15 | 0.22088 | $4.7\times10^{-7}$ | $2.6\times10^{-7}$ | 2.000027 |
| LiH | 0.35 | −7.986919930125 | $3.9\times10^{-8}$ | 10 | 21 | 0.15852 | $1.2\times10^{-7}$ | $5.8\times10^{-8}$ | 1.999593 |
| LiH | 0.28 | −7.987243460600 | $5.1\times10^{-8}$ | 10 | 21 | 0.15839 | $3.9\times10^{-7}$ | $2.7\times10^{-7}$ | 1.999532 |

- S2, and S3 where it applies and converges, agree each with S1 within $4\times10^{-13}$ hartree, their occupied spaces within $2\times10^{-7}$; the limits are $c$ of both and $4(\lVert\mathcal R_1\rVert+\lVert\mathcal R_2\rVert)/\lambda$. S4 and an escape were not needed. An energy that is unresolved makes the test fail.
- The odd part of the orbitals of S1 in $x$ and in $y$ has at most the norm $2\times10^{-14}$. It is formed for the orbitals, not for their space, which would be its own mirror image for an odd orbital, too.
- *Starts for $\lambda_1$.* Each is the sum of three parts for every orbital: the orbital times $1,x,y,z,xy,xz,yz,xyz,r^2$; a positive envelope times a product of cubic polynomials of $x$, $y$ and $z$; and noise, an independent random number for every site. The last two have the norm one. The coefficients are random, of magnitude $\frac12$ to 1; $x$ is the number of the site from the middle, in tens. The smooth parts alone share blind directions, not only for the group of the cube but inside every sector of the reflections (`saddles` has one). The noise has no direction in common that it misses by construction, but a lowest state can still have a small part in all three starts: this is no certificate. The three starts agree within $2\times10^{-6}$ of the value, in 13 to 28 steps with a residual below $10^{-3}$ hartree. All values are those of the two versions before, without noise, within the same $2\times10^{-6}$.
- The rounding of the residual is at most $0.13\tau_{\mathcal R}$ (Be at 0.28), below the limit of $\frac12\tau_{\mathcal R}$.
- *Starts.* S1: exponents 2, 1 (He), 4, 2, 1 (Be), 1 on each nucleus (H2), 3, 1 on Li and 1 on H (LiH). S2 and S4: these, disturbed; S3: 1s with 4 (Be) or 3 (Li) and 2p across the axis with 1. The components of $\mathbf a$ and $\mathbf b$ are multiples of 1/1024 up to 1/2 per bohr, $\mathbf r$ from the nucleus.
- *Invariances* at $\gamma=0.35$: LiH along $x$ and $y$, other order of the nuclei, translated by (0.375, −1.25, −1) bohr, rotated start; H2 reflected. The energies differ by at most $4\times10^{-13}$ hartree; the limits are 3 to $35\times10^{-8}$. Three runs in one process, the last with factors made again from exported data, give the same bits; four threads of the back end give the same energy within $10^{-14}$ hartree.
- *Cost of one start*, preparation included, among 15 others: 20 s to 3 minutes, below 0.2 GiB. The solver used 12 to 67 MB, below the 19 to 94 MB of `closed_shell_sizes`.


<a id="be-2p"></a>
**Be: S1 is chosen at both $\gamma$**, by the [list](#be-list) of the owner. From 1s and 2p functions (S3) the solver often stalls, so one draw of the random numbers does not decide whether the energy exists. The ten runs of the list, on 2026-12-28 at 19:02 JST, after the rules, the code and the made-up records were fixed; the final run of the tests repeated them with the same numbers:

| $\gamma$ | Draw | Outcome | Energy, hartree | Above S1, hartree | $\lVert\mathcal R\rVert$ | Updates | Occupied space against S1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.35 | 5 | converged | −14.57206058368 | $-3.0\times10^{-14}$ | $1.7\times10^{-7}$ | 14 | $6.4\times10^{-8}$ |
| 0.35 | 6 | converged | −14.57206058368 | 0 | $4.1\times10^{-7}$ | 14 | $8.1\times10^{-8}$ |
| 0.35 | 7 | **stalled**, `small_problem` | −14.29503990978 | 0.277 | 0.48 | 4 | – |
| 0.35 | 8 | converged | −14.57206058368 | $7.1\times10^{-14}$ | $7.2\times10^{-7}$ | 14 | $1.7\times10^{-7}$ |
| 0.35 | 9 | converged | −14.57206058368 | $-3.0\times10^{-14}$ | $9.6\times10^{-8}$ | 15 | $4.5\times10^{-8}$ |
| 0.28 | 5 | converged | −14.57278326986 | $-1.0\times10^{-13}$ | $3.1\times10^{-7}$ | 14 | $6.1\times10^{-8}$ |
| 0.28 | 6 | converged | −14.57278326986 | $-2.6\times10^{-13}$ | $5.2\times10^{-7}$ | 14 | $7.2\times10^{-8}$ |
| 0.28 | 7 | **stalled**, `energy_rise` | −14.29585562300 | 0.277 | 0.68 | 4 | – |
| 0.28 | 8 | converged | −14.57278326986 | $-2.7\times10^{-13}$ | $9.7\times10^{-7}$ | 14 | $1.5\times10^{-7}$ |
| 0.28 | 9 | converged | −14.57278326986 | $-3.4\times10^{-13}$ | $2.5\times10^{-7}$ | 15 | $4.8\times10^{-8}$ |

For a stalled draw energy and residual are those of the last accepted update; the number of updates contains the rejected one. The stages: every solution used is complete; the anchor is S3.5 at 0.35 and S3.9 at 0.28, which are lower than S1 by rounding only; its $\lambda_1$ is 0.22239 and 0.22088 hartree, equal to that of S1 in these digits; no conflict; S1 and S2 agree with the anchor and with each other. S4 and an escape were not needed.

*What this shows.* No draw found another solution. Draw 7 does not tell which state it would have reached. Draw 5 at 0.35 was [not blind](#be-list); without it the stages give the same choice at 0.35. That the numbers are those of the old scheme was checked against the first version of the checker, outside the tests; `stages` compares them with an own generator. The test fails if a draw has no test or no record.

*The ten earlier runs*, which take no part.
The first version of part B replaced a stalled draw by the next one, at most five. That rule was written after draw 0 had failed and is withdrawn. Its ten histories stay here as evidence: energies of the accepted updates in hartree, then the rejected one.

| $\gamma$ | Draw | Energies | End |
| --- | --- | --- | --- |
| 0.35 | 0 | −13.922991, −14.256869, −14.285804, −14.288124; −14.285172 | stalled |
| 0.35 | 1 | −13.867900, −14.237236, −14.300913; −14.233619 | stalled |
| 0.35 | 2 | −13.431846, −14.228068, −14.283463, −14.288135; −14.274441 | stalled |
| 0.35 | 3 | −13.791820, −14.257064, −14.286434, −14.289509; −14.285552 | stalled |
| 0.35 | 4 | −13.835141, −14.269489, −14.338482, −14.521142, −14.571136, −14.572007, seven more, −14.572061 | converged, 14 updates |
| 0.28 | 0 | −13.930363, −14.258492, −14.286602, −14.288878; −14.286008 | stalled |
| 0.28 | 1 | −13.875586, −14.238867, −14.301708; −14.235423 | stalled |
| 0.28 | 2 | −13.439104, −14.229880, −14.284365, −14.288926; −14.276301 | stalled |
| 0.28 | 3 | −13.799497, −14.258828, −14.287253, −14.290310; −14.286353 | stalled |
| 0.28 | 4 | −13.842507, −14.270972, −14.339235, −14.524101, −14.571954, −14.572728, seven more, −14.572783 | converged, 14 updates |

Draw 4 ends in the state of S1. In a further test of the first version, at $\gamma=0.35$, 3 of 15 other draws and exponents of 2p (1/2, 1, 2) stalled for Be and none for LiH; every one that converged had the energy of S1. Draw 4 says nothing about the state that the stalled draws would have reached.

*Cause.* Found by the reviewer and repeated by the judge with another program. The earlier text here, a change to a 2s function that is lower in level, was wrong: the second orbital of the rejected updates is still mostly odd in $x$ (the expectation of the reflection is −0.96 to −0.58), and its level is below the empty ones. In all eight cases `scf` ended at a point of the trial space whose residual inside the space is below $6\times10^{-9}$ hartree and whose complete matrix [`GRH-EQ-103`](../derivations/gausslet/gausslet-rhf.md#grh-eq-103) **inside this space** has exactly one negative eigenvalue: −0.034, −0.108, −0.053, −0.042 hartree for the draws 0 to 3 at 0.35, and −0.034, −0.107, −0.051, −0.043 at 0.28. The energy falls from there in both directions along the line to the orbitals before. So the extrapolation of the small problem reached a higher saddle point, which the [design](../design/gausslet-rhf.md#solver) foresees, and the test of the energy rejected it. This is no rounding, and the test must not be loosened. The solution that is kept has a residual of 0.09 to 0.9 hartree, so nothing takes it for a result.

**Runs**, 2026-12-28, final code after the [second look](#b-review), as for [part A](#part-a-record): development host with other load, private image, 16 tests at a time in a build; the first two builds at the same time, then the last two. Selection: `gausslet-rhf-*` and `symbolic-gausslet-rhf`, part A included, with the tests that prepare line data.

| Build | Passed; of part B | Time, s | Longest tests of part B, s |
| --- | --- | --- | --- |
| GCC Debug, binary32 and 64 | 51 of 51; 20 | 32 | below 15 |
| Clang Release, binary32 and 64 | 66 of 66; 27 | 29 | below 15 |
| GCC Release, all types, `long` | 178 of 178; 105 | 744 | MPFR-256: 363 to 510 for D1 and D2, `memory` 116; 60 functions 164 to 225; systems up to 174; `minima` 88 to 179 |
| GCC Debug with sanitizers, all types, `long` | 128 of 128; 54 | 761 | 601, `256-solver-refusals`; 60 functions 170 to 324; `minima` 97 to 337; binary128 263 to 332 |

The largest memory, measured with the first version, was 1.13 GiB (`tilted`, MPFR-256 with sanitizers); the systems need at most 0.31 GiB. D2 against the dense program took 15.0 s in binary32 in a Debug build and is `long` there now, as in binary64.

**Mutations.** Faults on scratch copies of headers and probe; Clang, binary32 and 64, three of them with GCC in binary128, two on full systems. The 73 of the first corrections were all made then; after the second ones those whose code or check changed were made again, with the new ones, 36 in all. All are caught but those named below. The unchanged copy passes, and so does one that only rotates the two orbitals before the residual is formed, but for `second`, whose complete matrix needs canonical orbitals. The table of the plan:

| Mutation | Failed check |
| --- | --- |
| Interaction left out of the residual, right in the energy | Fock action on the returned orbitals |
| $\epsilon_{ab}$, $a\ne b$, left out, with rotated orbitals | elements of the residual |
| Integrals as $(pr\vert qs)$ | refused by `scf`, because the symmetry is lost |
| Potential of a pair with an old vector not formed; the same, but counted | counts; levels and dense solution |
| Residual of the small problem in place of a fresh one; an error in the stored image of the space | returned numbers against the returned orbitals; levels and dense solution |
| First update fails and the start is returned; failed attempt missing in the history | outcomes, both |
| Threshold of the small problem equal to $\tau_{\mathcal R}$ | part inside the space: 0.72 (D4) and 0.43 (D2) of the threshold, binary64 only |
| Energy not tested; reason lost, also for `no_direction` | outcomes |
| Previous orbitals lost at a restart; coordinates of the start wrong; start from the core Hamiltonian each time | size of the space after a restart; outcomes: a case that must rise converges |
| Preconditioner replaced by 1 | estimate of the convergence; limits of updates of all four systems |
| Convergence tested on the energy; with twice the threshold | outcome against the residual |

Faults for the [corrections](#b-review), each with its check:

| Mutation | Failed check |
| --- | --- |
| Energy compared with a rounded sum; with a slack of four units; refused at the allowance itself | `rises`, all three |
| $\eta_{\rm c}$ tested before its factor 2; for each orbital and not for the sum | `overflow` |
| Records of the copy, those of the pair factors, or the line not counted; the budget in place of the work done; no count if the fields are withheld | `memory`; `withheld` |
| Starts for $\lambda_1$ from the orbitals only; noise left out, or $2^{-30}$ of its norm; parity from the space in place of the orbitals; parity in $x$ only | `saddles`, all five |
| For the error fields a matrix of `Real` counted in place of one of the preparation type; the list of iterations of `scf` counted once; the copies of the nuclei not counted, or for one nucleus only | `memory` (the first two in binary32 only, where they exceed the total) |
| Allowance of the solver doubled, in its function or where it is used; the exact difference of the energies in place of the computed one | `outcomes`, `rises` |
| A failed small problem counted as an application of $h$ or $\mathcal V$, or one vector less counted for its space; trial vectors that are not orthonormal counted | `outcomes`, all three; `tilted` (binary128) |
| In the checker: the generator of each draw of Be with another number; draw 5 made with the text of draw 6; another exponent or direction of the 2p function | `solver-stages`, all eight |
| Orbitals of a later run with the other sign; field `rounding` of the residual 1000 times too large | `refusals`; `inside` and others |
| Condition on the types of either result lost | compiler |
| In the checker: a random start or the reference of the dense program ends after 20 updates. | `minima` |
| Draws of Be: only the first converged one used; one of the converged ones left out, each in turn; all stalled, but passed; a draw at its limit of updates, or without a field, left out like a stalled one; a stall that counts; the stall of S2, S4 or S3 of LiH ignored; draws 4 to 8, or only four, in the list; another text for the generator | `solver-stages`, all 17 |
| In the real records of Be: all five draws stalled; one at its limit of updates; one without a field; S2 stalled; a record lost; a draw without a test; the energy of one draw 1 mEh lower | `choice`, all seven |

*Not caught:*

- The copies of the nuclei counted without the factor 3 for a list that grows. The allowance for `scf` in the same total covers this up to the 100 nuclei that the probe can read.
- The smooth part of the starts for $\lambda_1$ left out, or only even. The noise alone finds all states of `saddles`; before it was added, an even part was caught.

Further faults: allowance of the energy lost or too large; $\eta_{\rm c}$ by half, wrong sign or lower limit of the shift; part inside from one vector; levels exchanged or invented; dependent vectors kept; a norm that is not finite accepted; one pass of the projection only; orthonormality not tested, or with a high limit (binary128); weights, exponential or nucleus of the starting functions; the mean of $h^{\mathcal X}$; flag of the restart; counts; rounding without a request; solution lost or given up; number of the update lost; open shells, another molecule, too low thresholds, small spaces and infinite starts accepted; a late refusal; the limit in bytes and two of the sizes; potentials kept (LiH); the defect of the first new vector not measured. The condition on the types of `solve_closed_shell` cannot be tested by a fault, because the type of the factors has the same one.

*Found while testing.*

- Directions and older orbitals were kept while the next update was formed. That exceeded the storage of the design for more than one orbital; they are given up earlier now.
- The checker first compared the lowest empty level without the coupling to the occupied orbitals. In MPFR this is visible, $5\times10^{-68}$ hartree for a residual of $10^{-33}$; it is in the tolerance now, in second order.
- `scf` received the nuclear repulsion, which only adds rounding to its test of the energy. It receives zero.

*Part A.* The norm and the defect have another internal interface now. On its groups `values`, `fields`, `hidden`, `norms`, `defects` and `below` the old and the new probe give the same bits for every number, in binary32 and 64.

*Not covered:*

- The orbitals (not the trial vectors) failing the test of orthonormality: no input was found for it.
- D1 and D2 with MPFR-256 and sanitizers, as in part A; the four systems with sanitizers, where only `larger` runs in full size.
- Since the [rule of 2026-12-29](#b-kernels) `dense` has no exception any more. Before, the smallest space of D2 on 18 functions ended with `energy_rise` in binary32 and was not compared.
- Other kernels than those [named below](#b-kernels), and other back ends in binary32 and 64. The tests in the wide types have one back end.
- In binary32 the part of the residual inside the space (`inside`) is below the rounding for all thresholds that `scf` allows, so a wrong threshold of the small problem shows in the other types only.
- The fields `rounding` and $u_E$ of the full systems are estimates of production, and by the [plan](#selection) they enter the limits of the choice. Their formulas are tested on the small sets, where the checker forms them again before it uses them as limits.
- A solution without the fields `rounding` because of the count $\nu$: only the condition is tested, on made-up numbers in part A. It needs $2^{23}$ roundings on one path, out of reach for a test.

<a id="b-kernels"></a>
*Rising energies and the kernels of the back end*, 2026-12-29, AI assistance: Pi, Claude Opus 5.6. Reviewed and corrected ([below](#b-kernels-review)).
The first CI run with part B failed in `solver-starts` in binary32 (`scaled`). Cause: the test for a rising energy allowed $4\tau_E$ whatever the size of the energy, and there the rounding of the energy alone can exceed this. Whether it does depends on the kernel that OpenBLAS selects for the processor, and all runs before had used one kernel. With others `dense` with D4 failed in binary32 too, and `outcomes` in binary64, because it demanded the number of updates before a failure.
By an owner decision the allowance now contains an [estimate of the rounding](../design/gausslet-rhf.md#allowance) of both energies. The rule was written down before any run with it and was not changed after the measurements. Its code had to be corrected once: binary32 does not have every integer that the count can be.

| Measured, in units of $s'+s$ | Largest |
| --- | --- |
| Difference of the errors of two energies against the oracle: eight small sets, 41 determinants each, binary32 and 64, seven kernels | 0.49 |
| Same orbitals, any two of the seven kernels, the same sets | 0.278 |
| Converged energies of the four systems, any two of four kernels, 26 starts | 0.291 |

In these small sets the mean of the error is at most $0.12s$ and its standard deviation at most $0.23s$. So the rule has a margin of two, here; this is a sample and no bound.
Of 5400 attempts from random starts (D1, D2, D4, matrices times 1, $2^6$ and $2^{10}$, binary32 and 64, five kernels) 5363 converged, 12 ended with `small_problem` and 25 with `numerical_failure` in the back end (*left open* below); none ended with `energy_rise`. The largest rise from one update to the next was 0.285 of the allowance, and 962 such rises, several of them possibly in one attempt, were above the old one. The rises of `outcomes` are true ones: the smallest is 68 times the allowance in binary32, and all four are found in all types.

| Kernels | Small solver tests, binary32 and 64 | Four systems, all 28 starts |
| --- | --- | --- |
| Haswell, Nehalem, Sandybridge, Prescott | passed | same outcomes, but for the reason of a stall (below) |
| Zen, Barcelona, Penryn | passed | not run |
| Excavator | **no result**: tried, and every run ended with an illegal instruction, because the processor of the development host lacks some that these kernels need | not run |

- *Numbers that keep their bits* with the same kernel: all 28 starts of the four systems with history and orbitals, and 84 solutions of small sets in binary64 for each of two builds. In binary32 seven of 84 differ: they ended with `energy_rise` and converge now.
- *Demands on one kernel.* `outcomes` asks for the reason, for an accepted update before the later failure, and for the solution one update earlier. For the seed 45 the failure comes in update 3 or 4. All other checks of the small sets passed with all kernels, those with 60 functions, `saddles`, `second` and `minima` with Nehalem, Prescott and Sandybridge.
- *Draw 7 of Be* at $\gamma=0.35$ stalls with `small_problem` or, with Sandybridge and Prescott, with `energy_rise` (0.06 hartree). The [stages](#selection) do not use the reason. The stages themselves were run with the kernel of the host only.
- *Mutations*, Clang, binary32 and 64, with the kernels of Haswell and Nehalem: 26 faults, each caught. Among them the old rule, the estimate left out, subtracted, or of one energy only, the allowance times 1000, the first part left out, the reversed difference, the root or the count lost, the total energy in place of its parts, a part or a magnitude lost, the estimate of the wrong energy. The size of the history without the new number is caught with MPFR only, the type that it matters for.
- *Not caught at first:* the estimate of one energy only, set where the solver called the rule. No solution lies between the two. The whole rule is one function now, tested with made-up parts.
- *Second kernel in CTest.* `solver-kernel`, `solver-kernel-scale` and `solver-kernel-d4` set `OPENBLAS_CORETYPE`. Among 15 other tests they take at most 8.2 s with sanitizers and 6.6 s in GCC Debug and Clang Release. This is a request: another back end ignores it, and for an unknown name OpenBLAS here took its usual kernels. So a pass does not show that a second kernel was tested; on the development host OpenBLAS reports the one that was asked for.
- *Left open.* The threshold $\tau_E$ inside `scf` does not know the size of the energy either; a small problem with a large energy can end as `small_problem` for this reason. With the kernels of Prescott in binary32, one process that solved many random problems got `syev failed` from the back end from some solution on, in all that followed, with the old code too. No registered test meets this.

*Runs* of the final code, 16 tests at a time in a build, two builds at the same time with other load: Clang Release 85 of 85 and GCC Debug 70 of 70, parts A and C included; the tests of part B with their fixtures in GCC Release, all types and `long`, 112 of 112 in 682 s, and with sanitizers 61 of 61 in 801 s. After that `solver-kernel` was divided into two tests, which passed in all four builds.

<a id="b-kernels-review"></a>
*Review and judgement of this rule*, 2026-12-29. Pi, GPT 6.3 Astra reviewed it and rejected it: 1 major and 6 minor findings, 1 nit, none against the rule or a result. Pi, Claude Opus 5.6, the model of the implementer, judged them in another session and accepted them. No statement of the solver changed, only comments, and the test program built from it is the same in every byte with Clang and GCC Release; so the measurements above hold for it.

- *Major:* a rule that takes the estimate of one energy twice passed all tests, because the two energies in a test were nearly alike. The new pairs tell it apart in both directions, and also the larger estimate alone and the root of the sum of the squares.
- The estimate in a refused row was tested against a lower limit only, and then decided in the checker whether the energy had risen. Now the same matrices are solved beside two nuclei so close that the rounding of their repulsion covers every rise. The repulsion does not enter the orbitals, so each update is found again with the same bits, is accepted as the last one, and returns its parts. This is done for the four rises. In the rows of all other solutions but the last accepted one the estimate has the lower limit only.
- Parts at the end of the range, where the attraction or the difference of two energies is above it. The results were right; the [design](../design/gausslet-rhf.md#allowance) says now what happens.
- The solutions whose energy can rise by rounding had only to avoid a stall. They have the conditions of the table now.
- The text on the estimate promised more than independent errors give, and this record called attempts solutions. The ratios between kernels had been divided by twice one estimate; they are formed again with $s'+s$ of each pair and are the same in two digits.
- *Mutations:* all 27 of the implementer (the 26 above and the size of the history), the 8 of the reviewer and 14 new ones, with Clang in binary32 and 64 with the kernels of Haswell and Nehalem: each caught, the size of the history with MPFR-256 only, where six others were repeated too. One gap was found by this in a new check: a second update that repeats the first orbital would have passed the first limit for its residual, which is half as large now for the square.
- *Runs:* 16 tests at a time, with other load: Clang Release 87 of 87 and GCC Debug 72 of 72, parts A and C included; the small sets of part B in all types in GCC Release 60 of 60 and with sanitizers 51 of 51, with the kernels of the host. All small groups in binary32 and 64 with Haswell, Nehalem, Sandybridge, Prescott and Zen: 120 runs without a failure. After the last change of `rises` the tests that contain it were repeated in all four builds and with the five kernels. The four systems were not run again, since the program is the same.
- *Check of the corrections:* the reviewer found all eight findings corrected and rejected once more for one test: `solver-kernel` had grown to 16.7 s with sanitizers, above the admission of 15 s for a default test (1 major finding, 1 nit on a comment). The orchestrating agent, Claude, Opus 5.6, divided it into `solver-kernel` and `solver-kernel-scale` with the same groups, measured it again and corrected the comment. Its own runs of all tests of G2 and G3 in these builds, before the division: Clang Release 148 of 148, GCC Debug 127 of 127.

<a id="b-history"></a>
*The longer history of `scf`*, 2026-12-29, AI assistance: Pi, Claude Opus 5.6. Reviewed and corrected ([below](#b-history-review)).
In the wide types the extrapolation of `scf` holds [up to 30 pairs](../design/scf.md#diis-length) near the solution in place of 8, and in every type it forms scaled copies of the errors. The [size of the small problem](../design/gausslet-rhf.md#small-problem) counted 48 matrices for eight pairs. It follows the longest history now and has a part for the system of the extrapolation.

| Matrices of the order $m$ at the largest moment, at most | 8 pairs | 30 pairs |
| --- | --- | --- |
| Fock and error matrices of the pairs; scaled errors | 16; 8 | 60; 30 |
| `scf`: orthogonalizer, retained vectors, orbitals, $h$, density in both frames, Fock matrix, occupied orbitals, trial | 9 | 9 |
| Input: $h$, unit matrix, zero, start | 4 | 4 |
| Live; size before; size now | 37; 48; 48 | **103**; 48; 136 |

Start and occupied orbitals have $n_o$ columns only, and the first update has no start. Before the oldest pair leaves there are 18 or 62 matrices for the pairs and no scaled ones, which is less. For eight pairs 48 was still enough, but it did not count the matrices of the extrapolation, whose order is up to 9 or 31 for every $m$.

- *Test.* `memory` begins with one problem of 14 functions and four orbitals for `scf` alone, random with a strong interaction. Its history is full in every type, also in binary32 and 64 with seven kernels. The bytes in use as the counter of allocations sees them, integrals excluded:

| Type | Iterations | Pairs | Bytes counted | $3H$ matrices alone | Size with 48 matrices | Size now |
| --- | --- | --- | --- | --- | --- | --- |
| binary32 | 33 | 8 | 32808 | 18816 | 66432 | 69708 |
| binary64 | 50 | 8 | 64472 | 37632 | 113664 | 120216 |
| binary128 | 74 | 30 | **396800** | **282240** | 217728 | 571568 |
| MPFR-256 | 117 | 30 | 777120 | **1270080** | 830976 | 2423256 |

  With MPFR the counter does not see the significands. The count is above the 564480 bytes that the 90 matrices have without them, so these are in use at once, and with their stored size they alone exceed the old value. For the upper check the whole count is multiplied by 72/32, which gives 1748520 bytes. This is an **estimate** and no measurement: it adds significands also to what is no number, and it does not see temporary ones.
  The problem was found by a search in binary128, where 30 pairs are rare: 31 of 9000 random problems reached them, in MPFR-256 199 of 216. The checker has its own numbers of pairs from the text of the design, so a change of the length in `scf` fails there until design and checker are read again.
- *Total.* The merge without this change passes the old `memory` in all types: the $m^4$ integrals count twice but are there once when `scf` runs, and this is more than the missing matrices. So the old size of the small problem was wrong, and no test showed it.
- *Reach.* The histories of the small sets have at most 8 pairs in binary128 and 14 in MPFR-256, so none of the original ones shows the size.
- *Numbers before and after the merge*, probes of both states on the same input: `dense`, `inside`, `free`, `outcomes`, `starts`, `scaled`, `start_functions`, `rises`, `overflow`, `withheld`, `refusals`, `saddles`, `second` and `tilted` with 106, 120, 101 and 101 solutions in the four types, and all 28 starts of the four systems. In binary32 and 64 (GCC and Clang) and in binary128 every bit is the same but for the sizes, orbitals and histories included. In MPFR-256 22 solutions differ, all of D2: the energy by at most $4\times10^{-59}$ hartree, energies on the way by $4\times10^{-34}$, residuals by $6\times10^{-31}$. Outcomes and numbers of updates are the same everywhere. No threshold, limit or gate was changed.
- *Sizes.* `small_problem` and the total grow by 3276 bytes in binary32 and 6552 in binary64, in the wide types by $88m^2+4867$ numbers.
- *Mutations*, GCC Release, `memory` in all four types: 48 matrices as before; the same in the checker too, where only the measured bytes can fail, and do in both wide types; eight pairs or 30 in every type; three matrices for each pair; the part of the extrapolation left out, or of the order $H$; the list of iterations once, twice, or without significands; the small problem left out of the sizes; the limit off by one byte either way; `scf` with two more copies of each error, with eight pairs only, or with up to 40. All 16 are caught. In binary128 alone the order $H$ is not, because the checker does not know the padding of a row of the list; the other three types show it.
- *Runs of the implementer*, in a clone with an **earlier state** of the last corrections of part B, the merge and this change, 16 tests at a time, with other load. Tests of part B with `symbolic-gausslet-rhf`, the boundaries and the line data: GCC Debug 27 of 27, Clang Release 34 of 34. With part C, `long` included: GCC Release 229 of 229, and 12 tests of `scf` that came with the merge, in 725 s; with sanitizers 177 of 177 in 1081 s. `memory` takes 24 s in binary128 and 146 s in MPFR-256. On the state with these corrections the implementer repeated only `memory`, `outcomes`, `rises`, `scaled` and `dense` with D4, in all types in GCC Release.
- *Runs of the orchestrating agent*, Claude, on the merged tree that was reviewed, before the corrections below, 16 tests at a time in each build, builds at the same time. All tests of parts A to C with `symbolic-gausslet-rhf`, the policy checks, the tests of `scf` for the extrapolation, the start and the types, and the line data they need, `long` included in the last two: Clang Release 93 of 93 in 44 s, GCC Debug 78 of 78 in 40 s, GCC Release 311 of 311 in 959 s, with sanitizers 260 of 260 in 1239 s. No compiler warning. `memory` took 26 s in binary128 and 182 s in MPFR-256.

<a id="b-history-review"></a>
*Review of the longer history and judgement*, 2026-12-29. Pi, GPT 6.3 Astra reviewed the change and rejected it: 1 major and 2 minor findings, 1 nit. Pi, Claude Opus 5.6, the model of the implementer, judged them in another session and accepted all:

- The sizes were called an upper value, but `linalg` allocates what the back end asks for, without a limit. With a made-up query of 32768 numbers for the order 9 a solution used more than its limit in bytes. No back end in use does this. The limit of 61 numbers for each row is now a stated assumption, and the group `workspace` tests it. No size changed.
- The use of memory with MPFR was an estimate and was given as a measurement. Count and estimate are apart now, here and in the output of the test, and the old value is refuted without the estimate.
- The runs above did not say to which state they belong.
- Some counts of matrices are upper values, and the text did not say so.
- *Mutations*, GCC with the libraries of the Release build, all four types: a workspace for the order 200 that is one number above the assumption, made in `linalg`; the counter of the bytes in use returning half; 48 matrices in program and checker. The first two are caught in every type, the third one in both wide types; for eight pairs 48 is the right number. With six other requests for a kernel (Haswell, Nehalem, Sandybridge, Prescott, Zen, SkylakeX) `workspace` passes in binary32 and 64 with the same 34 numbers.
- *Runs* of the corrected code, 16 tests at a time: `memory`, `refusals`, `outcomes`, `limits` and `workspace` in every type of the build, `long` included, with the boundaries and the line data: Clang Release 12 of 12, GCC Debug 12 of 12, GCC Release 24 of 24, with sanitizers 20 of 20. `workspace` takes at most 1.1 s, but with MPFR-256 and sanitizers 12 to 14 s in CTest and 26 s without its setting for the sanitizer, so it is `long` there. In the header of the library only a comment changed; 54 solutions each in binary64 and binary128 (`dense` with D2 and D4, `outcomes`, `starts`, `scaled`, `free`, `rises`) have the same bits as before, orbitals and sizes included.
- The reviewer checked these corrections the same day and accepted them without a finding.

<a id="b-review"></a>
*Review and judgement*, 2026-12-28. Pi, GPT 6.3 Astra reviewed the first version and rejected it: 1 blocker, 7 major and 2 minor findings, 1 nit. Pi, Claude Opus 5.6, the model of the implementer, judged them in another session, reproduced the blocker and the major findings on code with the old version, accepted all eleven and corrected them:

- *Blocker:* `converged` after an energy that rose by more than the allowance. The sum of old energy and allowance was rounded up to the next number: in binary32 2200 hartree could rise by $2.4\times10^{-4}$ where $1.9\times10^{-4}$ is allowed; the same in binary64 and 128. The checker had more slack still. Both compare the difference with the allowance now, without slack (`rises`). The allowance itself was [changed later](#b-kernels).
- `converged` with an infinite $\eta_{\rm c}$, in all types: only the product was tested, not its double nor the sum (`overflow`).
- A solution could use 48952 bytes with a limit of 19096: the copy of the factors contains records and the line, which were not counted. They are now, which needs the line as an argument of [`closed_shell_sizes`](../design/gausslet-rhf.md#implementation-b) (`memory`).
- The random starts of `minima` needed only $2^{-40}$ and up to ten could fail unseen. Now the plan holds: every start and the reference must reach $2^{-80}$, and all do.
- The test of parity compared spaces, so an orbital odd in $x$ passed as even; and the three starts for $\lambda_1$ had common blind sectors, so a saddle point could pass as a minimum (`saddles`). With the new starts and the new test all numbers of the four systems are the same.
- The rule that replaced stalled starts is withdrawn, and its explanation corrected. With the plan of that time [Be](#be-2p) was unresolved; the [list](#be-list) of the owner came later.
- Checks that could pass without a comparison, or whose tolerance was a returned number that nothing had tested: the exception for binary32 is one named case, the fields are formed again before they are used, and repeated runs compare the orbitals too.
- The applications for the rounding were reported as a budget; they are counted as done (`withheld`). The types of the results have the condition of the functions.

*Second look*, the same day. Pi, GPT 6.3 Astra checked the corrections and the list for Be and rejected them (1 major and 6 minor findings). Pi, Claude Opus 5.6 judged this in one more session, reproduced the major one, accepted all seven and corrected them:

- A long thin basis could still use more memory than its limit in binary32, 499144 bytes with 356208 for $201\times1\times1$: the error fields hold a matrix of the preparation type for each axis beside the eigenvectors of the preconditioner. It is counted now. In the search through all allocations one more was found: the list of iterations of `scf` holds up to three times 200 rows while it grows, which exceeded the total for three sites in binary32. `memory` tests both, and every parsed solution with a measured peak is checked against its total (there is no measurement with sanitizers).
- Solver and checker used the difference of two energies in different ways, rounded and exact, and the checker its own power for the allowance. Now the rule is the computed difference in both, and the checker takes the number of the solver after a test against its own.
- The three starts for $\lambda_1$ still had common blind directions, inside a sector too. Noise on every site was added; all values stay.
- The numbers of the draws of Be and the counts of the applications after a failed small problem are tested now, and the bytes of the nuclei and of the records apart from the total.
- Wrong statements: 40 nuclei, 31 made-up cases, the bound of the occupied spaces without its reference, status and order of the events for Be in the [provenance](../provenance/derivation-map.md).

*Third look*, the same day. Pi, GPT 6.3 Astra checked these corrections and rejected them (1 major and 2 minor findings). Pi, Claude Opus 5.6 reproduced the major one, accepted all three and corrected them:

- With MPFR the total was still too small. The rows of the history and of the list of iterations of `scf` counted with the size of their objects, which lacks the significands: 1900 updates on ten functions passed at a limit of 690392 bytes, while the history alone needs 805560. No other place of this kind was found: the records of the integrals, sites, line and nuclei counted the significands already. `memory` tests both lists without the counter of the probe. Once, not as a registered test, the counter was extended to the significands: at 256 bits all cases of `memory` stay within their totals, and with the old sizes the 1900 updates used 848176 bytes. Only the sizes `small_problem`, `history` and the total change, with MPFR only.
- The peak was not checked in `saddles` and `second`; now it is checked where a solution is read. The number of shapes in `memory` was wrong.
- The order of the events for Be in the [provenance](../provenance/derivation-map.md) was still wrong.

Pi, GPT 6.3 Astra then repeated its cases on the new build and accepted these corrections without a finding.

After the second look, on `dense`, `free`, `outcomes`, `starts`, `scaled`, `inside`, `start_functions` and the groups of part A in binary32 and 64 (GCC and Clang), on D4 in the wide types and on all 28 starts of the four systems the bits are those before these corrections, but for the sizes `small_problem` and the total.

One remark of the first review was not followed: the counters of the applications stay plain integers, because every count is work that was done and none can reach the range.

*Unchanged numbers* after the first corrections. On `dense`, `free`, `outcomes`, `starts`, `scaled`, `inside`, `start_functions` (binary32 and 64, GCC and Clang; D4 in the wide types too) and all 20 starts of the four systems the old and the new solver give the same bits for every outcome, history, energy, field and orbital. So do all numbers of part A on its groups. Different are the sizes, by the new field and the total, and what the corrections aim at. No human has read the corrections.

<a id="part-c-record"></a>
## Part C record

2026-12-28 and 29, AI assistance: Pi, Claude Opus 5.6, in two sessions: route 1, common frame and Gaussian rows in the first, route 2 in another one. Pi, GPT 6.3 Astra reviewed both parts and rejected both; Pi, Claude Opus 5.6 judged and corrected them in a third session. The reviewer rejected these corrections too, and they were corrected once more in a fourth session ([below](#c-review)). **Both routes are complete and all rows of the plan are within their limits.** $E_{\rm ref}$ and $u_{\rm ref}$ are [below](#c-reference). The reviewer accepted the last corrections without a finding, and the owner [accepted the part](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-c) on 2026-12-29; no human has reviewed any of it. A [second reader](#c-reading), also an AI, compared the published numbers with the papers. The CI has not run this part. No size, limit or rule of the [plan](#references) was changed, no gausslet energy was used and no share was formed.

<a id="c-reference"></a>
**Proposed reference energies**, hartree. All limits here use the $u_{\rm ref}$ of the same run:

| | He | Be | H2 | LiH | Limit |
| --- | --- | --- | --- | --- | --- |
| $E_{\rm ref}$, route 1 with the sizes of the plan | −2.8616799956122 | −14.5730231678030 | −1.1336295714684 | −7.9873522372211 | |
| Route 2 | −2.8616799956119 | −14.5730231683163 | −1.1336295714684 | −7.9873522372330 | |
| Route 2 less route 1 | $2.9\times10^{-13}$ | $-5.13\times10^{-10}$ | $3\times10^{-14}$ | $-1.19\times10^{-11}$ | $10^{-8}$ |
| Route 2 less its smaller sizes | $-6.5\times10^{-12}$ | $-6.3\times10^{-12}$ | $-2.0\times10^{-12}$ | $-1.22\times10^{-11}$ | |
| Route 2, 8 more nodes both ways | $2\times10^{-16}$ | $1.2\times10^{-14}$ | $1.4\times10^{-15}$ | $9\times10^{-15}$ | $10^{-11}$ |
| Ten times the largest change of route 1 | $8.6\times10^{-12}$ | $1.22\times10^{-7}$ | $1.9\times10^{-13}$ | $4.3\times10^{-9}$ | |
| $u_{\rm ref}$: sum of the magnitudes in the rows 3, 4 and 6. The row of the nodes is no part of it | $1.54\times10^{-11}$ | $1.225\times10^{-7}$ | $2.2\times10^{-12}$ | $4.34\times10^{-9}$ | $5\times10^{-6}$ |
| $u_{\rm ref}$ as recorded, rounded up | $1.6\times10^{-11}$ | $1.3\times10^{-7}$ | $3\times10^{-12}$ | $4.4\times10^{-9}$ | |
| $E_{\rm ref}$ less published; limit | $6\times10^{-15}$; $1.6\times10^{-11}$ | $5.1\times10^{-10}$; $1.2\times10^{-7}$ | $3.2\times10^{-11}$; $1.0\times10^{-9}$ | $1.63\times10^{-7}$; $5.04\times10^{-7}$ | |
| $2+V/T$, route 1; route 2; limit | $-1.7\times10^{-8}$; $3.0\times10^{-8}$; $4.6\times10^{-6}$ | $-1.1\times10^{-9}$; $1.2\times10^{-8}$; $1.8\times10^{-4}$ | – | – | |
| Gaussian energy above $E_{\rm ref}$, mEh; lower limit $-(u_{\rm ref}+10^{-8}$ hartree$)$ in mEh | $3.8\times10^{-5}$; $-1.0\times10^{-5}$ | 0.0010; $-1.3\times10^{-4}$ | 0.0048; $-1.0\times10^{-5}$ | 0.0076; $-1.4\times10^{-5}$ | above: 0.02 |
| Kinetic energy, route 2 less route 1, *reported* | $1.3\times10^{-7}$ | $1.8\times10^{-7}$ | $1.6\times10^{-7}$ | $-6\times10^{-8}$ | none |
| Occupied levels of both routes, largest difference | $2.2\times10^{-8}$ | $8.7\times10^{-8}$ | $3.5\times10^{-8}$ | $3.0\times10^{-8}$ | $10^{-6}$, *engineering* |

- For Be route 2 is the lower one and lies $1.2\times10^{-13}$ from the published value; route 1, which gives $E_{\rm ref}$ by the rule of the plan, lies $5\times10^{-10}$ above it. $u_{\rm ref}$ covers this 200 times.
- The kinetic energy has an error of first order in the residual, the total energy one of second order. So kinetic energies of the references are good to some $10^{-7}$ hartree only. For H2 and LiH only this *reported* difference would show a fault in the printed kinetic energy.

<a id="c-accept"></a>
**Acceptance.** Every run of the three programs, the integrals and `mahoqc-scf` included, leaves a record if it passes its own test, and none if it fails: the output as printed, all arguments or the input document, and the digest of the program file. `accept` reads the records of a system, 18 for He and Be, 24 for H2 and LiH, and evaluates every check of the plan again from the printed numbers: the closed forms and the one-electron energy of both routes with the bits of the solutions, all changes, route 1 against route 2, more nodes, $u_{\rm ref}$, the published number, the virial relation of both routes, and the Gaussian row on both sides, with the $E_{\rm ref}$ and $u_{\rm ref}$ measured there. It uses no earlier verdict. A record that is missing, belongs to another program or other arguments, or fails its own test makes it fail. The digest covers the program file, not the shared libraries of the system, and it does not date a record; a run removes its old record first.
What `accept` does **not** repeat are tests of the setup and no rows of the plan: the integrals of He and Be by route 1 in binary64, the Gaussian energy against the recorded one, `refusals` and `rules`. A Gaussian energy, or an energy of route 1 with the sizes of the plan, that differs from the recorded one leaves no record, so nothing can be accepted with it. The other three are separate tests: a failure of theirs fails the test run, and CTest then does not start `accept` if the integrals failed, but `accept` started by hand does not see it.
`compare` is the same without the Gaussian row and accepts nothing. It runs for LiH with sanitizers only.
Numbers written in the checker after the runs ($E_{\rm ref}$ within $10^{-11}$ hartree, upper values of the changes and of $u_{\rm ref}$, the Gaussian energies within $10^{-9}$) only **detect changes**. The default tests of the Gaussian energies of He and Be are of this kind and no row of the plan.

The [program of route 1](../../modules/gausslet_scf/tests/test_reference_charges.cpp) prints numbers only; the [checker](../../tools/symbolic/reference_gausslet.py) gives every argument and owns every expected value. Its closed forms come from Fourier transforms of $e^{-ar}/r$ with 60 digits, not from the coordinates of the program.

<a id="c-readings"></a>
**Readings where the plan is silent**, fixed before the first number but for the last one:

- The decay constant $\alpha$ belongs to the function: $e^{-\alpha r}$, $e^{-\alpha(\xi-1)}$. For one nucleus the last panel ends at the largest number of the rule below 60 bohr.
- Every parameter is changed **both** ways, the panels are halved, and "all together" runs twice: all sizes larger, with the larger and with the smaller decay constant. That is 11 changes for one nucleus and 17 for two.
- "Outer end by a fifth" moves the last end itself. The rule $45/\alpha$ times $\frac65$ would give LiH the same panels.
- <a id="c-coupling"></a>*The decay constant moves the box.* For two nuclei the plan ties the last end to $45/\alpha$. So a change of $\alpha$ alone also changes the box for H2 with the smaller constant (last $\xi$ 36.2 to 57.3) and for LiH with the larger one (23.0 to 14.7). LiH together with the larger constant ends at 17.5, below the 23.0 of the base, although all other sizes are larger. These runs are no isolated changes. The frozen rule and its runs stay. The reviewer changed $\alpha$ with the end of the base held fixed, with the same program: −1.1336295714684366 (H2, smaller) and −7.987352237232676 hartree (LiH, larger), and LiH together with the larger constant and 1.2 times the extent of the base −7.987352237233333. None exceeds the largest change of the table. These three numbers are the reviewer's and in no test.
- Route 1 alone is tested against the published numbers and with the virial relation too, with its own part of $u_{\rm ref}$, ten times the largest change. That part is smaller, so these tests are stricter than the plan. The rows of the plan with the full $u_{\rm ref}$ belong to the acceptance.
- The Gaussian calculations have `symmetry.enabled` false, so that the program separates no symmetry blocks; the functions still restrict the orbitals, for He and Be to spherical ones. This one was settled after both settings had been run once; the energies differ by at most $2\times10^{-13}$ hartree.

Of route 2, fixed before its program ran for the first time:

- $p_j$ and $P_l$ are normalized Legendre polynomials of $2x-1$ and $\eta$. The Gauss orders are the two maxima of the [text](../derivations/gausslet/gausslet-rhf.md#grh-eq-114). The 1s functions of the closed forms are no polynomials; there the orders are those that make $A$ exact, $n'+1$ and $l'+1$.
- <a id="c-damping"></a>*Damped iteration:* the next matrix is the mean of the last one and the new Fock matrix; no extrapolation. `refusals` tests this and the start for the first two matrices of the small case of H2, for every element: $M_0-h=G$, the field of two electrons in the lowest orbital, and $2M_1-M_0=F$, the Fock matrix of the orbitals of $M_0$. Found: at most $2\times10^{-14}$, with elements up to 97. The program forms $G$ and $F$ once more with the same code, so this shows the path and not that $G$ is right.
- The residual is $F c_a-\sum_bSc_b\epsilon_{ba}$ in the inverse metric, over all occupied orbitals together, as for route 1.

<a id="c-energies"></a>
**Route 1**, hartree. Known before from the plan: the numbers of the prototype and the published ones.

| | He | Be | H2 | LiH |
| --- | --- | --- | --- | --- |
| Energy, sizes of the plan | −2.8616799956122 | −14.5730231678030 | −1.1336295714684 | −7.9873522372211 |
| Kinetic energy | 2.8616799462 | 14.5730231517 | 1.1260824394 | 7.9913027307 |
| Residual; iterations | $4.5\times10^{-8}$; 7 | $7.1\times10^{-9}$; 9 | $7.6\times10^{-8}$; 7 | $3.5\times10^{-8}$; 10 |
| Change: 4 functions more, fewer (in $r$ or $\xi$) | $-2\times10^{-15}$, $9\times10^{-14}$ | $-4.4\times10^{-10}$, $3.1\times10^{-9}$ | below $2\times10^{-14}$ | $-1.1\times10^{-11}$, $1.6\times10^{-10}$ |
| 2 functions more, fewer in $\eta$ | – | – | below $2\times10^{-14}$ | $-3\times10^{-13}$, $1.2\times10^{-11}$ |
| Decay constant larger, smaller | $-2\times10^{-15}$, $8.6\times10^{-13}$ | $-5.0\times10^{-10}$, $1.22\times10^{-8}$ | below $2\times10^{-14}$ | $-1.4\times10^{-11}$, $4.3\times10^{-10}$ |
| Together, with the larger, smaller decay constant | $-2\times10^{-15}$, $6\times10^{-14}$ | $-5.1\times10^{-10}$, $2.3\times10^{-9}$ | below $2\times10^{-14}$ | $-1.2\times10^{-11}$, $4.2\times10^{-11}$ |
| Order, halved panels, outer end | below $10^{-15}$ | at most $10^{-14}$ | at most $2\times10^{-14}$ | at most $1.1\times10^{-13}$ |
| Nodes in $\eta$, largest $l$ | – | – | at most $10^{-14}$ | at most $2\times10^{-14}$ |
| Ten times the largest change; limit of $u_{\rm ref}$ $5\times10^{-6}$ | $8.6\times10^{-12}$ | $1.22\times10^{-7}$ | $1.9\times10^{-13}$ | $4.3\times10^{-9}$ |

- For Be the sizes of the plan lie $5\times10^{-10}$ above larger ones, as in the prototype. Nothing was changed for that.
- The changes of the **largest $l$ cannot show anything**: the density of the basis has degree at most 28 (H2) and 40 (LiH) in $\eta$ with the volume element, so all higher $l$ vanish, and the plan never goes below 30 and 50. The potentials for every $l$ are tested by the closed forms, where all $l$ count.
- For H2 all changes are rounding.

| Check | He | Be | H2 | LiH | Limit |
| --- | --- | --- | --- | --- | --- |
| Overlap, kinetic energy, attraction, largest difference | $8\times10^{-33}$ | $6\times10^{-34}$ | $4\times10^{-15}$ | $1.3\times10^{-14}$ | $10^{-11}$ |
| Repulsion of $a^2$, $b^2$, $a^2-b^2$ | $8\times10^{-34}$ | $2\times10^{-33}$ | $2\times10^{-15}$ | $1.6\times10^{-14}$ | $10^{-10}$ |
| Lowest one-electron energy | $6\times10^{-34}$ | $4\times10^{-27}$ | $1.0\times10^{-14}$ | $7\times10^{-14}$ | $10^{-9}$ |
| $\lvert2+V/T\rvert$; its limit with route 1 alone | $1.7\times10^{-8}$; $3.5\times10^{-6}$ | $1.1\times10^{-9}$; $1.8\times10^{-4}$ | – | – | |
| Energy less published | $6\times10^{-15}$ | $5.1\times10^{-10}$ | $3.2\times10^{-11}$ | $1.63\times10^{-7}$ | |
| Limit with route 1 alone | $9.6\times10^{-12}$ | $1.22\times10^{-7}$ | $1.0\times10^{-9}$ | $5.04\times10^{-7}$ | |
| Gaussian energy | −2.86167995803 | −14.57302214065 | −1.13362481649 | −7.98734468666 | |

He and Be are in binary128; their integrals are tested in binary64 too, where all differences are below $2\times10^{-15}$. The integrals are formed by the same code as the matrices of the basis, and every repulsion in both ways that the Fock matrix uses, by the potential and by the charges.

**What else is tested**, for both routes. A solution counts only if the program ended with its last line and status 0, the residual is at most $10^{-7}$ hartree, the same residual formed from the commutator of the Fock and the density matrix agrees within $10^{-10}$, orbitals are orthonormal within $10^{-12}$ and the parts add up. These are consistency tests of numbers that one program returns; the independent evidence are the closed forms, the one-electron energies, the other route, the published and the Gaussian energies.

- *Occupation.* Each program returns the eigenvalues of the block $C^{\mathsf T}FC$ of its final Fock matrix, the levels of the orbitals that gave the energy, beside the lowest levels of the whole matrix. They must agree within $10^{-7}$ hartree, and the gap above must be more than twice that. This is no choice: orthonormal orbitals with a residual of norm $d$ have levels within $d$ of as many eigenvalues of $F$. Found: at most $1.3\times10^{-11}$ hartree. A small residual alone does not show it: with the lowest orbital left empty both routes converge for H2, near −0.081 hartree with the sizes of the plan. `refusals` runs this case in a small basis, and the checker must refuse it.
- *Sizes.* Bits of the arithmetic, panels, points, orders, functions of orbitals and potential **in each coordinate** are read from the arrays that did the work, the decay constant from two values of the first function, the distance of the foci of route 2 from its first volume element. They must be those that were asked for, in every run. A product alone does not show a wrong shape.
- *Range.* The sum beyond the last node stops where the rest is below $\epsilon^2$ of its smallest part that is used ([design](../design/gausslet-rhf.md#implementation-c)). Before, 64 more terms left the range of binary64: overflow in every run of H2 and LiH that was looked at, without effect on any energy. Now the largest denominator is $10^{283}$ (LiH, together, smaller $\alpha$), and the program ends with an error if forming the grid raises overflow, invalid operation or division by zero, in every run.
- *Comparison with limits.* The checker reads printed numbers as exact fractions, and limits too, so sums, differences and comparisons of energies do not round. Only closed forms, roots and the expected one-electron energies have 60 digits.
- A changed parameter that leaves every number as it was fails, but for the largest $l$. `refusals` runs a small basis in every build and demands an error for an iteration that is cut off and for wrong arguments.
- `rules` tests the decisions on made-up numbers. Arguments of every run, orders, ends of the panels, sums, Gaussian shells and limits are written there from the plan a second time and not taken from the functions under test. Every term of $u_{\rm ref}$ is different from zero at once, every limit for energies is tried at its value and $10^{-15}$ hartree outside, with energies as the programs print them; limits beside a closed form or a root just inside and just outside, on both sides where there are two; and each fault in a record must be refused by `accept` for its own reason.

<a id="c-route-2"></a>
**Route 2.** The [program](../../modules/gausslet_scf/tests/test_reference_projection.cpp) was written from [`GRH-EQ-112`](../derivations/gausslet/gausslet-rhf.md#grh-eq-112), [`GRH-EQ-114`](../derivations/gausslet/gausslet-rhf.md#grh-eq-114) and the Hartree–Fock equations. That session did not open the program of route 1, its scratch files or a prototype. It knew the energies above, the published ones and, in words, how route 1 works, from this record, the design and the report of the first session. **The comparison was therefore not blind.**

<a id="c-common"></a>
*What both routes share*, so that a common error is possible: the Hartree–Fock equations; for two nuclei the coordinates with their volume element and scale factors, and Legendre polynomials in $\eta$ for the orbitals; the assumed symmetry of the orbitals; $Z$ and $R$; the rule of Gauss from Newton's method with the usual formula for the weights, and the recurrences of the Legendre polynomials; the exchange as a square of products with one orbital at a time; diagonalization and products of `linalg`; the energy as the trace of $h+F$ (in route 2 as a second form); the frame and the checker. The model that wrote both is the same. *Not shared:* code, functions in the first coordinate, domain, potential, quadrature sizes, iteration. Against common errors stand the closed forms by Fourier transforms, the one-electron energies, the published numbers and the Gaussian energies, whose functions and integrals are others; for He and Be these have s functions only and do not test the assumed symmetry.

| | He | Be | H2 | LiH | Limit |
| --- | --- | --- | --- | --- | --- |
| Smaller sizes | −2.8616799956054 | −14.5730231683100 | −1.1336295714664 | −7.9873522372208 | |
| Kinetic energy | 2.8616800805 | 14.5730233364 | 1.1260826038 | 7.9913026698 | |
| Residual; iterations | $7.0\times10^{-8}$; 26 | $6.8\times10^{-8}$; 33 | $8.9\times10^{-8}$; 27 | $9.4\times10^{-8}$; 44 | $10^{-7}$; 100 |
| Gauss orders in $x$ and $\eta$ | 98, 27 | 95, 41 | 95, 24 | 91, 38 | |
| Overlap, kinetic energy, attraction, largest difference | $1.2\times10^{-14}$ | $5\times10^{-15}$ | $9\times10^{-15}$ | $6\times10^{-15}$ | $10^{-11}$ |
| Repulsion of $a^2$, $b^2$, $a^2-b^2$ | $3\times10^{-15}$ | $3\times10^{-15}$ | $3\times10^{-15}$ | $4\times10^{-15}$ | $10^{-10}$ |
| Lowest one-electron energy | $3\times10^{-15}$ | $1.2\times10^{-14}$ | $2\times10^{-15}$ | $9\times10^{-15}$ | $10^{-9}$ |

- *Changes after the comparison.* The first complete version gave −2.86167999561194, −14.57302316831627, −1.13362957146840 and −7.98735223723304 hartree at once. After that only the **start of the iteration** was changed. It had been the bare one-electron operator, where 2s and 2p of one nucleus are degenerate, so rounding chose the start of Be and its three runs took 35, 44 and 46 iterations. Now it is the field of two electrons in the lowest orbital. The energies of the runs with the sizes of the plan moved by $3.1\times10^{-14}$ hartree or less.
- The limit of 100 iterations was set in the checker after 26 to 44 had been seen, in place of 2000 in the declared interface. A run that does not converge now ends within the time limit of its test.
- *Tested in addition:* the Gauss orders that the program returns, by the checker's own formula; the energy from the integrals against the energy from the Fock matrix, within $10^{-11}$ hartree (found, all sizes: at most $9\times10^{-15}$; both use the same moments and factors, so this is no independent test of the potential); residual and commutator as for route 1; the matrices in $\eta$ of the equation for the potential must be diagonal within rounding, or the program ends with an error; a run with other sizes that leaves every number as it was fails; the occupied levels of both routes, which are of first order in the residual, with ten times its limit; this check was added for a mutation, after the differences were known; and the orthonormalization in a metric that is not diagonal, the overlap matrix of four 1s functions, within $10^{-12}$.

**CI**, 2026-12-29: the run with this part, the corrected energy rule of part B and the merge of main passed (default tests; the job `full` took 196 minutes of its 240). The job `long` was not started; it runs at the closure of the milestone.

**Runs**, development host with other load, private image, 16 tests at a time; `gausslet-rhf-reference-*` and the test of the boundaries; final code after the [last corrections](#c-review), all four builds started together:

| Build | Passed | Time, s | Longest tests, s; largest memory |
| --- | --- | --- | --- |
| GCC Debug, binary32 and 64 | 18 of 18 | 6 | 6, `rules` of LiH |
| Clang Release, binary32 and 64 | 18 of 18 | 6 | 5, `rules` of LiH |
| GCC Release, all types, `long` | 116 of 116 | 137 | route 2: Be 136 and 132, smaller 49, LiH 114 and 110, smaller 33, He 29 and 24; route 1: LiH together 83 and 72, halved 53; Gaussian LiH 41. 1.42 GiB (Gaussian LiH), route 1 at most 0.32, route 2 0.13 |
| GCC Debug with sanitizers, all types, `long` | 115 of 115 | 407 | Gaussian H2 406; route 2: Be 346 and 339, smaller 188, LiH 331 and 324, smaller 191, He 95 and 93, H2 79 and 62; route 1: LiH together 125 and 117, halved 90. 1.31 GiB (Gaussian H2), route 1 at most 0.61, route 2 0.43 |

- **Gaussian LiH does not run with sanitizers.** It needs more than 2.0 GiB there, above the admission of 1.5, and cannot be divided. The [plan](#parts) asks the owner in this case, who [decided](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-c) on 2026-12-29 that it stays out of the builds with sanitizers. So no build with sanitizers accepts LiH, only `compare` runs there. In Release it needs 1.42 GiB. H2 is within the admission with sanitizers too.
- Without binary128 the solutions of He and Be are not registered, nor are the checks that need them, the acceptance of both atoms among them; route 2 for He and Be runs there, but is compared with nothing of route 1. The CI job without wide types accepts H2 and LiH.
- *First version too slow:* with sanitizers LiH had not finished after 7.5 minutes, because all functions were formed again for each Fock matrix. The program keeps their values now; the energies are the same within $2\times10^{-14}$ hartree.

**Mutations** on scratch copies. *Program of route 1*, 46 faults, before route 2 existed, GCC Release: all are caught but the last one of the table, which changes no result.

| Mutation | Failed check |
| --- | --- |
| Tail beyond the last node only for $l=0$, in both forms or in the potential only | repulsion of H2 and LiH, by $3\times10^{-5}$ and more |
| Tail lost in the potential, or in the exchange | repulsion by the potential; by the charges |
| $\xi+\eta$ and $\xi-\eta$ exchanged | attraction. The energies stay, because both nuclei are exchanged |
| $l=3$ left out; $2l+1$ missing; each also in one form only | repulsion |
| Part of the kinetic energy in $\eta$, factor $\frac12$, volume element; field $1/r$ | integrals |
| Charge of the inner panels, potential of the outer ones or inside the panel lost | repulsion |
| Exponents exchanged; second nucleus lost | integrals |
| Coulomb without 2, exchange twice, one orbital only in either; one-body energy counted twice; third level occupied | energies |
| Nuclear repulsion lost, twice, squared | sum of the parts; nuclear repulsion |
| Kinetic energy of one electron | virial relation; for two nuclei only the reported difference of the routes shows it, and the code is the same |
| Derivative of the Laguerre functions; scaled orbitals | one-electron energy; orthonormality |
| Iteration ended early, limit ignored or taken as success, threshold ten times larger | missing fields; `refusals`; residual |
| Residual of one orbital only, or too small by 10 or 1000 | commutator |
| Change of the outer end, of the panels, the decay constant, the order or the number of functions ignored | sizes that the program returns |
| Odd number of electrons, second nucleus without a distance, unknown argument accepted | `refusals` |
| Extrapolation left out | not caught: the plain iteration is another path to the same solution |

*Checker*, 65 faults, among them every term of $u_{\rm ref}$, every limit from one side, missing records and records of another program, each term of the closed forms: all are caught by `rules`. One survived at first, the order of the occupied levels; a case was added.

*Program of route 2*, 79 faults, GCC Release:

| Mutation | Failed check |
| --- | --- |
| Factor $1/x^2$ of $\mathrm d\xi$ lost, in each of the four places | integrals of the same form |
| $4\pi$ missing in the repulsion; in the potential; in the exchange | repulsion; the two energies |
| Exchange with the density of one orbital, in the Fock matrix; everywhere | the two energies; route 1 (Be, by 0.33 hartree), LiH does not converge |
| Coulomb with the density of one orbital, without 2; exchange doubled, larger by $10^{-3}$, or $a\ne b$ left out of the energy | the two energies |
| Exchange with the wrong sign | no convergence |
| Exchange larger by $10^{-7}$ and by $10^{-8}$, in both places alike | **route 1** only, by $6.6\times10^{-8}$ hartree for H2; recorded $u_{\rm ref}$ |
| $1-x^2$, $1-\eta^2$, $\eta^2$ or a factor $\frac12$ wrong; foci exchanged; one $l$ left out | integrals, or the matrix in $\eta$ is not diagonal |
| Decay $x^2$ in place of $x$ for the potential; $x$ in place of $x^2$ for the orbitals | repulsion; more nodes, because the orders are no longer exact |
| Derivatives, recurrence, weights and interval of the rules | integrals; one-electron energy |
| Orders too low, orbitals or rounding up forgotten, more nodes ignored | orders; not diagonal |
| More nodes reported but not used | run without any effect |
| Second nucleus lost; one-body energy or kinetic energy of one electron; nuclear repulsion lost | one-electron energy; the two energies; virial relation of the atoms; sum of the parts |
| Third orbital occupied; levels of another operator | no convergence; levels of route 1 |
| Threshold, test or limit of the iteration; residual of one orbital, too small, in another metric; orbitals not normalized | residual; `refusals`; commutator; orthonormality |
| Each refusal of wrong arguments | `refusals` |

Five were not caught.

- Start from the bare operator, and no damping: another path to the same solution. Total energies agree within the rounding, but the number of iterations changes (H2 without damping 10 in place of 27) and with it what is of first order in the residual: for H2 the kinetic energy by $2\times10^{-8}$ and the occupied level by $4\times10^{-9}$ hartree. The damping belongs to the plan as a difference between the routes. Both are caught now by the [test of the first two matrices](#c-damping).
- The inverse factor transposed in the last orthonormalization, whose correction is rounding there. It is wrong for a general metric; the new test in `integrals` catches it.
- Both nuclei exchanged: the mirror image. The energies are the same, the labels are not.
- A defect of the orthonormality reported as zero. The orbitals are right, but the witness is lost.

A fault in **one** route only was also put into its records: every energy of route 1, or of route 2, moved by $1.1\times10^{-8}$ hartree is refused for all four systems.
*Checker*, 28 faults in the parts that are new with route 2: all are caught by `rules`. Five survived at first: in the acceptance the levels, the recorded $u_{\rm ref}$, the published number or the virial relation of route 2 not tested, because it had been tried with good records only, and the orders of the integrals; made-up records and outputs with one wrong number were added.

<a id="c-review"></a>
*Reviews and judgement*, 2026-12-28 and 29. Pi, GPT 6.3 Astra reviewed the first session (3 major and 6 minor findings, 1 nit) and then route 2 (1 major and 3 minor findings, and 1 major one on the required reading), and rejected both. Pi, Claude Opus 5.6, the model of the implementers, judged them in a third session. The major ones on program and checker were reproduced with the old files first. All were accepted but for a part of one:

- *The row of the Gaussian energies used recorded numbers.* For Be an energy $1.36\times10^{-7}$ hartree below $E_{\rm ref}$ passed, while the measured $u_{\rm ref}$ allows $1.325\times10^{-7}$. The row is formed in [`accept`](#c-accept) now, with measured numbers.
- *`accept` was no gate.* It passed for H2 with a one-electron energy of zero in all 21 records and without any test of the integrals or the Gaussian energy. Now it evaluates every check itself.
- *Sizes really used.* Route 2 with one potential function less in $x$ or in $\eta$ passed everything. Both programs return the sizes of their arrays now.
- *`rules` accepted wrong checkers:* the route difference and the smaller sizes combined by their maximum in place of the sum, the smaller orbitals with the large potential, the one-electron test always of route 1, its limit $10^{-5}$, no uncertainty in the Gaussian row. The expected values are written down independently now, and all five fail.
- *Occupation*, called minor by the reviewer and treated as major: a converged state of H2 with the second level occupied passed the test of a single solution in both routes. Only the comparison with other energies would have shown it.
- *Overflow* in the sum beyond the last node, limits formed with 15 digits before the precision was set, fields that accepted impossible values, include forms and links that the test of the boundaries did not see, and statements stronger than their evidence: corrected. The [coupling](#c-coupling) of the decay constant and the box is recorded without new runs.
- *Not followed at first:* a test of the first step of the damped iteration. The reviewer then showed that it needs no second program; see the third look.
- *Required reading:* see the [provenance](../provenance/derivation-map.md).

*Unchanged numbers.* All fields that the old programs printed, energies included, are the same in every bit in all 72 runs, in GCC Release and with sanitizers. The only exception is `decay` of route 1, last bits, because it is measured now and was a copy of the argument before.

*Mutations after the corrections*, scratch copies, GCC Release. The tables above are those of the implementers and were not repeated as a whole. *Programs*, 20 faults:

| Mutation | Failed check |
| --- | --- |
| Route 1: 64 more terms beyond the last node (also with Clang) | the program ends: overflow in the grid |
| Tail only for $l=0$ | repulsion of H2 and LiH |
| Second level occupied, route 1; route 2 | occupied levels |
| Occupied levels copied from the lowest ones, route 1; route 2 | `refusals`: the state with the wrong occupation is accepted |
| Route 1: other decay constant; one $l$, one node, one function less | decay constant; orders; number of functions |
| binary64 in place of binary128 | bits of the arithmetic |
| Route 2: potential with one function less in $x$; in $\eta$; orbitals with both numbers exchanged | functions of the potential; of the orbitals |
| Route 2: more nodes in $x$ only | orders |
| Route 2: inverse factor transposed | orthonormal columns |
| Route 1: sum ended at the smallest term that is used. Route 2: no damping; start from the bare operator | not caught; the energy of H2 is the same within rounding. The last two are caught [now](#c-damping) |
| Route 2: printed kinetic energy halved, the sum kept | not caught for H2, where only the reported difference shows it; for the atoms by the virial relation |

*Checker*, 68 faults, among them each part of `accept` left out, each limit, each new size and each term of $u_{\rm ref}$: all are caught by `rules`. Two survived at first, one occupied level too few and the rounding up in the Gauss orders, which the even sizes of the plan do not show; two cases were added.

*Third look*, 2026-12-29. Pi, GPT 6.3 Astra checked the corrections and rejected them (1 major and 4 minor findings). Pi, Claude Opus 5.6 judged this in a fourth session, reproduced the major finding and the refused decimal number, accepted all five and corrected them. No size, limit or energy changed.

- *Shape of the orbitals of route 1.* Only their number was returned. H2 with 21 by 16 functions in place of 24 by 14 passed everything, although the change that was asked for had never been made. Both numbers are returned now from the tables of the Laguerre and Legendre functions.
- *Found in the search for more of this kind:* for He and Be nothing that route 2 returned for a solution depended on the distance of the foci. With 1.0 in place of 0.8 bohr in all three runs He was accepted. The distance is measured now.
- *A failed producer* left its record, and `accept` alone then passed. Now it leaves none, and the text on [`accept`](#c-accept) says what is not repeated.
- *Start and damping* of route 2 are [tested](#c-damping) for the first two matrices.
- *Differences of decimal numbers* were formed in binary with 60 digits: −1.133629571458406 less −1.133629571468406 was refused at the limit $10^{-11}$, which it meets. They are exact now.

*Unchanged numbers.* All fields that the programs printed before, energies included, are the same in every character in all 72 solutions, the 10 runs of the integrals and the Gaussian energies, in GCC Release and with sanitizers. New are the two numbers of the orbitals of route 1 and the distance of route 2.

*Mutations*, scratch copies, GCC Release. *Programs*, 8 faults, all caught: 21 by 16 functions for 24 by 14, and both numbers exchanged (orbital functions); another distance of the foci for atoms, and one larger by $10^{-11}$ of itself (distance); start from the bare operator or with half the field, no damping, damping by 0.4 (first two matrices, by `refusals` only). *Checker*, 38 faults, all caught by `rules`: each new test left out or weakened, the record written before the producer's own test, numbers in binary with 60 digits, ten limits wider and narrower by $10^{-15}$, and a strict comparison in three places.

*Last look*, 2026-12-29. Pi, GPT 6.3 Astra checked the second corrections, repeated its own counterexamples and some of the mutations, and accepted them without a finding.

<a id="c-reading"></a>
*Second reading of the published numbers*, 2026-12-29. Pi, GPT 6.3 Astra wrote down the energies, their conditions and the remarks of White (2026) on false states from page images of the papers before it opened the documents that quote them here, and then compared both. All energies, signs, units, distances, tables and pages agree. Four remarks on wording, two minor and two nits, were entered by the orchestrating agent, Claude Opus 5.6: the conditions of the case of Cr2, the meaning of the allowed differences, the kind of the finite-difference value and this record. Not covered: the works that Mitin (2000) quotes were not opened, and the volume and page range of Cinal (2020), which its title page does not show, rest on the earlier comparison with Crossref.

<a id="part-d-record"></a>
## Part D record

2026-12-29, AI assistance: Pi, Claude Opus 5.6 (implementation). Pi, GPT 6.3 Astra reviewed it and rejected it; Pi, Claude Opus 5.6, the model of the implementer, judged and corrected it in another session ([below](#d-review)). The reviewer checked the corrections and rejected them once more (1 major, 2 minor findings, 1 nit); Pi, Claude Opus 5.6 [corrected](#d-recheck) this in a third session. The reviewer then [accepted](#d-last) the second correction with two changes of wording. No human has reviewed or read it, and the CI has not run it. Test code only: the [open function](../../modules/gausslet_scf/tests/open_function.hpp) with its [probe](../../modules/gausslet_scf/tests/test_open_function.cpp), which prints numbers only, and the [checker](../../tools/symbolic/relax_gausslet.py), which owns the orbitals, the expected values and the limits ([design](../design/gausslet-rhf.md#implementation-d)). The complete integrals, rules, sizes, uncertainty and records are those of [part C of G2](gausslet-product.md#part-c-record), whose probe and checker were not changed; nor were those of part B. No size, limit or rule of the plan was changed.

<a id="d-share"></a>
**No share is formed here.** This part gives the signed error, $U$, $\varrho_+$ with the decision of the plan whether it may be added, and how the error may be quoted. The sum of the three, the gate of the [promotion table](#rows) and the outcome belong to [part E](#parts), and so does the test that the weights of the farther site exceed the gate; their errors are given below for it. No energy is compared with a reference energy.
*The sums are not unseen.* The first version of this part formed them for all eight cases, compared them with the gate and printed them, from its first full run on. The implementer saw them, wrote them into this record and told the owner on 2026-12-29, before part E. They were removed by the judgement of the review. So part E cannot present its row of the diagonal rule as blind.

<a id="d-results"></a>
**Error of the diagonal rule and relaxation**, for the orbitals $C_{\rm d}$ made from S1, the [chosen](#selection) solution of all eight, as in [part B](#b-energies). In mEh, where nothing else is said. $\Delta E_{\rm d}$ is measured, $U$ and $\varrho_+$ are **estimates**. $\varrho_+$ may be added in all eight cases; its limit is 0.04.

| System | $\gamma$ | Coulomb | Exchange | $\Delta E_{\rm d}$ | $U$ | $\varrho_+$ | Quoted as | Weights of the farther site | Of the next site |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| He | 0.28 | $3.61\times10^{-5}$ | $-1.81\times10^{-5}$ | $1.81\times10^{-5}$ | $4.8\times10^{-7}$ | $1.1\times10^{-8}$ | value | −203 | 2.51 |
| He | 0.35 | $3.22\times10^{-4}$ | $-1.61\times10^{-4}$ | $1.61\times10^{-4}$ | $4.8\times10^{-7}$ | $5.9\times10^{-7}$ | value | −238 | −1.55 |
| H2, 1.4 bohr | 0.28 | $1.63\times10^{-5}$ | $-8.17\times10^{-6}$ | $8.17\times10^{-6}$ | $2.2\times10^{-7}$ | $6.8\times10^{-9}$ | value | −122 | −1.11 |
| H2, 1.4 bohr | 0.35 | $1.46\times10^{-4}$ | $-7.32\times10^{-5}$ | $7.32\times10^{-5}$ | $2.0\times10^{-7}$ | $3.4\times10^{-7}$ | value | −142 | −5.43 |
| Be | 0.28 | $1.03\times10^{-4}$ | $-7.39\times10^{-5}$ | $2.90\times10^{-5}$ | $1.5\times10^{-5}$ | $5.9\times10^{-7}$ | **upper magnitude** | −924 | 26.2 |
| Be | 0.35 | $9.38\times10^{-4}$ | $-6.42\times10^{-4}$ | $2.96\times10^{-4}$ | $1.3\times10^{-5}$ | $2.3\times10^{-5}$ | value | −1090 | 21.3 |
| LiH, 3.015 bohr | 0.28 | $5.82\times10^{-5}$ | $-2.77\times10^{-5}$ | $3.05\times10^{-5}$ | $7.5\times10^{-6}$ | $1.9\times10^{-7}$ | value | −719 | 20.4 |
| LiH, 3.015 bohr | 0.35 | $5.35\times10^{-4}$ | $-2.55\times10^{-4}$ | $2.79\times10^{-4}$ | $6.1\times10^{-6}$ | $7.5\times10^{-6}$ | value | −847 | 16.3 |

None is unresolved. $\varrho_+$ is at most $2.3\times10^{-5}$ mEh, 1700 times below its limit, so no self-consistent calculation with the complete interaction is needed. For Be at 0.28 no value may be quoted, only an estimated upper magnitude: $U+\varrho_+$ is more than half of the error. Most of $U$ there is the estimate of the stored integrals ($1.2\times10^{-5}$ mEh).

- *With wrong weights* the error must differ from the right one by more than $10(U+\varrho_+)$, for the next site and for the farther one. The last two columns show the errors; in magnitude they are at least 1.1 and 122 mEh.
- *Against planning data.* Errors, sums of squares and the prototype's estimate agree with the [notes](../notes/gausslet/g3-gausslet-rhf-notes.md#relaxation-pilot) within one unit of the last digit given there. Those numbers were known before the runs. They come from the same test code of G2 for the integrals and another program for the open function.
- *Against the reviewer.* The reviewer formed errors, $U$, $\lVert\delta\rVert$, $\varrho_+$ and quotations again from the raw records with an own program. All agree, but for $\varrho_+$ of He at 0.35: $2.09\times10^{-6}$ mEh there, $5.86\times10^{-7}$ here. The records settle it: the smaller number belongs to $\lambda_1=0.78810$ hartree of He, the larger one to 0.22088, that of Be at 0.28, which the reviewer had put in its place to show that the checker did not notice. It does [now](#d-binding).

*What $\varrho_+$ consists of*, hartree:

| System | $\gamma$ | $\lVert\mathcal R\rVert$ | $u_{\mathcal R}$ | $\lVert\delta\rVert$ | $\lVert\delta_a\rVert$, two orbitals | $\lambda_1$ |
| --- | --- | --- | --- | --- | --- | --- |
| He | 0.28 | $1.8\times10^{-8}$ | $1.8\times10^{-8}$ | $1.460\times10^{-6}$ | – | 0.78921 |
| He | 0.35 | $9.7\times10^{-7}$ | $4.6\times10^{-9}$ | $9.764\times10^{-6}$ | – | 0.78810 |
| H2 | 0.28 | $1.9\times10^{-8}$ | $1.2\times10^{-8}$ | $8.754\times10^{-7}$ | – | 0.48481 |
| H2 | 0.35 | $7.5\times10^{-7}$ | $3.1\times10^{-9}$ | $5.666\times10^{-6}$ | – | 0.48596 |
| Be | 0.28 | $3.8\times10^{-8}$ | $1.3\times10^{-7}$ | $5.520\times10^{-6}$ | $4.76\times10^{-6}$, $2.79\times10^{-6}$ | 0.22088 |
| Be | 0.35 | $4.4\times10^{-8}$ | $2.9\times10^{-8}$ | $3.543\times10^{-5}$ | $3.11\times10^{-5}$, $1.70\times10^{-5}$ | 0.22239 |
| LiH | 0.28 | $5.1\times10^{-8}$ | $1.2\times10^{-7}$ | $2.591\times10^{-6}$ | $2.36\times10^{-6}$, $1.07\times10^{-6}$ | 0.15839 |
| LiH | 0.35 | $3.9\times10^{-8}$ | $2.6\times10^{-8}$ | $1.722\times10^{-5}$ | $1.58\times10^{-5}$, $6.83\times10^{-6}$ | 0.15852 |

$\delta$ decides everywhere; residual and rounding together are at most 12 % of the sum of the three norms (H2 at 0.35). The estimated relaxation is at most 8 % of the error of the rule (Be at 0.35), with the factor of two for $\lambda$.

<a id="d-binding"></a>
**What the numbers belong to.** A solution, a choice or a measurement of another system, $\gamma$, start, list of starts, program or run is refused.

- *Starts and choice.* The files of part B do not say what they belong to. Its checker was not changed. Instead this part runs all 28 starts and the eight choices once more, with the program and the rules of part B, and keeps a record of each: system, $\gamma$, start and all commands of the solver as the question, the numbers and a digest of the file with the orbitals as the data. The question of the choice has the digests of exactly the starts of the plan, that of the orbitals the digest of the choice. A choice of an escape, which part B leaves without numbers of its own, carries them. All 28 solutions and eight choices have the numbers of part B; the orbital files agree in every byte.
- *Run of G2.* `elements`, `minimum` and each total write down the run of part C of G2 whose panels and rules they used. A total refuses records that rest on another one.
- *Terms and settings.* The probe of the open function says what it has used, from the objects that did the work: precision of both types, cuts of amplitudes and pairs, products, amplitudes and outer and inner nodes of each axis, count of the roundings, the pairs $(\mathbf m,\mathbf m')$ of every sum, and each term when it is added, with its exponent, weight and the number of nodes at which it is sharp. The checker forms all of these from the plan and compares. A total needs the terms 0 to 94 exactly once over the parts of a potential.
  The probe of G2 counts its roundings from the nodes of the rule that has run. The checker forms this count for each rule and system, so an answer by another rule is refused too. The pieces `sizes` and `samples` have no such mark: the probe of G2 does not print one and was not changed. The first enters $U$ through $I^+$, whose terms must exceed those of the measurement, the second is itself the independent evaluation.

<a id="d-reading"></a>
**What is tested when a record is read.** A record is accepted from the same run and the same programs, for the same question and unchanged since it was written. Then the test that reads it applies the rules of the test that wrote it, by the same function: to the settings, to each number that follows from the plan, and to the relations inside the record.

- *Start:* the summary must be that of the file which the program of part B has written beside the orbitals, and the digest of the orbitals that of their file.
- *Choice:* a chosen start must have the numbers and the orbitals of its own record. An escape has no other record.
- *Orbitals:* they are formed again from the file of the chosen solution and must agree in every bit. The curvature must be that of the choice, exactly. The residual must agree with that of the solution within both roundings, its rounding within $2^{-20}$; both must keep their decimal limits. The mean field of the rule must give the Coulomb and exchange energies beside it. These rules stand in one place, for writing and for reading.
- *Integrals and open vectors:* each answer and its settings by the tests of the program that wrote it. The second contraction with the orbitals is repeated on the assembled potential, for LiH at 0.28 not on each half of its terms. The total compares them with each other, with the samples and with the energies of the solver.

*What this is for.* It guards against mix-ups of genuine files, and against stale and damaged records. It is no protection against forgery: whoever changes measured vectors so that all relations still hold, and signs every record again, is not noticed, and this is not claimed.

*Numbers without a second source.* For these a changed number in a record that is signed again is seen only if it leaves its range, or not at all, unless the calculation is repeated:

| Record | Number | What remains |
| --- | --- | --- |
| Choice | smallest curvature; the decision itself; all numbers of an escape | positive, and the solution complete. The curvature then passes unchanged into the orbitals and the total |
| Orbitals | residual, inside both roundings; its rounding, inside $2^{-20}$ | a residual that is wrong by all of this changes $\varrho_+$ by at most $7.6\times10^{-8}$ mEh (Be at 0.35) or 18 % (LiH at 0.28) |
| Orbitals | mean field of the rule, the part orthogonal to the orbitals; kinetic energy | the first one [as said below](#d-open); the second is compared with the kinetic form of G2, in the total only |
| Integrals | estimates of the errors of weights, interaction and action; the two integrals with wrong weights and their charges | the three estimates positive; the integrals with wrong weights only through the condition on the energies formed from them, [as said above](#d-results); the charges, which have a sign, are printed only |
| Integrals | the results of the coarse rule and of the panels below the limit of the samples; $I^+$ and its terms; moments of the samples | $2^{-40}$ of the scale of each term; $I^+$, enlarged by the factor $1+2^{-20}$, not below the terms of the measurement; positive |
| Integrals | lost norms, metric, error of the kinetic form, squares of the orbitals | equal in four records of each integral |
| Open vectors | the part orthogonal to the orbitals | the second run, for He at 0.28 only |
| All | time and memory | their limits |

No test of this part reads the record of a total. Part E will be the first, and it must not take its numbers without a test: they can be formed again from the other records by the same assembly.

<a id="d-orbitals"></a>
**The orbitals.** One file for each system and strength: mean with the mirror images in $x$ and $y$, orthogonalized, rounded once; even in every bit. All programs use these numbers, tested by a digest.

| Compared | Largest ratio to the limit | Limit |
| --- | --- | --- |
| Change of $\hat F_{\rm d}$ from the energy of the solution with the same arrays | $8.6\times10^{-7}$, at most $3.9\times10^{-14}$ hartree | $c(E_{\rm d})$; belongs to the rest |
| Residual computed again | 0.49 (He at 0.35, as in part B) | $2\times10^{-6}$ hartree |
| Its rounding | 0.25 (Be at 0.28) | $5\times10^{-7}$ hartree |
| Returned residual against that of the returned images | $2.3\times10^{-7}$ | $2(N+2n_o+8)\epsilon$ times the norm of all absolute terms, formed by the checker |
| Residual against that of the solution | $1.9\times10^{-7}$ | both roundings |
| Rounding of the energy and of the residual against those of the solution | $3.8\times10^{-9}$ | $2^{-20}$ |
| Change of the orbitals | $4.4\times10^{-8}$ | $8\lVert\mathcal R\rVert/\lambda_1$, that of the [stages](#selection) |
| $\lvert C^{\mathsf T}C-1\rvert$ | 0.048 | $2^{-50}$, one rounding of the elements |
| Energies of the solver against the diagonal integrals of G2: Coulomb, exchange; against the kinetic form of G2; mean field against these energies | 0.056, 0.059; 0.087; 0.027 | $2^{-40}$ of the size, for the kinetic energy that of G2 |

The estimate of the rounding of the residual, $u_{\mathcal R}$, enters $\varrho_+$ as the program of part A gives it. It was formed again by an oracle on the small sets of parts A and B only; here it is tested for its size and against that of the solution. This is an assumption on production and no independent evidence at full size.

<a id="d-open"></a>
**The open function.** Largest ratio of an error to its limit:

| Check | Ratio | Limit |
| --- | --- | --- |
| $\sum_{\mathbf i}c_{\mathbf ia}(\chi_{\mathbf i}f_b\vert cd)$ against $(ab\vert cd)$ from the density of $ab$ and the same potential, all systems | 0.0090 | $2^{-40}$ of $\sum_{\mathbf i}\lvert c_{\mathbf ia}(\chi_{\mathbf i}f_b\vert cd)\rvert$ |
| $(cd\vert cd)$ against the integral of the same rule by the program of G2, which forms no potential; the sum over the occupied pairs against that of the summed density | $3.2\times10^{-5}$ | $2^{-40}I^+$ |
| $(ab\vert cd)$ and $(cd\vert ab)$ from two potentials | $5.2\times10^{-5}$ | $2^{-40}$ of the root of both $I^+$ |
| Every element on the set D of G2 against its four-index panels, 95 terms, cut 80, folded, two orbitals, three potentials | $1.7\times10^{-6}$ | $\theta_1(J_{\max}+\lvert J\rvert)$ of [item 1 of G2](gausslet-product.md#diagonal-share); uncertainty of the panels 0.24 of a quarter |
| The same for complete arrays on six functions, cut 40 | $3.2\times10^{-6}$ | the same |
| Default tests: every element on D and on $3\times2\times4$ functions of G, cut 4, a given sum of six terms, against products of the integrals of the axes | 0.017 | $2^{-44}$ of the sums of absolute terms, that of the element plus the largest one |
| He at 0.28, coarse rule (a) and cut 60: $\lVert\delta-\delta'\rVert$ | 0.010, that is $1.5\times10^{-9}$ of $1.46\times10^{-6}$ hartree | $\frac1{10}\lVert\delta\rVert$ |

The last row is the only one at full size that sees the part of $\delta$ orthogonal to the orbitals, and it holds the mean field of the diagonal rule fixed. That field is compared at full size through its energies only, which see the part along the orbitals. An error in the orthogonal part of one of the two fields can make $\delta$ larger or **smaller**. The evidence against it is that of the small sets: every element of the complete integrals, and the change of the residual by complete matrices in `minimum`.

<a id="d-minimum"></a>
**The estimate against a local relaxation**, dense program with the complete integrals from panels, 95 terms. The dense program ends at a stationary point of $F$ with a positive smallest curvature. That this is the global minimum is not shown, so $\varrho$ here is the relaxation to this **local** solution, found once as $F_{\rm d}(C)-F_{\rm local}-\Delta E_{\rm d}(C)$ with $\Delta E_{\rm d}$ and $\delta$ from the programs of the measurement, and once as $F(C)-F_{\rm local}$ from the dense energies alone:

| Set | Occupied | $\lVert\mathcal R\rVert$, hartree | $\lVert\delta\rVert$, hartree | $\Delta E_{\rm d}$, mEh | $\varrho$, mEh: with $\Delta E_{\rm d}$; dense energies | Second order with $\mathcal H$ of $F$, mEh | $\varrho_+$, mEh | $\varrho/\varrho_+$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| D, 18 functions, converged | 1 | $6\times10^{-11}$ | 0.170 | −250 | 0.0268556; 0.0268555878 | 0.0268555915 | 0.1646 | 0.16 |
| D, after the first update | 1 | 338 | 0.556 | −116 | $1.15949\times10^5$; the same | $1.20197\times10^5$ | $7.10\times10^5$ | 0.16 |
| $2\times1\times3$ functions, converged | 2 | $2\times10^{-9}$ | 0.369 | 9128 | 0.187481; 0.187481463 | 0.187481433 | 0.756 | 0.25 |

- $0\le\varrho\le\varrho_+$ holds in all three, both ways. These sets are tiny boxes with errors of the rule of hundreds and thousands of mEh; they test the formula and the programs, and say little on the size of $\varrho/\varrho_+$ in full systems.
- *Own checks.* Both values of $\varrho$ against $2(\mathcal R+\delta)\cdot\mathcal H^{-1}(\mathcal R+\delta)$ with the matrix $\mathcal H$ of $F$ at $C$, before $\frac12\lambda_1$ takes its place. The limit is $2^{-16}$ of this **model** for the converged solutions and a sixteenth after a single update. The first value has the allowance of the programs in addition, which is 0.62 % of the model for D and 0.53 % for two orbitals and hides everything smaller; after one update it is negligible. The second value has no allowance. Its largest differences are $1.4\times10^{-7}$ and $1.6\times10^{-7}$ of the model for the converged solutions and 3.5 % after one update.
- The smallest curvatures of $F_{\rm d}$ at $C$ and of $F$ at its local solution are 704.27 and 704.57 hartree with one orbital, 720.9 and 716.0 with two. That $\frac12\lambda_1$ of $F_{\rm d}$ is below that of $F$ for the four systems stays an assumption.
- *Two orbitals.* On D two orbitals would leave one of two equal levels empty. The plan names D only; the case on $2\times1\times3$ functions was added. From s functions the solver ends at a saddle point of $F_{\rm d}$ there (smallest curvature −713 hartree), so this case starts from random vectors.

<a id="d-tests"></a>
**Tests.** `gausslet-rhf-diagonal-`, 179 in all, four of them by default:
*Note of 2026-12-29.* A fifth one, `registered`, which compared the generated list of the tests with an own one, was removed with part E by the [owner's rules](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-qa); it failed in the CI, where CMake writes this list in another form. The counts of runs and mutations below contain it. Since the same day the records are bound to the probes and their data, not to the checkers ([taken over](#e-taken)).

| Test | Content | Registered |
| --- | --- | --- |
| `begin` | starts a run, as in G2 | fixture of all |
| `rules` | $\varrho_+$, its use, $\delta_a$ for two orbitals in fractions, the representative, quotations for 16 cases with one and two orbitals each, decimal limits, records, transplanted starts and choices, an escape, another summary beside a start; the record of the orbitals with one change and signed again, 20 faults, among them those of the recheck in curvature, residual and rounding; and the **complete assembly** of `total` on made-up evidence for three systems, whose results are formed in another way, with 14 or 16 faults in the evidence for each | default |
| `small-d`, `small-g` | the open function, pairs beyond a shorter cut, five terms divided in three and in two, 24 changed answers and eight other questions, refusals of the probe | default |
| `elements`, `minimum-1`, `minimum-2` | [above](#d-open); they read the panels of G2 | `long` |
| `start-SYSTEM-GAMMA-START`, `choice-SYSTEM-GAMMA` | the starts and the choice, 28 and 8 tests | `long` |
| `orbitals-SYSTEM-GAMMA` | the representative, 8 tests | `long` |
| `share-SYSTEM-GAMMA-INTEGRAL-` with `steps`, `coarse`, `panels`, `sizes`, `samples` | the integrals of [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009), 100 tests | `long` |
| `open-SYSTEM-GAMMA-PRODUCT-fine-PART`, `open-he-028-00-coarse-0` | one potential each, for LiH at 0.28 one half of the terms, 20 tests | `long` |
| `total-SYSTEM-GAMMA` | all identities, relaxation, quotation, 8 tests; its record has the results for part E | `long` |

`long` means Release with binary128 and without sanitizers, as in part C of G2; these tests run on the development host only. A total needs the records of all its tests, of `rules`, `small`, `elements` and `minimum`, and those of G2 for rules, small sets, nodes and samples of the system. The latter are read by the program of G2. Every comparison is counted, and the number that is demanded comes from the dimensions. The old record of a test goes first, before any file is read, so also a failure at the start leaves none. A missing, changed or foreign record makes the total *unresolved* (status 3), a failed check is a fault (status 1).

*Which numbers are compared with decimal limits.* The limits 0.04 mEh for $\varrho_+$, $2\times10^{-6}$ hartree for the residual and $5\times10^{-7}$ for its rounding are fractions, and the computed numbers are compared exactly. For $\varrho_+$ these are the four numbers of the last table and not the rounded estimate: $4(\lVert\mathcal R\rVert+u_{\mathcal R}+\lVert\delta\rVert)^2\le4\times10^{-5}\lambda_1$. For the quotation they are $\Delta E_{\rm d}$ and $U+\varrho_+$ with the 170 bits of the checker. The threshold that the solver gets is another matter: it is the binary64 number next to $10^{-6}$, $4.5\times10^{-23}$ below it, and the [stages](#selection) of part B use the same one.

<a id="d-readings"></a>
**Readings and additions**, where the plan is silent or not clear:

- *Verdict.* The [parts](#parts) ask this part for the verdicts of the four systems and also say that no share is formed before E. The strict reading is used, [above](#d-share).
- *Five processes for each integral*, not three. In the cost pilot rule (a) in both sizes with the diagonal rule took 878 s for LiH at 0.28, next to 15 others, without the time of the checker; in the first full run the sum of absolute terms with the independent evaluation took 1001 s. The plan admits 900 s and asks for a division. Both are divided now, for all systems. Sizes and rules are the same.
- *Two processes for each potential of LiH at 0.28*, every second term of the sum in one, as the plan foresees: one process took 893 to 960 s in the second full run. The total adds the open vectors.
- *$\lVert\mathcal R\rVert$ and $u_{\mathcal R}$ in $\varrho_+$* are those of $C_{\rm d}$, $\lambda_1$ that of the chosen solution at the point.
- *$(ab\vert cd)$ of the same rule* comes from the density of $ab$ and the potential of $cd$ in the same process; for $ab=cd$ also from the program of G2.
- *Coarse run:* rule (a), coarse, for both sides of the difference in one step: potential and cut change together, as the plan says. It is demanded for He at 0.28 by name, its arrays must be smaller than those of the first run by the words of both answers, and its numbers must differ.
- *The mean field* $2Jc_a-Kc_a$ of the diagonal rule is compared in `total` with the energies of the solver, because $\delta$ rests on it.
- *$F$ in the small set* has the panels of G2, the stored sum and the one-body matrix of production.
- The total prints no comparison of the self-repulsion with $\frac58Z$, which G2 has for one-electron orbitals.

<a id="d-seen"></a>
**What was seen before a rule was made**, all on 2026-12-29. None of these rules is one of the plan, and none decides a number of the first two tables.

1. *Before the work:* the errors and the relaxation of all systems from the [prototype](../notes/gausslet/g3-gausslet-rhf-notes.md#relaxation-pilot).
2. *Cost pilot,* 09:40 to 10:18: the complete integrals of Be, LiH and of He at 0.35. No difference was formed.
3. *10:30:* He at 0.35 was evaluated once by hand, before any full run, with the numbers of today.
4. *`small`:* the limit was the sum of absolute terms of each element. A ratio of 0.42 was seen, and that of the largest element was added.
5. *`minimum`:* the start from random vectors for two orbitals, after the saddle point had been seen.
6. *First full run,* 11:06 to 11:58, 120 tests: all results, and the sums that are no longer formed. The limit for the second order was a sixteenth in all cases.
7. *A second run* was started at 12:07 and stopped by the implementer after eight minutes. 64 tests had passed and none had failed. A mutation had shown that a sixteenth is too loose for converged solutions, whose measured difference was known, $2\times10^{-7}$ of the relaxation. The limit became 1/1024.
8. *Third run,* 12:16 to 13:59, 212 tests, with 1/1024. After it the limit became $2^{-16}$, and the open functions of LiH at 0.28 were divided.
9. *Fourth run,* 14:18 to 15:04, 144 tests. Results of the measurement as in all runs before, in all printed digits; only the ratios to limits that had changed are others ($1.9\times10^{-5}$ to $2.2\times10^{-5}$ for the second order).
10. *Review and corrections,* from 15:10, with all these numbers known. New with a limit: the second value of $\varrho$, with the limits of the first one, which were fixed before its differences were seen; returned residual against an own count of roundings; residual against that of the solution (the sum of both roundings) and the two ratios of the roundings ($2^{-20}$). Two new checks of what an answer says of itself allow a range: the ends of the nodes, multiplied by the number of nodes for each unit, may differ from the whole numbers by $2^{-40}$; the number of sharp nodes of a term may lie between the counts for a switch at $1-10^{-10}$ and at $1+10^{-10}$ of its place. The other new checks demand equality.
11. *Recheck and second correction,* from 17:10, with all these numbers known. No new limit: the comparisons of the orbitals are made on reading too, with the limits they had. New are three demands of equality, the orbitals formed again, the summary of a start against its file and the names of the programs in the list of the tests.

**Cost.** GCC Release, 16 tests at a time, one thread each, host with other load. Times of the last full run, with the final code, in s, for $\gamma=0.28$ and 0.35. Where a system has several starts, integrals or potentials, the longest.

| Test | He | H2 | Be | LiH | Most memory, GiB |
| --- | --- | --- | --- | --- | --- |
| `start` | 31; 26 | 72; 59 | 77; 41 | 130; 82 | 0.18 |
| `choice` | 42; 26 | 101; 54 | 83; 42 | 149; 70 | 0.36 |
| `orbitals` | 36; 23 | 66; 53 | 48; 27 | 94; 67 | 1.25 |
| `share`, `steps` | 274; 211 | 410; 313 | 337; 240 | 518; 401 | 1.05 |
| `share`, `coarse` | 219; 152 | 276; 206 | 286; 195 | 382; 300 | 1.00 |
| `share`, `panels` | 320; 244 | 541; 439 | 387; 276 | 671; 531 | 1.00 |
| `share`, `sizes` | 218; 156 | 291; 206 | 299; 193 | 390; 275 | 1.09 |
| `share`, `samples` | 147; 91 | 243; 144 | 229; 118 | 403; 212 | 0.71 |
| `open`, fine | 297; 213 | 429; 309 | 450; 289 | 467 (half of the terms); 417 | **1.44** |
| `open`, coarse | 156 | – | – | – | 0.51 |
| `total` | 8; 3 | 5; 3 | 16; 10 | 30; 8 | 0.59 |

`elements` takes 290 s, `minimum` 504 and 474 s, below 0.25 GiB; the default tests at most 4.3 s, with sanitizers at most 10.4 s, in separate runs of the default tests after the second correction (5.3 s in the full run, next to others). All are within the admission of 900 s, or 15 s, and 1.5 GiB. With more load on the host LiH took up to half as long again: `panels` 865 s in the third run of the first version. The memory is not one measurement: it is the peak of the checker plus that of its largest child, as Linux reports them, which need not occur at the same time. So it is an upper value of the use, with the allocator's own part. The largest, `open` for LiH at 0.28, was 1.49 GiB in the first version; the checker forms the contraction without lists of all products now and gives the words of an answer back earlier. With the second correction, which reads the file of the solution once more, it needs 0.01 GiB more, and the tests of `share` about 0.1 GiB more.
*Admission.* These numbers hold for the tests of this part. The totals also need tests of G2, whose `panels` and `sample` have four processes each and took up to 1440 s in the run with all fixtures; they keep the limits that were accepted with part C of G2 (30 minutes, 2 GiB). `-j16` starts 16 tests as long as there are so many. It is no proof that every test had 15 neighbors: at the end of a run fewer are left. The tests that a run withholds are those above 1740 s or 2 GiB, the limits of G2, not those above the admission.

**Mutations.** 247 faults with the final code: 199 of programs, checker and list of tests, on scratch copies with GCC Release, and 48 in real records of the full run before the second correction, changed and signed again and read by `total`. Among them are those of the plan for this part, those of the reviewer in both rounds, and those of the implementer whose code still exists.

| Fault | Failed check |
| --- | --- |
| *Of the plan:* $\lVert\delta\rVert$ in place of its square; without the residual; without the projector | made-up numbers; on D the change of the residual or $\varrho/\varrho_+$ too |
| *Of the review, in the complete assembly:* without $u_{\mathcal R}$, without $\mathcal R$, with $\lVert\delta\rVert^2$; and without $\delta$, with that of one orbital, twice the curvature, an energy in place of $u_{\mathcal R}$, no mean field of the rule, one potential for all, the coarse one for the fine one, one of two parts, a run of the quadrature lost or in another place, another $I^+$, identities, samples, digest, contraction or comparison of the mean field left out | assembly on made-up evidence, all |
| *Of the review, in the evidence:* second half of the terms made from the first; fine rule under the question of the coarse one; second run of He dropped or for another $\gamma$ | terms of the sum; sizes of an axis; parts and evidence of the total |
| *Of the review, in the list of tests:* total missing; one half twice; a half without its fixture; and no coarse run, choice, start or rules of G2 not needed, no `begin`, other records, time limit, threads | `registered` |
| *Of the recheck, orbitals:* one of the tests of curvature, residual, rounding, orbitals, mean field or signs left out, made against itself, or with a wider or narrower limit; reading without these rules; question without the choice | record of the orbitals with one change; orbitals of another choice |
| *Of the recheck, list of tests:* `begin`, `rules` or `small` of G2 missing, without its fixture or with another group; groups without their programs, or not demanded | `registered` |
| *Choice:* escape without its numbers; key without starts or system; file, numbers or curvature not tested; files or summaries of starts not tested | transplanted records; another summary |
| *Probe:* one more node in either variable, other cutoff, switch, cut of amplitudes or pairs, in the density or the last sum only; weight of the next term; a term named wrongly | what the answer says of itself |
| *Answers:* any of these words not read; a time twice or negative; words after the end | changed answers |
| *Limits:* binary numbers in place of fractions; the rounded estimate; a rounded ratio | numbers next to the limits |
| *Records:* the old one kept after a failure at the start, or an old run; data not demanded, parts not tested | made-up records |
| *Numbers of the orbitals:* rounding of the energy in place of that of the residual; exchanged names; twice the curvature; returned norm wrong by $2^{-14}$ | against those of the solution |
| Estimate without $u_{\mathcal R}$, without $\delta$, with the whole $\lambda_1$, with a sum of squares; a negative part accepted | made-up numbers |
| $\delta$: Coulomb once, sign of the exchange, wrong orbital in either, opposite sign, projector on the first orbital only, norm of the first vector only | $\delta_a$ in fractions; norm |
| Limit of $\varrho_+$ ten times larger, a binary number, or not tested; quotation without $\varrho_+$ or without $U$; wrong weights or common orbitals not tested | made-up numbers |
| Representative: not even in $x$ or $y$, a sum for the mean, not orthogonal, copies left out of the norm; parity in $y$ or off-diagonal defect not tested | mirror images; space, first vector and orthonormality |
| Orbitals of the file: not averaged; disturbed by $2^{-8}$ or $2^{-18}$ on every seventh site; read from a wrong place | even; change of the orbitals; residual |
| *Potential:* weight lost, $P^x$ on both axes, last block left out, range of $z$ too short at either end, density from the wrong slice, blocks not added up, last term lost, wrong part of the terms or all of them, $y$ not folded, density of another product | every element, `small`; a refusal of `linalg`; terms |
| *Sum over $\mathbf m'$:* factor $e^{-\lvert\mathbf m-\mathbf m'\rvert^2/(4\rho_s^2)}$ missing or without $z$; one half space in $x$, $y$ or $z$; wrong parity; shifted row; odd in place of even potential; last pair at the cut lost | every element, `small`; count of the pairs |
| *To the functions:* $m$ and $-m$ not added, $m=0$ twice, amplitudes of another axis, another orbital; copies of the folded density lost | every element; contraction with an orbital |
| Folding of axes that are not even; orbitals kept over a new plan or sum | refusals |
| Small elements of sharp factors skipped | every element |
| *Only for large arrays:* factor $1+2^{-26}$ in the potential; elements far from the diagonal of $P^z$ skipped | `elements`; `small` passes |
| *`minimum`:* a sixteenth of the estimate, estimate without the residual, wrong sign of the error, wrong mean field of the complete interaction, curvature or exchange wrong in the second order, measured error in the second value | $\varrho/\varrho_+$; sign of the relaxation; change of the residual; second order |
| *Real records:* choice of Be, or of the other $\gamma$, or the curvature of Be for He; S2 for S1; a start missing; panels of another run of G2; fine answer as the coarse one; rule (b) as the coarse one; first half of the terms twice | *unresolved*, each by its own reason |
| *Real records:* open vectors, or vectors and integrals together, wrong by $2^{-36}$; energies or diagonal value wrong by $2^{-36}$; coarse run wrong by $2^{-17}$; mean field of the diagonal rule wrong by $2^{-20}$ or $2^{-6}$ on one site; residual, rounding or curvature out of range, halved, of another system or $\gamma$, the curvature wrong by $2^{-90}$ of it, the rounding by $2^{-19}$; another summary beside a start; any record missing, or a test of 1741 s | contraction; integral of G2; energies of the solver; second run; mean field against the energies; *unresolved* |

*Two changes of real records pass,* as [listed](#d-reading): the residual of He at 0.28 halved, which is less than its roundings ($\varrho_+$ changes by 1.2 %), and half the estimate of the error of the action.
*Not caught,* two, both equivalent: the two amplitudes of a pair exchanged in $z$ in the sum over $\mathbf m'$, because both signs of the difference occur; and system, $\gamma$ and start left out of the question of a start, because the name of the test, which has them, is a part of every record. The last exchange term left out of the matrix of the second order, which the first version did not see, is caught by the difference of the dense energies, 122 times its limit.
*Found by mutations and corrected in the tests:* by the implementer, the parity in $y$ of the representative was tested only on elements that also break that in $x$; the defect only where the diagonal decides; the parts of a record not at all; $P^x$ in place of $P^y$ was invisible on D alone; the last pairs at the cut were invisible for the default cut, because no pair reached it; orbitals kept over a new plan of the same size; a wrong mean field of the diagonal rule at full size only made $\varrho_+$ larger. In the corrections: the rounding of the energy in place of that of the residual; the digest of the orbitals and the samples in the assembly; the file of a start; the exact comparison beyond 180 bits; the sizes of the plan themselves.

<a id="d-review"></a>
**Review and judgement**, 2026-12-29. Pi, GPT 6.3 Astra reviewed the first version and rejected it: four major findings, eight minor ones and one nit. None is against a number of the measurement; the one number that differed is settled [above](#d-results). Pi, Claude Opus 5.6 judged them in another session. Twelve were accepted and corrected, one is deferred:

- *Major, share:* the sum and the gate were formed here against the order of the plan. They are [gone](#d-share).
- *Major, binding:* the curvature of Be put in the place of that of He passed. See [above](#d-binding).
- *Major, settings:* an answer did not say which terms and sizes it came from; a fine run passed as the coarse one, a dropped second run was not missed, half of the terms twice was not seen by `small`, and comparisons were counted by the loop that made them.
- *Major, assembly:* `total` was tested through its helpers only; three faults in its last lines passed everything.
- *Minor:* fields given twice or negative; decimal limits as binary numbers, and a tolerance taken from the number under test; an old record left after a failure at the start; statements on the one-sided effect of errors and on the minimum; what was seen before rules were made; tests of the list of tests; admission of the tests of G2.
- *Nit:* 1.49 for $1.4954\times10^{-5}$ mEh, and two inexact statements of the design.
- *Deferred:* the probe of G2 reads outside an array for a set with one site on $x$ and several functions (below). A correction makes the 104 measurements of part C of G2 void. No registered test has such a set. The owner [decided](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-d) to correct it at the next change of that file.

The same kinds of fault were then looked for in the rest. Found and corrected: the answers of G2 were not tested for the rule that had run; `minimum` and the identities counted their own loops; the numbers in the record of the orbitals were tested before they were put together.
All physical numbers of the full run with these corrections are those of the first version, in every bit: 28 solutions with their orbitals and numbers, eight choices, the eight files of orbitals, all answers of the 100 tests of `share` but for the times, and all open vectors and integrals of the 20 tests of `open`.

<a id="d-recheck"></a>
*Recheck and second correction,* the same day. Pi, GPT 6.3 Astra looked at the corrections and rejected them again, with no finding against a number: it formed the results of He at 0.35 and Be at 0.28 again from the records and confirmed that $5.86\times10^{-7}$ mEh is right [above](#d-results). Pi, Claude Opus 5.6 judged in a third session; all four findings were accepted.

- *Major:* the curvature, the residual or its rounding could be changed in the record of the orbitals, signed again, and the total took them. The comparisons with the solution were made by the test that writes the record and not when it was read. Both use one function now ([what is tested](#d-reading)), and the three faults are permanent cases of `rules`. In the search for the same fault elsewhere two more were found and corrected: the orbitals were tested for symmetry and orthonormality only, and the summary of a start had no second source.
- *Minor:* the tests `begin` and `rules` of G2 could be missing in the list of the tests, because this part has groups of the same names.
- *Minor, nit:* the sentence on the kinds of comparison [above](#d-seen), one file for each system "and strength", and the source of the short times.

The changed checker read a copy of all records of that full run, in which only the digest of the programs was replaced: all eight totals passed with the same data in every bit. The two starts and the choice of He at 0.35, all eight records of orbitals and two of the largest open functions were made again, with the same data.

<a id="d-last"></a>
*Last look,* the same day. Pi, GPT 6.3 Astra repeated its counterexamples with new mutants of its own, read all eight totals from a copy of the genuine records with the same data, and accepted the second correction with two changes of wording in the section on [reading](#d-reading), one minor and one nit. The orchestrating agent, Claude Opus 5.6, entered them.

**Failures on the way.**

- The first probe needed 1.62 GiB for LiH: an assignment of `{}` does not free the memory of a vector.
- The checker with the open vectors of LiH as single words brought its test to 1.55 GiB; each column is one line of text now.
- The probe of G2 reads outside an array if $x$ has one site and there are several functions: the neighbor for the wrong weights does not exist. Seen as a refusal ("Result is not finite") in a first version of `minimum-2`, whose set has two sites on $x$ now; the reviewer saw the assertion of the build with sanitizers. The probe was not changed.
- Tests of LiH at 0.28 took longer than the admission of 900 s in full runs, `sizes` with the samples up to 1001 s and `open` up to 960 s. They were divided, see above.
- Two orbitals on D: the dense program with complete integrals oscillated between two densities, see above.
- *In the corrections:* `rules` took 31 s with sanitizers, above the admission of 15 s for a default test, because each made-up record formed the digest of all programs; it uses one small file now, and the refusals moved there from `small-g`. A first attempt at the final run was stopped by the judge after two minutes, 28 tests passed and none failed, to add the comparison of the mean field to `orbitals`.
- *In the second correction:* mutations showed that three of the new cases were too coarse. Orbitals with the other sign are also refused by the change of the orbitals; a negative residual by its distance from that of the solution; another choice by its curvature. Orbitals of a solution that is nearly the same, a residual as small as its rounding and a choice that differs in its energy only were added.

**Runs**, private image, low priority, one run of CTest in a build.

| Build | Tests | Time, s |
| --- | --- | --- |
| *First version:* GCC Release, binary128, `long`, with all fixtures: 28 starts and 8 choices of part B, 34 tests of part C of G2, line data | 212 of 212 | 6184 |
| the same, its last code, on the records of that run | 144 of 144 | 2710 |
| *Corrected version:* GCC Release, binary128, `long`, on the records of G2 of the first run, whose programs, checker and inputs have not changed | 181 of 181, 180 of this part and the boundaries | 2843 |
| *Second correction, default tests:* GCC Debug with sanitizers, all types | 7 of 7, 5 of this part, at most 10.4 s | 14 |
| the same, GCC Debug; Clang Release; GCC Release | 7 of 7 each, 5 of this part, at most 3.8, 3.4 and 4.3 s | 18; 18; 6 |
| *Final code:* GCC Release, binary128, `long`, on the same records of G2, by the orchestrating agent | 181 of 181, 180 of this part and the boundaries | 2818 |

About 48600 comparisons with a numerical limit were made and counted in the last full run. The tests of part B itself were not run again: their code has not changed, and this part no longer reads their files. After the run of the corrected version one declaration in the probe got its type written out (`Index` for `auto`); object file and program are the same in every byte, and the totals were repeated on the records with the program built from the final source.
The full run was repeated by the orchestrating agent with the final code, after the second correction. All 179 records of this part agree with those of the run before in every bit, but for the times that the answers contain.

*Not covered:* nuclei off the sites; other banks; the change of $\Delta E_{\rm d}$ and $\varrho_+$ with a finer sum; $\mathcal H$ of the complete interaction for full systems; elements of $\delta$ against another program at full size, but for the second run of He; settings of the pieces `sizes` and `samples`; kernels of OpenBLAS other than that of the host for the measurements (the default tests also pass with those of Nehalem, Sandybridge and Haswell, after the second correction too).

<a id="part-e-record"></a>
## Part E record

2026-12-29, AI assistance: Pi, Claude Opus 5.6 (implementation, two sessions). [Reviewed](#e-review) by another AI agent; no human has read it, and the CI has not run it. Test code only ([design](../design/gausslet-rhf.md#implementation-e)). No size, limit, rule or reference of the plan and no header of the library was changed.

<a id="e-shares"></a>
**All twelve shares of the candidate at $\gamma=0.28$ are within their limits.** In mEh:

| Share; limit | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| **Basis and box; 0.4** | **0.0470** | **0.0195** | **0.2541** | **0.1157** |
| **Diagonal rule; 0.4** | **$1.86\times10^{-5}$** | **$8.39\times10^{-6}$** | **$4.46\times10^{-5}$** | **$3.82\times10^{-5}$** |
| **Rest; 0.2** | **$5.2\times10^{-4}$** | **$3.2\times10^{-4}$** | **0.0041** | **0.0041** |
| *At 0.35:* basis and box | 0.1872 | 0.0743 | **1.0535, failed** | **0.4953, failed** |
| *At 0.35:* diagonal rule | $1.62\times10^{-4}$ | $7.37\times10^{-5}$ | $3.31\times10^{-4}$ | $2.93\times10^{-4}$ |

The plan [expected](#rest) the two failures at 0.35; they concern no candidate. None is unresolved. The rows at 0.28, each with the allowances that belong to it:

| Row | He | H2 | Be | LiH | Kind |
| --- | --- | --- | --- | --- | --- |
| $\lvert\Delta E_{\rm b}\rvert$; all four errors are positive | 0.04254 | 0.01731 | 0.23969 | 0.10869 | measured, a proxy |
| $U$ | $4.8\times10^{-7}$ | $2.2\times10^{-7}$ | $1.5\times10^{-5}$ | $7.5\times10^{-6}$ | estimate |
| $\varrho_+$ | $1.1\times10^{-8}$ | $6.8\times10^{-9}$ | $5.9\times10^{-7}$ | $1.9\times10^{-7}$ | estimate |
| $u_{\rm ref}$ | $1.5\times10^{-8}$ | $2.2\times10^{-9}$ | $1.2\times10^{-4}$ | $4.3\times10^{-6}$ | estimate |
| $u(E_{\rm d}')$ | $8.2\times10^{-5}$ | $4.4\times10^{-5}$ | $7.3\times10^{-4}$ | $6.6\times10^{-4}$ | estimate |
| finer sum, $\lvert E_{\rm d}'-E_{\rm d}\rvert$ and both $u$ | $1.7\times10^{-4}$ | $8.8\times10^{-5}$ | 0.0016 | 0.0014 | change, estimates |
| $\sigma_B$ | $2.1\times10^{-4}$ | $1.1\times10^{-4}$ | 0.0053 | 0.0031 | change, estimates |
| $\sigma_\ell$ | 0.0040 | 0.0019 | 0.0066 | 0.0019 | change, estimates |
| $\lvert\Delta E_{\rm d}(C_{\rm d})\rvert$ | $1.81\times10^{-5}$ | $8.17\times10^{-6}$ | $2.90\times10^{-5}$ | $3.05\times10^{-5}$ | measured, for Be an upper magnitude only with $U+\varrho_+$ |
| *Rest:* tolerance | $6.8\times10^{-5}$ | $4.3\times10^{-5}$ | $5.3\times10^{-4}$ | $5.4\times10^{-4}$ | change, estimates |
| range | $6.8\times10^{-5}$ | $4.3\times10^{-5}$ | $5.2\times10^{-4}$ | $5.4\times10^{-4}$ | the same |
| largest node | $7.7\times10^{-5}$ | $4.4\times10^{-5}$ | $7.0\times10^{-4}$ | $5.9\times10^{-4}$ | the same |
| halo, window, transfer and joint row, each | $6.7\times10^{-5}$ | $4.3\times10^{-5}$ | $5.2\times10^{-4}$ | $5.4\times10^{-4}$ | the same; nearly all is $c$ of both ends |
| metric: normalization; kinetic form | $3.2\times10^{-8}$; $5.0\times10^{-8}$ | $2.7\times10^{-8}$; $2.6\times10^{-8}$ | $2.1\times10^{-7}$; $3.1\times10^{-7}$ | $1.6\times10^{-7}$; $2.3\times10^{-7}$ | estimate |
| $c(E_{\rm d})$ | $3.4\times10^{-5}$ | $2.1\times10^{-5}$ | $2.6\times10^{-4}$ | $2.7\times10^{-4}$ | estimate |
| change to $C_{\rm d}$ | $6\times10^{-12}$ | $1\times10^{-11}$ | $4\times10^{-11}$ | $1\times10^{-11}$ | change |

*Changes of the energy alone*, signed, without allowances, $\gamma=0.28$, in mEh:

| Refinement | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| finer sum, all three | $-8.8\times10^{-6}$ | $-1.1\times10^{-6}$ | $-1.75\times10^{-4}$ | $-5.1\times10^{-5}$ |
| $B=20$; $\ell=3$, both with the finer sum | $-3\times10^{-8}$; $-0.0038$ | $-1.6\times10^{-6}$; $-0.0018$ | $-0.0036$; $-0.0050$ | $-0.0015$; $+0.0005$ |
| halo; window | $-3\times10^{-11}$; $-2\times10^{-11}$ | $4\times10^{-12}$; $-4\times10^{-13}$ | $9\times10^{-11}$; $9\times10^{-11}$ | $-1\times10^{-10}$; $-2\times10^{-11}$ |
| finer preparation, a net change | $-2.2\times10^{-10}$ | $2\times10^{-13}$ | $-6.8\times10^{-10}$ | $-6.6\times10^{-10}$ |
| transfer | 0 | 0 | 0 | 0 |

**Smoothness**, reported, from $\gamma=0.35$ to 0.28:

| In mEh | He | H2 | Be | LiH |
| --- | --- | --- | --- | --- |
| $E_{\rm d}-E_{\rm ref}$ | 0.1654 to 0.0426 | 0.0640 to 0.0173 | 0.9626 to 0.2399 | 0.4323 to 0.1088 |
| Ratio of these errors | 3.89 | 3.69 | 4.01 | 3.97 |
| $E_{\rm d}$ less the Gaussian energy, at 0.28 | 0.0425 | 0.0126 | 0.2389 | 0.1012 |
| Kinetic energy less that of the reference, at 0.28 | $-0.135$ | $-0.042$ | $-0.638$ | $-0.318$ |

**Conditions**, all fulfilled: $\Delta E_{\rm b}\ge-u_{\rm b}$; $E_{\rm d}(20)\le E_{\rm d}(10)$ within the uncertainties; the changes by halo, window, transfer and finer preparation below $u$ of both ends; the error with the weights of the farther site above the gate (122 mEh and more). In every array the finer preparation has a smaller accepted step than production and neither a shorter halo nor a shorter scaled window. The algorithm of the pair factors is the same, but which nodes rule V covers can differ: on the long axis of H2 and LiH the term with exponent 0.1939 has no node by rule V in production and 308 (H2) and 304 (LiH) in the finer preparation, and at the term before it both get a window for the comparison only. S1 is chosen for all 60 energies, the points at both $\gamma$ included.

<a id="e-screen"></a>
**Screen** of [GRH-AS-001](../derivations/gausslet/gausslet-rhf.md#grh-as-001), 400 random rows of $\mathcal V$ at 0.28 for each system: none of the 20.3 (He), 28.7 (H2), 31.8 (Be) and 51.1 (LiH) million elements is negative; the smallest is 0.029 hartree. The other rows were not looked at.

<a id="e-readings"></a>
**Readings where the plan is silent**, fixed before the first run at full size:

- Energies other than that of the point have the starts S1 and S2, at most 40 updates and $\lambda_1$ of the point at the same $\gamma$.
- The change from the solution to $C_{\rm d}$, which the plan puts into the rest without a row, is a line of its own.
- With four more sites a pair factor can need rule V at the added nodes only, and then has a window where the point has none. This was seen on the small set.
- The finer preparation has 60 processes, not some 40.
- `table` passes only if all twelve shares at 0.28 pass; at 0.35 a failed share is reported, a missing number makes it fail.

<a id="e-seen"></a>
**What was seen before.** The prototype had given all errors, so the [outcome was expected](#known-numbers). The row of the diagonal rule is not blind: its [sums](#d-share) were seen in part D. All energies of the point and the references stood in the records of B and C, so their differences could have been formed; that was not done before the test of the table. The table was formed from the real records **once**, by its test, at 21:36 JST on 2026-12-29, after the last change of code and after the mutations; no code of it was changed afterwards. State before it: SHA-256 `5a8101a9...726e` of `share_gausslet.py`, computing side `17790fed...671f` of the energies and `40fda061...c410` of part D.

<a id="e-taken"></a>
**Runs and records.**

- *Run 1*, 19:38, was stopped by the implementer after 25 minutes because a test in the file of the energies had to be changed. *Run 2*, 20:07 to 21:28, made the rest: 523 of 527 tests passed, with the starts of B, the finer preparation, D again and C again. Of part D the `begin`, the 28 starts and the eight choices are those of run 1, with the same probes; the pieces and totals are of run 2. The four others, the screen, failed at their start by a name used twice in the checker; they were corrected and run alone.
- *Taken over.* Until then a record was bound to the texts of the checkers too. By the [owner's rule](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-qa) it is now bound to what computes: probes, their data, and the question with all settings. The results of run 2 were not computed again. The digest of run 2 was formed again from the present probes, the data and the checkers of that run, and agreed. Every record was unchanged and was written with the new digest, content and question as they were. Then the final checkers read all 252 records of the energies and 178 of part D, each for the question that they ask now, with all their tests; all eight totals of part D were formed again and agree in every bit. The checkers differ from those of run 2 in the binding of the records, the screen and the removed lists of tests only.
- *Longest tests* among 15 others: finer preparation 576 s and 0.60 GiB (LiH), a start 212 s, the joint energy of LiH 1.14 GiB; `table` 74 s. All within the admission.
- *Final code*, GCC Release: the default tests of this part and of D and the tests of the kernels, 14 of 14 with the fixtures, at most 8.7 s, with the kernel of the host, Haswell and Nehalem; those of B in binary32 and 64, 73 of 73; the four tests of the screen, the four of the metric and the table.
- *An earlier state* passed the small tests in the other builds (Clang 82, Debug 66, sanitizers 146). There `share-small`, since changed, took 14.9 s with Clang, close to the 15 s of a default test. The builds were not repeated with the final code.

**Tests.** `gausslet-rhf-share-`, 229 in all: `rules` (rows, sums, limits from both sides, the whole table on made-up evidence), `conditions` and `small` (the way from the starts over three pieces to the joint energy on 45 functions) by default, `small` as `long` in Debug builds; 104 `start`, 52 `choice`, 60 `piece`, four `screen`, `begin`, four `metric` and `table`, `long`, in Release with binary128 only.

**Mutations.** The 22 that were made with the final code change a row, a sum, a limit or the source of a number: a sign, a term, an end without its uncertainty, a refinement against the wrong energy, the other $\gamma$, the Gaussian energy as reference, a missing number taken from elsewhere, *unresolved* or *failed* as passed. `rules` catches all. Before the owner's rule on their number the first session had made 46 for the conditions, records and pieces and 12 for the metric, all caught in the end, 9 and 3 of them only after the tests were corrected, and 23 exchanges of real records, of which one was not seen: the answers of a choice for Be under the question of He. The question of a choice names its system and the digests of its starts, so this takes a forged record.

*Not covered:* the finer sum against $1/r$ and the change of $\Delta E_{\rm d}$ with the sum; the steps of the integrals alone, since the joint row is a net change; another kernel of OpenBLAS or another host for the measurements; other banks and geometries.

<a id="e-review"></a>
**Review**, 2026-12-29: Pi, GPT 6.3 Astra, read-only, on the final code: ACCEPT WITH MINOR CHANGES, no blocker or major, 4 minor findings and 1 nit, all on the wording of this record. With programs of its own it formed all 152 rows and sums again from the records; every outcome is the same, and the only differences, at most $2.9\times10^{-53}$ hartree, come from exact rational instead of 180-bit metric terms. It also confirmed the taking over of the 430 records and that the table was formed once. Claude Opus 5.6 entered the corrections; no code changed, and there was no second review.

<a id="exit-criteria"></a>
## Exit criteria of G3

State of 2026-12-30, by the numbers of the [ROADMAP](../../ROADMAP.md#exit-criteria). G3 is **closed**; the owner accepted it on 2026-12-30.

| Criterion | State | Evidence or gap |
| --- | --- | --- |
| 1. References | met | [Sources](../notes/gausslet/g3-gausslet-rhf-notes.md#sources-read), [published energies](../notes/gausslet/g3-gausslet-rhf-notes.md#published-sources), [second reading](#c-reading) |
| 2. Derivations and formulation | met | [Derivations](../derivations/gausslet/gausslet-rhf.md), [formulation](../formulation/gausslet/gausslet-rhf.md), [symbolic program](../../tools/symbolic/verify_gausslet_rhf.py) |
| 3. Design | met | [Design](../design/gausslet-rhf.md) |
| 4. Every scalar type | met | Records of [A](#part-a-record) and [B](#part-b-record). Full systems in binary64 only ([decision 5](../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)) |
| 5. Verification evidence | met | A to E [reviewed](#e-review) |
| 6. Regressions | own cases do not apply; the rest met | Registered checks take their place ([decision 8](../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)); those of the earlier milestones passed in the CI |
| 7. Provenance | met | [Derivation map](../provenance/derivation-map.md) |
| 8. Manual | does not apply | No executable (the same decision) |
| *Also:* CI | met | Commit `e66b70b`: `checks`, `full-release` and `full` (1455 of 1455); `long` 185 of 185 and `long-mpfr` 43 of 43, started by hand |
| *Also:* closure | met | [Local long tests](#closure), exit review, acceptance by the owner |

<a id="closure"></a>
**Closure.** *Local long tests*, 2026-12-29 and 30, commit `e66b70b`, GCC Release with `-O2`, 16 processes: the 910 long tests of the gausslet line that the CI does not register, with their fixtures 1004, all passed in 3 h 21 min. Everything of parts B to E was computed again, with records of its own. The results above were made with `-O3`; all 20 shares agree with them in every printed digit.
*Exit review*, 2026-12-29, Pi, GPT 6.3 Astra, read-only: ready to close with changes, four minor findings, all on texts, entered by Claude Code (Claude Opus 5.6).

<a id="open-items"></a>
### Open items of G3

- *Decisions after G3:* whether the candidate of the [promotion table](gausslet-integrals.md#promotion) becomes a default, for which systems and accuracy, and whether Be needs a smaller core. Nothing is promoted here.
- *Assumed or estimated:* what is [not covered](#part-e-record) above; that $\frac12\lambda_1$ is not above the smallest curvature with the complete interaction; the global minimum; [GRH-AS-001](../derivations/gausslet/gausslet-rhf.md#grh-as-001) for full systems; the rounding of the residual at full size.
- *Outside G3:* nuclei off the sites, molecules off the axes, more than two nuclei or two occupied orbitals.
- *Later changes of code:* the probe of G2 for sets with one site on $x$ ([decision 5 on part D](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-d)); the energy threshold of `scf` ([decision 9](../notes/gausslet/g3-gausslet-rhf-notes.md#decisions-c)); the records of part C of G2 are still bound to their checker, and its default tests remove them, which happened on 2026-12-29 and was repaired from a copy.
- *For G4:* the [list in the design](../design/gausslet-rhf.md#for-g4).
