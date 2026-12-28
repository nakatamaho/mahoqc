# Verification of G3: closed-shell Hartree–Fock in the product basis

Plan of 2026-12-28, accepted by the owner the same day ([owner decisions](../notes/gausslet/g3-gausslet-rhf-notes.md#owner-decisions)). Part A is implemented, tested, reviewed and corrected ([record](#part-a-record)); nothing of B to E is implemented. Numbers marked *prototype* come from [private programs](../notes/gausslet/g3-gausslet-rhf-notes.md#prototype) and are planning data.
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
**Which solution**, for every energy of the four systems that enters a row. Starts: *S1*, the s functions; *S2* and *S4*, the same functions times $1+\mathbf a\cdot\mathbf r+(\mathbf b\cdot\mathbf r)^2$ with fixed random $\mathbf a$, $\mathbf b$ for each function and start, which break every symmetry. For Be and LiH at the point also *S3*, a 1s and a 2p function, disturbed in the same way.
S1, S2 and, where it applies, S3 are always run. Two solutions *agree* if their energies differ by at most $c(E_1)+c(E_2)$ ([below](#rows)) and their projectors by at most $4(\|\mathcal R_1\|+\|\mathcal R_2\|)/\lambda$. The stages are applied in this order, and nothing is chosen before the last one. What is missing or inconclusive at any stage makes the energy *unresolved*.

1. *Complete.* Every solution used is `converged` and has all fields; the rounding of its residual is at most $\frac12\tau_{\mathcal R}$ (*engineering*; *prototype* at most $0.13\tau_{\mathcal R}$). This holds for S4 and an escape too.
2. *Anchor.* The lowest computed energy; of equal ones the first in the order S1, S2, S3, escape.
3. *Curvature.* $\lambda_1$ of the anchor must be positive; only then $\lambda$, $c$ and *agree* have a meaning. If it is negative, there is **one** escape: a new solution, started from the anchor displaced along the vector, joins the others, and the stages begin again. A second negative value: *unresolved*.
4. *Conflict.* If another solution has the energy of the anchor within $c$ of both, but another projector: *unresolved*.
5. *Choice.* S1, if S1 and S2 agree with the anchor and with each other. Otherwise the anchor, if S4 agrees with it. Otherwise *unresolved*. An S3 above the anchor by more than the sum of their energy allowances is recorded and has no further effect.
6. *Last tests.* The chosen solution must be even in $x$ and $y$ within the limit for projectors, because the programs of G2 need this. If it is not the anchor, its own $\lambda_1$ must be positive too and is the one that the rows use.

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

A finite basis with exact integrals is variational, so $E_{\rm G}\ge E_{\rm ref}-u_{\rm ref}-10^{-8}$ hartree is required, and $E_{\rm G}-E_{\rm ref}\le0.02$ mEh too; $10^{-8}$ and 0.02 are *engineering* allowances. This is a check without the assumed symmetry of the orbitals; it does not prove $u_{\rm ref}$. $E_{\rm d}-E_{\rm G}$ is reported and decides no share.

<a id="rows"></a>
## Rows of the promotion table

For the candidate (W652, one stage, unit width, $\gamma_0=0.28$, $f_{\rm c}=1$, $\ell=B=10$, `both`), binary64, $\tau_{\mathcal R}=10^{-6}$ hartree, separately for He, H2, Be and LiH. Each start of each energy has its own process; a further test [chooses](#selection) the solution. Two estimates belong to each energy $E$, and $u=u_E+c$:

- $c(E)$: the field `rounding`, plus $2(\|\mathcal R\|+u_{\mathcal R})^2/\lambda$ with the rounding $u_{\mathcal R}$ of the residual and $\lambda=\frac12\lambda_1$ from the point at the same $\gamma$. Without a positive $\lambda_1$ there is no $c$ and no row;
- $u_E(E)$: the estimate [`GRH-EQ-107`](../derivations/gausslet/gausslet-rhf.md#grh-eq-107) of the arrays.

The shares divide the error as in the [table of the formulation](../formulation/gausslet/gausslet-rhf.md#shares), and the [attribution](gausslet-integrals.md#attribution) of G1 holds but for one [joint row](#steps), approved by the owner. Every difference of two energies carries $c$ of **both** ends. The same $c(E_{\rm d})$ in many rows is a reserve, in all below 0.01 mEh (*prototype*). Shares are never added to each other or compared with a total.

**Basis and box**, at most 0.4 mEh: [`GRH-EQ-011`](../formulation/gausslet/gausslet-rhf.md#grh-eq-011) with the finer sum ($10^{-12}$, 150 bohr, $1.6\times10^5$). $\sigma_B=|E_{\rm d}'(B=20)-E_{\rm d}'|+u+u$ of both, $\sigma_\ell$ in the same way with $\ell=3$, all with the finer sum too: reserves, because $\Delta E_{\rm b}$ contains margin and spacing already. The three rows of the sum below stay.

**Diagonal rule**, at most 0.4 mEh: $|\Delta E_{\rm d}(C_{\rm d})|+U+\varrho_+$. $\Delta E_{\rm d}$ and $U$ by the program, the rules, the sizes, the [uncertainty](gausslet-product.md#uncertainty) and the records of part C of G2, for the self-consistent orbitals, Coulomb and exchange apart, both sides with the same kernel. Verdicts *value*, *upper magnitude* and *unresolved* as there, with $U+\varrho_+$ in place of $U$. The orbitals are made even in $x$ and $y$ bit by bit, and orthonormalized. This one representative is $C_{\rm d}$ on both sides, in the relaxation and in the metric. $\hat F_{\rm d}(C_{\rm d})$ is evaluated again with the same computed arrays as $E_{\rm d}$; the absolute change must not exceed $c(E_{\rm d})$ and belongs to the rest; its residual is computed again, with the same demand on the rounding, and must be at most $2\tau_{\mathcal R}$.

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

- **A, determinant.** `determinant.hpp`, `errors.hpp`; the symbolic program is registered. *Accept:* $F_Cx$, energies, derivative, fields, rounding, H control with the public operators, refusals of these functions, in all four types. *Tests:* small sets, default in binary32 and 64, wide types `long`; H control 2 minutes, `long`.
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
