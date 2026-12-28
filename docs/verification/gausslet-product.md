# Verification of G2: product basis and Hamiltonian

Plan of 2026-12-26, accepted by the owner the same day ([owner decisions](../notes/gausslet/g2-product-basis-notes.md#owner-decisions)). Parts A and B are implemented and verified, see the records of [A](#part-a-record) and [B](#part-b-record). Part C is implemented and measured under five [owner decisions](#c-plan) of 2026-12-27, reviewed and [corrected](#c-review) the same day, see its [record](#part-c-record). Part D is implemented, measured, reviewed, looked at a second time and corrected after each; a last check of the same day [accepted](#d-second) the corrections, see its [plan](#d-plan) and [record](#part-d-record). The state of G2 as a whole is in the [exit criteria](#exit-criteria), with the [CI](#ci) and what is [carried to G3](#handoff-g3). In the plan all numbers marked *prototype* or *pilot* come from private programs
([prototype](../notes/gausslet/g2-product-basis-notes.md#prototype), [pilot](../notes/gausslet/g2-product-basis-notes.md#pilot)) and are planning data.
[Formulation](../formulation/gausslet/product-basis.md), [derivations](../derivations/gausslet/product-basis.md),
[design](../design/gausslet-product.md). The one-dimensional factors are covered by the [G1 record](gausslet-integrals.md).

<a id="correctness-questions"></a>
## Correctness questions

**Source fidelity.** The only source statements used are the diagonal rule, read for [G1](gausslet-integrals.md#second-reading), and the self-interaction term of [White (2026)](../references/bibliography.md#white-2026), Eq. (6). A second AI reader (Claude Opus 5.6, 2026-12-26) compared p. 234101-3 with the documents: Eq. (6) agrees with the [self-interaction term](../design/gausslet-product.md#export) after normal ordering, Eq. (5) with [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006), and Eq. (4) keeps the one-body matrices complete.
In the exit review of 2026-12-27 a reader of another model (Pi, GPT 6.3 Astra) checked in text extracts of the published papers: White (2017), p. 244102-8, Eqs. (20) and (23) to (25) with the text after them; White (2026), Eqs. (4) to (6), the motivation on p. 234101-2, and the comparison for He on pp. 234101-6 to 7. This covers the places that the [notes](../notes/gausslet/g2-product-basis-notes.md#sources-read) cite and nothing else of the papers. It is no human sign-off.

**Mathematics.** The [symbolic program](../../tools/symbolic/verify_product_gausslet.py) checks the exact steps. Its header lists them and names what it does not prove. It is registered with CTest since part A.

**Implementation.** By the independent oracles, invariances and mutations below.

## Independent oracles

| Quantity | Production | Oracle |
| --- | --- | --- |
| $I$, $T$, $P$, $w$ | G1 | the [checker of G1](gausslet-integrals.md), by panels in $x$ |
| Elements of $h$ and $\mathcal V$ | products of `Real` factors | high-precision products of the panel integrals, with an own index loop, for $\mathcal V$ also with [panels in binary64](#b-plan); once with the stored sum, once with Gauss–Legendre panels in $\tau$ for [`CGS-EQ-101`](../derivations/gausslet/mapped-integrals.md#cgs-eq-101), which is $1/r$ without equal steps |
| Action | [`GPB-EQ-005`](../formulation/gausslet/product-basis.md#gpb-eq-005) by `linalg` | the **same stored factors**, multiplied element by element with an own index loop in higher precision |
| One nucleus | lowest root of $h$ | $-Z^2/2$ |
| Two nuclei | the same | [`GPB-EQ-112`](../derivations/gausslet/product-basis.md#gpb-eq-112), at the charges needed, with its own [uncertainty](#one-electron) |
| Complete two-electron integrals | none, not part of the library | [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010) with two own quadratures; it is itself checked by panels on small sets |
| Nuclear repulsion | `system` | closed form in rational arithmetic |

*Common inputs.* Oracles share with production the amplitudes of the line, the definition of the map and the request. The references $-Z^2/2$ and [`GPB-EQ-112`](../derivations/gausslet/product-basis.md#gpb-eq-112) share nothing with production.
[`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010) shares more: the evaluation of the map of G1, the stored sum, `linalg`, and in its first quadrature also the idea of G1 (equal steps in $u$, and steps in the scaled distance for sharp Gaussians). It uses neither $P$, $I$ nor $w$. It is an oracle for the diagonal rule at the same kernel, not for the kernel or the map.
The second quadrature and the small sets below cover the shared idea, the map and the contraction.

<a id="quotients"></a>
The solver of the tests is a small subspace iteration with [`GPB-EQ-008`](../formulation/gausslet/product-basis.md#gpb-eq-008) as preconditioner. It stops at a residual norm $\|\hat Hc-Ec\|\le10^{-7}(\sum_AZ_A)^2$ hartree. Every energy $E$ is a **quotient** $c\cdot\hat Hc/c\cdot c$ of a computed vector, with the inner products in binary128 (part A: in exact [integer arithmetic](#a-method) by the checker).
Its uncertainty is $u_E=\beta(c)$ of [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114) for the normalized vector, plus the rounding of the action by [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111). Two kinds of limits follow:

- *Single energies.* [`GPB-EQ-105`](../derivations/gausslet/product-basis.md#gpb-eq-105) holds for every vector, and the lowest root is not above $E$. These limits need no convergence.
- *Changes and ratios of energies.* Those of quotients do not bound those of the lowest roots. Each energy in such a row is therefore computed again from another start vector and to a residual a hundred times smaller. The change is added to $u_E$ as an **estimate** of the convergence. A small residual does not prove which root was found.

<a id="known-numbers"></a>
## What was known when the limits were set

- The [promotion table](gausslet-integrals.md#promotion) was frozen on 2026-12-24, before all prototypes of G2, but after the probes of G1. Its limits are not changed here.
- The new limits of this plan were set **after** the prototype results below. They are therefore no blind predictions. Where possible they follow from a bound or from the number format and not from the observed value.
- Not known: every number for the oracles by panels, all types except binary64, all sets below $17^3$ functions, geometries off an axis, the G2 rows for the banks W432 and W872.

| Prototype, W652, binary64 | $N$ | Energy error in mEh |
| --- | --- | --- |
| $Z=1$, $\gamma=0.35$; 0.28 | 15625; 35937 | 0.0308; 0.0079 |
| $Z=2$, $\gamma=0.35$; 0.28 | 24389; 50653 | 0.1329; 0.0332 |
| $Z=4$, $\gamma=0.35$; 0.28; 0.25 | 35937; 79507; 117649 | 0.5549; 0.1370; 0.0678 |
| $Z=4$, $\gamma=0.28$, $B=20$ | 117649 | 0.1370, change below $10^{-4}$ |
| $Z=4$, $\gamma=0.28$, $\ell=3$ | 103823 | 0.1284, change $-0.0086$ |
| $Z=1,1$, $R=2$, $\gamma=0.35$; 0.28 | 32500; 72963 | 0.0378; 0.0097 |
| the same at 0.28, $B=20$; $\ell=3$ | 120159; 97199 | 0.0097; 0.0081 |
| $Z=1,1$, $R=1.4$, $\gamma=0.28$ | 71874 | 0.0131 |
| $Z=3,1$, $R=3.015$, $\gamma=0.35$; 0.28 | 54777; 127756 | 0.2729; 0.0679 |

## Tests

**Elements.** Asymmetric small sets with $(n_x,n_y,n_z)=(3,4,5)$ and two unequal nuclei off all axes, so that no two axes, sites or charges can be exchanged unnoticed. All elements of $h$ and $\mathcal V$ against the oracle with the stored sum; a sample of 20 elements against $1/r$. The sums and sets for $\mathcal V$ are in the [sample of part B](#b-plan).

| Compared | Tolerance | Reason |
| --- | --- | --- |
| Element of $h$, stored sum | [`GPB-EQ-101`](../derivations/gausslet/product-basis.md#gpb-eq-101) summed over the terms and nuclei, plus $e^\nu_T$ of each kinetic term present, the rounding of the dense builder and twice the uncertainty of the oracle | the production estimate itself. The oracle uses identities for the spectators, as [`GPB-EQ-004`](../formulation/gausslet/product-basis.md#gpb-eq-004); the overlaps are tested apart. The tolerance must also be below $2^{-30}$ of the largest element in binary64, so that a useless estimate fails |
| Element of $\mathcal V$, stored sum | [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) for two unit charges with absolute elements, plus rounding and oracle as before | the oracle divides by its own weights, so their errors count |
| Rounding of the dense builder | $\nu\epsilon/(1-\nu\epsilon)$ times the sum of absolute terms, formed in the test, with $\nu=KN_{\rm nuc}+8$ for $h$ and $K+8$ for $\mathcal V$ | products and additions of one element |
| Element, $1/r$ | in addition [`GPB-EQ-104`](../derivations/gausslet/product-basis.md#gpb-eq-104) or [`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108), with suprema and absolute integrals bounded cell by cell | proved for the ideal sum, to first order for the stored one ($\varepsilon_{\rm r}$); for elements $\mathbf i\ne\mathbf j$ from the forms of $\chi_{\mathbf i}\pm\chi_{\mathbf j}$ |
| Action, same factors | [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111) with the counts of the [design](../design/gausslet-product.md#rounding), plus the rounding of the higher precision | roundings of one action; errors of the factors are not in this comparison, the elements test them |
| Symmetry $u\cdot hv=v\cdot hu$ | the same bound for both actions, contracted with $\lvert u\rvert$ and $\lvert v\rvert$ | inner products in higher precision |
| $(T+\tau_0)$ applied to the result of the shifted inverse | $10^3\epsilon(n_x+n_y+n_z)(1+t_{\max}/\tau_0)\lVert c\rVert$, with $t_{\max}$ the largest eigenvalue of $T$ | engineering limit for an eigensolver and a solution, not a bound |

**Invariances.** They hold up to the sum of the estimates of both runs, and exactly in the integers:

- permutation of the axes of the geometry, with different site ranges on the axes, and the permuted index;
- reflection of one axis: reversed sites;
- translation of a molecule with dyadic coordinates, by a small dyadic vector and by 1024 bohr, so that no difference of coordinates is rounded;
- the sum of the attractions of two single nuclei equals that of both on the same map;
- grouping: a linear molecule along each of the three axes, and one off the axes with $N_{\rm g}=2$, give the same operator as the ungrouped sum;
- order of the nuclei in the input, **if** the core sizes are pairwise distinct or the maps come out equal. Site labels may change with the nucleus that was aligned.

The order is no invariance in general: of two equal cores at a distance of $c/8$ in a projection, the first one makes the center. A separate test fixes this behavior: both orders give a valid, reproducible plan with the center at the first nucleus.

**Centers.** Projections that coincide, that are just inside and just outside of $\frac14c_B$, chains of three nuclei, equal cores. The merged map must be accepted by G1, and the attraction must use the true positions: with $c_B/8$ between the projections, an operator formed with the merged position must fail.

**Three centers.** Three nuclei with the charges 3, 2 and 1 whose projections on one axis are far apart and not merged, with `first`; the second and the third lie off the sites, and the test asserts that. Elements of $h$ against the panels, repulsion in closed form, action, and in part D the rebuild from the export. No energy limit.

**Charge and limits of the interaction.** A constant potential in place of $1/r$, that is one term with $\zeta\to0$, gives $\mathcal V_{\mathbf i\mathbf k}\to1$ and keeps the charge. $\mathcal V$ is positive semidefinite on small sets. The accepted plan also had a report, without a limit, on the approach to the inverse distance; it was [left out](#b-left-out).

**Weights.** Injected tables, one weight changed at a time. *Accepted:* ratio exactly $\frac12$ and the next number above, with a small error; error exactly $2^{-10}w$. *Refused, with the right site:* the next number below $\frac12$, zero, a negative weight of regular magnitude, the next error above $2^{-10}w$; also regular ratios with weights so small on two axes that their product leaves the normal range. After a refusal the one-body operator stays usable, and the export carries the reason and neither $P$ nor its norms.

**Size of the estimates.** For the four pilot systems in binary64 the fields `attraction` and `interaction`, the latter for the density of the lowest orbitals, must each be at most $10^{-6}$ hartree, a tenth of the share of the integrals. The [bounds pilot](../notes/gausslet/g2-product-basis-notes.md#bounds-pilot) gave at most $1.7\times10^{-7}$ with rounded inputs for the norms.

**Dense limit, workspace, refusals.** Each refusal of the design has a test.

<a id="one-electron"></a>
**One-electron energies.** Complete matrices $h$, W652 with one stage and unit width, $\ell=B=10$, $f_{\rm c}=1$ (so $c_A=\gamma_0/Z_A$), `both` for two nuclei, binary64 with the full goal of G1, sum with $\varepsilon=10^{-10}$, $R_{\max}=75$, $\tau_{\max}=4\times10^4$ (95 terms). $E$ and $u_E$ are the [quotient and its uncertainty](#quotients).

| Case | Accept |
| --- | --- |
| $Z=1,2,4$ at $\gamma=0.35$ and 0.28 | $E\ge$ the right side of [`GPB-EQ-105`](../derivations/gausslet/product-basis.md#gpb-eq-105) with $u_E$ for $\beta(c)$. The kernel contributes $Z^2(\varepsilon_++\varepsilon_+^2/2)$ to it, about $1.6\times10^{-9}$ hartree at $Z=4$; the rest is $u_E+\delta_{\mathcal S}\lvert E_{\rm C}\rvert$ of the run |
| the same | $C$ at $Z=4$, $\gamma=0.28$ at most 0.020 (frozen) |
| the same | the error falls from $\gamma=0.35$ to 0.28 by a factor between 3 and 5, for every pair of values within the uncertainties, convergence included. An error proportional to $\delta^3$ with $\delta\propto\gamma^2$ predicts $(0.35/0.28)^6=3.8$. The interval allows a power of 2.5 to 3.6 and was set with the prototype known |
| $Z_1=Z_2=1$, $R=2$ and 1.4; $Z=3,1$, $R=3.015$ | $E\ge$ the right side of [`GPB-EQ-105`](../derivations/gausslet/product-basis.md#gpb-eq-105), with $u_E$ for $\beta(c)$ and the reference at the charges $(1+\varepsilon_+)Z_A$ less $u_{\rm ref}$; and $E+u_E+u_{\rm ref}$ exceeds the reference for $Z_A$ by at most $\sum_A0.020\,Z_A^2(Z_A\delta_A)^3$ plus 0.04 mEh for box and spacing. $\delta_A$ is the largest of the three spacings $1/\kappa_\nu(R_{A,\nu})$ at nucleus $A$ |
| $R=2$ along $x$, $y$ and $z$ | equal within the uncertainties, convergence included |

*Reference for two centers.* The program for [`GPB-EQ-112`](../derivations/gausslet/product-basis.md#gpb-eq-112) works with 40 digits and raises the orders of both matrices by 10 until the energy changes by less than $10^{-12}$ hartree. $u_{\rm ref}$ is ten times the last change, an estimate and no enclosure.

**Rows of the promotion table.** For the candidate and, for information, for W432; W872 has already failed a row of G1. Same conditions. $u_E+\delta_{\mathcal S}|E|$ is added to the absolute change or error before it is compared with a limit. The rows for margin and $\ell$ are changes of quotients: there it is added for both runs, with the [convergence](#quotients).
The effect of the sum is added too. It is estimated by the change with $\varepsilon=10^{-12}$, $R_{\max}=150$ and $\tau_{\max}=1.6\times10^5$.

| Row (limit frozen) | Point | Prototype |
| --- | --- | --- |
| Cusp coefficient, at most 0.020 | $Z=4$, $\gamma=0.28$, $B=10$ | 0.01787 |
| Doubling the margin, at most 0.02 mEh | $B=10\to20$, one electron, $Z=1$, 4 and $Z=1,1$ at $R=2$ | below $10^{-4}$ |
| $\ell=3$ in place of 10, at most 0.02 mEh | the same | 0.0086 ($Z=4$), 0.0012 ($Z=1$), 0.0016 ($Z=1,1$, $R=2$) |
| Functions for LiH, at most $1.5\times10^5$ | pilot geometry | 127756 |
| Basis and box for one electron, 0.4 mEh | sum of absolute parts and uncertainties, $Z=4$ | $0.137+0.009$ and uncertainties |

One electron says nothing about valence shells. The gate for the closed shells stays with G3.

<a id="diagonal-share"></a>
**The error of the diagonal rule.** [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) by the complete integrals [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010). Sizes, tests and the [points](#c-traps) in which part C reads this plan differently are in its [sample](#c-plan).

1. *The reference itself.* With $n=3$ on each axis all 378 pair densities of 27 functions: every complete integral against high-precision products of one-dimensional four-index panels, with the map inversion and the index loop of the checker. Each of the two refined rules of item 2 is compared on its own, with all stored amplitudes and pairs, so without a cut. With the largest absolute integral $J_{\max}$ of the set and the panel value $J$, the uncertainty of the panel must be at most $\frac14\theta_1(J_{\max}+|J|)$ and the difference at most $\theta_1(J_{\max}+|J|)$, $\theta_1=2^{-30}$.
   This limit is fixed here and does not depend on the spread of the runs, which is recorded apart; a tolerance made from the spread would accept any error of a single run. $\theta_1$ is about $10^{-9}$, small against the errors of $3\times10^{-7}$ hartree to be measured. The first step of part C confirms that the panels reach it.
2. *Quadrature at full size.* Two separately written rules for $\hat P$: (a) equal steps in $u$, and for sharp Gaussians equal steps in the scaled distance; (b) Gauss–Legendre panels in both variables, with the switch between broad and sharp at another width and with wider windows for all cutoffs inside $\hat P$. Three runs: (a) in two sizes, which change all steps and windows, and (b) once. In addition 20 elements of $\hat P$ for each of the
   exponents that are smallest, largest and next to both switches, against the high-precision panels: the largest, some next to the diagonal, some far from it. With the panel value $P_{aa'}$, the number $n_{\rm p}$ of product functions on the axis and the largest element $P_{\max}$ of the same axis and exponent, both refined rules must agree with the panel within
   $\theta(P_{aa'}+P_{\max}/n_{\rm p})$, $\theta=2^{-36}$, and the uncertainty of the panel must be at most a quarter of this. The second term is the floor for elements near zero; the floor alone, summed over a row, gives $\theta P_{\max}$.
3. *Small sets, complete problem.* For He with $n=5$ on each axis the two-electron singlet ground state in the complete space of pairs with both interactions. Such a set is far from converged; the case shows the difference of the two Hamiltonians for a correlated state and has no limit.
4. *Full size.* One-electron orbitals of the complete $h$: 1s for He; 1s and 2s for Be, the second as the lowest excited state that is even on every axis, because 2p lies next to it; the lowest for H2; the two lowest that are even in $x$ and $y$ for LiH; $\gamma=0.35$ and 0.28. They are orthonormalized once and stored; production and all runs of the reference use the same numbers. [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) needs no
   eigenvectors. G3 repeats this with its self-consistent orbitals.
5. *Analytic side.* The complete self-repulsion of the 1s orbital approaches $\frac58Z$ as $\gamma$ falls. Its difference is reported apart from the diagonal error, as the [attribution](gausslet-integrals.md#attribution) requires. (The first text called it a basis error. It is a combined diagnostic: the complete integral has the stored sum and a computed orbital, $\frac58Z$ has $1/r$ and the exact one. Corrected on 2026-12-27.)

<a id="uncertainty"></a>
*Uncertainty.* One evaluation is made for $(\rho|\rho)$ with $\rho=\sum_af_a^2$ and one for each $(ab|ab)$, $a\le b$. The complete value is that of rule (a) in its larger size. In $\Delta E_{\rm d}$ they have the factors 2 for $\rho$, $-1$ for $a=b$ and $-2$ for $a<b$. For one orbital there is a single evaluation with the factor 1.
$U$ is the sum over **these** evaluations of the absolute factor times the sum of the parts:

| Part | Rule | Kind |
| --- | --- | --- |
| Cuts of the reference | [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113), with $\Lambda$ and $\Phi$ of $\rho$ for the Coulomb part; $t_a$ and norms in binary128 | bound for the ideal sum, to first order for the stored one |
| Map of the reference | nodes, inverse and the density $\kappa$ of the map in binary128, compared at every node with the inversion of the checker; they must agree within $2^{-60}$ in $u$. This tests the map, not the pair density $D$. Differences of positions are formed there before rounding | check, contributes nothing |
| Quadrature of the reference | twice the largest difference among the three runs, plus $6\theta I^+$ for the sampled tolerance, an empirical allowance | estimate |
| Arithmetic of the reference | $2\nu\epsilon I^+$, with $\nu$ the largest count of roundings on one path through $\hat P$, the density $D$, folding and contraction. $F$ is formed in binary128 and rounded once. The last reduction and the sum over terms are in binary128 | estimate |
| Production, integrals and weights | [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) with the exact products of the stored orbital coefficients as charges | bound under [`GPB-AS-001`](../derivations/gausslet/product-basis.md#gpb-as-001) |
| Production, arithmetic | [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111), for the complete scalar form: the count of the interaction in the [design](../design/gausslet-product.md#rounding) plus **twice** the roundings in one charge, because both legs carry them. That is 4 more for a sum of two squares and 2 for a single product. The positive form uses absolute products in the charges of both legs and the same count in the inflation and its condition. No range loss may remain unaccounted in forming the charges or in the binary128 reductions; otherwise the bound is withheld. The underflow allowance of the action holds for one component: for the scalar form add up the components weighted by upper bounds of the absolute outer charges, before the inflation and once more after it. Final inner products and the assembly of [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) in binary128, their rounding is recorded | bound under the count |

$I^+$ is one more evaluation, with $|F|$ in place of $F$. It has only positive terms, and since only its size matters the coarse rule is enough. (The first text also allowed a sum with $\varepsilon=10^{-2}$; part C does not use it, see [point 2](#c-traps).) The change of the kernel is not contained; it belongs to the [rest](gausslet-integrals.md#attribution).
The lost charge is printed and enters no number. $|\Delta E_{\rm d}|+U$ is an **estimated** upper magnitude and no guarantee: the quadrature part is empirical.

*Rule.*

- *Gate (frozen):* $|\Delta E_{\rm d}|+U\le0.4$ mEh. A larger value fails. The Coulomb and the exchange part are reported as well.
- *Value:* $\Delta E_{\rm d}$ is quoted as a value only if $U\le\frac12|\Delta E_{\rm d}|$, otherwise only the estimated upper magnitude $|\Delta E_{\rm d}|+U$. The record keeps the signed value and all parts of $U$.
- *Unresolved:* evidence is missing, because a part of $U$ cannot be formed or a test exceeds the memory or time. No number is quoted, the gate is not passed, and no default can rest on the system.
- *Error:* a failed identity, item 1, sample, check of the map or mutation shows a fault. It is found and corrected. It is never recorded as unresolved.

The prototype found totals of about $3\times10^{-4}$ mEh or less at $\gamma=0.35$ for all four systems, with their self-consistent orbitals ([table](../notes/gausslet/g2-product-basis-notes.md#prototype)). The production part alone can reach about $2\times10^{-4}$ mEh, so often only the upper magnitude will remain. The gate is still expected to pass by a wide margin,
and the test must be able to see a wrong rule: with the weights of one axis replaced by those of a neighboring site the error must exceed the gate.

**High precision.** binary128 and MPFR-256: elements and actions on $3\times4\times5$ functions with a goal of $2^{-80}$ and a sum of six exponents for $h$, three for $\mathcal V$. Such a sum is no approximation of $1/r$; these cases are compared with the oracle for the stored sum only. binary32: the same set and hydrogen with $\gamma=0.5$, against the estimates in binary32.

## Mutations

| Mutation | Required failing check |
| --- | --- |
| $y$ and $z$ exchanged in the action, or index with $z$ fastest | **action** with $(3,4,5)$ sites |
| The same fault in the dense builder | elements with $(3,4,5)$ sites |
| Kinetic term of one axis missing or doubled | elements; $Z=1$ |
| Sign of the attraction; charge of the second nucleus used for both | elements |
| Merged position used in the attraction | centers |
| Merging test with $c_A$ in place of $c_B$ | centers |
| Groups formed although one projection differs | off-axis geometry |
| Merged term of the sum omitted | elements against $1/r$: of $h$ far from the nucleus, of $\mathcal V$ at $\gamma=0.7$ |
| Weights omitted on one leg, or one axis | elements of $\mathcal V$ |
| Limit $\frac12$ of the weights removed | injected small positive weight |
| Absolute values of the weights in **both** conditions of [`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007) | injected negative weight of regular magnitude |
| Interaction diagonalized by the rule also for $V$ | $Z=1$: elements |
| Later factors without their errors in [`GPB-EQ-101`](../derivations/gausslet/product-basis.md#gpb-eq-101) | injected factors with large errors |
| Norm 1 in place of the trace | field `attraction` recomputed by the checker ([corrected in part A](#a-findings): the ceiling does not see it) |
| Exchange error with the sign of the Coulomb error | one orbital, where the parts must combine to one half |
| Factor $e^{-\lvert\mathbf m-\mathbf m'\rvert^2/(4\rho_s^2)}$ missing | charge of the pair density |
| Loss counted on one leg only in [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) | small set with one density cut and the other complete, both ways |
| $\Lambda'$ omitted in [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) | small set with a severe cut of pairs only |
| Absolute values after grouping in [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111) | injected groups that cancel |
| One contraction of one refined rule changed, on the small set only | item 1 of the [reference](#diagonal-share) |
| Charge roundings counted on one leg only | one site with injected factors, where the actual error exceeds the smaller count |
| Range condition of the weight products removed | injected weights whose first product underflows |
| Shift of the inverse omitted | $(T+\tau_0)$ applied to the result |
| Nuclear repulsion included in $h$ | elements |

<a id="parts"></a>
## Parts and acceptance

Each part is implemented, reviewed, recorded and committed alone. Only its own tests run. The [test time targets](gausslet-integrals.md#test-time) of G1 hold: default tests about 30 s, `long` at most 30 minutes, unchanged.

- **A, plan and one-body operator.** *Cost pilot first:* preparation and one application of $h$ in all four types, serial, for the four systems in binary64 and $3\times4\times5$ functions in the wide types. Stop for review if one application for LiH takes more than 1 s or the preparation of its $I$ and $T$ more than 1 minute.
  Then `plan.hpp`, `factors.hpp`, `OneBody`, `KineticInverse`, dense $h$ and its errors; the symbolic program is registered; the program for [`GPB-EQ-112`](../derivations/gausslet/product-basis.md#gpb-eq-112). Accept: elements, actions, invariances, centers, three centers, refusals, hydrogenic and two-center energies.
  Expected: default tests below 30 s each; the energies below 10 s each in Release, `long` with sanitizers.
- **B, interaction.** `Interaction`, condition on the weights, dense $\mathcal V$ and its errors. Depends on A. Accept: elements against both oracles, action, weights, [`GPB-EQ-106`](../derivations/gausslet/product-basis.md#gpb-eq-106) to [`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108) on injected and real factors. *Pilot:* the time of the panels for $P$ in $\tau$, to fix the sample.
  Expected: below 30 s with small sets and six terms; `long` with more; one `long` test for each system, dominated by `pair_factors`, 1 to 2 minutes. The pilot is done, its result is the [sample](#b-plan).
- **C, error of the diagonal rule.** Test code only: pair densities and the measurements 1 to 5. *Method, from the [pilot](../notes/gausslet/g2-product-basis-notes.md#pilot):* for orbitals even in $x$ and $y$ only a quarter of the density is kept. It is one array, contracted in blocks of slices, with a small matrix for the last axis in place of further arrays of full size. The
  Coulomb part uses the sum of the densities. The amplitudes are cut at $m_{\rm c}=80$. The refined case for LiH, one evaluation on one thread, took 8 minutes and 0.73 GiB, so the targets above should hold without an exception. *First step:* repeat this pilot with the test program, all three runs of item 2, $I^+$ and an exchange density of LiH; stop for review if a test needs more than 2 GiB or 30 minutes.
  One `long` test for each system, $\gamma$ and integral, Release only, with its three runs and $I^+$ in one process; about 26 minutes for each of the four integrals of LiH at 0.28 on one thread, less for all others. No split by exponents, so no partial sums have to be joined. Folded and unfolded evaluation are compared on a small set. [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) is tested there with severe cuts, one of which raises the norm. Accept: 1, 2, these identities and the mutations without exception, and for each system the gate of 4. A system may be recorded as **unresolved** only under the [rule](#uncertainty); the gate is then not passed.
- **D, export content and closure.** `HamiltonianData`, a rebuild of all operators from it alone, bitwise equal; rows of the promotion table for the candidate and W432; whole suites; exit review. It promotes nothing.

Exit criteria 6 and 8 of the ROADMAP: G2 adds no executable, input key or output. They are treated as for G0 and G1 (owner decision of 2026-12-26).

<a id="b-plan"></a>
## Part B: sample and decisions

Entered on 2026-12-26 before the tests were written, from a private cost pilot (Pi, Claude Opus 5.6; planning data). One matrix $P$ by the panels of G1 costs 230 to 1120 core-s in binary64 and 2400 to 4300 in the wide types. All 95 terms on a small set take 30 to 39 s in Release and several minutes in Debug, so a default test needs a short sum.

**Owner decisions of 2026-12-26 for part B.**

1. **(owner)** Tests may give a sum through an internal entry. The public request does not offer it.
2. **(owner)** Panels summed in Python floats are accepted as the oracle in binary64 after they have reproduced the stored panels of G1 in the same test run. Their uncertainty, the difference of two orders and an allowance for rounding, enters the tolerance. The halo is at least 32 sites, the orders are 10 and 14.
3. **(owner)** MPFR-256 runs with sanitizers on injected factors only. The tests with all 95 terms run without sanitizers.
4. **(owner)** The groups `elements`, `actions` and `lost` of part A run with MPFR-256 in Release only.

**Sets.** All have $3\times4\times5$ functions with the sites $(-1..1,-2..1,-2..2)$, thus 1830 different elements.

- *S1*: charge 2 at the origin, $\gamma=0.28$. Every axis has the map of the stored case He 5 of [G1](gausslet-integrals.md), and its matrices are parts of the stored ones. The sum is given: the stored exponents with own dyadic weights.
- *S2*: charge 2 at $(0.125,-0.25,0.5)$ and charge 1 at $(1.25,0.875,-1)$, `first`, $\gamma=0.28$.
- *S3*: the same nuclei with $\gamma=0.7$.

| Test | Types | Terms | Compared | Oracle | Registered |
| --- | --- | --- | --- | --- | --- |
| Elements | binary32, binary64 | 6, given | S1, all | stored panels of G1 | default, with sanitizers `long` |
| Action, symmetry, rounding, fields, positive form, old and new object | the same | the same | S1 | own index loop with the stored factors | the same |
| Elements, action, fields | binary128; MPFR-256 | 3, given | S1, all | stored panels of G1; own loop | `long`; MPFR-256 without sanitizers |
| Elements, stored sum | binary64 | 24 ($10^{-3}$, 5 bohr, $4\times10^4$) | S2, all | panels in floats | `long` |
| Elements, $1/r$ | binary64 | 95 | S2 and S3, 20 each, 8 of them diagonal | panels in floats at nodes in $\tau$ | `long`, without sanitizers |
| Constant term | binary32, binary64 | 1, given, $\zeta=2^{-80}$ | S1 | $\mathcal V\to1$, charge | default, with sanitizers `long` |
| Weights, range, declared errors, products below the range | all | 6, given; 3 in the wide types | one function on each axis, arrays | closed values | default; wide types `long` |
| Dense elements whose products leave the range ([added by the review](#b-review)) | all; public request in binary32 | the same, two of them not zero; public: 6 of a request | one function on each axis | quotient of the stored factors, limit of the rounding alone | default; wide types and the public request with sanitizers `long`; MPFR-256 without sanitizers |
| Dense elements by the plain operations ([added by the second check](#b-recheck)) | all | the same, all with constructed or random values | 20 or 10 functions on $x$, one on $y$ and $z$, own terms for each element | integers, each operation rounded to $p$ bits; every bit | the same |
| Ratio of a weight formed by production, in the message | all | the same | S1 | weights by the panels of G1 | default; with sanitizers and wide types `long` |
| Refusals | all | the same | six functions | text of the design | default; with sanitizers and wide types `long` |
| Size of the estimates | binary64 | 95 | densities of He, H2, Be, LiH, $\gamma=0.28$ | ceiling $10^{-6}$ hartree; the fields from the records | `long`, without sanitizers |

*Not stored.* The pilot proposed to store the 40 elements of $1/r$. With panels in floats they take a few minutes, so the test forms them itself, and no file has to be trusted. The uncertainty in $\tau$ is the difference of two rules, 100 and 90 nodes.

*Element test.* It uses the form of [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) with absolute elements. The form with norms is about $10^{-4}$ hartree for unit charges at a nucleus and would see nothing.

*[`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108)* is close to the actual difference on the diagonal and up to $10^7$ times too wide elsewhere. It stays the limit; the actual difference is recorded. Off the diagonal the test with 24 terms has the sensitivity. At $\tau_{\rm b}=3\times10^3$ the integral over $\tau$ ends, and the rest, before the division by the weights, is
$\pi\delta_{\mathbf i\mathbf k}/\tau_{\rm b}^2-\pi T_{\mathbf i\mathbf k}/(4\tau_{\rm b}^4)$ with the kinetic matrix $T$, from $e^{\Delta/(4\tau^2)}$ to first order; without its second term the divided diagonal is wrong by $10^{-6}$.

<a id="b-left-out"></a>
*Left out.* The plan accepted on 2026-12-26 also said that $\mathcal V_{\mathbf i\mathbf k}$ of two sites at a large distance approaches the inverse distance, "reported, not judged". Part B dropped this without a note; it is entered here on 2026-12-27, after the exit review. The cost pilot had found that the small sets have no large distance: their $3\times4\times5$ consecutive sites span 0.07 to 0.7 bohr. For this reason the words were taken out of the table of mutations, where S3 took their place.
S3 tests the merged term of the sum against panels for $1/r$. It does not show the approach to the inverse distance, and G2 reports nothing on it. No limit and no acceptance condition depended on it.

*Densities.* Closed shells of the lowest roots of $h$: one for He and H2, two for Be and LiH, even on the axes of symmetry. No self-consistency, since only the size of the fields is judged.

<a id="c-plan"></a>
## Part C: sample and decisions

Entered on 2026-12-27 before the final runs, from a first version of the test program and its cost pilot (Pi, Claude Opus 5.6; planning data). **The limits that part C adds were therefore set with pilot values known.** No frozen limit changes: 0.4 mEh, $\theta_1$, $\theta$, $2^{-60}$ in $u$, 2 GiB, 30 minutes.

**Owner decisions of 2026-12-27.** Part C was implemented under them while they were proposals; the owner accepted all five the same day, the first four before the last runs of the implementation had ended and the fifth after them. Each stands at one place of the [checker](../../tools/symbolic/complete_gausslet.py) or of `CMakeLists.txt` and is easy to change.

1. **(owner)** *Mutation of the weights.* The gate must be exceeded with the weights of the neighboring site **farther from the nucleus** on $x$. With those of the next site $k+1$ the first-order change cancels between the two sides of the nucleus: the pilot found 0.019 mEh for He at $\gamma=0.28$. For $k+1$ the error must differ from the right one by more than $10\,U$. Both are required of the total of every system and $\gamma$ (`judge`); the changes of the single integrals are recorded.
2. **(owner)** *Sizes.* The smaller ones of the table below for fine (a) and (b), if item 2 passes with them for all four systems (`RULES`).
3. **(owner)** *Item 1* on the sets S and G with all 95 terms, split into tests; in addition the identities for the contraction, and a given short sum for the severe cuts.
4. **(owner)** *CI.* All tests of full size are `long`, need binary128 and a Release build, and run locally. No CI job has this combination. `small` and `rules` run in every build, `rule` too, but as `long` with sanitizers. The workflow is unchanged.
5. **(owner)** *Processes.* One process for each rule in place of one for each integral, see [point 7](#c-traps). The [review](#c-review) added a third process for each integral, for $I^+$ and the independent evaluation. The owner accepted this too, after the final run, which already had this form.

**Rules.** W652, one stage, unit width, amplitudes $|m|\le80$, pairs $|\mathbf m-\mathbf m'|^2\le144$, binary64 with binary128 for amplitudes, positions and last sums.

| Rule | Nodes in $u$ | Nodes in the scaled distance | Cutoff exponent | Switch, sites |
| --- | --- | --- | --- | --- |
| (a), coarse | 12 for each site | step $\frac13$ | 45 | 0.25 |
| (a), fine | 20 for each site | step $\frac15$ | 52 (pilot: 60) | 0.25 |
| (b) | panels of half a site, 12 points | unit panels, 10 points (pilot: 14) | 64 (pilot: 80) | 0.45 |

**Sets.** *S*: charge 2 at the origin, *G*: charge 2 at $(0.125,-0.25,0.5)$ and 1 at $(1.25,0.5,-1)$; both $3^3$ functions with the sites $-1..1$ and $\gamma=0.28$. S has one even map, G three with different distances. (The pilot had the second nucleus of G at $y=0.875$, as S2 of part B. The distances on $x$ and $y$ are then equal, the maps differ by a translation only, and an exchange of $P^x$ and $P^y$ is invisible.) *D*: S with the sites 0 and 1 on $z$, 18 functions. *Given sum*: the six stored exponents of He 5 with own weights, for which $rS(r)\le0.89$ and $S(0)=14.25$.

| Test `gausslet-complete-` | Content | Terms | Registered |
| --- | --- | --- | --- |
| `begin` | starts a run: removes the records of the last one and writes a new token, which all later records carry. It makes no measurement, and the limits of time and memory below do not apply to it | – | with every other test, as its fixture |
| `small` | D: contraction, folding, independent evaluation, severe cuts, elements, map, diagonal rule with stored panels of G1 as factors, [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) from its definition with two different densities, difference of two positions | 6, given | default, every build |
| `rules` | the rules for gate and value and [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) on made-up numbers, changed records and answers, tests that fail or end early, refusals of the probe, charge roundings on one site | 1 and 6, given | default, every build |
| `rule` | the diagonal rule of `small` with the pair factors of production | the same | default, with sanitizers `long` |
| `panels-s-0`, `panels-g-0` to `-2` | item 1, one axis each: panels and the three rules, all stored amplitudes ($\lvert m\rvert\le272$) | 95 | `long`, 4 processes |
| `pairs-s`, `pairs-g` | item 1: all 71631 integrals of the 378 densities from these | 95 | `long` |
| `contraction-s`, `-g` | arrays of three dimensions against products of the axes, cut at 24; S also folded; G here with 3, 2 and 4 sites, so that no two axes can be exchanged | 95 | `long` |
| `cuts-s`, `-g` | [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) for 60 cuts against all stored amplitudes | 6, given | `long` |
| `nodes-SYSTEM-GAMMA` | the map at the nodes, He, H2, Be, LiH at 0.28 and 0.35 | – | `long` |
| `sample-SYSTEM-GAMMA-AXIS` | item 2, both $\gamma$, each distinct axis | 10 exponents | `long`, 4 processes |
| `two` | item 3 | 95 | `long` |
| `share-SYSTEM-GAMMA-INTEGRAL-steps` | item 4: one evaluation with both sizes of rule (a), the cuts and the diagonal rule, 20 tests | 95 | `long` |
| `share-SYSTEM-GAMMA-INTEGRAL-panels` | the same evaluation by rule (b), 20 tests | 95 | `long` |
| `share-SYSTEM-GAMMA-INTEGRAL-sizes` | $I^+$ and the [independent evaluation](#c-samples), 20 tests | 95 | `long` |
| `total-SYSTEM-GAMMA` | every term of the rules against the independent evaluation, $U$, [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009), gate and verdict from the records of `share`; needs the records of `small`, `rules`, `rule`, `contraction`, `cuts`, `pairs` and of `nodes` and `sample` of the system | – | `long` |

`long` here means: Release, binary128, without sanitizers. (`rule` is `long` with sanitizers.)

<a id="c-records"></a>
**Records.** Each test has **one record. It is written after all its checks and limits**, and holds the completion (parts, time, memory) together with the data for other tests, if there are any (`share`, `panels`). So there are no data of a test that failed, was stopped or exceeded a limit; an earlier record is removed before the test begins. Every reader tests the completion first.
A record also holds its question, that is the name of the test and, with data, all commands of the probe, further the token of the run, a hash of all programs and a digest of the content. The hash covers the contents of the probe, the line, the stored panels and the checker with every module of the repository it loads, but only the version numbers of the interpreter and of mpmath. Digest and hash find stale and damaged records; they are no protection against intent. A record is written in one step under its name, and only if the same run and programs are still present. The reader forms the question again. For an evaluation it also needs every field by its name, as often as the system, density and rules require, each in its domain; what follows from the request (weights, volume, omitted pairs, alias bound, counts) is formed again. The same function tests before writing. Whatever does not fit is **unresolved**, and no verdict is given; integrals that were read before it may be printed already.
Only one invocation of CTest can use a build folder at a time, because `begin` removes the records of the other one. Within one invocation the tests may run in parallel.

**End of a test.** Every comparison with a numerical limit is counted by its label. A part ends only if exactly the expected number was made, and a test only with all its parts. The expected numbers come from this plan: the ten terms of item 2, for example, are found a second time by counting the sharp nodes of each term, and the distinct axes from the request. More than 2 GiB or more than 1740 s, both before any rounding, is **unresolved** for every test of part C except `begin`, as is a missing record or a refusal by a bound. The memory is an estimate from the peaks that Linux reports: the checker plus its largest child, times the number of children that can run together (at least three in `panels` and `sample`). The test then fails with the status 3, a fault with the status 1. If CTest itself ends a test at 1800 s, it is a failure without a status, and its record is missing.

<a id="c-samples"></a>
**Independent evaluation at full size.** The two rules share the pair density $D$, the folding, the contraction and the last sum, so an error there is seen by none of the three runs. Each integral is therefore evaluated once more in another way, for each of the 95 terms. The orbitals are summed from the stored amplitudes, $|m|\le80$, at the middles of steps of $\frac18$ in $u$ up to 10 sites beyond the last one, and multiplied. This density is integrated with the Gaussian axis by axis: where $\kappa/\sqrt{2\zeta}>1/\sqrt8\approx0.354$ by the same nodes, otherwise by steps of $\frac14$ in the scaled distance up to $\frac{25}4$, with the density between the nodes from $\frac{\sin\pi t}{\pi t}e^{-t^2/60}$ and 48 nodes on each side.
It uses the map, the amplitudes and the matrix product of `linalg`, but neither [`GPB-EQ-110`](../derivations/gausslet/product-basis.md#gpb-eq-110) nor the factors, folding or contraction of the rules. Every term of all three runs must agree with it within $2^{-40}\min\{A^2,(\pi/\zeta)^{3/2}\int\rho^2\}$, $A=\int|\rho|$. The braces hold an upper value of the term for $|\rho|$; both integrals in it are evaluated with the same nodes. The limit is meant for the $\gamma$ of the measurement: in a trial with LiH at $\gamma=0.6$ the largest differences from the samples were $1.6\times10^{-11}$ of that value for rule (b), at an exponent near 3.4, and $4\times10^{-12}$ for the fine rule (a), at one near 7.8. Both exceed the limit, so `total` would fail there. The likely cause, not tested separately, is that the panels and steps in the scaled distance then reach a nucleus. The weights of the sum and the last sum over the terms are the checker's own. All terms together may thus differ by less than $10^{-7}$ mEh, a hundredth of the smallest total to be measured.

**Exponents and weights.** The checker takes the step $h$ from the first and the last regular exponent and requires that it is the largest one of [`CGS-EQ-102`](../derivations/gausslet/mapped-integrals.md#cgs-eq-102), up to the reserve of $128\epsilon$ of G1. The node range and all 95 exponents and weights are formed from [`CGS-EQ-001`](../formulation/gausslet/mapped-integrals.md#cgs-eq-001), and $rS(r)=1$ is tested at 101 distances. This is done in every test that uses the sum.

**Limits that part C adds.**

| Compared | Limit |
| --- | --- |
| Contraction against products of axes; folded against complete arrays; [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) from one density against all pairs; charge of the pair density of a small set | $2^{-44}$ of the sum of absolute terms; for the folded charge of that sum plus 1, because the charge of two orthogonal orbitals vanishes |
| Norms $t_a$ of the omitted amplitudes against an own sum | $2^{-20}$, relative, plus $2^{-46}$, because the norm is zero without a cut |
| Largest change by a severe cut | at least 0.05 of [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113), so that the bound is tested; and at least one change above the bound without $\Lambda'$, without the first leg and without the second |
| Terms of the rules against the independent evaluation; the same on small sets | $2^{-40}$ of an upper value of the absolute term |
| Exponents and weights of the sum; $rS(r)$ against 1 | $8\epsilon$; $\varepsilon(1+(r/R_{\max})^5)+\operatorname{erfc}(r\tau_+)+2^{-44}$ |
| Item 2, coarse rule (a), because $I^+$ uses it | $\theta$, as for the refined rules |
| Error **shared** by all three rules (the smallest, if all have one sign), items 1 and 2 | $\frac1{256}$ of $\theta_1$ or $\theta$, plus the uncertainty of the panels |
| Density of the map; place $x+v/\sqrt\zeta$ of the inner nodes | $2^{-60}$, relative and in $u$ |
| The map in `small` without binary128 | $2^{-44}(1+\lvert u\rvert)$ |
| Elements of the factors in `small`, panels in binary64 | that of item 2 |
| Diagonal rule in `small` and `rule` against stored panels | $2^{-36}$ of the sum of absolute terms |
| Charge of the density at full size | $\Lambda$ of [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113), plus metric and $2^{-40}$ |
| Terms and elements in item 2 | exactly the ten terms of [point 6](#c-traps) on each axis; for each 20 different places and the largest element of each rule |
| Largest effect of an error of item 2 in every element of the coarse rule on $I^+$ | the reserve $2^{-20}I^+$ ([point 2](#c-traps)) |
| Item 3: residual; both quadratures | $10^{-8}$ hartree; $10^{-9}$ hartree |

<a id="c-traps"></a>
**Points in which the pilot found the plan unclear or wrong.**

1. *Weights of a neighboring site.* The wording above ("those of a neighboring site") cannot hold for He at 0.28, although the program is right. Decision 1.
2. *$I^+$ with a tolerance of $10^{-2}$ is no upper value;* for LiH it came out below the integral itself. A factor of 1.03, derived from the bounds of both sums and used in the first version, was none either: these bounds hold up to $R_{\max}$ only, while the products of Gaussians reach everywhere. The ratio of the two sums is 1.048 at 150 bohr and more than 1.8 at 300 bohr. $I^+$ is now evaluated with the **sum of the measurement**. Then no kernel is replaced, and no mass outside $R_{\max}$ and no contact term has to be charged. Since $|D_{\mathbf a}|\le D^+_{\mathbf a}$ and all elements of $\hat P$ are positive, each term of $I^+$ is at least the magnitude of that of the integral, which `total` tests.
   The checker multiplies by $1+2^{-20}$. This covers the roundings and an error of $\theta$ in each element of the coarse rule, with the floor $P_{\max}/n_{\rm p}$: in units of the squared integral of a Gaussian no element exceeds one, so all products with a floor change $I^+$ by at most $S(0)C^2[\prod_i(1+\theta+\theta/n_i)-(1+\theta)^3]$, with the charge $C$ of $D^+$ and the numbers $n_i$ of products on the axes, and the others by at most $((1+\theta)^3-1)$ of the exact value. `total` tests this for each integral. That the elements are so accurate rests on the sample of item 2, which the coarse rule must now pass as well. $I^+$ is an upper value under this condition, and not a certified one.
3. *Item 1 without a cut does not contain the contraction,* because complete arrays would have $1101^3$ elements. The products of axes test the factors, the identities the contraction. A mutation of a contraction must therefore fail in `contraction` or `small`, not in `pairs`.
4. *Severe cuts with 95 terms test nothing:* $S(0)\approx5\times10^4$ makes the bound 4000 times too wide or more. The given sum and orbitals without fast changes bring the largest quotient to 0.2 and more, and the test shows that both legs and $\Lambda'$ are needed. It does not show this for $S(0)\Lambda\Lambda$: no cut that was tried exceeds the bound without it. That term is tested in `rules` on made-up exact numbers, as the mixed difference of the bound in both losses. This tests the program, not that the term is necessary.
5. *Map "at every node".* All outer nodes. The inner nodes of sharp Gaussians are millions of evaluations of the same function; every 997th for four exponents is compared, with its place. The density had no limit; it is $2^{-60}$, relative.
6. *"Next to both switches".* The switch depends on the density at the node, so each rule changes over a range of exponents. Taken are the terms on both sides of the two ends of this range, for both switches.
7. *Time.* The pilot needed 1220 s for the largest evaluation of LiH with all runs in one process. With 16 tests at a time and other load on the host the same took more than the limit of 1740 s, and all four integrals of LiH at 0.28 were *unresolved* ([record](#c-time)). Two changes followed, without a change of a limit or of a size: larger blocks in the contraction, which read the density less often, and **one process for each rule**, in place of the one process of the [parts](#parts); the review added the third. No sum over exponents is divided. The limits hold for the development host only.

<a id="d-plan"></a>
## Part D: sample and decisions

Entered on 2026-12-27 (Pi, Claude Opus 5.6). The part on the promotion rows was written **before** any of its runs, with the prototype and the energies of [part A](#part-a-record) known. No frozen limit changes.

**Export and rebuild.** The rebuild runs in a **process of its own**, which gets the exported data as text and nothing else: no line file, request, plan or factors. So it cannot use an original object. Its results must agree with those of the originals in every bit, the sign of a zero included.

| Case | Nuclei | Functions | Sets of arrays | Groups | Charge, multiplicity |
| --- | --- | --- | --- | --- | --- |
| `atom` | $Z=2$ | $3\times3\times3$ | 1 | 1 | 0, 1 |
| `linear` | 3, 1 along $z$, 3.015 bohr | $3\times3\times3$ | 2 | 1, of two nuclei | 0, 3 |
| `two` | 3, 1 off all axes | $3\times2\times4$ | 3 | 2 | 1, 2 |
| `three` | 3, 2, 1, far apart on $z$ | $3\times2\times4$ | 3 | 3 | −1, 2 |
| `merged` | 2, 1; on $x$ an eighth of the core of $Z=1$ apart, one center | $3\times3\times2$ | 3 | 2 | 1, 1 |
| `short` | 2, 1 along $z$, 1.5 bohr | $1\times2\times2$ | 3 | 1, of two nuclei | 0, 2 |

Each case but `short` with the interaction present, not prepared and refused, thus 15 data sets, every second one with dense matrices. Six terms from a request of the sum. The numbers of the declared arrays differ, but they obey the relations of G1 that the rebuild [tests](../design/gausslet-product.md#checks): one grid, possible steps and windows, node counts, parts that are zero, largest elements, sums and maxima. They are not records of these integrals: windows, counts and errors are made up, and beyond 48 bits the steps are 24 and a number between 1/7 and 1/6, which obey the tested bounds and need not belong to any line.

| Test `gausslet-product-BITS-` | Content | Registered |
| --- | --- | --- |
| `export-short` | `short`, present with dense matrices and not prepared: all steps of the next row | default; MPFR-256 with sanitizers `long` |
| `export-rebuild` | The 15 sets with **declared** arrays, in which all numbers differ, so that every exchange is visible; only the weights are close to the regular ones. (1) The list of all members with their numbers of words, from the design and the request. (2) Each member against the original object by its own accessor, and against the values of the checker. (3) Operators, matrices, fields and norms from the exported arrays by own index loops: what an outside reader would do. (4) The rebuilt factors: 14 results with an interaction, 11 without; names and lengths of the results on both sides come from the case | default; MPFR-256 `long` |
| `export-refusals` | 1168 damaged data sets: every member dropped, changed, not finite or exchanged, and members changed together so that only one relation fails; each with its outcome: a refusal with a certain reason, changed results, or the same results for what the reader cannot know. For the limits of steps, windows and interval counts a value at the limit and the next one. The refusal of a length must not allocate more than 1 KiB at once, and each of the 18 reasons for one must occur | default, with sanitizers `long`; wide types `long`, MPFR-256 without sanitizers |
| `export-extremes` | Integrals of production for requests at the ends of what production accepts: 20 in binary32, 19 in binary64, 8 in binary128, 5 in MPFR-256. Far nuclei with equal positions of the sites, charges 118 and 1, one site for each axis, sites far from the nuclei, a nucleus at exactly a quarter of a core and just beyond, three centers, negative zeros, small and large strength and spacing, the fewest terms (three), one bit of accuracy, more sites and nodes, a margin, a range of the sum of $2^{30}$, $2^{450}$, $2^{4000}$ and $2^{4000000}$ bohr in the four types; in MPFR its nodes have labels beyond $-2^{20}$. **Every one must be exported and rebuilt** with the same bits | binary32 default, in Debug builds `long`; binary64 `long`; wide types `long`, MPFR-256 without sanitizers |
| `export-objects` | Sources destroyed or overwritten after the export, copies, moves, assignments, data overwritten after the rebuild | default; MPFR-256 with sanitizers `long` |
| `export-requests` | Refusals of the export itself, 13 cases | the same |
| `export-real` | Integrals of production: `atom`, `linear`, `two` with all matrices, `atom` without an interaction and with one that `add_interaction` refused; in the wide types `atom` only. A count of $10^{17}$ intervals in each term of `atom` that has no window must be refused | default, in Debug builds `long`; wide types `long`, MPFR-256 without sanitizers |

*Limits.* Agreement with the original: every bit. Own loops: the bound of the rounding of the [actions](../design/gausslet-product.md#rounding), and $\nu\epsilon/(1-\nu\epsilon)$ of the sum of absolute terms for the matrices with $\nu=KN_{\rm nuc}+8$ and $K+8$; fields between 1 and $1+2^{-18}$ of the own value, as in parts A and B; norms $2^{8-p}$, relative.

**Rows of the promotion table.** Settings of the [plan](#one-electron): one stage, unit width, $\gamma_0=0.28$, $f_{\rm c}=1$, `both`, binary64, full goal. For each bank and each system six energies: three boxes with two sums.

| Box | $B$ | $\ell$ | | Sum | $\varepsilon$ | $R_{\max}$ | $\tau_{\max}$ | Terms |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| point | 10 | 10 | | stored | $10^{-10}$ | 75 | $4\times10^4$ | 95 |
| margin | 20 | 10 | | finer | $10^{-12}$ | 150 | $1.6\times10^5$ | 131 |
| spacing | 10 | 3 | | | | | | |

Systems: $Z=1$; $Z=4$; $Z=1,1$ at $R=2$ along $z$. Thus 18 energies for a bank, each from two start vectors and above the floor [`GPB-EQ-105`](../derivations/gausslet/product-basis.md#gpb-eq-105). For the box $b$ let $p_b=u_E+\delta_{\mathcal S}|E|$ plus the change between the two vectors, for the stored sum, $p'_b$ the same for the finer one, and $\sigma_b=|E'_b-E_b|+p'_b$ the effect of the sum. (The plan adds the change alone; $p'_b$ is added here because the change is one of quotients.) Then

- *cusp*: $C=(|E-E_{\rm ref}|+u_{\rm ref}+p+\sigma)/[Z^2(Z\delta)^3]$ at the point, $Z=4$, at most 0.020;
- *margin* and *spacing*: $|E_b-E_{\rm point}|+p_b+p_{\rm point}+\sigma_b+\sigma_{\rm point}$, at most 0.02 mEh for each of the three systems;
- *functions*: $N$ of LiH at the pilot geometry, at most $1.5\times10^5$; no integral is needed. The numbers of functions at the point must be those of part A, 35937, 79507, 72963 and 127756;
- *basis and box for one electron*: $Z=4$, the numerator of $C$ plus the two whole sums above, at most 0.4 mEh. Uncertainties that belong to two parts are counted twice.

| Test `gausslet-product-promotion-` | Content | Expected in Release | Registered |
| --- | --- | --- | --- |
| `rules` | The rows on made-up numbers: each limit from both sides, each part left out | below 1 s | default |
| `functions` | LiH | below 5 s | default |
| `BANK-1`, `-4`, `-h2` for `w652`, `w432` | six energies and their rows | 1 to 3 minutes: 12 vectors, each 10 to 13 applications of 0.03 to 0.15 s, and the reading of $10^5$ numbers eight times | `long`, not with sanitizers |

**Without CI.** No job of the CI has a wide type and `long` tests together. These tests therefore run on the development host only: of part D in binary128 `export-refusals`, `export-real` and `export-extremes`, in MPFR-256 the same and `export-rebuild`; of parts A and B in binary128 `elements`, `actions`, `refusals` and all `interaction-*`, in MPFR-256 the same and `atom`, `injected`, `lost` and `cores`; of part C all tests but `begin`, `small`, `rules` and `rule`, because they need binary128 and `long`. In every wide type the CI runs `export-short`, `export-objects` and `export-requests` of part D, in binary128 also `export-rebuild`; with MPFR-256 only the Release job does.

*Outcome.* For W652 a row above its limit fails the test. W432 is computed for information: its rows are reported as met or not met, no outcome is planned, and only the floor, the residuals and the number of energies can fail. Nothing is promoted: no default follows from any row, and G3 owns the rest of the table.

**Owner decisions of 2026-12-27.** Part D was implemented under them while they were proposals; the owner accepted all five the same day, before the review had ended.

1. *Name of the bank.* The line does not know its filters, so the caller gives the name of the filter of each stage as text. It cannot be checked against the amplitudes, which are exported too (`LineData::bank`, `ExportRequest::bank`).
2. *Numbers that follow from others* (repulsion, error fields, norms, dense matrices) must agree with the arrays in every bit. The operations are correctly rounded and never fused in our builds (`Rebuilder::derived`). Another formula for a field therefore refuses older data; G4 owns versions.
3. *What a rebuild cannot see.* A changed element that keeps all fields is not noticed without a dense matrix. The data are checked for consistency, not for integrity; checksums belong to G4.
4. *Ratio of the weights.* Without the map the first part of [`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007) cannot be tested again. The rebuild tests sign, error and range, and `add_interaction` has tested the ratio before the export.
5. *W432* without a planned outcome, see above.

<a id="part-a-record"></a>
## Part A record

2026-12-26, AI assistance: Pi, Claude Opus 5.6. The [probe](../../modules/gausslet_product/tests/test_product.cpp) prints numbers of production only; the [checker](../../tools/symbolic/product_gausslet.py) and the [program for two centers](../../tools/symbolic/solve_two_centers.py) own all expected values.
Reviewed the same day by Pi, GPT 6.3 Astra; judged and [corrected](#a-review) by Pi, Claude Opus 5.6. A [second check](#a-recheck) and its corrections followed. The times of the pilot are those of the first version and were not measured again. The bounds and energies below are also from it; the comparisons named under the two reviews found no difference in the outputs they cover.
No header of G1 and no limit of the plan was changed. The limits that part A adds itself are named [below](#a-method).

**Cost pilot**, before the tests were written; one thread, host with other load. The stop limits were 1 s for one application and 1 minute for the preparation of LiH.

| Case | $N$ | Terms | Preparation of $S$, $T$, $I$ and weights, s | One application of $h$ |
| --- | --- | --- | --- | --- |
| He, binary64 | 50653 | 95 | 0.54 | 0.031 s |
| H2, 1.4 bohr | 71874 | 95 | 2.4 | 0.048 s |
| Be | 79507 | 95 | 0.56 | 0.056 s |
| LiH, 3.015 bohr | 127756 | 95 | 2.7 | 0.094 s |
| $3\times4\times5$, two nuclei, binary32; binary64 | 60 | 54; 95 | 0.10; 0.31 | 0.07 ms; 0.11 ms |
| the same, binary128; MPFR-256, goal $2^{-80}$ | 60 | 95 | 86; 627 | 2.4 ms; 7.6 ms |

<a id="a-method"></a>
**Method, where the plan left it open.**

- *Panels.* The checker takes the amplitudes, the map and the numerical differentiation of the density from the G1 checker and has its own panels: half a site long, divided at the centers, two Gauss–Legendre rules of 11 and 14 points (22 and 26 in the wide types), and own panels around the center of a sharp Gaussian. The uncertainty is four times the difference of the two rules plus the omitted range. The three axes run in three processes.
- *$1/r$.* 20 elements for each of two sets, 10 of them diagonal: the asymmetric set at the nuclei, and $2\times3\times4$ functions far from one nucleus with $Z=2$, where the merged term counts. The panels in $\ln\tau$ end at $2^{20}$ and $2^{17}$; the rest is bounded by $\pi/\tau^2$ times the supremum. In
  [`GPB-EQ-104`](../derivations/gausslet/product-basis.md#gpb-eq-104) the suprema and the integrals beyond $R_{\max}$ are bounded cell by cell; for the absolute integral the second form, the product of the two norms, is enough. The uncertainty must be at most a quarter of the limit.
- *Quotients.* The probe prints $c$, $\hat hc$, $\hat Tc$ and the bound of the rounding, and the checker forms the inner products with integers. This takes the place of binary128, which Clang and the smaller builds do not have. The common unit of the integers is the last bit of all printed numbers, so the conversion loses nothing. The residual is checked again from the printed vectors with the limit of the plan.
  The bound $b$ of the rounding is checked from below in every element: [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111) gives $b\ge\frac{\nu\epsilon}{1+2\nu\epsilon}(\lvert\hat Tc\rvert+\lvert\hat hc-\hat Tc\rvert)$ for the computed images.
- *Hydrogen in binary32* ($\gamma=0.5$, sum with $10^{-6}$) has the residual limit $10^{-4}$ hartree, since $10^{-7}$ is below the rounding of the action.
- *Translation by 1024 bohr* uses the goal $2^{-30}$, in binary32 $2^{-4}$, because positions there are known to about $2^{-43}$ bohr only ([G1](gausslet-integrals.md#part-c-record)). The small translation uses the full goal.
- *Kinetic action alone*: own limit of $1.01(n_x+n_y+n_z+2)\epsilon$ times the sum of absolute terms.
- *Axes of H2+*: compared at $\gamma=0.35$. The energy at 0.28 is that along $z$.
- *Underflow*: vectors of subnormal numbers in binary32 and binary64, for which the relative bound alone is too small.

**Results.** Largest ratios of an error to its limit; the limit is 1. *Forms* are the sums over both vectors of the symmetry test.

| Quantity | binary32 | binary64 | binary128 | MPFR-256 |
| --- | --- | --- | --- | --- |
| Elements, stored sum, $3\times4\times5$ | 0.041 | 0.0048; 95 terms 0.0043 | 0.040 | 0.043 |
| Largest tolerance / ($2^{-30}$ of the largest element) | – | $1.8\times10^{-4}$ | – | – |
| Uncertainty of the panels / estimate of production | $2.1\times10^{-10}$ | $1.4\times10^{-4}$; three centers 0.009 | $5.1\times10^{-8}$ | $2.7\times10^{-4}$ |
| Elements, merged centers; three centers | – | 0.0038; 0.0034 | – | – |
| Elements, $1/r$, near; far | – | 0.0034; $5.2\times10^{-6}$ | – | – |
| Action, rounding / bound | 0.026 | 0.037 | 0.059 | 0.058 |
| Forms $u\cdot hv=v\cdot hu$ | 0.0041 | 0.0020 | 0.0072 | 0.0018 |
| Shifted inverse | $5.9\times10^{-8}$ | $6.6\times10^{-8}$ | $1.2\times10^{-7}$ | $1.1\times10^{-7}$ |
| Invariances; translation by 1024 bohr | 0.048; 0.27 | 0.0085; 0.12 | – | – |

In the far set the merged term is 106 times the limit, so its loss is visible there and nowhere else (0.35 at the nuclei). The bounds of the rounding are at least 17 times larger than the errors, as worst-case counts are.

**One-electron energies**, binary64, settings of the [plan](#one-electron), 95 terms. *Above the floor* is the distance from the right side of [`GPB-EQ-105`](../derivations/gausslet/product-basis.md#gpb-eq-105).

| Case | $N$ | $E$, hartree | Error, mEh | Above the floor, mEh | $u_E$, hartree | of it rounding | Field `attraction`, hartree | $\delta_{\mathcal S}$ | Applications |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $Z=1$, $\gamma=0.35$ | 15625 | −0.4999692356 | 0.0308 | 0.0308 | $1.6\times10^{-9}$ | $1.1\times10^{-10}$ | $2.3\times10^{-10}$ | $1.0\times10^{-11}$ | 9 |
| $Z=1$, 0.28 | 35937 | −0.4999921070 | 0.0079 | 0.0079 | $5.4\times10^{-9}$ | $3.0\times10^{-10}$ | $5.1\times10^{-10}$ | $1.5\times10^{-11}$ | 9 |
| $Z=2$, 0.35 | 24389 | −1.9998671424 | 0.1329 | 0.1329 | $7.8\times10^{-9}$ | $5.0\times10^{-10}$ | $1.1\times10^{-9}$ | $1.2\times10^{-11}$ | 10 |
| $Z=2$, 0.28 | 50653 | −1.9999667515 | 0.0332 | 0.0333 | $2.5\times10^{-8}$ | $1.3\times10^{-9}$ | $2.3\times10^{-9}$ | $1.7\times10^{-11}$ | 10 |
| $Z=4$, 0.35 | 35937 | −7.9994450731 | 0.5549 | 0.5550 | $3.6\times10^{-8}$ | $2.2\times10^{-9}$ | $5.2\times10^{-9}$ | $1.5\times10^{-11}$ | 10 |
| $Z=4$, 0.28 | 79507 | −7.9998630144 | 0.1370 | 0.1371 | $1.2\times10^{-7}$ | $6.1\times10^{-9}$ | $1.2\times10^{-8}$ | $2.1\times10^{-11}$ | 10 |
| $Z=1,1$, $R=2$, 0.35, along $x$, $y$, $z$ | 32500 | −1.1025964099 | 0.0378 | 0.0378 | $3.8\times10^{-9}$ | $3.3\times10^{-10}$ | $7.8\times10^{-10}$ | $1.6\times10^{-11}$ | 11 |
| $Z=1,1$, $R=2$, 0.28 | 72963 | −1.1026245195 | 0.0097 | 0.0097 | $1.1\times10^{-8}$ | $8.3\times10^{-10}$ | $1.7\times10^{-9}$ | $2.3\times10^{-11}$ | 11 |
| $Z=1,1$, $R=1.4$, 0.28 | 71874 | −1.2842560979 | 0.0131 | 0.0132 | $1.2\times10^{-8}$ | $9.6\times10^{-10}$ | $1.7\times10^{-9}$ | $2.3\times10^{-11}$ | 10 |
| $Z=3,1$, $R=3.015$, 0.28 | 127756 | −4.8319638448 | 0.0679 | 0.0680 | $1.0\times10^{-7}$ | $6.3\times10^{-9}$ | $1.1\times10^{-8}$ | $2.9\times10^{-11}$ | 13 |

- *Cusp coefficient* at $Z=4$, $\gamma=0.28$ with $u_E$ and $\delta_{\mathcal S}\lvert E\rvert$: 0.01789, limit 0.020. The change by a finer sum, which the [row of the promotion table](#one-electron) adds, is **not** contained; the complete row belongs to part D.
- *Ratio of the errors* at 0.35 and 0.28: 3.89 to 3.90, 3.99 to 4.00 and 4.05 for $Z=1$, 2 and 4, limits 3 and 5.
- *Upper limits for two nuclei:* 0.17, 0.22 and 0.51 of the limit for $R=2$, 1.4 and LiH at 0.28.
- *Axes:* the three energies agree within $5\times10^{-9}$ of their uncertainty.
- *Convergence:* the second vector, from another start and with a residual a hundred times smaller, changes no energy by more than $4\times10^{-15}$ hartree.
- *Size of the estimates:* `attraction` is at most $1.2\times10^{-8}$ hartree for the four pilot systems, limit $10^{-6}$.
- *binary32:* hydrogen at $\gamma=0.5$, $N=4913$: −0.4997317178 against −0.4997316073 in binary64. The estimate of binary32 is 0.0073 hartree, nearly all of it the bound of the rounding. The result is far better than this bound, but nothing proves it, so binary32 supports no energy at 1 mEh.

**Two centers.** The program reproduces $-Z^2/2$ for one nucleus with an empty second focus to 25 digits, and the exchange of the nuclei and the scaling of all lengths. The energies are −1.10263421449494646 ($Z=1,1$, $R=2$), −1.28426924234249966 ($R=1.4$) and −4.83203175981642273 ($Z=3,1$, $R=3.015$) with uncertainties below $10^{-14}$ hartree. The planning value for $R=1.4$ in the notes agrees within $10^{-16}$. The signs of the pivots around each eigenvalue and the final difference of the two separation constants are numerical checks, not proofs.

<a id="a-findings"></a>
**Finding: the ceiling does not see the norm 1.** The plan expected that `attraction` exceeds its ceiling if the traces in [`GPB-EQ-102`](../derivations/gausslet/product-basis.md#gpb-eq-102) are replaced by the norm 1. It does not: the field grows from $1.16\times10^{-8}$ to $1.79\times10^{-8}$ hartree for Be and from $1.12\times10^{-8}$ to $1.96\times10^{-8}$ for LiH. The errors of the sharp factors fall with the scale of G1, and
that alone compensates the weights $\omega_q$. The mutation is caught by the checker, which forms the field again from the records and traces and compares within $2^{-18}$. The row of the table is corrected; the ceiling stays as it was. The trace is worth less than two, and the bound remains valid with or without it.

<a id="a-review"></a>
**Review and corrections.** The review found four major faults of the interface and of one estimate. None of them changed the compared outputs of the pilot. Each was reproduced first; the tests named here stay registered.

| Fault | Correction | Test |
| --- | --- | --- |
| A vector inside the workspace gave a wrong action without an error | the buffers are private, and an overlap with either is refused | group `refusals`, 14 cases: both buffers, input and output, action, kinetic part, inverse, and the bound of the rounding |
| The shift of the inverse was read again after the output was written; an infinite largest denominator gave zero | shift by value; the largest denominator must be finite | `refusals` |
| The field `attraction` could underflow to zero for a positive formula | a positive product below the normal range counts as the smallest normal number, in all fields and in the conversion of a record | group `lost`, all types |
| A plan could be changed after its checks | plans are immutable; values and records of given arrays are checked | `refusals`, and assertions at compile time in the probe |

Smaller corrections: an action in binary32 or binary64 allocates nothing (counted in the probe, except with sanitizers); the checker tests the bound of the rounding of the energies from below, converts without loss, and applies the planned limit to the residual; two cases with a factor of the core sizes other than one; the wording on the cusp coefficient and on the pivots.
*Unchanged results:* the reviewed and the corrected probe were run on the same input with the reviewed checker. All 300 MB of output in binary32 and binary64, with all elements, actions, bounds, fields, vectors and images of the energies, agree in every byte, without an exception (Clang). So do four energies, the elements and actions with GCC, and four groups in binary128. MPFR was not compared, and times are not part of the comparison.

<a id="a-recheck"></a>
**Second check and corrections**, the same day: checked by Pi, GPT 6.3 Astra, judged and corrected by Pi, Claude Opus 5.6. Two major faults remained in the interface. Both were reproduced, and each test fails on the code before the correction.

| Fault | Correction | Test |
| --- | --- | --- |
| An assignment of a plan that ran out of memory left 14 exponents with 6 weights | a plan cannot be assigned, like the factors | assertions at compile time in the probe |
| A reference to the arrays, kept by the caller of the public constructor, changed the factors after their checks | the constructor and `prepare_one_body` copy what they are given, the line included; the transfer without a copy is private | `refusals`: values, records, a site, a weight and three numbers of the line are overwritten through kept references; action, fields and line stay the same |

Smaller corrections: values and errors of the sites and weights are checked as well; term and nucleus are checked before the first access; no matrix view of a temporary object; statements of this record on the comparison and on the runs.
*Unchanged results:* with GCC Release in binary64 the elements, the actions, all one-electron energies, merged and three centers and the grouped geometries, 291 MB from the probes before and after, agree in every byte.

**Mutations.** 59 faults, each on its own scratch copy of the code after the first corrections, built with Clang; every one failed at a named check, and the same checks pass without it.

| Fault | Failed check, error / limit |
| --- | --- |
| $z$ fastest before $y$ in the action | action, $2\times10^{13}$ |
| the same in the dense builder | elements, $2\times10^{11}$ |
| $T^z$ missing in the dense builder; $T^x$ doubled in the action | elements, $2\times10^{12}$; action, $2\times10^{13}$, and the ratio of errors for $Z=1$ |
| Sign of the attraction, dense; action | elements; action |
| Charge of the last nucleus used for all | elements; action |
| Merged position in the integrals; in the plan | elements of the merged set, $4\times10^6$; centers |
| $c_A$ in place of $c_B$ in the merging test | centers |
| Groups by one projection only | action of the bent molecule |
| Merged term of the sum omitted | elements against $1/r$, far set, 56 |
| Later factors without errors | declared errors, field `attraction` |
| Norm 1 in place of the trace | field `attraction`, recomputed ([finding](#a-findings)) |
| Absolute values after grouping | groups that cancel |
| Shift omitted | shifted inverse, $5\times10^3$ |
| Repulsion on the diagonal of $h$ | elements |
| Attraction diagonal, dense; action | elements; action, and the ratio of errors for $Z=1$ |
| *Not in the plan:* range of the sum not tested; dense limit off by one byte; limit $\frac12$ of the count accepted; overlapping vectors; results that are not finite | refusals |
| $1+\delta_{\mathcal S}$ left out; product of the defects left out | declared errors, fields `form` and `metric` |
| $N_{\rm g}$ or $N_{\rm nuc}$ left out of the count | count of the roundings |
| Factors shared by axes with other projections; other sites | centers; declared errors |
| No allowance for underflow | underflow |
| Largest core first; `both` ignored; tie of the groups decided the other way | centers |
| *After the review:* no test of the workspace, only of its first buffer, or none in the bound of the rounding | refusals |
| Shift by reference; largest denominator not tested; text of a refusal always copied | refusals |
| Products below the range kept, everywhere or in one of the three terms, the record, its square or `form` | products below the range, group `lost` |
| Sizes of a plan writable; plan constructible from its parts; types that do not belong together | compilation of the probe |
| Plan emptied by a move; one set of factors or one record missing; NaN or a negative error accepted; $2^{30}$ summands accepted | refusals |
| Factor of the core sizes left out | centers |
| Bound of the rounding zero, or a tenth, for more than 1000 functions | energies |

After the second check, 24 faults on scratch copies of the code with its corrections, all caught: the ten of the table above whose code or check changed (second charge, absolute values after grouping, sizes writable, plan from its parts, plan emptied by a move, number of sets, number of records, finite values, valid records, types), and 14 new ones:

| Fault | Failed check |
| --- | --- |
| Plan assignable; view of a temporary, for each of three accessors | compilation of the probe |
| Arrays adopted in place of copied; line adopted by the constructor, or by `prepare_one_body` | refusals |
| Term not checked, or one too many accepted; nucleus of a charge not checked | refusals |
| Site, error of a site, weight, or record of the weights not checked | refusals |

The rows of the table of the plan on weights, $\mathcal V$, pair densities and charges belong to parts B and C.

**Failures on the way.** No failure of production against an oracle occurred. Three checks of the checker itself had to be corrected before they passed, without a change of a limit of production: the steps of the numerical derivatives and the omitted range were too coarse for the wide types, and the omitted range for sites far from a nucleus. The first form of the test for groups that cancel contained the kinetic energy, which hid the fault; a mutation showed it.

**Runs.** Development host with other load, private image with Ubuntu 26.04, low priority, 16 tests at a time. Selection: `symbolic-product-gausslet` and all `gausslet-product-*`, with the tests that prepare their line data. Final code after the second check, in every build. Release and sanitizers ran at the same time, as did other jobs of the host.

| Build | Tests passed | Wall time, s |
| --- | --- | --- |
| GCC Release, all types, `long` | 49 of 49 | 363 |
| GCC Debug with sanitizers, all types, `long` | 46 of 46 | 1160 |
| Clang Release, binary32 and binary64 | 30 of 30 | 27 |
| GCC Debug, binary32 and binary64 | 27 of 27 | 36 |

None was skipped. Every test that took more than 10 s in at least one build, in s; `long` tests in bold, a dash where the test is not registered:

| Test | GCC Release | Sanitizers | Clang Release | GCC Debug |
| --- | --- | --- | --- | --- |
| `gausslet-product-256-refusals` | **92** | **1110** | – | – |
| `gausslet-product-256-atom` | **49** | **654** | – | – |
| `gausslet-product-256-elements` | **345** | – | – | – |
| `gausslet-product-256-actions` | **324** | – | – | – |
| `gausslet-product-256-injected` | **20** | **263** | – | – |
| `gausslet-product-53-energy-lih` | 12 | **243** | 9.7 | – |
| `gausslet-product-53-energy-h2` | 6.7 | **207** | 6.5 | – |
| `gausslet-product-53-energy-h2-2` | 7.0 | **207** | 6.8 | – |
| `gausslet-product-53-energy-axes` | 5.4 | **166** | 5.3 | 22 |
| `gausslet-product-256-lost` | **161** | – | – | – |
| `gausslet-product-256-centers` | 10 | **144** | – | – |
| `gausslet-product-113-elements` | **70** | **114** | – | – |
| `gausslet-product-53-energy-4` | 5.5 | **112** | 6.4 | 17 |
| `gausslet-product-113-actions` | **53** | **101** | – | – |
| `gausslet-product-53-energy-2` | 3.7 | **98** | 3.9 | 14 |
| `gausslet-product-53-near` | **66** | **97** | – | – |
| `gausslet-product-53-energy-1` | 2.9 | **81** | 2.9 | 12 |
| `gausslet-product-53-invariances` | 1.5 | **76** | 2.0 | 9.6 |
| `gausslet-product-53-full` | **36** | **53** | – | – |
| `gausslet-product-53-distant` | **39** | **45** | – | – |
| `gausslet-product-53-translations` | 0.9 | **43** | 1.1 | 4.3 |
| `gausslet-product-24-invariances` | 0.9 | **26** | 1.1 | 3.6 |
| `gausslet-product-53-three` | 9.7 | **25** | 7.9 | 10 |
| `gausslet-product-53-linear` | 0.8 | **24** | 0.9 | 3.6 |
| `gausslet-product-53-groups` | 0.9 | **23** | 0.8 | 4.2 |
| `gausslet-product-24-hydrogen` | 0.6 | 22 | 0.7 | 3.2 |
| `gausslet-product-53-actions` | 0.7 | 21 | 0.8 | 3.0 |
| `gausslet-product-53-merged` | 17 | **20** | 12 | 13 |
| `gausslet-product-113-refusals` | **8.6** | **18** | – | – |
| `gausslet-product-53-elements` | 8.6 | 16 | 7.1 | 9.1 |
| `gausslet-one-body-line-53` | 1.5 | 2.6 | 14 | 14 |
| `gausslet-product-113-atom` | 6.7 | **13** | – | – |
| `gausslet-product-24-translations` | 0.5 | **12** | 0.5 | 1.8 |
| `gausslet-product-24-groups` | 0.6 | **11** | 0.6 | 1.8 |
| `gausslet-product-24-elements` | 7.4 | 11 | 6.9 | 7.6 |
| `gausslet-one-body-line-256` | 2.7 | 10 | – | – |

*MPFR with sanitizers.* The elements and the action on $3\times4\times5$ functions run in Release only. An earlier run with sanitizers was stopped after about 13 minutes, before they ended; from the time of one atom (13 times that of Release) more than an hour is expected for each, above the limit of 30 minutes. One atom and the declared errors on one function per axis cover MPFR with sanitizers, and the same two tests run with sanitizers in binary128. The products below the range (`lost`) were stopped by hand after about 20 minutes with MPFR and sanitizers, without a result, and are no longer registered there; exact numbers with exponents near $2^{30}$ are slow. This was no timeout. In that earlier run 46 of 47 started tests had passed, the last one after 1008 s, and there is no summary of CTest. `lost` runs in Release for MPFR and with sanitizers in the other types. The owner accepted Release only for these three MPFR tests (elements, action, `lost`) on 2026-12-26.

*Kinds.* With sanitizers the energies, the invariances, the grouped geometries, merged and three centers and most high-precision tests are `long`. The energies of LiH and H2 are also `long` in Debug builds without sanitizers, where H2 took 27 s alone and 35 s next to other tests before; so they are not registered in a Debug build without the option for `long` tests. The complete sum of 95 terms and both comparisons with $1/r$ are `long` everywhere.

*Not covered by part A:* the interaction, the rows of the promotion table for the margin and $\ell$, other banks, energies for nuclei off the sites. The factors were prepared with the line W652 only. When this record was written, on 2026-12-26, the CI had not run this part; for the later runs see [CI](#ci).

<a id="part-b-record"></a>
## Part B record

2026-12-26, AI assistance: Pi, Claude Opus 5.6. The [probe](../../modules/gausslet_product/tests/test_product.cpp) of part A also prints the numbers of the interaction; the [checker](../../tools/symbolic/interact_gausslet.py) owns all expected values. Reviewed the same day by Pi, GPT-6.3 Astra; judged and [corrected](#b-review) on 2026-12-26 and 27 by Pi, Claude Opus 5.6; the corrections were [checked and corrected again](#b-recheck) on 2026-12-27 by the same two. The times and the fields of the four systems are from before the corrections, which do not touch their code; the tests ran again with the final code.
No header of G1 and no limit of the plan was changed. What the implementation decided is in the [design](../design/gausslet-product.md#implementation-b), the sets and sums are in the [sample](#b-plan).

**Method, where the plan left it open.**

- *Panels in binary64.* Half a site long, 44 sites on each side. The absolute amplitudes bound what lies farther out, and this bound is part of the uncertainty, with the difference of the orders 10 and 14, the defect of symmetry and $2\times10^{-15}$ of the scale. With 32 sites the values are already good, but the bound is not: $2\times10^{-10}$ against $2\times10^{-14}$. In every run that uses them they first reproduce the 12 stored matrices of He 5 and LiH 9.
- *$1/r$.* 100 nodes in $\tau$ up to $3\times10^3$; the uncertainty is the difference from a second rule with 90 nodes, the panels in $x$ with those of the kinetic energy and of the last node, the weights, and the next order of the rest, with the uncertainty of $T$ in both. The absolute integrals in [`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108) are bounded cell by cell.
- *Uncertainty of the weights.* The weights of the oracle come from the panels of the G1 checker in high precision. Their uncertainty enters that of the elements and of $1/r$ with the change on both legs; [`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108) uses the lower weights.
- *Python.* `math.sumprod` needs Python 3.12. The CI uses the Python of Ubuntu 26.04, as the image of these runs does (3.14). For older versions the checker falls back to `math.fsum` over products; this path was not run.
- *Own limits:* the fields must be at most $1+2^{-18}$ times the value of the checker and never below it, as in part A; for the four systems the field `weights` is compared with the form itself, between $1-2^{-20}$ and 1.01; the self-repulsion of the He orbital must agree with $\frac58Z$ within $10^{-3}$ hartree.

**Results.** Largest ratios of an error to its limit; the limit is 1.

| Quantity | binary32 | binary64 | binary128 | MPFR-256 |
| --- | --- | --- | --- | --- |
| Terms, S1 | 6 | 6 | 3 | 3 |
| Elements, stored sum, S1 | 0.0065 | 0.0013 | $3.4\times10^{-5}$ | $3.4\times10^{-5}$ |
| Elements, stored sum, S2, 24 terms | – | 0.0020 | – | – |
| Largest tolerance / ($2^{-30}$ of the largest element), S1; S2 | – | 0.0016; 0.0021 | – | – |
| Uncertainty of the oracle / estimate of production, S1; S2 | 0.18 | 0.030; 0.74 | 0.51 | 0.51 |
| Weights | 0.0040 | 0.0034 | $1.4\times10^{-4}$ | $1.4\times10^{-4}$ |
| Forms of vectors / [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) | 0.0022 | $8.7\times10^{-5}$ | $4.3\times10^{-6}$ | $3.5\times10^{-6}$ |
| Action, rounding / bound | 0.050 | 0.022 | 0.080 | 0.024 |
| Forms $u\cdot\mathcal Vv=v\cdot\mathcal Vu$ | 0.0014 | $4.1\times10^{-4}$ | 0.0015 | 0.0021 |
| Dense matrix against action | 0.023 | 0.010 | 0.041 | 0.020 |
| Constant term: element; charge | 0.0050; 0.0030 | $8.9\times10^{-4}$; $4.5\times10^{-4}$ | – | – |
| Declared errors: possible change / [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) | 0.33 | 0.33 | 0.33 | 0.33 |

*Tolerances of the elements in binary64, in hartree.* The estimate of production alone is $8.3\times10^{-13}$ to $5.9\times10^{-12}$ for S1 (largest element 4.1) and $7.8\times10^{-12}$ to $1.0\times10^{-10}$ for S2 (68). Applied is this plus twice the uncertainty of the oracle: $8.7\times10^{-13}$ to $6.2\times10^{-12}$ and $1.9\times10^{-11}$ to $1.3\times10^{-10}$. The ratios of the table belong to the applied ones.

**Against $1/r$**, 95 terms, 8 diagonal and 12 other elements each, in hartree. *Difference* is production less $1/r$.

| Set | Difference, diagonal | Limit, diagonal | Largest difference, others | Limit, others | Uncertainty of $1/r$ | Merged term, in limits |
| --- | --- | --- | --- | --- | --- | --- |
| S2, $\gamma=0.28$ | $-2.5\times10^{-5}$ to $-3.0\times10^{-5}$ | $3.2\times10^{-5}$ to $3.7\times10^{-5}$ | $6.8\times10^{-10}$ | $3.2\times10^{-5}$ to $3.9\times10^{-5}$ | at most $9\times10^{-9}$ | up to 7.2 |
| S3, $\gamma=0.7$ | $-0.8\times10^{-7}$ to $-1.5\times10^{-7}$ | $1.5\times10^{-7}$ to $2.2\times10^{-7}$ | $1.1\times10^{-10}$ | $1.5\times10^{-7}$ to $2.5\times10^{-7}$ | at most $1.6\times10^{-9}$ | up to 1560 |

On the diagonal the actual difference is about 0.8 of the contact term of [`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108), with the sign of the omitted large nodes. For the other elements it is at most twice the uncertainty of the oracle, mostly far below it, so only an upper magnitude is known there. The bound is far too wide for them, as the plan says.

**Size of the estimates**, 95 terms, $\gamma=0.28$, charges $q$ of the closed shells of the lowest roots of $h$; $y=q/w$, in hartree. The ceiling is $10^{-6}$.

| System | $N$ | $\lVert y\rVert^2$ | `interaction` | `weights` | $\frac12q\cdot\mathcal Vq$ |
| --- | --- | --- | --- | --- | --- |
| He | 50653 | 1.27 | $1.6\times10^{-9}$ | $5.2\times10^{-11}$ | 2.49994 |
| H2, 1.4 bohr | 71874 | 0.27 | $4.3\times10^{-10}$ | $2.4\times10^{-11}$ | 1.56174 |
| Be | 79507 | 12.4 | $2.3\times10^{-8}$ | $3.1\times10^{-10}$ | 9.56079 |
| LiH, 3.015 bohr | 127756 | 4.76 | $1.0\times10^{-8}$ | $2.0\times10^{-10}$ | 7.29079 |

For He the self-repulsion of the 1s orbital is $2.9\times10^{-5}$ hartree below $\frac58Z$. This contains the errors of the basis, the orbital, the kernel, the arithmetic and the diagonal rule. Part C separates only the last one, by a comparison with the same orbital and the same kernel.

**Times**, one thread, GCC Release, binary64, 95 terms, host with other load.

| System | Pair factors, s | One application of $h$ | One application of $\mathcal V$ |
| --- | --- | --- | --- |
| He | 18 | 0.031 s | 0.034 s |
| H2, 1.4 bohr | 46 | 0.049 s | 0.053 s |
| Be | 20 | 0.057 s | 0.061 s |
| LiH, 3.015 bohr | 52 | 0.096 s | 0.102 s |

The difference of the two actions, 6 to 9 percent, is mainly the repeated division.

**Part A is unchanged.** The probe built from commit `075f202` and the new one got the same input from the checker of part A, with GCC Release: 49 runs with binary32, 65 runs with binary64, 23 runs with binary128, 16 runs with MPFR-256, 300 MB in total. All outputs agree in every byte. The groups `full`, `near`, `distant` and, with MPFR-256, `elements`, `actions`, `lost` and `refusals` were not compared; they pass with the new code.

**Mutations.** 47 faults on scratch copies, built with Clang; each fails at a named check or does not compile, and the same checks pass without it. Three of them survived the first version of the tests: weights of given arrays not checked, weights checked only after the integrals, and the number of the pair factors not checked. The group `refusals` was extended for them.

| Fault | Failed check, error / limit |
| --- | --- |
| Axes $y$ and $z$ of the weights exchanged in the action | action, $3\times10^{12}$ |
| Sites of the dense matrix with $z$ fastest; its weights of $x$ and $y$ exchanged | elements, $8\times10^9$; $2\times10^{10}$ |
| Weights left out before or after the action, on one side of the dense matrix, or on the $x$ axis | action, $5\times10^{15}$; elements, $6\times10^{11}$ |
| Merged term of the sum made 1024 times smaller | elements against $1/r$, S3, 1200 |
| Limit $\frac12$ removed; equality refused; absolute values in both conditions; error not limited, or its equality refused | given weights |
| Ratio without the density; site without its label | ratio and site in the message |
| Range of the products not tested, only for the complete product, or not for the largest weights | given products |
| Weights of given arrays not checked; checked after the integrals only | refusals |
| Later factors without errors; trace, or $\sqrt{\pi/\zeta}$, left out of the norm; norm of one vector only; record of the first term for all | field `interaction` |
| One leg only in the change by the weights; no errors in $M^+$ | field `weights` |
| Products below the range kept | products below the range |
| No allowance for underflow | underflow |
| One division not counted; signed factors or charges in the positive sum | count and size of the bound of the rounding |
| Overlap with the output or the workspace not tested; second interaction accepted; term not checked; values, records or number of the pair factors not checked; empty pair factors accepted (the probe then ended with a memory fault in the original run; the repeat after the review gave a failed check of the refusal); charges that are not finite accepted; axis not named | refusals |
| Basis of the first axis used for all | elements: refused, because the sizes differ |
| Kinetic energy in the dense attraction; size of the pair factors doubled | attraction alone; sizes |
| Interaction, or view of a pair factor, from a temporary | compilation of the probe |

<a id="b-review"></a>
**Review and corrections.** One major finding, four minor ones and two of wording; the table lists the main corrections. Those of wording were the area of the regular weight, which the checker now takes from the amplitudes, and three statements of this record. The major one was reproduced first, with the probe before the correction.

| Fault | Correction | Test |
| --- | --- | --- |
| A dense element was wrong without an error if a product of its factors left the range: for sites so close that $w^3\approx2\times10^{-26}$, binary32 gave 0 in place of 7817.6, and 8192.0 for $w^3\approx10^{-24}$. The attraction and $h$ had the same fault | the evaluation [keeps the range](../design/gausslet-product.md#dense-range), without a refusal of elements inside it | groups `dense` (all types: products completely or partly lost, or too large, in the three cyclic placements for binary32, 64 and 128 and one for MPFR-256, where a second term that is not zero belongs to the last such case only; kinetic energy; an element below and above the range) and `close` (the public request in binary32). Both fail on the code before |
| Weights without an element led to an invalid access | refused | `refusals` |
| Error parts of `PairRecord` outside the sum were not checked | all of them must be finite and nonnegative | `refusals`, 14 cases |
| No test saw $1+\delta^\nu_{\mathcal S}$ in the norms of [`GPB-EQ-106`](../derivations/gausslet/product-basis.md#gpb-eq-106) | none in the module, which was right | `declared`: uncertain overlaps and large traces |
| Uncertainties of the weights, of $T$ and of the last node missing in the oracle of $1/r$ | added; every statement of the table above still holds | `near`, `wide` |
| Found in the judgement: a product of weights equal to the smallest normal number was accepted, but MPFR rounds up to it from just above half of it; a core size below the normal range was accepted in binary32 | both refused; [corrected again](#b-recheck), because this also refused valid input | `products`; `cores` of part A |

In binary64 and binary128 the public path to the major fault is closed, because G1 refuses the pair factors of such sites; given factors showed it in binary32, binary64 and binary128; MPFR was not tried with the old code.

*Unchanged results.* The probes before and after the corrections got the same input from both checkers, GCC Release: 63 runs with binary32, 82 with binary64, 31 with binary128, 28 with MPFR-256, 311 MB in total. All outputs agree in every byte, those of the dense matrices included. The groups `full`, `near`, `distant`, `wide`, `refusals`, `products`, `lost` of the wide types and the four densities were not compared; they pass.
One dense matrix with 729 functions and 95 terms takes less than 0.5 s and is bitwise the same as before.

*Mutations of the corrected code.* The 47 faults of the original table of mutations were repeated, and 21 new ones for the corrections; none belongs to the uncertainty of the oracle of $1/r$. The new ones: dense products in the plain order (in both new groups); numerator formed before the division; exponent of the kinetic energy left out; terms not brought to one exponent; last power in one step; element above the range accepted; empty axis accepted; each of the seven parts of a pair record not checked; the defect of each of the three axes left out of the norm; smallest normal product accepted; core below the normal range, or equal to the smallest number, accepted. All are caught by a named check, but for the empty axis, where the probe ends with a memory fault.

The rows of the plan on pair densities, on the exchange error and on the roundings of the charges belong to part C.

<a id="b-recheck"></a>
**Second check and corrections.** The same reviewer read the corrections and found one major point, two minor ones and one of wording. The major one was reproduced first.

| Fault | Correction | Test |
| --- | --- | --- |
| A dense element lost a term more than $2^{4p}$ times smaller than others that cancel exactly. For the terms $B/64$, $-B/64$, 1.5 with $B=2^{4p+10}$ of $\mathcal V$ the correction above gave zeros in place of 1.5, −3 and 1.5 for $\mathcal V$, the attraction and $h$ (charge 2, the same factors, kinetic part 4.5), in binary32 and binary64 and without an error. The plain operations are right there | a running sum that is normalized after each addition; an operand is left out by a [rule with proof](../design/gausslet-product.md#dense-range) that changes no sum | group `order`; it fails on the code before |
| The smallest normal number was refused as a core size and as a product of weights also where it is exact | accepted where it is [exact or correctly rounded](../design/gausslet-product.md#smallest-normal), in all four types | `products`; `cores` of part A, with a complete plan in binary32 |
| The uncertainty of $T$ was missing in the last node of the oracle of $1/r$ | added; the largest uncertainty stays at 0.00095 (S2) and 0.031 (S3) of its limit | `near`, `wide` |

*Group `order`.* For each of 210 elements (55 in the wide types) the checker constructs its own terms: sums that vanish or leave one bit, followed by terms up to $2^{5p}$ times smaller (at most $2^{100}$ in binary32); ties and their neighbors, with exponents that differ by $p-3$ to $p+3$; signs, zeros, and mantissas next to a power of two; values near one and near $2^{3p}$.
It then carries out the plain operations in the order of the design on integers: each result is exact, then rounded to $p$ bits, to even on a tie. $\mathcal V$, the attraction and $h$ must agree in every bit. Three runs have factors that are powers of two on $y$ and $z$, so that the terms are the constructed ones, and two have random ones. The checker makes sure that every intermediate number of these runs is in the normal range.
The code before the first correction, which used plain operations, passes these runs, so the model of the checker is the plain sequence. In binary32, binary64 and binary128 three more runs put factors, products and elements next to both ends of the range. There at least a quarter of the elements has an intermediate number outside it; each must be the same sequence with unlimited exponents and one more rounding at the end, and is also compared with the exact sum: the error is at most 0.5 of the limit $(K+8)2^{-p}$ of the absolute sum plus the last unit of the range. For MPFR-256 the ends stay with the group `dense`, because the probe needs seconds to read each such number.

*Unchanged results.* The probe before this correction and the new one got the same input from both checkers, GCC Release: 63 runs with binary32, 82 with binary64, 31 with binary128, 28 with MPFR-256. Part A was also compared directly with the probe of commit `075f202`: 47, 63, 19 and 19 runs. All outputs agree in every byte, those of the dense matrices, elements, actions and energies included. The groups not compared are those named above, and `dense`, `order`, `close` and `cores`; they pass.
Both dense matrices of 729 functions with 95 terms, output included, take 1.2 s in place of 1.0 s and are bitwise the same.

*Mutations.* 40 faults were built on scratch copies, all in the changed code or for a changed or new check, those of the first correction included. All are caught by a named check. New for the sum: an operand left out one exponent too early (three types); the sum, or a product, not normalized; a value of exactly $\frac12$ allowed, which makes the rule for leaving out wrong; the smaller operand kept in place of the larger; the term after a vanishing sum lost; terms added in the reverse order; one division by the product of both weights; weights in another order. New for the smallest normal number: refused; what MPFR rounds up to it accepted; gradual underflow not told apart; product or quotient of the core size not tested; single weights not tested.
Two of them survived the first form of the tests, the value $\frac12$ and the single weights; the constructed terms near $2^{3p}$ and one more case of `products` came from that.

**Failures on the way.** Before the review no failure of production against an oracle occurred. Corrected in the checker before it passed: the bound of the omitted sites was too large with 32 sites; a first estimate of the error in $\tau$ from Legendre coefficients was too large by a factor above $10^6$ and was replaced by the second rule; the first declared errors were impossible for a true $P$, which is below $\sqrt{\pi/\zeta}$.

**Runs.** Development host with other load, private image with Ubuntu 26.04, low priority, 16 tests at a time. Selection: `symbolic-product-gausslet` and all `gausslet-product-*`, with the tests that prepare their line data; final code after the [second check](#b-recheck), once in each build. The builds ran next to each other and to other jobs.

| Build | Tests passed | Wall time, s |
| --- | --- | --- |
| GCC Release, all types, `long` | 96 of 96 | 992 |
| GCC Debug with sanitizers, all types, `long` | 78 of 78 | 1030 |
| Clang Release, binary32 and binary64 | 47 of 47 | 29 |
| GCC Debug, binary32 and binary64 | 44 of 44 | 49 |

The core sizes at the end of the range are now a group of their own in part A, because numbers next to $2^{-2^{30}}$ are slow in the probe: `gausslet-product-256-cores` took 57 s in Release and 501 s with sanitizers, `gausslet-product-256-refusals` 79 s and 983 s.

Tests of part B above 10 s in at least one build, in s; a dash where the test is not registered:

| Test | GCC Release | Sanitizers | Clang Release | GCC Debug |
| --- | --- | --- | --- | --- |
| `gausslet-product-256-interaction-elements` | 990 | – | – | – |
| `gausslet-product-256-interaction-actions` | 952 | – | – | – |
| `gausslet-product-113-interaction-elements` | 213 | 651 | – | – |
| `gausslet-product-113-interaction-actions` | 192 | 637 | – | – |
| `gausslet-product-256-interaction-declared` | 64 | 600 | – | – |
| `gausslet-product-53-interaction-wide` | 564 | – | – | – |
| `gausslet-product-53-interaction-near` | 536 | – | – | – |
| `gausslet-product-53-interaction-real` | 134 | 534 | – | – |
| `gausslet-product-256-interaction-dense` | 431 | – | – | – |
| `gausslet-product-256-interaction-products` | 299 | – | – | – |
| `gausslet-product-24-interaction-close` | 3.6 | 165 | 2.6 | 26 |
| `gausslet-product-256-interaction-lost` | 138 | – | – | – |
| `gausslet-product-256-interaction-ratios` | 126 | – | – | – |
| `gausslet-product-113-interaction-objects` | 19 | 120 | – | – |
| `gausslet-product-53-interaction-actions` | 3.6 | 109 | 3.2 | 16 |
| `gausslet-product-256-interaction-objects` | 106 | – | – | – |
| `gausslet-product-53-interaction-elements` | 6.5 | 105 | 5.5 | 23 |
| `gausslet-product-113-interaction-ratios` | 40 | 86 | – | – |
| `gausslet-product-53-interaction-refusals` | 2.2 | 80 | 2.2 | 15 |
| `gausslet-product-24-interaction-objects` | 3.1 | 69 | 2.6 | 12 |
| `gausslet-product-53-interaction-lithium` | 67 | – | – | – |
| `gausslet-product-256-interaction-refusals` | 67 | – | – | – |
| `gausslet-product-53-interaction-objects` | 3.1 | 61 | 2.7 | 11 |
| `gausslet-product-53-interaction-hydrogen` | 54 | – | – | – |
| `gausslet-product-113-interaction-underflow` | 9.1 | 54 | – | – |
| `gausslet-product-53-interaction-constant` | 2.0 | 51 | 1.3 | 9.1 |
| `gausslet-product-113-interaction-refusals` | 11 | 51 | – | – |
| `gausslet-product-256-interaction-order` | 33 | – | – | – |
| `gausslet-product-53-interaction-ratios` | 4.1 | 29 | 3.9 | 9.6 |
| `gausslet-product-113-interaction-declared` | 23 | 28 | – | – |
| `gausslet-product-24-interaction-refusals` | 1.4 | 27 | 1.0 | 5.6 |
| `gausslet-product-24-interaction-ratios` | 3.0 | 27 | 2.3 | 6.0 |
| `gausslet-product-24-interaction-actions` | 1.1 | 25 | 1.2 | 5.2 |
| `gausslet-product-24-interaction-elements` | 2.3 | 25 | 2.3 | 8.2 |
| `gausslet-product-53-interaction-helium` | 24 | – | – | – |
| `gausslet-product-53-interaction-underflow` | 1.2 | 24 | 1.0 | 4.5 |
| `gausslet-product-113-interaction-lost` | 24 | 22 | – | – |
| `gausslet-product-53-interaction-beryllium` | 24 | – | – | – |
| `gausslet-product-24-interaction-underflow` | 1.0 | 22 | 1.0 | 5.3 |
| `gausslet-product-113-interaction-dense` | 20 | 22 | – | – |
| `gausslet-product-53-interaction-declared` | 10 | 21 | 8.2 | 13 |
| `gausslet-product-24-interaction-declared` | 5.4 | 16 | 3.6 | 5.0 |
| `gausslet-product-24-interaction-constant` | 0.8 | 13 | 0.9 | 2.8 |

*MPFR with sanitizers* runs the condition on the weights and the declared errors, by decision 3. The numbers at the end of the range (`products`, `lost`, `dense`) are slow there, and `order` needs a larger basis; they run in Release only, as in part A.

*Not covered by part B:* the error of the diagonal rule, charges of self-consistent orbitals, other banks, the effect of a finer sum on an energy. [`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108) was evaluated for single elements only. When this record was written, on 2026-12-27, the CI had not run this part; for the later runs see [CI](#ci).

<a id="part-c-record"></a>
## Part C record

2026-12-27, AI assistance: Pi, Claude Opus 5.6. The [probe](../../modules/gausslet_product/tests/test_complete.cpp) with the [complete integrals](../../modules/gausslet_product/tests/complete.hpp) prints numbers only; the [checker](../../tools/symbolic/complete_gausslet.py) owns the expected values, the gate and the verdicts. Test code only: no header of the library and no frozen limit was changed. Sets, sizes, tests and own limits are in the [sample](#c-plan).
All results below hold under the five owner decisions named there. Reviewed the same day by Pi, GPT 6.3 Astra; judged and [corrected](#c-review) by Pi, Claude Opus 5.6; checked again and [corrected a second time](#c-recheck) by the same two. All numbers of this record, those of the *finding on the way* and of the comparison of parts A and B excepted, are from the full run after the first corrections. The later ones change tests and records but no measured number: the full run with the final code gives the same eight totals and verdicts in the digits printed here, and its times and counts are entered below.

**Error of the diagonal rule**, [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) for the lowest one-electron orbitals, in mEh. The gate is $|\Delta E_{\rm d}|+U\le0.4$.

| System | $\gamma$ | $\Delta E_{\rm d}$ | Coulomb | Exchange | $U$ | $\lvert\Delta E_{\rm d}\rvert+U$ | Quoted as | With the weights of the farther site | With those of the next site |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| He | 0.28 | $2.25\times10^{-5}$ | $4.50\times10^{-5}$ | $-2.25\times10^{-5}$ | $6.9\times10^{-7}$ | $2.32\times10^{-5}$ | value | −241 | 0.0189 |
| He | 0.35 | $2.11\times10^{-4}$ | $4.22\times10^{-4}$ | $-2.11\times10^{-4}$ | $6.9\times10^{-7}$ | $2.12\times10^{-4}$ | value | −282 | −7.09 |
| H2, 1.4 bohr | 0.28 | $1.04\times10^{-5}$ | $2.08\times10^{-5}$ | $-1.04\times10^{-5}$ | $2.8\times10^{-7}$ | $1.07\times10^{-5}$ | value | −141 | −3.26 |
| H2, 1.4 bohr | 0.35 | $9.89\times10^{-5}$ | $1.98\times10^{-4}$ | $-9.89\times10^{-5}$ | $2.6\times10^{-7}$ | $9.91\times10^{-5}$ | value | −164 | −9.65 |
| Be | 0.28 | $-1.91\times10^{-4}$ | $2.28\times10^{-5}$ | $-2.14\times10^{-4}$ | $2.2\times10^{-5}$ | $2.13\times10^{-4}$ | value | −1290 | 31.8 |
| Be | 0.35 | −0.00136 | $3.93\times10^{-4}$ | −0.00175 | $1.8\times10^{-5}$ | 0.00138 | value | −1522 | 21.1 |
| LiH, 3.015 bohr | 0.28 | $2.33\times10^{-5}$ | $5.73\times10^{-5}$ | $-3.41\times10^{-5}$ | $1.1\times10^{-5}$ | $3.39\times10^{-5}$ | value | −963 | 20.9 |
| LiH, 3.015 bohr | 0.35 | $2.69\times10^{-4}$ | $6.02\times10^{-4}$ | $-3.33\times10^{-4}$ | $8.4\times10^{-6}$ | $2.78\times10^{-4}$ | value | −1134 | 10.3 |

All eight pass the gate, by a factor of 290 or more, and no system is unresolved. The estimated upper magnitude is no guarantee, because the quadrature part of $U$ is empirical. The orbitals are not self-consistent; G3 repeats the measurement with its own.

For Be the total is negative and the largest of all, $1.4\times10^{-3}$ mEh at 0.35. Most of it is the exchange integral of 2s with itself. The prototype had about $3\times10^{-4}$ mEh or less with self-consistent orbitals; the 2s orbital here is that of one electron in the field of the bare nucleus.

**The evaluations**, $(\rho|\rho)$ with $\rho=\sum_af_a^2$ and $(ab|ab)$, orbitals numbered from 1. Parts of $U$ in mEh, before the factors of [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009).

| System, $\gamma$ | Integral | Complete, hartree | Diagonal less complete, mEh | $U$ | Cuts | Quadrature | Arithmetic | Integrals and weights | Action |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| He, 0.28 | $(\rho\vert\rho)$ | 1.249971426738 | $2.25\times10^{-5}$ | $6.9\times10^{-7}$ | $1.4\times10^{-7}$ | $1.1\times10^{-7}$ | $2.3\times10^{-8}$ | $4.1\times10^{-7}$ | $5.0\times10^{-10}$ |
| He, 0.35 | $(\rho\vert\rho)$ | 1.249878777376 | $2.11\times10^{-4}$ | $6.9\times10^{-7}$ | $1.4\times10^{-7}$ | $1.1\times10^{-7}$ | $1.9\times10^{-8}$ | $4.2\times10^{-7}$ | $3.9\times10^{-10}$ |
| H2, 0.28 | $(\rho\vert\rho)$ | 0.780872168861 | $1.04\times10^{-5}$ | $2.8\times10^{-7}$ | $8.8\times10^{-8}$ | $6.8\times10^{-8}$ | $1.3\times10^{-8}$ | $1.1\times10^{-7}$ | $5.5\times10^{-10}$ |
| H2, 0.35 | $(\rho\vert\rho)$ | 0.780838429927 | $9.89\times10^{-5}$ | $2.6\times10^{-7}$ | $8.8\times10^{-8}$ | $6.8\times10^{-8}$ | $1.1\times10^{-8}$ | $9.0\times10^{-8}$ | $4.3\times10^{-10}$ |
| Be, 0.28 | $(\rho\vert\rho)$ | 4.780394137793 | $1.14\times10^{-5}$ | $7.2\times10^{-6}$ | $8.5\times10^{-7}$ | $4.2\times10^{-7}$ | $9.8\times10^{-8}$ | $5.9\times10^{-6}$ | $2.2\times10^{-9}$ |
| Be, 0.28 | $(11\vert11)$ | 2.499940802075 | $4.74\times10^{-5}$ | $5.4\times10^{-6}$ | $2.8\times10^{-7}$ | $2.2\times10^{-7}$ | $5.1\times10^{-8}$ | $4.8\times10^{-6}$ | $1.2\times10^{-9}$ |
| Be, 0.28 | $(12\vert12)$ | 0.087788943771 | $-2.24\times10^{-5}$ | $7.0\times10^{-7}$ | $2.0\times10^{-7}$ | $2.2\times10^{-8}$ | $5.1\times10^{-9}$ | $4.8\times10^{-7}$ | $1.1\times10^{-10}$ |
| Be, 0.28 | $(22\vert22)$ | 0.601519766789 | $2.11\times10^{-4}$ | $3.1\times10^{-7}$ | $1.4\times10^{-7}$ | $5.3\times10^{-8}$ | $1.2\times10^{-8}$ | $1.0\times10^{-7}$ | $2.8\times10^{-10}$ |
| Be, 0.35 | $(\rho\vert\rho)$ | 4.779755581611 | $1.96\times10^{-4}$ | $6.1\times10^{-6}$ | $8.5\times10^{-7}$ | $4.2\times10^{-7}$ | $8.1\times10^{-8}$ | $4.8\times10^{-6}$ | $1.7\times10^{-9}$ |
| Be, 0.35 | $(11\vert11)$ | 2.499745488616 | $4.55\times10^{-4}$ | $4.4\times10^{-6}$ | $2.8\times10^{-7}$ | $2.2\times10^{-7}$ | $4.2\times10^{-8}$ | $3.9\times10^{-6}$ | $8.9\times10^{-10}$ |
| Be, 0.35 | $(12\vert12)$ | 0.087778457502 | $-1.85\times10^{-4}$ | $6.1\times10^{-7}$ | $2.0\times10^{-7}$ | $2.2\times10^{-8}$ | $4.2\times10^{-9}$ | $3.8\times10^{-7}$ | $8.7\times10^{-11}$ |
| Be, 0.35 | $(22\vert22)$ | 0.601366899342 | 0.00167 | $2.9\times10^{-7}$ | $1.4\times10^{-7}$ | $5.3\times10^{-8}$ | $1.0\times10^{-8}$ | $8.3\times10^{-8}$ | $2.2\times10^{-10}$ |
| LiH, 0.28 | $(\rho\vert\rho)$ | 3.645395853193 | $2.87\times10^{-5}$ | $3.6\times10^{-6}$ | $6.1\times10^{-7}$ | $3.2\times10^{-7}$ | $7.2\times10^{-8}$ | $2.6\times10^{-6}$ | $3.0\times10^{-9}$ |
| LiH, 0.28 | $(11\vert11)$ | 1.874596826041 | $2.63\times10^{-5}$ | $2.7\times10^{-6}$ | $2.1\times10^{-7}$ | $1.6\times10^{-7}$ | $3.7\times10^{-8}$ | $2.3\times10^{-6}$ | $1.5\times10^{-9}$ |
| LiH, 0.28 | $(12\vert12)$ | 0.036208200647 | $-1.78\times10^{-6}$ | $2.4\times10^{-7}$ | $1.4\times10^{-7}$ | $1.0\times10^{-8}$ | $2.3\times10^{-9}$ | $8.7\times10^{-8}$ | $9.4\times10^{-11}$ |
| LiH, 0.28 | $(22\vert22)$ | 0.628489435787 | $1.13\times10^{-5}$ | $2.5\times10^{-7}$ | $9.5\times10^{-8}$ | $5.5\times10^{-8}$ | $1.2\times10^{-8}$ | $8.4\times10^{-8}$ | $5.1\times10^{-10}$ |
| LiH, 0.35 | $(\rho\vert\rho)$ | 3.645180340774 | $3.01\times10^{-4}$ | $2.9\times10^{-6}$ | $6.1\times10^{-7}$ | $3.2\times10^{-7}$ | $5.9\times10^{-8}$ | $1.9\times10^{-6}$ | $2.2\times10^{-9}$ |
| LiH, 0.35 | $(11\vert11)$ | 1.874472809252 | $2.57\times10^{-4}$ | $2.1\times10^{-6}$ | $2.1\times10^{-7}$ | $1.6\times10^{-7}$ | $3.1\times10^{-8}$ | $1.7\times10^{-6}$ | $1.1\times10^{-9}$ |
| LiH, 0.35 | $(12\vert12)$ | 0.036203387263 | $-1.50\times10^{-5}$ | $2.2\times10^{-7}$ | $1.4\times10^{-7}$ | $1.0\times10^{-8}$ | $1.9\times10^{-9}$ | $6.3\times10^{-8}$ | $7.1\times10^{-11}$ |
| LiH, 0.35 | $(22\vert22)$ | 0.628468826058 | $1.06\times10^{-4}$ | $2.2\times10^{-7}$ | $9.5\times10^{-8}$ | $5.5\times10^{-8}$ | $1.0\times10^{-8}$ | $6.1\times10^{-8}$ | $3.8\times10^{-10}$ |

- *Quadrature.* The three runs agree within $4\times10^{-15}$ hartree in every evaluation. This part of $U$ is therefore the fixed allowance $6\theta I^+$.
- *Independent evaluation.* All 95 terms of all three runs agree with the [samples of the density](#c-samples) within 0.0049 of the limit, and the 20 integrals from the samples alone with those of rule (a) within $1.4\times10^{-11}$ mEh. In the total of a system all limits together are at most $2.6\times10^{-8}$ mEh, and at most about $8\times10^{-4}$ of the error that is measured (LiH at 0.28).
- *Lost charge:* at most $10^{-11}$. It enters no number.
- *Analytic side* (item 5). The complete self-repulsion of 1s less $\frac58Z$ is −0.0286 mEh for He at 0.28 and −0.1212 mEh at 0.35, for the 1s orbital of Be −0.0592 and −0.2545 mEh. This is 560 to 1270 times the error of the diagonal rule for the same integral. It is a combined diagnostic of basis, orbital, kernel (stored sum against $1/r$) and arithmetic, and no measured share of the basis. That the basis dominates is plausible, but was not shown by a separation. The change of the kernel belongs to the [rest](gausslet-integrals.md#attribution), which G3 measures.
- *Wrong weights.* For He at 0.28 the weights of the next site change the error to 0.019 mEh only, below the gate, as the pilot had found, but this is 27000 times $U$ away from the right value. With those of the site farther from the nucleus every total exceeds the gate by a factor above 350.

**The reference itself.** Largest ratio of an error to its limit.

| Check | Result |
| --- | --- |
| Item 1, S and G, 71631 integrals each: rule (a), fine; (b) | $3.9\times10^{-7}$; $1.9\times10^{-7}$ of $\theta_1$; largest differences $4\times10^{-14}$ hartree |
| – uncertainty of the panels | 0.0101 of a quarter of $\theta_1$ ($2.4\times10^{-10}$ hartree, nearly all of it the bound of the omitted sites) |
| – error shared by the three rules | $1.9\times10^{-5}$ of the own limit |
| Item 2, 12 axes, 10 exponents, 20 to 22 elements, 2433 in all: rule (a), coarse; (a), fine; (b) | $7.8\times10^{-5}$; $6.3\times10^{-5}$; 0.0101 of $\theta$ |
| – exponents for which two rules find the largest element at two places | 13 of 20 for H2 on $z$, none elsewhere |
| – uncertainty of the panels; shared error | 0.0051 of a quarter of $\theta$; 0.0070 of the own limit |
| Map, 68792 outer and 28555 inner nodes: $u$; density; place of the inner nodes | $3.4\times10^{-14}$; $2.2\times10^{-9}$; $3.1\times10^{-15}$ of $2^{-60}$ |
| Exponents and weights of the sum; $rS(r)$ against 1 | 0.28; 0.999, because the alias bound is reached |
| Terms against the independent evaluation at full size; charge | 0.0049; 0.0018 |
| The same on small sets, 95 terms: against products of axes; even densities | 0.0014; $3.3\times10^{-4}$ |
| Errors of the factors of $I^+$ against its reserve of $2^{-20}$, 20 integrals ([second correction](#c-recheck), on the records of the full run after the first corrections) | 0.0080 |
| Contraction against products of axes, each of 95 terms, S; G | 0.026; 0.013 |
| Folded against complete arrays, 95 terms: integral; $I^+$; charge | $1.6\times10^{-4}$; $9.4\times10^{-4}$; $1.9\times10^{-7}$ |
| Severe cuts: change / [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113), S; G | 0.276; 0.253. One leg cut and the other not, both ways: 0.18 to 0.26. A cut at 3 raises the norm of an orbital by up to 24 % |
| Norms of the omitted amplitudes; norm of the amplitudes; charge of a small pair density | $2.0\times10^{-10}$; 0.0085; $8.8\times10^{-4}$ |
| Charge of the absolute amplitudes of two functions | 0.0077 |
| Charge of the density at full size | 0.12 |
| Roundings of the charges on one site, sum of two squares | the error is 13.7 roundings; counted are 15, with the charge on one leg only it would be 13. For a single product no error above the smaller count was found, because the count has a reserve |
| Diagonal rule against stored panels, given factors; factors of production | $1.5\times10^{-6}$; $5.3\times10^{-5}$ |
| [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) from one density against all $(aa\vert bb)$ and $(ab\vert ab)$ | $7.0\times10^{-4}$ |

**Two electrons** (item 3). He with 125 functions in all pairs, lowest singlet: 426.555601 hartree with the diagonal rule and 426.565986 with the complete integrals, difference −10.4 mEh; residuals below $10^{-8}$ hartree, both quadratures equal in all printed digits. The set spans a tiny box, hence the high energy. The number shows only that both Hamiltonians can be compared for a correlated state.

<a id="c-time"></a>
**Time and memory.** GCC Release, one thread for each `share` test, 16 tests at a time, host with other load (32 cores with 64 threads, load average about 30). Final code, times of the whole tests. At most 0.86 GiB for one test of `share`.

| Evaluation | Rule (a), both sizes, diagonal rule, s | Rule (b), s | $I^+$ and independent evaluation, s |
| --- | --- | --- | --- |
| He, 0.28 | 350 | 243 | 266 |
| He, 0.35 | 250 | 208 | 198 |
| H2, 0.28 | 606 | 505 | 462 |
| H2, 0.35 | 448 | 409 | 295 |
| Be, 0.28 | 476 to 500 | 324 to 344 | 410 to 441 |
| Be, 0.35 | 338 to 372 | 255 to 272 | 265 to 291 |
| LiH, 0.28 | 749 to 790 | 599 to 623 | 668 to 697 |
| LiH, 0.35 | 484 to 562 | 437 to 483 | 350 to 422 |

*A finding on the way* (first implementation). The pilot had measured 1220 s for the summed density of LiH at 0.28 with all three runs in one process, next to checker processes that use little memory. With 16 such tests at a time and more load from other jobs all four integrals of LiH at 0.28 reached the limit of 1740 s and were reported as **unresolved**, H2 took 1591 s and Be up to 1268 s. The contraction was limited by the memory: 16 copies of it took 4.6 s for each term of LiH, against 2.9 s with larger blocks. Larger blocks and one process for each rule solved this. Sizes, cuts and limits are the same. For He at 0.35, which was compared, the complete integrals before and after agree in the 16 printed digits.

**Parts A and B are unchanged.** The solver for the lowest roots moved from the probe of parts A and B to a [header](../../modules/gausslet_product/tests/solver.hpp) that both probes use. The probes before and after got the same input from both checkers: with GCC Release 178 runs with binary32 and 64, 48 with binary128 and 47 with MPFR-256, 359 MB; with Clang Release 168 runs with binary32 and 64, 302 MB. These are all tests `gausslet-product-*` with a precision in their name. All outputs agree in every byte.

**Mutations.** 113 faults on scratch copies of the final code, built with GCC and `-O2`: those of the first implementation, as far as their code still exists, and new ones for each correction. All but one are caught. A run stops at its first failing check, which is named here; without another name it belongs to the default tests `small` and `rules`.

| Fault | Failed check, error / limit |
| --- | --- |
| Factor $e^{-\lvert\mathbf m-\mathbf m'\rvert^2/(4\rho_s^2)}$ missing | contraction against products of axes, $1.5\times10^{13}$; with that check switched off the charge of the pair density, $1.4\times10^{12}$ |
| Loss counted on the second leg only; on the first only; $S(0)\Lambda\Lambda$ left out | [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) on made-up numbers, at least $5\times10^{11}$; the two legs also by the change by a cut, see [above](#c-traps) |
| $\Lambda'$ omitted; its sum wrong | change by a cut, 1.37; own sum of the omitted pairs |
| One result of the fine rule (a) changed by $2^{-20}$ on the diagonal | item 1, 378 (set S) |
| Roundings of the charge counted on one leg | count; with the counts switched off the actual error on one site, 1.05 |
| Exchange with the sign of the Coulomb part, for one or two orbitals; its factor for $a<b$ halved | assembly on made-up numbers |
| Weights of a neighboring site | the table above |
| *Contraction:* $P^x$ and $P^y$ exchanged, $P^x$ on both axes, amplitudes of two axes exchanged | `contraction-g`: the first ends the probe with a memory fault, the others 21 (in the first term, where the factors are nearly equal) and $1.2\times10^{19}$ |
| Slices above the diagonal counted once, or twice for two densities; two densities taken as one; last block left out; zeros skipped too early at either end; slices shifted | contraction, at least $2\times10^{10}$ |
| Zero ranges of a sharp factor too narrow, or written to the wrong rows | `contraction-s`, at least $5\times10^{11}$ |
| *Folding:* first column doubled, difference in place of the sum, wrong number of copies, wrong row, odd in place of even | term of $I^+$ too large; folded against complete arrays, at least $1.3\times10^{11}$ |
| *Density:* one half space only; the two orbitals not exchanged; last pair at the cut lost | contraction, at least $4\times10^9$; charge, $5\times10^{10}$ |
| *$I^+$:* signed values; every term too small, or a common factor $1+2^{-26}$ in the density | domain and size of the terms; sum over the terms; contraction, $4.7\times10^5$ |
| *Shared by all runs, small sets:* height of the primitive, or primitive width, wrong by $2^{-40}$ | independent evaluation, 11; the width also in item 2, 31 of the own limit for a common error |
| *Shared by all runs, only at the size of the measurement* (hydrogen with $\gamma=0.5$, cut at 80): factor $1+2^{-26}$ in every contraction; only in those of sharp Gaussians; $1+2^{-27}$ in the density | independent evaluation, $1.6\times10^4$; the same; charge, 8200 |
| the same factor on the printed integrals only; terms of $I^+$ too small | sum over the terms, $2.6\times10^5$ and more |
| Amplitudes shifted or cut too early; volume of a product; a term of the sum lost; weight of the neighboring term; amplitudes in binary32 | norms, independent evaluation, own value, sum over the terms, contraction, at least $6\times10^4$ |
| Core of the map wrong by $2^{-40}$; offset of the map lost | map at the nodes, $3\times10^6$; `nodes` of H2 and LiH, $10^{19}$ |
| Place, or density, of the inner nodes wrong | place of the inner nodes, $7\times10^5$; independent evaluation, $9\times10^5$ |
| *The fault of the pilot's checker:* a tiny interval next to a nucleus left out by the panels | common error in item 2, 13. All three rules stay within 0.06 of $\theta$, so only the own limit sees it |
| *One rule:* weight, window, Legendre nodes, neighboring node, next Gaussian | independent evaluation, elements, place of the largest element, or a refusal |
| Low parts of the positions left out | difference of two positions |
| *Pointers:* a row without a value used; products without an element used; the old order of the offsets | range of a subscript (with the assertions of the C++ library, as in the Debug builds); test of the rows |
| *Item 2:* largest elements that differ between the rules not compared; largest element only taken from its expected place; diagonal shifted | number of comparisons; place of the largest element |
| *Independent evaluation itself:* weight of its nodes; too short a range of the scaled distance | against products of axes, $9\times10^4$ and $1.1\times10^7$ |
| *Sum:* all weights, or all exponents, wrong by $2^{-40}$; mean exponent of the merged term | `nodes`: own exponents and weights, 1024 and more |
| *Cuts:* kept or omitted amplitudes of one factor only; order of the axes; an axis of the kinetic form | norms of the omitted amplitudes, at least 2000; action of production |
| *Diagonal rule:* one density on both legs; wrong product of orbitals; allowance for underflow lost; a lost charge accepted; half the bound | diagonal rule against stored panels; tests on one site |
| *Verdict:* gate as a binary number, without $U$, with a sign, or not tested; value always quoted; missing or infinite parts accepted; other orbitals accepted; wrong weights not tested | made-up numbers |
| *Records:* question, programs, run or digest not compared; a number that is none, or a name twice, accepted; late writer; old records kept; limits of time and memory, or their type, not tested | made-up records |
| *Answers:* a field twice, unknown, zero, negative, or with a wrong volume or sum of pairs accepted | changed answers |
| *Second correction* | [below](#c-recheck) |
| *End:* a test left after its commands; half of the comparisons; a part without its end | parts and numbers of comparisons |

One fault is **not** seen: *a parity in the folding* is equivalent, because the number of primitives is always odd. No test can show three corrections by their effect: the last inner product in the action allowance and the kinetic form in binary128 change the numbers by less than any limit, and that a record is written in one step matters only if a process is stopped while it writes.

**Failures on the way.**

- *The set G of the pilot could not see an exchange of $P^x$ and $P^y$:* the two distances of its nuclei on $x$ and $y$ were equal. A mutation showed it. G has another nucleus now, and `contraction-g` another number of sites on each axis. The sets S2 and S3 of [part B](#b-plan) have the same two distances. There the axes have 3 and 4 sites, which an exchange cannot hide, and part B has its own mutations of the axes.
- The checker's own rule in binary64 was wrong by $10^{-10}$ at first, because its nodes were made with 53 bits. Both rules agreed with each other, so the fault had to be in the checker.
- The numbers for the test on one site were found by a search and are constants now, because the search took a minute.
- With sanitizers the test `gausslet-product-256-refusals` of part A, whose code did not change, ran into its limit of 1800 s once, next to 32 other processes; repeated with less load it passed after 1487 s. In the record of [part B](#b-recheck) it took 983 s.
- *After the review.* A first form of the independent evaluation used the nodes in $u$ for all Gaussians and was wrong by $5\times10^{-7}$ of a term from exponents near 300 on, because a Gaussian gets narrower in $u$ away from a nucleus; hence the steps in the scaled distance. The own exponents of the sum first missed their limit by a factor of two, because G1 lowers the step by a reserve that the checker did not allow for. Two runs in Release were stopped: `small` took 33 s with sanitizers, and `rules` was split off; and the checker counted the roundings of H2 and LiH without the folding, so that their evaluations, which were right, failed.

**Runs.** Private image with Ubuntu 26.04, low priority. Final code on top of the merged main branch, run by the orchestrating agent (Claude Opus 5.6) once in each build. In the build with sanitizers `small`, `rules` and `rule` first failed after 0.3 s, because the checker was changed for the [last finding](#c-recheck) while the tests ran; they were repeated with the final checker, in the other two short builds too.

| Build | `gausslet-complete-*` | `gausslet-product-*` and `symbolic-product-gausslet` |
| --- | --- | --- |
| GCC Release, binary128, `long` | 104 of 104, 4394 s | 96 of 96, 979 s |
| GCC Debug with sanitizers, `long` | 5 of 5, `small` 22 s, `rules` 13 s, `rule` 74 s | 78 of 78, 1239 s |
| Clang Release | 5 of 5, `small` 3.7 s, `rules` 1.5 s, `rule` 4.8 s | 47 of 47 |
| GCC Debug | 5 of 5, `small` 8.0 s, `rules` 3.2 s, `rule` 18 s | 44 of 44 |

The numbers contain the test that prepares the line data. In Release, in s: `small` 5.9, `rules` 2.4, `rule` 5.3, `two` 93, `contraction-s` and `-g` 112 and 140, `cuts-s` and `-g` 53 and 65, `pairs-s` and `-g` 61 and 63, `nodes` 4 to 13, `total` below 1; with 4 processes each `panels-s-0` 971, `panels-g` 1316 to 1328 and `sample` 320 to 560. All tests stay below 30 minutes and 2 GiB, and the default tests below 30 s in every build. In the full run after the first corrections about 847000 comparisons with a numerical limit were made and counted; tests of another kind, such as refusals, are not in this number.

<a id="c-review"></a>
**Review and corrections.** The review (GPT 6.3 Astra, 2026-12-27: 4 major and 4 minor findings, REJECT) and the judgement found no error in a number of the measurement. The tests could have missed one. All findings were applied:

- *Pointers.* Two loops formed pointers outside their arrays without using them there. This is undefined, and the sanitizers do not see it. The results are the same in the printed digits.
- *Records.* Records of He at 0.35 were accepted as those of He at 0.28 and gave a value; missing fields and records of another axis were accepted. See [records](#c-records).
- *Item 2.* The largest element was not compared if two rules found it at two places, which for H2 on $z$ is a rounding between two equal nuclei. Now all rules are compared at the largest elements of all rules and at 20 different places.
- *$I^+$.* The factor 1.03 was no upper value, see [point 2](#c-traps).
- *Kinetic form of the cuts.* It is compared with the action of production; for one nucleus also with the virial theorem.
- *Shared errors.* A common factor of $1+2^{-26}$ on all results of full size passed every test, although it changes the error of LiH at 0.28 from $2.3\times10^{-5}$ to $-4.7\times10^{-5}$ mEh. This was the most serious gap. The [independent evaluation](#c-samples) closes it. The exponents and weights of the sum have an own check.
- *Minor.* The gate is a fraction (as a binary number it was $2\times10^{-20}$ hartree too wide); comparisons are counted and `total` needs all other tests; two roundings were in no part of $U$; statements of this document.

*Changed numbers.* $I^+$ is 2.9 % smaller, because the factor 1.03 is gone, and with it the parts for quadrature and arithmetic. $U$ falls by at most 0.9 % (H2), for LiH at 0.28 from $1.064\times10^{-5}$ to $1.061\times10^{-5}$ mEh. It stays a value: half of the error is $1.164\times10^{-5}$ mEh. No error of the diagonal rule changes in the digits given here, no size, cut or frozen limit was changed, and no verdict.

<a id="c-recheck"></a>
**Second check and corrections.** The check of the corrections (GPT 6.3 Astra, 2026-12-27: 2 major and 5 minor findings, REJECT) confirmed the results and found gaps in the tests again. Judged and corrected by Pi, Claude Opus 5.6:

- *Data without a completed test (major).* `share` and `panels` wrote their data before their last checks, and the readers did not ask whether the test had passed. Without the completion of one evaluation H2 at 0.28 was still quoted as a value. Data and completion are now [one record](#c-records), written after all checks.
- *Item 2 without a comparison (major).* The expected number of comparisons came from the selection of the terms itself, so that an empty selection passed. The selection must now be the ten terms of the plan. The same rule was applied everywhere else: distinct axes, inner nodes of all exponents, number of the cuts, tests that a total needs, and no part may end without a comparison unless it is named.
- *Probe.* The samples could ask for an amplitude beyond the stored ones, and orbitals of an earlier plan stayed. No registered test did either. Both are refused or excluded now, as is an empty grid.
- *Fields, limits.* The named fields of the evaluations and the results of `site` and `two` go through one test of names, numbers and kinds; whole numbers must not be negative. Time and memory are compared before rounding.
- *$I^+$.* The argument for the reserve $2^{-20}$ is a check now; the errors need at most 0.0080 of it.
- *Statements* of this document on the samples, the memory and the records.

A last check (GPT 6.3 Astra, the same day, ACCEPT WITH MINOR CHANGES) found both major findings resolved. `nodes` counted the comparisons of the runs that were made, and not the runs: with two of the three rules left out it passed. It now requires every distinct axis, each of the three rules and the four largest of the ten terms.
- *Third process for each integral:* the finding that it lacked the owner's consent is settled by the owner decision in the [plan](#c-plan).

With the records of the full run after the first corrections the checker gives the same printed results for all eight totals and both sets of item 1.
The code of the second correction ran the default tests in all four builds (`rules` 1.5 to 15 s, `small` at most 25 s, `rule` 81 s with sanitizers) and in Release the complete chain of `total-he-035` with its 20 prerequisites: 21 of 21, 1675 s next to other load (load average up to 49), the longest test `panels-g-2` with 1413 s, at most 0.37 GiB. Its 331 printed lines of results are those of that full run, except for the new checks.

*Mutations of the second correction:* 38 new ones, all caught, among them: completion, data, limits or question not tested by the reader; an earlier record kept; data written although a part is missing; limits after rounding; empty selection, one switch, one side or one end missing; elements, inner nodes or cuts left out; kinds and signs of fields; old orbitals; too long a cut; floor, relative part, one axis or roundings left out of the argument for $I^+$. Of the earlier ones 33 of the checker and the 5 at the size of the measurement were repeated and are caught.

*Not covered by part C:* self-consistent orbitals (G3); nuclei off the sites; other banks; the effect of a finer sum on the difference, since both sides have the same kernel. The $\theta$ sample covers 20 elements for each of 10 exponents, not all. The measurements ran with GCC in binary64 with binary128 only. When this record was written, on 2026-12-27, the CI had not run this part. It has since run the short tests; the measurements never run there, see [CI](#ci).

<a id="part-d-record"></a>
## Part D record

2026-12-27, AI assistance: Pi, Claude Opus 5.6. Implemented and measured; a [review](#d-review) and a [second look](#d-second) each rejected the form before; this record has the state after the second corrections. Results that these cannot change (promotion rows, comparison of parts A and B) are from the earlier runs. The [plan](#d-plan) was entered before the runs of the promotion rows; added to it later were only the comparison with the numbers of functions of part A, the number of the damaged data sets and results, and the labels of some tests. The [probe](../../modules/gausslet_product/tests/test_export.cpp) prints numbers only; the [checker of the export](../../tools/symbolic/export_gausslet.py) and the [checker of the rows](../../tools/symbolic/promote_gausslet.py) own all expected values, limits and outcomes. No header of G1 and no frozen limit was changed.

**Rebuild.** For all 15 data sets with declared arrays, in all four types, and for those with real integrals, the factors rebuilt in the process without a line give the same operators, matrices, bounds and error fields as the originals, in every bit. In each type 1749 members of the 15 sets have the planned name and number of words, and 180 results agree.
An outside reader who uses only the exported arrays and conventions finds the same operators (largest error / bound of the rounding, declared arrays):

| Formed by own loops from the data | binary32 | binary64 | binary128 | MPFR-256 |
| --- | --- | --- | --- | --- |
| One-body matrix; attraction | 0.21; 0.2 | 0.22; 0.17 | 0.2; 0.18 | 0.28; 0.18 |
| Action of $h$ | 0.078 | 0.064 | 0.07 | 0.092 |
| Interaction matrix | 0.34 | 0.31 | 0.32 | 0.35 |
| Action of $\mathcal V$ | 0.061 | 0.097 | 0.086 | 0.081 |

**Damaged data.** All 1168 have the planned outcome in all four types, and each of the 135 members was damaged at least once. For the 174 that are refused for a length no single allocation before the refusal exceeded 1 KiB.
*Same operators under other numbers:* another name of the bank, larger bounds and budgets of the caller, a larger domain, a larger radius of a site, another halo, and numbers of the records within their ranges leave every result as it was. These are the numbers that the reader cannot judge, see the [table](../design/gausslet-product.md#checks).

**Requests at the ends.** All 20, 19, 8 and 5 requests of `export-extremes` in binary32, binary64, binary128 and MPFR-256 are exported and rebuilt with the same bits. At $2^{21}$ bohr all three sites have one position in binary32, at $2^{20}$ two.
With a range of $2^{4000000}$ bohr in MPFR-256 the nodes of the sum have the labels $-1065057$ to $-1065055$.
In addition random sweeps, new ones with the final code of the rebuild, made 2262 data sets (1070, 835, 277 and 80 in the four types) from accepted requests: one to four nuclei, up to $2^{23}$ bohr from the origin, ties of the merging, sites with labels up to 32, strength $10^{-4}$ to 3, spacing 0.125 to 2000 bohr, accuracies of 1 to 100 bits, ranges of the sum drawn up to $2^{49}$, $2^{499}$, $2^{8149}$ and about $2^{5\times10^8}$ bohr (limits of the sample, not the largest accepted ranges), and in binary32 and binary64 also the bank W432. The largest label was 250720084; 47 of the sets in MPFR-256 had labels beyond $2^{20}$. Four more sets asked for the largest number of additional nodes of rule V, 4096, with windows up to 4110. Of these completed cases none was refused, and none gave another result. Two more processes of the sweep in MPFR-256 reached their time limit inside one large request each and have **no result**; they are not in the 2262, and nothing follows from them. The sweeps are not registered and are apart from the requests of `export-extremes`.

<a id="d-rows"></a>
**Rows of the promotion table**, binary64, GCC Release, all numbers with every uncertainty of the [plan](#d-plan) added.

| Row, limit | System | W652 | Part of the limit | Prototype | W432, information only | Part of the limit |
| --- | --- | --- | --- | --- | --- | --- |
| Cusp coefficient, 0.020 | $Z=4$ | 0.01792 | 0.90 | 0.01787 | 0.796 | 39.8, **not met** |
| Margin 10 to 20, 0.02 mEh | $Z=1$ | $3.3\times10^{-5}$ | 0.0016 | below $10^{-4}$ | $3.7\times10^{-5}$ | 0.0018 |
| | $Z=4$ | $7.3\times10^{-4}$ | 0.037 | below $10^{-4}$ | $7.6\times10^{-4}$ | 0.038 |
| | $Z=1,1$, $R=2$ | $5.3\times10^{-5}$ | 0.0026 | below $10^{-4}$ | $5.6\times10^{-5}$ | 0.0028 |
| $\ell=3$ against 10, 0.02 mEh | $Z=1$ | 0.00127 | 0.063 | 0.0012 | 0.0575 | 2.9, **not met** |
| | $Z=4$ | 0.00930 | 0.47 | 0.0086 | 0.291 | 14.6, **not met** |
| | $Z=1,1$, $R=2$ | 0.00160 | 0.080 | 0.0016 | 0.0587 | 2.9, **not met** |
| Functions for LiH, $1.5\times10^5$ | $41\times41\times76$ | 127756 | 0.85 | 127756 | the same | 0.85 |
| Basis and box, one electron, 0.4 mEh | $Z=4$ | 0.1474 | 0.37 | 0.146 | 6.39 | 16.0, **not met** |

*The candidate meets every row of G2. This promotes nothing:* one electron says nothing about valence shells, the closed shells belong to G3, and a default needs an owner decision.

- *Against the prototype.* The margin row at $Z=4$ is above the "below $10^{-4}$ mEh" of the prototype, because it contains the uncertainties and the effect of the sum. The change itself is $-4.6\times10^{-12}$ mEh. For $\ell$ the changes alone are $-0.00125$, $-0.00858$ and $-0.00155$ mEh, as in the prototype. Nothing was adjusted.
- *Finer sum.* It lowers every energy by almost the same amount: $4.0\times10^{-7}$ mEh for $Z=1$, $1.02\times10^{-4}$ for $Z=4$ and $5.3\times10^{-7}$ for $Z=1,1$. For $Z=4$ this is the size of $Z^4/\tau_+^2$, the term of the omitted large nodes in [`GPB-EQ-104`](../derivations/gausslet/product-basis.md#gpb-eq-104). It changes $C$ from 0.01789 of [part A](#part-a-record) to 0.01792.
- *W432.* The errors at the point are 0.358 ($Z=1$), 6.10 ($Z=4$) and 0.397 mEh ($Z=1,1$), 41 to 45 times those of W652 with the same functions. All its energies are above their floors, so this is a basis error. It fails the rows for the cusp, $\ell$ and the basis; only the margin and the number of functions are met.

| Box, stored sum | $N$ | Error W652, mEh | $u_E$, mEh | Error W432, mEh |
| --- | --- | --- | --- | --- |
| $Z=1$: point; margin; spacing | 35937; 59319; 50653 | 0.007893; 0.007885; 0.006648 | $5.4\times10^{-6}$; $6.6\times10^{-6}$; $6.4\times10^{-6}$ | 0.3582; 0.3582; 0.3007 |
| $Z=4$ | 79507; 117649; 103823 | 0.13699; 0.13699; 0.12840 | $1.2\times10^{-4}$; $1.4\times10^{-4}$; $1.3\times10^{-4}$ | 6.100; 6.100; 5.810 |
| $Z=1,1$, $R=2$ | 72963; 120159; 97199 | 0.009695; 0.009695; 0.008145 | $1.1\times10^{-5}$; $1.4\times10^{-5}$; $1.3\times10^{-5}$ | 0.3975; 0.3975; 0.3389 |

**Parts A and B are unchanged.** The headers of the factors, fields and dense matrices were divided into smaller functions. The probes from before and after got the same input from both checkers: 168 runs with Clang and 273 with GCC Release, in all types and all tests `gausslet-product-*` of A and B with a precision in their name, 661 MB in total. All outputs agree in every byte. The probe of part C was built again; its default tests pass.

**Mutations** on scratch copies, final code of the rebuild and the export: 315 of 320 faults caught.

| Faults | Number | Failed check |
| --- | --- | --- |
| Each condition of the rebuild and of the export left out, one at a time, also the parts of combined conditions | 207 | `export-refusals`, `export-requests`; for the limits that keep valid data `export-extremes` |
| Each statement of the export that fills a member left out | 24 | `export-rebuild` |
| Members exchanged or wrong; interaction, request, projections or charges of the rebuild wrong; copies before the lengths; prefix or kind of a refusal; assignment; tolerances, floors of the scale and goals; the older headers | 53 | `export-rebuild`, `export-refusals`, `export-objects`, `export-extremes` |
| Labels, length of the metric, steps, windows, interval counts, local nodes, parts that are zero: a limit left out, too strict or moved by one | 36 | `export-refusals`; four of them in binary128 only, where the declared steps are finer |

The five that pass are four different faults. Three leave out a guard that others cover: a center exists before it is read; the row of the metric has the length that was compared before; at least one node of rule V is left by the number of terms. The fourth lets an infinite number equal another one, which no consistent record can produce in the types of the tests.
The limit of $2^{20}$ terms is caught by a run that is not registered, because its data have $2^{20}+1$ terms.
*Checkers:* 26 cut replies (a result empty, dropped, shorter, or with a wrong number of words, on both sides) all fail. Of the rows of the promotion table 28 faults of the formulas and 9 of the runs are caught; since the review the numbers of functions of the boxes `margin` and `spacing` are fixed as well.

**Failures on the way.** Before the review: pair factors of `linear` missed the goal of G1 for the broadest term and needed two more sites on each side; the checker took a position of the map that is good to $10^{-15}$ only; `export-refusals` with one process for all data sets needed 3 GiB in MPFR-256 and now uses 50 for one process. The faults of production are in the [review](#d-review). In the corrections: the declared arrays of the tests contradicted themselves and were refused by the new checks; they are consistent now. The probe could not read numbers near the end of the range of MPFR, which a random sweep showed. The first list of requests for MPFR-256 took more than 17 minutes and was cut to four.

**Runs.** Development host with other load, private image with Ubuntu 26.04, low priority; four builds at the same time, 16 tests each on 32 processors, so that the times are up to three times those of a build alone.
*Whole selection:* `symbolic-product-gausslet`, all `gausslet-product-*` and the short tests `gausslet-complete-*` of part C, with the code after the review. One expectation of the checker for MPFR-256 was wrong and was corrected: the density of a map with the smallest core leaves the range of MPFR as well, and the refusal was right. `53-export-extremes` took 40.95 s in Clang and became `long`.
*Export tests:* once in every build with the code after the [second look](#d-second), registration included. Nothing of the other tests changed. Afterwards the type of one reference in the header was written out, which leaves the machine code of all four builds as it was. The count of the last column includes the tests that prepare the line data. This run shared the host with the random sweeps; `256-export-objects`, a default test in Release, took 35 s in it and 15 s in a run of the default tests alone.

| Build | Whole selection after the review (not final): passed; wall time, s | Export tests after the second look: passed; wall time, s |
| --- | --- | --- |
| GCC Release, all types, `long` | 136 of 137; 1661 | 31 of 31; 928 |
| GCC Debug with sanitizers, all types, `long` | 109 of 109; 2007 | 28 of 28; 1234 |
| Clang Release, binary32 and binary64 | 67 of 67; 86 | 14 of 14; 46 |
| GCC Debug, binary32 and binary64 | 60 of 60; 122 | 11 of 11; 42 |

*Final run.* After the last check the orchestrating agent (Claude Opus 5.6) ran the whole selection once more in every build, with the final code and registration of part D (commit `13c9d46`). Clang has one test less than in the table above, because `53-export-extremes` is `long` now. No test failed.

| Build | Whole selection, final: passed; wall time, s |
| --- | --- |
| GCC Release, all types, `long` | 137 of 137; 1488 |
| GCC Debug with sanitizers, all types, `long` | 109 of 109; 1855 |
| Clang Release, binary32 and binary64 | 66 of 66; 45 |
| GCC Debug, binary32 and binary64 | 60 of 60; 72 |

Tests of part D above 10 s in one of the builds, and `export-short`, in s, from the runs of the first table; the promotion rows are from the whole selection; a dash where the test is not registered:

| Test | GCC Release | Sanitizers | Clang Release | GCC Debug |
| --- | --- | --- | --- | --- |
| `gausslet-product-113-export-extremes` | 455 | 1228 | – | – |
| `gausslet-product-256-export-rebuild` | 108 | 1017 | – | – |
| `gausslet-product-256-export-extremes` | 922 | – | – | – |
| `gausslet-product-256-export-refusals` | 799 | – | – | – |
| `gausslet-product-53-export-extremes` | 39 | 753 | – | – |
| `gausslet-product-256-export-real` | 565 | – | – | – |
| `gausslet-product-53-export-real` | 15 | 488 | 15 | – |
| `gausslet-product-256-export-objects` | 35.1 | 481 | – | – |
| `gausslet-product-113-export-real` | 169 | 413 | – | – |
| `gausslet-product-256-export-requests` | 27 | 334 | – | – |
| `gausslet-product-113-export-refusals` | 86.5 | 253 | – | – |
| `gausslet-product-256-export-short` | 14 | 214 | – | – |
| `gausslet-product-24-export-extremes` | 8.19 | 151 | 12.3 | – |
| `gausslet-product-24-export-real` | 4.6 | 132 | 7.78 | – |
| `gausslet-product-53-export-refusals` | 3.61 | 42.8 | 5.41 | 15.7 |
| `gausslet-product-113-export-rebuild` | 9.83 | 42.6 | – | – |
| `gausslet-product-24-export-refusals` | 3.47 | 41.3 | 6.09 | 16 |
| `gausslet-product-24-export-rebuild` | 1.76 | 21 | 9.61 | 3.28 |
| `gausslet-product-113-export-objects` | 3.95 | 19.2 | – | – |
| `gausslet-product-53-export-rebuild` | 2.01 | 17.2 | 6.75 | 10.4 |
| `gausslet-product-53-export-objects` | 0.86 | 13.1 | 1.22 | 1.6 |
| `gausslet-product-113-export-short` | 1.08 | 3.99 | – | – |
| `gausslet-product-53-export-short` | 0.8 | 1.71 | 1.07 | 0.93 |
| `gausslet-product-24-export-short` | 0.78 | 1.57 | 1.68 | 1.22 |
| `gausslet-product-promotion-w432-h2` | 142 | – | – | – |
| `gausslet-product-promotion-w652-h2` | 134 | – | – | – |
| `gausslet-product-promotion-w652-4` | 33.4 | – | – | – |
| `gausslet-product-promotion-w432-4` | 31.2 | – | – | – |
| `gausslet-product-promotion-w652-1` | 19.1 | – | – | – |
| `gausslet-product-promotion-w432-1` | 17.6 | – | – | – |

*Not covered by part D:* a file format (G4); data that another machine has made; the damaged data with MPFR-256 and sanitizers; the rows of G3. When this record was written, on 2026-12-27, the CI had not run this part; for its state see [CI](#ci). Some tests [never run there](#d-plan).

<a id="d-review"></a>
**Review and corrections.** The review (GPT 6.3 Astra, 2026-12-27: 5 major and 4 minor findings, 1 nit, REJECT) found the content, the ownership, the changed headers of A and B and the rows of the promotion table correct. Judged and corrected by Pi, Claude Opus 5.6; all findings were applied:

- *Data that contradict themselves (3 major).* Nodes, step or range of the sum that do not belong to its terms, a line of spacing 8, a cut row of the metric, or a recorded alternation of 1024 next to a total of $10^{-15}$ were accepted. Now the relations of the [table](../design/gausslet-product.md#checks) are tested; its last column has those that are not.
- *A valid export that could not be read (major).* In binary32 the sites of a nucleus at $2^{20}$ bohr have equal positions, and the reader asked for increasing ones. The limits of neighbors now use the radii that are exported.
- *Infinite numbers in rebuilt factors (major).* Two finite elements times their charges could overflow in a group. The rebuild refuses this.
- *Minor.* The sign of a zero counts; every result has a planned length; lengths come before copies; `export-short` runs with MPFR in the CI.
- *Beyond the findings.* `export_hamiltonian` reads its own result before it returns it.

The headers of parts A and B are the same files as before the review, and the probes of parts A and C are the same programs, byte by byte, in all four builds.

<a id="d-second"></a>
**Second look and corrections.** GPT 6.3 Astra looked at the corrections the same day: 2 major and 3 minor findings, 1 nit, REJECT; eight of the ten earlier findings were solved, two in part. Judged and corrected by Pi, Claude Opus 5.6; all were applied:

- *A valid export refused (major).* The limit of $2^{20}$ for the number of terms had been used for the labels of the nodes. With a long range of the sum MPFR-256 passes it with four terms. The labels now have no limit but that of the integer arithmetic, and the case is in `export-extremes`.
  Two more limits of this kind, $2^{20}$ steps for each site and $2^{20}$ nodes of a window, were not certain either and are gone; a derived limit of the window and a [limit of resources](../design/gausslet-product.md#windows) for the nodes replace them.
- *A count without a limit (major).* `unresolved` was free where the record has no window. The largest window that G1 allows now limits it there. The other numbers of the records were gone through again; the parts that are zero in every record of a kind, the omitted part of a pair factor, which never is, and the order of the local nodes are tested as well.
- *Steps and windows (minor).* Both steps and the smallest window are tested by relations that hold for every line. Whether the steps belong to the line of the data is not tested.
- *Lengths (minor).* The row of the metric, centers and cores, the terms by the labels of the nodes, and the groups are compared before any array is allocated. The checker demands that every reason for a refusal of a length occurs.
- *Text (minor, nit).* [Storage, cost and failure](../design/gausslet-product.md#implementation-d) of the export, the claim that integrals always pass, a broken table, one time.

A last check by GPT 6.3 Astra of these corrections accepted them with changes of wording, entered by Claude Code (Claude Opus 5.6): the bounds of the steps are necessary only, a second copy of the matrices may exist at the return, and the limit of $2^{40}$ nodes is one of resources.

The headers of parts A and B are unchanged, and the probes of parts A to C are the same programs, byte by byte, in all four builds.

<a id="exit-criteria"></a>
## Exit criteria of G2

State of 2026-12-28. The numbers are those of the [ROADMAP](../../ROADMAP.md#exit-criteria). The exit review of 2026-12-27 (Pi, GPT 6.3 Astra) found no scientific fault and called G2 not ready, because of the record of the CI and six smaller points in the documents. Pi, Claude Opus 5.6 judged and corrected them.

| Criterion | State | Evidence or gap |
| --- | --- | --- |
| 1. References | met | The [sources of the notes](../notes/gausslet/g2-product-basis-notes.md) are in the [bibliography](../references/bibliography.md); a [second AI reader](#correctness-questions) compared the page of White (2026) with the documents, and the exit review checked the other cited places |
| 2. Derivations and formulation | met | [Derivations](../derivations/gausslet/product-basis.md), [formulation](../formulation/gausslet/product-basis.md), [symbolic program](../../tools/symbolic/verify_product_gausslet.py); all identifiers `GPB` registered |
| 3. Design | met; five [owner decisions](#d-plan) for part D | [G2 design](../design/gausslet-product.md) |
| 4. Implementation for every scalar type | met | binary32, binary64, binary128 and MPFR-256 with GCC, binary32 and binary64 with Clang, see the runs of each part |
| 5. Verification evidence | met | Records of [A](#part-a-record), [B](#part-b-record), [C](#part-c-record) and [D](#part-d-record), each with its reviews closed. The CI is listed apart, below |
| 6. Regressions | own cases: do not apply; earlier milestones: met | G2 is a library without an executable, so registered checks take the place of cases, as for G0 and G1 ([owner decision 8](../notes/gausslet/g2-product-basis-notes.md#owner-decisions)). The regressions of the earlier milestones belong to the [whole suites](#whole-suites) |
| 7. Provenance | met | [Derivation map](../provenance/derivation-map.md) |
| 8. Manual | does not apply | G2 adds no executable, input key, output, warning or error of a program (the same decision) |
| *Also needed:* CI for each part | met | [CI](#ci) |
| *Also needed:* CI with the long checks at the closure | met | [CI](#ci) |
| *Also needed:* acceptance by the owner | given on 2026-12-28 | [`HISTORY.md`](../../HISTORY.md), [ROADMAP](../../ROADMAP.md#gausslet-line) |

*Owner decisions at the closure*, 2026-12-28:

- The 48 `long` tests of other modules need no run with sanitizers in G2 either ([below](#whole-suites)).
- The export keeps reading its own result before it returns it.
- `long` tests in a wide type may get a CI job later, as a change of its own.
- Whether a reader tests $u(x_j)=j$ with the exported map is decided with the file format in G4.

<a id="whole-suites"></a>
### Whole suites

On the development host, on commit `81a71a3`, regressions of the earlier milestones and the full-size tests of part C included. The corrections after the exit review change documents only.

| Build | Passed | Wall time, s |
| --- | --- | --- |
| Clang Release, binary32 and binary64 | 745 of 745 | 178 |
| GCC Debug, binary32 and binary64 | 739 of 739 | 266 |
| GCC Release, all types, `long` | 1531 of 1541, the other ten when repeated | 11351, repeat 1273 |
| GCC Debug with sanitizers, all types, `long` | 1106 of 1111, the other five when repeated | 6062, repeat 3408 |

*Time limits with sanitizers.* Five tests ran into their time limits while the Release suite and other work ran on the host (load average 52 to 57). None reported a wrong value. Repeated with less load (about 34) on the same build, all five passed, some close to the limit:

| Test | Limit, s | Repeat, s |
| --- | --- | --- |
| `regression:sym-rhf-ethylene:mpfr-256` | 300 | 228 |
| `gausslet-product-256-refusals` | 1800 | 1402 |
| `gausslet-one-body-256-records` | 3600 | 2803 |
| `gausslet-one-body-256-small` | 3600 | 3022 |
| `gausslet-one-body-256-amplitudes` | 3600 | 3395 |

*Time limit in Release.* `gausslet-complete-panels-g-0` ran into its limit of 1800 s under the same load, so the nine tests that need its records, `pairs-g` and the eight `total-SYSTEM-GAMMA`, were not run. Repeated with less load after the end of the suite, with the other records of that suite, it passed after 1222 s, and then the nine passed too.

*Left out with sanitizers:* the 249 `long` grids of G0, which run in Release only by the [owner decision](gausslet-integrals.md#part-e-runs) of 2026-12-26 for G1 and later milestones, and 48 `long` tests of other modules. The decision of that day on the latter named G1 only; the owner extended it to G2 on 2026-12-28. The commits of G2 change no code of another module.

<a id="ci"></a>
### CI

The records of the parts were written before the CI had run them. This section has the later state, of 2026-12-28. All runs but the last belong to the pull request of the branch.

| Revision | Content | Run | `checks`, `clang` | `mplapack` | `full-release` | `full` | `long` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `4bf246c` | A and B | 52000907285 | success | success | success | success | skipped |
| `aa5bea5` | C | 52074484247 | failed, see below | success | failed, see below | cancelled by the next push | skipped |
| `6f2cb62` | C, with the repair of the main line | 52080116429 | success | success | success | success | skipped |
| `81a71a3` | D | 52125528440 | success | success | success | success | skipped |
| `81a71a3` | closure, the long checks | 52165454655 | – | – | – | – | success |

- *A* has no run of its own; it was first tested together with B.
- *Run on `aa5bea5`.* The only failure in each of the three jobs was `mp2-densities-oh-binary32`, a test of the main line that failed there too. All tests of the gausslet line that ran passed. The main line repaired it, and `6f2cb62` contains the repair.
- *Other runs.* Merges of the main line without a new part of G2 had runs too, which are no evidence here: 52056538697 on `725cd0e` failed in the same test, in 52100209131 on `b245db1` the runner of `full` shut down during the build, and 52106392290 on `ff0ab11` passed in all jobs.
- *`long`* is skipped for every pull request. It starts by hand or by the weekly schedule. For G2 it was started by hand on 2026-12-28 and passed: 63 of 63 tests, 42 of them of the gausslet line, in 7571 s.

**What the CI does not cover**, from the [workflow](../../.github/workflows/ci.yml) and [`CMakeLists.txt`](../../CMakeLists.txt):

- *The jobs of a pull request register no `long` test.* `checks` and `clang` have binary32 and binary64, `full` all types in a Debug build with sanitizers, `full-release` all types in Release. With sanitizers more tests are `long`, so `full` runs fewer of them than `full-release`.
- *The job `long` has binary32 and binary64 only*, with GCC and without sanitizers. Of G2 it runs the `long` tests in binary64: the complete sum and the comparisons with $1/r$, the elements with 24 terms, the size of the estimates, `53-export-extremes` and the energies of the promotion rows.
- *No job has a wide type and `long` tests together.* The `long` tests in binary128 and MPFR-256 therefore run on the development host only; the [plan of part D](#d-plan) lists them.
- *The measurement of part C never runs in the CI.* Its full-size tests need binary128, Release and `long`. The CI runs `begin`, `small`, `rules` and, without sanitizers, `rule`. The errors of the diagonal rule rest on runs with GCC on one host.

<a id="handoff-g3"></a>
### Carried forward to G3

No new decision; each point is from the document that is linked.

*What G3 gets.*

- The metric is the identity; the measured defects are in the field `metric` of the [errors](../design/gausslet-product.md#cross-terms). $h$ is complete. The nuclear repulsion is a number of its own, not part of $h$.
- The interaction follows [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006) in chemists' order: $P$ is stored undivided, and the action divides by the weights on **both** sides. The [self-interaction](../design/gausslet-product.md#export) needs its one-body term if the energy is written with site charges.
- The limit of [`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007) (half of the regular weight, with error and range) is for safety. The 0.9 of the [promotion table](gausslet-integrals.md#promotion) is a condition for a default. They are not the same.
- A [rebuild](../design/gausslet-product.md#implementation-d) needs the status of the interaction first. Rebuilt factors have no line, so they cannot be exported again or get an interaction. The data are checked for consistency, not for integrity; the name of the bank and the ratio of the weights are [not tested again](#d-plan). File format, versions and checksums belong to G4.

*What G3 has to measure.*

- The [error of the diagonal rule](#diagonal-share) again, for its own self-consistent orbitals of He, H2, Be and LiH, with the same kernel on both sides: Coulomb and exchange apart, all parts of $U$, and the [rule](#uncertainty) for value, upper magnitude and unresolved.
- *Relaxation.* One calculation with the diagonal rule gives only the lower end of [`GPB-EQ-109`](../derivations/gausslet/product-basis.md#gpb-eq-109), and convergence does not show a global minimum. Whether the lower end is enough is an [open question](../notes/gausslet/g2-product-basis-notes.md#open-questions).
- The shares of the [promotion table](gausslet-integrals.md#promotion) for the systems, by the [attribution](gausslet-integrals.md#attribution): basis and box 0.4, diagonal rule 0.4, rest 0.2 mEh, each with absolute values, without cancellation between them. The rest contains the change of the kernel, which the comparison with [$\frac58Z$](#part-c-record) does not separate. The change from $\gamma=0.35$ to 0.28 is reported.
- The comparison with Gaussian HF and published limits, and neutral H as one electron with the $J-K$ control of an occupied spin orbital, not as paired RHF ([ROADMAP](../../ROADMAP.md), [scope](../notes/gausslet/g0-gausslet-notes.md#scope)).

*What G2 does not show.*

- One electron says nothing about valence shells. No bank is a default, and a default needs an owner decision.
- Energies for nuclei off the sites, the effect of rotations, other banks in part C, and energies for more than two nuclei.
- The full-size program of part C is test code for the grids and symmetries measured here. Its accuracy and times do not carry over to other systems: at $\gamma=0.6$ a trial with LiH [missed a limit](#c-samples).
