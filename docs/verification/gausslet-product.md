# Verification of G2: product basis and Hamiltonian

Plan of 2026-12-26, accepted by the owner the same day ([owner decisions](../notes/gausslet/g2-product-basis-notes.md#owner-decisions)). Part A is implemented and verified, see its [record](#part-a-record); parts B to D are not. In the plan all numbers marked *prototype* or *pilot* come from private programs
([prototype](../notes/gausslet/g2-product-basis-notes.md#prototype), [pilot](../notes/gausslet/g2-product-basis-notes.md#pilot)) and are planning data.
[Formulation](../formulation/gausslet/product-basis.md), [derivations](../derivations/gausslet/product-basis.md),
[design](../design/gausslet-product.md). The one-dimensional factors are covered by the [G1 record](gausslet-integrals.md).

## Correctness questions

**Source fidelity.** The only source statements used are the diagonal rule, read for [G1](gausslet-integrals.md#second-reading), and the self-interaction term of [White (2026)](../references/bibliography.md#white-2026), Eq. (6). A second AI reader (Claude Opus 5.6, 2026-12-26) compared p. 234101-3 with the documents: Eq. (6) agrees with the [self-interaction term](../design/gausslet-product.md#export) after normal ordering, Eq. (5) with [`GPB-EQ-006`](../formulation/gausslet/product-basis.md#gpb-eq-006), and Eq. (4) keeps the one-body matrices complete.

**Mathematics.** The [symbolic program](../../tools/symbolic/verify_product_gausslet.py) checks the exact steps. Its header lists them and names what it does not prove. It is registered with CTest since part A.

**Implementation.** By the independent oracles, invariances and mutations below.

## Independent oracles

| Quantity | Production | Oracle |
| --- | --- | --- |
| $I$, $T$, $P$, $w$ | G1 | the [checker of G1](gausslet-integrals.md), by panels in $x$ |
| Elements of $h$ and $\mathcal V$ | products of `Real` factors | high-precision products of the panel integrals, with an own index loop; once with the stored sum, once with Gauss–Legendre panels in $\tau$ for [`CGS-EQ-101`](../derivations/gausslet/mapped-integrals.md#cgs-eq-101), which is $1/r$ without equal steps |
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

**Elements.** Asymmetric small sets with $(n_x,n_y,n_z)=(3,4,5)$ and two unequal nuclei off all axes, so that no two axes, sites or charges can be exchanged unnoticed. All elements of $h$ and $\mathcal V$ against the oracle with the stored sum; a sample of 20 elements against $1/r$.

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

**Charge and limits of the interaction.** A constant potential in place of $1/r$, that is one term with $\zeta\to0$, gives $\mathcal V_{\mathbf i\mathbf k}\to1$ and keeps the charge. $\mathcal V$ is positive semidefinite on small sets. For two sites at a large distance $\mathcal V_{\mathbf i\mathbf k}$ approaches
the inverse distance; this is reported, not judged.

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
| $Z_1=Z_2=1$, $R=2$ and 1.4; $Z=3,1$, $R=3.015$ | $E\ge$ the right side of [`GPB-EQ-105`](../derivations/gausslet/product-basis.md#gpb-eq-105), with $u_E$ for $\beta(c)$ and the reference at the charges $(1+\varepsilon_+)Z_A$ less $u_{\rm ref}$; and $E+u_E+u_{\rm ref}$ exceeds the reference for $Z_A$ by at most $\sum_A0.020\,Z_A^2(Z_A\delta_A)^3$ plus 0.04 mEh for box and spacing. $\delta_A$ is the largest of the three spacings $1/\kappa_\nu(R^\nu_A)$ at nucleus $A$ |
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
**The error of the diagonal rule.** [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) by the complete integrals [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010).

1. *The reference itself.* With $n=3$ on each axis all 378 pair densities of 27 functions: every complete integral against high-precision products of one-dimensional four-index panels, with the map inversion and the index loop of the checker. Each of the two refined rules of item 2 is compared on its own, with all stored amplitudes and pairs, so without a cut. With the largest absolute integral $J_{\max}$ of the set and the panel value $J$, the uncertainty of the panel must be at most $\frac14\theta_1(J_{\max}+|J|)$ and the difference at most $\theta_1(J_{\max}+|J|)$, $\theta_1=2^{-30}$.
   This limit is fixed here and does not depend on the spread of the runs, which is recorded apart; a tolerance made from the spread would accept any error of a single run. $\theta_1$ is about $10^{-9}$, small against the errors of $3\times10^{-7}$ hartree to be measured. The first step of part C confirms that the panels reach it.
2. *Quadrature at full size.* Two separately written rules for $\hat P$: (a) equal steps in $u$, and for sharp Gaussians equal steps in the scaled distance; (b) Gauss–Legendre panels in both variables, with the switch between broad and sharp at another width and with wider windows for all cutoffs inside $\hat P$. Three runs: (a) in two sizes, which change all steps and windows, and (b) once. In addition 20 elements of $\hat P$ for each of the
   exponents that are smallest, largest and next to both switches, against the high-precision panels: the largest, some next to the diagonal, some far from it. With the panel value $P_{aa'}$, the number $n_{\rm p}$ of product functions on the axis and the largest element $P_{\max}$ of the same axis and exponent, both refined rules must agree with the panel within
   $\theta(P_{aa'}+P_{\max}/n_{\rm p})$, $\theta=2^{-36}$, and the uncertainty of the panel must be at most a quarter of this. The second term is the floor for elements near zero; the floor alone, summed over a row, gives $\theta P_{\max}$.
3. *Small sets, complete problem.* For He with $n=5$ on each axis the two-electron singlet ground state in the complete space of pairs with both interactions. Such a set is far from converged; the case shows the difference of the two Hamiltonians for a correlated state and has no limit.
4. *Full size.* One-electron orbitals of the complete $h$: 1s for He; 1s and 2s for Be, the second as the lowest excited state that is even on every axis, because 2p lies next to it; the lowest for H2; the two lowest that are even in $x$ and $y$ for LiH; $\gamma=0.35$ and 0.28. They are orthonormalized once and stored; production and all runs of the reference use the same numbers. [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) needs no
   eigenvectors. G3 repeats this with its self-consistent orbitals.
5. *Analytic side.* The complete self-repulsion of the 1s orbital approaches $\frac58Z$ as $\gamma$ falls. Its difference is a basis error and is reported apart from the diagonal error, as the [attribution](gausslet-integrals.md#attribution) requires.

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

$I^+$ is one more evaluation, with $|F|$ in place of $F$. It has only positive terms, and since only its size matters a sum with $\varepsilon=10^{-2}$ and the coarse rule are enough. The change of the kernel is not contained; it belongs to the [rest](gausslet-integrals.md#attribution).
The lost charge is printed and enters no number. $|\Delta E_{\rm d}|+U$ is an **estimated** upper magnitude and no guarantee: the quadrature part is empirical.

*Rule.*

- *Gate (frozen):* $|\Delta E_{\rm d}|+U\le0.4$ mEh. A larger value fails. The Coulomb and the exchange part are reported as well.
- *Value:* $\Delta E_{\rm d}$ is quoted as a value only if $U\le\frac12|\Delta E_{\rm d}|$, otherwise only the estimated upper magnitude $|\Delta E_{\rm d}|+U$. The record keeps the signed value and all parts of $U$.
- *Unresolved:* evidence is missing, because a part of $U$ cannot be formed or a test exceeds the memory or time. No number is quoted, the gate is not passed, and no default can rest on the system.
- *Error:* a failed identity, item 1, sample, check of the map or mutation shows a fault. It is found and corrected. It is never recorded as unresolved.

The prototype found totals of about $3\times10^{-4}$ mEh or less at $\gamma=0.35$ for all four systems, with their self-consistent orbitals ([table](../notes/gausslet/g2-product-basis-notes.md#prototype)). The production part alone can reach about $2\times10^{-4}$ mEh, so often only the upper magnitude will remain. The gate is still expected to pass by a wide margin,
and the test must be able to see a wrong rule: with the weights of one axis replaced by those of a neighboring site the error must exceed the gate.

**High precision.** binary128 and MPFR-256: elements and actions on $3\times4\times5$ functions with a goal of $2^{-80}$ and a sum of six exponents. Such a sum is no approximation of $1/r$; these cases are compared with the oracle for the stored sum only. binary32: the same set and hydrogen with $\gamma=0.5$, against the estimates in binary32.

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
| Merged term of the sum omitted | elements against $1/r$ at large distance |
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
  Expected: below 30 s with small sets; one `long` test for each system, dominated by `pair_factors`, 1 to 2 minutes.
- **C, error of the diagonal rule.** Test code only: pair densities and the measurements 1 to 5. *Method, from the [pilot](../notes/gausslet/g2-product-basis-notes.md#pilot):* for orbitals even in $x$ and $y$ only a quarter of the density is kept. It is one array, contracted in blocks of slices, with a small matrix for the last axis in place of further arrays of full size. The
  Coulomb part uses the sum of the densities. The amplitudes are cut at $m_{\rm c}=80$. The refined case for LiH, one evaluation on one thread, took 8 minutes and 0.73 GiB, so the targets above should hold without an exception. *First step:* repeat this pilot with the test program, all three runs of item 2, $I^+$ and an exchange density of LiH; stop for review if a test needs more than 2 GiB or 30 minutes.
  One `long` test for each system, $\gamma$ and integral, Release only, with its three runs and $I^+$ in one process; about 26 minutes for each of the four integrals of LiH at 0.28 on one thread, less for all others. No split by exponents, so no partial sums have to be joined. Folded and unfolded evaluation are compared on a small set. [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113) is tested there with severe cuts, one of which raises the norm. Accept: 1, 2, these identities and the mutations without exception, and for each system the gate of 4. A system may be recorded as **unresolved** only under the [rule](#uncertainty); the gate is then not passed.
- **D, export content and closure.** `HamiltonianData`, a rebuild of all operators from it alone, bitwise equal; rows of the promotion table for the candidate and W432; whole suites; exit review. It promotes nothing.

Exit criteria 6 and 8 of the ROADMAP: G2 adds no executable, input key or output. They are treated as for G0 and G1 (owner decision of 2026-12-26).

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

*Not covered by part A:* the interaction, the rows of the promotion table for the margin and $\ell$, other banks, energies for nuclei off the sites. The factors were prepared with the line W652 only. CI has not run this part.
