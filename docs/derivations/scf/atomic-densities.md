# Averaged atoms and the start from their densities

M23, part 1. Independent derivation, proposed on 2027-01-02 by an AI agent, [reviewed and judged](../../verification/larger-bases.md#review-documents) by AI agents; acceptance by the owner open. The results are in the [formulation](../../formulation/scf/atomic-densities.md), the symbols in the [notation](../../formulation/notation.md#m23-notation), the papers it is compared with in the [notes](../../notes/scf/m23-larger-bases-notes.md#atoms-comparison).
It starts from the closed-shell energy [`RHF-EQ-001`](../../formulation/scf/hartree-fock.md#rhf-eq-001) and the basis functions [`GBS-EQ-011`](../../formulation/basis/gaussian-basis.md#gbs-eq-011).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`ATD-EQ-101`](#atd-eq-101) | Basis function as radial function and harmonic | [`ATD-EQ-101`](#atd-eq-101) |
| [`ATD-EQ-102`](#atd-eq-102) | Coefficients of the radial function | [`ATD-EQ-102`](#atd-eq-102) |
| [`ATD-EQ-103`](#atd-eq-103) | Density of the atom depends on the distance only | [`ATD-EQ-103`](#atd-eq-103) |
| [`ATD-EQ-104`](#atd-eq-104) | Density matrix does not change in a rotation | [`ATD-EQ-003`](../../formulation/scf/atomic-densities.md#atd-eq-003) |
| [`ATD-EQ-105`](#atd-eq-105) | Fock matrix as the derivative at fractional occupations | [`ATD-EQ-005`](../../formulation/scf/atomic-densities.md#atd-eq-005) |
| [`ATD-EQ-106`](#atd-eq-106) | Derivative for a rotation of two radial functions | [`ATD-EQ-005`](../../formulation/scf/atomic-densities.md#atd-eq-005) |
| [`ATD-EQ-107`](#atd-eq-107) | Expansion of the repulsion on one center | [`ATD-EQ-107`](#atd-eq-107) |
| [`ATD-EQ-108`](#atd-eq-108) | Angular factor of the exchange | [`ATD-EQ-108`](#atd-eq-108) |
| [`ATD-EQ-109`](#atd-eq-109) | Coulomb matrix in radial form | [`ATD-EQ-109`](#atd-eq-109) |
| [`ATD-EQ-110`](#atd-eq-110) | Exchange matrix in radial form | [`ATD-EQ-110`](#atd-eq-110) |
| [`ATD-EQ-111`](#atd-eq-111) | Radial repulsion integral | [`ATD-EQ-111`](#atd-eq-111) |
| [`ATD-EQ-112`](#atd-eq-112) | Square of a 3j symbol with zero projections | [`ATD-EQ-112`](#atd-eq-112) |
| [`ATD-EQ-113`](#atd-eq-113) | One-electron integrals of the radial functions | [`ATD-EQ-113`](#atd-eq-113) |
| [`ATD-EQ-114`](#atd-eq-114) | Radial repulsion integral, part with electron 1 outside | [`ATD-EQ-114`](#atd-eq-114) |
| [`ATD-EQ-115`](#atd-eq-115) | Radial repulsion integral in closed form | [`ATD-EQ-115`](#atd-eq-115) |
| [`ATD-EQ-116`](#atd-eq-116) | Mean energy of a configuration | [`ATD-EQ-116`](#atd-eq-116) |
| [`ATD-EQ-117`](#atd-eq-117) | Operators and condition for the mean energy | [`ATD-EQ-117`](#atd-eq-117) |
| [`ATD-EQ-118`](#atd-eq-118) | Lowest terms of two, three and four p electrons | [`ATD-EQ-118`](#atd-eq-118) |
| [`ATD-EQ-119`](#atd-eq-119) | Exchange energy of unequal spins | [`ATD-EQ-011`](../../formulation/scf/atomic-densities.md#atd-eq-011) |
| [`ATD-EQ-120`](#atd-eq-120) | Closed-shell functional about the start density | [`ATD-EQ-011`](../../formulation/scf/atomic-densities.md#atd-eq-011) |
| [`ATD-EQ-121`](#atd-eq-121) | Invariance of the start density, solid harmonics | [`ATD-EQ-012`](../../formulation/scf/atomic-densities.md#atd-eq-012) |
| [`ATD-EQ-122`](#atd-eq-122) | The same for Cartesian functions | [`ATD-EQ-012`](../../formulation/scf/atomic-densities.md#atd-eq-012) |

## Assumptions

[`ATD-AS-001`](../../formulation/scf/atomic-densities.md#atd-as-001) to [`ATD-AS-003`](../../formulation/scf/atomic-densities.md#atd-as-003): one center, equal occupation of all components, equal densities on equivalent nuclei. All functions are real. The filling rule [`ATD-EQ-001`](../../formulation/scf/atomic-densities.md#atd-eq-001) is a definition and is not derived.

## Functions of one center

Put the nucleus at the origin and write a function of shell $a$, angular momentum $\ell$, as

<a id="atd-eq-101"></a>
**Equation `ATD-EQ-101`**

$$
\phi_{a\ell m}(\mathbf r)=\frac{u_a(r)}{r}\mathsf Y_{\ell m}(\hat{\mathbf r}),\qquad
\mathsf Y_{\ell m}(\hat{\mathbf r})=\sqrt{\frac{2\ell+1}{4\pi}}\frac{\mathsf S_{\ell m}(\mathbf r)}{r^{\ell}},\qquad
u_a(r)=\sum_gd_{ag}r^{\ell+1}\exp(-\xi_{ag}r^2) .
$$

By [`GBS-EQ-115`](../basis/gaussian-basis-functions.md#gbs-eq-115) the $\mathsf Y_{\ell m}$ are orthonormal on the unit sphere. Comparison with [`GBS-EQ-011`](../../formulation/basis/gaussian-basis.md#gbs-eq-011) gives $d_{ag}=\mathcal N^{\mathrm c}_aD_{ag}\mathcal N_\ell(\xi_{ag})\sqrt{4\pi/(2\ell+1)}$, and with [`GBS-EQ-005`](../../formulation/basis/gaussian-basis.md#gbs-eq-005) and $\Gamma(\ell+\tfrac32)=(2\ell+1)!!\sqrt\pi/2^{\ell+1}$

<a id="atd-eq-102"></a>
**Equation `ATD-EQ-102`**

$$
d_{ag}=\mathcal N^{\mathrm c}_aD_{ag}\sqrt{\frac{2(2\xi_{ag})^{\ell+3/2}}{\Gamma(\ell+\tfrac32)}},\qquad
\int_0^{\infty}u_a(r)^2\mathrm{d}r=1 .
$$

The sign of $u_a$ is that of the basis function, so that a matrix over the $u_a$ is a matrix over the basis functions without a change of phases.

<a id="spherical-density"></a>
## The density is a sphere

$\sum_m\mathsf S_{\ell m}(\mathbf r)^2=r^{2\ell}$ (the addition theorem for equal directions), so the density of [`ATD-EQ-003`](../../formulation/scf/atomic-densities.md#atd-eq-003) is

<a id="atd-eq-103"></a>
**Equation `ATD-EQ-103`**

$$
\rho(\mathbf r)=\sum_{\ell}\sum_{ab}\varrho^{\ell}_{ab}\frac{u_au_b}{r^2}\sum_m\mathsf Y_{\ell m}(\hat{\mathbf r})^2=\sum_\ell\frac{2\ell+1}{4\pi r^2}\sum_{ab}\varrho^{\ell}_{ab}u_a(r)u_b(r) .
$$

Exchange depends on the whole one-particle density matrix, so this alone is not enough. A rotation or inversion $g$ acts on the $2\ell+1$ functions of **every** shell of this $\ell$ by the same orthogonal matrix $D^{\ell}(g)$. With $P^A=\varrho^{\ell}\otimes\mathbf 1$ in the space of each $\ell$

<a id="atd-eq-104"></a>
**Equation `ATD-EQ-104`**

$$
\bigl(\mathbf 1\otimes D^{\ell}(g)\bigr)\bigl(\varrho^{\ell}\otimes\mathbf 1\bigr)\bigl(\mathbf 1\otimes D^{\ell}(g)\bigr)^T=\varrho^{\ell}\otimes D^{\ell}(g)D^{\ell}(g)^T=\varrho^{\ell}\otimes\mathbf 1 .
$$

*Form of the Fock matrix.* $h$ and the repulsion do not change under rotations, hence $F$ does not change if $P^A$ does not. The spaces of different $\ell$ carry different irreducible representations of the rotation group, and the real matrices that commute with all $D^{\ell}(g)$ are the multiples of $\mathbf 1$, since these representations stay irreducible over the complex numbers. So $F=\bigoplus_\ell F^{\ell}\otimes\mathbf 1$: elements between different $\ell$ or $m$ vanish and those of all $m$ are equal. Each mean in [`ATD-EQ-004`](../../formulation/scf/atomic-densities.md#atd-eq-004) is a mean of equal numbers.

## Energy and stationary point

$\operatorname{Tr}(P\mathcal J[Q])=\operatorname{Tr}(Q\mathcal J[P])$ and the same for $\mathcal K$, for symmetric matrices, by [`ERI-EQ-005`](../../formulation/integrals/molecular-integrals.md#eri-eq-005). Therefore, for **any** symmetric $P$ and $\delta P$, whatever the occupations are,

<a id="atd-eq-105"></a>
**Equation `ATD-EQ-105`**

$$
E[P+\delta P]-E[P]=\operatorname{Tr}(F\delta P)+\tfrac12\operatorname{Tr}(\delta PG[\delta P]),\qquad F=h+G[P] .
$$

Rotate $c_{\ell i}'=c_{\ell i}\cos\theta+c_{\ell j}\sin\theta$, $c_{\ell j}'=c_{\ell j}\cos\theta-c_{\ell i}\sin\theta$ for all $m$ together. Then $(2\ell+1)\mathrm d\varrho^{\ell}/\mathrm d\theta=(n_{\ell i}-n_{\ell j})(c_{\ell i}c_{\ell j}^T+c_{\ell j}c_{\ell i}^T)$ at $\theta=0$, and the sum over $m$ cancels $2\ell+1$:

<a id="atd-eq-106"></a>
**Equation `ATD-EQ-106`**

$$
\left.\frac{\mathrm dE}{\mathrm d\theta}\right|_{\theta=0}=2(n_{\ell i}-n_{\ell j})c_{\ell i}^TF^{\ell}c_{\ell j} .
$$

It vanishes for all pairs with different occupations if the $c_{\ell i}$ are eigenvectors of $F^{\ell}$, [`ATD-EQ-005`](../../formulation/scf/atomic-densities.md#atd-eq-005). This holds also for a closed and an open shell of the same $\ell$, as in Li or Na, because both have the same operator.

- Since $F$ has no elements between different $\ell$ or $m$, such a point is stationary for **every** rotation of the orbitals inside the retained space at these occupations, not only for the common ones. Nothing is said about a dropped direction of the overlap. It need not be a minimum.
- An iteration that starts spherical stays spherical at fixed $n_{\ell i}$.
- If two levels of one $\ell$ coincide and have different occupations, the eigensolver decides which function gets which. The density is a sphere in each case.
- In the retained frame the commutator [`SCF-EQ-004`](../../formulation/scf/hartree-fock.md#scf-eq-004) of the full matrices is $e^{\ell}\otimes\mathbf 1$. The sum over all elements of a product of two of them is that of [`ATD-EQ-007`](../../formulation/scf/atomic-densities.md#atd-eq-007), with the weight $2\ell+1$.

*What the functional is not.* For one electron in one function it leaves $\tfrac12(ss|ss)-\tfrac14(ss|ss)=\tfrac14(ss|ss)$, a repulsion of the electron with itself. In the atoms that were [tried](../../notes/scf/m23-larger-bases-notes.md#functional-choice) the density became somewhat too wide; this is an observation and does not follow from the sign of the term.

<a id="radial-form"></a>
## Independent form with radial integrals

This section serves the independent check of the atom. The library uses its molecular integrals with [`ATD-EQ-004`](../../formulation/scf/atomic-densities.md#atd-eq-004); a program that uses the following shares no integral with it.

With $r_<$ and $r_>$ the smaller and the larger of $r_1,r_2$, $\mathsf P_k$ the Legendre polynomial and $\gamma_{12}$ the angle between the electrons,

<a id="atd-eq-107"></a>
**Equation `ATD-EQ-107`**

$$
\frac1{\lVert\mathbf r_1-\mathbf r_2\rVert}=\sum_{k=0}^{\infty}\frac{r_<^k}{r_>^{k+1}}\mathsf P_k(\cos\gamma_{12}),\qquad
\mathsf P_k(\cos\gamma_{12})=\frac{4\pi}{2k+1}\sum_{q=-k}^{k}\mathsf Y_{kq}(\hat{\mathbf r}_1)\mathsf Y_{kq}(\hat{\mathbf r}_2) .
$$

*Coulomb.* By [`ATD-EQ-103`](#atd-eq-103) only $k=0$ survives in the integral over $\hat{\mathbf r}_2$.

*Exchange.* The contracted function enters with the sum over its components, which by the addition theorem is $\frac{2\ell'+1}{4\pi}\mathsf P_{\ell'}(\cos\gamma_{12})$. The product with $\mathsf P_k$ is expanded in Legendre polynomials, $\mathsf P_k\mathsf P_{\ell'}=\sum_L(2L+1)w_{Lk\ell'}\mathsf P_L$ with $w_{Lk\ell'}=\tfrac12\int_{-1}^1\mathsf P_L\mathsf P_k\mathsf P_{\ell'}\mathrm dx$, the square of the 3j symbol $(L k \ell';0 0 0)$. The integral of $\mathsf P_L(\cos\gamma_{12})\mathsf Y_{\ell m'}(\hat{\mathbf r}_2)$ over $\hat{\mathbf r}_2$ is $\delta_{L\ell}\frac{4\pi}{2\ell+1}\mathsf Y_{\ell m'}(\hat{\mathbf r}_1)$. Hence

<a id="atd-eq-108"></a>
**Equation `ATD-EQ-108`**

$$
\frac{4\pi}{2k+1}\sum_{q}\sum_{m''}\langle\mathsf Y_{\ell m}|\mathsf Y_{kq}|\mathsf Y_{\ell'm''}\rangle\langle\mathsf Y_{\ell'm''}|\mathsf Y_{kq}|\mathsf Y_{\ell m'}\rangle=\delta_{mm'}(2\ell'+1)\begin{pmatrix}\ell&k&\ell'\\0&0&0\end{pmatrix}^2 .
$$

So the angular parts give the multiples of $\mathbf 1$ once more, now by calculation, and

<a id="atd-eq-109"></a>
**Equation `ATD-EQ-109`**

$$
J^{\ell}_{ab}=\sum_{\ell'}(2\ell'+1)\sum_{cd}\varrho^{\ell'}_{cd}\mathsf R^0(ab;cd),
$$

<a id="atd-eq-110"></a>
**Equation `ATD-EQ-110`**

$$
K^{\ell}_{ab}=\sum_{\ell'}(2\ell'+1)\sum_{cd}\varrho^{\ell'}_{cd}\sum_{k}\begin{pmatrix}\ell&k&\ell'\\0&0&0\end{pmatrix}^2\mathsf R^k(ac;bd),\qquad F^{\ell}=h^{\ell}+J^{\ell}-\tfrac12K^{\ell},
$$

with $k=|\ell-\ell'|,|\ell-\ell'|+2,\ldots,\ell+\ell'$ and the radial integral, in which the first pair belongs to electron 1,

<a id="atd-eq-111"></a>
**Equation `ATD-EQ-111`**

$$
\mathsf R^k(ac;bd)=\int_0^{\infty}\int_0^{\infty}u_a(r_1)u_c(r_1)\frac{r_<^k}{r_>^{k+1}}u_b(r_2)u_d(r_2)\mathrm dr_1\mathrm dr_2 .
$$

The squares are rational numbers. With $s=\ell+k+\ell'$ even and $f=s/2$

<a id="atd-eq-112"></a>
**Equation `ATD-EQ-112`**

$$
\begin{pmatrix}\ell&k&\ell'\\0&0&0\end{pmatrix}^2=\frac{(s-2\ell)!(s-2k)!(s-2\ell')!}{(s+1)!}\left[\frac{f!}{(f-\ell)!(f-k)!(f-\ell')!}\right]^2,
$$

and zero for odd $s$ or if one of the three numbers exceeds the sum of the others. This closed form is taken as known and is checked against the integral of the three polynomials for all $\ell,\ell'\le6$; no proof for every $\ell$ is given.

<a id="radial-integrals"></a>
### Radial integrals in closed form

For two functions of the same $\ell$ and $\zeta=\xi_{ag}+\xi_{bg'}$, $\int_0^\infty r^{2\ell+2}\exp(-\zeta r^2)\mathrm dr=\Gamma(\ell+\tfrac32)/(2\zeta^{\ell+3/2})$ and $\int_0^\infty r^{2\ell+1}\exp(-\zeta r^2)\mathrm dr=\ell!/(2\zeta^{\ell+1})$. The kinetic energy is $\tfrac12\int[u_a'u_b'+\ell(\ell+1)u_au_b/r^2]\mathrm dr$. So

<a id="atd-eq-113"></a>
**Equation `ATD-EQ-113`**

$$
S^{\ell}_{ab}=\sum_{gg'}o_{gg'},\quad T^{\ell}_{ab}=\sum_{gg'}o_{gg'}\frac{(2\ell+3)\xi_{ag}\xi_{bg'}}{\zeta},\quad
V^{\ell}_{ab}=-Z\sum_{gg'}d_{ag}d_{bg'}\frac{\ell!}{2\zeta^{\ell+1}},\qquad
o_{gg'}=d_{ag}d_{bg'}\frac{\Gamma(\ell+\tfrac32)}{2\zeta^{\ell+3/2}} .
$$

For the repulsion take the products $r_1^{s}\exp(-\zeta r_1^2)$ and $r_2^{s'}\exp(-\eta r_2^2)$ of primitives, $s=\ell_a+\ell_c+2$, $s'=\ell_b+\ell_d+2$. Where $r_1>r_2$, the integral over $r_1$ of $r_1^{s-k-1}\exp(-\zeta r_1^2)$ from $r_2$ is elementary, because $s-k-1=2n+1$ is odd:

$\int_{r_2}^{\infty}r_1^{2n+1}\exp(-\zeta r_1^2)\mathrm dr_1=\tfrac12\exp(-\zeta r_2^2)\sum_{j=0}^{n}\frac{n!}{j!}r_2^{2j}\zeta^{-(n-j+1)}$.

One Gaussian integral over $r_2$ remains:

<a id="atd-eq-114"></a>
**Equation `ATD-EQ-114`**

$$
\mathsf R^k_>(\zeta,s;\eta,s')=\frac14\sum_{j=0}^{n}\frac{n!}{j!}\frac{\Gamma(n'+j+\tfrac12)}{\zeta^{n-j+1}(\zeta+\eta)^{n'+j+1/2}},\qquad n=\frac{s-k-2}2,\quad n'=\frac{s'+k}2 .
$$

$n$ and $n'$ are integers and $n\ge0$, since $\ell_a+\ell_c-k$ is even and not negative for the $k$ of [`ATD-EQ-110`](#atd-eq-110). The part with $r_2>r_1$ is the same with the electrons exchanged:

<a id="atd-eq-115"></a>
**Equation `ATD-EQ-115`**

$$
\mathsf R^k(ac;bd)=\sum_{g_1g_2g_3g_4}d_{ag_1}d_{cg_2}d_{bg_3}d_{dg_4}\left[\mathsf R^k_>(\zeta,s;\eta,s')+\mathsf R^k_>(\eta,s';\zeta,s)\right],\qquad
\zeta=\xi_{ag_1}+\xi_{cg_2},\quad\eta=\xi_{bg_3}+\xi_{dg_4} .
$$

All terms of [`ATD-EQ-114`](#atd-eq-114) are positive, so that nothing cancels inside it, and there is no Boys function. The powers and factorials can leave the range of a type with few bits: for $\ell=6$ and an exponent of $10^6$ the square in [`ATD-EQ-102`](#atd-eq-102) overflows binary32, and $25!$ exceeds 64 bits. A program of the check uses many digits and exact rational numbers.

<a id="average-of-configuration"></a>
## Mean energy of a configuration, for comparison with published atoms

This is **not** the functional of the start. It is needed because papers print energies of atoms, which [`ATD-EQ-006`](../../formulation/scf/atomic-densities.md#atd-eq-006) is not.

Take the mean of the energies of all determinants with $n$ electrons in an open shell of $N_{\mathrm s}=2(2\ell+1)$ spin orbitals. A given pair of spin orbitals of this shell is occupied with the probability $n(n-1)/[N_{\mathrm s}(N_{\mathrm s}-1)]$, while the fractional functional counts it with $(n/N_{\mathrm s})^2$. Pairs of a closed and the open shell, or of two different open shells, have the product of their occupations in both. So only the repulsion of each open shell with itself changes. With $P_{\mathrm o}$ here for its density matrix **with** the occupation, summed over spin,

<a id="atd-eq-116"></a>
**Equation `ATD-EQ-116`**

$$
E_{\mathrm{av}}=E[P^A]+\sum_{\mathrm{open}}(\mathsf c_n-1)\tfrac12\operatorname{Tr}(P_{\mathrm o}G[P_{\mathrm o}]),\qquad
\mathsf c_n=\frac{N_{\mathrm s}(n-1)}{(N_{\mathrm s}-1)n} .
$$

$\mathsf c_1=0$ removes the repulsion of a single electron with itself, and $\mathsf c_n=1$ for a full shell. Differentiation as for [`ATD-EQ-106`](#atd-eq-106) gives an operator of its own for the open shell, and for a closed shell $i$ and an open shell $j$ of the same $\ell$ the condition

<a id="atd-eq-117"></a>
**Equation `ATD-EQ-117`**

$$
F_{\mathrm o}=F+(\mathsf c_n-1)G[P_{\mathrm o}]+\frac{2t_n}{n}Y,\qquad
Y_{ab}=\sum_{cd}c_{\mathrm o,c}c_{\mathrm o,d}\mathsf R^2(ab;cd),\qquad
c_{\ell i}^T\bigl(n_{\ell i}F^{\ell}-n_{\ell j}F_{\mathrm o}^{\ell}\bigr)c_{\ell j}=0 .
$$

Between occupied and empty functions the operator of the occupied one stands alone. The term with $t_n$ belongs to a single term in place of the mean, whose energy is $E_{\mathrm{av}}+t_nF^2$ with $F^2=\mathsf R^2(\mathrm{oo};\mathrm{oo})=\sum_{ab}c_{\mathrm o,a}c_{\mathrm o,b}Y_{ab}$ of the open function; $t_n=0$ gives the mean itself.

*p shells.* Let $F^0=\mathsf R^0(\mathrm{oo};\mathrm{oo})$. For the real functions $x,y,z$ the integrals follow from [`ATD-EQ-107`](#atd-eq-107): $(xx|xx)=F^0+\tfrac4{25}F^2$, $(xx|yy)=F^0-\tfrac2{25}F^2$, $(xy|xy)=\tfrac3{25}F^2$. The mean over the 15 pairs of spin orbitals is $F^0-\tfrac2{25}F^2$. Determinants with the largest spin projection, $n\uparrow$ in different functions for $n=2,3$, one function filled and the other two $\uparrow$ for $n=4$, span exactly the states of the terms ${}^3P$, ${}^4S$ and ${}^3P$ with this projection: three, one and three of them. Their energies are equal and

<a id="atd-eq-118"></a>
**Equation `ATD-EQ-118`**

$$
E({}^3P,p^2)=E_{\mathrm{av}}-\tfrac3{25}F^2,\qquad E({}^4S,p^3)=E_{\mathrm{av}}-\tfrac9{25}F^2,\qquad E({}^3P,p^4)=E_{\mathrm{av}}-\tfrac3{25}F^2 .
$$

$p^1$ and $p^5$ have one term, so that $t_1=t_5=0$. All this is for one open shell and one common set of radial functions.

## Energy of the first determinant

With $P^{\alpha,\beta}=\tfrac12(D_1\pm M)$ the mixed terms of the exchange energy cancel:

<a id="atd-eq-119"></a>
**Equation `ATD-EQ-119`**

$$
-\tfrac12\sum_{\sigma}\operatorname{Tr}(P^{\sigma}\mathcal K[P^{\sigma}])=-\tfrac14\operatorname{Tr}(D_1\mathcal K[D_1])-\tfrac14\operatorname{Tr}(M\mathcal K[M]) .
$$

The first term belongs to the closed-shell functional $E[D_1]$, so that [`UHF-EQ-003`](../../formulation/scf/hartree-fock.md#uhf-eq-003) is $E[D_1]-\tfrac14\operatorname{Tr}(M\mathcal K[M])$. By [`ATD-EQ-105`](#atd-eq-105) with $\Delta=D_1-P_0$

<a id="atd-eq-120"></a>
**Equation `ATD-EQ-120`**

$$
E[D_1]=E[P_0]+\operatorname{Tr}(\Delta F_0)+\tfrac12\operatorname{Tr}(\Delta G[\Delta]) .
$$

Both together are [`ATD-EQ-011`](../../formulation/scf/atomic-densities.md#atd-eq-011). Nothing is assumed about $P_0$. $\operatorname{Tr}(M\mathcal K[M])$ is the integral of $[\sum_{\mu\nu}M_{\mu\nu}\phi_\mu(\mathbf r_1)\phi_\nu(\mathbf r_2)]^2/\lVert\mathbf r_1-\mathbf r_2\rVert$ and not negative, so the last term never raises the energy. $\operatorname{Tr}(\Delta G[\Delta])$ has no fixed sign, and $P_0$ is in general no density of a determinant, so that neither $E[P_0]$ nor its linear correction bounds anything.

*No projector.* $P_0SP_0\ne2P_0$ in general, for two reasons: fractional occupations, and the overlap of functions on different atoms. Two equal closed shells on two atoms with the overlap $S_{12}$ have the occupations $2(1\pm S_{12})$ in the metric of the molecule. So $P_0$ cannot take the place of orbitals, and its commutator with $F_0$ is in general no derivative of an admissible energy. This is why the pair $(F_0,P_0)$ does not enter the history of DIIS.

*Number of electrons.* $P_0$ has blocks on the atoms only, hence $\operatorname{Tr}(P_0S)=\sum_A\operatorname{Tr}(P^AS_{AA})$, which is [`ATD-EQ-010`](../../formulation/scf/atomic-densities.md#atd-eq-010).

<a id="invariance-derivation"></a>
## Symmetry of the start

Let $g$ carry nucleus $A$ to $\pi_g(A)$. $T_g$ carries the shells of $A$ to those of $\pi_g(A)$ with $D^{\ell}(g)$ inside each shell. Both nuclei have the same $\varrho^{\ell}$ by [`ATD-AS-003`](../../formulation/scf/atomic-densities.md#atd-as-003), therefore

<a id="atd-eq-121"></a>
**Equation `ATD-EQ-121`**

$$
(T_gP_0T_g^T)_{\pi_g(A),\pi_g(A)}=\varrho^{\ell}\otimes D^{\ell}(g)D^{\ell}(g)^T=\varrho^{\ell}\otimes\mathbf 1=(P_0)_{\pi_g(A),\pi_g(A)}
$$

in the space of each $\ell$, and all other blocks are zero on both sides. For Cartesian functions with $\ell\ge2$ the matrix $T_g$ is in general not orthogonal; permutations of the axes with signs are exceptions. By [`SYM-EQ-006`](../../formulation/symmetry/point-groups.md#sym-eq-006), $T_g^{\mathrm{cart}}\mathsf U^{(\ell)}=\mathsf U^{(\ell)}D^{\ell}(g)$, and

<a id="atd-eq-122"></a>
**Equation `ATD-EQ-122`**

$$
T_g^{\mathrm{cart}}\mathsf U^{(\ell)}\mathsf U^{(\ell)T}(T_g^{\mathrm{cart}})^T=\mathsf U^{(\ell)}D^{\ell}(g)D^{\ell}(g)^T\mathsf U^{(\ell)T}=\mathsf U^{(\ell)}\mathsf U^{(\ell)T} .
$$

The invariance of the integrals carries this over to $F_0$ as for every invariant density, [`SYM-EQ-010`](../../formulation/symmetry/point-groups.md#sym-eq-010).

<a id="atoms-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_averaged_atom.py`](../../../tools/symbolic/verify_averaged_atom.py) (CTest `symbolic-averaged-atom`) and [`verify_density_start.py`](../../../tools/symbolic/verify_density_start.py) (`symbolic-density-start`). The model atom has shells s, s, p, p, d with free numbers for the radial integrals, angular parts from polynomials on the sphere, and fractional occupations. Finite evidence where no range is given.

| ID | Transformation | Check |
| --- | --- | --- |
| `ATD-TR-001` | [`GBS-EQ-005`](../../formulation/basis/gaussian-basis.md#gbs-eq-005), [`GBS-EQ-011`](../../formulation/basis/gaussian-basis.md#gbs-eq-011) → [`ATD-EQ-101`](#atd-eq-101), [`ATD-EQ-102`](#atd-eq-102) | Orthonormal harmonics and normalization, $\ell\le6$ |
| `ATD-TR-002` | [`ATD-EQ-103`](#atd-eq-103), [`ATD-EQ-104`](#atd-eq-104) → [`ATD-EQ-003`](../../formulation/scf/atomic-densities.md#atd-eq-003) | Sum of squares as a polynomial, $\ell\le6$; rational rotations with and without inversion, $\ell\le3$. Control: one occupied component |
| `ATD-TR-003` | [`RHF-EQ-001`](../../formulation/scf/hartree-fock.md#rhf-eq-001) → [`ATD-EQ-105`](#atd-eq-105), [`ATD-EQ-106`](#atd-eq-106) → [`ATD-EQ-004`](../../formulation/scf/atomic-densities.md#atd-eq-004) to [`ATD-EQ-006`](../../formulation/scf/atomic-densities.md#atd-eq-006) | Full matrices of the model: block form, derivative in a random direction, rotation with its sign, energy. Controls: a density that is no sphere; $2\ell+1$ left out |
| `ATD-TR-004` | [`ATD-EQ-107`](#atd-eq-107), [`ATD-EQ-108`](#atd-eq-108) → [`ATD-EQ-109`](#atd-eq-109), [`ATD-EQ-110`](#atd-eq-110) | Radial form against the full sums, s, p and d |
| `ATD-TR-005` | [`ATD-EQ-112`](#atd-eq-112) | Against the integral of three Legendre polynomials, $\ell,\ell'\le6$, every $k$ |
| `ATD-TR-006` | [`ATD-EQ-111`](#atd-eq-111) → [`ATD-EQ-113`](#atd-eq-113) to [`ATD-EQ-115`](#atd-eq-115) | Inner integral by its derivative, outer integral term by term, kinetic energy |
| `ATD-TR-007` | Determinants → [`ATD-EQ-116`](#atd-eq-116) to [`ATD-EQ-118`](#atd-eq-118) | Mean over **all** determinants of $p^n$ and $d^n$ for every $n$; derivative of the energy for a closed and an open p shell; terms of $p^2$, $p^3$, $p^4$ |
| `ATD-TR-008` | [`ATD-EQ-001`](../../formulation/scf/atomic-densities.md#atd-eq-001), [`ATD-EQ-002`](../../formulation/scf/atomic-densities.md#atd-eq-002) | Against the placing of one electron after the other, $Z=1$ to 118 |
| `ATD-TR-009` | [`ATD-EQ-119`](#atd-eq-119), [`ATD-EQ-120`](#atd-eq-120) → [`ATD-EQ-011`](../../formulation/scf/atomic-densities.md#atd-eq-011) | Nested, general and equal spin densities with a random $P_0$. Control: without the last term |
| `ATD-TR-010` | [`ATD-EQ-121`](#atd-eq-121), [`ATD-EQ-122`](#atd-eq-122) → [`ATD-EQ-008`](../../formulation/scf/atomic-densities.md#atd-eq-008), [`ATD-EQ-012`](../../formulation/scf/atomic-densities.md#atd-eq-012) | Three nuclei and a mirror plane, both kinds of functions with an occupied d shell; the Fock matrix with s and p. Controls: different densities on equivalent nuclei; equal occupation of Cartesian functions |
| `ATD-TR-011` | [`ATD-EQ-009`](../../formulation/scf/atomic-densities.md#atd-eq-009) → [`ATD-EQ-010`](../../formulation/scf/atomic-densities.md#atd-eq-010) | Atoms of different sizes with overlap between them |

Not checked by them: f functions in the two-electron part, convergence of the iteration, rounding.
