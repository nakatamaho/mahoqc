# Orbital response with one set of orbitals and two kinds of rotations

M10, part B2, ROHF. Independent derivation, proposed on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. The results are in the [formulation](../../formulation/gradients/rohf-response.md). It uses the method and the equations of the [derivation for RHF and UHF](orbital-response.md); published equations are compared [afterwards](../../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`RSP-EQ-112`](#rsp-eq-112) | Lagrangian | [`RSP-EQ-112`](#rsp-eq-112) |
| [`RSP-EQ-113`](#rsp-eq-113) | Two kinds of variations | [`RSP-EQ-113`](#rsp-eq-113) |
| [`RSP-EQ-114`](#rsp-eq-114) | Condition for a frozen–active pair of one spin | [`RSP-EQ-013`](../../formulation/gradients/rohf-response.md#rsp-eq-013) |
| [`RSP-EQ-115`](#rsp-eq-115) | Condition for a common rotation | [`RSP-EQ-014`](../../formulation/gradients/rohf-response.md#rsp-eq-014) |
| [`RSP-EQ-116`](#rsp-eq-116) | Conditions and energy along a common rotation | [`RSP-EQ-016`](../../formulation/gradients/rohf-response.md#rsp-eq-016) |
| [`RSP-EQ-117`](#rsp-eq-117) | Antisymmetric part of the response matrix at a residual | [`RSP-EQ-015`](../../formulation/gradients/rohf-response.md#rsp-eq-015) |
| [`RSP-EQ-118`](#rsp-eq-118) | Antisymmetric part of the generalized matrix at a residual | [`RSP-EQ-118`](#rsp-eq-118) |
| [`RSP-EQ-119`](#rsp-eq-119) | Energy near the stationary point | [`RSP-EQ-019`](../../formulation/gradients/rohf-response.md#rsp-eq-019) |
| [`RSP-EQ-120`](#rsp-eq-120) | Closed shell: difference of the right-hand sides | [`RSP-EQ-120`](#rsp-eq-120) |

<a id="assumptions"></a>
## Assumptions

[RSP-AS-003](orbital-response.md#rsp-as-003) on fixed retained and frozen sets holds, with the semicanonical levels of each spin and the full occupied space of the spin. In addition:

- <a id="rsp-as-005"></a>**RSP-AS-005 (stationary ROHF branch).** The high-spin determinant fulfils $g_{rp}=0$, [`RSP-EQ-012`](../../formulation/gradients/rohf-response.md#rsp-eq-012), and belongs to a branch that depends differentiably on $x$. The numbers of closed and open orbitals are fixed. For each spin the occupied semicanonical levels lie below the virtual ones. Real orbitals. Statements at a nonzero residual are marked.
- <a id="rsp-as-006"></a>**RSP-AS-006 (regular response).** The matrix of [`RSP-EQ-016`](../../formulation/gradients/rohf-response.md#rsp-eq-016) has an inverse. It implies the branch of RSP-AS-005 for fixed sets.
- <a id="rsp-as-007"></a>**RSP-AS-007 (correlation energy).** As [RSP-AS-004](orbital-response.md#rsp-as-004), evaluated in the semicanonical orbitals of each spin, but $D^{(0)}$ **has** an occupied–virtual block; rows and columns of frozen orbitals are zero. For the second-order energy of ROHF this is shown in [`MPG-EQ-101`](../mp2/mp2-densities.md#mpg-eq-101) to [`MPG-EQ-104`](../mp2/mp2-densities.md#mpg-eq-104); the relation [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005) holds with the full $f$ and at every residual.

## Two sets of orbitals in one Lagrangian

The determinant depends on the common orbitals $C$ alone. The semicanonical orbitals $C^{\sigma}=CU^{\sigma}$ enter through the correlation energy, which depends on them only by **which** orbitals are frozen. So the conditions are: $g_{rp}=0$ for the common orbitals, $f^{\sigma}_{mi}=0$ for the semicanonical ones of each spin, and orthonormality of $C$, once for both spins:

<a id="rsp-eq-112"></a>
**Equation `RSP-EQ-112`**

$$
\begin{aligned}
\mathcal L={}&E_{\mathrm{HF}}[C]+\mathcal J[C^{\alpha},C^{\beta}]+2\sum_{\sigma}\sum_{m,i}^{\mathrm{act}}D^{\sigma}_{mi}f^{\sigma}_{mi}+2\sum_{rp}z_{rp}g_{rp}-\sum_{pq}\Omega_{pq}(S_{pq}-\delta_{pq})\\
={}&E_{\mathrm{HF}}+\mathcal J_t+\sum_{\sigma}\Bigl\{\sum_{pq}D'^{\sigma}_{pq}f^{\sigma}_{pq}+\sum_{pq}Z^{\sigma}_{pq}\check f^{\sigma}_{pq}\Bigr\}-\sum_{pq}\Omega_{pq}(S_{pq}-\delta_{pq}) .
\end{aligned}
$$

The second line uses $2\sum_{rp}z_{rp}g_{rp}=\sum_{\sigma}\sum_{pq}Z^{\sigma}_{pq}\check f^{\sigma}_{pq}$, which follows from the definitions of $g$ and $Z^{\sigma}$: a multiplier of a rotation that moves both spins appears in both matrices. With $D^{\sigma}=D'^{\sigma}+U^{\sigma T}Z^{\sigma}U^{\sigma}$ the braces are $\sum D^{\sigma}_{pq}f^{\sigma}_{pq}$.

## Two kinds of variations

(i) *All coefficients.* Let $\delta C=CK$ with an arbitrary $K$ and fixed $U^{\sigma}$. Then $\delta C^{\sigma}=C^{\sigma}(U^{\sigma T}KU^{\sigma})$. Every term changes as in [`RSP-EQ-102`](orbital-response.md#rsp-eq-102), whose derivation holds for each spin and any symmetric $D$; the occupations $n^{\sigma}$ commute with $U^{\sigma}$.
(ii) *Semicanonical orbitals alone.* Let $\delta C^{\sigma}=C^{\sigma}\omega^{\sigma}$ with $\omega^{\sigma}$ inside the occupied and inside the virtual space of one spin and $C$ fixed. The determinant, $F^{\sigma}$ and the terms with $z$ do not change:

<a id="rsp-eq-113"></a>
**Equation `RSP-EQ-113`**

$$
\begin{aligned}
\text{(i)}\quad\delta\mathcal L&=\sum_{pq}K_{pq}\Bigl(\sum_{\sigma}\check{\mathcal X}^{\sigma}_{pq}-2\Omega_{pq}\Bigr),\qquad\check{\mathcal X}^{\sigma}=U^{\sigma}\mathcal X^{\sigma}U^{\sigma T},\\
\text{(ii)}\quad\delta\mathcal L&=\sum_{pq}\omega^{\sigma}_{pq}\bigl(\Theta^{\sigma}+2f^{\sigma}D'^{\sigma}\bigr)_{pq} .
\end{aligned}
$$

Here $p,q$ run over all orbitals. $\mathcal X^{\sigma}$ holds the whole $D^{\sigma}$, but (ii) holds $D'$ only. $\mathcal X$ may have an AO row in (i), for changes that leave the retained space. For antisymmetric $\omega$ (ii) must vanish; for all $K$ (i) must vanish, so that $\sum_{\sigma}\check{\mathcal X}^{\sigma}$ is symmetric and equal to $2\Omega$. Nothing requires $\mathcal X^{\sigma}$ of one spin to be symmetric.

## Rotations of the semicanonical orbitals

Inside the active occupied and inside the virtual space the antisymmetric part of $\Theta+2fD'$ is zero by [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005): the frozen–active block of $D'$ does not enter, since $f_{mi}=0$. Between two frozen orbitals $\Theta$ vanishes, and so do $D'_{mm'}$ and $D'_{am}$. For $m$ frozen and $i$ active $\Theta_{im}=0$ and $D'_{am}=0$; $f$ is diagonal inside the occupied space:

<a id="rsp-eq-114"></a>
**Equation `RSP-EQ-114`**

$$
0=\Theta_{mi}+2(fD')_{mi}-2(fD')_{im}=\Theta_{mi}+2\sum_af_{ma}D^{(0)}_{ai}-2(\epsilon_i-\epsilon_m)D_{mi} .
$$

This gives [`RSP-EQ-013`](../../formulation/gradients/rohf-response.md#rsp-eq-013). The new term exists because a frozen orbital still has a coupling $f_{ma}$ and the active singles do not vanish. $\mathbf z$ does not appear: the conditions with $z$ belong to the common orbitals, which (ii) leaves alone. If the $\omega$ of a spin were derived from the full $\mathcal X^{\sigma}$, products $f_{ma}Z_{ai}$ would enter wrongly.

## Common rotations

Take the antisymmetric part of $\sum_{\sigma}\check{\mathcal X}^{\sigma}$ for a pair $(r,p)$. $n^{\sigma}_p-n^{\sigma}_r$ is one for $\sigma\in\varsigma(rp)$ and zero otherwise, and with $[f,D]=fD-Df$

<a id="rsp-eq-115"></a>
**Equation `RSP-EQ-115`**

$$
\begin{aligned}
0={}&\sum_{\sigma}\bigl(\check{\mathcal X}^{\sigma}_{rp}-\check{\mathcal X}^{\sigma}_{pr}\bigr)\\
={}&2g_{rp}+\sum_{\sigma}\Bigl\{U^{\sigma}\bigl(\Theta^{\sigma}-\Theta^{\sigma T}+2[f^{\sigma},D'^{\sigma}]\bigr)U^{\sigma T}+2[\check f^{\sigma},Z^{\sigma}]\Bigr\}_{rp}+2\sum_{\sigma\in\varsigma(rp)}\bigl(\check G^{\sigma}[D']+\check G^{\sigma}[Z]\bigr)_{rp} .
\end{aligned}
$$

For $\sigma\notin\varsigma(rp)$ both orbitals are occupied, or both virtual, in that spin. The first term in the braces is then zero by the last section, so that its sum runs over $\varsigma(rp)$ too. The commutator with $Z^{\sigma}$ has no such property and keeps both spins. With $g_{rp}=0$ and $\hat f=\check f$ this is $\mathbf A\mathbf z=\mathbf y$ of
[`RSP-EQ-014`](../../formulation/gradients/rohf-response.md#rsp-eq-014) and [`RSP-EQ-016`](../../formulation/gradients/rohf-response.md#rsp-eq-016). Inserting a unit vector for $z_{sq}$ gives the elements [`RSP-EQ-017`](../../formulation/gradients/rohf-response.md#rsp-eq-017).

Inside a class $n_r=n_p$ for both spins and only $\sum_{\sigma}[\check f^{\sigma},Z^{\sigma}]$ remains. For two closed orbitals it holds $\sum_{\mathrm v}(\check f^{\alpha}+\check f^{\beta})_{\mathrm{cv}}z_{\mathrm{vc'}}$ and $\sum_{\mathrm o}\check f^{\beta}_{\mathrm{co}}z_{\mathrm{oc'}}$, each with its transpose, for two open ones $\check f^{\beta}_{\mathrm{oc}}$ and $\check f^{\alpha}_{\mathrm{ov}}$, for two virtual ones $(\check f^{\alpha}+\check f^{\beta})_{\mathrm{vc}}$ and $\check f^{\alpha}_{\mathrm{vo}}$. All are conditions and vanish. The whole matrix is therefore symmetric.

## Meaning and symmetry of the response matrix

For a common rotation $\delta C=C\kappa$, $\kappa_{rp}=-\kappa_{pr}$, the change of the density in spin $\sigma$ is $[\kappa,n^{\sigma}]$ in the common orbitals. This matrix is symmetric, and its elements are $\kappa_{rp}$ for $\sigma\in\varsigma(rp)$ and zero otherwise: it is $Z^{\sigma}$ with $\kappa$ in place of $z$. The Fock matrix changes by $[\check f^{\sigma},\kappa]+\check G^{\sigma}[Z]$. Of $[\check f^{\sigma},\kappa]_{rp}$ summed over $\varsigma(rp)$ and $[\check f^{\sigma},Z^{\sigma}]_{rp}$ summed over both spins the difference consists of conditions $g$, as inspection of the three kinds of pairs shows. At a stationary determinant therefore

<a id="rsp-eq-116"></a>
**Equation `RSP-EQ-116`**

$$
\delta g_{rp}=(\mathbf A\boldsymbol\kappa)_{rp},\qquad
E_{\mathrm{HF}}[Ce^{\eta\kappa}]=E_{\mathrm{HF}}+2\eta\,\boldsymbol\kappa^{T}\mathbf g+\eta^2\,\boldsymbol\kappa^{T}\mathbf A\boldsymbol\kappa+O(\eta^3) .
$$

The energy holds at a residual too, with the physical Fock matrices in $\mathbf A$. Its second-order term is $\sum_{\sigma}\{\tfrac12\operatorname{tr}\check f^{\sigma}[\kappa,[\kappa,n^{\sigma}]]+\tfrac12\operatorname{tr}\check G^{\sigma}[Z]Z^{\sigma}\}$; with $\operatorname{tr}A[B,C]=\operatorname{tr}[A,B]C$ the first part is $\tfrac12\sum_{\sigma}\operatorname{tr}[\check f^{\sigma},\kappa]Z^{\sigma}=-\tfrac12\sum_{\sigma}\operatorname{tr}\kappa[\check f^{\sigma},Z^{\sigma}]$, which is $\sum_{rp}\kappa_{rp}\sum_{\sigma}[\check f^{\sigma},Z^{\sigma}]_{rp}$.

*Symmetry.* The two-electron part of $\mathbf A$ is symmetric. For the commutator part write two vectors $\mathbf u,\mathbf v$ as antisymmetric matrices $\kappa_u,\kappa_v$. As in the last lines it is

- $c(\mathbf u,\mathbf v)=-\tfrac12\sum_{\sigma}\operatorname{tr}\kappa_u[\check f^{\sigma},[\kappa_v,n^{\sigma}]]=-\tfrac12\sum_{\sigma}\operatorname{tr}[[\kappa_u,\check f^{\sigma}],\kappa_v]\,n^{\sigma}$, and with the identity of Jacobi
- $c(\mathbf u,\mathbf v)-c(\mathbf v,\mathbf u)=-\tfrac12\sum_{\sigma}\operatorname{tr}[[\kappa_u,\kappa_v],\check f^{\sigma}]\,n^{\sigma}=-\tfrac12\operatorname{tr}[\kappa_u,\kappa_v]\sum_{\sigma}[\check f^{\sigma},n^{\sigma}]$.

The antisymmetric matrix $\sum_{\sigma}[\check f^{\sigma},n^{\sigma}]$ has the elements $g_{rp}$ in $rp$, $-g_{rp}$ in $pr$ and zero inside the classes. The trace of a product of two antisymmetric matrices is $-2$ times the sum over the pairs $rp$:

<a id="rsp-eq-117"></a>
**Equation `RSP-EQ-117`**

$$
\mathbf u^{T}\mathbf A\mathbf v-\mathbf v^{T}\mathbf A\mathbf u=\sum_{rp}g_{rp}\,[\kappa_u,\kappa_v]_{rp}\qquad(\mathbf A\ \text{with the physical}\ \check f).
$$

The matrix is symmetric at a stationary determinant. If only two classes exist, $[\kappa_u,\kappa_v]$ has no element between them and $\mathbf A$ is symmetric at every residual; with three classes it is not. Since the right-hand side holds the Fock matrices only through $g$, any symmetric matrices with $g=0$ make $\mathbf A$ symmetric.
[`RSP-EQ-015`](../../formulation/gradients/rohf-response.md#rsp-eq-015) takes the ones that differ from $\check f$ in the conditions alone and shares the correction of the closed–virtual block equally between the spins. Of all symmetric matrices with $g=0$ these are the closest to $\check f$ in the sum of the squares of all elements in the common orbitals.
Let $\hat f^{\sigma}-\check f^{\sigma}$, taken at the determinant in question, be added to the energy functional as a **fixed** one-electron operator of each spin. The determinant is then stationary, the two-electron part is unchanged, and [`RSP-EQ-116`](#rsp-eq-116) shows that $\mathbf A$ with $\hat f$ is half the matrix of second derivatives of this functional. The energy alone gives at a residual the symmetric part of the matrix with $\check f$, which with three classes is another one.

## Derivative

As for [`RSP-EQ-106`](orbital-response.md#rsp-eq-106). Follow the branch with $C(x)$ and $U^{\sigma}(x)$. All conditions hold on it, so that $\mathcal L=E$, and changes of amplitudes and multipliers do not contribute. $U^{\sigma\prime}$ is a variation (ii) and has no effect, the frozen–active rotation included. For $C'=CK+U_{\mathrm d}V$ the antisymmetric part of $K$ has no effect, since $\sum_{\sigma}\check{\mathcal X}^{\sigma}$ is symmetric; the symmetric part is $-\tfrac12S^x$ and gives $-\sum\Omega_{pq}S^x_{pq}$ with
$\Omega=\tfrac14\sum_{\sigma}(\check{\mathcal X}^{\sigma}+\check{\mathcal X}^{\sigma T})$. The part along the dropped modes gives [`RSP-EQ-107`](orbital-response.md#rsp-eq-107) with $\sum_{\sigma}\mathcal X^{\sigma}C^{\sigma T}$. For the reference part of $\Omega$ [`GRD-EQ-107`](hartree-fock-gradients.md#grd-eq-107) shows that the form with $P^{\sigma}F^{\sigma}P^{\sigma}$ is the same at a stationary determinant.

## Finite residuals

Let $\mathbf A$ contain $\hat f$, and let the determinant be arbitrary with semicanonical orbitals, amplitudes that solve their equations and [`RSP-EQ-013`](../../formulation/gradients/rohf-response.md#rsp-eq-013). In [`RSP-EQ-115`](#rsp-eq-115) write $\check f=\hat f+(\check f-\hat f)$. The parts with $\hat f$ give $-2(\mathbf y-\mathbf A\mathbf z)$ for a pair and zero inside the classes, because $\hat f$ fulfils the conditions. $2g_{rp}$ is $2\sum_{\sigma}[\check f^{\sigma}-\hat f^{\sigma},n^{\sigma}]_{rp}$. For **every** $\mathbf z$

<a id="rsp-eq-118"></a>
**Equation `RSP-EQ-118`**

$$
\sum_{\sigma}\bigl(\check{\mathcal X}^{\sigma}-\check{\mathcal X}^{\sigma T}\bigr)=2\sum_{\sigma}[\check f^{\sigma}-\hat f^{\sigma},\,n^{\sigma}+Z^{\sigma}]\ -\ 2(\mathbf y-\mathbf A\mathbf z)\ \text{in the elements }rp,\quad+\,2(\mathbf y-\mathbf A\mathbf z)\ \text{in }pr .
$$

It takes the place of [`RSP-EQ-111`](orbital-response.md#rsp-eq-111). If $f^{\sigma}$ is diagonal inside the spaces up to rounding only, with $\delta^{\sigma}$ its difference there from the levels, the elements of $2[\delta^{\sigma},D'^{\sigma}]$ inside the occupied and inside the virtual space of each spin are added, turned to the common orbitals. Its other elements are contained in $\mathbf y$.

The solution of $\mathbf A\mathbf z=\mathbf y$ therefore does **not** make the summed matrix symmetric at a residual. Multipliers that do so for the pairs solve another equation, with the physical $\check f$ and $\mathbf y-\mathbf g$; inside the classes the matrix then still has an antisymmetric part. Symmetry determines $\mathbf z$ at a stationary determinant only.

For the energy let the common orbitals be $C^{\ast}e^{\kappa}$ with $\kappa=O(r_{\mathrm F})$. Frame and smoothness are those of [`RSP-EQ-109`](orbital-response.md#rsp-eq-109), here for the common orbitals inside the classes and the semicanonical ones inside the spaces. The semicanonical step is exact for every determinant, so the conditions of the core hold and $\mathcal L(C,\bar z)=E_{\mathrm{raw}}+2\sum\bar z_{rp}g_{rp}$:

<a id="rsp-eq-119"></a>
**Equation `RSP-EQ-119`**

$$
E_{\mathrm{raw}}+2\sum_{rp}\bar z_{rp}g_{rp}-E=O(\kappa^2)+2\sum_{rp}(\bar z_{rp}-z^{\ast}_{rp})g_{rp} .
$$

$\bar z-z^{\ast}$ is $O(r_{\mathrm F})+O(s_z)$ for a bounded inverse, also with $\hat f$ in the matrix, since $\hat f-\check f=O(r_{\mathrm F})$. The singles are not part of this correction: they multiply elements $f_{ia}$ that the energy contains already.

*Closed shell.* Without open orbitals $g=2f$ for the pairs vc, $\hat f_{\mathrm{vc}}=0$, and in the same orbitals $\mathbf A$ is twice the matrix of [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006). The right-hand sides differ, for the **same** $D'$, by

<a id="rsp-eq-120"></a>
**Equation `RSP-EQ-120`**

$$
y^{\mathrm{ROHF}}_{rp}-y^{\mathrm{RHF}}_{rp}=-\sum_{\sigma}\bigl(U^{\sigma}[f^{\sigma},D'^{\sigma}]U^{\sigma T}\bigr)_{rp} ,
$$

with $y^{\mathrm{RHF}}$ the right-hand side of [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006), summed over the spins, evaluated with the $D'$ of the ROHF equations and turned to the common orbitals. At a stationary determinant the singles vanish and the virtual–closed block of the commutator is zero, though the whole commutator need not vanish; $\mathbf z$ is then half of that of RHF. At a residual this holds only up to terms of first order: the part of the block with the occupied and virtual blocks of $D'$ is $f_{ai}$ times numbers of order one, hence of first order.
The part of the singles is $(\epsilon_a-\epsilon_i)t_i^a$ for an active $i$; together with $G[D']$ of the singles it is $\mathbf A$ applied to them, to first order. $\mathbf z$ changes by $-t_i^a$, which cancels the $t_i^a$ in $D_{ai}$: the relaxed density feels the singles in second order only.

<a id="rohf-rsp-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_rohf_response.py`](../../../tools/symbolic/verify_rohf_response.py) (four CTests, `symbolic-rohf-response`, `symbolic-rohf-residual`, `symbolic-rohf-derivative`, `symbolic-rohf-derivative-six`). The reference differentiates orbitals, amplitudes and energies as in [part B](orbital-response.md#rsp-checks), with one rotation for both spins that follows from the three conditions. It differentiates the conditions of stationarity and of the core directly and uses no multiplier and no product with the response matrix; the conditions [`RSP-EQ-012`](../../formulation/gradients/rohf-response.md#rsp-eq-012), the models and the spin conventions are common to both sides. Finite evidence for models with four to six orbitals, up to two open ones, cores of both spins and one or two dropped modes. One model freezes orbitals that are not the lowest: it is outside [RSP-AS-003](orbital-response.md#rsp-as-003) and tests the algebra with divisors that are only nonzero.

| ID | Transformation | Check |
| --- | --- | --- |
| `RSP-TR-009` | [`RSP-EQ-112`](#rsp-eq-112) → [`RSP-EQ-113`](#rsp-eq-113) | Exact derivatives of a polynomial for both kinds of changes, arbitrary multipliers, that of the orthonormality included, at a residual. Control: the common multipliers in (ii) |
| `RSP-TR-010` | [`RSP-EQ-114`](#rsp-eq-114), [`RSP-EQ-115`](#rsp-eq-115) → [`RSP-EQ-013`](../../formulation/gradients/rohf-response.md#rsp-eq-013), [`RSP-EQ-014`](../../formulation/gradients/rohf-response.md#rsp-eq-014), [`RSP-EQ-016`](../../formulation/gradients/rohf-response.md#rsp-eq-016), [`RSP-EQ-018`](../../formulation/gradients/rohf-response.md#rsp-eq-018) | Both symmetry conditions. Controls: one spin alone, other multipliers, a core without the singles |
| `RSP-TR-011` | [`RSP-EQ-116`](#rsp-eq-116) → [`RSP-EQ-016`](../../formulation/gradients/rohf-response.md#rsp-eq-016), [`RSP-EQ-017`](../../formulation/gradients/rohf-response.md#rsp-eq-017) | Change of the three conditions along a rotation; elements against one Fock build; second-order term of the energy |
| `RSP-TR-012` | [`RSP-EQ-117`](#rsp-eq-117) → [`RSP-EQ-015`](../../formulation/gradients/rohf-response.md#rsp-eq-015) | Antisymmetric part at a residual for two and three classes; what the projection takes off; the projected matrix is symmetric and half the second derivatives of the energy with the fixed operators added. Controls: average with the transpose; second derivatives of the energy alone |
| `RSP-TR-013` | [`RSP-EQ-018`](../../formulation/gradients/rohf-response.md#rsp-eq-018) → [`RSP-EQ-007`](../../formulation/gradients/orbital-response.md#rsp-eq-007), [`RSP-EQ-008`](../../formulation/gradients/orbital-response.md#rsp-eq-008), [`RSP-EQ-009`](../../formulation/gradients/orbital-response.md#rsp-eq-009) | Derivative of the energy, ten cases; one-electron operator alone. Control: 17 factors and signs, one at a time |
| `RSP-TR-014` | [`RSP-EQ-118`](#rsp-eq-118) | At a residual, for multipliers that do not solve their equation; all electrons frozen: M5. Multipliers that make the pair elements symmetric. Control: they solve the response equation |
| `RSP-TR-015` | [`RSP-EQ-119`](#rsp-eq-119) → [`RSP-EQ-019`](../../formulation/gradients/rohf-response.md#rsp-eq-019) | First-order coefficient of the corrected energy is zero. The form with all of $D$ is wrong by $2E_{\mathrm S}$ |
| `RSP-TR-016` | [`RSP-EQ-120`](#rsp-eq-120) | Closed shell against part B, stationary and at a residual; right-hand side and $\mathbf z$ against those of [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006), formed apart from one summed density; orders one and two from the ratio of exact differences at residuals of $2^{-20}$ and $2^{-21}$ |
| `RSP-TR-017` | [`RSP-EQ-110`](orbital-response.md#rsp-eq-110) | An open $\pi$ orbital with singles: null vector, two solutions, one derivative, two densities |
