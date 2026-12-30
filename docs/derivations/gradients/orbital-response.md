# From a stationary Lagrangian to the relaxed and the energy-weighted density

M10, part B, RHF and UHF. Independent derivation, proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. The results are in the [formulation](../../formulation/gradients/orbital-response.md). The idea to replace a nonvariational energy by a Lagrangian and to solve one
equation for its multipliers is that of the [sources](../../notes/mp2/m10-mp2-gradients-notes.md#gradient-sources); the steps below are worked out from the MahoQC equations and compared with the papers [afterwards](../../notes/mp2/m10-mp2-gradients-notes.md#gradient-comparison).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`RSP-EQ-101`](#rsp-eq-101) | Lagrangian | [`RSP-EQ-101`](#rsp-eq-101) |
| [`RSP-EQ-102`](#rsp-eq-102) | Its variation with the coefficients | [`RSP-EQ-002`](../../formulation/gradients/orbital-response.md#rsp-eq-002) |
| [`RSP-EQ-103`](#rsp-eq-103) | Fock matrix along a rotation | [`RSP-EQ-005`](../../formulation/gradients/orbital-response.md#rsp-eq-005) |
| [`RSP-EQ-104`](#rsp-eq-104) | Condition for a frozen–active pair | [`RSP-EQ-003`](../../formulation/gradients/orbital-response.md#rsp-eq-003) |
| [`RSP-EQ-105`](#rsp-eq-105) | Condition for a virtual–occupied pair | [`RSP-EQ-004`](../../formulation/gradients/orbital-response.md#rsp-eq-004) |
| [`RSP-EQ-106`](#rsp-eq-106) | Total derivative in the retained space | [`RSP-EQ-009`](../../formulation/gradients/orbital-response.md#rsp-eq-009) |
| [`RSP-EQ-107`](#rsp-eq-107) | Part of the dropped modes | [`RSP-EQ-008`](../../formulation/gradients/orbital-response.md#rsp-eq-008) |
| [`RSP-EQ-108`](#rsp-eq-108) | Closed-shell reduction | [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006) |
| [`RSP-EQ-109`](#rsp-eq-109) | Energy near the stationary point | [`RSP-EQ-011`](../../formulation/gradients/orbital-response.md#rsp-eq-011) |
| [`RSP-EQ-110`](#rsp-eq-110) | Conditions along a family of determinants | [`RSP-EQ-110`](#rsp-eq-110) |
| [`RSP-EQ-111`](#rsp-eq-111) | Antisymmetric part at a finite residual | [`RSP-EQ-111`](#rsp-eq-111) |
| [`RSP-EQ-126`](#rsp-eq-126) | Conditions with an occupied–virtual block (M11) | [`RSP-EQ-029`](../../formulation/gradients/orbital-response.md#rsp-eq-029) |
| [`RSP-EQ-127`](#rsp-eq-127) | Effect of the block at a stationary determinant (M11) | [`RSP-EQ-127`](#rsp-eq-127) |
| [`RSP-EQ-128`](#rsp-eq-128) | Closed-shell reduction with the block (M11) | [`RSP-EQ-030`](../../formulation/gradients/orbital-response.md#rsp-eq-030) |
| [`RSP-EQ-129`](#rsp-eq-129) | Antisymmetric part at a finite residual with the block (M11) | [`RSP-EQ-129`](#rsp-eq-129) |

<a id="assumptions"></a>
## Assumptions

- <a id="rsp-as-001"></a>**RSP-AS-001 (stationary branch).** The RHF or UHF determinant is stationary, $f^{\sigma}_{ai}=0$, and belongs to a branch that depends differentiably on the coordinate $x$. The occupied levels of each spin lie below its virtual ones. Real orbitals. Where only first-order statements at a nonzero residual are made, this is said.
- <a id="rsp-as-002"></a>**RSP-AS-002 (regular response).** The matrix $\mathbf A$ of [`RSP-EQ-005`](../../formulation/gradients/orbital-response.md#rsp-eq-005) has an inverse on the rotations that are allowed: for RHF this is the matrix of [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006) for equal rotations of both spins, and nothing is assumed about the others. It implies the differentiable branch of RSP-AS-001 for fixed sets. The [last section](#singular) drops it.
- <a id="rsp-as-003"></a>**RSP-AS-003 (fixed sets).** The retained overlap modes ([GRD-AS-002](hartree-fock-gradients.md#grd-as-002)) and the number of frozen orbitals are the same nearby. For each spin with frozen and active orbitals the highest frozen level lies below the lowest active one. If the cut goes through a degenerate level, the levels alone do not define a core that changes smoothly, and no derivative is claimed.
- <a id="rsp-as-004"></a>**RSP-AS-004 (correlation energy).** The correlation energy is the stationary value of a functional $\mathcal J$ over its own parameters, and these depend differentiably on $x$ and the orbitals; for MP2 this needs denominators that are not zero. It depends on the orbitals through integrals and through $f$ as $\sum_{PQ}D^{(0)}_{PQ}f_{PQ}$, and does not change under rotations inside the active occupied and inside the virtual space of a spin. Its first change with the orbitals at fixed
  $f$ is $\sum_{RP}\Theta_{RP}U_{RP}$, with $\Theta_{RM}=0$ for frozen $M$. For MP2 this is shown in [`MPG-EQ-101`](../mp2/mp2-densities.md#mpg-eq-101) to [`MPG-EQ-104`](../mp2/mp2-densities.md#mpg-eq-104). The equations below assume that $D^{(0)}$ has **no** occupied–virtual block and that its rows and columns of frozen orbitals are zero, as for RHF and UHF.

Spin orbitals are used up to the reduction to closed shells: $I,J,K$ occupied (frozen ones included, unless active is said), $M$ frozen, $A,B$ virtual, $P,Q,R$ general.

## The Lagrangian

The energy at a coordinate $x$ is $E_{\mathrm{HF}}+\mathcal J$ with orbitals that satisfy three kinds of conditions: orthonormality, $f_{AI}=0$ for all occupied $I$, and $f_{MI}=0$ between frozen $M$ and active $I$, which says which orbitals are frozen. Conditions that make $f$ diagonal inside a space are not needed, because by RSP-AS-004 the energy does not depend on them. Give every condition a multiplier:

<a id="rsp-eq-101"></a>
**Equation `RSP-EQ-101`**

$$
\mathcal L=E_{\mathrm{HF}}+\mathcal J+2\sum_{AI}z_{AI}f_{AI}+2\sum_{M,I}^{\mathrm{act}}D_{MI}f_{MI}-\sum_{PQ}\Omega_{PQ}(S_{PQ}-\delta_{PQ}),\qquad \Omega=\Omega^{T}.
$$

With $\mathcal J=\mathcal J_t+\sum D^{(0)}_{PQ}f_{PQ}$, where $\mathcal J_t$ holds the integrals, and $D$ equal to $D^{(0)}$ in its blocks, to $z$ between virtual and occupied and to $D_{MI}$ between frozen and active orbitals, the three terms with $f$ are one: $\sum_{PQ}D_{PQ}f_{PQ}$. The multipliers are a part of a density.

If $\mathcal L$ is stationary with respect to the coefficients, the amplitudes and the multipliers, its value is the energy and its total derivative is the partial one.

## Variation with the coefficients

Let $\delta\chi_P=\sum_R\chi_RU_{RP}$ with arbitrary $U$. In $f_{PQ}=h_{PQ}+\sum_Kn_K\langle PK\Vert QK\rangle$ the outer orbitals and those of the density change. The outer ones give $2\sum_{RP}U_{RP}(fD)_{RP}$. The inner ones give, with the symmetry of $D$ and of real integrals, $2\sum_{RK}U_{RK}n_K\sum_{PQ}D_{PQ}\langle RP\Vert KQ\rangle$. With $G[D]_{RS}=\sum_{PQ}D_{PQ}\langle RP\Vert SQ\rangle$, the
spin-orbital form of [`RSP-EQ-001`](../../formulation/gradients/orbital-response.md#rsp-eq-001), and $\delta E_{\mathrm{HF}}=2\sum_{RP}U_{RP}f_{RP}n_P$ ([`GRD-EQ-102`](hartree-fock-gradients.md#grd-eq-102)):

<a id="rsp-eq-102"></a>
**Equation `RSP-EQ-102`**

$$
\delta\mathcal L=\sum_{RP}U_{RP}\bigl(\mathcal X_{RP}-2\Omega_{RP}\bigr),\qquad
\mathcal X_{RP}=\Theta_{RP}+2n_Pf_{RP}+2(fD)_{RP}+2n_PG[D]_{RP} .
$$

The amplitudes are kept here; their own variation vanishes. The formula holds for any symmetric $D$ and for orthonormal orbitals that need not be stationary. With an AO in place of $R$ the matrix $\mathcal X$, without the term in $\Omega$, covers changes that leave the orbital space, [`RSP-EQ-002`](../../formulation/gradients/orbital-response.md#rsp-eq-002).

$\delta\mathcal L=0$ for all $U$ requires $\mathcal X=2\Omega$, so $\mathcal X$ must be symmetric. Its antisymmetric part determines the multipliers $z$ and $D_{MI}$, **half** its symmetric part is the multiplier $\Omega$ in orbitals. The antisymmetric part inside the active occupied and inside the virtual space is zero by [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005), and between two frozen orbitals because
$\Theta$ and $D$ have no elements there and $f$ and $G$ are symmetric. Two kinds of pairs remain. Canonical orbitals are used from here on.

## Frozen–active pairs

Both orbitals are occupied. The terms $2G[D]_{MI}$ and $2G[D]_{IM}$ are equal and cancel, whatever $z$ is:

<a id="rsp-eq-104"></a>
**Equation `RSP-EQ-104`**

$$
0=\mathcal X_{MI}-\mathcal X_{IM}=\Theta_{MI}-0+2(\epsilon_M-\epsilon_I)D_{MI} .
$$

This is [`RSP-EQ-003`](../../formulation/gradients/orbital-response.md#rsp-eq-003), closed and independent of the response equation. RSP-AS-003 makes the divisor positive. An element $D_{MM'}$ would multiply a condition that nothing needs; it is set to zero.

## Virtual–occupied pairs

First the change of the Fock matrix along a rotation $\delta\chi_I=\sum_B\chi_B\kappa_{BI}$, $\delta\chi_A=-\sum_J\chi_J\kappa_{AJ}$ at a stationary determinant:

<a id="rsp-eq-103"></a>
**Equation `RSP-EQ-103`**

$$
\delta f_{AI}=(\epsilon_A-\epsilon_I)\kappa_{AI}+\sum_{BJ}\bigl(\langle AB\Vert IJ\rangle+\langle AJ\Vert IB\rangle\bigr)\kappa_{BJ}=\sum_{BJ}A_{AI,BJ}\kappa_{BJ} .
$$

The sum is $G[Z]_{AI}$ for the symmetric matrix $Z$ with $\kappa$ in both off-diagonal blocks. In spatial orbitals of each spin $\langle AB\Vert IJ\rangle+\langle AJ\Vert IB\rangle$ becomes $2(ai|bj)-(aj|ib)-(ab|ij)$ for equal and $2(ai|bj)$ for different spins, [`RSP-EQ-005`](../../formulation/gradients/orbital-response.md#rsp-eq-005). Since $2f_{AI}$ is the derivative of $E_{\mathrm{HF}}$ along $\kappa_{AI}$, $2\mathbf A$ is its
matrix of second derivatives, symmetric at a stationary point. For a closed shell and equal rotations of both spins the second derivatives are **four** times the matrix of [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006). (Canonical levels make the first term diagonal; in other orbitals it is $\sum_Bf_{AB}\kappa_{BI}-\sum_J\kappa_{AJ}f_{JI}$.)

Now the condition. $n_I=1$, $n_A=0$, and $f$ is diagonal:

<a id="rsp-eq-105"></a>
**Equation `RSP-EQ-105`**

$$
0=\mathcal X_{AI}-\mathcal X_{IA}=\Theta_{AI}-\Theta_{IA}+2(\epsilon_A-\epsilon_I)z_{AI}+2G[D]_{AI} .
$$

Split $D$ into $D'$, the part without $z$, and $Z$. Then $(\epsilon_A-\epsilon_I)z_{AI}+G[Z]_{AI}=(\mathbf A\mathbf z)_{AI}$, and the rest is $\mathbf y$ of [`RSP-EQ-004`](../../formulation/gradients/orbital-response.md#rsp-eq-004). $I$ runs over **all** occupied orbitals: frozen ones rotate with the virtual ones like the others. For them $\Theta_{AI}=0$, but $\Theta_{IA}$ need not vanish.

The equation does not contain $x$. The same matrix would determine the change of the orbitals for each coordinate, from $\mathbf A\boldsymbol\kappa_x=-\mathbf g_x$. Once the frozen–active rotations are eliminated, the slope of the energy along $\kappa_{AI}$ is $\mathcal X_{AI}-\mathcal X_{IA}$ without $z$, that is $-2y_{AI}$. The virtual–occupied rotations therefore contribute $-2\mathbf y^{T}\boldsymbol\kappa_x=2\mathbf z^{T}\mathbf g_x$ to the derivative, and one solution $\mathbf z=\mathbf A^{-1}\mathbf y$ gives it for all coordinates.

## The derivative

Follow the branch. Coefficients are $C=X\widetilde C$ with a frame $X$ of the retained space as in [`GRD-EQ-103`](hartree-fock-gradients.md#grd-eq-103); $\mathcal L$ is evaluated with the multipliers of the point in question. Its value along the branch is $E$, because all conditions hold there. The change of the amplitudes does not contribute, that of the multipliers neither. For the coefficients split $\delta C=CU+U_{\mathrm d}V$ into a
part inside the retained space and one along the dropped modes $U_{\mathrm d}$. Inside, orthonormality requires $U+U^{T}=-S^{x}$ in orbitals. The antisymmetric part of $U$ has no effect since $\mathcal X$ is symmetric; the symmetric part gives $-\tfrac12\sum\mathcal X_{RP}S^{x}_{RP}$:

<a id="rsp-eq-106"></a>
**Equation `RSP-EQ-106`**

$$
\frac{\mathrm{d}E}{\mathrm{d}x}=\left.\frac{\partial(E_{\mathrm{HF}}+\mathcal J_t+\sum D_{PQ}f_{PQ})}{\partial x}\right|_{C}-\sum_{PQ}\Omega_{PQ}S^{x}_{PQ}+\sum_{\mu P}\mathcal X_{\mu P}(U_{\mathrm d}V)_{\mu P},\qquad \Omega=\tfrac14(\mathcal X+\mathcal X^{T}) .
$$

The partial derivative at fixed coefficients replaces every integral by its derivative and gives the first five terms of [`RSP-EQ-009`](../../formulation/gradients/orbital-response.md#rsp-eq-009).

For the last term use [`GRD-EQ-108`](hartree-fock-gradients.md#grd-eq-108). The columns of the retained space turn towards the dropped modes by $\mathbf u_{j'}^{T}\mathbf u_j'=\mathbf u_{j'}^{T}S^{x}\mathbf u_j/(s_j-s_{j'})$, and every orbital, occupied or virtual, turns with them, $V=\sum_j(\mathbf u_{j'}^{T}\mathbf u_j')\mathbf u_j^{T}C$:

<a id="rsp-eq-107"></a>
**Equation `RSP-EQ-107`**

$$
\sum_{\mu P}\mathcal X_{\mu P}(U_{\mathrm d}V)_{\mu P}=\sum_{j\,\mathrm{ret}}\sum_{j'\,\mathrm{drop}}\frac{\mathbf u_{j'}^{T}S^{x}\mathbf u_j}{s_j-s_{j'}}\;\mathbf u_{j'}^{T}\Bigl(\sum_{\sigma}\mathcal X^{\sigma}C^{\sigma T}\Bigr)\mathbf u_j .
$$

The two scale factors $s_j^{\pm1/2}$ of the canonical frame cancel as in M5. No orthonormality condition acts on this part, since $U_{\mathrm d}^{T}SC=0$. For the reference alone only occupied columns of $\mathcal X$ are nonzero, and [`GRD-EQ-109`](hartree-fock-gradients.md#grd-eq-109) results.

## Closed shell

With equal orbitals and densities of both spins $\mathbf y$ and $\mathbf z$ are equal for both. Let $D,\Theta$ without a spin label be the sums. $G^{\alpha}[D]=\bar G[D]$, since the exchange acts on half of the summed density. Add the two equal equations; the sum over $\tau$ of $A^{\alpha\tau}$ acts on $z^{\alpha}=\tfrac12z$:

<a id="rsp-eq-108"></a>
**Equation `RSP-EQ-108`**

$$
2\sum_{\tau bj}A^{\alpha\tau}_{ai,bj}z^{\alpha}_{bj}=(\epsilon_a-\epsilon_i)z_{ai}+\sum_{bj}\bigl[4(ai|bj)-(ab|ij)-(aj|ib)\bigr]z_{bj},\qquad
2y^{\alpha}_{ai}=\tfrac12(\Theta_{ia}-\Theta_{ai})-2\bar G[D']_{ai} .
$$

This is [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006). In $\mathcal X$ the response term is $2\bar G[D]$ for each spin, $4\bar G[D]$ in the sum, and $\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}=\tfrac12PFP$. The statement also holds at a nonzero residual, because no step used $f_{ai}=0$ after the definitions.

## Energy at a nonzero residual

Let the orbitals of an unfinished SCF be $C^{\ast}e^{\kappa}$ with $\kappa=O(r_{\mathrm F})$ relative to the stationary $C^{\ast}$. Both sets of orbitals and multipliers are taken in one smooth gauge: signs and turns inside the occupied and inside the virtual space, also inside degenerate levels, are aligned. Without this a mere change of sign would give a difference of the components of order one. All quantities are assumed to be twice differentiable near $C^{\ast}$. The last step of the SCF makes $f$ diagonal inside the spaces, up to rounding, so that the frozen–active condition holds, and the amplitudes solve their equation for these orbitals. Hence $\mathcal J$ is $E^{(2)}$ of the determinant, and with multipliers $\bar z$ the value of the Lagrangian is
$E_{\mathrm{raw}}+2\sum\bar z_{AI}f_{AI}$. $\mathcal L$ is stationary at $(C^{\ast},z^{\ast})$ and linear in $z$:

<a id="rsp-eq-109"></a>
**Equation `RSP-EQ-109`**

$$
E_{\mathrm{raw}}+2\sum_{AI}\bar z_{AI}f_{AI}-E=O(\kappa^2)+2\sum_{AI}(\bar z_{AI}-z^{\ast}_{AI})f_{AI} .
$$

If $\bar z$ comes from the response equation of the unfinished determinant with a residual $s_z$, then $\bar z-z^{\ast}=O(r_{\mathrm F})+O(s_z)$ for a bounded $\mathbf A^{-1}$, and the error is $O(r_{\mathrm F}^2)+O(r_{\mathrm F}s_z)$. Without the correction $-2\sum z^{\ast}_{AI}f_{AI}$ remains, which in general is of first order. Its coefficient is zero if $\mathbf z^{\ast}$ is orthogonal to the leading part of $f_{AI}$, not only for $\mathbf y=0$.

The matrices of a determinant that is not stationary are used as they are defined: $\Theta$, $D^{(0)}$ and $\mathbf A$ with its own levels and orbitals. $\mathcal X$ is then not symmetric. Let $\epsilon$ be the diagonal matrix of the levels from which amplitudes, $D_{MI}$ and $\mathbf A$ are made, and $n$ that of the occupations. The terms with $\epsilon$ cancel as in the equations above, except for what the response equation leaves:

<a id="rsp-eq-111"></a>
**Equation `RSP-EQ-111`**

$$
\mathcal X-\mathcal X^{T}=2\,[f-\epsilon,\,n+D]\ -\ 2\,(\mathbf y-\mathbf A\mathbf z)\ \text{in the elements }AI,\quad +\,2\,(\mathbf y-\mathbf A\mathbf z)\ \text{in }IA .
$$

It holds for every $\mathbf z$. With $f-\epsilon$ between occupied and virtual orbitals only, the commutator with $n$ gives $2f_{AI}$ in the elements $AI$, and that with $D$ gives elements inside the occupied and inside the virtual space too. An asymmetry of first order in the residual is therefore correct and no error of rounding. Which symmetric form is called $\Omega$ is a convention, and [`RSP-EQ-007`](../../formulation/gradients/orbital-response.md#rsp-eq-007) is chosen so that without correlation nothing changes against M5.

<a id="singular"></a>
## Without a regular response matrix

Drop RSP-AS-002. Let $\mathbf g_x$ be the total derivative of $f_{AI}$ along $x$ for orbitals that change only as orthonormality and the moving retained space require, that is with $\boldsymbol\kappa=0$. It is not the derivative of $f_{AI}$ along the branch, which is zero. If a differentiable family of stationary determinants through the point exists along $x$, with rotations $\boldsymbol\kappa_x$, then

<a id="rsp-eq-110"></a>
**Equation `RSP-EQ-110`**

$$
\mathbf g_x+\mathbf A\boldsymbol\kappa_x=0\quad\Longrightarrow\quad\mathbf l^{T}\mathbf g_x=-(\mathbf A\mathbf l)^{T}\boldsymbol\kappa_x=0\qquad\text{for every }\mathbf l\text{ with }\mathbf A\mathbf l=0 .
$$

If $\mathbf z$ is replaced by $\mathbf z+\mathbf l$, $\mathcal L$ changes by $2\sum l_{AI}f_{AI}$ and its derivative by $2\,\mathbf l^{T}\mathbf g_x=0$. The energy then has this derivative, whichever solution is taken. The existence of the family is a condition for **each** $x$. Where two branches meet it can fail although $\mathbf y$ is orthogonal to the null space.

Conversely, if $\mathbf l^{T}\mathbf g_x\ne0$ for one null vector, no differentiable stationary family through **this** determinant exists along $x$, and the contraction with the multipliers depends on the solution: it changes by $2m\,\mathbf l^{T}\mathbf g_x$ if $m\mathbf l$ is added. This is no statement about other determinants of the same energy or about every energy function.

*Axial symmetry.* Suppose the rotations about an axis leave the integrals and the retained space invariant, and the tangent of the turned determinant spans the whole null space. For a displacement that keeps this symmetry the equations transverse to the tangent are regular and $\mathbf l^{T}\mathbf g_x=0$, because the energy does not change along the turn at any $x$. The derivative is then unique, the relaxed density is not.
Translations and rotations of the whole molecule carry the determinant along. A perturbation that breaks the symmetry does **not** by itself destroy the derivative: what counts is the projection $\mathbf l^{T}\mathbf g_x$. An operator that is diagonal in the two orbitals of a $\pi$ level breaks the symmetry and has projection zero, one that couples them has not. That a molecule is linear or diatomic, or the label of a level, is no reason by itself.

<a id="occupied-virtual-derivation"></a>
## With an occupied–virtual block

*Added for M11, part A, on 2026-12-30 by an AI agent. Proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) by AI agents; accepted by the owner on 2026-12-30. Nothing above is changed.*

- <a id="rsp-as-008"></a>**RSP-AS-008 (correlation energy with an occupied–virtual block).** As [RSP-AS-004](#rsp-as-004) for RHF and UHF, but $D^{(0)}$ **may have** elements $D^{(0)}_{IA}=D^{(0)}_{AI}$ of active $I$. Rows and columns of frozen orbitals are zero. The energy is the stationary value of a functional of its own parameters, for coupled cluster the amplitudes, the multipliers and the triples of [`CCG-EQ-131`](../cc/triples-gradient.md#ccg-eq-131), and the relation [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005) holds with the full $f$ for the total $\Theta$ and $D^{(0)}$.

The Lagrangian is [`RSP-EQ-101`](#rsp-eq-101) with $D^{(0)}$ in all its blocks, $D=D'+Z$, and [`RSP-EQ-102`](#rsp-eq-102) holds as it stands, since it was derived for any symmetric $D$. The conditions are the vanishing antisymmetric parts, now without setting $f_{AI}$ or $D^{(0)}_{AI}$ to zero before the end. With $[f,D]=fD-Df$

<a id="rsp-eq-126"></a>
**Equation `RSP-EQ-126`**

$$
\begin{aligned}
\mathcal X_{MI}-\mathcal X_{IM}&=\Theta_{MI}+2\sum_Af_{MA}D^{(0)}_{AI}-2(\epsilon_I-\epsilon_M)D'_{MI}+2[f,Z]_{MI},\\
\mathcal X_{AI}-\mathcal X_{IA}&=2f_{AI}+\Theta_{AI}-\Theta_{IA}+2[f,D']_{AI}+2G[D']_{AI}+2(\epsilon_A-\epsilon_I)z_{AI}+2G[Z]_{AI} .
\end{aligned}
$$

*Frozen–active pairs.* $D'$ has no element between a frozen and a virtual orbital, and $f$ is diagonal inside the occupied space; that leaves the terms shown. The orbitals of the determinant fix the frozen space through $f_{MI}=0$ for the canonical turn alone, as in the [second kind of variation of ROHF](rohf-response.md#rsp-eq-113). The multiplier is therefore defined with $D^{(0)}$ and without $Z$, [`RSP-EQ-028`](../../formulation/gradients/orbital-response.md#rsp-eq-028). At a stationary determinant $[f,Z]_{MI}=0$ and the choice makes no difference.
*Virtual–occupied pairs.* In $[f,Z]_{AI}$ only the levels remain, because $Z$ has no element inside a space and $f$ is diagonal there; the elements $f_{AJ}Z_{JI}$ vanish at every residual. With $f_{AI}=0$ the second line is $2\mathbf A\mathbf z-2\mathbf y$ with $\mathbf y$ of [`RSP-EQ-029`](../../formulation/gradients/orbital-response.md#rsp-eq-029). $z$ multiplies the condition $f_{AI}=0$ and $D^{(0)}_{AI}$ is a derivative of the energy: both multiply $f_{AI}$ in $\sum D_{PQ}f_{PQ}$ and add up.

Let $D_{\mathrm{ov}}$ be the matrix with the block $D^{(0)}_{AI}=D^{(0)}_{IA}$ alone and $\mathbf d_{\mathrm{ov}}$ its elements. At a stationary determinant $[f,D_{\mathrm{ov}}]_{AI}+G[D_{\mathrm{ov}}]_{AI}=(\mathbf A\mathbf d_{\mathrm{ov}})_{AI}$, so

<a id="rsp-eq-127"></a>
**Equation `RSP-EQ-127`**

$$
\mathbf y=\mathbf y\big|_{D_{\mathrm{ov}}=0}-\mathbf A\mathbf d_{\mathrm{ov}},\qquad\mathbf z+\mathbf d_{\mathrm{ov}}=\mathbf z\big|_{D_{\mathrm{ov}}=0}.
$$

The relaxed density does not depend on the block there, and a derivative needs only the rest of $D^{(0)}$. This is why the block can be left out in published equations for canonical orbitals. The multiplier $z$ itself does depend on it, and with it the corrected energy at a residual.

*Closed shell.* As for [`RSP-EQ-108`](#rsp-eq-108): $D$, $\Theta$, $z$ without a spin are sums, $f^{\alpha}=f^{\beta}=f$, $G^{\alpha}[D]=\bar G[D]$. Twice the equation of one spin is

<a id="rsp-eq-128"></a>
**Equation `RSP-EQ-128`**

$$
2y^{\alpha}_{ai}=\tfrac12(\Theta_{ia}-\Theta_{ai})-[f,D']_{ai}-2\bar G[D']_{ai}=(\epsilon_a-\epsilon_i)z_{ai}+2\bar G[Z]_{ai},\qquad z=2z^{\alpha}.
$$

The commutator is linear in $D'$ and gets no factor; $\bar G$ of the summed density appears once for each spin, hence the two on both sides.

*Residuals.* With $\mathbf y$ and $\mathbf z$ of [`RSP-EQ-029`](../../formulation/gradients/orbital-response.md#rsp-eq-029), whether or not they solve the equation, $\epsilon$ the diagonal part of $f$, and [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005) inside the active spaces

<a id="rsp-eq-129"></a>
**Equation `RSP-EQ-129`**

$$
\mathcal X-\mathcal X^{T}=2\,[f-\epsilon,\,n+Z]\ -\ 2\,(\mathbf y-\mathbf A\mathbf z)\ \text{in the elements }AI,\quad+\,2\,(\mathbf y-\mathbf A\mathbf z)\ \text{in }IA .
$$

It differs from [`RSP-EQ-111`](#rsp-eq-111) in that $Z$ stands in place of $D$, because the commutator with $D'$ is part of $\mathbf y$ here. The expansion [`RSP-EQ-109`](#rsp-eq-109) of the energy uses only that $\mathcal L$ is stationary and linear in $z$, and holds with this $\mathbf z$ and the energy of the model. The errors of amplitudes and multipliers are treated [elsewhere](coupled-cluster-gradients.md#ccg-eq-164).

*Checks:* `CCG-TR-013` and `CCG-TR-014` of the [gradient](coupled-cluster-gradients.md#gradient-checks).

<a id="rsp-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_orbital_response.py`](../../../tools/symbolic/verify_orbital_response.py) (CTest `symbolic-orbital-response`). The integrals over nonorthogonal functions depend linearly on $x$. The reference takes the way that the multipliers avoid: the first-order change of the orbitals from the condition that the blocks of the Fock matrix stay zero, then that of the amplitudes, then that of the energies. It contains
no multiplier. That the orbitals stay in the retained space is checked apart, from $SC=CB$ alone, since formula and reference use the same derivative of the eigenvectors. Finite evidence for models with four or five orbitals.

| ID | Transformation | Check |
| --- | --- | --- |
| `RSP-TR-001` | [`RSP-EQ-101`](#rsp-eq-101) → [`RSP-EQ-102`](#rsp-eq-102) → [`RSP-EQ-002`](../../formulation/gradients/orbital-response.md#rsp-eq-002) | Exact derivative of a polynomial along one random change of all coefficients, arbitrary multipliers, also at a residual. Without the term in $\Omega$ |
| `RSP-TR-002` | [`RSP-EQ-104`](#rsp-eq-104), [`RSP-EQ-105`](#rsp-eq-105) → [`RSP-EQ-003`](../../formulation/gradients/orbital-response.md#rsp-eq-003), [`RSP-EQ-004`](../../formulation/gradients/orbital-response.md#rsp-eq-004) | $\mathcal X$ symmetric for each spin; $\Omega$ by the table of blocks |
| `RSP-TR-003` | [`RSP-EQ-103`](#rsp-eq-103) → [`RSP-EQ-005`](../../formulation/gradients/orbital-response.md#rsp-eq-005) | Change of the Fock matrix along a rotation, from its definition; elements against one Fock build; symmetry |
| `RSP-TR-004` | [`RSP-EQ-106`](#rsp-eq-106), [`RSP-EQ-107`](#rsp-eq-107) → [`RSP-EQ-007`](../../formulation/gradients/orbital-response.md#rsp-eq-007), [`RSP-EQ-008`](../../formulation/gradients/orbital-response.md#rsp-eq-008), [`RSP-EQ-009`](../../formulation/gradients/orbital-response.md#rsp-eq-009) | Derivative of the energy: RHF, UHF, frozen cores, one and two dropped modes, equal eigenvalues inside both groups, one-electron operator alone; $SC=CB$ to first order. Control: 13 factors and signs, one at a time |
| `RSP-TR-005` | [`RSP-EQ-108`](#rsp-eq-108) → [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006), [`RSP-EQ-010`](../../formulation/gradients/orbital-response.md#rsp-eq-010) | Closed shell against spin blocks, stationary and at a residual |
| `RSP-TR-006` | [`RSP-EQ-109`](#rsp-eq-109) → [`RSP-EQ-011`](../../formulation/gradients/orbital-response.md#rsp-eq-011) | First-order coefficient of the corrected energy for turned orbitals is zero, for independent turns of the spins and, for RHF, one turn of both with the closed-shell sum. Controls: that of $E_{\mathrm{raw}}$; a wrong multiplier. The size of the second order is not checked |
| `RSP-TR-007` | [`RSP-EQ-007`](../../formulation/gradients/orbital-response.md#rsp-eq-007) → [`GRD-EQ-003`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-003) | No correlation part, at a residual. Control: $\tfrac14(\mathcal X+\mathcal X^{T})$. [`RSP-EQ-111`](#rsp-eq-111) at a residual with multipliers that do not solve their equation |
| `RSP-TR-008` | [`RSP-EQ-110`](#rsp-eq-110) | Determinant with an axial symmetry: null vector, two solutions, one derivative along paths that keep the axis; two densities. Operators that break the axis: diagonal, projection zero, one derivative; off-diagonal, projection not zero, two values |
