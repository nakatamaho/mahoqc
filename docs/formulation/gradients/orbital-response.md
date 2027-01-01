# Orbital response, relaxed density and energy-weighted density

M10, part B, for **RHF and UHF**. Proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; implemented on 2026-12-27 in [`response_gradient`](../../../modules/response_gradient/include/mahoqc/response_gradient/response_gradient.hpp) ([results](../../verification/mp2-gradients.md#part-b-results)), accepted by the owner on 2026-12-30. See the [derivation](../../derivations/gradients/orbital-response.md), the
[notation](../notation.md#m10-response-notation), the [design](../../design/mp2-gradients.md#response), the [verification plan](../../verification/mp2-gradients.md#part-b) and the [notes](../../notes/mp2/m10-mp2-gradients-notes.md#gradient-sources).
Energies are in hartree.

A correlation method hands over two quantities for each spin, a symmetric density correction $D^{(0)}$ and a matrix $\Theta$ with an AO row. For MP2 they are [`MPG-EQ-002`](../mp2/mp2-densities.md#mpg-eq-002) and [`MPG-EQ-003`](../mp2/mp2-densities.md#mpg-eq-003). This document takes them as given and defines everything that comes from the orbitals.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`RSP-EQ-001`](#rsp-eq-001) | Two-electron response of a density correction | [`RSP-EQ-001`](#rsp-eq-001) |
| [`RSP-EQ-002`](#rsp-eq-002) | Generalized matrix with an AO row | [`RSP-EQ-002`](#rsp-eq-002) |
| [`RSP-EQ-003`](#rsp-eq-003) | Frozen–active multipliers | [`RSP-EQ-003`](#rsp-eq-003) |
| [`RSP-EQ-004`](#rsp-eq-004) | Response equation and relaxed density | [`RSP-EQ-004`](#rsp-eq-004) |
| [`RSP-EQ-005`](#rsp-eq-005) | Response matrix and its product | [`RSP-EQ-005`](#rsp-eq-005) |
| [`RSP-EQ-006`](#rsp-eq-006) | Closed-shell response equation | [`RSP-EQ-006`](#rsp-eq-006) |
| [`RSP-EQ-007`](#rsp-eq-007) | Energy-weighted density | [`RSP-EQ-007`](#rsp-eq-007) |
| [`RSP-EQ-008`](#rsp-eq-008) | Term of dropped overlap modes | [`RSP-EQ-008`](#rsp-eq-008) |
| [`RSP-EQ-009`](#rsp-eq-009) | Derivative of the energy | [`RSP-EQ-009`](#rsp-eq-009) |
| [`RSP-EQ-010`](#rsp-eq-010) | Closed-shell energy-weighted density | [`RSP-EQ-010`](#rsp-eq-010) |
| [`RSP-EQ-011`](#rsp-eq-011) | Energy corrected for the SCF residual | [`RSP-EQ-011`](#rsp-eq-011) |
| [`RSP-EQ-028`](#rsp-eq-028) | Frozen–active multipliers with an occupied–virtual block (M11) | [`RSP-EQ-028`](#rsp-eq-028) |
| [`RSP-EQ-029`](#rsp-eq-029) | Response equation of UHF with an occupied–virtual block (M11) | [`RSP-EQ-029`](#rsp-eq-029) |
| [`RSP-EQ-030`](#rsp-eq-030) | Response equation of RHF with an occupied–virtual block (M11) | [`RSP-EQ-030`](#rsp-eq-030) |

## Setting

Real canonical orbitals $C^{\sigma}$ of a stationary RHF or UHF determinant in the [retained space](../scf/hartree-fock.md#scf-eq-002), with occupations $n_p$ and levels $\epsilon_p$. **All** occupied orbitals $i,j$ take part in the response, frozen ones included; $m$ is frozen and $a,b$ virtual. $F^{\sigma}$ is the physical spin Fock matrix, $f^{\sigma}=C^{\sigma T}F^{\sigma}C^{\sigma}$.
The assumptions are [RSP-AS-001 to RSP-AS-004](../../derivations/gradients/orbital-response.md#assumptions): a differentiable branch of stationary determinants, a response matrix that is regular on the allowed rotations, retained and frozen sets that stay the same nearby and are separated by gaps, and a correlation energy that does not change under rotations inside the active occupied and inside the virtual space.

For a density correction $D^{\sigma}$ in orbitals, $D^{\sigma}_{\mu\nu}=(C^{\sigma}D^{\sigma}C^{\sigma T})_{\mu\nu}$, let

<a id="rsp-eq-001"></a>
**Equation `RSP-EQ-001`**

$$
G^{\sigma}[D]_{\mu\nu}=\sum_{\lambda\kappa}\Bigl[(\mu\nu|\lambda\kappa)\sum_{\tau}D^{\tau}_{\lambda\kappa}-(\mu\lambda|\nu\kappa)D^{\sigma}_{\lambda\kappa}\Bigr],\qquad G^{\sigma}[D]_{pq}=(C^{\sigma T}G^{\sigma}[D]C^{\sigma})_{pq} .
$$

This is the two-electron part of a Fock matrix for the densities $D^{\alpha},D^{\beta}$.

<a id="rsp-eq-002"></a>
**Equation `RSP-EQ-002`**

$$
\mathcal X^{\sigma}_{\mu p}=\Theta^{\sigma}_{\mu p}+2\sum_q(F^{\sigma}C^{\sigma})_{\mu q}\bigl(n_q\delta_{qp}+D^{\sigma}_{qp}\bigr)+2(G^{\sigma}[D]C^{\sigma})_{\mu p}\,n_p,\qquad \mathcal X^{\sigma}_{rp}=\sum_{\mu}C^{\sigma}_{\mu r}\mathcal X^{\sigma}_{\mu p} .
$$

$\mathcal X$ is the derivative of the energy functional with respect to the coefficients $C_{\mu p}$, without the condition of orthonormality. With the relaxed density $D$ below it is symmetric in $r,p$ for each spin if the determinant is stationary; [`RSP-EQ-111`](../../derivations/gradients/orbital-response.md#rsp-eq-111) gives its antisymmetric part otherwise.

## Multipliers and relaxed density

<a id="rsp-eq-003"></a>
**Equation `RSP-EQ-003`**

$$
D^{\sigma}_{mi}=D^{\sigma}_{im}=\frac{\Theta^{\sigma}_{mi}}{2(\epsilon^{\sigma}_i-\epsilon^{\sigma}_m)}\qquad(m\ \text{frozen},\ i\ \text{active}),\qquad D^{\sigma}_{mm'}=0 .
$$

The divisor is at least the gap at the cut. Differences of levels inside the active or the virtual space never occur. Let $D'$ be $D^{(0)}$ with this block added.

<a id="rsp-eq-004"></a>
**Equation `RSP-EQ-004`**

$$
\sum_{\tau bj}A^{\sigma\tau}_{ai,bj}z^{\tau}_{bj}=y^{\sigma}_{ai}\equiv\tfrac12\bigl(\Theta^{\sigma}_{ia}-\Theta^{\sigma}_{ai}\bigr)-G^{\sigma}[D']_{ai},\qquad
D=D'\ \text{with}\ D^{\sigma}_{ai}=D^{\sigma}_{ia}=z^{\sigma}_{ai} .
$$

For a frozen $i$ the element $\Theta_{ai}$ is zero and $\Theta_{ia}$ need not vanish. There is **one** system for both spins together, independent of the nuclear coordinate. $D$ is the **relaxed** correction and $n_p\delta_{pq}+D_{pq}$ the relaxed one-particle density matrix.

<a id="rsp-eq-005"></a>
**Equation `RSP-EQ-005`**

$$
\begin{aligned}
A^{\sigma\tau}_{ai,bj}&=\delta_{\sigma\tau}\delta_{ab}\delta_{ij}(\epsilon_a^{\sigma}-\epsilon_i^{\sigma})+2(a^{\sigma}i^{\sigma}|b^{\tau}j^{\tau})-\delta_{\sigma\tau}\bigl[(ab|ij)+(aj|ib)\bigr]^{\sigma},\\
(\mathbf A\mathbf z)^{\sigma}_{ai}&=(\epsilon^{\sigma}_a-\epsilon^{\sigma}_i)z^{\sigma}_{ai}+G^{\sigma}[Z]_{ai},\qquad Z^{\tau}_{bj}=Z^{\tau}_{jb}=z^{\tau}_{bj} .
\end{aligned}
$$

$\mathbf A$ is symmetric, and half of the matrix of second derivatives of the Hartree–Fock energy with respect to real rotations between occupied and virtual orbitals. The second line needs one Fock build and no list of orbital integrals. $\mathbf A$ is positive definite at a minimum without zero modes; it can be **indefinite** at another stationary point, and singular.

**Closed shell.** With one set of orbitals and all correlation matrices summed over the spins, let $\bar G[D]_{\mu\nu}=\sum_{\lambda\kappa}D_{\lambda\kappa}[(\mu\nu|\lambda\kappa)-\tfrac12(\mu\lambda|\nu\kappa)]$. Then [`RSP-EQ-003`](#rsp-eq-003) keeps its form and

<a id="rsp-eq-006"></a>
**Equation `RSP-EQ-006`**

$$
(\epsilon_a-\epsilon_i)z_{ai}+\sum_{bj}\bigl[4(ai|bj)-(ab|ij)-(aj|ib)\bigr]z_{bj}=\tfrac12(\Theta_{ia}-\Theta_{ai})-2\bar G[D']_{ai},\qquad D_{ai}=D_{ia}=z_{ai} .
$$

The product is $(\epsilon_a-\epsilon_i)z_{ai}+2\bar G[Z]_{ai}$. Only rotations that are equal for both spins enter, and only this matrix has to be regular for RHF; the second derivatives of the energy for such rotations are four times this matrix; an instability of the RHF determinant towards UHF is invisible here.

## Energy-weighted density

Let $\mathcal X_{\mathrm c}$ be [`RSP-EQ-002`](#rsp-eq-002) without the term $2FCn$ of the reference, with orbital rows, $P^{\sigma}$ the spin density of the reference.

<a id="rsp-eq-007"></a>
**Equation `RSP-EQ-007`**

$$
\Omega=\sum_{\sigma}\Bigl\{P^{\sigma}F^{\sigma}P^{\sigma}+\tfrac14C^{\sigma}\bigl(\mathcal X^{\sigma}_{\mathrm c}+\mathcal X^{\sigma T}_{\mathrm c}\bigr)C^{\sigma T}\Bigr\} .
$$

Without a correlation part $\Omega$ is that of [`GRD-EQ-003`](hartree-fock-gradients.md#grd-eq-003). At a stationary determinant $\Omega=\tfrac14\sum_{\sigma}C^{\sigma}(\mathcal X^{\sigma}+\mathcal X^{\sigma T})C^{\sigma T}$, and in canonical orbitals the correlation part has for each spin the elements

| Block | Correlation part of $\Omega$ |
| --- | --- |
| $i,j$ active | $\tfrac12\Theta_{ij}+\epsilon_iD_{ij}+G[D]_{ij}$ |
| $m$ frozen, $i$ active | $\epsilon_iD_{mi}+G[D]_{mi}$ |
| $m,m'$ frozen | $G[D]_{mm'}$ |
| $a,b$ | $\tfrac12\Theta_{ab}+\epsilon_aD_{ab}$ |
| $i,a$, all occupied $i$ | $\tfrac12\Theta_{ia}+\epsilon_iD_{ia}$ |

At a determinant that is **not** exactly stationary, $\mathcal X$ is not symmetric ([`RSP-EQ-111`](../../derivations/gradients/orbital-response.md#rsp-eq-111)) and these forms differ in first order of the residual. [`RSP-EQ-007`](#rsp-eq-007), with $f$ including its occupied–virtual block, is then the definition. Two reasons: with no correlation part the gradient is that of M5 at every residual, and the closed-shell form and the spin blocks give the same number.

## Derivative

Let $x$ be a nuclear coordinate, a superscript $x$ the derivative of AO integrals transformed with fixed coefficients, and $\mathbf u_j$, $s_j$ eigenvectors and eigenvalues of $S$.

<a id="rsp-eq-008"></a>
**Equation `RSP-EQ-008`**

$$
E^{x}_{\mathrm{trunc}}=\sum_{j\in\mathrm{ret}}\sum_{j'\in\mathrm{drop}}\frac{\bigl(\mathbf u_{j'}^{T}S^{x}\mathbf u_j\bigr)\bigl(\mathbf u_{j'}^{T}\mathcal M\mathbf u_j\bigr)}{s_j-s_{j'}},\qquad \mathcal M=\sum_{\sigma}\mathcal X^{\sigma}C^{\sigma T}\ \text{(AO row, all retained columns)} .
$$

It is zero if no mode is dropped. For the reference alone $\mathcal M=2\sum_{\sigma}F^{\sigma}P^{\sigma}$, which is [`GRD-EQ-004`](hartree-fock-gradients.md#grd-eq-004). With correlation the virtual columns contribute as well. $\mathcal X$ must be formed with its AO row; a projection on the retained space would remove this term.

In spin orbitals the derivative of $E_{\mathrm{HF}}+E^{(2)}$ along the branch is

<a id="rsp-eq-009"></a>
**Equation `RSP-EQ-009`**

$$
\begin{aligned}
\frac{\mathrm{d}E}{\mathrm{d}x}={}&E^{x}_{\mathrm{nuc}}+\sum_{PQ}(n_P\delta_{PQ}+D_{PQ})h^{x}_{PQ}+\tfrac12\sum_{IJ}^{\mathrm{occ}}\langle IJ\Vert IJ\rangle^{x}+\sum_{PQ}D_{PQ}\sum_J^{\mathrm{occ}}\langle PJ\Vert QJ\rangle^{x}\\
&+\tfrac12\sum_{IJAB}t_{IJ}^{AB}\langle IJ\Vert AB\rangle^{x}-\sum_{\mu\nu}\Omega_{\mu\nu}S^{x}_{\mu\nu}+E^{x}_{\mathrm{trunc}} .
\end{aligned}
$$

It contains no derivative of an orbital or of an amplitude. This form states what $D$ and $\Omega$ are for. The contraction with derivative integrals over AOs is defined [apart](correlated-gradients.md) (part C). For an operator that depends on $x$ through $h$ alone, the relaxed density gives $\mathrm{d}E/\mathrm{d}x=\sum(n_P\delta_{PQ}+D_{PQ})h^{x}_{PQ}$.

**Closed shell:** $P=2C_{\mathrm{occ}}C_{\mathrm{occ}}^{T}$, $\mathcal X_{\mathrm c}$ with one set of orbitals,

<a id="rsp-eq-010"></a>
**Equation `RSP-EQ-010`**

$$
\Omega=\tfrac12PFP+\tfrac14C\bigl(\mathcal X_{\mathrm c}+\mathcal X_{\mathrm c}^{T}\bigr)C^{T},\qquad
\mathcal X_{\mathrm c}=C^{T}\bigl(\Theta+2FCD+4\bar G[D]C_{\mathrm{occ}}\bigr),
$$

where $C_{\mathrm{occ}}$ has zero columns for virtual orbitals. $\mathcal M=(\Theta+2FCD+4\bar G[D]C_{\mathrm{occ}}+4FC_{\mathrm{occ}})C^{T}$ in [`RSP-EQ-008`](#rsp-eq-008).

<a id="occupied-virtual-block"></a>
## Density corrections with an occupied–virtual block

*Added for M11, part A, on 2026-12-30 by an AI agent. Proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) by AI agents; accepted by the owner on 2026-12-30. The equations above and their meanings do not change.*

[`RSP-EQ-003`](#rsp-eq-003), [`RSP-EQ-004`](#rsp-eq-004) and [`RSP-EQ-006`](#rsp-eq-006) assume $D^{(0)}_{ia}=0$ ([RSP-AS-004](../../derivations/gradients/orbital-response.md#rsp-as-004)). Coupled cluster hands over a $D^{(0)}$ with such a block, also for RHF and UHF, because of its singles and multipliers. The general form follows. $i$ runs over **all** occupied and $r$ over all retained orbitals, $m$ is frozen, and $f$ is the physical Fock matrix with every element, diagonal inside the occupied and inside the virtual space of each spin.

<a id="rsp-eq-028"></a>
**Equation `RSP-EQ-028`**

$$
D'^{\sigma}_{mi}=D'^{\sigma}_{im}=\frac{\Theta^{\sigma}_{mi}+2\sum_af^{\sigma}_{ma}D^{(0)\sigma}_{ai}}{2(\epsilon^{\sigma}_i-\epsilon^{\sigma}_m)}\qquad(m\ \text{frozen},\ i\ \text{active}),\qquad D'^{\sigma}=D^{(0)\sigma}\ \text{elsewhere}.
$$

It is formed **once**, with the total $\Theta$ and $D^{(0)}$ of the model, and does not depend on the solution of the response equation. For a closed shell it holds with the spin sums of $\Theta$ and $D$ and the $f$ of one spin. ROHF has the same equation, [`RSP-EQ-013`](rohf-response.md#rsp-eq-013).

**UHF**, both spins solved together:

<a id="rsp-eq-029"></a>
**Equation `RSP-EQ-029`**

$$
\begin{aligned}
y^{\sigma}_{ai}&=\tfrac12\bigl(\Theta^{\sigma}_{ia}-\Theta^{\sigma}_{ai}\bigr)-\sum_r\bigl(f^{\sigma}_{ar}D'^{\sigma}_{ri}-D'^{\sigma}_{ar}f^{\sigma}_{ri}\bigr)-G^{\sigma}[D']_{ai},\\
(\epsilon^{\sigma}_a-\epsilon^{\sigma}_i)z^{\sigma}_{ai}+G^{\sigma}[Z]_{ai}&=y^{\sigma}_{ai},\qquad D^{\sigma}_{ai}=D^{\sigma}_{ia}=D^{(0)\sigma}_{ai}+z^{\sigma}_{ai}.
\end{aligned}
$$

**RHF**, with $D$, $\Theta$ and $z$ summed over the spins and $f$ of one spin:

<a id="rsp-eq-030"></a>
**Equation `RSP-EQ-030`**

$$
\begin{aligned}
y_{ai}&=\tfrac12\bigl(\Theta_{ia}-\Theta_{ai}\bigr)-\sum_r\bigl(f_{ar}D'_{ri}-D'_{ar}f_{ri}\bigr)-2\bar G[D']_{ai},\\
(\epsilon_a-\epsilon_i)z_{ai}+2\bar G[Z]_{ai}&=y_{ai},\qquad D_{ai}=D_{ia}=D^{(0)}_{ai}+z_{ai}.
\end{aligned}
$$

- The left-hand sides are those of [`RSP-EQ-005`](#rsp-eq-005) and [`RSP-EQ-006`](#rsp-eq-006); the matrix $\mathbf A$ does not change. The factor two stands on **both** sides of the closed-shell equation.
- $z$ is **added** to the block of $D^{(0)}$. Overwriting it, as [`RSP-EQ-004`](#rsp-eq-004) says, is right only if the block of the input is zero.
- $D'$ contains the block $D^{(0)}_{ia}$ in the commutator and in $G[D']$. At $f_{ia}=0$ the commutator is $(\epsilon_a-\epsilon_i)D^{(0)}_{ai}$.
- For $D^{(0)}_{ia}=0$ and $f_{ia}=0$ for **all** occupied $i$ all three equations are those of M10; [`RSP-EQ-028`](#rsp-eq-028) is for $D^{(0)}_{ia}=0$ alone. With $D^{(0)}_{ia}=0$ and $f_{ia}\ne0$ the commutator has terms with $f_{ai}$ that [`RSP-EQ-004`](#rsp-eq-004) and [`RSP-EQ-006`](#rsp-eq-006) leave out, of first order in the SCF residual. Both choices of $\mathbf z$ are correct within the order stated for the [finite residuals](#finite-residual); which one a program takes for a zero block is a matter of its design.
- *Not used:* at a stationary determinant the block $D^{(0)}_{ia}$ could be set to zero before the response, with the same relaxed density and derivative, because it contributes $-\mathbf A$ times itself to $\mathbf y$. At a finite residual this is another $\mathbf z$, and the unrelaxed matrices need the block.

$\mathcal X$, $\Omega$ and the term of dropped modes keep the forms [`RSP-EQ-002`](#rsp-eq-002), [`RSP-EQ-007`](#rsp-eq-007), [`RSP-EQ-008`](#rsp-eq-008) and [`RSP-EQ-010`](#rsp-eq-010) with this relaxed $D$. The table of blocks under [`RSP-EQ-007`](#rsp-eq-007) holds at a stationary determinant. The derivative is [`CCG-EQ-064`](coupled-cluster-gradients.md#ccg-eq-064), and the corrected energy, which contains $z$ alone and the residual of the amplitudes, is [`CCG-EQ-067`](coupled-cluster-gradients.md#ccg-eq-067).

<a id="finite-residual"></a>
## Finite residuals

An SCF iteration ends with $f_{ai}\ne0$. Let $r_{\mathrm F}=\max|f^{\sigma}_{ai}|$ and $s_z=\max|\mathbf y-\mathbf A\mathbf z|$, both in hartree. $f$ is diagonal inside the occupied and inside the virtual space, frozen orbitals included, as the last step of the SCF makes it up to rounding. $E_{\mathrm{raw}}=E_{\mathrm{HF}}+E^{(2)}$ of such a determinant has in general an error of **first** order in $r_{\mathrm F}$, although that of $E_{\mathrm{HF}}$ is of second order.

<a id="rsp-eq-011"></a>
**Equation `RSP-EQ-011`**

$$
E_{\mathrm{rc}}=E_{\mathrm{raw}}+2\sum_{\sigma}\sum_{ai}z^{\sigma}_{ai}f^{\sigma}_{ai}\qquad(\text{closed shell: }2\sum_{ai}z_{ai}f_{ai}) .
$$

Its error is of the orders $r_{\mathrm F}^2$ and $r_{\mathrm F}s_z$. These are orders, not bounds: the factors contain inverses of $\mathbf A$ and of energy denominators and grow without limit when $\mathbf A$ approaches a singular matrix. The conditions are those of the assumptions. The derivative evaluated at such a determinant keeps an error of first order in $r_{\mathrm F}$ and in $s_z$, as in [M5](../../derivations/gradients/hartree-fock-gradients.md#accuracy-at-finite-convergence); [`RSP-EQ-011`](#rsp-eq-011) does not change that.
The correction is for energies that are compared with each other along a path. It is not a new definition of the MP2 energy.

<a id="singular-response"></a>
## A singular response matrix

Let $\mathcal K\ne\{0\}$ be the **whole** null space of $\mathbf A$.

- [`RSP-EQ-004`](#rsp-eq-004) has a solution only if $\mathbf y$ is orthogonal to every vector of $\mathcal K$. If so, $\mathbf z+\mathbf l$ is a solution for every $\mathbf l\in\mathcal K$, and the relaxed density is **not unique**.
- The derivative along $x$ is the same for all solutions if $\mathbf l^{T}\mathbf g_x=0$ for every $\mathbf l\in\mathcal K$, where $\mathbf g_x$ is the derivative of $f_{ai}$ for orbitals that change only as orthonormality and the moving retained space require. This holds if a differentiable family of stationary determinants through this point exists along $x$ ([`RSP-EQ-110`](../../derivations/gradients/orbital-response.md#rsp-eq-110)). It must be shown for each $x$ that is called invariant.
- If $\mathbf l^{T}\mathbf g_x\ne0$ for one $\mathbf l$, no differentiable stationary family through **this** determinant exists along $x$, and the value of [`RSP-EQ-009`](#rsp-eq-009) depends on the solution that is taken.
- *Example:* a linear molecule with one unpaired electron in a $\pi$ level. Suppose the rotations about the axis leave the problem and the retained space invariant, and the tangent of the turned determinant spans all of $\mathcal K$. For displacements that keep this symmetry the derivative is unique, although the relaxed density is not.
  For a perturbation whose $\mathbf g_x$ has a projection on this tangent the statement before applies. Breaking the axial symmetry alone does not imply such a projection.

A computed matrix of this kind shows at most an eigenvalue **near** zero and may have an inverse. No finite calculation decides between the two cases.

<a id="rohf-later"></a>
## Not here

**ROHF.** The conditions of an ROHF determinant are others, both spins share one set of rotations, and $f_{ia}\ne0$ remains at convergence. [`RSP-EQ-003`](#rsp-eq-003) to [`RSP-EQ-006`](#rsp-eq-006), [`RSP-EQ-010`](#rsp-eq-010), [`RSP-EQ-011`](#rsp-eq-011) and the table of blocks under [`RSP-EQ-007`](#rsp-eq-007) are **not valid** for it. Its equations are those of [part B2](rohf-response.md); [`RSP-EQ-001`](#rsp-eq-001), [`RSP-EQ-002`](#rsp-eq-002) and [`RSP-EQ-007`](#rsp-eq-007) to [`RSP-EQ-009`](#rsp-eq-009) hold with the density defined there. **Contraction** over AOs: [part C](correlated-gradients.md). **Density matrices** of orders one and two: [part D](../mp2/mp2-density-matrices.md).
