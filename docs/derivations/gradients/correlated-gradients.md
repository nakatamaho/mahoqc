# From spin orbitals to weights over basis functions

M10, part C. Independent derivation, proposed on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. The results are in the [formulation](../../formulation/gradients/correlated-gradients.md). Assumptions: those of the [response](orbital-response.md#assumptions) and [that of ROHF](rohf-response.md#assumptions) for the statement that the value is a derivative; none for the identities between sums. Real orbitals and integrals.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`RSP-EQ-121`](#rsp-eq-121) | Weights as they follow from spin orbitals | [`RSP-EQ-020`](../../formulation/gradients/correlated-gradients.md#rsp-eq-020) |
| [`RSP-EQ-122`](#rsp-eq-122) | Average over the permutations | [`RSP-EQ-021`](../../formulation/gradients/correlated-gradients.md#rsp-eq-021) |
| [`RSP-EQ-123`](#rsp-eq-123) | Images of a shell quartet | [`RSP-EQ-025`](../../formulation/gradients/correlated-gradients.md#rsp-eq-025) |
| [`RSP-EQ-124`](#rsp-eq-124) | Derivative of the corrected energy along any family | [`RSP-EQ-124`](#rsp-eq-124) |
| [`RSP-EQ-125`](#rsp-eq-125) | Torque at a residual | [`RSP-EQ-027`](../../formulation/gradients/correlated-gradients.md#rsp-eq-027) |

## Weights

Start from [`RSP-EQ-009`](../../formulation/gradients/orbital-response.md#rsp-eq-009). For real orbitals $\langle PJ\Vert QJ\rangle=(PQ|JJ)-(PJ|JQ)$, the second integral for equal spins only. Insert the expansions, use $P^{\sigma}_{\mu\nu}=\sum_IC_{\mu I}C_{\nu I}$ and exchange $\lambda$ and $\kappa$ in the second integral. In $\tfrac12\sum t_{IJ}^{AB}\langle IJ\Vert AB\rangle$ both integrals give the same, because $t$ is antisymmetric: $\sum t_{IJ}^{AB}(IA|JB)$, where $I,A$ have one spin and $J,B$ one. The three sums are $\sum\Gamma^{0}_{\mu\nu\lambda\kappa}(\mu\nu|\lambda\kappa)^x$ with

<a id="rsp-eq-121"></a>
**Equation `RSP-EQ-121`**

$$
\Gamma^{0}_{\mu\nu\lambda\kappa}=\bigl(\tfrac12P+D\bigr)_{\mu\nu}P_{\lambda\kappa}-\sum_{\sigma}\bigl(\tfrac12P^{\sigma}+D^{\sigma}\bigr)_{\mu\lambda}P^{\sigma}_{\nu\kappa}+\sum_{\sigma\tau}\sum_{ijab}t_{ij}^{ab}{}^{\sigma\tau}C^{\sigma}_{\mu i}C^{\sigma}_{\nu a}C^{\tau}_{\lambda j}C^{\tau}_{\kappa b} .
$$

For RHF $P^{\sigma}=\tfrac12P$, $D^{\sigma}=\tfrac12D$. The sum of the amplitudes over the four combinations of spins is $2(t_{ij}^{ab}-t_{ij}^{ba})+2t_{ij}^{ab}=2\tilde t_{ij}^{ab}$.

The integrals and their derivatives do not change under $\mu\leftrightarrow\nu$, $\lambda\leftrightarrow\kappa$ and $(\mu\nu)\leftrightarrow(\lambda\kappa)$, which generate a group $\mathcal G$ of eight permutations. For every weight, symmetric or not,

<a id="rsp-eq-122"></a>
**Equation `RSP-EQ-122`**

$$
\sum_{\mu\nu\lambda\kappa}\Gamma^{0}_{\mu\nu\lambda\kappa}(\mu\nu|\lambda\kappa)^x=\sum_{\mu\nu\lambda\kappa}\Gamma_{\mu\nu\lambda\kappa}(\mu\nu|\lambda\kappa)^x,\qquad\Gamma_{\mu\nu\lambda\kappa}=\tfrac18\sum_{\pi\in\mathcal G}\Gamma^{0}_{\pi(\mu\nu\lambda\kappa)} .
$$

*Separable part.* $D_{\mu\nu}P_{\lambda\kappa}$ has two different images, $PP$ one, $D^{\sigma}_{\mu\lambda}P^{\sigma}_{\nu\kappa}$ four and $P^{\sigma}_{\mu\lambda}P^{\sigma}_{\nu\kappa}$ two, since all matrices are symmetric. This is [`RSP-EQ-021`](../../formulation/gradients/correlated-gradients.md#rsp-eq-021).
*Nonseparable part.* The exchange of both pairs changes nothing, because the sum runs over both orders of the spins and $t_{ij}^{ab}{}^{\sigma\tau}=t_{ji}^{ba}{}^{\tau\sigma}$. The average over the other four is [`RSP-EQ-022`](../../formulation/gradients/correlated-gradients.md#rsp-eq-022). There the factor $\tfrac14$ is $\tfrac12\cdot\tfrac12$, one for each pair; doing the sums over $i,a$ first gives [`RSP-EQ-024`](../../formulation/gradients/correlated-gradients.md#rsp-eq-024). For the closed shell the factor is $\tfrac14\cdot2$.

## Canonical quartets of shells

$\mathcal G$ acts on quartets of shells in the same way. If the weight is symmetric, the sum over all functions of a block has the same value for every image of its quartet: the images of the functions run over the block of the image. The images of $(\mathrm{MNKL})$ are different in as many ways as there are independent exchanges that change it,

<a id="rsp-eq-123"></a>
**Equation `RSP-EQ-123`**

$$
\#\{\pi(\mathrm{MNKL}):\pi\in\mathcal G\}=(1+[\mathrm M\ne\mathrm N])(1+[\mathrm K\ne\mathrm L])(1+[\{\mathrm{MN}\}\ne\{\mathrm{KL}\}]) ,
$$

and exactly one image is canonical. If both pairs are equal, an exchange inside one of them still gives another quartet, so that $(\mathrm{MNMN})$ with $\mathrm M\ne\mathrm N$ has four images. This is [`RSP-EQ-025`](../../formulation/gradients/correlated-gradients.md#rsp-eq-025). The derivative kernels return one block for each center; a derivative with respect to a nucleus is the sum over the centers on it, and only this sum needs the symmetry.

## Derivative of the corrected energy

Take **any** differentiable family of determinants in the retained space, not stationary, with a common frame $C(x)$: the common orbitals of ROHF, for UHF one set for each spin. RHF is UHF with equal spins here, each with half of the $z$ of the closed shell. Canonical or semicanonical orbitals are made from it at each $x$, with the lowest ones frozen. Let $z_{rp}(x)$ be any differentiable numbers in this frame. The conditions $g_{rp}$ are [`RSP-EQ-012`](../../formulation/gradients/rohf-response.md#rsp-eq-012), for UHF $f^{\sigma}_{ai}$ for each spin. Then
$E_{\mathrm{rc}}(x)=E_{\mathrm{HF}}+E^{(2)}+2\sum z_{rp}g_{rp}$ is the value of the Lagrangian for these arguments, whatever they are.

Differentiate it. The amplitudes and the turns of the canonical orbitals inside the frame, those between frozen and active orbitals included, do not contribute: the Lagrangian is stationary with respect to them at every residual, [`RSP-EQ-113`](rohf-response.md#rsp-eq-113) (ii). The $z$ contribute $2\sum g_{rp}z^x_{rp}$. For the coefficients let $C'=C(K-\tfrac12S^x)+U_{\mathrm d}V$ with antisymmetric $K=\tfrac12(H-H^{T})$, $H=C^{T}SC'$.
$U_{\mathrm d}V$ gives the term of the dropped modes. $K$ meets the antisymmetric part of the generalized matrix, which is not zero now. $-\tfrac12S^x$ meets the symmetric part and gives $-\sum\tfrac14(\mathcal X+\mathcal X^{T})_{pq}S^x_{pq}$, while $\Omega$ is formed with $P^{\sigma}F^{\sigma}P^{\sigma}$. By [`GRD-EQ-107`](hartree-fock-gradients.md#grd-eq-107) the difference of the two is $\tfrac12\sum_{rp}g_{rp}(\mathbf c_r\mathbf c_p^{T}+\mathbf c_p\mathbf c_r^{T})$. With $g_x$ for [`RSP-EQ-020`](../../formulation/gradients/correlated-gradients.md#rsp-eq-020) along $x$:

<a id="rsp-eq-124"></a>
**Equation `RSP-EQ-124`**

$$
\frac{\mathrm{d}E_{\mathrm{rc}}}{\mathrm{d}x}=g_x+\sum_{p>q}K_{pq}\mathcal A_{pq}+\sum_{rp}\bigl(2g_{rp}z^x_{rp}-g_{rp}S^x_{rp}\bigr) .
$$

$\mathcal A$ is the **difference** $\mathcal X-\mathcal X^{T}$, without a factor one half: for ROHF the summed one of [`RSP-EQ-118`](rohf-response.md#rsp-eq-118), for UHF that of [`RSP-EQ-111`](orbital-response.md#rsp-eq-111) for each spin, with all sums over both spins. $K$, $\mathcal A$, $z$, $g$ and the elements of $S^x$ belong to the same frame; if the frame of a UHF spin is not canonical, the matrix of [`RSP-EQ-111`](orbital-response.md#rsp-eq-111) is turned back to it. All terms after $g_x$ are linear in $g_{rp}$ or in $\mathbf y-\mathbf A\mathbf z$. On a stationary family with a solved response equation they vanish.

*Use.* An optimizer sees energies and gradients of separate, unfinished determinants. There $E_{\mathrm{rc}}-E=O(r_{\mathrm F}^2)+O(r_{\mathrm F}s_z)$ and $g_x-\mathrm{d}E/\mathrm{d}x=O(r_{\mathrm F})+O(s_z)$. The independent calculations do not specify a differentiable family or its tangent, so $\mathrm{d}E_{\mathrm{rc}}/\mathrm{d}x$ is a tool of the analysis and no quantity of a calculation.

## Sums of forces and torque

*Forces.* A common shift of all centers changes no integral: $\sum_AO^{(A\iota)}=0$ for $S$, $h$ and the repulsion integrals ([`DRV-EQ-008`](../../formulation/gradients/derivative-integrals.md#drv-eq-008)). Each term is linear in one kind of derivative integral, the term of dropped modes in $S^{(A\iota)}$, with factors that do not depend on $A$. The sum over $A$ does not see to which nucleus a block was given.

*Torque.* Rotate all nuclei about an axis by the angle $\theta$. If each shell is mapped onto itself, the functions at the turned nuclei are linear combinations of the turned functions, and the integrals change by a matrix $\mathsf a$: $S^x=\mathsf a^{T}S+S\mathsf a$, likewise for $h$ and for each index of the repulsion integrals. The coefficients $C'=-\mathsf aC$ describe the turned determinant. For solid harmonics $\mathsf a$ is antisymmetric, $S$ changes by an orthogonal similarity and the turned retained space is again the retained one; without dropped modes this holds for any $\mathsf a$.
The family has constant $E_{\mathrm{HF}}$, $E^{(2)}$ and $g_{rp}$. Keep $z_{rp}$ constant. Then [`RSP-EQ-124`](#rsp-eq-124) with zero on the left side is the torque about the axis:

<a id="rsp-eq-125"></a>
**Equation `RSP-EQ-125`**

$$
\mathbf e\cdot\sum_A(\mathbf R_A-\mathbf o)\times\mathbf g_A=-\sum_{p>q}K_{pq}\mathcal A_{pq}+\sum_{rp}g_{rp}S^x_{rp},\qquad K=-\tfrac12\bigl(C^{T}S\mathsf aC-C^{T}\mathsf a^{T}SC\bigr) .
$$

$\mathcal A=\mathcal X-\mathcal X^{T}$ as above. The torque is zero for a stationary determinant with a solved response equation. The nuclear term is contained in $\mathbf g_A$ and has no torque of its own. For Cartesian shells with dropped modes the turned space need not be the retained space of the turned molecule, so neither statement on the torque is guaranteed.

<a id="contraction-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_correlated_gradient.py`](../../../tools/symbolic/verify_correlated_gradient.py) (CTest `symbolic-correlated-weights`, `symbolic-correlated-families`): RHF, UHF and ROHF models of [part B](orbital-response.md#rsp-checks) and [part B2](rohf-response.md#rohf-rsp-checks) with frozen orbitals of one and both spins, two open orbitals, one dropped mode, and with a residual for RHF and ROHF. Also UHF with a residual, unequal spins and an alpha core. Finite evidence for these models. Not in it: Gaussian functions, nuclear coordinates and the nuclear term; the forces of three centers there are electronic terms with random derivative integrals.

| ID | Transformation | Check |
| --- | --- | --- |
| `RSP-TR-018` | [`RSP-EQ-121`](#rsp-eq-121) → [`RSP-EQ-020`](../../formulation/gradients/correlated-gradients.md#rsp-eq-020) to [`RSP-EQ-023`](../../formulation/gradients/correlated-gradients.md#rsp-eq-023) | Total against the derivative of the energy from one response calculation; each two-electron term against spin orbitals. Control: each correlation term left out |
| `RSP-TR-019` | [`RSP-EQ-122`](#rsp-eq-122), [`RSP-EQ-123`](#rsp-eq-123) → [`RSP-EQ-025`](../../formulation/gradients/correlated-gradients.md#rsp-eq-025) | Average of the first form; canonical quartets of shells with one and two functions, equal shells included, against the full sum, also for random weights. Control: weights without the average |
| `RSP-TR-020` | [`RSP-EQ-022`](../../formulation/gradients/correlated-gradients.md#rsp-eq-022), [`RSP-EQ-023`](../../formulation/gradients/correlated-gradients.md#rsp-eq-023) → [`RSP-EQ-024`](../../formulation/gradients/correlated-gradients.md#rsp-eq-024) | Every element for every pair of shells. Control: one of the two assignments of $\mu,\nu$ |
| `RSP-TR-021` | [`RSP-EQ-026`](../../formulation/gradients/correlated-gradients.md#rsp-eq-026) | Each reference part against a calculation without correlation on the same determinant; each correlation part of $\Omega$ and $\mathcal M$ from $\mathcal X_{\mathrm c}$ with its AO row; sum of the parts. Every correlation part zero with all occupied orbitals frozen, at a residual, with a dropped mode |
| `RSP-TR-022` | [`RSP-EQ-124`](#rsp-eq-124) | Random families at a residual, random $z$ and $z^x$ |
| `RSP-TR-023` | [`RSP-EQ-125`](#rsp-eq-125) → [`RSP-EQ-027`](../../formulation/gradients/correlated-gradients.md#rsp-eq-027) | Forces of three centers for each term; no torque for antisymmetric $\mathsf a$, with dropped modes too, and its value at a residual. Control: an arbitrary $\mathsf a$ with a dropped mode |
