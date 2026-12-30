# Orbital response of an ROHF determinant

M10, part B2. Proposed on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; implemented on 2026-12-28 in [`response_gradient`](../../../modules/response_gradient/include/mahoqc/response_gradient/response_gradient.hpp) ([results](../../verification/mp2-gradients.md#part-b2-results)), accepted by the owner on 2026-12-30. It continues the [response for RHF and UHF](orbital-response.md), whose equations [`RSP-EQ-003`](orbital-response.md#rsp-eq-003) to [`RSP-EQ-006`](orbital-response.md#rsp-eq-006) and [`RSP-EQ-011`](orbital-response.md#rsp-eq-011) are replaced here.
See the [derivation](../../derivations/gradients/rohf-response.md), the [notation](../notation.md#m10-rohf-response-notation), the [design](../../design/mp2-gradients.md#rohf-response), the [verification plan](../../verification/mp2-gradients.md#part-b2) and the [notes](../../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison). Energies are in hartree.

The correlation method hands over $D^{(0)\sigma}$ and $\Theta^{\sigma}$ as before. For the [second-order energy of ROHF](../mp2/mp2.md#rohf) $D^{(0)}$ has an occupied–virtual block, the singles of [`MPG-EQ-007`](../mp2/mp2-densities.md#mpg-eq-007).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`RSP-EQ-012`](#rsp-eq-012) | Conditions of the determinant, one for each common rotation | [`RSP-EQ-012`](#rsp-eq-012) |
| [`RSP-EQ-013`](#rsp-eq-013) | Frozen–active multipliers with singles | [`RSP-EQ-013`](#rsp-eq-013) |
| [`RSP-EQ-014`](#rsp-eq-014) | Right-hand side | [`RSP-EQ-014`](#rsp-eq-014) |
| [`RSP-EQ-015`](#rsp-eq-015) | Fock matrices of the response matrix | [`RSP-EQ-015`](#rsp-eq-015) |
| [`RSP-EQ-016`](#rsp-eq-016) | Response equation and product | [`RSP-EQ-016`](#rsp-eq-016) |
| [`RSP-EQ-017`](#rsp-eq-017) | Elements of the response matrix | [`RSP-EQ-017`](#rsp-eq-017) |
| [`RSP-EQ-018`](#rsp-eq-018) | Relaxed density | [`RSP-EQ-018`](#rsp-eq-018) |
| [`RSP-EQ-019`](#rsp-eq-019) | Energy corrected for the SCF residual | [`RSP-EQ-019`](#rsp-eq-019) |

## Setting

Two sets of real orbitals are used together.

- **Common orbitals** $C$, one set for both spins, in the classes closed (c), open (o, alpha only) and virtual (v), in this order. The conditions of the determinant and its rotations are defined here. Indices $p,q,r,s$ without a spin; matrices in this basis carry a check, $\check f^{\sigma}=C^{T}F^{\sigma}C$ with the physical spin Fock matrices.
- **Semicanonical orbitals** $C^{\sigma}=CU^{\sigma}$ of each spin, [`CC-EQ-027`](../cc/cc.md#cc-eq-027). $U^{\sigma}$ is orthogonal and does not mix occupied with virtual orbitals of its spin, but it mixes c with o for alpha and o with v for beta. Amplitudes, $D^{(0)}$, $\Theta$ and the frozen core live here; $i,j$ are occupied, $m$ is frozen, $a,b$ are virtual **for the spin in question**. $f^{\sigma}=C^{\sigma T}F^{\sigma}C^{\sigma}$ is diagonal inside both spaces; $f^{\sigma}_{ia}$ need not vanish.

A pair $(r,p)$ always has $r$ in a later class than $p$. Let $\varsigma(rp)$ be the spins for which $p$ is occupied and $r$ virtual: both for vc, alpha for vo, beta for oc. The conditions [`CC-EQ-026`](../cc/cc.md#cc-eq-026) are, one for each pair,

<a id="rsp-eq-012"></a>
**Equation `RSP-EQ-012`**

$$
g_{rp}\equiv\sum_{\sigma\in\varsigma(rp)}\check f^{\sigma}_{rp}=0:\qquad
g_{\mathrm{vc}}=\check f^{\alpha}_{\mathrm{vc}}+\check f^{\beta}_{\mathrm{vc}},\quad g_{\mathrm{vo}}=\check f^{\alpha}_{\mathrm{vo}},\quad g_{\mathrm{oc}}=\check f^{\beta}_{\mathrm{oc}} .
$$

The assumptions are [RSP-AS-003](../../derivations/gradients/orbital-response.md#rsp-as-003) and [RSP-AS-005 to RSP-AS-007](../../derivations/gradients/rohf-response.md#assumptions). $G^{\sigma}[D]$ is that of [`RSP-EQ-001`](orbital-response.md#rsp-eq-001) and is built from the AO matrices of both spins.

## Multipliers

<a id="rsp-eq-013"></a>
**Equation `RSP-EQ-013`**

$$
D^{\sigma}_{mi}=D^{\sigma}_{im}=\frac{\Theta^{\sigma}_{mi}+2\sum_af^{\sigma}_{ma}D^{(0)\sigma}_{ai}}{2(\epsilon^{\sigma}_i-\epsilon^{\sigma}_m)}\qquad(m\ \text{frozen},\ i\ \text{active}),\qquad D^{\sigma}_{mm'}=0 .
$$

Each spin has its own core and its own multipliers. They do not depend on the solution of the response equation. With $f_{ma}=0$ this is [`RSP-EQ-003`](orbital-response.md#rsp-eq-003). Let $D'$ be $D^{(0)}$ with this block added.

<a id="rsp-eq-014"></a>
**Equation `RSP-EQ-014`**

$$
y^{\sigma}_{ai}=\tfrac12\bigl(\Theta^{\sigma}_{ia}-\Theta^{\sigma}_{ai}\bigr)-\bigl(f^{\sigma}D'^{\sigma}-D'^{\sigma}f^{\sigma}\bigr)_{ai}-G^{\sigma}[D']_{ai},\qquad
y_{rp}=\sum_{\sigma\in\varsigma(rp)}\sum_{ai}U^{\sigma}_{ra}y^{\sigma}_{ai}U^{\sigma}_{pi} .
$$

$i$ runs over all occupied orbitals of the spin, frozen ones included, and the products with $f$ over all retained orbitals. There is **one** number $y_{rp}$ for a common rotation, also where it moves both spins.

In the response matrix, and nowhere else, the Fock matrices are replaced by matrices that fulfil the conditions exactly:

<a id="rsp-eq-015"></a>
**Equation `RSP-EQ-015`**

$$
\hat f^{\alpha}_{\mathrm{vc}}=-\hat f^{\beta}_{\mathrm{vc}}=\tfrac12\bigl(\check f^{\alpha}_{\mathrm{vc}}-\check f^{\beta}_{\mathrm{vc}}\bigr),\qquad \hat f^{\alpha}_{\mathrm{vo}}=0,\qquad \hat f^{\beta}_{\mathrm{oc}}=0,\qquad \hat f^{\sigma}=\check f^{\sigma}\ \text{in all other blocks},
$$

with symmetric $\hat f^{\sigma}$. At a stationary determinant $\hat f=\check f$. Put a vector $z_{rp}$ into two symmetric matrices, $Z^{\sigma}_{rp}=Z^{\sigma}_{pr}=z_{rp}$ if $\sigma\in\varsigma(rp)$ and zero elsewhere: $Z^{\alpha}$ has the blocks vc and vo, $Z^{\beta}$ has vc and oc.

<a id="rsp-eq-016"></a>
**Equation `RSP-EQ-016`**

$$
\mathbf A\mathbf z=\mathbf y,\qquad(\mathbf A\mathbf z)_{rp}=\sum_{\sigma=\alpha,\beta}\bigl(\hat f^{\sigma}Z^{\sigma}-Z^{\sigma}\hat f^{\sigma}\bigr)_{rp}+\sum_{\sigma\in\varsigma(rp)}\check G^{\sigma}[Z]_{rp} .
$$

The commutator is summed over **both** spins for every pair, the two-electron part over the spins of the pair only. One product needs one Fock build. By elements, with all integrals and Fock matrices in the common orbitals,

<a id="rsp-eq-017"></a>
**Equation `RSP-EQ-017`**

$$
\begin{aligned}
A_{rp,sq}={}&\sum_{\sigma\in\varsigma(rp)}\sum_{\tau\in\varsigma(sq)}\bigl\{2(rp|sq)-\delta_{\sigma\tau}\bigl[(rs|pq)+(rq|ps)\bigr]\bigr\}\\
&+\sum_{\tau\in\varsigma(sq)}\bigl\{\delta_{pq}\hat f^{\tau}_{rs}-\delta_{rs}\hat f^{\tau}_{pq}+\delta_{ps}\hat f^{\tau}_{rq}-\delta_{rq}\hat f^{\tau}_{ps}\bigr\} .
\end{aligned}
$$

The last two terms connect a closed–open with an open–virtual rotation through $\hat f^{\sigma}_{\mathrm{vc}}$ and have no counterpart for UHF. $\mathbf A$ is symmetric. At a stationary determinant it is half of the matrix of second derivatives of the ROHF energy with respect to real rotations of the common orbitals, at a residual that of the energy with fixed operators added ([derivation](../../derivations/gradients/rohf-response.md#rsp-eq-117)). As for UHF it can be indefinite or singular.

## Densities and derivative

<a id="rsp-eq-018"></a>
**Equation `RSP-EQ-018`**

$$
D^{\sigma}=D'^{\sigma}+U^{\sigma T}Z^{\sigma}U^{\sigma}.
$$

The last term has occupied–virtual elements only, and there it is **added** to the singles: $D^{\sigma}_{ai}=D^{(0)\sigma}_{ai}+(U^{\sigma T}Z^{\sigma}U^{\sigma})_{ai}$. With this $D$

- $\mathcal X^{\sigma}$ is [`RSP-EQ-002`](orbital-response.md#rsp-eq-002), and at a stationary determinant $\sum_{\sigma}U^{\sigma}\mathcal X^{\sigma}U^{\sigma T}$ is symmetric. $\mathcal X^{\sigma}$ of one spin is in general **not**;
- the energy-weighted density is [`RSP-EQ-007`](orbital-response.md#rsp-eq-007), the term of dropped modes [`RSP-EQ-008`](orbital-response.md#rsp-eq-008), and the derivative of $E_{\mathrm{HF}}+E^{(2)}$ is [`RSP-EQ-009`](orbital-response.md#rsp-eq-009), all unchanged. The singles need no term of their own: they are contained in $D$;
- $\Omega$ is defined as the **sum** over the spins only, because orthonormality is one condition for both. The table of blocks under [`RSP-EQ-007`](orbital-response.md#rsp-eq-007) uses $f_{ia}=0$ and is **not valid**.

Without singles **and** doubles $\Omega$ and the derivative are those of [M5](hartree-fock-gradients.md) at every residual. "No double is possible" is not enough: with one frozen orbital of each spin a determinant of two alpha electrons and one beta electron has no doubles, but it can have singles and a correlation part.

<a id="rohf-finite-residual"></a>
## Finite residuals

Let $r_{\mathrm F}=\max|g_{rp}|$ and $s_z=\max|\mathbf y-\mathbf A\mathbf z|$. $f^{\sigma}_{ia}$ is **not** a measure of convergence here. The physical $f$ is used everywhere except in $\mathbf A$, that is in the singles, [`RSP-EQ-013`](#rsp-eq-013), [`RSP-EQ-014`](#rsp-eq-014), $\mathcal X$ and $\Omega$.

<a id="rsp-eq-019"></a>
**Equation `RSP-EQ-019`**

$$
E_{\mathrm{rc}}=E_{\mathrm{raw}}+2\sum_{rp}z_{rp}g_{rp} .
$$

Its error is of the orders $r_{\mathrm F}^2$ and $r_{\mathrm F}s_z$, that of $E_{\mathrm{raw}}$ in general of the order $r_{\mathrm F}$, with the reservations of [`RSP-EQ-011`](orbital-response.md#finite-residual). The form $2\sum D_{ai}f_{ai}$ of UHF is **wrong** for ROHF: it would add $2E_{\mathrm S}$ even at convergence.

Reason for [`RSP-EQ-015`](#rsp-eq-015): with the physical Fock matrices $\mathbf A$ is not symmetric at a residual if all three classes are present ([`RSP-EQ-117`](../../derivations/gradients/rohf-response.md#rsp-eq-117)), and the solver needs a symmetric matrix. The replacement changes $\mathbf z$ in first order of $r_{\mathrm F}$ and thus $E_{\mathrm{rc}}$ in second. It is not the average of the matrix and its transpose. The derivative keeps an error of first order in $r_{\mathrm F}$ and $s_z$.

<a id="rohf-closed-shell"></a>
## No open orbital

A closed shell given as ROHF uses the equations of this document. In the same orbitals $\mathbf A$ is twice the matrix of [`RSP-EQ-006`](orbital-response.md#rsp-eq-006). At a stationary determinant $\mathbf z$ is half of the $\mathbf z$ there, that of one spin, and all densities and the derivative are those of RHF. At a residual this holds only up to terms of the residual:

- the commutator in [`RSP-EQ-014`](#rsp-eq-014) has no counterpart in [`RSP-EQ-006`](orbital-response.md#rsp-eq-006), and $\mathbf z$, the relaxed density and the derivative differ in **first** order of the residual;
- the singles $f_{ia}/(\epsilon_i-\epsilon_a)$ change the energy, the relaxed density and the derivative in second order only.

Both sets of equations are correct within their own error, which is of first order for the derivative. If singles and commutator are left out, both give the same matrices at every residual ([`RSP-EQ-120`](../../derivations/gradients/rohf-response.md#rsp-eq-120)).

## A singular response matrix

The statements on [uniqueness](orbital-response.md#singular-response) hold with the matrix of [`RSP-EQ-016`](#rsp-eq-016) and with $\mathbf g_x$, the derivative of [`RSP-EQ-012`](#rsp-eq-012) for common orbitals that change only as orthonormality and the moving retained space require.
*Example:* a linear molecule with one unpaired electron in a $\pi$ level. The null vector is the part of the turn of **all** orbitals about the axis that lies in the pairs $(r,p)$. If one electron occupies the level and no other $\pi$ orbital is occupied, it mixes the open orbital with virtual ones. With three electrons it mixes the closed $\pi$ orbital with the open one, but the two have different radial parts in general, so that it also has elements between closed and virtual and between open and virtual orbitals. Under the conditions stated there $\mathbf z$ and the relaxed density are then not unique, and the derivative along paths that keep the axis is.
