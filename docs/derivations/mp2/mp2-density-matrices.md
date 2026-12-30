# Density matrices as derivatives with respect to general operators

M10, part D. Independent derivation, proposed on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. The results are in the [formulation](../../formulation/mp2/mp2-density-matrices.md). It starts from the functional of [part A](mp2-densities.md) and the Lagrangians of the response for [RHF and UHF](../gradients/orbital-response.md) and [ROHF](../gradients/rohf-response.md). Published definitions are compared [afterwards](../../notes/mp2/m10-mp2-gradients-notes.md#density-matrix-comparison).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MPG-EQ-108`](#mpg-eq-108) | Energy as a linear function of a general Hamiltonian | [`MPG-EQ-014`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-014) |
| [`MPG-EQ-109`](#mpg-eq-109) | Coefficients of the two-electron operator | [`MPG-EQ-012`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-012) |
| [`MPG-EQ-110`](#mpg-eq-110) | Derivative with orbitals that follow | [`MPG-EQ-013`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-013) |
| [`MPG-EQ-111`](#mpg-eq-111) | What integrals over real orbitals leave open | [`MPG-EQ-111`](#mpg-eq-111) |
| [`MPG-EQ-112`](#mpg-eq-112) | Partial trace of the terms | [`MPG-EQ-015`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-015) |
| [`MPG-EQ-113`](#mpg-eq-113) | A plane in which an occupation exceeds one | [`MPG-EQ-020`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-020) |

## Assumptions

Those of part A: [MP2-AS-003, MP2-AS-004](mp2.md#rohf) and [MPG-AS-001](mp2-densities.md#mpg-as-001). For the relaxed matrices in addition [RSP-AS-001 to RSP-AS-004](../gradients/orbital-response.md#assumptions), for ROHF [RSP-AS-003 and RSP-AS-005 to RSP-AS-007](../gradients/rohf-response.md#assumptions). The identities between sums need neither stationarity nor amplitudes that solve an equation; this is said where it is used.

## A general Hamiltonian

Let $\hat H=E_{\mathrm{nuc}}+\sum h_{PQ}a_P^{\dagger}a_Q+\tfrac14\sum v_{PQRS}a_P^{\dagger}a_Q^{\dagger}a_Sa_R$ with real numbers $v$ that are antisymmetric in each pair, symmetric under the exchange of the pairs and conserve the number of electrons of each spin, and nothing else. $\langle PQ\Vert RS\rangle$ is a special case. The determinant energy, the Fock matrix and the coupling to doubles are the operators of [part A](mp2-densities.md) for this $\hat H$; each is linear in $h$ and $v$:

<a id="mpg-eq-108"></a>
**Equation `MPG-EQ-108`**

$$
\begin{aligned}
&E_{\mathrm{HF}}=E_{\mathrm{nuc}}+\sum_In_Ih_{II}+\tfrac12\sum_{IJ}n_In_Jv_{IJIJ},\qquad f_{PQ}=h_{PQ}+\sum_Jn_Jv_{PJQJ},\\
&\mathcal E[D,t]\equiv E_{\mathrm{HF}}+\tfrac12\sum_{IJAB}t_{IJ}^{AB}v_{IJAB}+\sum_{PQ}D_{PQ}f_{PQ} .
\end{aligned}
$$

Sums over $I,J$ with $n$ run over all occupied orbitals, frozen ones included. With $D=D^{(0)}[t]$ and any $t$ this is $E_{\mathrm{HF}}$ plus the functional [`MPG-EQ-001`](../../formulation/mp2/mp2-densities.md#mpg-eq-001).

$\mathcal E$ is linear in $h$ and in $v$. The coefficient of $h_{PQ}$ is $n_P\delta_{PQ}+D_{PQ}$. For $v$ write each term as $\tfrac14\sum v_{PQRS}\,c^{PQ}_{RS}$ and replace $c$ by its part that is antisymmetric in each pair and symmetric under the exchange of the pairs, which changes no sum:

<a id="mpg-eq-109"></a>
**Equation `MPG-EQ-109`**

$$
\begin{aligned}
\tfrac12\sum n_In_Jv_{IJIJ}&\ \to\ n_Pn_Q(\delta_{PR}\delta_{QS}-\delta_{PS}\delta_{QR}),\\
\sum D_{PQ}n_Jv_{PJQJ}&\ \to\ D_{PR}n_Q\delta_{QS}+n_P\delta_{PR}D_{QS}-D_{PS}n_Q\delta_{QR}-n_P\delta_{PS}D_{QR},\\
\tfrac12\sum t_{IJ}^{AB}v_{IJAB}&\ \to\ t_{PQ}^{RS}+t_{RS}^{PQ} .
\end{aligned}
$$

In the second line the term $4D_{PR}n_Q\delta_{QS}$ has four images under the two exchanges inside the pairs taken with their signs. In the third $2t_{PQ}^{RS}$ is antisymmetric already and the exchange of the pairs gives the second half. The sum is [`MPG-EQ-012`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-012), and $\mathcal E=E_{\mathrm{nuc}}+\sum h\gamma+\tfrac14\sum v\Gamma$ is [`MPG-EQ-014`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-014) for arbitrary $D$ and $t$.
The numbers $v_{PQRS}$ with $P<Q$, $R<S$ and the pair $PQ$ not after $RS$ are independent. $\Gamma$ is therefore the **only** matrix with these symmetries whose contraction with every such $v$ is $\mathcal E-E_{\mathrm{nuc}}-\sum h\gamma$. An off-diagonal pair of pairs is counted twice in the contraction: the derivative with respect to one independent number is $\Gamma^{PQ}_{RS}$ for $PQ=RS$ and twice this otherwise.

*Values.* With levels $\epsilon$ in the equations of the amplitudes and $f=\epsilon+\delta$ inside the spaces, [`MPG-EQ-004`](../../formulation/mp2/mp2-densities.md#mpg-eq-004) gives $\mathcal E[D^{(0)},t]=E_{\mathrm{raw}}+\sum D^{(0)}_{PQ}\delta_{PQ}$. Replacing $D^{(0)}$ by $D$ adds $\sum(D-D^{(0)})_{PQ}f_{PQ}$: $2\sum z f$ over the conditions, which is $E_{\mathrm{rc}}-E_{\mathrm{raw}}$, and the frozen–active part times $\delta$. No equation for the multipliers is used.

## Fixed orbitals

Replace $h,v$ by $h+\eta V$, $v+\eta W$ and keep the orbitals and the frozen set. The energy is $\mathcal E[D^{(0)}[t],t]$ at the amplitudes that solve their equations for this $\eta$, and it is stationary in them. The derivative is the explicit one, $\mathcal E$ with $V,W$ in place of $h,v$ and without $E_{\mathrm{nuc}}$: [`MPG-EQ-013`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-013) for the unrelaxed pair. For ROHF it contains $2\sum t_I^Af^W_{IA}$ with $f^W=V+\sum_Jn_JW_{\cdot J\cdot J}$, through $D^{(0)}_{IA}=t_I^A$.
For RHF and UHF the functional has no singles and $f^W_{IA}$ does not enter. The derivative with respect to an operator that connects occupied with virtual orbitals is therefore zero, at order two for one more occupied index on one side. This is a value and no convention: the element is measured, and it is zero.

## Orbitals that follow

Now let the determinant stay stationary and the frozen orbitals uncoupled. The Lagrangian of [part B](../gradients/orbital-response.md#rsp-eq-101) or [B2](../gradients/rohf-response.md#rsp-eq-112) without the term of orthonormality, which $\hat V$ and $\hat W$ do not touch, is $\mathcal E[D,t]$ with the relaxed $D$. It is stationary in orbitals, amplitudes and multipliers, so that again only the explicit dependence on $\eta$ remains:

<a id="mpg-eq-110"></a>
**Equation `MPG-EQ-110`**

$$
\frac{\mathrm{d}E}{\mathrm{d}\eta}=\left.\frac{\partial\mathcal E[D,t]}{\partial\eta}\right|_{C,t,D}=\sum_{PQ}V_{PQ}\gamma^{P}_{Q}+\tfrac14\sum_{PQRS}W_{PQRS}\Gamma^{PQ}_{RS} .
$$

The multipliers are those of the unperturbed problem: the stationarity with respect to the orbitals is needed at $\eta=0$ only. The steps of [part B](../gradients/orbital-response.md) that need integrals over real orbitals are all taken there. $\hat W$ needs less: $f^W$ is real and symmetric for the symmetries assumed, and $2f^W_{AI}$ is the slope of its determinant energy along a real rotation.
For RHF one set of orbitals serves both spins and only the sum of the conditions over the spins is imposed. The statement then holds for operators that keep the determinant closed, that is for those that do not change when alpha and beta are interchanged at all indices at once; $D^{\alpha}=D^{\beta}$. $V$ is then the same for both spins, but $W$ need not be free of spin: its $\alpha\alpha$ and $\alpha\beta$ numbers are independent of each other.

*Uniqueness for RHF.* $\gamma$ and $\Gamma$ do not change under this interchange, since $D^{\alpha}=D^{\beta}$, $t^{\alpha\alpha}=t^{\beta\beta}$ and $t_{ij}^{ab}{}^{\alpha\beta}=t_{ji}^{ba}{}^{\alpha\beta}$. If two such tensors have the same contraction with all operators of this kind, take their difference as the operator: the sum of its squares is zero. Operators **without spin** have $W$ from numbers $u_{prqs}$ that are the same for all four pairs of spins, and see of $\Gamma$ only the sum $\sum_{\sigma\tau}\Gamma^{p\sigma,q\tau}_{r\sigma,s\tau}$.
A tensor $a^{pq}_{rs}$ with the symmetries of $\Gamma$ in $\alpha\alpha$ and $\beta\beta$ and $-a^{pq}_{rs}$ in $\alpha\beta$ and $\beta\alpha$ has the sum zero and stays open. It would be excluded by the relation $\Gamma^{\alpha\alpha}=\Gamma^{\alpha\beta}-(\Gamma^{\alpha\beta}$ with exchanged lower indices$)$ of [`MPG-EQ-016`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-016), but this is a property of the result and no part of the definition.

## What real orbitals leave open

For real orbitals $\langle PQ\Vert RS\rangle=(PR|QS)-(PS|QR)$ with $(PR|QS)=(RP|QS)$. Take antisymmetric matrices $a,b$ over the spatial indices of each spin and add to $\Gamma$ the matrix

<a id="mpg-eq-111"></a>
**Equation `MPG-EQ-111`**

$$
\delta\Gamma^{p\alpha,q\beta}_{r\alpha,s\beta}=a_{pr}b_{qs}\quad\Longrightarrow\quad\tfrac14\sum_{PQRS}\langle PQ\Vert RS\rangle\,\delta\Gamma^{PQ}_{RS}=\sum_{pqrs}(pr|qs)\,a_{pr}b_{qs}=0 .
$$

With the images under the exchanges inside the pairs it has all symmetries of $\Gamma$: exchanging both pairs changes the sign of $a$ and of $b$. For a closed shell $a=b$ keeps the symmetry between the spins as well. No energy and no force can see it; an operator of the general kind can. This is why [`MPG-EQ-013`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-013) asks for all $\hat W$. The part of $\Gamma$ that forces do see is, over AOs, the sum of the weights of part C: $\tfrac12\sum_{\sigma\tau}\Gamma^{p\sigma,q\tau}_{r\sigma,s\tau}$ carried to AOs in the places $\mu\nu\lambda\kappa=prqs$ and averaged over the eight permutations is
$\Gamma^{\mathrm{sep}}+\Gamma^{\mathrm{ns}}$ of [`RSP-EQ-021`](../../formulation/gradients/correlated-gradients.md#rsp-eq-021) and [`RSP-EQ-022`](../../formulation/gradients/correlated-gradients.md#rsp-eq-022).

## Partial traces

Set $S=R$ in the last places of [`MPG-EQ-109`](#mpg-eq-109), let $P,Q$ have spin $\sigma$ and sum $R$ over spin $\tau$. The amplitudes give nothing, since no index is occupied and virtual at once. With $\theta_{\tau}=\sum_{R\in\tau}D_{RR}$

<a id="mpg-eq-112"></a>
**Equation `MPG-EQ-112`**

$$
\sum_{R\in\tau}\Gamma^{PR}_{QR}=N_{\tau}\bigl(n_P\delta_{PQ}+D_{PQ}\bigr)+n_P\delta_{PQ}\,\theta_{\tau}-\delta_{\sigma\tau}\bigl(n_P\delta_{PQ}+(n_P+n_Q)D_{PQ}\bigr) .
$$

$\theta_{\tau}=0$: for $D^{(0)}$ by [`MPG-EQ-103`](mp2-densities.md#mpg-eq-103), and the multipliers have no diagonal elements. Subtracting $(N_{\tau}-\delta_{\sigma\tau})\gamma^{P}_{Q}$ leaves $\delta_{\sigma\tau}(1-n_P-n_Q)D_{PQ}$, which is [`MPG-EQ-015`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-015). Setting $P=Q$ and summing over everything gives $N(N-1)+\sum_Ps_{PP}D_{PP}$ with $\sum_AD_{AA}=-\sum_ID_{II}$.
The matrix of a state would contain products of two amplitudes with four occupied, four virtual or mixed indices. They are quadratic in the amplitudes, as are the occupied and virtual diagonal blocks of $D^{(0)}$; its occupied–virtual block for ROHF is linear in the singles. The two-electron operator enters $\mathcal E$ in two ways: through $f$, whose change multiplies $D$ and gives the terms $Dn$ of $\Gamma$, and through the doubles part of the perturbation, which multiplies one amplitude. The perturbation between two first-order functions would give the energy of third order. Its products of two amplitudes are not in $\mathcal E$. The defect is the trace of what is missing.

## Common orbitals

For $C'=CR$ with an orthogonal $R$ for each spin that does not mix occupied with virtual orbitals, $n$ keeps its form, $D$ and $t$ turn as in [`MPG-EQ-006`](../../formulation/mp2/mp2-densities.md#mpg-eq-006), and each index of $\Gamma$ carries one factor. That the frozen orbitals are mixed with active ones does no harm: the formula contains the **turned** amplitudes, whose zeros are no longer at the frozen places. For ROHF $R=U^{\sigma T}$, [`MPG-EQ-017`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-017).

## Occupations

$\gamma^{\sigma}$ over orbitals and $X^{T}S\gamma^{\sigma}_{\mathrm{AO}}SX=Q^{\sigma}\gamma^{\sigma}Q^{\sigma T}$, $Q^{\sigma}=X^{T}SC^{\sigma}$, have the same eigenvalues, because $Q^{\sigma}$ is orthogonal for orbitals that span the retained space. The matrices $\gamma^{\alpha}$ and $\gamma^{\beta}$ over the orbitals of their spins must not be added if these orbitals differ.

The occupied block of $D^{(0)}$ is minus a sum of Gram matrices and the virtual one a sum of Gram matrices, singles included. This gives one one-sided bound for each block and no others. Without singles the blocks are the whole matrix. With singles they are not: the plane $\bigl(\begin{smallmatrix}1-s^2&s\\s&s^2\end{smallmatrix}\bigr)$ of one single amplitude $s$ has the determinant $-s^4$, so that one of its eigenvalues is negative and the other above one.

Let $m$ be frozen. $D_{mm}=0$, so $\gamma^{m}_{m}=1$. Take the plane of the unit vectors $\mathbf e_m$ and $\mathbf u=\mathbf v/v$ with $v_m=0$ and $v_P=D_{mP}$ otherwise. In it $\gamma-1$ is

<a id="mpg-eq-113"></a>
**Equation `MPG-EQ-113`**

$$
\begin{pmatrix}0&v\\v&-c\end{pmatrix},\qquad\mu^2+c\,\mu-v^2=0,\qquad\mu_{+}=\tfrac12\bigl(\sqrt{c^2+4v^2}-c\bigr)>0 .
$$

The largest eigenvalue of a symmetric matrix is at least that of its restriction to a plane, hence [`MPG-EQ-020`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-020). $\mu_{+}$ is a lower bound of the excess. For $c\ge c_0>0$ it is $v^2/c$ up to terms in $v^4$. If $c$ is small like $v$, it is of first order in $v$: for $x>0$ with $D_{mi}=D_{im}=x$, $D_{ii}=-x$ and all other off-diagonal elements of the row $m$ zero it is $\tfrac12(\sqrt5-1)x$. For example, if the active amplitudes and the frozen couplings in the numerator of the frozen–active multiplier all scale with one perturbation parameter and the cut stays separated, both elements can be quadratic in this parameter.
If $\mathbf v=0$, as in $\gamma_0$ and where symmetry requires it, $m$ itself is an eigenvector with the occupation one. An active occupied orbital with $D_{ii}<0$ has no such consequence: there the elements between the spaces compete with $D_{ii}$.

<a id="density-matrix-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_mp2_density_matrices.py`](../../../tools/symbolic/verify_mp2_density_matrices.py) (CTest `symbolic-mp2-density-matrices`): RHF, UHF and ROHF models of parts A to B2 with four and five orbitals, frozen orbitals, dropped modes, two open orbitals. The reference applies the operators to determinants. It shares with the formulas the first-order function, whose stationarity is `MPG-TR-001`, and for the relaxed matrices the conditions of the determinant, not the multipliers. Finite evidence for these models.

| ID | Transformation | Check |
| --- | --- | --- |
| `MPG-TR-009` | [`MPG-EQ-108`](#mpg-eq-108), [`MPG-EQ-109`](#mpg-eq-109) → [`MPG-EQ-011`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-011), [`MPG-EQ-012`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-012), [`MPG-EQ-013`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-013) | **Each** independent element of the unrelaxed matrices by an operator with one element, on determinants, those between the spaces included; for RHF, UHF, ROHF. Control: no amplitudes in $\Gamma$ |
| `MPG-TR-010` | [`MPG-EQ-110`](#mpg-eq-110) → [`MPG-EQ-013`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-013) | Relaxed pair against the derivative with orbitals whose rotation is solved for the operator; random $\hat V$ and $\hat W$, and $\hat W$ alone; for RHF operators that keep the shell closed with independent numbers for equal and unequal spins, and a tensor that operators without spin do not see. Controls: unrelaxed pair; relaxed order one with unrelaxed order two |
| `MPG-TR-011` | [`MPG-EQ-111`](#mpg-eq-111) | Same contraction with the real integrals of the model, average over the eight permutations zero, another contraction with a general operator; link to the weights of part C |
| `MPG-TR-012` | [`MPG-EQ-014`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-014) | Both pairs, stationary and at a residual; order one alone; arbitrary $D$ with other amplitudes |
| `MPG-TR-013` | [`MPG-EQ-112`](#mpg-eq-112) → [`MPG-EQ-015`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-015) | Each removed spin; whole trace; one and no beta electron. Control: the rule for a state |
| `MPG-TR-014` | [`MPG-EQ-016`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-016), [`MPG-EQ-018`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-018) | Every element |
| `MPG-TR-015` | [`MPG-EQ-017`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-017) | ROHF: every index turned against the formula with turned $D$ and $t$; energy with common integrals. Control: amplitudes at the places of the lowest closed orbitals |
| `MPG-TR-016` | [`MPG-EQ-113`](#mpg-eq-113) → [`MPG-EQ-019`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-019), [`MPG-EQ-020`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-020) | Characteristic polynomials from orbitals and from AO matrices; $\gamma S$ over all functions with its additional zeros; one-sided bounds; the plane; the bound itself by signs of exact numbers $p+q\mu_{+}$; three planes in which it is an equality, and its size. Control: $\gamma$ over AOs without $S$ |
