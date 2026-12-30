# Density matrices of the second-order energy

M10, part D. Proposed on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; [implemented](../../verification/mp2-gradients.md#part-d-results) on 2026-12-29, accepted by the owner on 2026-12-30. The matrices are derivatives of the energy, by [owner decision](../../notes/mp2/m10-mp2-gradients-notes.md#scope): order one unrelaxed and relaxed, order two on request.
See the [derivation](../../derivations/mp2/mp2-density-matrices.md), the [notation](../notation.md#m10-density-matrix-notation), the [design](../../design/mp2-gradients.md#density-matrices), the [verification plan](../../verification/mp2-gradients.md#part-d) and the [notes](../../notes/mp2/m10-mp2-gradients-notes.md#density-matrix-comparison). Energies are in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MPG-EQ-011`](#mpg-eq-011) | Order one | [`MPG-EQ-011`](#mpg-eq-011) |
| [`MPG-EQ-012`](#mpg-eq-012) | Order two | [`MPG-EQ-012`](#mpg-eq-012) |
| [`MPG-EQ-013`](#mpg-eq-013) | Definition as derivatives | [`MPG-EQ-013`](#mpg-eq-013) |
| [`MPG-EQ-014`](#mpg-eq-014) | Energies from the matrices | [`MPG-EQ-014`](#mpg-eq-014) |
| [`MPG-EQ-015`](#mpg-eq-015) | Partial traces | [`MPG-EQ-015`](#mpg-eq-015) |
| [`MPG-EQ-016`](#mpg-eq-016) | Spin blocks | [`MPG-EQ-016`](#mpg-eq-016) |
| [`MPG-EQ-017`](#mpg-eq-017) | Change to the common orbitals | [`MPG-EQ-017`](#mpg-eq-017) |
| [`MPG-EQ-018`](#mpg-eq-018) | From the unrelaxed to the relaxed matrix | [`MPG-EQ-018`](#mpg-eq-018) |
| [`MPG-EQ-019`](#mpg-eq-019) | Natural occupations | [`MPG-EQ-019`](#mpg-eq-019) |
| [`MPG-EQ-020`](#mpg-eq-020) | Occupation above one with a frozen core | [`MPG-EQ-020`](#mpg-eq-020) |

## Setting

$P,Q,R,S$ run over **all retained** spin orbitals of the determinant, frozen ones included, and $N$ counts **all** electrons. Nothing is folded into a core energy. $n_P$ is the occupation, $D$ a symmetric correction without elements between different spins: either $D^{(0)}$ of [`MPG-EQ-002`](mp2-densities.md#mpg-eq-002) or the relaxed one of [`RSP-EQ-004`](../gradients/orbital-response.md#rsp-eq-004), [`RSP-EQ-018`](../gradients/rohf-response.md#rsp-eq-018).
$t_{PQ}^{RS}$ is $t_{IJ}^{AB}$ for $P,Q$ active occupied and $R,S$ virtual, and zero otherwise. The orbitals of the two spins may differ. Conventions of indices and factors are [`NOT-EQ-009`](../notation.md#not-eq-009) and [`NOT-EQ-010`](../notation.md#not-eq-010): creation indices above, no factor $\tfrac12$.

## Definition

<a id="mpg-eq-011"></a>
**Equation `MPG-EQ-011`**

$$
\gamma^{P}_{Q}[D]=n_P\delta_{PQ}+D_{PQ} .
$$

<a id="mpg-eq-012"></a>
**Equation `MPG-EQ-012`**

$$
\begin{aligned}
\Gamma^{PQ}_{RS}[D,t]={}&n_Pn_Q(\delta_{PR}\delta_{QS}-\delta_{PS}\delta_{QR})+D_{PR}\,n_Q\delta_{QS}+n_P\delta_{PR}\,D_{QS}\\
&-D_{PS}\,n_Q\delta_{QR}-n_P\delta_{PS}\,D_{QR}+t_{PQ}^{RS}+t_{RS}^{PQ} .
\end{aligned}
$$

$\Gamma$ is antisymmetric in $P,Q$ and in $R,S$, symmetric under the exchange of both pairs and without elements between different numbers of alpha indices above and below. No product of two $D$ and no separate product of two singles is added to the terms shown. $D$ itself already holds products of two amplitudes, for ROHF those of two singles among them, [`MPG-EQ-002`](mp2-densities.md#mpg-eq-002). Two pairs are used:

| Name | Matrices | $D$ |
| --- | --- | --- |
| Unrelaxed | $\gamma_0=\gamma[D^{(0)}]$, $\Gamma_0=\Gamma[D^{(0)},t]$ | $D^{(0)}$; orbitals and frozen set are kept |
| Relaxed | $\gamma=\gamma[D]$, $\Gamma=\Gamma[D,t]$ | With the multipliers; the orbitals follow the perturbation |

They are fixed by the following property. Add $\eta(\hat V+\hat W)$ to the Hamiltonian, $\hat V=\sum V_{PQ}a_P^{\dagger}a_Q$ with a real symmetric $V$, and $\hat W=\tfrac14\sum W_{PQRS}a_P^{\dagger}a_Q^{\dagger}a_Sa_R$ with **any** real $W$ that is antisymmetric in $P,Q$ and in $R,S$ and symmetric under the exchange of both pairs, both conserving the number of electrons of **each** spin. Then

<a id="mpg-eq-013"></a>
**Equation `MPG-EQ-013`**

$$
\left.\frac{\mathrm{d}}{\mathrm{d}\eta}\bigl(E_{\mathrm{HF}}+E^{(2)}\bigr)\right|_{\eta=0}=\sum_{PQ}V_{PQ}\gamma^{P}_{Q}+\tfrac14\sum_{PQRS}W_{PQRS}\Gamma^{PQ}_{RS} .
$$

- *Unrelaxed pair:* the derivative at fixed orbitals, a fixed frozen set and, for RHF and UHF, a functional without singles ([MPG-AS-001](../../derivations/mp2/mp2-densities.md#mpg-as-001)). It holds at every determinant for which the amplitudes solve their equations. For RHF and UHF the derivative is zero for operators that connect occupied with virtual orbitals at order one, or that change the number of occupied indices by one at order two, so the corresponding elements vanish.
- *Relaxed pair:* the **total** derivative along the branch, under the [assumptions of the response](../../derivations/gradients/orbital-response.md#assumptions), for ROHF [its own](../../derivations/gradients/rohf-response.md#assumptions): a stationary determinant, a regular response matrix, retained and frozen sets that stay the same. For RHF the operators are those that do not change when alpha and beta are interchanged at **all** indices at once, since then the determinant stays closed; the numbers for equal and for unequal spins may be chosen apart. If the response matrix is singular, the relaxed matrices are in general [not unique](../gradients/orbital-response.md#singular-response).

*Uniqueness.* General operators fix every element. For RHF the matrices do not change under the interchange of the spins either, and the operators named fix them. Operators without spin would not: a tensor $a$ with the symmetries of $\Gamma$, added to $\alpha\alpha$ and $\beta\beta$ and subtracted from $\alpha\beta$ and $\beta\alpha$, is seen by none of them.

The operator $\hat W$ also has to be more general than a repulsion operator with real orbitals. Integrals $\langle PQ\Vert RS\rangle$ over real orbitals have a further symmetry, and their contraction fixes only a part of $\Gamma$ ([derivation](../../derivations/mp2/mp2-density-matrices.md#mpg-eq-111)). A matrix taken from another definition may therefore give the same energies and forces and still have other elements.

## Energies

For **every** symmetric $D$ and antisymmetric $t$, with the integrals and the physical Fock matrix of the same determinant,

<a id="mpg-eq-014"></a>
**Equation `MPG-EQ-014`**

$$
\begin{aligned}
E[\gamma,\Gamma]&=E_{\mathrm{nuc}}+\sum_{PQ}h_{PQ}\gamma^{P}_{Q}+\tfrac14\sum_{PQRS}\langle PQ\Vert RS\rangle\Gamma^{PQ}_{RS}\\
&=E_{\mathrm{HF}}+\tfrac12\sum_{IJAB}t_{IJ}^{AB}\langle IJ\Vert AB\rangle+\sum_{PQ}D_{PQ}f_{PQ} .
\end{aligned}
$$

If $f$ is diagonal inside the occupied and inside the virtual space of each spin and the amplitudes solve their equations, the unrelaxed pair gives $E_{\mathrm{raw}}=E_{\mathrm{HF}}+E^{(2)}$ and the relaxed pair gives $E_{\mathrm{rc}}$ of [`RSP-EQ-011`](../gradients/orbital-response.md#rsp-eq-011) or [`RSP-EQ-019`](../gradients/rohf-response.md#rsp-eq-019) with the **same** multipliers, whether or not these solve their equation.
At a stationary determinant both are equal. At a finite residual they differ by $2\sum z f$ or $2\sum z g$ over the conditions, which is zero in special cases only, and a correct relaxed pair in general does not give $E_{\mathrm{raw}}$. With levels $\epsilon$ that differ from $f$ by $\delta$ inside the spaces, $\sum D^{(0)}_{PQ}\delta_{PQ}$ and $\sum D_{PQ}\delta_{PQ}$ are added. The second line needs no matrix of order two; its first sum is $2E_{\mathrm D}$.

## Partial traces

Let $s_{PQ}=1-n_P-n_Q$: minus one for two occupied, plus one for two virtual orbitals, zero for a mixed pair. $\sum_{P\in\tau}D_{PP}=0$ for each spin, [`MPG-EQ-004`](mp2-densities.md#mpg-eq-004). For $P,Q$ of spin $\sigma$ and a removed index $R$ of spin $\tau$

<a id="mpg-eq-015"></a>
**Equation `MPG-EQ-015`**

$$
\sum_{R\in\tau}\Gamma^{PR}_{QR}=(N_{\tau}-\delta_{\sigma\tau})\gamma^{P}_{Q}+\delta_{\sigma\tau}\,s_{PQ}D_{PQ},\qquad
\sum_{PR}\Gamma^{PR}_{PR}=N(N-1)+2\sum_AD_{AA} .
$$

The matrices are **not** those of a state: the last term of the first equation is absent in [`RDM-EQ-007`](../rdm/rdm.md#rdm-eq-007). It appears only if an index of the same spin is removed, and it is a property of the definition and no numerical error. $\gamma$ can be found from $\Gamma$ with an index of the other spin, if that spin has electrons.

## Blocks and orbitals

Spatial indices $p,r$ of spin $\sigma$, $q,s$ of spin $\tau$:

<a id="mpg-eq-016"></a>
**Equation `MPG-EQ-016`**

$$
\begin{aligned}
\Gamma^{p\sigma,q\tau}_{r\sigma,s\tau}={}&n^{\sigma}_pn^{\tau}_q\delta_{pr}\delta_{qs}+D^{\sigma}_{pr}n^{\tau}_q\delta_{qs}+n^{\sigma}_p\delta_{pr}D^{\tau}_{qs}+t_{pq}^{rs}{}^{\sigma\tau}+t_{rs}^{pq}{}^{\sigma\tau}\\
&-\delta_{\sigma\tau}\bigl(n^{\sigma}_pn^{\sigma}_q\delta_{ps}\delta_{qr}+D^{\sigma}_{ps}n^{\sigma}_q\delta_{qr}+n^{\sigma}_p\delta_{ps}D^{\sigma}_{qr}\bigr) .
\end{aligned}
$$

The amplitudes are those of the [spin blocks](mp2-densities.md#mpg-eq-007). For a closed shell $D^{\alpha}=D^{\beta}=\tfrac12D$ with the spin-summed $D$, $t^{\alpha\beta}$ is the bare amplitude and $t_{ij}^{ab}{}^{\alpha\alpha}=t_{ij}^{ab}-t_{ij}^{ba}$.

A block with more indices of a spin than electrons of this spin **need not vanish**, unlike [`RDM-EQ-002`](../rdm/rdm.md#rdm-eq-002). With one beta electron in $i$ the element $\Gamma^{i\beta,a\beta}_{i\beta,a\beta}$ is $D^{\beta}_{aa}$. In $\Gamma_0$ it is not negative, and positive for at least one $a$ if the beta electron takes part in an amplitude that is not zero. Without beta electrons all elements with a beta index are zero.

For ROHF $D^{\sigma}$ and $t$ belong to the semicanonical orbitals $C^{\sigma}=CU^{\sigma}$. In the common orbitals $C$, the same set for both spins,

<a id="mpg-eq-017"></a>
**Equation `MPG-EQ-017`**

$$
\check D^{\sigma}=U^{\sigma}D^{\sigma}U^{\sigma T},\qquad
\check t_{pq}^{rs}{}^{\sigma\tau}=\sum_{ijab}U^{\sigma}_{pi}U^{\tau}_{qj}U^{\sigma}_{ra}U^{\tau}_{sb}\,t_{ij}^{ab}{}^{\sigma\tau},
$$

and [`MPG-EQ-011`](#mpg-eq-011), [`MPG-EQ-012`](#mpg-eq-012) and [`MPG-EQ-016`](#mpg-eq-016) hold with $\check D$ and $\check t$, since $U^{\sigma}$ does not mix occupied with virtual orbitals of its spin. $\check t$ has elements for **all** occupied $p,q$: a frozen orbital is in general a mixture of common ones, and the frozen part is then no block of these matrices.

The relaxed matrix of order two follows from the unrelaxed one without amplitudes. With $\Delta=D-D^{(0)}$

<a id="mpg-eq-018"></a>
**Equation `MPG-EQ-018`**

$$
\Gamma^{PQ}_{RS}=(\Gamma_0)^{PQ}_{RS}+\Delta_{PR}n_Q\delta_{QS}+n_P\delta_{PR}\Delta_{QS}-\Delta_{PS}n_Q\delta_{QR}-n_P\delta_{PS}\Delta_{QR} .
$$

<a id="natural-occupations"></a>
## Natural occupations

Let $\gamma^{\sigma}_{\mathrm{AO}}=C^{\sigma}\gamma^{\sigma}C^{\sigma T}$ and $X$ an orthonormal frame of the retained space, $X^{T}SX=1$. The occupations of spin $\sigma$ are the eigenvalues of $\gamma^{\sigma}$ over orbitals. For the sum over the spins the matrices must first be brought to **one** set of functions:

<a id="mpg-eq-019"></a>
**Equation `MPG-EQ-019`**

$$
\gamma^{\sigma}\mathbf w=\nu^{\sigma}\mathbf w,\qquad
X^{T}S\bigl(\gamma^{\alpha}_{\mathrm{AO}}+\gamma^{\beta}_{\mathrm{AO}}\bigr)SX\,\mathbf v=\nu\,\mathbf v,\qquad\sum_k\nu^{\sigma}_k=N_{\sigma},\quad\sum_k\nu_k=N .
$$

They do not depend on the orbitals or on $X$. The matrix $\gamma_{\mathrm{AO}}S$ over all functions has one additional zero for each dropped mode.

*Ranges.* No bound of [`RDM-EQ-016`](../rdm/rdm.md#rdm-eq-016) is claimed. The occupied block of $\gamma_0$ has eigenvalues of at most one and the virtual block none below zero, for all three references. For RHF and UHF $\gamma_0$ consists of these blocks, so that the bounds hold for its occupations; the other two bounds are not guaranteed. The relaxed matrix can have elements between the spaces, and so can $\gamma_0$ of ROHF; then no bound is guaranteed for the whole spectrum.
A frozen orbital has the occupation one in $\gamma_0$, since its row of $D^{(0)}$ is zero. In the relaxed matrix, over the semicanonical orbitals for ROHF, its row can have elements beside the diagonal, and then an occupation lies **above** one:

Let $m$ be frozen, $v_m=0$, $v_P=D_{mP}$ for $P\ne m$, $v^2=\sum_Pv_P^2>0$ and $c=1-\sum_{PQ}v_P\gamma^{P}_{Q}v_Q/v^2$. Since $\gamma^{m}_{m}=1$, the largest eigenvalue for the spin of $m$ is

<a id="mpg-eq-020"></a>
**Equation `MPG-EQ-020`**

$$
\nu_{\max}\ \ge\ 1+\tfrac12\bigl(\sqrt{c^2+4v^2}-c\bigr)\ >\ 1 .
$$

For a closed shell the sum over the spins has an occupation of at least twice this value. It is no sign of an error. The bound is no expansion of $\nu_{\max}$. If $c$ stays away from zero on the positive side, the excess in this bound approaches $v^2/c$ as $v$ tends to zero. In general it has no such order: for $x>0$ with $D_{mi}=D_{im}=x$, $D_{ii}=-x$ and all other off-diagonal elements of the row $m$ zero it is $\tfrac12(\sqrt5-1)x$. The sum rules of [`MPG-EQ-019`](#mpg-eq-019) are identities and can be tested, the ranges cannot.

## Not here

Orders three and four, transition matrices, expectation values with the first-order wave function, the [conditions](../rdm/rdm.md#rdm-eq-022) on matrices of a state, which these matrices need not fulfil, and properties other than forces.
