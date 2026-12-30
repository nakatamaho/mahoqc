# Unrelaxed densities of the second-order energy

M10, part A. Proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; [implemented](../../verification/mp2-gradients.md#part-a-results) on 2026-12-27, accepted by the owner on 2026-12-30. The energy is that of [`mp2.md`](mp2.md): RHF and UHF by
[`MP2-EQ-003`](mp2.md#mp2-eq-003), ROHF by [`MP2-EQ-011`](mp2.md#mp2-eq-011). See the [derivation](../../derivations/mp2/mp2-densities.md), the
[notation](../notation.md#m10-gradient-notation), the [design](../../design/mp2-gradients.md), the [verification plan](../../verification/mp2-gradients.md) and the
[notes](../../notes/mp2/m10-mp2-gradients-notes.md#gradient-sources). Energies are in hartree.

This document defines what a derivative of the second-order energy needs from the **amplitudes**: a density $D^{(0)}$ and a matrix $\Theta$. The response of the orbitals is a separate subject.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MPG-EQ-001`](#mpg-eq-001) | Second-order functional with a density | [`MPG-EQ-001`](#mpg-eq-001) |
| [`MPG-EQ-002`](#mpg-eq-002) | Unrelaxed density correction | [`MPG-EQ-002`](#mpg-eq-002) |
| [`MPG-EQ-003`](#mpg-eq-003) | Amplitudes contracted with integrals, one free index | [`MPG-EQ-003`](#mpg-eq-003) |
| [`MPG-EQ-004`](#mpg-eq-004) | Traces and energies | [`MPG-EQ-004`](#mpg-eq-004) |
| [`MPG-EQ-005`](#mpg-eq-005) | Relation from rotations inside the spaces | [`MPG-EQ-005`](#mpg-eq-005) |
| [`MPG-EQ-006`](#mpg-eq-006) | Change of the orbitals | [`MPG-EQ-006`](#mpg-eq-006) |
| [`MPG-EQ-007`](#mpg-eq-007) | Density in spin blocks | [`MPG-EQ-007`](#mpg-eq-007) |
| [`MPG-EQ-008`](#mpg-eq-008) | $\Theta$ in spin blocks with an AO row | [`MPG-EQ-008`](#mpg-eq-008) |
| [`MPG-EQ-009`](#mpg-eq-009) | Closed shell | [`MPG-EQ-009`](#mpg-eq-009) |
| [`MPG-EQ-010`](#mpg-eq-010) | One-electron operator at fixed orbitals | [`MPG-EQ-010`](#mpg-eq-010) |

## Setting

Real orbitals. $I,J,K$ are **active** occupied, $M$ frozen, $A,B,C$ virtual and $P,Q,R$ general spin orbitals. $f$ is the physical Fock matrix, built with all occupied orbitals. For ROHF the amplitudes $t_I^A$, $t_{IJ}^{AB}$ solve **both** equations of
[`MP2-EQ-010`](mp2.md#mp2-eq-010); for RHF and UHF only the doubles solve theirs and $t_I^A=0$, also at a finite residual. They have the symmetry given there; sums over pairs run over ordered pairs. The frozen space of each spin satisfies $f_{MI}=0$
([MP2-AS-004](../../derivations/mp2/mp2.md#rohf)).

For a stationary RHF or UHF determinant $f_{IA}=0$ and the singles equation has the solution zero. For a determinant that is not fully converged it would have another one; the functional and its variations contain doubles only, so that RHF and UHF **have no singles by definition** ([MPG-AS-001](../../derivations/mp2/mp2-densities.md#mpg-as-001)). For ROHF the singles are part of the energy.

## Density and generalized vectors

<a id="mpg-eq-001"></a>
**Equation `MPG-EQ-001`**

$$
\mathcal J[t]=\tfrac12\sum_{IJAB}t_{IJ}^{AB}\langle IJ\Vert AB\rangle+\sum_{PQ}D^{(0)}_{PQ}f_{PQ} .
$$

With $D^{(0)}$ from [`MPG-EQ-002`](#mpg-eq-002) for the same $t$, this is the functional [`MP2-EQ-116`](../../derivations/mp2/mp2.md#mp2-eq-116). Its value at the solution is $E^{(2)}$, and there it does not change in first order with $t$, for RHF and UHF with the doubles.

<a id="mpg-eq-002"></a>
**Equation `MPG-EQ-002`**

$$
\begin{aligned}
D^{(0)}_{IJ}&=-\tfrac12\sum_{KAB}t_{IK}^{AB}t_{JK}^{AB}-\sum_At_I^At_J^A,\\
D^{(0)}_{AB}&=\tfrac12\sum_{IJC}t_{IJ}^{AC}t_{IJ}^{BC}+\sum_It_I^At_I^B,\\
D^{(0)}_{IA}&=D^{(0)}_{AI}=t_I^A .
\end{aligned}
$$

Every element with a frozen index is zero. $D^{(0)}$ is symmetric and has no element between different spins. It is a **correction**: the density matrix is $n_P\delta_{PQ}+D^{(0)}_{PQ}$ with the occupation $n_P$. Without singles it is block diagonal. The occupied block of $D^{(0)}$ is then
negative semidefinite and the virtual one positive semidefinite; the blocks have these signs with singles too, but the whole matrix is then not block diagonal.

<a id="mpg-eq-003"></a>
**Equation `MPG-EQ-003`**

$$
\Theta_{RI}=\sum_{JAB}t_{IJ}^{AB}\langle RJ\Vert AB\rangle,\qquad
\Theta_{RA}=\sum_{IJB}t_{IJ}^{AB}\langle IJ\Vert RB\rangle,\qquad
\Theta_{RM}=0 .
$$

$R$ is **any** orbital, frozen ones included: the row $\Theta_{MI}$ need not vanish, the column $\Theta_{RM}$ does. $\Theta$ is not symmetric. The singles do not enter it. $R$ may be replaced by an AO of the same spin, $\Theta_{RP}=\sum_{\mu}C_{\mu R}\Theta_{\mu P}$. The AO row is kept, because a term of a truncated orbital space needs the part of $\Theta$ outside this space.

## Relations

Let $E_{\mathrm S}$ and $E_{\mathrm D}$ be the singles and doubles parts of $E^{(2)}$.

<a id="mpg-eq-004"></a>
**Equation `MPG-EQ-004`**

$$
\sum_{P\in\sigma}D^{(0)}_{PP}=0,\qquad
\sum_I\Theta_{II}=\sum_A\Theta_{AA}=4E_{\mathrm D},\qquad
\sum_{PQ}D^{(0)}_{PQ}f_{PQ}=E_{\mathrm S}-E_{\mathrm D} .
$$

The first holds for each spin $\sigma$. For $P,Q$ both active occupied or both virtual, and with a sum over **all** orbitals $R$,

<a id="mpg-eq-005"></a>
**Equation `MPG-EQ-005`**

$$
\Theta_{PQ}-\Theta_{QP}+2\sum_R\bigl(f_{PR}D^{(0)}_{RQ}-D^{(0)}_{PR}f_{RQ}\bigr)=0 .
$$

It connects the two quantities. Amplitudes that solve their equations satisfy it. It can show inconsistent amplitudes or a missing occupied–virtual block, but does **not** certify a solution: it also holds, for example, without any singles, without any doubles, and for $t=0$. It is no relation between a frozen and an active orbital. In canonical orbitals of RHF or UHF it reads $\Theta_{IJ}-\Theta_{JI}=2(\epsilon_J-\epsilon_I)D^{(0)}_{IJ}$, and likewise for $A,B$. No difference of levels inside a space is ever a divisor.

For orbitals $C'=CR$ with $R$ orthogonal, not mixing the spins, and mixing neither active with other orbitals nor occupied with virtual ones,

<a id="mpg-eq-006"></a>
**Equation `MPG-EQ-006`**

$$
D^{(0)}{}'=R^{T}D^{(0)}R,\qquad \Theta'_{\mu P}=\sum_Q\Theta_{\mu Q}R_{QP} .
$$

As matrices in a fixed set of functions neither changes. In particular $C D^{(0)}C^{T}$ and the two parts $\sum_I\Theta_{\mu I}C_{\nu I}$ and $\sum_A\Theta_{\mu A}C_{\nu A}$ do not depend on the choice of orbitals inside a degenerate level. If the spin densities are invariant under a point group,
$D^{(0)}$ and $\Theta$ are totally symmetric. A frozen core must contain whole levels, as for the [energy](mp2.md).

## Spin blocks

Spatial orbitals of each spin with $f$ diagonal inside the occupied and inside the virtual space: canonical orbitals of UHF, [semicanonical ones](../cc/cc.md#cc-eq-027) of ROHF. In $t_{ij}^{ab}{}^{\sigma\tau}$ the indices $i,a$ have spin $\sigma$ and $j,b$ spin $\tau$, all pairs $i,j$ and $a,b$ are allowed, and

- $t_{ij}^{ab}{}^{\sigma\sigma}=(G^{\sigma\sigma}_{iajb}-G^{\sigma\sigma}_{ibja})/\Delta^{\sigma\sigma}_{ijab}$, and $t_{ij}^{ab}{}^{\sigma\tau}=G^{\sigma\tau}_{iajb}/\Delta^{\sigma\tau}_{ijab}$ for $\sigma\ne\tau$, with [`MP2-EQ-002`](mp2.md#mp2-eq-002);
- $w_{\sigma\sigma}=\tfrac12$ and $w_{\sigma\tau}=1$ for $\sigma\ne\tau$.

<a id="mpg-eq-007"></a>
**Equation `MPG-EQ-007`**

$$
\begin{aligned}
D^{(0)\sigma}_{ij}&=-\sum_{\tau}w_{\sigma\tau}\sum_{kab}t_{ik}^{ab}{}^{\sigma\tau}t_{jk}^{ab}{}^{\sigma\tau}-\sum_at_i^{a\sigma}t_j^{a\sigma},\\
D^{(0)\sigma}_{ab}&=\sum_{\tau}w_{\sigma\tau}\sum_{ijc}t_{ij}^{ac}{}^{\sigma\tau}t_{ij}^{bc}{}^{\sigma\tau}+\sum_it_i^{a\sigma}t_i^{b\sigma},\qquad
D^{(0)\sigma}_{ia}=D^{(0)\sigma}_{ai}=t_i^{a\sigma} .
\end{aligned}
$$

<a id="mpg-eq-008"></a>
**Equation `MPG-EQ-008`**

$$
\Theta^{\sigma}_{\mu i}=2\sum_{\tau}\sum_{jab}t_{ij}^{ab}{}^{\sigma\tau}(\mu a|jb),\qquad
\Theta^{\sigma}_{\mu a}=2\sum_{\tau}\sum_{ijb}t_{ij}^{ab}{}^{\sigma\tau}(i\mu|jb) .
$$

In both sums the first charge distribution has spin $\sigma$ and $jb$ spin $\tau$. The exchange term needs no separate integral: it is contained in the antisymmetric amplitudes. $D^{(0)\alpha}$ and $D^{(0)\beta}$ belong to different orbitals and may be added only after transformation to AOs.

## Closed shell

RHF, one set of orbitals. With $t_{ij}^{ab}=(ia|jb)/\Delta_{ijab}$ and $\tilde t_{ij}^{ab}=2t_{ij}^{ab}-t_{ij}^{ba}$ the sums over both spins are

<a id="mpg-eq-009"></a>
**Equation `MPG-EQ-009`**

$$
\begin{aligned}
D^{(0)}_{ij}&=-2\sum_{kab}\tilde t_{ik}^{ab}t_{jk}^{ab},&\qquad D^{(0)}_{ab}&=2\sum_{ijc}\tilde t_{ij}^{ac}t_{ij}^{bc},\\
\Theta_{\mu i}&=4\sum_{jab}\tilde t_{ij}^{ab}(\mu a|jb),&\qquad \Theta_{\mu a}&=4\sum_{ijb}\tilde t_{ij}^{ab}(i\mu|jb) .
\end{aligned}
$$

A closed shell given as ROHF uses the spin blocks with its singles, not this form.

## Meaning

Add $\eta\hat V$ with a spin-conserving one-electron operator to $\hat H$ and keep the orbitals and the frozen set as they are. Then

<a id="mpg-eq-010"></a>
**Equation `MPG-EQ-010`**

$$
\left.\frac{\partial}{\partial\eta}\bigl(E_{\mathrm{HF}}+E^{(2)}\bigr)\right|_{\mathrm{orbitals}}=\sum_{PQ}\bigl(n_P\delta_{PQ}+D^{(0)}_{PQ}\bigr)V_{PQ} .
$$

Here $E^{(2)}$ is the value of [`MPG-EQ-001`](#mpg-eq-001) made stationary in the active amplitudes, with the frozen set kept and not chosen again; for RHF and UHF, whose functional contains no singles, $V_{IA}$ does not contribute. $D^{(0)}$ is therefore called **unrelaxed**. The derivative along a path on which the orbitals follow the operator is another quantity
and needs the response of the orbitals. Neither is an expectation value with a wave function, and the bounds and contraction rules of [density matrices of a state](../rdm/rdm.md) are not claimed for them. The matrices of order one and two are defined in [part D](mp2-density-matrices.md).
