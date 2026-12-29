# Gradient of a correlated energy over basis functions

M10, part C, for RHF, UHF and ROHF. Proposed on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third; implemented on 2026-12-28 in [`scf_gradient`](../../../modules/scf_gradient/include/mahoqc/scf_gradient/correlated_gradient.hpp) and [`posthf`](../../../modules/posthf/include/mahoqc/posthf/pair_density.hpp) (results of the [first](../../verification/mp2-gradients.md#part-c-results) and [second step](../../verification/mp2-gradients.md#part-c-step-2), [comparison](../../verification/mp2-gradients.md#part-d-step-3) with another program). The owner [accepted](../../verification/mp2-gradients.md#part-d-acceptance) the computed gradients on 2026-12-29; the acceptance of this document is open. It carries [`RSP-EQ-009`](orbital-response.md#rsp-eq-009) to basis functions and derivative integrals.
See the [derivation](../../derivations/gradients/correlated-gradients.md), the [notation](../notation.md#m10-contraction-notation), the [design](../../design/mp2-gradients.md#contraction), the [verification plan](../../verification/mp2-gradients.md#part-c) and the [notes](../../notes/mp2/m10-mp2-gradients-notes.md#contraction-comparison). Energies are in hartree, gradients in hartree per bohr.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`RSP-EQ-020`](#rsp-eq-020) | Gradient from weights over AOs | [`RSP-EQ-020`](#rsp-eq-020) |
| [`RSP-EQ-021`](#rsp-eq-021) | Separable two-electron weight | [`RSP-EQ-021`](#rsp-eq-021) |
| [`RSP-EQ-022`](#rsp-eq-022) | Nonseparable two-electron weight | [`RSP-EQ-022`](#rsp-eq-022) |
| [`RSP-EQ-023`](#rsp-eq-023) | Closed-shell weights | [`RSP-EQ-023`](#rsp-eq-023) |
| [`RSP-EQ-024`](#rsp-eq-024) | Nonseparable weight for one pair of shells | [`RSP-EQ-024`](#rsp-eq-024) |
| [`RSP-EQ-025`](#rsp-eq-025) | Sum over canonical shell quartets | [`RSP-EQ-025`](#rsp-eq-025) |
| [`RSP-EQ-026`](#rsp-eq-026) | Reference and correlation part of each term | [`RSP-EQ-026`](#rsp-eq-026) |
| [`RSP-EQ-027`](#rsp-eq-027) | Sum rules | [`RSP-EQ-027`](#rsp-eq-027) |

## Setting

$P^{\sigma}$, $P$ and $F^{\sigma}$ are those of the [determinant](hartree-fock-gradients.md), RHF with $P^{\alpha}=P^{\beta}=\tfrac12P$. $D^{\sigma}$ is the relaxed correction over AOs, $D^{\sigma}_{\mu\nu}=(C^{\sigma}D^{\sigma}C^{\sigma T})_{\mu\nu}$, from [`RSP-EQ-004`](orbital-response.md#rsp-eq-004), [`RSP-EQ-006`](orbital-response.md#rsp-eq-006) or [`RSP-EQ-018`](rohf-response.md#rsp-eq-018), and $D=D^{\alpha}+D^{\beta}$; for RHF $D^{\alpha}=D^{\beta}=\tfrac12D$. The orbitals are canonical, for ROHF semicanonical ones of each spin.
$t_{ij}^{ab}{}^{\sigma\tau}$ are the doubles of the [spin blocks](../mp2/mp2-densities.md#mpg-eq-007), $i,j$ active. The singles of ROHF are contained in $D^{\sigma}$. $\Omega$ is [`RSP-EQ-007`](orbital-response.md#rsp-eq-007) and $\mathcal M$ that of [`RSP-EQ-008`](orbital-response.md#rsp-eq-008).
A superscript $(A\iota)$ is the derivative of an [integral](derivative-integrals.md) with respect to the nuclear coordinate $R_{A,\iota}$.

## Gradient

<a id="rsp-eq-020"></a>
**Equation `RSP-EQ-020`**

$$
\begin{aligned}
g_{A\iota}={}&g^{\mathrm{nuc}}_{A\iota}+\sum_{\mu\nu}(P+D)_{\mu\nu}h^{(A\iota)}_{\mu\nu}+\sum_{\mu\nu\lambda\kappa}\bigl(\Gamma^{\mathrm{sep}}+\Gamma^{\mathrm{ns}}\bigr)_{\mu\nu\lambda\kappa}(\mu\nu|\lambda\kappa)^{(A\iota)}\\
&-\sum_{\mu\nu}\Omega_{\mu\nu}S^{(A\iota)}_{\mu\nu}+\sum_{j\in\mathrm{ret}}\sum_{j'\in\mathrm{drop}}\frac{\bigl(\mathbf u_{j'}^{T}S^{(A\iota)}\mathbf u_j\bigr)\bigl(\mathbf u_{j'}^{T}\mathcal M\mathbf u_j\bigr)}{s_j-s_{j'}} .
\end{aligned}
$$

The weights $\Gamma$ are not unique, since only their part with the permutation symmetry of the integrals contributes. The symmetric ones are used:

<a id="rsp-eq-021"></a>
**Equation `RSP-EQ-021`**

$$
\begin{aligned}
\Gamma^{\mathrm{sep}}_{\mu\nu\lambda\kappa}={}&\tfrac12\bigl(P_{\mu\nu}P_{\lambda\kappa}+D_{\mu\nu}P_{\lambda\kappa}+P_{\mu\nu}D_{\lambda\kappa}\bigr)
-\tfrac14\sum_{\sigma}\bigl(P^{\sigma}_{\mu\lambda}P^{\sigma}_{\nu\kappa}+P^{\sigma}_{\mu\kappa}P^{\sigma}_{\nu\lambda}\\
&+D^{\sigma}_{\mu\lambda}P^{\sigma}_{\nu\kappa}+P^{\sigma}_{\mu\lambda}D^{\sigma}_{\nu\kappa}+D^{\sigma}_{\mu\kappa}P^{\sigma}_{\nu\lambda}+P^{\sigma}_{\mu\kappa}D^{\sigma}_{\nu\lambda}\bigr) .
\end{aligned}
$$

No product of two $D$ occurs. $D=0$ gives the weight of the [Hartree–Fock gradient](hartree-fock-gradients.md#grd-eq-002) in its symmetric form.

<a id="rsp-eq-022"></a>
**Equation `RSP-EQ-022`**

$$
\Gamma^{\mathrm{ns}}_{\mu\nu\lambda\kappa}=\tfrac14\sum_{\sigma\tau}\sum_{ijab}t_{ij}^{ab}{}^{\sigma\tau}\bigl(C^{\sigma}_{\mu i}C^{\sigma}_{\nu a}+C^{\sigma}_{\nu i}C^{\sigma}_{\mu a}\bigr)\bigl(C^{\tau}_{\lambda j}C^{\tau}_{\kappa b}+C^{\tau}_{\kappa j}C^{\tau}_{\lambda b}\bigr) .
$$

$\sigma\tau$ runs over all four combinations, $t_{ij}^{ab}{}^{\beta\alpha}=t_{ji}^{ba}{}^{\alpha\beta}$. The amplitudes of equal spins are antisymmetrized, so that no exchange term is written. There is no term with products of singles.

**Closed shell**, with the bare $t_{ij}^{ab}$ and $\tilde t_{ij}^{ab}=2t_{ij}^{ab}-t_{ij}^{ba}$:

<a id="rsp-eq-023"></a>
**Equation `RSP-EQ-023`**

$$
\begin{aligned}
\Gamma^{\mathrm{sep}}_{\mu\nu\lambda\kappa}={}&\tfrac12\bigl(P_{\mu\nu}P_{\lambda\kappa}+D_{\mu\nu}P_{\lambda\kappa}+P_{\mu\nu}D_{\lambda\kappa}\bigr)
-\tfrac18\bigl(P_{\mu\lambda}P_{\nu\kappa}+P_{\mu\kappa}P_{\nu\lambda}\\
&+D_{\mu\lambda}P_{\nu\kappa}+P_{\mu\lambda}D_{\nu\kappa}+D_{\mu\kappa}P_{\nu\lambda}+P_{\mu\kappa}D_{\nu\lambda}\bigr),\\
\Gamma^{\mathrm{ns}}_{\mu\nu\lambda\kappa}={}&\tfrac12\sum_{ijab}\tilde t_{ij}^{ab}\bigl(C_{\mu i}C_{\nu a}+C_{\nu i}C_{\mu a}\bigr)\bigl(C_{\lambda j}C_{\kappa b}+C_{\kappa j}C_{\lambda b}\bigr) .
\end{aligned}
$$

## Sums over shells

$\Gamma^{\mathrm{ns}}$ need not exist as a whole. For the functions $\mu\in\mathrm M$, $\nu\in\mathrm N$ of one pair of shells it follows from an array with one transformed pair:

<a id="rsp-eq-024"></a>
**Equation `RSP-EQ-024`**

$$
\begin{aligned}
B^{\tau}_{\mu\nu,jb}&=\tfrac12\sum_{\sigma}\Bigl[\sum_aC^{\sigma}_{\nu a}\sum_iC^{\sigma}_{\mu i}t_{ij}^{ab}{}^{\sigma\tau}+\sum_iC^{\sigma}_{\nu i}\sum_aC^{\sigma}_{\mu a}t_{ij}^{ab}{}^{\sigma\tau}\Bigr],\\
\Gamma^{\mathrm{ns}}_{\mu\nu\lambda\kappa}&=\tfrac12\sum_{\tau}\sum_{jb}B^{\tau}_{\mu\nu,jb}\bigl(C^{\tau}_{\lambda j}C^{\tau}_{\kappa b}+C^{\tau}_{\kappa j}C^{\tau}_{\lambda b}\bigr) .
\end{aligned}
$$

For a closed shell $\tilde t$ takes the place of $t$, there is one $B$ without sums over spins, and the factor of the second line is one.

Let shells be numbered and $\mathrm M\ge\mathrm N$, $\mathrm K\ge\mathrm L$ and $(\mathrm{KL})\le(\mathrm{MN})$ in the order $\tfrac12\mathrm M(\mathrm M+1)+\mathrm N$, numbers from zero. With weights that have the symmetry of the integrals

<a id="rsp-eq-025"></a>
**Equation `RSP-EQ-025`**

$$
\sum_{\mu\nu\lambda\kappa}\Gamma_{\mu\nu\lambda\kappa}(\mu\nu|\lambda\kappa)^{(A\iota)}=\sum_{(\mathrm{KL})\le(\mathrm{MN})}m_{\mathrm{MNKL}}\sum_{\mu\in\mathrm M}\sum_{\nu\in\mathrm N}\sum_{\lambda\in\mathrm K}\sum_{\kappa\in\mathrm L}\Gamma_{\mu\nu\lambda\kappa}(\mu\nu|\lambda\kappa)^{(A\iota)},\qquad
m_{\mathrm{MNKL}}=2^{[\mathrm M\ne\mathrm N]+[\mathrm K\ne\mathrm L]+[(\mathrm{MN})\ne(\mathrm{KL})]} .
$$

A bracket is one if its statement is true and zero otherwise. Blocks are taken whole, also those with equal shells. For weights without this symmetry the equation is wrong. Computed amplitudes fulfil $t_{ij}^{ab}{}^{\sigma\tau}=t_{ji}^{ba}{}^{\tau\sigma}$ up to rounding only, and what they miss is not cancelled by this sum: they are to be made symmetric ([design](../../design/mp2-gradients.md#exchanged-pairs)).

## Reference and correlation

Every term is split into the part that a determinant alone has and the rest:

<a id="rsp-eq-026"></a>
**Equation `RSP-EQ-026`**

$$
\begin{aligned}
\Omega&=\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}+\Omega_{\mathrm c},&\quad\Omega_{\mathrm c}&=\tfrac14\sum_{\sigma}C^{\sigma}\bigl(\mathcal X^{\sigma}_{\mathrm c}+\mathcal X^{\sigma T}_{\mathrm c}\bigr)C^{\sigma T},\\
\mathcal M&=2\sum_{\sigma}F^{\sigma}P^{\sigma}+\mathcal M_{\mathrm c},&\quad\mathcal M_{\mathrm c}&=\sum_{\sigma}\mathcal X^{\sigma}_{\mathrm c}C^{\sigma T}\ \text{(AO row)},\\
\Gamma^{\mathrm{sep}}&=\Gamma^{\mathrm{sep}}\big|_{D=0}+\Gamma^{\mathrm{sep}}_{\mathrm c} .
\end{aligned}
$$

The terms with $P$ alone, the first parts of $\Omega$ and $\mathcal M$ and $g^{\mathrm{nuc}}$ are the five terms of [`GRD-EQ-005`](hartree-fock-gradients.md#grd-eq-005), at every residual. If $D$ and all amplitudes vanish, all correlation parts are zero and the gradient is **that of M5**. $\mathcal M_{\mathrm c}$ has contributions of virtual columns, which the reference part does not have.

## What the gradient belongs to

$g$ is the derivative of $E_{\mathrm{HF}}+E^{(2)}$ along a differentiable branch of stationary determinants with a regular response matrix that is solved exactly, with retained and frozen sets that stay the same and are separated by gaps ([assumptions](../../derivations/gradients/orbital-response.md#assumptions)). At a determinant with $r_{\mathrm F}\ne0$ it is evaluated as written and has an error of first order in $r_{\mathrm F}$ and $s_z$. The energy that goes with it is $E_{\mathrm{rc}}$ of [`RSP-EQ-011`](orbital-response.md#rsp-eq-011) or [`RSP-EQ-019`](rohf-response.md#rsp-eq-019), whose error is of the orders $r_{\mathrm F}^2$ and $r_{\mathrm F}s_z$; that of $E_{\mathrm{raw}}$ is in general of first order in $r_{\mathrm F}$.
$g$ is **not** the exact derivative of $E_{\mathrm{rc}}$ along a family of unfinished determinants. The difference is known, [`RSP-EQ-124`](../../derivations/gradients/correlated-gradients.md#rsp-eq-124), and consists of terms that are linear in the conditions of the determinant or in $\mathbf y-\mathbf A\mathbf z$. It contains the change of the orbitals along the family, which is not computed; no correction is added to $g$.

<a id="sum-rules"></a>
## Sum rules

Let $g^{(k)}$ be any term of [`RSP-EQ-020`](#rsp-eq-020), also a reference or a correlation part alone.

<a id="rsp-eq-027"></a>
**Equation `RSP-EQ-027`**

$$
\sum_A\mathbf g^{(k)}_A=\mathbf 0\ \text{for each }k,\qquad\sum_A(\mathbf R_A-\mathbf o)\times\mathbf g_A=\mathbf 0\ \text{for the total.}
$$

The first holds for any $D$, $\Omega$, $\mathcal M$ and any weights, right or wrong: it tests the derivative integrals, **not** the densities and not to which nucleus a block is given, since a block at the wrong nucleus leaves the sum unchanged. The second needs a setting that is invariant under rotations as in [`GRD-EQ-006`](hartree-fock-gradients.md#grd-eq-006), that is no dropped mode, or solid harmonics; and in this setting a stationary determinant and a solved response equation.
In the same setting the torque at a residual of the determinant or of the response equation has the value [`RSP-EQ-125`](../../derivations/gradients/correlated-gradients.md#rsp-eq-125), of first order in $r_{\mathrm F}$ and $s_z$. With Cartesian shells and dropped modes neither statement is guaranteed.
The covariance [`GRD-EQ-007`](hartree-fock-gradients.md#grd-eq-007) holds if the group takes the chosen branch, with its spin densities and frozen spaces, over into itself, the retained space is transformed along with the molecule also to first order in displacements, and the multipliers are the invariant solution. For a regular response matrix this solution is the only one. The condition on the retained space is met without dropped modes and with solid harmonics.
