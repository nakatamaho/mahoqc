# Hartree–Fock with neglect of diatomic differential overlap

M14, part A, proposed on 2027-01-01 by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. Hamiltonian, Fock matrices and energies common to MNDO, AM1, PM3 and PM6 for elements with s and p functions. Sources: [Pople, Santry and Segal (1965)](../../references/bibliography.md#pople-santry-segal-1965), [Dewar and Thiel (1977a)](../../references/bibliography.md#dewar-thiel-1977a). See the [derivation](../../derivations/nddo/nddo.md). Repulsion between cores and differences of the methods: [`mndo-am1-pm3.md`](mndo-am1-pm3.md), [`pm6.md`](pm6.md).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`NDO-EQ-001`](#ndo-eq-001) | Neglected integrals | [`NDO-EQ-001`](#ndo-eq-001) |
| [`NDO-EQ-002`](#ndo-eq-002) | Eigenvalue problem | [`NDO-EQ-002`](#ndo-eq-002) |
| [`NDO-EQ-003`](#ndo-eq-003) | Core Hamiltonian on one atom | [`NDO-EQ-003`](#ndo-eq-003) |
| [`NDO-EQ-004`](#ndo-eq-004) | Resonance integral | [`NDO-EQ-004`](#ndo-eq-004) |
| [`NDO-EQ-005`](#ndo-eq-005) | Fock matrix on one atom | [`NDO-EQ-005`](#ndo-eq-005) |
| [`NDO-EQ-006`](#ndo-eq-006) | Fock matrix between two atoms | [`NDO-EQ-006`](#ndo-eq-006) |
| [`NDO-EQ-007`](#ndo-eq-007) | Electronic energy | [`NDO-EQ-007`](#ndo-eq-007) |
| [`NDO-EQ-008`](#ndo-eq-008) | One-center integrals | [`NDO-EQ-008`](#ndo-eq-008) |
| [`NDO-EQ-009`](#ndo-eq-009) | Number of valence electrons | [`NDO-EQ-009`](#ndo-eq-009) |
| [`NDO-EQ-010`](#ndo-eq-010) | Electronic energy of a free atom | [`NDO-EQ-010`](#ndo-eq-010) |
| [`NDO-EQ-011`](#ndo-eq-011) | Total energy | [`NDO-EQ-011`](#ndo-eq-011) |
| [`NDO-EQ-012`](#ndo-eq-012) | Heat of formation | [`NDO-EQ-012`](#ndo-eq-012) |
| [`NDO-EQ-013`](#ndo-eq-013) | Behaviour under rotations | [`NDO-EQ-013`](#ndo-eq-013) |
| [`NDO-EQ-014`](#ndo-eq-014) | Half-electron energy | [`NDO-EQ-014`](#ndo-eq-014) |

## Symbols

| Symbol | Meaning |
| --- | --- |
| $\mathcal Z_A$ | Charge of the core of atom $A$: its valence electrons as a neutral atom. Not the atomic number $Z_A$ |
| $U_{\mathrm s}^A,U_{\mathrm p}^A$ | One-center one-electron energies; $U_{\mu}$ is that of the type of $\mu$ |
| $\beta_{\mathrm s}^A,\beta_{\mathrm p}^A$ | Resonance parameters, $\beta_{\mu}$ likewise; not a spin |
| $A_{\mu}$ | Atom of function $\mu$ |
| $\mathrm s_A$ | The s function of atom $A$ |
| $P^{\sigma}$, $P$ | Spin density, its sum over the spins |
| $E_{\mathrm{at}}^A$ | Electronic energy of the free atom in the same model |

## Approximations

<a id="ndo-as-001"></a>**NDO-AS-001.** One determinant of valence electrons with real orbitals over the valence functions of [`STO-EQ-001`](slater-overlap.md#sto-eq-001), taken as orthonormal: $S=1$ in the eigenvalue problem and in every density. The overlap integrals enter only the resonance integrals. The densities of the [half-electron energy](#half-electron) are not those of one determinant.

<a id="ndo-eq-001"></a>
**Equation `NDO-EQ-001`**

$$
(\mu\nu|\lambda\kappa)=0\quad\text{unless }A_{\mu}=A_{\nu}\text{ and }A_{\lambda}=A_{\kappa} .
$$

With these two changes the equations of [Hartree–Fock](../scf/hartree-fock.md) hold as they are, [`RHF-EQ-001`](../scf/hartree-fock.md#rhf-eq-001) and [`UHF-EQ-001`](../scf/hartree-fock.md#uhf-eq-001) included:

<a id="ndo-eq-002"></a>
**Equation `NDO-EQ-002`**

$$
F^{\sigma}C^{\sigma}=C^{\sigma}\operatorname{diag}(\epsilon^{\sigma}),\qquad (C^{\sigma})^TC^{\sigma}=1,\qquad P^{\sigma}_{\mu\nu}=\sum_{i}C^{\sigma}_{\mu i}C^{\sigma}_{\nu i} .
$$

## Core Hamiltonian

For $\mu,\nu$ on the same atom $A$ the cores of the other atoms act like s electrons with the opposite sign:

<a id="ndo-eq-003"></a>
**Equation `NDO-EQ-003`**

$$
h_{\mu\nu}=\delta_{\mu\nu}U_{\mu}-\sum_{B\ne A}\mathcal Z_B(\mu\nu|\mathrm s_B\mathrm s_B) .
$$

For $\mu$ on $A$ and $\nu$ on $B\ne A$, with the overlap [`STO-EQ-009`](slater-overlap.md#sto-eq-009),

<a id="ndo-eq-004"></a>
**Equation `NDO-EQ-004`**

$$
h_{\mu\nu}=\tfrac12(\beta_{\mu}+\beta_{\nu})S_{\mu\nu} .
$$

## Fock matrices

<a id="ndo-eq-005"></a>
**Equation `NDO-EQ-005`**

$$
F^{\sigma}_{\mu\nu}=h_{\mu\nu}+\sum_{\lambda\kappa\in A}\bigl[P_{\lambda\kappa}(\mu\nu|\lambda\kappa)-P^{\sigma}_{\lambda\kappa}(\mu\lambda|\nu\kappa)\bigr]+\sum_{B\ne A}\sum_{\lambda\kappa\in B}P_{\lambda\kappa}(\mu\nu|\lambda\kappa),\qquad\mu,\nu\in A .
$$

<a id="ndo-eq-006"></a>
**Equation `NDO-EQ-006`**

$$
F^{\sigma}_{\mu\nu}=h_{\mu\nu}-\sum_{\lambda\in A}\sum_{\kappa\in B}P^{\sigma}_{\lambda\kappa}(\mu\lambda|\nu\kappa),\qquad\mu\in A,\ \nu\in B\ne A .
$$

<a id="ndo-eq-007"></a>
**Equation `NDO-EQ-007`**

$$
E_{\mathrm{el}}=\tfrac12\sum_{\sigma}\sum_{\mu\nu}P^{\sigma}_{\mu\nu}(h_{\mu\nu}+F^{\sigma}_{\mu\nu}) .
$$

$F^{\sigma}$ is the derivative of $E_{\mathrm{el}}$ in the sense of a trace: a symmetric change $\delta P^{\sigma}$ changes the energy by $\sum_{\mu\nu}F^{\sigma}_{\mu\nu}\delta P^{\sigma}_{\mu\nu}$ in first order. An element off the diagonal occurs twice in this sum. For RHF $P^{\alpha}=P^{\beta}=\tfrac12P$.

## One-center integrals

Five numbers of each atom determine all of them. With $\iota\ne\iota'$:

<a id="ndo-eq-008"></a>
**Equation `NDO-EQ-008`**

$$
\begin{aligned}
&(\mathrm{ss}|\mathrm{ss})=g_{\mathrm{ss}},\quad(\mathrm{ss}|p_{\iota}p_{\iota})=g_{\mathrm{sp}},\quad(\mathrm sp_{\iota}|\mathrm sp_{\iota})=h_{\mathrm{sp}},\quad(p_{\iota}p_{\iota}|p_{\iota}p_{\iota})=g_{\mathrm{pp}},\\
&(p_{\iota}p_{\iota}|p_{\iota'}p_{\iota'})=g_{\mathrm p2},\qquad(p_{\iota}p_{\iota'}|p_{\iota}p_{\iota'})=h_{\mathrm{pp}}=\tfrac12(g_{\mathrm{pp}}-g_{\mathrm p2}),
\end{aligned}
$$

and those that follow by exchange inside a pair or of the pairs. All others are zero. The value of $h_{\mathrm{pp}}$ is not a choice: no other one is invariant under rotations. It is used here with its sign, also if it is negative.

## Electrons

<a id="ndo-eq-009"></a>
**Equation `NDO-EQ-009`**

$$
N=\sum_A\mathcal Z_A-\mathcal Q,\qquad N_{\alpha}-N_{\beta}=\mathcal M-1,\qquad N_{\alpha}+N_{\beta}=N .
$$

The conditions of [`GEO-EQ-011`](../system/molecular-system.md#geo-eq-011) hold for this $N$. In addition no spin may have more electrons than functions. The cores of this part have an even number of electrons, so that the parity is that of all electrons.

## Free atoms

<a id="ndo-as-003"></a>**NDO-AS-003.** The energy of an atom with the configuration $\mathrm s^ap^b$ is that of one determinant with the largest spin in the p shell. This is the reading of Dewar and Thiel's sentence on restricted single determinants that gives their number for carbon.

With $b_{\alpha}=\min(b,3)$, $b_{\beta}=b-b_{\alpha}$ and $t=b_{\alpha}\min(a,1)+b_{\beta}\max(a-1,0)$:

<a id="ndo-eq-010"></a>
**Equation `NDO-EQ-010`**

$$
\begin{aligned}
E_{\mathrm{at}}&=aU_{\mathrm s}+bU_{\mathrm p}+\tfrac12a(a-1)g_{\mathrm{ss}}+ab\,g_{\mathrm{sp}}-t\,h_{\mathrm{sp}}+b_{\beta}g_{\mathrm{pp}}\\
&\quad+\bigl[\tfrac12b(b-1)-b_{\beta}\bigr]g_{\mathrm p2}-\tfrac12\bigl[b_{\alpha}(b_{\alpha}-1)+b_{\beta}(b_{\beta}-1)\bigr]h_{\mathrm{pp}} .
\end{aligned}
$$

## Energies

<a id="ndo-eq-011"></a>
**Equation `NDO-EQ-011`**

$$
E_{\mathrm{tot}}=E_{\mathrm{el}}+\sum_{A<B}E_{AB}^{\mathrm{core}} .
$$

It is the energy relative to separated valence electrons and cores.

<a id="ndo-eq-012"></a>
**Equation `NDO-EQ-012`**

$$
\Delta H_{\mathrm f}=E_{\mathrm{tot}}-\sum_AE_{\mathrm{at}}^A+\sum_A\Delta H_{\mathrm f}^A .
$$

$\Delta H_{\mathrm f}^A$ is the experimental heat of formation of the gaseous atom, a datum. By the owner decision of 2027-01-01 $\Delta H_{\mathrm f}$ is given only if this value is verified in the literature for every element of the molecule.

<a id="ndo-eq-013"></a>
**Equation `NDO-EQ-013`**

$$
h'=\Omega h\Omega^T,\qquad P^{\sigma\prime}=\Omega P^{\sigma}\Omega^T,\qquad F^{\sigma\prime}=\Omega F^{\sigma}\Omega^T,\qquad E_{\mathrm{tot}}'=E_{\mathrm{tot}}
$$

for a molecule turned by an orthogonal matrix $O$, which takes every nucleus from $\mathbf R$ to $O\mathbf R$. $\Omega$ has one block for each atom: 1 for the s function and $O$ for $p_x,p_y,p_z$; for H it is the 1 alone. This $O$ moves the nuclei. It is not the matrix of local axes of [`NDI-EQ-010`](two-center-integrals.md#ndi-eq-010).

<a id="half-electron"></a>
## Half-electron energy of open shells

No paper read says how the published heats of radicals were calculated. Most of them are not met with UHF, and as a pattern they are met with the half-electron energy ([evidence](../../notes/nddo/m14-pm6-notes.md#open-12)). It is defined here as a tool for tests; whether the program offers it is a decision of the owner.

Let $u_1,\dots,u_m$ be the orbitals with one electron. One set of orbitals is determined with $P^{\alpha}=P^{\beta}=\tfrac12P$, in which each $u_i$ has half an electron of each spin. With $E_{\mathrm{el}}$ of [`NDO-EQ-007`](#ndo-eq-007) for these densities, the energy of the determinant with all $m$ spins parallel in the same orbitals is

<a id="ndo-eq-014"></a>
**Equation `NDO-EQ-014`**

$$
E_{\mathrm{HE}}=E_{\mathrm{el}}\bigl(\tfrac12P,\tfrac12P\bigr)-\tfrac14\sum_{i=1}^m(u_iu_i|u_iu_i)-\tfrac12\sum_{i<j}^m(u_iu_j|u_iu_j) .
$$

The orbitals make the first term stationary and not $E_{\mathrm{HE}}$. So the forces are not those of a fixed density, and $E_{\mathrm{HE}}$, the energy of one determinant, is not below the lowest ROHF energy for the same number of open orbitals. It may be below another stationary ROHF solution.
