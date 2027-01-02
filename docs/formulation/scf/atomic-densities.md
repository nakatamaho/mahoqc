# Averaged atoms and the start of an SCF from their densities

M23, part 1. Proposed on 2027-01-02 by an AI agent, [reviewed and judged](../../verification/larger-bases.md#review-documents) by AI agents; acceptance by the owner open; not implemented. An **option**: the [default start](hartree-fock.md) from the core Hamiltonian does not change.
Each distinct atom of a molecule is calculated once as a sphere with fractional occupations, in the functions it has in the molecule. The sum of these densities gives one Fock matrix, whose lowest eigenvectors are the first orbitals. Everything after that is the ordinary iteration.
See the [derivation](../../derivations/scf/atomic-densities.md), the [notation](../notation.md#m23-notation) and the [notes](../../notes/scf/m23-larger-bases-notes.md) with the comparison with the papers. Energies are in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`ATD-EQ-001`](#atd-eq-001) | Filling rule: electrons of each angular momentum | [`ATD-EQ-001`](#atd-eq-001) |
| [`ATD-EQ-002`](#atd-eq-002) | Electrons placed and occupations of the radial functions | [`ATD-EQ-002`](#atd-eq-002) |
| [`ATD-EQ-003`](#atd-eq-003) | Density matrix of the averaged atom | [`ATD-EQ-003`](#atd-eq-003) |
| [`ATD-EQ-004`](#atd-eq-004) | Fock matrix and overlap of one angular momentum | [`ATD-EQ-004`](#atd-eq-004) |
| [`ATD-EQ-005`](#atd-eq-005) | Equations of the atom | [`ATD-EQ-005`](#atd-eq-005) |
| [`ATD-EQ-006`](#atd-eq-006) | Energy of the functional | [`ATD-EQ-006`](#atd-eq-006) |
| [`ATD-EQ-007`](#atd-eq-007) | Residual, product and criterion of the atom | [`ATD-EQ-007`](#atd-eq-007) |
| [`ATD-EQ-008`](#atd-eq-008) | Density matrix over Cartesian functions | [`ATD-EQ-008`](#atd-eq-008) |
| [`ATD-EQ-009`](#atd-eq-009) | Start density, its Fock matrix and the first orbitals | [`ATD-EQ-009`](#atd-eq-009) |
| [`ATD-EQ-010`](#atd-eq-010) | Number of electrons of the start density | [`ATD-EQ-010`](#atd-eq-010) |
| [`ATD-EQ-011`](#atd-eq-011) | Energy of the first determinant | [`ATD-EQ-011`](#atd-eq-011) |
| [`ATD-EQ-012`](#atd-eq-012) | Invariance under the group of the molecule | [`ATD-EQ-012`](#atd-eq-012) |

## Assumptions

- <a id="atd-as-001"></a>**`ATD-AS-001` (atom).** One nucleus of charge $Z$ with its own shells of [`GBS-DEF-001`](../basis/gaussian-basis.md#gbs-def-001), real solid harmonics, the Hamiltonian of [`INT-AS-002`](../integrals/molecular-integrals.md#int-as-002). A shell is one radial function.
- <a id="atd-as-002"></a>**`ATD-AS-002` (average).** All $2\ell+1$ components of a radial function have the same occupation, the same for both spins. The atom is neutral. The occupations follow from the rule below and stay fixed.
- <a id="atd-as-003"></a>**`ATD-AS-003` (equivalent nuclei).** Nuclei that an operation of the group exchanges have the same element and the same shells. They take the **same** stored density matrix, not two calculations of it.

Two atoms are equal if the element **and** all shells agree; inline shells can differ for one element.

<a id="filling-rule"></a>
## Filling rule

The subshells $(n,\ell)$, $n\ge\ell+1$, are filled in ascending order of $n+\ell$, those with equal sums in ascending order of $n$; $\prec$ means "stands before" in this order. The electrons of angular momentum $\ell$ are

<a id="atd-eq-001"></a>
**Equation `ATD-EQ-001`**

$$
N_\ell=\sum_{n\ge\ell+1}\min\bigl(2(2\ell+1), \max(0, Z-M_{n\ell})\bigr),\qquad M_{n\ell}=\sum_{(n',\ell')\prec(n,\ell)}2(2\ell'+1) .
$$

This rule is a **definition of MahoQC** for a start and no statement about ground configurations. They differ from it, as far as we know, for example for Cr and Cu. No source is claimed for it, and the configuration is not searched by a minimization of an energy.

Let $k_\ell$ be the number of radial functions left after the reduction of $S^\ell$ with the cutoff of [`SCF-EQ-002`](hartree-fock.md#scf-eq-002), zero if the atom has no shell of this $\ell$. The electrons placed and the occupations of the radial functions $i=1,\ldots,k_\ell$, in ascending order of their levels, are

<a id="atd-eq-002"></a>
**Equation `ATD-EQ-002`**

$$
\bar N_\ell=\min\bigl(N_\ell, 2(2\ell+1)k_\ell\bigr),\qquad
n_{\ell i}=\min\bigl(2(2\ell+1), \max(0, \bar N_\ell-2(2\ell+1)(i-1))\bigr) .
$$

What does not fit is left out, and a warning names the element, $\ell$ and the number. A set without the functions is no error of the start, which needs no particular number of electrons. A $\ell$ with $\bar N_\ell=0$ takes no part in the atom, and its block in the start density is zero.

## The averaged atom

Let $a,b$ count the shells of one $\ell$. With coefficients $c_{\ell i}$, $c_{\ell i}^TS^\ell c_{\ell j}=\delta_{ij}$, the density matrix, summed over spin, is

<a id="atd-eq-003"></a>
**Equation `ATD-EQ-003`**

$$
P^{A}_{a\ell m,b\ell'm'}=\delta_{\ell\ell'}\delta_{mm'}\varrho^{\ell}_{ab},\qquad
\varrho^{\ell}=\sum_{i}\frac{n_{\ell i}}{2\ell+1}c_{\ell i}c_{\ell i}^T .
$$

The energy is the closed-shell expression [`RHF-EQ-001`](hartree-fock.md#rhf-eq-001) for this $P^A$, without nuclear repulsion, and $F=h+\mathcal J[P^A]-\tfrac12\mathcal K[P^A]$ with the integrals of the atom alone. Its blocks are

<a id="atd-eq-004"></a>
**Equation `ATD-EQ-004`**

$$
F^{\ell}_{ab}=\frac1{2\ell+1}\sum_mF_{a\ell m,b\ell m},\qquad
S^{\ell}_{ab}=\frac1{2\ell+1}\sum_mS_{a\ell m,b\ell m},\qquad
h^{\ell}_{ab}=\frac1{2\ell+1}\sum_mh_{a\ell m,b\ell m} .
$$

In exact arithmetic the terms of each mean, for one operator and one pair $a,b$, are equal, and elements between different $\ell$ or $m$ are zero. The mean keeps the density in the form [`ATD-EQ-003`](#atd-eq-003) when they are rounded. Only the $\ell$ with $\bar N_\ell>0$ are needed. The atom is solved by

<a id="atd-eq-005"></a>
**Equation `ATD-EQ-005`**

$$
F^{\ell}c_{\ell i}=S^{\ell}c_{\ell i}\epsilon_{\ell i}
$$

in the retained space of each $\ell$, as in [`SCF-EQ-002`](hartree-fock.md#scf-eq-002). One Fock matrix serves closed and open shells of the same $\ell$; no coupling operator occurs. The value of the functional is

<a id="atd-eq-006"></a>
**Equation `ATD-EQ-006`**

$$
E_A=\sum_\ell(2\ell+1)\operatorname{Tr}\left[\varrho^{\ell}\bigl(h^{\ell}+\tfrac12(F^{\ell}-h^{\ell})\bigr)\right] .
$$

**$E_A$ is not the energy of the atom** if a shell is open: the functional contains a repulsion of an open-shell electron with itself. It is not reported as an energy.

**Iteration.** It starts with the eigenvectors of $h^\ell$. With the frame $X^\ell$ of the retained space, $\widetilde F^\ell=X^{\ell T}F^\ell X^\ell$ and $\widetilde\varrho^\ell$ the density in this frame,

<a id="atd-eq-007"></a>
**Equation `ATD-EQ-007`**

$$
e^{\ell}=\widetilde F^{\ell}\widetilde\varrho^{\ell}-\widetilde\varrho^{\ell}\widetilde F^{\ell},\qquad
\langle e,e'\rangle=\sum_\ell(2\ell+1)\operatorname{Tr}(e^{\ell T}e'^{\ell}),\qquad
\max_{\ell,u,v}|e^{\ell}_{uv}|\le\sqrt{2^{1-p}} \max\bigl(1, \max_{\ell,u,v}|\widetilde F^{\ell}_{uv}|\bigr) .
$$

The extrapolation is [`DII-EQ-002`](hartree-fock.md#dii-eq-002) with this product as Gram matrix and **one** set of coefficients for all $\ell$; $p$ is the number of bits of the type. The energy is no criterion. The limit is relative to the largest element of $\widetilde F$, because the large numbers of a heavy atom cannot be resolved better. The start needs no accurate atom, but an atom that does not meet the criterion within the limit of steps ends the run as not converged; there is no silent return to another start.

**Cartesian functions.** The atom is calculated with the solid harmonics of its shells. In a molecule with Cartesian functions its density matrix is, with [`GBS-EQ-015`](../basis/gaussian-basis.md#gbs-eq-015),

<a id="atd-eq-008"></a>
**Equation `ATD-EQ-008`**

$$
P^{A}_{a\mathbf a,b\mathbf b}=\varrho^{\ell}_{ab}\sum_m\mathsf U^{(\ell)}_{\mathbf am}\mathsf U^{(\ell)}_{\mathbf bm}
$$

for two shells of the same $\ell$ and zero otherwise. This is the same one-particle density. It is **not** an equal occupation of the Cartesian functions, which would not be spherical for $\ell\ge2$.

<a id="start"></a>
## The start of the molecule

$h$ and $X$ are those of the molecule, and the sum runs over its atoms as blocks of the basis:

<a id="atd-eq-009"></a>
**Equation `ATD-EQ-009`**

$$
P_0=\bigoplus_AP^{A},\qquad F_0=h+\mathcal J[P_0]-\tfrac12\mathcal K[P_0],\qquad
X^TF_0X\widetilde C=\widetilde C\operatorname{diag}(\epsilon),\quad C=X\widetilde C .
$$

- There is one $F_0$ and one set of orbitals, of this paired form **also for UHF and ROHF**. They are filled by the rules for the core Hamiltonian: RHF the lowest $N/2$, UHF the lowest $N_\alpha$ and $N_\beta$ of the same orbitals, ROHF closed, open and virtual in this order; fixed occupations as there.
- $F_0$ stands in the place of $h$ in this one step and nowhere else. The energies and all later Fock matrices contain $h$.
- $P_0$ and $F_0$ then leave. They enter neither the history of DIIS nor an energy change. Iteration 1 evaluates the determinant.
- $P_0$ **need not** belong to a determinant, its occupations need not lie between 0 and 2, and it need not commute with $F_0$. For a single closed-shell atom all of this can be the case. Neither may be tested.
- $P_0=0$ is the start from the core Hamiltonian.

With $\bar N^A_\ell$ for atom $A$ the start density has

<a id="atd-eq-010"></a>
**Equation `ATD-EQ-010`**

$$
\operatorname{Tr}(P_0S)=\sum_A\sum_\ell\bar N^{A}_\ell\le\sum_AZ_A
$$

electrons. This need not be $N$: for an ion it usually is not, and electrons can be left out. $P_0$ is not scaled; the determinant has the right number. There is no exception for a molecule without electrons, where $F_0$ has no influence.

<a id="first-energy"></a>
## Energy of the first determinant

Let $E[P]$ be [`RHF-EQ-001`](hartree-fock.md#rhf-eq-001), $G[P]=\mathcal J[P]-\tfrac12\mathcal K[P]$, $D_1=P^\alpha+P^\beta$ and $M=P^\alpha-P^\beta$ for the first determinant, and $\Delta=D_1-P_0$. Its energy by [`UHF-EQ-003`](hartree-fock.md#uhf-eq-003) is

<a id="atd-eq-011"></a>
**Equation `ATD-EQ-011`**

$$
E_1=E[P_0]+\operatorname{Tr}(\Delta F_0)+\tfrac12\operatorname{Tr}(\Delta G[\Delta])-\tfrac14\operatorname{Tr}(M\mathcal K[M]) .
$$

The last term belongs to open shells and is zero for RHF. $E_1$ is the energy that iteration 1 reports, as for every other start. It is never below the lowest energy of the method in this basis. $E[P_0]$ and the first two terms together are **no bounds**, neither above nor below, and have no name of an energy of an iteration.

<a id="invariance"></a>
## Symmetry

For every operation $g$ of the group of the molecule, with the action $T_g$ of [`SYM-EQ-006`](../symmetry/point-groups.md#sym-eq-006), solid harmonics or Cartesian functions,

<a id="atd-eq-012"></a>
**Equation `ATD-EQ-012`**

$$
T_gP_0T_g^T=P_0,\qquad T_g^TF_0T_g=F_0 .
$$

So $F_0$ has the blocks of the adapted basis, as $h$ has, and filling, ties and the descent to a subgroup work with it unchanged. Equality of the blocks of equivalent atoms is exact in the program because of [`ATD-AS-003`](#atd-as-003).

## Scope

Neutral atoms without spin. Atoms with a charge or a chosen spin, separate spin densities, scaling of $P_0$ and tabulated densities are not part of it. The start promises no state: it can lead to a higher one than the core Hamiltonian, and two starts that agree are no proof of the lowest ([examples](../../notes/scf/m23-larger-bases-notes.md#n2-case)).
