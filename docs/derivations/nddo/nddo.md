# From Hartree–Fock to the equations with neglect of diatomic differential overlap

M14, part A, proposed on 2027-01-01 by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. Derivation of the [formulation](../../formulation/nddo/nddo.md) from the Hartree–Fock equations [`SCF-EQ-001`](../../formulation/scf/hartree-fock.md#scf-eq-001), [`UHF-EQ-001`](../../formulation/scf/hartree-fock.md#uhf-eq-001). The approximations are those of [Pople, Santry and Segal](../../references/bibliography.md#pople-santry-segal-1965), pp. S132 to S135, and [Dewar and Thiel](../../references/bibliography.md#dewar-thiel-1977a), p. 4900. Exact program: [`verify_nddo_fock.py`](../../../tools/symbolic/verify_nddo_fock.py).

Assumptions: [NDO-AS-001](../../formulation/nddo/nddo.md#ndo-as-001), [NDO-AS-003](../../formulation/nddo/nddo.md#ndo-as-003), and

<a id="ndo-as-002"></a>**NDO-AS-002.** The integrals kept have the symmetry of real integrals under exchange inside a pair and of the pairs.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`NDO-EQ-101`](#ndo-eq-101) | General contraction | [`NDO-EQ-005`](../../formulation/nddo/nddo.md#ndo-eq-005) |
| [`NDO-EQ-102`](#ndo-eq-102) | Integrals over four p functions | [`NDO-EQ-008`](../../formulation/nddo/nddo.md#ndo-eq-008) |
| [`NDO-EQ-103`](#ndo-eq-103) | Energy of an atomic determinant | [`NDO-EQ-010`](../../formulation/nddo/nddo.md#ndo-eq-010) |
| [`NDO-EQ-104`](#ndo-eq-104) | Interaction of two frozen atoms | [`NDO-EQ-011`](../../formulation/nddo/nddo.md#ndo-eq-011) |
| [`NDO-EQ-106`](#ndo-eq-106) | The same with the leading term of the cores | [`NDO-EQ-011`](../../formulation/nddo/nddo.md#ndo-eq-011) |
| [`NDO-EQ-107`](#ndo-eq-107) | Two neutral molecules at long distance | [`NDO-EQ-107`](#ndo-eq-107) |
| [`NDO-EQ-105`](#ndo-eq-105) | Half-electron energy | [`NDO-EQ-014`](../../formulation/nddo/nddo.md#ndo-eq-014) |

## Fock matrices

The Coulomb and exchange matrices of [`SCF-EQ-001`](../../formulation/scf/hartree-fock.md#scf-eq-001) for spin densities are

<a id="ndo-eq-101"></a>
**Equation `NDO-EQ-101`**

$$
F^{\sigma}_{\mu\nu}=h_{\mu\nu}+\sum_{\lambda\kappa}P_{\lambda\kappa}(\mu\nu|\lambda\kappa)-\sum_{\lambda\kappa}P^{\sigma}_{\lambda\kappa}(\mu\lambda|\nu\kappa) .
$$

Put [`NDO-EQ-001`](../../formulation/nddo/nddo.md#ndo-eq-001) in. The Coulomb sum is zero unless $\mu,\nu$ are on one atom, and then runs over pairs $\lambda,\kappa$ on one atom, $A$ or another. In the exchange sum $\lambda$ is on the atom of $\mu$ and $\kappa$ on that of $\nu$. For $\mu,\nu\in A$ all four functions are on $A$; otherwise the sum has one function on each atom. These are [`NDO-EQ-005`](../../formulation/nddo/nddo.md#ndo-eq-005) and [`NDO-EQ-006`](../../formulation/nddo/nddo.md#ndo-eq-006). The general contraction over an array with zeros gives the same matrices (NDO-TR-001).

The energy is quadratic in the densities with a symmetric kernel, so that [`NDO-EQ-007`](../../formulation/nddo/nddo.md#ndo-eq-007) has the derivative $F^{\sigma}$, paired with a symmetric change of the density by a trace (NDO-TR-002). The stationarity condition with orthonormal functions is [`NDO-EQ-002`](../../formulation/nddo/nddo.md#ndo-eq-002). Nothing else changes, and the commutator [`SCF-EQ-004`](../../formulation/scf/hartree-fock.md#scf-eq-004), DIIS and the test of convergence apply with $X=1$.

## One-center integrals

Rotations and reflections about the nucleus must not change the integrals. By a reflection each direction occurs an even number of times. s functions count as scalars, so that two numbers $(\mathrm{ss}|\mathrm{ss})$, $(\mathrm{ss}|p_{\iota}p_{\iota})$ and one number $(\mathrm sp_{\iota}|\mathrm sp_{\iota})$ remain, the same for all directions. With four p functions an isotropic tensor of rank four with the symmetry of NDO-AS-002 has the form

<a id="ndo-eq-102"></a>
**Equation `NDO-EQ-102`**

$$
(p_{\iota}p_{\iota'}|p_{\iota''}p_{\iota'''})=g_{\mathrm p2}\delta_{\iota\iota'}\delta_{\iota''\iota'''}+h_{\mathrm{pp}}(\delta_{\iota\iota''}\delta_{\iota'\iota'''}+\delta_{\iota\iota'''}\delta_{\iota'\iota''}) .
$$

Equal directions give $g_{\mathrm{pp}}=g_{\mathrm p2}+2h_{\mathrm{pp}}$. This is [`NDO-EQ-008`](../../formulation/nddo/nddo.md#ndo-eq-008) (NDO-TR-003, with a control). In an exact calculation $h_{\mathrm{pp}}$ is a positive self-repulsion. Fitted parameters need not respect this.

## Free atoms

For one determinant over functions of one atom the energy is

<a id="ndo-eq-103"></a>
**Equation `NDO-EQ-103`**

$$
E=\sum_{\mu\sigma}^{\mathrm{occ}}U_{\mu}+\sum_{\text{pairs}}\bigl[(\mu\mu|\nu\nu)-\delta_{\sigma\tau}(\mu\nu|\mu\nu)\bigr],
$$

with pairs of different occupied spin orbitals $\mu\sigma$, $\nu\tau$. Count the pairs of $\mathrm s^ap^b$ with $b_{\alpha}$ and $b_{\beta}$ p electrons of both spins. There are $ab$ pairs s–p, of which $t$ have parallel spins; $b_{\beta}$ pairs in the same p function; and $\tfrac12b(b-1)-b_{\beta}$ pairs in different p functions, of which $\tfrac12b_{\alpha}(b_{\alpha}-1)+\tfrac12b_{\beta}(b_{\beta}-1)$ are parallel. This gives [`NDO-EQ-010`](../../formulation/nddo/nddo.md#ndo-eq-010), whichever p functions are filled (NDO-TR-004). For carbon with the numbers printed by Dewar and Thiel it is $-120.500606$ eV, all printed digits of their value.

## Neutral atoms at a distance

Let the densities of two atoms be those of the free atoms, with nothing between them. The terms with both atoms in $E_{\mathrm{el}}$ are

<a id="ndo-eq-104"></a>
**Equation `NDO-EQ-104`**

$$
E_{AB}^{\mathrm{el}}=-\mathcal Z_B\sum_{\mu\nu\in A}P_{\mu\nu}(\mu\nu|\mathrm s_B\mathrm s_B)-\mathcal Z_A\sum_{\lambda\kappa\in B}P_{\lambda\kappa}(\mathrm s_A\mathrm s_A|\lambda\kappa)+\sum_{\mu\nu\in A}\sum_{\lambda\kappa\in B}P_{\mu\nu}P_{\lambda\kappa}(\mu\nu|\lambda\kappa) .
$$

The leading part of $E_{AB}^{\mathrm{core}}$ is $\mathcal Z_A\mathcal Z_BG_{AB}$ with $G_{AB}=(\mathrm s_A\mathrm s_A|\mathrm s_B\mathrm s_B)$. Together they are a product of two excess densities:

<a id="ndo-eq-106"></a>
**Equation `NDO-EQ-106`**

$$
E_{AB}^{\mathrm{el}}+\mathcal Z_A\mathcal Z_BG_{AB}=\sum_{\mu\nu\in A}\sum_{\lambda\kappa\in B}\bigl(P_{\mu\nu}-\mathcal Z_A\delta_{\mu\mathrm s}\delta_{\nu\mathrm s}\bigr)\bigl(P_{\lambda\kappa}-\mathcal Z_B\delta_{\lambda\mathrm s}\delta_{\kappa\mathrm s}\bigr)(\mu\nu|\lambda\kappa) .
$$

If one of the atoms is neutral and has s electrons only, its factor is zero, and so is the sum, for every distance and whatever the other atom has (NDO-TR-006, with an ion as a control). Only the short-range factors of the cores remain. This is the reason for the use of the integral instead of $1/R$ between the cores. Two neutral atoms with p electrons have no monopole and no dipole. Their quadrupoles can leave a term of order $R^{-5}$ for two open shells; it is zero for an isotropic one, such as $\mathrm p^3$ with three parallel spins ([`NDI-EQ-105`](two-center-integrals.md#ndi-eq-105)).

*Molecules.* Take two neutral molecules $K$ and $L$ with fixed densities, no density, overlap or short-range factor between them, and $\mathbf e$ from $K$ to $L$. Everything is then an interaction of the point charges $q_i$ of the model, those of the cores included, at $\mathbf y_i$ from a center of each molecule, with additive terms $\rho_i$. For two charges with $d=(\mathbf y_j-\mathbf y_i)\cdot\mathbf e$ the square in the root is $R^2+2Rd+|\mathbf y_j-\mathbf y_i|^2+(\rho_i+\rho_j)^2$. Expand to $R^{-3}$. The sum of the charges of each molecule is zero, so that only products of a factor of $i$ and one of $j$ remain:

<a id="ndo-eq-107"></a>
**Equation `NDO-EQ-107`**

$$
\lim_{R\to\infty}R^3\Delta E_{KL}=\mathbf m_K\cdot\mathbf m_L-3(\mathbf m_K\cdot\mathbf e)(\mathbf m_L\cdot\mathbf e)-a_Ka_L,\qquad \mathbf m=\sum_iq_i\mathbf y_i,\quad a=\sum_iq_i\rho_i .
$$

The charges of a dipole or quadrupole have one additive term and the sum zero, so that $a=\sum_Aq_A\rho_0^A$ with the net charges $q_A$ of the atoms (NDO-TR-008, finite, with a charged molecule as a control). So molecules without dipoles can interact as $R^{-3}$. They need not: $a$ can be zero, also if the $\rho_0^A$ differ, and the three terms can cancel. The limit says nothing about a finite distance: the next terms are smaller by a factor of the order of (length of the molecules)$/R$, and the ratio of the energies at $R$ and $2R$ is near 8 only if that is small and the coefficient is not.

## Rotation of the molecule

Let every nucleus go from $\mathbf R$ to $O\mathbf R$, so that $\mathbf e'=O\mathbf e$ for every pair. By [`STO-EQ-009`](../../formulation/nddo/slater-overlap.md#sto-eq-009) the overlaps of s with p functions become $(O\mathbf e)_{\iota}$ times the same number, and the block of two p shells is multiplied by $O$ from the left and $O^T$ from the right. The local axes, the rows of the matrix in [`NDI-EQ-010`](../../formulation/nddo/two-center-integrals.md#ndi-eq-010), are multiplied by $O^T$ from the right, hence $T$ by $\Omega^T$, and each index of an integral is transformed with $\Omega$. Integrals of one atom are invariant. Example: a bond along $x$, turned by 90 degrees to $y$, has the s–p row $(s,0,0)$ before and $(0,s,0)$ after. The resonance parameter is the same for the three p functions, so that [`NDO-EQ-004`](../../formulation/nddo/nddo.md#ndo-eq-004) turns like the overlap. It differs for s and p functions; therefore the recipe cannot be applied to hybrid functions, as Pople, Santry and Segal had also wanted (p. S135): a change of basis of all matrices and integrals changes nothing, but [`NDO-EQ-004`](../../formulation/nddo/nddo.md#ndo-eq-004) written anew for hybrids gives another $h$. [`NDO-EQ-013`](../../formulation/nddo/nddo.md#ndo-eq-013) follows (NDO-TR-005, with a turn that is not its own inverse and integrals made again from the turned bonds).

## Half-electron energy

Let $P_c$ be the density of the doubly occupied orbitals for one spin and $P_o=\sum_iu_iu_i^T$. The determinant with parallel spins has $P^{\alpha}=P_c+P_o$, $P^{\beta}=P_c$, the half-electron densities are $P^{\alpha}=P^{\beta}=P_c+\tfrac12P_o$. The total density $P=2P_c+P_o$ is the same, so that the one-electron and Coulomb terms agree. In the exchange term, $-\tfrac12\sum_{\sigma}\langle P^{\sigma},P^{\sigma}\rangle$ with the bilinear form $\langle P,P'\rangle=\sum P_{\mu\nu}P'_{\lambda\kappa}(\mu\lambda|\nu\kappa)$, the parts with $P_c$ agree too. What remains is $-\tfrac12\langle P_o,P_o\rangle$ against $-\tfrac14\langle P_o,P_o\rangle$:

<a id="ndo-eq-105"></a>
**Equation `NDO-EQ-105`**

$$
E_{\mathrm{HE}}-E_{\mathrm{el}}\bigl(\tfrac12P,\tfrac12P\bigr)=-\tfrac14\langle P_o,P_o\rangle=-\tfrac14\sum_{i,j=1}^m(u_iu_j|u_iu_j) .
$$

Terms with $i=j$ are self-repulsions, and each pair $i<j$ occurs twice. This is [`NDO-EQ-014`](../../formulation/nddo/nddo.md#ndo-eq-014) (NDO-TR-007, for one to three open orbitals, with controls). The name and the use for radicals and triplets in the older methods: [Bingham, Dewar and Lo](../../references/bibliography.md#bingham-1975), p. 1290, who refer to other papers for the method. The formula is derived here.
