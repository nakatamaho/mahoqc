# Conventional second-order Møller–Plesset energy

M6 normative specification, accepted by the owner on 2026-12-19. See [notation](../notation.md#mp2-notation),
[derivation](../../derivations/mp2/mp2.md), [design](../../design/mp2.md)
and [verification](../../verification/mp2.md). All energies are in hartree.
The [ROHF section](#rohf) belongs to M10; it is proposed and implemented.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MP2-EQ-001`](#mp2-eq-001) | Electronic Fock partition | [`MP2-EQ-001`](#mp2-eq-001) |
| [`MP2-EQ-002`](#mp2-eq-002) | Transition-pair integral and denominator | [`MP2-EQ-002`](#mp2-eq-002) |
| [`MP2-EQ-003`](#mp2-eq-003) | Ordered spin-orbital sum | [`MP2-EQ-003`](#mp2-eq-003) |
| [`MP2-EQ-004`](#mp2-eq-004) | Opposite-spin energy | [`MP2-EQ-004`](#mp2-eq-004) |
| [`MP2-EQ-005`](#mp2-eq-005) | Same-spin energies | [`MP2-EQ-005`](#mp2-eq-005) |
| [`MP2-EQ-006`](#mp2-eq-006) | Real closed-shell reduction | [`MP2-EQ-006`](#mp2-eq-006) |
| [`MP2-EQ-007`](#mp2-eq-007) | Correlation and total energies | [`MP2-EQ-007`](#mp2-eq-007) |
| [`MP2-EQ-008`](#mp2-eq-008) | Working-group block selection | [`MP2-EQ-008`](#mp2-eq-008) |
| [`MP2-EQ-009`](#mp2-eq-009) | Zeroth-order operator of an ROHF determinant | [`MP2-EQ-009`](#mp2-eq-009) |
| [`MP2-EQ-010`](#mp2-eq-010) | First-order amplitudes in any orbitals of the spaces | [`MP2-EQ-010`](#mp2-eq-010) |
| [`MP2-EQ-011`](#mp2-eq-011) | Second-order energy as a contraction | [`MP2-EQ-011`](#mp2-eq-011) |
| [`MP2-EQ-012`](#mp2-eq-012) | Amplitudes in semicanonical orbitals | [`MP2-EQ-012`](#mp2-eq-012) |
| [`MP2-EQ-013`](#mp2-eq-013) | Singles energy by spin | [`MP2-EQ-013`](#mp2-eq-013) |
| [`MP2-EQ-014`](#mp2-eq-014) | ROHF correlation and total energies | [`MP2-EQ-014`](#mp2-eq-014) |

## Reference and active spaces

Use real canonical orbitals of a stationary closed-shell RHF
([`RHF-EQ-002`](../scf/hartree-fock.md#rhf-eq-002)) or collinear UHF
([`UHF-EQ-002`](../scf/hartree-fock.md#uhf-eq-002)) determinant $|0\rangle$.
Only the [retained span](../scf/hartree-fock.md#scf-eq-002) contributes.
ROHF has its own zeroth-order operator, [below](#rohf). With fixed spin populations and electronic
Hamiltonian $\hat H$, the sum here runs over all retained spin orbitals:

<a id="mp2-eq-001"></a>
**Equation `MP2-EQ-001`**

$$
\hat H_0=\sum_P\epsilon_P a_P^\dagger a_P,\qquad
\hat W=\hat H-\hat H_0,\qquad
\hat H(z)=\hat H_0+z\hat W.
$$

$E^{(2)}$ is the coefficient of $z^2$ on the nondegenerate reference branch.
Default $\mathcal O_{\sigma}$ and $\mathcal V_{\sigma}$ contain all occupied
and all retained unoccupied columns of spin $\sigma$. An explicit frozen
core removes only holes from $\mathcal O_{\sigma}$. A frozen virtual would
remove only particles from $\mathcal V_{\sigma}$; the M6 interface
excludes this option (owner decision of 2026-12-17). Equivalently restrict the branch to determinants respecting
these occupations. Never change the SCF orbitals, Focks or HF energy to
implement a freeze. Require complete partner spaces in symmetry mode and
identical spin selections for RHF. Require positive within-spin occupied to
virtual gaps across the reference (owner decision of 2026-12-17), sufficient for isolation
in this sector. Numerical resolution is a [design decision](../../design/mp2.md#gates).

For $i,a$ from the active occupied and virtual sets of $\sigma$, and $j,b$
from those of $\tau$, define in [chemist's order](../notation.md#not-eq-007)

<a id="mp2-eq-002"></a>
**Equation `MP2-EQ-002`**

$$
\begin{aligned}
G_{iajb}^{\sigma\tau}&\equiv(i^{\sigma}a^{\sigma}|j^{\tau}b^{\tau})
=\sum_{\mu\nu\lambda\kappa}C^{\sigma}_{\mu i} C^{\sigma}_{\nu a}
C^{\tau}_{\lambda j} C^{\tau}_{\kappa b}(\mu\nu|\lambda\kappa),\\
\Delta_{ijab}^{\sigma\tau}&\equiv\epsilon_i^{\sigma}+\epsilon_j^{\tau}-\epsilon_a^{\sigma}-\epsilon_b^{\tau}.
\end{aligned}
$$

## Spin energies

Let $P,Q$ be distinct active occupied spin orbitals, $R,S$ distinct active
virtual spin orbitals. Sum all ordered tuples preserving the multiset of
spins, with [antisymmetrization](../notation.md#not-eq-015):

<a id="mp2-eq-003"></a>
**Equation `MP2-EQ-003`**

$$
E^{(2)}=\tfrac14\sum_{PQRS}^{\mathrm{active,spin}}
\frac{|\langle PQ\Vert RS\rangle|^2}{\epsilon_P+\epsilon_Q-\epsilon_R-\epsilon_S}.
$$

Equivalently use the spatial domains of [`MP2-EQ-002`](#mp2-eq-002), ordered
and unrestricted within each indicated spin set. An empty sum is zero.

<a id="mp2-eq-004"></a>
**Equation `MP2-EQ-004`**

$$
E_{\mathrm{OS}}=\sum_{ijab}^{\alpha\beta}
\frac{(G_{iajb}^{\alpha\beta})^2}{\Delta_{ijab}^{\alpha\beta}}.
$$

<a id="mp2-eq-005"></a>
**Equation `MP2-EQ-005`**

$$
E_{\sigma\sigma}=\tfrac14\sum_{ijab}^{\sigma\sigma}
\frac{(G_{iajb}^{\sigma\sigma}-G_{ibja}^{\sigma\sigma})^2}{\Delta_{ijab}^{\sigma\sigma}},\qquad
E_{\mathrm{SS}}=E_{\alpha\alpha}+E_{\beta\beta}.
$$

RHF uses the same expressions with both spin sets identical. Suppressing
spin superscripts, the equivalent closed-shell form is

<a id="mp2-eq-006"></a>
**Equation `MP2-EQ-006`**

$$
E_{\mathrm{OS}}=\sum_{ijab}\frac{G_{iajb}^2}{\Delta_{ijab}},\qquad
E_{\mathrm{SS}}=\sum_{ijab}\frac{G_{iajb}(G_{iajb}-G_{ibja})}{\Delta_{ijab}},\qquad
E^{(2)}=\sum_{ijab}\frac{G_{iajb}(2G_{iajb}-G_{ibja})}{\Delta_{ijab}}.
$$

Use unscaled components. $E_{\mathrm{HF}}$ is the M3 **total** from
[`RHF-EQ-001`](../scf/hartree-fock.md#rhf-eq-001) or
[`UHF-EQ-003`](../scf/hartree-fock.md#uhf-eq-003).

<a id="mp2-eq-007"></a>
**Equation `MP2-EQ-007`**

$$
E_{\mathrm{corr}}=E_{\mathrm{OS}}+E_{\mathrm{SS}}=E^{(2)},\qquad
E_{\mathrm{MP2}}=E_{\mathrm{HF}}+E_{\mathrm{corr}}.
$$

## Symmetry

Use the final working group, geometry and [invariant spin spaces](../symmetry/point-groups.md#sym-eq-010)
of M4. In its orthonormal adapted frame $B$, orbitals have $C^{\sigma}=B L^{\sigma}$
as functions, with $L^{\sigma}$ block diagonal by real species. Include both
members of [real pairs](../symmetry/point-groups.md#sym-eq-005). For the
species in integral order and normalized group average define

<a id="mp2-eq-008"></a>
**Equation `MP2-EQ-008`**

$$
M(t_1,t_2,t_3,t_4)\equiv\left\langle\prod_{h=1}^4\xi_{t_h}(g)\right\rangle_g,\qquad
M=0\ \Longrightarrow\ (B_{t_1} B_{t_2}|B_{t_3} B_{t_4})=0,\quad G_{iajb}^{\sigma\tau}=0\ \text{in that block}.
$$

Here $B_t$ stands for any column in species $t$. For both the transformation
and energy omit forbidden quartets. For allowed quartets include every
copy and partner, with direct and exchanged entries in a common frame;
$M$ is the invariant rank in the unrestricted tensor product, **not** an
energy weight or the count of independent ERIs after permutation and
other additional symmetries.
Use [the full continuous averages](../../derivations/mp2/mp2.md#mp2-eq-110)
for linear molecules and atoms. With symmetry disabled use the identity
group and no spatial exclusions. A determinant sign under an operation
cancels between bra and ket; invariance of each spin projector, not a
positive determinant character, is required for blocking.

<a id="rohf"></a>
## ROHF reference (M10, part A0)

Proposed on 2026-12-26, reviewed and judged by AI agents, [implemented](../../design/mp2.md#rohf-energy) on 2026-12-27; acceptance by the owner is open. The sections above stay the specification for
RHF and UHF. This section defines one second-order energy for a high-spin ROHF determinant
([`ROH-EQ-001`](../scf/hartree-fock.md#roh-eq-001)). The literature calls it ROHF-MBPT(2) or RMP2
([sources](../../notes/mp2/m10-mp2-gradients-notes.md#rohf-sources)). It is **not** the ROMP2 energy, and other
zeroth-order operators give other numbers ([comparison](../../derivations/mp2/mp2.md#rohf-partitions)).

Real orbitals. $f^{\sigma}$ is the physical spin Fock matrix [`CC-EQ-001`](../cc/cc.md#cc-eq-001), built from the ROHF
density and all occupied orbitals, not the operator [`ROH-EQ-002`](../scf/hartree-fock.md#roh-eq-002). $I,J,K,L$ are
occupied and $A,B,C$ virtual spin orbitals. The determinant is stationary, [`CC-EQ-026`](../cc/cc.md#cc-eq-026), so that of the
occupied–virtual blocks only $f^{\alpha}_{\mathrm{cv}}=-f^{\beta}_{\mathrm{cv}}$ survives. $\{\cdots\}$ is normal order with respect
to the determinant, $\hat H$ contains $E_{\mathrm{nuc}}$, and $E_{\mathrm{HF}}$ is the total ROHF energy.

<a id="mp2-eq-009"></a>
**Equation `MP2-EQ-009`**

$$
\hat H_0=E_{\mathrm{HF}}+\sum_{IJ}f_{IJ}\{a_I^\dagger a_J\}+\sum_{AB}f_{AB}\{a_A^\dagger a_B\},\qquad \hat W=\hat H-\hat H_0 .
$$

$I,J$ run over **all** occupied spin orbitals, frozen ones included. The off-diagonal elements inside the occupied and inside
the virtual space belong to $\hat H_0$; the elements $f_{IA}$, $f_{AI}$ belong to $\hat W$ and are of first order. The determinant is an eigenfunction of
$\hat H_0$, $E^{(0)}=E_{\mathrm{HF}}$ and $E^{(1)}=0$.

**Correlated space.** Each spin has its own core: the $n_{\mathrm{fc}}$ orbitals of lowest $\epsilon^{\sigma}_i$ among the semicanonical orbitals
[`CC-EQ-027`](../cc/cc.md#cc-eq-027) of the **full** occupied space, the [rule of coupled cluster](../cc/cc.md#frozen-core). Below, $I,J,K,L$ in amplitudes are active; $\hat W$ keeps its elements with frozen holes, but the first-order function has none. There is no
frozen virtual orbital. $N_{\alpha}$ and $N_{\beta}$ are fixed: $t_I^A$ is zero unless $I$ and $A$ have the same spin, $t_{IJ}^{AB}$ is zero unless both pairs have the same total $\mathcal M_S$, and $t_{IJ}^{AB}=-t_{JI}^{AB}=-t_{IJ}^{BA}$. For orthonormal orbitals that are otherwise arbitrary inside the active occupied and inside the virtual space of each spin the
first-order amplitudes solve

<a id="mp2-eq-010"></a>
**Equation `MP2-EQ-010`**

$$
\begin{aligned}
\sum_Jf_{IJ}t_J^A-\sum_Bf_{AB}t_I^B&=f_{IA},\\
\sum_L\bigl(f_{IL}t_{LJ}^{AB}+f_{JL}t_{IL}^{AB}\bigr)-\sum_C\bigl(f_{AC}t_{IJ}^{CB}+f_{BC}t_{IJ}^{AC}\bigr)&=\langle IJ\Vert AB\rangle .
\end{aligned}
$$

<a id="mp2-eq-011"></a>
**Equation `MP2-EQ-011`**

$$
E^{(2)}=\sum_{IA}f_{IA}t_I^A+\tfrac14\sum_{IJAB}\langle IJ\Vert AB\rangle t_{IJ}^{AB}.
$$

This is the definition. It does not depend on the choice of the orbitals inside these spaces. A rotation of the ROHF orbitals inside their classes does not change it either, if the core is chosen again by the same rule. In
semicanonical orbitals the equations are solved by division, for the amplitudes that conserve the spin populations:

<a id="mp2-eq-012"></a>
**Equation `MP2-EQ-012`**

$$
t_I^A=\frac{f_{IA}}{\epsilon_I-\epsilon_A},\qquad
t_{IJ}^{AB}=\frac{\langle IJ\Vert AB\rangle}{\epsilon_I+\epsilon_J-\epsilon_A-\epsilon_B},\qquad \epsilon_P=f_{PP}\ \text{in semicanonical orbitals}.
$$

In other orbitals a division by differences of diagonal elements is wrong. For the evaluation take, with spatial indices of each spin in **its**
semicanonical orbitals,

<a id="mp2-eq-013"></a>
**Equation `MP2-EQ-013`**

$$
E_{\mathrm S}^{\sigma}=\sum_{ia}^{\sigma}\frac{(f^{\sigma}_{ia})^2}{\epsilon^{\sigma}_i-\epsilon^{\sigma}_a},\qquad
E_{\mathrm S}=E_{\mathrm S}^{\alpha}+E_{\mathrm S}^{\beta},
$$

and for the doubles $E_{\mathrm{SS}}$ and $E_{\mathrm{OS}}$ of [`MP2-EQ-005`](#mp2-eq-005) and [`MP2-EQ-004`](#mp2-eq-004) with the integrals and
denominators [`MP2-EQ-002`](#mp2-eq-002) of these orbitals and energies. The sums over $i$ are active.

<a id="mp2-eq-014"></a>
**Equation `MP2-EQ-014`**

$$
E_{\mathrm{corr}}=E^{(2)}=E_{\mathrm S}+E_{\mathrm{SS}}+E_{\mathrm{OS}},\qquad E_{\mathrm{MP2}}=E_{\mathrm{HF}}+E_{\mathrm{corr}} .
$$

- **Gaps.** For each spin with occupied and virtual orbitals the lowest virtual semicanonical energy must exceed the highest occupied one. Then every
  component is zero or negative. Neither convergence nor stability of the ROHF solution implies this.
- **Closed shell.** If the open class is empty and the determinant is stationary, $f_{IA}=0$ and the energy is that of RHF, [`MP2-EQ-006`](#mp2-eq-006). Away from a stationary
  point the equations above keep the singles. A closed shell given as ROHF is computed with them.
- **Singles without doubles.** No possible double does not imply a zero energy: one active alpha electron can still have $f_{IA}\ne0$ when a core is frozen.
- **Spin.** The first-order function is in general not a spin eigenfunction ([`MP2-EQ-121`](../../derivations/mp2/mp2.md#mp2-eq-121)). This is no spin-adapted theory.
- **Coupled cluster.** With the same reference and core this is the second order of the [CCSD equations](../cc/cc.md) on the ROHF determinant. The correlation energy of the first iteration differs from it by $X$, which can vanish
  ([`MP2-EQ-119`](../../derivations/mp2/mp2.md#mp2-eq-119)).

<a id="rohf-symmetry"></a>
**Symmetry of the singles.** The mask [`MP2-EQ-008`](#mp2-eq-008) applies to the doubles with the species of the semicanonical orbitals. $f^{\sigma}$ is totally symmetric. Therefore $f_{ia}^{\sigma}=0$ if $i$ and $a$ belong to **inequivalent real species**. Inside one species:

- *Ordinary species*, irreducible also over the complex numbers, all copies in the same real matrices: $f_{ia}^{\sigma}=0$ for different rows, and equal values for all rows of two copies.
- *Conjugate pair* as one real species with two rows: the block between an occupied copy and a virtual one has the form [`SYM-EQ-110`](../../derivations/symmetry/point-groups.md#sym-eq-110),
  $x\begin{pmatrix}1&0\\0&1\end{pmatrix}+y\begin{pmatrix}0&-1\\1&0\end{pmatrix}$ with real $x,y$. Elements between different rows are then **allowed**. The semicanonical step does not remove them: it diagonalizes the occupied and the virtual block and leaves the rotation inside the two rows of each copy open, so that for two copies only $x^2+y^2$ is fixed.

A selection of singles by equal rows would in general give a wrong energy for a conjugate pair.
