# MahoQC Mathematical Notation

**Status: normative.** This document defines the notation for all future MahoQC mathematical documentation and implementation. A future document or implementation MUST follow these conventions unless the notation is deliberately revised and the revision is documented.

The definitions below are written independently for MahoQC. They reserve notation without implementing any quantum chemistry functionality.

The symbols for orbitals, two-electron integrals, and the closed-shell density matrix follow [Loos (2026)](../references/bibliography.md#loos-2026). Where that text reuses one symbol for several quantities, MahoQC keeps distinct symbols; the differences are listed in [Relation to the source notation](#relation-to-the-source-notation).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`NOT-EQ-001`](#not-eq-001) | Atomic units | [`NOT-EQ-001`](#not-eq-001) |
| [`NOT-EQ-002`](#not-eq-002) | Nuclear labels | [`NOT-EQ-002`](#not-eq-002) |
| [`NOT-EQ-003`](#not-eq-003) | Spin-space coordinate | [`NOT-EQ-003`](#not-eq-003) |
| [`NOT-EQ-004`](#not-eq-004) | Spin labels | [`NOT-EQ-004`](#not-eq-004) |
| [`NOT-EQ-005`](#not-eq-005) | AO-to-MO expansion | [`NOT-EQ-005`](#not-eq-005) |
| [`NOT-EQ-006`](#not-eq-006) | Spin orbital | [`NOT-EQ-006`](#not-eq-006) |
| [`NOT-EQ-007`](#not-eq-007) | Chemists' two-electron integral | [`NOT-EQ-007`](#not-eq-007) |
| [`NOT-EQ-008`](#not-eq-008) | Fermion anticommutation relation | [`NOT-EQ-008`](#not-eq-008) |
| [`NOT-EQ-009`](#not-eq-009) | One-particle reduced density matrix | [`NOT-EQ-009`](#not-eq-009) |
| [`NOT-EQ-010`](#not-eq-010) | Two-particle reduced density matrix | [`NOT-EQ-010`](#not-eq-010) |
| [`NOT-EQ-011`](#not-eq-011) | k-particle reduced density matrix | [`NOT-EQ-011`](#not-eq-011) |
| [`NOT-EQ-012`](#not-eq-012) | Trace of the one-particle reduced density matrix | [`NOT-EQ-012`](#not-eq-012) |
| [`NOT-EQ-013`](#not-eq-013) | Explicit summation | [`NOT-EQ-013`](#not-eq-013) |
| [`NOT-EQ-014`](#not-eq-014) | Physicists' two-electron integral | [`NOT-EQ-014`](#not-eq-014) |
| [`NOT-EQ-015`](#not-eq-015) | Antisymmetrized two-electron integral | [`NOT-EQ-015`](#not-eq-015) |
| [`NOT-EQ-016`](#not-eq-016) | Physicists' and chemists' notation | [`NOT-EQ-016`](#not-eq-016) |
| [`NOT-EQ-017`](#not-eq-017) | Closed-shell density matrix | [`NOT-EQ-017`](#not-eq-017) |
| [`NOT-EQ-018`](#not-eq-018) | Trace of the closed-shell density matrix | [`NOT-EQ-018`](#not-eq-018) |

## Units

Atomic units are the default unless a formulation explicitly states otherwise:

<a id="not-eq-001"></a>
**Equation `NOT-EQ-001`**

$$
\hbar = m_e = e = 4\pi\epsilon_0 = 1.
$$

An exception MUST state its units explicitly. A formulation MUST NOT silently mix bohr, angstrom, hartree, electron volt, or other unit systems. Input and output units are specified in [`units-and-constants.md`](../design/units-and-constants.md).

## Coordinates and particle labels

Nuclei are labeled with uppercase Latin letters:

<a id="not-eq-002"></a>
**Equation `NOT-EQ-002`**

$$
A, B, C, \ldots
$$

The position of nucleus $A$ is $\mathbf R_A$, and its nuclear charge is $Z_A$. When an explicitly numbered electron coordinate is required, use $\mathbf r_i$. A spin-space coordinate is

<a id="not-eq-003"></a>
**Equation `NOT-EQ-003`**

$$
x = (\mathbf r,\omega).
$$

Spin labels are $\sigma$ and $\tau$, with

<a id="not-eq-004"></a>
**Equation `NOT-EQ-004`**

$$
\sigma,\tau \in \{\alpha,\beta\}.
$$

Nuclear labels MUST NOT be overloaded for spin-orbital indices.

<a id="molecular-system"></a>
## Molecular system

The following symbols describe a molecular system. Their normative definitions are in [`molecular-system.md`](system/molecular-system.md).

| Symbol | Meaning |
| --- | --- |
| $N_{\mathrm{nuc}}$ | Number of nuclei; nuclei are labelled $A = 1, \ldots, N_{\mathrm{nuc}}$ in the order of the input |
| $\mathbf R_A = (R_{A,x}, R_{A,y}, R_{A,z})$ | Position of nucleus $A$, in bohr |
| $Z_A$ | Charge of nucleus $A$ in units of the elementary charge; for a point nucleus it is the atomic number |
| $R_{AB}$ | Distance $\lVert \mathbf R_A - \mathbf R_B \rVert$ between nuclei $A$ and $B$, in bohr |
| $E_{\mathrm{nuc}}$ | Nuclear repulsion energy, in hartree |
| $\mathcal Q$ | Total charge of the system in units of the elementary charge, an integer |
| $\mathcal M$ | Spin multiplicity, a positive integer |
| $\mathcal S$ | Total spin quantum number, $\mathcal M = 2\mathcal S + 1$ |
| $\mathcal M_S$ | Spin projection quantum number |
| $\hat{\mathcal S}^2$, $\hat{\mathcal S}_z$ | Operators of the square of the total spin and of its projection on the quantization axis |
| $N_{\alpha}$, $N_{\beta}$ | Numbers of electrons with spin $\alpha$ and $\beta$ |

The component subscripts $x$, $y$, $z$ of $\mathbf R_A$ are written after a comma, so that $R_{A,x}$ cannot be read as a quantity with the two labels $A$ and $x$, such as a distance $R_{AB}$. The total charge and the multiplicity are written in calligraphic letters because $Q$ is a combined spin-orbital index and because Loos (2026) uses $M$ for the number of nuclei and $M_A$ for the mass of nucleus $A$. The total spin, its projection, and the spin operators are calligraphic for the same reason: plain $S$ is a combined spin-orbital index and $S_{\mu\nu}$ is the overlap matrix, so plain $S$ is never a spin quantum number. In $\mathcal M_S$ the subscript $S$ is part of the name of the projection quantum number and not an index; $\mathcal M_S$ is distinct from the multiplicity $\mathcal M$, which carries no subscript.

Mathematical documents number nuclei from 1. Implementation and the location paths of input documents number atoms from 0; atom $A$ of a formula is the atom at position $A - 1$ of the input.

## AO and MO indices

Greek indices $\mu,\nu,\lambda,\kappa$ are reserved for atomic-orbital or one-particle basis-function indices. An AO basis function is $\phi_{\mu}(\mathbf r)$. The number of spatial basis functions is $K$, and the number of electrons is $N$.

The lowercase Latin indices $p,q,r,s$ denote general spatial molecular orbitals, with spatial orbital $\psi_{p}(\mathbf r)$. The indices $i,j,k,l$ denote occupied spatial molecular orbitals, while $a,b,c,d$ denote virtual spatial molecular orbitals.

These index classes MUST NOT be used interchangeably without an explicit explanation in the surrounding formulation.

## MO coefficients

The AO-to-MO transformation is defined by

<a id="not-eq-005"></a>
**Equation `NOT-EQ-005`**

$$
\psi_{p}(\mathbf r)
\equiv
\sum_{\mu} \phi_{\mu}(\mathbf r) C_{\mu p}.
$$

Thus, `C[mu,p]` means AO row $\mu$, MO column $p$. Implementations MUST preserve this orientation.

## Spin orbitals

A spin orbital is represented as

<a id="not-eq-006"></a>
**Equation `NOT-EQ-006`**

$$
\chi_{p\sigma}(x)
\equiv
\psi_{p}(\mathbf r)\sigma(\omega).
$$

Here $\sigma(\omega)$ is the spin function, either $\alpha(\omega)$ or $\beta(\omega)$. When a single combined spin-orbital index is useful, use uppercase Latin letters $P,Q,R,S$. A combined index represents both a spatial-orbital label and a spin label, and the spin orbital is then written $\chi_{P}(x)$. It is not a nuclear label and MUST NOT be interpreted as one.

## Matrix notation

The following matrix names are reserved:

- $S_{\mu\nu}$ is the AO overlap matrix.
- $h_{\mu\nu}$ is the one-electron core Hamiltonian matrix when that object is introduced.
- $F_{\mu\nu}$ is a Fock matrix when applicable.
- $P_{\mu\nu}$ is an SCF one-particle density matrix; see [Closed-shell density matrix](#closed-shell-density-matrix).

The symbols $\gamma$ and $\Gamma$ are reserved for reduced density matrices and MUST NOT be used casually for unrelated quantities. Hermitian conjugation is $A^\dagger$, complex conjugation is $z^{\ast}$, and transpose is $A^T$. Matrices MUST NOT be assumed real unless the relevant formulation explicitly restricts the problem to the real case.

The uppercase combined-index convention and the density-matrix symbol $P_{\mu\nu}$ are distinguished by context and by their subscripts: a standalone uppercase $P$ is a combined index, while $P_{\mu\nu}$ is the reserved density matrix.

## Summation convention

MahoQC documentation MUST NOT assume Einstein summation by default. Sums SHOULD be written explicitly, for example

<a id="not-eq-013"></a>
**Equation `NOT-EQ-013`**

$$
\sum_\mu
$$

rather than being inferred from repeated indices. If a local document uses implicit summation, it MUST state that convention explicitly before using it.

## Spatial two-electron integrals

Unless explicitly stated otherwise, parenthesized spatial two-electron integrals in MahoQC use **chemist's notation**:

<a id="not-eq-007"></a>
**Equation `NOT-EQ-007`**

$$ (\mu\nu|\lambda\kappa) \equiv \iint \phi_{\mu}^{\ast}(\mathbf r_1)\phi_{\nu}(\mathbf r_1)\frac{1}{r_{12}}\phi_{\lambda}^{\ast}(\mathbf r_2)\phi_{\kappa}(\mathbf r_2) \mathrm{d}\mathbf r_1 \mathrm{d}\mathbf r_2. $$

> Unless explicitly stated otherwise, parenthesized spatial two-electron integrals in MahoQC use chemist's notation.

MahoQC documentation MUST NOT silently switch between chemist's and physicist's index ordering. If another convention is introduced, the conversion MUST be written explicitly.

## Physicists' and antisymmetrized integrals

Angle brackets denote two-electron integrals in **physicists' notation**. Over spin orbitals,

<a id="not-eq-014"></a>
**Equation `NOT-EQ-014`**

$$ \langle PQ|RS\rangle \equiv \iint \chi_{P}^{\ast}(x_1)\chi_{Q}^{\ast}(x_2)\frac{1}{r_{12}}\chi_{R}(x_1)\chi_{S}(x_2) \mathrm{d}x_1 \mathrm{d}x_2. $$

Electron 1 carries the first and third labels, and electron 2 carries the second and fourth. Integration over $x$ includes the spin coordinate. The antisymmetrized integral is

<a id="not-eq-015"></a>
**Equation `NOT-EQ-015`**

$$ \langle PQ \Vert RS\rangle \equiv \langle PQ|RS\rangle - \langle PQ|SR\rangle. $$

The same bracket conventions apply to spatial orbitals, with integration over $\mathbf r$ only. Physicists' and chemists' notation then differ by a permutation of labels:

<a id="not-eq-016"></a>
**Equation `NOT-EQ-016`**

$$ \langle pq|rs\rangle = (pr|qs). $$

A double-bar integral MUST NOT be used with a different ordering unless the conversion is written explicitly.

<a id="closed-shell-density-matrix"></a>
## Closed-shell density matrix

For a closed-shell determinant with $N/2$ doubly occupied spatial orbitals, the AO density matrix is summed over spin:

<a id="not-eq-017"></a>
**Equation `NOT-EQ-017`**

$$ P_{\mu\nu} \equiv 2\sum_{i=1}^{N/2} C_{\mu i} C_{\nu i}^{\ast}. $$

With this normalization the density matrix counts electrons:

<a id="not-eq-018"></a>
**Equation `NOT-EQ-018`**

$$ \sum_{\mu}\sum_{\nu} P_{\mu\nu} S_{\nu\mu} = N. $$

Density matrices for other determinants, such as separate spin densities, MUST state their normalization where they are introduced.

## Creation and annihilation operators

The operator $a_P^\dagger$ creates a fermion in spin orbital $P$, and $a_P$ annihilates one. They obey the standard anticommutation relation

<a id="not-eq-008"></a>
**Equation `NOT-EQ-008`**

$$
\{a_P,a_Q^\dagger\} = \delta_{PQ}.
$$

These definitions reserve notation for future second-quantized formulations. No second-quantized functionality is implemented yet.

## Reduced density matrices

The one-particle reduced density matrix (1-RDM) is defined using the unnormalized quantum-chemistry convention as

<a id="not-eq-009"></a>
**Equation `NOT-EQ-009`**

$$
\gamma^P_Q
\equiv
\langle\Psi|a_P^\dagger a_Q|\Psi\rangle.
$$

The two-particle reduced density matrix (2-RDM) is

<a id="not-eq-010"></a>
**Equation `NOT-EQ-010`**

$$
\Gamma^{PQ}_{RS}
\equiv
\langle\Psi|
a_P^\dagger
a_Q^\dagger
a_S
a_R
|\Psi\rangle.
$$

Creation-side labels appear as upper indices and annihilation-side labels as lower indices. The operator ordering is authoritative: creation operators appear in upper-index order and annihilation operators appear in reversed lower-index order.

For the general $k$-particle RDM, use

<a id="not-eq-011"></a>
**Equation `NOT-EQ-011`**

$$
{}^{(k)}\Gamma^{P_1\cdots P_k}_{Q_1\cdots Q_k}
\equiv
\langle\Psi|
a_{P_1}^\dagger\cdots a_{P_k}^\dagger
a_{Q_k}\cdots a_{Q_1}
|\Psi\rangle.
$$

This is the unnormalized quantum-chemistry convention. For an $N$-electron state, the one-particle RDM therefore satisfies

<a id="not-eq-012"></a>
**Equation `NOT-EQ-012`**

$$
\operatorname{Tr}(\gamma) = N.
$$

Future 2-RDM, 3-RDM, and 4-RDM work MUST retain this operator ordering and normalization unless a formulation explicitly introduces and names a different convention.

## Equality symbols

Use $=$ for equality or assignment in context, $\equiv$ for an explicit definition, and $\approx$ for a numerical approximation. An approximate-equality symbol MUST NOT replace an exact mathematical identity.

<a id="relation-to-the-source-notation"></a>
## Relation to the source notation

MahoQC follows [Loos (2026)](../references/bibliography.md#loos-2026) for $\phi_{\mu}$, $\psi_{p}$, $\chi_{P}$, $C_{\mu p}$, the bracket notations, and the closed-shell density matrix. It differs in the following points, because MahoQC notation must stay unambiguous across all modules.

| Quantity | MahoQC | Source |
| --- | --- | --- |
| Fourth AO index | $\kappa$ | $\sigma$, which MahoQC reserves for spin |
| Spin-orbital index | Uppercase $P,Q,R,S$ | Lowercase $p,q,r,s$, specified locally |
| Core Hamiltonian matrix | $h_{\mu\nu}$ | $H_{\mu\nu}$ |
| Number of nuclei | $N_{\mathrm{nuc}}$ | $M$; MahoQC writes $\mathcal M$ for the multiplicity |
| Total spin and its projection | $\mathcal S$, $\mathcal M_S$ | $S$, $M_S$; MahoQC uses plain $S$ as a spin-orbital index |
| Spin operators | $\hat{\mathcal S}^2$, $\hat{\mathcal S}_z$ | $\hat S^2$, $\hat S_z$ |

## Revision history

- 2026-12-08: section [Molecular system](#molecular-system) added for milestone M1. Total spin $\mathcal S$, its projection $\mathcal M_S$, and the spin operators $\hat{\mathcal S}^2$, $\hat{\mathcal S}_z$ are calligraphic (owner decision of 2026-12-08), so that plain $S$ keeps its single meaning as a spin-orbital index. Rows for the number of nuclei, the total spin, and the spin operators added to [Relation to the source notation](#relation-to-the-source-notation). No equation ID was added or changed.
- 2026-12-07: orbital symbols changed to $\phi_{\mu}$ (AO), $\psi_{p}$ (spatial MO), and $\chi_{P}$ (spin orbital), previously $\chi_{\mu}$, $\phi_{p}$, and $\psi_{p\sigma}$. The spin function is written $\sigma(\omega)$. Equations [`NOT-EQ-014`](#not-eq-014) to [`NOT-EQ-018`](#not-eq-018) added. The meaning of existing equation IDs is unchanged.
