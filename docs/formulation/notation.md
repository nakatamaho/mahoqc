# MahoQC Mathematical Notation

**Status: normative.** This document defines the notation for all future MahoQC mathematical documentation and implementation. A future document or implementation MUST follow these conventions unless the notation is deliberately revised and the revision is documented.

The definitions below are written independently for MahoQC. They reserve notation without implementing any quantum chemistry functionality.

## Units

Atomic units are the default unless a formulation explicitly states otherwise:

<a id="not-eq-001"></a>
**Equation `NOT-EQ-001`**

$$
\hbar = m_e = e = 4\pi\epsilon_0 = 1.
$$

An exception MUST state its units explicitly. A formulation MUST NOT silently mix bohr, angstrom, hartree, electron volt, or other unit systems. Input and output unit policy will be defined by a later specification.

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

## AO and MO indices

Greek indices $\mu,\nu,\lambda,\kappa$ are reserved for atomic-orbital or one-particle basis-function indices. An AO basis function is $\chi_\mu(\mathbf r)$.

The lowercase Latin indices $p,q,r,s$ denote general spatial molecular orbitals, with spatial orbital $\phi_p(\mathbf r)$. The indices $i,j,k,l$ denote occupied spatial molecular orbitals, while $a,b,c,d$ denote virtual spatial molecular orbitals.

These index classes MUST NOT be used interchangeably without an explicit explanation in the surrounding formulation.

## MO coefficients

The AO-to-MO transformation is defined by

<a id="not-eq-005"></a>
**Equation `NOT-EQ-005`**

$$
\phi_p(\mathbf r)
\equiv
\sum_\mu \chi_\mu(\mathbf r) C_{\mu p}.
$$

Thus, `C[mu,p]` means AO row $\mu$, MO column $p$. Implementations MUST preserve this orientation.

## Spin orbitals

A spin orbital is represented as

<a id="not-eq-006"></a>
**Equation `NOT-EQ-006`**

$$
\psi_{p\sigma}(x)
\equiv
\phi_p(\mathbf r)\omega_\sigma.
$$

When a single combined spin-orbital index is useful, use uppercase Latin letters $P,Q,R,S$. A combined index represents both a spatial-orbital label and a spin label. It is not a nuclear label and MUST NOT be interpreted as one.

## Matrix notation

The following matrix names are reserved:

- $S_{\mu\nu}$ is the AO overlap matrix.
- $h_{\mu\nu}$ is the one-electron core Hamiltonian matrix when that object is introduced.
- $F_{\mu\nu}$ is a Fock matrix when applicable.
- $P_{\mu\nu}$ is an SCF one-particle density matrix.

The symbols $\gamma$ and $\Gamma$ are reserved for reduced density matrices and MUST NOT be used casually for unrelated quantities. Hermitian conjugation is $A^\dagger$, complex conjugation is $z^*$, and transpose is $A^T$. Matrices MUST NOT be assumed real unless the relevant formulation explicitly restricts the problem to the real case.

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

$$ (\mu\nu|\lambda\kappa) \equiv \iint \chi_{\mu}^{\ast}(\mathbf r_1)\chi_{\nu}(\mathbf r_1)\frac{1}{r_{12}}\chi_{\lambda}^{\ast}(\mathbf r_2)\chi_{\kappa}(\mathbf r_2) \mathrm{d}\mathbf r_1 \mathrm{d}\mathbf r_2. $$

> Unless explicitly stated otherwise, parenthesized spatial two-electron integrals in MahoQC use chemist's notation.

MahoQC documentation MUST NOT silently switch between chemist's and physicist's index ordering. If another convention is introduced, the conversion MUST be written explicitly.

## Antisymmetrized integrals

For spin-orbital expressions, $\langle PQ \Vert RS\rangle$ is reserved for antisymmetrized two-electron integrals. The ordering MUST be defined when the notation is first used in a formulation; a double-bar integral MUST NOT appear without that definition.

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
