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

<a id="gaussian-basis-functions-and-integrals"></a>
## Gaussian basis functions and molecular integrals

The following symbols are used by the formulations of milestone M2: [`gaussian-basis.md`](basis/gaussian-basis.md), [`molecular-integrals.md`](integrals/molecular-integrals.md), and [`boys-function.md`](integrals/boys-function.md). All quantities are in atomic units: exponents in $\mathrm{bohr}^{-2}$, positions in bohr.

| Symbol | Meaning |
| --- | --- |
| $\ell$ | Angular momentum of a shell: the degree of its polynomial factor, $\ell \ge 0$ |
| $m$ | Index of a real solid harmonic within a shell, $-\ell \le m \le \ell$ |
| $\mathbf a = (a_x, a_y, a_z)$ | Cartesian power triple of a primitive Gaussian, nonnegative integers with $a_x + a_y + a_z = \ell$; $\mathbf b$, $\mathbf c$, $\mathbf d$ are the triples of the second, third, and fourth Gaussian of an integral |
| $\xi_a$, $\xi_b$, $\xi_c$, $\xi_d$ | Exponents of the primitive Gaussians labelled $a$, $b$, $c$, $d$; positive |
| $\mathbf R_a$, $\mathbf R_b$, $\mathbf R_c$, $\mathbf R_d$ | Centers of the primitive Gaussians labelled $a$, $b$, $c$, $d$ |
| $\mathcal A_{\ell}$ | Set of the Cartesian power triples of total degree $\ell$, the Cartesian components of a shell |
| $G_{\mathbf a}(\mathbf r; \xi, \mathbf R)$ | Unnormalized primitive Cartesian Gaussian with power triple $\mathbf a$, exponent $\xi$, and center $\mathbf R$ |
| $G_a$, $G_b$, $G_c$, $G_d$; $G^{x}_{a}$ | The primitive Gaussians labelled $a$, $b$, $c$, $d$ in an integral; the $x$ factor of $G_a$ |
| $N_{\mathrm{prim}}$, $N_{\mathrm{prim},\mu}$ | Number of primitives of a shell; of the shell of basis function $\mu$ |
| $g$, $g'$; $g_1, \ldots, g_4$ | Primitive indices within a contraction, from 1 to $N_{\mathrm{prim}}$ |
| $\xi_g$, $D_g$ | Exponent and contraction coefficient of primitive $g$; $D_g$ refers to normalized primitives |
| $\mathcal N_{\ell}(\xi)$ | Normalization constant of a primitive of angular momentum $\ell$ and exponent $\xi$ |
| $\mathcal N^{\mathrm c}$ | Normalization constant of a contracted function |
| $\mathcal C_{\mathbf a}$ | Normalization factor of the Cartesian component $\mathbf a$ relative to $x^{\ell}$ |
| $\mathsf S_{\ell m}(\mathbf r)$ | Real solid harmonic |
| $\mathsf S^{\ell m}_{\mathbf a}$ | Coefficient of the monomial $x^{a_x} y^{a_y} z^{a_z}$ in $\mathsf S_{\ell m}$ |
| $\mathcal N^{\mathrm S}_{\ell m}$ | Normalization constant of the real solid harmonic $\mathsf S_{\ell m}$ |
| $\mathsf U^{(\ell)}_{\mathbf a m}$ | Matrix from Cartesian to real-solid-harmonic functions of a shell |
| $\zeta$, $\eta$ | Total exponents of the bra pair, $\xi_a + \xi_b$, and of the ket pair, $\xi_c + \xi_d$ |
| $\xi_{ab}$ | Reduced exponent of a pair, $\xi_a \xi_b / \zeta$ |
| $\vartheta$ | Reduced exponent of two pairs, $\zeta \eta / (\zeta + \eta)$ |
| $\mathbf P$, $\mathbf Q$ | Centers of the Gaussian products of the bra and of the ket pair; positions, not a density matrix or a combined index |
| $\Xi_{ab}$, $\Xi^{x}_{ab}$ | Prefactor of the Gaussian product of $a$ and $b$; its factor for the $x$ direction |
| $X_{Pa}$, $X_{ab}$, $X_{PC}$, $X_{PQ}$ | $x$ components of $\mathbf P - \mathbf R_a$, $\mathbf R_a - \mathbf R_b$, $\mathbf P - \mathbf R_C$, $\mathbf P - \mathbf Q$; $Y$ and $Z$ likewise for $y$ and $z$ |
| $\Lambda_{t}$, $\Lambda_{tuv}$ | Hermite Gaussians |
| $t$, $u$, $v$ and $t'$, $u'$, $v'$ | Hermite indices of the bra and of the ket pair, nonnegative integers |
| $E^{a_x b_x}_{t}$ | Coefficient of the expansion of a one-dimensional Gaussian product in Hermite Gaussians |
| $\varpi$ | Exponent of a Hermite Coulomb integral: $\zeta$ for nuclear attraction, $\vartheta$ for electron repulsion |
| $\mathcal R^{(n)}_{tuv}$ | Hermite Coulomb integral of order $n$ |
| $L$ | Sum of the angular momenta of the Gaussians of an integral; the highest order of the Boys function it needs |
| $F_n(w)$ | Boys function of integer order $n \ge 0$ and argument $w \ge 0$ |
| $f_{n,k}(w)$ | Terms of the convergent series of $F_n$ |
| $\mathcal L_n(w)$ | Leading term of $F_n$ for large $w$ |
| $c_{n,k}(w)$, $J$, $\rho_{n,J}(w)$ | Coefficients of the asymptotic expansion of $F_n$, its number of terms, and its remainder |
| $r_j(w)$ | Bound of the remainder $\rho_{n,n+j}$ relative to $\mathcal L_n$ |
| $T_{\mu\nu}$, $V_{\mu\nu}$ | Kinetic-energy and nuclear-attraction matrices over AOs |

In these formulations the bold letters $\mathbf a$, $\mathbf b$, $\mathbf c$, $\mathbf d$ and the subscripts $a$, $b$, $c$, $d$ label Gaussians, as in [Loos (2026)](../references/bibliography.md#loos-2026); they are not virtual-orbital indices, and no formula of these topics contains an MO index. A lower-case subscript names a Gaussian ($\mathbf R_c$, the center of Gaussian $c$), an upper-case subscript a nucleus ($\mathbf R_C$, the position of nucleus $C$). Within the derivations of the solid harmonics, $t$, $u$, and $k$ are summation indices, and in the Boys-function documents $i$, $j$, and $k$ are summation and truncation indices; they are declared where they are used. Integration variables, such as $s$, $q$, and $u$ in the Boys-function derivations, are bound to their integral and declared with it; they are not Hermite indices. The Boys function $F_n(w)$, with an integer order and a real argument, is distinct from the Fock matrix $F_{\mu\nu}$ of [Matrix notation](#matrix-notation), which carries two AO indices. The Gaussian-product prefactor is $\Xi_{ab}$ and not $K$, because $K$ is the number of basis functions; the primitive count is $N_{\mathrm{prim}}$ and not $G$, because $G$ is the primitive Gaussian itself. The design and verification documents of M2 write the unit roundoff $2^{-p}$ of a $p$-bit type as $\varepsilon_p$, because $u$ is a Hermite index.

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

<a id="matrix-notation"></a>
## Matrix notation

The following matrix names are reserved:

- $S_{\mu\nu}$ is the AO overlap matrix.
- $h_{\mu\nu}$ is the one-electron core Hamiltonian matrix when that object is introduced.
- $F_{\mu\nu}$ is a Fock matrix when applicable.
- $P_{\mu\nu}$ is the spin-summed SCF AO density matrix; the [paired closed-shell formula](#closed-shell-density-matrix) is a special case.

The symbols $\gamma$ and $\Gamma$ are reserved for reduced density matrices and MUST NOT be used casually for unrelated quantities. Hermitian conjugation is $A^\dagger$, complex conjugation is $z^{\ast}$, and transpose is $A^T$. Matrices MUST NOT be assumed real unless the relevant formulation explicitly restricts the problem to the real case.

The role distinguishes the two uses of $P$: in an orbital label or a sum over spin orbitals it is a combined index; in a matrix expression it denotes the spin-summed AO density, written $P_{\mu\nu}$ when indexed by AOs.

<a id="self-consistent-field-proposed-extensions"></a>
## Self-consistent field

The M3 SCF notation was approved by the owner on 2026-12-11.
For M3, superscript $\sigma$ on $C^{\sigma}$, $P^{\sigma}$ or $F^{\sigma}$ labels
a spin block in UHF or ROHF. The RHF two-electron contribution to the
Fock matrix is $G$ in SCF matrix expressions, not a primitive Gaussian.
$P_{\mathrm c}$ and $P_{\mathrm o}$ denote *unit-occupation* closed and open
subspace densities, not electron-count-weighted shell densities. Subscripts
$\mathrm c,\mathrm o,\mathrm v$ on MO matrices refer to closed, open and
virtual blocks. $\mathcal J[A]$ and $\mathcal K[A]$ are Coulomb and exchange
maps on a trial density $A$ (not a nuclear label in this context).
$F_{\mathrm R}$ is the single Roothaan open-shell operator. $X$ is the
rectangular canonical orthogonalizer and $K_{\mathrm r}$ its retained rank.
A tilde denotes retained orthonormal coordinates. Use $u,v$ for retained
coordinate rows and columns, not MO indices $p,q$ or Hermite indices.
$D$ denotes the density
paired with a particular Fock matrix in a commutator; it is not necessarily
the spin sum. $\mathcal E$ denotes a commutator residual and $\epsilon_p$
an orbital energy, distinct from the type epsilon $\epsilon_{\mathrm{mach}}$.

## Point-group symmetry (proposed)

In M4, $g,h'$ denote elements of a spatial group $\mathcal G$, not primitive
indices. $Q_g$ is its active Cartesian matrix, $\pi_g$ its permutation of
nuclei and $T_g$ its AO coefficient action (not the kinetic matrix $T$).
$D^{[t]}(g)$ denotes a representation with label $t$, dimension $d_t$ and
character $\chi^{[t]}(g)$, not an SCF density or spin orbital. Use $b,c$
for representation rows and $j,k$ for equivalent copies in representation
formulas, not MO indices. $\mathrm i$ denotes the imaginary unit. In axial
coordinates $|m|$ denotes angular frequency, including for Cartesian shells.
Use $\ell$ for atomic harmonic degree, $p_{\mathrm{inv}}$ for inversion parity
(not an MO index), $Y$ for centered coordinates and $s_{\mathrm{disp,max}}$
for maximum site displacement. In numerical discussions spacing at one is
$e=2^{1-p}$, twice unit roundoff $\varepsilon_p=2^{-p}$ for p bits.

<a id="nuclear-derivatives-optimization-and-frequencies-proposed"></a>
## Nuclear derivatives, optimization and frequencies (proposed)

M5 adds the following symbols; no equation is added to this document.

| Symbol | Meaning |
| --- | --- |
| $\iota$ | Cartesian direction $x$, $y$ or $z$ of a nuclear coordinate; $\mathbf 1_{\iota}$ raises power or Hermite index $\iota$ by one |
| $A_{\mu}$ | Nucleus carrying the shell of basis function $\phi_{\mu}$ |
| $O^{(A\iota)}$ | Derivative $\partial O/\partial R_{A,\iota}$ of a position-dependent matrix or integral |
| $\phi^{[\iota]}_{\mu}$ | Basis function with every primitive replaced by its center derivative |
| $\mathbf g_A$, $g_{A\iota}$ | Energy gradient of nucleus $A$ and its components, in hartree per bohr |
| $\Omega$ | Energy-weighted AO density; not the ROHF weighted density $W$ |
| $\mathbf u_j$, $s_j$ | Overlap eigenvectors and eigenvalues; $j$ retained, $j'$ dropped |
| $\mathsf r$, $\mathsf g$, $\mathsf p$, $\mathsf s$, $\mathsf y$ | Stacked nuclear coordinates, gradient, trust-region step, accepted step and gradient change, in $\mathbb R^{3N_{\mathrm{nuc}}}$ |
| $\mathsf B$, $\mathsf H$, $\mathsf H_{\mathrm{mw}}$ | Hessian approximation, Cartesian Hessian, mass-weighted Hessian; not $B$ of ROHF or the DIIS Gram matrix $H$ |
| $\Pi$, $\Pi_{\mathrm{ext}}$, $\Pi_{\mathrm{sym}}$ | Projectors onto search subspace, translations and rotations, totally symmetric displacements |
| $\Pi_S$ | $S$-orthogonal projector $XX^{T}S$ onto the retained AO span |
| $\mathsf t_{\iota}$, $\mathsf w_{\iota}$ | Translation along and rotation about the axis $\mathbf e_{\iota}$; $[\mathbf e_{\iota}]_{\times}$ is the cross-product matrix of the axis |
| $\Delta$, $\rho$, $\eta$ | Trust radius, ratio of actual to predicted change, trust-region multiplier |
| $M_A$, $m_A$ | Mass assigned to nucleus $A$ (by default the neutral-atom mass of the most abundant isotope) in electron masses (as in Loos (2026)) and in unified atomic mass units |
| $\mathsf M$ | Diagonal matrix of masses, each $M_A$ three times |
| $\boldsymbol\ell_k$, $\theta_k$, $\omega_k$, $\tilde\nu_k$ | Normal mode, eigenvalue of the projected mass-weighted Hessian, angular frequency, wavenumber |

Sans-serif letters denote vectors and matrices over nuclear coordinates and
do not clash with the sans-serif solid-harmonic symbols
$\mathsf S_{\ell m}$ and $\mathsf U^{(\ell)}$, which carry their own
indices. The M5 symbols avoid the reserved letters: $\lambda$ and $\kappa$
remain AO indices only. The trust-region multiplier $\eta$ occurs only in
the optimization documents, where the ket exponent $\eta$ of the integral
topics never appears. The angular frequency $\omega_k$ always carries a
mode index and is distinct from the spin coordinate $\omega$ of
[`NOT-EQ-003`](#not-eq-003), which no M5 formula contains; rotations are
written with the axis vectors $\mathbf e_{\iota}$, not with a rotation
vector. $\Pi_S$ is distinct from the search projector $\Pi$.

<a id="mp2-notation"></a>
## Second-order Møller–Plesset theory (proposed)

M6 keeps $P,Q,R,S$ for combined spin orbitals (in an excitation, holes
$P,Q$ and particles $R,S$). In a spatial integral $i^{\sigma}$ means the
spatial part of orbital $i$ in spin set $\sigma$, with coefficients
$C^{\sigma}$ and energy $\epsilon_i^{\sigma}$; $i\sigma$ denotes the spin
orbital itself. $\mathcal O_{\sigma},\mathcal V_{\sigma}$ are active
occupied and virtual spatial index sets, with sizes $O_{\sigma},V_{\sigma}$.
$G_{iajb}^{\sigma\tau}$ is a transition-pair integral, not the two-index
RHF Fock contribution. $\Delta_{ijab}^{\sigma\tau}$ is the signed energy
denominator, not an optimization radius. $E_{\mathrm{SS}},E_{\mathrm{OS}}$
are same- and opposite-spin corrections. $z$ is a perturbation parameter,
$n$ a determinant label in state sums. Species labels $t_1,\ldots,t_4$
refer to whole M4 real species; $\xi_t$ denotes their real character, not
a Gaussian exponent. Use $B$ for the adapted AO coefficient frame in M6,
where the ROHF operator is absent.

<a id="ci-notation"></a>
## Configuration interaction

M7 adds the following symbols; no equation is added to this document. The
section was settled in review on 2026-12-19; the angular-momentum symbols
were added the same day for the owner decision on full-group labels.

| Symbol | Meaning |
| --- | --- |
| $\mathcal I$, $\mathcal A$ | Inactive (always doubly occupied, including a frozen core) and active orbital sets; $n_{\mathcal A}$ active orbitals, $N_{\mathcal A}$ active electrons, $N^{\mathcal A}_{\sigma}$ per spin |
| $\mathcal A_{\mathrm c}$, $\mathcal A_{\mathrm o}$, $\mathcal A_{\mathrm v}$ | Closed, open and virtual classes of the active orbitals of a restricted reference |
| $h_{\mathrm c}$, $n_{\mathrm o}$, $n_{\mathrm v}$, $L$ | Closed-class holes, open- and virtual-class electrons of a determinant, excitation level |
| $\hat E_{pq}$, $\hat E^{\sigma}_{pq}$ | Spin-summed and single-spin excitation operators |
| $I_{\sigma}$, $J_{\sigma}$ | Strings: ordered sets of occupied active orbitals of spin $\sigma$ |
| $\Theta$, $\Theta'$ | Determinants; $\Phi$ a configuration (spatial occupation list), $\mathcal F_{\Phi}(\mathcal M)$ its span at projection $\mathcal M$, $k_{\Phi}$ its open shells |
| $c_{I_{\alpha}I_{\beta}}$, $y_{I_{\alpha}I_{\beta}}$ | CI coefficients and the Hamiltonian action on them |
| $F^{\mathcal I}_{pq}$, $h^{\mathrm{eff}}_{pq}$, $E_{\mathrm{core}}$ | Inactive Fock matrix, effective one-body integrals, core energy |
| $\mathcal H$, $\Gamma$, $\Gamma_p$ | Abelian blocking group, its labels, the label of orbital $p$ |
| $\mathcal P_{\mathcal S}$, $d_{\mathcal S}$ | Spin projector and spin-resolved dimension |
| $\mathcal B$, $\theta_k$, $r_k$, $\bar H_{\Phi}$ | Subspace basis, Ritz values, residuals, spin-averaged diagonal |
| $\mathcal S_{\mathrm{ref}}$ | Total spin of the reference determinant (zero for RHF, half the open-shell count for ROHF) |
| $\mathcal L$, $\Lambda$ | Many-electron orbital angular-momentum quantum numbers: total $\mathcal L$ of an atom ($\mathcal L(\mathcal L+1)$ the eigenvalue of the squared total orbital angular momentum) and the axial $\Lambda\ge0$ of a linear molecule ($\Lambda^2$ the eigenvalue of the squared axial component) |
| $R_k(\theta)$, $\dot T_k$ | Rotation by the angle $\theta$ about frame axis $k\in\{x,y,z\}$ through the frame origin, and the derivative at $\theta=0$ of its M4 AO action |
| $A_k$, $\hat A_k$ | Real antisymmetric one-body rotation generator about axis $k$ over the active orbitals, and its spin-free many-electron operator |
| $a_{\mathrm l}$, $\ell_{\mathrm l}$ | Axial frequency and atomic harmonic degree of an M4 orbital level $\mathrm l$ |
| $\Gamma(R_k)$, $\tau_{\mathrm{ang}}$ | Abelian label of the rotation generator about axis $k$; acceptance tolerance of the angular-momentum values |

In CI documents $p,q,r,s$ are active orbitals and $i$ an inactive one; the
class sets carry the M3 subscripts c, o, v and differ from the M6 sets
$\mathcal O_{\sigma}$, $\mathcal V_{\sigma}$. Strings are written with a spin
subscript and are not the inactive set $\mathcal I$, the identity matrix or
a combined spin-orbital index. Determinants are $\Theta$ because $K$ is the
number of basis functions. The coefficient $c$ always carries two string
subscripts and is not a virtual index; $y$ replaces the customary sigma
because $\sigma$ is a spin label. $\theta_k$ always carries a root index and
is distinct from the M5 eigenvalues; $\mathcal B$ is calligraphic and differs
from the M6 adapted frame $B$. $\Gamma$ without indices is a representation
label, not the two-particle density matrix, which carries indices.

The plain $L$ is always the excitation level of a determinant and never an
angular momentum. The calligraphic $\mathcal L$ without subscript is the
atomic quantum number and differs from the Boys leading term $\mathcal L_n$
of M2, which always carries its subscript. The generator subscript $k$ is a
frame axis, not a root index; in CI documents where both occur the root is
written without an index. $A_k$ is the derivative at zero angle of the M4
retained action $A_g$ along the rotations about axis $k$ and differs from
the CIS matrices $A^{(1)}$, $A^{(3)}$, which carry a parenthesized
superscript, and from the active set $\mathcal A$. The level frequency
$a_{\mathrm l}$ is the M4 frequency $a=|m|$ of a level and always carries the
level subscript, unlike the alpha open-shell count $a$ of the spin-averaged
diagonal.

<a id="rdm-notation"></a>
## Reduced density matrices of CI wave functions

M8 adds the following symbols (accepted by the owner on 2026-12-23). The
definitions [`NOT-EQ-009`](#not-eq-009)–[`NOT-EQ-012`](#not-eq-012) are unchanged
and no equation is added here.

| Symbol | Meaning |
| --- | --- |
| $\mathbf P$, $\mathbf Q$ | Ordered tuples of $k$ spin orbitals; upper (creation) and lower (annihilation) |
| $\lvert\eta_{\mathbf Q}\rangle$ | Annihilation vector $a_{Q_k}\cdots a_{Q_1}\lvert\Psi\rangle$ |
| $k_{\sigma}$ | Number of indices of spin $\sigma$ in a tuple; $k_{\alpha}$ labels a spin block |
| $(A,B)$ | Canonical tuple: increasing alpha orbitals $A$, then increasing beta orbitals $B$ |
| $K_{\sigma}$, $\nu(K,A)$ | Intermediate string of $N_{\sigma}-k_{\sigma}$ electrons; its parity count with $A$ |
| $X_{K_{\alpha}K_{\beta},AB}$ | Coefficients of an annihilation vector, up to the sign common to a spin block in [`RDM-EQ-102`](../derivations/rdm/rdm.md#rdm-eq-102) |
| $\Psi^{0}$, $\Psi^{1}$; ${}^{(k)}\Gamma[\Psi^{0},\Psi^{1}]$ | Bra and ket state; transition density matrix |
| $\bar\gamma$, ${}^{(k)}\bar\Gamma$ | Spin-summed matrices over spatial indices |
| $n_i$, $v_{pi}$ | Natural occupation; component of an eigenvector of $\bar\gamma$, the conjugate of the orbital coefficient |
| $f_{PQ}$, $w^{PQ}_{RS}$ | One-body and antisymmetrized two-body integrals over spin orbitals |
| $\hat P_{\mathcal D}$ | Projector on the CI determinant space |
| $\hat O_{PQR}$, $\hat W_{PQR}$ | Cubic operators $a_Ra_Qa_P$ and $a_P^{\dagger}a_Ra_Q$ of the three-index conditions |
| $g$ | In [`RDM-EQ-023`](rdm/rdm.md#rdm-eq-023): distance of a Ritz value from the rest of the block spectrum |
| $\mathsf P$, $\mathsf Q$, $\mathsf G$, $\mathsf T^{(1)}$, $\mathsf T^{(2)}$, $\mathsf T^{(2\prime)}$, $Y$ | Condition matrices; border of the last |
| $\mathsf A$ | Signed sum over permutations of the subscripted indices, without a factor |
| $\operatorname{pos}$, $\ell$, $T_m$ | Packed positions; number of canonical tuples of block $m$ |

In RDM documents $N$ and $N_{\sigma}$ are active electron counts. A string
$K_{\sigma}$ always carries its spin, unlike the number of basis functions $K$;
$A$ and $B$ are index sets there, not nuclei or the adapted frame; $X$ with
these subscripts is not the orthogonalizer; $\eta$ with a tuple is not the
preconditioner guard $\eta_k$; $g$ in the sensitivity bound is not a primitive index. $\mathsf Q$ and $\mathsf P$ are matrices, while
$\mathbf Q$, $\mathbf P$ are tuples and $Q$, $P$ spin orbitals. $\Gamma$ carries
upper and lower indices, or a bar or bracketed states; without any it remains
an Abelian label, as does $\Gamma(\mathbf P)$, the product of the labels of a tuple.

<a id="cc-notation"></a>
## Coupled cluster

M9 adds the following symbols (reviewed, judged, revised and rechecked on 2026-12-24 by AI agents; accepted by the owner on 2026-12-24). They hold only in the CC documents. No equation is added here.

| Symbol | Meaning |
| --- | --- |
| $I,J,K,L$; $A,B,C,D$; $P,Q,R,S$ | Occupied, virtual and general spin orbitals in the spin-orbital sections |
| $M,N$ | Frozen occupied spin orbitals in frozen-core sums |
| $i,j,k,l$; $a,b,c,d$ | Occupied and virtual spatial orbitals; superscripts $\sigma,\tau$ give the spins, $\bar\sigma$ the opposite spin |
| $\hat T,\hat T_1,\hat T_2,\hat T_3$ | Cluster operator and its parts |
| $t_I^A$, $t_{IJ}^{AB}$, $t_{IJK}^{ABC}$ | Amplitudes; unlabelled spatial singles and doubles denote closed-shell singles and opposite-spin doubles unless spins are assigned locally |
| $\Omega_I^A$, $\Omega_{IJ}^{AB}$ | Residuals for arbitrary amplitudes |
| $\chi'_P$, $\chi''_P$; $X$, $Y$ | Dressed orbitals of creation and annihilation indices; their coefficient matrices |
| $\tilde h$, $\tilde f$, $\langle PQ\Vert RS\rangle^{\sim}$, $(pq\vert rs)^{\sim}$ | Quantities dressed by the singles |
| $D^{\sigma}$ | Nonsymmetric density of the dressed Fock matrix |
| $P(pq)$, $P(p/qr)$ | Signed sums over exchanges of indices, with the identity |
| $\mathcal F,\mathcal W,\mathcal M,\mathcal N,\mathcal L$; $\mathcal C,\mathcal D$ | Intermediates in spin orbitals and spin blocks; closed-shell ring intermediates |
| $\tau_{IJ}^{AB}$, $\tau_{ij}^{ab}$ | Doubles plus products of singles, antisymmetrized with spin orbitals, not antisymmetrized for the closed shell. A spin superscript $\tau$, or $\tau_r$, $\tau_E$ in the design, is something else |
| $u$, $\bar L$ | Closed-shell combinations of amplitudes and integrals |
| $\Lambda_{ij}^{ab}$; $\bar\Lambda_{\mu}$ | One summand before simultaneous pair symmetrization of the Fock and ring terms; multipliers of the CCSD equations |
| $\hat F_0$, $\hat V$, $\hat F_{\mathrm{ov}}$, $\hat F_{\mathrm{vo}}$, $\hat H_1$ | Diagonal Fock part; normal-ordered two-body operator alone; lowering and raising parts of $f$; whole perturbation, $\hat V$ plus the off-diagonal Fock parts |
| $\mathcal F_{\mu\nu}$ | With AO indices the Fock matrix of the nonsymmetric density; with orbital indices the intermediate above |
| $h^{\mathrm{fc}}$, $E_{\mathrm{fc}}$ | One-body operator, in general different for the two spins, and constant with the frozen core folded in |
| $n_{\mathrm{fc}}$ | Number of frozen spatial orbitals, the same for both spins |
| $\mathsf J$ | Jacobian of the residual |
| $\Delta$ | Occupied minus virtual orbital energies of an excitation; negative for a valid reference |
| $\mathcal T_1$; $N_{\mathrm{corr}}$ | Diagnostic from the closed-shell singles, not the operator $\hat T_1$; number of correlated electrons |
| $\mathcal P$; $g_{ijk}$ | Sum over the six simultaneous permutations of three pairs; weight of an ordered hole triple |
| $A_{ij}^{\nu\kappa}$, $B_{ij}^{\mu\lambda}$, $Q_{ij}(p,q)$ | Back-transformed pair, its contraction with the AO integrals, and the projected ladder |
| $p_{HP}$, $h_{HP}$, $u_{HP}$; $\mathsf A$, $\mathsf s$, $\mathsf c$ | Terms of the triples numerators for one choice of hole and particle; permutation sums in the spin sum |
| $\epsilon_P$ | Diagonal element $f_{PP}$, for the triples in semicanonical orbitals |
| $W,U$; $w,z,r$ | Triples numerators in spin orbitals; closed shell |
| $E_{\mathrm S},E_{\mathrm{SS}},E_{\mathrm{OS}}$, $E_{(\mathrm T)}$ | Parts of the CCSD correlation energy; triples energy |

In CC operator equations $\mu,\nu$ may label unique excitations in residual, multiplier and Jacobian expressions; they remain AO indices in coefficient and
AO contractions. Outside AO contractions $\lambda$ is the strength of the perturbation. In the design $K$ in $a_K$ is the inherited M4 dimension and $L$ the spectrum scale.
As orbital indices $A,B,C,D$ are not nuclei and $K,L$ are not dimensions; $R$ and $S$ are general spin orbitals,
unlike the virtual ones of the [M6 symbols](#mp2-notation), and $X$ is not the orthogonalizer. The operator $P(\cdot)$ always
has its arguments. $\Omega$ with amplitude indices is a residual. $\mathcal D$ is not the determinant space of M7 and M8.

<a id="m10-notation"></a>
## Second-order energy of an ROHF determinant (proposed)

M10, part A0, adds the following to the [M6 symbols](#mp2-notation). They hold in the ROHF sections of the MP2 documents. No equation is added here.

| Symbol | Meaning |
| --- | --- |
| $I,J,K,L$; $A,B,C,D$; $P,Q,R,S$ | Occupied, virtual and **general** spin orbitals, as in [coupled cluster](#cc-notation); $M$ a frozen one. The older M6 sections use $P,Q$ for holes and $R,S$ for particles |
| $f_{PQ}$, $f^{\sigma}_{pq}$ | Physical Fock matrix in spin orbitals; spatial matrix of spin $\sigma$ |
| $\{\cdots\}$ | Normal order with respect to the reference determinant |
| $\hat H_0$, $\hat W$ | Here with $E_{\mathrm{HF}}$ in $\hat H_0$ and $E_{\mathrm{nuc}}$ in $\hat H$, so that $E^{(1)}=0$ |
| $t_I^A$, $t_{IJ}^{AB}$ | First-order amplitudes, with signs and normalization of the cluster amplitudes. $t^{(1)}$ names both |
| $E_{\mathrm S}$, $E_{\mathrm S}^{\sigma}$ | Singles energy and its part of one spin. In coupled cluster $E_{\mathrm S}$ is the same contraction with CCSD amplitudes |
| $\mathcal Y[\Phi]$ | Second-order functional; $\Phi$ is a function of singles and doubles there, not a configuration |
| $\hat D_1$, $\hat D_2$ | Costs of substitutions for two zeroth-order operators, not density matrices |
| $\hat Q$ | Projection on the singles and doubles with active holes and given $N_{\alpha}$, $N_{\beta}$ |
| $X$ | Products of singles in the correlation energy of the first CCSD step, a number; not the orthogonalizer |
| $x$, $y$ | The two real numbers of a block between two copies of a conjugate pair |
| $V$, $U$ | Rotations inside the occupied and the virtual spaces; $U^{\sigma}$ in the design is the whole rotation of a spin, with both blocks |
| $g_{\sigma}$ | Gap of spin $\sigma$; $g$ without index is the gap limit of the design |

The symbols of the gradient are [below](#m10-gradient-notation).

<a id="m10-gradient-notation"></a>
## MP2 densities and gradients (proposed)

M10, part A, adds the following to the [table above](#m10-notation). They hold in the documents on [MP2 densities](mp2/mp2-densities.md) and in what builds on them. No equation is added here.

| Symbol | Meaning |
| --- | --- |
| $M,N$ | Frozen occupied spin orbitals; $I,J,K,L$ are active in amplitudes |
| $n_P$ | Occupation of $P$ in the determinant, 0 or 1 |
| $D^{(0)}$, $D^{(0)\sigma}$ | Correction of the one-particle density matrix by the amplitudes, without response of the orbitals. Symmetric; the occupations $n_P$ are not contained. Not the density of a commutator in the SCF, nor the nonsymmetric $D^{\sigma}$ of coupled cluster |
| $\Theta_{RP}$, $\Theta_{\mu P}$ | Amplitudes contracted with integrals, one index free. Always with two orbital or AO indices, first the free one; a determinant $\Theta$ of CI has none |
| $\mathcal J[t]$ | Second-order functional written with $D^{(0)}$; the same function as $\mathcal Y[\Phi]$. Not the Coulomb map $\mathcal J[A]$ of the SCF, whose argument is a density |
| $w_{\sigma\tau}$ | $\tfrac12$ for equal spins, 1 for opposite ones |
| $\tilde t_{ij}^{ab}$ | $2t_{ij}^{ab}-t_{ij}^{ba}$, closed shell |
| $\kappa_{RP}$, $U_{RP}$, $R$ | Antisymmetric and arbitrary first-order changes of orbitals; an orthogonal change of orbitals. With orbital indices $\kappa$ is no AO index |
| $\eta$, $\hat V$ | Strength of an added one-electron operator, and this operator |

<a id="m10-response-notation"></a>
Part B adds the following, for the [orbital response](gradients/orbital-response.md). The symbols of the [linear solver](linalg/minimum-residuals.md) are local to its documents.

| Symbol | Meaning |
| --- | --- |
| $D$, $D^{\sigma}$ | Relaxed correction: $D^{(0)}$ with the frozen–active and the virtual–occupied multipliers. $D'$ is without the latter |
| $\mathcal X$, $\mathcal X_{\mathrm c}$ | Derivative of the energy functional with respect to the coefficients; without the term of the reference. With an AO row or orbital rows. Not the orthogonalizer $X$ |
| $\Omega$ | Energy-weighted AO density of [M5](#nuclear-derivatives-optimization-and-frequencies-proposed), **extended** by the correlation part; equal to it without correlation. Decision: one symbol for both. A residual of coupled cluster always has amplitude indices |
| $G^{\sigma}[D]$, $\bar G[D]$ | Two-electron part of a Fock matrix for a density correction, by spin and for the closed shell. Always with its argument |
| $\mathbf A$, $\mathbf y$, $\mathbf z$, $\mathbf l$, $\mathbf g_x$ | Response matrix, right-hand side, solution, a null vector, derivative of the conditions; bold. Not the group action $A_g$ or the generator $A_k$ |
| $Z$ | Symmetric matrix with $\mathbf z$ in its off-diagonal blocks |
| $\mathcal M$ | $\sum_{\sigma}\mathcal X^{\sigma}C^{\sigma T}$ over AOs. Not the multiplicity, which is a number |
| $\mathcal L$ | Lagrangian; the atomic quantum number of the same letter occurs in CI only |
| $r_{\mathrm F}$, $s_z$ | Largest $\lvert f_{ai}\rvert$ of a determinant; largest element of $\mathbf y-\mathbf A\mathbf z$ |
| $E_{\mathrm{raw}}$, $E_{\mathrm{rc}}$ | Energy of the given determinant; the same corrected for its SCF residual. $E_{\mathrm{corr}}$ stays the correlation energy |
| $\tau_{\mathrm S}$, $\tau_{\mathrm R}$, $m_0$, $\varepsilon_g$ | Limits and scales of the design |

<a id="m10-rohf-response-notation"></a>
Part B2 adds the following, for the [response of an ROHF determinant](gradients/rohf-response.md).

| Symbol | Meaning |
| --- | --- |
| $C$; $C^{\sigma}=CU^{\sigma}$ | Common orbitals in the classes c, o, v; semicanonical orbitals of a spin |
| $\check f^{\sigma}$, $\check G^{\sigma}$, $\check{\mathcal X}^{\sigma}$ | Matrices in the common orbitals. Without the check they are in the orbitals of their spin |
| $(r,p)$, $(s,q)$; $\varsigma(rp)$ | Pairs of common orbitals, the first one in the later class; the spins for which $p$ is occupied and $r$ virtual |
| $g_{rp}$, $\mathbf g$ | The conditions of the determinant. $r_{\mathrm F}$ is their largest magnitude for ROHF, and $\mathbf g_x$ is their derivative. Not the nuclear gradient $\mathbf g_A$ |
| $\hat f^{\sigma}$ | Common-orbital Fock matrix with the conditions fulfilled, used in $\mathbf A$ only. No operator |
| $Z^{\sigma}$ | Symmetric matrix of spin $\sigma$ made from the one vector $\mathbf z$ |
| $\kappa$, $\omega^{\sigma}$ | Rotation of the common orbitals; change of the semicanonical orbitals of one spin alone, with orbital indices |

<a id="m10-contraction-notation"></a>
Part C adds the following, for the [gradient over basis functions](gradients/correlated-gradients.md).

| Symbol | Meaning |
| --- | --- |
| $\Gamma^{\mathrm{sep}}$, $\Gamma^{\mathrm{ns}}$, $\Gamma^0$ | Two-electron weights with four AO indices; products of one-particle densities, amplitudes, and both before the average over permutations. Not the two-particle density matrix of a state, which has other factors and spin indices |
| $\Omega_{\mathrm c}$, $\mathcal M_{\mathrm c}$, $\Gamma^{\mathrm{sep}}_{\mathrm c}$ | Correlation parts |
| $B^{\tau}_{\mu\nu,jb}$ | Amplitudes with the first pair carried to AOs. Neither the adapted frame nor $B$ of ROHF |
| $\mathrm M,\mathrm N,\mathrm K,\mathrm L$ | Shells, upright; $m_{\mathrm{MNKL}}$ the number of images of a quartet. $[\cdot]$ around a statement is one or zero |
| $\mathcal G$, $\pi$ | The eight permutations of the indices of a real repulsion integral, one of them |
| $K_{pq}$, $\mathcal A_{pq}$ | $\tfrac12(H-H^{T})$ with $H=C^{T}SC'$ along a family; $\mathcal X-\mathcal X^{T}$ of the generalized matrix, without the factor one half. $K$ without indices in sizes is the number of functions |
| $\mathsf a$ | Matrix by which the functions change in a rotation of the nuclei |

<a id="m10-density-matrix-notation"></a>
Part D adds the following, for the [density matrices](mp2/mp2-density-matrices.md).

| Symbol | Meaning |
| --- | --- |
| $\gamma^{P}_{Q}[D]$, $\Gamma^{PQ}_{RS}[D,t]$ | Matrices of order one and two that are **derivatives of the energy**, with the index conventions of [`NOT-EQ-009`](#not-eq-009) and [`NOT-EQ-010`](#not-eq-010). Not matrices of a state. With index zero, $\gamma_0$, $\Gamma_0$: unrelaxed |
| $\hat V$, $\hat W$; $V_{PQ}$, $W_{PQRS}$ | Added one- and two-electron operators and their numbers, the latter always with four indices. Not the part $\hat W$ of $\hat H$ in the [energy](#m10-notation) |
| $v_{PQRS}$ | Two-electron numbers of a general Hamiltonian, antisymmetric in each pair |
| $\mathcal E[D,t]$ | Energy as a linear function of $h$ and $v$ |
| $s_{PQ}$, $\theta_{\tau}$ | $1-n_P-n_Q$; trace of $D$ over one spin |
| $\Delta_{PQ}$ | $D-D^{(0)}$, with two orbital indices; with four it stays a denominator |
| $\nu$, $\mathbf v$, $\mathbf w$ | Natural occupation; its vectors |
| $\mathsf L_2$ | Number of stored elements of order two, in the design |

<a id="m10-path-notation"></a>
Part E adds the following, for [paths of geometries](gradients/correlated-paths.md).

| Symbol | Meaning |
| --- | --- |
| $F_0$, $A_0$; $\tilde F$, $\tilde A$; $F$, $A$ | Frozen and active occupied orbitals of one spin as columns over AOs: at the old geometry, carried to the new one, found there. Here $F$ is no Fock matrix and $A$ no nucleus |
| $\Pi_S$ | $XX^{T}S$, as in M5 |
| $\mu$, $c$ | Mixing of the two sets; smallest overlap of the whole occupied spaces (`continuity` of M5). $\mu$ without an index is no AO index |
| $a_0,a_{\pm}$; $b_0,b_{\pm}$; $\varepsilon_a$, $\varepsilon_b$ | Errors of energies and of gradient components at three points; their bounds |
| $R_1$, $R_2$, $\hat t$ | Residuals of the slope and the curvature check of M5; the difference of gradients in the slope gate |
| $\hat\rho$ | Computed ratio of the optimizer |

Not used for M10: $\Lambda$ and $W$ as names of matrices, which have three meanings each already.

<a id="m11-notation"></a>
## CCSD and CCSD(T) gradients

M11, part A, accepted by the owner on 2026-12-30, adds the following to the symbols of [coupled cluster](#cc-notation) and of the [gradients](#m10-gradient-notation). They hold in the documents on [conventions](cc/cc-gradient-conventions.md), [multipliers](cc/ccsd-multipliers.md), [triples](cc/triples-gradient.md), the [coupled-cluster gradient](gradients/coupled-cluster-gradients.md) and the [section](gradients/orbital-response.md#occupied-virtual-block) on an occupied–virtual block of the response. No equation is added here.

| Symbol | Meaning |
| --- | --- |
| $\lambda_I^A$, $\lambda_{IJ}^{AB}$; $\hat\Lambda$ | Multipliers of the CCSD equations, always with occupied and virtual orbital indices, and their operator. The AO index $\lambda$ never carries an orbital superscript. $\bar\Lambda_{\mu}$ of M9 is the same quantity over unique excitations |
| $\tilde\lambda_{ij}^{ab}$ | $2\lambda_{ij}^{ab}-\lambda_{ij}^{ba}$, closed shell |
| $\eta_I^A$, $\eta_{IJ}^{AB}$ | Residual of the multiplier equations. The strength of an added operator, $\eta$ in M10, is $\xi$ in M11 |
| $\langle x,y\rangle$ | Scalar product of two amplitude arrays, [`CCG-EQ-001`](cc/cc-gradient-conventions.md#ccg-eq-001). Two arrays and a comma; no integral |
| $s_I^A$, $s_{IJ}^{AB}$; $\bar s$ | Source of the triples in the multiplier equations; its closed-shell form summed over the spins, which is not added as it stands |
| $\Omega_I^A$, $\Omega_{IJ}^{AB}$; $\Omega_{\mu\nu}$, $\Omega_{PQ}$ | Residuals of the amplitudes, with amplitude indices or as an argument of $\langle\cdot,\cdot\rangle$; the energy-weighted density, with two AO or two general indices |
| $d_{PQ}$, $c_{PQRS}$; $\hat c$ | Coefficients of the dressed Fock matrix and of the dressed integrals in the Lagrangian; $2c_{pqrs}-c_{pqsr}$ for the closed shell, where $c$ without spins is the opposite-spin block |
| $\mathsf t$, $\bar d$ | Matrix with the only elements $\mathsf t_{IA}=t_I^A$; $XdY^{T}$. $\mathsf t_{\iota}$ of M5 is a translation |
| $\bar D$, $\bar\Gamma_{\mathrm c}$; $\Gamma_{\mathrm c}$ | Densities before the symmetrization; the connected two-particle part, without products with the occupations. $\Gamma^{\mathrm{sep}}_{\mathrm c}$ of M10 is a weight over AOs |
| $\Gamma^{\mathrm{tot}}$ | Sum over the four pairs of spins |
| $U\wedge V$ | $U_{PR}V_{QS}-U_{PS}V_{QR}$ |
| $\overline{\mathcal W}$; $\overline{\mathcal M}$, $\overline{\mathcal N}$, $\overline{\mathcal L}$ | Ring intermediates of the multipliers. Their quadratic term has the factor one, in those of M9 it is one half |
| $\mathfrak R$, $\mathfrak S$; $\mathfrak T$, $\mathfrak V$ | Contractions of a double multiplier with a double amplitude over one hole and one particle; $2\mathfrak R+\mathfrak S$, $2\mathfrak S+\mathfrak R$. Neither the overlap nor an orbital rotation |
| $\Upsilon_{ij}^{ab}$ | One summand of the closed-shell doubles before the exchange of the pairs, as $\Lambda_{ij}^{ab}$ in M9 |
| $\bar Q_{ij}(p,q)$, $\mathcal U_{ia,jb}$ | Ladder of the multipliers; products of single multipliers with integrals |
| $\hat f_{ia}$, $\hat F_{ia}$ | Dressed Fock elements with the terms of $d$, only with one occupied and one virtual index in the multiplier equations. $\hat f^{\sigma}$ of the ROHF response is another matrix |
| $\Phi^{\sigma}[B]$ | Two-electron Fock map of a nonsymmetric matrix, with its argument. Not a configuration |
| $\mathfrak M_{\mu p}$, $\mathfrak w_{p;qrs}$, $C^{(2)},C^{(3)},C^{(4)}$ | Contraction with a free AO row, its weight and its coefficients |
| $\Theta'$, $\Theta''$, $v$ | Parts of $\Theta$ with dressed integrals; $\mathsf t+\bar d$ |
| $\mathsf F_3$, $(x,y)_3$ | Action of the Fock matrix on triples; scalar product of triples |
| $t_{IJK}^{ABC}$, $q_{IJK}^{ABC}$, $y_{IJK}^{ABC}$ | Connected triples, as $t_3$ without indices; multiplier of their equation; their sum. With six orbital indices only; $\mathbf y$, $y_{ai}$ stay the right-hand side of the response |
| $z_{ijk}^{abc}$; $z_{ai}$, $\mathbf z$ | Disconnected numerator of M9; solution of the response equation. The former occurs only in the document on the triples |
| $r[x]$ | Permutation operator of the closed-shell triples applied to an array; $r$ of M9 is $r[w]$ |
| $D^{(\mathrm T)}$, $\Gamma^{(\mathrm T)}$, $\Theta^{(\mathrm T)}$ | Parts of the triples |
| $\mathcal G$, $\mathcal H$, $\mathcal K$ | Weights of ordinary integrals, always with four orbital indices. $\mathcal G$ without indices stays the group of eight permutations |
| $w_{\sigma\tau\upsilon}$ | $\tfrac1{12}$ for three equal spins, $\tfrac14$ otherwise |
| $\mathfrak B_{RP}$ | Sources contracted with amplitudes |
| $E_{\mathrm c}$, $E_{\mathrm s}$, $E_f$ | Parts of $E_{(\mathrm T)}$: connected, with $t_I^A$, with $f_{AI}$ |
| $\xi$ | Strength of an added operator, without an index. With an index it is an exponent |
| $E_{\mathrm{raw}}$, $E_{\mathrm{rc}}$ | As in M10, for the energy of the coupled-cluster model; $E_{\mathrm{rc}}$ also contains $\langle\lambda,\Omega\rangle$ |
| $\mathfrak z$, $\zeta$, $\rho$ | An arbitrary array; all variables together and their residual, in proofs only |

A prime on an array of doubles or on $c$ and $\Gamma$ exchanges the last two indices; $D'$ and a prime on an orbital index keep their meanings.

<a id="gausslet-notation"></a>
## One-dimensional gausslets (G0)

In this topic alone, without electrons, spin coordinates, MOs or CI roots,
$N$ counts ternary layers and $\theta_k$ is the rotation angle of layer $k$
in radians. $c,b^{+},b^{-}$ are the site scaling and two edge wavelet
sequences. $L,H$ count consecutive ordinary and alternating moment orders,
respectively (ordinary zeros are imposed on the wavelets); $p$ in numerical discussions
is significand precision, not moment order. $j,k,n$ are signed lattice or
summation indices, not orbital labels. $t$ is a Cartesian coordinate in
bohr, $a$ the final spacing, $d$ the fine spacing and $\rho$ the Gaussian
width in units of $d$. $G_j(t)$ is a normalized gausslet, not a primitive
or a Fock contribution; $w_j$ is its signed integral. The dimensionless
Fourier variable $z$ is not a Cartesian component. Matrix elements over
physical sites keep Greek basis indices in electronic applications.

<a id="mapped-gausslet-notation"></a>
## Mapped gausslets and the Coulomb sum (G1)

In this topic $x$ is a Cartesian coordinate in bohr, not a space-spin
coordinate, and $u$ the dimensionless reference coordinate in which the sites
are the integers. $\kappa=\mathrm{d}u/\mathrm{d}x$ is the density of sites, not
a basis index; primes on $\kappa$ are derivatives with respect to $x$. $\gamma$ is
the strength of the map, $c_A$ the core size at the nucleus coordinate $X_A$, $\ell$ the
outer spacing, $u_0$ the offset and $B$ the box margin. $\chi_j(x)$ is a mapped
gausslet, not a spin orbital, $x_j$ its site and $w_j$ its signed integral; $G_j(u)$
is the uniform gausslet at unit spacing with integral $\bar w$. $\delta$ without
indices is the spacing at a nucleus. $\zeta$ is the exponent of a Gaussian
factor. For the Coulomb sum $\tau$ is the node, $h$ the step in its logarithm, $q$ the
integer label and $\omega$ the weight. $\eta$ and $h_v$ are quadrature steps
and $\sigma$ is the width of a Gaussian factor in units of sites. $\mathbf i$
is a triple of site labels and $\mathcal V$ the two-index interaction. $R$ is a
distance of two nuclei, $\rho$ a density and $s$ a Gaussian width in $u$. The numbers of a
stored G0 line keep an index $s$ here: $n_s$ stages, stride $L_s$, primitive width $\rho_s$ in units of its
own spacing and composed amplitudes $c^s_m$. $\delta_x$ is the uncertainty of a point $x$, and $\epsilon$
the unit roundoff. $\lambda$ and $\lambda_{\rm e}$ are the assumed errors of the inverse hyperbolic sine and of the
exponential function in units of the last place. In the product rule [`GIN-EQ-005`](gausslet/mapped-integrals.md#gin-eq-005) $\nu=x,y,z$ labels an axis, as in G2.

<a id="product-gausslet-notation"></a>
## Product basis of gausslets (G2)

In addition to the notation of G1, $\nu=x,y,z$ labels an axis here and not a basis function, $\nu'$ is a second such label, and $x$ is again a Cartesian coordinate. Components of positions keep the comma, $R_{A,\nu}$.
$\mathbf i,\mathbf j,\mathbf k$ are triples of site positions counted from zero, $n_\nu$ the number of sites of an axis, $j^\nu_0$ its first site label and
$N=n_xn_yn_z$; $\mu(\mathbf i)$ is the position in a vector. $a,b,c,d$ on coefficients $c_{\mathbf ia}$ label occupied orbitals, $n_o$ of them. $S^\nu$ is the overlap matrix of one
axis and $\mathcal S$ that of the products, while $S(r)$ with an argument stays the Gaussian sum. $M$ is the undivided interaction, $W$ the diagonal matrix of
the weights, $q$ a vector of charges and $y=q/w$; the integer $q$ of the sum appears only as an index and $K$ is the number of its terms. $\mathbf m$ and $\mathbf a$ are triples of
labels of primitives and of their products, $m_{\rm c}$ is the cut of the amplitudes. $t_a$ bounds the norm of what it omits in orbital $a$, $\Lambda_{ab}$ bounds the integral of the absolute discarded density and $\Phi_{ab}$, a number, the potential of $|f_af_b|$ at every point; $\tilde S^\nu$ and $E^\nu$ are the overlaps of the kept and of the omitted amplitudes. $\delta_{\mathcal S}$ bounds the defect of the metric, while $\delta$ stays the spacing at a nucleus. $\varepsilon_+=\varepsilon_a+\varepsilon_{\rm r}$ is the upper relative error of the stored sum. $\beta$ bounds the error of the one-electron form, and $\eta$, $\eta_{\rm d}$ are distances from a global minimum. A hat marks a computed array, except in $\hat g$ and $\hat P$, which belong to products of primitives; the computed pair factor of an axis is $P^\nu_{\rm c}$, like the computed weights $w_{\rm c}$, and no closed-shell density.
$\Delta E_{\rm d}$ is the error of the diagonal rule at fixed orbitals.

<a id="gausslet-rhf-notation"></a>
## Closed-shell Hartree–Fock with gausslets (G3)

In addition to the notation of G2. $C$ has the occupied orbitals $c_a$ as columns, $q^{ab}$ are their charges on the sites, $n$ the total charges and $D^\sigma$ the density matrix of one spin; $\circ$ is the product element by element and $\varphi=\mathcal Vn$.
$F_{\rm d}$ and $F$ are energy functionals with and without the diagonal rule, $F_C$ is the Fock operator of $C$. $\epsilon_{ab}$ with two indices is the Fock matrix among the occupied orbitals and $\epsilon_a$ its eigenvalue; $\epsilon$ in a rounding bound stays the unit roundoff. $r_a$ is a residual vector, $\mathcal R=(r_a)$ the collection of all, $\tau_{\mathcal R}$ the threshold of its norm. $\zeta_{\rm start}$ is the exponent of a starting function in $\mathrm{bohr}^{-1}$, no Gaussian exponent $\zeta$.
$\mathcal X$ is the matrix of $m$ trial vectors $x_p$ and $Y$ holds coefficients in it, $g_a$ is a new direction, $\tau_a$ its shift. $\Delta=(d_a)$ is a change of the orbitals, $\mathcal H$ the projected derivative of the residual (a quarter of the matrix of the second derivatives) with the smallest eigenvalue $\lambda_1$, $\Pi$ the projector on the empty space.
$\eta_{\rm c}$ estimates the error of convergence, $u_E$ that of the arrays in the energy, $c$ of an energy its rounding and convergence, $u=u_E+c$, $u_{\mathcal R}$ is the rounding of the residual, $\varrho$ the relaxation, $\varrho_+$ its estimated upper value with $\lambda=\frac12\lambda_1$ in place of $\lambda_1$, $\delta_a$ the residual of $F$ minus that of $F_{\rm d}$ at the same orbitals and $\delta=(\delta_a)$, not the spacing at a nucleus. $F_{1/r}$ is $F$ with the kernel $1/r$. $\Delta E_{\rm b}$ is the proxy for the error of basis and box with the uncertainty $u_{\rm b}$, $\sigma_B$ and $\sigma_\ell$ are changes with the margin and the outer spacing, $E_{\rm ref}$ is a reference energy with the uncertainty $u_{\rm ref}$. $e_a[h]$ is an eigenvalue of $h$.
In the reference programs $u_a(r)$ is a radial function, $\xi>1$ and $-1<\eta<1$ are the coordinates of two centers ($\eta$ without an index c is no distance from a minimum here), $x=1/\xi$, $v_p$ trial functions of a potential with the matrix $A$ and the moments $b$, $P_l$ Legendre polynomials, $\sigma_l$ and $\Phi_l$ the parts of a density and of its potential, $\Phi_{ab}(r)$ with an argument the radial potential of the signed product $f_af_b$ and not the bound of G2, and $Q_{ab}(r)$, $Q_l(\xi)$ charges inside a surface.

<a id="gausslet-executable-notation"></a>
## Executable and export (G4)

In addition to the notation of G1 to G3. $E_p$ is the energy of a whole calculation in a type of $p$ bits, $s_p$ its estimated rounding, the $s$ of the [allowance](../design/gausslet-rhf.md#allowance), and $c_p=2\|\mathcal R\|^2/\lambda_1$ the estimated error of its convergence; $c_{\mathbf ia}$ with a site stays a coefficient and $c_A$ a core size. $e=2^{1-p}$ is the spacing at one, as in M4. $b$ is the number of bits of the goal of the integrals.

<a id="gausslet-mp2-notation"></a>
## Second-order energy with gausslets (G5)

In addition to the notation of G3. $i,j$ are active occupied orbitals and $a,b$ virtual ones, as in M6; bold $\mathbf i,\mathbf k,\mathbf f$ stay sites.
$G^{ij}$ is the $N\times N$ matrix of the pair integrals $(i\,\cdot|j\,\cdot)$, no gausslet and no Fock contribution; $A:B$ is the sum of the products of all elements of two matrices. $t^{ij}$ is the first-order function of a pair in the whole empty space and $\tau^{ij}$ its matrix in a space $X$ of $M$ virtual functions; $\tau_k$ with one index is an exponent of the sum for the step, with the weight $\varpi_k$, and no node $\tau$ of the Coulomb sum. $\Lambda$ is S or T for the symmetric and the antisymmetric part of a matrix, $g_\Lambda$ is 1 or 3.
$\mathcal A_{ij}$ is the operator of the pair equation, $\mathcal J^{ij}_\Lambda$ its functional, no Coulomb map. $\mathcal R^{ij}$ is the residual of a pair, with two upper indices, unlike the collection $\mathcal R$ of G3. $\mathcal P_{ij}$ is the approximate inverse, $\mathcal D^{ij}$ the step, $\theta$ its length, one for all pairs, $a,b$ its two traces over all pairs and spins, $s_{ij}$ and $s_0$ the shifts in $\mathcal P_{ij}$. $\hat{\mathcal R}^{ij},\hat{\mathcal D}^{ij},\hat\theta,\hat a,\hat b$ are the same for a second step, and $\mathcal L$, no Lagrangian here, is the lowering that it would bring, $\Lambda_1$ the magnitude judged from it. $z$ is a vector of random signs, $n_z$ their number, $n_\theta$ and $\hat n$ the numbers of others for $\theta$ and $\mathcal L$, $q_k$ the lowering from one vector, $\sigma_z$ the standard deviation of their mean and $\hat\sigma$ that of $\mathcal L$.
$E^{(2)}$ belongs to the whole basis, $E^{(2)}[X]$ to a space, $E^{(2)}_1$ to the space with one step, $E^{(2)}_{\rm c}$ to complete integrals, $E^{(2)}_{\rm ref}$ to $1/r$ and the complete space, $\Delta E^{(2)}_{\rm d}$ is the share of the diagonal rule. $n_p$ is a natural occupation, $X_{\rm act}$ the active space with $M_{\rm act}$ functions, $\mathcal X$ the occupied orbitals and the active space together. $\mathsf Y$ carries coefficients to a finer set of sites. In the reference programs $\varepsilon_\ell$ is a term of the angular series, $P_i(r)$ a radial function, $\mathcal G^\ell$ a radial pair integral, $\varrho_0$ half the distance of the nuclei, $\mathcal Q_m$ the form of the Laplace operator, $\beta$ the moments of a product and $L$ the largest $\ell$.

<a id="gausslet-cc-notation"></a>
## Coupled cluster with gausslets (G6)

In addition to the notation of G5 and of [coupled cluster](#cc-notation). $t_i^a$, $t_{ij}^{ab}$, $u$ are the closed-shell amplitudes of M9 in the active space $X$, no elements of the first-order function $t^{ij}$ of G5; $P=XX^{\mathsf T}$ without an argument is the projector on the active space. $y_i$ is the annihilation-side orbital $\chi''_i$ on the sites, $\tilde\Pi$ the projector $\Pi$ with the creation-side dressing, $\tilde F$ the dressed Fock operator before that dressing. $\Psi^{ij}$ is the pair function on the sites.
$\mathcal K^{ij}$ is the residual on the sites with spurious elements inside of $X$, no exchange operator, and $\mathcal Q^{ij}$ the CCSD residual without them; $\mathcal Q^{ij}$ has doubles only. $\mathcal R^{ij}$ stays the residual of the second-order energy, for the same $X$, which here is $X_{\rm act}$ and not the first space of G5. $\zeta^{ij}_b$ is a vector, no Gaussian exponent, $B^{ij}=X^{\mathsf T}\mathcal K^{ij}X$. $\varrho_i$ is the singles residual outside, no relaxation $\varrho$ of G3.
$E_{\rm act}$ is the CCSD correlation energy of the active space, $\Delta E_{\rm D}$ and $\Delta E_{\rm S}$ are the parts outside, $\delta E_1[\cdot]$ the change by one step for a given residual, $f$ the ratio of two of them, $\hat f$ its estimate from $n_f$ vectors with the deviation $\sigma_f$; $q_k,q'_k$ are the lowerings from one vector for $\mathcal Q$ and $\mathcal R$. $E_{\rm cc}$ is the result, $\sigma_{\rm cc}$ its standard deviation, $\Lambda_{\rm cc}$ the estimate of what it leaves. $E^{\rm cc}$ belongs to the whole basis, $E^{\rm cc}_{\rm c}$ to complete integrals, $E^{\rm cc}_{\rm ref}$ to $1/r$ and the complete space.
$d^{ij}_\Lambda$ is the trial function and, at the minimum, the correction of the doubles; $u$ is not used for it here, because M9 has that letter. In the derivations $w$ is the fluctuation potential, $J$ a functional of the doubles and no Coulomb map, p marks the active space. In the reference programs $s,t,u$ are sum and difference of the distances from the nucleus and the distance of the electrons, $\mathsf N,\mathsf M$ matrices of quadratic forms, $v$ their linear parts and $\mu$ a mean.

<a id="metric-notation"></a>
## Rounding errors in the overlap metric

These symbols serve the [metric step](../derivations/scf/hartree-fock.md#rounding-errors-of-the-retained-frame) after M9. No equation is added here.

| Symbol | Meaning |
| --- | --- |
| $e$, $\varepsilon_p$ | Spacing at one $2^{1-p}$ and unit roundoff $e/2=2^{-p}$ of a $p$-bit type, as in M4 |
| $\varepsilon_{[m]}$ | Accumulated relative error of $m$ roundings, $m\varepsilon_p/(1-m\varepsilon_p)$ for $m\varepsilon_p<1$ |
| $\mathrm{fl}(\cdot)$; $\bar M$, $\bar s$ | Value computed in the working type; computed matrix or number |
| $\lvert M\rvert$; $\lvert M\rvert\le\lvert N\rvert$ | Matrix of the magnitudes of the entries; inequality for every entry |
| $\lVert\cdot\rVert_2$, $\lVert\cdot\rVert_{\mathrm F}$ | Spectral and Frobenius norm |
| $s_{\min}$, $s_{\max}$; $\bar s_{\min}$, $\bar s_{\max}$ | Smallest and largest **retained** overlap eigenvalue; the computed ones |
| $\operatorname{cond}_{\mathrm r}$ | Condition number $s_{\max}/s_{\min}$ of the retained overlap; in programs from the computed eigenvalues |
| $\Delta_C$ | Metric defect $C^TSC-I$ of a matrix $C$ of AO columns, $X$ included |
| $\Delta_V$ | Defect $V^TV-I$ of a matrix $V$ in orthonormal coordinates |
| $a_q$, $\tau_X$ | Limits of the design, not mathematical bounds: [arithmetic gate](../design/symmetry.md#arithmetic-gates) and [limit of the metric defect](../design/linear-algebra.md#metric-orthonormality) |

The subscript of a defect names a matrix; $\Delta$ without one or with orbital indices keeps its other meanings. The condition number is not
written $\kappa$, an AO index, and the accumulated error not $\gamma$, a density matrix. $u,v$ label retained modes here, as in the SCF.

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
| Total spin and its projection | $\mathcal S$, $\mathcal M_S$ | $S$, $M_S$; MahoQC uses plain $S$ as a combined spin-orbital index or the AO overlap matrix, depending on context |
| Spin operators | $\hat{\mathcal S}^2$, $\hat{\mathcal S}_z$ | $\hat S^2$, $\hat S_z$ |
| Primitive Gaussian exponents | $\xi_a$, $\xi_b$, $\xi_c$, $\xi_d$, and $\xi_g$ | $\alpha$, $\beta$, $\gamma$, $\delta$; MahoQC reserves $\alpha$, $\beta$ for spin, $\gamma$ for the 1-RDM, and $\delta$ for the Kronecker symbol |
| Centers of primitive Gaussians | $\mathbf R_a$, $\mathbf R_b$, $\mathbf R_c$, $\mathbf R_d$ | $\mathbf A$, $\mathbf B$, $\mathbf C$, $\mathbf D$; MahoQC uses upper-case letters for nuclear labels |
| Primitive index in a contraction | $g$, $g'$ | $i$, $j$, $k$, $l$, which MahoQC reserves for occupied orbitals; MahoQC does not use $h$, which names the core Hamiltonian $h_{\mu\nu}$ |
| Gaussian-product prefactor | $\Xi_{ab}$ | $K_{\zeta,P}$; MahoQC uses $K$ for the number of basis functions |
| Boys function | $F_n(w)$ | $F_m(x)$; MahoQC uses $m$ for the solid-harmonic index and $x$ for the spin-space coordinate |
| Hermite Coulomb integral | $\mathcal R^{(n)}_{tuv}$ | $R_{tuv}$ ([Helgaker, Jørgensen, and Olsen (2000)](../references/bibliography.md#helgaker-jorgensen-olsen-mest), Eq. (9.9.9)); MahoQC uses $R$ for positions and distances |

## Revision history

- 2026-12-30 (accepted by the owner on that day): section [CCSD and CCSD(T) gradients](#m11-notation) for M11, part A. The strength of an added operator gets the letter $\xi$ there. No equation changes.

- 2026-12-27 (proposed): symbols of correlated paths, M10, part E. No equation changes.

- 2026-12-27 (proposed): symbols of the MP2 density matrices, M10, part D. No equation changes.

- 2026-12-27 (proposed): symbols of the gradient over basis functions, M10, part C. No equation changes.

- 2026-12-27 (proposed): symbols of the ROHF response, M10, part B2. $r_{\mathrm F}$ gets its meaning for ROHF. No equation changes.

- 2026-12-26 (proposed): section [MP2 densities and gradients](#m10-gradient-notation) for M10, part A, and symbols of the response, part B. $\Omega$ of M5 is extended by a correlation part; its meaning without correlation and all equations stay.

- 2026-12-26 (proposed): section [Second-order energy of an ROHF determinant](#m10-notation) for M10, part A0. No equation changes.

- 2026-12-26: section [Product basis of gausslets](#product-gausslet-notation) for G2. No equation changes.
- 2026-12-30: section [Coupled cluster with gausslets](#gausslet-cc-notation) for G6. No equation changes.
- 2026-12-30: section [Second-order energy with gausslets](#gausslet-mp2-notation) for G5. No equation changes.
- 2026-12-29: section [Executable and export](#gausslet-executable-notation) for G4. No equation changes.
- 2026-12-28: section [Closed-shell Hartree–Fock with gausslets](#gausslet-rhf-notation) for G3. No equation changes.
- 2026-12-29: in the sections on G1 to G3 the second axis label $\nu'$ (before: $\lambda$), the components $R_{A,\nu}$ (before: $R^{\nu}_A$), $P^\nu_{\rm c}$ (before: $\hat P^\nu$ for a computed array), $\zeta_{\rm start}$ (before: $\zeta$), $\mathcal R$ also where $r$ stood without an index; clearer meanings of $\Lambda_{ab}$, $\Phi_{ab}$ and $\delta_a$. No equation changes its meaning.

- 2026-12-26: section [Rounding errors in the overlap metric](#metric-notation) for the step between M9 and M10. No equation changes.
- 2026-12-24: section [Coupled cluster](#cc-notation) for M9. No equation changes.
- 2026-12-21 (reviewed 2026-12-24, accepted 2026-12-24): local
  lattice and filter notation for G0 on the gausslet line. No equation changes.
- 2026-12-19 (settled in review, 2026-12-19): M7 symbols for active
  spaces, classes, strings, determinants, spin projection and the subspace
  eigensolver; the same day, for the owner decision on full-group labels,
  the reference spin $\mathcal S_{\mathrm{ref}}$, the angular-momentum quantum
  numbers $\mathcal L$ and $\Lambda$ (distinct from the excitation level $L$),
  the rotation generators $A_k$, $\hat A_k$, $\dot T_k$, the level
  frequency and degree $a_{\mathrm l}$, $\ell_{\mathrm l}$, $\Gamma(R_k)$ and
  $\tau_{\mathrm{ang}}$. No equation changes.

- 2026-12-17 (proposed): distinguish spin-specific spatial factors, active
  spaces, pair integrals and real characters for M6. No equation changes.

- 2026-12-13 (proposed): M5 symbols for nuclear derivatives, energy-weighted
  density, optimization and harmonic analysis. No equation changes.

- 2026-12-12 (proposed): distinguish M4 group actions, representation rows
  and copies from the M2 and M3 quantities; reserve separate parity and
  displacement symbols after review. No equation changes.

- 2026-12-11 (approved by the owner): added M3 SCF block labels, orthogonal coordinates,
  and residual notation, distinguishing retained indices and the matrix uses
  of $P$ and $G$ by role, without changing existing equation IDs or meanings.

- 2026-12-09: section [Gaussian basis functions and molecular integrals](#gaussian-basis-functions-and-integrals) added for milestone M2, with the corresponding rows of [Relation to the source notation](#relation-to-the-source-notation). After review on the same day, symbols that clashed with existing ones were replaced: the Gaussian-product prefactor $K_{ab}$ by $\Xi_{ab}$, the primitive count $G$ by $N_{\mathrm{prim}}$, the primitive index $h$ by $g'$, the Boys series terms $\tau_{n,k}$ by $f_{n,k}$, the asymptotic truncation $K$ by $J$, and the leading term $L_n$ by $\mathcal L_n$; rows for the primitive Gaussian, $\mathcal A_{\ell}$, $L$, and the Boys auxiliaries were added, and an explicit anchor for [Matrix notation](#matrix-notation). No equation ID was added or changed, and no equation changed its mathematical meaning.
- 2026-12-08: section [Molecular system](#molecular-system) added for milestone M1. Total spin $\mathcal S$, its projection $\mathcal M_S$, and the spin operators $\hat{\mathcal S}^2$, $\hat{\mathcal S}_z$ are calligraphic (owner decision of 2026-12-08), so that plain $S$ does not denote a spin quantum number (it denotes a combined spin-orbital index or the AO overlap matrix, depending on context). Rows for the number of nuclei, the total spin, and the spin operators added to [Relation to the source notation](#relation-to-the-source-notation). No equation ID was added or changed.
- 2026-12-07: orbital symbols changed to $\phi_{\mu}$ (AO), $\psi_{p}$ (spatial MO), and $\chi_{P}$ (spin orbital), previously $\chi_{\mu}$, $\phi_{p}$, and $\psi_{p\sigma}$. The spin function is written $\sigma(\omega)$. Equations [`NOT-EQ-014`](#not-eq-014) to [`NOT-EQ-018`](#not-eq-018) added. The meaning of existing equation IDs is unchanged.
