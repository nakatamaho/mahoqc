# Molecular point groups and symmetry-constrained Hartree–Fock

M4 normative specification for review, 2026-12-12. The owner requires full
spatial symmetry by default, including non-Abelian, linear, atomic and
conjugate-pair blocks, with real orbitals and the filling exception below.
Mathematical and numerical choices beyond that scope are **(proposed)** pending review. Use [notation](../notation.md),
[M1 nuclei](../system/molecular-system.md), [M2 AOs](../basis/gaussian-basis.md)
and the real single determinants of [M3](../scf/hartree-fock.md). See the
[derivation](../../derivations/symmetry/point-groups.md), [design](../../design/symmetry.md)
and [verification](../../verification/symmetry.md).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`SYM-EQ-001`](#sym-eq-001) | Nuclear point group | [`SYM-EQ-001`](#sym-eq-001) |
| [`SYM-EQ-002`](#sym-eq-002) | Fixed-action geometry projection | [`SYM-EQ-002`](#sym-eq-002) |
| [`SYM-EQ-003`](#sym-eq-003) | Classes and complex irreducibles | [`SYM-EQ-003`](#sym-eq-003) |
| [`SYM-EQ-004`](#sym-eq-004) | Character and coefficient normalization | [`SYM-EQ-004`](#sym-eq-004) |
| [`SYM-EQ-005`](#sym-eq-005) | Conjugate-pair realification | [`SYM-EQ-005`](#sym-eq-005) |
| [`SYM-EQ-006`](#sym-eq-006) | Shell actions | [`SYM-EQ-006`](#sym-eq-006) |
| [`SYM-EQ-007`](#sym-eq-007) | Projector matrix units | [`SYM-EQ-007`](#sym-eq-007) |
| [`SYM-EQ-008`](#sym-eq-008) | Linear group generators | [`SYM-EQ-008`](#sym-eq-008) |
| [`SYM-EQ-009`](#sym-eq-009) | Retained coefficient action | [`SYM-EQ-009`](#sym-eq-009) |
| [`SYM-EQ-010`](#sym-eq-010) | Invariant densities and operators | [`SYM-EQ-010`](#sym-eq-010) |
| [`SYM-EQ-011`](#sym-eq-011) | Adapted basis and repeated blocks | [`SYM-EQ-011`](#sym-eq-011) |
| [`SYM-EQ-012`](#sym-eq-012) | Whole-copy spin counts | [`SYM-EQ-012`](#sym-eq-012) |

## A. Exact target

Take the arithmetic centroid $\mathbf o$ and columns $Y_A=\mathbf R_A-\mathbf o$.
The point group is **all** pairs below. No mass weighting or isotope labels.
Products apply the right operand first, multiplying matrices and composing
permutations in the same order.

<a id="sym-eq-001"></a>
**Equation `SYM-EQ-001`**

$$
\mathcal G(Y)\equiv\{(Q_g,\pi_g):Q_g\in\mathbb R^{3\times3},\ Q_g^TQ_g=I,\ \pi_g\in S_{N_{\mathrm{nuc}}},\ Z_{\pi_g(A)}=Z_A,\ Q_gY_A=Y_{\pi_g(A)}\ \text{for all }A\}.
$$

Here $S_{N_{\mathrm{nuc}}}$ is the permutation group. At finite resolution
fit an action first: assign a matrix and permutation to each operation so
products agree. Write $\langle\cdot\rangle_g$ for the average unchanged
by multiplying all operations on either side by any one operation
(normalized Haar average; sum divided by order for a finite group). Project at fixed action:

<a id="sym-eq-002"></a>
**Equation `SYM-EQ-002`**

$$
\mathbf R'_A=\mathbf o+\langle Q_g^T Y_{\pi_g(A)}\rangle_g,\qquad
s_{\mathrm{disp,max}}=\max_A\|\mathbf R'_A-\mathbf R_A\|_2.
$$

Use the reported projected geometry for **all** energies and integrals when
enabled, including nuclear repulsion. Off means original geometry, no
spatial constraint; still report detection and the proposed projection
when available. If detection fails, report `undetermined` and proceed off
only when disabled. Never resolve ambiguity by quietly reducing symmetry.
Distinguish this detected group from the working group used in B and C:
a subgroup changes the orbital constraint, not the projected geometry.

## B. Species and projection

For example, two p shells on a C3v axis give two unchanged z functions
and two equivalent transverse planes. Each plane is one copy; x and y
are its rows. A Fock operator preserving the symmetry mixes the two shells
in the same way for both rows.
A representation assigns matrices to operations, respecting products.
Irreducible means there is no smaller nonzero invariant space. A species
is an irreducible action up to basis change. A class collects operations
related by conjugation (changing axes by a group operation); the character
is the matrix trace on each class. Unitary matrices preserve the complex
inner product.

For finite order n compute the conjugacy classes and a complete set of
inequivalent unitary complex irreducibles from the action. Identity maps to
identity. No double groups, spin rotations or imported tables.

<a id="sym-eq-003"></a>
**Equation `SYM-EQ-003`**

$$
C(g)=\{h' g(h')^{-1}:h'\in\mathcal G\},\quad
D^{[t]}(gh')=D^{[t]}(g)D^{[t]}(h'),\quad
\chi^{[t]}(g)=\operatorname{Tr}D^{[t]}(g),\quad \sum_t d_t^2=n.
$$

<a id="sym-eq-004"></a>
**Equation `SYM-EQ-004`**

$$
\langle\chi^{[t]}(g)^{\ast}\chi^{[w]}(g)\rangle_g=\delta_{tw},\qquad
\langle D^{[t]}_{bc}(g)^{\ast}D^{[w]}_{ef}(g)\rangle_g=\delta_{tw}\delta_{be}\delta_{cf}/d_t.
$$

Here $e,f$ are additional row indices. Use real orthogonal models when
available. For distinct conjugates (scalar in these finite groups), count
both complex rows in the identities but only one real species in SCF. For
$z=\chi^{[t]}(g)$ use

<a id="sym-eq-005"></a>
**Equation `SYM-EQ-005`**

$$
\mathfrak r(z)=\begin{pmatrix}\Re z&-\Im z\\\Im z&\Re z\end{pmatrix},\qquad
\chi_{\mathrm{pair}}(g)=2\Re z.
$$

For the active motion about $\mathbf o$ evaluate a function at the inverse
image. Its AO expansion has source column and target row in $T_g$. Move
shells by $\pi_g$. In local axes, with $[\mathbf y^{\mathbf b}]$ extracting a
monomial coefficient, the Cartesian and spherical shell matrices satisfy

<a id="sym-eq-006"></a>
**Equation `SYM-EQ-006`**

$$
(T_g^{\mathrm{cart}})_{\mathbf b\mathbf a}=\frac{\mathcal C_{\mathbf a}}{\mathcal C_{\mathbf b}}[\mathbf y^{\mathbf b}] (Q_g^T\mathbf y)^{\mathbf a},\qquad
\mathsf U^{(\ell)}T_g^{\mathrm{sph}}=T_g^{\mathrm{cart}}\mathsf U^{(\ell)}.
$$

Use [`GBS-EQ-015`](../basis/gaussian-basis.md#gbs-eq-015) and M2 order.
For any unitary action $A_g$ on an orthonormal space use the following
matrix units (maps from row c to row b across all copies), with $\dagger$ taken in that space. For a conjugate pair use
these **before** realification, not with the summed character.

<a id="sym-eq-007"></a>
**Equation `SYM-EQ-007`**

$$
E^{[t]}_{bc}=d_t\langle D^{[t]}_{bc}(g)^{\ast} A_g\rangle_g,\qquad
(E^{[t]}_{bc})^\dagger=E^{[t]}_{cb},\quad
E^{[t]}_{bc}E^{[w]}_{ef}=\delta_{tw}\delta_{ce}E^{[t]}_{bf},\quad \sum_t\sum_b E^{[t]}_{bb}=I.
$$

For $C_{\infty v}$ use all rotations $R_\theta$ around z and reflection
$J$ in xz. For $D_{\infty h}$ add independent central inversion $I_c$.
For $a=|m|>0$ in cosine, sine order,

<a id="sym-eq-008"></a>
**Equation `SYM-EQ-008`**

$$
D^{[a]}(R_\theta)=\mathfrak r(\exp(\mathrm i a\theta)),\quad D^{[a]}(J)=\operatorname{diag}(1,-1),\quad D^{[a]}(I_c)=p_{\mathrm{inv}} I,\qquad p_{\mathrm{inv}}\in\{1,-1\}.
$$

At zero frequency rotation is identity and reflection gives the scalar
sign. Average uniformly over the angle and equally over components. Use
sigma, pi, delta, phi, then explicit frequency, with g/u for inversion
parity $p_{\mathrm{inv}}=+1/-1$ when present and +/- only on sigma.
For a single atom use O(3) harmonic degree $\ell$, dimension $2\ell+1$,
inversion $(-1)^{\ell}$ for these scalar AOs. Combine all radial copies
of like degree and parity in the retained space. Only AO-supported sectors
are needed for continuous groups in a calculation.

## C. Retained metric, symmetry and filling

Use the [M3 reduction](../scf/hartree-fock.md#scf-eq-002). Require closure
of the retained space as functions (ignore only exact zero-norm differences).
In particular, preservation of S alone does not guarantee closure after a
nonzero cutoff. On this space

<a id="sym-eq-009"></a>
**Equation `SYM-EQ-009`**

$$
T_g^T S T_g=S,\quad A_g=X^T S T_g X,\quad \|T_gX-XA_g\|_S=0,\quad A_g^T A_g=I,\qquad \|Z\|_S^2\equiv\operatorname{Tr}(Z^T S Z).
$$

Here Z denotes any AO coefficient array in the norm. For each occupied
spin density and each physical Fock (including the ROHF coupling operator),

<a id="sym-eq-010"></a>
**Equation `SYM-EQ-010`**

$$
T_g P^{\sigma}T_g^T=P^{\sigma},\quad T_g^T F T_g=F,\quad
[A_g,\widetilde F]=[A_g,\widetilde P^{\sigma}]=0.
$$

Density equality in redundant AO coordinates means equality of kernels
(modulo null functions). Use orthonormal seeds in the first row range
and transfer rows. In complex species coordinates let $v$ denote columns
in the retained frame and $F_t$ the matrix mixing copies of the same species
(the multiplicity operator). Then

<a id="sym-eq-011"></a>
**Equation `SYM-EQ-011`**

$$
v^{[t]}_{bj}=E^{[t]}_{b1}v^{[t]}_{1j},\quad
(v^{[t]}_{bj})^\dagger\widetilde F v^{[w]}_{ck}=\delta_{tw}\delta_{bc}(F_t)_{jk}.
$$

Solve once per multiplicity block and repeat the eigenvectors across rows.
Conjugate blocks require the full [real paired form](../../derivations/symmetry/point-groups.md#sym-eq-110),
not two uncoupled real solves. Return real AO columns via X. The same
structure holds for invariant occupied projectors. For real species label
$t$ let $r_t$ be its real dimension, $m_t$ the retained copy count and
$n_t^{\sigma}$ the number of occupied spatial columns of that spin:

<a id="sym-eq-012"></a>
**Equation `SYM-EQ-012`**

$$
n_t^{\sigma}=r_t k_t^{\sigma},\quad k_t^{\sigma}\in\{0,\ldots,m_t\},\quad
\sum_t n_t^{\sigma}=N_{\sigma},\qquad \sum_t r_t m_t=K_{\mathrm r}.
$$

RHF uses identical occupied copies for both spins, UHF independent sets,
ROHF a common frame with beta contained in alpha. A multiplet is all rows
of one copy. Apply global aufbau (fill lowest energies first across species)
or explicit per-species counts to complete multiplets only. By owner decision, if global aufbau would partially
fill a multiplet, including a linear pair or atomic shell, automatically
restrict to a largest-order subgroup conjugate to D2h or one of its
subgroups. Resolve equivalent embeddings by the [axis rule](../../design/symmetry.md).
Every resulting real species has dimension one. Report the detected group,
reason and working subgroup. Explicit counts splitting a multiplet are
errors, never triggers for descent. A user may instead request a subgroup
before filling or disable symmetry. Keep M3 energies,
spin diagnostics, physical residuals and DIIS in the full retained frame.
Only spatially invariant spin densities are accessible. A constrained
solution cannot reach a spatially broken branch; convergence proves neither
stability nor that a lower-energy determinant does not exist.
