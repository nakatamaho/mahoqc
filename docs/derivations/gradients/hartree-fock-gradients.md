# Derivation of the Hartree–Fock nuclear gradient

M5 part B, independent derivation for review. Use the
[notation](../../formulation/notation.md#nuclear-derivatives-optimization-and-frequencies-proposed),
the [M3 formulation](../../formulation/scf/hartree-fock.md), the
[working notes](../../notes/gradients/m5-gradients-notes.md) and the normative
[specification](../../formulation/gradients/hartree-fock-gradients.md).
Orbitals and integrals are real. The setting is the M3 retained space: the
determinant is stationary in the span of the canonical orthogonalizer $X$,
which may have fewer columns than there are AOs.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GRD-EQ-101`](#grd-eq-101) | Energy as a function of nuclei and coefficients | [`GRD-EQ-101`](#grd-eq-101) |
| [`GRD-EQ-102`](#grd-eq-102) | First variation with respect to the coefficients | [`GRD-EQ-102`](#grd-eq-102) |
| [`GRD-EQ-103`](#grd-eq-103) | Total derivative split by the chain rule | [`GRD-EQ-103`](#grd-eq-103) |
| [`GRD-EQ-104`](#grd-eq-104) | Splitting the frame derivative | [`GRD-EQ-104`](#grd-eq-104) |
| [`GRD-EQ-105`](#grd-eq-105) | Metric constraint on the in-span part | [`GRD-EQ-105`](#grd-eq-105) |
| [`GRD-EQ-106`](#grd-eq-106) | Symmetric in-span part as an overlap-derivative trace | [`GRD-EQ-106`](#grd-eq-106) |
| [`GRD-EQ-107`](#grd-eq-107) | Reduction to the energy-weighted density at stationarity | [`GRD-EQ-107`](#grd-eq-107) |
| [`GRD-EQ-108`](#grd-eq-108) | First-order rotation of overlap eigenvectors | [`GRD-EQ-108`](#grd-eq-108) |
| [`GRD-EQ-109`](#grd-eq-109) | Complement term in eigenvector form | [`GRD-EQ-109`](#grd-eq-109) |
| [`GRD-EQ-110`](#grd-eq-110) | Nuclear repulsion derivative | [`GRD-EQ-110`](#grd-eq-110) |
| [`GRD-EQ-111`](#grd-eq-111) | Translational and rotational invariance identities | [`GRD-EQ-111`](#grd-eq-111) |
| [`GRD-EQ-112`](#grd-eq-112) | Differentiated point-group invariance | [`GRD-EQ-112`](#grd-eq-112) |

<a id="assumptions"></a>
## Assumptions

- <a id="grd-as-001"></a>**`GRD-AS-001` (stationary branch).** At the
  geometry of interest the determinant satisfies the M3 stationarity
  conditions exactly: [`RHF-EQ-002`](../../formulation/scf/hartree-fock.md#rhf-eq-002),
  [`UHF-EQ-002`](../../formulation/scf/hartree-fock.md#uhf-eq-002), or for
  ROHF the vanishing of every interclass derivative
  [`ROH-EQ-101`](../scf/hartree-fock.md#roh-eq-101). The branch depends
  differentiably on the nuclear positions near that geometry.
- <a id="grd-as-002"></a>**`GRD-AS-002` (locally constant retained set).**
  No overlap eigenvalue equals the cutoff $\tau_S$ at the geometry of
  interest, so the retained and dropped index sets of
  [`SCF-EQ-002`](../../formulation/scf/hartree-fock.md#scf-eq-002) are
  constant in a neighbourhood and every retained eigenvalue exceeds every
  dropped one.
- The assumptions of [`derivative-integrals.md`](derivative-integrals.md#assumptions).

When either assumption fails, the energy need not be differentiable: with a
change of the retained set the M3 energy jumps.

<a id="energy-function"></a>
## The energy as a function of nuclei and orbitals

Let $C^{\sigma}$ be AO coefficient matrices with occupation matrices
$n^{\sigma}$ (diagonal, entries zero or one), $P^{\sigma}=C^{\sigma}n^{\sigma}(C^{\sigma})^{T}$
and $P=P^{\alpha}+P^{\beta}$. RHF uses $C^{\alpha}=C^{\beta}$ and
$n^{\alpha}=n^{\beta}$; ROHF uses a common $C$ with nested occupations
([`ROH-EQ-001`](../../formulation/scf/hartree-fock.md#roh-eq-001)); UHF uses
independent sets. By [`UHF-EQ-003`](../../formulation/scf/hartree-fock.md#uhf-eq-003),
which contains [`RHF-EQ-001`](../../formulation/scf/hartree-fock.md#rhf-eq-001)
for $P^{\alpha}=P^{\beta}=P/2$, and the density contraction of
[`SCF-EQ-101`](../scf/hartree-fock.md#scf-eq-101):

<a id="grd-eq-101"></a>
**Equation `GRD-EQ-101`**

$$
\mathcal E(\mathbf R,C)=E_{\mathrm{nuc}}+\sum_{\mu\nu}P_{\mu\nu}h_{\mu\nu}+\frac12\sum_{\mu\nu\lambda\kappa}(\mu\nu\vert\lambda\kappa)\Big[P_{\mu\nu}P_{\lambda\kappa}-\sum_{\sigma}P^{\sigma}_{\mu\lambda}P^{\sigma}_{\nu\kappa}\Big].
$$

The exchange term is $\operatorname{Tr}(P^{\sigma}\mathcal K[P^{\sigma}])=\sum P^{\sigma}_{\nu\mu}P^{\sigma}_{\lambda\kappa}(\mu\lambda\vert\nu\kappa)$
relabelled with $\nu\leftrightarrow\lambda$ and the symmetry of $P^{\sigma}$.
The nuclei enter through $E_{\mathrm{nuc}}$, $h$, the repulsion integrals and,
through the admissible coefficients, $S$. Holding $C$ fixed and
differentiating gives the explicit part
[`GRD-EQ-002`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-002).
Its one-electron term contains the operator-center (Hellmann–Feynman) part of
[`DRV-EQ-005`](../../formulation/gradients/derivative-integrals.md#drv-eq-005)
and the basis-function terms; the latter, together with the overlap term
derived below, form the wave-function force of Pulay (1969), Eq. (2), p. 199.

For fixed nuclei, a variation of the coefficients changes each spin density
by $\delta P^{\sigma}=\delta C^{\sigma}n^{\sigma}(C^{\sigma})^{T}+C^{\sigma}n^{\sigma}(\delta C^{\sigma})^{T}$.
The derivative of the quadratic form is
$\sum_{\sigma}\operatorname{Tr}(F^{\sigma}\delta P^{\sigma})$ with the spin
Fock matrices of [`UHF-EQ-001`](../../formulation/scf/hartree-fock.md#uhf-eq-001)
(in RHF both equal $F$). With $F^{\sigma}$ symmetric,

<a id="grd-eq-102"></a>
**Equation `GRD-EQ-102`**

$$
\delta\mathcal E=2\sum_{\sigma}\operatorname{Tr}\big((\delta C^{\sigma})^{T}F^{\sigma}C^{\sigma}n^{\sigma}\big).
$$

In ROHF the common $C$ appears in both spin terms with its own $n^{\sigma}$.

<a id="chain-rule"></a>
## Chain rule in the retained space

Admissible coefficients are $C^{\sigma}=X\widetilde C^{\sigma}$ with
$\widetilde C^{\sigma}$ square orthogonal of order $K_{\mathrm r}$ (all
retained columns, occupied and virtual) and $X(\mathbf R)$ any frame of the
retained span with $X^{T}SX=I$. The energy depends on the retained span, not
on the frame chosen in it, because a change of frame is absorbed by
$\widetilde C^{\sigma}$. Under [`GRD-AS-002`](#grd-as-002) the span is a
spectral subspace of $S$ isolated from the rest of the spectrum and depends
differentiably on the nuclei, so a differentiable frame exists. Write a
prime for $\partial/\partial R_{A,\iota}$. Then
$E(\mathbf R)=\mathcal E(\mathbf R,X\widetilde C)$ at the stationary
$\widetilde C(\mathbf R)$ and

<a id="grd-eq-103"></a>
**Equation `GRD-EQ-103`**

$$
\frac{\mathrm{d}E}{\mathrm{d}R_{A,\iota}}=\frac{\partial\mathcal E}{\partial R_{A,\iota}}\bigg\vert_{C}+2\sum_{\sigma}\operatorname{Tr}\big((X'\widetilde C^{\sigma})^{T}F^{\sigma}C^{\sigma}n^{\sigma}\big)+2\sum_{\sigma}\operatorname{Tr}\big((X\widetilde C^{\sigma\prime})^{T}F^{\sigma}C^{\sigma}n^{\sigma}\big).
$$

**Orbital response.** Orthogonality of $\widetilde C^{\sigma}$ gives
$\widetilde C^{\sigma\prime}=\widetilde C^{\sigma}A^{\sigma}$ with $A^{\sigma}$
antisymmetric (a common $A$ in ROHF and RHF). The last term of
[`GRD-EQ-103`](#grd-eq-103) is then the first-order energy change along the
orbital rotation generated by $A^{\sigma}$, which vanishes by
[`GRD-AS-001`](#grd-as-001): for RHF and UHF by the commutator form
[`SCF-EQ-102`](../scf/hartree-fock.md#scf-eq-102), for ROHF by the shared
rotation derivative [`ROH-EQ-101`](../scf/hartree-fock.md#roh-eq-101). The
orbital response is therefore never needed (Pulay 1969, p. 199, first
displayed equation of Sec. 2).

**Frame derivative.** Let $\Pi_S=XX^{T}S$, the $S$-orthogonal projector onto
the retained span; for the canonical frame $\Pi_S=U_{\mathrm r}U_{\mathrm r}^{T}$
and $I-\Pi_S=U_{\mathrm d}U_{\mathrm d}^{T}$, where $U_{\mathrm d}$ holds the
dropped overlap eigenvectors. Split

<a id="grd-eq-104"></a>
**Equation `GRD-EQ-104`**

$$
X'=XY+U_{\mathrm d}Z,\qquad Y=X^{T}SX',\qquad Z=U_{\mathrm d}^{T}X'.
$$

Because $X^{T}SU_{\mathrm d}=0$, differentiating $X^{T}SX=I$ leaves only the
in-span part:

<a id="grd-eq-105"></a>
**Equation `GRD-EQ-105`**

$$
Y+Y^{T}=-X^{T}S^{(A\iota)}X .
$$

<a id="in-span-part"></a>
## The in-span part and the energy-weighted density

Insert $XY\widetilde C^{\sigma}$ into the second term of
[`GRD-EQ-103`](#grd-eq-103) and write $M^{\sigma}=(\widetilde C^{\sigma})^{T}Y\widetilde C^{\sigma}$
and $F^{\sigma}_{\mathrm{MO}}=(C^{\sigma})^{T}F^{\sigma}C^{\sigma}$. The term
is $2\sum_{\sigma}\operatorname{Tr}((M^{\sigma})^{T}F^{\sigma}_{\mathrm{MO}}n^{\sigma})$.
Decompose $M^{\sigma}$ into its antisymmetric part, which has the form of an
orbital rotation and drops out by [`GRD-AS-001`](#grd-as-001) as above, and
its symmetric part $-\tfrac12(C^{\sigma})^{T}S^{(A\iota)}C^{\sigma}$ from
[`GRD-EQ-105`](#grd-eq-105). Since $S^{(A\iota)}$ is symmetric only the
symmetric part of the matrix paired with it contributes:

<a id="grd-eq-106"></a>
**Equation `GRD-EQ-106`**

$$
2\sum_{\sigma}\operatorname{Tr}\big((M^{\sigma})^{T}F^{\sigma}_{\mathrm{MO}}n^{\sigma}\big)=-\operatorname{Tr}\big(S^{(A\iota)}\widehat\Omega\big),\qquad \widehat\Omega=\frac12\sum_{\sigma}C^{\sigma}\big(F^{\sigma}_{\mathrm{MO}}n^{\sigma}+n^{\sigma}F^{\sigma}_{\mathrm{MO}}\big)(C^{\sigma})^{T}.
$$

Entry $pq$ of $\tfrac12(F n+nF)-nFn$ is
$F_{pq}\big[\tfrac12(n_p+n_q)-n_pn_q\big]$, which is $\tfrac12F_{pq}$ when
exactly one of $p,q$ is occupied in that spin and zero otherwise. Hence

<a id="grd-eq-107"></a>
**Equation `GRD-EQ-107`**

$$
\widehat\Omega-\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}=\frac12\sum_{\sigma}\sum_{p,q}\big(n^{\sigma}_{p}-n^{\sigma}_{q}\big)^{2}F^{\sigma}_{pq} \mathbf c^{\sigma}_{p}(\mathbf c^{\sigma}_{q})^{T},
$$

where $\mathbf c^{\sigma}_{p}$ is column $p$ of $C^{\sigma}$ and
$C^{\sigma}n^{\sigma}F^{\sigma}_{\mathrm{MO}}n^{\sigma}(C^{\sigma})^{T}=P^{\sigma}F^{\sigma}P^{\sigma}$
was used. For RHF and UHF the right-hand side contains only occupied–virtual
entries of each $F^{\sigma}_{\mathrm{MO}}$, which vanish at stationarity.
For ROHF order the classes closed, open, virtual. For $p$ in a class not
after that of $q$, $n^{\sigma}_{p}-n^{\sigma}_{q}\in\{0,1\}$, so the square
equals the difference itself and the sum over spins of each unequal-class
block is exactly the combination of [`ROH-EQ-101`](../scf/hartree-fock.md#roh-eq-101):
$F^{\beta}$ closed–open, $F^{\alpha}+F^{\beta}$ closed–virtual and
$F^{\alpha}$ open–virtual, all zero at stationarity. Thus at a stationary
determinant the in-span part equals $-\operatorname{Tr}(\Omega S^{(A\iota)})$
with $\Omega=\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}$, which is
[`GRD-EQ-003`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-003).

For RHF, $\Omega=\tfrac12PFP$, and with canonical orbitals
$\Omega_{\mu\nu}=2\sum_{i}\epsilon_{i}C_{\mu i}C_{\nu i}$. Compare Pulay
(1969), Eq. (6), p. 200: the particular derivative
$\partial D/\partial q=-D(\partial S/\partial q)D$ with his $D=P/2$ gives the
same trace. For ROHF, $\Omega$ is not built from the Roothaan operator
$F_{\mathrm R}$ but from the two physical spin Focks.

<a id="complement-part"></a>
## The complement part of a truncated retained space

Insert $U_{\mathrm d}Z\widetilde C^{\sigma}$ into the second term of
[`GRD-EQ-103`](#grd-eq-103). From $\widetilde C^{\sigma}=X^{T}SC^{\sigma}$
and $XX^{T}SC^{\sigma}=C^{\sigma}$ one has
$X\widetilde C^{\sigma}n^{\sigma}(\widetilde C^{\sigma})^{T}=P^{\sigma}SX$, so
the term equals $2\sum_{\sigma}\operatorname{Tr}(Z^{T}U_{\mathrm d}^{T}F^{\sigma}P^{\sigma}SX)$.
For the canonical frame $X=U_{\mathrm r}\operatorname{diag}(s_{\mathrm r}^{-1/2})$
we have $Z=U_{\mathrm d}^{T}U_{\mathrm r}'\operatorname{diag}(s_{\mathrm r}^{-1/2})$
and $SX=U_{\mathrm r}\operatorname{diag}(s_{\mathrm r}^{1/2})$; the two
diagonal factors cancel under the trace. Differentiating
$S\mathbf u_{j}=s_{j}\mathbf u_{j}$ and projecting on a dropped eigenvector
$\mathbf u_{j'}$ gives the cross block of the eigenvector derivative:

<a id="grd-eq-108"></a>
**Equation `GRD-EQ-108`**

$$
\mathbf u_{j'}^{T}\mathbf u_{j}'=\frac{\mathbf u_{j'}^{T}S^{(A\iota)}\mathbf u_{j}}{s_{j}-s_{j'}},\qquad j\ \mathrm{retained},\ j'\ \mathrm{dropped}.
$$

The denominator is positive by [`GRD-AS-002`](#grd-as-002). Hence

<a id="grd-eq-109"></a>
**Equation `GRD-EQ-109`**

$$
2\sum_{\sigma}\operatorname{Tr}\big((U_{\mathrm d}Z\widetilde C^{\sigma})^{T}F^{\sigma}C^{\sigma}n^{\sigma}\big)=2\sum_{\sigma}\sum_{j\ \mathrm{ret}}\sum_{j'\ \mathrm{drop}}\frac{\big(\mathbf u_{j'}^{T}S^{(A\iota)}\mathbf u_{j}\big)\big(\mathbf u_{j'}^{T}F^{\sigma}P^{\sigma}\mathbf u_{j}\big)}{s_{j}-s_{j'}} .
$$

This is [`GRD-EQ-004`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-004).
The expression depends only on the retained and dropped spectral subspaces:
a rotation of eigenvectors within a degenerate group of retained (or of
dropped) eigenvalues leaves it unchanged, so individual eigenvectors need
not be differentiable. Without truncation the dropped set is empty and the
term vanishes. It measures how the AO Fock matrix couples the occupied space
to the discarded directions while those directions rotate with the
geometry; the [M3 rectangular example](../scf/hartree-fock.md#orthogonalization-truncation-and-stationarity)
shows that this coupling is nonzero in general.

<a id="nuclear-repulsion"></a>
## Nuclear repulsion

From [`GEO-EQ-004`](../../formulation/system/molecular-system.md#geo-eq-004)
and $\partial R_{AB}/\partial R_{A,\iota}=(R_{A,\iota}-R_{B,\iota})/R_{AB}$:

<a id="grd-eq-110"></a>
**Equation `GRD-EQ-110`**

$$
\frac{\partial E_{\mathrm{nuc}}}{\partial R_{A,\iota}}=\sum_{B\ne A}Z_AZ_B\frac{\partial R_{AB}^{-1}}{\partial R_{A,\iota}}=-\sum_{B\ne A}Z_AZ_B\frac{R_{A,\iota}-R_{B,\iota}}{R_{AB}^{3}} .
$$

This is [`GRD-EQ-001`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-001).

<a id="invariances"></a>
## Translational, rotational and point-group invariance

A common translation of all nuclei changes no integral and no overlap
eigenvalue, so the retained set and the energy are unchanged. For a rotation
$Q$ about any point $\mathbf o$, each complete shell of real solid harmonics
transforms by an orthogonal matrix, so $S$ is transformed by an orthogonal
similarity, its eigenvalues are unchanged and the retained space is carried
along; for Cartesian shells the transformation is not orthogonal, the
overlap eigenvalues change, and invariance is guaranteed only without
truncation (the energy then depends on the full AO span, which is
rotation invariant). Differentiating $E(\mathbf R_1+\tau\mathbf e_{\iota},\ldots)=E(\mathbf R)$
and $E(\mathbf o+\exp(t[\mathbf e_{\iota'}]_{\times})(\mathbf R_A-\mathbf o),\ldots)=E(\mathbf R)$
at zero, with $[\mathbf e_{\iota'}]_{\times}$ the cross-product matrix of the axis $\mathbf e_{\iota'}$, gives

<a id="grd-eq-111"></a>
**Equation `GRD-EQ-111`**

$$
\sum_{A}\mathbf g_{A}=\mathbf 0,\qquad \mathbf e_{\iota'}\cdot\sum_{A}(\mathbf R_A-\mathbf o)\times\mathbf g_{A}=0\ \ \text{for}\ \iota'\in\{x,y,z\},
$$

with $\mathbf g_{A}$ the gradient of nucleus $A$. The torque identity is
independent of $\mathbf o$ once the force sum vanishes. Compare MEST, p. 123,
following Eq. (4.2.73). The translational identity also holds term by term:
the nuclear term is a sum of antisymmetric pair contributions, and each
electronic term of [`GRD-EQ-005`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-005)
sums to zero by [`DRV-EQ-008`](../../formulation/gradients/derivative-integrals.md#drv-eq-008)
(the complement term because its only nuclear derivative is $S^{(A\iota)}$).

Let $(Q_g,\pi_g)$ belong to the point group of
[`SYM-EQ-001`](../../formulation/symmetry/point-groups.md#sym-eq-001) and let
the branch be mapped onto itself (invariant spin densities,
[`SYM-EQ-010`](../../formulation/symmetry/point-groups.md#sym-eq-010)). The
map $\Phi_g$ that sends a configuration to the one with
$\mathbf R'_{\pi_g(A)}=\mathbf o+Q_g(\mathbf R_A-\mathbf o)$ fixes the
geometry, and by continuity of the branch $E(\Phi_g(\mathbf R))=E(\mathbf R)$
nearby. Only $\mathbf R'_{\pi_g(A)}$ depends on $\mathbf R_A$, with
derivative $Q_g\mathbf e_{\iota}$ along $R_{A,\iota}$; differentiating at the
fixed geometry,

<a id="grd-eq-112"></a>
**Equation `GRD-EQ-112`**

$$
\frac{\partial E(\Phi_g(\mathbf R))}{\partial R_{A,\iota}}=\mathbf g_{\pi_g(A)}\cdot Q_g\mathbf e_{\iota}=g_{A\iota}\quad\Longrightarrow\quad Q_g^{T}\mathbf g_{\pi_g(A)}=\mathbf g_{A},
$$

which is [`GRD-EQ-007`](../../formulation/gradients/hartree-fock-gradients.md#grd-eq-007).
For a branch that breaks the spatial symmetry (possible when symmetry is
disabled), the image branch is a different stationary point and no such
relation is implied.

<a id="accuracy-at-finite-convergence"></a>
## Accuracy at finite convergence

The formula uses [`GRD-AS-001`](#grd-as-001) twice: to drop the orbital
response and to drop the antisymmetric in-span part. At a determinant with a
nonzero residual [`SCF-EQ-004`](../../formulation/scf/hartree-fock.md#scf-eq-004),
both omitted terms are traces of the residual against the corresponding
generators, so the error of the evaluated gradient is first order in the
residual, whereas the energy error is second order.
The coefficient involves the orbital response, which M5 does not compute;
the gradient error per scalar type is therefore measured, not bounded a
priori (see the [verification plan](../../verification/gradients.md#precision-per-type)).

## Symbolic verification (planned)

A planned program `tools/symbolic/verify_hf_gradient.py` is to check, with
exact rational matrices and symbolic integrals constrained only by the real
permutation symmetry, the transformations
[`GRD-EQ-101`](#grd-eq-101) → [`GRD-EQ-102`](#grd-eq-102),
[`GRD-EQ-106`](#grd-eq-106) → [`GRD-EQ-107`](#grd-eq-107) for RHF, UHF and
ROHF occupation patterns, and [`GRD-EQ-108`](#grd-eq-108) for a symbolic
one-parameter family of overlap matrices. Assumptions: real symmetric
matrices, positive-definite overlap, zero or one occupations, nested ROHF
occupations, and distinct retained and dropped eigenvalues.
