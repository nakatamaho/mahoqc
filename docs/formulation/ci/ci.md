# Determinant configuration interaction

M7 normative specification, reviewed and judged on 2026-12-19;
accepted by the owner on 2026-12-23. See [notation](../notation.md#ci-notation), the
[derivation](../../derivations/ci/ci.md), the [design](../../design/ci.md),
the [verification plan](../../verification/ci.md) and the
[working notes](../../notes/ci/m7-ci-notes.md). All energies are in hartree.
The owner decisions of 2026-12-19, the owner decisions on the review of the
same day and the items settled in review are listed in the
[notes](../../notes/ci/m7-ci-notes.md#scope).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CI-EQ-001`](#ci-eq-001) | Active electron counts for a requested projection | [`CI-EQ-001`](#ci-eq-001) |
| [`CI-EQ-002`](#ci-eq-002) | Inactive Fock matrix and core energy | [`CI-EQ-002`](#ci-eq-002) |
| [`CI-EQ-003`](#ci-eq-003) | Active-space Hamiltonian | [`CI-EQ-003`](#ci-eq-003) |
| [`DET-EQ-001`](#det-eq-001) | Strings and canonical determinants | [`DET-EQ-001`](#det-eq-001) |
| [`DET-EQ-002`](#det-eq-002) | String replacement phase | [`DET-EQ-002`](#det-eq-002) |
| [`DET-EQ-003`](#det-eq-003) | Hamiltonian action on a coefficient array | [`DET-EQ-003`](#det-eq-003) |
| [`DET-EQ-004`](#det-eq-004) | Diagonal element | [`DET-EQ-004`](#det-eq-004) |
| [`DET-EQ-005`](#det-eq-005) | Abelian labels and block selection | [`DET-EQ-005`](#det-eq-005) |
| [`SPN-EQ-001`](#spn-eq-001) | Total spin in string form | [`SPN-EQ-001`](#spn-eq-001) |
| [`SPN-EQ-002`](#spn-eq-002) | Spin completeness and spin-resolved dimension | [`SPN-EQ-002`](#spn-eq-002) |
| [`SPN-EQ-003`](#spn-eq-003) | Spin projector | [`SPN-EQ-003`](#spn-eq-003) |
| [`SPN-EQ-004`](#spn-eq-004) | Spin of a computed root | [`SPN-EQ-004`](#spn-eq-004) |
| [`CI-EQ-004`](#ci-eq-004) | Class sectors and the four models | [`CI-EQ-004`](#ci-eq-004) |
| [`CI-EQ-005`](#ci-eq-005) | Roots of requested spin and label | [`CI-EQ-005`](#ci-eq-005) |
| [`CI-EQ-006`](#ci-eq-006) | Joint spin and energy resolution inside a cluster | [`CI-EQ-006`](#ci-eq-006) |
| [`DAV-EQ-001`](#dav-eq-001) | Subspace Ritz pairs and residuals | [`DAV-EQ-001`](#dav-eq-001) |
| [`DAV-EQ-002`](#dav-eq-002) | Projected preconditioned correction | [`DAV-EQ-002`](#dav-eq-002) |
| [`DAV-EQ-003`](#dav-eq-003) | Spin-averaged preconditioner diagonal | [`DAV-EQ-003`](#dav-eq-003) |
| [`CI-EQ-008`](#ci-eq-008) | Rotation generators over the active orbitals | [`CI-EQ-008`](#ci-eq-008) |
| [`CI-EQ-009`](#ci-eq-009) | Required level structure of the generators | [`CI-EQ-009`](#ci-eq-009) |
| [`CI-EQ-010`](#ci-eq-010) | Many-electron generators, commutators and block map | [`CI-EQ-010`](#ci-eq-010) |
| [`CI-EQ-011`](#ci-eq-011) | Angular-momentum values of a root | [`CI-EQ-011`](#ci-eq-011) |
| [`CI-EQ-012`](#ci-eq-012) | Integer recovery, acceptance and label consistency | [`CI-EQ-012`](#ci-eq-012) |
| [`CI-EQ-013`](#ci-eq-013) | Angular-momentum resolution inside a cluster | [`CI-EQ-013`](#ci-eq-013) |
| [`CI-EQ-007`](#ci-eq-007) | Integral-file records | [`CI-EQ-007`](#ci-eq-007) |

## Scope

Determinant-based configuration interaction: CIS for excited states, CISD,
CASCI and full CI (owner decision of 2026-12-19). Orbitals are those of a
converged M3 RHF or ROHF solution under [CI-AS-001](../../derivations/ci/ci.md#assumptions).
CI on UHF orbitals is out of scope: an unrestricted determinant has
different spatial orbitals for the two spins, the string spaces of the two
spins would not share an orbital set, and none of the spin results below
would apply. The expansion is in determinants of one requested projection
$\mathcal M_S$; there is no configuration-state-function basis. Orbitals are
never reoptimized (no CASSCF), and no perturbative or size-extensivity
correction is applied.

## Orbitals, counts and Hamiltonian

The retained MOs are split into an inactive set $\mathcal I$, an active set
$\mathcal A$ with $n_{\mathcal A}$ orbitals, and secondary orbitals. The
inactive orbitals are doubly occupied in every determinant, the secondary
ones empty. For a system of $N$ electrons and a requested projection,

<a id="ci-eq-001"></a>
**Equation `CI-EQ-001`**

$$
N_{\mathcal A}=N-2|\mathcal I|,\qquad
N^{\mathcal A}_{\alpha}=\tfrac12N_{\mathcal A}+\mathcal M_S,\qquad
N^{\mathcal A}_{\beta}=\tfrac12N_{\mathcal A}-\mathcal M_S,\qquad
0\le N^{\mathcal A}_{\sigma}\le n_{\mathcal A}.
$$

The requested total spin $\mathcal S$ and projection must satisfy
$|\mathcal M_S|\le\mathcal S$ and $\mathcal S-\mathcal M_S\in\mathbb Z$, and
$N^{\mathcal A}_{\sigma}$ must be integers.

| Model | Inactive $\mathcal I$ | Active $\mathcal A$ |
| --- | --- | --- |
| CIS, CISD, full CI | The frozen core: the $f$ lowest doubly occupied orbitals, whole levels | All other retained orbitals |
| CASCI | The $(N-N_{\mathcal A})/2$ lowest doubly occupied orbitals, whole levels | The remaining occupied orbitals and the lowest virtual orbitals, $n_{\mathcal A}$ in all, whole levels |

$f=0$ is the default (owner decision: one integer count as in MP2,
default all electrons). Full CI with a frozen core is CASCI with the same
inactive set and every other orbital active. Levels and their order follow
the [design](../../design/ci.md#orbital-selection). With the MO core
Hamiltonian $h_{pq}=\sum_{\mu\nu}C_{\mu p}h_{\mu\nu}C_{\nu q}$, the MO
integrals $(pq|rs)$ obtained by inserting [`NOT-EQ-005`](../notation.md#not-eq-005)
into [`NOT-EQ-007`](../notation.md#not-eq-007) for the one restricted
coefficient matrix $C$, and the nuclear repulsion $E_{\mathrm{nuc}}$ of
[`GEO-EQ-004`](../system/molecular-system.md#geo-eq-004):

<a id="ci-eq-002"></a>
**Equation `CI-EQ-002`**

$$
F^{\mathcal I}_{pq}=h_{pq}+\sum_{i\in\mathcal I}\left[2(pq|ii)-(pi|iq)\right],\qquad
E_{\mathrm{core}}=E_{\mathrm{nuc}}+\sum_{i\in\mathcal I}\left(h_{ii}+F^{\mathcal I}_{ii}\right).
$$

In AO form $F^{\mathcal I}=C^T(h+2\mathcal J[P_{\mathcal I}]-\mathcal K[P_{\mathcal I}])C$
with the unit-occupation inactive density $P_{\mathcal I}=C_{\mathcal I}C_{\mathcal I}^T$
and the maps of [`SCF-EQ-001`](../scf/hartree-fock.md#scf-eq-001); this AO
matrix is the RHF Fock matrix of [`RHF-EQ-001`](../scf/hartree-fock.md#rhf-eq-001)
for the total density $2P_{\mathcal I}$, and the inactive energy
$E_{\mathcal I}=E_{\mathrm{core}}-E_{\mathrm{nuc}}$ is its electronic energy
$E_1+E_2$ ([`CI-EQ-101`](../../derivations/ci/ci.md#ci-eq-101)). Without
inactive orbitals $F^{\mathcal I}=h$ and $E_{\mathrm{core}}=E_{\mathrm{nuc}}$.
With $\hat E_{pq}=\sum_{\sigma}a_{p\sigma}^{\dagger}a_{q\sigma}$ over active
orbitals ([`CI-EQ-101`](../../derivations/ci/ci.md#ci-eq-101)),

<a id="ci-eq-003"></a>
**Equation `CI-EQ-003`**

$$
\hat H_{\mathcal A}=E_{\mathrm{core}}+\sum_{p,q\in\mathcal A}F^{\mathcal I}_{pq}\hat E_{pq}
+\frac12\sum_{p,q,r,s\in\mathcal A}(pq|rs)\left(\hat E_{pq}\hat E_{rs}-\delta_{qr}\hat E_{ps}\right).
$$

## Determinants

Number the active orbitals $1,\ldots,n_{\mathcal A}$ in the
[design order](../../design/ci.md#orbital-selection). A string $I_{\sigma}$
is a set of $N^{\mathcal A}_{\sigma}$ active orbitals written in increasing
order; all alpha spin orbitals precede all beta ones:

<a id="det-eq-001"></a>
**Equation `DET-EQ-001`**

$$
|I_{\alpha}I_{\beta}\rangle=\Big(\prod_{p\in I_{\alpha}}^{\rightarrow}a_{p\alpha}^{\dagger}\Big)\Big(\prod_{q\in I_{\beta}}^{\rightarrow}a_{q\beta}^{\dagger}\Big)|\mathrm{vac}\rangle,\qquad
|\Psi\rangle=\sum_{I_{\alpha}I_{\beta}}c_{I_{\alpha}I_{\beta}}|I_{\alpha}I_{\beta}\rangle .
$$

The arrows mean increasing orbital number from left to right; inactive
orbitals are not written. A CI space is a set $\mathcal D$ of pairs
$(I_{\alpha},I_{\beta})$. With $\hat E^{\sigma}_{pq}=a_{p\sigma}^{\dagger}a_{q\sigma}$,
$p\ne q$, $q\in J_{\sigma}$ and $p\notin J_{\sigma}$
([`DET-EQ-104`](../../derivations/ci/ci.md#det-eq-104)):

<a id="det-eq-002"></a>
**Equation `DET-EQ-002`**

$$
\hat E^{\sigma}_{pq}|J_{\sigma}\rangle=\varepsilon_{pq}(J_{\sigma})\,|(J_{\sigma}\setminus\{q\})\cup\{p\}\rangle,\qquad
\varepsilon_{pq}(J_{\sigma})=(-1)^{\left|J_{\sigma}\cap(\min(p,q),\max(p,q))\right|}.
$$

$\hat E^{\beta}_{pq}$ acting on a determinant takes no sign from the alpha
string. The Hamiltonian action $y=Hc$ on the coefficients of $\mathcal D$,
restricted back to $\mathcal D$, is ([`DET-EQ-105`](../../derivations/ci/ci.md#det-eq-105))

<a id="det-eq-003"></a>
**Equation `DET-EQ-003`**

$$
\begin{aligned}
y_{I_{\alpha}I_{\beta}}={}&E_{\mathrm{core}}c_{I_{\alpha}I_{\beta}}
+\sum_{J_{\alpha}}\langle I_{\alpha}|\hat G^{\alpha}|J_{\alpha}\rangle c_{J_{\alpha}I_{\beta}}
+\sum_{J_{\beta}}\langle I_{\beta}|\hat G^{\beta}|J_{\beta}\rangle c_{I_{\alpha}J_{\beta}}\\
&+\sum_{pqrs}(pq|rs)\sum_{J_{\alpha}J_{\beta}}\langle I_{\alpha}|\hat E^{\alpha}_{pq}|J_{\alpha}\rangle\langle I_{\beta}|\hat E^{\beta}_{rs}|J_{\beta}\rangle c_{J_{\alpha}J_{\beta}},\\
\hat G^{\sigma}={}&\sum_{pq}h^{\mathrm{eff}}_{pq}\hat E^{\sigma}_{pq}+\frac12\sum_{pqrs}(pq|rs)\hat E^{\sigma}_{pq}\hat E^{\sigma}_{rs},\qquad
h^{\mathrm{eff}}_{pq}=F^{\mathcal I}_{pq}-\frac12\sum_{r}(pr|rq).
\end{aligned}
$$

Sums over $J_{\sigma}$ run over strings for which the pair lies in
$\mathcal D$; the intermediate string of a same-spin product is any string.
The diagonal element with spatial occupations $n_p$ and spin occupations
$n_{p\sigma}$ is ([`DET-EQ-106`](../../derivations/ci/ci.md#det-eq-106))

<a id="det-eq-004"></a>
**Equation `DET-EQ-004`**

$$
H_{\Theta\Theta}=E_{\mathrm{core}}+\sum_{p}n_pF^{\mathcal I}_{pp}+\frac12\sum_{pq}n_pn_q(pp|qq)
-\frac12\sum_{\sigma}\sum_{pq}n_{p\sigma}n_{q\sigma}(pq|qp).
$$

Under [CI-AS-002](../../derivations/ci/ci.md#assumptions) let $\Gamma_p$ be
the Abelian label of active orbital $p$. The label of a string and of a
determinant, and the selection rule ([`DET-EQ-107`](../../derivations/ci/ci.md#det-eq-107)), are

<a id="det-eq-005"></a>
**Equation `DET-EQ-005`**

$$
\Gamma(I_{\sigma})=\bigotimes_{p\in I_{\sigma}}\Gamma_p,\qquad
\Gamma(I_{\alpha}I_{\beta})=\Gamma(I_{\alpha})\otimes\Gamma(I_{\beta}),\qquad
\langle\Theta|\hat H_{\mathcal A}|\Theta'\rangle=0\ \text{unless}\ \Gamma(\Theta)=\Gamma(\Theta').
$$

A calculation for target label $\Gamma_{\mathrm t}$ uses only the pairs
with $\Gamma(I_{\alpha})\otimes\Gamma(I_{\beta})=\Gamma_{\mathrm t}$. With
symmetry disabled $\mathcal H$ is the identity group and every label is $A$.

## Spin

With $\hat N_{\beta}$ the active beta number operator, on a space of fixed
$\mathcal M_S$ ([`SPN-EQ-101`](../../derivations/ci/ci.md#spn-eq-101)):

<a id="spn-eq-001"></a>
**Equation `SPN-EQ-001`**

$$
\hat{\mathcal S}_z=\mathcal M_S,\qquad
\hat{\mathcal S}^2=\hat N_{\beta}+\mathcal M_S(\mathcal M_S+1)-\sum_{p,q\in\mathcal A}\hat E^{\alpha}_{qp}\hat E^{\beta}_{pq}.
$$

Inactive orbitals are closed shells and contribute nothing. A
configuration $\Phi$ is a list of spatial occupations; $\mathcal F_{\Phi}(\mathcal M_S)$
is the span of its determinants of projection $\mathcal M_S$, and $k_{\Phi}$
its number of singly occupied orbitals. Every space of this specification is
**spin complete**, a direct sum of whole spaces $\mathcal F_{\Phi}(\mathcal M_S)$
([`SPN-EQ-102`](../../derivations/ci/ci.md#spn-eq-102)). For such a space
$\mathcal D$ and label $\Gamma_{\mathrm t}$, the number of spin-$\mathcal S$
states is ([`SPN-EQ-103`](../../derivations/ci/ci.md#spn-eq-103))

<a id="spn-eq-002"></a>
**Equation `SPN-EQ-002`**

$$
\mathcal D=\bigoplus_{\Phi\in\mathcal C}\mathcal F_{\Phi}(\mathcal M_S),\qquad
d_{\mathcal S}(\mathcal D,\Gamma_{\mathrm t})=\sum_{\Phi\in\mathcal C}^{\Gamma(\Phi)=\Gamma_{\mathrm t}}\left[\binom{k_{\Phi}}{k_{\Phi}/2-\mathcal S}-\binom{k_{\Phi}}{k_{\Phi}/2-\mathcal S-1}\right].
$$

Binomials with a negative lower entry are zero; a configuration with
$k_{\Phi}/2-\mathcal S$ not a nonnegative integer contributes zero. Let
$\Sigma$ be the spins present, $|\mathcal M_S|\le\mathcal S'\le\mathcal S_{\max}$
with $\mathcal S'-\mathcal M_S$ integral and $\mathcal S_{\max}=\max_{\Phi}k_{\Phi}/2$.
The spin projector, its factors ordered as in
[`SPN-EQ-105`](../../derivations/ci/ci.md#spn-eq-105) (upper factors in decreasing
$\mathcal S'$, then lower factors in increasing $\mathcal S'$), is

<a id="spn-eq-003"></a>
**Equation `SPN-EQ-003`**

$$
\mathcal P_{\mathcal S}=\prod_{\mathcal S'\in\Sigma\setminus\{\mathcal S\}}\frac{\hat{\mathcal S}^2-\mathcal S'(\mathcal S'+1)}{\mathcal S(\mathcal S+1)-\mathcal S'(\mathcal S'+1)},\qquad
\mathcal P_{\mathcal S}^2=\mathcal P_{\mathcal S}=\mathcal P_{\mathcal S}^T,\qquad
\operatorname{rank}\mathcal P_{\mathcal S}=d_{\mathcal S}(\mathcal D,\Gamma_{\mathrm t}).
$$

For a normalized computed root $x_k$ define its spin expectation and the
spin it is assigned:

<a id="spn-eq-004"></a>
**Equation `SPN-EQ-004`**

$$
s_k=x_k^T\hat{\mathcal S}^2x_k,\qquad
\mathcal S_k=\tfrac12\left(\sqrt{1+4s_k}-1\right),\qquad
\text{accepted as spin }\mathcal S\iff|s_k-\mathcal S(\mathcal S+1)|\le\tau_{\mathcal S^2}.
$$

The tolerance $\tau_{\mathcal S^2}$ is a [design threshold](../../design/ci.md#thresholds).
Because every space is spin complete, deviations measure only numerical
error; a root outside the tolerance is a numerical failure, not a state of
mixed spin.

## Models

Let the active orbitals of a truncated model be classified by the reference
determinant as closed $\mathcal A_{\mathrm c}$, open $\mathcal A_{\mathrm o}$
(ROHF only) and virtual $\mathcal A_{\mathrm v}$. For a determinant let
$h_{\mathrm c}=2|\mathcal A_{\mathrm c}|-n_{\mathrm c}$ be the closed-class
holes and $n_{\mathrm v}$ the virtual-class electrons. The excitation level
is $L=\max(h_{\mathrm c},n_{\mathrm v})$ ([`CI-EQ-103`](../../derivations/ci/ci.md#ci-eq-103)),
and a **sector** is a set of determinants with the same class occupations
per spin ([`CI-EQ-102`](../../derivations/ci/ci.md#ci-eq-102)). Let
$\mathcal S_{\mathrm{ref}}$ be the spin of the reference: zero for RHF, half
the number of open orbitals for ROHF. With $\mathcal S$ the requested spin
(owner decision on the review of 2026-12-19):

<a id="ci-eq-004"></a>
**Equation `CI-EQ-004`**

$$
\mathcal D_{\mathrm{CIS}}=\begin{cases}\{\Theta:L(\Theta)=1\}, & \mathcal S=\mathcal S_{\mathrm{ref}},\\ \{\Theta:L(\Theta)\le1\}, & \mathcal S\ne\mathcal S_{\mathrm{ref}},\end{cases}\qquad
\mathcal D_{\mathrm{CISD}}=\{\Theta:L(\Theta)\le2\},\qquad
\mathcal D_{\mathrm{CAS}}=\mathcal D_{\mathrm{FCI}}=\{\text{all pairs }(I_{\alpha},I_{\beta})\}.
$$

Each set is restricted to the requested $N^{\mathcal A}_{\sigma}$ and target
label. The level filters use spin-summed class populations, so the selected
unions retain whole configurations at fixed projection and label. This
ensures spin completeness, unlike fixation of six spin-resolved class counts
alone. Class rotations preserve the unblocked space; for an individual block
restrict them to symmetry-compatible rotations
([`CI-EQ-102`](../../derivations/ci/ci.md#ci-eq-102)).
CASCI and full CI differ only in their orbital partition.

The CIS model is defined as the span of the sectors with $L\le1$ with the
reference multiplet removed, one rule for RHF and ROHF. The sector $L=0$
contains exactly one state of spin $\mathcal S_{\mathrm{ref}}$, the reference
multiplet ([`CI-EQ-109`](../../derivations/ci/ci.md#ci-eq-109)). Therefore the
spin-$\mathcal S$ states of that span are exactly the spin-$\mathcal S$
states of the sector set $\mathcal D_{\mathrm{CIS}}$ above: for
$\mathcal S=\mathcal S_{\mathrm{ref}}$ the sector $L=0$ adds only the reference,
for $\mathcal S\ne\mathcal S_{\mathrm{ref}}$ the reference multiplet has the
wrong spin and is removed by the spin projection. The sector set of
$\mathcal D_{\mathrm{CIS}}$ above, not the span, defines the block dimension
and the count $d_{\mathcal S}$ of [`CI-EQ-005`](#ci-eq-005).

- **RHF.** The sector $L=0$ is the closed-shell reference alone, a singlet,
  and $L$ is the number of electrons in virtual orbitals. For every
  $\mathcal S$ the spin-$\mathcal S$ states of $\mathcal D_{\mathrm{CIS}}$ and
  $\mathcal D_{\mathrm{CISD}}$ are those of the ordinary determinant CIS and
  CISD spaces (rank at most one, excluding the reference, and rank at most
  two).
- **ROHF.** At $\mathcal M_S=\mathcal S_{\mathrm{ref}}$ the sector $L=1$ consists
  of every non-reference determinant of spin-orbital replacement rank at
  most one (closed to open, open to virtual and closed to virtual) plus
  (a) the rank-two spin-recoupling determinants
  $c_{\beta}\to o_{\beta}$, $o_{\alpha}\to v_{\alpha}$ (one for each open orbital
  $o$) that, together with the two singles $c\to v$, complete the
  configurations with one closed hole, one virtual electron and every open
  orbital singly occupied, and (b), with two or more open orbitals, the configurations $c^1o_1^2o_2^0v^1$ with closed orbital
  $c$, open orbitals $o_1\ne o_2$ and virtual orbital $v$
  ([`CI-EQ-110`](../../derivations/ci/ci.md#ci-eq-110)). With one open orbital
  it equals the configuration-level spin completion of the singles. For
  $\mathcal S<\mathcal S_{\mathrm{ref}}$ the open-shell rearrangements of the
  sector $L=0$ (all occupations of the open orbitals by the open-shell
  electrons) are added, for example three singlets and the reference
  triplet component for two open orbitals at $\mathcal M_S=0$. The CISD space
  $L\le2$ contains the whole sector $L=0$.
- The ROHF CIS and CISD spaces are therefore **larger** than determinant
  ROHF-CIS and ROHF-CISD (truncation by replacement rank, which is not spin
  complete and gives spin-contaminated roots) and, with two or more open
  orbitals, larger than the configuration-level spin completion of the
  singles. They also contain, and for every number of open orbitals are
  larger than, the restricted open-shell CIS of
  [Maurice and Head-Gordon (1995)](../../references/bibliography.md#maurice-head-gordon-1995),
  which keeps one spin-adapted function per closed-to-virtual pair
  ([comparison](../../derivations/ci/ci.md#ci-eq-110)). The
  output and the user manual state this ([design](../../design/ci.md#executable-contract)).

Brillouin decoupling holds for RHF only ([`CI-EQ-104`](../../derivations/ci/ci.md#ci-eq-104)).

<a id="ci-eq-005"></a>
**Equation `CI-EQ-005`**

$$
\mathcal P_{\mathcal S}\hat H_{\mathcal A}\mathcal P_{\mathcal S}x_k=E_kx_k,\quad x_k\in\operatorname{range}\mathcal P_{\mathcal S}\subseteq\operatorname{span}\mathcal D,\quad
E_1\le E_2\le\cdots,\qquad
\Delta E_k=E_k-E_{\mathrm{SCF}}.
$$

The roots of a calculation are the lowest $n_{\mathrm{roots}}$ eigenpairs of
the requested spin $\mathcal S$ (owner decision: selection by total spin) in
the block of the target label, counted with multiplicity inside that block.
Components of a spin multiplet are not separate roots: one projection is
used. $E_k$ is a total energy including $E_{\mathrm{core}}$; $\Delta E_k$ is
relative to the total M3 energy of the reference. For CIS $\Delta E_k$ is the
excitation energy. Roots are counted per label (settled in review,
2026-12-19):

- for one requested label, the request is refused if
  $d_{\mathcal S}(\mathcal D,\Gamma_{\mathrm t})<n_{\mathrm{roots}}$;
- for all labels, each label with $d_{\mathcal S}>0$ returns
  $\min(n_{\mathrm{roots}},d_{\mathcal S})$ roots and reports that count, and
  the request is refused only if no label has a spin-$\mathcal S$ state.

Numerically degenerate roots of different spin cannot be separated by the
Hamiltonian alone, and near-degenerate roots of equal spin cannot be
separated by the spin operator alone. Let $Y$ hold orthonormal approximate
eigenvectors of one cluster of eigenvalues of one block equal within the
[cluster tolerance](../../design/ci.md#thresholds). Diagonalize the spin
operator first, group the columns of $X$ by the spin assigned by
[`SPN-EQ-004`](#spn-eq-004), with $X_g$ the columns of spin $g$, and
diagonalize the Hamiltonian inside each group:

<a id="ci-eq-006"></a>
**Equation `CI-EQ-006`**

$$
Y^T\hat{\mathcal S}^2Y=Z\operatorname{diag}(s)Z^T,\qquad X=YZ,\qquad
X_g^T\hat H_{\mathcal A}X_g=W_g\operatorname{diag}(\tilde E_g)W_g^T .
$$

The resolved roots are the columns of $X_gW_g$ with energies $\tilde E_g$.
For an exactly invariant cluster subspace this is exact, whatever rotation
the spin step returns among roots of equal spin
([`CI-EQ-111`](../../derivations/ci/ci.md#ci-eq-111)). The dense path applies
it to every cluster. On the iterative path the subspace is spin projected
and spin resolution is not needed; clusters are formed there only for
labels ([`CI-EQ-013`](#ci-eq-013)).

## Iterative eigensolver

In the block of the target label with orthonormal subspace basis
$\mathcal B=[b_1,\ldots,b_m]$, the Ritz pairs and residuals are

<a id="dav-eq-001"></a>
**Equation `DAV-EQ-001`**

$$
\mathcal B^T\hat H_{\mathcal A}\mathcal B\,z_k=\theta_kz_k,\qquad
x_k=\mathcal Bz_k,\qquad
r_k=\hat H_{\mathcal A}x_k-\theta_kx_k .
$$

The basis starts from spin-$\mathcal S$ vectors and every new vector is
projected; by [`DAV-EQ-102`](../../derivations/ci/ci.md#dav-eq-102) the
projection removes only rounding. With the preconditioner diagonal
$\bar H$ below and a guard $\eta_k>0$, the correction for an unconverged
root, before orthogonalization against $\mathcal B$, is

<a id="dav-eq-002"></a>
**Equation `DAV-EQ-002`**

$$
t_k=-\mathcal P_{\mathcal S}\left(\bar H-\theta_k\right)_{\eta_k}^{-1}r_k,\qquad
\left[(\bar H-\theta)_{\eta}^{-1}\right]_{\Theta\Theta}=\frac{1}{\operatorname{sgn}_{+}(\bar H_{\Theta}-\theta)\max(|\bar H_{\Theta}-\theta|,\eta)} .
$$

$\operatorname{sgn}_{+}$ is the sign with $\operatorname{sgn}_{+}(0)=+1$. A root
is converged when $\|r_k\|\le\tau_r$ and the change of $\theta_k$ since the
previous iteration is at most $\tau_E$ (design thresholds). By
[`DAV-EQ-101`](../../derivations/ci/ci.md#dav-eq-101) a converged separated root
has an energy error of order $\tau_r^2$ divided by its gap, apart from
rounding. Every determinant of configuration $\Phi$ gets the same diagonal
([`DAV-EQ-103`](../../derivations/ci/ci.md#dav-eq-103)): with
$a=N^{\mathcal A}_{\alpha}-d_{\Phi}$ alpha open shells, $d_{\Phi}$ doubly
occupied orbitals, $b=k_{\Phi}-a$, and $K_{pq}=(pq|qp)$,

<a id="dav-eq-003"></a>
**Equation `DAV-EQ-003`**

$$
\begin{aligned}
\bar H_{\Phi}={}&E_{\mathrm{core}}+\sum_{p}n_pF^{\mathcal I}_{pp}+\sum_{p}^{n_p=2}(pp|pp)+\frac12\sum_{p\ne q}n_pn_q(pp|qq)\\
&-\sum_{p\ne q}^{n_p=n_q=2}K_{pq}-\sum_{p}^{n_p=2}\sum_{q}^{n_q=1}K_{pq}
-\frac{a(a-1)+b(b-1)}{k_{\Phi}(k_{\Phi}-1)}\sum_{p<q}^{n_p=n_q=1}K_{pq}.
\end{aligned}
$$

The last term is absent for $k_{\Phi}\le1$. $\bar H_{\Phi}$ is the average
of [`DET-EQ-004`](#det-eq-004) over $\mathcal F_{\Phi}(\mathcal M_S)$ and makes
the preconditioner commute with $\hat{\mathcal S}^2$. The dense path
diagonalizes the block matrix of $\hat H_{\mathcal A}$ instead and applies
[`CI-EQ-006`](#ci-eq-006) to every cluster.

<a id="point-group-blocking"></a>
## Point-group blocking

The blocking group $\mathcal H$ is the largest subgroup of the final M4
working group $\mathcal G$ that consists of simultaneous sign changes in an
orthogonal frame (a subgroup of D2h), selected by the M4
[subgroup rule](../../design/symmetry.md#selecting-a-subgroup) for the largest
such order with its orientation tie rule; $\mathcal H=\mathcal G$ when
$\mathcal G$ is already of that kind, and for O(3), D∞h and C∞v it is the
frame-sign subgroup D2h, D2h or C2v with z on the axis of a linear molecule
(owner decision: largest Abelian subgroup of D2h type; selection by the M4
rule settled in review, 2026-12-19). Every operation $R$ of $\mathcal H$ is a
sign change $\operatorname{diag}(s_x(R),s_y(R),s_z(R))$ in the frame of
$\mathcal H$. The SCF keeps $\mathcal G$. Within every degenerate level of a
species of $\mathcal G$ the orbitals are re-expressed so that each is an
eigenfunction of $\mathcal H$ ([CI-AS-002](../../derivations/ci/ci.md#assumptions));
such rotations stay within one class and one level and change no CI energy
of this specification.

<a id="full-group-labels"></a>
## Full-group labels

A root is labelled by a species of $\mathcal G$ by one of two routes (owner
decision on the review of 2026-12-19); otherwise its full-group label is
null.

1. **Angular-momentum route.** It applies only when the final M4 working
   group $\mathcal G$ is C∞v or D∞h (operator $\Lambda^2$) or O(3) (operator
   $\mathcal L^2$). It does not apply when M4 descended to a subgroup because
   aufbau would partially fill a multiplet (for example a ²Π radical, or an
   atom with a partly filled p shell), when a subgroup was requested, or when
   symmetry is disabled. It needs no target label `"all"`.
2. **Restriction rule.** For every other $\mathcal G\ne\mathcal H$, and only
   when all labels are solved, roots of all labels and one spin are grouped
   into clusters by the cluster tolerance; a cluster is labelled by a species
   of $\mathcal G$ only with coverage as defined below, when exactly one
   species restricts to its multiset of Abelian labels and no sum of two
   or more species does. With
   $\mathcal G=\mathcal H$ the Abelian label is the full-group label. The
   rule labels nondegenerate states and some pairs, but its reach is small:
   E and T species of cubic groups give null (for example T1g and T2g of Oh
   both restrict to B1g+B2g+B3g of D2h, and Eg restricts to the same multiset
   as A1g+A2g), and so do most degenerate patterns of the continuous groups
   when the angular route does not apply (Πg and Φg of D∞h both restrict to
   B2g+B3g, Δg to the multiset of Σg+ plus Σg−).

**Finite coverage, clarified in implementation (M7 part E)** (owner decision
2026-12-22, E-05). Symmetry off and $\mathcal G=\mathcal H$ use direct
mapping. Otherwise, for finite parents, let $w$ be the common cluster width
and $E$ the highest returned energy in an adjacent-gap cluster. For every
label of this spin, including labels absent from the cluster, require all
states returned (including known zero count) or a bound $B$ with $B-E>w$.
Use the first omitted energy of this spin for dense and the highest returned
energy for Davidson, all at the same restored origin. An omitted state at
$E+w$ could still join the cluster. Missing or insufficient evidence leaves
that entire cluster null; assess lower clusters separately.

<a id="angular-momentum-route"></a>
### Angular-momentum route

Let $R_k(\theta)$ be the rotation by $\theta$ about axis $k$ of the frame of
$\mathcal H$ through the frame origin, $T_g$ the AO action of
[`SYM-EQ-006`](../symmetry/point-groups.md#sym-eq-006) (whose shell permutation
is the identity, because every nucleus lies on the axis or at the origin),
and $C_{\mathcal A}$ the active MO columns after re-adaptation. The generators
are

<a id="ci-eq-008"></a>
**Equation `CI-EQ-008`**

$$
\dot T_k=\frac{\mathrm d}{\mathrm d\theta}T_{R_k(\theta)}\Big|_{\theta=0},\qquad
A_k=C_{\mathcal A}^TS\dot T_kC_{\mathcal A},\qquad
k\in\mathcal K=\begin{cases}\{z\}, & \mathcal G\in\{C_{\infty v},D_{\infty h}\},\\ \{x,y,z\}, & \mathcal G=O(3).\end{cases}
$$

$\dot T_k$ is computed shell by shell by exact differentiation of the
polynomial action, with integer coefficients, and transferred to spherical
shells by $\mathsf U^{(\ell)}$ ([`CI-EQ-113`](../../derivations/ci/ci.md#ci-eq-113));
no new integrals are needed. By [`CI-EQ-112`](../../derivations/ci/ci.md#ci-eq-112)
and [`CI-EQ-114`](../../derivations/ci/ci.md#ci-eq-114), with $\mathrm l$ and
$\mathrm l'$ M4 levels of the active set (copies of a $\mathcal G$ species),
$a_{\mathrm l}$ the M4 axial frequency and $\ell_{\mathrm l}$ the atomic degree
of level $\mathrm l$:

<a id="ci-eq-009"></a>
**Equation `CI-EQ-009`**

$$
A_k^T=-A_k,\qquad
(A_k)_{\mathrm l\mathrm l'}=0\ \ (\mathrm l\ne\mathrm l'),\qquad
A_z^2\big|_{\mathrm l}=-a_{\mathrm l}^2I,\qquad
\sum_{k\in\{x,y,z\}}A_k^2\Big|_{\mathrm l}=-\ell_{\mathrm l}(\ell_{\mathrm l}+1)I .
$$

The first relation holds by construction. The other three are checked at
run time against the M4 labels with a metric-type allowance of the
[design](../../design/ci.md#thresholds); a failure is `numerical_failure`
naming the check. Because every class, the inactive set and the CASCI cuts
consist of whole levels, inactive and secondary orbitals contribute nothing
and the generators restricted to the active set are complete.

The many-electron generators act on both spins with the one-body string
replacements of [`DET-EQ-002`](#det-eq-002). Let $(i,j)$ be the two frame axes
other than $k$. By [`CI-EQ-115`](../../derivations/ci/ci.md#ci-eq-115) and
[`CI-EQ-116`](../../derivations/ci/ci.md#ci-eq-116):

<a id="ci-eq-010"></a>
**Equation `CI-EQ-010`**

$$
\hat A_k=\sum_{p,q\in\mathcal A}(A_k)_{pq}\hat E_{pq},\qquad
\hat A_k^{\dagger}=-\hat A_k,\qquad
[\hat A_k,\hat{\mathcal S}^2]=[\hat A_k,\hat N_X]=[\hat A_k,\hat H_{\mathcal A}]=0,\qquad
\chi^{[\Gamma(R_k)]}(R)=s_i(R)s_j(R).
$$

$\hat N_X$ are the class number operators, so $\hat A_k$ maps every model
space of [`CI-EQ-004`](#ci-eq-004) onto itself apart from the label: it maps
the block of label $\Gamma_{\mathrm t}$ and spin $\mathcal S$ into the block
of label $\Gamma_{\mathrm t}\otimes\Gamma(R_k)$ and the same spin. For D2h,
$\Gamma(R_x)$, $\Gamma(R_y)$, $\Gamma(R_z)$ have the characters of B3g, B2g,
B1g; for C2v, $\Gamma(R_z)$ is A2. For a normalized real root $x$ of the
block (root index omitted):

<a id="ci-eq-011"></a>
**Equation `CI-EQ-011`**

$$
v=\begin{cases}\left\|\hat A_zx\right\|^2\ \ \text{approximating}\ \Lambda^2, & \mathcal G\in\{C_{\infty v},D_{\infty h}\},\\ \sum_{k\in\{x,y,z\}}\left\|\hat A_kx\right\|^2\ \ \text{approximating}\ \mathcal L(\mathcal L+1), & \mathcal G=O(3).\end{cases}
$$

For an exact eigenvector of the commuting operators $v$ equals the
eigenvalue of $-\hat A_z^2$ or $-\sum_k\hat A_k^2$ ([`CI-EQ-117`](../../derivations/ci/ci.md#ci-eq-117)).
With the admissible sets $\mathcal V_{\Lambda}=\{0,1,4,9,\ldots\}$ and
$\mathcal V_{\mathcal L}=\{0,2,6,12,\ldots\}$, let $\nu^{\star}\in\mathcal V$ be the
nearest admissible value to $v$ and $\Lambda$ or $\mathcal L$ the matching
integer. Let $\chi(C_2^z)$ be the character of the root's label under the
rotation by $\pi$ about the axis, and for atoms let $\delta_{\Gamma}=1$ if the
label is totally symmetric under the rotations $C_2^x$, $C_2^y$, $C_2^z$ of
$\mathcal H$ and $0$ otherwise ([`CI-EQ-118`](../../derivations/ci/ci.md#ci-eq-118),
[`CI-EQ-119`](../../derivations/ci/ci.md#ci-eq-119)):

<a id="ci-eq-012"></a>
**Equation `CI-EQ-012`**

$$
|v-\nu^{\star}|=\min_{\nu\in\mathcal V}|v-\nu|\le\tau_{\mathrm{ang}},\qquad
\chi(C_2^z)=(-1)^{\Lambda},\qquad
n_{\Gamma}(\mathcal L)=\tfrac14\left(2\mathcal L+1+(-1)^{\mathcal L}(4\delta_{\Gamma}-1)\right)>0 .
$$

**Eigenvector applicability, clarified in implementation (M7 part E)**
(owner decision 2026-12-22, E-04). An expectation can be an admissible
value even for a mixture. By [`CI-EQ-010`](#ci-eq-010) the squared observable
is $\hat O=\sum_{k\in\mathcal K}\hat A_k^T\hat A_k$ on the real source block.
For each final unit vector $x$, including returned singletons and the results
of [`CI-EQ-013`](#ci-eq-013), require $\rho=\|\hat Ox-vx\|_2\le\tau_{\mathrm{ang}}$
in that whole block, using [`CI-EQ-011`](#ci-eq-011), not the nearest integer
spectrum value. Failure retains $v$ with null number and name, before any
symmetry consistency test; it is not a solver failure.

- If the first condition of [`CI-EQ-012`](#ci-eq-012) fails the label is
  null and $v$ is reported. The
  tolerance $\tau_{\mathrm{ang}}$ is a [design threshold](../../design/ci.md#thresholds),
  derived like $\tau_{\mathcal S^2}$ and calibrated in part E.
- If $v$ is accepted but the second (linear) or third (atom) condition
  fails, the assigned species does not restrict to a multiset containing
  the root's label: `numerical_failure` naming the check.
- The parity g or u is the character of the root's label under the central
  inversion of $\mathcal H$ (D∞h and O(3)); for $\Lambda=0$ the sign + or − is
  the character under a mirror of $\mathcal H$ that contains the axis. Atomic
  parity is not tied to $\mathcal L$ (the quartet ground state of the nitrogen
  atom has $\mathcal L=0$ and odd parity). Spin is not part of the label. The
  label strings are fixed in the [design](../../design/ci.md#labels).

Roots of one block and one spin whose energies lie within the cluster
tolerance are resolved jointly; with $X$ their columns after
[`CI-EQ-006`](#ci-eq-006):

<a id="ci-eq-013"></a>
**Equation `CI-EQ-013`**

$$
\sum_{k\in\mathcal K}(\hat A_kX)^T(\hat A_kX)=V\operatorname{diag}(g)V^T,\qquad X'=XV,\qquad
(X'_{\nu})^T\hat H_{\mathcal A}X'_{\nu}=W_{\nu}\operatorname{diag}(\tilde E_{\nu})W_{\nu}^T .
$$

$X'_{\nu}$ holds the columns whose eigenvalue $g$ is assigned to the
admissible value $\nu$; the resolved roots are $X'_{\nu}W_{\nu}$ with energies
$\tilde E_{\nu}$, exact for an invariant cluster subspace by the same argument
as for spin ([`CI-EQ-111`](../../derivations/ci/ci.md#ci-eq-111)). A final
nonsingleton cluster at a truncation of the spin spectrum is left unrotated
with null labels. A returned singleton is tested directly,
not presumed to be isolated. The two components of a Π or Δ state lie
in different blocks of $\mathcal H$ with equal energies and equal $v$.

## Integral file

A converter writes the active-space Hamiltonian in the integral format of
[Knowles and Handy (1989)](../../references/bibliography.md#knowles-1989),
pp. 80–81: each record holds a value and four orbital numbers. With
one-based active orbital numbers, the unique set $\mathcal U$ of
[`CI-EQ-108`](../../derivations/ci/ci.md#ci-eq-108) and the quantities of
[`CI-EQ-002`](#ci-eq-002):

<a id="ci-eq-007"></a>
**Equation `CI-EQ-007`**

$$
(z;p,q,r,s)\mapsto\begin{cases}
z=(pq|rs), & r\ne0,\ (p,q,r,s)\in\mathcal U,\\
z=F^{\mathcal I}_{pq}, & r=s=0,\ p\ge q\ge1,\\
z=E_{\mathrm{core}}, & p=q=r=s=0 .
\end{cases}
$$

Records for values that vanish by [`DET-EQ-005`](#det-eq-005) are omitted;
every other unique value is written, including values that are small but
not forbidden (settled in review, 2026-12-19). The header and orbital labels follow the
[design](../../design/ci.md#integral-file-converter).
