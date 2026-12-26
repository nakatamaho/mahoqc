# From a stationary determinant to the MP2 energy

M6, independent derivation, accepted by the owner on 2026-12-19. See the [source readings](../../notes/mp2/m6-mp2-notes.md),
[notation](../../formulation/notation.md#mp2-notation), [normative results](../../formulation/mp2/mp2.md)
and [checks](../../verification/mp2.md). External equation numbers below are
not MahoQC identifiers. The [last section](#rohf), on ROHF, belongs to M10 and is proposed.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MP2-EQ-101`](#mp2-eq-101) | Intermediate normalization | [`MP2-EQ-101`](#mp2-eq-101) |
| [`MP2-EQ-102`](#mp2-eq-102) | Projected first-order equation | [`MP2-EQ-102`](#mp2-eq-102) |
| [`MP2-EQ-103`](#mp2-eq-103) | Second-order spectral sum | [`MP2-EQ-103`](#mp2-eq-103) |
| [`MP2-EQ-104`](#mp2-eq-104) | Fock double counting | [`MP2-EQ-104`](#mp2-eq-104) |
| [`MP2-EQ-105`](#mp2-eq-105) | Substitution matrix elements | [`MP2-EQ-105`](#mp2-eq-105) |
| [`MP2-EQ-106`](#mp2-eq-106) | Unique doubles and energy differences | [`MP2-EQ-003`](../../formulation/mp2/mp2.md#mp2-eq-003) |
| [`MP2-EQ-107`](#mp2-eq-107) | Spin deltas | [`MP2-EQ-107`](#mp2-eq-107) |
| [`MP2-EQ-108`](#mp2-eq-108) | Closed-shell exchange reduction | [`MP2-EQ-006`](../../formulation/mp2/mp2.md#mp2-eq-006) |
| [`MP2-EQ-109`](#mp2-eq-109) | Occupied-first partial contractions | [`MP2-EQ-002`](../../formulation/mp2/mp2.md#mp2-eq-002) |
| [`MP2-EQ-110`](#mp2-eq-110) | Invariant tensor projector | [`MP2-EQ-008`](../../formulation/mp2/mp2.md#mp2-eq-008) |
| [`MP2-EQ-111`](#mp2-eq-111) | Atomic rotation weights | [`MP2-EQ-111`](#mp2-eq-111) |
| [`MP2-EQ-112`](#mp2-eq-112) | Fragment matrix element | [`MP2-EQ-112`](#mp2-eq-112) |
| [`MP2-EQ-113`](#mp2-eq-113) | Hamiltonian in normal order | [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009) |
| [`MP2-EQ-114`](#mp2-eq-114) | Zeroth-order cost of singles and doubles | [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010) |
| [`MP2-EQ-115`](#mp2-eq-115) | Coupling and first-order function | [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010) |
| [`MP2-EQ-116`](#mp2-eq-116) | Functional with the energy as its minimum | [`MP2-EQ-011`](../../formulation/mp2/mp2.md#mp2-eq-011) |
| [`MP2-EQ-117`](#mp2-eq-117) | Amplitudes in rotated orbitals | [`MP2-EQ-012`](../../formulation/mp2/mp2.md#mp2-eq-012) |
| [`MP2-EQ-118`](#mp2-eq-118) | Difference between two zeroth-order operators | [`MP2-EQ-118`](#mp2-eq-118) |
| [`MP2-EQ-119`](#mp2-eq-119) | Energy of the first CCSD step | [`MP2-EQ-119`](#mp2-eq-119) |
| [`MP2-EQ-120`](#mp2-eq-120) | Bound of the singles energy | [`MP2-EQ-120`](#mp2-eq-120) |
| [`MP2-EQ-121`](#mp2-eq-121) | Projection of the spin on the reference | [`MP2-EQ-121`](#mp2-eq-121) |

## Rayleigh–Schrödinger projection

**MP2-AS-001.** Work at fixed nuclei in the finite [M3 retained space](../../formulation/scf/hartree-fock.md#scf-eq-002)
with fixed spin populations. The orthonormal determinant basis diagonalizes
an auxiliary Hermitian operator $\hat H_0$, with eigenvalues $e_n$ and
isolated reference $|0\rangle$. For electronic $\hat H$ set
$\hat W=\hat H-\hat H_0$. Near zero coupling the reference overlap stays
nonzero, so divide the eigenvector of $\hat H_0+z\hat W$ by that overlap:

<a id="mp2-eq-101"></a>
**Equation `MP2-EQ-101`**

$$
|\Psi(z)\rangle=|0\rangle+\sum_{k\ge1}z^k|\Psi^{(k)}\rangle,\quad
\langle0|\Psi^{(k)}\rangle=0\ (k>0),\qquad
E(z)=e_0+\sum_{k\ge1}z^k E^{(k)}.
$$

Here $k$ counts orders. Match the linear terms and project first along
and then perpendicular to the reference:

<a id="mp2-eq-102"></a>
**Equation `MP2-EQ-102`**

$$
(\hat H_0-e_0)|\Psi^{(1)}\rangle=(E^{(1)}-\hat W)|0\rangle,\quad
E^{(1)}=\langle0|\hat W|0\rangle,\quad
\langle n|\Psi^{(1)}\rangle=\frac{\langle n|\hat W|0\rangle}{e_0-e_n}\quad(n\ne0).
$$

In the reference projection at order two the unknown second-order vector
cancels by the left eigenvalue equation. The term multiplying the first-order
energy vanishes by normalization. Insert completeness and use Hermiticity:

<a id="mp2-eq-103"></a>
**Equation `MP2-EQ-103`**

$$
E^{(2)}=\langle0|\hat W|\Psi^{(1)}\rangle
=\sum_{n\ne0}\frac{|\langle n|\hat W|0\rangle|^2}{e_0-e_n}.
$$

This is a coefficient at zero, not a claim of series convergence at one.
Compare [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest),
(14.1.21), (14.1.23).

## Why only doubles enter

**MP2-AS-002.** Use a stationary real closed-shell RHF or collinear UHF
reference and its physical Fock operator, not a trial extrapolation. The
[M3 variation](../scf/hartree-fock.md#scf-eq-102) eliminates occupied–virtual
couplings. Separate rotations within each occupation class diagonalize
the remaining spin blocks without changing either density. In this basis
the many-electron sum of one-body Focks counts orbital energies as in
[`MP2-EQ-001`](../../formulation/mp2/mp2.md#mp2-eq-001). Inserting the
occupied contraction in each diagonal Fock entry gives, with $P,Q$ here
running over **all** occupied spin orbitals,

<a id="mp2-eq-104"></a>
**Equation `MP2-EQ-104`**

$$
e_0=\sum_P h_{PP}+\sum_P\sum_Q\langle PQ\Vert PQ\rangle,\qquad
E^{(1)}=-\tfrac12\sum_P\sum_Q\langle PQ\Vert PQ\rangle.
$$

The second equality subtracts the first from the [determinant expectation](../scf/hartree-fock.md#scf-eq-101).
Thus orders zero and one give the electronic HF energy. The nuclear constant
is added once. A scalar shift between the two operators changes neither
energy differences nor off-diagonal elements.

Choose substituted ket phases by $a_R^\dagger a_P$ and
$a_R^\dagger a_S^\dagger a_Q a_P$ acting on the reference. A spectator
integral forces identical spin orbitals on bra and ket. For one replacement,
the changed orbital may occur alone or with any common occupied orbital
$k\tau$ (occupied spatial column $k$ of spin $\tau$); the two possible pairings have opposite
sign. For two replacements both acted-on slots are fixed, and the two
orders of the electron coordinates cancel the pair factor one half.
More replacements leave an unmatched spectator. Consequently

<a id="mp2-eq-105"></a>
**Equation `MP2-EQ-105`**

$$
\langle0|\hat H|0_P^R\rangle=h_{PR}+\sum_{\tau}\sum_{k\,\mathrm{occ}\,\tau}\langle P\ k\tau\Vert R\ k\tau\rangle=F_{PR}=0,\qquad
\langle0|\hat H|0_{PQ}^{RS}\rangle=\langle PQ\Vert RS\rangle.
$$

The extra term with $k\tau=P$ is zero. The single is zero by stationarity
(Brillouin's theorem); for RHF each spin Fock is the same paired Fock.
Opposite-spin singles vanish independently by spin orthogonality. Since
$\hat H_0$ is diagonal the same off-diagonal results hold for $\hat W$.
Without canonicalization, determinants need not diagonalize the auxiliary
operator and diagonal entries alone cannot replace its resolvent.

Freeze a core by projecting onto determinants in which every frozen
occupied orbital stays filled. Similarly require each excluded virtual to
stay empty. The reference and auxiliary eigenvalues on retained determinants
are unchanged because this projector commutes with the diagonal operator.
In particular the frozen core still contributes to both physical Focks.
After canceling spectator energies in [`MP2-EQ-103`](#mp2-eq-103), choose
any fixed order on each active list and conserve spin populations:

<a id="mp2-eq-106"></a>
**Equation `MP2-EQ-106`**

$$
E^{(2)}=\sum_{P<Q}\sum_{R<S}
\frac{|\langle PQ\Vert RS\rangle|^2}{\epsilon_P+\epsilon_Q-\epsilon_R-\epsilon_S}.
$$

Here and below energies carry the orbital's own spin set. Swapping either
pair reverses the sign but leaves the square invariant. Four orders therefore
represent one double; identical spin-orbital labels within a pair are absent.
This explains the factor in [`MP2-EQ-003`](../../formulation/mp2/mp2.md#mp2-eq-003)
and the reversed denominator relative to [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest),
(14.2.53).

## Spin integration

Use [the bracket conversion](../../formulation/notation.md#not-eq-016).
Let $s_1,s_2$ be virtual spin labels here. Integrating each spin coordinate
separately with orthonormal spin functions gives

<a id="mp2-eq-107"></a>
**Equation `MP2-EQ-107`**

$$
\langle i\sigma\ j\tau\Vert a s_1\ b s_2\rangle=
\delta_{\sigma s_1}\delta_{\tau s_2}G_{iajb}^{\sigma\tau}
-\delta_{\sigma s_2}\delta_{\tau s_1}G_{ibja}^{\sigma\tau}.
$$

A term is evaluated only when its deltas hold. For unlike spins exactly
one assignment per ordering survives. Order alpha before beta in both
pairs of [`MP2-EQ-106`](#mp2-eq-106): every mixed double now has a single
direct term and no pair restrictions on spatial indices. With equal spins
both terms survive for that spin, hence a squared difference with the two
ordering restrictions, or a quarter of its ordered sum. This gives
[`MP2-EQ-004`](../../formulation/mp2/mp2.md#mp2-eq-004) and
[`MP2-EQ-005`](../../formulation/mp2/mp2.md#mp2-eq-005) without identifying
alpha and beta spatial bases.

For identical spin sets write $x=G_{iajb}$, $y=G_{ibja}$, and use ordered
spatial sums. Both same-spin sectors coincide. Relabeling $a,b$ preserves
the denominator and domain, including zero contributions on the diagonal:

<a id="mp2-eq-108"></a>
**Equation `MP2-EQ-108`**

$$
E_{\mathrm{SS}}=\tfrac12\sum_{ijab}\frac{x^2+y^2-2xy}{\Delta_{ijab}}
=\sum_{ijab}\frac{x^2-xy}{\Delta_{ijab}},\qquad
E_{\mathrm{OS}}=\sum_{ijab}\frac{x^2}{\Delta_{ijab}}.
$$

The relabeling is a sum identity, not equality of the two squared integrals
at fixed indices. Adding gives [Loos](../../references/bibliography.md#loos-2026)
(1.375). A single occupied spatial orbital permits opposite-spin correlation
but no same-spin double.

## Four changes of basis

Insert [each orbital expansion](../../formulation/notation.md#not-eq-005)
in the [Coulomb integral](../../formulation/notation.md#not-eq-007).
Multilinearity gives [`MP2-EQ-002`](../../formulation/mp2/mp2.md#mp2-eq-002);
no overlap factor enters a change of functions. To avoid repeating a sum
for every virtual pair, collect first the coefficients independent of both
virtual labels. Suppress fixed spin labels on temporary arrays $U$:

<a id="mp2-eq-109"></a>
**Equation `MP2-EQ-109`**

$$
\begin{aligned}
U^{(1)}_{i\nu\lambda\kappa}&=\sum_\mu C^{\sigma}_{\mu i}(\mu\nu|\lambda\kappa),\\
U^{(2)}_{i\nu j\kappa}&=\sum_\lambda C^{\tau}_{\lambda j}U^{(1)}_{i\nu\lambda\kappa},\\
U^{(3)}_{iaj\kappa}&=\sum_\nu C^{\sigma}_{\nu a}U^{(2)}_{i\nu j\kappa},\\
G^{\sigma\tau}_{iajb}&=\sum_\kappa C^{\tau}_{\kappa b}U^{(3)}_{iaj\kappa}.
\end{aligned}
$$

Substitution restores each AO tuple exactly once. Count scalar products
of two numbers, not fused instruction times. Each entry costs $K$ such
products and $K-1$ additions. For one spin combination:

| Changed slot | Entries after contraction | Products |
| --- | ---: | ---: |
| First hole | $O_{\sigma}K^3$ | $O_{\sigma}K^4$ |
| Second hole | $O_{\sigma}O_{\tau}K^2$ | $O_{\sigma}O_{\tau}K^3$ |
| First particle | $O_{\sigma}O_{\tau}V_{\sigma}K$ | $O_{\sigma}O_{\tau}V_{\sigma}K^2$ |
| Second particle | $O_{\sigma}O_{\tau}V_{\sigma}V_{\tau}$ | $O_{\sigma}O_{\tau}V_{\sigma}V_{\tau}K$ |

A literal sum costs the last entry count times $K^4$ terms. Instead, when
all sizes grow together, transformation takes fifth-order work, summation
fourth-order. A first-hole batch replaces $O_{\sigma}$ by its width in
every row; disjoint batches partition work exactly. Restricting output
columns to species changes their extents but leaves each AO dot length $K$.
The table counts dense outputs, not simultaneous storage.

## Why entire species quartets can be omitted

Use the [M4 real action](../../formulation/symmetry/point-groups.md#sym-eq-005)
in an orthonormal adapted frame. For one copy per slot write $D_h(g)$ for
the real orthogonal matrix of slot $h=1,\ldots,4$. Rotating both electron
coordinates leaves distances and volume unchanged, so the tensor of row
entries is fixed by the transpose of the tensor product, hence also by the
product. Average with normalized invariant measure:

<a id="mp2-eq-110"></a>
**Equation `MP2-EQ-110`**

$$
\mathcal P=\left\langle\bigotimes_{h=1}^{4}D_h(g)\right\rangle_g,\qquad
\mathcal P^T=\mathcal P,\quad \mathcal P^2=\mathcal P,\quad
\operatorname{rank}\mathcal P=\operatorname{Tr}\mathcal P=
\left\langle\prod_{h=1}^{4}\xi_{t_h}(g)\right\rangle_g.
$$

Inversion preserves measure, giving symmetry. Left multiplication preserves
measure too, so the average maps into fixed vectors and acts as identity
there. The trace factorizes in a product basis. Rank zero forces every row
tuple to vanish, also after mixing equivalent copies. Positive rank only
permits a block. A basis for the range would give the invariant couplings
obtained by coupling pairs and matching dual channels with multiplicities.
Keeping all rows in the original basis performs the same contraction without
choosing that basis. Exchange permutes tensor factors; the rank is unchanged,
not necessarily any individual entry. A realified conjugate pair contributes
both complex characters, not a single complex row.

For a column in species $t$, expand it in the columns of $B_t$ with
coordinates $L_t$. Distribute these sums in each slot of
[`MP2-EQ-109`](#mp2-eq-109). Each sum over adapted columns multiplies only
one AO factor, so we can evaluate it first as the slice $B_t L_t$.
By [`MP2-EQ-110`](#mp2-eq-110) every term in a forbidden quartet vanishes
in the adapted integral expansion. Thus we need neither a four-index
adapted store nor any contraction prefix with no allowed completion.
A mixed AO prefix with a surviving child need not itself be invariant.

For a finite group sum over classes with class-size weights. For an axial
group use [M4 rotations](../../formulation/symmetry/point-groups.md#sym-eq-008).
Each positive frequency contributes weights $+m,-m$ on turns and zero
trace on reflected turns. Zero frequency contributes weight zero and its
mirror sign on reflections. Constant-term extraction implements angular
averaging; average both components and, where present, both inversion
choices. This does not truncate pair frequencies to those of the AO basis.

For an atom, [M4 harmonic weights](../symmetry/point-groups.md#sym-eq-108)
run once from $-\ell$ to $\ell$. On proper rotations form the Laurent
polynomial below, with formal variable $w$ and coefficients $c_m$:

<a id="mp2-eq-111"></a>
**Equation `MP2-EQ-111`**

$$
\prod_{h=1}^{4}\left(\sum_{m=-\ell_h}^{\ell_h}w^m\right)=\sum_m c_m w^m,\qquad
\operatorname{rank}\mathcal P=\frac{1+(-1)^{\sum_{h=1}^4\ell_h}}{2}(c_0-c_1).
$$

Indeed the angular momentum generators add on tensor products. A highest
weight $j'$ is integral by periodicity; the raising operator kills that
vector. The rotation commutators give squared lowering norm
$(j'+m)(j'-m+1)$ on its normalized weight $m$ descendants (start at
$2j'$ and add $2m$ to the squared raising norm at weight $m$). This yields one
of each weight down to $-j'$. Orthogonality leaves an invariant complement;
repeat until exhausted. Every positive-degree chain contributes one each
to weights zero and one, a scalar only to zero. Finally inversion acts by
the product parity. The rank test is sufficient for discarding blocks, not
a test for every additional zero from permutation or radial structure.

## Degeneracy and size consistency

At fixed spin and fixed four energy levels the denominator is constant.
Orthogonal changes among complete active orbitals in each level act by
orthogonal tensor products on the direct tensor and, with equal spins,
on its antisymmetrization. Squared norms and therefore each spin energy
are invariant. A rotation across species can obscure the mask: use an
adapted frame for blocking. Mixing frozen and active spaces, or rotating
unequal eigenvalues while retaining diagonal denominators, is not covered.

For noninteracting fragments with orthogonal orbital spaces take a fixed
ordering of the fragment orbitals. The reference is the antisymmetrized
product. Each fragment perturbation preserves fragment particle counts
and has even fermion parity, so no sign remains from commuting it through
the spectator fragment. For fragment state labels $n,m$,

<a id="mp2-eq-112"></a>
**Equation `MP2-EQ-112`**

$$
\langle n,m|\hat W|0,0\rangle=
\langle n|\hat W_1|0\rangle\delta_{m0}+\delta_{n0}\langle m|\hat W_2|0\rangle.
$$

Charge transfer has zero coupling too. Only one fragment can change, so
its denominator loses the unchanged fragment energy. Each spin sector is
additive, as is HF. This requires compatible product references, retained
spaces, spin axes, and frozen projectors equal to the fragment direct sums.
The combined branch must itself qualify: even positive fragment gaps do
not exclude a crossing between one fragment's holes and another's particles.
The degeneracy argument permits delocalized canonical partners under those
conditions. A global energy-order freeze need not select that direct sum;
size consistency is not a promise for unrelated input counts or SCF roots.

<a id="rohf"></a>
## Second order on an ROHF determinant (M10, part A0)

Proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; acceptance by the owner is open. External equations are compared in the [notes](../../notes/mp2/m10-mp2-gradients-notes.md#rohf-comparison).
Here $I,J,K,L$ are occupied, $A,B,C,D$ virtual and $P,Q,R,S$ **general** spin orbitals, as in the coupled-cluster documents.

**MP2-AS-003.** The spin orbitals are real and orthonormal, the reference is one determinant, $\hat H$ is spin-free and contains $E_{\mathrm{nuc}}$. $f$ is built with all
occupied orbitals ([`CC-EQ-001`](../../formulation/cc/cc.md#cc-eq-001)). Stationarity [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026) is **not** used unless it is named: the
equations hold for any determinant. The numbers $N_{\alpha}$ and $N_{\beta}$ are fixed: singles, doubles and all functions combined from them conserve both. $t_{IJ}^{AB}=-t_{JI}^{AB}=-t_{IJ}^{BA}$, and an amplitude that would change the spin populations is zero, not a quotient.

**MP2-AS-004.** For each spin the eigenvalues of $f$ in the virtual space lie above those in the occupied space. Each frozen space is spanned by eigenvectors of $f$ in the full
occupied space of its spin, so that $f_{MI}=0$ for frozen $M$ and active $I$.

### Splitting the Hamiltonian

Move all operators of $\hat H$ into normal order with respect to $|0\rangle$. One contraction over the occupied orbitals turns $h$ into $f$, the full
contractions give the energy of the determinant:

<a id="mp2-eq-113"></a>
**Equation `MP2-EQ-113`**

$$
\hat H=E_{\mathrm{HF}}+\sum_{PQ}f_{PQ}\{a_P^\dagger a_Q\}+\tfrac14\sum_{PQRS}\langle PQ\Vert RS\rangle\{a_P^\dagger a_Q^\dagger a_Sa_R\}.
$$

For stationary RHF and UHF determinants $f_{IA}=0$ and the choice of [`MP2-EQ-001`](../../formulation/mp2/mp2.md#mp2-eq-001) suggests itself. For ROHF a part $f_{IA}\ne0$ remains in general, and then $f$ is diagonal in
no set of orbitals that also gives the determinant. A zeroth-order operator must have the determinant as an eigenfunction, so $f_{IA}$ and $f_{AI}$ cannot belong to it. Everything else in $f$ can. Keeping **all** of
it gives [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009): the blocks $f_{IJ}$ and $f_{AB}$ then transform into themselves under rotations of the occupied or of the virtual orbitals, and no orbital is
distinguished. In normal order $\hat H_0|0\rangle=E_{\mathrm{HF}}|0\rangle$ and $\langle0|\hat W|0\rangle=0$. Without normal order $\hat H_0$ changes by a constant, which cancels in the differences below.

For $|_I^A\rangle=a_A^\dagger a_I|0\rangle$ and $|_{IJ}^{AB}\rangle=a_A^\dagger a_B^\dagger a_Ja_I|0\rangle$, the phases of [`MP2-EQ-105`](#mp2-eq-105), the operator $a_A^\dagger a_B$ replaces a particle and $\{a_I^\dagger a_J\}=-a_Ja_I^\dagger$
a hole, the latter with a minus sign:

<a id="mp2-eq-114"></a>
**Equation `MP2-EQ-114`**

$$
\begin{aligned}
(\hat H_0-E_{\mathrm{HF}})|_I^A\rangle&=\sum_Bf_{BA}|_I^B\rangle-\sum_Jf_{IJ}|_J^A\rangle,\\
(\hat H_0-E_{\mathrm{HF}})|_{IJ}^{AB}\rangle&=\sum_C\bigl(f_{CA}|_{IJ}^{CB}\rangle+f_{CB}|_{IJ}^{AC}\rangle\bigr)-\sum_K\bigl(f_{IK}|_{KJ}^{AB}\rangle+f_{JK}|_{IK}^{AB}\rangle\bigr).
\end{aligned}
$$

The rank of a substitution is conserved. In the sums $J$ and $K$ run over all occupied orbitals. For an active $I$ the elements with a frozen $J$ or $K$ vanish by MP2-AS-004, so that
$\hat H_0$ does not lead out of the space in which the frozen orbitals stay filled. If the core were chosen in another way, projecting on that space would drop elements $f_{MI}\ne0$ and define another energy.

From [`MP2-EQ-113`](#mp2-eq-113) the perturbation, applied to the reference, gives singles and doubles only:

<a id="mp2-eq-115"></a>
**Equation `MP2-EQ-115`**

$$
\hat W|0\rangle=\sum_{IA}f_{AI}|_I^A\rangle+\tfrac14\sum_{IJAB}\langle AB\Vert IJ\rangle|_{IJ}^{AB}\rangle,\qquad
|\Psi^{(1)}\rangle=\sum_{IA}^{\mathrm{act}}t_I^A|_I^A\rangle+\tfrac14\sum_{IJAB}^{\mathrm{act}}t_{IJ}^{AB}|_{IJ}^{AB}\rangle .
$$

The sums for $\hat W|0\rangle$ run over **all** holes: a frozen hole has a coupling in general. Those for $\Psi^{(1)}$ run over active holes only. Let $\hat Q$ project on the singles and doubles with active holes and conserved $N_{\alpha}$, $N_{\beta}$.

The first-order equation [`MP2-EQ-102`](#mp2-eq-102), read before its division by diagonal differences, is, in the active space, $(\hat H_0-E_{\mathrm{HF}})|\Psi^{(1)}\rangle=-\hat Q\hat W|0\rangle$, because $E^{(1)}=0$ and $\hat H_0$ does not lead out of this space. Insert [`MP2-EQ-114`](#mp2-eq-114), and collect the coefficient of each determinant:
for singles $\sum_Bf_{AB}t_I^B-\sum_Jf_{IJ}t_J^A=-f_{IA}$, and likewise for doubles. With the opposite sign these are the equations [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010).
The energy $\langle0|\hat W|\Psi^{(1)}\rangle$ of [`MP2-EQ-103`](#mp2-eq-103) is [`MP2-EQ-011`](../../formulation/mp2/mp2.md#mp2-eq-011): a single contributes once, a double through four equal ordered terms.

### A minimum property

Let $\Phi=\hat Q\Phi$ be any combination of the active singles and doubles **with the given $N_{\alpha}$ and $N_{\beta}$**, with real coefficients, and define

<a id="mp2-eq-116"></a>
**Equation `MP2-EQ-116`**

$$
\mathcal Y[\Phi]=2\langle0|\hat W|\Phi\rangle+\langle\Phi|\hat H_0-E_{\mathrm{HF}}|\Phi\rangle,\qquad
\mathcal Y[\Psi^{(1)}+\Phi]=E^{(2)}+\langle\Phi|\hat H_0-E_{\mathrm{HF}}|\Phi\rangle .
$$

The second relation follows by inserting the first-order equation; the terms linear in $\Phi$ cancel. By MP2-AS-004 the operator $\hat H_0-E_{\mathrm{HF}}$ is positive definite on this space: in
semicanonical orbitals its eigenvalues are the sums of one or two positive differences of a virtual and an occupied energy of the **same** spin. (For a double of opposite spins this is one difference for each spin.) The fixed populations matter: MP2-AS-004 compares energies of one spin only. With occupied and virtual energies $0$, $1$ for alpha and $-2$, $-1$ for beta it holds, but moving an electron from alpha to beta would cost $-1$. Hence the solution is unique, $E^{(2)}$ is the minimum of $\mathcal Y$, and with $\Phi=-\Psi^{(1)}$ one gets
$E^{(2)}=-\langle\Psi^{(1)}|\hat H_0-E_{\mathrm{HF}}|\Psi^{(1)}\rangle\le0$. The same holds for the singles and for each spin component of the doubles alone, because $\hat H_0$ does not mix them. An error of first order in the amplitudes changes $\mathcal Y$ in
second order only.

### Choice of the orbitals

Let $V$ rotate the active occupied and $U$ the virtual spin orbitals of each spin, $a_I^\dagger\to\sum_Ja_J^\dagger V_{JI}$, $a_A^\dagger\to\sum_Ba_B^\dagger U_{BA}$, both real orthogonal and without mixing of the spins. $\hat H_0$, $\hat W$, the determinant up to a sign and the active space do not change, so the first-order function is the same and its coefficients carry one factor for each index:

<a id="mp2-eq-117"></a>
**Equation `MP2-EQ-117`**

$$
t_I^A{}'=\sum_{JB}V_{JI}U_{BA}t_J^B,\qquad
t_{IJ}^{AB}{}'=\sum_{KLCD}V_{KI}V_{LJ}U_{CA}U_{DB}t_{KL}^{CD},\qquad E^{(2)}{}'=E^{(2)} .
$$

Choose $V$ and $U$ so that $f$ is diagonal in both spaces of each spin, [`CC-EQ-027`](../../formulation/cc/cc.md#cc-eq-027). Then every sum in [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010) has one term, which gives
[`MP2-EQ-012`](../../formulation/mp2/mp2.md#mp2-eq-012); the spin sums of the [closed-shell and UHF derivation](#mp2-eq-107) are unchanged and give the doubles in [`MP2-EQ-013`](../../formulation/mp2/mp2.md#mp2-eq-013). The singles conserve spin, one sum for each spin.
The published prescriptions differ in this point only: one keeps the full blocks of $f$, the other defines a one-electron operator by the semicanonical orbitals and their energies. By the argument above both define the same $\hat H_0$ up to a constant, and with the same core the same energy.

A rotation of the ROHF orbitals inside the closed, open or virtual class leaves the determinant and both $f^{\sigma}$ as operators unchanged. If nothing is frozen it is a special case of $V$ and $U$. With a frozen core it can mix frozen and active orbitals and is then **no** rotation of this kind; the energy is still the same,
because the core is chosen again after it, as the span of the same lowest eigenvectors of $f$. For ROHF the alpha rotation $V$ mixes closed and open orbitals, because $f^{\alpha}_{\mathrm{co}}\ne0$ in general, and the beta rotation $U$ mixes open and virtual ones.
The frozen space of each spin is fixed by the determinant alone if the levels at the cut are separated.

<a id="rohf-partitions"></a>
### Other zeroth-order operators

Any operator that is a one-electron operator, has the determinant as an eigenfunction, does not lead out of the active space and has a positive cost there gives a second-order energy with the **same** coupling $\hat Q\hat W|0\rangle$. Both operators must use the same projected space $\hat Q$, that is the same frozen spaces. Let $\hat D_1$, $\hat D_2$ be the costs
$\hat H_0-\langle0|\hat H_0|0\rangle$ of two such operators in this space, $\Psi_1$ and $\Psi_2$ the first-order functions. From $\hat D_1\Psi_1=\hat D_2\Psi_2$,

<a id="mp2-eq-118"></a>
**Equation `MP2-EQ-118`**

$$
E^{(2)}_2-E^{(2)}_1=-\langle\Psi_2|\hat D_1-\hat D_2|\Psi_1\rangle .
$$

Proof: with $\hat Q\hat W|0\rangle=-\hat D_1\Psi_1$ and $\langle0|\hat W\hat Q=-\langle\Psi_2|\hat D_2$ the energies are $E_2^{(2)}=-\langle\Psi_1|\hat D_1|\Psi_2\rangle$ and $E_1^{(2)}=-\langle\Psi_2|\hat D_2|\Psi_1\rangle$. The relation is exact, and the difference is of the same order in $\hat W$ as the energies themselves, so that it is no error that a higher order hides. It is not linear in $\hat D_1-\hat D_2$, since $\Psi_2$ depends on $\hat D_2$: with one coupling $1$ and the costs $1$ and $1+x$ the difference is $x/(1+x)$. Replacing $\Psi_2$ by $\Psi_1$ gives the first order in the difference of the operators. Examples, without a frozen core (with one, each operator has its own lowest orbitals, and the relation holds only if the frozen spaces agree):

| Operator inside the determinant | Difference from [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009) |
| --- | --- |
| $f^{\sigma}$ inside the closed, open and virtual **class** only (ROMP2 of [Amos et al.](../../references/bibliography.md#amos-1991)) | $f^{\alpha}_{\mathrm{co}}$ and $f^{\beta}_{\mathrm{ov}}$ missing. Equal if both vanish, for example by symmetry |
| Class blocks of the Roothaan operator [`ROH-EQ-002`](../../formulation/scf/hartree-fock.md#roh-eq-002), one set of orbitals | The class blocks differ by $\pm\tfrac12$ or $\pm\tfrac32$ of the exchange matrix of the open shell |
| Diagonal elements of $f^{\sigma}$ in given orbitals | Depends on the orbitals inside a class |

Without an open shell the first two coincide with [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009); the third does so in canonical orbitals. Orbital invariance does not single out one of the first two: the classes are fixed by the
determinant, too. The choice is an [owner decision](../../notes/mp2/m10-mp2-gradients-notes.md#scope).

### Relation to coupled cluster

The quasi-Newton step [`CC-EQ-023`](../../formulation/cc/cc.md#cc-eq-023) from zero amplitudes gives [`MP2-EQ-012`](../../formulation/mp2/mp2.md#mp2-eq-012) in semicanonical orbitals. $E_{\mathrm{CCSD}}$ is a total energy, [`CC-EQ-007`](../../formulation/cc/cc.md#cc-eq-007). Insert these amplitudes in the correlation energy [`CC-EQ-011`](../../formulation/cc/cc.md#cc-eq-011), with $E_{\mathrm{ref}}=E_{\mathrm{HF}}$, whose doubles come with products of singles:

<a id="mp2-eq-119"></a>
**Equation `MP2-EQ-119`**

$$
E_{\mathrm{CCSD}}[t^{(1)}]-E_{\mathrm{HF}}=E^{(2)}+X,\qquad X=\tfrac12\sum_{IJAB}\langle IJ\Vert AB\rangle t_I^At_J^B .
$$

The antisymmetrized product $t_I^At_J^B-t_I^Bt_J^A$ gives two equal contributions with the factor $\tfrac14$. $X$ contains three first-order factors and belongs to third order. It is zero for $f_{IA}=0$, with only one active electron, and wherever no product of two singles meets an integral. In general it is not zero, and a program must not take the energy of the first iteration for the second-order energy.

### Size of the singles

Let spin $\sigma$ have active occupied and virtual orbitals; otherwise its singles energy is zero and there is no gap to divide by. In semicanonical orbitals every denominator has at least the magnitude of the gap $g_{\sigma}=\min_a\epsilon_a^{\sigma}-\max_i\epsilon_i^{\sigma}>0$ (here $i$ is active; the gap before freezing is the same, since the core is lowest), hence

<a id="mp2-eq-120"></a>
**Equation `MP2-EQ-120`**

$$
0\le-E_{\mathrm S}^{\sigma}\le\frac1{g_{\sigma}}\sum_{ia}^{\sigma}(f_{ia}^{\sigma})^2 .
$$

The sum over active $i$ gives the bound. With all occupied $i$ it stays valid and is weaker.

For a stationary closed shell the right-hand side is zero. How the parts change **near** a stationary closed shell follows if the orbitals are turned by a small angle $\theta$ between the occupied and the virtual space and densities and Fock matrices are formed again, on a regular branch: the Hessian of the SCF energy has no zero eigenvalue, the rank is fixed, and the gaps and the cut stay open.
Then the residual $f_{\mathrm{ov}}$ is of order $\theta$, the singles energy of order $\theta^2$, and the doubles, whose orbitals and energies turn, change by order $\theta$ in general. An SCF result that is not fully converged is such a case. If $f_{\mathrm{ov}}$ alone is changed by hand, with the integrals and the other blocks of $f$ kept, the doubles do not change at all.
An ROHF run on a closed shell therefore agrees with RHF at convergence, and at a finite residual only within these terms.
With an open shell $f_{\mathrm{cv}}^{\alpha}=-f_{\mathrm{cv}}^{\beta}$ is in general not zero at convergence, and the singles stay finite. There are exceptions: a hydrogen atom has no singles at convergence.

### Spin

The ROHF determinant is a spin eigenfunction with $\mathcal S=\mathcal M_S$. Since $\hat{\mathcal S}^2$ is Hermitian,

<a id="mp2-eq-121"></a>
**Equation `MP2-EQ-121`**

$$
\langle0|\hat{\mathcal S}^2|\Psi^{(1)}\rangle=\mathcal S(\mathcal S+1)\langle0|\Psi^{(1)}\rangle=0 .
$$

This holds for every function without a component along the reference and says nothing about its quality. With an open shell $\hat H_0$ contains different operators for the two spins and in general does not commute with $\hat{\mathcal S}^2$, so $\Psi^{(1)}$ is in general not a spin eigenfunction. The program reports $\langle\hat{\mathcal S}^2\rangle$ of the reference only.

### Two systems

The argument of [`MP2-EQ-112`](#mp2-eq-112) used no property of the doubles: for separated systems whose product is again the ROHF determinant, that is, for high-spin coupling, $f$ and the integrals have no element between the systems, the mixed amplitudes vanish, and singles and every spin component of the
doubles add. A frozen core must be the union of the two cores; a common count ordered by energy need not give it. Fragments coupled to a lower spin are no single ROHF determinant.

<a id="rohf-checks"></a>
### Transformations and checks

Exact rational arithmetic in [`verify_rohf_mp2.py`](../../../tools/symbolic/verify_rohf_mp2.py) (CTest `symbolic-rohf-mp2`). The determinant equations are solved for models with four to seven spatial orbitals; one of the two separate systems of `MP2-TR-012` has three. Finite evidence for these models, not a proof for every size; the text above is the general argument.

| ID | Transformation | Check |
| --- | --- | --- |
| `MP2-TR-005` | [`MP2-EQ-113`](#mp2-eq-113), [`MP2-EQ-114`](#mp2-eq-114), [`MP2-EQ-115`](#mp2-eq-115) → [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009), [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010) | Operators applied to the reference and to the first-order function; the solution of the projected linear equation satisfies the amplitude equations with $f$ not diagonal. Control: $\hat W\vert0\rangle$ has parts with a hole in the core |
| `MP2-TR-006` | [`MP2-EQ-116`](#mp2-eq-116) → [`MP2-EQ-011`](../../formulation/mp2/mp2.md#mp2-eq-011) | Value, and excess for a random shift, in the sector of fixed populations |
| `MP2-TR-007` | [`MP2-EQ-117`](#mp2-eq-117) → [`MP2-EQ-012`](../../formulation/mp2/mp2.md#mp2-eq-012), [`MP2-EQ-013`](../../formulation/mp2/mp2.md#mp2-eq-013) | Five spin components in semicanonical and rotated orbitals, with and without a core that differs between the spins, and in the common orbitals without a core. Singles and doubles transformed index by index. Controls: division in rotated orbitals; core frozen first. A model with a [conjugate pair of species](../../formulation/mp2/mp2.md#rohf-symmetry): singles between different rows; control: a mask by rows |
| `MP2-TR-008` | [`MP2-EQ-118`](#mp2-eq-118) | The operator without the blocks between classes, and the one halfway to it. Control: the energy is not linear in the operator |
| `MP2-TR-009` | [`MP2-EQ-119`](#mp2-eq-119) | Exponential of the amplitudes on determinants; total and correlation energy kept apart |
| `MP2-TR-010` | [`MP2-EQ-120`](#mp2-eq-120) → [`MP2-EQ-006`](../../formulation/mp2/mp2.md#mp2-eq-006) | Closed shell, stationary or with $f_{\mathrm{ov}}$ changed by hand; orders of singles and doubles for turned orbitals; bound for each spin |
| `MP2-TR-011` | [`MP2-EQ-121`](#mp2-eq-121) | $\hat{\mathcal S}^2$ on determinants, itself tested on a singlet and a triplet pair and against the norm of $\hat{\mathcal S}_+\Psi$. Control: $\Psi^{(1)}$ is an eigenfunction for no eigenvalue |
| `MP2-TR-012` | [`MP2-EQ-112`](#mp2-eq-112) with singles | Two open-shell systems, union of both cores |
