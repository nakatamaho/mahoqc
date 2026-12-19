# From a stationary determinant to the MP2 energy

M6, independent derivation, accepted by the owner on 2026-12-19. See the [source readings](../../notes/mp2/m6-mp2-notes.md),
[notation](../../formulation/notation.md#mp2-notation), [normative results](../../formulation/mp2/mp2.md)
and [checks](../../verification/mp2.md). External equation numbers below are
not MahoQC identifiers.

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
